require "garnet-math"
require "garnet-ecs"
require "garnet-graphics"

module Garnet::Simulation
  # Extended Position Based Dynamics (XPBD) cloth simulation with distance,
  # bending, pin, aerodynamic wind/drag, primitive collider projection, and
  # optional strain-threshold edge tearing.
  module Cloth
    # Pairwise distance constraint between particle indices *i0* and *i1*.
    class DistanceConstraint
      getter i0 : Int32
      getter i1 : Int32
      getter rest_length : Float32
      getter compliance : Float32
      getter tear_strain : Float32
      property? active : Bool = true

      def initialize(@i0 : Int32, @i1 : Int32, @rest_length : Float32,
                     @compliance : Float32 = 0.0001_f32, @tear_strain : Float32 = 0_f32)
      end
    end

    # Primitive collision shape for cloth particle projection.
    enum ColliderKind
      Sphere
      Capsule
      Plane
    end

    struct Collider
      getter kind : ColliderKind
      getter point_a : Garnet::Math::Vec3
      getter point_b : Garnet::Math::Vec3
      getter normal : Garnet::Math::Vec3
      getter radius : Float32
      getter offset : Float32

      def initialize(
        @kind : ColliderKind,
        @point_a : Garnet::Math::Vec3 = Garnet::Math::Vec3.zero,
        @point_b : Garnet::Math::Vec3 = Garnet::Math::Vec3.zero,
        @normal : Garnet::Math::Vec3 = Garnet::Math::Vec3.new(0_f32, 1_f32, 0_f32),
        @radius : Float32 = 0.5_f32,
        @offset : Float32 = 0_f32,
      )
      end

      def self.sphere(center : Garnet::Math::Vec3, radius : Float32) : self
        new(ColliderKind::Sphere, point_a: center, radius: radius)
      end

      def self.capsule(a : Garnet::Math::Vec3, b : Garnet::Math::Vec3, radius : Float32) : self
        new(ColliderKind::Capsule, point_a: a, point_b: b, radius: radius)
      end

      def self.plane(normal : Garnet::Math::Vec3, offset : Float32) : self
        new(ColliderKind::Plane, normal: normal.normalized, offset: offset)
      end

      # Projects *pos* out of the collider (plus *margin*) if penetrating.
      def project(pos : Garnet::Math::Vec3, margin : Float32 = 0.01_f32) : Tuple(Garnet::Math::Vec3, Bool)
        case @kind
        in .sphere?  then project_sphere(pos, @point_a, @radius + margin)
        in .capsule? then project_capsule(pos, margin)
        in .plane?   then project_plane(pos, margin)
        end
      end

      private def project_sphere(pos : Garnet::Math::Vec3, center : Garnet::Math::Vec3,
                                 min_dist : Float32) : Tuple(Garnet::Math::Vec3, Bool)
        delta = pos - center
        dist = delta.length
        return {pos, false} if dist >= min_dist
        dir = dist > 1e-6_f32 ? delta * (1_f32 / dist) : Garnet::Math::Vec3.new(0_f32, 1_f32, 0_f32)
        {center + dir * min_dist, true}
      end

      private def project_capsule(pos : Garnet::Math::Vec3, margin : Float32) : Tuple(Garnet::Math::Vec3, Bool)
        ab = @point_b - @point_a
        len_sq = ab.dot(ab)
        t = len_sq > 1e-8_f32 ? ((pos - @point_a).dot(ab) / len_sq).clamp(0_f32, 1_f32) : 0_f32
        closest = @point_a + ab * t
        project_sphere(pos, closest, @radius + margin)
      end

      private def project_plane(pos : Garnet::Math::Vec3, margin : Float32) : Tuple(Garnet::Math::Vec3, Bool)
        signed = pos.dot(@normal) - @offset
        return {pos, false} if signed >= margin
        {pos + @normal * (margin - signed), true}
      end
    end

    # Sub-stepped XPBD cloth particle solver.
    class Solver
      getter positions : Array(Garnet::Math::Vec3)
      getter velocities : Array(Garnet::Math::Vec3)
      getter inv_masses : Array(Float32)
      getter uvs : Array(Tuple(Float32, Float32))
      getter triangles : Array(Tuple(Int32, Int32, Int32))
      getter constraints : Array(DistanceConstraint)
      getter bend_constraints : Array(DistanceConstraint)
      getter colliders = [] of Collider
      getter torn_count : Int32 = 0

      property gravity : Garnet::Math::Vec3 = Garnet::Math::Vec3.new(0_f32, -9.81_f32, 0_f32)
      property wind : Garnet::Math::Vec3 = Garnet::Math::Vec3.zero
      property drag : Float32 = 0.08_f32
      property damping : Float32 = 0.01_f32
      property substeps : Int32 = 4
      property iterations : Int32 = 4
      property collision_margin : Float32 = 0.01_f32

      def initialize(
        @positions : Array(Garnet::Math::Vec3),
        @inv_masses : Array(Float32),
        @uvs : Array(Tuple(Float32, Float32)),
        @triangles : Array(Tuple(Int32, Int32, Int32)),
        @constraints : Array(DistanceConstraint),
        @bend_constraints : Array(DistanceConstraint) = [] of DistanceConstraint,
      )
        @velocities = Array(Garnet::Math::Vec3).new(@positions.size, Garnet::Math::Vec3.zero)
      end

      # Builds a rectangular cloth sheet in the XY plane hanging downwards (`-Y`)
      # from *origin* with *cols* x *rows* vertices.
      def self.grid(cols : Int32, rows : Int32, width : Float32, height : Float32, *,
                    origin : Garnet::Math::Vec3 = Garnet::Math::Vec3.zero,
                    pin_top : Bool = true,
                    mass : Float32 = 1_f32,
                    stretch_compliance : Float32 = 0.0001_f32,
                    bend_compliance : Float32 = 0.01_f32,
                    tear_strain : Float32 = 0_f32) : self
        raise ArgumentError.new("Cloth grid requires cols >= 2 and rows >= 2") unless cols >= 2 && rows >= 2
        positions, inv_masses, uvs = build_grid_particles(cols, rows, width, height, origin, pin_top, mass)
        triangles, constraints, bend = build_grid_topology(cols, rows, positions, stretch_compliance, bend_compliance, tear_strain)
        new(positions, inv_masses, uvs, triangles, constraints, bend)
      end

      def pin(index : Int32) : Nil
        @inv_masses[index] = 0_f32
        @velocities[index] = Garnet::Math::Vec3.zero
      end

      def unpin(index : Int32, mass : Float32 = 1_f32) : Nil
        raise ArgumentError.new("Particle mass must be positive") unless mass > 0_f32
        @inv_masses[index] = 1_f32 / mass
      end

      def pinned?(index : Int32) : Bool
        @inv_masses[index] == 0_f32
      end

      # Advances the XPBD cloth simulation by *dt* seconds.
      def step(dt : Float32) : Nil
        return if dt <= 0_f32
        sub_dt = dt / @substeps
        @substeps.times do
          prev = @positions.dup
          integrate_forces(sub_dt)
          @iterations.times do
            solve_constraints(@constraints, sub_dt, tearable: true)
            solve_constraints(@bend_constraints, sub_dt, tearable: false)
          end
          resolve_colliders
          update_velocities(prev, sub_dt)
        end
      end

      # Exports the current simulated cloth surface as a `Graphics::Mesh3D` with
      # recomputed smooth area-weighted vertex normals.
      def to_mesh3d : Garnet::Graphics::Mesh3D
        vert_count = @positions.size
        normals = Array(Garnet::Math::Vec3).new(vert_count, Garnet::Math::Vec3.zero)
        indices = [] of UInt32

        @triangles.each do |(a, b, c)|
          next unless triangle_intact?(a, b, c)
          indices << a.to_u32 << b.to_u32 << c.to_u32
          face_n = (@positions[b] - @positions[a]).cross(@positions[c] - @positions[a])
          normals[a] = normals[a] + face_n
          normals[b] = normals[b] + face_n
          normals[c] = normals[c] + face_n
        end

        pos_buf = Array(Float32).new(vert_count * 3)
        norm_buf = Array(Float32).new(vert_count * 3)
        uv_buf = Array(Float32).new(vert_count * 2)
        vert_count.times do |idx|
          pos = @positions[idx]
          pos_buf << pos.x << pos.y << pos.z
          n = normals[idx]
          n = n.length > 1e-6_f32 ? n.normalized : Garnet::Math::Vec3.new(0_f32, 0_f32, 1_f32)
          norm_buf << n.x << n.y << n.z
          uv = @uvs[idx]
          uv_buf << uv[0] << uv[1]
        end

        Garnet::Graphics::Mesh3D.new(
          Garnet::Graphics::Stream(Float32).new(pos_buf),
          Garnet::Graphics::Stream(UInt32).new(indices),
          uvs: Garnet::Graphics::Stream(Float32).new(uv_buf),
          normals: Garnet::Graphics::Stream(Float32).new(norm_buf)
        )
      end

      private def integrate_forces(dt : Float32) : Nil
        aero = Array(Garnet::Math::Vec3).new(@positions.size, Garnet::Math::Vec3.zero)
        if @drag > 0_f32 && @wind.length > 1e-6_f32
          accumulate_aerodynamics(aero)
        end
        @positions.size.times do |idx|
          inv_m = @inv_masses[idx]
          next if inv_m <= 0_f32
          accel = @gravity + aero[idx] * inv_m
          @velocities[idx] = @velocities[idx] + accel * dt
          @positions[idx] = @positions[idx] + @velocities[idx] * dt
        end
      end

      private def accumulate_aerodynamics(aero : Array(Garnet::Math::Vec3)) : Nil
        @triangles.each do |(a, b, c)|
          avg_v = (@velocities[a] + @velocities[b] + @velocities[c]) * (1_f32 / 3_f32)
          rel_v = @wind - avg_v
          cross = (@positions[b] - @positions[a]).cross(@positions[c] - @positions[a])
          area2 = cross.length
          next if area2 <= 1e-6_f32
          normal = cross * (1_f32 / area2)
          force = normal * (normal.dot(rel_v) * area2 * 0.5_f32 * @drag)
          third = force * (1_f32 / 3_f32)
          aero[a] = aero[a] + third
          aero[b] = aero[b] + third
          aero[c] = aero[c] + third
        end
      end

      private def solve_constraints(list : Array(DistanceConstraint), dt : Float32, *, tearable : Bool) : Nil
        inv_dt2 = 1_f32 / (dt * dt)
        list.each do |constraint|
          next unless constraint.active?
          i0 = constraint.i0
          i1 = constraint.i1
          w0 = @inv_masses[i0]
          w1 = @inv_masses[i1]
          w_sum = w0 + w1
          next if w_sum <= 0_f32

          delta = @positions[i1] - @positions[i0]
          len = delta.length
          next if len <= 1e-7_f32

          if tearable && constraint.tear_strain > 0_f32 && len > constraint.rest_length * (1_f32 + constraint.tear_strain)
            constraint.active = false
            @torn_count += 1
            next
          end

          alpha = constraint.compliance * inv_dt2
          corr = (len - constraint.rest_length) / (w_sum + alpha)
          dir = delta * (1_f32 / len)
          @positions[i0] = @positions[i0] + dir * (w0 * corr) if w0 > 0_f32
          @positions[i1] = @positions[i1] - dir * (w1 * corr) if w1 > 0_f32
        end
      end

      private def resolve_colliders : Nil
        return if @colliders.empty?
        @positions.size.times do |idx|
          next if @inv_masses[idx] <= 0_f32
          pos = @positions[idx]
          @colliders.each do |collider|
            projected, hit = collider.project(pos, @collision_margin)
            pos = projected if hit
          end
          @positions[idx] = pos
        end
      end

      private def update_velocities(prev : Array(Garnet::Math::Vec3), dt : Float32) : Nil
        inv_dt = 1_f32 / dt
        damp = (1_f32 - @damping).clamp(0_f32, 1_f32)
        @positions.size.times do |idx|
          next if @inv_masses[idx] <= 0_f32
          @velocities[idx] = (@positions[idx] - prev[idx]) * (inv_dt * damp)
        end
      end

      private def triangle_intact?(a : Int32, b : Int32, c : Int32) : Bool
        return true if @torn_count == 0
        @constraints.each do |constraint|
          next if constraint.active?
          i0 = constraint.i0
          i1 = constraint.i1
          has0 = (i0 == a || i0 == b || i0 == c)
          has1 = (i1 == a || i1 == b || i1 == c)
          return false if has0 && has1
        end
        true
      end

      private def self.build_grid_particles(cols : Int32, rows : Int32, width : Float32, height : Float32,
                                            origin : Garnet::Math::Vec3, pin_top : Bool, mass : Float32)
        positions = Array(Garnet::Math::Vec3).new(cols * rows)
        inv_masses = Array(Float32).new(cols * rows)
        uvs = Array(Tuple(Float32, Float32)).new(cols * rows)
        inv_m = 1_f32 / {mass / (cols * rows), 1e-4_f32}.max
        rows.times do |row|
          v = row.to_f32 / (rows - 1)
          cols.times do |col|
            u = col.to_f32 / (cols - 1)
            positions << Garnet::Math::Vec3.new(origin.x + u * width, origin.y - v * height, origin.z)
            inv_masses << (pin_top && row == 0 ? 0_f32 : inv_m)
            uvs << {u, v}
          end
        end
        {positions, inv_masses, uvs}
      end

      private def self.build_grid_topology(cols : Int32, rows : Int32, positions : Array(Garnet::Math::Vec3),
                                           stretch_c : Float32, bend_c : Float32, tear_strain : Float32)
        triangles = [] of Tuple(Int32, Int32, Int32)
        constraints = [] of DistanceConstraint
        bend = [] of DistanceConstraint

        rows.times do |row|
          cols.times do |col|
            idx = row * cols + col
            if col + 1 < cols
              nxt = idx + 1
              constraints << DistanceConstraint.new(idx, nxt, (positions[nxt] - positions[idx]).length, stretch_c, tear_strain)
            end
            if row + 1 < rows
              down = idx + cols
              constraints << DistanceConstraint.new(idx, down, (positions[down] - positions[idx]).length, stretch_c, tear_strain)
            end
            if col + 1 < cols && row + 1 < rows
              i00 = idx
              i10 = idx + 1
              i01 = idx + cols
              i11 = idx + cols + 1
              triangles << {i00, i01, i10} << {i10, i01, i11}
              constraints << DistanceConstraint.new(i00, i11, (positions[i11] - positions[i00]).length, stretch_c, tear_strain)
              constraints << DistanceConstraint.new(i10, i01, (positions[i01] - positions[i10]).length, stretch_c, tear_strain)
            end
            if col + 2 < cols
              far = idx + 2
              bend << DistanceConstraint.new(idx, far, (positions[far] - positions[idx]).length, bend_c)
            end
            if row + 2 < rows
              far = idx + cols * 2
              bend << DistanceConstraint.new(idx, far, (positions[far] - positions[idx]).length, bend_c)
            end
          end
        end

        {triangles, constraints, bend}
      end
    end

    # ECS component attaching an XPBD `Cloth::Solver` to an entity.
    struct Component < Garnet::Component
      getter solver : Solver

      def initialize(@solver : Solver)
      end
    end

    # ECS plugin stepping all `Cloth::Component` solvers each `Update` tick.
    class Plugin
      include Garnet::Plugin

      def build(world : Garnet::World) : Nil
        world.schedule.add(Garnet::Schedule::Phase::Update, name: "simulation.cloth", reads: {Component}) do |target, delta|
          target.query(Component) do |_, comp|
            comp.solver.step(delta.to_f32)
          end
        end
      end
    end
  end
end
