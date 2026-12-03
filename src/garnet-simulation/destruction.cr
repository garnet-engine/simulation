require "json"
require "garnet-math"
require "garnet-ecs"
require "garnet-graphics"

module Garnet::Simulation
  # 3D convex Voronoi fracturing and connectivity-graph rigid-body destruction
  # (`garnet-fracture-v1`).
  module Destruction
    SCHEMA = "garnet-fracture-v1"

    # Single watertight convex Voronoi shard piece.
    struct FracturePiece
      include JSON::Serializable

      getter id : Int32
      getter centroid : Tuple(Float32, Float32, Float32)
      getter volume : Float32
      getter mass : Float32
      getter vertices : Array(Float32)
      getter indices : Array(UInt32)

      def initialize(@id : Int32, @centroid : Tuple(Float32, Float32, Float32),
                     @volume : Float32, @mass : Float32,
                     @vertices : Array(Float32), @indices : Array(UInt32))
      end

      def centroid_vec3 : Garnet::Math::Vec3
        Garnet::Math::Vec3.new(@centroid[0], @centroid[1], @centroid[2])
      end

      # Builds a `Graphics::Mesh3D` in local piece space (relative to `#centroid`).
      def to_mesh3d : Garnet::Graphics::Mesh3D
        tri_count = @indices.size // 3
        vcount = @vertices.size // 3
        normals = Array(Garnet::Math::Vec3).new(vcount, Garnet::Math::Vec3.zero)
        tri_count.times do |tri|
          i0 = @indices[tri * 3].to_i
          i1 = @indices[tri * 3 + 1].to_i
          i2 = @indices[tri * 3 + 2].to_i
          p0 = vert(i0)
          p1 = vert(i1)
          p2 = vert(i2)
          face_n = (p1 - p0).cross(p2 - p0)
          normals[i0] = normals[i0] + face_n
          normals[i1] = normals[i1] + face_n
          normals[i2] = normals[i2] + face_n
        end
        norm_buf = Array(Float32).new(vcount * 3)
        normals.each do |vec|
          n = vec.length > 1e-6_f32 ? vec.normalized : Garnet::Math::Vec3.new(0_f32, 1_f32, 0_f32)
          norm_buf << n.x << n.y << n.z
        end
        Garnet::Graphics::Mesh3D.new(
          Garnet::Graphics::Stream(Float32).new(@vertices),
          Garnet::Graphics::Stream(UInt32).new(@indices),
          normals: Garnet::Graphics::Stream(Float32).new(norm_buf)
        )
      end

      private def vert(idx : Int32) : Garnet::Math::Vec3
        Garnet::Math::Vec3.new(@vertices[idx * 3], @vertices[idx * 3 + 1], @vertices[idx * 3 + 2])
      end
    end

    # Structural bond linking two adjacent Voronoi fracture pieces.
    struct FractureBond
      include JSON::Serializable

      getter piece_a : Int32
      getter piece_b : Int32
      getter area : Float32
      getter strength : Float32

      def initialize(@piece_a : Int32, @piece_b : Int32, @area : Float32, @strength : Float32)
      end
    end

    # Pre-fractured 3D Voronoi asset (`garnet-fracture-v1`) storing convex
    # pieces, neighbor connectivity bonds, and anchored foundation pieces.
    struct FractureAsset
      private record Serialized,
        schema : String,
        min : Tuple(Float32, Float32, Float32),
        max : Tuple(Float32, Float32, Float32),
        pieces : Array(FracturePiece),
        bonds : Array(FractureBond),
        anchored_indices : Array(Int32) do
        include JSON::Serializable
      end

      getter bounds : Garnet::Math::Bounds3D
      getter pieces : Array(FracturePiece)
      getter bonds : Array(FractureBond)
      getter anchored_indices : Array(Int32)

      def initialize(@bounds : Garnet::Math::Bounds3D, @pieces : Array(FracturePiece),
                     @bonds : Array(FractureBond), @anchored_indices : Array(Int32) = [] of Int32)
      end

      def total_volume : Float32
        @pieces.sum(0_f32, &.volume)
      end

      def to_json(json : JSON::Builder) : Nil
        Serialized.new(
          SCHEMA,
          {@bounds.minimum.x, @bounds.minimum.y, @bounds.minimum.z},
          {@bounds.maximum.x, @bounds.maximum.y, @bounds.maximum.z},
          @pieces, @bonds, @anchored_indices
        ).to_json(json)
      end

      def self.from_json(input : String | IO) : self
        data = Serialized.from_json(input)
        raise ArgumentError.new("Unsupported fracture schema #{data.schema.inspect}") unless data.schema == SCHEMA
        bounds = Garnet::Math::Bounds3D.new(
          Garnet::Math::Vec3.new(data.min[0], data.min[1], data.min[2]),
          Garnet::Math::Vec3.new(data.max[0], data.max[1], data.max[2])
        )
        new(bounds, data.pieces, data.bonds, data.anchored_indices)
      end
    end

    # Exact 3D convex half-space clipping Voronoi cell generator.
    module VoronoiFracture
      private alias Polygon = Array(Garnet::Math::Vec3)
      private record Face, normal : Garnet::Math::Vec3, vertices : Polygon, neighbor : Int32

      # Fractures an axis-aligned 3D box *bounds* into watertight convex Voronoi
      # cells around deterministic seeded sites (or explicit *site_points*).
      def self.fracture_box(bounds : Garnet::Math::Bounds3D, *, sites : Int32 = 8,
                            seed : UInt64 = 1_u64, density : Float32 = 1_f32,
                            bond_strength_per_area : Float32 = 10_f32,
                            anchor_bottom_epsilon : Float32 = 0.05_f32,
                            site_points : Array(Garnet::Math::Vec3)? = nil) : FractureAsset
        points = site_points || generate_sites(bounds, sites, seed)
        raise ArgumentError.new("VoronoiFracture requires at least 2 sites") if points.size < 2

        pieces = [] of FracturePiece
        bond_areas = {} of Tuple(Int32, Int32) => Float32
        anchored = [] of Int32

        points.each_with_index do |_, idx|
          cell = clip_box_to_cell(bounds, points, idx)
          next if cell.empty?
          piece, min_y = build_piece(idx, cell, density)
          next unless piece
          pieces << piece
          anchored << idx if min_y <= bounds.minimum.y + anchor_bottom_epsilon
          record_neighbor_faces(idx, cell, bond_areas)
        end

        bonds = bond_areas.map do |(pair, area)|
          FractureBond.new(pair[0], pair[1], area, area * bond_strength_per_area)
        end
        FractureAsset.new(bounds, pieces, bonds, anchored)
      end

      private def self.generate_sites(bounds : Garnet::Math::Bounds3D, count : Int32,
                                      seed : UInt64) : Array(Garnet::Math::Vec3)
        state = seed == 0_u64 ? 0x517cc1b727220a95_u64 : seed
        ext = bounds.maximum - bounds.minimum
        Array(Garnet::Math::Vec3).new(count) do
          state, rx = next_rand(state)
          state, ry = next_rand(state)
          state, rz = next_rand(state)
          Garnet::Math::Vec3.new(
            bounds.minimum.x + (0.05_f32 + rx * 0.9_f32) * ext.x,
            bounds.minimum.y + (0.05_f32 + ry * 0.9_f32) * ext.y,
            bounds.minimum.z + (0.05_f32 + rz * 0.9_f32) * ext.z
          )
        end
      end

      private def self.box_faces(bounds : Garnet::Math::Bounds3D) : Array(Face)
        x0, y0, z0 = bounds.minimum.x, bounds.minimum.y, bounds.minimum.z
        x1, y1, z1 = bounds.maximum.x, bounds.maximum.y, bounds.maximum.z
        v000 = Garnet::Math::Vec3.new(x0, y0, z0)
        v100 = Garnet::Math::Vec3.new(x1, y0, z0)
        v110 = Garnet::Math::Vec3.new(x1, y1, z0)
        v010 = Garnet::Math::Vec3.new(x0, y1, z0)
        v001 = Garnet::Math::Vec3.new(x0, y0, z1)
        v101 = Garnet::Math::Vec3.new(x1, y0, z1)
        v111 = Garnet::Math::Vec3.new(x1, y1, z1)
        v011 = Garnet::Math::Vec3.new(x0, y1, z1)
        [
          Face.new(Garnet::Math::Vec3.new(0_f32, 0_f32, -1_f32), [v000, v010, v110, v100], -1),
          Face.new(Garnet::Math::Vec3.new(0_f32, 0_f32, 1_f32), [v001, v101, v111, v011], -1),
          Face.new(Garnet::Math::Vec3.new(-1_f32, 0_f32, 0_f32), [v000, v001, v011, v010], -1),
          Face.new(Garnet::Math::Vec3.new(1_f32, 0_f32, 0_f32), [v100, v110, v111, v101], -1),
          Face.new(Garnet::Math::Vec3.new(0_f32, -1_f32, 0_f32), [v000, v100, v101, v001], -1),
          Face.new(Garnet::Math::Vec3.new(0_f32, 1_f32, 0_f32), [v010, v011, v111, v110], -1),
        ]
      end

      private def self.clip_box_to_cell(bounds : Garnet::Math::Bounds3D,
                                        points : Array(Garnet::Math::Vec3), site_idx : Int32) : Array(Face)
        faces = box_faces(bounds)
        site = points[site_idx]
        points.each_with_index do |other, other_idx|
          next if other_idx == site_idx
          diff = other - site
          len = diff.length
          next if len < 1e-6_f32
          plane_normal = diff * (1_f32 / len)
          mid = (site + other) * 0.5_f32
          plane_d = plane_normal.dot(mid)
          faces = clip_polyhedron(faces, plane_normal, plane_d, other_idx)
          break if faces.empty?
        end
        faces
      end

      private def self.clip_polyhedron(faces : Array(Face), normal : Garnet::Math::Vec3,
                                       plane_d : Float32, neighbor : Int32) : Array(Face)
        kept = [] of Face
        cap_points = [] of Garnet::Math::Vec3
        faces.each do |face|
          clipped, cut_pts = clip_polygon(face.vertices, normal, plane_d)
          cap_points.concat(cut_pts)
          kept << Face.new(face.normal, clipped, face.neighbor) if clipped.size >= 3
        end
        if cap_points.size >= 3
          ordered_cap = order_cap_polygon(cap_points, normal)
          kept << Face.new(normal, ordered_cap, neighbor) if ordered_cap.size >= 3
        end
        kept
      end

      private def self.clip_polygon(poly : Polygon, normal : Garnet::Math::Vec3,
                                    plane_d : Float32) : Tuple(Polygon, Array(Garnet::Math::Vec3))
        eps = 1e-5_f32
        result = [] of Garnet::Math::Vec3
        cuts = [] of Garnet::Math::Vec3
        count = poly.size
        count.times do |idx|
          a = poly[idx]
          b = poly[(idx + 1) % count]
          da = normal.dot(a) - plane_d
          db = normal.dot(b) - plane_d
          a_in = da <= eps
          b_in = db <= eps
          result << a if a_in
          cuts << a if da.abs <= eps
          if (a_in && !b_in) || (!a_in && b_in)
            denom = da - db
            if denom.abs > 1e-8_f32
              t = (da / denom).clamp(0_f32, 1_f32)
              hit = a + (b - a) * t
              result << hit
              cuts << hit
            end
          end
        end
        {dedupe_polygon(result), cuts}
      end

      private def self.dedupe_polygon(pts : Array(Garnet::Math::Vec3)) : Polygon
        clean = [] of Garnet::Math::Vec3
        pts.each do |point|
          if clean.empty? || (clean.last - point).length > 1e-4_f32
            clean << point
          end
        end
        clean.pop if clean.size > 1 && (clean.first - clean.last).length <= 1e-4_f32
        clean
      end

      private def self.order_cap_polygon(points : Array(Garnet::Math::Vec3),
                                         normal : Garnet::Math::Vec3) : Polygon
        unique = [] of Garnet::Math::Vec3
        points.each do |point|
          unique << point unless unique.any? { |existing| (existing - point).length <= 1e-4_f32 }
        end
        return [] of Garnet::Math::Vec3 if unique.size < 3

        center = Garnet::Math::Vec3.zero
        unique.each { |point| center = center + point }
        center = center * (1_f32 / unique.size)

        ref = normal.y.abs < 0.9_f32 ? Garnet::Math::Vec3.new(0_f32, 1_f32, 0_f32) : Garnet::Math::Vec3.new(1_f32, 0_f32, 0_f32)
        tangent = ref.cross(normal).normalized
        bitangent = normal.cross(tangent)

        unique.sort_by do |point|
          rel = point - center
          ::Math.atan2(rel.dot(bitangent), rel.dot(tangent))
        end
      end

      private def self.build_piece(id : Int32, faces : Array(Face),
                                   density : Float32) : Tuple(FracturePiece?, Float32)
        ref = polyhedron_average(faces)
        volume = 0_f32
        centroid_acc = Garnet::Math::Vec3.zero
        min_y = Float32::INFINITY

        faces.each do |face|
          verts = face.vertices
          next if verts.size < 3
          verts.each { |point| min_y = point.y if point.y < min_y }
          v0 = verts[0] - ref
          (1...(verts.size - 1)).each do |idx|
            v1 = verts[idx] - ref
            v2 = verts[idx + 1] - ref
            tet_vol = (v0.dot(v1.cross(v2)) / 6_f32).to_f32
            volume += tet_vol
            centroid_acc = centroid_acc + (v0 + v1 + v2) * (tet_vol * 0.25_f32)
          end
        end

        return {nil, min_y} if volume.abs < 1e-6_f32
        abs_vol = volume.abs.to_f32
        centroid = ref + centroid_acc * (1_f32 / volume.to_f32)

        vertices = [] of Float32
        indices = [] of UInt32
        faces.each do |face|
          verts = face.vertices
          next if verts.size < 3
          base = (vertices.size // 3).to_u32
          verts.each do |point|
            local = point - centroid
            vertices << local.x << local.y << local.z
          end
          (1...(verts.size - 1)).each do |idx|
            indices << base << (base + idx.to_u32) << (base + idx.to_u32 + 1_u32)
          end
        end

        piece = FracturePiece.new(
          id, {centroid.x, centroid.y, centroid.z},
          abs_vol, abs_vol * density, vertices, indices
        )
        {piece, min_y}
      end

      private def self.polyhedron_average(faces : Array(Face)) : Garnet::Math::Vec3
        acc = Garnet::Math::Vec3.zero
        count = 0
        faces.each do |face|
          face.vertices.each do |point|
            acc = acc + point
            count += 1
          end
        end
        count > 0 ? acc * (1_f32 / count) : Garnet::Math::Vec3.zero
      end

      private def self.record_neighbor_faces(id : Int32, faces : Array(Face),
                                             bond_areas : Hash(Tuple(Int32, Int32), Float32)) : Nil
        faces.each do |face|
          next if face.neighbor < 0
          pair = id < face.neighbor ? {id, face.neighbor} : {face.neighbor, id}
          area = polygon_area(face.vertices)
          if area > 1e-5_f32 && !bond_areas.has_key?(pair)
            bond_areas[pair] = area
          end
        end
      end

      private def self.polygon_area(verts : Polygon) : Float32
        return 0_f32 if verts.size < 3
        v0 = verts[0]
        area = 0_f32
        (1...(verts.size - 1)).each do |idx|
          area += (verts[idx] - v0).cross(verts[idx + 1] - v0).length * 0.5_f32
        end
        area
      end

      private def self.next_rand(state : UInt64) : Tuple(UInt64, Float32)
        next_state = state &+ 0x9e3779b97f4a7c15_u64
        val = next_state
        val = (val ^ (val >> 30)) &* 0xbf58476d1ce4e5b9_u64
        val = (val ^ (val >> 27)) &* 0x94d049bb133111eb_u64
        val = val ^ (val >> 31)
        {next_state, ((val >> 40).to_f32 / (1_u64 << 24).to_f32)}
      end
    end

    # Live runtime state of a single piece inside a `Destruction::Cluster`.
    class PieceState
      getter piece : FracturePiece
      property? anchored : Bool
      property? detached : Bool = false
      property? active : Bool = true
      property position : Garnet::Math::Vec3
      property velocity : Garnet::Math::Vec3 = Garnet::Math::Vec3.zero
      property angular_velocity : Garnet::Math::Vec3 = Garnet::Math::Vec3.zero
      property age : Float32 = 0_f32

      def initialize(@piece : FracturePiece, @anchored : Bool, world_offset : Garnet::Math::Vec3)
        @position = world_offset + @piece.centroid_vec3
      end
    end

    # Live structural bond with remaining integrity.
    class LiveBond
      getter bond : FractureBond
      property? broken : Bool = false

      def initialize(@bond : FractureBond)
      end
    end

    # Runtime destructible rigid-body cluster managing structural connectivity,
    # impulse damage propagation, island detachment, and pooled debris motion.
    class Cluster
      getter asset : FractureAsset
      getter pieces : Hash(Int32, PieceState)
      getter bonds : Array(LiveBond)
      property gravity : Garnet::Math::Vec3 = Garnet::Math::Vec3.new(0_f32, -9.81_f32, 0_f32)
      property floor_y : Float32 = 0_f32
      property restitution : Float32 = 0.25_f32
      property debris_lifetime : Float32 = 8_f32
      property max_debris : Int32 = 64

      def initialize(@asset : FractureAsset, *,
                     world_offset : Garnet::Math::Vec3 = Garnet::Math::Vec3.zero,
                     @floor_y : Float32 = 0_f32,
                     @debris_lifetime : Float32 = 8_f32,
                     @max_debris : Int32 = 64)
        anchored_set = @asset.anchored_indices.to_set
        @pieces = {} of Int32 => PieceState
        @asset.pieces.each do |piece|
          @pieces[piece.id] = PieceState.new(piece, anchored_set.includes?(piece.id), world_offset)
        end
        @bonds = @asset.bonds.map { |bond| LiveBond.new(bond) }
      end

      def intact_count : Int32
        @pieces.values.count { |state| state.active? && !state.detached? }
      end

      def detached_count : Int32
        @pieces.values.count { |state| state.active? && state.detached? }
      end

      # Applies a world-space *impulse* centered at *point* within *radius*,
      # breaking overstressed bonds and detaching any pieces disconnected from
      # anchored support. Returns the IDs of newly detached pieces.
      def apply_impulse(point : Garnet::Math::Vec3, impulse : Garnet::Math::Vec3,
                        *, radius : Float32 = 1.5_f32) : Array(Int32)
        imp_mag = impulse.length
        return [] of Int32 if imp_mag <= 1e-6_f32 || radius <= 0_f32

        break_stressed_bonds(point, imp_mag, radius)
        supported = compute_supported_ids
        newly_detached = [] of Int32

        @pieces.each do |id, state|
          next if state.detached? || !state.active?
          next if supported.includes?(id)
          state.detached = true
          dist = (state.position - point).length
          falloff = (1_f32 - dist / (radius * 2_f32)).clamp(0.15_f32, 1_f32)
          inv_mass = 1_f32 / {state.piece.mass, 0.05_f32}.max
          state.velocity = impulse * (falloff * inv_mass)
          lever = state.position - point
          state.angular_velocity = lever.cross(impulse) * (falloff * inv_mass * 0.5_f32)
          newly_detached << id
        end

        enforce_debris_cap
        newly_detached
      end

      # Integrates detached ballistic debris with gravity, floor bounce, and
      # lifetime expiration.
      def step(dt : Float32) : Nil
        return if dt <= 0_f32
        @pieces.each_value do |state|
          next unless state.detached? && state.active?
          state.age += dt
          if @debris_lifetime > 0_f32 && state.age >= @debris_lifetime
            state.active = false
            next
          end
          state.velocity = state.velocity + @gravity * dt
          state.position = state.position + state.velocity * dt
          if state.position.y < @floor_y
            state.position = Garnet::Math::Vec3.new(state.position.x, @floor_y, state.position.z)
            if state.velocity.y < 0_f32
              state.velocity = Garnet::Math::Vec3.new(
                state.velocity.x * 0.7_f32,
                -state.velocity.y * @restitution,
                state.velocity.z * 0.7_f32
              )
            end
          end
        end
      end

      private def break_stressed_bonds(point : Garnet::Math::Vec3, imp_mag : Float32, radius : Float32) : Nil
        @bonds.each do |live|
          next if live.broken?
          pa = @pieces[live.bond.piece_a]?
          pb = @pieces[live.bond.piece_b]?
          next unless pa && pb
          mid = (pa.position + pb.position) * 0.5_f32
          dist = (mid - point).length
          next if dist > radius
          stress = imp_mag * (1_f32 - dist / radius)
          live.broken = true if stress >= live.bond.strength
        end
      end

      private def compute_supported_ids : Set(Int32)
        adjacency = {} of Int32 => Array(Int32)
        @bonds.each do |live|
          next if live.broken?
          a = live.bond.piece_a
          b = live.bond.piece_b
          (adjacency[a] ||= [] of Int32) << b
          (adjacency[b] ||= [] of Int32) << a
        end

        visited = Set(Int32).new
        queue = Deque(Int32).new
        @pieces.each do |id, state|
          if state.anchored? && !state.detached? && state.active?
            visited << id
            queue << id
          end
        end

        while current = queue.shift?
          adjacency[current]?.try do |neighbors|
            neighbors.each do |neighbor|
              next if visited.includes?(neighbor)
              nstate = @pieces[neighbor]?
              next if !nstate || nstate.detached? || !nstate.active?
              visited << neighbor
              queue << neighbor
            end
          end
        end
        visited
      end

      private def enforce_debris_cap : Nil
        detached = @pieces.values.select { |state| state.active? && state.detached? }
        return if detached.size <= @max_debris
        detached.sort_by!(&.age)
        excess = detached.size - @max_debris
        excess.times { |idx| detached[detached.size - 1 - idx].active = false }
      end
    end

    # ECS component attaching a destructible `Cluster` to an entity.
    struct Component < Garnet::Component
      getter cluster : Cluster

      def initialize(@cluster : Cluster)
      end
    end

    # ECS plugin stepping all `Destruction::Component` clusters each `Update` tick.
    class Plugin
      include Garnet::Plugin

      def build(world : Garnet::World) : Nil
        world.schedule.add(Garnet::Schedule::Phase::Update, name: "simulation.destruction", reads: {Component}) do |target, delta|
          target.query(Component) do |_, comp|
            comp.cluster.step(delta.to_f32)
          end
        end
      end
    end
  end
end
