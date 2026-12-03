require "spec"
require "../src/garnet-simulation"

describe "Garnet::Simulation XPBD Cloth & Voronoi Destruction (W4)" do
  it "simulates XPBD cloth with pins, gravity, wind, sphere collision, and Mesh3D export" do
    cloth = Garnet::Simulation::Cloth::Solver.grid(
      6, 6, 2_f32, 2_f32,
      origin: Garnet::Math::Vec3.new(-1_f32, 2_f32, 0_f32),
      pin_top: true
    )
    cloth.wind = Garnet::Math::Vec3.new(0_f32, 0_f32, 25_f32)
    cloth.drag = 0.35_f32
    sphere_center = Garnet::Math::Vec3.new(0_f32, 1_f32, 0.7_f32)
    sphere_radius = 0.4_f32
    cloth.colliders << Garnet::Simulation::Cloth::Collider.sphere(sphere_center, sphere_radius)

    top_initial = cloth.positions[0]
    30.times { cloth.step(1_f32 / 60_f32) }

    # Pinned top corner never moved
    cloth.positions[0].should eq(top_initial)
    # Wind pushed bottom center forward (+Z)
    bottom_center = cloth.positions[5 * 6 + 3]
    bottom_center.z.should be > 0.1_f32

    # No free particle penetrates the sphere collider
    cloth.positions.each_with_index do |pos, idx|
      next if cloth.pinned?(idx)
      (pos - sphere_center).length.should be >= sphere_radius - 1e-3_f32
    end

    mesh = cloth.to_mesh3d
    mesh.positions.size.should eq(36 * 3)
    mesh.indices.size.should eq(5 * 5 * 6)
  end

  it "supports strain-threshold cloth tearing and ECS Cloth::Plugin stepping" do
    cloth = Garnet::Simulation::Cloth::Solver.grid(
      4, 4, 1_f32, 1_f32,
      pin_top: true,
      mass: 10_f32,
      stretch_compliance: 0.05_f32,
      bend_compliance: 0.2_f32,
      tear_strain: 0.15_f32
    )
    cloth.gravity = Garnet::Math::Vec3.new(0_f32, -80_f32, 0_f32)

    world = Garnet::World.new
    world.add_plugin(Garnet::Simulation::Cloth::Plugin.new)
    world.spawn(Garnet::Simulation::Cloth::Component.new(cloth))

    20.times { world.schedule.run(Garnet::Schedule::Phase::Update, 1_f32 / 60_f32) }
    cloth.torn_count.should be > 0
    cloth.to_mesh3d.indices.size.should be < 3 * 3 * 6
  end

  it "fractures a 3D box into volume-conserving Voronoi convex shards and round-trips JSON" do
    bounds = Garnet::Math::Bounds3D.new(
      Garnet::Math::Vec3.new(-1_f32, 0_f32, -1_f32),
      Garnet::Math::Vec3.new(1_f32, 2_f32, 1_f32)
    )
    asset = Garnet::Simulation::Destruction::VoronoiFracture.fracture_box(
      bounds, sites: 10, seed: 42_u64, bond_strength_per_area: 8_f32
    )

    asset.pieces.size.should eq(10)
    asset.bonds.should_not be_empty
    asset.anchored_indices.should_not be_empty
    # Exact 3D Voronoi cell partition conserves box volume (2 * 2 * 2 = 8.0)
    asset.total_volume.should be_close(8_f32, 0.05_f32)

    mesh = asset.pieces.first.to_mesh3d
    mesh.indices.size.should be >= 12

    restored = Garnet::Simulation::Destruction::FractureAsset.from_json(asset.to_json)
    restored.pieces.size.should eq(10)
    restored.total_volume.should be_close(asset.total_volume, 1e-4_f32)
  end

  it "detaches unsupported islands on impulse, simulates floor bounce, and expires debris" do
    bounds = Garnet::Math::Bounds3D.new(
      Garnet::Math::Vec3.new(-1_f32, 0_f32, -1_f32),
      Garnet::Math::Vec3.new(1_f32, 2_f32, 1_f32)
    )
    # Deterministic two-tier vertical stack of 2 sites: bottom anchored, top supported only by bond
    sites = [
      Garnet::Math::Vec3.new(0_f32, 0.5_f32, 0_f32),
      Garnet::Math::Vec3.new(0_f32, 1.5_f32, 0_f32),
    ]
    asset = Garnet::Simulation::Destruction::VoronoiFracture.fracture_box(
      bounds, site_points: sites, bond_strength_per_area: 5_f32
    )
    asset.anchored_indices.should eq([0])
    asset.bonds.size.should eq(1)

    cluster = Garnet::Simulation::Destruction::Cluster.new(asset, floor_y: 0_f32, debris_lifetime: 1.0_f32)
    cluster.intact_count.should eq(2)
    cluster.detached_count.should eq(0)

    detached = cluster.apply_impulse(
      Garnet::Math::Vec3.new(0_f32, 1.0_f32, 0_f32),
      Garnet::Math::Vec3.new(40_f32, 5_f32, 0_f32),
      radius: 1.5_f32
    )
    detached.should eq([1])
    cluster.intact_count.should eq(1)
    cluster.detached_count.should eq(1)

    world = Garnet::World.new
    world.add_plugin(Garnet::Simulation::Destruction::Plugin.new)
    world.spawn(Garnet::Simulation::Destruction::Component.new(cluster))

    30.times { world.schedule.run(Garnet::Schedule::Phase::Update, 1_f32 / 60_f32) }
    top_state = cluster.pieces[1]
    top_state.position.x.should be > 1_f32
    top_state.position.y.should be >= 0_f32

    # Advance past debris_lifetime -> pooled debris deactivated
    40.times { world.schedule.run(Garnet::Schedule::Phase::Update, 1_f32 / 60_f32) }
    top_state.active?.should be_false
    cluster.detached_count.should eq(0)
  end
end
