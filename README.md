# Garnet Simulation

XPBD cloth dynamics and 3D Voronoi convex fracture / rigid-body destruction for the Garnet engine.

## Features

- **XPBD Cloth (`Garnet::Simulation::Cloth`)**:
  - Sub-stepped Extended Position Based Dynamics (`Cloth::Solver`) with distance, bending, and pin constraints.
  - Aerodynamic triangle wind/drag forces, collider projection (`Sphere`, `Capsule`, `Plane`), and optional strain-threshold tearing.
  - Live `Graphics::Mesh3D` export (`#to_mesh3d`) with recomputed smooth normals, plus ECS `Cloth::Component` & `Cloth::Plugin`.
- **3D Voronoi Destruction (`Garnet::Simulation::Destruction`)**:
  - Exact 3D convex polyhedron half-space clipping (`VoronoiFracture.fracture_box`) splitting a volume into watertight convex shard pieces with centroids, volumes, connectivity bonds, and `Graphics::Mesh3D` meshes.
  - JSON-serializable `FractureAsset` (`garnet-fracture-v1`).
  - Connectivity/support graph (`Destruction::Cluster`) with anchored pieces, impulse-driven bond breaking, unsupported island detachment, floor bounce, and pooled debris lifetime management, plus ECS `Destruction::Component` & `Destruction::Plugin`.

## Usage

```crystal
require "garnet-simulation"

cloth = Garnet::Simulation::Cloth::Solver.grid(8, 8, 2.0_f32, 2.0_f32, pin_top: true)
cloth.wind = Garnet::Math::Vec3.new(0_f32, 0_f32, 4_f32)
cloth.step(1_f32 / 60_f32)
mesh = cloth.to_mesh3d

bounds = Garnet::Math::Bounds3D.new(Garnet::Math::Vec3.new(-1_f32, 0_f32, -1_f32), Garnet::Math::Vec3.new(1_f32, 2_f32, 1_f32))
asset = Garnet::Simulation::Destruction::VoronoiFracture.fracture_box(bounds, sites: 8, seed: 42_u64)
cluster = Garnet::Simulation::Destruction::Cluster.new(asset)
cluster.apply_impulse(Garnet::Math::Vec3.new(0_f32, 1.5_f32, 0_f32), Garnet::Math::Vec3.new(0_f32, 0_f32, -25_f32), radius: 1.5_f32)
cluster.step(1_f32 / 60_f32)
```
