# Export Map — SpaceCrafting / OrbitalWar (a.k.a. Space_rocks)

**Repository:** `SimpleSimulationEngine`  
**Scope:** All sources, algorithms, physical/mathematical structures, and design documents for the *SpaceCrafting* / *OrbitalWar* game concept (spaceship editor, construction, physics simulation, and space combat).  
**Purpose:** Serve as a roadmap — if an LLM searches for a solution to a certain problem or implementation algorithm, it should find where to look.

This document has three complementary parts:
- **Part 0 — Concept & Vision**: Game philosophy, target architecture, building system, weapon/sensor vision, and a high-level concern map.
- **Part I — File Inventory**: What files exist, what classes/functions they define, how they're organized.
- **Part II — Algorithm & Physics Analysis**: What algorithms and mathematical structures each file implements, with literature references.
- **Part III — Cross-Reference**: Cross-language maps, quick reference, build notes, and TODOs.

---

## Table of Contents

**Part 0 — Concept & Vision**
1. [Concept / Game Definition](#1-concept--game-definition)

**Part I — File Inventory**
2. [C++ Source Inventory](#2-c-source-inventory)
3. [JavaScript / Web Source Inventory](#3-javascript--web-source-inventory)
4. [Python Source Inventory](#4-python-source-inventory)
5. [OpenCL / GPU Kernels (Overview)](#5-opencl--gpu-kernels-overview)
6. [Design Documents](#6-design-documents)

**Part II — Algorithm & Physics Analysis**
7. [Spacecraft Component Model & Editor](#7-spacecraft-component-model--editor)
8. [Spaceship Generation Pathways](#8-spaceship-generation-pathways)
9. [Mesh Generation & Conversion](#9-mesh-generation--conversion)
10. [Truss Dynamics & Linear Solvers](#10-truss-dynamics--linear-solvers)
11. [Radiosity, Scattering & X-ray Attenuation](#11-radiosity-scattering--x-ray-attenuation)
12. [MHD / Electromagnetic Simulation](#12-mhd--electromagnetic-simulation)
13. [Space Combat Physics](#13-space-combat-physics)
14. [Orbital Mechanics & Solar System](#14-orbital-mechanics--solar-system)
15. [Nuclear Propulsion & Radiation Physics](#15-nuclear-propulsion--radiation-physics)
16. [Sensor Systems & Diffraction-Limited Optics](#16-sensor-systems--diffraction-limited-optics)
17. [Weapon Design Physics](#17-weapon-design-physics)

**Part III — Cross-Reference**
18. [Cross-Language Algorithm Map](#18-cross-language-algorithm-map)
19. [Algorithm & Physics Reference — What Is Where](#19-algorithm--physics-reference--what-is-where)
20. [Quick Reference — Most Important Files](#20-quick-reference--most-important-files)
21. [Build / Extraction Notes](#21-build--extraction-notes)
22. [Notable Absences & TODOs](#22-notable-absences--todos)

---

# Part 0 — Concept & Vision

## 1. Concept / Game Definition

*SpaceCrafting* (also referred to as *Space_rocks* / *OrbitalWar*) is a spacecraft design, construction, and combat simulator — a **game for super nerds, geeks and engineers**. It is about physics, orbital mechanics, engineering of spacecraft, and physical weapons.

### 1.1 Game Philosophy

The core principle is that **everything should emerge from physical simulation**. There should be minimal scripting or hackery/fakery — where possible, game outcomes emerge from physics, even if the simulation is approximate. The key requirement is that it captures **key physical principles** and **engineering tradeoffs** and **figures of merit**.

A driving motivation: *"It always annoyed me that I can't change weapons in a game when it's physically possible. As a player, I'm not limited by a game designer's choices — I'm limited by physical possibility."* If a weapon, sensor, or spacecraft configuration is physically possible, the player should be able to build and use it. The game does not define a fixed list of weapons or components — instead, components are assembled from physical primitives, and their performance emerges from the physics simulation.

### 1.2 Target Architecture — Rust Simulation Engine

The long-term goal is to convert the project into a **high-performance simulation engine written in Rust**, composed of **individual solver-modules** which can run headlessly (callable as libraries). Some modules are accelerated by pyOpenCL, but **all functionality should first be implemented and tested in Rust**.

The current C++/Python/JS codebase serves as the **reference implementation and algorithm source**. Each module's algorithms are proven in C++/Python first, then ported to Rust as a headless library crate. OpenCL kernels remain for GPU acceleration where needed.

### 1.3 Entity-Component-System (ECS) Conversion

The current spacecraft component system ("the system of the shit") uses typed vectors in `SpaceCraft` — it owns `vector<Node*>`, `vector<Girder*>`, `vector<Thruster*>`, etc. This should be converted to an **Entity-Component-System (ECS)** architecture:

- **Entities** are pure IDs (no data, no behavior)
- **Components** are plain data arrays (positions, materials, connections, health) stored in separate contiguous storages
- **Systems** are query-based processors (meshing, dynamics, rendering, combat, thermal) that operate on entities matching component queries
- **Hierarchical LODs** become entity relationships (parent-child entities for sub-assemblies)

This enables flexible composition, data-oriented design, cache-friendly iteration, and clean separation of concerns.

### 1.4 Spacecraft Building System

The editor is **integral** to the game: players/engineers design ships from structural components (girders, plates, rings, thrusters, tanks, guns) in a **CAD-like environment**, using both **scripts** (Lua) and **interactive GUIs** with gizmos, picking, and selection.

The building system is inspired by bridge-builder games (nodes and struts) but is **hierarchical** — supporting multiple **Levels of Detail (LODs)**:
- **Sketch LOD**: low-res OBJ layout (nodes, girders, plates as lines/faces)
- **Blocks LOD**: full truss/cube mesh with material properties, ready for simulation
- **Component LOD**: individual component parameters (cross-section, nseg, materials)

See `docs/SpaceCrafting/SpaceCRaft_LODs.chat.md` for extensive LOD system discussion.

### 1.5 Weapon Design Philosophy

Weapons are not predefined types — they emerge from physical principles. The game should support:
- **Lasers** (gas, excimer, plasma-dynamic, nuclear-pumped, X-ray) — limited by diffraction, power, cooling
- **Railguns / gauss guns / mass drivers** — magnetic acceleration of solid projectiles
- **Particle accelerators** (electron beams, ion beams, neutral particle beams)
- **Ablation cannons** — neutralized ion beam ablation of projectiles
- **Nuclear weapons** (fission, fusion, neutron bombs)

Weapon performance is determined by physics: laser spot size by diffraction limit `θ = 1.22·λ/D`, railgun muzzle velocity by force/power-limited acceleration, particle beam range by beam spreading and neutralization. The player can design any weapon that is physically realizable.

### 1.6 Sensor Systems Vision

A crucial missing system is **sensor simulation with diffraction-limited optics**. The vision includes:
- **Numerical array aperture** — wave optics interference simulation for sensor arrays
- **Telescope resolution** — diffraction-limited angular resolution `θ = 1.22·λ/D`
- **Detection range** — signal-to-noise ratio, integration time, background noise
- **Phased array optics** — synthetic aperture from distributed sensor elements

This is currently **greenfield** — no implementation exists yet. The diffraction limit formula exists in `spaceCombat.h` (`difractionLimit_spot()`) but there is no sensor/detector model.

### 1.7 Concern Map

| Concern | Realized in |
|---|---|
| CAD-like spacecraft editor (gizmo, picking, selection) | `SpaceCraftEditorNew.cpp`, `EditSpaceCraft.h`, `SpaceCraftDraw.h`, `js/spacecraft_editor/` |
| Spaceship generation — Lua scripts | `EditSpaceCraft.h`, `cpp/apps/OrbitalWar/data/*.lua` |
| Spaceship generation — low-res OBJ sketch | `SpaceCraftFromOBJ.h`, `spaceCraftMeshExport.cpp` |
| Spaceship generation — procedural / blocks | `SpaceCraft2Mesh_blocks.h`, `constructionBlockApp.cpp`, JS `MeshGenerators.js` |
| Component data model | `SpaceCraft.h`, `SpaceCraftComponents.h` |
| Mesh builder (verts/edges/tris/blocks) | `cpp/common/geometry/MeshBuilder2.h`, `js/common_js/MeshBuilder.js` |
| Truss dynamics (elastic FEM) | `TrussDynamics_d.h/.cpp`, `TrussDynamics_f.h`, `python/pyTruss/` |
| GPU / OpenCL solvers | `spaceCraftDynamicsOCL.cpp`, `pyTruss/truss.cl`, `radiosity.cl`, `SpacecraftSimulation.cl` |
| Radiosity / thermal scattering | `Radiosity.h`, `TriangleRayTracer.h`, `python/Radiosity/`, `python/pyScatter/` |
| Monte Carlo radiation scattering | `RayScatter.h`, `Scatterer.h`/`Scatterer2.h` (unfinished) |
| X-ray attenuation | `python/pyScatter/SpacecraftSimulation.cl` |
| MHD / electromagnetic coils | `js/mhd_demo/`, `doc/python/MHD/`, `cpp/libs/KosmoSuite/cpp/elmag.h` |
| Space combat / orbital mechanics | `spaceCombat.h`, `SpaceWorld.h`, `spaceTactics.cpp` |
| Orbital elements, vis-viva, Kepler solver | `SpaceBodies.h` |
| ODE integrators (RKF45, LeapFrog, FIRE) | `ODEintegrator.h`, `DynamicOpt.h` |
| Splines (Hermite, B-spline, SplineManager) | `spline_hermite.h`, `CubicBSpline.h`, `SplineManager.h` |
| Trajectory optimization | `TrajectoryVariation.h`, `python/OrbitalWar/` |
| Nuclear propulsion 1D solvers | `doc/python/Burn1D/` |
| Nuclear fission / neutron transport | `cpp/libs/KosmoSuite/cpp/fissionPulse.h`, `neutronTrace.h` |
| Spherical shock waves | `cpp/libs/KosmoSuite/cpp/sphericalShockWaves.h` |
| Multi-stage launch trajectories | `cpp/libs/KosmoSuite/cpp/SpaceLaunchODE.h` |
| Kinematic solver (slider constraints) | `cpp/common/dynamics/KinematicSolver.h` |
| Encyclopedia of space warfare | `encyclopedia/space_warfare/` (7 chapters) |
| Topical audits (cross-language maps) | `doc/TopicalAudit/` |
| Prioritized TODO list | `doc/ToDos/SpacecraftSimulator.todo.md` |

---

# Part I — File Inventory

## 2. C++ Source Inventory

### 2.1 OrbitalWar applications (`cpp/apps/OrbitalWar/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `SpaceCraftEditorNew.cpp` | Interactive spacecraft editor (newer) | Main editor loop; Lua script loading; 3D picking; gizmo manipulation |
| `spaceCraftEditor.cpp` / `spaceCraftEditor-bak.cpp` | Older interactive editor | (legacy) |
| `spaceCraftDynamics.cpp` | CPU spacecraft dynamics simulator | `SpaceCraftSimulator`, truss sim loop, weapons, damage |
| `spaceCraftDynamicsOCL.cpp` | GPU/OpenCL dynamics simulator | OpenCL-backed truss dynamics |
| `spaceCraftMeshExport.cpp` | Headless mesh export CLI | `-lod sketch\|blocks`, `-o` OBJ, `-svg` 4-view, `-g` tagged sketch, `-t` truss |
| `constructionBlockApp.cpp` | Block-based construction demo / test | Block mesh construction UI |
| `spaceTactics.cpp` | Space combat game | N-body physics, trajectory splines, weapons |
| `SolarSystemMap.cpp` | Solar system map viewer | — |
| `orbitEditor.cpp` | Orbital trajectory editor | — |
| `trussSimBatch.cpp` | Batch truss simulation | — |
| `test_OptContinuousThrust.cpp` | Continuous-thrust trajectory optimization test | — |
| `test_SpaceFlightODE.cpp` | Spaceflight ODE integration test | — |
| `SpaceCraftDynamicsApp.h` | App framework for dynamics | `class SpaceCraftDynamicsApp` |
| `spaceCraftSimulator.h` | CPU simulator orchestrator | `class SpaceCraftSimulator` |
| `spaceCraftSimulatorOCL.h` | OpenCL simulator orchestrator | `class SpaceCraftSimulatorOCL` |
| `data/` | Lua ship scripts (22 files) | `ship_ICF_*`, `ship_NTR_*`, `ship_NFPP_*`, `colony_*` |

### 2.2 Shared spacecraft / orbital headers (`cpp/common/Orbital/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `SpaceCraft.h` | Central spacecraft aggregate root | `class SpaceCraft` — owns vectors of `Node`, `Girder`, `Ring`, `Rope`, `Slider`, `Shield`, `Radiator`, `Tank`, `Thruster`, `Gun`, `Balloon`, `Rock`, `Weld`; `add_*`, `make_*`, `pick()`, `find_mesh_element()`, `checkIntegrity()` |
| `SpaceCraftComponents.h` | Component hierarchy and materials | `ShipComponent`, `StructuralComponent`, `NodeLinker`, `Girder`, `Ring`, `Rope`, `Plate`/`Radiator`/`Shield`, `Modul`/`Tank`/`Balloon`/`Rock`/`Thruster`, `Slider`, `Path`, `SpaceCraftWorkshop` |
| `EditSpaceCraft.h` | Lua C-API bindings for construction | `l_Material`, `l_StickMaterial`, `l_Node`, `l_Girder`, `l_Ring`, `l_Rope`, `l_Slider`, `l_Weld`, `l_Radiator`, `l_Shield`, `l_Tank`, `l_Thruster`, `l_Gun`, `l_Rock`, `fromObj`, `fulfillTag` |
| `SpaceCraft2Mesh2.h` | Full editor/dynamics mesh build (`BuildCraft_blocks`) | `exportSim()` → `TrussDynamics_d`, `BuildCraft_blocks`, `applySliders2sim()`, `sliders2edgeverts()` |
| `SpaceCraft2Mesh_blocks.h` | Simplified CLI mesh build (no sliders/radiators/welds) | `node_to_mesh`, `girder_to_mesh`, `ring_to_mesh`, `slider_to_mesh`, `rope_to_mesh` |
| `SpaceCraft2Truss.h` | Convert SpaceCraft → `Truss` | `toTruss()` |
| `SpaceCraftFromOBJ.h` | Low-res OBJ sketch bridge | `fromObj`, `BuildCraft_sketch`, `writeSpaceCraftSketchOBJ`, `fulfillTag` |
| `SpaceCraftDraw.h` | OpenGL rendering of spacecraft components | Draw girders, rings, plates, sliders |
| `SpaceCraftGUI.h` | ImGui-style editor GUI | Material / component panels |
| `spaceCraftEditorUtils.h` | Editor helper utilities | — |
| `SpaceWorld.h` | Space world: planets, ships, combatants | `class SpaceWorld`, ODE integrator, trajectory prediction |
| `spaceCombat.h` | Weapon types, damage, combat physics | `ProjectileType`, `LaserGunType`, `SpaceGun`, `SpaceSalvo`, `whippleShieldType`, `difractionLimit_spot()` |
| `SpaceBodies.h` | Celestial body definitions, orbital mechanics | `OrbitalElements` (a, e, i, Ω, ω, M), `Orbit` with vis-viva `speed(r,M)`, `true_anomaly()` (iterative Kepler solver), `pointAtEpoch()`, `toPoints()`, `fromString_astorb()` for real asteroid loading |
| `Asteroid.h` | Asteroid / rubble-pile bodies | — |
| `RublePile.h` | Fragmented asteroid dynamics | — |
| `TrajectoryVariation.h` | Trajectory optimization objective | `getTrajectoryVariation()` — minimizes thrust integral along B-spline control points |
| `asteroidEngineering.h` | Asteroid mining / construction | `MineralType`, `RockType`, `manuever_planeChange()` |

### 2.3 Mesh & geometry (`cpp/common/geometry/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `MeshBuilder2.h` | Dynamic mesh builder with dual-mode verts, chunks, blocks | `Mesh::Builder2` — `addCube`, `bridgeFacingPolygons`, `rope`, `wheel`, `ParametricQuadPatch`, `vert_weld`, `vert_collapse`, SDF selection, `bevel`, `extrude`, `plateBetweenEdges` |

### 2.4 Truss dynamics & linear algebra (`cpp/common/dynamics/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `Truss.h` | Truss data structure | `class Truss`, `TrussNode`, `TrussEdge`, `TrussFace` |
| `TrussDynamics_d.h` / `.cpp` | Double-precision truss physics engine | `class TrussDynamics_d` — projective dynamics, 14 solver methods (`LinSolveMethod`), Cholesky, CG, Jacobi, GS, momentum, FIRE, collision buckets, `EdgeVertBond` |
| `TrussDynamics_f.h` | Float-precision variant | `class TrussDynamics_f` |
| `SoftBody.h` | SoftBody with bond force clamping | `fmax` clamping |
| `Cholesky.h` | LDLT decomposition utilities | — |
| `Radiosity.h` | Thermal radiosity solver | `class Radiosity` — `makeCouplingMatrix()`, `processTriangles()` |
| `TriangleRayTracer.h` | Triangle mesh ray tracer | `class TriangleRayTracer` — `addTriangle()`, `fromMesh()`, `getOcclusion()` |
| `Buckets.h` / `BucketUtils.h` | Spatial hash buckets for collision | — |
| `ODEintegrator.h` | ODE integrators | `ODEintegrator` (Euler), `ODEintegrator_RKF45` (Runge-Kutta-Fehlberg 4(5) adaptive) |
| `DynamicOpt.h` / `.cpp` | Dynamics-based optimization | `DynamicOpt` — `move_LeapFrog()` (symplectic), `move_GD()`, `move_MD()`, `move_FIRE()` (Fast Inertial Relaxation Engine) |
| `KinematicSolver.h` | Kinematic solver for slider constraints | `KinematicSystem`, `bsplineInterpolate()`, `sweepSolve()`, `sweepSolveRange()`, LM optimization |
| `LinearElasticity.h` | 3D global stiffness matrix assembly | 6×6 blocks per bond, for static solve or modal analysis |
| `SoftPolyLine2D.h` | 2D deformable polyline | Radial (spring) + angular (bending) forces |
| `SoftPolyLine3D.h` | 3D deformable polyline | Radial, angular (cross-product bending), torsion forces |
| `Chain2D.h` | 2D chain with fixed-length constraints | Iterative relaxation from pivot |
| `RayScatter.h` | Monte Carlo ray scattering | `ScatterMaterial` (mean free path, angular distribution), `RayPath`, `RayScatterWorld` (multi-mesh tracing) |
| `Scatterer.h` | Matrix-based scattering (unfinished) | `ScatterElem`, direction bins — largely abandoned |
| `Scatterer2.h` | Channel-network scattering (unfinished) | `Channel`/`HalfChannel` — buggy, not functional |
| `appliedPhysics.h` | Physical constants & gravity | `centralGravityForce()`, G, AU constants |
| `balistics.h` | Ballistics utilities | — |
| `girders.h` | Girder utilities | — |

### 2.5 Math, Geometry & Splines (`cpp/common/math/`, `cpp/common/geometry/`)

This is a math- and geometry-heavy project. The `cpp/common/math/` and `cpp/common/geometry/` directories contain the foundational types and algorithms used throughout the entire engine.

#### 2.5.1 Core Vector/Matrix Types (`cpp/common/math/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `Vec2.h` | 2D vector template — **also serves as complex number** | `Vec2T<T>` with union `{x,y}`/`{a,b}`/`{i,j}`/`array[2]`; `mul_cmplx()`, `udiv_cmplx()`, `set_mul_cmplx()`, `set_div_cmplx()` for complex arithmetic; `rotate()`, `rotate_taylor2()`, `cross()`, `isBetweenRotations()`; no constructors (POD union for anonymous unions) |
| `Vec3.h` | 3D vector template — workhorse type | `Vec3T<T>` with union `{x,y,z}`/`{a,b,c}`/`{i,j,k}`/`array[3]`; `dot()`, `cross()`, `norm()`, `normalize()`, `mul_cmplx()` (via Vec2); explicit precision conversion; no constructors (POD) |
| `Vec3Utils.h` | Extended Vec3 operations | Helper functions built on `Vec3T` |
| `VecN.h` | N-dimensional vector | `VecNT<T>` for arbitrary-length vectors |
| `VecNm.h` | N-dimensional vector (map-based) | Alternative N-dim vector with map storage |
| `Mat3.h` | 3×3 matrix template | `Mat3T<T>` — `det()`, `inv()`, `transpose()`, `mul()`, `rotX/Y/Z()`, `fromEuler()`, `toEuler()` |
| `Mat4.h` | 4×4 matrix | `Mat4T<T>` — transforms, projections |
| `SMat3.h` | Symmetric 3×3 matrix | Compact symmetric matrix for stress/strain tensors |
| `quaternion.h` | **Quat4T** — universal 4-component container | `Quat4T<T>` with union `{x,y,z,w}`/`{f,e}`/`{p,s}`/`{lo,hi}`/`array[4]`; quaternion ops: `slerp()`, `toMatrix()`, `fromAxisAngle()`; also used as `Quat4i` for edge/tri/chunk/block indices in `MeshBuilder2`; `project_beam_to_sphere()` for trackball rotation |
| `fastmath.h` | Fast math primitives | `sincos_taylor2()`, `rsqrt()`, `clamp()`, `SWAP()`, `sign()`, `sqr()` |
| `functions.h` | Math utility functions | Helper math functions |
| `integerOps.h` | Bit/integer operations | Integer manipulation utilities |
| `gonioApprox.h` | Trigonometric approximations | Fast sin/cos/tan approximations |
| `NumT.h` | Numeric type traits and helpers | Type aliases: `Vec2d`, `Vec2f`, `Vec3d`, `Vec3f`, `Vec3i`, `Quat4d`, `Quat4f`, `Quat4i`, `Mat3d`, `Mat3f` |
| `physics_constants.h` | Physical constants | `const_Graviational`, `c_light`, etc. |

#### 2.5.2 Linear Algebra & Optimization (`cpp/common/math/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `Lingebra.h` / `.cpp` | Dense linear algebra | `LinSolver` (CG, Jacobi, GS, Cholesky), `SparseMatrix` |
| `SparseMatrix.h` | Sparse matrix (CSR-like) | `SparseMatrix` class |
| `SparseMatrix2.h` | Alternative sparse matrix | `SparseMatrix2` class |
| `Cholesky.h` | Cholesky/LDLT decomposition | `CholeskySolver` |
| `FSAI.h` | Factorized Sparse Approximate Inverse | FSAI preconditioner for CG |
| `CG.h` | Conjugate Gradient solver | `CGSolver` |
| `CGNE.h` | CG for normal equations | `CGNESolver` |
| `Opt3d.h` | 3D optimization helpers | Optimization utilities |
| `lineSearch.h` | Line search for optimization | Backtracking, Armijo conditions |
| `optimizer_random.h` | Random/stochastic optimization | Monte Carlo optimization |
| `integration.h` | Numerical integration | Quadrature rules, ODE helpers |
| `approximation.h` | Function approximation | RBF, polynomial, least-squares fitting |
| `GaussianBasis.h` | Gaussian basis sets | Molecular orbital / quantum chemistry basis |
| `RBF2D.h` | Radial basis functions 2D | RBF interpolation |
| `TestFuncND.h` | N-D test functions | Optimization benchmark functions |
| `tresholdFunctions.h` | Threshold/activation functions | Smooth step, sigmoid, etc. |

#### 2.5.3 Splines & Interpolation (`cpp/common/math/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `SplineManager.h` / `.cpp` | Non-uniform Hermite spline manager | `eval()`, `evalUniform()`, `insertPoint()` (placeholder), `removePoint()`, binary search |
| `CubicBSpline.h` | Cubic B-spline basis | `val()`, `dval()`, `ddval()`, `basis()`, `dbasis()`, `ddbasis()` |
| `spline_hermite.h` | Hermite spline basis | `basis()`, `dbasis()`, `ddbasis()`, `curve_point()` |
| `spline_Circle.h` | Circular arc spline | Arc interpolation |
| `spline_triC1.h` | Triangular C¹ spline | Barycentric coordinate splines |
| `general_splines.h` | General spline utilities | Spline helpers |
| `Besier.h` | Bézier curves | Bézier basis and evaluation |
| `radial_splines.h` | Radial splines | Radial basis interpolation |
| `Spline2d.h` | 2D spline | 2D parametric spline |
| `PolyLinear1d.h` | Piecewise linear 1D | Linear interpolation table |
| `PolyLinear2d.h` | Piecewise linear 2D | Bilinear interpolation table |

#### 2.5.4 Geometry (`cpp/common/geometry/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `geom3D.h` | 3D geometric primitives | `Box`, `Sphere3d`, `Ray`, `Plane`, `Line3d`, `Triangle`, intersection tests |
| `geom2D.h` | 2D geometric primitives | `Box2d`, `Circle`, `Line2d`, polygon operations |
| `MeshBuilder2.h` / `.cpp` | Dynamic mesh builder | `Mesh::Builder2` — dual-mode verts, chunks, blocks, topology editing, primitive builders |
| `MeshBuilder.h` | Older mesh builder | Legacy mesh builder |
| `Mesh.h` / `.cpp` | Mesh data structure | `Mesh` class with verts/edges/tris |
| `CMesh.h` | Compact mesh | Lightweight mesh variant |
| `MeshFileFormats.h` | Mesh I/O | OBJ, STL, PLY import/export, `writeSpaceCraftSketchOBJ` |
| `raytrace.h` | Ray tracing primitives | `TriangleRayTracer`, ray-triangle, ray-sphere, ray-box |
| `SDfuncs.h` | Signed distance function functors | `SDF_point2`, `SDF_Sphere`, `SDF_AABB`, `SDF_Cylinder` — composable functor pattern for selection |
| `UVfuncs.h` | Parametric surface generators | `SphereUVfunc`, `ConeUVfunc`, `ParabolaUVfunc`, `TorusUVfunc`, `HarmonicTubeUVfunc`, `NACA4digitUVfunc`, `getUVFuncNormal()` — (u,v)→Vec3f mapping for hull/nozzle generation |
| `Solids.h` | Platonic solid primitives as static CMesh | Tetrahedron, Octahedron, Cube (with per-face normals/ups), RhombicDodecahedron, Icosahedron — zero-allocation static arrays |
| `ConstructionBlock.h` | Solid-node truss construction system | `ConstructionBlock` (cube node with BlockFace slots), `BlockBuilder`, `ConstructionBlockToMeshBuilder`, `cubeIndex3D()`, `mapFaces()` — ZomeTool-inspired solid connectors for rigid trusses |
| `Selection.h` | Dual-storage selection system | `Selection` (Vec + HashMap for ordered + O(1) lookup), `SelectionBanks` (multiple named selections), `selectByPredicate()` with C++20 ranges |
| `IntersectionCurve.h` | Intersection curves | Mesh-mesh intersection |
| `Voronoi.h` / `.cpp` | Voronoi diagram | Voronoi tessellation |
| `Zome.h` | Rigid construction graph (next-gen) | `rigidbuild::Construction` with `NodeType`/`StrutType`/`SlotDef`, `previewGrow()`/`commitGrow()`/`growOrbit()`, `makeSymmetryOp()` — standalone slot-and-connector system with symmetry handling |
| `RotationMesh.h` | Rotation mesh | Surface of revolution generation |

#### 2.5.5 Other Math (`cpp/common/math/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `elliptic_integral.c` / `.h` | Complete elliptic integrals K(m), E(m) | Used by MHD Biot-Savart coil field calculation |
| `Fourier.h` | FFT / DFT | Fourier transform utilities |
| `Noise.h` / `.cpp` | Perlin/value noise | Procedural noise generation |
| `Convex2d.h` / `.cpp` | 2D convex hull | `convexHull()`, hull operations |
| `Convex3d.h` | 3D convex hull | 3D convex hull computation |
| `Camera.h` | Camera model | View/projection matrices, orbit, pan |
| `MultipoleGrid.h` / `Multipoles.h` | Multipole expansion | Fast multipole method for N-body |
| `PotentialFlow.h` | Potential flow | Vortex-lattice, panel methods |
| `NN.h` | Neural network | Simple NN for function approximation |
| `pixMapFractal.h` | Fractal pixel map | Fractal generation |
| `spaceFillingCurves.h` | Space-filling curves | Morton/Z-order indexing |
| `warpFunction2D.h` | 2D warp functions | Image/surface warping |

#### 2.5.6 Design Decision: Vec/Quaternion for Rust Migration

The current C++ vector/matrix types have several distinctive design properties that must be considered when porting to Rust:

**Key properties of existing C++ types:**
- **POD unions** — `Vec2T`, `Vec3T`, `Quat4T` use anonymous unions with multiple named aliases (`{x,y}`/`{a,b}`/`{i,j}` for Vec2; `{x,y,z,w}`/`{f,e}`/`{p,s}`/`{lo,hi}` for Quat4). This enables zero-cost reinterpretation of the same bytes for different purposes.
- **No constructors** — Deliberately omitted to allow use inside anonymous unions (critical for `MeshBuilder2`'s `VertT` dual-mode layout). Brace-initialization: `Vec3d{1,2,3}`.
- **Vec2 as complex number** — `mul_cmplx()`, `udiv_cmplx()`, `set_div_cmplx()` implement complex arithmetic directly on Vec2. `rotate(phi)` is complex multiplication by `e^{iφ}`. No separate complex number type needed.
- **Quat4T as universal 4-component container** — `Quat4i` is used for edge indices `{a,b,type,flags}`, triangle indices `{a,b,c,chunkIndex}`, chunk descriptors `{i0_strips,i0_edges,n,type}`, block snapshots `{nVerts,nEdges,nTris,nChunks}`. `Quat4d` is used for actual rotation quaternions. The `{f,e}` union member packs force+energy in physics code.
- **Template-based** — `Vec3T<double>` (Vec3d), `Vec3T<float>` (Vec3f), `Vec3T<int>` (Vec3i) share the same code.
- **Explicit precision conversion** — `operator Vec3T<float>()` is explicit to prevent accidental precision loss.

**Rust migration options:**

1. **Port existing types to Rust** — Use `#[repr(C)]` structs with union-like access via methods or macros. Rust unions are unsafe, but the reinterpretation patterns can be encapsulated in safe wrappers. Pros: preserve the dual-use patterns (Vec2=complex, Quat4=container), no external dependency. Cons: requires unsafe for union access, more boilerplate.

2. **Use existing Rust crates** (e.g., `cgmath`, `nalgebra`, `glam`, `mint`) — These provide Vec2/Vec3/Vec4/Quaternion types. Pros: well-tested, ecosystem-compatible. Cons: none support the union-based reinterpretation pattern; Vec2 doesn't double as complex number; Quat4i-as-index-container pattern would need a separate type; would require extensive refactoring of all code that relies on union aliases.

3. **Hybrid approach** — Use existing crates for standard vector math (Vec3f, Vec3d, Mat3, Quaternion), but define custom thin-wrapper types for the specialized uses (Quat4i for indices, Vec2+complex ops). Pros: leverage tested code for standard ops, preserve domain-specific patterns. Cons: two sets of types to maintain, conversion boilerplate.

4. **Lightweight custom types** — Define minimal `#[repr(C)]` structs with only the fields and methods actually used. No union magic — instead use explicit accessor methods (`x()`, `y()`, `a()`, `b()` for Vec2). Pros: safe Rust, no external deps, full control. Cons: more verbose access patterns, need to implement all math ops.

**Recommendation:** This is an important design decision that should be deferred until the first Rust crate is being implemented. The key question is whether the union-based reinterpretation pattern (which is pervasive in `MeshBuilder2`) can be replaced with a safer pattern in Rust, or whether the performance and ergonomics of zero-cost reinterpretation justify `unsafe` usage. The Vec2-as-complex pattern is elegant and should be preserved in some form regardless of the choice.

### 2.6 OpenCL shared kernels (`cpp/common_resources/cl/`)

| File | Kernels | Purpose |
|---|---|---|
| `spacecraft.cl` | `test_enque`, `coupling_matrix` | Truss simulation helpers; radiosity coupling matrix |
| `radiosity.cl` | `occlusion_matrix`, `coupling_matrix` | Brute-force ray-triangle occlusion and view-factor coupling |

### 2.7 Combat models (`cpp/common/CombatModels/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `SpaceCombatLib.cpp` | Space combat shared library | (paired with `spaceCombat.h`) |

### 2.8 KosmoSuite — Nuclear & Space Physics Library (`cpp/libs/KosmoSuite/`)

Physics simulation suite for space and nuclear phenomena. Provides shared library with C API for Python/ctypes access.

| File | Role | Key Classes / Functions |
|---|---|---|
| `cpp/fissionPulse.h` | Nuclear fission pulse model | Cross-sections, generation rate, spontaneous fission, neutron multiplication, energy release; RKF45 integration of assembly radius/velocity/fuel/neutrons/energy |
| `cpp/neutronTrace.h` | Monte Carlo neutron transport | `NuclearMaterial` (fission/capture cross-sections, mean free path), `NeutronTrace` (multi-layer ray tracing) |
| `cpp/neutronTraceHomogeneous.h` | Simplified neutron transport | Homogeneous medium approximation |
| `cpp/sphericalShockWaves.h` | Spherical shock wave utilities | Stub / utilities |
| `cpp/shockWavesSpherical.h` | Spherical shock wave propagation | Compressible material EOS, adiabatic shock |
| `cpp/SpaceLaunchODE.h` | Multi-stage launch trajectory | Control-point optimization, drag coefficients |
| `cpp/elmag.h` | Electromagnetic fields | Biot-Savart for coils, Lorentz force on charged particles |
| `cpp/Nbody.h` | N-body gravitational simulation | — |
| `cpp/ShipAccel.h` | Constant-thrust trajectory | Acceleration along velocity direction |
| `cpp/trajectory.h` | Trajectory interpolation | Binary search utilities |
| `KosmoSuite.cpp` | C API wrapper for Python/ctypes | Exports all modules as C functions |

### 2.9 Encyclopedia of Space Warfare (`encyclopedia/space_warfare/`)

Primary design reference for weapon physics, propulsion, defense, and ship construction.

| Document | Contents |
|---|---|
| `00_Overview.md` | Space warfare overview — weapon categories, propulsion, defense |
| `01_Tactics.md` | Tactical doctrine — long-range vs close-range, time-to-contact, maneuver |
| `02_Weapons.md` | Weapon systems: gas lasers, excimer, plasma-dynamic, nuclear-pumped, X-ray lasers, particle beams, solid projectiles, guided missiles, EMP |
| `03_Defense.md` | Defense: Whipple shields, armor, active defense |
| `04_Propulsion.md` | Propulsion: chemical, nuclear thermal, nuclear pulse (Orion), fusion magnetic nozzles (tokamak, magnetic mirror, Polywell), solar sails, magnetic sails, electrodynamic tethers |
| `05_Ship_construction.md` | Ship construction principles — structural, thermal, radiation shielding |
| `07_Physical_model_and_equations.md` | Physical equations: orbital mechanics, rocket equation, power/thrust/exhaust velocity, damage models, radiation, heat transport |

### 2.10 Other engine dependencies

(Math and geometry types are now fully inventoried in §2.5 above.)

- `cpp/common/dataStructures/arrayAlgs.h` — permutations, sorting
- `cpp/common_SDL/SDL2OGL/*.h` — `AppSDL2OGL`, `Draw3D`, `Plot2D`
- `cpp/common/resources/LuaHelpers.h` — Lua binding utilities
- `cpp/common/utils/testUtils.h` — regression helpers

---

## 3. JavaScript / Web Source Inventory

The web-based editor lives under `js/spacecraft_editor/` and is an **integral** part of the design workflow.

| File | Role |
|---|---|
| `index.html` | Main editor page |
| `js/main.js` | App controller: binds engine, renderer, GUI, worker |
| `js/SpaceCraftEngine.js` | Central engine: `rebuildMesh()`, `processCommands()`, `runScript()`, worker management |
| `js/SpaceCraft.js` | JS port of component model: `Node`, `Girder`, `Rope`, `Plate`, `Ring`, `Slider`, `SpaceCraft`, `Path` with `bsplineInterpolate()` |
| `js/SpaceCraft2Mesh.js` | `BuildCraft_blocks_js` — block-based mesh generation; slider `pAttach` + `weldDist`; `BuildCraft_aux_js` debug path viz |
| `js/SpaceCraftRenderer.js` | WebGL rendering of components |
| `js/SpaceCraftWorkshop.js` | Material / type catalog |
| `js/SpaceCraftWorker.js` | Web Worker for Lua/JS script execution |
| `js/GUI.js` | Editor UI: gizmos, selection, property panels |
| `js/MeshGenTestGUI.js` | Interactive playground for UV mesh generators |
| `js/MeshGenerators.js` | UV mesh generators: `TubeSheet`, `SlabTube`, `ParabolaSheet`, `ParabolaSlab`, `ParametricParabolaPatch`, `TorusSheet`, `QuadSheet`, `QuadSlab`, `TubeSheetBond` |
| `js/MeshesUV.js` | UV surface functions: `ConeUVfunc`, `UV_slab`, `ParabolaUVfunc`, `slabEdges` |
| `js/constructionBlockTests.js` | Test harness including nozzle/damper prototype |
| `js/common_js/MeshBuilder.js` | Full JS port of `Mesh::Builder2` (2017 lines) |
| `js/common_js/SplineCubic.js` | `bsplineInterpolate()` — cubic B-spline for slider paths |
| `js/mhd_demo/` | MHD plasma nozzle WebGL demo: `physics.js`, `render.js`, `ui.js`, `index.html` |

---

## 4. Python Source Inventory

### 4.1 Truss dynamics & GPU solvers (`python/pyTruss/`)

| File | Role | Key Classes / Functions / Kernels |
|---|---|---|
| `truss.py` | Truss data structure + graph coloring | `Truss` class; `build_grid_2d()`; `color_graph()` (Luby's MIS) |
| `truss_solver.py` | CPU solver suite | `TrussSolver` — `solve_vbd`, `solve_direct`, `solve_cholesky`, `solve_iterative_momentum`, `solve_iterative_chebyshev`, `solve_jacobi_diff/fly`, `solve_gs_diff/fly`; `estimate_iterative_spectral_radius()` |
| `truss_solver_ocl_new.py` | GPU solver (new) | `TrussSolverOCL` extends `OpenCLBase`; `solve_vbd_serial`, `solve_jacobi_fly`, `solve_jacobi_diff` |
| `truss_solver_ocl.py` | GPU solver (older) | Standalone `TrussSolverOCL`; `build_vbd_chunks()`; `_init_pd_system()` |
| `truss_ocl.py` | Older GPU solver (legacy) | — |
| `truss.cl` | 12 OpenCL kernels | `jacobi_iteration_sparse`, `gauss_seidel_iteration_colored`, `jacobi_iteration_sparse_local`, `vbd_vertex_chunk`, `vbd_vertex_serial`, `jacobi_iteration_diff_serial`, `pd_momentum_mix_serial`, `jacobi_fly`, `GS_fly`, `jacobi_diff`, `GS_diff`, `precompute_dRHS`/`precompute_dRHS_d` |
| `projective_dynamics.py` | Projective dynamics setup (CPU) | `make_pd_Aii0`, `make_pd_matrix`, `make_pd_rhs`, `solve_pd` |
| `sparse.py` | Sparse neighbor operations | `build_neighbor_list`, `neigh_stiffness`, `make_Aii`, `dot_sparse`, `jacobi_iteration_sparse`, `linsolve_Jacobi_sparse`, `color_graph` |
| `IterativeLinearSolvers.py` | Iterative solver theory | `get_iteration_matrix`, `jacobi_step`, `gauss_seidel_step`, `chebyshev_accelerator`, `momentum_accelerator` |
| `run_vbd_cloth.py` | Cloth simulation test | CPU+GPU cloth, trajectory tracking, graph coloring visualization |
| `test_*.py` | Convergence / coloring tests | `test_Chebyshev_accel`, `test_graph_coloring`, `test_Jacobi_Chebyshev_convergence` |

### 4.2 Radiosity & scattering (`python/Radiosity/`, `python/pyScatter/`)

| File | Role |
|---|---|
| `Radiosity/Radiosity.py` | 2D radiosity solver |
| `Radiosity/Radiosity3D.py` | 3D radiosity: face rasterization, view factors, thermal balance |
| `Radiosity/TriangleOcclusionRaytracer.py` | OpenCL triangle occlusion wrapper |
| `Radiosity/PolygonRasterization.py` | Hex grid polygon rasterizer (`HexRasterizerNP`) |
| `Radiosity/OctahedralSphereMaping.py` | Octahedral direction encoding |
| `pyScatter/SpacecraftGeometry.py` | Procedural spacecraft test geometry |
| `pyScatter/SimulationPipeline.py` | Radiosity + occlusion + temperature pipeline |
| `pyScatter/xray_sim.py` | Monte Carlo X-ray simulation (tubes + triangles) |
| `pyScatter/AttenuationTest.py` | X-ray attenuation pipeline test |
| `pyScatter/cl/SpacecraftSimulation.cl` | `compute_occlusion`, `compute_occlusion_tiled`, `compute_attenuation` kernels |

### 4.3 Orbital mechanics & trajectory optimization (`python/OrbitalWar/`)

| File | Role |
|---|---|
| `spacetactics.py` | Space tactics / combat model wrapper |
| `trajectoryOptmization.py` | OpenCL trajectory optimization host |
| `trajectoryOptmization.cl` | Trajectory evaluation kernels |
| `test_trajectoryOptmization.py` | Test harness |

### 4.4 MHD / Plasma physics (`doc/python/MHD/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `inductance_core.py` | Core inductance & B-field library | `MU0`, `field_loop_rz()` (Biot-Savart for circular loop on grid), `coil_axis_Bz()`, `calc_mutual_inductance()`, `calc_self_inductance()`, `build_inductance_matrix()`, `generate_parabolic_nozzle()` |
| `demo_plasma_dynamics_flux.py` | Dynamic plasma coil simulation | Euler integration with Lorentz + gas pressure forces; flux conservation |
| `demo_coil_motion_flux.py` | Coil motion with flux conservation | argparse CLI, parabolic nozzle generation, geometry visualization |
| `demo_plasma_sphere_flux.py` | Plasma sphere expansion | Adiabatic expansion, flux conservation |
| `demo_gauss_gun_flux.py` | Gauss gun (coilgun) simulation | Flux-conservation-based coilgun model |
| `demo_diamagnetic_dipole_bubble.py` | Diamagnetic dipole bubble | Plasma bubble in magnetic field |
| `demo_dipole_gemini.py` / `demo_dipole_gemini2.py` | Dipole field demos | — |
| `MHD_plots.py` | MHD visualization utilities | — |
| `check_B_consistency.py` | B-field validation | Consistency checks |
| `check_B_kernels.py` | B-field kernel validation | — |
| `fast_eliptke_Abramowitz.py` | Fast elliptic integrals | Abramowitz & Stegun approximations for K(m), E(m) |
| `vector_potential_coil.py` | Vector potential computation | For coil fields |

### 4.5 Space combat Jupyter notebooks (`projects/SpaceCombat/`)

| File | Role |
|---|---|
| `ch1_basics.ipynb` | Orbital mechanics basics — delta-v, maneuvers |
| `Manueverability.ipynb` | Spacecraft maneuverability analysis |
| `Weapons.ipynb` | Weapon performance calculations |
| `Industry.ipynb` | Space industry/economy model |
| `MISO_paper_draft.ipynb` | MISO (Multi-Input Single-Output) paper draft for space combat |
| `UsefulCharts.ipynb` | Reference charts for combat parameters |
| `py/` | Python support modules for notebooks |

### 4.6 Other parallel / physics Python testbeds

| Directory | Role |
|---|---|
| `python/constrain_solver.py` | Conjugate gradient (`SolveCG`) for constraint satisfaction |
| `python/try_CG.py` | CG experiments |
| `python/particleCollisions2D/` | Particle collision with OpenCL (`constrains.cl`) |
| `python/EulerianImpacFluid/` | Eulerian compressible-fluid solver with OpenCL |
| `python/pyRay/` | Ray tracing primitives and scene (`operations.cl`, `primitives.cl`, `rayScene_basic.cl`) |
| `python/pySimE/space/Rocket.py` | Rocket / propulsion helpers |
| `python/pyShock/` | Shock / detonation physics |
| `python/pyMolecular/OCL/` | Molecular dynamics on GPU |
| `python/pyCombatModels/` | Combat models: `SpaceCombat.py`, `AirCombat.py` |
| `python/pySimE/space/` | Rocket propulsion (`Rocket.py`), Orion project ballistics (`OrionProjectBalistic.py`), orbital transfer optimization experiments |

### 4.7 Nuclear propulsion 1D solvers (`doc/python/Burn1D/`)

| File | Physics |
|---|---|
| `implosion_solver.py` / `implosion.py` | Spherical implosion, Von Neumann-Richtmyer, DT fusion rate, neutron diffusion |
| `neutron_diffusion_solver.py` | Multi-group neutron diffusion with burnup, k_eff |
| `euler_tube_solver.py` | 1D Euler equations, Rusanov flux, nozzle flow |
| `pulsejet_solver.py` | Lagrangian 1D pulsejet with 5-species combustion |
| `wave_tube_solver.py` | Lagrangian acoustic wave, velocity Verlet |

---

## 5. OpenCL / GPU Kernels (Overview)

| Kernel file | Main kernels | Domain |
|---|---|---|
| `python/pyTruss/truss.cl` | `jacobi_iteration_sparse`, `gauss_seidel_iteration_colored`, `vbd_vertex_chunk`, `vbd_vertex_serial`, `jacobi_fly`, `GS_fly`, `pd_momentum_mix_serial`, `precompute_dRHS` | Truss dynamics (projective dynamics) |
| `python/pyScatter/cl/SpacecraftSimulation.cl` | `compute_occlusion`, `compute_occlusion_tiled`, `compute_attenuation` | Radiation occlusion + X-ray attenuation |
| `cpp/common_resources/cl/radiosity.cl` | `occlusion_matrix`, `coupling_matrix` | Thermal radiosity coupling |
| `cpp/common_resources/cl/spacecraft.cl` | `coupling_matrix` (with local-memory triangle cache) | Shared radiosity / truss helpers |
| `python/OrbitalWar/trajectoryOptmization.cl` | Trajectory eval | Continuous-thrust trajectory optimization |
| `python/particleCollisions2D/constrains.cl` | `updateJacobi_neighs`, `updateCollisonNeighbors` | Constraint-based particle collision |
| `python/pyRay/cl/*.cl` | `operations`, `primitives`, `rayScene_basic` | Ray tracing on GPU |
| `python/EulerianImpacFluid/EulerianImpacFluid.cl` | Eulerian fluid | Compressible flow |

---

## 6. Design Documents

### 6.1 SpaceCrafting (`docs/SpaceCrafting/`)

| Document | Contents |
|---|---|
| `Codebase_Reference_Map.md` | **Comprehensive navigation document** covering all subsystems (component model, mesh gen, truss dynamics, radiosity, MHD, combat) |
| `SpaceCrafting.md` | Architectural overview: layers, components, Lua interface, anchoring |
| `SpaceCrafting_new.md` | Newer version of crafting design |
| `SpaceCraftingWithBlocks.md` / `_new.md` | Block-based construction |
| `SpaceCraftConstructionProblems.md` | WIP: telescopic damper, parabolic dishes, plates, welds, selection/SDF |
| `SpaceCrafting_cpp_devnotes.md` | C++ development notes |
| `spaceCraft_mesh_export_cli.md` | Mesh export CLI docs |
| `SpaceCraft_web.md` / `_new.md` | Web editor docs |
| `SpaceCraft_simulation_javascript.md` | JS simulation version |
| `SpaceCRaft_LODs.chat.md` | LOD discussion |
| `SpaceCraft_gen_web_2025_12_29.md` | Recent web generation notes |

### 6.2 Space Tactics (`docs/SpaceTactics/`)

| Document | Contents |
|---|---|
| `SpaceTactics.md` | Space tactics game design |
| `spaceCombat.md` | Combat mechanics: weapons, shields, damage |
| `SpaceWorld.md` | Space world: bodies, physics |
| `SpaceBodies.md` | Celestial body definitions |
| `appliedPhysics.md` | Applied physics for combat |
| `SplineManager.md` | Trajectory spline management |
| `asteroidEngineering.md` | Asteroid engineering concepts |

### 6.3 Truss / Mesh docs (`docs/TrussGeneration/`)

| Document | Contents |
|---|---|
| `MeshBuilder2.md` | `Mesh::Builder2` dynamic mesh builder |
| `ConstructionBlock.md` | Construction block system |
| `truss_low_to_hi.md` | Low-res to high-res truss conversion |

### 6.4 Biot-Savart / MHD (`docs/BiotSavart/`)

| Document | Contents |
|---|---|
| `MHD_Plasma_Nozzle_webgl.md` | WebGL MHD plasma nozzle design document |
| `MHD_Plasma_Nozzle_webgl_implementation_plan.md` | Implementation plan for browser-based MHD demo |
| `PotentialFlow.md` | Potential flow theory |
| `AeroPotentialFlow_simulation_javascript.md` | Vortex-lattice potential flow |

### 6.5 Radiosity & Ray Tracing (`docs/RadiosityRaytracing/`)

| Document | Contents |
|---|---|
| `ScatteringSolverComparison.md` | Comparison: `Scatterer.h` (matrix) vs `Scatterer2.h` (channel) |
| `RadiosityAndScatteringOverviewDiscussion.md` | Full review of all scattering/radiosity files, status, gaps |
| `TriangleOcclusionRaytracer.md` | Design plan: GPU occlusion, broad-phase/narrow-phase hierarchy |
| `SphereSampling.md` | Icosahedral diamond mapping for S² sampling (direction discretization) |

### 6.6 Other key documents

| Document | Contents |
|---|---|
| `doc/OrbitalWar_wiki.md` | Wiki-style overview with problem statements: ship building, truss dynamics, damage, radiation, MHD, orbits |
| `doc/ToDos/SpacecraftSimulator.todo.md` | 476-line prioritized TODO: P0 (bond breaking, self-collision), P1 (projectile damage, pipes, sliders), P2 (MHD integration, radiosity integration, Burn1D coupling), P3 (JS editor tasks) |
| `doc/VertexBlockDescent.md` | VBD algorithm documentation (19KB) |
| `doc/NumricalStabilityLinearSolvers.md` | Stability analysis of iterative linear solvers |
| `doc/RayTracing.md` | CPU vs OpenCL implementation comparison for radiosity coupling |
| `doc/python/Burn1D/PipeValvelesEngine.md` | Valveless pulse engine design (43KB) |
| `doc/python/Burn1D/RadiationTransferSpherical.md` | Spherical radiation transfer for nuclear explosions (72KB) |
| `doc/python/Burn1D/SphericalImplosion.md` | Spherical implosion design document |
| `doc/python/MHD/doc/MHD_Plasma_Nozzle_Simulation.md` | MHD plasma nozzle simulation design: cylindrical MHD, flux conservation, stability |
| `doc/python/MHD/doc/MHD_Plasma_Nozzle_python.md` | Python MHD nozzle implementation notes |
| `doc/TopicalAudit/` | Cross-language topical audits: `spacecraft-design-combat.md`, `orbital-mechanics-trajectory.md`, `soft-body-truss-dynamics.md`, `radiosity-raytracing-scattering.md`, `mhd-plasma.md` |

### 6.7 Python pyTruss docs (`python/pyTruss/`)

| Document | Contents |
|---|---|
| `ARCHITECTURE.md` | Old vs new solver architecture |
| `IMPLEMENTATION_SUMMARY.md` | Design summary of new solver |
| `README_new_solver.md` | Usage guide |
| `Vivace_graphColoring_GaussSeidel.md` | Graph coloring for parallel GS |

### 6.8 Python pyScatter docs (`python/pyScatter/`)

| Document | Contents |
|---|---|
| `MonteCarloScattere.md` | Monte Carlo scattering physics, geometry, pipeline (85K) |
| `README.md` | pyScatter overview |

---

# Part II — Algorithm & Physics Analysis

## 7. Spacecraft Component Model & Editor

### `cpp/common/Orbital/SpaceCraft.h` — Aggregate Root

**Algorithms:**
- **Component aggregation** — `SpaceCraft` owns typed vectors (`nodes`, `girders`, `rings`, `ropes`, `sliders`, `shields`, `radiators`, `tanks`, `thrusters`, `guns`, `balloons`, `rocks`, `welds`). Maintains `build_order` to ensure structural components are meshed before dependents (e.g., sliders attached to girders).
- **Ray picking** — `pick()` ray-casts against girders/ropes (line-distance) and shields/radiators (quad intersection). Returns closest hit and sets `pickedTyp`.
- **Mesh element reverse lookup** — `find_mesh_element()` maps a truss vertex/edge/chunk index back to its owning component by scanning `pointRange`/`stickRange`/`chunkRange` intervals — O(n_components) linear scan.
- **Integrity checking** — `checkIntegrity()` validates bound-node pointers.

**Math:** Ray-line distance: `d = |(p - a) × (p - b)| / |b - a|`. Ray-quad intersection: solve for `u`, `v` in the plane basis and test bounds.

### `cpp/common/Orbital/SpaceCraftComponents.h` — Component Hierarchy

**Algorithms:**
- **Polymorphic component kind** — `ComponetKind` enum maps component types to ints for Lua dispatch and picking.
- **Structural component ranges** — `StructuralComponent` stores `pointRange`/`stickRange`/`chunkRange` index intervals into flat truss arrays; enables O(1) ownership checks via range comparison.
- **Slider / path** — `Slider` inherits `Node`; `Path` stores ordered truss vertex indices and `cur` parameter. `Slider::move()` is a **PD-controlled actuator**: drives toward `speed` with `Kdv` stiffness, clamped by `forceMax` and `powerMax`.
- **Deferred import** — `DEFERRED_I`/`DEFERRED_F` sentinels for partial OBJ/sketch import; components are skipped in blocks LOD until Lua `fulfillTag` resolves them.

**Math:** Slider PD control: `force = Kdv · (targetSpeed - actualVel)`, clamped to `forceMax` and `power = force · vel` limited by `powerMax`.

### `cpp/common/Orbital/EditSpaceCraft.h` — Lua Construction API

**Algorithms:**
- **Lua C-function wrappers** — Each `l_<Component>` parses a Lua table, creates the component via `SpaceCraft::add_*` / `make_*`, and returns the ID.
- **Ring fitting** — `make_Ring2()` fits a circle through 3 points (`circle_3point`) and uses `intersect_RingGirder()` for anchor points on existing girders.
- **OBJ import bridge** — `fromObj`, `fromObjString`, `fulfillTag`, `printDeferred` wrap `SpaceCraftFromOBJ.h`; support `pos`, `rot`, `scale`, `base` transform opts.
- **Global singletons** — `theSpaceCraft`, `theLua`, `workshop`, `radiositySolver` are globals for script access.

### `cpp/common/Orbital/SpaceCraftDraw.h` & `SpaceCraftGUI.h` — Editor Rendering & UI

**Algorithms:**
- **OpenGL component rendering** — Draws girders as boxes/cylinders, rings as wheels, plates as quads, nodes as small spheres.
- **Editor gizmo / picking** — 3D picking supported by `SpaceCraft::pick()`; gizmo manipulation for translation/rotation of selected components.

### `js/spacecraft_editor/js/GUI.js` & `main.js` — Web Editor

**Algorithms:**
- **Web-based CAD editor** — `GUI.js` provides gizmos, selection, property panels; `main.js` wires engine, renderer, and worker.
- **Command-based history** — `SpaceCraftEngine::processCommands()` executes incremental commands (add/remove/modify components) and rebuilds the mesh.
- **Web Worker script execution** — `SpaceCraftWorker.js` runs user scripts off the main thread; `SpaceCraftEngine::runScript()` resets state and posts code to the worker.

---

## 8. Spaceship Generation Pathways

The codebase supports **multiple complementary ways** to create a spacecraft. The editor is not a post-process — it is the primary design tool.

### 8.1 Lua Scripting (Design-by-Code)

**Where:** `EditSpaceCraft.h` + `cpp/apps/OrbitalWar/data/*.lua`

**Algorithms:**
- **Declarative component construction** — Lua tables define `Material`, `Node`, `Girder`, `Ring`, `Rope`, `Slider`, `Shield`, `Radiator`, `Tank`, `Thruster`, `Gun`, `Rock`.
- **Script-driven assembly** — `SpaceCraft::make_*` methods place components and store them in `build_order`.
- **Fulfill-tag workflow** — For OBJ-imported sketches, Lua calls `fulfillTag` to set high-res parameters (cross-section, `nseg`, etc.) before blocks LOD mesh build.

**Math:** `Girder` placement: linear interpolation between two nodes; `Ring2`: circle fit through 3 anchor points; `Slider`: parametric position `calong` along a structural component side.

### 8.2 CAD-like Editor with Gizmo & Selection (C++ and JS)

**Where:** `SpaceCraftEditorNew.cpp` (C++), `js/spacecraft_editor/` (Web)

**Algorithms:**
- **3D picking** — Ray casting against girders/ropes (line distance) and plates (quad intersection).
- **Selection banks** — In JS `MeshBuilder.js`, `SelectionBanks` with SDF-based selection for mesh editing.
- **Gizmo manipulation** — Translate/rotate selected components or groups.
- **Command history** — Incremental `processCommands()` in JS engine.

### 8.3 Low-Res OBJ Sketch Import

**Where:** `SpaceCraftFromOBJ.h`

**Algorithms:**
- **Layout-only OBJ parsing** — Reads `v` (vertices → `Node`), `l` (polylines → chained girders unless tagged `rope:`/`path:`/`powerline:`), `f` (quad faces → `Shield`/`Radiator` by matching opposite girder edges).
- **Workshop tags via `usemtl`** — e.g., `usemtl girder:GS1_long` carries token for later `fulfillTag`.
- **Round-trip sketch OBJ** — `writeSpaceCraftSketchOBJ` exports topology + tags for re-import.
- **Sketch LOD** — `BuildCraft_sketch` emits bare edges + `plate2quad` tris for visualization only (not sim-ready).

### 8.4 Block-Based / Procedural Generation

**Where:** `SpaceCraft2Mesh_blocks.h`, `constructionBlockApp.cpp`, JS `MeshGenerators.js` / `MeshesUV.js`

**Algorithms:**
- **Blocks LOD** — Converts logical components to truss/cube meshes: nodes → cubes, girders → bridged trusses, rings → wheels, ropes → cable segments.
- **UV surface generators** — `TubeSheet`, `SlabTube`, `ParabolaSheet`, `ParabolaSlab`, `ParametricParabolaPatch`, `TorusSheet`, `QuadSheet`, `QuadSlab`, `TubeSheetBond` create parametric surfaces for nozzles, dampers, dishes.
- **Nozzle/damper prototype** — JS `constructionBlockTests.js` builds hexagonal outer tube + triangular inner tube (telescopic damper) + parabolic pusher-plate / plasma nozzle dish.

### 8.5 From Low-Res Mesh to Truss Dynamics

**Where:** `SpaceCraft2Mesh2.h` / `SpaceCraft2Truss.h`

**Algorithms:**
- **Component → truss conversion** — `BuildCraft_blocks` iterates components and calls `*_to_mesh` helpers to populate `Mesh::Builder2`.
- **Export to simulation** — `exportSim()` converts `Mesh::Builder2` → `TrussDynamics_d` with material mass/stiffness.
- **Slider constraints** — `applySliders2sim()` creates `EdgeVertBond` constraints between slider anchor and rail vertices.

---

## 9. Mesh Generation & Conversion

The mesh editing system is the **core CAD backend** of the spacecraft editor. It enables scriptable, interactive mesh editing with rich functionality while maintaining high performance and minimal memory overhead. This is one of the most carefully tuned subsystems in the project and presents significant challenges for Rust migration.

### 9.1 `MeshBuilder2.h` — Dynamic Mesh Builder (Core Editing Engine)

**Where:** `cpp/common/geometry/MeshBuilder2.h` (692 lines header) + `MeshBuilder2.cpp` (113k lines implementation)

**Design philosophy:** Flat array storage, index-based references (no pointers), cache-friendly, serializable. Merges functionality from several legacy mesh classes (`MeshBuilder.h`, `Truss.h`, `OMesh`, `GLMeshBuilder`).

**Key data structures:**

- **`VertT<T>` — Dual-Mode Vertex (64 bytes)** — A union that serves two purposes in the same memory:
  - *Static/render mode*: `pos` (Vec3d, 24B) + `nor` (Vec3d, 24B) + `uv` (Vec2d, 16B) for GPU upload.
  - *Dynamic/edit mode*: `pos` (Vec3d, 24B) + `flags` (int32, alive/boundary/selected bits) + `uid` (int32, unique ID) + `chunk` (int32, owning chunk index) + `i0ngVert/i0ngEdge/i0ngPoly` (int16 each, neighbor list offsets).
  - Switching modes costs nothing — just reinterpret the same 64 bytes. No extra arrays, no separate type.
  - The `lo`/`hi` (Quat4d × 2) union member provides float4-aligned access for GPU upload (`export_pos`).
  - **Rust challenge:** Rust unions require `unsafe` for field access. The dual-mode reinterpretation pattern is pervasive — every vertex access in dynamic mode reads `flags`, `uid`, `chunk` from what is `nor`/`uv` memory in static mode. In Rust, this would require either `unsafe` union access encapsulated in safe wrappers, or separate vertex types with conversion (doubling memory or requiring copies).

- **Edges** — `Quat4i {a, b, type/adjFace2, type/aliveFlags}`. Edge endpoints plus optional type or adjacent face info in `.w`. In dynamic mode, bit 0 of `.w` is the alive flag. The `{lo, hi}` union member lets `Quat4i` masquerade as an edge endpoint pair via `.lo.{i,j}`.

- **Tris** — `Quat4i {a, b, c, chunkIndex}`. Triangle vertex indices plus back-reference to owning polygon chunk. In dynamic mode, bit 0 of `.w` doubles as alive flag.

- **Chunks & Strips — Polygon Representation** — Variable-length polygons without per-polygon heap allocation:
  - `chunks[]`: `Quat4i {i0_strips, i0_edges, nVerts, type}`. Each chunk describes a polygon (or edge strip, or triangle strip) by indexing into the flat `strips[]` array.
  - `strips[]`: flat int array. For a face chunk, `strips[i0..i0+n-1]` = vertex indices, `strips[i0+n..i0+2n-1]` = edge indices.
  - `ChunkType` enum: `face=0`, `edgestrip=1`, `trianglestrip=2`.
  - `polygonToTris()` fan-triangulates a face chunk into `tris[]` with back-reference (`.w = chunk index`).

- **Blocks** — `Quat4i {nVerts, nEdges, nTris, nChunks}` — snapshots of array sizes at block creation. Used to track which elements belong to a complex object (e.g. girder, ring, tube). `duplicateBlock()` can clone a block's elements. Blocks are convenience markers, not structural.

- **NeighChunks — Chunked Neighbor Lists** — Each vertex's neighbors stored in fixed-size chunks (default 16 int32 = 64 bytes = 1 cache line). Chunk layout: `[count, n0..n13, link]`. If >14 neighbors, an extension chunk is allocated at the end of the flat array and linked via the last slot. Avoids per-vertex heap allocation, keeps data contiguous. Three separate instances: `ngVerts`, `ngEdges`, `ngPolys`.

- **Buckets — Edge-of-Vertex (legacy)** — Simpler count-offset mapping for edge-per-vertex queries. Static-mode predecessor to NeighChunks.

**Topology operations:**
- `bevel_vert()` / `bevel()` — Most complex operations: insert vertices, split edges, create faces. Configurable wedge/flat flags (`BevelFlags`).
- `extrudeVertLoop()` / `extrudeFace()` — Duplicate vertex loops and connect with edges/faces.
- `bridge_quads()` / `bridgeFacingPolygons()` — Connect two polygon loops with faces.
- `plateBetweenEdges()` / `plateBetweenVertStrips()` — Fill between edge strips with subdivided plates.
- `sortEdgeLoop()` / `sortPotentialEdgeLoop()` — Reorder edges into a connected loop by matching shared vertices.

**Dynamic mode — soft remove and compaction:**
- `setDynamicMode(true)`: assigns UIDs, sets alive flags on existing elements.
- `removeVertSoft/EdgeSoft/TriSoft`: clear alive bit (flags & 1). Element stays in array, all indices remain valid. No reindexing needed.
- `compactDead()`: full garbage collection. Builds old→new index maps for verts/edges/tris, compacts all arrays, remaps every cross-reference (edges, tris, strips, chunks, tri→chunk), rebuilds neighbor lists.

**I/O:** `write_obj()` / `read_obj()` with mask for selective component loading. `export_pos/edges/tris()` for flat array export to simulation (`TrussDynamics`) and GPU rendering.

**Pipeline:** Used in a split pipeline: `spaceCraftMeshExport` (Lua → Builder2 → .obj + .truss), `trussSimBatch` (.truss → TrussDynamics → .xyz), `spaceCraftEditor` (interactive SDL/OpenGL using Builder2 directly).

**Rust migration challenges:**
1. **Union-based dual-mode vertex** — The `VertT` union is the single hardest thing to port. In C++, anonymous unions allow zero-cost reinterpretation. Rust unions require `unsafe`. Options: (a) use `unsafe` with safe wrapper methods, (b) use two separate vertex types with explicit conversion, (c) use an enum (but this adds a tag byte and prevents `#[repr(C)]` layout). The choice affects every vertex access in the codebase.
2. **Quat4i as universal index container** — The `{lo, hi}` union member that lets `Quat4i` masquerade as edge endpoint pairs is used in `getEdge()`, `findEdgeByVerts()`, and throughout `MeshBuilder2.cpp`. This pattern would need safe wrappers in Rust.
3. **Flat array indices as the sole reference mechanism** — This is actually *easier* in Rust than C++ (no pointer aliasing issues, borrow checker is happy with index-based access). This is a design win.
4. **NeighChunks overflow chaining** — The linked-list-of-chunks pattern for neighbor overflow is manageable in Rust with `Vec<i32>` storage, but the manual memory management tricks (pre-allocating extension chunks at end of array) would be replaced by `Vec::push`.
5. **Soft remove + compaction** — The alive-flag + lazy compaction pattern is straightforward in Rust. The index remapping in `compactDead()` is pure algorithmic code with no porting issues.
6. **113k lines of implementation** — `MeshBuilder2.cpp` is extremely large. Porting it all at once is impractical. Should be ported incrementally, starting with the core data structures and most-used operations.

### 9.2 `CMesh.h` — Lightweight C-Style Mesh View

**Where:** `cpp/common/geometry/CMesh.h` (42 lines)

**Role:** Non-owning C-style mesh view — the bridge between `Builder2`'s `std::vector` storage and C/OpenCL APIs. Borrows raw pointers from `Builder2`'s vectors (or from a loaded file buffer) without copying. No methods, no ownership, no templates. Suitable for passing across the C/C++ boundary, to OpenCL kernels, and for direct `memcpy` to/from disk.

**Fields:** `nvert`, `nedge`, `ntri`, `nfaces` (counts); `verts` (Vec3d*), `edges` (Vec2i*), `tris` (Vec3i*), `ngons` (int*), `faces` (int*).

**Integration:** `Builder2::addCMesh()` imports in the reverse direction: copies CMesh data into `Builder2`'s vectors, transforming from flat pointer arrays to managed `std::vector` storage.

**Rust migration:** Trivially portable. A `#[repr(C)]` struct with raw pointers maps directly to Rust. Or better, in Rust use slices (`&[Vec3d]`, `&[Vec2i]`) which are already fat pointers with length — no separate struct needed. This is one of the easiest components to port.

### 9.3 `SDfuncs.h` — Signed Distance Functions for Selection

**Where:** `cpp/common/geometry/SDfuncs.h` (80 lines)

**Design pattern:** Each SDF is a **functor struct** with `operator()(Vec3d p) -> double`, returning signed distance (negative inside, positive outside, zero on surface). This makes them **composable** — any SDF can be passed to `selectVertsBySDF`/`selectEdgesBySDF` and the selection code doesn't need to know the shape.

The **functor pattern** (vs. virtual functions) lets the compiler inline the distance evaluation, which matters when selecting across thousands of vertices per frame.

**Available SDFs:** `SDF_point2` (squared distance), `SDF_Sphere`, `SDF_AABB` (box), `SDF_Cylinder` (capped or infinite). Extending with new shapes is trivial — just add a struct with `operator()`.

**Rust migration:** Rust closures (`Fn(Vec3d) -> f64`) serve the same role as C++ functors. The pattern translates naturally — define SDFs as closures or structs implementing `Fn`. Monomorphization in Rust provides the same inlining benefit as C++ templates. This is a clean port.

### 9.4 `Selection.h` — Dual-Storage Selection System

**Where:** `cpp/common/geometry/Selection.h` (206 lines)

**Key design decision:** Maintain **both** a `std::vector` (for ordered iteration) and a `std::unordered_map` (for O(1) membership test). This costs 2× memory per selection but solves a real problem: edge loop selection needs ordered vertices (to walk the loop), while duplicate prevention needs fast lookup. Using only a vector would make `contains()` O(n); using only a set would lose ordering.

**Soft removal:** `remove()` marks the slot as `-1` in the vector rather than erasing — this preserves indices of remaining elements (important when selection indices are referenced by ongoing operations). The `-1` entries are cleaned up lazily.

**SelectionBanks:** Multiple named selections because an interactive editor needs several selections alive simultaneously (e.g. "selected verts" + "edge loop" + "brush mask") and switch between them without losing state.

**Predicate-based selection:** `selectByPredicate()` takes any C++20 range and a predicate lambda — a general, flexible selection mechanism. The `_selectRectVerts()` template function takes any mesh-like object with `_get_point()` and `_add_to_selection()` methods, making it work with both `Builder2` and any other mesh type.

**Set operations:** `insert()` (union), `substract()`, `intersectWith()`, `invert()` — all implemented with the dual-storage pattern.

**Rust migration:** The dual-storage pattern (Vec + HashMap) is straightforward in Rust. The `selectByPredicate()` function maps to Rust's iterator + filter pattern naturally. The main challenge is the template-based `_selectRectVerts()` which requires the mesh type to implement specific methods — in Rust this would be a trait. The soft-removal pattern (marking as -1) is also straightforward. This is a relatively easy port.

### 9.5 `UVfuncs.h` — Parametric Surface Generators

**Where:** `cpp/common/geometry/UVfuncs.h` (140 lines)

**Role:** Parametric surface generators that map `(u,v) → Vec3f` for procedural mesh creation. This is the standard way to generate smooth surfaces (spheres, cones, cylinders, paraboloids, tori, bicubic patches) without storing vertex data — the surface is sampled at UV grid points.

**Available surfaces:** `QuadUVfunc` (bilinear patch), `ConeUVfunc`, `SphereUVfunc`, `ParabolaUVfunc`, `HyperbolaRUVfunc`, `HyperbolaLUVfunc`, `TorusUVfunc`, `TeardropUVfunc`, `HarmonicTubeUVfunc` (tube with sinusoidal radius modulation), `NACA4digitUVfunc` (NACA airfoil profile).

**Normal computation:** `getUVFuncNormal()` computes surface normal at any UV point by finite differences: sample the function at ±eps in both U and V, take the cross product of the tangent vectors. Avoids needing an analytic normal formula per surface type.

**Usage in spacecraft hull generation:** These UV functions are used heavily for building the curved hull surfaces of ships — nozzles (parabolic), tanks (cylindrical/spherical), dampers (telescopic tubes), pusher plates (parabolic dishes). The `ParametricQuadPatch` in `Builder2` samples these functions to create mesh geometry.

**TODO notes in code:** Extend to `Vec3d` (double precision) and add a height parameter for offset along the normal — this would enable shell/solid generation from a surface (3-component input `(U,V,h)` along normal direction).

**Rust migration:** Straightforward — these are pure functions, no state, no unions. Each UV function becomes a Rust function or closure. The `getUVFuncNormal` helper is also a pure function. The main work is ensuring the `Vec2f`/`Vec3f` types are available. Easy port.

### 9.6 `Solids.h` — Platonic Solid Primitives

**Where:** `cpp/common/geometry/Solids.h` (208 lines)

**Role:** Static CMesh definitions of platonic solids — the geometric primitives for `ConstructionBlock` and mesh generation. Each solid is defined as compile-time static arrays of vertices, edges, triangles, and faces, wrapped in a `CMesh` struct. **Zero allocation** — the CMesh just points to static data.

**Available solids:** Tetrahedron (4v/6e/4f), Octahedron (6v/12e/8f, with 3 square cross-section planes), Cube (8v/12e/6f, with per-face normals and up-vectors), RhombicDodecahedron (14v/24e/12f), Icosahedron (12v/30e/20f).

**Key detail:** Cube defines per-face `normals[]` and `ups[]` arrays — these are used by `ConstructionBlock::drawBlock()` to orient each face's local coordinate system when generating girder attachments. The octahedron defines `planes[]` and `planeVs[]` for square cross-sections used by construction blocks.

**Rust migration:** Trivial — static arrays in Rust with `const` or `static`. The `CMesh` wrapper becomes a simple struct pointing to static slices. Easiest component to port.

### 9.7 `ConstructionBlock.h` — Solid-Node Truss Construction System

**Where:** `cpp/common/geometry/ConstructionBlock.h` (583 lines)

**The problem it solves:** Initially, spacecraft were made of girders attaching to nodes at a single point. This gave girders free rotation (roll), making the whole structure **wobbly, oscillating, difficult to damp and relax**. After making solid nodes (cubes or other convex solids), **rigidity and stability significantly improved** — but the complexity of the construction system increased, as we need to track orientation of each node and girder more explicitly.

**Design — ZomeTool-inspired construction set:** Each "block" is a platonic solid (cube, octahedron, tetrahedron) whose faces/edges/vertices define insertion points and directions for beams. This is inspired by ZomeTool — a physical construction toy where nodes are platonic-solid-shaped connectors with struts inserted at specific angles.

**Key classes:**

- **`ConstructionBlock`** — A cube node with position (`pos`), size (`Ls`), and 6 `BlockFace` objects. Each `BlockFace` tracks which edges/girders are attached to it (up to 9 IDs per face). `findFace(direction)` maps a direction vector to the nearest cube face. `addId(edgeId, direction)` registers an edge attachment on the appropriate face.

- **`BlockFace`** — Stores face type (`typ`: 1=single edge, 2=fork 2 edges, 3=fork 3 edges), rotation flag, attached edge IDs (up to 9), and half-lengths (`Lhs`) for sub-face geometry.

- **`BlockBuilder`** — Manages a collection of `ConstructionBlock` nodes and edges. `connectBlocks(i, j)` connects two blocks by finding the appropriate faces and registering edge endpoints. `addBlockNetwork()` builds from arrays of positions, sizes, and edge indices.

- **`ConstructionBlockToMeshBuilder`** — Converts a `BlockBuilder` skeleton into `Mesh::Builder2` mesh. `drawBlock()` generates a cube mesh and tracks which chunks correspond to which faces. `drawBlockBuilder()` draws all blocks, then bridges face chunks between connected blocks using `bridge_quads()`. This is where solid bridges between faces are created — **not just edges between two points, but solid quad bridges that provide structural rigidity**.

- **`cubeIndex3D()`** — Packs a 4D cube element identifier (vertex/edge/face) into 8 bits using axis-presence bits + sign bits. Compact encoding lets the construction system reference any structural element of a platonic solid in one byte.

- **`mapFaces()`** — Matches two n-gon faces of different blocks for bridging. Computes face centers, principal directions (via eigendecomposition of the covariance of vertex directions), determines handedness, and finds the optimal rotation alignment. This ensures girders connect seamlessly even when block orientations differ.

**Why this matters for ship rigidity:** The solid-node approach means that when a girder is expanded to a finite-width beam with internal structure, it attaches to a **face** of the solid node, not a single point. This creates a **solid bridge** between faces — the connection resists bending and torsion, unlike a point connection which allows free rotation. This was a hard-won insight from extensive tuning and is **essential for structural rigidity** of the spacecraft.

**Rust migration challenges:**
1. **The `BlockFace` slot tracking system** — The 9-slot-per-face array with add/remove/find operations is straightforward to port as a Rust struct.
2. **`cubeIndex3D()` bit packing** — Pure bit manipulation, trivially portable.
3. **`mapFaces()` eigendecomposition** — Requires `Mat3d::eigenvals()` and `Mat3d::eigenvec()` which are in `Mat3.h`. These need to be ported first. The algorithm itself (face alignment via principal directions) is pure math.
4. **`ConstructionBlockToMeshBuilder`** — This is the bridge between the construction block abstraction and the `Builder2` mesh. It depends heavily on `Builder2` methods (`snapBoxFace`, `snapPrismFace`, `snapFrustrumFace`, `bridge_quads`). Porting requires `Builder2` to be ported first. The `edge2chunk` mapping (tracking which mesh chunks correspond to which block face slots) is a bookkeeping pattern that translates directly.
5. **The core insight about solid nodes** — This is a design pattern, not code. The Rust version must preserve the principle that nodes are solid shapes with face-attached girders, not point connections.

### 9.8 `Zome.h` — Rigid Construction Graph (Next-Gen)

**Where:** `cpp/common/geometry/Zome.h` (595 lines, namespace `rigidbuild`)

**Role:** A more formal, mathematically rigorous approach to the same problem as `ConstructionBlock` — how to systematically build rigid truss structures from typed connectors and struts. Where `ConstructionBlock` is pragmatic and tightly coupled to `Builder2`, `Zome.h` is a **standalone, self-contained** module with its own minimal Vec3/Mat3/Pose types (no dependency on the engine's math library).

**Design — Slot-and-connector system:**

- **`ConnectorType`** — Defines a connector family with rotational symmetry (`fold` = n-fold symmetry, e.g. 4 for 90° periodicity), semantic family ID, and chirality flag.
- **`NodeType`** — A node type with radius, a list of `SlotDef`s (connection points), and `SymmetryOp`s (permutations of slots induced by symmetry rotations). Each `SlotDef` has a local `Pose` (frame + position), a `SlotKey` (family/axis/sign), and a reference to its opposite slot.
- **`StrutType`** — A beam type with length and two `StrutEnd`s, each with a local `Pose` and connector compatibility info.
- **`Construction`** — The mutable construction graph: `nodes[]` (NodeInstance with world Pose and per-slot edge references), `edges[]` (EdgeInstance connecting two nodes via specific slots), `faces[]` and `cells[]` for higher-dimensional topology.

**Key operations:**

- **`previewGrow()`** — Computes the world pose of a new node and strut given a source node, slot, strut type, and target node type/slot. Uses `mateOf()` to flip interface frames (opposite Z axes) and applies axial phase rotation. This is the **geometric core** — it determines exactly where a new node and strut will be placed.
- **`commitGrow()`** — Allocates the new node and edge, registers slot occupancy.
- **`connectExisting()`** — Connects to an already-placed node if the predicted pose matches within tolerance. Used for closing polygonal loops.
- **`growOrbit()`** — Grows the symmetry orbit of one slot — places struts in all symmetry-equivalent directions simultaneously. Validates all candidates before committing any.
- **`makeSymmetryOp()`** — Computes the slot permutation and axial phase induced by a local symmetry rotation. Uses direction matching (dot product) and angle quantization to fold symmetry.

**Interface convention:** Local +Z points OUT of the owning rigid part. Two interfaces mate with opposite Z axes. A discrete axial phase (`phaseStep`) may be added for n-fold rotational alignment.

**Compatibility rules:** `connectorCompatible()` checks connector ID, match tags (optional Ammann/arrow/color rules), and polarity (female/neutral/male-like rules).

**Relationship to `ConstructionBlock.h`:** Both solve the same problem — systematic editing of truss structures where edges are expanded to girders with finite width and internal structure, attached seamlessly at solid nodes. `ConstructionBlock` is the older, pragmatic version tightly coupled to `Builder2`. `Zome.h` is the newer, more formal version with explicit symmetry handling, compatibility rules, and pose algebra. The long-term plan is likely to unify these approaches.

**Rust migration:** This is the **easiest** of the construction modules to port because:
1. It is already self-contained with its own minimal math types (no union magic, no POD tricks).
2. It uses standard C++ (`std::vector`, `std::unordered_set`) with no template metaprogramming.
3. The `Pose` algebra (compose, inverse, mate) is straightforward math.
4. The slot/connector type system is a clean data model.
5. It could be ported almost line-by-line to Rust. The `throw std::runtime_error` pattern maps to `Result<T, Error>` in Rust.

### 9.9 `SpaceCraft2Mesh2.h` — Full Editor/Dynamics Build

**Algorithms:**
- **Full `BuildCraft_blocks`** — builds all components including sliders, radiators, welds, octahedron blocks.
- **`exportSim()`** — converts `Builder2` to `TrussDynamics_d/f` by computing per-vertex neighbor counts, allocating flat arrays, and populating positions/masses/bonds/stiffness.
- **Slider dynamics** — `applySliders2sim()` maps `icontrol` to `control_speed[]`, `sliders2edgeverts()` creates `EdgeVertBond` constraints with stiffness K=100000.

### `cpp/common/Orbital/SpaceCraft2Mesh_blocks.h` — Headless CLI Build

**Algorithms:**
- **Simplified `BuildCraft_blocks`** — nodes + girders + rings + ropes (no sliders/radiators/welds).
- **Deferred guard** — skips `girder_to_mesh`/`rope_to_mesh` if `isDeferred()` and prints warning.

### `cpp/common/Orbital/SpaceCraft2Truss.h` — Truss Export

**Algorithms:**
- **`toTruss()`** — converts `SpaceCraft` → `Truss` (nodes, ropes, girders, rings, tanks); TODO: shields, radiators, thrusters not yet integrated.

### 9.10 Non-Obvious Design Decisions & Peculiarities — "Do Not Be Astonished"

The following design decisions violate the **principle of least astonishment** — a new reader would ask "why on earth?" — but each is **deliberately justified** by performance, memory, or functionality requirements that were hard-won through extensive tuning. During Rust reimplementation, these must be **preserved or carefully reconsidered** — not silently "fixed" by reverting to the obvious approach.

#### A. Math Types

**1. Vec2 doubles as complex number — no separate complex type**
- *What:* `Vec2T` has `mul_cmplx()`, `udiv_cmplx()`, `set_div_cmplx()`, `rotate()` — full complex arithmetic on a 2D vector.
- *Why astonishing:* A vector type doing complex multiplication? Most codebases have separate `Complex` and `Vec2` types.
- *Justification:* Complex multiplication *is* 2D rotation. `rotate(phi)` = multiply by `e^{iφ}`. Having both would mean constant conversion between `Complex` and `Vec2` for the same data. The union of operations is natural in a physics engine where rotations and translations share the same 2D space.
- *Rust:* Preserve. A `Vec2` struct with `mul_cmplx()` methods is fine in Rust. Or use traits (`impl ComplexArith for Vec2`).

**2. Quat4T is a universal 4-component container, not just a quaternion**
- *What:* `Quat4i` stores edge indices `{a,b,type,flags}`, triangle indices `{a,b,c,chunkIndex}`, chunk descriptors `{i0_strips,i0_edges,n,type}`, block snapshots `{nVerts,nEdges,nTris,nChunks}`. `Quat4d` stores force+energy via `{f,e}` union member.
- *Why astonishing:* A quaternion type used for integer index packing? That's type abuse.
- *Justification:* All these are 4-component records that need the same memory layout. Defining separate `EdgeIdx`, `TriIdx`, `ChunkDesc`, `BlockSnap` types would multiply the codebase — they all need the same operations (array access, comparison, conversion). The union-based aliases (`{a,b,c,d}`, `{x,y,z,w}`, `{lo,hi}`, `{i,j,k,l}`) let each use case read the components under meaningful names without separate types.
- *Rust:* This is the hardest pattern to preserve. Rust unions require `unsafe`. Options: (a) generic `struct Quat4<T>([T; 4])` with accessor methods, (b) separate named structs per use case (more boilerplate but safer), (c) `unsafe` union with safe wrappers. The key question: can we afford the boilerplate of separate types, or do we need the zero-cost reinterpretation?

**3. No constructors on Vec2T, Vec3T, Quat4T — deliberately POD**
- *What:* These types have no constructors. Initialization is via brace-init: `Vec3d{1,2,3}`.
- *Why astonishing:* Modern C++ always has constructors. No constructors means no default initialization, no RAII.
- *Justification:* These types must be usable inside anonymous unions (C++ forbids members with constructors in anonymous unions). The `VertT` dual-mode vertex relies on this — its union contains `Vec3d pos` which must not have a constructor. This is a hard language constraint, not a style choice.
- *Rust:* Rust structs don't have constructors (init is via field syntax). This is a non-issue — `Vec3 { x: 1.0, y: 2.0, z: 3.0 }` works naturally. **Rust is actually better here.**

#### B. MeshBuilder2 Data Layout

**4. VertT dual-mode union — same 64 bytes, two interpretations**
- *What:* In static mode: `pos/nor/uv` (render data). In dynamic mode: `pos/flags/uid/chunk/ngOffsets` (edit metadata). Same bytes, different meaning.
- *Why astonishing:* Reinterpreting the same memory as different fields depending on mode is dangerous — it's type punning.
- *Justification:* Avoids maintaining two separate vertex arrays (one for rendering, one for editing). A spacecraft mesh can have 10k+ vertices — doubling that is significant. The mode is global (`bDynamicMode` flag), so there's no per-vertex ambiguity. Switching modes is instant — no data copying.
- *Rust:* The core question. Options: (a) `unsafe` union with safe accessor methods that check mode, (b) two separate vertex types with explicit conversion (simpler, but 2× memory or copy cost), (c) one struct with all fields (64+ bytes, wastes memory in both modes). **Recommendation:** Option (a) is the most faithful. The `unsafe` is contained in a few accessor methods. The mode check can be a debug assertion.

**5. Soft removal — dead elements stay in arrays, indices remain valid**
- *What:* `removeVertSoft()` just clears bit 0 of `flags`. The vertex stays in `verts[]`, all indices to it remain valid. `compactDead()` is called later for garbage collection.
- *Why astonishing:* Why not just erase? Leaving dead data in arrays wastes memory and complicates iteration.
- *Justification:* Erasing from the middle of `verts[]` would invalidate *every* index above the erased element — edges, tris, chunks, strips, neighbor lists all reference vertices by index. Reindexing everything on every removal is O(n) per operation. Soft removal is O(1). In an interactive editor, the user may delete and undo repeatedly — soft removal makes this trivial. Compaction is batch-processed when dead elements accumulate.
- *Rust:* Preserve. The pattern is mode-agnostic. `Vec<Vert>` with alive flags works identically in Rust. The `compactDead()` remapping is pure algorithmic code.

**6. Flat index-based references — no pointers between mesh elements**
- *What:* Edges reference vertices by index (`Quat4i{a,b,...}`), tris reference vertices by index, chunks reference strips by offset. No `Vert*` pointers anywhere.
- *Why astonishing:* A mesh is naturally a graph — why not use pointers? Graph libraries use pointers.
- *Justification:* (a) Serializable — indices are stable across serialization, pointers are not. (b) Cache-friendly — flat arrays are contiguous, pointer chasing destroys cache locality. (c) Safe — no dangling pointers, no use-after-free. (d) Movable — `std::vector` reallocation doesn't invalidate indices. This is a major design win.
- *Rust:* **Easier than C++.** Rust's borrow checker is happy with index-based access (no aliasing concerns). This pattern translates perfectly. No challenge.

**7. Chunks + strips — variable-length polygons without per-polygon allocation**
- *What:* A polygon with n vertices is stored as `chunk{i0_strips, i0_edges, n, type}` pointing into a flat `strips[]` array. No `std::vector<int>` per polygon.
- *Why astonishing:* Why not just `struct Polygon { vector<int> verts; }`? That's the obvious approach.
- *Justification:* Per-polygon `vector` means per-polygon heap allocation, non-contiguous memory, and cache misses when iterating polygons. The chunk+strip approach keeps all polygon data in one contiguous array. For a mesh with 1000+ polygons, this is a significant performance win.
- *Rust:* Preserve. `Vec<i32>` for strips, `Vec<Chunk>` for chunks. The pattern translates directly.

#### C. Selection System

**8. Dual-storage selection — Vec + HashMap for the same data**
- *What:* `Selection` maintains both `vector<int> vec` (ordered) and `unordered_map<int,int> map` (O(1) lookup). Same indices stored twice.
- *Why astonishing:* Storing the same data twice is wasteful. Just use a set or just use a vector.
- *Justification:* Edge loop selection needs *ordered* vertices (to walk the loop in sequence). Duplicate prevention needs *O(1) lookup* (to check "is this vertex already selected?"). A vector gives ordering but O(n) lookup. A set gives O(1) lookup but no ordering. Both are needed simultaneously during interactive editing. The 2× memory is negligible (selections are small, typically <1000 items).
- *Rust:* Preserve. `Vec<i32>` + `HashMap<i32, i32>` works identically. Or use `IndexSet` from the `indexmap` crate which provides both ordering and O(1) lookup in a single structure — **this is one case where Rust's ecosystem is better.**

**9. Selection soft removal — mark as -1, don't erase**
- *What:* `remove(i)` sets `vec[index] = -1` instead of erasing. The -1 entries are cleaned up lazily.
- *Why astonishing:* Leaving -1 sentinels in a vector is messy. Just erase.
- *Justification:* Erasing from the middle of the vector changes the indices of all subsequent elements. If an ongoing operation holds indices into the selection (e.g. "process selected vertices 0..n"), erasing would break those indices. The -1 sentinel preserves index stability, same principle as mesh soft removal.
- *Rust:* Preserve. Same pattern works in Rust.

#### D. SDF Selection

**10. SDF functors instead of virtual functions — compile-time polymorphism**
- *What:* Each SDF is a struct with `operator()`. Selection functions are templated on the SDF type. No virtual dispatch.
- *Why astonishing:* The obvious OOP approach is an `IShape` interface with virtual `distance()` method.
- *Justification:* Virtual dispatch prevents inlining. When selecting across 10k+ vertices per frame, the distance function is called 10k+ times — inlining matters. The functor pattern lets the compiler inline the entire distance evaluation. Adding a new SDF shape is still trivial (just a new struct with `operator()`).
- *Rust:* **Easier than C++.** Rust closures (`Fn(Vec3d) -> f64`) are monomorphized — same inlining benefit, cleaner syntax. No challenge.

#### E. Construction System

**11. Solid nodes instead of point nodes — the rigidity insight**
- *What:* Spacecraft nodes are cubes (or other convex solids), not points. Girders attach to *faces* of the solid, not to a single point.
- *Why astonishing:* A truss is defined by points and bars. Making nodes into solids seems like unnecessary complexity.
- *Justification:* **This was the single most important structural insight in the project.** Point-attached girders have free rotation (roll degree of freedom), making the entire spacecraft structure wobbly, oscillating, and difficult to damp/relax in simulation. Solid nodes with face-attached girders create **rigid connections** that resist bending and torsion. The improvement in structural stability was dramatic. The cost is increased construction complexity — we must track orientation of each node and which face each girder attaches to. This trade-off is **essential** and must be preserved.
- *Rust:* This is a design principle, not a code pattern. The Rust version must preserve solid nodes. The `ConstructionBlock` or `Zome` approach must be ported.

**12. mapFaces uses eigendecomposition for face alignment**
- *What:* `mapFaces()` computes face center, then eigendecomposition of the covariance of vertex directions to find principal axes, then determines handedness and optimal rotation shift.
- *Why astonishing:* Just match vertices by proximity, right? Why eigendecomposition?
- *Justification:* Two faces from different blocks may have different orientations. Simple proximity matching fails when faces are rotated relative to each other. The eigendecomposition finds the principal directions of the face polygon, which are rotation-invariant. Then the handedness check and shift search find the optimal vertex correspondence. This ensures girders bridge seamlessly even when block orientations differ significantly.
- *Rust:* Preserve. The algorithm is pure math (eigenvals/eigenvecs of 3×3 symmetric matrix). Port `Mat3d::eigenvals()` and `Mat3d::eigenvec()` first.

**13. NeighChunks — cache-line-aligned neighbor lists with overflow chaining**
- *What:* Each vertex's neighbors are stored in a fixed 64-byte chunk (16 int32 = 1 cache line). Overflow allocates extension chunks at the end of the flat array, linked via the last slot.
- *Why astonishing:* Why not just `vector<int>` per vertex? Or `vector<vector<int>>`?
- *Justification:* (a) Cache-line alignment: reading one vertex's neighbors is exactly one cache line fetch. (b) No per-vertex heap allocation: all chunks are in one flat array. (c) Contiguous memory: iterating neighbors of all vertices is cache-friendly. A `vector<vector<int>>` would scatter neighbor lists across the heap.
- *Rust:* The pattern can be preserved with `Vec<i32>` storage and manual chunk management. However, Rust's `Vec<Vec<i32>>` with small-vec optimization (e.g. `SmallVec<[i32; 14]>`) might achieve similar performance with simpler code. **This is worth reconsidering** — Rust's allocator is better than C++'s, and `SmallVec` provides stack allocation for small lists. Benchmark before deciding.

#### F. Zome.h

**14. Zome.h defines its own Vec3/Mat3/Pose — doesn't use engine math types**
- *What:* `Zome.h` has its own `struct Vec3`, `struct Mat3`, `struct Pose` instead of using `Vec3d`, `Mat3d` from `cpp/common/math/`.
- *Why astonishing:* Code duplication. Why not reuse the existing math library?
- *Justification:* **This is NOT a deliberate design decision — it is a problem to be fixed.** It results from non-systematic prototyping ("vibecoding"). The duplication should be resolved: `Zome.h` should use the engine's `Vec3d`/`Mat3d` types, or the engine math should be factored into a shared dependency.
- *Rust:* In Rust, the engine's math types should be in a separate `math` crate that all modules (including the Zome/construction system) depend on. This eliminates the duplication while maintaining modularity. **This must be cleaned up, not preserved.**

#### G. Slider / Actuator System — Attaching Movable Points to Truss Components

The slider/actuator system is one of the most **peculiar and fragile** parts of the spacecraft construction pipeline. It allows one vertex of the mesh to slide along a path defined by an edge-strip on another component (interpolated linearly between mesh vertices, with potential for spline interpolation). Sliders are used to unfold/fold antennas, implement telescopic dampers, drive momentum wheels, and basically any deliberately moving part of the ship. The challenges here are documented in detail in `docs/SpaceCrafting/SpaceCraftConstructionProblems.md` and `docs/SpaceCrafting/SpaceCrafting_new.md`.

**15. Slider attachment requires specifying which SIDE of a girder, not just which girder**
- *What:* When attaching a slider to a girder via Lua, you specify `boundTo` (the girder component) and `calong` (position along the girder). But the girder is a 3D truss with 4 longitudinal "corner" struts. You must also specify which **side** (0–3) the slider rides on. `Girder::nearSide(p)` determines this by projecting the slider's position onto the girder's local frame and checking which of 4 quadrants it falls in.
- *Why astonishing:* In most CAD systems, you attach to a component, not to a specific edge of a specific side of a component. The concept of "side" is an implementation detail of the mesh generator.
- *Justification:* A girder is not a line — it's a box-like truss with 4 corner rails. Each rail is a separate path. The slider must follow one specific rail. Without side specification, the system wouldn't know which path to use. The `nearSide()` function automates this by geometric proximity, but the side index is also stored in `along.y` for explicit control.
- *Rust:* Preserve the concept. In Rust, the side could be an enum (`Side::A`, `Side::B`, `Side::C`, `Side::D`) or an index. The `nearSide()` logic is pure geometric projection. The key insight: **slider attachment is inherently asymmetric** — the slider is fixed to one component and slides along a path on another. This asymmetry must be preserved.

**16. `sideToPath` assumes specific vertex packing — brittle coupling between generator and path extraction**
- *What:* `Girder::sideToPath(side, inds)` builds the rail by `inds[i] = pointRange.x + 4*i + side`. This assumes: (a) `pointRange` is set (mesh is built), (b) `nseg` matches vertex count / 4, (c) `mseg == 4` (4 vertices per segment). If any assumption is violated, it calls `exit(0)`.
- *Why astonishing:* The path extraction is tightly coupled to the mesh generator's internal vertex layout. Change the generator → break all sliders.
- *Justification:* This is the fastest possible path extraction — O(1) per vertex, no graph traversal, no search. For a girder with 100 segments, the path is built in 100 iterations with no branches. Alternative approaches (graph walk, SDF selection) are orders of magnitude slower and may pick the wrong rail on symmetric meshes.
- *Known fragility:* `sideToPath` will `exit(0)` if called on a deferred (sketch-only) girder before mesh build. The `isDeferred()` check exists but is not always called before `sideToPath`. This ordering dependency is a **known bug** documented in `SpaceCraftComponents.h` header comments.
- *Rust:* The packing assumption should be preserved but made safer. In Rust: (a) use an enum or trait for path extraction strategy (index-based vs graph-walk vs SDF), (b) return `Result` instead of `exit(0)`, (c) encode the vertex layout contract in the type system (e.g. a `GirderMesh` struct that guarantees 4-vertices-per-segment packing). The three strategies (index/stride, angle-based edge walk, SDF line selection) are documented in `SpaceCraftConstructionProblems.md` §1.7 and should all be available.

**17. Path interpolation is linear — no splines yet**
- *What:* `Path::getPos(pos)` interpolates between two mesh vertices: `pos[ps[i0]].f * (1-c) + pos[ps[i1]].f * c`. This is linear interpolation.
- *Why astonishing:* For smooth slider motion (especially on rings/wheels), linear interpolation between discrete mesh vertices causes jerky movement.
- *Justification:* Simplicity and correctness. The path vertices are mesh vertices — they move during simulation. Spline interpolation would require re-fitting a spline every timestep as vertices move, which is expensive and can introduce overshoot. Linear interpolation is always inside the convex hull of the two endpoints, guaranteeing no overshoot.
- *TODO:* The code comments note that Hermite/B-spline interpolation would be smoother for long rails. This is a planned improvement, not a design decision.
- *Rust:* Start with linear interpolation (same as C++). Add spline interpolation as an option later. The `Path` struct should have an `interpolation_mode` field.

**18. Slider ↔ dynamics glue via `EdgeVertBond` — not exported to .truss files**
- *What:* In `TrussDynamics_d`, sliders are coupled to the truss via `EdgeVertBond { verts: Vec3i, c: double, K: double, f: Vec3d }`. `verts.x` and `verts.y` are the edge endpoints on the path, `verts.z` is the slider anchor vertex, `c` is the interpolation parameter, `K` is stiffness. `sliders2edgeverts()` allocates these, `applySliders2sim()` updates them each timestep.
- *Why astonishing:* The `.truss` export format (`exportSimToFile`) writes only points and bonds — **not** `EdgeVertBond`/slider data. A ship reconstructed from a `.truss` file loses all its sliders and wheels, effectively "falling apart".
- *Justification:* The `.truss` format was designed for the simplest possible truss dynamics. Slider constraints are external soft constraints, not regular truss edges. Extending the format is planned but not yet done.
- *Rust:* The export format must include slider/path constraint data. In Rust, use a serialization format that naturally supports optional sections (e.g. serde with `#[serde(skip_serializing_if)]`). This is a **must-fix** for the Rust port, not a preserve-as-is.

**19. `updateSlidersPaths` ordering — mesh build must complete before path update**
- *What:* `StructuralComponent::updateSlidersPaths(bSelf, bShared, ps)` finds the nearest point on the component's mesh to each slider, determines the side index, calls `sideToPath`, and initializes `path.cur`. It requires the live truss vertex buffer `ps` and correct `bSelf`/`bShared` flags.
- *Why astonishing:* The ordering between ring mesh, girder mesh, and slider path update is easy to get wrong. If `updateSlidersPaths` is called before the host component's mesh is built, `pointRange` is unset and `sideToPath` crashes.
- *Justification:* This is an inherent dependency: slider paths are defined by mesh vertices, so the mesh must exist before paths can be initialized. The `build_order` vector in `SpaceCraft` tracks construction order to manage this.
- *Rust:* Make the dependency explicit in the type system. A slider path initialization function should take a `&BuiltMesh` (proof that the mesh is built) as a parameter, making it impossible to call before mesh build. The `build_order` concept should become a dependency graph or topological sort in Rust.

**20. Plates (radiators, shields) face the same attachment problem as sliders**
- *What:* Plates must attach to girders/ropes, but a girder is a 3D truss with multiple sides. The plate must specify which side(s) of the girder it attaches to, and the tessellation must match for load transfer.
- *Why astonishing:* Same as sliders — you'd expect to attach a plate to a girder, not to a specific side of a specific girder.
- *Justification:* Same root cause: girders are box-like trusses, not lines. The plate must connect to specific vertices on the girder's surface. `plateOnGriders()` in `Builder2` takes `pointRange` of two girders and span parameters to determine which vertices to connect.
- *Current status:* In the block-based pipeline (`BuildCraft_blocks`), radiators and shields are **not yet implemented** — they exist in `SpaceCraft` and `SpaceCraftComponents.h` but are commented out in the mesh builder. The legacy `BuildCraft_truss` has `radiator_to_mesh()` using `mesh.plateOnGriders()`.
- *Rust:* The plate attachment problem must be solved properly. The three-layer design from `SpaceCraftConstructionProblems.md` §2 applies: (1) extract ordered vertex strips along supporting polylines, (2) use a strip-to-strip plate builder, (3) provide user-facing tools. In Rust, this becomes a clear pipeline with typed inputs/outputs.

**21. `make_anchor_point` — snapping vs. new vertex creation**
- *What:* `make_anchor_point(pos, ...)` either snaps to an existing vertex (if within `Rcollapse` tolerance) or creates a new vertex and connects it to nearby vertices with reinforcement sticks. The new vertex and edges are "owned" by the `Slider` component via its `pointRange`/`stickRange`.
- *Why astonishing:* Why not always create a new vertex? Or always snap?
- *Justification:* Snapping avoids duplicate vertices when the anchor point happens to coincide with an existing mesh vertex (e.g. at a girder endpoint). Creating a new vertex with reinforcement sticks distributes the connection force across multiple mesh vertices, preventing stress concentrations. The tolerance `Rcollapse` controls the behavior.
- *Rust:* Preserve. The snapping logic is simple distance comparison. The reinforcement stick creation is straightforward mesh editing. The ownership tracking (pointRange/stickRange) maps to Rust's component-mesh association system.

### 9.11 Spacecraft Materialization Pipeline — From Concept to Simulation

The spacecraft generation pipeline transforms abstract high-level descriptions (Lua scripts or interactive editor operations) into concrete physical representations (vertices, edges, triangles) for finite element simulation. The pipeline has **multiple levels of detail (LODs)** and **multiple downstream consumers**.

```
┌─────────────────────────────────────────────────────────────────────────────┐
│                         MATERIALIZATION PIPELINE                            │
│                                                                             │
│  ┌──────────────┐                                                          │
│  │  Level 0     │  Lua script / interactive editor                        │
│  │  Abstract    │  "Node at (0,0,0), Girder to (10,0,0), Ring at ..."     │
│  │  Design      │  EditSpaceCraft.h → SpaceCraft object                   │
│  └──────┬───────┘  Components: Node, Girder, Ring, Rope, Slider,          │
│         │              Plate, Tank, Thruster, Gun, Balloon, Rock           │
│         │              Materials: StickMaterial, PanelMaterial             │
│         ▼                                                                    │
│  ┌──────────────┐                                                          │
│  │  Level 1     │  SpaceCraft object (logical component graph)            │
│  │  Logical     │  - Typed vectors: nodes[], girders[], ropes[],          │
│  │  Components  │    sliders[], rings[], plates[], tanks[]...             │
│  │              │  - Each component has: id, kind, name, pos,             │
│  │              │    pointRange, stickRange, chunkRange (→ mesh)          │
│  │              │  - build_order[] tracks construction sequence           │
│  │              │  - workshop* → material catalog                          │
│  └──────┬───────┘                                                          │
│         │                                                                    │
│         │  BuildCraft_blocks() or BuildCraft_truss()                       │
│         ▼                                                                    │
│  ┌──────────────┐                                                          │
│  │  Level 2     │  Mesh::Builder2 (dynamic mesh)                          │
│  │  Geometric   │  - verts[] (64B dual-mode: pos/nor/uv or pos/flags/uid) │
│  │  Mesh        │  - edges[] (Quat4i: a,b,type,flags)                     │
│  │              │  - tris[] (Quat4i: a,b,c,chunkIndex)                    │
│  │              │  - chunks[] + strips[] (variable-length polygons)       │
│  │              │  - blocks[] (element group snapshots)                   │
│  │              │  - NeighChunks (cache-line neighbor lists)              │
│  │              │  - SelectionBanks (interactive selection)               │
│  └──────┬───────┘                                                          │
│         │                                                                    │
│         ├──→ OBJ export (rendering, 3D printing, external tools)          │
│         ├──→ SVG 4-view export (documentation)                             │
│         │                                                                    │
│         │  exportSim() / exportSimToFile()                                 │
│         ▼                                                                    │
│  ┌──────────────┐                                                          │
│  │  Level 3     │  TrussDynamics_d/f (FEM simulation)                     │
│  │  Simulation  │  - points[] (positions as Quat4d: xyz + mass)           │
│  │  Representation│ - vel[], force[] (per-vertex dynamics arrays)        │
│  │              │  - bonds[] (springs: kPull, kPush, l0, damping)         │
│  │              │  - edgeVertBonds[] (slider constraints: EdgeVertBond)   │
│  │              │  - damped_bonds[] / damped_points[] (rope damping)      │
│  │              │  - Linear solver: A·p = b (Cholesky/CG/GS/FIRE/...)     │
│  └──────┬───────┘                                                          │
│         │                                                                    │
│         ├──→ .xyz trajectory (time series of positions)                   │
│         ├──→ Radiosity / scattering (thermal, radiation, damage)          │
│         ├──→ TriangleRayTracer (collision, occlusion, weapon hits)        │
│         └──→ Space combat physics (damage, shield erosion, weapons)       │
└─────────────────────────────────────────────────────────────────────────────┘
```

**Key pipeline properties:**

- **Decoupled stages:** Each level has clear inputs and outputs. `SpaceCraft` knows nothing about mesh topology. `Builder2` knows nothing about materials or simulation. `TrussDynamics` knows nothing about Lua or components.
- **Range-based ownership:** Every mesh element (vertex, edge) belongs to a `ShipComponent` via `pointRange`/`stickRange`/`chunkRange` — interval indices into `Builder2`'s flat arrays. This enables O(1) "which component owns vertex i?" via range check.
- **Two mesh generation paths:**
  - *Legacy truss* (`BuildCraft_truss`): point-like nodes, girders as line segments. Functionally complete (has radiators, welds) but physically wobbly.
  - *Block-based* (`BuildCraft_blocks`): solid nodes (octahedra/cubes), girders as face-bridged trusses. Physically rigid but incomplete (radiators, shields, welds not yet ported).
- **Slider lifecycle:** Lua defines slider → mesh build creates anchor point → `updateSlidersPaths` initializes path from host mesh → `sliders2edgeverts` creates `EdgeVertBond` constraints → `applySliders2sim` updates constraints each timestep.
- **Deferred parameters:** OBJ-imported sketches carry `DEFERRED_*` sentinels for unset parameters. Lua `fulfillTag` resolves these before blocks LOD mesh build. This allows round-tripping low-res sketches through OBJ.

**Rust migration implications:**
1. **ECS conversion** (planned): The typed vectors in `SpaceCraft` (`vector<Node*>`, `vector<Girder*>`, etc.) should become ECS entity-component storage. Each component type becomes a separate contiguous array. `pointRange`/`stickRange` become component data fields.
2. **Range-based ownership** → entity relationships in ECS. "Which component owns vertex i?" becomes an ECS query.
3. **Pipeline stages** → separate Rust crates: `spacecraft-model` (Level 1), `mesh-builder` (Level 2), `truss-dynamics` (Level 3), with clear interfaces between them.
4. **Slider lifecycle** → explicit state machine in Rust: `Defined → Meshed → PathInitialized → SimReady`. Each transition is a typed function that takes the previous state as proof.
5. **Two mesh paths** → unify in Rust. The block-based path should become the only path, with the legacy truss path deprecated once all components (radiators, shields, welds) are ported.

**Relevant documentation:**
- `docs/SpaceCrafting/SpaceCrafting_new.md` — High-level pipeline overview, Lua interface, mesh building, slider/plate challenges
- `docs/SpaceCrafting/SpaceCraftConstructionProblems.md` — Detailed problem analysis: telescopic damper, plates on girders, welds, slider rail selection strategies
- `docs/SpaceCrafting/SpaceCraftingWithBlocks_new.md` — Block-based construction implementation, wheel attachment workflow
- `docs/SpaceCrafting/SpaceCraftingWithBlocks.md` — Earlier design doc for block-based construction, slider anchoring
- `docs/TrussGeneration/ConstructionBlock.md` — Deep dive into ConstructionBlock system
- `docs/TrussGeneration/truss_low_to_hi.md` — Low-res to high-res truss conversion algorithm

---

## 10. Truss Dynamics & Linear Solvers

### `cpp/common/dynamics/TrussDynamics_d.h` / `.cpp` — Core Elastic FEM Engine

**Algorithms:**
- **Spring-bond force** — `springForce(l, f, par)` uses piecewise stiffness: `k_pull` when `l > l0`, `k_push` when `l < l0`; returns `f = k·(l - l0)` and energy `k·(l-l0)²`.
- **Projective Dynamics (PD)** — Solves `A·p = b` where `A = M/h² + Σ k·(dir⊗dir)` and `b` uses predicted positions. 14 solver methods in `LinSolveMethod` enum: Cholesky (LDLT), sparse Cholesky, conjugate gradient (CG), Jacobi, Gauss-Seidel (GS), Momentum, Chebyshev, FIRE (Fast Inertial Relaxation Engine).
- **FIRE minimizer** — For static relaxation: adaptive MD with velocity damping flip; see Bitzek et al. (2006).
- **Collision detection** — `Buckets` spatial hash for point/edge/face bounding boxes; `evalTrussCollisionImpulses_bonds()` applies momentum-conserving impulses between bonded points.
- **Edge-vertex constraints** — `EdgeVertBond` constrains a vertex to an edge for sliders/actuators.
- **Rotating frame forces** — Optional Coriolis/centrifugal terms.

**Math:** PD linear system: `(M/h² + L)·p_{n+1} = M/h²·(p_n + h·v_n + h²·g) + Σ k·(p_i + rest·dir)` where `L` is the graph Laplacian-like stiffness matrix. The spring Hessian is `k·[(1 - rest/|d|)I + (rest/|d|)(d⊗d)/|d|²]`.

**Literature:** Bouaziz et al. (2014) — "Projective Dynamics"; Bitzek et al. (2006) — "Structural Relaxation Made Simple"; for CG see Shewchuk (1994); for Cholesky see Golub & Van Loan.

### `python/pyTruss/truss.cl` — GPU Truss Solvers

**Algorithms:**
- **Sparse Jacobi** — `jacobi_iteration_sparse`: `x_i^{new} = (b_i + Σ_j k_ij·x_j) / A_ii` with padded neighbor lists.
- **Colored Gauss-Seidel** — `gauss_seidel_iteration_colored`: graph coloring (Luby's MIS) gives independent sets; each color launch updates in parallel.
- **Vertex Block Descent (VBD)** — `vbd_vertex_chunk` / `vbd_vertex_serial`: solve 3×3 Hessian per vertex; chunk variant packs 32 vertices + ≤128 neighbors into local memory.
- **On-the-fly Jacobi/GS** — `jacobi_fly`, `GS_fly`: compute forces in-register without precomputed RHS.
- **Momentum mixing** — `pd_momentum_mix_serial`: Heavy Ball / Chebyshev acceleration.
- **Precomputed RHS** — `precompute_dRHS` / `precompute_dRHS_d`: build displacement-form RHS `b'` and diagonal `Aii'` for float/double solvers.
- **3×3 linear solve** — `solve3x3` via cofactor matrix (Cramer's rule).

**Math:** VBD local solve: `H_i = Σ_j k_ij·I + (rest/|d| - 1)·k_ij·(d⊗d)/|d|²`; solve `H_i·δp = -∇E` for each vertex. Graph coloring ensures no two adjacent vertices update simultaneously.

**Literature:** Fratarcangeli et al. (2016) — "Vivace" (VBD + graph coloring, SIGGRAPH Asia); Luby (1986) — MIS graph coloring; for Chebyshev acceleration see Adams (1985).

### `python/pyTruss/truss_solver.py` — CPU Solver Suite

**Algorithms:**
- **Direct dense solve** — `np.linalg.solve` for small systems.
- **Cholesky (LDLT)** — `scipy.linalg.cho_solve` for pre-factored systems.
- **Iterative solvers** — VBD, Jacobi (sparse/fly), Gauss-Seidel (diff/fly), Heavy Ball momentum, Chebyshev acceleration.
- **Spectral radius estimation** — `estimate_iterative_spectral_radius()` computes `ρ(T)` for convergence analysis.

### `python/pyTruss/sparse.py` & `truss.py` — Graph Coloring

**Algorithms:**
- **Luby's MIS coloring** — `color_graph()` repeatedly picks a random permutation, selects vertices smaller than all neighbors, removes the set, and repeats. Produces independent sets = colors for parallel GS.
- **Sparse neighbor lists** — `build_neighbor_list()`, `neigh_stiffness()`, `neighs_to_dense_arrays()` pad to dense arrays for OpenCL upload.

**Literature:** Luby (1986) — "A Simple Parallel Algorithm for the Maximal Independent Set Problem".

---

## 11. Radiosity, Scattering & X-ray Attenuation

### `cpp/common/dynamics/Radiosity.h` — Thermal Radiosity (C++)

**Algorithms:**
- **View factor + occlusion coupling matrix** — `makeCouplingMatrix()` builds N×N matrix where `M[i,j]` = Lambertian view factor × occlusion. `processTriangles()` subdivides triangles into surface elements.
- **Iterative solver** — Inherits `LinSolver` to solve `(I - R·F)·B = E` for radiosity `B`.

**Math:** View factor between differential areas: `dF_{i→j} = cosθ_i·cosθ_j / (π·r²) · dA_j`. With occlusion: multiply by `(1 - occlusion)`. Matrix form: `B = E + R·F·B` where `R` = reflectivity, `E` = emission.

**Literature:** Cohen & Wallace (1993) — "Radiosity and Realistic Image Synthesis".

### `cpp/common_resources/cl/radiosity.cl` — GPU Radiosity Coupling

**Algorithms:**
- **`occlusion_matrix`** — Brute-force ray-triangle occlusion between element centers.
- **`coupling_matrix`** — Compute `diffusionLightCoupling(d, r², S1, S2)` = `cosθ1·cosθ2 / (r²·(r² + area terms))` and modulate by occlusion.
- **Local memory triangle cache** — Loads obstacles into `__local` array to reduce global memory traffic.
- **Signed-distance ray-in-triangle** — `sdRayTrinagle` / `rayInTriangle` for occlusion tests in ray-aligned coordinate frame.

### `python/Radiosity/Radiosity3D.py` — Standalone 3D Radiosity

**Algorithms:**
- **Face rasterization** — `rasterize_face_to_elems()` uses `HexRasterizerNP` (hex grid polygon rasterization) to subdivide triangular faces into surface elements.
- **View factor matrix** — `compute_view_factors_3d()` computes N×N view factors with Lambertian cosine terms and self-skip.
- **Linear solve** — `solve_radiosity_system_3d()` solves `(I - W)B = P` with front/back emissivity split.
- **Thermal balance** — `calculate_temperatures_3d()` computes `T⁴` from net radiative power.

**Math:** Thermal equilibrium: `P_abs + P_emit = 0` with `P_emit = εσA(T⁴ - T_env⁴)`. For thin sheets, split front/back emissivity.

### `python/pyScatter/SpacecraftSimulation.cl` — Occlusion & X-ray Attenuation

**Algorithms:**
- **`compute_occlusion`** — Brute-force Möller-Trumbore ray-triangle intersection between element centers; writes binary occlusion matrix. Skips self-face.
- **`compute_occlusion_tiled`** — Tiled variant with cluster culling: workgroup loads `TILE×TILE` points into local memory; broad-phase `ray_sphere_intersect` against cluster bounding spheres; cooperative narrow-phase.
- **`compute_attenuation`** — X-ray source → detector grid: for each detector pixel, cast ray and accumulate optical depth `τ = Σ μ·thickness` through thin triangular sheets (Beer-Lambert law: `I = I₀·exp(-τ)`).

**Math:** Möller-Trumbore ray-triangle intersection (standard). Beer-Lambert: `I/I₀ = exp(-∫ μ(s) ds)`. Cluster culling uses bounding-sphere ray intersection for broad phase.

**Literature:** Möller & Trumbore (1997) — "Fast, Minimum Storage Ray-Triangle Intersection"; for Beer-Lambert see any radiative transfer text (e.g., Modest).

### `python/pyScatter/xray_sim.py` — Monte Carlo X-ray

**Algorithms:**
- **Procedural primitive generation** — Random tubes (cylinders) and triangles (plates).
- **Spatial clustering** — Groups primitives into clusters of ≤`CLUSTER_SIZE` for GPU BVH-style culling.
- **Detector ray casting** — Source-to-detector rays accumulate attenuation through primitives.

---

## 12. MHD / Electromagnetic Simulation

### `js/mhd_demo/physics.js` — WebGL MHD Plasma Nozzle

**Algorithms:**
- **Biot-Savart for current loops** — `coilField(r,z,I,a)` computes magnetic field of a circular coil using complete elliptic integrals `K(m)` and `E(m)`.
- **Parabolic cage geometry** — `makeParabolicCage()` places coils on a paraboloid.
- **Plasma control-point method** — `stepSimulation()` advances plasma control points so that `B=0` inside plasma (diamagnetic) and `B=B_sc` at cage control points (flux conservation).
- **Mutual/self inductance** — Computes coil coupling and energy.

**Math:** Biot-Savart field of a circular loop on-axis: `B_z = μ₀I / (2√((a+r)²+z²)) · [K(m) + (a²-r²-z²)/((a-r)²+z²) · E(m)]` with `m = 4ar / ((a+r)²+z²)`. Flux conservation: `Φ = B·A` constant during plasma expansion.

**Literature:** Jackson (1999) — Classical Electrodynamics §5; for elliptic integrals see Abramowitz & Stegun.

### `doc/python/MHD/inductance_core.py` — Python Inductance Core

**Algorithms:**
- **Mutual inductance** — `calc_mutual_inductance()` and `calc_self_inductance()` using `scipy.special.ellipk` / `ellipe`.
- **Inductance matrix** — `build_inductance_matrix()` for coil-gun and plasma nozzle circuit equations.
- **Biot-Savart on grid** — `field_loop_rz()` computes `(Br, Bz)` components of a circular current loop on a 2D grid, enabling field visualization and force integration.
- **Parabolic nozzle generation** — `generate_parabolic_nozzle()` creates coil positions on a paraboloid `z = A·r² + z_start` with equidistant radii.

### `doc/python/MHD/demo_plasma_dynamics_flux.py` — Dynamic Plasma Simulation

**Algorithms:**
- **Dynamic plasma coil** — Euler integration of plasma ring motion under Lorentz force + gas pressure, with flux conservation constraint.
- **Adiabatic expansion** — Plasma pressure decays as plasma expands (sphere model): `p·V^γ = const`.
- **Flux conservation** — Total magnetic flux `Φ = B·A` preserved as plasma pushes field lines outward; current induced in coils to compensate.

### `doc/python/MHD/demo_coil_motion_flux.py` — Coil Motion with Flux Conservation

**Algorithms:**
- **argparse CLI** — Controls: `n-rings`, `r_throat`/`r_exit`, `z_start`/`z_end`, SC coil `radius`/`z`/`current`, plasma `r0`/`r1`/`z0`/`z1`.
- **Geometry visualization** — Initial and final panels, full symmetric r-plane with coil copies at `±r`, HSV B-field background (hue=direction, brightness scaled), streamplot field lines.

### `doc/python/MHD/fast_eliptke_Abramowitz.py` — Fast Elliptic Integrals

**Algorithms:**
- **Abramowitz & Stegun approximations** — Polynomial/rational approximations for complete elliptic integrals `K(m)` and `E(m)` with ~1e-8 accuracy, faster than `scipy.special` for tight loops.

### `cpp/libs/KosmoSuite/cpp/elmag.h` — C++ Electromagnetic Fields

**Algorithms:**
- **Biot-Savart for coils** — Magnetic field computation from arbitrary current loops.
- **Lorentz force integration** — Force on charged particles in magnetic fields.
- **Exported via C API** — `KosmoSuite.cpp` wraps for Python/ctypes access.

### MHD ↔ Spacecraft Integration Vision

The MHD plasma nozzle is currently a **standalone demo** — not connected to the spacecraft thruster model. The integration vision includes:
- **Magnetic nozzle thruster** — Link `Thruster` class to MHD simulation parameters (coil geometry, plasma properties); compute thrust by integrating magnetic pressure on cage coils → net axial force.
- **MHD ↔ truss coupling** — Couple MHD force to `TrussDynamics` as external force on nozzle attachment points; magnetic forces acting on conductors for tensegrity ship designs.
- **Voltage induction** — Voltage generated on metallic spacecraft components by movement in magnetic fields.
- **Tether systems** — Electrodynamic tethers interacting with planetary magnetospheres (encyclopedia only, no code).
- **Minimagnetosphere rocket** — Large current loops generating magnetic fields that interact with solar wind (encyclopedia only, no code).

### `doc/python/MHD/doc/MHD_Plasma_Nozzle_Simulation.md` — MHD Design Document

**Physics:** Cylindrical MHD, flux conservation vs control-point method, Biot-Savart with elliptic integrals, plasma dynamics, cage resistance, stability (Rayleigh-Taylor, kink modes), implementation roadmap.

---

## 13. Space Combat Physics

### `cpp/common/Orbital/spaceCombat.h` — Weapon & Damage Physics

**Algorithms:**
- **Laser diffraction** — `difractionLimit_spot(λ, D, L) = L·λ/D` gives spot radius; `difractionLimit_intensity()` = `(D/(L·λ))²` gives intensity.
- **Kinetic impact dispersion** — `kineticDispersion()` computes velocity spread after inelastic projectile-shield collision: `dv = sqrt((v0 - v1)·v1)` where `v1 = v0·m0/(m0+m_shield)`.
- **Whipple shield** — Layered armor impact model; `whippleShieldType` with multi-layer `impact()` method that modifies projectile mass/velocity through each layer.
- **Weapon types** — `SpaceGunType` with `kind` (0=laser, 1=railgun), `getMuzzleVelocity()` two-stage acceleration (force-limited then power-limited). Mass drivers (magnetic/ablation/electrospray), plasma, neutralized ion beams, nuclear missiles.
- **Dynamic accuracy** — `SpaceSalvo::getSpread()` computes spread from distance + firing platform maneuvering acceleration.
- **Combat orchestration** — `CombatAssembly` manages salvos → targets → hit probability → damage application. `ProjectedTarget` with HP, damage tolerance, `getDamage()`.

**Math:** Laser spot: diffraction-limited angular resolution `θ = 1.22·λ/D`, spot radius `r = θ·L`. Kinetic energy `E = ½mv²`; momentum conservation in inelastic collision. Railgun: `v_max = sqrt(2·P·L/m)` (power-limited) or `v = F·t/m` (force-limited).

### Encyclopedia Weapon Physics (`encyclopedia/space_warfare/02_Weapons.md`)

**Weapon categories:**
- **Energy beams**: gas lasers (CO₂, excimer), plasma-dynamic lasers, nuclear-pumped lasers, X-ray lasers — almost unlimited ammunition, near-light speed, but extreme peak power demands, large size/mass, diffraction limit.
- **Particle beams**: charged particle beams (electron, ion), neutral particle beams — limited by beam spreading, neutralization, space charge.
- **Solid projectiles**: kinetic (mass drivers, railguns), nuclear (fission, fusion, neutron bombs) — high penetration, long flight time, require long acceleration path.
- **Guided missiles**: self-propelled, maneuverable — short-range engagements.

### `cpp/apps/OrbitalWar/spaceTactics.cpp` — Combat Game

**Algorithms:**
- **Real-time space combat** — Combines `SpaceWorld` N-body physics with `spaceCombat` weapons and `TrussDynamics` ship damage.
- **Trajectory splines** — `SplineManager` for planned maneuvers.
- **Time scrubbing** — Replay simulation forward/backward.

---

## 14. Orbital Mechanics & Solar System

### `cpp/common/Orbital/SpaceBodies.h` — Orbital Elements & Kepler

**Algorithms:**
- **Classical orbital elements** — `OrbitalElements` struct: semi-major axis `a`, eccentricity `e`, inclination `i`, longitude of ascending node `Ω`, argument of periapsis `ω`, mean anomaly `M`, period, epoch.
- **True anomaly solver** — `true_anomaly(ma, ec, errConv)` iteratively solves Kepler's equation `M = E - e·sin(E)` for eccentric anomaly `E`, then converts to true anomaly `ν`.
- **Vis-viva equation** — `speed(r, M) = sqrt(GM·(2/r - 1/a))` gives orbital speed at radius `r` around body of mass `M`.
- **Epoch propagation** — `pointAtEpoch()` advances orbital position using mean motion `n = 2π/T`; `toPoints()` converts elements to Cartesian position/velocity.
- **Asteroid database loading** — `fromString_astorb()` parses real asteroid orbital elements from the Lowell astorb database (`astorb_with_diameter.dat`, 574K entries).

**Math:** Kepler's equation: `M = E - e·sin(E)` (transcendental, solved iteratively). Vis-viva: `v² = GM(2/r - 1/a)`. Position from elements: rotation through `Ω`, `i`, `ω`.

### `cpp/common/Orbital/SpaceWorld.h` — N-Body Simulation

**Algorithms:**
- **N-body gravity** — `getDerivODE()` computes gravitational forces between all bodies + thrust acceleration. Dual representation: Keplerian propagation for planets (analytical), N-body integration for ships (numerical).
- **Trajectory prediction** — `predictTrjs()` integrates forward for combat planning.
- **RKF45 integration** — `ODEintegrator_RKF45` adaptive step size 4(5) Runge-Kutta-Fehlberg.

**Math:** Newton's law of gravitation: `F = G·m₁·m₂/r²`; n-body acceleration `a_i = Σ_j G·m_j·(r_j - r_i)/|r_j - r_i|³`. RKF45 uses 6 function evaluations per step with error estimation.

**Literature:** Hairer et al. (1993) — Solving ODE I; Fehlberg (1970) — NASA TR R-315.

### `cpp/common/dynamics/ODEintegrator.h` & `DynamicOpt.h` — Integrators

**Algorithms:**
- **Euler** — `ODEintegrator` simple first-order.
- **RKF45** — `ODEintegrator_RKF45` adaptive 4(5) Runge-Kutta-Fehlberg (primary orbital integrator).
- **LeapFrog (symplectic)** — `DynamicOpt::move_LeapFrog()` — velocity Verlet variant: `v_{k+1/2} = v_{k-1/2} + a·dt`, `x_{k+1} = x_k + v_{k+1/2}·dt`. Symplectic → preserves phase-space volume, good for long-term orbital integration.
- **FIRE** — `DynamicOpt::move_FIRE()` — Fast Inertial Relaxation Engine: adaptive `dt` and damping based on force-velocity alignment. Used for trajectory optimization and static relaxation.

**Literature:** Bitzek et al. (2006) — "Structural Relaxation Made Simple"; for symplectic integrators see Hairer et al. (2006) — Geometric Numerical Integration.

### `cpp/common/math/SplineManager.h`, `CubicBSpline.h`, `spline_hermite.h` — Splines

**Algorithms:**
- **Non-uniform Hermite spline** — `SplineManager`: `eval()`, `evalUniform()`, `insertPoint()` (placeholder — `return -1`), `removePoint()`. Binary search for time index.
- **Cubic B-spline** — `CubicBSpline`: `val()`, `dval()`, `ddval()` for position, velocity, acceleration. Basis functions `basis()`, `dbasis()`, `ddbasis()`.
- **Hermite basis** — `spline_hermite.h`: `basis()`, `dbasis()`, `ddbasis()`, `curve_point()`.

**Math:** B-spline basis: piecewise polynomial with local support (C² continuity). Hermite: cubic with specified endpoint values and tangents.

### `cpp/apps/OrbitalWar/TrajectoryVariation.h` — Trajectory Optimization

**Algorithms:**
- **B-spline control point optimization** — `getTrajectoryVariation()` parameterizes thrust direction/magnitude as B-spline control points (20 points in test), minimizes thrust integral (fuel consumption).
- **FIRE optimizer** — Uses `DynamicOpt` with FIRE strategy to optimize control points.
- **Multi-body gravity** — Evaluates trajectory under gravitational influence of multiple bodies.

**Math:** Objective: `J = ∫ |T(t)|² dt` minimized over control points. Thrust: `T(t) = Σ_i B_i(t)·c_i` where `B_i` are B-spline basis functions and `c_i` are control points.

**Literature:** Betts (2010) — "Practical Methods for Optimal Control"; for FIRE see Bitzek et al. (2006).

### `python/OrbitalWar/trajectoryOptmization.py` & `.cl`

**Algorithms:**
- **OpenCL trajectory solver** — `TrajectorySolver` packs ephemeris knots for multiple celestial bodies, control points for the spacecraft, and evaluates cost / gradient on GPU.
- **Multiple-body patched trajectory** — Each body has its own `t0`, `dt`, and knot array; kernels interpolate positions at sample times.
- **Gradient-free / gradient-based optimization** — Search over thrust direction/time to minimize fuel or maximize final mass.

**Math:** Body position interpolation from knots (likely cubic Hermite or Lagrange). Rocket equation: `Δv = I_sp·g0·ln(m0/mf)`. Continuous thrust: integrate `a = T/m` with mass depletion `dm/dt = -T/(I_sp·g0)`.

**Literature:** Betts (2010) — "Practical Methods for Optimal Control and Estimation"; for patched conic see Bate et al. — Fundamentals of Astrodynamics.

---

## 15. Nuclear Propulsion & Radiation Physics

### `cpp/libs/KosmoSuite/cpp/fissionPulse.h` — Nuclear Fission Pulse Model

**Algorithms:**
- **Fission yield ODE** — Integrates 5 state variables: assembly radius `R`, velocity `v`, fissile nuclei count `Nf`, neutron population `Nn`, energy released `Q`. Uses RKF45 integrator.
- **Neutron chain reaction** — `interactions = Nn · generation_rate · σ_total · Nf / R²`; fissions = `fission_share · interactions`; spontaneous fissions = `spontaneous_rate · Nf`.
- **Energy release** — `dQ = E_fission · (spontal + fissions)` accumulates total energy.
- **Trigger mechanism** — `set_trigger(time_trigger, R_trigger, Nn_spark)` injects neutrons at specified time or compression radius (implosion trigger).
- **Parameters** — Cross-sections, fission share, back-scatter share, generation rate, spontaneous fission rate, energy per fission, neutron multiplicity.

**Math:** Rate equations: `dNf/dt = -spontal - fissions`, `dNn/dt = nmult_spontal·spontal + nmult·fissions + back_scatter·interactions - generation_rate·Nn`, `dQ/dt = E_fission·(spontal + fissions)`. Force from plasma pressure: `F = (2/3)·Q/R³ · area`.

**Literature:** nuclearweaponarchive.org — Nuclear Weapons FAQ; Hansen (1988) — "U.S. Nuclear Weapons".

### `cpp/libs/KosmoSuite/cpp/neutronTrace.h` — Monte Carlo Neutron Transport

**Algorithms:**
- **Nuclear material model** — `NuclearMaterial` with spontaneous fission rate, neutron multiplicity, fission/capture cross-sections, particle density, mean free path.
- **Multi-layer ray tracing** — `NeutronTrace` traces neutrons through spherical shell layers, computing fission/capture probabilities per layer.
- **Ray-shell intersection** — Computes path length through each shell; dimensionless distance `mfps = length / mean_free_path`.
- **Fission/capture scoring** — Accumulates fission density and capture density per layer.

**Math:** Mean free path: `λ = 1/(N_d · σ_total)` where `N_d = N_A · ρ / M`. Interaction probability: `P = 1 - exp(-l/λ)`. Fission share: `σ_f / σ_total`.

### `doc/python/Burn1D/implosion_solver.py` — Spherical Implosion

**Algorithms:**
- **Von Neumann-Richtmyer staggered grid** — Lagrangian mesh with artificial viscosity for shock capturing; staggered position/velocity grids.
- **DT fusion rate** — Temperature-dependent fusion reaction rate `R(T) ∝ n_D·n_T·⟨σv⟩(T)`.
- **Neutron diffusion** — Multi-group neutron transport within the imploding assembly.
- **Material layers** — Multiple shells with different EOS (equation of state), densities, and nuclear properties.
- **Numba acceleration** — JIT-compiled inner loops for performance.

**Math:** Artificial viscosity: `q = ρ·(Δu)²` when compression, `q = 0` when expansion. Fusion: `dN_fusion/dt = n_D·n_T·⟨σv⟩(T)`. Energy deposition: `E_fusion = 17.6 MeV` per DT reaction.

**Literature:** Von Neumann & Richtmyer (1950) — "A Method for the Numerical Calculation of Hydrodynamic Shocks".

### `doc/python/Burn1D/neutron_diffusion_solver.py` — Multi-Group Neutron Diffusion

**Algorithms:**
- **Multi-group diffusion** — Solves `1/ν_g · dφ_g/dt = ∇·(D_g·∇φ_g) - Σ_a,g·φ_g + Σ_{g'→g}·φ_{g'} + S_g` for each energy group `g`.
- **Burnup/depletion** — Tracks isotope concentrations over time: `dN_i/dt = -σ_a,i·φ·N_i + production terms`.
- **Criticality** — Computes effective multiplication factor `k_eff` from eigenvalue solve.
- **Application** — Space reactor criticality, radiation shielding design.

### `doc/python/Burn1D/euler_tube_solver.py` — 1D Compressible Flow

**Algorithms:**
- **1D Euler equations** — Conservation of mass, momentum, energy in variable-geometry tube.
- **Rusanov flux** — `F_Rusanov = ½(F_L + F_R) - ½·S_max·(U_R - U_L)` where `S_max = max(|v|+c)` on each side.
- **Variable geometry** — Nozzle cross-section `A(x)` included in flux computation.
- **Application** — Nozzle flow, propellant line dynamics.

### `doc/python/Burn1D/pulsejet_solver.py` — Lagrangian Pulsejet

**Algorithms:**
- **5-species combustion** — Tracks fuel, oxidizer, products, intermediates, inert gas.
- **Lagrangian mesh** — Material interfaces tracked explicitly; no mixing errors.
- **Pulse cycle** — Compression → ignition → expansion → exhaust.

### `cpp/common/dynamics/RayScatter.h` — Monte Carlo Ray Scattering

**Algorithms:**
- **Scatter material** — `ScatterMaterial` with mean free path `λ`, angular distribution (isotropic or anisotropic).
- **Ray path** — `RayPath` records scatter events, distances, energy deposition.
- **Multi-mesh tracing** — `RayScatterWorld` traces rays through multiple triangle meshes, computing scattering and absorption.
- **Application** — Neutron/gamma radiation transport through spacecraft geometry, X-ray scattering from nuclear explosions.

**Math:** Beer-Lambert attenuation: `P(survive to distance d) = exp(-d/λ)`. Scatter angle: sampled from phase function (e.g., Henyey-Greenstein for anisotropic).

### `cpp/libs/KosmoSuite/cpp/sphericalShockWaves.h` & `shockWavesSpherical.h` — Spherical Shock Waves

**Algorithms:**
- **Compressible EOS** — Adiabatic `p·V^γ = const` with material-specific `γ`.
- **Spherical shock propagation** — Tracks shock radius, pressure, velocity through layered materials.
- **Application** — Nuclear explosion effects on spacecraft structures, pusher plate impulse.

### Encyclopedia Propulsion Physics (`encyclopedia/space_warfare/04_Propulsion.md`)

**Propulsion categories:**
- **Conventional thermal**: chemical, nuclear thermal (fission-heated propellant), solar/electric thermal — high thrust, limited I_sp.
- **Nuclear pulse (Orion)**: series of small nuclear explosions behind pusher plate — very high Δv and thrust, enormous structural loads.
- **Fusion magnetic nozzles**: magnetic mirror lines, tokamak/stellarator, Polywell — fusion plasma as both energy source and working medium; limits from plasma confinement, density, temperature.
- **Thermal plasma / EM acceleration**: VASIMR-like, ion engines, railguns as propulsion (mass-drivers).
- **Externally-impulsive**: solar sails, magnetic sails, electrodynamic tethers — no carried propellant, very low acceleration.
- **Infrastructure**: fixed magnetic tracks, braking/acceleration tracks, space elevators — strategic targets in warfare.

### Spacecraft Propulsion Integration Vision

The nuclear propulsion solvers are currently **standalone** — not connected to the spacecraft simulator. Integration tasks (from `doc/ToDos/SpacecraftSimulator.todo.md`):
- Couple implosion solver impulse output to `TrussDynamics` as external force on pusher plate.
- Use neutron diffusion solver for radiation shielding design (couple with `Radiosity` for surface heating).
- Port critical 1D solvers to C++ or OpenCL for real-time integration.
- Define spacecraft nuclear propulsion component model (reactor, shield, pusher plate, nozzle).
- `PulseEngine` struct in `spaceCombat.h` provides the high-level interface: `fuel_energy_density`, `burnUp`, `nozzle_efficiency`, `pulse_fuel`, `pulse_inert`, `rate`, `evalPulse()`.

---

## 16. Sensor Systems & Diffraction-Limited Optics

### Existing: Laser Diffraction in `spaceCombat.h`

**Algorithms:**
- `difractionLimit_spot(λ, D, L) = L·λ/D` — spot radius at distance `L` for wavelength `λ` and aperture `D`.
- `difractionLimit_intensity(λ, D, L) = (D/(L·λ))²` — intensity at target (inverse-square of spot radius).
- `LaserGunType` struct: `power` (W, continuous), `peak` (W, peak), `aperture` (m), `wavelength_min`/`wavelength_max` (m).

**Math:** Diffraction-limited angular resolution: `θ = 1.22·λ/D` (Airy disk, first zero). Spot radius: `r = θ·L`. Intensity: `I = P / (π·r²) ∝ D²/(λ²·L²)`.

### Vision: Sensor & Detector System (Greenfield)

No sensor/detector simulation exists yet. The planned system includes:

- **Numerical array aperture** — Wave optics interference simulation for distributed sensor arrays. Instead of a single aperture `D`, an array of `N` small apertures produces an effective aperture determined by array geometry. Interference pattern: `I(θ) = I₀·[sin(N·π·d·sin(θ)/λ) / (N·sin(π·d·sin(θ)/λ))]²` where `d` is element spacing.
- **Telescope resolution** — Angular resolution `θ = 1.22·λ/D` determines smallest resolvable feature. For a telescope of aperture `D` at wavelength `λ`, a target at distance `L` has resolution `Δx = θ·L`.
- **Detection range** — Signal-to-noise ratio (SNR) determines maximum detection range. `SNR = P_signal / P_noise` where `P_signal = I·A_detector` (intensity × collecting area) and `P_noise = sqrt(k_B·T·B·R)` (Johnson noise) or photon noise `sqrt(N_photon)`.
- **Phased array optics** — Synthetic aperture from distributed sensor elements. Effective aperture `D_eff` determined by maximum baseline. Inter-element phase control enables electronic beam steering.
- **Imaging pipeline** — Point spread function (PSF) from diffraction, aberration, atmospheric distortion (for ground-based). Deconvolution to recover true image.

**Math:** Array factor for `N`-element linear array: `AF(θ) = Σ_n w_n · exp(i·k·d_n·sin(θ))`. Effective aperture: `D_eff ≈ 2·B_max` (maximum baseline). SNR-limited detection range: `R_max = sqrt(P·A/(SNR_min·N_0))` where `N_0` is noise spectral density.

---

## 17. Weapon Design Physics

### Existing Weapon Models in `spaceCombat.h`

**Algorithms:**
- **`SpaceGunType`** — `kind` (0=laser, 1=railgun), `length`, `maxForce`, `maxPower`. `getMuzzleVelocity()` computes two-stage acceleration: force-limited (constant `F`) then power-limited (constant `P`, `F = P/v`).
- **`ProjectileType`** — `mass`, `caliber` for solid projectiles.
- **`LaserGunType`** — `power`, `peak`, `aperture`, `wavelength_min`/`wavelength_max`.
- **`whippleShieldType`** — Multi-layer spaced armor: `impact()` method steps projectile through each layer, reducing mass/velocity via inelastic collision + dispersion.
- **`SpaceSalvo::getSpread()`** — Dynamic accuracy: spread depends on distance to target and firing platform maneuvering acceleration.
- **`CombatAssembly`** — Orchestrates salvos → targets → hit probability → damage application.

### Encyclopedia Weapon Physics (`encyclopedia/space_warfare/02_Weapons.md`)

**Detailed weapon categories:**
- **Gas lasers**: CO₂ (high efficiency, IR), excimer (UV, short wavelength → smaller diffraction spot) — advantages: almost unlimited ammunition, near-light speed; disadvantages: extreme peak power, large size/mass, thermal management.
- **Plasma-dynamic lasers**: Nuclear-pumped lasers using excitation from nuclear explosion X-rays — extreme power, single-shot.
- **X-ray lasers**: Nuclear-pumped, very short wavelength → very small diffraction spot → long effective range.
- **Particle beams**: Charged (electron, ion) — limited by space charge spreading, can be steered; Neutral — no steering, but no space charge spreading, longer range.
- **Solid projectiles**: Magnetic (railguns/coilguns) — optimal energy efficiency (60-80%), limited by magnetic field strength; Ablation — neutralized ion beam ablates projectile surface, lower efficiency, limited by yield strength.
- **Guided missiles**: Self-propelled, maneuverable, short-range.

### Vision: Physics-Emergent Weapons

The goal is that weapons are **not predefined types** but emerge from component assembly and physical principles:

- **Railguns / gauss guns** — Magnetic acceleration of solid projectiles along a rail. Performance determined by: rail length `L`, magnetic field `B`, current `I`, projectile mass `m`. Muzzle velocity: `v = sqrt(2·F·L/m)` where `F = B·I·l` (Lorentz force). Limited by rail erosion, power supply, heat dissipation.
- **Mass drivers** — Coilgun variant: sequential electromagnetic coils accelerate projectile. Higher efficiency, gentler acceleration, more complex timing.
- **Particle accelerators** — Electron/ion beams for beam weapons. Range limited by beam spreading (Coulomb repulsion for charged beams), neutralization for neutral beams. Damage by energy deposition: `dE/dx` (stopping power).
- **Ablation cannons** — Neutralized ion beam ablates projectile surface, providing thrust. Lower efficiency than magnetic, but no rail erosion. Limited by yield strength of projectile material.
- **Nuclear weapons** — Fission (yield from `fissionPulse.h`), fusion (yield from `implosion_solver.py`), neutron bombs (enhanced radiation). Effects: blast (spherical shock), thermal (radiosity), radiation (neutron transport, X-ray attenuation).

**Math:** Railgun: `v = ∫(B·I·l/m) dt` with `P = F·v = B·I·l·v` (power-limited at high velocity). Particle beam: `θ_div ≈ sqrt(k_B·T_e / (m·c²))` (thermal divergence) for neutralized beam. Stopping power: Bethe-Bloch formula `dE/dx ∝ z²·Z·ρ / (β²) · ln(...)`.

---

# Part III — Cross-Reference

## 18. Cross-Language Algorithm Map

| Algorithm | C++ | JS | Python | OpenCL | Docs |
|---|---|---|---|---|---|
| **Component model** | `SpaceCraft.h`, `SpaceCraftComponents.h` | `SpaceCraft.js` | — | — | SpaceCrafting.md |
| **Lua construction API** | `EditSpaceCraft.h` | — | — | — | Codebase_Reference_Map.md |
| **Low-res OBJ sketch** | `SpaceCraftFromOBJ.h` | — | — | — | spaceCraft_mesh_export_cli.md |
| **Blocks mesh build** | `SpaceCraft2Mesh2.h`, `SpaceCraft2Mesh_blocks.h` | `SpaceCraft2Mesh.js` | — | — | SpaceCraftingWithBlocks.md |
| **UV mesh generators (nozzle/damper)** | `DrawUV.h` (partial) | `MeshGenerators.js`, `MeshesUV.js` | — | — | SpaceCraftConstructionProblems.md |
| **Dynamic mesh editing** | `MeshBuilder2.h` | `common_js/MeshBuilder.js` | — | — | MeshBuilder2.md |
| **Truss data structure** | `Truss.h` | — | `pyTruss/truss.py` | — | — |
| **Projective dynamics** | `TrussDynamics_d.h/.cpp` | — | `pyTruss/projective_dynamics.py` | `pyTruss/truss.cl` | Codebase_Reference_Map.md |
| **Cholesky LDLT** | `Cholesky.h` | — | `pyTruss/truss_solver.py` | — | — |
| **Conjugate gradient** | `CG.h` (via `TrussDynamics_d`) | — | `constrain_solver.py` | — | Shewchuk (1994) |
| **Jacobi / GS** | `TrussDynamics_d.cpp` | — | `pyTruss/truss_solver.py`, `sparse.py` | `pyTruss/truss.cl` | — |
| **VBD** | — | — | `pyTruss/truss_solver.py` | `pyTruss/truss.cl` | Fratarcangeli et al. (2016) |
| **Graph coloring (Vivace)** | — | — | `pyTruss/truss.py`, `sparse.py` | `pyTruss/truss.cl` | Vivace_graphColoring_GaussSeidel.md |
| **Chebyshev acceleration** | `TrussDynamics_d.cpp` | — | `pyTruss/IterativeLinearSolvers.py` | — | — |
| **FIRE minimizer** | `TrussDynamics_d.cpp` | — | — | — | Bitzek et al. (2006) |
| **Collision (truss)** | `TrussDynamics_d.h` (`Buckets`) | — | — | — | Codebase_Reference_Map.md |
| **Collision (particle)** | — | — | `particleCollisions2D/` | `constrains.cl` | particle_collisions.md |
| **Radiosity coupling** | `Radiosity.h` | — | `Radiosity3D.py`, `Radiosity.py` | `radiosity.cl` | Radiosity.md |
| **Triangle occlusion** | `TriangleRayTracer.h` | — | `TriangleOcclusionRaytracer.py` | `radiosity.cl`, `SpacecraftSimulation.cl` | — |
| **X-ray attenuation** | — | — | `pyScatter/xray_sim.py`, `AttenuationTest.py` | `SpacecraftSimulation.cl` | MonteCarloScattere.md |
| **MHD / Biot-Savart** | — | `js/mhd_demo/` | `doc/python/MHD/inductance_core.py` | — | MHD_Plasma_Nozzle_Simulation.md |
| **Space combat weapons** | `spaceCombat.h` | — | `projects/SpaceCombat/` | — | spaceCombat.md |
| **N-body orbital mechanics** | `SpaceWorld.h` | — | `spacetactics.py` | — | SpaceWorld.md |
| **Trajectory optimization** | `TrajectoryVariation.h`, `test_OptContinuousThrust.cpp` | — | `OrbitalWar/trajectoryOptmization.py` | `trajectoryOptmization.cl` | — |
| **Nuclear propulsion 1D** | — | — | `doc/python/Burn1D/` | — | (various Burn1D docs) |
| **Fission pulse model** | `cpp/libs/KosmoSuite/cpp/fissionPulse.h` | — | `test_KosmoSuite_FissionPulse.py` | — | — |
| **Neutron transport** | `cpp/libs/KosmoSuite/cpp/neutronTrace.h` | — | `Burn1D/neutron_diffusion_solver.py` | — | — |
| **Spherical shock waves** | `cpp/libs/KosmoSuite/cpp/sphericalShockWaves.h` | — | — | — | — |
| **Monte Carlo ray scattering** | `RayScatter.h` | — | — | — | MonteCarloScattere.md |
| **Multi-stage launch ODE** | `cpp/libs/KosmoSuite/cpp/SpaceLaunchODE.h` | — | `pySimE/space/` | — | — |
| **Electromagnetic fields** | `cpp/libs/KosmoSuite/cpp/elmag.h` | — | — | — | — |
| **Orbital elements / vis-viva** | `SpaceBodies.h` | — | — | — | — |
| **ODE integrators (RKF45, LeapFrog, FIRE)** | `ODEintegrator.h`, `DynamicOpt.h` | — | — | — | — |
| **Splines (Hermite, B-spline)** | `spline_hermite.h`, `CubicBSpline.h`, `SplineManager.h` | `common_js/SplineCubic.js` | — | — | SplineManager.md |
| **Kinematic solver (slider constraints)** | `KinematicSolver.h` | — | — | — | — |
| **Linear elasticity** | `LinearElasticity.h` | — | — | — | — |
| **Deformable polylines** | `SoftPolyLine2D.h`, `SoftPolyLine3D.h` | — | — | — | — |
| **Jupyter combat models** | — | — | `projects/SpaceCombat/` | — | — |
| **Encyclopedia of space warfare** | — | — | — | — | `encyclopedia/space_warfare/` (7 chapters) |
| **Topical audits** | — | — | — | — | `doc/TopicalAudit/` (5 audits) |

---

## 19. Algorithm & Physics Reference — What Is Where

### If you are looking for...

| Problem | Where to look | Algorithm / Physics |
|---|---|---|
| **Spaceship editor (C++)** | `SpaceCraftEditorNew.cpp`, `EditSpaceCraft.h`, `SpaceCraftDraw.h` | Lua-driven CAD editor with 3D picking |
| **Spaceship editor (web)** | `js/spacecraft_editor/` | WebGL CAD editor with gizmos, selection, command history |
| **Build ship from Lua script** | `EditSpaceCraft.h` + `cpp/apps/OrbitalWar/data/*.lua` | Component table → `SpaceCraft::add_*` |
| **Import low-res OBJ sketch** | `SpaceCraftFromOBJ.h` | `v`/`l`/`f` → nodes/girders/plates with deferred fulfillment |
| **Convert sketch to sim-ready mesh** | `SpaceCraft2Mesh2.h` / `SpaceCraft2Mesh_blocks.h` | `BuildCraft_blocks` → `Mesh::Builder2` → `TrussDynamics_d` |
| **Procedural nozzle / damper** | `js/constructionBlockTests.js`, `js/MeshGenerators.js` | UV parametric surfaces: `TubeSheet`, `ParametricParabolaPatch` |
| **Dynamic mesh editing (weld/collapse/bevel)** | `MeshBuilder2.h` | SDF selection, `vert_weld`, `vert_collapse`, `bevel`, `extrude` |
| **Truss dynamics CPU** | `TrussDynamics_d.h/.cpp` | Projective dynamics with 14 solver methods |
| **Truss dynamics GPU** | `python/pyTruss/truss.cl` + `truss_solver_ocl_new.py` | VBD, Jacobi, GS, momentum, Chebyshev on GPU |
| **Graph coloring for parallel GS** | `python/pyTruss/truss.py` / `sparse.py` | Luby's MIS coloring |
| **Projective dynamics math** | `python/pyTruss/projective_dynamics.py` | `make_pd_matrix`, `make_pd_rhs` |
| **Thermal radiosity (C++)** | `Radiosity.h` + `radiosity.cl` | View factor + occlusion coupling matrix |
| **Thermal radiosity (Python)** | `python/Radiosity/Radiosity3D.py` | Face rasterization → view factors → solve → temperatures |
| **X-ray / radiation attenuation through ship** | `python/pyScatter/SpacecraftSimulation.cl` + `xray_sim.py` | Ray-triangle intersection + Beer-Lambert optical depth |
| **Monte Carlo scattering** | `python/pyScatter/MonteCarloScattere.md` | Monte Carlo particle transport |
| **MHD plasma nozzle** | `js/mhd_demo/physics.js` | Biot-Savart with elliptic integrals K/E, flux conservation |
| **Coil inductance** | `doc/python/MHD/inductance_core.py` | Elliptic integral mutual/self inductance |
| **Space combat weapons** | `cpp/common/Orbital/spaceCombat.h` | Lasers (diffraction), mass drivers, Whipple shields |
| **N-body orbital mechanics** | `cpp/common/Orbital/SpaceWorld.h` | Newtonian gravity + RKF45 integration |
| **Trajectory optimization** | `python/OrbitalWar/trajectoryOptmization.py` | OpenCL continuous-thrust optimizer |
| **Nuclear pulse propulsion 1D** | `doc/python/Burn1D/implosion_solver.py` | Von Neumann-Richtmyer + fusion + neutron diffusion |
| **Compressible nozzle flow 1D** | `doc/python/Burn1D/euler_tube_solver.py` | Rusanov flux, 1D Euler |
| **Particle collision on GPU** | `python/particleCollisions2D/constrains.cl` | Unified bond+collision Jacobi with broad phase |

---

## 20. Quick Reference — Most Important Files

| Need | Start Here |
|---|---|
| Component data model | `cpp/common/Orbital/SpaceCraft.h`, `SpaceCraftComponents.h` |
| Lua construction API | `cpp/common/Orbital/EditSpaceCraft.h` |
| Mesh builder | `cpp/common/geometry/MeshBuilder2.h` |
| Mesh conversion (editor path) | `cpp/common/Orbital/SpaceCraft2Mesh2.h` |
| Mesh conversion (CLI path) | `cpp/common/Orbital/SpaceCraft2Mesh_blocks.h` |
| OBJ sketch import | `cpp/common/Orbital/SpaceCraftFromOBJ.h` |
| Truss dynamics CPU | `cpp/common/dynamics/TrussDynamics_d.h`, `.cpp` |
| Truss dynamics GPU | `python/pyTruss/truss.cl`, `truss_solver_ocl_new.py` |
| Radiosity (C++) | `cpp/common/dynamics/Radiosity.h`, `TriangleRayTracer.h` |
| Radiosity (Python) | `python/Radiosity/Radiosity3D.py`, `Radiosity.py` |
| X-ray / scattering | `python/pyScatter/SpacecraftSimulation.cl`, `xray_sim.py` |
| Space combat | `cpp/common/Orbital/spaceCombat.h`, `SpaceWorld.h` |
| Orbital mechanics | `cpp/apps/OrbitalWar/spaceTactics.cpp`, `cpp/common/Orbital/SpaceWorld.h` |
| Trajectory optimization | `python/OrbitalWar/trajectoryOptmization.py` / `.cl` |
| MHD / plasma nozzle | `js/mhd_demo/physics.js`, `doc/python/MHD/inductance_core.py` |
| Web editor | `js/spacecraft_editor/index.html`, `js/main.js`, `js/GUI.js` |
| Codebase navigation | `docs/SpaceCrafting/Codebase_Reference_Map.md` |

---

## 21. Build / Extraction Notes

### 21.1 What is reusable as-is

- `cpp/common/Orbital/SpaceCraft.h` + `SpaceCraftComponents.h` are a self-contained spacecraft component model.
- `cpp/common/geometry/MeshBuilder2.h` is a general-purpose dynamic mesh builder (also used by LandCraft/Blood of Civilization via `Mesh::Builder2`).
- `cpp/common/dynamics/TrussDynamics_d.h/.cpp` is a full CPU truss/soft-body FEM solver.
- `python/pyTruss/` is a standalone GPU+CPU truss solver suite with comprehensive solvers.
- `python/Radiosity/` and `python/pyScatter/` are standalone thermal/X-ray simulation pipelines.

### 21.2 Coupling to remove / refactor for a standalone repo

- Vector math: `Vec3.h`, `Mat3.h`, `quaternion.h`, `fastmath.h` must be extracted or replaced.
- SDL2/OpenGL: `AppSDL2OGL`, `Draw3D` in `cpp/common_SDL/` must be decoupled for the editor.
- Lua: `LuaHelpers.h` is required by `EditSpaceCraft.h`.
- OpenCL host: `python/pyTruss` uses a custom `OpenCLBase` (likely in `python/utils` or similar).
- The C++ `SpaceCraft2Mesh2.h` duplicates `SpaceCraft2Mesh_blocks.h`; unifying requires explicit review.

### 21.3 Suggested module split

```
SpaceCrafting/
├── core/                 # Vec*, fastmath, math utils
├── geometry/             # geom3D.h, MeshBuilder2.h
├── spacecraft/           # SpaceCraft.h, SpaceCraftComponents.h, EditSpaceCraft.h
├── mesh/                 # SpaceCraft2Mesh*.h, SpaceCraftFromOBJ.h
├── dynamics/             # Truss.h, TrussDynamics_*, SoftBody.h, KinematicSolver.h
├── collision/            # Broad-phase, narrow-phase, damage
├── radiosity/            # Radiosity.h, TriangleRayTracer.h
├── scattering/           # RayScatter.h, Scatterer.h (unfinished), X-ray attenuation
├── combat/               # spaceCombat.h, SpaceWorld.h
├── nuclear/              # fissionPulse.h, neutronTrace.h, sphericalShockWaves.h
├── propulsion/           # Burn1D solvers, PulseEngine, MHD nozzle, tethers (future)
├── mhd/                  # MHD docs, js/mhd_demo, doc/python/MHD, elmag.h
├── orbital/              # SpaceBodies.h, SpaceWorld.h, splines, trajectory opt
├── sensors/              # Diffraction optics, telescopes, detection (NEW — greenfield)
├── optics/               # Wave optics, phased arrays, numerical aperture (NEW — greenfield)
├── editor/               # SpaceCraftEditor*.cpp, SpaceCraftDraw.h, SpaceCraftGUI.h
├── web/                  # js/spacecraft_editor/
├── python/               # pyTruss/, pyScatter/, Radiosity/, OrbitalWar/
└── docs/                 # docs/SpaceCrafting + docs/SpaceTactics + docs/TrussGeneration + docs/BiotSavart
```

### 21.4 Rust Crate Structure (Target Architecture)

The long-term goal is to port all functionality to Rust as headless library crates. Each crate exposes a pure Rust API with no GUI/SDL dependency:

```
spacecrafting/
├── core/           # Vec3, Mat3, quaternion, fastmath, constants
├── geometry/       # MeshBuilder, geom3D, raytrace, SDF
├── spacecraft/     # Component model, Lua/script construction (ECS-based)
├── mesh/           # SpaceCraft2Mesh, OBJ import, blocks
├── dynamics/       # Truss, TrussDynamics, SoftBody, projective dynamics
├── collision/      # Broad-phase, narrow-phase, damage
├── radiosity/      # Radiosity, TriangleRayTracer, thermal
├── scattering/     # X-ray, neutron, Monte Carlo radiation transport
├── combat/         # Weapons, shields, damage, projectiles
├── nuclear/        # Fission, neutron transport, shock waves
├── propulsion/     # Nuclear pulse, fusion, MHD nozzle, tethers
├── mhd/            # Biot-Savart, plasma nozzle, flux conservation
├── orbital/        # OrbitalElements, N-body, splines, trajectory opt
├── sensors/        # Diffraction optics, telescopes, detection (NEW)
├── optics/         # Wave optics, phased arrays, numerical aperture (NEW)
├── editor/         # CAD GUI, gizmo, picking (separate from solver crates)
├── web/            # JS/WASM editor
└── gpu/            # OpenCL kernels (truss, radiosity, scattering, trajectory)
```

### 21.5 Headless Solver API Design

Each Rust crate should be callable as a **headless library** — no GUI, no SDL, no OpenGL. The API pattern:

```rust
// Example: truss dynamics crate
pub struct TrussSystem { /* ... */ }
impl TrussSystem {
    pub fn from_mesh(mesh: &Mesh) -> Self { /* ... */ }
    pub fn step(&mut self, dt: f64) { /* ... */ }
    pub fn positions(&self) -> &[Vec3] { /* ... */ }
    pub fn set_external_force(&mut self, idx: usize, force: Vec3) { /* ... */ }
    pub fn break_bond(&mut self, idx: usize) { /* ... */ }
}
```

This enables: CLI tools, scripting, automated testing, integration with any frontend (web, native GUI, headless server).

### 21.6 ECS Conversion Plan

The current `SpaceCraft` class (typed vectors: `vector<Node*>`, `vector<Girder*>`, etc.) should be converted to ECS:

1. **Entity IDs** replace typed pointers — `Entity(u64)` is a pure ID
2. **Component storages** — separate `Storage<Position>`, `Storage<Material>`, `Storage<Connection>`, `Storage<Health>`
3. **Systems as query processors** — `MeshingSystem`, `DynamicsSystem`, `RenderingSystem`, `CombatSystem`, `ThermalSystem` each query entities with matching component sets
4. **Hierarchical LODs** — parent-child entity relationships for sub-assemblies (ship → module → component → truss element)
5. **Build order** — replaced by dependency-aware system ordering (topological sort of systems)

This enables data-oriented design, cache-friendly iteration, and clean separation of concerns.

---

## 22. Notable Absences & TODOs

### Existing TODOs (from `doc/ToDos/SpacecraftSimulator.todo.md`)

- **Bond breaking**: `TrussDynamics_d.cpp` stores `maxStrain` per bond but does not break bonds when exceeded.
- **Projectile-vs-truss hit detection**: No code computes probability of a projectile hitting specific truss edges.
- **Self-collision of broken fragments**: `Buckets` exists but is not used for self-collision of disconnected truss fragments.
- **Edge-edge / point-face collision**: Not implemented in any language.
- **Pipes not fully integrated**: `Pipe` class exists in `SpaceCraftComponents.h` but has no mesh generation or simulation.
- **MHD not integrated**: MHD plasma nozzle is a standalone demo (`js/mhd_demo/`) and Python core; not connected to `SpaceCraft` thruster model.
- **GPU radiosity not integrated with C++ editor**: C++ `Radiosity` class is included in `EditSpaceCraft.h` but not wired into the simulation loop.
- **Shields/radiators/thrusters/tanks not fully meshed** in C++ blocks LOD.
- **No A* in space** — pathfinding is trajectory optimization / RKF45, not grid A*.

### Missing Systems & Greenfield Areas

- **Lambert solver** — Not implemented. Needed for orbital transfer between two position vectors in a specified time. Essential for mission planning.
- **Higher-order symplectic integrators** — Only LeapFrog (2nd order) exists. Higher-order (4th, 6th) symplectic integrators needed for long-term orbital stability.
- **Sensor / detector system** — No telescope, detection range, SNR model, or imaging pipeline. Entirely greenfield. See §16.
- **Wave optics / numerical aperture** — No interference simulation for sensor arrays. Entirely greenfield. See §16.
- **Particle beam accelerator** — Only encyclopedia text (`encyclopedia/space_warfare/02_Weapons.md`). No physical simulation of beam spreading, neutralization, stopping power.
- **Railgun / gauss gun physical simulation** — Only abstract `SpaceGunType` with `getMuzzleVelocity()`. No detailed magnetic field, current, rail erosion, heat dissipation model.
- **Ablation cannon** — No model. Mentioned in encyclopedia only.
- **Tether simulation** — Electrodynamic tethers in encyclopedia only (`04_Propulsion.md`). No physical simulation of tether-magnetosphere interaction.
- **Minimagnetosphere rocket** — Encyclopedia only. No simulation of large current loop / solar wind interaction.
- **MHD ↔ truss coupling** — MHD is standalone demo. No coupling of magnetic forces to `TrussDynamics` as external forces on spacecraft structure.
- **Voltage induction on conductors** — Mentioned in `doc/OrbitalWar_wiki.md`. No code for voltage induced on metallic spacecraft components by movement in magnetic fields.
- **ECS conversion** — Current typed-vector system (`SpaceCraft` with `vector<Node*>`, etc.) needs conversion to Entity-Component-System. See §1.3, §21.6.
- **Rust port** — No Rust code exists in the repository. All functionality to be ported as headless library crates. See §1.2, §21.4.
- **Headless solver API** — Solvers are currently embedded in applications (SDL/OpenGL). Need extraction as callable libraries. See §21.5.
- **KosmoSuite not integrated** — Nuclear physics library (`fissionPulse.h`, `neutronTrace.h`, etc.) is standalone. Not connected to spacecraft damage or propulsion models.
- **Encyclopedia not cross-referenced** — 7 chapters of weapon/propulsion/defense physics exist but are not linked from algorithm analysis sections (now partially addressed in §13, §15, §17).
- **Multi-body trajectory optimization** — Only single spacecraft trajectory optimization. No optimization of fleet maneuvers or multi-spacecraft coordination.
- **`SplineManager.insertPoint()`** — Placeholder function (`return -1`). Not implemented.
- **Burn1D solvers not integrated** — Nuclear propulsion 1D solvers (`implosion_solver.py`, `neutron_diffusion_solver.py`, etc.) are standalone Python scripts. P2 TODO to integrate with spacecraft simulator.
- **JS editor → C++ port** — Many JS editor features (mesh generators, construction blocks, slider paths) need porting to C++ for the native editor.
- **Python OpenCL truss solvers → C++** — `pyTruss/truss.cl` GPU solvers need porting to C++ for direct integration with `TrussDynamics_d`.
