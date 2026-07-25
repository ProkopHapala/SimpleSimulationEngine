# Export Map — SpaceCrafting / OrbitalWar (a.k.a. Space_rocks)

**Repository:** `SimpleSimulationEngine`  
**Scope:** All sources, algorithms, physical/mathematical structures, and design documents for the *SpaceCrafting* / *OrbitalWar* game concept (spaceship editor, construction, physics simulation, and space combat).  
**Purpose:** Serve as a roadmap — if an LLM searches for a solution to a certain problem or implementation algorithm, it should find where to look.

This document has two complementary parts:
- **Part I — File Inventory**: What files exist, what classes/functions they define, how they're organized.
- **Part II — Algorithm & Physics Analysis**: What algorithms and mathematical structures each file implements, with literature references.

---

## Table of Contents

**Part I — File Inventory**
1. [Concept / Game Definition](#1-concept--game-definition)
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
13. [Space Combat & Orbital Mechanics](#13-space-combat--orbital-mechanics)
14. [Trajectory Optimization](#14-trajectory-optimization)

**Part III — Cross-Reference**
15. [Cross-Language Algorithm Map](#15-cross-language-algorithm-map)
16. [Algorithm & Physics Reference — What Is Where](#16-algorithm--physics-reference--what-is-where)
17. [Quick Reference — Most Important Files](#17-quick-reference--most-important-files)
18. [Build / Extraction Notes](#18-build--extraction-notes)
19. [Notable Absences & TODOs](#19-notable-absences--todos)

---

# Part I — File Inventory

## 1. Concept / Game Definition

*SpaceCrafting* (also referred to as *Space_rocks* / *OrbitalWar*) is a spacecraft design, construction, and combat simulator. The editor is **integral** to the game: players/engineers design ships from structural components (girders, plates, rings, thrusters, tanks, guns) in a CAD-like environment, then simulate them as elastic truss structures under orbital mechanics and combat.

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
| X-ray attenuation | `python/pyScatter/SpacecraftSimulation.cl` |
| MHD / electromagnetic coils | `js/mhd_demo/`, `doc/python/MHD/` |
| Space combat / orbital mechanics | `spaceCombat.h`, `SpaceWorld.h`, `spaceTactics.cpp` |
| Trajectory optimization | `TrajectoryVariation.h`, `python/OrbitalWar/` |
| Nuclear propulsion 1D solvers | `doc/python/Burn1D/` |

---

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
| `SpaceBodies.h` | Celestial body definitions | — |
| `Asteroid.h` | Asteroid / rubble-pile bodies | — |
| `RublePile.h` | Fragmented asteroid dynamics | — |
| `TrajectoryVariation.h` | Trajectory optimization variations | — |
| `asteroidEngineering.h` | Asteroid mining / construction concepts | — |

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

### 2.5 OpenCL shared kernels (`cpp/common_resources/cl/`)

| File | Kernels | Purpose |
|---|---|---|
| `spacecraft.cl` | `test_enque`, `coupling_matrix` | Truss simulation helpers; radiosity coupling matrix |
| `radiosity.cl` | `occlusion_matrix`, `coupling_matrix` | Brute-force ray-triangle occlusion and view-factor coupling |

### 2.6 Combat models (`cpp/common/CombatModels/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `SpaceCombatLib.cpp` | Space combat shared library | (paired with `spaceCombat.h`) |

### 2.7 Base math / engine dependencies

- `cpp/common/math/fastmath.h`, `Vec3.h`, `Mat3.h`, `quaternion.h` — vector math
- `cpp/common/geometry/geom3D.h` — `Box`, `Sphere3d`, `Ray`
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

### 4.4 Other parallel / physics Python testbeds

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

### 4.5 Nuclear propulsion 1D solvers (`doc/python/Burn1D/`)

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
| `MHD_Plasma_Nozzle_webgl.md` | WebGL MHD plasma nozzle |
| `PotentialFlow.md` | Potential flow theory |
| `AeroPotentialFlow_simulation_javascript.md` | Vortex-lattice potential flow |

### 6.5 Python pyTruss docs (`python/pyTruss/`)

| Document | Contents |
|---|---|
| `ARCHITECTURE.md` | Old vs new solver architecture |
| `IMPLEMENTATION_SUMMARY.md` | Design summary of new solver |
| `README_new_solver.md` | Usage guide |
| `Vivace_graphColoring_GaussSeidel.md` | Graph coloring for parallel GS |

### 6.6 Python pyScatter docs (`python/pyScatter/`)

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

### `cpp/common/geometry/MeshBuilder2.h` — Dynamic Mesh Builder

**Algorithms:**
- **Flat array storage** — `verts[]`, `edges[]`, `tris[]`, `chunks[]`, `strips[]`, `blocks[]`; index-based, cache-friendly, serializable.
- **Dual-mode vertex** — `VertT` union: static/render mode (`pos`/`nor`/`uv`) vs dynamic/edit mode (`pos`/`flags`/`uid`/`chunk`/`ng` indices) in the same 64 bytes.
- **Chunk-based polygons** — `chunks[]` + `strips[]` represent variable-length polygons without per-polygon heap allocation; `polygonToTris()` fan-triangulates faces.
- **Topology editing** — `bevel_vert`, `bevel`, `extrudeVertLoop`, `extrudeFace`, `bridge_quads`, `bridgeFacingPolygons`, `plateBetweenEdges`, `vert_weld`, `vert_collapse`, SDF selection.
- **Primitive builders** — `addCube`, `girder1`, `wheel`, `rope`, `ParametricQuadPatch`.

### `cpp/common/Orbital/SpaceCraft2Mesh2.h` — Full Editor/Dynamics Build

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

### `doc/python/MHD/doc/MHD_Plasma_Nozzle_Simulation.md` — MHD Design Document

**Physics:** Cylindrical MHD, flux conservation vs control-point method, Biot-Savart with elliptic integrals, plasma dynamics, cage resistance, stability (Rayleigh-Taylor, kink modes), implementation roadmap.

---

## 13. Space Combat & Orbital Mechanics

### `cpp/common/Orbital/spaceCombat.h` — Weapon & Damage Physics

**Algorithms:**
- **Laser diffraction** — `difractionLimit_spot(λ, D, L) = L·λ/D` gives spot radius; `difractionLimit_intensity()` = `(D/(L·λ))²` gives intensity.
- **Kinetic impact dispersion** — `kineticDispersion()` computes velocity spread after inelastic projectile-shield collision: `dv = sqrt((v0 - v1)·v1)` where `v1 = v0·m0/(m0+m_shield)`.
- **Whipple shield** — Layered armor impact model; `whippleShieldType`.
- **Weapon types** — Mass drivers (magnetic/ablation/electrospray), plasma, neutralized ion beams, nuclear missiles.

**Math:** Laser spot: diffraction-limited angular resolution `θ = 1.22·λ/D`, spot radius `r = θ·L`. Kinetic energy `E = ½mv²`; momentum conservation in inelastic collision.

### `cpp/common/Orbital/SpaceWorld.h` — Orbital Mechanics

**Algorithms:**
- **N-body gravity** — Planets, moons, ships integrated with ODE solver.
- **Trajectory prediction** — `SpaceWorld` predicts future trajectories for combat planning.
- **RKF45 integration** — Runge-Kutta-Fehlberg adaptive ODE integration for orbital mechanics.

**Math:** Newton's law of gravitation: `F = G·m1·m2/r²`; n-body acceleration `a_i = Σ_j G·m_j·(r_j - r_i)/|r_j - r_i|³`. RKF45 is a 4th/5th-order Runge-Kutta with adaptive step size.

**Literature:** Hairer et al. (1993) — Solving ODE I; for RKF45 see Fehlberg (1970).

### `cpp/apps/OrbitalWar/spaceTactics.cpp` — Combat Game

**Algorithms:**
- **Real-time space combat** — Combines `SpaceWorld` N-body physics with `spaceCombat` weapons and `TrussDynamics` ship damage.
- **Trajectory splines** — `SplineManager` for planned maneuvers.
- **Time scrubbing** — Replay simulation forward/backward.

---

## 14. Trajectory Optimization

### `python/OrbitalWar/trajectoryOptmization.py` & `.cl`

**Algorithms:**
- **OpenCL trajectory solver** — `TrajectorySolver` packs ephemeris knots for multiple celestial bodies, control points for the spacecraft, and evaluates cost / gradient on GPU.
- **Multiple-body patched trajectory** — Each body has its own `t0`, `dt`, and knot array; kernels interpolate positions at sample times.
- **Gradient-free / gradient-based optimization** — Search over thrust direction/time to minimize fuel or maximize final mass.

**Math:** Body position interpolation from knots (likely cubic Hermite or Lagrange). Rocket equation: `Δv = I_sp·g0·ln(m0/mf)`. Continuous thrust: integrate `a = T/m` with mass depletion `dm/dt = -T/(I_sp·g0)`.

**Literature:** Betts (2010) — "Practical Methods for Optimal Control and Estimation"; for patched conic see Bate et al. — Fundamentals of Astrodynamics.

---

# Part III — Cross-Reference

## 15. Cross-Language Algorithm Map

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

---

## 16. Algorithm & Physics Reference — What Is Where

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

## 17. Quick Reference — Most Important Files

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

## 18. Build / Extraction Notes

### 18.1 What is reusable as-is

- `cpp/common/Orbital/SpaceCraft.h` + `SpaceCraftComponents.h` are a self-contained spacecraft component model.
- `cpp/common/geometry/MeshBuilder2.h` is a general-purpose dynamic mesh builder (also used by LandCraft/Blood of Civilization via `Mesh::Builder2`).
- `cpp/common/dynamics/TrussDynamics_d.h/.cpp` is a full CPU truss/soft-body FEM solver.
- `python/pyTruss/` is a standalone GPU+CPU truss solver suite with comprehensive solvers.
- `python/Radiosity/` and `python/pyScatter/` are standalone thermal/X-ray simulation pipelines.

### 18.2 Coupling to remove / refactor for a standalone repo

- Vector math: `Vec3.h`, `Mat3.h`, `quaternion.h`, `fastmath.h` must be extracted or replaced.
- SDL2/OpenGL: `AppSDL2OGL`, `Draw3D` in `cpp/common_SDL/` must be decoupled for the editor.
- Lua: `LuaHelpers.h` is required by `EditSpaceCraft.h`.
- OpenCL host: `python/pyTruss` uses a custom `OpenCLBase` (likely in `python/utils` or similar).
- The C++ `SpaceCraft2Mesh2.h` duplicates `SpaceCraft2Mesh_blocks.h`; unifying requires explicit review.

### 18.3 Suggested module split

```
SpaceCrafting/
├── core/                 # Vec*, fastmath, math utils
├── geometry/             # geom3D.h, MeshBuilder2.h
├── spacecraft/           # SpaceCraft.h, SpaceCraftComponents.h, EditSpaceCraft.h
├── mesh/                 # SpaceCraft2Mesh*.h, SpaceCraftFromOBJ.h
├── dynamics/             # Truss.h, TrussDynamics_*, SoftBody.h
├── radiosity/            # Radiosity.h, TriangleRayTracer.h
├── combat/               # spaceCombat.h, SpaceWorld.h
├── mhd/                  # MHD docs, js/mhd_demo, doc/python/MHD
├── editor/               # SpaceCraftEditor*.cpp, SpaceCraftDraw.h, SpaceCraftGUI.h
├── web/                  # js/spacecraft_editor/
├── python/               # pyTruss/, pyScatter/, Radiosity/, OrbitalWar/
└── docs/                 # docs/SpaceCrafting + docs/SpaceTactics + docs/TrussGeneration + docs/BiotSavart
```

---

## 19. Notable Absences & TODOs

- **Bond breaking**: `TrussDynamics_d.cpp` stores `maxStrain` per bond but does not break bonds when exceeded.
- **Projectile-vs-truss hit detection**: No code computes probability of a projectile hitting specific truss edges.
- **Self-collision of broken fragments**: `Buckets` exists but is not used for self-collision of disconnected truss fragments.
- **Edge-edge / point-face collision**: Not implemented in any language.
- **Pipes not fully integrated**: `Pipe` class exists in `SpaceCraftComponents.h` but has no mesh generation or simulation.
- **MHD not integrated**: MHD plasma nozzle is a standalone demo (`js/mhd_demo/`) and Python core; not connected to `SpaceCraft` thruster model.
- **GPU radiosity not integrated with C++ editor**: C++ `Radiosity` class is included in `EditSpaceCraft.h` but not wired into the simulation loop.
- **Shields/radiators/thrusters/tanks not fully meshed** in C++ blocks LOD.
- **No A* in space** — pathfinding is trajectory optimization / RKF45, not grid A*.
