# SimpleSimulationEngine — CODEMAP

A technical navigation guide for the repository. This document extends `README.md` with a per-subsystem map of the most important folders and key files, aimed at agents and developers who need to locate functionality quickly.

## How to use this map

- **Start with the README**: `README.md` describes the project's philosophy, build basics, and high-level content.
- **Read the AGENTS contract first**: `AGENTS.md` / `DOX_AGENTS.md` define binding work rules, the DOX documentation hierarchy, and where to place new code.
- **Use the topical audits for cross-language navigation**: `doc/TopicalAudit/*.md` maps individual scientific topics across C++, Python, OpenCL, JavaScript, and Julia implementations. They are the fastest way to find every implementation of a given algorithm.
- **This CODEMAP is an index, not the code**. Verify paths against the actual tree before relying on them.

## Repository structure at a glance

```
SimpleSimulationEngine/
├── AGENTS.md, DOX_AGENTS.md, OKF_SPEC.md   # Agent contracts and doc format specs
├── README.md                                # Human-readable overview
├── CODEMAP.md                               # This file
├── cpp/                                     # C/C++ core, apps, sketches, libs
├── python/                                  # Python wrappers, GPU solvers, science tools
├── js/                                      # WebGL/WebGPU demos, GLSL shader toys, web editors
├── C/                                       # Legacy C experiments and small scripts
├── Dlang/, Julia/                           # Minor language ports/experiments
├── projects/                                # Jupyter notebooks and design documents
├── doc/                                     # Agent docs, topical audits, auto-generated API docs
├── docs/                                    # Human design docs per subsystem
├── encyclopedia/                            # Reference notes (e.g. space warfare)
├── data/                                    # Runtime data and sample inputs
├── tests_bash/                              # Bash regression/comparison scripts
├── blender/, java/                          # Small satellite assets
```

IDE configuration folders (`.claude/`, `.codex/`, `.cursor/`, `.devin/`, `.windsurf/`) and `.git/` are not part of the source tree.

## C/C++ (`cpp/`) — the computational core

`cpp/` is the largest part of the project. It is organized as:

| Folder | Purpose |
|--------|---------|
| `cpp/common/` | Header-heavy shared libraries: math, physics, geometry, maps, data structures, molecular, orbital, combat. Built by `cpp/common/CMakeLists.txt`. |
| `cpp/common_SDL/` | SDL2/OpenGL application scaffolding and drawing helpers. |
| `cpp/apps/` | Interactive SDL2/OpenGL applications and games. Each subdir has its own `CMakeLists.txt`. |
| `cpp/sketches_SDL/` | Small demos and unit-like visual tests. |
| `cpp/sketches_OCL/` | OpenCL GPU demos. |
| `cpp/libs/` | Shared libraries (`libFlight`, `Molecular`, `CombatModels`, `KosmoSuite`, `OrbitalWar`, `Shock`, `libSail`). |
| `cpp/Build*` | Build output. `cpp/Build` is a symlink to `cpp/Build-opt/` or `cpp/Build-asan/`. |
| `cpp/CMakeLists.txt` | Root C++ build file. |

### `cpp/common/` — shared engine modules

New reusable code should be placed here. App-specific code belongs in `cpp/apps/<App>/`.

#### `cpp/common/math/` — vectors, matrices, splines, FFT, fast approximations

Key files:

- `Vec2.h`, `Vec3.h`, `VecN.h`, `VecNm.h` — 2D/3D/N-dimensional vectors.
- `Mat3.h`, `Mat4.h`, `quaternion.h` — 3×3/4×4 matrices and quaternion rotations.
- `Lingebra.h/.cpp`, `SparseMatrix.h`, `CG.h`, `CGNE.h` — linear algebra, sparse matrices, conjugate-gradient solvers.
- `fastmath.h`, `gonioApprox.h`, `functions.h` — approximate math and analytic functions with derivatives.
- `Noise.h`, `Noise.cpp` — simplex/perlin-style noise.
- `Fourier.h` — minimal FFT.
- `CubicBSpline.h`, `spline_hermite.h`, `SplineManager.h` — splines and interpolation.
- `integration.h`, `lineSearch.h`, `optimizer_random.h` — numerical integration, 1D line search, stochastic optimization.
- `NumT.h`, `approximation.h`, `physics_constants.h` — numeric types, fitting/approximation, constants.

#### `cpp/common/dynamics/` — physics and time integration

Key files:

- `Body.h/.cpp`, `Body2D.h/.cpp` — rigid-body dynamics in 3D and 2D.
- `SoftBody.h/.cpp` — soft-body / mass-spring dynamics base.
- `TrussDynamics_d.h/.cpp`, `TrussDynamics_f.h/.cpp` — projective-dynamics truss solvers (double and float variants).
- `Forces.h` — pairwise force kernels (LJ, Morse, Coulomb, springs, etc.).
- `MMFF.h` — molecular mechanics forcefield (shared with `cpp/common/molecular/MMFF.h`).
- `MolecularWorld.h/.cpp` — rigid-body molecular dynamics (coarse-grained).
- `DynamicOpt.h/.cpp` — FIRE optimizer and other gradient-based relaxers.
- `ODEintegrator.h` — ODE integrators including RKF45.
- `AeroSurf.h/.cpp`, `AeroCraft.h/.cpp`, `AeroSurf2D.h/.cpp` — aerodynamic surfaces and flight dynamics.
- `SoftPolyLine2D.h`, `SoftPolyLine3D.h`, `Chain2D.h` — deformable polylines and chains.
- `LinearElasticity.h` — 3D global stiffness assembly.
- `TriangleRayTracer.h`, `Radiosity.h`, `Scatterer.h`, `Scatterer2.h` — ray tracing and radiosity/scattering tools.
- `Shock1D.h/.cpp` — 1D shock physics.
- `appliedPhysics.h` — orbital/planetary gravity helpers and constants.

#### `cpp/common/geometry/` — meshes, solids, 2D/3D geometry

Key files:

- `Mesh.h` — polygon mesh data structure and operators.
- `MeshBuilder2.h/.cpp` — mesh and truss builder (used by BlockHouseTactics, OrbitalWar).
- `MeshFileFormats.h` — loaders/exporters (OBJ, SVG, etc.).
- `Zome.h` — ZomeTool-style construction geometry.
- `geom2D.h`, `geom3D.h` — 2D/3D shape and intersection routines.
- `raytrace.h` — ray-triangle and analytic ray tracing.
- `Solids.h` — regular polyhedra and primitives.
- `Voronoi.h/.cpp`, `voronoi.h/.cpp` — Voronoi diagram builders.
- `UVfuncs.h`, `SDfuncs.h` — UV mapping and signed-distance helpers.

#### `cpp/common/maps/` — grids, terrain, spatial data structures

Key files:

- `TerrainHydraulics.h/.cpp` — hydraulic erosion for terrain generation.
- `TerrainSimplex.h/.cpp` — simplex-based terrain.
- `CubicRuler.h` — cubic grid with raymarching/rasterization.
- `SimplexGrid.h/.cpp`, `SimplexRuler.h` — triangular/simplex grids.
- `Grid.h`, `Grid2DAlgs.h/.cpp`, `Grid3D.h`, `Ruler2DFast.h` — generic rectilinear grids and rulers.
- `HashMap2D.h`, `HashMap3D.h`, `Buckets3D.h` — spatial hashing and bucket structures.
- `AABBTree3D.h`, `SphereTreeND.h`, `SphereTreeND_2.h` — bounding-volume hierarchies.
- `NBodyWorld2D.h/.cpp` — 2D N-body sandbox.
- `PathFinder.h` — pathfinding on maps.
- `PointCloudComparator.h`, `CityGeneration.h/.cpp` — point-cloud and city-generation utilities.
- `Fluid2D.h/.cpp` — 2D fluid simulation on grids.

#### `cpp/common/dataStructures/` — containers, parsers, command interpreters

Key files:

- `HashMat.h`, `Buckets.h` — hash-grid / bucket structures for nearest-neighbor search.
- `BatchBuff.h`, `ListKeeper.h`, `Slots.h` — low-level array/container helpers.
- `Tree.h`, `TreeParser.h`, `AST.h`, `AST2Lang.h` — tree and AST data structures.
- `CommandParser.h`, `CommandParser2.h`, `StructParser.h`, `parsing.h` — command and struct parsers.
- `ProgramGraph.h` — program/data-flow graph.

#### `cpp/common/molecular/` — forcefields, molecules, QM/eFF helpers

Key files:

- `MMFF.h`, `MMFFBuilder.h`, `MMFFparams.h`, `MMFFmini.h` — molecular mechanics forcefield and builders.
- `MolecularWorld.h/.cpp` — rigid-body MD engine.
- `Molecule.h`, `MoleculeType.h/.cpp`, `AtomTypes.h/.cpp` — molecular data and atom types.
- `eFF.h`, `eFF_old*.h`, `CLCFGO.h`, `CLCFGO_Structs.h` — electron force field and Gaussian-orbital frameworks.
- `InteractionsGauss.h`, `NBFF.h`, `NBFF_SR.h` — non-bonded and Gaussian interaction kernels.
- `RARFF*.h`, `FspFF*.h`, `FlexibleAtomReactiveFF*.h` — reactive forcefield variants.
- `GridFF.h`, `QEq.h` — grid-based forcefields and charge equilibration.

#### `cpp/common/Orbital/` — spacecraft and orbital mechanics

Key files:

- `SpaceBodies.h` — `OrbitalElements`, `Orbit`, `SpaceBody`, Keplerian propagation, asteroid loading.
- `SpaceWorld.h` — N-body integration using RKF45.
- `TrajectoryVariation.h` — variational trajectory optimization with B-splines.
- `SpaceCraft.h`, `SpaceCraftComponents.h`, `EditSpaceCraft.h` — spacecraft design/construction.
- `SpaceCraft2Mesh2.h`, `SpaceCraft2Mesh_blocks.h`, `SpaceCraft2Truss.h` — spacecraft mesh/truss conversion.
- `SpaceCraftDraw.h`, `SpaceDraw.h`, `SpaceCraftGUI.h` — rendering and GUI helpers.
- `spaceCombat.h`, `asteroidEngineering.h`, `RublePile.h` — combat and asteroid mechanics.

#### `cpp/common/CombatModels/` — shared combat math

Key files:

- `AirCombatModel.h` — air-combat engagement model.
- `MinimalDivisionLevel.h` — land-combat unit/faction simulation.
- `SimpleBattleLine.h`, `NavalCombatModel.h` — naval/battle-line models.
- `CombatModelsCommon.h` — shared definitions.

#### `cpp/common/utils/` and `cpp/common/algorithms/`

Small utility headers: `globals.h` in `cpp/common` is the global configuration / macros file. `cpp/common/utils/` and `cpp/common/algorithms/` contain helper algorithms (sorting, search, generic routines) that are not domain-specific.

### `cpp/common_SDL/` — SDL2/OpenGL application framework

- `SDL2OGL/` — older SDL2/OpenGL 1.x/2.x helpers.
  - `AppSDL2OGL.h`, `AppSDL2OGL_3D.h/.cpp` — app prefabs.
  - `Draw2D.h`, `Draw3D.h` — immediate-mode-style primitive drawing.
  - `GUI.h` — lightweight widgets.
  - `Plot2D.h` — plotting utilities.
- `SDL2OGL3/` — modern (shader-based) OpenGL 3+ helpers.
  - `Draw3D.h/.cpp`, `DrawOGL3.h` — 3D primitives and mesh builders.
  - `GLObject.h/.cpp`, `GLobjects.h`, `GLfunctions.h` — VBO/VAO/texture helpers.
  - `Shader.h/.cpp` — GLSL program compilation.
  - `Camera.h` — camera/projection helpers.
  - `MeshRenderOGL3.h/.cpp` — VAO-based mesh renderer.
  - `TextRendererOGL3.h`, `SDFFont.h` — text/SDF font rendering.
  - `GLInstances.h`, `GLBillboards`, `GLParticles` — instanced and billboard rendering.
  - `SceneOGL3.h`, `ScreenSDL2OGL3.h/.cpp` — scene graph and SDL screen management.
  - `Michal/` — alternative `Draw3D`/`GLMesh` implementation.
- `SDL2/`, `network/`, `Lua/` — SDL2 wrappers, networking, Lua scripting support.

### `cpp/apps/` — interactive applications and games

Build these with `WITH_SDL=ON`. See `cpp/apps/README.md` and the scripts in `tests_bash/apps/`.

| App | Folder | What it does |
|-----|--------|--------------|
| **AeroCombat** | `cpp/apps/AeroCombat/` | Flight simulator with realistic aerodynamics. |
| **SailWar** | `cpp/apps/SailWar/` | Age-of-sail naval combat. |
| **SailWar_Multi** | `cpp/apps/SailWar_Multi/` | Multiplayer SailWar (requires `WITH_NET=ON`). |
| **NavalBattle** | `cpp/apps/NavalBattle/` | Battleship with cannon turrets. |
| **OrbitalWar** | `cpp/apps/OrbitalWar/` | Flagship: spacecraft design, N-body combat, truss dynamics. |
| **MolecularEditor** | `cpp/apps/MolecularEditor/` | Rigid-body molecular editor / MD (Lua scripting). |
| **MolecularEditor2** | `cpp/apps/MolecularEditor2/` | Soft-body molecular mechanics editor (currently commented out of the build). |
| **LandTactics** | `cpp/apps/LandTactics/` | WWII tactical land battle. |
| **FormationTactics** | `cpp/apps/FormationTactics/` | TotalWar-like historical battle simulator. |
| **Tanks** | `cpp/apps/Tanks/` | Tank simulator with armor penetration. |
| **BlockHouseTactics** | `cpp/apps/BlockHouseTactics/` | Tactical blockhouse construction / truss bridge builder. |
| **LandCraft** | `cpp/apps/LandCraft/` | Transport-Tycoon/Factorio style economy/logistics. |
| **CastleBuilder** | `cpp/apps/CastleBuilder/` | Modular castle/building construction. |
| **SwordPlay** | `cpp/apps/SwordPlay/` | Soft-body sword fighting. |
| **MultiFight3D** | `cpp/apps/MultiFight3D/` | 3D melee/projectile combat arena. |
| **NonInertial** | `cpp/apps/NonInertial/` | Liero/Worms-like combat in rotating frame. |
| **CAD** | `cpp/apps/CAD/` | 2D CAD / analytical geometry demo. |
| **ShapePainter** | `cpp/apps/ShapePainter/` | Parametric shape brush drawing. |
| **MusicVizualizer** | `cpp/apps/MusicVizualizer/` | Music visualizer (requires `WITH_MUSIC=ON`). |
| **DemoCrat** | `cpp/apps/DemoCrat/` | Plugin-based demo loader using `dlopen`. |
| **MeshViewer** | `cpp/apps/MeshViewer/` | Mesh viewing utility. |
| **MinimalTactics** | `cpp/apps/MinimalTactics/` | Minimal combat-model test. |
| **StrategicBattleModels** | `cpp/apps/StrategicBattleModels/` | Strategic battle definitions (WIP). |
| **temp** | `cpp/apps/temp/` | Legacy/experimental apps. |

### `cpp/sketches_SDL/` and `cpp/sketches_OCL/`

Small demos and visual unit tests. `cpp/sketches_SDL/` is the main place to find 2D/3D test sketches (e.g. `test_TerrainHydraulics.cpp`, `test_MeshOGL3.cpp`, `test_OrbitalWar.cpp`). `cpp/sketches_OCL/` holds OpenCL compute demos.

### `cpp/libs/` — shared libraries

- `cpp/libs/libFlight/` — flight dynamics library.
- `cpp/libs/Molecular/` — `Molecular`, `RigidMol`, `ReactiveFF`, `eFF_lib` shared libs.
- `cpp/libs/CombatModels/` — `CombatModels`, `SpaceCombatLib`, `LandCombatLib`, `LandCraftLib`.
- `cpp/libs/KosmoSuite/` — aerospace/spaceflight utilities.
- `cpp/libs/OrbitalWar/` — orbital combat shared code.
- `cpp/libs/Shock/` — shock physics.
- `cpp/libs/libSail/` — sailing dynamics.

### `cpp/apps_OCL/` and `cpp/libs_OCL/`

GPU-accelerated app variants, e.g. `cpp/apps_OCL/MolecularEditorOCL/`. Build with `WITH_OPENCL=ON`.

## Python (`python/`) — wrappers, GPU solvers, and scientific tools

See `python/README.md` for a fuller index.

| Subfolder | Purpose |
|-----------|---------|
| `python/pySimE/` | Physics/chemistry/aerospace simulation suite (largest module; 100+ files). |
| `python/pyMolecular/` | Molecular simulation toolkit (ctypes wrappers, Gaussian orbitals, eFF, MMFF). |
| `python/pyTruss/` | Truss/cloth projective-dynamics solver (CPU + OpenCL). |
| `python/pyRay/` | SDF ray tracer with OpenCL acceleration. |
| `python/pyScatter/` | X-ray/neutron scattering simulation. |
| `python/Radiosity/` | 2D/3D radiative heat transfer. |
| `python/GLCL/` | Legacy PyQt5+OpenGL+OpenCL N-body demo. |
| `python/GLCL2/` | Modular OpenGL/OpenCL framework (`OGLsystem.py`, `OCLsystem.py`, `GLCLGUI.py`). |
| `python/pySymGLSL/` | Symbolic GLSL pipeline. |
| `python/pyShaderToy/` | ShaderToy-like GLSL explorer. |
| `python/terrain_ocl/`, `python/terrain_ocl_2/` | Hydraulic terrain erosion on GPU. |
| `python/EulerianImpacFluid/` | 2D Eulerian multi-material compressible flow (PyOpenCL). |
| `python/particleCollisions2D/` | 2D particle system with Morse/Coulomb forces. |
| `python/pyCombatModels/`, `python/pyFlight/` | Python combat and flight model wrappers. |
| `python/pyMeta/`, `python/pyMetaC/` | Python/C metaprogramming and runtime compilation helpers. |
| `python/BaseGUI.py`, `python/GUI/` | PyQt5 GUI templates. |
| `python/PGS.py`, `python/constrain_solver.py` | Constraint solvers. |
| `python/test_*.py` | Root-level test/demo scripts for pySimE, pyMolecular, pyFlight, chemistry, etc. |

## JavaScript/Web (`js/`)

WebGL/WebGPU demos and shader toys. Key subfolders:

- `js/spacecraft_editor/` — web spacecraft construction editor.
- `js/PlanetDesigner/` — procedural planet shader builder.
- `js/GLSL_solid_modeling/` — analytical primitive / CSG ray tracing in GLSL.
- `js/LandCraft_web/` — WebGPU/WGSL terrain rendering and LandCraft web port.
- `js/NBody2D_WebGPU/` — 2D N-body on WebGPU.
- `js/mhd_demo/` — MHD plasma visualization (Three.js + GLSL).
- `js/RigidBodyAero/` — rigid-body aero web demo.
- `js/common_js/`, `js/FlowField/`, `js/ShaderDebug/` — shared JS utilities, flow-field demo, shader debugging.
- `js/molgui_web/`, `js/ppstm_web/` — molecular GUI and other web tools.

## Other language folders

- `C/` — small C experiments and `C/build.sh`.
- `Dlang/` — D language experiments.
- `Julia/` — Julia experiments (quadratures, projective dynamics).
- `java/` — small Java utilities (e.g. `CellSort.java` for collision detection).
- `blender/` — Blender-related assets.

## Documentation tree (`doc/` and `docs/`)

### `doc/TopicalAudit/` — cross-language algorithm maps

These are the best entry points when you need to find all implementations of a topic:

- Numerical math: `linear-algebra-solvers.md`, `optimization.md`, `ode-integration.md`, `fast-math.md`, `fourier-transform.md`, `numerical-stability.md`.
- Spatial data: `grids-rulers.md`, `spatial-hashing.md`.
- Physics: `rigid-body-dynamics.md`, `soft-body-truss-dynamics.md`, `molecular-mechanics.md`, `collision-detection.md`, `aerodynamics-hydrodynamics.md`, `continuum-mechanics-impact.md`, `mhd-plasma.md`, `fluid-dynamics.md`, `projective-dynamics.md`, `orbital-mechanics-trajectory.md`.
- GPU / parallel: `opencl-gpu-computing.md`, `parallel-particle-cell.md`, `pyopencl-workflows.md`.
- Graphics: `opengl-rendering.md`, `radiosity-raytracing-scattering.md`, `solid-modeling-csg.md`, `noise-procedural.md`, `webgl-webgpu.md`.
- Terrain/world: `terrain-hydraulics.md`, `landcraft.md`.
- Apps: `spacecraft-design-combat.md`, `zome-construction-set.md`, `combat-models.md`, `land-tactics.md`, `formation-tactics.md`, `tanks.md`, `molecular-editor.md`.
- Infrastructure: `gui.md`, `python-cpp-bindings.md`, `pysymglsl.md`, `build-system.md`.

### `doc/AGENTs/`

- `doc/AGENTs/skills/` — authoritative skill definitions for builds, bindings, testing, GPU work, etc.
- `doc/AGENTs/protocols/domain/` — authoritative domain protocols (forcefields, QM, topology, noncovalent interactions).
- `doc/AGENTs/agentic_debugging_principles.md` — debugging principles.

### `docs/`

Human-readable design documents per subsystem:

- `docs/AeroCombat/`, `docs/LandTactics/`, `docs/FormationTactics/` — combat design.
- `docs/SpaceTactics/`, `docs/SpaceCrafting/` — orbital and spacecraft design.
- `docs/LandCraft/` — world/economy/terrain/hydraulics.
- `docs/TrussGeneration/` — truss mesh building.
- `docs/RigidBodyDynamics/`, `docs/RadiosityRaytracing/`, `docs/BiotSavart/`, `docs/SolidModeling/`, `docs/OpenGL_Rendering/` — physics and graphics theory.
- `docs/MolGUI_web.md`, `docs/Buckets.md`, `docs/OpenCLBase.md` — focused notes.

### `doc/Markdown/cpp/`

Auto-generated API docs from C++ headers. Useful for navigation but not authoritative; verify against the source.

## Projects / Jupyter (`projects/`)

- `projects/SpaceCombat/` — space combat calculations in Jupyter notebooks (orbital mechanics, weapons, industry).
- `projects/FutureComputingAndPrograming/`, `projects/MilitaryModeling/`, `projects/NumericsNotes/` — design notes and experiments.

## Topical / problem-oriented index

This section flips the perspective from "where does the code live?" to "what scientific or gameplay problem does it solve?". Use it when you need to find all implementations of a given domain (C++, Python, OpenCL, JS) or identify which app uses which physics.

The authoritative cross-language maps for each topic are in `doc/TopicalAudit/`. This index is the first-pass guide.

### 1. Mathematical and numerical methods

Generic math that is reused by many domains.

- **Linear algebra & solvers**
  - C++: `cpp/common/math/Lingebra.h/.cpp`, `cpp/common/math/SparseMatrix.h`, `cpp/common/math/CG.h`, `cpp/common/math/CGNE.h`, `cpp/common/math/Cholesky.h`
  - Python: `python/constrain_solver.py`, `python/PGS.py`, `python/try_CG.py`
  - Audit: `doc/TopicalAudit/linear-algebra-solvers.md`

- **Optimization**
  - C++: `cpp/common/dynamics/DynamicOpt.h/.cpp` (FIRE optimizer), `cpp/common/math/lineSearch.h`, `cpp/common/math/optimizer_random.h`
  - Python: `python/pySimE/space/exp/OrbitalTransferOpt/Random_optimization.py`
  - Audit: `doc/TopicalAudit/optimization.md`

- **ODE integration**
  - C++: `cpp/common/dynamics/ODEintegrator.h` (Euler, RKF45)
  - Python: `python/pySimE/` ODE test scripts (e.g. `test_KosmoSuite_nbody.py`, `test_KosmoSuite_SpaceLaunchODE.py`)
  - Audit: `doc/TopicalAudit/ode-integration.md`

- **Fast math & function approximation**
  - C++: `cpp/common/math/fastmath.h`, `cpp/common/math/gonioApprox.h`, `cpp/common/math/functions.h`, `cpp/common/math/approximation.h`, `cpp/common/math/NumT.h`
  - Audit: `doc/TopicalAudit/fast-math.md`

- **Splines & interpolation**
  - C++: `cpp/common/math/CubicBSpline.h`, `cpp/common/math/spline_hermite.h`, `cpp/common/math/SplineManager.h`, `cpp/common/math/general_splines.h`
  - Used by: orbital trajectory optimization, projective dynamics, animation.

- **Fourier / signal processing**
  - C++: `cpp/common/math/Fourier.h`
  - Audit: `doc/TopicalAudit/fourier-transform.md`

- **Noise & procedural functions**
  - C++: `cpp/common/math/Noise.h/.cpp`, `cpp/common/math/warpFunction2D.h`
  - Python/JS: many procedural terrain and shader modules
  - Audit: `doc/TopicalAudit/noise-procedural.md`

### 2. Spatial data structures, grids, maps and pathfinding

Used to accelerate neighborhood queries, place objects, route units, and sample fields.

- **Hash grids & spatial hashing**
  - C++: `cpp/common/dataStructures/HashMat.h`, `cpp/common/dataStructures/Buckets.h`, `cpp/common/maps/HashMap2D.h`, `cpp/common/maps/HashMap3D.h`, `cpp/common/maps/Buckets3D.h`
  - Java: `java/Common/CellSort*.java`
  - Audit: `doc/TopicalAudit/spatial-hashing.md`

- **Rulers, grids, and cubic/triangular cells**
  - C++: `cpp/common/dataStructures/SimplexGrid.h`, `cpp/common/dataStructures/Ruler2DFast.h`, `cpp/common/dataStructures/Grid.h`, `cpp/common/maps/CubicRuler.h`, `cpp/common/maps/SimplexRuler.h`, `cpp/common/maps/Grid.h`, `cpp/common/maps/GridMap2D.h`
  - Audit: `doc/TopicalAudit/grids-rulers.md`

- **Bounding-volume hierarchies**
  - C++: `cpp/common/maps/AABBTree3D.h`, `cpp/common/maps/kBoxes.h`, `cpp/common/maps/SphereTreeND.h`, `cpp/common/engine/broadPhaseCollision.h`
  - Audit: `doc/TopicalAudit/collision-detection.md`

- **Pathfinding & terrain routing**
  - C++: `cpp/common/maps/PathFinder.h` (multi-source contour expansion); used by `LandCraft`, `LandTactics`
  - Python: `python/terrain_ocl/terrain.py` (tile-graph / hierarchical pathfinding)
  - Docs: `docs/LandCraft/`, `doc/TopicalAudit/landcraft.md`

### 3. Rigid-body dynamics & vehicle physics

Core mechanics for bodies, aircraft, tanks, ships, and space objects.

- **Rigid bodies**
  - C++: `cpp/common/dynamics/Body.h/.cpp` (3D), `cpp/common/dynamics/Body2D.h/.cpp` (2D)
  - Docs: `docs/RigidBodyDynamics/`
  - Audit: `doc/TopicalAudit/rigid-body-dynamics.md`

- **Aerodynamics & flight**
  - C++: `cpp/common/dynamics/AeroSurf.h/.cpp`, `cpp/common/dynamics/AeroSurf2D.h/.cpp`, `cpp/common/dynamics/AeroCraft.h/.cpp`, `cpp/common/dynamics/AeroCraftControl.h`, `cpp/common/math/PotentialFlow.h`
  - App: `cpp/apps/AeroCombat/`
  - Docs: `docs/AeroCombat/`, `docs/BiotSavart/PotentialFlow.md`
  - Audit: `doc/TopicalAudit/aerodynamics-hydrodynamics.md`

- **Sailing & naval hydrodynamics**
  - C++: `cpp/apps/SailWar/`, `cpp/apps/NavalBattle/`, `cpp/common/dynamics/buoyancy.h`
  - App: `SailWar`, `SailWar_Multi`, `NavalBattle`

- **Tanks & tracked vehicles**
  - C++: `cpp/apps/Tanks/Tank.h`, `cpp/apps/Tanks/TankHelpers.h`, `cpp/apps/Tanks/Tanks_main.cpp`, `cpp/common/CombatModels/Projectile3D.h`, `cpp/common/CombatModels/Shooter.h`, `cpp/common/CombatModels/Warrior3D.h`
  - Doc: `cpp/apps/Tanks/notes/ArmorPenetration.md`
  - Audit: `doc/TopicalAudit/tanks.md`

### 4. Soft-body, truss, cloth & deformable structures

Mass-spring networks, projective dynamics, and construction-block mechanics.

- **Soft-body & truss**
  - C++: `cpp/common/dynamics/SoftBody.h/.cpp`, `cpp/common/dynamics/TrussDynamics_d.h/.cpp`, `cpp/common/dynamics/TrussDynamics_f.h/.cpp`, `cpp/common/dynamics/Truss.h/.cpp`, `cpp/common/dynamics/LinearElasticity.h`, `cpp/common/dynamics/SoftPolyLine2D.h`, `cpp/common/dynamics/SoftPolyLine3D.h`, `cpp/common/dynamics/Chain2D.h`
  - Python: `python/pyTruss/` (full CPU/GPU solver)
  - App: `cpp/apps/BlockHouseTactics/`
  - Docs: `doc/VertexBlockDescent.md`, `docs/TrussGeneration/`
  - Audit: `doc/TopicalAudit/soft-body-truss-dynamics.md`, `doc/TopicalAudit/projective-dynamics.md`

- **Construction blocks & mesh building**
  - C++: `cpp/common/geometry/ConstructionBlock.h`, `cpp/common/geometry/MeshBuilder2.h/.cpp`, `cpp/common/maps/TrussBuilder.h/.cpp`, `docs/TrussGeneration/`
  - App: `BlockHouseTactics`, `CastleBuilder`

### 5. Molecular mechanics, MD and quantum/atomic models

- **Forcefields & molecular dynamics**
  - C++: `cpp/common/dynamics/MMFF.h`, `cpp/common/dynamics/MolecularWorld.h/.cpp`, `cpp/common/dynamics/Forces.h`, `cpp/common/molecular/MMFF*.h`, `cpp/common/molecular/Molecule.h`, `cpp/common/molecular/MolecularWorld.cpp`
  - Python: `python/pyMolecular/`
  - Apps: `cpp/apps/MolecularEditor/`, `cpp/apps/MolecularEditor2/` (commented out), `cpp/apps_OCL/MolecularEditorOCL/`
  - Docs: `doc/AGENTs/protocols/domain/`, `docs/MolGUI_web.md`
  - Audits: `doc/TopicalAudit/molecular-mechanics.md`, `doc/TopicalAudit/molecular-editor.md`

- **Electron / quantum-style methods**
  - C++: `cpp/common/molecular/eFF.h`, `cpp/common/molecular/CLCFGO.h`, `cpp/common/molecular/CLCFGO_Structs.h`, `cpp/common/molecular/RARFF*.h`

### 6. Collision detection & proximity queries

Broad-phase pair generation for N-body, combat, and molecular simulations.

- C++: `cpp/common/engine/broadPhaseCollision.h`, `cpp/common/maps/kBoxes.h`, `cpp/common/maps/AABBTree3D.h`, `cpp/common/maps/HashMap2D.h`, `cpp/common/dataStructures/HashMat.h`, `cpp/common/dataStructures/Buckets.h`
- Java: `java/Common/CellSort*.java`
- Docs: `cpp/common/engine/Notes/BroadPhaseCollision.md`, `cpp/common/engine/Notes/AABBTree.md`, `cpp/common/engine/Notes/BoxSweepAndPrune.md`
- Audit: `doc/TopicalAudit/collision-detection.md`

### 7. Fluid dynamics

From compressible multi-material Eulerian solvers to potential flow.

- **Eulerian compressible flow**
  - Python+OpenCL: `python/EulerianImpacFluid/EulerianImpacFluid.py`, `.cl`
  - C++: `cpp/common/dynamics/MechEuler2D.h`, `cpp/common/dynamics/MechPIC2D.h`, `cpp/common/dynamics/Shock1D.h/.cpp`
  - Doc: `doc/Continum_Mechanics_Solver.md`
  - Audit: `doc/TopicalAudit/continuum-mechanics-impact.md`, `doc/TopicalAudit/fluid-dynamics.md`

- **Potential flow / vortex methods**
  - C++: `cpp/common/math/PotentialFlow.h`, `cpp/sketches_SDL/3D/test_VortexLattice.cpp`
  - JS docs: `docs/BiotSavart/AeroPotentialFlow_simulation_javascript.md`, `docs/BiotSavart/VortexParticleMethod.md`
  - Audit: `doc/TopicalAudit/aerodynamics-hydrodynamics.md`

### 8. MHD & plasma physics

Axisymmetric plasma nozzle and magnetic field calculations, mostly in JavaScript/WebGL.

- JS: `js/mhd_demo/physics.js`, `js/mhd_demo/render.js`, `js/mhd_demo/ui.js`, `js/mhd_demo/main.js`
- Python: `doc/python/MHD/inductance_core.py`, `doc/python/MHD/demo_plasma_dynamics_flux.py`
- Docs: `docs/BiotSavart/MHD_Plasma_Nozzle_webgl.md`, `doc/python/Burn1D/RadiationTransferSpherical.md`
- Audit: `doc/TopicalAudit/mhd-plasma.md`

### 9. Terrain, hydrology, erosion & world generation

Procedural terrain, river networks, basin filling, and road/economy layers.

- **Terrain generation & hydraulic erosion**
  - C++: `cpp/common/maps/TerrainHydraulics.h/.cpp`, `cpp/common/maps/TerrainSimplex.h/.cpp`, `cpp/common/maps/HydraulicGrid2D.h`, `cpp/sketches_SDL/2D/test_TerrainHydraulics.cpp`
  - Python: `python/terrain_ocl/`, `python/terrain_ocl_2/`
  - JS: `js/LandCraft_web/` (WebGPU/WGSL terrain)
  - Docs: `docs/LandCraft/`, `docs/LandCraft/BasinFilling.md`
  - Audit: `doc/TopicalAudit/terrain-hydraulics.md`

- **World simulation: rivers, roads, vehicles, economy**
  - C++: `cpp/apps/LandCraft/LandCraftWorld.h/.cpp`, `cpp/apps/LandCraft/Economy.h`, `cpp/apps/LandCraft/Roads.h`, `cpp/common/maps/PathFinder.h`, `cpp/libs/CombatModels/LandCraftLib.cpp`
  - Python: `tests_bash/LandCraft/test_landcraft.py`
  - App: `cpp/apps/LandCraft/`
  - Docs: `docs/LandCraft/Economy.md`, `docs/LandCraft/LandCraft.md`
  - Audit: `doc/TopicalAudit/landcraft.md`

### 10. Combat models & military simulation

Physics-based combat across historical, modern, and sci-fi settings.

- **Air combat & aircraft performance**
  - C++: `cpp/common/CombatModels/AirCombatModel.h`
  - Apps: `cpp/apps/AeroCombat/`, `cpp/apps/LandTactics/` (uses `AirCombatModel.h`), `cpp/apps/OrbitalWar/spaceTactics.cpp` (space combat)
  - Docs: `docs/AeroCombat/`, `docs/LandTactics/AirCombatModel.md`, `encyclopedia/space_warfare/`

- **Land / modern tactical combat**
  - C++: `cpp/apps/LandTactics/LTUnit.h/.cpp`, `cpp/apps/LandTactics/LTUnitType.h/.cpp`, `cpp/apps/LandTactics/LTWorld.h`, `cpp/apps/LandTactics/LTFaction.h`
  - App: `cpp/apps/LandTactics/`
  - Audit: `doc/TopicalAudit/land-tactics.md`, `doc/TopicalAudit/combat-models.md`

- **Historical formation / melee combat**
  - C++: `cpp/apps/FormationTactics/Soldier.h/.cpp`, `cpp/apps/FormationTactics/Formation.h/.cpp`, `cpp/apps/FormationTactics/BattleLine.h`, `cpp/apps/FormationTactics/FormationWorld.h/.cpp`
  - Python: `docs/FormationTactics/DamagePhysicsModel.py`, `docs/FormationTactics/PolearmsPhysicsModel.py`
  - Docs: `docs/FormationTactics/DamagePhysicsModel.md`, `docs/FormationTactics/PolearmsPhysicsModel.md`
  - App: `cpp/apps/FormationTactics/`
  - Audit: `doc/TopicalAudit/formation-tactics.md`, `doc/TopicalAudit/combat-models.md`

- **Tank armor & ballistics**
  - C++: `cpp/apps/Tanks/Tank.h`, `cpp/common/CombatModels/Projectile3D.h`, `cpp/common/CombatModels/Warrior3D.h`, `cpp/common/geometry/raytrace.h`, `cpp/common/geometry/Object3D.h`
  - Doc: `cpp/apps/Tanks/notes/ArmorPenetration.md`
  - Audit: `doc/TopicalAudit/tanks.md`

### 11. Orbital mechanics, spacecraft design & space combat

Keplerian/N-body propagation, trajectory optimization, spacecraft construction, and space warfare.

- **Orbital mechanics & trajectory optimization**
  - C++: `cpp/common/Orbital/SpaceBodies.h`, `cpp/common/Orbital/SpaceWorld.h`, `cpp/common/Orbital/TrajectoryVariation.h`, `cpp/common/math/CubicBSpline.h`, `cpp/common/dynamics/DynamicOpt.h`, `cpp/common/dynamics/ODEintegrator.h`
  - Python: `python/pySimE/space/exp/OrbitalTransferOpt/`, `projects/SpaceCombat/`
  - App: `cpp/apps/OrbitalWar/`
  - Docs: `docs/SpaceTactics/`, `docs/SpaceCrafting/`
  - Audit: `doc/TopicalAudit/orbital-mechanics-trajectory.md`

- **Spacecraft design, construction & combat**
  - C++: `cpp/common/Orbital/SpaceCraft.h`, `cpp/common/Orbital/SpaceCraftComponents.h`, `cpp/common/Orbital/EditSpaceCraft.h`, `cpp/common/Orbital/SpaceCraft2Mesh2.h`, `cpp/common/Orbital/SpaceCraft2Truss.h`, `cpp/common/Orbital/spaceCombat.h`
  - JS: `js/spacecraft_editor/`
  - Docs: `docs/SpaceCrafting/`, `encyclopedia/space_warfare/`
  - Audit: `doc/TopicalAudit/spacecraft-design-combat.md`

### 12. Radiation, radiosity, ray tracing & scattering

Thermal radiation exchange, X-ray/neutron attenuation, Monte Carlo path tracing, and ray-triangle visibility.

- **Radiosity & thermal radiation**
  - C++: `cpp/common/dynamics/Radiosity.h`, `cpp/common/dynamics/TriangleRayTracer.h`
  - Python: `python/Radiosity/Radiosity.py`, `python/Radiosity/Radiosity3D.py`, `python/Radiosity/TriangleOcclusionRaytracer.py`
  - OpenCL: `cpp/common_resources/cl/radiosity.cl`
  - Docs: `docs/RadiosityRaytracing/`, `python/Radiosity/Radiosity.md`
  - Audit: `doc/TopicalAudit/radiosity-raytracing-scattering.md`

- **X-ray / neutron attenuation & scattering**
  - Python: `python/pyScatter/xray_sim.py`, `python/pyScatter/SimulationPipeline.py`, `python/pyScatter/SpacecraftGeometry.py`, `python/pyScatter/cl/SpacecraftSimulation.cl`, `python/pyScatter/cl/Scatter.cl`
  - C++: `cpp/common/dynamics/RayScatter.h`, `cpp/common/dynamics/Scatterer.h`, `cpp/common/dynamics/Scatterer2.h`
  - Doc: `python/pyScatter/MonteCarloScattere.md`
  - Audit: `doc/TopicalAudit/radiosity-raytracing-scattering.md`

- **Ray tracing primitives**
  - C++: `cpp/common/geometry/raytrace.h`, `cpp/common/dynamics/TriangleRayTracer.h`

### 13. Computer graphics, procedural generation & web rendering

Rendering infrastructure shared by most apps plus web-specific GPU demos.

- **OpenGL rendering (SDL2+OpenGL)**
  - C++: `cpp/common_SDL/SDL2OGL/Draw2D.h`, `cpp/common_SDL/SDL2OGL/Draw3D.h`, `cpp/common_SDL/SDL2OGL3/Draw3D.h/.cpp`, `cpp/common_SDL/SDL2OGL3/GLObject.h`, `cpp/common_SDL/SDL2OGL3/Shader.h`, `cpp/common_SDL/SDL2OGL3/Camera.h`, `cpp/common_SDL/SDL2OGL3/MeshRenderOGL3.h`, `cpp/common_SDL/SDL2OGL3/SDFFont.h`
  - Docs: `docs/OpenGL_Rendering/`, `doc/Markdown/GUI.md`
  - Audit: `doc/TopicalAudit/opengl-rendering.md`

- **Solid modeling & CSG**
  - Python: `python/pyRay/` (SDF ray-marching)
  - JS: `js/GLSL_solid_modeling/`
  - Docs: `docs/SolidModeling/`
  - Audit: `doc/TopicalAudit/solid-modeling-csg.md`

- **Noise & procedural generation**
  - C++: `cpp/common/math/Noise.h/.cpp`
  - JS: `js/LandCraft_web/` noise/FBM generators
  - Audit: `doc/TopicalAudit/noise-procedural.md`

- **WebGL / WebGPU**
  - JS: `js/LandCraft_web/`, `js/NBody2D_WebGPU/`, `js/mhd_demo/`
  - Docs: `doc/js/WebGL_*.md`
  - Audit: `doc/TopicalAudit/webgl-webgpu.md`

### 14. Interactive construction & editors

Apps that let the user build or edit geometry.

- **Molecular editors**
  - C++: `cpp/apps/MolecularEditor/`, `cpp/apps/MolecularEditor2/`, `cpp/apps_OCL/MolecularEditorOCL/`
  - Python: `python/pyMolecular/OCL/MolecularDynamics.py`
  - Audit: `doc/TopicalAudit/molecular-editor.md`

- **Zome / icosahedral construction set**
  - C++: `cpp/common/geometry/Zome.h`, `cpp/sketches_SDL/3D/test_Zome.cpp`
  - Doc: `doc/ideas/ZomeToolGeometryConstructionSet.md`
  - Audit: `doc/TopicalAudit/zome-construction-set.md`

- **CAD / shape painter**
  - C++: `cpp/apps/CAD/`, `cpp/apps/ShapePainter/`

### 15. GPU / OpenCL computing infrastructure

Shared wrappers and workflows for GPU acceleration.

- C++: `cpp/common/OCL/`
- Python: `python/GLCL2/`, `python/pyRay/`, `python/terrain_ocl/`, `python/pyMolecular/OCL/`
- Docs: `docs/OpenCLBase.md`, `doc/High_Precision_Physics_on_singlepoint_GPU_hardware.md`, `doc/Parallel_Particle_To_Cell_accumulation.md`
- Skills: `doc/AGENTs/skills/port-to-opencl/SKILL.md`, `doc/AGENTs/skills/gpu-optimize/SKILL.md`, `doc/AGENTs/skills/gpu-debug/SKILL.md`
- Audits: `doc/TopicalAudit/opencl-gpu-computing.md`, `doc/TopicalAudit/pyopencl-workflows.md`, `doc/TopicalAudit/parallel-particle-cell.md`

### 16. Language bindings, GUI & tooling

How the languages talk to each other and to the user.

- **Python ↔ C/C++ bindings**
  - Python: `python/pyMeta/cpp_utils.py` (runtime `g++` + ctypes), `python/pyMolecular/`, `python/pyFlight/`, `python/pyVis3D/`
  - C++: shared libs under `cpp/libs/` with C APIs for ctypes
  - Docs: `doc/CodingRules/workflows/python/python_ctypes_workflow.md`, `doc/AGENTs/skills/ctypes-bindings/SKILL.md`
  - Audit: `doc/TopicalAudit/python-cpp-bindings.md`

- **GUI / app framework**
  - C++: `cpp/common_SDL/SDL2OGL/AppSDL2OGL.h`, `cpp/common_SDL/SDL2OGL/AppSDL2OGL_3D.cpp`, `cpp/common_SDL/SDL2OGL/GUI.h`, `cpp/common_SDL/SDL2OGL3/AppSDL2OGL3.h`, `cpp/common_SDL/SDL2OGL3/ScreenSDL2OGL3.h`
  - Python: `python/BaseGUI.py`, `python/GUI/`, `python/GLCL2/GLCLGUI.py`
  - Audit: `doc/TopicalAudit/gui.md`

- **Symbolic GLSL / shader workflow**
  - Python: `python/pySymGLSL/`
  - Doc: `doc/Markdown/pySymGLSL.md`
  - Audit: `doc/TopicalAudit/pysymglsl.md`

## Build and test

### CMake build

Root file: `cpp/CMakeLists.txt`. Key options (all OFF by default):

- `WITH_SDL` — build SDL2/OpenGL apps and sketches.
- `WITH_OPENCL` — build OpenCL apps/libs.
- `WITH_OMP` — OpenMP.
- `WITH_LUA` — Lua scripting.
- `WITH_NET` — networking (SDL2_net).
- `WITH_MUSIC` — SDL2_mixer music visualizer.
- `WITH_ASAN` — AddressSanitizer.
- `RELEASE` — optimized (`-O3 -Ofast -march=native`) vs debug (`-g -Og`).

Recommended first build:

```bash
cd cpp/Builds/sketches_SDL
mkdir -p Build && cd Build
cmake .. -G "CodeBlocks - Unix Makefiles" -DWITH_SDL=ON
make
```

Output binaries are produced under `cpp/Build/` (a symlink). For ASAN, switch the `cpp/Build` symlink to `cpp/Build-asan/` and rebuild cleanly.

### C build

`C/build.sh` is a small convenience script for single-file C programs.

### Python runtime compilation

`python/pyMeta/cpp_utils.py` provides runtime `g++` compilation and `ctypes` loading of shared objects from Python. This is used by several Python wrappers.

### Regression tests

`tests_bash/` contains shell scripts to compile and run apps and solvers:

- `tests_bash/apps/*.sh` — compile/run individual C++ apps.
- `tests_bash/Orbital/` — truss/orbital regression with LDLT reference data.
- `tests_bash/LandCraft/`, `tests_bash/sketches_SDL/`, `tests_bash/Particle_In_Cell/` — other subsystem tests.

Read `tests_bash/README.md` for usage.

## Navigation tips for agents

1. **Always read the nearest `AGENTS.md` and `README.md` in the path you are editing.** The DOX contract in `DOX_AGENTS.md` requires this.
2. **Check `doc/TopicalAudit/` before writing a new implementation.** The topic you need may already exist in another language or folder.
3. **Follow the shared-library rule from `AGENTS.md`**: if a function could be used by more than one app, put it in `cpp/common/` or `cpp/common_SDL/`; keep app-specific code in `cpp/apps/<App>/`.
4. **Prefer `cpp/common` headers over copying code between apps.** Examples: `Mesh::Builder2` in `cpp/common/geometry/`, `MeshFileFormats.h` in `cpp/common/geometry/`, `AppSDL2OGL_3D` in `cpp/common_SDL/SDL2OGL/AppSDL2OGL_3D.h`.
5. **Treat `docs/` and `doc/Markdown/` as secondary.** `doc/AGENTs/` and `doc/TopicalAudit/` are higher-quality references.
6. **Use `tests_bash/` scripts for quick compile/run verification** rather than running CMake by hand every time.
7. **Large maps for agents**: the topical audit `README.md` indexes every audit file; `cpp/apps/README.md` indexes every app; `python/README.md` indexes every Python module.

## Quality and status notes

- This is a research/sketch engine: many modules are functional but not fully integrated.
- `MolecularEditor2` is commented out of `cpp/apps/CMakeLists.txt`.
- Some rendering code has parallel legacy/modern implementations (e.g. `Draw3D` vs `Draw3D_o3`/`Michal`).
- Python `cpp_utils.py` hardcodes `-std=c++11` while CMake uses C++20 — a known toolchain mismatch.
- `doc/Markdown/cpp/` is auto-generated; `docs/` may be LLM-generated. Cross-check against source.
