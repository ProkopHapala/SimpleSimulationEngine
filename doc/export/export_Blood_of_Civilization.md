# Export Map — Blood of Civilization

**Repository:** `SimpleSimulationEngine`  
**Scope:** All sources, algorithms, physical/mathematical structures, and design documents for the *Blood of Civilization* game concept.  
**Purpose:** Serve as a roadmap — if an LLM searches for a solution to a certain problem or implementation algorithm, it should find where to look.

This document has two complementary parts:
- **Part I — File Inventory**: What files exist, what classes/functions they define, how they're organized.
- **Part II — Algorithm & Physics Analysis**: What algorithms and mathematical structures each file implements, with literature references.

---

## Table of Contents

**Part I — File Inventory**
1. [Concept / Game Definition](#1-concept--game-definition)
2. [C++ Source Inventory](#2-c-source-inventory)
3. [Python Source Inventory](#3-python-source-inventory)
4. [JavaScript / Web Source Inventory](#4-javascript--web-source-inventory)
5. [OpenCL / GPU Kernels (Overview)](#5-opencl--gpu-kernels-overview)
6. [Design Documents](#6-design-documents)

**Part II — Algorithm & Physics Analysis**
7. [Terrain Generation & Noise](#7-terrain-generation--noise)
8. [Grid & Ruler Systems](#8-grid--ruler-systems)
9. [Hydraulics & Fluid Dynamics](#9-hydraulics--fluid-dynamics)
10. [Pathfinding](#10-pathfinding)
11. [Roads & Logistics](#11-roads--logistics)
12. [Spatial Data Structures & Collision Detection](#12-spatial-data-structures--collision-detection)
13. [Spline & Interpolation Library](#13-spline--interpolation-library)
14. [Tactical Combat](#14-tactical-combat)
15. [Economy](#15-economy)
16. [Scripting](#16-scripting)
17. [Python GPU Algorithms](#17-python-gpu-algorithms)
18. [OpenCL Kernels (Detailed)](#18-opencl-kernels-detailed)

**Part III — Cross-Reference**
19. [Cross-Language Algorithm Map](#19-cross-language-algorithm-map)
20. [Algorithm & Physics Reference — What Is Where](#20-algorithm--physics-reference--what-is-where)
21. [Quick Reference — Most Important Files](#21-quick-reference--most-important-files)
22. [Build / Extraction Notes](#22-build--extraction-notes)
23. [Notable Absences](#23-notable-absences)

---

# Part I — File Inventory

## 1. Concept / Game Definition

*Blood of Civilization* combines **LandCraft** (geographic economy / terrain engineering) and **LandTactics** (2D tactical combat), sharing a common 2D map/hydraulics backend.

| Concern | Realized in |
|---|---|
| Terrain generation & modification | `cpp/apps/LandCraft/`, `cpp/common/maps/`, `python/terrain_ocl/`, `js/LandCraft_web/` |
| 2D map grids (square / triangular / hex) | `SimplexRuler.h`, `SquareRuler.h`, `CubicRuler.h`, `Ruler2DFast.h`, `GridIndex2D.h` |
| Hydraulics, rivers, basins | `TerrainHydraulics.h`, `hydraulics1D.h`, `TerrainSimplex.h`, `Fluid2D.h`, Python OpenCL `terrain.cl` |
| Pathfinding with terrain costs | `PathFinder.h` |
| Roads & vehicles / logistics | `Roads.h`, `LandCraftWorld.h`, `CommodityNetwork.h`, `Economy.h` |
| Economy (commodities, factories, techs) | `Economy.h`, `CommodityNetwork.h`, `landcraft.py` |
| 2D combat | `cpp/apps/LandTactics/*`, `AirCombatModel.h` |
| Broad-phase collision / spatial indexing | `kBoxes.h`, `HashMap2D.h`, `broadPhaseCollision.h`, `TileBuffer2D.h` |
| Rendering / UI | `LandCraft_main.cpp`, `LTdraw.h`, `LTrender.h`, `gpu-core.js`, `renderers.js` |
| Splines / interpolation | `spline_hermite.h`, `SquareRuler.h`, `SimplexRuler.h` |
| Scripting bindings | `LandCraftLua.h` |

---

## 2. C++ Source Inventory

### 2.1 LandCraft app (`cpp/apps/LandCraft/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `LandCraftWorld.h` | Central world state | `class LandCraftWorld` — owns `HydraulicGrid2D`, `PathFinder`, `Roads`, `Economy`; `generateTerrain()`, `makeMap()`, `makeRivers()`, `makeRoads()`, `makeVehicles()`, `loadTechnologies()` |
| `LandCraftWorld.cpp` | Implementation of the above | (paired with `.h`) |
| `LandCraft_main.cpp` | SDL2/OpenGL main loop, UI, commands, rendering | `class LandCraftApp : AppSDL2OGL`; `drawTerrain()`, `drawRivers()`, `drawRoad()`, `eventHandling()`, `commandDispatch()` |
| `Economy.h` | Core economy data | `Commodity`, `Technology`, `Factory` |
| `Roads.h` | Road tiles, builder, vehicles | `RoadTile`, `Road`, `RoadBuilder`, `RoadVehicleType`, `RoadVehicle` — `pushStright()`, `moveStep()`, `depart()` |
| `hydraulics1D.h` | 1D water flow / river profile | `class Hydraulics1D` — simple 1D channel flow for river cross-sections; `bisectNoise1D()` for 1D terrain |
| `LandCraftLua.h` | Lua API bindings | `namespace LandCraftLua` — `l_GenerateTerrain()`, `l_BuildRoad()`, `l_RiverPath()`, `register_api()` |
| `CMakeLists.txt` | Build target `LandCraft_main` | — |
| `README.md` | Project description and doc index | — |
| `data/` | Terrain binaries, command scripts | `ground.bin`, `water.bin`, `comands.ini`, `Technologies.txt` |

### 2.2 Shared 2D map / hydraulics / geometry (`cpp/common/maps/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `TerrainHydraulics.h` | 2D hydraulic grid, erosion, rivers, basin fill | `class HydraulicGrid2D` — `relaxWater()`, `relaxWaterHexCells()`, `gatherRain()`, `findAllRivers()`, `trackRiver()`, `dropletErode()`, `outflow_step()`, `extend_outflow()`, `init_outflow()` |
| `PathFinder.h` | Multi-source Dijkstra on 2D grid | `class PathFinder` — `heightCost()`, `path_step()`, `findConnections()`, `track()`, `makePaths()` |
| `SimplexRuler.h` | Triangular / hexagonal 2D ruler | `class SimplexRuler` — `hexIndex()`, `nodePoint()`, `rayMarch()`, `rayHorizonts()`, barycentric interpolation |
| `SquareRuler.h` | Square-lattice with bicubic Hermite | `class SquareRuler` — `getValue_cubic()`, `getDeriv()`, `sampleLine()` |
| `CubicRuler.h` | 3D cubic lattice ruler | `class CubicRuler` — `ip2i()`, `rayMarch()`, `rayStart()`, `rayStep()` |
| `Ruler2DFast.h` | Fast square-lattice with raster helpers | `class Ruler2DFast` — `insertSegment()`, `insertTriangle()`, `getOverlapingTiles()` |
| `TerrainCubic.h` | Bicubic Hermite heightfield + horizon ray trace | `class TerrainCubic` — height / horizon rendering |
| `TerrainSimplex.h` | Triangular grid terrain + hydraulic erosion | `class TerrainSimplex` — `genTerrainNoise()`, `flow_errosion_step()`, `droplet_step()`, `rain_and_evaporation()` |
| `Grid.h` | Generic 3D grid (voxels / XSF) | `class GridShape` — `toCartesian()`, `integrate()`, `saveXSF()` |
| `GridIndex2D.h` | Base 2D grid arithmetic | `class GridIndex2D` — `i2ip()`, `ip2i()`, `fetchWraped()`, `wrap_index()` |
| `Grid2DAlgs.h` | Neighbor stencils + noise | `class Grid2DAlg` — `initNeighsSquareN()`, `initNeighs_6()`; `bisecNoise()` |
| `Map2D.h` | Minimal 2D grid with origin | `class Map2D` — `getIx()`, `getX()`, `getIndexI()` |
| `HashMap2D.h` | 2D spatial hash | `class HashMap2D<OBJECT>` — `getBucket()`, `insertNoTest()`, `tryRemove()`, `getObjectsInRect()` |
| `Fluid2D.h` | Stam-style 2D stable fluids | `class Fluid2D` — `fluidStep()`, `advect()`, `diffuse()`, `pressureBlur()` |
| `NBodyWorld2D.h` | 2D particles with spatial hash | `class Particle2D`, `class NBodyWorld` — `simulationStep()`, `assembleForces()`, `pairwiseForce()` |
| `TileBuffer2D.h` | Fixed-capacity 2D tile buffer | `class TileBuffer2D<OBJECT,NX,NY,M>` — `insert()`, `clear()` |

### 2.3 Collision / spatial acceleration (`cpp/common/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `cpp/common/maps/kBoxes.h` | K-means-ish bounding-box partitioning | `class KBoxes`, `class KPivots` — `build()`, `update()`, `collideSelf()`, `collideBranches()` |
| `cpp/common/maps/HashMap2D.h` | 2D spatial hash (see 2.2) | — |
| `cpp/common/engine/broadPhaseCollision.h` | SAP, hash grid, AOO | `class BroadSpaceMapHash`, `class SAPbuff`, `class SweepAndPrune` — `sweepAndPrune_simple()`, `collideSelfObjects()` |
| `cpp/common/engine/Terrain25D.h` | 2.5D terrain interface | `class Terrain25D`, `class Terrain25D_bicubic` — `eval()`, `ray()` |

### 2.4 Economy / logistics (`cpp/common/dynamics/` + `cpp/apps/LandCraft/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `cpp/common/dynamics/CommodityNetwork.h` | Full commodity economy | `namespace CommodityNetwork` — `CommodityType`, `Technology`, `Factory`, `City`, `Road`, `Car`, `Economy` — `Economy::step()` |
| `cpp/apps/LandCraft/Economy.h` | Simpler resource/technology/factory model | `Commodity`, `Technology`, `Factory` |

### 2.5 Tactical combat (`cpp/apps/LandTactics/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `LTWorld.h` | Tactical world orchestrator | `class LTWorld` — owns `SimplexRuler`, `Ruler2DFast`, `HydraulicGrid2D`, `PathFinder`, squads, factions; `loadUnitTypes()`, `loadGunTypes()`, `prepareSurroundings()`, `optimizeDeployment()` |
| `LTUnit.h` | Individual combat unit | `class LTUnit : RigidBody2D` — `move_to_goal()`, `fireGun()`, `getShot()`, `setType()` |
| `LTUnitType.h` | Unit / weapon type database | `class LTGunType`, `class LTUnitType`, `UnitKind` enum, `DmgTypes` enum; `fromString()`, `updateAux()` |
| `LTSquad.h` | Squad-level behavior | `class LTSquad` — `move_to_goal()`, `fire_at_squad()`, `makeUnits()`, `populate()`; `Unit_JOB_*` constants |
| `LTSurroundings.h` | Local terrain/cover/unit evaluation | `class LTsurrounding` — `unitPosFittness()`, `tryFindBetterPlace()` |
| `LTShelter.h` | Static cover objects | `class LTStaticObject`, `class LTLinearObject` |
| `LTdraw.h` | 2D debug rendering of terrain, rivers, paths | `drawMap()`, `drawPath()`, `drawRiver()`, `drawVisibilityIsolines()` |
| `LTrender.h` | Unit/squad sprites | `render(LTUnit&)`, `render(LTSquad&)` |
| `LandTactics_main.cpp` | Main tactical game app | (SDL2/OpenGL top level) |

### 2.6 Spline / interpolation (`cpp/common/math/`)

| File | Role | Key Functions |
|---|---|---|
| `spline_hermite.h` | Cubic Hermite basis in 1D/2D/3D | `Spline_Hermite::val()`, `dval()`, `val2D()`, `dval2D()`, `curve_point()`, `curve_tangent()`, `Sampler` |

### 2.7 Combat models (`cpp/common/CombatModels/`)

| File | Role | Key Classes / Functions |
|---|---|---|
| `AirCombatModel.h` | Aerial combat performance physics | `struct CombatAirCraft` — `maxSpeed_simple()`, `trunRate_simple()`, `climbRate_simple()` |

### 2.8 Base math / engine dependencies

The files above depend heavily on the following shared headers (non-exhaustive):

- `cpp/common/math/fastmath.h`, `Vec2.h`, `Vec3.h`, `Vec2i.h` — vector math, `randf`, `wrap_index_fast`
- `cpp/common/math/Noise.h` — fractal noise for terrain
- `cpp/common/geometry/geom2D.h`, `geom3D.h` — `RigidBody2D`, `Box`, `Rect2d`, `PointBody2D`
- `cpp/common/dataStructures/arrayAlgs.h`, `HashMap_temp.h` — permutations, hash map base
- `cpp/common/engine/Body2D.h` — `RigidBody2D` / `PointBody2D`
- `cpp/common_SDL/SDL2OGL/*.h` — `AppSDL2OGL`, `Draw2D`, `Plot2D`, font textures
- `cpp/libs/LandCraft/LandCraftLib.h` — C API for Lua bindings

---

## 3. Python Source Inventory

### 3.1 Terrain solvers (`python/terrain_ocl/`, `python/terrain_ocl_2/`)

| File | Role | Key Classes / Functions / Kernels |
|---|---|---|
| `terrain_ocl/terrain.py` | Python host for GPU terrain/path/erosion | `class GPUTerrainSolver`, `GPUErosionAccumulator`, `GPUShadertoyErosion`; `run_calc_flow()`, `run_propagate_basins()`, `fbm_value_noise()`, `compute_gates_diag()`, `solve_relaxation_numpy()`, `global_dijkstra()` |
| `terrain_ocl/terrain.cl` | OpenCL kernels | `solve_tiles`, `calc_flow`, `propagate_basins`; Shadertoy-style `generate_noise`, `buffer_a`, `buffer_b`, `render_map` (some commented) |
| `terrain_ocl/test_terrain.py` | CPU/GPU regression tests | — |
| `terrain_ocl/test_errosion.py` | Erosion tests | — |
| `terrain_ocl/test_watershed.py` | Watershed tests | — |
| `terrain_ocl/Watershed_Transform.md` | Watershed design notes | — |
| `terrain_ocl/Accumulative_Signed_Distance_Field_Errosion.md` | ASDF erosion notes | — |
| `terrain_ocl/terrain_ocl.md` | Module documentation | — |
| `terrain_ocl_2/terrain.py` | Alternative OpenCL terrain host | — |
| `terrain_ocl_2/terrain.cl` | Minimal OpenCL kernels | — |
| `terrain_ocl_2/verify_logic.cl` | Logic verification kernels | — |

### 3.2 LandCraft ctypes binding (`python/LandCraft/`)

| File | Role |
|---|---|
| `landcraft.py` | Python ctypes wrapper / tests around the LandCraft C API (`LandCraftLib`) |

---

## 4. JavaScript / Web Source Inventory

The web prototypes live under `js/LandCraft_web/` and `js/LandCraft_web_bak/`.

| File | Role |
|---|---|
| `LandCraft.html` | Canvas page; loads `main.js` as a module |
| `main.js` | Web app controller; sets up GPU, noise generation, render loop |
| `gpu-core.js` | WebGPU compute abstraction / buffer helpers |
| `compute.js` | Compute-pipeline dispatch helpers |
| `generators.js` | Terrain / noise generation algorithms (value noise, FBM) |
| `noise-lib.js` | Noise utility functions |
| `noise-texture.js` | Texture-based noise I/O |
| `renderers.js` | WebGPU render passes for height / color / water visualization |
| `gui-builder.js` | Minimal DOM UI builder |
| `text-renderer.js` | Overlay text rendering |
| `ShaderToy_inspiration/` | Reference shader code for erosion effects |
| `doc/LandCraft_WebGPU_Framework.md` | WebGPU framework design notes |

*Note:* `LandCraft_web_bak/` is a backup snapshot with the same core files.

---

## 5. OpenCL / GPU Kernels (Overview)

### 5.1 C++ OpenCL wrappers

- `cpp/common/OCL/` — `OCLsystem.h`, `OCLerrors.h` etc. provide the C++ OpenCL binding layer. Currently the *Blood of Civilization* domain relies more on Python and WebGPU for GPU kernels.

### 5.2 Python `.cl` kernels in `terrain_ocl/terrain.cl`

| Kernel | Purpose |
|---|---|
| `solve_tiles` | Local water-height relaxation on square tiles (single-buffer, register-sync) |
| `calc_flow` | Steepest-descent flow accumulation and downstream-neighbor pointer |
| `propagate_basins` | Pointer-jumping basin-ID propagation upstream |
| `generate_noise` | FBM/value-noise heightmap generation |
| `buffer_a` | Shadertoy-style erosion pass (deposition/accumulation) |
| `buffer_b` | Shadertoy-style heightmap post-process |
| `render_map` | Heightmap → RGBA color mapping / shading |

### 5.3 C++ GPU kernels

There is no dedicated `.cl` file inside `cpp/apps/LandCraft/`; GPU terrain work is currently exercised through the Python `terrain_ocl` module and the WebGPU `js/LandCraft_web` prototype.

---

## 6. Design Documents

### 6.1 LandCraft (`docs/LandCraft/`)

| Document | Contents |
|---|---|
| `LandCraft.md` | Game overview, geographic determinism, core systems integration |
| `LandCraft_main.md` | `LandCraft_main.cpp` architecture, loop, interaction, rendering |
| `UserGuide.md` | Player-facing controls |
| `Economy.md` | Economic model docs |
| `Roads.md` | `Roads.h` data structures, road builder, vehicles |
| `PathFinder.md` | Dijkstra pathfinding with height costs |
| `TerrainHydraulics.md` | 2D water flow, river tracing, erosion, basin fill |
| `TerrainCubic.md` | Cubic-spline terrain representation |
| `hydraulics1D.md` | 1D hydraulics model |
| `BasinFilling.md` | Priority-flood / depression-filling algorithms discussion |
| `TiledView.md` | Tiled view rendering system |
| `Ruler2DFast.md` | Fast 2D ruler/grid data structure |
| `Land2D_simulation_javascript.md` | JS/WebGPU version notes |

### 6.2 LandTactics (`docs/LandTactics/`)

| Document | Contents |
|---|---|
| `LandTactics.md` | Tactical combat overview, shared infrastructure with LandCraft |
| `AirCombatModel.md` | Aerial combat physics in `AirCombatModel.h` |

### 6.3 Topical audits (`doc/TopicalAudit/`)

| Document | Why relevant |
|---|---|
| `landcraft.md` | Comprehensive LandCraft audit (terrain, water, basin fill, roads, economy, WebGPU) |
| `land-tactics.md` | LandTactics audit (units, weapons, armor, combat) |
| `terrain-hydraulics.md` | Terrain and hydraulic erosion implementations across languages |
| `collision-detection.md` | `kBoxes.h`, `HashMap2D.h`, SAP, AABB tree |
| `combat-models.md` | Combat physics models (air, land, melee) |
| `formation-tactics.md` | Pre-modern infantry formation combat (related to land combat) |
| `aerodynamics-hydrodynamics.md` | `AeroSurf.h`, `AeroCraft.h`, `PotentialFlow.h` (optional for air/sea extensions) |
| `opencl-gpu-computing.md` | OpenCL infrastructure overview |

---

# Part II — Algorithm & Physics Analysis

## 7. Terrain Generation & Noise

### `cpp/common/maps/Grid2DAlgs.h` — Neighbor Stencils & Fractal Terrain Noise

**Algorithms:**
- **Diamond-Square / Midpoint Displacement** — `bisecNoise()` generates fractal terrain via recursive bisection: split grid into quadrants, displace midpoints with random offset, repeat with decreasing amplitude. Uses periodic boundary conditions (PBC) for seamless tiling. This is the classic **Diamond-Square** variant (without the square step, pure midpoint displacement).
- **Neighbor stencil initialization** — `initNeighsSquareN(4|8)` sets up 4- or 8-connected square grid neighbors. `initNeighs_6()` selects 6 of 8 neighbors to approximate hex connectivity on a square grid (two variants: "sela" and "selb" for alternating rows — this is the standard offset-coordinates trick for hex grids on square lattices).
- **Bitmask neighbor selection** — `initNeighsSquareMask(uint8_t mask)` picks arbitrary subset of 8 neighbors via bitmask.

**Math:** Midpoint displacement noise is a fractal Brownian motion (fBM) variant with Hurst exponent H≈0.5 (brown noise). The recursive amplitude scaling controls roughness.

**Literature:** Fournier, Fussell, Carpenter (1982) — "Computer Rendering of Stochastic Models"; Miller (1986) — Diamond-Square.

### `cpp/common/math/Noise.h` — Simplex Noise & Hash-Based Noise

**Algorithms:**
- **Simplex noise 2D** — `simplexNoise2D()` maps (x,y) to triangular grid, computes gradient contributions from 3 triangle vertices. This is Perlin's **simplex noise** (2001), the successor to classic Perlin noise.
- **Domain warping** — `warpNoise3R()` applies 3-octave rotational warping to displace noise coordinates before sampling (used for more organic terrain shapes).
- **Hash-based random** — `fhash_Wang()` uses Wang hash (integer multiplicative hash) for deterministic pseudo-random values per grid node.
- **Quadratic random field** — `getQuadruRand()` builds a quadratic polynomial in 3D from hash-seeded coefficients, producing smooth random fields.
- **Crater profile** — `craterProfile()` / `getCraterHeight()` generate impact crater shapes with ridge + depression profile (inverse-square falloff).

**Math:** Simplex noise uses skew transformation to map square coordinates to equilateral triangles, then computes barycentric-weighted gradient noise. The `splineR2(r2) = (1-r²)²` kernel is the standard simplex noise falloff function.

**Literature:** Perlin (2001) — "Noise Hardware"; Gustavson (2005) — "Simplex Noise Demystified".

### `cpp/common/maps/TerrainSimplex.h` — Triangular Grid Terrain + Hydraulic Erosion

**Algorithms:**
- **Simplex grid indexing** — `simplexIndexBare()` / `simplexIndex()` map (x,y) to (ia,ib) triangular grid coordinates using the skew transform `a = y*2/√3`, `b = x - y/√3`. Triangle flip detected when `da+db > 1`.
- **Multi-octave fractal terrain** — `genTerrainNoise()` generates terrain by summing multiple octaves of noise at increasing frequency and decreasing amplitude (standard fBM).
- **Flow erosion** — `flow_errosion_step()` simulates water flow across the grid: water flows downhill, erodes ground, deposits sediment. Uses a local relaxation scheme.
- **Droplet erosion** — `droplet_step()` simulates individual water droplets moving downhill via steepest descent, carrying sediment. This is the **virtual droplet** or **particle erosion** method.
- **Rain & evaporation** — `rain_and_evaporation()` adds uniform water and removes it gradually.
- **DDA ray traversal** — `raster_line()` traverses a line across the triangular grid using a DDA (Digital Differential Analyzer) variant adapted for triangular cells.

**Math:** The triangular grid uses the standard 2D simplex lattice with basis vectors `e1 = (1, 0)`, `e2 = (0.5, √3/2)`. The skew transform maps Cartesian to barycentric-like coordinates.

**Literature:** Same as SimplexRuler.h; for droplet erosion see Beneš (2007) — "Hydraulic Erosion"; for flow erosion see Musgrave et al. (1989).

---

## 8. Grid & Ruler Systems (Coordinate Transforms, Interpolation, Ray Marching)

### `cpp/common/maps/SimplexRuler.h` — Triangular/Hexagonal Grid with Barycentric Interpolation & DDA Ray Marcher

**Algorithms:**
- **Barycentric interpolation** — `getValue()` maps (x,y) to triangle (ia,ib,s), fetches 3 vertex heights, and interpolates using barycentric weights `(da, db, 1-da-db)`. This is **linear finite element** interpolation on triangles — C0 continuous, exact for planar surfaces.
- **Analytic gradient** — `getDeriv()` computes the gradient of the linear interpolant analytically via `trinagleDeriv()`: `dF/dx = h_a - h_c`, `dF/dy = (-1/√3)(h_a - h_c) + (2/√3)(h_b - h_c)`. This is the constant-per-triangle gradient.
- **DDA ray marcher on triangular grid** — `rayStart()` / `rayStep()` implement a 3-axis DDA: the triangular grid has 3 edge families (a, b, c where c = a+b), and the marcher tracks which edge is crossed next by comparing `t_to_next_edge` along each axis. Returns `edgeKind` (0=a-edge, 1=c-edge, 2=b-edge). This is the **Amanatides-Woo DDA** (1987) generalized from square to triangular grids.
- **Horizon raytracing** — `rayHorizonts()` marches a ray and finds where terrain crosses a given height profile (ray from viewpoint at angle). Uses linear interpolation between ray steps to find exact intersection. This solves the **line-of-sight / visibility** problem on piecewise-linear terrain.
- **Hexagonal cell indexing** — `hexIndex()` extends simplex indexing to hexagonal cells (center + 6 triangle neighbors). Uses the offset-coordinates method: determines which of 6 triangles the point falls in, then maps to hex cell.

**Math:** Barycentric coordinates on triangles: any point P = α·A + β·B + γ·C where α+β+γ=1. The skew transform uses `a = (x - y/√3)·invStep`, `b = (y·2/√3)·invStep`. The 3 edge families arise because the triangular grid has 3 directions: horizontal (a-axis), 60° (b-axis), and 120° (c = a+b).

**Literature:** Amanatides & Woo (1987) — "A Fast Voxel Traversal Algorithm"; Heathfield & Fowkes (2017) — DDA on triangular grids; for barycentric interpolation see any FEM textbook (e.g., Zienkiewicz).

### `cpp/common/maps/SquareRuler.h` — Square Grid with Bicubic Hermite Spline Interpolation

**Algorithms:**
- **Bicubic Hermite spline interpolation** — `getValue_cubic()` uses a 4×4 stencil and `Spline_Hermite::val2D()` to evaluate a C¹-continuous bicubic surface. Derivatives at grid points are estimated by central differences. This is the **Catmull-Rom variant** of cubic Hermite splines (tangent = ½(f[i+1] - f[i-1])).
- **Analytic gradient** — `getDeriv()` returns `dF/dx` and `dF/dy` via `Spline_Hermite::dval2D()`.
- **Ray marching** — `rayStart()` / `rayStep()` are **empty stubs** (not implemented). `sampleLine()` works by repeated point evaluation.
- **Horizon raytracing** — `rayHorizonts()` is also an empty stub.

**Math:** Cubic Hermite spline: `H(t) = h00·p0 + h01·p1 + h10·m0 + h11·m1` where `h00 = 2t³-3t²+1`, `h01 = -2t³+3t²`, `h10 = t³-2t²+t`, `h11 = t³-t²`. The 2D version is the tensor product of 1D Hermite splines. Central-difference tangents give the Catmull-Rom spline.

**Literature:** Catmull & Rom (1974); Keys (1981) — "Cubic Convolution Interpolation"; for bicubic interpolation see Press et al. — Numerical Recipes §3.6.

### `cpp/common/maps/Ruler2DFast.h` — Fast Square Grid with Rasterization Helpers

**Algorithms:**
- **Sphere-cell overlap** — `getOverlapingTiles()` computes which grid cells overlap a given sphere (for spatial insertion of circular objects).
- **Bresenham line algorithm** — `insertSegment()` rasterizes a line segment into grid cells. This is the classic **Bresenham line algorithm** (1965) adapted for 2D grid insertion.
- **Scanline triangle rasterization** — `insertTriangle()` fills grid cells inside a triangle using scanline conversion (standard approach: find bounding box, then for each scanline compute left/right edges and fill between).

**Literature:** Bresenham (1965) — "Algorithm for Computer Control of a Digital Plotter"; for scanline triangle fill see Foley, van Dam et al. — Computer Graphics: Principles and Practice.

### `cpp/common/maps/GridIndex2D.h` — Base 2D Grid Arithmetic

**Algorithms:**
- **Index conversion** — `i2ip()` (linear → 2D), `ip2i()` (2D → linear) with `n.x` stride.
- **Periodic boundary conditions** — `wrap_index()` wraps coordinates using `wrap_index_fast()` (branchless modulo for power-of-2 sizes: `i & (n-1)`).
- **Clamped boundaries** — `clamp_index()` clamps to `[0, n-1]`.
- **Wrapped fetch** — `fetchWraped()` fetches a value with PBC wrapping.

**Math:** Power-of-2 modulo via bitmask: `i mod n = i & (n-1)` when n is power of 2. This is a standard optimization in grid codes.

### `cpp/common/maps/Map2D.h` — Minimal 2D Grid with Origin Offset

**Math:** Linear mapping `i = floor((x - x0) / step)` with origin offset `(x0, y0)` and step size. The inverse is `x = x0 + i·step`. This is the standard affine grid mapping.

### `cpp/common/maps/TileBuffer2D.h` — Fixed-Capacity 2D Tile Buffer

**Algorithm:** Stack-allocated, compile-time-sized 2D grid of object lists. Each cell stores up to M objects. Insertion is O(1) per cell. This is a **uniform grid spatial subdivision** with fixed-capacity buckets — simpler but less flexible than a hash grid. Similar to the approach in Bullet Physics's `btBroadphaseProxy`.

---

## 9. Hydraulics & Fluid Dynamics

### `cpp/common/maps/TerrainHydraulics.h` — 2D Water Flow, Rivers, Basin Filling

This is the **core hydraulics file** with multiple algorithmic approaches:

**Water Surface Leveling (Relaxation):**
- **Scanline relaxation** — `relaxWaterRasterX()` / `relaxWaterRasterY()` iterate along rows/columns, finding connected water blocks (where water depth > hmin) and leveling them to their average water surface. This is an **iterative relaxation** method (Jacobi-like) for solving the **shallow water equilibrium** equation: water seeks a flat surface within each connected basin. Alternating X and Y sweeps gives an **Alternating Direction Implicit (ADI)**-like convergence pattern.
- **Cell-pair relaxation** — `relaxWater2cells()` equalizes water between two adjacent cells: if ground height difference exceeds total water, all water flows to the lower cell; otherwise, water is split equally above the higher ground. This is a **local pairwise mass-conserving** relaxation step.
- **Hex-cell relaxation** — `relaxWaterHexCells()` applies pairwise relaxation to all 6 neighbors of a hex cell plus the cell itself, using the `relaxWater2cells()` primitive.
- **Sorted multi-cell relaxation** — `relaxWater(ip0)` is the most sophisticated variant: loads all neighbors + center cell, sorts them by ground height (bubble sort — O(n²) but n≤9), then finds the common water level by iteratively "filling" from lowest to highest cell. This is essentially a **local priority-flood** in miniature — it correctly handles the case where water should fill multiple cells to a common level. The algorithm: accumulate total excess water (wsum), then walk up the sorted heights subtracting the volume needed to raise each cell to the next height, until wsum is exhausted. Final level = current height + wsum/count.

**Math:** The relaxation solves for the equilibrium of the **shallow water / hydrostatic** equation: `∂h/∂t = 0` where `h = water_level` and water seeks a flat surface `∇h = 0` within connected depressions. The sorted multi-cell method is a discrete solution to the **depression filling** problem for a local neighborhood.

**River Tracing & Flow Accumulation:**
- **Flow accumulation** — `gatherRain(minSinkFlow)` computes flow accumulation by tracing each cell's steepest-descent path to a sink, then counting how many cells drain into each sink. Sinks with flow > threshold are river sources. This is the **D8 flow direction** method (O'Callaghan & Mark, 1984) combined with **flow accumulation**.
- **Droplet tracing** — `traceDroplet()` traces a single water droplet downhill via steepest descent, recording the path. This is the **particle tracing** approach to river path extraction.
- **River tree construction** — `trackRiverRecursive()` builds a river tree (tributary structure) by recursively following upstream contributors from a sink. Rivers are stored as `River` objects with `mouth` pointer (tree parent) and `path`/`flow` arrays.

**Basin Filling (Lakes):**
Three approaches are implemented:

1. **Bellman-Ford-like wave relaxation** — `basinFill_BellmanFord()` / `basinFill_BellmanFord_step()`: Iteratively relax spill levels across the entire grid. Each cell's spill level = max(ground height, min(neighbor spill levels)). Full-grid sweeps repeated until convergence. This is the **iterative depression filling** approach — equivalent to **Bellman-Ford shortest path** where "distance" = spill elevation and "edges" = grid adjacency. Complexity: O(N·iterations). No priority queue needed.

2. **Dijkstra-like priority-flood** — `basinFill_Dijkstra()`: Uses a priority queue (std::priority_queue) to process cells in order of ascending spill level. This is the **Priority-Flood** algorithm (Wang & Liu, 2006; Barnes et al., 2014) — the gold standard for depression filling. Complexity: O(N log N).

3. **Contour-based two-wave (no PQ)** — `basinFill_Contour_beginFlood()` / `floodStep()` / `beginDrain()` / `drainStep()`: A two-phase approach designed to avoid priority queues:
   - **Phase 1 (Flood):** Propagate a contour (wavefront) from seed points outward, raising water levels up to a level cap. Uses 1D contour arrays (double-buffered frontiers) — essentially a BFS with height constraints.
   - **Phase 2 (Drain):** If lower spill points are found on the boundary, propagate drainage back (monotonic lowering of water levels). This is the user's proposed **"back-drainage"** approach.
   - This trades O(N log N) priority queue for potentially multiple O(N) wave passes. GPU-friendly because it uses only flat arrays and contour buffers.

**Math:** Depression filling solves: `spill[i] = max(ground[i], min_{j∈N(i)} spill[j])` with boundary condition `spill[boundary] = ground[boundary]`. This is a **morphological grayscale reconstruction** (Soille 1999) or equivalently a **shortest path on a max-min semiring**.

**Literature:**
- O'Callaghan & Mark (1984) — D8 flow direction
- Wang & Liu (2006) — "An Efficient Method for Identifying and Filling Surface Depressions"
- Barnes et al. (2014) — "Priority-Flood: An Optimal Depression-Filling and Watershed-Labeling Algorithm"
- Soille (1999) — "Morphological Image Analysis"
- For relaxation methods: Press et al. — Numerical Recipes, Ch. 19 (Partial Differential Equations)

### `cpp/common/maps/Fluid2D.h` — Stam Stable Fluids Solver (Navier-Stokes)

**Algorithms:**
- **Stam's stable fluids** — `fluidStep_simplified()` implements the **Jos Stam stable fluid** method (1999): advection → diffusion → pressure projection. The method is "stable" because it uses **semi-Lagrangian advection** (backtrace + interpolate) which is unconditionally stable for any time step.
- **Semi-Lagrangian advection** — `advect()`: For each grid cell, trace backward along velocity field to find origin point, then bilinearly interpolate the quantity at that point. This is Stam's key insight — unconditionally stable advection.
- **Viscous diffusion** — `diffuse()`: Solves the heat equation `∂u/∂t = ν∇²u` via **Gauss-Seidel relaxation** (iterative). `ndiffuse` iterations control accuracy.
- **Pressure projection** — `pressureBlur()` / `diverg()`: Computes velocity divergence, solves **Poisson equation** `∇²p = ∇·v` via Gauss-Seidel relaxation, then subtracts pressure gradient to make velocity divergence-free. This enforces **incompressibility** (∇·v = 0).
- **Bilinear interpolation** — `interpBilinear()` for semi-Lagrangian backtrace.
- **Boundary conditions** — Four modes: `boundary_zero` (Dirichlet), `boundary_reflect` (no-slip), `boundary_absorb` (open), `boundary_periodic` (PBC).

**Math:** Solves the **incompressible Navier-Stokes** equations: `∂v/∂t + (v·∇)v = -∇p/ρ + ν∇²v`, `∇·v = 0`. The projection step uses the **Helmholtz-Hodge decomposition**: any vector field = curl-free + divergence-free; subtract the curl-free part. The Poisson solver uses Gauss-Seidel (slow convergence, O(N·iterations), but simple and cache-friendly).

**Literature:** Stam (1999) — "Stable Fluids"; Stam (2003) — "Real-Time Fluid Dynamics for Games" (GDC); for Gauss-Seidel see Press et al. — NR §19.5; for Helmholtz-Hodge see Chorin (1968).

### `cpp/common/maps/TerrainSimplex.h` — (see §7 above for erosion algorithms)

---

## 10. Pathfinding

### `cpp/common/maps/PathFinder.h` — Multi-Source Dijkstra with Asymmetric Height Cost

**Algorithms:**
- **Multi-source Dijkstra** — `path_step()` propagates a wavefront (contour) from multiple source centers simultaneously. Uses double-buffered 1D contour arrays (`contour1` / `contour2`) as the frontier — no priority queue. Each step: for every cell in the old frontier, relax all neighbors. This is **Dijkstra without a PQ** — essentially **Bellman-Ford on a grid** where the frontier is maintained as a list. Correct because grid edges have non-negative weights. The cost function is: `cost = neighbor_distance + heightCost(Δh) + terrain_cost`.
- **Asymmetric height cost** — `heightCost(dh) = ch2·dh² + chplus·dh` (uphill) or `ch2·dh² - chminus·dh` (downhill). The quadratic term penalizes steep slopes; the asymmetric linear term makes uphill more expensive than downhill. This models **vehicle/foot movement energy** on terrain.
- **Watershed boundary detection** — `findConnections()` scans all cell pairs across basin boundaries (where `toBasin[i] ≠ toBasin[j]`) and finds the lowest-cost pass between each pair of basins. Uses a symmetric hash map (`pass`) to store the best crossing point for each basin pair. This is essentially finding **watershed divides / passes** (saddle points between drainage basins).
- **Path backtracking** — `track()` reconstructs the path from endpoint to source by following `toTile[]` pointers (parent pointers). Standard Dijkstra backtracking.
- **Multi-source basin labeling** — `toBasin[]` stores which source each cell belongs to (Voronoi-like partition by travel cost). This is a **weighted Voronoi diagram** (multiplicatively weighted / cost-distance Voronoi).

**Math:** Dijkstra's algorithm on a graph G=(V,E) with non-negative weights. The contour-based variant is equivalent to **label-setting shortest path** where the frontier is processed in waves. The height cost function is a piecewise quadratic: `c(h) = ch2·h² + max(0, chplus·h) + max(0, -chminus·h)`. The watershed boundary detection finds edges of the **shortest-path Voronoi diagram**.

**Literature:** Dijkstra (1959); for multi-source Dijkstra see Helsgaun (2009); for cost-distance Voronoi see Okabe et al. (2000) — "Spatial Tessellations"; for watershed analysis see Beucher & Lantuejoul (1979).

**Note:** A* is **not** implemented. The current approach is Dijkstra (uniform-cost search). A* would require a heuristic (e.g., Euclidean distance to goal), which is straightforward to add.

---

## 11. Roads & Logistics

### `cpp/apps/LandCraft/Roads.h` — Hex Grid Road Construction & Vehicle Movement

**Algorithms:**
- **Hex grid line drawing** — `pushStright()` rasterizes a line on a hexagonal grid. Uses the algorithm from Amit Patel's hex grid reference (redblobgames.com): handles the 6 hex directions with error accumulation similar to Bresenham. The hex grid uses axial coordinates (ia, ib).
- **Road representation** — `Road` stores an array of `RoadTile{ia, ib, height}` — the hex cells the road passes through, with terrain height at each point.
- **Vehicle movement** — `RoadVehicle` moves along the road with speed modified by slope: `v = v_max · f(slope)`. Bidirectional travel supported.

**Literature:** Patel (2013) — redblobgames.com hex grid guide; Amitp (1997) — "Hexagonal Grid LOS".

### `cpp/common/dynamics/CommodityNetwork.h` — Commodity Economy Simulation

**Algorithms:**
- **Supply/demand price dynamics** — `CommodityState::updatePrice()` adjusts price toward equilibrium based on surplus (supply - demand). Uses exponential relaxation: `price += (target - price) · rate · dt`. Target price = `normal_price · (1 - 0.5·clamp(surplus/reserve, -1, 1))`. This is a simple **linear price adjustment model** (Walrasian auctioneer).
- **Production planning** — `Factory::produce()` converts input commodities to output commodities using a `Technology` recipe (consumes/produces maps). Production limited by available inputs (`maxTech()`) and factory capacity.
- **Trade route evaluation** — `Road::evalTradeStats()` / `optTransfer()` find the most profitable commodity to transport between two cities, considering price differential and transport capacity (volume + weight constraints). This is a **greedy knapsack-like** optimization per route.
- **Vehicle logistics** — `Car::tryDepartWithCargo()` decides whether to load cargo and depart based on profit vs journey cost. `tryTerminal()` handles arrival/departure at road endpoints. This is a **reactive agent model** — no global optimization, just local greedy decisions.

**Math:** The price model is a first-order ODE: `dp/dt = k·(p* - p)` where `p*` is the target price. The production function is a **Leontief production function** (fixed-proportion inputs): `output = min(input_i / requirement_i)`. The trade optimization is a variant of the **transportation problem** (linear programming) solved greedily per route.

**Literature:** For Walrasian price adjustment see Mas-Colell et al. — Microeconomic Theory; for Leontief production functions see Leontief (1941); for the transportation problem see Hitchcock (1941).

---

## 12. Spatial Data Structures & Collision Detection

### `cpp/common/maps/HashMap2D.h` — 2D Spatial Hash Map with Open Addressing

**Algorithms:**
- **Spatial hashing** — Maps (x,y) to a 1D bucket key `(iy << 16) + ix` using 16-bit cell indices with `MAP_OFFSET = 0x7FFF` for signed coordinate support. Cell size = `step`. This is a **uniform grid spatial hash** — the standard approach for broad-phase collision in particle systems.
- **Open addressing** — Inherits from `HashMap<OBJECT>` which uses **open addressing with linear probing**: on collision, scan forward `(i+1) & mask` until a free slot is found. The hash function is **Knuth's multiplicative method**: `hash = (key · 2654435761) >> 16`.
- **Bucket counting** — Each bucket stores a count `n` of objects hashing to it, enabling efficient `find()` that stops after checking all objects in the bucket.
- **Rectangular query** — `getObjectsInRect()` iterates over all cells in a bounding rectangle and collects objects from each.

**Math:** Knuth's multiplicative hash: `h(k) = (k · A) mod 2^w` where `A = 2654435761 ≈ 2^32 / φ` (golden ratio). This produces a good distribution because φ is irrational. Open addressing with linear probing has O(1) average case but O(N) worst case (clustering).

**Literature:** Knuth (1973) — The Art of Computer Programming Vol. 3 §6.4; for spatial hashing see Teschner et al. (2003) — "Optimized Spatial Hashing for Collision Detection".

### `cpp/common/dataStructures/HashMap_temp.h` — Base Hash Map with Hash Function Comparison

**Algorithms:**
- **Hash function benchmarking** — The comments document a systematic comparison of hash functions: FNV (`2166136261 ^ i * 16777619` — "VERY BAD"), Knuth multiplicative (`i * 2654435761 >> 16` — "GOOD"), Wang hash, multiply-shift variants. **Knuth's method won** for map sizes 2^16.
- **Open addressing with linear probing** — `findFreePlace()` scans forward from hash position. `find()` scans forward counting down `n` (objects in this bucket). `resize()` doubles capacity when load factor > 50%.
- **Bucket-based object counting** — Each hash bucket stores `n` = number of objects that hash to it, so `find()` knows when to stop scanning.

**Literature:** Knuth (1973) — TAOCP Vol. 3 §6.4, Table on hash functions; Pagh & Pagh (2008) — for theoretical analysis of linear probing.

### `cpp/common/maps/kBoxes.h` — K-Means-Inspired Spatial Partitioning for Broad-Phase Collision

**Algorithms:**
- **K-means clustering for collision** — `KPivots` class: picks K random pivot points from N bodies, assigns each body to the nearest pivot (by Euclidean distance), then optionally updates pivots to the center-of-gravity (COG) of their cluster. This is **Lloyd's algorithm** (k-means) applied to collision detection — the idea is to group N bodies into K ≈ √N bounding boxes.
- **Pivot repulsion** — `repelPivots()` pushes pivots apart if they're closer than `rmin`, ensuring spatial separation. This is a simple **force-based spreading** to avoid degenerate clusters.
- **Hierarchical k-pivot** — `HierarchicalKpivot` recursively partitions clusters that have too many bodies, creating a tree. This is a **flat-to-hierarchical** extension — essentially a **balanced k-d tree** built top-down with k-means splits.
- **Bounding box partitioning** — `KBoxes` class: instead of point-based clustering, uses **AABB (Axis-Aligned Bounding Box)** growth cost. `insertCost()` measures the cost of adding a body to a box (distance between centers, or volume increase, or surface area increase — several variants commented). The best variant uses center-to-center distance.
- **Sweep-and-Prune integration** — `KBoxes` can optionally use SAP along the x-axis: branches are sorted by x-interval, and within each branch bodies are sorted by y-interval. This combines **uniform grid** (the K boxes) with **sort-and-sweep** for better cache coherence.
- **Branch dissolution & rebuilding** — `update()` dissolves branches with high cost (volume + count > threshold) and re-creates them from freed bodies. This handles dynamic scenes where objects move.
- **Collision detection** — `collideSelf()` tests all K² branch-box pairs for overlap, then for overlapping branches tests individual body pairs. `collideBranchesNew()` pre-filters bodies in one branch that overlap the other branch's box before pairwise testing.

**Math:** K-means minimizes the within-cluster sum of squares (WCSS): `min Σ ||x_i - μ_{c(i)}||²`. The AABB cost function is a heuristic; the surface area heuristic (SAH) is standard in ray tracing (MacDonald & Booth, 1990). The SAP complexity is O(N + K) per axis after sorting.

**Literature:** Lloyd (1957/1982) — "Least Squares Quantization in PCM"; MacDonald & Booth (1990) — SAH for ray tracing; Catto (2009) — "Dynamic AABB Tree" (Box2D); for SAP see Cohen et al. (1995) — "I-COLLIDE".

### `cpp/common/engine/broadPhaseCollision.h` — Uniform Grid Hash + Sweep-and-Prune

**Algorithms:**
- **Uniform grid hash** — `BroadSpaceMapHash`: uses `CubeGridRuler` (3D uniform grid) + `std::unordered_multimap<int,int>` to map cell indices to object indices. Supports insertion of spheres, boxes, lines, and triangles by computing all overlapping grid cells. This is the **uniform grid** approach — simplest spatial subdivision.
- **Sweep-and-Prune (SAP)** — `SAPbuf`: stores objects as intervals `(min, max)` along multiple projection directions. Sorts intervals, then for each object scans forward until `next.min > current.max` (early exit). This is the classic **1D Sweep-and-Prune** (a.k.a. **sort-and-sweep**). Multi-axis SAP uses multiple sweeps for better culling.
- **Cross-set SAP** — `collideCrossObjects()` / `collideCrossSAP_Objects()` handle collision between two different object sets (e.g., player vs environment).
- **Map-based SAP** — `SweepAndPrune`: uses `std::map<double, AOO>` for sorted sweep with `lower_bound` / `upper_bound` range queries. This is a **balanced BST SAP** — O(N log N) sort, O(k + log N) query.

**Math:** SAP exploits the fact that two AABBs can overlap only if their intervals overlap on **all** axes. By sorting along one axis, we can skip pairs that don't overlap on that axis. Expected complexity: O(N + k) where k = number of overlapping pairs, for well-distributed scenes.

**Literature:** Cohen et al. (1995) — "I-COLLIDE: An Interactive and Exact Collision Detection System"; Catto (2009) — Box2D broadphase; for uniform grid see Samet (1989) — "Applications of Spatial Data Structures".

### `cpp/common/maps/NBodyWorld2D.h` — N-Body Particle Simulation with Spatial Hash

**Algorithms:**
- **Spatial hash neighbor finding** — Uses `HashMap2D<Particle2D>` to find nearby particles. Only particles in the same or adjacent hash cells interact. This reduces from O(N²) brute force to O(N) for short-range forces.
- **Lennard-Jones-like force** — `pairwiseForce()`: `F = (1/(r²+ε) + q·q - 0.1) · (r_max - r²)²`. This is a **soft-core Lennard-Jones** variant: short-range repulsion (1/r² term) + charge interaction + smooth cutoff (quadratic ramp to zero at r_max). The `(r_max - r²)²` cutoff is C¹ continuous.
- **String (spring) force** — `stringForce()`: linear spring `F = k·(b - a)`.
- **Active cell tracking** — Only cells containing particles that moved are re-evaluated. `activeCells` and `activeCellsNeighbors` track which hash cells need force computation. This is an **incremental update** optimization.
- **Damped Verlet integration** — `simulationStep()`: `v = v·damp + F·dt`, `x += v·dt`. The damping factor `(1 - damping·dt)` provides velocity decay. This is **explicit Euler with damping** (not true Verlet, but similar spirit).

**Math:** The Lennard-Jones potential: `V(r) = 4ε[(σ/r)^12 - (σ/r)^6]`. The code uses a modified version with soft core (avoiding singularity at r=0) and polynomial cutoff. The spatial hash gives O(N) complexity for short-range forces with fixed interaction radius.

**Literature:** Lennard-Jones (1924); for spatial hash in MD see Grest et al. (1981); Plimpton (1995) — "Fast Parallel Algorithms for Short-Range MD".

### `cpp/common/maps/TileBuffer2D.h` — (see §8 above)

---

## 13. Spline & Interpolation Library

### `cpp/common/math/spline_hermite.h` — Cubic Hermite Spline Basis (1D/2D/3D)

**Algorithms:**
- **Cubic Hermite basis functions** — `basis(t)` computes the 4 basis functions: `h00 = 2t³-3t²+1`, `h01 = -2t³+3t²`, `h10 = t³-2t²+t`, `h11 = t³-t²`. These are the standard **cubic Hermite basis polynomials**.
- **1D evaluation** — `val(t, y0, y1, dy0, dy1)` evaluates the spline given two endpoints and their tangents.
- **Analytic derivatives** — `dval()` and `ddval()` compute first and second derivatives analytically.
- **2D bicubic** — `val2D()` applies the 1D spline along x then y (tensor product). `dval2D()` computes both partial derivatives.
- **Optimized sampler** — `Sampler<T>` precomputes coefficients for repeated evaluation at nearby points (precomputes `p2`, `p3` polynomial coefficients).
- **3D curve interpolation** — `curve_point()` / `curve_tangent()` / `curve_accel()` evaluate position, velocity, and acceleration along a 3D parametric Hermite curve.

**Math:** The cubic Hermite spline is the unique C¹-continuous cubic polynomial matching two endpoint values and tangents. With central-difference tangents, it becomes the **Catmull-Rom spline**. The 2D tensor product gives a C¹ bicubic surface.

**Literature:** Hermite (1878); for Catmull-Rom see Catmull & Rom (1974); Keys (1981) — cubic convolution for interpolation.

---

## 14. Tactical Combat

### `cpp/apps/LandTactics/LTUnit.h` — Individual Combat Unit

**Algorithms:**
- **Rigid body dynamics** — Inherits from `RigidBody2D` (2D point mass with velocity, force accumulator). Standard Newtonian mechanics: `F = ma`, `v += F·dt/m`, `x += v·dt`.
- **Weapon firing** — `fireGun()` handles projectile launch with ballistic parameters.
- **Damage model** — `getShot()` applies damage based on projectile characteristics and armor.

### `cpp/apps/LandTactics/LTSquad.h` — Squad-Level Behavior

**Algorithms:**
- **Squad coordination** — `LTSquad` manages a group of `LTUnit` objects with shared goals and targets. Squad-level decisions (move, fire) propagate to individual units.
- **Suppression model** — Units accumulate suppression from incoming fire, reducing combat effectiveness. This models **morale/stress** effects.

### `cpp/apps/LandTactics/LTSurroundings.h` — Local Terrain Evaluation & Position Optimization

**Algorithms:**
- **Position fitness evaluation** — `unitPosFittness()` computes a scalar fitness score for a unit at a given position based on: cover from nearby objects (buildings, terrain), overlap with friendly units (spacing), and optional constraints. This is a **weighted sum utility function**.
- **Local position optimization** — `tryFindBetterPlace()` searches for a better position in the neighborhood of the current position. This is a **local search / hill climbing** approach to tactical positioning.

**Math:** The fitness function is a linear combination: `f = w_cover · cover + w_spacing · spacing + w_constraint · constraint`. The local search is a greedy ascent/descent on this scalar field.

### `cpp/common/CombatModels/AirCombatModel.h` — Aerial Combat Physics

**Algorithms:**
- **Aerodynamic force model** — Drag: `F_d = C_d · (ρ/2) · v² · S`, Lift: `F_l = C_l · (ρ/2) · v² · S`. Standard aerodynamic equations.
- **Performance envelope** — `maxSpeed_simple()`: solves for speed where drag = thrust. `trunRate_simple()`: computes max sustained turn rate from lift limit. `climbRate_simple()`: computes max climb rate from excess power.
- **Energy management** — Models kinetic vs potential energy trade-offs (E-M theory).

**Math:** The drag equation `F_d = ½ρv²C_dS` and lift equation `F_l = ½ρv²C_lS` are the standard aerodynamic force equations. Maximum level speed occurs when `T = D` (thrust = drag). Sustained turn rate is limited by `L = W` (lift = weight) and `T = D` (no energy loss). These are the **performance equations** from aeronautical engineering.

**Literature:** Anderson (2016) — "Aircraft Performance and Design"; Shaw (1985) — "Fighter Combat: Tactics and Maneuvering".

---

## 15. Economy

### `cpp/apps/LandCraft/Economy.h` — Simple Resource/Technology/Factory Model

Simplified version of the commodity network. Defines `Commodity`, `Technology` (input→output recipe), `Factory` (production unit).

### `cpp/common/dynamics/CommodityNetwork.h` — (see §11 above)

---

## 16. Scripting

### `cpp/apps/LandCraft/LandCraftLua.h` — Lua API Bindings

Thin wrappers around `LandCraftLib.h` C API. Exposes terrain generation, water relaxation, river finding, road building, vehicle management, economy, and pathfinder functions to Lua. Uses `lua_pushcclosure` for function registration.

---

## 17. Python GPU Algorithms

### `python/terrain_ocl/terrain.py` — GPU Terrain Solver Host

**Algorithms:**
- **GPU tile solver** — `GPUTerrainSolver`: wraps OpenCL kernels for parallel terrain solving. Uses `pyopencl` for GPU dispatch.
- **Dijkstra reference implementation** — `global_dijkstra()`: CPU reference using `heapq` (binary heap priority queue). Standard Dijkstra with `O((V+E) log V)`.
- **Iterative relaxation (NumPy vectorized)** — `solve_relaxation_numpy()`: Solves the same problem as Dijkstra but using **iterative array-wide relaxation** (Bellman-Ford style) vectorized with NumPy. Repeatedly applies `cost[i] = min(cost[i], cost[neighbor] + edge_cost)` until convergence. This is the **Bellman-Ford** algorithm vectorized over the grid — O(N·iterations) but each iteration is a fast NumPy array operation.
- **Value noise / fBM** — `value_noise_2d()` / `fbm_value_noise()`: Generate fractal terrain using value noise (smoothstep-interolated random values at integer grid points) summed over multiple octaves. This is **fBm (fractional Brownian motion)** using value noise as the base.
- **Hash-based pseudo-random** — `hash_u32()`: Wang hash variant for deterministic per-cell randomness.
- **Hierarchical gate finding** — `compute_gates_simple()` / `compute_gates_diag()`: Find border crossings (gates) between tiles in a tiled terrain decomposition. Gates store the minimum-cost crossing point between adjacent tiles. This enables **hierarchical pathfinding** (HPA*) — pathfind at tile level first, then refine within tiles.
- **Tile graph shortest path** — `tile_graph_shortest()`: Dijkstra on the tile-level graph using gates as edges.
- **GPU erosion accumulator** — `GPUErosionAccumulator`: OpenCL-based erosion simulation.
- **Shadertoy-style erosion** — `GPUShadertoyErosion`: Port of Shadertoy erosion shaders to OpenCL.

**Math:** Value noise: `noise(x) = smoothstep_interp(hash(floor(x)), hash(floor(x)+1), frac(x))`. fBm: `Σ octave_i = noise(2^i · x) · gain^i`. The relaxation method is the discrete form of the **eikonal equation** `|∇T| = 1/f` solved iteratively.

**Literature:** For HPA* see Botea et al. (2004) — "Near-Optimal Hierarchical Pathfinding"; for value noise see Ebert et al. (2003) — "Texturing & Modeling: A Procedural Approach"; for the eikonal equation see Sethian (1996) — "Level Set Methods".

### `python/LandCraft/landcraft.py` — ctypes Binding

Python ctypes wrapper around the `LandCraftLib` C API. Provides Python access to terrain generation, hydraulic simulation, and pathfinding functions compiled from C++.

---

## 18. OpenCL Kernels (Detailed)

### `python/terrain_ocl/terrain.cl`

| Kernel | Algorithm | Math/Physics |
|---|---|---|
| `solve_tiles` | **Local relaxation on tiles** — single-buffer, register-sync water height leveling within square tiles. Each thread block processes one tile, synchronizing via registers. | Solves the same hydrostatic equilibrium as `relaxWaterRasterX/Y()` in C++, but on GPU. |
| `calc_flow` | **Steepest descent flow direction** — for each pixel, find the lowest neighbor and store it as the flow target. Also initializes basin IDs. | D8 flow direction (O'Callaghan & Mark, 1984). Each pixel → one downstream neighbor. |
| `propagate_basins` | **Pointer jumping for basin ID propagation** — iteratively `basin[i] = basin[flow[i]]` until convergence. This is the **pointer jumping** (a.k.a. **recursive doubling**) technique from parallel algorithms. | Parallel union-find via pointer jumping. O(log N) iterations for chains of length N. Equivalent to **disjoint set union** with path compression. |
| `generate_noise` | **fBm value noise** — multi-octave value noise with smoothstep interpolation. | `noise(x) = Σ octave_i = value_noise(2^i · x) · gain^i` |
| `buffer_a` | **Shadertoy-style erosion pass** — simulates deposition/accumulation of material based on local gradient and noise input. | Morphological erosion/deposition from Shadertoy community shaders. |
| `buffer_b` | **Heightmap post-process** — normalizes and applies color/height transforms to the accumulated erosion buffer. | — |
| `render_map` | **Heightmap → RGBA** — maps terrain height to color with shading (gradient-based). | Standard terrain color mapping with hillshading. |

**Literature:** For pointer jumping see JáJá (1992) — "An Introduction to Parallel Algorithms"; for D8 on GPU see Wei et al. (2018) — "Parallel flow accumulation on GPU".

---

# Part III — Cross-Reference

## 19. Cross-Language Algorithm Map

| Algorithm | C++ | Python | JS/WebGPU | Docs |
|---|---|---|---|---|
| **fBm terrain noise** | `bisecNoise()` (Grid2DAlgs), `genTerrainNoise()` (TerrainSimplex), `simplexNoise2D()` (Noise.h) | `fbm_value_noise()` (terrain.py), `generate_noise` kernel (terrain.cl) | `generators.js`, `noise-lib.js` | TerrainHydraulics.md |
| **Bicubic Hermite interpolation** | `Spline_Hermite::val2D()` (spline_hermite.h), `SquareRuler::getValue_cubic()` | — | — | TerrainCubic.md |
| **Barycentric (triangle) interpolation** | `SimplexRuler::getValue()` | — | — | — |
| **DDA ray marching** | `SimplexRuler::rayStart/rayStep` (triangular), `SquareRuler` (stub) | — | — | — |
| **Horizon / visibility raytracing** | `SimplexRuler::rayHorizonts()` | — | — | — |
| **Stam stable fluids (Navier-Stokes)** | `Fluid2D::fluidStep_simplified()` | — | — | — |
| **Semi-Lagrangian advection** | `Fluid2D::advect()` | — | — | — |
| **Gauss-Seidel Poisson solver** | `Fluid2D::pressureBlur()` | — | — | — |
| **Water surface relaxation (hydrostatic)** | `HydraulicGrid2D::relaxWater*()` | — | — | BasinFilling.md, TerrainHydraulics.md |
| **Depression filling — Bellman-Ford** | `basinFill_BellmanFord()` | `solve_relaxation_numpy()` | — | BasinFilling.md |
| **Depression filling — Priority-Flood (Dijkstra)** | `basinFill_Dijkstra()` | `global_dijkstra()` | — | BasinFilling.md |
| **Depression filling — Contour two-wave** | `basinFill_Contour_*()` | — | — | BasinFilling.md |
| **D8 flow direction** | `gatherRain()`, `traceDroplet()` | `calc_flow` kernel | — | TerrainHydraulics.md |
| **Flow accumulation** | `gatherRain()` | `calc_flow` + `propagate_basins` | — | TerrainHydraulics.md |
| **Pointer jumping (basin ID)** | — | `propagate_basins` kernel | — | — |
| **Droplet erosion** | `droplet_step()` (TerrainHydraulics, TerrainSimplex) | `GPUShadertoyErosion` | — | TerrainHydraulics.md |
| **Flow erosion** | `flow_errosion_step()` (TerrainSimplex) | `buffer_a` kernel | — | TerrainHydraulics.md |
| **Multi-source Dijkstra (pathfinding)** | `PathFinder::path_step()` | `global_dijkstra()` | — | PathFinder.md |
| **Bellman-Ford (vectorized relaxation)** | `basinFill_BellmanFord_step()` | `solve_relaxation_numpy()` | — | BasinFilling.md |
| **Watershed boundary / pass detection** | `PathFinder::findConnections()` | — | — | PathFinder.md |
| **Cost-distance Voronoi** | `PathFinder` (`toBasin[]`) | — | — | PathFinder.md |
| **Hex grid line drawing** | `RoadBuilder::pushStright()` | — | — | Roads.md |
| **Bresenham line** | `Ruler2DFast::insertSegment()` | — | — | — |
| **Scanline triangle fill** | `Ruler2DFast::insertTriangle()` | — | — | — |
| **Spatial hash (open addressing)** | `HashMap2D` / `HashMap_temp.h` | — | — | — |
| **K-means spatial partitioning** | `KPivots` / `KBoxes` | — | — | collision-detection.md |
| **Hierarchical k-pivot (tree)** | `HierarchicalKpivot` | — | — | — |
| **Sweep-and-Prune (1D sort-and-sweep)** | `SAPbuf`, `SweepAndPrune` | — | — | collision-detection.md |
| **Uniform grid hash (3D)** | `BroadSpaceMapHash` | — | — | collision-detection.md |
| **N-body with spatial hash** | `NBodyWorld` | — | — | — |
| **Lennard-Jones-like force** | `pairwiseForce()` (NBodyWorld2D) | — | — | — |
| **Supply/demand price dynamics** | `CommodityState::updatePrice()` | — | — | Economy.md |
| **Leontief production function** | `Factory::produce()` | — | — | Economy.md |
| **Greedy trade optimization** | `Road::optTransfer()` | — | — | — |
| **Aerodynamic performance** | `CombatAirCraft::maxSpeed/turnRate/climbRate` | — | — | AirCombatModel.md |
| **Value noise (smoothstep interp)** | (via `Noise.h` simplex) | `value_noise_2d()` | `noise-lib.js` | — |
| **Hash function (Knuth multiplicative)** | `HashMap_temp.h::hashFunc()` | `hash_u32()` | — | — |

---

## 20. Algorithm & Physics Reference — What Is Where

### If you are looking for...

| Problem | Where to look | Algorithm used |
|---|---|---|
| **A* pathfinding** | Not implemented. `PathFinder.h` uses multi-source Dijkstra (no heuristic). | Dijkstra (wavefront) |
| **Dijkstra shortest path** | `PathFinder.h` (C++), `terrain.py::global_dijkstra()` (Python) | Multi-source Dijkstra with contour buffers (no PQ) |
| **Bellman-Ford / iterative relaxation** | `TerrainHydraulics.h::basinFill_BellmanFord()`, `terrain.py::solve_relaxation_numpy()` | Full-grid relaxation sweeps |
| **Depression filling / basin filling** | `TerrainHydraulics.h` (3 variants: Bellman-Ford, Dijkstra/PQ, Contour two-wave) | Priority-Flood, iterative relaxation, BFS + back-drainage |
| **Flow direction (D8)** | `TerrainHydraulics.h::gatherRain()`, `terrain.cl::calc_flow` | Steepest descent to lowest neighbor |
| **Flow accumulation** | `TerrainHydraulics.h::gatherRain()` | Count upstream contributors per sink |
| **River tracing** | `TerrainHydraulics.h::trackRiverRecursive()` | Recursive upstream traversal from sink |
| **Watershed / basin partition** | `PathFinder.h::toBasin[]` | Multi-source Dijkstra labels = cost-distance Voronoi |
| **Watershed boundary / passes** | `PathFinder.h::findConnections()` | Scan all cross-basin edges, keep minimum cost |
| **Navier-Stokes (2D incompressible)** | `Fluid2D.h` | Stam stable fluids: semi-Lagrangian advection + Gauss-Seidel Poisson |
| **Shallow water equilibrium** | `TerrainHydraulics.h::relaxWater*()` | Iterative pairwise/scanline relaxation |
| **Hydraulic erosion (droplet)** | `TerrainHydraulics.h::droplet_step()`, `TerrainSimplex.h::droplet_step()` | Virtual droplet: steepest descent + sediment carry/deposit |
| **Hydraulic erosion (flow)** | `TerrainSimplex.h::flow_errosion_step()` | Grid-based flow erosion with sediment transport |
| **Cubic Hermite / Catmull-Rom spline** | `spline_hermite.h` | Standard cubic Hermite basis with central-difference tangents |
| **Bicubic interpolation (2D)** | `SquareRuler.h::getValue_cubic()`, `spline_hermite.h::val2D()` | Tensor product cubic Hermite |
| **Barycentric interpolation (triangles)** | `SimplexRuler.h::getValue()` | Linear barycentric weights on triangles |
| **DDA grid traversal (triangular)** | `SimplexRuler.h::rayStart/rayStep` | 3-axis DDA generalized to triangular grid |
| **DDA grid traversal (square)** | `Ruler2DFast.h` (Bresenham), `SquareRuler.h` (stub) | Bresenham line, DDA stub |
| **Line-of-sight / horizon tracing** | `SimplexRuler.h::rayHorizonts()` | DDA ray march + linear interpolation of terrain crossing |
| **Fractal terrain (midpoint displacement)** | `Grid2DAlgs.h::bisecNoise()` | Recursive bisection with random displacement |
| **Fractal terrain (fBm value noise)** | `Noise.h`, `terrain.py::fbm_value_noise()`, `generators.js` | Multi-octave value noise with smoothstep |
| **Simplex noise** | `Noise.h::simplexNoise2D()` | Perlin simplex noise (2001) |
| **Spatial hashing** | `HashMap2D.h`, `HashMap_temp.h` | Open addressing + linear probing + Knuth hash |
| **K-means clustering** | `kBoxes.h::KPivots` | Lloyd's algorithm with random init + optional COG update |
| **Hierarchical spatial partitioning** | `kBoxes.h::HierarchicalKpivot` | Recursive k-means split |
| **Sweep-and-Prune** | `broadPhaseCollision.h::SAPbuf`, `SweepAndPrune` | 1D sort + interval overlap with early exit |
| **Uniform grid (3D)** | `broadPhaseCollision.h::BroadSpaceMapHash` | Grid cell → multimap |
| **N-body (short-range)** | `NBodyWorld2D.h` | Spatial hash + Lennard-Jones-like + active cell tracking |
| **Hex grid line drawing** | `Roads.h::pushStright()` | Hex Bresenham (redblobgames variant) |
| **Scanline triangle rasterization** | `Ruler2DFast.h::insertTriangle()` | Bounding box + scanline fill |
| **Price dynamics (supply/demand)** | `CommodityNetwork.h::updatePrice()` | Exponential relaxation toward equilibrium |
| **Production function** | `CommodityNetwork.h::Factory::produce()` | Leontief (fixed-proportion) production |
| **Trade optimization** | `CommodityNetwork.h::Road::optTransfer()` | Greedy per-route, capacity-constrained |
| **Aerodynamic performance** | `AirCombatModel.h` | Drag/lift equations, energy management |
| **Pointer jumping (parallel union-find)** | `terrain.cl::propagate_basins` | `B[i] = B[Flow[i]]` iterated to fixpoint |
| **Voronoi / Delaunay** | Not explicitly implemented. `PathFinder::toBasin` gives cost-distance Voronoi. `KPivots` does k-means (Voronoi-like). No Delaunay triangulation. | — |
| **Linear programming** | Not implemented. Trade optimization is greedy (not LP). | — |

---

## 21. Quick Reference — Most Important Files

| Need | Start Here |
|---|---|
| World model / orchestration | `cpp/apps/LandCraft/LandCraftWorld.h` |
| Main game loop / rendering | `cpp/apps/LandCraft/LandCraft_main.cpp` |
| 2D water flow, rivers, erosion | `cpp/common/maps/TerrainHydraulics.h` |
| Pathfinding on terrain | `cpp/common/maps/PathFinder.h` |
| Road & vehicle movement | `cpp/apps/LandCraft/Roads.h` |
| Economy (commodities/factories/cities) | `cpp/common/dynamics/CommodityNetwork.h` |
| 2D tactical unit combat | `cpp/apps/LandTactics/LTWorld.h`, `LTUnit.h`, `LTSquad.h` |
| Hexagonal grid math | `cpp/common/maps/SimplexRuler.h` |
| Bicubic Hermite terrain | `cpp/common/maps/SquareRuler.h`, `spline_hermite.h` |
| Spatial collision | `cpp/common/maps/kBoxes.h`, `HashMap2D.h`, `broadPhaseCollision.h` |
| OpenCL terrain kernels | `python/terrain_ocl/terrain.cl` |
| WebGPU prototype | `js/LandCraft_web/main.js`, `gpu-core.js`, `renderers.js` |

---

## 22. Build / Extraction Notes

### 22.1 What is reusable as-is

- `cpp/common/maps/*` and `cpp/common/math/spline_hermite.h` are self-contained 2D grid utilities.
- `cpp/common/maps/TerrainHydraulics.h` + `PathFinder.h` form the core terrain/hydraulics/pathfinding stack.
- `cpp/apps/LandCraft/LandCraftWorld.h`, `Roads.h`, `Economy.h` and `cpp/common/dynamics/CommodityNetwork.h` are the economy/logistics layers.
- `cpp/apps/LandTactics/*` provides the combat prototype and uses the same map/hydraulics headers.

### 22.2 Coupling to remove / refactor for a standalone repo

- Vector math: `Vec2.h`, `Vec3.h`, `fastmath.h`, `geom2D.h`/`geom3D.h` must be extracted or replaced.
- SDL2/OpenGL UI: `AppSDL2OGL`, `Draw2D`, `Plot2D` in `cpp/common_SDL/` must be decoupled (or the standalone repo keeps `common_SDL`).
- OpenCL host layer: `cpp/common/OCL/` for any C++ OCL use.
- `HashMap_temp.h` and `arrayAlgs.h` are required by `kBoxes.h` and `HashMap2D.h`.
- `LandCraftLua.h` depends on `LuaHelpers.h` and the `libs/LandCraft/LandCraftLib.h` C API.

### 22.3 Suggested module split

```
Blood_of_Civilization/
├── core/                 # Vec*, fastmath, math utils (from cpp/common/math)
├── geometry/             # geom2D.h, geom3D.h, Body2D.h
├── maps/                 # maps/* headers
├── hydraulics/           # TerrainHydraulics.h + hydraulics1D.h
├── pathfinding/          # PathFinder.h
├── economy/              # Economy.h + CommodityNetwork.h
├── roads/                # Roads.h
├── combat/               # LandTactics headers + AirCombatModel.h
├── rendering/            # SDL2/OGL abstraction or new renderer
├── python/               # terrain_ocl/, LandCraft/
├── js/                   # LandCraft_web/
└── docs/                 # docs/LandCraft + docs/LandTactics + relevant audits
```

---

## 23. Notable Absences

- **No A\***: Pathfinding uses Dijkstra only. Adding A* requires a heuristic function (e.g., Euclidean distance).
- **No Voronoi/Delaunay**: No explicit Voronoi diagram or Delaunay triangulation. `PathFinder::toBasin` gives a cost-distance Voronoi implicitly. `KPivots` does k-means (Voronoi-like partition).
- **No linear programming**: Trade optimization is greedy per-route, not global LP.
- **No conjugate gradient / multigrid**: Poisson solver uses Gauss-Seidel (slow convergence). CG or multigrid would be faster.
- **No GPU basin filling in C++**: Basin filling is C++-only. Python `terrain.cl` has flow direction + basin propagation but not depression filling.
