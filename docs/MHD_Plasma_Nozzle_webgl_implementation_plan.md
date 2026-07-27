# MHD Demo UI & Visualization Refactor

## Goals

1. **UI Layout**: Side panel separate from WebGL viewport (like `spacecraft_editor`)
2. **Input Controls**: Replace sliders with number input boxes
3. **Two-State Visualization**: Show t=0 (small plasma) and t=1 (expanded plasma with solved currents)
4. **Proper Control Point Placement**: Axis points, near cage coils, inside plasma ball
5. **Flux Conservation Solver (Method 1)**: Implement alongside the existing control-point solver

---

## Proposed Changes

### 1. New Separate Side-Panel Layout

#### [MODIFY] [index.html](file:///home/prokop/git/SimpleSimulationEngine/js/mhd_demo/index.html)

- Add CSS for separate side panel (reuse patterns from [spacecraft_editor/css/style.css](file:///home/prokop/git/SimpleSimulationEngine/js/spacecraft_editor/css/style.css))
- Create `#side-panel` div on the right side
- Keep `#canvas-container` with `right: 350px` to avoid overlap
- Replace slider inputs with number inputs for SC current
- Add state switch (t=0 / t=1) buttons
- Add visualization controls (field view toggle)

---

### 2. Two-State Visualization

#### [MODIFY] [physics.js](file:///home/prokop/git/SimpleSimulationEngine/js/mhd_demo/physics.js)

- Add `initState0` (small plasma at focus) and `initState1` (expanded plasma)
- Add function `makeControlPoints(state)` that places control points:
  - On the axis (r≈0) at several z positions
  - Near vertex of parabola (z ≈ 0)
  - At focus (center of initial plasma ball)
  - Near each cage coil (just inside, offset by ε)
  - Behind each plasma coil (offset toward interior)
- Store field targets:
  - Cage control points: target = initial B field (preserve flux)
  - Plasma interior points: target = 0 (diamagnetic expulsion)
  - Axis points: target = 0 radial component (symmetry)

#### [MODIFY] [render.js](file:///home/prokop/git/SimpleSimulationEngine/js/mhd_demo/render.js)

- Add toggle to switch between t=0 and t=1 geometry
- Visualize control points as small markers
- Show field at both states (side-by-side or toggle)

---

### 3. Flux Conservation Solver (Method 1)

#### [MODIFY] [physics.js](file:///home/prokop/git/SimpleSimulationEngine/js/mhd_demo/physics.js)

Add new function `solveFluxConservation(state)`:

```javascript
// For every conductive loop i (cage + plasma), conserve flux:
// Σ_j M_ij * I_j + M_i_SC * I_SC = Φ_i_initial
//
// Build mutual inductance matrix M using:
// M_ij = μ₀ * √(r_i * r_j) * [(2/k - k)*K(k²) - (2/k)*E(k²)]
// where k² = 4*r_i*r_j / ((r_i + r_j)² + (z_i - z_j)²)
//
// Solve: M * I = Φ_initial (square system)
```

Key steps:
1. Compute initial flux Φ₀ from SC coil alone
2. At state t=1, geometry changes (MutualInductance changes)
3. Solve linear system M(t₁) * I = Φ₀

---

### 4. UI Refactor

#### [MODIFY] [ui.js](file:///home/prokop/git/SimpleSimulationEngine/js/mhd_demo/ui.js)

- Replace slider elements with number input boxes
- Add state toggle (State 0 / State 1) buttons
- Add "Solve Method" dropdown (Control Points / Flux Conservation)
- Add "Show Control Points" checkbox
- Move log to bottom of side panel

---

## Verification Plan

### Automated Tests
- Run `node test_solver.js` after implementing flux solver
- Verify no NaN in currents

### Manual Verification
- Visual check: t=0 shows small plasma, field centered on SC coil
- Visual check: t=1 shows expanded plasma, currents in cage oppose field change
- Control points should be visible as markers
- Vector field should be ~0 inside plasma at t=1
- Vector field should match t=0 field near cage at t=1

---

## File Organization

```
js/mhd_demo/
├── index.html     ← New layout with side panel
├── style.css      ← [NEW] Separate CSS file (like spacecraft_editor)
├── main.js        ← State toggle logic
├── physics.js     ← Two-state init + Flux solver + Control point generator
├── render.js      ← Control point visualization + state toggle
└── ui.js          ← Refactored UI with number inputs
```
