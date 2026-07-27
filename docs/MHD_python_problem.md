### USER 1 :

OK I'm now running this
demo_2coil_flux_sweep.py

I don't think it really does what I want. It does not plot all the variable I told, (total magnetic energy, magnetic energy of each coil, total flux in each coil, and current in each coil)
But also it seems the magnetic enegy is decreasing, but I'm doing work by expanding the plasma coil in the field, inducing a current in the coil, so I should generate energy (it is electric generator)
I think something is wrong in your reasoning

---


You’re right, the current demo is too minimal and it also encodes a specific physical assumption (SC fixed-current, plasma Φ=0) that doesn’t match the “generator by expansion” picture you have in mind. I’ll first inspect the demo file, then (1) add per‑coil flux and energy diagnostics and plotting, and (2) walk through the energy/flux behavior carefully so we can see where the inconsistency is and, if needed, correct the physical setup (e.g. which loops conserve flux vs which are fixed-current).

I’ll extend the 2‑coil demo to (1) record and plot currents, flux in each coil, and magnetic energy (total + per‑coil self terms), and (2) explicitly show which constraint is being enforced so we can compare with your physical expectation. Then we can look at the plots and, if needed, change the physical setup (e.g. make SC flux‑conserving instead of fixed current).

### What I changed

I’ve done two things:

1. **Enhanced [demo_2coil_flux_sweep.py](cci:7://file:///home/prokop/git/SimpleSimulationEngine/doc/python/demo_2coil_flux_sweep.py:0:0-0:0)** (your current run):
   - Now records and plots:
     - **Currents**: `I_SC`, `I_plasma`
     - **Fluxes**: `Φ_SC`, `Φ_plasma` (plus the target `Φ_plasma` line)
     - **Energies**:
       - Total magnetic energy: `W_tot = 0.5 * Iᵀ K I`
       - Self‑energies: `W_SC_self = 0.5 L_SC I_SC²`, `W_plasma_self = 0.5 L_plasma I_plasma²`
   - Physics in this script remains:
     - SC: **fixed current** (`I_SC = const`).
     - Plasma: **flux‑conserving with Φ_plasma(target)=0** (born diamagnetic).

2. **Added a second script [demo_2coil_flux_sweep_all_flux_conserving.py](cci:7://file:///home/prokop/git/SimpleSimulationEngine/doc/python/demo_2coil_flux_sweep_all_flux_conserving.py:0:0-0:0)**:
   - Uses the **same geometry**, but now:
     - **Both coils are flux‑conserving**:
       - `Φ0 = K0 @ I0` with `I0 = [I_SC_seed, 0]`.
       - Then for each radius: `K1 @ I1 = Φ0` (no fixed current).
   - Also plots currents, fluxes (with both targets overlaid), and energies.

Both scripts now give you the diagnostics you requested.

### Why energy might decrease in the first demo

In [demo_2coil_flux_sweep.py](cci:7://file:///home/prokop/git/SimpleSimulationEngine/doc/python/demo_2coil_flux_sweep.py:0:0-0:0) we are *not* modeling “free expansion of a flux‑conserving plasma loop that pumps energy into the magnetic field”:

- SC current is **clamped externally** (effectively driven by an ideal current source with infinite energy reservoir).
- Plasma tries to **enforce Φ_plasma = 0** as it grows.
- There is no constraint on SC flux or total energy; the SC source can *absorb* or *supply* energy as needed.

So depending on the detailed inductance geometry, the solution of:
\[
\begin{cases}
I_{\text{SC}} = \text{const} \\
\Phi_{\text{plasma}}(t_1) = 0
\end{cases}
\]
can indeed give **decreasing magnetic energy**; the SC behaves more like a stiff external driver than a closed generator system.

For the **“electric generator by expansion”** intuition you described earlier, the more appropriate model is:

- Both loops are **ideal closed circuits** (flux‑conserving),
- Expansion is driven mechanically, doing work **against** the magnetic stresses,
- So you expect **magnetic energy to increase** as geometry changes.

That scenario is exactly what [demo_2coil_flux_sweep_all_flux_conserving.py](cci:7://file:///home/prokop/git/SimpleSimulationEngine/doc/python/demo_2coil_flux_sweep_all_flux_conserving.py:0:0-0:0) now encodes:
\[
\Phi^0 = K^0 I^0,\quad K^1 I^1 = \Phi^0
\]
for **both** SC and plasma.

### What to do now

1. **Re-run the updated diagnostics for the fixed‑SC case:**

   ```bash
   cd doc/python
   python demo_2coil_flux_sweep.py
   ```

   Check:
   - Is `Φ_plasma(R)` numerically ~constant at the target (should be 0)?
   - How do `W_tot`, `W_SC_self`, `W_plasma_self` behave?

2. **Run the all‑flux‑conserving variant:**

   ```bash
   python demo_2coil_flux_sweep_all_flux_conserving.py
   ```

   Here:
   - Both `Φ_SC(R)` and `Φ_plasma(R)` should track their initial values.
   - Compare `W_tot(R)` to the first demo:
     - This is closer to your “closed circuit, expansion acts as generator” setup.

If you tell me what you see (e.g. whether `W_tot` still decreases in the all‑flux‑conserving case), we can either adjust the physical constraints further or derive analytically what the sign of dW/dR should be for this particular coil geometry.

---

USER 2:

what the hell? I think you have some problem with the energy - resp. with its sign. How you compute it?

Seems like your total energy is smaller than energy of the seed coil alone? WTF? it seems like you subtract the energy of the plasma coil? This does not make sense. Magnetic energy is calculated as E=LI^2, so the sign of the current I should not matter, it should be always positive. Or do I miss something? Please check my reasoning.

---

You’re not missing something; the subtlety is that **total magnetic energy is not the sum of individual `½ L_i I_i²`**. Mutual inductances add **cross terms** which can be positive or negative, and those can easily make

\[
W_\text{tot} < \tfrac12 L_\text{SC} I_\text{SC}^2
\]

even though the **total energy stays ≥ 0**.

Let me go step by step.

## 1. Correct general formula for magnetic energy

For N coupled loops with inductance matrix \(K\) (self + mutual):

\[
W_\text{tot} = \frac12 \mathbf{I}^T K \mathbf{I}
= \frac12 \sum_i L_i I_i^2 + \sum_{i<j} M_{ij} I_i I_j
\]

So there are **cross terms** \(M_{ij} I_i I_j\). These can be:

- **Positive** (currents same direction, fields reinforce) → higher energy than sum of self terms.
- **Negative** (currents oppose, fields partially cancel) → lower energy than sum of self terms.

The **matrix \(K\) is positive semi-definite**, so \(W_\text{tot} \ge 0\). But the **cross terms can be negative**, and that’s where your “WTF” effect comes from.

## 2. Why “E = L I²” is not enough in coupled systems

For a *single isolated* loop:

\[
W = \frac12 L I^2,\quad L>0
\]

That’s fine.

But with two loops 1 and 2:

\[
W = \frac12 L_1 I_1^2 + \frac12 L_2 I_2^2 + M_{12} I_1 I_2
\]

If \(I_1\) and \(I_2\) have **opposite sign**, the last term is **negative** and can be large in magnitude. Then it’s entirely possible that:

\[
W < \frac12 L_1 I_1^2
\]

even though both self terms are positive. There is no contradiction: you’re not allowed to define total energy as the **sum of “per-coil energies”** computed with self‑inductances only. That double-counts and ignores coupling.

In the demo I explicitly separated:

- `W_tot = 0.5 * I^T K I`  (this is the **only physically correct total**)
- `W_SC_self = 0.5 * L_SC I_SC^2`
- `W_plasma_self = 0.5 * L_plasma I_plasma^2`

Those self pieces are **diagnostic** only; they *do not* add up to `W_tot` because the mutual term is missing.

## 3. Why total energy can go down when the plasma loop appears

In the fixed‑SC, Φ_plasma=0 setup:

- Initially only SC carries current → `W_init = ½ L_SC I_SC²`.
- Then we add a plasma loop whose induced current **partially cancels SC field in the region of that loop** (diamagnetism).
- That “cancellation” lives in the **mutual term** \(M_{12} I_1 I_2\), and with opposite-sign currents that term is negative.

Energetically, what’s happening is:

- You are allowing an **external current source** on the SC to do work (or absorb work) as the geometry changes.
- The two-loop system plus external source can **reduce** stored magnetic energy; the “missing” energy is just work done on / extracted from the current source.

For the “plasma expansion as generator” mental model you had, you want a **closed system** of flux‑conserving loops (no fixed‑current source), where the work to expand the loop must go into magnetic energy. That’s closer to the all‑flux‑conserving demo.

## 4. Sanity check: sign of total energy

The [magnetic_energy](cci:1://file:///home/prokop/git/SimpleSimulationEngine/doc/python/inductance_core.py:167:0-171:37) function in [inductance_core.py](cci:7://file:///home/prokop/git/SimpleSimulationEngine/doc/python/inductance_core.py:0:0-0:0) uses:

```python
return 0.5 * float(I.T @ (K @ I))
```

Given a physically correct \(K\), this is guaranteed ≥ 0 (up to numerical noise). It can however be **smaller than the self part of coil 0 alone**, because of a negative cross term.

So:

- **Yes**: total energy must be ≥ 0.
- **No**: it does *not* have to be ≥ `½ L_SC I_SC²`. That inequality simply isn’t true in a coupled system.

## 5. Next step

To align with your physical intuition:

- Look at [demo_2coil_flux_sweep_all_flux_conserving.py](cci:7://file:///home/prokop/git/SimpleSimulationEngine/doc/python/demo_2coil_flux_sweep_all_flux_conserving.py:0:0-0:0) (both coils flux‑conserving).
- In that scenario, you are closer to a genuinely closed magnetic system; changes in geometry should more transparently reflect mechanical work → magnetic energy change, without an external fixed current source that can silently absorb/give energy.

If you want, we can derive analytically for that 2‑coil, both‑flux‑conserving toy whether \(W(R_\text{plasma})\) must increase or decrease with radius for this specific geometry, so you can compare directly with the numerical curve.


---

USER 3:


No, I have serious problem with this. My only source of energy is the expanding plasma. We need to have some energy conservation. The energy of the magnetic field should be the initial energy of the magnetic field plus the work generated by the expanding plasma against the magnetic forces. Do we agree on this? Why the total magnetic energy decreases then ?
The superconducitve coil does not create nor consume any energy.


---

You’re raising the *right* constraint (energy conservation), but there are two separate issues mixed together:

1. **How magnetic energy is computed** – that part is OK, but unintuitive.
2. **What sign of ΔW you *expect*** – that depends on whether the magnetic forces resist or assist the expansion you are imposing.

Let me separate them.

---

## 1. Energy formula is correct, but not “sum of ½ L I²”

For coupled coils, the exact magnetic energy is

\[
W_\text{mag} = \tfrac12 \mathbf{I}^T K \mathbf{I}
= \tfrac12 L_1 I_1^2 + \tfrac12 L_2 I_2^2 + M_{12} I_1 I_2
\]

The cross term \(M_{12} I_1 I_2\) can be **negative** when currents oppose. So:

- `0.5 * L_SC * I_SC^2` and `0.5 * L_plasma * I_plasma^2` are both ≥ 0.
- But total `W_mag` can be **less than** `0.5 * L_SC * I_SC^2` because of a **negative mutual term**.

So if you see `W_tot < W_SC_self`, that *only* means the mutual term is negative and sizeable. It does **not** violate positivity of total energy; `W_tot` itself stays ≥ 0.

So the energy *computation* is fine.

---

## 2. What ΔW means physically in your setup

You said:

> My only source of energy is the expanding plasma. We need energy conservation.  
> The energy of the magnetic field should be the initial energy plus the work generated by the expanding plasma against the magnetic forces.

That statement is **conditionally** true:

\[
W_\text{mag}(t_1) = W_\text{mag}(t_0) + W_\text{mech,\,on field}
\]

But the **sign** of \(W_\text{mech,\,on field}\) depends on the magnetic force:

- If the field **resists** expansion (inward magnetic pressure), you must do **positive work**; \(W_\text{mag}\) goes **up**.
- If the field **wants** to expand the loop (outward force), forcing extra expansion actually lets the field do work on the plasma; \(W_\text{mag}\) goes **down**.

Our current static scripts are just:

- “Set geometry”
- “Solve currents from flux conditions”
- “Compute W_mag(R)”

They **do not** impose “plasma expands *against* the force”. They simply show:

- If you move the loop from \(R_0\) to \(R_1\),  
  the *magnetostatic* system at \(R_1\) has magnetic energy \(W_\text{mag}(R_1)\).

If the curve `W_tot(R)` goes **down** with increasing R in a flux-conserving model, the interpretation is:

- At those parameters, the magnetic forces would **push the loop outward** (magnetic energy is lowered by expanding).
- So, if the plasma initially has pressure causing expansion, the field is **helping** that expansion, not resisting it. The field is an energy source in that direction, not a sink.

That’s consistent with energy conservation; it just means your intuition “expansion against magnetic forces” is not true for this geometry/flux choice.

---

## 3. Role of the superconducting coil

> The superconductive coil does not create nor consume any energy.

If we treat the SC **as an ideal superconducting loop**:

- No resistive dissipation, but it *does* exchange energy with the field as its current changes due to flux conservation.
- In an **all-flux-conserving** system (no external power supply, no resistance), the only channels are:
  - kinetic + internal energy of the plasma,
  - magnetic energy of both loops.

Then:

- If `W_mag(R)` decreases with R, that simply says:  
  **the magnetic configuration at larger R has less stored energy**, so the *field* would tend to **expand** the loop if unconstrained.

That’s fully compatible with your statement “only source is plasma expansion” – it just means, mechanically, if you want the plasma to expand *slower* or *against* that magnetic tendency, the plasma might actually have to absorb energy from the field, not give it.

---

## 4. What to check concretely

To isolate the “closed superconducting system” picture you want, use the **all-flux-conserving** script:

- [demo_2coil_flux_sweep_all_flux_conserving.py](cci:7://file:///home/prokop/git/SimpleSimulationEngine/doc/python/demo_2coil_flux_sweep_all_flux_conserving.py:0:0-0:0):
  - `Phi0 = K0 @ I0` for both SC and plasma,
  - `K1 @ I1 = Phi0` (no fixed currents),
  - `W_tot(R) = 0.5 * I^T K I`.

Then:

- If `W_tot(R)` **increases** with R:
  - expansion is magnetically **unfavorable** (field resists it),
  - plasma must do **positive work** on field to expand.
- If `W_tot(R)` **decreases** with R:
  - expansion is magnetically **favorable** (field pushes it),
  - field would do work on plasma as it moves out.

There is no way around this: the sign of ΔW is a property of the coil geometry and flux constraints, not something we can force to be positive “because plasma expands”.

If you’d like, I can next derive \(W(R)\) analytically for a simplified 2‑loop model (treating \(L_1,L_2,M(R)\) symbolically with flux conservation) to show explicitly how the sign of dW/dR depends on the relative sizes of \(L_1, L_2, M\) and initial currents.

---

APENDIX 1 : `demo_2coil_flux_sweep_all_flux_conserving.py`

```python
import numpy as np
import matplotlib.pyplot as plt

from inductance_core import (
    build_inductance_matrix,
    compute_flux,
    magnetic_energy,
    calc_self_inductance,
)


def run_demo_2coil_sweep_all_flux_conserving():
    # Coil indices: 0 = SC, 1 = plasma
    z_sc = 0.0
    z_plasma = 1.0

    R_sc = 2.0
    R_plasma_init = 0.1

    I_sc_seed = 1.0e6  # A at t0

    # t0 geometry
    rs0 = np.array([R_sc, R_plasma_init])
    zs0 = np.array([z_sc, z_plasma])

    K0 = build_inductance_matrix(rs0, zs0)
    I0 = np.array([I_sc_seed, 0.0])

    # Here BOTH coils are flux-conserving: Phi0 = K0 @ I0 for all indices
    Phi0 = compute_flux(K0, I0)

    # Plasma radius sweep
    R_plasma_vals = np.linspace(0.1, 1.5, 50)

    I_sc_vals = []
    I_plasma_vals = []
    Phi_sc_vals = []
    Phi_plasma_vals = []
    W_tot_vals = []
    W_sc_self_vals = []
    W_plasma_self_vals = []

    for R_p in R_plasma_vals:
        rs1 = np.array([R_sc, R_p])
        zs1 = np.array([z_sc, z_plasma])
        K1 = build_inductance_matrix(rs1, zs1)

        # All coils flux-conserving: solve K1 @ I1 = Phi0
        I1 = np.linalg.solve(K1, Phi0)
        Phi1 = compute_flux(K1, I1)

        I_sc_vals.append(I1[0])
        I_plasma_vals.append(I1[1])
        Phi_sc_vals.append(Phi1[0])
        Phi_plasma_vals.append(Phi1[1])

        W_tot_vals.append(magnetic_energy(K1, I1))

        L_sc = calc_self_inductance(R_sc)
        L_plasma = calc_self_inductance(R_p)
        W_sc_self_vals.append(0.5 * L_sc * I1[0] * I1[0])
        W_plasma_self_vals.append(0.5 * L_plasma * I1[1] * I1[1])

    I_sc_vals = np.array(I_sc_vals)
    I_plasma_vals = np.array(I_plasma_vals)
    Phi_sc_vals = np.array(Phi_sc_vals)
    Phi_plasma_vals = np.array(Phi_plasma_vals)
    W_tot_vals = np.array(W_tot_vals)
    W_sc_self_vals = np.array(W_sc_self_vals)
    W_plasma_self_vals = np.array(W_plasma_self_vals)

    fig, ax = plt.subplots(3, 1, figsize=(7, 10), sharex=True)

    # Currents
    ax[0].plot(R_plasma_vals, I_sc_vals / 1e6, label="I_SC [MA]")
    ax[0].plot(R_plasma_vals, I_plasma_vals / 1e6, label="I_plasma [MA]")
    ax[0].set_ylabel("Current [MA]")
    ax[0].legend()
    ax[0].grid(True)

    # Fluxes (should be constant and equal to Phi0 components)
    ax[1].plot(R_plasma_vals, Phi_sc_vals, label="Phi_SC")
    ax[1].plot(R_plasma_vals, Phi_plasma_vals, label="Phi_plasma")
    ax[1].axhline(Phi0[0], color="k", linestyle="--", label="Phi_SC target")
    ax[1].axhline(Phi0[1], color="gray", linestyle=":", label="Phi_plasma target")
    ax[1].set_ylabel("Flux [Wb]")
    ax[1].legend()
    ax[1].grid(True)

    # Energies
    ax[2].plot(R_plasma_vals, W_tot_vals, label="W_tot")
    ax[2].plot(R_plasma_vals, W_sc_self_vals, label="W_SC self")
    ax[2].plot(R_plasma_vals, W_plasma_self_vals, label="W_plasma self")
    ax[2].set_xlabel("Plasma radius R_plasma")
    ax[2].set_ylabel("Magnetic energy [J]")
    ax[2].legend()
    ax[2].grid(True)

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    run_demo_2coil_sweep_all_flux_conserving()


```

## APENXIX 2 : `inductance_core.py`

```python
import numpy as np
from scipy.special import ellipk, ellipe


def calc_mutual_inductance(r1, z1, r2, z2):
    """Mutual inductance between two coaxial circular loops.

    Parameters
    ----------
    r1, z1 : float
        Radius and axial position of loop 1.
    r2, z2 : float
        Radius and axial position of loop 2.

    Returns
    -------
    float
        Mutual inductance in Henry.
    """
    if r1 == 0.0 or r2 == 0.0:
        return 0.0

    dz = z2 - z1
    sr = r2 + r1
    k2 = (4.0 * r1 * r2) / (sr * sr + dz * dz)
    k = np.sqrt(k2)

    K = ellipk(k2)
    E = ellipe(k2)

    return 4e-7 * np.pi * np.sqrt(r1 * r2) * ((2.0 / k - k) * K - (2.0 / k) * E)


def calc_self_inductance(R, r_wire=0.01):
    """Self-inductance of a single circular loop of radius R.

    Parameters
    ----------
    R : float
        Loop radius.
    r_wire : float, optional
        Wire radius used in the logarithmic core-regularization.

    Returns
    -------
    float
        Self inductance in Henry.
    """
    return 4e-7 * np.pi * R * (np.log(8.0 * R / r_wire) - 1.75)


def build_inductance_matrix(rs, zs, self_r_wire=0.01):
    """Build full inductance matrix K for a set of coaxial loops.

    Parameters
    ----------
    rs, zs : array_like
        Radii and axial positions of all loops (same length N).
    self_r_wire : float, optional
        Wire radius used for self-inductance.

    Returns
    -------
    K : ndarray, shape (N, N)
        Inductance matrix such that Phi = K @ I.
    """
    rs = np.asarray(rs, dtype=float)
    zs = np.asarray(zs, dtype=float)
    N = rs.size
    K = np.zeros((N, N), dtype=float)

    for i in range(N):
        for j in range(N):
            if i == j:
                K[i, j] = calc_self_inductance(rs[i], r_wire=self_r_wire)
            else:
                K[i, j] = calc_mutual_inductance(rs[i], zs[i], rs[j], zs[j])
    return K


def compute_flux(K, I):
    """Compute flux vector Phi = K @ I."""
    K = np.asarray(K, dtype=float)
    I = np.asarray(I, dtype=float)
    return K @ I


def init_flux(K0, I0, flux_override=None):
    """Compute initial flux Phi0 from K0 and I0 with optional overrides.

    Parameters
    ----------
    K0 : ndarray, shape (N, N)
        Initial inductance matrix.
    I0 : ndarray, shape (N,)
        Initial current vector.
    flux_override : dict or None, optional
        Mapping index -> value for Phi0[i] overrides (e.g. diamagnetic loops).

    Returns
    -------
    Phi0 : ndarray, shape (N,)
        Initial flux vector.
    """
    Phi0 = compute_flux(K0, I0)
    if flux_override is not None:
        for i, val in flux_override.items():
            Phi0[int(i)] = float(val)
    return Phi0


def solve_flux_conserving(K1, Phi0, fixed_mask=None, I_fixed=None):
    """Solve for currents at t1 given flux conservation constraints.

    This solves K1 @ I1 = Phi0 for the subset of coils that conserve flux,
    optionally treating some coils as fixed-current sources.

    Parameters
    ----------
    K1 : ndarray, shape (N, N)
        Inductance matrix at t1.
    Phi0 : ndarray, shape (N,)
        Target flux for each loop (typically Phi(t0)).
    fixed_mask : array_like of bool, optional
        Boolean mask of length N; True where current is fixed.
        If None, all currents are treated as unknown.
    I_fixed : array_like, optional
        Values of fixed currents (same length N, entries for non-fixed are ignored).

    Returns
    -------
    I1 : ndarray, shape (N,)
        Solved current vector at t1.
    """
    K1 = np.asarray(K1, dtype=float)
    Phi0 = np.asarray(Phi0, dtype=float)
    N = Phi0.size

    if fixed_mask is None:
        return np.linalg.solve(K1, Phi0)

    fixed_mask = np.asarray(fixed_mask, dtype=bool)
    if I_fixed is None:
        raise ValueError("I_fixed must be provided when fixed_mask is used")

    I_fixed = np.asarray(I_fixed, dtype=float)

    idx_u = np.where(~fixed_mask)[0]
    idx_f = np.where(fixed_mask)[0]

    if idx_u.size == 0:
        return I_fixed.copy()

    K_uu = K1[np.ix_(idx_u, idx_u)]
    if idx_f.size > 0:
        K_uf = K1[np.ix_(idx_u, idx_f)]
        RHS = Phi0[idx_u] - K_uf @ I_fixed[idx_f]
    else:
        RHS = Phi0[idx_u]

    I_u = np.linalg.solve(K_uu, RHS)

    I1 = I_fixed.copy()
    I1[idx_u] = I_u
    return I1


def magnetic_energy(K, I):
    """Total magnetic energy 0.5 * I^T K I."""
    K = np.asarray(K, dtype=float)
    I = np.asarray(I, dtype=float)
    return 0.5 * float(I.T @ (K @ I))

```