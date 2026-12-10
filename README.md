# Prandtl-Meyer Expansion: Space Marching vs Time Marching (MATLAB)

This repository compares two finite-difference solutions of steady, inviscid,
two-dimensional supersonic flow through a convex corner:

- **Space marching:** a body-fitted MacCormack method marches the steady Euler
  x-fluxes downstream.
- **Pseudo-time marching:** a mapped-grid MacCormack method advances the
  unsteady Euler equations until a steady solution is obtained.

Both methods use the same perfect-gas properties, corner geometry,
normalization, and downstream sampling procedure. The analytical
Prandtl-Meyer solution is included as a reference.

## Live Interactive Simulation

[Launch Live Prandtl-Meyer Expansion Simulation](https://swamykevin.github.io/Expansion-Wave-Space-Time-Marching/)

Compare space-marching and pseudo-time-marching MacCormack numerical solvers for supersonic expansion flow directly in your browser, including flow contours, residual histories and analytical Prandtl-Meyer validation, without installing MATLAB.

## Run

```matlab
study = run_expansion_wave_comparison();
```

Short development run:

```matlab
s.output.fastMode = true;
s.sweep.MachList = [2 3];
s.sweep.expansionAngleListDeg = [4 8];
s.representative.Mach = 3;
s.representative.angleDeg = 12;
study = run_expansion_wave_comparison(s);
```

The default sweep is:

```matlab
M_inf = [2.0 2.5 3.0 3.5 4.0];
expansion_angle_deg = [4 8 12 16 20];
```

## Results

The driver creates and, by default, saves:

1. downstream Mach number, pressure ratio, temperature ratio, and density
   ratio versus expansion angle;
2. the same four quantities versus upstream Mach number;
3. one required **2 x 3** contour figure per method, ordered as Mach,
   `u/Uinf`, `v/Uinf`, `p/pinf`, `T/Tinf`, and `rho/rhoinf`;
4. residual histories for both methods;
5. `expansion_wave_comparison.csv` and a MATLAB data file under `results/`.

The numerical downstream state is averaged in a lower-wall region behind the
tail of the expansion fan. This avoids reporting a single boundary node.
The corresponding space- and pseudo-time contour panels use identical axis,
contour-level, and color limits with MATLAB's `jet` colormap.

## What the residuals mean

The pseudo-time curves are normalized conservative-state updates versus
iteration and indicate relaxation toward steady state. Space marching has no
global steady-state iteration; its curves are normalized conservative-flux
changes between successive x stations. They are useful marching diagnostics,
but their horizontal axis and interpretation differ from pseudo-time residuals.

## Numerical notes

The space-marching boundary condition uses the characteristic-compatible
isentropic state on the turned wall, consistent with the original solver. The
interior averaged downstream state—not the wall node—is used in the comparison
table. Space marching requires a wholly supersonic streamwise solution.

The time method applies only slip-wall kinematics and lets the expansion fan
develop during relaxation. Its result and convergence rate depend on domain
height, grid density, CFL number, and artificial dissipation. Perform grid and
domain-sensitivity studies before publication use.

## Main files

- `run_expansion_wave_comparison.m` - one-command comparison study
- `src/solveExpansionSpaceMarching.m` - x-marching entry point
- `src/solveExpansionTimeMarching.m` - pseudo-time solver
- `src/runExpansionSweep.m` - shared Mach/angle result table
- `src/plotSixExpansionContours.m` - prescribed 2 x 3 normalized contours
- `tests/run_tests.m` - MATLAB unit/smoke tests

Requires MATLAB R2021b or newer. No add-on toolbox is required.

## Current comparison settings

This updated comparison package uses the same requested parameter grid for both numerical methods:

```matlab
Mach = [2.0 2.5 3.0 3.5 4.0];
DeflectionAngleDeg = [4 8 12 16 20];
```

For each case, the package compares **x-space marching** with **pseudo-time marching**. The physical problem is not itself a marching method: the space branch is a steady downstream march, while the time branch uses artificial/pseudo-time iterations to converge to the steady Euler solution.

The comparison plots use `jet`, and each paired space/time contour field uses the same axis and color limits. Console diagnostics use matching Continuity, X-Momentum, Y-Momentum, Energy, and `Rmax` labels.
