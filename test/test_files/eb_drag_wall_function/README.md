# eb_drag_wall_function

## Purpose
Closed-form check of the log-law wall model of `EBDragForcing`
(`EBDragForcing.wall_model = log_law`). A solid slab, built by `EBDrag` from an
`eb2` box, fills the periodic x-y plane for 103 m < z < 203 m on a mesh with
Δz = 10 m. Both faces cut cells: `eb_blank` = 0.7 in k = 10 and 0.3 in
k = 20. The flow starts at u = 10 m/s everywhere. With no viscosity and
u = u(z), advection and pressure vanish, so only the sources act.

The wall model acts in the first mostly-fluid cell (b ≤ 1/2) at each face, with
the surface stress u*² = (κ u / ln(h/z0))² spread over the cell height. These
cells have no drag. The two wall cells cover both branches of the wall
distance:

| Cell | Case | Wall distance h | Equation | Closed form |
|---|---|---|---|---|
| k = 9 | fluid, next to the cut cell k = 10 | Δz/2 + (1 - 0.7) Δz = 8 m | du/dt = -a₉ u² | u = U₀ / (1 + a₉ U₀ t) |
| k = 20 | cut, b = 0.3 | (1 - 0.3) Δz/2 = 3.5 m | du/dt = -a₂₀ u² | u = U₀ / (1 + a₂₀ U₀ t) |

with a = (κ / ln(h/z0))² / Δz, κ = 0.41 and z0 = 0.1 m. In the mostly-solid
cells du/dt = -b (C_d / Δz) u, with b = 0.7 in k = 10 and 1 in k = 11 to 19.
Elsewhere in the fluid u stays at U₀.

Advection is zero in this case, so it checks the source term alone and not
how the Godunov scheme carries it. The viscous flux across the body face is
zero too (no viscosity); see the `EBDragForcing` documentation for its effect
with a turbulence model.

## Files
- `eb_drag_wall_function.inp`: 8 x 8 x 32 cells, Δz = 10 m, Δt = 0.5 s,
  100 steps, `drag_coefficient` = 1 m/s, `wall_roughness_length` = 0.1 m.
  Four 8 x 8 x 8 boxes, so the regression test runs with one box per rank.
- `compare_wall_function.py`: extracts u(z) at the domain center from a plot
  file with `amrex_fextract` and checks the statements under Expected Results.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf eb_drag_wall_function.inp
python3 compare_wall_function.py --fextract <build>/submods/amrex/Tools/Plotfile/amrex_fextract --plotfile plt00100
```
The build needs `KYNEMA_SGF_ENABLE_EB=ON` and `KYNEMA_SGF_ENABLE_FCOMPARE=ON`
(for `amrex_fextract`). For a run with another time step, pass it with
`--dt`, for example `--dt 0.25` after `time.fixed_dt = 0.25 time.max_step = 200`.

## Expected Results
At t = 50 s:

| Quantity | Value |
|---|---|
| `eb_blank` in k = 10 / k = 11 to 19 / k = 20 / elsewhere | 0.7 / 1 / 0.3 / 0 |
| u in the fluid away from the slab | 10 m/s, exactly |
| u in k = 9 | 6.947782508353, the forward Euler update to round-off |
| u in k = 20 | 5.993987658472, the forward Euler update to round-off |
| u in k = 10 / k = 11 to 19 | 10 (1 - 0.035)^100 / 10 (1 - 0.05)^100, to round-off |
| closed form, k = 9 / k = 20 | 6.955499666263 / 6.006272094004 |

The difference from the closed form is first order in Δt:

| Δt (s) | u in k = 9 | error | u in k = 20 | error |
|---|---|---|---|---|
| 1.0 | 6.940006505265 | -0.0155 | 5.981589702754 | -0.0247 |
| 0.5 | 6.947782508353 | -0.0077 | 5.993987658472 | -0.0123 |
| 0.25 | 6.951648392101 | -0.0039 | 6.000143944083 | -0.0061 |

The script also checks that the error lies within the forward Euler bound
Δt t max|u''| / 2.

## CTest
- `eb_drag_wall_function`: regression test (6 steps, plot file compared with
  `fcompare` when golds are used). Registered with
  `KYNEMA_SGF_ENABLE_EB=ON`.
- `eb_drag_wall_function_closed_form`: runs the 100 steps and then
  `compare_wall_function.py`. Registered with `KYNEMA_SGF_ENABLE_EB=ON`,
  `KYNEMA_SGF_TEST_WITH_PYTHON=ON`, `KYNEMA_SGF_ENABLE_FCOMPARE=ON` and
  `KYNEMA_SGF_USE_INTERNAL_AMREX=ON` (for the path to `amrex_fextract`).
