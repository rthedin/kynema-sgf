# dragforcing_side_wall_treatment_abort

## Purpose
`DragForcing.side_wall_treatment` accepts only `open` or `log_law`. This deck
sets `adiabatic`, which is a value of `DragTempForcing.side_wall_treatment`
only, and must abort rather than run with the default `open`.

## Files
- `dragforcing_side_wall_treatment_abort.inp`: `terrain_side_wall_log_law`
  with `DragForcing.side_wall_treatment = adiabatic` and 1 step.
- `terrain.amrwind`: copied from `terrain_side_wall_log_law`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf dragforcing_side_wall_treatment_abort.inp
```

## Expected Results
The run aborts with
`DragForcing.side_wall_treatment must be open or log_law, not adiabatic`.

## CTest
`dragforcing_side_wall_treatment_abort` passes when the output matches that
message (`PASS_REGULAR_EXPRESSION`).
