# terraindrag_side_wall_treatment_abort

## Purpose
`DragTempForcing.side_wall_treatment` accepts only `open`, `adiabatic` or
`log_law`. This deck sets `log` and must abort, rather than run with the
default `open`.

## Files
- `terraindrag_side_wall_treatment_abort.inp`: `terrain_side_wall_log_law`
  with `DragTempForcing.side_wall_treatment = log` and 1 step.
- `terrain.amrwind`: copied from `terrain_side_wall_log_law`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf terraindrag_side_wall_treatment_abort.inp
```

## Expected Results
The run aborts with
`DragTempForcing.side_wall_treatment must be open, adiabatic or log_law, not log`.

## CTest
`terraindrag_side_wall_treatment_abort` passes when the output matches that
message (`PASS_REGULAR_EXPRESSION`).
