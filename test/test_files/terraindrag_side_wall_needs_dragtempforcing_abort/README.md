# terraindrag_side_wall_needs_dragtempforcing_abort

## Purpose
`DragTempForcing.side_wall_treatment` acts through `DragTempForcing`. A value
other than `open` without `DragTempForcing` in `Temperature.source_terms` would
be read and ignored, so the run must abort.

## Files
- `terraindrag_side_wall_needs_dragtempforcing_abort.inp`:
  `terrain_side_wall_log_law` without `Temperature.source_terms` and 1 step.
- `terrain.amrwind`: copied from `terrain_side_wall_log_law`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf terraindrag_side_wall_needs_dragtempforcing_abort.inp
```

## Expected Results
The run aborts with
`DragTempForcing.side_wall_treatment other than open needs DragTempForcing in Temperature.source_terms`.

## CTest
`terraindrag_side_wall_needs_dragtempforcing_abort` passes when the output
matches that message (`PASS_REGULAR_EXPRESSION`).
