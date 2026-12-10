# terrain_side_wall_adiabatic

## Purpose
Companion of `terrain_side_wall_log_law` with
`DragTempForcing.side_wall_treatment = adiabatic`: the x and y faces between
fluid and blanked cells are closed in the temperature diffusion and no wall
flux replaces them.

## Files
- `terrain_side_wall_adiabatic.inp`: `terrain_side_wall_log_law.inp` with
  `side_wall_treatment = adiabatic`.
- `terrain.amrwind`: copied from `terrain_side_wall_log_law`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf terrain_side_wall_adiabatic.inp
```

## Expected Results
See `terrain_side_wall_log_law/README.md` for the comparison of `open`,
`adiabatic` and `log_law` (`compare_side_walls.py`).

## CTest
`terrain_side_wall_adiabatic` runs the deck (`add_test_r`; CTest sets
`time.max_step = 6`) and, with `KYNEMA_SGF_TEST_WITH_FCOMPARE`, compares
`plt00006` against the gold file.
