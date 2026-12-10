# terrain_side_wall_momentum_log_law

## Purpose
Companion of `terrain_side_wall_log_law` with
`DragForcing.side_wall_treatment = log_law` added: the x and y faces between
fluid and blanked cells are closed in the momentum diffusion as well, and a
neutral log-law wall stress acts on the velocity parallel to each side wall.

## Files
- `terrain_side_wall_momentum_log_law.inp`: `terrain_side_wall_log_law.inp`
  with `DragForcing.side_wall_treatment = log_law`.
- `terrain.amrwind`: copied from `terrain_side_wall_log_law`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf terrain_side_wall_momentum_log_law.inp
```

## Expected Results
See `terrain_side_wall_log_law/README.md` for the comparison of the
treatments (`compare_side_walls.py --momentum`).

## CTest
`terrain_side_wall_momentum_log_law` runs the deck (`add_test_r`; CTest sets
`time.max_step = 6`) and, with `KYNEMA_SGF_TEST_WITH_FCOMPARE`, compares
`plt00006` against the gold file.
