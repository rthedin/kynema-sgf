# terrain_side_wall_log_law

## Purpose
Heat transfer through the vertical walls of `TerrainDrag` blanked cells with
`DragTempForcing.side_wall_treatment`. A heated block building (40 m x 40 m x
60 m) stands in a neutral boundary layer. With the default `open` the blanked
cells, held near `DragTempForcing.soil_temperature`, conduct heat into the air
beside them through the resolved diffusion. `adiabatic` closes those faces;
`log_law` closes them and adds a neutral log-law heat flux toward the soil
temperature in the fluid cells next to the walls. The companion deck
`terrain_side_wall_momentum_log_law` also sets
`DragForcing.side_wall_treatment = log_law`, which closes the same faces in
the momentum diffusion and adds a neutral log-law wall stress.

## Files
- `terrain_side_wall_log_law.inp`: 32 x 32 x 16 cells (10 m), periodic in x
  and y, Smagorinsky LES, `TerrainDrag`, `DragTempForcing` with
  `soil_temperature = 320` K and `side_wall_treatment = log_law`, 10 steps of
  0.5 s.
- `terrain.amrwind`: the block, x and y in [140, 180] m, height 60 m.
- `compare_side_walls.py`: runs the deck with `open`, `adiabatic` and
  `log_law`, and with `--momentum` also with both side-wall options set to
  `log_law` (`--soil` sets the soil temperature, `--steps` the number of
  steps, `--outdir` the directory for the plot files). It prints the mean
  temperature of the wall cells, of the air cells beside the walls and above
  the roof, the heat stored in the air, a rough estimate of the heat advected
  out of the walls, and the mean wind speed of the air cells beside the walls
  and of the wall cells. Needs numpy; matplotlib for `--plot`.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf terrain_side_wall_log_law.inp
python3 compare_side_walls.py --exe /path/to/kynema_sgf --steps 400 --soil 305 \
    --momentum --outdir /path/to/scratch
```

## Expected Results
After 400 steps (200 s) with the soil 5 K above the air (`--soil 305`):

| side_wall_treatment | wall cells (K) | air beside walls (K) | air above roof (K) | heat in air (K m^3) | speed beside walls (m/s) | speed in wall cells (m/s) |
|---|---|---|---|---|---|---|
| open | 304.28 | 301.05 | 300.60 | 1.74e6 | 2.61 | 0.38 |
| adiabatic | 304.25 | 300.85 | 300.69 | 1.43e6 | 2.54 | 0.42 |
| log_law | 304.27 | 300.92 | 300.64 | 1.59e6 | 2.57 | 0.41 |
| log_law + momentum | 304.28 | 300.91 | 300.64 | 1.59e6 | 2.56 | 0.40 |

Closing the side faces removes about 18 % of the heat that enters the air
(the same share with the soil 20 K above the air). Most of the remaining heat
is advected out of the walls: the drag leaves about 0.5 m/s in the blanked
cells next to the walls. The advective path is not changed by this option.
Adding the momentum log law changes the wind beside the walls by less than
1 % in this case and leaves the heat budget unchanged to three digits.

## CTest
`terrain_side_wall_log_law` runs the deck (`add_test_r`; CTest sets
`time.max_step = 6`) and, with `KYNEMA_SGF_TEST_WITH_FCOMPARE`, compares
`plt00006` against the gold file. `terrain_side_wall_adiabatic` and
`terrain_side_wall_momentum_log_law` run the same deck with
`DragTempForcing.side_wall_treatment = adiabatic` and with
`DragForcing.side_wall_treatment = log_law` added. The abort tests
`terraindrag_side_wall_treatment_abort`,
`terraindrag_side_wall_needs_dragtempforcing_abort` and
`dragforcing_side_wall_treatment_abort` check the input checks. The closed
forms are pinned by the unit tests `WallsAndOperators/TerrainSideWallTest.*`
(`unit_tests/wind_energy/test_terrain_side_walls.cpp`), for x and y walls and
the three momentum diffusion operators.
