# eb_drag_box_amr_surface

## Purpose
Regression test of `FieldRefinement` with `grad_error` on `eb_blank`, a field
declared without a fill operator (`EBDrag` computes its ghost cells itself).
Level 1 is tagged on the surface of the building only, where `eb_blank`
changes, instead of the whole building volume as in `eb_drag_box_amr`. The
grids are remade every 2 steps, so the tagging runs at the mesh creation and at
each regrid. Before the fix, the gradient tagging called `Field::fillpatch` on
`eb_blank` and the run stopped with a segmentation fault while creating the
mesh.

## Files
- `eb_drag_box_amr_surface.inp`: `eb_drag_box_amr.inp` with
  `tagging.body.grad_error = 1.0e-3` in place of `tagging.body.field_error`.
  ABL settings of `abl_godunov` on 32 x 32 x 16 cells of 31.25 m (15.625 m on
  level 1), the box 405-575 m x 435-565 m x 0-150 m (`eb2.geom_type = box`) and
  two soil-temperature points at 296 K and 304 K.

## Data and acknowledgements
No external data are used.

## How to run
```
kynema_sgf eb_drag_box_amr_surface.inp
```
The build needs `KYNEMA_SGF_ENABLE_EB=ON`.

## Expected Results
These were seen in a CTest run on 4 ranks; the CTest compares plot files only.

- Level 1 holds 9216 cells (7.0 % of the domain) at every regrid: the faces
  of the building and the fluid cells next to them. The building is only a
  few level-0 cells across, so on this grid the surface band is larger than
  the 3840 cells that `field_error` tags in `eb_drag_box_amr`; on a finer
  base grid the surface band is the smaller of the two.
- With the code before the fix the run stops with a segmentation fault at
  "Creating mesh".

## CTest
`eb_drag_box_amr_surface`: regression test (6 steps, plot file compared with
`fcompare` when golds are used). Registered with `KYNEMA_SGF_ENABLE_EB=ON`.
