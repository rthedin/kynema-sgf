.. _inputs_ebdrag:

Section: EBDrag
~~~~~~~~~~~~~~~

``EBDrag`` represents solid bodies (buildings, structures, terrain features)
by drag source terms, like ``TerrainDrag``, but builds the bodies from an
AMReX EB2 geometry in place of a terrain file. It needs a build with
:cmakeval:`KYNEMA_SGF_ENABLE_EB`. The flow solver itself does not use
embedded boundaries: the bodies enter only through ``EBDragForcing`` and
``EBDragTempForcing``.

On every level, ``EBDrag`` builds the geometry given in the ``eb2`` namespace
and stores the solid fraction of each cell,

.. math::

   b = 1 - \phi_\mathrm{fluid},

in the field ``eb_blank``: 1 inside a body, 0 in the fluid and between 0 and
1 in cut cells. :math:`\phi_\mathrm{fluid}` is the EB2 volume fraction. The
field is written to plot files and can be used for refinement, for example
``tagging.body.type = FieldRefinement`` with ``tagging.body.field_name =
eb_blank``. It is built as each level is made, which includes restart, and
rebuilt after every regrid. It is not written to checkpoint files.

Each level is built on its own, so no EB coarsening is needed and any
refinement ratio works.

``EBDrag`` aborts with mesh mapping: the geometry is built on the uniform
mesh.

**Geometry inputs.** The ``eb2`` inputs are those of AMReX (``box``,
``cylinder``, ``plane``, ``sphere``, ``parser``, ``stl``); see the AMReX
documentation. For example, a solid box:

.. code-block:: none

   eb2.geom_type            = box
   eb2.box_lo               = 405.0 435.0 -100.0
   eb2.box_hi               = 575.0 565.0 150.0
   eb2.box_has_fluid_inside = 0

For ``box``, ``cylinder`` and ``sphere``, set ``*_has_fluid_inside = 0`` for a
solid body. For a ``parser`` function, the body is where the function is
positive. See the AMReX documentation for ``plane`` and ``stl``.

``EBDrag`` aborts when ``eb2.geom_type`` is missing, is ``all_regular`` (no
body), or is ``torus``: AMReX reads no ``torus_has_fluid_inside`` and builds
the torus solid outside the ring. Build a solid torus with ``parser``, for
example

.. code-block:: none

   eb2.geom_type       = parser
   eb2.parser_function = "60.0^2 - (sqrt((x-500.0)^2 + (y-500.0)^2) - 250.0)^2 - (z-200.0)^2"

**Accuracy of the solid fraction.** EB2 keeps one cut plane per cell.

- A body face that cuts a cell once gives the exact solid fraction.
- A body face that lies on cell faces gives exactly 1 and 0.
- Cells along an edge or corner of a box, where two or three faces cut,
  lose part of their solid volume. For a box with 3 to 4 cells across, the
  solid volume is 10.4 % low; on a mesh twice as fine it is 4.2 % low.
- A curved body converges at second order: a sphere with 10 cells per
  radius is 0.5 % low.
- Features thinner than about two cells can cut a cell more than twice. EB2
  then aborts with ``more than 2 cuts not supported``; set
  ``eb2.cover_multiple_cuts = 1`` to cover such cells.

For buildings, place the faces on cell faces where possible.

EBDragForcing
^^^^^^^^^^^^^

Momentum source, active when ``EBDragForcing`` is in
:input_param:`ICNS.source_terms`. It needs ``EBDrag`` in
:input_param:`incflo.physics`. For each component :math:`n`,

.. math::

   S_n = -C\,|\mathbf{u}|\,u_n\,b, \qquad
   C = \min\left(\frac{C_d}{\Delta z\,|\mathbf{u}|},\ \frac{1000}{\Delta z}\right),

with :math:`C_d` = :input_param:`EBDragForcing.drag_coefficient`. For
:math:`|\mathbf{u}| > C_d/1000` this is the linear relaxation
:math:`S_n = -(C_d/\Delta z)\,u_n\,b`. The form is that of the blanked-cell
drag of ``DragForcing``.

The source is explicit: inside a body :math:`u` decays by the factor
:math:`1 - (C_d/\Delta z)\,\Delta t` per step. The run aborts when
:math:`(C_d/\Delta z)\,\Delta t \ge 2`, where :math:`u` would grow without
bound. For :math:`1 < (C_d/\Delta z)\,\Delta t < 2`, :math:`u` changes sign
every step while it decays. The check covers this source alone: other sinks
in the same cells, such as ``DragForcing``, add to the rate. The wall model
below has its own check, which includes the drag.

.. input_param:: EBDragForcing.drag_coefficient

   **type:** Real, optional, default = 10.0

   Drag coefficient :math:`C_d` (m/s). Must be :math:`\ge 0`; a negative
   value aborts.

**Log-law wall model.** With :input_param:`EBDragForcing.wall_model` =
``log_law``, the cells next to the body surfaces also get the log-law
surface stress. A face between a cell with solid fraction :math:`b_c` and its
face neighbor with :math:`b_{nb}` is a wall face when

.. math::

   b_c \le \tfrac{1}{2} < b_{nb},

that is, the cell is mostly fluid and the neighbor mostly solid. Along a grid
line through a body surface the solid fraction crosses :math:`1/2` once, so
each surface is found in one cell per line. For a planar surface parallel to
the face, the distance from the surface to the fluid centroid of the cell is

.. math::

   h = \left(\frac{1 - b_c}{2} + 1 - b_{nb}\right) \Delta_d,

with :math:`\Delta_d` the cell size normal to the face. :math:`h` lies in
:math:`[\Delta_d/4,\ \Delta_d)`. It is :math:`\Delta_d/2` when the surface
lies on the face, :math:`(1 - b_c)\,\Delta_d/2` in a cut cell next to a solid
cell, and :math:`(3/2 - b_{nb})\,\Delta_d` in a fluid cell next to a cut
cell. The friction velocity and the sink on each velocity component
:math:`m` tangential to the face are

.. math::

   u_* = \frac{\kappa\,|\mathbf{u}_t|}{\ln(h/z_0)}, \qquad
   S_m = -\frac{u_*^2}{\Delta_d}\,\frac{u_m}{|\mathbf{u}_t|}
       = -\left(\frac{\kappa}{\ln(h/z_0)}\right)^2
         \frac{|\mathbf{u}_t|\,u_m}{\Delta_d},

with :math:`\mathbf{u}_t` the cell velocity tangential to the face,
:math:`z_0` = :input_param:`EBDragForcing.wall_roughness_length` and
:math:`\kappa` = :input_param:`ABL.kappa` (default 0.41). ``ABL.kappa`` is
read from the ``ABL`` namespace also without ``ABL`` physics; with it, the
same value is shared. :math:`u_*^2` is the
kinematic surface stress (m\ :sup:`2`/s\ :sup:`2`), and :math:`1/\Delta_d`
is the face area over the cell volume. The velocity normal to the face is not
changed. A cell with wall faces in several directions gets the sum of their
stresses. Faces on a non-periodic domain boundary are not wall faces: the
boundary condition of that face applies there.

With the wall model, the drag acts only in the mostly-solid cells,
:math:`b > 1/2`; in the mostly-fluid cells, :math:`b \le 1/2`, the log-law
stress stands for the body. Otherwise the drag of the solid part of a cut
cell, :math:`(C_d/\Delta z)\,b\,u`, would exceed the log-law stress many
times over (31 times at :math:`b = 1/2` for :math:`C_d` = 10 m/s,
:math:`|\mathbf{u}|` = 10 m/s, :math:`\Delta z` = 10 m and :math:`z_0` =
0.1 m), and the stress would depend on where the surface
sits in the cell.

The wall sink of component :math:`m` is :math:`-a_m |\mathbf{u}_t| u_m`,
with :math:`a_m = \sum (\kappa/\ln(h/z_0))^2/\Delta_d` over the wall faces
tangential to :math:`m`. Its linearized rate is :math:`2 a_m |\mathbf{u}_t|`.
With the wall model the run also aborts when, in any cell, the drag rate
:math:`(C_d/\Delta z)\,b` (for :math:`b > 1/2`) plus the largest
:math:`2 a_m |\mathbf{u}_t|`, times :math:`\Delta t`, is :math:`\ge 2`. As
for the drag, the wall sink reverses the tangential velocity in a step when
:math:`a_m |\mathbf{u}_t|\,\Delta t > 1`. The wall rate is at most
:math:`4 (\kappa/\ln 2.5)^2 |\mathbf{u}|/\Delta \approx 0.8\,|\mathbf{u}|/\Delta`,
so with an advective CFL number of 1 or less this limit is not reached. The
check needs a reduction over the cells, with an MPI reduction, each time the
source is evaluated.

**Limits of the wall model.**

- The wall distance and the stress direction assume surfaces parallel to the
  cell faces. On inclined and curved surfaces the staircase overestimates
  :math:`h` (by about a third on a 45° plane or a sphere) and splits the stress
  between faces: on a 45° plane, flow along the slope gets about 0.4 of the
  log-law stress (with :math:`z_0 = 0.05\,\Delta`). The EB2 boundary normal
  and area are not used.
- A body thinner than about one cell may have no cell with
  :math:`b > 1/2` and then gets no wall stress.
- The stress is taken from the first cell, at :math:`h \ge \Delta/4`. The
  log law holds for :math:`h \gg z_0`; the input check allows
  :math:`h/z_0` down to 2.5.
- The viscous and subgrid flux across the body face is not changed. With a
  turbulence model the computed flux :math:`\nu_t\,\partial u/\partial n`
  across the face adds to the log-law stress (with Smagorinsky,
  :math:`C_s = 0.135`, it is of the same size or larger).

.. input_param:: EBDragForcing.wall_model

   **type:** String, optional, default = ``none``

   ``none``: the drag alone; the answers are those without the wall model,
   bit for bit. ``log_law``: the log-law surface stress above, with the drag
   only in cells with :math:`b > 1/2`. Any other value aborts.

.. input_param:: EBDragForcing.wall_roughness_length

   **type:** Real, required with ``wall_model = log_law``

   Roughness length :math:`z_0` (m) of the body surfaces. Must be
   :math:`> 0` and less than 0.1 times the smallest cell size of level
   ``amr.max_level``, so that :math:`h/z_0 \ge 2.5`; other values abort, as
   does a missing value. Set with ``wall_model = none``, it aborts.

EBDragTempForcing
^^^^^^^^^^^^^^^^^

Temperature source, active when ``EBDragTempForcing`` is in
``Temperature.source_terms``. It needs ``EBDrag`` in
:input_param:`incflo.physics`. It relaxes the temperature inside the bodies
to a soil temperature :math:`T_0`:

.. math::

   S = -C\,(\theta - T_0)\,b, \qquad
   C = \min\left(\frac{C_d}{\Delta z\,|\mathbf{u}|},\ \frac{10}{\Delta z}\right),

with :math:`C_d` = :input_param:`EBDragTempForcing.drag_coefficient`. The
form is that of the blanked-cell term of ``DragTempForcing``. Unlike the
momentum source, it has no factor :math:`|\mathbf{u}|`, so the relaxation
rate :math:`C` is largest at rest and falls as :math:`1/|\mathbf{u}|`, and
:math:`C_d` has units of m\ :sup:`2`/s\ :sup:`2`. :math:`T_0` is
:input_param:`EBDragTempForcing.soil_temperature`, or, with
:input_param:`EBDragTempForcing.use_idw_soil_temp_model`, the
inverse-distance weighted mean of the point temperatures

.. math::

   T_0 = \frac{\sum_p w_p T_p}{\sum_p w_p}, \qquad
   w_p = \frac{1}{d_p + \epsilon},

with :math:`d_p` the distance from the cell center to point :math:`p` and
:math:`\epsilon` the machine epsilon.

The source is explicit. In a body at rest :math:`C = 10/\Delta z`, and the
run aborts when :math:`(10/\Delta z)\,\Delta t \ge 2`.

.. input_param:: EBDragTempForcing.drag_coefficient

   **type:** Real, optional, default = 1.0

   Coefficient :math:`C_d` (m\ :sup:`2`/s\ :sup:`2`). Must be :math:`\ge 0`.

.. input_param:: EBDragTempForcing.soil_temperature

   **type:** Real, optional, default = 300.0

   Constant soil temperature :math:`T_0` (K). Must be :math:`> 0`. Not used,
   and aborts if set, with
   :input_param:`EBDragTempForcing.use_idw_soil_temp_model`.

.. input_param:: EBDragTempForcing.use_idw_soil_temp_model

   **type:** Boolean, optional, default = false

   Use the inverse-distance weighted soil temperature.

.. input_param:: EBDragTempForcing.idw_x

   **type:** List of reals, required with ``use_idw_soil_temp_model``

   x coordinates (m) of the soil-temperature points. ``idw_x``, ``idw_y``,
   ``idw_z`` and ``idw_temp`` must have the same length of at least 1. Set
   without ``use_idw_soil_temp_model``, they abort.

.. input_param:: EBDragTempForcing.idw_y

   **type:** List of reals, required with ``use_idw_soil_temp_model``

   y coordinates (m) of the soil-temperature points.

.. input_param:: EBDragTempForcing.idw_z

   **type:** List of reals, required with ``use_idw_soil_temp_model``

   z coordinates (m) of the soil-temperature points.

.. input_param:: EBDragTempForcing.idw_temp

   **type:** List of reals, required with ``use_idw_soil_temp_model``

   Temperatures (K) at the points. Each must be :math:`> 0`.

**Inputs not carried over.** ``EBDragForcing.bc_forcing_time_factor``,
``EBDragTempForcing.bc_forcing_time_factor`` and the heat-flux model inputs
``EBDragTempForcing.use_heatflux_model``, ``surface_heatflux``,
``thermal_conductivity`` and ``boundary_layer_height`` of the development
branch are not inputs. Setting any of them aborts. On the development branch,
``EBDragForcing.bc_forcing_time_factor`` set the time scale of a relaxation
toward a log-law velocity; the log-law wall model above takes its place and
applies a stress instead.
