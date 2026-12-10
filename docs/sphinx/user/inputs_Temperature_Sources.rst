.. _inputs_temperature_sources:
   
Section: Temperature Sources
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   
.. input_param:: temperature.source_terms

   **type:** String(s), optional
   
   Activates source terms for the energy equations. These strings can be 
   entered in any order with a space between
   each. Please consult the :doc:`../doxygen/html/index` for a
   comprehensive list of all energy source terms available. Note that the
   following input arguments specific to each source term will only be active
   if the corresponding source term (the root name) is listed in 
   :input_param:`temperature.source_terms`.

.. input_param:: DragTempForcing.drag_coefficient

   **type:** Real, optional

   This value specifies the coefficient for the forcing term in the immersed boundary forcing method. It is currently
   recommended to use the default value to avoid initial numerical stability. 

.. input_param:: DragTempForcing.soil_temperature

   **type:** Real, optional, default = 300.0

   Temperature (K) toward which ``DragTempForcing`` relaxes the blanked
   (terrain) cells, unless :input_param:`DragTempForcing.blank_follow_fluid`
   is on. With :input_param:`DragTempForcing.side_wall_treatment` ``=
   log_law`` it is also the temperature of the side walls, with or without
   ``blank_follow_fluid``, and must then be set: the run aborts without it.

.. input_param:: DragTempForcing.bc_forcing_time_factor

   **type:** Real, optional, default = 5.0

   This value modifies the time scale of the BC forcing component of DragTempForcing relative to
   the time step size.

.. input_param:: DragTempForcing.blank_follow_fluid

   **type:** Boolean, optional, default = false (true with
   :input_param:`TerrainDrag.wall_treatment` ``= improved``)

   Relaxes the blanked (terrain) cells toward the temperature of the cell
   above them instead of ``DragTempForcing.soil_temperature``.
   Held at the soil temperature under air of another temperature, the
   blanked column conducts heat through its top face into the drag cell, a
   surface heat flux on top of the one the drag-cell forcing sets. With this
   option no gradient forms across the blanked face. The relaxation is
   integrated exactly over the time step,

   .. math::

      S = -\frac{1 - e^{-C_d \Delta t}}{\Delta t}\,(\theta_k - \theta_{k+1}),
      \qquad
      C_d = \min\left(\frac{c_d}{\Delta z\,|\mathbf{u}|}, \frac{10}{\Delta z}\right),

   with :math:`c_d` = :input_param:`DragTempForcing.drag_coefficient`. This
   is the rate the blanked cells already use with the soil temperature, so
   :math:`c_d` carries units of m\ :sup:`2`/s and the 10 of the cap
   units of m/s. With the cap, the explicit rate reaches 2 per step at
   :math:`\Delta z` = 5 m and :math:`\Delta t` = 1 s, which the exact
   integration keeps bounded. The drag cells are not changed. The target is the
   cell directly above, so on slopes a blanked cell next to the air on its
   side still follows the cell above it.

.. input_param:: DragTempForcing.side_wall_treatment

   **type:** String, optional, default = ``open``

   Treatment of the vertical (x and y) faces between a fluid cell and a
   blanked (terrain) cell in the temperature equation. The drag cells of
   ``TerrainDrag`` are found only above a blanked cell, so the walls of steep
   terrain and buildings have no wall model of their own.

   - ``open``: unchanged behaviour. The resolved diffusion conducts heat
     between the blanked cells and the air beside them. The blanked cells are
     held near :input_param:`DragTempForcing.soil_temperature`, or follow the
     cell above them with :input_param:`DragTempForcing.blank_follow_fluid`.
   - ``adiabatic``: the diffusion coefficient of these faces is set to zero,
     so no heat is conducted through the side walls.
   - ``log_law``: the faces are closed as with ``adiabatic``, and each fluid
     cell next to a side wall receives a neutral log-law heat flux toward the
     soil temperature :math:`T_s`. With the wall distance
     :math:`d = \Delta n / 2` and the velocity parallel to the wall
     :math:`U_p` in that cell,

     .. math::

        u_* = \frac{\kappa U_p}{\ln(d / z_0)}, \qquad
        q = \frac{\kappa u_* (T_s - \theta)}{\ln(d / z_0)}, \qquad
        R = \sum_{\text{walls}} \frac{\kappa^2 U_p}{\ln^2(d / z_0)\,\Delta n},

     and the relaxation over the time step is written in exponential form,
     :math:`S = (1 - e^{-R \Delta t})\,(T_s - \theta) / \Delta t`, which is
     exact with the Godunov scheme and bounded (first order) with the MOL
     predictor-corrector.
     :math:`z_0` is ``terrainz0`` floored at :math:`10^{-4}` m and is also used
     for heat; :math:`\ln(d / z_0)` is floored at 1; :math:`\kappa` is
     :input_param:`ABL.kappa`. No stability correction is applied: the
     Monin-Obukhov functions are written for a wall normal to gravity.
     Limits: :math:`z_0` is that of the fluid cell's own column, not of the
     wall, and serves as thermal roughness, which gives a larger flux than a
     thermal roughness below :math:`z_0`; where :math:`d < e\,z_0` the cell
     centre is inside the roughness layer and the floor caps the exchange
     coefficient at :math:`\kappa^2`; the flux vanishes with :math:`U_p`, so
     free convection along a heated wall in still air is not represented.
     :input_param:`DragTempForcing.soil_temperature` must be set. It is a
     fixed wall temperature: the walls do not follow a ground cooling or
     heating set with ``ABL.surface_stability_type``, so in a cooled stable
     boundary layer they keep heating the air beside them.

   The z faces are not changed by any value: the top face of the blanked
   column is handled by :input_param:`DragTempForcing.blank_follow_fluid`.
   Faces on a non-periodic domain boundary are not treated as walls. Values
   other than ``open`` need ``TerrainDrag`` and ``DragTempForcing`` in
   ``Temperature.source_terms``, and are not available with ``OceanWaves``;
   ``log_law`` is not available with mesh mapping. Any other value aborts.
   The option is read with the temperature equation only. Heat carried by
   advection through the side faces is not changed by this option. The
   option is meant for steep terrain and buildings: on a resolved gentle
   slope the staircase of blanked cells has vertical faces that are mesh
   artefacts, and ``log_law`` adds an exchange on them as well. The momentum
   counterpart is :input_param:`DragForcing.side_wall_treatment`; the two
   are set independently.


The following list of inputs are used with the `Temperature.source_terms = PerturbationForcing` option to add perturbation to the 
temperature field to generate flow structures for LES when the inflow data is coarse or uniform flow condition. Not 
recommended for use with RANS models. 

.. input_param:: PerturbationForcing.start

   **type:** Real, mandatory

   Start location of the perturbation box 

.. input_param:: PerturbationForcing.end

   **type:** Real, mandatory

   End location of the perturbation box 

..  input_param:: PerturbationForcing.pert_amplitude

   **type:** Real, optional 

   Amplitude of temperature perturbation 

..  input_param:: PerturbationForcing.time_steps 

   **type:** Real, optional 

   Separation time between applying perturbations. A high value may dampen the flow structures 
   and a small value may cause numerical instability. 