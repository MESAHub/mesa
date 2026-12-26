.. dev_TDC_QS_pulsation:

********************
dev_TDC_QS_pulsation
********************

This example follows two radial pulsation cycles of a quasi-star with
initial mass :math:`2.5\times10^5\,M_\odot`. It loads QUEST snapshot 1142
from ``mod_dir/1142_2p5d5_BH30.mod`` and resets the model number to zero.
The envelope uses cell velocities (``u_flag``), split/merge AMR and
``TDC_alpha_M = 4d0``. The one-time TDC remesh is disabled.

Set ``MESA_DIR`` to the MESA checkout, then run ``make`` and ``./rn``.
The run should stop with ``extras_finish_step`` and save ``mod_dir/final.mod``.

Star LNA
========

At model 350, Star LNA searches for the fundamental radial mode with
``star_LNA_solver = 'contour'``. The frequency range is 0.0001 to 0.0006
microhertz. The maximum eigenvector residual is ``2d-7``.

An incomplete or uncertain search triggers ``inverse_iteration`` before
output or a kick. The selected modes and work integrals go to ``LNA``.

The first selected mode sets the surface velocity to 5 km/s. Set
``star_LNA_kick_normalization = 'peak'`` to apply the same amplitude to
the largest absolute velocity in the envelope. With
``star_LNA_stop_after_run = .false.`` evolution continues after the kick.

Each cycle runs from one positive-to-negative crossing of the photospheric
velocity to the next. The first crossing starts the clock. The second
complete cycle gives the first measurement of the fractional change in
peak kinetic energy, ``KE_growth``. Set ``x_integer_ctrl(7) = 302`` for the
long calculation. After cycle 300, ``x_integer_ctrl(10)`` enables the
ionization diagnostics and profiles at every step in ``LOGS_last_cycles``.

The TDC section sets ``harmonic_dissipation_length_beta = 1``. The mixing and
dissipation length is therefore

.. math::

   \frac{1}{\Lambda}
   = \frac{1}{\alpha_{\rm MLT}H_P} + \frac{1}{\beta r}.

Timestep Resolution
===================

``x_integer_ctrl(8)`` requests :math:`N=600` timesteps per period. Once
the model number exceeds ``x_ctrl(13) = 249``, the additional timestep
limit before a measured period is

.. math::

   \Delta t_{\max} = \frac{\tau_{\rm dyn}}{N}.

After the first measured period, the limit becomes

.. math::

   \Delta t_{\max} = \frac{P}{N}.

The fallback ceiling from ``x_ctrl(18)`` is also applied, and the smaller value
is used. The supplied ``1d7`` second ceiling normally leaves the dynamical or
period resolution in control. Set ``x_ctrl(18) <= 0`` to disable the fallback,
or set ``x_integer_ctrl(8) <= 0`` to disable the period-based limit.

Temperature Gradient
====================

The calculation uses the :math:`dP_{\rm rad}/dm` form of the temperature
gradient with ``min_kap_for_dPrad_dm_eqn = 1d-8``. TDC uses the time-averaged
convective flux and the nonlinear luminosity correction. The radiative
gradient can change during Newton iterations.

With ``x_logical_ctrl(25) = .true.``, ``extras_start_step`` omits the
``equL`` residual from the convergence test while the model number is
below 10. The solver still includes the equation in the Newton step.

Surface Boundary
================

The surface uses the momentum boundary condition with
``floor_momentum_outer_BC_at_Prad = .false.``. After the kick, once the
comoving atmosphere has positive mass, ``x_logical_ctrl(26) = .true.``
switches ``atm_T_tau_opacity`` from ``'varying'`` to ``'fixed'``.
