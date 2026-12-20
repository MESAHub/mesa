.. dev_TDC_QS_pulsation:

********************
dev_TDC_QS_pulsation
********************

This example loads the quasi-star model ``1180.mod`` and resets the model
number to zero. The envelope uses cell velocities (``u_flag``), split/merge
AMR and ``TDC_alpha_M = 3d0``. The one-time TDC remesh is disabled.

Star LNA
========

At model 400, Star LNA requests 15 radial modes with
``star_LNA_solver = 'contour'``. The search extends up to 0.0203 microhertz.
Mode 9 has log kinetic energy growth per cycle just below -5 and mode 15
has about -8.91. The lower cut of ``-9.25d0`` includes these damped modes.
The first-mode threshold remains ``-3d0``. The maximum residual is
``2d-7``. The previous settings of ``-5d0`` and ``1d0`` for the lower cut
and residual limit admitted several poorly resolved high-frequency modes.

An incomplete or uncertain search triggers ``inverse_iteration`` before
output or a kick. The selected modes and work integrals go to ``LNA``.

The first selected mode sets the surface velocity to 5 km/s. Set
``star_LNA_kick_normalization = 'peak'`` to apply the same amplitude to
the largest absolute velocity in the envelope. With
``star_LNA_stop_after_run = .false.`` evolution continues after the kick.

The TDC section sets ``harmonic_dissipation_length_beta = 1``. The mixing and
dissipation length is therefore

.. math::

   \frac{1}{\Lambda}
   = \frac{1}{\alpha_{\rm MLT}H_P} + \frac{1}{\beta r}.

Timestep Resolution
===================

``x_integer_ctrl(8)`` sets the requested number of timesteps per period. Once
the model number exceeds ``x_ctrl(13)``, if this value is ``N``, the additional
timestep limit before a measured period is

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

The default calculation uses the standard MESA temperature-gradient equation.
Set ``use_dPrad_dm_form_of_T_gradient_eqn = .true.`` to use the
``dPrad/dm`` form.
The associated opacity floor and flux-limiting controls are
listed in the temperature-gradient section. ``convergence_ignore_equL_residuals``
is included there as a commented option, and
``make_gradr_sticky_in_solver_iters`` controls the MLT radiative-gradient
branch during Newton iterations. With ``x_logical_ctrl(25) = .true.``,
``run_star_extras`` ignores the residual for the first ten models and includes
it afterward. Set the control false before enabling the native convergence
option.

Surface Boundary
================

The momentum outer boundary condition uses
``floor_momentum_outer_BC_at_Prad = .true.``. It applies

.. math::

   P_{\rm bc} \leftarrow \max\left(P_{\rm bc},\frac{aT_{\rm bc}^4}{3}\right)

before evaluating the momentum boundary condition. This prevents the
atmosphere from imposing a negative gas pressure. It is separate from
``min_kap_for_dPrad_dm_eqn``, which floors the face opacity in the
temperature-gradient equation.

Last-Updated: 2026-08-27 by Ebraheem Farag
