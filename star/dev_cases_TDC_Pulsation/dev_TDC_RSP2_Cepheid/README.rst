.. dev_TDC_RSP2_Cepheid:

********************
dev_TDC_RSP2_Cepheid
********************

The active input is the RR Lyrae model from the test suite,
``rsp_RR_Lyrae_cycle0.mod``. The example uses RSP2 with face velocities
(``v_flag``). It disables remeshing on load and includes the RSP2
perturbations in Star LNA.

Star LNA
========

At model 200, Star LNA requests 15 radial modes with
``star_LNA_solver = 'contour'``. The search extends up to 120 microhertz.
An incomplete or uncertain search triggers ``inverse_iteration`` before
output or a kick. The selected modes and work integrals go to ``LNA``.

The first selected mode sets the surface velocity to 5 km/s. Set
``star_LNA_kick_normalization = 'peak'`` to apply the same amplitude to
the largest absolute velocity in the envelope. With
``star_LNA_stop_after_run = .false.`` evolution continues after the kick.

Separate fixed-surface check
----------------------------

In a copy of this case, use ``use_fixed_vsurf_outer_BC = .true.``,
``fixed_vsurf = 0d0`` and ``star_LNA_kick_normalization = 'peak'``.
For the three-mode check set ``star_LNA_num_modes = 3``,
``star_LNA_max_mode_frequency_uHz = 50d0`` and
``star_LNA_max_eigenvector_residual = 1d-8``. The first mode has
zero velocity and displacement at the surface. Its 5 km/s maximum
is at zone 21. The standard case keeps the moving boundary.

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
is used. The supplied ``1d6`` second ceiling normally leaves the dynamical or
period resolution in control. Set ``x_ctrl(18) <= 0`` to disable the fallback,
or set ``x_integer_ctrl(8) <= 0`` to disable the period-based limit.

Temperature Gradient
====================

The example uses the ``dPrad/dm`` form of the temperature-gradient
equation with ``use_dPrad_dm_form_of_T_gradient_eqn = .true.``.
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
