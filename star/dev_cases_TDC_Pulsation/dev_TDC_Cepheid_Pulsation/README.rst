.. dev_TDC_Cepheid_Pulsation:

**************************
dev_TDC_Cepheid_Pulsation
**************************

This example loads a saved stellar model, removes the core, constructs a TDC
pulsation mesh, and applies a radial velocity perturbation from Star LNA. The
nonlinear hydrodynamic calculation then measures the period, growth rate,
radius variation, luminosity variation, and surface velocity of each cycle.
The example exports a GYRE model before the kick but does not run GYRE.

The supplied ``standard_he_dep.mod`` is the 6 M core helium burning model from
``dev_TDC_Cepheid_6M``. The supplied ``model_00000800.mod`` is the 80 M
star-top comparison model. Its commented load option is next to the active 6 M
option in ``inlist_pulses``. When selecting the 80 M model, also select the
commented GS98 opacity values and ``Zbase = 0.02d0``. The active center-removal
temperature is 7 MK.

The one-time TDC envelope remesh constructs 350 zones. This retains 250
mass-grid zones, reserves 50 zones next to the inner boundary, and adds 50
temperature-gradient refinement zones. The reserved inner cells decrease in
mass to ``max_center_cell_dq = 1d-7`` at the inner boundary.
``steps_before_remesh_for_TDC_pulsations`` selects its timing. A value of
``-1`` disables the remesh, ``0`` remeshes before the first step, and a
positive value remeshes after that many accepted steps. The supplied value is
``100``. A photo written before a deferred remesh retains the original target.
The remesh is not repeated by a photo written after the target.

The example turns off standard mesh adjustment after model 100. The
``restore_mesh_on_retry`` and ``num_steps_to_hold_mesh_after_retry`` controls
are listed but disabled, so changing ``okay_to_remesh`` on a restart takes
effect immediately. Enabling retry restoration can repeatedly suppress mesh
changes in a model that retries when the hold expires.

Hydrodynamic Variable
=====================

The ``&star_job`` namelist explicitly sets both velocity flags. The supplied
configuration uses ``v_flag``::

   new_v_flag = .true.
   new_u_flag = .false.

Swap these values to use ``u_flag``. Velocity time centering and artificial
viscosity are used only by the ``v_flag`` equations. Star LNA requires the
turbulent-pressure perturbation for the supplied TDC background when using
``u_flag``. The final ``u_flag`` section contains the PPISN metric split/merge
AMR scheme, including pressure reconstruction across child cells after a
split. The supplied calculation starts with
``okay_to_remesh = .true.`` and ``use_split_merge_amr = .false.``. Set
``use_split_merge_amr = .true.`` to use the PPISN split/merge scheme instead.

Star LNA
========

At model 200, Star LNA requests 15 radial modes with
``star_LNA_solver = 'contour'``. The search extends up to 8.75 microhertz.
An incomplete or uncertain search triggers ``inverse_iteration`` before
output or a kick. The selected modes and work integrals go to ``LNA``.

The first selected mode sets the surface velocity to 5 km/s. Set
``star_LNA_kick_normalization = 'peak'`` to apply the same amplitude to
the largest absolute velocity in the envelope. With
``star_LNA_stop_after_run = .false.`` evolution continues after the kick.

With ``star_LNA_solver = 'inverse_iteration'``, Star LNA uses
DGGEV to compute the full spectrum. It recovers candidate eigenvectors
in parallel on the original banded equations, checks candidates in
frequency order and requests more if a mode fails the selection criteria.
If inverse iteration cannot separate two roots or fails to converge,
the calculation stops before the kick.

To have DGGEV compute all right eigenvectors of the reduced equations,
set ``star_LNA_solver = 'dense'`` in ``inlist_pulses``.

Both reduced solvers measure the bandwidth of the algebraic block after
partitioning the equations. Star LNA factors this block once with DGBSVX.
OpenMP parallelizes the solves and assembly of the reduced matrices.
It uses DGESVX if the band factors need as many rows as a dense matrix or
if DGBSVX reports a singular or ill-conditioned block.

To compare solvers, use separate runs from the same saved model with
``star_LNA_stop_after_run = .true.``. Check that the pre-kick profiles
agree, then compare the periods, growth rates and residuals in
``LNA/star_LNA_period_growth.data`` by mode. The terminal reports wall
times for the contour search or the reduced solve stages, followed by
the total time including output.

The supplied inlist sets ``harmonic_dissipation_length_beta = 0``, giving
``Lambda = mixing_length_alpha*Hp``. For a positive value ``beta``, the
mixing and dissipation length is

.. math::

   \frac{1}{\Lambda}
   = \frac{1}{\alpha_{\rm MLT}H_P} + \frac{1}{\beta r}.

Pre-kick Export
================

At ``star_LNA_model_number``, ``extras_start_step`` writes
``profile_pre_kick.data`` and ``profile_pre_kick.gyre.data`` in the run
directory. The writes require ``star_LNA_flag``. They occur before the driver
calls Star LNA and applies any velocity perturbation, so both files describe the
background used for the saved modes in ``LNA``. An export failure stops
the calculation before the kick. This hook covers the scheduled analysis,
not the startup analysis selected by a negative ``star_LNA_model_number``.

The GYRE file uses schema 133 with the TDC background columns. It keeps
the envelope surface, with no artificial center or atmosphere extension.
Its innermost point is the stored face ``r(nz)``, not the excised boundary
``R_center``. The MESA profile header records ``R_center``; check their
separation before comparing the inner boundary conditions. The explicit
export does not require
``write_pulse_data_with_profile``. Ordinary profile output is unchanged.
These named files are replaced when a new run reaches the scheduled kick;
retain them together with that run's ``LNA`` directory and inlist.

Schema 133 has 52 point values. It includes the TDC closure derivatives,
the pressure-gradient ratio used for dynamical Ledoux normalization, and
the thermal neutrino cooling rate and its temperature and density derivatives.
A compatible GYRE reader reconstructs the harmonic mixing length when
``beta > 0``.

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
