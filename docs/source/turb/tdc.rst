Time-dependent convection
=========================

Suppose the luminosity through a convective layer drops until radiation
can carry it through a stable temperature gradient. In steady
:doc:`mixing-length theory <mlt>` the convective velocity immediately
vanishes. In time-dependent convection (TDC), buoyancy first has to brake
the moving fluid. The flow can carry heat inward while it slows down.

Turbulent kinetic energy
------------------------

The specific turbulent kinetic energy :math:`e_{\rm t}` determines the
turbulent velocity :math:`w` and the convective velocity :math:`v_{\rm c}`,

.. math::

   w = \sqrt{e_{\rm t}}, \qquad v_{\rm c} = \sqrt{\frac{2}{3}}\,w.

As a mass shell expands, turbulent pressure :math:`P_{\rm t}` does work
and the density :math:`\rho` decreases. Shear supplies energy at a rate
:math:`\epsilon_q` per unit mass. The net rate :math:`C=S-D` combines
the signed buoyancy source :math:`S` and the dissipation rate :math:`D`.
In the local limit the luminosity :math:`L_{\rm t}` associated with
transport of turbulent kinetic energy between shells vanishes. The
energy equation reduces to

.. math::

   \frac{D e_{\rm t}}{Dt}
   + P_{\rm t}\frac{D\rho^{-1}}{Dt}
   = \epsilon_q + C.

Here :math:`P_{\rm t}=\alpha_{p_{\rm t}}\rho e_{\rm t}` includes the
coefficient for pressure work. The momentum equation has a separate
control, :ref:`reference/controls:mlt_Pturb_factor`. We use the notation of |MESA VI|,
Section 3, with the coefficient normalizations and shear term of
`Farag et al. (2026) <https://doi.org/10.3847/1538-4357/ae4de4>`__,
Section 2. For pressure :math:`P` and gravity :math:`g`, the pressure
scale height is :math:`H_P=P/(\rho g)`, denoted by :math:`h` in both
papers. The mixing length is :math:`\Lambda=\alpha H_P`, where
:math:`\alpha` is the mixing-length parameter.

The sign of the buoyancy term depends on the superadiabaticity
:math:`\mathcal{Y}=\nabla_T-\nabla_{\rm L}`. Here
:math:`\nabla_T=d\ln T/d\ln P` is the temperature gradient and
:math:`\nabla_{\rm L}` is the :doc:`gradient for neutral buoyancy <overview>`.
In a homogeneous, hydrostatic layer
:math:`\nabla_{\rm L}=\nabla_{\rm ad}`. Buoyancy accelerates a displaced
element for positive :math:`\mathcal{Y}` and brakes it for negative
:math:`\mathcal{Y}`.

For each trial gradient MESA evaluates the coefficients
:math:`\xi_0,\xi_1,\xi_2` at the current stellar state and holds them
fixed over the timestep :math:`\Delta t`. Let :math:`w_0` be the
starting turbulent velocity.
Substituting :math:`D e_{\rm t}/Dt=2w\,Dw/Dt` and dividing by :math:`w`
where it is positive gives

.. math::

   2\frac{Dw}{Dt}=\xi_0+\xi_1w+\xi_2w^2, \qquad w(0)=w_0.

If the flow first comes to rest at the extinction time :math:`t_{\rm ext}`,
:math:`e_{\rm t}=0` solves the energy equation for the rest of the step.
The division by :math:`w` excludes this solution, so MESA stops the
analytic velocity solution at its first zero. A flow starting from rest
with :math:`\xi_0>0` begins growing immediately. Holding the trial
gradient fixed precludes locating a change of stability within the step.

The luminosity equation
-----------------------

At a face of radius :math:`r` enclosing mass :math:`m`, the stellar solver
supplies the luminosity :math:`L`. TDC finds the gradient that lets
radiation and convection carry it together,

.. math::

   L=L_{\rm rad}+L_{\rm conv}, \qquad
   L_{\rm rad}=L_0\nabla_T, \qquad
   L_0=\frac{16\pi acGmT^4}{3\kappa P}.

Here :math:`a` is the radiation constant, :math:`c` the speed of light,
:math:`G` the gravitational constant and :math:`\kappa` the opacity.
Radiation alone would require :math:`\nabla_{\rm rad}=L/L_0`.

Radiative losses reduce the temperature contrast of a rising element.
For :math:`\mathcal{Y}>0` the default
:ref:`reference/controls:include_mlt_corr_to_TDC` uses the Cox
:doc:`MLT efficiency <mlt>` :math:`\Gamma` to account for this loss.
The difference between the surrounding gradient and the element's
gradient is then :math:`\mathcal{Y}_{\rm env}=\mathcal{Y}\Gamma/(1+\Gamma)`.
For :math:`\mathcal{Y}\leq0` or with the correction off,
:math:`\mathcal{Y}_{\rm env}=\mathcal{Y}`.

Let :math:`w_{\rm flux}` be the turbulent speed used for heat transport.
With specific heat at constant pressure :math:`c_P` and convective
flux coefficient :math:`\alpha_c`, the convective luminosity is

.. math::

   L_{\rm conv}=4\pi r^2\alpha\alpha_c\rho c_P T
                 \,w_{\rm flux}\mathcal{Y}_{\rm env}
               =c_0w_{\rm flux}\mathcal{Y}_{\rm env}.

Here :math:`c_0=4\pi r^2\alpha\alpha_c\rho c_P T`. When
:math:`c_0w_{\rm flux}>0`, a negative :math:`\mathcal{Y}` gives an
inward convective luminosity. Radiation then carries more than
the net outward luminosity, so :math:`\nabla_T>\nabla_{\rm rad}`.

.. dropdown:: Velocity coefficients and MESA controls

   In the velocity equation, the three coefficients describe acceleration,
   linear damping or driving, and turbulent dissipation. With the optional
   enthalpy limiter off, they are

   .. math::

      \begin{aligned}
      \xi_0 &= \alpha\alpha_s\frac{c_P T}{H_P}
                   \nabla_{\rm ad}\mathcal{Y}_{\rm env}+\frac{\epsilon_q}{w},\\
      \xi_1 &=-\frac{4\sigma T^3}{\rho^2 c_P\kappa}
                   \left(\frac{\alpha_r}{\Lambda}\right)^2
              -\alpha_{p_{\rm t}}\rho\frac{\Delta(\rho^{-1})}{\Delta t},\\
      \xi_2 &=-\frac{\alpha_d}{\Lambda}.
      \end{aligned}

   Here :math:`\sigma=ac/4` is the Stefan-Boltzmann constant. Expansion
   reduces the turbulent speed and compression can increase it. For a
   radial fluid velocity :math:`v`, eddy viscosity gives
   :math:`\epsilon_q/w=(4/3)\alpha_m\Lambda(\partial v/\partial r-v/r)^2`.
   MESA computes this coefficient directly, so shear can drive a flow
   from rest.

   Each coefficient in the first column is the base value times its
   :ref:`inlist control <reference/controls:TDC options>` (Farag et al.
   2026, Table 1). For example, ``TDC_alpha_C = 1`` gives
   :math:`\alpha_c=1/\sqrt{6}` as in Equation (7) of |MESA VI|.

   .. csv-table::
      :header: "Coefficient", "Base value", "Control", "Default control"

      :math:`\alpha`, 1, ``mixing_length_alpha``, 2
      :math:`\alpha_s`, :math:`1/\sqrt{6}`, ``TDC_alpha_S``, 1
      :math:`\alpha_c`, :math:`1/\sqrt{6}`, ``TDC_alpha_C``, 1
      :math:`\alpha_d`, :math:`(8/3)\sqrt{2/3}`, ``TDC_alpha_D``, 1
      :math:`\alpha_r`, :math:`2\sqrt{3}`, ``TDC_alpha_R``, 0
      :math:`\alpha_{p_{\rm t}}`, 2/3, ``TDC_alpha_Pt``, 0
      :math:`\alpha_m`, 1, ``TDC_alpha_M``, 0

   The :ref:`reference/controls:alt_scale_height_flag` option can limit
   the scale height used to set :math:`\Lambda`. A positive
   :ref:`reference/controls:harmonic_dissipation_length_beta` overrides
   this option. TDC then uses :math:`\alpha=\Lambda/H_P` with the limited
   length and the usual :math:`H_P=P/(\rho g)`.

   In hydrodynamic models :ref:`reference/controls_dev:TDC_use_dynamical_gradL` can modify
   the neutral gradient. See that control for restrictions on its use
   with the Ledoux criterion and velocity time centering. The control
   :ref:`reference/controls_dev:use_TDC_enthalpy_flux_limiter` limits
   the positive buoyancy term.

   The local turbulent energy equation determines the velocity.
   :ref:`reference/controls:TDC_include_eturb_in_energy_equation` controls
   the contribution of turbulence to the stellar energy equation.

The final speed and the mean speed
----------------------------------

By default, TDC uses the mean speed :math:`w_{\rm flux}=\overline w`
for heat transport during both growth and decay. If the flow
stops during the step, the integral ends at :math:`t_{\rm ext}` but
the denominator remains the full timestep,

.. math::

   \overline w=\frac{1}{\Delta t}\int_0^{\Delta t}w(t)\,dt,\qquad
   \overline L_{\rm conv}=c_0 \mathcal{Y}_{\rm env}\overline w .

For example, take a constant braking rate with
:math:`w(t)=w_0\max(0,1-t/t_{\rm ext})`. If
:math:`t_{\rm ext}<\Delta t`, the area under the velocity curve is
:math:`w_0t_{\rm ext}/2`. Thus :math:`\overline w>0` while the final
speed is zero.

.. figure:: tdc_decay.png
   :width: 590px
   :align: center
   :alt: The turbulent speed falls to zero before the end of the step. Its mean remains positive.

   The shaded triangle gives the integral of the speed in units of
   :math:`w_0\Delta t`. The dashed line has the same area underneath it.
   The braking rate determines the extinction time.

The routine ``eval_Af`` uses ``A`` for :math:`w` and ``Af`` for
:math:`w(\Delta t)`. The two convective velocities in a profile
are in :math:`{\rm cm\,s^{-1}}`.

* ``mlt_vc_eff`` gives :math:`\sqrt{2/3}\,w_{\rm flux}` for heat transport.
  A speed limit applies to the mean during the search. With instantaneous
  flux, ``set_TDC`` can limit the speed and update :math:`\mathcal{Y}` after the
  search. With ``TDC_alpha_C = 0``, the effective speed is zero and
  radiation carries the luminosity.
* ``mlt_vc`` gives the final convective speed. It supplies the starting
  speed for the next step and sets the local chemical diffusivity
  :math:`D_{\rm conv}=\Lambda v_{\rm c}/3` by default.

With averaged heat flux, :ref:`reference/controls:TDC_use_time_averaged_mixing`
can use the same mean speed for chemical mixing. In the example above,
the final velocity vanishes but the mean gives a positive diffusivity.
MESA sets this coefficient before the stellar solve and holds it fixed
during Newton iterations. A change in stability during the solve can
therefore change the heat flux while leaving the diffusivity unchanged.
With instantaneous flux or ``TDC_alpha_C = 0``, mixing uses the final speed.

The profile column ``mlt_Y_face`` gives the TDC solution for
:math:`\mathcal{Y}`. Averaging changes the luminosity equation and can therefore
change the gradient and final speed. The control applies to local TDC
and has no effect on steady MLT, RSP or RSP2.

The nonlinear luminosity correction
-----------------------------------

At each stellar trial, TDC solves for :math:`\mathcal{Y}` at the current
luminosity, temperature and density. A large Newton correction to the
luminosity can leave :math:`\mathcal{Y}` nearly unchanged if the temperature
and density corrections cancel its effect. To predict the change in
:math:`\mathcal{Y}`, the solver therefore uses the Newton corrections
:math:`\Delta x_{i,\rm N}` to all the structure variables at the face and
in the neighboring cells,

.. math::

   \Delta\mathcal{Y}_{\rm N} =
   \sum_i \frac{\partial\mathcal{Y}}{\partial x_i}\Delta x_{i,\rm N}.

Let :math:`F(\mathcal{Y})=L_{\rm rad}+L_{\rm conv}` be the luminosity
curve with the face coefficients held fixed. The Newton step already
includes the tangent to this curve. The extra luminosity is

.. math::

   F(\mathcal{Y}+\Delta\mathcal{Y}_{\rm N})-F(\mathcal{Y})
   - F'(\mathcal{Y})\,\Delta\mathcal{Y}_{\rm N}.

This difference vanishes for a linear radiative relation. It can be
large when the proposed change in gradient extinguishes convection.
If :math:`\mathcal{Y}\leq 0 < \mathcal{Y}+\Delta\mathcal{Y}_{\rm N}`,
extrapolating from braking to growth can overestimate the convective
luminosity. The solver keeps the ordinary Newton step at that face.

At fixed density and composition, an extra outward luminosity
:math:`\delta L_k` at face :math:`k` changes the temperature of cell
:math:`k` according to

.. math::

   \delta\ln T_k =
   \frac{\theta_k \Delta t}{\Delta m_k c_{V,k} T_k}
   (\delta L_{k+1} - \delta L_k).

Here :math:`\theta_k` is the weight of the trial luminosity in the energy
equation. It is one without time centering. The two cell temperatures
set the gradient at their common face. Linearizing this response at the
proposed gradient couples each face to its two neighbors. The solver
uses one tridiagonal solve to update the luminosity and temperature
corrections together. Each trial then evaluates the full stellar equations
and solves for :math:`\mathcal{Y}` as usual.

When :ref:`reference/controls:use_superad_reduction` divides
:math:`\nabla_{\rm rad}-\nabla_{\rm L}` by a fixed factor, the solver uses
the second TDC solution. It multiplies the luminosity increment and both
slopes by that factor to recover stellar luminosities. If the factor
varies with the trial, the solver keeps the ordinary Newton correction.

The solver keeps the ordinary Newton correction at a face if the luminosity
slope is nonpositive at either gradient. For instantaneous flux it also
keeps the ordinary correction if the velocity cap applies at either
gradient. For averaged flux the luminosity equation already includes the cap.

Set :ref:`reference/controls:turb_use_nonlinear_L_correction`
to ``.false.`` to apply the Newton correction directly to the luminosity.
The independent control :ref:`reference/controls:TDC_use_time_averaged_convective_flux`
selects the mean speed when true and :math:`w_{\rm flux}=w(\Delta t)` when false.

Coupling the luminosity correction to composition
-------------------------------------------------

During rapid burning, a small temperature change can alter the nuclear
heating appreciably. By default :ref:`reference/controls:turb_couple_L_to_composition`
allows the solver to include the abundance response in the nonlinear
luminosity correction. This requires abundance equations in the stellar solve.
For TDC it also requires :ref:`reference/controls:turb_use_nonlinear_L_correction`.
See :ref:`turb/mlt:The nonlinear luminosity correction` for steady MLT.

The tridiagonal solve above gives the extra changes :math:`z` in
:math:`L` and :math:`\ln T` at fixed composition. With composition coupling
enabled, the solver checks how these changes affect the energy balance.

Let :math:`R_{E,k}` be the scaled energy residual in cell :math:`k` and
:math:`J_{E,k}` its row in the stellar Jacobian. The ordinary Newton
step :math:`p` satisfies :math:`R_{E,k}+J_{E,k}p\simeq 0`. Adding
:math:`z` leaves a predicted residual :math:`J_{E,k}z`. The solver
includes the abundance response if any cell satisfies

.. math::

   |J_{E,k}z| >
   \max\left(\epsilon_{\rm max},\,
       |R_{E,k}| + \sum_j |J_{E,kj}p_j|\right).

Here :math:`\epsilon_{\rm max}` is the current maximum residual tolerance.
The sum includes all variables in the cell and its two neighbors.
Taking absolute values before summing accounts for large terms that
nearly cancel during burning.

In that case the solver starts from the original Newton step and uses
the energy and abundance rows to compute the extra changes in
:math:`L`, :math:`\ln T` and :math:`X_i` together. It reuses the TDC
luminosity and slope at the proposed gradient. The extra changes
satisfy :math:`\sum_i\delta X_i=0` in each cell.

If a trial fails the line search, the solver can also correct the
abundances at fixed structure before shortening the step. A face with
zero mixing separates two regions that the solver can treat in parallel.
The corrected trial must pass the same residual test. The solver
then takes another Newton iteration before accepting the model.

Root selection
--------------

For each trial :math:`\mathcal{Y}`, TDC evolves :math:`w` from the same
starting velocity :math:`w_0`. The routine
``compute_Q_with_coeffs`` evaluates the luminosity residual

.. math::

   Q(\mathcal{Y})=L-L_0(\nabla_{\rm L}+\mathcal{Y})
                        -c_0w_{\rm flux}(\mathcal{Y})\mathcal{Y}_{\rm env}.

The required gradient satisfies :math:`Q=0`. The sign of
:math:`Q(0)=L-L_0\nabla_{\rm L}` fixes the sign of the solution.
For positive :math:`\mathcal{Y}`, a steeper gradient increases both
the radiative and convective luminosities. For negative :math:`\mathcal{Y}`,
stronger braking can reduce the speed so rapidly that several gradients
give the same luminosity.

The following example uses the scaled coefficients in ``check_TDC_zero_start``
in ``turb/test/src/test_turb.f90``. Let :math:`x=-\mathcal{Y}>0`. The initial speed
and braking rate give :math:`c_0w(t)/L_0=\max(0,2-xt/(2\Delta t))`.
For :math:`Q(0)/L_0=-4.375` the residual becomes

.. math::

   \frac{Q}{L_0}=x\left(1+\frac{c_0w_{\rm flux}}{L_0}\right)-4.375.

.. figure:: tdc_roots.png
   :width: 720px
   :align: center
   :alt: The instantaneous residual has three zeros. The mean gives one zero for the same initial conditions.

   Left, changing the velocity used for heat transport changes the roots
   of the luminosity equation. Right, an enlarged view of the instantaneous
   residual near zero. Each dot is a solution. Larger :math:`-\mathcal{Y}` means
   stronger braking.

The instantaneous roots are :math:`x=2.5`, :math:`3.5` and :math:`4.375`.
The first two have positive final speed. At the third, the flow has stopped
and the solution is radiative. Integrating the same velocity gives
:math:`c_0\overline w/L_0=2-x/4` up to :math:`x=4` and :math:`4/x`
thereafter. The averaged residual increases throughout this example and
has one root at :math:`x\simeq 1.70`. With shear driving or compression
TDC can also need several search intervals for the mean.

When available, ``star`` infers a gradient :math:`\nabla_{T,\rm struct}`
from the current trial temperatures and the stellar temperature equation.
A negative :math:`\mathcal{Y}_{\rm struct}=\nabla_{T,\rm struct}-\nabla_{\rm L}`
helps select the interval to search. In the instantaneous example,
:math:`\mathcal{Y}_{\rm struct}=-3.6` selects the root at :math:`\mathcal{Y}=-3.5`.
With no structure estimate, the same example gives :math:`\mathcal{Y}=-2.5`.
TDC solves :math:`Q=0` on the selected branch, and the stellar solver
updates the temperatures until the temperature equation is satisfied.

The local solve
---------------

.. figure:: tdc_flow.png
   :width: 710px
   :align: center
   :alt: A stellar trial supplies the face state. TDC finds a gradient that balances the luminosity, then returns the gradient and two velocities.

   One call to ``set_TDC`` at a cell face. Blue shows the stellar inputs
   and outputs, green the root selection and ochre the velocity calculation.
   Each new stellar trial can change the luminosity and the required gradient.

When the solution requires a search, TDC uses
:math:`\mathcal{Z}=\ln|\mathcal{Y}|`. Bisection narrows the interval,
then Newton iterations use :math:`dQ/d\mathcal{Z}=\mathcal{Y}\,dQ/d\mathcal{Y}`.
At a simple root the response to a stellar variable :math:`x_i` follows
by differentiating the luminosity balance,

.. math::

   0 = \frac{dQ}{dx_i}
     = \left.\frac{\partial Q}{\partial x_i}\right|_{\mathcal{Y}}
       + \frac{\partial Q}{\partial \mathcal{Y}}\frac{d\mathcal{Y}}{dx_i}, \qquad
   \frac{d\mathcal{Y}}{dx_i} = -\frac{(\partial Q/\partial x_i)_{\mathcal{Y}}}{\partial Q/\partial \mathcal{Y}}.

The search needs the derivative with respect to the trial gradient.
TDC evaluates the stellar partial derivatives once at the selected solution.
The search is in ``turb/private/tdc.f90`` and ``tdc_support.f90``.
The search and the final evaluation share the velocity and luminosity
equations in ``turb/private/tdc_equations.inc``.
