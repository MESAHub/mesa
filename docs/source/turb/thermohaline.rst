Thermohaline mixing
===================

In the :ref:`1M_thermohaline` test case, material of higher mean molecular
weight lies above material of lower mean molecular weight near the
hydrogen-burning shell. The stabilizing temperature gradient prevents
overturning. A sinking fluid element exchanges heat faster than composition.
As it loses its temperature excess, its higher molecular weight makes it
denser than its surroundings and it continues to sink.

The composition term :math:`B=\nabla_{\rm L}-\nabla_{\rm ad}` is negative
in this layer. In radiative equilibrium, stability against overturning
requires :math:`\nabla_{\rm rad}\leq\nabla_{\rm L}`. Together these give
the thermohaline regime (|MESA II|, Section 4.2),

.. math::

   \nabla_{\rm rad}-\nabla_{\rm ad} \leq B < 0.

Set :ref:`reference/controls:use_Ledoux_criterion` to ``.true.`` and choose
a positive :ref:`reference/controls:thermohaline_coeff` (default zero).
This factor, :math:`\alpha_{\rm th}`, multiplies the chemical diffusivity
in every prescription. If the convection calculation returns ``no_mixing``
and zero effective velocity for heat transport, ``star`` calls
``set_thermohaline`` whenever :math:`B<0`.

Chemical diffusivity
--------------------

The default :ref:`reference/controls:thermohaline_option` is ``'Kippenhahn'``.
The thermal diffusivity :math:`K_T` is the radiative conductivity :math:`K`
divided by the heat capacity per unit volume :math:`\rho c_P`, as in
:doc:`semiconvection`. At fixed :math:`K_T`, the chemical diffusivity
:math:`D_{\rm th}` in :math:`{\rm cm^2\,s^{-1}}` increases with the
strength of the inversion and decreases as the layer becomes more
subadiabatic.

.. math::

   K_T = \frac{K}{\rho c_P}, \qquad
   D_{\rm th} = \frac{3}{2}\alpha_{\rm th} K_T
      \frac{-B}{\nabla_{\rm ad}-\nabla_{\rm rad}} .

The other two options also use the microscopic compositional diffusivity
:math:`K_\mu` and the kinematic viscosity :math:`\nu`. The density ratio
:math:`R_0` compares thermal stabilization with the destabilizing effect
of composition. The diffusivity ratio :math:`\tau` sets the upper limit
:math:`R_0=1/\tau` for mixing. The reduced density ratio
:math:`r_{\rm th}` measures where the layer lies between Ledoux
neutrality and this limit,

.. math::

   R_0 = \frac{\nabla_{\rm ad}-\nabla_{\rm rad}}{-B}, \qquad
   \tau = \frac{K_\mu}{K_T}, \qquad
   r_{\rm th} = \frac{R_0-1}{1/\tau-1} .

At Ledoux neutrality :math:`R_0=1` and :math:`r_{\rm th}=0`.
Both options give zero mixing for :math:`r_{\rm th}\geq 1`.
Below this limit, ``'Traxler_Garaud_Stellmach_11'`` gives

.. math::

   D_{\rm th} = 101\alpha_{\rm th}\sqrt{K_\mu\nu}\,
      \exp(-3.6 r_{\rm th})(1-r_{\rm th})^{1.1} .

The test case uses ``'Brown_Garaud_Stellmach_13'`` with
:math:`\alpha_{\rm th}=1`. This option uses the dimensionless growth
rate :math:`\lambda` and horizontal wavenumber :math:`k` of the
fastest-growing mode to compute

.. math::

   D_{\rm th} = \alpha_{\rm th} K_\mu
      \frac{49\lambda^2}{\tau k^2(\lambda+\tau k^2)} .

All three options leave :math:`\nabla_T=\nabla_{\rm rad}` and return
``Y_face`` equal to :math:`\nabla_T-\nabla_{\rm ad}`. The mixing speed
:math:`3D_{\rm th}/\Lambda` for mixing length :math:`\Lambda` describes chemical
transport. The thermohaline prescription assigns no heat flux to this speed.
