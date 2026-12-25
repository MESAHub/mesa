Semiconvection
==============

Just outside a hydrogen-burning convective core, the mean molecular weight
can increase inward. A rising fluid element then has a higher molecular
weight than its surroundings. This can stabilize the layer against overturning
even when the radiative gradient exceeds the adiabatic gradient.

The positive composition term :math:`B` raises the Ledoux gradient to
:math:`\nabla_{\rm L} = \nabla_{\rm ad} + B`. The layer is unstable by
the Schwarzschild criterion and stable by the Ledoux criterion when

.. math::

   \nabla_{\rm ad} < \nabla_{\rm rad} < \nabla_{\rm L}.

In this regime small oscillations can grow and mix the layer.
To allow semiconvection, set :ref:`reference/controls:use_Ledoux_criterion`
to ``.true.`` and give :ref:`reference/controls:alpha_semiconvection`
a positive value :math:`\alpha_{\rm sc}` (default zero). At a face in this
regime, ``star`` calls ``set_semiconvection`` if the convection calculation
returns ``no_mixing`` and zero effective velocity for heat transport.

Chemical mixing
---------------

The radiative conductivity :math:`K` depends on temperature :math:`T`,
opacity :math:`\kappa` and density :math:`\rho`. Dividing by the heat
capacity per unit volume :math:`\rho c_P` gives the thermal diffusivity.
Here :math:`c_P` is the specific heat at constant pressure, :math:`a`
is the radiation constant and :math:`c` is the speed of light.
The Langer prescription (|MESA II|, Section 4.1) scales this diffusivity
by the ratio of the departures from the two stability limits to obtain
the chemical diffusivity :math:`D_{\rm sc}` in :math:`{\rm cm^2\,s^{-1}}`,

.. math::

   K = \frac{4acT^3}{3\kappa\rho}, \qquad
   D_{\rm sc} = \frac{\alpha_{\rm sc} K}{6\rho c_P}
      \frac{\nabla_{\rm rad}-\nabla_{\rm ad}}
           {\nabla_{\rm L}-\nabla_{\rm rad}} .

At fixed thermal diffusivity and :math:`B`, mixing vanishes as
:math:`\nabla_{\rm rad}` approaches the adiabatic gradient and
strengthens as it approaches the Ledoux gradient.
For mixing length :math:`\Lambda`, the routine returns the mixing speed
:math:`3D_{\rm sc}/\Lambda`.

Heat transport
--------------

Both choices of :ref:`reference/controls:semiconvection_option` use
:math:`\nabla_{\rm rad}` in the expression for :math:`D_{\rm sc}`.
The default ``'Langer_85 mixing; gradT = gradr'`` lets radiation carry all
the luminosity, so :math:`\nabla_T=\nabla_{\rm rad}`.

With ``'Langer_85'``, the radiative and semiconvective luminosities sum
to the total luminosity, :math:`L=L_{\rm rad}+L_{\rm sc}`. The radiative
luminosity is proportional to :math:`\nabla_T` as in :doc:`mlt`.
For a gas pressure fraction :math:`\beta`, the routine solves
for :math:`\nabla_T` using

.. math::

   \frac{L_{\rm sc}}{L_{\rm rad}} =
   \frac{\min(1,\alpha_{\rm sc})}{2\nabla_T}
   \frac{\nabla_T-\nabla_{\rm ad}}{\nabla_{\rm L}-\nabla_T}
   \left[\nabla_T-\nabla_{\rm ad} -
   \frac{(8-3\beta)(4-3\beta)}{32-24\beta-\beta^2} B\right].

The cap at unity applies to heat transport alone. Both options return
``Y_face`` equal to :math:`\nabla_T-\nabla_{\rm ad}`.
The :ref:`semiconvection` test case uses ``'Langer_85'`` with
:math:`\alpha_{\rm sc}=0.1` in a 1.5 |Msun| star.
