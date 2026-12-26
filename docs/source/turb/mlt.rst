Mixing-length theory
====================

Consider a face where radiation alone would require a temperature gradient
:math:`\nabla_{\rm rad}` steeper than the threshold :math:`\nabla_{\rm L}`.
Buoyant fluid elements carry part of the luminosity, so a shallower gradient
suffices. Mixing-length theory (MLT) assumes a steady balance between
buoyant driving and damping. The speed adjusts immediately to a change in
luminosity. For growth and decay over a finite time, see :doc:`tdc`.

Luminosity balance
------------------

Let :math:`L_0` be the radiative luminosity per unit temperature gradient
at the face. The total luminosity :math:`L` fixes :math:`\nabla_{\rm rad}`.
At the actual gradient :math:`\nabla_T`, convection carries the difference

.. math::

   L = L_0 \nabla_{\rm rad}, \qquad
   L_{\rm conv} = L - L_0 \nabla_T
                = L_0 (\nabla_{\rm rad} - \nabla_T).

When :math:`\nabla_{\rm rad} \leq \nabla_{\rm L}`, MLT gives
:math:`\nabla_T = \nabla_{\rm rad}` and zero convective velocity. With the
Schwarzschild criterion, :math:`\nabla_{\rm L} = \nabla_{\rm ad}`.

In a layer of uniform composition, a rising element cools as it expands.
It stays warmer than its surroundings but loses some heat by radiation.
Let :math:`\nabla_{\rm e}` be the gradient followed by the element.
The convective efficiency :math:`\Gamma` compares the temperature contrast
that drives buoyancy with the contrast lost to radiation,

.. math::

   \Gamma = \frac{\nabla_T-\nabla_{\rm e}}
                 {\nabla_{\rm e}-\nabla_{\rm L}} .

.. figure:: mlt_gradients.png
   :width: 590px
   :align: center
   :alt: A rising element cools more than an adiabatic element and less than its surroundings.

   The three paths start at pressure :math:`P_0` and temperature
   :math:`T_0`. At the same displacement, divide the temperature excess
   over the surroundings by the cooling due to radiation to obtain
   :math:`\Gamma`. Here :math:`\nabla_{\rm L}=\nabla_{\rm ad}`.

Each MLT prescription sets two dimensionless
coefficients :math:`A` and :math:`a_0` that relate the temperature gradient
and convective luminosity to the efficiency,

.. math::

   \nabla_T - \nabla_{\rm L} = \frac{\Gamma^2 + \Gamma}{A^2},
   \qquad
   \frac{L_{\rm conv}}{L_0} = \frac{a_0\Gamma^3}{A^2}.

Adding these equations eliminates :math:`\nabla_T`. The routine ``set_MLT``
uses the unique positive root of the resulting cubic (Cox & Giuli 1968,
Chapter 14),

.. math::

   a_0\Gamma^3 + \Gamma^2 + \Gamma
   = A^2 (\nabla_{\rm rad} - \nabla_{\rm L}).

For small :math:`\Gamma` the cubic term is negligible and radiation
carries nearly all the luminosity. When the cubic term dominates, convection
carries nearly all the luminosity in excess of :math:`L_0 \nabla_{\rm L}`.

The nonlinear luminosity correction
-----------------------------------

When convection weakens, a large Newton step can take a face from
efficient convection to radiative transport. The tangent to the
luminosity curve at the convective solution can then give a poor
estimate of the change in luminosity.

With :ref:`reference/controls:turb_use_nonlinear_L_correction`, the
solver uses the Newton step to predict the change in
:math:`Y = \nabla_T-\nabla_{\rm L}`. At fixed :math:`A` and :math:`a_0`,
the efficiency at the proposed gradient follows directly from

.. math::

   \Gamma(Y) = \frac{A^2 Y}{1/2 + \sqrt{1/4 + A^2 Y}}
   \quad (Y > 0), \qquad \Gamma(Y) = 0 \quad (Y \leq 0).

This gives the convective luminosity without solving the cubic again.
The solver adds the difference between the luminosity and its tangent
and accounts for the :ref:`temperature response of the adjacent cells
<turb/tdc:The nonlinear luminosity correction>`.

If a radiative face becomes unstable, extrapolating the radiative
gradient can greatly overestimate :math:`Y`. The solver keeps the Newton
luminosity step there and evaluates MLT again at the next trial.

During rapid burning, the change in temperature can alter the nuclear
heating. By default :ref:`reference/controls:turb_couple_L_to_composition`
enables the same :ref:`energy check and abundance response
<turb/tdc:Coupling the luminosity correction to composition>` as in TDC.
With the luminosity correction off, steady MLT can still correct the
abundances at fixed structure after a failed trial.

Convective velocity and mixing
------------------------------

At fixed pressure :math:`P` and composition, the density :math:`\rho` of a
rising element responds to its temperature :math:`T` through
:math:`Q = -(\partial \ln \rho / \partial \ln T)_P` (``chiT/chiRho``).
For mixing length :math:`\Lambda` and mixing-length parameter
:math:`\alpha`, the speed and chemical diffusivity are

.. math::

   v_{\rm c} = \alpha\sqrt{\frac{QP}{8\rho}}\frac{\Gamma}{A},
   \qquad D_{\rm conv} = \frac{1}{3} v_{\rm c}\Lambda.

If :ref:`reference/controls:max_conv_vel_div_csound` limits the speed,
MESA uses the limited speed in :math:`D_{\rm conv}` and keeps the gradient from the
cubic. The profile columns ``mlt_Gamma``, ``mlt_vc`` and ``mlt_Y_face``
give the efficiency, speed in :math:`{\rm cm\,s^{-1}}` and gradient
excess :math:`\nabla_T - \nabla_{\rm L}` in convective layers.

At fixed local conditions and without a speed limit,
:math:`v_{\rm c} \propto \Gamma \propto L_{\rm conv}^{1/3}`. When convection
carries nearly all the luminosity, increasing :math:`L` by a factor of
1000 should increase the speed by a factor of about ten. The Cox test in
``turb/test/src/test_turb.f90`` gives 39.65 and 397.66 km/s at
:math:`10^5 L_\odot` and :math:`10^8 L_\odot`, respectively.

MLT prescriptions
-----------------

:ref:`reference/controls:MLT_option` selects the coefficients in
``turb/private/mlt.f90``. Normally :math:`\Lambda = \alpha H_P`,
where :math:`H_P` is the pressure scale height and
:ref:`reference/controls:mixing_length_alpha` sets :math:`\alpha`.
Both :ref:`reference/controls:alt_scale_height_flag` and
:ref:`reference/controls:harmonic_dissipation_length_beta` can limit :math:`\Lambda`.

The ``'Cox'`` prescription assumes optically thick elements. For gravity
:math:`g`, specific heat at constant pressure :math:`c_P` and opacity
:math:`\kappa`, the radiative conductivity :math:`K` and coefficients are

.. math::

   K = \frac{4acT^3}{3\kappa\rho}, \qquad
   A = \frac{c_P g \Lambda^2 \rho}{9 K}\sqrt{\frac{Q\rho}{2P}},
   \qquad a_0 = \frac{9}{4},

where :math:`a` is the radiation constant and :math:`c` the speed of light.
When MESA falls back from TDC to MLT, it uses ``'Cox'``.

The other prescriptions use the optical depth across a mixing length,
:math:`\omega = \kappa \rho \Lambda`, and four constants from the table.

.. math::

   A = \frac{4c_P \sqrt{f_1 P Q \rho}\,\alpha\,\omega}
            {f_3 acT^3}\left(1+\frac{f_4}{\omega^2}\right), \qquad
   a_0 = \frac{3 f_2 f_3}{16 (1+f_4/\omega^2)}.

.. csv-table::
   :header: "Option", ":math:`f_1`", ":math:`f_2`", ":math:`f_3`", ":math:`f_4`"

   ``'Henyey'``, :math:`1/\nu`, 1/2, :math:`8/y`, :math:`1/y`
   ``'ML1'``, 1/8, 1/2, 24, 0
   ``'ML2'``, 1, 2, 16, 0
   ``'Mihalas'``, 1/8, 1/2, 16, 2

For ``'Henyey'``, :math:`\nu` and :math:`y` are
:ref:`reference/controls:Henyey_MLT_nu_param` and
:ref:`reference/controls:Henyey_MLT_y_param`. Substituting
:math:`\Lambda = \alpha P/(\rho g)` into ``'ML1'`` gives the Cox
coefficients. The two can differ when a scale height limit changes
:math:`\Lambda` at fixed :math:`\alpha`.
