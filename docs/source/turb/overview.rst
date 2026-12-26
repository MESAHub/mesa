=======================
Overview of turb module
=======================

.. toctree::
   :maxdepth: 1
   :hidden:

   mlt
   tdc
   semiconvection
   thermohaline

At each cell face, ``star`` needs a temperature gradient to carry the
luminosity and a diffusion coefficient to mix the composition. The ``turb``
module calculates both. They need not change together. For example, a
convective flow that stops partway through a timestep can transport heat
before it stops and have zero mixing speed at the end.

The temperature gradient :math:`\nabla_T = d\ln T/d\ln P` describes how
temperature :math:`T` varies with pressure :math:`P`. If radiation carries
the full luminosity, :math:`\nabla_T = \nabla_{\rm rad}`. The gradient for
neutral buoyancy, :math:`\nabla_{\rm L}`, depends on the stability criterion.

* The Schwarzschild criterion uses the adiabatic gradient
  :math:`\nabla_{\rm ad}`.
* With :ref:`reference/controls:use_Ledoux_criterion` set to ``.true.``,
  the composition term :math:`B` enters through
  :math:`\nabla_{\rm L} = \nabla_{\rm ad} + B`.
  A positive :math:`B` stabilizes the layer against overturning.

For both steady MLT and local TDC, the stellar solver uses
:ref:`reference/controls:turb_use_nonlinear_L_correction` by default
to account for curvature in the luminosity as a function of the
temperature gradient. With :ref:`reference/controls:turb_couple_L_to_composition`
also enabled by default, the solver checks whether this correction
upsets the energy balance before including the abundance response.

.. tab-set::

   .. tab-item:: MLT

      **Mixing-length theory** assumes a steady convective flow.
      Where :math:`\nabla_{\rm rad} > \nabla_{\rm L}`, convection carries
      part of the luminosity and reduces the required temperature gradient.
      Select ``'Cox'``, ``'Henyey'``, ``'ML1'``, ``'ML2'`` or ``'Mihalas'``
      with :ref:`reference/controls:MLT_option`.

      :doc:`Convective efficiency, velocity and mixing in MLT <mlt>`

   .. tab-item:: TDC

      **Time-dependent convection** starts from the previous convective
      speed. When a layer becomes stable, buoyancy brakes the flow over
      a finite time. ``MLT_option = 'TDC'`` is the default. The heat flux
      can use the final speed or the speed averaged over the timestep.
      A positive ``steps_before_use_TDC`` selects Cox MLT for the
      initial models. See :ref:`reference/controls:TDC options` and
      :ref:`reference/controls:TDC_adjust_mass_fallback_to_mlt` for
      cases where MESA uses MLT.

      :doc:`Turbulent energy, heat transport and root selection in TDC <tdc>`

   .. tab-item:: Semiconvection

      **Semiconvection** can mix a layer where
      :math:`\nabla_{\rm ad}<\nabla_{\rm rad}<\nabla_{\rm L}`.
      A stabilizing composition gradient prevents ordinary convection.
      Set ``use_Ledoux_criterion = .true.`` and choose a positive
      ``alpha_semiconvection`` to enable mixing.

      :doc:`Semiconvective mixing and the temperature gradient <semiconvection>`

   .. tab-item:: Thermohaline

      **Thermohaline mixing** can occur when the mean molecular weight
      increases outward in a thermally stable layer. Heat diffuses
      faster than the chemical species do.
      Set ``use_Ledoux_criterion = .true.`` and choose a positive
      ``thermohaline_coeff`` to enable mixing.

      :doc:`Thermohaline instability and diffusion coefficients <thermohaline>`

Semiconvection and thermohaline mixing are disabled by default.
After evaluating convection, ``star`` checks for these processes if the
local mixing type is ``no_mixing`` and the speed for convective heat
transport is zero.

The Fortran statement ``use turb`` makes ``set_MLT``, ``set_TDC``,
``set_semiconvection`` and ``set_thermohaline`` available. Their interfaces
are in ``turb/public/turb.f90``. The local diffusion coefficient :math:`D`
has units of :math:`{\rm cm^2\,s^{-1}}`. Additional mixing processes in
``star`` can change the coefficient used to evolve the abundances.
