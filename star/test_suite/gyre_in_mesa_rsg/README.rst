.. _gyre_in_mesa_rsg:

****************
gyre_in_mesa_rsg
****************

.. tags:: star, gyre, asteroseismology, p-mode, massive-star, red-supergiant

This test case checks the implementation of GYRE in MESA for a 21 |Msun|, Z=0.02 metallicity, model in the red supergiant regime.

This test case has 4 parts.

* Part 1 (``inlist_to_zams``) builds a 21.0 |Msun|, Z=0.02 metallicity, pre-main sequence model and evolves it to the main sequence.

* Part 2 (``inlist_to_near_pulses``) continues the evolution until effective temperature goes below log10(Teff/K) = 3.55.

.. image:: ../../../star/test_suite/gyre_in_mesa_rsg/docs/hr000496.svg
   :width: 100%

* Part 3 (``inlist_to_pulse``) continues the evolution until luminosity exceeds log10(Lsun/L) = 5.04.

* Part 4 (``inlist_gyre_in_mesa_rsg``) continues the evolution for 20 timesteps. During the evolution the ``run_star_extras.f90`` calls GYRE, processes the GYRE output, and searches for a p-mode frequency of 2.430e-8 Hz (24.30 nanoHz). Close matches (within 3%) to this target frequency are reported in the terminal:

.. code-block:: console

   model   order           freq (Hz)             P (sec)             P (day)        growth (day)              growth    cycles to double
       4       1          0.2445E-07       40898516.3759            473.3625          14732.1214              0.0321             31.1223
 matched target frequency

 ...

   model   order           freq (Hz)             P (sec)             P (day)        growth (day)              growth    cycles to double
      12       1          0.2503E-07       39958667.2024            462.4846          14916.0362              0.0310             32.2520
 matched target frequency


Last-Updated: 11Jun2021 (MESA 5be9e57) by fxt.

Last-Updated: 03Dec2026 (MESA f618502d6) by EbF.
