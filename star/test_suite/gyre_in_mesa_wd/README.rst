.. _gyre_in_mesa_wd:

***************
gyre_in_mesa_wd
***************

.. tags:: star, gyre, asteroseismology, g-mode, nonradial-pulsation, white-dwarf, carbon-oxygen-white-dwarf

This test case checks the implementation of GYRE in MESA for a cooling 0.85 Msun white dwarf model.

This test case has 1 part.

* Part 1 (``inlist_pulse_wd``) loads a pre-built 0.85 Msun white dwarf model
  and evolves it until the effective temperature drops below 10,000 K.

Every fourth model, ``run_star_extras.f90`` calls GYRE and checks the first
two dipole g modes returned. Either mode matches if its frequency is within
3% of 2.2e-3 Hz, regardless of radial order. With ``freq_min = 0.08`` in
``gyre.in``, the following four matches were reported.

.. code-block:: console

   model   order           freq (Hz)             P (sec)             P (day)
    1284     -10          0.2160E-02              0.0000              0.0000
 matched target frequency
    1284      -9          0.2347E-02              0.0000              0.0000

 ...

   model   order           freq (Hz)             P (sec)             P (day)
    1292     -10          0.2102E-02              0.0000              0.0000
    1292      -9          0.2250E-02              0.0000              0.0000
 matched target frequency

 ...

   model   order           freq (Hz)             P (sec)             P (day)
    1296     -10          0.2075E-02              0.0000              0.0000
    1296      -9          0.2205E-02              0.0000              0.0000
 matched target frequency

 ...

   model   order           freq (Hz)             P (sec)             P (day)
    1300     -10          0.2044E-02              0.0000              0.0000
    1300      -9          0.2157E-02              0.0000              0.0000
 matched target frequency

Last-Updated: 22Dec2026 by EbF and Evan Bauer.
