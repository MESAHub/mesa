.. highlight:: console
.. _known_bugs:

**********
Known bugs
**********

This page lists a number of known bugs or issues in released versions of MESA. Where possible
we will also list workarounds, but for some bugs the only option will be to update to
a newer version of MESA. Note this list is NOT comprehensive; users should check this first if they have an
issue, but it may not be complete.

r26.4.1
=======

.. _rotation_fp_sign_bug:

Star: rotational correction to effective gravity
------------------------------------------------

In ``r25.12.1`` and ``r26.4.1``, the fit for the rotational correction
factor :math:`f_P` in ``eval_fp_ft`` had the wrong sign for the :math:`w^4`
term, where :math:`w = \Omega/\Omega_{\rm crit}`. This caused MESA to
underestimate the effective gravity, particularly in rapidly rotating
models. For example, at :math:`w = 0.6`, the fit gave :math:`f_P = 0.691`
instead of :math:`0.744`.

To apply the fix to either release, change ``- 0.2133d0 * w4`` to
``+ 0.2133d0 * w4`` in ``star/private/hydro_rotation.f90``.

See `gh-1156 <https://github.com/MESAHub/mesa/pull/1156>`_ and
`gh-1160 <https://github.com/MESAHub/mesa/pull/1160>`_.

.. _skye_ion_offset_normalization_bug:

EOS: Skye ionization energy offset normalization
------------------------------------------------

With ``Skye_use_ion_offsets = .true.`` (the default), the ionization energy
offset added to Skye's specific free energy was too large by the mean mass
number ``abar``. The offset aligns the fully ionized energy with the neutral
ground state used by FreeEOS.

The correct specific offset is

.. math::

   e_{\rm off} = \frac{\mathrm{ev2erg}}{m_u}
      \sum_i \frac{X_i}{A_i} I_{Z_i},

where :math:`I_{Z_i}` is the total ionization energy in eV for element
:math:`Z_i`. MESA uses baryon fractions :math:`X_i`, so :math:`X_i/A_i` gives
ions per baryon. The routine incorrectly normalized these abundances to
fractions per ion, introducing an extra factor
:math:`\bar A = 1/\sum_i X_i/A_i` for normalized compositions.

At fixed composition in pure Skye, the offset changes internal energy but
leaves pressure, entropy, and heat capacities unchanged. It can affect energy
evolution when composition or EOS blend weights change.

This affects released versions using the Skye ionization offset, including
``r26.4.1``, and is fixed in the main branch after ``r26.4.1``. To apply the fix
to an existing release, remove the normalization of ``ya`` in
``eos/private/ion_offset.f90``. Retain the per-baryon weighting ``xa/A`` and
the final conversion by ``ev2erg/amu``. Use double-precision literals for the
ionization energies. See `gh-1086 <https://github.com/MESAHub/mesa/issues/1086>`_.

.. _duplicate_n14ag_rate_bug:

Net: duplicate ``n14(a,g)f18(e+nu)o18`` reaction
------------------------------------------------

The ``cno_extras_o18_to_mg26.net`` and ``pp_cno_extras_o18_ne22.net``
networks included both the explicit ``r_n14_ag_f18`` and ``r_f18_wk_o18``
reactions and the approximate ``rn14ag_to_o18`` reaction. This double counted
the ``n14(a,g)f18(e+nu)o18`` flow. The
``cno_extras_o18_to_mg26_plus_fe56.net`` network was also affected because it
includes ``cno_extras_o18_to_mg26.net``.

This affects released MESA versions from ``r15140`` through ``r26.4.1`` and is
fixed in the main branch after ``r26.4.1``. As a workaround, remove the
approximate reaction after the hot CNO and ``o18`` extensions have been added::

   remove_reaction(rn14ag_to_o18)

See `gh-1056 <https://github.com/MESAHub/mesa/issues/1056>`_.

.. _drag_energy_u_flag_bug:

Star: drag energy could be included with ``u_flag``
---------------------------------------------------

In releases ``r24.03.1`` through ``r26.4.1``, setting ``u_flag = .true.``
with a nonzero ``drag_coefficient`` and ``use_drag_energy = .true.`` could
inject spurious energy. The drag energy source was evaluated even though the
corresponding drag force only applies when ``v_flag = .true.``.

This is fixed in the main branch after ``r26.4.1``. As a workaround, set
``use_drag_energy = .false.`` when using ``u_flag``.

.. _plasmon_weinberg_angle_bug:

Neu: plasmon neutrino cooling used a hardcoded Weinberg angle
-------------------------------------------------------------

The plasmon neutrino cooling rate used a hardcoded prefactor calculated with a
Weinberg angle of 0.2319, while all other neutrino cooling processes used
calculated prefactors taking the Weinberg angle as input, with default value
0.22290. Thus, modifying the value of the Weinberg angle resulted in changes to
neutrino cooling processes except for the plasmon neutrinos.

This affects all released MESA versions through ``r26.4.1`` and was found and
fixed by user Garv Chauhan in `gh-998 <https://github.com/MESAHub/mesa/pull/998>`_.
Plasmon neutrinos now use the same Weinberg angle as all other processes, and
changing its value will affect the corresponding cooling rate. Changes to the plasmon neutrino prefactor for MESA's default Weinberg angle result in small numerical differences for stars where plasmon neutrino cooling is significant.

.. _opal_op_type1_preprocessor_bug:

Kap: OPAL/OP Type 1 opacity table preprocessing
-----------------------------------------------

The preprocessor uses opacity fitting and smoothing routines adapted from
`Seaton (1993), MNRAS, 265, L25 <https://ui.adsabs.harvard.edu/abs/1993MNRAS.265L..25S/abstract>`_.
The error occurs in the interpolation branch for missing data.

The Type 1 OPAL/OP preprocessor could return :math:`\log_{10}\kappa = 0`
when its interpolation stencil included missing data in the ``X = 0``
table. It shifted the hydrogen abundance stencil to available data, but
then treated the unused temperature fallback index ``kmin = 0`` as a
failure and returned before calculating opacity. The generated tables
consequently assigned :math:`\kappa = 1\,\mathrm{cm^2\,g^{-1}}` to affected
points at low temperature and low density.

This affects MESA ``r26.4.1`` and all earlier versions.
Any tables generated through the same faulty code path can contain these
values, including tables used elsewhere in the field.

This is fixed after ``r26.4.1``. The fix updates both the preprocessor and
the distributed tables. See `gh-1111 <https://github.com/MESAHub/mesa/pull/1111>`_.
To apply the source fix in
``kap/preprocessor/src/opal_type1.f``,
change the early return to
``if ((iadvance == 0) .and. (kmin <= 0)) return`` and use
``alt(max(1,kmin))`` in the following condition. Regenerate and install the
opacity tables, then remove the affected opacity caches or use a fresh
cache directory. A normal MESA installation alone does not regenerate
these tables.

.. _freedman_lowt_z_bug:

Kap: ``lowT_Freedman11`` used ``[M/H]`` labels as ``Z``
-------------------------------------------------------

The ``lowT_Freedman11`` opacity option used the Freedman table labels
``0.01``, ``0.02``, ``0.04``, ``0.10``, ``0.20``, ``0.63``, and ``1.00`` as
metal mass fractions.  These labels correspond to ``[M/H]`` not
MESA's metal mass fraction ``Z``.  The opacity routines incorrectly interpolated in ``Z``,
using the ``[M/H]`` labels as the interpolation grid.

This has been fixed in the main branch after ``r26.4.1``.  The fix updates the
``lowT_Freedman11`` ``Z`` grid to use the correct corresponding metal mass fractions.
See `gh-993 <https://github.com/MESAHub/mesa/pull/993>`_.

If applying these fixes to an existing checkout, rerun the opacity preprocessor
to regenerate the tables; this is not done by a normal MESA install::

   cd $MESA_DIR/kap/preprocessor
   ./build_data_and_export

.. _overshoot_other_alpha_mlt_bug:

Diffusive overshooting: ``other_alpha_mlt`` ignored
---------------------------------------------------

Diffusive overshooting (overmixing) routines did not respect changes to the
mixing length set by ``other_alpha_mlt``, and used the ``mixing_length_alpha``
instead.

This is fixed in `gh-1003 <https://github.com/MESAHub/mesa/pull/1003>`_.

.. _opal_scvh_high_z_blend_bug:

EOS: OPAL/SCVH metallicity blend
--------------------------------

The blend from OPAL/SCVH to HELM/ideal used incorrect weights between
``Z_all_OPAL`` and ``Z_all_HELM`` (default values ``0.035`` and ``0.04``).
In regions using pure OPAL/SCVH, its contribution remained unchanged
throughout this interval, then dropped to zero at the upper limit.

This could cause discontinuities during stellar evolution. In the model
reported in `gh-921 <https://github.com/MESAHub/mesa/issues/921>`_, element
diffusion lowered the surface metallicity through ``Z = 0.04``, causing an
abrupt change in effective temperature.

The fix corrects the blend weights and their temperature and density
derivatives so that OPAL/SCVH blends continuously into HELM/ideal across this
interval. This is fixed after ``r26.4.1``.

.. _report_max_infall_inside_fe_core_bug:

Controls: ``report_max_infall_inside_fe_core`` is ignored
---------------------------------------------------------

The parameter ``report_max_infall_inside_fe_core`` was ignored in versions r25.12.1 and r26.4.1 and always had it's default value. See `gh-981 <https://github.com/MESAHub/mesa/pull/981>`_.

r25.12.1
========

.. _colors_zbase_bug:

Colors: atmosphere metallicity selected from ``Zbase``
------------------------------------------------------

In ``r25.12.1``, the new colors module could select atmosphere metallicity from ``Zbase`` instead
of the current photospheric ``[M/H]`` from ``Z/X``. This could return solar-metallicity colors and
SEDs for non-solar models, especially for metal-poor stars.

This is fixed in ``r26.4.1``. Update to ``r26.4.1`` or newer.

See `gh-938 <https://github.com/MESAHub/mesa/issues/938>`_.

.. _reverse_rate_mass_exponent_bug:

Rates: incorrect mass exponent in reverse detailed balance
----------------------------------------------------------

Versions ``r24.08.1`` and ``r25.12.1`` could use an incorrect exponent on the reactant/product mass ratio when computing reverse rates from detailed balance in ``rates/private/reaclib_support.f90``. The mass ratio should always enter as ``(m_in/m_out)^(3/2)``. This is most relevant at higher temperatures in excess of ``2 GK`` during advanced burning stages, when reverse detailed-balance rates become important.

This affects reactions with ``Ni-No`` not equal to 1, including common ``Ni-No = 0`` cases and photodisintegration cases. In practice, common ``2 <-> 2`` exchange reactions and ``3 <-> 1`` reverse rates are affected. Standard ``2 <-> 1`` capture and photo pairs are not changed by this specific exponent bug.

This is fixed in ``r26.4.1``. Update to ``r26.4.1`` or newer. Users who need the patch directly can also refer to `gh-975 <https://github.com/MESAHub/mesa/pull/975>`_. See also `gh-974 <https://github.com/MESAHub/mesa/issues/974>`_.

r23.05.1
========

ZAMS Model Central Composition
------------------------------

When ``create_pre_main_sequence_model = .false.`` and ``load_saved_model = .false.``, we fall back
to loading a ZAMS model based on interpolating from a grid of pre-computed ZAMS models found in
``data/star_data/zams_models``. The default file included in that directory is meant to start from
a composition of X = 0.70 and Z = 0.02, but one of the models in the grid (1.26 |Msun|) has partially
proceeded through hydrogen burning already so that its central H abundance is X = 0.58. Interpolation
in this grid of models will impact the central H abundance for initial masses between 1.0 and 1.58 |Msun|.

This bug affects versions r15140 through r23.05.1, and will be fixed in the next release.
For current MESA releases impacted by this bug, the following steps provide a workaround with a patched ZAMS file:

- Download this updated ZAMS model file:
  `zams_z2m2_y28_patched.data <https://github.com/MESAHub/mesa/raw/main/docs/source/assets/zams_z2m2_y28_patched.data>`__
- Copy the file into ``$MESA_DIR/data/star_data/zams_models``
- Use the following setting in the ``&controls`` section of your inlists for models where
  you want to use the patched ZAMS file:

::

   zams_filename = 'zams_z2m2_y28_patched.data'

r22.11.1
========

Rates
-----

There has been a bug present in the rate ``r_c12_to_he4_he4_he4`` in r22.05.1 and r22.11.1.
This causes an excessive amount of C12 to be burnt during core helium burning.
We strongly recommend that users update to the latest MESA.

See `gh-526 <https://github.com/MESAHub/mesa/issues/526>`_

There is a bug in the rate selection code that certain endothermic weak reactions are not added to the nuclear network. These are
r_be10_wk-minus_b10, r_ni66_wk-minus_cu66, and r_h3_wk-minus_he3. Other weak reactions with heavier parents may also be affected.

A separate issue also meant we are missing the rate r_he4_ap_li7 as the reverse rate of r_li7_pa_he4.

Both issues will affect previous versions of MESA as well.

Both issues have been fixed in the git main branch.

See `gh-491 <https://github.com/MESAHub/mesa/issues/491>`_ and `gh-497 <https://github.com/MESAHub/mesa/issues/497>`_

RTI
---

A bug has existed since shortly after r15140 where RTI mixing will be effectively zero in a model even with the ``RTI_flag=.true.``

This has now been fixed in the git main branch.

See `gh-503 <https://github.com/MESAHub/mesa/issues/503>`_



r22.05.1
========

Convective Premixing
--------------------

Convective premixing (CPM) has not worked properly since release r15140. CPM was broken by the
removal of the ``lnPgas_flag``, which caused some of the necessary EOS updates to be missed after
CPM updates the abundances in mixed cells. CPM does not need ``lnPgas_flag``, but it does require
EOS updates at constant pressure. This will be fixed in future releases.

See `gh-425 <https://github.com/MESAHub/mesa/issues/425>`_


Invalid location for overshoot boundary
---------------------------------------

Sometimes MESA will crash with an error similar to this:

.. code-block:: shell

    s%top_conv_bdy(i)= F
    D(k)   0.0000000000000000
    s%D_mix(k-1)   1.1101956346180402
    s%overshoot_D_min   100.00000000000000
    Invalid location for overshoot boundary: cz_bdy_dq, dq= -0.13040604669743103        1.4532774141478022E-003
            0 terminate reason: nonzero_ierr

This bug affects many previous versions of MESA as well. This has been fixed in `gh-400 <https://github.com/MESAHub/mesa/issues/400>`_ .
The solution is to update to a newer MESA version.



r21.12.1
========

Al26 isomers
------------

After running a model with the al26 isomers in your net, when you run the model again, it may
immediately crashes and prints a backtrace containing:

.. code-block:: shell

    create initial model
    create rate data for r_al26-1_to_al26-2
    create rate data for r_al26-2_to_al26-1

    Program received signal SIGSEGV: Segmentation fault - invalid memory reference.

    Backtrace for this error:
    #0  0x7fd69c02931f in ???
        at /usr/src/debug/glibc-2.33-20.fc34.x86_64/signal/../sysdeps/unix/sysv/linux/x86_64/sigaction.c:670
    #1  0x99a523 in __interp_1d_misc_MOD_do_interp_values

The solution for now is to remove all files in ``$MESA_DIR/data/rates_data/cache/`` before
each MESA run. You may also find that changing the number of OMP threads also fixes the problem.

See `gh-360 <https://github.com/MESAHub/mesa/issues/360>`_


Atmosphere in pulse data
------------------------

The control ``add_atmosphere_to_pulse_data`` does not work properly with an Eddington atmosphere (the default), and also crashes if ``atm_T_tau_opacity = 'varying'`` is set.

See `gh-375 <https://github.com/MESAHub/mesa/issues/375>`_


Colors: bad filter name
-----------------------

If you get an error:

.. code-block:: shell

    bad filter name:

First check that the name matches in your history_columns .list file and your color file. Next check for non-printing characters in history_columns.list in the filter name. This can be checked with:

.. code-block:: shell

    cat -A history_columns.list | grep "abs_mag"

Finally, there is a bug if you name any column with ``/`` in it (for instance ``[Fe/H]``). The solution is to rename the column to remove the forward slash.

See `gh-379 <https://github.com/MESAHub/mesa/issues/379>`_

RSP
---

An experimental RSP solver feature was turned on by default, leading to convergence issues in nonlinear model integration. Users should include RSP_do_check_omega = .true. in the &controls section of their inlists to get rid of this issue.



r15140
======

Free Electron Density on FreeEOS
--------------------------------

The free electron density (``lnfree_e``) reported by FreeEOS was off by a factor of ``ln(10)`` due to tabulations needing to list the log base 10 value of this quantity rather than natural log. For historical reasons related to OPAL tables, the EOS tables report the log base 10 value, which is later converted to natural log before being reported as ``lnfree_e`` in MESA.

See `gh-189 <https://github.com/MESAHub/mesa/issues/189>`_

r12778
======


r12115
======
