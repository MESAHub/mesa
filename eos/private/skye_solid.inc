! Both evaluations use the same solid fits. For the phase comparison we need
! the free energy and its temperature derivative at the extrapolation boundary.
! The thermodynamic derivatives require terms through third order.

   function ocp_solid_free_energy(GAMI,TPT) result(F)
      type(skye_real), intent(in) :: GAMI, TPT
      type(skye_real) :: F

      F = ocp_solid_harmonic_free_energy(GAMI,TPT)  ! harmonic classical and quantum ion-ion corrections
      F = F + ocp_solid_anharmonic_free_energy(GAMI,TPT)  ! anharmonic classical and quantum ion-ion corrections
   end function ocp_solid_free_energy

   !> Computes the classical and quantum anharmonic non-ideal
   !! free energy of a one-component plasma in the solid phase
   !! using classical fits due to
   !! Farouki & Hamaguchi'93.
   !!
   !! Quantum corrections to this are due to
   !! Potekhin & Chabrier 2010 (DOI 10.1002/ctpp.201010017)
   !!
   !! For a more recent reference and more mathematical detail see Appendix B.2 of
   !! A. Y. Potekhin and G. Chabrier: Equation of state for magnetized Coulomb plasmas
   !!
   !! Based on the routine ANHARM8 due to Potekhin and Chabrier.
   !!
   !! @param GAMI Ion coupling parameter (Gamma_i)
   !! @param TPT effective T_p/T - ion quantum parameter
   !! @param F free energy per kT per ion
   function ocp_solid_anharmonic_free_energy(GAMI,TPT) result(F)
      type(skye_real), intent(in) :: GAMI,TPT
      type(skye_real) :: F

      real(dp), parameter :: A1 = 10.9d0
      real(dp), parameter :: A2 = 247d0
      real(dp), parameter :: A3 = 1.765d5
      real(dp), parameter :: B1 = 0.12d0  ! coefficient of \eta^2/\Gamma at T=0

      type(skye_real) :: TPT2

      TPT2=TPT*TPT

      F = -(A1 / GAMI + A2 / (2d0 * pow2(GAMI)) + A3 / (3d0 * pow3(GAMI)))
      F = F * exp(-(B1 / A1) * TPT2)  ! suppress.factor of classical anharmonicity
      F = F - B1 * TPT2 / GAMI  ! Quantum correction
   end function ocp_solid_anharmonic_free_energy

   !> Computes the harmonic non-ideal free energy of a
   !! one-component plasma in the solid phase using fits due to
   !! Baiko, Potekhin, & Yakovlev (2001). Includes both classical
   !! and quantum corrections.
   !!
   !! For a more recent reference and more mathematical detail see Appendix B.2 of
   !! A. Y. Potekhin and G. Chabrier: Equation of state for magnetized Coulomb plasmas
   !!
   !! Based on the routines HLfit12 and FHARM12 due to Potekhin and Chabrier.
   !!
   !! @param GAMI Ion coupling parameter (Gamma_i)
   !! @param TPT effective T_p/T - ion quantum parameter
   !! @param F free energy per kT per ion
   function ocp_solid_harmonic_free_energy(GAMI,TPT_in) result(F)
      ! Inputs
      type(skye_real), intent(in) :: GAMI,TPT_in

      ! Intermediates
      type(skye_real) :: TPT, UP, DN, EA, EB, EG, E0
      type(skye_real) :: Fth, U0

      ! Output
      type(skye_real) :: F

      real(dp), parameter :: CM = .895929256d0  ! Madelung
      real(dp), parameter :: EPS=1d-5

      ! BCC lattice.
      ! Empirically the Potekhin & Chabrier fit to the BCC lattice produces
      ! a lower free energy than their fit to the FCC lattice in all cases of
      ! interest (and no cases of which I am aware), so we can specialize
      ! to the BCC case.
      real(dp), parameter :: CLM=-2.49389d0  ! 3*ln<\omega/\omega_p>
      real(dp), parameter :: U1=0.5113875d0
      real(dp), parameter :: ALPHA=0.265764d0
      real(dp), parameter :: BETA=0.334547d0
      real(dp), parameter :: GAMMA=0.932446d0
      real(dp), parameter :: A1=0.1839d0
      real(dp), parameter :: A2=0.593586d0
      real(dp), parameter :: A3=0.0054814d0
      real(dp), parameter :: A4=5.01813d-4
      real(dp), parameter :: A6=3.9247d-7
      real(dp), parameter :: A8=5.8356d-11
      real(dp), parameter :: B0=261.66d0
      real(dp), parameter :: B2=7.07997d0
      real(dp), parameter :: B4=0.0409484d0
      real(dp), parameter :: B5=0.000397355d0
      real(dp), parameter :: B6=5.11148d-5
      real(dp), parameter :: B7=2.19749d-6
      real(dp), parameter :: C9=0.004757014d0
      real(dp), parameter :: C11=0.0047770935d0
      real(dp), parameter :: B9=A6*C9
      real(dp), parameter :: B11=A8*C11


      TPT = TPT_in

      if (TPT > 1d0/EPS) then  ! asymptote of Eq.(13) of BPY'01
         F=-1d0 / (C11*TPT*TPT*TPT)
      else if (TPT < EPS) then  ! Eq.(17) of BPY'01
         F=3d0*log(TPT)+CLM-1.5d0*U1*TPT+TPT*TPT/24.d0
      else
         UP=1d0+TPT*(A1+TPT*(A2+TPT*(A3+TPT*(A4+TPT*TPT*(A6+TPT*TPT*A8)))))
         DN=B0+TPT*TPT*(B2+TPT*TPT*(B4+TPT*(B5+TPT*(B6+TPT*(B7+TPT*TPT*(B9+TPT*TPT*B11))))))

         EA=exp(-ALPHA*TPT)
         EB=exp(-BETA*TPT)
         EG=exp(-GAMMA*TPT)

         F=log(1.d0-EA)+log(1.d0-EB)+log(1.d0-EG)-UP/DN  ! F_{thermal}/NT
      end if

      U0=-CM*GAMI       ! perfect lattice
      E0=1.5d0*U1*TPT   ! zero-point energy
      Fth=F+E0          ! Thermal component
      F=U0+Fth          ! Total

      F = F -3d0 * log(TPT) + 1.5d0*log(GAMI) + 1.323515d0     ! Subtract out ideal free energy
                                                               ! We use this form because it's what PC fit against
                                                               ! in producing FHARM

   end function ocp_solid_harmonic_free_energy

   !> Calculates an exponential with cutoffs to prevent over/underflow.
   !!
   !! @param x Input to take the exponential of.
   !! @param ex Output (exp(x) clipped to avoid over/underflow).
   type(skye_real) function safe_exp(x) result(ex)
      type(skye_real), intent(in) :: x
      ex = exp(max(-1d2,min(1d2,x)))
   end function safe_exp

   !> Calculates a tanh with cutoffs to prevent over/underflow.
   !!
   !! @param x Input to take the exponential of.
   !! @param ex Output (exp(x) clipped to avoid over/underflow).
   type(skye_real) function safe_tanh(x) result(th)
      type(skye_real), intent(in) :: x
      th = tanh(max(-1d2,min(1d2,x)))
   end function safe_tanh

   !> Calculates the electron-ion screening corrections to the free energy
   !! of a one-component plasma in the solid phase using the fits of Potekhin & Chabrier 2013.
   !! In the non-degenerate limit we smoothly transition to the liquid-phase screening
   !! free energy, which is just an easy way to ensure we reproduce the Debye-Huckel limit.
   !!
   !! @param Z ion charge
   !! @param mi ion mass in amu
   !! @param ge electron interaction parameter
   !! @param rs non-dimensionalized electron radius
   !! @param Fliq Liquid screening free energy correction per ion per kT
   !! @param F non-ideal free energy
   function ocp_solid_screening_free_energy_correction(Z, mi, ge, rs, Fliq) result(F)
         use skye_coulomb_liquid, only: me_in_amu
         real(dp), intent(in) :: Z, mi
         type(skye_real), intent(in) :: ge, rs, Fliq

         real(dp) :: s, b1, b2, b3, b4, COTPT
         real(dp), parameter :: aTF = 0.00352d0

         type(skye_real) :: TPT, f_inf, A, Q, xr, supp, g, alpha, gr, switch
         type(skye_real) :: F

         s = 1d0 / (1d0 + 1d-2 * pre_z(int(Z))% logz_3_2 + 0.097d0 / pre_z(int(Z))% z2)
         b1 = 1d0 - 1.1866d0 * pre_z(int(Z))% zm0p267 + 0.27d0 / Z
         b2 = 1d0 + (2.25d0 * pre_z(int(Z))% zm1_3) * (1d0 + 0.684d0 * pre_z(int(Z))% z5 + 0.222d0 * pre_z(int(Z))% z6) &
                  / (1d0 + 0.222d0 * pre_z(int(Z))% z6)
         b3 = 41.5d0 / (1d0 + pre_z(int(Z))% logz)
         b4 = 0.395d0 * pre_z(int(Z))% logz + 0.347d0 * pre_z(int(Z))% zm3_2

         g = ge * pre_z(int(Z))% z5_3

         COTPT = sqrt(3d0 * me_in_amu / mi) / pre_z(int(Z))% z7_6
         TPT = g * COTPT / sqrt(RS)
         supp = safe_exp(-pow2(0.205d0 * TPT))
         Q = sqrt((pow2(0.205d0 * TPT) + log(1d0 + supp)) / log(eulernum - (eulernum - 2d0) * supp))

         xr = pow(9d0 * pi / 4d0, 1d0/3d0) * fine / rs
         A = (b3 + 17.9d0 * pow2(xr)) / (1d0 + b4 * pow2(xr))
         f_inf = aTF * pre_z(int(Z))% z2_3 * b1 * sqrt(1d0 + b2 / pow2(xr))

         F = -f_inf * g * (1d0 + A * pow(Q / g, s))

         gr = sqrt(1d0 + pow2(xr))
         alpha = 3d0 * pow(4d0 / (9d0 * pi), 2d0/3d0) * (rs / ge) * gr

         switch = pow3(safe_tanh(2d0*alpha))
         F = switch * Fliq + (1d0 - switch) * F

   end function ocp_solid_screening_free_energy_correction
