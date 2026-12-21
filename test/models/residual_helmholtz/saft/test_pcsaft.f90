program test_pcsaft
   use yaeos, only: pr, PCSAFT, init_pcsaft, EquilibriumState, saturation_pressure
   use testing_aux, only: test_title, assert
   use auxiliar_functions, only: allclose, isclose
   implicit none

   real(pr), parameter :: m(4) = [1.3403_pr, 1.0656_pr, 1._pr, 1.6069_pr]
   real(pr), parameter :: sigma(4) = [3.8582_pr, 3.0007_pr, 3.7039_pr, 3.5206_pr]
   real(pr), parameter :: epsilon_k(4) = [211.59_pr, 366.51_pr, 150.03_pr, 191.42_pr]
   integer, parameter :: sites_a(4) = [2, 1, 0, 0]
   integer, parameter :: sites_b(4) = [0, 1, 0, 0]
   real(pr), parameter :: epsilon_assoc(4) = [3044.4_pr, 2500.7_pr, 0._pr, 0._pr]
   real(pr), parameter :: kappa_assoc(4) = [0.07555_pr, 0.034868_pr, 0._pr, 0._pr]

   real(pr), parameter :: n(4) = [5._pr, 4._pr, 10._pr, 15._pr] ! mol
   real(pr), parameter :: V = 20._pr ! L
   real(pr), parameter :: T = 350._pr ! K
   type(PCSAFT) :: mixture

   write(*, *) test_title("PC-SAFT EoS")

   mixture = init_pcsaft(&
      m, sigma, epsilon_k, sites_a=sites_a, sites_b=sites_b, &
      epsilon_assoc=epsilon_assoc, kappa_assoc=kappa_assoc &
      )

   call association_sum(mixture, n, V, T)
   call check_consistency(mixture, n, V, T)
   call check_individual_calls(mixture, n, V, T)
   call check_numeric_derivatives(mixture, n, V, T)
   call pure_association_critical_temperature()
   call pt_methane_hexane()
   call esper_five_components()
   call esper_five_non_associating_components()

contains
   subroutine esper_five_components()
      use yaeos__models_ar_saft_pcsaft_no_assoc, only: PCSAFTNoAssoc, init_pcsaft_no_assoc
      use yaeos__models_ar_saft_pcsaft_association, only: PCSAFTAssociation, init_pcsaft_association
      ! Esper et al. parameters from the FeOs PC-SAFT database. Order:
      ! 1,3-butanediol, acetone, methanol, ethyl acetate, hexane.
      ! A and B labels are exchanged globally to match the notebook.
      real(pr), parameter :: m(5) = [3.16848_pr, 2.78618_pr, 2.25965_pr, 3.60057_pr, 3.06506_pr]
      real(pr), parameter :: sigma(5) = [3.48257_pr, 3.24884_pr, 2.83016_pr, 3.27103_pr, 3.79083_pr]
      real(pr), parameter :: epsilon_k(5) = [278.45358_pr, 231.11777_pr, 183.58634_pr, 227.01764_pr, 236.46956_pr]
      integer, parameter :: sites_a(5) = [2, 1, 1, 2, 0]
      integer, parameter :: sites_b(5) = [2, 0, 1, 0, 0]
      real(pr), parameter :: epsilon_assoc(5) = [1965.5371_pr, 0._pr, 2465.13545_pr, 0._pr, 0._pr]
      real(pr), parameter :: kappa_assoc(5) = [0.02784_pr, 0._pr, 0.08716_pr, 0._pr, 0._pr]
      real(pr), parameter :: n(5) = [5._pr, 4._pr, 10._pr, 6._pr, 15._pr] ! mol
      real(pr), parameter :: V = 100._pr ! L
      real(pr), parameter :: T = 303.15_pr ! K
      real(pr), parameter :: tol = 1.e-10_pr

      ! FeOs 0.11.0 at the same state, with dipole moments omitted to match
      ! this PC-SAFT implementation. Values use bar, L, K, and mol.
      real(pr), parameter :: Ar_ref = -4.7078781953959e+02_pr
      real(pr), parameter :: P_ref = 5.782555497153848_pr
      real(pr), parameter :: lnphi_ref(5) = [ &
         -0.8228871934300255_pr, -0.01140805544088996_pr, -0.4438947393982455_pr, &
         -0.1887427058239300_pr, -0.2512085296457067_pr &
         ]
      real(pr), parameter :: Ar_hard_sphere_ref = 173.59200737066655_pr
      real(pr), parameter :: Ar_hard_chain_ref = -71.20340562518720_pr
      real(pr), parameter :: Ar_dispersion_ref = -435.6961540310265_pr
      real(pr), parameter :: Ar_base_ref = Ar_hard_sphere_ref + Ar_hard_chain_ref + Ar_dispersion_ref
      real(pr), parameter :: Ar_assoc_ref = -137.48026725404654_pr
      real(pr), parameter :: ArV_ref = 4.2995618736188e+00_pr
      real(pr), parameter :: ArT_ref = 3.0190333046630e+00_pr
      real(pr), parameter :: Arn_ref(5) = [ &
         -3.4753179011190e+01_pr, -1.4299609228340e+01_pr, -2.5200563000726e+01_pr, &
         -1.8769381126007e+01_pr, -2.0343850544590e+01_pr &
         ]
      real(pr), parameter :: ArV2_ref = -7.9847151446988e-02_pr
      real(pr), parameter :: ArTV_ref = -2.0576521058295e-02_pr
      real(pr), parameter :: ArT2_ref = -4.3748573833566e-02_pr
      real(pr), parameter :: ArVn_ref(5) = [ &
         3.0663688238823e-01_pr, 1.3583748112581e-01_pr, 1.9637364088951e-01_pr, &
         1.7718168856773e-01_pr, 1.9209028453019e-01_pr &
         ]
      real(pr), parameter :: ArTn_ref(5) = [ &
         2.3558373896812e-01_pr, 3.4988363265957e-02_pr, 2.7373114997438e-01_pr, &
         4.6244985759440e-02_pr, 4.9602123219173e-02_pr &
         ]
      real(pr), parameter :: Arn2_ref(5, 5) = reshape([ &
         -1.2707871760893e+00_pr, -4.4466583679861e-01_pr, -9.5505458909550e-01_pr, &
         -5.8507400214443e-01_pr, -6.3133994049071e-01_pr, &
         -4.4466583679861e-01_pr, -2.9300724488049e-01_pr, -1.6536217289451e-01_pr, &
         -3.8068165516685e-01_pr, -4.1671188594132e-01_pr, &
         -9.5505458909550e-01_pr, -1.6536217289451e-01_pr, -9.3928590170050e-01_pr, &
         -2.0795041136958e-01_pr, -2.3733873111152e-01_pr, &
         -5.8507400214443e-01_pr, -3.8068165516685e-01_pr, -2.0795041136958e-01_pr, &
         -5.0167189588660e-01_pr, -5.4536911575790e-01_pr, &
         -6.3133994049071e-01_pr, -4.1671188594132e-01_pr, -2.3733873111152e-01_pr, &
         -5.4536911575790e-01_pr, -5.8265861340919e-01_pr &
         ], [5, 5])

      type(PCSAFT) :: model
      type(PCSAFTNoAssoc) :: non_associating
      type(PCSAFTAssociation) :: association
      real(pr) :: P
      real(pr) :: lnphi(5)
      real(pr) :: Ar
      real(pr) :: Ar_base
      real(pr) :: Ar_assoc
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(5)
      real(pr) :: ArV2
      real(pr) :: ArTV
      real(pr) :: ArT2
      real(pr) :: ArVn(5)
      real(pr) :: ArTn(5)
      real(pr) :: Arn2(5, 5)

      model = init_pcsaft(&
         m, sigma, epsilon_k, sites_a=sites_a, sites_b=sites_b, &
         epsilon_assoc=epsilon_assoc, kappa_assoc=kappa_assoc &
         )

      call model%pressure(n, V, T, P=P)
      call model%lnphi_vt(n, V, T, lnphi=lnphi)
      call assert(isclose(P, P_ref, tol, 0._pr), "Esper mixture: pressure against FeOs")
      call assert(all(isclose(lnphi, lnphi_ref, tol, 0._pr)), "Esper mixture: lnphi against FeOs")

      call model%residual_helmholtz(n, V, T, &
         Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, &
         ArTV=ArTV, ArV2=ArV2, ArT2=ArT2, &
         ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)

      call assert(isclose(Ar, Ar_ref, tol, 0._pr), "Esper mixture: Ar against FeOs")

      non_associating = init_pcsaft_no_assoc(m, sigma, epsilon_k)
      association = init_pcsaft_association(m, sigma, epsilon_k, sites_a, sites_b, epsilon_assoc, kappa_assoc)

      call non_associating%residual_helmholtz(n, V, T, Ar=Ar_base)
      call association%residual_helmholtz(n, V, T, Ar=Ar_assoc)

      call assert(isclose(Ar_base, Ar_base_ref, tol, 0._pr), "Esper mixture: non-associating Ar against FeOs")
      call assert(isclose(Ar_assoc, Ar_assoc_ref, tol, 0._pr), "Esper mixture: associating Ar against FeOs")
      call assert(isclose(ArV, ArV_ref, tol, 0._pr), "Esper mixture: ArV against FeOs")
      call assert(isclose(ArT, ArT_ref, tol, 0._pr), "Esper mixture: ArT against FeOs")
      call assert(all(isclose(Arn, Arn_ref, tol, 0._pr)), "Esper mixture: Arn against FeOs")
      call assert(isclose(ArV2, ArV2_ref, tol, 0._pr), "Esper mixture: ArV2 against FeOs")
      call assert(isclose(ArTV, ArTV_ref, tol, 0._pr), "Esper mixture: ArTV against FeOs")
      call assert(isclose(ArT2, ArT2_ref, tol, 0._pr), "Esper mixture: ArT2 against FeOs")
      call assert(all(isclose(ArVn, ArVn_ref, tol, 0._pr)), "Esper mixture: ArVn against FeOs")
      call assert(all(isclose(ArTn, ArTn_ref, tol, 0._pr)), "Esper mixture: ArTn against FeOs")
      call assert(all(isclose(Arn2, Arn2_ref, tol, 0._pr)), "Esper mixture: Arn2 against FeOs")
   end subroutine esper_five_components

   subroutine esper_five_non_associating_components()
      use yaeos__models_ar_saft_pcsaft_no_assoc, only: PCSAFTNoAssoc, init_pcsaft_no_assoc
      use yaeos__models_ar_saft_pcsaft_association, only: PCSAFTAssociation, init_pcsaft_association
      ! Esper et al. parameters from the FeOs PC-SAFT database. Order:
      ! Methane, ethane, propane, pentane, cyclohexane.
      real(pr), parameter :: m(5) = [1.0_pr, 1.60689_pr, 1.98602_pr, 2.74869_pr, 2.50027_pr]
      real(pr), parameter :: sigma(5) = [3.70051_pr, 3.51681_pr, 3.6244_pr, 3.72936_pr, 3.85128_pr]
      real(pr), parameter :: epsilon_k(5) = [150.07147_pr, 191.45389_pr, 209.08586_pr, 228.73279_pr, 280.36899_pr]
      integer, parameter :: sites(5) = 0
      real(pr), parameter :: assoc_parameters(5) = 0._pr
      real(pr), parameter :: n(5) = [5._pr, 4._pr, 10._pr, 6._pr, 15._pr] ! mol
      real(pr), parameter :: V = 100._pr ! L
      real(pr), parameter :: T = 303.15_pr ! K
      real(pr), parameter :: tol = 1.e-10_pr

      ! FeOs 0.11.0 references from prueba.ipynb. Values use bar, L, K, and mol.
      real(pr), parameter :: Ar_ref = -2.3265421147780776e+02_pr
      real(pr), parameter :: P_ref = 7.8157910461506415e+00_pr
      real(pr), parameter :: lnphi_ref(5) = [ &
         1.289394018336119e-01_pr, 3.319512378367584e-03_pr, -1.021515033034924e-01_pr, &
         -3.116766289275736e-01_pr, -3.869037577585382e-01_pr &
         ]
      real(pr), parameter :: Ar_hard_sphere_ref = 1.1893653495079332e+02_pr
      real(pr), parameter :: Ar_hard_chain_ref = -3.9229787413566626e+01_pr
      real(pr), parameter :: Ar_dispersion_ref = -3.1236095901503444e+02_pr
      real(pr), parameter :: Ar_base_ref = Ar_hard_sphere_ref + Ar_hard_chain_ref + Ar_dispersion_ref
      real(pr), parameter :: ArV_ref = 2.2663263246219763e+00_pr
      real(pr), parameter :: ArT_ref = 5.5658383695436731e-01_pr
      real(pr), parameter :: Arn_ref(5) = [ &
         -3.167743686518149e+00_pr, -6.334029860496287e+00_pr, -8.992457758794064e+00_pr, &
         -1.427360003046372e+01_pr, -1.616972188631377e+01_pr &
         ]
      real(pr), parameter :: ArV2_ref = -4.4135097266847723e-02_pr
      real(pr), parameter :: ArTV_ref = -5.3625503901879980e-03_pr
      real(pr), parameter :: ArT2_ref = -2.2365715998002118e-03_pr
      real(pr), parameter :: ArVn_ref(5) = [ &
         3.088211498931943e-02_pr, 6.111860926758863e-02_pr, 8.645785717860609e-02_pr, &
         1.367991631674478e-01_pr, 1.552834109251377e-01_pr &
         ]
      real(pr), parameter :: ArTn_ref(5) = [ &
         9.126161942677421e-03_pr, 1.617964560425049e-02_pr, 2.224418336904637e-02_pr, &
         3.422242287209527e-02_pr, 3.698087419464955e-02_pr &
         ]
      real(pr), parameter :: Arn2_ref(5, 5) = reshape([ &
         -3.490297262088463e-02_pr, -4.912361849971771e-02_pr, -6.236750955883456e-02_pr, &
         -8.850990143431708e-02_pr, -1.041645105089600e-01_pr, -4.912361849971771e-02_pr, &
         -8.729739016267986e-02_pr, -1.202518548705854e-01_pr, -1.856571536829062e-01_pr, &
         -2.133727868537511e-01_pr, -6.236750955883458e-02_pr, -1.202518548705854e-01_pr, &
         -1.692088680936974e-01_pr, -2.664704757632621e-01_pr, -3.041352810045039e-01_pr, &
         -8.850990143431708e-02_pr, -1.856571536829062e-01_pr, -2.664704757632621e-01_pr, &
         -4.271488425650351e-01_pr, -4.844760254545831e-01_pr, -1.041645105089600e-01_pr, &
         -2.133727868537511e-01_pr, -3.041352810045039e-01_pr, -4.844760254545831e-01_pr, &
         -5.470545619854298e-01_pr &
         ], [5, 5])

      type(PCSAFT) :: model
      type(PCSAFTNoAssoc) :: non_associating
      type(PCSAFTAssociation) :: association
      real(pr) :: P
      real(pr) :: lnphi(5)
      real(pr) :: Ar
      real(pr) :: Ar_base
      real(pr) :: Ar_assoc
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(5)
      real(pr) :: ArV2
      real(pr) :: ArTV
      real(pr) :: ArT2
      real(pr) :: ArVn(5)
      real(pr) :: ArTn(5)
      real(pr) :: Arn2(5, 5)

      model = init_pcsaft(m, sigma, epsilon_k)

      call model%pressure(n, V, T, P=P)
      call model%lnphi_vt(n, V, T, lnphi=lnphi)
      call assert(isclose(P, P_ref, tol, 0._pr), "Esper non-associating mixture: pressure against FeOs")
      ! Ethane's lnphi is close to zero, where the absolute error is more informative.
      call assert(all(isclose(lnphi, lnphi_ref, tol, 1.e-12_pr)), &
         "Esper non-associating mixture: lnphi against FeOs")

      call model%residual_helmholtz(n, V, T, &
         Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, &
         ArTV=ArTV, ArV2=ArV2, ArT2=ArT2, &
         ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)

      call assert(isclose(Ar, Ar_ref, tol, 0._pr), "Esper non-associating mixture: Ar against FeOs")

      non_associating = init_pcsaft_no_assoc(m, sigma, epsilon_k)
      association = init_pcsaft_association(m, sigma, epsilon_k, sites, sites, assoc_parameters, assoc_parameters)

      call non_associating%residual_helmholtz(n, V, T, Ar=Ar_base)
      call association%residual_helmholtz(n, V, T, Ar=Ar_assoc)

      call assert(isclose(Ar_base, Ar_base_ref, tol, 0._pr), "Esper non-associating mixture: non-associating Ar against FeOs")
      call assert(isclose(Ar_assoc, 0._pr, 0._pr, 0._pr), "Esper non-associating mixture: zero associating Ar")
      call assert(isclose(ArV, ArV_ref, tol, 0._pr), "Esper non-associating mixture: ArV against FeOs")
      call assert(isclose(ArT, ArT_ref, tol, 0._pr), "Esper non-associating mixture: ArT against FeOs")
      call assert(all(isclose(Arn, Arn_ref, tol, 0._pr)), "Esper non-associating mixture: Arn against FeOs")
      call assert(isclose(ArV2, ArV2_ref, tol, 0._pr), "Esper non-associating mixture: ArV2 against FeOs")
      call assert(isclose(ArTV, ArTV_ref, tol, 0._pr), "Esper non-associating mixture: ArTV against FeOs")
      call assert(isclose(ArT2, ArT2_ref, tol, 0._pr), "Esper non-associating mixture: ArT2 against FeOs")
      call assert(all(isclose(ArVn, ArVn_ref, tol, 0._pr)), "Esper non-associating mixture: ArVn against FeOs")
      call assert(all(isclose(ArTn, ArTn_ref, tol, 0._pr)), "Esper non-associating mixture: ArTn against FeOs")
      call assert(all(isclose(Arn2, Arn2_ref, tol, 0._pr)), "Esper non-associating mixture: Arn2 against FeOs")
   end subroutine esper_five_non_associating_components

   subroutine association_sum(complete, n, V, T)
      use yaeos__models_ar_saft_pcsaft_association, only: PCSAFTAssociation, init_pcsaft_association
      use yaeos__models_ar_saft_pcsaft_no_assoc, only: PCSAFTNoAssoc, init_pcsaft_no_assoc
      type(PCSAFT), intent(in) :: complete
      real(pr), intent(in) :: n(:)
      real(pr), intent(in) :: V
      real(pr), intent(in) :: T
      real(pr), parameter :: tol = 1e-10_pr

      type(PCSAFTNoAssoc) :: non_associating
      type(PCSAFTAssociation) :: association
      real(pr) :: Ar
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(size(n))
      real(pr) :: ArTV
      real(pr) :: ArV2
      real(pr) :: ArT2
      real(pr) :: ArVn(size(n))
      real(pr) :: ArTn(size(n))
      real(pr) :: Arn2(size(n), size(n))

      real(pr) :: Ar_base
      real(pr) :: ArV_base
      real(pr) :: ArT_base
      real(pr) :: Arn_base(size(n))
      real(pr) :: ArTV_base
      real(pr) :: ArV2_base
      real(pr) :: ArT2_base
      real(pr) :: ArVn_base(size(n))
      real(pr) :: ArTn_base(size(n))
      real(pr) :: Arn2_base(size(n), size(n))

      real(pr) :: Ar_assoc
      real(pr) :: ArV_assoc
      real(pr) :: ArT_assoc
      real(pr) :: Arn_assoc(size(n))
      real(pr) :: ArTV_assoc
      real(pr) :: ArV2_assoc
      real(pr) :: ArT2_assoc
      real(pr) :: ArVn_assoc(size(n))
      real(pr) :: ArTn_assoc(size(n))
      real(pr) :: Arn2_assoc(size(n), size(n))

      non_associating = init_pcsaft_no_assoc(m, sigma, epsilon_k)

      association = init_pcsaft_association(&
         m, sigma, epsilon_k, sites_a, sites_b, epsilon_assoc, kappa_assoc &
         )

      ! Evaluate the total and both contributions at the same (n, V, T).
      call complete%residual_helmholtz(n, V, T, &
         Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, &
         ArTV=ArTV, ArV2=ArV2, ArT2=ArT2, &
         ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)

      call non_associating%residual_helmholtz(n, V, T, &
         Ar=Ar_base, ArV=ArV_base, ArT=ArT_base, Arn=Arn_base, &
         ArTV=ArTV_base, ArV2=ArV2_base, ArT2=ArT2_base, &
         ArVn=ArVn_base, ArTn=ArTn_base, Arn2=Arn2_base)

      call association%residual_helmholtz(n, V, T, &
         Ar=Ar_assoc, ArV=ArV_assoc, ArT=ArT_assoc, Arn=Arn_assoc, &
         ArTV=ArTV_assoc, ArV2=ArV2_assoc, ArT2=ArT2_assoc, &
         ArVn=ArVn_assoc, ArTn=ArTn_assoc, Arn2=Arn2_assoc)

      call assert(Ar_assoc < 0, "Association lowers the Helmholtz energy")
      call assert(abs(Ar - Ar_base - Ar_assoc) < tol, "Sum of Ar contributions")
      call assert(abs(ArV - ArV_base - ArV_assoc) < tol, "Sum of ArV contributions")
      call assert(abs(ArT - ArT_base - ArT_assoc) < tol, "Sum of ArT contributions")
      call assert(all(abs(Arn - Arn_base - Arn_assoc) < tol), "Sum of Arn contributions")
      call assert(abs(ArTV - ArTV_base - ArTV_assoc) < tol, "Sum of ArTV contributions")
      call assert(abs(ArV2 - ArV2_base - ArV2_assoc) < tol, "Sum of ArV2 contributions")
      call assert(abs(ArT2 - ArT2_base - ArT2_assoc) < tol, "Sum of ArT2 contributions")
      call assert(all(abs(ArVn - ArVn_base - ArVn_assoc) < tol), "Sum of ArVn contributions")
      call assert(all(abs(ArTn - ArTn_base - ArTn_assoc) < tol), "Sum of ArTn contributions")
      call assert(all(abs(Arn2 - Arn2_base - Arn2_assoc) < tol), "Sum of Arn2 contributions")
   end subroutine association_sum

   subroutine pure_association_critical_temperature()
      real(pr), parameter :: m(1) = [1.0_pr]
      real(pr), parameter :: sigma(1) = [3.7_pr]
      real(pr), parameter :: epsilon_k(1) = [150.0_pr]
      real(pr), parameter :: epsilon_assoc(1) = [800.0_pr]
      real(pr), parameter :: kappa_assoc(1) = [0.03_pr]

      type(PCSAFT) :: complete
      type(PCSAFT) :: non_associating

      non_associating = init_pcsaft(m, sigma, epsilon_k)

      complete = init_pcsaft(m, sigma, epsilon_k, sites_a=[1], sites_b=[1], &
         epsilon_assoc=epsilon_assoc, kappa_assoc=kappa_assoc)

      ! The pure-component critical calculation must see the added attraction.
      call assert(complete%components%Tc(1) > non_associating%components%Tc(1), &
         "Association raises the pure-component critical temperature")
   end subroutine pure_association_critical_temperature

   subroutine check_consistency(model, n, V, T)
      use yaeos__consistency, only: ar_consistency
      type(PCSAFT), intent(in) :: model
      real(pr), intent(in) :: n(:)
      real(pr), intent(in) :: V
      real(pr), intent(in) :: T
      real(pr) :: eq31
      real(pr) :: eq33(size(n), size(n))
      real(pr) :: eq34(size(n))
      real(pr) :: eq36
      real(pr) :: eq37
      real(pr), parameter :: tol = 1e-12_pr

      call ar_consistency(model, n, V, T, &
         eq31=eq31, eq33=eq33, eq34=eq34, eq36=eq36, eq37=eq37 &
         )

      call assert(abs(eq31) < tol * sum(n), "Residual Gibbs energy from fugacity coefficients")
      call assert(all(abs(eq33) < tol), "Symmetry of fugacity composition derivatives")
      call assert(all(abs(eq34) < tol), "Gibbs-Duhem composition identity")
      call assert(abs(eq36) < tol, "Pressure derivatives of fugacity coefficients")
      call assert(abs(eq37) < tol, "Temperature derivatives of fugacity coefficients")
   end subroutine check_consistency

   subroutine check_individual_calls(model, n, V, T)
      type(PCSAFT), intent(in) :: model
      real(pr), intent(in) :: n(:)
      real(pr), intent(in) :: V
      real(pr), intent(in) :: T

      real(pr) :: Ar
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(size(n))
      real(pr) :: ArTV
      real(pr) :: ArV2
      real(pr) :: ArT2
      real(pr) :: ArVn(size(n))
      real(pr) :: ArTn(size(n))
      real(pr) :: Arn2(size(n), size(n))

      real(pr) :: Ar_ref
      real(pr) :: ArV_ref
      real(pr) :: ArT_ref
      real(pr) :: Arn_ref(size(n))
      real(pr) :: ArTV_ref
      real(pr) :: ArV2_ref
      real(pr) :: ArT2_ref
      real(pr) :: ArVn_ref(size(n))
      real(pr) :: ArTn_ref(size(n))
      real(pr) :: Arn2_ref(size(n), size(n))

      call model%residual_helmholtz(n, V, T, &
         Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, &
         ArTV=ArTV, ArV2=ArV2, ArT2=ArT2, &
         ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)

      ! Request each output alone and compare it with the simultaneous call.
      call model%residual_helmholtz(n, V, T, Ar=Ar_ref)
      call model%residual_helmholtz(n, V, T, ArV=ArV_ref)
      call model%residual_helmholtz(n, V, T, ArT=ArT_ref)
      call model%residual_helmholtz(n, V, T, Arn=Arn_ref)

      call model%residual_helmholtz(n, V, T, ArTV=ArTV_ref)
      call model%residual_helmholtz(n, V, T, ArV2=ArV2_ref)
      call model%residual_helmholtz(n, V, T, ArT2=ArT2_ref)

      call model%residual_helmholtz(n, V, T, ArVn=ArVn_ref)
      call model%residual_helmholtz(n, V, T, ArTn=ArTn_ref)
      call model%residual_helmholtz(n, V, T, Arn2=Arn2_ref)

      call assert(isclose(Ar, Ar_ref, 1e-12_pr), "Individual Ar")
      call assert(isclose(ArV, ArV_ref, 1e-12_pr), "Individual ArV")
      call assert(isclose(ArT, ArT_ref, 1e-12_pr), "Individual ArT")
      call assert(all(isclose(Arn, Arn_ref, 1e-12_pr)), "Individual Arn")

      call assert(isclose(ArTV, ArTV_ref, 1e-12_pr), "Individual ArTV")
      call assert(isclose(ArV2, ArV2_ref, 1e-12_pr), "Individual ArV2")
      call assert(isclose(ArT2, ArT2_ref, 1e-12_pr), "Individual ArT2")

      call assert(all(isclose(ArVn, ArVn_ref, 1e-12_pr)), "Individual ArVn")
      call assert(all(isclose(ArTn, ArTn_ref, 1e-12_pr)), "Individual ArTn")
      call assert(all(isclose(Arn2, Arn2_ref, 1e-12_pr)), "Individual Arn2")
   end subroutine check_individual_calls

   subroutine check_numeric_derivatives(model, n, V, T)
      use yaeos__consistency, only: numeric_ar_derivatives
      type(PCSAFT), intent(in) :: model
      real(pr), intent(in) :: n(:)
      real(pr), intent(in) :: V
      real(pr), intent(in) :: T

      real(pr) :: Ar
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(size(n))
      real(pr) :: ArTV
      real(pr) :: ArV2
      real(pr) :: ArT2
      real(pr) :: ArVn(size(n))
      real(pr) :: ArTn(size(n))
      real(pr) :: Arn2(size(n), size(n))

      real(pr) :: Ar_ref
      real(pr) :: ArV_ref
      real(pr) :: ArT_ref
      real(pr) :: Arn_ref(size(n))
      real(pr) :: ArTV_ref
      real(pr) :: ArV2_ref
      real(pr) :: ArT2_ref
      real(pr) :: ArVn_ref(size(n))
      real(pr) :: ArTn_ref(size(n))
      real(pr) :: Arn2_ref(size(n), size(n))

      call model%residual_helmholtz(n, V, T, &
         Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, &
         ArTV=ArTV, ArV2=ArV2, ArT2=ArT2, &
         ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)

      ! First derivatives use small perturbations to limit truncation error.
      call numeric_ar_derivatives(model, n, V, T, &
         d_n=0.0001_pr, d_v=0.0002_pr, d_t=0.001_pr, &
         Ar=Ar_ref, ArV=ArV_ref, ArT=ArT_ref, Arn=Arn_ref)

      call assert(isclose(Ar, Ar_ref, 1e-12_pr), "Energy at the unperturbed state")
      call assert(isclose(ArV, ArV_ref, 2e-9_pr), "Finite difference ArV")
      call assert(isclose(ArT, ArT_ref, 2e-9_pr), "Finite difference ArT")
      call assert(all(isclose(Arn, Arn_ref, 2e-9_pr)), "Finite difference Arn")

      ! Second differences subtract nearly equal energies. Larger steps
      ! reduce cancellation, especially in the composition Hessian.
      call numeric_ar_derivatives(model, n, V, T, &
         d_n=0.004_pr, d_v=0.008_pr, d_t=0.04_pr, Ar=Ar_ref, &
         ArTV=ArTV_ref, ArV2=ArV2_ref, ArT2=ArT2_ref, &
         ArVn=ArVn_ref, ArTn=ArTn_ref, Arn2=Arn2_ref)

      call assert(isclose(ArTV, ArTV_ref, 2e-6_pr), "Finite difference ArTV")
      call assert(isclose(ArV2, ArV2_ref, 2e-6_pr), "Finite difference ArV2")
      call assert(isclose(ArT2, ArT2_ref, 2e-6_pr), "Finite difference ArT2")

      call assert(all(isclose(ArVn, ArVn_ref, 2e-6_pr)), "Finite difference ArVn")
      call assert(all(isclose(ArTn, ArTn_ref, 2e-6_pr)), "Finite difference ArTn")
      call assert(all(isclose(Arn2, Arn2_ref, 2e-6_pr)), "Finite difference Arn2")
   end subroutine check_numeric_derivatives

   subroutine pt_methane_hexane()
      real(pr) :: m(2)
      real(pr) :: sigma(2)
      real(pr) :: epsilon_k(2)
      real(pr) :: z(2)
      type(PCSAFT) :: model
      type(EquilibriumState) :: sat_point

      real(pr), parameter :: P_test = 95.087_pr ! bar
      real(pr), parameter :: y_test(2) = [0.98185_pr, 1 - 0.98185_pr]

      ! Component order is methane, then hexane.
      m = [1.0582, 3.3004]
      epsilon_k = [145.5257, 224.0780]
      sigma = [3.6316, 3.8639]
      model = init_pcsaft(m, sigma, epsilon_k)

      ! Bubble point of the equimolar liquid at 300 K.
      z = [0.5, 0.5]

      sat_point = saturation_pressure(&
         model, z, T=300._pr, kind="bubble", P0=10._pr &
         )

      call assert(abs(sat_point%P - P_test) < 1.0e-3_pr, &
         "PC-SAFT Methane/Hexane bubble point pressure test failed.")
      call assert(allclose(sat_point%y, y_test, rtol=1.0e-2_pr), &
         "PC-SAFT Methane/Hexane bubble point composition test failed.")
   end subroutine pt_methane_hexane
end program test_pcsaft
