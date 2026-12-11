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

contains
   subroutine association_sum(complete, n, V, T)
      use yaeos__models_association_pcsaft, only: PCSAFTAssociation, init_pcsaft_association
      use yaeos__models_ar_saft_pcsaft_dispersion, only: PCSAFTDispersion, init_pcsaft_dispersion
      type(PCSAFT), intent(in) :: complete
      real(pr), intent(in) :: n(:)
      real(pr), intent(in) :: V
      real(pr), intent(in) :: T
      real(pr), parameter :: tol = 1e-10_pr

      type(PCSAFTDispersion) :: non_associating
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

      non_associating = init_pcsaft_dispersion(m, sigma, epsilon_k)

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
