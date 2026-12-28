program test_pcsaft_association
   use testing_aux, only: assert
   use yaeos__constants, only: pr
   use yaeos__models_ar_saft_pcsaft_association, only: PCSAFTAssociation, init_pcsaft_association
   implicit none

   real(pr), parameter :: n(4) = [5._pr, 4._pr, 10._pr, 15._pr] ! mol

   call test_symmetric_association()
   call test_symmetric_newton()
   call test_filtered_newton()
   call test_asymmetric_association()
   call test_trace_component_derivatives()
   call test_individual_outputs()

contains
   function mixture(sites_a, sites_b) result(term)
      integer, intent(in) :: sites_a(4)
      integer, intent(in) :: sites_b(4)
      type(PCSAFTAssociation) :: term

      ! saft (2b26522eb): both components of app/assoc_test.f90 followed by
      ! the first two nonassociating components of app/dios_pcsaft_plz.f90.
      term = init_pcsaft_association( &
         m=[1.3403_pr, 1.0656_pr, 1._pr, 1.6069_pr], &
         sigma=[3.8582_pr, 3.0007_pr, 3.7039_pr, 3.5206_pr], &
         epsilon_k=[211.59_pr, 366.51_pr, 150.03_pr, 191.42_pr], &
         sites_a=sites_a, sites_b=sites_b, &
         epsilon_assoc=[3044.4_pr, 2500.7_pr, 0._pr, 0._pr], &
         kappa_assoc=[0.07555_pr, 0.034868_pr, 0._pr, 0._pr])
   end function mixture

   subroutine test_symmetric_association()
      real(pr), parameter :: V = 100._pr ! L
      real(pr), parameter :: T = 303.15_pr ! K
      type(PCSAFTAssociation) :: term
      real(pr) :: Ar
      real(pr) :: t1, t2

      term = mixture([1, 1, 0, 0], [1, 1, 0, 0])
      call cpu_time(t1)
      call term%residual_helmholtz(n, V, T, Ar=Ar)
      call cpu_time(t2)
      print *, "Symmetric association [us]: ", (t2 - t1) * 1.e6_pr
      ! Both cases use R*T*calculate_association from saft (2b26522eb).
      call assert(close(Ar, -188.73214280430670_pr), "symmetric association Ar")

      ! Reference derivatives from saft with all 300 hyperdual iterations, so
      ! the small second derivatives also converge before the reference is recorded.
      block
         real(pr) :: ArV
         real(pr) :: ArT
         real(pr) :: ArTV
         real(pr) :: ArV2
         real(pr) :: ArT2
         real(pr) :: Arn(4)
         real(pr) :: ArVn(4)
         real(pr) :: ArTn(4)
         real(pr) :: Arn2(4,4)
         call term%residual_helmholtz(n, V, T, ArV=ArV, ArT=ArT, ArTV=ArTV, ArV2=ArV2, &
            ArT2=ArT2, Arn=Arn, ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)
         call assert(close(ArV, 1.011803681771372e+00_pr), "ArV")
         call assert(close(ArT, 2.542553877675917e+00_pr), "ArT")
         call assert(close(ArTV, -6.534087643902058e-03_pr), "ArTV")
         call assert(close(ArV2, -1.351266807115260e-02_pr), "ArV2")
         call assert(close(ArT2, -3.024762984178191e-02_pr), "ArT2")
         call assert(all(close(Arn, [ &
            -4.730694263682705e+01_pr, -1.305046359559237e+01_pr, &
            -3.695104172811606e-02_pr, -5.376219985500796e-02_pr])), "Arn")
         call assert(all(close(ArVn, [ &
            2.056316521717493e-01_pr, 7.689568054972191e-02_pr, &
            4.879231709051097e-04_pr, 7.097728232383349e-04_pr])), "ArVn")
         call assert(all(close(ArTn, [ &
            5.021032385403925e-01_pr, 1.694060076015015e-01_pr, &
            2.472102018935790e-04_pr, 3.566877959479849e-04_pr])), "ArTn")
         call assert(all(close(Arn2(1,:), [ &
            -3.127219916117534e+00_pr, -1.170911404665208e+00_pr, &
            -7.647285258377393e-03_pr, -1.112981102284382e-02_pr])), "Arn2(1,:)")
         call assert(all(close(Arn2(2,:), [ &
            -1.170911404665208e+00_pr, -4.384188410999356e-01_pr, &
            -2.558618255419942e-03_pr, -3.716632312813802e-03_pr])), "Arn2(2,:)")
         call assert(all(close(Arn2(3,:), [ &
            -7.647285258377393e-03_pr, -2.558618255419942e-03_pr, &
            -1.018691184857947e-05_pr, -1.463657723055491e-05_pr])), "Arn2(3,:)")
         call assert(all(close(Arn2(4,:), [ &
            -1.112981102284382e-02_pr, -3.716632312813802e-03_pr, &
            -1.463657723055490e-05_pr, -2.102214573690238e-05_pr])), "Arn2(4,:)")
      end block
   end subroutine test_symmetric_association

   subroutine test_symmetric_newton()
      type(PCSAFTAssociation) :: term
      real(pr) :: Ar

      term = mixture([1, 1, 0, 0], [1, 1, 0, 0])
      term%fixed_point_iterations = 2
      call term%residual_helmholtz(n, 100._pr, 303.15_pr, Ar=Ar)
      call assert(close(Ar, -188.73214280430670_pr), "symmetric association with Newton")
   end subroutine test_symmetric_newton

   subroutine test_filtered_newton()
      type(PCSAFTAssociation) :: term
      real(pr), parameter :: amounts(4) = [0._pr, 4._pr, 10._pr, 15._pr]
      real(pr) :: strength(8,8)
      real(pr) :: full(8)
      real(pr) :: filtered(8)
      logical :: converged

      ! Include a donor-only trace species, an acceptor-only species and
      ! inert components. Compare the full solution, including the omitted rows.
      term = mixture([1,0,0,0], [0,2,0,0])
      term%fixed_point_iterations = 0
      call term%association_strength(amounts, 20._pr, 350._pr, strength)
      full = 0.5_pr
      filtered = full
      call term%solve(amounts, 20._pr, 350._pr, full, strength, converged)
      call assert(converged, "full Newton converged")
      call term%solve(amounts, 20._pr, 350._pr, filtered, strength, converged, &
         [term%sites_a, term%sites_b])
      call assert(converged, "filtered Newton converged")
      call assert(maxval(abs(full-filtered)) < 1.e-14_pr, "filtered site fractions")
   end subroutine test_filtered_newton

   subroutine test_asymmetric_association()
      real(pr), parameter :: V = 20._pr ! L
      real(pr), parameter :: T = 350._pr ! K
      type(PCSAFTAssociation) :: term
      real(pr) :: Ar

      term = mixture([2, 0, 0, 0], [0, 1, 0, 0])
      call term%residual_helmholtz(n, V, T, Ar=Ar)
      call assert(close(Ar, -110.62367924343934_pr), "asymmetric association Ar")

      ! Reference derivatives from saft with all 300 hyperdual iterations, so
      ! the small second derivatives also converge before the reference is recorded.
      block
         real(pr) :: ArV
         real(pr) :: ArT
         real(pr) :: ArTV
         real(pr) :: ArV2
         real(pr) :: ArT2
         real(pr) :: Arn(4)
         real(pr) :: ArVn(4)
         real(pr) :: ArTn(4)
         real(pr) :: Arn2(4,4)
         call term%residual_helmholtz(n, V, T, ArV=ArV, ArT=ArT, ArTV=ArTV, ArV2=ArV2, &
            ArT2=ArT2, Arn=Arn, ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)
         call assert(close(ArV, 3.638875969700783e+00_pr), "ArV")
         call assert(close(ArT, 1.216982732805020e+00_pr), "ArT")
         call assert(close(ArTV, -2.034419822731077e-02_pr), "ArTV")
         call assert(close(ArV2, -2.680069163941540e-01_pr), "ArV2")
         call assert(close(ArT2, -1.289678094777175e-02_pr), "ArT2")
         call assert(all(close(Arn, [ &
            -1.558256493780408e+01_pr, -2.540427222457381e+01_pr, &
            -1.215762316757122e-01_pr, -1.770348488895121e-01_pr])), "Arn")
         call assert(all(close(ArVn, [ &
            3.658517761590739e-01_pr, 8.132895278157870e-01_pr, &
            8.724495054644036e-03_pr, 1.269842568520802e-02_pr])), "ArVn")
         call assert(all(close(ArTn, [ &
            1.056023777004172e-01_pr, 2.682509287853194e-01_pr, &
            7.206014613486206e-04_pr, 1.043005272958997e-03_pr])), "ArTn")
         call assert(all(close(Arn2(1,:), [ &
            1.781223825499222e+00_pr, -3.959784699174908e+00_pr, &
            -1.206181278306835e-02_pr, -1.755984840981786e-02_pr])), "Arn2(1,:)")
         call assert(all(close(Arn2(2,:), [ &
            -3.959784699174908e+00_pr, 1.098951959241609e+00_pr, &
            -2.709293095313281e-02_pr, -3.944970585841968e-02_pr])), "Arn2(2,:)")
         call assert(all(close(Arn2(3,:), [ &
            -1.206181278306835e-02_pr, -2.709293095313281e-02_pr, &
            -1.837287954576593e-04_pr, -2.647883606953929e-04_pr])), "Arn2(3,:)")
         call assert(all(close(Arn2(4,:), [ &
            -1.755984840981787e-02_pr, -3.944970585841968e-02_pr, &
            -2.647883606953929e-04_pr, -3.815043076292198e-04_pr])), "Arn2(4,:)")
      end block
   end subroutine test_asymmetric_association

   subroutine test_trace_component_derivatives()
      ! At n(1)=0 the first component still has a chemical potential and a
      ! response to dilution. Check the n(1) column with a forward stencil.
      real(pr), parameter :: V = 20.0_pr
      real(pr), parameter :: T = 350.0_pr
      real(pr), parameter :: dn = 2.e-5_pr ! mol
      real(pr), parameter :: dt = 1.e-3_pr ! K
      type(PCSAFTAssociation) :: term
      real(pr) :: amounts(4)
      real(pr) :: hessian(4,4)
      real(pr) :: gradient(4,0:2)
      real(pr) :: numeric(4)
      real(pr) :: tv
      real(pr) :: av(0:1)
      integer :: i

      term = mixture([2,1,0,0], [1,2,0,0])
      amounts = [0._pr, 4._pr, 10._pr, 15._pr]
      call term%residual_helmholtz(amounts, V, T, Arn2=hessian)
      do i = 0, 2
         amounts(1) = i*dn
         call term%residual_helmholtz(amounts, V, T, Arn=gradient(:,i))
      end do
      numeric = (-3*gradient(:,0) + 4*gradient(:,1) - gradient(:,2))/(2*dn)
      call assert(all(abs(hessian(:,1)-numeric) < 1.e-7_pr), "trace component Hessian column")

      ! Request a mixed derivative alone, without Ar or any first derivative.
      call term%residual_helmholtz(amounts, V, T, ArTV=tv)
      call term%residual_helmholtz(amounts, V, T-dt, ArV=av(0))
      call term%residual_helmholtz(amounts, V, T+dt, ArV=av(1))
      call assert(abs(tv - (av(1)-av(0))/(2*dt)) < 1.e-8_pr, "individual ArTV")
   end subroutine test_trace_component_derivatives

   subroutine test_individual_outputs()
      real(pr), parameter :: V = 20.0_pr
      real(pr), parameter :: T = 350.0_pr
      type(PCSAFTAssociation) :: term
      real(pr) :: Ar, ArV, ArT, ArV2, ArTV, ArT2
      real(pr) :: Arn(4), ArVn(4), ArTn(4), Arn2(4,4)
      real(pr) :: scalar, vector(4), matrix(4,4)

      term = mixture([2,1,0,0], [1,2,0,0])
      call term%residual_helmholtz(n, V, T, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2)

      call term%residual_helmholtz(n, V, T, Ar=scalar)
      call assert(close(scalar,Ar), "individual Ar")

      call term%residual_helmholtz(n, V, T, ArV=scalar)
      call assert(close(scalar,ArV), "individual ArV")

      call term%residual_helmholtz(n, V, T, ArT=scalar)
      call assert(close(scalar,ArT), "individual ArT")

      call term%residual_helmholtz(n, V, T, ArV2=scalar)
      call assert(close(scalar,ArV2), "individual ArV2")

      call term%residual_helmholtz(n, V, T, ArTV=scalar)
      call assert(close(scalar,ArTV), "individual ArTV")

      call term%residual_helmholtz(n, V, T, ArT2=scalar)
      call assert(close(scalar,ArT2), "individual ArT2")

      call term%residual_helmholtz(n, V, T, Arn=vector)
      call assert(all(close(vector,Arn)), "individual Arn")

      call term%residual_helmholtz(n, V, T, ArVn=vector)
      call assert(all(close(vector,ArVn)), "individual ArVn")

      call term%residual_helmholtz(n, V, T, ArTn=vector)
      call assert(all(close(vector,ArTn)), "individual ArTn")

      call term%residual_helmholtz(n, V, T, Arn2=matrix)
      call assert(all(close(matrix,Arn2)), "individual Arn2")

      ! TV uses dX/dV; nn uses dX/dn. Neither requires a separate T solve.
      call term%residual_helmholtz(n, V, T, ArTV=scalar, Arn2=matrix)
      call assert(close(scalar,ArTV) .and. all(close(matrix,Arn2)), "combined ArTV and Arn2")
   end subroutine test_individual_outputs

   elemental logical function close(value, reference)
      real(pr), intent(in) :: value
      real(pr), intent(in) :: reference

      close = abs(value - reference) <= 1.e-10_pr * abs(reference)
   end function close
end program test_pcsaft_association
