program test_flash_single_phase
   !! Two-phase flash at conditions around the phase boundaries.
   !! `flash` must report a split only when both phases are in equilibrium, and
   !! a failure (`kind = "failed"`, `P = -1`, `beta = -1`) when the feed has a
   !! single phase. Every result is compared with a stability analysis.
   !! Also covers feeds with traces of a component, where the search of
   !! K-factors with a valid phase fraction took a time proportional to the
   !! inverse of the mole fraction of the trace, and feeds where a component of
   !! the model is absent (`z = 0`).
   use yaeos, only: &
      pr, ArModel, NRTL, PengRobinson76, PengRobinson78, EquilibriumState, &
      flash, min_tpd
   use yaeos__equilibria_rachford_rice, only: betato01
   use testing_aux, only: assert, test_title
   implicit none
   integer, parameter :: nc = 2

   write(*, *) test_title("Flash of feeds with a single phase")

   call test_reproducer()
   call test_co2_propane_map()
   call test_beta_with_a_pure_phase()
   call test_traces()
   call test_betato01()
   call test_volume_specification()
   call test_absent_component()
   call test_absent_component_ge()

contains

   function co2_propane() result(model)
      class(ArModel), allocatable :: model
      real(pr) :: kij(nc, nc)

      kij = 0
      kij(1, 2) = 0.15_pr
      kij(2, 1) = 0.15_pr
      model = PengRobinson76( &
         [304.14_pr, 369.83_pr], [73.75_pr, 42.48_pr], &
         [0.239_pr, 0.153_pr], kij=kij)
   end function co2_propane

   subroutine test_reproducer()
      !! Liquid at 0.6 bar above its bubble pressure (27.43 bar). The result
      !! was a split with `beta = 0.152`, where the fugacities of both
      !! components differ by a factor of 1.1 between the phases.
      class(ArModel), allocatable :: model
      type(EquilibriumState) :: fr

      model = co2_propane()
      fr = flash( &
         model, [0.16554246_pr, 0.83445754_pr], 311._pr, p_spec=28.039_pr)
      call assert(fr%kind == "failed", "Liquid above its bubble pressure: no split")
      call assert(fr%P == -1, "Liquid above its bubble pressure: P = -1")
      call assert(fr%beta == -1, "Liquid above its bubble pressure: beta = -1")
   end subroutine test_reproducer

   subroutine test_co2_propane_map()
      !! Compositions and pressures that cover both phase boundaries.
      class(ArModel), allocatable :: model
      type(EquilibriumState) :: fr
      real(pr), parameter :: T = 311._pr
      real(pr) :: z(nc)
      real(pr) :: w(nc)
      real(pr) :: P
      real(pr) :: mintpd
      integer :: i
      integer :: j
      integer :: false_splits
      integer :: missed_splits
      integer :: splits

      model = co2_propane()
      splits = 0
      false_splits = 0
      missed_splits = 0

      do i = 1, 37
         z(1) = 0.02_pr*i
         z(2) = 1 - z(1)
         do j = 0, 28
            P = 20 + 0.5_pr*j
            fr = flash(model, z, T, p_spec=P)

            if (fr%kind == "split") then
               splits = splits + 1
               if (.not. in_equilibrium(model, z, fr)) &
                  false_splits = false_splits + 1
            else
               call min_tpd(model, z, P, T, mintpd, w)
               if (mintpd < -1e-6_pr) missed_splits = missed_splits + 1
            end if
         end do
      end do

      call assert(splits > 400, "CO2-propane map: the two-phase region is found")
      call assert(false_splits == 0, "CO2-propane map: no false splits")
      call assert(missed_splits == 0, "CO2-propane map: no missed splits")
   end subroutine test_co2_propane_map

   subroutine test_beta_with_a_pure_phase()
      !! CO2 + n-hexadecane, with a vapor that is almost pure CO2. `beta` was
      !! moved after the last calculation of `x` and `y`, so the result did
      !! not fulfill the material balance.
      class(ArModel), allocatable :: model
      type(EquilibriumState) :: fr
      real(pr) :: kij(nc, nc)
      real(pr) :: z(nc)
      integer :: i
      integer :: j

      kij = 0
      kij(1, 2) = 0.12_pr
      kij(2, 1) = 0.12_pr
      model = PengRobinson78( &
         [304.14_pr, 723._pr], [73.75_pr, 14._pr], &
         [0.225_pr, 0.7174_pr], kij=kij)

      do i = 1, 9
         z = [0.1_pr*i, 1 - 0.1_pr*i]
         do j = 0, 10
            fr = flash(model, z, 285._pr, p_spec=10 + 1._pr*j)
            if (fr%kind == "failed") cycle
            call assert( &
               maxval(abs(fr%beta*fr%y + (1 - fr%beta)*fr%x - z)) < 1e-8_pr, &
               "CO2-hexadecane: material balance")
         end do
      end do
   end subroutine test_beta_with_a_pure_phase

   subroutine test_traces()
      class(ArModel), allocatable :: model
      type(EquilibriumState) :: fr
      real(pr) :: z(nc)
      real(pr) :: trace
      real(pr) :: start
      real(pr) :: finish
      integer :: i

      model = co2_propane()
      do i = 2, 18, 2
         trace = 10._pr**(-i)

         ! Propane, liquid at 20 bar (saturation pressure of 13 bar)
         z = [trace, 1 - trace]
         call cpu_time(start)
         fr = flash(model, z, 311._pr, p_spec=20._pr)
         call cpu_time(finish)
         call assert(fr%kind == "failed", "Traces of CO2: single phase")
         call assert(finish - start < 0.01_pr, "Traces of CO2: time")

         ! CO2, vapor at 20 bar
         z = [1 - trace, trace]
         call cpu_time(start)
         fr = flash(model, z, 311._pr, p_spec=20._pr)
         call cpu_time(finish)
         call assert(fr%kind == "failed", "Traces of propane: single phase")
         call assert(finish - start < 0.01_pr, "Traces of propane: time")
      end do
   end subroutine test_traces

   subroutine test_betato01()
      real(pr) :: z(nc)
      real(pr) :: K(nc)
      real(pr) :: K0(nc)

      ! Steps are enough
      z = [0.3_pr, 0.7_pr]
      K0 = [0.5_pr, 0.01_pr]
      K = K0
      call betato01(z, K)
      call assert(sum(z*K) > 1 .and. sum(z/K) > 1, "betato01: liquid")
      call assert(abs(K(1)/K(2) - K0(1)/K0(2)) < 1e-10_pr, "betato01: same factor")

      K = [200._pr, 3._pr]
      call betato01(z, K)
      call assert(sum(z*K) > 1 .and. sum(z/K) > 1, "betato01: vapor")

      ! The interval is too narrow for the steps
      z = [1e-9_pr, 1 - 1e-9_pr]
      K = [4._pr, 0.7_pr]
      call betato01(z, K)
      call assert(sum(z*K) > 1 .and. sum(z/K) > 1, "betato01: traces")

      ! Components that are absent from the feed do not change the result
      K0 = [1._pr, 1.005_pr]
      K = K0
      call betato01([0._pr, 1._pr], K)
      call assert(all(K == K0), "betato01: absent component, K close to one")
      K0 = [100._pr, 1.005_pr]
      K = K0
      call betato01([0._pr, 1._pr], K)
      call assert(all(K == K0), "betato01: K of the absent component is ignored")

      ! K-factors with a valid phase fraction are not modified
      z = [0.3_pr, 0.7_pr]
      K0 = [4._pr, 0.7_pr]
      K = K0
      call betato01(z, K)
      call assert(all(K == K0), "betato01: valid K-factors are kept")
   end subroutine test_betato01

   subroutine test_volume_specification()
      !! Methane + n-butane at volumes where the K-factors oscillate, and the
      !! iteration did not converge. The result must fulfill the specified
      !! volume, and be the same as the flash at its pressure.
      !!
      !! Changes of the volume of the size of round-off must not change the
      !! result. With full steps the iteration amplifies them, and up to half of
      !! these flashes end in the trivial solution: then the result depends on
      !! the compiler and the processor.
      class(ArModel), allocatable :: model
      type(EquilibriumState) :: tv
      type(EquilibriumState) :: tp
      type(EquilibriumState) :: near
      real(pr), parameter :: z(nc) = [0.1_pr, 0.9_pr]
      real(pr), parameter :: T = 370._pr
      real(pr), parameter :: ROUND_OFF = 1e-14_pr !! Relative change of V
      real(pr) :: V
      integer :: i
      integer :: j

      model = PengRobinson76( &
         [190.564_pr, 425.12_pr], [45.99_pr, 37.96_pr], &
         [0.0115478_pr, 0.200164_pr])

      do i = 5, 7
         V = 0.1_pr*i
         tv = flash(model, z, T, v_spec=V)
         call assert(tv%kind == "split", "Oscillating volume flash: split")
         call assert( &
            abs(tv%beta*tv%Vy + (1 - tv%beta)*tv%Vx - V) < 1e-5_pr*V, &
            "Oscillating volume flash: specified volume")
         tp = flash(model, z, T, p_spec=tv%P)
         call assert( &
            abs(tv%beta - tp%beta) < 1e-4_pr, &
            "Oscillating volume flash: same beta as at its pressure")

         do j = -20, 20
            near = flash(model, z, T, v_spec=V*(1 + j*ROUND_OFF))
            call assert( &
               near%kind == "split", &
               "Oscillating volume flash: split with changes of round-off size")
            call assert( &
               abs(tv%beta - near%beta) < 1e-6_pr, &
               "Oscillating volume flash: same beta with changes of round-off size")
         end do
      end do
   end subroutine test_volume_specification

   subroutine test_absent_component()
      !! CO2 + propane + n-decane, without n-decane in the feed. The result
      !! must be the one of the CO2 + propane model, for any position of the
      !! absent component.
      class(ArModel), allocatable :: binary
      class(ArModel), allocatable :: ternary
      type(EquilibriumState) :: fb
      type(EquilibriumState) :: ft
      real(pr), parameter :: T = 311._pr
      real(pr), parameter :: Tc(nc) = [304.14_pr, 369.83_pr]
      real(pr), parameter :: Pc(nc) = [73.75_pr, 42.48_pr]
      real(pr), parameter :: w(nc) = [0.239_pr, 0.153_pr]
      real(pr) :: kij(nc+1, nc+1)
      real(pr) :: zb(nc)
      real(pr) :: zt(nc+1)
      real(pr) :: P
      integer :: present_ids(nc)
      integer :: absent
      integer :: i
      integer :: j
      integer :: splits
      integer :: failures

      binary = co2_propane()
      splits = 0
      failures = 0

      do absent = 1, nc + 1
         present_ids = pack([1, 2, 3], [1, 2, 3] /= absent)
         kij = 0
         kij(present_ids(1), present_ids(2)) = 0.15_pr
         kij(present_ids(2), present_ids(1)) = 0.15_pr
         ternary = PengRobinson76( &
            with_absent(Tc, 617.7_pr, absent), &
            with_absent(Pc, 21.1_pr, absent), &
            with_absent(w, 0.4923_pr, absent), kij=kij)

         do i = 1, 9
            zb = [0.08_pr*i, 1 - 0.08_pr*i]
            zt = with_absent(zb, 0._pr, absent)
            do j = 0, 14
               P = 20 + 1._pr*j
               fb = flash(binary, zb, T, p_spec=P)
               ft = flash(ternary, zt, T, p_spec=P)
               call assert(ft%kind == fb%kind, "Absent component: same kind")
               call assert( &
                  abs(ft%beta - fb%beta) < 1e-8_pr, &
                  "Absent component: same beta")

               if (fb%kind == "failed") then
                  failures = failures + 1
                  call assert(ft%P == -1, "Absent component: failed, P = -1")
                  cycle
               end if

               splits = splits + 1
               call assert( &
                  ft%x(absent) == 0 .and. ft%y(absent) == 0, &
                  "Absent component: not in the phases")
               call assert( &
                  maxval(abs(ft%x(present_ids) - fb%x)) < 1e-8_pr &
                  .and. maxval(abs(ft%y(present_ids) - fb%y)) < 1e-8_pr, &
                  "Absent component: same phases")
            end do
         end do

         ! Volume specification
         zb = [0.4_pr, 0.6_pr]
         zt = with_absent(zb, 0._pr, absent)
         fb = flash(binary, zb, T, v_spec=0.3_pr)
         ft = flash(ternary, zt, T, v_spec=0.3_pr)
         call assert(fb%kind == "split", "Absent component: volume, split")
         call assert(ft%kind == "split", "Absent component: volume, same kind")
         call assert( &
            abs(ft%beta - fb%beta) < 1e-6_pr &
            .and. abs(ft%P - fb%P) < 1e-5_pr*fb%P, &
            "Absent component: volume, same beta and pressure")
      end do

      call assert(splits > 0, "Absent component: there are splits")
      call assert(failures > 0, "Absent component: there are single phases")
   end subroutine test_absent_component

   subroutine test_absent_component_ge()
      !! NRTL feed with a single liquid phase, with and without an absent
      !! component. The split of the same model is in
      !! `test_flash_second_order`.
      type(NRTL) :: model
      type(EquilibriumState) :: fr
      real(pr) :: a(3, 3), b(3, 3), c(3, 3)

      a = 0
      b = 0
      c = 0
      a(1, 3) = 5
      a(3, 1) = 5
      c(1, 3) = 0.3_pr
      c(3, 1) = 0.3_pr
      model = NRTL(a, b, c)

      fr = flash(model, [0.3_pr, 0._pr, 0.7_pr], 300._pr)
      call assert(fr%kind == "split", "NRTL absent component: split")

      fr = flash(model, [1e-4_pr, 0._pr, 1 - 1e-4_pr], 300._pr)
      call assert(fr%kind == "failed", "NRTL absent component: single phase")
      call assert(fr%beta == -1, "NRTL absent component: beta = -1")

      fr = flash( &
         model, [1e-4_pr, 0._pr, 1 - 1e-4_pr], 300._pr, &
         k0=[50._pr, 0._pr, 0.1_pr])
      call assert( &
         fr%kind == "failed", "NRTL absent component: single phase with k0")
   end subroutine test_absent_component_ge

   pure function with_absent(values, absent_value, position) result(res)
      !! Insert the value of the absent component at the given position.
      real(pr), intent(in) :: values(:)
      real(pr), intent(in) :: absent_value
      integer, intent(in) :: position
      real(pr) :: res(size(values) + 1)

      res = [values(:position-1), absent_value, values(position:)]
   end function with_absent

   logical function in_equilibrium(model, z, fr)
      !! Isofugacity, material balance, and Gibbs energy lower than the feed.
      class(ArModel), intent(in) :: model
      real(pr), intent(in) :: z(:)
      type(EquilibriumState), intent(in) :: fr
      real(pr), dimension(size(z)) :: lnf_x, lnf_y, lnf_z

      call model%lnphi_pt(fr%x, fr%P, fr%T, root_type="stable", lnphi=lnf_x)
      call model%lnphi_pt(fr%y, fr%P, fr%T, root_type="stable", lnphi=lnf_y)
      call model%lnphi_pt(z, fr%P, fr%T, root_type="stable", lnphi=lnf_z)
      lnf_x = lnf_x + log(fr%x)
      lnf_y = lnf_y + log(fr%y)
      lnf_z = lnf_z + log(z)

      in_equilibrium = &
         fr%beta > 0 .and. fr%beta < 1 &
         .and. maxval(abs(fr%beta*fr%y + (1 - fr%beta)*fr%x - z)) < 1e-8_pr &
         .and. maxval(abs(lnf_x - lnf_y)) < 1e-5_pr &
         .and. sum(z*lnf_x) < sum(z*lnf_z) + 1e-8_pr
   end function in_equilibrium
end program test_flash_single_phase
