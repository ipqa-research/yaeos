program test_envelope_px_mp_robust
   !! Robustness of the Px continuation (`px_envelope`) on binary isotherms.
   !!
   !! PR76 CO2 (1) + n-hexadecane (2), bubble lines from pure n-C16 towards
   !! pure CO2, with QMR and temperature-dependent QMR (QMRTD) interaction
   !! parameters. Some of these parameter sets made the continuation jump to
   !! another solution (to the mirrored solution with the phases swapped, or
   !! to a low pressure branch), stop at a false critical point, or end one
   !! step short of the critical point.
   !!
   !! The assertions are physical invariants, not the place where the line
   !! happens to stop:
   !!
   !! - every point satisfies isofugacity and is continuous with the previous
   !!   one (no composition jumps, no pressure collapse),
   !! - lines that reach a critical point end exactly at it (x = y), and it
   !!   agrees with an independent critical point calculation,
   !! - lines without a critical point at that temperature reach the pressure
   !!   limit,
   !! - a trivial first point is reported as not converged.
   use yaeos, only: pr, CubicEoS, PengRobinson76, QMRTD, EquilibriumState, &
      saturation_pressure, critical_point, spec_CP, PXEnvelMP, px_envelope, &
      envelope_critical, envelope_max_pressure, envelope_not_converged, &
      envelope_status_name
   use testing_aux, only: assert, test_title
   implicit none

   real(pr), parameter :: T_313 = 313.2_pr
   real(pr), parameter :: T_353 = 353.2_pr

   write(*, *) test_title("Px continuation: no derailment, exact critical ends")

   ! Lines that end at a critical point (handout cases C8 and C1)
   call check_critical_end(qmr_model(0.03_pr), T_313, "QMR kij 0.03")
   call check_critical_end(qmr_model(0.05_pr), T_313, "QMR kij 0.05")
   call check_critical_end(qmr_model(0.062_pr), T_313, "QMR kij 0.062")
   call check_critical_end(qmr_model(0.0661_pr), T_313, "QMR kij 0.0661")
   call check_critical_end(qmr_model(0.0661_pr), T_313, "QMR kij 0.0661, a0 0.02", a0=0.02_pr)

   ! Lines without a critical point at this temperature (C2, C4, C5, C6)
   call check_open_line(qmrtd_model(-0.23952535724883894_pr, 0.16622479461173212_pr), T_313, "QMRTD C2")
   call check_open_line(qmrtd_model(-0.23350426701874322_pr, 0.1643557474431121_pr), T_313, "QMRTD C4a")
   call check_open_line(qmrtd_model(-0.2490734880062334_pr, 0.16916617806335_pr), T_313, "QMRTD C4b")
   call check_open_line(qmrtd_model(-0.40515_pr, 0.22309_pr), T_313, "QMRTD C5 neck", a0=0.03_pr)
   call check_open_line(qmr_model(0.105_pr), T_353, "QMR kij 0.105, 353.2 K")

   call check_trivial_start()

contains

   type(CubicEoS) function qmr_model(kij) result(model)
      !! PR76 CO2 + n-C16 with a symmetric constant kij.
      real(pr), intent(in) :: kij !! Binary interaction parameter.
      real(pr) :: k(2, 2) !! kij matrix.
      real(pr) :: l(2, 2) !! lij matrix.
      k = reshape([0._pr, kij, kij, 0._pr], [2, 2])
      l = 0
      model = PengRobinson76(&
         [304.21_pr, 723.0_pr], [73.83_pr, 14.0_pr], [0.223621_pr, 0.717404_pr], k, l)
   end function qmr_model

   type(CubicEoS) function qmrtd_model(k0, k_inf) result(model)
      !! PR76 CO2 + n-C16 with kij(T) = k_inf + k0 exp(-T/300 K).
      real(pr), intent(in) :: k0 !! Amplitude of the temperature term.
      real(pr), intent(in) :: k_inf !! High temperature limit.
      real(pr) :: k0_m(2, 2) !! Amplitude matrix.
      real(pr) :: kinf_m(2, 2) !! High temperature limit matrix.
      real(pr) :: tref(2, 2) !! Reference temperatures [K].
      real(pr) :: l(2, 2) !! lij matrix.
      k0_m = reshape([0._pr, k0, k0, 0._pr], [2, 2])
      kinf_m = reshape([0._pr, k_inf, k_inf, 0._pr], [2, 2])
      tref = 300
      l = 0
      model = PengRobinson76(&
         [304.21_pr, 723.0_pr], [73.83_pr, 14.0_pr], [0.223621_pr, 0.717404_pr])
      deallocate(model%mixrule)
      model%mixrule = QMRTD(k=kinf_m, k0=k0_m, Tref=tref, l=l)
   end function qmrtd_model

   type(PXEnvelMP) function trace(model, T, a0) result(env)
      !! Bubble line from n-C16 (alpha = a0) towards CO2.
      type(CubicEoS), intent(in) :: model !! Model.
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(in) :: a0 !! First CO2 fraction.
      type(EquilibriumState) :: sat
      real(pr) :: z(2) !! First feed.
      real(pr) :: x_l0(1, 2) !! First main-phase composition.
      character(len=14) :: kinds_x(1) !! Main-phase root kind.
      character(len=14) :: kind_w !! Incipient-phase root kind.

      z = [a0, 1 - a0]
      sat = saturation_pressure(model, z, T, kind="bubble", P0=0.1_pr)
      call assert(sat%iters < 2000 .and. abs(sat%y(1) - z(1)) > 1e-3_pr, &
         "Px robust: seeding bubble point converged")
      x_l0(1, :) = z
      kinds_x = "liquid"
      kind_w = "vapor"
      env = px_envelope(model, [0._pr, 1._pr], [1._pr, 0._pr], 1, T, x_l0, sat%y, [1._pr], &
         sat%P, a0, 5, 1e-3_pr, 0._pr, points=1000, kinds_x=kinds_x, kind_w=kind_w)
   end function trace

   subroutine check_line(model, T, env, label)
      !! Isofugacity, material balance and continuity at every point.
      type(CubicEoS), intent(in) :: model !! Model.
      real(pr), intent(in) :: T !! Temperature [K].
      type(PXEnvelMP), intent(in) :: env !! Line to check.
      character(len=*), intent(in) :: label !! Case label for messages.
      real(pr) :: lnphi_x(2) !! Main-phase fugacity coefficients.
      real(pr) :: lnphi_w(2) !! Incipient-phase fugacity coefficients.
      real(pr) :: z(2) !! Feed.
      real(pr) :: P_max_so_far !! Highest pressure up to a point [bar].
      integer :: n !! Number of points.
      integer :: i !! Point index.

      n = size(env%points)
      call assert(n > 10, "Px robust: line traced, " // label)
      P_max_so_far = 0
      do i = 1, n
         z = [env%alpha(i), 1 - env%alpha(i)]
         call assert(maxval(abs(env%points(i)%x_l(1, :) - z)) < 1e-10_pr, &
            "Px robust: material balance, " // label)
         call model%lnphi_pt(env%points(i)%x_l(1, :), env%points(i)%P, T, &
            root_type=env%points(i)%kinds_x(1), lnPhi=lnphi_x)
         call model%lnphi_pt(env%points(i)%w, env%points(i)%P, T, &
            root_type=env%points(i)%kind_w, lnPhi=lnphi_w)
         call assert(maxval(abs(log(env%points(i)%x_l(1, :)/env%points(i)%w) + lnphi_x - lnphi_w)) < 1e-7_pr, &
            "Px robust: isofugacity, " // label)
         if (i > 1) then
            call assert(abs(env%points(i)%x_l(1, 1) - env%points(i-1)%x_l(1, 1)) < 0.2_pr &
               .and. abs(env%points(i)%w(1) - env%points(i-1)%w(1)) < 0.2_pr, &
               "Px robust: no composition jump, " // label)
            call assert(env%points(i)%P > 0.5_pr*P_max_so_far, &
               "Px robust: no pressure collapse, " // label)
         end if
         P_max_so_far = max(P_max_so_far, env%points(i)%P)
      end do
   end subroutine check_line

   subroutine check_critical_end(model, T, label, a0)
      !! The line ends exactly at an independently verified critical point.
      type(CubicEoS), intent(in) :: model !! Model.
      real(pr), intent(in) :: T !! Temperature [K].
      character(len=*), intent(in) :: label !! Case label for messages.
      real(pr), optional, intent(in) :: a0 !! First CO2 fraction, defaults to 0.01.
      type(PXEnvelMP) :: env
      type(EquilibriumState) :: cp
      integer :: n !! Number of points.
      integer :: i !! Point index.

      if (present(a0)) then
         env = trace(model, T, a0)
      else
         env = trace(model, T, 0.01_pr)
      end if
      call check_line(model, T, env, label)
      n = size(env%points)

      call assert(env%status == envelope_critical, &
         "Px robust: ends at a critical point, " // label // ": " // envelope_status_name(env%status))
      call assert(size(env%Pc) == 1, "Px robust: one critical point recorded, " // label)
      call assert(maxval(abs(env%points(n)%x_l(1, :) - env%points(n)%w)) < 1e-12_pr, &
         "Px robust: last point is the critical point (x = y), " // label)
      call assert(abs(env%points(n)%P - env%Pc(1)) < 1e-10_pr*env%Pc(1) &
         .and. abs(env%alpha(n) - env%ac(1)) < 1e-12_pr, &
         "Px robust: last point at the recorded critical point, " // label)
      call assert(all(env%points(:n-1)%P < env%Pc(1) + 1e-3_pr), &
         "Px robust: no point above the critical pressure, " // label)
      ! On a binary bubble line the pressure rises up to the critical point;
      ! a corrector that falls near the trivial solution breaks this.
      do i = max(2, n - 10), n
         call assert(env%points(i)%P >= env%points(i-1)%P - 1e-8_pr*env%Pc(1) &
            .and. env%alpha(i) >= env%alpha(i-1), &
            "Px robust: monotonic approach to the critical point, " // label)
      end do

      cp = critical_point(model, [0._pr, 1._pr], [1._pr, 0._pr], spec=spec_CP%T, S=log(T), &
         max_iters=1000, a0=env%alpha(n-1), P0=env%points(n-1)%P, T0=T)
      call assert(abs(cp%T - T) < 1e-6_pr, "Px robust: independent critical point converged, " // label)
      call assert(abs(cp%P - env%Pc(1)) < 1e-4_pr*cp%P .and. abs(cp%x(1) - env%ac(1)) < 1e-4_pr, &
         "Px robust: critical point matches an independent calculation, " // label)
   end subroutine check_critical_end

   subroutine check_open_line(model, T, label, a0)
      !! No critical point at this temperature: the line reaches the
      !! pressure limit without jumps.
      type(CubicEoS), intent(in) :: model !! Model.
      real(pr), intent(in) :: T !! Temperature [K].
      character(len=*), intent(in) :: label !! Case label for messages.
      real(pr), optional, intent(in) :: a0 !! First CO2 fraction, defaults to 0.01.
      type(PXEnvelMP) :: env

      if (present(a0)) then
         env = trace(model, T, a0)
      else
         env = trace(model, T, 0.01_pr)
      end if
      call check_line(model, T, env, label)
      call assert(env%status == envelope_max_pressure, &
         "Px robust: reaches the pressure limit, " // label // ": " // envelope_status_name(env%status))
      call assert(size(env%Pc) == 0, "Px robust: no critical point, " // label)
      call assert(maxval(env%points%P) > 4000._pr, "Px robust: line traced to high pressure, " // label)
   end subroutine check_open_line

   subroutine check_trivial_start()
      !! Without a two-phase region (1000 K) a first point with equal phases
      !! cannot be corrected, not even from Wilson equilibrium ratios: the
      !! line is empty and reported as not converged.
      type(CubicEoS) :: model
      type(PXEnvelMP) :: env
      real(pr) :: z(2) !! Feed.
      real(pr) :: x_l0(1, 2) !! First main-phase composition.

      model = qmr_model(0.05_pr)
      z = [0.01_pr, 0.99_pr]
      x_l0(1, :) = z
      env = px_envelope(model, [0._pr, 1._pr], [1._pr, 0._pr], 1, 1000._pr, x_l0, z, [1._pr], &
         10._pr, 0.01_pr, 5, 1e-3_pr, 0._pr, kinds_x=["liquid        "], kind_w="vapor         ")
      call assert(env%status == envelope_not_converged, "Px robust: trivial first point is not converged")
      call assert(size(env%points) == 0, "Px robust: trivial first point gives an empty line")
   end subroutine check_trivial_start
end program test_envelope_px_mp_robust
