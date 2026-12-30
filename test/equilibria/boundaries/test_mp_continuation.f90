program test_mp_continuation
   !! Shared multiphase continuation: residual kernel and PT line.
   !!
   !! - `mp_residual_core`: the analytic derivatives with respect to
   !!   \(\ln K\), \(\beta\), \(\ln P\), \(\ln T\) and \(\alpha\) agree with
   !!   central differences, for two main phases and a feed that depends on
   !!   \(\alpha\).
   !! - A five-component PT dew line crosses its critical point with the
   !!   \(\ln K_i - \ln K_j\) specification (`ns < 0` points around it),
   !!   records the critical point of an independent calculation, swaps the
   !!   phase kinds, has no jumps, and reports why it ended.
   !! - A PT line seeded with a near-trivial point (equal phases) restarts
   !!   from Wilson equilibrium ratios and finds the dew point.
   use yaeos, only: pr, CubicEoS, PengRobinson76, EquilibriumState, &
      saturation_temperature, critical_point, spec_CP, &
      PTEnvelMP, pt_envelope, envelope_min_temperature, envelope_status_name
   use yaeos__equilibria_boundaries_mp_continuation, only: mp_residual_core
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: nc = 3 !! Components of the derivative check.
   integer, parameter :: np = 2 !! Main phases of the derivative check.
   integer, parameter :: nr = nc*np + np + 1 !! Residuals of the derivative check.
   type(CubicEoS) :: model3 !! Ternary model of the derivative check.
   real(pr) :: z0(nc) !! First feed.
   real(pr) :: zi(nc) !! Second feed.
   real(pr) :: lnK(np, nc) !! Evaluation point: lnK.
   real(pr) :: betas(np) !! Evaluation point: phase fractions.
   character(len=14) :: kinds_x(np) !! Root kinds of the main phases.
   character(len=14) :: kind_w !! Root kind of the reference phase.

   write(*, *) test_title("Shared multiphase continuation")

   call test_residual_derivatives()
   call test_pt_line()
   call test_trivial_seed()

contains

   subroutine test_residual_derivatives()
      real(pr) :: F(nr)
      real(pr) :: Fp(nr)
      real(pr) :: Fm(nr)
      real(pr) :: dKb(nr, nc*np + np)
      real(pr) :: dlnP(nr)
      real(pr) :: dlnT(nr)
      real(pr) :: dalpha(nr)
      real(pr) :: tmp_Kb(nr, nc*np + np)
      real(pr) :: tmp_P(nr)
      real(pr) :: tmp_T(nr)
      real(pr) :: tmp_a(nr)
      real(pr) :: num(nr)
      real(pr) :: P
      real(pr) :: T
      real(pr) :: alpha
      real(pr) :: h
      integer :: k

      model3 = PengRobinson76( &
         [190.564_pr, 369.83_pr, 507.6_pr], [45.99_pr, 42.48_pr, 30.25_pr], &
         [0.0115478_pr, 0.1523_pr, 0.3013_pr])
      z0 = [0.1_pr, 0.4_pr, 0.5_pr]
      zi = [0.8_pr, 0.15_pr, 0.05_pr]
      lnK(1, :) = [0.8_pr, -0.2_pr, -1.1_pr]
      lnK(2, :) = [0.3_pr, 0.1_pr, -0.4_pr]
      betas = [0.6_pr, 0.3_pr]
      P = 30
      T = 320
      alpha = 0.4_pr
      kinds_x = ["vapor         ", "liquid        "]
      kind_w = "liquid"
      h = 1e-6_pr

      call core(lnK, betas, P, T, alpha, F, dKb, dlnP, dlnT, dalpha)

      ! lnK and beta columns
      do k = 1, nc*np + np
         if (k <= nc*np) then
            call core(shift_K(k, h), betas, P, T, alpha, Fp, tmp_Kb, tmp_P, tmp_T, tmp_a)
            call core(shift_K(k, -h), betas, P, T, alpha, Fm, tmp_Kb, tmp_P, tmp_T, tmp_a)
         else
            call core(lnK, shift_b(k - nc*np, h), P, T, alpha, Fp, tmp_Kb, tmp_P, tmp_T, tmp_a)
            call core(lnK, shift_b(k - nc*np, -h), P, T, alpha, Fm, tmp_Kb, tmp_P, tmp_T, tmp_a)
         end if
         num = (Fp - Fm)/(2*h)
         call assert(maxval(abs(num - dKb(:, k))) < 1e-5_pr*max(1._pr, maxval(abs(num))), &
            "mp_residual_core: lnK/beta derivatives match central differences")
      end do

      call core(lnK, betas, P*exp(h), T, alpha, Fp, tmp_Kb, tmp_P, tmp_T, tmp_a)
      call core(lnK, betas, P*exp(-h), T, alpha, Fm, tmp_Kb, tmp_P, tmp_T, tmp_a)
      num = (Fp - Fm)/(2*h)
      call assert(maxval(abs(num - dlnP)) < 1e-5_pr*max(1._pr, maxval(abs(num))), &
         "mp_residual_core: lnP derivatives match central differences")

      call core(lnK, betas, P, T*exp(h), alpha, Fp, tmp_Kb, tmp_P, tmp_T, tmp_a)
      call core(lnK, betas, P, T*exp(-h), alpha, Fm, tmp_Kb, tmp_P, tmp_T, tmp_a)
      num = (Fp - Fm)/(2*h)
      call assert(maxval(abs(num - dlnT)) < 1e-5_pr*max(1._pr, maxval(abs(num))), &
         "mp_residual_core: lnT derivatives match central differences")

      call core(lnK, betas, P, T, alpha + h, Fp, tmp_Kb, tmp_P, tmp_T, tmp_a)
      call core(lnK, betas, P, T, alpha - h, Fm, tmp_Kb, tmp_P, tmp_T, tmp_a)
      num = (Fp - Fm)/(2*h)
      call assert(maxval(abs(num - dalpha)) < 1e-5_pr*max(1._pr, maxval(abs(num))), &
         "mp_residual_core: alpha derivatives match central differences")

   end subroutine test_residual_derivatives

   subroutine test_pt_line()
      integer, parameter :: nc = 5
      type(CubicEoS) :: model
      type(EquilibriumState) :: sat
      type(EquilibriumState) :: cp
      type(PTEnvelMP) :: env
      real(pr) :: z(nc)
      real(pr) :: x_l0(1, nc)
      integer :: n
      integer :: i
      integer :: i_cross

      model = PengRobinson76(&
         [190.6_pr, 305.3_pr, 369.8_pr, 425.1_pr, 540.2_pr], &
         [46.0_pr, 48.7_pr, 42.5_pr, 38.0_pr, 27.4_pr], &
         [0.011_pr, 0.099_pr, 0.152_pr, 0.2_pr, 0.35_pr])
      z = [0.7_pr, 0.1_pr, 0.08_pr, 0.07_pr, 0.05_pr]

      sat = saturation_temperature(model, z, P=1._pr, kind="dew", T0=300._pr)
      x_l0(1, :) = z
      env = pt_envelope(&
         model, z, 1, ["vapor         "], "liquid        ", x_l0, sat%x, [1._pr], &
         sat%P, sat%T, nc + 2, 0.01_pr, 0._pr)
      n = size(env%points)

      call assert(n > 50, "PT line: traced")
      call assert(env%status == envelope_min_temperature, &
         "PT line: ends at low temperature, " // envelope_status_name(env%status))
      call assert(size(env%Tc) == 1, "PT line: one critical point")

      cp = critical_point(model, z, z, spec=spec_CP%a, S=0.5_pr, max_iters=1000)
      call assert(abs(cp%T - env%Tc(1)) < 1e-4_pr*cp%T .and. abs(cp%P - env%Pc(1)) < 1e-4_pr*cp%P, &
         "PT line: critical point matches an independent calculation")

      call assert(count(env%points%ns < 0) > 5, "PT line: lnK_i - lnK_j specified near the critical point")

      i_cross = 0
      do i = 2, n
         call assert(abs(log(env%points(i)%P/env%points(i-1)%P)) < 0.25_pr &
            .and. abs(log(env%points(i)%T/env%points(i-1)%T)) < 0.25_pr, "PT line: no jumps")
         if (env%points(i)%kinds_x(1) /= env%points(i-1)%kinds_x(1)) i_cross = i
      end do
      call assert(i_cross > 0, "PT line: phase kinds swapped at the critical point")
      call assert(env%points(i_cross - 1)%T > env%Tc(1) .and. env%points(i_cross)%T < env%Tc(1), &
         "PT line: kinds swapped where the line crosses the critical temperature")
   end subroutine test_pt_line
   subroutine test_trivial_seed()
      !! Ethane + n-decane, 10 % ethane, dew line from 231.2 K. The seed
      !! (from a saturation calculation that fell on the trivial solution)
      !! has x close to z; the real dew pressure at that temperature is
      !! below 1e-3 bar.
      type(CubicEoS) :: model
      type(PTEnvelMP) :: env
      real(pr) :: z(2)
      real(pr) :: x_l0(1, 2)
      real(pr) :: lnphi_x(2)
      real(pr) :: lnphi_w(2)

      model = PengRobinson76([305.32_pr, 540.2_pr], [48.72_pr, 27.4_pr], [0.099493_pr, 0.349469_pr])
      z = [0.1_pr, 0.9_pr]
      x_l0(1, :) = z
      env = pt_envelope(&
         model, z, 1, ["vapor         "], "liquid        ", x_l0, [0.09967102_pr, 0.90016225_pr], [1._pr], &
         5._pr, 231.21086_pr, 5, 0.001_pr, 0._pr)
      call assert(size(env%points) > 10, "Trivial seed: PT line traced after the Wilson restart")
      call assert(abs(env%points(1)%T - 231.21086_pr) < 1e-6_pr .and. env%points(1)%P < 1e-3_pr, &
         "Trivial seed: first point is the dew point at the seed temperature")
      call assert(maxval(abs(env%points(1)%x_l(1, :) - env%points(1)%w)) > 0.05_pr, &
         "Trivial seed: first point is not trivial")
      call model%lnphi_pt(env%points(1)%x_l(1, :), env%points(1)%P, env%points(1)%T, root_type="vapor", lnPhi=lnphi_x)
      call model%lnphi_pt(env%points(1)%w, env%points(1)%P, env%points(1)%T, root_type="liquid", lnPhi=lnphi_w)
      call assert(maxval(abs(log(env%points(1)%x_l(1, :)/env%points(1)%w) + lnphi_x - lnphi_w)) < 1e-7_pr, &
         "Trivial seed: isofugacity at the first point")
      call assert(size(env%Tc) == 1, "Trivial seed: the line reaches the critical point")
   end subroutine test_trivial_seed

   subroutine core(lnKc, bc, Pc, Tc, ac, Fc, dKbc, dPc, dTc, dac)
      real(pr), intent(in) :: lnKc(np, nc)
      real(pr), intent(in) :: bc(np)
      real(pr), intent(in) :: Pc
      real(pr), intent(in) :: Tc
      real(pr), intent(in) :: ac
      real(pr), intent(out) :: Fc(nr)
      real(pr), intent(out) :: dKbc(nr, nc*np + np)
      real(pr), intent(out) :: dPc(nr)
      real(pr), intent(out) :: dTc(nr)
      real(pr), intent(out) :: dac(nr)
      real(pr) :: Vl(np)
      real(pr) :: Vw
      call mp_residual_core(&
         model3, ac*zi + (1 - ac)*z0, zi - z0, np, Pc, Tc, 0.1_pr, kinds_x, kind_w, &
         lnKc, bc, Fc, dKbc, dPc, dTc, dac, Vl, Vw)
   end subroutine core

   function shift_K(kk, d) result(lnKs)
      integer, intent(in) :: kk
      real(pr), intent(in) :: d
      real(pr) :: lnKs(np, nc)
      lnKs = lnK
      lnKs((kk - 1)/nc + 1, mod(kk - 1, nc) + 1) = lnKs((kk - 1)/nc + 1, mod(kk - 1, nc) + 1) + d
   end function shift_K

   function shift_b(kk, d) result(bs)
      integer, intent(in) :: kk
      real(pr), intent(in) :: d
      real(pr) :: bs(np)
      bs = betas
      bs(kk) = bs(kk) + d
   end function shift_b

end program test_mp_continuation
