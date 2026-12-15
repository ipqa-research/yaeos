program test_envelope_pt_mp_oil_b71
   !! PT lines of the 16-component oil B71 (71 % CO2).
   !!
   !! **Liquid-liquid line started at high pressure.** Near the spinodal a small-amplitude state (\(|\ln K| \sim 10^{-4}\)) has
   !! residuals of the order of \(|\ln K|^3\), below the Newton tolerance,
   !! although it is not a solution. Such states were accepted as converged
   !! points: the line followed the spinodal and every sign change of the
   !! tiny \(\ln K\) was recorded as a (false) critical point. The mixture
   !! has two critical points; every recorded critical point must be one of
   !! them, verified with an independent `critical_point` calculation.
   !!
   !! **Maximum pressure.** The line keeps the first point above the maximum
   !! pressure (callers detect lines that go to high pressure by it).
   !!
   !! **Root switch.** A three-phase line from the self-intersection of the
   !! dew line, with `"stable"` root kinds, meets at ~257.75 K, ~16.9 bar
   !! the point where the stable root of a phase switches: the residuals
   !! are discontinuous there. The line ends there with
   !! `envelope_discontinuity`. It used to jump to 252.0 K at the same
   !! pressure and continue, but those points lie on another three-phase
   !! line (the one born where the four-phase line from the B3 x DSP
   !! crossing ends, E1 in the multiphase paper).
   use yaeos
   use yaeos__extra_fluids, only: FixtureFluid, oil_b71
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: nc = 16
   type(FixtureFluid) :: fluid
   real(pr) :: z(nc)

   write(*, *) test_title("PT lines of oil B71")

   fluid = oil_b71()
   z = fluid%z0/sum(fluid%z0)

   call test_pure_trial_seed()
   call test_stability_seed()
   call test_point_above_max_pressure()
   call test_root_switch()

contains

   subroutine test_point_above_max_pressure()
      !! The dew line from 0.05 bar ends with its first point above 2000 bar.
      type(PTEnvelMP) :: env
      type(EquilibriumState) :: sat
      real(pr) :: x_l0(1, nc)
      real(pr) :: betas0(1)
      character(len=14) :: kinds_x(1)
      character(len=14) :: kind_w

      sat = saturation_temperature(fluid%ar_model, z, P=0.05_pr, kind="dew", t0=300._pr)
      x_l0(1, :) = z
      betas0 = 1
      kinds_x = "vapor         "
      kind_w = "liquid        "
      env = pt_envelope(fluid%ar_model, z, 1, kinds_x, kind_w, x_l0, sat%x, betas0, sat%P, sat%T, &
         ns0=nc + 3, ds0=1e-1_pr, beta_w=0._pr, max_pressure=2000._pr)

      call assert(env%status == envelope_max_pressure, "max pressure: status")
      call assert(env%points(size(env%points))%P > 2000, "max pressure: last point above it")
      call assert(env%points(size(env%points) - 1)%P <= 2000, "max pressure: only one point above it")
   end subroutine test_point_above_max_pressure

   subroutine test_root_switch()
      !! Three-phase line from the self-intersection of the dew line
      !! (~305.46 K, ~330.9 bar), specifying the fraction of the new phase.
      type(PTEnvelMP) :: env
      real(pr) :: x_l0(2, nc)
      real(pr) :: w0(nc)
      real(pr) :: betas0(2)
      character(len=14) :: kinds_x(2)
      character(len=14) :: kind_w
      integer :: n

      x_l0(1, :) = z
      x_l0(2, :) = [0.82234518117489641_pr, 0.0014000684252460482_pr, 0.048584114688344761_pr, &
         0.010543697233889667_pr, 0.0075677525323298847_pr, 0.00087166977253295475_pr, &
         0.0080391616345280113_pr, 0.003718292619299346_pr, 0.0050556093726806068_pr, &
         0.0075487889581527193_pr, 0.03626793986898643_pr, 0.025876168647939828_pr, &
         0.014174588794201602_pr, 0.0063446256341181282_pr, 0.0015775459659519929_pr, &
         8.4794689712895373e-05_pr]
      w0 = [0.66796337592432387_pr, 0.0014371040059735613_pr, 0.046181218136803939_pr, &
         0.011772523105802369_pr, 0.0085803968718968469_pr, 0.0010456851484365321_pr, &
         0.0094518457213791027_pr, 0.0045391385322735107_pr, 0.0061462710137440216_pr, &
         0.0094046199343390466_pr, 0.053315224453967795_pr, 0.048891457932452136_pr, &
         0.040930477408034717_pr, 0.036028249920740579_pr, 0.029446691463651562_pr, &
         0.024865720426180533_pr]
      betas0 = [1._pr, 0._pr]
      kinds_x = "stable        "
      kind_w = "stable        "

      env = pt_envelope(fluid%ar_model, z, 2, kinds_x, kind_w, x_l0, w0, betas0, &
         330.92079540898544_pr, 305.4588885509159_pr, &
         ns0=2*nc + 2, ds0=1e-5_pr, beta_w=0._pr, points=1000, max_pressure=2010._pr)
      n = size(env%points)

      call assert(n > 30, "root switch: the line is traced")
      call assert(env%status == envelope_discontinuity, &
         "root switch: the line ends at the discontinuity")
      call assert(envelope_status_name(env%status) == "discontinuity", &
         "root switch: status name")
      call assert(abs(env%points(n)%T - 257.75_pr) < 0.1_pr &
         .and. abs(env%points(n)%P - 16.93_pr) < 0.1_pr, &
         "root switch: at ~257.75 K, ~16.93 bar")
      call assert(minval(env%points%T) > 257._pr, &
         "root switch: no jump past the switch")
   end subroutine test_root_switch

   subroutine test_pure_trial_seed()
      !! A nearly pure CO2 trial phase at 2000 bar used to converge to a
      !! near-trivial state on the spinodal and report six critical points.
      type(PTEnvelMP) :: env
      real(pr) :: w0(nc)

      w0 = 1e-5_pr
      w0(1) = 1 - 15e-5_pr
      env = ll_line(2000._pr, 250._pr, w0)

      call assert(size(env%Pc) <= 2, "pure seed: at most the two critical points of the mixture")
      call assert_critical_points(env, "pure seed")
      call assert_no_trivial_points(env, "pure seed")
   end subroutine test_pure_trial_seed

   subroutine test_stability_seed()
      !! Seeded with the minimum of the tangent plane distance the line goes
      !! down to the critical point at ~297.5 K and continues around the
      !! envelope through the second critical point at ~604.3 K.
      type(PTEnvelMP) :: env
      real(pr) :: mintpd
      real(pr) :: w0(nc)

      call min_tpd(fluid%ar_model, z, 1000._pr, 300._pr, mintpd, w0)
      call assert(mintpd < 0, "stability seed: the feed is unstable at 1000 bar and 300 K")

      env = ll_line(1000._pr, 300._pr, w0)

      call assert(size(env%points) > 100, "stability seed: the line is traced")
      call assert(size(env%Pc) == 2, "stability seed: two critical points")
      call assert(any(abs(env%Tc - 297.5_pr) < 1) .and. any(abs(env%Tc - 604.3_pr) < 1), &
         "stability seed: critical temperatures")
      call assert_critical_points(env, "stability seed")
      call assert_no_trivial_points(env, "stability seed")
   end subroutine test_stability_seed

   type(PTEnvelMP) function ll_line(p0, t0, w0) result(env)
      !! Liquid-liquid line at constant composition, specifying \(\ln P\)
      !! downwards, as `ArModel.phase_envelope_pt(kind="liquid-liquid")` does.
      real(pr), intent(in) :: p0 !! Initial pressure [bar].
      real(pr), intent(in) :: t0 !! Initial temperature [K].
      real(pr), intent(in) :: w0(nc) !! Initial incipient phase composition.
      real(pr) :: x_l0(1, nc)
      real(pr) :: betas0(1)
      character(len=14) :: kinds_x(1)
      character(len=14) :: kind_w

      x_l0(1, :) = z
      betas0 = 1
      kinds_x = "liquid        "
      kind_w = "liquid        "
      env = pt_envelope(fluid%ar_model, z, 1, kinds_x, kind_w, x_l0, w0, betas0, p0, t0, &
         ns0=nc + 2, ds0=-0.001_pr, beta_w=0._pr, points=1000, max_pressure=2500._pr)
   end function ll_line

   subroutine assert_critical_points(env, label)
      !! Every recorded critical point matches an independent calculation.
      type(PTEnvelMP), intent(in) :: env
      character(len=*), intent(in) :: label
      type(EquilibriumState) :: cp
      integer :: i

      do i = 1, size(env%Pc)
         cp = critical_point(fluid%ar_model, z, z, spec=spec_CP%a, S=0.5_pr, max_iters=200, &
            T0=env%Tc(i), P0=env%Pc(i))
         call assert(cp%iters < 200, label // ": critical point refinement converges")
         call assert(abs(cp%T - env%Tc(i)) < 1e-4_pr*cp%T .and. abs(cp%P - env%Pc(i)) < 1e-4_pr*cp%P, &
            label // ": recorded critical point is a critical point of the mixture")
      end do
   end subroutine assert_critical_points

   subroutine assert_no_trivial_points(env, label)
      !! No saved point is a near-trivial (spinodal) state, and every point
      !! satisfies isofugacity.
      type(PTEnvelMP), intent(in) :: env
      character(len=*), intent(in) :: label
      real(pr) :: lnphi_x(nc)
      real(pr) :: lnphi_w(nc)
      real(pr) :: lnK(nc)
      integer :: i

      do i = 1, size(env%points)
         associate(pt => env%points(i))
            lnK = log(pt%x_l(1, :)/pt%w)
            call assert(maxval(abs(lnK)) > 1e-3_pr, label // ": no near-trivial points")
            call fluid%ar_model%lnphi_pt(pt%x_l(1, :), pt%P, pt%T, root_type=pt%kinds_x(1), lnPhi=lnphi_x)
            call fluid%ar_model%lnphi_pt(pt%w, pt%P, pt%T, root_type=pt%kind_w, lnPhi=lnphi_w)
            call assert(maxval(abs(lnK + lnphi_x - lnphi_w)) < 1e-6_pr, label // ": isofugacity")
         end associate
      end do
   end subroutine assert_no_trivial_points
end program test_envelope_pt_mp_oil_b71
