program test_phase_diagram_oil_b71
   !! Full PT phase diagram of the oil B71 with 71 % CO2: two-, three- and
   !! four-phase boundaries.
   !!
   !! The lines are computed as in the multiphase isopleth workflow used for
   !! this fluid (bubble, dew and liquid-liquid lines; the double saturation
   !! point (DSP) where the dew line crosses itself; the isolated three-phase
   !! bubble line \(B_3\); the DSPs between \(B_3\) and a three-phase line,
   !! and the lines that start where a four-phase line ends on another DSP),
   !! with the same initial guesses and specifications.
   !!
   !! Every point of every line must satisfy isofugacity and the material
   !! balance. The topology is checked against values computed independently
   !! (critical points with `critical_point`) or that define the diagram
   !! (DSP locations, lines that go to high or to low pressure). The lines
   !! cross critical points, discontinuities of the `"stable"` root and
   !! near-critical regions of three-phase lines.
   use yaeos
   use yaeos__extra_fluids, only: FixtureFluid, oil_b71
   use yaeos__math, only: intersect_one_line, intersects, Point
   use yaeos__equilibria_boundaries_mp_continuation, only: MPPoint
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: nc = 16
   real(pr), parameter :: pmax = 2000 !! Highest pressure of the diagram [bar].

   type(FixtureFluid) :: fluid
   real(pr) :: z(nc)
   real(pr) :: w_co2(nc) !! Nearly pure CO2 trial phase.
   real(pr) :: w_heavy(nc) !! Nearly pure heaviest fraction trial phase.

   type(PTEnvelMP) :: bub !! Bubble line.
   type(PTEnvelMP) :: dew !! Dew line.
   type(PTEnvelMP) :: ll !! Liquid-liquid line.
   type(PTEnvelMP) :: dsp_hp !! Three-phase line from the dew self-crossing to high pressure.
   type(PTEnvelMP) :: dsp_lp !! Three-phase line from the dew self-crossing to low pressure.
   type(PTEnvelMP) :: b3 !! Three-phase bubble line.
   type(PTEnvelMP) :: b4(2, 2) !! Four-phase lines from the DSPs of `b3` and `dsp_lp`.
   type(PTEnvelMP) :: end_lines(3) !! Lines from the end of a four-phase line on a DSP.

   type(Point), allocatable :: crossings(:)
   real(pr), allocatable :: ts(:)
   real(pr), allocatable :: ps(:)
   integer :: i

   write(*, *) test_title("Full phase diagram of oil B71 (2, 3 and 4 phases)")

   fluid = oil_b71()
   z = fluid%z0/sum(fluid%z0)
   w_co2 = 1e-5_pr
   w_co2(1) = 0.999_pr
   w_co2 = w_co2/sum(w_co2)
   w_heavy = 1e-5_pr
   w_heavy(nc) = 0.999_pr
   w_heavy = w_heavy/sum(w_heavy)

   ! ===========================================================================
   ! Two-phase lines
   ! ---------------------------------------------------------------------------
   bubble: block
      type(EquilibriumState) :: sat
      sat = saturation_pressure(fluid%ar_model, z, 200._pr, kind="bubble", p0=20._pr)
      bub = two_phase(sat%x, sat%y, sat%P, sat%T, "liquid", "vapor", nc + 3, 0.01_pr, 2500._pr)
   end block bubble
   call check_line(bub, "B")
   call assert(size(bub%points) > 10 .and. maxval(bub%points%T) > 305, "B: traced up to ~306 K")

   dew_line: block
      type(EquilibriumState) :: sat
      sat = saturation_temperature(fluid%ar_model, z, 0.05_pr, kind="dew", t0=300._pr)
      dew = two_phase(sat%y, sat%x, sat%P, sat%T, "vapor", "liquid", nc + 3, 0.001_pr, pmax)
   end block dew_line
   call check_line(dew, "D")
   call assert(dew%status == envelope_max_pressure .and. dew%points(size(dew%points))%P > pmax, &
      "D: goes to high pressure (last point above the limit)")
   call check_critical_points(dew, [604.263_pr, 297.543_pr], [205.861_pr, 239.638_pr], "D")

   ll = two_phase(z, w_heavy, pmax, maxval(dew%points%T) + 100, "liquid", "liquid", nc + 2, -0.001_pr, 2500._pr)
   call check_line(ll, "L")
   call check_critical_points(ll, [297.543_pr, 604.263_pr], [239.638_pr, 205.861_pr], "L")
   call assert(minval(ll%points%P) < 0.01_pr, "L: goes to low pressure")

   ! ===========================================================================
   ! Three-phase lines from the self-crossing of the dew line
   ! ---------------------------------------------------------------------------
   crossings = intersect_one_line(dew%points%T, dew%points%P)
   call assert(size(crossings) == 1, "D: one self-crossing")
   call assert(abs(crossings(1)%x - 305.44_pr) < 0.5_pr .and. abs(crossings(1)%y - 330.7_pr) < 3, &
      "D: self-crossing at ~305.4 K, ~331 bar")

   self_crossing: block
      ! Same points as `find_self_intersections` with zero-based indexing,
      ! and "stable" root kinds for all phases.
      integer :: k1
      integer :: k2
      k1 = crossings(1)%i + 1
      k2 = crossings(1)%j + 1
      dsp_hp = from_dsp(dew%points(k1), dew%points(k2), crossings(1)%y, crossings(1)%x, 1e-5_pr, pmax + 10, &
         stable=.true.)
      dsp_lp = from_dsp(dew%points(k2), dew%points(k1), crossings(1)%y, crossings(1)%x, 1e-5_pr, pmax + 10, &
         stable=.true.)
   end block self_crossing
   call check_line(dsp_hp, "DSP(D,D) 1")
   call check_line(dsp_lp, "DSP(D,D) 2")
   call assert(dsp_hp%points(size(dsp_hp%points))%P >= pmax, "DSP(D,D) 1: goes to high pressure (LL equilibrium)")
   call assert(dsp_lp%status == envelope_discontinuity &
      .and. abs(dsp_lp%points(size(dsp_lp%points))%P - 16.93_pr) < 0.1_pr, &
      "DSP(D,D) 2: ends at the stable-root switch at ~16.9 bar")

   ! ===========================================================================
   ! Isolated three-phase bubble line, from a flash at the first bubble point
   ! ---------------------------------------------------------------------------
   three_phase_bubble: block
      type(EquilibriumState) :: fr(2)
      type(EquilibriumState) :: best
      real(pr) :: tms(2)
      real(pr) :: k0(nc)
      real(pr) :: x_l0(2, nc)
      character(len=14) :: kinds_x(2)
      character(len=14) :: kind_w
      integer :: g
      associate(p0 => bub%points(1)%P, t0 => bub%points(1)%T)
         do g = 1, 2
            k0 = 0.1_pr
            if (g == 1) k0(1) = 1000
            if (g == 2) k0(nc) = 1000
            fr(g) = flash(fluid%ar_model, z, t0, p_spec=p0, k0=k0)
            tms(g) = tm(fluid%ar_model, z, fr(g)%y, p0, t0)
         end do
         call assert(minval(tms) < 0, "B3: the bubble point is unstable to a third phase")
         best = fr(minloc(tms, dim=1))
         x_l0(1, :) = best%x
         x_l0(2, :) = best%y
         kinds_x = "liquid        "
         kind_w = "vapor         "
         b3 = pt_envelope(fluid%ar_model, z, 2, kinds_x, kind_w, x_l0, bub%points(1)%w, &
            [1 - best%beta, best%beta], p0, t0, ns0=2*nc + 4, ds0=1e-4_pr, beta_w=0._pr, &
            points=1000, max_pressure=pmax + 10)
      end associate
   end block three_phase_bubble
   call check_line(b3, "B3")
   ! A critical point between two phases of a three-phase line: not a
   ! critical point of the feed.
   call check_critical_points(b3, [309.918_pr], [89.132_pr], "B3", verify=.false.)
   call assert(minval(b3%points%T) < 201, "B3: goes down to ~200 K")

   ! ===========================================================================
   ! Four-phase lines from the crossings of B3 and the low-pressure DSP line.
   ! Only the crossing at ~259.4 K is a DSP (main phases agree within ~1e-6);
   ! at ~258.7 K they differ by ~0.06 in mole fraction (Python
   ! `phase_envelope_pt_from_dsp` skips it). Lines are started from both to
   ! exercise the driver.
   ! ---------------------------------------------------------------------------
   call line_crossings(b3, dsp_lp, ts, ps)
   call assert(size(ts) == 2, "DSP(B3, DSP 2): two crossings")
   call assert(any(abs(ts - 259.41_pr) < 0.3_pr .and. abs(ps - 31.66_pr) < 0.3_pr) &
      .and. any(abs(ts - 258.67_pr) < 0.3_pr .and. abs(ps - 25.13_pr) < 0.3_pr), &
      "DSP(B3, DSP 2): crossings at ~259.4 K / 31.7 bar and ~258.7 K / 25.1 bar")
   do i = 1, size(ts)
      b4(i, 1) = from_dsp(nearest(b3, ts(i), ps(i)), nearest(dsp_lp, ts(i), ps(i)), ps(i), ts(i), 1e-3_pr, 2500._pr)
      b4(i, 2) = from_dsp(nearest(dsp_lp, ts(i), ps(i)), nearest(b3, ts(i), ps(i)), ps(i), ts(i), 1e-3_pr, 2500._pr)
   end do
   ! Order the DSPs by temperature: the first one is at ~259.4 K.
   if (ts(1) < ts(2)) b4 = b4([2, 1], :)
   call check_line(b4(1, 1), "B4 1,1")
   call check_line(b4(1, 2), "B4 1,2")
   call check_line(b4(2, 1), "B4 2,1")
   call assert(minval(b4(1, 1)%points%T) < 201, "B4 1,1: goes down to ~200 K")
   call assert(minval(b4(2, 1)%points%T) < 201, "B4 2,1: goes down to ~200 K")
   call assert(b4(1, 2)%status == envelope_phase_fraction_limit, "B4 1,2: ends where a phase vanishes (a DSP)")

   ! ===========================================================================
   ! Lines from the end of B4 1,2: with the vanishing phase removed (both
   ! directions) and swapped with the reference phase.
   ! ---------------------------------------------------------------------------
   dsp_end: block
      type(MPPoint) :: last
      real(pr) :: x_l0(2, nc)
      real(pr) :: x_sw(3, nc)
      real(pr) :: betas(3)
      integer :: loc
      integer :: keep(2)
      character(len=14) :: kinds2(2)
      character(len=14) :: kinds3(3)
      character(len=14) :: kind_w

      last = b4(1, 2)%points(size(b4(1, 2)%points))
      call assert(abs(last%T - 263.68_pr) < 0.3_pr .and. abs(last%P - 29.15_pr) < 0.3_pr, &
         "B4 1,2: ends at ~263.7 K / 29.15 bar")
      loc = minloc(last%betas, dim=1)
      keep = pack([1, 2, 3], [1, 2, 3] /= loc)
      x_l0 = last%x_l(keep, :)
      kinds2 = "stable        "
      kinds3 = "stable        "
      kind_w = "stable        "
      do i = 1, 2
         end_lines(i) = pt_envelope(fluid%ar_model, z, 2, kinds2, kind_w, x_l0, last%w, last%betas(keep), &
            last%P, last%T, ns0=2*nc, ds0=merge(1e-3_pr, -1e-3_pr, i == 1), beta_w=0._pr, &
            points=1000, max_pressure=2500._pr)
      end do

      x_sw = last%x_l
      x_sw(loc, :) = last%w
      betas = 0.5_pr
      betas(loc) = 0
      end_lines(3) = pt_envelope(fluid%ar_model, z, 3, kinds3, kind_w, x_sw, last%x_l(loc, :), betas, &
         last%P, last%T, ns0=3*nc + loc, ds0=1e-2_pr, beta_w=0._pr, points=1000, max_pressure=2500._pr)
   end block dsp_end
   call check_line(end_lines(1), "3ph from DSP end (+)")
   call check_line(end_lines(2), "3ph from DSP end (-)")
   call check_line(end_lines(3), "4ph from DSP end")
   call check_critical_points(end_lines(1), [272.089_pr], [39.696_pr], "3ph from DSP end (+)", verify=.false.)
   call assert(minval(end_lines(1)%points%T) < 201, &
      "3ph from DSP end (+): crosses the near-critical region at ~272 K and goes down to ~200 K")
   call assert(minval(end_lines(2)%points%P) < 0.01_pr, "3ph from DSP end (-): goes to low pressure")
   call assert(minval(end_lines(3)%points%T) < 201, "4ph from DSP end: goes down to ~200 K")

contains

   type(PTEnvelMP) function two_phase(x0, w0, p0, t0, kind_x, kind_w, ns0, ds0, max_p) result(env)
      !! Two-phase line with main phase `x0` and incipient phase `w0`.
      real(pr), intent(in) :: x0(nc) !! Main phase composition.
      real(pr), intent(in) :: w0(nc) !! Incipient phase composition.
      real(pr), intent(in) :: p0 !! Initial pressure [bar].
      real(pr), intent(in) :: t0 !! Initial temperature [K].
      character(len=*), intent(in) :: kind_x !! Root kind of the main phase.
      character(len=*), intent(in) :: kind_w !! Root kind of the incipient phase.
      integer, intent(in) :: ns0 !! First specified variable.
      real(pr), intent(in) :: ds0 !! First step.
      real(pr), intent(in) :: max_p !! Maximum pressure [bar].
      real(pr) :: x_l0(1, nc)
      character(len=14) :: kinds_x(1)
      character(len=14) :: kw

      x_l0(1, :) = x0
      kinds_x(1) = kind_x
      kw = kind_w
      env = pt_envelope(fluid%ar_model, z, 1, kinds_x, kw, x_l0, w0, [1._pr], p0, t0, &
         ns0=ns0, ds0=ds0, beta_w=0._pr, points=1000, max_pressure=max_p)
   end function two_phase

   type(PTEnvelMP) function from_dsp(pa, pb, p0, t0, dbeta0, max_p, stable) result(env)
      !! Line with one more phase from the DSP between two lines: the main
      !! phases of `pa` plus the reference phase of `pb` (with zero
      !! fraction), and the reference phase of `pa`; the fraction of the new
      !! phase is specified. The root kinds are those of the two lines, or
      !! `"stable"` for all phases with `stable`.
      type(MPPoint), intent(in) :: pa !! Point of the first line at the DSP.
      type(MPPoint), intent(in) :: pb !! Point of the second line at the DSP.
      real(pr), intent(in) :: p0 !! DSP pressure [bar].
      real(pr), intent(in) :: t0 !! DSP temperature [K].
      real(pr), intent(in) :: dbeta0 !! First step of the new phase fraction.
      real(pr), intent(in) :: max_p !! Maximum pressure [bar].
      logical, optional, intent(in) :: stable !! Use the `"stable"` root for all phases.
      real(pr) :: x_l0(pa%np + 1, nc)
      character(len=14) :: kinds_x(pa%np + 1)
      character(len=14) :: kind_w
      integer :: n

      n = pa%np + 1
      x_l0(:n - 1, :) = pa%x_l
      x_l0(n, :) = pb%w
      kinds_x(:n - 1) = pa%kinds_x
      kinds_x(n) = pb%kind_w
      kind_w = pa%kind_w
      if (present(stable)) then
         if (stable) then
            kinds_x = "stable        "
            kind_w = "stable        "
         end if
      end if
      env = pt_envelope(fluid%ar_model, z, n, kinds_x, kind_w, x_l0, pa%w, [pa%betas, 0._pr], &
         p0, t0, ns0=n*nc + n, ds0=dbeta0, beta_w=0._pr, points=1000, max_pressure=max_p)
   end function from_dsp

   type(MPPoint) function nearest(env, t, p)
      !! Point of `env` closest to (`t`, `p`) (sum of absolute differences).
      type(PTEnvelMP), intent(in) :: env
      real(pr), intent(in) :: t !! Temperature [K].
      real(pr), intent(in) :: p !! Pressure [bar].
      nearest = env%points(minloc(abs(env%points%T - t) + abs(env%points%P - p), dim=1))
   end function nearest

   subroutine line_crossings(env1, env2, t, p)
      !! Crossings between the polylines of two lines in the PT plane.
      type(PTEnvelMP), intent(in) :: env1
      type(PTEnvelMP), intent(in) :: env2
      real(pr), allocatable, intent(out) :: t(:) !! Temperatures of the crossings [K].
      real(pr), allocatable, intent(out) :: p(:) !! Pressures of the crossings [bar].
      real(pr) :: s
      real(pr) :: u
      integer :: k
      integer :: m

      allocate(t(0), p(0))
      associate(t1 => env1%points%T, p1 => env1%points%P, t2 => env2%points%T, p2 => env2%points%P)
         do k = 2, size(t1)
            do m = 2, size(t2)
               call intersects(t1(k - 1), t1(k), t2(m - 1), t2(m), p1(k - 1), p1(k), p2(m - 1), p2(m), s, u)
               if (s >= 0 .and. s <= 1 .and. u >= 0 .and. u <= 1) then
                  t = [t, t1(k - 1) + s*(t1(k) - t1(k - 1))]
                  p = [p, p1(k - 1) + s*(p1(k) - p1(k - 1))]
               end if
            end do
         end do
      end associate
   end subroutine line_crossings

   subroutine check_line(env, label)
      !! The line was traced (not ended by the point limit) and every point
      !! satisfies isofugacity and the material balance.
      type(PTEnvelMP), intent(in) :: env
      character(len=*), intent(in) :: label
      real(pr) :: lnphi_x(nc)
      real(pr) :: lnphi_w(nc)
      real(pr) :: balance(nc)
      real(pr) :: err_fug
      real(pr) :: err_bal
      integer :: k
      integer :: l

      call assert(size(env%points) > 5, label // ": line traced")
      call assert(env%status /= envelope_max_points, label // ": ends before the point limit")
      err_fug = 0
      err_bal = 0
      do k = 1, size(env%points)
         associate(pt => env%points(k))
            call fluid%ar_model%lnphi_pt(pt%w, pt%P, pt%T, root_type=pt%kind_w, lnPhi=lnphi_w)
            balance = 0
            do l = 1, pt%np
               call fluid%ar_model%lnphi_pt(pt%x_l(l, :), pt%P, pt%T, root_type=pt%kinds_x(l), lnPhi=lnphi_x)
               err_fug = max(err_fug, maxval(abs(log(pt%x_l(l, :)) + lnphi_x - log(pt%w) - lnphi_w)))
               balance = balance + pt%betas(l)*pt%x_l(l, :)
            end do
            err_bal = max(err_bal, maxval(abs(balance - z)))
         end associate
      end do
      call assert(err_fug < 1e-6_pr, label // ": isofugacity at every point")
      call assert(err_bal < 1e-8_pr, label // ": material balance at every point")
   end subroutine check_line

   subroutine check_critical_points(env, tc, pc, label, verify)
      !! The line crosses exactly the critical points (`tc`, `pc`), in any
      !! order. With `verify` (default) each one is also checked against an
      !! independent `critical_point` calculation of the feed.
      type(PTEnvelMP), intent(in) :: env
      real(pr), intent(in) :: tc(:) !! Expected critical temperatures [K].
      real(pr), intent(in) :: pc(:) !! Expected critical pressures [bar].
      character(len=*), intent(in) :: label
      logical, optional, intent(in) :: verify
      type(EquilibriumState) :: cp
      integer :: k

      call assert(size(env%Tc) == size(tc), label // ": number of critical points")
      if (size(env%Tc) /= size(tc)) return
      do k = 1, size(tc)
         call assert(any(abs(env%Tc - tc(k)) < 0.05_pr .and. abs(env%Pc - pc(k)) < 0.05_pr), &
            label // ": critical point location")
      end do
      if (present(verify)) then
         if (.not. verify) return
      end if
      do k = 1, size(env%Tc)
         cp = critical_point(fluid%ar_model, z, z, spec=spec_CP%a, S=0.5_pr, max_iters=200, &
            T0=env%Tc(k), P0=env%Pc(k))
         call assert(abs(cp%T - env%Tc(k)) < 1e-4_pr*cp%T .and. abs(cp%P - env%Pc(k)) < 1e-4_pr*cp%P, &
            label // ": critical point of the feed")
      end do
   end subroutine check_critical_points
end program test_phase_diagram_oil_b71
