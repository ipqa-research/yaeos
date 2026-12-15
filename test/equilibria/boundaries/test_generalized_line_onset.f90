program generalized_line_onset
   !! `generalized_line_onset` test
   !!
   !! # Description
   !! Isobars of the oil B71 fixture (PR78 + QMR, 16 components), traced
   !! with `create_generalized_isoz_line` down in temperature from the dew
   !! point, with two nearly pure trial phases (first and last component,
   !! 0.999 mole fraction, as in the multiphase-paper workflow).
   !!
   !! Each line must stop because a third phase appears, and its last point
   !! must be at the onset of that phase: the minimum \(tm\) of its reference
   !! phase (from `min_tpd`, independent of the line's own check) must be
   !! close to zero. Before the fix, the instability test used the \(tm\)
   !! of the trial compositions themselves and the last step was not
   !! bisected: at 5 bar the line ended at 214 K with a minimum \(tm\) of
   !! -0.30, and at 30 bar it was never flagged (minimum \(tm\) -0.10 at its
   !! last point). The correct onsets are at about 246 K and 264 K.
   !!
   !! A first-iteration convergence test also read the Newton step before
   !! it was computed (uninitialized with `-fstack-arrays`), which made the
   !! traced isobars depend on the build flags.
   use yaeos
   use yaeos__extra_fluids, only: FixtureFluid, oil_b71
   use yaeos__equilibria_stability, only: min_tpd
   use yaeos__equilibria_boundaries_generalized_isopleths, only: &
      create_generalized_isoz_line, GeneralizedIsoZLine
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: np = 1
   integer, parameter :: nstab = 2
   real(pr), parameter :: purity = 0.999_pr
   !! Mole fraction of the main component of a trial phase.
   real(pr), parameter :: floor = 1e-5_pr
   !! Mole fraction of the other components of a trial phase.
   real(pr), parameter :: tm_end_tol = 5e-3_pr
   !! The line stops when the minimized tm is below -1e-3; the last point
   !! lies within 1e-6 in lnT of that state.
   real(pr), parameter :: tm_stable_tol = 1e-6_pr
   !! Round-off allowance on the minimum tm of a stable state.
   real(pr), parameter :: pressures(2) = [5._pr, 30._pr] !! [bar]
   real(pr), parameter :: t_onset(2) = [245.9_pr, 264.5_pr]
   !! Onset temperatures [K], from this algorithm (checked with the
   !! Python stability_analysis at the last point).
   real(pr), parameter :: t_tol = 1._pr !! [K]

   type(FixtureFluid) :: fluid
   integer :: nc, k

   write(*, *) test_title("GENERALIZED ISOPLETHS: PHASE ONSET")

   fluid = oil_b71()
   nc = fluid%nc

   do k = 1, size(pressures)
      call check_isobar(pressures(k), t_onset(k))
   end do

contains

   subroutine check_isobar(P, t_expected)
      real(pr), intent(in) :: P !! Pressure [bar].
      real(pr), intent(in) :: t_expected !! Expected end temperature [K].

      type(EquilibriumState) :: dew
      type(GeneralizedIsoZLine) :: line
      real(pr) :: x_l0(np, nc), betas0(np+1), ws_stab(nstab, nc)
      real(pr) :: w_end(nc), w_min(nc), tm_end, T_end
      character(len=14) :: kinds_x(np), kind_w
      integer :: spec_variable, ns0, n
      character(len=40) :: tag

      write(tag, "(A,F5.1,A)") "isobar ", P, " bar:"

      dew = saturation_temperature(&
         fluid%ar_model, fluid%z0, P, kind="dew", t0=700._pr)

      x_l0(1, :) = dew%y
      betas0 = [1._pr, 1e-5_pr]
      kinds_x = "vapor"
      kind_w = "liquid"
      spec_variable = nc*np + np + 2
      ns0 = nc*np + np + 1

      ws_stab = floor
      ws_stab(1, 1) = purity
      ws_stab(2, nc) = purity
      ws_stab(1, :) = ws_stab(1, :)/sum(ws_stab(1, :))
      ws_stab(2, :) = ws_stab(2, :)/sum(ws_stab(2, :))

      line = create_generalized_isoz_line(&
         fluid%ar_model, nc, np, nstab, kinds_x, kind_w, fluid%z0, &
         x_l0, dew%x, betas0, P, dew%T, &
         spec_variable, log(P), ns0, 1e-5_pr, 1e-2_pr, ws_stab, &
         max_points=1000)

      n = size(line%points)
      call assert(n > 2, trim(tag)//" line traced")
      call assert(line%found_unstability, trim(tag)//" a new phase appears")
      call assert(line%vanished_phase == 0, &
         trim(tag)//" no phase vanished")

      T_end = line%points(n)%T
      w_end = line%points(n)%w
      call min_tpd(fluid%ar_model, w_end, P, T_end, tm_end, w_min)
      print *, trim(tag), " end T =", T_end, " min tm =", tm_end
      call assert(tm_end > -tm_end_tol, &
         trim(tag)//" last point at the onset (min tm ~ 0)")
      call assert(abs(T_end - t_expected) < t_tol, &
         trim(tag)//" onset temperature")

      ! The point before the last one is still stable: the onset lies
      ! between them, independently of t_expected.
      call min_tpd(fluid%ar_model, line%points(n-1)%w, P, &
         line%points(n-1)%T, tm_end, w_min)
      call assert(tm_end > -tm_stable_tol, &
         trim(tag)//" point before the onset is stable")
   end subroutine check_isobar
end program generalized_line_onset
