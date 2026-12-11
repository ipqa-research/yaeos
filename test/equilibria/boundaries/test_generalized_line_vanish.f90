program generalized_line_vanish
   !! `generalized_line_vanish` test
   !!
   !! # Description
   !! A two-phase isobar of a ternary mixture (PR78), traced with
   !! `create_generalized_isoz_line` down in temperature from the dew
   !! point, with no stability trial phases. The vapor fraction falls to
   !! zero at the bubble point, where the line must end.
   !!
   !! The step must shrink as the vapor fraction goes to zero, so that the
   !! vanishing point is resolved on a logarithmic scale. Before the fix
   !! the last step of a line went straight from \(\beta \sim 10^{-4}\) to
   !! the located end (\(\beta \sim 10^{-8}\)): Fluid E of the multiphase
   !! paper, 3-phase isobar at 41.8 bar, 785.65 K to 782.88 K in one step.
   use yaeos
   use yaeos__equilibria_boundaries_generalized_isopleths, only: &
      create_generalized_isoz_line, GeneralizedIsoZLine
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: nc = 3
   integer, parameter :: np = 1
   integer, parameter :: nstab = 0
   real(pr), parameter :: P = 10._pr !! [bar]
   real(pr), parameter :: beta_floor = 1e-9_pr
   !! Phase fraction below which the line no longer limits the step
   !! (`beta_floor` of `create_generalized_isoz_line`).
   real(pr), parameter :: min_ratio = 0.1_pr
   !! Smallest accepted ratio between consecutive vapor fractions above
   !! `beta_floor`. A step may lower a fraction 5-fold (ratio 0.2) in the
   !! linear prediction; half of that leaves room for the corrector.
   real(pr), parameter :: beta_end_max = 1e-8_pr
   !! The last point is reached in 5-fold steps down to `beta_floor`.
   real(pr), parameter :: beta_tail = 1e-3_pr
   !! Vapor fractions below this one form the tail that is checked.
   integer, parameter :: min_tail_points = 6
   !! 1e-3 to 1e-9 in 5-fold steps takes about 9 points; before the fix
   !! the tail had 1 or 2.
   real(pr), parameter :: t_tol = 1e-2_pr
   !! [K] The end is located within 1e-6 in ln T (2e-4 K here).
   integer, parameter :: max_points = 1000
   real(pr), parameter :: t0_dew = 500._pr !! Dew point initial T [K].

   real(pr) :: Tc(nc), Pc(nc), w(nc), kij(nc, nc), z(nc)
   type(CubicEoS) :: model
   type(EquilibriumState) :: dew, bub
   type(GeneralizedIsoZLine) :: line
   real(pr) :: x_l0(np, nc), betas0(np+1), ws_stab(nstab, nc)
   real(pr) :: beta_k, beta_next
   character(len=14) :: kinds_x(np), kind_w
   integer :: n, k, n_tail
   logical :: shrinks

   write(*, *) test_title("GENERALIZED ISOPLETHS: VANISHING PHASE")

   Tc = [190.564_pr, 304.1282_pr, 768.0_pr]
   Pc = [45.992_pr, 73.773_pr, 10.7_pr]
   w = [0.01142_pr, 0.22394_pr, 0.8805_pr]
   kij(1, :) = [0._pr, 0.1_pr, 0._pr]
   kij(2, :) = [0.1_pr, 0._pr, 0.2_pr]
   kij(3, :) = [0._pr, 0.2_pr, 0._pr]
   model = PengRobinson78(Tc, Pc, w, kij=kij)
   z = [0.2_pr, 0.4_pr, 0.4_pr]

   dew = saturation_temperature(model, z, P, kind="dew", t0=t0_dew)
   bub = saturation_temperature(model, z, P, kind="bubble", t0=200._pr)

   x_l0(1, :) = dew%y
   betas0 = [1 - 1e-10_pr, 1e-10_pr]
   kinds_x = "vapor"
   kind_w = "liquid"

   line = create_generalized_isoz_line(&
      model, nc, np, nstab, kinds_x, kind_w, z, &
      x_l0, dew%x, betas0, P, dew%T, &
      spec_variable=nc*np + np + 2, spec_variable_value=log(P), &
      ns0=nc*np + np + 1, S0=1e-10_pr, dS0=1e-3_pr, ws_stab=ws_stab, &
      max_points=max_points)

   n = size(line%points)
   print *, "dew T =", dew%T, " bubble T =", bub%T, " points:", n
   if (n > 0) print *, "end T =", line%points(n)%T, &
      " end vapor fraction =", line%points(n)%betas(1)

   call assert(n > 2 .and. n < max_points, "line traced and ended")
   if (n < 2) error stop "generalized_line_vanish: empty line"
   call assert(abs(line%points(n)%T - bub%T) < t_tol, &
      "line ends at the bubble point")
   call assert(line%points(n)%betas(1) < beta_end_max, &
      "vapor fraction at the end is close to zero")
   call assert(line%vanished_phase == 1, &
      "vanished_phase reports the vapor (main phase 1)")
   call assert(.not. line%found_unstability, "no phase appears")

   shrinks = .true.
   n_tail = 0
   do k = 1, n - 1
      beta_k = line%points(k)%betas(1)
      beta_next = line%points(k+1)%betas(1)
      if (beta_k < beta_tail) n_tail = n_tail + 1
      if (beta_k > beta_floor .and. beta_next < min_ratio*beta_k) then
         print *, "step", k, ":", beta_k, "->", beta_next
         shrinks = .false.
      end if
   end do
   call assert(shrinks, "vapor fraction falls at most 10-fold per step")
   call assert(n_tail >= min_tail_points, &
      "vanishing point approached in several steps")
end program generalized_line_vanish
