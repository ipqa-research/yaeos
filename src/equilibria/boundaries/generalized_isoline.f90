module yaeos__equilibria_boundaries_generalized_isopleths
   !! # Generalized multiphase isopleths
   !! Continuation of multiphase equilibrium states at fixed overall composition.
   !!
   !! # Description
   !! The module initializes a multiphase state, applies stability checks when
   !! requested, and continues the generalized isopleth through pressure,
   !! temperature, or another selected specification. The result stores
   !! converged `MPEquilibriumState` points and stability metadata.
   !!
   !! The line ends when the reference phase becomes unstable (the tangent
   !! plane distance minimized from one of the trial compositions is below
   !! -1e-3), when a phase fraction becomes negative, or when a point does
   !! not converge even with a negligible step. For the first two the last
   !! step is bisected, so the last point lies within 1e-6 in \(\ln T\) and
   !! \(\ln P\) of the event. A point that fails to converge in the middle
   !! of the line is retried with half the step.
   !!
   !! A step lowers a phase fraction by at most 80% of its value (5-fold),
   !! until it is below 1e-9, so a vanishing phase is resolved on a
   !! logarithmic scale: its fraction falls geometrically to the end of
   !! the line instead of dropping to zero in one long step. The index of
   !! the vanished phase is reported in `vanished_phase`.
   !!
   !! # Examples
   !! ```fortran
   !! line = create_generalized_isoz_line(model, nc, np, nstab, kinds_x, kind_w, &
   !!    z, x_l0, w0, betas0, P0, T0, spec_variable, spec_variable_value, &
   !!    ns0, S0, dS0, ws_stab=ws_stab)
   !! ```
   !! For a standard two-phase line, use the dedicated phase-envelope routines.
   use yaeos__constants, only: pr, R
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_equilibrium_state, only: MPEquilibriumState, MPEquilibriumState_from_X
   use yaeos__math, only: solve_system
   implicit none

   type :: GeneralizedIsoZLine
      !! # GeneralizedIsoZLine
      !! Stored points and stability status for a multiphase isopleth.
      !!
      !! # Description
      !! `points` contains converged equilibrium states in continuation order.
      !! Stability flags and the most stable trial composition record the last
      !! stability assessment.
      !!
      !! # Examples
      !! Iterate over `line%points` and inspect each state's pressure,
      !! temperature, and phase compositions.
      type(MPEquilibriumState), allocatable :: points(:) !! Converged multiphase states along the line.
      logical :: did_stability = .false. !! Reserved flag; currently never set by [[create_generalized_isoz_line]].
      logical :: found_unstability = .false.
      !! `.true.` if the \(tm\) of the reference phase, minimized from one
      !! of the trial compositions, fell below \(-10^{-3}\), which stops the
      !! line. The step into the unstable region is bisected first, so the
      !! last stored point lies within \(10^{-6}\) in \(\ln T\) and
      !! \(\ln P\) of the first unstable state found. The unstable state
      !! itself is not stored.
      real(pr), allocatable :: w_more_stable(:)
      !! Composition of the lowest \(tm\) minimum at the first unstable
      !! state (reached from the rows of `ws_stab`); allocated only when
      !! `found_unstability`.
      integer :: vanished_phase = 0
      !! Index in `points(:)%betas` (main phases \(1, \dots, np\), then
      !! \(np+1\) for the reference phase) of the phase whose fraction
      !! became negative and ended the line; 0 if the line did not end
      !! because a phase vanished. The last stored point lies within
      !! \(10^{-6}\) in \(\ln T\) and \(\ln P\) of the vanishing state.
   end type GeneralizedIsoZLine

   real(pr), parameter :: minT = 100
   !! Minimum temperature [K]; tracing stops below it.

contains
   type(GeneralizedIsoZLine) function create_generalized_isoz_line(&
      model, nc, np, nstab, kinds_x, kind_w, z, x_l0, w0, betas0, P0, T0, &
      spec_variable, spec_variable_value, ns0, S0, dS0, &
      ws_stab, max_points &
      )
      !! # create_generalized_isoz_line
      !! Start a generalized multiphase isopleth from an existing phase state.
      !!
      !! # Description
      !! Packs initial K-factors, phase fractions, pressure, and temperature
      !! into the continuation state; optional stability trial compositions
      !! seed phase discovery. It then follows the specified solution branch
      !! and returns the converged multiphase states.
      !!
      !! # Examples
      !! Use a converged multiphase state and provide its phase kinds,
      !! compositions, fractions, and continuation specification.
      class(ArModel), intent(in) :: model !! EOS used for phase properties.
      integer, intent(in) :: nc !! Number of components; must equal `size(z)`.
      integer, intent(in) :: np !! Number of main phases in the initial state.
      integer, intent(in) :: nstab !! Number of stability trial compositions supplied.
      character(len=14), intent(in) :: kinds_x(np) !! Phase kind for each main phase.
      character(len=14), intent(in) :: kind_w !! Kind of the reference phase.
      real(pr), intent(in) :: z(nc) !! Overall feed composition.
      real(pr), intent(in) :: x_l0(np, nc) !! Initial main-phase compositions.
      real(pr), intent(in) :: w0(nc) !! Initial reference-phase composition.
      real(pr), intent(in) :: betas0(np+1) !! Main-phase fractions followed by the reference-phase fraction.
      real(pr), intent(in) :: P0 !! Initial pressure [bar].
      real(pr), intent(in) :: T0 !! Initial temperature [K].
      integer, intent(in) :: spec_variable !! Index in \(X=[\ln K^l_i, \beta^l, \beta^w, \ln P, \ln T]\) of the variable held fixed along the line.
      real(pr), intent(in) :: spec_variable_value !! Fixed value of `X(spec_variable)` (log for \(P\), \(T\)).
      integer, intent(in) :: ns0 !! Index in `X` of the initial continuation (moving) variable.
      real(pr), intent(in) :: S0 !! Initial continuation specification value.
      real(pr), intent(in) :: dS0 !! Initial signed continuation step.
      real(pr), optional, intent(in) :: ws_stab(nstab, nc) !! Trial compositions for stability analysis; required when `nstab > 0`.
      integer, optional, intent(in) :: max_points !! Maximum number of points to continue.

      real(pr) :: tms(nstab)
      real(pr) :: ws_min(nstab, nc)
      !! Compositions of the tm minima found from each trial composition.

      integer :: ns
      integer :: ns1
      real(pr) :: S
      real(pr) :: S1
      real(pr) :: dS
      real(pr) :: X(nc*np + np + 3)
      real(pr) :: F(nc*np + np + 3)
      real(pr) :: df(nc*np + np + 3, nc*np + np + 3)
      real(pr) :: dX(nc*np + np + 3)
      real(pr) :: dXdS(nc*np+np+3)
      real(pr) :: dFdS(nc*np+np+3)

      integer :: lb
      integer :: ub
      integer :: i !! Loop/index variable.
      integer :: l !! Loop/phase index.
      integer :: i_point
      integer :: iT
      integer :: iP
      integer :: iBetas(np+1)
      character(len=14) :: x_kinds(np)
      character(len=14) :: w_kind
      integer :: iters
      integer :: max_iters = 1000
      type(MPEquilibriumState) :: point
      type(MPEquilibriumState), allocatable :: points(:)
      !! Saved points; only `points(:n_points)` are used (the capacity
      !! doubles when full, see `store`).
      integer :: n_points !! Number of saved points.

      logical :: found_unstability

      real(pr) :: X_saved(nc*np + np + 3)
      !! Last saved point, start of the current step.
      real(pr) :: dX_step(nc*np + np + 3)
      !! Step from `X_saved` to the point being solved.
      integer :: ns_step
      !! Specified variable of the point being solved.
      real(pr) :: dS_step
      !! Step size `dS` before the point being solved.
      real(pr) :: step_cap
      !! Largest step allowed after a bisection; grows by `cap_growth` at
      !! each saved point.
      real(pr), parameter :: cap_growth = 2._pr
      logical :: have_saved
      logical :: converged

      integer, parameter :: event_none = 0
      integer, parameter :: event_unstable = 1
      !! A trial phase has a minimized \(tm\) below `tm_unstable`.
      integer, parameter :: event_phase_vanished = 2
      !! A phase fraction became negative.
      integer, parameter :: event_not_converged = 3
      integer :: event !! What happened at the point just solved.
      integer :: end_event !! Event that ends the line.
      real(pr) :: w_event(nc) !! Most unstable trial phase found at the point.
      real(pr) :: w_end(nc) !! Same, at the event that ends the line.
      integer :: i_vanished !! Most negative phase fraction at the point.
      integer :: i_vanished_end !! Same, at the event that ends the line.

      logical :: locating !! Bisecting the last step to locate the event.
      logical :: have_lo !! A good state was found inside the last step.
      real(pr) :: f_lo !! Largest step fraction with a good state.
      real(pr) :: f_hi !! Smallest step fraction with an event.
      real(pr) :: f_mid !! Step fraction being solved.
      type(MPEquilibriumState) :: point_lo !! Good state at `f_lo`.

      integer, parameter :: point_max_iters = 100
      !! Newton iterations allowed per point (steps are damped to 0.05).
      real(pr), parameter :: tm_unstable = -1e-3_pr
      !! A minimized \(tm\) below this value makes the line unstable. Stable
      !! states give minima of 0 (the reference or a main phase) up to
      !! round-off (~1e-10). Near a phase boundary \(tm\) changes by
      !! 1e-3 to 1e-2 per K (Fluid E of the multiphase paper), so a line
      !! started within `onset_tol` of a boundary is not flagged.
      real(pr), parameter :: onset_tol = 1e-6_pr
      !! Bisect the last step while it changes \(\ln T\) or \(\ln P\) by
      !! more than this, so the line ends this close to the onset of
      !! the instability.
      real(pr), parameter :: beta_shrink = 0.8_pr
      !! Largest fraction of a falling phase fraction that one step may
      !! remove: 0.8 lets it fall at most 5-fold per step, like the
      !! growth of an appearing phase at the start of a line.
      real(pr), parameter :: beta_floor = 1e-9_pr
      !! Phase fractions below this one are not limited by
      !! `beta_shrink`, so the line reaches the vanishing point.

      ns = ns0
      S = S0
      dS = dS0

      found_unstability = .false.

      ibetas = [(i, i=nc*np+1, nc*np+np+1)]
      iP = nc*np+np+1+1
      iT = nc*np+np+1+2

      dFdS = 0
      dFdS(nc*np+np+3) = -1

      X = [log([(x_l0(i, :)/w0, i=1,np)]), betas0, log(P0), log(T0)]

      i_point = 0
      allocate(points(0))
      n_points = 0

      iters = 0
      have_saved = .false.
      locating = .false.
      end_event = event_none
      step_cap = huge(1._pr)
      line_tracing: do while(iters < max_iters .and. .not. found_unstability)
         i_point = i_point + 1
         ns_step = ns
         dS_step = dS

         call solve_generalized_point(model, z, np, kinds_x, kind_w, &
            X, spec_variable, spec_variable_value, ns, S, point_max_iters, &
            F, dF, iters)

         converged = .not. (iters > point_max_iters .or. any(isnan(F)))

         event = event_none
         if (converged) then
            dXdS = solve_system(dF, -dFdS)
            ns = maxloc(abs(dXdS), dim=1)

            dS = dXdS(ns) * dS * 5./iters

            ! dS = sign(max(0.01, abs(dS)), dS)
            dXdS = dXdS/dXdS(ns)

            point = MPEquilibriumState_from_X(nc, np, z, kinds_x, kind_w, X)

            ! tm minimized from each trial composition: the tm of the trial
            ! composition itself can stay positive well inside the unstable
            ! region, which ends the line late (or, after a long step,
            ! early).
            do i=1,nstab
               tms(i) = min_tm_from(model, point%w, ws_stab(i, :), &
                  point%P, point%T, ws_min(i, :))
            end do

            if (any(tms < tm_unstable)) then
               event = event_unstable
               w_event = ws_min(minloc(tms, dim=1), :)
            else if (any(point%betas < -1e-20)) then
               event = event_phase_vanished
               i_vanished = minloc(point%betas, dim=1)
            end if
         else
            event = event_not_converged
         end if

         ! ==============================================================
         ! Locate the end of the line: bisection of the last step between
         ! the last saved point (fraction 0) and the first state where a
         ! phase appeared or vanished (fraction 1). Trial states are not
         ! saved; only the last good one, next to the event, is.
         ! --------------------------------------------------------------
         if (locating) then
            if (event == event_none) then
               f_lo = f_mid
               point_lo = point
               have_lo = .true.
            else
               f_hi = f_mid
               if (event /= event_not_converged) then
                  end_event = event
                  if (event == event_unstable) w_end = w_event
                  if (event == event_phase_vanished) &
                     i_vanished_end = i_vanished
               end if
            end if
            if (located()) exit line_tracing
            call try_fraction((f_lo + f_hi)/2)
            cycle line_tracing
         end if

         select case(event)
          case(event_not_converged)
            ! Retry with half the step from the last saved point and go on;
            ! end the line when the step is already negligible.
            if (bisect_step()) cycle line_tracing
            exit line_tracing
          case(event_unstable, event_phase_vanished)
            end_event = event
            if (event == event_unstable) w_end = w_event
            if (event == event_phase_vanished) i_vanished_end = i_vanished
            if (.not. have_saved) then
               call finish()
               exit line_tracing
            end if
            locating = .true.
            f_lo = 0
            f_hi = 1
            have_lo = .false.
            if (located()) exit line_tracing
            call try_fraction(0.5_pr)
            cycle line_tracing
         end select

         if (point%T < minT) exit line_tracing

         if (present(max_points)) then
            if (i_point > max_points) exit line_tracing
         end if

         ! ==============================================================
         ! If it did not exit, save the point and estimate the next one
         ! --------------------------------------------------------------
         call store(point)
         X_saved = X
         have_saved = .true.
         ! Let the step grow back after a bisection that did not end the line
         ! (a point that failed to converge in the middle of the line).
         if (step_cap < huge(1._pr)/cap_growth) step_cap = cap_growth*step_cap

         dX = dXdS * dS

         do while(maxval(abs(dX(iBetas))) > 0.1)
            dX = dX/2
         end do

         do i=iBetas(1), iBetas(np)
            do while(dX(i)**2 + dX(iT)**2 + dX(iP)**2 > 0.01)
               dX = dX/3
            end do
         end do

         ! do while(&
         !    spec_variable /= iT &
         !    .and. abs(exp(X(iT) + dX(iT)) - exp(X(iT))) < 5)
         !    dX = dX*2
         ! end do

         do while(maxval(abs(dX)) > step_cap)
            dX = dX/2
         end do

         ! A phase fraction heading to zero falls by at most a factor
         ! 1/(1 - beta_shrink) per step, so the vanishing point is
         ! approached geometrically, as an appearing phase grows at the
         ! start of a line. The whole step is scaled to keep its
         ! direction. Below beta_floor the step may cross zero, and the
         ! end of the line is located by bisection.
         do i=iBetas(1), iBetas(np+1)
            if (X(i) > beta_floor .and. dX(i) < -beta_shrink*X(i)) then
               dX = dX*(beta_shrink*X(i)/abs(dX(i)))
            end if
         end do

         dX_step = dX
         X = X + dX
         S = X(ns)
      end do line_tracing

      create_generalized_isoz_line%points = points(:n_points)

   contains

      subroutine store(p)
         !! Save `p` after the `n_points` saved points; the capacity of
         !! `points` doubles when full, so a line of m points copies O(m)
         !! states instead of O(m^2).
         type(MPEquilibriumState), intent(in) :: p !! State to save.
         integer, parameter :: min_capacity = 16 !! First allocation.
         type(MPEquilibriumState), allocatable :: grown(:)
         if (n_points == size(points)) then
            allocate(grown(max(min_capacity, 2*size(points))))
            grown(:n_points) = points(:n_points)
            call move_alloc(grown, points)
         end if
         n_points = n_points + 1
         points(n_points) = p
      end subroutine store

      subroutine try_fraction(f)
         !! Solve next the state at the fraction `f` of the last step.
         real(pr), intent(in) :: f
         f_mid = f
         X = X_saved + f_mid*dX_step
         ns = ns_step
         dS = dS_step
         S = X(ns)
         i_point = i_point - 1
      end subroutine try_fraction

      logical function located()
         !! `.true.` (and the line is finished) when the bracket of the
         !! event changes \(\ln T\) and \(\ln P\) by at most `onset_tol`.
         located = (f_hi - f_lo)*max(abs(dX_step(iT)), abs(dX_step(iP))) &
            <= onset_tol
         if (.not. located) return
         if (have_lo) then
            call store(point_lo)
         end if
         call finish()
      end function located

      subroutine finish()
         !! Record why the line ended.
         if (end_event == event_unstable) then
            found_unstability = .true.
            create_generalized_isoz_line%found_unstability = .true.
            create_generalized_isoz_line%w_more_stable = w_end
         else if (end_event == event_phase_vanished) then
            create_generalized_isoz_line%vanished_phase = i_vanished_end
         end if
      end subroutine finish

      logical function bisect_step()
         !! Go back to the last saved point and retry half of the last step.
         !! `.false.` (nothing changed) when there is no saved point or the
         !! step already changes \(\ln T\) and \(\ln P\) by less than
         !! `onset_tol`.
         bisect_step = .false.
         if (.not. have_saved) return
         if (max(abs(dX_step(iT)), abs(dX_step(iP))) <= onset_tol) return
         dX_step = dX_step/2
         step_cap = maxval(abs(dX_step))
         X = X_saved + dX_step
         ns = ns_step
         dS = dS_step
         S = X(ns)
         i_point = i_point - 1
         bisect_step = .true.
      end function bisect_step
   end function create_generalized_isoz_line

   subroutine pt_F_NP(model, z, np, kinds_x, kind_w, X, ns1, S1, ns2, S2, F, dF)
      !! # pt_F_NP
      !!
      !! # Description
      !! Function to solve at each point of a multi-phase envelope.
      use iso_fortran_env, only: error_unit
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z(:) !! Mixture global composition.
      integer, intent(in) :: np !! Number of main phases.
      character(len=14), intent(in) :: kinds_x(np) !! Kind of the main phases.
      character(len=14), intent(in) :: kind_w !! Kind of the reference phase.
      real(pr), intent(in)  :: X(:) !! Vector of variables.
      integer, intent(in)  :: ns1 !! Number of first specification.
      real(pr), intent(in)  :: S1 !! First specification value.
      integer, intent(in)  :: ns2 !! Number of second specification.
      real(pr), intent(in)  :: S2 !! Second specification value.
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated.
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix.

      ! X variables
      real(pr) :: K(np, size(z))
      real(pr) :: P
      real(pr) :: T
      real(pr) :: betas(np) !! Phase fractions for the main phases.
      real(pr) :: beta_w !! Reference-phase fraction.

      ! Main phases variables
      real(pr) :: moles(size(z))

      real(pr) :: Vl(np)
      real(pr), dimension(np, size(z)) :: x_l
      real(pr), dimension(np, size(z)) :: lnphi_l
      real(pr), dimension(np, size(z)) :: dlnphi_dt_l
      real(pr), dimension(np, size(z)) :: dlnphi_dp_l
      real(pr), dimension(np, size(z), size(z)) :: dlnphi_dn_l

      real(pr) :: lnphi(size(z))
      real(pr) :: dlnphi_dt(size(z))
      real(pr) :: dlnphi_dp(size(z))
      real(pr), dimension(size(z), size(z)) :: dlnphi_dn

      ! Incipient phase variables
      real(pr) :: Vw
      real(pr), dimension(size(z)) :: w
      real(pr), dimension(size(z)) :: lnphi_w
      real(pr), dimension(size(z)) :: dlnphi_dt_w
      real(pr), dimension(size(z)) :: dlnphi_dp_w
      real(pr), dimension(size(z), size(z)) :: dlnphi_dn_w

      ! Derivatives of w wrt beta and K
      real(pr) :: dwdb(np, size(z))
      real(pr) :: dwdbw(size(z))
      real(pr) :: dwdlnK(np, size(z))

      real(pr) :: denom(size(z))
      real(pr) :: denomdlnK(np, size(z), size(z))


      real(pr) :: dx_l_dlnK(np, np, size(z))

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      integer :: l !! Loop index `l`.
      integer :: phase
      integer :: nc !! Number of components.
      integer :: lb
      integer :: ub
      integer :: idx_1
      integer :: idx_2

      nc = size(z)

      ! ========================================================================
      ! Extract variables from the vector X
      ! ------------------------------------------------------------------------
      do l=1,np
         lb = (l-1)*nc + 1
         ub = l*nc
         K(l, :) = exp(X(lb:ub))
      end do

      betas = X(np*nc + 1:np*nc + np)
      beta_w = X(np*nc + np + 1)
      P = exp(X(np*nc + np + 2))
      T = exp(X(np*nc + np + 3))

      denom = 0
      denom = matmul(betas, K) + beta_w
      denomdlnK = 0
      do i=1,nc
         denomdlnK(:, i, i) = betas(:)*K(:, i)
      end do

      w = z/denom

      ! ========================================================================
      ! Calculation of fugacities coeficients and their derivatives
      ! ------------------------------------------------------------------------
      call model%lnphi_pt(&
         w, P, T, V=Vw, root_type=kind_w, lnphi=lnphi_w, &
         dlnphidp=dlnphi_dp_w, dlnphidt=dlnphi_dt_w, dlnphidn=dlnphi_dn_w &
         )

      do l=1,np
         x_l(l, :) = K(l, :)*w
         call model%lnphi_pt(&
            x_l(l, :), P, T, V=Vl(l), root_type=kinds_x(l), lnphi=lnphi, &
            dlnphidp=dlnphi_dp, dlnphidt=dlnphi_dt, dlnphidn=dlnphi_dn &
            )
         lnphi_l(l, :) = lnphi
         dlnphi_dn_l(l, :, :) = dlnphi_dn
         dlnphi_dt_l(l, :) = dlnphi_dt
         dlnphi_dp_l(l, :) = dlnphi_dp
      end do

      ! ========================================================================
      ! Calculation of the system of equations
      ! ------------------------------------------------------------------------
      do l=1,np
         ! Select the limits of the function
         lb = (l-1)*nc + 1
         ub = l*nc

         F(lb:ub) = X(lb:ub) + lnphi_l(l, :) - lnphi_w
         F(nc * np + l) = sum(x_l(l, :) - w)
      end do
      F(nc * np + np + 1) = sum(betas) + beta_w - 1
      F(nc * np + np + 2) = X(ns1) - S1
      F(nc * np + np + 3) = X(ns2) - S2


      ! ========================================================================
      ! Derivatives and Jacobian Matrix of the whole system
      ! ------------------------------------------------------------------------
      df = 0
      dwdlnK = 0

      do l=1,np
         ! Save the derivatives of w wrt beta and K of the incipient phase
         dwdb(l, :) =  (-z * K(l, :)/denom**2)
         dwdlnK(l, :) = -K(l, :) * betas(l)*z/denom**2
      end do

      dwdbw = (-z / denom**2)

      do l=1,np
         do phase=1,np
            dx_l_dlnK(phase, l, :) = dwdlnK(l, :) * K(phase, :)
            if (phase == l) then
               dx_l_dlnK(phase, l, :) = dx_l_dlnK(phase, l, :) + w * K(l, :)
            end if
         end do
      end do

      do l=1,np
         ! Derivatives of the isofugacity equations

         ! wrt lnK
         do phase=1,np
            do i=1, nc
               do j=1,nc

                  idx_1 = i + (phase-1)*nc
                  idx_2 = j + (l-1)*nc

                  df(idx_1, idx_2) = &
                     dlnphi_dn_l(phase, i, j) * dx_l_dlnK(phase, l, j) &
                     - dlnphi_dn_w(i, j) * dwdlnK(l, j)

                  if (i == j .and. phase == l) then
                     df(idx_1, idx_2) = df(idx_1, idx_2) + 1
                  end if

               end do
            end do
         end do

         ! wrt betas
         do j=1,np
            lb = (j-1)*nc + 1
            ub = j*nc
            do i=1,nc
               df(lb+i-1, np*nc + l) = &
                  sum(K(j, :) * dlnphi_dn_l(j, i, :)*dwdb(l, :) &
                  - dlnphi_dn_w(i, :)*dwdb(l, :))
            end do
         end do

         ! wrt T,p
         do i=1,nc
            lb = (l-1)*nc + i
            df(lb, nc*np+np+2) = P*(dlnphi_dp_l(l, i) - dlnphi_dp_w(i))
            df(lb, nc*np+np+3) = T*(dlnphi_dt_l(l, i) - dlnphi_dt_w(i))
         end do

         ! ====================================================================
         ! Derivatives of the sum of mole fractions
         ! --------------------------------------------------------------------

         ! wrt lnK
         do phase=1,np
            do j=1,nc
               lb = nc*np + phase
               ub = j + (l-1)*nc
               df(lb, ub) = df(lb, ub) + (dx_l_dlnK(phase, l, j) - dwdlnK(l, j))
            end do
         end do

         ! wrt beta
         do j=1,np
            lb = nc*np + j
            df(lb,np*nc+l) = sum(K(j, :) * dwdb(l, :) - dwdb(l, :))
         end do

         ! Derivatives of sum(beta)==1
         df(nc * np + np + 1, np*nc + l) = 1
      end do

      do j=1,np
         lb = nc*np + j
         df(lb,np*nc+np+1) = sum(K(j, :) * dwdbw(:) - dwdbw(:))
      end do

      do j=1,np
         lb = (j-1)*nc + 1
         ub = j*nc
         do i=1,nc
            df(lb+i-1, np*nc + np + 1) = &
               sum(K(j, :) * dlnphi_dn_l(j, i, :)*dwdbw(:) &
               - dlnphi_dn_w(i, :)*dwdbw(:))
         end do
      end do

      df(nc * np + np + 1, np*nc + np + 1) = 1

      df(nc * np + np + 2, ns1) = 1
      df(nc * np + np + 3, ns2) = 1
   end subroutine pt_F_NP

   real(pr) function min_tm_from(model, z, w0, P, T, w)
      !! # min_tm_from
      !! Local minimum of the modified tangent-plane distance \(tm\) of
      !! the phase `z`, reached from the trial composition `w0`.
      !!
      !! # Description
      !! Successive substitution on the trial-phase mole numbers,
      !! \(\ln W_i^{k+1} = d_i - \ln\phi_i(W^k)\), which decreases \(tm\)
      !! at every iteration (Michelsen and Mollerup, 2004, ch. 10). The
      !! \(tm\) of each iterate comes from the \(\ln\phi\) the iteration
      !! already needs: \(tm = 1 + \sum_i W_i (\ln W_i + \ln\phi_i - d_i
      !! - 1)\). The result is the lowest \(tm\) of the iterates, so it is
      !! never above the \(tm\) of `w0`.
      !!
      !! It stops when \(\ln W\) changes by less than `ss_tol`, after
      !! `ss_max_iters` iterations, or when \(|tm| <\) `tm_zero` for
      !! `zero_iters` iterations in a row. The last case is convergence to
      !! a stationary point with \(tm = 0\) (`z` itself or a phase in
      !! equilibrium with it), which successive substitution approaches
      !! slowly and which says the trial phase does not destabilize `z`.
      !!
      !! # References
      !! 1. M. L. Michelsen, J. M. Mollerup. Thermodynamic Models:
      !! Fundamentals and Computational Aspects, 2nd ed. Tie-Line
      !! Publications (2007).
      class(ArModel), intent(in) :: model !! Thermodynamic model.
      real(pr), intent(in) :: z(:) !! Composition of the tested phase.
      real(pr), intent(in) :: w0(:) !! Initial trial composition.
      real(pr), intent(in) :: P !! Pressure [bar].
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(out) :: w(:) !! Composition at the minimum found.

      integer, parameter :: ss_max_iters = 100
      !! Iteration limit. In the multiphase-paper workflow (5 fluids) the
      !! slowest trial phase that destabilizes `z` needs 57 iterations to
      !! reach \(tm < -10^{-3}\).
      real(pr), parameter :: ss_tol = 1e-8_pr !! Tolerance on \(\ln W\).
      real(pr), parameter :: tm_zero = 1e-5_pr
      !! \(|tm|\) below this counts as zero: 1% of the instability
      !! threshold (\(-10^{-3}\)) of [[create_generalized_isoz_line]].
      integer, parameter :: zero_iters = 3
      !! Iterations in a row with \(|tm| <\) `tm_zero` that end the
      !! search. Replaying the 3471 searches of the multiphase-paper
      !! workflow, this halves the iterations (64417 to 30124) and gives
      !! the same stable/unstable verdict in every search (2 in a row
      !! also does; capping at 10 iterations misses 18 instabilities).
      real(pr), parameter :: lnW_min = -700._pr
      !! Lower bound of \(\ln W_i\), avoids underflow to zero.

      real(pr) :: d(size(z))
      real(pr) :: lnphi(size(z))
      real(pr) :: lnW(size(z))
      real(pr) :: lnW_new(size(z))
      real(pr) :: W_it(size(z)) !! Trial mole numbers of the iterate.
      real(pr) :: tm_it !! \(tm\) of the iterate.
      real(pr) :: V
      integer :: it
      integer :: n_zero !! Iterations in a row with \(|tm| <\) `tm_zero`.

      call model%lnphi_pt(z, P=P, T=T, V=V, root_type="stable", lnPhi=lnphi)
      d = log(z) + lnphi

      lnW = log(max(w0, exp(lnW_min)))
      min_tm_from = huge(1._pr)
      w = w0
      n_zero = 0
      do it=1,ss_max_iters
         W_it = exp(lnW)
         call model%lnphi_pt(&
            W_it, P=P, T=T, V=V, root_type="stable", lnPhi=lnphi)
         tm_it = 1 + sum(W_it*(lnW + lnphi - d - 1))
         if (tm_it < min_tm_from) then
            min_tm_from = tm_it
            w = W_it/sum(W_it)
         end if

         if (abs(tm_it) < tm_zero) then
            n_zero = n_zero + 1
            if (n_zero >= zero_iters) exit
         else
            n_zero = 0
         end if

         lnW_new = max(d - lnphi, lnW_min)
         if (any(isnan(lnW_new))) exit
         if (maxval(abs(lnW_new - lnW)) < ss_tol) exit
         lnW = lnW_new
      end do
   end function min_tm_from

   subroutine solve_generalized_point( &
      model, z, np, kinds_x, kind_w, X, ns1, S1, ns2, S2, max_iters, F, dF, &
      iters &
      )
      !! # solve_generalized_point
      !!
      !! # Description
      !! Function to solve the multiphase flash problem.
      use yaeos__math, only: solve_system
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z(:) !! Mixture global composition.
      integer, intent(in) :: np !! Number of x phases.
      character(len=14), intent(in) :: kinds_x(np) !! Kind of the x phases.
      character(len=14), intent(in) :: kind_w !! Kind of the w phase.
      real(pr), intent(inout) :: X(:) !! Vector of variables.
      integer, intent(in) :: ns1 !! Number of first specification.
      real(pr), intent(in) :: S1 !! First specification value.
      integer, intent(in) :: ns2 !! Number of second specification.
      real(pr), intent(in) :: S2 !! Second specification value.
      integer, intent(in) :: max_iters !! Maximum number of iterations.
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated.
      real(pr), intent(out), dimension(size(X), size(X)) :: df !! Jacobian matrix.
      integer, intent(out) :: iters !! Number of iterations performed.

      real(pr), dimension(size(X)) :: dX !! Newton step vector.
      real(pr), parameter :: tol = 1e-9_pr !! Residual tolerance.
      real(pr), parameter :: step_tol = 1e-7_pr
      !! Full Newton step below which the iteration is at its round-off floor.
      real(pr), parameter :: loose_tol = 1e-6_pr
      !! Largest residual accepted at the round-off floor.

      integer :: nc !! Number of components
      integer :: iBetas(np+1) !! Index of the betas in the vector X
      integer :: i !! Loop/index variable.

      nc = size(z)
      iBetas = [(i, i=nc*np+1,nc*np+np+1)]

      do iters=1,max_iters
         call pt_F_NP(model, z, np, kinds_x, kind_w, X, ns1, S1, ns2, S2, F, df)
         if (maxval(abs(F)) < tol) exit

         dX = solve_system(df, -F)

         ! Round-off floor: a negligible full Newton step with small residuals
         ! is convergence. The test uses the undamped step of this iteration
         ! (a damped or not yet computed step says nothing about convergence).
         if (maxval(abs(dX)) < step_tol .and. maxval(abs(F)) < loose_tol) exit

         do while(maxval(abs(dX)) > 0.05)
            dX = dX/2
         end do

         ! do while(any(abs(X(iBetas) + dX(iBetas)) > 1))
         !    X(iBetas) = X(iBetas) / 2
         ! end do

         X = X + dX
      end do
   end subroutine solve_generalized_point
end module yaeos__equilibria_boundaries_generalized_isopleths
