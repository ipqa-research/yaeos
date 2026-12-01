module yaeos__equilibria_boundaries_phase_envelopes_mp_px
   !! # Multiphase pressure-composition envelopes
   !! Continue multiphase phase boundaries in pressure and feed composition at fixed temperature.
   !!
   !! # Description
   !! The module solves multiphase equilibrium residuals along a composition
   !! interpolation path and records phase states at converged points.
   !!
   !! # Examples
   !! ```fortran
   !! env = px_envelope(model, z0, zi, np, T, x_l0, w0, betas0, P0, alpha0, &
   !!                   ns0, dS0, beta_w)
   !! ```
   use yaeos__constants, only: pr, R
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__models_ar, only: ArModel
   use yaeos__math, only: solve_system
   use yaeos__equilibria_boundaries_auxiliar, only: get_z
   use yaeos__equilibria_boundaries_status, only: &
      envelope_running, envelope_critical, envelope_composition_limit, &
      envelope_max_pressure, envelope_max_points, envelope_not_converged, &
      envelope_step_rejected, envelope_stalled, envelope_user_stop

   implicit none

   private

   public :: PXEnvelMP
   public :: px_F_NP
   public :: px_envelope

   type :: PXEnvelMP
      !! # PXEnvelMP
      !! Multiphase pressure-composition envelope at fixed temperature.
      !!
      !! # Description
      !! Stores converged multiphase states and their feed interpolation
      !! coordinates, critical markers, and phase-kind labels.
      !!
      !! # Examples
      !! Access the converged states through `line%points`.
      type(MPPoint), allocatable :: points(:) !! Array of converged points.
      real(pr), allocatable :: alpha(:) !! Molar relation between two mixtures.
      real(pr), allocatable :: z0(:) !! Original mixture mole fractions.
      real(pr), allocatable :: zi(:) !! Other mixture mole fractions
      real(pr), allocatable :: Pc(:) !! Critical pressure [bar]
      real(pr), allocatable :: ac(:) !! Critical alphas.
      integer :: status
      !! Why the line ended, see [[yaeos__equilibria_boundaries_status]].
   contains
      procedure :: write => write_envelope_Px_MP
      procedure, nopass :: solve_point
      procedure, nopass :: get_values_from_X
   end type PXEnvelMP

   type :: MPPoint
      !! # MPPoint
      !! One converged multiphase state on a pressure-composition envelope.
      !!
      !! # Description
      !! Stores phase compositions and fractions, state conditions, and
      !! continuation metadata for a single point.
      !!
      !! # Examples
      !! Accessed as an element of `PXEnvelMP%points`.
      integer :: np !! Number of phases
      integer :: nc !! Number of components
      real(pr) :: beta_w !! Fraction of the reference (incipient) phase.
      real(pr), allocatable :: betas(:) !! Fractions of the main phases.
      real(pr) :: P !! Pressure [bar]
      real(pr) :: T !! Temperature [K]
      real(pr), allocatable :: x_l(:, :) !! Mole fractions of the main phases.
      real(pr), allocatable :: w(:) !! Mole fractions of the incipient phase.
      integer :: iters !! Number of iterations needed to converge the point.
      integer :: ns !! Number of the specified variable.
      character(len=14), allocatable :: kinds_x(:) !! Kinds of the main phases.
      character(len=14) :: kind_w !! Kind of the reference phase.
   end type MPPoint

contains
   type(PXEnvelMP) function px_envelope(&
      model, z0, zi, np, T, x_l0, w0, betas0, P0, alpha0, &
      ns0, dS0, beta_w, points, kinds_x, kind_w, &
      max_pressure, iterations, stop_conditions &
      )
      !! # `px_envelope`
      !! Calculation of a multiphase Px envelope.
      !!
      !! # Description
      !! Calculates a phase envelope at constant temperature with a
      !! predictor-corrector continuation method. From the last converged
      !! point the next one is predicted along the tangent \(dX/dS\) and
      !! corrected with Newton's method. A corrected point is accepted only if
      !!
      !! - the Newton iterations converged,
      !! - it lies close to the prediction (the distance between the
      !!   corrected and the predicted point is not larger than the predicted
      !!   step), so the corrector did not jump to another solution,
      !! - it is not the trivial solution (all \(\ln K_i^l = 0\)),
      !! - all the \(\ln K_i^l\) of a phase change sign only near a critical
      !!   point (small \(\ln K\) at both points), which rejects the mirrored
      !!   solution with the phases swapped.
      !!
      !! A rejected point is retried from the last converged point with half
      !! the step. Near a critical point the step in \(\ln K\) is limited to a
      !! fraction of \(\max|\ln K|\), so the line approaches it with
      !! converged points and can pass near-critical regions without crossing.
      !!
      !! When a critical point is crossed, it is interpolated between the two
      !! converged points and refined with [[critical_point]] at the
      !! line temperature. In binary systems the line ends exactly at the
      !! critical point, which is added as the last point (with
      !! \(\mathbf{x}^1 = \mathbf{w} = \mathbf{z}\)). In multicomponent
      !! systems it is recorded and the line continues with the phase kinds
      !! swapped.
      !!
      !! The step is also shortened so that the feed does not leave the
      !! composition range (all \(z_i \in [0, 1]\)); the line then ends
      !! exactly at its boundary.
      !!
      !! The reason why the line ended is stored in `status` (see
      !! [[yaeos__equilibria_boundaries_status]]).
      !!
      !! # Examples
      !! ```fortran
      !! sat = saturation_pressure(model, z, T, kind="bubble", P0=10._pr)
      !! x_l0(1, :) = z
      !! env = px_envelope(model, z0, zi, 1, T, x_l0, sat%y, [1._pr], &
      !!                   sat%P, alpha0, size(z0) + 3, 1e-3_pr, 0._pr, &
      !!                   kinds_x=["liquid"], kind_w="vapor")
      !! print *, envelope_status_name(env%status)
      !! ```
      use yaeos__auxiliar, only: optval
      use yaeos__math_continuation, only: continuation_stopper
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z0(:) !! Original fluid composition.
      real(pr), intent(in) :: zi(:) !! Other fluid compostion.
      integer, intent(in) :: np
      !! Number of phases, without including the reference phaes
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: x_l0(np, size(z0))
      !! Initial guess for composition of phases.
      real(pr), intent(in) :: w0(size(z0))
      !! Initial guess for composition of reference phase.
      real(pr), intent(in) :: betas0(np)
      !! Mole fractions of each phase. Excluding the reference phase.
      real(pr), intent(in) :: P0 !! Initial guess for pressure [bar]
      real(pr), intent(in) :: alpha0
      !! Initial guess for relation between two fluids \(\alpha\)
      integer, intent(in) :: ns0
      !! First specified variable.
      !!
      !! The first `nc*np` values correspond to
      !! the different \(\ln K_i^l\), which are sorted like
      !! \([\ln K_1^1, \ln K_2^1, \dots \ln K_1^2, \dots, ln K_{nc}^{np}]\).
      !!
      !! From `nc*np+1` to `nc*np + np`, the different \(\beta^l\) values.
      !!
      !! `nc*np+np+1` and `cp*np+np+2` are \(P\) and \(\alpha\),
      !! respectively.
      real(pr), intent(in) :: dS0
      !! First step to extrapolate for next point calculation. After that
      !! It will use an adaptive algorithm.
      real(pr), intent(in) :: beta_w
      !! Fraction of the reference (incipient) phase.
      integer, optional, intent(in) :: points
      !! Maximum number of points to calculate, defaults to 1000.
      character(len=14), optional, intent(in) :: kinds_x(np) !! Optional kind for each main phase.
      character(len=14), optional, intent(in) :: kind_w !! Optional kind of the reference phase.
      real(pr), optional, intent(in) :: max_pressure
      !! Optional pressure limit for continuation [bar], defaults to 5000.
      integer, optional, intent(in) :: iterations
      !! Maximum Newton iterations to correct each point, defaults to 100.
      procedure(continuation_stopper), optional :: stop_conditions
      !! Optional function evaluated before each step, with the last
      !! converged point, the specification and the tangent. If it returns
      !! true, the line ends with status `envelope_user_stop`.

      type(MPPoint), allocatable :: env_points(:)
      real(pr), allocatable :: alphas(:)

      real(pr) :: F(size(z0) * np + np + 2) !! Residuals at the last corrected point.
      real(pr) :: dF(size(z0) * np + np + 2, size(z0) * np + np + 2)
      !! Jacobian at the last corrected point.
      real(pr) :: dF_last(size(z0) * np + np + 2, size(z0) * np + np + 2)
      !! Jacobian at the last converged point.
      real(pr) :: dXdS(size(z0) * np + np + 2)
      !! Tangent at the last converged point, normalized to the specification.
      real(pr) :: X(size(z0) * np + np + 2) !! Corrected (current) point.
      real(pr) :: X_pred(size(z0) * np + np + 2) !! Predicted point.
      real(pr) :: X_last(size(z0) * np + np + 2) !! Last converged point.
      real(pr) :: X_prev(size(z0) * np + np + 2) !! Converged point before `X_last`.
      real(pr) :: Xs(size(z0) * np + np + 2) !! Copy of the last point for the user stop function.
      real(pr) :: dXdS_s(size(z0) * np + np + 2) !! Copy of the tangent for the user stop function.

      integer :: nc !! Number of components.
      integer :: nX !! Number of variables.
      integer :: ia !! Index of \(\alpha\).
      integer :: iP !! Index of \(\ln P\).

      integer :: its !! Newton iterations of the last corrected point.
      integer :: its_last !! Newton iterations of the last converged point.
      integer :: max_iterations !! Newton iterations limit per point.
      integer :: number_of_points !! Maximum number of points.
      integer :: i !! Point counter.
      integer :: attempt !! Step-halving attempt counter.
      integer :: crossed_phase !! Phase whose \(\ln K\) changed sign in the last step (0: none).
      integer :: ns !! Number of the specified variable
      integer :: ns_s !! Copy of `ns` for the user stop function.

      real(pr) :: dS !! Step size of the specification for the next point
      real(pr) :: S !! Specified value
      real(pr) :: S_s !! Copy of `S` for the user stop function.
      real(pr) :: dS_s !! Copy of `dS` for the user stop function.
      real(pr) :: Pmax !! Pressure limit [bar].
      real(pr) :: alpha_min !! Lowest \(\alpha\) that keeps the feed in the composition range.
      real(pr) :: alpha_max !! Highest \(\alpha\) that keeps the feed in the composition range.
      real(pr) :: alpha_bound !! Composition-range bound targeted by the current step.
      real(pr) :: alpha_next !! Predicted \(\alpha\) of the next point.

      logical :: converged !! The corrector converged.
      logical :: accepted !! The corrected point was accepted.
      logical :: to_bound !! The current step ends at a composition-range bound.

      character(len=14) :: x_kinds(np) !! Root kinds of the main phases.
      character(len=14) :: w_kind !! Root kind of the reference phase.

      integer, parameter :: max_halvings = 15
      !! Maximum step halvings before the line is ended.
      real(pr), parameter :: dS_min = 1e-10_pr
      !! Smallest step in the specified variable.
      real(pr), parameter :: near_critical_lnK = 0.05_pr
      !! Largest \(\max|\ln K|\) of a phase considered near a critical
      !! point: secant predictor, and limit at both sides of a crossing.

      nc = size(z0)
      nX = nc*np + np + 2
      ia = nX
      iP = nX - 1

      number_of_points = optval(points, 1000)
      max_iterations = optval(iterations, 100)
      Pmax = optval(max_pressure, 5000._pr)

      if (present(kinds_x) .and. present(kind_w)) then
         x_kinds = kinds_x
         w_kind = kind_w
      else
         x_kinds = "stable"
         w_kind = "stable"
      end if

      call composition_range(z0, zi, alpha_min, alpha_max)

      do i=1,np
         X((i-1)*nc + 1:i*nc) = log(x_l0(i, :)/w0)
      end do
      X(np*nc + 1:np*nc + np) = betas0
      X(iP) = log(P0)
      X(ia) = alpha0

      allocate(env_points(0), alphas(0), px_envelope%ac(0), px_envelope%Pc(0))
      px_envelope%status = envelope_running

      ! ========================================================================
      ! First point
      ! ------------------------------------------------------------------------
      ns = ns0
      S = X(ns)
      call solve_point(&
         model=model, z0=z0, zi=zi, np=np, T=T, beta_w=beta_w, &
         x_kinds=x_kinds, w_kind=w_kind, X=X, ns=ns, S=S, dXdS=dXdS, &
         F=F, dF=dF, iters=its, max_iterations=max(max_iterations, 1000), &
         converged=converged &
         )

      if (.not. converged .or. is_trivial(X)) then
         px_envelope%status = envelope_not_converged
      else if (exp(X(iP)) > Pmax) then
         px_envelope%status = envelope_max_pressure
      else
         call save_point(X, its)
         X_prev = X
         X_last = X
         its_last = its
         dF_last = dF
         dS = dS0
      end if

      ! ========================================================================
      ! Continuation
      ! ------------------------------------------------------------------------
      do i=2,number_of_points
         if (px_envelope%status /= envelope_running) exit

         ! Tangent, specification and step for the next point. Near a
         ! critical point the Jacobian is almost singular (the trivial
         ! solution branch crosses the line there) and its tangent is not
         ! reliable, so the secant through the last two points is used.
         if (i > 2 .and. near_critical(X_last)) then
            dXdS = X_last - X_prev
            ns = maxloc(abs(dXdS), dim=1)
            dS = dXdS(ns)
            dXdS = dXdS/dXdS(ns)
            call limit_step(its_last, nc, np, X_last, dXdS, ns, dS)
         else
            call update_specification(its_last, nc, np, X_last, dF_last, dXdS, ns, dS)
         end if

         ! Do not leave the composition range: end exactly at its bound.
         to_bound = .false.
         alpha_next = X_last(ia) + dXdS(ia)*dS
         if (alpha_next > alpha_max .or. alpha_next < alpha_min) then
            if (alpha_next > alpha_max) then
               alpha_bound = alpha_max
            else
               alpha_bound = alpha_min
            end if
            if (abs(X_last(ia) - alpha_bound) < dS_min .or. abs(dXdS(ia)) < epsilon(1._pr)) then
               px_envelope%status = envelope_composition_limit
               exit
            end if
            ns = ia
            dXdS = dXdS/dXdS(ia)
            dS = alpha_bound - X_last(ia)
            to_bound = .true.
         end if

         if (present(stop_conditions)) then
            Xs = X_last
            ns_s = ns
            S_s = X_last(ns)
            dS_s = dS
            dXdS_s = dXdS
            if (stop_conditions(Xs, ns_s, S_s, dS_s, dXdS_s, its_last)) then
               px_envelope%status = envelope_user_stop
               exit
            end if
         end if

         ! Predict, correct and accept or retry with half the step.
         accepted = .false.
         do attempt=0,max_halvings
            if (abs(dS) < dS_min) exit
            X_pred = X_last + dXdS*dS
            X = X_pred
            S = X(ns)
            call solve_point(&
               model=model, z0=z0, zi=zi, np=np, T=T, beta_w=beta_w, &
               x_kinds=x_kinds, w_kind=w_kind, X=X, ns=ns, S=S, dXdS=dXdS, &
               F=F, dF=dF, iters=its, max_iterations=max_iterations, &
               converged=converged &
               )
            if (converged) then
               accepted = acceptable_step(X_last, X_pred, X, crossed_phase)
            end if
            if (accepted) exit
            dS = dS/2
            to_bound = .false.
         end do

         if (.not. accepted) then
            if (abs(dS) < dS_min) then
               px_envelope%status = envelope_stalled
            else
               px_envelope%status = envelope_step_rejected
            end if
            exit
         end if

         if (crossed_phase > 0) then
            call handle_critical(crossed_phase)
            if (px_envelope%status /= envelope_running) exit

            ! The phase kinds were swapped: correct the point with them.
            X_pred = X
            S = X(ns)
            call solve_point(&
               model=model, z0=z0, zi=zi, np=np, T=T, beta_w=beta_w, &
               x_kinds=x_kinds, w_kind=w_kind, X=X, ns=ns, S=S, dXdS=dXdS, &
               F=F, dF=dF, iters=its, max_iterations=max_iterations, &
               converged=converged &
               )
            if (.not. converged .or. &
               maxval(abs(X - X_pred)) > max(maxval(abs(X_pred - X_last)), 1e-8_pr)) then
               px_envelope%status = envelope_step_rejected
               exit
            end if
         end if

         if (exp(X(iP)) > Pmax) then
            px_envelope%status = envelope_max_pressure
            exit
         end if

         call save_point(X, its)
         X_prev = X_last
         X_last = X
         its_last = its
         dF_last = dF

         if (to_bound) then
            px_envelope%status = envelope_composition_limit
            exit
         end if
      end do

      if (px_envelope%status == envelope_running) then
         px_envelope%status = envelope_max_points
      end if

      ! This moves the locally saved points to the output variable.
      call move_alloc(env_points, px_envelope%points)
      call move_alloc(alphas, px_envelope%alpha)

   contains

      logical function near_critical(Xt)
         !! True if the \(\ln K\) of some main phase are all small.
         real(pr), intent(in) :: Xt(:) !! Vector of variables.
         integer :: l !! Phase index.
         near_critical = .false.
         do l=1,np
            if (maxval(abs(Xt((l-1)*nc + 1:l*nc))) < near_critical_lnK) near_critical = .true.
         end do
      end function near_critical

      logical function is_trivial(Xt)
         !! True if the \(\ln K\) of some main phase are all (numerically)
         !! zero: the phase and the reference phase are the same.
         real(pr), intent(in) :: Xt(:) !! Vector of variables.
         integer :: l !! Phase index.
         is_trivial = .false.
         do l=1,np
            if (maxval(abs(Xt((l-1)*nc + 1:l*nc))) < 1e-6_pr) is_trivial = .true.
         end do
      end function is_trivial

      logical function acceptable_step(Xa, Xp, Xb, crossed) result(ok)
         !! Acceptance test of a corrected point.
         !!
         !! Rejects a corrected point `Xb` that is the trivial solution, that
         !! is farther from the prediction `Xp` than the predicted step from
         !! the last point `Xa`, or whose \(\ln K\) of a phase all changed sign
         !! away from a critical point (mirrored solution).
         real(pr), intent(in) :: Xa(:) !! Last converged point.
         real(pr), intent(in) :: Xp(:) !! Predicted point.
         real(pr), intent(in) :: Xb(:) !! Corrected point.
         integer, intent(out) :: crossed !! Phase that crossed a critical point (0: none).

         integer :: l !! Phase index.
         integer :: lb !! First index of the phase \(\ln K\).
         integer :: ub !! Last index of the phase \(\ln K\).

         crossed = 0
         ok = .false.

         if (is_trivial(Xb)) return
         if (maxval(abs(Xb - Xp)) > max(maxval(abs(Xp - Xa)), 1e-8_pr)) return

         do l=1,np
            lb = (l-1)*nc + 1
            ub = l*nc
            if (all(Xa(lb:ub) * Xb(lb:ub) < 0)) then
               if (maxval(abs(Xa(lb:ub))) > near_critical_lnK) return
               if (maxval(abs(Xb(lb:ub))) > near_critical_lnK) return
               crossed = l
            end if
         end do
         ok = .true.
      end function acceptable_step

      subroutine handle_critical(l)
         !! Locate the critical point crossed between `X_last` and `X` by
         !! phase `l`, refine it and either end the line (binary systems) or
         !! record it and swap the phase kinds.
         use yaeos__equilibria_critical, only: critical_point, spec_CP
         integer, intent(in) :: l !! Phase that crossed the critical point.

         type(EquilibriumState) :: cp
         type(MPPoint) :: point
         real(pr) :: Xc(nX) !! Interpolated critical point.
         real(pr) :: zc(nc) !! Critical composition.
         real(pr) :: x_lc(np, nc) !! Main-phase compositions at the critical point.
         real(pr) :: ac !! Critical \(\alpha\).
         real(pr) :: Pc !! Critical pressure [bar].
         real(pr) :: a_cp !! \(\alpha\) of the refined critical point.
         real(pr) :: dz(nc) !! \(z_i - z_0\) direction.
         character(len=14) :: kind_tmp !! Swap buffer for the phase kinds.
         logical :: verified !! The refined critical point agrees with the interpolation.
         integer :: j !! Phase index.

         Xc = interpolate_critical(X_last, X, l)
         ac = Xc(ia)
         Pc = exp(Xc(iP))

         ! Refine at the line temperature, starting from the interpolation.
         cp = critical_point(&
            model, z0, zi, spec=spec_CP%T, S=log(T), max_iters=200, &
            T0=T, a0=ac, P0=Pc)
         dz = zi - z0
         a_cp = dot_product(cp%x - z0, dz)/dot_product(dz, dz)
         verified = cp%iters < 200 &
            .and. abs(a_cp - ac) < 1e-2_pr &
            .and. abs(log(cp%P/Pc)) < 5e-2_pr
         if (verified) then
            ac = a_cp
            Pc = cp%P
         end if

         px_envelope%Pc = [px_envelope%Pc, Pc]
         px_envelope%ac = [px_envelope%ac, ac]

         if (nc == 2) then
            ! The binary line ends at the critical point, x = w = z.
            call get_z(ac, z0, zi, zc)
            do j=1,np
               x_lc(j, :) = zc
            end do
            point = MPPoint(&
               np=np, nc=nc, betas=Xc(np*nc + 1:np*nc + np), P=Pc, T=T, &
               x_l=x_lc, w=zc, beta_w=beta_w, iters=its, ns=ns, &
               kinds_x=x_kinds, kind_w=w_kind &
               )
            env_points = [env_points, point]
            alphas = [alphas, ac]
            px_envelope%status = envelope_critical
         else
            kind_tmp = w_kind
            w_kind = x_kinds(l)
            x_kinds(l) = kind_tmp
         end if
      end subroutine handle_critical

      function interpolate_critical(Xa, Xb, l) result(Xc)
         !! Point where the \(\ln K\) of phase `l` vanish between two
         !! converged points at both sides of a critical point.
         !!
         !! Uses the cubic Hermite interpolant between `Xa` and `Xb` with the
         !! tangents at both points, in terms of the specified variable, and
         !! finds by bisection where the \(\ln K\) that changed the most
         !! becomes zero.
         real(pr), intent(in) :: Xa(:) !! Converged point before the crossing.
         real(pr), intent(in) :: Xb(:) !! Converged point after the crossing.
         integer, intent(in) :: l !! Phase that crossed the critical point.
         real(pr) :: Xc(size(Xa)) !! Interpolated critical point.

         real(pr) :: ta(size(Xa)) !! Tangent at `Xa` times the step.
         real(pr) :: tb(size(Xa)) !! Tangent at `Xb` times the step.
         real(pr) :: dFdS(size(Xa)) !! Derivative of the residuals wrt the specification.
         real(pr) :: h !! Step in the specified variable.
         real(pr) :: t_lo !! Lower bisection bound.
         real(pr) :: t_hi !! Upper bisection bound.
         real(pr) :: t !! Interpolation parameter.
         real(pr) :: f_lo !! \(\ln K\) at `t_lo`.
         real(pr) :: f_t !! \(\ln K\) at `t`.
         integer :: k !! Index of the \(\ln K\) used to locate the crossing.
         integer :: it !! Bisection iteration.

         k = (l-1)*nc + maxloc(abs(Xb((l-1)*nc + 1:l*nc) - Xa((l-1)*nc + 1:l*nc)), dim=1)

         h = Xb(ns) - Xa(ns)
         ta = dXdS*h
         dFdS = 0
         dFdS(nX) = -1
         tb = solve_system(dF, -dFdS)
         tb = tb/tb(ns)*h

         t_lo = 0
         t_hi = 1
         f_lo = Xa(k)
         do it=1,60
            t = 0.5_pr*(t_lo + t_hi)
            Xc = hermite(t, Xa, ta, Xb, tb)
            f_t = Xc(k)
            if (f_t*f_lo > 0) then
               t_lo = t
               f_lo = f_t
            else
               t_hi = t
            end if
         end do
         Xc = hermite(0.5_pr*(t_lo + t_hi), Xa, ta, Xb, tb)

         ! The cubic can misbehave if the tangents are poor, fall back to
         ! linear interpolation outside the segment.
         if (any(isnan(Xc)) .or. Xc(ia) < min(Xa(ia), Xb(ia)) - abs(Xb(ia) - Xa(ia)) &
            .or. Xc(ia) > max(Xa(ia), Xb(ia)) + abs(Xb(ia) - Xa(ia))) then
            t = Xa(k)/(Xa(k) - Xb(k))
            Xc = Xa + t*(Xb - Xa)
         end if
      end function interpolate_critical

      function hermite(s, Xa, ta, Xb, tb) result(Xh)
         !! Cubic Hermite interpolant at parameter `s` in [0, 1].
         real(pr), intent(in) :: s !! Interpolation parameter.
         real(pr), intent(in) :: Xa(:) !! Value at `s = 0`.
         real(pr), intent(in) :: ta(:) !! Derivative wrt `s` at `s = 0`.
         real(pr), intent(in) :: Xb(:) !! Value at `s = 1`.
         real(pr), intent(in) :: tb(:) !! Derivative wrt `s` at `s = 1`.
         real(pr) :: Xh(size(Xa)) !! Interpolated vector.
         Xh = (2*s**3 - 3*s**2 + 1)*Xa + (s**3 - 2*s**2 + s)*ta &
            + (-2*s**3 + 3*s**2)*Xb + (s**3 - s**2)*tb
      end function hermite

      subroutine save_point(Xp, iters)
         !! Append a converged point to the line.
         real(pr), intent(in) :: Xp(:) !! Converged vector of variables.
         integer, intent(in) :: iters !! Newton iterations used.
         type(MPPoint) :: point
         real(pr) :: x_l(np, nc) !! Main-phase compositions.
         real(pr) :: w(nc) !! Reference-phase composition.
         real(pr) :: betas(np) !! Main-phase fractions.
         real(pr) :: P !! Pressure [bar].
         real(pr) :: alpha !! \(\alpha\).

         call get_values_from_X(Xp, np, z0, zi, beta_w, x_l, w, betas, P, alpha)
         point = MPPoint(&
            np=np, nc=nc, betas=betas, P=P, T=T, x_l=x_l, w=w, beta_w=beta_w, &
            iters=iters, ns=ns, kinds_x=x_kinds, kind_w=w_kind &
            )
         env_points = [env_points, point]
         alphas = [alphas, alpha]
      end subroutine save_point
   end function px_envelope

   subroutine composition_range(z0, zi, alpha_min, alpha_max)
      !! # composition_range
      !! Range of \(\alpha\) that keeps \(z = \alpha z_i + (1-\alpha) z_0\)
      !! within \([0, 1]\) for every component.
      real(pr), intent(in) :: z0(:) !! First mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      real(pr), intent(out) :: alpha_min !! Lowest feasible \(\alpha\).
      real(pr), intent(out) :: alpha_max !! Highest feasible \(\alpha\).

      real(pr) :: d !! \(z_{i,j} - z_{0,j}\).
      real(pr) :: a_zero !! \(\alpha\) where \(z_j = 0\).
      real(pr) :: a_one !! \(\alpha\) where \(z_j = 1\).
      integer :: j !! Component index.

      alpha_min = -huge(1._pr)
      alpha_max = huge(1._pr)
      do j=1,size(z0)
         d = zi(j) - z0(j)
         if (abs(d) < epsilon(1._pr)) cycle
         a_zero = -z0(j)/d
         a_one = (1 - z0(j))/d
         alpha_min = max(alpha_min, min(a_zero, a_one))
         alpha_max = min(alpha_max, max(a_zero, a_one))
      end do
   end subroutine composition_range

   subroutine px_F_NP(model, z0, zi, np, T, beta_w, x_kinds, w_kind, X, ns, S, F, dF)
      !! # `px_F_NP`
      !! System of equations to solve a multiphase-point at constant
      !! temperature.
      !!
      !! # Description
      !! A multiphase equilibria point between `np+1` phases and `nc`
      !! components, where the `np+1` phase is a phase taken as reference for
      !! the calculation of equilibria rations
      !! \(K_i^l = \frac{\mathbf{x}_i^l}{\mathbf{w}_i}\),
      !! can be defined by the system of equations:
      !!
      !! \[
      !! \begin{bmatrix}
      !! \ln K_i^{l} + \ln \phi_i^{l}(\mathbf{x}^l, P, T) - \ln \phi_i^{l}(\mathbf{w}, P, T) \\
      !! \sum_i{\mathbf{x}^l_i - \mathbf{w}_i}
      !! \sum^l{\beta^l} + \beta^{np+1} - 1
      !! \end{bmatrix}
      !! \]
      ! ------------------------------------------------------------------------
      use iso_fortran_env, only: error_unit
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z0(:) !! First mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(in) :: beta_w !! Fraction of the reference (incipient) phase.
      real(pr), intent(in)  :: X(:) !! Vector of variables.
      integer, intent(in)  :: ns !! Number of specification.
      character(len=14), intent(in) :: x_kinds(np) !! Volume-root kind of each main phase (e.g. `"liquid"`, `"vapor"`, `"stable"`).
      character(len=14), intent(in) :: w_kind !! Volume-root kind of the reference (incipient) phase.
      real(pr), intent(in)  :: S !! Specification value.
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated.
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix.

      ! X variables
      real(pr) :: K(np, size(z0))
      real(pr) :: P
      real(pr) :: betas(np) !! Phase fractions for the main phases.

      real(pr) :: z(size(z0)) !! Feed or overall composition.
      real(pr) :: alpha
      real(pr) :: dzda(size(z0))

      ! Main phases variables
      real(pr) :: moles(size(z0))

      real(pr) :: Vl(np)
      real(pr), dimension(np, size(z0)) :: x_l
      real(pr), dimension(np, size(z0)) :: lnphi_l
      real(pr), dimension(np, size(z0)) :: dlnphi_dt_l
      real(pr), dimension(np, size(z0)) :: dlnphi_dp_l
      real(pr), dimension(np, size(z0), size(z0)) :: dlnphi_dn_l

      real(pr) :: lnphi(size(z0))
      real(pr) :: dlnphi_dt(size(z0))
      real(pr) :: dlnphi_dp(size(z0))
      real(pr), dimension(size(z0), size(z0)) :: dlnphi_dn

      ! Incipient phase variables
      real(pr) :: Vw
      real(pr), dimension(size(z0)) :: w
      real(pr), dimension(size(z0)) :: lnphi_w
      real(pr), dimension(size(z0)) :: dlnphi_dt_w
      real(pr), dimension(size(z0)) :: dlnphi_dp_w
      real(pr), dimension(size(z0), size(z0)) :: dlnphi_dn_w
      real(pr) :: dwda(size(z0))

      ! Derivatives of w wrt beta and K
      real(pr) :: dwdb(np, size(z0))
      real(pr) :: dwdlnK(np, size(z0))

      real(pr) :: denom(size(z0))
      real(pr) :: denomdlnK(np, size(z0), size(z0))


      real(pr) :: dx_l_dlnK(np, np, size(z0))

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      integer :: l !! Loop index `l`.
      integer :: phase
      integer :: nc !! Number of components.
      integer :: lb
      integer :: ub
      integer :: idx_1
      integer :: idx_2

      nc = size(z0)


      ! ========================================================================
      ! Extract variables from the vector X
      ! ------------------------------------------------------------------------
      P = exp(X(np*nc + np + 1))
      alpha = X(np*nc + np + 2)
      do l=1,np
         lb = (l-1)*nc + 1
         ub = l*nc
         K(l, :) = exp(X(lb:ub))
      end do
      betas = X(np*nc + 1:np*nc + np)

      call get_z(alpha, z0, zi, z, dzda)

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
         w, P, T, V=Vw, root_type=w_kind, lnphip=lnphi_w, &
         dlnphidp=dlnphi_dp_w, dlnphidt=dlnphi_dt_w, dlnphidn=dlnphi_dn_w &
         )

      do l=1,np
         x_l(l, :) = K(l, :)*w
         call model%lnphi_pt(&
            x_l(l, :), P, T, V=Vl(l), root_type=x_kinds(l), lnphip=lnphi, &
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
      F(nc * np + np + 2) = X(ns) - S
      ! ========================================================================
      ! Derivatives and Jacobian Matrix of the whole system
      ! ------------------------------------------------------------------------
      df = 0
      dwdlnK = 0
      dwda = dzda/denom

      do l=1,np
         ! Save the derivatives of w wrt beta and K of the incipient phase
         dwdb(l, :) = -z * K(l, :)/denom**2
         dwdlnK(l, :) = -K(l, :) * betas(l)*z/denom**2
      end do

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
         ! disofug wrt P, alpha
         do i=1,nc
            lb = (l-1)*nc + i
            df(lb, nc*np+np+1) = P*(dlnphi_dp_l(l, i) - dlnphi_dp_w(i))
            df(lb, nc*np+np+2) = sum(&
               dwda * K(l, :) * dlnphi_dn_l(l, i, :) - dwda*dlnphi_dn_w(i, :) &
               )
         end do

         ! Derivatives of the sum of mole fractions

         ! wrt lnK
         do phase=1,np
            do j=1,nc
               lb = nc*np + phase
               ub = j + (l-1)*nc
               df(lb, ub) = df(lb, ub) + (dx_l_dlnK(phase, l, j) - dwdlnK(l, j))
            end do
         end do

         ! wrt beta, alpha
         do j=1,np
            lb = nc*np + j
            df(lb,np*nc+l) = sum(K(j, :) * dwdb(l, :) - dwdb(l, :))
         end do
         df(nc*np+l, nc*np+np+2) = sum(K(l, :) * dwda - dwda)

         ! Derivatives of sum(beta) + beta_w == 1
         df(nc * np + np + 1, np*nc + l) = 1
      end do



      df(nc * np + np + 2, ns) = 1
   end subroutine px_F_NP

   subroutine solve_point(&
      model, z0, zi, np, T, beta_w, x_kinds, w_kind, X, ns, S, dXdS, &
      F, dF, iters, max_iterations, converged &
      )
      !! # `solve_point`
      !! Solve the system of equations for a multiphase point.
      !!
      !! # Description
      !! Solves the point of a multiphase system using the Newton-Raphson
      !! method. The system of equations is defined in [[px_F_NP(procedure)]].
      !! Each Newton step is damped so that no \(\ln K\) changes by more than
      !! 1, \(\ln P\) by more than 0.2 and \(\alpha\) does not take the feed
      !! out of the composition range.
      use yaeos__math, only: solve_system
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z0(:) !! First mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      integer, intent(in) :: np !! Number of main phases
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: beta_w !! Fraction of the reference (incipient) phase
      character(len=14), intent(in) :: x_kinds(np) !! Volume-root kind of each main phase (e.g. `"liquid"`, `"vapor"`, `"stable"`).
      character(len=14), intent(in) :: w_kind !! Volume-root kind of the reference (incipient) phase.
      real(pr), intent(in out)  :: X(:) !! Vector of variables
      integer, intent(in)  :: ns !! Number of specification
      real(pr), intent(in)  :: S !! Specification value
      real(pr), intent(in) :: dXdS(size(X))
      !! Sensitivity of the variables wrt the specification (unused)
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix
      integer, intent(out) :: iters
      !! Number of iterations needed to converge the point
      integer, intent(in) :: max_iterations
      !! Maximum number of iterations to solve the point
      logical, optional, intent(out) :: converged
      !! True if the residuals are below the tolerance.

      real(pr), parameter :: tol = 1e-9_pr !! Residual tolerance.

      integer :: ia !! Index of \(\alpha\).
      integer :: iP !! Index of \(\ln P\).
      integer :: nc !! Number of components.

      real(pr) :: dX(size(X)) !! Newton step.
      real(pr) :: damping !! Step reduction factor.
      real(pr) :: alpha_min !! Lowest feasible \(\alpha\).
      real(pr) :: alpha_max !! Highest feasible \(\alpha\).
      real(pr) :: alpha_new !! \(\alpha\) after the Newton step.
      logical :: is_converged !! Convergence flag.

      nc = size(z0)
      iP = np*nc + np + 1
      ia = np*nc + np + 2

      call composition_range(z0, zi, alpha_min, alpha_max)

      F = 1
      dX = 0
      is_converged = .false.

      do iters=1,max_iterations
         call px_F_NP(&
            model=model, z0=z0, zi=zi, np=np, T=T, beta_w=beta_w, &
            x_kinds=x_kinds, w_kind=w_kind, &
            X=X, ns=ns, S=S, F=F, dF=dF)

         if (any(isnan(F))) then
            X = X - 0.9_pr * dX
            dX = 0.1_pr * dX
            cycle
         end if

         if (maxval(abs(F)) < tol) then
            is_converged = .true.
            exit
         end if

         dX = solve_system(dF, -F)
         if (any(isnan(dX))) exit

         damping = 1
         if (maxval(abs(dX(:np*nc))) > 1) damping = min(damping, 1/maxval(abs(dX(:np*nc))))
         if (abs(dX(iP)) > 0.2_pr) damping = min(damping, 0.2_pr/abs(dX(iP)))
         dX = damping * dX

         alpha_new = X(ia) + dX(ia)
         if (alpha_new > alpha_max .and. dX(ia) > 0) then
            dX = dX * max(0._pr, alpha_max - X(ia))/dX(ia)
         else if (alpha_new < alpha_min .and. dX(ia) < 0) then
            dX = dX * max(0._pr, alpha_min - X(ia))/dX(ia)
         end if

         X = X + dX
      end do

      iters = min(iters, max_iterations)
      if (present(converged)) converged = is_converged
   end subroutine solve_point

   subroutine update_specification(its, nc, np, X, dF, dXdS, ns, dS)
      !! # update_specification
      !! Change the specified variable and the step for the next point.
      !!
      !! # Description
      !! Using the Jacobian at a converged point, the sensitivity of the
      !! variables with respect to the specification is obtained by solving
      !!
      !! \[
      !! J \frac{dX}{dS} + \frac{dF}{dS} = 0
      !! \]
      !!
      !! The variable with the largest sensitivity becomes the new
      !! specification, and the step is converted to its units. The step is
      !! then scaled by the number of Newton iterations of the last point
      !! (aiming at four), and limited so that, in one step:
      !!
      !! - no \(\ln K\) changes by more than 0.1,
      !! - \(\ln P\) changes by at most 0.1 and \(\alpha\) by at most 0.05,
      !! - near a critical point no \(\ln K\) of a phase changes by more than
      !!   a quarter of its current \(\max|\ln K|\) (plus \(2 \times 10^{-3}\)),
      !!   so the critical point is approached with converged points,
      !! - a specified \(\ln K\) that would land next to zero jumps to its
      !!   mirrored value on the other side of the critical point.
      integer, intent(in) :: its
      !! Iterations to solve the current point.
      integer, intent(in) :: nc
      !! Number of components in the mixture.
      integer, intent(in) :: np
      !! Number of main phases.
      real(pr), intent(in out) :: X(:)
      !! Vector of variables.
      real(pr), intent(in out) :: dF(:, :)
      !! Jacobian matrix.
      real(pr), intent(in out) :: dXdS(:)
      !! Sensitivity of the variables wrt the specification.
      integer, intent(in out) :: ns
      !! Number of the specified variable.
      real(pr), intent(in out) :: dS
      !! Step size of the specification for the next point.

      real(pr) :: dFdS(size(X))
      !! Sensitivity of the functions wrt the specification.

      dFdS = 0
      dFdS(size(X)) = -1

      dXdS = solve_system(dF, -dFdS)

      ns = maxloc(abs(dXdS), dim=1)
      dS = dXdS(ns) * dS
      dXdS = dXdS/dXdS(ns)

      call limit_step(its, nc, np, X, dXdS, ns, dS)
   end subroutine update_specification

   subroutine limit_step(its, nc, np, X, dXdS, ns, dS)
      !! # limit_step
      !! Adapt and limit the continuation step.
      !!
      !! # Description
      !! Scales the step by the number of Newton iterations of the last
      !! point (aiming at four, by a factor between 0.5 and 2) and limits it
      !! as described in [[update_specification]].
      integer, intent(in) :: its !! Iterations to solve the last point.
      integer, intent(in) :: nc !! Number of components in the mixture.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: X(:) !! Vector of variables at the last point.
      real(pr), intent(in) :: dXdS(:) !! Tangent, normalized to the specification.
      integer, intent(in) :: ns !! Number of the specified variable.
      real(pr), intent(in out) :: dS !! Step size of the specification.

      real(pr), parameter :: max_dlnK = 0.1_pr !! Largest \(\ln K\) change per step.
      real(pr), parameter :: max_dlnP = 0.1_pr !! Largest \(\ln P\) change per step.
      real(pr), parameter :: max_dalpha = 0.05_pr !! Largest \(\alpha\) change per step.
      real(pr), parameter :: critical_fraction = 0.25_pr
      !! Largest \(\ln K\) change per step relative to \(\max|\ln K|\).
      real(pr), parameter :: critical_floor = 2e-3_pr
      !! Smallest allowed \(\ln K\) change near a critical point.

      real(pr) :: limit !! Largest allowed change of the phase \(\ln K\).
      real(pr) :: change !! Largest predicted change of the phase \(\ln K\).
      integer :: l !! Phase index.
      integer :: ia !! Index of the \(\alpha\) variable
      integer :: iP !! Index of the \(\ln P\) variable
      integer :: lb !! Lower bound of each phase
      integer :: ub !! Upper bound of each phase

      iP = nc*np + np + 1
      ia = nc*np + np + 2

      dS = dS * min(2._pr, max(0.5_pr, 4._pr/real(max(its, 1), pr)))

      do l=1,np
         lb = (l-1)*nc + 1
         ub = l*nc
         change = maxval(abs(dXdS(lb:ub)*dS))
         limit = min(max_dlnK, critical_fraction*maxval(abs(X(lb:ub))) + critical_floor)
         if (change > limit) dS = dS * limit/change
      end do

      if (abs(dXdS(iP)*dS) > max_dlnP) dS = dS * max_dlnP/abs(dXdS(iP)*dS)
      if (abs(dXdS(ia)*dS) > max_dalpha) dS = dS * max_dalpha/abs(dXdS(ia)*dS)

      ! A specified lnK that would land next to zero is moved to the mirrored
      ! value instead: there the corrector converges to near-trivial points
      ! away from the line, while the other side of the critical point is as
      ! well conditioned as this one.
      if (ns <= nc*np) then
         if (X(ns)*dS < 0 .and. abs(X(ns)) < 2*critical_floor &
            .and. abs(X(ns) + dS) < 0.5_pr*abs(X(ns))) then
            dS = -2*X(ns)
         end if
      end if
   end subroutine limit_step

   subroutine get_values_from_X(X, np, z0, zi, beta_w, x_l, w, betas, P, alpha)
      !! # get_values_from_X
      !! Extract the values of the variables from the vector X.
      !!
      real(pr), intent(in) :: X(:) !! Vector of variables.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: z0(:) !! Initial mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      real(pr), intent(in) :: beta_w !! Reference phase beta.
      real(pr), intent(out) :: x_l(np, size(z0)) !! Mole fractions of the main phases.
      real(pr), intent(out) :: w(size(z0)) !! Mole fractions of the incipient phase.
      real(pr), intent(out) :: betas(np) !! Fractions of the main phases.
      real(pr), intent(out) :: P !! Pressure [bar].
      real(pr), intent(out) :: alpha !! \(\alpha\).

      real(pr) :: z(size(z0)) !! Feed or overall composition.
      real(pr) :: K(np, size(z0))

      integer :: nc !! Number of components.
      integer :: i !! Loop index.
      integer :: l !! Phase index.
      integer :: lb !! Lower bound of each phase.
      integer :: ub !! Upper bound of each phase.

      nc = size(z0)

      ! ========================================================================
      ! Extract variables from the vector X
      ! ------------------------------------------------------------------------
      alpha = X(np*nc + np + 2)
      call get_z(alpha, z0, zi, z)
      P = exp(X(np*nc + np + 1))
      do l=1,np
         lb = (l-1)*nc + 1
         ub = l*nc
         K(l, :) = exp(X(lb:ub))
      end do
      betas = X(np*nc + 1:np*nc + np)

      w = z/(matmul(betas, K) + beta_w)

      do l=1,np
         x_l(l, :) = K(l, :) * w
      end do
   end subroutine get_values_from_X

   subroutine write_envelope_PX_MP(env, unit)
      !! # write_envelope_PX_MP
      !! Write a multiphase PX envelope in the tabular format used by plotting tools.
      class(PXEnvelMP), intent(in) :: env !! Envelope result to serialize.
      integer, intent(in) :: unit !! Output unit number.

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      integer :: np !! Number of phases.
      integer :: nc !! Number of components.
      real(pr) :: P
      real(pr) :: T
      real(pr) :: alpha
      real(pr), allocatable :: betas(:) !! Phase fractions for the main phases.
      real(pr), allocatable :: w(:) !! Reference/trial phase composition.
      real(pr), allocatable :: x_l(:, :) !! Main-phase compositions.

      np = size(env%points)
      nc = size(env%points(1)%w)

      do i=1,np
         alpha = env%alpha(i)
         P = env%points(i)%P
         T = env%points(i)%T
         betas = env%points(i)%betas
         w = env%points(i)%w
         x_l = env%points(i)%x_l
         write(unit, "(*(E15.5,2x))") alpha, P, T, betas, w, (x_l(j, :), j=1, size(x_l,dim=1))
      end do
   end subroutine write_envelope_PX_MP
end module yaeos__equilibria_boundaries_phase_envelopes_mp_px
