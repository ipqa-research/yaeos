module yaeos__equilibria_boundaries_mp_continuation
   !! # Multiphase phase-boundary continuation
   !! Shared residuals, point solver and continuation driver for the
   !! multiphase PT, Px and Tx envelopes.
   !!
   !! # Description
   !! The multiphase envelopes solve the same system of equations: for
   !! \(np\) main phases \(\mathbf{x}^l\) and a reference (incipient) phase
   !! \(\mathbf{w}\), with \(K_i^l = x_i^l/w_i\),
   !!
   !! \[
   !! \begin{aligned}
   !! \ln K_i^l + \ln \hat\phi_i(\mathbf{x}^l, P, T) - \ln \hat\phi_i(\mathbf{w}, P, T) &= 0 \\
   !! \sum_i (x_i^l - w_i) &= 0 \\
   !! \sum_l \beta^l + \beta^w - 1 &= 0
   !! \end{aligned}
   !! \]
   !!
   !! with \(w_i = z_i / (\sum_l \beta^l K_i^l + \beta^w)\), closed with one
   !! specification. The vector of variables is
   !! \(X = [\ln K_i^l, \beta^l, X_{n-1}, X_n]\), where the last two variables
   !! depend on the envelope: \([\ln P, \ln T]\) (PT), \([\ln P, \alpha]\) (Px)
   !! or \([\ln T, \alpha]\) (Tx), with \(z = \alpha z_i + (1-\alpha) z_0\).
   !!
   !! This module provides:
   !!
   !! - [[mp_residual_core]]: the residuals and their derivatives with respect
   !!   to \(\ln K\), \(\beta\), \(\ln P\), \(\ln T\) and \(\alpha\). Each
   !!   envelope picks the columns of its own variables.
   !! - [[mp_solve_point]]: a damped Newton corrector for a linear
   !!   specification \(g \cdot X = S\).
   !! - [[mp_trace]]: the predictor-corrector continuation driver. It accepts
   !!   a corrected point only if it converged, lies close to the prediction,
   !!   is not the trivial solution and does not swap the phases away from a
   !!   critical point; rejected steps are halved. Near a critical point it
   !!   specifies \(\ln K_i^l - \ln K_j^l\) (largest minus smallest) with
   !!   fixed steps and jumps over the region where it vanishes, falling back
   !!   to the tangent specification when that fails (e.g. a near-critical
   !!   neck that does not cross). Crossed critical points are interpolated
   !!   and handed to the envelope. It reports why the line ended (see
   !!   [[yaeos__equilibria_boundaries_status]]).
   !!
   !! The envelope-specific parts (residual assembly, saving points, stop
   !! conditions, critical point refinement) are passed to the driver as
   !! procedures, usually internal procedures of the envelope function.
   !!
   !! # Examples
   !! See [[px_envelope]], [[tx_envelope]] and [[pt_envelope]].
   use yaeos__constants, only: pr
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__math, only: solve_system
   use yaeos__math_continuation, only: continuation_stopper
   use yaeos__equilibria_boundaries_auxiliar, only: near_critical
   use yaeos__equilibria_boundaries_status, only: &
      envelope_running, envelope_critical, envelope_composition_limit, &
      envelope_max_points, envelope_not_converged, envelope_step_rejected, &
      envelope_stalled, envelope_user_stop, envelope_discontinuity
   implicit none

   private

   public :: MPPoint
   public :: mp_append_point
   public :: mp_residual_core
   public :: mp_phases_from_X
   public :: mp_solve_point
   public :: mp_trace
   public :: mp_residual
   public :: mp_save
   public :: mp_check
   public :: mp_critical
   public :: mp_reseed
   public :: mp_wilson_seed
   public :: mp_two_phase_seed
   public :: mp_two_phase_states
   public :: mp_two_phase_stop_args

   type :: MPPoint
      !! # MPPoint
      !! One converged multiphase state on a phase boundary.
      !!
      !! # Description
      !! Stores the phase compositions and fractions, the state conditions
      !! and the continuation information of a single point.
      !!
      !! # Examples
      !! Accessed as an element of the `points` of the multiphase envelopes.
      integer :: np !! Number of main phases.
      integer :: nc !! Number of components.
      real(pr) :: beta_w !! Fraction of the reference (incipient) phase.
      real(pr), allocatable :: betas(:) !! Fractions of the main phases.
      real(pr) :: P !! Pressure [bar]
      real(pr) :: T !! Temperature [K]
      real(pr), allocatable :: x_l(:, :) !! Mole fractions of the main phases.
      real(pr), allocatable :: w(:) !! Mole fractions of the reference phase.
      character(len=14), allocatable :: kinds_x(:) !! Root kinds of the main phases.
      character(len=14) :: kind_w !! Root kind of the reference phase.
      integer :: iters = 0 !! Newton iterations needed to converge the point.
      integer :: ns = 0
      !! Specified variable. Negative values `-l` mean that
      !! \(\ln K_i^l - \ln K_j^l\) of phase `l` was specified (near critical).
      real(pr) :: S = 0 !! Specified value.
      real(pr) :: dS = 0 !! Step in the specification that led to this point.
   end type MPPoint

   abstract interface
      subroutine mp_residual(X, F, dF)
         !! Residuals of the phase equilibrium equations (without the
         !! specification) and their Jacobian.
         import pr
         real(pr), intent(in) :: X(:) !! Vector of variables.
         real(pr), intent(out) :: F(:) !! Residuals, size `size(X) - 1`.
         real(pr), intent(out) :: dF(:, :) !! Jacobian, shape `(size(X) - 1, size(X))`.
      end subroutine mp_residual

      subroutine mp_save(X, iters, ns, S, dS)
         !! Store an accepted point.
         import pr
         real(pr), intent(in) :: X(:) !! Vector of variables.
         integer, intent(in) :: iters !! Newton iterations used.
         integer, intent(in) :: ns !! Specified variable (`-l` near critical).
         real(pr), intent(in) :: S !! Specified value.
         real(pr), intent(in) :: dS !! Step that led to the point.
      end subroutine mp_save

      integer function mp_check(X_last, X)
         !! Envelope-specific end conditions for an accepted point. Returns
         !! `envelope_running` to continue, or the status that ends the line.
         !! The point that meets the condition is kept as the last point only
         !! with `keep_end_point` in [[mp_trace]]. For the first point of the
         !! line a stop status leaves the envelope empty.
         import pr
         real(pr), intent(in) :: X_last(:) !! Last saved point.
         real(pr), intent(in) :: X(:) !! Accepted point.
      end function mp_check

      subroutine mp_reseed(X)
         !! Replace the initial guess when the first point fails.
         import pr
         real(pr), intent(in out) :: X(:) !! Initial guess.
      end subroutine mp_reseed

      subroutine mp_critical(l, Xc, end_line)
         !! A critical point between main phase `l` and the reference phase
         !! was crossed. The envelope records it (refining it if it can) and
         !! swaps the root kinds of the two phases, or ends the line.
         import pr
         integer, intent(in) :: l !! Main phase that crossed the critical point.
         real(pr), intent(in) :: Xc(:) !! Interpolated critical point.
         logical, intent(out) :: end_line !! True to end the line at the critical point.
      end subroutine mp_critical
   end interface


contains
   subroutine mp_append_point(points, n, point)
      !! # mp_append_point
      !! Store `point` after the first `n` used entries of `points`.
      !!
      !! # Description
      !! The capacity doubles when `points` is full, so storing a line of
      !! \(m\) points copies \(O(m)\) points instead of the \(O(m^2)\) of
      !! appending with `points = [points, point]`. The caller trims the
      !! array to `points(:n)` when the line ends.
      type(MPPoint), allocatable, intent(in out) :: points(:)
      !! Stored points; only `points(:n)` are used.
      integer, intent(in out) :: n !! Number of used entries.
      type(MPPoint), intent(in) :: point !! Point to store.

      integer, parameter :: min_capacity = 16 !! First allocation.
      type(MPPoint), allocatable :: grown(:) !! Larger copy of `points`.

      if (.not. allocated(points)) allocate(points(0))
      if (n == size(points)) then
         allocate(grown(max(min_capacity, 2*size(points))))
         grown(:n) = points(:n)
         call move_alloc(grown, points)
      end if
      n = n + 1
      points(n) = point
   end subroutine mp_append_point


   subroutine mp_residual_core(&
      model, z, dzda, np, P, T, beta_w, kinds_x, kind_w, lnK, betas, &
      F, dF_dKb, dF_dlnP, dF_dlnT, dF_dalpha, Vl, Vw &
      )
      !! # mp_residual_core
      !! Multiphase equilibrium residuals and their derivatives.
      !!
      !! # Description
      !! Evaluates the isofugacity, mole fraction sum and phase fraction
      !! equations (see the module description) at given \(\ln K\), \(\beta\),
      !! \(P\), \(T\) and feed \(z\), and their derivatives with respect to
      !! \(\ln K\) and \(\beta\) (`dF_dKb`, in the order of \(X\)), \(\ln P\),
      !! \(\ln T\), and the feed interpolation parameter \(\alpha\) (through
      !! `dzda`; pass zeros for a fixed feed).
      class(ArModel), intent(in) :: model !! Thermodynamic model.
      real(pr), intent(in) :: z(:) !! Feed composition.
      real(pr), intent(in) :: dzda(:) !! \(dz/d\alpha\).
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: P !! Pressure [bar].
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(in) :: beta_w !! Fraction of the reference phase.
      character(len=14), intent(in) :: kinds_x(np) !! Root kinds of the main phases.
      character(len=14), intent(in) :: kind_w !! Root kind of the reference phase.
      real(pr), intent(in) :: lnK(np, size(z)) !! \(\ln K_i^l\).
      real(pr), intent(in) :: betas(np) !! Fractions of the main phases.
      real(pr), intent(out) :: F(size(z)*np + np + 1) !! Residuals.
      real(pr), intent(out) :: dF_dKb(size(z)*np + np + 1, size(z)*np + np)
      !! Derivatives with respect to \([\ln K_i^l, \beta^l]\).
      real(pr), intent(out) :: dF_dlnP(size(z)*np + np + 1) !! Derivatives with respect to \(\ln P\).
      real(pr), intent(out) :: dF_dlnT(size(z)*np + np + 1) !! Derivatives with respect to \(\ln T\).
      real(pr), intent(out) :: dF_dalpha(size(z)*np + np + 1) !! Derivatives with respect to \(\alpha\).
      real(pr), intent(out) :: Vl(np) !! Molar volumes of the main phases [L/mol].
      real(pr), intent(out) :: Vw !! Molar volume of the reference phase [L/mol].

      real(pr) :: K(np, size(z)) !! Equilibrium ratios.
      real(pr) :: denom(size(z)) !! \(\sum_l \beta^l K_i^l + \beta^w\).
      real(pr) :: w(size(z)) !! Reference-phase composition.
      real(pr) :: x_l(np, size(z)) !! Main-phase compositions.
      real(pr) :: lnphi_w(size(z)) !! Reference-phase \(\ln \hat\phi\).
      real(pr) :: dlnphi_dp_w(size(z)) !! Reference-phase \(d\ln\hat\phi/dP\).
      real(pr) :: dlnphi_dt_w(size(z)) !! Reference-phase \(d\ln\hat\phi/dT\).
      real(pr) :: dlnphi_dn_w(size(z), size(z)) !! Reference-phase \(d\ln\hat\phi/dn\).
      real(pr) :: lnphi_l(np, size(z)) !! Main-phase \(\ln \hat\phi\).
      real(pr) :: dlnphi_dp_l(np, size(z)) !! Main-phase \(d\ln\hat\phi/dP\).
      real(pr) :: dlnphi_dt_l(np, size(z)) !! Main-phase \(d\ln\hat\phi/dT\).
      real(pr) :: dlnphi_dn_l(np, size(z), size(z)) !! Main-phase \(d\ln\hat\phi/dn\).
      real(pr) :: dwdb(np, size(z)) !! \(dw_i/d\beta^l\).
      real(pr) :: dwdlnK(np, size(z)) !! \(dw_i/d\ln K_i^l\).
      real(pr) :: dwda(size(z)) !! \(dw_i/d\alpha\).
      real(pr) :: dx_l_dlnK(np, np, size(z)) !! \(dx_i^{phase}/d\ln K_i^l\).

      integer :: nc !! Number of components.
      integer :: l !! Phase index of the derivative variable.
      integer :: phase !! Phase index of the equation.
      integer :: i !! Component index of the equation.
      integer :: j !! Component index of the derivative variable.
      integer :: row !! Row index.
      integer :: col !! Column index.

      nc = size(z)

      K = exp(lnK)
      denom = matmul(betas, K) + beta_w
      w = z/denom

      call model%lnphi_pt(&
         w, P, T, V=Vw, root_type=kind_w, lnphi=lnphi_w, &
         dlnphidp=dlnphi_dp_w, dlnphidt=dlnphi_dt_w, dlnphidn=dlnphi_dn_w &
         )
      do l=1,np
         x_l(l, :) = K(l, :)*w
         call model%lnphi_pt(&
            x_l(l, :), P, T, V=Vl(l), root_type=kinds_x(l), lnphi=lnphi_l(l, :), &
            dlnphidp=dlnphi_dp_l(l, :), dlnphidt=dlnphi_dt_l(l, :), &
            dlnphidn=dlnphi_dn_l(l, :, :) &
            )
      end do

      ! Residuals
      do l=1,np
         F((l-1)*nc + 1:l*nc) = lnK(l, :) + lnphi_l(l, :) - lnphi_w
         F(nc*np + l) = sum(x_l(l, :) - w)
      end do
      F(nc*np + np + 1) = sum(betas) + beta_w - 1

      ! Derivatives of the compositions
      do l=1,np
         dwdb(l, :) = -z*K(l, :)/denom**2
         dwdlnK(l, :) = -K(l, :)*betas(l)*z/denom**2
      end do
      dwda = dzda/denom
      do l=1,np
         do phase=1,np
            dx_l_dlnK(phase, l, :) = dwdlnK(l, :)*K(phase, :)
            if (phase == l) dx_l_dlnK(phase, l, :) = dx_l_dlnK(phase, l, :) + w*K(l, :)
         end do
      end do

      dF_dKb = 0
      dF_dlnP = 0
      dF_dlnT = 0
      dF_dalpha = 0

      do phase=1,np
         do i=1,nc
            row = (phase-1)*nc + i

            ! Isofugacity wrt lnK
            do l=1,np
               do j=1,nc
                  col = (l-1)*nc + j
                  dF_dKb(row, col) = dlnphi_dn_l(phase, i, j)*dx_l_dlnK(phase, l, j) &
                     - dlnphi_dn_w(i, j)*dwdlnK(l, j)
               end do
            end do
            dF_dKb(row, row) = dF_dKb(row, row) + 1

            ! Isofugacity wrt beta
            do l=1,np
               dF_dKb(row, nc*np + l) = sum(&
                  K(phase, :)*dlnphi_dn_l(phase, i, :)*dwdb(l, :) - dlnphi_dn_w(i, :)*dwdb(l, :))
            end do

            ! Isofugacity wrt lnP, lnT and alpha
            dF_dlnP(row) = P*(dlnphi_dp_l(phase, i) - dlnphi_dp_w(i))
            dF_dlnT(row) = T*(dlnphi_dt_l(phase, i) - dlnphi_dt_w(i))
            dF_dalpha(row) = sum(K(phase, :)*dwda*dlnphi_dn_l(phase, i, :) - dwda*dlnphi_dn_w(i, :))
         end do

         ! Sum of mole fractions
         row = nc*np + phase
         do l=1,np
            do j=1,nc
               col = (l-1)*nc + j
               dF_dKb(row, col) = dx_l_dlnK(phase, l, j) - dwdlnK(l, j)
            end do
            dF_dKb(row, nc*np + l) = sum(K(phase, :)*dwdb(l, :) - dwdb(l, :))
         end do
         dF_dalpha(row) = sum(K(phase, :)*dwda - dwda)
      end do

      ! Sum of phase fractions
      dF_dKb(nc*np + np + 1, nc*np + 1:nc*np + np) = 1
   end subroutine mp_residual_core

   subroutine mp_wilson_seed(model, nc, np, P, T, kinds_x, kind_w, X)
      !! # mp_wilson_seed
      !! Wilson equilibrium ratios as initial guess.
      !!
      !! # Description
      !! Sets \(\ln K^l\) of each main phase from Wilson's correlation at
      !! \(P\) and \(T\): \(\ln K^W\) for a vapor main phase with a liquid
      !! reference phase, \(-\ln K^W\) for the opposite. Phases with other
      !! root kinds are left unchanged. Useful when a given seed is (close
      !! to) the trivial solution.
      use yaeos__equilibria_auxiliar, only: k_wilson
      class(ArModel), intent(in) :: model !! Thermodynamic model.
      integer, intent(in) :: nc !! Number of components.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: P !! Pressure [bar].
      real(pr), intent(in) :: T !! Temperature [K].
      character(len=14), intent(in) :: kinds_x(np) !! Root kinds of the main phases.
      character(len=14), intent(in) :: kind_w !! Root kind of the reference phase.
      real(pr), intent(in out) :: X(:) !! Vector of variables.

      real(pr) :: lnKw(nc) !! Wilson \(\ln K\) (vapor over liquid).
      integer :: l !! Phase index.

      lnKw = log(k_wilson(model, T=T, P=P))
      do l=1,np
         if (kinds_x(l) == "vapor" .and. kind_w == "liquid") then
            X((l-1)*nc + 1:l*nc) = lnKw
         else if (kinds_x(l) == "liquid" .and. kind_w == "vapor") then
            X((l-1)*nc + 1:l*nc) = -lnKw
         end if
      end do
   end subroutine mp_wilson_seed

   subroutine mp_two_phase_seed(first_point, w0, kinds_x, kind_w)
      !! # mp_two_phase_seed
      !! Reference phase and root kinds of a two-phase line from its first
      !! saturation point.
      !!
      !! # Description
      !! The main phase is the feed and the reference phase the incipient
      !! one: for a `"bubble"` point the main phase is liquid and the
      !! reference vapor (`w0 = y`), for `"dew"` the opposite (`w0 = x`), and
      !! for any other kind (e.g. `"liquid-liquid"`) the stable roots are
      !! used (`w0 = y`).
      type(EquilibriumState), intent(in) :: first_point !! Saturation point.
      real(pr), intent(out) :: w0(:) !! Reference-phase composition.
      character(len=14), intent(out) :: kinds_x(1) !! Root kind of the main phase.
      character(len=14), intent(out) :: kind_w !! Root kind of the reference phase.

      select case(first_point%kind)
       case("bubble")
         w0 = first_point%y
         kinds_x = "liquid"
         kind_w = "vapor"
       case("dew")
         w0 = first_point%x
         kinds_x = "vapor"
         kind_w = "liquid"
       case default
         w0 = first_point%y
         kinds_x = "stable"
         kind_w = "stable"
      end select
   end subroutine mp_two_phase_seed

   function mp_two_phase_states(model, points, critical_end) result(states)
      !! # mp_two_phase_states
      !! Two-phase equilibrium states from the points of a one-main-phase
      !! line.
      !!
      !! # Description
      !! Points with a liquid reference phase are dew points (`x` is the
      !! reference phase), with a vapor reference phase bubble points, and
      !! otherwise `"saturation"` points. With `critical_end` the last point
      !! is labelled `"critical"`. Phase volumes are recomputed with the root
      !! kinds of each point.
      class(ArModel), intent(in) :: model !! Thermodynamic model.
      type(MPPoint), intent(in) :: points(:) !! Points of the line.
      logical, intent(in) :: critical_end !! The line ended at a critical point.
      type(EquilibriumState) :: states(size(points)) !! Converted points.

      real(pr) :: Vx !! Main-phase volume [L/mol].
      real(pr) :: Vw !! Reference-phase volume [L/mol].
      integer :: i !! Point index.

      do i=1,size(points)
         associate(p => points(i))
            call model%volume(p%x_l(1, :), P=p%P, T=p%T, V=Vx, root_type=p%kinds_x(1))
            call model%volume(p%w, P=p%P, T=p%T, V=Vw, root_type=p%kind_w)
            if (p%kind_w == "liquid") then
               states(i) = EquilibriumState(&
                  kind="dew", x=p%w, Vx=Vw, y=p%x_l(1, :), Vy=Vx, &
                  T=p%T, P=p%P, beta=0._pr, iters=p%iters)
            else if (p%kind_w == "vapor") then
               states(i) = EquilibriumState(&
                  kind="bubble", x=p%x_l(1, :), Vx=Vx, y=p%w, Vy=Vw, &
                  T=p%T, P=p%P, beta=0._pr, iters=p%iters)
            else
               states(i) = EquilibriumState(&
                  kind="saturation", x=p%x_l(1, :), Vx=Vx, y=p%w, Vy=Vw, &
                  T=p%T, P=p%P, beta=0._pr, iters=p%iters)
            end if
         end associate
      end do
      if (critical_end .and. size(points) > 0) states(size(points))%kind = "critical"
   end function mp_two_phase_states

   subroutine mp_two_phase_stop_args(nc, X, ns, dS, dXdS, X2, ns2, S2, dS2, dXdS2)
      !! # mp_two_phase_stop_args
      !! Continuation variables of a one-main-phase line in the two-phase
      !! layout \([\ln K_i, X_{n-1}, X_n]\), with \(K_i\) the incipient over
      !! the main phase composition.
      !!
      !! # Description
      !! Drops \(\beta\), inverts the equilibrium ratios and converts the
      !! specification and the tangent. A near-critical specification
      !! (`ns < 1`) is reported as the last variable.
      integer, intent(in) :: nc !! Number of components.
      real(pr), intent(in) :: X(:) !! Multiphase vector of variables.
      integer, intent(in) :: ns !! Multiphase specified variable.
      real(pr), intent(in) :: dS !! Step in the specification.
      real(pr), intent(in) :: dXdS(:) !! Multiphase tangent.
      real(pr), intent(out) :: X2(nc + 2) !! Two-phase vector of variables.
      integer, intent(out) :: ns2 !! Two-phase specified variable.
      real(pr), intent(out) :: S2 !! Two-phase specified value.
      real(pr), intent(out) :: dS2 !! Two-phase step.
      real(pr), intent(out) :: dXdS2(nc + 2) !! Two-phase tangent.

      real(pr) :: dX2(nc + 2) !! Two-phase step vector.

      X2 = to_2ph(X)
      dX2 = to_2ph(X + dXdS*dS) - X2
      if (ns < 1) then
         ns2 = nc + 2
      else if (ns > nc) then
         ns2 = ns - 1
      else
         ns2 = ns
      end if
      S2 = X2(ns2)
      dS2 = dX2(ns2)
      if (dS2 /= 0) then
         dXdS2 = dX2/dS2
      else
         dXdS2 = 0
      end if
   contains
      function to_2ph(Xm) result(Xt)
         !! Two-phase variables from the multiphase ones.
         real(pr), intent(in) :: Xm(:) !! Multiphase vector of variables.
         real(pr) :: Xt(nc + 2) !! Two-phase vector of variables.
         Xt(:nc) = -Xm(:nc)
         Xt(nc + 1:nc + 2) = Xm(nc + 2:nc + 3)
      end function to_2ph
   end subroutine mp_two_phase_stop_args

   subroutine mp_phases_from_X(X, np, z, beta_w, x_l, w, betas)
      !! # mp_phases_from_X
      !! Phase compositions and fractions from the vector of variables.
      real(pr), intent(in) :: X(:) !! Vector of variables.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: z(:) !! Feed composition.
      real(pr), intent(in) :: beta_w !! Fraction of the reference phase.
      real(pr), intent(out) :: x_l(np, size(z)) !! Main-phase compositions.
      real(pr), intent(out) :: w(size(z)) !! Reference-phase composition.
      real(pr), intent(out) :: betas(np) !! Fractions of the main phases.

      real(pr) :: K(np, size(z)) !! Equilibrium ratios.
      integer :: nc !! Number of components.
      integer :: l !! Phase index.

      nc = size(z)
      do l=1,np
         K(l, :) = exp(X((l-1)*nc + 1:l*nc))
      end do
      betas = X(nc*np + 1:nc*np + np)
      w = z/(matmul(betas, K) + beta_w)
      do l=1,np
         x_l(l, :) = K(l, :)*w
      end do
   end subroutine mp_phases_from_X

   subroutine mp_solve_point(&
      residual, np, g, S, X, max_iterations, log_vars, lower, upper, &
      F, dF, iters, converged, give_up &
      )
      !! # mp_solve_point
      !! Damped Newton corrector for a multiphase point.
      !!
      !! # Description
      !! Solves the residuals of `residual` together with the linear
      !! specification \(g \cdot X = S\). The point is converged when the
      !! residuals are below \(10^{-9}\), or, when they stop decreasing
      !! (round-off floor), below \(10^{-6}\) with a full Newton step under
      !! \(10^{-7}\). In both cases the full Newton correction of the
      !! \(\ln K\) of each phase must also be below \(10^{-5}\) times their
      !! largest magnitude: near a spinodal the residuals of a small-amplitude
      !! non-solution scale with the cube of \(\ln K\), so small residuals
      !! alone do not mean convergence there. Each Newton step is damped so that no
      !! \(\ln K\) changes by more than 1, a logarithmic last variable by more
      !! than 0.1, a phase fraction (larger than \(10^{-3}\)) by more than half
      !! its value, and no variable leaves its bounds.
      !!
      !! With `give_up` (long solves, e.g. the first point of a line) the
      !! iterations stop early when they are not converging: after 30 full
      !! (undamped) Newton steps, which converge in a few steps once in the
      !! basin of a solution, or after 20 iterations with residuals below the
      !! tolerance but a large \(\ln K\) correction (wandering near a
      !! spinodal, see above).
      procedure(mp_residual) :: residual !! Residuals without the specification.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: g(:) !! Specification gradient.
      real(pr), intent(in) :: S !! Specified value.
      real(pr), intent(in out) :: X(:) !! Vector of variables.
      integer, intent(in) :: max_iterations !! Maximum Newton iterations.
      logical, intent(in) :: log_vars(2) !! Whether the last two variables are logarithmic.
      real(pr), intent(in) :: lower(:) !! Lower bounds of the variables.
      real(pr), intent(in) :: upper(:) !! Upper bounds of the variables.
      real(pr), intent(out) :: F(size(X)) !! Residuals at the last iterate.
      real(pr), intent(out) :: dF(size(X), size(X)) !! Jacobian at the last iterate.
      integer, intent(out) :: iters !! Newton iterations used.
      logical, intent(out) :: converged !! True if the residuals are below the tolerance.
      logical, optional, intent(in) :: give_up !! Stop early when not converging (see above).

      real(pr), parameter :: tol = 1e-9_pr !! Residual tolerance.
      real(pr), parameter :: step_tol = 1e-7_pr
      !! Newton step below which a point with residuals under `loose_tol` is converged.
      real(pr), parameter :: loose_tol = 1e-6_pr
      !! Residual bound for convergence by a negligible Newton step.
      integer, parameter :: max_full_steps = 30
      !! Full Newton steps without convergence before giving up (with `give_up`).
      integer, parameter :: max_small_residual = 20
      !! Iterations with small residuals but a large correction before giving up (with `give_up`).
      real(pr), parameter :: rel_lnK_tol = 1e-5_pr
      !! Largest Newton correction of the \(\ln K\) of a phase, relative to their magnitude.

      real(pr) :: dX(size(X)) !! Newton step.
      real(pr) :: damping !! Step reduction factor.
      real(pr) :: F_prev !! Largest residual of the previous iteration.
      integer :: nX !! Number of variables.
      integer :: nK !! Number of \(\ln K\) variables.
      integer :: k !! Variable index.
      integer :: n_full !! Full (undamped) Newton steps taken.
      integer :: n_small !! Iterations with small residuals but a large correction.
      logical :: early !! Stop early when not converging.

      nX = size(X)
      nK = nX - np - 2
      early = .false.
      if (present(give_up)) early = give_up
      n_full = 0
      n_small = 0

      dX = 0
      converged = .false.
      F_prev = huge(1._pr)

      do iters=1,max_iterations
         call residual(X, F(:nX-1), dF(:nX-1, :))
         F(nX) = dot_product(g, X) - S
         dF(nX, :) = g

         if (any(isnan(F))) then
            X = X - 0.9_pr*dX
            dX = 0.1_pr*dX
            cycle
         end if

         dX = solve_system(dF, -F)
         if (any(isnan(dX))) then
            converged = maxval(abs(F)) < tol
            exit
         end if

         ! At low pressures or with many components the residuals can stall
         ! slightly above the tolerance by round-off. A negligible full
         ! (undamped) Newton step that no longer reduces the residuals then
         ! also means convergence.
         if (maxval(abs(F)) < tol .or. (maxval(abs(dX)) < step_tol &
            .and. maxval(abs(F)) < loose_tol .and. maxval(abs(F)) > 0.5_pr*F_prev)) then
            if (small_lnK_correction()) then
               converged = .true.
               exit
            end if
         end if
         if (maxval(abs(F)) < tol) n_small = n_small + 1
         if (early .and. n_small >= max_small_residual) exit
         F_prev = maxval(abs(F))

         damping = 1
         if (maxval(abs(dX(:nK))) > 1) damping = 1/maxval(abs(dX(:nK)))
         do k=nK+1,nK+np
            if (abs(X(k)) > 1e-3_pr .and. abs(dX(k)) > 0.5_pr*abs(X(k))) &
               damping = min(damping, 0.5_pr*abs(X(k))/abs(dX(k)))
         end do
         do k=1,2
            if (log_vars(k) .and. abs(dX(nX-2+k)) > 0.1_pr) &
               damping = min(damping, 0.1_pr/abs(dX(nX-2+k)))
         end do
         if (damping == 1) n_full = n_full + 1
         if (early .and. n_full >= max_full_steps) exit
         dX = damping*dX

         do k=1,nX
            if (X(k) + dX(k) > upper(k) .and. dX(k) > 0) then
               dX = dX*max(0._pr, upper(k) - X(k))/dX(k)
            else if (X(k) + dX(k) < lower(k) .and. dX(k) < 0) then
               dX = dX*max(0._pr, lower(k) - X(k))/dX(k)
            end if
         end do

         X = X + dX
      end do

      iters = min(iters, max_iterations)

   contains

      logical function small_lnK_correction()
         !! True if the Newton correction of the \(\ln K\) of every phase is
         !! below `rel_lnK_tol` times their largest magnitude.
         integer :: l !! Phase index.
         integer :: nc !! Number of components.

         nc = nK/np
         small_lnK_correction = .true.
         do l=1,np
            if (maxval(abs(dX((l-1)*nc+1:l*nc))) &
               > rel_lnK_tol*maxval(abs(X((l-1)*nc+1:l*nc)))) then
               small_lnK_correction = .false.
            end if
         end do
      end function small_lnK_correction
   end subroutine mp_solve_point

   subroutine mp_trace(&
      nc, np, X, ns0, dS0, log_vars, residual, save_point, check_point, &
      on_critical, max_points, max_iterations, status, lower, upper, &
      stop_conditions, reseed, detect_discontinuities, keep_end_point &
      )
      !! # mp_trace
      !! Trace a multiphase phase boundary by continuation.
      !!
      !! # Description
      !! Predictor-corrector continuation of the system defined by
      !! `residual` plus one specification. From the last accepted point
      !! \(X_a\) the next one is predicted with the tangent,
      !! \(X_p = X_a + \frac{dX}{dS}\Delta S\), and corrected with
      !! [[mp_solve_point]]. The corrected point \(X\) is accepted if
      !!
      !! - the corrector converged,
      !! - \(d(X, X_p) \le d(X_p, X_a)\) (the corrector did not jump to
      !!   another solution; with the near-critical specification below,
      !!   corrections up to 0.1 are accepted). \(d\) is the largest
      !!   difference with the \(\ln K\) differences relative to
      !!   \(\max(1, |\ln K|)\): near a critical point the tangent predicts
      !!   the \(\ln K\) of trace components poorly (on the oil of
      !!   Imai et al. 2019 a correct step across a critical point moved
      !!   \(\ln K \approx -138\) by 0.5),
      !! - it is not the trivial solution (all \(\ln K^l\) of a phase zero),
      !! - all \(\ln K^l\) of a phase change sign only when both points are
      !!   near a critical point (otherwise it is the mirrored solution).
      !!
      !! Otherwise, if the corrector converged, the step is retried once
      !! specifying the variable it moved the most (with the same tangent
      !! step; this passes folds of the specified variable), and then halved
      !! and retried from \(X_a\).
      !!
      !! **Specification and step.** Away from critical points the variable
      !! with the largest tangent component is specified. The step adapts to
      !! the Newton iterations (aiming at four) and is limited in \(\ln K\) and
      !! in the last two variables.
      !!
      !! **Near a critical point** (some phase with
      !! \(\max \ln K - \min \ln K < 0.5\) and \(\max|\ln K| < 0.15\)) the
      !! difference \(S = \ln K_i^l - \ln K_j^l\) between the largest and the
      !! smallest \(\ln K\) at entry is specified and changed in fixed steps of
      !! 0.01; a step that would end with \(|S| < 0.01\) goes directly to
      !! \(S = \mp 0.025\), on the other side of the critical point. A
      !! rejected step is halved up to three times. If it is still rejected
      !! (e.g. a near-critical neck where \(S\) has a minimum
      !! without crossing zero) the tangent specification is used for
      !! `combo_retry_points` accepted points (or until the line leaves the
      !! near-critical region), and then \(S\) is tried again: the line may
      !! stay near-critical up to the next critical point of the mixture
      !! (a CO2 + bicyclohexyl line has three) and approaching it without
      !! \(S\) stalls. The tangent specification uses the secant through the
      !! last two points as predictor (the trivial solution branch makes the
      !! tangent unreliable there) and steps limited relative to
      !! \(\max|\ln K|\).
      !!
      !! **Critical points.** When all \(\ln K^l\) of a phase change sign, the
      !! crossing is interpolated with a cubic Hermite polynomial in the
      !! specification and passed to `on_critical`, which records it, swaps
      !! the phase kinds, or ends the line. After a swap the point is corrected
      !! again with the new kinds.
      !!
      !! **First point.** If it does not converge, or converges to the trivial
      !! solution, it is retried once from the guess given by `reseed` (if
      !! present), e.g. Wilson equilibrium ratios ([[mp_wilson_seed]]).
      !!
      !! **Bounds.** A step that would take a variable outside `lower`/`upper`
      !! is shortened to end exactly at the bound, and the line ends there
      !! (`envelope_composition_limit`).
      !!
      !! **Discontinuities.** With `"stable"` root kinds the residuals are
      !! discontinuous where the stable root of a phase switches; the steps
      !! then shrink towards the switch. With `detect_discontinuities`, a
      !! line that would end because no step is accepted ends with
      !! `envelope_discontinuity` (instead of `envelope_stalled`) when a
      !! corrected point (of this step or the previous one, or the shortest
      !! rejected step corrected with up to 200 Newton iterations) was
      !! rejected only for landing far from its prediction (converged,
      !! changing some variable by at least 0.1, not trivial, no phase swap).
      !! The line is not continued from that point: on oil B71 it lies on
      !! another three-phase line. Not checked near a critical point.
      procedure(mp_residual) :: residual !! Residuals without the specification.
      integer, intent(in) :: nc !! Number of components.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in out) :: X(:) !! Initial guess in, last accepted point out.
      integer, intent(in) :: ns0 !! First specified variable.
      real(pr), intent(in) :: dS0 !! First step, in units of the variable `ns0`.
      logical, intent(in) :: log_vars(2) !! Whether the last two variables are logarithmic.
      procedure(mp_save) :: save_point !! Stores each accepted point.
      procedure(mp_check) :: check_point !! Envelope-specific end conditions.
      procedure(mp_critical) :: on_critical !! Handles crossed critical points.
      integer, intent(in) :: max_points !! Maximum number of points.
      integer, intent(in) :: max_iterations !! Newton iterations per point.
      integer, intent(out) :: status !! Why the line ended.
      real(pr), optional, intent(in) :: lower(:) !! Lower bounds of the variables.
      real(pr), optional, intent(in) :: upper(:) !! Upper bounds of the variables.
      procedure(continuation_stopper), optional :: stop_conditions
      !! User function evaluated before each step; true ends the line.
      procedure(mp_reseed), optional :: reseed
      !! Alternative initial guess, tried once if the first point does not
      !! converge or converges to the trivial solution.
      logical, optional, intent(in) :: detect_discontinuities
      !! Report lines that end at a discontinuity of the residuals with
      !! `envelope_discontinuity` (see above), defaults to false.
      logical, optional, intent(in) :: keep_end_point
      !! Keep the point that meets an end condition of `check_point` (e.g.
      !! the first one above the maximum pressure) as the last point of the
      !! line, defaults to false (the line ends at the point before it).

      integer, parameter :: max_halvings = 15 !! Step halvings before giving up.
      integer, parameter :: max_combo_halvings = 3
      integer, parameter :: combo_retry_points = 5
      !! Accepted points with the tangent specification after a failed
      !! \(\ln K_i - \ln K_j\) specification before trying it again: it
      !! can fail at a fold of that combination (not at a critical point)
      !! and the line may stay near-critical long after, up to the next
      !! critical point.
      !! Halvings of a near-critical \(\ln K_i - \ln K_j\) step before using
      !! the tangent specification.
      integer, parameter :: near_critical_iterations = 50
      !! Minimum Newton iterations allowed near critical points.
      real(pr) :: dS_min
      !! Smallest step: \(10^{-6}\), or \(10^{-3}\) times the first step if
      !! that is smaller. Below it the line is stalled (or, with
      !! `detect_discontinuities`, ends at a discontinuity).
      real(pr), parameter :: crossing_lnK = 0.1_pr
      !! Largest \(\max|\ln K|\) at both sides of a critical crossing.
      real(pr), parameter :: secant_lnK = 0.05_pr
      !! Below this \(\max|\ln K|\) the secant predictor replaces the tangent.
      real(pr), parameter :: combo_step = 0.01_pr
      !! Step in \(\ln K_i - \ln K_j\) near critical points.
      real(pr), parameter :: combo_jump = 0.025_pr
      !! Value of \(|\ln K_i - \ln K_j|\) after jumping over a critical point.
      real(pr), parameter :: jump_min = 0.1_pr
      !! Smallest change of some variable for a step to count as a jump
      !! across a discontinuity (smaller ones are ordinary stalls).
      integer, parameter :: jump_iterations = 200
      !! Newton iterations to correct a step across a discontinuity (the
      !! damped Newton may need many to reach the other side).

      integer :: nX !! Number of variables.
      real(pr) :: lo(size(X)) !! Lower bounds.
      real(pr) :: hi(size(X)) !! Upper bounds.
      real(pr) :: F(size(X)) !! Residuals.
      real(pr) :: dF(size(X), size(X)) !! Jacobian at the corrected point.
      real(pr) :: dF_last(size(X), size(X)) !! Jacobian at the last point.
      real(pr) :: X_last(size(X)) !! Last accepted point.
      real(pr) :: X_prev(size(X)) !! Point accepted before `X_last`.
      real(pr) :: X_pred(size(X)) !! Predicted point.
      real(pr) :: dXdS(size(X)) !! Tangent wrt the specification.
      real(pr) :: g(size(X)) !! Specification gradient.
      real(pr) :: g_std(size(X)) !! Gradient of the standard specification.
      real(pr) :: dXdS_std(size(X)) !! Tangent of the standard specification.
      real(pr) :: Xc(size(X)) !! Interpolated critical point.
      real(pr) :: Xs(size(X)) !! Copy for the user stop function.
      real(pr) :: dXdS_s(size(X)) !! Copy for the user stop function.

      real(pr) :: S !! Specified value.
      real(pr) :: dS !! Step in the specification.
      real(pr) :: dS_std !! Step of the standard specification.
      real(pr) :: S_s !! Copy for the user stop function.
      real(pr) :: dS_s !! Copy for the user stop function.
      real(pr) :: bound !! Bound targeted by the current step.

      integer :: ns !! Specified variable (`-l` near critical).
      integer :: ns_std !! Standard specified variable.
      integer :: ns_s !! Copy for the user stop function.
      integer :: its !! Newton iterations of the corrected point.
      integer :: its_last !! Newton iterations of the last point.
      integer :: point !! Point counter.
      integer :: attempt !! Halving counter.
      integer :: combo_halvings !! Halvings of the current \(\ln K_i - \ln K_j\) step.
      integer :: crossed !! Phase that crossed a critical point (0: none).
      integer :: k !! Variable index.
      integer :: l_nc !! Near-critical phase.
      integer :: i_nc !! Component with the largest \(\ln K\) at entry.
      integer :: j_nc !! Component with the smallest \(\ln K\) at entry.
      integer :: iters_max !! Newton iterations for the current step.
      integer :: l_entry !! Near-critical phase at the last point.
      integer :: i_entry !! Component with the largest \(\ln K\) at the last point.
      integer :: j_entry !! Component with the smallest \(\ln K\) at the last point.
      integer :: point_jump !! Point being traced when `has_jump` was set.

      logical :: converged !! The corrector converged.
      logical :: accepted !! The corrected point was accepted.
      logical :: to_bound !! The step ends at a bound.
      logical :: combo !! The current step specifies \(\ln K_i - \ln K_j\).
      logical :: in_region !! The last point is near a critical point.
      logical :: combo_failed !! The \(\ln K_i - \ln K_j\) specification failed in this region.
      integer :: n_tangent !! Points accepted with the tangent specification after `combo_failed`.
      logical :: end_line !! The critical point ends the line.
      logical :: pair_set !! The near-critical pair of components is fixed.
      logical :: jumps !! Continue across discontinuities.
      logical :: has_jump
      !! A step was rejected only for landing far from its prediction (a
      !! solution past a discontinuity).
      logical :: keep_end !! Keep the point that ends the line.
      logical :: respecified !! The specification was changed after a rejection at this point.

      nX = size(X)
      lo = -huge(1._pr)
      hi = huge(1._pr)
      if (present(lower)) lo = lower
      if (present(upper)) hi = upper

      status = envelope_running
      in_region = .false.
      combo_failed = .false.
      n_tangent = 0
      pair_set = .false.
      iters_max = max_iterations
      dS_min = min(1e-6_pr, 1e-3_pr*abs(dS0))
      jumps = .false.
      if (present(detect_discontinuities)) jumps = detect_discontinuities
      has_jump = .false.
      keep_end = .false.
      if (present(keep_end_point)) keep_end = keep_end_point

      ! ========================================================================
      ! First point
      ! ------------------------------------------------------------------------
      ns = ns0
      g = 0
      g(ns) = 1
      S = X(ns)
      X_prev = X
      call mp_solve_point(&
         residual, np, g, S, X, max(max_iterations, 1000), log_vars, lo, hi, &
         F, dF, its, converged, give_up=.true.)
      if ((.not. converged .or. trivial(X)) .and. present(reseed)) then
         X = X_prev
         call reseed(X)
         call mp_solve_point(&
            residual, np, g, S, X, max(max_iterations, 1000), log_vars, lo, hi, &
            F, dF, its, converged, give_up=.true.)
      end if
      if (.not. converged .or. trivial(X)) then
         status = envelope_not_converged
         return
      end if
      status = check_point(X, X)
      if (status /= envelope_running) return

      call save_point(X, its, ns, S, 0._pr)
      X_last = X
      X_prev = X
      dF_last = dF
      its_last = its
      dS = dS0

      ! ========================================================================
      ! Continuation
      ! ------------------------------------------------------------------------
      do point=2,max_points
         ! Standard specification: largest tangent component
         dXdS_std = solve_system(dF_last, unit_last())
         ns_std = maxloc(abs(dXdS_std), dim=1)
         dS_std = dXdS_std(ns_std)*dS
         dXdS_std = dXdS_std/dXdS_std(ns_std)
         g_std = 0
         g_std(ns_std) = 1

         ! Near-critical region bookkeeping: the phase and the pair of
         ! components are fixed when entering the region.
         call near_critical(nc, np, X_last, in_region, l_entry, i_entry, j_entry)
         if (.not. in_region) then
            combo_failed = .false.
            n_tangent = 0
            pair_set = .false.
         else if (.not. pair_set) then
            l_nc = l_entry
            i_nc = i_entry
            j_nc = j_entry
            pair_set = .true.
         end if

         combo = in_region .and. .not. combo_failed
         if (combo) then
            ns = -l_nc
            call plan_combo()
         else
            call plan_standard()
         end if

         call plan_bounds()

         if (present(stop_conditions)) then
            Xs = X_last
            ns_s = ns
            S_s = dot_product(g, X_last)
            dS_s = dS
            dXdS_s = dXdS
            if (stop_conditions(Xs, ns_s, S_s, dS_s, dXdS_s, its_last)) then
               status = envelope_user_stop
               exit
            end if
         end if

         ! Predict, correct, accept or retry with half the step
         accepted = .false.
         respecified = .false.
         attempt = 0
         combo_halvings = 0
         do while (attempt <= max_halvings)
            if (abs(dS) < dS_min) exit
            X_pred = X_last + dXdS*dS
            X = X_pred
            S = dot_product(g, X_pred)
            iters_max = max_iterations
            if (in_region) iters_max = max(max_iterations, near_critical_iterations)
            call mp_solve_point(&
               residual, np, g, S, X, iters_max, log_vars, lo, hi, F, dF, its, converged)
            if (converged) accepted = acceptable(X_last, X_pred, X, crossed)
            if (accepted) exit
            if (jumps .and. converged .and. .not. in_region) then
               if (jump_candidate(X_last, X)) then
                  has_jump = .true.
                  point_jump = point
               end if
            end if

            if (converged .and. .not. combo .and. .not. respecified) then
               ! The corrector moved mostly a variable other than the
               ! specified one (e.g. near a fold of the specified variable):
               ! specify that variable instead, with the same tangent step.
               respecified = .true.
               k = maxloc(abs(X - X_pred), dim=1)
               if (k /= ns .and. abs(dXdS(k)) > 1e-12_pr) then
                  ns = k
                  dS = dXdS(k)*dS
                  dXdS = dXdS/dXdS(k)
                  g = 0
                  g(ns) = 1
                  cycle
               end if
            end if

            if (combo .and. combo_halvings < max_combo_halvings) then
               ! Near the critical point the corrector may need a closer
               ! prediction: shorten the lnK_i - lnK_j step.
               combo_halvings = combo_halvings + 1
               dS = dS/2
               cycle
            end if
            if (combo) then
               ! The fixed lnK_i - lnK_j specification failed here (e.g. a
               ! near-critical neck): use the tangent specification instead.
               combo = .false.
               combo_failed = .true.
               call plan_standard()
               call plan_bounds()
               attempt = 0
               cycle
            end if
            dS = dS/2
            to_bound = .false.
            attempt = attempt + 1
         end do

         if (has_jump .and. point - point_jump > 1) has_jump = .false.
         if (.not. accepted .and. .not. has_jump .and. jumps .and. attempt > 0 .and. .not. in_region) then
            ! The last (shortest) step may cross a discontinuity where the
            ! corrector needs more iterations than allowed for a regular step.
            X = X_pred
            call mp_solve_point(&
               residual, np, g, S, X, jump_iterations, log_vars, lo, hi, F, dF, its, converged, &
               give_up=.true.)
            if (converged) then
               if (jump_candidate(X_last, X)) then
                  has_jump = .true.
               end if
            end if
         end if
         if (.not. accepted .and. has_jump) then
            ! A converged solution exists only on the other side of a
            ! discontinuity: it belongs to another line. End this one at the
            ! last accepted point.
            X = X_last
            status = envelope_discontinuity
            exit
         end if

         if (.not. accepted) then
            if (abs(dS) < dS_min) then
               status = envelope_stalled
            else
               status = envelope_step_rejected
            end if
            exit
         end if

         if (crossed > 0) then
            Xc = interpolate_critical(X_last, X, crossed)
            call on_critical(crossed, Xc, end_line)
            if (end_line) then
               status = envelope_critical
               exit
            end if

            ! The kinds were swapped: correct the point with them.
            X_pred = X
            call mp_solve_point(&
               residual, np, g, S, X, iters_max, log_vars, lo, hi, F, dF, its, converged)
            if (.not. converged .or. &
               distance(X, X_pred) > max(distance(X_pred, X_last), 1e-8_pr)) then
               status = envelope_step_rejected
               exit
            end if
         end if

         status = check_point(X_last, X)
         if (status /= envelope_running .and. .not. keep_end) exit
         call save_point(X, its, ns, S, dS)
         X_prev = X_last
         X_last = X
         dF_last = dF
         its_last = its
         if (status /= envelope_running) exit
         if (combo_failed) then
            n_tangent = n_tangent + 1
            if (n_tangent >= combo_retry_points) then
               combo_failed = .false.
               pair_set = .false.
               n_tangent = 0
            end if
         end if

         if (to_bound) then
            status = envelope_composition_limit
            exit
         end if
      end do

      if (status == envelope_running) status = envelope_max_points
      if (status /= envelope_not_converged) X = X_last

   contains

      function unit_last() result(e)
         !! Derivative of the residuals wrt the specification, with sign
         !! changed: the last unit vector.
         real(pr) :: e(nX) !! Right-hand side of the tangent system.
         e = 0
         e(nX) = 1
      end function unit_last

      subroutine plan_standard()
         !! Tangent (or secant, near critical points) specification and step.
         ns = ns_std
         g = g_std
         dS = dS_std
         if (point > 2 .and. max_lnK_phase(X_last) < secant_lnK) then
            dXdS = X_last - X_prev
            ns = maxloc(abs(dXdS), dim=1)
            dS = dXdS(ns)
            dXdS = dXdS/dXdS(ns)
            g = 0
            g(ns) = 1
         else
            dXdS = dXdS_std
         end if
         call limit_step()
      end subroutine plan_standard

      subroutine plan_combo()
         !! Specification \(\ln K_i^l - \ln K_j^l\) with a fixed step, jumping
         !! over the region where it vanishes.
         real(pr) :: J(nX, nX) !! Jacobian with the new specification row.
         real(pr) :: S_last !! Specified value at the last point.
         real(pr) :: rate !! Change of the specification along the line.
         integer :: lb !! First index of the phase.

         lb = (l_nc - 1)*nc
         g = 0
         g(lb + i_nc) = 1
         g(lb + j_nc) = -1
         S_last = dot_product(g, X_last)

         J = dF_last
         J(nX, :) = g
         dXdS = solve_system(J, unit_last())

         ! Keep moving in the direction of the line
         rate = dot_product(g, dXdS_std)*dS_std
         if (point > 2 .and. abs(dot_product(g, X_last - X_prev)) > 0) &
            rate = dot_product(g, X_last - X_prev)
         dS = sign(combo_step, rate)
         if (S_last*dS < 0 .and. abs(S_last + dS) < combo_step) then
            dS = -sign(combo_jump, S_last) - S_last
         end if
      end subroutine plan_combo

      subroutine plan_bounds()
         !! Shorten a step that leaves the bounds so it ends at the bound.
         real(pr) :: X_next(nX) !! Predicted point.
         to_bound = .false.
         X_next = X_last + dXdS*dS
         do k=1,nX
            if (X_next(k) > hi(k) .or. X_next(k) < lo(k)) then
               if (X_next(k) > hi(k)) then
                  bound = hi(k)
               else
                  bound = lo(k)
               end if
               if (abs(dXdS(k)) < epsilon(1._pr)) cycle
               dXdS = dXdS/dXdS(k)
               g = 0
               g(k) = 1
               ns = k
               dS = bound - X_last(k)
               to_bound = .true.
               X_next = X_last + dXdS*dS
            end if
         end do
      end subroutine plan_bounds

      subroutine limit_step()
         !! Adapt the step to the iterations and limit it (see [[mp_trace]]).
         real(pr), parameter :: max_dlnK = 0.1_pr !! Smallest cap of a \(\ln K\) change.
         real(pr), parameter :: critical_fraction = 0.25_pr
         !! Largest \(\ln K\) change relative to \(\max|\ln K|\).
         real(pr), parameter :: critical_floor = 2e-3_pr
         !! Smallest allowed \(\ln K\) change near critical points.
         real(pr) :: limit !! Largest allowed change of one \(\ln K\).
         real(pr) :: critical_limit !! Largest \(\ln K\) change of the phase near critical points.
         real(pr) :: change !! Predicted change of one \(\ln K\).
         real(pr) :: max_last !! Largest change allowed for a last variable.
         integer :: l !! Phase index.
         integer :: lb !! First index of the phase.

         dS = dS*min(2._pr, max(0.5_pr, 4._pr/real(max(its_last, 1), pr)))

         do l=1,np
            lb = (l-1)*nc
            ! Each lnK may change by max(0.1, sqrt(|lnK|)/10); near a critical
            ! point the phase is further limited relative to max|lnK|.
            critical_limit = critical_fraction*maxval(abs(X_last(lb+1:lb+nc))) + critical_floor
            do k=lb+1,lb+nc
               limit = min(max(max_dlnK, sqrt(abs(X_last(k)))/10), critical_limit)
               change = abs(dXdS(k)*dS)
               if (change > limit) dS = dS*limit/change
            end do
         end do

         do k=1,2
            max_last = merge(0.1_pr, 0.05_pr, log_vars(k))
            if (abs(dXdS(nX-2+k)*dS) > max_last) dS = dS*max_last/abs(dXdS(nX-2+k)*dS)
         end do

         ! A specified lnK that would land next to zero moves to the mirrored
         ! value: there the corrector converges to near-trivial points away
         ! from the line.
         if (ns <= nc*np) then
            if (X_last(ns)*dS < 0 .and. abs(X_last(ns)) < 2*critical_floor &
               .and. abs(X_last(ns) + dS) < 0.5_pr*abs(X_last(ns))) dS = -2*X_last(ns)
         end if
      end subroutine limit_step

      real(pr) function max_lnK_phase(Xt)
         !! Smallest over the phases of \(\max|\ln K^l|\).
         real(pr), intent(in) :: Xt(:) !! Vector of variables.
         integer :: l !! Phase index.
         max_lnK_phase = huge(1._pr)
         do l=1,np
            max_lnK_phase = min(max_lnK_phase, maxval(abs(Xt((l-1)*nc + 1:l*nc))))
         end do
      end function max_lnK_phase

      logical function trivial(Xt)
         !! True if all \(\ln K\) of some phase are (numerically) zero.
         real(pr), intent(in) :: Xt(:) !! Vector of variables.
         trivial = max_lnK_phase(Xt) < 1e-6_pr
      end function trivial

      logical function jump_candidate(Xa, Xb) result(ok)
         !! A corrected point that may continue the line across a
         !! discontinuity: far from the last point (by at least `jump_min` in
         !! some variable), not trivial and no phase swapped with the
         !! reference phase (all its \(\ln K\) changing sign).
         real(pr), intent(in) :: Xa(:) !! Last accepted point.
         real(pr), intent(in) :: Xb(:) !! Corrected point.
         integer :: l !! Phase index.
         integer :: lb !! First index of the phase.

         ok = .not. trivial(Xb) .and. maxval(abs(Xb - Xa)) >= jump_min
         do l=1,np
            lb = (l-1)*nc
            if (all(Xa(lb+1:lb+nc)*Xb(lb+1:lb+nc) < 0)) ok = .false.
         end do
      end function jump_candidate

      real(pr) function distance(Xa, Xb) result(d)
         !! Distance between two points used by the acceptance test: the
         !! largest difference, with each \(\ln K\) difference divided by
         !! \(\max(1, |\ln K|)\). The \(\ln K\) of a trace component
         !! (e.g. \(\ln K \approx -138\), a mole fraction of
         !! \(10^{-60}\)) is poorly predicted where the Jacobian is nearly
         !! singular, and its absolute change says nothing about a jump to
         !! another solution.
         real(pr), intent(in) :: Xa(:) !! Reference point.
         real(pr), intent(in) :: Xb(:) !! Other point.
         integer :: nK !! Number of \(\ln K\) variables.
         nK = nc*np
         d = max(&
            maxval(abs(Xb(:nK) - Xa(:nK))/max(1._pr, abs(Xa(:nK)))), &
            maxval(abs(Xb(nK+1:) - Xa(nK+1:))))
      end function distance

      logical function acceptable(Xa, Xp, Xb, cross) result(ok)
         !! Acceptance test of a corrected point (see [[mp_trace]]).
         real(pr), intent(in) :: Xa(:) !! Last accepted point.
         real(pr), intent(in) :: Xp(:) !! Predicted point.
         real(pr), intent(in) :: Xb(:) !! Corrected point.
         integer, intent(out) :: cross !! Phase that crossed a critical point (0: none).
         integer :: l !! Phase index.
         integer :: lb !! First index of the phase.
         real(pr) :: max_offset !! Largest accepted distance to the prediction.

         cross = 0
         ok = .false.
         if (trivial(Xb)) return
         max_offset = max(distance(Xp, Xa), 1e-8_pr)
         ! Near a critical point the Jacobian is nearly singular and the
         ! tangent predicts poorly: with the lnK_i - lnK_j specification accept
         ! corrections of the size of the near-critical region.
         if (combo) max_offset = max(max_offset, crossing_lnK)
         if (distance(Xb, Xp) > max_offset) return
         do l=1,np
            lb = (l-1)*nc
            if (all(Xa(lb+1:lb+nc)*Xb(lb+1:lb+nc) < 0)) then
               if (maxval(abs(Xa(lb+1:lb+nc))) > crossing_lnK) return
               if (maxval(abs(Xb(lb+1:lb+nc))) > crossing_lnK) return
               cross = l
            end if
         end do
         ok = .true.
      end function acceptable

      function interpolate_critical(Xa, Xb, l) result(Xi)
         !! Point where the \(\ln K\) of phase `l` vanish between two accepted
         !! points, from the cubic Hermite interpolant in the specification
         !! (bisection on the \(\ln K\) that changed the most), or linear if
         !! the cubic leaves the segment.
         real(pr), intent(in) :: Xa(:) !! Point before the crossing.
         real(pr), intent(in) :: Xb(:) !! Point after the crossing.
         integer, intent(in) :: l !! Phase that crossed.
         real(pr) :: Xi(size(Xa)) !! Interpolated critical point.

         real(pr) :: ta(size(Xa)) !! Tangent at `Xa` times the step.
         real(pr) :: tb(size(Xa)) !! Tangent at `Xb` times the step.
         real(pr) :: J(size(Xa), size(Xa)) !! Jacobian at `Xb` with the specification row.
         real(pr) :: h !! Step in the specification.
         real(pr) :: t_lo !! Lower bisection bound.
         real(pr) :: t_hi !! Upper bisection bound.
         real(pr) :: t !! Interpolation parameter.
         real(pr) :: f_lo !! Value at `t_lo`.
         integer :: kk !! Variable used to locate the crossing.
         integer :: it !! Bisection iteration.
         integer :: lb !! First index of the phase.

         lb = (l-1)*nc
         kk = lb + maxloc(abs(Xb(lb+1:lb+nc) - Xa(lb+1:lb+nc)), dim=1)

         h = dot_product(g, Xb - Xa)
         ta = dXdS*h
         J = dF
         J(nX, :) = g
         tb = solve_system(J, unit_last())*h

         t_lo = 0
         t_hi = 1
         f_lo = Xa(kk)
         do it=1,60
            t = 0.5_pr*(t_lo + t_hi)
            Xi = hermite(t, Xa, ta, Xb, tb)
            if (Xi(kk)*f_lo > 0) then
               t_lo = t
               f_lo = Xi(kk)
            else
               t_hi = t
            end if
         end do
         Xi = hermite(0.5_pr*(t_lo + t_hi), Xa, ta, Xb, tb)

         if (any(isnan(Xi)) .or. any(Xi < min(Xa, Xb) - abs(Xb - Xa)) &
            .or. any(Xi > max(Xa, Xb) + abs(Xb - Xa))) then
            t = Xa(kk)/(Xa(kk) - Xb(kk))
            Xi = Xa + t*(Xb - Xa)
         end if
      end function interpolate_critical
   end subroutine mp_trace

   pure function hermite(s, Xa, ta, Xb, tb) result(Xh)
      !! Cubic Hermite interpolant at `s` in [0, 1].
      real(pr), intent(in) :: s !! Interpolation parameter.
      real(pr), intent(in) :: Xa(:) !! Value at `s = 0`.
      real(pr), intent(in) :: ta(:) !! Derivative wrt `s` at `s = 0`.
      real(pr), intent(in) :: Xb(:) !! Value at `s = 1`.
      real(pr), intent(in) :: tb(:) !! Derivative wrt `s` at `s = 1`.
      real(pr) :: Xh(size(Xa)) !! Interpolated vector.
      Xh = (2*s**3 - 3*s**2 + 1)*Xa + (s**3 - 2*s**2 + s)*ta &
         + (-2*s**3 + 3*s**2)*Xb + (s**3 - s**2)*tb
   end function hermite
end module yaeos__equilibria_boundaries_mp_continuation
