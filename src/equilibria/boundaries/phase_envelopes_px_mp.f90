module yaeos__equilibria_boundaries_phase_envelopes_mp_px
   !! # Multiphase pressure-composition envelopes
   !! Continue multiphase phase boundaries in pressure and feed composition at fixed temperature.
   !!
   !! # Description
   !! The module solves multiphase equilibrium residuals along a composition
   !! interpolation path and records phase states at converged points. The
   !! residuals and the continuation are shared with the other multiphase
   !! envelopes ([[yaeos__equilibria_boundaries_mp_continuation]]); the
   !! variables are \(X = [\ln K_i^l, \beta^l, \ln P, \alpha]\).
   !!
   !! # Examples
   !! ```fortran
   !! env = px_envelope(model, z0, zi, np, T, x_l0, w0, betas0, P0, alpha0, &
   !!                   ns0, dS0, beta_w)
   !! ```
   use yaeos__constants, only: pr
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_boundaries_auxiliar, only: get_z
   use yaeos__equilibria_boundaries_status, only: envelope_running, envelope_max_pressure
   use yaeos__equilibria_boundaries_mp_continuation, only: &
      MPPoint, mp_residual_core, mp_phases_from_X, mp_solve_point, mp_trace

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
      !! coordinates, critical markers, phase-kind labels, and why the line
      !! ended.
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
      !! Calculates a phase envelope at constant temperature with the
      !! continuation method of [[mp_trace]]: predictor-corrector with an
      !! acceptance test (no jumps to other solutions, to the trivial
      !! solution or to the mirrored solution) and step halving, a
      !! \(\ln K_i - \ln K_j\) specification near critical points, and exact
      !! handling of the critical points that are crossed.
      !!
      !! When the line has one main phase and no reference-phase fraction (a
      !! two-phase boundary), a crossed critical point is refined with
      !! [[critical_point]] at the line temperature. In binary systems the
      !! line ends exactly at the critical point, which is added as the last
      !! point (with \(\mathbf{x}^1 = \mathbf{w} = \mathbf{z}\)). Otherwise the
      !! critical point is recorded and the line continues with the phase
      !! kinds swapped.
      !!
      !! The feed is kept in the composition range (all \(z_i \in [0, 1]\)):
      !! a step that would leave it ends the line exactly at its boundary.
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
      use yaeos__equilibria_critical, only: critical_point, spec_CP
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

      type(MPPoint), allocatable :: env_points(:) !! Accepted points.
      real(pr), allocatable :: alphas(:) !! \(\alpha\) of the accepted points.
      real(pr) :: X(size(z0)*np + np + 2) !! Vector of variables.
      real(pr) :: lower(size(z0)*np + np + 2) !! Lower bounds of the variables.
      real(pr) :: upper(size(z0)*np + np + 2) !! Upper bounds of the variables.
      real(pr) :: Pmax !! Pressure limit [bar].
      integer :: nc !! Number of components.
      integer :: nX !! Number of variables.
      integer :: l !! Phase index.
      character(len=14) :: x_kinds(np) !! Root kinds of the main phases.
      character(len=14) :: w_kind !! Root kind of the reference phase.

      nc = size(z0)
      nX = nc*np + np + 2
      Pmax = optval(max_pressure, 5000._pr)

      if (present(kinds_x) .and. present(kind_w)) then
         x_kinds = kinds_x
         w_kind = kind_w
      else
         x_kinds = "stable"
         w_kind = "stable"
      end if

      do l=1,np
         X((l-1)*nc + 1:l*nc) = log(x_l0(l, :)/w0)
      end do
      X(nc*np + 1:nc*np + np) = betas0
      X(nX - 1) = log(P0)
      X(nX) = alpha0

      lower = -huge(1._pr)
      upper = huge(1._pr)
      call composition_range(z0, zi, lower(nX), upper(nX))

      allocate(env_points(0), alphas(0), px_envelope%ac(0), px_envelope%Pc(0))
      px_envelope%z0 = z0
      px_envelope%zi = zi

      if (present(stop_conditions)) then
         call mp_trace(&
            nc, np, X, ns0, dS0, [.true., .false.], residual, save_point, &
            check_point, on_critical, optval(points, 1000), &
            optval(iterations, 100), px_envelope%status, lower, upper, &
            stop_conditions)
      else
         call mp_trace(&
            nc, np, X, ns0, dS0, [.true., .false.], residual, save_point, &
            check_point, on_critical, optval(points, 1000), &
            optval(iterations, 100), px_envelope%status, lower, upper)
      end if

      call move_alloc(env_points, px_envelope%points)
      call move_alloc(alphas, px_envelope%alpha)

   contains

      subroutine residual(Xr, F, dF)
         !! Equilibrium residuals in terms of \([\ln K, \beta, \ln P, \alpha]\).
         real(pr), intent(in) :: Xr(:) !! Vector of variables.
         real(pr), intent(out) :: F(:) !! Residuals.
         real(pr), intent(out) :: dF(:, :) !! Jacobian.
         call px_residual(model, z0, zi, np, T, beta_w, x_kinds, w_kind, Xr, F, dF)
      end subroutine residual

      subroutine save_point(Xp, iters, ns, S, dS)
         !! Append an accepted point.
         real(pr), intent(in) :: Xp(:) !! Vector of variables.
         integer, intent(in) :: iters !! Newton iterations used.
         integer, intent(in) :: ns !! Specified variable.
         real(pr), intent(in) :: S !! Specified value.
         real(pr), intent(in) :: dS !! Step that led to the point.
         real(pr) :: x_l(np, nc) !! Main-phase compositions.
         real(pr) :: w(nc) !! Reference-phase composition.
         real(pr) :: betas(np) !! Main-phase fractions.
         real(pr) :: P !! Pressure [bar].
         real(pr) :: alpha !! \(\alpha\).

         call get_values_from_X(Xp, np, z0, zi, beta_w, x_l, w, betas, P, alpha)
         env_points = [env_points, MPPoint(&
            np=np, nc=nc, betas=betas, P=P, T=T, x_l=x_l, w=w, beta_w=beta_w, &
            iters=iters, ns=ns, kinds_x=x_kinds, kind_w=w_kind, S=S, dS=dS)]
         alphas = [alphas, alpha]
      end subroutine save_point

      integer function check_point(X_last, Xp)
         !! End the line above the pressure limit.
         real(pr), intent(in) :: X_last(:) !! Last saved point.
         real(pr), intent(in) :: Xp(:) !! Accepted point.
         check_point = envelope_running
         if (exp(Xp(nX - 1)) > Pmax) check_point = envelope_max_pressure
      end function check_point

      subroutine on_critical(lc, Xc, end_line)
         !! Record a crossed critical point, refined at the line temperature
         !! for two-phase boundaries; end binary lines at it, otherwise swap
         !! the phase kinds.
         integer, intent(in) :: lc !! Phase that crossed the critical point.
         real(pr), intent(in) :: Xc(:) !! Interpolated critical point.
         logical, intent(out) :: end_line !! End the line at the critical point.
         type(EquilibriumState) :: cp
         real(pr) :: ac !! Critical \(\alpha\).
         real(pr) :: Pc !! Critical pressure [bar].
         real(pr) :: a_cp !! \(\alpha\) of the refined critical point.
         real(pr) :: dz(nc) !! \(z_i - z_0\).
         real(pr) :: zc(nc) !! Critical composition.
         real(pr) :: x_lc(np, nc) !! Main-phase compositions at the critical point.
         character(len=14) :: kind_tmp !! Swap buffer.
         integer :: j !! Phase index.

         ac = Xc(nX)
         Pc = exp(Xc(nX - 1))
         end_line = .false.

         if (np == 1 .and. beta_w == 0) then
            cp = critical_point(&
               model, z0, zi, spec=spec_CP%T, S=log(T), max_iters=200, T0=T, a0=ac, P0=Pc)
            dz = zi - z0
            a_cp = dot_product(cp%x - z0, dz)/dot_product(dz, dz)
            if (cp%iters < 200 .and. abs(a_cp - ac) < 1e-2_pr .and. abs(log(cp%P/Pc)) < 5e-2_pr) then
               ac = a_cp
               Pc = cp%P
            end if
         end if

         px_envelope%Pc = [px_envelope%Pc, Pc]
         px_envelope%ac = [px_envelope%ac, ac]

         if (nc == 2 .and. np == 1) then
            ! The binary line ends at the critical point, x = w = z.
            end_line = .true.
            call get_z(ac, z0, zi, zc)
            do j=1,np
               x_lc(j, :) = zc
            end do
            env_points = [env_points, MPPoint(&
               np=np, nc=nc, betas=Xc(nc*np + 1:nc*np + np), P=Pc, T=T, &
               x_l=x_lc, w=zc, beta_w=beta_w, iters=0, ns=0, &
               kinds_x=x_kinds, kind_w=w_kind)]
            alphas = [alphas, ac]
         else
            kind_tmp = w_kind
            w_kind = x_kinds(lc)
            x_kinds(lc) = kind_tmp
         end if
      end subroutine on_critical
   end function px_envelope

   subroutine px_residual(model, z0, zi, np, T, beta_w, x_kinds, w_kind, X, F, dF)
      !! # px_residual
      !! Multiphase residuals at constant temperature, without the
      !! specification, in terms of \(X = [\ln K_i^l, \beta^l, \ln P, \alpha]\).
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z0(:) !! First mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(in) :: beta_w !! Fraction of the reference phase.
      character(len=14), intent(in) :: x_kinds(np) !! Root kinds of the main phases.
      character(len=14), intent(in) :: w_kind !! Root kind of the reference phase.
      real(pr), intent(in) :: X(:) !! Vector of variables.
      real(pr), intent(out) :: F(:) !! Residuals, size `size(X) - 1`.
      real(pr), intent(out) :: dF(:, :) !! Jacobian, shape `(size(X) - 1, size(X))`.

      real(pr) :: z(size(z0)) !! Feed composition.
      real(pr) :: dzda(size(z0)) !! \(dz/d\alpha\).
      real(pr) :: dF_dlnP(size(X) - 1) !! Derivatives wrt \(\ln P\).
      real(pr) :: dF_dlnT(size(X) - 1) !! Derivatives wrt \(\ln T\) (unused).
      real(pr) :: dF_dalpha(size(X) - 1) !! Derivatives wrt \(\alpha\).
      real(pr) :: Vl(np) !! Main-phase volumes [L/mol].
      real(pr) :: Vw !! Reference-phase volume [L/mol].
      integer :: nc !! Number of components.
      integer :: nX !! Number of variables.

      nc = size(z0)
      nX = size(X)
      call get_z(X(nX), z0, zi, z, dzda)
      call mp_residual_core(&
         model, z, dzda, np, exp(X(nX - 1)), T, beta_w, x_kinds, w_kind, &
         transpose(reshape(X(:nc*np), [nc, np])), X(nc*np + 1:nc*np + np), &
         F, dF(:, :nX - 2), dF_dlnP, dF_dlnT, dF_dalpha, Vl, Vw)
      dF(:, nX - 1) = dF_dlnP
      dF(:, nX) = dF_dalpha
   end subroutine px_residual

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
      !!
      !! closed with the specification \(X_{ns} = S\).
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z0(:) !! First mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(in) :: beta_w !! Fraction of the reference (incipient) phase.
      character(len=14), intent(in) :: x_kinds(np) !! Volume-root kind of each main phase (e.g. `"liquid"`, `"vapor"`, `"stable"`).
      character(len=14), intent(in) :: w_kind !! Volume-root kind of the reference (incipient) phase.
      real(pr), intent(in)  :: X(:) !! Vector of variables.
      integer, intent(in)  :: ns !! Number of specification.
      real(pr), intent(in)  :: S !! Specification value.
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated.
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix.

      integer :: nX !! Number of variables.

      nX = size(X)
      call px_residual(model, z0, zi, np, T, beta_w, x_kinds, w_kind, X, F(:nX - 1), dF(:nX - 1, :))
      F(nX) = X(ns) - S
      dF(nX, :) = 0
      dF(nX, ns) = 1
   end subroutine px_F_NP

   subroutine solve_point(&
      model, z0, zi, np, T, beta_w, x_kinds, w_kind, X, ns, S, dXdS, &
      F, dF, iters, max_iterations, converged &
      )
      !! # `solve_point`
      !! Solve the system of equations for a multiphase point.
      !!
      !! # Description
      !! Solves [[px_F_NP(procedure)]] with the damped Newton method of
      !! [[mp_solve_point]].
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

      real(pr) :: g(size(X)) !! Specification gradient.
      real(pr) :: lower(size(X)) !! Lower bounds.
      real(pr) :: upper(size(X)) !! Upper bounds.
      logical :: ok !! Convergence flag.

      g = 0
      g(ns) = 1
      lower = -huge(1._pr)
      upper = huge(1._pr)
      call composition_range(z0, zi, lower(size(X)), upper(size(X)))
      call mp_solve_point(&
         residual, np, g, S, X, max_iterations, [.true., .false.], lower, upper, &
         F, dF, iters, ok)
      if (present(converged)) converged = ok
   contains
      subroutine residual(Xr, Fr, dFr)
         !! Residuals of the point.
         real(pr), intent(in) :: Xr(:) !! Vector of variables.
         real(pr), intent(out) :: Fr(:) !! Residuals.
         real(pr), intent(out) :: dFr(:, :) !! Jacobian.
         call px_residual(model, z0, zi, np, T, beta_w, x_kinds, w_kind, Xr, Fr, dFr)
      end subroutine residual
   end subroutine solve_point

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

      alpha = X(size(X))
      P = exp(X(size(X) - 1))
      call get_z(alpha, z0, zi, z)
      call mp_phases_from_X(X, np, z, beta_w, x_l, w, betas)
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
