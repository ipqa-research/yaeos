module yaeos__equilibria_boundaries_phase_envelopes_mp_tx
   !! # Multiphase temperature-composition envelopes
   !! Continue multiphase phase boundaries in temperature and feed composition at fixed pressure.
   !!
   !! # Description
   !! The module solves multiphase equilibrium residuals along a composition
   !! interpolation path and records the resulting equilibrium states. The
   !! residuals and the continuation are shared with the other multiphase
   !! envelopes ([[yaeos__equilibria_boundaries_mp_continuation]]); the
   !! variables are \(X = [\ln K_i^l, \beta^l, \ln T, \alpha]\).
   !!
   !! # Examples
   !! ```fortran
   !! env = tx_envelope(model, z0, zi, np, P, kinds_x, kind_w, &
   !!                   x_l0, w0, betas0, T0, alpha0, ns0, dS0, beta_w)
   !! ```
   use yaeos__constants, only: pr
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_boundaries_auxiliar, only: get_z, composition_range
   use yaeos__equilibria_boundaries_status, only: envelope_running
   use yaeos__equilibria_boundaries_mp_continuation, only: &
      MPPoint, mp_append_point, mp_residual_core, mp_phases_from_X, mp_solve_point, mp_trace, &
      mp_wilson_seed

   implicit none

   private

   public :: TXEnvelMP
   public :: tx_F_NP
   public :: tx_envelope

   type :: TXEnvelMP
      !! # TXEnvelMP
      !! Multiphase temperature-composition envelope at fixed pressure.
      !!
      !! # Description
      !! Stores converged multiphase states, their feed interpolation
      !! coordinates, critical markers, and why the line ended.
      !!
      !! # Examples
      !! Access the converged states through `line%points`.
      type(MPPoint), allocatable :: points(:) !! Array of converged points.
      real(pr), allocatable :: alpha(:) !! Molar relation between the two mixtures.
      real(pr), allocatable :: z0(:) !! Original mixture mole fractions.
      real(pr), allocatable :: zi(:) !! Other mixture mole fractions.
      real(pr), allocatable :: ac(:) !! Critical alphas.
      real(pr), allocatable :: Tc(:) !! Critical temperatures [K]
      character(len=14), allocatable :: kinds_x(:) !! Kinds of the main phases (unused)
      character(len=14), allocatable :: kind_w(:) !! Kind of the reference phase (unused)
      integer :: status
      !! Why the line ended, see [[yaeos__equilibria_boundaries_status]].
   contains
      procedure :: write => write_envelope_Tx_MP
      procedure, nopass :: solve_point
      procedure, nopass :: get_values_from_X
   end type TXEnvelMP

contains

   type(TXEnvelMP) function tx_envelope(&
      model, z0, zi, np, P, kinds_x, kind_w, &
      x_l0, w0, betas0, T0, alpha0, ns0, dS0, beta_w, points, iterations, &
      stop_conditions &
      )
      !! # tx_envelope
      !! Calculate the multiphase isobar of a mixture.
      !!
      !! # Description
      !! Calculates a phase boundary at constant pressure between two feeds
      !! with the continuation method of [[mp_trace]] (step acceptance and
      !! halving, \(\ln K_i - \ln K_j\) specification near critical points,
      !! exact handling of crossed critical points, termination status).
      !!
      !! When the line has one main phase and no reference-phase fraction, a
      !! crossed critical point is refined with [[critical_point]] at the line
      !! pressure. In binary systems the line ends exactly at the critical
      !! point, which is added as the last point. Otherwise the critical point
      !! is recorded and the line continues with the phase kinds swapped. The
      !! feed is kept in the composition range, and the line ends exactly at
      !! its boundary.
      use yaeos__auxiliar, only: optval
      use yaeos__math_continuation, only: continuation_stopper
      use yaeos__equilibria_critical, only: critical_point, spec_CP
      class(ArModel), intent(in) :: model
      !!  Model to use for the calculations.
      real(pr), intent(in) :: z0(:)
      !! Initial mixture composition.
      real(pr), intent(in) :: zi(:)
      !! Second mixture composition.
      integer, intent(in) :: np
      !! Number of main phases.
      real(pr), intent(in) :: P
      !! Pressure [bar].
      character(len=14), intent(in) :: kinds_x(np)
      !! Kinds of the main phases. Can be "liquid", "vapor", "stable"
      character(len=14), intent(in) :: kind_w
      !! Kind of the reference phase. Can be "liquid", "vapor", "stable"
      real(pr), intent(in) :: x_l0(np, size(z0))
      !! Mole fractions matrix of the main phases at the initial point. Each
      !! row corresponds to a phase, and each column corresponds to a
      !! component.
      real(pr), intent(in) :: w0(size(z0))
      !! Mole fractions of the incipient/reference phase at the initial point.
      real(pr), intent(in) :: betas0(np)
      !! Mole fractions of each main phases at the initial point.
      real(pr), intent(in) :: T0
      !! Initial Temperature [K].
      real(pr), intent(in) :: alpha0
      !! Initial value of the \(\alpha\) variable.
      integer, intent(in) :: ns0
      !! Number of the specified variable. This is the variable that will be
      !! used to specify the next point. The first \(nc \cdot np\) variables
      !! correspond to the \(\ln K_i^l\) of each phase, sorted by phases
      !! (\([\ln K_1^1, \ln K_2^1, \dots, \ln K_{nc}^1,
      !! \dots, \ln K_{nc}^{np}]\)).
      !! The next \(np\) variables are the mole fractions of each main phase.
      !! The last two variables are \(\ln T\) and \(\alpha\), respectively.
      real(pr), intent(in) :: dS0
      !! Step size of the specification for the next point.
      real(pr), intent(in) :: beta_w
      !! Fraction of the reference (incipient) phase.
      integer, optional, intent(in) :: points
      !! Number of points to calculate in the envelope. If not specified,
      !! the default value is 1000.
      integer, optional, intent(in) :: iterations
      !! Maximum Newton iterations to correct each point, defaults to 100.
      procedure(continuation_stopper), optional :: stop_conditions
      !! Optional function evaluated before each step; if it returns true
      !! the line ends with status `envelope_user_stop`.

      type(MPPoint), allocatable :: env_points(:) !! Accepted points.
      integer :: n_points !! Number of accepted points in `env_points`.
      real(pr), allocatable :: alphas(:) !! \(\alpha\) of the accepted points.
      real(pr) :: X(size(z0)*np + np + 2) !! Vector of variables.
      real(pr) :: lower(size(z0)*np + np + 2) !! Lower bounds of the variables.
      real(pr) :: upper(size(z0)*np + np + 2) !! Upper bounds of the variables.
      integer :: nc !! Number of components.
      integer :: nX !! Number of variables.
      integer :: l !! Phase index.
      character(len=14) :: x_kinds(np) !! Root kinds of the main phases.
      character(len=14) :: w_kind !! Root kind of the reference phase.

      nc = size(z0)
      nX = nc*np + np + 2
      x_kinds = kinds_x
      w_kind = kind_w

      do l=1,np
         X((l-1)*nc + 1:l*nc) = log(x_l0(l, :)/w0)
      end do
      X(nc*np + 1:nc*np + np) = betas0
      X(nX - 1) = log(T0)
      X(nX) = alpha0

      lower = -huge(1._pr)
      upper = huge(1._pr)
      call composition_range(z0, zi, lower(nX), upper(nX))

      n_points = 0

      allocate(env_points(0), alphas(0), tx_envelope%ac(0), tx_envelope%Tc(0))
      tx_envelope%z0 = z0
      tx_envelope%zi = zi

      if (present(stop_conditions)) then
         call mp_trace(&
            nc, np, X, ns0, dS0, [.true., .false.], residual, save_point, &
            check_point, on_critical, optval(points, 1000), &
            optval(iterations, 100), tx_envelope%status, lower, upper, &
            stop_conditions, reseed=reseed)
      else
         call mp_trace(&
            nc, np, X, ns0, dS0, [.true., .false.], residual, save_point, &
            check_point, on_critical, optval(points, 1000), &
            optval(iterations, 100), tx_envelope%status, lower, upper, reseed=reseed)
      end if

      env_points = env_points(:n_points)
      call move_alloc(env_points, tx_envelope%points)
      call move_alloc(alphas, tx_envelope%alpha)

   contains

      subroutine residual(Xr, F, dF)
         !! Equilibrium residuals in terms of \([\ln K, \beta, \ln T, \alpha]\).
         real(pr), intent(in) :: Xr(:) !! Vector of variables.
         real(pr), intent(out) :: F(:) !! Residuals.
         real(pr), intent(out) :: dF(:, :) !! Jacobian.
         call tx_residual(model, z0, zi, np, P, beta_w, x_kinds, w_kind, Xr, F, dF)
      end subroutine residual

      subroutine reseed(Xr)
         !! Wilson equilibrium ratios at the initial conditions.
         real(pr), intent(in out) :: Xr(:) !! Initial guess.
         call mp_wilson_seed(model, nc, np, P, exp(Xr(nX - 1)), x_kinds, w_kind, Xr)
      end subroutine reseed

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
         real(pr) :: T !! Temperature [K].
         real(pr) :: alpha !! \(\alpha\).

         call get_values_from_X(Xp, np, z0, zi, beta_w, x_l, w, betas, T, alpha)
         call mp_append_point(env_points, n_points, MPPoint(&
            np=np, nc=nc, betas=betas, P=P, T=T, x_l=x_l, w=w, beta_w=beta_w, &
            iters=iters, ns=ns, kinds_x=x_kinds, kind_w=w_kind, S=S, dS=dS))
         alphas = [alphas, alpha]
      end subroutine save_point

      integer function check_point(X_last, Xp)
         !! No envelope-specific end conditions.
         real(pr), intent(in) :: X_last(:) !! Last saved point.
         real(pr), intent(in) :: Xp(:) !! Accepted point.
         check_point = envelope_running
      end function check_point

      subroutine on_critical(lc, Xc, end_line)
         !! Record a crossed critical point, refined at the line pressure for
         !! two-phase boundaries; end binary lines at it, otherwise swap the
         !! phase kinds.
         integer, intent(in) :: lc !! Phase that crossed the critical point.
         real(pr), intent(in) :: Xc(:) !! Interpolated critical point.
         logical, intent(out) :: end_line !! End the line at the critical point.
         type(EquilibriumState) :: cp
         real(pr) :: ac !! Critical \(\alpha\).
         real(pr) :: Tc !! Critical temperature [K].
         real(pr) :: a_cp !! \(\alpha\) of the refined critical point.
         real(pr) :: dz(nc) !! \(z_i - z_0\).
         real(pr) :: zc(nc) !! Critical composition.
         real(pr) :: x_lc(np, nc) !! Main-phase compositions at the critical point.
         character(len=14) :: kind_tmp !! Swap buffer.
         integer :: j !! Phase index.

         ac = Xc(nX)
         Tc = exp(Xc(nX - 1))
         end_line = .false.

         if (np == 1 .and. beta_w == 0) then
            cp = critical_point(&
               model, z0, zi, spec=spec_CP%P, S=log(P), max_iters=200, T0=Tc, a0=ac, P0=P)
            dz = zi - z0
            a_cp = dot_product(cp%x - z0, dz)/dot_product(dz, dz)
            if (cp%iters < 200 .and. abs(a_cp - ac) < 1e-2_pr .and. abs(log(cp%T/Tc)) < 5e-2_pr) then
               ac = a_cp
               Tc = cp%T
            end if
         end if

         tx_envelope%Tc = [tx_envelope%Tc, Tc]
         tx_envelope%ac = [tx_envelope%ac, ac]

         if (nc == 2 .and. np == 1) then
            ! The binary line ends at the critical point, x = w = z.
            end_line = .true.
            call get_z(ac, z0, zi, zc)
            do j=1,np
               x_lc(j, :) = zc
            end do
            call mp_append_point(env_points, n_points, MPPoint(&
               np=np, nc=nc, betas=Xc(nc*np + 1:nc*np + np), P=P, T=Tc, &
               x_l=x_lc, w=zc, beta_w=beta_w, iters=0, ns=0, &
               kinds_x=x_kinds, kind_w=w_kind))
            alphas = [alphas, ac]
         else
            kind_tmp = w_kind
            w_kind = x_kinds(lc)
            x_kinds(lc) = kind_tmp
         end if
      end subroutine on_critical
   end function tx_envelope

   subroutine tx_residual(model, z0, zi, np, P, beta_w, kinds_x, kind_w, X, F, dF)
      !! # tx_residual
      !! Multiphase residuals at constant pressure, without the
      !! specification, in terms of \(X = [\ln K_i^l, \beta^l, \ln T, \alpha]\).
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z0(:) !! First mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: P !! Pressure [bar].
      real(pr), intent(in) :: beta_w !! Fraction of the reference phase.
      character(len=14), intent(in) :: kinds_x(np) !! Root kinds of the main phases.
      character(len=14), intent(in) :: kind_w !! Root kind of the reference phase.
      real(pr), intent(in) :: X(:) !! Vector of variables.
      real(pr), intent(out) :: F(:) !! Residuals, size `size(X) - 1`.
      real(pr), intent(out) :: dF(:, :) !! Jacobian, shape `(size(X) - 1, size(X))`.

      real(pr) :: z(size(z0)) !! Feed composition.
      real(pr) :: dzda(size(z0)) !! \(dz/d\alpha\).
      real(pr) :: dF_dlnP(size(X) - 1) !! Derivatives wrt \(\ln P\) (unused).
      real(pr) :: dF_dlnT(size(X) - 1) !! Derivatives wrt \(\ln T\).
      real(pr) :: dF_dalpha(size(X) - 1) !! Derivatives wrt \(\alpha\).
      real(pr) :: Vl(np) !! Main-phase volumes [L/mol].
      real(pr) :: Vw !! Reference-phase volume [L/mol].
      integer :: nc !! Number of components.
      integer :: nX !! Number of variables.

      nc = size(z0)
      nX = size(X)
      call get_z(X(nX), z0, zi, z, dzda)
      call mp_residual_core(&
         model, z, dzda, np, P, exp(X(nX - 1)), beta_w, kinds_x, kind_w, &
         transpose(reshape(X(:nc*np), [nc, np])), X(nc*np + 1:nc*np + np), &
         F, dF(:, :nX - 2), dF_dlnP, dF_dlnT, dF_dalpha, Vl, Vw)
      dF(:, nX - 1) = dF_dlnT
      dF(:, nX) = dF_dalpha
   end subroutine tx_residual

   subroutine tx_F_NP(model, z0, zi, np, P, beta_w, kinds_x, kind_w, &
      X, ns, S, F, dF)
      !! # tx_F_NP
      !!
      !! # Description
      !! Multiphase equilibrium equations at constant pressure (see
      !! [[mp_residual_core]]) closed with the specification \(X_{ns} = S\).
      class(ArModel), intent(in) :: model !! EOS used to evaluate phase properties.
      real(pr), intent(in) :: z0(:) !! First limiting feed composition.
      real(pr), intent(in) :: zi(:) !! Second limiting feed composition.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: beta_w !! Fraction of the reference (incipient) phase.
      character(len=14), intent(in) :: kinds_x(np) !! Kinds of the main phases.
      character(len=14), intent(in) :: kind_w !! Kind of the reference phase.
      real(pr), intent(in)  :: X(:) !! Vector of variables.
      integer, intent(in)  :: ns !! Number of specification.
      real(pr), intent(in)  :: S !! Specification value.
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated.
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix.

      integer :: nX !! Number of variables.

      nX = size(X)
      call tx_residual(model, z0, zi, np, P, beta_w, kinds_x, kind_w, X, F(:nX - 1), dF(:nX - 1, :))
      F(nX) = X(ns) - S
      dF(nX, :) = 0
      dF(nX, ns) = 1
   end subroutine tx_F_NP

   subroutine solve_point(&
      model, z0, zi, np, P, beta_w, kinds_x, kind_w, &
      X, ns, S, dXdS, F, dF, iters, max_iterations, converged)
      !! # solve_point
      !! Solve a point in the multiphase envelope.
      !!
      !! # Description
      !! Solves [[tx_F_NP]] with the damped Newton method of [[mp_solve_point]].
      class(ArModel), intent(in) :: model
      !! Model to use for the calculations.
      real(pr), intent(in) :: z0(:)
      !! Initial mixture composition.
      real(pr), intent(in) :: zi(:)
      !! Second mixture composition.
      integer, intent(in) :: np
      !! Number of main phases.
      real(pr), intent(in) :: P
      !! Presure [bar].
      real(pr), intent(in) :: beta_w
      !! Fraction of the reference (incipient) phase
      character(len=14), intent(in) :: kinds_x(np) !! Kinds of the main phases
      character(len=14), intent(in) :: kind_w !! Kind of the reference phase
      real(pr), intent(in out)  :: X(:) !! Vector of variables
      integer, intent(in)  :: ns !! Number of specification
      real(pr), intent(in)  :: S !! Specification value
      real(pr), intent(in) :: dXdS(size(X)) !! Tangent from the preceding point (unused).
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix
      integer, intent(out) :: iters !! Newton iterations used.
      integer, intent(in) :: max_iterations
      !! Maximum number of iterations to solve the point.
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
         call tx_residual(model, z0, zi, np, P, beta_w, kinds_x, kind_w, Xr, Fr, dFr)
      end subroutine residual
   end subroutine solve_point

   subroutine get_values_from_X(X, np, z0, zi, beta_w, x_l, w, betas, T, alpha)
      !! # get_values_from_X
      !! Extract the values of the variables from the vector X.
      real(pr), intent(in) :: X(:) !! Vector of variables.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: z0(:) !! Initial mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      real(pr), intent(in) :: beta_w !! Reference phase beta.
      real(pr), intent(out) :: x_l(np, size(z0)) !! Mole fractions of the main phases.
      real(pr), intent(out) :: w(size(z0)) !! Mole fractions of the incipient phase.
      real(pr), intent(out) :: betas(np) !! Fractions of the main phases.
      real(pr), intent(out) :: T !! Temperature [K].
      real(pr), intent(out) :: alpha !! \(\alpha\).

      real(pr) :: z(size(z0)) !! Feed or overall composition.

      alpha = X(size(X))
      T = exp(X(size(X) - 1))
      call get_z(alpha, z0, zi, z)
      call mp_phases_from_X(X, np, z, beta_w, x_l, w, betas)
   end subroutine get_values_from_X

   subroutine write_envelope_TX_MP(env, unit)
      !! # write_envelope_TX_MP
      !! Write the multiphase envelope to a file.
      class(TXEnvelMP), intent(in) :: env !! Envelope to write.
      integer, intent(in) :: unit !! Unit to write the envelope to.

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
   end subroutine write_envelope_TX_MP
end module yaeos__equilibria_boundaries_phase_envelopes_mp_tx
