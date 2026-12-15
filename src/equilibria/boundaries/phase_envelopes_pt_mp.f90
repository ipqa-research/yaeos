module yaeos__equilibria_boundaries_phase_envelopes_mp
   !! # Multiphase PT envelopes
   !! Trace pressure-temperature boundaries for systems with multiple phases.
   !!
   !! # Description
   !! Continues generalized multiphase equilibrium states and stores the
   !! resulting states, phase kinds, and boundary metadata in the module's
   !! envelope result type. The residuals and the continuation are shared
   !! with the other multiphase envelopes
   !! ([[yaeos__equilibria_boundaries_mp_continuation]]); the variables are
   !! \(X = [\ln K_i^l, \beta^l, \ln P, \ln T]\).
   !!
   !! # Examples
   !! ```fortran
   !! env = pt_envelope(model, z, np, kinds_x, kind_w, x_l0, w0, betas0, &
   !!                   P0, T0, ns0, dS0, beta_w)
   !! ```
   use yaeos__constants, only: pr
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_boundaries_status, only: &
      envelope_running, envelope_max_pressure, envelope_min_pressure, &
      envelope_min_temperature, envelope_phase_fraction_limit
   use yaeos__equilibria_boundaries_mp_continuation, only: &
      MPPoint, mp_append_point, mp_residual_core, mp_phases_from_X, mp_solve_point, mp_trace, &
      mp_wilson_seed

   implicit none

   private

   public :: PTEnvelMP
   public :: pt_F_NP
   public :: pt_envelope

   type :: PTEnvelMP
      !! # PTEnvelMP
      !! Multiphase pressure-temperature envelope at fixed overall composition.
      !!
      !! # Description
      !! Stores continuation points containing phase compositions, conditions,
      !! phase kinds, critical points, and why the line ended.
      !!
      !! # Examples
      !! Access the calculated states through `line%points`.
      type(MPPoint), allocatable :: points(:) !! Array of converged points.
      real(pr), allocatable :: Tc(:) !! Critical temperatures.
      real(pr), allocatable :: Pc(:) !! Critical pressures.
      integer :: status
      !! Why the line ended, see [[yaeos__equilibria_boundaries_status]].
   contains
      procedure :: write => write_envelope_PT_MP
      procedure, nopass :: solve_point
      procedure, nopass :: get_values_from_X
   end type PTEnvelMP

contains

   type(PTEnvelMP) function pt_envelope(&
      model, z, np, kinds_x, kind_w, x_l0, w0, betas0, P0, T0, ns0, dS0, beta_w, points, &
      max_pressure, allow_negative_betas, iterations, stop_conditions, &
      min_pressure, min_temperature &
      )
      !! # `pt_envelope`
      !! Calculation of a multiphase PT envelope.
      !!
      !! # Description
      !! Calculates a PT envelope with the continuation method of
      !! [[mp_trace]]: predictor-corrector with an acceptance test and step
      !! halving, a \(\ln K_i - \ln K_j\) specification with fixed steps near
      !! critical points (jumping over them), and a termination status.
      !!
      !! This function requires the system specification conditions, which are
      !! the fluid composition (\(z\)), the number of phases that are not
      !! incipient; defined as \(np\), proper intialization values, the
      !! variables that end with `0` are the initial guess; the mole fraction
      !! of the reference phase `beta_w` which when it is equal to 0 means that
      !! we are calculating a phase boundary.
      !!
      !! Crossed critical points are recorded in `Tc` and `Pc` (refined with
      !! [[critical_point]] for two-phase boundaries) and the line continues
      !! with the kinds of the two phases swapped. The line ends above
      !! `max_pressure`, below `min_pressure`, when it goes below
      !! `min_temperature` with decreasing temperature and pressure, or when
      !! a phase fraction leaves \([0, 1]\) (unless `allow_negative_betas`).
      !! The point that meets the end condition is kept as the last point
      !! (e.g. the first point above `max_pressure`). With `"stable"` root
      !! kinds the residuals are discontinuous where the stable root of a
      !! phase switches; a line that reaches such a point ends there with
      !! `envelope_discontinuity` (the solution on the other side belongs to
      !! another line).
      use yaeos__auxiliar, only: optval
      use yaeos__math_continuation, only: continuation_stopper
      use yaeos__equilibria_critical, only: critical_point, spec_CP
      class(ArModel), intent(in) :: model !! EOS used to evaluate phase properties.
      real(pr), intent(in) :: z(:)
      !! Mixture global composition.
      integer, intent(in) :: np
      !! Number of main phases.
      character(len=14), intent(in) :: kinds_x(np)
      !! Kind of the main phases.
      character(len=14), intent(in) :: kind_w
      !! Kind of the reference phase.
      real(pr), intent(in) :: x_l0(np, size(z))
      !! Initial guess for the mole fractions of each phase. arranged as
      !! an array of size `(np, nc)`, where nc is the number of components
      !! and `np` the number of main phases. Each row correspond to the
      !! composition of each main phaase.
      real(pr), intent(in) :: w0(size(z))
      !! Initial guess for the mole fractions of the
      !! reference/incipient phase.
      real(pr), intent(in) :: betas0(np)
      !! Initial guess for the fractions of the main phases. arranged as
      !! an array of size `(np)`, where `np` is the number of main phases.
      real(pr), intent(in) :: P0 !! Initial guess for the pressure [bar].
      real(pr), intent(in) :: T0 !! Initial guess for the temperature [K].
      integer, intent(in) :: ns0
      !! Number of the specified variable.
      !! The variable to be specified. This is the variable that will be
      !! used to calculate the first point of the envelope. The variable
      !! can be any of the variables in the vector X, but it is recommended
      !! to use the temperature or pressure. The variables are aranged as
      !! follows:
      !!
      !! - `X(1:nc*np) = ln(K_i^l)`: \(\frac{x_i^l}{w_i}\)
      !! - `X(nc*np+1:nc*np+np) = \beta_i^l`: Fraction of each main phase.
      !! - `X(nc*np+np+1) = ln(P)`: Pressure [bar].
      !! - `X(nc*np+np+2) = ln(T)`: Temperature [K].
      real(pr), intent(in) :: dS0
      !! Step size of the specification for the next point.
      !! This is the step size that will be used to calculate the next point.
      !! Inside the algorithm this value is modified to adapt the step size
      !! to facilitate the convergence of each point.
      real(pr), intent(in) :: beta_w
      !! Fraction of the reference (incipient) phase.
      integer, optional, intent(in) :: points
      !! Number of points to calculate.
      real(pr), optional, intent(in) :: max_pressure
      !! Maximum pressure [bar] to calculate, defaults to 2000.
      !! If the pressure of the point is greater than this value, the
      !! calculation is stopped.
      !! This is useful to avoid calculating envelopes that go to infinite
      !! values of pressure.
      logical, optional, intent(in) :: allow_negative_betas
      !! Do not stop calculating when there are negative values of beta.
      integer, optional, intent(in) :: iterations
      !! Maximum Newton iterations to correct each point, defaults to 10
      !! (at least 50 near critical points).
      procedure(continuation_stopper), optional :: stop_conditions
      !! Optional function evaluated before each step; if it returns true
      !! the line ends with status `envelope_user_stop`.
      real(pr), optional, intent(in) :: min_pressure
      !! Minimum pressure [bar], defaults to \(10^{-5}\). The line ends
      !! below this pressure.
      real(pr), optional, intent(in) :: min_temperature
      !! Minimum temperature [K], defaults to 200. The line ends below this
      !! temperature when both temperature and pressure are decreasing.

      type(MPPoint), allocatable :: env_points(:) !! Accepted points.
      integer :: n_points !! Number of accepted points in `env_points`.
      real(pr) :: X(size(z)*np + np + 2) !! Vector of variables.
      real(pr) :: max_P !! Maximum pressure [bar].
      logical :: anb !! Allow negative betas.
      integer :: nc !! Number of components.
      integer :: nX !! Number of variables.
      integer :: l !! Phase index.
      character(len=14) :: x_kinds(np) !! Root kinds of the main phases.
      character(len=14) :: w_kind !! Root kind of the reference phase.
      logical :: jumps !! Report discontinuities of the residuals ("stable" kinds).

      real(pr) :: min_P !! Minimum pressure [bar].
      real(pr) :: min_T !! Minimum temperature [K].

      nc = size(z)
      nX = nc*np + np + 2
      max_P = optval(max_pressure, 2000._pr)
      min_P = optval(min_pressure, 1e-5_pr)
      min_T = optval(min_temperature, 200._pr)
      anb = optval(allow_negative_betas, .false.)
      x_kinds = kinds_x
      w_kind = kind_w

      do l=1,np
         X((l-1)*nc + 1:l*nc) = log(x_l0(l, :)/w0)
      end do
      X(nc*np + 1:nc*np + np) = betas0
      X(nX - 1) = log(P0)
      X(nX) = log(T0)

      n_points = 0

      allocate(env_points(0), pt_envelope%Tc(0), pt_envelope%Pc(0))

      ! With "stable" root kinds the residuals jump where the stable root of
      ! a phase switches: the line ends there with envelope_discontinuity.
      jumps = any(kinds_x == "stable") .or. kind_w == "stable"

      if (present(stop_conditions)) then
         call mp_trace(&
            nc, np, X, ns0, dS0, [.true., .true.], residual, save_point, &
            check_point, on_critical, optval(points, 1000), &
            optval(iterations, 10), pt_envelope%status, &
            stop_conditions=stop_conditions, reseed=reseed, detect_discontinuities=jumps, &
            keep_end_point=.true.)
      else
         call mp_trace(&
            nc, np, X, ns0, dS0, [.true., .true.], residual, save_point, &
            check_point, on_critical, optval(points, 1000), &
            optval(iterations, 10), pt_envelope%status, reseed=reseed, &
            detect_discontinuities=jumps, keep_end_point=.true.)
      end if

      env_points = env_points(:n_points)
      call move_alloc(env_points, pt_envelope%points)

   contains

      subroutine residual(Xr, F, dF)
         !! Equilibrium residuals in terms of \([\ln K, \beta, \ln P, \ln T]\).
         real(pr), intent(in) :: Xr(:) !! Vector of variables.
         real(pr), intent(out) :: F(:) !! Residuals.
         real(pr), intent(out) :: dF(:, :) !! Jacobian.
         real(pr) :: Vl(np) !! Main-phase volumes [L/mol].
         real(pr) :: Vw !! Reference-phase volume [L/mol].
         call pt_residual(model, z, np, beta_w, x_kinds, w_kind, Xr, F, dF, Vl, Vw)
      end subroutine residual

      subroutine reseed(Xr)
         !! Wilson equilibrium ratios at the initial conditions.
         real(pr), intent(in out) :: Xr(:) !! Initial guess.
         call mp_wilson_seed(model, nc, np, exp(Xr(nX - 1)), exp(Xr(nX)), x_kinds, w_kind, Xr)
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
         real(pr) :: P !! Pressure [bar].
         real(pr) :: T !! Temperature [K].

         call get_values_from_X(Xp, np, z, beta_w, x_l, w, betas, P, T)
         call mp_append_point(env_points, n_points, MPPoint(&
            np=np, nc=nc, betas=betas, P=P, T=T, x_l=x_l, w=w, beta_w=beta_w, &
            iters=iters, ns=ns, kinds_x=x_kinds, kind_w=w_kind, S=S, dS=dS))
      end subroutine save_point

      integer function check_point(X_last, Xp)
         !! Pressure, temperature and phase-fraction limits.
         real(pr), intent(in) :: X_last(:) !! Last saved point.
         real(pr), intent(in) :: Xp(:) !! Accepted point.
         real(pr) :: P !! Pressure [bar].
         real(pr) :: T !! Temperature [K].
         real(pr) :: betas(np) !! Main-phase fractions.

         P = exp(Xp(nX - 1))
         T = exp(Xp(nX))
         betas = Xp(nc*np + 1:nc*np + np)

         check_point = envelope_running
         if (P > max_P) then
            check_point = envelope_max_pressure
         else if (P < min_P) then
            check_point = envelope_min_pressure
         else if (T < min_T .and. Xp(nX) < X_last(nX) .and. Xp(nX - 1) < X_last(nX - 1)) then
            check_point = envelope_min_temperature
         else if (.not. anb .and. (any(betas < -1e-10_pr) .or. any(betas > 1 + 1e-10_pr))) then
            check_point = envelope_phase_fraction_limit
         end if
      end function check_point

      subroutine on_critical(lc, Xc, end_line)
         !! Record a crossed critical point (refined for two-phase
         !! boundaries) and swap the kinds of the two phases.
         integer, intent(in) :: lc !! Phase that crossed the critical point.
         real(pr), intent(in) :: Xc(:) !! Interpolated critical point.
         logical, intent(out) :: end_line !! Never ends the line.
         type(EquilibriumState) :: cp
         real(pr) :: Tc !! Critical temperature [K].
         real(pr) :: Pc !! Critical pressure [bar].
         character(len=14) :: kind_tmp !! Swap buffer.

         end_line = .false.
         Pc = exp(Xc(nX - 1))
         Tc = exp(Xc(nX))

         if (np == 1 .and. beta_w == 0) then
            cp = critical_point(&
               model, z, z, spec=spec_CP%a, S=0.5_pr, max_iters=200, T0=Tc, P0=Pc)
            if (cp%iters < 200 .and. abs(log(cp%T/Tc)) < 5e-2_pr .and. abs(log(cp%P/Pc)) < 5e-2_pr) then
               Tc = cp%T
               Pc = cp%P
            end if
         end if

         pt_envelope%Tc = [pt_envelope%Tc, Tc]
         pt_envelope%Pc = [pt_envelope%Pc, Pc]

         kind_tmp = w_kind
         w_kind = x_kinds(lc)
         x_kinds(lc) = kind_tmp
      end subroutine on_critical
   end function pt_envelope

   subroutine pt_residual(model, z, np, beta_w, kinds_x, kind_w, X, F, dF, Vl, Vw)
      !! # pt_residual
      !! Multiphase residuals at constant composition, without the
      !! specification, in terms of \(X = [\ln K_i^l, \beta^l, \ln P, \ln T]\).
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z(:) !! Mixture global composition.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: beta_w !! Fraction of the reference phase.
      character(len=14), intent(in) :: kinds_x(np) !! Root kinds of the main phases.
      character(len=14), intent(in) :: kind_w !! Root kind of the reference phase.
      real(pr), intent(in) :: X(:) !! Vector of variables.
      real(pr), intent(out) :: F(:) !! Residuals, size `size(X) - 1`.
      real(pr), intent(out) :: dF(:, :) !! Jacobian, shape `(size(X) - 1, size(X))`.
      real(pr), intent(out) :: Vl(np) !! Main-phase volumes [L/mol].
      real(pr), intent(out) :: Vw !! Reference-phase volume [L/mol].

      real(pr) :: dzda(size(z)) !! The feed does not depend on \(\alpha\).
      real(pr) :: dF_dlnP(size(X) - 1) !! Derivatives wrt \(\ln P\).
      real(pr) :: dF_dlnT(size(X) - 1) !! Derivatives wrt \(\ln T\).
      real(pr) :: dF_dalpha(size(X) - 1) !! Derivatives wrt \(\alpha\) (zero).
      integer :: nc !! Number of components.
      integer :: nX !! Number of variables.

      nc = size(z)
      nX = size(X)
      dzda = 0
      call mp_residual_core(&
         model, z, dzda, np, exp(X(nX - 1)), exp(X(nX)), beta_w, kinds_x, kind_w, &
         transpose(reshape(X(:nc*np), [nc, np])), X(nc*np + 1:nc*np + np), &
         F, dF(:, :nX - 2), dF_dlnP, dF_dlnT, dF_dalpha, Vl, Vw)
      dF(:, nX - 1) = dF_dlnP
      dF(:, nX) = dF_dlnT
   end subroutine pt_residual

   subroutine pt_F_NP(model, z, np, beta_w, kinds_x, kind_w, X, ns, S, F, dF, Vl, Vw)
      !! # pt_F_NP
      !!
      !! # Description
      !! Multiphase equilibrium equations at constant composition (see
      !! [[mp_residual_core]]) closed with the specification \(X_{ns} = S\)
      !! (`ns > 0`).
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z(:) !! Mixture global composition.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: beta_w !! Fraction of the reference (incipient) phase.
      character(len=14), intent(in) :: kinds_x(np) !! Kind of the main phases.
      character(len=14), intent(in) :: kind_w !! Kind of the reference phase.
      real(pr), intent(in)  :: X(:) !! Vector of variables.
      integer, intent(in)  :: ns !! Number of specification.
      real(pr), intent(in)  :: S !! Specification value.
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated.
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix.
      real(pr), intent(out) :: Vw !! Reference-phase molar volume [L/mol].
      real(pr), intent(out) :: Vl(np) !! Molar volumes of the main phases [L/mol].

      integer :: nX !! Number of variables.

      nX = size(X)
      call pt_residual(model, z, np, beta_w, kinds_x, kind_w, X, F(:nX - 1), dF(:nX - 1, :), Vl, Vw)
      F(nX) = X(ns) - S
      dF(nX, :) = 0
      dF(nX, ns) = 1
   end subroutine pt_F_NP

   subroutine solve_point(model, z, np, beta_w, kinds_x, kind_w, X, ns, S, dXdS, F, dF, Vl, Vw, iters, max_iterations)
      !! # `solve_point
      !! Solve a multiphase phase equilbiria at a fixed $T,P,\beta^w$
      !!
      !! # Description
      !! Solves [[pt_F_NP]] with the damped Newton method of
      !! [[mp_solve_point]].
      class(ArModel), intent(in) :: model !! Model to use.
      real(pr), intent(in) :: z(:) !! Mixture global composition.
      integer, intent(in) :: np !! Number of main phases
      real(pr), intent(in) :: beta_w !! Fraction of the reference (incipient) phase
      character(len=14), intent(in) :: kinds_x(np) !! Kind of the main phases
      character(len=14), intent(in) :: kind_w !! Kind of the reference phase
      real(pr), intent(in out)  :: X(:) !! Vector of variables
      integer, intent(in)  :: ns !! Number of specification
      real(pr), intent(in)  :: S !! Specification value
      real(pr), intent(in) :: dXdS(size(X)) !! Continuation tangent \(dX/dS\) (unused).
      real(pr), intent(out) :: F(size(X)) !! Vector of functions valuated
      real(pr), intent(out) :: df(size(X), size(X)) !! Jacobian matrix
      real(pr), intent(out) :: Vl(np) !! Main phases volumes
      real(pr), intent(out) :: Vw !! Reference phase volume
      integer, intent(out) :: iters
      !! Number of iterations to solve the current point
      integer, intent(in) :: max_iterations
      !! Maximum number of iterations to solve the point

      real(pr) :: g(size(X)) !! Specification gradient.
      real(pr) :: lower(size(X)) !! Lower bounds.
      real(pr) :: upper(size(X)) !! Upper bounds.
      logical :: ok !! Convergence flag.

      g = 0
      g(ns) = 1
      lower = -huge(1._pr)
      upper = huge(1._pr)
      call mp_solve_point(&
         residual, np, g, S, X, max_iterations, [.true., .true.], lower, upper, &
         F, dF, iters, ok)
      call pt_F_NP(model, z, np, beta_w, kinds_x, kind_w, X, ns, S, F, dF, Vl, Vw)
   contains
      subroutine residual(Xr, Fr, dFr)
         !! Residuals of the point.
         real(pr), intent(in) :: Xr(:) !! Vector of variables.
         real(pr), intent(out) :: Fr(:) !! Residuals.
         real(pr), intent(out) :: dFr(:, :) !! Jacobian.
         real(pr) :: Vlr(np) !! Main-phase volumes [L/mol].
         real(pr) :: Vwr !! Reference-phase volume [L/mol].
         call pt_residual(model, z, np, beta_w, kinds_x, kind_w, Xr, Fr, dFr, Vlr, Vwr)
      end subroutine residual
   end subroutine solve_point

   subroutine get_values_from_X(X, np, z, beta_w, x_l, w, betas, P, T)
      !! # get_values_from_X
      !! Extract the values of the variables from the vector X.
      !!
      real(pr), intent(in) :: X(:) !! Vector of variables.
      integer, intent(in) :: np !! Number of main phases.
      real(pr), intent(in) :: z(:) !! Mixture composition.
      real(pr), intent(in) :: beta_w !! Fraction of the reference phase.
      real(pr), intent(out) :: x_l(np, size(z)) !! Mole fractions of the main phases.
      real(pr), intent(out) :: w(size(z)) !! Mole fractions of the incipient phase.
      real(pr), intent(out) :: betas(np) !! Fractions of the main phases.
      real(pr), intent(out) :: P !! Pressure [bar].
      real(pr), intent(out) :: T !! Temperature [K].

      P = exp(X(size(X) - 1))
      T = exp(X(size(X)))
      call mp_phases_from_X(X, np, z, beta_w, x_l, w, betas)
   end subroutine get_values_from_X

   subroutine write_envelope_PT_MP(env, unit)
      !! # write_envelope_PT_MP
      !! Write a multiphase PT envelope with one block per phase-boundary section.
      class(PTEnvelMP), intent(in) :: env !! Multiphase envelope to serialize.
      integer, intent(in) :: unit !! Output unit number.

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      integer :: k !! Loop index `k`.
      integer :: np !! Number of phases.
      integer :: nc !! Number of components.
      integer :: n_beta
      integer :: n_phase
      integer :: ns
      integer :: its !! Iteration count.
      real(pr) :: S
      real(pr) :: dS
      real(pr) :: P
      real(pr) :: T
      real(pr), allocatable :: betas(:) !! Phase fractions for the main phases.
      real(pr), allocatable :: w(:) !! Reference/trial phase composition.
      real(pr), allocatable :: x_l(:, :) !! Main-phase compositions.

      character(len=20) :: str_k
      character(len=20) :: str_ph
      character(len=20) :: hdr

      np = size(env%points)

      ! --- Header Generation ---
      if (np > 0) then
         nc      = size(env%points(1)%w)
         n_beta  = size(env%points(1)%betas)
         n_phase = size(env%points(1)%x_l, dim=1)

         ! Write scalar headers (width 3 for I3, width 25 for E25.15)
         write(unit, '(A)', advance='no') center_str('its', 3) // '  '
         write(unit, '(A)', advance='no') center_str('ns', 3) // '  '
         write(unit, '(A)', advance='no') center_str('S', 25) // '  '
         write(unit, '(A)', advance='no') center_str('dS', 25) // '  '
         write(unit, '(A)', advance='no') center_str('P', 25) // '  '
         write(unit, '(A)', advance='no') center_str('T', 25) // '  '

         ! Beta headers
         do j = 1, n_beta
            write(str_k, '(I0)') j
            hdr = 'beta' // trim(str_k)
            write(unit, '(A)', advance='no') center_str(hdr, 25) // '  '
         end do

         ! Overall composition headers (w_1, w_2, ...)
         do j = 1, nc
            write(str_k, '(I0)') j
            hdr = 'w_' // trim(str_k)
            write(unit, '(A)', advance='no') center_str(hdr, 25) // '  '
         end do

         ! Phase composition headers (x_1^1, x_2^1, ... x_nc^nphase)
         do j = 1, n_phase
            write(str_ph, '(I0)') j
            do k = 1, nc
               write(str_k, '(I0)') k
               hdr = 'x_' // trim(str_k) // '^' // trim(str_ph)
               write(unit, '(A)', advance='no') center_str(hdr, 25) // '  '
            end do
         end do

         write(unit, *) ! End header line
      end if

      ! --- Data Output ---
      do i = 1, np
         P     = env%points(i)%P
         T     = env%points(i)%T
         betas = env%points(i)%betas
         w     = env%points(i)%w
         x_l   = env%points(i)%x_l
         its   = env%points(i)%iters
         ns    = env%points(i)%ns
         S     = env%points(i)%S
         dS    = env%points(i)%dS

         write(unit, "(I3,2x,I3,*(E25.15,2x))") its, ns, S, dS, P, T, betas, w, &
            (x_l(j, :), j=1, size(x_l, dim=1))
      end do

   contains

      ! Helper function to center a string within a fixed width field
      pure function center_str(text, width) result(res)
         !! # center_str
         !!
         !! # Description
         !! Center a string in a fixed-width field for the formatted table header.
         character(len=*), intent(in) :: text !! Text to center.
         integer, intent(in) :: width !! Output field width in characters.
         character(len=width) :: res !! Centered or truncated text.
         integer :: l !! Loop/phase index.
         integer :: pad

         l = len_trim(text)
         if (l >= width) then
            res = text(1:width)
         else
            pad = (width - l) / 2
            res = ' '
            res(pad + 1 : pad + l) = trim(text)
         end if
      end function center_str

   end subroutine write_envelope_PT_MP

end module yaeos__equilibria_boundaries_phase_envelopes_mp
