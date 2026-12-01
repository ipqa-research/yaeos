module yaeos__equilibria_boundaries_phase_envelopes_px
   !! # Pressure-composition phase envelopes
   !! Continue a two-phase boundary at fixed temperature between limiting feeds.
   !!
   !! # Description
   !! The continuation parameter \(\alpha\) interpolates the overall feed
   !! between two limiting compositions. The module returns pressure, phase
   !! compositions, phase volumes, and detected critical points in [[PXEnvel2]].
   !! The line is traced with the multiphase Px solver
   !! [[px_envelope(function)]] (one main phase and one incipient phase), so
   !! both share the same continuation, step acceptance and critical point
   !! handling.
   !!
   !! # Examples
   !! ```fortran
   !! line = px_envelope_2ph(model, z0, alpha0, z_injection, first_point)
   !! ```
   use yaeos__constants, only: pr
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__math_continuation, only: continuation_solver, continuation_stopper
   use yaeos__equilibria_boundaries_auxiliar, only: get_z
   use yaeos__equilibria_boundaries_status, only: envelope_critical
   use yaeos__equilibria_boundaries_phase_envelopes_mp_px, only: &
      PXEnvelMP, px_envelope
   implicit none

   private

   public :: PXEnvel2
   public :: px_envelope_2ph

   type :: CriticalPoint
      !! # CriticalPoint
      !! Critical point on a pressure-composition envelope.
      !!
      !! # Description
      !! Stores the feed interpolation coordinate and pressure at the critical state.
      !!
      !! # Examples
      !! Access markers through `PXEnvel2%cps`.
      real(pr) :: alpha !! \(\alpha\)
      real(pr) :: P !! Pressure [bar]
   end type CriticalPoint

   type :: PXEnvel2
      !! # PXEnvel2
      !! Two-phase PX envelope.
      !! Phase boundary line of a fluid at constant temperature
      !! with variation in composition.
      !!
      !! # Description
      !! Stores feed interpolation coordinates, limiting compositions,
      !! saturation states, and critical points along the line.
      !!
      !! # Examples
      !! ```fortran
      !! line = px_envelope_2ph(model, z0, alpha0, z_injection, first_point)
      !! ```
      real(pr), allocatable :: alpha(:) !! Second fluid molar fraction
      real(pr), allocatable :: z0(:) !! Original fluid composition
      real(pr), allocatable :: z_inj(:) !! Second fluid composition
      type(EquilibriumState), allocatable :: points(:)
      !! Each point through the line.
      type(CriticalPoint), allocatable :: cps(:)
      !! Critical points found along the line.
      integer :: status
      !! Why the line ended, see [[yaeos__equilibria_boundaries_status]].
   end type PXEnvel2

contains

   function px_envelope_2ph(&
      model, z0, alpha0, z_injection, first_point, &
      points, iterations, delta_0, specified_variable_0, &
      solver, stop_conditions &
      ) result(envelopes)
      !! # px_envelope_2ph
      !!
      !! # Description
      !! PX two-phase envelope calculation procedure.
      !!
      !! Phase envelope calculation using the continuation method of
      !! [[px_envelope(function)]], with one main phase (the feed) and the
      !! incipient phase of `first_point` as reference phase.
      !! Defaults to specifying \(\alpha\) (`specified_variable_0 = nc+2`)
      !! and continuing with increments in it. The variable to specify can be
      !! changed by modifying `specified_variable_0` with the corresponding
      !! variable number.
      !!
      !! For a `"bubble"` first point the main phase is liquid and the
      !! incipient one vapor, for `"dew"` the opposite, and for any other kind
      !! (e.g. `"liquid-liquid"`) the stable volume roots are used and the
      !! points are labelled `"saturation"`. In binary systems the line ends
      !! exactly at the critical point, which is the last point (labelled
      !! `"critical"`). The reason why the line ended is stored in `status`.
      ! ========================================================================
      use yaeos__auxiliar, only: optval
      class(ArModel), intent(in) :: model
      !! Thermodynamic model
      real(pr), intent(in) :: z0(:)
      !! Vector of molar fractions of the global composition (main phase)
      real(pr), intent(in) :: alpha0
      !! First point of \(\alpha\)
      real(pr), intent(in) :: z_injection(:)
      !! Vector of molar fractions of the injection fluid
      type(EquilibriumState) :: first_point
      !! Converged saturation point at the feed of `alpha0`.
      integer, optional, intent(in) :: points
      !! Maximum number of points, defaults to 500
      integer, optional, intent(in) :: iterations
      !! Point solver maximum iterations, defaults to 100
      real(pr), optional, intent(in) :: delta_0
      !! Initial specification step \(\Delta S\), defaults to 0.1
      integer, optional, intent(in) :: specified_variable_0
      !! Position of specified variable, since the vector of variables is
      !! \(X = [lnK_i, \dots, lnP, \alpha]\) the values for specification
      !! will be \([1 \dots nc]\) for the equilibria constants, \(nc+1\) for
      !! \(lnP\) and \(nc + 2\) for \(\alpha\).
      procedure(continuation_solver), optional :: solver
      !! Deprecated and ignored: points are always corrected with the
      !! Newton solver of [[px_envelope(function)]].
      procedure(continuation_stopper), optional :: stop_conditions
      !! Function that returns true if the continuation method should stop.
      !! It receives the last converged point, specification and tangent in
      !! terms of \(X = [\ln K_i, \ln P, \alpha]\), with
      !! \(K_i = y_i/z_i\) (`"bubble"`, other kinds) or \(x_i/z_i\) (`"dew"`).
      type(PXEnvel2) :: envelopes
      ! ------------------------------------------------------------------------

      type(PXEnvelMP) :: line !! Line traced by the multiphase solver.
      type(EquilibriumState) :: point !! Converted point.

      integer :: nc !! Number of components
      integer :: ns !! Specified variable in the multiphase vector of variables.
      integer :: i !! Point index.
      integer :: n !! Number of points.

      real(pr) :: z(size(z0)) !! Feed of the first point.
      real(pr) :: x_l0(1, size(z0)) !! First main-phase composition.
      real(pr) :: w0(size(z0)) !! First incipient-phase composition.
      real(pr) :: Vx !! Volume of the phase `x` [L/mol].
      real(pr) :: Vy !! Volume of the phase `y` [L/mol].

      character(len=14) :: kinds_x(1) !! Root kind of the main phase.
      character(len=14) :: kind_w !! Root kind of the incipient phase.
      character(len=14) :: kind !! Label of a converted point.

      call get_z(alpha0, z0, z_injection, z)
      nc = size(z)

      ns = optval(specified_variable_0, nc + 2)
      if (ns > nc) ns = ns + 1

      x_l0(1, :) = z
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

      if (present(stop_conditions)) then
         line = px_envelope(&
            model, z0, z_injection, 1, first_point%T, x_l0, w0, [1._pr], &
            first_point%P, alpha0, ns, optval(delta_0, 0.1_pr), 0._pr, &
            points=optval(points, 500), kinds_x=kinds_x, kind_w=kind_w, &
            iterations=optval(iterations, 100), stop_conditions=stop_2ph &
            )
      else
         line = px_envelope(&
            model, z0, z_injection, 1, first_point%T, x_l0, w0, [1._pr], &
            first_point%P, alpha0, ns, optval(delta_0, 0.1_pr), 0._pr, &
            points=optval(points, 500), kinds_x=kinds_x, kind_w=kind_w, &
            iterations=optval(iterations, 100) &
            )
      end if

      n = size(line%points)
      envelopes%z0 = z0
      envelopes%z_inj = z_injection
      envelopes%alpha = line%alpha
      envelopes%status = line%status
      allocate(envelopes%points(n))
      allocate(envelopes%cps(size(line%Pc)))

      do i=1,size(line%Pc)
         envelopes%cps(i) = CriticalPoint(alpha=line%ac(i), P=line%Pc(i))
      end do

      do i=1,n
         associate(p => line%points(i))
            call model%volume(p%x_l(1, :), P=p%P, T=p%T, V=Vx, root_type=p%kinds_x(1))
            call model%volume(p%w, P=p%P, T=p%T, V=Vy, root_type=p%kind_w)

            if (p%kind_w == "liquid") then
               kind = "dew"
               point = EquilibriumState(&
                  kind=kind, x=p%w, Vx=Vy, y=p%x_l(1, :), Vy=Vx, &
                  T=p%T, P=p%P, beta=0._pr, iters=p%iters &
                  )
            else
               if (p%kind_w == "vapor") then
                  kind = "bubble"
               else
                  kind = "saturation"
               end if
               point = EquilibriumState(&
                  kind=kind, x=p%x_l(1, :), Vx=Vx, y=p%w, Vy=Vy, &
                  T=p%T, P=p%P, beta=0._pr, iters=p%iters &
                  )
            end if
         end associate
         envelopes%points(i) = point
      end do

      if (envelopes%status == envelope_critical .and. n > 0) then
         envelopes%points(n)%kind = "critical"
      end if

   contains

      logical function stop_2ph(X, ns_mp, S, dS, dXdS, iterations)
         !! Call the user stop function with the two-phase variables
         !! \([\ln K_i, \ln P, \alpha]\), where \(K_i\) is the incipient over
         !! the main phase composition.
         real(pr), intent(in out) :: X(:) !! Multiphase vector of variables.
         integer, intent(in out) :: ns_mp !! Multiphase specified variable.
         real(pr), intent(in out) :: S !! Specification value.
         real(pr), intent(in out) :: dS !! Step in the specification.
         real(pr), intent(in out) :: dXdS(:) !! Multiphase tangent.
         integer, intent(in) :: iterations !! Iterations of the last point.

         real(pr) :: X2(nc + 2) !! Two-phase vector of variables.
         real(pr) :: dX2(nc + 2) !! Two-phase step.
         real(pr) :: dXdS2(nc + 2) !! Two-phase tangent.
         real(pr) :: S2 !! Two-phase specification value.
         real(pr) :: dS2 !! Two-phase step in the specification.
         integer :: ns2 !! Two-phase specified variable.

         X2 = to_2ph(X)
         dX2 = to_2ph(X + dXdS*dS) - X2
         if (ns_mp < 1) then
            ! Near critical points lnK_i - lnK_j is specified: report alpha.
            ns2 = nc + 2
         else if (ns_mp > nc) then
            ns2 = ns_mp - 1
         else
            ns2 = ns_mp
         end if
         S2 = X2(ns2)
         dS2 = dX2(ns2)
         if (dS2 /= 0) then
            dXdS2 = dX2/dS2
         else
            dXdS2 = 0
         end if
         stop_2ph = stop_conditions(X2, ns2, S2, dS2, dXdS2, iterations)
      end function stop_2ph

      function to_2ph(X) result(X2)
         !! Two-phase variables from the multiphase ones (dropping \(\beta\)
         !! and inverting the equilibrium ratios).
         real(pr), intent(in) :: X(:) !! Multiphase vector of variables.
         real(pr) :: X2(nc + 2) !! Two-phase vector of variables.
         X2(:nc) = -X(:nc)
         X2(nc + 1:nc + 2) = X(nc + 2:nc + 3)
      end function to_2ph
   end function px_envelope_2ph
end module yaeos__equilibria_boundaries_phase_envelopes_px
