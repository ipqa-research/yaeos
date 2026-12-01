module yaeos__equilibria_boundaries_phase_envelopes_pt
   !! # Pressure-temperature phase envelopes
   !! Continuation routines for two-phase and multiphase boundaries in the \(P-T\) plane.
   !!
   !! # Description
   !! The public two-phase entry point [[pt_envelope_2ph]] continues from a
   !! converged saturation point at fixed overall composition. The module also
   !! defines the [[PTEnvel2]] result type and exports critical-point markers
   !! found along the envelope.
   !!
   !! # Examples
   !! ```fortran
   !! envelope = pt_envelope_2ph(model, z, saturation_state)
   !! ```
   use yaeos__constants, only: pr
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__math_continuation, only: continuation_solver, continuation_stopper
   use yaeos__equilibria_boundaries_phase_envelopes_mp, only: PTEnvelMP, pt_envelope
   implicit none

   private

   public :: PTEnvel2, pt_envelope_2ph, find_hpl

   type :: CriticalPoint
      !! # CriticalPoint
      !! Critical point located on a pressure-temperature envelope.
      !!
      !! # Description
      !! Stores the critical coordinates associated with the envelope branch.
      !!
      !! # Examples
      !! Access entries through `PTEnvel2%cps`.
      real(pr) :: T !! Temperature [K]
      real(pr) :: P !! Pressure [bar]
   end type CriticalPoint

   type :: PTEnvel2
      !! # PTEnvel2
      !! Two-phase isopleth.
      !! Phase boundary line of a fluid at constant composition.
      !!
      !! # Description
      !! `points` stores converged saturation states in continuation order;
      !! `cps` stores critical points detected along the branch.
      !!
      !! # Examples
      !! ```fortran
      !! envelope = pt_envelope_2ph(model, z, first_point)
      !! write(*,*) envelope
      !! ```
      type(EquilibriumState), allocatable :: points(:)
      !! Each point through the line.
      type(CriticalPoint), allocatable :: cps(:)
      integer :: status
      !! Why the line ended, see [[yaeos__equilibria_boundaries_status]].
      !! Critical points found along the line.
   contains
      procedure, pass :: write =>  write_PTEnvel2
      generic, public :: write (FORMATTED) => write
   end type PTEnvel2

contains

   function pt_envelope_2ph(&
      model, z, first_point, &
      points, iterations, delta_0, specified_variable_0, &
      solver, stop_conditions, maximum_pressure &
      ) result(envelopes)
      !! # pt_envelope_2ph
      !!
      !! # Description
      !! PT two-phase envelope calculation procedure.
      !!
      !! Phase envelope calculation with the multiphase solver
      !! [[pt_envelope]] (one main phase, the feed, and the incipient phase of
      !! `first_point`). Defaults to solving the saturation temperature and
      !! continues with an increment in it. The reason why the line ended is
      !! stored in `status`. The variable to specify can be changed by modifying
      !! `specified_variable_0` with the corresponding variable number.
      ! ========================================================================
      use yaeos__auxiliar, only: optval
      class(ArModel), intent(in) :: model
      !! Thermodynamic model
      real(pr), intent(in) :: z(:)
      !! Vector of molar fractions
      type(EquilibriumState), intent(in) :: first_point
      !! Initial point of the envelope
      integer, optional, intent(in) :: points
      !! Maximum number of points, defaults to 500
      integer, optional, intent(in) :: iterations
      !! Point solver maximum iterations, defaults to 10 (see [[pt_envelope]])
      real(pr), optional, intent(in) :: delta_0
      !! Initial specification step \(\Delta S\), defaults to 0.01
      integer, optional, intent(in) :: specified_variable_0
      !! Position of specified variable, since the vector of variables is
      !! \(X = [lnK_i, \dots, lnT, lnP]\) the values for specification
      !! will be \([1 \dots nc]\) for the equilibria constants, \(nc+1\) for
      !! \(lnT\) and \(nc + 2\) for \(lnP\). Defaults to \(nc+1\) (\(\ln T\)).
      procedure(continuation_solver), optional :: solver
      !! Deprecated and ignored: points are corrected with the Newton solver
      !! of [[pt_envelope]].
      procedure(continuation_stopper), optional :: stop_conditions
      !! Deprecated and ignored.
      real(pr), optional, intent(in) :: maximum_pressure
      !! Maximum pressure to calculate [bar], defaults to 2000
      type(PTEnvel2) :: envelopes
      ! ------------------------------------------------------------------------

      integer :: nc !! Number of components
      integer :: ns !! Number of specified variable
      integer :: mp_ns !! Specified variable in the multiphase vector of variables.
      real(pr) :: dS0 !! Initial specification step

      integer :: max_points !! Maximum number of points

      !! Vector of variables used in the continuation method

      integer :: i !! Loop/index variable.
      real(pr) :: x_l0(1, size(z))
      real(pr) :: w0(size(z))
      type(PTEnvelMP) :: mp_env

      character(len=14) :: kind
      character(len=14) :: kind_x(1)
      character(len=14) :: kind_w

      ! ========================================================================
      ! Handle input
      ! ------------------------------------------------------------------------
      kind = first_point%kind
      nc = size(z)
      max_points = optval(points, 500)
      ns = optval(specified_variable_0, nc+1)
      mp_ns = ns + 1
      dS0 = optval(delta_0, 0.01_pr)


      x_l0(1,:) = z
      select case(first_point%kind)
       case("bubble", "liquid-liquid")
         w0 = first_point%y
         kind_x = "liquid"
         kind_w = "vapor"
         if (first_point%kind == "liquid-liquid") then
            kind_x(1) = "liquid"
            kind_w = "liquid"
         end if
       case("dew")
         w0 = first_point%x
         kind_x = "vapor"
         kind_w = "liquid"
      end select

      mp_env = pt_envelope(&
         model=model, z=z, np=1, kinds_x=kind_x, kind_w=kind_w, &
         x_l0=x_l0, w0=w0, betas0=[1._pr], &
         P0=first_point%P, T0=first_point%T, ns0=mp_ns, &
         dS0=dS0, beta_w=0.0_pr, points=max_points, &
         max_pressure=maximum_pressure, iterations=iterations &
         )
      envelopes%status = mp_env%status


      allocate(envelopes%points(size(mp_env%points)))
      allocate(envelopes%cps(size(mp_env%Tc)))

      envelopes%points%T = mp_env%points%T
      envelopes%points%P = mp_env%points%P
      envelopes%cps%T = mp_env%Tc
      envelopes%cps%P = mp_env%Pc
      
      do i=1, size(mp_env%points)
         envelopes%points(i)%beta = mp_env%points(i)%betas(1)
         if (mp_env%points(i)%kinds_x(1) == "liquid") then
            envelopes%points(i)%x = mp_env%points(i)%x_l(1, :)
            envelopes%points(i)%y = mp_env%points(i)%w
            if (mp_env%points(i)%kind_w == "vapor") then
               envelopes%points(i)%kind = "bubble"
            else
               envelopes%points(i)%kind = "liquid-liquid"
            end if
         else
            envelopes%points(i)%x = mp_env%points(i)%x_l(1, :)
            envelopes%points(i)%y = mp_env%points(i)%w
            envelopes%points(i)%kind = "dew"
         end if
      end do

   end function pt_envelope_2ph

   subroutine write_PTEnvel2(pt2, unit, iotype, v_list, iostat, iomsg)
      !! # write_PTEnvel2
      !! Write a two-phase PT envelope using sectioned, plotting-friendly output.
      class(PTEnvel2), intent(in) :: pt2 !! Envelope result to serialize.
      integer, intent(in) :: unit !! Output unit number.
      character(*),  intent(in) :: iotype !! Fortran formatted-I/O mode.
      integer, intent(in)  :: v_list(:) !! Format control list supplied by the runtime.
      integer, intent(out) :: iostat !! I/O status returned to the runtime.
      character(*), intent(inout) :: iomsg !! I/O error message buffer.

      integer, allocatable :: cps(:)
      integer :: cp
      integer :: i !! Loop/index variable.
      integer :: nc !! Number of components.


      if (size(pt2%points) == 0) return
      allocate(cps(0))
      do i=1,size(pt2%cps)
         cp = minloc(&
            (pt2%points%T - pt2%cps(i)%T)**2 &
            + (pt2%points%P - pt2%cps(i)%P)**2, dim=1&
            )
         cps = [cps, cp]
      end do

      write(unit,  "(A, /, /)", iostat=iostat) "#PTEnvel2"

      write(unit, "(A, /)") "#" // pt2%points(1)%kind

      do i=1, size(pt2%points)-1
         ! Change label if passed a critical point
         if (any(cps - i == 0) .and. i < size(pt2%points)) then
            write(unit, "(/, /)")
            write(unit, "(A, /)") "#" // pt2%points(i+1)%kind
         end if

         write(unit, *) pt2%points(i)
         write(unit, "(/)")
      end do

      write(unit, "(/, /, A, /)") "#Critical"
      do cp = 1, size(cps)
         write(unit, *) pt2%cps(cp)%T, pt2%cps(cp)%P
      end do
   end subroutine write_PTEnvel2

   type(PTEnvel2) function find_hpl(model, z, T0, P0, max_points)
      !! # find_hpl
      !!
      !! ## Description
      !! Find a liquid-liquid phase boundary on the PT plane. At a specified
      !! pressure.
      !! The procedure consists in looking for the temperature at which the
      !! fugacity of a component in the mixture is higher than the fugacity
      !! of the same component in a pure phase. This is done for each component
      !! in the mixture. The component with the highest temperature is selected
      !! as it should be the first one appearing. If all components have a
      !! negative difference then the mixture is probably stable at all
      !! temperatures.
      class(ArModel), intent(in) :: model !! Equation of state model
      real(pr), intent(in) :: z(:) !! Mole fractions
      real(pr), intent(in) :: T0 !! Initial temperature [K]
      real(pr), intent(in) :: P0 !! Search pressure [bar]
      integer, intent(in) :: max_points !! Maximum number of points passed to the envelope continuation.

      integer :: i !! Loop/index variable.
      real(pr) :: y(size(z)) !! Incipient/second phase composition.
      real(pr) :: lnphi_y(size(z))
      real(pr) :: lnphi_z(size(z))
      type(EquilibriumState) :: fr
      real(pr) :: diffs(size(z))
      real(pr) :: Ts(size(z))
      real(pr) :: T
      real(pr) :: P
      integer :: ncomp
      integer :: nc !! Number of components.

      nc = size(z)
      P = P0

      do ncomp=1,nc
         y = 0
         y(ncomp) = 1

         do i=int(T0), 1, -5
            T = real(i, pr)
            call model%lnphi_pt(z, P, T, root_type="liquid", lnPhi=lnphi_z)
            call model%lnphi_pt(y, P, T, root_type="liquid", lnPhi=lnphi_y)

            ! Fugacity of the component ncomp
            ! eq = z * phi_i_mixture / phi_i_pure
            ! if eq > 1 then the fugacity in the mixture is above the pure,
            ! so the component is more stable on another phase
            diffs(ncomp) = log(z(ncomp)) + lnphi_z(ncomp) - log(y(ncomp)) - lnphi_y(ncomp)
            if (diffs(ncomp) > 0) exit
         end do

         Ts(ncomp) = T
      end do

      if (all(diffs < 0)) then
         return
      end if

      T = maxval(Ts, mask=diffs>0)
      ncomp = findloc(Ts, T, dim=1)

      y=0
      y(ncomp) = 1000

      fr%x = z
      fr%y = y + 1e-5
      fr%y = fr%y/sum(fr%y)
      fr%T = T
      fr%P = P
      fr%kind = "liquid-liquid"

      find_hpl = pt_envelope_2ph( &
         model, z, fr, &
         specified_variable_0=nc+1, delta_0=-0.001_pr, &
         iterations=1000, points=max_points)
   end function find_hpl

end module yaeos__equilibria_boundaries_phase_envelopes_pt
