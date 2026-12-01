module yaeos__models_ar
   !! # Residual Helmholtz model API
   !! Abstract model interface and property calculations based on \(A^r(n,V,T)\).
   !!
   !! # Description
   !! `ArModel` is the base class for equations of state and other residual
   !! Helmholtz models. Implementations provide the residual Helmholtz energy
   !! and its derivatives plus a liquid-volume initializer. The inherited
   !! methods derive pressure, fugacity coefficients, volume, and residual
   !! caloric properties. Optional derivative arguments allow callers to
   !! request only the quantities needed by their calculation.
   !!
   !! The central pressure relation is
   !! \[ P = \frac{nRT}{V} - \left(\frac{\partial A^r}{\partial V}\right)_{T,n}. \]
   !! Second derivatives are also used by stability and phase-equilibrium
   !! calculations.
   !!
   !! # Examples
   !! ```fortran
   !! class(ArModel), allocatable :: model
   !! real(pr) :: P, dPdV
   !! model = PengRobinson76(Tc, Pc, omega)
   !! call model%pressure(n, V, T, P, dPdV=dPdV)
   !! ```
   !!
   !! # References
   !! Michelsen, M. L., and J. M. Mollerup, *Thermodynamic Models:
   !! Fundamentals & Computational Aspects*, 2nd ed., 2007.
   use yaeos__constants, only: pr, R
   use yaeos__models_base, only: BaseModel
   implicit none

   private

   public :: ArModel, size, volume

   type, abstract, extends(BaseModel) :: ArModel
      !! # ArModel
      !! Abstract interface for residual Helmholtz energy models.
      !!
      !! # Description
      !! A concrete extension implements `residual_helmholtz` and `get_v0`.
      !! The first returns requested derivatives of \(A^r(n,V,T)\); the second
      !! provides an initial volume for pressure-specified volume solves.
      !! This type supplies the shared property methods listed in the type's
      !! bound-procedure interface.
      !!
      !! # Examples
      !! See `PengRobinson76`, `Gerg2008`, and `PcSaft` for concrete models.
      character(len=:), allocatable :: name !! Name of the model
   contains
      procedure(abs_residual_helmholtz), deferred :: residual_helmholtz
      procedure(abs_volume_initializer), deferred :: get_v0
      procedure :: lnphi_vt
      procedure :: lnphi_pt
      procedure :: lnfug_vt
      procedure :: pressure
      procedure :: volume
      procedure :: enthalpy_residual_vt
      procedure :: gibbs_residual_vt
      procedure :: entropy_residual_vt
      procedure :: internal_energy_residual_vt
      procedure :: Cv_residual_vt
      procedure :: Cp_residual_vt
      procedure :: helmholtz_residual_pt
      procedure :: enthalpy_residual_pt
      procedure :: gibbs_residual_pt
      procedure :: entropy_residual_pt
      procedure :: internal_energy_residual_pt
      procedure :: Cv_residual_pt
      procedure :: Cp_residual_pt
      procedure :: ln_activity_coefficient
      procedure :: gibbs_excess
      procedure :: enthalpy_excess
      procedure :: volume_excess
      procedure :: entropy_excess
      procedure :: helmholtz_excess
      procedure :: internal_energy_excess
      procedure :: Psat_pure
   end type ArModel

   interface size
      module procedure :: size_ar_model
   end interface size

   abstract interface
      subroutine abs_residual_helmholtz(&
         self, n, v, t, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2 &
         )
         !! # abs_residual_helmholtz
         !!
         !! # Description
         !! Residual Helmholtz model generic interface.
         !!
         !! This interface represents how an Ar model should be implemented.
         !! By our standard, a Residual Helmholtz model takes as input:
         !!
         !! - The mixture's number of moles vector.
         !! - Volume, by default in liters.
         !! - Temperature, by default in Kelvin.
         !!
         !! All the output arguments are optional. While this keeps a long
         !! signature for the implementation, this is done this way to take
         !! advantage of any inner optimizations to calculate derivatives
         !! inside the procedure.
         !!
         !! Once the model is implemented, the signature can be short like
         !! `model%residual_helmholtz(n, v, t, ArT2=dArdT2)`
         import ArModel, pr
         class(ArModel), intent(in) :: self !! ArModel
         real(pr), intent(in) :: n(:) !! Moles vector
         real(pr), intent(in) :: v !! Volume [L]
         real(pr), intent(in) :: t !! Temperature [K]
         real(pr), optional, intent(out) :: Ar !! Residual Helmholtz energy [bar L]
         real(pr), optional, intent(out) :: ArV !! \(\frac{dAr}{dV}\)
         real(pr), optional, intent(out) :: ArT !! \(\frac{dAr}{dT}\)
         real(pr), optional, intent(out) :: ArT2 !! \(\frac{d^2Ar}{dT^2}\)
         real(pr), optional, intent(out) :: ArTV !! \(\frac{d^2Ar}{dTV}\)
         real(pr), optional, intent(out) :: ArV2 !! \(\frac{d^2Ar}{dV^2}\)
         real(pr), optional, intent(out) :: Arn(size(n)) !! \(\frac{dAr}{dn_i}\)
         real(pr), optional, intent(out) :: ArVn(size(n)) !! \(\frac{d^2Ar}{dVn_i}\)
         real(pr), optional, intent(out) :: ArTn(size(n)) !! \(\frac{d^2Ar}{dTn_i}\)
         real(pr), optional, intent(out) :: Arn2(size(n), size(n)) !! \(\frac{d^2Ar}{dn_{ij}}\)
      end subroutine abs_residual_helmholtz

      function abs_volume_initializer(self, n, p, t)
         !! # abs_volume_initializer
         !!
         !! # Description
         !! Function that provides an initializer value for the liquid-root
         !! of newton solver of volume. In the case the model will use the
         !! `volume_michelsen` routine this value should provide the co-volume
         !! of the model.
         import ArModel, pr
         class(ArModel), intent(in) :: self !! Ar Model
         real(pr), intent(in) :: n(:) !! Moles vector
         real(pr), intent(in) :: p !! Pressure [bar]
         real(pr), intent(in) :: t !! Temperature [K]
         real(pr) :: abs_volume_initializer !! Initial volume [L]
      end function abs_volume_initializer
   end interface

contains

   integer pure function size_ar_model(eos)
      !! Get the size of the model.
      class(ArModel), intent(in) :: eos !! Model
      size_ar_model = size(eos%components%pc)
   end function size_ar_model

   subroutine volume(eos, n, P, T, V, root_type)
      !! Volume solver routine for residual Helmholtz models.
      !!
      !! Solves volume roots using newton method. Given pressure and
      !! temperature.
      !!
      !! # Description
      !! This subroutine solves the volume using a newton method. The variable
      !! `root_type` is used to specify the desired root to solve. The options
      !! are: `["liquid", "vapor", "stable"]`
      !!
      !! The liquid search starts from `get_v0` and the vapor search from
      !! \(RT/P\); the stable root is the one with lower residual Gibbs
      !! energy. `V` is set to `-1` if the last Newton solve failed.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%volume(n, P, T, V, root_type="liquid")
      !! call eos%volume(n, P, T, V, root_type="vapor")
      !! call eos%volume(n, P, T, V, root_type="stable")
      !! ```
      use yaeos__math, only: newton

      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(out) :: V !! Volume [L]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`

      integer :: max_iters=30
      real(pr) :: tol=1e-8 !! Numerical convergence tolerance.

      real(pr) :: totnRT
      real(pr) :: GrL
      real(pr) :: GrV
      real(pr) :: Gr
      real(pr) :: Vliq
      real(pr) :: Vvap
      logical :: failed_liq !! True when the liquid-root solve did not converge.
      logical :: failed_vap !! True when the vapor-root solve did not converge.

      GrL = HUGE(GrL)
      GrV = HUGE(GrV)
      failed_liq = .false.
      failed_vap = .false.

      totnRT = sum(n) * R * T
      select case(root_type)
       case("liquid")
         Vliq = eos%get_v0(n, P, T) * 1.001_pr
         call newton(foo, Vliq, tol=tol, max_iters=max_iters, failed=failed_liq)
         GrL = Gr
       case("vapor")
         Vvap = totnRT / P ! ideal gas for the total moles
         call newton(foo, Vvap, tol=tol, max_iters=max_iters, failed=failed_vap)
         GrV = Gr
       case("stable")
         Vliq = eos%get_v0(n, P, T)*1.00001_pr
         call newton(foo, Vliq, tol=tol, max_iters=max_iters, failed=failed_liq)
         GrL = Gr

         Vvap = totnRT / P
         call newton(foo, Vvap, tol=tol, max_iters=max_iters, failed=failed_vap)
         GrV = Gr
      end select

      ! A root that did not converge cannot be selected.
      if (failed_liq) GrL = huge(GrL)
      if (failed_vap) GrV = huge(GrV)

      if (GrL < GrV) then
         V = Vliq
      else
         V = Vvap
      end if

      if (GrL == huge(GrL) .and. GrV == huge(GrV)) V = -1

   contains
      subroutine foo(x, f, df)
         !! Pressure residual callback for the volume Newton solve.
         real(pr), intent(in) :: x !! Trial volume [L].
         real(pr), intent(out) :: f !! Pressure residual [bar].
         real(pr), intent(out) :: df !! Pressure-residual derivative with respect to volume.
         real(pr) :: Ar
         real(pr) :: ArV
         real(pr) :: ArV2 !! Second-order intermediate quantity used by this procedure.
         real(pr) :: Pcalc
         real(pr) :: dPcalcdV
         real(pr) :: Vin
         Vin = x
         call eos%residual_helmholtz(n, Vin, T, Ar=Ar, ArV=ArV, ArV2=ArV2)
         Pcalc = totnRT / Vin - ArV
         dPcalcdV = -totnRT / Vin**2 - ArV2
         f = Pcalc - p
         df = dPcalcdV
         Gr = Ar + P * Vin - totnRT - totnRT * log(P*Vin/(R*T))
      end subroutine foo
   end subroutine volume

   subroutine pressure(eos, n, V, T, P, dPdV, dPdT, dPdn)
      !! Calculate pressure.
      !!
      !! Calculate pressure using residual helmholtz models.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%pressure(n, V, T, P, dPdV=dPdV, dPdT=dPdT, dPdn=dPdn)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(out) :: P !! Pressure [bar]
      real(pr), optional, intent(out) :: dPdV !! \(\frac{dP}{dV}\)
      real(pr), optional, intent(out) :: dPdT !! \(\frac{dP}{dT}\)
      real(pr), optional, intent(out) :: dPdn(:) !! \(\frac{dP}{dn_i}\)

      real(pr) :: totn !! Total number of moles.

      real(pr) :: Ar
      real(pr) :: ArV
      real(pr) :: ArV2 !! Second-order intermediate quantity used by this procedure.
      real(pr) :: ArTV
      real(pr) :: ArVn(size(eos))

      totn = sum(n)

      if (present(dPdn)) then
         call eos%residual_helmholtz(&
            n, v, t, Ar=Ar, ArV=ArV, ArV2=ArV2, ArTV=ArTV, ArVn=ArVn &
            )
      else
         call eos%residual_helmholtz(&
            n, v, t, Ar=Ar, ArV=ArV, ArV2=ArV2, ArTV=ArTV &
            )
      end if

      P = totn * R * T/V - ArV
      if (present(dPdV)) dPdV = -ArV2 - R*T*totn/V**2
      if (present(dPdT)) dPdT = -ArTV + totn*R/V
      if (present(dPdn)) dPdn(:) = R*T/V - ArVn(:)
   end subroutine pressure

   subroutine lnphi_pt(eos, &
      n, P, T, V, root_type, lnPhi, dlnPhidP, dlnPhidT, dlnPhidn, &
      dPdV, dPdT, dPdn, lnPhiP &
      )
      !! Calculate natural logarithm of fugacity given pressure and temperature.
      !!
      !! Calculate the natural logarithm of the fugacity coefficient and its
      !! derivatives given pressure and temperature. This routine will obtain
      !! the desired volume root at the specified pressure and calculate
      !! fugacity at that point.The routine gives the possibility to calculate
      !! the pressure derivatives and volume.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%lnphi_pt(&
      !!    n, P, T, root_type="stable", lnPhi=lnPhi, &
      !!    dlnPhidP=dlnPhidP, dlnPhidT=dlnPhidT, dlnPhidn=dlnPhidn &
      !!    )
      !! ```
      use iso_fortran_env, only: error_unit

      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Mixture mole numbers
      character(len=*), intent(in) :: root_type
      !! Type of root desired ["liquid", "vapor", "stable"]
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]

      real(pr), optional, intent(out) :: lnPhi(size(n)) !! \(\ln(\phi_i)\) vector
      real(pr), optional, intent(out) :: V !! Volume [L]
      real(pr), optional, intent(out) :: dlnPhidT(size(n)) !! \(\partial \ln\phi_i/\partial T\) [1/K]
      real(pr), optional, intent(out) :: dlnPhidP(size(n)) !! \(\partial \ln\phi_i/\partial P\) [1/bar]
      real(pr), optional, intent(out) :: dlnPhidn(size(n), size(n)) !! \(\partial \ln\phi_i/\partial n_j\)
      real(pr), optional, intent(out) :: dPdV !! \(\frac{dP}{dV}\)
      real(pr), optional, intent(out) :: dPdT !! \(\frac{dP}{dT}\)
      real(pr), optional, intent(out) :: dPdn(size(n)) !! \(\frac{dP}{dn_i}\)
      real(pr), optional, intent(out) :: lnPhiP(:)
      !! \(\ln(\phi_i P)\). It is useful to calculate fugacity coefficients
      !! at negatives pressures.

      real(pr) :: V_in
      real(pr) :: P_in

      call eos%volume(n, P=P, T=T, V=V_in, root_type=root_type)

      call eos%lnphi_vt(&
         n, V=V_in, T=T, &
         P=P_in, lnPhi=lnPhi, &
         dlnPhidP=dlnPhidP, dlnPhidT=dlnPhidT, dlnPhidn=dlnPhidn, &
         dPdV=dPdV, dPdT=dPdT, dPdn=dPdn, lnPhiP=lnPhiP &
         )

      if(present(V)) V = V_in

      ! Check if the calculated pressure is the same as the input pressure.
      ! if(abs(P_in - P) > 1e-2) then
      !    write(error_unit, *) "WARN: possible bad root solving: ", P_in, P
      ! end if
   end subroutine lnphi_pt

   subroutine lnphi_vt(eos, &
      n, V, T, P, lnPhi, &
      dlnPhidP, dlnPhidT, dlnPhidn, &
      dPdV, dPdT, dPdn, lnPhiP &
      )
      !! Calculate natural logarithm of fugacity coefficent.
      !!
      !! Calculate the natural logarithm of the fugacity coefficient and its
      !! derivatives given volume and temperature. The routine gives the
      !! possibility to calculate the pressure and it's derivatives.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%lnphi_vt(&
      !!    n, V, T, lnPhi=lnPhi, &
      !!    dlnPhidP=dlnPhidP, dlnPhidT=dlnPhidT, dlnPhidn=dlnPhidn &
      !!    )
      !! ```
      class(ArModel) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Mixture mole numbers
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(in) :: T !! Temperature [K]

      real(pr), optional, intent(out) :: P !! Pressure [bar]
      real(pr), optional, intent(out) :: lnPhi(size(n)) !! \(\ln(\phi_i)\) vector
      real(pr), optional, intent(out) :: dlnPhidT(size(n)) !! \(\ln(\phi_i)\) Temp derivative
      real(pr), optional, intent(out) :: dlnPhidP(size(n)) !! \(\ln(\phi_i)\) Pressure derivative
      real(pr), optional, intent(out) :: dlnPhidn(size(n), size(n)) !! \(\ln(\phi_i)\) compositional derivative
      real(pr), optional, intent(out) :: dPdV !! \(\frac{dP}{dV}\)
      real(pr), optional, intent(out) :: dPdT !! \(\frac{dP}{dT}\)
      real(pr), optional, intent(out) :: dPdn(:) !! \(\frac{dP}{dn_i}\)
      real(pr), optional, intent(out) :: lnPhiP(:)
      !! \(\ln(\phi_i P)\). It is useful to calculate fugacity coefficients
      !! at negatives pressures.

      real(pr) :: Ar
      real(pr) :: ArTV
      real(pr) :: ArV
      real(pr) :: ArV2 !! Second-order intermediate quantity used by this procedure.
      real(pr), dimension(size(n)) :: Arn
      real(pr), dimension(size(n)) :: ArVn
      real(pr), dimension(size(n)) :: ArTn
      real(pr) :: Arn2(size(n), size(n)) !! Second-order intermediate quantity used by this procedure.

      real(pr) :: dPdV_in
      real(pr) :: dPdT_in
      real(pr) :: dPdn_in(size(n))
      real(pr) :: P_in

      real(pr) :: RT
      real(pr) :: Z !! Compressibility factor \(PV/(n_TRT)\).
      real(pr) :: Z_P

      real(pr) :: totn !! Total number of moles.
      integer :: nc !! Number of components.
      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.

      totn = sum(n)
      nc = size(n)

      RT = R*T

      if ((present(lnPhi) .or. present(lnPhiP)) .and. .not. (&
         present(dlnPhidn) &
          .or. present(dlnPhidP) &
          .or. present(dlnPhidT) &
          .or. present(dPdV) &
          .or. present(dPdT) &
          .or. present(dPdn) &
         )) then
         call eos%residual_helmholtz(n, v, t, Arn=Arn, ArV=ArV)

         P_in = totn*RT/V - ArV
         if (present(P)) P = P_in

         if (present(lnPhi)) then
            Z = P_in*V/(totn*RT)
            lnPhi(:) = Arn(:)/RT - log(Z)
         end if

         if (present(lnPhiP)) then
            Z = V/(totn*RT)
            lnPhiP(:) = Arn(:)/RT - log(Z)
         end if
         return
      else if (present(dlnPhidn)) then
         call eos%residual_helmholtz(&
            n, V, T, Ar=Ar, ArV=ArV, ArV2=ArV2, ArTV=ArTV, &
            Arn=Arn, ArVn=ArVn, ArTn=ArTn, Arn2=Arn2 &
            )
      else
         call eos%residual_helmholtz(&
            n, V, T, Ar=Ar, ArV=ArV, ArV2=ArV2, ArTV=ArTV, &
            Arn=Arn, ArVn=ArVn, ArTn=ArTn &
            )
      end if

      P_in = totn*RT/V - ArV

      Z = P_in*V/(totn*RT)
      if (present(P)) P = P_in

      dPdV_in = -ArV2 - RT*totn/V**2
      dPdT_in = -ArTV + totn*R/V
      dPdn_in = RT/V - ArVn

      if (present(lnPhi)) lnPhi = Arn(:)/RT - log(Z)
      if (present(lnPhiP)) then
         ! Avoiding P in Z makes it possible to calculate fugacities at
         ! negative pressures
         Z_P = V/(totn*RT)
         lnPhiP = Arn(:)/RT - log(Z_P)
      end if

      if (present(dlnPhidP)) then
         dlnPhidP(:) = -dPdn_in(:)/dPdV_in/RT - 1._pr/P_in
      end if

      if (present(dlnPhidT)) then
         dlnPhidT(:) = (ArTn(:) - Arn(:)/T)/RT + dPdn_in(:)*dPdT_in/dPdV_in/RT + 1._pr/T
      end if

      if (present(dlnPhidn)) then
         do i = 1, nc
            do j = i, nc
               dlnPhidn(i, j) = 1._pr/totn + (Arn2(i, j) + dPdn_in(i)*dPdn_in(j)/dPdV_in)/RT
               dlnPhidn(j, i) = dlnPhidn(i, j)
            end do
         end do
      end if

      if (present(dPdV)) dPdV = dPdV_in
      if (present(dPdT)) dPdT = dPdT_in
      if (present(dPdn)) dPdn = dPdn_in
   end subroutine lnphi_vt

   subroutine lnfug_vt(eos, &
      n, V, T, P, lnf, &
      dlnfdV, dlnfdT, dlnfdn, &
      dPdV, dPdT, dPdn &
      )
      !! Calculate natural logarithm of fugacity given volume and temperature.
      !!
      !! Calculate the natural logarithm of the fugacity and its derivatives.
      !! The routine gives the possibility to calculate the pressure and it's
      !! derivatives.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%lnfug_vt(&
      !!    n, V, T, lnf=lnf, &
      !!    dlnfdV=dlnfdV, dlnfdT=dlnfdT, dlnfdn=dlnfdn &
      !!    )
      !! ```
      class(ArModel) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Mixture mole numbers
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(in) :: T !! Temperature [K]

      real(pr), optional, intent(out) :: P !! Pressure [bar]
      real(pr), optional, intent(out) :: lnf(size(n)) !! \(\ln(f_i)\) vector
      real(pr), optional, intent(out) :: dlnfdT(size(n)) !! \(\ln(f_i)\) Temp derivative
      real(pr), optional, intent(out) :: dlnfdV(size(n)) !! \(\ln(f_i)\) Volume derivative
      real(pr), optional, intent(out) :: dlnfdn(size(n), size(n)) !! \(\ln(f_i)\) compositional derivative
      real(pr), optional, intent(out) :: dPdV !! \(\frac{dP}{dV}\)
      real(pr), optional, intent(out) :: dPdT !! \(\frac{dP}{dT}\)
      real(pr), optional, intent(out) :: dPdn(:) !! \(\frac{dP}{dn_i}\)

      real(pr) :: Ar
      real(pr) :: ArTV
      real(pr) :: ArV
      real(pr) :: ArV2 !! Second-order intermediate quantity used by this procedure.

      real(pr), dimension(size(n)) :: Arn
      real(pr), dimension(size(n)) :: ArVn
      real(pr), dimension(size(n)) :: ArTn
      real(pr) :: Arn2(size(n), size(n)) !! Second-order intermediate quantity used by this procedure.

      real(pr) :: dPdV_in
      real(pr) :: dPdT_in
      real(pr) :: dPdn_in(size(n))
      real(pr) :: P_in

      real(pr) :: RT
      real(pr) :: Z !! Compressibility factor \(PV/(n_TRT)\).

      real(pr) :: totn !! Total number of moles.
      integer :: nc !! Number of components.
      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.

      totn = sum(n)
      nc = size(n)

      RT = R*T

      if (present(lnf) .and. .not. (&
         present(dlnfdn) &
          .or. present(dlnfdV) &
          .or. present(dlnfdT) &
          .or. present(dPdV) &
          .or. present(dPdT) &
          .or. present(dPdn) &
         )) then
         call eos%residual_helmholtz(n, v, t, Arn=Arn, ArV=ArV)

         P_in = totn*RT/V - ArV

         lnf = 0.0_pr

         where (n /= 0)
            lnf = log(n/totn) + Arn/RT - log(V/(totn*RT))
         endwhere

         if (present(P)) P = P_in

         return
      else if (present(dlnfdn)) then
         call eos%residual_helmholtz(&
            n, V, T, Ar=Ar, ArV=ArV, ArV2=ArV2, ArTV=ArTV, &
            Arn=Arn, ArVn=ArVn, ArTn=ArTn, Arn2=Arn2 &
            )
      else
         call eos%residual_helmholtz(&
            n, V, T, Ar=Ar, ArV=ArV, ArV2=ArV2, ArTV=ArTV, &
            Arn=Arn, ArVn=ArVn, ArTn=ArTn &
            )
      end if

      P_in = totn*RT/V - ArV
      Z = P_in*V/(totn*RT)
      if (present(P)) P = P_in

      dPdV_in = -ArV2 - RT*totn/V**2
      dPdT_in = -ArTV + totn*R/V
      dPdn_in = RT/V - ArVn

      if (present(lnf)) then
         lnf = 0.0_pr

         where (n /= 0)
            lnf = log(n/totn) + Arn/RT - log(V/(totn*RT))
         endwhere
      end if

      if (present(dlnfdV)) then
         dlnfdV = -dPdn_in/RT
      end if

      if (present(dlnfdT)) then
         dlnfdT = (ArTn - Arn/T)/RT + 1._pr/T
      end if

      if (present(dlnfdn)) then
         do i = 1, nc
            do j=1,nc
               dlnfdn(i, j) = Arn2(i, j)/RT
            end do
            dlnfdn(i, i) = dlnfdn(i, i) + 1/n(i)
         end do
      end if

      if (present(dPdV)) dPdV = dPdV_in
      if (present(dPdT)) dPdT = dPdT_in
      if (present(dPdn)) dPdn = dPdn_in
   end subroutine lnfug_vt

   ! ==========================================================================
   ! VT thermoprops
   ! --------------------------------------------------------------------------
   subroutine enthalpy_residual_vt(eos, n, V, T, Hr, HrV, HrT, Hrn)
      !! Calculate residual enthalpy given volume and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%enthalpy_residual_vt(&
      !!    n, V, T, Hr=Hr, HrV=HrV, HrT=HrT, Hrn=Hrn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), optional, intent(out) :: Hr !! Residual enthalpy [bar L]
      real(pr), optional, intent(out) :: HrV !! \(\frac{dH^r}{dV}\)
      real(pr), optional, intent(out) :: HrT !! \(\frac{dH^r}{dT}\)
      real(pr), optional, intent(out) :: Hrn(size(n)) !! \(\frac{dH^r}{dn}\)

      real(pr) :: Ar
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(size(n))
      real(pr) :: ArV2 !! Second volume derivative of residual Helmholtz energy.
      real(pr) :: ArT2 !! Second temperature derivative of residual Helmholtz energy.
      real(pr) :: ArTV !! Mixed temperature/volume derivative of residual Helmholtz energy.
      real(pr) :: ArVn(size(n)) !! Mixed volume/mole-number derivative of residual Helmholtz energy.
      real(pr) :: ArTn(size(n)) !! Mixed temperature/mole-number derivative of residual Helmholtz energy.

      call eos%residual_helmholtz(&
         n, V, T, Ar=Ar, ArV=ArV, ArT=ArT, ArTV=ArTV, &
         ArV2=ArV2, ArT2=ArT2, Arn=Arn, ArVn=ArVn, ArTn=ArTn &
         )

      if (present(Hr)) Hr = Ar - T*ArT - V*ArV
      if (present(HrT)) HrT = -T*ArT2 - V*ArTV
      if (present(HrV)) HrV = -T*ArTV - V*ArV2
      if (present(Hrn)) Hrn(:) = Arn(:) - T*ArTn(:) - V*ArVn(:)
   end subroutine enthalpy_residual_vt

   subroutine gibbs_residual_vt(eos, n, V, T, Gr, GrV, GrT, Grn)
      !! Calculate residual Gibbs energy given volume and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%gibbs_residual_vt(&
      !!    n, V, T, Gr=Gr, GrV=GrV, GrT=GrT, Grn=Grn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), optional, intent(out) :: Gr !! Gibbs energy [bar L]
      real(pr), optional, intent(out) :: GrV !! \(\frac{dG^r}{dV}\)
      real(pr), optional, intent(out) :: GrT !! \(\frac{dG^r}{dT}\)
      real(pr), optional, intent(out) :: Grn(size(n)) !! \(\frac{dG^r}{dn}\)

      real(pr) :: Ar
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(size(n))
      real(pr) :: ArTV
      real(pr) :: ArV2 !! Second-order intermediate quantity used by this procedure.
      real(pr) :: ArVn(size(n))

      call eos%residual_helmholtz(&
         n, v, t, Ar=Ar, ArV=ArV, &
         ArT=ArT, Arn=Arn, ArTV=ArTV, ArV2=ArV2, ArVn=ArVn &
         )

      if (present(Gr)) Gr = Ar - V*ArV
      if (present(GrT)) GrT = ArT - V*ArTV
      if (present(GrV)) GrV = -V*ArV2
      if (present(Grn)) Grn(:) = Arn(:) - V*ArVn(:)
   end subroutine gibbs_residual_vt

   subroutine entropy_residual_vt(eos, n, V, T, Sr, SrV, SrT, Srn)
      !! Calculate residual entropy given volume and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%entropy_residual_vt(&
      !!    n, V, T, Sr=Sr, SrV=SrV, SrT=SrT, Srn=Srn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), optional, intent(out) :: Sr !! Entropy [bar L / K]
      real(pr), optional, intent(out) :: SrV !! \(\frac{dS^r}{dV}\)
      real(pr), optional, intent(out) :: SrT !! \(\frac{dS^r}{dT}\)
      real(pr), optional, intent(out) :: Srn(size(n)) !! \(\frac{dS^r}{dn}\)

      real(pr) :: Ar
      real(pr) :: ArT
      real(pr) :: ArT2 !! Second-order intermediate quantity used by this procedure.
      real(pr) :: ArTV
      real(pr) :: ArTn(size(n))

      call eos%residual_helmholtz(&
         n, v, t, Ar=Ar, ArT=ArT, ArTV=ArTV, ArT2=ArT2, ArTn=ArTn &
         )

      if (present(Sr)) Sr = -ArT
      if (present(SrT)) SrT = -ArT2
      if (present(SrV)) SrV = -ArTV
      if (present(SrN)) Srn = -ArTn
   end subroutine entropy_residual_vt

   subroutine internal_energy_residual_vt(eos, n, V, T, Ur, UrV, UrT, Urn)
      !! Calculate residual internal energy given volume and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%internal_energy_residual_vt(&
      !!    n, V, T, Ur=Ur, UrV=UrV, UrT=UrT, Urn=Urn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), optional, intent(out) :: Ur !! Internal energy [bar L]
      real(pr), optional, intent(out) :: UrV !! \(\frac{dU^r}{dV}\)
      real(pr), optional, intent(out) :: UrT !! \(\frac{dU^r}{dT}\)
      real(pr), optional, intent(out) :: Urn(size(n)) !! \(\frac{dU^r}{dn}\)

      real(pr) :: Ar
      real(pr) :: ArV
      real(pr) :: ArT
      real(pr) :: Arn(size(n))
      real(pr) :: ArT2 !! Second-order intermediate quantity used by this procedure.
      real(pr) :: ArTV
      real(pr) :: ArTn(size(n))

      call eos%residual_helmholtz(&
         n, v, t, Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, &
         ArTV=ArTV, ArT2=ArT2, ArTn=ArTn &
         )

      if (present(Ur)) Ur = Ar - T*ArT
      if (present(UrT)) UrT = -T*ArT2
      if (present(UrV)) UrV = ArV - T*ArTV
      if (present(Urn)) Urn = Arn - T*ArTn
   end subroutine internal_energy_residual_vt

   subroutine Cv_residual_vt(eos, n, V, T, Cv)
      !! Calculate residual heat capacity volume constant given V and T.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%Cv_residual_vt(n, V, T, Cv=Cv)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(out) :: Cv !! heat capacity V constant [bar L / K]

      real(pr) :: ArT2 !! Second-order intermediate quantity used by this procedure.

      call eos%residual_helmholtz(n, V, T, ArT2=ArT2)

      Cv = -T*ArT2
   end subroutine Cv_residual_vt

   subroutine Cp_residual_vt(eos, n, V, T, Cp)
      !! Calculate residual heat capacity pressure constant given V and T.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! V = 1.0_pr
      !!
      !! call eos%Cp_residual_vt(n, V, T, Cp=Cp)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: V !! Volume [L]
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(out) :: Cp !! heat capacity P constant [bar L / K]

      real(pr) :: nt
      real(pr) :: ArT2 !! Second temperature derivative of residual Helmholtz energy.
      real(pr) :: ArTV !! Mixed temperature/volume derivative of residual Helmholtz energy.
      real(pr) :: ArV2 !! Second volume derivative of residual Helmholtz energy.

      nt = sum(n)

      call eos%residual_helmholtz(n, V, T, ArTV=ArTV, ArV2=ArV2, ArT2=ArT2)

      Cp = &
         -T * ArT2 &
         -T * (-ArTV + nt *R / V)**2 / (-ArV2 - nt*R*T / V**2) &
         - nt * R
   end subroutine Cp_residual_vt

   ! ==========================================================================
   ! PT thermoprops
   ! --------------------------------------------------------------------------
   subroutine helmholtz_residual_pt(eos, n, P, T, root_type, Ar, ArP, ArT, Arn)
      !! Calculate residual Helmholtz energy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%helmholtz_residual_pt(&
      !!    n, P, T, root_type="stable", Ar=Ar, ArP=ArP, ArT=ArT, Arn=Arn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), optional, intent(out) :: Ar
      !! Residual Helmholtz energy [bar L]
      real(pr), optional, intent(out) :: ArP !! \(\frac{dA^r}{dP}\)
      real(pr), optional, intent(out) :: ArT !! \(\frac{dA^r}{dT}\)
      real(pr), optional, intent(out) :: Arn(size(n)) !! \(\frac{dA^r}{dn}\)

      ! Helmholtz at VT
      real(pr) :: Ar_v
      real(pr) :: ArV_v
      real(pr) :: ArT_v
      real(pr) :: Arn_v(size(n))
      real(pr) :: dPdV
      real(pr) :: dPdT
      real(pr) :: dPdn(size(n))
      real(pr) :: dVdP
      real(pr) :: dVdT
      real(pr) :: dVdn(size(n))
      real(pr) :: Z !! Compressibility factor \(PV/(n_TRT)\).
      real(pr) :: nt
      real(pr) :: V
      real(pr) :: P_dummy

      logical :: dp
      logical :: dt
      logical :: dn
      logical :: present_derivs

      dp = present(ArP)
      dt = present(ArT)
      dn = present(Arn)

      present_derivs = dp .or. dt .or. dn

      if (present_derivs) then
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%pressure(&
            n=n, V=V, T=T, P=P_dummy, dPdV=dPdV, dPdT=dPdT, dPdn=dPdn &
            )
         call eos%residual_helmholtz(&
            n=n, V=V, T=T, Ar=Ar_v, ArV=ArV_v, ArT=ArT_v, Arn=Arn_v &
            )

         dVdP = 1 / dPdV
         dVdT = -dPdT / dPdV
         dVdn = -dPdn / dPdV
      else
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%residual_helmholtz(n=n, V=V, T=T, Ar=Ar_v)
      end if

      nt = sum(n)
      Z = P * V / (nt * R * T)

      if (present(Ar)) Ar = Ar_v - nt * R * T * log(Z)

      if (present(ArP)) ArP = ArV_v / dPdV - nt*R*T*(1.0_pr/P + dVdP/V)

      if (present(ArT)) ArT = &
         ArT_v + ArV_v * dVdT - nt*R*log(Z) - nt*R*T*(dVdT / V - 1.0_pr/T)

      if (present(Arn)) Arn = &
         Arn_v + ArV_v * dVdn - R*T*log(Z) - nt*R*T*(dVdn / V - 1.0_pr/nt)
   end subroutine helmholtz_residual_pt

   subroutine enthalpy_residual_pt(eos, n, P, T, root_type, Hr, HrP, HrT, Hrn)
      !! Calculate residual enthalpy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%enthalpy_residual_pt(&
      !!    n, P, T, root_type="stable", Hr=Hr, HrP=HrP, HrT=HrT, Hrn=Hrn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), optional, intent(out) :: Hr !! Residual enthalpy [bar L]
      real(pr), optional, intent(out) :: HrP !! \(\frac{dH^r}{dP}\)
      real(pr), optional, intent(out) :: HrT !! \(\frac{dH^r}{dT}\)
      real(pr), optional, intent(out) :: Hrn(size(n)) !! \(\frac{dH^r}{dn}\)

      real(pr) :: Hr_v !! residual enthalpy vt
      real(pr) :: HrT_v !! residual enthalpy vt
      real(pr) :: HrV_v !! residual enthalpy vt
      real(pr) :: Hrn_v(size(n)) !! residual enthalpy vt
      real(pr) :: V !! Total volume [L].
      real(pr) :: dPdV
      real(pr) :: dPdT
      real(pr) :: dPdn(size(n))
      real(pr) :: P_dummy
      real(pr) :: dVdP
      real(pr) :: dVdT
      real(pr) :: dVdn(size(n))

      logical :: dp
      logical :: dT
      logical :: dn
      logical :: derivs_present

      dp = present(HrP)
      dt = present(HrT)
      dn = present(Hrn)

      derivs_present = dp .or. dt .or. dn

      if (derivs_present) then
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%pressure(&
            n=n, V=V, T=T, P=P_dummy, dPdV=dPdV, dPdT=dPdT, dPdn=dPdn &
            )
         call eos%enthalpy_residual_vt(&
            n=n, V=V, T=T, Hr=Hr_v, HrV=HrV_v, HrT=HrT_v, Hrn=Hrn_v &
            )

         dVdP = 1 / dPdV
         dVdT = -dPdT / dPdV
         dVdn = -dPdn / dPdV
      else
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%enthalpy_residual_vt(n=n, V=V, T=T, Hr=Hr_v)
      end if

      if (present(Hr)) Hr = Hr_v
      if (present(HrP)) HrP = HrV_v * dVdP
      if (present(HrT)) HrT = HrT_v + HrV_v * dVdT
      if (present(Hrn)) Hrn = Hrn_v + HrV_v * dVdn
   end subroutine enthalpy_residual_pt

   subroutine gibbs_residual_pt(eos, n, P, T, root_type, Gr, GrP, GrT, Grn)
      !! Calculate residual Gibbs energy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%gibbs_residual_pt(&
      !!    n, P, T, root_type="stable", Gr=Gr, GrP=GrP, GrT=GrT, Grn=Grn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), optional, intent(out) :: Gr !! Residual Gibbs energy [bar L]
      real(pr), optional, intent(out) :: GrP !! \(\frac{dG^r}{dP}\)
      real(pr), optional, intent(out) :: GrT !! \(\frac{dG^r}{dT}\)
      real(pr), optional, intent(out) :: Grn(size(n)) !! \(\frac{dG^r}{dn}\)

      real(pr) :: Gr_v !! residual Gibbs energy vt
      real(pr) :: GrT_v !! residual Gibbs energy vt
      real(pr) :: GrV_v !! residual Gibbs energy vt
      real(pr) :: Grn_v(size(n)) !! residual Gibbs energy vt
      real(pr) :: Z
      real(pr) :: nt
      real(pr) :: V !! Total volume [L].
      real(pr) :: dPdV
      real(pr) :: dPdT
      real(pr) :: dPdn(size(n))
      real(pr) :: P_dummy
      real(pr) :: dVdP
      real(pr) :: dVdT
      real(pr) :: dVdn(size(n))

      logical :: dp
      logical :: dt
      logical :: dn
      logical :: present_derivs

      dp = present(GrP)
      dt = present(GrT)
      dn = present(Grn)

      present_derivs = dp .or. dt .or. dn

      if (present_derivs) then
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%pressure(&
            n=n, V=V, T=T, P=P_dummy, dPdV=dPdV, dPdT=dPdT, dPdn=dPdn &
            )
         call eos%gibbs_residual_vt(&
            n=n, V=V, T=T, Gr=Gr_v, GrV=GrV_v, GrT=GrT_v, Grn=Grn_v &
            )

         dVdP = 1 / dPdV
         dVdT = -dPdT / dPdV
         dVdn = -dPdn / dPdV
      else
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%gibbs_residual_vt(n=n, V=V, T=T, Gr=Gr_v)
      end if

      nt = sum(n)
      Z = P * V / (nt * R * T)

      if (present(Gr)) Gr = Gr_v - nt * R * T * log(Z)

      if (present(GrP)) GrP = GrV_v / dPdV - nt*R*T*(1.0_pr/P + dVdP/V)

      if (present(GrT)) GrT = &
         GrT_v + GrV_v * dVdT - nt*R*log(Z) - nt*R*T*(dVdT / V - 1.0_pr/T)

      if (present(Grn)) Grn = &
         Grn_v + GrV_v * dVdn - R*T*log(Z) - nt*R*T*(dVdn / V - 1.0_pr/nt)
   end subroutine gibbs_residual_pt

   subroutine entropy_residual_pt(eos, n, P, T, root_type, Sr, SrP, SrT, Srn)
      !! Calculate residual entropy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%entropy_residual_pt(&
      !!    n, P, T, root_type="stable", Sr=Sr, SrP=SrP, SrT=SrT, Srn=Srn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), optional, intent(out) :: Sr !! Residual entropy [bar L K^-1]
      real(pr), optional, intent(out) :: SrP !! \(\frac{dS^r}{dP}\)
      real(pr), optional, intent(out) :: SrT !! \(\frac{dS^r}{dT}\)
      real(pr), optional, intent(out) :: Srn(size(n)) !! \(\frac{dS^r}{dn}\)

      real(pr) :: Sr_v !! residual entropy vt
      real(pr) :: SrT_v !! residual entropy vt
      real(pr) :: SrV_v !! residual entropy vt
      real(pr) :: Srn_v(size(n)) !! residual entropy vt
      real(pr) :: dPdV
      real(pr) :: dPdT
      real(pr) :: dPdn(size(n))
      real(pr) :: dVdT
      real(pr) :: dVdP
      real(pr) :: dVdn(size(n))
      real(pr) :: Z !! Compressibility factor \(PV/(n_TRT)\).
      real(pr) :: nt
      real(pr) :: V
      real(pr) :: P_dummy

      logical :: dp
      logical :: dt
      logical :: dn
      logical :: derivs_present

      dp = present(SrP)
      dt = present(SrT)
      dn = present(Srn)
      derivs_present = dp .or. dt .or. dn

      if (derivs_present) then
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%pressure(&
            n=n, V=V, T=T, P=P_dummy, dPdV=dPdV, dPdT=dPdT, dPdn=dPdn &
            )
         call eos%entropy_residual_vt(&
            n=n, V=V, T=T, Sr=Sr_v, SrV=SrV_v, SrT=SrT_v, Srn=Srn_v &
            )

         dVdP = 1 / dPdV
         dVdT = -dPdT / dPdV
         dVdn = -dPdn / dPdV
      else
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%entropy_residual_vt(n=n, V=V, T=T, Sr=Sr_v)
      end if

      nt = sum(n)
      Z = P * V / (nt * R * T)

      if (present(Sr)) Sr = Sr_v + nt * R * log(Z)

      if (present(SrP)) SrP = SrV_v * dVdP + nt*R*(1.0_pr / P + dVdP / V)

      if (present(SrT)) SrT = SrT_v + SrV_v * dVdT + nt*R*(dVdT / V - 1.0_pr/T)

      if (present(Srn)) Srn = &
         Srn_v + SrV_v * dVdn + R*log(Z) + nt*R*(dVdn / V - 1.0_pr/nt)
   end subroutine entropy_residual_pt

   subroutine internal_energy_residual_pt(&
      eos, n, P, T, root_type, Ur, UrP, UrT, Urn &
      )
      !! Calculate residual internal energy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%internal_energy_residual_pt(&
      !!    n, P, T, root_type="stable", Ur=Ur, UrP=UrP, UrT=UrT, Urn=Urn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), optional, intent(out) :: Ur !! Residual internal energy [bar L]
      real(pr), optional, intent(out) :: UrP !! \(\frac{dU^r}{dP}\)
      real(pr), optional, intent(out) :: UrT !! \(\frac{dU^r}{dT}\)
      real(pr), optional, intent(out) :: Urn(size(n)) !! \(\frac{dU^r}{dn}\)

      real(pr) :: Ur_v
      real(pr) :: UrT_v
      real(pr) :: UrV_v
      real(pr) :: Urn_v(size(n))
      real(pr) :: V !! Total volume [L].
      real(pr) :: dPdV
      real(pr) :: dPdT
      real(pr) :: dPdn(size(n))
      real(pr) :: P_dummy
      real(pr) :: dVdP
      real(pr) :: dVdT
      real(pr) :: dVdn(size(n))

      logical :: dp
      logical :: dT
      logical :: dn
      logical :: derivs_present

      dp = present(UrP)
      dt = present(UrT)
      dn = present(Urn)

      derivs_present = dp .or. dt .or. dn

      if (derivs_present) then
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%pressure(&
            n=n, V=V, T=T, P=P_dummy, dPdV=dPdV, dPdT=dPdT, dPdn=dPdn &
            )
         call eos%internal_energy_residual_vt(&
            n=n, V=V, T=T, Ur=Ur_v, UrV=UrV_v, UrT=UrT_v, Urn=Urn_v &
            )

         dVdP = 1 / dPdV
         dVdT = -dPdT / dPdV
         dVdn = -dPdn / dPdV
      else
         call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
         call eos%internal_energy_residual_vt(n=n, V=V, T=T, Ur=Ur_v)
      end if

      if (present(Ur)) Ur = Ur_v
      if (present(UrP)) UrP = UrV_v * dVdP
      if (present(UrT)) UrT = UrT_v + UrV_v * dVdT
      if (present(Urn)) Urn = Urn_v + UrV_v * dVdn
   end subroutine internal_energy_residual_pt

   subroutine Cv_residual_pt(eos, n, P, T, root_type, Cv)
      !! Calculate residual heat capacity at constant volume given pressure and
      !! temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%Cv_residual_pt(&
      !!    n, P, T, root_type="stable", Cv=Cv &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out) :: Cv
      !! Residual heat capacity at constant volume [bar L K^-1]

      real(pr) :: V

      call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
      call eos%Cv_residual_vt(n=n, V=V, T=T, Cv=Cv)
   end subroutine Cv_residual_pt

   subroutine Cp_residual_pt(eos, n, P, T, root_type, Cp)
      !! Calculate residual heat capacity at constant pressure given pressure
      !! and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%Cp_residual_pt(&
      !!    n, P, T, root_type="stable", Cp=Cp &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out) :: Cp
      !! Residual heat capacity at constant pressure [bar L K^-1]

      real(pr) :: V

      call eos%volume(n=n, P=P, T=T, V=V, root_type=root_type)
      call eos%Cp_residual_vt(n=n, V=V, T=T, Cp=Cp)
   end subroutine Cp_residual_pt

   ! ==========================================================================
   ! Excess thermoprops
   ! --------------------------------------------------------------------------
   subroutine ln_activity_coefficient(&
      eos, n, P, T, root_type, lngamma, dlngammadP, dlngammadT, dlngammadn &
      )
      !! Calculate natural logarithm of activity coefficients and its
      !! derivatives given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%ln_activity_coefficient(&
      !!    n, P, T, root_type="stable", &
      !!    lngamma=lngamma, dlngammadP=dlngammadP, &
      !!    dlngammadT=dlngammadT, dlngammadn=dlngammadn &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out), optional :: lngamma(size(n))
      !! Natural logarithm of activity coefficient
      real(pr), intent(out), optional :: dlngammadP(size(n))
      !! \(\frac{d\ln\gamma}{dP}\)
      real(pr), intent(out), optional :: dlngammadT(size(n))
      !! \(\frac{d\ln\gamma}{dT}\)
      real(pr), intent(out), optional :: dlngammadn(size(n),size(n))
      !! \(\frac{d\ln\gamma}{dn}\)

      ! Mixture properties
      real(pr) :: lnPhi(size(n)) !! Log fugacity coefficients.
      real(pr) :: dlnPhidT(size(n))
      real(pr) :: dlnPhidn(size(n),size(n))
      real(pr) :: dPdV
      real(pr) :: dPdn(size(n))
      real(pr) :: dVdn(size(n))

      ! Pure properties
      real(pr) :: vi(size(n))
      real(pr) :: vi_temp
      real(pr) :: npure(size(n))
      real(pr) :: lnPhi_i(size(n)) !! Logarithmic thermodynamic quantity or intermediate.
      real(pr) :: dlnPhi_i_dT(size(n))
      real(pr) :: lnPhi_i_temp(size(n)) !! Logarithmic thermodynamic quantity or intermediate.
      real(pr) :: dlnPhi_i_dT_temp(size(n))

      integer :: i !! Loop/index variable.

      logical :: gam
      logical :: dp
      logical :: dt
      logical :: dn
      logical :: present_derivs

      gam = present(lngamma)
      dp = present(dlngammadP)
      dt = present(dlngammadT)
      dn = present(dlngammadn)
      present_derivs = dp .or. dt .or. dn


      ! Call to mixture fugacity coefficient at PT
      ! TODO: maybe more efficient later?
      if (.not. present_derivs) then
         call eos%lnphi_pt(n=n, P=P, T=T, root_type=root_type, lnPhi=lnPhi)
      else
         call eos%lnphi_pt(&
            n=n, P=P, T=T, root_type=root_type, &
            lnPhi=lnPhi, dlnPhidT=dlnPhidT, dlnPhidn=dlnPhidn, &
            dPdV=dPdV, dPdn=dPdn &
            )

         dVdn = -dPdn / dPdV
      end if

      ! Pure components calls
      vi = 0.0_pr
      lnPhi_i = 0.0_pr

      if (dt) then
         dlnPhi_i_dT = 0.0_pr
      end if

      do i=1, size(n)
         npure = 0.0_pr
         npure(i) = 1.0_pr

         if (.not. dt) then
            call eos%lnphi_pt(&
               n=npure, P=P, T=T, V=vi_temp, root_type="stable", &
               lnPhi=lnPhi_i_temp &
               )
         else
            call eos%lnphi_pt(&
               n=npure, P=P, T=T, V=vi_temp, root_type="stable", &
               lnPhi=lnPhi_i_temp, dlnPhidT=dlnPhi_i_dT_temp &
               )
         end if

         vi(i) = vi_temp
         lnPhi_i(i) = lnPhi_i_temp(i)

         if (dt) then
            dlnPhi_i_dT(i) = dlnPhi_i_dT_temp(i)
         end if
      end do

      ! returns
      if (gam) lngamma = lnPhi - lnPhi_i
      if (dt) dlngammadT = dlnPhidT - dlnPhi_i_dT
      if (dp) dlngammadP = (dVdn - vi) / (R * T)
      if (dn) dlngammadn = dlnPhidn
   end subroutine ln_activity_coefficient

   subroutine gibbs_excess(eos, n, P, T, root_type, Ge, GeP, GeT, Gen)
      !! Calculate excess Gibbs energy and its derivatives given pressure and
      !! temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%gibbs_excess(&
      !!    n, P, T, root_type="stable", &
      !!    Ge=Ge, GeP=GeP, GeT=GeT, Gen=Gen &
      !!    )
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out), optional :: Ge
      !! Excess Gibbs energy [bar L]
      real(pr), intent(out), optional :: GeP
      !! \(\frac{dG^E}{dP}\)
      real(pr), intent(out), optional :: GeT
      !! \(\frac{dG^E}{dT}\)
      real(pr), intent(out), optional :: Gen(size(n))
      !! \(\frac{dG^E}{dn}\)

      real(pr) :: lngamma(size(n))
      real(pr) :: dlngammadP(size(n))
      real(pr) :: dlngammadT(size(n))

      logical :: dp
      logical :: dt
      logical :: dn
      logical :: present_derivs

      dp = present(GeP)
      dt = present(GeT)
      dn = present(Gen)
      present_derivs = dp .or. dt .or. dn

      if (.not. present_derivs) then
         call eos%ln_activity_coefficient(&
            n=n, P=P, T=T, root_type=root_type, lngamma=lngamma &
            )
      else
         call eos%ln_activity_coefficient(&
            n=n, P=P, T=T, root_type=root_type, &
            lngamma=lngamma, dlngammadP=dlngammadP, &
            dlngammadT=dlngammadT &
            )
      end if

      if (present(Ge)) Ge = R * T * sum(n * lngamma)
      if (present(GeP)) GeP = R * T * sum(n * dlngammadP)
      if (present(GeT)) GeT = R * sum(n * lngamma) + R * T * sum(n * dlngammadT)
      if (present(Gen)) Gen = R * T * lngamma
   end subroutine gibbs_excess

   subroutine enthalpy_excess(eos, n, P, T, root_type, He)
      !! Calculate excess enthalpy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%enthalpy_excess(n, P, T, root_type="stable", He=He)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out) :: He
      !! Excess enthalpy [bar L]

      real(pr) :: dlngammadT(size(n))

      call eos%ln_activity_coefficient(&
         n=n, P=P, T=T, root_type=root_type, dlngammadT=dlngammadT &
         )

      He = -R * T**2 * sum(n * dlngammadT)
   end subroutine enthalpy_excess

   subroutine volume_excess(eos, n, P, T, root_type, Ve)
      !! Calculate excess volume given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%volume_excess(n, P, T, root_type="stable", Ve=Ve)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out) :: Ve !! Excess volume [L]

      real(pr) :: dlngammadP(size(n))

      call eos%ln_activity_coefficient(&
         n=n, P=P, T=T, root_type=root_type, dlngammadP=dlngammadP &
         )

      Ve = R * T * sum(n * dlngammadP)
   end subroutine volume_excess

   subroutine entropy_excess(eos, n, P, T, root_type, Se)
      !! Calculate excess entropy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%entropy_excess(n, P, T, root_type="stable", Se=Se)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out) :: Se
      !! Excess entropy [bar L K^-1]

      real(pr) :: lngamma(size(n)) !! Logarithmic thermodynamic quantity or intermediate.
      real(pr) :: dlngammadT(size(n))

      call eos%ln_activity_coefficient(&
         n=n, P=P, T=T, root_type=root_type, &
         lngamma=lngamma, dlngammadT=dlngammadT &
         )

      Se = -R * T * sum(n * dlngammadT) - R * sum(n * lngamma)
   end subroutine entropy_excess

   subroutine helmholtz_excess(eos, n, P, T, root_type, Ae)
      !! Calculate excess Helmholtz energy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%helmholtz_excess(n, P, T, root_type="stable", Ae=Ae)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out) :: Ae
      !! Excess Helmholtz energy [bar L]

      real(pr) :: lngamma(size(n)) !! Logarithmic thermodynamic quantity or intermediate.
      real(pr) :: dlngammadP(size(n))

      call eos%ln_activity_coefficient(&
         n=n, P=P, T=T, root_type=root_type, &
         lngamma=lngamma, dlngammadP=dlngammadP &
         )

      Ae = R * T * sum(n * lngamma) - P * R * T * sum(n * dlngammadP)
   end subroutine helmholtz_excess

   subroutine internal_energy_excess(eos, n, P, T, root_type, Ue)
      !! Calculate excess internal energy given pressure and temperature.
      !!
      !! # Examples
      !!
      !! ```fortran
      !! eos = PengRobinson76(Tc, Pc, w)
      !!
      !! n = [1.0_pr, 1.0_pr]
      !! T = 300.0_pr
      !! P = 1.0_pr
      !!
      !! call eos%internal_energy_excess(n, P, T, root_type="stable", Ue=Ue)
      !! ```
      class(ArModel), intent(in) :: eos !! Model
      real(pr), intent(in) :: n(:) !! Moles number vector
      real(pr), intent(in) :: P !! Pressure [bar]
      real(pr), intent(in) :: T !! Temperature [K]
      character(len=*), intent(in) :: root_type
      !! Desired root-type to solve. Options are:
      !! `["liquid", "vapor", "stable"]`
      real(pr), intent(out) :: Ue
      !! Excess internal energy [bar L]

      real(pr) :: dlngammadP(size(n))
      real(pr) :: dlngammadT(size(n))

      call eos%ln_activity_coefficient(&
         n=n, P=P, T=T, root_type=root_type, &
         dlngammadP=dlngammadP, dlngammadT=dlngammadT &
         )

      Ue = -P * R * T * sum(n * dlngammadP) - R * T**2 * sum(n * dlngammadT)
   end subroutine internal_energy_excess

   ! ==========================================================================
   ! Other methods
   ! --------------------------------------------------------------------------
   real(pr) function Psat_pure(eos, ncomp, T, Vl, Vv, converged)
      !! # Psat_pure
      !!
      !! # Description
      !! Calculation of saturation pressure of a pure component. Liquid and
      !! vapor volumes are initialized at 100 bar and 0.001 bar, then
      !! `solve_point_psat` applies Newton iterations at fixed temperature.
      !! The returned value is the pressure evaluated at the converged liquid
      !! volume [bar].
      class(ArModel), intent(in) :: eos !! Model that will be used
      integer, intent(in) :: ncomp
      !! Number of component in the mixture from which the saturation pressure
      !! will be calculated
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(out) :: Vl !! Liquid volume [L]
      real(pr), intent(out) :: Vv !! Vapor volume [L]
      logical, optional, intent(out) :: converged !! The calculation converged

      real(pr) :: n(size(eos)) !! Mole numbers selecting the pure component [mol]
      real(pr) :: F(3) !! Residual or scalar equation value.
      real(pr) :: X(3) !! Variables \([\ln V_l, \ln V_v, \ln T]\)
      real(pr) :: dF(3, 3)
      real(pr) :: S
      integer, parameter :: ns=3
      integer :: its !! Iteration count.
      real(pr) :: Pc(size(eos))

      n = 0
      n(ncomp) = 1
      Pc = eos%components%Pc
      call eos%volume(n, 100._pr, T, V=Vl, root_type="liquid")
      call eos%volume(n, 0.001_pr, T, V=Vv, root_type="vapor")

      X = [log(Vl), log(Vv), log(T)]
      S = log(T)

      F = 10
      call solve_point_psat(eos, ncomp, size(n), X, ns, S, F, dF, its)
      Vl = exp(X(1))
      Vv = exp(X(2))

      if (present(converged)) then
         converged = .not. any(isnan(F))
      end if

      call eos%pressure(n, Vl, T, Psat_pure)
   end function Psat_pure

   subroutine solve_point_psat(model, ncomp, nc, X, ns, S, F, dF, its)
      !! # Solve point
      !!
      !! Solve a saturation point for a pure component.
      !!
      !! ## Description
      !! The set of equations solved with Newton's method is:
      !!
      !! \[
      !! \begin{align*}
      !! f_1 &= \ln f_{z}(V_z, T) - \ln f_{y}(V_y, T) \\
      !! f_2 &= P_z(V_z, T) - P_y(V_y, T) \\
      !! f_3 &= X_{ns} - S
      !! \end{align*}
      !! \]
      !!
      !! where \(z\) and \(y\) denote the liquid and vapor phases of the pure
      !! component. The vector of variables \(X\) is
      !! \([ \ln V_z, \ln V_y, \ln T ]\).
      use yaeos__math, only: solve_system

      class(ArModel), intent(in) :: model
      !! Thermodynamic model
      integer, intent(in) :: ncomp
      !! Component index
      integer, intent(in) :: nc
      !! Total number of components
      real(pr), intent(in out) :: X(3)
      !! Variables \([\ln V_z, \ln V_y, \ln T]\)
      integer, intent(in) :: ns
      !! Index of the specified variable in `X`.
      real(pr), intent(in) :: S
      !! Variable value specified to solve
      real(pr), intent(out) :: F(3)
      !! Residual vector
      real(pr), intent(out) :: dF(3, 3)
      !! Jacobian
      integer, intent(out) :: its
      !! Number of iterations

      real(pr) :: z(nc) !! Pure-component mole vector
      real(pr) :: lnfug_z(nc) !! Logarithmic thermodynamic quantity or intermediate.
      real(pr) :: lnfug_y(nc) !! Logarithmic thermodynamic quantity or intermediate.
      real(pr) :: dlnfdv_z(nc)
      real(pr) :: dlnfdv_y(nc)
      real(pr) :: dlnfdt_z(nc)
      real(pr) :: dlnfdt_y(nc)
      real(pr) :: dPdTz
      real(pr) :: dPdTy
      real(pr) :: dPdVz !! Pressure derivative with respect to the feed-phase volume.
      real(pr) :: dPdVy !! Pressure derivative with respect to the incipient-phase volume.
      real(pr) :: Vz
      real(pr) :: Vy

      real(pr) :: T
      real(pr) :: Pz
      real(pr) :: Py
      real(pr) :: dX(3)
      real(pr) :: B
      real(pr) :: Xnew(3)

      integer :: i !! Loop/index variable.

      i = ncomp

      dX = 1
      F = 1
      z = 0
      z(i) = 1
      B = model%get_v0(z, 1._pr, 150._pr)

      its = 0
      do while((maxval(abs(dX)) > 1e-7 .and. maxval(abs(F)) > 1e-7))
         its = its+1
         
         call isofugacity(X, F, dF)
         
         if (any(isnan(F))) exit
         
         dX = solve_system(dF, -F)

         ! do while(exp(X(1) + dX(1)) < B)
         !    dX = dX/2
         ! end do

         Xnew = X + dX
         X = Xnew
      end do
   contains
      subroutine isofugacity(X, F, dF)
         !! # isofugacity
         !! Evaluate pure-fluid saturation residuals for the volume solver.
         !! The log-state vector contains liquid volume, vapor volume, and
         !! temperature; residuals enforce fugacity and pressure equality plus
         !! the variable specification.
         real(pr), intent(inout) :: X(3) !! Variables \([\ln V_z, \ln V_y, \ln T]\)
         real(pr), intent(out) :: F(3) !! Residual vector
         real(pr), intent(out) :: dF(3,3) !! Jacobian \(\partial F_i/\partial X_j\)

         F = 0
         dF = 0

         Vz = exp(X(1))
         Vy = exp(X(2))
         T = exp(X(3))

         call model%lnfug_vt(z, V=Vz, T=T, P=Pz, lnf=lnfug_z, dlnfdV=dlnfdv_z, dlnfdT=dlnfdT_z, dPdV=dPdVz, dPdT=dPdTz)
         call model%lnfug_vt(z, V=Vy, T=T, P=Py, lnf=lnfug_y, dlnfdV=dlnfdv_y, dlnfdT=dlnfdT_y, dPdV=dPdVy, dPdT=dPdTy)

         F = 0
         dF = 0
         F(1) = lnfug_z(i) - lnfug_y(i)
         F(2) = Pz-Py
         F(3) = X(ns) - S

         df(1, 1) = Vz * dlnfdv_z(i)
         df(1, 2) = -Vy * dlnfdv_y(i)
         df(1, 3) = T * (dlnfdt_z(i) - dlnfdt_y(i))

         df(2, 1) = Vz * dPdVz
         df(2, 2) = -Vy * dPdVy
         df(2, 3) = T * (dPdTz - dPdTy)


         ! df(2, 1) = Vz/Pz * dPdVz
         ! df(2, 2) = -Vy/Py * dPdVy
         ! df(2, 3) = 1/Pz * dPdTz - dPdTy / Py

         df(3, ns) = -1
      end subroutine isofugacity
   end subroutine solve_point_psat
end module yaeos__models_ar
