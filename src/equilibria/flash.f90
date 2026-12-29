module yaeos__equilibria_flash
   !! # Flash calculations
   !!
   !! # Description
   !! Two-phase isothermal flash calculations at specified pressure or
   !! volume. The main entry point is [[flash]], which uses successive
   !! substitution with a Rachford-Rice inner solve. The module also provides
   !! [[flash_no_beta_limits]], which does not force the K-factors into the
   !! region where \(0 < \beta < 1\).
   !!
   !! # Examples
   !! ```fortran
   !! result = flash(model, z, T, p_spec=P)
   !! if (result%kind == "split") print *, result%beta, result%x, result%y
   !! ```
   use yaeos__constants, only: pr
   use yaeos__models_base, only: BaseModel
   use yaeos__models_ar, only: ArModel
   use yaeos__models_ge, only: GeModel
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__equilibria_rachford_rice, only: betato01, betalimits, rachford_rice, solve_rr
   use yaeos__equilibria_auxiliar, only: k_wilson
   use yaeos__solvers_pressure_equality, only: pressure_equality_V_beta_xy
   use iso_fortran_env, only: error_unit
   implicit none

   private

   public :: flash
   public :: flash_no_beta_limits

   integer, parameter :: OSCILLATION_ITERS = 40
   !! Iterations before the oscillations of the K-factors are damped. Most of
   !! the flashes that converge need less than this.

contains

   type(EquilibriumState) function flash(model, z, t, v_spec, p_spec, k0, iters)
      !! # flash
      !!
      !! # Description
      !! Flash algorithm using successive substitutions.
      !!
      !! Available specifications:
      !!
      !! - TP (with T and P_spec variables)
      !! - TV (with T and V_spec variables)
      !! - T for a GeModel
      !!
      !! For a GeModel, omitting `k0` initializes the liquid-liquid split from
      !! the trial composition that minimizes the tangent-plane distance.
      !! The fixed-point iteration solves the phase equilibrium and material
      !! balance equations for a two-phase split (\(0 \lt \beta \lt 1\)).
      !!
      !! Iterates until \(\max|\Delta \ln K_i| \le 10^{-6}\) or 500
      !! iterations.
      !!
      !! # Result
      !! - `kind = "split"`: `x` and `y` fulfill the isofugacity criterion and
      !!   \(0 < \beta < 1\).
      !! - `kind = "failed"`: no phase split was found. `P = -1`, `beta = -1`,
      !!   all the elements of `x` and `y` are one (NaN for components that
      !!   are absent from the feed), and the volumes are not set. This is
      !!   the result for a feed with a single phase, where the iteration
      !!   converges to the trivial solution (\(K_i \approx 1\)) or to
      !!   K-factors without a solution in \(0 < \beta < 1\). It is also the
      !!   result when 500 iterations are not enough, so it does not prove
      !!   that the feed is stable: use [[min_tpd]] for that.
      !!
      !! When the K-factors become NaN and the iteration goes on with them,
      !! `x`, `y` and `beta` are NaN and `kind = "split"`.
      use yaeos__equilibria_stability, only: min_tpd
      class(BaseModel), intent(in) :: model !! Thermodynamic model
      real(pr), intent(in) :: z(:) !! Global composition (molar fractions)
      real(pr), intent(in) :: t !! Temperature [K]
      real(pr), optional, intent(in) :: v_spec !! Specified Volume [L/mol]
      real(pr), optional, intent(in) :: p_spec !! Specified Pressure [bar]
      real(pr), optional, intent(in) :: k0(:) !! Initial K factors (y/x)
      integer, optional, intent(out) :: iters !! Number of iterations (also stored in the result's `iters`)
      integer :: its !! Iteration counter; copied to `iters` when it is present.

      ! Results from flash calculation
      real(pr), dimension(size(z)) :: x !! composition of liquid (molar fractions)
      real(pr), dimension(size(z)) :: y !! composition of vapour (molar fractions)
      real(pr) :: beta !! total fraction of vapour (molar base)

      ! Intermediate variables during calculation process
      real(pr) :: P
      real(pr) :: V
      real(pr), dimension(size(z)) :: lnfug_y
      real(pr), dimension(size(z)) :: lnfug_x
      real(pr), dimension(size(z)) :: K !! Equilibrium ratios \(K_i = y_i/x_i\).
      real(pr), dimension(size(z)) :: dK
      real(pr), dimension(size(z)) :: lnK
      real(pr), dimension(size(z)) :: dKold
      real(pr), dimension(size(z)) :: lnKold

      real(pr) :: g0 !! function g valuated at beta=0 and 1, based on Wilson K factors
      real(pr) :: g1 !! function g valuated at beta=0 and 1, based on Wilson K factors
      real(pr), dimension(size(z)) :: lnK_xy !! \(\ln K\) that gave `x` and `y`
      logical :: is_split !! The final K-factors correspond to a phase split
      real(pr) :: bmin
      real(pr) :: bmax
      real(pr) :: Vy
      real(pr) :: Vx

      character(len=2) :: spec !! Flash specification [TP | TV | T]


      ! ========================================================================
      ! Starting steps
      ! ------------------------------------------------------------------------

      select type (model)
       class is (ArModel)
         if (present(V_spec) .and. present(P_spec)) then
            write (*, *) "ERROR: Can't specify pressure and volume in Flash"
            return
         else if (present(p_spec)) then
            spec = "TP"
            p = p_spec
         else if (present(v_spec)) then
            spec = "TV"
            v = v_spec
         end if

         if (spec == 'TV') then
            Vx = 0.0
            if (.not. present(k0)) then
               ! the EoS one-phase pressure will be used to estimate Wilson K factors
               call model%pressure(z, v_spec, t, p=p)
               if (P < 0) P = 1.0
            end if
         end if

         if (present(K0)) then
            K = K0
         else
            K = k_wilson(model, t, p)
         end if

       class is (GeModel)
         if (present(v_spec) .or. present(p_spec)) then
            write(error_unit, *) "Flash: GeModel can only spec T"
            return
         end if

         spec = "T"
         P = 1._pr ! Reference pressure for the activity-coefficient stability call.
         Vx = 0._pr
         Vy = 0._pr

         if (present(K0)) then
            K = K0
         else
            block
               real(pr) :: mintpd

               ! Store the trial composition in K, then convert it to phase ratios.
               call min_tpd(model, z, P=P, T=T, mintpd=mintpd, w=K)
               where (z /= 0._pr)
                  K = K/z
               elsewhere
                  K = 0._pr
               end where
            end block
         end if
      end select


      ! Absent species have no phase ratio. Use a neutral value in the solver
      ! so they contribute zero to Rachford-Rice and can enter log(K).
      where (z == 0._pr) K = 1._pr

      ! Get K values that assure that beta is between 0 and 1
      call betato01(z, K)

      ! now we must have  g0>0 and g1<0 and therefore 0<beta<1 (M&M page 252)
      call betalimits(z, K, bmin, bmax)
      beta = (bmin + bmax)/2 ! first guess for beta

      lnK = log(K)
      where (z == 0._pr) lnK = 0._pr

      ! ========================================================================
      ! Solve with successive substitutions
      ! ------------------------------------------------------------------------
      dK = 1.0
      its = 0
      do while (maxval(abs(dK)) > 1.e-6_pr)
         its = its + 1

         ! Assure that beta is between the limits
         call betalimits(z, K, bmin, bmax) ! 26/06/15
         if ((beta < bmin) .or. (bmax < beta)) then
            beta = (bmin + bmax)/2
         end if

         ! Step is too big, go back
         if (maxval(abs(dK)) > 1.10_pr) then
            ! 26/11/2014
            g0 = sum(z*K) - 1._pr
            g1 = 1._pr - sum(z/K)
            if (g0 < 0 .or. g1 > 0) then
               ! bring beta back to range, by touching K
               call betato01(z, K)
               call betalimits(z, K, bmin, bmax)
               beta = (bmin + bmax)/2 ! new guess for beta
            end if
         end if

         call betato01(z, K)
         lnK_xy = log(K)
         call solve_rr(z, K, beta, bmin, bmax)

         y = z * K / (1 + beta*(K - 1._pr))
         x = y/K

         ! Calculate fugacities for each kind of specification

         select type (model)
          class is (GeModel)
            call model%ln_activity_coefficient(y, T, lngamma=lnfug_y)
            call model%ln_activity_coefficient(x, T, lngamma=lnfug_x)
          class is (ArModel)
            select case (spec)
             case("TV")
               ! find Vy,Vx (vV and vL) from V balance and P equality equations
               call pressure_equality_V_beta_xy(model, T, V, beta, x, y, Vx, Vy, P)
               call model%lnphi_pt(y, P, T, V=Vy, root_type="stable", lnPhi=lnfug_y)
               call model%lnphi_pt(x, P, T, V=Vx, root_type="liquid", lnPhi=lnfug_x)
             case("TP")
               call model%lnphi_pt(y, P, T, V=Vy, root_type="stable", lnPhi=lnfug_y)
               call model%lnphi_pt(x, P, T, V=Vx, root_type="liquid", lnPhi=lnfug_x)
            end select
         end select

         dKold = dK
         lnKold = lnK

         lnK = lnfug_x - lnfug_y
         where (z == 0._pr) lnK = 0._pr
         dK = lnK - lnKold

         if (spec == "TV") then
            ! The pressure changes in every iteration, and full steps can move
            ! away from the solution. Then round-off decides if they end in it
            ! or in K = 1. Half steps converge to the same solution.
            lnK = (lnK + lnKold)/2
         else if ( &
            its > OSCILLATION_ITERS .and. dot_product(dK, dKold) < 0) then
            ! The last two steps have opposite directions: the iteration
            ! oscillates around the solution, which is closer to the average.
            lnK = (lnK + lnKold)/2
         end if

         K = exp(lnK)

         if (its > 500) then
            p = -1
            exit
         end if
      end do

      ! ========================================================================
      ! Format results
      ! ------------------------------------------------------------------------
      if (spec == 'TP') V = beta*Vy + (1 - beta)*Vx

      ! `betato01` scales the K-factors that have no solution in 0 < beta < 1.
      ! The iteration can converge to such K-factors, those of a feed with a
      ! single phase. They are not the ones that gave `x` and `y`, so these
      ! phases are not in equilibrium. Absent species have no phase ratio.
      is_split = .not. ( &
         maxval(abs(lnK - lnK_xy), mask=z /= 0._pr) > 1.e-5_pr &
         .or. sum(z*K) <= 1 .or. sum(z/K) <= 1 &
         .or. (any(isnan(lnK)) .and. .not. isnan(beta)))

      if (.not. is_split .or. P < 0 .or. &
         (maxval(K) < 1.001_pr .and. minval(K) > 0.999_pr)) then ! trivial solution
         flash%kind = "failed"
         P = -1.0
         flash%x = x/x
         flash%y = y/y
         if (present(iters)) iters = its
         flash%iters = its
         flash%P = P
         flash%T = T
         flash%beta = -1.0
         return
      end if

      flash%kind = "split"
      if (present(iters)) iters = its
      flash%iters = its
      flash%P = P
      flash%T = T

      flash%x = x
      flash%y = y
      flash%Vx = Vx
      flash%Vy = Vy
      flash%beta = beta
   end function flash

   type(EquilibriumState) function flash_no_beta_limits(model, z, t, beta0, v_spec, p_spec, k0, iters) result(flash)
      !! # flash_no_beta_limits
      !!
      !! # Description
      !! Flash algorithm using successive substitutions that, unlike [[flash]],
      !! does not rescale the K-factors with `betato01` to force
      !! \(0 < \beta < 1\), so negative-flash solutions can be reached.
      !!
      !! Available specifications:
      !!
      !! - TP (with T and P_spec variables)
      !! - TV (with T and V_spec variables)
      !!
      !! Failure handling is the same as in [[flash]].
      use yaeos__auxiliar, only: optval
      class(BaseModel), intent(in) :: model !! Thermodynamic model
      real(pr), intent(in) :: z(:) !! Global composition (molar fractions)
      real(pr), intent(in) :: t !! Temperature [K]
      real(pr), intent(in) :: beta0 !! Initial guess for the vapor fraction
      real(pr), optional, intent(in) :: v_spec !! Specified Volume [L/mol]
      real(pr), optional, intent(in) :: p_spec !! Specified Pressure [bar]
      real(pr), optional, intent(in) :: k0(:) !! Initial K factors (y/x)
      integer, optional, intent(out) :: iters !! Number of iterations (also stored in the result's `iters`)
      integer :: its !! Iteration counter; copied to `iters` when it is present.

      ! Results from flash calculation
      real(pr), dimension(size(z)) :: x !! composition of liquid (molar fractions)
      real(pr), dimension(size(z)) :: y !! composition of vapour (molar fractions)
      real(pr) :: beta !! total fraction of vapour (molar base)

      ! Intermediate variables during calculation process
      real(pr) :: P
      real(pr) :: V
      real(pr), dimension(size(z)) :: lnfug_y
      real(pr), dimension(size(z)) :: lnfug_x
      real(pr), dimension(size(z)) :: K !! Equilibrium ratios \(K_i = y_i/x_i\).
      real(pr), dimension(size(z)) :: dK
      real(pr), dimension(size(z)) :: lnK
      real(pr), dimension(size(z)) :: dKold
      real(pr), dimension(size(z)) :: lnKold

      real(pr) :: bmin
      real(pr) :: bmax
      real(pr) :: Vy
      real(pr) :: Vx

      character(len=2) :: spec !! Flash specification [PT | VT]


      ! ========================================================================
      ! Starting steps
      ! ------------------------------------------------------------------------

      select type (model)
       class is (ArModel)
         if (present(V_spec) .and. present(P_spec)) then
            write (*, *) "ERROR: Can't specify pressure and volume in Flash"
            return
         else if (present(p_spec)) then
            spec = "TP"
            p = p_spec
         else if (present(v_spec)) then
            spec = "TV"
            v = v_spec
         end if

         if (spec == 'TV') then
            Vx = 0.0
            if (.not. present(k0)) then
               ! the EoS one-phase pressure will be used to estimate Wilson K factors
               call model%pressure(z, v_spec, t, p=p)
               if (P < 0) P = 1.0
            end if
         end if

         if (present(K0)) then
            K = K0
         else
            K = k_wilson(model, t, p)
         end if

       class is (GeModel)
         if (present(K0)) then
            K = K0
         else
            error stop "Flash: GeModel requires K0 to initialize"
         end if
      end select


      lnK = log(K)

      ! ========================================================================
      ! Solve with successive substitutions
      ! ------------------------------------------------------------------------
      dK = 1.0
      its = 0
      beta = beta0
      do while (maxval(abs(dK)) > 1.e-6_pr)
         its = its + 1

         call solve_rr(z, K, beta, bmin, bmax)

         y = z * K / (1 + beta*(K - 1._pr))
         x = y/K

         ! Calculate fugacities for each kind of specification

         select type (model)
          class is (GeModel)
            if (present(v_spec) .or. present(p_spec)) then
               write(error_unit, *) "Flash: GeModel can only spec T"
               return
            end if
            call model%ln_activity_coefficient(y, T, lngamma=lnfug_y)
            call model%ln_activity_coefficient(x, T, lngamma=lnfug_x)
          class is (ArModel)
            select case (spec)
             case("TV")
               ! find Vy,Vx (vV and vL) from V balance and P equality equations
               call pressure_equality_V_beta_xy(model, T, V, beta, x, y, Vx, Vy, P)
               call model%lnphi_pt(y, P, T, V=Vy, root_type="stable", lnPhi=lnfug_y)
               call model%lnphi_pt(x, P, T, V=Vx, root_type="liquid", lnPhi=lnfug_x)
             case("TP")
               call model%lnphi_pt(y, P, T, V=Vy, root_type="stable", lnPhi=lnfug_y)
               call model%lnphi_pt(x, P, T, V=Vx, root_type="liquid", lnPhi=lnfug_x)
            end select
         end select

         dKold = dK
         lnKold = lnK

         lnK = lnfug_x - lnfug_y
         dK = lnK - lnKold

         if (its > OSCILLATION_ITERS .and. dot_product(dK, dKold) < 0) then
            ! The last two steps have opposite directions: the iteration
            ! oscillates around the solution, which is closer to the average.
            lnK = (lnK + lnKold)/2
         end if

         K = exp(lnK)

         if (its > 500) then
            p = -1
            exit
         end if
      end do

      ! ========================================================================
      ! Format results
      ! ------------------------------------------------------------------------
      if (spec == 'TP') V = beta*Vy + (1 - beta)*Vx

      if (maxval(K) < 1.001_pr .and. minval(K) > 0.999_pr .or. P < 0) then ! trivial solution
         flash%kind = "failed"
         P = -1.0
         flash%x = x/x
         flash%y = y/y
         if (present(iters)) iters = its
         flash%iters = its
         flash%P = P
         flash%T = T
         flash%beta = -1.0
         return
      end if

      flash%kind = "split"
      if (present(iters)) iters = its
      flash%iters = its
      flash%P = P
      flash%T = T

      flash%x = x
      flash%y = y
      flash%Vx = Vx
      flash%Vy = Vy
      flash%beta = beta
   end function flash_no_beta_limits
end module yaeos__equilibria_flash
