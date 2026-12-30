module yaeos__equilibria_flash_second_order
   !! # Second-order isothermal flash
   !!
   !! ## Description
   !! Two-phase flash at specified temperature and pressure by direct
   !! minimization of the reduced Gibbs energy, following the formulation of
   !! Michelsen (1982).
   !!
   !! The minimization variables are the scaled heavy-phase mole numbers
   !! \(\theta_i = l_i/z_i\), so the light phase is \(v_i = z_i(1-\theta_i)\)
   !! and the admissible region is \(0 < \theta_i < 1\). The Gibbs energy is
   !! minimized with a Newton step based on a modified Cholesky decomposition
   !! (Murray), combined with a line search that first computes the largest
   !! step compatible with the bounds and then backtracks on the Gibbs energy.
   !!
   !! For `ArModel` the heavy phase is always evaluated with the liquid root.
   !! The light phase uses the stable root by default, but it can be forced to
   !! the liquid root with `light_root="liquid"` (useful for liquid-liquid
   !! splits). For `GeModel`, both phases are described by activity
   !! coefficients and the initial split is obtained from stability analysis.
   !!
   !! # Examples
   !! ```fortran
   !! result = flash_second_order(model, z, T, P)
   !! ```
   !!
   !! # References
   !! 1. M. L. Michelsen, "The isothermal flash problem. Part II. Phase-split
   !!    calculation", Fluid Phase Equilibria 9 (1982) 21-40.
   !! 2. W. Murray (ed.), Numerical Methods for Unconstrained Optimization,
   !!    Academic Press (1972).
   use yaeos__constants, only: pr
   use yaeos__models_base, only: BaseModel
   use yaeos__models_ar, only: ArModel
   use yaeos__models_ge, only: GeModel
   use yaeos__equilibria_equilibrium_state, only: EquilibriumState
   use yaeos__equilibria_rachford_rice, only: betato01
   use yaeos__equilibria_auxiliar, only: k_wilson
   use yaeos__equilibria_stability, only: min_tpd
   use yaeos__equilibria_flash_status, only: &
      flash_split, flash_trivial, flash_no_split, flash_not_converged, &
      flash_numerical_error
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   implicit none

   private
   public :: flash_second_order

   real(pr), parameter :: VANISHED_PHASE = 1e-8_pr
   !! Amount of a phase [mol per mol of feed]. When the minimization ends
   !! without a zero gradient and one phase is below this amount, the Gibbs
   !! energy decreases towards a single phase.

contains

   type(EquilibriumState) function flash_second_order( &
      model, z, T, P_spec, k0, light_root, iters, tol, max_iters &
      ) result(flash)
      !! # `flash_second_order`
      !!
      !! ## Description
      !! Find a two-phase split at fixed temperature and pressure by minimizing
      !! the reduced Gibbs energy with a second-order method.
      !!
      !! ## Arguments
      !! - `model`: thermodynamic model (`ArModel` or `GeModel`).
      !! - `z`: global mole fractions.
      !! - `T`: temperature [K].
      !! - `P_spec`: pressure [bar].
      !! - `k0`: optional initial K-factors. If omitted, Wilson factors are
      !!   used for `ArModel` and a stability analysis is used for `GeModel`.
      !! - `light_root`: root used for the light phase with `ArModel`
      !!   (`"stable"` by default, `"liquid"` for a liquid-liquid split).
      !! - `iters`: number of iterations used.
      !! - `tol`: gradient-norm tolerance (default `1e-8`).
      !! - `max_iters`: maximum number of iterations (default `200`).
      !!
      !! ## Result
      !! A failed flash has `kind = "failed"`, `P = -1`, `beta = -1` and NaN
      !! volumes. `status` tells the reason, with the codes of
      !! [[yaeos__equilibria_flash_status]]: `flash_trivial` (both phases are
      !! equal), `flash_no_split` (one phase vanished: the usual result for a
      !! feed with a single phase), `flash_not_converged` (the iterations ran
      !! out, or no step decreases the Gibbs energy) or
      !! `flash_numerical_error` (NaN).
      !!
      class(BaseModel), intent(in) :: model !! Thermodynamic model
      real(pr), intent(in) :: z(:) !! Global mole fractions
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: P_spec !! Pressure [bar]
      real(pr), optional, intent(in) :: k0(:) !! Initial K-factors (y/x)
      character(len=*), optional, intent(in) :: light_root
      !! Root of the light phase for `ArModel` (`"stable"` or `"liquid"`)
      integer, optional, intent(out) :: iters !! Iterations used
      real(pr), optional, intent(in) :: tol !! Convergence tolerance
      integer, optional, intent(in) :: max_iters !! Maximum iterations

      real(pr) :: tolerance
      real(pr) :: grad_norm
      integer :: max_iterations
      integer :: i !! Loop/index variable.
      integer :: iterations

      real(pr) :: theta(size(z))
      real(pr) :: theta_trial(size(z))
      real(pr) :: l(size(z)) !! Heavy-phase mole numbers \(l_i = \theta_i z_i\).
      real(pr) :: v(size(z))
      real(pr) :: x(size(z))
      real(pr) :: y(size(z)) !! Light-phase composition.
      real(pr) :: K(size(z))
      real(pr) :: w(size(z)) !! Reference/trial phase composition.
      real(pr) :: Ltot
      real(pr) :: Vtot
      real(pr) :: beta !! Phase fraction.
      real(pr) :: mintpd

      real(pr) :: Gibbs
      real(pr) :: g_l(size(z))
      real(pr) :: H_l(size(z), size(z))
      real(pr) :: g(size(z))
      real(pr) :: H(size(z), size(z))
      real(pr) :: step(size(z))
      real(pr) :: alpha
      real(pr) :: alpha_max
      real(pr) :: G_trial
      real(pr) :: tolG
      logical :: accepted
      logical :: evaluated
      integer :: j !! Loop/index variable.

      character(len=:), allocatable :: light_root_type

      tolerance = 1e-8_pr
      if (present(tol)) tolerance = tol
      max_iterations = 200
      if (present(max_iters)) max_iterations = max_iters
      light_root_type = "stable"
      if (present(light_root)) light_root_type = trim(light_root)

      ! ========================================================================
      ! Initialization
      ! ------------------------------------------------------------------------
      if (present(k0)) then
         K = k0
      else
         select type (model)
          class is (ArModel)
            K = k_wilson(model, T, P_spec)
          class is (GeModel)
            ! A stability analysis provides the composition of the incipient
            ! phase. It is the natural initial estimate when no vapour-like
            ! root exists in the model.
            call min_tpd(model, z, P_spec, T, mintpd, w)
            where (z /= 0._pr)
               K = w/z
            elsewhere
               K = 0._pr
            end where
         end select
      end if

      ! A null K-factor would put all of a component in a single phase and make
      ! the composition logarithms undefined. A tiny positive value keeps the
      ! initialization inside the admissible region.
      where (z /= 0._pr)
         K = max(K, 1e-30_pr)
      elsewhere
         ! Neutral ratio for absent species in the Rachford-Rice initialization.
         K = 1._pr
      end where

      ! Make sure that the K-factors are usable for a two-phase initialization.
      call betato01(z, K)

      ! Start from a balanced split. The equilibrium phase fraction is usually
      ! far from zero, and using a balanced initial amount avoids starting the
      ! minimization with one of the phases almost absent.
      beta = 0.5_pr
      l = z*(1 - beta)/(1 + beta*(K - 1))
      where (z /= 0._pr)
         theta = l/z
      elsewhere
         theta = 0.5_pr
      end where

      ! ========================================================================
      ! Gibbs energy minimization
      ! ------------------------------------------------------------------------
      ! The minimization is carried out in the scaled variables
      ! \f$\theta_i = l_i/z_i\f$, so the admissible region is simply
      ! \f$0 < \theta_i < 1\f$.
      iterations = 0
      evaluated = .false.
      do while (iterations < max_iterations)
         ! Reuse the evaluation of an accepted line-search trial when
         ! possible: it already corresponds to the current `theta`.
         if (.not. evaluated) then
            l = z*theta
            call evaluate_gibbs( &
               model, z, l, T, P_spec, light_root_type, Gibbs, g_l, H_l &
               )
         end if

         ! Chain rule: g_theta = Z g_l, H_theta = Z H_l Z.
         g = z*g_l
         do j = 1, size(z)
            H(:, j) = z*H_l(:, j)*z(j)
         end do

         grad_norm = maxval(abs(g))
         if (grad_norm < tolerance) exit

         iterations = iterations + 1

         ! Modified Cholesky: H + E is positive definite, so `step` is a
         ! descent direction for the Gibbs energy.
         call solve_modified_cholesky(H, -g, step)

         ! Largest step that keeps 0 < theta < 1 in every component.
         alpha_max = huge(1.0_pr)
         do j = 1, size(z)
            if (step(j) > 0.0_pr) then
               alpha_max = min(alpha_max, (1.0_pr - theta(j))/step(j))
            else if (step(j) < 0.0_pr) then
               alpha_max = min(alpha_max, -theta(j)/step(j))
            end if
         end do
         if (alpha_max < huge(1.0_pr)) alpha_max = 0.99_pr*alpha_max

         ! Backtracking line search on the Gibbs energy. The acceptance allows
         ! an increase of `tolG`, which absorbs the evaluation noise of the EoS
         ! volume solver (~1e-12 for cubic models). Without this margin the
         ! line search rejects the full Newton step at the noise floor and the
         ! iteration stalls while the gradient is still around 1e-8.
         tolG = 1.0e4_pr*epsilon(1.0_pr)*max(1.0_pr, abs(Gibbs))
         alpha = min(1.0_pr, alpha_max)
         G_trial = Gibbs
         accepted = .false.
         do i = 1, 60
            theta_trial = theta + alpha*step
            if (all(theta_trial > 0 .and. theta_trial < 1)) then
               l = z*theta_trial
               call evaluate_gibbs( &
                  model, z, l, T, P_spec, light_root_type, &
                  G_trial, g_l, H_l &
                  )
               if (G_trial <= Gibbs + tolG) then
                  accepted = .true.
                  exit
               end if
            end if
            alpha = 0.5_pr*alpha
            if (alpha < 1e-16_pr) exit
         end do

         if (.not. accepted) then
            ! The cached arrays no longer correspond to `theta`.
            evaluated = .false.
            exit
         end if
         theta = theta_trial
         Gibbs = G_trial
         evaluated = .true.
      end do

      ! ========================================================================
      ! Format results
      ! ------------------------------------------------------------------------
      ! The convergence test must use the gradient of the phase split that is
      ! actually returned. Only re-evaluate when the cached values are stale.
      if (.not. evaluated) then
         l = z*theta
         call evaluate_gibbs( &
            model, z, l, T, P_spec, light_root_type, Gibbs, g_l, H_l &
            )
      end if
      g = z*g_l

      v = z - l
      Ltot = sum(l)
      Vtot = sum(v)
      x = l/Ltot
      y = v/Vtot

      ! A small gradient and two different phases are required. This rejects
      ! non-converged calculations and the trivial solution x = y.
      ! The failed state is formatted exactly as in `flash`.
      if (any(isnan(g)) .or. isnan(Gibbs)) then
         flash%status = flash_numerical_error
      else if (maxval(abs(g)) > tolerance &
         .and. min(Ltot, Vtot) < VANISHED_PHASE) then
         flash%status = flash_no_split
      else if (maxval(abs(g)) > tolerance) then
         flash%status = flash_not_converged
      else if (maxval(abs(x - y)) < 1e-10_pr) then
         flash%status = flash_trivial
      else
         flash%status = flash_split
      end if

      if (flash%status /= flash_split) then
         flash%kind = "failed"
         flash%P = -1.0_pr
         flash%x = x/x
         flash%y = y/y
         flash%iters = iterations
         flash%T = T
         flash%beta = -1.0_pr
         flash%Vx = ieee_value(1._pr, ieee_quiet_nan)
         flash%Vy = ieee_value(1._pr, ieee_quiet_nan)
         if (present(iters)) iters = iterations
         return
      end if

      flash%kind = "split"
      flash%T = T
      flash%P = P_spec
      flash%x = x
      flash%y = y
      flash%beta = Vtot
      flash%iters = iterations

      select type (model)
       class is (ArModel)
         call model%volume(x, P_spec, T, flash%Vx, root_type="liquid")
         call model%volume(y, P_spec, T, flash%Vy, root_type=light_root_type)
       class is (GeModel)
         flash%Vx = 0.0_pr
         flash%Vy = 0.0_pr
      end select

      if (present(iters)) iters = iterations
   end function flash_second_order

   subroutine evaluate_gibbs(model, z, l, T, P, light_root, Gibbs, g, H)
      !! # evaluate_gibbs
      !!
      !! # Description
      !! Evaluate the reduced Gibbs energy, its gradient and its Hessian with
      !! respect to the heavy-phase mole numbers.
      !!
      class(BaseModel), intent(in) :: model !! Thermodynamic model.
      real(pr), intent(in) :: z(:) !! Global mole numbers (1 mol feed)
      real(pr), intent(in) :: l(:) !! Heavy-phase mole numbers
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: P !! Pressure [bar]
      character(len=*), intent(in) :: light_root !! Volume-root choice for the light phase.
      real(pr), intent(out) :: Gibbs !! \(G/RT\)
      real(pr), intent(out) :: g(:) !! Gradient
      real(pr), intent(out) :: H(:, :) !! Hessian

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      integer :: nc !! Number of components.
      real(pr) :: v(size(z))
      real(pr) :: x(size(z))
      real(pr) :: y(size(z)) !! Light-phase composition.
      real(pr) :: Ltot
      real(pr) :: Vtot
      real(pr) :: lnphi_l(size(z))
      real(pr) :: lnphi_v(size(z))
      real(pr) :: dlnphi_l(size(z), size(z))
      real(pr) :: dlnphi_v(size(z), size(z))

      nc = size(z)
      v = z - l
      Ltot = sum(l)
      Vtot = sum(v)
      x = l/Ltot
      y = v/Vtot

      select type (model)
       class is (ArModel)
         call model%lnphi_pt( &
            l, P, T, root_type="liquid", &
            lnPhi=lnphi_l, dlnPhidn=dlnphi_l &
            )
         call model%lnphi_pt( &
            v, P, T, root_type=light_root, &
            lnPhi=lnphi_v, dlnPhidn=dlnphi_v &
            )
       class is (GeModel)
         call model%ln_activity_coefficient( &
            l, T, lngamma=lnphi_l, dlngammadn=dlnphi_l &
            )
         call model%ln_activity_coefficient( &
            v, T, lngamma=lnphi_v, dlngammadn=dlnphi_v &
            )
      end select

      ! Exclude absent species from the ideal-mixing terms and the Newton step.
      where (z /= 0._pr)
         lnphi_l = log(x) + lnphi_l
         lnphi_v = log(y) + lnphi_v
      elsewhere
         lnphi_l = 0._pr
         lnphi_v = 0._pr
      end where
      Gibbs = sum(l*lnphi_l) + sum(v*lnphi_v)
      g = lnphi_l - lnphi_v

      ! Q + Phi, with Q the ideal-mixing contribution and Phi the fugacity
      ! coefficient derivatives of both phases.
      H = 0._pr
      do j = 1, nc
         if (z(j) == 0._pr) cycle
         do i = 1, nc
            if (z(i) == 0._pr) cycle
            H(i, j) = -1/Ltot - 1/Vtot + dlnphi_l(i, j) + dlnphi_v(i, j)
         end do
         H(j, j) = H(j, j) + 1/l(j) + 1/v(j)
      end do
   end subroutine evaluate_gibbs

   subroutine solve_modified_cholesky(H, b, x)
      !! # solve_modified_cholesky
      !!
      !! # Description
      !! Solve \((H + D)x = b\) with a modified Cholesky factorisation after
      !! Murray (1972), Sec. 4.9, with the choice of \(\beta\) from
      !! Gill and Murray (1974).
      !!
      !! The matrix is factorised by columns as \(H + D = \bar{L}\bar{L}^T\),
      !! where \(D\) is a non-negative diagonal matrix and the off-diagonal
      !! elements of \(\bar{L}\) are bounded by \(\beta\)
      !! (Murray 1972, Eqs. 4.9.7-4.9.12). Each pivot is taken in absolute
      !! value and floored at \(\delta = \sqrt{\varepsilon}\); a column whose
      !! largest element exceeds \(\beta\) is rescaled. If \(H\) is
      !! sufficiently positive definite then \(D = 0\) and the step is the pure
      !! Newton step.
      !!
      !! Deviation from Murray (1972): Eq. 4.9.16 gives
      !! \(\beta^2 = \max\{\gamma, \xi/n\}\). Here
      !! \(\beta^2 = \max\{\gamma, \xi/\sqrt{n^2-1}, \varepsilon\}\)
      !! (Gill and Murray 1974), with \(\gamma = \max_i |H_{ii}|\) and
      !! \(\xi = \max_{i \ne j} |H_{ij}|\). With the original choice, an
      !! indefinite matrix such as \(H = [[1,2],[2,1]]\) gives a nearly
      !! singular \(H + D\) and a step of order \(10^{15}\).
      !!
      real(pr), intent(in)  :: H(:, :) !! Hessian
      real(pr), intent(in)  :: b(:) !! Right-hand side
      real(pr), intent(out) :: x(:) !! Variable vector

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      integer :: n
      real(pr) :: gamma
      real(pr) :: xi
      real(pr) :: beta !! Bound \(\beta\) on the elements of the modified factor.
      real(pr) :: delta !! Diagonal floor \(\delta = \sqrt{\varepsilon}\).
      real(pr) :: theta
      real(pr) :: lh
      real(pr) :: Lb(size(H, 1), size(H, 1))
      real(pr) :: lj(size(H, 1))
      real(pr) :: y(size(H, 1)) !! Forward-substitution intermediate \(L y = b\).

      n = size(H, 1)

      ! Ec. 4.9.16
      gamma = 0.0_pr
      xi = 0.0_pr
      do i = 1, n
         gamma = max(gamma, abs(H(i, i)))
         do j = 1, n
            if (j /= i) xi = max(xi, abs(H(i, j)))
         end do
      end do
      beta = sqrt(max(gamma, xi/max(1.0_pr, sqrt(real(n, pr)**2 - 1.0_pr)), &
         epsilon(1.0_pr)))

      delta = sqrt(epsilon(1.0_pr))

      Lb = 0.0_pr
      do i = 1, n
         ! Ec. 4.9.8
         lh = max(delta, sqrt(abs(H(i, i) - sum(Lb(i, 1:i - 1)**2))))

         ! Ec. 4.9.9
         theta = 0.0_pr
         do j = i + 1, n
            lj(j) = (H(j, i) - dot_product(Lb(i, 1:i - 1), Lb(j, 1:i - 1)))/lh
            theta = max(theta, abs(lj(j)))
         end do

         if (theta <= beta) then
            ! Ec. 4.9.10
            Lb(i, i) = lh
            do j = i + 1, n
               Lb(j, i) = lj(j)
            end do
         else
            ! Ec. 4.9.11-12
            Lb(i, i) = theta*lh/beta
            do j = i + 1, n
               Lb(j, i) = beta*lj(j)/theta
            end do
         end if
      end do

      ! Lb y = b
      do i = 1, n
         y(i) = (b(i) - dot_product(Lb(i, 1:i - 1), y(1:i - 1)))/Lb(i, i)
      end do
      ! Lb^T x = y
      do i = n, 1, -1
         x(i) = (y(i) - dot_product(Lb(i + 1:n, i), x(i + 1:n)))/Lb(i, i)
      end do
   end subroutine solve_modified_cholesky
end module yaeos__equilibria_flash_second_order
