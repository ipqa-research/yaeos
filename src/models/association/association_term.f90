module yaeos__models_association
   !! # Association term interface
   !! Define an internal association contribution and its site equations.
   !!
   !! # Description
   !! An [[AssociationTerm]] supplies an extensive Helmholtz contribution,
   !! not a complete equation of state. A concrete extension implements both
   !! `residual_helmholtz` and `equations_system`. The first provides the
   !! energy and its requested derivatives; the second evaluates the
   !! association equations and their derivatives with respect to site fractions.
   !!
   !! The interface does not prescribe whether sites belong to molecules or
   !! groups. Each concrete model defines site ordering, parameters, the
   !! equations, and energy derivatives. No particular association model or
   !! composite EOS is implemented by this module.
   !!
   !! # Examples
   !! See [[association_equations]] for the site-equation contract.
   use yaeos__constants, only: pr
   use yaeos__math_linalg, only: solve_system
   implicit none
   private

   public :: AssociationTerm

   type, abstract :: AssociationTerm
      !! # AssociationTerm
      !! Abstract association contribution, independent of a complete EOS.
      !!
      !! # Description
      !! Implement `residual_helmholtz` and `equations_system` in an extension.
      !! The `solve` method uses the iteration limits and residual tolerance
      !! stored here. Its implementation does not validate the input state or
      !! safeguard Newton steps; callers must inspect `converged`.
      !!
      !! # Examples
      !! The following is a fragment; `term` must already be a constructed
      !! concrete extension:
      !!
      !! ```fortran
      !! call term%residual_helmholtz(n, v, t, Ar=energy)
      !! ```
      !!
      !! The energy interface has no site-fraction argument; a concrete
      !! implementation is responsible for obtaining the fractions it needs.
      integer :: fixed_point_iterations = 50
      !! Maximum fixed-point iterations.
      integer :: newton_iterations = 50
      !! Maximum Newton iterations.
      real(pr) :: tolerance = 1.0e-12_pr
      !! Absolute residual infinity-norm tolerance.
   contains
      procedure(association_helmholtz), deferred :: residual_helmholtz
      procedure(association_equations), deferred :: equations_system
      procedure :: solve => solve_association
   end type AssociationTerm

   abstract interface
      subroutine association_helmholtz(&
         self, n, V, T, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2 &
         )
         !! # association_helmholtz
         !! Evaluate the association energy and requested derivatives.
         !!
         !! # Description
         !! `Ar` is extensive association Helmholtz energy [bar L].
         !! `n` contains component mole amounts, not necessarily
         !! normalized mole fractions. Its signature and optional-output
         !! ordering match `ArModel%residual_helmholtz`.
         !!
         !! # Examples
         !! Fragment for a constructed concrete `term`:
         !!
         !! ```fortran
         !! call term%residual_helmholtz(n, v, t, Ar=Ar, Arn=Arn)
         !! ```
         import :: AssociationTerm, pr
         class(AssociationTerm), intent(in) :: self
         real(pr), intent(in) :: n(:)
         !! Component amounts [mol].
         real(pr), intent(in) :: V
         !! Total volume [L].
         real(pr), intent(in) :: T
         !! Temperature [K].
         real(pr), optional, intent(out) :: Ar
         !! Association energy [bar L].
         real(pr), optional, intent(out) :: ArV
         !! Volume derivative [bar].
         real(pr), optional, intent(out) :: ArT
         !! Temperature derivative [bar L/K].
         real(pr), optional, intent(out) :: ArTV
         !! Temperature-volume derivative [bar/K].
         real(pr), optional, intent(out) :: ArV2
         !! Second volume derivative [bar/L].
         real(pr), optional, intent(out) :: ArT2
         !! Second temperature derivative [bar L/K²].
         real(pr), optional, intent(out) :: Arn(size(n))
         !! Amount gradient [bar L/mol].
         real(pr), optional, intent(out) :: ArVn(size(n))
         !! Volume-amount derivatives [bar/mol].
         real(pr), optional, intent(out) :: ArTn(size(n))
         !! Temperature-amount derivatives [bar L/(K mol)].
         real(pr), optional, intent(out) :: Arn2(size(n), size(n))
         !! Amount Hessian [bar L/mol²].
      end subroutine association_helmholtz

      subroutine association_equations(self, n, V, T, X, DAiBj, g, dgdX)
         !! # association_equations
         !! Evaluate the association equations and their site derivatives.
         !!
         !! # Description
         !! `X` is the input vector of dimensionless unbonded site
         !! fractions, in the concrete model's documented order. At a fixed
         !! state \(n,V,T\), the model defines its association equations in
         !! the form
         !!
         !! \[
         !! X_i = g_i(X;n,V,T)
         !! \]
         !!
         !! `g(i)` evaluates the right-hand side of the physical association
         !! equation at the input fractions. The solver uses that same
         !! expression directly for a fixed-point update.
         !!
         !! `dgdX(i,j)` returns the derivative of the **right-hand side** with
         !! respect to the site fractions, holding \(n\), \(V\), \(T\), and all
         !! other fractions fixed:
         !!
         !! \[
         !! \operatorname{dgdX}_{ij} =
         !! \left(\frac{\partial g_i}{\partial X_j}\right)_{n,V,T,X_{k\ne j}}.
         !! \]
         !!
         !! Both `g` and `dgdX` are optional outputs. A concrete
         !! implementation must calculate each one when present, including
         !! when it is requested without the other. The returned equations and
         !! derivative must describe the same function.
         !!
         !! # Examples
         !! Chapman et al. [1, eq. 22] write the physical association
         !! equation for a mixture directly as
         !!
         !! \[
         !! X_{A_i} =
         !! \frac{1}{1 + N_{\mathrm A}
         !! \displaystyle\sum_j \rho_j
         !! \sum_{B_j} X_{B_j}\Delta_{A_iB_j}}.
         !! \]
         !!
         !! Here \(X_{A_i}\) is the fraction of molecules of component \(i\)
         !! not bonded at site \(A\), \(\rho_j=n_j/V\) is the molar density
         !! of component \(j\), \(N_{\mathrm A}\) is Avogadro's constant,
         !! and \(\Delta_{A_iB_j}\) is the association strength between
         !! sites \(A_i\) and \(B_j\). The sums run over components \(j\)
         !! and their sites \(B_j\). Use compatible units for density and
         !! association strength.
         !!
         !! The right-hand side of this equation is what an implementation
         !! returns in `g` for each site at the supplied `X`. It can be used
         !! directly as a fixed-point update, without a further algebraic
         !! transformation of the equation. At fixed
         !! \(n,V,T\), with \(\Delta\) independent of the site fractions,
         !! the corresponding element of `dgdX` is
         !!
         !! \[
         !! \frac{\partial g_{A_i}}{\partial X_{B_j}}
         !! = -g_{A_i}^{\,2} N_{\mathrm A}\rho_j\Delta_{A_iB_j}.
         !! \]
         !!
         !! The concrete model defines how the site pairs \(A_i\) and \(B_j\)
         !! map to the indices of `X`, `DAiBj`, `g` and `dgdX`. The caller
         !! prepares `DAiBj` for the same state before solving, initializing
         !! the matrix to zero and filling the interactions of the model.
         !! `DAiBj(a,b)` corresponds to the sites represented by `X(a)` and
         !! `X(b)`. Units and any conversion factors follow the concrete
         !! model's association-strength convention.
         !!
         !! Fragment for a constructed concrete `term`; `x` is initialized
         !! in the order defined by that term and `DAiBj` has been prepared:
         !!
         !! ```fortran
         !! call term%equations_system(n, v, t, x, DAiBj, g=next_x)
         !!
         !! call term%equations_system(n, v, t, x, DAiBj, g=next_x, dgdX=dg)
         !! ```
         !!
         !! # References
         !! [1] Chapman, W. G., Gubbins, K. E., Jackson, G., and Radosz, M.
         !! "New Reference Equation of State for Associating Liquids."
         !! Industrial & Engineering Chemistry Research 29 (1990), 1709-1721.
         import :: AssociationTerm, pr
         class(AssociationTerm), intent(in) :: self
         real(pr), intent(in) :: n(:)
         !! Component amounts [mol].
         real(pr), intent(in) :: V
         !! Total volume [L].
         real(pr), intent(in) :: T
         !! Temperature [K].
         real(pr), intent(in) :: X(:)
         !! Unbonded fractions, in model order.
         real(pr), intent(in) :: DAiBj(size(X), size(X))
         !! Prepared association strengths for site pairs, in the order of X.
         real(pr), optional, intent(out) :: g(size(X))
         !! Right-hand side of the association equations at X, dimensionless.
         real(pr), optional, intent(out) :: dgdX(size(X), size(X))
         !! Right-hand-side derivative dg(i)/dX(j), dimensionless.
      end subroutine association_equations
   end interface

contains
   subroutine solve_association(self, n, V, T, X, DAiBj, converged, multiplicity)
      !! # solve_association
      !! Association-system solver.
      !!
      !! # Description
      !! Starting from `X`, perform up to `fixed_point_iterations` updates
      !! using \(X \leftarrow g(X)\), followed by up to `newton_iterations`
      !! Newton steps. Newton solves \(J\Delta X=-F\). Convergence is checked
      !! against the residual evaluated before each update.
      !! `DAiBj` is prepared by the caller for this state and reused unchanged
      !! in every evaluation of the association equations.
      !!
      !! On iteration exhaustion, `converged` remains false, `X` contains
      !! the last iterate and a warning is printed. The residual after the
      !! final update is not evaluated. Neither Newton step damping nor
      !! linear-solver failure reporting is implemented. With both iteration
      !! limits zero, no residual is calculated before the warning.
      !!
      !! # Examples
      !! Fragment for an initialized concrete term, with `DAiBj` prepared
      !! at the same state and `X` initialized in the term's site order:
      !! ```fortran
      !! call term%solve(n, V, T, X, DAiBj, converged)
      !! ```
      use, intrinsic :: iso_fortran_env, only: error_unit
      class(AssociationTerm), intent(in) :: self
      real(pr), intent(in) :: n(:)
      !! Component amounts [mol].
      real(pr), intent(in) :: V
      !! Total volume [L].
      real(pr), intent(in) :: T
      !! Temperature [K].
      real(pr), intent(inout) :: X(:)
      !! Initial guess and final site fractions.
      real(pr), intent(in) :: DAiBj(size(X), size(X))
      !! Association strengths for site pairs in the order of X.
      logical, intent(out) :: converged
      !! Whether the residual tolerance was satisfied.
      integer, optional, intent(in) :: multiplicity(size(X))
      !! Site counts in X order. A zero count must give a zero column of dg/dX.
      !! When absent, Newton factors the full Jacobian.

      integer :: i_fp
      !! Fixed point iteration count
      integer :: i_nt
      !! Newton iteration count
      real(pr) :: g(size(X))
      !! Fixed-point mapping evaluated at X, dimensionless
      real(pr) :: dgdX(size(X), size(X))
      !! Derivative of g respect site fractions
      real(pr) :: res(size(X))
      !! Residual of the system evaluation
      integer, allocatable :: active(:)
      real(pr), allocatable :: step(:)
      integer :: i

      i_fp = 0
      i_nt = 0
      converged = .false.

      ! ========================================================================
      ! Fixed point iterations
      ! ------------------------------------------------------------------------
      do while (i_fp < self%fixed_point_iterations)
         call self%equations_system(n, V, T, X, DAiBj, g)

         res = X - g

         if (maxval(abs(res)) <= self%tolerance) then
            converged = .true.
            return
         end if

         X = g
         i_fp = i_fp + 1
      end do

      ! ========================================================================
      ! Newton iterations
      ! ------------------------------------------------------------------------
      ! Filter by site multiplicity, not mole fraction: a component at
      ! infinite dilution still needs its physical site fractions.
      if (present(multiplicity)) then
         if (any(multiplicity == 0)) active = pack([(i, i=1,size(X))], multiplicity /= 0)
      end if

      ! Newton iterations
      do while (i_nt < self%newton_iterations)
         call self%equations_system(n, V, T, X, DAiBj, g, dgdX)

         res = X - g

         if (maxval(abs(res)) <= self%tolerance) then
            converged = .true.
            return
         end if

         if (allocated(active)) then
            ! The omitted columns of dg/dX are zero. Solve the active rows
            ! of (I - dg/dX) first; the omitted rows then have unit diagonal.
            if (size(active) == 0) then
               X = g
            else
               step = newton_step(dgdX(active, active), res(active))
               ! For an omitted row, X_new = g + (dg/dX_active) * step.
               g = g + matmul(dgdX(:, active), step)
               g(active) = X(active) + step
               X = g
            end if
         else
            X = X + newton_step(dgdX, res)
         end if
         i_nt = i_nt + 1
      end do

      ! ========================================================================
      ! Failed resolution
      ! ------------------------------------------------------------------------
      write(error_unit, *) "WARNING: Bad association solution at ", n, V, T, X, res

   contains
      function newton_step(dg, residual) result(dx)
         real(pr), intent(in) :: dg(:,:)
         real(pr), intent(in) :: residual(:)
         real(pr) :: dx(size(residual))
         real(pr) :: jac(size(residual), size(residual))
         integer :: k

         jac = -dg
         do k = 1, size(residual)
            jac(k,k) = jac(k,k) + 1.0_pr
         end do
         dx = -solve_system(jac, residual)
      end function newton_step
   end subroutine solve_association
end module yaeos__models_association
