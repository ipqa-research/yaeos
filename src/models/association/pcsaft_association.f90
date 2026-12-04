module yaeos__models_association_pcsaft
   !! # PC-SAFT association contribution
   !! Association energy for molecules with A and B sites.
   !!
   !! # Description
   !! Each component has equivalent sites of type A and equivalent sites of
   !! type B. Only unlike A-B sites interact. Association energy and volume
   !! parameters are supplied for pure components. Cross parameters use the
   !! arithmetic mean for energy and the geometric mean for volume, with the
   !! standard segment-diameter correction. The constructor stores these
   !! cross parameters for reuse at each state; changing pure parameters
   !! afterwards does not recalculate them. Reconstruct the term after changing
   !! pure parameters. The association strength uses
   !! \(\sigma_{ij}^3\), following the reference implementation in the
   !! `saft` branch. This module does not implement energy derivatives yet:
   !! requesting one returns NaN, so it must not be used as a complete EOS.
   !!
   !! # Examples
   !! Fragment with illustrative pure-component parameters:
   !! ```fortran
   !! term = init_pcsaft_association( &
   !!    [1.0_pr], [3.0_pr], [200.0_pr], [1], [1], [1500.0_pr], [0.03_pr])
   !!
   !! call term%residual_helmholtz([1.0_pr], 5.0_pr, 300.0_pr, Ar=energy)
   !! ```
   !! Import `pr` from `yaeos__constants` and the constructor from this
   !! module; this internal term is not exported by `use yaeos`.
   !!
   !! # References
   !! SINTEF, *PC-SAFT and derivatives up to second order*, equations 2-3, 6,
   !! 8 and 9.
   !!
   !! Gross, J., and Sadowski, G., Industrial & Engineering Chemistry Research
   !! 41 (2002), 5510-5515.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use yaeos__constants, only: pr, R
   use yaeos__models_association, only: AssociationTerm
   implicit none
   private

   public :: PCSAFTAssociation, init_pcsaft_association

   real(pr), parameter :: pi = acos(-1.0_pr)
   real(pr), parameter :: density_conversion = 6.02214076e-4_pr
   !! Converts mol/L and Angstrom cubed to a dimensionless number density.

   type, extends(AssociationTerm) :: PCSAFTAssociation
      !! # PCSAFTAssociation
      !! PC-SAFT association with equivalent A sites and equivalent B sites.
      !!
      !! # Description
      !! Construct the term with [[init_pcsaft_association]]. For `nc`
      !! components, the site-fraction vector has `2*nc` entries: A fractions
      !! in component order followed by B fractions in the same order.
      !! `sites_a` and `sites_b` provide the multiplicities of equivalent
      !! sites; they do not change the vector length.
      !!
      !! This type supplies only an association contribution, not an EOS.
      !! Its Helmholtz derivatives are not implemented.
      !!
      !! # Examples
      !! See the constructor fragment in the module documentation.
      real(pr), allocatable :: m(:)
      !! Segment counts.
      real(pr), allocatable :: sigma(:)
      !! Segment diameters [Angstrom].
      real(pr), allocatable :: sigma_ij(:, :)
      !! Arithmetic-mean segment diameters for component pairs [Angstrom].
      real(pr), allocatable :: epsilon_k(:)
      !! Dispersion energy divided by k [K].
      integer, allocatable :: sites_a(:)
      !! Number of A sites per molecule.
      integer, allocatable :: sites_b(:)
      !! Number of B sites per molecule.
      real(pr), allocatable :: epsilon_assoc(:)
      !! Pure-component A-B association energy divided by k [K].
      real(pr), allocatable :: kappa_assoc(:)
      !! Pure-component dimensionless A-B association volume.
      real(pr), allocatable :: epsilon_assoc_ij(:, :)
      !! Cross A_i-B_j association energy divided by k [K].
      real(pr), allocatable :: kappa_assoc_ij(:, :)
      !! Cross A_i-B_j dimensionless association volume.
   contains
      procedure :: residual_helmholtz => pcsaft_association_helmholtz
      procedure :: equations_system => pcsaft_association_equations
      procedure :: association_strength => pcsaft_association_strength
   end type PCSAFTAssociation

contains
   function init_pcsaft_association(m, sigma, epsilon_k, sites_a, sites_b, epsilon_assoc, kappa_assoc) result(model)
      !! # init_pcsaft_association
      !! Construct an internal association term from pure-component parameters.
      !!
      !! # Description
      !! All input vectors contain one entry per component and must use the
      !! same ordering. `sigma` is in Angstrom, both energy parameters are
      !! divided by Boltzmann's constant and expressed in K, and `kappa_assoc`
      !! is dimensionless. The caller supplies physically valid parameters;
      !! the constructor does not validate lengths or values.
      !!
      !! The stored cross-parameter matrices use
      !!
      !! \[
      !! \epsilon_{ij}^{AB}/k =
      !! \tfrac12(\epsilon_i^{AB}/k+\epsilon_j^{AB}/k),
      !! \qquad \sigma_{ij}=\tfrac12(\sigma_i+\sigma_j),
      !! \]
      !!
      !! \[
      !! \kappa_{ij}^{AB}=\sqrt{\kappa_i^{AB}\kappa_j^{AB}}
      !! \left(\frac{\sqrt{\sigma_i\sigma_j}}{\sigma_{ij}}\right)^3.
      !! \]
      !!
      !! Cross matrices are calculated once. Changing the public pure
      !! parameters later does not update them; reconstruct the term instead.
      !!
      !! # Examples
      !! See the illustrative fragment in the module documentation.
      !!
      !! # References
      !! Gross and Sadowski (2002), equations 2 and 3.
      real(pr), intent(in) :: m(:)
      !! Segment counts.
      real(pr), intent(in) :: sigma(:)
      !! Segment diameters [Angstrom].
      real(pr), intent(in) :: epsilon_k(:)
      !! Dispersion energy divided by k [K].
      integer, intent(in) :: sites_a(:)
      !! Number of A sites per molecule.
      integer, intent(in) :: sites_b(:)
      !! Number of B sites per molecule.
      real(pr), intent(in) :: epsilon_assoc(:)
      !! Pure-component A-B association energy divided by k [K].
      real(pr), intent(in) :: kappa_assoc(:)
      !! Pure-component dimensionless A-B association volume.
      type(PCSAFTAssociation) :: model
      !! Association contribution.

      integer :: i
      integer :: j

      model%m = m
      model%sigma = sigma
      model%epsilon_k = epsilon_k
      model%sites_a = sites_a
      model%sites_b = sites_b
      model%epsilon_assoc = epsilon_assoc
      model%kappa_assoc = kappa_assoc

      allocate(model%epsilon_assoc_ij(size(m), size(m)))
      allocate(model%kappa_assoc_ij(size(m), size(m)))
      allocate(model%sigma_ij(size(m), size(m)))

      do i = 1, size(m)
         do j = 1, size(m)
            ! Epsilon association matrix pre-build
            model%epsilon_assoc_ij(i, j) = &
               (epsilon_assoc(i) + epsilon_assoc(j)) / 2.0_pr

            ! Kappa association matrix pre-build
            model%sigma_ij(i, j) = (sigma(i) + sigma(j)) / 2.0_pr

            model%kappa_assoc_ij(i, j) = &
               sqrt(kappa_assoc(i) * kappa_assoc(j)) &
               * (sqrt(sigma(i) * sigma(j)) / model%sigma_ij(i, j))**3
         end do
      end do
   end function init_pcsaft_association

   subroutine pcsaft_association_strength(self, n, V, T, DAiBj)
      !! # pcsaft_association_strength
      !! Evaluate site-pair association strengths at a given state.
      !!
      !! # Description
      !! The returned matrix has shape `(2*nc,2*nc)` for `nc=size(n)`.
      !! Site indices `1:nc` represent component A sites and `nc+1:2*nc`
      !! represent component B sites. Multiplicities are applied in the
      !! equations, not in this matrix. Same-type blocks are zero; an A-B
      !! entry and its transpose contain the same strength. Pairs involving a
      !! component with neither A nor B sites are also zero.
      !!
      !! The implemented unlike-site strength is
      !!
      !! \[
      !! \Delta_{A_iB_j} =
      !! c\,g_{ij}^{hs}\sigma_{ij}^{3}\kappa_{ij}^{AB}
      !! \left[\exp\left(\frac{\epsilon_{ij}^{AB}/k}{T}\right)-1\right],
      !! \]
      !!
      !! where \(c=6.02214076\times10^{-4}\) converts Angstrom cubed per
      !! molecule to L/mol. The contact value \(g_{ij}^{hs}\) depends on
      !! density, temperature and composition through the hard-sphere
      !! diameters and packing moments. The caller must provide a valid state
      !! and compatible component parameters.
      !!
      !! # Examples
      !! Fragment for an initialized term and arrays sized for `2*size(n)`:
      !! ```fortran
      !! call term%association_strength(n, V, T, DAiBj)
      !! ```
      class(PCSAFTAssociation), intent(in) :: self
      real(pr), intent(in) :: n(:)
      !! Component amounts [mol].
      real(pr), intent(in) :: V
      !! Total volume [L].
      real(pr), intent(in) :: T
      !! Temperature [K].
      real(pr), intent(out) :: DAiBj(2*size(n), 2*size(n))
      !! Association strengths \(\Delta^{A_i B_j}\) [L/mol].

      real(pr) :: diameter(size(n))
      real(pr) :: zeta2
      real(pr) :: zeta3
      real(pr) :: reduced_diameter
      real(pr) :: contact
      real(pr) :: delta
      integer :: nc
      integer :: i
      integer :: j

      nc = size(n)

      diameter = self%sigma * (1.0_pr - 0.12_pr * exp(-3.0_pr * self%epsilon_k / T))

      zeta2 = pi / 6.0_pr * density_conversion * sum(n * self%m * diameter**2) / V
      zeta3 = pi / 6.0_pr * density_conversion * sum(n * self%m * diameter**3) / V

      DAiBj = 0.0_pr

      do i = 1, nc
         do j = 1, nc
            if ((self%sites_a(i) == 0 .and. self%sites_b(i) == 0) .or. &
               (self%sites_a(j) == 0 .and. self%sites_b(j) == 0)) cycle

            reduced_diameter = (&
               diameter(i) * diameter(j) / (diameter(i) + diameter(j)) &
               )

            contact = 1.0_pr / (1.0_pr - zeta3) &
               + 3.0_pr * reduced_diameter * zeta2 / (1.0_pr - zeta3)**2 &
               + 2.0_pr * reduced_diameter**2 * zeta2**2 / (1.0_pr - zeta3)**3

            delta = density_conversion * contact * self%sigma_ij(i, j)**3 &
               * self%kappa_assoc_ij(i, j) &
               * (exp(self%epsilon_assoc_ij(i, j) / T) - 1.0_pr)

            DAiBj(i, nc + j) = delta
            DAiBj(nc + j, i) = delta
         end do
      end do
   end subroutine pcsaft_association_strength

   subroutine pcsaft_association_equations(self, n, V, T, X, DAiBj, g, dgdX)
      !! # pcsaft_association_equations
      !! Evaluate the association equations and their site-fraction derivatives.
      !!
      !! # Description
      !! `X` must have `2*size(n)` entries, ordered as in
      !! [[pcsaft_association_strength]]. The caller supplies `DAiBj` for the
      !! same state. For a site \(a\), the implementation evaluates
      !!
      !! \[
      !! g_a = \left(1+\sum_b \frac{n_{i(b)}}{V}N_b X_b\Delta_{ab}\right)^{-1},
      !! \]
      !!
      !! where \(N_b\) is the number of equivalent sites represented by
      !! entry \(b\). When requested, `dgdX(a,b)` is
      !! \(-g_a^2(n_{i(b)}/V)N_b\Delta_{ab}\), with the state and strengths
      !! held fixed. Either optional output may be requested independently.
      !! `T` is accepted to match the base interface; this procedure uses the
      !! already prepared strengths rather than calculating them again.
      !!
      !! # Examples
      !! Fragment after preparing `DAiBj` for the same state:
      !! ```fortran
      !! call term%equations_system(n, V, T, X, DAiBj, g=g, dgdX=dg)
      !! ```
      class(PCSAFTAssociation), intent(in) :: self
      real(pr), intent(in) :: n(:)
      !! Component amounts [mol].
      real(pr), intent(in) :: V
      !! Total volume [L].
      real(pr), intent(in) :: T
      !! Temperature [K].
      real(pr), intent(in) :: X(:)
      !! A fractions followed by B fractions.
      real(pr), intent(in) :: DAiBj(size(X), size(X))
      !! Association strengths \(\Delta^{A_i B_j}\) [L/mol].
      real(pr), optional, intent(out) :: g(size(X))
      !! Association equations.
      real(pr), optional, intent(out) :: dgdX(size(X), size(X))
      !! Derivatives of g with respect to X.

      real(pr) :: site_density(size(X))
      real(pr) :: g_value(size(X))
      integer :: nc
      integer :: i, j

      nc = size(n)

      site_density(1:nc) = n * self%sites_a / V
      site_density(nc+1:2*nc) = n * self%sites_b / V

      do i = 1, size(X)
         g_value(i) = 1.0_pr / (1.0_pr + sum(site_density * X * DAiBj(i, :)))
      end do

      if (present(g)) g = g_value

      if (present(dgdX)) then
         do j = 1, size(X)
            do i = 1, size(X)
               dgdX(i, j) = -g_value(i)**2 * site_density(j) * DAiBj(i, j)
            end do
         end do
      end if
   end subroutine pcsaft_association_equations

   subroutine pcsaft_association_helmholtz(&
      self, n, V, T, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2 &
      )
      !! # pcsaft_association_helmholtz
      !! Evaluate the extensive PC-SAFT association energy.
      !!
      !! # Description
      !! When `Ar` is present, prepare the strengths, initialize all site
      !! fractions to one, and call the inherited association solver. On
      !! convergence, return
      !!
      !! \[
      !! A^{assoc}=RT\sum_i n_i\sum_{S=A,B}N_{S_i}
      !! \left(\ln X_{S_i}-\tfrac12 X_{S_i}+\tfrac12\right).
      !! \]
      !!
      !! If that solver does not converge, `Ar` is NaN. All requested
      !! derivative outputs are NaN because energy derivatives are not
      !! implemented. If `Ar` is absent, this routine returns without
      !! solving the site equations.
      !!
      !! # Examples
      !! See the illustrative fragment in the module documentation.
      class(PCSAFTAssociation), intent(in) :: self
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

      real(pr) :: X(2*size(n))
      real(pr) :: DAiBj(2*size(n), 2*size(n))
      real(pr) :: nan
      logical :: converged
      integer :: nc

      nc = size(n)

      ! ========================================================================
      ! Call for Delta^{AiBj} and its derivatives
      ! ------------------------------------------------------------------------
      call self%association_strength(n, V, T, DAiBj)

      ! ========================================================================
      ! Solve association site fractions
      ! ------------------------------------------------------------------------
      X = 0.5_pr

      call self%solve(n, V, T, X, DAiBj, converged)

      ! ========================================================================
      ! Ar evaluations
      ! ------------------------------------------------------------------------
      if (present(Ar)) then
         Ar = R * T * sum(n &
            * (self%sites_a * (log(X(1:nc)) - X(1:nc) / 2.0_pr + 0.5_pr) &
            + self%sites_b * (log(X(nc+1:2*nc)) - X(nc+1:2*nc) / 2.0_pr + 0.5_pr)) &
            )
      end if

      ! ========================================================================
      ! Derivatives, step by step, first Ar
      ! ------------------------------------------------------------------------
      nan = ieee_value(0.0_pr, ieee_quiet_nan)

      if (present(ArV)) ArV = nan
      if (present(ArT)) ArT = nan
      if (present(ArTV)) ArTV = nan
      if (present(ArV2)) ArV2 = nan
      if (present(ArT2)) ArT2 = nan
      if (present(Arn)) Arn = nan
      if (present(ArVn)) ArVn = nan
      if (present(ArTn)) ArTn = nan
      if (present(Arn2)) Arn2 = nan
   end subroutine pcsaft_association_helmholtz
end module yaeos__models_association_pcsaft
