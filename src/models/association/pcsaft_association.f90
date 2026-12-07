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
   !! pure parameters.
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
   !! 8 and 9, and section 3 (stationary association derivatives).
   !!
   !! Gross, J., and Sadowski, G., Industrial & Engineering Chemistry Research
   !! 41 (2002), 5510-5515.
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
   function init_pcsaft_association(&
      m, sigma, epsilon_k, sites_a, sites_b, epsilon_assoc, kappa_assoc &
      ) result(model)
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

   subroutine pcsaft_association_equations(self, n, V, T, X, DAiBj, g, dgdX)
      !! # pcsaft_association_equations
      !! Evaluate the association equations and their site-fraction derivatives.
      !!
      !! # Description
      !! The full system has `2*size(n)` entries in `X`, ordered as in
      !! [[pcsaft_association_strength]]. The caller supplies `DAiBj` for the
      !! same state. With equal A and B counts on every component, the reduced
      !! system accepts one fraction per component and the A-B strength block.
      !! For a site \(a\), the implementation evaluates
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
      real(pr) :: unbonded_density(size(X))
      real(pr) :: g_value(size(X))
      integer :: nc
      integer :: i, j

      nc = size(n)

      if (size(X) == nc) then
         ! Equal A and B multiplicities give one shared fraction per component.
         site_density = n * self%sites_a / V
         unbonded_density = site_density * X
         do i = 1, nc
            g_value(i) = 1.0_pr / (1.0_pr + dot_product(unbonded_density, DAiBj(:, i)))
         end do
      else
         site_density(1:nc) = n * self%sites_a / V
         site_density(nc+1:2*nc) = n * self%sites_b / V

         unbonded_density = site_density * X

         ! A sites bond only to B sites and vice versa. The strength matrix is symmetric.
         do i = 1, nc
            g_value(i) = 1.0_pr / (1.0_pr + dot_product(unbonded_density(nc+1:), DAiBj(nc+1:, i)))
            g_value(nc+i) = 1.0_pr / (1.0_pr + dot_product(unbonded_density(:nc), DAiBj(:nc, nc+i)))
         end do
      end if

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
      !! Prepare the strengths, initialize the site fractions to 0.5,
      !! and call the inherited association solver. On
      !! convergence, return
      !!
      !! \[
      !! A^{assoc}=RT\sum_i n_i\sum_{S=A,B}N_{S_i}
      !! \left(\ln X_{S_i}-\tfrac12 X_{S_i}+\tfrac12\right).
      !! \]
      !!
      !! Derivatives use Q at the solved fractions. Second derivatives include
      !! the response of the site fractions from the linearized site equations.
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
      real(pr) :: reduced_energy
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

      if (all(self%sites_a == self%sites_b)) then
         block
            real(pr) :: cross_strength(size(n), size(n))

            cross_strength = DAiBj(:nc, nc+1:)
            call self%solve(n, V, T, X(:nc), cross_strength, converged)
         end block
         X(nc+1:) = X(:nc)
      else
         call self%solve(n, V, T, X, DAiBj, converged)
      end if

      ! ========================================================================
      ! Ar evaluations
      ! ------------------------------------------------------------------------
      if (present(Ar)) then
         reduced_energy = sum(n * ( &
            self%sites_a * (log(X(:nc)) - X(:nc)/2 + 0.5_pr) &
            + self%sites_b * (log(X(nc+1:)) - X(nc+1:)/2 + 0.5_pr)))

         Ar = R*T*reduced_energy
      end if

      if (&
         present(ArV) .or. present(ArT) .or. present(Arn) .or. &
         present(ArV2) .or. present(ArTV) .or. present(ArT2) .or. &
         present(ArVn) .or. present(ArTn) .or. present(Arn2) &
         ) then

         call helmholtz_derivatives(&
            self, n, V, T, X, DAiBj, ArV, ArT, Arn, &
            ArV2, ArTV, ArT2, ArVn, ArTn, Arn2 &
            )
      end if
   end subroutine pcsaft_association_helmholtz

   subroutine helmholtz_derivatives(&
      self, n, V, T, X, delta, ArV, ArT, Arn, ArV2, ArTV, ArT2, ArVn, ArTn, Arn2 &
      )
      !! # helmholtz_derivatives
      !! Evaluate derivatives of the extensive PC-SAFT association Helmholtz
      !! energy (bar L) at equilibrium with respect to total volume, temperature
      !! and component mole amounts.
      !!
      !! # Description
      !! This private routine is called by [[pcsaft_association_helmholtz]] after
      !! solving the site equations. Supply component amounts `n(nc)` in mol,
      !! total `V` in L and `T` in K. The dimensionless vector `X(2*nc)` holds
      !! all A fractions followed by all B fractions, even for a reduced solve.
      !! The symmetric strength matrix `delta(2*nc,2*nc)` is in L/mol and must
      !! correspond to the same state. The derivatives assume positive equilibrium
      !! fractions; this routine does not check convergence.
      !!
      !! At equilibrium \(A^{assoc}=RTQ\) and \(Q_X=0\) [1]. Thus the first
      !! state derivatives can be taken at fixed \(X\). For the A–B pair term
      !! the code evaluates \(-\sum_{l=0}^2 C_l P_l\), where
      !! \(P_l=Z^l/W^{l+1}\), \(Z=V\zeta_2\) and \(W=V(1-\zeta_3)\).
      !! The three `C` entries sum the matching bond coefficients over unbonded
      !! A–B pairs and include the factor \(RT\).
      !!
      !! Second derivatives also require the response of the equilibrium fractions.
      !! For site amount \(N_b\) (component moles times site multiplicity), write
      !! the site residual as \(F_a=1+\sum_b\Delta_{ab}N_b X_b/V-1/X_a=0\).
      !! Differentiation with respect to a state variable \(z\) gives
      !! \(F_X X_z=-F_z\), where \(F_z\) holds \(X\) fixed. The implementation
      !! factors \(F_X\) once per call requiring second derivatives. Volume
      !! curvature and the mixed volume derivatives use \(X_V\); temperature
      !! curvature and `ArTn` use \(X_T\). Only `Arn2` needs one response per
      !! component amount. When A and B multiplicities match on every component,
      !! the solve uses one fraction per component and counts both contributions.
      !!
      !! All outputs are optional. Subscripts indicate partial derivatives with
      !! the remaining state variables held fixed. The scalar units are bar
      !! (`ArV`), bar L/K (`ArT`), bar/L (`ArV2`), bar/K (`ArTV`) and
      !! bar L/K² (`ArT2`). The length-`nc` vectors `Arn`, `ArVn` and `ArTn`
      !! are in bar L/mol, bar/mol and bar L/(K mol), respectively.
      !! `Arn2(i,j)` is the mole-amount Hessian, of shape (nc,nc), in bar L/mol².
      !!
      !! # Examples
      !! Fragment for an initialized term. Both outputs use the same volume response:
      !!
      !! ```fortran
      !! call term%residual_helmholtz(n, V, T, ArV2=ArV2, ArVn=ArVn)
      !! ```
      !!
      !! # References
      !! [1] Ailo Aasen, *PC-SAFT and derivatives up to second order* (2023),
      !! section 3, eqs. 119, 126 and 128–131.
      use yaeos__math_linalg, only: solve_system_columns
      class(PCSAFTAssociation), intent(in) :: self
      real(pr), intent(in) :: n(:), V, T, X(:), delta(:,:)
      real(pr), optional, intent(out) :: ArV, ArT, ArV2, ArTV, ArT2
      real(pr), optional, intent(out) :: Arn(:), ArVn(:), ArTn(:), Arn2(:,:)

      logical :: need_t, need_n, need_response
      logical :: field_v, field_t, field_n, solve_t

      integer :: nc, ns, i, j, iv, it, first_n, last_n, nrhs

      real(pr) :: d(size(n)), dt(size(n)), dtt(size(n)), theta(size(n))
      real(pr) :: diameter_correction(size(n))
      real(pr) :: Z, W, Zt, Wt, Ztt, Wtt
      real(pr) :: Zn(size(n)), Wn(size(n)), Ztn(size(n)), Wtn(size(n))

      ! Contact polynomial and its requested state derivatives.
      real(pr) :: P(0:2), Pz(0:2), Pw(0:2), Pzz(0:2), Pzw(0:2), Pww(0:2)
      real(pr) :: Pt(0:2), Ptt(0:2), Ptv(0:2), Pn(0:2,size(n))

      ! Pair coefficients and their mixture sums at fixed site fractions.
      real(pr) :: h, ht, htt, beta, bond, bond_t, bond_tt, prefactor, boltzmann
      real(pr) :: coeff(0:2), coeff_t(0:2), coeff_tt(0:2)
      real(pr) :: C(0:2), Ct(0:2), Ctt(0:2), Cn(0:2,size(n)), Ctn(0:2,size(n))
      real(pr) :: free_a(size(n)), free_b(size(n)), amount(size(X)), pairs
      real(pr) :: single(size(n))

      ! Bonding field and site responses for the second derivatives.
      real(pr), allocatable :: site_coeff(:,:), site_coeff_t(:,:)
      real(pr), allocatable :: field(:,:), response(:,:), matrix(:,:)
      integer :: offset, copies

      ! Requested derivatives and site responses
      ! ----------------------------------------------------------------
      nc = size(n)
      need_t = present(ArT) .or. present(ArT2) .or. present(ArTV) .or. present(ArTn)
      need_n = present(Arn) .or. present(Arn2) .or. present(ArVn) .or. present(ArTn)

      ! First derivatives use stationarity directly. Only second derivatives
      ! need derivatives of the site bonding field and a linear solve.
      field_v = present(ArV2) .or. present(ArTV) .or. present(ArVn)
      solve_t = present(ArT2) .or. present(ArTn)
      field_t = solve_t .or. present(ArTV)
      field_n = present(Arn2) .or. present(ArVn) .or. present(ArTn)
      need_response = field_v .or. field_t .or. field_n

      ! Packing moments and temperature derivatives
      ! ----------------------------------------------------------------
      ! Packing moments Z = V*zeta2 and W = V*(1-zeta3).
      theta = 3 * self%epsilon_k / T

      diameter_correction = 0.12_pr * self%sigma * exp(-theta)
      d = self%sigma - diameter_correction
      if (need_t) dt = -diameter_correction * theta / T

      Zn = pi / 6 * density_conversion * self%m * d**2
      Wn = -Zn * d

      Z = dot_product(n, Zn)
      W = V + dot_product(n, Wn)

      if (need_t) then
         Ztn = 2 * Zn * dt / d
         Wtn = 3 * Wn * dt / d
         Zt = dot_product(n, Ztn)
         Wt = dot_product(n, Wtn)
      end if

      if (present(ArT2)) then
         dtt = dt * (theta - 2) / T
         Ztt = sum(n * 2 * Zn * (dtt / d + (dt / d)**2))
         Wtt = sum(n * 3 * Wn * (dtt / d + 2 * (dt / d)**2))
      end if

      ! Density factors in the contact function
      ! ----------------------------------------------------------------
      ! The three terms of g_ij/V are proportional to P_l = Z^l/W^(l+1).
      ! Their state derivatives are shared by all component pairs.
      P = [1 / W, Z / W**2, Z**2 / W**3]
      Pw = -[1, 2, 3] * P / W

      if (need_n .or. need_t) Pz = [0.0_pr, 1 / W**2, 2 * Z / W**3]

      if (need_t) Pt = Pz * Zt + Pw * Wt

      if (need_n) then
         do i = 1, nc
            Pn(:, i) = Pz * Zn(i) + Pw * Wn(i)
         end do
      end if

      if (need_response) Pww = -[2, 3, 4] * Pw / W

      if (field_t .or. field_n) Pzw = -[1, 2, 3] * Pz / W

      if (present(ArT2) .or. present(ArTn) .or. present(Arn2)) then
         Pzz = [0.0_pr, 0.0_pr, 2 / W**3]
      end if

      if (present(ArTV)) Ptv = Pzw * Zt + Pww * Wt

      if (present(ArT2)) then
         Ptt = Pzz * Zt**2 + 2 * Pzw * Zt * Wt + Pww * Wt**2 + Pz * Ztt + Pw * Wtt
      end if

      ! Site populations and response workspace
      ! ----------------------------------------------------------------
      ! Count unbonded A--B pairs at fixed X. C contains their three energy
      ! coefficients, so the pair contribution to RT*Q is -dot_product(C,P).
      free_a = self%sites_a * X(:nc)
      free_b = self%sites_b * X(nc + 1:)
      C = 0
      if (need_t) Ct = 0
      if (field_n) Cn = 0
      if (present(ArT2)) Ctt = 0
      if (present(ArTn)) Ctn = 0
      if (present(Arn2)) Arn2 = 0

      if (need_response) then
         ns = size(X)
         if (all(self%sites_a == self%sites_b)) ns = nc
         copies = size(X) / ns
         offset = size(X) - ns

         iv = 1
         it = count([field_v]) + 1

         ! Put the columns to be solved first. For TV the V response suffices;
         ! its T field goes last when no separate T response was requested.
         first_n = 1 + count([field_v, solve_t])
         last_n = first_n - 1 + merge(nc, 0, field_n)
         nrhs = first_n - 1 + merge(nc, 0, present(Arn2))

         allocate(field(ns, count([field_v, field_t]) + merge(nc, 0, field_n)), &
            site_coeff(ns, 0:2))
         if (field_t .and. .not. solve_t) it = size(field, 2)

         field = 0
         site_coeff = 0

         if (field_t) then
            allocate(site_coeff_t(ns, 0:2))
            site_coeff_t = 0
         end if
      end if

      ! Accumulate the A–B pair contributions
      ! ----------------------------------------------------------------
      do j = 1, nc
         if (self%sites_b(j) == 0) cycle
         do i = 1, nc
            if (self%sites_a(i) == 0) cycle

            ! RT*Delta_ij/V = dot_product(coeff,P), with h the reduced diameter.
            h = d(i) * d(j) / (d(i) + d(j))
            ! Recover the bonding prefactor from the strength used by the solver.
            bond = (R * T / V) * delta(i, nc + j) / dot_product([1.0_pr, 3 * h, 2 * h**2], P)
            coeff = bond * [1.0_pr, 3 * h, 2 * h**2]

            pairs = (n(i) * free_a(i)) * (n(j) * free_b(j))
            C = C + pairs * coeff

            if (need_t) then
               ht = ((d(j) - h) * dt(i) + (d(i) - h) * dt(j)) / (d(i) + d(j))

               beta = self%epsilon_assoc_ij(i, j) / T
               prefactor = R * density_conversion * self%sigma_ij(i, j)**3 * self%kappa_assoc_ij(i, j)
               boltzmann = prefactor + bond / T  ! prefactor*exp(beta)
               bond_t = bond / T - beta * boltzmann

               coeff_t = bond_t * [1.0_pr, 3 * h, 2 * h**2] + bond * [0.0_pr, 3 * ht, 4 * h * ht]
               Ct = Ct + pairs * coeff_t
            end if

            if (present(ArT2)) then
               htt = ((d(j) - h) * dtt(i) + (d(i) - h) * dtt(j) &
                  + 2 * (dt(i) * dt(j) - ht * (dt(i) + dt(j)))) / (d(i) + d(j))
               bond_tt = boltzmann * beta**2 / T
               coeff_tt = bond_tt * [1.0_pr, 3 * h, 2 * h**2] &
                  + 2 * bond_t * [0.0_pr, 3 * ht, 4 * h * ht] &
                  + bond * [0.0_pr, 3 * htt, 4 * (ht**2 + h * htt)]
               Ctt = Ctt + pairs * coeff_tt
            end if

            if (field_n) then
               Cn(:, i) = Cn(:, i) + n(j) * free_a(i) * free_b(j) * coeff
               Cn(:, j) = Cn(:, j) + n(i) * free_a(i) * free_b(j) * coeff
            end if

            if (present(ArTn)) then
               Ctn(:, i) = Ctn(:, i) + n(j) * free_a(i) * free_b(j) * coeff_t
               Ctn(:, j) = Ctn(:, j) + n(i) * free_a(i) * free_b(j) * coeff_t
            end if

            if (present(Arn2)) then
               pairs = free_a(i) * free_b(j) * R * T * delta(i, nc + j) / V
               Arn2(i, j) = Arn2(i, j) - pairs
               Arn2(j, i) = Arn2(j, i) - pairs
            end if

            if (.not. need_response) cycle

            site_coeff(i, :) = site_coeff(i, :) + n(j) * free_b(j) * coeff
            if (field_t) site_coeff_t(i, :) = site_coeff_t(i, :) + n(j) * free_b(j) * coeff_t
            if (field_n) then
               field(i, first_n + j - 1) = field(i, first_n + j - 1) + free_b(j) * R * T * delta(i, nc + j) / V
            end if

            ! The reduced system already accounts for the equivalent B sites.
            if (ns == nc) cycle

            site_coeff(nc + j, :) = site_coeff(nc + j, :) + n(i) * free_a(i) * coeff
            if (field_t) site_coeff_t(nc + j, :) = site_coeff_t(nc + j, :) + n(i) * free_a(i) * coeff_t
            if (field_n) then
               field(nc + j, first_n + i - 1) = field(nc + j, first_n + i - 1) + free_a(i) * R * T * delta(i, nc + j) / V
            end if
         end do
      end do

      ! Energy derivatives at fixed site fractions
      ! ----------------------------------------------------------------
      ! Explicit derivatives of RT*Q at fixed X (memo, sections 3.2 and 3.3).
      if (present(ArT) .or. present(ArTn)) then
         single = self%sites_a * (log(X(:nc)) - X(:nc) + 1) + self%sites_b * (log(X(nc + 1:)) - X(nc + 1:) + 1)
      end if
      if (present(ArV)) ArV = -dot_product(C, Pw)
      if (present(ArT)) ArT = R * dot_product(n, single) - dot_product(Ct, P) - dot_product(C, Pt)

      ! At equilibrium the explicit site-count derivatives combine to sum(log X), eq. 126.
      if (present(Arn)) then
         Arn = R * T * (self%sites_a * log(X(:nc)) + self%sites_b * log(X(nc + 1:))) - matmul(C, Pn)
      end if

      if (present(ArV2)) ArV2 = -dot_product(C, Pww)
      if (present(ArTV)) ArTV = -dot_product(Ct, Pw) - dot_product(C, Ptv)
      if (present(ArT2)) ArT2 = -dot_product(Ctt, P) - 2 * dot_product(Ct, Pt) - dot_product(C, Ptt)

      if (present(ArVn)) ArVn = -matmul(Pw, Cn) - dot_product(C, Pzw) * Zn - dot_product(C, Pww) * Wn

      if (present(ArTn)) ArTn = R * single - matmul(P, Ctn) - matmul(Pt, Cn) - matmul(Ct, Pn) &
         - dot_product(C, Pzz * Zt + Pzw * Wt) * Zn - dot_product(C, Pzw * Zt + Pww * Wt) * Wn &
         - dot_product(C, Pz) * Ztn - dot_product(C, Pw) * Wtn

      if (present(Arn2)) then
         do j = 1, nc
            Arn2(:, j) = Arn2(:, j) - matmul(Pn(:, j), Cn) - matmul(Cn(:, j), Pn) &
               - dot_product(C, Pzz * Zn(j) + Pzw * Wn(j)) * Zn - dot_product(C, Pzw * Zn(j) + Pww * Wn(j)) * Wn
         end do
      end if

      if (.not. need_response) return

      ! Equilibrium response of the site fractions
      ! ----------------------------------------------------------------
      ! Implicit contribution Q_yX*dX/dz. Factor the site equations once,
      ! solving only for dX/dV, dX/dT or dX/dn needed by the requested outputs.
      if (field_v) field(:, iv) = matmul(site_coeff, Pw)
      if (field_t) then
         field(:, it) = matmul(site_coeff_t, P) + matmul(site_coeff, Pt) - R * (1 / X(:ns) - 1)
      end if
      if (field_n) field(:, first_n:last_n) = field(:, first_n:last_n) + matmul(site_coeff, Pn)

      amount = [n * self%sites_a, n * self%sites_b]
      allocate(matrix(ns, ns))
      do i = 1, ns
         matrix(:, i) = delta(:ns, offset + i) * amount(i) / V
         matrix(i, i) = matrix(i, i) + 1 / X(i)**2
      end do

      ! matrix = F_X and field(:,z) = RT*F_z. Each column enters the solve
      ! as -F_z and returns as dX/dz at the supplied equilibrium state.
      response = -field(:, :nrhs) / (R * T)
      call solve_system_columns(matrix, response)

      ! Weight each sensitivity by its site amount for the energy contraction.
      ! In the reduced system copies=2 includes both equivalent site types.
      do i = 1, ns
         response(i, :) = copies * amount(i) * response(i, :)
      end do

      if (present(ArV2)) ArV2 = ArV2 - dot_product(response(:, iv), field(:, iv))
      if (present(ArTV)) ArTV = ArTV - dot_product(response(:, iv), field(:, it))
      if (present(ArT2)) ArT2 = ArT2 - dot_product(response(:, it), field(:, it))
      if (present(ArVn)) ArVn = ArVn - matmul(response(:, iv), field(:, first_n:last_n))
      if (present(ArTn)) ArTn = ArTn - matmul(response(:, it), field(:, first_n:last_n))
      if (present(Arn2)) then
         Arn2 = Arn2 - matmul(transpose(field(:, first_n:last_n)), response(:, first_n:last_n))
      end if
   end subroutine helmholtz_derivatives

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
end module yaeos__models_association_pcsaft
