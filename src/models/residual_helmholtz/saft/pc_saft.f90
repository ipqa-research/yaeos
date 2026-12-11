module yaeos__models_ar_saft_pcsaft
   !! PC-SAFT with hard-chain, dispersion and optional A-B association.
   use yaeos__constants, only: pr
   use yaeos__models_ar, only: ArModel
   use yaeos__models_ar_saft_pcsaft_dispersion, only: PCSAFTDispersion, init_pcsaft_dispersion
   use yaeos__models_association_pcsaft, only: PCSAFTAssociation, init_pcsaft_association
   implicit none
   private
   public :: PCSAFT, init_pcsaft

   type, extends(ArModel) :: PCSAFT
      private
      type(PCSAFTDispersion) :: dispersion
      type(PCSAFTAssociation), allocatable :: association
   contains
      procedure :: residual_helmholtz
      procedure :: get_v0
      procedure :: volume
      procedure :: set_kij
   end type PCSAFT
contains
   type(PCSAFT) function init_pcsaft(&
      m, sigma, epsilon_k, kij, sites_a, sites_b, epsilon_assoc, kappa_assoc, &
      fixed_point_iterations, newton_iterations &
      ) result(model)
      !! # init_pcsaft
      !!
      !! # Description
      !! Create a PC-SAFT model.
      !!
      !! Computes the pure-component critical constants and acentric factors
      !! from the PC-SAFT parameters, so that the model can be used with the
      !! standard [[ArModel]] property and phase-equilibrium routines.
      use yaeos__critical_pure_point_solver, only: find_critical_points_all_components
      real(pr), intent(in) :: m(:)
      !! Number of segments
      real(pr), intent(in) :: sigma(:)
      !! Segment diameter [Angstrom]
      real(pr), intent(in) :: epsilon_k(:)
      !! Energy / k_B [K]
      real(pr), intent(in), optional :: kij(:, :)
      !! Binary interaction parameters (optional)

      integer, optional, intent(in) :: sites_a(:)
      !! A sites per molecule.
      integer, optional, intent(in) :: sites_b(:)
      !! B sites per molecule.
      real(pr), optional, intent(in) :: epsilon_assoc(:)
      !! Association energy / k_B [K].
      real(pr), optional, intent(in) :: kappa_assoc(:)
      !! Dimensionless association volume.

      integer, optional, intent(in) :: fixed_point_iterations
      integer, optional, intent(in) :: newton_iterations

      real(pr) :: Vc(size(m))
      real(pr) :: Pc(size(m))
      real(pr) :: Tc(size(m))

      logical :: converged(size(m))
      !! Convergence flags of the pure-component critical-point solver.

      real(pr) :: P_sat_i
      real(pr) :: Vl
      real(pr) :: Vv

      integer :: i !! Loop/index variable.
      integer :: nc !! Number of components.

      logical :: p_sa, p_sb, p_ea, p_ka

      nc = size(m)

      p_sa = present(sites_a)
      p_sb = present(sites_b)
      p_ea = present(epsilon_assoc)
      p_ka = present(kappa_assoc)

      model%dispersion = init_pcsaft_dispersion(m, sigma, epsilon_k, kij)
      if (p_sa .or. p_sb .or. p_ea .or. p_ka) then
         if (.not. (p_sa .and. p_sb .and. p_ea .and. p_ka)) &
            error stop "PC-SAFT association requires all its parameters"

         model%association = init_pcsaft_association(&
            m, sigma, epsilon_k, sites_a, sites_b, epsilon_assoc, kappa_assoc &
            )
         if (present(fixed_point_iterations)) model%association%fixed_point_iterations = fixed_point_iterations
         if (present(newton_iterations)) model%association%newton_iterations = newton_iterations
      end if

      ! ========================================================================
      ! Find critical properties and acentric factor
      ! ------------------------------------------------------------------------
      allocate (model%components%Tc(nc))
      allocate (model%components%Pc(nc))
      allocate (model%components%w(nc))

      call find_critical_points_all_components(model, nc, Vc, Tc, Pc, converged)

      model%components%Pc = Pc
      model%components%Tc = Tc

      do i = 1, nc
         P_sat_i = model%Psat_pure(i, 0.7_pr*Tc(i), Vl=Vl, Vv=Vv)
         model%components%w(i) = (-1.0_pr - log10(P_sat_i/Pc(i)))
      end do
   end function init_pcsaft

   subroutine set_kij(self, i, j, kij)
      !! Set the symmetric binary dispersion interaction parameter.
      class(PCSAFT), intent(inout) :: self
      integer, intent(in) :: i
      integer, intent(in) :: j
      real(pr), intent(in) :: kij

      self%dispersion%kij(i, j) = kij
      self%dispersion%kij(j, i) = kij
   end subroutine set_kij

   function get_v0(self, n, P, T) result(v0)
      class(PCSAFT), intent(in) :: self
      real(pr), intent(in) :: n(:)
      real(pr), intent(in) :: P
      real(pr), intent(in) :: T
      real(pr) :: v0

      v0 = self%dispersion%get_v0(n, P, T)
   end function get_v0

   subroutine volume(eos, n, P, T, V, root_type)
      !! # volume
      !! Find a PC-SAFT volume root at specified pressure and temperature.
      !!
      !! # Description
      !! Delegates to Michelsen's volume algorithm specialized for PC-SAFT.
      !! `root_type` selects the liquid, vapor, or stable root.
      !!
      !! # Examples
      !! ```fortran
      !! call model%volume(n, P, T, V, root_type="liquid")
      !! ```
      !! # References
      !!
      !! - [1] "Thermodynamic Models: Fundamental and Computational Aspects",
      !!  Michael L. Michelsen, Jørgen M. Mollerup.
      !!  Tie-Line Publications, Denmark (2004)
      !! [doi](http://dx.doi.org/10.1016/j.fluid.2005.11.032)
      use yaeos__models_solvers, only: volume_michelsen
      class(PCSAFT), intent(in) :: eos !! PC-SAFT equation-of-state model.
      real(pr), intent(in) :: n(:) !! Component mole amounts [mol].
      real(pr), intent(in) :: P !! Pressure [bar].
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(out) :: V !! Selected total volume [L].
      character(len=*), intent(in) :: root_type !! Root selector: `liquid`, `vapor`, or `stable`.
      call volume_michelsen(eos, n=n, P=P, T=T, V=V, root_type=root_type)
   end subroutine volume

   subroutine residual_helmholtz(&
      self, n, V, T, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2 &
      )
      !! Residual Helmholtz model generic interface
      class(PCSAFT), intent(in) :: self
      !! Model instance.
      real(pr), intent(in) :: n(:)
      !! Component mole amounts [mol].
      real(pr), intent(in) :: V
      !! Total volume [L].
      real(pr), intent(in) :: T
      !! Temperature [K].
      real(pr), optional, intent(out) :: Ar
      !! Residual Helmholtz energy [bar L].
      real(pr), optional, intent(out) :: ArV
      !! \(\partial A^r/\partial V\) [bar].
      real(pr), optional, intent(out) :: ArT
      !! \(\partial A^r/\partial T\) [bar L/K].
      real(pr), optional, intent(out) :: ArT2
      !! \(\partial^2 A^r/\partial T^2\) [bar L/K^2].
      real(pr), optional, intent(out) :: ArTV
      !! \(\partial^2 A^r/\partial T\partial V\) [bar/K].
      real(pr), optional, intent(out) :: ArV2
      !! \(\partial^2 A^r/\partial V^2\) [bar/L].
      real(pr), optional, intent(out) :: Arn(size(n))
      !! \(\partial A^r/\partial n_i\) [bar L/mol].
      real(pr), optional, intent(out) :: ArVn(size(n))
      !! \(\partial^2 A^r/\partial V\partial n_i\) [bar/mol].
      real(pr), optional, intent(out) :: ArTn(size(n))
      !! \(\partial^2 A^r/\partial T\partial n_i\) [bar L/(K mol)].
      real(pr), optional, intent(out) :: Arn2(size(n), size(n))
      !! \(\partial^2 A^r/\partial n_i\partial n_j\) [bar L/mol^2].

      real(pr), allocatable :: assoc_Ar
      real(pr), allocatable :: assoc_ArV
      real(pr), allocatable :: assoc_ArT
      real(pr), allocatable :: assoc_ArTV
      real(pr), allocatable :: assoc_ArV2
      real(pr), allocatable :: assoc_ArT2
      real(pr), allocatable :: assoc_Arn(:)
      real(pr), allocatable :: assoc_ArVn(:)
      real(pr), allocatable :: assoc_ArTn(:)
      real(pr), allocatable :: assoc_Arn2(:,:)

      call self%dispersion%residual_helmholtz(&
         n, V, T, Ar, ArV, ArT, ArTV, ArV2, ArT2, Arn, ArVn, ArTn, Arn2 &
         )

      if (.not. allocated(self%association)) return

      ! Unallocated actuals are absent in the association optional arguments.
      if (present(Ar)) allocate(assoc_Ar)
      if (present(ArV)) allocate(assoc_ArV)
      if (present(ArT)) allocate(assoc_ArT)
      if (present(ArTV)) allocate(assoc_ArTV)
      if (present(ArV2)) allocate(assoc_ArV2)
      if (present(ArT2)) allocate(assoc_ArT2)
      if (present(Arn)) allocate(assoc_Arn(size(n)))
      if (present(ArVn)) allocate(assoc_ArVn(size(n)))
      if (present(ArTn)) allocate(assoc_ArTn(size(n)))
      if (present(Arn2)) allocate(assoc_Arn2(size(n), size(n)))

      call self%association%residual_helmholtz(&
         n, V, T, assoc_Ar, assoc_ArV, assoc_ArT, assoc_ArTV, &
         assoc_ArV2, assoc_ArT2, assoc_Arn, assoc_ArVn, assoc_ArTn, assoc_Arn2)

      if (present(Ar)) Ar = Ar + assoc_Ar
      if (present(ArV)) ArV = ArV + assoc_ArV
      if (present(ArT)) ArT = ArT + assoc_ArT
      if (present(ArTV)) ArTV = ArTV + assoc_ArTV
      if (present(ArV2)) ArV2 = ArV2 + assoc_ArV2
      if (present(ArT2)) ArT2 = ArT2 + assoc_ArT2
      if (present(Arn)) Arn = Arn + assoc_Arn
      if (present(ArVn)) ArVn = ArVn + assoc_ArVn
      if (present(ArTn)) ArTn = ArTn + assoc_ArTn
      if (present(Arn2)) Arn2 = Arn2 + assoc_Arn2
   end subroutine residual_helmholtz
end module yaeos__models_ar_saft_pcsaft
