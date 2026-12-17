module yaeos__models_ar_cubic_quadratic_mixing
   !! # Quadratic cubic-EOS mixing rules
   !! Binary quadratic mixing rules for the attractive and repulsive parameters.
   !!
   !! # Description
   !! Exports `QMR` with constant binary interactions and `QMRTD` with
   !! temperature-dependent attractive interactions. `QMR` uses the classic
   !! pair combining rules and can be configured with component-pair matrices.
   !!
   !! # Examples
   !! ```fortran
   !! rule = QMR(k=kij, l=lij)
   !! call model%set_mixrule(rule)
   !! ```
   use yaeos__constants, only: pr, solving_volume
   use yaeos__substance, only: substances
   use yaeos__models_ar_genericcubic, only: CubicMixRule
   use yaeos__models_ar_cubic_mixing_base, only: bmix_qmr
   implicit none

   type, extends(CubicMixRule) :: QMR
      !! # QMR
      !! Classic quadratic (van der Waals one-fluid) mixing rule.
      !!
      !! # Description
      !! QMR depends on binary interaction parameters, on a Cubic EoS
      !! the mixture is obtained by the combination of an attractive and
      !! repulsive parameter matrices.
      !!
      !! By default the attractive parameter matrix is calculated with:
      !! \[a_{ij} = \sqrt{a_i a_j}(1 - k_{ij})\]
      !! generating the \(a_{ij}\) matrix, but this procedure can be overridden
      !! in an extended type by rebinding the `aij` type-bound procedure.
      !!
      !! # Examples
      !! ```fortran
      !! rule = QMR(k=kij, l=lij)
      !! call model%set_mixrule(rule)
      !! ```
      real(pr), allocatable :: k(:, :) !! Attractive Binary Interaction parameter matrix
      real(pr), allocatable :: l(:, :) !! Repulsive Binary Interaction parameter matrix
   contains
      procedure :: aij => kij_constant !! Default attractive parameter combining rule
      procedure :: Dmix !! Attractive parameter mixing rule
      procedure :: Bmix !! Repulsive parameter mixing rule
      procedure :: D1mix => RKPR_D1mix
   end type QMR

   type, extends(QMR) :: QMRTD
      !! # QMRTD
      !! Quadratic mixing rule with temperature-dependent binary interactions.
      !!
      !! # Description
      !! Extends QMR by evaluating its attractive binary interaction parameter
      !! as \(k_{ij}(T) = k_{ij} + k^0_{ij}\exp(-T/T^{ref}_{ij})\), where the
      !! inherited `k` is the high-temperature limit.
      !!
      !! # Examples
      !! ```fortran
      !! rule = QMRTD(k=k_inf, k0=k0, Tref=Tref, l=l)
      !! ```
      real(pr), allocatable :: k0(:, :) !! Temperature-dependent interaction amplitudes.
      real(pr), allocatable :: Tref(:, :) !! Pair-specific reference temperatures [K].
   contains
      procedure :: aij => kij_exp_tdep
   end type QMRTD

   abstract interface
      subroutine get_aij(self, T, ai, daidt, daidt2, aij, daijdt, daijdt2)
         !! Combining rule for the attractive parameter.
         !!
         !! From previously calculated attractive parameters calculate the
         !! \(a_{ij}\) matrix and its corresponding derivatives.
         import pr, QMR
         class(QMR), intent(in) :: self !! Mixing rule object.
         real(pr), intent(in) :: T !! Temperature [K]
         real(pr), intent(in) :: ai(:) !! Pure-component attractive parameters \(a_i\)
         real(pr), intent(in) :: daidt(:) !! \(da_i/dT\)
         real(pr), intent(in) :: daidt2(:) !! \(d^2a_i/dT^2\)
         real(pr), intent(out) :: aij(:, :) !! \(a_{ij}\) matrix
         real(pr), intent(out) :: daijdt(:, :) !! \(da_{ij}/dT\)
         real(pr), intent(out) :: daijdt2(:, :) !! \(d^2a_{ij}/dT^2\)
      end subroutine get_aij
   end interface

contains

   subroutine Dmix(self, n, V, T, &
         ai, daidt, daidt2, &
         D, &
         dDdV, dDdT, dDdV2, dDdT2, dDi, dDdTV, dDidV, dDidT, dDij &
      )
      !! # Dmix
      !!
      !! # Description
      !! Attractive parameter mixing rule with quadratic mix.
      !!
      !! Takes the all the pure components attractive parameters and their
      !! derivatives with respect to temperature and mix them with the
      !! Van der Waals quadratic mixing rule:
      !!
      !! \[
      !!   D = \sum_i \sum_j n_i n_j a_{ij} = n^2 a_{mix}
      !! \]
      !!
      !! Inside the routine the \(a_{ij}\) matrix is calculated using the
      !! procedure contained in the `QMR` object, this procedures defaults
      !! to the common combining rule: \(a_{ij} = \sqrt{a_i a_j} (1 - k_{ij}) \)
      !!
      !! The combining rule can be replaced by extending `QMR` and rebinding
      !! `aij` to a procedure that respects the interface [[get_aij(interface)]]:
      !!
      !! ```fortran
      !! type, extends(QMR) :: MyQMR
      !! contains
      !!    procedure :: aij => my_aij
      !! end type MyQMR
      !! ```
      !!
      !! This rule is volume independent; the volume-derivative outputs are not
      !! assigned here (`GenericCubic_Ar` zeroes them beforehand).
      class(QMR), intent(in) :: self !! Mixing rule object.
      real(pr), intent(in) :: V !! Volume [L] (unused)
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: n(:) !! Moles vector [mol]
      real(pr), intent(in) :: ai(:) !! Pure components attractive parameters \(a_i\)
      real(pr), intent(in) :: daidt(:) !! \(\frac{da_i}{dT}\)
      real(pr), intent(in) :: daidt2(:) !! \(\frac{d^2a_i}{dT^2}\)

      real(pr), intent(out) :: D !! Mixture attractive parameter \(n^2a_{mix}\)
      real(pr), intent(out) :: dDdV !! \(\frac{dD}{dV}\) (not assigned)
      real(pr), intent(out) :: dDdT !! \(\frac{dD}{dT}\)
      real(pr), intent(out) :: dDdT2 !! \(\frac{d^2D}{dT^2}\)
      real(pr), intent(out) :: dDdV2 !! \(\frac{d^2D}{dV^2}\)
      real(pr), intent(out) :: dDdTV !! \(\frac{d^2D}{dTV}\)
      real(pr), intent(out) :: dDi(:) !! \(\frac{dD}{dn_i}\)
      real(pr), intent(out) :: dDidV(:) !! \(\frac{d^2D}{dVn_i}\)
      real(pr), intent(out) :: dDidT(:) !! \(\frac{d^2D}{dTn_i}\)
      real(pr), intent(out) :: dDij(:, :) !! \(\frac{d^2D}{dn_{ij}}\)

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      integer :: nc !! Number of components.
      real(pr) :: aux !! Intermediate accumulator.
      real(pr) :: aux2 !! Second intermediate accumulator.
      real(pr) :: aij(size(ai), size(ai))
      real(pr) :: daijdt(size(ai), size(ai))
      real(pr) :: daijdt2(size(ai), size(ai))

      nc = size(ai)

     call self%aij(T, ai, daidt, daidt2, aij, daijdt, daijdt2)

      D = 0
      dDdT = 0
      dDdT2 = 0

      if (solving_volume) then
         D = dot_product(n, matmul(n, aij))
      else
      do i = 1, nc
         aux = 0
         aux2 = 0
         dDi(i) = 0
         dDidT(i) = 0

         do j = 1, nc
            dDi(i) = dDi(i) + 2*n(j)*aij(i, j)

            dDidT(i) = dDidT(i) + 2*n(j)*daijdT(i, j)
            aux2 = aux2 + n(j)*daijdT2(i, j)

            dDij(i, j) = 2*aij(i, j)
            aux = aux + n(j)*aij(i, j)
         end do

         D = D + n(i)*aux

         dDdT = dDdT + n(i)*dDidT(i) * 0.5_pr
         dDdT2 = dDdT2 + n(i)*aux2
      end do
      end if
   end subroutine Dmix

   subroutine Bmix(self, n, bi, B, dBi, dBij)
      !! # Bmix
      !!
      !! # Description
      !! Mixture repulsive parameter.
      !!
      !! Calculate the mixture's repulsive parameter and it's derivatives
      !! with respect to composition:
      !!
      !! \[
      !!    n_T B = \sum_i \sum_j n_i n_j \frac{b_i + b_j}{2} (1 - l_{ij})
      !! \]
      !!
      class(QMR), intent(in) :: self !! Mixing rule object.
      real(pr), intent(in) :: n(:) !! Moles vector.
      real(pr), intent(in) :: bi(:) !! Pure-component covolumes [L/mol]
      real(pr), intent(out) :: B !! Mixture covolume \(B\) [L]
      real(pr), intent(out) :: dBi(:) !! \(\frac{dB}{dn_i}\)
      real(pr), intent(out) :: dBij(:, :) !! \(\frac{d^2B}{dn_{ij}}\)
      call bmix_qmr(n, bi, self%l, b, dbi, dbij)
   end subroutine Bmix

   subroutine RKPR_D1mix(self, n, d1i, D1, dD1i, dD1ij)
      !! # RKPR_D1mix
      !!
      !! # Description
      !! RKPR \(\delta_1\) parameter mixing rule.
      !!
      !! The RKPR EoS doesn't have a constant \(\delta_1\) value for each
      !! component, so a proper mixing rule should be provided. A linear
      !! combination is used.
      !!
      !! \[
      !!     \Delta_1 = \frac{\sum_i^N n_i \delta_{1i}}{\sum_i^N n_i}
      !! \]
      !!
      use yaeos__models_ar_cubic_mixing_base, only: d1mix_rkpr
      class(QMR), intent(in) :: self !! Mixing rule object.
      real(pr), intent(in) :: n(:) !! Component mole amounts [mol]
      real(pr), intent(in) :: d1i(:) !! Pure-component \(\delta_{1i}\) values
      real(pr), intent(out) :: D1 !! Mixture \(\Delta_1\)
      real(pr), intent(out) :: dD1i(:) !! \(\partial \Delta_1/\partial n_i\)
      real(pr), intent(out) :: dD1ij(:, :) !! \(\partial^2 \Delta_1/\partial n_i \partial n_j\)
      call d1mix_rkpr(n, d1i, d1, dd1i, dd1ij)
   end subroutine RKPR_D1mix

   subroutine kij_constant(&
      self, T, a, dadt, dadt2, &
      aij, daijdt, daijdt2 &
      )
      !! # kij_constant
      !!
      !! # Description
      !! Combining rule that uses constant \(k_{ij}\) values.
      !!
      !! \[
      !!  a_{ij} = \sqrt{a_i a_j} (1 - k_{ij})
      !! \]
      !!
      !! While `solving_volume` is set only `aij` is computed; the
      !! derivative arrays are then left undefined.
      class(QMR), intent(in) :: self !! Mixing rule object.
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: a(:) !! Pure components attractive parameters \(a_i\)
      real(pr), intent(in) :: dadt(:) !! \(\frac{da_i}{dT}\)
      real(pr), intent(in) :: dadt2(:) !! \(\frac{d^2a_i}{dT^2}\)
      real(pr), intent(out) :: aij(:, :) !! \(a_{ij}\) Matrix
      real(pr), intent(out) :: daijdt(:, :) !! \(\frac{da_{ij}}{dT}\)
      real(pr), intent(out) :: daijdt2(:, :) !! \(\frac{d^2a_{ij}}{dT^2}\)

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.
      real(pr) :: sqrt_aii_ajj
      real(pr) :: inner_sum
      real(pr) :: h(size(a))
      !! \(a_i'' - a_i'^2/(2a_i)\), shared by every pair with component i.

      if (solving_volume) then
         ! The volume solver only needs a_ij: skip the derivatives.
         do i=1, size(a)
            aij(i, i) = a(i)
            do j=i+1, size(a)
               aij(i, j) = sqrt(a(i) * a(j)) * (1 - self%k(i, j))
               aij(j, i) = aij(i, j)
            end do
         end do
         return
      end if

      h = dadT2 - dadT**2/(2*a)

      do i=1, size(a)
         aij(i, i) = a(i)
         daijdt(i, i) = dadt(i)
         daijdt2(i, i) = dadt2(i)

         do j=i+1, size(a)
            sqrt_aii_ajj = sqrt(a(i) * a(j))

            aij(i, j)    = sqrt_aii_ajj * (1 - self%k(i, j))

            inner_sum = a(i) * dadt(j) + a(j) * dadt(i)
            daijdt(i, j) = 0.5_pr * aij(i, j) * (inner_sum) / (a(i)*a(j))

            daijdt2(i, j) = &
               (1 - self%k(i, j))*(dadT(j)*dadT(i)/sqrt(a(i)*a(j)) &
               + sqrt(a(i)/a(j))*h(j) + sqrt(a(j)/a(i))*h(i))/2

            aij(j, i) = aij(i, j)
            daijdt(j, i) = daijdt(i, j)
            daijdt2(j, i) = daijdt2(i, j)
         end do
      end do
   end subroutine kij_constant

   subroutine kij_exp_tdep(&
      self, T, a, dadt, dadt2, &
      aij, daijdt, daijdt2 &
      )
      !! # kij_exp_tdep
      !!
      !! Combining rule that uses temperature dependent \(k_{ij}\) values.
      !! With the following expression:
      !! \[
      !! k_{ij}(T) = k_{ij}^\infty + k_{ij}^0 \exp\left(\frac{-T}{T^*}\right)
      !!  \]
      !!
      !! \[
      !!  a_{ij} = \sqrt{a_i a_j} (1 - k_{ij})
      !! \]
      !!
      !! The temperature derivatives are evaluated analytically. Pairs with
      !! \(k_{ij}^0 = 0\) use \(k_{ij} = k_{ij}^\infty\) without evaluating
      !! the exponential (so \(T^*_{ij}\) is not used for them). While
      !! `solving_volume` is set only `aij` is computed; the derivative
      !! arrays are then left undefined.
      class(QMRTD), intent(in) :: self !! Mixing rule object.
      real(pr), intent(in) :: T !! Temperature [K]
      real(pr), intent(in) :: a(:) !! Pure components attractive parameters \(a_i\)
      real(pr), intent(in) :: dadt(:) !! \(\frac{da_i}{dT}\)
      real(pr), intent(in) :: dadt2(:) !! \(\frac{d^2a_i}{dT^2}\)
      real(pr), intent(out) :: aij(:, :) !! \(a_{ij}\) Matrix
      real(pr), intent(out) :: daijdt(:, :) !! \(\frac{da_{ij}}{dT}\)
      real(pr), intent(out) :: daijdt2(:, :) !! \(\frac{d^2a_{ij}}{dT^2}\)

      real(pr) :: kij !! \(k_{ij}(T)\).
      real(pr) :: dkij !! \(dk_{ij}/dT\).
      real(pr) :: dkij2 !! \(d^2k_{ij}/dT^2\).
      real(pr) :: expo !! \(k^0_{ij}\exp(-T/T^*_{ij})\).
      real(pr) :: g !! \(\sqrt{a_i a_j}\).
      real(pr) :: dg !! \(d\sqrt{a_i a_j}/dT\).
      real(pr) :: dg2 !! \(d^2\sqrt{a_i a_j}/dT^2\).
      real(pr) :: num !! \(d(a_i a_j)/dT\).

      integer :: i !! Loop index `i`.
      integer :: j !! Loop index `j`.

      if (solving_volume) then
         ! The volume solver only needs a_ij: skip the derivatives.
         do i = 1, size(a)
            aij(i, i) = a(i)
            do j = i + 1, size(a)
               kij = self%k(i, j)
               if (self%k0(i, j) /= 0) &
                  kij = kij + self%k0(i, j)*exp(-T/self%Tref(i, j))
               aij(i, j) = sqrt(a(i)*a(j))*(1 - kij)
               aij(j, i) = aij(i, j)
            end do
         end do
         return
      end if

      do i = 1, size(a)
         aij(i, i) = a(i)
         daijdt(i, i) = dadt(i)
         daijdt2(i, i) = dadt2(i)

         do j = i + 1, size(a)
            kij = self%k(i, j)
            dkij = 0
            dkij2 = 0
            if (self%k0(i, j) /= 0) then
               expo = self%k0(i, j)*exp(-T/self%Tref(i, j))
               kij = kij + expo
               dkij = -expo/self%Tref(i, j)
               dkij2 = expo/self%Tref(i, j)**2
            end if

            g = sqrt(a(i)*a(j))
            num = dadt(i)*a(j) + a(i)*dadt(j)
            dg = num/(2*g)
            dg2 = (dadt2(i)*a(j) + 2*dadt(i)*dadt(j) + a(i)*dadt2(j))/(2*g) &
               - num**2/(4*g**3)

            aij(i, j) = g*(1 - kij)
            daijdt(i, j) = dg*(1 - kij) - g*dkij
            daijdt2(i, j) = dg2*(1 - kij) - 2*dg*dkij - g*dkij2

            aij(j, i) = aij(i, j)
            daijdt(j, i) = daijdt(i, j)
            daijdt2(j, i) = daijdt2(i, j)
         end do
      end do
   end subroutine kij_exp_tdep
end module yaeos__models_ar_cubic_quadratic_mixing
