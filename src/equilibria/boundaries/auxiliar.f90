module yaeos__equilibria_boundaries_auxiliar
   !! # Phase-boundary helper utilities
   !! Composition interpolation and critical-region detection used by envelope solvers.
   !!
   !! # Description
   !! Provides linear feed interpolation, its derivative, the feasible range of
   !! the interpolation parameter, and the near-critical test used by the
   !! multiphase continuation. These are lower-level building blocks used by
   !! phase-envelope routines.
   !!
   !! # Examples
   !! ```fortran
   !! call get_z(alpha, z0, zi, z, dzda)
   !! ```
   use yaeos__constants, only: R, pr
   implicit none

contains
   subroutine get_z(alpha, z_0, z_inj, z, dzda)
      !! # get_z
      !! Interpolate a feed between two limiting compositions.
      !!
      !! # Description
      !! Computes \(z=\alpha z_{inj}+(1-\alpha)z_0\) and, when requested,
      !! \(dz/d\alpha=z_{inj}-z_0\). The caller is responsible for supplying
      !! normalized endpoints when normalized mole fractions are required.
      !!
      !! # Examples
      !! ```fortran
      !! call get_z(alpha, z0, zi, z, dzda)
      !! ```
      real(pr), intent(in)  :: alpha !! Interpolation fraction \(\alpha\).
      real(pr), intent(in) :: z_inj(:) !! Second limiting composition.
      real(pr), intent(in) :: z_0(:) !! First limiting composition.
      real(pr), intent(out) :: z(size(z_0)) !! New composition
      real(pr), optional, intent(out) :: dzda(size(z_0)) !! Derivative wrt \(\alpha\)

      z = z_inj * alpha + (1.0_pr - alpha)*z_0
      if (present(dzda)) dzda = z_inj - z_0
   end subroutine get_z

   subroutine composition_range(z0, zi, alpha_min, alpha_max)
      !! # composition_range
      !! Range of \(\alpha\) that keeps \(z = \alpha z_i + (1-\alpha) z_0\)
      !! within \([0, 1]\) for every component.
      real(pr), intent(in) :: z0(:) !! First mixture composition.
      real(pr), intent(in) :: zi(:) !! Second mixture composition.
      real(pr), intent(out) :: alpha_min !! Lowest feasible \(\alpha\).
      real(pr), intent(out) :: alpha_max !! Highest feasible \(\alpha\).

      real(pr) :: d !! \(z_{i,j} - z_{0,j}\).
      real(pr) :: a_zero !! \(\alpha\) where \(z_j = 0\).
      real(pr) :: a_one !! \(\alpha\) where \(z_j = 1\).
      integer :: j !! Component index.

      alpha_min = -huge(1._pr)
      alpha_max = huge(1._pr)
      do j=1,size(z0)
         d = zi(j) - z0(j)
         if (abs(d) < epsilon(1._pr)) cycle
         a_zero = -z0(j)/d
         a_one = (1 - z0(j))/d
         alpha_min = max(alpha_min, min(a_zero, a_one))
         alpha_max = min(alpha_max, max(a_zero, a_one))
      end do
   end subroutine composition_range

   subroutine near_critical(nc, np, X, near_crit, l, i, j)
      !! # near_critical
      !! Identify whether a multiphase continuation state is near criticality.
      !!
      !! # Description
      !! Inspects logarithmic equilibrium ratios in the packed unknown vector
      !! and returns phase/component indices used by critical-continuation logic.
      integer, intent(in) :: nc !! Number of components
      integer, intent(in) :: np !! Number of main phases
      real(pr), intent(in) :: X(nc*np+np+2) !! Vector of variables
      logical, intent(out) :: near_crit
      !! If the system is near a critical point
      integer, intent(out) :: l !! Index of the near-critical phase
      integer, intent(out) :: i !! Index of the component with the maximum lnK
      integer, intent(out) :: j !! Index of the component with the minimum lnK


      integer :: lb
      integer :: ub

      real(pr) :: cf
      real(pr) :: lnK(nc)

      near_crit = .false.

      do l=1,np
         lb = (l-1)*nc + 1
         ub = l*nc
         lnK = X(lb:ub)

         i = maxloc(lnK, dim=1)
         j = minloc(lnK, dim=1)
         near_crit= (maxval(exp(lnK)))/minval(exp(lnK)) - 1 < 0.2 .or. maxval(abs(lnK)) < 0.06_pr
         near_crit= (maxval(exp(lnK)))/minval(exp(lnK)) - 1 < 0.2 .or. maxval(abs(lnK)) < 0.1
         near_crit = maxval(lnK) - minval(lnK) < 0.5 .and. maxval(abs(lnK)) < 0.1
         if (near_crit) then
            return
         end if
      end do
   end subroutine near_critical
end module yaeos__equilibria_boundaries_auxiliar
