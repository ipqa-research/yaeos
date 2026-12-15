program test_boundaries_auxiliar
   !! Unit tests of the phase-boundary helper routines in
   !! `yaeos__equilibria_boundaries_auxiliar`, driven with synthetic
   !! continuation vectors \(X = [\ln K^1, \dots, \ln K^{np}, \beta, \ln P, \ln T]\)
   !! so that every branch is reached deterministically.
   use yaeos, only: pr
   use yaeos__equilibria_boundaries_auxiliar, only: &
      get_z, composition_range, near_critical
   use testing_aux, only: assert, test_title
   implicit none

   write(*, *) test_title("Phase-boundary auxiliar helpers")

   call test_get_z()
   call test_composition_range()
   call test_near_critical()

contains

   subroutine test_get_z()
      real(pr) :: z0(3)
      real(pr) :: zi(3)
      real(pr) :: z(3)
      real(pr) :: dzda(3)

      z0 = [0.6_pr, 0.3_pr, 0.1_pr]
      zi = [0.0_pr, 0.2_pr, 0.8_pr]

      call get_z(0.25_pr, z0, zi, z, dzda)
      call assert(maxval(abs(z - (0.25_pr*zi + 0.75_pr*z0))) < 1e-15_pr, &
         "get_z: linear interpolation between z0 and z_inj")
      call assert(abs(sum(z) - 1) < 1e-14_pr, "get_z: normalized endpoints give a normalized z")
      call assert(maxval(abs(dzda - (zi - z0))) < 1e-15_pr, "get_z: dz/dalpha = z_inj - z0")

      call get_z(0.0_pr, z0, zi, z)
      call assert(maxval(abs(z - z0)) < 1e-15_pr, "get_z: alpha=0 returns z0 (dzda omitted)")
      call get_z(1.0_pr, z0, zi, z)
      call assert(maxval(abs(z - zi)) < 1e-15_pr, "get_z: alpha=1 returns z_inj")
   end subroutine test_get_z

   subroutine test_composition_range()
      real(pr) :: a_min
      real(pr) :: a_max

      ! Binary between the pure components: alpha in [0, 1]
      call composition_range([0._pr, 1._pr], [1._pr, 0._pr], a_min, a_max)
      call assert(abs(a_min) < 1e-15_pr .and. abs(a_max - 1) < 1e-15_pr, &
         "composition_range: pure-component ends give [0, 1]")

      ! Feeds inside the simplex: the range extends until a z_j hits 0
      call composition_range([0.2_pr, 0.3_pr, 0.5_pr], [0.6_pr, 0.3_pr, 0.1_pr], a_min, a_max)
      call assert(abs(a_min - (-0.5_pr)) < 1e-12_pr, "composition_range: z_1 = 0 at alpha = -0.5")
      call assert(abs(a_max - 1.25_pr) < 1e-12_pr, "composition_range: z_3 = 0 at alpha = 1.25")
   end subroutine test_composition_range

   subroutine test_near_critical()
      integer, parameter :: nc = 3
      integer, parameter :: np = 2
      real(pr) :: X(nc*np + np + 2)
      logical :: near
      integer :: l
      integer :: i
      integer :: j

      X = [1.0_pr, -2.0_pr, 0.5_pr, 0.05_pr, -0.08_pr, 0.02_pr, 0.5_pr, 0.5_pr, log(50._pr), log(300._pr)]
      call near_critical(nc, np, X, near, l, i, j)
      call assert(near, "near_critical: second phase with small lnK is near critical")
      call assert(l == 2, "near_critical: reports the near-critical phase index")
      call assert(i == 1 .and. j == 2, "near_critical: max/min lnK component indices")

      X(4:6) = [0.5_pr, -0.6_pr, 0.2_pr]
      call near_critical(nc, np, X, near, l, i, j)
      call assert(.not. near, "near_critical: far from critical for all phases")
   end subroutine test_near_critical
end program test_boundaries_auxiliar
