program test_armodel_volume_roots
   !! Regression for the generic `ArModel%volume` solver (models that do not
   !! override it, here a hyperdual PR76 checked against the CubicEoS solver):
   !! - "stable" must return the converged root when the other one fails;
   !! - the vapor initial guess must use the total moles, so volumes scale
   !!   with n.
   !! Also checks that the volumes of the CubicEoS solver scale with n.
   use yaeos, only: pr, ArModel
   use fixtures_models, only: binary_PR76_hd, binary_PR76
   use testing_aux, only: assert, test_title
   implicit none
   class(ArModel), allocatable :: hd
   class(ArModel), allocatable :: cub
   real(pr) :: z(2)
   real(pr) :: V
   real(pr) :: V_ref

   write(*, *) test_title("Generic ArModel volume: stable root and total moles")
   hd = binary_PR76_hd()
   cub = binary_PR76()
   z = [0.3_pr, 0.7_pr]

   ! 200 K, 100 bar: the liquid root exists; the solve from the ideal-gas
   ! guess does not converge. "stable" must still return the liquid root.
   call cub%volume(z, 100.0_pr, 200.0_pr, V_ref, root_type="stable")
   call hd%volume(z, 100.0_pr, 200.0_pr, V, root_type="stable")
   call assert(V > 0.0_pr, "stable root found when only the liquid solve converges")
   call assert(abs(V - V_ref) < 1e-6_pr*V_ref, "stable root equals the CubicEoS stable root")

   ! Vapor root for 5 mol at 200 K and 1 bar: five times the molar volume.
   call cub%volume(z, 1.0_pr, 200.0_pr, V_ref, root_type="vapor")
   call hd%volume(5*z, 1.0_pr, 200.0_pr, V, root_type="vapor")
   call assert(abs(V - 5*V_ref) < 1e-6_pr*5*V_ref, "vapor volume scales with total moles")

   call test_cubic_total_moles()

contains

   subroutine test_cubic_total_moles()
      !! The upper limit of B/V used the total covolume. With less than
      !! ~0.015 mol the liquid root of propane was out of the limits, and the
      !! solver returned a volume that is not a root (negative for 0.005 mol).
      use yaeos, only: PengRobinson76
      class(ArModel), allocatable :: propane
      character(len=6), parameter :: roots(3) = ["liquid", "vapor ", "stable"]
      real(pr), parameter :: T = 311._pr
      real(pr), parameter :: pressures(3) = [5._pr, 13._pr, 25._pr]
      real(pr) :: P
      real(pr) :: Pcalc
      real(pr) :: moles
      real(pr) :: Vn
      real(pr) :: V1
      integer :: i
      integer :: j
      integer :: k

      propane = PengRobinson76([369.83_pr], [42.48_pr], [0.153_pr])

      do i = 1, size(roots)
         do j = 1, size(pressures)
            P = pressures(j)
            call propane%volume([1._pr], P, T, V1, root_type=trim(roots(i)))
            do k = -8, 4
               moles = 10._pr**k/2
               call propane%volume([moles], P, T, Vn, root_type=trim(roots(i)))
               call propane%pressure([moles], Vn, T, P=Pcalc)
               call assert( &
                  abs(Vn/moles - V1) < 1e-8_pr*V1, &
                  "CubicEoS "//trim(roots(i))//" volume scales with total moles")
               if (roots(i) == "stable") call assert( &
                  abs(Pcalc - P) < 1e-6_pr*P, &
                  "CubicEoS stable volume is a root of P(V)")
            end do
         end do
      end do
   end subroutine test_cubic_total_moles
end program test_armodel_volume_roots
