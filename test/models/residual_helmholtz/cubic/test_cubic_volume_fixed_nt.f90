program cubic_volume_fixed_nt
   !! `cubic_volume_fixed_nt` test
   !!
   !! # Description
   !! `CubicEoS%volume` evaluates the mixing rule once per call and solves
   !! for the volume with \(B\), \(D\) and \(\delta_1\) fixed. It must give
   !! the same volume as the Michelsen solver driven by the full model
   !! (`volume_michelsen(model, ...)`, which re-evaluates the mixing rule at
   !! every iteration), for every root type, over a wide T, P grid and for
   !! each kind of mixing rule: QMR (PR76, PR78, SRK, 12 and 16 component
   !! fluids), QMRTD, RKPR (composition-dependent \(\delta_1\)), MHV and HV
   !! with NRTL, CMR, and sDDLC (whose \(D\) depends on volume, so it keeps
   !! the old path).
   use yaeos, only: pr, CubicEoS, QMRTD, CMR, sDDLC, RKPR, PengRobinson78
   use yaeos__models_solvers, only: volume_michelsen
   use yaeos__extra_fluids, only: FixtureFluid, oil_b71
   use fixtures_models, only: binary_PR76, binary_PR78, binary_SRK, &
      binary_RKPR, binary_NRTL_SRK, binary_NRTL_SRK_HV, multicomponent_PR, &
      asphaltenes_srk
   use testing_aux, only: assert, test_title
   implicit none

   real(pr), parameter :: rel_tol = 1e-10_pr
   !! Same algorithm and the same function values up to round-off; the
   !! Newton iteration on the volume stops at |dzeta| < 1e-12.
   integer, parameter :: max_flips = 0
   !! "stable" roots chosen differently by the two paths (they compare
   !! Gibbs energies of both roots, equal at a phase boundary only).
   real(pr), parameter :: temperatures(*) = &
      [150._pr, 200._pr, 250._pr, 300._pr, 350._pr, 400._pr, 450._pr, &
      500._pr, 600._pr, 700._pr, 800._pr, 900._pr] !! [K]
   real(pr), parameter :: pressures(*) = &
      [0.01_pr, 0.1_pr, 1._pr, 5._pr, 20._pr, 50._pr, 100._pr, 200._pr, &
      500._pr, 1000._pr] !! [bar]
   character(len=6), parameter :: roots(3) = ["liquid", "vapor ", "stable"]

   type(CubicEoS) :: model
   type(FixtureFluid) :: fluid
   real(pr), allocatable :: z(:), zi(:)
   real(pr) :: z12(12), zi12(12), z16(16), zi16(16)

   write(*, *) test_title("CUBIC EOS VOLUME WITH FIXED MIXTURE PARAMETERS")

   call check("PR76 binary", binary_PR76(), [0.3_pr, 0.7_pr])
   call check("PR78 binary", binary_PR78(), [0.3_pr, 0.7_pr])
   call check("SRK binary", binary_SRK(), [0.3_pr, 0.7_pr])
   call check("RKPR binary", binary_RKPR(), [0.3_pr, 0.7_pr])
   call check("SRK + MHV-NRTL", binary_NRTL_SRK(), [0.3_pr, 0.7_pr])
   call check("SRK + HV-NRTL", binary_NRTL_SRK_HV(), [0.3_pr, 0.7_pr])

   model = multicomponent_PR(z12, zi12)
   call check("PR78 12 components", model, z12)
   model = asphaltenes_srk(z16, zi16)
   call check("SRK 16 components (asphaltenes)", model, z16)

   fluid = oil_b71()
   select type (m => fluid%ar_model)
    type is (CubicEoS)
      call check("PR78 + QMR oil B71", m, fluid%z0)
   end select

   model = binary_PR78()
   call model%set_mixrule(QMRTD(&
      k=reshape([0._pr, 0.1_pr, 0.1_pr, 0._pr], [2, 2]), &
      k0=reshape([0._pr, 0.3_pr, 0.3_pr, 0._pr], [2, 2]), &
      Tref=reshape([0._pr, 300._pr, 300._pr, 0._pr], [2, 2]), &
      l=reshape([0._pr, 0.02_pr, 0.02_pr, 0._pr], [2, 2])))
   call check("PR78 + QMRTD", model, [0.3_pr, 0.7_pr])

   call check_cmr()
   call check_sddlc()

contains

   subroutine check(name, eos, n)
      !! Compare both paths on the grid; assert relative agreement.
      character(len=*), intent(in) :: name !! Label.
      type(CubicEoS), intent(in) :: eos !! Model.
      real(pr), intent(in) :: n(:) !! Mole amounts [mol].

      real(pr) :: V_new, V_old, err, worst
      integer :: i, j, k, flips

      worst = 0
      flips = 0
      do i = 1, size(temperatures)
         do j = 1, size(pressures)
            do k = 1, size(roots)
               call eos%volume(n, pressures(j), temperatures(i), V_new, &
                  trim(roots(k)))
               call volume_michelsen(eos, n, pressures(j), temperatures(i), &
                  V_old, trim(roots(k)))
               err = abs(V_new - V_old)/abs(V_old)
               if (err > rel_tol .and. roots(k) == "stable") then
                  flips = flips + 1
                  print *, "  stable root differs at T, P =", &
                     temperatures(i), pressures(j), V_new, V_old
               else
                  worst = max(worst, err)
               end if
            end do
         end do
      end do
      print "(3x, A, ': max relative |dV| =', ES10.2, ', stable flips =', I3)", &
         name, worst, flips
      call assert(worst < rel_tol, name//": same volumes")
      call assert(flips <= max_flips, name//": same stable roots")
   end subroutine check

   subroutine check_cmr()
      !! Cubic mixing rule on a ternary PR78.
      integer, parameter :: nc = 3
      real(pr) :: lij(nc, nc, nc)
      type(CubicEoS) :: eos
      lij = 0
      lij(1, 1, 2) = 0.1_pr; lij(1, 2, 1) = 0.1_pr; lij(2, 1, 1) = 0.1_pr
      lij(1, 2, 3) = 0.3_pr; lij(2, 1, 3) = 0.3_pr; lij(3, 2, 1) = 0.3_pr
      lij(1, 3, 2) = 0.3_pr; lij(2, 3, 1) = 0.3_pr; lij(3, 1, 2) = 0.3_pr
      eos = PengRobinson78(&
         [190.564_pr, 304.1282_pr, 768.0_pr], &
         [45.992_pr, 73.773_pr, 10.7_pr], &
         [0.01142_pr, 0.22394_pr, 0.8805_pr])
      call eos%set_mixrule(CMR(k=0*lij, l=lij))
      call check("PR78 + CMR ternary", eos, [0.2_pr, 0.4_pr, 0.4_pr])
   end subroutine check_cmr

   subroutine check_sddlc()
      !! sDDLC: D depends on volume, the old path is kept.
      integer, parameter :: nc = 2
      real(pr) :: kij(nc, nc), Tstar(nc, nc)
      type(CubicEoS) :: eos
      kij = 0
      Tstar = reshape([0._pr, 190._pr, 190._pr, 0._pr], [2, 2])
      eos = RKPR([190.564_pr, 562.05_pr], [45.99_pr, 48.95_pr], &
         [0.0115478_pr, 0.2103_pr], [0.286_pr, 0.268_pr])
      call eos%set_mixrule(sDDLC(q=[1.16_pr, 6.00_pr], k=kij, k0=kij, &
         Tref=Tstar, l=kij))
      call check("RKPR + sDDLC (volume-dependent D)", eos, [0.3_pr, 0.7_pr])
   end subroutine check_sddlc
end program cubic_volume_fixed_nt
