program test_flash_status
   !! `status` of the two-phase flashes: every code, in every flash that can
   !! return it, and the other fields of a failed flash.
   use yaeos, only: &
      pr, ArModel, NRTL, PengRobinson76, EquilibriumState, &
      flash, flash_no_beta_limits, flash_second_order, saturation_pressure, &
      flash_not_set, flash_split, flash_trivial, flash_no_split, &
      flash_not_converged, flash_numerical_error, flash_status_name
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use testing_aux, only: assert, test_title
   implicit none
   integer, parameter :: nc = 2
   real(pr), parameter :: z(nc) = [0.4_pr, 0.6_pr]
   real(pr), parameter :: T = 294._pr, P = 60._pr !! Two phases
   real(pr), parameter :: ones(nc) = 1._pr
   class(ArModel), allocatable :: model
   type(NRTL) :: ge
   real(pr) :: nan

   write(*, *) test_title("Status of the flash")

   nan = ieee_value(1._pr, ieee_quiet_nan)
   model = PengRobinson76( & ! Methane + n-butane
      [190.564_pr, 425.12_pr], [45.99_pr, 37.96_pr], &
      [0.0115478_pr, 0.200164_pr])
   ge = immiscible_nrtl()

   call test_names()
   call test_not_set()
   call test_flash()
   call test_flash_volume()
   call test_flash_ge()
   call test_no_beta_limits()
   call test_second_order()

contains

   subroutine test_names()
      call assert(flash_status_name(flash_not_set) == "not_set", "name 0")
      call assert(flash_status_name(flash_split) == "split", "name 1")
      call assert(flash_status_name(flash_trivial) == "trivial", "name 2")
      call assert(flash_status_name(flash_no_split) == "no_split", "name 3")
      call assert( &
         flash_status_name(flash_not_converged) == "not_converged", "name 4")
      call assert( &
         flash_status_name(flash_numerical_error) == "numerical_error", &
         "name 5")
      call assert(flash_status_name(99) == "unknown", "name of other values")
   end subroutine test_names

   subroutine test_not_set()
      type(EquilibriumState) :: state

      call assert(state%status == flash_not_set, "not set: initial value")

      state = saturation_pressure(model, z, T, kind="bubble")
      call assert(state%kind == "bubble", "not set: bubble point")
      call assert(state%status == flash_not_set, "not set: saturation point")

      state = flash(model, z, T, v_spec=1._pr, p_spec=P)
      call assert(state%status == flash_not_set, "not set: two specifications")
   end subroutine test_not_set

   subroutine test_flash()
      type(EquilibriumState) :: fr

      fr = flash(model, z, T, p_spec=P)
      call check_split(fr, "flash")

      ! Vapor
      fr = flash(model, z, 500._pr, p_spec=5._pr)
      call check_failed(fr, flash_trivial, "flash: trivial")

      ! Vapor close to its dew pressure (3.77 bar)
      fr = flash(model, [0.3_pr, 0.7_pr], 300._pr, p_spec=3._pr)
      call check_failed(fr, flash_no_split, "flash: no split")

      ! Close to the critical point, the steps are very short
      fr = flash(model, [0.45_pr, 0.55_pr], 382.4_pr, p_spec=47.8_pr)
      call check_failed(fr, flash_not_converged, "flash: not converged")
      call assert(fr%iters > 500, "flash: iterations of not converged")

      fr = flash(model, z, T, p_spec=P, k0=[nan, 1._pr])
      call assert(fr%status == flash_numerical_error, "flash: NaN")
      call assert(isnan(fr%beta), "flash: NaN beta")
   end subroutine test_flash

   subroutine test_flash_volume()
      type(EquilibriumState) :: fr

      fr = flash(model, z, T, v_spec=0.3_pr)
      call check_split(fr, "flash, volume")

      fr = flash(model, z, 500._pr, v_spec=8._pr)
      call check_failed(fr, flash_trivial, "flash, volume: trivial")

      fr = flash(model, z, T, v_spec=0.3_pr, k0=[nan, 1._pr])
      call assert(fr%status == flash_numerical_error, "flash, volume: NaN")
   end subroutine test_flash_volume

   subroutine test_flash_ge()
      type(EquilibriumState) :: fr

      fr = flash(ge, [0.3_pr, 0.7_pr], 300._pr)
      call check_split(fr, "flash, GE")

      fr = flash( &
         ge, [1e-4_pr, 1 - 1e-4_pr], 300._pr, k0=[50._pr, 0.1_pr])
      call check_failed(fr, flash_trivial, "flash, GE: trivial")

      fr = flash(ge, [0.3_pr, 0.7_pr], nan, k0=[5._pr, 0.1_pr])
      call assert(fr%status == flash_numerical_error, "flash, GE: NaN")
   end subroutine test_flash_ge

   subroutine test_no_beta_limits()
      type(EquilibriumState) :: fr

      fr = flash_no_beta_limits(model, z, T, beta0=0.5_pr, p_spec=P)
      call check_split(fr, "no_beta_limits")

      fr = flash_no_beta_limits( &
         model, z, 500._pr, beta0=0.5_pr, p_spec=5._pr, k0=ones)
      call check_failed(fr, flash_trivial, "no_beta_limits: trivial")

      ! There is no root in 0 < beta < 1, and `kind` does not tell it
      fr = flash_no_beta_limits( &
         model, [0.3_pr, 0.7_pr], 300._pr, beta0=0.5_pr, p_spec=3._pr)
      call assert(fr%kind == "split", "no_beta_limits: no split, kind")
      call assert(fr%status == flash_no_split, "no_beta_limits: no split")

      fr = flash_no_beta_limits( &
         model, z, T, beta0=0.5_pr, p_spec=P, k0=[nan, 1._pr])
      call assert(fr%status == flash_numerical_error, "no_beta_limits: NaN")

      ! The pressure of a GE model was not set, and decided if it failed
      fr = flash_no_beta_limits( &
         ge, [0.3_pr, 0.7_pr], 300._pr, beta0=0.5_pr, k0=[100._pr, 0.01_pr])
      call check_split(fr, "no_beta_limits, GE")
   end subroutine test_no_beta_limits

   subroutine test_second_order()
      type(EquilibriumState) :: fr

      fr = flash_second_order(model, z, T, P)
      call check_split(fr, "second order")

      fr = flash_second_order(model, z, T, P, k0=ones)
      call check_failed(fr, flash_trivial, "second order: trivial")

      ! One phase vanishes
      fr = flash_second_order(model, z, 500._pr, 5._pr)
      call check_failed(fr, flash_no_split, "second order: no split, vapor")
      fr = flash_second_order(model, z, 250._pr, 190._pr)
      call check_failed(fr, flash_no_split, "second order: no split, liquid")

      fr = flash_second_order(model, z, T, P, max_iters=0)
      call check_failed(fr, flash_not_converged, "second order: not converged")

      fr = flash_second_order( &
         ge, [0.3_pr, 0.7_pr], nan, 1._pr, k0=[5._pr, 0.1_pr])
      call check_failed(fr, flash_numerical_error, "second order: NaN")

      fr = flash_second_order(ge, [0.3_pr, 0.7_pr], 300._pr, 1._pr)
      call check_split(fr, "second order, GE")
   end subroutine test_second_order

   subroutine check_split(fr, name)
      type(EquilibriumState), intent(in) :: fr
      character(len=*), intent(in) :: name

      call assert(fr%status == flash_split, name // ": status of a split")
      call assert(fr%kind == "split", name // ": kind of a split")
      call assert(fr%beta > 0 .and. fr%beta < 1, name // ": beta of a split")
   end subroutine check_split

   subroutine check_failed(fr, status, name)
      type(EquilibriumState), intent(in) :: fr
      integer, intent(in) :: status !! Expected status
      character(len=*), intent(in) :: name

      call assert(fr%status == status, name // ", status")
      call assert(fr%kind == "failed", name // ", kind")
      call assert(fr%P == -1, name // ", P = -1")
      call assert(fr%beta == -1, name // ", beta = -1")
      call assert(isnan(fr%Vx) .and. isnan(fr%Vy), name // ", NaN volumes")
   end subroutine check_failed

   function immiscible_nrtl() result(nrtl_model)
      type(NRTL) :: nrtl_model
      real(pr) :: a(nc, nc), b(nc, nc), c(nc, nc)

      a = 0
      b = 0
      c = 0
      a(1, 2) = 5
      a(2, 1) = 5
      c(1, 2) = 0.3_pr
      c(2, 1) = 0.3_pr
      nrtl_model = NRTL(a, b, c)
   end function immiscible_nrtl
end program test_flash_status
