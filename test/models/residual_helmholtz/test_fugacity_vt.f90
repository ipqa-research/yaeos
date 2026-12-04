program main
   !! Test the calculation of fugacity. Compared to numerical derivatives of 
   !! manual calculations using the fugacity coefficient routine.
    use yaeos
    use fixtures_models, only: binary_PR76
    use testing_aux, only: assert
   implicit none
   class(ArModel), allocatable :: model

   integer, parameter :: nc = 2

   real(pr) :: n(nc), V, T, P, lnf(nc), dlnfdt(nc), dlnfdv(nc), dlnfdn(nc,nc)
   real(pr) :: numdiff(nc), numdiff_dn(nc, nc), dx, dn(nc), lnfdn(nc)

   integer :: i
   
   model = binary_PR76()
   n = [8, 5]
   T = 200._pr
   V = model%get_v0(n, P, T)*5

   call model%lnfug_vt(&
      n=n, V=V, T=T, lnf=lnf, &
      P=P, dlnfdt=dlnfdt, &
      dlnfdv=dlnfdv, dlnfdn=dlnfdn)


   if (sum(abs(lnf - lnfug(n, V, T))) > 1e-6) then
      error stop "lnf failed"
   end if

   dx = 0.0001
   numdiff = (lnfug(n, V, T+dx) - lnfug(n, V, T))/dx

   if (sum(abs(dlnfdt - numdiff)) > 1e-6) then
      error stop "dlnfdt failed"
   end if
   
   dx = 0.0001_pr
   numdiff = (lnfug(n, V+dx, T ) - lnfug(n, V, T))/dx
   if (sum(abs(dlnfdv - numdiff)) > 1e-4) then
      error stop "dlnfdv failed"
   end if

   do i=1,nc
      dn = 0.0_pr
      dn(i) = 0.000001_pr
      numdiff_dn(i, :) = (lnfug(n+dn, V, T) - lnfug(n, V, T))/dn(i)
   end do

    if (sum(abs(dlnfdn - numdiff_dn)) > 1e-6) then
       error stop "dlnfdn failed"
    end if

    call test_optional_pressure_derivatives()

 contains

    subroutine test_optional_pressure_derivatives()
       use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
       real(pr) :: amounts(nc)
       real(pr) :: volume
       real(pr) :: temperature
       real(pr) :: pressure
       real(pr) :: pressure_out
       real(pr) :: reference_v
       real(pr) :: reference_t
       real(pr) :: reference_n(nc)
       real(pr) :: result_v
       real(pr) :: result_t
       real(pr) :: result_n(nc)
       real(pr) :: log_phi(nc)
       real(pr) :: log_phi_p(nc)
       real(pr) :: log_fugacity(nc)
       real(pr) :: invalid
       integer :: property
       integer :: derivative

       amounts = [0.3_pr, 0.7_pr]
       volume = 25._pr
       temperature = 300._pr
       invalid = ieee_value(0._pr, ieee_quiet_nan)
       call model%pressure(amounts, volume, temperature, pressure, &
          dPdV=reference_v, dPdT=reference_t, dPdn=reference_n)

       ! Ask for each pressure derivative on its own, then all together.
       ! No fugacity derivative is requested: this used to take the fast path.
       do property = 1, 4
          do derivative = 1, 4
             result_v = invalid
             result_t = invalid
             result_n = invalid
             select case (property)
              case (1)
                select case (derivative)
                 case (1)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhi=log_phi, dPdV=result_v)
                 case (2)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhi=log_phi, dPdT=result_t)
                 case (3)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhi=log_phi, dPdn=result_n)
                 case (4)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhi=log_phi, P=pressure_out, &
                      dPdV=result_v, dPdT=result_t, dPdn=result_n)
                   call assert(abs(pressure_out-pressure) < 1.e-12_pr, "lnphi_vt pressure")
                end select
              case (2)
                select case (derivative)
                 case (1)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhiP=log_phi_p, dPdV=result_v)
                 case (2)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhiP=log_phi_p, dPdT=result_t)
                 case (3)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhiP=log_phi_p, dPdn=result_n)
                 case (4)
                   call model%lnphi_vt(amounts, volume, temperature, lnPhiP=log_phi_p, &
                      dPdV=result_v, dPdT=result_t, dPdn=result_n)
                end select
              case (3)
                select case (derivative)
                 case (1)
                   call model%lnfug_vt(amounts, volume, temperature, lnf=log_fugacity, dPdV=result_v)
                 case (2)
                   call model%lnfug_vt(amounts, volume, temperature, lnf=log_fugacity, dPdT=result_t)
                 case (3)
                   call model%lnfug_vt(amounts, volume, temperature, lnf=log_fugacity, dPdn=result_n)
                 case (4)
                   call model%lnfug_vt(amounts, volume, temperature, lnf=log_fugacity, P=pressure_out, &
                      dPdV=result_v, dPdT=result_t, dPdn=result_n)
                   call assert(abs(pressure_out-pressure) < 1.e-12_pr, "lnfug_vt pressure")
                end select
              case (4)
                ! lnphi_pt delegates to lnphi_vt after solving the volume.
                select case (derivative)
                 case (1)
                   call model%lnphi_pt(amounts, pressure, temperature, root_type="vapor", &
                      lnPhi=log_phi, dPdV=result_v)
                 case (2)
                   call model%lnphi_pt(amounts, pressure, temperature, root_type="vapor", &
                      lnPhi=log_phi, dPdT=result_t)
                 case (3)
                   call model%lnphi_pt(amounts, pressure, temperature, root_type="vapor", &
                      lnPhi=log_phi, dPdn=result_n)
                 case (4)
                   call model%lnphi_pt(amounts, pressure, temperature, root_type="vapor", &
                      lnPhi=log_phi, dPdV=result_v, dPdT=result_t, dPdn=result_n)
                end select
             end select

             ! PT solves the volume numerically, so allow its solver tolerance.
             if (derivative == 1 .or. derivative == 4) then
                call assert(ieee_is_finite(result_v), "Fugacity dPdV was assigned")
                call assert(abs(result_v-reference_v) < 1.e-8_pr, "Fugacity dPdV")
             end if
             if (derivative == 2 .or. derivative == 4) then
                call assert(ieee_is_finite(result_t), "Fugacity dPdT was assigned")
                call assert(abs(result_t-reference_t) < 1.e-8_pr, "Fugacity dPdT")
             end if
             if (derivative == 3 .or. derivative == 4) then
                call assert(all(ieee_is_finite(result_n)), "Fugacity dPdn was assigned")
                call assert(all(abs(result_n-reference_n) < 1.e-8_pr), "Fugacity dPdn")
             end if
          end do
       end do
    end subroutine test_optional_pressure_derivatives

   function lnfug(n, V, T)
      real(pr), intent(in) :: n(:), V, T
      real(pr) :: lnfug(nc)

      real(pr) :: lnphi(nc), P

      call model%lnphi_vt(n, V, T, lnphi=lnphi, P=P)
      lnfug = log(n/sum(n)) + lnphi + log(P)
   end function
end program main
