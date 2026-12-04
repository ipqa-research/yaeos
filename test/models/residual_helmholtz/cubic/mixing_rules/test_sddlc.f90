program test_sddlc
   use yaeos, only: pr, sDDLC, CubicEoS, RKPR, EquilibriumState, saturation_pressure, px_envelope_2ph, PXEnvel2, R, numeric_ar_derivatives
   use auxiliar_functions, only: allclose
   use testing_aux, only: assert, test_title
   integer, parameter :: nc=2

   real(pr), dimension(nc) :: Tc, Pc, w, zc, q
   real(pr) :: kij(nc, nc), lij(nc, nc), Tstar(nc, nc)
   type(CubicEoS) :: model
   type(sDDLC) :: mr
   type(EquilibriumState) :: sat
   type(PXEnvel2) :: px
   real(pr) :: z0(nc)=[0, 1], zi(nc)=[1, 0], T=323, P, z(nc), V

   real(pr) :: as(4), Ps(4), a

   integer :: i

   write(*, *) test_title("sDDLC Mixing Rule")

   Ps = [57.143, 169.924, 242.857, 242.105]
   as = [0.263, 0.5033, 0.6004, 0.6004]

   Tc =  [190.564_pr, 562.05_pr]
   Pc =  [45.99_pr, 48.95_pr]
   w =  [0.0115478_pr, 0.2103_pr]
   zc =  [0.286_pr, 0.268_pr]

   q = [1.16_pr, 6.00_pr]


   kij = 0
   lij = 0
   Tstar(1, :) = [0, 190]
   Tstar(2, :) = [190, 0]

   mr = sDDLC(q=q, k=kij, k0=kij, Tref=Tstar, l=lij)
   model = RKPR(Tc, Pc, w, zc)
   call model%set_mixrule(mr)

   call test_numdiff
   call test_numdiff_multicomponent

   do i=1,4
      a = as(i)
      z = a * zi + (1-a) * z0
      sat = saturation_pressure(model=model, n=z, T=323.15_pr, kind="bubble", p0=Ps(i))
      call assert(abs(sat%P - Ps(i)) < 2._pr, "Different Psat compared with Cismondi ")
   end do

contains

   subroutine test_numdiff
      use yaeos, only: individual_ar_calls
      real(pr) :: V, T, z(nc)
      real(pr) :: Ar_num, ArV_num, ArT_num, ArV2_num, ArT2_num, ArTV_num
      real(pr), dimension(nc) :: Arn_num, ArVn_num, ArTn_num
      real(pr), dimension(nc, nc) :: Arn2_num
      real(pr) :: Ar, ArV, ArT, ArV2, ArT2, ArTV
      real(pr), dimension(nc) :: Arn, ArVn, ArTn
      real(pr), dimension(nc, nc) :: Arn2

      real(pr) :: dn = 1e-5, dv=1e-6, dt=1e-2
      real(pr), parameter :: tol=1e-6
      integer :: i, j

      logical :: individual_calls

      z = [0.2, 0.8]
      V = 0.2
      T = 200


      dv = 0.0001
      dt = 0.0001

      call numeric_ar_derivatives(model, z, V, T, dn, dv, dt*T, &
         Ar_num, ArV_num, ArT_num, Arn_num, ArV2_num, ArT2_num, &
         ArTV_num, ArVn_num, ArTn_num, Arn2_num&
        )

      call model%residual_helmholtz(z, V, T, &
         Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, ArV2=ArV2, ArT2=ArT2, ArTV=ArTV, &
         ArVn=ArVn, ArTn=ArTn, Arn2=Arn2 &
         )


      call assert(allclose([Ar_num], [Ar], tol), "Ar")
      call assert(allclose([ArT_num] , [ArT], tol), "ArT")
      call assert(allclose([ArT2_num], [ArT2], tol), "ArT2")

      call assert(allclose([ArV_num] , [ArV], tol), "ArV")
      call assert(allclose([ArV2_num], [ArV2], tol), "ArV2")

      call assert(allclose([ArTV_num], [ArTV], tol), "ArTV")

      call assert(allclose([ArVn_num], [ArVn], tol), "ArnV")
      call assert(allclose([ArTn_num], [ArTn], tol), "ArnT")

      call individual_ar_calls(model, z, V, T, individual_calls)
      call assert(individual_calls, "Individual calls should work")
   end subroutine test_numdiff
   subroutine test_numdiff_multicomponent
      !! All the derivatives of a four-component sDDLC model, with
      !! temperature-dependent interactions, against numerical derivatives.
      use yaeos, only: individual_ar_calls
      integer, parameter :: n4 = 4
      type(CubicEoS) :: model4
      real(pr) :: Tc4(n4), Pc4(n4), w4(n4), zc4(n4), q4(n4)
      real(pr) :: k4(n4, n4), k04(n4, n4), Tref4(n4, n4), l4(n4, n4)
      real(pr) :: n(n4), V, T
      real(pr) :: Ar_num, ArV_num, ArT_num, ArV2_num, ArT2_num, ArTV_num
      real(pr), dimension(n4) :: Arn_num, ArVn_num, ArTn_num
      real(pr), dimension(n4, n4) :: Arn2_num
      real(pr) :: Ar, ArV, ArT, ArV2, ArT2, ArTV
      real(pr), dimension(n4) :: Arn, ArVn, ArTn
      real(pr), dimension(n4, n4) :: Arn2
      real(pr), parameter :: tol = 1e-5
      logical :: individual_calls

      ! Methane, CO2, n-butane, benzene
      Tc4 = [190.564_pr, 304.21_pr, 425.12_pr, 562.05_pr]
      Pc4 = [45.99_pr, 73.83_pr, 37.96_pr, 48.95_pr]
      w4 = [0.0115_pr, 0.2236_pr, 0.2002_pr, 0.2103_pr]
      zc4 = [0.286_pr, 0.274_pr, 0.274_pr, 0.268_pr]
      q4 = [1.16_pr, 1.6_pr, 2.9_pr, 4.7_pr]

      k4 = reshape([0.0_pr, 0.10_pr, 0.02_pr, 0.03_pr, &
                    0.10_pr, 0.0_pr, 0.13_pr, 0.08_pr, &
                    0.02_pr, 0.13_pr, 0.0_pr, 0.01_pr, &
                    0.03_pr, 0.08_pr, 0.01_pr, 0.0_pr], [n4, n4])
      k04 = reshape([0.0_pr, 0.05_pr, -0.02_pr, 0.04_pr, &
                     0.05_pr, 0.0_pr, 0.0_pr, -0.03_pr, &
                     -0.02_pr, 0.0_pr, 0.0_pr, 0.02_pr, &
                     0.04_pr, -0.03_pr, 0.02_pr, 0.0_pr], [n4, n4])
      Tref4 = 250
      l4 = reshape([0.0_pr, 0.01_pr, -0.02_pr, 0.0_pr, &
                    0.01_pr, 0.0_pr, 0.03_pr, 0.01_pr, &
                    -0.02_pr, 0.03_pr, 0.0_pr, 0.0_pr, &
                    0.0_pr, 0.01_pr, 0.0_pr, 0.0_pr], [n4, n4])

      model4 = RKPR(Tc4, Pc4, w4, zc4)
      call model4%set_mixrule(sDDLC(q=q4, k=k4, k0=k04, Tref=Tref4, l=l4))

      n = [0.4_pr, 0.3_pr, 0.2_pr, 0.1_pr]
      V = 0.15
      T = 320

      call numeric_ar_derivatives(model4, n, V, T, 1e-4_pr, 1e-4_pr, 1e-4_pr*T, &
         Ar_num, ArV_num, ArT_num, Arn_num, ArV2_num, ArT2_num, &
         ArTV_num, ArVn_num, ArTn_num, Arn2_num)

      call model4%residual_helmholtz(n, V, T, &
         Ar=Ar, ArV=ArV, ArT=ArT, Arn=Arn, ArV2=ArV2, ArT2=ArT2, ArTV=ArTV, &
         ArVn=ArVn, ArTn=ArTn, Arn2=Arn2)

      call assert(allclose([Ar_num], [Ar], tol), "Ar (4 components)")
      call assert(allclose([ArV_num], [ArV], tol), "ArV (4 components)")
      call assert(allclose([ArT_num], [ArT], tol), "ArT (4 components)")
      call assert(allclose([ArV2_num], [ArV2], tol), "ArV2 (4 components)")
      call assert(allclose([ArT2_num], [ArT2], tol), "ArT2 (4 components)")
      call assert(allclose([ArTV_num], [ArTV], tol), "ArTV (4 components)")
      call assert(allclose(Arn_num, Arn, tol), "Arn (4 components)")
      call assert(allclose(ArVn_num, ArVn, tol), "ArVn (4 components)")
      call assert(allclose(ArTn_num, ArTn, tol), "ArTn (4 components)")
      call assert(allclose(reshape(Arn2_num, [n4*n4]), reshape(Arn2, [n4*n4]), tol), &
         "Arn2 (4 components)")

      call individual_ar_calls(model4, n, V, T, individual_calls)
      call assert(individual_calls, "Individual calls should work (4 components)")
   end subroutine test_numdiff_multicomponent
end program test_sddlc
