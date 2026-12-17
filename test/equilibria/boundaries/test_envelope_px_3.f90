program main
   use yaeos
   use yaeos__equilibria_boundaries_phase_envelopes_px3, only: &
      solve_point, PXEnvel3, px_envelope_3ph, get_values_from_X
   use fixtures_models, only: multicomponent_PR, asphaltenes_srk
   use testing_aux, only: assert, test_title
   implicit none

   type(CubicEoS) :: eos

   type(PXEnvel3) :: env3

   type(EquilibriumState) :: sat, fl
   integer, parameter :: nc=12
   real(pr) :: z0(nc), zi(nc), a
   real(pr) :: z(nc), P, T

   real(pr) :: w(nc), y(nc), x(nc), lnkx(nc), lnky(nc), lnP, lnT, beta
   real(pr) :: XX(2*nc+3), F(2*nc+3), dF(2*nc+3, 2*nc+3)

   integer :: ns, its

   write(*, *) test_title("3ph PX envelope")

   eos = multicomponent_PR(z0, zi)

   ! Define the composition
   a = 0.3
   z = a * zi + (1-a)*z0

   ! Calculation of unstable bubble line
   sat = saturation_pressure(eos, z, T=200._pr, kind="bubble", p0=20._pr)

   ! Calculation of a flash to initialize point
   fl = flash(eos, z=z, T=sat%T+50, P_spec=sat%P, iters=its)

   ! The incipient phase is the unstable gas phase
   w = sat%y

   ! Initialize the main phases with the flash result
   x = fl%x
   y = fl%y

   ! Set up variables for the point solver
   lnP = log(sat%P)
   lnT = log(sat%T)
   lnkx = log(x/w)
   lnky = log(y/w)
   beta = fl%beta
   XX = [lnKx, lnKy, lnP, a, beta]

   ! Specify temperature
   ns = 2*nc + 2

   ! Solve point
   call solve_point(eos, z0, zi, sat%T, ns, XX(ns), XX, F, dF, its, 1000)

   ! Obtain the values of the point
   call get_values_from_X(z0, zi, XX, x, y, w, P, a, beta)

   call assert(its < 1000, "solve_point did not converge")
   call assert(abs(beta - 0.22) < 1e-2, "beta value")
   call assert(abs(P - 27.158429541826763) < 1e-2, "P value")
   call assert(abs(a - 0.3) < 1e-2, "alpha value")

   ! Calculate the PX envelope using the converged point as the initial point
   env3 = px_envelope_3ph(&
      eos, z0=z0, zi=zi, T=sat%T, x0=x, y0=y, w0=w, beta0=beta, &
      P0=P, a0=a, ns0=ns, dS0=0.01_pr, points=1000)

   call assert(size(env3%P) > 10, "Number of points in the PX envelope")

   ! The line goes to alpha -> 1, beta -> 1. Its last point is only where the
   ! corrector fails there, which depends on rounding and on the sequence of
   ! steps (P between 2.2 and 2.6 bar), so check the curve instead.
   call assert(maxval(env3%alpha) > 0.99_pr, "The line gets close to alpha = 1")
   call check_curve(0.5_pr, P_ref=23.362_pr, beta_ref=0.4941_pr)
   call check_curve(0.7_pr, P_ref=18.174_pr, beta_ref=0.7323_pr)
   call check_curve(0.9_pr, P_ref=9.615_pr, beta_ref=0.9287_pr)
   call check_curve(0.98_pr, P_ref=4.073_pr, beta_ref=0.9885_pr)

   call exit

contains

   subroutine check_curve(a_ref, P_ref, beta_ref)
      !! Check P and beta of the line where it first reaches `a_ref`.
      !!
      !! The references are a regression of this line: lines traced with
      !! different step sequences (98 to 254 points) agree on them within
      !! 0.005 bar and 1e-4, so the tolerances leave room for the linear
      !! interpolation between points.
      real(pr), intent(in) :: a_ref !! Feed parameter \(\alpha\).
      real(pr), intent(in) :: P_ref !! Expected pressure [bar].
      real(pr), intent(in) :: beta_ref !! Expected phase fraction.

      real(pr), parameter :: tol_P = 0.02_pr !! [bar]
      real(pr), parameter :: tol_beta = 1e-3_pr
      real(pr) :: t !! Position of `a_ref` between two points.
      integer :: k !! First point at or above `a_ref`.

      k = findloc(env3%alpha >= a_ref, .true., dim=1)
      call assert(k > 1, "The line reaches the reference alpha")

      t = (a_ref - env3%alpha(k-1))/(env3%alpha(k) - env3%alpha(k-1))
      P = exp((1 - t)*log(env3%P(k-1)) + t*log(env3%P(k)))
      beta = (1 - t)*env3%beta(k-1) + t*env3%beta(k)
      call assert(abs(P - P_ref) < tol_P, "Pressure of the PX envelope")
      call assert(abs(beta - beta_ref) < tol_beta, "Beta of the PX envelope")
   end subroutine check_curve
end program main
