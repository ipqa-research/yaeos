program main
   !! Three-phase Px line of a multicomponent mixture with `px_envelope_3ph`.
   !!
   !! The line starts at the incipient gas of an unstable bubble point and
   !! goes to \(\alpha \to 1\), \(\beta \to 1\). Checked: first point, curve,
   !! equilibrium of every point, and the first point from poor guesses.
   use yaeos
   use fixtures_models, only: multicomponent_PR
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: nc=12
   type(CubicEoS) :: eos
   type(PXEnvelMP) :: env3
   type(EquilibriumState) :: sat, fl
   real(pr) :: z0(nc), zi(nc), z(nc)
   real(pr), parameter :: a = 0.3_pr !! First \(\alpha\).
   real(pr) :: Vl, Vv !! Volumes of the pure saturated phases [L/mol].
   integer :: its

   write(*, *) test_title("3ph PX envelope")

   eos = multicomponent_PR(z0, zi)
   z = a*zi + (1 - a)*z0

   ! The incipient phase is the gas of an unstable bubble point and the main
   ! phases come from a flash.
   sat = saturation_pressure(eos, z, T=200._pr, kind="bubble", p0=20._pr)
   fl = flash(eos, z=z, T=sat%T+50, P_spec=sat%P, iters=its)

   env3 = px_envelope_3ph(&
      eos, z0=z0, zi=zi, T=sat%T, x0=fl%x, y0=fl%y, w0=sat%y, beta0=fl%beta, &
      P0=sat%P, a0=a, ns0=2*nc + 2, dS0=0.01_pr, points=1000)

   print *, "Points, status:", size(env3%points), envelope_status_name(env3%status)
   print *, "Last alpha, P:", env3%alpha(size(env3%alpha)), env3%points(size(env3%points))%P

   call assert(size(env3%points) > 10, "Number of points in the PX envelope")
   call assert(abs(env3%alpha(1) - a) < 1e-8_pr, "First point: alpha")
   call assert(abs(env3%points(1)%P - 27.158429541826763_pr) < 1e-4_pr, "First point: P")
   call assert(abs(env3%points(1)%betas(2) - 0.22361084_pr) < 1e-5_pr, "First point: beta")

   ! At alpha = 1 the feed is pure component 1 (zi): y and w become its liquid
   ! and vapor, so the line ends at its saturation pressure.
   associate(n => size(env3%points))
      call assert(env3%alpha(n) > 1 - 1e-6_pr, "The line reaches alpha = 1")
      call assert(abs(env3%points(n)%P - eos%Psat_pure(1, sat%T, Vl, Vv)) < 1e-3_pr, &
         "The line ends at the saturation pressure of the pure component")
   end associate

   ! Regression values
   call check_curve(0.5_pr, P_ref=23.362175_pr, beta_ref=0.494150_pr)
   call check_curve(0.7_pr, P_ref=18.174465_pr, beta_ref=0.732311_pr)
   call check_curve(0.9_pr, P_ref=9.616365_pr, beta_ref=0.928658_pr)
   call check_curve(0.98_pr, P_ref=4.077978_pr, beta_ref=0.988490_pr)
   call check_equilibrium()
   call check_poor_guesses()

contains

   subroutine check_curve(a_ref, P_ref, beta_ref)
      !! Check P and beta of the line at `a_ref`, solving the point at that
      !! alpha from the nearest point of the line.
      real(pr), intent(in) :: a_ref !! Feed parameter \(\alpha\).
      real(pr), intent(in) :: P_ref !! Expected pressure [bar].
      real(pr), intent(in) :: beta_ref !! Expected phase fraction.

      real(pr), parameter :: tol_P = 1e-4_pr !! [bar]
      real(pr), parameter :: tol_beta = 1e-5_pr
      type(PXEnvelMP) :: one !! The point at `a_ref`.
      integer :: k !! Nearest point of the line.

      k = minloc(abs(env3%alpha - a_ref), dim=1)
      associate(pt => env3%points(k))
         one = px_envelope_3ph(&
            eos, z0=z0, zi=zi, T=pt%T, x0=pt%x_l(1, :), y0=pt%x_l(2, :), w0=pt%w, &
            beta0=pt%betas(2), P0=pt%P, a0=a_ref, ns0=2*nc + 2, dS0=0.01_pr, points=1)
      end associate
      call assert(size(one%points) == 1, "Point of the PX envelope converged")
      call assert(abs(one%points(1)%P - P_ref) < tol_P, "Pressure of the PX envelope")
      call assert(abs(one%points(1)%betas(2) - beta_ref) < tol_beta, "Beta of the PX envelope")
   end subroutine check_curve

   subroutine check_equilibrium()
      !! Isofugacity and material balance at every point, and no steps
      !! backwards in alpha (the line is monotone).
      real(pr) :: lnphi(nc) !! Fugacity coefficients of a main phase.
      real(pr) :: lnphi_w(nc) !! Fugacity coefficients of the incipient phase.
      real(pr) :: dlnf !! Largest difference of fugacities.
      real(pr) :: dz !! Largest error of the material balance.
      integer :: k !! Point.
      integer :: l !! Main phase.

      dlnf = 0
      dz = 0
      do k=1,size(env3%points)
         associate(pt => env3%points(k))
            call eos%lnphi_pt(pt%w, pt%P, pt%T, root_type="stable", lnPhi=lnphi_w)
            do l=1,2
               call eos%lnphi_pt(pt%x_l(l, :), pt%P, pt%T, root_type="stable", lnPhi=lnphi)
               dlnf = max(dlnf, maxval(abs(log(pt%x_l(l, :)) + lnphi - log(pt%w) - lnphi_w)))
            end do
            z = env3%alpha(k)*zi + (1 - env3%alpha(k))*z0
            dz = max(dz, maxval(abs(matmul(pt%betas, pt%x_l) - z)))
         end associate
      end do
      call assert(dlnf < 1e-6_pr, "Isofugacity of the three phases")
      call assert(dz < 1e-6_pr, "Material balance of the main phases")
      call assert(all(env3%alpha(2:) > env3%alpha(:size(env3%alpha)-1)), "alpha always increases")
   end subroutine check_equilibrium

   subroutine check_poor_guesses()
      !! The first point converges to the same state from a phase fraction a
      !! thousand times smaller, and from a shifted alpha with P specified.
      type(PXEnvelMP) :: one !! Only the first point.

      associate(pt => env3%points(1))
         one = px_envelope_3ph(&
            eos, z0=z0, zi=zi, T=pt%T, x0=pt%x_l(1, :), y0=pt%x_l(2, :), w0=pt%w, &
            beta0=1e-3_pr*pt%betas(2), P0=pt%P, a0=a, ns0=2*nc + 2, dS0=0.01_pr, points=1)
         call assert(size(one%points) == 1, "Poor beta: converged")
         call assert(abs(one%points(1)%betas(2) - pt%betas(2)) < 1e-5_pr, "Poor beta: same beta")
         call assert(abs(one%points(1)%P - pt%P) < 1e-4_pr, "Poor beta: same P")

         one = px_envelope_3ph(&
            eos, z0=z0, zi=zi, T=pt%T, x0=pt%x_l(1, :), y0=pt%x_l(2, :), w0=pt%w, &
            beta0=pt%betas(2), P0=pt%P, a0=a + 0.15_pr, ns0=2*nc + 1, dS0=0.01_pr, points=1)
         call assert(size(one%points) == 1, "Shifted alpha: converged")
         call assert(abs(one%alpha(1) - a) < 1e-5_pr, "Shifted alpha: same alpha")
         call assert(abs(one%points(1)%betas(2) - pt%betas(2)) < 1e-5_pr, "Shifted alpha: same beta")

         ! Specify beta (the index order differs from the one of px_envelope)
         one = px_envelope_3ph(&
            eos, z0=z0, zi=zi, T=pt%T, x0=pt%x_l(1, :), y0=pt%x_l(2, :), w0=pt%w, &
            beta0=pt%betas(2), P0=pt%P, a0=a + 0.01_pr, ns0=2*nc + 3, dS0=0.01_pr, points=1)
         call assert(size(one%points) == 1, "beta specified: converged")
         call assert(abs(one%points(1)%betas(2) - pt%betas(2)) < 1e-10_pr, "beta specified: kept")
         call assert(abs(one%alpha(1) - a) < 1e-5_pr, "beta specified: same alpha")
      end associate
   end subroutine check_poor_guesses
end program main
