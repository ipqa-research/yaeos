program main
   !! Four-phase PT line across a critical point with fixed root kinds.
   !!
   !! Fluid A of the multiphase paper: 9 % H2O, 70 % CO2 and 21 % oil
   !! (M. Imai, H. Pan, M. Connolly et al., Fluid Phase Equilib. 497 (2019)
   !! 151-163, doi: 10.1016/j.fluid.2019.06.002), PR78 + QMR. The line B4,
   !! traced with three liquid main phases and a vapor reference phase, has
   !! a critical point between main phase 3 and the reference phase.
   !!
   !! Near it the Jacobian is nearly singular: points with the same
   !! specification differ by up to 0.02 K with residuals below 1e-10. The
   !! step across the critical point converged but was rejected because the
   !! tangent mispredicted \(\ln K \approx -138\) of C30+ in the water-rich
   !! phase by 0.5, and the line stalled at 321.447 K. With the \(\ln K\)
   !! differences relative to their size in the acceptance test, the line
   !! crosses the critical point, swaps the root kinds of the pair, and
   !! continues to 200 K (where the line traced with "stable" kinds for the
   !! pair ends: 199.457 K, 2.280 bar).
   use yaeos
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: nc = 8
   integer, parameter :: n_main = 3
   real(pr), parameter :: Tc_ref = 321.43_pr
   !! Critical temperature [K]: 321.4245 with "stable" kinds for the pair,
   !! 321.4355 with fixed kinds.
   real(pr), parameter :: Pc_ref = 90.50_pr !! Critical pressure [bar].
   real(pr), parameter :: tol_Tc = 0.03_pr
   !! [K]: the critical point is determined to ~0.02 K (see above).
   real(pr), parameter :: tol_Pc = 0.03_pr !! [bar].
   real(pr), parameter :: T_end = 199.457_pr !! End temperature [K].
   real(pr), parameter :: P_end = 2.280_pr !! End pressure [bar].

   type(CubicEoS) :: model
   type(QMR) :: mixrule
   type(PTEnvelMP) :: env
   real(pr) :: kij(nc, nc)
   real(pr) :: z(nc)
   real(pr) :: x_l0(n_main, nc)
   real(pr) :: w0(nc)
   real(pr) :: betas0(n_main)
   character(len=14) :: kinds_x(n_main)
   character(len=14) :: kind_w
   integer :: n

   write(*, *) test_title("PT line across a critical point with fixed kinds")

   model = PengRobinson78( &
      [647.30_pr, 304.20_pr, 166.67_pr, 338.81_pr, 466.12_pr, 611.11_pr, &
      777.78_pr, 972.22_pr], &
      [220.89_pr, 73.76_pr, 46.00_pr, 45.53_pr, 33.68_pr, 20.95_pr, &
      15.88_pr, 15.84_pr], &
      [0.3440_pr, 0.2250_pr, 0.0080_pr, 0.1260_pr, 0.2439_pr, 0.6386_pr, &
      1.0002_pr, 1.2812_pr])
   kij = 0
   kij(1, :) = [0._pr, 0.095_pr, 0.45_pr, 0.5_pr, 0.5_pr, 0.5_pr, 0.5_pr, &
      0.5_pr]
   kij(:, 1) = kij(1, :)
   kij(2, :) = [0.095_pr, 0._pr, 0.05_pr, 0.05_pr, 0.05_pr, 0.09_pr, &
      0.09_pr, 0.09_pr]
   kij(:, 2) = kij(2, :)
   mixrule = QMR(k=kij, l=0*kij)
   call model%set_mixrule(mixrule)

   z = [0.09_pr, 0.7029547738693467_pr, 0.01466834170854272_pr, &
      0.03678693467336684_pr, 0.04100804020100503_pr, &
      0.06622914572864323_pr, 0.0326713567839196_pr, 0.01568140703517588_pr]

   ! A point of B4 before the critical point (max |ln K| of phase 3: 0.84)
   x_l0(1, :) = [1.8058420587841123e-03_pr, 5.9379063958629585e-01_pr, &
      9.6047088084909079e-03_pr, 4.2378786471689897e-02_pr, &
      6.7520702340888528e-02_pr, 1.5826083877135538e-01_pr, &
      8.5472285862318947e-02_pr, 4.1166196094195133e-02_pr]
   x_l0(2, :) = [9.9876599786875442e-01_pr, 1.2338157034188606e-03_pr, &
      1.8635729213419319e-07_pr, 5.7285710945826917e-11_pr, &
      1.0013638829758250e-17_pr, 4.5136953906380272e-34_pr, &
      1.7416168493292402e-55_pr, 1.6163747427940172e-67_pr]
   x_l0(3, :) = [5.0367477290474130e-03_pr, 8.9540619077494499e-01_pr, &
      2.0681721138931772e-02_pr, 3.8779556503293816e-02_pr, &
      2.8718140377296950e-02_pr, 1.1165279796827493e-02_pr, &
      2.1200725836336139e-04_pr, 3.5642773290773144e-07_pr]
   w0 = [4.8684816379964769e-03_pr, 8.9970266422059286e-01_pr, &
      2.1759701996157756e-02_pr, 3.8182716270272310e-02_pr, &
      2.6378150050992467e-02_pr, 8.9758073200626141e-03_pr, &
      1.3232505311873584e-04_pr, 1.5345844488303462e-07_pr]
   betas0 = [0.38092461250121795_pr, 0.08673789540693073_pr, &
      0.5323374920918513_pr]

   kinds_x = "liquid        "
   kind_w = "vapor         "
   env = pt_envelope(model, z, n_main, kinds_x, kind_w, x_l0, w0, betas0, &
      90.31815702047572_pr, 321.1808328399481_pr, &
      ns0=n_main*nc + n_main + 2, dS0=1e-3_pr, beta_w=0._pr, points=1000, &
      max_pressure=2500._pr, min_temperature=200._pr)
   n = size(env%points)

   call assert(size(env%Tc) == 1, "fixed kinds: one critical point")
   call assert(abs(env%Tc(1) - Tc_ref) < tol_Tc &
      .and. abs(env%Pc(1) - Pc_ref) < tol_Pc, &
      "fixed kinds: critical point at ~321.43 K, ~90.50 bar")
   call assert(env%status == envelope_min_temperature, &
      "fixed kinds: the line reaches the temperature limit")
   call assert(abs(env%points(n)%T - T_end) < 0.01_pr &
      .and. abs(env%points(n)%P - P_end) < 0.01_pr, &
      "fixed kinds: ends where the line with stable kinds ends")
   call assert(env%points(n)%kinds_x(3) == "vapor" &
      .and. env%points(n)%kind_w == "liquid", &
      "fixed kinds: the kinds of the critical pair are swapped")
end program main
