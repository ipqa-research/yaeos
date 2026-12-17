program test_envelope_pt_mp_co2_bch
   !! High-pressure PT dew line of CO2 + bicyclohexyl (PR76 + HV-NRTL).
   !!
   !! Pairs 6 and 8 come from a sequential fit; the members of a pair differ
   !! in one or a few bits (the last bit of `alpha` in 6, of `gji(1,2)` in 8).
   !! The mixture has three critical points at its own composition `z`: the
   !! line from the dew point at low pressure crosses them one after the
   !! other (kinds swapped at each). The line used to stall before the third
   !! one (~818.5 bar in pair 6, ~752.8 bar in pair 8) at an end pressure
   !! that depended on round-off (10-16 units of fit cost between members of
   !! a pair).
   !!
   !! Cause: after the second critical point the near-critical
   !! \(\ln K_i - \ln K_j\) specification fails at a fold of that
   !! combination. The fallback to the tangent specification lasted until
   !! the line left the near-critical region (\(\max|\ln K| < 0.15\)), which
   !! it never did, so the third critical point was approached with the
   !! secant predictor, where the Newton iterations are limited by round-off
   !! and the step collapsed below its minimum (`STALLED`).
   !!
   !! Checks (each pair): the line crosses the three critical points, they
   !! are the ones given by an independent `critical_point` calculation, it
   !! reaches the maximum pressure, the fugacities of the two phases are
   !! equal at every point, the steps after the second critical point are
   !! small (no jumps to another branch), and both members of the pair end
   !! at the same state.
   !!
   !! **Liquid-liquid start (pair 6, member A).** The line started at
   !! 1500 bar from the cloud point (a state taken from the dew line) runs
   !! back over the same curve, with the same three critical points. The
   !! start of the Python `phase_envelope_pt` for `"liquid-liquid"` is not
   !! tested: its seed (200 K, incipient phase 0.07/0.93) is 123 K below the
   !! cloud point (323.4 K) and the first corrector, which has a small basin
   !! of convergence (about 8 K), slides into the trivial solution
   !! (see `for_ia/kb/pt-cut-co2-bch.md`).
   !!
   !! The seeds are the ones the Python `phase_envelope_pt` computes
   !! (temperature and incipient phase of the first corrected point at 1 bar).
   use yaeos
   use yaeos__equilibria_critical, only: critical_point, spec_CP
   use testing_aux, only: assert, test_title
   implicit none

   integer, parameter :: nc = 2
   real(pr), parameter :: z(nc) = [0.8005_pr, 0.1995_pr]
   real(pr), parameter :: tc(nc) = [304.21_pr, 727.0_pr]
   real(pr), parameter :: pc(nc) = [73.83_pr, 25.6_pr]
   real(pr), parameter :: om(nc) = [0.223621_pr, 0.427556_pr]

   real(pr), parameter :: max_pressure = 2000._pr !! [bar]
   real(pr), parameter :: tol_fugacity = 1e-7_pr
   !! Largest \(|\ln f_i^x - \ln f_i^w|\) (the corrector tolerance is
   !! \(10^{-7}\) on the residuals; observed ~1e-9).
   real(pr), parameter :: tol_crit_T = 1e-3_pr !! Critical T [K].
   real(pr), parameter :: tol_crit_P = 1e-2_pr !! Critical P [bar].
   real(pr), parameter :: max_step_T = 2._pr
   !! Largest temperature step [K] after the second critical point
   !! (observed 1.5 K near the maximum pressure; a jump to another branch
   !! is of tens of K).
   real(pr), parameter :: tol_pair = 1e-4_pr !! Relative, end T and P of a pair.
   real(pr), parameter :: after_crit2 = 1.25_pr
   !! Pressure, relative to the second critical one, after which the steps
   !! are checked (the step that jumps over the critical point is larger).

   type(PTEnvelMP) :: env_a, env_b
   type(CubicEoS) :: model_a, model_b

   write(*, *) test_title("PT dew line of CO2 + bicyclohexyl")

   call setup("6A", 21.259354872769528_pr, 63.3555125258108_pr, &
      -0.1167225092382517_pr, -0.09916437079513882_pr, &
      0.48228822146971134_pr, 447.53946068482395_pr, &
      [0.0033043978476116082_pr, 0.997431242022095_pr], model_a, env_a)
   call setup("6B", 21.259354872769528_pr, 63.3555125258108_pr, &
      -0.1167225092382517_pr, -0.09916437079513882_pr, &
      0.4822882214697114_pr, 447.53946068482395_pr, &
      [0.0033043978476116082_pr, 0.997431242022095_pr], model_b, env_b)
   call check("6A", model_a, env_a, 3, 818.507_pr, 318.3361_pr)
   call check("6B", model_b, env_b, 3, 818.507_pr, 318.3361_pr)
   call check_pair("6", env_a, env_b)

   call check_liquid_liquid(model_a, env_a)

   call setup("8A", 30.65141650667651_pr, 75.27235903999295_pr, &
      -0.12763204465493014_pr, -0.13866688916547115_pr, &
      0.5061154319024556_pr, 447.5315239246413_pr, &
      [0.0036720058191728614_pr, 0.9970680290854634_pr], model_a, env_a)
   call setup("8B", 30.651416506676526_pr, 75.27235903999295_pr, &
      -0.12763204465493014_pr, -0.13866688916547115_pr, &
      0.5061154319024556_pr, 447.5315239246413_pr, &
      [0.0036720058191728614_pr, 0.9970680290854634_pr], model_b, env_b)
   call check("8A", model_a, env_a, 3, 752.788_pr, 321.7106_pr)
   call check("8B", model_b, env_b, 3, 752.788_pr, 321.7106_pr)
   call check_pair("8", env_a, env_b)

contains

   subroutine setup(name, g12, g21, gt12, gt21, alpha, t0, w0, model, env)
      !! Build the model and trace the dew line from the given seed.
      character(len=*), intent(in) :: name
      real(pr), intent(in) :: g12, g21 !! NRTL `gji(1,2)`, `gji(2,1)`.
      real(pr), intent(in) :: gt12, gt21 !! NRTL `gjiT(1,2)`, `gjiT(2,1)`.
      real(pr), intent(in) :: alpha !! NRTL non-randomness (both pairs).
      real(pr), intent(in) :: t0 !! Seed temperature [K] at 1 bar.
      real(pr), intent(in) :: w0(nc) !! Seed incipient-phase composition.
      type(CubicEoS), intent(out) :: model
      type(PTEnvelMP), intent(out) :: env

      real(pr) :: a(nc, nc), g(nc, nc), gt(nc, nc), kij(nc, nc)
      logical :: no_kij(nc, nc)
      character(len=14) :: kinds_x(1)
      character(len=14) :: kind_w

      a = alpha
      a(1, 1) = 0
      a(2, 2) = 0
      g = 0
      g(1, 2) = g12
      g(2, 1) = g21
      gt = 0
      gt(1, 2) = gt12
      gt(2, 1) = gt21
      no_kij = .false.
      kij = 0
      model = PengRobinson76(tc, pc, om)
      deallocate(model%mixrule)
      model%mixrule = HV_NRTL(model%b, model%del1, a, g, gt, no_kij, kij)

      kinds_x(1) = "vapor"
      kind_w = "liquid"
      env = pt_envelope(model, z, 1, kinds_x, kind_w, reshape(z, [1, nc]), &
         w0, [1._pr], 1._pr, t0, ns0=5, dS0=0.001_pr, beta_w=0._pr, &
         points=1000, max_pressure=max_pressure)
   end subroutine setup

   subroutine check(name, model, env, n_crit, Pc3, Tc3)
      !! Checks of one line (see the program description).
      character(len=*), intent(in) :: name
      type(CubicEoS), intent(in) :: model
      type(PTEnvelMP), intent(in) :: env
      integer, intent(in) :: n_crit !! Expected number of critical points.
      real(pr), intent(in) :: Pc3 !! Third critical pressure [bar] (reference).
      real(pr), intent(in) :: Tc3 !! Third critical temperature [K] (reference).

      type(EquilibriumState) :: cp
      real(pr) :: lnp_x(nc), lnp_w(nc), V, fmax, dT_max
      integer :: i, n

      n = size(env%points)
      call assert(env%status == envelope_max_pressure, name//": reaches max P")
      call assert(env%points(n)%P > max_pressure, name//": last P above max")
      call assert(size(env%Tc) == n_crit, name//": three critical points")

      ! The third critical point is the critical point of z (independent
      ! calculation, seeded near the reference).
      cp = critical_point(model, z, z, spec=spec_CP%a, S=0.5_pr, &
         max_iters=200, T0=Tc3, P0=Pc3)
      call assert(abs(env%Tc(n_crit) - cp%T) < tol_crit_T, &
         name//": critical T equals critical_point(z)")
      call assert(abs(env%Pc(n_crit) - cp%P) < tol_crit_P, &
         name//": critical P equals critical_point(z)")

      fmax = 0
      dT_max = 0
      do i=1,n
         associate(pt => env%points(i))
            call model%lnphi_pt(pt%x_l(1, :), pt%P, pt%T, V, &
               trim(pt%kinds_x(1)), lnPhi=lnp_x)
            call model%lnphi_pt(pt%w, pt%P, pt%T, V, trim(pt%kind_w), &
               lnPhi=lnp_w)
            fmax = max(fmax, maxval(abs(log(pt%x_l(1, :)) + lnp_x &
               - log(pt%w) - lnp_w)))
            if (i > 1 .and. pt%P > after_crit2*env%Pc(2)) &
               dT_max = max(dT_max, abs(pt%T - env%points(i-1)%T))
         end associate
      end do
      call assert(fmax < tol_fugacity, name//": equal fugacities")
      call assert(dT_max < max_step_T, name//": no jumps after 2nd critical")
   end subroutine check

   subroutine check_liquid_liquid(model, dew)
      !! Liquid-liquid line from the cloud point at 1500 bar (6A): same
      !! critical points and same T(P) as the dew line.
      type(CubicEoS), intent(in) :: model
      type(PTEnvelMP), intent(in) :: dew !! Dew line of the same model.

      real(pr), parameter :: p0 = 1500._pr !! Start pressure [bar].
      real(pr), parameter :: t0 = 323.399_pr !! Cloud point at `p0` [K].
      real(pr), parameter :: w0(nc) = [0.82698701_pr, 0.17301299_pr]
      !! Incipient liquid at the cloud point (from the dew line).
      real(pr), parameter :: tol_T = 0.2_pr
      !! Largest T difference [K] between the lines at the same P (the
      !! dew points are 100-200 bar apart near the high-pressure end and
      !! the interpolation is linear).
      type(PTEnvelMP) :: ll
      character(len=14) :: kinds_x(1)
      character(len=14) :: kind_w
      real(pr) :: Td, f, dmax
      integer :: i, j, nd, n_checked

      kinds_x(1) = "liquid"
      kind_w = "liquid"
      ll = pt_envelope(model, z, 1, kinds_x, kind_w, reshape(z, [1, nc]), &
         w0, [1._pr], p0, t0, ns0=4, dS0=-0.001_pr, beta_w=0._pr, &
         points=1000, max_pressure=max_pressure)

      call assert(size(ll%points) > 0, "LL: the line starts")
      call assert(size(ll%Tc) == 3, "LL: three critical points")
      call assert(abs(ll%Pc(1) - 818.507_pr) < tol_crit_P, "LL: first crit. P")
      call assert(abs(ll%Tc(1) - 318.3361_pr) < tol_crit_T, "LL: first crit. T")

      ! Dew points after the third critical point (P increasing)
      nd = size(dew%points)
      dmax = 0
      n_checked = 0
      do i=1,size(ll%points)
         associate(pt => ll%points(i))
            if (pt%P < 850._pr .or. pt%P > 1700._pr) cycle
            do j=nd-1,1,-1
               if (dew%points(j)%P < 850._pr) exit
               if (dew%points(j)%P <= pt%P .and. pt%P <= dew%points(j+1)%P) then
                  f = (pt%P - dew%points(j)%P)/ &
                     (dew%points(j+1)%P - dew%points(j)%P)
                  Td = dew%points(j)%T + f*(dew%points(j+1)%T - dew%points(j)%T)
                  dmax = max(dmax, abs(pt%T - Td))
                  n_checked = n_checked + 1
                  exit
               end if
            end do
         end associate
      end do
      call assert(n_checked > 5, "LL: points compared with the dew line")
      call assert(dmax < tol_T, "LL: same T(P) as the dew line")
   end subroutine check_liquid_liquid

   subroutine check_pair(pair, a, b)
      !! The two members of a pair end at the same state.
      character(len=*), intent(in) :: pair
      type(PTEnvelMP), intent(in) :: a, b
      real(pr) :: Ta, Tb, Pa, Pb
      Ta = a%points(size(a%points))%T
      Tb = b%points(size(b%points))%T
      Pa = a%points(size(a%points))%P
      Pb = b%points(size(b%points))%P
      call assert(abs(Ta - Tb) < tol_pair*Ta, "pair "//pair//": same end T")
      call assert(abs(Pa - Pb) < tol_pair*Pa, "pair "//pair//": same end P")
   end subroutine check_pair
end program test_envelope_pt_mp_co2_bch
