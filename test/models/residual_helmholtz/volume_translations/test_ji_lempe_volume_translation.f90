program test_ji_lempe_volume_translation
   use yaeos, only: pr, R, ArModel, CubicEoS, SoaveRedlichKwong, PengRobinson76, JiLempeVolumeTranslation
   use yaeos__consistency, only: numeric_ar_derivatives, individual_ar_calls, ar_consistency
   use testing_aux, only: assert, test_title
   implicit none

   write(*, *) test_title("Ji-Lempe volume translation")
   call test_translation()
   call test_critical_temperature()
   call test_approach_to_critical()
   call test_peng_robinson()
   call test_helmholtz()
   call test_thermal_consistency()
   write(*, *) ""

contains

   subroutine test_translation()
      type(CubicEoS) :: base
      type(JiLempeVolumeTranslation) :: model
      real(pr) :: tc(2)
      real(pr) :: pc(2)
      real(pr) :: vc(2)
      real(pr) :: eta(2)
      real(pr) :: gamma(2)
      real(pr) :: n(2)
      real(pr) :: pure(2)
      real(pr) :: tr(2)
      real(pr) :: alpha(2)
      real(pr) :: alpha_t(2)
      real(pr) :: alpha_tt(2)
      real(pr) :: expected(2)
      real(pr) :: volume
      real(pr) :: c
      real(pr) :: ct
      real(pr) :: ct2
      real(pr) :: cn(2)
      real(pr) :: ctn(2)
      real(pr) :: cn2(2, 2)
      real(pr) :: cp
      real(pr) :: cm
      real(pr) :: ctp
      real(pr) :: ctm
      real(pr) :: temp
      real(pr) :: pressure
      real(pr), parameter :: dt = 0.001_pr
      integer :: i
      integer :: state

      tc = [190.564_pr, 305.32_pr]
      pc = [45.99_pr, 48.72_pr]
      vc = [0.099_pr, 0.148_pr]
      eta = [5.5_pr, 3.8_pr]
      gamma = [1.95_pr, 1.47_pr]
      n = [1.5_pr, 0.7_pr]
      base = SoaveRedlichKwong(tc, pc, [0.0115_pr, 0.0995_pr])
      model = JiLempeVolumeTranslation(base, vc, eta, gamma)

      ! Independently evaluated SRK/Soave beta at 150 K for the first component.
      pure = [1._pr, 0._pr]
      call model%translation(pure, 150._pr, c)

      call assert(abs(c - model%cc(1)*0.35822664157363565_pr) < 1.e-13_pr, "Reference beta")

      ! Cc is evaluated from each pure base EOS, not from a fixed SRK Zc.
      do i = 1, 2
         pure = 0._pr
         pure(i) = 1._pr
         call base%volume(pure, pc(i), tc(i), volume, "stable")

         call assert(abs(model%cc(i) - (volume - vc(i))) < 1.e-12_pr, "Pure critical volume shift")

         call model%pressure(pure, vc(i), tc(i), pressure)

         call assert(abs(pressure-pc(i)) < 1.e-5_pr, "Supplied critical volume reproduces Pc")
      end do

      ! Temperatures on both sides of the pure critical points.
      do state = 1, 2
         if (state == 1) then
            temp = 150._pr
         else
            temp = 400._pr
         end if
         tr = temp/tc
         call base%alpha%alpha(tr, alpha, alpha_t, alpha_tt)
         expected = model%cc * 0.35_pr / (0.35_pr + eta*abs(alpha-tr)**gamma)

         call model%translation(n, temp, c, ct, ct2, cn, ctn, cn2)

         call assert(abs(c - dot_product(n, expected)) < 1.e-13_pr, "Ji-Lempe equation")
         call assert(maxval(abs(cn - expected)) < 1.e-13_pr, "Component shifts")
         call assert(all(cn2 == 0._pr), "Composition Hessian is zero")

         ! Differentiate the shift and its first derivative independently.
         call model%translation(n, temp + dt, cp, CT=ctp)
         call model%translation(n, temp - dt, cm, CT=ctm)

         call assert(abs(ct - (cp-cm)/(2*dt)) < 1.e-11_pr, "Temperature derivative")
         call assert(abs(ct2 - (ctp-ctm)/(2*dt)) < 2.e-12_pr, "Second temperature derivative")

         call model%translation(n, temp + dt, cp, Cn=alpha_t)
         call model%translation(n, temp - dt, cm, Cn=alpha_tt)

         call assert(maxval(abs(ctn - (alpha_t-alpha_tt)/(2*dt))) < 1.e-11_pr, &
            "Temperature and amount derivatives")
      end do
   end subroutine test_translation

   subroutine test_critical_temperature()
      type(CubicEoS) :: base
      type(JiLempeVolumeTranslation) :: model
      real(pr) :: n(1)
      real(pr) :: c
      real(pr) :: ct
      real(pr) :: ct2
      real(pr) :: cp
      real(pr) :: cm
      real(pr) :: ctp
      real(pr) :: ctm
      real(pr) :: critical_slope
      real(pr) :: kappa
      real(pr), parameter :: dt = 0.001_pr

      base = SoaveRedlichKwong([190.564_pr], [45.99_pr], [0.0115_pr])
      n = [1._pr]

      ! The value exists at Tc even when temperature derivatives do not.
      model = JiLempeVolumeTranslation(base, [0.099_pr], [5.5_pr], [1.5_pr])
      call model%translation(n, 190.564_pr, c)

      call assert(abs(c-model%cc(1)) < 1.e-14_pr, "Critical shift")

      ! Below gamma=1 the slopes grow on approaching Tc from either side.
      ! Test the approach, not a particular IEEE result exactly at the cusp.
      model = JiLempeVolumeTranslation(base, [0.099_pr], [5.5_pr], [0.8_pr])
      call model%translation(n, 190.564_pr + dt, cp, CT=ctp)
      call model%translation(n, 190.564_pr - dt, cm, CT=ctm)

      call assert(ctp < 0._pr .and. ctm > 0._pr, "Opposite slopes around the cusp")
      call model%translation(n, 190.564_pr + dt/2, c, CT=ct)

      call assert(abs(ct) > abs(ctp), "Slope magnitude grows towards the cusp")

      ! At gamma=1 the one-sided secants tend to finite, opposite slopes.
      ! Evaluate the quotients from C itself rather than substituting into CT.
      model = JiLempeVolumeTranslation(base, [0.099_pr], [5.5_pr], [1._pr])
      kappa = 0.48_pr + 1.574_pr*0.0115_pr - 0.175_pr*0.0115_pr**2
      critical_slope = model%cc(1)*5.5_pr*(1._pr+kappa)/(0.35_pr*190.564_pr)
      call model%translation(n, 190.564_pr + dt, cp)
      call model%translation(n, 190.564_pr - dt, cm)

      call assert(abs((cp-model%cc(1))/dt + critical_slope) < 1.e-6_pr, &
         "gamma = 1: right secant approaches the negative slope")
      call assert(abs((cm-model%cc(1))/(-dt) - critical_slope) < 1.e-6_pr, &
         "gamma = 1: left secant approaches the positive slope")

      model = JiLempeVolumeTranslation(base, [0.099_pr], [5.5_pr], [2._pr])
      call model%translation(n, 190.564_pr, c, CT=ct, CT2=ct2)
      call model%translation(n, 190.564_pr + dt, cp, CT=ctp)
      call model%translation(n, 190.564_pr - dt, cm, CT=ctm)

      call assert(ct == 0._pr, "Critical first derivative for gamma = 2")
      call assert(abs(ct2 - (ctp-ctm)/(2*dt)) < 1.e-10_pr, "Critical second derivative for gamma = 2")

      model = JiLempeVolumeTranslation(base, [0.099_pr], [5.5_pr], [2.5_pr])
      call model%translation(n, 190.564_pr, c, CT=ct, CT2=ct2)

      call assert(ct == 0._pr .and. ct2 == 0._pr, "Smooth critical derivatives for gamma > 2")

   end subroutine test_critical_temperature

   subroutine test_approach_to_critical()
      ! Check the limiting powers in the guide using one mole of methane.
      ! A finite calculation cannot prove a limit, but successive distances
      ! must reproduce its predicted scaling on BOTH sides of Tc.
      type(CubicEoS) :: base
      type(JiLempeVolumeTranslation) :: model
      real(pr), parameter :: tc = 190.564_pr
      real(pr), parameter :: omega = 0.0115_pr
      real(pr), parameter :: exponents(3) = [0.8_pr, 1.5_pr, 2.5_pr]
      real(pr) :: gamma
      real(pr) :: kappa
      real(pr) :: slope
      real(pr) :: amplitude
      real(pr) :: h
      real(pr) :: delta
      real(pr) :: c
      real(pr) :: ct
      real(pr) :: ct2
      real(pr) :: c_plus
      real(pr) :: c_minus
      real(pr) :: ct_plus
      real(pr) :: ct_minus
      real(pr) :: secant(3)
      real(pr) :: gradient_secant(3)
      real(pr) :: expected
      real(pr) :: side
      real(pr) :: rounding_tolerance
      integer :: regime
      integer :: direction
      integer :: level

      base = SoaveRedlichKwong([tc], [45.99_pr], [omega])

      ! For Soave, alpha'(1) = -kappa. This slope comes from the
      ! analytical correlation, independently of translation derivatives.
      kappa = 0.48_pr + 1.574_pr*omega - 0.175_pr*omega**2
      slope = -(1._pr + kappa)/tc

      do regime = 1, size(exponents)
         gamma = exponents(regime)
         model = JiLempeVolumeTranslation(base, [0.099_pr], [5.5_pr], [gamma])
         amplitude = model%cc(1)*5.5_pr*abs(slope)**gamma/0.35_pr

         do direction = 1, 2
            side = real(2*direction - 3, pr)

            do level = 1, 3
               h = side*0.02_pr/2._pr**(level - 1)
               call model%translation([1._pr], tc + h, c, CT=ct, CT2=ct2)

               ! First derivative at Tc: (c(Tc+h)-c(Tc))/h.
               ! Its leading term is -A sign(h) |h|^(gamma-1).
               secant(level) = (c - model%cc(1))/h
               expected = -amplitude*side*abs(h)**(gamma - 1._pr)

               call assert(abs(secant(level)/expected - 1._pr) < 0.03_pr, &
                  "Critical secant follows the predicted leading term")

               ! For gamma > 1, c_T(Tc)=0. Its derivative is tested
               ! through c_T(Tc+h)/h, whose leading power is gamma-2.
               gradient_secant(level) = ct/h
               expected = -amplitude*gamma*abs(h)**(gamma - 2._pr)

               call assert(abs(gradient_secant(level)/expected - 1._pr) < 0.03_pr, &
                  "Slope divided by distance follows the predicted leading term")

               ! Local differences never cross the cusp. They independently
               ! check both implemented derivatives near the singular point.
               delta = abs(h)*1.e-3_pr
               call model%translation([1._pr], tc + h + delta, c_plus, CT=ct_plus)
               call model%translation([1._pr], tc + h - delta, c_minus, CT=ct_minus)

               ! Subtracting nearly equal shifts loses precision, especially
               ! for gamma > 2 where CT approaches zero. Allow for roundoff
               ! in the values as well as relative finite-difference error.
               rounding_tolerance = 64._pr*epsilon(c)*max(abs(c_plus), abs(c_minus))/delta
               call assert(abs((c_plus-c_minus)/(2*delta) - ct) < &
                  1.e-4_pr*abs(ct) + rounding_tolerance, &
                  "First derivative near Tc agrees with local differences")

               call assert(abs(((ct_plus-ct_minus)/(2*delta) - ct2)/ct2) < 1.e-5_pr, &
                  "Second derivative near Tc agrees with local differences")
            end do

            ! Halving h multiplies the secant by 2^(1-gamma).
            expected = 2._pr**(1._pr - gamma)
            call assert(all(abs(secant(2:3)/secant(1:2) - expected) < 0.02_pr), &
               "First-derivative secants have the predicted convergence rate")

            select case (regime)
             case (1)
               call assert(all(abs(secant(2:3)) > abs(secant(1:2))), &
                  "gamma < 1: the first-derivative secants grow without settling")
             case (2)
               call assert(all(abs(secant(2:3)) < abs(secant(1:2))), &
                  "1 < gamma < 2: the first derivative tends to zero")
               call assert(all(abs(gradient_secant(2:3)) > abs(gradient_secant(1:2))), &
                  "1 < gamma < 2: the second-derivative quotient grows")
             case (3)
               call assert(all(abs(secant(2:3)) < abs(secant(1:2))), &
                  "gamma > 2: the first derivative tends to zero")
               call assert(all(abs(gradient_secant(2:3)) < abs(gradient_secant(1:2))), &
                  "gamma > 2: the second derivative tends to zero")
            end select

            if (gamma > 1._pr) then
               expected = 2._pr**(2._pr - gamma)
               call assert(all(abs(gradient_secant(2:3)/gradient_secant(1:2) - expected) < 0.02_pr), &
                  "Second-derivative quotients have the predicted convergence rate")
            end if
         end do
      end do
   end subroutine test_approach_to_critical

   subroutine test_peng_robinson()
      type(CubicEoS) :: base
      type(JiLempeVolumeTranslation) :: model
      real(pr) :: n(1)
      real(pr) :: volume
      real(pr) :: c
      real(pr) :: ct
      real(pr) :: c_plus
      real(pr) :: c_minus
      real(pr), parameter :: dt = 0.001_pr

      base = PengRobinson76([190.564_pr], [45.99_pr], [0.0115_pr])
      model = JiLempeVolumeTranslation(base, [0.099_pr], [5.5_pr], [1.95_pr])
      n = [1._pr]
      call base%volume(n, 45.99_pr, 190.564_pr, volume, "stable")

      call assert(abs(model%cc(1) - (volume-0.099_pr)) < 1.e-12_pr, "PR base critical volume")

      call model%translation(n, 250._pr, c, CT=ct)
      call model%translation(n, 250._pr + dt, c_plus)
      call model%translation(n, 250._pr - dt, c_minus)

      call assert(abs(ct - (c_plus-c_minus)/(2*dt)) < 1.e-11_pr, "PR alpha temperature derivative")
   end subroutine test_peng_robinson

   subroutine test_helmholtz()
      type(CubicEoS) :: base
      type(JiLempeVolumeTranslation) :: shifted
      class(ArModel), allocatable :: model
      real(pr) :: n(2)
      real(pr) :: ar
      real(pr) :: arv
      real(pr) :: art
      real(pr) :: art2
      real(pr) :: artv
      real(pr) :: arv2
      real(pr) :: arn(2)
      real(pr) :: arvn(2)
      real(pr) :: artn(2)
      real(pr) :: arn2(2, 2)
      real(pr) :: ar_num
      real(pr) :: arv_num
      real(pr) :: art_num
      real(pr) :: art2_num
      real(pr) :: artv_num
      real(pr) :: arv2_num
      real(pr) :: arn_num(2)
      real(pr) :: arvn_num(2)
      real(pr) :: artn_num(2)
      real(pr) :: arn2_num(2, 2)
      real(pr) :: c
      real(pr) :: ar_base
      real(pr) :: step
      integer :: i
      logical :: passed

      base = SoaveRedlichKwong([190.564_pr, 305.32_pr], [45.99_pr, 48.72_pr], [0.0115_pr, 0.0995_pr])
      shifted = JiLempeVolumeTranslation(base, [0.099_pr, 0.148_pr], [5.5_pr, 3.8_pr], [1.95_pr, 1.47_pr])
      model = shifted
      n = [1.5_pr, 0.7_pr]

      call shifted%translation(n, 400._pr, c)
      call base%residual_helmholtz(n, 0.8_pr+c, 400._pr, Ar=ar_base)
      call model%residual_helmholtz(n, 0.8_pr, 400._pr, Ar=ar, ArV=arv, ArT=art, &
         ArT2=art2, ArTV=artv, ArV2=arv2, Arn=arn, ArVn=arvn, ArTn=artn, Arn2=arn2)
      call assert(abs(ar-ar_base-sum(n)*R*400._pr*log(0.8_pr/(0.8_pr+c))) < 1.e-10_pr, &
         "Translated Helmholtz energy")

      call individual_ar_calls(model, n, 0.8_pr, 400._pr, passed)
      call assert(passed, "Individual Helmholtz outputs")

      ! First differences permit smaller steps than second differences.
      ! Use two scales, with absolute tolerances in each derivative's units.
      do i = 1, 2
         step = 1._pr/real(i, pr)
         call numeric_ar_derivatives(model, n, 0.8_pr, 400._pr, &
            d_n=step*1.e-5_pr, d_v=step*1.e-5_pr, d_t=step*0.005_pr, &
            Ar=ar_num, ArV=arv_num, ArT=art_num, Arn=arn_num)

         call assert(abs(arv - arv_num) < 5.e-9_pr, "Helmholtz volume derivative [bar]")
         call assert(abs(art - art_num) < 1.e-10_pr, "Helmholtz temperature derivative [bar L/K]")
         call assert(all(abs(arn - arn_num) < 5.e-9_pr), "Helmholtz amount derivatives [bar L/mol]")

         ! Larger steps balance truncation against cancellation in the Hessian.
         call numeric_ar_derivatives(model, n, 0.8_pr, 400._pr, &
            d_n=step*8.e-4_pr, d_v=step*2.e-4_pr, d_t=step*0.1_pr, &
            Ar=ar_num, ArT2=art2_num, ArTV=artv_num, ArV2=arv2_num, &
            ArVn=arvn_num, ArTn=artn_num, Arn2=arn2_num)

         call assert(abs(art2 - art2_num) < 1.e-9_pr, "Helmholtz TT derivative [bar L/K²]")
         call assert(abs(artv - artv_num) < 5.e-8_pr, "Helmholtz TV derivative [bar/K]")
         call assert(abs(arv2 - arv2_num) < 5.e-6_pr, "Helmholtz VV derivative [bar/L]")

         call assert(all(abs(arvn - arvn_num) < 2.e-6_pr), "Helmholtz Vn derivatives [bar/mol]")
         call assert(all(abs(artn - artn_num) < 2.e-8_pr), "Helmholtz Tn derivatives [bar L/(K mol)]")
         call assert(all(abs(arn2 - arn2_num) < 1.e-6_pr), "Helmholtz amount Hessian [bar L/mol²]")
      end do
   end subroutine test_helmholtz

   subroutine test_thermal_consistency()
      ! Temperatures are on opposite sides of both pure critical points.
      type(CubicEoS) :: base
      type(JiLempeVolumeTranslation) :: model
      real(pr) :: n(2)
      real(pr) :: T
      real(pr) :: ArT2
      real(pr) :: ArT_plus
      real(pr) :: ArT_minus
      real(pr) :: eq31
      real(pr) :: eq33(2, 2)
      real(pr) :: eq34(2)
      real(pr) :: eq36
      real(pr) :: eq37
      real(pr), parameter :: V = 0.8_pr
      real(pr), parameter :: dT = 0.01_pr
      integer :: i

      base = SoaveRedlichKwong([190.564_pr, 305.32_pr], [45.99_pr, 48.72_pr], [0.0115_pr, 0.0995_pr])
      model = JiLempeVolumeTranslation(base, [0.099_pr, 0.148_pr], [5.5_pr, 3.8_pr], [1.95_pr, 1.47_pr])
      n = [1.5_pr, 0.7_pr]

      do i = 1, 2
         if (i == 1) then
            T = 150._pr
         else
            T = 400._pr
         end if

         ! Differencing ArT avoids the cancellation of a second energy
         ! difference; ArT is also checked against energy differences at 400 K.
         call model%residual_helmholtz(n, V, T, ArT2=ArT2)
         call model%residual_helmholtz(n, V, T + dT, ArT=ArT_plus)
         call model%residual_helmholtz(n, V, T - dT, ArT=ArT_minus)

         call assert(abs(ArT2 - (ArT_plus - ArT_minus)/(2*dT)) < 1.e-10_pr, &
            "Helmholtz TT from differences of ArT [bar L/K²]")

         ! Michelsen and Mollerup's identities, at the same (n,V,T).
         call ar_consistency(model, n, V, T, eq31, eq33, eq34, eq36, eq37)

         call assert(abs(eq31) < 1.e-10_pr, "Consistency: Gibbs and fugacities")
         call assert(maxval(abs(eq33)) < 1.e-10_pr, "Consistency: symmetric fugacity derivatives")
         call assert(maxval(abs(eq34)) < 1.e-10_pr, "Consistency: Gibbs-Duhem")
         call assert(abs(eq36) < 1.e-10_pr, "Consistency: pressure derivative")
         call assert(abs(eq37) < 1.e-10_pr, "Consistency: temperature derivative and enthalpy")
      end do
   end subroutine test_thermal_consistency
end program test_ji_lempe_volume_translation
