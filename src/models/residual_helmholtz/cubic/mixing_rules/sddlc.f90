module yaeos__models_ar_cubic_mixing_sddlc
   !! # Segmented density-dependent local-composition mixing rule
   !!
   !! # Description
   !! Implementation of the s-DDLC mixing rule, in which the attractive
   !! parameter depends on density, temperature, and composition through
   !! local-composition segment fractions.
   !! This model extends the temperature-dependent quadratic mixing rule with
   !! segment-size data and volume-dependent local compositions.
   !!
   !! # Examples
   !! ```fortran
   !! rule = sDDLC(k=k, k0=k0, tref=tref, l=l, q=q)
   !! call model%set_mixrule(rule)
   !! ```
   use yaeos__constants, only: pr, R
   use yaeos__models_ar_cubic_quadratic_mixing, only: QMRTD

   type, extends(QMRTD) :: sDDLC
      !! # sDDLC
      !! Segmented density-dependent local-composition mixing rule.
      !!
      !! # Description
      !! Extends `QMRTD` with segment-size data and a density-dependent local
      !! composition correction to the attractive mixture parameter.
      !!
      !! # Examples
      !! Initialize through the `sDDLC` constructor and install with
      !! `model%set_mixrule`.
      real(pr), allocatable :: q(:) !! Pure-component segment sizes \(q_i\)
   contains
      procedure :: Dmix => ddlc_Dmix
   end type sDDLC

   type :: PairSums
      !! Scalar sums \(\sum_{km} n_k n_m (\cdot)\) of \(F = \sum_{km} n_k n_m c_{km} E_{km}\)
      !! and of its derivatives with respect to \(S\), \(V\) and \(T\).
      real(pr) :: F = 0 !! \(F\).
      real(pr) :: FS = 0 !! \(\partial_S\).
      real(pr) :: FV = 0 !! \(\partial_V\).
      real(pr) :: FT = 0 !! \(\partial_T\).
      real(pr) :: FSS = 0 !! \(\partial^2_S\).
      real(pr) :: FVV = 0 !! \(\partial^2_V\).
      real(pr) :: FTT = 0 !! \(\partial^2_T\).
      real(pr) :: FTV = 0 !! \(\partial_T\partial_V\).
      real(pr) :: FSV = 0 !! \(\partial_S\partial_V\).
      real(pr) :: FST = 0 !! \(\partial_S\partial_T\).
   end type PairSums

   interface sDDLC
      module procedure :: init_sddlc
   end interface sDDLC

contains

   type(sDDLC) function init_sddlc(k, k0, tref, l, q) result(mixrule)
      !! # init_sddlc
      !!
      !! # Description
      !! Create a segmented density-dependent local-composition mixing rule.
      real(pr), intent(in) :: k(:, :) !! \(k_{ij}\) interaction matrix
      real(pr), intent(in) :: k0(:, :) !! \(k^0_{ij}\) matrix
      real(pr), intent(in) :: tref(:, :) !! Reference-temperature matrix \(T^{ref}_{ij}\) [K]
      real(pr), intent(in) :: l(:, :) !! \(l_{ij}\) matrix
      real(pr), intent(in) :: q(:) !! Segment sizes

      mixrule%k = k
      mixrule%k0 = k0
      mixrule%tref =  tref
      mixrule%l =  l
      mixrule%q =  q
      mixrule%is_D_ddlc = .true.
   end function init_sddlc

   subroutine ddlc_Dmix(&
      self, n, V, T, &
      ai, daidt, daidt2, &
      D, &
      dDdV, dDdT, dDdV2, dDdT2, dDi, dDdTV, dDidV, dDidT, dDij &
      )
      !! # ddlc_Dmix
      !!
      !! # Description
      !! s-DDLC D mixing rule including V, n, and T derivatives.
      !!
      !! The local-composition D is:
      !! \[
      !!   D = \frac{\sum_{ij} n_i n_j E_{ij}(V,T)\,a_{ij}(T)}{\Lambda(V,T,n)}
      !! \]
      !! where \(E_{ij} = \exp\!\left(\frac{a_{ij}\sum_k n_k q_k}{q_i q_j RTV}\right)\)
      !! and \(\Lambda = \sum_{ij} s_i s_j E_{ij}\), with segment fractions
      !! \(s_i = n_i q_i / \sum_k n_k q_k\).
      !!
      !! With \(S = \sum_k n_k q_k\), \(\Lambda = G/S^2\) and
      !! \(D = N S^2/G\), where \(N\) and \(G\) are sums of the form
      !! \(F = \sum_{km} n_k n_m c_{km}\,e^{x_{km}}\), with
      !! \(x_{km} = r_{km} S\), \(r_{km} = a_{km}/(q_k q_m RTV)\),
      !! \(c = a\) for \(N\) and \(c_{km} = q_k q_m\) for \(G\).
      !! Since \(E_{km}\) depends on the composition only through \(S\),
      !! the composition derivatives of \(F\) are
      !! \[
      !!   F_i = 2\sum_m n_m \phi_{im} + q_i F_S, \qquad
      !!   F_{ij} = 2\phi_{ij} + 2(q_j w_i + q_i w_j) + q_i q_j F_{SS},
      !! \]
      !! with \(\phi_{km} = c_{km} e^{x_{km}}\), \(w_i = \sum_m n_m \partial_S\phi_{im}\)
      !! and \(F_S\), \(F_{SS}\) the sums of \(n_k n_m\) times the
      !! \(S\)-derivatives of \(\phi\). The cost is \(O(n_c^2)\).
      class(sDDLC), intent(in)  :: self !! Mixing rule object.
      real(pr),            intent(in) :: n(:) !! Component mole amounts [mol]
      real(pr),            intent(in) :: V !! Total volume [L]
      real(pr),            intent(in) :: T !! Temperature [K]
      real(pr),            intent(in) :: ai(:) !! Pure-component attractive parameters \(a_i\)
      real(pr),            intent(in) :: daidt(:) !! \(da_i/dT\)
      real(pr),            intent(in) :: daidt2(:) !! \(d^2a_i/dT^2\)
      real(pr),            intent(out) :: D !! Mixture attractive parameter \(D\) [bar L^2]
      real(pr),            intent(out) :: dDdT !! \(\partial D/\partial T\)
      real(pr),            intent(out) :: dDdT2 !! \(\partial^2 D/\partial T^2\)
      real(pr),            intent(out) :: dDdV !! \(\partial D/\partial V\)
      real(pr),            intent(out) :: dDdV2 !! \(\partial^2 D/\partial V^2\)
      real(pr),            intent(out) :: dDdTV !! \(\partial^2 D/\partial T \partial V\)
      real(pr),            intent(out) :: dDi(:) !! \(\partial D/\partial n_i\)
      real(pr),            intent(out) :: dDidT(:) !! \(\partial^2 D/\partial T \partial n_i\)
      real(pr),            intent(out) :: dDidV(:) !! \(\partial^2 D/\partial V \partial n_i\)
      real(pr),            intent(out) :: dDij(:,:) !! \(\partial^2 D/\partial n_i \partial n_j\)

      integer :: i !! Component index.
      integer :: k !! Component index of a pair.
      integer :: m !! Component index of a pair.
      integer :: nc !! Number of components.
      real(pr) :: S !! Segment total \(S = \sum_k n_k q_k\).
      real(pr) :: S2 !! \(S^2\).
      real(pr) :: RTV !! \(RTV\).
      real(pr) :: qq !! \(q_k q_m\) of the current pair.
      real(pr) :: f !! Symmetry factor of the current pair (1 diagonal, 2 off-diagonal).

      real(pr) :: aij(size(n),size(n)) !! Pair attractive parameters \(a_{km}\).
      real(pr) :: daijdT(size(n),size(n)) !! \(da_{km}/dT\).
      real(pr) :: daijdT2(size(n),size(n)) !! \(d^2a_{km}/dT^2\).

      ! Exponent x = xS*S of the current pair and its derivatives
      real(pr) :: E !! \(E_{km} = e^{x_{km}}\).
      real(pr) :: xS !! \(x^S_{km} = \partial x_{km}/\partial S = a_{km}/(q_k q_m RTV)\).
      real(pr) :: xSV !! \(\partial x^S_{km}/\partial V\).
      real(pr) :: xST !! \(\partial x^S_{km}/\partial T\).
      real(pr) :: xV !! \(\partial x_{km}/\partial V\).
      real(pr) :: xVV !! \(\partial^2 x_{km}/\partial V^2\).
      real(pr) :: xT !! \(\partial x_{km}/\partial T\).
      real(pr) :: xTT !! \(\partial^2 x_{km}/\partial T^2\).
      real(pr) :: xTV !! \(\partial^2 x_{km}/\partial T\partial V\).

      ! Sums for the numerator N (c = a) and for G (c = q_k q_m)
      type(PairSums) :: sn !! Scalar sums of \(N\).
      type(PairSums) :: sg !! Scalar sums of \(G\).
      real(pr) :: phiN(size(n),size(n)) !! \(a_{km}E_{km}\).
      real(pr) :: phiG(size(n),size(n)) !! \(q_k q_m E_{km}\).
      real(pr) :: Ni(size(n)) !! \(\sum_m n_m \phi_{im}\) during the loop, then \(\partial N/\partial n_i\).
      real(pr) :: NSi(size(n)) !! \(\sum_m n_m \partial_S\phi_{im}\) of \(N\).
      real(pr) :: NVi(size(n)) !! \(\sum_m n_m \partial_V\phi_{im}\) of \(N\).
      real(pr) :: NTi(size(n)) !! \(\sum_m n_m \partial_T\phi_{im}\) of \(N\).
      real(pr) :: Gi(size(n)) !! \(\sum_m n_m \phi_{im}\) during the loop, then \(\partial G/\partial n_i\).
      real(pr) :: GSi(size(n)) !! \(\sum_m n_m \partial_S\phi_{im}\) of \(G\).
      real(pr) :: GVi(size(n)) !! \(\sum_m n_m \partial_V\phi_{im}\) of \(G\).
      real(pr) :: GTi(size(n)) !! \(\sum_m n_m \partial_T\phi_{im}\) of \(G\).

      nc = size(n)
      call self%aij(T, ai, daidt, daidt2, aij, daijdT, daijdT2)

      S = sum(n*self%q)
      S2 = S**2
      RTV = R*T*V

      Ni = 0; NSi = 0; NVi = 0; NTi = 0
      Gi = 0; GSi = 0; GVi = 0; GTi = 0

      do k = 1, nc
         do m = k, nc
            qq = self%q(k)*self%q(m)
            xS = aij(k, m)/(qq*RTV)
            xST = (daijdT(k, m) - aij(k, m)/T)/(qq*RTV)
            xSV = -xS/V
            E = exp(xS*S)
            xV = xSV*S
            xVV = 2*xS*S/V**2
            xT = xST*S
            xTT = (daijdT2(k, m) - 2*daijdT(k, m)/T + 2*aij(k, m)/T**2)/(qq*RTV)*S
            xTV = -xST*S/V
            f = 2
            if (k == m) f = 1

            call add_pair(aij(k, m), daijdT(k, m), daijdT2(k, m), sn, phiN, Ni, NSi, NVi, NTi)
            call add_pair(qq, 0._pr, 0._pr, sg, phiG, Gi, GSi, GVi, GTi)
         end do
      end do

      ! Composition gradients: F_i = 2 sum_m n_m phi_im + q_i F_S
      Ni = 2*Ni + self%q*sn%FS
      Gi = 2*Gi + self%q*sg%FS

      ! D = M/G with M = N S^2, and the quotient rule up to second order
      D = sn%F*S2/sg%F
      dDdV = (sn%FV*S2 - D*sg%FV)/sg%F
      dDdT = (sn%FT*S2 - D*sg%FT)/sg%F
      dDi = (Ni*S2 + sn%F*2*S*self%q - D*Gi)/sg%F

      dDdV2 = (sn%FVV*S2 - 2*dDdV*sg%FV - D*sg%FVV)/sg%F
      dDdT2 = (sn%FTT*S2 - 2*dDdT*sg%FT - D*sg%FTT)/sg%F
      dDdTV = (sn%FTV*S2 - dDdT*sg%FV - dDdV*sg%FT - D*sg%FTV)/sg%F
      dDidV = ((2*NVi + self%q*sn%FSV)*S2 + sn%FV*2*S*self%q &
         - dDdV*Gi - dDi*sg%FV - D*(2*GVi + self%q*sg%FSV))/sg%F
      dDidT = ((2*NTi + self%q*sn%FST)*S2 + sn%FT*2*S*self%q &
         - dDdT*Gi - dDi*sg%FT - D*(2*GTi + self%q*sg%FST))/sg%F
      do i = 1, nc
         ! F_ij = 2 phi_ij + 2 (q_j w_i + q_i w_j) + q_i q_j F_SS
         dDij(:, i) = ( &
            (2*phiN(:, i) + 2*(self%q(i)*NSi + self%q*NSi(i)) + self%q*self%q(i)*sn%FSS)*S2 &
            + Ni*2*S*self%q(i) + Ni(i)*2*S*self%q + sn%F*2*self%q*self%q(i) &
            - dDi*Gi(i) - dDi(i)*Gi &
            - D*(2*phiG(:, i) + 2*(self%q(i)*GSi + self%q*GSi(i)) + self%q*self%q(i)*sg%FSS) &
            )/sg%F
      end do

   contains

      subroutine add_pair(c, cT, cTT, sums, phi, u, wS, wV, wT)
         !! Add the current pair \((k, m)\) to the sums of
         !! \(F = \sum_{km} n_k n_m c_{km} E_{km}\).
         real(pr), intent(in) :: c !! Pair coefficient \(c_{km}\).
         real(pr), intent(in) :: cT !! \(dc_{km}/dT\).
         real(pr), intent(in) :: cTT !! \(d^2c_{km}/dT^2\).
         type(PairSums), intent(in out) :: sums !! Scalar sums.
         real(pr), intent(in out) :: phi(:, :) !! \(\phi_{km} = c_{km}E_{km}\).
         real(pr), intent(in out) :: u(:) !! \(\sum_m n_m \phi_{im}\).
         real(pr), intent(in out) :: wS(:) !! \(\sum_m n_m \partial_S\phi_{im}\).
         real(pr), intent(in out) :: wV(:) !! \(\sum_m n_m \partial_V\phi_{im}\).
         real(pr), intent(in out) :: wT(:) !! \(\sum_m n_m \partial_T\phi_{im}\).

         real(pr) :: p !! \(\phi\).
         real(pr) :: pS !! \(\partial_S\phi\).
         real(pr) :: pV !! \(\partial_V\phi\).
         real(pr) :: pT !! \(\partial_T\phi\).
         real(pr) :: w !! Weight \(f n_k n_m\).

         p = c*E
         pS = c*xS*E
         pV = c*xV*E
         pT = (cT + c*xT)*E
         phi(k, m) = p
         phi(m, k) = p

         w = f*n(k)*n(m)
         sums%F = sums%F + w*p
         sums%FS = sums%FS + w*pS
         sums%FV = sums%FV + w*pV
         sums%FT = sums%FT + w*pT
         sums%FSS = sums%FSS + w*c*xS**2*E
         sums%FVV = sums%FVV + w*c*(xV**2 + xVV)*E
         sums%FTT = sums%FTT + w*(cTT + 2*cT*xT + c*(xT**2 + xTT))*E
         sums%FTV = sums%FTV + w*(cT*xV + c*(xT*xV + xTV))*E
         sums%FSV = sums%FSV + w*c*(xSV + xS*xV)*E
         sums%FST = sums%FST + w*(cT*xS + c*(xST + xS*xT))*E

         u(k) = u(k) + p*n(m)
         wS(k) = wS(k) + pS*n(m)
         wV(k) = wV(k) + pV*n(m)
         wT(k) = wT(k) + pT*n(m)
         if (k /= m) then
            u(m) = u(m) + p*n(k)
            wS(m) = wS(m) + pS*n(k)
            wV(m) = wV(m) + pV*n(k)
            wT(m) = wT(m) + pT*n(k)
         end if
      end subroutine add_pair

   end subroutine ddlc_Dmix
end module yaeos__models_ar_cubic_mixing_sddlc
