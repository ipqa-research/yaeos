module yaeos__equilibria_boundaries_phase_envelopes_px3
   !! # Three-phase PX envelopes
   !! Three-phase boundary at fixed temperature while pressure and feed composition vary.
   !!
   !! # Description
   !! Convenience interface to [[px_envelope]] with two main phases (x and y)
   !! and an incipient one (w).
   !!
   !! # Examples
   !! ```fortran
   !! env = px_envelope_3ph(model, z0, zi, T, x0, y0, w0, beta0, P0, a0, ns0, dS0, points)
   !! print *, env%alpha, env%points%P, envelope_status_name(env%status)
   !! ```
   use yaeos__constants, only: pr
   use yaeos__models_ar, only: ArModel
   use yaeos__equilibria_boundaries_phase_envelopes_mp_px, only: PXEnvelMP, px_envelope

   implicit none

   private

   public :: px_envelope_3ph

contains

   type(PXEnvelMP) function px_envelope_3ph(&
      model, z0, zi, T, x0, y0, w0, beta0, P0, a0, ns0, dS0, &
      points &
      ) result(envelope)
      !! # px_envelope_3ph
      !! Trace a three-phase pressure-composition envelope at fixed temperature.
      !!
      !! # Description
      !! The feed varies as \(z = \alpha z_i + (1-\alpha) z_0\) and is split in
      !! the phases x and y, \(z = \beta y + (1-\beta) x\), in equilibrium with
      !! the incipient phase w. The line is traced by [[px_envelope]] with the
      !! stable volume root of each phase. In each of the returned points
      !! `x_l(1, :)` is x, `x_l(2, :)` is y and `betas` is
      !! \([1-\beta, \beta]\).
      class(ArModel), intent(in) :: model !! Residual Helmholtz model.
      real(pr), intent(in) :: z0(:) !! Original fluid composition.
      real(pr), intent(in) :: zi(:) !! Other fluid composition.
      real(pr), intent(in) :: T !! Temperature [K].
      real(pr), intent(in) :: x0(:) !! Initial composition of phase x.
      real(pr), intent(in) :: y0(:) !! Initial composition of phase y.
      real(pr), intent(in) :: w0(:) !! Initial composition of phase w.
      real(pr), intent(in) :: beta0 !! Initial fraction \(\beta\) of phase y.
      real(pr), intent(in) :: P0 !! Initial pressure [bar].
      real(pr), intent(in) :: a0 !! Initial \(\alpha\).
      integer, intent(in) :: ns0
      !! Index of the first specified variable in
      !! \(X=[\ln K^x_i, \ln K^y_i, \ln P, \alpha, \beta]\), with \(K^x=x/w\),
      !! \(K^y=y/w\).
      real(pr), intent(in) :: dS0 !! First step of the specified variable.
      integer, intent(in) :: points !! Maximum number of points.

      integer :: nc !! Number of components.
      integer :: ns !! `ns0` in the order of variables of [[px_envelope]].

      nc = size(z0)

      ! px_envelope: X = [lnKx, lnKy, 1 - beta, beta, lnP, alpha]
      ns = ns0
      if (ns0 == 2*nc + 1) ns = 2*nc + 3
      if (ns0 == 2*nc + 2) ns = 2*nc + 4
      if (ns0 == 2*nc + 3) ns = 2*nc + 2

      envelope = px_envelope(&
         model, z0, zi, np=2, T=T, x_l0=transpose(reshape([x0, y0], [nc, 2])), &
         w0=w0, betas0=[1 - beta0, beta0], P0=P0, alpha0=a0, &
         ns0=ns, dS0=dS0, beta_w=0._pr, points=points)
   end function px_envelope_3ph
end module yaeos__equilibria_boundaries_phase_envelopes_px3
