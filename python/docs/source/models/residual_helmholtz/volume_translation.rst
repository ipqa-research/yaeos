Volume translations
===================

For a worked comparison of the models and correlations, see the
:doc:`volume-translation notebook
</tutorial/equations_of_state/volume_translations>`.

Constant translation
--------------------

``ConstantVolumeTranslation`` wraps an existing residual Helmholtz model.
Provide one constant molar shift per component, in the same order as the base
model. The model copies the configured base EOS when constructed.

.. code-block:: python

   from yaeos import ConstantVolumeTranslation, PengRobinson76

   base = PengRobinson76([190.564, 305.32], [45.99, 48.72], [0.01142, 0.0995])
   # Illustrative shifts [L/mol], not fitted parameters.
   model = ConstantVolumeTranslation(base, [0.01, 0.02])
   volume = model.volume([0.8, 1.2], 1.0, 300.0, root="vapor")

Alternatively, calculate shifts without constructing a model using
``ConstantVolumeTranslation.psrk_correlation`` for SRK or
``ConstantVolumeTranslation.vtpr_correlation`` for PR76. Both accept
critical temperatures [K], critical pressures [bar], and experimental
critical molar volumes [L/mol], in component order:

.. code-block:: python

   tc = [190.564, 305.32]  # K
   pc = [45.99, 48.72]    # bar
   vc = [0.0986, 0.1455]  # L/mol
   shifts = ConstantVolumeTranslation.psrk_correlation(tc, pc, vc)

The caller chooses whether and how to apply the returned shifts. The PR76
correlation alone does not construct the full VTPR model.

For :math:`C=\sum_i n_i c_i`, the physical volume at fixed pressure and
temperature is the corresponding base volume minus :math:`C`. Inherited
property methods include the consistent residual Helmholtz correction.

Linear temperature-dependent translation
----------------------------------------

``LinearVolumeTranslation`` uses one intercept and temperature slope per
component: :math:`c_i(T)=a_i+b_iT`. Supply ``a`` in L/mol and ``b`` in
L/(mol K), in the base model's component order. The model copies the base EOS.

.. code-block:: python

   from yaeos import LinearVolumeTranslation, PengRobinson76

   base = PengRobinson76([190.564, 305.32], [45.99, 48.72], [0.01142, 0.0995])
   # Illustrative parameters, not fitted.
   model = LinearVolumeTranslation(base, [0.01, 0.02], [-1e-5, -2e-5])
   volume = model.volume([0.8, 1.2], 1.0, 300.0, root="vapor")

Slopes of either sign are accepted. Parameter choice matters: temperature
dependent shifts can introduce crossing isotherms. For a pure-fluid cubic EOS
with positive base thermal expansion, nonpositive slopes are sufficient to
avoid that crossover; positive slopes must be checked over the range of
interest. See Shi and Li (2016), doi:10.1016/j.fluid.2016.09.017.

Ji–Lempe translation
--------------------

``JiLempeVolumeTranslation`` copies a cubic EOS and uses its configured
alpha function. Supply critical molar volumes ``vc`` in L/mol, and one
dimensionless ``eta`` and ``gamma`` per component, in base-model order:

.. code-block:: python

   from yaeos import JiLempeVolumeTranslation, SoaveRedlichKwong

   base = SoaveRedlichKwong([190.564], [45.99], [0.0115])
   # Illustrative parameters, not a fitted correlation.
   model = JiLempeVolumeTranslation(base, [0.099], [5.5], [1.95])
   volume = model.volume([1.0], 1.0, 300.0, root="vapor")

The critical shift uses the base volume evaluated at each component's
stored critical temperature and pressure. The original correlation was
fitted to SRK; using another cubic uses its alpha function and is not the
original SRK fit.

To estimate ``eta`` and ``gamma`` from experimental critical properties,
use ``srk_correlation`` for an SRK base or ``vtpr_correlation`` for a PR76
base. Both return **two** arrays, not the critical shifts:

The SRK correlation is from Ji and Lempe (1997), *Fluid Phase Equilibria*
130, 49–63. The PR76-oriented correlation is from Ahlers and Gmehling (2001),
*Fluid Phase Equilibria* 191, 177–188.

.. code-block:: python

   tc = [190.564]  # K
   pc = [45.99]    # bar
   vc = [0.099]    # L/mol, critical molar volume

   eta, gamma = JiLempeVolumeTranslation.srk_correlation(tc, pc, vc)
   base = SoaveRedlichKwong(tc, pc, [0.0115])
   model = JiLempeVolumeTranslation(base, vc, eta, gamma)

Both methods require positive finite critical properties in equally sized
one-dimensional arrays. ``vtpr_correlation`` evaluates its equations without
enforcing bounds on the resulting parameters. Check the returned values:
constructing the model requires nonnegative ``eta`` and positive ``gamma``.
Despite its name, this method returns Ji–Lempe parameters; it neither returns
the constant VTPR shifts nor constructs a complete VTPR model.

The absolute value can make temperature derivatives undefined at a zero of
:math:`\alpha_i(T/T_{c,i})-T/T_{c,i}`, including the critical temperature.
The implementation does not smooth or replace the formula at such points.
Temperature-dependent translations can also cause isotherm crossings; check
physical behavior over the range of interest.

.. automodule:: yaeos.models.residual_helmholtz.volume_translation
   :members:
   :show-inheritance:
