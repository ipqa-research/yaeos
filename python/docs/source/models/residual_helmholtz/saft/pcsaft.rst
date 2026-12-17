PC-SAFT
=======

``PCSAFT(m, sigma, epsilon_k, kij=None)`` describes each component by a
segment count ``m`` (dimensionless), segment diameter ``sigma`` (angstrom),
and energy scale ``epsilon_k`` (K). These are model parameters, not the
operating temperature or a molecular diameter to enter in litres.

Keep all three arrays and the square ``kij`` matrix in the composition's
component order. Omitting ``kij`` sets it to zero. ``set_kij(i, j, value)``
uses Python component indices starting at zero.

To include A–B association, supply all four keyword arguments together.
Each array has one entry per component in the same order as ``m``.

* ``sites_a`` and ``sites_b`` are integer counts of equivalent sites per molecule.
  Only sites of opposite types can bond.
* ``epsilon_assoc`` is the association energy divided by Boltzmann's constant
  (K).
* ``kappa_assoc`` is the dimensionless association volume.

For a component without association sites in an associating mixture, use zero
for both site counts and both association parameters. Omit all four arguments
to skip association for the entire mixture. This implementation has no
dipolar or quadrupolar contribution.

After construction, ``volume`` returns L for the supplied moles, not mass
density; divide total moles by volume for mol/L. For property units and
phase-result interpretation see :doc:`/core`. Continue with the
:doc:`SAFT tutorial </tutorial/equations_of_state/saft_eos/saft_eos>`.

.. automodule:: yaeos.models.residual_helmholtz.saft.pcsaft
    :members:
    :undoc-members:
    :show-inheritance:
