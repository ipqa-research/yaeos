import pytest

from yaeos import PCSAFT


def test_association_iteration_limits():
    # Unlike sites on different components associate only in the mixture.
    segments = ([1.0, 1.5], [3.6, 3.8], [150.0, 200.0])
    association = dict(
        sites_a=[1, 0],
        sites_b=[0, 1],
        epsilon_assoc=[800.0, 800.0],
        kappa_assoc=[0.03, 0.03],
    )
    state = ([0.4, 0.6], 1.0, 300.0)
    bare = PCSAFT(*segments)
    default = PCSAFT(*segments, **association)
    energy = default.helmholtz_residual_vt(*state)
    assert energy < bare.helmholtz_residual_vt(*state)
    assert (default.fixed_point_iterations, default.newton_iterations) == (
        50,
        50,
    )

    for fixed_point, newton in [(2, 20), (50, 0)]:
        model = PCSAFT(
            *segments,
            **association,
            fixed_point_iterations=fixed_point,
            newton_iterations=newton,
        )
        assert model.helmholtz_residual_vt(*state) == pytest.approx(
            energy, rel=1e-10
        )
