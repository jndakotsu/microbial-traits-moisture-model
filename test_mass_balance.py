"""Carbon must be conserved: L + C + B_Y + B_S + CO2 stays constant at every time step."""
import numpy as np
from model import simulate, Params


def test_carbon_is_conserved():
    for theta in (0.1, 0.3, 0.5, 0.8):
        for frac_Y in (0.0, 0.5, 1.0):
            t, y = simulate(theta, frac_Y)
            total = y.sum(axis=0)
            assert np.allclose(total, total[0], rtol=1e-7, atol=1e-7), (theta, frac_Y)


def test_nothing_goes_negative():
    for theta in (0.05, 0.4, 0.9):
        t, y = simulate(theta, 0.5)
        assert (y > -1e-9).all()


def test_identical_traits_give_no_composition_effect():
    """If both groups are identical, community composition cannot matter."""
    p = Params(cue_S=0.6, theta50_S=0.50)   # S made identical to Y
    co2 = [simulate(0.4, f, p)[1][4, -1] for f in (0.0, 0.5, 1.0)]
    assert np.ptp(co2) < 1e-6


if __name__ == "__main__":
    test_carbon_is_conserved(); test_nothing_goes_negative(); test_identical_traits_give_no_composition_effect()
    print("all tests passed")
