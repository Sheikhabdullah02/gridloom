"""Compare with the same networks solved in MATLAB with MATPOWER."""
import numpy as np
import pytest

from gridloom import capacitor_for, read, solve

SIXTEEN = [1, .992, 1.032, 1.019, 1.007, 1.012, 1.009, 1.022, 1.05, 1.037, 1.018, 1.01, 1.03, 1.005, .964, .844]
NO_LIMITS = [1, .996, 1.05, 1.032, 1.015, 1.023, 1.015, 1.026, 1.05, 1.039, 1.02, 1.012, 1.033, 1.008, .968, .849]
FIVE = [1, 1.05, .834, 1.019, .974]


@pytest.mark.parametrize("folder, base, limits, expected", [
    ("networks/16-bus", 100, True, SIXTEEN), ("networks/16-bus", 100, False, NO_LIMITS), ("networks/5-bus", 400, True, FIVE)])
def test_voltages_match_matpower(folder, base, limits, expected):
    V, _, _ = solve(*read(folder), base, limits)
    assert np.abs(V) == pytest.approx(expected, abs=0.0011)


def test_generator_stops_at_its_limit():
    buses, branches = read("networks/16-bus")
    _, made, held = solve(buses, branches, 100)
    assert held == [3] and made[2].imag == pytest.approx(0.8)


def test_capacitor_lifts_the_weak_bus():
    buses, branches = read("networks/16-bus")
    buses[15]["capacitor_pu"] = capacitor_for(buses, branches, 100, 16) / 100
    assert abs(solve(buses, branches, 100)[0][15]) == pytest.approx(1, abs=1e-6)


def test_an_overloaded_network_is_reported():
    buses, branches = read("networks/5-bus")
    buses[2]["p_load_mw"] *= 5
    with pytest.raises((RuntimeError, np.linalg.LinAlgError)):
        solve(buses, branches, 400)
