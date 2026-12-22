import numpy as np
import pytest

from sequence import PRESS, STEAM, B0Inhomogeneity, ernst_angle_deg, make_sequence, steady_state_factor


def test_press_timing_sums_to_te():
    s = PRESS(te=0.035)
    assert abs(s.te1 + s.te2 - 0.035) < 1e-12
    assert s.pulse_times()[0] == 0.0


def test_steam_defaults_and_pulses():
    s = STEAM(te=0.02, tm=0.03)
    assert s.flips_deg == (90.0, 90.0, 90.0)
    assert abs(s.pulse_times()[2] - 0.04) < 1e-12


def test_invalid_timing():
    with pytest.raises(ValueError):
        PRESS(tr=0.02, te=0.035)
    with pytest.raises(ValueError):
        make_sequence("fid")


def test_steady_state_and_ernst():
    assert abs(steady_state_factor(100.0, 1.0, 90.0) - 1.0) < 1e-9
    a = ernst_angle_deg(1.0, 1.0)
    assert steady_state_factor(1.0, 1.0, a) >= steady_state_factor(1.0, 1.0, 90.0)


def test_t2_weight_and_steam_half():
    p, s = PRESS(te=0.05), STEAM(te=0.05, tm=0.02)
    assert abs(p.t2_weight(0.05) - np.exp(-1)) < 1e-12
    assert s.coherence_factor(1e9) < 0.5 + 1e-9 and p.coherence_factor(1.0) == pytest.approx(1.0)


def test_describe_contains_name(capsys=None):
    assert "PRESS" in PRESS().describe(print_out=False) and "TM" in STEAM().describe(print_out=False)


def test_b0_distributions():
    rng = np.random.default_rng(0)
    x = B0Inhomogeneity(10.0).sample(20000, rng)
    fwhm = 2 * np.sqrt(2 * np.log(2)) * x.std()
    assert abs(fwhm - 10.0) < 0.3
    assert np.all(np.abs(B0Inhomogeneity(10.0, "lorentzian").sample(1000, rng)) <= 100.0)
    assert np.all(B0Inhomogeneity(0.0).sample(5, rng) == 0)
    with pytest.raises(ValueError):
        B0Inhomogeneity(5.0, "box").sample(3, rng)
