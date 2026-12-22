import numpy as np

import config
from phantom import load_phantom
from sequence import PRESS, STEAM
from sim import j_modulation, multiplet_lines, simulate
from sim.bloch import free_precession, longitudinal_recovery, steady_state_mz_before_pulse


def test_multiplet_weights():
    from phantom.models import ProtonGroup
    off, w = multiplet_lines(ProtonGroup("t", 1, "triplet", 7.0, 2))
    assert np.allclose(w, [0.25, 0.5, 0.25]) and np.allclose(off, [-7, 0, 7])


def test_lactate_inverts_at_te_1_over_j():
    from phantom.models import ProtonGroup
    g = ProtonGroup("CH3", 1.31, "doublet", 7.0, 3)
    assert j_modulation(g, 1 / 7.0) < -0.99 and j_modulation(g, 0.0) == 1.0


def test_bloch_helpers():
    t = np.array([0.0, 0.1])
    assert abs(free_precession(1.0, 0.0, t, 0.1)[1] - np.exp(-1)) < 1e-12
    assert abs(longitudinal_recovery(0.0, 1.0, 1.0) - (1 - np.exp(-1))) < 1e-12
    assert 0 < steady_state_mz_before_pulse(1.0, 1.0, 90.0) < 1


def test_fid_shape_metadata_and_determinism():
    t = load_phantom("healthy")
    a = simulate(t, PRESS(), noise_snr=50, seed=3)
    b = simulate(t, PRESS(), noise_snr=50, seed=3)
    c = simulate(t, PRESS(), noise_snr=50, seed=4)
    assert a.fid.shape == (config.N_POINTS,) and np.iscomplexobj(a.fid)
    assert np.array_equal(a.fid, b.fid) and not np.array_equal(a.fid, c.fid)
    assert a.metadata["seed"] == 3 and a.metadata["sequence"] == "PRESS" and a.metadata["phantom"] == "healthy"


def test_signal_scales_with_concentration_and_t2():
    t = load_phantom("healthy")
    f1 = simulate(t, PRESS(te=0.03)).fid
    f2 = simulate(t, PRESS(te=0.12)).fid
    assert abs(f1[0]) > abs(f2[0])          # longer TE -> more T2 loss
    assert abs(simulate(t, STEAM(te=0.03)).fid[0]) < abs(f1[0])  # STEAM loses half


def test_t2star_broadening_decays_faster():
    t = load_phantom("healthy")
    narrow = simulate(t, PRESS(), t2star_fwhm_hz=1.0).fid
    broad = simulate(t, PRESS(), t2star_fwhm_hz=20.0).fid
    assert np.abs(broad[400:]).sum() < np.abs(narrow[400:]).sum()


def test_bad_snr():
    import pytest
    with pytest.raises(ValueError):
        simulate(load_phantom("healthy"), PRESS(), noise_snr=0)
