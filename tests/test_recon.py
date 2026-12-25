import numpy as np

import config
from phantom import load_phantom
from pipeline import run_tissue, table_rows
from recon import (als_baseline, compute_snr, fid_to_spectrum, integrate_window, noise_std,
                   phase_correct_zero_order, ppm_axis, reconstruct)
from sequence import PRESS
from sim import simulate


def test_ppm_axis():
    ppm = ppm_axis(4096, 1 / 2000.0, 127.73)
    assert abs(ppm[np.argmin(np.abs(ppm - 4.7))] - 4.7) < 0.01
    assert np.all(np.diff(ppm) > 0)
    assert abs((ppm[-1] - ppm[0]) - 2000.0 / 127.73) < 0.02


def test_fft_peak_position():
    n, dt, f0 = 4096, 1 / 2000.0, 127.73
    t = np.arange(n) * dt
    fid = np.exp(2j * np.pi * (2.01 - 4.7) * f0 * t) * np.exp(-t / 0.1)
    spec = fid_to_spectrum(fid)
    ppm = ppm_axis(n, dt, f0)
    assert abs(ppm[np.argmax(spec.real)] - 2.01) < 0.02


def test_phase_correction_recovers_phase():
    n = 4096
    t = np.arange(n) / 2000.0
    fid = np.exp(2j * np.pi * 100 * t - t / 0.1) * np.exp(1j * 0.7)
    spec, phi = phase_correct_zero_order(fid_to_spectrum(fid))
    assert abs(phi - 0.7) < 1e-6 and abs(spec.imag.sum()) < 1e-6 * spec.real.sum()


def test_als_baseline_follows_slope():
    x = np.linspace(0, 1, 1000)
    y = 5 * x + np.exp(-((x - 0.5) / 0.01) ** 2) * 10
    b = als_baseline(y, lam=1e5)
    assert abs(b[100] - 0.5) < 0.2 and b[500] < 5


def test_snr_and_integration():
    ppm = np.linspace(0, 12, 6000)
    rng = np.random.default_rng(0)
    y = rng.normal(0, 1, ppm.size)
    y += 100 * np.exp(-((ppm - 2) / 0.02) ** 2)
    assert abs(noise_std(ppm, y) - 1.0) < 0.15
    assert 70 < compute_snr(ppm, y) < 130
    assert integrate_window(ppm, y * 0 + 1, (1, 2), 1.0) > 0


def test_noiseless_snr_ge_50():
    _, res = run_tissue("healthy", snr=None)
    assert res.snr >= 50


def test_snr_scales_with_noise_level_within_5pct():
    s50 = run_tissue("healthy", seed=2, snr=50)[1].snr
    s100 = run_tissue("healthy", seed=2, snr=100)[1].snr
    assert abs(s100 / s50 - 2.0) / 2.0 < 0.05
    assert abs(s100 - 100) / 100 < 0.12


def test_phase_recovered_in_full_pipeline():
    t = load_phantom("healthy")
    res = reconstruct(simulate(t, PRESS(), receiver_phase_rad=-0.8), t)
    assert abs(res.phase_rad + 0.8) < 1e-6


def test_tissue_signatures():
    h = run_tissue("healthy", seed=0)[1]
    g = run_tissue("glioma", seed=0)[1]
    i = run_tissue("ischemia", seed=0)[1]
    assert h.areas["NAA"] > h.areas["Cho"] * 0.8 and abs(h.areas["Lac"]) < 0.1 * h.areas["NAA"]
    assert g.areas["Cho"] / g.areas["NAA"] > 1.0 and g.areas["Lac"] > 0.3 * g.areas["NAA"]
    assert i.areas["Lac"] > 0.3 * i.areas["NAA"] and i.areas["NAA"] < h.areas["NAA"]
    lac = [p for p in i.peaks if abs(p.ppm - 1.31) < 0.05]
    assert lac and lac[0].label.startswith("Lac")
    top = max(h.peaks, key=lambda p: p.height)
    assert top.label.startswith("NAA")


def test_table_rows_and_truth():
    res = run_tissue("glioma", snr=None)[1]
    rows = table_rows(res)
    assert [r[0] for r in rows] == list(config.INTEGRATION_WINDOWS)
    assert res.truth["Cho"] == 5.0
    assert abs(dict((r[0], r[4]) for r in rows)["Cr"] - 1.0) < 1e-9


def test_lactate_is_inverted_at_te_144ms():
    t = load_phantom("ischemia")
    res = reconstruct(simulate(t, PRESS(te=0.144)), t)
    assert res.areas["Lac"] < 0
    assert any(p.label == "Lac CH3" and p.height < 0 for p in res.peaks)
