"""Module 3: FID simulation engine (weak-coupling approximation)."""
from __future__ import annotations

import logging
from dataclasses import dataclass, field
from math import comb

import numpy as np

import config
from phantom.models import ProtonGroup, Tissue
from sequence import B0Inhomogeneity, Sequence
from sim import bloch

log = logging.getLogger(__name__)


@dataclass
class FIDResult:
    """Simulated time-domain signal."""
    fid: np.ndarray              # complex FID
    time: np.ndarray             # [s]
    metadata: dict = field(default_factory=dict)


def multiplet_lines(group: ProtonGroup) -> tuple[np.ndarray, np.ndarray]:
    """Line offsets [Hz] and normalized weights (Pascal triangle) of a multiplet."""
    from phantom.models import MULTIPLETS
    n = MULTIPLETS[group.multiplicity]
    k = np.arange(n)
    offsets = (k - (n - 1) / 2.0) * group.j_hz
    w = np.array([comb(n - 1, i) for i in k], dtype=float)
    return offsets, w / w.sum()


def j_modulation(group: ProtonGroup, evolution_time_s: float) -> float:
    """Weak-coupling echo modulation cos(pi J t); singlets are unaffected."""
    if group.multiplicity == "singlet" or group.j_hz == 0:
        return 1.0
    return float(np.cos(np.pi * group.j_hz * evolution_time_s))


def larmor_mhz() -> float:
    """1H Larmor frequency [MHz] at the configured B0."""
    return config.GAMMA_BAR_MHZ_PER_T * config.B0_TESLA


def time_axis(n: int = config.N_POINTS, sw_hz: float = config.SPECTRAL_WIDTH_HZ) -> np.ndarray:
    """Sampling times [s]."""
    return np.arange(n) / sw_hz


def simulate(phantom: Tissue, sequence: Sequence,
             t2star_fwhm_hz: float = config.DEFAULT_T2STAR_FWHM_HZ,
             noise_snr: float | None = None, seed: int = 0,
             n_mc: int = config.N_MC_SAMPLES,
             b0_distribution: str = "gaussian",
             receiver_phase_rad: float = config.RECEIVER_PHASE_RAD) -> FIDResult:
    """Simulate the FID of ``phantom`` acquired with ``sequence``.

    Each proton-group line contributes
        A * exp(-t/T2) * exp(i 2 pi f t) * <exp(i 2 pi d t)>_B0
    with A = conc * nH * T1 weight * T2(TE) weight * pulse factor * J modulation,
    and the bracket the Monte-Carlo average over B0 offsets d (T2* broadening).
    Chemical-shift phase accumulated before the echo is refocused (PRESS 180s,
    STEAM echo), so the FID starts in phase at t = 0.
    """
    rng = np.random.default_rng(seed)
    n = config.N_POINTS
    t = time_axis(n)
    f0 = larmor_mhz()

    offsets = B0Inhomogeneity(t2star_fwhm_hz, b0_distribution).sample(n_mc, rng)
    # line-independent T2* envelope: ensemble average of dephasing
    envelope = np.exp(2j * np.pi * offsets[:, None] * t[None, :]).mean(axis=0)

    fid = np.zeros(n, dtype=complex)
    tj = sequence.j_evolution_time()
    for met, conc in phantom.components():
        amp_met = conc * sequence.amplitude_factor(met.t1_s, met.t2_s)
        for g in met.groups:
            amp = amp_met * g.n_protons * j_modulation(g, tj)
            line_off, line_w = multiplet_lines(g)
            base_hz = (g.shift_ppm - config.WATER_PPM) * f0
            for lo, lw in zip(line_off, line_w):
                fid += bloch.free_precession(amp * lw, base_hz + lo, t, met.t2_s)
    fid *= envelope
    fid *= np.exp(1j * receiver_phase_rad)

    sigma = 0.0
    if noise_snr is not None:
        if noise_snr <= 0:
            raise ValueError("noise_snr must be positive")
        w = fid.copy()
        w[0] *= config.FIRST_POINT_WEIGHT
        peak = np.abs(np.fft.fft(w)).max()
        # white noise sigma per component -> spectral noise std sigma*sqrt(N)
        sigma = peak / (noise_snr * np.sqrt(n))
        fid = fid + sigma * (rng.standard_normal(n) + 1j * rng.standard_normal(n))

    meta = {"sequence": sequence.name, "te_s": sequence.te, "tr_s": sequence.tr, "tm_s": sequence.tm,
            "phantom": phantom.key, "phantom_name": phantom.name, "snr": noise_snr,
            "seed": seed, "t2star_fwhm_hz": t2star_fwhm_hz, "n_mc": n_mc,
            "noise_sigma": sigma, "larmor_mhz": f0, "receiver_phase_rad": receiver_phase_rad,
            "dwell_s": float(t[1] - t[0])}
    log.info("simulated %s with %s (SNR=%s)", phantom.key, sequence.name, noise_snr)
    return FIDResult(fid=fid, time=t, metadata=meta)
