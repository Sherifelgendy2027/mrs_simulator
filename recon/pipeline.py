"""Module 4: FID -> spectrum -> phase/baseline -> peaks, areas, SNR."""
from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.signal import find_peaks

import config
from phantom import load_metabolites
from phantom.models import Tissue
from sim.engine import FIDResult

log = logging.getLogger(__name__)


@dataclass
class Peak:
    ppm: float
    height: float
    label: str


@dataclass
class MRSResult:
    ppm: np.ndarray
    spectrum: np.ndarray                 # complex, phase- and baseline-corrected
    peaks: list[Peak]
    snr: float
    truth: dict[str, float]              # ground-truth concentrations [mM]
    areas: dict[str, float] = field(default_factory=dict)
    n_protons: dict[str, int] = field(default_factory=dict)
    baseline: np.ndarray | None = None
    phase_rad: float = 0.0
    metadata: dict = field(default_factory=dict)


def fid_to_spectrum(fid: np.ndarray) -> np.ndarray:
    """FFT with first-point correction; returns spectrum ordered low->high frequency."""
    f = np.array(fid, dtype=complex)
    f[0] *= config.FIRST_POINT_WEIGHT
    return np.fft.fftshift(np.fft.fft(f))


def ppm_axis(n: int, dwell_s: float, larmor_mhz: float,
             ref_ppm: float = config.WATER_PPM) -> np.ndarray:
    """ppm axis: carrier (0 Hz) sits at ``ref_ppm`` (water, 4.7 ppm)."""
    freq = np.fft.fftshift(np.fft.fftfreq(n, d=dwell_s))
    return ref_ppm + freq / larmor_mhz


def phase_correct_zero_order(spec: np.ndarray) -> tuple[np.ndarray, float]:
    """Zero-order autophase: choose phi that maximises the integral of the real part.

    For absorptive lines the integral of Re(S e^{-i phi}) is maximal when
    phi = angle(sum S) (= phase of the first FID point). Returns (spectrum, phi).
    """
    phi = float(np.angle(np.sum(spec)))
    return spec * np.exp(-1j * phi), phi


def als_baseline(y: np.ndarray, lam: float = config.ALS_LAMBDA, p: float = config.ALS_P,
                 n_iter: int = config.ALS_ITERATIONS) -> np.ndarray:
    """Eilers-Boelens asymmetric least-squares baseline."""
    n = len(y)
    d = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(n, n - 2))
    pen = lam * d.dot(d.T)
    w = np.ones(n)
    z = np.zeros(n)
    for _ in range(n_iter):
        z = spsolve((sparse.diags(w) + pen).tocsc(), w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return z


def window_mask(ppm: np.ndarray, window: tuple[float, float]) -> np.ndarray:
    lo, hi = sorted(window)
    return (ppm >= lo) & (ppm <= hi)


def noise_std(ppm: np.ndarray, real_spec: np.ndarray,
              region: tuple[float, float] = config.NOISE_REGION_PPM) -> float:
    """Std of the real spectrum in a signal-free region."""
    return float(np.std(real_spec[window_mask(ppm, region)]))


def compute_snr(ppm: np.ndarray, real_spec: np.ndarray,
                region: tuple[float, float] = config.NOISE_REGION_PPM) -> float:
    """SNR = tallest peak height / noise RMS (signal-free region)."""
    rms = max(noise_std(ppm, real_spec, region), config.SNR_FLOOR_RMS)
    return float(np.max(real_spec) / rms)


def integrate_window(ppm: np.ndarray, real_spec: np.ndarray, window: tuple[float, float],
                     df_hz: float) -> float:
    """Peak area (sum x Hz spacing) inside a ppm window."""
    return float(np.sum(real_spec[window_mask(ppm, window)]) * df_hz)


def pick_peaks(ppm: np.ndarray, real_spec: np.ndarray, noise: float, tissue: Tissue | None = None,
               max_label_dist_ppm: float = 0.08) -> list[Peak]:
    """Find peaks above threshold and label with the nearest known proton group."""
    thr = max(config.PEAK_MIN_SNR * noise, config.PEAK_MIN_FRACTION * real_spec.max())
    # search both signs so inverted (J-modulated) peaks are found too
    idx = np.concatenate([find_peaks(s, height=thr, prominence=thr)[0] for s in (real_spec, -real_spec)])
    mets = tissue.metabolites if tissue is not None else load_metabolites()
    known = [(g.shift_ppm, f"{m.name} {g.label}") for m in mets.values() for g in m.groups]
    peaks = []
    for i in idx:
        d, lab = min(((abs(ppm[i] - s), name) for s, name in known))
        peaks.append(Peak(float(ppm[i]), float(real_spec[i]), lab if d <= max_label_dist_ppm else "?"))
    return sorted(peaks, key=lambda p: -p.ppm)


def reconstruct(result: FIDResult, tissue: Tissue | None = None,
                ref_ppm: float = config.WATER_PPM, baseline: bool = False) -> MRSResult:
    """Full reconstruction: FFT, ppm axis, phase, ALS baseline, peaks, areas, SNR."""
    meta = result.metadata
    spec = fid_to_spectrum(result.fid)
    ppm = ppm_axis(len(spec), meta["dwell_s"], meta["larmor_mhz"], ref_ppm)
    spec, phi = phase_correct_zero_order(spec)
    base = als_baseline(spec.real) if baseline else np.zeros(len(spec))
    spec = spec - base
    # ALS sits on the lower noise envelope; re-zero using the signal-free region
    spec = spec - np.mean(spec.real[window_mask(ppm, config.NOISE_REGION_PPM)])
    real = spec.real
    df = 1.0 / (len(spec) * meta["dwell_s"])
    snr = compute_snr(ppm, real)
    peaks = pick_peaks(ppm, real, noise_std(ppm, real), tissue)
    areas = {m: integrate_window(ppm, real, w, df) for m, w in config.INTEGRATION_WINDOWS.items()}
    truth = dict(tissue.concentrations_mM) if tissue else {}
    nh: dict[str, int] = {}
    if tissue:
        for m, w in config.INTEGRATION_WINDOWS.items():
            nh[m] = sum(g.n_protons for g in tissue.metabolites[m].groups
                        if w[0] <= g.shift_ppm <= w[1])
    return MRSResult(ppm, spec, peaks, snr, truth, areas, nh, base, phi, dict(meta))
