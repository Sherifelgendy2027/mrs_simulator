"""B0 inhomogeneity: distribution of off-resonance offsets inside the voxel."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import config

_FWHM_TO_SIGMA = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))


@dataclass(frozen=True)
class B0Inhomogeneity:
    """Off-resonance offsets [Hz] with given FWHM; ``gaussian`` or ``lorentzian``."""
    fwhm_hz: float = config.DEFAULT_T2STAR_FWHM_HZ
    distribution: str = "gaussian"

    def sample(self, n: int, rng: np.random.Generator) -> np.ndarray:
        """Draw ``n`` off-resonance offsets [Hz]."""
        if self.fwhm_hz < 0:
            raise ValueError("fwhm_hz must be >= 0")
        if self.fwhm_hz == 0:
            return np.zeros(n)
        if self.distribution == "gaussian":
            return rng.normal(0.0, self.fwhm_hz * _FWHM_TO_SIGMA, n)
        if self.distribution == "lorentzian":
            x = rng.standard_cauchy(n) * (self.fwhm_hz / 2.0)
            lim = config.B0_CLIP_FWHM * self.fwhm_hz
            return np.clip(x, -lim, lim)
        raise ValueError(f"unknown distribution {self.distribution!r}")
