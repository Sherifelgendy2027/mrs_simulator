"""Closed-form Bloch-equation solutions used by the engine.

We do NOT integrate RF pulses numerically. Between pulses the Bloch equations
have exact solutions (free precession + relaxation), which is all we need:
    Mxy(t) = Mxy(0) exp(-t/T2) exp(i 2 pi df t)
    Mz(t)  = M0 + (Mz(0) - M0) exp(-t/T1)
"""
from __future__ import annotations

import numpy as np


def free_precession(mxy0: complex, offset_hz: float, t: np.ndarray, t2: float) -> np.ndarray:
    """Transverse magnetization (complex) under off-resonance ``offset_hz`` and T2 decay."""
    return mxy0 * np.exp(-t / t2) * np.exp(2j * np.pi * offset_hz * t)


def longitudinal_recovery(mz0: float, t: np.ndarray | float, t1: float, m0: float = 1.0):
    """T1 recovery of Mz toward equilibrium M0."""
    return m0 + (mz0 - m0) * np.exp(-np.asarray(t) / t1)


def steady_state_mz_before_pulse(tr: float, t1: float, flip_deg: float) -> float:
    """Mz just before the pulse in a spoiled steady state: (1-E1)/(1-cos(a)E1)."""
    e1 = np.exp(-tr / t1)
    return float((1 - e1) / (1 - np.cos(np.deg2rad(flip_deg)) * e1))
