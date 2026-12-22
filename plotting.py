"""Plot helpers (not unit-tested)."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import config  # noqa: E402
from recon import MRSResult  # noqa: E402


def plot_spectrum(ax, res: MRSResult, title: str) -> None:
    """Spectrum with labelled peaks and ground-truth text box."""
    ax.plot(res.ppm, res.spectrum.real, lw=0.8, color="k")
    for p in res.peaks:
        ax.annotate(p.label, (p.ppm, p.height), xytext=(0, 6), textcoords="offset points",
                    ha="center", fontsize=6, rotation=90)
    ax.set_xlim(*config.PLOT_PPM_RANGE)
    ax.set_xlabel("chemical shift (ppm)")
    ax.set_ylabel("intensity (a.u.)")
    ax.set_title(f"{title}  (SNR={res.snr:.0f})", fontsize=10)
    txt = "Truth [mM]\n" + "\n".join(f"{k}: {v:g}" for k, v in res.truth.items())
    ax.text(0.98, 0.97, txt, transform=ax.transAxes, va="top", ha="right", fontsize=8,
            bbox=dict(boxstyle="round", fc="w", ec="gray"))
    ax.set_ylim(top=res.spectrum.real.max() * 1.35)
