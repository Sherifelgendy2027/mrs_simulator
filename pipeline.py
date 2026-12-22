"""High-level helpers shared by main.py and compare.py."""
from __future__ import annotations

import config
from phantom import load_phantom, load_phantoms
from recon import MRSResult, reconstruct
from sequence import make_sequence
from sim import FIDResult, simulate

TISSUE_KEYS = ("healthy", "glioma", "ischemia")


def run_tissue(key: str, seed: int = 0, snr: float | None = config.DEFAULT_NOISE_SNR,
               seq_kind: str = "press", te: float = config.DEFAULT_TE_S,
               fwhm_hz: float = config.DEFAULT_T2STAR_FWHM_HZ) -> tuple[FIDResult, MRSResult]:
    """Simulate + reconstruct one tissue."""
    tissue = load_phantom(key)
    seq = make_sequence(seq_kind, te=te)
    fid = simulate(tissue, seq, t2star_fwhm_hz=fwhm_hz, noise_snr=snr, seed=seed)
    return fid, reconstruct(fid, tissue)


def table_rows(res: MRSResult) -> list[tuple[str, float, float, float | None, float | None]]:
    """(metabolite, truth mM, area, area/(mM*nH), that relative to Cr)."""
    cr = res.areas["Cr"] / (res.truth["Cr"] * res.n_protons["Cr"])
    rows = []
    for m in config.INTEGRATION_WINDOWS:
        t, a, n = res.truth[m], res.areas[m], res.n_protons[m]
        per = a / (t * n) if t > 0 else None
        rows.append((m, t, a, per, per / cr if per is not None else None))
    return rows


def format_table(title: str, res: MRSResult) -> str:
    """Terminal table: metabolite | truth | area | ratio (area per mM*proton, normalised to Cr)."""
    lines = [f"\n{title}  (SNR={res.snr:.1f})",
             f"{'metabolite':<11}{'truth (mM)':>11}{'peak area':>14}{'ratio*':>9}",
             "-" * 45]
    for m, t, a, _, rel in table_rows(res):
        r = f"{rel:9.2f}" if rel is not None else f"{'n/a':>9}"
        lines.append(f"{m:<11}{t:>11.1f}{a:>14.2f}{r}")
    lines.append("*ratio = area/(truth*n_protons) normalised to Cr; 1.0 = ideal up to T1/T2/J effects")
    return "\n".join(lines)
