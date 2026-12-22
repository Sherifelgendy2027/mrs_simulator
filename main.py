"""Run the full pipeline for the three tissues: ``python main.py --seed 0``."""
from __future__ import annotations

import argparse
import logging

import matplotlib.pyplot as plt

import config
from pipeline import TISSUE_KEYS, format_table, run_tissue
from plotting import plot_spectrum
from sequence import make_sequence


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--snr", type=float, default=config.DEFAULT_NOISE_SNR)
    ap.add_argument("--sequence", choices=["press", "steam"], default="press")
    ap.add_argument("--te", type=float, default=config.DEFAULT_TE_S, help="echo time [s]")
    ap.add_argument("--outdir", default=str(config.OUTPUT_DIR))
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO if a.verbose else logging.WARNING)
    config.OUTPUT_DIR.mkdir(exist_ok=True)
    from pathlib import Path
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    make_sequence(a.sequence, te=a.te).describe()
    for key in TISSUE_KEYS:
        fid, res = run_tissue(key, a.seed, a.snr, a.sequence, a.te)
        fig, ax = plt.subplots(figsize=(8, 4.5))
        plot_spectrum(ax, res, fid.metadata["phantom_name"])
        fig.tight_layout()
        fig.savefig(out / f"{key}.png", dpi=150)
        plt.close(fig)
        print(format_table(fid.metadata["phantom_name"], res))
    print(f"\nFigures saved to {out}")


if __name__ == "__main__":
    main()
