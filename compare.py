"""Side-by-side comparison figure + table: ``python compare.py --seed 0``."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt

import config
from pipeline import TISSUE_KEYS, format_table, run_tissue, table_rows
from plotting import plot_spectrum


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--snr", type=float, default=config.DEFAULT_NOISE_SNR)
    ap.add_argument("--outdir", default=str(config.OUTPUT_DIR))
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    runs = {k: run_tissue(k, a.seed, a.snr) for k in TISSUE_KEYS}
    fig = plt.figure(figsize=(16, 9))
    gs = fig.add_gridspec(2, 3, height_ratios=[3, 2])
    cell_text = []
    for i, k in enumerate(TISSUE_KEYS):
        fid, res = runs[k]
        plot_spectrum(fig.add_subplot(gs[0, i]), res, fid.metadata["phantom_name"])
        print(format_table(fid.metadata["phantom_name"], res))
    for m in config.INTEGRATION_WINDOWS:
        row = [m]
        for k in TISSUE_KEYS:
            r = next(x for x in table_rows(runs[k][1]) if x[0] == m)
            row += [f"{r[1]:.1f}", f"{r[2]:.1f}"]
        cell_text.append(row)
    ax = fig.add_subplot(gs[1, :])
    ax.axis("off")
    cols = ["Metabolite"] + [f"{t} {c}" for t in TISSUE_KEYS for c in ("truth mM", "area")]
    tbl = ax.table(cellText=cell_text, colLabels=cols, loc="center")
    tbl.scale(1, 1.6)
    fig.tight_layout()
    fig.savefig(out / "comparison.png", dpi=150)
    with open(out / "comparison_table.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        w.writerows(cell_text)
    print(f"\nSaved {out/'comparison.png'} and comparison_table.csv")


if __name__ == "__main__":
    main()
