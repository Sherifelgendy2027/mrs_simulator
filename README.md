# MRS Tissue-Profile Simulator (Healthy Brain · High-Grade Glioma · Acute Ischemia)

A self-contained, numpy-only simulator of ¹H magnetic resonance spectroscopy (MRS) at 3 T. It builds numerical
tissue phantoms, models PRESS/STEAM acquisitions with B0 inhomogeneity, simulates the FID, and reconstructs
spectra (FFT, phase, baseline, peak picking, SNR) with ground truth for comparison.
Course project: *Simulating Tissue Metabolite Profiles* (see the project spec PDF; analysis reference: FSL-MRS, Clarke et al., MRM 2021).

> **Design choice:** the spec names MRS-Sim / FSL-MRS / PyGAMMA. This project implements the physics from scratch
> with numpy (weak-coupling model + closed-form Bloch solutions) so it installs anywhere; `fsl-mrs`/`pygamma` are **not** required.

## Physics background (1–2 sentences each)
* **B0** – static magnetic field (3 T); sets the Larmor frequency f0 = 127.73 MHz for ¹H.
* **T1** – time for longitudinal magnetization to recover; controls saturation at short TR.
* **T2** – irreversible loss of transverse magnetization from spin–spin interaction.
* **T2\*** – faster apparent decay because B0 varies over the voxel; gives the observed linewidth.
* **TR** – time between excitations (T1 weighting).  **TE** – excitation-to-echo time (T2 weighting).
* **TM** – mixing time in STEAM when magnetization is stored along z.
* **Chemical shift (δ)** – electrons shield nuclei, shifting resonance by a field-independent fraction (ppm), which identifies the molecule.
* **J-coupling** – through-bond spin–spin coupling that splits peaks into multiplets (Hz) and modulates them with TE.

Derivation: [`docs/PHYSICS.md`](docs/PHYSICS.md). Symbols: [`docs/GLOSSARY.md`](docs/GLOSSARY.md).

## Installation
```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```
Python 3.10+. Pinned versions in `requirements.txt` are those the code was run with (numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2, pyyaml 6.0.3).

## Quickstart
```bash
python main.py --seed 0          # healthy.png, glioma.png, ischemia.png + terminal tables
python compare.py --seed 0       # comparison.png + comparison_table.csv
pytest                           # unit tests (add --cov=. for coverage)
```
```python
from phantom import load_phantom
from sequence import PRESS
from sim import simulate
from recon import reconstruct
t = load_phantom("glioma")
fid = simulate(t, PRESS(te=0.035), t2star_fwhm_hz=5, noise_snr=100, seed=0)
res = reconstruct(fid, t); print(res.snr, res.areas)
```

## Walkthrough of the modules
**Module 1 – `phantom/`.** `phantoms.yaml` lists mM concentrations (NAA, Cr, Cho, mI, Lac) per tissue with literature citations
in comments, and for every metabolite its proton groups (δ, multiplicity, J, nH) plus T1/T2. `load_phantom(key)` returns frozen
dataclasses (`Tissue`, `Metabolite`, `ProtonGroup`). Concentrations are representative, not patient data.

**Module 2 – `sequence/`.** `PRESS` (90-180-180) and `STEAM` (90-90-90, TM) objects hold TR, TE, TM and flip angles, compute
T1 steady-state, T2(TE) and pulse-efficiency weights, and print an ASCII timing diagram via `.describe()`.
`B0Inhomogeneity(fwhm_hz, "gaussian"|"lorentzian")` draws off-resonance offsets.

**Module 3 – `sim/`.** `simulate(phantom, sequence, t2star_fwhm_hz, noise_snr, seed) -> FIDResult(fid, time, metadata)` sums every
proton-group line (multiplet splitting, J modulation, T2 decay, chemical-shift precession), averages over a Monte-Carlo B0
ensemble (300 samples), then adds Gaussian noise scaled to the requested SNR. `sim/bloch.py` holds the closed-form Bloch solutions.

**Module 4 – `recon/`.** FFT (first-point corrected) → ppm axis (water = 4.7 ppm) → zero-order autophase → ALS baseline →
peak picking/labelling → window integration (`config.INTEGRATION_WINDOWS`) → SNR (tallest peak / noise std in 7–11 ppm).
Returns `MRSResult(ppm, spectrum, peaks, snr, truth, areas, …)`.

## Reading the terminal table
`ratio* = area / (truth · nH)` normalised to Cr. Ideal = 1; deviations come from physics we deliberately model: T2/T1 differences, J modulation
(Lac ≈ 0.65, mI ≈ 0.45 at TE = 35 ms), and window truncation/overlap. Low-concentration peaks (e.g. mI in glioma) are noisy at SNR 100.

## Known limitations
No full RF-pulse Bloch integration, no density-matrix treatment of strongly coupled spins, no water or macromolecule/lipid signal, same T1/T2 in all tissues, ALS baseline can slightly distort wide peaks.
