# Glossary

| Symbol / acronym | Meaning | Units / physical meaning |
|---|---|---|
| B0 | Static main magnetic field | tesla (T); 3 T in `config.py` |
| B1 | RF excitation field | μT; sets the flip angle (not modelled explicitly) |
| γ̄ (gamma-bar) | Gyromagnetic ratio / 2π of 1H | 42.577 MHz/T |
| f0 | Larmor frequency = γ̄·B0 | MHz (127.73 MHz at 3 T) |
| T1 | Longitudinal (spin–lattice) relaxation time | s; regrowth of Mz |
| T2 | Transverse (spin–spin) relaxation time | s; irreversible decay of Mxy |
| T2* | Effective transverse decay including B0 inhomogeneity (1/T2* = 1/T2 + 1/T2′) | s; sets the linewidth |
| TR | Repetition time between excitations | s |
| TE | Echo time, excitation to echo | s |
| TM | Mixing time in STEAM between 2nd and 3rd 90° | s |
| α, β | Excitation / refocusing flip angles | degrees |
| E1 | exp(−TR/T1) | dimensionless |
| δ | Chemical shift of a proton group relative to reference | ppm (1 ppm = 127.73 Hz at 3 T) |
| ppm | Parts per million of f0; field-independent frequency scale | dimensionless |
| J | Scalar (indirect) coupling constant between spins | Hz; splitting of multiplets |
| nH | Number of equivalent protons in a group | count; signal ∝ nH |
| FWHM | Full width at half maximum (of B0 distribution or of a line) | Hz |
| FID | Free induction decay: the complex time-domain signal | arbitrary units |
| FFT | Fast Fourier transform: converts FID to spectrum | – |
| SNR | Signal-to-noise ratio = peak height / noise std | dimensionless |
| ALS | Asymmetric least squares baseline estimation | – |
| PRESS | Point-RESolved Spectroscopy: 90°–180°–180° | single-voxel sequence |
| STEAM | STimulated Echo Acquisition Mode: 90°–90°–90° | single-voxel sequence |
| NAA | N-acetylaspartate; neuronal marker | 2.01 ppm singlet; ~10 mM healthy |
| Cr | Creatine (+phosphocreatine); energy metabolism | 3.03 and 3.93 ppm singlets |
| Cho | Choline-containing compounds; membrane turnover | 3.20 ppm singlet (9 H) |
| mI | myo-Inositol; glial marker | 3.5–4.1 ppm multiplets |
| Lac | Lactate; anaerobic glycolysis | 1.31 ppm doublet, J ≈ 6.9 Hz |
| φ0 | Zero-order phase | radians |
| c | Concentration | mM |
| MC | Monte-Carlo (random-sampling) ensemble | – |
