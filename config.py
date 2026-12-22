"""Central configuration: every physics / numerical constant lives here or in phantoms.yaml."""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent
PHANTOM_FILE = ROOT / "phantom" / "phantoms.yaml"
OUTPUT_DIR = ROOT / "outputs"

# --- Scanner / spectral acquisition ---------------------------------------
GAMMA_BAR_MHZ_PER_T = 42.577478   # 1H gyromagnetic ratio / 2*pi  [MHz/T]
B0_TESLA = 3.0                    # main field [T]
WATER_PPM = 4.7                   # carrier (transmitter) reference [ppm]
SPECTRAL_WIDTH_HZ = 2000.0        # receiver bandwidth [Hz]  (~15.7 ppm at 3 T)
N_POINTS = 4096                   # complex samples in the FID
RECEIVER_PHASE_RAD = 0.4          # unknown zero-order phase of the "scanner" [rad]

# --- Sequence defaults -----------------------------------------------------
DEFAULT_TR_S = 2.0
DEFAULT_TE_S = 0.035
DEFAULT_TM_S = 0.020              # STEAM mixing time
PRESS_TE1_FRACTION = 0.3          # first inter-pulse spacing / TE (asymmetric PRESS)
FLIP_EXCITATION_DEG = 90.0
FLIP_REFOCUS_DEG = 180.0

# --- Simulation ------------------------------------------------------------
DEFAULT_T2STAR_FWHM_HZ = 5.0      # B0 inhomogeneity FWHM [Hz]
N_MC_SAMPLES = 300                # Monte-Carlo ensemble size for B0 offsets
B0_CLIP_FWHM = 10.0               # clip Lorentzian offsets to +- this many FWHM
DEFAULT_NOISE_SNR = 100.0         # SNR used by main.py / compare.py
SNR_FLOOR_RMS = 1e-12             # avoids divide-by-zero on noiseless spectra
FIRST_POINT_WEIGHT = 0.5          # FFT first-point correction (avoids DC offset)

# --- Reconstruction --------------------------------------------------------
NOISE_REGION_PPM = (7.0, 11.0)    # signal-free region for noise RMS
ALS_LAMBDA = 1e7                  # asymmetric least squares smoothness
ALS_P = 0.01                      # ALS asymmetry
ALS_ITERATIONS = 10
PEAK_MIN_SNR = 5.0                # peak picking threshold (x noise RMS)
PEAK_MIN_FRACTION = 0.02          # ... or this fraction of max height
PLOT_PPM_RANGE = (4.5, 0.5)

# Integration windows [ppm] for each metabolite (low, high)
INTEGRATION_WINDOWS = {
    "NAA": (1.85, 2.15),
    "Lac": (1.15, 1.45),
    "Cr": (2.90, 3.12),
    "Cho": (3.12, 3.30),
    "mI": (3.40, 3.72),
}
