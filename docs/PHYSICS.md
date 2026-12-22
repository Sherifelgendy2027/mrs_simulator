# Physics of the FID model (Module 3)

**Audience:** you know spins, precession and T1/T2 relaxation, but not quantum mechanics.

## 1. One proton group
In the rotating frame of the transmitter (set to water, 4.7 ppm) a group of protons at chemical shift δ precesses at
the offset frequency

    Δf = (δ − δ_ref) · f0 ,     f0 = γ̄ · B0 = 42.577 MHz/T × 3 T = 127.73 MHz   (1 ppm = 127.73 Hz)

The Bloch equations for the transverse magnetization M_xy = M_x + i·M_y between RF pulses have the exact solution

    M_xy(t) = M_xy(0) · exp(−t/T2) · exp(i 2π Δf t)                     (2)

and for the longitudinal component  M_z(t) = M0 + (M_z(0) − M0)·exp(−t/T1)  (3).
Eq. 2 is the free induction decay (FID): a rotating vector that shrinks.

## 2. Initial amplitude A
The amplitude at the echo (t = 0 of acquisition) is

    A = c · nH · W_T1 · W_T2 · W_seq · M_J

* c — concentration [mM]; nH — number of equivalent protons (signal ∝ number of spins).
* W_T1 = sin α (1−E1) / (1 − cos α · E1), E1 = exp(−TR/T1): spoiled steady state after repeated excitations with flip α. (The Ernst angle, cos α = E1, maximises it.)
* W_T2 = exp(−TE/T2): transverse decay between excitation and echo.
* W_seq — pulse bookkeeping. PRESS: product sin²(β/2) of the two refocusing pulses (=1 for 180°). STEAM: ½·sin α₂·sin α₃·exp(−TM/T1) (half the signal is lost when one transverse component is stored along z during TM, and it relaxes with T1 there).
* M_J — J-coupling modulation (section 4).

**Chemical-shift phase before the echo is refocused:** in PRESS the 180° pulses reverse the phase accumulated from δ, and in STEAM the signal forms a stimulated echo, so the FID begins in phase at t = 0. Only the receiver's phase (unknown "scanner" offset, `RECEIVER_PHASE_RAD`) remains, and Module 4 removes it.

## 3. B0 inhomogeneity (T2*)
Within the voxel B0 is not perfectly uniform, so different spins precess at Δf + d, where d is drawn from a distribution of
FWHM `t2star_fwhm_hz` (Gaussian or Lorentzian). The measured signal is the ensemble average

    S(t) = (1/N) Σ_k exp(i 2π d_k t)                                     (4)

We use N = 300 Monte-Carlo samples. Eq. 4 is the same for every line, so it is computed once and multiplies the sum.
For a Gaussian d it equals exp(−2π²σ²t²) (a Gaussian envelope); together with T2 this gives an effective T2*:
1/T2* ≈ 1/T2 + π·FWHM (Lorentzian approximation).

## 4. J-coupling (weak-coupling approximation)
Protons on neighbouring carbons feel each other's spin (scalar coupling J, Hz). With n equivalent neighbours a line splits
into n+1 lines separated by J with Pascal-triangle weights (doublet 1:1, triplet 1:2:1, quartet 1:3:3:1).
During the echo time the coupled signal is also modulated; for a weakly coupled pair

    M_J = cos(π J TE)                                                     (5)

so lactate (J ≈ 6.9 Hz) is positive at short TE, ≈ 0 at TE ≈ 72 ms and **inverted at TE ≈ 1/J ≈ 144 ms**. Singlets (J = 0) have M_J = 1.
*Limitation:* strongly coupled systems (e.g. mI, NAA CH2 at 3 T) really need a density-matrix calculation (as FSL-MRS does); Eq. 5 is a teaching approximation.

## 5. Putting it together
    s(t) = e^{iφ0} · S(t) · Σ_metabolites Σ_groups Σ_lines  A · w_line · exp(−t/T2) · exp(i 2π (Δf + line offset) t)  + noise
The sum over lines is the Fourier series whose FFT is the spectrum. Noise is white Gaussian with σ set so that
SNR = (tallest peak height) / (noise std in the spectrum) = `noise_snr`; the spectral noise std is σ·√N.

## 6. Reconstruction
FFT (first point × 0.5), ppm = 4.7 + Δf/f0, zero-order phase φ0 = angle(Σ S) (maximises ∫Re S), ALS baseline, then peak area =
Σ Re S · Δν inside a ppm window.
