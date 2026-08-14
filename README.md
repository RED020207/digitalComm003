# Sampling, Aliasing, and Reconstruction

This digital experiment illustrates the core concepts of sampling theory, aliasing, and signal reconstruction using sinc interpolation. The code is implemented in Python using NumPy and Matplotlib, and is designed to be executed in a single Google Colab cell.

## Objectives
- **Verify the Sampling Theorem**: The Nyquist–Shannon sampling theorem states that a bandlimited signal can be perfectly reconstructed from its samples if the sampling frequency \(f_s\) is greater than twice the highest frequency component \(f_{\text{max}}\). We test this with three cases: \(f_s > 2f_{\text{max}}\), \(f_s = 2f_{\text{max}}\), and \(f_s < 2f_{\text{max}}\).
- **Visualize Aliasing**: When the sampling condition is violated, high-frequency components fold back into the low-frequency range, creating aliases. We observe this in both the time-domain reconstruction and the frequency spectrum.
- **Demonstrate Sinc Reconstruction**: Ideal reconstruction uses an infinite series of sinc functions. We implement a finite approximation to reconstruct the original signal from its samples.
- **Quantify Reconstruction Error**: The mean squared error (MSE) between the original and reconstructed signals is computed. It is expected to be near zero when \(f_s > 2f_{\text{max}}\) and significant when aliasing occurs.

## Theoretical Background

### Sampling Theorem
A continuous-time signal \(x(t)\) with no frequency components above \(f_{\text{max}}\) can be recovered exactly from its samples \(x[n] = x(nT_s)\) if the sampling interval \(T_s = 1/f_s\) satisfies

\[
f_s > 2 f_{\text{max}}.
\]

The minimum sampling rate \(2f_{\text{max}}\) is called the **Nyquist rate**. If \(f_s\) is too low, the spectra of the shifted copies overlap, causing aliasing.

### Aliasing
When a signal is sampled at a rate \(f_s\), its spectrum becomes periodic with period \(f_s\):

\[
X_s(f) = \sum_{k=-\infty}^{\infty} X(f - k f_s).
\]

If \(f_s < 2f_{\text{max}}\), the copies overlap. A frequency component at \(f_0\) will appear as an alias at

\[
f_{\text{alias}} = |f_0 - m f_s|
\]

for the integer \(m\) that brings the frequency into the baseband \([0, f_s/2]\). In our experiment, we choose \(f_1 = 5\) Hz and \(f_2 = 12\) Hz, so \(f_{\text{max}} = 12\) Hz. With \(f_s = 15\) Hz (< 24 Hz), the component at 12 Hz aliases to \(|12 - 15| = 3\) Hz.

### Sinc Interpolation
The ideal reconstruction formula is

\[
x(t) = \sum_{n=-\infty}^{\infty} x[n] \, \text{sinc}\!\left(\frac{t - nT_s}{T_s}\right),
\]

where \(\text{sinc}(u) = \sin(\pi u)/(\pi u)\). In practice, we use a finite number of samples, which introduces boundary errors. The reconstruction quality improves with more samples.

## Implementation Details

The code defines the test signal

\[
x(t) = \sin(2\pi f_1 t) + 0.5\sin(2\pi f_2 t),
\]

with \(f_1 = 5\) Hz and \(f_2 = 12\) Hz. The continuous-time signal is simulated using a dense time grid (5000 points over 2 seconds). Three sampling frequencies are tested:

- \(f_s = 30\) Hz (\(> 2f_{\text{max}} = 24\) Hz) – **above Nyquist** (no aliasing)
- \(f_s = 24\) Hz (\(= 2f_{\text{max}}\)) – **equal to Nyquist** (borderline, aliasing may appear due to phase issues)
- \(f_s = 15\) Hz (\(< 2f_{\text{max}}\)) – **below Nyquist** (aliasing expected)

For each case, the following steps are performed:

1. **Sampling**: The signal is sampled at times \(t = n/f_s\) within the interval \([0, T]\).
2. **Reconstruction**: The sampled signal is passed through a sinc interpolator to obtain values on the original dense time grid.
3. **Error Computation**: The reconstruction error is the difference between the reconstructed signal and the true signal. The mean squared error (MSE) is reported.
4. **Spectral Analysis**: The FFT of the sampled signal is computed (with zero‑padding for smoother display). Peaks in the magnitude spectrum are detected to identify the original components and any aliases.
5. **Visualization**: Four plots are generated for each case:
   - Original continuous signal with sample points (stem plot).
   - Comparison between the original signal and the sinc‑reconstructed waveform.
   - Magnitude spectrum (positive frequencies) with vertical lines marking \(f_1\), \(f_2\), and the theoretical alias (if any).
   - Reconstruction error over time.

## Results and Discussion

- **Above Nyquist (\(f_s = 30\) Hz)**: The reconstruction matches the original almost perfectly (MSE very small). The spectrum shows only the two original frequencies (5 and 12 Hz) and their mirror images, with no aliases.

- **Equal to Nyquist (\(f_s = 24\) Hz)**: Although the Nyquist condition is met in the strict sense (\(f_s = 2f_{\text{max}}\)), reconstruction may still exhibit small errors because the band is only half the sampling rate, and the sampling phase affects the ability to reconstruct sinusoids at exactly \(f_s/2\). In practice, perfect reconstruction requires \(f_s > 2f_{\text{max}}\). The MSE is larger than in the above‑Nyquist case.

- **Below Nyquist (\(f_s = 15\) Hz)**: The 12 Hz component aliases to 3 Hz, which is clearly visible in the spectrum and causes severe distortion in the reconstructed waveform. The MSE is orders of magnitude larger.

## How to Run the Code

1. Copy the entire Python script into a single cell of a Google Colab notebook (or any Python environment with NumPy, Matplotlib, and SciPy installed).
2. Execute the cell. The code will produce three figures, each corresponding to one sampling frequency.
3. Observe the plots and the printed MSE values and alias frequency detections.

## Dependencies

- Python 3.6+
- NumPy
- Matplotlib
- SciPy (for peak detection; can be replaced with a custom peak finder if needed)

All required libraries are pre‑installed in Google Colab.

## Conclusion

This experiment demonstrates the critical importance of the Nyquist–Shannon sampling theorem in signal processing. When the sampling rate exceeds twice the highest signal frequency, perfect reconstruction is achievable via sinc interpolation. Violating the theorem leads to aliasing, which distorts the signal and cannot be removed by simple interpolation. The provided code offers a hands‑on way to visualize these phenomena.
