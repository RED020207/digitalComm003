import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import find_peaks

# Parameters
f1 = 5.0          # Hz
f2 = 12.0         # Hz
fmax = max(f1, f2)
T = 2.0           # duration (seconds)
N_cont = 5000     # number of points for continuous-time simulation
t_cont = np.linspace(0, T, N_cont)
x_cont = np.sin(2*np.pi*f1*t_cont) + 0.5*np.sin(2*np.pi*f2*t_cont)

# Sampling frequencies to test
fs_cases = [30.0, 24.0, 15.0]   # >2fmax, =2fmax, <2fmax

def sinc_interp(t_recon, x_samples, t_samples, fs):
    """
    Reconstruct continuous signal from samples using sinc interpolation.
    t_recon : array of times to reconstruct
    x_samples: sampled values
    t_samples: sample times (n/fs)
    fs: sampling frequency
    """
    Ts = 1.0 / fs
    x_recon = np.zeros_like(t_recon)
    for i, t in enumerate(t_recon):
        # compute sinc kernel for all samples
        arg = (t - t_samples) / Ts
        # handle arg=0 to avoid division by zero
        with np.errstate(divide='ignore', invalid='ignore'):
            sinc_vals = np.sinc(arg)   # numpy.sinc is sin(pi*x)/(pi*x)
        # sum over samples
        x_recon[i] = np.sum(x_samples * sinc_vals)
    return x_recon

def plot_case(fs):
    Ts = 1.0 / fs
    # sample the continuous signal
    t_samples = np.arange(0, T, Ts)
    x_samples = np.sin(2*np.pi*f1*t_samples) + 0.5*np.sin(2*np.pi*f2*t_samples)
    
    # Reconstruction times (high resolution, same as t_cont)
    t_recon = t_cont
    x_recon = sinc_interp(t_recon, x_samples, t_samples, fs)
    
    # Original signal at reconstruction times (for comparison)
    x_orig_recon = np.sin(2*np.pi*f1*t_recon) + 0.5*np.sin(2*np.pi*f2*t_recon)
    
    # Compute reconstruction error
    error = x_recon - x_orig_recon
    mse = np.mean(error**2)
    
    # Frequency spectrum of the sampled signal via FFT
    N = len(x_samples)
    # zero-pad to get smoother spectrum
    N_fft = 4096
    X = np.fft.fft(x_samples, N_fft)
    freq = np.fft.fftfreq(N_fft, d=Ts)
    # take positive frequencies
    pos_idx = freq >= 0
    freq_pos = freq[pos_idx]
    mag_pos = np.abs(X[pos_idx])
    
    # Find peaks in the spectrum (for aliasing detection)
    peaks, _ = find_peaks(mag_pos, height=0.1)  # adjust height threshold
    peak_freqs = freq_pos[peaks]
    peak_mags = mag_pos[peaks]
    # sort by magnitude descending
    sorted_idx = np.argsort(peak_mags)[::-1]
    peak_freqs = peak_freqs[sorted_idx]
    peak_mags = peak_mags[sorted_idx]
    
    # Identify aliased frequency: if fs < 2*fmax, then an alias appears at |f - k*fs|
    # We can find the highest peak that is not at f1 or f2 (or their harmonics)
    # But we'll just print the detected peaks and mention the expected alias.
    # For simplicity, we'll compute theoretical alias for f2 if aliased.
    alias_freq_theory = None
    if fs < 2*fmax:
        # f2 is the highest frequency, check if it's aliased
        # Find integer k such that |f2 - k*fs| is minimal and less than fs/2
        k = round(f2 / fs)
        alias = abs(f2 - k*fs)
        if alias < fs/2 and alias > 0.1:
            alias_freq_theory = alias
    
    # Create figure
    fig, axs = plt.subplots(2, 2, figsize=(12, 8))
    fig.suptitle(f'fs = {fs} Hz  ({"Above" if fs>2*fmax else "Equal to" if fs==2*fmax else "Below"} Nyquist rate)', fontsize=14)
    
    # 1. Original and sampled signal
    axs[0,0].plot(t_cont, x_cont, 'b-', label='Original (continuous)')
    axs[0,0].stem(t_samples, x_samples, linefmt='r-', markerfmt='ro', basefmt=' ', label='Samples')
    axs[0,0].set_xlabel('Time (s)')
    axs[0,0].set_ylabel('Amplitude')
    axs[0,0].set_title('Original and Sampled Signal')
    axs[0,0].legend()
    axs[0,0].grid(True)
    
    # 2. Reconstructed vs original
    axs[0,1].plot(t_recon, x_orig_recon, 'b-', label='Original')
    axs[0,1].plot(t_recon, x_recon, 'g--', label='Reconstructed (sinc)')
    axs[0,1].set_xlabel('Time (s)')
    axs[0,1].set_ylabel('Amplitude')
    axs[0,1].set_title('Reconstruction vs Original')
    axs[0,1].legend()
    axs[0,1].grid(True)
    
    # 3. Magnitude spectrum
    axs[1,0].plot(freq_pos, mag_pos, 'k-')
    axs[1,0].set_xlim(0, fs/2 * 1.5)  # show up to Nyquist
    axs[1,0].set_xlabel('Frequency (Hz)')
    axs[1,0].set_ylabel('Magnitude')
    axs[1,0].set_title('Magnitude Spectrum (positive frequencies)')
    axs[1,0].grid(True)
    # Mark theoretical frequencies
    for f in [f1, f2]:
        axs[1,0].axvline(x=f, color='r', linestyle='--', alpha=0.5)
    if alias_freq_theory is not None:
        axs[1,0].axvline(x=alias_freq_theory, color='orange', linestyle=':', label='Alias (theoretical)')
    # Mark detected peaks
    for fp in peak_freqs[:3]:
        if fp > 0.5:  # avoid DC
            axs[1,0].axvline(x=fp, color='g', linestyle=':', alpha=0.7)
    axs[1,0].legend(['Spectrum', 'f1', 'f2', 'Alias'] if alias_freq_theory is not None else ['Spectrum', 'f1', 'f2'])
    
    # 4. Reconstruction error
    axs[1,1].plot(t_recon, error, 'r-')
    axs[1,1].set_xlabel('Time (s)')
    axs[1,1].set_ylabel('Error')
    axs[1,1].set_title(f'Reconstruction Error (MSE = {mse:.4f})')
    axs[1,1].grid(True)
    
    plt.tight_layout()
    plt.show()
    
    # Print some info
    print(f"Sampling frequency fs = {fs} Hz")
    print(f"  Nyquist rate = {2*fmax} Hz")
    if fs >= 2*fmax:
        print("  Sampling theorem satisfied: no aliasing expected.")
    else:
        print("  Sampling theorem violated: aliasing expected.")
    if alias_freq_theory is not None:
        print(f"  Theoretical alias for f2={f2} Hz at {alias_freq_theory:.2f} Hz (with fs={fs} Hz).")
    else:
        print("  No clear alias frequency identified.")
    print(f"  Reconstruction MSE = {mse:.6f}\n")

# Run for each case
for fs in fs_cases:
    plot_case(fs)