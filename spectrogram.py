"""
Track a frequency that changes in time, the way frequency-chirping modes are
seen in plasma magnetic-fluctuation data.

1. Build a synthetic linear chirp with noise:
       s(t) = sin(2 pi (f0 t + beta t^2 / 2)) + noise,
   whose instantaneous frequency is f(t) = f0 + beta t.
   (The phase is the integral of the frequency; writing sin(2 pi f(t) t)
   instead would double the apparent chirp rate.)
2. Compute a spectrogram: FFTs of short, overlapping, Hann-windowed segments.
3. Follow the ridge (the loudest frequency in each segment) and fit a line.
   The fitted slope and intercept should recover beta and f0.

Trade-off: a longer segment gives finer frequency resolution (1 / T_seg)
but blurs how fast the frequency moves in time.

Run:  python spectrogram.py
"""

import numpy as np
from scipy.signal import spectrogram


def chirp(fs=2000.0, T=2.0, f0=50.0, beta=100.0, noise=0.5, seed=0):
    rng = np.random.default_rng(seed)
    t = np.arange(0, T, 1 / fs)
    s = np.sin(2 * np.pi * (f0 * t + 0.5 * beta * t**2)) + noise * rng.standard_normal(t.size)
    return t, s


def ridge(t, s, fs, nperseg=256, noverlap=192):
    f, tau, S = spectrogram(s, fs=fs, window="hann", nperseg=nperseg, noverlap=noverlap)
    return tau, f[np.argmax(S, axis=0)], (f, tau, S)


if __name__ == "__main__":
    fs, f0, beta = 2000.0, 50.0, 100.0
    t, s = chirp(fs=fs, f0=f0, beta=beta)
    tau, f_ridge, _ = ridge(t, s, fs)
    slope, intercept = np.polyfit(tau, f_ridge, 1)
    print(f"True chirp:   f(t) = {f0:.1f} + {beta:.1f} t  Hz")
    print(f"Spectrogram:  f(t) = {intercept:.1f} + {slope:.1f} t  Hz")
    print(f"Frequency resolution per segment: {fs / 256:.1f} Hz")
