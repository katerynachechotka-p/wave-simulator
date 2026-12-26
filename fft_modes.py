"""
Find the drum's normal-mode frequencies from a simulation and compare them
with theory.

1. Run drum2d.simulate for a long time and record u(t) at one probe point.
2. Take the FFT of that signal (Hann window to reduce leakage) and find peaks.
3. Refine each peak with a parabola through the three highest bins.
4. Compare with the exact modes of a square membrane with fixed edges,
       omega_mn = (c pi / L) sqrt(m^2 + n^2),
   and with the grid's own prediction (leapfrog + 5-point stencil),
       sin(omega dt / 2) = r sqrt(sin^2(m pi / 2N) + sin^2(n pi / 2N)),
   which includes numerical dispersion.
"""
import numpy as np

import drum2d


def spectrum(t, signal):
    dt = t[1] - t[0]
    w = np.hanning(len(signal))
    amp = np.abs(np.fft.rfft((signal - signal.mean()) * w))
    omega = 2 * np.pi * np.fft.rfftfreq(len(signal), dt)
    return omega, amp


def find_peaks(omega, amp, n_peaks=4, threshold=0.02):
    """Local maxima above threshold * max, refined with parabolic interpolation."""
    d = omega[1] - omega[0]
    idx = [i for i in range(1, len(amp) - 1)
           if amp[i] > amp[i - 1] and amp[i] > amp[i + 1] and amp[i] > threshold * amp.max()]
    peaks = []
    for i in idx[:n_peaks]:
        a, b, c = np.log(amp[i - 1]), np.log(amp[i]), np.log(amp[i + 1])
        shift = 0.5 * (a - c) / (a - 2 * b + c)
        peaks.append(omega[i] + shift * d)
    return np.array(peaks)


def exact_modes(L=1.0, c=1.0, n_max=4):
    modes = sorted({(np.pi * c / L) * np.hypot(m, n): (m, n)
                    for m in range(1, n_max + 1) for n in range(m, n_max + 1)}.items())
    return modes


def grid_omega(m, n, N, r, L=1.0, c=1.0):
    dt = r * (L / N) / c
    s = r * np.sqrt(np.sin(m * np.pi / (2 * N)) ** 2 + np.sin(n * np.pi / (2 * N)) ** 2)
    return 2 / dt * np.arcsin(s)


if __name__ == "__main__":
    N, r = 80, 0.5
    t, signal, _ = drum2d.simulate(r, n_steps=16000, N=N)
    omega, amp = spectrum(t, signal)
    peaks = find_peaks(omega, amp, n_peaks=8)
    print(f"Recorded T = {t[-1]:.1f} time units, frequency resolution {2*np.pi/t[-1]:.3f}")
    print(" mode    exact    grid     FFT     FFT vs grid")
    for w_exact, (m, n) in exact_modes()[:4]:
        w_grid = grid_omega(m, n, N, r)
        w_fft = peaks[np.argmin(np.abs(peaks - w_grid))]   # nearest measured peak
        print(f" ({m},{n})  {w_exact:7.4f}  {w_grid:7.4f}  {w_fft:7.4f}   {abs(w_fft - w_grid) / w_grid:.1e}")
