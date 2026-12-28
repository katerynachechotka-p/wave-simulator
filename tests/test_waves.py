"""
Checks on the 1D string and the 2D drum.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import drum2d  # noqa: E402
import string1d  # noqa: E402


def test_string_stable_below_cfl():
    _, _, amp = string1d.simulate(0.9, n_steps=1000)
    assert amp.max() < 1.1


def test_string_blows_up_above_cfl():
    with np.errstate(over="ignore", invalid="ignore"):
        _, _, amp = string1d.simulate(1.01, n_steps=1000)
    assert not np.isfinite(amp[-1]) or amp[-1] > 1e3


def test_pluck_splits_into_two_half_pulses():
    # d'Alembert: a pluck released from rest splits into two pulses of half height.
    _, _, amp = string1d.simulate(0.9, n_steps=60)
    assert abs(amp[-1] - 0.5) < 0.01


def test_string_is_exact_at_courant_number_one():
    # At r = 1 leapfrog reproduces the exact solution on the grid, so after one
    # period 2L/c (= 2N steps, counting the first half step) the shape returns.
    N = 200
    x = np.linspace(0, 1, N + 1)
    u0 = string1d.initial_pluck(x, 1.0)
    _, u, _ = string1d.simulate(1.0, n_steps=2 * N - 1, N=N)
    assert np.abs(u - u0).max() < 1e-12


def test_drum_cfl_limit_is_one_over_sqrt2():
    _, _, stable = drum2d.simulate(0.70, n_steps=1500)
    with np.errstate(over="ignore", invalid="ignore"):
        _, _, unstable = drum2d.simulate(0.71, n_steps=1500)
    assert stable.max() < 1.1
    assert not np.isfinite(unstable[-1]) or unstable[-1] > 1e3


def test_drum_edges_stay_fixed():
    u = drum2d.pluck(40)
    assert np.all(u[0, :] == 0) and np.all(u[-1, :] == 0)
    assert np.all(u[:, 0] == 0) and np.all(u[:, -1] == 0)


def test_fft_finds_fundamental_drum_mode():
    import fft_modes
    N, r = 80, 0.5
    t, signal, _ = drum2d.simulate(r, n_steps=16000, N=N)
    omega, amp = fft_modes.spectrum(t, signal)
    peaks = fft_modes.find_peaks(omega, amp, n_peaks=8)
    w11 = fft_modes.grid_omega(1, 1, N, r)
    assert np.min(np.abs(peaks - w11)) / w11 < 1e-3


def test_laplacian_eigenvalues_converge_at_second_order():
    import eigen_modes
    exact = np.pi * np.sqrt(2)                  # (1,1) mode, L = c = 1
    e40 = abs(eigen_modes.lowest_frequencies(40, k=1)[0] - exact)
    e80 = abs(eigen_modes.lowest_frequencies(80, k=1)[0] - exact)
    assert 3.5 < e40 / e80 < 4.5                # halving h divides the error by 4


def test_degenerate_modes_come_in_pairs():
    import eigen_modes
    w = eigen_modes.lowest_frequencies(40, k=3)
    assert abs(w[1] - w[2]) < 1e-8              # (1,2) and (2,1) share a frequency


def test_spectrogram_recovers_chirp_rate():
    import spectrogram
    t, s = spectrogram.chirp(fs=2000.0, f0=50.0, beta=100.0)
    tau, f_ridge, _ = spectrogram.ridge(t, s, 2000.0)
    slope, intercept = np.polyfit(tau, f_ridge, 1)
    assert abs(slope - 100.0) < 5.0
    assert abs(intercept - 50.0) < 5.0
