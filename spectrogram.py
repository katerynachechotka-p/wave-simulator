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

