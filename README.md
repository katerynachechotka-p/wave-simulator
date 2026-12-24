
# Wave Equation Simulator

Finite-difference simulation of the wave equation

$$
\frac{\partial^2 u}{\partial t^2} = c^2 \nabla^2 u ,
$$

validated against analytic normal modes with FFT and eigenvalue analysis.

## Plan
- [ ] 2D square drum with fixed edges: pluck it and animate the motion
- [ ] FFT validation: record the motion at one point and compare spectral peaks with $\omega_{mn} = \frac{c\pi}{L}\sqrt{m^2 + n^2}$
- [ ] Eigenvalue cross-check: diagonalize the 2D Laplacian (same $D_2$ stencil as my [QHO solver](https://github.com/katerynachechotka-p/qho-solver)) and compare with the FFT peaks
- [ ] Spectrogram analysis of a synthetic chirping signal with noise, a basic tool for detecting frequency-chirping modes in plasma experiments

## Status
In progress: 1D string and 2D drum done. `python string1d.py` and `python drum2d.py` show the CFL limits (r ≤ 1 on the string, r ≤ 1/√2 on the drum); `python -m pytest tests` runs 6 tests. Next: FFT validation of the drum's normal modes.
