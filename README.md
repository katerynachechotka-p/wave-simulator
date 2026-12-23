
# Wave Equation Simulator

Finite-difference simulation of the wave equation

$$
\frac{\partial^2 u}{\partial t^2} = c^2 \nabla^2 u ,
$$

validated against analytic normal modes with FFT and eigenvalue analysis.

## Plan
- [+] 1D string: leapfrog time stepping with the 3-point stencil; demonstrate the CFL stability limit $c\,\Delta t/\Delta x \le 1$
- [ ] 2D square drum with fixed edges: pluck it and animate the motion
- [ ] FFT validation: record the motion at one point and compare spectral peaks with $\omega_{mn} = \frac{c\pi}{L}\sqrt{m^2 + n^2}$
- [ ] Eigenvalue cross-check: diagonalize the 2D Laplacian (same $D_2$ stencil as my [QHO solver](https://github.com/katerynachechotka-p/qho-solver)) and compare with the FFT peaks
- [ ] Spectrogram analysis of a synthetic chirping signal with noise, a basic tool for detecting frequency-chirping modes in plasma experiments

## Status
In progress: 1D string done (`python src/string1d.py` shows the CFL limit). Next: the 2D square drum.
