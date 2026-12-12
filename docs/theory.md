# Theory

## Discretizing the wave equation

In 1D the wave equation is $\dfrac{\partial^2 u}{\partial t^2} = c^2 \dfrac{\partial^2 u}{\partial x^2}$.

Applying the central three-point stencil in both time and space (the same stencil as in my QHO solver), with $u_i^n \approx u(i\,\Delta x,\ n\,\Delta t)$, gives the **leapfrog scheme**:

$$
u_i^{n+1} = 2u_i^n - u_i^{n-1} + r^2\left(u_{i+1}^n - 2u_i^n + u_{i-1}^n\right),
\qquad r = \frac{c\,\Delta t}{\Delta x} .
$$

Each new time step needs the two previous ones. The error is second order in both $\Delta t$ and $\Delta x$.

## Stability: the CFL condition

The scheme is stable only if

$$
r = \frac{c\,\Delta t}{\Delta x} \le 1 \quad \text{(1D)}, \qquad r \le \frac{1}{\sqrt{2}} \quad \text{(2D, } \Delta x = \Delta y\text{)} .
$$

**Intuition:** in one time step, a real wave travels a distance $c\,\Delta t$. The numerical scheme only lets information move one grid cell, $\Delta x$, per step. If the physical wave would travel further than the scheme can follow, errors grow exponentially and the solution blows up. Above the limit, the simulation does not get slightly worse: it explodes.


## Normal modes of a square drum

For a square membrane of side $L$ with fixed edges, the standing waves are

$$
u_{mn}(x, y, t) = \sin\!\left(\frac{m\pi x}{L}\right)\sin\!\left(\frac{n\pi y}{L}\right)\cos(\omega_{mn} t),
\qquad
\omega_{mn} = \frac{c\pi}{L}\sqrt{m^2 + n^2},
$$

with $m, n = 1, 2, 3, \dots$

| Mode $(m, n)$ | $\omega_{mn} / \omega_{11}$ |
|---|---|
| (1, 1) | 1 |
| (1, 2) and (2, 1) | $\sqrt{5/2} \approx 1.581$ |
| (2, 2) | 2 |
| (1, 3) and (3, 1) | $\sqrt{5} \approx 2.236$ |

Two observations:
- **Degeneracy:** $(m, n)$ and $(n, m)$ share a frequency because the square looks the same rotated by 90°.
- **No clear pitch:** the overtones are not whole-number multiples of the fundamental, unlike a guitar string. That is why a drum sounds percussive rather than musical.

These frequencies are the benchmark: the FFT of the simulated motion should peak exactly at these ratios.
