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
