"""
2D wave equation on a square drum with fixed edges, solved with leapfrog.

    u_tt = c^2 (u_xx + u_yy),   u = 0 on the boundary of [0, L] x [0, L]

The 2D Laplacian uses the 5-point stencil, so the update is

    u^{n+1} = 2 u^n - u^{n-1} + r^2 (u_E + u_W + u_N + u_S - 4 u),   r = c dt / h

In 2D the CFL limit is stricter than on the string: r <= 1/sqrt(2) ~ 0.707.
The highest grid mode (a checkerboard) has twice the curvature in 2D,
so the time step must shrink by a factor of sqrt(2).

Run:  python drum2d.py
"""
import numpy as np


def pluck(N, L=1.0, x0=0.3, y0=0.4, width=0.05):
    """Gaussian bump off-centre, so that many modes are excited."""
    x = np.linspace(0, L, N + 1)
    X, Y = np.meshgrid(x, x, indexing="ij")
    u = np.exp(-((X - x0 * L) ** 2 + (Y - y0 * L) ** 2) / (width * L) ** 2)
    u[0, :] = u[-1, :] = u[:, 0] = u[:, -1] = 0.0
    return u


def laplacian(u):
    """5-point stencil on interior points (times h^2)."""
    return u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] - 4 * u[1:-1, 1:-1]


def simulate(r, n_steps, N=80, L=1.0, c=1.0, probe=(0.2, 0.7)):
    """Leapfrog from rest. Returns times, u at the probe point, and max|u| per step."""
    h = L / N
    dt = r * h / c
    u = pluck(N, L)
    u_next = u.copy()
    u_next[1:-1, 1:-1] = u[1:-1, 1:-1] + 0.5 * r**2 * laplacian(u)   # first step, u_t = 0
    u_prev, u = u, u_next
    i, j = int(probe[0] * N), int(probe[1] * N)
    signal = np.empty(n_steps)
    amp = np.empty(n_steps)
    for n in range(n_steps):
        u_next = np.zeros_like(u)
        u_next[1:-1, 1:-1] = 2 * u[1:-1, 1:-1] - u_prev[1:-1, 1:-1] + r**2 * laplacian(u)
        u_prev, u = u, u_next
        signal[n] = u[i, j]
        amp[n] = np.abs(u).max()
    t = dt * np.arange(1, n_steps + 1)
    return t, signal, amp


if __name__ == "__main__":
    print(f"2D CFL limit: r <= 1/sqrt(2) = {1 / np.sqrt(2):.4f}")
    for r in [0.5, 0.7, 0.71, 0.75]:
        with np.errstate(over="ignore", invalid="ignore"):   # unstable runs overflow on purpose
            _, _, amp = simulate(r, n_steps=1500)
        blown = np.argmax(amp > 10) if (amp > 10).any() else None
        status = f"blows up after {blown} steps" if blown is not None else "stable"
        print(f"r = {r:4.2f}   max|u| at end = {amp[-1]:10.3g}   {status}")
