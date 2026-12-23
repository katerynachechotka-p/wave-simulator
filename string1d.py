"""

1D wave equation on a string with fixed ends, solved with the leapfrog scheme.

    u_tt = c^2 u_xx,   u(0, t) = u(L, t) = 0

Leapfrog update with the 3-point stencil for u_xx:

    u_i^{n+1} = 2 u_i^n - u_i^{n-1} + r^2 (u_{i+1}^n - 2 u_i^n + u_{i-1}^n),
    r = c dt / dx   (the Courant number)

The scheme is stable only for r <= 1 (CFL condition). Above that, the
shortest wavelength on the grid grows every step and the solution blows up.

Run:  python src/string1d.py
"""
import numpy as np


def initial_pluck(x, L, x0=0.3, width=0.05):
    """Gaussian pluck centred at x0 * L, released from rest."""
    u = np.exp(-((x - x0 * L) / (width * L)) ** 2)
    u[0] = u[-1] = 0.0
    return u


def simulate(r, n_steps, N=200, L=1.0, c=1.0, u0=None):
    """Run leapfrog for n_steps. Returns x, the final u, and max|u| at every step."""
    x = np.linspace(0, L, N + 1)
    dx = x[1] - x[0]
    dt = r * dx / c
    u = initial_pluck(x, L) if u0 is None else u0.copy()
    # First step from rest (u_t = 0): u^1 = u^0 + (r^2 / 2) * D2 u^0
    u_prev = u.copy()
    u_next = u.copy()
    u_next[1:-1] = u[1:-1] + 0.5 * r**2 * (u[2:] - 2 * u[1:-1] + u[:-2])
    u_prev, u = u, u_next
    amp = np.empty(n_steps)
    for n in range(n_steps):
        u_next = np.zeros_like(u)
        u_next[1:-1] = (2 * u[1:-1] - u_prev[1:-1]
                        + r**2 * (u[2:] - 2 * u[1:-1] + u[:-2]))
        u_prev, u = u, u_next
        amp[n] = np.abs(u).max()
    return x, u, amp


if __name__ == "__main__":
    for r in [0.5, 0.9, 1.0, 1.01, 1.05]:
        _, _, amp = simulate(r, n_steps=1000)
        blown = np.argmax(amp > 10) if (amp > 10).any() else None
        status = f"blows up after {blown} steps" if blown is not None else "stable"
        print(f"r = {r:4.2f}   max|u| at end = {amp[-1]:10.3g}   {status}")
