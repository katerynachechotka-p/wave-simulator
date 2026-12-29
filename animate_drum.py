
"""

Animate the plucked square drum and save it as figures/drum.gif.

Uses the same leapfrog update and 5-point stencil as drum2d.py.
Colour shows the displacement u(x, y, t): red up, blue down.
Watch the pulse spread as a ring, reflect off the fixed edges with a sign
flip, and break into the interference pattern of many normal modes.

Run:  python animate_drum.py
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402
import numpy as np  # noqa: E402

import drum2d  # noqa: E402

N, r = 80, 0.5            # grid and Courant number (stable: r <= 1/sqrt(2))
STEPS_PER_FRAME = 5
N_FRAMES = 90


def frames():
    """Yield the displacement field every STEPS_PER_FRAME leapfrog steps."""
    u = drum2d.pluck(N)
    u_next = u.copy()
    u_next[1:-1, 1:-1] = u[1:-1, 1:-1] + 0.5 * r**2 * drum2d.laplacian(u)
    u_prev, u = u, u_next
    for _ in range(N_FRAMES):
        yield u.copy()
        for _ in range(STEPS_PER_FRAME):
            u_next = np.zeros_like(u)
            u_next[1:-1, 1:-1] = 2 * u[1:-1, 1:-1] - u_prev[1:-1, 1:-1] + r**2 * drum2d.laplacian(u)
            u_prev, u = u, u_next


if __name__ == "__main__":
    fields = list(frames())
    dt = r / N
    fig, ax = plt.subplots(figsize=(4, 4))
    im = ax.imshow(fields[0].T, origin="lower", extent=(0, 1, 0, 1),
                   cmap="RdBu_r", vmin=-0.15, vmax=0.15)
    ax.set_xticks([]); ax.set_yticks([])
    title = ax.set_title("")

    def update(k):
        im.set_data(fields[k].T)
        title.set_text(f"t = {k * STEPS_PER_FRAME * dt:.2f}")
        return im, title

    anim = FuncAnimation(fig, update, frames=len(fields), blit=False)
    os.makedirs("figures", exist_ok=True)
    anim.save("figures/drum.gif", writer=PillowWriter(fps=15), dpi=55)
    print("saved figures/drum.gif")
