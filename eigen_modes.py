"""
Cross-check the drum's mode frequencies by diagonalizing the 2D Laplacian.

The wave equation u_tt = c^2 lap(u) has normal modes u = phi(x, y) cos(omega t)
with  -lap(phi) = (omega / c)^2 phi.  So the frequencies are
    omega = c * sqrt(lambda),   lambda = eigenvalues of -lap.

On the grid, -lap is built from the same 3-point D2 stencil as the QHO solver,
using a Kronecker sum:  -lap = (-D2) (x) I + I (x) (-D2).
This removes the time discretization, so the remaining gap to the exact
formula is the spatial error of the stencil alone (second order in h).

"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

import fft_modes


def minus_laplacian(N, L=1.0):
    """Sparse -lap on the (N-1) x (N-1) interior points, fixed (zero) edges."""
    h = L / N
    n = N - 1
    d2 = sp.diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1]) / h**2
    eye = sp.identity(n)
    return (sp.kron(d2, eye) + sp.kron(eye, d2)).tocsc()


def lowest_frequencies(N, k=6, L=1.0, c=1.0):
    lam = eigsh(minus_laplacian(N, L), k=k, sigma=0, which="LM", return_eigenvectors=False)
    return c * np.sqrt(np.sort(lam))


if __name__ == "__main__":
    N = 80
    w_eig = lowest_frequencies(N, k=6)
    exact = [w for w, _ in fft_modes.exact_modes()]
    # (1,2) and (2,1) share a frequency, so the eigenvalues come in pairs there.
    print(" exact     Laplacian eigenvalue   rel. error")
    for w in w_eig:
        w_ex = min(exact, key=lambda e: abs(e - w))
        print(f" {w_ex:7.4f}   {w:7.4f}               {abs(w - w_ex) / w_ex:.1e}")
    print("\nSecond-order check: error of the (1,1) mode as the grid is refined")
    for n in [20, 40, 80]:
        w11 = lowest_frequencies(n, k=1)[0]
        print(f" N = {n:3d}   error = {abs(w11 - exact[0]):.2e}")
