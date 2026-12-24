"""Exact 2D Type-II DCT Neumann Poisson solver matching relax! in create_mesh.jl."""

from __future__ import annotations

import numpy as np
from scipy.fft import dctn, idctn


def discrete_neumann_laplacian(u: np.ndarray) -> np.ndarray:
    """Apply the exact 5-point discrete Laplacian with homogeneous Neumann BCs.

    Matches the boundary stencils in MattFerraro/causticsEngineering relax!:
    - interior: 4 neighbors - 4*u
    - edge:     3 neighbors - 3*u
    - corner:   2 neighbors - 2*u
    """
    arr = np.asarray(u, dtype=np.float64)
    out = np.zeros_like(arr)
    if arr.shape[0] > 1:
        diff_y = arr[1:, :] - arr[:-1, :]
        out[:-1, :] += diff_y
        out[1:, :] -= diff_y
    if arr.shape[1] > 1:
        diff_x = arr[:, 1:] - arr[:, :-1]
        out[:, :-1] += diff_x
        out[:, 1:] -= diff_x
    return out


def solve_neumann_poisson(rhs: np.ndarray) -> np.ndarray:
    """Solve discrete_neumann_laplacian(u) = rhs - mean(rhs) exactly via 2D DCT-II.

    Mathematically identical to iterating relax! in create_mesh.jl to machine
    precision, in O(N log N) time for arbitrary rectangular dimensions.
    """
    f = np.asarray(rhs, dtype=np.float64)
    if f.ndim != 2:
        raise ValueError(f"Expected 2D array, got shape {f.shape}.")
    f_zero = f - np.mean(f)
    h, w = f_zero.shape
    if h == 1 and w == 1:
        return np.zeros_like(f_zero)

    f_hat = dctn(f_zero, type=2, norm="ortho")
    ky = np.arange(h, dtype=np.float64)[:, None]
    kx = np.arange(w, dtype=np.float64)[None, :]
    lam = 2.0 * np.cos(np.pi * ky / h) + 2.0 * np.cos(np.pi * kx / w) - 4.0
    lam[0, 0] = 1.0  # avoid division by zero for DC mode

    u_hat = f_hat / lam
    u_hat[0, 0] = 0.0
    u = idctn(u_hat, type=2, norm="ortho")
    u -= np.mean(u)
    return u


def relax_sor_reference(
    rhs: np.ndarray,
    max_iter: int = 10000,
    tol: float = 1e-7,
    omega: float = 1.85,
) -> np.ndarray:
    """Red-Black SOR reference solver for verifying DCT-II equivalence in tests."""
    d = np.asarray(rhs, dtype=np.float64)
    d = d - np.mean(d)
    h, w = d.shape
    u = np.zeros((h, w), dtype=np.float64)

    yy, xx = np.indices((h, w))
    red = ((yy + xx) % 2) == 0
    black = ~red

    # Precompute neighbor count (degree) matching corner=2, edge=3, interior=4
    deg = np.full((h, w), 4.0, dtype=np.float64)
    if h > 1:
        deg[0, :] -= 1.0
        deg[-1, :] -= 1.0
    else:
        deg[:, :] -= 2.0
    if w > 1:
        deg[:, 0] -= 1.0
        deg[:, -1] -= 1.0
    else:
        deg[:, :] -= 2.0
    deg = np.maximum(deg, 1.0)

    def neighbor_sum(arr: np.ndarray) -> np.ndarray:
        s = np.zeros_like(arr)
        if h > 1:
            s[:-1, :] += arr[1:, :]
            s[1:, :] += arr[:-1, :]
        if w > 1:
            s[:, :-1] += arr[:, 1:]
            s[:, 1:] += arr[:, :-1]
        return s

    for _ in range(max_iter):
        ns = neighbor_sum(u)
        delta_r = (omega / deg[red]) * (ns[red] - deg[red] * u[red] - d[red])
        u[red] += delta_r

        ns = neighbor_sum(u)
        delta_b = (omega / deg[black]) * (ns[black] - deg[black] * u[black] - d[black])
        u[black] += delta_b

        max_upd = max(float(np.max(np.abs(delta_r))), float(np.max(np.abs(delta_b))))
        if max_upd < tol:
            break

    u -= np.mean(u)
    return u
