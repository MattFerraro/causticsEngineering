"""Faithful vectorized port of MattFerraro/causticsEngineering (src/create_mesh.jl).

Preserves the exact goal-based caustics algorithm:
  1. Energy normalization of target image luminance
  2. Iterative optimal-transport mesh warping via Neumann Poisson equation +
     triangle-collapse-safe advection (with the proven findT typo fix: x1*v1 -> x1*v2)
  3. Snell's law surface slope reconstruction and Poisson integration to heightmap
  4. Watertight block solidification (top warped relief, flat bottom, 4 side walls)
  5. Vectorized forward Snell's-law ray-traced caustic projection preview
"""

from __future__ import annotations

import time
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter

from .poisson_dct import solve_neumann_poisson

ACRYLIC_REFRACTIVE_INDEX = 1.49

MATERIAL_PRESETS: list[tuple[str, float]] = [
    ("Acrylic (PMMA)", 1.490),
    ("Water", 1.333),
    ("Fused Silica", 1.458),
    ("Crown Glass (BK7)", 1.517),
    ("Polycarbonate", 1.586),
    ("Flint Glass", 1.620),
    ("Sapphire", 1.770),
    ("Cubic Zirconia", 2.150),
    ("Diamond", 2.417),
    ("Custom", -1.0),
]


@dataclass
class SolverParams:
    """Physical and numerical parameters for caustic mesh generation."""

    iterations: int = 4
    artifact_size: float = 0.10     # Longest dimension in meters (0.10 m = 100 mm)
    focal_length: float = 0.20      # Projection distance in meters (0.20 m = 200 mm)
    base_thickness: float = 0.015   # Stock material thickness / max Z height in meters (0.015 m = 15 mm)
    refractive_index: float = ACRYLIC_REFRACTIVE_INDEX


@dataclass
class CausticMeshResult:
    """Generated watertight mesh, creased OpenGL render buffers, and caustic preview."""

    # Watertight welded mesh (for .OBJ / .STL export, wireframe, and vertices)
    positions: np.ndarray               # (N, 3) float32 in meters, Z-up, bottom at Z=0
    normals: np.ndarray                 # (N, 3) float32 unit smooth vertex normals
    indices: np.ndarray                 # (M, 3) uint32 outward-facing CCW triangles

    # Creased-edge mesh buffers (razor-sharp machined side/bottom edges for OpenGL shading)
    render_positions: np.ndarray        # (NR, 3) float32 in meters, Z-up
    render_normals: np.ndarray          # (NR, 3) float32 unit normals
    render_indices: np.ndarray          # (MR, 3) uint32 outward-facing CCW triangles

    # Metadata & statistics
    top_vertex_count: int
    grid_width: int
    grid_height: int
    physical_width: float               # meters (X extent)
    physical_height: float              # meters (Y extent)
    base_thickness: float               # meters (stock thickness / max Z height)
    focal_length: float                 # meters
    refractive_index: float
    relief_min: float                   # meters (always 0.0, reference bottom of relief)
    relief_max: float                   # meters (peak-to-valley carved depth below base_thickness)
    solve_time_ms: float
    loss_history: list[float]

    # Forward ray-traced caustic projection image
    caustic_projection_rgba: np.ndarray  # (S, S, 4) uint8


def find_collapse_time_triangle(
    p1: tuple[float, float],
    p2: tuple[float, float],
    p3: tuple[float, float],
    dp1: tuple[float, float],
    dp2: tuple[float, float],
    dp3: tuple[float, float],
) -> tuple[float, float]:
    """Compute times t where a moving triangle's signed area hits zero.

    Corrects the typo in MattFerraro/causticsEngineering/src/create_mesh.jl line 85:
      original: b = x1 * v1 + y2 * u1 - x2 * v1 - y1 * u2
      fixed:    b = x1 * v2 + y2 * u1 - x2 * v1 - y1 * u2
    and guards linear division by zero when a == 0 and b == 0.
    """
    x1 = p2[0] - p1[0]
    y1 = p2[1] - p1[1]
    x2 = p3[0] - p1[0]
    y2 = p3[1] - p1[1]

    u1 = dp2[0] - dp1[0]
    v1 = dp2[1] - dp1[1]
    u2 = dp3[0] - dp1[0]
    v2 = dp3[1] - dp1[1]

    a = u1 * v2 - u2 * v1
    b = x1 * v2 + y2 * u1 - x2 * v1 - y1 * u2
    c = x1 * y2 - x2 * y1

    if abs(a) > 1e-12:
        disc = b * b - 4.0 * a * c
        if disc >= 0.0:
            d = float(np.sqrt(disc))
            return (-b - d) / (2.0 * a), (-b + d) / (2.0 * a)
        return -1.0, -1.0
    if abs(b) > 1e-12:
        t = -c / b
        return t, t
    return -1.0, -1.0


def _compute_pixel_areas(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Compute exact 2D area of every warped quad (split into two triangles)."""
    x_ul, y_ul = x[:-1, :-1], y[:-1, :-1]
    x_ur, y_ur = x[:-1, 1:], y[:-1, 1:]
    x_ll, y_ll = x[1:, :-1], y[1:, :-1]
    x_lr, y_lr = x[1:, 1:], y[1:, 1:]

    # Triangle 1: (ul, ll, ur)
    area1 = 0.5 * np.abs((x_ll - x_ul) * (y_ur - y_ul) - (y_ll - y_ul) * (x_ur - x_ul))
    # Triangle 2: (lr, ur, ll)
    area2 = 0.5 * np.abs((x_ur - x_lr) * (y_ll - y_lr) - (y_ur - y_lr) * (x_ll - x_lr))
    return area1 + area2


def _min_positive_root_vec(
    p1x: np.ndarray,
    p1y: np.ndarray,
    p2x: np.ndarray,
    p2y: np.ndarray,
    p3x: np.ndarray,
    p3y: np.ndarray,
    v1x: np.ndarray,
    v1y: np.ndarray,
    v2x: np.ndarray,
    v2y: np.ndarray,
    v3x: np.ndarray,
    v3y: np.ndarray,
) -> float:
    """Vectorized smallest positive collapse time across a batch of triangles."""
    x1 = p2x - p1x
    y1 = p2y - p1y
    x2 = p3x - p1x
    y2 = p3y - p1y

    u1 = v2x - v1x
    v1 = v2y - v1y
    u2 = v3x - v1x
    v2 = v3y - v1y

    a = u1 * v2 - u2 * v1
    b = x1 * v2 + y2 * u1 - x2 * v1 - y1 * u2
    c = x1 * y2 - x2 * y1

    min_t = np.inf
    eps = 1e-12
    t_floor = 1e-9

    quad = np.abs(a) > eps
    if np.any(quad):
        aq = a[quad]
        bq = b[quad]
        cq = c[quad]
        disc = bq * bq - 4.0 * aq * cq
        real = disc >= 0.0
        if np.any(real):
            ar = aq[real]
            br = bq[real]
            dr = np.sqrt(disc[real])
            t1 = (-br - dr) / (2.0 * ar)
            t2 = (-br + dr) / (2.0 * ar)
            pos1 = t1[t1 > t_floor]
            if pos1.size:
                min_t = min(min_t, float(np.min(pos1)))
            pos2 = t2[t2 > t_floor]
            if pos2.size:
                min_t = min(min_t, float(np.min(pos2)))

    lin = (~quad) & (np.abs(b) > eps)
    if np.any(lin):
        tl = -c[lin] / b[lin]
        pos_l = tl[tl > t_floor]
        if pos_l.size:
            min_t = min(min_t, float(np.min(pos_l)))

    return min_t


def _find_min_collapse_time(
    x: np.ndarray,
    y: np.ndarray,
    vx: np.ndarray,
    vy: np.ndarray,
) -> float:
    x_ul, y_ul, vx_ul, vy_ul = x[:-1, :-1], y[:-1, :-1], vx[:-1, :-1], vy[:-1, :-1]
    x_ur, y_ur, vx_ur, vy_ur = x[:-1, 1:], y[:-1, 1:], vx[:-1, 1:], vy[:-1, 1:]
    x_ll, y_ll, vx_ll, vy_ll = x[1:, :-1], y[1:, :-1], vx[1:, :-1], vy[1:, :-1]
    x_lr, y_lr, vx_lr, vy_lr = x[1:, 1:], y[1:, 1:], vx[1:, 1:], vy[1:, 1:]

    t1 = _min_positive_root_vec(
        x_ul, y_ul, x_ll, y_ll, x_ur, y_ur,
        vx_ul, vy_ul, vx_ll, vy_ll, vx_ur, vy_ur,
    )
    t2 = _min_positive_root_vec(
        x_lr, y_lr, x_ur, y_ur, x_ll, y_ll,
        vx_lr, vy_lr, vx_ur, vy_ur, vx_ll, vy_ll,
    )
    return min(t1, t2)


def _march_mesh(x: np.ndarray, y: np.ndarray, phi: np.ndarray) -> None:
    """Advect mesh vertices along -grad(phi) while keeping boundary sliding on edges."""
    h, w = phi.shape

    # Forward-difference gradients matching grad() in create_mesh.jl
    gx = np.zeros((h, w), dtype=np.float64)
    gy = np.zeros((h, w), dtype=np.float64)
    gx[:, :-1] = phi[:, 1:] - phi[:, :-1]
    gy[:-1, :] = phi[1:, :] - phi[:-1, :]

    vx = np.zeros((h + 1, w + 1), dtype=np.float64)
    vy = np.zeros((h + 1, w + 1), dtype=np.float64)

    # Interior and tangential edge velocities; zero normal velocity on all 4 rectangle edges
    vx[:h, :w] = -gx
    vx[h, :w] = -gx[h - 1, :]
    vx[:, 0] = 0.0
    vx[:, w] = 0.0

    vy[:h, :w] = -gy
    vy[:h, w] = -gy[:, w - 1]
    vy[0, :] = 0.0
    vy[h, :] = 0.0

    if not np.any(np.abs(vx) > 1e-15) and not np.any(np.abs(vy) > 1e-15):
        return

    min_t = _find_min_collapse_time(x, y, vx, vy)
    if not np.isfinite(min_t) or min_t <= 0.0:
        return

    delta = 0.5 * min_t
    x += vx * delta
    y += vy * delta

    # Keep outer boundary vertices strictly clamped to the rectangle
    x[:, 0] = 0.0
    x[:, w] = float(w)
    y[0, :] = 0.0
    y[h, :] = float(h)


def _find_surface(
    x: np.ndarray,
    y: np.ndarray,
    ix: np.ndarray,
    iy: np.ndarray,
    meters_per_pixel: float,
    params: SolverParams,
) -> tuple[np.ndarray, float, float]:
    """Reconstruct refractive top surface heights via Snell's law and Poisson solve."""
    h, w = x.shape[0] - 1, x.shape[1] - 1
    dx = (ix[:h, :w] - x[:h, :w]) * meters_per_pixel
    dy = (iy[:h, :w] - y[:h, :w]) * meters_per_pixel
    dz = max(float(params.focal_length), 1e-4)
    n1 = max(float(params.refractive_index), 1.05)

    nx_pad = np.zeros((h + 1, w + 1), dtype=np.float64)
    ny_pad = np.zeros((h + 1, w + 1), dtype=np.float64)
    nx_pad[:h, :w] = np.tan(np.arctan(dx / dz) / (n1 - 1.0))
    ny_pad[:h, :w] = np.tan(np.arctan(dy / dz) / (n1 - 1.0))

    divergence = (nx_pad[:h, 1 : w + 1] - nx_pad[:h, :w]) + (
        ny_pad[1 : h + 1, :w] - ny_pad[:h, :w]
    )
    divergence -= np.mean(divergence)

    h_pixels = solve_neumann_poisson(divergence)
    h_meters = (h_pixels - float(np.min(h_pixels))) * meters_per_pixel
    relief_min = 0.0
    relief_max = float(np.max(h_meters))

    min_floor = 0.0001  # 0.1 mm minimum remaining stock floor
    if params.base_thickness - relief_max < min_floor:
        raise ValueError(
            f"Required caustic relief ({relief_max * 1000.0:.2f} mm) exceeds stock thickness "
            f"({params.base_thickness * 1000.0:.1f} mm). Increase Base Thickness, increase Focal "
            f"Length, or reduce Contrast / Canvas Size."
        )

    z_top = np.empty((h + 1, w + 1), dtype=np.float64)
    z_top[:h, :w] = (params.base_thickness - relief_max) + h_meters
    z_top[:h, w] = z_top[:h, w - 1]
    z_top[h, :] = z_top[h - 1, :]

    return z_top, relief_min, relief_max


def _compute_smooth_normals(positions: np.ndarray, indices: np.ndarray) -> np.ndarray:
    """Compute area-weighted unit smooth vertex normals."""
    normals = np.zeros_like(positions, dtype=np.float64)
    p0 = positions[indices[:, 0]].astype(np.float64)
    p1 = positions[indices[:, 1]].astype(np.float64)
    p2 = positions[indices[:, 2]].astype(np.float64)
    fn = np.cross(p1 - p0, p2 - p0)
    np.add.at(normals, indices[:, 0], fn)
    np.add.at(normals, indices[:, 1], fn)
    np.add.at(normals, indices[:, 2], fn)
    lengths = np.linalg.norm(normals, axis=1, keepdims=True)
    safe = np.where(lengths > 1e-12, lengths, 1.0)
    normals = normals / safe
    # Fallback for any degenerate vertex
    zero_mask = (lengths[:, 0] <= 1e-12)
    if np.any(zero_mask):
        normals[zero_mask] = np.array([0.0, 0.0, 1.0])
    return normals.astype(np.float32)


def _grid_triangles(
    rows: int,
    cols: int,
    offset: int,
    flip: bool = False,
) -> np.ndarray:
    """Generate outward-facing CCW triangle indices for a (rows, cols) grid.

    Coordinates have +X right (col increasing) and -Y down (row increasing),
    so (ul, ll, ur) and (lr, ur, ll) point +Z (upward).
    """
    r = np.arange(rows - 1, dtype=np.uint32)[:, None]
    c = np.arange(cols - 1, dtype=np.uint32)[None, :]
    ul = (r * cols + c + offset).ravel()
    ur = ul + 1
    ll = ul + cols
    lr = ll + 1

    if not flip:
        t1 = np.stack([ul, ll, ur], axis=1)
        t2 = np.stack([lr, ur, ll], axis=1)
    else:
        t1 = np.stack([ul, ur, ll], axis=1)
        t2 = np.stack([lr, ll, ur], axis=1)
    return np.concatenate([t1, t2], axis=0)


def _solidify_mesh(
    x: np.ndarray,
    y: np.ndarray,
    ix: np.ndarray,
    iy: np.ndarray,
    z_top: np.ndarray,
    meters_per_pixel: float,
) -> tuple[
    np.ndarray, np.ndarray, np.ndarray,
    np.ndarray, np.ndarray, np.ndarray,
    np.ndarray, np.ndarray,
]:
    """Build both watertight welded mesh and creased-edge OpenGL render buffers."""
    rows, cols = x.shape  # (H + 1, W + 1)
    h = rows - 1
    w = cols - 1
    grid_count = rows * cols

    # Physical coordinates centered at (0, 0); flip Y so image top is +Y in CAD
    px_orig = (ix - w * 0.5) * meters_per_pixel
    py_orig = (h * 0.5 - iy) * meters_per_pixel
    px_top = (x - w * 0.5) * meters_per_pixel
    py_top = (h * 0.5 - y) * meters_per_pixel

    bottom_pts = np.stack([px_orig, py_orig, np.zeros_like(z_top)], axis=-1).reshape(-1, 3)
    top_pts = np.stack([px_top, py_top, z_top], axis=-1).reshape(-1, 3)
    positions = np.concatenate([bottom_pts, top_pts], axis=0).astype(np.float32)

    # Bottom faces (-Z outward), top faces (+Z outward)
    tris_bottom = _grid_triangles(rows, cols, offset=0, flip=True)
    tris_top = _grid_triangles(rows, cols, offset=grid_count, flip=False)

    # Perimeter side walls with strictly outward CCW winding
    # Left wall (c = 0, outward -X)
    r_idx = np.arange(rows - 1, dtype=np.uint32)
    bl = r_idx * cols
    bd = (r_idx + 1) * cols
    tl = bl + grid_count
    td = bd + grid_count
    tris_left = np.concatenate([
        np.stack([bl, bd, tl], axis=1),
        np.stack([tl, bd, td], axis=1),
    ], axis=0)

    # Right wall (c = w, outward +X)
    bl = r_idx * cols + w
    bd = (r_idx + 1) * cols + w
    tl = bl + grid_count
    td = bd + grid_count
    tris_right = np.concatenate([
        np.stack([bl, tl, bd], axis=1),
        np.stack([tl, td, bd], axis=1),
    ], axis=0)

    # Top image edge (r = 0, py = +H/2, outward +Y)
    c_idx = np.arange(cols - 1, dtype=np.uint32)
    b1 = c_idx
    b2 = c_idx + 1
    t1 = b1 + grid_count
    t2 = b2 + grid_count
    tris_north = np.concatenate([
        np.stack([b1, t1, b2], axis=1),
        np.stack([t1, t2, b2], axis=1),
    ], axis=0)

    # Bottom image edge (r = h, py = -H/2, outward -Y)
    base_row = h * cols
    b1 = base_row + c_idx
    b2 = base_row + c_idx + 1
    t1 = b1 + grid_count
    t2 = b2 + grid_count
    tris_south = np.concatenate([
        np.stack([b1, b2, t1], axis=1),
        np.stack([t1, b2, t2], axis=1),
    ], axis=0)

    indices = np.concatenate(
        [tris_bottom, tris_top, tris_left, tris_right, tris_north, tris_south],
        axis=0,
    ).astype(np.uint32)

    normals = _compute_smooth_normals(positions, indices)

    # Creased-edge render buffers so 90-degree machined block walls stay razor sharp
    top_local_tris = _grid_triangles(rows, cols, offset=0, flip=False)
    top_normals = _compute_smooth_normals(top_pts.astype(np.float32), top_local_tris)

    bottom_normals = np.tile(np.array([[0.0, 0.0, -1.0]], dtype=np.float32), (grid_count, 1))
    bottom_render_tris = _grid_triangles(rows, cols, offset=grid_count, flip=True)

    render_pos_parts = [top_pts.astype(np.float32), bottom_pts.astype(np.float32)]
    render_nrm_parts = [top_normals, bottom_normals]
    render_tri_parts = [top_local_tris.astype(np.uint32), bottom_render_tris.astype(np.uint32)]
    v_cursor = 2 * grid_count

    for wall_tris, wall_nrm in (
        (tris_left, (-1.0, 0.0, 0.0)),
        (tris_right, (1.0, 0.0, 0.0)),
        (tris_north, (0.0, 1.0, 0.0)),
        (tris_south, (0.0, -1.0, 0.0)),
    ):
        unique_verts, inv = np.unique(wall_tris.ravel(), return_inverse=True)
        w_pos = positions[unique_verts]
        w_nrm = np.tile(np.array([wall_nrm], dtype=np.float32), (w_pos.shape[0], 1))
        w_tris = (inv.reshape(-1, 3) + v_cursor).astype(np.uint32)
        render_pos_parts.append(w_pos)
        render_nrm_parts.append(w_nrm)
        render_tri_parts.append(w_tris)
        v_cursor += w_pos.shape[0]

    render_positions = np.concatenate(render_pos_parts, axis=0)
    render_normals = np.concatenate(render_nrm_parts, axis=0)
    render_indices = np.concatenate(render_tri_parts, axis=0)

    return (
        positions, normals, indices,
        render_positions, render_normals, render_indices,
        px_top, py_top,
    )


def _bilinear_upsample(arr: np.ndarray, factor: int) -> np.ndarray:
    """Fast vectorized bilinear upsampling of a 2D array by an integer factor."""
    if factor <= 1:
        return arr
    h, w = arr.shape
    nh = (h - 1) * factor + 1
    nw = (w - 1) * factor + 1
    ys = np.linspace(0.0, h - 1.0, nh)
    xs = np.linspace(0.0, w - 1.0, nw)
    y0 = np.floor(ys).astype(np.int32)
    x0 = np.floor(xs).astype(np.int32)
    y1 = np.minimum(y0 + 1, h - 1)
    x1 = np.minimum(x0 + 1, w - 1)
    wy = (ys - y0)[:, None]
    wx = (xs - x0)[None, :]
    top = arr[y0[:, None], x0[None, :]] * (1.0 - wx) + arr[y0[:, None], x1[None, :]] * wx
    bot = arr[y1[:, None], x0[None, :]] * (1.0 - wx) + arr[y1[:, None], x1[None, :]] * wx
    return top * (1.0 - wy) + bot * wy


def _simulate_caustic_projection(
    px_top: np.ndarray,
    py_top: np.ndarray,
    z_top: np.ndarray,
    physical_width: float,
    physical_height: float,
    params: SolverParams,
    output_max_size: int = 384,
) -> np.ndarray:
    """Forward ray-trace collimated light through the sculpted acrylic surface onto z = focal_length."""
    rows, cols = z_top.shape
    # Supersample moderately for smooth caustic accumulation without grid moire
    max_dim = max(rows, cols)
    factor = 4 if max_dim <= 96 else (3 if max_dim <= 160 else (2 if max_dim <= 260 else 1))

    px = _bilinear_upsample(px_top, factor)
    py = _bilinear_upsample(py_top, factor)
    pz = _bilinear_upsample(z_top, factor)

    # Surface tangents along grid directions (handle warped X, Y properly)
    dp_du_x = np.gradient(px, axis=1)
    dp_du_y = np.gradient(py, axis=1)
    dp_du_z = np.gradient(pz, axis=1)

    dp_dv_x = np.gradient(px, axis=0)
    dp_dv_y = np.gradient(py, axis=0)
    dp_dv_z = np.gradient(pz, axis=0)

    # Tangent u points roughly +X, tangent v points roughly -Y; cross(v, u) points +Z
    nx = dp_dv_y * dp_du_z - dp_dv_z * dp_du_y
    ny = dp_dv_z * dp_du_x - dp_dv_x * dp_du_z
    nz = dp_dv_x * dp_du_y - dp_dv_y * dp_du_x
    n_len = np.sqrt(nx * nx + ny * ny + nz * nz)
    safe = np.where(n_len > 1e-18, n_len, 1.0)
    nx /= safe
    ny /= safe
    nz /= safe
    # Ensure normal points upward into air (+Z)
    flip = nz < 0.0
    nx[flip] = -nx[flip]
    ny[flip] = -ny[flip]
    nz[flip] = -nz[flip]

    # Exact 3D vector Snell's law: incident I = (0, 0, 1) from acrylic (n1) -> air (1.0)
    eta = float(params.refractive_index)
    cos_i = np.clip(nz, 0.0, 1.0)
    k = 1.0 - (eta * eta) * (1.0 - cos_i * cos_i)
    valid = k > 1e-6

    sqrt_k = np.sqrt(np.maximum(k, 0.0))
    coef = sqrt_k - eta * cos_i
    tx = coef * nx
    ty = coef * ny
    tz = eta + coef * nz
    valid &= tz > 1e-4

    # Weight each ray by its local incident area element on the warped mesh
    weight = n_len

    # Intersect projection plane at z = base_thickness + focal_length
    plane_z = params.base_thickness + params.focal_length
    t_hit = np.where(valid, (plane_z - pz) / np.where(valid, tz, 1.0), 0.0)
    hit_x = px + t_hit * tx
    hit_y = py + t_hit * ty

    # Output image dimensions matching artifact aspect ratio
    if physical_width >= physical_height:
        out_w = output_max_size
        out_h = max(32, int(round(output_max_size * (physical_height / max(physical_width, 1e-9)))))
    else:
        out_h = output_max_size
        out_w = max(32, int(round(output_max_size * (physical_width / max(physical_height, 1e-9)))))

    half_w = physical_width * 0.5
    half_h = physical_height * 0.5

    # Map hit_x in [-half_w, +half_w] -> [0, out_w - 1], hit_y in [+half_h, -half_h] -> [0, out_h - 1]
    u = ((hit_x + half_w) / max(physical_width, 1e-9)) * (out_w - 1)
    v = ((half_h - hit_y) / max(physical_height, 1e-9)) * (out_h - 1)

    in_bounds = valid & (u >= 0.0) & (u < out_w - 1.0) & (v >= 0.0) & (v < out_h - 1.0)
    u = u[in_bounds]
    v = v[in_bounds]
    w_val = weight[in_bounds]

    accum = np.zeros((out_h, out_w), dtype=np.float64)
    if u.size > 0:
        u0 = u.astype(np.int32)
        v0 = v.astype(np.int32)
        fu = u - u0
        fv = v - v0
        np.add.at(accum, (v0, u0), w_val * (1.0 - fu) * (1.0 - fv))
        np.add.at(accum, (v0, u0 + 1), w_val * fu * (1.0 - fv))
        np.add.at(accum, (v0 + 1, u0), w_val * (1.0 - fu) * fv)
        np.add.at(accum, (v0 + 1, u0 + 1), w_val * fu * fv)

    # Gentle optical point-spread filter removes discrete ray-grid moire
    if np.max(accum) > 0.0:
        accum = gaussian_filter(accum, sigma=0.85)
        p99 = max(float(np.percentile(accum[accum > 0.0], 98.5)), 1e-9)
        norm = np.clip(accum / p99, 0.0, 1.6)
        lum = np.clip(norm / (1.0 + 0.18 * norm), 0.0, 1.0)
        lum = np.power(lum, 0.90)
    else:
        lum = accum

    rgba = np.zeros((out_h, out_w, 4), dtype=np.uint8)
    rgba[..., 0] = np.clip(lum * 255.0 * 1.00, 0, 255).astype(np.uint8)
    rgba[..., 1] = np.clip(lum * 255.0 * 0.97, 0, 255).astype(np.uint8)
    rgba[..., 2] = np.clip(lum * 255.0 * 0.91, 0, 255).astype(np.uint8)
    rgba[..., 3] = 255
    return rgba


def engineer_caustics(
    gray_grid: np.ndarray,
    params: SolverParams | None = None,
    progress_cb: Callable[[str, int], None] | None = None,
) -> CausticMeshResult:
    """Run the full goal-based caustics mesh generation pipeline."""
    t_start = time.perf_counter()
    if params is None:
        params = SolverParams()

    def report(stage: str, percent: int) -> None:
        if progress_cb is not None:
            progress_cb(stage, percent)

    img = np.asarray(gray_grid, dtype=np.float64)
    if img.ndim != 2 or img.shape[0] < 4 or img.shape[1] < 4:
        raise ValueError(f"Expected 2D grayscale grid >= 4x4, got {img.shape}.")
    h, w = img.shape

    report("Normalizing image energy...", 5)
    img = np.maximum(img, 0.005)
    img = img * ((w * h) / max(float(np.sum(img)), 1e-12))

    # Initialize (H + 1) x (W + 1) vertex grid
    iy, ix = np.indices((h + 1, w + 1), dtype=np.float64)
    x = ix.copy()
    y = iy.copy()

    iters = max(1, int(params.iterations))
    loss_history: list[float] = []

    for it in range(iters):
        pct = 10 + int(60 * (it / iters))
        report(f"Warping mesh (iteration {it + 1}/{iters})...", pct)
        lj = _compute_pixel_areas(x, y)
        d = lj - img
        d -= np.mean(d)  # Fixes hardcoded 512*512 in original create_mesh.jl
        loss_history.append(float(np.sqrt(np.mean(d * d))))
        phi = solve_neumann_poisson(d)
        _march_mesh(x, y, phi)

    # Final residual measurement
    lj_final = _compute_pixel_areas(x, y)
    d_final = lj_final - img
    d_final -= np.mean(d_final)
    loss_history.append(float(np.sqrt(np.mean(d_final * d_final))))

    report("Solving Snell's law surface heightmap...", 75)
    meters_per_pixel = float(params.artifact_size) / max(w, h)
    z_top, relief_min, relief_max = _find_surface(x, y, ix, iy, meters_per_pixel, params)

    report("Solidifying watertight 3D mesh...", 85)
    (
        positions, normals, indices,
        render_positions, render_normals, render_indices,
        px_top, py_top,
    ) = _solidify_mesh(x, y, ix, iy, z_top, meters_per_pixel)

    physical_width = w * meters_per_pixel
    physical_height = h * meters_per_pixel

    report("Simulating ray-traced caustic projection...", 93)
    caustic_rgba = _simulate_caustic_projection(
        px_top, py_top, z_top, physical_width, physical_height, params
    )

    elapsed_ms = (time.perf_counter() - t_start) * 1000.0
    report("Complete", 100)

    return CausticMeshResult(
        positions=positions,
        normals=normals,
        indices=indices,
        render_positions=render_positions,
        render_normals=render_normals,
        render_indices=render_indices,
        top_vertex_count=(h + 1) * (w + 1),
        grid_width=w,
        grid_height=h,
        physical_width=physical_width,
        physical_height=physical_height,
        base_thickness=float(params.base_thickness),
        focal_length=float(params.focal_length),
        refractive_index=float(params.refractive_index),
        relief_min=relief_min,
        relief_max=relief_max,
        solve_time_ms=elapsed_ms,
        loss_history=loss_history,
        caustic_projection_rgba=caustic_rgba,
    )
