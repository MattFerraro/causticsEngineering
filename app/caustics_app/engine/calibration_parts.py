"""Optical refractive-index (IOR) calibration test-part generators, math, and SVG ruler exporter.

Implements the three test-part designs discussed for calibrating transparent materials:
  1. Sliding Split-Line Ruler (single flat wedge face + flat reference strip + 1:1 SVG wall ruler)
  2. Vernier Multi-Split Scale (self-contained stepped wedge facet array, zero paper ruler needed)
  3. Symmetric Twin-Edge Prism (+alpha / -alpha diverging V-groove wedges + flat center band)

Plus exact inverse IOR calculators for four additional workshop laser methods:
  - Minimum-Deviation 60 deg Prism
  - Total Internal Reflection (TIR) Critical Angle / Staircase / Semi-Cylinder
  - Tilted Parallel Slab
  - Brewster's Angle Polarization Null
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .caustics_solver import (
    ACRYLIC_REFRACTIVE_INDEX,
    CausticMeshResult,
    SolverParams,
    _compute_smooth_normals,
    _grid_triangles,
    _simulate_caustic_projection,
)

# ---------------------------------------------------------------------------
# Optical forward & inverse math
# ---------------------------------------------------------------------------

def wedge_deflection_mm(
    ior: float,
    wedge_angle_deg: float = 25.0,
    wall_distance_mm: float = 200.0,
) -> float | None:
    """Return lateral deflection x(n) in mm at wall distance L, or None under TIR."""
    alpha = math.radians(max(0.5, min(80.0, float(wedge_angle_deg))))
    s = float(ior) * math.sin(alpha)
    if s >= 0.9999:
        return None
    delta = math.asin(s) - alpha
    return float(wall_distance_mm) * math.tan(delta)


def solve_wedge_angle_deg_for_ior(
    design_ior: float,
    target_offset_mm: float = 40.0,
    wall_distance_mm: float = 200.0,
) -> float:
    """Solve exact wedge angle alpha (deg) so design_ior bends light by target_offset_mm at L."""
    delta = math.atan(float(target_offset_mm) / max(float(wall_distance_mm), 1e-6))
    denom = float(design_ior) - math.cos(delta)
    if denom <= 1e-9:
        raise ValueError("Design IOR is too low for the requested deflection angle.")
    alpha = math.atan2(math.sin(delta), denom)
    return math.degrees(alpha)


def solve_ior_sliding_ruler(
    wedge_angle_deg: float,
    wall_distance_mm: float,
    deflection_x_mm: float,
) -> float:
    """Compute IOR n from measured deflection x (mm) of a single flat wedge at distance L."""
    alpha = math.radians(float(wedge_angle_deg))
    sin_a = math.sin(alpha)
    if abs(sin_a) < 1e-9:
        raise ValueError("Wedge angle must be non-zero.")
    delta = math.atan(float(deflection_x_mm) / max(float(wall_distance_mm), 1e-6))
    return math.sin(alpha + delta) / sin_a


def solve_ior_twin_edge_prism(
    wedge_angle_deg: float,
    wall_distance_mm: float,
    separation_2d_mm: float,
) -> tuple[float, float]:
    """Compute (n, delta_deg) from total spot separation 2d (mm) at distance L."""
    alpha = math.radians(float(wedge_angle_deg))
    sin_a = math.sin(alpha)
    if abs(sin_a) < 1e-9:
        raise ValueError("Wedge angle must be non-zero.")
    d = float(separation_2d_mm) * 0.5
    delta = math.atan(d / max(float(wall_distance_mm), 1e-6))
    n = math.sin(alpha + delta) / sin_a
    return n, math.degrees(delta)


def solve_ior_vernier_column(
    design_ior: float,
    target_offset_mm: float,
    wall_distance_mm: float,
    residual_shift_mm: float = 0.0,
) -> tuple[float, float]:
    """Compute (n, alpha_k_deg) for a Vernier column designed for design_ior plus residual shift."""
    alpha_k_deg = solve_wedge_angle_deg_for_ior(design_ior, target_offset_mm, wall_distance_mm)
    actual_offset = float(target_offset_mm) + float(residual_shift_mm)
    n = solve_ior_sliding_ruler(alpha_k_deg, wall_distance_mm, actual_offset)
    return n, alpha_k_deg


# --- Additional workshop laser method inverse calculators ---

def solve_ior_min_deviation_prism(
    apex_angle_deg: float,
    wall_distance_mm: float,
    min_offset_mm: float,
) -> tuple[float, float]:
    """Compute (n, delta_min_deg) from minimum deviation offset on a wall at distance L."""
    a_rad = math.radians(float(apex_angle_deg))
    denom = math.sin(a_rad * 0.5)
    if abs(denom) < 1e-9:
        raise ValueError("Prism apex angle must be non-zero.")
    delta_min = math.atan(float(min_offset_mm) / max(float(wall_distance_mm), 1e-6))
    n = math.sin((a_rad + delta_min) * 0.5) / denom
    return n, math.degrees(delta_min)


def solve_ior_tir_critical_angle(critical_angle_deg: float) -> float:
    """Compute IOR n = 1 / sin(theta_c) from critical total-internal-reflection angle."""
    s = math.sin(math.radians(float(critical_angle_deg)))
    if s <= 1e-6:
        raise ValueError("Critical angle must be between 0° and 90°.")
    return 1.0 / s


def solve_ior_tilted_slab(
    thickness_mm: float,
    tilt_angle_deg: float,
    shift_mm: float,
) -> float:
    """Invert lateral displacement of a parallel slab of thickness t tilted at angle theta."""
    t = float(thickness_mm)
    s = float(shift_mm)
    th = math.radians(float(tilt_angle_deg))
    sin_t = math.sin(th)
    cos_t = math.cos(th)
    if t <= 1e-6 or sin_t <= 1e-6:
        raise ValueError("Thickness and tilt angle must be positive.")
    q = 1.0 - s / (t * sin_t)
    if q <= 1e-6 or q >= cos_t - 1e-6:
        raise ValueError(
            "Lateral shift is outside the valid physical range for this thickness and angle."
        )
    return math.sqrt(sin_t * sin_t + (cos_t / q) ** 2)


def solve_ior_brewster_angle(brewster_angle_deg: float) -> float:
    """Compute IOR n = tan(theta_B) from Brewster's polarization null angle."""
    ang = float(brewster_angle_deg)
    if ang <= 1.0 or ang >= 89.0:
        raise ValueError("Brewster angle must be between 1° and 89°.")
    return math.tan(math.radians(ang))


def lens_focal_length_mm(ior: float, radius_mm: float = 100.0) -> float:
    """Return paraxial plano-convex focal length f = R / (n - 1) in millimeters."""
    n = float(ior)
    r = float(radius_mm)
    if n <= 1.01:
        raise ValueError("Refractive index must be greater than 1.01.")
    if r <= 0.0:
        raise ValueError("Radius of curvature must be positive.")
    return r / (n - 1.0)


def solve_ior_calibration_lens(radius_mm: float, focal_length_mm: float) -> float:
    """Compute IOR n = 1 + R / f from a plano-convex calibration lens."""
    r = float(radius_mm)
    f = float(focal_length_mm)
    if r <= 0.0 or f <= 0.0:
        raise ValueError("Radius R and measured focal length f must be positive.")
    return 1.0 + r / f


# ---------------------------------------------------------------------------
# Watertight faceted heightfield solidification
# ---------------------------------------------------------------------------

def _solidify_regular_heightfield(
    px_1d_m: np.ndarray,
    py_1d_m: np.ndarray,
    z_top_m: np.ndarray,
    base_thickness_m: float,
    focal_length_m: float,
    refractive_index: float,
    smooth_top: bool = False,
) -> CausticMeshResult:
    """Build watertight outward-CCW solid with crisp flat-shaded facets for optical test parts.

    Convention: px_1d_m strictly increasing (-W/2 -> +W/2),
                py_1d_m strictly decreasing (+H/2 -> -H/2).
    """
    rows, cols = z_top_m.shape
    h = rows - 1
    w = cols - 1
    grid_count = rows * cols

    px_grid, py_grid = np.meshgrid(px_1d_m, py_1d_m)
    bottom_pts = np.stack([px_grid, py_grid, np.zeros_like(z_top_m)], axis=-1).reshape(-1, 3)
    top_pts = np.stack([px_grid, py_grid, z_top_m], axis=-1).reshape(-1, 3)
    positions = np.concatenate([bottom_pts, top_pts], axis=0).astype(np.float32)

    tris_bottom = _grid_triangles(rows, cols, offset=0, flip=True)
    tris_top = _grid_triangles(rows, cols, offset=grid_count, flip=False)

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

    # North wall (r = 0, +Y outward)
    c_idx = np.arange(cols - 1, dtype=np.uint32)
    b1 = c_idx
    b2 = c_idx + 1
    t1 = b1 + grid_count
    t2 = b2 + grid_count
    tris_north = np.concatenate([
        np.stack([b1, t1, b2], axis=1),
        np.stack([t1, t2, b2], axis=1),
    ], axis=0)

    # South wall (r = h, -Y outward)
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

    if smooth_top:
        # Smooth normals on the curved optical dome, crisp flat normals on bottom & 4 side walls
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
    else:
        # Per-triangle flat render buffers so every prism edge, V-groove, and Vernier step is razor-sharp
        tri_pos = positions[indices]  # (M, 3, 3)
        e1 = tri_pos[:, 1, :].astype(np.float64) - tri_pos[:, 0, :].astype(np.float64)
        e2 = tri_pos[:, 2, :].astype(np.float64) - tri_pos[:, 0, :].astype(np.float64)
        fn = np.cross(e1, e2)
        flen = np.linalg.norm(fn, axis=1, keepdims=True)
        fn = fn / np.where(flen > 1e-18, flen, 1.0)
        render_positions = tri_pos.reshape(-1, 3).astype(np.float32)
        render_normals = np.repeat(fn, 3, axis=0).astype(np.float32)
        render_indices = np.arange(render_positions.shape[0], dtype=np.uint32).reshape(-1, 3)

    physical_width = float(px_1d_m[-1] - px_1d_m[0])
    physical_height = float(py_1d_m[0] - py_1d_m[-1])
    relief_min = float(np.min(z_top_m) - base_thickness_m)
    relief_max = float(np.max(z_top_m) - base_thickness_m)

    sim_params = SolverParams(
        iterations=1,
        artifact_size=max(physical_width, physical_height),
        focal_length=focal_length_m,
        base_thickness=base_thickness_m,
        refractive_index=refractive_index,
    )
    caustic_rgba = _simulate_caustic_projection(
        px_grid, py_grid, z_top_m, physical_width, physical_height, sim_params, output_max_size=256
    )

    return CausticMeshResult(
        positions=positions,
        normals=normals,
        indices=indices,
        render_positions=render_positions,
        render_normals=render_normals,
        render_indices=render_indices,
        top_vertex_count=grid_count,
        grid_width=w,
        grid_height=h,
        physical_width=physical_width,
        physical_height=physical_height,
        base_thickness=float(base_thickness_m),
        focal_length=float(focal_length_m),
        refractive_index=float(refractive_index),
        relief_min=relief_min,
        relief_max=relief_max,
        solve_time_ms=0.0,
        loss_history=[],
        caustic_projection_rgba=caustic_rgba,
    )


# ---------------------------------------------------------------------------
# The 3 Calibration Test-Part Generators
# ---------------------------------------------------------------------------

def generate_twin_edge_prism(
    wedge_angle_deg: float = 25.0,
    width_mm: float = 60.0,
    depth_mm: float = 30.0,
    center_band_mm: float = 12.0,
    base_thickness_mm: float = 10.0,
    wall_distance_mm: float = 200.0,
    refractive_index: float = ACRYLIC_REFRACTIVE_INDEX,
) -> CausticMeshResult:
    """Generate a symmetric diverging twin-wedge prism with a flat center reference band."""
    w_mm = max(20.0, float(width_mm))
    d_mm = max(10.0, float(depth_mm))
    cb_mm = max(2.0, min(w_mm - 8.0, float(center_band_mm)))
    base_mm = max(3.0, float(base_thickness_mm))
    tan_a = math.tan(math.radians(max(2.0, min(55.0, float(wedge_angle_deg)))))

    # Exact breakpoints ensure mathematically sharp V-groove creases
    hw = w_mm * 0.5
    hcb = cb_mm * 0.5
    xs_mm = np.unique(np.concatenate([
        np.linspace(-hw, -hcb, 7),
        np.linspace(-hcb, hcb, 5),
        np.linspace(hcb, hw, 7),
    ]))
    ys_mm = np.linspace(d_mm * 0.5, -d_mm * 0.5, 9)

    z_row = base_mm + np.maximum(0.0, np.abs(xs_mm) - hcb) * tan_a
    z_grid_m = np.tile(z_row[None, :], (ys_mm.size, 1)) * 1e-3

    return _solidify_regular_heightfield(
        xs_mm * 1e-3,
        ys_mm * 1e-3,
        z_grid_m,
        base_thickness_m=base_mm * 1e-3,
        focal_length_m=float(wall_distance_mm) * 1e-3,
        refractive_index=float(refractive_index),
    )


def generate_sliding_split_line_part(
    wedge_angle_deg: float = 25.0,
    width_mm: float = 50.0,
    depth_mm: float = 40.0,
    base_thickness_mm: float = 8.0,
    wall_distance_mm: float = 200.0,
    refractive_index: float = ACRYLIC_REFRACTIVE_INDEX,
) -> CausticMeshResult:
    """Generate the Sliding Split-Line Ruler test block (flat upper strip + single lower wedge)."""
    w_mm = max(20.0, float(width_mm))
    d_mm = max(16.0, float(depth_mm))
    base_mm = max(3.0, float(base_thickness_mm))
    tan_a = math.tan(math.radians(max(2.0, min(55.0, float(wedge_angle_deg)))))

    xs_mm = np.linspace(-w_mm * 0.5, w_mm * 0.5, 11)
    # Sharp transition seam at y = 0 (+0.05 mm flat upper / -0.05 mm wedged lower)
    ys_mm = np.array([
        d_mm * 0.5, d_mm * 0.25, 0.05,
        -0.05, -d_mm * 0.25, -d_mm * 0.5,
    ], dtype=np.float64)

    z_mm = np.empty((ys_mm.size, xs_mm.size), dtype=np.float64)
    wedge_profile = base_mm + (xs_mm - xs_mm[0]) * tan_a
    for r, y in enumerate(ys_mm):
        if y > 0.0:
            z_mm[r, :] = base_mm
        else:
            z_mm[r, :] = wedge_profile

    return _solidify_regular_heightfield(
        xs_mm * 1e-3,
        ys_mm * 1e-3,
        z_mm * 1e-3,
        base_thickness_m=base_mm * 1e-3,
        focal_length_m=float(wall_distance_mm) * 1e-3,
        refractive_index=float(refractive_index),
    )


def generate_calibration_lens(
    radius_mm: float = 100.0,
    width_mm: float = 50.0,
    depth_mm: float = 50.0,
    base_thickness_mm: float = 8.0,
    lens_type: str = "cylindrical",
    refractive_index: float = ACRYLIC_REFRACTIVE_INDEX,
) -> CausticMeshResult:
    """Generate a smooth plano-convex calibration lens (cylindrical or spherical)."""
    w_mm = max(20.0, float(width_mm))
    d_mm = max(20.0, float(depth_mm))
    base_mm = max(3.0, float(base_thickness_mm))
    hw = w_mm * 0.5
    hd = d_mm * 0.5

    if lens_type == "spherical":
        min_r = math.hypot(hw, hd) + 2.0
    else:
        min_r = hw + 2.0
    r_mm = max(min_r, float(radius_mm))

    xs_mm = np.linspace(-hw, hw, 65)
    ys_mm = np.linspace(hd, -hd, 65)
    xg, yg = np.meshgrid(xs_mm, ys_mm)

    if lens_type == "spherical":
        r_max = math.hypot(hw, hd)
        sag_edge = math.sqrt(max(0.0, r_mm * r_mm - r_max * r_max))
        z_mm = base_mm + np.sqrt(np.maximum(0.0, r_mm * r_mm - (xg * xg + yg * yg))) - sag_edge
    else:
        sag_edge = math.sqrt(max(0.0, r_mm * r_mm - hw * hw))
        z_mm = base_mm + np.sqrt(np.maximum(0.0, r_mm * r_mm - xg * xg)) - sag_edge

    focal_m = lens_focal_length_mm(max(1.05, float(refractive_index)), r_mm) * 1e-3
    return _solidify_regular_heightfield(
        xs_mm * 1e-3,
        ys_mm * 1e-3,
        z_mm * 1e-3,
        base_thickness_m=base_mm * 1e-3,
        focal_length_m=focal_m,
        refractive_index=float(refractive_index),
        smooth_top=True,
    )


def generate_vernier_multi_split_scale(
    ior_min: float = 1.30,
    ior_max: float = 1.70,
    ior_step: float = 0.05,
    column_width_mm: float = 10.0,
    depth_mm: float = 40.0,
    base_thickness_mm: float = 8.0,
    wall_distance_mm: float = 200.0,
    target_offset_mm: float = 40.0,
    refractive_index: float = ACRYLIC_REFRACTIVE_INDEX,
) -> CausticMeshResult:
    """Generate the self-contained Vernier Multi-Split Scale stepped wedge tile."""
    n_lo = min(float(ior_min), float(ior_max) - 0.05)
    n_hi = max(float(ior_max), n_lo + 0.05)
    step = max(0.01, float(ior_step))
    count = int(round((n_hi - n_lo) / step)) + 1
    count = max(2, min(17, count))
    ior_values = [n_lo + i * step for i in range(count)]

    col_w = max(4.0, float(column_width_mm))
    d_mm = max(18.0, float(depth_mm))
    base_mm = max(3.0, float(base_thickness_mm))
    total_w = col_w * count
    x_start = -total_w * 0.5
    eps = 0.05  # crisp vertical step wall gap

    # Build X coordinates with sharp column step edges and subtle upper divider grooves
    xs_list: list[float] = []
    col_ranges: list[tuple[int, int, float]] = []
    for k, nk in enumerate(ior_values):
        x0 = x_start + k * col_w
        x1 = x0 + col_w
        lx0 = x0 if k == 0 else x0 + eps
        lx1 = x1 if k == count - 1 else x1 - eps
        i0 = len(xs_list)
        xs_list.extend([lx0, 0.5 * (lx0 + lx1), lx1])
        i1 = len(xs_list) - 1
        col_ranges.append((i0, i1, nk))
    xs_mm = np.array(xs_list, dtype=np.float64)

    ys_mm = np.array([
        d_mm * 0.5, d_mm * 0.25, eps,
        -eps, -d_mm * 0.25, -d_mm * 0.5,
    ], dtype=np.float64)

    z_mm = np.full((ys_mm.size, xs_mm.size), base_mm, dtype=np.float64)
    for i0, i1, nk in col_ranges:
        alpha_k_deg = solve_wedge_angle_deg_for_ior(nk, target_offset_mm, wall_distance_mm)
        tan_a = math.tan(math.radians(max(1.0, min(60.0, alpha_k_deg))))
        x_slice = xs_mm[i0 : i1 + 1]
        ramp = base_mm + (x_slice - x_slice[0]) * tan_a
        for r, y in enumerate(ys_mm):
            if y < 0.0:
                z_mm[r, i0 : i1 + 1] = ramp

    return _solidify_regular_heightfield(
        xs_mm * 1e-3,
        ys_mm * 1e-3,
        z_mm * 1e-3,
        base_thickness_m=base_mm * 1e-3,
        focal_length_m=float(wall_distance_mm) * 1e-3,
        refractive_index=float(refractive_index),
    )


# ---------------------------------------------------------------------------
# 1:1 Printable Wall Ruler SVG Exporter (Sliding Split-Line Ruler)
# ---------------------------------------------------------------------------

def export_sliding_ruler_svg(
    filepath: str | Path,
    wedge_angle_deg: float = 25.0,
    wall_distance_mm: float = 200.0,
    ior_min: float = 1.30,
    ior_max: float = 1.70,
) -> None:
    """Export a 1:1 millimeter-accurate printable SVG ruler for the Sliding Split-Line test.

    Uses 10 SVG user units per millimeter inside viewBox while keeping physical width/height
    in exact 'mm' units so browsers and SVG viewers never clamp small font sizes upward.
    """
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)

    S = 10.0  # SVG user units per millimeter

    n_lo = min(float(ior_min), float(ior_max) - 0.05)
    n_hi = max(float(ior_max), n_lo + 0.05)
    x_max_mm = wedge_deflection_mm(n_hi, wedge_angle_deg, wall_distance_mm)
    if x_max_mm is None:
        raise ValueError("Upper IOR triggers total internal reflection at this wedge angle.")

    left_margin = 16.0
    right_margin = 18.0
    svg_w = max(145.0, left_margin + x_max_mm + right_margin)
    svg_h = 84.0
    baseline_y = 52.0

    # Measure minimum spacing between consecutive 0.05 major ticks to guarantee zero overlap
    steps = int(round((n_hi - n_lo) / 0.01))
    major_positions: list[tuple[float, float]] = []
    for i in range(steps + 1):
        val = round(n_lo + i * 0.01, 2)
        if (round(val * 100) % 5) != 0:
            continue
        dx = wedge_deflection_mm(val, wedge_angle_deg, wall_distance_mm)
        if dx is not None:
            major_positions.append((val, dx))

    if len(major_positions) >= 2:
        min_major_gap_mm = min(
            major_positions[i + 1][1] - major_positions[i][1]
            for i in range(len(major_positions) - 1)
        )
    else:
        min_major_gap_mm = 10.0

    rotate_labels = min_major_gap_mm < 4.5
    tick_font_mm = 1.65 if rotate_labels else min(1.85, max(1.30, min_major_gap_mm * 0.34))

    def u(mm: float) -> float:
        return mm * S

    elems: list[str] = [
        f'<rect x="0" y="0" width="{u(svg_w):.1f}" height="{u(svg_h):.1f}" fill="#ffffff" />',
        f'<rect x="{u(1.5):.1f}" y="{u(1.5):.1f}" width="{u(svg_w - 3.0):.1f}" height="{u(svg_h - 3.0):.1f}" '
        f'fill="none" stroke="#94a3b8" stroke-width="{u(0.3):.2f}" />',
        # Clean 3-line header in generous top band (y = 0..24 mm)
        f'<text x="{u(8.0):.1f}" y="{u(8.0):.1f}" font-family="Arial, Helvetica, sans-serif" '
        f'font-size="{u(2.8):.1f}" font-weight="bold" fill="#0f172a">'
        f'Caustics Engineering &#8212; 1:1 Split-Line IOR Ruler</text>',
        f'<text x="{u(8.0):.1f}" y="{u(13.0):.1f}" font-family="Arial, Helvetica, sans-serif" '
        f'font-size="{u(2.0):.1f}" font-weight="bold" fill="#334155">'
        f'Wedge &#945; = {wedge_angle_deg:.1f}&#176;   |   Wall Distance L = {wall_distance_mm:.0f} mm   |   '
        f'Print at 100% (Actual Size)</text>',
        f'<text x="{u(8.0):.1f}" y="{u(17.5):.1f}" font-family="Arial, Helvetica, sans-serif" '
        f'font-size="{u(1.8):.1f}" fill="#475569">'
        f'Align flat-strip reference beam to 0 REF; read n where lower wedge line meets the scale.</text>',
        # 0 REF vertical dashed marker
        f'<line x1="{u(left_margin):.2f}" y1="{u(29.5):.1f}" x2="{u(left_margin):.2f}" y2="{u(59.0):.1f}" '
        f'stroke="#0284c7" stroke-width="{u(0.5):.2f}" stroke-dasharray="{u(1.5):.1f},{u(1.0):.1f}" />',
        f'<text x="{u(left_margin):.2f}" y="{u(27.5):.1f}" font-family="Consolas, monospace" '
        f'font-size="{u(1.9):.1f}" font-weight="bold" text-anchor="middle" fill="#0284c7">0 REF</text>',
        # Ruler baseline
        f'<line x1="{u(left_margin):.2f}" y1="{u(baseline_y):.1f}" '
        f'x2="{u(left_margin + x_max_mm + 2.0):.2f}" y2="{u(baseline_y):.1f}" '
        f'stroke="#0f172a" stroke-width="{u(0.45):.2f}" />',
    ]

    for i in range(steps + 1):
        val = round(n_lo + i * 0.01, 2)
        dx = wedge_deflection_mm(val, wedge_angle_deg, wall_distance_mm)
        if dx is None:
            break
        tx = left_margin + dx
        is_major = (round(val * 100) % 5) == 0
        tick_h = 9.5 if is_major else 4.5
        stroke_w = 0.42 if is_major else 0.22
        elems.append(
            f'<line x1="{u(tx):.2f}" y1="{u(baseline_y):.1f}" '
            f'x2="{u(tx):.2f}" y2="{u(baseline_y - tick_h):.1f}" '
            f'stroke="#0f172a" stroke-width="{u(stroke_w):.2f}" />'
        )
        if is_major:
            if rotate_labels:
                lx = u(tx + tick_font_mm * 0.32)
                ly = u(baseline_y - tick_h - 1.5)
                elems.append(
                    f'<text x="{lx:.2f}" y="{ly:.2f}" transform="rotate(-90 {lx:.2f} {ly:.2f})" '
                    f'font-family="Consolas, monospace" font-size="{u(tick_font_mm):.1f}" font-weight="bold" '
                    f'text-anchor="start" fill="#0f172a">{val:.2f}</text>'
                )
            else:
                elems.append(
                    f'<text x="{u(tx):.2f}" y="{u(baseline_y - tick_h - 1.8):.1f}" '
                    f'font-family="Consolas, monospace" font-size="{u(tick_font_mm):.1f}" font-weight="bold" '
                    f'text-anchor="middle" fill="#0f172a">{val:.2f}</text>'
                )

    # 50 mm print verification bar well below baseline (y = 70 mm)
    bar_x = left_margin
    bar_y = 70.0
    elems.extend([
        f'<line x1="{u(bar_x):.1f}" y1="{u(bar_y):.1f}" x2="{u(bar_x + 50.0):.1f}" y2="{u(bar_y):.1f}" '
        f'stroke="#0f172a" stroke-width="{u(0.5):.2f}" />',
        f'<line x1="{u(bar_x):.1f}" y1="{u(bar_y - 2.0):.1f}" x2="{u(bar_x):.1f}" y2="{u(bar_y + 2.0):.1f}" '
        f'stroke="#0f172a" stroke-width="{u(0.45):.2f}" />',
        f'<line x1="{u(bar_x + 50.0):.1f}" y1="{u(bar_y - 2.0):.1f}" x2="{u(bar_x + 50.0):.1f}" y2="{u(bar_y + 2.0):.1f}" '
        f'stroke="#0f172a" stroke-width="{u(0.45):.2f}" />',
        f'<text x="{u(bar_x + 25.0):.1f}" y="{u(bar_y + 5.0):.1f}" font-family="Arial, Helvetica, sans-serif" '
        f'font-size="{u(1.8):.1f}" text-anchor="middle" fill="#334155">Verify print scale: exactly 50.0 mm</text>',
    ])

    svg = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{svg_w:.2f}mm" height="{svg_h:.2f}mm" '
        f'viewBox="0 0 {u(svg_w):.1f} {u(svg_h):.1f}">\n  '
        + "\n  ".join(elems)
        + "\n</svg>\n"
    )
    path.write_text(svg, encoding="utf-8", newline="\n")
