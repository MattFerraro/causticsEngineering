"""Unit tests for IOR calibration optical math, watertight meshes, SVG ruler, and laser methods."""

from __future__ import annotations

import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

APP_ROOT = Path(__file__).resolve().parents[1]
if str(APP_ROOT) not in sys.path:
    sys.path.insert(0, str(APP_ROOT))

from caustics_app.engine import (  # noqa: E402
    export_3mf,
    export_obj,
    export_sliding_ruler_svg,
    export_stl,
    generate_calibration_lens,
    generate_sliding_split_line_part,
    generate_twin_edge_prism,
    generate_vernier_multi_split_scale,
    lens_focal_length_mm,
    solve_ior_brewster_angle,
    solve_ior_calibration_lens,
    solve_ior_min_deviation_prism,
    solve_ior_sliding_ruler,
    solve_ior_tilted_slab,
    solve_ior_tir_critical_angle,
    solve_ior_twin_edge_prism,
    solve_ior_vernier_column,
    solve_wedge_angle_deg_for_ior,
    wedge_deflection_mm,
)


def _signed_volume(positions: np.ndarray, indices: np.ndarray) -> float:
    p0 = positions[indices[:, 0]].astype(np.float64)
    p1 = positions[indices[:, 1]].astype(np.float64)
    p2 = positions[indices[:, 2]].astype(np.float64)
    return float(np.sum(np.einsum("ij,ij->i", p0, np.cross(p1, p2))) / 6.0)


def test_split_line_and_twin_prism_round_trip() -> None:
    for true_n in (1.333, 1.490, 1.586, 1.770):
        dx = wedge_deflection_mm(true_n, wedge_angle_deg=25.0, wall_distance_mm=200.0)
        assert dx is not None and dx > 10.0

        n_s = solve_ior_sliding_ruler(25.0, 200.0, dx)
        assert abs(n_s - true_n) < 1e-9

        n_p, delta_deg = solve_ior_twin_edge_prism(25.0, 200.0, 2.0 * dx)
        assert abs(n_p - true_n) < 1e-9
        assert delta_deg > 0.0

    # TIR detection for very steep wedge + high IOR
    assert wedge_deflection_mm(2.417, wedge_angle_deg=45.0, wall_distance_mm=200.0) is None


def test_vernier_column_exact_design_and_residual() -> None:
    target_offset = 40.0
    wall_l = 200.0
    for nk in (1.30, 1.40, 1.49, 1.55, 1.70):
        alpha_k = solve_wedge_angle_deg_for_ior(nk, target_offset, wall_l)
        actual_mm = wedge_deflection_mm(nk, alpha_k, wall_l)
        assert actual_mm is not None
        assert abs(actual_mm - target_offset) < 1e-8

        # Exact connected match recovers nk precisely
        n_exact, alpha_out = solve_ior_vernier_column(nk, target_offset, wall_l, 0.0)
        assert abs(n_exact - nk) < 1e-9
        assert abs(alpha_out - alpha_k) < 1e-9

        # Test residual shift interpolation
        true_n = nk + 0.02
        actual_true = wedge_deflection_mm(true_n, alpha_k, wall_l)
        assert actual_true is not None
        n_interp, _ = solve_ior_vernier_column(nk, target_offset, wall_l, actual_true - target_offset)
        assert abs(n_interp - true_n) < 1e-9


def test_other_laser_method_calculators() -> None:
    # 1. Minimum deviation 60 deg prism
    a_deg = 60.0
    true_n = 1.517
    delta_min = 2.0 * math.asin(true_n * math.sin(math.radians(a_deg) * 0.5)) - math.radians(a_deg)
    d_min = 300.0 * math.tan(delta_min)
    n_md, dm_deg = solve_ior_min_deviation_prism(a_deg, 300.0, d_min)
    assert abs(n_md - true_n) < 1e-9
    assert abs(dm_deg - math.degrees(delta_min)) < 1e-9

    # 2. TIR critical angle
    theta_c = math.degrees(math.asin(1.0 / 1.49))
    assert abs(solve_ior_tir_critical_angle(theta_c) - 1.49) < 1e-9

    # 3. Tilted parallel slab round trip
    t_mm = 40.0
    th = math.radians(45.0)
    s_mm = t_mm * math.sin(th) * (1.0 - math.cos(th) / math.sqrt(1.49 ** 2 - math.sin(th) ** 2))
    assert abs(solve_ior_tilted_slab(t_mm, 45.0, s_mm) - 1.49) < 1e-9

    # 4. Brewster's angle null
    theta_b = math.degrees(math.atan(1.586))
    assert abs(solve_ior_brewster_angle(theta_b) - 1.586) < 1e-9


def test_all_calibration_meshes_watertight_and_exportable(tmp_path: Path) -> None:
    parts = {
        "twin_edge_prism": generate_twin_edge_prism(),
        "sliding_split_line": generate_sliding_split_line_part(),
        "vernier_multi_split": generate_vernier_multi_split_scale(),
    }
    for name, mesh in parts.items():
        assert np.all(np.isfinite(mesh.positions)), f"{name} has non-finite positions"
        assert np.all(np.isfinite(mesh.normals)), f"{name} has non-finite normals"
        assert np.all(np.isfinite(mesh.render_positions))
        assert np.all(np.isfinite(mesh.render_normals))
        assert mesh.relief_max > 0.002, f"{name} relief too small: {mesh.relief_max}"
        vol = _signed_volume(mesh.positions, mesh.indices)
        assert vol > 0.0, f"{name} expected positive signed volume, got {vol}"

        obj_p = tmp_path / f"{name}.obj"
        stl_p = tmp_path / f"{name}.stl"
        tmf_p = tmp_path / f"{name}.3mf"
        export_obj(mesh, obj_p)
        export_stl(mesh, stl_p)
        export_3mf(mesh, tmf_p)
        obj_header = "\n".join(obj_p.read_text(encoding="utf-8").splitlines()[:5])
        assert "millimeters" in obj_header
        assert "# size_mm " in obj_header
        stl_bytes = stl_p.read_bytes()
        assert len(stl_bytes) == 84 + 50 * mesh.indices.shape[0]
        assert b"millimeters" in stl_bytes[:80]
        stl_dtype = np.dtype([
            ("normal", "<f4", (3,)),
            ("v0", "<f4", (3,)),
            ("v1", "<f4", (3,)),
            ("v2", "<f4", (3,)),
            ("attr", "<u2"),
        ])
        stl_recs = np.frombuffer(stl_bytes[84:], dtype=stl_dtype)
        stl_xs = np.concatenate([stl_recs["v0"][:, 0], stl_recs["v1"][:, 0], stl_recs["v2"][:, 0]])
        assert abs((float(np.max(stl_xs)) - float(np.min(stl_xs))) - mesh.physical_width * 1000.0) < 0.05
        with zipfile.ZipFile(tmf_p, "r") as zf:
            assert "3D/3dmodel.model" in zf.namelist()


def test_export_sliding_ruler_svg_valid(tmp_path: Path) -> None:
    svg_path = tmp_path / "ruler.svg"
    export_sliding_ruler_svg(svg_path, wedge_angle_deg=25.0, wall_distance_mm=200.0, ior_min=1.30, ior_max=1.70)
    text = svg_path.read_text(encoding="utf-8")
    root = ET.fromstring(text)
    assert root.attrib["width"].endswith("mm")
    assert root.attrib["height"].endswith("mm")
    w_mm = float(root.attrib["width"][:-2])
    h_mm = float(root.attrib["height"][:-2])
    vx, vy, vw, vh = (float(p) for p in root.attrib["viewBox"].split())
    assert (vx, vy) == (0.0, 0.0)
    assert abs(vw - w_mm * 10.0) < 0.2
    assert abs(vh - h_mm * 10.0) < 0.2
    # All font-sizes must be >= 12 SVG user units so browsers never clamp them upward
    for el in root.iter():
        if "font-size" in el.attrib:
            assert float(el.attrib["font-size"]) >= 12.0
    assert "0 REF" in text
    assert "50.0 mm" in text
    for lbl in ("1.30", "1.40", "1.50", "1.60", "1.70"):
        assert lbl in text


def test_calibration_lens_math_and_mesh(tmp_path: Path) -> None:
    """Verify exact f = R / (n - 1) round-trip and smooth watertight cylindrical/spherical meshes."""
    for true_n in (1.333, 1.490, 1.517, 1.586):
        f_mm = lens_focal_length_mm(true_n, radius_mm=100.0)
        assert abs(solve_ior_calibration_lens(100.0, f_mm) - true_n) < 1e-9

    for lens_type in ("cylindrical", "spherical"):
        mesh = generate_calibration_lens(
            radius_mm=100.0,
            width_mm=50.0,
            depth_mm=50.0,
            base_thickness_mm=8.0,
            lens_type=lens_type,
        )
        assert np.all(np.isfinite(mesh.positions))
        assert np.all(np.isfinite(mesh.normals))
        assert np.all(np.isfinite(mesh.render_positions))
        assert np.all(np.isfinite(mesh.render_normals))
        assert abs(mesh.base_thickness - 0.008) < 1e-6
        assert mesh.relief_max > 0.0025
        vol = _signed_volume(mesh.positions, mesh.indices)
        assert vol > 0.0, f"{lens_type} lens expected positive signed volume, got {vol}"

        tmf_p = tmp_path / f"lens_{lens_type}.3mf"
        export_3mf(mesh, tmf_p)
        with zipfile.ZipFile(tmf_p, "r") as zf:
            assert "3D/3dmodel.model" in zf.namelist()
