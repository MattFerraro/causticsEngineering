"""Unit tests for the Caustics Engineering native desktop engine."""

from __future__ import annotations

from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from PIL import Image
import pytest

APP_ROOT = Path(__file__).resolve().parents[1]
if str(APP_ROOT) not in sys.path:
    sys.path.insert(0, str(APP_ROOT))

from caustics_app.engine import (  # noqa: E402
    ACRYLIC_REFRACTIVE_INDEX,
    MATERIAL_PRESETS,
    ImageAdjustments,
    SolverParams,
    discrete_neumann_laplacian,
    engineer_caustics,
    export_3mf,
    export_obj,
    export_stl,
    find_collapse_time_triangle,
    process_image,
    relax_sor_reference,
    solve_neumann_poisson,
)
from caustics_app.ui.history import AppStateSnapshot, UndoHistory  # noqa: E402


def _signed_volume(positions: np.ndarray, indices: np.ndarray) -> float:
    p0 = positions[indices[:, 0]].astype(np.float64)
    p1 = positions[indices[:, 1]].astype(np.float64)
    p2 = positions[indices[:, 2]].astype(np.float64)
    return float(np.sum(np.einsum("ij,ij->i", p0, np.cross(p1, p2))) / 6.0)


def math_close(a: float, b: float, tol: float = 1e-9) -> bool:
    return abs(a - b) <= tol


def test_find_t_exact_collapse_proves_typo_fix() -> None:
    """Counterexample proving x1*v1 in create_mesh.jl line 85 must be x1*v2."""
    t1, t2 = find_collapse_time_triangle(
        p1=(0.0, 0.0),
        p2=(1.0, 0.0),
        p3=(0.0, 1.0),
        dp1=(0.0, 0.0),
        dp2=(0.0, 0.0),
        dp3=(0.0, -1.0),
    )
    assert math_close(t1, 1.0)
    assert math_close(t2, 1.0)

    qa, qb = find_collapse_time_triangle(
        p1=(0.0, 0.0),
        p2=(2.0, 0.0),
        p3=(0.0, 2.0),
        dp1=(0.0, 0.0),
        dp2=(-1.0, 0.5),
        dp3=(0.5, -1.0),
    )
    roots = [r for r in (qa, qb) if r > 0]
    assert roots
    t = min(roots)
    e1 = (2.0 - t, 0.5 * t)
    e2 = (0.5 * t, 2.0 - t)
    assert abs(e1[0] * e2[1] - e1[1] * e2[0]) < 1e-10

    r1, r2 = find_collapse_time_triangle(
        (0.0, 0.0), (1.0, 0.0), (0.0, 1.0),
        (2.0, 3.0), (2.0, 3.0), (2.0, 3.0),
    )
    assert r1 < 0 and r2 < 0


@pytest.mark.parametrize("shape", [(32, 32), (24, 36)])
def test_dct_poisson_matches_sor_and_residual(shape: tuple[int, int]) -> None:
    rng = np.random.default_rng(42)
    rhs = rng.normal(size=shape)
    rhs_zm = rhs - np.mean(rhs)

    u_dct = solve_neumann_poisson(rhs)
    residual = discrete_neumann_laplacian(u_dct) - rhs_zm
    assert float(np.max(np.abs(residual))) < 1e-11

    u_sor = relax_sor_reference(rhs, max_iter=8000, tol=1e-9, omega=1.78)
    assert float(np.max(np.abs(u_dct - u_sor))) < 1e-5


def test_all_image_sliders_affect_normalized_target() -> None:
    """Every exposed image slider must measurably change the normalized caustic target."""
    h, w = 48, 64
    yy, xx = np.indices((h, w), dtype=np.float32)
    r = np.clip(xx / w, 0.0, 1.0)
    g = np.clip(yy / h, 0.0, 1.0)
    b = np.clip(1.0 - xx / w, 0.0, 1.0)
    circle = ((xx - 32.0) ** 2 + (yy - 24.0) ** 2) < 90.0
    r[circle] = 0.98
    g[circle] = 0.15
    b[circle] = 0.10
    arr = (np.stack([r, g, b], axis=-1) * 255.0).astype(np.uint8)
    pil_img = Image.fromarray(arr, mode="RGB")

    base = process_image(pil_img, 64, ImageAdjustments()).normalized_grid
    assert abs(float(np.mean(base)) - 1.0) < 1e-9

    perturbations = {
        "brightness": ImageAdjustments(brightness=0.25),
        "contrast": ImageAdjustments(contrast=1.8),
        "hue": ImageAdjustments(hue=120.0),
        "saturation": ImageAdjustments(saturation=0.1),
        "gamma": ImageAdjustments(gamma=2.0),
        "blur": ImageAdjustments(blur=2.5),
        "invert": ImageAdjustments(invert=True),
    }
    for name, adj in perturbations.items():
        mod = process_image(pil_img, 64, adj).normalized_grid
        diff = float(np.sqrt(np.mean((mod - base) ** 2)))
        assert diff > 1e-2, f"Slider '{name}' had insufficient effect on target (rmse={diff})"


def test_end_to_end_mesh_watertight_and_export(tmp_path: Path) -> None:
    """Verify cat image produces valid watertight mesh and .OBJ / .STL / .3MF exports."""
    sample = APP_ROOT.parent / "examples" / "cat_posing.jpg"
    assert sample.is_file()
    with Image.open(sample) as im:
        proc = process_image(im, 64, ImageAdjustments(contrast=1.2))

    params = SolverParams(iterations=4, artifact_size=0.10, focal_length=0.20, base_thickness=0.015)
    assert params.refractive_index == ACRYLIC_REFRACTIVE_INDEX
    res = engineer_caustics(proc.gray_grid, params)

    assert np.all(np.isfinite(res.positions))
    assert np.all(np.isfinite(res.normals))
    assert np.all(np.isfinite(res.render_positions))
    assert np.all(np.isfinite(res.render_normals))
    assert res.relief_max > res.relief_min + 1e-4

    vol = _signed_volume(res.positions, res.indices)
    assert vol > 0.0, f"Expected positive signed volume, got {vol}"

    assert res.caustic_projection_rgba.ndim == 3
    assert res.caustic_projection_rgba.shape[2] == 4
    assert float(np.std(res.caustic_projection_rgba[..., 0])) > 10.0

    # Verify OBJ export (millimeters)
    obj_path = tmp_path / "cat.obj"
    export_obj(res, obj_path)
    obj_lines = obj_path.read_text(encoding="utf-8").splitlines()
    assert any(ln.startswith("# size_mm ") for ln in obj_lines)
    obj_vlines = [ln for ln in obj_lines if ln.startswith("v ")]
    assert len(obj_vlines) == res.positions.shape[0]
    assert sum(1 for ln in obj_lines if ln.startswith("f ")) == res.indices.shape[0]
    obj_xs = [float(ln.split()[1]) for ln in obj_vlines]
    assert abs((max(obj_xs) - min(obj_xs)) - res.physical_width * 1000.0) < 0.05

    # Verify binary STL export exact byte length and millimeter coordinates
    stl_path = tmp_path / "cat.stl"
    export_stl(res, stl_path)
    stl_bytes = stl_path.read_bytes()
    assert len(stl_bytes) == 84 + 50 * res.indices.shape[0]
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
    assert abs((float(np.max(stl_xs)) - float(np.min(stl_xs))) - res.physical_width * 1000.0) < 0.05

    # Verify 3MF ZIP package, XML schema, millimeter unit, and vertex/triangle counts
    tmf_path = tmp_path / "cat.3mf"
    export_3mf(res, tmf_path)
    with zipfile.ZipFile(tmf_path, "r") as zf:
        names = set(zf.namelist())
        assert "[Content_Types].xml" in names
        assert "_rels/.rels" in names
        assert "3D/3dmodel.model" in names
        root = ET.fromstring(zf.read("3D/3dmodel.model"))
    assert root.attrib["unit"] == "millimeter"
    ns = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
    verts = root.findall(".//m:vertex", ns)
    tris = root.findall(".//m:triangle", ns)
    assert len(verts) == res.positions.shape[0]
    assert len(tris) == res.indices.shape[0]


def test_material_refractive_index_affects_relief() -> None:
    """Lower refractive index materials require deeper relief to reach the same focal length."""
    assert any(name == "Acrylic (PMMA)" and abs(ior - 1.490) < 1e-6 for name, ior in MATERIAL_PRESETS)
    assert any(name == "Water" and abs(ior - 1.333) < 1e-6 for name, ior in MATERIAL_PRESETS)
    assert any(name == "Polycarbonate" and abs(ior - 1.586) < 1e-6 for name, ior in MATERIAL_PRESETS)

    yy, xx = np.indices((40, 40), dtype=np.float64)
    r2 = ((xx - 20.0) / 14.0) ** 2 + ((yy - 20.0) / 14.0) ** 2
    gray = np.clip(np.exp(-r2) + 0.15, 0.05, 1.0)

    res_water = engineer_caustics(gray, SolverParams(iterations=3, refractive_index=1.333))
    res_acrylic = engineer_caustics(gray, SolverParams(iterations=3, refractive_index=1.490))
    res_poly = engineer_caustics(gray, SolverParams(iterations=3, refractive_index=1.586))

    assert res_water.relief_max > res_acrylic.relief_max > res_poly.relief_max


def test_crop_and_undo_redo_history() -> None:
    """Verify normalized crop changes output dimensions/content and UndoHistory works cleanly."""
    arr = np.zeros((100, 200, 3), dtype=np.uint8)
    arr[:, :100, :] = (255, 0, 0)
    arr[:, 100:, :] = (0, 255, 0)
    pil_img = Image.fromarray(arr, mode="RGB")

    # Crop right half (square 100x100 green area)
    cropped = process_image(pil_img, 64, ImageAdjustments(), crop_box=(0.5, 0.0, 1.0, 1.0))
    assert cropped.width == 64
    assert cropped.height == 64
    assert float(np.mean(cropped.adjusted_rgb_uint8[..., 1])) > 250.0
    assert float(np.mean(cropped.adjusted_rgb_uint8[..., 0])) < 5.0

    # Undo/Redo stack behavior
    hist = UndoHistory(max_entries=10)
    s0 = AppStateSnapshot()
    s1 = AppStateSnapshot(contrast=1.5)
    s2 = AppStateSnapshot(contrast=1.5, hue=45.0, material_name="Water", refractive_index=1.333)

    hist.reset(s0, "Init")
    assert not hist.can_undo
    assert not hist.can_redo
    # Duplicate snapshot is ignored
    assert not hist.push(AppStateSnapshot(), "No-op")
    assert hist.push(s1, "Contrast")
    assert hist.push(s2, "Hue & Material")
    assert hist.can_undo and not hist.can_redo

    restored, lbl = hist.undo()
    assert lbl == "Hue & Material"
    assert restored == s1
    assert hist.can_redo

    redone, rlbl = hist.redo()
    assert rlbl == "Hue & Material"
    assert redone == s2

    # Branching edit discards redo stack
    s3 = AppStateSnapshot(contrast=2.0)
    hist.undo()
    hist.push(s3, "New Contrast")
    assert not hist.can_redo
    assert hist.undo_label == "New Contrast"


def test_canvas_size_changes_xy_without_scaling_base_thickness(tmp_path: Path) -> None:
    """Changing canvas size alters X/Y and recomputes optics while preserving Z base thickness."""
    yy, xx = np.indices((32, 32), dtype=np.float64)
    r2 = ((xx - 16.0) / 10.0) ** 2 + ((yy - 16.0) / 10.0) ** 2
    gray = np.clip(np.exp(-r2) + 0.15, 0.05, 1.0)

    r_100 = engineer_caustics(gray, SolverParams(iterations=2, artifact_size=0.10, base_thickness=0.015))
    r_180 = engineer_caustics(gray, SolverParams(iterations=2, artifact_size=0.18, base_thickness=0.015))

    assert abs(r_100.physical_width - 0.10) < 1e-6
    assert abs(r_180.physical_width - 0.18) < 1e-6
    assert abs(r_100.base_thickness - 0.015) < 1e-6
    assert abs(r_180.base_thickness - 0.015) < 1e-6

    # Verify highest top-surface vertex sits strictly at base_thickness (15 mm stock), never scaled!
    top_z_100 = r_100.positions[r_100.top_vertex_count :, 2]
    top_z_180 = r_180.positions[r_180.top_vertex_count :, 2]
    assert abs(float(np.max(top_z_100)) - 0.015) < 1e-5
    assert abs(float(np.max(top_z_180)) - 0.015) < 1e-5
    assert float(np.min(top_z_100)) > 0.0
    assert float(np.min(top_z_180)) > 0.0
    assert abs((float(np.max(top_z_100)) - float(np.min(top_z_100))) - r_100.relief_max) < 1e-5
    assert abs(float(np.min(r_180.positions[:, 2]))) < 1e-6

    # Exported 3MF, OBJ, and STL reflect exact 180 mm X/Y span with 15 mm max stock Z untouched
    tmf_path = tmp_path / "canvas_180.3mf"
    export_3mf(r_180, tmf_path)
    with zipfile.ZipFile(tmf_path, "r") as zf:
        root = ET.fromstring(zf.read("3D/3dmodel.model"))
    ns = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
    xs = [float(el.attrib["x"]) for el in root.findall(".//m:vertex", ns)]
    zs = [float(el.attrib["z"]) for el in root.findall(".//m:vertex", ns)]
    assert abs((max(xs) - min(xs)) - 180.0) < 0.05
    assert abs(max(zs) - 15.0) < 0.05

    obj_path = tmp_path / "canvas_180.obj"
    export_obj(r_180, obj_path)
    obj_xs = [float(ln.split()[1]) for ln in obj_path.read_text(encoding="utf-8").splitlines() if ln.startswith("v ")]
    assert abs((max(obj_xs) - min(obj_xs)) - 180.0) < 0.05

    stl_path = tmp_path / "canvas_180.stl"
    export_stl(r_180, stl_path)
    stl_bytes = stl_path.read_bytes()
    stl_dtype = np.dtype([
        ("normal", "<f4", (3,)),
        ("v0", "<f4", (3,)),
        ("v1", "<f4", (3,)),
        ("v2", "<f4", (3,)),
        ("attr", "<u2"),
    ])
    stl_recs = np.frombuffer(stl_bytes[84:], dtype=stl_dtype)
    stl_xs = np.concatenate([stl_recs["v0"][:, 0], stl_recs["v1"][:, 0], stl_recs["v2"][:, 0]])
    assert abs((float(np.max(stl_xs)) - float(np.min(stl_xs))) - 180.0) < 0.05

    # Verify CropDialog keeps W/H linked to crop aspect ratio and ignores wheel events
    from PySide6.QtWidgets import QApplication
    from caustics_app.ui.crop_dialog import CropDialog

    _app = QApplication.instance() or QApplication([])
    img = Image.fromarray(np.zeros((100, 200, 3), dtype=np.uint8), mode="RGB")
    dlg = CropDialog(img, initial_crop=None, initial_canvas_mm=120.0)
    assert abs(dlg.spn_width_mm.value() - 120.0) < 0.2
    assert abs(dlg.spn_height_mm.value() - 60.0) < 0.2
    dlg.spn_width_mm.setValue(160.0)
    assert abs(dlg.spn_height_mm.value() - 80.0) < 0.2
    assert abs(dlg.selected_canvas_size_mm() - 160.0) < 0.2
    dlg.close()


def test_base_thickness_is_max_z_and_guards_punch_through() -> None:
    """base_thickness sets max Z stock height, carving relief downward and guarding punch-through."""
    yy, xx = np.indices((32, 32), dtype=np.float64)
    r2 = ((xx - 16.0) / 10.0) ** 2 + ((yy - 16.0) / 10.0) ** 2
    gray = np.clip(np.exp(-r2) + 0.15, 0.05, 1.0)

    res = engineer_caustics(gray, SolverParams(iterations=2, artifact_size=0.10, base_thickness=0.020))
    top_z = res.positions[res.top_vertex_count :, 2]
    assert abs(float(np.max(res.positions[:, 2])) - 0.020) < 1e-5
    assert abs(float(np.min(top_z)) - (0.020 - res.relief_max)) < 1e-5

    with pytest.raises(ValueError, match="exceeds stock thickness"):
        engineer_caustics(gray, SolverParams(iterations=2, artifact_size=0.10, base_thickness=0.0005))


def test_optical_controls_ignore_wheel_events() -> None:
    """Every Mesh & Optical Settings control must ignore mouse scroll-wheel events."""
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QApplication

    from caustics_app.ui.main_window import (
        NoWheelComboBox,
        NoWheelDoubleSpinBox,
        NoWheelSpinBox,
    )

    _app = QApplication.instance() or QApplication([])

    def make_wheel_event() -> QWheelEvent:
        return QWheelEvent(
            QPointF(5.0, 5.0),
            QPointF(5.0, 5.0),
            QPoint(0, 0),
            QPoint(0, 120),
            Qt.MouseButton.NoButton,
            Qt.KeyboardModifier.NoModifier,
            Qt.ScrollPhase.NoScrollPhase,
            False,
        )

    cmb = NoWheelComboBox()
    cmb.addItems(["A", "B", "C"])
    cmb.setCurrentIndex(1)
    ev1 = make_wheel_event()
    cmb.wheelEvent(ev1)
    assert not ev1.isAccepted()
    assert cmb.currentIndex() == 1

    spn = NoWheelSpinBox()
    spn.setRange(1, 10)
    spn.setValue(4)
    ev2 = make_wheel_event()
    spn.wheelEvent(ev2)
    assert not ev2.isAccepted()
    assert spn.value() == 4

    dspn = NoWheelDoubleSpinBox()
    dspn.setRange(10.0, 500.0)
    dspn.setValue(100.0)
    ev3 = make_wheel_event()
    dspn.wheelEvent(ev3)
    assert not ev3.isAccepted()
    assert abs(dspn.value() - 100.0) < 1e-6
