"""Unit tests for .caustic project save/load, full-res working image export, and File-menu placement."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from PIL import Image
import pytest

APP_ROOT = Path(__file__).resolve().parents[1]
if str(APP_ROOT) not in sys.path:
    sys.path.insert(0, str(APP_ROOT))

from caustics_app.engine import (  # noqa: E402
    PROJECT_FILE_EXTENSION,
    ImageAdjustments,
    ProjectData,
    load_project,
    render_working_image,
    save_project,
    save_working_image,
)


def _sample_rgb_image(w: int = 240, h: int = 160) -> Image.Image:
    yy, xx = np.indices((h, w), dtype=np.float32)
    r = np.clip((xx / w) * 255.0, 0, 255)
    g = np.clip((yy / h) * 255.0, 0, 255)
    b = np.clip(((w - xx) / w) * 255.0, 0, 255)
    arr = np.stack([r, g, b], axis=-1).astype(np.uint8)
    return Image.fromarray(arr, mode="RGB")


def test_project_save_and_load_round_trip(tmp_path: Path) -> None:
    src = _sample_rgb_image(120, 80)
    proj = ProjectData(
        source_name="gradient_test.png",
        source_image=src,
        preview_mode="target",
        brightness=0.12,
        contrast=1.45,
        hue=-35.0,
        saturation=0.75,
        gamma=1.30,
        blur=1.5,
        invert=True,
        crop_box=(0.1, 0.2, 0.9, 0.85),
        resolution=256,
        iterations=5,
        material_name="Custom",
        refractive_index=1.543,
        focal_length_mm=320.0,
        canvas_size_mm=160.0,
        base_thickness_mm=22.5,
        viewport={
            "view_mode": "preview",
            "wire_submode": "vertices",
            "point_size": 4.5,
            "solid_high_contrast": True,
            "solid_shadows": False,
            "preview_show_caustic": False,
            "projection_mode": "orthographic",
            "camera": {
                "azimuth_deg": 48.0,
                "elevation_deg": 24.0,
                "distance": 5.2,
                "target": [0.1, 0.5, -0.2],
            },
        },
    )

    out_path = tmp_path / "demo_no_ext"
    saved_path = save_project(proj, out_path)
    assert saved_path.suffix == PROJECT_FILE_EXTENSION
    assert saved_path.is_file()

    loaded = load_project(saved_path)
    assert loaded.source_name == "gradient_test.png"
    assert loaded.source_image is not None
    assert loaded.source_image.size == src.size
    assert np.array_equal(np.asarray(loaded.source_image), np.asarray(src))
    assert loaded.preview_mode == "target"
    assert abs(loaded.brightness - 0.12) < 1e-6
    assert abs(loaded.contrast - 1.45) < 1e-6
    assert abs(loaded.hue + 35.0) < 1e-6
    assert abs(loaded.saturation - 0.75) < 1e-6
    assert abs(loaded.gamma - 1.30) < 1e-6
    assert abs(loaded.blur - 1.5) < 1e-6
    assert loaded.invert is True
    assert loaded.crop_box == pytest.approx((0.1, 0.2, 0.9, 0.85))
    assert loaded.resolution == 256
    assert loaded.iterations == 5
    assert loaded.material_name == "Custom"
    assert abs(loaded.refractive_index - 1.543) < 1e-6
    assert abs(loaded.focal_length_mm - 320.0) < 1e-6
    assert abs(loaded.canvas_size_mm - 160.0) < 1e-6
    assert abs(loaded.base_thickness_mm - 22.5) < 1e-6
    assert loaded.viewport is not None
    assert loaded.viewport["view_mode"] == "preview"
    assert loaded.viewport["projection_mode"] == "orthographic"
    assert loaded.viewport["camera"]["azimuth_deg"] == pytest.approx(48.0)


def test_load_invalid_project_raises(tmp_path: Path) -> None:
    bad = tmp_path / "corrupt.caustic"
    bad.write_text("not a zip archive", encoding="utf-8")
    with pytest.raises(ValueError, match="not a valid archive"):
        load_project(bad)

    import zipfile

    empty_zip = tmp_path / "missing_manifest.caustic"
    with zipfile.ZipFile(empty_zip, "w") as zf:
        zf.writestr("hello.txt", "world")
    with pytest.raises(ValueError, match="missing project.json"):
        load_project(empty_zip)


def test_working_image_render_and_save_full_resolution(tmp_path: Path) -> None:
    src = _sample_rgb_image(240, 160)
    adj = ImageAdjustments(brightness=0.10, contrast=1.3, hue=40.0, blur=0.5, invert=False)
    crop = (0.25, 0.25, 0.75, 0.75)  # 120x80 full cropped pixels

    adj_img = render_working_image(src, adj, crop_box=crop, mode="adjusted", blur_reference_res=64)
    assert adj_img.mode == "RGB"
    assert adj_img.size == (120, 80)

    tgt_img = render_working_image(src, adj, crop_box=crop, mode="target", blur_reference_res=64)
    assert tgt_img.mode == "L"
    assert tgt_img.size == (120, 80)

    png_out = save_working_image(src, tmp_path / "work.png", adj, crop_box=crop, mode="adjusted")
    jpg_out = save_working_image(src, tmp_path / "work.jpg", adj, crop_box=crop, mode="target")
    assert png_out.is_file() and jpg_out.is_file()
    with Image.open(png_out) as im_p:
        assert im_p.size == (120, 80)
        assert im_p.mode == "RGB"
    with Image.open(jpg_out) as im_j:
        assert im_j.size == (120, 80)
        assert im_j.mode == "L"


def test_main_window_menu_only_and_project_restore(tmp_path: Path) -> None:
    from PySide6.QtWidgets import QApplication, QPushButton
    from caustics_app.ui.main_window import MainWindow

    _app = QApplication.instance() or QApplication([])
    win = MainWindow(auto_generate=False)
    try:
        # 1. File menu contains the 4 new actions
        file_menu = next(a.menu() for a in win.menuBar().actions() if a.text() == "&File")
        action_texts = [a.text() for a in file_menu.actions() if not a.isSeparator()]
        assert "Open &Project..." in action_texts
        assert "&Save Project" in action_texts
        assert "Save Project &As..." in action_texts
        assert "Save &Working Image..." in action_texts

        # 2. Zero matching buttons exist in the sidebar or workspace central widget
        workspace_btns = [b.text().lower() for b in win.centralWidget().findChildren(QPushButton)]
        for forbidden in ("save project", "open project", "save working image"):
            assert not any(forbidden in txt for txt in workspace_btns), (
                f"Found forbidden workspace button for '{forbidden}': {workspace_btns}"
            )

        # 3. Round-trip save & load via MainWindow
        src = _sample_rgb_image(100, 80)
        win._original_image = src
        win._source_name = "custom_scene.png"
        win._crop_box = (0.1, 0.1, 0.9, 0.9)
        win.sld_contrast.set_value(1.6)
        win.sld_hue.set_value(25.0)
        win.spn_canvas_mm.setValue(140.0)
        win.spn_focal.setValue(280.0)
        win.spn_thickness.setValue(20.0)
        win._set_preview_mode("target")
        win.btn_prev_tgt.setChecked(True)
        win._set_projection_btn("orthographic")

        proj_file = tmp_path / "roundtrip.caustic"
        save_project(win._build_project_data(), proj_file)

        # Mutate state then restore
        win.sld_contrast.set_value(0.5)
        win.spn_canvas_mm.setValue(60.0)
        win._set_projection_btn("perspective")

        win.load_project_file(proj_file, trigger_generate=False)
        assert win._project_path == proj_file
        assert win._source_name == "custom_scene.png"
        assert abs(win.sld_contrast.value() - 1.6) < 1e-3
        assert abs(win.sld_hue.value() - 25.0) < 1e-3
        assert abs(win.spn_canvas_mm.value() - 140.0) < 1e-3
        assert abs(win.spn_focal.value() - 280.0) < 1e-3
        assert abs(win.spn_thickness.value() - 20.0) < 1e-3
        assert win._preview_mode == "target"
        assert win.viewport.projection_mode == "orthographic"
        assert win._crop_box == pytest.approx((0.1, 0.1, 0.9, 0.9))
    finally:
        win.close()
