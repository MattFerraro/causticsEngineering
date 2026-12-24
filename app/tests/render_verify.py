"""Captures real OpenGL screenshots of every required view mode and new UI features."""

from __future__ import annotations

import sys
from pathlib import Path

from PySide6.QtCore import QEventLoop, QTimer
from PySide6.QtGui import QSurfaceFormat
from PySide6.QtWidgets import QApplication

APP_ROOT = Path(__file__).resolve().parents[1]
if str(APP_ROOT) not in sys.path:
    sys.path.insert(0, str(APP_ROOT))

SHOT_DIR = APP_ROOT / "test_screenshots"


def _pump(ms: int = 250) -> None:
    loop = QEventLoop()
    QTimer.singleShot(ms, loop.quit)
    loop.exec()
    QApplication.processEvents()


def main() -> int:
    SHOT_DIR.mkdir(parents=True, exist_ok=True)
    fmt = QSurfaceFormat()
    fmt.setVersion(3, 3)
    fmt.setProfile(QSurfaceFormat.OpenGLContextProfile.CoreProfile)
    fmt.setDepthBufferSize(24)
    fmt.setSamples(4)
    QSurfaceFormat.setDefaultFormat(fmt)

    app = QApplication(sys.argv)
    from caustics_app.ui.crop_dialog import CropDialog
    from caustics_app.ui.main_window import MainWindow

    win = MainWindow(auto_generate=False)
    win.show()
    _pump(400)

    # Generate the bundled cat mesh at 128 px
    win.generate_mesh()
    for _ in range(120):
        _pump(150)
        if win._mesh_result is not None:
            break
    assert win._mesh_result is not None, "Mesh generation did not finish in time."
    _pump(350)

    # Trigger one edit so Undo button appears enabled for inspection
    win.sld_contrast.set_value(1.15)
    win._commit_history("Adjust Contrast")

    def snap(name: str) -> None:
        win.viewport.update()
        _pump(280)
        win.grab().save(str(SHOT_DIR / f"{name}.png"))
        win.viewport.grabFramebuffer().save(str(SHOT_DIR / f"{name}_gl.png"))
        print(f"Saved {name}")

    # 1. Solid Object (Perspective) - shows ViewCube, sharp corners, emerald bar, numeric inputs, .3MF, Undo/Redo
    win._set_view_mode_btn("solid")
    win._set_projection_btn("perspective")
    win.btn_high_contrast.setChecked(False)
    win.btn_shadows.setChecked(True)
    win.viewport.set_camera_preset("iso")
    snap("01_solid_perspective")

    # 2. Solid Object (Orthographic)
    win._set_projection_btn("orthographic")
    snap("02_solid_orthographic")

    # 3. Wire Edges -> Wireframe
    win._set_projection_btn("perspective")
    win._set_view_mode_btn("wire")
    win.btn_wire_frame.setChecked(True)
    win._on_wire_submode_changed("wireframe")
    snap("03_wireframe")

    # 4. Wire Edges -> Vertices
    win.btn_wire_verts.setChecked(True)
    win._on_wire_submode_changed("vertices")
    win.sld_pt_size.setValue(35)
    snap("04_vertices")

    # 5. Solid Object -> High Contrast + Shadows
    win._set_view_mode_btn("solid")
    win.btn_high_contrast.setChecked(True)
    win.btn_shadows.setChecked(True)
    win.viewport.set_camera_preset("iso")
    snap("05_solid_high_contrast_shadows")

    # 6. Preview Render -> Transparent Acrylic with Optical Settings expanded (Material + IOR)
    win.btn_opt_toggle.setChecked(True)
    win._set_view_mode_btn("preview")
    win.btn_show_caustic.setChecked(False)
    win.viewport.set_camera_preset("iso")
    win.viewport.azimuth_deg = 28.0
    win.viewport.elevation_deg = 34.0
    win.viewport.distance = 4.35
    win.viewport.view_cube.sync_angles(28.0, 34.0)
    snap("06_preview_acrylic")

    # 7. Preview Render -> Transparent Acrylic + Caustic Projection
    win.btn_show_caustic.setChecked(True)
    win.viewport.azimuth_deg = 28.0
    win.viewport.elevation_deg = 25.0
    win.viewport.distance = 5.35
    win.viewport.target[1] = 0.72
    win.viewport.view_cube.sync_angles(28.0, 25.0)
    snap("07_preview_acrylic_caustic")

    # 8. Crop & Canvas Size Dialog visual verification
    assert win._original_image is not None
    crop_dlg = CropDialog(win._original_image, (0.12, 0.08, 0.88, 0.92), initial_canvas_mm=140.0, parent=win)
    crop_dlg.show()
    _pump(260)
    crop_dlg.grab().save(str(SHOT_DIR / "08_crop_dialog.png"))
    crop_dlg.close()
    print("Saved 08_crop_dialog")

    # 9. Verify expanded Optical Settings (no Part Scale / Artifact Size) + 140mm Canvas with preserved 15mm base
    from PySide6.QtWidgets import QScrollArea
    scroll_area = win.findChild(QScrollArea)
    assert scroll_area is not None
    win.btn_opt_toggle.setChecked(True)
    win._set_view_mode_btn("solid")
    win.btn_high_contrast.setChecked(False)
    win.viewport.set_camera_preset("iso")
    win.spn_canvas_mm.setValue(140.0)
    win._mesh_result = None
    win.generate_mesh()
    for _ in range(120):
        _pump(150)
        if win._mesh_result is not None:
            break
    assert win._mesh_result is not None
    _pump(220)
    scroll_area.verticalScrollBar().setValue(scroll_area.verticalScrollBar().maximum())
    _pump(220)
    win.grab().save(str(SHOT_DIR / "09_optical_settings.png"))
    print("Saved 09_optical_settings")

    win.close()
    print("ALL_RENDERS_OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
