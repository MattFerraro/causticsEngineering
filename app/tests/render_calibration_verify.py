"""Captures screenshots of all CalibrationDialog tabs and the 3D Vernier tile in OpenGL."""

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


def _pump(ms: int = 220) -> None:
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
    from caustics_app.engine import (
        generate_calibration_lens,
        generate_vernier_multi_split_scale,
    )
    from caustics_app.ui.calibration_dialog import CalibrationDialog
    from caustics_app.ui.main_window import MainWindow

    win = MainWindow(auto_generate=False)
    win.show()
    _pump(300)

    dlg = CalibrationDialog(current_ior=1.49, parent=win)
    dlg.show()
    _pump(240)

    for idx, name in (
        (0, "10_cal_sliding_ruler"),
        (1, "11_cal_vernier_scale"),
        (2, "12_cal_twin_prism"),
        (3, "15_cal_lens_tab"),
        (4, "13_cal_laser_refs"),
    ):
        dlg.tabs.setCurrentIndex(idx)
        _pump(220)
        dlg.grab().save(str(SHOT_DIR / f"{name}.png"))
        print(f"Saved {name}")

    dlg.close()

    # Load 3D Vernier Multi-Split Scale into the live OpenGL viewport!
    vernier_mesh = generate_vernier_multi_split_scale()
    win._on_calibration_preview_mesh(vernier_mesh, "Vernier Multi-Split Scale")
    win.btn_high_contrast.setChecked(True)
    win.viewport.set_camera_preset("iso")
    win.viewport.azimuth_deg = 22.0
    win.viewport.elevation_deg = 32.0
    win.viewport.distance = 3.6
    win.viewport.view_cube.sync_angles(22.0, 32.0)
    win.viewport.update()
    _pump(320)
    win.grab().save(str(SHOT_DIR / "14_cal_vernier_3d_viewport.png"))
    print("Saved 14_cal_vernier_3d_viewport")

    # Load 3D Plano-Convex Calibration Lens into OpenGL viewport!
    lens_mesh = generate_calibration_lens(lens_type="cylindrical")
    win._on_calibration_preview_mesh(lens_mesh, "Plano-Convex Calibration Lens")
    win.btn_high_contrast.setChecked(False)
    win.viewport.azimuth_deg = 34.0
    win.viewport.elevation_deg = 26.0
    win.viewport.distance = 2.6
    win.viewport.view_cube.sync_angles(34.0, 26.0)
    win.viewport.update()
    _pump(320)
    win.grab().save(str(SHOT_DIR / "16_cal_lens_3d_viewport.png"))
    print("Saved 16_cal_lens_3d_viewport")

    win.close()
    print("ALL_CAL_RENDERS_OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
