"""Entry point for the Caustics Engineering Studio native desktop application."""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

if not getattr(sys, "frozen", False):
    _app_root = str(Path(__file__).resolve().parents[1])
    if _app_root not in sys.path:
        sys.path.insert(0, _app_root)

from PySide6.QtGui import QSurfaceFormat
from PySide6.QtWidgets import QApplication


def _run_smoke_test() -> int:
    """Headless self-check used to validate standalone PyInstaller executable builds."""
    import numpy as np

    from caustics_app.engine import (
        ImageAdjustments,
        SolverParams,
        engineer_caustics,
        export_3mf,
        export_obj,
        export_stl,
        process_image,
    )
    from PIL import Image

    yy, xx = np.indices((48, 48), dtype=np.float32)
    r = np.sqrt(((xx - 24) / 24) ** 2 + ((yy - 24) / 24) ** 2)
    img_arr = np.clip((1.0 - r) * 255.0, 20, 255).astype(np.uint8)
    pil_img = Image.fromarray(np.stack([img_arr, img_arr, img_arr], axis=-1), mode="RGB")

    proc = process_image(pil_img, 48, ImageAdjustments(contrast=1.2))
    res = engineer_caustics(proc.gray_grid, SolverParams(iterations=2))
    assert np.all(np.isfinite(res.positions))
    assert res.relief_max > res.relief_min

    with tempfile.TemporaryDirectory() as tmp:
        obj_path = Path(tmp) / "smoke.obj"
        stl_path = Path(tmp) / "smoke.stl"
        tmf_path = Path(tmp) / "smoke.3mf"
        export_obj(res, obj_path)
        export_stl(res, stl_path)
        export_3mf(res, tmf_path)
        assert obj_path.stat().st_size > 100
        assert stl_path.stat().st_size == 84 + 50 * res.indices.shape[0]
        assert tmf_path.stat().st_size > 200
    print(f"SMOKE_TEST_OK verts={res.positions.shape[0]} tris={res.indices.shape[0]} time_ms={res.solve_time_ms:.1f}")
    return 0


def main() -> int:
    if "--smoke-test" in sys.argv:
        return _run_smoke_test()

    # Configure OpenGL 3.3 Core Profile with 4x MSAA BEFORE creating QApplication
    fmt = QSurfaceFormat()
    fmt.setVersion(3, 3)
    fmt.setProfile(QSurfaceFormat.OpenGLContextProfile.CoreProfile)
    fmt.setDepthBufferSize(24)
    fmt.setSamples(4)
    QSurfaceFormat.setDefaultFormat(fmt)

    app = QApplication(sys.argv)
    app.setApplicationName("Caustics Engineering Studio")

    from caustics_app.ui.main_window import MainWindow

    window = MainWindow(auto_generate=True)
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
