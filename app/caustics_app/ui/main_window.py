"""Main native PySide6 desktop window for Caustics Engineering Studio."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from PIL import Image
from PySide6.QtCore import Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QDragEnterEvent, QDropEvent, QImage, QPixmap
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSlider,
    QSpinBox,
    QStackedWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..engine.caustics_solver import (
    ACRYLIC_REFRACTIVE_INDEX,
    MATERIAL_PRESETS,
    CausticMeshResult,
    SolverParams,
    engineer_caustics,
)
from ..engine.exporters import export_3mf, export_obj, export_stl
from ..engine.image_processor import (
    ImageAdjustments,
    ProcessedImage,
    process_image,
    save_working_image,
)
from ..engine.project_io import (
    PROJECT_FILE_EXTENSION,
    ProjectData,
    load_project,
    save_project,
)
from .calibration_dialog import CalibrationDialog
from .crop_dialog import CropDialog
from .gl_viewport import GLViewport
from .history import AppStateSnapshot, UndoHistory
from .theme import DARK_STYLESHEET


def resolve_sample_image_path() -> Path | None:
    """Locate bundled examples/cat_posing.jpg in both source and PyInstaller layouts."""
    candidates: list[Path] = []
    if getattr(sys, "frozen", False) and hasattr(sys, "_MEIPASS"):
        candidates.append(Path(sys._MEIPASS) / "examples" / "cat_posing.jpg")
    here = Path(__file__).resolve()
    candidates.append(here.parents[3] / "examples" / "cat_posing.jpg")
    candidates.append(here.parents[2] / "examples" / "cat_posing.jpg")
    candidates.append(Path.cwd() / "examples" / "cat_posing.jpg")
    for p in candidates:
        if p.is_file():
            return p
    return None


def _numpy_rgb_to_pixmap(rgb: np.ndarray, max_w: int, max_h: int) -> QPixmap:
    rgb_c = np.ascontiguousarray(rgb, dtype=np.uint8)
    h, w, _ = rgb_c.shape
    qimg = QImage(rgb_c.data, w, h, w * 3, QImage.Format.Format_RGB888).copy()
    return QPixmap.fromImage(qimg).scaled(
        max_w, max_h, Qt.AspectRatioMode.KeepAspectRatio, Qt.TransformationMode.SmoothTransformation
    )


def _numpy_gray_to_pixmap(gray: np.ndarray, max_w: int, max_h: int) -> QPixmap:
    g_c = np.ascontiguousarray(gray, dtype=np.uint8)
    h, w = g_c.shape
    qimg = QImage(g_c.data, w, h, w, QImage.Format.Format_Grayscale8).copy()
    return QPixmap.fromImage(qimg).scaled(
        max_w, max_h, Qt.AspectRatioMode.KeepAspectRatio, Qt.TransformationMode.SmoothTransformation
    )


class NoWheelComboBox(QComboBox):
    """ComboBox that ignores scroll-wheel events to prevent accidental edits while scrolling."""

    def wheelEvent(self, event) -> None:
        event.ignore()


class NoWheelSpinBox(QSpinBox):
    """SpinBox that ignores scroll-wheel events to prevent accidental edits while scrolling."""

    def wheelEvent(self, event) -> None:
        event.ignore()


class NoWheelDoubleSpinBox(QDoubleSpinBox):
    """DoubleSpinBox that ignores scroll-wheel events to prevent accidental edits while scrolling."""

    def wheelEvent(self, event) -> None:
        event.ignore()


class SolverWorker(QThread):
    """Background worker running engineer_caustics off the GUI thread."""

    progress = Signal(str, int)
    finished_ok = Signal(object)
    failed = Signal(str)

    def __init__(self, gray_grid: np.ndarray, params: SolverParams) -> None:
        super().__init__()
        self._gray_grid = gray_grid.copy()
        self._params = params

    def run(self) -> None:
        try:
            result = engineer_caustics(
                self._gray_grid,
                self._params,
                progress_cb=lambda stage, pct: self.progress.emit(stage, pct),
            )
            self.finished_ok.emit(result)
        except Exception as exc:  # pragma: no cover - surfaced to UI dialog
            self.failed.emit(str(exc))


class LabeledSlider(QWidget):
    """Slider paired with an inline editable numeric spinbox for exact value entry."""

    value_changed = Signal(float)
    value_committed = Signal(str)  # emitted on slider release or spinbox edit commit

    def __init__(
        self,
        label: str,
        min_val: float,
        max_val: float,
        default_val: float,
        steps: int,
        decimals: int = 2,
        suffix: str = "",
        tooltip: str = "",
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.setObjectName("sliderRow")
        self._label_text = label
        self._min = float(min_val)
        self._max = float(max_val)
        self._default = float(default_val)
        self._steps = int(steps)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 2, 0, 2)
        layout.setSpacing(3)

        top = QHBoxLayout()
        top.setContentsMargins(0, 0, 0, 0)
        self._name_lbl = QLabel(label)
        self._name_lbl.setObjectName("propLabel")

        self._spin = QDoubleSpinBox()
        self._spin.setObjectName("inlinePropSpin")
        self._spin.setButtonSymbols(QAbstractSpinBox.ButtonSymbols.NoButtons)
        self._spin.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self._spin.setRange(self._min, self._max)
        self._spin.setDecimals(decimals)
        self._spin.setSingleStep((self._max - self._min) / max(self._steps, 1))
        self._spin.setSuffix(suffix)
        self._spin.setValue(self._default)
        self._spin.setFixedWidth(68)
        self._spin.valueChanged.connect(self._on_spin_changed)
        self._spin.editingFinished.connect(lambda: self.value_committed.emit(f"Set {self._label_text}"))

        top.addWidget(self._name_lbl)
        top.addStretch()
        top.addWidget(self._spin)
        layout.addLayout(top)

        self._slider = QSlider(Qt.Orientation.Horizontal)
        self._slider.setRange(0, self._steps)
        self._slider.setValue(self._to_tick(default_val))
        self._slider.valueChanged.connect(self._on_tick)
        self._slider.sliderReleased.connect(lambda: self.value_committed.emit(f"Adjust {self._label_text}"))
        layout.addWidget(self._slider)

        if tooltip:
            self.setToolTip(tooltip)
            self._name_lbl.setToolTip(tooltip)
            self._slider.setToolTip(tooltip)
            self._spin.setToolTip(f"{tooltip}\nType an exact value and press Enter.")

    def _to_tick(self, val: float) -> int:
        t = (val - self._min) / max(self._max - self._min, 1e-9)
        return int(round(max(0.0, min(1.0, t)) * self._steps))

    def _from_tick(self, tick: int) -> float:
        return self._min + (tick / max(self._steps, 1)) * (self._max - self._min)

    def _on_tick(self, tick: int) -> None:
        v = self._from_tick(tick)
        self._spin.blockSignals(True)
        self._spin.setValue(v)
        self._spin.blockSignals(False)
        self.value_changed.emit(v)

    def _on_spin_changed(self, v: float) -> None:
        self._slider.blockSignals(True)
        self._slider.setValue(self._to_tick(v))
        self._slider.blockSignals(False)
        self.value_changed.emit(v)

    def value(self) -> float:
        return float(self._spin.value())

    def set_value(self, val: float, emit_signal: bool = True) -> None:
        clamped = max(self._min, min(self._max, float(val)))
        if not emit_signal:
            self._spin.blockSignals(True)
            self._slider.blockSignals(True)
        self._spin.setValue(clamped)
        self._slider.setValue(self._to_tick(clamped))
        if not emit_signal:
            self._spin.blockSignals(False)
            self._slider.blockSignals(False)

    def reset(self) -> None:
        self.set_value(self._default)


class MainWindow(QMainWindow):
    """Primary desktop window for Caustics Engineering Studio."""

    def __init__(self, auto_generate: bool = True) -> None:
        super().__init__()
        self.setWindowTitle("Caustics Engineering Studio")
        self.resize(1380, 860)
        self.setAcceptDrops(True)
        self.setStyleSheet(DARK_STYLESHEET)

        self._original_image: Image.Image | None = None
        self._crop_box: tuple[float, float, float, float] | None = None
        self._source_name: str = "None"
        self._project_path: Path | None = None
        self._processed: ProcessedImage | None = None
        self._mesh_result: CausticMeshResult | None = None
        self._worker: SolverWorker | None = None
        self._preview_mode = "adjusted"  # "adjusted" | "target"

        self._history = UndoHistory(max_entries=100)
        self._applying_history = False

        self._preview_timer = QTimer(self)
        self._preview_timer.setSingleShot(True)
        self._preview_timer.setInterval(35)
        self._preview_timer.timeout.connect(self._update_image_preview)

        self._build_menu()
        self._build_ui()

        self._history.reset(self._capture_snapshot(), "Initial state")
        self._sync_undo_redo_ui()
        self._update_material_badge()

        # Load bundled cat_posing.jpg sample automatically
        sample = resolve_sample_image_path()
        if sample is not None:
            self.load_image_file(sample, trigger_generate=auto_generate)

    # ------------------------------------------------------------------
    # Menu & UI Construction
    # ------------------------------------------------------------------
    def _build_menu(self) -> None:
        menubar = self.menuBar()

        file_menu = menubar.addMenu("&File")
        act_open_proj = QAction("Open &Project...", self)
        act_open_proj.setShortcut("Ctrl+Shift+O")
        act_open_proj.setToolTip("Open a saved .caustic project file.")
        act_open_proj.setStatusTip("Open a saved .caustic project file.")
        act_open_proj.triggered.connect(self._on_open_project_dialog)
        file_menu.addAction(act_open_proj)

        act_save_proj = QAction("&Save Project", self)
        act_save_proj.setShortcut("Ctrl+S")
        act_save_proj.setToolTip("Save the current project (source image, adjustments, crop, optical and viewport settings).")
        act_save_proj.setStatusTip("Save the current project to a .caustic file.")
        act_save_proj.triggered.connect(self._on_save_project)
        file_menu.addAction(act_save_proj)

        act_save_proj_as = QAction("Save Project &As...", self)
        act_save_proj_as.setShortcut("Ctrl+Shift+S")
        act_save_proj_as.setToolTip("Save the current project to a new .caustic file.")
        act_save_proj_as.setStatusTip("Save the current project to a new .caustic file.")
        act_save_proj_as.triggered.connect(self._on_save_project_as)
        file_menu.addAction(act_save_proj_as)

        file_menu.addSeparator()
        act_open = QAction("&Open Image...", self)
        act_open.setShortcut("Ctrl+O")
        act_open.setToolTip("Load a source image from disk to generate a caustic mesh.")
        act_open.triggered.connect(self._on_open_image_dialog)
        file_menu.addAction(act_open)

        act_save_img = QAction("Save &Working Image...", self)
        act_save_img.setShortcut("Ctrl+Shift+I")
        act_save_img.setToolTip("Save the current cropped and adjusted working image (or normalized target) at full cropped resolution.")
        act_save_img.setStatusTip("Save the current working image to a file.")
        act_save_img.triggered.connect(self._on_save_working_image)
        file_menu.addAction(act_save_img)

        act_sample = QAction("Load &Cat Sample", self)
        act_sample.triggered.connect(self._on_load_sample)
        file_menu.addAction(act_sample)

        file_menu.addSeparator()
        act_obj = QAction("Export &.OBJ...", self)
        act_obj.setShortcut("Ctrl+E")
        act_obj.triggered.connect(self._on_export_obj)
        file_menu.addAction(act_obj)

        act_stl = QAction("Export &.STL...", self)
        act_stl.triggered.connect(self._on_export_stl)
        file_menu.addAction(act_stl)

        act_3mf = QAction("Export &.3MF...", self)
        act_3mf.triggered.connect(self._on_export_3mf)
        file_menu.addAction(act_3mf)

        file_menu.addSeparator()
        act_exit = QAction("E&xit", self)
        act_exit.triggered.connect(self.close)
        file_menu.addAction(act_exit)

        edit_menu = menubar.addMenu("&Edit")
        self.act_undo = QAction("&Undo", self)
        self.act_undo.setShortcut("Ctrl+Z")
        self.act_undo.triggered.connect(self._on_undo)
        edit_menu.addAction(self.act_undo)

        self.act_redo = QAction("&Redo", self)
        self.act_redo.setShortcuts(["Ctrl+Y", "Ctrl+Shift+Z"])
        self.act_redo.triggered.connect(self._on_redo)
        edit_menu.addAction(self.act_redo)

        edit_menu.addSeparator()
        act_crop = QAction("&Crop Source Image...", self)
        act_crop.setShortcut("Ctrl+Shift+C")
        act_crop.triggered.connect(self._on_open_crop_dialog)
        edit_menu.addAction(act_crop)

        view_menu = menubar.addMenu("&View")
        for label, fn in (
            ("Wire Edges", lambda: self._set_view_mode_btn("wire")),
            ("Solid Object", lambda: self._set_view_mode_btn("solid")),
            ("Preview Render", lambda: self._set_view_mode_btn("preview")),
        ):
            a = QAction(label, self)
            a.triggered.connect(fn)
            view_menu.addAction(a)

        view_menu.addSeparator()
        act_persp = QAction("Perspective Projection", self)
        act_persp.triggered.connect(lambda: self._set_projection_btn("perspective"))
        view_menu.addAction(act_persp)
        act_ortho = QAction("Orthographic Projection", self)
        act_ortho.triggered.connect(lambda: self._set_projection_btn("orthographic"))
        view_menu.addAction(act_ortho)
        act_reset = QAction("Reset Camera", self)
        act_reset.setShortcut("R")
        act_reset.triggered.connect(lambda: self.viewport.set_camera_preset("reset"))
        view_menu.addAction(act_reset)

        tools_menu = menubar.addMenu("&Tools")
        act_cal = QAction("&IOR Calibration Tools...", self)
        act_cal.setShortcut("Ctrl+K")
        act_cal.triggered.connect(self._on_open_calibration_dialog)
        tools_menu.addAction(act_cal)

    def _build_ui(self) -> None:
        central = QWidget()
        central.setObjectName("centralWidget")
        root_layout = QHBoxLayout(central)
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.setSpacing(0)

        # ---- Left Sidebar (scrollable) ----
        sidebar_frame = QFrame()
        sidebar_frame.setObjectName("sidebar")
        sidebar_frame.setFixedWidth(346)
        sidebar_outer = QVBoxLayout(sidebar_frame)
        sidebar_outer.setContentsMargins(0, 0, 0, 0)
        sidebar_outer.setSpacing(0)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        sidebar_content = QWidget()
        sidebar_content.setObjectName("sidebarContent")
        sl = QVBoxLayout(sidebar_content)
        sl.setContentsMargins(12, 10, 12, 10)
        sl.setSpacing(8)

        # Header
        title = QLabel("Caustics Engineering")
        title.setObjectName("appTitle")
        subtitle = QLabel("Optical surface mesh studio · MattFerraro port")
        subtitle.setObjectName("appSubtitle")
        sl.addWidget(title)
        sl.addWidget(subtitle)

        # Card 1: Source Image & Live Preview
        img_card = QFrame()
        img_card.setObjectName("card")
        ic = QVBoxLayout(img_card)
        ic.setContentsMargins(10, 9, 10, 10)
        ic.setSpacing(7)

        hdr_row = QHBoxLayout()
        hdr_lbl = QLabel("SOURCE IMAGE")
        hdr_lbl.setObjectName("sectionTitle")
        self._file_name_lbl = QLabel("Drop image or upload")
        self._file_name_lbl.setObjectName("mutedLabel")
        hdr_row.addWidget(hdr_lbl)
        hdr_row.addStretch()
        hdr_row.addWidget(self._file_name_lbl)
        ic.addLayout(hdr_row)

        btn_row = QHBoxLayout()
        btn_row.setSpacing(5)
        self.btn_upload = QPushButton("Upload...")
        self.btn_upload.setToolTip(
            "Open a PNG, JPG, BMP, WebP, or TIFF image from your computer to use as the caustic target."
        )
        self.btn_upload.clicked.connect(self._on_open_image_dialog)

        self.btn_crop = QPushButton("Crop...")
        self.btn_crop.setToolTip(
            "Crop the source image and adjust the physical X × Y canvas size (mm) without changing base thickness (Z)."
        )
        self.btn_crop.clicked.connect(self._on_open_crop_dialog)

        self.btn_sample = QPushButton("Cat Sample")
        self.btn_sample.setToolTip("Load the bundled cat_posing.jpg example from MattFerraro/causticsEngineering.")
        self.btn_sample.clicked.connect(self._on_load_sample)

        btn_row.addWidget(self.btn_upload, 3)
        btn_row.addWidget(self.btn_crop, 2)
        btn_row.addWidget(self.btn_sample, 3)
        ic.addLayout(btn_row)

        self.preview_label = QLabel("No image loaded")
        self.preview_label.setObjectName("previewBox")
        self.preview_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.preview_label.setFixedHeight(132)
        self.preview_label.setToolTip("Live preview of the image sent to the caustic mesh solver.")
        ic.addWidget(self.preview_label)

        prev_toggle_row = QHBoxLayout()
        prev_toggle_row.setSpacing(5)
        self.btn_prev_adj = QPushButton("Adjusted")
        self.btn_prev_adj.setObjectName("segButton")
        self.btn_prev_adj.setCheckable(True)
        self.btn_prev_adj.setChecked(True)
        self.btn_prev_adj.setToolTip("Show the color image after crop and image property adjustments.")
        self.btn_prev_tgt = QPushButton("Caustic Target (Gray)")
        self.btn_prev_tgt.setObjectName("segButton")
        self.btn_prev_tgt.setCheckable(True)
        self.btn_prev_tgt.setToolTip(
            "Show the energy-normalized grayscale luminance map directly used to shape the 3D mesh."
        )
        self._prev_group = QButtonGroup(self)
        self._prev_group.setExclusive(True)
        self._prev_group.addButton(self.btn_prev_adj)
        self._prev_group.addButton(self.btn_prev_tgt)
        self.btn_prev_adj.clicked.connect(lambda: self._set_preview_mode("adjusted"))
        self.btn_prev_tgt.clicked.connect(lambda: self._set_preview_mode("target"))
        prev_toggle_row.addWidget(self.btn_prev_adj)
        prev_toggle_row.addWidget(self.btn_prev_tgt)
        ic.addLayout(prev_toggle_row)

        canvas_row = QHBoxLayout()
        canvas_row.setSpacing(6)
        lbl_canvas = QLabel("Canvas Size")
        lbl_canvas.setObjectName("optLabel")
        self.spn_canvas_mm = NoWheelDoubleSpinBox()
        self.spn_canvas_mm.setRange(20.0, 500.0)
        self.spn_canvas_mm.setSingleStep(10.0)
        self.spn_canvas_mm.setDecimals(1)
        self.spn_canvas_mm.setSuffix(" mm")
        self.spn_canvas_mm.setValue(100.0)
        self.spn_canvas_mm.setFixedWidth(88)
        canvas_tip = (
            "Physical length of the longest X/Y edge of the caustic block in millimeters. "
            "Base thickness (Z height) is never scaled so optical properties stay accurate. "
            "Click Generate 3D Mesh after changing to solve exact surface curvature."
        )
        lbl_canvas.setToolTip(canvas_tip)
        self.spn_canvas_mm.setToolTip(canvas_tip)
        self.spn_canvas_mm.valueChanged.connect(lambda _v: self._update_canvas_dims_label())
        self.spn_canvas_mm.editingFinished.connect(lambda: self._commit_history("Change canvas size"))

        self.lbl_canvas_dims = QLabel("100.0 × 100.0 mm")
        self.lbl_canvas_dims.setObjectName("statsLabel")
        self.lbl_canvas_dims.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.lbl_canvas_dims.setToolTip("Resulting physical X × Y footprint based on the current crop aspect ratio.")

        canvas_row.addWidget(lbl_canvas)
        canvas_row.addWidget(self.spn_canvas_mm)
        canvas_row.addStretch()
        canvas_row.addWidget(self.lbl_canvas_dims)
        ic.addLayout(canvas_row)
        sl.addWidget(img_card)

        # Card 2: Image Properties (slider + direct numeric input)
        adj_card = QFrame()
        adj_card.setObjectName("card")
        ac = QVBoxLayout(adj_card)
        ac.setContentsMargins(10, 9, 10, 10)
        ac.setSpacing(4)

        adj_hdr = QHBoxLayout()
        adj_title = QLabel("IMAGE PROPERTIES")
        adj_title.setObjectName("sectionTitle")
        btn_reset_adj = QPushButton("Reset")
        btn_reset_adj.setObjectName("presetBtn")
        btn_reset_adj.setToolTip("Reset all image adjustment sliders and Invert back to their default values.")
        btn_reset_adj.clicked.connect(self._reset_adjustments)
        adj_hdr.addWidget(adj_title)
        adj_hdr.addStretch()
        adj_hdr.addWidget(btn_reset_adj)
        ac.addLayout(adj_hdr)

        self.sld_brightness = LabeledSlider(
            "Brightness (Shadow Lift)", -0.50, 0.50, 0.0, 200, decimals=2,
            tooltip=(
                "Additive luminance offset applied before energy normalization. Raises dark areas to "
                "prevent extreme surface pinching and softens contrast between light and shadow."
            ),
        )
        self.sld_contrast = LabeledSlider(
            "Contrast", 0.20, 3.00, 1.0, 280, decimals=2,
            tooltip="Scales tonal separation around mid-gray. Higher contrast deepens the sculpted caustic relief.",
        )
        self.sld_hue = LabeledSlider(
            "Hue", -180.0, 180.0, 0.0, 360, decimals=0, suffix="°",
            tooltip=(
                "Rotates colors in HSL space before grayscale conversion. Because green contributes more "
                "luminance than blue, shifting hue redistributes brightness across colored regions."
            ),
        )
        self.sld_saturation = LabeledSlider(
            "Saturation", 0.00, 2.00, 1.0, 200, decimals=2,
            tooltip="Scales color vividness before Rec. 601 luminance conversion, shifting relative brightness of colored areas.",
        )
        self.sld_gamma = LabeledSlider(
            "Gamma", 0.30, 3.00, 1.0, 270, decimals=2,
            tooltip="Applies a midtone power curve (values < 1 brighten midtones; values > 1 darken midtones).",
        )
        self.sld_blur = LabeledSlider(
            "Smoothing (Blur)", 0.0, 8.0, 0.0, 80, decimals=1, suffix=" px",
            tooltip="Gaussian blur applied before solving to reduce high-frequency noise and sharp machining spikes.",
        )
        self.chk_invert = QCheckBox("Invert luminance")
        self.chk_invert.setToolTip("Swaps bright and dark regions (helpful for dark artwork on a light background).")

        for w in (
            self.sld_brightness,
            self.sld_contrast,
            self.sld_hue,
            self.sld_saturation,
            self.sld_gamma,
            self.sld_blur,
        ):
            w.value_changed.connect(self._schedule_preview_update)
            w.value_committed.connect(self._commit_history)
            ac.addWidget(w)
        self.chk_invert.stateChanged.connect(self._on_invert_changed)
        ac.addWidget(self.chk_invert)
        sl.addWidget(adj_card)

        # Card 3: Collapsible Mesh & Optical Settings (with Material & Refractive Index!)
        opt_card = QFrame()
        opt_card.setObjectName("card")
        oc = QVBoxLayout(opt_card)
        oc.setContentsMargins(10, 9, 10, 9)
        oc.setSpacing(6)

        self.btn_opt_toggle = QToolButton()
        self.btn_opt_toggle.setObjectName("collapsibleToggle")
        self.btn_opt_toggle.setText("MESH & OPTICAL SETTINGS")
        self.btn_opt_toggle.setToolTip("Show or hide mesh resolution, material refractive index, and physical dimension settings.")
        self.btn_opt_toggle.setArrowType(Qt.ArrowType.RightArrow)
        self.btn_opt_toggle.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.btn_opt_toggle.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.btn_opt_toggle.setCheckable(True)
        self.btn_opt_toggle.setChecked(False)
        oc.addWidget(self.btn_opt_toggle)

        self.opt_body = QWidget()
        self.opt_body.setObjectName("optBody")
        self.opt_body.setVisible(False)
        ob = QVBoxLayout(self.opt_body)
        ob.setContentsMargins(0, 4, 0, 2)
        ob.setSpacing(6)

        res_row = QHBoxLayout()
        lbl_res = QLabel("Mesh Resolution")
        lbl_res.setObjectName("optLabel")
        self.cmb_resolution = NoWheelComboBox()
        self.cmb_resolution.addItem("64 px (Fast)", 64)
        self.cmb_resolution.addItem("128 px (Balanced)", 128)
        self.cmb_resolution.addItem("256 px (High)", 256)
        self.cmb_resolution.addItem("512 px (Ultra)", 512)
        self.cmb_resolution.setCurrentIndex(1)
        res_tip = "Grid resolution along the longest image edge. Higher values capture finer detail but increase triangle count and solve time."
        lbl_res.setToolTip(res_tip)
        self.cmb_resolution.setToolTip(res_tip)
        self.cmb_resolution.currentIndexChanged.connect(self._on_resolution_changed)
        res_row.addWidget(lbl_res)
        res_row.addWidget(self.cmb_resolution)
        ob.addLayout(res_row)

        mat_row = QHBoxLayout()
        lbl_mat = QLabel("Material")
        lbl_mat.setObjectName("optLabel")
        self.cmb_material = NoWheelComboBox()
        for mat_name, mat_ior in MATERIAL_PRESETS:
            label_text = mat_name if mat_ior < 0 else f"{mat_name} ({mat_ior:.3f})"
            self.cmb_material.addItem(label_text, (mat_name, mat_ior))
        mat_tip = "Select a transparent material preset to automatically set the refractive index used by the solver and Preview Render."
        lbl_mat.setToolTip(mat_tip)
        self.cmb_material.setToolTip(mat_tip)
        self.cmb_material.currentIndexChanged.connect(self._on_material_preset_changed)
        mat_row.addWidget(lbl_mat)
        mat_row.addWidget(self.cmb_material)
        ob.addLayout(mat_row)

        ior_row = QHBoxLayout()
        lbl_ior = QLabel("Refractive Index (n)")
        lbl_ior.setObjectName("optLabel")
        self.spn_ior = NoWheelDoubleSpinBox()
        self.spn_ior.setRange(1.050, 3.000)
        self.spn_ior.setSingleStep(0.010)
        self.spn_ior.setDecimals(3)
        self.spn_ior.setValue(ACRYLIC_REFRACTIVE_INDEX)
        ior_tip = (
            "Optical refractive index of the manufactured transparent block. Lower values require deeper surface curvature "
            "to bend light to the same focal distance; higher values produce shallower relief."
        )
        lbl_ior.setToolTip(ior_tip)
        self.spn_ior.setToolTip(ior_tip)
        self.spn_ior.valueChanged.connect(self._on_ior_changed)
        self.spn_ior.editingFinished.connect(lambda: self._commit_history("Change refractive index"))
        ior_row.addWidget(lbl_ior)
        ior_row.addWidget(self.spn_ior)
        ob.addLayout(ior_row)

        self.btn_calibrate = QPushButton("Calibrate IOR...")
        self.btn_calibrate.setObjectName("presetBtn")
        self.btn_calibrate.setToolTip(
            "Open IOR Calibration Tools: export Sliding Split-Line Ruler (with 1:1 SVG ruler), "
            "Vernier Multi-Split Scale, Twin-Edge Prism, or Plano-Convex Calibration Lens test parts, "
            "calculate n, or browse other laser methods."
        )
        self.btn_calibrate.clicked.connect(self._on_open_calibration_dialog)
        ob.addWidget(self.btn_calibrate)

        it_row = QHBoxLayout()
        lbl_it = QLabel("Iterations")
        lbl_it.setObjectName("optLabel")
        self.spn_iterations = NoWheelSpinBox()
        self.spn_iterations.setRange(1, 8)
        self.spn_iterations.setValue(4)
        it_tip = "Number of optimal-transport mesh warping iterations. More iterations sharpen caustic accuracy (default: 4)."
        lbl_it.setToolTip(it_tip)
        self.spn_iterations.setToolTip(it_tip)
        self.spn_iterations.editingFinished.connect(lambda: self._commit_history("Change iterations"))
        it_row.addWidget(lbl_it)
        it_row.addWidget(self.spn_iterations)
        ob.addLayout(it_row)

        fl_row = QHBoxLayout()
        lbl_fl = QLabel("Focal Length (mm)")
        lbl_fl.setObjectName("optLabel")
        self.spn_focal = NoWheelDoubleSpinBox()
        self.spn_focal.setRange(100.0, 1000.0)
        self.spn_focal.setSingleStep(10.0)
        self.spn_focal.setDecimals(1)
        self.spn_focal.setValue(200.0)
        fl_tip = "Distance from the sculpted surface to the screen where the caustic image focuses. Shorter values produce deeper relief."
        lbl_fl.setToolTip(fl_tip)
        self.spn_focal.setToolTip(fl_tip)
        self.spn_focal.editingFinished.connect(lambda: self._commit_history("Change focal length"))
        fl_row.addWidget(lbl_fl)
        fl_row.addWidget(self.spn_focal)
        ob.addLayout(fl_row)

        bt_row = QHBoxLayout()
        lbl_bt = QLabel("Base Thickness (mm)")
        lbl_bt.setObjectName("optLabel")
        self.spn_thickness = NoWheelDoubleSpinBox()
        self.spn_thickness.setRange(5.0, 100.0)
        self.spn_thickness.setSingleStep(1.0)
        self.spn_thickness.setDecimals(1)
        self.spn_thickness.setValue(15.0)
        bt_tip = "Stock material thickness (maximum Z height of the mesh). The caustic relief is carved downward from this top surface."
        lbl_bt.setToolTip(bt_tip)
        self.spn_thickness.setToolTip(bt_tip)
        self.spn_thickness.editingFinished.connect(lambda: self._commit_history("Change base thickness"))
        bt_row.addWidget(lbl_bt)
        bt_row.addWidget(self.spn_thickness)
        ob.addLayout(bt_row)

        oc.addWidget(self.opt_body)
        self.btn_opt_toggle.toggled.connect(self._toggle_opt_section)
        sl.addWidget(opt_card)

        sl.addStretch()
        scroll.setWidget(sidebar_content)
        sidebar_outer.addWidget(scroll, 1)

        # Pinned footer: Generate, Progress Bar, and Export (.OBJ / .STL / .3MF)
        footer = QFrame()
        footer.setObjectName("sidebarFooter")
        fl = QVBoxLayout(footer)
        fl.setContentsMargins(12, 10, 12, 12)
        fl.setSpacing(7)

        self.btn_generate = QPushButton("Generate 3D Mesh")
        self.btn_generate.setObjectName("primaryButton")
        self.btn_generate.setToolTip(
            "Run the Poisson optimal-transport and Snell's-law solver using the current image, crop, and optical settings."
        )
        self.btn_generate.clicked.connect(self.generate_mesh)
        fl.addWidget(self.btn_generate)

        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setValue(0)
        self.progress_bar.setTextVisible(False)
        self.progress_bar.setFixedHeight(9)
        self.progress_bar.setToolTip("Solver progress for mesh warping, surface reconstruction, solidification, and ray-traced caustic preview.")
        fl.addWidget(self.progress_bar)

        self.lbl_stage = QLabel("Ready")
        self.lbl_stage.setObjectName("stageLabel")
        fl.addWidget(self.lbl_stage)

        exp_row = QHBoxLayout()
        exp_row.setSpacing(5)
        self.btn_export_obj = QPushButton("Export .OBJ")
        self.btn_export_obj.setEnabled(False)
        self.btn_export_obj.setToolTip("Save the watertight mesh as a Wavefront .OBJ file (units: millimeters).")
        self.btn_export_obj.clicked.connect(self._on_export_obj)

        self.btn_export_stl = QPushButton("Export .STL")
        self.btn_export_stl.setEnabled(False)
        self.btn_export_stl.setToolTip("Save the watertight mesh as a binary .STL file for 3D printing or CNC machining (units: millimeters).")
        self.btn_export_stl.clicked.connect(self._on_export_stl)

        self.btn_export_3mf = QPushButton("Export .3MF")
        self.btn_export_3mf.setEnabled(False)
        self.btn_export_3mf.setToolTip("Save the watertight mesh as a compressed .3MF package for modern slicers (units: millimeters).")
        self.btn_export_3mf.clicked.connect(self._on_export_3mf)

        exp_row.addWidget(self.btn_export_obj)
        exp_row.addWidget(self.btn_export_stl)
        exp_row.addWidget(self.btn_export_3mf)
        fl.addLayout(exp_row)
        sidebar_outer.addWidget(footer)

        root_layout.addWidget(sidebar_frame)

        # ---- Right Panel: Toolbar + 3D OpenGL Viewport (with ViewCube) + Status Bar ----
        right_panel = QWidget()
        right_panel.setObjectName("rightPanel")
        rp = QVBoxLayout(right_panel)
        rp.setContentsMargins(0, 0, 0, 0)
        rp.setSpacing(0)

        # Create viewport before wiring toolbar signals
        self.viewport = GLViewport(self)

        # Top Viewport Toolbar (camera presets replaced by interactive ViewCube in corner!)
        toolbar = QFrame()
        toolbar.setObjectName("viewportToolbar")
        tb = QHBoxLayout(toolbar)
        tb.setContentsMargins(12, 7, 12, 7)
        tb.setSpacing(7)

        # View Mode segmented buttons
        self.btn_mode_wire = QPushButton("Wire Edges")
        self.btn_mode_wire.setToolTip("Inspect mesh topology as either a wireframe or a height-tinted vertex point cloud.")
        self.btn_mode_solid = QPushButton("Solid Object")
        self.btn_mode_solid.setToolTip("Inspect the mesh as an opaque shaded solid with toggles for High Contrast and Shadows.")
        self.btn_mode_preview = QPushButton("Preview Render")
        self.btn_mode_preview.setToolTip("Preview the manufactured transparent block using the selected material's refractive index and optional caustic projection.")
        self._mode_group = QButtonGroup(self)
        self._mode_group.setExclusive(True)
        for btn, mode in (
            (self.btn_mode_wire, "wire"),
            (self.btn_mode_solid, "solid"),
            (self.btn_mode_preview, "preview"),
        ):
            btn.setObjectName("segButton")
            btn.setCheckable(True)
            self._mode_group.addButton(btn)
            btn.clicked.connect(lambda _=False, m=mode: self._on_view_mode_changed(m))
            tb.addWidget(btn)
        self.btn_mode_solid.setChecked(True)

        sep1 = QFrame()
        sep1.setFrameShape(QFrame.Shape.VLine)
        sep1.setStyleSheet("color: #2c374e;")
        tb.addWidget(sep1)

        # Contextual sub-controls stack
        self.sub_stack = QStackedWidget()

        # Page 0: Wire Edges sub-controls
        wire_sub = QWidget()
        wire_sub.setObjectName("subPage")
        ws = QHBoxLayout(wire_sub)
        ws.setContentsMargins(0, 0, 0, 0)
        ws.setSpacing(5)
        self.btn_wire_frame = QPushButton("Wireframe")
        self.btn_wire_frame.setToolTip("Display crisp triangle wireframe edges over a depth-occluded dark shell.")
        self.btn_wire_verts = QPushButton("Vertices")
        self.btn_wire_verts.setToolTip("Display mesh vertices as elevation-colored points to inspect optimal-transport density.")
        self._wire_group = QButtonGroup(self)
        self._wire_group.setExclusive(True)
        for b, sm in ((self.btn_wire_frame, "wireframe"), (self.btn_wire_verts, "vertices")):
            b.setObjectName("toggleChip")
            b.setCheckable(True)
            self._wire_group.addButton(b)
            b.clicked.connect(lambda _=False, s=sm: self._on_wire_submode_changed(s))
            ws.addWidget(b)
        self.btn_wire_frame.setChecked(True)
        self.lbl_pt_size = QLabel("Size")
        self.lbl_pt_size.setObjectName("optLabel")
        self.sld_pt_size = QSlider(Qt.Orientation.Horizontal)
        self.sld_pt_size.setRange(10, 80)
        self.sld_pt_size.setValue(30)
        self.sld_pt_size.setFixedWidth(72)
        self.sld_pt_size.setToolTip("Adjust the displayed point diameter in Vertices view mode.")
        self.sld_pt_size.valueChanged.connect(lambda v: self.viewport.set_point_size(v / 10.0))
        self.lbl_pt_size.setVisible(False)
        self.sld_pt_size.setVisible(False)
        ws.addWidget(self.lbl_pt_size)
        ws.addWidget(self.sld_pt_size)
        ws.addStretch()
        self.sub_stack.addWidget(wire_sub)

        # Page 1: Solid Object sub-controls
        solid_sub = QWidget()
        solid_sub.setObjectName("subPage")
        ss = QHBoxLayout(solid_sub)
        ss.setContentsMargins(0, 0, 0, 0)
        ss.setSpacing(5)
        self.btn_high_contrast = QPushButton("High Contrast")
        self.btn_high_contrast.setObjectName("toggleChip")
        self.btn_high_contrast.setCheckable(True)
        self.btn_high_contrast.setToolTip("Switch to dramatic low-angle raking light to make subtle surface relief undulations pop clearly.")
        self.btn_high_contrast.toggled.connect(self.viewport.set_solid_high_contrast)
        self.btn_shadows = QPushButton("Shadows")
        self.btn_shadows.setObjectName("toggleChip")
        self.btn_shadows.setCheckable(True)
        self.btn_shadows.setChecked(True)
        self.btn_shadows.setToolTip("Toggle real-time soft PCF cast shadows and self-shadowing across the mesh.")
        self.btn_shadows.toggled.connect(self.viewport.set_solid_shadows)
        ss.addWidget(self.btn_high_contrast)
        ss.addWidget(self.btn_shadows)
        ss.addStretch()
        self.sub_stack.addWidget(solid_sub)

        # Page 2: Preview Render sub-controls
        prev_sub = QWidget()
        prev_sub.setObjectName("subPage")
        ps = QHBoxLayout(prev_sub)
        ps.setContentsMargins(0, 0, 0, 0)
        ps.setSpacing(5)
        self.btn_show_caustic = QPushButton("Caustic Projection")
        self.btn_show_caustic.setObjectName("toggleChip")
        self.btn_show_caustic.setCheckable(True)
        self.btn_show_caustic.setChecked(True)
        self.btn_show_caustic.setToolTip("Toggle the floating focal-plane screen displaying the ray-traced caustic image projected by this mesh.")
        self.btn_show_caustic.toggled.connect(self._on_caustic_projection_toggled)
        self.lbl_material_badge = QLabel("Acrylic (PMMA) · n=1.490")
        self.lbl_material_badge.setObjectName("readOnlyBadge")
        self.lbl_material_badge.setToolTip("Active material and refractive index. Change it under Mesh & Optical Settings in the left sidebar.")
        ps.addWidget(self.btn_show_caustic)
        ps.addWidget(self.lbl_material_badge)
        ps.addStretch()
        self.sub_stack.addWidget(prev_sub)

        self.sub_stack.setCurrentIndex(1)
        tb.addWidget(self.sub_stack, 1)

        # Undo / Redo toolbar buttons
        self.btn_undo = QPushButton("Undo")
        self.btn_undo.setObjectName("presetBtn")
        self.btn_undo.clicked.connect(self._on_undo)
        self.btn_redo = QPushButton("Redo")
        self.btn_redo.setObjectName("presetBtn")
        self.btn_redo.clicked.connect(self._on_redo)
        tb.addWidget(self.btn_undo)
        tb.addWidget(self.btn_redo)

        sep2 = QFrame()
        sep2.setFrameShape(QFrame.Shape.VLine)
        sep2.setStyleSheet("color: #2c374e;")
        tb.addWidget(sep2)

        # Projection toggle
        self.btn_proj_persp = QPushButton("Perspective")
        self.btn_proj_persp.setToolTip("View the 3D scene with realistic perspective foreshortening.")
        self.btn_proj_ortho = QPushButton("Orthographic")
        self.btn_proj_ortho.setToolTip("View the 3D scene with parallel projection rays (no perspective distortion).")
        self._proj_group = QButtonGroup(self)
        self._proj_group.setExclusive(True)
        for btn, pmode in (
            (self.btn_proj_persp, "perspective"),
            (self.btn_proj_ortho, "orthographic"),
        ):
            btn.setObjectName("segButton")
            btn.setCheckable(True)
            self._proj_group.addButton(btn)
            btn.clicked.connect(lambda _=False, pm=pmode: self.viewport.set_projection_mode(pm))
            tb.addWidget(btn)
        self.btn_proj_persp.setChecked(True)

        rp.addWidget(toolbar)

        # OpenGL 3D Viewport (ViewCube is overlaid at top-right corner)
        rp.addWidget(self.viewport, 1)

        # Bottom Status Bar
        status_frame = QFrame()
        status_frame.setObjectName("statusBarFrame")
        sb = QHBoxLayout(status_frame)
        sb.setContentsMargins(14, 6, 14, 6)
        sb.setSpacing(14)
        self.lbl_stats = QLabel("No mesh generated yet.")
        self.lbl_stats.setObjectName("statsLabel")
        hint = QLabel("L-Drag Orbit  ·  R-Drag Pan  ·  Scroll Zoom  ·  Click Corner Cube to Snap View")
        hint.setObjectName("hintLabel")
        sb.addWidget(self.lbl_stats)
        sb.addStretch()
        sb.addWidget(hint)
        rp.addWidget(status_frame)

        root_layout.addWidget(right_panel, 1)
        self.setCentralWidget(central)

    # ------------------------------------------------------------------
    # History / Undo-Redo helpers
    # ------------------------------------------------------------------
    def _capture_snapshot(self) -> AppStateSnapshot:
        mat_data = self.cmb_material.currentData()
        mat_name = mat_data[0] if isinstance(mat_data, tuple) else "Custom"
        return AppStateSnapshot(
            brightness=round(self.sld_brightness.value(), 4),
            contrast=round(self.sld_contrast.value(), 4),
            hue=round(self.sld_hue.value(), 2),
            saturation=round(self.sld_saturation.value(), 4),
            gamma=round(self.sld_gamma.value(), 4),
            blur=round(self.sld_blur.value(), 2),
            invert=self.chk_invert.isChecked(),
            crop_box=self._crop_box,
            resolution=int(self.cmb_resolution.currentData()),
            iterations=int(self.spn_iterations.value()),
            material_name=mat_name,
            refractive_index=round(float(self.spn_ior.value()), 3),
            focal_length_mm=round(float(self.spn_focal.value()), 1),
            canvas_size_mm=round(float(self.spn_canvas_mm.value()), 1),
            base_thickness_mm=round(float(self.spn_thickness.value()), 2),
        )

    def _apply_snapshot(self, state: AppStateSnapshot) -> None:
        self._applying_history = True
        try:
            self.sld_brightness.set_value(state.brightness, emit_signal=False)
            self.sld_contrast.set_value(state.contrast, emit_signal=False)
            self.sld_hue.set_value(state.hue, emit_signal=False)
            self.sld_saturation.set_value(state.saturation, emit_signal=False)
            self.sld_gamma.set_value(state.gamma, emit_signal=False)
            self.sld_blur.set_value(state.blur, emit_signal=False)
            self.chk_invert.setChecked(state.invert)
            self._crop_box = state.crop_box
            self._update_crop_button_label()

            res_idx = self.cmb_resolution.findData(state.resolution)
            if res_idx >= 0:
                self.cmb_resolution.setCurrentIndex(res_idx)
            self.spn_iterations.setValue(state.iterations)
            self.spn_focal.setValue(state.focal_length_mm)
            self.spn_canvas_mm.setValue(state.canvas_size_mm)
            self.spn_thickness.setValue(state.base_thickness_mm)
            self._update_canvas_dims_label()

            self.spn_ior.setValue(state.refractive_index)
            self._sync_material_combo_to_ior(state.refractive_index, preferred_name=state.material_name)
            self.viewport.set_refractive_index(state.refractive_index)
            self._update_material_badge()
        finally:
            self._applying_history = False
        self._update_image_preview()

    def _commit_history(self, label: str = "Edit parameters") -> None:
        if self._applying_history:
            return
        if self._history.push(self._capture_snapshot(), label):
            self._sync_undo_redo_ui()

    def _sync_undo_redo_ui(self) -> None:
        can_u = self._history.can_undo
        can_r = self._history.can_redo
        self.btn_undo.setEnabled(can_u)
        self.btn_redo.setEnabled(can_r)
        self.act_undo.setEnabled(can_u)
        self.act_redo.setEnabled(can_r)
        if can_u:
            u_tip = f"Undo: {self._history.undo_label} (Ctrl+Z)"
            self.btn_undo.setToolTip(u_tip)
            self.act_undo.setText(f"&Undo {self._history.undo_label}")
        else:
            self.btn_undo.setToolTip("Nothing to undo (Ctrl+Z)")
            self.act_undo.setText("&Undo")
        if can_r:
            r_tip = f"Redo: {self._history.redo_label} (Ctrl+Y)"
            self.btn_redo.setToolTip(r_tip)
            self.act_redo.setText(f"&Redo {self._history.redo_label}")
        else:
            self.btn_redo.setToolTip("Nothing to redo (Ctrl+Y)")
            self.act_redo.setText("&Redo")

    def _on_undo(self) -> None:
        item = self._history.undo()
        if item is None:
            return
        state, label = item
        self._apply_snapshot(state)
        self._sync_undo_redo_ui()
        self.lbl_stage.setText(f"Undid: {label}")

    def _on_redo(self) -> None:
        item = self._history.redo()
        if item is None:
            return
        state, label = item
        self._apply_snapshot(state)
        self._sync_undo_redo_ui()
        self.lbl_stage.setText(f"Redid: {label}")

    # ------------------------------------------------------------------
    # Material / Refractive Index sync
    # ------------------------------------------------------------------
    def _sync_material_combo_to_ior(self, ior: float, preferred_name: str | None = None) -> None:
        self.cmb_material.blockSignals(True)
        matched_idx = -1
        custom_idx = self.cmb_material.count() - 1
        for i in range(self.cmb_material.count()):
            data = self.cmb_material.itemData(i)
            if not isinstance(data, tuple):
                continue
            name, preset_ior = data
            if preferred_name and name == preferred_name and abs(preset_ior - ior) < 1e-3:
                matched_idx = i
                break
            if preset_ior > 0 and abs(preset_ior - ior) < 1e-3 and matched_idx < 0:
                matched_idx = i
        self.cmb_material.setCurrentIndex(matched_idx if matched_idx >= 0 else custom_idx)
        self.cmb_material.blockSignals(False)

    def _update_material_badge(self) -> None:
        data = self.cmb_material.currentData()
        mat_name = data[0] if isinstance(data, tuple) else "Custom"
        ior = float(self.spn_ior.value())
        self.lbl_material_badge.setText(f"{mat_name} · n={ior:.3f}")

    def _on_material_preset_changed(self, _index: int) -> None:
        data = self.cmb_material.currentData()
        if isinstance(data, tuple) and data[1] > 0:
            self.spn_ior.blockSignals(True)
            self.spn_ior.setValue(float(data[1]))
            self.spn_ior.blockSignals(False)
            self.viewport.set_refractive_index(float(data[1]))
        self._update_material_badge()
        self._commit_history("Change material")

    def _on_ior_changed(self, value: float) -> None:
        self._sync_material_combo_to_ior(value)
        self.viewport.set_refractive_index(value)
        self._update_material_badge()

    def _on_open_calibration_dialog(self) -> None:
        dlg = CalibrationDialog(current_ior=float(self.spn_ior.value()), parent=self)
        dlg.preview_mesh_requested.connect(self._on_calibration_preview_mesh)
        dlg.apply_ior_requested.connect(self._on_apply_calibrated_ior)
        dlg.exec()

    def _on_calibration_preview_mesh(self, result: CausticMeshResult, label: str) -> None:
        self._mesh_result = result
        self.viewport.set_mesh(result)
        self.viewport.set_camera_preset("iso")
        self.btn_export_obj.setEnabled(True)
        self.btn_export_stl.setEnabled(True)
        self.btn_export_3mf.setEnabled(True)
        self.lbl_stage.setText(f"Previewing calibration part: {label}")
        relief_mm = (result.relief_max - result.relief_min) * 1000.0
        self.lbl_stats.setText(
            f"[Calibration: {label}]  |  "
            f"Verts: {result.positions.shape[0]:,}  |  "
            f"Tris: {result.indices.shape[0]:,}  |  "
            f"Size: {result.physical_width * 1000:.1f} × {result.physical_height * 1000:.1f} mm  |  "
            f"Base: {result.base_thickness * 1000:.1f} mm  |  "
            f"Relief: {relief_mm:.2f} mm"
        )

    def _on_apply_calibrated_ior(self, n_value: float) -> None:
        self.spn_ior.setValue(float(n_value))
        self._sync_material_combo_to_ior(float(n_value))
        self.viewport.set_refractive_index(float(n_value))
        self._update_material_badge()
        self._commit_history("Apply calibrated IOR")
        self.lbl_stage.setText(f"Applied calibrated n = {n_value:.3f}")

    # ------------------------------------------------------------------
    # Drag & Drop
    # ------------------------------------------------------------------
    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        if event.mimeData().hasUrls():
            for url in event.mimeData().urls():
                if url.toLocalFile().lower().endswith((".png", ".jpg", ".jpeg", ".bmp", ".webp", ".tif", ".tiff")):
                    event.acceptProposedAction()
                    return
        event.ignore()

    def dropEvent(self, event: QDropEvent) -> None:
        for url in event.mimeData().urls():
            path = Path(url.toLocalFile())
            if path.is_file():
                self.load_image_file(path, trigger_generate=True)
                break

    # ------------------------------------------------------------------
    # Slots & Actions
    # ------------------------------------------------------------------
    def _toggle_opt_section(self, expanded: bool) -> None:
        self.opt_body.setVisible(expanded)
        self.btn_opt_toggle.setArrowType(Qt.ArrowType.DownArrow if expanded else Qt.ArrowType.RightArrow)

    def _set_preview_mode(self, mode: str) -> None:
        self._preview_mode = mode
        self._render_preview_pixmap()
        self._update_canvas_dims_label()

    def _set_view_mode_btn(self, mode: str) -> None:
        mapping = {"wire": self.btn_mode_wire, "solid": self.btn_mode_solid, "preview": self.btn_mode_preview}
        mapping[mode].setChecked(True)
        self._on_view_mode_changed(mode)

    def _set_projection_btn(self, mode: str) -> None:
        if mode == "perspective":
            self.btn_proj_persp.setChecked(True)
        else:
            self.btn_proj_ortho.setChecked(True)
        self.viewport.set_projection_mode(mode)

    def _on_view_mode_changed(self, mode: str) -> None:
        self.viewport.set_view_mode(mode)
        idx = {"wire": 0, "solid": 1, "preview": 2}[mode]
        self.sub_stack.setCurrentIndex(idx)
        if mode == "preview" and self.btn_show_caustic.isChecked():
            self.viewport.target = np.array([0.0, 0.72, 0.0], dtype=np.float64)
            self.viewport.distance = max(self.viewport.distance, 4.8)
        elif mode != "preview":
            self.viewport.target = np.array([0.0, 0.20, 0.0], dtype=np.float64)
        self.viewport.update()

    def _on_wire_submode_changed(self, submode: str) -> None:
        self.viewport.set_wire_submode(submode)
        is_verts = submode == "vertices"
        self.lbl_pt_size.setVisible(is_verts)
        self.sld_pt_size.setVisible(is_verts)

    def _on_caustic_projection_toggled(self, enabled: bool) -> None:
        self.viewport.set_preview_show_caustic(enabled)
        if self.viewport.view_mode == "preview":
            if enabled:
                self.viewport.target = np.array([0.0, 0.72, 0.0], dtype=np.float64)
                self.viewport.distance = max(self.viewport.distance, 4.8)
            else:
                self.viewport.target = np.array([0.0, 0.20, 0.0], dtype=np.float64)
            self.viewport.update()

    def _on_invert_changed(self) -> None:
        self._schedule_preview_update()
        self._commit_history("Toggle invert luminance")

    def _on_resolution_changed(self) -> None:
        self._schedule_preview_update()
        self._commit_history("Change mesh resolution")

    def _update_crop_button_label(self) -> None:
        if self._crop_box is not None:
            self.btn_crop.setText("Crop*")
        else:
            self.btn_crop.setText("Crop...")

    def _on_open_crop_dialog(self) -> None:
        if self._original_image is None:
            QMessageBox.information(self, "No Image", "Load an image before cropping.")
            return
        dlg = CropDialog(
            self._original_image,
            self._crop_box,
            initial_canvas_mm=float(self.spn_canvas_mm.value()),
            parent=self,
        )
        if dlg.exec() == CropDialog.DialogCode.Accepted:
            self._crop_box = dlg.selected_crop_box()
            new_mm = dlg.selected_canvas_size_mm()
            self.spn_canvas_mm.blockSignals(True)
            self.spn_canvas_mm.setValue(new_mm)
            self.spn_canvas_mm.blockSignals(False)
            self._update_crop_button_label()
            self._update_image_preview()
            self._update_canvas_dims_label()
            self._commit_history("Crop & canvas size")

    def _update_canvas_dims_label(self) -> None:
        max_mm = float(self.spn_canvas_mm.value())
        if self._processed is not None:
            w, h = self._processed.width, self._processed.height
        elif self._original_image is not None:
            w, h = self._original_image.size
        else:
            self.lbl_canvas_dims.setText(f"{max_mm:.1f} × {max_mm:.1f} mm")
            return
        if w >= h:
            w_mm = max_mm
            h_mm = max_mm * (h / max(w, 1))
        else:
            h_mm = max_mm
            w_mm = max_mm * (w / max(h, 1))
        self.lbl_canvas_dims.setText(f"{w_mm:.1f} × {h_mm:.1f} mm")

    def _current_adjustments(self) -> ImageAdjustments:
        return ImageAdjustments(
            brightness=self.sld_brightness.value(),
            contrast=self.sld_contrast.value(),
            hue=self.sld_hue.value(),
            saturation=self.sld_saturation.value(),
            gamma=self.sld_gamma.value(),
            blur=self.sld_blur.value(),
            invert=self.chk_invert.isChecked(),
        )

    def _current_solver_params(self) -> SolverParams:
        return SolverParams(
            iterations=int(self.spn_iterations.value()),
            artifact_size=float(self.spn_canvas_mm.value()) / 1000.0,
            focal_length=float(self.spn_focal.value()) / 1000.0,
            base_thickness=float(self.spn_thickness.value()) / 1000.0,
            refractive_index=float(self.spn_ior.value()),
        )

    def _reset_adjustments(self) -> None:
        self.sld_brightness.reset()
        self.sld_contrast.reset()
        self.sld_hue.reset()
        self.sld_saturation.reset()
        self.sld_gamma.reset()
        self.sld_blur.reset()
        self.chk_invert.blockSignals(True)
        self.chk_invert.setChecked(False)
        self.chk_invert.blockSignals(False)
        self._update_image_preview()
        self._commit_history("Reset image properties")

    def _schedule_preview_update(self) -> None:
        if not self._applying_history:
            self._preview_timer.start()

    def _update_image_preview(self) -> None:
        if self._original_image is None:
            return
        max_res = int(self.cmb_resolution.currentData())
        self._processed = process_image(
            self._original_image,
            max_res,
            self._current_adjustments(),
            crop_box=self._crop_box,
        )
        self._render_preview_pixmap()
        self._update_canvas_dims_label()

    def _render_preview_pixmap(self) -> None:
        if self._processed is None:
            return
        pw = max(120, self.preview_label.width() - 8)
        ph = max(100, self.preview_label.height() - 8)
        if self._preview_mode == "adjusted":
            pm = _numpy_rgb_to_pixmap(self._processed.adjusted_rgb_uint8, pw, ph)
        else:
            pm = _numpy_gray_to_pixmap(self._processed.target_preview_uint8, pw, ph)
        self.preview_label.setPixmap(pm)

    def _on_open_image_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open Source Image",
            "",
            "Images (*.png *.jpg *.jpeg *.bmp *.webp *.tif *.tiff);;All Files (*)",
        )
        if path:
            self.load_image_file(Path(path), trigger_generate=True)

    def _on_load_sample(self) -> None:
        sample = resolve_sample_image_path()
        if sample is None:
            QMessageBox.warning(self, "Sample Not Found", "Could not locate examples/cat_posing.jpg.")
            return
        self.load_image_file(sample, trigger_generate=True)

    def _update_window_title(self) -> None:
        if self._project_path is not None:
            self.setWindowTitle(f"Caustics Engineering Studio — {self._project_path.name}")
        else:
            self.setWindowTitle("Caustics Engineering Studio")

    def _build_project_data(self) -> ProjectData:
        snap = self._capture_snapshot()
        viewport_state: dict[str, object] = {
            "view_mode": self.viewport.view_mode,
            "wire_submode": self.viewport.wire_submode,
            "point_size": float(self.viewport.point_size),
            "solid_high_contrast": bool(self.viewport.solid_high_contrast),
            "solid_shadows": bool(self.viewport.solid_shadows),
            "preview_show_caustic": bool(self.viewport.preview_show_caustic),
            "projection_mode": self.viewport.projection_mode,
            "camera": {
                "azimuth_deg": float(self.viewport.azimuth_deg),
                "elevation_deg": float(self.viewport.elevation_deg),
                "distance": float(self.viewport.distance),
                "target": [float(v) for v in self.viewport.target.tolist()],
            },
        }
        return ProjectData(
            source_name=self._source_name,
            source_image=self._original_image.copy() if self._original_image is not None else None,
            preview_mode=self._preview_mode,
            brightness=snap.brightness,
            contrast=snap.contrast,
            hue=snap.hue,
            saturation=snap.saturation,
            gamma=snap.gamma,
            blur=snap.blur,
            invert=snap.invert,
            crop_box=snap.crop_box,
            resolution=snap.resolution,
            iterations=snap.iterations,
            material_name=snap.material_name,
            refractive_index=snap.refractive_index,
            focal_length_mm=snap.focal_length_mm,
            canvas_size_mm=snap.canvas_size_mm,
            base_thickness_mm=snap.base_thickness_mm,
            viewport=viewport_state,
        )

    def _on_save_project(self) -> None:
        if self._project_path is None:
            self._on_save_project_as()
            return
        try:
            saved = save_project(self._build_project_data(), self._project_path)
            self._project_path = saved
            self._update_window_title()
            self.lbl_stage.setText(f"Saved project: {saved.name}")
        except Exception as exc:
            QMessageBox.critical(self, "Save Project Failed", f"Could not save project:\n{exc}")

    def _on_save_project_as(self) -> None:
        if self._project_path is not None:
            default_name = str(self._project_path)
        else:
            stem = Path(self._source_name).stem if self._source_name != "None" else "caustics_project"
            default_name = f"{stem}{PROJECT_FILE_EXTENSION}"
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Project",
            default_name,
            f"Caustics Project (*{PROJECT_FILE_EXTENSION})",
        )
        if not path:
            return
        try:
            saved = save_project(self._build_project_data(), path)
            self._project_path = saved
            self._update_window_title()
            self.lbl_stage.setText(f"Saved project: {saved.name}")
        except Exception as exc:
            QMessageBox.critical(self, "Save Project Failed", f"Could not save project:\n{exc}")

    def _on_open_project_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open Project",
            "",
            f"Caustics Project (*{PROJECT_FILE_EXTENSION});;All Files (*)",
        )
        if path:
            self.load_project_file(Path(path), trigger_generate=True)

    def load_project_file(self, path: Path, trigger_generate: bool = True) -> None:
        try:
            proj = load_project(path)
        except Exception as exc:
            QMessageBox.critical(self, "Open Project Failed", f"Could not open project:\n{exc}")
            return

        self._original_image = proj.source_image.copy() if proj.source_image is not None else None
        self._source_name = proj.source_name
        short_name = (
            self._source_name if len(self._source_name) <= 24 else f"...{self._source_name[-21:]}"
        )
        self._file_name_lbl.setText(short_name)
        self._project_path = path
        self._update_window_title()

        snap = AppStateSnapshot(
            brightness=proj.brightness,
            contrast=proj.contrast,
            hue=proj.hue,
            saturation=proj.saturation,
            gamma=proj.gamma,
            blur=proj.blur,
            invert=proj.invert,
            crop_box=proj.crop_box,
            resolution=proj.resolution,
            iterations=proj.iterations,
            material_name=proj.material_name,
            refractive_index=proj.refractive_index,
            focal_length_mm=proj.focal_length_mm,
            canvas_size_mm=proj.canvas_size_mm,
            base_thickness_mm=proj.base_thickness_mm,
        )
        self._apply_snapshot(snap)

        self._preview_mode = proj.preview_mode if proj.preview_mode in ("adjusted", "target") else "adjusted"
        self.btn_prev_adj.setChecked(self._preview_mode == "adjusted")
        self.btn_prev_tgt.setChecked(self._preview_mode == "target")

        if proj.viewport:
            vp = proj.viewport
            vm = str(vp.get("view_mode", "solid"))
            if vm in ("wire", "solid", "preview"):
                self._set_view_mode_btn(vm)
            ws = str(vp.get("wire_submode", "wireframe"))
            if ws in ("wireframe", "vertices"):
                (self.btn_wire_frame if ws == "wireframe" else self.btn_wire_verts).setChecked(True)
                self._on_wire_submode_changed(ws)
            pt = float(vp.get("point_size", 3.0))
            self.sld_pt_size.setValue(int(round(max(1.0, min(8.0, pt)) * 10.0)))
            self.btn_high_contrast.setChecked(bool(vp.get("solid_high_contrast", False)))
            self.btn_shadows.setChecked(bool(vp.get("solid_shadows", True)))
            self.btn_show_caustic.setChecked(bool(vp.get("preview_show_caustic", True)))
            pm = str(vp.get("projection_mode", "perspective"))
            if pm in ("perspective", "orthographic"):
                self._set_projection_btn(pm)
            cam = vp.get("camera")
            if isinstance(cam, dict):
                self.viewport.azimuth_deg = float(cam.get("azimuth_deg", self.viewport.azimuth_deg))
                self.viewport.elevation_deg = float(cam.get("elevation_deg", self.viewport.elevation_deg))
                self.viewport.distance = float(cam.get("distance", self.viewport.distance))
                tgt = cam.get("target")
                if isinstance(tgt, list) and len(tgt) == 3:
                    self.viewport.target = np.array([float(v) for v in tgt], dtype=np.float64)
                self.viewport.view_cube.sync_angles(self.viewport.azimuth_deg, self.viewport.elevation_deg)
                self.viewport.update()

        self._history.reset(self._capture_snapshot(), f"Opened {path.name}")
        self._sync_undo_redo_ui()
        if self._original_image is not None:
            self._update_image_preview()
            if trigger_generate:
                self.generate_mesh()
        else:
            self._processed = None
            self.preview_label.clear()
            self.preview_label.setText("No image loaded")
        self.lbl_stage.setText(f"Opened project: {path.name}")

    def _on_save_working_image(self) -> None:
        if self._original_image is None:
            QMessageBox.information(self, "No Image", "Load an image before saving the working image.")
            return
        stem = Path(self._source_name).stem if self._source_name != "None" else "caustics"
        suffix = "_target.png" if self._preview_mode == "target" else "_working.png"
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Working Image",
            f"{stem}{suffix}",
            "PNG Image (*.png);;JPEG Image (*.jpg *.jpeg);;BMP Image (*.bmp);;WebP Image (*.webp);;TIFF Image (*.tif *.tiff)",
        )
        if not path:
            return
        try:
            saved = save_working_image(
                self._original_image,
                path,
                self._current_adjustments(),
                crop_box=self._crop_box,
                mode=self._preview_mode,
                blur_reference_res=int(self.cmb_resolution.currentData()),
            )
            self.lbl_stage.setText(f"Saved working image: {saved.name}")
        except Exception as exc:
            QMessageBox.critical(self, "Save Image Failed", f"Could not save working image:\n{exc}")

    def load_image_file(self, path: Path, trigger_generate: bool = False) -> None:
        try:
            with Image.open(path) as im:
                self._original_image = im.convert("RGB").copy()
        except Exception as exc:
            QMessageBox.critical(self, "Image Load Failed", f"Could not open image:\n{exc}")
            return
        self._crop_box = None
        self._project_path = None
        self._update_window_title()
        self._update_crop_button_label()
        self._source_name = path.name
        short_name = path.name if len(path.name) <= 24 else f"...{path.name[-21:]}"
        self._file_name_lbl.setText(short_name)
        self._update_image_preview()
        self._history.reset(self._capture_snapshot(), f"Loaded {path.name}")
        self._sync_undo_redo_ui()
        if trigger_generate:
            self.generate_mesh()

    def generate_mesh(self) -> None:
        if self._original_image is None:
            QMessageBox.information(self, "No Image", "Upload an image or load the Cat Sample first.")
            return
        if self._worker is not None and self._worker.isRunning():
            return
        self._update_image_preview()
        assert self._processed is not None

        params = self._current_solver_params()
        self.btn_generate.setEnabled(False)
        self.progress_bar.setValue(2)
        self.lbl_stage.setText("Starting solver...")

        self._worker = SolverWorker(self._processed.gray_grid, params)
        self._worker.progress.connect(self._on_solver_progress)
        self._worker.finished_ok.connect(self._on_solver_done)
        self._worker.failed.connect(self._on_solver_failed)
        self._worker.start()

    def _on_solver_progress(self, stage: str, percent: int) -> None:
        self.lbl_stage.setText(stage)
        self.progress_bar.setValue(percent)

    def _update_stats_bar(self, result: CausticMeshResult) -> None:
        relief_mm = (result.relief_max - result.relief_min) * 1000.0
        base_mm = result.base_thickness * 1000.0
        min_z_mm = base_mm - relief_mm
        self.lbl_stats.setText(
            f"Verts: {result.positions.shape[0]:,}  |  "
            f"Tris: {result.indices.shape[0]:,}  |  "
            f"Canvas: {result.physical_width * 1000:.1f} × {result.physical_height * 1000:.1f} mm  |  "
            f"Base: {base_mm:.1f} mm  |  "
            f"Relief: {relief_mm:.2f} mm (Min Z: {min_z_mm:.2f} mm)  |  "
            f"n={result.refractive_index:.3f}  |  "
            f"Solve: {result.solve_time_ms:.0f} ms"
        )

    def _on_solver_done(self, result: CausticMeshResult) -> None:
        self._mesh_result = result
        self.viewport.set_mesh(result)
        self.btn_generate.setEnabled(True)
        self.btn_export_obj.setEnabled(True)
        self.btn_export_stl.setEnabled(True)
        self.btn_export_3mf.setEnabled(True)
        self.progress_bar.setValue(100)
        self.lbl_stage.setText(f"Done in {result.solve_time_ms:.0f} ms")
        self._update_stats_bar(result)

    def _on_solver_failed(self, message: str) -> None:
        self.btn_generate.setEnabled(True)
        self.progress_bar.setValue(0)
        self.lbl_stage.setText("Error")
        QMessageBox.critical(self, "Solver Error", f"Failed to generate caustic mesh:\n{message}")

    def _default_export_stem(self) -> str:
        return f"{Path(self._source_name).stem}_caustic"

    def _on_export_obj(self) -> None:
        if self._mesh_result is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Wavefront OBJ", f"{self._default_export_stem()}.obj", "Wavefront OBJ (*.obj)"
        )
        if not path:
            return
        try:
            export_obj(self._mesh_result, path)
            self.lbl_stage.setText(f"Exported {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Export Failed", f"Could not export OBJ:\n{exc}")

    def _on_export_stl(self) -> None:
        if self._mesh_result is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Binary STL", f"{self._default_export_stem()}.stl", "STL Mesh (*.stl)"
        )
        if not path:
            return
        try:
            export_stl(self._mesh_result, path)
            self.lbl_stage.setText(f"Exported {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Export Failed", f"Could not export STL:\n{exc}")

    def _on_export_3mf(self) -> None:
        if self._mesh_result is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export 3MF Package", f"{self._default_export_stem()}.3mf", "3MF Model (*.3mf)"
        )
        if not path:
            return
        try:
            export_3mf(self._mesh_result, path)
            self.lbl_stage.setText(f"Exported {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Export Failed", f"Could not export 3MF:\n{exc}")

    def closeEvent(self, event) -> None:
        if self._worker is not None and self._worker.isRunning():
            self._worker.wait(3000)
        super().closeEvent(event)
