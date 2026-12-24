"""Interactive crop dialog for trimming the source image before caustic generation."""

from __future__ import annotations

import numpy as np
from PIL import Image
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QImage, QMouseEvent, QPainter, QPen, QPixmap
from PySide6.QtWidgets import (
    QButtonGroup,
    QDialog,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)


class _NoWheelDoubleSpinBox(QDoubleSpinBox):
    def wheelEvent(self, event) -> None:
        event.ignore()


def _pil_to_pixmap(img: Image.Image) -> QPixmap:
    rgb = np.ascontiguousarray(np.asarray(img.convert("RGB"), dtype=np.uint8))
    h, w, _ = rgb.shape
    qimg = QImage(rgb.data, w, h, w * 3, QImage.Format.Format_RGB888).copy()
    return QPixmap.fromImage(qimg)


class CropCanvas(QWidget):
    """Interactive image crop canvas with 8 resize handles and rule-of-thirds overlay."""

    crop_changed = Signal()

    def __init__(
        self,
        pil_image: Image.Image,
        initial_crop: tuple[float, float, float, float] | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.setMinimumSize(520, 380)
        self.setMouseTracking(True)

        self._img_w, self._img_h = pil_image.size
        self._pixmap = _pil_to_pixmap(pil_image)
        if initial_crop is not None:
            self._box = list(initial_crop)
        else:
            self._box = [0.0, 0.0, 1.0, 1.0]
        self._aspect_lock: float | None = None  # width / height in pixels

        self._drag_mode: str | None = None  # "move" | handle name
        self._drag_start = QPointF()
        self._box_start: list[float] = list(self._box)

    def crop_box(self) -> tuple[float, float, float, float]:
        x0, y0, x1, y1 = self._box
        return (x0, y0, x1, y1)

    def is_full_image(self) -> bool:
        x0, y0, x1, y1 = self._box
        return x0 <= 1e-3 and y0 <= 1e-3 and x1 >= 0.999 and y1 >= 0.999

    def pixel_size(self) -> tuple[int, int]:
        x0, y0, x1, y1 = self._box
        return (
            max(1, int(round((x1 - x0) * self._img_w))),
            max(1, int(round((y1 - y0) * self._img_h))),
        )

    def reset_full(self) -> None:
        self._box = [0.0, 0.0, 1.0, 1.0]
        self._aspect_lock = None
        self.crop_changed.emit()
        self.update()

    def set_aspect_lock(self, ratio: float | None) -> None:
        self._aspect_lock = ratio
        if ratio is not None:
            # Fit largest centered crop matching requested pixel aspect ratio
            cx = 0.5 * (self._box[0] + self._box[2])
            cy = 0.5 * (self._box[1] + self._box[3])
            cur_w_px = (self._box[2] - self._box[0]) * self._img_w
            cur_h_px = (self._box[3] - self._box[1]) * self._img_h
            if cur_w_px / max(cur_h_px, 1e-6) > ratio:
                new_h_px = cur_h_px
                new_w_px = new_h_px * ratio
            else:
                new_w_px = cur_w_px
                new_h_px = new_w_px / ratio
            nw = min(1.0, new_w_px / self._img_w)
            nh = min(1.0, new_h_px / self._img_h)
            x0 = max(0.0, min(1.0 - nw, cx - nw * 0.5))
            y0 = max(0.0, min(1.0 - nh, cy - nh * 0.5))
            self._box = [x0, y0, x0 + nw, y0 + nh]
            self.crop_changed.emit()
        self.update()

    def _image_rect(self) -> QRectF:
        pad = 16.0
        avail_w = max(10.0, self.width() - pad * 2.0)
        avail_h = max(10.0, self.height() - pad * 2.0)
        scale = min(avail_w / self._img_w, avail_h / self._img_h)
        dw = self._img_w * scale
        dh = self._img_h * scale
        return QRectF((self.width() - dw) * 0.5, (self.height() - dh) * 0.5, dw, dh)

    def _crop_rect(self, img_rect: QRectF) -> QRectF:
        x0, y0, x1, y1 = self._box
        return QRectF(
            img_rect.left() + x0 * img_rect.width(),
            img_rect.top() + y0 * img_rect.height(),
            (x1 - x0) * img_rect.width(),
            (y1 - y0) * img_rect.height(),
        )

    def _handles(self, cr: QRectF) -> dict[str, QPointF]:
        return {
            "nw": cr.topLeft(),
            "n": QPointF(cr.center().x(), cr.top()),
            "ne": cr.topRight(),
            "e": QPointF(cr.right(), cr.center().y()),
            "se": cr.bottomRight(),
            "s": QPointF(cr.center().x(), cr.bottom()),
            "sw": cr.bottomLeft(),
            "w": QPointF(cr.left(), cr.center().y()),
        }

    def _hit_mode(self, pos: QPointF) -> str | None:
        cr = self._crop_rect(self._image_rect())
        for name, pt in self._handles(cr).items():
            if abs(pos.x() - pt.x()) <= 9.0 and abs(pos.y() - pt.y()) <= 9.0:
                return name
        if cr.contains(pos):
            return "move"
        return None

    def _cursor_for_mode(self, mode: str | None) -> Qt.CursorShape:
        if mode in ("nw", "se"):
            return Qt.CursorShape.SizeFDiagCursor
        if mode in ("ne", "sw"):
            return Qt.CursorShape.SizeBDiagCursor
        if mode in ("n", "s"):
            return Qt.CursorShape.SizeVerCursor
        if mode in ("e", "w"):
            return Qt.CursorShape.SizeHorCursor
        if mode == "move":
            return Qt.CursorShape.SizeAllCursor
        return Qt.CursorShape.ArrowCursor

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position()
            mode = self._hit_mode(pos)
            if mode is not None:
                self._drag_mode = mode
                self._drag_start = pos
                self._box_start = list(self._box)
                event.accept()
                return
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        if self._drag_mode is None:
            self.setCursor(self._cursor_for_mode(self._hit_mode(pos)))
            return

        ir = self._image_rect()
        dx = (pos.x() - self._drag_start.x()) / max(ir.width(), 1.0)
        dy = (pos.y() - self._drag_start.y()) / max(ir.height(), 1.0)
        x0, y0, x1, y1 = self._box_start
        min_w = max(0.04, min(0.5, 8.0 / self._img_w))
        min_h = max(0.04, min(0.5, 8.0 / self._img_h))

        if self._drag_mode == "move":
            w = x1 - x0
            h = y1 - y0
            nx0 = max(0.0, min(1.0 - w, x0 + dx))
            ny0 = max(0.0, min(1.0 - h, y0 + dy))
            self._box = [nx0, ny0, nx0 + w, ny0 + h]
        else:
            nx0, ny0, nx1, ny1 = x0, y0, x1, y1
            if "w" in self._drag_mode:
                nx0 = max(0.0, min(x1 - min_w, x0 + dx))
            if "e" in self._drag_mode:
                nx1 = min(1.0, max(x0 + min_w, x1 + dx))
            if "n" in self._drag_mode:
                ny0 = max(0.0, min(y1 - min_h, y0 + dy))
            if "s" in self._drag_mode:
                ny1 = min(1.0, max(y0 + min_h, y1 + dy))

            if self._aspect_lock is not None:
                # Enforce aspect lock cleanly relative to active resize dimension
                w_px = (nx1 - nx0) * self._img_w
                h_px = (ny1 - ny0) * self._img_h
                if "e" in self._drag_mode or "w" in self._drag_mode:
                    h_px = w_px / self._aspect_lock
                    nh = h_px / self._img_h
                    if "n" in self._drag_mode:
                        ny0 = max(0.0, ny1 - nh)
                        if ny1 - ny0 < nh:
                            nx0 = nx1 - ((ny1 - ny0) * self._img_h * self._aspect_lock) / self._img_w if "w" in self._drag_mode else nx0
                            nx1 = nx0 + ((ny1 - ny0) * self._img_h * self._aspect_lock) / self._img_w if "w" not in self._drag_mode else nx1
                    else:
                        ny1 = min(1.0, ny0 + nh)
                        if ny1 - ny0 < nh:
                            nw = ((ny1 - ny0) * self._img_h * self._aspect_lock) / self._img_w
                            if "w" in self._drag_mode:
                                nx0 = nx1 - nw
                            else:
                                nx1 = nx0 + nw
                else:
                    w_px = h_px * self._aspect_lock
                    nw = w_px / self._img_w
                    nx1 = min(1.0, nx0 + nw)
                    if nx1 - nx0 < nw:
                        nx0 = max(0.0, nx1 - nw)
                        nh = ((nx1 - nx0) * self._img_w / self._aspect_lock) / self._img_h
                        if "n" in self._drag_mode:
                            ny0 = ny1 - nh
                        else:
                            ny1 = ny0 + nh

            self._box = [
                max(0.0, min(nx0, nx1 - min_w)),
                max(0.0, min(ny0, ny1 - min_h)),
                min(1.0, max(nx1, nx0 + min_w)),
                min(1.0, max(ny1, ny0 + min_h)),
            ]

        self.crop_changed.emit()
        self.update()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        self._drag_mode = None
        super().mouseReleaseEvent(event)

    def paintEvent(self, event) -> None:
        painter = QPainter(self)
        painter.fillRect(self.rect(), QColor("#0a0d12"))

        ir = self._image_rect()
        painter.drawPixmap(ir, self._pixmap, QRectF(self._pixmap.rect()))

        cr = self._crop_rect(ir)
        # Dark scrim outside crop box
        dim = QColor(6, 9, 14, 175)
        painter.fillRect(QRectF(ir.left(), ir.top(), ir.width(), max(0.0, cr.top() - ir.top())), dim)
        painter.fillRect(QRectF(ir.left(), cr.bottom(), ir.width(), max(0.0, ir.bottom() - cr.bottom())), dim)
        painter.fillRect(QRectF(ir.left(), cr.top(), max(0.0, cr.left() - ir.left()), cr.height()), dim)
        painter.fillRect(QRectF(cr.right(), cr.top(), max(0.0, ir.right() - cr.right()), cr.height()), dim)

        # Rule-of-thirds guides
        painter.setPen(QPen(QColor(226, 232, 240, 85), 1.0, Qt.PenStyle.DashLine))
        for k in (1.0 / 3.0, 2.0 / 3.0):
            gx = cr.left() + cr.width() * k
            gy = cr.top() + cr.height() * k
            painter.drawLine(QPointF(gx, cr.top()), QPointF(gx, cr.bottom()))
            painter.drawLine(QPointF(cr.left(), gy), QPointF(cr.right(), gy))

        # Crisp crop outline
        painter.setPen(QPen(QColor("#38bdf8"), 1.5))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawRect(cr)

        # Sharp square handles
        painter.setPen(QPen(QColor("#0f172a"), 1.0))
        painter.setBrush(QColor("#38bdf8"))
        for pt in self._handles(cr).values():
            painter.drawRect(QRectF(pt.x() - 4.0, pt.y() - 4.0, 8.0, 8.0))


class CropDialog(QDialog):
    """Modal dialog allowing the user to crop the source image and set physical canvas size (mm)."""

    def __init__(
        self,
        pil_image: Image.Image,
        initial_crop: tuple[float, float, float, float] | None = None,
        initial_canvas_mm: float = 100.0,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Crop & Canvas Size")
        self.resize(700, 560)
        self._canvas_max_mm = max(20.0, min(500.0, float(initial_canvas_mm)))

        layout = QVBoxLayout(self)
        layout.setContentsMargins(14, 12, 14, 12)
        layout.setSpacing(10)

        # Aspect ratio preset bar
        top_row = QHBoxLayout()
        top_row.setSpacing(6)
        lbl = QLabel("Aspect Ratio:")
        lbl.setStyleSheet("color: #cbd5e1; font-weight: 600;")
        top_row.addWidget(lbl)

        self._ratio_group = QButtonGroup(self)
        self._ratio_group.setExclusive(True)
        for text, ratio, tip in (
            ("Free", None, "Unlock aspect ratio to crop freely."),
            ("1:1", 1.0, "Lock crop to a square (1:1) aspect ratio."),
            ("4:3", 4.0 / 3.0, "Lock crop to 4:3 aspect ratio."),
            ("16:9", 16.0 / 9.0, "Lock crop to 16:9 widescreen aspect ratio."),
        ):
            btn = QPushButton(text)
            btn.setObjectName("segButton")
            btn.setCheckable(True)
            btn.setToolTip(tip)
            if ratio is None:
                btn.setChecked(True)
            self._ratio_group.addButton(btn)
            btn.clicked.connect(lambda _=False, r=ratio: self.canvas.set_aspect_lock(r))
            top_row.addWidget(btn)

        top_row.addStretch()
        self.lbl_dims = QLabel("")
        self.lbl_dims.setStyleSheet("color: #7dd3fc; font-family: 'Consolas', monospace; font-size: 11px;")
        top_row.addWidget(self.lbl_dims)
        layout.addLayout(top_row)

        self.canvas = CropCanvas(pil_image, initial_crop, self)
        self.canvas.crop_changed.connect(self._update_dims)
        layout.addWidget(self.canvas, 1)

        # Physical Canvas Size row (linked X/Y mm locked to crop aspect ratio; Z thickness unchanged!)
        size_row = QHBoxLayout()
        size_row.setSpacing(8)
        size_lbl = QLabel("Canvas Size:")
        size_lbl.setStyleSheet("color: #e6edf7; font-weight: 600;")
        size_tip = (
            "Physical X × Y dimensions of the caustic block in millimeters. "
            "Base thickness (Z height) is NOT scaled so optical properties remain accurate. "
            "Re-generate the mesh after applying to recompute exact surface optics."
        )
        size_lbl.setToolTip(size_tip)
        size_row.addWidget(size_lbl)

        w_lbl = QLabel("W")
        w_lbl.setStyleSheet("color: #a8b7ce;")
        self.spn_width_mm = _NoWheelDoubleSpinBox()
        self.spn_width_mm.setRange(10.0, 500.0)
        self.spn_width_mm.setSingleStep(5.0)
        self.spn_width_mm.setDecimals(1)
        self.spn_width_mm.setSuffix(" mm")
        self.spn_width_mm.setFixedWidth(94)
        self.spn_width_mm.setToolTip(size_tip)
        self.spn_width_mm.valueChanged.connect(self._on_width_mm_changed)

        x_lbl = QLabel("×")
        x_lbl.setStyleSheet("color: #8ea0ba;")

        h_lbl = QLabel("H")
        h_lbl.setStyleSheet("color: #a8b7ce;")
        self.spn_height_mm = _NoWheelDoubleSpinBox()
        self.spn_height_mm.setRange(10.0, 500.0)
        self.spn_height_mm.setSingleStep(5.0)
        self.spn_height_mm.setDecimals(1)
        self.spn_height_mm.setSuffix(" mm")
        self.spn_height_mm.setFixedWidth(94)
        self.spn_height_mm.setToolTip(size_tip)
        self.spn_height_mm.valueChanged.connect(self._on_height_mm_changed)

        note_lbl = QLabel("Base thickness (Z) is preserved")
        note_lbl.setStyleSheet("color: #8ea0ba; font-size: 11px;")
        note_lbl.setToolTip(size_tip)

        size_row.addWidget(w_lbl)
        size_row.addWidget(self.spn_width_mm)
        size_row.addWidget(x_lbl)
        size_row.addWidget(h_lbl)
        size_row.addWidget(self.spn_height_mm)
        size_row.addStretch()
        size_row.addWidget(note_lbl)
        layout.addLayout(size_row)

        # Footer buttons
        bot_row = QHBoxLayout()
        bot_row.setSpacing(8)
        btn_reset = QPushButton("Reset Full")
        btn_reset.setToolTip("Reset crop selection to the full original image.")
        btn_reset.clicked.connect(self._on_reset_full)
        bot_row.addWidget(btn_reset)
        bot_row.addStretch()

        btn_cancel = QPushButton("Cancel")
        btn_cancel.setToolTip("Discard crop and canvas size changes.")
        btn_cancel.clicked.connect(self.reject)
        btn_apply = QPushButton("Apply")
        btn_apply.setObjectName("primaryButton")
        btn_apply.setToolTip("Apply this crop and physical canvas size (re-generate mesh to update optics).")
        btn_apply.clicked.connect(self.accept)
        bot_row.addWidget(btn_cancel)
        bot_row.addWidget(btn_apply)
        layout.addLayout(bot_row)

        self._update_dims()

    def _on_reset_full(self) -> None:
        self.canvas.reset_full()
        btns = self._ratio_group.buttons()
        if btns:
            btns[0].setChecked(True)

    def _aspect_ratio(self) -> float:
        w, h = self.canvas.pixel_size()
        return max(w, 1) / max(h, 1)

    def _on_width_mm_changed(self, new_w: float) -> None:
        aspect = self._aspect_ratio()
        new_h = new_w / aspect
        max_side = max(new_w, new_h)
        if max_side > 500.0:
            scale = 500.0 / max_side
            new_w *= scale
            new_h *= scale
            max_side = 500.0
        elif max_side < 20.0:
            scale = 20.0 / max(max_side, 1e-6)
            new_w *= scale
            new_h *= scale
            max_side = 20.0
        self._canvas_max_mm = max_side
        self.spn_width_mm.blockSignals(True)
        self.spn_height_mm.blockSignals(True)
        self.spn_width_mm.setValue(new_w)
        self.spn_height_mm.setValue(new_h)
        self.spn_width_mm.blockSignals(False)
        self.spn_height_mm.blockSignals(False)

    def _on_height_mm_changed(self, new_h: float) -> None:
        aspect = self._aspect_ratio()
        new_w = new_h * aspect
        max_side = max(new_w, new_h)
        if max_side > 500.0:
            scale = 500.0 / max_side
            new_w *= scale
            new_h *= scale
            max_side = 500.0
        elif max_side < 20.0:
            scale = 20.0 / max(max_side, 1e-6)
            new_w *= scale
            new_h *= scale
            max_side = 20.0
        self._canvas_max_mm = max_side
        self.spn_width_mm.blockSignals(True)
        self.spn_height_mm.blockSignals(True)
        self.spn_width_mm.setValue(new_w)
        self.spn_height_mm.setValue(new_h)
        self.spn_width_mm.blockSignals(False)
        self.spn_height_mm.blockSignals(False)

    def _update_dims(self) -> None:
        w, h = self.canvas.pixel_size()
        self.lbl_dims.setText(f"{w} × {h} px")
        aspect = max(w, 1) / max(h, 1)
        if w >= h:
            w_mm = self._canvas_max_mm
            h_mm = w_mm / aspect
        else:
            h_mm = self._canvas_max_mm
            w_mm = h_mm * aspect
        self.spn_width_mm.blockSignals(True)
        self.spn_height_mm.blockSignals(True)
        self.spn_width_mm.setValue(w_mm)
        self.spn_height_mm.setValue(h_mm)
        self.spn_width_mm.blockSignals(False)
        self.spn_height_mm.blockSignals(False)

    def selected_crop_box(self) -> tuple[float, float, float, float] | None:
        if self.canvas.is_full_image():
            return None
        return self.canvas.crop_box()

    def selected_canvas_size_mm(self) -> float:
        return round(self._canvas_max_mm, 1)
