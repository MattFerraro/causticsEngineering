"""Interactive IOR Calibration Studio dialog with live optical diagrams, mesh export, and laser references."""

from __future__ import annotations

import math
from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QPainter, QPainterPath, QPen, QPolygonF
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSlider,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from ..engine.calibration_parts import (
    export_sliding_ruler_svg,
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
from ..engine.caustics_solver import CausticMeshResult
from ..engine.exporters import export_3mf, export_obj, export_stl


class _NoWheelDoubleSpinBox(QDoubleSpinBox):
    def wheelEvent(self, event) -> None:
        event.ignore()


class _NoWheelComboBox(QComboBox):
    def wheelEvent(self, event) -> None:
        event.ignore()


def _draw_glow_line(
    painter: QPainter,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    color: QColor,
    width: float = 2.4,
) -> None:
    glow = QColor(color.red(), color.green(), color.blue(), 65)
    painter.setPen(QPen(glow, width + 4.0, Qt.PenStyle.SolidLine, Qt.PenCapStyle.FlatCap))
    painter.drawLine(QPointF(x1, y1), QPointF(x2, y2))
    painter.setPen(QPen(color, width, Qt.PenStyle.SolidLine, Qt.PenCapStyle.FlatCap))
    painter.drawLine(QPointF(x1, y1), QPointF(x2, y2))


def _draw_arrow_line(
    painter: QPainter,
    x1: float,
    y1: float,
    x2: float,
    y2: float,
    color: QColor,
    double_head: bool = False,
) -> None:
    painter.setPen(QPen(color, 1.3))
    painter.setBrush(color)
    painter.drawLine(QPointF(x1, y1), QPointF(x2, y2))
    ang = math.atan2(y2 - y1, x2 - x1)
    head = 6.0
    p_end = QPolygonF([
        QPointF(x2, y2),
        QPointF(x2 - head * math.cos(ang - 0.45), y2 - head * math.sin(ang - 0.45)),
        QPointF(x2 - head * math.cos(ang + 0.45), y2 - head * math.sin(ang + 0.45)),
    ])
    painter.drawPolygon(p_end)
    if double_head:
        back = ang + math.pi
        p_start = QPolygonF([
            QPointF(x1, y1),
            QPointF(x1 - head * math.cos(back - 0.45), y1 - head * math.sin(back - 0.45)),
            QPointF(x1 - head * math.cos(back + 0.45), y1 - head * math.sin(back + 0.45)),
        ])
        painter.drawPolygon(p_start)


# ---------------------------------------------------------------------------
# Live Native QPainter Optical Diagrams (faithful ports of sub-thread HTML)
# ---------------------------------------------------------------------------

class _SlidingRulerDiagram(QWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(230)
        self.ior = 1.49
        self.alpha_deg = 25.0
        self.wall_mm = 200.0
        self.ior_min = 1.30
        self.ior_max = 1.70

    def update_state(
        self, ior: float, alpha_deg: float, wall_mm: float, ior_min: float, ior_max: float
    ) -> None:
        self.ior = float(ior)
        self.alpha_deg = float(alpha_deg)
        self.wall_mm = float(wall_mm)
        self.ior_min = min(float(ior_min), float(ior_max) - 0.05)
        self.ior_max = max(float(ior_max), self.ior_min + 0.05)
        self.update()

    def paintEvent(self, event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), QColor("#0c1018"))
        p.setPen(QPen(QColor("#2c374e"), 1.0))
        p.drawRect(QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0))

        w = float(self.width())
        h = float(self.height())
        pad_x = 22.0
        inner_w = w - pad_x * 2.0

        x_min_mm = wedge_deflection_mm(self.ior_min, self.alpha_deg, self.wall_mm)
        x_max_mm = wedge_deflection_mm(self.ior_max, self.alpha_deg, self.wall_mm)
        x_cur_mm = wedge_deflection_mm(self.ior, self.alpha_deg, self.wall_mm)

        f_sans = QFont("Segoe UI", 8)
        f_mono = QFont("Consolas", 8)
        f_mono_b = QFont("Consolas", 8)
        f_mono_b.setBold(True)

        if x_min_mm is None or x_max_mm is None or x_max_mm <= x_min_mm:
            p.setFont(f_sans)
            p.setPen(QColor("#f59e0b"))
            p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "Total internal reflection — reduce wedge angle α.")
            return

        # --- Top zone: Top-down ray path ---
        axis_y = 54.0
        part_x = max(pad_x + 68.0, w * 0.16)
        wall_line_x = w - pad_x - 16.0
        p.setFont(f_sans)
        p.setPen(QColor("#9fb0c8"))
        p.drawText(QPointF(pad_x, 18.0), f"Top-down ray path  (α = {self.alpha_deg:.1f}°, L = {self.wall_mm:.0f} mm)")

        p.setPen(QPen(QColor("#334155"), 1.0, Qt.PenStyle.DashLine))
        p.drawLine(QPointF(pad_x, axis_y), QPointF(wall_line_x, axis_y))

        # Wedge block
        poly = QPolygonF([
            QPointF(part_x, axis_y - 22.0),
            QPointF(part_x + 26.0, axis_y - 22.0),
            QPointF(part_x + 12.0, axis_y + 22.0),
            QPointF(part_x, axis_y + 22.0),
        ])
        p.setPen(QPen(QColor("#38bdf8"), 1.6))
        p.setBrush(QColor(56, 189, 248, 42))
        p.drawPolygon(poly)

        # Incoming light
        p.setPen(QPen(QColor("#fbbf24"), 1.8))
        p.drawLine(QPointF(pad_x, axis_y), QPointF(part_x + 19.0, axis_y))

        # Outgoing refracted ray
        if x_cur_mm is not None:
            t_norm = max(0.0, min(1.0, (x_cur_mm - x_min_mm) / (x_max_mm - x_min_mm)))
            defl_y = axis_y + 8.0 + t_norm * 24.0
            p.setPen(QPen(QColor("#34d399"), 2.0))
            p.drawLine(QPointF(part_x + 19.0, axis_y), QPointF(wall_line_x, defl_y))
            p.setBrush(QColor("#34d399"))
            p.setPen(Qt.PenStyle.NoPen)
            p.drawEllipse(QPointF(wall_line_x, defl_y), 3.6, 3.6)
            p.setFont(f_mono_b)
            p.setPen(QColor("#6ee7b7"))
            p.drawText(
                QRectF(wall_line_x - 110.0, defl_y - 9.0, 102.0, 18.0),
                Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                f"x = {x_cur_mm:.1f} mm",
            )
        p.setPen(QPen(QColor("#e2e8f0"), 2.0))
        p.drawLine(QPointF(wall_line_x, axis_y - 18.0), QPointF(wall_line_x, axis_y + 36.0))

        # --- Bottom zone: Projected wall ruler & sliding split line ---
        wall_y = 108.0
        wall_h = h - wall_y - 14.0
        split_y = wall_y + wall_h * 0.54
        p.setFont(f_sans)
        p.setPen(QColor("#9fb0c8"))
        p.drawText(QPointF(pad_x, wall_y - 6.0), "Projected wall (read where lower wedge line connects to the 1:1 ruler)")

        p.setPen(QPen(QColor("#334155"), 1.0))
        p.setBrush(QColor("#070a10"))
        p.drawRect(QRectF(pad_x, wall_y, inner_w, wall_h))

        p.setPen(QPen(QColor(148, 163, 184, 90), 1.0, Qt.PenStyle.DashLine))
        p.drawLine(QPointF(pad_x + 8.0, split_y), QPointF(pad_x + inner_w - 8.0, split_y))

        def mm_to_x(mm: float) -> float:
            return pad_x + 28.0 + ((mm - x_min_mm) / (x_max_mm - x_min_mm)) * (inner_w - 56.0)

        ruler_base = split_y - 2.0
        p.setPen(QPen(QColor("#94a3b8"), 1.2))
        p.drawLine(QPointF(mm_to_x(x_min_mm), ruler_base), QPointF(mm_to_x(x_max_mm), ruler_base))

        steps = int(round((self.ior_max - self.ior_min) / 0.01))
        for i in range(steps + 1):
            val = round(self.ior_min + i * 0.01, 2)
            dx = wedge_deflection_mm(val, self.alpha_deg, self.wall_mm)
            if dx is None:
                continue
            rx = mm_to_x(dx)
            is_major = (round(val * 100) % 5) == 0
            tick_h = 22.0 if is_major else 10.0
            is_aligned = abs(val - self.ior) < 0.005
            col = QColor("#34d399") if is_aligned else (QColor("#e2e8f0") if is_major else QColor(226, 232, 240, 110))
            p.setPen(QPen(col, 2.2 if is_aligned else (1.5 if is_major else 1.0)))
            p.drawLine(QPointF(rx, ruler_base), QPointF(rx, ruler_base - tick_h))
            if is_major:
                p.setFont(f_mono_b if is_aligned else f_mono)
                p.setPen(col)
                p.drawText(
                    QRectF(rx - 22.0, ruler_base - tick_h - 17.0, 44.0, 15.0),
                    Qt.AlignmentFlag.AlignCenter,
                    f"{val:.2f}",
                )

        if x_cur_mm is not None and self.ior_min - 0.001 <= self.ior <= self.ior_max + 0.001:
            ax = mm_to_x(x_cur_mm)
            _draw_glow_line(p, ax, split_y + 1.0, ax, wall_y + wall_h - 18.0, QColor("#34d399"), 2.6)
            p.setBrush(QColor("#34d399"))
            p.setPen(Qt.PenStyle.NoPen)
            p.drawRect(QRectF(ax - 3.0, split_y - 3.0, 6.0, 6.0))
            p.setFont(f_mono_b)
            p.setPen(QColor("#6ee7b7"))
            lx = max(pad_x + 42.0, min(pad_x + inner_w - 42.0, ax))
            p.drawText(
                QRectF(lx - 40.0, wall_y + wall_h - 17.0, 80.0, 15.0),
                Qt.AlignmentFlag.AlignCenter,
                f"n = {self.ior:.2f}",
            )


class _VernierScaleDiagram(QWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(230)
        self.ior = 1.49
        self.ior_min = 1.30
        self.ior_max = 1.70
        self.ior_step = 0.05
        self.wall_mm = 200.0
        self.target_offset_mm = 40.0

    def update_state(
        self,
        ior: float,
        ior_min: float,
        ior_max: float,
        ior_step: float,
        wall_mm: float,
        target_offset_mm: float,
    ) -> None:
        self.ior = float(ior)
        self.ior_min = min(float(ior_min), float(ior_max) - 0.05)
        self.ior_max = max(float(ior_max), self.ior_min + 0.05)
        self.ior_step = max(0.01, float(ior_step))
        self.wall_mm = float(wall_mm)
        self.target_offset_mm = float(target_offset_mm)
        self.update()

    def paintEvent(self, event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), QColor("#0c1018"))
        p.setPen(QPen(QColor("#2c374e"), 1.0))
        p.drawRect(QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0))

        w = float(self.width())
        h = float(self.height())
        pad_x = 20.0
        inner_w = w - pad_x * 2.0

        count = max(2, min(11, int(round((self.ior_max - self.ior_min) / self.ior_step)) + 1))
        cols = [self.ior_min + i * self.ior_step for i in range(count)]
        col_w = inner_w / count
        best_idx = min(range(len(cols)), key=lambda i: abs(cols[i] - self.ior))

        f_sans = QFont("Segoe UI", 8)
        f_mono = QFont("Consolas", 8)
        f_mono_b = QFont("Consolas", 8)
        f_mono_b.setBold(True)

        # --- Top zone: Stepped tile front view ---
        p.setFont(f_sans)
        p.setPen(QColor("#9fb0c8"))
        p.drawText(QPointF(pad_x, 18.0), "Stepped wedge tile (each column has a custom wedge angle αₖ for its label nₖ)")

        strip_y = 26.0
        strip_h = 54.0
        for i, nk in enumerate(cols):
            cx = pad_x + i * col_w
            is_best = i == best_idx
            alpha_k = solve_wedge_angle_deg_for_ior(nk, self.target_offset_mm, self.wall_mm)
            p.setPen(QPen(QColor("#34d399") if is_best else QColor("#334155"), 1.5 if is_best else 1.0))
            p.setBrush(QColor(16, 185, 129, 55) if is_best else QColor(56, 189, 248, 34))
            p.drawRect(QRectF(cx + 2.0, strip_y, col_w - 4.0, strip_h))
            p.drawLine(QPointF(cx + 2.0, strip_y + strip_h * 0.5), QPointF(cx + col_w - 2.0, strip_y + strip_h * 0.5))
            p.setFont(f_mono_b if is_best else f_mono)
            p.setPen(QColor("#34d399") if is_best else QColor("#e2e8f0"))
            p.drawText(QRectF(cx, strip_y + 2.0, col_w, 22.0), Qt.AlignmentFlag.AlignCenter, f"{nk:.2f}")
            p.setFont(f_mono)
            p.setPen(QColor("#6ee7b7") if is_best else QColor("#9fb0c8"))
            p.drawText(QRectF(cx, strip_y + 29.0, col_w, 22.0), Qt.AlignmentFlag.AlignCenter, f"{alpha_k:.0f}°")

        # --- Bottom zone: Projected split-line columns ---
        wall_y = 104.0
        wall_h = h - wall_y - 14.0
        split_y = wall_y + wall_h * 0.52
        p.setFont(f_sans)
        p.setPen(QColor("#9fb0c8"))
        p.drawText(QPointF(pad_x, wall_y - 6.0), "Projected wall (only the matching column connects straight across)")

        p.setPen(QPen(QColor("#334155"), 1.0))
        p.setBrush(QColor("#070a10"))
        p.drawRect(QRectF(pad_x, wall_y, inner_w, wall_h))

        p.setPen(QPen(QColor(148, 163, 184, 90), 1.0, Qt.PenStyle.DashLine))
        p.drawLine(QPointF(pad_x + 8.0, split_y), QPointF(pad_x + inner_w - 8.0, split_y))

        px_per_mm = 2.4
        for i, nk in enumerate(cols):
            cx = pad_x + (i + 0.5) * col_w
            alpha_k = solve_wedge_angle_deg_for_ior(nk, self.target_offset_mm, self.wall_mm)
            actual = wedge_deflection_mm(self.ior, alpha_k, self.wall_mm)
            err_mm = (actual - self.target_offset_mm) if actual is not None else 20.0
            shift_px = max(-col_w * 0.40, min(col_w * 0.40, err_mm * px_per_mm))
            is_best = i == best_idx
            is_conn = abs(nk - self.ior) < 0.012

            if is_best:
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(QColor(16, 185, 129, 34) if is_conn else QColor(56, 189, 248, 22))
                p.drawRect(QRectF(pad_x + i * col_w + 2.0, wall_y + 3.0, col_w - 4.0, wall_h - 6.0))

            top_col = QColor("#34d399") if (is_best and is_conn) else QColor("#e2e8f0")
            bot_col = QColor("#34d399") if (is_best and is_conn) else (QColor("#38bdf8") if is_best else QColor("#fbbf24"))
            _draw_glow_line(p, cx, wall_y + 22.0, cx, split_y - 1.0, top_col, 2.4 if is_best else 1.8)
            _draw_glow_line(p, cx + shift_px, split_y + 1.0, cx + shift_px, wall_y + wall_h - 20.0, bot_col, 2.4 if is_best else 1.8)

            if is_conn:
                p.setBrush(QColor("#34d399"))
                p.setPen(Qt.PenStyle.NoPen)
                p.drawRect(QRectF(cx - 3.0, split_y - 3.0, 6.0, 6.0))
            elif abs(shift_px) > 1.5:
                p.setPen(QPen(QColor(251, 191, 36, 150), 1.2))
                p.drawLine(QPointF(cx, split_y), QPointF(cx + shift_px, split_y))

            p.setFont(f_mono_b if is_best else f_mono)
            p.setPen(QColor("#34d399") if (is_best and is_conn) else (QColor("#7dd3fc") if is_best else QColor("#cbd5e1")))
            p.drawText(QRectF(pad_x + i * col_w, wall_y + 4.0, col_w, 16.0), Qt.AlignmentFlag.AlignCenter, f"{nk:.2f}")
            if is_best:
                p.setFont(f_sans)
                p.drawText(
                    QRectF(pad_x + i * col_w, wall_y + wall_h - 17.0, col_w, 15.0),
                    Qt.AlignmentFlag.AlignCenter,
                    "MATCH" if is_conn else "CLOSEST",
                )


class _TwinPrismDiagram(QWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(230)
        self.ior = 1.49
        self.alpha_deg = 25.0
        self.wall_mm = 200.0

    def update_state(self, ior: float, alpha_deg: float, wall_mm: float) -> None:
        self.ior = float(ior)
        self.alpha_deg = float(alpha_deg)
        self.wall_mm = float(wall_mm)
        self.update()

    def paintEvent(self, event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), QColor("#0c1018"))
        p.setPen(QPen(QColor("#2c374e"), 1.0))
        p.drawRect(QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0))

        w = float(self.width())
        h = float(self.height())
        mid_y = h * 0.50
        left_x = 24.0
        flat_x = max(92.0, w * 0.22)
        half_h = 66.0
        band_h = 18.0
        notch = 24.0
        center_x = flat_x + 20.0
        edge_x = center_x + notch
        wall_x = w - 128.0

        d_mm = wedge_deflection_mm(self.ior, self.alpha_deg, self.wall_mm)
        tir = d_mm is None
        spot_px = 78.0 if tir else min(78.0, d_mm * 0.78)

        f_sans = QFont("Segoe UI", 8)
        f_mono_b = QFont("Consolas", 8)
        f_mono_b.setBold(True)

        p.setPen(QPen(QColor("#334155"), 1.0, Qt.PenStyle.DashLine))
        p.drawLine(QPointF(left_x, mid_y), QPointF(wall_x + 8.0, mid_y))

        # Diverging twin-wedge V-groove prism
        poly = QPolygonF([
            QPointF(flat_x, mid_y - half_h),
            QPointF(edge_x, mid_y - half_h),
            QPointF(center_x, mid_y - band_h),
            QPointF(center_x, mid_y + band_h),
            QPointF(edge_x, mid_y + half_h),
            QPointF(flat_x, mid_y + half_h),
        ])
        p.setPen(QPen(QColor("#38bdf8"), 1.8))
        p.setBrush(QColor(56, 189, 248, 42))
        p.drawPolygon(poly)

        # Rays: top wedge, flat center ref, bottom wedge
        for y_in, x_ex, y_hit, col, dashed in (
            (mid_y - 42.0, center_x + 12.0, mid_y - spot_px, QColor("#fbbf24"), False),
            (mid_y, center_x, mid_y, QColor("#94a3b8"), True),
            (mid_y + 42.0, center_x + 12.0, mid_y + spot_px, QColor("#fbbf24"), False),
        ):
            pen = QPen(col, 1.3 if dashed else 2.0, Qt.PenStyle.DashLine if dashed else Qt.PenStyle.SolidLine)
            p.setPen(pen)
            p.drawLine(QPointF(left_x, y_in), QPointF(x_ex, y_in))
            p.drawLine(QPointF(x_ex, y_in), QPointF(wall_x, y_hit))

        # Wall screen & glowing spots
        p.setPen(QPen(QColor("#e2e8f0"), 2.2))
        p.drawLine(QPointF(wall_x, mid_y - 84.0), QPointF(wall_x, mid_y + 84.0))
        p.setBrush(QColor("#94a3b8"))
        p.setPen(Qt.PenStyle.NoPen)
        p.drawEllipse(QPointF(wall_x, mid_y), 3.0, 3.0)
        if not tir:
            for sy in (mid_y - spot_px, mid_y + spot_px):
                p.setBrush(QColor("#fbbf24"))
                p.drawEllipse(QPointF(wall_x, sy), 4.2, 4.2)

        # 2d separation bracket
        bx = wall_x + 18.0
        _draw_arrow_line(p, bx, mid_y - spot_px, bx, mid_y + spot_px, QColor("#38bdf8"), double_head=True)
        p.setFont(f_mono_b)
        p.setPen(QColor("#7dd3fc"))
        sep_txt = "TIR" if tir else f"2d = {2 * d_mm:.1f} mm"
        p.drawText(QPointF(bx + 7.0, mid_y + 4.0), sep_txt)

        # L distance dimension
        dy = mid_y + half_h + 26.0
        _draw_arrow_line(p, edge_x, dy, wall_x, dy, QColor("#9fb0c8"), double_head=True)
        p.drawText(QRectF(edge_x, dy - 16.0, wall_x - edge_x, 14.0), Qt.AlignmentFlag.AlignCenter, f"L = {self.wall_mm:.0f} mm")

        p.setFont(f_sans)
        p.setPen(QColor("#e2e8f0"))
        p.drawText(QRectF(flat_x - 10.0, mid_y - half_h - 18.0, 82.0, 14.0), Qt.AlignmentFlag.AlignCenter, f"±{self.alpha_deg:.1f}° wedges")
        p.drawText(QRectF(wall_x - 36.0, mid_y - 100.0, 72.0, 14.0), Qt.AlignmentFlag.AlignCenter, "Wall ruler")
        p.setPen(QColor("#9fb0c8"))
        p.drawText(QPointF(left_x, mid_y - half_h - 18.0), "Laser / slit")


class _CalibrationLensDiagram(QWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(230)
        self.ior = 1.49
        self.radius_mm = 100.0

    def update_state(self, ior: float, radius_mm: float) -> None:
        self.ior = float(ior)
        self.radius_mm = float(radius_mm)
        self.update()

    def paintEvent(self, event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), QColor("#0c1018"))
        p.setPen(QPen(QColor("#2c374e"), 1.0))
        p.drawRect(QRectF(0.5, 0.5, self.width() - 1.0, self.height() - 1.0))

        w = float(self.width())
        h = float(self.height())
        mid_y = h * 0.47
        left_x = 24.0
        flat_x = max(100.0, w * 0.21)
        half_h = 64.0
        r_draw = 190.0
        sag = r_draw - math.sqrt(r_draw * r_draw - half_h * half_h)
        base_t = 22.0
        vertex_x = flat_x + base_t + sag

        f_mm = lens_focal_length_mm(self.ior, self.radius_mm)
        px_per_mm = max(0.45, (w - vertex_x - 48.0) / 360.0)
        screen_x = min(w - 30.0, vertex_x + f_mm * px_per_mm)

        f_sans = QFont("Segoe UI", 8)
        f_mono_b = QFont("Consolas", 8)
        f_mono_b.setBold(True)

        # Optical axis
        p.setPen(QPen(QColor("#334155"), 1.0, Qt.PenStyle.DashLine))
        p.drawLine(QPointF(left_x, mid_y), QPointF(w - 20.0, mid_y))

        # Plano-convex lens shape (flat back left, convex right arc)
        arc_cx = vertex_x - r_draw
        half_ang_deg = math.degrees(math.asin(half_h / r_draw))
        lens_path = QPainterPath()
        lens_path.moveTo(flat_x, mid_y - half_h)
        lens_path.lineTo(flat_x + base_t, mid_y - half_h)
        lens_path.arcTo(
            QRectF(arc_cx - r_draw, mid_y - r_draw, r_draw * 2.0, r_draw * 2.0),
            half_ang_deg,
            -2.0 * half_ang_deg,
        )
        lens_path.lineTo(flat_x, mid_y + half_h)
        lens_path.closeSubpath()
        p.setPen(QPen(QColor("#38bdf8"), 1.8))
        p.setBrush(QColor(56, 189, 248, 42))
        p.drawPath(lens_path)

        # Parallel incoming rays converging onto focus at screen_x
        for dy in (-52.0, -34.0, -17.0, 0.0, 17.0, 34.0, 52.0):
            y_in = mid_y + dy
            x_exit = arc_cx + math.sqrt(r_draw * r_draw - dy * dy)
            p.setPen(QPen(QColor("#fbbf24"), 1.7 if dy == 0.0 else 1.4))
            p.drawLine(QPointF(left_x, y_in), QPointF(x_exit, y_in))
            p.drawLine(QPointF(x_exit, y_in), QPointF(screen_x, mid_y))

        # Paper screen & glowing focus spot
        p.setPen(QPen(QColor("#e2e8f0"), 2.2))
        p.drawLine(QPointF(screen_x, mid_y - half_h - 6.0), QPointF(screen_x, mid_y + half_h + 6.0))
        p.setBrush(QColor(251, 191, 36, 95))
        p.setPen(Qt.PenStyle.NoPen)
        p.drawEllipse(QPointF(screen_x, mid_y), 9.0, 9.0)
        p.setBrush(QColor("#fbbf24"))
        p.drawEllipse(QPointF(screen_x, mid_y), 4.0, 4.0)

        # Focal distance dimension arrow
        dim_y = mid_y + half_h + 30.0
        p.setPen(QPen(QColor("#334155"), 1.0, Qt.PenStyle.DashLine))
        p.drawLine(QPointF(vertex_x, mid_y + half_h - 4.0), QPointF(vertex_x, dim_y + 4.0))
        _draw_arrow_line(p, vertex_x, dim_y, screen_x, dim_y, QColor("#38bdf8"), double_head=True)
        p.setFont(f_mono_b)
        p.setPen(QColor("#7dd3fc"))
        p.drawText(
            QRectF(vertex_x, dim_y - 16.0, max(60.0, screen_x - vertex_x), 14.0),
            Qt.AlignmentFlag.AlignCenter,
            f"f = {f_mm:.1f} mm",
        )

        # Labels
        p.setFont(f_sans)
        p.setPen(QColor("#e2e8f0"))
        p.drawText(QRectF(flat_x - 16.0, mid_y - half_h - 20.0, 90.0, 14.0), Qt.AlignmentFlag.AlignCenter, f"R = {self.radius_mm:.0f} mm")
        p.drawText(QRectF(screen_x - 42.0, mid_y - half_h - 20.0, 84.0, 14.0), Qt.AlignmentFlag.AlignCenter, "Paper screen")
        p.setPen(QColor("#9fb0c8"))
        p.drawText(QPointF(left_x, mid_y - half_h - 20.0), "Collimated light")
        p.drawText(QRectF(screen_x - 40.0, mid_y + half_h + 9.0, 80.0, 14.0), Qt.AlignmentFlag.AlignCenter, "(sharp focus)")


# ---------------------------------------------------------------------------
# Main Calibration Studio Dialog
# ---------------------------------------------------------------------------

class CalibrationDialog(QDialog):
    """Tabbed dialog for IOR calibration test parts, calculators, and laser method references."""

    preview_mesh_requested = Signal(object, str)  # (CausticMeshResult, display_name)
    apply_ior_requested = Signal(float)           # calculated refractive index n

    def __init__(self, current_ior: float = 1.49, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("IOR Calibration Tools & Laser Methods Reference")
        self.resize(860, 680)
        self._current_ior = max(1.05, min(3.0, float(current_ior)))

        root = QVBoxLayout(self)
        root.setContentsMargins(12, 10, 12, 10)
        root.setSpacing(8)

        header = QLabel(
            "Export a physical test part to measure your transparent material's exact refractive index (n), "
            "then enter your measurement below to apply n directly to Optical Settings."
        )
        header.setWordWrap(True)
        header.setStyleSheet("color: #b8c7dc; font-size: 11px;")
        root.addWidget(header)

        self.tabs = QTabWidget()
        self.tabs.addTab(self._build_sliding_tab(), "Sliding Split-Line Ruler")
        self.tabs.addTab(self._build_vernier_tab(), "Vernier Multi-Split Scale")
        self.tabs.addTab(self._build_prism_tab(), "Twin-Edge Prism")
        self.tabs.addTab(self._build_lens_tab(), "Calibration Lens")
        self.tabs.addTab(self._build_other_methods_tab(), "Other Laser Methods")
        root.addWidget(self.tabs, 1)

        footer = QHBoxLayout()
        self._lbl_cal_status = QLabel("Tip: Use a green (~532 nm) laser pointer for best white-light caustic match.")
        self._lbl_cal_status.setStyleSheet("color: #9fb0c8; font-size: 11px;")
        btn_close = QPushButton("Close")
        btn_close.setToolTip("Close the IOR Calibration Tools window.")
        btn_close.clicked.connect(self.accept)
        footer.addWidget(self._lbl_cal_status)
        footer.addStretch()
        footer.addWidget(btn_close)
        root.addLayout(footer)

    # ------------------------------------------------------------------
    # Shared helpers
    # ------------------------------------------------------------------
    def _make_card(self, title: str) -> tuple[QFrame, QVBoxLayout]:
        card = QFrame()
        card.setObjectName("card")
        lay = QVBoxLayout(card)
        lay.setContentsMargins(10, 8, 10, 10)
        lay.setSpacing(6)
        lbl = QLabel(title)
        lbl.setObjectName("sectionTitle")
        lay.addWidget(lbl)
        return card, lay

    def _spin_row(
        self,
        parent_lay: QVBoxLayout,
        label: str,
        min_v: float,
        max_v: float,
        val: float,
        step: float,
        decimals: int,
        suffix: str,
        tooltip: str,
    ) -> _NoWheelDoubleSpinBox:
        row = QHBoxLayout()
        lbl = QLabel(label)
        lbl.setObjectName("optLabel")
        spn = _NoWheelDoubleSpinBox()
        spn.setRange(min_v, max_v)
        spn.setSingleStep(step)
        spn.setDecimals(decimals)
        spn.setSuffix(suffix)
        spn.setValue(val)
        spn.setFixedWidth(104)
        lbl.setToolTip(tooltip)
        spn.setToolTip(tooltip)
        row.addWidget(lbl)
        row.addStretch()
        row.addWidget(spn)
        parent_lay.addLayout(row)
        return spn

    def _export_mesh(self, mesh_fn, default_stem: str, fmt: str) -> None:
        ext_map = {
            "obj": ("Wavefront OBJ (*.obj)", ".obj", export_obj),
            "stl": ("Binary STL (*.stl)", ".stl", export_stl),
            "3mf": ("3MF Model (*.3mf)", ".3mf", export_3mf),
        }
        filt, ext, fn = ext_map[fmt]
        path, _ = QFileDialog.getSaveFileName(self, f"Export Calibration {fmt.upper()}", f"{default_stem}{ext}", filt)
        if not path:
            return
        try:
            mesh = mesh_fn()
            fn(mesh, path)
            self._lbl_cal_status.setText(f"Exported {Path(path).name}")
        except Exception as exc:
            QMessageBox.critical(self, "Export Failed", f"Could not export calibration part:\n{exc}")

    def _preview_mesh(self, mesh_fn, label: str) -> None:
        try:
            mesh = mesh_fn()
        except Exception as exc:
            QMessageBox.critical(self, "Generation Failed", str(exc))
            return
        self.preview_mesh_requested.emit(mesh, label)
        self._lbl_cal_status.setText(f"Loaded '{label}' into the 3D viewport.")

    def _apply_ior(self, n_val: float) -> None:
        if not math.isfinite(n_val) or n_val < 1.05 or n_val > 3.0:
            QMessageBox.warning(self, "Invalid IOR", f"Calculated n = {n_val:.4f} is outside the supported range (1.05–3.00).")
            return
        self.apply_ior_requested.emit(round(n_val, 3))
        self._lbl_cal_status.setText(f"Applied refractive index n = {n_val:.3f} to Optical Settings.")

    def _make_preview_slider(self, min_n: float, max_n: float, init_n: float, on_change) -> tuple[QHBoxLayout, QSlider, QLabel]:
        row = QHBoxLayout()
        row.setSpacing(8)
        lbl = QLabel("Simulate Material IOR (n):")
        lbl.setObjectName("optLabel")
        sld = QSlider(Qt.Orientation.Horizontal)
        sld.setRange(int(round(min_n * 100)), int(round(max_n * 100)))
        sld.setValue(int(round(max(min_n, min(max_n, init_n)) * 100)))
        sld.setToolTip("Preview how a material with this refractive index projects through the calibration part.")
        val_lbl = QLabel(f"n = {sld.value() / 100.0:.2f}")
        val_lbl.setObjectName("statsLabel")
        val_lbl.setFixedWidth(68)
        def _upd(tick: int) -> None:
            v = tick / 100.0
            val_lbl.setText(f"n = {v:.2f}")
            on_change(v)
        sld.valueChanged.connect(_upd)
        row.addWidget(lbl)
        row.addWidget(sld, 1)
        row.addWidget(val_lbl)
        return row, sld, val_lbl

    # ------------------------------------------------------------------
    # Tab 1: Sliding Split-Line Ruler
    # ------------------------------------------------------------------
    def _build_sliding_tab(self) -> QWidget:
        page = QWidget()
        page.setObjectName("subPage")
        lay = QVBoxLayout(page)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(8)

        self.diag_sliding = _SlidingRulerDiagram()
        def _sync_s(_=None) -> None:
            self.diag_sliding.update_state(
                self.sld_s_ior.value() / 100.0,
                self.s_alpha.value(),
                self.s_wall.value(),
                self.s_imin.value(),
                self.s_imax.value(),
            )
            self._update_sliding_calc()

        s_row, self.sld_s_ior, _ = self._make_preview_slider(1.30, 1.70, self._current_ior, lambda _v: _sync_s())
        lay.addLayout(s_row)
        lay.addWidget(self.diag_sliding)

        cols = QHBoxLayout()
        cols.setSpacing(10)

        left_card, ll = self._make_card("PART GEOMETRY & EXPORT")
        self.s_alpha = self._spin_row(ll, "Wedge Angle α", 5.0, 45.0, 25.0, 1.0, 1, "°", "Slope angle of the lower flat wedge face (25° gives ~1.1–1.4 mm per 0.01 IOR at L=200 mm).")
        self.s_wall = self._spin_row(ll, "Wall Distance L", 50.0, 1000.0, 200.0, 10.0, 0, " mm", "Distance from the flat face of the part to the wall ruler.")
        self.s_w = self._spin_row(ll, "Part Width", 20.0, 150.0, 50.0, 5.0, 1, " mm", "Physical width along the wedge direction.")
        self.s_d = self._spin_row(ll, "Part Depth", 16.0, 120.0, 40.0, 5.0, 1, " mm", "Physical height covering both flat reference strip and lower wedge.")
        self.s_base = self._spin_row(ll, "Base Thickness", 4.0, 30.0, 8.0, 1.0, 1, " mm", "Minimum solid base thickness beneath the wedge.")
        self.s_imin = self._spin_row(ll, "Ruler IOR Min", 1.10, 1.60, 1.30, 0.05, 2, "", "Lower end of the printable 1:1 SVG wall ruler.")
        self.s_imax = self._spin_row(ll, "Ruler IOR Max", 1.40, 2.30, 1.70, 0.05, 2, "", "Upper end of the printable 1:1 SVG wall ruler.")

        for sp in (self.s_alpha, self.s_wall, self.s_imin, self.s_imax):
            sp.valueChanged.connect(_sync_s)

        def make_mesh():
            return generate_sliding_split_line_part(
                wedge_angle_deg=self.s_alpha.value(),
                width_mm=self.s_w.value(),
                depth_mm=self.s_d.value(),
                base_thickness_mm=self.s_base.value(),
                wall_distance_mm=self.s_wall.value(),
                refractive_index=self._current_ior,
            )

        btn_prev = QPushButton("Preview 3D Part")
        btn_prev.setToolTip("Load the Sliding Split-Line wedge block into the main 3D viewport.")
        btn_prev.clicked.connect(lambda: self._preview_mesh(make_mesh, "Sliding Split-Line Ruler"))
        ll.addWidget(btn_prev)

        ex_row = QHBoxLayout()
        for label, fmt in (("OBJ", "obj"), ("STL", "stl"), ("3MF", "3mf")):
            b = QPushButton(f".{label}")
            b.setToolTip(f"Export the Sliding Split-Line wedge block as .{label}.")
            b.clicked.connect(lambda _=False, f=fmt: self._export_mesh(make_mesh, "sliding_split_line_ruler", f))
            ex_row.addWidget(b)
        ll.addLayout(ex_row)

        btn_svg = QPushButton("Export 1:1 Wall Ruler (.SVG)")
        btn_svg.setObjectName("primaryButton")
        btn_svg.setToolTip("Export a millimeter-accurate printable SVG ruler matching α, L, and IOR range (print at 100% / Actual Size).")
        btn_svg.clicked.connect(self._on_export_svg_ruler)
        ll.addWidget(btn_svg)
        cols.addWidget(left_card, 1)

        right_card, rl = self._make_card("MEASURE & CALCULATE IOR")
        desc = QLabel(
            "Shine light straight through the part onto a wall at distance L. "
            "Align the flat upper strip's beam to 0 REF, then enter the measured offset x "
            "of the lower wedge line (or read directly off the printed 1:1 SVG ruler)."
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #b8c7dc; font-size: 11px;")
        rl.addWidget(desc)
        self.s_meas_x = self._spin_row(
            rl, "Measured Offset x", 0.5, 400.0,
            wedge_deflection_mm(self._current_ior, 25.0, 200.0) or 30.0,
            0.5, 2, " mm",
            "Distance from 0 REF to the refracted lower wedge line on the wall at distance L.",
        )
        self.s_meas_x.valueChanged.connect(lambda _v: self._update_sliding_calc())
        self.lbl_s_result = QLabel("n = —")
        self.lbl_s_result.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-size: 15px; font-weight: 700; padding: 6px 0;")
        rl.addWidget(self.lbl_s_result)
        btn_apply = QPushButton("Apply n to Optical Settings")
        btn_apply.setObjectName("primaryButton")
        btn_apply.setToolTip("Set the main app's Refractive Index (n) to this calculated value.")
        btn_apply.clicked.connect(lambda: self._apply_ior(self._sliding_calc_n))
        rl.addWidget(btn_apply)
        rl.addStretch()
        cols.addWidget(right_card, 1)

        lay.addLayout(cols)
        self._sliding_calc_n = self._current_ior
        _sync_s()
        return page

    def _update_sliding_calc(self) -> None:
        try:
            n = solve_ior_sliding_ruler(self.s_alpha.value(), self.s_wall.value(), self.s_meas_x.value())
            self._sliding_calc_n = n
            self.lbl_s_result.setText(f"Calculated n = {n:.4f}")
        except Exception as exc:
            self.lbl_s_result.setText(f"Error: {exc}")

    def _on_export_svg_ruler(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Export 1:1 Printable IOR Ruler", "split_line_ior_ruler_1to1.svg", "SVG Drawing (*.svg)"
        )
        if not path:
            return
        try:
            export_sliding_ruler_svg(
                path,
                wedge_angle_deg=self.s_alpha.value(),
                wall_distance_mm=self.s_wall.value(),
                ior_min=self.s_imin.value(),
                ior_max=self.s_imax.value(),
            )
            self._lbl_cal_status.setText(f"Exported 1:1 ruler: {Path(path).name} (print at 100% scale!)")
        except Exception as exc:
            QMessageBox.critical(self, "SVG Export Failed", str(exc))

    # ------------------------------------------------------------------
    # Tab 2: Vernier Multi-Split Scale
    # ------------------------------------------------------------------
    def _build_vernier_tab(self) -> QWidget:
        page = QWidget()
        page.setObjectName("subPage")
        lay = QVBoxLayout(page)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(8)

        self.diag_vernier = _VernierScaleDiagram()
        def _sync_v(_=None) -> None:
            self.diag_vernier.update_state(
                self.sld_v_ior.value() / 100.0,
                self.v_imin.value(),
                self.v_imax.value(),
                self.v_step.value(),
                self.v_wall.value(),
                self.v_offset.value(),
            )
            self._refresh_vernier_col_combo()
            self._update_vernier_calc()

        v_row, self.sld_v_ior, _ = self._make_preview_slider(1.30, 1.70, self._current_ior, lambda _v: _sync_v())
        lay.addLayout(v_row)
        lay.addWidget(self.diag_vernier)

        cols = QHBoxLayout()
        cols.setSpacing(10)

        left_card, ll = self._make_card("PART GEOMETRY & EXPORT")
        self.v_imin = self._spin_row(ll, "IOR Min", 1.15, 1.60, 1.30, 0.05, 2, "", "Lowest labeled column on the stepped tile.")
        self.v_imax = self._spin_row(ll, "IOR Max", 1.40, 2.20, 1.70, 0.05, 2, "", "Highest labeled column on the stepped tile.")
        self.v_step = self._spin_row(ll, "IOR Step", 0.02, 0.10, 0.05, 0.01, 2, "", "IOR increment between neighboring wedge columns.")
        self.v_colw = self._spin_row(ll, "Column Width", 5.0, 20.0, 10.0, 1.0, 1, " mm", "Width of each wedge facet column.")
        self.v_d = self._spin_row(ll, "Part Depth", 20.0, 100.0, 40.0, 5.0, 1, " mm", "Height covering both upper reference strip and lower stepped facets.")
        self.v_base = self._spin_row(ll, "Base Thickness", 4.0, 25.0, 8.0, 1.0, 1, " mm", "Minimum solid base thickness beneath the facets.")
        self.v_wall = self._spin_row(ll, "Wall Distance L", 50.0, 1000.0, 200.0, 10.0, 0, " mm", "Target projection distance where the matching column connects.")
        self.v_offset = self._spin_row(ll, "Target Offset", 15.0, 100.0, 40.0, 5.0, 1, " mm", "Common deflection offset designed into every column at its label nₖ.")

        for sp in (self.v_imin, self.v_imax, self.v_step, self.v_wall, self.v_offset):
            sp.valueChanged.connect(_sync_v)

        def make_mesh():
            return generate_vernier_multi_split_scale(
                ior_min=self.v_imin.value(),
                ior_max=self.v_imax.value(),
                ior_step=self.v_step.value(),
                column_width_mm=self.v_colw.value(),
                depth_mm=self.v_d.value(),
                base_thickness_mm=self.v_base.value(),
                wall_distance_mm=self.v_wall.value(),
                target_offset_mm=self.v_offset.value(),
                refractive_index=self._current_ior,
            )

        btn_prev = QPushButton("Preview 3D Part")
        btn_prev.setToolTip("Load the stepped Vernier Multi-Split Scale tile into the main 3D viewport.")
        btn_prev.clicked.connect(lambda: self._preview_mesh(make_mesh, "Vernier Multi-Split Scale"))
        ll.addWidget(btn_prev)

        ex_row = QHBoxLayout()
        for label, fmt in (("OBJ", "obj"), ("STL", "stl"), ("3MF", "3mf")):
            b = QPushButton(f".{label}")
            b.setToolTip(f"Export the Vernier Multi-Split Scale tile as .{label}.")
            b.clicked.connect(lambda _=False, f=fmt: self._export_mesh(make_mesh, "vernier_multi_split_scale", f))
            ex_row.addWidget(b)
        ll.addLayout(ex_row)
        cols.addWidget(left_card, 1)

        right_card, rl = self._make_card("READ & CALCULATE IOR")
        desc = QLabel(
            "Self-contained tile — no paper ruler required! Pick the column where the upper "
            "and lower lines connect seamlessly. Optionally enter a small residual shift Δx "
            "(+ = shifted toward larger deflection, - = shifted back) to interpolate between columns."
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #b8c7dc; font-size: 11px;")
        rl.addWidget(desc)

        crow = QHBoxLayout()
        clbl = QLabel("Matched Column nₖ")
        clbl.setObjectName("optLabel")
        self.cmb_v_col = _NoWheelComboBox()
        self.cmb_v_col.setFixedWidth(104)
        self.cmb_v_col.setToolTip("Select the column whose upper and lower split lines align closest.")
        self.cmb_v_col.currentIndexChanged.connect(lambda _i: self._update_vernier_calc())
        crow.addWidget(clbl)
        crow.addStretch()
        crow.addWidget(self.cmb_v_col)
        rl.addLayout(crow)

        self.v_shift = self._spin_row(
            rl, "Residual Shift Δx", -40.0, 40.0, 0.0, 0.25, 2, " mm",
            "Optional remaining misalignment on that column at distance L (0.00 = exact match).",
        )
        self.v_shift.valueChanged.connect(lambda _v: self._update_vernier_calc())
        self.lbl_v_result = QLabel("n = —")
        self.lbl_v_result.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-size: 15px; font-weight: 700; padding: 6px 0;")
        rl.addWidget(self.lbl_v_result)

        btn_apply = QPushButton("Apply n to Optical Settings")
        btn_apply.setObjectName("primaryButton")
        btn_apply.setToolTip("Set the main app's Refractive Index (n) to this calculated value.")
        btn_apply.clicked.connect(lambda: self._apply_ior(self._vernier_calc_n))
        rl.addWidget(btn_apply)
        rl.addStretch()
        cols.addWidget(right_card, 1)

        lay.addLayout(cols)
        self._vernier_calc_n = self._current_ior
        _sync_v()
        return page

    def _refresh_vernier_col_combo(self) -> None:
        if not hasattr(self, "cmb_v_col"):
            return
        n_lo = min(self.v_imin.value(), self.v_imax.value() - 0.05)
        n_hi = max(self.v_imax.value(), n_lo + 0.05)
        step = max(0.01, self.v_step.value())
        count = max(2, min(17, int(round((n_hi - n_lo) / step)) + 1))
        prev = self.cmb_v_col.currentData()
        self.cmb_v_col.blockSignals(True)
        self.cmb_v_col.clear()
        best_i = 0
        best_d = 1e9
        for i in range(count):
            nk = n_lo + i * step
            self.cmb_v_col.addItem(f"{nk:.2f}", nk)
            target = prev if isinstance(prev, (int, float)) else self._current_ior
            if abs(nk - target) < best_d:
                best_d = abs(nk - target)
                best_i = i
        self.cmb_v_col.setCurrentIndex(best_i)
        self.cmb_v_col.blockSignals(False)

    def _update_vernier_calc(self) -> None:
        if not hasattr(self, "cmb_v_col") or self.cmb_v_col.count() == 0:
            return
        nk = float(self.cmb_v_col.currentData())
        try:
            n, alpha_k = solve_ior_vernier_column(nk, self.v_offset.value(), self.v_wall.value(), self.v_shift.value())
            self._vernier_calc_n = n
            self.lbl_v_result.setText(f"n = {n:.4f}   (αₖ = {alpha_k:.1f}°)")
        except Exception as exc:
            self.lbl_v_result.setText(f"Error: {exc}")

    # ------------------------------------------------------------------
    # Tab 3: Symmetric Twin-Edge Prism
    # ------------------------------------------------------------------
    def _build_prism_tab(self) -> QWidget:
        page = QWidget()
        page.setObjectName("subPage")
        lay = QVBoxLayout(page)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(8)

        self.diag_prism = _TwinPrismDiagram()
        def _sync_p(_=None) -> None:
            self.diag_prism.update_state(
                self.sld_p_ior.value() / 100.0,
                self.p_alpha.value(),
                self.p_wall.value(),
            )
            self._update_prism_calc()

        p_row, self.sld_p_ior, _ = self._make_preview_slider(1.30, 1.75, self._current_ior, lambda _v: _sync_p())
        lay.addLayout(p_row)
        lay.addWidget(self.diag_prism)

        cols = QHBoxLayout()
        cols.setSpacing(10)

        left_card, ll = self._make_card("PART GEOMETRY & EXPORT")
        self.p_alpha = self._spin_row(ll, "Wedge Angle α", 5.0, 40.0, 25.0, 1.0, 1, "°", "Symmetric wedge angle on both left and right wings (±α).")
        self.p_wall = self._spin_row(ll, "Wall Distance L", 50.0, 1000.0, 200.0, 10.0, 0, " mm", "Distance from prism exit face to the measurement wall.")
        self.p_w = self._spin_row(ll, "Part Width", 25.0, 160.0, 60.0, 5.0, 1, " mm", "Total X width across both wedges and center reference band.")
        self.p_d = self._spin_row(ll, "Part Depth", 15.0, 100.0, 30.0, 5.0, 1, " mm", "Total Y depth of the prism block.")
        self.p_band = self._spin_row(ll, "Center Band", 4.0, 40.0, 12.0, 2.0, 1, " mm", "Width of the flat center reference strip between the two wedges.")
        self.p_base = self._spin_row(ll, "Base Thickness", 4.0, 30.0, 10.0, 1.0, 1, " mm", "Minimum solid base thickness beneath the center band.")

        for sp in (self.p_alpha, self.p_wall):
            sp.valueChanged.connect(_sync_p)

        def make_mesh():
            return generate_twin_edge_prism(
                wedge_angle_deg=self.p_alpha.value(),
                width_mm=self.p_w.value(),
                depth_mm=self.p_d.value(),
                center_band_mm=self.p_band.value(),
                base_thickness_mm=self.p_base.value(),
                wall_distance_mm=self.p_wall.value(),
                refractive_index=self._current_ior,
            )

        btn_prev = QPushButton("Preview 3D Part")
        btn_prev.setToolTip("Load the Symmetric Twin-Edge Prism into the main 3D viewport.")
        btn_prev.clicked.connect(lambda: self._preview_mesh(make_mesh, "Twin-Edge Prism"))
        ll.addWidget(btn_prev)

        ex_row = QHBoxLayout()
        for label, fmt in (("OBJ", "obj"), ("STL", "stl"), ("3MF", "3mf")):
            b = QPushButton(f".{label}")
            b.setToolTip(f"Export the Twin-Edge Prism as .{label}.")
            b.clicked.connect(lambda _=False, f=fmt: self._export_mesh(make_mesh, "twin_edge_prism", f))
            ex_row.addWidget(b)
        ll.addLayout(ex_row)
        cols.addWidget(left_card, 1)

        right_card, rl = self._make_card("MEASURE & CALCULATE IOR")
        desc = QLabel(
            "Shine a laser pointer straight through the flat back onto a wall at distance L. "
            "Measure the total separation 2d between the two outer deflected dots "
            "(symmetry cancels out small alignment tilt!)."
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #b8c7dc; font-size: 11px;")
        rl.addWidget(desc)
        init_d = wedge_deflection_mm(self._current_ior, 25.0, 200.0) or 45.0
        self.p_sep_2d = self._spin_row(
            rl, "Spot Separation 2d", 1.0, 600.0, init_d * 2.0, 1.0, 2, " mm",
            "Total measured center-to-center distance between the two deflected laser dots.",
        )
        self.p_sep_2d.valueChanged.connect(lambda _v: self._update_prism_calc())
        self.lbl_p_result = QLabel("n = —")
        self.lbl_p_result.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-size: 15px; font-weight: 700; padding: 6px 0;")
        rl.addWidget(self.lbl_p_result)
        btn_apply = QPushButton("Apply n to Optical Settings")
        btn_apply.setObjectName("primaryButton")
        btn_apply.setToolTip("Set the main app's Refractive Index (n) to this calculated value.")
        btn_apply.clicked.connect(lambda: self._apply_ior(self._prism_calc_n))
        rl.addWidget(btn_apply)
        rl.addStretch()
        cols.addWidget(right_card, 1)

        lay.addLayout(cols)
        self._prism_calc_n = self._current_ior
        _sync_p()
        return page

    def _update_prism_calc(self) -> None:
        try:
            n, delta_deg = solve_ior_twin_edge_prism(self.p_alpha.value(), self.p_wall.value(), self.p_sep_2d.value())
            self._prism_calc_n = n
            self.lbl_p_result.setText(f"n = {n:.4f}   (δ = {delta_deg:.2f}°)")
        except Exception as exc:
            self.lbl_p_result.setText(f"Error: {exc}")

    # ------------------------------------------------------------------
    # Tab 4: Plano-Convex Calibration Lens
    # ------------------------------------------------------------------
    def _build_lens_tab(self) -> QWidget:
        page = QWidget()
        page.setObjectName("subPage")
        lay = QVBoxLayout(page)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(8)

        self.diag_lens = _CalibrationLensDiagram()

        def _sync_l(_=None) -> None:
            self.diag_lens.update_state(self.sld_l_ior.value() / 100.0, self.l_radius.value())
            self._update_lens_calc()

        l_row, self.sld_l_ior, _ = self._make_preview_slider(1.30, 1.75, self._current_ior, lambda _v: _sync_l())
        lay.addLayout(l_row)
        lay.addWidget(self.diag_lens)

        cols = QHBoxLayout()
        cols.setSpacing(10)

        left_card, ll = self._make_card("PART GEOMETRY & EXPORT")
        prof_row = QHBoxLayout()
        plbl = QLabel("Lens Profile")
        plbl.setObjectName("optLabel")
        self.cmb_l_type = _NoWheelComboBox()
        self.cmb_l_type.addItem("Cylindrical (Line Focus)", "cylindrical")
        self.cmb_l_type.addItem("Spherical (Dot Focus)", "spherical")
        self.cmb_l_type.setFixedWidth(164)
        prof_tip = (
            "Cylindrical focuses light into a bright line (easiest to polish and sand flat in one direction). "
            "Spherical focuses light into a bright dot."
        )
        plbl.setToolTip(prof_tip)
        self.cmb_l_type.setToolTip(prof_tip)
        prof_row.addWidget(plbl)
        prof_row.addStretch()
        prof_row.addWidget(self.cmb_l_type)
        ll.addLayout(prof_row)

        self.l_radius = self._spin_row(ll, "Radius R", 40.0, 300.0, 100.0, 5.0, 1, " mm", "Radius of curvature of the convex exit face (100 mm focuses acrylic at ~204 mm).")
        self.l_w = self._spin_row(ll, "Part Width", 20.0, 120.0, 50.0, 5.0, 1, " mm", "Physical X width of the lens block.")
        self.l_d = self._spin_row(ll, "Part Depth", 20.0, 120.0, 50.0, 5.0, 1, " mm", "Physical Y depth of the lens block.")
        self.l_base = self._spin_row(ll, "Base Thickness", 4.0, 30.0, 8.0, 1.0, 1, " mm", "Minimum solid base thickness at the outer edges of the lens.")
        self.l_radius.valueChanged.connect(_sync_l)

        def make_mesh():
            return generate_calibration_lens(
                radius_mm=self.l_radius.value(),
                width_mm=self.l_w.value(),
                depth_mm=self.l_d.value(),
                base_thickness_mm=self.l_base.value(),
                lens_type=str(self.cmb_l_type.currentData()),
                refractive_index=self._current_ior,
            )

        btn_prev = QPushButton("Preview 3D Part")
        btn_prev.setToolTip("Load the smooth Plano-Convex Calibration Lens into the main 3D viewport.")
        btn_prev.clicked.connect(lambda: self._preview_mesh(make_mesh, "Plano-Convex Calibration Lens"))
        ll.addWidget(btn_prev)

        ex_row = QHBoxLayout()
        for label, fmt in (("OBJ", "obj"), ("STL", "stl"), ("3MF", "3mf")):
            b = QPushButton(f".{label}")
            b.setToolTip(f"Export the Plano-Convex Calibration Lens as .{label}.")
            b.clicked.connect(lambda _=False, f=fmt: self._export_mesh(make_mesh, "calibration_lens", f))
            ex_row.addWidget(b)
        ll.addLayout(ex_row)
        cols.addWidget(left_card, 1)

        right_card, rl = self._make_card("MEASURE & CALCULATE IOR")
        desc = QLabel(
            "Shine sunlight or a distant phone flashlight straight through the flat back onto a sheet of paper. "
            "Move the paper until the bright line or dot is razor sharp, then enter the measured focal distance f.\n"
            "Formula:  n = 1 + R / f"
        )
        desc.setWordWrap(True)
        desc.setStyleSheet("color: #b8c7dc; font-size: 11px;")
        rl.addWidget(desc)
        init_f = lens_focal_length_mm(self._current_ior, 100.0)
        self.l_meas_f = self._spin_row(
            rl, "Measured Focus f", 20.0, 1000.0, init_f, 1.0, 1, " mm",
            "Distance from the curved lens vertex to the sharp focused line/dot on paper.",
        )
        self.l_meas_f.valueChanged.connect(lambda _v: self._update_lens_calc())
        self.lbl_l_result = QLabel("n = —")
        self.lbl_l_result.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-size: 15px; font-weight: 700; padding: 6px 0;")
        rl.addWidget(self.lbl_l_result)
        btn_apply = QPushButton("Apply n to Optical Settings")
        btn_apply.setObjectName("primaryButton")
        btn_apply.setToolTip("Set the main app's Refractive Index (n) to this calculated value.")
        btn_apply.clicked.connect(lambda: self._apply_ior(self._lens_calc_n))
        rl.addWidget(btn_apply)
        rl.addStretch()
        cols.addWidget(right_card, 1)

        lay.addLayout(cols)
        self._lens_calc_n = self._current_ior
        _sync_l()
        return page

    def _update_lens_calc(self) -> None:
        try:
            n = solve_ior_calibration_lens(self.l_radius.value(), self.l_meas_f.value())
            self._lens_calc_n = n
            self.lbl_l_result.setText(f"Calculated n = {n:.4f}")
        except Exception as exc:
            self.lbl_l_result.setText(f"Error: {exc}")

    # ------------------------------------------------------------------
    # Tab 4: Other Laser Methods Reference & Quick Calculators
    # ------------------------------------------------------------------
    def _build_other_methods_tab(self) -> QWidget:
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        body = QWidget()
        body.setObjectName("sidebarContent")
        lay = QVBoxLayout(body)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        # Workshop Laser Tip banner
        tip_card = QFrame()
        tip_card.setObjectName("card")
        tl = QVBoxLayout(tip_card)
        tl.setContentsMargins(10, 8, 10, 8)
        tip_hdr = QLabel("WORKSHOP LASER TIP")
        tip_hdr.setObjectName("sectionTitle")
        tip_txt = QLabel(
            "A green (~532 nm) laser pointer sits near the middle of the visible spectrum and gives the closest "
            "match to white-light caustics. Comparing red (650 nm) vs. green (532 nm) also shows how much chromatic "
            "rainbow fringing your material will produce."
        )
        tip_txt.setWordWrap(True)
        tip_txt.setStyleSheet("color: #dbeafe; font-size: 11px;")
        tl.addWidget(tip_hdr)
        tl.addWidget(tip_txt)
        lay.addWidget(tip_card)

        # 1. Minimum-Deviation 60° Prism
        c1, l1 = self._make_card("1. MINIMUM-DEVIATION 60° PRISM  (HIGHEST ACCURACY · ±0.002)")
        t1 = QLabel(
            "Test part: Equilateral prism (A = 60°, flat faces easy to lap optically flat).\n"
            "Method: Shine a laser onto a wall at distance L and slowly rotate the prism until the dot hits its "
            "turnaround point (minimum deviation). Orientation errors cancel out at the minimum.\n"
            "Formula:  δ_min = arctan(d_min / L),    n = sin((A + δ_min) / 2) / sin(A / 2)"
        )
        t1.setWordWrap(True)
        t1.setStyleSheet("color: #cbd5e1; font-size: 11px;")
        l1.addWidget(t1)
        r1 = QHBoxLayout()
        md_a = self._spin_row(l1, "Apex Angle A", 20.0, 90.0, 60.0, 1.0, 1, "°", "Prism apex angle (60° for equilateral).")
        md_l = self._spin_row(l1, "Wall Distance L", 50.0, 2000.0, 300.0, 10.0, 0, " mm", "Distance from prism to wall.")
        md_d = self._spin_row(l1, "Min Offset d_min", 1.0, 1000.0, 217.5, 1.0, 1, " mm", "Offset between straight-through dot and turnaround dot.")
        md_out = QLabel("n = —")
        md_out.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-weight: 700;")
        md_btn = QPushButton("Apply n")
        md_btn.setObjectName("presetBtn")
        r1.addWidget(md_out)
        r1.addStretch()
        r1.addWidget(md_btn)
        l1.addLayout(r1)
        def _calc_md() -> None:
            try:
                n, dm = solve_ior_min_deviation_prism(md_a.value(), md_l.value(), md_d.value())
                md_out.setText(f"n = {n:.4f}   (δ_min = {dm:.2f}°)")
                md_btn.setProperty("n_val", n)
            except Exception as exc:
                md_out.setText(f"Error: {exc}")
        for sp in (md_a, md_l, md_d):
            sp.valueChanged.connect(lambda _v: _calc_md())
        md_btn.clicked.connect(lambda: self._apply_ior(float(md_btn.property("n_val") or 1.49)))
        _calc_md()
        lay.addWidget(c1)

        # 2. TIR Staircase / Semi-Cylinder
        c2, l2 = self._make_card("2. TIR STAIRCASE / SEMI-CYLINDER  (ZERO WALL DISTANCE · ±0.005)")
        t2 = QLabel(
            "Test part: Roof-angle staircase (e.g., 36°–50° in 1° steps) or semi-cylinder on a printed protractor.\n"
            "Method: Sweep the laser across angles until the beam suddenly stops exiting and reflects 100% internally "
            "(critical angle θc). Requires no ruler or fixed wall distance.\n"
            "Formula:  n = 1 / sin(θc)"
        )
        t2.setWordWrap(True)
        t2.setStyleSheet("color: #cbd5e1; font-size: 11px;")
        l2.addWidget(t2)
        tir_ang = self._spin_row(l2, "Critical Angle θc", 19.0, 75.0, 42.16, 0.2, 2, "°", "Angle where the beam snaps completely dark externally.")
        r2 = QHBoxLayout()
        tir_out = QLabel("n = —")
        tir_out.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-weight: 700;")
        tir_btn = QPushButton("Apply n")
        tir_btn.setObjectName("presetBtn")
        r2.addWidget(tir_out)
        r2.addStretch()
        r2.addWidget(tir_btn)
        l2.addLayout(r2)
        def _calc_tir() -> None:
            try:
                n = solve_ior_tir_critical_angle(tir_ang.value())
                tir_out.setText(f"n = {n:.4f}")
                tir_btn.setProperty("n_val", n)
            except Exception as exc:
                tir_out.setText(f"Error: {exc}")
        tir_ang.valueChanged.connect(lambda _v: _calc_tir())
        tir_btn.clicked.connect(lambda: self._apply_ior(float(tir_btn.property("n_val") or 1.49)))
        _calc_tir()
        lay.addWidget(c2)

        # 3. Tilted Parallel Slab
        c3, l3 = self._make_card("3. TILTED PARALLEL SLAB  (SIMPLEST PART · DISTANCE-INDEPENDENT)")
        t3 = QLabel(
            "Test part: Plain flat parallel block of known thickness t (e.g., 30–40 mm) tilted at angle θ (e.g., 45°).\n"
            "Method: Beam exits parallel to incoming ray, shifted sideways by s regardless of wall distance. "
            "Only two flat faces to polish (~0.3 mm per 0.01 IOR on a 40 mm block).\n"
            "Formula:  s = t · sin(θ) · (1 − cos(θ) / √(n² − sin²(θ)))"
        )
        t3.setWordWrap(True)
        t3.setStyleSheet("color: #cbd5e1; font-size: 11px;")
        l3.addWidget(t3)
        sl_t = self._spin_row(l3, "Thickness t", 5.0, 200.0, 40.0, 1.0, 1, " mm", "Exact parallel thickness of the block.")
        sl_th = self._spin_row(l3, "Tilt Angle θ", 10.0, 75.0, 45.0, 1.0, 1, "°", "Incidence angle between laser and surface normal.")
        sl_s = self._spin_row(l3, "Lateral Shift s", 0.5, 100.0, 13.03, 0.2, 2, " mm", "Sideways parallel offset of the exiting beam.")
        r3 = QHBoxLayout()
        sl_out = QLabel("n = —")
        sl_out.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-weight: 700;")
        sl_btn = QPushButton("Apply n")
        sl_btn.setObjectName("presetBtn")
        r3.addWidget(sl_out)
        r3.addStretch()
        r3.addWidget(sl_btn)
        l3.addLayout(r3)
        def _calc_slab() -> None:
            try:
                n = solve_ior_tilted_slab(sl_t.value(), sl_th.value(), sl_s.value())
                sl_out.setText(f"n = {n:.4f}")
                sl_btn.setProperty("n_val", n)
            except Exception as exc:
                sl_out.setText(f"Error: {exc}")
        for sp in (sl_t, sl_th, sl_s):
            sp.valueChanged.connect(lambda _v: _calc_slab())
        sl_btn.clicked.connect(lambda: self._apply_ior(float(sl_btn.property("n_val") or 1.49)))
        _calc_slab()
        lay.addWidget(c3)

        # 4. Brewster's Angle Null
        c4, l4 = self._make_card("4. BREWSTER'S ANGLE NULL  (RAW FLAT SHEET · NO PRINT NEEDED)")
        t4 = QLabel(
            "Test part: Any single flat polished face (works even before machining or on hazy interiors).\n"
            "Method: Rotate a linearly polarized diode laser pointer (p-polarization) and sweep the incidence angle "
            "until the reflected dot vanishes completely (e.g., ~56.1° for acrylic, ~57.8° for polycarbonate).\n"
            "Formula:  n = tan(θB)"
        )
        t4.setWordWrap(True)
        t4.setStyleSheet("color: #cbd5e1; font-size: 11px;")
        l4.addWidget(t4)
        br_ang = self._spin_row(l4, "Brewster Angle θB", 40.0, 75.0, 56.13, 0.2, 2, "°", "Incidence angle where p-polarized reflection disappears.")
        r4 = QHBoxLayout()
        br_out = QLabel("n = —")
        br_out.setStyleSheet("color: #34d399; font-family: 'Consolas', monospace; font-weight: 700;")
        br_btn = QPushButton("Apply n")
        br_btn.setObjectName("presetBtn")
        r4.addWidget(br_out)
        r4.addStretch()
        r4.addWidget(br_btn)
        l4.addLayout(r4)
        def _calc_br() -> None:
            try:
                n = solve_ior_brewster_angle(br_ang.value())
                br_out.setText(f"n = {n:.4f}")
                br_btn.setProperty("n_val", n)
            except Exception as exc:
                br_out.setText(f"Error: {exc}")
        br_ang.valueChanged.connect(lambda _v: _calc_br())
        br_btn.clicked.connect(lambda: self._apply_ior(float(br_btn.property("n_val") or 1.49)))
        _calc_br()
        lay.addWidget(c4)

        lay.addStretch()
        scroll.setWidget(body)
        return scroll
