"""Interactive 3D orientation ViewCube overlay widget for the viewport corner."""

from __future__ import annotations

import math
from dataclasses import dataclass

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QMouseEvent,
    QPainter,
    QPainterPath,
    QPen,
    QPolygonF,
    QTransform,
)
from PySide6.QtWidgets import QWidget


@dataclass(frozen=True)
class _FaceDef:
    name: str
    normal: tuple[float, float, float]
    # Ordered CCW vertices when looking at face from outside
    verts: tuple[tuple[float, float, float], ...]
    # Tangent axes (u = left->right, v = top->bottom) for label orientation
    u_axis: tuple[float, float, float]
    v_axis: tuple[float, float, float]
    az: float
    el: float


_FACES: tuple[_FaceDef, ...] = (
    _FaceDef(
        "FRONT",
        (0.0, 0.0, 1.0),
        ((-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)),
        (1, 0, 0),
        (0, -1, 0),
        0.0,
        0.0,
    ),
    _FaceDef(
        "BACK",
        (0.0, 0.0, -1.0),
        ((1, -1, -1), (-1, -1, -1), (-1, 1, -1), (1, 1, -1)),
        (-1, 0, 0),
        (0, -1, 0),
        180.0,
        0.0,
    ),
    _FaceDef(
        "RIGHT",
        (1.0, 0.0, 0.0),
        ((1, -1, 1), (1, -1, -1), (1, 1, -1), (1, 1, 1)),
        (0, 0, -1),
        (0, -1, 0),
        90.0,
        0.0,
    ),
    _FaceDef(
        "LEFT",
        (-1.0, 0.0, 0.0),
        ((-1, -1, -1), (-1, -1, 1), (-1, 1, 1), (-1, 1, -1)),
        (0, 0, 1),
        (0, -1, 0),
        -90.0,
        0.0,
    ),
    _FaceDef(
        "TOP",
        (0.0, 1.0, 0.0),
        ((-1, 1, 1), (1, 1, 1), (1, 1, -1), (-1, 1, -1)),
        (1, 0, 0),
        (0, 0, 1),
        0.0,
        89.5,
    ),
    _FaceDef(
        "BOTTOM",
        (0.0, -1.0, 0.0),
        ((-1, -1, -1), (1, -1, -1), (1, -1, 1), (-1, -1, 1)),
        (1, 0, 0),
        (0, 0, -1),
        0.0,
        -89.5,
    ),
)


def _dot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _point_in_poly(pt: QPointF, poly: list[QPointF]) -> bool:
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i].x(), poly[i].y()
        xj, yj = poly[j].x(), poly[j].y()
        if ((yi > pt.y()) != (yj > pt.y())) and (
            pt.x() < (xj - xi) * (pt.y() - yi) / ((yj - yi) or 1e-12) + xi
        ):
            inside = not inside
        j = i
    return inside


def _dist_to_segment(p: QPointF, a: QPointF, b: QPointF) -> float:
    dx = b.x() - a.x()
    dy = b.y() - a.y()
    denom = dx * dx + dy * dy
    if denom < 1e-9:
        return math.hypot(p.x() - a.x(), p.y() - a.y())
    t = max(0.0, min(1.0, ((p.x() - a.x()) * dx + (p.y() - a.y()) * dy) / denom))
    px = a.x() + t * dx
    py = a.y() + t * dy
    return math.hypot(p.x() - px, p.y() - py)


def _snap_from_vec(vx: float, vy: float, vz: float) -> tuple[float, float]:
    length = math.sqrt(vx * vx + vy * vy + vz * vz)
    if length < 1e-9:
        return 0.0, 0.0
    nx, ny, nz = vx / length, vy / length, vz / length
    az = math.degrees(math.atan2(nx, nz))
    el = math.degrees(math.asin(max(-1.0, min(1.0, ny))))
    el = max(-89.5, min(89.5, el))
    return az, el


def _corner_label(c: tuple[int, int, int]) -> str:
    parts = []
    if c[1] > 0:
        parts.append("Top")
    elif c[1] < 0:
        parts.append("Bottom")
    if c[2] > 0:
        parts.append("Front")
    elif c[2] < 0:
        parts.append("Back")
    if c[0] > 0:
        parts.append("Right")
    elif c[0] < 0:
        parts.append("Left")
    return "-".join(parts) + " Iso"


class ViewCubeWidget(QWidget):
    """Clickable 3D orientation cube overlaid in the corner of the GL viewport."""

    snap_view = Signal(float, float)      # (azimuth_deg, elevation_deg)
    reset_requested = Signal()            # Home / Reset Isometric view
    orbit_delta = Signal(float, float)    # (dx, dy) drag to orbit camera

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setFixedSize(118, 126)
        self.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, True)
        self.setMouseTracking(True)
        self.setCursor(Qt.CursorShape.PointingHandCursor)

        self._azimuth_deg = 32.0
        self._elevation_deg = 36.0
        self._center = QPointF(62.0, 70.0)
        self._scale = 28.0
        self._home_rect = QRectF(4.0, 4.0, 26.0, 22.0)

        self._hover_target: tuple[str, object] | None = None
        self._press_pos: QPointF | None = None
        self._last_pos: QPointF | None = None
        self._dragging = False

        # Precompute 8 corners and 12 edges
        self._corners: list[tuple[int, int, int]] = [
            (sx, sy, sz) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)
        ]
        self._edges: list[tuple[tuple[int, int, int], tuple[int, int, int]]] = []
        for i, a in enumerate(self._corners):
            for b in self._corners[i + 1 :]:
                diff = abs(a[0] - b[0]) + abs(a[1] - b[1]) + abs(a[2] - b[2])
                if diff == 2:
                    self._edges.append((a, b))

        self.setToolTip(
            "Orientation Cube: Click a face (Top, Front, Right, etc.), edge, or corner (Iso) "
            "to snap the camera. Drag to orbit. Click Home to reset."
        )

    def sync_angles(self, azimuth_deg: float, elevation_deg: float) -> None:
        self._azimuth_deg = float(azimuth_deg)
        self._elevation_deg = float(elevation_deg)
        self.update()

    # ------------------------------------------------------------------
    # Camera basis matching GLViewport._camera_eye() exactly
    # ------------------------------------------------------------------
    def _basis(self) -> tuple[
        tuple[float, float, float],
        tuple[float, float, float],
        tuple[float, float, float],
    ]:
        az = math.radians(self._azimuth_deg)
        el = math.radians(self._elevation_deg)
        view_dir = (
            math.cos(el) * math.sin(az),
            math.sin(el),
            math.cos(el) * math.cos(az),
        )
        right = (math.cos(az), 0.0, -math.sin(az))
        up = (
            -math.sin(el) * math.sin(az),
            math.cos(el),
            -math.sin(el) * math.cos(az),
        )
        return right, up, view_dir

    def _project(self, p: tuple[float, float, float]) -> tuple[QPointF, float]:
        right, up, view_dir = self._basis()
        sx = _dot(p, right)
        sy = _dot(p, up)
        sz = _dot(p, view_dir)
        # Subtle perspective foreshortening for crisp 3D depth cue
        persp = 1.0 / (1.0 - 0.14 * sz)
        return (
            QPointF(
                self._center.x() + sx * self._scale * persp,
                self._center.y() - sy * self._scale * persp,
            ),
            sz,
        )

    def _hit_test(self, pos: QPointF) -> tuple[str, object] | None:
        if self._home_rect.contains(pos):
            return ("home", None)

        _, _, view_dir = self._basis()

        # 1. Check visible corners first (easy isometric snap targets)
        best_corner: tuple[float, tuple[int, int, int]] | None = None
        for c in self._corners:
            if _dot(c, view_dir) > 0.05:
                pt, sz = self._project(c)
                if math.hypot(pos.x() - pt.x(), pos.y() - pt.y()) <= 7.5:
                    if best_corner is None or sz > best_corner[0]:
                        best_corner = (sz, c)
        if best_corner is not None:
            return ("corner", best_corner[1])

        # 2. Check visible edges (45° angled views)
        best_edge: tuple[float, tuple[tuple[int, int, int], tuple[int, int, int]]] | None = None
        for a, b in self._edges:
            mid = ((a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5, (a[2] + b[2]) * 0.5)
            if _dot(mid, view_dir) > 0.05:
                pa, za = self._project(a)
                pb, zb = self._project(b)
                if _dist_to_segment(pos, pa, pb) <= 5.0:
                    zavg = 0.5 * (za + zb)
                    if best_edge is None or zavg > best_edge[0]:
                        best_edge = (zavg, (a, b))
        if best_edge is not None:
            return ("edge", best_edge[1])

        # 3. Check front-facing cube faces (sorted front-to-back)
        visible_faces = [f for f in _FACES if _dot(f.normal, view_dir) > 0.02]
        visible_faces.sort(key=lambda f: _dot(f.normal, view_dir), reverse=True)
        for face in visible_faces:
            poly = [self._project(v)[0] for v in face.verts]
            if _point_in_poly(pos, poly):
                return ("face", face)

        return None

    def _update_tooltip(self, hit: tuple[str, object] | None) -> None:
        if hit is None:
            self.setToolTip(
                "Orientation Cube: Click a face (Top, Front, Right, etc.), edge, or corner (Iso) "
                "to snap camera. Drag to orbit."
            )
            return
        kind, payload = hit
        if kind == "home":
            self.setToolTip("Reset Camera to default Isometric view (R)")
        elif kind == "face":
            face: _FaceDef = payload  # type: ignore[assignment]
            self.setToolTip(f"Snap to {face.name.title()} view")
        elif kind == "corner":
            c: tuple[int, int, int] = payload  # type: ignore[assignment]
            self.setToolTip(f"Snap to {_corner_label(c)} view")
        elif kind == "edge":
            self.setToolTip("Snap to 45° edge view")

    # ------------------------------------------------------------------
    # Mouse events
    # ------------------------------------------------------------------
    def leaveEvent(self, event) -> None:
        if self._hover_target is not None:
            self._hover_target = None
            self.update()
        super().leaveEvent(event)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        pos = event.position()
        if self._press_pos is not None and event.buttons() & Qt.MouseButton.LeftButton:
            if not self._dragging and math.hypot(
                pos.x() - self._press_pos.x(), pos.y() - self._press_pos.y()
            ) > 4.0:
                self._dragging = True
            if self._dragging and self._last_pos is not None:
                dx = pos.x() - self._last_pos.x()
                dy = pos.y() - self._last_pos.y()
                self.orbit_delta.emit(dx, dy)
            self._last_pos = pos
            event.accept()
            return

        hit = self._hit_test(pos)
        if hit != self._hover_target:
            self._hover_target = hit
            self._update_tooltip(hit)
            self.update()
        event.accept()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            self._press_pos = event.position()
            self._last_pos = event.position()
            self._dragging = False
            event.accept()
            return
        super().mousePressEvent(event)

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            was_drag = self._dragging
            self._press_pos = None
            self._last_pos = None
            self._dragging = False
            if not was_drag:
                hit = self._hit_test(event.position())
                if hit is not None:
                    kind, payload = hit
                    if kind == "home":
                        self.reset_requested.emit()
                    elif kind == "face":
                        face: _FaceDef = payload  # type: ignore[assignment]
                        self.snap_view.emit(face.az, face.el)
                    elif kind == "corner":
                        c: tuple[int, int, int] = payload  # type: ignore[assignment]
                        az, el = _snap_from_vec(c[0], c[1], c[2])
                        self.snap_view.emit(az, el)
                    elif kind == "edge":
                        a, b = payload  # type: ignore[misc]
                        az, el = _snap_from_vec(
                            (a[0] + b[0]) * 0.5,
                            (a[1] + b[1]) * 0.5,
                            (a[2] + b[2]) * 0.5,
                        )
                        self.snap_view.emit(az, el)
            event.accept()
            return
        super().mouseReleaseEvent(event)

    # ------------------------------------------------------------------
    # Painting
    # ------------------------------------------------------------------
    def paintEvent(self, event) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing, True)

        # Draw subtle dark translucent backing plate with sharp 2px corners
        painter.setPen(QPen(QColor(46, 59, 82, 165), 1.0))
        painter.setBrush(QColor(15, 20, 30, 150))
        painter.drawRoundedRect(QRectF(1.0, 1.0, self.width() - 2.0, self.height() - 2.0), 2.0, 2.0)

        # Draw Home / Reset button at top-left
        home_hovered = self._hover_target is not None and self._hover_target[0] == "home"
        painter.setPen(QPen(QColor("#38bdf8") if home_hovered else QColor(58, 74, 102, 220), 1.0))
        painter.setBrush(QColor(14, 74, 110, 220) if home_hovered else QColor(24, 32, 48, 220))
        painter.drawRoundedRect(self._home_rect, 2.0, 2.0)

        # Vector house glyph
        hx = self._home_rect.center().x()
        hy = self._home_rect.center().y()
        roof = QPainterPath()
        roof.moveTo(hx - 6.0, hy - 0.5)
        roof.lineTo(hx, hy - 6.0)
        roof.lineTo(hx + 6.0, hy - 0.5)
        painter.setPen(QPen(QColor("#e0f2fe") if home_hovered else QColor("#cbd5e1"), 1.5))
        painter.setBrush(Qt.BrushStyle.NoBrush)
        painter.drawPath(roof)
        painter.drawRect(QRectF(hx - 4.0, hy - 0.5, 8.0, 6.0))

        # Mini "XYZ" axis triad hint at bottom-left
        right, up, view_dir = self._basis()
        ox, oy = 18.0, self.height() - 16.0
        axis_len = 13.0
        for vec, color, label in (
            ((1.0, 0.0, 0.0), QColor("#f87171"), "X"),
            ((0.0, 1.0, 0.0), QColor("#4ade80"), "Y"),
            ((0.0, 0.0, 1.0), QColor("#60a5fa"), "Z"),
        ):
            ex = ox + _dot(vec, right) * axis_len
            ey = oy - _dot(vec, up) * axis_len
            painter.setPen(QPen(color, 1.5))
            painter.drawLine(QPointF(ox, oy), QPointF(ex, ey))

        # Draw visible cube faces sorted back-to-front
        light_dir = (0.45, 0.72, 0.52)
        visible_faces = [f for f in _FACES if _dot(f.normal, view_dir) > 0.02]
        visible_faces.sort(key=lambda f: _dot(f.normal, view_dir))

        font = QFont("Segoe UI", 7)
        font.setBold(True)
        painter.setFont(font)

        for face in visible_faces:
            pts = [self._project(v)[0] for v in face.verts]
            poly = QPolygonF(pts)

            hovered = (
                self._hover_target is not None
                and self._hover_target[0] == "face"
                and self._hover_target[1] == face
            )
            ndotl = max(0.0, _dot(face.normal, light_dir))
            if hovered:
                fill = QColor(14, 116, 174, 240)
                border_col = QColor("#7dd3fc")
                text_col = QColor("#ffffff")
            else:
                base = int(34 + ndotl * 28)
                fill = QColor(base, base + 9, base + 22, 232)
                border_col = QColor(94, 114, 146, 230)
                text_col = QColor("#e2e8f0")

            painter.setPen(QPen(border_col, 1.0))
            painter.setBrush(fill)
            painter.drawPolygon(poly)

            # Projected tangent-aligned face label (keeps text glued to the 3D face)
            facing = _dot(face.normal, view_dir)
            if facing > 0.14:
                pc, _ = self._project(face.normal)
                pu, _ = self._project((
                    face.normal[0] + face.u_axis[0] * 0.5,
                    face.normal[1] + face.u_axis[1] * 0.5,
                    face.normal[2] + face.u_axis[2] * 0.5,
                ))
                pv, _ = self._project((
                    face.normal[0] + face.v_axis[0] * 0.5,
                    face.normal[1] + face.v_axis[1] * 0.5,
                    face.normal[2] + face.v_axis[2] * 0.5,
                ))
                ux, uy = (pu.x() - pc.x()) / 14.0, (pu.y() - pc.y()) / 14.0
                vx, vy = (pv.x() - pc.x()) / 14.0, (pv.y() - pc.y()) / 14.0
                det = ux * vy - uy * vx
                if abs(det) > 0.08:
                    painter.save()
                    xf = QTransform(ux, uy, vx, vy, pc.x(), pc.y())
                    painter.setTransform(xf, True)
                    alpha = int(min(1.0, (facing - 0.12) / 0.32) * 255)
                    tc = QColor(text_col.red(), text_col.green(), text_col.blue(), alpha)
                    painter.setPen(tc)
                    painter.drawText(
                        QRectF(-26.0, -9.0, 52.0, 18.0),
                        Qt.AlignmentFlag.AlignCenter,
                        face.name,
                    )
                    painter.restore()

        # Highlight hovered edge or corner
        if self._hover_target is not None:
            kind, payload = self._hover_target
            if kind == "edge":
                a, b = payload  # type: ignore[misc]
                pa, _ = self._project(a)
                pb, _ = self._project(b)
                painter.setPen(QPen(QColor("#38bdf8"), 3.2, Qt.PenStyle.SolidLine, Qt.PenCapStyle.FlatCap))
                painter.drawLine(pa, pb)
            elif kind == "corner":
                c: tuple[int, int, int] = payload  # type: ignore[assignment]
                pt, _ = self._project(c)
                painter.setPen(QPen(QColor("#0f172a"), 1.0))
                painter.setBrush(QColor("#38bdf8"))
                painter.drawRect(QRectF(pt.x() - 4.0, pt.y() - 4.0, 8.0, 8.0))
