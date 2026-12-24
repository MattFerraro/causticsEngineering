"""Native OpenGL 3.3 Core 3D Viewport for inspecting generated caustic meshes."""

from __future__ import annotations

import ctypes
import math

import numpy as np
from OpenGL import GL
from PySide6.QtCore import QPoint, Qt
from PySide6.QtGui import QMouseEvent, QWheelEvent
from PySide6.QtOpenGLWidgets import QOpenGLWidget

from ..engine.caustics_solver import ACRYLIC_REFRACTIVE_INDEX, CausticMeshResult
from . import shaders
from .view_cube import ViewCubeWidget

SHADOW_MAP_SIZE = 2048


def _perspective(fov_y_deg: float, aspect: float, near: float, far: float) -> np.ndarray:
    f = 1.0 / math.tan(math.radians(fov_y_deg) * 0.5)
    m = np.zeros((4, 4), dtype=np.float32)
    m[0, 0] = f / max(aspect, 1e-4)
    m[1, 1] = f
    m[2, 2] = (far + near) / (near - far)
    m[2, 3] = (2.0 * far * near) / (near - far)
    m[3, 2] = -1.0
    return m


def _ortho(
    left: float, right: float, bottom: float, top: float, near: float, far: float
) -> np.ndarray:
    m = np.eye(4, dtype=np.float32)
    m[0, 0] = 2.0 / (right - left)
    m[1, 1] = 2.0 / (top - bottom)
    m[2, 2] = -2.0 / (far - near)
    m[0, 3] = -(right + left) / (right - left)
    m[1, 3] = -(top + bottom) / (top - bottom)
    m[2, 3] = -(far + near) / (far - near)
    return m


def _look_at(eye: np.ndarray, target: np.ndarray, up: np.ndarray) -> np.ndarray:
    f = target - eye
    fn = np.linalg.norm(f)
    f = f / fn if fn > 1e-9 else np.array([0.0, 0.0, -1.0], dtype=np.float64)
    s = np.cross(f, up)
    sn = np.linalg.norm(s)
    if sn < 1e-6:
        # Handle straight top-down/bottom-up views cleanly
        alt_up = np.array([0.0, 0.0, -1.0], dtype=np.float64)
        s = np.cross(f, alt_up)
        sn = np.linalg.norm(s)
    s = s / max(sn, 1e-9)
    u = np.cross(s, f)

    m = np.eye(4, dtype=np.float32)
    m[0, :3] = s
    m[1, :3] = u
    m[2, :3] = -f
    m[0, 3] = -float(np.dot(s, eye))
    m[1, 3] = -float(np.dot(u, eye))
    m[2, 3] = float(np.dot(f, eye))
    return m


def _compile_program(vert_src: str, frag_src: str, name: str) -> int:
    def compile_stage(src: str, stage_type: int, label: str) -> int:
        shader = GL.glCreateShader(stage_type)
        GL.glShaderSource(shader, src)
        GL.glCompileShader(shader)
        status = GL.glGetShaderiv(shader, GL.GL_COMPILE_STATUS)
        if not status:
            log = GL.glGetShaderInfoLog(shader)
            if isinstance(log, bytes):
                log = log.decode("utf-8", errors="replace")
            GL.glDeleteShader(shader)
            raise RuntimeError(f"Shader compile error ({name}/{label}): {log}")
        return shader

    vs = compile_stage(vert_src, GL.GL_VERTEX_SHADER, "vert")
    fs = compile_stage(frag_src, GL.GL_FRAGMENT_SHADER, "frag")
    prog = GL.glCreateProgram()
    GL.glAttachShader(prog, vs)
    GL.glAttachShader(prog, fs)
    GL.glLinkProgram(prog)
    status = GL.glGetProgramiv(prog, GL.GL_LINK_STATUS)
    GL.glDeleteShader(vs)
    GL.glDeleteShader(fs)
    if not status:
        log = GL.glGetProgramInfoLog(prog)
        if isinstance(log, bytes):
            log = log.decode("utf-8", errors="replace")
        GL.glDeleteProgram(prog)
        raise RuntimeError(f"Shader link error ({name}): {log}")
    return prog


class GLViewport(QOpenGLWidget):
    """Hardware-accelerated OpenGL 3.3 Core viewport supporting all required view modes."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.setMinimumSize(480, 360)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

        # Camera state (spherical orbit around target, Y-up scene units)
        self.fov_deg = 38.0
        self.projection_mode = "perspective"  # "perspective" | "orthographic"
        self.azimuth_deg = 32.0
        self.elevation_deg = 36.0
        self.distance = 4.45
        self.target = np.array([0.0, 0.20, 0.0], dtype=np.float64)

        # View modes matching requirements
        self.view_mode = "solid"              # "wire" | "solid" | "preview"
        self.wire_submode = "wireframe"       # "wireframe" | "vertices"
        self.point_size = 3.0
        self.solid_high_contrast = False
        self.solid_shadows = True
        self.preview_show_caustic = True

        # Mouse tracking
        self._last_pos = QPoint()
        self._drag_button: Qt.MouseButton | None = None

        # Pending mesh upload (uploaded inside GL context)
        self._pending_mesh: CausticMeshResult | None = None
        self._has_mesh = False
        self._y_min = 0.0
        self._y_max = 0.5
        self._scene_half_w = 1.0
        self._scene_half_h = 1.0
        self._screen_y = 1.55
        self._refractive_index = ACRYLIC_REFRACTIVE_INDEX

        # GL handles
        self._gl_ready = False
        self._programs: dict[str, int] = {}
        self._bg_vao = 0
        self._ground_vao = 0
        self._ground_vbo = 0
        self._wire_vao = 0
        self._wire_vbo = 0
        self._wire_ebo = 0
        self._wire_index_count = 0
        self._wire_vertex_count = 0
        self._solid_vao = 0
        self._solid_vbo = 0
        self._solid_nbo = 0
        self._solid_ebo = 0
        self._solid_index_count = 0
        self._caustic_vao = 0
        self._caustic_vbo = 0
        self._caustic_tex = 0
        self._rays_vao = 0
        self._rays_vbo = 0
        self._shadow_fbo = 0
        self._shadow_tex = 0
        self._refr_fbo = 0
        self._refr_tex = 0
        self._refr_rbo = 0
        self._refr_size = (0, 0)

        # Interactive 3D orientation ViewCube overlaid in top-right corner
        self.view_cube = ViewCubeWidget(self)
        self.view_cube.snap_view.connect(self._on_cube_snap)
        self.view_cube.reset_requested.connect(lambda: self.set_camera_preset("reset"))
        self.view_cube.orbit_delta.connect(self._on_cube_orbit)
        self.view_cube.sync_angles(self.azimuth_deg, self.elevation_deg)
        self._position_view_cube()

    def _position_view_cube(self) -> None:
        self.view_cube.move(max(4, self.width() - self.view_cube.width() - 10), 10)
        self.view_cube.raise_()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._position_view_cube()

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self._position_view_cube()

    def _on_cube_snap(self, az: float, el: float) -> None:
        self.azimuth_deg = float(az)
        self.elevation_deg = float(el)
        self.view_cube.sync_angles(self.azimuth_deg, self.elevation_deg)
        self.update()

    def _on_cube_orbit(self, dx: float, dy: float) -> None:
        self.azimuth_deg -= dx * 0.55
        self.elevation_deg = max(-89.5, min(89.5, self.elevation_deg + dy * 0.55))
        self.view_cube.sync_angles(self.azimuth_deg, self.elevation_deg)
        self.update()

    # ------------------------------------------------------------------
    # Public setters
    # ------------------------------------------------------------------
    def set_refractive_index(self, ior: float) -> None:
        self._refractive_index = max(1.05, min(3.0, float(ior)))
        self.update()
    def set_mesh(self, result: CausticMeshResult) -> None:
        self._pending_mesh = result
        if self._gl_ready:
            self.makeCurrent()
            try:
                self._upload_mesh(result)
                self._pending_mesh = None
            finally:
                self.doneCurrent()
        self.update()

    def set_projection_mode(self, mode: str) -> None:
        if mode in ("perspective", "orthographic"):
            self.projection_mode = mode
            self.update()

    def set_view_mode(self, mode: str) -> None:
        if mode in ("wire", "solid", "preview"):
            self.view_mode = mode
            self.update()

    def set_wire_submode(self, submode: str) -> None:
        if submode in ("wireframe", "vertices"):
            self.wire_submode = submode
            self.update()

    def set_point_size(self, size: float) -> None:
        self.point_size = max(1.0, min(12.0, float(size)))
        self.update()

    def set_solid_high_contrast(self, enabled: bool) -> None:
        self.solid_high_contrast = bool(enabled)
        self.update()

    def set_solid_shadows(self, enabled: bool) -> None:
        self.solid_shadows = bool(enabled)
        self.update()

    def set_preview_show_caustic(self, enabled: bool) -> None:
        self.preview_show_caustic = bool(enabled)
        self.update()

    def set_camera_preset(self, preset: str) -> None:
        if preset in ("iso", "reset"):
            self.azimuth_deg = 32.0
            self.elevation_deg = 36.0
            self.distance = 4.45 if not (self.view_mode == "preview" and self.preview_show_caustic) else 5.0
            self.target = np.array([0.0, 0.20 if not (self.view_mode == "preview" and self.preview_show_caustic) else 0.76, 0.0], dtype=np.float64)
        elif preset == "top":
            self.azimuth_deg = 0.0
            self.elevation_deg = 89.5
            self.distance = 3.7
            self.target = np.array([0.0, 0.20, 0.0], dtype=np.float64)
        elif preset == "front":
            self.azimuth_deg = 0.0
            self.elevation_deg = 8.0
            self.distance = 3.9
            self.target = np.array([0.0, 0.25, 0.0], dtype=np.float64)
        elif preset == "side":
            self.azimuth_deg = 90.0
            self.elevation_deg = 12.0
            self.distance = 3.9
            self.target = np.array([0.0, 0.25, 0.0], dtype=np.float64)
        self.view_cube.sync_angles(self.azimuth_deg, self.elevation_deg)
        self.update()

    # ------------------------------------------------------------------
    # Mouse interaction
    # ------------------------------------------------------------------
    def mousePressEvent(self, event: QMouseEvent) -> None:
        self._last_pos = event.position().toPoint()
        self._drag_button = event.button()
        event.accept()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        self._drag_button = None
        event.accept()

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        pos = event.position().toPoint()
        dx = pos.x() - self._last_pos.x()
        dy = pos.y() - self._last_pos.y()
        self._last_pos = pos

        if self._drag_button == Qt.MouseButton.LeftButton:
            self.azimuth_deg -= dx * 0.45
            self.elevation_deg = max(-89.5, min(89.5, self.elevation_deg + dy * 0.45))
            self.view_cube.sync_angles(self.azimuth_deg, self.elevation_deg)
            self.update()
        elif self._drag_button in (Qt.MouseButton.RightButton, Qt.MouseButton.MiddleButton):
            eye = self._camera_eye()
            fwd = self.target - eye
            fwd = fwd / max(np.linalg.norm(fwd), 1e-9)
            right = np.cross(fwd, np.array([0.0, 1.0, 0.0], dtype=np.float64))
            rn = np.linalg.norm(right)
            right = right / rn if rn > 1e-6 else np.array([1.0, 0.0, 0.0], dtype=np.float64)
            up = np.cross(right, fwd)
            pan_scale = self.distance * 0.0020
            self.target -= right * (dx * pan_scale)
            self.target += up * (dy * pan_scale)
            self.update()
        event.accept()

    def wheelEvent(self, event: QWheelEvent) -> None:
        delta = event.angleDelta().y()
        if delta != 0:
            factor = 0.88 if delta > 0 else 1.14
            self.distance = max(0.9, min(26.0, self.distance * factor))
            self.update()
        event.accept()

    # ------------------------------------------------------------------
    # OpenGL lifecycle
    # ------------------------------------------------------------------
    def initializeGL(self) -> None:
        self._programs = {
            "bg": _compile_program(shaders.BG_VERT, shaders.BG_FRAG, "bg"),
            "shadow": _compile_program(shaders.SHADOW_VERT, shaders.SHADOW_FRAG, "shadow"),
            "simple": _compile_program(shaders.SIMPLE_VERT, shaders.SIMPLE_FRAG, "simple"),
            "points": _compile_program(shaders.POINTS_VERT, shaders.POINTS_FRAG, "points"),
            "solid": _compile_program(shaders.SOLID_VERT, shaders.SOLID_FRAG, "solid"),
            "ground": _compile_program(shaders.GROUND_VERT, shaders.GROUND_FRAG, "ground"),
            "acrylic": _compile_program(shaders.ACRYLIC_VERT, shaders.ACRYLIC_FRAG, "acrylic"),
            "caustic": _compile_program(shaders.CAUSTIC_VERT, shaders.CAUSTIC_FRAG, "caustic"),
        }

        GL.glEnable(GL.GL_DEPTH_TEST)
        GL.glEnable(GL.GL_PROGRAM_POINT_SIZE)
        GL.glEnable(GL.GL_BLEND)
        GL.glBlendFunc(GL.GL_SRC_ALPHA, GL.GL_ONE_MINUS_SRC_ALPHA)

        # Empty VAO for fullscreen background triangle
        self._bg_vao = GL.glGenVertexArrays(1)

        # Ground plane quad slightly below y=0 to avoid z-fighting with mesh bottom
        g_size = 14.0
        g_y = -0.002
        ground_verts = np.array([
            [-g_size, g_y, -g_size],
            [g_size, g_y, -g_size],
            [-g_size, g_y, g_size],
            [g_size, g_y, -g_size],
            [g_size, g_y, g_size],
            [-g_size, g_y, g_size],
        ], dtype=np.float32)
        self._ground_vao = GL.glGenVertexArrays(1)
        self._ground_vbo = GL.glGenBuffers(1)
        GL.glBindVertexArray(self._ground_vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self._ground_vbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, ground_verts.nbytes, ground_verts, GL.GL_STATIC_DRAW)
        GL.glEnableVertexAttribArray(0)
        GL.glVertexAttribPointer(0, 3, GL.GL_FLOAT, GL.GL_FALSE, 0, ctypes.c_void_p(0))
        GL.glBindVertexArray(0)

        # Create mesh VAOs/VBOs
        self._wire_vao = GL.glGenVertexArrays(1)
        self._wire_vbo = GL.glGenBuffers(1)
        self._wire_ebo = GL.glGenBuffers(1)
        self._solid_vao = GL.glGenVertexArrays(1)
        self._solid_vbo = GL.glGenBuffers(1)
        self._solid_nbo = GL.glGenBuffers(1)
        self._solid_ebo = GL.glGenBuffers(1)
        self._caustic_vao = GL.glGenVertexArrays(1)
        self._caustic_vbo = GL.glGenBuffers(1)
        self._caustic_tex = GL.glGenTextures(1)
        self._rays_vao = GL.glGenVertexArrays(1)
        self._rays_vbo = GL.glGenBuffers(1)

        # Shadow map FBO
        self._shadow_fbo = GL.glGenFramebuffers(1)
        self._shadow_tex = GL.glGenTextures(1)
        GL.glBindTexture(GL.GL_TEXTURE_2D, self._shadow_tex)
        GL.glTexImage2D(
            GL.GL_TEXTURE_2D, 0, GL.GL_DEPTH_COMPONENT24,
            SHADOW_MAP_SIZE, SHADOW_MAP_SIZE, 0,
            GL.GL_DEPTH_COMPONENT, GL.GL_FLOAT, None,
        )
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_MIN_FILTER, GL.GL_NEAREST)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_MAG_FILTER, GL.GL_NEAREST)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_WRAP_S, GL.GL_CLAMP_TO_BORDER)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_WRAP_T, GL.GL_CLAMP_TO_BORDER)
        border = (ctypes.c_float * 4)(1.0, 1.0, 1.0, 1.0)
        GL.glTexParameterfv(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_BORDER_COLOR, border)
        GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, self._shadow_fbo)
        GL.glFramebufferTexture2D(
            GL.GL_FRAMEBUFFER, GL.GL_DEPTH_ATTACHMENT, GL.GL_TEXTURE_2D, self._shadow_tex, 0
        )
        GL.glDrawBuffer(GL.GL_NONE)
        GL.glReadBuffer(GL.GL_NONE)
        GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, 0)

        self._gl_ready = True
        if self._pending_mesh is not None:
            self._upload_mesh(self._pending_mesh)
            self._pending_mesh = None

    def _ensure_refraction_fbo(self, w: int, h: int) -> None:
        w = max(1, int(w))
        h = max(1, int(h))
        if self._refr_size == (w, h) and self._refr_fbo != 0:
            return
        if self._refr_fbo:
            GL.glDeleteFramebuffers(1, [self._refr_fbo])
        if self._refr_tex:
            GL.glDeleteTextures(1, [self._refr_tex])
        if self._refr_rbo:
            GL.glDeleteRenderbuffers(1, [self._refr_rbo])

        self._refr_fbo = GL.glGenFramebuffers(1)
        self._refr_tex = GL.glGenTextures(1)
        GL.glBindTexture(GL.GL_TEXTURE_2D, self._refr_tex)
        GL.glTexImage2D(GL.GL_TEXTURE_2D, 0, GL.GL_RGBA8, w, h, 0, GL.GL_RGBA, GL.GL_UNSIGNED_BYTE, None)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_MIN_FILTER, GL.GL_LINEAR)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_MAG_FILTER, GL.GL_LINEAR)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_WRAP_S, GL.GL_CLAMP_TO_EDGE)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_WRAP_T, GL.GL_CLAMP_TO_EDGE)

        self._refr_rbo = GL.glGenRenderbuffers(1)
        GL.glBindRenderbuffer(GL.GL_RENDERBUFFER, self._refr_rbo)
        GL.glRenderbufferStorage(GL.GL_RENDERBUFFER, GL.GL_DEPTH_COMPONENT24, w, h)

        GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, self._refr_fbo)
        GL.glFramebufferTexture2D(
            GL.GL_FRAMEBUFFER, GL.GL_COLOR_ATTACHMENT0, GL.GL_TEXTURE_2D, self._refr_tex, 0
        )
        GL.glFramebufferRenderbuffer(
            GL.GL_FRAMEBUFFER, GL.GL_DEPTH_ATTACHMENT, GL.GL_RENDERBUFFER, self._refr_rbo
        )
        GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, 0)
        self._refr_size = (w, h)

    def _cad_to_gl(self, arr: np.ndarray) -> np.ndarray:
        """Convert CAD Z-up meters (x, y, z) to OpenGL Y-up normalized scene units."""
        out = np.empty_like(arr, dtype=np.float32)
        out[:, 0] = arr[:, 0]
        out[:, 1] = arr[:, 2]
        out[:, 2] = -arr[:, 1]
        return out

    def _upload_mesh(self, res: CausticMeshResult) -> None:
        # Fixed physical reference scale: 100 mm (0.10 m) == 2.0 OpenGL units.
        # Larger/smaller canvases visibly grow/shrink while Z base thickness stays exact.
        scale = 2.0 / 0.10
        self._scene_half_w = (res.physical_width * 0.5) * scale
        self._scene_half_h = (res.physical_height * 0.5) * scale
        self._refractive_index = float(res.refractive_index)

        # Watertight positions for wireframe & point cloud
        gl_pos = np.ascontiguousarray(self._cad_to_gl(res.positions) * scale, dtype=np.float32)
        gl_idx = np.ascontiguousarray(res.indices, dtype=np.uint32)
        self._y_min = float(np.min(gl_pos[:, 1]))
        self._y_max = float(np.max(gl_pos[:, 1]))
        self._wire_vertex_count = int(gl_pos.shape[0])
        self._wire_index_count = int(gl_idx.size)

        GL.glBindVertexArray(self._wire_vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self._wire_vbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, gl_pos.nbytes, gl_pos, GL.GL_STATIC_DRAW)
        GL.glEnableVertexAttribArray(0)
        GL.glVertexAttribPointer(0, 3, GL.GL_FLOAT, GL.GL_FALSE, 0, ctypes.c_void_p(0))
        GL.glBindBuffer(GL.GL_ELEMENT_ARRAY_BUFFER, self._wire_ebo)
        GL.glBufferData(GL.GL_ELEMENT_ARRAY_BUFFER, gl_idx.nbytes, gl_idx, GL.GL_STATIC_DRAW)
        GL.glBindVertexArray(0)

        # Creased-edge buffers for crisp Solid & Acrylic Preview shading
        r_pos = np.ascontiguousarray(self._cad_to_gl(res.render_positions) * scale, dtype=np.float32)
        r_nrm = np.ascontiguousarray(self._cad_to_gl(res.render_normals), dtype=np.float32)
        r_idx = np.ascontiguousarray(res.render_indices, dtype=np.uint32)
        self._solid_index_count = int(r_idx.size)

        GL.glBindVertexArray(self._solid_vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self._solid_vbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, r_pos.nbytes, r_pos, GL.GL_STATIC_DRAW)
        GL.glEnableVertexAttribArray(0)
        GL.glVertexAttribPointer(0, 3, GL.GL_FLOAT, GL.GL_FALSE, 0, ctypes.c_void_p(0))
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self._solid_nbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, r_nrm.nbytes, r_nrm, GL.GL_STATIC_DRAW)
        GL.glEnableVertexAttribArray(1)
        GL.glVertexAttribPointer(1, 3, GL.GL_FLOAT, GL.GL_FALSE, 0, ctypes.c_void_p(0))
        GL.glBindBuffer(GL.GL_ELEMENT_ARRAY_BUFFER, self._solid_ebo)
        GL.glBufferData(GL.GL_ELEMENT_ARRAY_BUFFER, r_idx.nbytes, r_idx, GL.GL_STATIC_DRAW)
        GL.glBindVertexArray(0)

        # Caustic projection screen positioned cleanly above the acrylic block
        hw = self._scene_half_w
        hh = self._scene_half_h
        focal_scene = res.focal_length * scale
        self._screen_y = self._y_max + max(0.85, min(1.75, focal_scene * 0.36))
        sy = self._screen_y

        # x, y, z, u, v (row 0 = top of image at -Z)
        screen_verts = np.array([
            [-hw, sy, -hh, 0.0, 0.0],
            [hw, sy, -hh, 1.0, 0.0],
            [-hw, sy, hh, 0.0, 1.0],
            [hw, sy, -hh, 1.0, 0.0],
            [hw, sy, hh, 1.0, 1.0],
            [-hw, sy, hh, 0.0, 1.0],
        ], dtype=np.float32)
        GL.glBindVertexArray(self._caustic_vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self._caustic_vbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, screen_verts.nbytes, screen_verts, GL.GL_STATIC_DRAW)
        stride = 5 * 4
        GL.glEnableVertexAttribArray(0)
        GL.glVertexAttribPointer(0, 3, GL.GL_FLOAT, GL.GL_FALSE, stride, ctypes.c_void_p(0))
        GL.glEnableVertexAttribArray(1)
        GL.glVertexAttribPointer(1, 2, GL.GL_FLOAT, GL.GL_FALSE, stride, ctypes.c_void_p(3 * 4))
        GL.glBindVertexArray(0)

        # Light beam guide lines connecting block corners to projection screen
        ty = self._y_max
        ray_verts = np.array([
            [-hw, ty, -hh], [-hw, sy, -hh],
            [hw, ty, -hh], [hw, sy, -hh],
            [-hw, ty, hh], [-hw, sy, hh],
            [hw, ty, hh], [hw, sy, hh],
            # Perimeter frame around screen
            [-hw, sy, -hh], [hw, sy, -hh],
            [hw, sy, -hh], [hw, sy, hh],
            [hw, sy, hh], [-hw, sy, hh],
            [-hw, sy, hh], [-hw, sy, -hh],
        ], dtype=np.float32)
        GL.glBindVertexArray(self._rays_vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self._rays_vbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, ray_verts.nbytes, ray_verts, GL.GL_STATIC_DRAW)
        GL.glEnableVertexAttribArray(0)
        GL.glVertexAttribPointer(0, 3, GL.GL_FLOAT, GL.GL_FALSE, 0, ctypes.c_void_p(0))
        GL.glBindVertexArray(0)

        # Upload simulated caustic projection texture
        rgba = np.ascontiguousarray(res.caustic_projection_rgba, dtype=np.uint8)
        th, tw, _ = rgba.shape
        GL.glBindTexture(GL.GL_TEXTURE_2D, self._caustic_tex)
        GL.glPixelStorei(GL.GL_UNPACK_ALIGNMENT, 1)
        GL.glTexImage2D(GL.GL_TEXTURE_2D, 0, GL.GL_RGBA8, tw, th, 0, GL.GL_RGBA, GL.GL_UNSIGNED_BYTE, rgba)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_MIN_FILTER, GL.GL_LINEAR)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_MAG_FILTER, GL.GL_LINEAR)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_WRAP_S, GL.GL_CLAMP_TO_EDGE)
        GL.glTexParameteri(GL.GL_TEXTURE_2D, GL.GL_TEXTURE_WRAP_T, GL.GL_CLAMP_TO_EDGE)

        self._has_mesh = True

    # ------------------------------------------------------------------
    # Camera & lighting helpers
    # ------------------------------------------------------------------
    def _camera_eye(self) -> np.ndarray:
        az = math.radians(self.azimuth_deg)
        el = math.radians(self.elevation_deg)
        cx = math.cos(el) * math.sin(az)
        cy = math.sin(el)
        cz = math.cos(el) * math.cos(az)
        return self.target + np.array([cx, cy, cz], dtype=np.float64) * self.distance

    def _view_proj(self, aspect: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        eye = self._camera_eye()
        view = _look_at(eye, self.target, np.array([0.0, 1.0, 0.0], dtype=np.float64))
        if self.projection_mode == "perspective":
            proj = _perspective(self.fov_deg, aspect, 0.05, 60.0)
        else:
            half_h = self.distance * math.tan(math.radians(self.fov_deg) * 0.5)
            half_w = half_h * max(aspect, 1e-4)
            proj = _ortho(-half_w, half_w, -half_h, half_h, -30.0, 60.0)
        return eye, view, proj

    def _light_dir_and_vp(self) -> tuple[np.ndarray, np.ndarray]:
        if self.view_mode == "solid" and self.solid_high_contrast:
            # Low grazing front-right raking light (~21 deg) so relief features pop brightly
            ldir = np.array([0.81, 0.36, 0.46], dtype=np.float64)
        else:
            # Studio three-quarter key light angled to reveal caustic surface curvature
            ldir = np.array([0.62, 0.56, 0.55], dtype=np.float64)
        ldir = ldir / np.linalg.norm(ldir)
        extent = max(2.8, max(self._scene_half_w, self._scene_half_h) * 2.3 + 0.8)
        light_eye = ldir * (extent * 2.6)
        light_view = _look_at(light_eye, np.array([0.0, 0.15, 0.0]), np.array([0.0, 1.0, 0.0]))
        light_proj = _ortho(-extent, extent, -extent, extent, 0.5, extent * 6.5)
        return ldir, light_proj @ light_view

    # ------------------------------------------------------------------
    # Draw passes
    # ------------------------------------------------------------------
    def _draw_background(self) -> None:
        GL.glDisable(GL.GL_DEPTH_TEST)
        GL.glDepthMask(GL.GL_FALSE)
        prog = self._programs["bg"]
        GL.glUseProgram(prog)
        if self.view_mode == "solid" and self.solid_high_contrast:
            GL.glUniform3f(GL.glGetUniformLocation(prog, "u_color_bottom"), 0.03, 0.035, 0.048)
            GL.glUniform3f(GL.glGetUniformLocation(prog, "u_color_top"), 0.08, 0.095, 0.125)
            GL.glUniform1f(GL.glGetUniformLocation(prog, "u_vignette"), 0.28)
        elif self.view_mode == "preview":
            GL.glUniform3f(GL.glGetUniformLocation(prog, "u_color_bottom"), 0.07, 0.095, 0.14)
            GL.glUniform3f(GL.glGetUniformLocation(prog, "u_color_top"), 0.17, 0.23, 0.33)
            GL.glUniform1f(GL.glGetUniformLocation(prog, "u_vignette"), 0.16)
        else:
            GL.glUniform3f(GL.glGetUniformLocation(prog, "u_color_bottom"), 0.055, 0.068, 0.095)
            GL.glUniform3f(GL.glGetUniformLocation(prog, "u_color_top"), 0.125, 0.155, 0.215)
            GL.glUniform1f(GL.glGetUniformLocation(prog, "u_vignette"), 0.18)
        GL.glBindVertexArray(self._bg_vao)
        GL.glDrawArrays(GL.GL_TRIANGLES, 0, 3)
        GL.glBindVertexArray(0)
        GL.glDepthMask(GL.GL_TRUE)
        GL.glEnable(GL.GL_DEPTH_TEST)

    def _draw_ground(
        self,
        mvp: np.ndarray,
        light_vp: np.ndarray,
        mode: int,
        shadows_on: bool,
    ) -> None:
        prog = self._programs["ground"]
        GL.glUseProgram(prog)
        GL.glUniformMatrix4fv(GL.glGetUniformLocation(prog, "u_mvp"), 1, GL.GL_TRUE, mvp)
        GL.glUniformMatrix4fv(GL.glGetUniformLocation(prog, "u_light_vp"), 1, GL.GL_TRUE, light_vp)
        GL.glUniform1i(GL.glGetUniformLocation(prog, "u_mode"), mode)
        GL.glUniform1i(GL.glGetUniformLocation(prog, "u_shadows_enabled"), 1 if shadows_on else 0)
        GL.glUniform1i(
            GL.glGetUniformLocation(prog, "u_high_contrast"),
            1 if (self.view_mode == "solid" and self.solid_high_contrast) else 0,
        )
        GL.glActiveTexture(GL.GL_TEXTURE0)
        GL.glBindTexture(GL.GL_TEXTURE_2D, self._shadow_tex)
        GL.glUniform1i(GL.glGetUniformLocation(prog, "u_shadow_map"), 0)

        GL.glBindVertexArray(self._ground_vao)
        GL.glDrawArrays(GL.GL_TRIANGLES, 0, 6)
        GL.glBindVertexArray(0)

    def _render_shadow_map(self, light_vp: np.ndarray) -> None:
        GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, self._shadow_fbo)
        GL.glViewport(0, 0, SHADOW_MAP_SIZE, SHADOW_MAP_SIZE)
        GL.glClear(GL.GL_DEPTH_BUFFER_BIT)
        GL.glEnable(GL.GL_DEPTH_TEST)
        GL.glEnable(GL.GL_POLYGON_OFFSET_FILL)
        GL.glPolygonOffset(2.0, 4.0)

        prog = self._programs["shadow"]
        GL.glUseProgram(prog)
        GL.glUniformMatrix4fv(GL.glGetUniformLocation(prog, "u_light_vp"), 1, GL.GL_TRUE, light_vp)
        GL.glBindVertexArray(self._solid_vao)
        GL.glDrawElements(GL.GL_TRIANGLES, self._solid_index_count, GL.GL_UNSIGNED_INT, ctypes.c_void_p(0))
        GL.glBindVertexArray(0)

        GL.glDisable(GL.GL_POLYGON_OFFSET_FILL)

    def _draw_caustic_screen(self, mvp: np.ndarray) -> None:
        # Subtle light guide lines
        sp = self._programs["simple"]
        GL.glUseProgram(sp)
        GL.glUniformMatrix4fv(GL.glGetUniformLocation(sp, "u_mvp"), 1, GL.GL_TRUE, mvp)
        GL.glUniform4f(GL.glGetUniformLocation(sp, "u_color"), 0.45, 0.80, 1.0, 0.28)
        GL.glBindVertexArray(self._rays_vao)
        GL.glDrawArrays(GL.GL_LINES, 0, 16)
        GL.glBindVertexArray(0)

        # Projection screen textured with ray-traced caustic image
        cp = self._programs["caustic"]
        GL.glUseProgram(cp)
        GL.glUniformMatrix4fv(GL.glGetUniformLocation(cp, "u_mvp"), 1, GL.GL_TRUE, mvp)
        GL.glActiveTexture(GL.GL_TEXTURE0)
        GL.glBindTexture(GL.GL_TEXTURE_2D, self._caustic_tex)
        GL.glUniform1i(GL.glGetUniformLocation(cp, "u_caustic_tex"), 0)
        GL.glBindVertexArray(self._caustic_vao)
        GL.glDrawArrays(GL.GL_TRIANGLES, 0, 6)
        GL.glBindVertexArray(0)

    def paintGL(self) -> None:
        dpr = float(self.devicePixelRatioF())
        fb_w = max(1, int(round(self.width() * dpr)))
        fb_h = max(1, int(round(self.height() * dpr)))
        aspect = fb_w / fb_h

        eye, view, proj = self._view_proj(aspect)
        mvp = (proj @ view).astype(np.float32)
        ldir, light_vp = self._light_dir_and_vp()
        light_vp_f = light_vp.astype(np.float32)

        shadows_on = self._has_mesh and (
            (self.view_mode == "solid" and self.solid_shadows)
            or (self.view_mode == "preview")
        )
        if shadows_on:
            self._render_shadow_map(light_vp_f)

        default_fbo = self.defaultFramebufferObject()

        if self._has_mesh and self.view_mode == "preview":
            # Pass 1: Render studio backdrop + calibration board to refraction FBO
            self._ensure_refraction_fbo(fb_w, fb_h)
            GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, self._refr_fbo)
            GL.glViewport(0, 0, fb_w, fb_h)
            GL.glClear(GL.GL_COLOR_BUFFER_BIT | GL.GL_DEPTH_BUFFER_BIT)
            self._draw_background()
            self._draw_ground(mvp, light_vp_f, mode=1, shadows_on=True)

            # Pass 2: Main framebuffer with transparent acrylic refraction
            GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, default_fbo)
            GL.glViewport(0, 0, fb_w, fb_h)
            GL.glClear(GL.GL_COLOR_BUFFER_BIT | GL.GL_DEPTH_BUFFER_BIT)
            self._draw_background()
            self._draw_ground(mvp, light_vp_f, mode=1, shadows_on=True)

            # Render clear acrylic mesh (IOR = 1.49 internal)
            ap = self._programs["acrylic"]
            GL.glUseProgram(ap)
            GL.glUniformMatrix4fv(GL.glGetUniformLocation(ap, "u_mvp"), 1, GL.GL_TRUE, mvp)
            GL.glUniformMatrix4fv(GL.glGetUniformLocation(ap, "u_view"), 1, GL.GL_TRUE, view.astype(np.float32))
            GL.glUniform3f(GL.glGetUniformLocation(ap, "u_cam_pos"), float(eye[0]), float(eye[1]), float(eye[2]))
            GL.glUniform2f(GL.glGetUniformLocation(ap, "u_resolution"), float(fb_w), float(fb_h))
            GL.glUniform1f(GL.glGetUniformLocation(ap, "u_ior"), self._refractive_index)
            GL.glActiveTexture(GL.GL_TEXTURE0)
            GL.glBindTexture(GL.GL_TEXTURE_2D, self._refr_tex)
            GL.glUniform1i(GL.glGetUniformLocation(ap, "u_refraction_tex"), 0)
            GL.glBindVertexArray(self._solid_vao)
            GL.glDrawElements(GL.GL_TRIANGLES, self._solid_index_count, GL.GL_UNSIGNED_INT, ctypes.c_void_p(0))
            GL.glBindVertexArray(0)

            if self.preview_show_caustic:
                self._draw_caustic_screen(mvp)
            return

        # Standard single-pass modes (Wire Edges or Solid Object)
        GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, default_fbo)
        GL.glViewport(0, 0, fb_w, fb_h)
        GL.glClear(GL.GL_COLOR_BUFFER_BIT | GL.GL_DEPTH_BUFFER_BIT)
        self._draw_background()
        self._draw_ground(mvp, light_vp_f, mode=0, shadows_on=shadows_on)

        if not self._has_mesh:
            return

        if self.view_mode == "wire":
            sp = self._programs["simple"]
            GL.glUseProgram(sp)
            GL.glUniformMatrix4fv(GL.glGetUniformLocation(sp, "u_mvp"), 1, GL.GL_TRUE, mvp)

            if self.wire_submode == "wireframe":
                # Subtle dark occluded fill pass so front wireframe edges read cleanly
                GL.glEnable(GL.GL_POLYGON_OFFSET_FILL)
                GL.glPolygonOffset(1.0, 1.0)
                GL.glUniform4f(GL.glGetUniformLocation(sp, "u_color"), 0.08, 0.11, 0.16, 0.90)
                GL.glBindVertexArray(self._wire_vao)
                GL.glDrawElements(GL.GL_TRIANGLES, self._wire_index_count, GL.GL_UNSIGNED_INT, ctypes.c_void_p(0))
                GL.glDisable(GL.GL_POLYGON_OFFSET_FILL)

                # Crisp cyan wireframe pass
                GL.glPolygonMode(GL.GL_FRONT_AND_BACK, GL.GL_LINE)
                GL.glUniform4f(GL.glGetUniformLocation(sp, "u_color"), 0.24, 0.78, 0.98, 0.92)
                GL.glDrawElements(GL.GL_TRIANGLES, self._wire_index_count, GL.GL_UNSIGNED_INT, ctypes.c_void_p(0))
                GL.glPolygonMode(GL.GL_FRONT_AND_BACK, GL.GL_FILL)
                GL.glBindVertexArray(0)
            else:
                # Vertices point cloud with elevation tint
                pp = self._programs["points"]
                GL.glUseProgram(pp)
                GL.glUniformMatrix4fv(GL.glGetUniformLocation(pp, "u_mvp"), 1, GL.GL_TRUE, mvp)
                GL.glUniform1f(GL.glGetUniformLocation(pp, "u_point_size"), self.point_size * dpr)
                GL.glUniform1f(GL.glGetUniformLocation(pp, "u_y_min"), self._y_min)
                GL.glUniform1f(GL.glGetUniformLocation(pp, "u_y_max"), self._y_max)
                GL.glBindVertexArray(self._wire_vao)
                GL.glDrawArrays(GL.GL_POINTS, 0, self._wire_vertex_count)
                GL.glBindVertexArray(0)
        else:
            # Solid Object mode (with High Contrast & Shadows toggles)
            sp = self._programs["solid"]
            GL.glUseProgram(sp)
            GL.glUniformMatrix4fv(GL.glGetUniformLocation(sp, "u_mvp"), 1, GL.GL_TRUE, mvp)
            GL.glUniformMatrix4fv(GL.glGetUniformLocation(sp, "u_light_vp"), 1, GL.GL_TRUE, light_vp_f)
            GL.glUniform3f(GL.glGetUniformLocation(sp, "u_cam_pos"), float(eye[0]), float(eye[1]), float(eye[2]))
            GL.glUniform3f(GL.glGetUniformLocation(sp, "u_light_dir"), float(ldir[0]), float(ldir[1]), float(ldir[2]))
            GL.glUniform1i(GL.glGetUniformLocation(sp, "u_high_contrast"), 1 if self.solid_high_contrast else 0)
            GL.glUniform1i(GL.glGetUniformLocation(sp, "u_shadows_enabled"), 1 if self.solid_shadows else 0)
            GL.glActiveTexture(GL.GL_TEXTURE0)
            GL.glBindTexture(GL.GL_TEXTURE_2D, self._shadow_tex)
            GL.glUniform1i(GL.glGetUniformLocation(sp, "u_shadow_map"), 0)

            GL.glBindVertexArray(self._solid_vao)
            GL.glDrawElements(GL.GL_TRIANGLES, self._solid_index_count, GL.GL_UNSIGNED_INT, ctypes.c_void_p(0))
            GL.glBindVertexArray(0)

    def closeEvent(self, event) -> None:
        if self._gl_ready:
            self.makeCurrent()
            try:
                for p in self._programs.values():
                    if p:
                        GL.glDeleteProgram(p)
                self._programs.clear()
                for vao in (
                    self._bg_vao, self._ground_vao, self._wire_vao,
                    self._solid_vao, self._caustic_vao, self._rays_vao,
                ):
                    if vao:
                        GL.glDeleteVertexArrays(1, [vao])
                for vbo in (
                    self._ground_vbo, self._wire_vbo, self._wire_ebo,
                    self._solid_vbo, self._solid_nbo, self._solid_ebo,
                    self._caustic_vbo, self._rays_vbo,
                ):
                    if vbo:
                        GL.glDeleteBuffers(1, [vbo])
                for tex in (self._shadow_tex, self._refr_tex, self._caustic_tex):
                    if tex:
                        GL.glDeleteTextures(1, [tex])
                if self._refr_rbo:
                    GL.glDeleteRenderbuffers(1, [self._refr_rbo])
                for fbo in (self._shadow_fbo, self._refr_fbo):
                    if fbo:
                        GL.glDeleteFramebuffers(1, [fbo])
                self._gl_ready = False
            finally:
                self.doneCurrent()
        super().closeEvent(event)
