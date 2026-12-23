"""Undo/Redo history stack for Caustics Engineering Studio parameter changes."""

from __future__ import annotations

from dataclasses import dataclass

from ..engine.caustics_solver import ACRYLIC_REFRACTIVE_INDEX


@dataclass(frozen=True)
class AppStateSnapshot:
    """Immutable snapshot of all user-editable image, crop, and optical parameters."""

    brightness: float = 0.0
    contrast: float = 1.0
    hue: float = 0.0
    saturation: float = 1.0
    gamma: float = 1.0
    blur: float = 0.0
    invert: bool = False
    crop_box: tuple[float, float, float, float] | None = None
    resolution: int = 128
    iterations: int = 4
    material_name: str = "Acrylic (PMMA)"
    refractive_index: float = ACRYLIC_REFRACTIVE_INDEX
    focal_length_mm: float = 200.0
    canvas_size_mm: float = 100.0
    base_thickness_mm: float = 15.0

    def approx_equal(self, other: AppStateSnapshot) -> bool:
        if self.invert != other.invert:
            return False
        if self.resolution != other.resolution or self.iterations != other.iterations:
            return False
        if self.material_name != other.material_name:
            return False
        if (self.crop_box is None) != (other.crop_box is None):
            return False
        if self.crop_box is not None and other.crop_box is not None:
            if any(abs(a - b) > 1e-4 for a, b in zip(self.crop_box, other.crop_box)):
                return False
        for attr in (
            "brightness",
            "contrast",
            "hue",
            "saturation",
            "gamma",
            "blur",
            "refractive_index",
            "focal_length_mm",
            "canvas_size_mm",
            "base_thickness_mm",
        ):
            if abs(getattr(self, attr) - getattr(other, attr)) > 1e-4:
                return False
        return True


class UndoHistory:
    """Bounded linear undo/redo history of (AppStateSnapshot, action_label) entries."""

    def __init__(self, max_entries: int = 100) -> None:
        self._max_entries = max(2, int(max_entries))
        self._entries: list[tuple[AppStateSnapshot, str]] = []
        self._index: int = -1

    def reset(self, initial_state: AppStateSnapshot, label: str = "Initial state") -> None:
        self._entries = [(initial_state, label)]
        self._index = 0

    def push(self, state: AppStateSnapshot, label: str) -> bool:
        """Record a new snapshot if it differs from the current one. Returns True if pushed."""
        if self._index >= 0 and self._entries[self._index][0].approx_equal(state):
            return False
        # Discard redo branch on new edit
        if self._index < len(self._entries) - 1:
            self._entries = self._entries[: self._index + 1]
        self._entries.append((state, label))
        if len(self._entries) > self._max_entries:
            overflow = len(self._entries) - self._max_entries
            self._entries = self._entries[overflow:]
            self._index = len(self._entries) - 1
        else:
            self._index += 1
        return True

    @property
    def can_undo(self) -> bool:
        return self._index > 0

    @property
    def can_redo(self) -> bool:
        return 0 <= self._index < len(self._entries) - 1

    @property
    def undo_label(self) -> str:
        if not self.can_undo:
            return ""
        return self._entries[self._index][1]

    @property
    def redo_label(self) -> str:
        if not self.can_redo:
            return ""
        return self._entries[self._index + 1][1]

    def undo(self) -> tuple[AppStateSnapshot, str] | None:
        if not self.can_undo:
            return None
        action_label = self._entries[self._index][1]
        self._index -= 1
        return self._entries[self._index][0], action_label

    def redo(self) -> tuple[AppStateSnapshot, str] | None:
        if not self.can_redo:
            return None
        self._index += 1
        state, action_label = self._entries[self._index]
        return state, action_label
