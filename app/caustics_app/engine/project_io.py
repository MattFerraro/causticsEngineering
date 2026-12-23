"""Self-contained .caustic project archive save/load helpers."""

from __future__ import annotations

import io
import json
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from PIL import Image

from .caustics_solver import ACRYLIC_REFRACTIVE_INDEX

PROJECT_SCHEMA_VERSION = 1
PROJECT_FILE_EXTENSION = ".caustic"
_MANIFEST_NAME = "project.json"
_SOURCE_IMAGE_NAME = "source.png"


@dataclass
class ProjectData:
    """Serializable state of a Caustics Engineering Studio project."""

    source_name: str = "None"
    source_image: Image.Image | None = None
    preview_mode: str = "adjusted"  # "adjusted" | "target"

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

    viewport: dict[str, Any] | None = None


def save_project(project: ProjectData, filepath: str | Path) -> Path:
    """Save project settings and embedded lossless source image into a .caustic ZIP file."""
    path = Path(filepath)
    if path.suffix.lower() != PROJECT_FILE_EXTENSION:
        path = path.with_suffix(PROJECT_FILE_EXTENSION)
    path.parent.mkdir(parents=True, exist_ok=True)

    has_image = project.source_image is not None
    crop_list = list(project.crop_box) if project.crop_box is not None else None

    manifest: dict[str, Any] = {
        "schema_version": PROJECT_SCHEMA_VERSION,
        "app": "Caustics Engineering Studio",
        "source_name": str(project.source_name),
        "has_source_image": has_image,
        "preview_mode": project.preview_mode if project.preview_mode in ("adjusted", "target") else "adjusted",
        "image_adjustments": {
            "brightness": float(project.brightness),
            "contrast": float(project.contrast),
            "hue": float(project.hue),
            "saturation": float(project.saturation),
            "gamma": float(project.gamma),
            "blur": float(project.blur),
            "invert": bool(project.invert),
        },
        "crop_box": crop_list,
        "optical_settings": {
            "resolution": int(project.resolution),
            "iterations": int(project.iterations),
            "material_name": str(project.material_name),
            "refractive_index": float(project.refractive_index),
            "focal_length_mm": float(project.focal_length_mm),
            "canvas_size_mm": float(project.canvas_size_mm),
            "base_thickness_mm": float(project.base_thickness_mm),
        },
        "viewport": project.viewport if project.viewport is not None else None,
    }

    with zipfile.ZipFile(path, mode="w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        zf.writestr(_MANIFEST_NAME, json.dumps(manifest, indent=2))
        if has_image and project.source_image is not None:
            buf = io.BytesIO()
            project.source_image.convert("RGB").save(buf, format="PNG")
            zf.writestr(_SOURCE_IMAGE_NAME, buf.getvalue())

    return path


def load_project(filepath: str | Path) -> ProjectData:
    """Load a .caustic project archive and validate its manifest schema."""
    path = Path(filepath)
    if not path.is_file():
        raise ValueError(f"Project file not found: {path}")

    try:
        zf_ctx = zipfile.ZipFile(path, mode="r")
    except zipfile.BadZipFile as exc:
        raise ValueError(f"Invalid .caustic project file (not a valid archive): {path.name}") from exc

    with zf_ctx as zf:
        if _MANIFEST_NAME not in zf.namelist():
            raise ValueError(f"Invalid .caustic project file (missing {_MANIFEST_NAME}).")
        try:
            manifest = json.loads(zf.read(_MANIFEST_NAME).decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise ValueError(f"Invalid .caustic project manifest: {exc}") from exc

        if not isinstance(manifest, dict):
            raise ValueError("Invalid .caustic project manifest (expected JSON object).")

        version = manifest.get("schema_version")
        if version != PROJECT_SCHEMA_VERSION:
            raise ValueError(f"Unsupported project schema version: {version!r}")

        source_image: Image.Image | None = None
        if manifest.get("has_source_image") and _SOURCE_IMAGE_NAME in zf.namelist():
            raw_img = zf.read(_SOURCE_IMAGE_NAME)
            try:
                with Image.open(io.BytesIO(raw_img)) as im:
                    source_image = im.convert("RGB").copy()
            except Exception as exc:
                raise ValueError(f"Could not decode embedded source image: {exc}") from exc

    adj = manifest.get("image_adjustments") or {}
    opt = manifest.get("optical_settings") or {}
    raw_crop = manifest.get("crop_box")
    crop_box: tuple[float, float, float, float] | None = None
    if isinstance(raw_crop, list) and len(raw_crop) == 4:
        crop_box = (float(raw_crop[0]), float(raw_crop[1]), float(raw_crop[2]), float(raw_crop[3]))

    preview_mode = str(manifest.get("preview_mode", "adjusted"))
    if preview_mode not in ("adjusted", "target"):
        preview_mode = "adjusted"

    viewport = manifest.get("viewport")
    if viewport is not None and not isinstance(viewport, dict):
        viewport = None

    return ProjectData(
        source_name=str(manifest.get("source_name", "None")),
        source_image=source_image,
        preview_mode=preview_mode,
        brightness=float(adj.get("brightness", 0.0)),
        contrast=float(adj.get("contrast", 1.0)),
        hue=float(adj.get("hue", 0.0)),
        saturation=float(adj.get("saturation", 1.0)),
        gamma=float(adj.get("gamma", 1.0)),
        blur=float(adj.get("blur", 0.0)),
        invert=bool(adj.get("invert", False)),
        crop_box=crop_box,
        resolution=int(opt.get("resolution", 128)),
        iterations=int(opt.get("iterations", 4)),
        material_name=str(opt.get("material_name", "Acrylic (PMMA)")),
        refractive_index=float(opt.get("refractive_index", ACRYLIC_REFRACTIVE_INDEX)),
        focal_length_mm=float(opt.get("focal_length_mm", 200.0)),
        canvas_size_mm=float(opt.get("canvas_size_mm", 100.0)),
        base_thickness_mm=float(opt.get("base_thickness_mm", 15.0)),
        viewport=viewport,
    )
