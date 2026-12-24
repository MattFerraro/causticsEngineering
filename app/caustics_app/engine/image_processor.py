"""Image preprocessing pipeline for goal-based caustic generation.

Every adjustment here runs BEFORE energy normalization (or modifies the dynamic
range / hue luminance balance prior to Rec. 601 grayscale conversion), so each
slider has a real, visible impact on the normalized caustic target and mesh.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter


@dataclass
class ImageAdjustments:
    """User-adjustable image properties that affect the caustic mesh output."""

    brightness: float = 0.0   # Additive shadow lift [-0.5, +0.5]
    contrast: float = 1.0     # Linear contrast around 0.5 [0.2, 3.0]
    hue: float = 0.0          # HSL hue rotation in degrees [-180, +180]
    saturation: float = 1.0   # HSL saturation multiplier [0.0, 2.0]
    gamma: float = 1.0        # Midtone gamma power [0.3, 3.0]
    blur: float = 0.0         # Gaussian smoothing sigma in px [0.0, 8.0]
    invert: bool = False      # Invert luminance


@dataclass
class ProcessedImage:
    """Preprocessed image previews and solver-ready intensity grid."""

    width: int
    height: int
    adjusted_rgb_uint8: np.ndarray    # (H, W, 3) uint8 color preview
    target_preview_uint8: np.ndarray  # (H, W) uint8 normalized caustic target preview
    gray_grid: np.ndarray             # (H, W) float64 in [0.01, 1.0]
    normalized_grid: np.ndarray       # (H, W) float64 with mean == 1.0


def _rgb_to_hsl(rgb: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    r = rgb[..., 0]
    g = rgb[..., 1]
    b = rgb[..., 2]

    cmax = np.maximum(np.maximum(r, g), b)
    cmin = np.minimum(np.minimum(r, g), b)
    delta = cmax - cmin

    l = 0.5 * (cmax + cmin)

    s = np.zeros_like(l)
    nonzero = delta > 1e-7
    denom = 1.0 - np.abs(2.0 * l - 1.0)
    valid_s = nonzero & (denom > 1e-7)
    s[valid_s] = np.clip(delta[valid_s] / denom[valid_s], 0.0, 1.0)

    h = np.zeros_like(l)
    mask_r = nonzero & (cmax == r)
    mask_g = nonzero & (cmax == g) & ~mask_r
    mask_b = nonzero & ~mask_r & ~mask_g

    h[mask_r] = ((g[mask_r] - b[mask_r]) / delta[mask_r]) % 6.0
    h[mask_g] = ((b[mask_g] - r[mask_g]) / delta[mask_g]) + 2.0
    h[mask_b] = ((r[mask_b] - g[mask_b]) / delta[mask_b]) + 4.0
    h = (h / 6.0) % 1.0

    return h, s, l


def _hue_to_rgb(p: np.ndarray, q: np.ndarray, t: np.ndarray) -> np.ndarray:
    t = t % 1.0
    out = np.empty_like(t)
    m1 = t < (1.0 / 6.0)
    m2 = (~m1) & (t < 0.5)
    m3 = (~m1) & (~m2) & (t < (2.0 / 3.0))
    m4 = (~m1) & (~m2) & (~m3)

    out[m1] = p[m1] + (q[m1] - p[m1]) * 6.0 * t[m1]
    out[m2] = q[m2]
    out[m3] = p[m3] + (q[m3] - p[m3]) * (2.0 / 3.0 - t[m3]) * 6.0
    out[m4] = p[m4]
    return out


def _hsl_to_rgb(h: np.ndarray, s: np.ndarray, l: np.ndarray) -> np.ndarray:
    q = np.where(l < 0.5, l * (1.0 + s), l + s - l * s)
    p = 2.0 * l - q
    r = _hue_to_rgb(p, q, h + 1.0 / 3.0)
    g = _hue_to_rgb(p, q, h)
    b = _hue_to_rgb(p, q, h - 1.0 / 3.0)
    return np.stack([r, g, b], axis=-1)


def resize_preserving_aspect(pil_image: Image.Image, max_resolution: int) -> Image.Image:
    """Resize PIL image so longest side equals max_resolution, minimum side >= 8."""
    rgb_img = pil_image.convert("RGB")
    src_w, src_h = rgb_img.size
    if src_w <= 0 or src_h <= 0:
        raise ValueError("Input image has invalid dimensions.")
    target_max = max(8, int(max_resolution))
    if src_w >= src_h:
        new_w = target_max
        new_h = max(8, int(round(target_max * (src_h / src_w))))
    else:
        new_h = target_max
        new_w = max(8, int(round(target_max * (src_w / src_h))))
    if (new_w, new_h) != (src_w, src_h):
        return rgb_img.resize((new_w, new_h), Image.Resampling.LANCZOS)
    return rgb_img


def apply_crop(
    pil_image: Image.Image,
    crop_box: tuple[float, float, float, float] | None,
) -> Image.Image:
    """Apply normalized crop_box (x0, y0, x1, y1) in [0, 1], keeping >= 8x8 px."""
    rgb_img = pil_image.convert("RGB")
    if crop_box is None:
        return rgb_img
    w, h = rgb_img.size
    x0, y0, x1, y1 = crop_box
    x0 = max(0.0, min(1.0, float(x0)))
    y0 = max(0.0, min(1.0, float(y0)))
    x1 = max(0.0, min(1.0, float(x1)))
    y1 = max(0.0, min(1.0, float(y1)))
    if x1 < x0:
        x0, x1 = x1, x0
    if y1 < y0:
        y0, y1 = y1, y0
    left = int(round(x0 * w))
    top = int(round(y0 * h))
    right = int(round(x1 * w))
    bottom = int(round(y1 * h))
    min_dim = min(8, w, h)
    if right - left < min_dim:
        right = min(w, left + min_dim)
        left = max(0, right - min_dim)
    if bottom - top < min_dim:
        bottom = min(h, top + min_dim)
        top = max(0, bottom - min_dim)
    if (left, top, right, bottom) == (0, 0, w, h):
        return rgb_img
    return rgb_img.crop((left, top, right, bottom))


def _apply_adjustments_rgb(
    rgb: np.ndarray,
    adjustments: ImageAdjustments,
    blur_scale: float = 1.0,
) -> np.ndarray:
    """Apply hue, saturation, contrast, brightness, gamma, invert, and blur in [0, 1] RGB."""
    # 1. Hue rotation & saturation scaling before luminance conversion
    if abs(adjustments.hue) > 1e-4 or abs(adjustments.saturation - 1.0) > 1e-4:
        h, s, l = _rgb_to_hsl(rgb)
        if abs(adjustments.hue) > 1e-4:
            h = (h + (adjustments.hue / 360.0)) % 1.0
        if abs(adjustments.saturation - 1.0) > 1e-4:
            s = np.clip(s * adjustments.saturation, 0.0, 1.0)
        rgb = _hsl_to_rgb(h, s, l)

    # 2. Contrast around 0.5 and additive brightness (shadow lift)
    if abs(adjustments.contrast - 1.0) > 1e-4:
        rgb = (rgb - 0.5) * adjustments.contrast + 0.5
    if abs(adjustments.brightness) > 1e-4:
        rgb = rgb + adjustments.brightness
    rgb = np.clip(rgb, 0.0, 1.0)

    # 3. Gamma curve
    if abs(adjustments.gamma - 1.0) > 1e-4:
        gamma = max(0.05, float(adjustments.gamma))
        rgb = np.power(rgb, gamma)

    # 4. Optional invert
    if adjustments.invert:
        rgb = 1.0 - rgb

    # 5. Optional Gaussian smoothing
    sigma = float(adjustments.blur) * max(float(blur_scale), 1e-3)
    if sigma > 1e-3:
        rgb = gaussian_filter(rgb, sigma=(sigma, sigma, 0.0))
        rgb = np.clip(rgb, 0.0, 1.0)

    return rgb


def process_image(
    pil_image: Image.Image,
    max_resolution: int,
    adjustments: ImageAdjustments,
    crop_box: tuple[float, float, float, float] | None = None,
) -> ProcessedImage:
    """Apply optional crop and adjustments, producing previews and solver input arrays."""
    cropped = apply_crop(pil_image, crop_box)
    resized = resize_preserving_aspect(cropped, max_resolution)
    rgb = np.asarray(resized, dtype=np.float32) / 255.0
    rgb = _apply_adjustments_rgb(rgb, adjustments, blur_scale=1.0)

    adjusted_rgb_uint8 = np.clip(rgb * 255.0 + 0.5, 0.0, 255.0).astype(np.uint8)

    # 6. Rec. 601 luminance conversion with safe non-zero floor to avoid extreme pinching
    gray = (
        0.299 * rgb[..., 0].astype(np.float64)
        + 0.587 * rgb[..., 1].astype(np.float64)
        + 0.114 * rgb[..., 2].astype(np.float64)
    )
    gray = np.clip(gray, 0.01, 1.0)

    # 7. Energy normalization matching engineer_caustics: mean(normalized) == 1.0
    total = float(np.sum(gray))
    normalized = gray * (gray.size / max(total, 1e-12))

    # 8. Displayable grayscale preview of the normalized caustic target
    p995 = max(float(np.percentile(normalized, 99.5)), 1e-6)
    target_preview_uint8 = np.clip((normalized / p995) * 255.0, 0.0, 255.0).astype(np.uint8)

    height, width = gray.shape
    return ProcessedImage(
        width=width,
        height=height,
        adjusted_rgb_uint8=adjusted_rgb_uint8,
        target_preview_uint8=target_preview_uint8,
        gray_grid=gray,
        normalized_grid=normalized,
    )


def render_working_image(
    pil_image: Image.Image,
    adjustments: ImageAdjustments,
    crop_box: tuple[float, float, float, float] | None = None,
    mode: str = "adjusted",
    blur_reference_res: int = 128,
) -> Image.Image:
    """Render the cropped working image at full cropped resolution ('adjusted' RGB or 'target' grayscale)."""
    cropped = apply_crop(pil_image, crop_box)
    rgb = np.asarray(cropped, dtype=np.float32) / 255.0
    blur_scale = max(cropped.size) / max(1, int(blur_reference_res))
    rgb = _apply_adjustments_rgb(rgb, adjustments, blur_scale=blur_scale)

    if mode == "target":
        gray = (
            0.299 * rgb[..., 0].astype(np.float64)
            + 0.587 * rgb[..., 1].astype(np.float64)
            + 0.114 * rgb[..., 2].astype(np.float64)
        )
        gray = np.clip(gray, 0.01, 1.0)
        total = float(np.sum(gray))
        normalized = gray * (gray.size / max(total, 1e-12))
        p995 = max(float(np.percentile(normalized, 99.5)), 1e-6)
        gray_u8 = np.clip((normalized / p995) * 255.0, 0.0, 255.0).astype(np.uint8)
        return Image.fromarray(gray_u8, mode="L")

    rgb_u8 = np.clip(rgb * 255.0 + 0.5, 0.0, 255.0).astype(np.uint8)
    return Image.fromarray(rgb_u8, mode="RGB")


def save_working_image(
    pil_image: Image.Image,
    filepath: str | Path,
    adjustments: ImageAdjustments,
    crop_box: tuple[float, float, float, float] | None = None,
    mode: str = "adjusted",
    blur_reference_res: int = 128,
) -> Path:
    """Save the cropped and adjusted working image at full cropped resolution."""
    out_path = Path(filepath)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    img = render_working_image(
        pil_image,
        adjustments,
        crop_box=crop_box,
        mode=mode,
        blur_reference_res=blur_reference_res,
    )
    save_kwargs: dict[str, object] = {}
    if out_path.suffix.lower() in (".jpg", ".jpeg"):
        save_kwargs["quality"] = 95
    img.save(out_path, **save_kwargs)
    return out_path
