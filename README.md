# Caustics Engineering Studio

A standalone native Windows desktop application built on top of [`MattFerraro/causticsEngineering`](https://github.com/MattFerraro/causticsEngineering) for designing 3D surface meshes that refract light into target caustic images.

All original Julia source files (`src/`, `examples/`, `docs/`, `run.jl`, `Project.toml`, `LICENSE`) are preserved in this repository. For background on the original optimal-transport caustics algorithm, see Matt Ferraro's write-up at [mattferraro.dev/posts/caustics-engineering](https://mattferraro.dev/posts/caustics-engineering) (based on the Poisson-based method of Yue et al.).

---

## What's New (Changes from the Original)

### 1. Standalone Native Desktop Application
- Built with Python 3.11, **PySide6**, **OpenGL 3.3 Core** (`QOpenGLWidget`, 4× MSAA), **NumPy**, **SciPy**, and **Pillow**, and packaged with PyInstaller into `app/dist/CausticsEngineering/CausticsEngineering.exe`.
- **One-click launch:** Double-click `Launch Caustics Engineering.bat` to open the app immediately with the bundled `examples/cat_posing.jpg` sample loaded.

### 2. Faster Solver & Bug Fixes Ported from `src/create_mesh.jl`
- **Exact 2D Type-II DCT Neumann Poisson solver** (`app/caustics_app/engine/poisson_dct.py`): Uses `scipy.fft.dctn`/`idctn` (`< 1e-11` residual), running ~100×–1000× faster than the original Julia SOR `relax!` loop (128×128 solves in roughly 250 ms).
- **Fixed `findT` triangle-collapse quadratic typo:** Corrected `b = x1 * v1 + y2 * u1 - x2 * v1 - y1 * u2` → `b = x1 * v2 + y2 * u1 - x2 * v1 - y1 * u2` from `src/create_mesh.jl` line 85, and added a linear zero-division guard.
- **Removed hardcoded `512 × 512` assumptions:**
  - Replaced hardcoded `512 * 512` zero-mean shift with dynamic `width * height`.
  - Replaced hardcoded `1 / 512 * artifactSize` scaling with dynamic `artifact_size / max(w, h)` and strict perimeter boundary clamping so side walls stay plumb and never skew.
- **Watertight solidification & creased OpenGL buffers:** Produces outward-CCW watertight geometry (warped top relief, flat base at `Z = 0`, 4 side walls) alongside creased-edge buffers for crisp machined-edge shading.
- **Forward Snell's-law ray-traced caustic projection:** Computes a live preview image of the refracted caustic pattern for the Preview Render screen.

### 3. Image Upload, Cropping, Canvas Size & Mesh-Affecting Controls
- **Upload & drag-and-drop:** Load PNG, JPG, BMP, WebP, or TIFF images via `Upload...` (`Ctrl+O`), drag-and-drop onto the window, or click `Cat Sample` to reload `cat_posing.jpg`.
- **Live target preview toggle:** Switch between **Adjusted** (color) and **Caustic Target (Gray)** (the energy-normalized luminance map actually fed to the solver).
- **Interactive Crop & Canvas Size dialog (`Ctrl+Shift+C`):** 8-handle crop box with `Free`, `1:1`, `4:3`, and `16:9` aspect locks, rule-of-thirds overlay, live pixel dimensions, and linked physical `W × H mm` Canvas Size (`20.0–500.0 mm`). Changing Canvas Size adjusts X/Y footprint.
- **7 mesh-affecting Image Properties** (each with both a slider and an inline editable numeric box):
  - **Brightness (Shadow Lift)** (`-0.50` to `0.50`) — additive lift before energy normalization so dark areas don't pinch to zero.
  - **Contrast** (`0.20` to `3.00`) — tonal separation around mid-gray.
  - **Hue** (`-180°` to `180°`) — rotates HSL hue *before* Rec. 601 grayscale conversion, shifting luminance across colored regions.
  - **Saturation** (`0.00` to `2.00`) — adjusts color vividness before Rec. 601 luminance conversion.
  - **Gamma** (`0.30` to `3.00`) — midtone power curve.
  - **Smoothing (Blur)** (`0.0` to `8.0 px`) — Gaussian blur to tame noise and sharp machining spikes.
  - **Invert luminance** — swaps dark and bright areas.

### 4. Interactive 3D OpenGL Viewport
- **Projection toggle:** Switch between **Perspective** and **Orthographic** views.
- **Corner 3D ViewCube:** Live-rotated cube in the top-right corner with clickable faces/edges/corners (including Iso), drag-to-orbit, XYZ axis triad, and Home reset button.
- **Three viewing modes:**
  - **Wire Edges:** Toggle between **Wireframe** (dark occluded fill + cyan edges) and **Vertices** (elevation-tinted point cloud with adjustable point size).
  - **Solid Object:** Opaque shaded preview with **High Contrast** raking illumination and **Shadows** (`2048×2048` 3×3 PCF soft shadow map).
  - **Preview Render:** Two-pass screen-space Snell refraction using the selected material's refractive index `n`, chromatic dispersion, Beer-Lambert edge tint, Schlick Fresnel reflections, and optional **Caustic Projection** floating screen.

### 5. Multi-Material Refractive Index & IOR Calibration Suite
- **9 built-in material presets + Custom (`1.050–3.000`):** `Acrylic (PMMA) 1.490`, `Water 1.333`, `Fused Silica 1.458`, `Crown Glass (BK7) 1.517`, `Polycarbonate 1.586`, `Flint Glass 1.620`, `Sapphire 1.770`, `Cubic Zirconia 2.150`, and `Diamond 2.417`.
- **5-tab Refractive Index (IOR) Calibration Tools & Laser Methods Reference dialog (`Ctrl+K`)** (with live optical ray diagrams, 3D preview inside the main viewport, `.OBJ`/`.STL`/`.3MF` export, inverse calculators, and one-click **Apply n to Optical Settings**):
  1. **Sliding Split-Line Ruler** — wedge + flat step block plus a **1:1 printable SVG Wall Ruler** (`10` SVG user units/mm `viewBox` with exact `mm` physical dimensions, `0 REF` line, `50.0 mm` print-verification bar, readable dynamic typography, and automatic `-90°` label rotation when tick spacing `< 4.5 mm`).
  2. **Vernier Multi-Split Scale** — single coupon with an array of wedges tuned across a user-defined IOR range.
  3. **Twin-Edge Prism** — symmetrical double-bevel prism that splits a laser into two opposing spots separated by `2d`.
  4. **Calibration Lens** — plano-convex **Cylindrical** (line-focus) or **Spherical** (point-focus) lens with a smooth top surface.
  5. **Other Calibration Methods Using Laser Pointer** — interactive calculators and reference notes for **60° Minimum-Deviation Prism**, **TIR Critical Angle** (semi-cylinder / staircase), **Tilted Parallel Slab**, and **Brewster's Angle** polarized null.

### 6. Multi-Format Export & Tool Hints
- Watertight **`.OBJ`**, binary **`.STL`**, and compressed **`.3MF`** all export in **millimeters (Z-up)**.
- **Project files & working image export (top `File` menu):** Save/open self-contained **`.caustic`** project archives (embedding the lossless source image plus all adjustments, crop, optical, and viewport settings) and save the cropped/adjusted working image (or normalized target) at full cropped resolution.
- **Usability:** Hover tooltips on controls and scroll-wheel-safe numeric fields in Canvas Size and Mesh & Optical Settings.

---

## User Guide

### 1. Launching the Application
- **Packaged Windows executable (recommended):** Double-click `Launch Caustics Engineering.bat` at the repo root, or run `app\dist\CausticsEngineering\CausticsEngineering.exe`.
- **From source:** See [Developer Guide](#developer-guide) below.

On startup, the app automatically loads and solves the bundled `examples/cat_posing.jpg` sample so you can inspect the viewport immediately.

### 2. Loading, Cropping & Sizing Your Image
1. Load an image using **Upload...** (`Ctrl+O`), by dragging and dropping an image file onto the window, or by clicking **Cat Sample**.
2. Click **Crop...** (`Ctrl+Shift+C`) to trim your artwork:
   - Drag any of the 8 handles to resize or drag inside the box to move.
   - Optionally lock the aspect ratio (`Free`, `1:1`, `4:3`, or `16:9`).
   - Adjust the physical **Canvas Size** (`mm`) in the crop dialog or directly in the **Source Image** card (`20.0–500.0 mm`, changing X/Y footprint without scaling Z base thickness; click **Generate 3D Mesh** after resizing).

### 3. Tuning Image Properties
Adjust the sliders in **Image Properties**—or click any number on the right to type an exact value and press `Enter`:

| Setting | Range | Effect on Caustic Mesh |
|---|---|---|
| **Brightness (Shadow Lift)** | `-0.50` to `0.50` | Adds a luminance floor before energy normalization. Raises dark areas to prevent extreme surface pinching. |
| **Contrast** | `0.20` to `3.00` | Increases or reduces tonal separation around mid-gray. Higher contrast produces deeper relief. |
| **Hue** | `-180°` to `180°` | Rotates colors before Rec. 601 grayscale conversion, shifting relative brightness across colored areas. |
| **Saturation** | `0.00` to `2.00` | Controls color vividness prior to grayscale conversion. |
| **Gamma** | `0.30` to `3.00` | Applies a midtone power curve (`< 1` brightens midtones; `> 1` darkens them). |
| **Smoothing (Blur)** | `0.0` to `8.0 px` | Softens high-frequency noise and steep local spikes for cleaner machining/printing. |
| **Invert luminance** | Checkbox | Swaps bright and dark regions (useful for dark line art on a light background). |

Use the **Adjusted** / **Caustic Target (Gray)** buttons beneath the thumbnail to check the exact normalized luminance map going into the solver. Click **Reset** in the card header to revert sliders, or press `Ctrl+Z` / `Ctrl+Y` to step through undo/redo history.

### 4. Configuring Mesh & Optical Settings
Click **MESH & OPTICAL SETTINGS** to expand it.

- **Mesh Resolution:** `64 px (Fast)`, `128 px (Balanced)`, `256 px (High)`, or `512 px (Ultra)` along the longest image edge.
- **Material:** Choose one of the 9 transparent presets or select **Custom**.
- **Refractive Index (n):** Range `1.050–3.000`. Higher `n` bends light more strongly per degree of tilt, producing shallower relief for the same focal length.
- **Iterations:** `1–8` (default `4`). Higher values tighten optimal-transport accuracy.
- **Focal Length (mm):** `100.0–1000.0 mm` (default `200.0 mm`). Distance from the sculpted face to the image plane; shorter focal lengths require deeper relief.
- **Base Thickness (mm):** `5.0–100.0 mm` (default `15.0 mm`). Stock material thickness (maximum Z height of the mesh); the caustic relief is carved downward from this top surface.

### 5. Generating & Inspecting in the 3D Viewport
Click **Generate 3D Mesh** to run the solver. The progress bar and stage label show if calculation was successful.

**Viewport navigation:**
- **Orbit:** Left-click drag in the viewport (or drag on the corner **3D ViewCube**).
- **Pan:** Right-click drag or middle-click drag.
- **Zoom:** Mouse scroll wheel.
- **Snap views:** Click any face, edge, or corner of the top-right **ViewCube**, or click its **Home** button (or press `R`) to reset.
- **Projection:** Toggle **Perspective** vs. **Orthographic** in the viewport toolbar or `View` menu.

**Viewing modes:**
- **Wire Edges:** Switch between **Wireframe** and **Vertices** (with a point-size control).
- **Solid Object:** Toggle **High Contrast** (raking lighting to inspect surface waviness) and **Shadows**.
- **Preview Render:** View the mesh as a refractive transparent block using your chosen `n`. Toggle **Caustic Projection** to display the forward ray-traced image on a floating screen above the piece.

### 6. Calibrating a Custom Material's Refractive Index (IOR)
If you are casting resin, printing clear photopolymer, or machining an uncharacterized acrylic/glass stock, there is a set of refractive index calibrations to determine the exact `n` value needed open **`Tools → IOR Calibration Tools...`** (`Ctrl+K`) or click **Calibrate IOR...** inside Mesh & Optical Settings.

1. Choose one of the four test-part tabs:
   - **Sliding Split-Line Ruler:** Export the stepped wedge part (`.OBJ`/`.STL`/`.3MF`) and its **1:1 printable SVG Wall Ruler**. **Print the SVG at 100% / Actual Size** (disable "Fit to Page") and verify the printed **`50.0 mm`** check bar with a ruler/caliper. Shine a collimated laser across the flat/wedge step boundary, read the offset from `0 REF`, and enter it to compute `n`.
   - **Vernier Multi-Split Scale:** Export a multi-wedge coupon spanning your expected IOR range. Shine collimated light (e.g., sunlight, a distant point source, or a laser) across the columns and record which column aligns with the reference slot to read your `n` value.
   - **Twin-Edge Prism:** Export the double-bevel prism, shine a laser across the apex, and measure the center-to-center spacing `2d` between the two spots on a wall at distance `L`.
   - **Calibration Lens:** Export a smooth plano-convex **Cylindrical** or **Spherical** lens, collimate light into the flat side, measure the sharp focus distance `f` on a paper screen, and enter `f` to compute `n`.
2. Click **Preview in 3D Viewport** on any tab to inspect the calibration geometry directly in the main OpenGL viewport.
3. Click **Apply n to Optical Settings** to copy the measured `n` straight back into the main solver (sets Material to `Custom`).
4. Check the **Other Laser Methods** tab for reference formulas and interactive calculators covering **60° Minimum-Deviation Prism**, **TIR Critical Angle**, **Tilted Parallel Slab**, and **Brewster's Angle**.

> **Tip:** Use a single-wavelength **532 nm green laser pointer** rather than white light during calibration to avoid chromatic dispersion broadening your spot, and polish both optical faces cleanly to avoid distortions introduced from sanding.

### 7. Exporting Meshes & Manufacturing Tips
Once a mesh is generated, export buttons activate in the sidebar footer (and `File` menu):

| Format | Units | Best For |
|---|---|---|
| **`.OBJ`** (`Ctrl+E`) | Millimeters (Z-up) | Blender, CAD/CAM import, inspection (includes `# size_mm` header comment) |
| **`.STL`** | Millimeters (Z-up) | Binary watertight mesh for 3D printing slicers and CAM toolpaths |
| **`.3MF`** | Millimeters (Z-up) | Compressed modern slicer format ready to open directly at true physical size |

**Quick manufacturing tips:**
- Keep the **flat back face** parallel and optically clear.
- Optical clarity matters more than microscopic geometry: flame-polish machined PMMA or wet-sand/clear-coat SLA resin prints.
- Shorter focal lengths look more dramatic but create steeper slopes that are harder to polish and mill; start around `200`–`400 mm` for easier fabrication.

### 8. Keyboard Shortcuts

| Shortcut | Action |
|---|---|
| `Ctrl+Shift+O` | Open `.caustic` project |
| `Ctrl+S` | Save project |
| `Ctrl+Shift+S` | Save project as |
| `Ctrl+O` | Open source image |
| `Ctrl+Shift+I` | Save working image |
| `Ctrl+E` | Export `.OBJ` |
| `Ctrl+Z` | Undo |
| `Ctrl+Y` / `Ctrl+Shift+Z` | Redo |
| `Ctrl+Shift+C` | Open Crop & Canvas Size dialog |
| `Ctrl+K` | Open IOR Calibration Tools & Laser Methods Reference |
| `R` | Reset 3D camera |

---

## Developer Guide

### Repository Layout
```text
causticsEngineering/
├── Launch Caustics Engineering.bat      # Double-click launcher for standalone .exe
├── README.md                            # This file
├── app/
│   ├── caustics_app/
│   │   ├── main.py                      # App entry point (supports --smoke-test)
│   │   ├── engine/
│   │   │   ├── poisson_dct.py           # Exact 2D DCT-II Neumann Poisson solver
│   │   │   ├── caustics_solver.py       # Vectorized solver, bug fixes, solidification, ray projection
│   │   │   ├── image_processor.py       # Crop, adjustments, Rec. 601 luminance, normalization
│   │   │   ├── exporters.py             # .OBJ, binary .STL, compressed .3MF exporters
│   │   │   └── calibration_parts.py     # 4 test parts, 1:1 SVG ruler, 4 extra laser calculators
│   │   └── ui/
│   │       ├── theme.py                 # Dark CAD stylesheet
│   │       ├── shaders.py               # OpenGL 3.3 Core GLSL shaders
│   │       ├── gl_viewport.py           # QOpenGLWidget viewport (Wire, Solid, Preview, PCF, refraction)
│   │       ├── view_cube.py             # Interactive corner 3D ViewCube
│   │       ├── crop_dialog.py           # Crop & physical Canvas Size modal dialog
│   │       ├── calibration_dialog.py    # 5-tab IOR Calibration Studio with QPainter ray diagrams
│   │       ├── history.py               # Undo/redo snapshot stack (up to 100 states)
│   │       └── main_window.py           # Main desktop window & SolverWorker QThread
│   ├── tests/
│   │   ├── test_solver.py               # Solver, DCT, findT fix, and exporter tests
│   │   └── test_calibration.py          # Calibration geometry, inverse IOR, and SVG ruler tests
│   ├── requirements.txt                 # Python dependencies
│   ├── CausticsEngineering.spec         # PyInstaller spec (excludes QtWebEngine)
│   ├── build_exe.ps1                    # Standalone Windows build script
│   └── dist/CausticsEngineering/        # Packaged standalone executable
├── src/                                 # Original Julia implementation (preserved)
├── examples/                            # Original sample image & loss plots (preserved)
├── docs/                                # Original Julia docs (preserved)
├── test/                                # Original Julia tests (preserved)
├── Project.toml                         # Original Julia project file
├── run.jl                               # Original Julia CLI script
└── LICENSE                              # Repository license
```

### Running from Source
From PowerShell inside the repository root:

```powershell
python -m venv app\.venv
app\.venv\Scripts\python.exe -m pip install -r app\requirements.txt
app\.venv\Scripts\python.exe app\caustics_app\main.py
```

*(Alternatively, run `.\.venv\Scripts\python.exe -m caustics_app.main` from inside `app\`.)*

For a headless startup/solver sanity check:
```powershell
app\.venv\Scripts\python.exe app\caustics_app\main.py --smoke-test
```

### Running the Test Suite
```powershell
cd app
.\.venv\Scripts\pytest.exe tests -v
```

### Rebuilding the Standalone Windows Executable
```powershell
cd app
powershell -NoProfile -ExecutionPolicy Bypass -File .\build_exe.ps1
```
Output is written to `app\dist\CausticsEngineering\CausticsEngineering.exe` (excluding `QtWebEngine*` so no browser binaries are bundled).

---

## Original Julia Implementation

The original Julia implementation by Matt Ferraro remains untouched in this repository. To run the cat example from the original blog post in Julia:

- Step line-by-line through `src/scratchpad.jl`, **or**
- Run from the command line:

```bash
julia ./run.jl
```

*(Note: in the original Julia scripts, the input image path is hard-coded.)*
