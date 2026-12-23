"""Wavefront .OBJ and binary .STL exporters for generated watertight caustic meshes."""

from __future__ import annotations

import struct
import zipfile
from pathlib import Path

import numpy as np

from .caustics_solver import CausticMeshResult


def export_obj(result: CausticMeshResult, filepath: str | Path) -> None:
    """Export watertight mesh as Wavefront .OBJ (millimeters, Z-up, 1-based face indices)."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)

    verts_mm = result.positions.astype(np.float64, copy=False) * 1000.0
    faces = result.indices + 1  # OBJ indices are 1-based

    lines: list[str] = [
        "# Caustics Engineering Studio OBJ Export (units: millimeters)",
        f"# dims {result.grid_width + 1} {result.grid_height + 1}",
        f"# size_mm {result.physical_width * 1000.0:.3f} {result.physical_height * 1000.0:.3f}",
        f"# relief_mm {(result.relief_max - result.relief_min) * 1000.0:.4f}",
    ]
    # Fast formatted dumps using NumPy buffer serialization
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
        np.savetxt(fh, verts_mm, fmt="v %.5f %.5f %.5f")
        np.savetxt(fh, faces, fmt="f %d %d %d")


def export_stl(result: CausticMeshResult, filepath: str | Path) -> None:
    """Export watertight mesh as binary .STL (millimeters, Z-up) for 3D printing / CNC."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)

    verts_mm = (result.positions.astype(np.float64, copy=False) * 1000.0).astype(np.float32)
    faces = result.indices
    tri_count = int(faces.shape[0])

    v0 = verts_mm[faces[:, 0]]
    v1 = verts_mm[faces[:, 1]]
    v2 = verts_mm[faces[:, 2]]
    normals = np.cross(v1 - v0, v2 - v0)
    lengths = np.linalg.norm(normals, axis=1, keepdims=True)
    normals = normals / np.where(lengths > 1e-12, lengths, 1.0)

    stl_dtype = np.dtype([
        ("normal", "<f4", (3,)),
        ("v0", "<f4", (3,)),
        ("v1", "<f4", (3,)),
        ("v2", "<f4", (3,)),
        ("attr", "<u2"),
    ])
    records = np.empty(tri_count, dtype=stl_dtype)
    records["normal"] = normals.astype(np.float32, copy=False)
    records["v0"] = v0
    records["v1"] = v1
    records["v2"] = v2
    records["attr"] = 0

    header = b"Caustics Engineering Studio Binary STL (units: millimeters)"
    header = header.ljust(80, b"\x00")[:80]

    with path.open("wb") as fh:
        fh.write(header)
        fh.write(struct.pack("<I", tri_count))
        fh.write(records.tobytes())


def export_3mf(result: CausticMeshResult, filepath: str | Path) -> None:
    """Export watertight mesh as a 3MF package (millimeters, Z-up) for modern slicers."""
    path = Path(filepath)
    path.parent.mkdir(parents=True, exist_ok=True)

    # Convert meters to millimeters per 3MF convention
    verts_mm = result.positions.astype(np.float64, copy=False) * 1000.0
    faces = result.indices

    content_types_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">\n'
        '  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml" />\n'
        '  <Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml" />\n'
        '</Types>\n'
    )
    rels_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n'
        '  <Relationship Target="/3D/3dmodel.model" Id="rel0" '
        'Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel" />\n'
        '</Relationships>\n'
    )

    # Vectorized XML line generation keeps even 256px meshes fast
    v_lines = [
        f'          <vertex x="{x:.5f}" y="{y:.5f}" z="{z:.5f}" />'
        for x, y, z in verts_mm.tolist()
    ]
    t_lines = [
        f'          <triangle v1="{v1}" v2="{v2}" v3="{v3}" />'
        for v1, v2, v3 in faces.tolist()
    ]

    model_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<model unit="millimeter" xml:lang="en-US" '
        'xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">\n'
        '  <metadata name="Title">Caustics Engineering Surface Mesh</metadata>\n'
        '  <metadata name="Application">Caustics Engineering Studio</metadata>\n'
        '  <resources>\n'
        '    <object id="1" type="model" name="CausticMesh">\n'
        '      <mesh>\n'
        '        <vertices>\n'
        + "\n".join(v_lines)
        + '\n        </vertices>\n'
        '        <triangles>\n'
        + "\n".join(t_lines)
        + '\n        </triangles>\n'
        '      </mesh>\n'
        '    </object>\n'
        '  </resources>\n'
        '  <build>\n'
        '    <item objectid="1" />\n'
        '  </build>\n'
        '</model>\n'
    )

    with zipfile.ZipFile(path, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types_xml)
        zf.writestr("_rels/.rels", rels_xml)
        zf.writestr("3D/3dmodel.model", model_xml)
