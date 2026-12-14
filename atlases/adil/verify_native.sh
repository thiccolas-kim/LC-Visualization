#!/usr/bin/env bash
# Verify the Adil conversions against the source volumes.
#
# Check geometry and voxel values after any block averaging. Review the verification report
# before placing paired landmarks.
#
# Example that writes files from the project root
#     bash atlases/adil/verify_native.sh
#
# Source in the original export
#     55b_Adil-Verify-Native.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ADIL="$ROOT/atlases/Adil"
SRC="${ADIL_SOURCE:-$ADIL/raw/HumanBrainstem_v2021-01-12/Specimen_HumanBrainstem_v2020-05-05}"
OUT="$ADIL/template/native_nifti"
CONTAINER="${NIGHRES_SIF:-$NIGHRES_CONTAINER}"
if python3 -c 'import numpy,nibabel' >/dev/null 2>&1; then
  PY=(python3)
elif command -v singularity >/dev/null && [[ -f "$CONTAINER" ]]; then
  PY=(singularity exec "$CONTAINER" python3)
elif command -v apptainer >/dev/null && [[ -f "$CONTAINER" ]]; then
  PY=(apptainer exec "$CONTAINER" python3)
else
  echo 'Need Python with NumPy and NiBabel, or the Nighres container.' >&2; exit 1
fi
"${PY[@]}" - "$SRC" "$OUT" <<'PYCODE'
import sys, re, json, gzip, os, tempfile
from pathlib import Path
import numpy as np
import nibabel as nib

raw, out = map(Path, sys.argv[1:])
report = []
types = {
    "uchar": "u1",
    "unsigned char": "u1",
    "uint8": "u1",
    "uint8_t": "u1",
    "signed char": "i1",
    "int8": "i1",
    "int8_t": "i1",
    "short": "i2",
    "short int": "i2",
    "signed short": "i2",
    "signed short int": "i2",
    "int16": "i2",
    "int16_t": "i2",
    "ushort": "u2",
    "unsigned short": "u2",
    "unsigned short int": "u2",
    "uint16": "u2",
    "uint16_t": "u2",
    "int": "i4",
    "signed int": "i4",
    "int32": "i4",
    "int32_t": "i4",
    "uint": "u4",
    "unsigned int": "u4",
    "uint32": "u4",
    "uint32_t": "u4",
    "float": "f4",
    "double": "f8",
}


def vector(s):
    return np.array([float(x) for x in s.strip("()").split(",")])


def parse(p):
    fields = {}
    for line in p.read_text(encoding="ascii").splitlines():
        if ":" in line and not line.startswith("#") and ":=" not in line:
            k, v = line.split(":", 1)
            fields[k.strip().lower()] = v.strip()
    if int(fields["dimension"]) != 3:
        raise ValueError(f"{p}: expected scalar 3D")
    shape = tuple(map(int, fields["sizes"].split()))
    if len(shape) != 3 or min(shape) <= 0:
        raise ValueError(f"{p}: invalid sizes")
    dt = np.dtype(types[fields["type"].lower()])
    endian = fields.get("endian", "").lower()
    if dt.itemsize > 1:
        if endian not in ("little", "big"):
            raise ValueError(f"{p}: missing/unknown endian")
        dt = dt.newbyteorder("<" if endian == "little" else ">")
    dirs = re.findall(r"\([^)]*\)|none", fields["space directions"], flags=re.I)
    if len(dirs) != 3 or any(v.lower() == "none" for v in dirs):
        raise ValueError(f"{p}: invalid directions")
    A = np.eye(4)
    A[:3, :3] = np.column_stack([vector(v) for v in dirs])
    A[:3, 3] = vector(fields["space origin"])
    space = fields["space"].lower()
    transforms = {
        "left-posterior-superior": [-1, -1, 1],
        "lps": [-1, -1, 1],
        "right-anterior-superior": [1, 1, 1],
        "ras": [1, 1, 1],
        "left-anterior-superior": [-1, 1, 1],
        "las": [-1, 1, 1],
    }
    if space not in transforms:
        raise ValueError(f"{p}: unsupported coordinate space {space}")
    A[:3, :] *= np.array(transforms[space])[:, None]
    units = re.findall(r'"([^"]+)"', fields.get("space units", ""))
    if units:
        factors = {
            "mm": 1,
            "millimeter": 1,
            "millimeters": 1,
            "millimetre": 1,
            "millimetres": 1,
            "um": 0.001,
            "µm": 0.001,
            "micron": 0.001,
            "microns": 0.001,
            "micrometer": 0.001,
            "micrometers": 0.001,
        }
        if len(units) != 3 or any(u.lower() not in factors for u in units):
            raise ValueError(f"{p}: unsupported space units {units}")
        A[:3, :] *= np.array([factors[u.lower()] for u in units])[:, None]
    spacing = np.linalg.norm(A[:3, :3], axis=0)
    if not np.all(np.isfinite(A)) or abs(np.linalg.det(A[:3, :3])) < 1e-12:
        raise ValueError(f"{p}: invalid affine")
    if not np.all((spacing >= 0.01) & (spacing <= 1)):
        raise ValueError(f"{p}: unexpected spacing in mm: {spacing}; inspect header units")
    if int(fields.get("byte skip", "0")) != 0 or int(fields.get("line skip", "0")) != 0:
        raise ValueError(f"{p}: nonzero skip unsupported")
    data = p.parent / fields.get("data file", fields.get("datafile", "")).strip('"')
    if not data.is_file():
        raise ValueError(f"{p}: missing detached data {data}")
    enc = fields["encoding"].lower()
    if enc not in ("raw", "gzip", "gz"):
        raise ValueError(f"{p}: unsupported encoding {enc}")
    return fields, shape, dt, A, data, enc, spacing


def verify(p, name, gre=False, label=False):
    fields, shape, dt, A, data, enc, spacing = parse(p)
    expected = int(np.prod(shape, dtype=np.int64)) * dt.itemsize
    if enc in ("gzip", "gz"):
        with gzip.open(data, "rb") as f:
            content = f.read(expected + 1)
        if len(content) != expected:
            raise ValueError(f"{p}: raw byte count mismatch")
        a = np.frombuffer(content, dtype=dt).reshape(shape, order="F")
    else:
        if data.stat().st_size != expected:
            raise ValueError(f"{p}: raw byte count mismatch")
        a = np.memmap(data, dtype=dt, mode="r", shape=shape, order="F")
    B = A.copy()
    factor = 4 if gre else 1
    n = tuple(s // factor for s in shape)
    if gre:
        if not np.allclose(spacing, 0.05, atol=0.0005):
            raise ValueError("Unexpected GRE spacing")
        B[:3, 3] += A[:3, :3] @ np.full(3, (factor - 1) / 2)
        B[:3, :3] *= factor
    dest = out / (name + ".nii.gz")
    img = nib.load(dest)
    if img.shape != n or not np.allclose(img.affine, B, atol=1e-4, rtol=0):
        raise ValueError(f"{dest}: geometry mismatch")
    if img.header.get_xyzt_units()[0] != "mm":
        raise ValueError(f"{dest}: unexpected spatial units")
    # Read to EOF to validate the gzip stream, including its checksum.
    with gzip.open(dest, "rb") as f:
        while f.read(8 * 1024 * 1024):
            pass
    arr = np.asanyarray(img.dataobj)
    if not np.isfinite(arr).all():
        raise ValueError(f"{dest}: nonfinite image values")
    if gre:
        for k in range(n[2]):
            block = a[: n[0] * factor, : n[1] * factor, k * factor : (k + 1) * factor]
            ref = (
                block.reshape(n[0], factor, n[1], factor, factor)
                .mean(axis=(1, 3, 4), dtype=np.float64)
                .astype(np.float32)
            )
            if not np.array_equal(ref, arr[:, :, k]):
                raise ValueError(f"{dest}: GRE block average differs at slice {k}")
    else:
        for k in range(n[2]):
            if not np.array_equal(a[:, :, k], arr[:, :, k]):
                raise ValueError(f"{dest}: voxel mismatch at slice {k}")
    info = {
        "source": str(p),
        "output": str(dest),
        "source_shape": shape,
        "source_affine_RAS_mm": A.tolist(),
        "output_shape": arr.shape,
        "output_affine_RAS_mm": img.affine.tolist(),
        "range": [float(arr.min()), float(arr.max())],
        "block_average_factor": factor,
        "space_units_assumed_mm": not bool(fields.get("space units")),
        "verification": "geometry and voxel data matched original conversion",
    }
    if label:
        if arr.dtype.kind not in "ui" or arr.min() < 0:
            raise ValueError("Labels not nonnegative integers")
        ids = set()
        for k in range(n[2]):
            ids.update(int(i) for i in np.unique(arr[:, :, k]))
        info["label_ids"] = sorted(ids)
        lut = raw / "labels/HumanBrainstem_labels_lookup.txt"
        known = {int(line.split()[0]) for line in lut.read_text().splitlines() if line.strip()}
        if ids - known:
            raise ValueError(f"Labels missing from original lookup: {ids - known}")
        print("Label IDs:", sorted(ids), flush=True)
    report.append(info)
    print(
        f"PASS {name}: {img.shape}, spacing {nib.affines.voxel_sizes(img.affine)}, orientation {nib.aff2axcodes(img.affine)}",
        flush=True,
    )


for n in ("b0", "dwi", "fa", "md", "ad", "rd"):
    verify(raw / f"HumanBrainstem_{n}.nhdr", n)
verify(raw / "HumanBrainstem_gre.nhdr", "GRE_0p2mm", gre=True)
labels = list((raw / "labels").glob("*.nhdr"))
if len(labels) != 1:
    raise ValueError(f"Expected exactly one detached label header; found {labels}")
verify(labels[0], "labels_native", label=True)
path = out / "native_geometry.json"
if path.exists():
    print(f"Existing report preserved: {path} (all checks passed)")
else:
    with tempfile.NamedTemporaryFile(mode="w", dir=out, delete=False) as f:
        temp = Path(f.name)
        json.dump(report, f, indent=2)
        f.write("\n")
    try:
        os.link(temp, path)
    finally:
        temp.unlink()
    print(f"Wrote {path}")
print("All eight existing NIfTI files verified; no images rewritten.")
PYCODE
