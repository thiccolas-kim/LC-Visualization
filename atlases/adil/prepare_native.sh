#!/usr/bin/env bash
# Inspect the Adil source volumes and prepare native NIfTIs.
#
# Check orientation, units and source paths with inspect before prepare. The converted
# images live under template/native_nifti.
#
# Example from the project root
#     bash atlases/adil/prepare_native.sh inspect
#
# Source in the original export
#     55_Adil-Prepare-Native-inplace.sh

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
mode="${1:-inspect}"
case "$mode" in
  inspect)
    [[ -d "$SRC" ]] || {
      echo "Missing source: $SRC" >&2; exit 1
    }
    for f in "$SRC"/*.nhdr "$SRC"/labels/*.nhdr; do
      [[ -f "$f" ]] || continue
      echo "===== $f ====="
      cat "$f"
      echo
    done
    echo '===== LABEL FILES ====='
    ls -lh "$SRC/labels"
    echo '===== LABEL LOOKUP ====='
    cat "$SRC/labels/HumanBrainstem_labels_lookup.txt"
    ;;
  prepare)
    [[ -d "$SRC" ]] || {
      echo "Missing source: $SRC" >&2; exit 1
    }
    mkdir -p "$ADIL/raw" "$OUT" "$ADIL/archive"
    # Read the extracted specimen directly; do not duplicate or move raw data.
    for name in ad b0 dwi fa gre md rd; do
      [[ -s "$SRC/HumanBrainstem_${name}.nhdr" ]] || {
        echo "Missing header: $name" >&2; exit 1
      }
    done
    [[ -d "$SRC/labels" ]] || {
      echo 'Missing labels directory' >&2; exit 1
    }
    if python3 -c 'import numpy,nibabel' >/dev/null 2>&1; then
      PY=(python3)
    elif command -v singularity >/dev/null && [[ -f "$CONTAINER" ]]; then
      PY=(singularity exec "$CONTAINER" python3)
    elif command -v apptainer >/dev/null && [[ -f "$CONTAINER" ]]; then
      PY=(apptainer exec "$CONTAINER" python3)
    else
      echo 'Need Python with NumPy and NiBabel, or the Nighres container.' >&2; exit 1
    fi
    "${PY[@]}" - "$SRC" "$OUT" <<'PY'
import sys, re, json, gzip, shutil, tempfile, os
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


def convert(p, name, gre=False, label=False):
    fields, shape, dt, A, data, enc, spacing = parse(p)
    print(name, "shape", shape, "spacing", spacing, "space", fields["space"], flush=True)
    with tempfile.TemporaryDirectory(dir=out) as td:
        path = data
        if enc in ("gzip", "gz"):
            path = Path(td) / "data.raw"
            with gzip.open(data, "rb") as f, open(path, "wb") as g:
                shutil.copyfileobj(f, g, 8 * 1024 * 1024)
        expected = int(np.prod(shape, dtype=np.int64)) * dt.itemsize
        if path.stat().st_size != expected:
            raise ValueError(f"{p}: raw byte count mismatch")
        a = np.memmap(path, dtype=dt, mode="r", shape=shape, order="F")
        B = A.copy()
        factor = 1
        if gre:
            if not np.allclose(spacing, 0.05, atol=0.0005):
                raise ValueError(
                    f"{p}: expected 0.05 mm GRE; inspect header before choosing averaging factor"
                )
            factor = 4
            n = tuple(s // factor for s in shape)
            if min(n) < 1:
                raise ValueError("GRE too small")
            arr = np.empty(n, dtype=np.float32)
            for k in range(n[2]):
                block = a[: n[0] * factor, : n[1] * factor, k * factor : (k + 1) * factor]
                arr[:, :, k] = block.reshape(n[0], factor, n[1], factor, factor).mean(
                    axis=(1, 3, 4), dtype=np.float64
                )
            B[:3, 3] += A[:3, :3] @ np.full(3, (factor - 1) / 2)
            B[:3, :3] *= factor
        else:
            arr = np.asarray(a)
        if not np.isfinite(arr).all():
            raise ValueError(f"{p}: nonfinite image values")
        if label and (arr.min() < 0 or not np.all(arr == np.rint(arr))):
            raise ValueError(f"{p}: noninteger or negative labels")
        dest = out / (name + ".nii.gz")
        img = nib.Nifti1Image(arr, B)
        img.header.set_xyzt_units("mm")
        img.set_sform(B, code=1)
        # qform can only encode orthogonal axes; preserve exact sform if sheared.
        axes = B[:3, :3] / np.linalg.norm(B[:3, :3], axis=0)
        if np.allclose(axes.T @ axes, np.eye(3), atol=1e-6):
            img.set_qform(B, code=1)
        else:
            img.set_qform(None, code=0)
        tmp = Path(td) / "image.nii.gz"
        nib.save(img, tmp)
        check = nib.load(tmp)
        if check.shape != arr.shape or not np.allclose(check.affine, B, atol=1e-4):
            raise ValueError("NIfTI geometry verification failed")
        if dest.exists():
            old = nib.load(dest)
            if (
                old.shape != check.shape
                or not np.allclose(old.affine, check.affine, atol=1e-4)
                or not np.array_equal(np.asanyarray(old.dataobj), np.asanyarray(check.dataobj))
            ):
                raise ValueError(f"Existing output differs: {dest}")
        else:
            os.replace(tmp, dest)
        info = {
            "source": str(p),
            "output": str(dest),
            "source_shape": shape,
            "source_affine_RAS_mm": A.tolist(),
            "output_shape": arr.shape,
            "output_affine_RAS_mm": B.tolist(),
            "range": [float(arr.min()), float(arr.max())],
            "block_average_factor": factor,
            "space_units_assumed_mm": not bool(fields.get("space units")),
        }
        if label:
            info["label_ids"] = [int(i) for i in np.unique(arr)]
        report.append(info)


for n in ("b0", "dwi", "fa", "md", "ad", "rd"):
    convert(raw / f"HumanBrainstem_{n}.nhdr", n)
convert(raw / "HumanBrainstem_gre.nhdr", "GRE_0p2mm", gre=True)
labels = list((raw / "labels").glob("*.nhdr"))
if len(labels) != 1:
    raise ValueError(f"Expected exactly one detached label header; found {labels}")
convert(labels[0], "labels_native", label=True)
(out / "native_geometry.json").write_text(json.dumps(report, indent=2) + "\n")
print(
    "Prepared all seven scalar contrasts and native labels. Color FA remains in original NRRD form."
)
PY
    ;;
  view)
    args=()
    for n in b0 GRE_0p2mm dwi fa md ad rd; do
      f="$OUT/$n.nii.gz"
      [[ -s "$f" ]] || {
        echo "Missing: $f (run prepare)" >&2; exit 1
      }
      args+=("$f" -ot volume -n "Adil native | $n")
      [[ "$n" == b0 ]] || args+=(-d)
    done
    [[ -s "$OUT/labels_native.nii.gz" ]] || {
      echo 'Missing labels' >&2; exit 1
    }
    fsleyes -s default -hc "${args[@]}" "$OUT/labels_native.nii.gz" -ot label -n 'Adil | native labels (temporary LUT)' -a 55 -d
    ;;
  qc) cat "$OUT/native_geometry.json" ;;
  *)
    echo "Usage: $0 inspect | prepare | view | qc" >&2; exit 1
    ;;
esac
