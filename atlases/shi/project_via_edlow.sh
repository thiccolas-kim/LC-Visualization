#!/usr/bin/env bash
# Transfer Shi probability maps through the selected Edlow fit.
#
# Check the original template match first. Build uses the Edlow 03 chain and saves
# registered_AHEAD_from_Edlow03. QC reads the projection results.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/shi/project_via_edlow.sh check
#
# Source in the original export
#     53_Shi-Project-Edlow03.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Reuse selected Edlow 03 transform for Shi, after exact source-template QC.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases"
SHI="$ATL/Shi"
E="$ATL/Edlow"
AVG="$ROOT/group_averages"
REG="${EDLOW_REG_OUT:-$E/registered_AHEAD_from_2009c}"
WORK="$REG/03_brainstem_SyN"
EXP="$WORK/03_T1w_PDw"
PREP="$WORK/00_preparation"
FINAL="$EXP/atlas_final_5"
OUT="$SHI/registered_AHEAD_from_Edlow03"
CROP="$PREP/R1_raw.nii.gz"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
LUT="$ATL/0_Display/common_brainstem.lut"
SIF="$NIGHRES_CONTAINER"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
get_runtime() {
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside container'
  need "$SIF"
  if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No container runtime'; fi
}
py() { "$RT" exec --bind "$ROOT:$ROOT" "$SIF" python3 -u "$@"; }
chain() {
  [[ -f "$EXP/.complete" && -f "$FINAL/.complete" ]] || die 'Missing completed Edlow 03 or final atlas'
  for p in "$PREP/transform_hashes.sha256" "$EXP/forward_transforms.txt" "$EXP/forward_transforms_original_Edlow.txt" "$FINAL/forward_transforms.txt" "$FINAL/inputs.sha256" "$EXP/qc.json" "$CROP" "$R1" "$LUT"; do need "$p"; done
  sha256sum -c "$PREP/transform_hashes.sha256"
  cmp -s "$FINAL/forward_transforms.txt" "$EXP/forward_transforms_original_Edlow.txt" || die 'Edlow final atlas chain differs from selected experiment'
  mapfile -t CHAIN <"$FINAL/forward_transforms.txt"
  mapfile -t LOCAL <"$EXP/forward_transforms.txt"
  ((${#CHAIN[@]} == 5 && ${#LOCAL[@]} == 4)) || die 'Unexpected chain length'
  [[ "${CHAIN[0]}" == "$EXP/syn_0Warp.nii.gz" ]] || die 'Expected selected forward warp'
  [[ "${CHAIN[1]}" == "$REG/02_brainstem_linear/multi/02_similarity/local_0GenericAffine.mat" && "${CHAIN[2]}" == "$REG/02_brainstem_linear/multi/01_rigid/local_0GenericAffine.mat" && "${CHAIN[3]}" == "$REG/01_global_rigid/2009c_to_AHEAD_0GenericAffine.mat" ]] || die 'Unexpected linear chain'
  [[ "${CHAIN[4]}" == "$E/template/MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_from-MNI152NLin6Asym_mode-image_xfm.h5" ]] || die 'Unexpected inter-template transform'
  ARGS=()
  for i in "${!CHAIN[@]}"; do
    p="${CHAIN[i]}"
    need "$p"
    if ((i < 4)); then [[ "$p" == "${LOCAL[i]}" ]] || die 'Local chain mismatch'; fi
    ARGS+=(-t "$p")
  done
  # Check selected warp and every dependency against the final Edlow projection's recorded hashes.
  for p in "${CHAIN[@]}" "$CROP" "$R1"; do
    line=$(grep -F "  $p" "$FINAL/inputs.sha256" | awk -v p="$p" 'substr($0,67)==p')
    [[ -n "$line" ]] || die "Missing recorded checksum: $p"
    printf '%s\n' "$line" | sha256sum -c -
  done
}
preflight() {
  get_runtime
  chain
  py - "$SHI" "$E" "$R1" "$CROP" "$EXP/qc.json" "$LUT" <<'PY'
import sys, json
from pathlib import Path
import nibabel as nib
import numpy as np

shi, e, ref, crop, qc, lut = map(Path, sys.argv[1:])


def load(p):
    im = nib.load(str(p))
    q, qc = im.get_qform(coded=True)
    s, sc = im.get_sform(coded=True)
    if (
        len(im.shape) != 3
        or not (qc or sc)
        or not np.isfinite(im.affine).all()
        or (qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0))
    ):
        raise ValueError(f"Bad geometry {p}")
    return im


s = load(shi / "template/Shi-raw-template.nii.gz")
e = load(e / "template/Edlow-raw-template.nii.gz")
if s.shape != e.shape or not np.allclose(s.affine, e.affine, atol=1e-5, rtol=0):
    raise ValueError("Source template grid mismatch")
a = np.asarray(s.dataobj, dtype=np.float64)
b = np.asarray(e.dataobj, dtype=np.float64)
if not np.isfinite(a).all() or not np.isfinite(b).all():
    raise ValueError("Nonfinite templates")
print("Maximum absolute template difference:", np.max(np.abs(a - b)))
if not np.array_equal(a, b):
    raise ValueError("Templates are not voxel-identical; review before reuse")
print("PASS: source templates exactly equal in scaled voxel intensities and matching affines")
del a, b
maps = sorted((shi / "raw").glob("*_Atlas.nii.gz"))
expected = {
    "CSTL",
    "CSTR",
    "FPTL",
    "FPTR",
    "ICPMCL",
    "ICPMCR",
    "ICPVCL",
    "ICPVCR",
    "LLL",
    "LLR",
    "MCP",
    "MLL",
    "MLR",
    "POTPTL",
    "POTPTR",
    "SCPCRL",
    "SCPCRR",
    "SCPCTL",
    "SCPCTR",
    "SCPSCL",
    "SCPSCR",
    "STTL",
    "STTR",
}
if {
    p.name.removesuffix("_Atlas.nii.gz") if hasattr(str, "removesuffix") else p.name[:-13]
    for p in maps
} != expected:
    raise ValueError("Expected exact 23 tract names")
for p in maps:
    im = load(p)
    a = np.asarray(im.dataobj, dtype=np.float32)
    if im.shape != s.shape or not np.allclose(im.affine, s.affine, atol=1e-4, rtol=0):
        raise ValueError(f"Native tract grid mismatch {p}")
    if not np.isfinite(a).all() or a.min() < -1e-5 or a.max() > 1.00001 or a.max() <= 0:
        raise ValueError(f"Bad probability range {p}")
    print(p.name, float(a.min()), float(a.max()))
f, c = load(ref), load(crop)
m = np.linalg.inv(f.affine) @ c.affine
start = np.rint(m[:3, 3]).astype(int)
if (
    not np.allclose(nib.affines.voxel_sizes(f.affine), 0.5, atol=1e-4, rtol=0)
    or not np.allclose(m[:3, :3], np.eye(3), atol=1e-4, rtol=0)
    or not np.allclose(m[:3, 3], start, atol=1e-4, rtol=0)
    or np.any(start < 0)
    or np.any(start + np.array(c.shape) > f.shape)
):
    raise ValueError("Crop not exact N10 subgrid")
if json.loads(qc.read_text())["jacobian_nonpositive_voxels"] > 0:
    raise ValueError("Nonpositive Jacobian in selected registration metric mask")
rows = {}
for line in lut.read_text().splitlines():
    p = line.split(maxsplit=4)
    if not p or p[0].startswith("#"):
        continue
    i = int(p[0])
    rgb = tuple(map(float, p[1:4]))
    if i in rows or not all(0 <= v <= 1 for v in rgb):
        raise ValueError(f"Invalid shared LUT row {line}")
    rows[i] = (rgb, p[4])
for g, i in {"LL": 16, "SCPCR": 17, "SCPCT": 18, "SCPSC": 19, "ML": 20}.items():
    if i not in rows or i == 0:
        raise ValueError(f"Missing historical label {g} ID {i}")
    print("Historical color:", g, i, rows[i])
print("PASS: 23 native maps, crop grid, selected warp QC and historical LUT IDs")
PY
}
case "${1:-help}" in
  check) preflight ;;
  build)
    [[ ! -e "$OUT" ]] || die "Already exists: $OUT (no overwrite)"
    command -v antsApplyTransforms >/dev/null || die 'Load ANTs first'
    preflight
    mkdir "$SHI/.edlow03_projection.lock" || die 'Build lock exists'
    trap 'rmdir "$SHI/.edlow03_projection.lock"' EXIT
    STAGE=$(mktemp -d "$SHI/.edlow03_build.XXXXXXXX")
    trap 'rmdir "$SHI/.edlow03_projection.lock"; [[ ! -d "$STAGE" ]] || echo "Unpromoted build retained: $STAGE" >&2' EXIT
    mkdir -p "$STAGE/probabilistic_crop" "$STAGE/probabilistic" "$STAGE/binary_0.25" "$STAGE/binary_0.35"
    printf '%s\n' "${CHAIN[@]}" >"$STAGE/forward_transforms.txt"
    sha256sum "${CHAIN[@]}" "$CROP" "$R1" "$LUT" "$SHI/template/Shi-raw-template.nii.gz" "$E/template/Edlow-raw-template.nii.gz" "$SHI/raw/"*_Atlas.nii.gz >"$STAGE/inputs.sha256"
    cp "$LUT" "$STAGE/common_brainstem_source.lut"
    for p in "$SHI/raw/"*_Atlas.nii.gz; do
      roi=$(basename "$p" _Atlas.nii.gz)
      echo "Projecting $roi"
      antsApplyTransforms -d 3 --float 1 -i "$p" -r "$CROP" -n Linear "${ARGS[@]}" -o "$STAGE/probabilistic_crop/${roi}_AHEAD.nii.gz"
    done
    py - "$STAGE" "$SHI" "$R1" "$CROP" <<'PY'
import csv, sys
from pathlib import Path
import numpy as np
import nibabel as nib

out, shi, ref, crop = map(Path, sys.argv[1:])
f = nib.load(str(ref))
c = nib.load(str(crop))
m = np.linalg.inv(f.affine) @ c.affine
start = np.rint(m[:3, 3]).astype(int)
stop = start + np.array(c.shape)
sl = tuple(slice(a, b) for a, b in zip(start, stop))
if (
    not np.allclose(m[:3, :3], np.eye(3), atol=1e-4, rtol=0)
    or not np.allclose(m[:3, 3], start, atol=1e-4, rtol=0)
    or np.any(start < 0)
    or np.any(stop > f.shape)
):
    raise ValueError("Invalid crop")


def save(a, p, dtype):
    full = np.zeros(f.shape, dtype=dtype)
    full[sl] = a
    im = nib.Nifti1Image(full, f.affine)
    im.set_qform(f.affine, code=1)
    im.set_sform(f.affine, code=1)
    nib.save(im, str(p))


edge = np.zeros(c.shape, bool)
for axis in range(3):
    for side in (slice(0, 4), slice(-4, None)):
        sel = [slice(None)] * 3
        sel[axis] = side
        edge[tuple(sel)] = True
with (out / "tract_qc.csv").open("w", newline="") as h:
    w = csv.writer(h)
    w.writerow(
        [
            "tract",
            "native_max",
            "projected_max",
            "voxels_0.25",
            "voxels_0.35",
            "mm3_0.35",
            "edge_voxels_0.25",
            "edge_voxels_0.35",
        ]
    )
    for p in sorted((out / "probabilistic_crop").glob("*_AHEAD.nii.gz")):
        roi = p.name[:-13]
        im = nib.load(str(p))
        a = np.asarray(im.dataobj, dtype=np.float32)
        if (
            im.shape != c.shape
            or not np.allclose(im.affine, c.affine, atol=1e-4, rtol=0)
            or not np.isfinite(a).all()
            or a.min() < -1e-5
            or a.max() > 1.00001
        ):
            raise ValueError(f"Bad projection {p}")
        a = np.clip(a, 0, 1)
        native = np.asarray(
            nib.load(str(shi / "raw" / f"{roi}_Atlas.nii.gz")).dataobj, dtype=np.float32
        )
        n = []
        edges = []
        save(a, out / "probabilistic" / p.name, np.float32)
        for t in (0.25, 0.35):
            b = a >= t
            n.append(int(b.sum()))
            edges.append(int((b & edge).sum()))
            save(b, out / f"binary_{t:.2f}" / p.name, np.uint8)
        w.writerow([roi, float(native.max()), float(a.max()), *n, n[1] * 0.125, *edges])
        print(roi, "voxels", n, "near edge", edges)
        if not n[0] or edges[0]:
            print("WARNING: empty threshold or possible crop truncation:", roi)
(out / "README.txt").write_text(
    "Shi projected with Edlow 03 chain from inferred MNI6 via MNI2009c to AHEAD, one Linear interpolation per original probability map onto selected warp crop. Full N10 grid outputs are zero outside the crop (not validated coverage). All 23 tract maps retained. compile_tracts.sh builds the display separately using historical LL/SCPCR/SCPCT/SCPSC/ML IDs 16–20. Thresholds >=0.25 and >=0.35 are display/ROI choices. No anatomical validation implied.\n"
)
PY
    sha256sum -c "$STAGE/inputs.sha256"
    (cd "$STAGE" && sha256sum probabilistic_crop/*.nii.gz common_brainstem_source.lut >projection_outputs.sha256)
    touch "$STAGE/.complete"
    mv -T "$STAGE" "$OUT"
    echo "Built $OUT"
    ;;
  qc)
    [[ -f "$OUT/.complete" ]] || die 'Run build first'
    cat "$OUT/tract_qc.csv"
    ;;
  *) echo "Usage: $0 check | build | qc" ;;
esac
