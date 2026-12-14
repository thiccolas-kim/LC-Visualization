#!/usr/bin/env bash
# Project LC, IC and SN for comparison across IIT fits.
#
# Choose a completed SyN fit from 05, 06 or 08. This writes comparison maps used by
# view_nuclei. The selected five-structure output has a separate builder.
#
# Example that writes files from the project root
#     bash atlases/bianciardi/comparisons/project_nuclei.sh 05
#
# Source in the original export
#     45_Project-Bianciardi-LC-IC-SN-Comparison.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Project LC, inferior colliculus and substantia nigra using completed rectangular-mask SyN experiments.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
OUT="${IIT_REG_OUT:-$ATL/registered_AHEAD_from_IIT}"
SIF="$NIGHRES_CONTAINER"
LABELS="$ATL/raw/1a.BrainstemNucleiAtlas_IIT/labels_probabilistic"
T1="$ATL/template/IIT/IITmean_t1_256.nii.gz"
REF="$ROOT/group_averages/MPM/R1map/N10/R1map_N10_mean.nii.gz"
CROP="$OUT/03_brainstem_SyN/00_preparation/R1_raw.nii.gz"
case "${1:-all}" in
  05 | 06 | 08) selected=("$1") ;;
  all) selected=(05 06 08) ;;
  *)
    echo "Usage: $0 [all|05|06|08]" >&2; exit 1
    ;;
esac
[[ $# -le 1 ]] || exit 1
# One independent subshell per experiment, so locks are always released.
project_one() { (
  case "$1" in
    05) DEST="$OUT/03_brainstem_SyN/05_T1w_T2w" ;;
    06) DEST="$OUT/03_brainstem_SyN/06_T2w_FA" ;;
    08) DEST="$OUT/03_brainstem_SyN/08_intermediate" ;;
  esac
  RES="$DEST/atlas_QC_LC_IC_SN"
  export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
  die() {
    echo "ERROR: $*" >&2; exit 1
  }
  require() { [[ -s "$1" ]] || die "Missing/empty file: $1"; }
  [[ -f "$DEST/.complete" ]] || die "Experiment not complete: $DEST"
  require "$DEST/forward_transforms.txt"
  require "$DEST/qc.json"
  require "$CROP"
  mapfile -t CHAIN <"$DEST/forward_transforms.txt"
  ((${#CHAIN[@]} >= 2)) || die 'Expected SyN warp followed by linear transforms'
  [[ "${CHAIN[0]}" == "$DEST/"*Warp.nii.gz && "${CHAIN[0]}" != *InverseWarp.nii.gz ]] || die 'Unexpected forward warp path'
  for t in "${CHAIN[@]:1}"; do [[ "$t" == *.mat ]] || die "Expected linear matrix: $t"; done
  ARGS=()
  for t in "${CHAIN[@]}"; do
    require "$t"
    ARGS+=(-t "$t")
  done
  for p in "$REF" "$T1" "$SIF" "$DEST/T1w_aligned.nii.gz"; do require "$p"; done
  command -v antsApplyTransforms >/dev/null || die 'Load ANTs with SCWRAP ants latest first.'
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside Apptainer.'
  if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No container runtime found'; fi
  shopt -s nullglob
  maps=()
  for n in LC_l LC_r IC_l IC_r SN_l SN_r; do
    require "$LABELS/$n.nii.gz"
    maps+=("$LABELS/$n.nii.gz")
  done
  # Lock out simultaneous project_nuclei.sh writes. A completed legacy previous atlas is safe
  # to read, but refuse an incomplete untracked legacy output rather than mixing runs.
  mkdir -p "$RES"
  mkdir "$RES/.script45_lock" 2>/dev/null || die "Lock exists: $RES/.script45_lock (check for active job before removing)"
  trap 'rmdir "$RES/.script45_lock"' EXIT
  manifest="$RES/script45_transform.sha256"
  current=$(sha256sum "$DEST/forward_transforms.txt" "${CHAIN[@]}" "$CROP" "$REF" "$T1" "${maps[@]}")
  if [[ -f "$manifest" ]]; then
    [[ "$(cat "$manifest")" == "$current" ]] || die 'Inputs/transforms changed since first run; use a fresh output folder after archiving this one.'
  elif [[ -d "$RES/probabilistic" ]]; then
    die 'Untracked atlas_labels output exists. Archive the folder before using this script.'
  fi
  printf '%s\n' "$current" >"$manifest.tmp"
  mv "$manifest.tmp" "$manifest"
  mkdir -p "$RES"/{probabilistic,binary_0.25,binary_0.35,thresholded_probabilistic_0.25,thresholded_probabilistic_0.35,probabilistic_crop,.done}
  py() { "$RT" exec --bind "$ROOT:$ROOT" --bind "$OUT:$OUT" "$SIF" python3 -u - "$@" <<'PY'
import sys, pathlib, csv, os
import numpy as np
import nibabel as nib

P = pathlib.Path
mode = sys.argv[1]


def load(p):
    im = nib.load(str(p))
    if len(im.shape) != 3:
        raise ValueError(f"Not 3D: {p}")
    q, qc = im.get_qform(coded=True)
    s, sc = im.get_sform(coded=True)
    if qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0):
        raise ValueError(f"qform/sform disagree: {p}")
    if not np.isfinite(im.affine).all() or abs(np.linalg.det(im.affine[:3, :3])) < 1e-8:
        raise ValueError(f"Invalid affine: {p}")
    return im


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-4, rtol=0)


def crop_slices(ref, crop):
    m = np.linalg.inv(ref.affine) @ crop.affine
    if not np.allclose(m[:3, :3], np.eye(3), atol=1e-4, rtol=0):
        raise ValueError("Crop orientation/spacing mismatch")
    start = np.rint(m[:3, 3]).astype(int)
    stop = start + np.array(crop.shape)
    if (
        not np.allclose(start, m[:3, 3], atol=1e-4, rtol=0)
        or np.any(start < 0)
        or np.any(stop > ref.shape)
    ):
        raise ValueError("Crop is not an exact subgrid of N10")
    return tuple(slice(a, b) for a, b in zip(start, stop))


def prob(im, p, nonempty=False):
    x = im.get_fdata(dtype=np.float32)
    if (
        not np.isfinite(x).all()
        or x.min() < -1e-5
        or x.max() > 1.0001
        or (nonempty and x.max() <= 0)
    ):
        raise ValueError(f"Expected probability map in [0,1]: {p}; range {x.min()}..{x.max()}")
    return np.clip(x, 0, 1, out=x)


def save(x, ref, p, dtype):
    h = ref.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(1, 0)
    im = nib.Nifti1Image(np.asarray(x, dtype=dtype), ref.affine, h)
    im.set_qform(ref.affine, code=1)
    im.set_sform(ref.affine, code=1)
    tmp = p.with_name(".tmp_" + p.name)
    nib.save(im, str(tmp))
    os.replace(tmp, p)


if mode == "check":
    src = load(sys.argv[2])
    ref = load(sys.argv[3])
    crop = load(sys.argv[4])
    crop_slices(ref, crop)
    warp = nib.load(sys.argv[5])
    aligned = load(sys.argv[6])
    if (
        warp.shape[:3] != crop.shape
        or not np.allclose(warp.affine, crop.affine, atol=1e-4, rtol=0)
        or not same(aligned, crop)
    ):
        raise ValueError("Warp/aligned image does not match saved crop")
    import json

    q = json.loads(P(sys.argv[7]).read_text())
    print(
        "Registration QC:",
        q["jacobian_nonpositive_voxels"],
        "nonpositive Jacobian voxels in metric mask",
    )
    if q["jacobian_nonpositive_voxels"]:
        print("WARNING: nonpositive Jacobians; treat atlas as preliminary")
    if src.shape != (256, 256, 256) or not np.allclose(src.header.get_zooms()[:3], 1):
        raise ValueError("Unexpected IIT T1 grid")
    if ref.shape != (394, 466, 378) or not np.allclose(ref.header.get_zooms()[:3], 0.5):
        raise ValueError("Unexpected N10 R1 grid")
    for p in sys.argv[8:]:
        im = load(p)
        if not same(im, src):
            raise ValueError(f"IIT label grid mismatch: {p}")
        prob(im, p, True)
    print(f"Validated {len(sys.argv) - 8} original IIT probability maps")
elif mode == "threshold":
    ref = load(sys.argv[2])
    out = P(sys.argv[3])
    name = sys.argv[4]
    crop = load(sys.argv[5])
    p = P(sys.argv[6])
    im = load(p)
    if not same(im, crop):
        raise ValueError(f"Warped output grid differs from crop: {p}")
    x = prob(im, p)
    vol = abs(np.linalg.det(ref.affine[:3, :3]))
    sl = crop_slices(ref, crop)
    # Check the outer 2 mm of the crop for support: boundary contact flags potential truncation.
    edge = np.zeros(crop.shape, bool)
    for axis in range(3):
        a = [slice(None)] * 3
        a[axis] = slice(0, 4)
        edge[tuple(a)] = True
        a[axis] = slice(-4, None)
        edge[tuple(a)] = True
    edge_max = float(x[edge].max())
    edge_n = int(np.count_nonzero((x >= 0.25) & edge))
    if edge_max > 0:
        print(
            f"WARNING: {name} has probability support within 2 mm of crop boundary (max {edge_max:.4f}); inspect possible truncation"
        )
    if x.max() == 0:
        print(f"WARNING: {name} has no projected support; check crop and transform")
    row = [name, float(x.max()), int(np.count_nonzero(x)), edge_max, edge_n]

    def embed(y, dtype):
        full = np.zeros(ref.shape, dtype=dtype)
        full[sl] = y
        return full

    save(x, crop, out / "probabilistic_crop" / name, np.float32)
    save(embed(x, np.float32), ref, out / "probabilistic" / name, np.float32)
    for t in (0.25, 0.35):
        keep = x >= t
        n = int(keep.sum())
        row.extend([n, n * vol])
        save(embed(keep, np.uint8), ref, out / f"binary_{t:.2f}" / name, np.uint8)
        save(
            embed(np.where(keep, x, np.float32(0)), np.float32),
            ref,
            out / f"thresholded_probabilistic_{t:.2f}" / name,
            np.float32,
        )
        if n == 0:
            print(f"WARNING: {name} empty at threshold {t:.2f}")
    with (out / ".done" / f"{name}.csv.tmp").open("w") as f:
        csv.writer(f).writerow(row)
    os.replace(out / ".done" / f"{name}.csv.tmp", out / ".done" / f"{name}.csv")
elif mode == "report":
    out = P(sys.argv[2])
    names = sys.argv[3:]
    with (out / "label_qc.csv.tmp").open("w") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "label",
                "max_probability",
                "nonzero_voxels",
                "crop_edge_max_probability",
                "crop_edge_voxels_ge_0.25",
                "voxels_ge_0.25",
                "volume_ge_0.25_mm3",
                "voxels_ge_0.35",
                "volume_ge_0.35_mm3",
            ]
        )
        for name in names:
            with (out / ".done" / f"{name}.csv").open() as g:
                w.writerows(csv.reader(g))
    os.replace(out / "label_qc.csv.tmp", out / "label_qc.csv")
PY
  }
  py check "$T1" "$REF" "$CROP" "${CHAIN[0]}" "$DEST/T1w_aligned.nii.gz" "$DEST/qc.json" "${maps[@]}"
  echo "Applying existing rectangular-mask experiment $1 transformation to ${#maps[@]} labels."
  echo "Output: $RES"
  names=()
  i=0
  for p in "${maps[@]}"; do
    name=$(basename "$p")
    names+=("$name")
    i=$((i + 1))
    ready=1
    for d in probabilistic probabilistic_crop binary_0.25 binary_0.35 thresholded_probabilistic_0.25 thresholded_probabilistic_0.35; do [[ -s "$RES/$d/$name" ]] || ready=0; done
    if [[ $ready == 1 && -s "$RES/.done/$name.csv" ]]; then
      echo "[$i/${#maps[@]}] Reusing $name"; continue
    fi
    rm -f "$RES/.done/$name.csv"
    echo "[$i/${#maps[@]}] Warping $name"
    tmp="$RES/.tmp_crop_$name"
    antsApplyTransforms -d 3 --float 1 -i "$p" -r "$CROP" -o "$tmp" -n Linear "${ARGS[@]}"
    py threshold "$REF" "$RES" "$name" "$CROP" "$tmp"
    rm -f "$tmp"
  done
  py report "$RES" "${names[@]}"
  touch "$RES/.complete"
  echo "Completed ${#maps[@]} labels at 0.25 and 0.35: $RES"

); }
for id in "${selected[@]}"; do project_one "$id"; done
