#!/usr/bin/env bash
# Apply the earlier IIT transform to the native probabilistic labels.
#
# Requires one complete affine-initialized experiment from register_affine_syn. The labels
# go into its atlas_labels folder.
#
# Example that writes files from the project root
#     bash atlases/bianciardi/earlier/transform_probabilities.sh 06
#
# Source in the original export
#     34_Transform-Bianciardi-IIT-Atlas.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Apply the completed register_affine_syn.sh transform, never run registration.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
OUT="${IIT_REG_OUT:-$ATL/registered_AHEAD_from_IIT}"
SIF="$NIGHRES_CONTAINER"
LABELS="$ATL/raw/1a.BrainstemNucleiAtlas_IIT/labels_probabilistic"
T1="$ATL/template/IIT/IITmean_t1_256.nii.gz"
REF="$ROOT/group_averages/MPM/R1map/N10/R1map_N10_mean.nii.gz"
AFF="$OUT/00_initial_alignment/IIT_to_AHEAD_0GenericAffine.mat"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
require() { [[ -s "$1" ]] || die "Missing/empty file: $1"; }
ids=(01_T1w_R1 02_T2w_PD 03_FA_MTsat 04_T1w_T2w 05_T1w_FA 06_multicontrast)
arg="${1:-06}"
id=''
for x in "${ids[@]}"; do if [[ "$arg" == "$x" || "$arg" == "${x:0:2}" ]]; then
  id="$x"; break
fi; done
[[ -n "$id" ]] || die 'Usage: transform_probabilities.sh [01..06]'
DEST="$OUT/$id"
RES="$DEST/atlas_labels"
[[ -f "$DEST/.complete" ]] || die "Refinement not completed: $DEST. No affine-only fallback."
require "$DEST/forward_warp.txt"
WARP=$(cat "$DEST/forward_warp.txt")
for p in "$WARP" "$AFF" "$REF" "$T1" "$SIF"; do require "$p"; done
command -v antsApplyTransforms >/dev/null || die 'Load ANTs with SCWRAP ants latest first.'
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside Apptainer.'
if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No container runtime found'; fi
shopt -s nullglob
maps=("$LABELS"/*.nii.gz)
((${#maps[@]} > 0)) || die "No original probability maps in $LABELS"
# Lock out simultaneous transform_probabilities.sh writes. A completed legacy register_affine_syn.sh atlas is safe
# to read, but refuse an incomplete untracked legacy output rather than mixing runs.
mkdir -p "$RES"
mkdir "$RES/.script34_lock" 2>/dev/null || die "Lock exists: $RES/.script34_lock (check for active job before removing)"
trap 'rmdir "$RES/.script34_lock"' EXIT
manifest="$RES/script34_transform.sha256"
current=$(sha256sum "$AFF" "$WARP" "$REF" "$T1" "${maps[@]}")
if [[ -f "$manifest" ]]; then
  [[ "$(cat "$manifest")" == "$current" ]] || die 'Inputs/transforms changed since first run; use a fresh output folder after archiving this one.'
elif [[ -d "$RES/probabilistic" ]]; then
  [[ -f "$RES/.complete" ]] || die 'Incomplete legacy atlas_labels folder. Rename/archive it before retrying.'
  echo 'Existing completed register_affine_syn.sh atlas found; rewarping from originals to establish provenance in the new run.'
  # Preserve the old completed products intact, including thresholds/QC.
  OLD="$DEST/atlas_labels_before_script34_$(date +%Y%m%d_%H%M%S)"
  [[ ! -e "$OLD" ]] || die "Archive exists: $OLD"
  mkdir "$OLD"
  for p in "$RES"/* "$RES/.complete"; do [[ -e "$p" ]] && mv "$p" "$OLD/"; done
  echo "Archived legacy atlas to $OLD"
fi
printf '%s\n' "$current" >"$manifest.tmp"
mv "$manifest.tmp" "$manifest"
mkdir -p "$RES"/{probabilistic,binary_0.25,binary_0.35,thresholded_probabilistic_0.25,thresholded_probabilistic_0.35,.done}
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
    if src.shape != (256, 256, 256) or not np.allclose(src.header.get_zooms()[:3], 1):
        raise ValueError("Unexpected IIT T1 grid")
    if ref.shape != (394, 466, 378) or not np.allclose(ref.header.get_zooms()[:3], 0.5):
        raise ValueError("Unexpected N10 R1 grid")
    for p in sys.argv[4:]:
        im = load(p)
        if not same(im, src):
            raise ValueError(f"IIT label grid mismatch: {p}")
        prob(im, p, True)
    print(f"Validated {len(sys.argv) - 4} original IIT probability maps")
elif mode == "threshold":
    ref = load(sys.argv[2])
    out = P(sys.argv[3])
    name = sys.argv[4]
    p = out / "probabilistic" / name
    im = load(p)
    if not same(im, ref):
        raise ValueError(f"Warped output grid differs from N10: {p}")
    x = prob(im, p)
    vol = abs(np.linalg.det(ref.affine[:3, :3]))
    row = [name, float(x.max()), int(np.count_nonzero(x))]
    for t in (0.25, 0.35):
        keep = x >= t
        n = int(keep.sum())
        row.extend([n, n * vol])
        save(keep, ref, out / f"binary_{t:.2f}" / name, np.uint8)
        save(
            np.where(keep, x, np.float32(0)),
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
py check "$T1" "$REF" "${maps[@]}"
echo "Applying existing $id transformation to ${#maps[@]} labels."
echo "Output: $RES"
names=()
i=0
for p in "${maps[@]}"; do
  name=$(basename "$p")
  names+=("$name")
  i=$((i + 1))
  ready=1
  for d in probabilistic binary_0.25 binary_0.35 thresholded_probabilistic_0.25 thresholded_probabilistic_0.35; do [[ -s "$RES/$d/$name" ]] || ready=0; done
  if [[ $ready == 1 && -s "$RES/.done/$name.csv" ]]; then
    echo "[$i/${#maps[@]}] Reusing $name"; continue
  fi
  rm -f "$RES/.done/$name.csv"
  echo "[$i/${#maps[@]}] Warping $name"
  tmp="$RES/probabilistic/.tmp_$name"
  antsApplyTransforms -d 3 --float 1 -i "$p" -r "$REF" -o "$tmp" -n Linear -t "$WARP" -t "$AFF"
  mv "$tmp" "$RES/probabilistic/$name"
  py threshold "$REF" "$RES" "$name"
done
py report "$RES" "${names[@]}"
touch "$RES/.complete"
echo "Completed ${#maps[@]} labels at 0.25 and 0.35: $RES"
