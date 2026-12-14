#!/usr/bin/env bash
# Rebuild the cluster-2 expansion with a 15 percent target.
#
# Build archives the previous expansion. This version supplies the cluster mask used by the
# Ye union experiment.
#
# Example from the project root
#     bash segmentation/candidate_mask/expand_cluster_fifteen_percent.sh qc
#
# Source in the original export
#     62_Cluster2-Rebuild-15Percent.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Archive existing cluster-2 experiment and regenerate only its expanded mask.
# Target: 15% more voxels than the original undilated, box-clipped cluster 2.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
EXP="${LC_BROAD_BUILD_OUT:-$BASE/tissue_segmentation/N4_FCM_Allen_Ye_4V_N10}"
case "${1:-run}" in
  qc | view | memberships | compare | check) EXP="${LC_BROAD_FCM:-$EXP}" ;;
esac
OUT="$EXP/05_cluster2_LCslab"
ATL="$ROOT/atlases"
CONTAINER="$NIGHRES_CONTAINER"
die() {
  echo "ERROR: $*" >&2; exit 1
}
case "${1:-build}" in
  qc)
    cat "$OUT/manifest.json"; exit 0
    ;;
  view)
    SEGDIR="$EXP/04_segmentation/N4/4_groups/qMRI"
    MTW="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
    YE="$ATL/0_Display/full/Ye_combined.nii.gz"
    LUT="$ATL/0_Display/common_brainstem.lut"
    FINALMASK="$OUT/Cluster2_expanded15_box_mask.nii.gz"
    shopt -s nullglob
    classes=("$SEGDIR"/*_rfcm-class.nii.gz "$SEGDIR"/*_rfcm-class.nii)
    [[ ${#classes[@]} -eq 1 ]] || die "Expected exactly one FCM classification in $SEGDIR"
    CLASSIMG="${classes[0]}"
    for p in "$MTW" "$CLASSIMG" "$FINALMASK" "$YE" "$LUT"; do
      [[ -s "$p" ]] || die "Missing $p; check build and existing atlas files."
    done
    command -v "$FSLEYES_BIN" >/dev/null || die 'Activate FSL on ohio.'
    command -v fslmaths >/dev/null || die 'fslmaths not available.'
    VIEWTMP=$(mktemp -d "${TMPDIR:-/tmp}/cluster2_display.XXXXXX")
    trap 'rm -rf -- "$VIEWTMP"' EXIT
    CLUSTER2_ONLY="$VIEWTMP/cluster2_only.nii.gz"
    FSLOUTPUTTYPE=NIFTI_GZ fslmaths "$CLASSIMG" -thr 2 -uthr 2 -bin "$CLUSTER2_ONLY" -odt char
    [[ -s "$CLUSTER2_ONLY" ]] || die 'Could not extract isolated cluster 2.'
    "$FSLEYES_BIN" \
      -s default -hc -izv \
      -wl 4.086349 -38.37062 -24.5 \
      -xz 2415 -yz 2415 -zz 2415 \
      "$MTW" -ot volume -dr 750 950 -n 'N10 | MTw echo-01' \
      "$CLASSIMG" -ot label -l random -a 35 -n 'FCM | 4 clusters | qMRI' \
      "$CLUSTER2_ONLY" -ot mask -mc 0 1 1 -a 45 -n 'Cluster 2 | isolated from 4-cluster segmentation' \
      "$FINALMASK" -ot mask -mc 0 1 0 -a 55 -n 'Cluster 2 | final 15% expanded + cropped mask' \
      "$YE" -ot label -l "$LUT" -a 100 -n 'Ye | LC probability bands'
    exit 0
    ;;
  -h | --help | help)
    echo "Usage: $0 [build|qc|view]"; exit 0
    ;;
  build) ;;
  *) die 'Use build, qc or view' ;;
esac
[[ -d "$OUT" && -s "$OUT/manifest.json" ]] || die "Missing completed experiment: $OUT"
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing Singularity/Apptainer'; fi
[[ -f "$CONTAINER" ]] || die "Missing container: $CONTAINER"
LOCK="$EXP/.cluster2_LCslab.lock"
mkdir "$LOCK" || die 'Another build is active or stale lock exists.'
STAGE=''
ARCH=''
MOVED=0
cleanup() {
  local rc=$?
  if [[ "$MOVED" == 1 && ! -e "$OUT" && -d "$ARCH" ]]; then mv -T -- "$ARCH" "$OUT" || echo "Restore manually: $ARCH -> $OUT" >&2; fi
  [[ -z "$STAGE" || ! -d "$STAGE" ]] || echo "Staging directory retained: $STAGE" >&2
  rmdir "$LOCK" || true
  return "$rc"
}
trap cleanup EXIT
STAGE=$(mktemp -d "$EXP/.cluster2_15percent.XXXXXX")
mkdir -p "$EXP/archive"
ARCH="$EXP/archive/$(date -u +%Y%m%dT%H%M%SZ)_05_cluster2_LCslab_previous"
[[ ! -e "$ARCH" ]] || die "Archive already exists: $ARCH"
# Copy existing outputs, without altering the old directory or repeating N4.
cp -a --reflink=auto "$OUT/." "$STAGE/"
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$EXP" "$OUT" "$STAGE" "$ARCH" <<'PY'
import sys, json
from pathlib import Path
import numpy as np
import nibabel as nib
from scipy.ndimage import distance_transform_edt

exp, old, out, arch = map(Path, sys.argv[1:])
meta = json.loads((old / "manifest.json").read_text())
folder = exp / "04_segmentation/N4/4_groups/qMRI"
files = sorted(folder.glob("*_rfcm-class.nii.gz")) + sorted(folder.glob("*_rfcm-class.nii"))
if len(files) != 1:
    raise RuntimeError(f"Expected exactly one classification: {files}")
cls = nib.load(str(files[0]))
d = np.asanyarray(cls.dataobj)
if d.ndim != 3 or not np.all(np.isin(d, [0, 1, 2, 3, 4])):
    raise ValueError("Unexpected classification IDs")
roi = d > 0
original = d == 2


def load_mask(name):
    im = nib.load(str(old / name))
    a = np.asanyarray(im.dataobj)
    if (
        im.shape != cls.shape
        or not np.allclose(im.affine, cls.affine, rtol=0, atol=1e-3)
        or not np.all(np.isin(a, [0, 1]))
    ):
        raise ValueError(f"Invalid grid or mask: {name}")
    return a > 0


box = load_mask("box_mask.nii.gz")
clipped = load_mask("Cluster2_box_original.nii.gz")
if not np.array_equal(clipped, original & box) or not np.array_equal(
    roi, load_mask("FCM_effective_ROI.nii.gz")
):
    raise ValueError("Current classification does not reproduce original mask/ROI")
n = int(clipped.sum())
count = int(np.floor(n * 0.15 + 0.5))
if not n:
    raise ValueError("Empty original cluster mask")
for s in ("mt-on", "mt-off"):
    for suffix in ("N4", "N4_normalized_ROI", "N4_normalized_display"):
        p = old / f"LCslab_{s}_{suffix}.nii.gz"
        if not p.is_file() or not p.stat().st_size:
            raise ValueError(f"Missing processed slab: {p}")
stem = files[0].name.split("_rfcm-class.nii")[0]
mems = [
    p
    for p in (folder / (stem + "_rfcm-mem2.nii.gz"), folder / (stem + "_rfcm-mem2.nii"))
    if p.is_file()
]
if len(mems) != 1:
    raise RuntimeError("Expected one cluster-2 membership image")
m = nib.load(str(mems[0]))
mem = np.asanyarray(m.dataobj)
if (
    m.shape != cls.shape
    or not np.allclose(m.affine, cls.affine, rtol=0, atol=1e-3)
    or not np.isfinite(mem).all()
):
    raise ValueError("Invalid membership grid/data")
dist = distance_transform_edt(~original, sampling=nib.affines.voxel_sizes(cls.affine))
cand = np.flatnonzero(box & roi & ~original)
if count > len(cand):
    raise ValueError("Insufficient eligible voxels for 15% growth")
order = np.lexsort((cand, -mem.ravel()[cand], np.round(dist.ravel()[cand], 6)))
chosen = cand[order[:count]]
expanded = np.ascontiguousarray(clipped).copy()
expanded.ravel()[chosen] = True
assert expanded.sum() == n + count and np.all(expanded <= box) and np.all(expanded <= roi)
# Remove only prior expanded masks from the copied staging directory.
for p in out.glob("Cluster2_expanded*_box_mask.nii*"):
    if p.is_file():
        p.unlink()
h = cls.header.copy()
h.set_data_dtype(np.uint8)
h.set_slope_inter(None, None)
im = nib.Nifti1Image(expanded.astype(np.uint8), cls.affine, h)
im.set_sform(cls.affine, code=2)
im.set_qform(cls.affine, code=2)
nib.save(im, str(out / "Cluster2_expanded15_box_mask.nii.gz"))
previous = meta.get("percent_increase")
meta.update(
    classification=str(files[0]),
    membership=str(mems[0]),
    original_voxels=n,
    expanded_voxels=int(expanded.sum()),
    added_voxels=count,
    percent_increase=100 * count / n,
    requested_percent_increase=15.0,
    maximum_added_distance_mm=float(dist.ravel()[chosen].max()) if count else 0,
    previous_percent_increase=previous,
    previous_experiment_archive=str(arch),
    slab_processing="Reused existing LC slab files unchanged",
)
meta["mask_voxels_in_joint_slab_ROI"] = int(
    (expanded & load_mask("LCslab_effective_ROI.nii.gz")).sum()
)
(out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
print(f"Previous recorded growth: {previous}%")
print(
    f"Original: {n} voxels; added: {count}; final: {n + count}; actual growth: {100 * count / n:.4f}%"
)
PY
# Only archive after successful construction and checks.
mv -T -- "$OUT" "$ARCH"
MOVED=1
mv -T -- "$STAGE" "$OUT"
MOVED=0
printf 'Archived: %s\nActive: %s\n' "$ARCH" "$OUT"
