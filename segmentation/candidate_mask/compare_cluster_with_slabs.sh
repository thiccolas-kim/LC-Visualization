#!/usr/bin/env bash
# Compare N4 qMRI cluster 2 with the two LC slab acquisitions.
#
# Build the local expansion and slab inputs in the broad experiment. Use view with mt-on or
# mt-off to assess the overlap.
#
# Example from the project root
#     bash segmentation/candidate_mask/compare_cluster_with_slabs.sh qc
#
# Source in the original export
#     59_Cluster2-LCslab-Mask.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# N4 qMRI K=4 cluster 2; local expansion; LC slab preprocessing and display.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
EXP="${LC_BROAD_BUILD_OUT:-$BASE/tissue_segmentation/N4_FCM_Allen_Ye_4V_N10}"
case "${1:-run}" in
  qc | view | memberships | compare | check) EXP="${LC_BROAD_FCM:-$EXP}" ;;
esac
OUT="$EXP/05_cluster2_LCslab"
MTW="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
CONTAINER="$NIGHRES_CONTAINER"
MODE="${1:-build}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
usage() { echo "Usage: $0 [build|view|qc] [mt-on|mt-off]"; }
case "$MODE" in
  view)
    slab="${2:-mt-on}"
    case "$slab" in mt-on | mt-off) ;; *) die 'Choose mt-on or mt-off' ;; esac
    other=mt-off
    [[ "$slab" == mt-on ]] || other=mt-on
    for p in "$MTW" "$OUT/Cluster2_expanded05_box_mask.nii.gz" "$OUT/LCslab_${slab}_N4_normalized_display.nii.gz" "$OUT/LCslab_${other}_N4_normalized_display.nii.gz"; do [[ -s "$p" ]] || die "Missing $p; run build first."; done
    exec "$FSLEYES_BIN" -s default -hc -izv \
      -wl 0 -39.12961 -24.533225 -xz 2415 -yz 2415 -zz 2415 \
      "$MTW" -ot volume -dr 750 950 -n 'N10 | MTw' \
      "$OUT/LCslab_${other}_N4_normalized_display.nii.gz" -ot volume -cm greyscale -ll -dr 0.001 1 -cr 0.0005 1.01 -a 100 -n "LC slab | $other | N4 + normalized" -d \
      "$OUT/LCslab_${slab}_N4_normalized_display.nii.gz" -ot volume -cm greyscale -ll -dr 0.001 1 -cr 0.0005 1.01 -a 100 -n "LC slab | $slab | N4 + normalized" \
      "$OUT/Cluster2_expanded05_box_mask.nii.gz" -ot mask -mc 0 1 0 -t 0.5 1 -a 45 -n 'Cluster 2 | expanded 5% | box mask'
    ;;
  qc)
    [[ -s "$OUT/manifest.json" ]] || die 'Run build first'
    cat "$OUT/manifest.json"; exit 0
    ;;
  -h | --help | help)
    usage; exit 0
    ;;
  build) [[ $# -le 1 ]] || {
    usage; exit 2
  } ;;
  *)
    usage; exit 2
    ;;
esac
[[ ! -e "$OUT" ]] || die "Refusing to overwrite $OUT"
command -v N4BiasFieldCorrection >/dev/null || die 'Activate ANTs first (SCWRAP ants latest).'
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing Singularity/Apptainer'; fi
[[ -f "$CONTAINER" ]] || die "Missing container: $CONTAINER"
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
LOCK="$EXP/.cluster2_LCslab.lock"
mkdir "$LOCK" || die 'Another build is active or a stale lock exists.'
STAGE=$(mktemp -d "$EXP/.cluster2_LCslab.XXXXXX")
trap 'rmdir "$LOCK"; if [[ -d "$STAGE" ]]; then echo "Incomplete outputs retained at $STAGE" >&2; fi' EXIT
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS:-4}"
run_python() { "$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$BASE" "$EXP" "$STAGE" "$1"; }
# First prepare the mask and coverage images; later normalize using original FCM ROI.
run_python prepare <<'PY'
import sys, json
from pathlib import Path
import numpy as np
import nibabel as nib
from scipy.ndimage import distance_transform_edt

base, exp, out = map(Path, sys.argv[1:4])
folder = exp / "04_segmentation/N4/4_groups/qMRI"
files = sorted(folder.glob("*_rfcm-class.nii.gz")) + sorted(folder.glob("*_rfcm-class.nii"))
if len(files) != 1:
    raise RuntimeError(f"Expected exactly one K=4 qMRI classification: {files}")
cls = nib.load(str(files[0]))
d = np.asanyarray(cls.dataobj)
if d.ndim != 3 or not np.all(np.isin(d, [0, 1, 2, 3, 4])):
    raise ValueError("Unexpected classification IDs")
roi = d > 0
original = d == 2
ref = nib.load(str(base / "SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"))


def grid(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, rtol=0, atol=1e-3)


def save(arr, ref, path, dtype):
    h = ref.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(None, None)
    im = nib.Nifti1Image(arr.astype(dtype, copy=False), ref.affine, h)
    im.set_sform(ref.affine, code=2)
    im.set_qform(ref.affine, code=2)
    nib.save(im, str(path))


# Verify the existing FCM crop is an exact sub-grid of the full N10 image.
startf = nib.affines.apply_affine(np.linalg.inv(ref.affine), cls.affine[:3, 3])
start = np.rint(startf).astype(int)
stop = start + np.array(cls.shape)
a = ref.affine.copy()
a[:3, 3] = nib.affines.apply_affine(ref.affine, start)
if (
    not np.allclose(a, cls.affine, rtol=0, atol=1e-3)
    or np.any(start < 0)
    or np.any(stop > ref.shape)
):
    raise ValueError("FCM grid is not a direct N10 crop")
points = np.array(
    [
        [-5.982628, -36.65818, -24.37639],
        [5.231345, -42.29915, -24.37639],
        [-4.283541, -35.96007, -20.70196],
        [-4.283541, -42.09905, -28.36449],
    ]
)
lo = points.min(axis=0)
hi = points.max(axis=0)
# A box in world RAS coordinates, not in array axes. Select voxel centres.
if not np.allclose(cls.affine[:3, :3], np.diag(np.diag(cls.affine[:3, :3])), atol=1e-5):
    raise ValueError("Expected axis-aligned N10 crop")
axes = [cls.affine[i, i] * np.arange(cls.shape[i]) + cls.affine[i, 3] for i in range(3)]
for i, x in enumerate(axes):
    if lo[i] < x.min() - 0.251 or hi[i] > x.max() + 0.251:
        raise ValueError(
            "Requested box extends outside FCM crop; inspect geometry before proceeding"
        )
b = [(x >= l) & (x <= h) for x, l, h in zip(axes, lo, hi)]
box = b[0][:, None, None] & b[1][None, :, None] & b[2][None, None, :]
clipped = original & box
n = int(clipped.sum())
if n == 0:
    raise ValueError("No cluster-2 voxels inside requested box")
# Dilate using physical distance to the entire original cluster; clip to box.
# Exactly ~5% more voxels than the undilated clipped mask. At the final
# distance shell, favour greater original fuzzy cluster-2 membership.
spacing = nib.affines.voxel_sizes(cls.affine)
dist = distance_transform_edt(~original, sampling=spacing)
stem = files[0].name.split("_rfcm-class.nii")[0]
mems = [
    p
    for p in (folder / (stem + "_rfcm-mem2.nii.gz"), folder / (stem + "_rfcm-mem2.nii"))
    if p.is_file()
]
if len(mems) != 1:
    raise RuntimeError("Expected one cluster-2 membership image")
m = nib.load(str(mems[0]))
if not grid(m, cls):
    raise ValueError("Membership grid mismatch")
mem = np.asanyarray(m.dataobj)
if not np.isfinite(mem).all():
    raise ValueError("Nonfinite memberships")
# Restrict added voxels to the FCM effective support (do not extrapolate).
cand = np.flatnonzero(box & roi & ~original)
count = int(np.floor(n * 0.05 + 0.5))
if count > len(cand):
    raise ValueError("Insufficient eligible voxels for 5% growth")
order = np.lexsort((cand, -mem.ravel()[cand], np.round(dist.ravel()[cand], 6)))
chosen = cand[order[:count]]
expanded = np.ascontiguousarray(clipped).copy()
expanded.ravel()[chosen] = True
save(clipped, cls, out / "Cluster2_box_original.nii.gz", np.uint8)
save(expanded, cls, out / "Cluster2_expanded05_box_mask.nii.gz", np.uint8)
save(box, cls, out / "box_mask.nii.gz", np.uint8)
save(roi, cls, out / "FCM_effective_ROI.nii.gz", np.uint8)
# N4 runs on the complete native N10 slab coverage, not the tiny cluster mask.
for s in ("mt-on", "mt-off"):
    p = base / f"LCslab/N10/LCslab_{s}_N10_mean.nii.gz"
    im = nib.load(str(p))
    if not grid(im, ref):
        raise ValueError(f"{s} slab not on N10 grid; no resampling performed")
    x = im.get_fdata(dtype=np.float32)
    valid = np.isfinite(x) & (x > 0)
    if not valid.any():
        raise ValueError(f"Empty slab coverage {s}")
    x[~valid] = 0
    save(valid, im, out / f"LCslab_{s}_coverage.nii.gz", np.uint8)
    save(x, im, out / f"LCslab_{s}_N4_input.nii.gz", np.float32)
    del x, valid, im
meta = dict(
    classification=str(files[0]),
    membership=str(mems[0]),
    box_world_RAS_mm=[lo.tolist(), hi.tolist()],
    box_size_mm=(hi - lo).tolist(),
    original_voxels=n,
    expanded_voxels=int(expanded.sum()),
    added_voxels=count,
    percent_increase=100 * count / n,
    maximum_added_distance_mm=float(dist.ravel()[chosen].max()) if count else 0,
    voxel_volume_mm3=float(abs(np.linalg.det(cls.affine[:3, :3]))),
    expansion="Nearest physical distance to original cluster, restricted to original FCM ROI and box; ties favour larger cluster-2 fuzzy membership, then voxel index",
    crop_start=start.tolist(),
    crop_stop=stop.tolist(),
)
(out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
print(json.dumps(meta, indent=2))
PY
for slab in mt-on mt-off; do
  echo "N4 correcting $slab ..."
  N4BiasFieldCorrection -d 3 \
    -i "$STAGE/LCslab_${slab}_N4_input.nii.gz" \
    -x "$STAGE/LCslab_${slab}_coverage.nii.gz" \
    -s 2 -b '[60]' -c '[50x50,0.000001]' \
    -o "[$STAGE/LCslab_${slab}_N4.nii.gz,$STAGE/LCslab_${slab}_bias.nii.gz]"
done
run_python normalize <<'PY'
import sys, json
from pathlib import Path
import numpy as np
import nibabel as nib

base, exp, out = map(Path, sys.argv[1:4])
meta = json.loads((out / "manifest.json").read_text())
roiim = nib.load(str(out / "FCM_effective_ROI.nii.gz"))
roi = np.asanyarray(roiim.dataobj) > 0
sl = tuple(slice(a, b) for a, b in zip(meta["crop_start"], meta["crop_stop"]))


def save(arr, ref, path, dtype=np.float32):
    h = ref.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(None, None)
    im = nib.Nifti1Image(arr.astype(dtype, copy=False), ref.affine, h)
    im.set_sform(ref.affine, code=2)
    im.set_qform(ref.affine, code=2)
    nib.save(im, str(path))


# Joint effective ROI: original FCM support AND positive corrected/covered
# values for both slabs, analogous to the common-coverage FCM preprocessing.
valid = roi.copy()
slabs = {}
for s in ("mt-on", "mt-off"):
    im = nib.load(str(out / f"LCslab_{s}_N4.nii.gz"))
    cov = nib.load(str(out / f"LCslab_{s}_coverage.nii.gz"))
    if im.shape != cov.shape or not np.allclose(im.affine, cov.affine, atol=1e-3, rtol=0):
        raise ValueError("N4 output grid mismatch")
    x = np.asarray(im.dataobj[sl], dtype=np.float32)
    c = np.asanyarray(cov.dataobj[sl]) > 0
    valid &= c & np.isfinite(x) & (x > 0)
    slabs[s] = x
if valid.sum() < 100:
    raise ValueError("Insufficient common LC slab coverage within FCM ROI")
save(valid, roiim, out / "LCslab_effective_ROI.nii.gz", np.uint8)
meta["normalization"] = {
    "percentiles": [2, 98],
    "scale": [0.001, 1.0],
    "roi": "original FCM effective ROI intersected with both slab coverages and positive finite corrected intensities",
    "voxels": int(valid.sum()),
    "slabs": {},
}
for s, x in slabs.items():
    lo, hi = np.percentile(x[valid], [2, 98])
    if not hi > lo:
        raise ValueError(f"Degenerate intensity range {s}")

    def scale(a):
        return 0.001 + 0.999 * np.clip((a - lo) / (hi - lo), 0, 1)

    y = np.zeros(roi.shape, np.float32)
    y[valid] = scale(x[valid])
    save(y, roiim, out / f"LCslab_{s}_N4_normalized_ROI.nii.gz")
    # Full-slab display uses the very same percentile limits, but retains
    # the complete slab coverage for visual context outside the FCM ROI.
    im = nib.load(str(out / f"LCslab_{s}_N4.nii.gz"))
    a = im.get_fdata(dtype=np.float32)
    c = np.asanyarray(nib.load(str(out / f"LCslab_{s}_coverage.nii.gz")).dataobj) > 0
    c &= np.isfinite(a) & (a > 0)
    a[~c] = 0
    a[c] = scale(a[c])
    save(a, im, out / f"LCslab_{s}_N4_normalized_display.nii.gz")
    meta["normalization"]["slabs"][s] = {
        "p02": float(lo),
        "p98": float(hi),
        "display": "same ROI-derived limits applied across positive finite slab coverage",
    }
    del a, c, im
mask = np.asanyarray(nib.load(str(out / "Cluster2_expanded05_box_mask.nii.gz")).dataobj) > 0
meta["mask_voxels_in_joint_slab_ROI"] = int((mask & valid).sum())
meta["N4"] = {
    "dimension": 3,
    "shrink_factor": 2,
    "spline_distance_mm": 60,
    "iterations": [50, 50],
    "convergence": 1e-6,
    "mask": "finite positive full slab coverage",
}
(out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
print(json.dumps(meta, indent=2))
PY
# Remove only generated temporary sanitized inputs; preserve original images.
rm -- "$STAGE/LCslab_mt-on_N4_input.nii.gz" "$STAGE/LCslab_mt-off_N4_input.nii.gz"
[[ ! -e "$OUT" ]] || die "Output appeared during build: $OUT"
mv -T -- "$STAGE" "$OUT"
echo "Completed: $OUT"
