#!/usr/bin/env bash
# Combine the 15 percent cluster expansion with Ye expanded by 20 percent.
#
# Preserve the component masks and compare them to the union. This union defines a candidate
# ROI for further clustering.
#
# Example from the project root
#     bash segmentation/candidate_mask/union_with_expanded_ye.sh qc
#
# Source in the original export
#     63_Cluster2-Ye20-Union.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Preserve current 15%-expanded cluster 2; expand Ye prob0 by 20% and union.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
EXP="${LC_BROAD_BUILD_OUT:-$BASE/tissue_segmentation/N4_FCM_Allen_Ye_4V_N10}"
case "${1:-run}" in
  qc | view | memberships | compare | check) EXP="${LC_BROAD_FCM:-$EXP}" ;;
esac
MASKDIR="$EXP/05_cluster2_LCslab"
OUT="$EXP/06_cluster2_Ye20_union"
SEGDIR="$EXP/04_segmentation/N4/4_groups/qMRI"
MTW="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
GM="$MASKDIR/Cluster2_expanded15_box_mask.nii.gz"
YE0="${YE_PROB0_MASK:-$ATL/Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz}"
YE="$ATL/0_Display/full/Ye_combined.nii.gz"
LUT="$ATL/0_Display/common_brainstem.lut"
CONTAINER="$NIGHRES_CONTAINER"
FSLEYES="$FSLEYES_BIN"
die() {
  echo "ERROR: $*" >&2; exit 1
}
usage() { echo "Usage: $0 [build|qc|view [all|union|expanded|previous]]"; }
case "${1:-build}" in
  -h | --help | help)
    usage; exit 0
    ;;
  qc)
    [[ -s "$OUT/manifest.json" ]] || die 'Run build first.'
    cat "$OUT/manifest.json"; exit 0
    ;;
  view)
    mode="${2:-all}"
    case "$mode" in all | union | expanded | previous) ;; *)
      usage; exit 2
      ;;
    esac
    [[ $# -le 2 ]] || {
      usage; exit 2
    }
    shopt -s nullglob
    classes=("$SEGDIR"/*_rfcm-class.nii.gz "$SEGDIR"/*_rfcm-class.nii)
    [[ ${#classes[@]} -eq 1 ]] || die "Expected exactly one classification in $SEGDIR"
    CLASSIMG="${classes[0]}"
    ISO="$OUT/Cluster2_isolated.nii.gz"
    EXPANDED="$OUT/Ye_prob0_expanded20_mask.nii.gz"
    UNION="$OUT/Cluster2_expanded15_plus_Ye_expanded20_mask.nii.gz"
    for p in "$MTW" "$CLASSIMG" "$ISO" "$GM" "$YE" "$LUT" "$EXPANDED" "$UNION"; do
      [[ -s "$p" ]] || die "Missing $p; check build and existing files."
    done
    command -v "$FSLEYES" >/dev/null || die 'Activate FSL on ohio.'
    old=()
    newye=(-d)
    newunion=(-d)
    case "$mode" in
      all) newye=() ;;
      previous) ;;
      expanded)
        old=(-d)
        newye=()
        ;;
      union)
        old=(-d)
        newunion=()
        ;;
    esac
    exec "$FSLEYES" -s default -hc -izv \
      -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415 \
      "$MTW" -ot volume -dr 750 950 -n 'N10 | MTw echo-01' \
      "$CLASSIMG" -ot label -l random -a 35 -n 'FCM | 4 clusters | qMRI' "${old[@]}" \
      "$ISO" -ot mask -mc 0 1 1 -t 0.5 1 -a 45 -n 'Cluster 2 | isolated from 4-cluster segmentation' "${old[@]}" \
      "$GM" -ot mask -mc 0 1 0 -t 0.5 1 -a 55 -n 'Cluster 2 | final 15% expanded + cropped mask' "${old[@]}" \
      "$EXPANDED" -ot mask -mc 1 0.5 0 -t 0.5 1 -a 55 -n 'Ye | >0% expanded 20%' "${newye[@]}" \
      "$UNION" -ot mask -mc 0.75 0.25 1 -t 0.5 1 -a 55 -n 'Combined mask | Cluster 2 + expanded Ye' "${newunion[@]}" \
      "$YE" -ot label -l "$LUT" -a 100 -n 'Ye | LC probability bands'
    ;;
  build) [[ $# -le 1 ]] || {
    usage; exit 2
  } ;;
  *)
    usage; exit 2
    ;;
esac
[[ ! -e "$OUT" ]] || die "Refusing to overwrite $OUT"
for p in "$MTW" "$GM" "$YE0" "$MASKDIR/manifest.json" "$MASKDIR/Cluster2_box_original.nii.gz" "$MASKDIR/box_mask.nii.gz"; do
  [[ -s "$p" ]] || die "Missing $p"
done
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
if command -v singularity >/dev/null; then
  RUNTIME=singularity
elif command -v apptainer >/dev/null; then
  RUNTIME=apptainer
else die 'Missing Singularity/Apptainer'; fi
[[ -f "$CONTAINER" ]] || die "Missing container: $CONTAINER"
LOCK="$EXP/.cluster2_Ye20_union.lock"
mkdir "$LOCK" || die "Active build or stale lock: $LOCK"
STAGE=''
cleanup() {
  [[ -z "$STAGE" || ! -d "$STAGE" ]] || echo "Incomplete outputs retained at $STAGE" >&2
  rmdir "$LOCK" || true
}
trap cleanup EXIT
STAGE=$(mktemp -d "$EXP/.cluster2_Ye20_union.XXXXXX")
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$MTW" "$GM" "$YE0" "$SEGDIR" "$MASKDIR" "$STAGE" <<'PY'
import sys, json, hashlib
from pathlib import Path
import numpy as np
import nibabel as nib
from scipy.ndimage import distance_transform_edt, convolve

mtw, gm_path, ye_path, segdir, maskdir, out = map(Path, sys.argv[1:])
ref = nib.load(str(mtw))
if len(ref.shape) != 3:
    raise ValueError("N10 MTw must be 3D")
shape = np.asarray(ref.shape, dtype=int)
spacing = nib.affines.voxel_sizes(ref.affine)
if not np.allclose(spacing, 0.5, atol=1e-3, rtol=0):
    raise ValueError(f"Unexpected N10 spacing: {spacing}")
if not np.allclose(ref.affine[:3, :3], np.diag(np.diag(ref.affine[:3, :3])), atol=1e-5):
    raise ValueError("Expected axis-aligned N10 reference")


def same_grid(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-3, rtol=0)


def grid_start(im):
    if len(im.shape) != 3:
        raise ValueError("Expected 3D image")
    startf = nib.affines.apply_affine(np.linalg.inv(ref.affine), im.affine[:3, 3])
    start = np.rint(startf).astype(int)
    expected = ref.affine.copy()
    expected[:3, 3] = nib.affines.apply_affine(ref.affine, start)
    if (
        not np.allclose(startf, start, rtol=0, atol=1e-3)
        or not np.allclose(expected, im.affine, rtol=0, atol=1e-3)
        or np.any(start < 0)
        or np.any(start + im.shape > shape)
    ):
        raise ValueError("Input is not on the N10 grid or an exact sub-grid; refusing to resample")
    return start


def load_binary(path):
    im = nib.load(str(path))
    start = grid_start(im)
    a = np.asanyarray(im.dataobj)
    if not np.all((a == 0) | (a == 1)):
        raise ValueError(f"Expected binary values 0/1: {path}")
    a = a != 0
    if not a.any():
        raise ValueError(f"Empty mask: {path}")
    return im, start, a


def bounds(a, start):
    # Bounding box without building a huge list of voxel coordinates.
    locs = [np.flatnonzero(a.any(axis=tuple(j for j in range(3) if j != i))) for i in range(3)]
    return start + np.array([v[0] for v in locs]), start + np.array([v[-1] + 1 for v in locs])


def embed(a, start, lo, hi):
    dest = np.zeros(tuple(hi - lo), bool)
    a0 = np.maximum(start, lo)
    a1 = np.minimum(start + np.array(a.shape), hi)
    if np.all(a1 > a0):
        sl0 = tuple(slice(int(x), int(y)) for x, y in zip(a0 - start, a1 - start))
        sl1 = tuple(slice(int(x), int(y)) for x, y in zip(a0 - lo, a1 - lo))
        dest[sl1] = a[sl0]
    return dest


def save(a, aff, header, path):
    h = header.copy()
    h.set_data_dtype(np.uint8)
    h.set_slope_inter(None, None)
    im = nib.Nifti1Image(a.astype(np.uint8, copy=False), aff, h)
    im.set_qform(aff, code=2)
    im.set_sform(aff, code=2)
    nib.save(im, str(path))


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


files = sorted(segdir.glob("*_rfcm-class.nii.gz")) + sorted(segdir.glob("*_rfcm-class.nii"))
if len(files) != 1:
    raise RuntimeError(f"Expected exactly one qMRI K=4 classification: {files}")
cls = nib.load(str(files[0]))
grid_start(cls)
d = np.asanyarray(cls.dataobj)
if not np.all(np.isin(d, [0, 1, 2, 3, 4])):
    raise ValueError("Unexpected class IDs")
gmi, gs, gm = load_binary(gm_path)
yim, ys, ye = load_binary(ye_path)
if not same_grid(gmi, cls):
    raise ValueError("Current 15% mask and classification grids differ")
bi, _, box = load_binary(maskdir / "box_mask.nii.gz")
oi, _, original = load_binary(maskdir / "Cluster2_box_original.nii.gz")
if not same_grid(bi, cls) or not same_grid(oi, cls):
    raise ValueError("Original mask or box grid mismatch")
if (
    not np.array_equal(original, (d == 2) & box)
    or np.any(original & ~gm)
    or np.any(gm & ~box)
    or np.any(gm & (d == 0))
):
    raise ValueError("Current gray-matter mask does not match the previous source/box/ROI")
ngm = int(gm.sum())
n0 = int(original.sum())
expected = n0 + int(np.floor(n0 * 0.15 + 0.5))
if ngm != expected:
    raise ValueError(f"Expected current 15% mask to have {expected} voxels; got {ngm}")
meta0 = json.loads((maskdir / "manifest.json").read_text())
if meta0.get("expanded_voxels") != ngm:
    raise ValueError("Current mask and manifest disagree")
ny = int(ye.sum())
add = int(np.floor(0.20 * ny + 0.5))
if add < 1:
    raise ValueError("Ye atlas too small for 20% expansion")
glo, ghi = bounds(gm, gs)
ylo, yhi = bounds(ye, ys)
# Working crop contains both masks with enough padding to include the nearest
# added voxels. Increase padding if the expansion could touch an artificial edge.
pad = 8
while True:
    lo = np.maximum(0, np.minimum(glo, ylo) - pad)
    hi = np.minimum(shape, np.maximum(ghi, yhi) + pad)
    yc = embed(ye, ys, lo, hi)
    gc = embed(gm, gs, lo, hi)
    if int(yc.sum()) != ny or int(gc.sum()) != ngm:
        raise ValueError("Working crop lost source voxels")
    dist = distance_transform_edt(~yc, sampling=spacing)
    if add > dist.size - ny:
        raise ValueError("Too few eligible voxels in working crop")
    cand = np.flatnonzero(~yc)
    dd = dist.ravel()[cand]
    radius = float(np.partition(dd, add - 1)[add - 1])
    # No point outside this crop may be closer than the furthest selected voxel.
    margins = []
    for i in range(3):
        if lo[i] > 0:
            margins.append((ylo[i] - lo[i] + 1) * spacing[i])
        if hi[i] < shape[i]:
            margins.append((hi[i] - yhi[i] + 1) * spacing[i])
    if not margins or radius < min(margins) - 1e-6:
        break
    pad *= 2
# Nearest physical distance; ties prefer more original voxels in the 3x3x3
# neighbourhood; remaining ties resolved by flat voxel index for reproducibility.
near = convolve(yc.astype(np.int16), np.ones((3, 3, 3), np.int16), mode="constant", cval=0)
order = np.lexsort((cand, -near.ravel()[cand], np.round(dd, 6)))
chosen = cand[order[:add]]
expanded = np.ascontiguousarray(yc).copy()
expanded.ravel()[chosen] = True
union = gc | expanded
if int(expanded.sum()) != ny + add or np.any(yc & ~expanded) or np.any(gc & ~union):
    raise AssertionError("Expansion/union failed")
if int(union.sum()) != ngm + ny + add - int((gc & expanded).sum()):
    raise AssertionError("Union count mismatch")
# No restriction by old gray-matter box or FCM ROI: retain the entire Ye atlas.
# Cropped outputs keep exact N10 physical coordinates, with no interpolation.
aff = ref.affine.copy()
aff[:3, 3] = nib.affines.apply_affine(ref.affine, lo)
save(d == 2, cls.affine, cls.header, out / "Cluster2_isolated.nii.gz")
save(yc, aff, ref.header, out / "Ye_prob0_original_mask.nii.gz")
save(expanded, aff, ref.header, out / "Ye_prob0_expanded20_mask.nii.gz")
save(union, aff, ref.header, out / "Cluster2_expanded15_plus_Ye_expanded20_mask.nii.gz")
voxel_mm3 = float(abs(np.linalg.det(ref.affine[:3, :3])))
meta = {
    "source_classification": str(files[0]),
    "gray_matter_mask": str(gm_path),
    "ye_prob0_mask": str(ye_path),
    "source_sha256": {str(p): sha(p) for p in (files[0], gm_path, ye_path)},
    "gray_matter_expansion_percent_actual": 100 * (ngm - n0) / n0,
    "gray_matter_voxels": ngm,
    "ye_original_voxels": ny,
    "ye_requested_expansion_percent": 20.0,
    "ye_added_voxels": add,
    "ye_expanded_voxels": int(expanded.sum()),
    "ye_actual_expansion_percent": 100 * add / ny,
    "ye_max_added_distance_mm": float(dist.ravel()[chosen].max()),
    "ye_gray_matter_overlap_voxels": int((gc & expanded).sum()),
    "union_added_beyond_gray_matter_voxels": int((expanded & ~gc).sum()),
    "union_voxels": int(union.sum()),
    "union_volume_mm3": int(union.sum()) * voxel_mm3,
    "voxel_volume_mm3": voxel_mm3,
    "crop_start_N10": lo.tolist(),
    "crop_stop_N10_exclusive": hi.tolist(),
    "output_shape": list(union.shape),
    "expansion_method": "20% volume increase, nearest voxel centres by physical Euclidean distance; ties prefer greater source-neighbour count then flat index",
    "union_method": "binary OR; no clipping of Ye to original gray-matter box or FCM ROI; exact N10 subgrid, no resampling",
    "gray_matter_mask_unchanged": True,
}
(out / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
print(json.dumps(meta, indent=2))
PY
[[ ! -e "$OUT" ]] || die "Output appeared during build: $OUT"
mv -T -- "$STAGE" "$OUT"
STAGE=''
printf 'Completed: %s\n' "$OUT"
