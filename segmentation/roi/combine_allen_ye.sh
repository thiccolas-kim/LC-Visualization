#!/usr/bin/env bash
# Combine Allen brainstem and Ye LC masks and dilate by 2 mm.
#
# Resample the source masks on the N10 grid and save the union and expansion under atlases.
# Adding the fourth ventricle is a distinct prerequisite for clipping.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/roi/combine_allen_ye.sh
#
# Source in the original export
#     23_Create-Allen-Ye-ROI.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Combine Allen brainstem + Ye prob0 LC atlas on the N10 AHEAD grid,
# then dilate the union by 2 mm.
# All outputs are stored under atlases/.

set -euo pipefail

ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"

[[ -f "$CONTAINER" ]] || {
  echo "ERROR: Missing container: $CONTAINER" >&2
  exit 1
}

runtime="${LC_CONTAINER_RUNTIME:-$(lc_container_runtime)}"
"$runtime" exec --bind "$ROOT:$ROOT" \
  "$CONTAINER" python3 - "$ROOT" <<'PY'
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
from scipy import ndimage as ndi

# ============================================================
# 1. INPUT FILES AND OUTPUT DIRECTORIES
# ============================================================

import sys

ROOT = Path(sys.argv[1])

REF_FILE = ROOT / ("group_averages/MPM/R1map/N10/R1map_N10_mean.nii.gz")

ALLEN_FILE = ROOT / ("atlases/Allen/registered_AHEAD/Allen_brainstem_N10_grid.nii.gz")

# Explicitly select actual Ye atlas, not __MACOSX metadata.
YE_FILE = ROOT / ("atlases/Ye/raw/LCTMP_n53_5SD_prob0.nii.gz")

# All derived atlas outputs stay under atlases/
YE_OUT = ROOT / "atlases/Ye/resampled_N10"
UNION_OUT = ROOT / "atlases/Allen_Ye/resampled_N10"

DILATE_MM = 2.0

for path in (REF_FILE, ALLEN_FILE, YE_FILE):
    if not path.is_file():
        raise FileNotFoundError(f"Missing required image: {path}")

# ============================================================
# 2. LOAD REFERENCE AND ATLAS IMAGES
# ============================================================

ref = nib.load(str(REF_FILE))
allen_img = nib.load(str(ALLEN_FILE))
ye_img = nib.load(str(YE_FILE))

if len(ref.shape) != 3:
    raise ValueError("Expected a 3D N10 reference volume.")

if allen_img.shape != ref.shape or not np.allclose(allen_img.affine, ref.affine, atol=1e-3):
    raise ValueError("Allen mask must match N10 R1 exactly.")

print("\n=== Image geometries ===")

for name, img in (("N10 R1", ref), ("Allen", allen_img), ("Ye prob0", ye_img)):
    print(
        f"{name}: shape={img.shape}, "
        f"orientation={nib.aff2axcodes(img.affine)}, "
        f"voxel size={img.header.get_zooms()[:3]}"
    )

# ============================================================
# 3. PREPARE ALLEN BRAINSTEM MASK
# ============================================================

allen = np.asarray(allen_img.dataobj) > 0

if not allen.any():
    raise ValueError("Allen brainstem mask has no nonzero voxels.")

# ============================================================
# 4. PREPARE YE PROB0 LC MASK
# ============================================================

if ye_img.shape != ref.shape or not np.allclose(ye_img.affine, ref.affine, atol=1e-3):
    print("Resampling Ye to N10 voxel grid using its NIfTI affine.")
    print("NOTE: Grid resampling is NOT anatomical registration.")

    ye_img = resample_from_to(ye_img, (ref.shape, ref.affine), order=0, cval=0)

ye_data = np.asarray(ye_img.dataobj)

# Retain all nonzero probabilities: broadest LC support
ye = np.isfinite(ye_data) & (ye_data > 0)

if not ye.any():
    raise ValueError("Ye prob0 atlas has no nonzero voxels on the N10 grid.")

# ============================================================
# 5. COMBINE ALLEN + YE
# ============================================================

union = allen | ye

voxel_sizes = np.array(ref.header.get_zooms()[:3], dtype=float)

ye_vox = np.argwhere(ye)
ye_min = ye_vox.min(axis=0)
ye_max = ye_vox.max(axis=0)

world_corners = np.array(
    [
        [x, y, z]
        for x in (ye_min[0], ye_max[0])
        for y in (ye_min[1], ye_max[1])
        for z in (ye_min[2], ye_max[2])
    ]
)

ye_world = nib.affines.apply_affine(ref.affine, world_corners)

print("\n=== Mask summary ===")
print("Allen voxels:", int(allen.sum()))
print("Ye prob0 voxels:", int(ye.sum()))
print("Union voxels:", int(union.sum()))
print("Ye world bounds (mm):", ye_world.min(axis=0), "to", ye_world.max(axis=0))

# ============================================================
# 6. CHECK YE / ALLEN PROXIMITY
# ============================================================

xyz = np.argwhere(union)

pad = np.ceil(15.0 / voxel_sizes).astype(int) + 1

lo = np.maximum(xyz.min(axis=0) - pad, 0)

hi = np.minimum(xyz.max(axis=0) + pad + 1, np.asarray(ref.shape))

sl = tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))

dist = ndi.distance_transform_edt(~allen[sl], sampling=voxel_sizes)

nearest_ye_mm = float(dist[ye[sl]].min())

print("Nearest Ye-to-Allen distance (mm):", round(nearest_ye_mm, 3))

if nearest_ye_mm > 15:
    raise ValueError("Ye is >15 mm from Allen. Check atlas coordinates before combining.")

# ============================================================
# 7. DILATE COMBINED MASK BY 2 MM
# ============================================================

margin = np.ceil(DILATE_MM / voxel_sizes).astype(int) + 1

lo = np.maximum(xyz.min(axis=0) - margin, 0)

hi = np.minimum(xyz.max(axis=0) + margin + 1, np.asarray(ref.shape))

sl = tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))

r = np.ceil(DILATE_MM / voxel_sizes).astype(int)

a, b, c = np.mgrid[-r[0] : r[0] + 1, -r[1] : r[1] + 1, -r[2] : r[2] + 1]

ball = (a * voxel_sizes[0]) ** 2 + (b * voxel_sizes[1]) ** 2 + (
    c * voxel_sizes[2]
) ** 2 <= DILATE_MM**2 + 1e-6

dilated = np.zeros(ref.shape, dtype=np.uint8)

dilated[sl] = ndi.binary_dilation(union[sl], structure=ball).astype(np.uint8)

# ============================================================
# 8. SAVE ALL DERIVED ATLAS IMAGES
# ============================================================

YE_OUT.mkdir(parents=True, exist_ok=True)

UNION_OUT.mkdir(parents=True, exist_ok=True)

header = ref.header.copy()
header.set_data_dtype(np.uint8)
header["cal_min"] = 0
header["cal_max"] = 1


def save(mask, path):
    img = nib.Nifti1Image(np.asarray(mask, dtype=np.uint8), ref.affine, header.copy())

    nib.save(img, str(path))
    print("Saved:", path)


print("\n=== Saving derived atlas masks ===")

save(ye, YE_OUT / "Ye_prob0_binary_N10.nii.gz")

save(union, UNION_OUT / "Allen_Ye_union_N10.nii.gz")

save(dilated, UNION_OUT / "Allen_Ye_union_dilated_2mm_N10.nii.gz")

print("Dilated voxels:", int(dilated.sum()))

print("\nDone. Inspect alignment in FSLeyes before using the combined ROI for segmentation.")
PY
