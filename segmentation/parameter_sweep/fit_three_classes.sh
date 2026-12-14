#!/usr/bin/env bash
# Fit the three-class R1, MTsat and PD baseline.
#
# Use the box-clipped ROI and N10 means. Save the effective mask and normalized inputs for
# comparisons. Organize the baseline into 3_groups before the sweep.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/parameter_sweep/fit_three_classes.sh
#
# Source in the original export
#     25_FCM-R1-MTsat-PD-Allen-Ye-4V.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Three-channel FCM using the Allen + Ye + fourth-ventricle ROI.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"

runtime="${LC_CONTAINER_RUNTIME:-$(lc_container_runtime)}"
"$runtime" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 - "$ROOT" <<'PY'
import os
from pathlib import Path
import numpy as np
import nibabel as nib
import nighres

import sys

ROOT = Path(sys.argv[1])
BASE = ROOT / "group_averages"
OUT = BASE / "tissue_segmentation/N10_R1_MTsat_PD_Allen_Ye_4V"
MASK = ROOT / "atlases/Allen_Ye/resampled_N10/Allen_Ye_4V_union_dilated_2mm_boxclipped_N10.nii.gz"
FOURTH = ROOT / "atlases/Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz"
files = {
    "R1": BASE / "MPM/R1map/N10/R1map_N10_mean.nii.gz",
    "MTsat": BASE / "MPM/MTsat/N10/MTsat_N10_mean.nii.gz",
    "PD": BASE / "MPM/PDmap/N10/PDmap_N10_mean.nii.gz",
}

# 1. Verify the images and mask share the same grid.
imgs = {name: nib.load(str(path)) for name, path in files.items()}
ref = imgs["R1"]
mask_img = nib.load(str(MASK))


def check_grid(img, name):
    if img.shape != ref.shape or not np.allclose(img.affine, ref.affine, rtol=0, atol=1e-3):
        raise ValueError(f"{name} does not match N10 R1 grid")


if len(ref.shape) != 3:
    raise ValueError("Expected 3D images")
for name, img in imgs.items():
    check_grid(img, name)
check_grid(mask_img, "Anatomical ROI")

# 2. Crop to the anatomical ROI bounding box, with a one-voxel margin.
mask_full = np.asanyarray(mask_img.dataobj) > 0
if not mask_full.any():
    raise ValueError("Anatomical ROI is empty")
coords = np.where(mask_full)
start = np.maximum(np.array([v.min() for v in coords]) - 1, 0)
stop = np.minimum(np.array([v.max() for v in coords]) + 2, np.array(ref.shape))
sl = tuple(slice(int(a), int(b)) for a, b in zip(start, stop))
mask = mask_full[sl].copy()
del mask_full, coords
crop_affine = ref.affine.copy()
crop_affine[:3, 3] = nib.affines.apply_affine(ref.affine, start)

# 3. Apply the same finite/nonzero input rule as the earlier FCM runs.
raw = {name: np.asarray(img.dataobj[sl], dtype=np.float32) for name, img in imgs.items()}
valid = mask.copy()
for name, data in raw.items():
    usable = np.isfinite(data) & (data != 0)
    print(f"{name}: excluded within anatomical ROI = {np.count_nonzero(mask & ~usable)}")
    valid &= usable
print("Cropped shape:", mask.shape)
print("Anatomical ROI voxels:", int(mask.sum()))
print("Common valid voxels:", int(valid.sum()))
if valid.sum() < 1000:
    raise ValueError("Insufficient valid voxels")

# Report whether the atlas-defined fourth ventricle survives data masking.
if FOURTH.is_file():
    fourth_img = nib.load(str(FOURTH))
    check_grid(fourth_img, "Fourth ventricle")
    fourth = np.asanyarray(fourth_img.dataobj[sl]) > 0
    total = int(np.count_nonzero(fourth & mask))
    kept = int(np.count_nonzero(fourth & valid))
    print(f"Fourth ventricle voxels retained: {kept}/{total}")
    if kept == 0:
        raise ValueError(
            "No fourth-ventricle voxels retained. Check data coverage and zero-value masking."
        )
else:
    print("WARNING: Fourth-ventricle component missing; cannot report retention separately.")

# 4. Save the effective ROI and normalize each input within it.
OUT.mkdir(parents=True, exist_ok=True)
nib.save(nib.Nifti1Image(valid.astype(np.uint8), crop_affine), str(OUT / "N10_ROI_mask.nii.gz"))
prepared = []
for name, data in raw.items():
    p2, p98 = np.percentile(data[valid], [2, 98])
    if not p98 > p2:
        raise ValueError(f"{name}: invalid normalization range")
    scaled = np.zeros(mask.shape, dtype=np.float32)
    scaled[valid] = 0.05 + 0.95 * np.clip((data[valid] - p2) / (p98 - p2), 0, 1)
    path = OUT / f"N10_{name}_normalized.nii.gz"
    nib.save(nib.Nifti1Image(scaled, crop_affine), str(path))
    prepared.append(str(path))
    print(f"{name}: p2={p2:.6g}, p98={p98:.6g}")

# 5. Run Pilou's multi-channel FCM. R1 remains the first channel.
result = nighres.segmentation.fuzzy_cmeans_multi(
    images=prepared,
    clusters=3,
    max_iterations=50,
    max_difference=0.01,
    smoothing=0.1,
    fuzziness=2.0,
    mask_zero=True,
    map_intensity=False,
    save_data=True,
    overwrite=True,
    output_dir=str(OUT),
    file_name="N10_R1_MTsat_PD_Allen_Ye_4V_fcm.nii.gz",
)
print("\nSegmentation completed:")
print(result)
print("Output directory:", OUT)
PY
