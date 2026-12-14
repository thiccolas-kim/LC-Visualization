#!/usr/bin/env bash
# Clip the pre-existing Allen, Ye and fourth-ventricle union to the original FCM box.
#
# Supply the 4V union, its 2 mm expansion and the original N10 ROI. The optional --cleanup
# removes obsolete intermediate files. Leave it off during review.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/roi/clip_roi_with_ventricle.sh
#
# Source in the original export
#     24_Clip-Allen-Ye-4V-ROI.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac
lc_find_broad_experiment || exit 1

# Create a box-clipped Allen + Ye LC + fourth-ventricle ROI on the N10 AHEAD grid.
# The box matches the world-coordinate limits of the ORIGINAL FCM experiment.
# Optional --cleanup removes obsolete Allen downloads / superseded intermediate masks.
# It NEVER deletes the retained individual Allen brainstem or fourth-ventricle masks,
# raw Ye atlas, final union with fourth ventricle, or any segmentation results.
set -euo pipefail

ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"

case "${1:-}" in
  "") ;;
  --cleanup) ;;
  *)
    echo "Usage: $0 [--cleanup]" >&2; exit 2
    ;;
esac
[[ -f "$CONTAINER" ]] || {
  echo "Container missing: $CONTAINER" >&2; exit 1
}

runtime="${LC_CONTAINER_RUNTIME:-$(lc_container_runtime)}"
"$runtime" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 - "$ROOT" "$LC_TEST_ROI" <<'PY'
from pathlib import Path
import json
import numpy as np
import nibabel as nib

import sys
import os

root = Path(sys.argv[1])
ref_file = root / "group_averages/MPM/R1map/N10/R1map_N10_mean.nii.gz"
old_roi_file = Path(sys.argv[2])
allen_dir = root / "atlases/Allen/registered_AHEAD"
combined_dir = root / "atlases/Allen_Ye/resampled_N10"

allen_file = allen_dir / "Allen_brainstem_N10_grid.nii.gz"
fourth_file = allen_dir / "Allen_fourth_ventricle_N10.nii.gz"
union_file = combined_dir / "Allen_Ye_4V_union_N10.nii.gz"
dilated_file = combined_dir / "Allen_Ye_4V_union_dilated_2mm_N10.nii.gz"

paths = [ref_file, old_roi_file, allen_file, fourth_file, union_file, dilated_file]
for p in paths:
    if not p.is_file():
        raise FileNotFoundError(f"Required file missing: {p}")

ref = nib.load(str(ref_file))
old = nib.load(str(old_roi_file))
allen = nib.load(str(allen_file))
fourth = nib.load(str(fourth_file))
union = nib.load(str(union_file))
dilated = nib.load(str(dilated_file))
if len(ref.shape) != 3 or len(old.shape) != 3:
    raise ValueError("Expected three-dimensional NIfTI volumes")
for name, img in [("Allen", allen), ("4V", fourth), ("4V union", union), ("2mm union", dilated)]:
    if img.shape != ref.shape or not np.allclose(img.affine, ref.affine, atol=1e-3):
        raise ValueError(f"{name} is not on the exact N10 grid; stopping before changes")

# Reuse the original FCM ROI's *crop location*; do not inherit its MRI-intensity
# validity exclusions, as those might incorrectly remove some CSF voxels.
start_float = nib.affines.apply_affine(np.linalg.inv(ref.affine), old.affine[:3, 3])
start = np.rint(start_float).astype(int)
if not np.allclose(start, start_float, atol=1e-3):
    raise ValueError("Original FCM ROI does not start on an N10 voxel")
stop = start + np.asarray(old.shape, dtype=int)
if np.any(start < 0) or np.any(stop > np.asarray(ref.shape)):
    raise ValueError("Original ROI crop extends outside N10 grid")
expected_affine = ref.affine.copy()
expected_affine[:3, 3] = nib.affines.apply_affine(ref.affine, start)
if not np.allclose(old.affine, expected_affine, atol=1e-3):
    raise ValueError("Original ROI crop affine does not match N10 grid")
sl = tuple(slice(int(a), int(b)) for a, b in zip(start, stop))

# The EXACT world-space limits used in the original 4-channel segmentation.
bounds_mm = [(-18.0, 18.0), (-60.0, -17.0), (-50.0, 5.0)]
vox = np.indices(old.shape, dtype=np.float32)
box = np.ones(old.shape, dtype=bool)
for axis, (low, high) in enumerate(bounds_mm):
    world = (
        old.affine[axis, 0] * vox[0]
        + old.affine[axis, 1] * vox[1]
        + old.affine[axis, 2] * vox[2]
        + old.affine[axis, 3]
    )
    box &= (world >= low) & (world <= high)

original_valid = np.asanyarray(old.dataobj) > 0
if np.any(original_valid & ~box):
    raise ValueError("Original ROI contains voxels outside the expected cube")

# Read only the small original crop from each source mask.
allen_crop = (np.asanyarray(allen.dataobj[sl]) > 0) & box
fourth_crop = (np.asanyarray(fourth.dataobj[sl]) > 0) & box
union_crop = (np.asanyarray(union.dataobj[sl]) > 0) & box
final_crop = (np.asanyarray(dilated.dataobj[sl]) > 0) & box

if not np.any(allen_crop):
    raise ValueError("Box does not overlap Allen brainstem")
if not np.any(fourth_crop):
    raise ValueError("Box does not overlap fourth ventricle: change bounds only after QC")
if not np.any(final_crop):
    raise ValueError("Box does not overlap new combined ROI")
if np.any(union_crop & ~final_crop):
    raise ValueError("Some undilated union voxels are missing from the dilated ROI")


# Make new full-size N10 images so they overlay directly with qMRI averages.
def save_crop(crop, path):
    full = np.zeros(ref.shape, dtype=np.uint8)
    full[sl] = np.asarray(crop, dtype=np.uint8)
    hdr = ref.header.copy()
    hdr.set_data_dtype(np.uint8)
    hdr["cal_min"] = 0
    hdr["cal_max"] = 1
    nib.save(nib.Nifti1Image(full, ref.affine, hdr), str(path))
    print(f"Saved: {path}  ({int(crop.sum()):,} voxels)")
    del full


save_crop(allen_crop, allen_dir / "Allen_brainstem_boxclipped_N10.nii.gz")
save_crop(fourth_crop, allen_dir / "Allen_fourth_ventricle_boxclipped_N10.nii.gz")
save_crop(box, combined_dir / "Original_FCM_box_N10.nii.gz")
save_crop(union_crop, combined_dir / "Allen_Ye_4V_union_boxclipped_N10.nii.gz")
final_file = combined_dir / "Allen_Ye_4V_union_dilated_2mm_boxclipped_N10.nii.gz"
save_crop(final_crop, final_file)

# Reopen and verify final saved image before any optional cleanup.
check = nib.load(str(final_file))
if check.shape != ref.shape or not np.allclose(check.affine, ref.affine):
    raise RuntimeError("Saved mask geometry verification failed")
if np.count_nonzero(np.asanyarray(check.dataobj[sl])) != int(final_crop.sum()):
    raise RuntimeError("Saved mask count verification failed")

info = {
    "reference": str(ref_file),
    "original_fcm_roi": str(old_roi_file),
    "source_undilated_union": str(union_file),
    "source_2mm_dilated_union": str(dilated_file),
    "original_box_bounds_mm": dict(zip(["x", "y", "z"], bounds_mm)),
    "box_voxels": int(box.sum()),
    "original_valid_fcm_voxels": int(original_valid.sum()),
    "allen_box_voxels": int(allen_crop.sum()),
    "fourth_ventricle_box_voxels": int(fourth_crop.sum()),
    "final_boxclipped_roi_voxels": int(final_crop.sum()),
    "final_mask": str(final_file),
    "note": "Cube clipping performed AFTER the 2 mm union dilation; N10 grid. Not a new anatomical registration.",
}
with (combined_dir / "Allen_Ye_4V_boxclipped_provenance.json").open("w") as f:
    json.dump(info, f, indent=2)

print("\nBox bounds (mm): X -18..18, Y -60..-17, Z -50..5")
print("Original FCM valid voxel count:", int(original_valid.sum()))
print("4V voxels retained in box:", int(fourth_crop.sum()))
print("Final clipped ROI voxels:", int(final_crop.sum()))
print("Final output:", final_file)
print(
    "IMPORTANT: the cube may truncate parts of the fourth ventricle. Inspect before segmentation."
)
PY

if [[ "${1:-}" == "--cleanup" ]]; then
  echo
  echo "=== Cleaning up superseded Allen files (only allow-listed paths) ==="
  # Keep the working 0.5mm Allen brainstem and 4V source masks, new union,
  # undilated/dilated-with-4V reference maps, and all new box-clipped masks.
  for f in \
    "$ROOT/atlases/Allen/registered_AHEAD/Allen_brainstem_native.nii.gz" \
    "$ROOT/atlases/Allen_Ye/resampled_N10/Allen_Ye_union_N10.nii.gz" \
    "$ROOT/atlases/Allen_Ye/resampled_N10/Allen_Ye_union_dilated_2mm_N10.nii.gz"; do
    if [[ -f "$f" ]]; then
      printf 'Deleting: %s\n' "$f"
      rm -- "$f"
    fi
  done
  # The downloaded CoBrALab clone, raw Allen annotation and CSV were placed
  # together in this one specific directory by our earlier download script.
  source_dir="$ROOT/atlases/Allen/classifier"
  if [[ -d "$source_dir" && ! -L "$source_dir" ]]; then
    printf 'Deleting downloaded Allen source folder: %s\n' "$source_dir"
    rm -r -- "$source_dir"
  fi
  echo "Cleanup finished. Retained Allen brainstem/4V source masks and final ROI."
else
  echo
  echo "No files deleted yet. Once the new ROI looks correct in FSLeyes, run:"
  echo "  $0 --cleanup"
fi
