#!/usr/bin/env bash
# Build matched FCM examples for a presentation.
#
# Recover the effective normalized ROI and compare the selected channel families. Outputs go
# to presentation_comparison.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/parameter_sweep/prepare_presentation.sh
#
# Source in the original export
#     32_FCM-Presentation-Comparison.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

set -euo pipefail

export AVG="$LC_DISPLAY_ROOT/group_averages"

SIF="$NIGHRES_CONTAINER"

if command -v apptainer >/dev/null 2>&1; then
  RUNTIME=apptainer
else
  RUNTIME=singularity
fi

"$RUNTIME" exec --bind "$LC_DISPLAY_ROOT:$LC_DISPLAY_ROOT" "$SIF" python - <<'PY'
import os
from pathlib import Path

import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
import nighres

AVG = Path(os.environ["AVG"])
SEG = AVG / "tissue_segmentation"
OUT = SEG / "presentation_comparison"

OUT.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 1. Recover the existing effective segmentation ROI
# --------------------------------------------------

candidates = [
    p
    for p in SEG.rglob("N10_R1_normalized.nii.gz")
    if "R1_MTsat_PD_Allen_Ye_4V" in str(p)
    and "presentation_comparison" not in str(p)
    and (p.parent / "N10_MTsat_normalized.nii.gz").exists()
    and (p.parent / "N10_PD_normalized.nii.gz").exists()
]

if not candidates:
    raise RuntimeError("Could not locate the existing Allen_Ye_4V normalized R1/MTsat/PD inputs.")

candidates.sort(key=lambda p: ("3_groups" not in str(p), "smoothing_0.10" not in str(p), str(p)))

ref_path = candidates[0]
ref = nib.load(str(ref_path))

print("\nUsing reference:", ref_path, flush=True)

roi = np.ones(ref.shape, dtype=bool)

for contrast in ["R1", "MTsat", "PD"]:
    img = nib.load(str(ref_path.parent / f"N10_{contrast}_normalized.nii.gz"))

    if img.shape != ref.shape or not np.allclose(img.affine, ref.affine):
        raise RuntimeError("Existing normalized grids differ.")

    data = img.get_fdata()
    roi &= np.isfinite(data) & (data > 0)

print("Original effective ROI:", roi.sum(), "voxels", flush=True)

# --------------------------------------------------
# 2. Locate the five input contrasts
# --------------------------------------------------

paths = {
    "R1": AVG / "MPM/R1map/N10/R1map_N10_mean.nii.gz",
    "R2star": AVG / "MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz",
    "MTsat": AVG / "MPM/MTsat/N10/MTsat_N10_mean.nii.gz",
    "PD": AVG / "MPM/PDmap/N10/PDmap_N10_mean.nii.gz",
    "MTw": AVG / "SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz",
}

raw = {}

for name, path in paths.items():
    if not path.exists():
        raise FileNotFoundError(path)

    img = nib.load(str(path))

    # Verify that the grids differ only by cropping.
    transform = np.linalg.inv(img.affine) @ ref.affine

    if not (
        np.allclose(transform[:3, :3], np.eye(3), atol=1e-4)
        and np.allclose(transform[:3, 3], np.round(transform[:3, 3]), atol=1e-4)
    ):
        raise RuntimeError(f"{name} is not voxel-aligned with the ROI grid.")

    cropped = resample_from_to(img, (ref.shape, ref.affine), order=0)

    raw[name] = cropped.get_fdata(dtype=np.float32)

# Common valid coverage for ALL experiments.
for data in raw.values():
    roi &= np.isfinite(data) & (data != 0)

if not roi.any():
    raise RuntimeError("The common ROI is empty.")

print("Common effective ROI:", roi.sum(), "voxels", flush=True)

# --------------------------------------------------
# 3. Normalize all contrasts identically
# --------------------------------------------------

INPUTS = OUT / "normalized_inputs"
INPUTS.mkdir(exist_ok=True)

normalized = {}

for name, data in raw.items():
    low, high = np.percentile(data[roi], [2, 98])

    if high <= low:
        raise RuntimeError(f"Invalid intensity range: {name}")

    norm = np.zeros(ref.shape, dtype=np.float32)

    norm[roi] = 0.05 + 0.95 * np.clip((data[roi] - low) / (high - low), 0.0, 1.0)

    path = INPUTS / f"N10_{name}_normalized.nii.gz"

    nib.save(nib.Nifti1Image(norm, ref.affine), str(path))

    normalized[name] = str(path)

    print(f"{name}: P2={low:.4f}, P98={high:.4f}", flush=True)

nib.save(
    nib.Nifti1Image(roi.astype(np.uint8), ref.affine), str(INPUTS / "N10_common_ROI_mask.nii.gz")
)

# --------------------------------------------------
# 4. Define contrast combinations
# --------------------------------------------------

experiments = {
    "N10_R1_R2star_MTsat_PD_Allen_Ye_4V": ["R1", "R2star", "MTsat", "PD"],
    "N10_R1_MTsat_PD_Allen_Ye_4V": ["R1", "MTsat", "PD"],
    "N10_R1_MTsat_MTw_Allen_Ye_4V": ["R1", "MTsat", "MTw"],
}

# --------------------------------------------------
# 5. Run three- and four-cluster FCM
# --------------------------------------------------

for k in [3, 4]:
    for experiment, contrasts in experiments.items():
        out_dir = OUT / f"{k}_groups" / "smoothing_0.10" / experiment

        out_dir.mkdir(parents=True, exist_ok=True)

        print("\n" + "=" * 70, flush=True)
        print("Clusters:", k, flush=True)
        print("Contrasts:", " + ".join(contrasts), flush=True)
        print("Output:", out_dir, flush=True)
        print("=" * 70, flush=True)

        result = nighres.segmentation.fuzzy_cmeans_multi(
            images=[normalized[c] for c in contrasts],
            clusters=k,
            max_iterations=50,
            max_difference=0.01,
            smoothing=0.10,
            fuzziness=2.0,
            mask_zero=True,
            map_intensity=False,
            save_data=True,
            overwrite=True,
            output_dir=str(out_dir),
            file_name=f"{experiment}_fcm",
        )

        print(result, flush=True)

print("\nAll six FCM experiments completed.", flush=True)
PY
