#!/usr/bin/env bash
# Compare four classes on the original three-class inputs.
#
# Read the baseline ROI and normalized R1, MTsat and PD images. Preserve the four-class
# tables and maps for the smoothing comparison.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/parameter_sweep/fit_four_classes.sh
#
# Source in the original export
#     28_FCM-R1-MTsat-PD-4Groups.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Four-cluster comparison: exact inputs and effective ROI from experiment 25.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"
if [[ $# -ne 0 ]]; then
  echo "Usage: $0" >&2; exit 2
fi
if [[ -n "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]]; then
  echo 'Exit the container first; this script launches Nighres itself.' >&2; exit 1
fi
if command -v singularity >/dev/null 2>&1; then
  RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then
  RUNTIME=apptainer
else
  echo 'Singularity/Apptainer not found. Run from the normal ohio shell.' >&2; exit 1
fi
[[ -f "$CONTAINER" ]] || {
  echo "Missing container: $CONTAINER" >&2; exit 1
}
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" <<'PY'
from pathlib import Path
import sys
import json
import shutil
import hashlib
import numpy as np
import nibabel as nib
import nighres

ROOT = Path(sys.argv[1])
SEG = ROOT / "group_averages/tissue_segmentation"
TAG = "N10_R1_MTsat_PD_Allen_Ye_4V"
BASELINE = SEG / "3_groups" / TAG
OUT = SEG / "4_groups" / TAG
CHANNELS = ("R1", "MTsat", "PD")
STEM = TAG + "_fcm"
MASK_NAME = "N10_ROI_mask.nii.gz"
NAMES = [MASK_NAME] + [f"N10_{name}_normalized.nii.gz" for name in CHANNELS]
SETTINGS = dict(
    clusters=4,
    max_iterations=50,
    max_difference=0.01,
    smoothing=0.1,
    fuzziness=2.0,
    mask_zero=True,
    map_intensity=False,
    save_data=True,
    overwrite=True,
)

# Require the completed three-cluster baseline, rather than rebuilding inputs.
for name in (
    NAMES + [STEM + "_rfcm-class.nii.gz"] + [f"{STEM}_rfcm-mem{i}.nii.gz" for i in range(1, 4)]
):
    if not (BASELINE / name).is_file():
        raise FileNotFoundError(
            f"Missing baseline file: {BASELINE / name}. Run group_by_class_count.sh and check experiment 25."
        )
if not callable(getattr(nighres.segmentation, "fuzzy_cmeans_multi", None)):
    raise RuntimeError("This container does not contain multi-channel FCM.")
mask_img = nib.load(str(BASELINE / MASK_NAME))
mask_data = np.asanyarray(mask_img.dataobj)
if len(mask_img.shape) != 3 or not np.all(np.isin(mask_data, [0, 1])):
    raise ValueError("Baseline ROI must be a 3D binary mask.")
valid = mask_data > 0
if valid.sum() < 1000:
    raise ValueError("Insufficient valid voxels in baseline ROI.")
for name in CHANNELS:
    img = nib.load(str(BASELINE / f"N10_{name}_normalized.nii.gz"))
    if img.shape != mask_img.shape or not np.allclose(
        img.affine, mask_img.affine, rtol=0, atol=1e-3
    ):
        raise ValueError(f"{name}: baseline grid differs from ROI.")
    data = np.asanyarray(img.dataobj)
    if not np.all(np.isfinite(data)) or np.any(data[~valid] != 0) or np.any(data[valid] <= 0):
        raise ValueError(f"{name}: normalized input does not match baseline ROI.")
    print(f"{name}: grid and valid mask OK, range {data[valid].min():.6g}–{data[valid].max():.6g}")

# Copy exact normalized volumes and mask, leaving the baseline untouched.
OUT.mkdir(parents=True, exist_ok=True)
checksums = {}
for name in NAMES:
    shutil.copy2(BASELINE / name, OUT / name)
    checksums[name] = hashlib.sha256((OUT / name).read_bytes()).hexdigest()
prepared = [str(OUT / f"N10_{name}_normalized.nii.gz") for name in CHANNELS]
print(f"Effective ROI: {valid.sum():,} voxels; crop shape: {valid.shape}")
print("Running R1 + MTsat + PD with four clusters...")
result = nighres.segmentation.fuzzy_cmeans_multi(
    images=prepared, output_dir=str(OUT), file_name=STEM + ".nii.gz", **SETTINGS
)

# Confirm that all four membership files and the hard classification exist.
for suffix in ["class"] + [f"mem{i}" for i in range(1, 5)]:
    path = OUT / f"{STEM}_rfcm-{suffix}.nii.gz"
    if not path.is_file():
        raise RuntimeError(f"Expected FCM output missing: {path}")
meta = dict(
    channels=list(CHANNELS),
    baseline=str(BASELINE),
    normalized_inputs=prepared,
    effective_roi=str(OUT / MASK_NAME),
    input_sha256=checksums,
    valid_voxels=int(valid.sum()),
    normalization="Exact copied normalized input volumes from experiment 25; no recalculation",
    settings=SETTINGS,
    outputs=result,
)
(OUT / "experiment.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
print("\nSegmentation completed:")
print(result)
print("Output directory:", OUT)
PY
