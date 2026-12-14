#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# N10 N4 BIAS FIELD CORRECTION + MULTICHANNEL FCM
# ============================================================

ROOT="/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni"

AVG="$ROOT/group_averages"

SIF="/data/u_kimn_software/Nighres/nighres_devel_multi.sif"

ROI="$ROOT/atlases/Allen_Ye/resampled_N10/Allen_Ye_4V_union_dilated_2mm_boxclipped_N10.nii.gz"

OUT="$AVG/tissue_segmentation/N4_FCM_Allen_Ye_4V_N10"

mkdir -p \
    "$OUT/00_inputs" \
    "$OUT/01_N4_corrected" \
    "$OUT/02_bias_fields" \
    "$OUT/03_normalized/raw" \
    "$OUT/03_normalized/N4" \
    "$OUT/04_segmentation" \
    "$OUT/05_QC"

export ROOT AVG ROI OUT

# ============================================================
# CONTAINER
# ============================================================

if command -v apptainer >/dev/null 2>&1; then
    RUNTIME="apptainer"
else
    RUNTIME="singularity"
fi

run_container() {
    "$RUNTIME" exec --bind /data:/data "$SIF" "$@"
}

# Find ANTs N4 on host or inside container

if command -v N4BiasFieldCorrection >/dev/null 2>&1; then
    N4_MODE="host"
elif run_container sh -c \
    'command -v N4BiasFieldCorrection' >/dev/null 2>&1; then
    N4_MODE="container"
else
    echo "ERROR: N4BiasFieldCorrection not found."
    echo "Load the ANTs environment before running."
    exit 1
fi

run_n4() {
    if [[ "$N4_MODE" == "host" ]]; then
        N4BiasFieldCorrection "$@"
    else
        run_container N4BiasFieldCorrection "$@"
    fi
}

export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=8

echo "N4 execution mode: $N4_MODE"

# ============================================================
# STEP 1: PREPARE INPUT IMAGES AND VALID-COVERAGE MASKS
# ============================================================

run_container python - <<'PY'

import os
from pathlib import Path
import numpy as np
import nibabel as nib

avg = Path(os.environ["AVG"])
out = Path(os.environ["OUT"])
roi = Path(os.environ["ROI"])

inputs = {
    "R1": avg / "MPM/R1map/N10/R1map_N10_mean.nii.gz",
    "R2star": avg / "MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz",
    "MTsat": avg / "MPM/MTsat/N10/MTsat_N10_mean.nii.gz",
    "PD": avg / "MPM/PDmap/N10/PDmap_N10_mean.nii.gz",
    "MTw": avg / "SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz",
    "PDw": avg / "SRC/PDw/N10/PDw_echo-01_N10_mean.nii.gz",
    "T1w": avg / "SRC/T1w/N10/T1w_echo-01_N10_mean.nii.gz",
}

assert roi.exists(), f"Missing original ROI: {roi}"

for name, path in inputs.items():
    assert path.exists(), f"Missing input: {path}"

print("\n===== PREPARING INPUTS =====")

for name, path in inputs.items():

    img = nib.load(str(path))
    data = img.get_fdata(dtype=np.float32)

    # N4 requires positive intensities.
    # Zero background and invalid voxels are excluded.
    valid = np.isfinite(data) & (data > 0)

    if not np.any(valid):
        raise ValueError(f"No positive voxels: {name}")

    data[~valid] = 0

    hdr = img.header.copy()
    hdr.set_data_dtype(np.float32)

    nib.save(
        nib.Nifti1Image(data, img.affine, hdr),
        str(out / "00_inputs" / f"{name}_input.nii.gz")
    )

    hdr.set_data_dtype(np.uint8)

    nib.save(
        nib.Nifti1Image(
            valid.astype(np.uint8), img.affine, hdr
        ),
        str(out / "00_inputs" / f"{name}_coverage.nii.gz")
    )

    print(
        f"{name:8s} | Shape: {img.shape} | "
        f"Valid voxels: {valid.sum():,}"
    )

PY

# ============================================================
# STEP 2: N4 BIAS FIELD CORRECTION
# ============================================================

CONTRASTS=(R1 R2star MTsat PD MTw PDw T1w)

for C in "${CONTRASTS[@]}"; do

    echo ""
    echo "========================================"
    echo "N4 BIAS CORRECTION: $C"
    echo "========================================"

    INPUT="$OUT/00_inputs/${C}_input.nii.gz"
    MASK="$OUT/00_inputs/${C}_coverage.nii.gz"

    CORRECTED="$OUT/01_N4_corrected/${C}_N4.nii.gz"
    BIAS="$OUT/02_bias_fields/${C}_bias.nii.gz"

    run_n4 \
        -d 3 \
        -i "$INPUT" \
        -x "$MASK" \
        -s 2 \
        -b '[60]' \
        -c '[50x50,0.000001]' \
        -o "[$CORRECTED,$BIAS]" \
        -v 1 \
        2>&1 | tee "$OUT/05_QC/${C}_N4.log"

done

# ============================================================
# STEP 3: ORIGINAL ROI + CROPPING + NORMALIZATION
# ============================================================

run_container python - <<'PY'

import os
import csv
from pathlib import Path

import numpy as np
import nibabel as nib

from nibabel.processing import resample_from_to

out = Path(os.environ["OUT"])
roi_path = Path(os.environ["ROI"])

contrasts = [
    "R1", "R2star", "MTsat", "PD",
    "MTw", "PDw", "T1w"
]

roi_img = nib.load(str(roi_path))
roi = roi_img.get_fdata() > 0

# Crop to original ROI bounding box, with padding.

coords = np.where(roi)
padding = 4

lo = np.array([
    max(0, c.min() - padding)
    for c in coords
])

hi = np.array([
    min(roi.shape[i], c.max() + padding + 1)
    for i, c in enumerate(coords)
])

slices = tuple(
    slice(int(a), int(b))
    for a, b in zip(lo, hi)
)

roi_crop = roi[slices]

affine = roi_img.affine.copy()
affine[:3, 3] = nib.affines.apply_affine(
    roi_img.affine, lo
)

target = (roi_crop.shape, affine)

def load_resampled(path, order=1):

    img = nib.load(str(path))

    result = resample_from_to(
        img,
        target,
        order=order,
        mode="constant",
        cval=0
    )

    return result.get_fdata(dtype=np.float32)


def save_image(data, path, dtype=np.float32):

    nib.save(
        nib.Nifti1Image(
            data.astype(dtype),
            affine
        ),
        str(path)
    )


# Use identical valid voxels for every experiment.
# This makes corrected/uncorrected comparisons fair.

common = roi_crop.copy()

images = {
    "raw": {},
    "N4": {}
}

for c in contrasts:

    coverage = load_resampled(
        out / "00_inputs" / f"{c}_coverage.nii.gz",
        order=1
    )

    raw = load_resampled(
        out / "00_inputs" / f"{c}_input.nii.gz"
    )

    corrected = load_resampled(
        out / "01_N4_corrected" / f"{c}_N4.nii.gz"
    )

    common &= (
        (coverage >= 0.999) &
        np.isfinite(raw) &
        np.isfinite(corrected) &
        (raw > 0) &
        (corrected > 0)
    )

    images["raw"][c] = raw
    images["N4"][c] = corrected

if not np.any(common):
    raise ValueError("Common segmentation ROI is empty.")

save_image(
    roi_crop,
    out / "05_QC/original_ROI_crop.nii.gz",
    np.uint8
)

save_image(
    common,
    out / "05_QC/common_segmentation_ROI.nii.gz",
    np.uint8
)

print("\n===== SEGMENTATION ROI =====")
print("Crop shape:", roi_crop.shape)
print("Original ROI voxels:", roi_crop.sum())
print("Common valid voxels:", common.sum())

retained = 100 * common.sum() / roi_crop.sum()

print(f"ROI retained: {retained:.2f}%")

if retained < 90:
    print("WARNING: Inspect coverage before interpreting FCM.")

# Robust percentile normalization.
# Zero is reserved for the background.

stats = []

for branch, branch_images in images.items():

    for c, data in branch_images.items():

        values = data[common]

        p02, p98 = np.percentile(values, [2, 98])

        if p98 <= p02:
            raise ValueError(
                f"Insufficient intensity variation: {branch}/{c}"
            )

        normalized = np.zeros(
            data.shape,
            dtype=np.float32
        )

        scaled = np.clip(
            (values - p02) / (p98 - p02),
            0,
            1
        )

        normalized[common] = (
            0.001 + 0.999 * scaled
        )

        path = (
            out / "03_normalized" / branch /
            f"N10_{c}_normalized.nii.gz"
        )

        save_image(normalized, path)

        stats.append([
            branch,
            c,
            p02,
            p98,
            np.median(values),
            np.std(values),
            common.sum()
        ])

        print(
            f"{branch:4s} | {c:8s} | "
            f"P02={p02:.6f} | P98={p98:.6f}"
        )

# Record bias-field strength within the segmentation ROI.

with open(out / "05_QC/bias_field_statistics.csv", "w") as f:

    writer = csv.writer(f)

    writer.writerow([
        "contrast", "p02", "median", "p98",
        "p98_to_p02_ratio"
    ])

    for c in contrasts:

        bias = load_resampled(
            out / "02_bias_fields" / f"{c}_bias.nii.gz"
        )

        valid_bias = common & np.isfinite(bias) & (bias > 0)

        if not np.any(valid_bias):
            raise ValueError(f"No valid bias field: {c}")

        p02, med, p98 = np.percentile(
            bias[valid_bias], [2, 50, 98]
        )

        writer.writerow([
            c, p02, med, p98, p98 / p02
        ])

        print(
            f"Bias {c:8s}: "
            f"P98/P02={p98/p02:.4f}"
        )

with open(out / "05_QC/normalization_statistics.csv", "w") as f:

    writer = csv.writer(f)

    writer.writerow([
        "branch", "contrast", "p02", "p98",
        "median", "std", "voxels"
    ])

    writer.writerows(stats)

print("\nNormalization complete.")

PY

# ============================================================
# STEP 4: NIGHRES MULTICHANNEL FUZZY C-MEANS
# ============================================================

run_container python - <<'PY'

import os
from pathlib import Path
import nighres

out = Path(os.environ["OUT"])

experiments = [

    ("qMRI", [
        "R1", "R2star", "MTsat", "PD"
    ], 4),

    ("Source", [
        "MTw", "PDw", "T1w"
    ], 4),

    ("All7", [
        "R1", "R2star", "MTsat", "PD",
        "MTw", "PDw", "T1w"
    ], 4),

    ("R1_MTsat_PD", [
        "R1", "MTsat", "PD"
    ], 4),

    ("qMRI", [
        "R1", "R2star", "MTsat", "PD"
    ], 3),

]

for branch in ["N4", "raw"]:

    for experiment, contrasts, clusters in experiments:

        name = (
            f"N10_{branch}_{experiment}"
            f"_Allen_Ye_4V_K{clusters}"
        )

        seg_dir = (
            out / "04_segmentation" /
            branch /
            f"{clusters}_groups" /
            experiment
        )

        seg_dir.mkdir(parents=True, exist_ok=True)

        inputs = [
            str(
                out / "03_normalized" / branch /
                f"N10_{c}_normalized.nii.gz"
            )
            for c in contrasts
        ]

        print("\n" + "=" * 70)
        print("EXPERIMENT:", name)
        print("CONTRASTS:", contrasts)
        print("CLUSTERS:", clusters)
        print("=" * 70)

        result = nighres.segmentation.fuzzy_cmeans_multi(
            images=inputs,
            clusters=clusters,
            max_iterations=50,
            max_difference=0.01,
            smoothing=0.10,
            fuzziness=2.0,
            mask_zero=True,
            map_intensity=False,
            save_data=True,
            overwrite=True,
            output_dir=str(seg_dir),
            file_name=name
        )

        print("OUTPUTS:", result)

print("\nALL FCM EXPERIMENTS COMPLETE")

PY

echo ""
echo "========================================"
echo "PIPELINE COMPLETE"
echo "========================================"
echo "$OUT"

