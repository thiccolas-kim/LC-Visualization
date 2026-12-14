#!/usr/bin/env bash
# Compare FCM contrast combinations inside the same ROI.
#
# Use --slab-control for the extra coverage-matched control. Save a separate experiment for
# each channel set.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/parameter_sweep/compare_contrasts.sh
#
# Source in the original export
#     26_FCM-Contrast-Comparison-Allen-Ye-4V.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Compare three FCM contrast combinations within the Allen + Ye + 4V ROI.
# Optional --slab-control runs a fourth, coverage-matched R1 + MTsat control.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"
if [[ $# -gt 1 || ($# -eq 1 && "$1" != --slab-control) ]]; then
  echo "Usage: $0 [--slab-control]" >&2; exit 2
fi
if [[ -n "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]]; then
  echo 'Exit the container first; this script launches Nighres itself.' >&2; exit 1
fi
if command -v singularity >/dev/null 2>&1; then
  RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then
  RUNTIME=apptainer
else
  echo 'Run this script from the normal ohio shell, outside Apptainer.' >&2; exit 1
fi
[[ -f "$CONTAINER" ]] || {
  echo "Missing container: $CONTAINER" >&2; exit 1
}
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$@" <<'PY'
from pathlib import Path
import sys
import json
import numpy as np
import nibabel as nib
import nighres

ROOT = Path(sys.argv[1])
BASE = ROOT / "group_averages"
OUT_ROOT = BASE / "tissue_segmentation"
MASK = ROOT / "atlases/Allen_Ye/resampled_N10/Allen_Ye_4V_union_dilated_2mm_boxclipped_N10.nii.gz"
FOURTH = ROOT / "atlases/Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz"
FILES = {
    "R1": BASE / "MPM/R1map/N10/R1map_N10_mean.nii.gz",
    "MTsat": BASE / "MPM/MTsat/N10/MTsat_N10_mean.nii.gz",
    "MTw": BASE / "SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz",
    "LCslab_MTon": BASE / "LCslab/N10/LCslab_mt-on_N10_mean.nii.gz",
}
SETTINGS = dict(
    clusters=3,
    max_iterations=50,
    max_difference=0.01,
    smoothing=0.1,
    fuzziness=2.0,
    mask_zero=True,
    map_intensity=False,
    save_data=True,
    overwrite=True,
)

# 1. Verify all source images and anatomical masks match N10 R1.
for path in [*FILES.values(), MASK, FOURTH]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing input: {path}")
imgs = {name: nib.load(str(path)) for name, path in FILES.items()}
ref = imgs["R1"]
mask_img = nib.load(str(MASK))
fourth_img = nib.load(str(FOURTH))
if len(ref.shape) != 3:
    raise ValueError("Expected 3D reference")
for name, img in [*imgs.items(), ("ROI", mask_img), ("Fourth ventricle", fourth_img)]:
    if img.shape != ref.shape or not np.allclose(img.affine, ref.affine, rtol=0, atol=1e-3):
        raise ValueError(f"{name} does not match the R1 grid; no resampling performed")
    print(f"{name}: grid OK {img.shape}")

# 2. Crop once, using the bounding box of the anatomical ROI.
mask_data = np.asanyarray(mask_img.dataobj)
mask_full = np.isfinite(mask_data) & (mask_data > 0)
del mask_data
if not mask_full.any():
    raise ValueError("Anatomical ROI is empty")
coords = np.where(mask_full)
start = np.maximum(np.array([v.min() for v in coords]) - 1, 0)
stop = np.minimum(np.array([v.max() for v in coords]) + 2, ref.shape)
sl = tuple(slice(int(a), int(b)) for a, b in zip(start, stop))
mask = mask_full[sl].copy()
del mask_full, coords
crop_affine = ref.affine.copy()
crop_affine[:3, 3] = nib.affines.apply_affine(ref.affine, start)
raw = {name: np.asarray(img.dataobj[sl], dtype=np.float32) for name, img in imgs.items()}
fourth_data = np.asanyarray(fourth_img.dataobj[sl])
fourth = mask & np.isfinite(fourth_data) & (fourth_data > 0)
roi_n = int(mask.sum())
fourth_n = int(fourth.sum())
print(f"\nCrop: {mask.shape}; anatomical ROI: {roi_n:,} voxels; 4V: {fourth_n:,} voxels")
if fourth_n == 0:
    print("WARNING: Fourth-ventricle atlas does not intersect the anatomical ROI.")

# 3. Match the previous finite/nonzero input policy. Report excluded CSF.
usable = {name: np.isfinite(data) & (data != 0) for name, data in raw.items()}
for name, good in usable.items():
    print(
        f"{name}: excluded ROI voxels={np.count_nonzero(mask & ~good):,}; "
        f"excluded 4V voxels={np.count_nonzero(fourth & ~good):,}; "
        f"exact-zero 4V voxels={np.count_nonzero(fourth & (raw[name] == 0)):,}"
    )


def valid_for(names):
    valid = mask.copy()
    for name in names:
        valid &= usable[name]
    return valid


# Both non-slab runs share exactly the same support and normalization domain.
# The slab run has its own support because slab coverage is limited.
full_valid = valid_for(("R1", "MTsat", "MTw"))
slab_valid = valid_for(("R1", "MTsat", "LCslab_MTon"))
experiments = [
    ("N10_R1_MTsat_MTw_Allen_Ye_4V", ("R1", "MTsat", "MTw"), full_valid),
    ("N10_R1_MTsat_Allen_Ye_4V", ("R1", "MTsat"), full_valid),
    ("N10_R1_MTsat_LCslab_MTon_Allen_Ye_4V", ("R1", "MTsat", "LCslab_MTon"), slab_valid),
]
if "--slab-control" in sys.argv[2:]:
    experiments.append(("N10_R1_MTsat_SlabCoverage_Allen_Ye_4V", ("R1", "MTsat"), slab_valid))

# 4. Normalize and segment each experiment; keep independent outputs and metadata.
failures = []
for tag, channels, valid in experiments:
    print("\n" + "=" * 70)
    print(tag, "|", " + ".join(channels))
    try:
        count = int(valid.sum())
        kept = int(np.count_nonzero(fourth & valid))
        print(f"Valid ROI: {count:,}/{roi_n:,} ({100 * count / roi_n:.1f}%)")
        print(f"Fourth ventricle retained: {kept:,}/{fourth_n:,}")
        if kept == 0:
            print("WARNING: No atlas-defined 4V voxels retained; cannot assess 4V CSF separation.")
        if count < 1000:
            raise ValueError("Fewer than 1000 valid voxels; check coverage")
        # Compute all scaling parameters before writing outputs.
        percentiles = {}
        for name in channels:
            p2, p98 = map(float, np.percentile(raw[name][valid], [2, 98]))
            if not (np.isfinite(p2) and np.isfinite(p98) and p98 > p2):
                raise ValueError(f"{name}: invalid normalization percentiles")
            percentiles[name] = (p2, p98)
        out = OUT_ROOT / tag
        out.mkdir(parents=True, exist_ok=True)
        nib.save(
            nib.Nifti1Image(valid.astype(np.uint8), crop_affine), str(out / "N10_ROI_mask.nii.gz")
        )
        prepared = []
        for name in channels:
            p2, p98 = percentiles[name]
            scaled = np.zeros(mask.shape, dtype=np.float32)
            scaled[valid] = 0.05 + 0.95 * np.clip((raw[name][valid] - p2) / (p98 - p2), 0, 1)
            path = out / f"N10_{name}_normalized.nii.gz"
            nib.save(nib.Nifti1Image(scaled, crop_affine), str(path))
            prepared.append(str(path))
            print(f"{name}: p2={p2:.6g}, p98={p98:.6g}")
        # R1 is always first, preserving the ordering contrast across runs.
        result = nighres.segmentation.fuzzy_cmeans_multi(
            images=prepared, output_dir=str(out), file_name=f"{tag}_fcm.nii.gz", **SETTINGS
        )
        meta = dict(
            channels=list(channels),
            source_paths={n: str(FILES[n]) for n in channels},
            anatomical_mask=str(MASK),
            crop_start=start.tolist(),
            crop_stop=stop.tolist(),
            valid_voxels=count,
            roi_voxels=roi_n,
            fourth_ventricle_voxels=fourth_n,
            fourth_ventricle_retained=kept,
            percentiles=percentiles,
            validity_rule="finite and nonzero in all support channels",
            support_channels=list(
                ("R1", "MTsat", "MTw") if valid is full_valid else ("R1", "MTsat", "LCslab_MTon")
            ),
            normalization="2nd-98th percentile clipped to [0.05,1]; zero outside mask",
            settings=SETTINGS,
            outputs=result,
        )
        (out / "experiment.json").write_text(json.dumps(meta, indent=2, default=str) + "\n")
        print("Completed:", out)
        print(result)
    except Exception as exc:
        failures.append(tag)
        print(f"ERROR: {tag}: {exc}", file=sys.stderr)
        # Keep the remaining experiments independent of any one failed run.

print("\nFinished. Output root:", OUT_ROOT)
if failures:
    print("Failed experiments: " + ", ".join(failures), file=sys.stderr)
    sys.exit(1)
print("All requested experiments completed.")
PY
