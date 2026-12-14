#!/usr/bin/env bash
# Compare class counts and smoothing with fixed inputs.
#
# Reuse the existing R1, MTsat and PD baseline. Save new runs under
# clustering/FCM_parameter_sweep. A repeated --reference NAME=PATH adds comparison masks.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/parameter_sweep/sweep_smoothing.sh
#
# Source in the original export
#     29_FCM-Cluster-Smoothing-Sweep.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac
lc_find_broad_experiment || exit 1

# Compare cluster count and smoothing with identical experiment-25 inputs.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"
if [[ -n "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]]; then
  echo 'Exit Apptainer first; this script launches Nighres itself.' >&2; exit 1
fi
if command -v singularity >/dev/null 2>&1; then
  RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then
  RUNTIME=apptainer
else
  echo 'No Singularity/Apptainer found.' >&2; exit 1
fi
[[ -f "$CONTAINER" ]] || {
  echo "Missing container: $CONTAINER" >&2; exit 1
}
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$@" <<'PY'
from pathlib import Path
import argparse, csv, hashlib, json, os, re, shutil, sys, tempfile
import numpy as np
import nibabel as nib
import nighres

parser = argparse.ArgumentParser(description="FCM parameter sweep with fixed inputs")
parser.add_argument(
    "--reference",
    action="append",
    default=[],
    metavar="NAME=PATH",
    help="Additional binary reference mask on the full N10 grid (optional)",
)
args = parser.parse_args(sys.argv[2:])
ROOT = Path(sys.argv[1])
AVG = ROOT / "group_averages"
SEG = AVG / "tissue_segmentation"
TAG = "N10_R1_MTsat_PD_Allen_Ye_4V"
STEM = TAG + "_fcm"
CHANNELS = ("R1", "MTsat", "PD")
MASK = "N10_ROI_mask.nii.gz"
INPUTS = [MASK] + [f"N10_{c}_normalized.nii.gz" for c in CHANNELS]
RAW = {
    "R1": AVG / "MPM/R1map/N10/R1map_N10_mean.nii.gz",
    "MTsat": AVG / "MPM/MTsat/N10/MTsat_N10_mean.nii.gz",
    "PD": AVG / "MPM/PDmap/N10/PDmap_N10_mean.nii.gz",
}
REFS = {
    "4V": ROOT / "atlases/Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz",
    "Ye_LC": ROOT / "atlases/Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz",
}
for spec in args.reference:
    name, sep, path = spec.partition("=")
    if not sep or not re.fullmatch(r"[A-Za-z0-9_-]+", name) or not path or name in REFS:
        parser.error(f"Invalid or duplicate reference: {spec}")
    REFS[name] = Path(path)
PLAN = [(3, "0.10"), (4, "0.10"), (5, "0.10"), (4, "0.05"), (4, "0.01")]

# Read the earlier baseline but publish new trials under clustering.
active_seg = SEG
archived_seg = Path(os.environ.get("LC_EARLIER_SEG", active_seg))
SEG = Path(os.environ.get("LC_SWEEP_OUT", active_seg / "clustering/FCM_parameter_sweep"))


def target(k, s):
    return SEG / f"{k}_groups" / f"smoothing_{s}" / TAG


def outputs(k):
    return [f"{STEM}_rfcm-class.nii.gz"] + [f"{STEM}_rfcm-mem{i}.nii.gz" for i in range(1, k + 1)]


def require(folder, names):
    for name in names:
        p = folder / name
        if not p.is_file() or p.stat().st_size == 0:
            raise FileNotFoundError(f"Missing/empty: {p}")


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def same_grid(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, rtol=0, atol=1e-3)


def settings(k, s):
    return dict(
        clusters=k,
        max_iterations=50,
        max_difference=0.01,
        smoothing=float(s),
        fuzziness=2.0,
        mask_zero=True,
        map_intensity=False,
        save_data=True,
        overwrite=True,
    )


# Allow reruns from either the old or new layout; never change old paths.
def earlier_baseline(k):
    for folder in (SEG, archived_seg, active_seg):
        for candidate in (
            folder / f"{k}_groups" / "smoothing_0.10" / TAG,
            folder / f"{k}_groups" / TAG,
        ):
            if (candidate / MASK).is_file():
                return candidate
    return None


BASE = earlier_baseline(3)
if BASE is None:
    raise FileNotFoundError(
        f"Three-cluster baseline missing in {archived_seg} and {active_seg}; prepare the R1/MTsat/PD baseline first"
    )
require(BASE, INPUTS + outputs(3))
if not callable(getattr(nighres.segmentation, "fuzzy_cmeans_multi", None)):
    raise RuntimeError("Container is missing fuzzy_cmeans_multi")
mask_img = nib.load(str(BASE / MASK))
mask = np.asanyarray(mask_img.dataobj)
if mask.ndim != 3 or not np.all(np.isin(mask, [0, 1])):
    raise ValueError("Expected binary 3D ROI")
valid = mask > 0
if valid.sum() < 1000:
    raise ValueError("Insufficient ROI voxels")
hashes = {name: sha(BASE / name) for name in INPUTS}
normalized = {}
for c in CHANNELS:
    img = nib.load(str(BASE / f"N10_{c}_normalized.nii.gz"))
    if not same_grid(img, mask_img):
        raise ValueError(f"{c} grid differs from ROI")
    a = np.asanyarray(img.dataobj)
    if not np.all(np.isfinite(a)) or np.any(a[~valid] != 0) or np.any(a[valid] <= 0):
        raise ValueError(f"{c} data differs from ROI support")
    normalized[c] = a[valid].astype(float)
print(f"Fixed ROI: {valid.sum():,} voxels; shape {valid.shape}")

# Recover exact crop from original quantitative volumes; no interpolation.
full = nib.load(str(RAW["R1"]))
start_float = nib.affines.apply_affine(np.linalg.inv(full.affine), mask_img.affine[:3, 3])
start = np.rint(start_float).astype(int)
stop = start + np.array(mask.shape)
expected = full.affine.copy()
expected[:3, 3] = nib.affines.apply_affine(full.affine, start)
if (
    not np.allclose(start_float, start, rtol=0, atol=1e-3)
    or not np.allclose(expected, mask_img.affine, rtol=0, atol=1e-3)
    or np.any(start < 0)
    or np.any(stop > full.shape)
):
    raise ValueError("Baseline crop is not aligned to full N10 R1 grid")
sl = tuple(slice(int(a), int(b)) for a, b in zip(start, stop))
raw = {}
for c, p in RAW.items():
    img = nib.load(str(p))
    if not same_grid(img, full):
        raise ValueError(f"Raw {c} grid mismatch")
    vals = np.asarray(img.dataobj[sl], dtype=float)[valid]
    if not np.all(np.isfinite(vals)):
        raise ValueError(f"Nonfinite raw {c} in valid ROI")
    raw[c] = vals

# Independent anatomical comparison regions (atlas references, not ground truth).
refs = {}
ref_rows = []
for name, p in REFS.items():
    if not p.is_file():
        if name not in ("4V", "Ye_LC"):
            raise FileNotFoundError(p)
        print(f"WARNING: missing reference {name}: {p}")
        continue
    img = nib.load(str(p))
    if not same_grid(img, full):
        raise ValueError(f"Reference {name} grid differs from N10; do not silently resample")
    arr = np.asarray(img.dataobj)
    if not np.all(np.isfinite(arr)) or not np.all(np.isin(arr, [0, 1])):
        raise ValueError(f"Reference {name} must be a finite binary mask")
    total = int(np.count_nonzero(arr))
    crop = arr[sl] > 0
    del arr
    selected = crop[valid]
    kept = int(selected.sum())
    refs[name] = selected
    ref_rows.append(
        dict(
            reference=name,
            path=str(p),
            total_reference_voxels=total,
            reference_in_crop=int(crop.sum()),
            reference_in_effective_roi=kept,
            fraction_total_retained=kept / total if total else "",
        )
    )
    print(f"{name}: {kept:,}/{total:,} reference voxels retained in effective ROI")
    if not kept:
        print(f"WARNING: {name} has no voxels inside effective ROI")


# Validate baseline and existing cached inputs before reuse.
def check_inputs(folder):
    require(folder, INPUTS)
    for name in INPUTS:
        if sha(folder / name) != hashes[name]:
            raise ValueError(f"Input mismatch: {folder / name}")


def check_results(folder, k):
    require(folder, outputs(k))
    for name in outputs(k):
        img = nib.load(str(folder / name))
        if not same_grid(img, mask_img):
            raise ValueError(f"Output grid mismatch: {folder / name}")


def metadata(folder, k, s, origin):
    return dict(
        channels=list(CHANNELS),
        baseline=str(BASE),
        source_existing_run=str(origin) if origin else None,
        normalization="Exact copied normalized volumes; no recalculation",
        input_sha256=hashes,
        valid_voxels=int(valid.sum()),
        settings=settings(k, s),
        effective_roi=str(folder / MASK),
        normalized_inputs=[str(folder / f"N10_{c}_normalized.nii.gz") for c in CHANNELS],
        outputs={
            "classification": str(folder / outputs(k)[0]),
            "memberships": [str(folder / x) for x in outputs(k)[1:]],
        },
    )


# Keep legacy experiments in place. Copy the two existing 0.10 runs into the
# new hierarchy. New runs are staged, then renamed only after validation.
for k, s in PLAN:
    dest = target(k, s)
    print(f"\n=== {k} clusters; smoothing {s} ===")
    if dest.exists():
        check_inputs(dest)
        check_results(dest, k)
        meta = json.loads((dest / "experiment.json").read_text())
        if meta.get("settings") != settings(k, s) or meta.get("input_sha256") != hashes:
            raise ValueError(f"Existing experiment metadata differs: {dest}")
        print("Reusing completed run:", dest)
        continue
    origin = earlier_baseline(k) if (k, s) in [(3, "0.10"), (4, "0.10")] else None
    if origin is not None:
        check_inputs(origin)
        check_results(origin, k)
        # Experiment 28 records settings; experiment 25 did not write JSON.
        if (origin / "experiment.json").is_file():
            old = json.loads((origin / "experiment.json").read_text()).get("settings", {})
            if any(
                old.get(key) != settings(k, s)[key]
                for key in (
                    "clusters",
                    "smoothing",
                    "fuzziness",
                    "max_iterations",
                    "max_difference",
                    "mask_zero",
                )
            ):
                raise ValueError(f"Baseline settings mismatch: {origin}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=".fcm_stage_", dir=dest.parent))
    try:
        for name in INPUTS:
            shutil.copy2(BASE / name, stage / name)
        if origin is not None:
            for name in outputs(k):
                shutil.copy2(origin / name, stage / name)
            print("Copied existing baseline:", origin)
        else:
            nighres.segmentation.fuzzy_cmeans_multi(
                images=[str(stage / f"N10_{c}_normalized.nii.gz") for c in CHANNELS],
                output_dir=str(stage),
                file_name=STEM + ".nii.gz",
                **settings(k, s),
            )
        check_inputs(stage)
        check_results(stage, k)
        (stage / "experiment.json").write_text(
            json.dumps(metadata(dest, k, s, origin), indent=2) + "\n"
        )
        if dest.exists():
            raise FileExistsError(dest)
        stage.rename(dest)
    except Exception:
        print(f"Incomplete staging folder retained for inspection: {stage}", file=sys.stderr)
        raise
    print("Saved:", dest)


# Compute hard-class summaries from original quantitative values, plus fuzzy
# membership summaries and reference composition. These are descriptive only.
def write_csv(path, rows, fields):
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


summary = SEG / "FCM_R1_MTsat_PD_parameter_comparison"
summary.mkdir(exist_ok=True)
all_stats = []
all_overlap = []
all_qc = []
for k, s in PLAN:
    dest = target(k, s)
    check_results(dest, k)
    class_data = np.asanyarray(nib.load(str(dest / outputs(k)[0])).dataobj)
    if (
        not np.all(np.isfinite(class_data))
        or np.any(class_data[~valid] != 0)
        or not np.all(np.isin(class_data[valid], np.arange(1, k + 1)))
    ):
        raise ValueError(f"Unexpected classification labels/support: {dest}")
    labels = class_data[valid].astype(int)
    mem = np.stack(
        [
            np.asarray(nib.load(str(dest / name)).dataobj, dtype=float)[valid]
            for name in outputs(k)[1:]
        ]
    )
    if not np.all(np.isfinite(mem)) or np.any(mem < -1e-5) or np.any(mem > 1 + 1e-5):
        raise ValueError(f"Membership values out of range: {dest}")
    assigned = mem[labels - 1, np.arange(labels.size)]
    max_mem = mem.max(axis=0)
    qc = dict(
        clusters=k,
        smoothing=s,
        valid_voxels=int(valid.sum()),
        mean_max_membership=float(max_mem.mean()),
        fraction_max_membership_ge_0_8=float(np.mean(max_mem >= 0.8)),
        max_membership_sum_error=float(np.max(np.abs(mem.sum(axis=0) - 1))),
        fraction_hard_label_matches_max_membership=float(np.mean(assigned >= max_mem - 1e-5)),
    )
    all_qc.append(qc)
    rows = []
    overlap = []
    for i in range(1, k + 1):
        hit = labels == i
        n = int(hit.sum())
        row = dict(
            clusters=k,
            smoothing=s,
            cluster=i,
            voxels=n,
            volume_mm3=n * abs(float(np.linalg.det(mask_img.affine[:3, :3]))),
            fraction_roi=n / labels.size,
            mean_assigned_membership=float(assigned[hit].mean()) if n else "",
            fraction_assigned_membership_ge_0_8=float(np.mean(assigned[hit] >= 0.8)) if n else "",
        )
        for c in CHANNELS:
            v = raw[c][hit]
            z = normalized[c][hit]
            row.update(
                {
                    f"{c}_mean": float(v.mean()) if n else "",
                    f"{c}_sd": float(v.std()) if n else "",
                    f"{c}_median": float(np.median(v)) if n else "",
                    f"{c}_normalized_mean": float(z.mean()) if n else "",
                }
            )
        rows.append(row)
        for name, r in refs.items():
            nr = int(r.sum())
            both = int(np.count_nonzero(hit & r))
            overlap.append(
                dict(
                    clusters=k,
                    smoothing=s,
                    cluster=i,
                    reference=name,
                    overlap_voxels=both,
                    reference_voxels_in_effective_roi=nr,
                    cluster_voxels=n,
                    fraction_reference_in_cluster=both / nr if nr else "",
                    fraction_cluster_in_reference=both / n if n else "",
                    mean_cluster_membership_in_reference=float(mem[i - 1, r].mean()) if nr else "",
                )
            )
    write_csv(dest / "cluster_statistics.csv", rows, list(rows[0]))
    if overlap:
        write_csv(dest / "reference_overlap.csv", overlap, list(overlap[0]))
    write_csv(dest / "membership_qc.csv", [qc], list(qc))
    all_stats.extend(rows)
    all_overlap.extend(overlap)
    print(
        f"{k} clusters, smoothing {s}: counts {[r['voxels'] for r in rows]}; mean max membership {qc['mean_max_membership']:.3f}"
    )
write_csv(summary / "cluster_statistics_all.csv", all_stats, list(all_stats[0]))
write_csv(summary / "membership_qc_all.csv", all_qc, list(all_qc[0]))
if all_overlap:
    write_csv(summary / "reference_overlap_all.csv", all_overlap, list(all_overlap[0]))
if ref_rows:
    write_csv(summary / "reference_coverage.csv", ref_rows, list(ref_rows[0]))
print("\nAll experiments and statistics complete:", summary)
print("Cluster IDs and memberships are not anatomical labels or calibrated probabilities.")
PY
