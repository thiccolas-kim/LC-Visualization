#!/usr/bin/env bash
# Evaluate smoothing, anatomical overlap and high-membership voxels at K=4.
#
# Start from the sweep baseline. Compare assignments and LC neighborhoods with the same
# input grid. Use --near-mm and --guard-mm to vary the neighborhood.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example that writes files from the project root
#     bash segmentation/parameter_sweep/validate_four_classes.sh
#
# Source in the original export
#     31_FCM-Four-Cluster-Validation.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Four-cluster FCM: smoothing sweep, atlas overlap, high-membership and LC-near ROIs.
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

if not hasattr(np, "Inf"):
    np.Inf = np.inf
import nibabel as nib
from scipy import ndimage as ndi
from scipy.optimize import linear_sum_assignment
import nighres

p = argparse.ArgumentParser(description="Four-cluster FCM validation and smoothing sweep")
p.add_argument(
    "--near-mm", type=float, default=5.0, help="Outer distance from Ye LC (default 5 mm)"
)
p.add_argument(
    "--guard-mm",
    type=float,
    default=1.0,
    help="Exclude voxels within this distance of Ye LC (default 1 mm)",
)
p.add_argument(
    "--reference",
    action="append",
    default=[],
    metavar="NAME=PATH",
    help="Optional extra binary atlas mask on full N10 grid",
)
p.add_argument(
    "--only-baseline",
    action="store_true",
    help="Analyze smoothing 0.10 only, without running other smoothing levels",
)
a = p.parse_args(sys.argv[2:])
if not np.isfinite(a.near_mm) or not np.isfinite(a.guard_mm) or not 0 <= a.guard_mm < a.near_mm:
    p.error("Require 0 <= guard-mm < near-mm, both finite.")
ROOT = Path(sys.argv[1])
AVG = ROOT / "group_averages"
SEG = AVG / "tissue_segmentation"
ATL = ROOT / "atlases"
TAG = "N10_R1_MTsat_PD_Allen_Ye_4V"
STEM = TAG + "_fcm"
CHANNELS = ("R1", "MTsat", "PD")
MASK = "N10_ROI_mask.nii.gz"
INPUTS = [MASK] + [f"N10_{c}_normalized.nii.gz" for c in CHANNELS]
CLASS = STEM + "_rfcm-class.nii.gz"
MEM = [STEM + f"_rfcm-mem{i}.nii.gz" for i in range(1, 5)]
RAW = {
    "R1": AVG / "MPM/R1map/N10/R1map_N10_mean.nii.gz",
    "MTsat": AVG / "MPM/MTsat/N10/MTsat_N10_mean.nii.gz",
    "PD": AVG / "MPM/PDmap/N10/PDmap_N10_mean.nii.gz",
}
PLAN = ["0.10"] if a.only_baseline else ["0.10", "0.01", "0.05", "0.20", "0.50"]
THRESHOLDS = (0.70, 0.80, 0.90)


def target(s):
    return SEG / "4_groups" / f"smoothing_{s}" / TAG


SEG = Path(os.environ.get("LC_SWEEP_OUT", SEG / "clustering/FCM_parameter_sweep"))
BASE = target("0.10")
if not BASE.is_dir():
    raise FileNotFoundError(
        f"Run 'bash sweep_smoothing.sh' first to prepare the fixed-input baseline: {BASE}"
    )


def require(folder, names):
    for name in names:
        path = folder / name
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(path)


def same_grid(x, y):
    return x.shape == y.shape and np.allclose(x.affine, y.affine, rtol=0, atol=1e-3)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def settings(s):
    return dict(
        clusters=4,
        max_iterations=50,
        max_difference=0.01,
        smoothing=float(s),
        fuzziness=2.0,
        mask_zero=True,
        map_intensity=False,
        save_data=True,
        overwrite=True,
    )


require(BASE, INPUTS + [CLASS] + MEM + ["experiment.json"])
hashes = {n: sha(BASE / n) for n in INPUTS}
mask_img = nib.load(str(BASE / MASK))
mask = np.asanyarray(mask_img.dataobj)
if mask.ndim != 3 or not np.all(np.isin(mask, [0, 1])):
    raise ValueError("Baseline ROI must be binary 3D")
valid = mask > 0
nvalid = int(valid.sum())
if nvalid < 1000:
    raise ValueError("Insufficient ROI voxels")
for c in CHANNELS:
    im = nib.load(str(BASE / f"N10_{c}_normalized.nii.gz"))
    d = np.asanyarray(im.dataobj)
    if (
        not same_grid(im, mask_img)
        or not np.all(np.isfinite(d))
        or np.any(d[~valid] != 0)
        or np.any(d[valid] <= 0)
    ):
        raise ValueError(f"Invalid normalized input: {c}")
print(f"Fixed effective ROI: {nvalid:,} voxels")


def check_run(folder, s):
    require(folder, INPUTS + [CLASS] + MEM + ["experiment.json"])
    if any(sha(folder / n) != hashes[n] for n in INPUTS):
        raise ValueError(f"Input mismatch: {folder}")
    meta = json.loads((folder / "experiment.json").read_text())
    if meta.get("settings") != settings(s) or meta.get("input_sha256") != hashes:
        raise ValueError(f"Unexpected metadata for {folder}; do not overwrite existing run")
    for n in [CLASS] + MEM:
        if not same_grid(nib.load(str(folder / n)), mask_img):
            raise ValueError(f"Output grid mismatch: {folder / n}")


# 1: reuse completed runs; generate new smoothing levels with exact baseline inputs.
for s in PLAN:
    dest = target(s)
    print(f"\n=== Four clusters / smoothing {s} ===")
    if dest.exists():
        check_run(dest, s)
        print("Reusing:", dest)
        continue
    dest.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=".fcm_stage_", dir=dest.parent))
    try:
        for n in INPUTS:
            shutil.copy2(BASE / n, stage / n)
        nighres.segmentation.fuzzy_cmeans_multi(
            images=[str(stage / f"N10_{c}_normalized.nii.gz") for c in CHANNELS],
            output_dir=str(stage),
            file_name=STEM + ".nii.gz",
            **settings(s),
        )
        meta = dict(
            channels=list(CHANNELS),
            baseline=str(BASE),
            normalization="Exact copied normalized volumes; no recalculation",
            input_sha256=hashes,
            valid_voxels=nvalid,
            settings=settings(s),
            effective_roi=str(dest / MASK),
            normalized_inputs=[str(dest / f"N10_{c}_normalized.nii.gz") for c in CHANNELS],
            outputs={
                "classification": str(dest / CLASS),
                "memberships": [str(dest / n) for n in MEM],
            },
        )
        (stage / "experiment.json").write_text(json.dumps(meta, indent=2) + "\n")
        check_run(stage, s)
        if dest.exists():
            raise FileExistsError(dest)
        stage.rename(dest)
    except Exception:
        print(f"Incomplete staging directory retained: {stage}", file=sys.stderr)
        raise

# Recover the original crop from the N10 grid, without resampling qMRI.
full = nib.load(str(RAW["R1"]))
start_f = nib.affines.apply_affine(np.linalg.inv(full.affine), mask_img.affine[:3, 3])
start = np.rint(start_f).astype(int)
stop = start + np.array(mask.shape)
expected = full.affine.copy()
expected[:3, 3] = nib.affines.apply_affine(full.affine, start)
if (
    not np.allclose(start, start_f, rtol=0, atol=1e-3)
    or not np.allclose(expected, mask_img.affine, rtol=0, atol=1e-3)
    or np.any(start < 0)
    or np.any(stop > full.shape)
):
    raise ValueError("Baseline crop does not align with N10 grid")
sl = tuple(slice(int(x), int(y)) for x, y in zip(start, stop))
spacing = nib.affines.voxel_sizes(full.affine)
axes = full.affine[:3, :3] / spacing
if not np.allclose(axes.T @ axes, np.eye(3), atol=1e-5):
    raise ValueError("Sheared grid: distance computation requires review")
vol = abs(float(np.linalg.det(full.affine[:3, :3])))
raw = {}
for c, path in RAW.items():
    im = nib.load(str(path))
    if not same_grid(im, full):
        raise ValueError(f"Raw {c} grid mismatch")
    v = np.asarray(im.dataobj[sl], dtype=float)[valid]
    if not np.all(np.isfinite(v)):
        raise ValueError(f"Nonfinite raw {c} values in effective ROI")
    raw[c] = v

# 2: registered reference masks. No implicit registration or anatomical relabeling.
# Keep every Biancardi map separate: their filenames, not a blanket GM assumption.
refs = {}
refmeta = []
refissues = []


def issue(name, path, reason):
    print(f"WARNING: {name}: {reason}: {path}")
    refissues.append(dict(reference=name, path=str(path), reason=reason))


def add_ref(name, path, kind, mode="binary", value=None, required=False):
    path = Path(path)
    if name in refs:
        raise ValueError(f"Duplicate reference name: {name}")
    try:
        im = nib.load(str(path))
        if not same_grid(im, full):
            raise ValueError("not on full N10 grid")
        arr = np.asanyarray(im.dataobj)
        if not np.all(np.isfinite(arr)):
            raise ValueError("nonfinite atlas values")
        if mode == "binary":
            if not np.all(np.isin(arr, [0, 1])):
                raise ValueError("not binary")
            b = arr > 0
        elif mode == "label":
            b = arr == value
        else:
            if np.any(arr < 0) or np.any(arr > 1.00001):
                raise ValueError("not a 0–1 probability/tract-density image")
            b = arr >= value
        total = int(b.sum())
        crop = b[sl]
        kept = crop[valid].copy()
        if total == 0:
            raise ValueError("reference is empty")
        refs[name] = kept
        refmeta.append(
            dict(
                reference=name,
                interpretation=kind,
                path=str(path),
                selection=mode,
                threshold_or_label=value if value is not None else "",
                total_voxels=total,
                voxels_in_crop=int(crop.sum()),
                voxels_in_effective_roi=int(kept.sum()),
                fraction_total_retained=float(kept.sum() / total),
            )
        )
        print(f"{name}: {kept.sum():,}/{total:,} voxels in effective ROI")
    except (OSError, ValueError) as e:
        if required:
            raise
        issue(name, path, str(e))


fourth = ATL / "Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz"
ye = ATL / "Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz"
add_ref("Allen_4V", fourth, "CSF anatomical reference; used in ROI construction", required=True)
add_ref("Ye_LC", ye, "LC location reference; used in ROI construction", required=True)
for roi in ("ML", "SCPCR", "SCPCT", "SCPSC"):
    for side in ("L", "R"):
        name = roi + side
        bp = ATL / "Shi/registered_AHEAD/binary_0.35" / f"{name}_AHEAD.nii.gz"
        pp = ATL / "Shi/registered_AHEAD/probabilistic" / f"{name}_AHEAD.nii.gz"
        if bp.is_file():
            add_ref("Shi_" + name, bp, "WM tract reference")
        else:
            add_ref("Shi_" + name, pp, "WM tract reference", mode="threshold", value=0.35)
bdir = ATL / "Biancardi/registered_AHEAD/binary_0.35"
bfiles = sorted(
    x
    for x in bdir.glob("*.nii*")
    if x.name.endswith((".nii", ".nii.gz")) and not x.name.startswith(".")
)
if not bfiles:
    issue("Biancardi", bdir, "no direct binary maps found")
for path in bfiles:
    name = path.name.removesuffix(".gz").removesuffix(".nii")
    add_ref(
        "Biancardi_" + name,
        path,
        "Anatomical region; confirm nucleus/tract identity from atlas LUT",
    )
ed = ATL / "Edlow/registered_AHEAD/AAN_Brainstem_AHEAD.nii.gz"
if ed.is_file():
    im = nib.load(str(ed))
    if same_grid(im, full):
        values = np.unique(np.asanyarray(im.dataobj))
        values = values[values > 0]
        if (
            len(values) > 100
            or not np.all(np.isfinite(values))
            or not np.all(values == np.rint(values))
        ):
            issue("Edlow", ed, "unexpected label image; inspect LUT")
        else:
            for v in values.astype(int):
                add_ref(
                    f"Edlow_label_{v}",
                    ed,
                    "Brainstem atlas label; identify nucleus using Edlow LUT",
                    mode="label",
                    value=int(v),
                )
    else:
        issue("Edlow", ed, "grid mismatch")
else:
    issue("Edlow", ed, "missing label image")
for spec in a.reference:
    name, sep, path = spec.partition("=")
    if not sep or not re.fullmatch(r"[A-Za-z0-9_-]+", name) or not path:
        p.error(f"Invalid reference: {spec}")
    add_ref(name, path, "User-specified anatomical reference", required=True)

# 3: define local comparison domain by physical distance to all Ye LC voxels.
# Use a padded crop so that LC support just outside the effective ROI is retained.
ye_img = nib.load(str(ye))
pad = np.ceil(a.near_mm / spacing).astype(int) + 1
lo = np.maximum(start - pad, 0)
hi = np.minimum(stop + pad, full.shape)
slpad = tuple(slice(int(x), int(y)) for x, y in zip(lo, hi))
near_data = np.asarray(ye_img.dataobj[slpad]) > 0
if not near_data.any():
    raise ValueError("No Ye LC voxels near effective ROI")
dist = ndi.distance_transform_edt(~near_data, sampling=spacing)
inner = tuple(slice(int(x), int(y)) for x, y in zip(start - lo, stop - lo))
distance = dist[inner]
local = valid & (distance > a.guard_mm) & (distance <= a.near_mm + 1e-6)
if not local.any():
    raise ValueError("Empty LC neighborhood after guard exclusion")
near_v = local[valid]
print(
    f"LC neighborhood: {local.sum():,} voxels (>{a.guard_mm:g} to {a.near_mm:g} mm from Ye support)"
)

# Results are stored separately from old sweep summaries. Smoothing experiments are unchanged.
summary = SEG / "FCM_R1_MTsat_PD_four_cluster_validation"
summary.mkdir(parents=True, exist_ok=True)


def csvout(path, rows, fields=None):
    if fields is None:
        if not rows:
            return
        fields = list(rows[0])
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def save_mask(path, data):
    header = mask_img.header.copy()
    header.set_data_dtype(np.uint8)
    header["cal_min"] = 0
    header["cal_max"] = int(np.max(data))
    img = nib.Nifti1Image(np.asarray(data, dtype=np.uint8), mask_img.affine, header)
    tmp = path.with_name(".tmp_" + path.name)
    nib.save(img, str(tmp))
    os.replace(tmp, path)


# Include parameters in neighborhood directory name to avoid silently mixing analyses.
local_name = f"LC_neighborhood_guard_{a.guard_mm:g}mm_outer_{a.near_mm:g}mm"
local_out = summary / local_name
local_out.mkdir(exist_ok=True)
save_mask(local_out / "LC_neighborhood_mask.nii.gz", local)
csvout(summary / "reference_coverage.csv", refmeta)
csvout(summary / "reference_warnings.csv", refissues, ["reference", "path", "reason"])
(summary / "analysis_parameters.json").write_text(
    json.dumps(
        dict(
            smoothing_levels=PLAN,
            membership_thresholds=THRESHOLDS,
            near_mm=a.near_mm,
            guard_mm=a.guard_mm,
            baseline=str(BASE),
            references=refmeta,
            input_sha256=hashes,
        ),
        indent=2,
    )
    + "\n"
)

# 4: raw qMRI distributions and membership masks for all smoothing values.
stat_rows = []
overlap_rows = []
qc_rows = []
agreement_rows = []
local_rows = []
hist_rows = []
baseline_labels = None
# Fixed per-contrast histogram bins over full effective ROI, for comparability.
edges = {c: np.histogram_bin_edges(raw[c], bins=50) for c in CHANNELS}
try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    plt = None
    print("WARNING: matplotlib unavailable; CSV distributions still saved")


def load_run(s):
    folder = target(s)
    check_run(folder, s)
    cls = np.asanyarray(nib.load(str(folder / CLASS)).dataobj)
    if (
        not np.all(np.isfinite(cls))
        or np.any(cls[~valid] != 0)
        or not np.all(np.isin(cls[valid], np.arange(1, 5)))
    ):
        raise ValueError(f"Unexpected hard label data: {folder}")
    labs = cls[valid].astype(int)
    mem = np.stack([np.asarray(nib.load(str(folder / n)).dataobj, dtype=float)[valid] for n in MEM])
    if not np.all(np.isfinite(mem)) or np.any(mem < -1e-5) or np.any(mem > 1 + 1e-5):
        raise ValueError(f"Invalid memberships: {folder}")
    return labs, mem


def summarize(v):
    if not len(v):
        return dict(mean="", sd="", median="", p05="", p25="", p75="", p95="")
    q = np.percentile(v, [5, 25, 50, 75, 95])
    return dict(
        mean=float(v.mean()),
        sd=float(v.std()),
        median=float(q[2]),
        p05=float(q[0]),
        p25=float(q[1]),
        p75=float(q[3]),
        p95=float(q[4]),
    )


baseline_labels, _ = load_run("0.10")
for s in PLAN:
    folder = target(s)
    labels, mem = load_run(s)
    assigned = mem[labels - 1, np.arange(nvalid)]
    # Match IDs to baseline by maximum overlap, not by LUT color.
    mat = np.zeros((4, 4), dtype=np.int64)
    np.add.at(mat, (baseline_labels - 1, labels - 1), 1)
    r, c = linear_sum_assignment(-mat)
    mapping = {int(j + 1): int(i + 1) for i, j in zip(r, c)}
    matched = np.array([mapping[i] for i in range(1, 5)])[labels - 1]
    qc_rows.append(
        dict(
            smoothing=s,
            valid_voxels=nvalid,
            mean_max_membership=float(mem.max(axis=0).mean()),
            max_membership_sum_error=float(np.max(np.abs(mem.sum(axis=0) - 1))),
            fraction_hard_matches_argmax=float(np.mean(assigned >= mem.max(axis=0) - 1e-5)),
            agreement_with_baseline_after_matching=float(np.mean(matched == baseline_labels)),
        )
    )
    for j, i in sorted(mapping.items()):
        h = labels == j
        b = baseline_labels == i
        both = int((h & b).sum())
        denom = int(h.sum() + b.sum())
        agreement_rows.append(
            dict(
                smoothing=s,
                cluster=j,
                matched_baseline_cluster=i,
                dice=2 * both / denom if denom else "",
                overlap_voxels=both,
            )
        )
    vout = folder / "validation"
    vout.mkdir(exist_ok=True)
    nearout = vout / local_name
    nearout.mkdir(exist_ok=True)
    if plt is not None:
        fig, axs = plt.subplots(1, 3, figsize=(12, 4))
        for ax, c in zip(axs, CHANNELS):
            data = [raw[c][labels == i] for i in range(1, 5)]
            ax.boxplot([v if len(v) else [np.nan] for v in data], showfliers=False)
            ax.set_title(c)
            ax.set_xlabel("Native cluster ID")
            ax.set_ylabel("Original qMRI value")
        fig.suptitle(f"4 clusters | smoothing {s} | hard-class qMRI distributions")
        fig.tight_layout()
        fig.savefig(vout / "qmri_boxplots.png", dpi=160)
        plt.close(fig)
    for i in range(1, 5):
        hit = labels == i
        for c in CHANNELS:
            vv = raw[c][hit]
            counts, _ = np.histogram(vv, bins=edges[c])
            for j, count in enumerate(counts):
                hist_rows.append(
                    dict(
                        smoothing=s,
                        cluster=i,
                        contrast=c,
                        bin_low=float(edges[c][j]),
                        bin_high=float(edges[c][j + 1]),
                        voxels=int(count),
                    )
                )
        for name, b in refs.items():
            n = int(b.sum())
            both = int((hit & b).sum())
            nc = int(hit.sum())
            overlap_rows.append(
                dict(
                    smoothing=s,
                    cluster=i,
                    matched_baseline_cluster=mapping[i],
                    reference=name,
                    reference_voxels_in_roi=n,
                    cluster_voxels=nc,
                    overlap_voxels=both,
                    fraction_reference_in_cluster=both / n if n else "",
                    fraction_cluster_in_reference=both / nc if nc else "",
                    mean_membership_in_reference=float(mem[i - 1, b].mean()) if n else "",
                )
            )
        for threshold in (None,) + THRESHOLDS:
            chosen = hit if threshold is None else hit & (mem[i - 1] >= threshold)
            for region, sel in [("whole_roi", chosen), ("LC_neighborhood", chosen & near_v)]:
                n = int(sel.sum())
                for c in CHANNELS:
                    row = dict(
                        smoothing=s,
                        cluster=i,
                        matched_baseline_cluster=mapping[i],
                        membership_threshold="hard" if threshold is None else f"{threshold:.2f}",
                        region=region,
                        contrast=c,
                        voxels=n,
                        volume_mm3=n * vol,
                        **summarize(raw[c][sel]),
                    )
                    stat_rows.append(row)
                if region == "LC_neighborhood":
                    local_rows.append(
                        dict(
                            smoothing=s,
                            cluster=i,
                            matched_baseline_cluster=mapping[i],
                            membership_threshold="hard"
                            if threshold is None
                            else f"{threshold:.2f}",
                            voxels=n,
                            volume_mm3=n * vol,
                            fraction_of_local_hard_class_retained=n / int((hit & near_v).sum())
                            if (hit & near_v).any()
                            else "",
                        )
                    )
    for threshold in THRESHOLDS:
        key = f"membership_{threshold:.2f}"
        whole = vout / key
        whole.mkdir(exist_ok=True)
        loc = nearout / key
        loc.mkdir(exist_ok=True)
        high = assigned >= threshold
        # Hard-class and fuzzy-membership agreement required. Zero means excluded.
        comb = np.zeros(mask.shape, dtype=np.uint8)
        comb[valid] = np.where(high, labels, 0)
        save_mask(whole / "high_membership_labels.nii.gz", comb)
        save_mask(loc / "high_membership_labels.nii.gz", np.where(local, comb, 0))
        for i in range(1, 5):
            save_mask(whole / f"cluster_{i}.nii.gz", comb == i)
            save_mask(loc / f"cluster_{i}.nii.gz", (comb == i) & local)
    print(
        f"{s}: agreement after matching {np.mean(matched == baseline_labels):.4f}; high membership >=.8: {np.mean(assigned >= 0.8):.3f}"
    )

# 5: comparison summaries; candidate ROIs retain cluster IDs, not assumed tissue labels.
csvout(summary / "cluster_qmri_statistics.csv", stat_rows)
csvout(summary / "cluster_qmri_histograms.csv", hist_rows)
csvout(summary / "atlas_overlap.csv", overlap_rows)
csvout(summary / "smoothing_agreement.csv", agreement_rows)
csvout(summary / "membership_qc.csv", qc_rows)
csvout(local_out / "LC_neighborhood_counts.csv", local_rows)
print("\nDone:", summary)
print(
    "Check atlas overlap and qMRI distributions before naming GM/WM/CSF. Membership is not a calibrated probability."
)
print(
    "Atlas references were used to construct the ROI; overlap is anatomical QC, not independent ground truth."
)
PY
