#!/usr/bin/env bash
# Test the separately prepared 200 percent expansion of the metric mask.
#
# Requires the expand200pct NIfTI on the expected grid. Keep this sensitivity experiment
# separate from the selected 05 T1w and T2w fit.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/bianciardi/comparisons/syn_large_mask.sh qc
#
# Source in the original export
#     42_Bianciardi-IIT-SyN-Expanded200pct.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../paths.sh" || exit 1

# Stage 42: use the already generated 200%-expanded mask; reuse stage 39 intensities and crop.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
IIT="$ATL/template/IIT"
AVG="$ROOT/group_averages"
OUT="${IIT_REG_OUT:-$ATL/registered_AHEAD_from_IIT}"
LINEAR="$OUT/02_brainstem_linear"
START="$LINEAR/multi/02_similarity"
OLDWORK="$OUT/03_brainstem_SyN"
OLDPREP="$OLDWORK/00_preparation"
ANATOMICAL="$ROOT/atlases/Allen_Ye/resampled_N10/Allen_Ye_4V_union_dilated_2mm_boxclipped_N10.nii.gz"
FOURTH="$ROOT/atlases/Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz"
ANATWORK="$OUT/04_brainstem_SyN_Allen_Ye_4V"
EXPANDED="$ROOT/atlases/Allen_Ye/resampled_N10/Allen_Ye_4V_union_dilated_2mm_boxclipped_expand200pct_N10.nii.gz"
WORK="$OUT/06_brainstem_SyN_Allen_Ye_4V_expanded200pct"
PREP="$WORK/00_preparation"
SIF="$NIGHRES_CONTAINER"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MT="$AVG/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
T1="$IIT/IITmean_t1_256.nii.gz"
T2="$IIT/T2w.nii.gz"
FA="$IIT/FA.nii.gz"
REF="$PREP/R1_raw.nii.gz"
MASK="$PREP/brainstem_metric_mask.nii.gz"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
IDS=(01_T1w_control 02_T2w_focused 03_FA_focused 04_balanced 05_T1w_T2w 06_T2w_FA 07_ventricular_emphasis 08_intermediate 09_pontine_emphasis)
die() {
  echo "ERROR: $*" >&2; exit 1
}
require() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
need() { command -v "$1" >/dev/null || die "Missing command: $1"; }
usage() { cat <<'EOF'
syn_large_mask.sh prepare
syn_large_mask.sh run [01|02|03|04|05|06|07|08|09|all] [additional IDs ...]
syn_large_mask.sh view [mask|T1w|T2w|FA|jacobian|displacement] [all|ID ...]
syn_large_mask.sh qc
syn_large_mask.sh landmarks /absolute/path/landmarks_RAS.csv
Run prepare/run/landmarks in ANTs host environment (outside Apptainer).
View in FSLeyes environment. Run with no arguments for help.
Landmark CSV header: name,iit_x,iit_y,iit_z,ahead_x,ahead_y,ahead_z
Coordinates are physical RAS mm, not voxel indices or ITK LPS.
Completed runs are reused. Incomplete folders are kept; rename to retry.
Requires completed stage 39 preparation. All intensities and crop reused.
view includes old rectangular-mask experiments 04/05/06 and the original anatomical-mask 08.
Uses the existing expanded200pct mask (approximately three times the original volume).
Default run (no IDs) runs only 08.
Do not use cropped warps as validated whole-brain transformations.
EOF
}
ready() {
  [[ -f "$START/.complete" ]] || die "Complete register_brainstem_linear.sh multi similarity first: $START"
  for f in "$R1" "$PD" "$MT" "$MTW" "$T1" "$T2" "$FA" "$ANATOMICAL" "$EXPANDED" "$FOURTH" "$START/forward_transforms.txt"; do require "$f"; done
  mapfile -t LINEAR_CHAIN <"$START/forward_transforms.txt"
  ((${#LINEAR_CHAIN[@]} > 0)) || die 'Empty linear transform chain'
  for f in "${LINEAR_CHAIN[@]}"; do
    [[ "$f" == *.mat ]] || die "Expected linear .mat: $f"
    require "$f"
  done
}
py() {
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside Apptainer'
  require "$SIF"
  local rt
  if command -v singularity >/dev/null; then rt=singularity; elif command -v apptainer >/dev/null; then rt=apptainer; else die 'No Apptainer/Singularity'; fi
  # Bind root and output (including override); landmark file is copied into WORK before reading.
  "$rt" exec --bind "$ROOT:$ROOT" --bind "$OUT:$OUT" "$SIF" python3 -u - "$@" <<'PY'
import csv, json, sys
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
from scipy.ndimage import distance_transform_edt


def load(p, vector=False):
    i = nib.load(str(p))
    q, qc = i.get_qform(coded=True)
    s, sc = i.get_sform(coded=True)
    if (
        (not vector and len(i.shape) != 3)
        or not (qc or sc)
        or not np.isfinite(i.affine).all()
        or abs(np.linalg.det(i.affine[:3, :3])) < 1e-8
    ):
        raise ValueError(f"Invalid geometry: {p}")
    if qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0):
        raise ValueError(f"qform/sform disagree: {p}")
    return i


def same(a, b):
    return a.shape[:3] == b.shape[:3] and np.allclose(a.affine, b.affine, atol=1e-4, rtol=0)


def arr(i):
    return i.get_fdata(dtype=np.float32)


def save(d, ref, p, dtype=np.float32):
    im = nib.Nifti1Image(np.asarray(d, dtype=dtype), ref.affine)
    im.set_qform(ref.affine, code=1)
    im.set_sform(ref.affine, code=1)
    nib.save(im, str(p))


def box(ref, bounds):
    xyz = [ref.affine[i, i] * np.arange(ref.shape[i]) + ref.affine[i, 3] for i in range(3)]
    return [(v >= lo) & (v <= hi) for v, (lo, hi) in zip(xyz, bounds)]


def pct(a):
    return dict(
        zip(
            ["min", "p01", "p05", "median", "p95", "p99", "max"],
            map(float, np.percentile(a, [0, 1, 5, 50, 95, 99, 100])),
        )
    )


def nmi(x, y):
    # Descriptive, same fixed-space samples and fixed edges for all experiments.
    h = np.histogram2d(np.clip(x, 0, 1), np.clip(y, 0, 1), bins=32, range=[[0, 1], [0, 1]])[0]
    p = h / h.sum()

    def entropy(z):
        z = z[z > 0]
        return -np.sum(z * np.log(z))

    j = entropy(p)
    return float((entropy(p.sum(0)) + entropy(p.sum(1))) / j) if j > 0 else None


def norm(d, lo, hi):
    return np.clip((d - lo) / (hi - lo), 0, 1)


mode = sys.argv[1]
if mode == "prepare_anatomical":
    out, old, r1p, pdp, mtp, anatomical, expanded, fourth = map(Path, sys.argv[2:])
    r1, pd, mt, anat, large, vent = map(load, [r1p, pdp, mtp, anatomical, expanded, fourth])
    ref = load(old / "R1_raw.nii.gz")
    if not all(same(r1, i) for i in [pd, mt, anat, large, vent]):
        raise ValueError(
            "Anatomical mask, fourth ventricle and N10 qMRI must share the full AHEAD grid"
        )
    meta = json.loads((old / "preparation.json").read_text())
    sl = tuple(slice(int(a), int(b)) for a, b in meta["crop_slices"])
    # Check crop geometry using headers alone. Image.slicer on a gzipped
    # NIfTI can cause numerous expensive reads/seeks through compressed data.
    if len(sl) != 3 or any(
        s.start < 0 or s.stop > n or s.start >= s.stop for s, n in zip(sl, r1.shape)
    ):
        raise ValueError("Invalid stage 39 crop slices")
    crop_shape = tuple(s.stop - s.start for s in sl)
    crop_affine = r1.affine.copy()
    crop_affine[:3, 3] = nib.affines.apply_affine(r1.affine, [s.start for s in sl])
    if crop_shape != ref.shape or not np.allclose(crop_affine, ref.affine, atol=1e-4, rtol=0):
        raise ValueError("Original stage 39 crop does not match N10 grid")

    def read_full(i, name):
        print(f"Reading {name} (one full-volume decompression)...", flush=True)
        return i.get_fdata(dtype=np.float32, caching="unchanged")

    def read_crop(i, name):
        # Copy the crop so the full array can be released immediately.
        return read_full(i, name)[sl].copy()

    full = read_full(anat, "Allen + Ye + 4V anatomical mask") > 0
    v0 = full[sl].copy()
    if int(v0.sum()) != int(full.sum()):
        raise ValueError("Anatomical ROI extends outside old crop; enlarge domain explicitly")
    del full
    if not v0.any():
        raise ValueError("Empty anatomical mask")
    # Use the exact previously generated mask, rather than a second dilation.
    n0 = int(v0.sum())
    target = 3 * n0
    if n0 != 313218:
        raise ValueError(
            f"Original mask has changed: expected 313218 voxels, got {n0}; inspect before continuing"
        )
    full = read_full(large, "Precomputed 200%-expanded anatomical mask") > 0
    v = full[sl].copy()
    if int(v.sum()) != int(full.sum()):
        raise ValueError("Expanded ROI extends outside stage 39 crop; enlarge domain explicitly")
    del full
    if np.any(v0 & ~v):
        raise ValueError("Expanded mask does not contain the entire original mask")
    if abs(v.sum() / n0 - 3.0) > 0.05:
        raise ValueError(f"Expected approximately triple volume, got {v.sum() / n0:.4f}")
    spacing = nib.affines.voxel_sizes(ref.affine)
    # Retain at least 4 mm between the expanded metric mask and crop faces.
    loc = np.where(v)
    margin = (
        np.array([min(int(a.min()), v.shape[k] - 1 - int(a.max())) for k, a in enumerate(loc)])
        * spacing
    )
    if np.min(margin) < 4:
        raise ValueError(
            f"Expanded mask too close to crop boundary (margin {margin} mm); enlarge stage 39 domain explicitly"
        )
    del loc
    print(
        f"Precomputed expanded mask: {int(v.sum()):,} voxels; volume increase: {100 * (v.sum() / n0 - 1):.2f}%; crop margin: {margin} mm",
        flush=True,
    )
    save(v0, ref, out / "anatomical_mask_original.nii.gz", np.uint8)
    save(v, ref, out / "anatomical_mask_expanded.nii.gz", np.uint8)
    save(v & ~v0, ref, out / "anatomical_mask_added_shell.nii.gz", np.uint8)
    vent_crop = read_crop(vent, "Allen fourth ventricle") > 0
    v4 = v & vent_crop
    if not v4.any():
        raise ValueError("Fourth ventricle does not overlap anatomical mask")
    common = v.copy()
    validity = {}
    for n, i, (lo, hi) in [("R1", r1, (0, 5)), ("PD", pd, (0, 200)), ("MTsat", mt, (-5, 5))]:
        d = read_crop(i, n)
        ok = np.isfinite(d) & (d <= hi) & ((d >= lo) if n == "MTsat" else (d > lo))
        common &= ok
        validity[n] = {
            "excluded_anatomical_voxels": int(np.sum(v & ~ok)),
            "excluded_fourth_ventricle_voxels": int(np.sum(v4 & ~ok)),
        }
    if common.sum() < 10000 or common.sum() < 0.5 * v.sum():
        raise ValueError(f"Insufficient shared metric support: {common.sum()}/{v.sum()}")
    kept4 = int(np.sum(v4 & common))
    if kept4 == 0:
        raise ValueError("All fourth-ventricle voxels excluded by qMRI validity rules")
    save(v4, ref, out / "fourth_ventricle_in_anatomical_mask.nii.gz", np.uint8)
    save(common, ref, out / "brainstem_metric_mask.nii.gz", np.uint8)
    save(v & ~common, ref, out / "excluded_invalid_qmri.nii.gz", np.uint8)
    base_valid = int(np.sum(common & v0))
    effective_increase = float(common.sum() / base_valid - 1) if base_valid else None
    print(
        f"Effective metric voxels: {base_valid:,} -> {int(common.sum()):,}; valid added voxels: {int(np.sum(common & ~v0)):,}",
        flush=True,
    )
    meta.update(
        {
            "original_anatomical_voxels": n0,
            "target_anatomical_voxels": target,
            "expanded_anatomical_voxels": int(v.sum()),
            "requested_volume_increase_fraction": 2.0,
            "achieved_volume_increase_fraction": float(v.sum() / n0 - 1),
            "additional_dilation_radius_mm": None,
            "minimum_crop_margin_mm": float(np.min(margin)),
            "original_effective_voxels": base_valid,
            "effective_volume_increase_fraction": effective_increase,
            "mask_source": str(expanded),
            "original_mask_source": str(anatomical),
            "normalization_source": str(old),
            "metric_bounds_RAS_mm": None,
            "common_voxels": int(common.sum()),
            "metric_voxels_before_validity": int(v.sum()),
            "fourth_ventricle_voxels_before_validity": int(v4.sum()),
            "fourth_ventricle_voxels_retained": kept4,
            "fourth_ventricle_retained_fraction": kept4 / int(v4.sum()),
            "validity_exclusions": validity,
            "note": "Stage 39 crop and normalization unchanged. Expanded anatomical mask replaces rectangular metric support; original qMRI intensity validity rules retained. No coverage-count maps used. This atlas-derived ROI is not independent validation.",
        }
    )
    (out / "preparation.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))
    if kept4 < 0.8 * v4.sum():
        print(
            "WARNING: more than 20% of the fourth ventricle excluded; inspect effective mask before running."
        )
    for n in ["T1w", "T2w", "FA"]:
        print(f"Checking linearly aligned {n} support...", flush=True)
        i = load(old / f"{n}_similarity.nii.gz")
        if not same(i, ref):
            raise ValueError(f"Moving grid mismatch: {n}")
        d = arr(i)
        fraction = float(np.mean((np.isfinite(d) & (d > 0))[common]))
        print(f"{n} positive finite support within new mask: {fraction:.3f}")
        if fraction < 0.5:
            raise ValueError(f"Low moving support: {n}")
elif mode == "qc":
    pre, out, warpp = map(Path, sys.argv[2:])
    ref = load(pre / "R1_raw.nii.gz")
    m = arr(load(pre / "brainstem_metric_mask.nii.gz")) > 0
    w = load(warpp, True)
    j = load(out / "Jacobian.nii.gz")
    if not same(w, ref) or not same(j, ref):
        raise ValueError("Warp/Jacobian grid mismatch")
    d = arr(w)
    d = d.reshape((*ref.shape, -1))
    if d.shape[-1] != 3 or not np.isfinite(d).all():
        raise ValueError("Invalid displacement field")
    mag = np.linalg.norm(d, axis=-1)
    jac = arr(j)
    z = jac[m]
    if not np.isfinite(z).all():
        raise ValueError("Nonfinite Jacobian in metric mask")
    save(mag, ref, out / "displacement_mm.nii.gz")
    q = {
        "experiment": out.name,
        "residual_displacement_mm": pct(mag[m]),
        "residual_jacobian_fixed_to_linear": pct(z),
        "jacobian_nonpositive_voxels": int(np.sum(z <= 0)),
        "jacobian_outside_0.5_2_fraction": float(np.mean((z < 0.5) | (z > 2))),
        "contrast_diagnostics": {},
    }
    fscale = json.loads((pre / "preparation.json").read_text())["fixed_ranges"]
    mscale = json.loads((pre / "moving_ranges.json").read_text())
    for n, f in [("T1w", "R1"), ("T2w", "PD"), ("FA", "MTsat")]:
        before = load(pre / f"{n}_similarity.nii.gz")
        after = load(out / f"{n}_aligned.nii.gz")
        sequential = load(out / f"{n}_sequential_check.nii.gz")
        fixed = load(pre / f"{f}_raw.nii.gz")
        if not all(same(ref, i) for i in [before, after, sequential, fixed]):
            raise ValueError("QC grid mismatch")
        a, b, s, x = [arr(i)[m] for i in [before, after, sequential, fixed]]
        if not all(np.isfinite(i).all() for i in [a, b, s, x]) or min(np.std(b), np.std(s)) < 1e-8:
            raise ValueError(f"Invalid QC intensities: {n}")
        corr = float(np.corrcoef(b, s)[0, 1])
        q["contrast_diagnostics"][n] = {
            "direct_vs_sequential_pearson": corr,
            "direct_vs_sequential_mae": float(np.mean(np.abs(b - s))),
            "nonzero_before_fraction": float(np.mean(a != 0)),
            "nonzero_after_fraction": float(np.mean(b != 0)),
            "nmi_before": nmi(norm(x, *fscale[f]), norm(a, *mscale[n])),
            "nmi_after": nmi(norm(x, *fscale[f]), norm(b, *mscale[n])),
        }
        if corr < 0.9:
            raise ValueError(
                f"Direct versus sequential warp order sanity check failed for {n}: {corr}"
            )
    q["warning"] = (
        "Descriptive QC only; positive Jacobian and NMI increase do not establish anatomical alignment. Jacobian is residual pull-map determinant, not full native-to-AHEAD volume change."
    )
    (out / "qc.json").write_text(json.dumps(q, indent=2) + "\n")
    print(json.dumps(q, indent=2))
    if (
        q["jacobian_nonpositive_voxels"]
        or q["jacobian_outside_0.5_2_fraction"] > 0.05
        or q["residual_displacement_mm"]["p99"] > 5
    ):
        print("WARNING: deformation requires careful review; not a validated transform.")
elif mode == "summary":
    work = Path(sys.argv[2])
    rows = []
    for p in sorted(work.glob("*/qc.json")):
        if not (p.parent / ".complete").exists():
            continue
        q = json.loads(p.read_text())
        d = q["residual_displacement_mm"]
        j = q["residual_jacobian_fixed_to_linear"]
        row = {
            "experiment": q["experiment"],
            "disp_median_mm": d["median"],
            "disp_p95_mm": d["p95"],
            "disp_max_mm": d["max"],
            "jac_min": j["min"],
            "jac_p05": j["p05"],
            "jac_median": j["median"],
            "jac_p95": j["p95"],
            "jac_max": j["max"],
            "jac_nonpositive": q["jacobian_nonpositive_voxels"],
            "jac_outside_0.5_2_fraction": q["jacobian_outside_0.5_2_fraction"],
        }
        for n, v in q["contrast_diagnostics"].items():
            row[f"{n}_NMI_before"] = v["nmi_before"]
            row[f"{n}_NMI_after"] = v["nmi_after"]
            row[f"{n}_direct_seq_r"] = v["direct_vs_sequential_pearson"]
        rows.append(row)
    if not rows:
        print("No completed QC yet")
        sys.exit(0)
    with (work / "comparison.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(
            r["experiment"],
            f"disp median/p95/max = {r['disp_median_mm']:.2f}/{r['disp_p95_mm']:.2f}/{r['disp_max_mm']:.2f} mm; Jacobian p05/median/p95 = {r['jac_p05']:.3f}/{r['jac_median']:.3f}/{r['jac_p95']:.3f}; nonpositive = {r['jac_nonpositive']}",
        )
elif mode == "landmark_input":
    folder, refp, iitp = map(Path, sys.argv[2:])
    ref = load(refp)
    native = load(iitp)
    with (folder / "landmarks_RAS.csv").open() as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError("Supply at least one manually identified landmark pair")
    names = [r["name"] for r in rows]
    if len(set(names)) != len(names) or any(not n for n in names):
        raise ValueError("Landmark names must be unique and nonempty")

    def in_grid(i, v):
        p = nib.affines.apply_affine(np.linalg.inv(i.affine), v)
        return np.all((p >= 0) & (p <= np.array(i.shape) - 1))

    with (folder / "iit_LPS.csv").open("w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["x", "y", "z", "t"])
        for r in rows:
            a = np.array([float(r["iit_" + k]) for k in "xyz"])
            b = np.array([float(r["ahead_" + k]) for k in "xyz"])
            if (
                not np.isfinite(a).all()
                or not np.isfinite(b).all()
                or not in_grid(native, a)
                or not in_grid(ref, b)
            ):
                raise ValueError(f"Landmark outside native or cropped fixed grid: {r['name']}")
            wr.writerow([-a[0], -a[1], a[2], 0])
elif mode == "landmark_baseline_check":
    folder, refp = map(Path, sys.argv[2:])
    ref = load(refp)
    with (folder / "00_similarity_points_LPS.csv").open() as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        ras = [-float(r["x"]), -float(r["y"]), float(r["z"])]
        v = nib.affines.apply_affine(np.linalg.inv(ref.affine), ras)
        if not np.isfinite(v).all() or np.any(v < 2) or np.any(v > np.array(ref.shape) - 3):
            raise ValueError(
                "Linearly aligned landmark outside padded warp interior; check point coordinates or use a larger crop"
            )
elif mode == "landmark_qc":
    folder, refp = map(Path, sys.argv[2:])
    ref = load(refp)
    with (folder / "landmarks_RAS.csv").open() as f:
        truth = list(csv.DictReader(f))
    result = []
    for p in sorted(folder.glob("*_points_LPS.csv")):
        with p.open() as f:
            rows = list(csv.DictReader(f))
        if len(rows) != len(truth):
            raise ValueError(f"Landmark count mismatch: {p}")
        for t, r in zip(truth, rows):
            a = np.array([-float(r["x"]), -float(r["y"]), float(r["z"])])
            b = np.array([float(t["ahead_" + k]) for k in "xyz"])
            vox = nib.affines.apply_affine(np.linalg.inv(ref.affine), a)
            inside = bool(
                np.isfinite(vox).all()
                and np.all(vox >= 0)
                and np.all(vox <= np.array(ref.shape) - 1)
            )
            result.append(
                {
                    "experiment": p.name.replace("_points_LPS.csv", ""),
                    "landmark": t["name"],
                    "predicted_x_RAS": a[0],
                    "predicted_y_RAS": a[1],
                    "predicted_z_RAS": a[2],
                    "TRE_mm": float(np.linalg.norm(a - b)),
                    "inside_crop": inside,
                }
            )
    if not result:
        raise ValueError("No landmark results")
    with (folder / "landmark_errors.csv").open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(result[0]))
        wr.writeheader()
        wr.writerows(result)
    for n in sorted({r["experiment"] for r in result}):
        group = [r for r in result if r["experiment"] == n]
        print(
            n,
            "mean TRE mm:",
            np.mean([r["TRE_mm"] for r in group]),
            "outside crop:",
            sum(not r["inside_crop"] for r in group),
        )
else:
    raise ValueError(mode)
PY
}
prep_ready() {
  [[ -f "$PREP/.complete" ]] || die 'Run prepare first'
  for f in "$REF" "$MASK" "$PREP/anatomical_mask_expanded.nii.gz" "$PREP/moving_ranges.json" "$PREP/preparation.json"; do require "$f"; done
  for n in R1 PD MTsat; do require "$PREP/fixed_${n}_reg.nii.gz"; done
  for n in T1w T2w FA; do
    require "$PREP/moving_${n}_reg.nii.gz"
    require "$PREP/${n}_similarity.nii.gz"
  done
}
prepare() {
  ready
  if [[ -f "$PREP/.complete" ]]; then
    prep_ready
    echo "Reusing $PREP"; return
  fi
  [[ ! -e "$PREP" ]] || die "Incomplete preparation: $PREP; inspect then rename to retry"
  [[ -f "$OLDPREP/.complete" ]] || die "Complete register_brainstem_syn.sh preparation first: $OLDPREP"
  cmp -s "$OLDPREP/linear_transforms.txt" <(printf '%s\n' "${LINEAR_CHAIN[@]}") || die 'Stage 39 initial transform chain differs from stage 38'
  local n f
  local -a copies=(linear_transforms.txt moving_ranges.json)
  for n in R1 PD MTsat MTw; do copies+=("${n}_raw.nii.gz"); done
  for n in R1 PD MTsat; do copies+=("fixed_${n}_reg.nii.gz"); done
  for n in T1w T2w FA; do copies+=("moving_${n}_reg.nii.gz" "${n}_similarity.nii.gz"); done
  for f in "${copies[@]}"; do require "$OLDPREP/$f"; done
  require "$OLDPREP/preparation.json"
  mkdir -p "$PREP"
  for f in "${copies[@]}"; do cp --reflink=auto -p "$OLDPREP/$f" "$PREP/$f"; done
  py prepare_anatomical "$PREP" "$OLDPREP" "$R1" "$PD" "$MT" "$ANATOMICAL" "$EXPANDED" "$FOURTH" | tee "$PREP/preparation.log"
  touch "$PREP/.complete"
}
check_chain() {
  cmp -s "$PREP/linear_transforms.txt" <(printf '%s\n' "${LINEAR_CHAIN[@]}") || die 'Linear transform list changed since preparation; use a fresh work directory'
}
select_ids() {
  SELECTED=()
  local id n found
  if (($# == 0)) || [[ "$1" == all ]]; then
    SELECTED=("${IDS[@]}"); return
  fi
  for id in "$@"; do
    found=0
    for n in "${IDS[@]}"; do if [[ "$id" == "${n:0:2}" || "$id" == "$n" ]]; then
      SELECTED+=("$n")
      found=1; break
    fi; done
    ((found)) || die "Unknown experiment: $id"
  done
}
run_one() {
  local name="$1" dest="$WORK/$1" n src t warp inverse i
  local -a weights=() metrics=() ts=() warps=() invs=()
  if [[ -f "$dest/.complete" ]]; then
    require "$dest/qc.json"
    require "$dest/forward_transforms.txt"
    for n in T1w T2w FA; do require "$dest/${n}_aligned.nii.gz"; done
    echo "Reusing $dest"; return
  fi
  [[ ! -e "$dest" ]] || die "Incomplete experiment: $dest; inspect log and rename before retry"
  case "$name" in 01_*) weights=(1 0 0) ;; 02_*) weights=(.25 .75 0) ;; 03_*) weights=(.25 0 .75) ;; 04_*) weights=(.333333 .333333 .333333) ;; 05_*) weights=(.5 .5 0) ;; 06_*) weights=(0 .5 .5) ;; 07_*) weights=(.375 .5 .125) ;; 08_*) weights=(.25 .5 .25) ;; 09_*) weights=(.125 .5 .375) ;; *) die "Unknown experiment $name" ;; esac
  local -a fixed=(R1 PD MTsat) moving=(T1w T2w FA)
  for i in 0 1 2; do
    [[ "${weights[i]}" == 0 ]] && continue
    metrics+=(--metric "MI[$PREP/fixed_${fixed[i]}_reg.nii.gz,$PREP/moving_${moving[i]}_reg.nii.gz,${weights[i]},32,None,1]")
  done
  mkdir -p "$dest"
  local -a cmd=(antsRegistration -d 3 --float 1 --verbose 1 --random-seed 12345 --output "[$dest/syn_]" --interpolation Linear --use-histogram-matching 0 --transform 'SyN[0.10,3,0]' "${metrics[@]}" --convergence '[100x70x40,1e-6,10]' --shrink-factors 4x2x1 --smoothing-sigmas 2x1x0mm --masks "[$MASK,NULL]" --collapse-output-transforms 1 --write-composite-transform 0)
  printf '%q ' "${cmd[@]}" >"$dest/command.sh"
  printf '\n' >>"$dest/command.sh"
  "${cmd[@]}" 2>&1 | tee "$dest/registration.log"
  shopt -s nullglob
  warps=("$dest"/syn_*Warp.nii.gz)
  invs=("$dest"/syn_*InverseWarp.nii.gz)
  shopt -u nullglob
  # *Warp also matches InverseWarp; require exactly one of each after filtering.
  local -a fw=()
  for t in "${warps[@]}"; do [[ "$t" == *InverseWarp.nii.gz ]] || fw+=("$t"); done
  ((${#fw[@]} == 1 && ${#invs[@]} == 1)) || die "Unexpected SyN outputs in $dest"
  warp="${fw[0]}"
  inverse="${invs[0]}"
  require "$warp"
  require "$inverse"
  printf '%s\n' "$warp" "${LINEAR_CHAIN[@]}" >"$dest/forward_transforms.txt"
  printf '%s\n' "$inverse" >"$dest/inverse_residual_warp.txt"
  ts=(-t "$warp")
  for t in "${LINEAR_CHAIN[@]}"; do ts+=(-t "$t"); done
  for n in T1w T2w FA; do
    case "$n" in T1w) src="$T1" ;; T2w) src="$T2" ;; FA) src="$FA" ;; esac
    antsApplyTransforms -d 3 --float 1 -i "$src" -r "$REF" -o "$dest/${n}_aligned.nii.gz" -n Linear "${ts[@]}"
    antsApplyTransforms -d 3 --float 1 -i "$PREP/${n}_similarity.nii.gz" -r "$REF" -o "$dest/${n}_sequential_check.nii.gz" -n Linear -t "$warp"
  done
  CreateJacobianDeterminantImage 3 "$warp" "$dest/Jacobian.nii.gz" 0 1
  py qc "$PREP" "$dest" "$warp" | tee "$dest/qc.log"
  touch "$dest/.complete"
  echo "Completed $dest"
}
run() {
  need antsRegistration
  need antsApplyTransforms
  need CreateJacobianDeterminantImage
  if (($# == 0)); then set -- 08; fi
  select_ids "$@"
  prepare
  check_chain
  local name
  for name in "${SELECTED[@]}"; do run_one "$name"; done
  py summary "$WORK"
}
view() {
  need fsleyes
  prep_ready
  local contrast="${1:-T1w}"
  (($# == 0)) || shift
  select_ids "$@"
  local -a args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 1600 -yz 1600 -zz 1600)
  local fixed lo hi flo fhi n path count=0
  case "$contrast" in
    T1w | t1w)
      contrast=T1w
      fixed=R1
      lo=0
      hi=1.7
      flo=.1
      fhi=1.25
      ;;
    T2w | t2w)
      contrast=T2w
      fixed=PD
      lo=0
      hi=1200
      flo=0
      fhi=150
      ;;
    FA | fa)
      contrast=FA
      fixed=MTsat
      lo=0
      hi=.8
      flo=0
      fhi=1.5
      ;;
    mask | jacobian | displacement)
      fixed=R1
      flo=.1
      fhi=1.25
      ;;
    *) die 'Choose mask, T1w, T2w, FA, jacobian, displacement' ;; esac
  args+=("$PREP/${fixed}_raw.nii.gz" -n "N10 $fixed | fixed 0.5 mm" -dr "$flo" "$fhi")
  [[ "$fixed" == R1 ]] || args+=("$PREP/R1_raw.nii.gz" -n 'N10 R1' -dr .1 1.25 -d)
  [[ "$fixed" == PD ]] || args+=("$PREP/PD_raw.nii.gz" -n 'N10 PD' -dr 0 150 -d)
  [[ "$fixed" == MTsat ]] || args+=("$PREP/MTsat_raw.nii.gz" -n 'N10 MTsat' -dr 0 1.5 -d)
  args+=("$PREP/MTw_raw.nii.gz" -n 'N10 MTw echo 1' -dr 750 950 -d)
  if [[ "$contrast" == mask ]]; then
    args+=("$PREP/anatomical_mask_original.nii.gz" -n 'Allen + Ye + 4V | original' -ot mask -mc 0 1 0 -t .5 1 -a 25 -d)
    args+=("$PREP/anatomical_mask_expanded.nii.gz" -n 'Allen + Ye + 4V | expanded ~200% volume' -ot mask -mc 0 .8 1 -t .5 1 -a 25 -d)
    args+=("$PREP/anatomical_mask_added_shell.nii.gz" -n 'Added shell before validity filtering' -ot mask -mc 1 .5 0 -t .5 1 -a 40 -d)
    args+=("$MASK" -n 'Expanded | effective metric mask' -ot mask -mc 0 .8 1 -t .5 1 -a 25)
    if [[ -s "$ANATWORK/00_preparation/brainstem_metric_mask.nii.gz" ]]; then args+=("$ANATWORK/00_preparation/brainstem_metric_mask.nii.gz" -n 'Previous anatomical | effective metric mask' -ot mask -mc 0 1 0 -t .5 1 -a 25 -d); fi
    args+=("$PREP/excluded_invalid_qmri.nii.gz" -n 'Excluded invalid qMRI' -ot mask -mc 1 0 0 -t .5 1 -a 55 -d)
    args+=("$PREP/fourth_ventricle_in_anatomical_mask.nii.gz" -n 'Allen fourth ventricle | within anatomical mask' -ot mask -mc 0 .6 1 -t .5 1 -a 45 -d)
    if [[ -s "$OLDPREP/brainstem_metric_mask.nii.gz" ]]; then args+=("$OLDPREP/brainstem_metric_mask.nii.gz" -n 'Previous rectangular metric support' -ot mask -mc 1 1 0 -t .5 1 -a 20 -d); fi
  else
    if [[ "$contrast" == T1w || "$contrast" == T2w || "$contrast" == FA ]]; then args+=("$PREP/${contrast}_similarity.nii.gz" -n "Linear similarity | $contrast" -dr "$lo" "$hi" -d); fi
    if [[ "$contrast" == T1w || "$contrast" == T2w || "$contrast" == FA ]]; then
      path="$ANATWORK/08_intermediate/${contrast}_aligned.nii.gz"
      if [[ -f "$ANATWORK/08_intermediate/.complete" && -s "$path" ]]; then args+=("$path" -n "ORIGINAL ANAT mask | 08 | $contrast" -dr "$lo" "$hi" -d); fi
      path="$OUT/05_brainstem_SyN_Allen_Ye_4V_expanded33pct/08_intermediate/${contrast}_aligned.nii.gz"
      if [[ -f "$OUT/05_brainstem_SyN_Allen_Ye_4V_expanded33pct/08_intermediate/.complete" && -s "$path" ]]; then args+=("$path" -n "EXPANDED 33% | 08 | $contrast" -dr "$lo" "$hi" -d); fi
      for n in 04_balanced 05_T1w_T2w 06_T2w_FA; do
        path="$OLDWORK/$n/${contrast}_aligned.nii.gz"
        if [[ -f "$OLDWORK/$n/.complete" && -s "$path" ]]; then args+=("$path" -n "OLD mask | $n | $contrast" -dr "$lo" "$hi" -d); fi
      done
    fi
    for n in "${SELECTED[@]}"; do
      [[ -f "$WORK/$n/.complete" ]] || continue
      case "$contrast" in
        jacobian)
          path="$WORK/$n/Jacobian.nii.gz"
          require "$path"
          args+=("$path" -n "$n | residual Jacobian" -cm red-yellow -dr .5 2 -a 65 -d)
          ;;
        displacement)
          path="$WORK/$n/displacement_mm.nii.gz"
          require "$path"
          args+=("$path" -n "$n | displacement mm" -cm hot -dr 0 5 -a 65 -d)
          ;;
        *)
          path="$WORK/$n/${contrast}_aligned.nii.gz"
          require "$path"
          args+=("$path" -n "EXPANDED 200% | $n | $contrast" -dr "$lo" "$hi" -d)
          ;;
      esac
      ((count += 1))
    done
    ((count > 0)) || echo 'No selected completed SyN experiments yet'
    args+=("$MASK" -n 'Expanded | effective metric mask' -ot mask -mc 0 1 0 -t .5 1 -a 25 -d)
  fi
  fsleyes "${args[@]}" &
}
landmarks() {
  ready
  prep_ready
  check_chain
  need antsApplyTransformsToPoints
  local input="${1:-}"
  [[ -n "$input" ]] || die 'Provide landmarks_RAS.csv'
  require "$input"
  local dest
  dest=$(mktemp -d "$WORK/landmarks_$(date +%Y%m%d_%H%M%S)_XXXXXX")
  cp "$input" "$dest/landmarks_RAS.csv"
  py landmark_input "$dest" "$REF" "$T1"
  local -a invlinear=()
  local i name iw
  for ((i = ${#LINEAR_CHAIN[@]} - 1; i >= 0; i--)); do invlinear+=(-t "[${LINEAR_CHAIN[i]},1]"); done
  # Native IIT point -> AHEAD: reverse/invert the image-forward chain.
  antsApplyTransformsToPoints -d 3 -i "$dest/iit_LPS.csv" -o "$dest/00_similarity_points_LPS.csv" "${invlinear[@]}"
  py landmark_baseline_check "$dest" "$REF"
  for name in "${IDS[@]}"; do
    [[ -f "$WORK/$name/.complete" ]] || continue
    iw=$(cat "$WORK/$name/inverse_residual_warp.txt")
    require "$iw"
    antsApplyTransformsToPoints -d 3 -i "$dest/iit_LPS.csv" -o "$dest/${name}_points_LPS.csv" "${invlinear[@]}" -t "$iw"
  done
  py landmark_qc "$dest" "$REF"
  echo "Landmark QC: $dest/landmark_errors.csv"
}
case "${1:-help}" in prepare) prepare ;; run)
  shift
  run "$@"
  ;;
view)
  shift
  view "$@"
  ;;
qc)
  [[ -d "$WORK" ]] || die 'No work directory'
  py summary "$WORK"
  ;;
landmarks)
  shift
  landmarks "$@"
  ;;
help | -h | --help) usage ;; *)
  usage; exit 2
  ;;
esac
