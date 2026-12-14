#!/usr/bin/env bash
# Evaluate local SyN fits for the Edlow 2009c atlas.
#
# Inspect the registration and deformation reports before projection. The selected
# experiment is 03_T1w_PDw. Preserve the native-to-AHEAD transform chain.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/edlow/register_brainstem_syn.sh qc
#
# Source in the original export
#     50_Edlow-2009c-Brainstem-SyN.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Stage 50: residual Edlow SyN after stage 49 multicontrast regional similarity.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Edlow"
TPL=MNI152NLin2009cAsym
SRC="$ATL/template/$TPL"
AVG="$ROOT/group_averages"
OUT="${EDLOW_REG_OUT:-$ATL/registered_AHEAD_from_2009c}"
LINEAR="$OUT/02_brainstem_linear"
START="$LINEAR/multi/02_similarity"
OLDMASK="$LINEAR/00_preparation/brainstem_metric_mask.nii.gz"
WORK="$OUT/03_brainstem_SyN"
PREP="$WORK/00_preparation"
SIF="$NIGHRES_CONTAINER"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
T1="$SRC/tpl-${TPL}_res-01_desc-brain_T1w.nii.gz"
T2="$OUT/00_reference_QC/2009c_T2w_brain.nii.gz"
PDW="$OUT/00_reference_QC/2009c_PDw_brain.nii.gz"
XFM="$SRC/tpl-${TPL}_from-MNI152NLin6Asym_mode-image_xfm.h5"
RAW="$ATL/raw/AAN_LC_MNI152_1mm_v2p0.nii"
REF="$PREP/R1_raw.nii.gz"
MASK="$PREP/brainstem_metric_mask.nii.gz"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
IDS=(01_T1w_control 02_T1w_T2w 03_T1w_PDw 04_three_contrasts)
die() {
  echo "ERROR: $*" >&2; exit 1
}
require() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
need() { command -v "$1" >/dev/null || die "Missing command: $1"; }
usage() { cat <<'EOF'
register_brainstem_syn.sh prepare
register_brainstem_syn.sh run [01|02|03|04|all] [additional IDs ...]
register_brainstem_syn.sh view [mask|T1w|T2w|PDw|LC|jacobian|displacement] [all|ID ...]
register_brainstem_syn.sh qc
Run prepare/run/qc in ANTs host environment (outside Apptainer).
View in FSLeyes environment. No arguments: help.
Completed runs are reused. Incomplete folders are kept; rename to retry.
Cropped warps and LC QC projections are not validated whole-brain transforms.
EOF
}
ready() {
  [[ -f "$START/.complete" ]] || die "Complete register_brainstem_linear.sh multi similarity first: $START"
  for f in "$R1" "$PD" "$MTW" "$T1" "$T2" "$PDW" "$XFM" "$RAW" "$OLDMASK" "$START/forward_transforms.txt"; do require "$f"; done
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
  # Bind root and output (including override).
  "$rt" exec --bind "$ROOT:$ROOT" --bind "$OUT:$OUT" "$SIF" python3 -u - "$@" <<'PY'
import csv, json, sys
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to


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
if mode == "prepare":
    out, r1p, pdp, mtwp, oldmask = map(Path, sys.argv[2:])
    r1, pd, mtw = map(load, [r1p, pdp, mtwp])
    if not all(same(r1, i) for i in [pd, mtw]):
        raise ValueError("N10 grids do not match")
    if not np.allclose(
        nib.affines.voxel_sizes(r1.affine), 0.5, atol=1e-4, rtol=0
    ) or not np.allclose(r1.affine[:3, :3], np.diag(np.diag(r1.affine[:3, :3])), atol=1e-4, rtol=0):
        raise ValueError("Expected axis-aligned native 0.5 mm N10 grid")
    domain = [(-38, 38), (-85, 5), (-75, 25)]
    region = [(-23, 23), (-67, -12), (-55, 8)]
    indices = [np.flatnonzero(v) for v in box(r1, domain)]
    if any(len(v) == 0 for v in indices):
        raise ValueError("Crop is outside fixed image")
    sl = tuple(slice(v.min(), v.max() + 1) for v in indices)
    ref = r1.slicer[sl]
    # Crop uses original voxel indices, retaining physical origin/orientation and resolution.
    maps = {n: arr(i.slicer[sl]) for n, i in [("R1", r1), ("PD", pd), ("MTw", mtw)]}
    a, b, c = box(ref, region)
    regionmask = a[:, None, None] & b[None, :, None] & c[None, None, :]
    inherited = arr(resample_from_to(load(oldmask), (ref.shape, ref.affine), order=0)) > 0.5
    v = regionmask & inherited
    common = v.copy()
    ranges = {"R1": (0, 5), "PD": (0, 200)}
    validity = {}
    for n, (lo, hi) in ranges.items():
        d = maps[n]
        ok = np.isfinite(d) & (d <= hi) & (d > lo)
        validity[n] = ok
        common &= ok
    if common.sum() < 10000 or common.sum() < 0.5 * v.sum():
        raise ValueError(f"Insufficient shared metric support: {common.sum()}/{v.sum()}")
    save(common, ref, out / "brainstem_metric_mask.nii.gz", np.uint8)
    meta = {
        "grid_shape": list(ref.shape),
        "affine_RAS_mm": ref.affine.tolist(),
        "domain_bounds_RAS_mm": domain,
        "metric_bounds_RAS_mm": region,
        "crop_slices": [[int(s.start), int(s.stop)] for s in sl],
        "common_voxels": int(common.sum()),
        "metric_voxels_before_validity": int(v.sum()),
        "fixed_ranges": {},
        "note": "Previous brainstem support resampled nearest neighbor; no coverage-count maps used. Invalid values in optimization inputs set to zero.",
    }
    for n, d in maps.items():
        save(np.where(np.isfinite(d), d, 0), ref, out / f"{n}_raw.nii.gz")
        if n == "MTw":
            continue
        lo, hi = np.percentile(d[common], [1, 99])
        if not hi > lo:
            raise ValueError(f"Degenerate fixed contrast {n}")
        save(np.where(validity[n], norm(d, lo, hi), 0), ref, out / f"fixed_{n}_reg.nii.gz")
        meta["fixed_ranges"][n] = [float(lo), float(hi)]
    (out / "preparation.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))
elif mode == "moving":
    out = Path(sys.argv[2])
    ref = load(out / "R1_raw.nii.gz")
    mask = arr(load(out / "brainstem_metric_mask.nii.gz")) > 0
    scales = {}
    for n in ["T1w", "T2w", "PDw"]:
        i = load(out / f"{n}_similarity.nii.gz")
        if not same(ref, i):
            raise ValueError(f"Moving grid mismatch: {n}")
        d = arr(i)
        ok = np.isfinite(d) & (d > 0)
        sample = d[mask & ok]
        if sample.size < 0.5 * mask.sum():
            raise ValueError(f"Low moving coverage in ROI: {n}")
        lo, hi = np.percentile(sample, [1, 99])
        if not hi > lo:
            raise ValueError(f"Degenerate moving contrast {n}")
        save(np.where(ok, norm(d, lo, hi), 0), ref, out / f"moving_{n}_reg.nii.gz")
        scales[n] = [float(lo), float(hi)]
    (out / "moving_ranges.json").write_text(json.dumps(scales, indent=2) + "\n")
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
    for n, f in [("T1w", "R1"), ("T2w", "PD"), ("PDw", "PD")]:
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
elif mode == "lc_qc":
    pre, out = map(Path, sys.argv[2:])
    ref = load(pre / "R1_raw.nii.gz")
    im = load(out / "Edlow_LC_QC_crop.nii.gz")
    if not same(ref, im):
        raise ValueError("LC crop geometry mismatch")
    d = arr(im)
    valid = np.isfinite(d)
    if not valid.all() or not np.allclose(d, np.round(d), atol=1e-5):
        raise ValueError("Invalid categorical LC")
    vox = np.argwhere(d > 0)
    if not len(vox):
        raise ValueError("LC projection empty")
    edge = np.any((vox < 4) | (vox >= np.array(ref.shape) - 4), axis=1)
    q = {
        "voxels": int(len(vox)),
        "volume_mm3": float(len(vox) * 0.125),
        "within_2mm_crop_boundary": int(edge.sum()),
        "label_values": np.unique(d[d > 0]).tolist(),
    }
    (out / "lc_qc.json").write_text(json.dumps(q, indent=2) + "\n")
    print(json.dumps(q, indent=2))
    if edge.any():
        print("WARNING: LC may be truncated at crop boundary")
else:
    raise ValueError(mode)
PY
}
prep_ready() {
  [[ -f "$PREP/.complete" ]] || die 'Run prepare first'
  for f in "$REF" "$MASK" "$PREP/moving_ranges.json" "$PREP/preparation.json" "$PREP/Edlow_LC_QC_crop.nii.gz" "$PREP/transform_hashes.sha256"; do require "$f"; done
  for n in R1 PD; do require "$PREP/fixed_${n}_reg.nii.gz"; done
  for n in T1w T2w PDw; do
    require "$PREP/moving_${n}_reg.nii.gz"
    require "$PREP/${n}_similarity.nii.gz"
  done
}
prepare() {
  ready
  need antsApplyTransforms
  if [[ -f "$PREP/.complete" ]]; then
    prep_ready
    echo "Reusing $PREP"; return
  fi
  [[ ! -e "$PREP" ]] || die "Incomplete preparation: $PREP; inspect then rename to retry"
  mkdir -p "$PREP"
  py prepare "$PREP" "$R1" "$PD" "$MTW" "$OLDMASK" | tee "$PREP/preparation.log"
  local -a ts=()
  local t n src
  for t in "${LINEAR_CHAIN[@]}"; do ts+=(-t "$t"); done
  printf '%s\n' "${LINEAR_CHAIN[@]}" >"$PREP/linear_transforms.txt"
  for n in T1w T2w PDw; do
    case "$n" in T1w) src="$T1" ;; T2w) src="$T2" ;; PDw) src="$PDW" ;; esac
    antsApplyTransforms -d 3 --float 1 -i "$src" -r "$REF" -o "$PREP/${n}_similarity.nii.gz" -n Linear "${ts[@]}"
  done
  py moving "$PREP" | tee -a "$PREP/preparation.log"
  antsApplyTransforms -d 3 --float 1 -i "$RAW" -r "$REF" -o "$PREP/Edlow_LC_QC_crop.nii.gz" -n GenericLabel "${ts[@]}" -t "$XFM"
  py lc_qc "$PREP" "$PREP" | tee -a "$PREP/preparation.log"
  sha256sum "${LINEAR_CHAIN[@]}" "$XFM" >"$PREP/transform_hashes.sha256"
  touch "$PREP/.complete"
}
check_chain() {
  cmp -s "$PREP/linear_transforms.txt" <(printf '%s\n' "${LINEAR_CHAIN[@]}") || die 'Linear transform list changed since preparation; use a fresh work directory'
  sha256sum -c "$PREP/transform_hashes.sha256" || die 'Transform contents changed since preparation'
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
    require "$dest/forward_transforms_original_Edlow.txt"
    require "$dest/Edlow_LC_QC_crop.nii.gz"
    for n in T1w T2w PDw; do require "$dest/${n}_aligned.nii.gz"; done
    echo "Reusing $dest"; return
  fi
  [[ ! -e "$dest" ]] || die "Incomplete experiment: $dest; inspect log and rename before retry"
  case "$name" in 01_*) weights=(1 0 0) ;; 02_*) weights=(.5 .5 0) ;; 03_*) weights=(.5 0 .5) ;; 04_*) weights=(.5 .25 .25) ;; esac
  local -a fixed=(R1 PD PD) moving=(T1w T2w PDw)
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
  for n in T1w T2w PDw; do
    case "$n" in T1w) src="$T1" ;; T2w) src="$T2" ;; PDw) src="$PDW" ;; esac
    antsApplyTransforms -d 3 --float 1 -i "$src" -r "$REF" -o "$dest/${n}_aligned.nii.gz" -n Linear "${ts[@]}"
    antsApplyTransforms -d 3 --float 1 -i "$PREP/${n}_similarity.nii.gz" -r "$REF" -o "$dest/${n}_sequential_check.nii.gz" -n Linear -t "$warp"
  done
  CreateJacobianDeterminantImage 3 "$warp" "$dest/Jacobian.nii.gz" 0 1
  py qc "$PREP" "$dest" "$warp" | tee "$dest/qc.log"
  printf '%s\n' "$warp" "${LINEAR_CHAIN[@]}" "$XFM" >"$dest/forward_transforms_original_Edlow.txt"
  antsApplyTransforms -d 3 --float 1 -i "$RAW" -r "$REF" -o "$dest/Edlow_LC_QC_crop.nii.gz" -n GenericLabel "${ts[@]}" -t "$XFM"
  py lc_qc "$PREP" "$dest" | tee -a "$dest/qc.log"
  touch "$dest/.complete"
  echo "Completed $dest"
}
run() {
  need antsRegistration
  need antsApplyTransforms
  need CreateJacobianDeterminantImage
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
  local -a args=(-s default -hc -wl 0 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800)
  local n path fixed lo hi flo fhi count=0
  case "$contrast" in
    T1w)
      fixed=R1
      flo=.1
      fhi=.75
      ;;
    T2w | PDw)
      fixed=PD
      flo=0
      fhi=170
      ;;
    LC | lc)
      contrast=LC
      fixed=MTw
      flo=750
      fhi=950
      args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
      ;;
    mask | jacobian | displacement)
      fixed=R1
      flo=.1
      fhi=.75
      ;;
    *) die 'Choose mask, T1w, T2w, PDw, LC, jacobian, displacement' ;; esac
  args+=("$PREP/${fixed}_raw.nii.gz" -n "N10 $fixed | fixed 0.5 mm crop" -dr "$flo" "$fhi")
  [[ "$fixed" == R1 ]] || args+=("$PREP/R1_raw.nii.gz" -n 'N10 R1' -dr .1 .75 -d)
  [[ "$fixed" == PD ]] || args+=("$PREP/PD_raw.nii.gz" -n 'N10 PD' -dr 0 170 -d)
  [[ "$fixed" == MTw ]] || args+=("$PREP/MTw_raw.nii.gz" -n 'N10 MTw echo 1' -dr 750 950 -d)
  if [[ "$contrast" == mask ]]; then
    args+=("$MASK" -n 'SyN metric mask' -ot mask -mc 0 1 0 -t .5 1 -a 25)
  else
    case "$contrast" in
      T1w | T2w | PDw)
        require "$LINEAR/00_preparation/display_ranges.tsv"
        read -r lo hi < <(awk -v c="$contrast" '$1==c {print $2,$3}' "$LINEAR/00_preparation/display_ranges.tsv")
        args+=("$PREP/${contrast}_similarity.nii.gz" -n "Linear similarity | $contrast" -dr "$lo" "$hi" -d)
        ;;
      LC) args+=("$PREP/Edlow_LC_QC_crop.nii.gz" -n 'Linear similarity | LC' -ot mask -mc .16 .53 .87 -t .5 100000 -a 65 -d) ;;
    esac
    for n in "${SELECTED[@]}"; do
      [[ -f "$WORK/$n/.complete" ]] || continue
      case "$contrast" in
        LC)
          path="$WORK/$n/Edlow_LC_QC_crop.nii.gz"
          require "$path"
          args+=("$path" -n "$n | LC" -ot mask -mc .16 .53 .87 -t .5 100000 -a 65 -d)
          ;;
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
          args+=("$path" -n "$n | $contrast" -dr "$lo" "$hi" -d)
          ;;
      esac
      ((count += 1))
    done
    ((count > 0)) || echo 'No selected completed SyN experiments yet'
    args+=("$MASK" -n 'SyN metric mask' -ot mask -mc 0 1 0 -t .5 1 -a 25 -d)
  fi
  fsleyes "${args[@]}" &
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
help | -h | --help) usage ;; *)
  usage; exit 2
  ;;
esac
