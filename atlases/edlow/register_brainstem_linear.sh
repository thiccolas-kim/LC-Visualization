#!/usr/bin/env bash
# Fit regional Edlow transforms on a shared brainstem crop.
#
# Run prepare after the global fit. The linear comparison includes similarity initialization
# used by the downstream SyN experiments.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/edlow/register_brainstem_linear.sh help
#
# Source in the original export
#     49_Edlow-2009c-Brainstem-Linear.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Stage 49: Edlow 2009c regional linear registration; starts from register_global_rigid.sh only.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Edlow"
TPL=MNI152NLin2009cAsym
SRC="$ATL/template/$TPL"
AVG="$ROOT/group_averages"
OUT="${EDLOW_REG_OUT:-$ATL/registered_AHEAD_from_2009c}"
FIX="$OUT/00_reference_QC/AHEAD_R1_brain_1mm.nii.gz"
GLOBAL="$OUT/01_global_rigid"
G="$GLOBAL/2009c_to_AHEAD_0GenericAffine.mat"
WORK="$OUT/02_brainstem_linear"
PREP="$WORK/00_preparation"
SIF="$NIGHRES_CONTAINER"
T1="$SRC/tpl-${TPL}_res-01_desc-brain_T1w.nii.gz"
T2="$OUT/00_reference_QC/2009c_T2w_brain.nii.gz"
PDW="$OUT/00_reference_QC/2009c_PDw_brain.nii.gz"
XFM="$SRC/tpl-${TPL}_from-MNI152NLin6Asym_mode-image_xfm.h5"
RAW="$ATL/raw/AAN_LC_MNI152_1mm_v2p0.nii"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
MASK="$PREP/brainstem_metric_mask.nii.gz"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
require() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
need() { command -v "$1" >/dev/null || die "Missing command: $1"; }
usage() { cat <<'USAGE'
Usage: register_brainstem_linear.sh MODE [ARGS]
  prepare                 Build shared 1 mm fixed-space metric mask and contrasts.
  run [all|t1|multi] [rigid|similarity|affine|all]
                          Run selected branches up to selected stage (default all similarity).
                          Completed stages are reused; partial stages are NOT overwritten.
  view mask               Inspect metric mask on fixed MRI.
  view [T1w|T2w|PDw|LC]  Compare all completed regional results (default T1w).
  help                    This message.
ANTs modes: SCWRAP ants latest, outside Apptainer. View modes: FSL environment.
Overrides: LC_DISPLAY_ROOT, EDLOW_REG_OUT, NIGHRES_CONTAINER, ANTS_THREADS.
No raw data, previous global rigid, atlas labels, or shared LUT are changed.
USAGE
}
ready() {
  [[ -f "$GLOBAL/.complete" ]] || die 'Complete register_global_rigid.sh global rigid first'
  for p in "$FIX" "$G" "$RAW" "$XFM" "$T1" "$T2" "$PDW" "$R1" "$PD" "$GLOBAL/T1w_rigid.nii.gz" "$GLOBAL/T2w_rigid.nii.gz" "$GLOBAL/PDw_rigid.nii.gz"; do require "$p"; done
}
py() {
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside Apptainer'
  require "$SIF"
  local rt
  if command -v singularity >/dev/null; then rt=singularity; elif command -v apptainer >/dev/null; then rt=apptainer; else die 'No Apptainer/Singularity'; fi
  "$rt" exec --bind "$ROOT:$ROOT" --bind "$OUT:$OUT" "$SIF" python3 -u - "$@" <<'PY'
import sys, json, csv
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
from scipy import ndimage as ndi
from scipy.io import loadmat


def load(p):
    im = nib.load(str(p))
    q, qc = im.get_qform(coded=True)
    s, sc = im.get_sform(coded=True)
    if (
        len(im.shape) != 3
        or not (qc or sc)
        or not np.isfinite(im.affine).all()
        or abs(np.linalg.det(im.affine[:3, :3])) < 1e-8
    ):
        raise ValueError(f"Bad image geometry: {p}")
    if qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0):
        raise ValueError(f"qform/sform disagree: {p}")
    return im


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-4, rtol=0)


def arr(im):
    return im.get_fdata(dtype=np.float32)


def save(x, ref, p, dtype=np.float32):
    im = nib.Nifti1Image(np.asarray(x, dtype=dtype), ref.affine)
    im.set_qform(ref.affine, code=1)
    im.set_sform(ref.affine, code=1)
    nib.save(im, str(p))


def resamp(x, im, ref):
    return arr(resample_from_to(nib.Nifti1Image(x, im.affine), (ref.shape, ref.affine), order=1))


def matrix(p):
    m = loadmat(str(p))
    a = [
        np.asarray(v).ravel()
        for k, v in m.items()
        if "AffineTransform" in k or "MatrixOffsetTransformBase" in k
    ]
    if len(a) != 1 or a[0].size != 12:
        raise ValueError(f"Expected collapsed 12-parameter ITK affine in {p}; keys={list(m)}")
    a = a[0]
    c = np.asarray(m["fixed"]).ravel()[:3]
    M = a[:9].reshape(3, 3)
    t = a[9:12]
    H = np.eye(4)
    H[:3, :3] = M
    H[:3, 3] = t + c - M @ c
    return H


def info(H):
    M = H[:3, :3]
    sv = np.linalg.svd(M, compute_uv=False)
    det = np.linalg.det(M)
    # Polar stretch matrix: off-diagonal terms are a descriptive shear indicator.
    _, s, V = np.linalg.svd(M)
    stretch = V.T @ np.diag(s) @ V
    return {
        "det_fixed_to_moving": float(det),
        "singular_values_fixed_to_moving": sv.tolist(),
        "singular_values_moving_to_fixed": (1 / sv[::-1]).tolist(),
        "anisotropy_ratio": float(sv.max() / sv.min()),
        "max_abs_offdiag_polar_stretch": float(np.max(np.abs(stretch - np.diag(np.diag(stretch))))),
        "matrix_LPS_fixed_to_moving": H.tolist(),
    }


mode = sys.argv[1]
if mode == "prepare":
    out, fixpath, r1path, pdpath, globaldir = map(Path, sys.argv[2:])
    ref = load(fixpath)
    vox = nib.affines.voxel_sizes(ref.affine)
    if not np.allclose(vox, 1, atol=1e-4, rtol=0) or not np.allclose(
        ref.affine[:3, :3], np.diag(np.diag(ref.affine[:3, :3])), atol=1e-4, rtol=0
    ):
        raise ValueError("Expected axis-aligned 1 mm reference from register_global_rigid.sh")
    r1, pd = map(load, [r1path, pdpath])
    if not same(r1, pd):
        raise ValueError("N10 grids differ")
    for n in ["T1w", "T2w", "PDw"]:
        if not same(ref, load(globaldir / f"{n}_rigid.nii.gz")):
            raise ValueError(f"Global rigid {n} not on fixed grid")
    x = arr(ref)
    brain = ndi.binary_fill_holes(np.isfinite(x) & (x > 0))
    if brain.sum() < 100000:
        raise ValueError("Unexpectedly small fixed brain support")
    near = ndi.distance_transform_edt(~brain, sampling=vox) <= 3
    bounds = [(-28, 28), (-75, -5), (-65, 15)]
    xyz = [ref.affine[i, i] * np.arange(ref.shape[i]) + ref.affine[i, 3] for i in range(3)]
    a, b, c = [(v >= lo) & (v <= hi) for v, (lo, hi) in zip(xyz, bounds)]
    box = a[:, None, None] & b[None, :, None] & c[None, None, :]
    roi = near & box
    if roi.sum() < 5000:
        raise ValueError("Brainstem box contains too few voxels")
    common = roi.copy()
    maps = {}
    meta = {
        "working_grid": str(fixpath),
        "R1_source": str(r1path),
        "PD_source": str(pdpath),
        "brainstem_box_RAS_mm": bounds,
        "brain_support_dilation_mm": 3,
        "roi_before_coverage": int(roi.sum()),
        "intensity_preprocessing": {},
    }
    # Shared support so t1 and multi branches optimize the same voxels.
    # Broad physical bounds reject invalid/outlier samples, not tissue classes.
    for name, im, hi in [("R1", r1, 5), ("PD", pd, 200)]:
        d = arr(im)
        valid = np.isfinite(d) & (d > 0) & (d <= hi)
        w = resamp(valid.astype(np.float32), im, ref)
        n = resamp(np.where(valid, d, 0).astype(np.float32), im, ref)
        y = np.divide(n, w, out=np.zeros_like(n), where=w > 1e-6)
        support = w >= 0.99
        common &= support
        maps[name] = y
        meta["intensity_preprocessing"][name] = {
            "native_accepted_range": [0, hi],
            "roi_supported_voxels": int((roi & support).sum()),
        }
        del d, valid, w, n, support
        im.uncache()
    if common.sum() < 5000 or common.sum() < 0.5 * roi.sum():
        raise ValueError(f"Insufficient common support {common.sum()}/{roi.sum()}")
    save(common, ref, out / "brainstem_metric_mask.nii.gz", np.uint8)
    for name, d in maps.items():
        lo, hi = np.percentile(d[common], [1, 99])
        if not hi > lo:
            raise ValueError(f"Degenerate {name} range")
        z = np.clip((d - lo) / (hi - lo), 0, 1)
        z[~near] = 0
        save(z, ref, out / f"fixed_{name}_reg.nii.gz")
        meta["intensity_preprocessing"][name]["ROI_percentile_1_99"] = [float(lo), float(hi)]
    meta["common_metric_voxels"] = int(common.sum())
    meta["note"] = (
        "Shared fixed mask. Validity-weighted resampling; coverage counts not consulted. Geometry QC does not establish anatomical accuracy."
    )
    with (out / "display_ranges.tsv").open("w") as f:
        for name in ["T1w", "T2w", "PDw"]:
            d = arr(load(globaldir / f"{name}_rigid.nii.gz"))
            v = d[common & np.isfinite(d) & (d > 0)]
            if not len(v):
                raise ValueError(f"No positive display values for {name}")
            hi = float(np.percentile(v, 99))
            f.write(f"{name}\t0\t{hi:.8g}\n")
    (out / "preparation.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))
elif mode == "qc":
    out, maskpath, parentpath = map(Path, sys.argv[2:5])
    transforms = list(map(Path, sys.argv[5:]))
    maskim = load(maskpath)
    mask = arr(maskim) > 0
    # antsApplyTransforms lists most recent residual first. Pull map is G(R(x)),
    # so multiply the fixed-to-moving matrices from oldest to newest.
    total = np.eye(4)
    for p in reversed(transforms):
        total = total @ matrix(p)
    residual = matrix(transforms[0])
    q = {
        "residual": info(residual),
        "cumulative": info(total),
        "transform_list_antsApplyTransforms": [str(p) for p in transforms],
    }
    for k in ["residual", "cumulative"]:
        v = q[k]
        s = v["singular_values_moving_to_fixed"]
        if v["det_fixed_to_moving"] <= 0:
            raise ValueError(f"{k} transformation has non-positive determinant")
        if min(s) < 0.8 or max(s) > 1.25 or v["anisotropy_ratio"] > 1.25:
            print(
                f"WARNING: {k} scaling/anisotropy outside exploratory QC bounds; inspect before using.",
                flush=True,
            )
    # Compare single-interpolation result to applying only the residual to the preceding T1w.
    # This is an order sanity check, not an anatomical registration score; double interpolation differs.
    direct = load(out / "T1w_aligned.nii.gz")
    seq = load(out / "T1w_sequential_check.nii.gz")
    parent = load(parentpath)
    if not all(same(maskim, i) for i in [direct, seq, parent]):
        raise ValueError("QC grid mismatch")
    d = arr(direct)[mask]
    s = arr(seq)[mask]
    p = arr(parent)[mask]
    if not all(np.isfinite(i).all() for i in [d, s, p]):
        raise ValueError("Nonfinite QC intensities")
    if min(np.std(d), np.std(s)) <= 1e-8:
        raise ValueError("Empty/constant resampled T1w in ROI")
    corr = float(np.corrcoef(d, s)[0, 1])
    q["direct_vs_sequential_T1w_pearson_r"] = corr
    q["direct_vs_sequential_T1w_mean_abs_difference"] = float(np.mean(np.abs(d - s)))
    q["parent_T1w_nonzero_ROI_fraction"] = float(np.mean(p != 0))
    q["output_T1w_nonzero_ROI_fraction"] = float(np.mean(d != 0))
    (out / "transform_qc.json").write_text(json.dumps(q, indent=2) + "\n")
    print(json.dumps(q, indent=2))
    if corr < 0.90:
        raise ValueError(
            "Direct and sequential warps disagree substantially; inspect transform order / interpolation before using this stage"
        )
else:
    raise ValueError(mode)
PY
}
prepare() {
  ready
  if [[ -f "$PREP/.complete" ]]; then
    for p in "$MASK" "$PREP/fixed_R1_reg.nii.gz" "$PREP/fixed_PD_reg.nii.gz" "$PREP/display_ranges.tsv"; do require "$p"; done
    echo "Reusing $PREP"; return
  fi
  [[ ! -e "$PREP" ]] || die "Incomplete preparation: $PREP; inspect and rename before retry"
  mkdir -p "$PREP"
  py prepare "$PREP" "$FIX" "$R1" "$PD" "$GLOBAL" | tee "$PREP/preparation.log"
  touch "$PREP/.complete"
}
run_stage() {
  local branch="$1" stage="$2" prev="$3" dest="$WORK/$1/$2" transform
  local p1 p2 pf
  local -a chain=() args=() metrics=()
  if [[ -f "$dest/.complete" ]]; then
    require "$dest/forward_transforms.txt"
    require "$dest/forward_transforms_original_Edlow.txt"
    if [[ "$stage" == 02_similarity ]]; then require "$dest/Edlow_LC_QC_N10.nii.gz"; fi
    for n in T1w T2w PDw; do require "$dest/${n}_aligned.nii.gz"; done
    echo "Reusing $dest"; return
  fi
  [[ ! -e "$dest" ]] || die "Incomplete stage: $dest; inspect log, rename directory to retry"
  if [[ "$prev" == "$GLOBAL" ]]; then
    p1="$GLOBAL/T1w_rigid.nii.gz"
    p2="$GLOBAL/T2w_rigid.nii.gz"
    pf="$GLOBAL/PDw_rigid.nii.gz"
    chain=("$G")
  else
    [[ -f "$prev/.complete" ]] || die "Previous stage incomplete: $prev"
    p1="$prev/T1w_aligned.nii.gz"
    p2="$prev/T2w_aligned.nii.gz"
    pf="$prev/PDw_aligned.nii.gz"
    mapfile -t chain <"$prev/forward_transforms.txt"
  fi
  for p in "$p1" "$p2" "$pf" "${chain[@]}"; do require "$p"; done
  case "$stage" in 01_rigid) transform='Rigid[0.05]' ;; 02_similarity) transform='Similarity[0.05]' ;; 03_affine) transform='Affine[0.05]' ;; *) die "Unknown stage $stage" ;; esac
  if [[ "$branch" == t1 ]]; then
    metrics=(--metric "MI[$PREP/fixed_R1_reg.nii.gz,$p1,1,32,Regular,0.5]")
  else metrics=(--metric "MI[$PREP/fixed_R1_reg.nii.gz,$p1,0.5,32,Regular,0.5]" --metric "MI[$PREP/fixed_PD_reg.nii.gz,$pf,0.5,32,Regular,0.5]"); fi
  mkdir -p "$dest"
  # Estimate a residual in already aligned physical space. No new COM initialization.
  local -a cmd=(antsRegistration -d 3 --float 1 --verbose 1 --random-seed 12345 --output "[$dest/local_,$dest/metric_T1w_warped.nii.gz]" --interpolation Linear --use-histogram-matching 0 --transform "$transform" "${metrics[@]}" --convergence '[500x250x100,1e-6,15]' --shrink-factors 4x2x1 --smoothing-sigmas 2x1x0mm --masks "[$MASK,NULL]" --collapse-output-transforms 1)
  printf '%q ' "${cmd[@]}" >"$dest/command.sh"
  printf '\n' >>"$dest/command.sh"
  "${cmd[@]}" 2>&1 | tee "$dest/registration.log"
  local residual="$dest/local_0GenericAffine.mat"
  require "$residual"
  chain=("$residual" "${chain[@]}")
  printf '%s\n' "${chain[@]}" >"$dest/forward_transforms.txt"
  for p in "${chain[@]}"; do args+=(-t "$p"); done
  local name src
  for name in T1w T2w PDw; do
    case "$name" in T1w) src="$T1" ;; T2w) src="$T2" ;; PDw) src="$PDW" ;; esac
    # Directly resample the original contrast through the full chain, once.
    antsApplyTransforms -d 3 --float 1 -i "$src" -r "$FIX" -o "$dest/${name}_aligned.nii.gz" -n Linear "${args[@]}"
    require "$dest/${name}_aligned.nii.gz"
  done
  antsApplyTransforms -d 3 --float 1 -i "$p1" -r "$FIX" -o "$dest/T1w_sequential_check.nii.gz" -n Linear -t "$residual"
  py qc "$dest" "$MASK" "$p1" "${chain[@]}" | tee "$dest/transform_qc.log"
  printf '%s\n' "${chain[@]}" "$XFM" >"$dest/forward_transforms_original_Edlow.txt"
  if [[ "$stage" == 02_similarity ]]; then
    antsApplyTransforms -d 3 --float 1 -i "$RAW" -r "$R1" -o "$dest/Edlow_LC_QC_N10.nii.gz" -n GenericLabel "${args[@]}" -t "$XFM"
    require "$dest/Edlow_LC_QC_N10.nii.gz"
  fi
  touch "$dest/.complete"
  echo "Completed $dest"
}
run() {
  local branch="${1:-all}" upto="${2:-similarity}" b stage prev
  local -a branches stages=(01_rigid 02_similarity 03_affine)
  case "$branch" in all) branches=(t1 multi) ;; t1 | multi) branches=("$branch") ;; *) die 'Choose all, t1, multi' ;; esac
  case "$upto" in rigid) stages=(01_rigid) ;; similarity) stages=(01_rigid 02_similarity) ;; affine | all) : ;; *) die 'Choose rigid, similarity, affine, all' ;; esac
  need antsRegistration
  need antsApplyTransforms
  prepare
  for b in "${branches[@]}"; do
    prev="$GLOBAL"
    for stage in "${stages[@]}"; do
      run_stage "$b" "$stage" "$prev"
      prev="$WORK/$b/$stage"
    done
  done
}
view() {
  local contrast="${1:-T1w}"
  need fsleyes
  ready
  local -a args=(-s default -hc -wl 0 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800)
  if [[ "$contrast" == mask ]]; then
    require "$MASK"
    args+=("$R1" -n 'N10 R1' -dr .1 .75 "$PD" -n 'N10 PD' -dr 0 170 -d "$FIX" -n 'AHEAD skull-stripped R1' -dr .1 .75 -d "$MASK" -n 'Regional metric mask' -ot mask -mc 0 1 0 -t .5 1 -a 25)
  elif [[ "$contrast" == LC || "$contrast" == lc ]]; then
    args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415 "$MTW" -n 'N10 MTw echo 1' -dr 750 950 "$R1" -n 'N10 R1' -dr .1 .75 -d)
    args+=("$GLOBAL/Edlow_LC_rigid_QC_N10.nii.gz" -n 'Global rigid LC' -ot mask -mc .16 .53 .87 -t .5 100000 -a 65 -d)
    local b p
    for b in t1 multi; do
      p="$WORK/$b/02_similarity/Edlow_LC_QC_N10.nii.gz"
      if [[ -f "$WORK/$b/02_similarity/.complete" && -s "$p" ]]; then args+=("$p" -n "$b | similarity LC" -ot mask -mc .16 .53 .87 -t .5 100000 -a 65 -d); fi
    done
  else
    case "$contrast" in T1w | T2w | PDw) : ;; *) die 'Choose mask, LC, T1w, T2w or PDw' ;; esac
    if [[ "$contrast" == T1w ]]; then args+=("$R1" -n 'N10 R1 target' -dr .1 .75 "$PD" -n 'N10 PD' -dr 0 170 -d); else args+=("$PD" -n 'N10 PD target' -dr 0 170 "$R1" -n 'N10 R1' -dr .1 .75 -d); fi
    args+=("$FIX" -n 'AHEAD skull-stripped R1' -dr .1 .75 -d)
    # Use the same percentile-derived display range for all warped versions of one contrast.
    local lo hi b stage p
    require "$PREP/display_ranges.tsv"
    read -r lo hi < <(awk -v c="$contrast" '$1==c {print $2,$3}' "$PREP/display_ranges.tsv")
    args+=("$GLOBAL/${contrast}_rigid.nii.gz" -n "Global rigid | $contrast" -dr "$lo" "$hi" -d)
    for b in t1 multi; do for stage in 01_rigid 02_similarity 03_affine; do
      p="$WORK/$b/$stage/${contrast}_aligned.nii.gz"
      if [[ -f "$WORK/$b/$stage/.complete" && -s "$p" ]]; then args+=("$p" -n "$b | ${stage:3} | $contrast" -dr "$lo" "$hi" -d); fi
    done; done
    if [[ -s "$MASK" ]]; then args+=("$MASK" -n 'Regional metric mask' -ot mask -mc 0 1 0 -t .5 1 -a 25 -d); fi
  fi
  fsleyes "${args[@]}" &
}
case "${1:-help}" in prepare) prepare ;; run) run "${2:-all}" "${3:-similarity}" ;; view) view "${2:-T1w}" ;; help | -h | --help) usage ;; *)
  usage; exit 2
  ;;
esac
