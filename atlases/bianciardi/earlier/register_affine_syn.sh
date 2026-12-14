#!/usr/bin/env bash
# Reproduce the original IIT affine initialization and six SyN refinements.
#
# This earlier design shares the registration root with later work. Use a separate
# IIT_REG_OUT for a rerun. Inspect native inputs before the initial and refine actions.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/bianciardi/earlier/register_affine_syn.sh help
#
# Source in the original export
#     33_Register-Bianciardi-IIT-to-AHEAD.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../paths.sh" || exit 1

# Direct IIT -> AHEAD, shared global affine, six controlled SyN refinements.
# Run ANTs modes in the SCWRAP ants latest environment, outside Apptainer.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
IIT="$ATL/template/IIT"
AVG="$ROOT/group_averages"
RAW_FIXED="${AHEAD_R1_BRAIN:-${ROOT%/echoes_to_mni}/sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii}"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MT="$AVG/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
T1="$IIT/IITmean_t1_256.nii.gz"
T2="$IIT/T2w.nii.gz"
FA="$IIT/FA.nii.gz"
LABELS="$ATL/raw/1a.BrainstemNucleiAtlas_IIT/labels_probabilistic"
OUT="${IIT_REG_OUT:-$ATL/registered_AHEAD_from_IIT}"
PREP="$OUT/00_preparation"
INIT="$OUT/00_initial_alignment"
FIXED="$PREP/AHEAD_R1_brain_1mm.nii.gz"
SIF="$NIGHRES_CONTAINER"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
export ANTS_RANDOM_SEED=12345
IDS=(01_T1w_R1 02_T2w_PD 03_FA_MTsat 04_T1w_T2w 05_T1w_FA 06_multicontrast)
usage() { cat <<'EOF'
Usage: register_affine_syn.sh MODE [EXPERIMENT] [FILTER]
  initial                 prepare inputs, rigid + affine, save QC images
  refine [all|01..06]     SyN refinement(s); default 06 (all 3 contrasts)
  labels [01..06] [filter] warp original brainstem probability maps (default 06);
                         optional case-insensitive substring of filename
  view initial|01..06     FSLeyes QC; run in FSL environment
  compare [T1w|T2w|FA]    compare all completed runs in FSLeyes (default T1w)
  help                    this message
Environment overrides: AHEAD_R1_BRAIN, LC_DISPLAY_ROOT, IIT_REG_OUT,
                       NIGHRES_CONTAINER, ANTS_THREADS (default 4).
No existing atlas or registration is overwritten. Incomplete preparation is
archived automatically when no initial alignment exists. Other incomplete
stage folders are retained; inspect logs and rename before rerunning.
Refinement is brainstem-focused; do not use it for diencephalic labels without QC.
EOF
}
die() {
  echo "ERROR: $*" >&2; exit 1
}
require() { [[ -s "$1" ]] || die "Missing/empty file: $1"; }
newdir() {
  [[ ! -e "$1" ]] || die "Incomplete/existing directory: $1 (inspect and rename before retry)"
  mkdir -p "$1"
}
resolve() {
  local v="$1" id
  for id in "${IDS[@]}"; do [[ "$v" == "$id" || "$v" == "${id:0:2}" ]] && {
    echo "$id"; return
  }; done
  die "Unknown experiment: $v"
}
need_ants() { for c in antsRegistration antsApplyTransforms CreateJacobianDeterminantImage; do command -v "$c" >/dev/null || die "Missing $c; run SCWRAP ants latest first"; done; }
need_python() {
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside Apptainer'
  require "$SIF"
  if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No Apptainer/Singularity found'; fi
}
py() {
  need_python
  "$RT" exec --bind "$ROOT:$ROOT" --bind "$(dirname "$RAW_FIXED"):$(dirname "$RAW_FIXED")" --bind "$OUT:$OUT" "$SIF" python3 -u - "$@" <<'PY'
import sys, json, pathlib, csv
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
from scipy import ndimage as ndi

P = pathlib.Path
mode = sys.argv[1]


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-4, rtol=0)


def load(p):
    im = nib.load(str(p))
    if len(im.shape) != 3:
        raise ValueError(f"Not 3D: {p}")
    q, qc = im.get_qform(coded=True)
    s, sc = im.get_sform(coded=True)
    if qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0):
        raise ValueError(f"qform/sform disagree: {p}")
    if not np.isfinite(im.affine).all() or abs(np.linalg.det(im.affine[:3, :3])) < 1e-8:
        raise ValueError(f"Invalid affine: {p}")
    return im


def arr(im):
    return im.get_fdata(dtype=np.float32)


def save(x, ref, p, dtype=np.float32):
    im = nib.Nifti1Image(np.asarray(x, dtype=dtype), ref.affine)
    im.set_qform(ref.affine, code=1)
    im.set_sform(ref.affine, code=1)
    nib.save(im, str(p))


def resamp(x, im, ref, order=1):
    return arr(
        resample_from_to(nib.Nifti1Image(x, im.affine), (ref.shape, ref.affine), order=order)
    )


def scale(x, mask):
    v = x[mask & np.isfinite(x)]
    if v.size < 1000:
        raise ValueError("Too few usable ROI voxels")
    lo, hi = np.percentile(v, [1, 99])
    if not hi > lo:
        raise ValueError("Degenerate intensity range")
    return np.clip(
        (np.nan_to_num(x, nan=float(lo), posinf=float(hi), neginf=float(lo)) - lo) / (hi - lo), 0, 1
    ), [float(lo), float(hi)]


if mode == "prepare":
    out = P(sys.argv[2])
    fixed, t1, t2, fa, r1, pd, mt = map(P, sys.argv[3:])
    native = load(fixed)
    mov = [load(x) for x in [t1, t2, fa]]
    n10 = [load(x) for x in [r1, pd, mt]]
    if mov[0].shape != (256, 256, 256) or any(not same(mov[0], x) for x in mov[1:]):
        raise ValueError("IIT templates do not share expected grid")
    if any(not same(n10[0], x) for x in n10[1:]):
        raise ValueError("N10 maps not on common grid")
    for p, im in zip([fixed, t1, t2, fa, r1, pd, mt], [native] + mov + n10):
        print(p, im.shape, im.affine.tolist(), flush=True)
    vox = nib.affines.voxel_sizes(native.affine)
    print("Native skull-stripped AHEAD resolution (mm):", vox.tolist(), flush=True)
    # Preserve physical axes and origin; never fix a resolution mismatch by editing the header.
    # This pipeline expects an axis-aligned AHEAD reference, not a subject-native or oblique image.
    if np.max(np.abs(native.affine[:3, :3] - np.diag(np.diag(native.affine[:3, :3])))) > 1e-4:
        raise ValueError("Non-axis-aligned fixed template; inspect/override AHEAD_R1_BRAIN")
    if np.any(vox < 0.3) or np.any(vox > 2):
        raise ValueError(
            f"Unexpected fixed template resolution {vox}; inspect/override AHEAD_R1_BRAIN"
        )
    if np.allclose(vox, 1, atol=1e-5, rtol=0):
        ref = native
        d = arr(native)
    else:
        affine = native.affine.copy()
        affine[:3, :3] = native.affine[:3, :3] @ np.diag(1 / vox)
        shape = tuple((np.ceil((np.array(native.shape) - 1) * vox).astype(int) + 1).tolist())
        d = arr(resample_from_to(native, (shape, affine), order=1))
        ref = nib.Nifti1Image(d, affine)
    d = np.where(np.isfinite(d) & (d > 0), d, 0).astype(np.float32, copy=False)
    brain = ndi.binary_fill_holes(d > 0)
    print("Working AHEAD grid:", ref.shape, ref.affine.tolist(), flush=True)
    # The template must occupy AHEAD physical space, not simply have the desired voxel size.
    # Check brain-mask extent against the N10 physical field of view.
    idx = np.array(np.where(brain))
    if idx.size == 0:
        raise ValueError("Empty fixed brain reference")
    lo_idx = idx.min(axis=1)
    hi_idx = idx.max(axis=1)
    del idx
    corners = np.array(
        [
            [i, j, k]
            for i in (lo_idx[0], hi_idx[0])
            for j in (lo_idx[1], hi_idx[1])
            for k in (lo_idx[2], hi_idx[2])
        ]
    )
    n10idx = nib.affines.apply_affine(
        np.linalg.inv(n10[0].affine), nib.affines.apply_affine(ref.affine, corners)
    )
    print(
        "Fixed brain bounding box in N10 voxel coordinates:",
        n10idx.min(axis=0).tolist(),
        n10idx.max(axis=0).tolist(),
        flush=True,
    )
    # Allow modest differences in superior/inferior coverage, but reject gross origin mismatches.
    if np.any(n10idx.min(axis=0) < -20) or np.any(
        n10idx.max(axis=0) > np.array(n10[0].shape) - 1 + 20
    ):
        raise ValueError(
            "Fixed brain extends outside N10 field of view by >10 mm; verify AHEAD_R1_BRAIN is the actual AHEAD template"
        )
    save(d, ref, out / "AHEAD_R1_brain_1mm.nii.gz")
    ref = load(out / "AHEAD_R1_brain_1mm.nii.gz")
    if brain.sum() < 100000 or brain.mean() > 0.85:
        raise ValueError("Unexpected skull-stripped template support; inspect fixed reference")
    # Broad fixed-space window, deliberately not based on the moving nuclei atlas.
    if np.max(np.abs(ref.affine[:3, :3] - np.diag(np.diag(ref.affine[:3, :3])))) > 1e-4:
        raise ValueError("Non-axis-aligned AHEAD grid: adapt ROI coordinates explicitly")
    xx, yy, zz = [ref.affine[i, i] * np.arange(ref.shape[i]) + ref.affine[i, 3] for i in range(3)]
    box = (
        ((xx >= -28) & (xx <= 28))[:, None, None]
        & ((yy >= -75) & (yy <= -5))[None, :, None]
        & ((zz >= -65) & (zz <= 15))[None, None, :]
    )
    # Include nearby ventricular boundaries without accepting the entire non-brain image.
    dil = ndi.distance_transform_edt(~brain, sampling=nib.affines.voxel_sizes(ref.affine)) <= 2
    roi = box & dil
    common = roi.copy()
    bounds = [(0, 5), (0, 200), (-5, 5)]
    meta = {
        "fixed": str(fixed),
        "working_fixed": str(out / "AHEAD_R1_brain_1mm.nii.gz"),
        "native_fixed_voxel_sizes_mm": vox.tolist(),
        "native_fixed_shape": list(native.shape),
        "working_fixed_shape": list(ref.shape),
        "moving": [str(t1), str(t2), str(fa)],
        "n10": [str(r1), str(pd), str(mt)],
        "box_mm": [[-28, 28], [-75, -5], [-65, 15]],
        "fixed_brain_dilation_mm": 2,
        "resample_grid": "1 mm AHEAD skull-stripped template",
        "ranges": {},
        "roi_before_validity": int(roi.sum()),
    }
    # Resample with a validity weight, so extreme/invalid input voxels do not leak into neighbors.
    for name, im, (lo, hi) in zip(["R1", "PD", "MTsat"], n10, bounds):
        x = arr(im)
        valid = np.isfinite(x) & (x <= hi) & ((x > lo) if name != "MTsat" else (x >= lo))
        w = resamp(valid.astype(np.float32), im, ref)
        num = resamp(np.where(valid, x, 0), im, ref)
        y = np.divide(num, w, out=np.zeros_like(num), where=w > 1e-6)
        support = w >= 0.99
        common &= support
        save(y, ref, out / f"fixed_{name}_raw_1mm.nii.gz")
        meta["ranges"][name] = {
            "accepted_native_range": [lo, hi],
            "roi_supported": int((roi & support).sum()),
        }
    if common.sum() < 5000 or common.sum() < 0.5 * roi.sum():
        raise ValueError(
            f"Insufficient common N10 coverage in brainstem: {common.sum()} / {roi.sum()}"
        )
    save(brain, ref, out / "fixed_brain_mask.nii.gz", np.uint8)
    save(common, ref, out / "brainstem_metric_mask.nii.gz", np.uint8)
    for name in ["R1", "PD", "MTsat"]:
        x = arr(load(out / f"fixed_{name}_raw_1mm.nii.gz"))
        z, rng = scale(x, common)
        z[~dil] = 0
        save(z, ref, out / f"fixed_{name}_reg.nii.gz")
        meta["ranges"][name]["roi_percentiles_1_99"] = rng
    meta["common_metric_voxels"] = int(common.sum())
    (out / "preparation.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2), flush=True)
elif mode == "moving_scale":
    out = P(sys.argv[2])
    maskim = load(sys.argv[3])
    mask = arr(maskim) > 0
    meta = {}
    for name in ["T1w", "T2w", "FA"]:
        im = load(out / f"{name}_affine.nii.gz")
        if not same(im, maskim):
            raise ValueError("Affine image does not match fixed grid")
        x = arr(im)
        z, rng = scale(x, mask)
        z[x == 0] = 0
        save(z, maskim, out / f"{name}_affine_reg.nii.gz")
        meta[name] = {
            "roi_percentiles_1_99": rng,
            "roi_nonzero_fraction": float(np.mean(x[mask] != 0)),
        }
    (out / "moving_scaling.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))
elif mode == "check_labels":
    ref = load(sys.argv[2])
    paths = list(map(P, sys.argv[3:]))
    print(f"Checking {len(paths)} original IIT labels")
    for p in paths:
        im = load(p)
        if not same(im, ref):
            raise ValueError(f"Label grid differs from IIT references: {p}")
        x = arr(im)
        if not np.isfinite(x).all() or x.min() < -1e-5 or x.max() > 1.0001 or x.max() <= 0:
            raise ValueError(
                f"Expected nonempty probability map in [0,1]: {p}; range {x.min()} {x.max()}"
            )
elif mode == "threshold":
    out = P(sys.argv[2])
    ref = load(sys.argv[3])
    rows = []
    for p in sorted((out / "probabilistic").glob("*.nii*")):
        im = load(p)
        if not same(im, ref):
            raise ValueError(f"Wrong output grid: {p}")
        x = arr(im)
        if not np.isfinite(x).all() or x.min() < -1e-5 or x.max() > 1.0001:
            raise ValueError(f"Invalid warped probability: {p}")
        x = np.clip(x, 0, 1)
        keep = x >= 0.35
        save(keep, ref, out / "binary_0.35" / p.name, np.uint8)
        save(np.where(keep, x, 0), ref, out / "thresholded_probabilistic_0.35" / p.name)
        rows.append(
            [
                p.name,
                float(x.max()),
                int((x > 0).sum()),
                int(keep.sum()),
                float(keep.sum() * abs(np.linalg.det(ref.affine[:3, :3]))),
            ]
        )
    with (out / "label_qc.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(
            ["label", "max_probability", "nonzero_voxels", "voxels_ge_0.35", "volume_ge_0.35_mm3"]
        )
        w.writerows(rows)
elif mode == "jacobian":
    im = load(sys.argv[2])
    m = load(sys.argv[3])
    if not same(im, m):
        raise ValueError("Jacobian grid mismatch")
    j = arr(im)[arr(m) > 0]
    finite = j[np.isfinite(j)]
    if finite.size != j.size or not finite.size:
        raise ValueError("Invalid Jacobians")
    print(
        "Nonlinear Jacobian within metric ROI:",
        json.dumps(
            dict(
                min=float(j.min()),
                p01=float(np.percentile(j, 1)),
                median=float(np.median(j)),
                p99=float(np.percentile(j, 99)),
                max=float(j.max()),
                nonpositive=int((j <= 0).sum()),
            )
        ),
    )
else:
    raise ValueError(mode)
PY
}
initial() {
  need_ants
  for p in "$RAW_FIXED" "$T1" "$T2" "$FA" "$R1" "$PD" "$MT"; do require "$p"; done
  mkdir -p "$OUT"
  if [[ ! -f "$PREP/.complete" ]]; then
    if [[ -d "$PREP" ]]; then
      [[ ! -e "$INIT" ]] || die 'Existing initial alignment directory: inspect before retrying preparation'
      local oldprep
      oldprep="$PREP.failed_$(date +%Y%m%d_%H%M%S)_$$"
      mv -- "$PREP" "$oldprep"
      echo "Preserved incomplete preparation: $oldprep"
    fi
    newdir "$PREP"
    py prepare "$PREP" "$RAW_FIXED" "$T1" "$T2" "$FA" "$R1" "$PD" "$MT" | tee "$PREP/prepare.log"
    touch "$PREP/.complete"
  fi
  require "$FIXED"
  if [[ -f "$INIT/.complete" ]]; then
    echo "Reusing $INIT"; return
  fi
  newdir "$INIT"
  # Skull-stripped to skull-stripped, intensity-center initialization handles different origins.
  antsRegistration -d 3 --float 1 --verbose 1 --random-seed 12345 \
    --output "[$INIT/IIT_to_AHEAD_,$INIT/T1w_global.nii.gz]" \
    --interpolation Linear --winsorize-image-intensities '[0.005,0.995]' --use-histogram-matching 0 \
    --initial-moving-transform "[$FIXED,$T1,1]" \
    --transform 'Rigid[0.1]' --metric "MI[$FIXED,$T1,1,32,Regular,0.25]" \
    --convergence '[1000x500x250x100,1e-6,10]' --shrink-factors 8x4x2x1 --smoothing-sigmas 3x2x1x0mm \
    --transform 'Affine[0.1]' --metric "MI[$FIXED,$T1,1,32,Regular,0.25]" \
    --convergence '[1000x500x250x100,1e-6,10]' --shrink-factors 8x4x2x1 --smoothing-sigmas 3x2x1x0mm \
    --collapse-output-transforms 1 2>&1 | tee "$INIT/registration.log"
  local affine="$INIT/IIT_to_AHEAD_0GenericAffine.mat"
  require "$affine"
  local name p
  for name in T1w T2w FA; do
    case "$name" in T1w) p="$T1" ;; T2w) p="$T2" ;; FA) p="$FA" ;; esac
    antsApplyTransforms -d 3 --float 1 -i "$p" -r "$FIXED" -o "$INIT/${name}_affine.nii.gz" -n Linear -t "$affine"
  done
  py moving_scale "$INIT" "$PREP/brainstem_metric_mask.nii.gz" | tee "$INIT/scaling.log"
  touch "$INIT/.complete"
  echo "Initial alignment complete. Inspect with: $0 view initial"
}
refine_one() {
  local id="$1" dest="$OUT/$1"
  [[ -f "$INIT/.complete" ]] || die 'Run initial and inspect the QC first.'
  if [[ -f "$dest/.complete" ]]; then
    echo "Reusing $dest"; return
  fi
  newdir "$dest"
  local -a pairs=() metrics=()
  local pair fx mv w
  case "$id" in
    01*) pairs=(R1:T1w) ;; 02*) pairs=(PD:T2w) ;; 03*) pairs=(MTsat:FA) ;;
    04*) pairs=(R1:T1w PD:T2w) ;; 05*) pairs=(R1:T1w MTsat:FA) ;; 06*) pairs=(R1:T1w PD:T2w MTsat:FA) ;;
  esac
  case ${#pairs[@]} in 1) w=1 ;; 2) w=0.5 ;; 3) w=0.3333333333 ;; esac
  for pair in "${pairs[@]}"; do
    fx=${pair%:*}
    mv=${pair#*:}
    metrics+=(--metric "MI[$PREP/fixed_${fx}_reg.nii.gz,$INIT/${mv}_affine_reg.nii.gz,$w,32]")
  done
  printf '%s\n' "${pairs[@]}" >"$dest/contrast_pairs.txt"
  # SyN-only on the common, already globally aligned 1 mm grid. No second affine.
  # Restrict the similarity objective, not necessarily all displacement, to the brainstem.
  antsRegistration -d 3 --float 1 --verbose 1 --random-seed 12345 \
    --output "[$dest/refine_,$dest/metric_warped.nii.gz]" --interpolation Linear \
    --use-histogram-matching 0 --transform 'SyN[0.05,3,0]' \
    "${metrics[@]}" --convergence '[100x70x40,1e-6,10]' \
    --shrink-factors 4x2x1 --smoothing-sigmas 2x1x0mm \
    --masks "[$PREP/brainstem_metric_mask.nii.gz,NULL]" \
    --collapse-output-transforms 1 2>&1 | tee "$dest/registration.log"
  local -a warps=()
  shopt -s nullglob
  warps=("$dest"/refine_[0-9]Warp.nii.gz)
  shopt -u nullglob
  [[ ${#warps[@]} == 1 ]] || die "Expected one forward nonlinear warp, found ${#warps[@]} in $dest"
  local warp="${warps[0]}" affine="$INIT/IIT_to_AHEAD_0GenericAffine.mat" name p
  printf '%s\n' "$warp" >"$dest/forward_warp.txt"
  # Resample each original reference directly with the combined chain (one interpolation).
  for name in T1w T2w FA; do
    case "$name" in T1w) p="$T1" ;; T2w) p="$T2" ;; FA) p="$FA" ;; esac
    antsApplyTransforms -d 3 --float 1 -i "$p" -r "$FIXED" -o "$dest/${name}_warped.nii.gz" -n Linear -t "$warp" -t "$affine"
  done
  CreateJacobianDeterminantImage 3 "$warp" "$dest/Jacobian.nii.gz" 0 1
  py jacobian "$dest/Jacobian.nii.gz" "$PREP/brainstem_metric_mask.nii.gz" | tee "$dest/jacobian_qc.txt"
  touch "$dest/.complete"
  echo "Completed $id"
}
labels() {
  local id="$1" filter="${2:-}" dest="$OUT/$1" affine="$INIT/IIT_to_AHEAD_0GenericAffine.mat" warp p name
  [[ -f "$dest/.complete" ]] || die "Refinement not complete: $id"
  require "$R1"
  require "$affine"
  warp=$(cat "$dest/forward_warp.txt")
  require "$warp"
  local labelout="$dest/atlas_labels"
  [[ -z "$filter" ]] || {
    [[ "$filter" =~ ^[A-Za-z0-9_-]+$ ]] || die 'Filter must contain letters, numbers, underscores, hyphens'
    labelout+="_filter_$filter"
  }
  if [[ -f "$labelout/.complete" ]]; then
    echo "Reusing $labelout"; return
  fi
  local -a maps=()
  while IFS= read -r -d '' p; do
    name=$(basename "$p")
    [[ -z "$filter" || "${name,,}" == *"${filter,,}"* ]] && maps+=("$p")
  done < <(find "$LABELS" -maxdepth 1 -type f \( -name '*.nii' -o -name '*.nii.gz' \) -print0 | sort -z)
  [[ ${#maps[@]} -gt 0 ]] || die "No IIT labels found for filter '$filter' in $LABELS"
  py check_labels "$T1" "${maps[@]}"
  newdir "$labelout"
  mkdir -p "$labelout"/{probabilistic,binary_0.35,thresholded_probabilistic_0.35}
  for p in "${maps[@]}"; do
    name=$(basename "$p")
    name=${name%.gz}
    name=${name%.nii}.nii.gz
    echo "Warping $name"
    antsApplyTransforms -d 3 --float 1 -i "$p" -r "$R1" -o "$labelout/probabilistic/$name" -n Linear -t "$warp" -t "$affine"
  done
  py threshold "$labelout" "$R1" | tee "$labelout/threshold.log"
  touch "$labelout/.complete"
  echo "Atlas written to $labelout (0.5 mm N10 grid)"
}
view() {
  local id="$1" folder suffix name p
  command -v fsleyes >/dev/null || die 'Run view in FSL environment'
  if [[ "$id" == initial ]]; then
    folder="$INIT"
    suffix=affine
  else
    folder="$OUT/$id"
    suffix=warped
  fi
  [[ -f "$folder/.complete" ]] || die "Stage incomplete: $folder"
  fsleyes -s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415 \
    "$FIXED" -n 'AHEAD skull-stripped R1 (1 mm)' \
    "$R1" -n 'N10 R1' -dr 0.1 0.75 -d \
    "$PD" -n 'N10 PD' -dr 0 170 -d \
    "$MT" -n 'N10 MTsat' -dr 0 0.8 -d \
    "$folder/T1w_$suffix.nii.gz" -n "$id IIT T1w" -d \
    "$folder/T2w_$suffix.nii.gz" -n "$id BILab T2w" -d \
    "$folder/FA_$suffix.nii.gz" -n "$id BILab FA" -dr 0 0.8 -d \
    "$PREP/brainstem_metric_mask.nii.gz" -n 'Brainstem metric ROI' -ot mask -mc 0 1 0 -t 0.5 1 -a 30 -d &
}
compare() {
  local name="${1:-T1w}" id
  command -v fsleyes >/dev/null || die 'Run compare in FSL environment'
  local -a args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
  case "$name" in T1w) args+=("$R1" -n 'N10 R1' -dr 0.1 0.75) ;; T2w) args+=("$PD" -n 'N10 PD' -dr 0 170) ;; FA) args+=("$MT" -n 'N10 MTsat' -dr 0 0.8) ;; *) die 'Choose T1w, T2w or FA' ;; esac
  require "$INIT/${name}_affine.nii.gz"
  args+=("$INIT/${name}_affine.nii.gz" -n "Global affine | $name" -d)
  for id in "${IDS[@]}"; do
    if [[ -f "$OUT/$id/.complete" ]]; then args+=("$OUT/$id/${name}_warped.nii.gz" -n "$id | $name" -d); fi
  done
  fsleyes "${args[@]}" &
}
case "${1:-help}" in
  initial) initial ;;
  refine)
    need_ants
    if [[ "${2:-06}" == all ]]; then for id in "${IDS[@]}"; do refine_one "$id"; done; else refine_one "$(resolve "${2:-06}")"; fi
    ;;
  labels)
    need_ants
    labels "$(resolve "${2:-06}")" "${3:-}"
    ;;
  view) if [[ "${2:-initial}" == initial ]]; then view initial; else view "$(resolve "$2")"; fi ;;
  compare) compare "${2:-T1w}" ;;
  help | -h | --help) usage ;;
  *)
    usage; exit 2
    ;;
esac
