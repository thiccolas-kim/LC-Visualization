#!/usr/bin/env bash
# Align the IIT template globally to AHEAD R1.
#
# Check the native T1w, T2w and FA grids with prepare. Run rigid in the ANTs environment.
# Inspect the result with view rigid before fitting the brainstem.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/bianciardi/register_global_rigid.sh help
#
# Source in the original export
#     37_Bianciardi-IIT-Global-Rigid.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Restart step 1: native template QC, fixed-reference QC, rigid-only alignment.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
IIT="$ATL/template/IIT"
AVG="$ROOT/group_averages"
FIX_NATIVE="${AHEAD_R1_BRAIN:-${ROOT%/echoes_to_mni}/sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii}"
T1="$IIT/IITmean_t1_256.nii.gz"
T2="$IIT/T2w.nii.gz"
FA="$IIT/FA.nii.gz"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MT="$AVG/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
LABELS="$ATL/raw/1a.BrainstemNucleiAtlas_IIT/labels_probabilistic"
OUT="${IIT_REG_OUT:-$ATL/registered_AHEAD_from_IIT}"
PREP="$OUT/00_reference_QC"
RIGID="$OUT/01_global_rigid"
FIX="$PREP/AHEAD_R1_brain_1mm.nii.gz"
SIF="$NIGHRES_CONTAINER"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  printf 'ERROR: %s\n' "$*" >&2; exit 1
}
require() { [[ -s "$1" ]] || die "Missing/empty file: $1"; }
need() { command -v "$1" >/dev/null || die "Missing $1 in current environment"; }
usage() { cat <<'EOF'
Usage: register_global_rigid.sh MODE [VIEW]
  prepare       Check native IIT reference and atlas grids; prepare 1 mm AHEAD R1.
  rigid         Run global rigid only (requires completed preparation).
  view native   Show original IIT T1w, T2w, FA, in IIT coordinates.
  view fixed    Show prepared and native skull-stripped AHEAD and N10 R1.
  view rigid    Show rigidly aligned IIT contrasts over AHEAD backgrounds.
  help          Show usage.
Run prepare/rigid outside Apptainer; rigid in ANTs environment, views in FSL.
Overrides: AHEAD_R1_BRAIN, LC_DISPLAY_ROOT, IIT_REG_OUT, NIGHRES_CONTAINER,
           ANTS_THREADS (default 4).
Existing completed stages are reused. Incomplete stages are never overwritten;
inspect logs, then rename the incomplete directory before retrying.
EOF
}
prepare() {
  for p in "$FIX_NATIVE" "$T1" "$T2" "$FA" "$R1" "$SIF"; do require "$p"; done
  [[ -d "$LABELS" ]] || die "Missing IIT label directory: $LABELS"
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside Apptainer'
  local rt
  if command -v singularity >/dev/null; then rt=singularity; elif command -v apptainer >/dev/null; then rt=apptainer; else die 'Apptainer/Singularity not found'; fi
  if [[ -f "$PREP/.complete" ]]; then
    require "$FIX"
    echo "Reusing $PREP; check preparation.log for source paths."; return
  fi
  [[ ! -e "$PREP" ]] || die "Incomplete preparation exists: $PREP; inspect and rename before retrying"
  mkdir -p "$OUT"
  mkdir "$PREP"
  "$rt" exec --bind "$ROOT:$ROOT" --bind "$(dirname "$FIX_NATIVE"):$(dirname "$FIX_NATIVE")" --bind "$OUT:$OUT" "$SIF" python3 -u - "$PREP" "$FIX_NATIVE" "$T1" "$T2" "$FA" "$R1" "$LABELS" <<'PY' | tee "$PREP/preparation.log"
import sys, json
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to

out, fixedpath, t1path, t2path, fapath, r1path, labels = map(Path, sys.argv[1:])


def load(p):
    im = nib.load(str(p))
    if len(im.shape) != 3:
        raise ValueError(f"Expected 3D image: {p}: {im.shape}")
    q, qc = im.get_qform(coded=True)
    s, sc = im.get_sform(coded=True)
    if qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0):
        raise ValueError(f"qform/sform disagree: {p}")
    if not (qc or sc):
        raise ValueError(f"No coded spatial affine: {p}")
    if not np.isfinite(im.affine).all() or abs(np.linalg.det(im.affine[:3, :3])) < 1e-8:
        raise ValueError(f"Invalid affine: {p}")
    return im


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-4, rtol=0)


def summary(p, im):
    return dict(
        path=str(p),
        shape=list(im.shape),
        voxel_mm=nib.affines.voxel_sizes(im.affine).tolist(),
        orientation=list(nib.aff2axcodes(im.affine)),
        affine=im.affine.tolist(),
    )


def bbox(mask):
    return [
        (int(i[0]), int(i[-1]))
        for ax in range(3)
        for i in [np.flatnonzero(mask.any(axis=tuple(k for k in range(3) if k != ax)))]
    ]


paths = [fixedpath, t1path, t2path, fapath, r1path]
imgs = [load(p) for p in paths]
native, t1, t2, fa, r1 = imgs
if (
    t1.shape != (256, 256, 256)
    or not np.allclose(nib.affines.voxel_sizes(t1.affine), 1, atol=1e-4)
    or not same(t1, t2)
    or not same(t1, fa)
):
    raise ValueError("IIT reference grids do not match expected 256^3 1 mm geometry")
files = sorted(labels.glob("*.nii.gz"))
if not files:
    raise ValueError("No original IIT probability labels found")
for p in files:
    if not same(t1, load(p)):
        raise ValueError(f"IIT label/reference grid mismatch: {p}")
print(f"All {len(files)} original IIT labels share the IIT template grid (geometry only).")
for p, im in zip(paths, imgs):
    print(json.dumps(summary(p, im), indent=2))
vox = nib.affines.voxel_sizes(native.affine)
if np.any(vox < 0.3) or np.any(vox > 2):
    raise ValueError(f"Unexpected fixed voxel sizes: {vox}")
if not np.allclose(
    native.affine[:3, :3], np.diag(np.diag(native.affine[:3, :3])), atol=1e-4, rtol=0
):
    raise ValueError("Fixed is oblique/non-axis-aligned; verify reference explicitly")
x = native.get_fdata(dtype=np.float32)
x = np.where(np.isfinite(x) & (x > 0), x, 0).astype(np.float32, copy=False)
mask = x > 0
if mask.sum() * np.prod(vox) < 100000 or mask.mean() > 0.85:
    raise ValueError("Unexpected skull-stripped reference foreground; verify source")
b = bbox(mask)
corners = np.array([[i, j, k] for i in b[0] for j in b[1] for k in b[2]])
world = nib.affines.apply_affine(native.affine, corners)
idx = nib.affines.apply_affine(np.linalg.inv(r1.affine), world)
print("Fixed foreground extent in N10 voxel coordinates:", idx.min(0), idx.max(0))
tolerance = 10 / nib.affines.voxel_sizes(r1.affine)
if np.any(idx.min(0) < -tolerance) or np.any(idx.max(0) > np.array(r1.shape) - 1 + tolerance):
    raise ValueError("Fixed reference extends outside N10 FOV by >10 mm; verify AHEAD_R1_BRAIN")
# Real resampling, preserving physical origin and orientation. Do not alter raw headers.
a = native.affine.copy()
a[:3, :3] = a[:3, :3] @ np.diag(1 / vox)
shape = tuple((np.ceil((np.array(native.shape) - 1) * vox).astype(int) + 1).tolist())
clean = nib.Nifti1Image(x, native.affine)
if np.allclose(vox, 1, atol=1e-6, rtol=0):
    result = clean
else:
    result = resample_from_to(clean, (shape, a), order=1)
data = result.get_fdata(dtype=np.float32)
prepared = nib.Nifti1Image(data, result.affine)
prepared.set_qform(result.affine, code=1)
prepared.set_sform(result.affine, code=1)
fp = out / "AHEAD_R1_brain_1mm.nii.gz"
nib.save(prepared, str(fp))
meta = {
    "sources": [summary(p, im) for p, im in zip(paths, imgs)],
    "working_fixed": summary(fp, prepared),
    "IIT_label_count": len(files),
    "note": "Geometry checks do not establish anatomical correspondence. Verify source and orientation visually before registration.",
}
(out / "reference_geometry.json").write_text(json.dumps(meta, indent=2) + "\n")
print("Saved working reference:", fp, prepared.shape, nib.affines.voxel_sizes(prepared.affine))
PY
  require "$FIX"
  touch "$PREP/.complete"
  echo "Preparation complete. Inspect with: $0 view fixed"
}
rigid() {
  need antsRegistration
  need antsApplyTransforms
  [[ -f "$PREP/.complete" ]] || die 'Run prepare, then inspect view fixed and view native first.'
  for p in "$FIX" "$T1" "$T2" "$FA"; do require "$p"; done
  if [[ -f "$RIGID/.complete" ]]; then
    require "$RIGID/IIT_to_AHEAD_0GenericAffine.mat"
    echo "Reusing $RIGID"; return
  fi
  [[ ! -e "$RIGID" ]] || die "Incomplete rigid stage exists: $RIGID; inspect and rename before retrying"
  mkdir "$RIGID"
  # Only rotation + translation. No scale, shear or SyN.
  antsRegistration -d 3 --float 1 --verbose 1 --random-seed 12345 \
    --output "[$RIGID/IIT_to_AHEAD_,$RIGID/T1w_rigid.nii.gz]" \
    --interpolation Linear --winsorize-image-intensities '[0.005,0.995]' --use-histogram-matching 0 \
    --initial-moving-transform "[$FIX,$T1,1]" \
    --transform 'Rigid[0.1]' --metric "MI[$FIX,$T1,1,32,Regular,0.25]" \
    --convergence '[1000x500x250x100,1e-6,10]' --shrink-factors 8x4x2x1 --smoothing-sigmas 3x2x1x0mm \
    --collapse-output-transforms 1 2>&1 | tee "$RIGID/registration.log"
  local transform="$RIGID/IIT_to_AHEAD_0GenericAffine.mat"
  require "$transform"
  require "$RIGID/T1w_rigid.nii.gz"
  # Apply the SAME rigid transform to all native contrast images. No label projection yet.
  antsApplyTransforms -d 3 --float 1 -i "$T2" -r "$FIX" -o "$RIGID/T2w_rigid.nii.gz" -n Linear -t "$transform"
  antsApplyTransforms -d 3 --float 1 -i "$FA" -r "$FIX" -o "$RIGID/FA_rigid.nii.gz" -n Linear -t "$transform"
  require "$RIGID/T2w_rigid.nii.gz"
  require "$RIGID/FA_rigid.nii.gz"
  touch "$RIGID/.complete"
  echo "Rigid-only alignment complete. Inspect with: $0 view rigid"
}
view() {
  need fsleyes
  local mode="${1:-rigid}"
  local -a args=(-s default -hc)
  case "$mode" in
    native)
      for p in "$T1" "$T2" "$FA"; do require "$p"; done
      # No AHEAD world coordinates in native IIT space.
      args+=("$T1" -n 'Native IIT T1w' -dr 0 1.55 "$T2" -n 'Native BILab T2w' -dr 0 950 -d "$FA" -n 'Native BILab FA' -dr 0 0.8 -d)
      ;;
    fixed | rigid)
      [[ -f "$PREP/.complete" ]] || die 'Run prepare first.'
      for p in "$FIX" "$FIX_NATIVE" "$R1"; do require "$p"; done
      args+=(-wl 4.086349 -38.37062 -24.5 -xz 1600 -yz 1600 -zz 1600
        "$FIX" -n 'AHEAD R1 skull-stripped | working 1 mm' -dr 0.1 0.75
        "$FIX_NATIVE" -n 'AHEAD R1 skull-stripped | native' -dr 0.1 0.75 -d
        "$R1" -n 'N10 R1 | 0.5 mm' -dr 0.1 0.75 -d)
      if [[ "$mode" == rigid ]]; then
        [[ -f "$RIGID/.complete" ]] || die 'Run rigid first.'
        for p in "$PD" "$MT" "$MTW" "$RIGID/T1w_rigid.nii.gz" "$RIGID/T2w_rigid.nii.gz" "$RIGID/FA_rigid.nii.gz"; do require "$p"; done
        args+=("$PD" -n 'N10 PD' -dr 0 170 -d "$MT" -n 'N10 MTsat' -dr 0 0.8 -d "$MTW" -n 'N10 MTw echo 1' -dr 750 950 -d
          "$RIGID/T1w_rigid.nii.gz" -n 'Rigid IIT T1w' -dr 0 1.55 -d
          "$RIGID/T2w_rigid.nii.gz" -n 'Rigid BILab T2w' -dr 0 950 -d
          "$RIGID/FA_rigid.nii.gz" -n 'Rigid BILab FA' -dr 0 0.8 -d)
      fi
      ;;
    *) die 'Choose view native, fixed, or rigid' ;;
  esac
  fsleyes "${args[@]}" &
}
case "${1:-help}" in
  prepare) prepare ;;
  rigid) rigid ;;
  view) view "${2:-rigid}" ;;
  help | -h | --help) usage ;;
  *)
    usage; exit 2
    ;;
esac
