#!/usr/bin/env bash
# Register the 2009c template to AHEAD R1 using a global rigid fit.
#
# Prepare checks template grids and writes references. Rigid estimates the first transform.
# Use view for the aligned contrasts.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/edlow/register_global_rigid.sh view
#
# Source in the original export
#     48_Edlow-2009c-Global-Rigid.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Fresh Edlow registration. Never reads an old Edlow-to-AHEAD transform.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Edlow"
TPL=MNI152NLin2009cAsym
SRC="$ATL/template/$TPL"
PREFIX="$SRC/tpl-${TPL}"
T1="${PREFIX}_res-01_desc-brain_T1w.nii.gz"
T2="${PREFIX}_res-01_T2w.nii.gz"
PD="${PREFIX}_res-01_PD.nii.gz"
MASK="${PREFIX}_res-01_desc-brain_mask.nii.gz"
XFM="${PREFIX}_from-MNI152NLin6Asym_mode-image_xfm.h5"
RAW="$ATL/raw/AAN_LC_MNI152_1mm_v2p0.nii"
FIX_NATIVE="${AHEAD_R1_BRAIN:-${ROOT%/echoes_to_mni}/sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii}"
AVG="$ROOT/group_averages"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
NPD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
OUT="${EDLOW_REG_OUT:-$ATL/registered_AHEAD_from_2009c}"
PREP="$OUT/00_reference_QC"
RIGID="$OUT/01_global_rigid"
FIX="$PREP/AHEAD_R1_brain_1mm.nii.gz"
SIF="$NIGHRES_CONTAINER"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
require() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
need() { command -v "$1" >/dev/null || die "Missing command: $1"; }
prepare() {
  for p in "$T1" "$T2" "$PD" "$MASK" "$XFM" "$RAW" "$FIX_NATIVE" "$R1" "$NPD" "$SIF"; do require "$p"; done
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside container'
  local rt
  if command -v singularity >/dev/null; then rt=singularity; elif command -v apptainer >/dev/null; then rt=apptainer; else die 'No container runtime'; fi
  if [[ -f "$PREP/.complete" ]]; then
    require "$FIX"
    echo "Reusing $PREP"; return
  fi
  [[ ! -e "$PREP" ]] || die "Incomplete $PREP; inspect and rename before retrying"
  mkdir -p "$OUT"
  mkdir "$PREP"
  "$rt" exec --bind "$ROOT:$ROOT" --bind "$(dirname "$FIX_NATIVE"):$(dirname "$FIX_NATIVE")" --bind "$OUT:$OUT" "$SIF" python3 -u - "$PREP" "$FIX_NATIVE" "$T1" "$T2" "$PD" "$MASK" "$R1" "$NPD" "$RAW" <<'PY' | tee "$PREP/preparation.log"
import sys, json
from pathlib import Path
import nibabel as nib
import numpy as np
from nibabel.processing import resample_from_to

out = Path(sys.argv[1])
paths = list(map(Path, sys.argv[2:]))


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
        raise ValueError(f"Invalid 3D geometry: {p}")
    if qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0):
        raise ValueError(f"qform/sform mismatch: {p}")
    return im


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-3, rtol=0)


def save(data, aff, path):
    im = nib.Nifti1Image(np.asarray(data, dtype=np.float32), aff)
    im.set_qform(aff, code=1)
    im.set_sform(aff, code=1)
    nib.save(im, str(path))


ims = [load(p) for p in paths]
native, t1, t2, pd, mask, r1, npd, lc = ims
for im in (t2, pd, mask):
    if not same(t1, im):
        raise ValueError("2009c T1/T2/PD/mask grids differ; inspect before proceeding")
if not np.allclose(nib.affines.voxel_sizes(t1.affine), 1, atol=1e-3):
    raise ValueError("Expected 1 mm 2009c template")
if not same(r1, npd):
    raise ValueError("N10 R1/PD grids differ")
if not np.allclose(nib.affines.voxel_sizes(r1.affine), 0.5, atol=1e-3):
    raise ValueError("Expected 0.5 mm N10 grid")
# Verify the original LC is in the expected MNI6 physical grid; storage orientation may differ.
if lc.shape != (182, 218, 182) or not np.allclose(nib.affines.voxel_sizes(lc.affine), 1, atol=1e-3):
    raise ValueError("Unexpected original Edlow LC grid")
vox = nib.affines.voxel_sizes(native.affine)
if not np.allclose(native.affine[:3, :3], np.diag(np.diag(native.affine[:3, :3])), atol=1e-4):
    raise ValueError("Fixed reference is oblique; inspect first")
x = native.get_fdata(dtype=np.float32)
x = np.where(np.isfinite(x) & (x > 0), x, 0)
if (x > 0).sum() * np.prod(vox) < 100000 or (x > 0).mean() > 0.85:
    raise ValueError("Unexpected fixed foreground")
a = native.affine.copy()
a[:3, :3] = a[:3, :3] @ np.diag(1 / vox)
shape = tuple((np.ceil((np.array(native.shape) - 1) * vox).astype(int) + 1).tolist())
res = resample_from_to(nib.Nifti1Image(x, native.affine), (shape, a), order=1)
save(res.get_fdata(dtype=np.float32), a, out / "AHEAD_R1_brain_1mm.nii.gz")
# Matched skull-stripped auxiliary contrasts for regional experiments; leave originals intact.
m = mask.get_fdata() > 0
for name, im in [("T2w", t2), ("PDw", pd)]:
    d = im.get_fdata(dtype=np.float32)
    save(np.where(m & np.isfinite(d), d, 0), im.affine, out / f"2009c_{name}_brain.nii.gz")
meta = []
for p, im in zip(paths, ims):
    v = {
        "path": str(p),
        "shape": list(im.shape),
        "orientation": list(nib.aff2axcodes(im.affine)),
        "affine": im.affine.tolist(),
    }
    meta.append(v)
    print(json.dumps(v))
(out / "reference_geometry.json").write_text(json.dumps(meta, indent=2) + "\n")
PY
  for p in "$FIX" "$PREP/2009c_T2w_brain.nii.gz" "$PREP/2009c_PDw_brain.nii.gz"; do require "$p"; done
  touch "$PREP/.complete"
}
rigid() {
  need antsRegistration
  need antsApplyTransforms
  [[ -f "$PREP/.complete" ]] || die 'Run prepare first'
  for p in "$FIX" "$T1" "$PREP/2009c_T2w_brain.nii.gz" "$PREP/2009c_PDw_brain.nii.gz" "$XFM" "$RAW"; do require "$p"; done
  if [[ -f "$RIGID/.complete" ]]; then
    echo "Reusing $RIGID"; return
  fi
  [[ ! -e "$RIGID" ]] || die "Incomplete $RIGID; inspect and rename before retrying"
  mkdir "$RIGID"
  local -a cmd=(antsRegistration -d 3 --float 1 --verbose 1 --random-seed 12345 --output "[$RIGID/2009c_to_AHEAD_,$RIGID/T1w_rigid.nii.gz]" --interpolation Linear --winsorize-image-intensities '[0.005,0.995]' --use-histogram-matching 0 --initial-moving-transform "[$FIX,$T1,1]" --transform 'Rigid[0.1]' --metric "MI[$FIX,$T1,1,32,Regular,0.25]" --convergence '[1000x500x250x100,1e-6,10]' --shrink-factors 8x4x2x1 --smoothing-sigmas 3x2x1x0mm --collapse-output-transforms 1)
  printf '%q ' "${cmd[@]}" >"$RIGID/command.sh"
  printf '\n' >>"$RIGID/command.sh"
  "${cmd[@]}" 2>&1 | tee "$RIGID/registration.log"
  local mat="$RIGID/2009c_to_AHEAD_0GenericAffine.mat"
  require "$mat"
  # Reapply the same rigid transform to all contrasts (no separate optimization).
  antsApplyTransforms -d 3 --float 1 -i "$T1" -r "$FIX" -o "$RIGID/T1w_rigid.nii.gz" -n Linear -t "$mat"
  for c in T2w PDw; do
    antsApplyTransforms -d 3 --float 1 -i "$PREP/2009c_${c}_brain.nii.gz" -r "$FIX" -o "$RIGID/${c}_rigid.nii.gz" -n Linear -t "$mat"
  done
  # LC is a QC overlay only: original label -> MNI2009c -> AHEAD in one interpolation.
  antsApplyTransforms -d 3 --float 1 -i "$RAW" -r "$R1" -o "$RIGID/Edlow_LC_rigid_QC_N10.nii.gz" -n GenericLabel -t "$mat" -t "$XFM"
  printf '%s\n' "$mat" >"$RIGID/forward_transforms_2009c.txt"
  printf '%s\n' "$mat" "$XFM" >"$RIGID/forward_transforms_original_Edlow.txt"
  for p in "$RIGID/T1w_rigid.nii.gz" "$RIGID/T2w_rigid.nii.gz" "$RIGID/PDw_rigid.nii.gz" "$RIGID/Edlow_LC_rigid_QC_N10.nii.gz"; do require "$p"; done
  touch "$RIGID/.complete"
  echo "Fresh global rigid registration complete: $RIGID"
}
view() {
  need fsleyes
  [[ -f "$RIGID/.complete" ]] || die 'Run rigid first'
  local -a args=(-s default -hc -wl 0 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800
    "$FIX" -n 'AHEAD | Skull-stripped R1 (fixed)' -dr 0.1 0.75
    "$R1" -n 'N10 R1' -dr 0.1 0.75 -d
    "$NPD" -n 'N10 PD' -dr 0 170 -d
    "$MTW" -n 'N10 MTw' -dr 750 950 -d
    "$RIGID/T1w_rigid.nii.gz" -n '2009c | T1w global rigid' -d
    "$RIGID/T2w_rigid.nii.gz" -n '2009c | T2w global rigid' -d
    "$RIGID/PDw_rigid.nii.gz" -n '2009c | PDw global rigid' -d
    "$RIGID/Edlow_LC_rigid_QC_N10.nii.gz" -n 'Edlow LC | Rigid QC only' -ot mask -mc 0.16 0.53 0.87 -t 0.5 100000 -a 65 -d)
  local old="$ATL/template/Edlow-template_AHEAD.nii.gz"
  [[ ! -s "$old" ]] || args+=("$old" -n 'OLD Edlow registration | comparison only' -d)
  fsleyes "${args[@]}" &
}
case "${1:-help}" in
  prepare) prepare ;; rigid) rigid ;; all)
    prepare
    rigid
    ;;
  view) view ;; *) echo "Usage: $0 {prepare|rigid|all|view}" ;;
esac
