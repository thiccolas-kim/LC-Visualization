#!/usr/bin/env bash
# Review IIT reference images, registration stages and atlas overlays.
#
# Open references, registration or atlas in FSLeyes. The selected overlay comes from
# experiment 05. Review comparisons before archiving competing fits.
#
# Example from the project root
#     bash atlases/bianciardi/view_registration.sh references
#
# Source in the original export
#     47_Display-Bianciardi-Registration.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Presentation/QC launcher for the IIT -> AHEAD registration project.
# Does not perform registration or modify the existing atlas products.
set -euo pipefail
shopt -s nullglob
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
REG="${IIT_REG_OUT:-$ATL/registered_AHEAD_from_IIT}"
BASE="$ROOT/group_averages"
SYN="$REG/03_brainstem_SyN"
CMP="$SYN/LC_IC_SN_comparison_display"
IIT="$ATL/template/IIT"
T1="$IIT/IITmean_t1_256.nii.gz"
LABELS="$ATL/raw/1a.BrainstemNucleiAtlas_IIT/labels_probabilistic"
AHEAD="$REG/00_reference_QC/AHEAD_R1_brain_1mm.nii.gz"
R1="$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz"
PD="$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MTsat="$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
MTw="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
R2="$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz"
LUT="$CMP/common_brainstem_IIT.lut"
MAP="$CMP/label_mapping.csv"
NATIVE="$CMP/native_IIT_0.35"
# Ye uses the older common-brainstem LUT, NOT the IIT-specific LUT.
YE_DISPLAY="$ROOT/atlases/0_Display"
YE_LABEL="${YE_LABEL_PATH:-$YE_DISPLAY/full/Ye_combined.nii.gz}"
YE_LUT="${YE_LUT_PATH:-$YE_DISPLAY/common_brainstem.lut}"
SIF="$NIGHRES_CONTAINER"
mode="${1:-references}"
structure="${2:-combined}"
background="${3:-auto}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing/empty file: $1"; }
usage() { cat <<'EOF'
Usage:
  view_registration.sh references
  view_registration.sh registration [all|selected]
  view_registration.sh atlas [combined|LC|IC|SN] [auto|R1|MTw|R2star]
  view_registration.sh atlas-native [combined|LC|IC|SN]
  view_registration.sh atlas-registered [combined|LC|IC|SN] [auto|R1|MTw|R2star]
  view_registration.sh help
Environment overrides: LC_DISPLAY_ROOT, IIT_REG_OUT, IIT_T2_PATH, IIT_FA_PATH,
  NIGHRES_CONTAINER, FSLEYES_DRY_RUN=1 (print commands instead of opening).
  YE_LABEL_PATH, YE_LUT_PATH, YE_PROB_PATH (optional Ye overlay overrides).
Bianciardi atlas threshold is always 0.35. Atlas mode opens separate native
and AHEAD windows. Ye is loaded hidden in combined/LC AHEAD views using its
existing display conventions; it has not been nonlinearly registered to AHEAD.
EOF
}
[[ $# -le 3 ]] || die 'Too many arguments'
case "$mode" in help | -h | --help)
  usage; exit 0
  ;;
esac
[[ "${FSLEYES_DRY_RUN:-0}" == 1 ]] || command -v fsleyes >/dev/null || die 'Load FSL before running this script.'
args=()
start() {
  local z="$1"; shift
  args=(-s default -hc -wl "$@" -xz "$z" -yz "$z" -zz "$z")
}
add() {
  local p="$1"; shift
  need "$p"
  args+=("$p" "$@")
}
launch() {
  if [[ "${FSLEYES_DRY_RUN:-0}" == 1 ]]; then
    printf '%q ' fsleyes "${args[@]}"
    printf '\n'
  else fsleyes "${args[@]}" & fi
}
# Native contrasts have non-guaranteed filenames; require one unambiguous match.
find_contrast() {
  local contrast="$1" override="$2" f
  if [[ -n "$override" ]]; then
    need "$override"
    printf '%s\n' "$override"; return
  fi
  local -a matches=()
  while IFS= read -r -d '' f; do matches+=("$f"); done < <(find "$IIT" -maxdepth 1 -type f -iname "*${contrast}*256*.nii*" -print0)
  if ((${#matches[@]} != 1)); then
    matches=()
    while IFS= read -r -d '' f; do matches+=("$f"); done < <(find "$IIT" -maxdepth 1 -type f \( -iname "*${contrast}*.nii.gz" -o -iname "*${contrast}*.nii" \) -print0)
  fi
  ((${#matches[@]} == 1)) || die "Cannot uniquely resolve native IIT $contrast in $IIT. Set IIT_T2_PATH or IIT_FA_PATH to the exact file. Matches: ${matches[*]:-none}"
  printf '%s\n' "${matches[0]}"
}
exp_name() { case "$1" in
  05_T1w_T2w) echo '05 | T1w 50% + T2w 50%' ;;
  06_T2w_FA) echo '06 | T2w 50% + FA 50%' ;;
  08_intermediate) echo '08 | T1w 25% + T2w 50% + FA 25%' ;;
  *) echo "${1//_/ }" ;; esac; }
references() {
  local t2 fa
  t2=$(find_contrast t2 "${IIT_T2_PATH:-}")
  fa=$(find_contrast fa "${IIT_FA_PATH:-}")
  start 1800 0 -38.37062 -24.5
  add "$AHEAD" -n 'AHEAD | Original R1 reference' -dr 0.1 0.75
  add "$R1" -n 'N10 | R1 registration target' -dr 0.1 0.75 -d
  add "$PD" -n 'N10 | PD registration target' -dr 0 170 -d
  add "$MTsat" -n 'N10 | MTsat registration target' -dr 0 0.8 -d
  add "$T1" -n 'IIT native | T1w (unregistered)' -dr 0 1.55 -d
  add "$t2" -n 'IIT native | T2w (unregistered)' -d
  add "$fa" -n 'IIT native | FA (unregistered)' -dr 0 1 -d
  echo 'Native IIT and AHEAD are different spaces. Native images are for contrast inspection, not voxelwise alignment.' >&2
  launch
}
registration() {
  local selection="${2:-all}" d label
  case "$selection" in all | selected) ;; *) die 'Registration selection must be all or selected' ;; esac
  start 1800 0 -38.37062 -24.5
  add "$AHEAD" -n 'AHEAD | Original R1 reference' -dr 0.1 0.75
  add "$R1" -n 'N10 | R1 registration target' -dr 0.1 0.75 -d
  add "$T1" -n '00 | Original IIT T1w (native; unregistered)' -dr 0 1.55 -d
  add "$REG/01_global_rigid/T1w_rigid.nii.gz" -n '01 | IIT T1w global rigid' -dr 0 1.55 -d
  for d in "$REG/02_brainstem_linear/multi/01_rigid" "$REG/02_brainstem_linear/multi/02_similarity" "$REG/02_brainstem_linear/multi/03_affine"; do
    if [[ -s "$d/T1w_aligned.nii.gz" ]]; then
      label=$(basename "$d")
      add "$d/T1w_aligned.nii.gz" -n "Regional | ${label#*_}" -dr 0 1.55 -d
    else echo "WARNING: skipping missing regional result $d" >&2; fi
  done
  need "$REG/02_brainstem_linear/multi/02_similarity/T1w_aligned.nii.gz"
  local -a experiments=()
  if [[ "$selection" == selected ]]; then
    experiments=("$SYN/05_T1w_T2w" "$SYN/06_T2w_FA" "$SYN/08_intermediate")
  else
    experiments=("$SYN"/[0-9][0-9]_*)
  fi
  local n=0
  for d in "${experiments[@]}"; do
    if [[ -s "$d/T1w_aligned.nii.gz" && -f "$d/.complete" ]]; then
      label=$(exp_name "$(basename "$d")")
      add "$d/T1w_aligned.nii.gz" -n "SyN | $label" -dr 0 1.55 -d
      n=$((n + 1))
    elif [[ "$selection" == selected ]]; then
      die "Missing or incomplete SyN experiment: $d"
    elif [[ "$(basename "$d")" != 00_* ]]; then echo "WARNING: skipping incomplete experiment $d" >&2; fi
  done
  ((n > 0)) || die 'No completed SyN experiments found.'
  echo "Loaded $n completed nonlinear T1w images. Native IIT is not in AHEAD space." >&2
  launch
}
check_atlas() {
  case "$structure" in combined | LC | IC | SN) ;; *) die 'Select combined, LC, IC or SN' ;; esac
  case "$background" in auto | R1 | MTw | R2star) ;; *) die 'Select auto, R1, MTw or R2star' ;; esac
  [[ -f "$CMP/.complete" ]] || die 'Run view_nuclei.sh in build mode first.'
  need "$LUT"
  need "$MAP"
}
# Build a native-grid label image, preserving the exact mapping and overlap policy of view_nuclei.sh.
# Native labels are NOT transformed or resampled. Only newly generated QC files are written.
build_native() {
  need "$T1"
  local -a pycmd=(python3)
  if ! python3 -c 'import nibabel, numpy' >/dev/null 2>&1; then
    local rt
    if command -v apptainer >/dev/null; then rt=apptainer; elif command -v singularity >/dev/null; then rt=singularity; else die 'Need Python with nibabel/numpy or the Nighres container'; fi
    need "$SIF"
    pycmd=("$rt" exec --bind "$ROOT:$ROOT" --bind "$REG:$REG" "$SIF" python3)
  fi
  mkdir -p "$NATIVE"
  "${pycmd[@]}" - "$T1" "$LABELS" "$MAP" "$LUT" "$NATIVE" "$structure" <<'PY'
import csv, os, sys, tempfile
from pathlib import Path
import nibabel as nib
import numpy as np

refp, labels, mapping, lut, out = map(Path, sys.argv[1:6])
requested = sys.argv[6]
ref = nib.load(str(refp))
shape = ref.shape
if len(shape) != 3:
    raise ValueError("IIT T1w must be 3D")
with mapping.open() as f:
    rows = {r["source_map"]: r for r in csv.DictReader(f)}
colors = {}
for line in lut.read_text().splitlines():
    if line.strip() and not line.lstrip().startswith("#"):
        i, r, g, b, *name = line.split()
        colors[int(i)] = (float(r), float(g), float(b))
# Process one structure at a time to limit memory; reproduce view_nuclei.sh tie/LC priority.
selected = ["IC", "SN", "LC"] if requested == "combined" else [requested]
combined = np.zeros(shape, np.uint16)
score = np.zeros(shape, np.float32)
centres = []
for s in selected:
    best = np.zeros(shape, np.float32)
    lab = np.zeros(shape, np.uint16)
    for side in ("l", "r"):
        name = f"{s}_{side}.nii.gz"
        row = rows[name]
        idx = int(row["label_id"])
        rgb = tuple(float(row[k]) for k in ("red", "green", "blue"))
        if (
            idx <= 0
            or idx > 65535
            or idx not in colors
            or not np.allclose(rgb, colors[idx], atol=1e-6, rtol=0)
        ):
            raise ValueError(f"Invalid existing colour mapping: {name}")
        im = nib.load(str(labels / name))
        if im.shape != shape or not np.allclose(im.affine, ref.affine, atol=1e-4, rtol=0):
            raise ValueError(f"Native grid mismatch: {name}")
        x = im.get_fdata(dtype=np.float32)
        if not np.isfinite(x).all() or x.min() < -1e-5 or x.max() > 1.0001:
            raise ValueError(f"Invalid probabilities: {name}")
        take = x > best
        best[take] = x[take]
        lab[take] = idx
        if side == "r":
            vox = np.argwhere(x >= 0.35)
            if len(vox):
                centres.append(nib.affines.apply_affine(ref.affine, vox.mean(axis=0)))
        del x, take
    keep = best >= 0.35
    take = keep if s == "LC" else keep & (best > score)
    combined[take] = lab[take]
    score[take] = best[take]
    print(f"Native {s}: {int(keep.sum())} voxels at 0.35", file=sys.stderr)
    del best, lab, keep, take
if not centres or not np.any(combined):
    raise ValueError("No native labels at 0.35")
header = ref.header.copy()
header.set_data_dtype(np.uint16)
header.set_slope_inter(1, 0)
img = nib.Nifti1Image(combined, ref.affine, header)
# Retain the original native spatial forms/codes when present.
q, qc = ref.get_qform(coded=True)
s, sc = ref.get_sform(coded=True)
img.set_qform(q, int(qc))
img.set_sform(s, int(sc))
fd, tmp = tempfile.mkstemp(prefix=".native_", suffix=".nii.gz", dir=out)
os.close(fd)
try:
    nib.save(img, tmp)
    os.replace(tmp, out / f"{requested}_0.35.nii.gz")
finally:
    if os.path.exists(tmp):
        os.unlink(tmp)
# Native-world camera position, rather than incorrectly copying AHEAD coordinates.
print(" ".join(f"{v:.6f}" for v in np.mean(centres, axis=0)))
PY
}
native_atlas() {
  local pos z=1600
  local -a xyz
  pos=$(build_native)
  read -r -a xyz <<<"$pos"
  [[ "${#xyz[@]}" == 3 ]] || die 'Could not determine native world coordinates'
  case "$structure" in LC) z=2415 ;; IC | SN) z=1800 ;; esac
  start "$z" "${xyz[@]}"
  add "$T1" -n 'IIT | Original native T1w' -dr 0 1.55
  add "$NATIVE/${structure}_0.35.nii.gz" -n "IIT | Original $structure | 0.35" -ot label -l "$LUT" -a 65
  launch
}
# Reuse the existing Ye display products from ../earlier/view_atlas_library.sh.
# These are header-positioned in AHEAD for visual comparison, not a validated
# registration. Ye's own probability levels are not Bianciardi's 0.35 cutoff.
add_ye() {
  local p prob="${YE_PROB_PATH:-}"
  if [[ -s "$YE_LABEL" && -s "$YE_LUT" ]]; then
    add "$YE_LABEL" -n 'Ye 2020 | LC levels | header alignment only' -ot label -l "$YE_LUT" -a 65 -d
  else
    echo "WARNING: Ye composite or LUT missing: $YE_LABEL ; $YE_LUT" >&2
    echo 'Set YE_LABEL_PATH and YE_LUT_PATH to the existing Ye composite and its matching LUT.' >&2
  fi
  if [[ -z "$prob" ]]; then
    for p in "$YE_DISPLAY/full/LC/Ye_LC_probabilities.nii.gz" "$YE_DISPLAY/LC/Ye_LC_probabilities.nii.gz"; do
      if [[ -s "$p" ]]; then
        prob="$p"; break
      fi
    done
  fi
  if [[ -n "$prob" && -s "$prob" ]]; then
    add "$prob" -n 'Ye 2020 | LC probability >=0.25 | header alignment only' -ot volume -cm hot -dr 0.25 1 -cr 0.25 1 -a 70 -d
  else
    echo 'WARNING: optional Ye continuous probability overlay not found; set YE_PROB_PATH if needed.' >&2
  fi
  echo 'Ye is a visual LC comparator in native MNI2009b header placement, not a validated AHEAD registration.' >&2
}
registered_atlas() {
  local bg="$background" z=1600 label d n=0
  local -a xyz=(4.086349 -38.37062 -17)
  case "$structure" in LC)
    xyz=(4.086349 -38.37062 -24.5)
    z=2415
    ;;
  IC)
    xyz=(5 -33 -8)
    z=1800
    ;;
  SN)
    xyz=(10 -20 -12)
    z=1800
    ;;
  esac
  if [[ "$bg" == auto ]]; then case "$structure" in LC) bg=MTw ;; SN) bg=R2star ;; *) bg=R1 ;; esac; fi
  start "$z" "${xyz[@]}"
  # First image is visible; the other anatomical backgrounds start hidden.
  local -a r1args=(-n 'N10 | R1' -dr 0.1 0.75) mtwargs=(-n 'N10 | MTw echo 1' -dr 750 950) r2args=(-n 'N10 | R2star' -dr 0 50)
  [[ "$bg" == R1 ]] || r1args+=(-d)
  [[ "$bg" == MTw ]] || mtwargs+=(-d)
  [[ "$bg" == R2star ]] || r2args+=(-d)
  add "$R1" "${r1args[@]}"
  add "$MTw" "${mtwargs[@]}"
  add "$R2" "${r2args[@]}"
  add "$AHEAD" -n 'AHEAD | Original R1 reference' -dr 0.1 0.75 -d
  # These three experiments are the atlas products generated by scripts 45/46.
  for d in 05_T1w_T2w 06_T2w_FA 08_intermediate; do
    need "$CMP/$d/${structure}_0.35.nii.gz"
    label=$(exp_name "$d")
    add "$CMP/$d/${structure}_0.35.nii.gz" -n "SyN $label | $structure | 0.35" -ot label -l "$LUT" -a 65
    [[ "$d" == 08_intermediate ]] || args+=(-d)
    n=$((n + 1))
  done
  case "$structure" in combined | LC) add_ye ;; esac
  launch
}
case "$mode" in
  references)
    [[ $# -le 1 ]] || die 'references takes no extra arguments'
    references
    ;;
  registration)
    [[ $# -le 2 ]] || die 'registration takes only all or selected'
    registration "$@"
    ;;
  atlas)
    check_atlas
    for e in 05_T1w_T2w 06_T2w_FA 08_intermediate; do need "$CMP/$e/${structure}_0.35.nii.gz"; done
    native_atlas
    registered_atlas
    ;;
  atlas-native)
    [[ $# -le 2 ]] || die 'atlas-native takes only a structure'
    check_atlas
    native_atlas
    ;;
  atlas-registered)
    check_atlas
    registered_atlas
    ;;
  *)
    usage
    die "Unknown configuration: $mode"
    ;;
esac
