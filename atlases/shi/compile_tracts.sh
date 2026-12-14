#!/usr/bin/env bash
# Build and inspect the five Shi tract groups.
#
# Compile the projected maps for the 0.25 and 0.35 displays. Use view to compare the new
# transfer with earlier overlays.
#
# Example from the project root
#     bash atlases/shi/compile_tracts.sh qc
#
# Source in the original export
#     54_Compile-Display-Shi-Edlow03.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Build historical five-group Shi display from completed project_via_edlow.sh. No new registration.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases"
SHI="$ATL/Shi"
AVG="$ROOT/group_averages"
REG="$SHI/registered_AHEAD_from_Edlow03"
OUT="$REG/display"
SYN="${EDLOW_REG_OUT:-$ATL/Edlow/registered_AHEAD_from_2009c}/03_brainstem_SyN/03_T1w_PDw"
EDLOW="$SYN/atlas_final_5"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
MT="$AVG/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
R2="$AVG/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz"
LUT="$REG/common_brainstem_source.lut"
CROP="$SYN/../00_preparation/R1_raw.nii.gz"
SIF="$NIGHRES_CONTAINER"
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
build() {
  [[ -f "$REG/.complete" ]] || die 'Complete project_via_edlow.sh build first'
  [[ ! -e "$OUT" ]] || die "Display exists: $OUT (use view; no overwrite)"
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside container'
  for p in "$R1" "$CROP" "$LUT" "$SIF" "$REG/projection_outputs.sha256"; do need "$p"; done
  (cd "$REG" && sha256sum -c projection_outputs.sha256)
  if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No container runtime'; fi
  mkdir "$REG/.display.lock" || die 'Build lock exists'
  trap 'rmdir "$REG/.display.lock"' EXIT
  STAGE=$(mktemp -d "$REG/.display_build.XXXXXXXX")
  trap 'rmdir "$REG/.display.lock"; [[ ! -d "$STAGE" ]] || echo "Unpromoted build retained: $STAGE" >&2' EXIT
  cp "$LUT" "$STAGE/common_brainstem.lut"
  "$RT" exec --bind "$ROOT:$ROOT" "$SIF" python3 -u - "$REG" "$STAGE" "$R1" "$CROP" <<'PY'
import csv, sys
from pathlib import Path
import nibabel as nib
import numpy as np

reg, out, ref, crop = map(Path, sys.argv[1:])
f = nib.load(str(ref))
c = nib.load(str(crop))
m = np.linalg.inv(f.affine) @ c.affine
start = np.rint(m[:3, 3]).astype(int)
stop = start + np.array(c.shape)
if (
    not np.allclose(m[:3, :3], np.eye(3), atol=1e-4, rtol=0)
    or not np.allclose(m[:3, 3], start, atol=1e-4, rtol=0)
    or np.any(start < 0)
    or np.any(stop > f.shape)
):
    raise ValueError("Crop must be exact N10 subgrid")
sl = tuple(slice(a, b) for a, b in zip(start, stop))
groups = {"LL": 16, "SCPCR": 17, "SCPCT": 18, "SCPSC": 19, "ML": 20}
rows = {}
for line in (out / "common_brainstem.lut").read_text().splitlines():
    p = line.split(maxsplit=4)
    if not p or p[0].startswith("#"):
        continue
    i = int(p[0])
    rgb = tuple(map(float, p[1:4]))
    if i in rows or not all(0 <= v <= 1 for v in rgb):
        raise ValueError(f"Invalid LUT row: {line}")
    rows[i] = (rgb, p[4])
for g, i in groups.items():
    if i not in rows:
        raise ValueError(f"Missing historical LUT ID {i} for {g}")
if len({rows[i][0] for i in groups.values()}) != len(groups):
    raise ValueError("Historical display colors are not unique; inspect LUT")


def save(a, name, dtype):
    full = np.zeros(f.shape, dtype=dtype)
    full[sl] = a
    im = nib.Nifti1Image(full, f.affine)
    im.set_qform(f.affine, code=1)
    im.set_sform(f.affine, code=1)
    nib.save(im, str(out / name))


def read(g, side):
    p = reg / "probabilistic_crop" / f"{g}{side}_AHEAD.nii.gz"
    im = nib.load(str(p))
    a = np.asarray(im.dataobj, dtype=np.float32)
    if (
        im.shape != c.shape
        or not np.allclose(im.affine, c.affine, atol=1e-4, rtol=0)
        or not np.isfinite(a).all()
        or a.min() < -1e-5
        or a.max() > 1.00001
    ):
        raise ValueError(f"Invalid projected map: {p}")
    return np.clip(a, 0, 1)


best = np.zeros(c.shape, np.float32)
label = np.zeros(c.shape, np.uint16)
counts = {}
with (out / "label_mapping.csv").open("w", newline="") as h:
    w = csv.writer(h)
    w.writerow(["structure", "label_id", "red", "green", "blue", "hex", "lut_name"])
    for g, i in groups.items():
        rgb, name = rows[i]
        hx = "#" + "".join(f"{round(x * 255):02X}" for x in rgb)
        w.writerow([g, i, *rgb, hx, name])
        print(g, i, hx, name)
        a = np.maximum(read(g, "L"), read(g, "R"))
        take = (a > best) | ((a == best) & (a > 0) & (i < label))
        best[take] = a[take]
        label[take] = i
        for t in (0.25, 0.35):
            mask = a >= t
            counts[g, t] = int(mask.sum())
            save(np.where(mask, i, 0), f"{g}_{t:.2f}.nii.gz", np.uint16)
with (out / "display_qc.csv").open("w", newline="") as h:
    w = csv.writer(h)
    w.writerow(
        [
            "group",
            "threshold",
            "group_voxels_before_overlap",
            "combined_voxels",
            "voxels_lost_to_overlap",
        ]
    )
    for t in (0.25, 0.35):
        d = np.where(best >= t, label, 0).astype(np.uint16)
        save(d, f"Shi_{t:.2f}_combined.nii.gz", np.uint16)
        for g, i in groups.items():
            n = int((d == i).sum())
            orig = counts[g, t]
            w.writerow([g, t, orig, n, orig - n])
            print(g, t, orig, n)
            if not n:
                print("WARNING: group absent in combined display:", g, t)
(out / "README.txt").write_text(
    "Display only: max of bilateral continuous maps per group, then highest probability across five groups, smaller historical label ID breaks ties. Values >= threshold retained. Independent tract probability and binary maps remain unchanged. Output is full N10 grid with zeros outside the selected Edlow warp crop. Shared LUT snapshot retains original IDs and colors.\n"
)
PY
  touch "$STAGE/.complete"
  mv -T "$STAGE" "$OUT"
  echo "Built $OUT"
}
view() {
  [[ -f "$OUT/.complete" ]] || die 'Run build first'
  command -v fsleyes >/dev/null || die 'Load FSLeyes first'
  local group="${1:-combined}" t="${2:-0.35}" mode="${3:-new}" p n lo hi v file
  case "$group" in combined | LL | SCPCR | SCPCT | SCPSC | ML) ;; *) die 'Choose combined, LL, SCPCR, SCPCT, SCPSC or ML' ;; esac
  case "$t" in 0.25 | 0.35 | both) ;; *) die 'Choose 0.25, 0.35 or both' ;; esac
  case "$mode" in new | compare) ;; *) die 'Choose new or compare' ;; esac
  args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
  for n in MTw R1 MTsat PD R2star; do
    case "$n" in MTw)
      p="$MTW"
      lo=750
      hi=950
      ;;
    R1)
      p="$R1"
      lo=.1
      hi=.75
      ;;
    MTsat)
      p="$MT"
      lo=0
      hi=.8
      ;;
    PD)
      p="$PD"
      lo=0
      hi=170
      ;;
    R2star)
      p="$R2"
      lo=0
      hi=50
      ;;
    esac
    need "$p"
    args+=("$p" -ot volume -n "N10 $n" -dr "$lo" "$hi")
    [[ "$n" == MTw ]] || args+=(-d)
  done
  if [[ "$mode" == compare ]]; then
    for v in 0.25 0.35; do
      p="$ATL/0_Display/full/Shi_${v}_combined.nii.gz"
      need "$p"
      args+=("$p" -ot label -l "$OUT/common_brainstem.lut" -n "Shi OLD $v" -a 65 -d)
    done
  fi
  # Optional anatomy comparisons use the new Edlow and established Ye label displays.
  p="$EDLOW/Edlow_03_combined.nii.gz"
  if [[ -s "$p" && -s "$EDLOW/common_brainstem_Edlow.lut" ]]; then args+=("$p" -ot label -l "$EDLOW/common_brainstem_Edlow.lut" -n 'Edlow 03 five structures' -a 65 -d); fi
  p="$ATL/0_Display/full/Ye_combined.nii.gz"
  if [[ -s "$p" ]]; then args+=("$p" -ot label -l "$OUT/common_brainstem.lut" -n 'Ye probability bands' -a 75 -d); fi
  for v in 0.25 0.35; do
    [[ "$t" == both || "$t" == "$v" ]] || continue
    if [[ "$group" == combined ]]; then file="Shi_${v}_combined"; else file="${group}_${v}"; fi
    p="$OUT/$file.nii.gz"
    need "$p"
    args+=("$p" -ot label -l "$OUT/common_brainstem.lut" -n "Shi NEW | $group | $v" -a 65)
    if [[ "$t" == both && "$v" == 0.25 ]]; then args+=(-d); fi
  done
  fsleyes "${args[@]}"
}
case "${1:-help}" in
  build) build ;;
  view)
    shift
    view "$@"
    ;;
  qc)
    [[ -f "$OUT/.complete" ]] || die 'Run build first'
    cat "$OUT/label_mapping.csv" "$OUT/display_qc.csv"
    ;;
  *) echo "Usage: $0 build | view [combined|LL|SCPCR|SCPCT|SCPSC|ML] [0.25|0.35|both] [new|compare] | qc" ;;
esac
