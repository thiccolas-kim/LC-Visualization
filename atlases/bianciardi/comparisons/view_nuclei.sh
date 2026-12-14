#!/usr/bin/env bash
# Compare the three projected nuclei at a shared threshold.
#
# Build compiles display volumes from the projection results. View opens existing combined
# or structure-specific overlays in FSLeyes.
#
# Example from the project root
#     bash atlases/bianciardi/comparisons/view_nuclei.sh view combined 0.35
#
# Source in the original export
#     46_Display-Bianciardi-LC-IC-SN-Comparison.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Compile three atlas structures for comparison, using the existing script-44 LUT.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
REG="${IIT_REG_OUT:-$ROOT/atlases/Biancardi/registered_AHEAD_from_IIT}"
WORK="$REG/03_brainstem_SyN"
OUT="$WORK/LC_IC_SN_comparison_display"
BASE="$ROOT/group_averages"
SIF="$NIGHRES_CONTAINER"
REF="$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz"
CROP="$WORK/00_preparation/R1_raw.nii.gz"
mode="${1:-all}"
structure="${2:-combined}"
threshold="${3:-0.35}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing file: $1"; }
case "$mode" in all | build | view) ;; *) die "Usage: $0 [all|build|view] [combined|LC|IC|SN] [0.25|0.35|both]" ;; esac
case "$structure" in combined | LC | IC | SN) ;; *) die 'Choose combined, LC, IC or SN' ;; esac
case "$threshold" in 0.25 | 0.35 | both) ;; *) die 'Choose 0.25, 0.35 or both' ;; esac
[[ $# -le 3 ]] || die 'Too many arguments'
if [[ "$mode" != view ]]; then
  need "$REF"
  need "$CROP"
  need "$SIF"
  if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No container runtime'; fi
  mkdir -p "$OUT"
  "$RT" exec --bind "$ROOT:$ROOT" --bind "$REG:$REG" "$SIF" python3 -u - "$WORK" "$OUT" "$CROP" "$REF" "$ROOT/atlases/Biancardi/archive" "${PREVIOUS_DISPLAY_DIR:-}" <<'PY'
from pathlib import Path
import sys, csv, shutil, os, json, hashlib
import numpy as np
import nibabel as nib

work, out, crop_path, ref_path, archive = map(Path, sys.argv[1:6])
override = sys.argv[6]
exp = ["05_T1w_T2w", "06_T2w_FA", "08_intermediate"]
stems = ["LC_l", "LC_r", "IC_l", "IC_r", "SN_l", "SN_r"]
names = [s + ".nii.gz" for s in stems]
# Prefer the currently used full atlas mapping, then the archived working compiler output.
candidates = [work / "08_intermediate" / "0_Display"] + sorted(
    archive.glob("**/0_Display"), reverse=True
)
if override:
    candidates = [Path(override)]
previous = None
for p in candidates:
    lut = p / "common_brainstem_IIT.lut"
    mapping = p / "label_mapping.csv"
    if not lut.is_file() or not mapping.is_file():
        continue
    with mapping.open() as f:
        rows = {r["source_map"]: r for r in csv.DictReader(f)}
    if all(n in rows for n in names):
        previous = p
        break
if previous is None:
    raise ValueError(
        "Cannot find the existing LUT and mapping for all six labels. Set PREVIOUS_DISPLAY_DIR to the working script-44 or archived compile_multicontrast.sh 0_Display directory. No new colours assigned."
    )
print("Reusing exact colours from:", previous)
lut = previous / "common_brainstem_IIT.lut"
mapping = previous / "label_mapping.csv"
colors = {}
for line in lut.read_text().splitlines():
    if not line.strip() or line.lstrip().startswith("#"):
        continue
    i, r, g, b, name = line.split(maxsplit=4)
    colors[int(i)] = (float(r), float(g), float(b), name)
ids = {}
for n in names:
    row = rows[n]
    i = int(row["label_id"])
    rgb = tuple(float(row[k]) for k in ("red", "green", "blue"))
    if (
        i <= 0
        or i > 65535
        or i not in colors
        or not np.allclose(rgb, colors[i][:3], atol=1e-6, rtol=0)
    ):
        raise ValueError(f"Previous LUT and mapping disagree: {n}")
    ids[n] = i
    print(n, "->", i, colors[i])
# Prevent accidental colour aliasing between different structures; L/R may share ID.
for a, b in [("LC", "IC"), ("LC", "SN"), ("IC", "SN")]:
    if {ids[n] for n in names if n.startswith(a + "_")} & {
        ids[n] for n in names if n.startswith(b + "_")
    }:
        raise ValueError(f"Existing mapping assigns same ID to {a} and {b}; inspect mapping")
ref = nib.load(str(ref_path))
crop = nib.load(str(crop_path))
shape = crop.shape
m = np.linalg.inv(ref.affine) @ crop.affine
st = np.rint(m[:3, 3]).astype(int)
if (
    not np.allclose(m[:3, :3], np.eye(3), atol=1e-4, rtol=0)
    or not np.allclose(st, m[:3, 3], atol=1e-4, rtol=0)
    or np.any(st < 0)
    or np.any(st + np.array(shape) > ref.shape)
):
    raise ValueError("Crop is not a subgrid of N10")
# Validate all inputs before touching output.
for e in exp:
    res = work / e / "atlas_QC_LC_IC_SN"
    if not (res / ".complete").is_file():
        raise ValueError(f"Run project_nuclei.sh first: {res}")
    for n in names:
        im = nib.load(str(res / "probabilistic_crop" / n))
        if im.shape != shape or not np.allclose(im.affine, crop.affine, atol=1e-4, rtol=0):
            raise ValueError(f"Grid mismatch: {e}/{n}")
marker = out / ".complete"
marker.unlink(missing_ok=True)
shutil.copyfile(lut, out / "common_brainstem_IIT.lut")
with (out / "label_mapping.csv").open("w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[names[0]]))
    w.writeheader()
    w.writerows(rows[n] for n in names)
(out / "color_source.txt").write_text(str(previous) + "\n")


def save(data, path):
    im = nib.Nifti1Image(data.astype(np.uint16, copy=False), crop.affine)
    im.set_qform(crop.affine, code=1)
    im.set_sform(crop.affine, code=1)
    tmp = path.with_name(".tmp_" + path.name)
    nib.save(im, str(tmp))
    os.replace(tmp, path)


for e in exp:
    res = work / e / "atlas_QC_LC_IC_SN"
    target = out / e
    target.mkdir(exist_ok=True)
    # Compute one bilateral winner per structure; use existing label IDs, not new colors.
    best = {s: np.zeros(shape, np.float32) for s in ("LC", "IC", "SN")}
    lab = {s: np.zeros(shape, np.uint16) for s in best}
    for n in names:
        s = n.split("_")[0]
        x = nib.load(str(res / "probabilistic_crop" / n)).get_fdata(dtype=np.float32)
        if not np.isfinite(x).all() or x.min() < -1e-5 or x.max() > 1.0001:
            raise ValueError(f"Invalid probability range: {e}/{n}")
        take = x > best[s]
        best[s][take] = x[take]
        lab[s][take] = ids[n]
        del x, take
    for t in (0.25, 0.35):
        combined = np.zeros(shape, np.uint16)
        score = np.zeros(shape, np.float32)
        for s in ("IC", "SN", "LC"):
            keep = best[s] >= t
            single = np.where(keep, lab[s], 0).astype(np.uint16)
            save(single, target / f"{s}_{t:.2f}.nii.gz")
            # Same historical LC priority, highest probability wins elsewhere.
            take = keep if s == "LC" else keep & (best[s] > score)
            combined[take] = lab[s][take]
            score[take] = best[s][take]
            print(e, s, t, "voxels:", int(keep.sum()))
        save(combined, target / f"combined_{t:.2f}.nii.gz")
marker.touch()
print("Completed comparison display:", out)
PY
fi
if [[ "$mode" != build ]]; then
  [[ -f "$OUT/.complete" ]] || die 'Run build first'
  need "$OUT/common_brainstem_IIT.lut"
  command -v fsleyes >/dev/null || die 'Load FSL before opening FSLeyes'
  # Approximate midbrain starting coordinates for IC/SN; LC uses established coordinates.
  case "$structure" in
    SN)
      xyz=(10 -20 -12)
      zoom=1800
      ;;
    IC)
      xyz=(5 -33 -8)
      zoom=1800
      ;;
    LC)
      xyz=(4.086349 -38.37062 -24.5)
      zoom=2415
      ;;
    combined)
      xyz=(4.086349 -38.37062 -17)
      zoom=1600
      ;;
  esac
  args=(-s default -hc -wl "${xyz[@]}" -xz "$zoom" -yz "$zoom" -zz "$zoom")
  add() {
    local p="$1"; shift
    need "$p"
    args+=("$p" "$@")
  }
  mtw=(-n 'N10 MTw Echo 1' -dr 750 950)
  r2=(-n 'N10 R2star' -dr 0 50)
  r1=(-n 'N10 R1' -dr 0.1 0.75)
  case "$structure" in SN)
    mtw+=(-d)
    r1+=(-d)
    ;;
  IC)
    mtw+=(-d)
    r2+=(-d)
    ;;
  *)
    r1+=(-d)
    r2+=(-d)
    ;;
  esac
  add "$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" "${mtw[@]}"
  add "$REF" "${r1[@]}"
  add "$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz" "${r2[@]}"
  add "$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" -n 'N10 PD' -dr 0 170 -d
  add "$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" -n 'N10 MTsat' -dr 0 0.8 -d
  thresholds=("$threshold")
  [[ "$threshold" != both ]] || thresholds=(0.25 0.35)
  for e in 05_T1w_T2w 06_T2w_FA 08_intermediate; do
    case "$e" in 05*) label='05 | T1w 50 T2w 50' ;; 06*) label='06 | T2w 50 FA 50' ;; 08*) label='08 | T1w 25 T2w 50 FA 25' ;; esac
    for t in "${thresholds[@]}"; do
      add "$OUT/$e/${structure}_${t}.nii.gz" -n "$label | $structure | $t" -ot label -l "$OUT/common_brainstem_IIT.lut" -a 65
      if [[ "$e" != 08_intermediate || ("$threshold" == both && "$t" == 0.25) ]]; then args+=(-d); fi
    done
  done
  fsleyes "${args[@]}" &
fi
