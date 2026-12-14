#!/usr/bin/env bash
# Project the selected IIT experiment 05 and preview retention of its dependencies.
#
# Build the five-structure atlas from 05_T1w_T2w before considering archive. The archive
# action moves other experiments. Review plan first.
#
# Example from the project root
#     bash atlases/bianciardi/retain_selected_atlas.sh plan
#
# Source in the original export
#     47_Consolidate-Bianciardi-Experiment05.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Preserve experiment 05 and its exact dependency chain. Build before archiving.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
REG="${IIT_REG_OUT:-$ATL/registered_AHEAD_from_IIT}"
WORK="$REG/03_brainstem_SyN"
EXP="$WORK/05_T1w_T2w"
FINAL="$EXP/atlas_final_5"
RAW="$ATL/raw/1a.BrainstemNucleiAtlas_IIT"
LABELS="$RAW/labels_probabilistic"
IIT="$ATL/template/IIT"
REF="$ROOT/group_averages/MPM/R1map/N10/R1map_N10_mean.nii.gz"
CROP="$WORK/00_preparation/R1_raw.nii.gz"
SIF="$NIGHRES_CONTAINER"
MODE="${1:-plan}"
GROUP="${2:-combined}"
THR="${3:-0.35}"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
case "$MODE" in build | plan | archive | view) ;; *) die "Usage: $0 build | plan | archive | view [combined|LC|SN|IC|PAG|DR] [0.25|0.35|both]" ;; esac
[[ -d "$ATL" && ! -L "$ATL" && -d "$EXP" && -d "$RAW" ]] || die 'Expected atlas/experiment layout not found'
[[ ! -L "$ATL/archive" && ! -L "$FINAL" ]] || die 'Unexpected symlink in output/archive path'
if [[ "$MODE" != view ]]; then
  [[ $# -le 1 ]] || die 'Unexpected arguments'
  [[ -f "$EXP/.complete" ]] || die 'Experiment 05 is not complete'
  for p in "$EXP/forward_transforms.txt" "$EXP/command.sh" "$EXP/qc.json" "$CROP" "$REF" "$IIT/IITmean_t1_256.nii.gz" "$IIT/T2w.nii.gz" "$IIT/FA.nii.gz"; do need "$p"; done
  mapfile -t CHAIN <"$EXP/forward_transforms.txt"
  ((${#CHAIN[@]} >= 2)) || die 'Incomplete transformation chain'
  [[ "${CHAIN[0]}" == "$EXP/"*Warp.nii.gz && "${CHAIN[0]}" != *InverseWarp.nii.gz ]] || die 'Expected experiment 05 forward warp'
  for p in "${CHAIN[@]:1}"; do [[ "$p" == "$REG/"*.mat ]] || die "Unexpected linear dependency: $p"; done
  ARGS=()
  for p in "${CHAIN[@]}"; do
    need "$p"
    ARGS+=(-t "$p")
  done
fi
if [[ "$MODE" == build || "$MODE" == archive ]]; then
  mkdir "$ATL/.consolidate05.lock" 2>/dev/null || die 'Lock exists: check for a running consolidation before removing it'
  trap 'rmdir "$ATL/.consolidate05.lock"' EXIT
fi
if [[ "$MODE" == build ]]; then
  [[ ! -e "$FINAL" ]] || die "Output already exists: $FINAL (use view or archive; no overwrite)."
  command -v antsApplyTransforms >/dev/null || die 'Load ANTs (SCWRAP ants latest) first'
  [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container'
  need "$SIF"
  if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No container runtime'; fi
  STAGE=$(mktemp -d "$EXP/.atlas_final_5_build.XXXXXXXX")
  trap 'rmdir "$ATL/.consolidate05.lock"; if [[ -d "$STAGE" ]]; then echo "Build not promoted; inspect $STAGE" >&2; fi' EXIT
  mkdir "$STAGE"/{probabilistic_crop,display,binary_0.35,binary_0.25}
  # Source selection and exact colour recovery BEFORE projection. No invented colours.
  "$RT" exec --bind "$ROOT:$ROOT" "$SIF" python3 -u - "$ATL" "$LABELS" "$STAGE" "$EXP" "$CROP" "$REF" "$IIT/IITmean_t1_256.nii.gz" "${PREVIOUS_DISPLAY_DIR:-}" "${CHAIN[0]}" <<'PY'
import csv, json, shlex, sys, shutil, re
from pathlib import Path
import numpy as np
import nibabel as nib

atl, labels, out, exp, crop, ref, t1 = map(Path, sys.argv[1:8])
override = sys.argv[8]
warp = Path(sys.argv[9])
# Inspect saved optimizer command, not just directory name.
args = shlex.split((exp / "command.sh").read_text())
metrics = [args[i + 1] for i, a in enumerate(args) if a == "--metric"]
if any(not m.startswith("MI[") or not m.endswith("]") for m in metrics):
    raise ValueError(f"Unexpected metrics: {metrics}")
parsed = [m[3:-1].split(",") for m in metrics]
actual = {(Path(m[0]).name, Path(m[1]).name, float(m[2])) for m in parsed}
expected = {
    ("fixed_R1_reg.nii.gz", "moving_T1w_reg.nii.gz", 0.5),
    ("fixed_PD_reg.nii.gz", "moving_T2w_reg.nii.gz", 0.5),
}
if len(metrics) != 2 or actual != expected:
    raise ValueError(f"Unexpected optimizer weights: {metrics}")
q = json.loads((exp / "qc.json").read_text())
print("Nonpositive Jacobians:", q["jacobian_nonpositive_voxels"])
if q["jacobian_nonpositive_voxels"]:
    print("WARNING: nonpositive Jacobians; inspect before using atlas")
files = {p.name[:-7].casefold(): p for p in labels.glob("*.nii.gz") if not p.name.startswith(".")}


def choose(group, bases, allow_midline):
    for b in bases:
        if allow_midline and b.casefold() in files:
            return [(group, files[b.casefold()])]
        if all((b + "_" + s).casefold() in files for s in ("l", "r")):
            return [(group, files[(b + "_" + s).casefold()]) for s in ("l", "r")]
    raise ValueError(f"Missing expected {group} maps ({bases}); available stems: {sorted(files)}")


selected = choose("LC", ["LC"], False)
try:
    selected += choose("SN", ["SN"], False)
except ValueError:
    selected += choose("SN", ["SN1"], False) + choose("SN", ["SN2"], False)
selected += choose("IC", ["IC"], False) + choose("PAG", ["PAG"], True) + choose("DR", ["DR"], True)
names = [p.name for _, p in selected]
# Prefer the last active full IIT atlas mapping; fall back to historical full mappings.
work = exp.parent
candidates = [work / "08_intermediate" / "0_Display", work / "LC_IC_SN_comparison_display"]
candidates += sorted((atl / "archive").glob("**/0_Display"), reverse=True)
if override:
    candidates = [Path(override)]
for d in candidates:
    lut = d / "common_brainstem_IIT.lut"
    mapping = d / "label_mapping.csv"
    if not lut.is_file() or not mapping.is_file():
        continue
    with mapping.open() as f:
        rows = {r["source_map"]: r for r in csv.DictReader(f)}
    if all(n in rows for n in names):
        break
else:
    raise ValueError(
        "No previous complete colour mapping for selected maps. Set PREVIOUS_DISPLAY_DIR to a full previous IIT display directory. No new colours assigned."
    )
colors = {}
for line in lut.read_text().splitlines():
    if not line.strip() or line.lstrip().startswith("#"):
        continue
    i, r, g, b, name = line.split(maxsplit=4)
    i = int(i)
    rgb = tuple(map(float, (r, g, b)))
    if i in colors or not all(0 <= v <= 1 for v in rgb):
        raise ValueError(f"Invalid LUT: {line}")
    colors[i] = rgb
owners = {}
rgbowners = {}
for group, p in selected:
    r = rows[p.name]
    i = int(r["label_id"])
    rgb = tuple(float(r[k]) for k in ("red", "green", "blue"))
    if not 0 < i <= 65535 or i not in colors or not np.allclose(rgb, colors[i], atol=1e-6, rtol=0):
        raise ValueError(f"LUT mismatch: {p.name}")
    if i in owners and owners[i] != group:
        raise ValueError(f"ID collision: {group}, {owners[i]}")
    if colors[i] in rgbowners and rgbowners[colors[i]] != group:
        raise ValueError(f"Colour collision between structures: {group}")
    owners[i] = group
    rgbowners[colors[i]] = group
    print(group, p.name, "ID", i, "RGB", rgb)
    r["structure"] = group
shutil.copyfile(lut, out / "common_brainstem_IIT.lut")
with (out / "label_mapping.csv").open("w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[names[0]]))
    w.writeheader()
    w.writerows(rows[n] for n in names)
(out / "color_source.txt").write_text(str(d) + "\n")


def load(p):
    im = nib.load(str(p))
    q, qc = im.get_qform(coded=True)
    s, sc = im.get_sform(coded=True)
    if not np.isfinite(im.affine).all() or (qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0)):
        raise ValueError(f"Bad geometry: {p}")
    return im


source = load(t1)
fixed = load(ref)
cropped = load(crop)
w = load(warp)
if source.shape != (256, 256, 256) or fixed.shape != (394, 466, 378):
    raise ValueError("Unexpected source or target shape")
if not np.allclose(source.header.get_zooms()[:3], 1) or not np.allclose(
    fixed.header.get_zooms()[:3], 0.5
):
    raise ValueError("Unexpected voxel spacing")
m = np.linalg.inv(fixed.affine) @ cropped.affine
st = np.rint(m[:3, 3]).astype(int)
if (
    not np.allclose(m[:3, :3], np.eye(3), atol=1e-4, rtol=0)
    or not np.allclose(st, m[:3, 3], atol=1e-4, rtol=0)
    or np.any(st < 0)
    or np.any(st + np.array(cropped.shape) > fixed.shape)
):
    raise ValueError("Crop not exact subgrid of N10")
if w.shape[:3] != cropped.shape or not np.allclose(w.affine, cropped.affine, atol=1e-4, rtol=0):
    raise ValueError("Warp grid mismatch")
for group, p in selected:
    im = load(p)
    x = im.get_fdata(dtype=np.float32)
    if (
        im.shape != source.shape
        or not np.allclose(im.affine, source.affine, atol=1e-4, rtol=0)
        or not np.isfinite(x).all()
        or x.min() < -1e-5
        or x.max() > 1.0001
        or x.max() <= 0
    ):
        raise ValueError(f"Invalid source probability map: {p}")
(out / "selected_maps.txt").write_text("".join(str(p) + "\n" for _, p in selected))
PY
  mapfile -t MAPS <"$STAGE/selected_maps.txt"
  sha256sum "$EXP/command.sh" "$EXP/forward_transforms.txt" "${CHAIN[@]}" "$CROP" "$REF" "${MAPS[@]}" >"$STAGE/inputs.sha256"
  for p in "${MAPS[@]}"; do
    echo "Projecting $(basename "$p")"
    antsApplyTransforms -d 3 --float 1 -i "$p" -r "$CROP" -o "$STAGE/probabilistic_crop/$(basename "$p")" -n Linear "${ARGS[@]}"
  done
  "$RT" exec --bind "$ROOT:$ROOT" "$SIF" python3 -u - "$STAGE" "$CROP" "$REF" <<'PY'
import csv, sys
from pathlib import Path
import numpy as np
import nibabel as nib

out, crop, ref = map(Path, sys.argv[1:])
crop = nib.load(str(crop))
ref = nib.load(str(ref))
shape = crop.shape
start = np.rint((np.linalg.inv(ref.affine) @ crop.affine)[:3, 3]).astype(int)
sl = tuple(slice(a, a + b) for a, b in zip(start, shape))
with (out / "label_mapping.csv").open() as f:
    rows = list(csv.DictReader(f))
groups = ["IC", "SN", "PAG", "DR", "LC"]
best = {g: np.zeros(shape, np.float32) for g in groups}
labs = {g: np.zeros(shape, np.uint16) for g in groups}
edge = np.zeros(shape, bool)
for ax in range(3):
    s = [slice(None)] * 3
    s[ax] = slice(0, 4)
    edge[tuple(s)] = True
    s[ax] = slice(-4, None)
    edge[tuple(s)] = True


# Store full-grid labels/masks; keep probability maps on the exact crop, no extrapolation.
def save(x, p, dtype):
    full = np.zeros(ref.shape, dtype=dtype)
    full[sl] = x
    im = nib.Nifti1Image(full, ref.affine)
    im.set_qform(ref.affine, code=1)
    im.set_sform(ref.affine, code=1)
    nib.save(im, str(p))


qc = []
for r in rows:
    n = r["source_map"]
    g = r["structure"]
    im = nib.load(str(out / "probabilistic_crop" / n))
    x = im.get_fdata(dtype=np.float32)
    if (
        im.shape != shape
        or not np.allclose(im.affine, crop.affine, atol=1e-4, rtol=0)
        or not np.isfinite(x).all()
        or x.min() < -1e-5
        or x.max() > 1.0001
    ):
        raise ValueError(f"Invalid projected map {n}")
    x = np.clip(x, 0, 1)
    take = x > best[g]
    best[g][take] = x[take]
    labs[g][take] = int(r["label_id"])
    n25 = int((x >= 0.25).sum())
    n35 = int((x >= 0.35).sum())
    border = int(((x >= 0.35) & edge).sum())
    qc.append([g, n, float(x.max()), n25, n35, border])
    if not n35 or border:
        print(f"WARNING {n}: {n35} voxels >=0.35, {border} near crop edge; inspect")
    for t in (0.25, 0.35):
        save(x >= t, out / f"binary_{t:.2f}" / n, np.uint8)
with (out / "label_qc.csv").open("w") as f:
    w = csv.writer(f)
    w.writerow(
        [
            "structure",
            "source_map",
            "max_probability",
            "voxels_ge_0.25",
            "voxels_ge_0.35",
            "voxels_ge_0.35_within_2mm_crop_edge",
        ]
    )
    w.writerows(qc)
for t in (0.25, 0.35):
    combined = np.zeros(shape, np.uint16)
    score = np.zeros(shape, np.float32)
    for g in groups:
        keep = best[g] >= t
        if not keep.any():
            raise ValueError(f"{g} empty at {t}; no atlas promoted")
        save(np.where(keep, labs[g], 0), out / "display" / f"{g}_{t:.2f}.nii.gz", np.uint16)
        take = keep if g == "LC" else keep & (best[g] > score)
        combined[take] = labs[g][take]
        score[take] = best[g][take]
    for g in groups:
        if not np.isin(combined, np.unique(labs[g][labs[g] != 0])).any():
            raise ValueError(f"{g} completely obscured by overlap at {t}")
    save(combined, out / "display" / f"combined_{t:.2f}.nii.gz", np.uint16)
(out / "README.txt").write_text(
    "Experiment 05 (T1w–R1 50%, T2w–PD 50%); existing global and regional linear chain + rectangular-mask SyN. Probability maps are on the saved crop; binary and display volumes are on the full N10 grid with zeros outside the crop. Combined: LC priority, otherwise highest probability; individual masks retain overlaps. Preliminary registration, not anatomical validation. Original colour mapping copied without edits.\n"
)
PY
  sha256sum -c "$STAGE/inputs.sha256" >/dev/null
  (
    cd "$STAGE"
    find display probabilistic_crop binary_0.25 binary_0.35 -type f -print0 | sort -z | xargs -0 sha256sum
    sha256sum common_brainstem_IIT.lut label_mapping.csv label_qc.csv selected_maps.txt color_source.txt inputs.sha256 README.txt
  ) >"$STAGE/outputs.sha256"
  touch "$STAGE/.complete"
  mv -T -- "$STAGE" "$FINAL"
  echo "Built $FINAL. Inspect view and label_qc.csv before archive."
  exit 0
fi
if [[ "$MODE" == plan || "$MODE" == archive ]]; then
  if [[ "$MODE" == archive ]]; then
    [[ -f "$FINAL/.complete" ]] || die 'Build and inspect the new atlas before archiving'
    (
      cd "$FINAL"
      sha256sum -c outputs.sha256 >/dev/null
    )
    sha256sum -c "$FINAL/inputs.sha256" >/dev/null
  fi
  python3 - "$ATL" "$REG" "$EXP" "$FINAL" "$RAW" "$MODE" "${CHAIN[@]}" <<'PY'
from pathlib import Path
import sys, os, csv, datetime, re

atl, reg, exp, final, raw = map(Path, sys.argv[1:6])
mode = sys.argv[6]
chain = [Path(p) for p in sys.argv[7:]]


def within(p, base):
    return p == base or base in p.parents


# Keep only the chosen atlas source release, exact template files and experiment dependencies.
# Keep complete prep and selected linear stages for audit/reproducibility; alternative branches move.
keep = {
    atl / "archive",
    atl / ".consolidate05.lock",
    raw,
    final,
    reg / "00_reference_QC",
    reg / "01_global_rigid",
    reg / "02_brainstem_linear" / "00_preparation",
    reg / "03_brainstem_SyN" / "00_preparation",
}
keep.update(
    atl / "template" / "IIT" / n for n in ("IITmean_t1_256.nii.gz", "T2w.nii.gz", "FA.nii.gz")
)
for p in chain[1:]:
    keep.add(p.parent)
# Experiment 05 original transform files, QC, logs and aligned images remain; prior atlas builds move.
old_re = re.compile(r"^(atlas|0_display|lc_ic_sn|\.atlas_final_5_build)", re.I)
for p in exp.iterdir():
    if p == final or not old_re.match(p.name):
        keep.add(p)
for p in chain:
    if not p.is_file() or not within(p, atl):
        raise ValueError(f"Invalid chain dependency: {p}")
for p in keep:
    if p.exists() and p.is_symlink():
        raise ValueError(f"Unexpected retained symlink: {p}")
# Plan using path prefixes, never follow symlink directories.
items = []


def visit(p):
    if p in keep:
        return
    if any(within(k, p) for k in keep):
        if p.is_symlink() or not p.is_dir():
            raise ValueError(f"Invalid parent of retained paths: {p}")
        for c in sorted(p.iterdir()):
            visit(c)
    else:
        items.append(p)


for p in sorted(atl.iterdir()):
    visit(p)
# Shared 0_Display: archive only Bianciardi-specific NIfTIs/files, never shared LUTs or other atlas families.
shared = atl.parent / "0_Display"
if shared.is_dir() and not shared.is_symlink():
    for base, dirs, files in os.walk(shared, followlinks=False):
        dirs[:] = [d for d in dirs if not (Path(base) / d).is_symlink()]
        for name in files:
            if re.match(r"^bianc(?:i)?ardi(?:[_.-]|$)", name, re.I):
                items.append(Path(base) / name)
# Archive in a single snapshot and record original and destination paths.
snap = (
    atl
    / "archive"
    / (datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S_%f") + "_retain_experiment05")
)


def target(p):
    return (
        snap
        / ("Biancardi" if within(p, atl) else "shared_0_Display")
        / p.relative_to(atl if within(p, atl) else shared)
    )


print(
    "KEEP: native IIT release, 3 source templates, chosen linear chain and preparation, experiment 05 registration, new atlas, all existing archives."
)
print("ARCHIVE DESTINATION:", snap)
for p in items:
    print("MOVE", p, "->", target(p))
print(f"{len(items)} moves planned.")
if mode == "plan":
    print("Dry run only. No files moved.")
    sys.exit(0)
if not items:
    print("Nothing to archive.")
    sys.exit(0)
if not (final / ".complete").is_file():
    raise ValueError("Final atlas not complete")
if any(within(p, k) for p in items for k in keep):
    raise ValueError("Archive plan overlaps a retained path")
for p in items:
    if p.lstat().st_dev != atl.stat().st_dev or p.parent.stat().st_dev != atl.stat().st_dev:
        raise ValueError(f"Cross-filesystem move refused: {p}")
    if p.is_symlink() and p.parent == atl:
        raise ValueError(f"Unexpected atlas root symlink: {p}")
snap.mkdir(parents=True, exist_ok=False)
with (snap / "move_plan.tsv").open("w") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["original_path", "archived_path"])
    w.writerows((str(p), str(target(p))) for p in items)
done = []
try:
    with (snap / "moved_paths.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["original_path", "archived_path"])
        f.flush()
        for p in items:
            dst = target(p)
            dst.parent.mkdir(parents=True, exist_ok=True)
            if os.path.lexists(dst):
                raise FileExistsError(dst)
            os.rename(p, dst)
            done.append((p, dst))
            w.writerow([str(p), str(dst)])
            f.flush()
            os.fsync(f.fileno())
    if any(not p.is_file() for p in chain) or not (final / ".complete").is_file():
        raise ValueError("Post-move dependency check failed")
except BaseException:
    print("Archive interrupted; attempting rollback of completed moves.", file=sys.stderr)
    for src, dst in reversed(done):
        if not os.path.lexists(src) and os.path.lexists(dst):
            os.rename(dst, src)
    raise
print("ARCHIVED:", snap, "\nRestore information:", snap / "moved_paths.tsv")
PY
  exit 0
fi
# View only: fixed original colour IDs, no ANTs or container needed.
[[ $# -le 3 ]] || die 'Too many arguments'
case "$GROUP" in combined | LC | SN | IC | PAG | DR) ;; *) die 'Choose combined, LC, SN, IC, PAG or DR' ;; esac
case "$THR" in 0.25 | 0.35 | both) ;; *) die 'Choose 0.25, 0.35 or both' ;; esac
[[ -f "$FINAL/.complete" ]] || die 'Run build first'
command -v fsleyes >/dev/null || die 'Load FSL first'
need "$FINAL/common_brainstem_IIT.lut"
BASE="$ROOT/group_averages"
case "$GROUP" in LC)
  xyz=(4.086349 -38.37062 -24.5)
  zoom=2415
  active=MTw
  ;;
SN)
  xyz=(10 -20 -12)
  zoom=1800
  active=R2star
  ;;
IC | PAG | DR)
  xyz=(0 -33 -12)
  zoom=1800
  active=R1
  ;;
combined)
  xyz=(0 -38.37062 -17)
  zoom=1600
  active=R1
  ;;
esac
args=(-s default -hc -wl "${xyz[@]}" -xz "$zoom" -yz "$zoom" -zz "$zoom")
add() {
  local p="$1"; shift
  need "$p"
  args+=("$p" "$@")
}
bg() {
  local name="$1" p="$2" lo="$3" hi="$4"
  add "$p" -n "N10 $name" -dr "$lo" "$hi"
  [[ "$name" == "$active" ]] || args+=(-d)
}
bg R1 "$REF" .1 .75
bg MTw "$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" 750 950
bg R2star "$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz" 0 50
bg PD "$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" 0 170
bg MTsat "$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" 0 .8
add "$EXP/T1w_aligned.nii.gz" -n 'IIT T1w | SyN 05' -dr 0 1.55 -d
thresholds=("$THR")
[[ "$THR" != both ]] || thresholds=(0.25 0.35)
for t in "${thresholds[@]}"; do
  add "$FINAL/display/${GROUP}_${t}.nii.gz" -n "Bianciardi 05 | $GROUP | $t" -ot label -l "$FINAL/common_brainstem_IIT.lut" -a 65
  if [[ "$THR" == both && "$t" == 0.25 ]]; then args+=(-d); fi
done
fsleyes "${args[@]}" &
