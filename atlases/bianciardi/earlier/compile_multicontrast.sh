#!/usr/bin/env bash
# Compile the early multicontrast probability maps for FSLeyes.
#
# The source is 06_multicontrast from the affine experiment. Build writes two display
# volumes. View opens the existing display.
#
# Example from the project root
#     bash atlases/bianciardi/earlier/compile_multicontrast.sh view
#
# Source in the original export
#     35_Compile-Display-Bianciardi-IIT.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Compile transform_probabilities.sh probability maps into two display-only label volumes.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
REG="${IIT_REG_OUT:-$ROOT/atlases/Biancardi/registered_AHEAD_from_IIT}/06_multicontrast"
ATLAS="$REG/atlas_labels"
OUT="$REG/0_Display"
LUT="$ROOT/atlases/0_Display/common_brainstem.lut"
REF="$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz"
SIF="$NIGHRES_CONTAINER"
FSLEYES="$FSLEYES_BIN"
mode="${1:-all}"
case "$mode" in all | build | view) ;; *)
  echo "Usage: $0 [all|build|view]" >&2; exit 1
  ;;
esac
need() { [[ -s "$1" ]] || {
  echo "Missing file: $1" >&2; exit 1
}; }
if [[ "$mode" != view ]]; then
  [[ -f "$ATLAS/.complete" ]] || {
    echo "transform_probabilities.sh has not marked the atlas complete: $ATLAS" >&2; exit 1
  }
  need "$LUT"
  need "$REF"
  need "$SIF"
  if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else
    echo 'No container runtime found' >&2; exit 1
  fi
  mkdir -p "$OUT"
  "$RT" exec --bind "$ROOT:$ROOT" --bind "$REG:$REG" "$SIF" python3 -u - "$REF" "$ATLAS" "$OUT" "$LUT" "${LC_LABEL_ID:-}" <<'PY'
import sys, pathlib, re, csv, colorsys, os, shutil
import numpy as np
import nibabel as nib

refpath, atlas, out, lut = map(pathlib.Path, sys.argv[1:5])
lc_override = sys.argv[5]
ref = nib.load(str(refpath))
shape = ref.shape
if len(shape) != 3:
    raise ValueError("Expected 3D reference")
# FSLeyes LUT format: integer ID, red green blue [0..1], label name.
rows = {}
for line in lut.read_text().splitlines():
    s = line.strip()
    if not s or s.startswith("#"):
        continue
    parts = s.split(maxsplit=4)
    if len(parts) != 5:
        raise ValueError(f"Unrecognized LUT row: {line}")
    i = int(parts[0])
    rgb = tuple(map(float, parts[1:4]))
    name = parts[4].strip().strip('"')
    if i in rows or i < 0 or not all(0 <= v <= 1 for v in rgb):
        raise ValueError(f"Invalid LUT row: {line}")
    rows[i] = (rgb, name)
if not rows:
    raise ValueError("Empty shared LUT")


def norm(s):
    return re.sub(r"[^a-z0-9]+", "", s.lower())


def tokens(s):
    return re.findall(r"[a-z0-9]+", s.lower())


def variants(stem):
    m = re.match(r"^(.*?)[_-]([lr])$", stem, re.I)
    if not m:
        return [norm(stem)]
    base, side = m.groups()
    side = side.lower()
    long = {"l": "left", "r": "right"}[side]
    return [norm(stem), norm(base + long), norm(long + base), norm(side + base), norm(base)]


index = {}
for i, (rgb, name) in rows.items():
    if i:
        keys = {norm(name)}
        prefix = re.split(r"\s+\(|\s+[-–:]\s*|:\s+", name, maxsplit=1)[0]
        keys.add(norm(prefix))
        # Old LUTs may use expanded names, parenthesized acronyms, or atlas prefixes.
        for group in re.findall(r"\(([^()]*)\)|\[([^\[\]]*)\]", name):
            k = norm("".join(group))
            if k:
                keys.add(k)
        for k in keys:
            index.setdefault(k, []).append(i)


def side_of(name):
    t = tokens(name)
    left = "left" in t or "l" in t
    right = "right" in t or "r" in t
    return "l" if left and not right else "r" if right and not left else None


def choose(ids, stem):
    ids = sorted(set(ids))
    m = re.search(r"[_-]([lr])$", stem, re.I)
    if m:
        side = m.group(1).lower()
        same = [i for i in ids if side_of(rows[i][1]) == side]
        neutral = [i for i in ids if side_of(rows[i][1]) is None]
        ids = same or neutral
    return ids


# Use the old LC-only composite as ground truth for a bilateral LC ID when possible.
def historical_lc_ids():
    root = lut.parent
    candidates = [
        root / "full/LC/Biancardi_0.35_LC.nii.gz",
        root / "LC/Biancardi_0.35_LC.nii.gz",
        root / "full/LC/Biancardi_0.25_LC.nii.gz",
        root / "LC/Biancardi_0.25_LC.nii.gz",
        root / "raw/LC/Biancardi_raw_0.35_LC.nii.gz",
        root / "raw/LC/Biancardi_raw_0.25_LC.nii.gz",
    ]
    for p in candidates:
        if not p.is_file():
            continue
        im = nib.load(str(p))
        data = np.asanyarray(im.dataobj)
        vals = np.unique(data[data != 0])
        del data
        if (
            len(vals) == 1
            and np.isfinite(vals[0])
            and float(vals[0]).is_integer()
            and int(vals[0]) in rows
        ):
            print(f"Historical LC display: {p} -> LUT ID {int(vals[0])}")
            return [int(vals[0])]
        print(
            f"Historical LC display {p.name}: nonzero IDs {vals.tolist()} (not a unique bilateral ID)"
        )
    return []


if lc_override:
    override = int(lc_override)
    if override <= 0 or override not in rows:
        raise ValueError("LC_LABEL_ID must be a nonzero ID in the shared LUT")
    hist_lc = [override]
else:
    hist_lc = historical_lc_ids()
original_ids = set(rows)


def lookup(stem, base):
    b = norm(base)
    if b == "lc" and hist_lc:
        return hist_lc, "historical LC display" if not lc_override else "explicit LC_LABEL_ID"
    for key in variants(stem):
        ids = choose(index.get(key, []), stem)
        if ids:
            return ids, "shared LUT name"
    # Exact acronym tokens or an explicitly named locus coeruleus; avoid arbitrary substring matches.
    ids = []
    for i, (rgb, name) in rows.items():
        if not i or i not in original_ids:
            continue
        ts = tokens(name)
        if b in ts or (b == "lc" and "locuscoeruleus" in norm(name)):
            ids.append(i)
        elif len(tokens(base)) > 1 and norm(base) in {
            norm(" ".join(ts[j : j + len(tokens(base))])) for j in range(len(ts))
        }:
            ids.append(i)
    return choose(ids, stem), "shared LUT acronym"


paths = sorted((atlas / "probabilistic").glob("*.nii.gz"))
paths = [p for p in paths if not p.name.startswith(".")]
if not paths:
    raise ValueError("No projected probability maps")
# The transform_probabilities.sh QC report is the manifest of completed files.
qc = atlas / "label_qc.csv"
if not qc.is_file():
    raise ValueError(f"Missing {qc}")
with qc.open() as f:
    expected = {r["label"] for r in csv.DictReader(f)}
if expected != {p.name for p in paths}:
    raise ValueError("Probability filenames differ from transform_probabilities.sh QC manifest")
newrows = {}
mapping = []
usedcolors = [rgb for i, (rgb, name) in rows.items() if i]
# New structures use one colour per bilateral nucleus, without editing original LUT.
# Choose a deterministic colour maximally separated from existing colours.
palette = [
    colorsys.hsv_to_rgb(h / 72, s, v)
    for h in range(72)
    for s in (0.58, 0.82, 1.0)
    for v in (0.65, 0.85, 1.0)
]


def new_id(base):
    key = norm(base)
    if key in newrows:
        return newrows[key]
    i = max(rows) + 1
    if i > 65535:
        raise ValueError("LUT exceeds uint16 label range")
    rgb = max(
        palette,
        key=lambda c: min(
            (sum((a - b) ** 2 for a, b in zip(c, old)) for old in usedcolors), default=1.0
        ),
    )
    rows[i] = (rgb, base)
    usedcolors.append(rgb)
    newrows[key] = i
    return i


for p in paths:
    stem = p.name[:-7]
    base = re.sub(r"[_-][lr]$", "", stem, flags=re.I)
    ids, source = lookup(stem, base)
    if len(ids) == 1:
        i = ids[0]
    elif norm(base) == "lc":
        print("Candidate LC rows:", [(i, rows[i]) for i in ids])
        print("Shared LUT rows:", [(i, name) for i, (rgb, name) in rows.items()])
        raise ValueError(
            f"Cannot uniquely recover existing LC ID for {stem}; use LC_LABEL_ID=<verified ID> and rerun"
        )
    else:
        if ids:
            print(f"WARNING: ambiguous shared LUT match for {stem}: {ids}; assigning local colour")
        i = new_id(base)
        source = "new local colour"
    mapping.append((p, stem, base, i, source))
    print(f"{stem:18s} -> {i:4d} {rows[i][1]} ({source})")
# Preserve shared LUT verbatim and append only genuinely new nucleus entries.
local = out / "common_brainstem_IIT.lut"
if newrows:
    contents = lut.read_text().rstrip() + "\n"
    for i in sorted(newrows.values()):
        rgb, name = rows[i]
        contents += f"{i} {rgb[0]:.6f} {rgb[1]:.6f} {rgb[2]:.6f} {name}\n"
    local.write_text(contents)
else:
    shutil.copyfile(lut, local)
with (out / "label_mapping.csv").open("w") as f:
    w = csv.writer(f)
    w.writerow(["source_map", "label_id", "lut_name", "mapping_source", "red", "green", "blue"])
    for p, stem, base, i, source in mapping:
        w.writerow([p.name, i, rows[i][1], source, *rows[i][0]])
# One winning nucleus per voxel. Prefer higher atlas probability except for LC,
# which keeps its historical display priority. Compute only one best array.
best = np.zeros(shape, np.float32)
labels = np.zeros(shape, np.uint16)
lc_best = np.zeros(shape, np.float32)
lc_labels = np.zeros(shape, np.uint16)
for p, stem, base, i, source in mapping:
    im = nib.load(str(p))
    if im.shape != shape or not np.allclose(im.affine, ref.affine, atol=1e-4, rtol=0):
        raise ValueError(f"Grid mismatch: {p}")
    x = im.get_fdata(dtype=np.float32)
    if not np.isfinite(x).all() or x.min() < -1e-5 or x.max() > 1.0001:
        raise ValueError(f"Not a [0,1] probability map: {p}")
    if norm(base) == "lc":
        take = (x >= 0.25) & (x > lc_best)
        lc_best[take] = x[take]
        lc_labels[take] = i
    else:
        take = (x >= 0.25) & (x > best)
        best[take] = x[take]
        labels[take] = i
    del x, take
for t in (0.25, 0.35):
    data = np.where(best >= t, labels, 0).astype(np.uint16)
    keep = lc_best >= t
    data[keep] = lc_labels[keep]
    header = ref.header.copy()
    header.set_data_dtype(np.uint16)
    header.set_slope_inter(1, 0)
    im = nib.Nifti1Image(data, ref.affine, header)
    im.set_qform(ref.affine, code=1)
    im.set_sform(ref.affine, code=1)
    path = out / f"Biancardi_IIT_{t:.2f}_combined.nii.gz"
    tmp = out / f".tmp_{path.name}"
    nib.save(im, str(tmp))
    os.replace(tmp, path)
    print(f"Saved {path} ({np.count_nonzero(data)} labelled voxels)")
    del data, keep
print(f"Reused shared LUT; added {len(newrows)} new local colours. See {out}/label_mapping.csv")
PY
fi
if [[ "$mode" != build ]]; then
  args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
  add() {
    local p="$1"; shift
    need "$p"
    args+=("$p" "$@")
  }
  add "$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" -n 'N10 MTw Echo 1' -dr 750 950
  add "$REF" -n 'N10 R1' -dr 0.1 0.75 -d
  add "$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" -n 'N10 MTsat' -dr 0 0.8 -d
  add "$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" -n 'N10 PD' -dr 0 170 -d
  add "$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz" -n 'N10 R2star' -dr 0 50 -d
  need "$OUT/common_brainstem_IIT.lut"
  add "$OUT/Biancardi_IIT_0.25_combined.nii.gz" -n 'Bianciardi IIT multicontrast | 0.25' -ot label -l "$OUT/common_brainstem_IIT.lut" -a 65 -d
  add "$OUT/Biancardi_IIT_0.35_combined.nii.gz" -n 'Bianciardi IIT multicontrast | 0.35' -ot label -l "$OUT/common_brainstem_IIT.lut" -a 65
  command -v "$FSLEYES" >/dev/null || {
    echo 'Load FSL first, then run this script with view' >&2; exit 1
  }
  "$FSLEYES" "${args[@]}" &
fi
