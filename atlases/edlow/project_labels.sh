#!/usr/bin/env bash
# Apply Edlow experiment 03 to native categorical labels.
#
# Build checks transform hashes and uses label interpolation. Inspect label counts and
# correspondence in atlas_final_5 before comparing to other atlases.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/edlow/project_labels.sh qc
#
# Source in the original export
#     51_Edlow-Project-Final-Five.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Project the native Edlow categorical labels through completed experiment 03.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Edlow"
AVG="$ROOT/group_averages"
REG="${EDLOW_REG_OUT:-$ATL/registered_AHEAD_from_2009c}"
WORK="$REG/03_brainstem_SyN"
EXP="$WORK/03_T1w_PDw"
PREP="$WORK/00_preparation"
OUT="$EXP/atlas_final_5"
RAW="$ATL/raw/AAN_Brainstem_MNI152_1mm_v2p0.nii"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
CROP="$PREP/R1_raw.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
MT="$AVG/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
R2="$AVG/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz"
LUT="$ROOT/atlases/0_Display/common_brainstem.lut"
BIA="${IIT_REG_OUT:-$ROOT/atlases/Biancardi/registered_AHEAD_from_IIT}/03_brainstem_SyN/05_T1w_T2w/atlas_final_5"
SIF="$NIGHRES_CONTAINER"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing/empty: $1"; }
case "${1:-help}" in
  build)
    [[ -f "$EXP/.complete" ]] || die 'Complete register_brainstem_syn.sh experiment 03 first'
    [[ ! -e "$OUT" ]] || die "Already exists: $OUT (use view; no overwrite)"
    command -v antsApplyTransforms >/dev/null || die 'Load ANTs first'
    [[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside container'
    for p in "$RAW" "$R1" "$CROP" "$LUT" "$SIF" "$EXP/qc.json" "$EXP/forward_transforms_original_Edlow.txt" "$EXP/forward_transforms.txt" "$PREP/transform_hashes.sha256"; do need "$p"; done
    sha256sum -c "$PREP/transform_hashes.sha256"
    mapfile -t CHAIN <"$EXP/forward_transforms_original_Edlow.txt"
    mapfile -t LOCAL <"$EXP/forward_transforms.txt"
    ((${#LOCAL[@]} >= 2 && ${#CHAIN[@]} == ${#LOCAL[@]} + 1)) || die 'Unexpected transform chain length'
    [[ "${CHAIN[0]}" == "$EXP/"*Warp.nii.gz && "${CHAIN[0]}" != *InverseWarp.nii.gz ]] || die 'Expected experiment 03 forward warp'
    for i in "${!LOCAL[@]}"; do [[ "${LOCAL[i]}" == "${CHAIN[i]}" ]] || die 'Chain mismatch'; done
    [[ "${CHAIN[-1]}" == "$ATL/template/MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_from-MNI152NLin6Asym_mode-image_xfm.h5" ]] || die 'Unexpected TemplateFlow transform'
    ARGS=()
    for p in "${CHAIN[@]}"; do
      need "$p"
      ARGS+=(-t "$p")
    done
    if command -v singularity >/dev/null; then RT=singularity; elif command -v apptainer >/dev/null; then RT=apptainer; else die 'No container runtime'; fi
    mkdir "$EXP/.atlas_final_5.lock" || die 'Build lock exists'
    trap 'rmdir "$EXP/.atlas_final_5.lock"' EXIT
    STAGE=$(mktemp -d "$EXP/.atlas_final_5_build.XXXXXXXX")
    trap 'rmdir "$EXP/.atlas_final_5.lock"; [[ ! -d "$STAGE" ]] || echo "Unpromoted build retained: $STAGE" >&2' EXIT
    printf '%s\n' "${CHAIN[@]}" >"$STAGE/forward_transforms.txt"
    sha256sum "${CHAIN[@]}" "$RAW" "$CROP" "$R1" "$LUT" >"$STAGE/inputs.sha256"
    # One interpolation of original categorical labels, onto the valid warp domain.
    antsApplyTransforms -d 3 --float 1 -i "$RAW" -r "$CROP" -n GenericLabel "${ARGS[@]}" -o "$STAGE/AAN_Brainstem_nativeIDs_crop.nii.gz"
    "$RT" exec --bind "$ROOT:$ROOT" --bind "$REG:$REG" "$SIF" python3 -u - "$STAGE" "$RAW" "$R1" "$CROP" "$LUT" "$BIA" "$EXP" <<'PY'
import csv, json, re, os, sys
from pathlib import Path
import numpy as np
import nibabel as nib

out, raw, ref, crop, lut, bia, exp = map(Path, sys.argv[1:])
# Native label IDs from the original FreeSurfer LUT supplied by the user.
groups = {
    "LC": [7205, 7301, 7401],
    "DR": [7201],
    "PAG": [7203],
    "PBC": [7208, 7304, 7404],
    "VTA": [7204],
}
aliases = {
    "LC": ["lc", "locuscoeruleus"],
    "DR": ["dr", "dorsalraphe", "dorsalraphenucleus"],
    "PAG": ["pag", "periaqueductalgray", "periaqueductalgrey"],
    "PBC": ["pbc", "parabrachial", "parabrachialcomplex", "parabrachialnucleus"],
    "VTA": ["vta", "ventraltegmentalarea"],
}


def parse_lut(p):
    rows = {}
    for line in p.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        i, r, g, b, name = line.split(maxsplit=4)
        i = int(i)
        rgb = tuple(map(float, (r, g, b)))
        if i in rows or not all(0 <= v <= 1 for v in rgb):
            raise ValueError(f"Invalid LUT: {p}: {line}")
        rows[i] = (rgb, name)
    return rows


shared = parse_lut(lut)
# For LC, PAG and DR, preferentially use the *actual* consolidated Bianciardi colors.
# For PBC/VTA, use the existing common LUT. Never generate new RGB values.
biarows = {}
bialut = {}
if (bia / "label_mapping.csv").is_file() and (bia / "common_brainstem_IIT.lut").is_file():
    bialut = parse_lut(bia / "common_brainstem_IIT.lut")
    with (bia / "label_mapping.csv").open() as f:
        for r in csv.DictReader(f):
            biarows.setdefault(r["structure"], []).append(r)
else:
    raise ValueError(
        "Missing consolidated Bianciardi LUT/mapping; cannot guarantee matching LC/PAG/DR colors"
    )


def tokens(name):
    return re.findall(r"[a-z0-9]+", name.lower())


def matches(name, keys):
    t = tokens(name)
    return any(k in t or (len(k) > 3 and k in "".join(t)) for k in keys)


chosen = {}
sources = {}
available = dict(shared)
for g in groups:
    if g in ("LC", "PAG", "DR"):
        cand = {int(r["label_id"]) for r in biarows.get(g, [])}
        table = bialut
        source = "Bianciardi final mapping"
    else:
        cand = {i for i, (rgb, name) in shared.items() if i and matches(name, aliases[g])}
        table = shared
        source = "shared LUT"
    override = os.getenv(g + "_LABEL_ID")
    if override:
        i = int(override)
        if i not in cand:
            raise ValueError(f"{g}_LABEL_ID must be one of verified candidates {sorted(cand)}")
        cand = {i}
    if not cand:
        raise ValueError(
            f"No existing color for {g}; inspect shared/Bianciardi LUT. No new colors assigned."
        )
    if len({table[i][0] for i in cand}) != 1:
        raise ValueError(
            f"Ambiguous colors for {g}: {[(i, table[i]) for i in sorted(cand)]}. Set {g}_LABEL_ID to verified candidate."
        )
    i = min(cand)
    rgb, name = table[i]
    if not 0 < i <= 65535:
        raise ValueError(f"Bad label ID {i}")
    if i in available and available[i][0] != rgb:
        raise ValueError(f"LUT ID/color conflict: {i}")
    available[i] = (rgb, name)
    chosen[g] = i
    sources[g] = source
if len(set(chosen.values())) != len(groups) or len(
    {available[i][0] for i in chosen.values()}
) != len(groups):
    raise ValueError("Label/color collision between selected groups")
# Local LUT contains selected rows only, keeping historical IDs/RGB; shared LUT untouched.
with (out / "common_brainstem_Edlow.lut").open("w") as f:
    f.write("0 0 0 0 Background\n")
    for g, i in sorted(chosen.items(), key=lambda x: x[1]):
        f.write(f"{i} " + " ".join(str(v) for v in available[i][0]) + f" {g}\n")
with (out / "label_mapping.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["structure", "native_ids", "label_id", "red", "green", "blue", "hex", "source"])
    for g, i in chosen.items():
        rgb = available[i][0]
        hx = "#" + "".join(f"{round(x * 255):02X}" for x in rgb)
        w.writerow([g, ";".join(map(str, groups[g])), i, *rgb, hx, sources[g]])
        print(g, i, hx, sources[g])


def load(p):
    im = nib.load(str(p))
    q, qc = im.get_qform(coded=True)
    s, sc = im.get_sform(coded=True)
    if (
        len(im.shape) != 3
        or not (qc or sc)
        or not np.isfinite(im.affine).all()
        or (qc and sc and not np.allclose(q, s, atol=1e-3, rtol=0))
    ):
        raise ValueError(f"Invalid geometry: {p}")
    return im


def labels(im):
    a = np.asanyarray(im.dataobj)
    if (
        not np.isfinite(a).all()
        or not np.allclose(a, np.rint(a), atol=1e-5, rtol=0)
        or a.min() < 0
        or a.max() > 65535
    ):
        raise ValueError("Invalid categorical label data")
    return np.rint(a).astype(np.uint16)


orig = labels(load(raw))
fixed = load(ref)
c = load(crop)
warped = load(out / "AAN_Brainstem_nativeIDs_crop.nii.gz")
if warped.shape != c.shape or not np.allclose(warped.affine, c.affine, atol=1e-4, rtol=0):
    raise ValueError("Projected grid mismatch")
if not np.allclose(nib.affines.voxel_sizes(fixed.affine), 0.5, atol=1e-4, rtol=0):
    raise ValueError("Expected 0.5mm grid")
m = np.linalg.inv(fixed.affine) @ c.affine
start = np.rint(m[:3, 3]).astype(int)
stop = start + np.array(c.shape)
if (
    not np.allclose(m[:3, :3], np.eye(3), atol=1e-4, rtol=0)
    or not np.allclose(m[:3, 3], start, atol=1e-4, rtol=0)
    or np.any(start < 0)
    or np.any(stop > fixed.shape)
):
    raise ValueError("Crop is not an exact full-grid subvolume")
sl = tuple(slice(a, b) for a, b in zip(start, stop))
d = labels(warped)
if not set(np.unique(d)).issubset(set(np.unique(orig)) | {0}):
    raise ValueError("Unexpected native labels after projection")
qc = json.loads((exp / "qc.json").read_text())
if qc["jacobian_nonpositive_voxels"] > 0:
    raise ValueError(
        "Nonpositive Jacobian within metric mask; review experiment 03 before projection"
    )
if qc["jacobian_outside_0.5_2_fraction"] > 0.05 or qc["residual_displacement_mm"]["p99"] > 5:
    print("WARNING: deformation QC warrants review")
combined = np.zeros(c.shape, np.uint16)


def save(a, name):
    full = np.zeros(fixed.shape, np.uint16)
    full[sl] = a
    im = nib.Nifti1Image(full, fixed.affine)
    im.set_qform(fixed.affine, code=1)
    im.set_sform(fixed.affine, code=1)
    nib.save(im, str(out / name))


with (out / "label_qc.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(
        [
            "structure",
            "native_voxels",
            "projected_voxels",
            "projected_mm3",
            "within_2mm_crop_edge",
            "centroid_x",
            "centroid_y",
            "centroid_z",
        ]
    )
    for g, ids in groups.items():
        n = int(np.isin(orig, ids).sum())
        mask = np.isin(d, ids)
        ijk = np.argwhere(mask)
        if n == 0 or len(ijk) == 0:
            raise ValueError(f"Empty native or projected structure: {g}")
        edge = int(np.any((ijk < 4) | (ijk >= np.array(c.shape) - 4), axis=1).sum())
        xyz = nib.affines.apply_affine(c.affine, ijk.mean(axis=0))
        w.writerow([g, n, len(ijk), len(ijk) * 0.125, edge, *xyz])
        print(g, len(ijk), "voxels; near crop edge:", edge)
        if edge:
            print(f"WARNING: possible crop truncation: {g}")
        combined[mask] = chosen[g]
        save(np.where(mask, chosen[g], 0), f"{g}.nii.gz")
save(combined, "Edlow_03_combined.nii.gz")
(out / "README.txt").write_text(
    "Native Edlow categorical labels projected directly with GenericLabel through experiment 03 (T1w–R1 50%, PDw–PD 50%), including TemplateFlow transform. Five groups; bilateral native IDs merged within group. Full N10 grid, zero outside saved warp crop. Preliminary atlas, not anatomical validation. Local LUT preserves existing RGB values. No thresholding.\n"
)
PY
    touch "$STAGE/.complete"
    mv -T "$STAGE" "$OUT"
    echo "Built $OUT"
    ;;
  view)
    [[ -f "$OUT/.complete" ]] || die 'Run build first'
    command -v fsleyes >/dev/null || die 'Load FSLeyes first'
    GROUP="${2:-combined}"
    case "$GROUP" in combined)
      FILE=Edlow_03_combined
      xyz=(0 -38.37062 -17)
      zoom=1600
      bg=R1
      ;;
    LC)
      FILE=LC
      xyz=(4.086349 -38.37062 -24.5)
      zoom=2415
      bg=MTw
      ;;
    DR | PAG | PBC | VTA)
      FILE="$GROUP"
      xyz=(0 -38.37062 -17)
      zoom=1800
      bg=R1
      ;;
    *) die 'Choose combined, LC, DR, PAG, PBC or VTA' ;; esac
    args=(-s default -hc -wl "${xyz[@]}" -xz "$zoom" -yz "$zoom" -zz "$zoom")
    for n in R1 PD MTw MTsat R2star; do
      case "$n" in R1)
        p="$R1"
        lo=.1
        hi=.75
        ;;
      PD)
        p="$PD"
        lo=0
        hi=170
        ;;
      MTw)
        p="$MTW"
        lo=750
        hi=950
        ;;
      MTsat)
        p="$MT"
        lo=0
        hi=.8
        ;;
      R2star)
        p="$R2"
        lo=0
        hi=50
        ;;
      esac
      need "$p"
      args+=("$p" -n "N10 $n" -dr "$lo" "$hi")
      [[ "$n" == "$bg" ]] || args+=(-d)
    done
    need "$OUT/$FILE.nii.gz"
    need "$OUT/common_brainstem_Edlow.lut"
    args+=("$OUT/$FILE.nii.gz" -n "Edlow 03 | $GROUP" -ot label -l "$OUT/common_brainstem_Edlow.lut" -a 65)
    fsleyes "${args[@]}" &
    ;;
  qc)
    [[ -f "$OUT/.complete" ]] || die 'Run build first'
    cat "$EXP/qc.json" "$OUT/label_qc.csv" "$OUT/label_mapping.csv"
    ;;
  *) echo "Usage: $0 build | view [combined|LC|DR|PAG|PBC|VTA] | qc" ;;
esac
