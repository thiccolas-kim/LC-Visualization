#!/usr/bin/env bash
# Build the Ye25-only comparison from the prepared crop.
#
# Inspect the class summary before build GM_ID WM_ID CSF_ID. Preserve this comparison in
# masks_Ye25_only for the next step.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example from the project root
#     bash tissue_masks/raw_qmri/build_ye25_only.sh qc
#
# Source in the original export
#     81_LC-Raw-qMRI-Final-Ye25-Masks.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Use the approved prepare_full_ye.sh prepared RAW qMRI K4 crop, without refitting.
set -euo pipefail
ROOT=$LC_DISPLAY_ROOT
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
EXP="$(lc_full_ye_directory)"
P="$EXP/prepared"
OUT="$EXP/masks_Ye25_only"
CONTAINER=$NIGHRES_CONTAINER
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing: $1"; }
mode=${1:-help}
[[ $# == 0 ]] || shift
case "$mode" in
  help | -h | --help)
    echo "Usage: $0 diagnostics | inspect [MTw|R1|R2star|MTsat|PD] | build GM_ID WM_ID CSF_ID | view [MTw|R1|R2star|MTsat|PD] | qc"; exit 0
    ;;
  diagnostics)
    need "$P/class_summary.csv"
    cat "$P/class_summary.csv"; exit 0
    ;;
  qc)
    need "$OUT/manifest.json"
    cat "$OUT/manifest.json"
    cat "$OUT/mask_counts.csv"; exit 0
    ;;
  inspect | view)
    bg=${1:-MTw}
    case "$bg" in
      MTw)
        p="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
        dr=(-dr 750 950)
        ;;
      R1)
        p="$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz"
        dr=(-dr .1 .75)
        ;;
      R2star)
        p="$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz"
        dr=(-dr 0 50)
        ;;
      MTsat)
        p="$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
        dr=(-dr 0 .8)
        ;;
      PD)
        p="$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
        dr=(-dr 0 170)
        ;;
      *) die 'Unknown background' ;; esac
    args=(-s default -hc -izv -wl 4.086349 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800)
    add() {
      need "$1"
      args+=("$@")
    }
    mask() {
      local f=$1 n=$2 r=$3 g=$4 b=$5
      add "$f" -ot mask -mc "$r" "$g" "$b" -t .5 1 -a 65 -n "$n" -d
    }
    add "$p" -ot volume "${dr[@]}" -n "N10 | $bg"
    flags=()
    [[ "$mode" == inspect ]] || flags=(-d)
    add "$P/FCM_K4_local.nii.gz" -ot label -l random -a 100 -n 'Original RAW qMRI K4 | approved crop' "${flags[@]}"
    for k in 1 2 3 4; do mask "$P/Class${k}.nii.gz" "Original class $k | isolated" 0 1 1; done
    mask "$P/Bounding_Box.nii.gz" 'Expanded bounding box' .8 .8 .8
    mask "$P/Allen_4V.nii.gz" 'Allen fourth ventricle QC' .2 .6 1
    if [[ "$mode" == view ]]; then
      add "$OUT/FCM_K4_minus_Ye25.nii.gz" -ot label -l random -a 100 -n 'RAW FCM minus Ye25' -d
      mask "$OUT/Unassigned.nii.gz" 'Unassigned fourth class' .6 .6 .6
      mask "$OUT/GM.nii.gz" 'GM only' .15 .7 .3
      mask "$OUT/WM.nii.gz" 'WM only' .75 .15 .85
      mask "$OUT/CSF.nii.gz" 'CSF only' .6 .9 .15
      mask "$OUT/LC_Ye25.nii.gz" 'LC only | full Ye25' 1 0 0
      add "$OUT/Combined_Tissue_Labels.nii.gz" -ot label -l "$OUT/tissues.lut" -a 100 -n 'Final four tissue masks'
    else
      mask "$P/LC_Ye25.nii.gz" 'Full Ye25 | LC' 1 0 0
    fi
    # Show original atlas only in inspect; in view, red LC already represents Ye25.
    add "$ATL/0_Display/full/Ye_combined.nii.gz" -ot label -l "$ATL/0_Display/common_brainstem.lut" -a 100 -n 'Ye | original probability bands' -d
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  build) [[ $# == 3 ]] || die 'Supply verified GM WM CSF class IDs (1–4)' ;;
  *) die 'Use help' ;;
esac
need "$P/manifest.json"
need "$CONTAINER"
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing container runtime'; fi
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$P" "$OUT" "$@" <<'PY'
import sys, json, csv, hashlib, tempfile, shutil
from pathlib import Path
import numpy as np
import nibabel as nib

p, out = map(Path, sys.argv[1:3])
ids = list(map(int, sys.argv[3:]))
if len(ids) != 3 or len(set(ids)) != 3 or not all(1 <= k <= 4 for k in ids):
    raise ValueError("Provide three distinct class IDs from 1–4 (GM WM CSF)")
if out.exists() or out.is_symlink():
    raise FileExistsError(f"Refusing to overwrite {out}")
meta = json.loads((p / "manifest.json").read_text())
if (
    meta.get("channels") != ["R1", "R2star", "MTsat", "PD"]
    or meta.get("branch") != "raw (no N4)"
    or "/raw/4_groups/qMRI/" not in meta.get("source_classification", "")
):
    raise ValueError("Not the expected broad RAW tetra-contrast FCM from prepare_full_ye.sh")
ref = nib.load(str(p / "FCM_K4_local.nii.gz"))


def load(name, values):
    im = nib.load(str(p / (name + ".nii.gz")))
    a = np.asanyarray(im.dataobj)
    if (
        len(im.shape) != 3
        or im.shape != ref.shape
        or not np.allclose(im.affine, ref.affine, rtol=0, atol=1e-3)
        or not np.all(np.isin(a, values))
    ):
        raise ValueError(f"Invalid geometry or values: {name}")
    return a


cl = load("FCM_K4_local", [0, 1, 2, 3, 4]).astype(np.uint8)
box = load("Bounding_Box", [0, 1]) > 0
zone = load("Local_zone", [0, 1]) > 0
lc = load("LC_Ye25", [0, 1]) > 0
av = load("Allen_4V", [0, 1]) > 0
if not lc.any() or int(lc.sum()) != meta["Ye25_voxels"] or np.any(lc & ~box):
    raise ValueError("Full Ye25 not preserved in approved crop")
if not np.array_equal(cl > 0, zone) or np.any(zone & ~box):
    raise ValueError("Local classification/ROI mismatch")
# Subtract ONLY Ye25 from every class; keep the approved local crop unchanged.
minus = cl.copy()
minus[lc] = 0
mapping = dict(zip(("GM", "WM", "CSF"), ids))
other = next(k for k in range(1, 5) if k not in ids)
masks = {"LC_Ye25": lc, **{name: minus == k for name, k in mapping.items()}}
unused = minus == other
if np.any(np.stack([*masks.values(), unused]).sum(axis=0) > 1):
    raise ValueError("Overlapping masks")
if not np.array_equal(np.logical_or.reduce([*masks.values(), unused]), (cl > 0) | lc):
    raise ValueError("Unexpected lost tissue voxels")
vol = float(abs(np.linalg.det(ref.affine[:3, :3])))
rows = []
for name, a in {**masks, "Unassigned": unused}.items():
    n = int(a.sum())
    k = mapping.get(name, other if name == "Unassigned" else None)
    if not n and name != "Unassigned":
        raise ValueError(f"Empty {name}; check class IDs")
    row = dict(
        mask=name,
        class_id=k if k is not None else "Ye25",
        voxels=n,
        volume_mm3=n * vol,
        Allen4V_overlap_voxels=int((a & av).sum()),
        Allen4V_overlap_percent=100 * int((a & av).sum()) / n if n else 0,
        removed_Ye25_voxels=int(((cl == k) & lc).sum()) if k is not None else 0,
    )
    rows.append(row)
    print(row)
if np.any(lc & ~zone):
    print(
        f"NOTE: {int((lc & ~zone).sum())} LC voxels lie outside local classified support; full atlas preserved."
    )


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def save(f, a):
    h = ref.header.copy()
    h.set_data_dtype(np.uint8)
    h.set_slope_inter(None, None)
    h["cal_min"] = 0
    h["cal_max"] = int(np.max(a))
    im = nib.Nifti1Image(np.asarray(a, np.uint8), ref.affine, h)
    im.set_qform(ref.affine, code=2)
    im.set_sform(ref.affine, code=2)
    nib.save(im, str(f))


lock = out.parent / ("." + out.name + ".lock")
lock.mkdir()
stage = None
try:
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage = Path(tempfile.mkdtemp(prefix="." + out.name + ".", dir=out.parent))
    combined = np.zeros(ref.shape, np.uint8)
    for i, (name, a) in enumerate(masks.items(), 1):
        save(stage / (name + ".nii.gz"), a)
        combined[a] = i
    save(stage / "Combined_Tissue_Labels.nii.gz", combined)
    save(stage / "Unassigned.nii.gz", unused)
    save(stage / "FCM_K4_minus_Ye25.nii.gz", minus)
    (stage / "tissues.lut").write_text(
        "0 0 0 0 Background\n1 1 0 0 LC\n2 0.15 0.70 0.30 GM\n3 0.75 0.15 0.85 WM\n4 0.60 0.90 0.15 CSF\n"
    )
    with (stage / "mask_counts.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    manifest = dict(
        source=meta,
        prepared_manifest_sha256=sha(p / "manifest.json"),
        prepared_input_sha256={
            f: sha(p / f)
            for f in [
                "FCM_K4_local.nii.gz",
                "Bounding_Box.nii.gz",
                "Local_zone.nii.gz",
                "LC_Ye25.nii.gz",
                "Allen_4V.nii.gz",
            ]
        },
        class_mapping=mapping,
        unassigned_class=other,
        LC_definition="Full original binary Ye >25% mask from prepare_full_ye.sh",
        reference_definition="Approved box + 4 mm local hard FCM classes, minus Ye25 only; no extra buffer, membership cutoff, or connectivity filter",
        counts=rows,
        note="Candidate tissue identities must be visually verified; qMRI comparisons are selection-dependent.",
    )
    (stage / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage.rename(out)
finally:
    if stage is not None and stage.exists():
        shutil.rmtree(stage)
    lock.rmdir()
print("Saved:", out)
PY
