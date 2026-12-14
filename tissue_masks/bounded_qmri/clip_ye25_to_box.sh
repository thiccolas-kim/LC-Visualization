#!/usr/bin/env bash
# Limit the Ye25 LC mask to the FCM box for comparison.
#
# Keep the full Ye25 and bounding-box images as inputs to the raw qMRI workflow. Inspect
# primary or hard results with view.
#
# Example from the project root
#     bash tissue_masks/bounded_qmri/clip_ye25_to_box.sh qc
#
# Source in the original export
#     78_LC-Trim-Ye25-to-FCM-Box.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Trim only the LC mask from build_ye25_references.sh to the actual original FCM box.
set -euo pipefail
ROOT=$LC_DISPLAY_ROOT
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
EXP="$BASE/tissue_segmentation/clustering/FCM_Bounded_qMRI_K4"
SRC=${LC_REFERENCE_SOURCE:-$BASE/tissue_segmentation/tissue_characterization/FCM_Bounded_qMRI_K4/masks_intensity_reference_GM_Ye25}
OUT=${LC_REFERENCE_OUT:-${SRC}_LC_boxclipped}
CONTAINER=$NIGHRES_CONTAINER
MODE=${1:-help}
[[ $# == 0 ]] || shift
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing: $1"; }
case "$MODE" in
  help | -h | --help)
    echo "Usage: $0 [build|qc|view [primary|hard] [background]]"; exit 0
    ;;
  qc)
    need "$OUT/manifest.json"
    cat "$OUT/manifest.json"
    cat "$OUT/mask_counts.csv"; exit 0
    ;;
  view)
    [[ $# -le 2 ]] || die 'view [primary|hard] [background]'
    v=${1:-primary}
    case "$v" in primary | hard) ;; *) die 'Choose primary or hard' ;; esac
    V="$OUT/$v"
    bg=${2:-MTw}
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
      LCslab_MTon | LCslab_MToff)
        s=mt-on
        [[ "$bg" == LCslab_MTon ]] || s=mt-off
        p="$BASE/LCslab/N10/LCslab_${s}_N10_mean.nii.gz"
        dr=(-dr 220 500 -cr .01 100000)
        ;;
      *) die 'Unknown background' ;; esac
    args=(-s default -hc -izv -wl 4.086349 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800)
    add() {
      need "$1"
      args+=("$@")
    }
    add "$p" -ot volume "${dr[@]}" -n "N10 | $bg | original"
    need "$OUT/fcm_classes.lut"
    need "$OUT/tissues.lut"
    add "$OUT/FCM_K4.nii.gz" -ot label -l "$OUT/fcm_classes.lut" -a 65 -n 'Original bounded qMRI K4 | IDs' -d
    mask() {
      local p=$1 n=$2 r=$3 g=$4 b=$5
      add "$p" -ot mask -mc "$r" "$g" "$b" -t .5 1 -a 65 -n "$n" -d
    }
    mask "$OUT/LC_Ye25_full.nii.gz" 'LC | full original Ye25' 1 .5 0
    mask "$OUT/LC_Ye25_removed.nii.gz" 'LC | voxels removed by box' 1 1 0
    mask "$OUT/FCM_Bounding_Box.nii.gz" 'Original FCM bounding box' .8 .8 .8
    mask "$OUT/Allen_4V.nii.gz" 'Allen fourth ventricle | anatomical QC' .2 .6 1
    mask "$OUT/LC_exclusion.nii.gz" 'WM/CSF exclusion | Ye >0 plus guard' 1 .5 0
    mask "$OUT/Local_reference_zone.nii.gz" 'Original WM/CSF reference shell' .8 .8 .8
    mask "$OUT/GM_reference_zone.nii.gz" 'GM local zone | excludes only Ye25' .2 .8 .5
    mask "$OUT/GM_added_vs_original.nii.gz" 'GM added vs original hard mask' 1 .8 0
    mask "$OUT/GM_removed.nii.gz" 'GM rejected by locality/connectivity' 1 .5 0
    mask "$OUT/LC_Ye25_intersect_GM.nii.gz" 'LC25 intersect original GM | sensitivity only' 1 1 0
    mask "$OUT/LC_Ye25_nonGM.nii.gz" 'LC25 outside original GM' 0 1 1
    mask "$OUT/Unassigned_FCM_class.nii.gz" 'Unassigned class | excluded' .55 .55 .55
    mask "$V/CSF_Allen4V_overlap.nii.gz" 'CSF with Allen 4V support | sensitivity' .4 .8 1
    mask "$V/GM.nii.gz" 'GM reference only' .15 .7 .3
    mask "$V/WM.nii.gz" 'WM reference only' .75 .15 .85
    mask "$V/CSF.nii.gz" 'CSF reference only' .6 .9 .15
    mask "$V/LC_Ye25.nii.gz" 'LC only | Ye25 clipped to FCM box' 1 0 0
    add "$V/Combined_Tissue_Labels.nii.gz" -ot label -l "$OUT/tissues.lut" -a 80 -n "Four tissue masks | $v"
    if [[ -s "$ATL/0_Display/full/Ye_combined.nii.gz" && -s "$ATL/0_Display/common_brainstem.lut" ]]; then add "$ATL/0_Display/full/Ye_combined.nii.gz" -ot label -l "$ATL/0_Display/common_brainstem.lut" -a 100 -n 'Ye | original probability bands' -d; fi
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  build) [[ $# == 0 ]] || die 'build takes no arguments' ;;
  *) die 'Use help' ;;
esac
need "$SRC/manifest.json"
need "$EXP/Bounding_Box.nii.gz"
need "$CONTAINER"
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside container.'
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing container runtime'; fi
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$SRC" "$OUT" "$EXP" <<'PYCODE'
import sys, json, csv, hashlib, shutil, tempfile
from pathlib import Path
import numpy as np
import nibabel as nib

src, out, exp = map(Path, sys.argv[1:])
src = src.resolve()
exp = exp.resolve()
out = out.absolute()
if out.exists() or out.is_symlink():
    raise FileExistsError(out)
if src in out.resolve().parents:
    raise ValueError("Output must not be inside source")


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def read(p):
    return nib.load(str(p))


ref = read(src / "primary/LC_Ye25.nii.gz")


def same(im):
    return im.shape == ref.shape and np.allclose(im.affine, ref.affine, atol=1e-3, rtol=0)


def arr(p, binary=True):
    im = read(p)
    a = np.asanyarray(im.dataobj)
    if not same(im):
        raise ValueError(f"Grid mismatch: {p}")
    if binary and not np.all(np.isin(a, [0, 1])):
        raise ValueError(f"Not binary: {p}")
    return a.astype(bool) if binary else a


def save(p, a):
    h = ref.header.copy()
    h.set_data_dtype(np.uint8)
    h.set_slope_inter(None, None)
    h["cal_min"] = 0
    h["cal_max"] = int(a.max())
    im = nib.Nifti1Image(a.astype(np.uint8), ref.affine, h)
    im.set_qform(ref.affine, code=2)
    im.set_sform(ref.affine, code=2)
    nib.save(im, str(p))


meta = json.loads((src / "manifest.json").read_text())
run = json.loads((exp / "manifest.json").read_text())
if meta["class_mapping"] != {"GM": 2, "WM": 4, "CSF": 1}:
    raise ValueError("Unexpected source tissue IDs")
if run.get("channels") != ["R1", "R2star", "MTsat", "PD"]:
    raise ValueError("Unexpected FCM channels")
if Path(meta["source_run_manifest"]).resolve() != (exp / "manifest.json").resolve():
    raise ValueError("Source mask FCM provenance differs")
# Actual original box, not the extended output grid or nonzero FCM support.
bp = exp / "Bounding_Box.nii.gz"
b = read(bp)
ba = np.asanyarray(b.dataobj)
if len(b.shape) != 3 or not np.all(ba == 1):
    raise ValueError("Unexpected original bounding box contents")
if (
    list(run["crop_start"]) != meta["original_FCM_crop_start"]
    or list(run["crop_stop"]) != meta["original_FCM_crop_stop"]
):
    raise ValueError("Original crop provenance mismatch")
xf = np.linalg.inv(ref.affine) @ b.affine
start = np.rint(xf[:3, 3]).astype(int)
stop = start + np.array(b.shape)
if (
    not np.allclose(xf[:3, :3], np.eye(3), atol=1e-3, rtol=0)
    or not np.allclose(xf[:3, 3], start, atol=1e-3, rtol=0)
    or np.any(start < 0)
    or np.any(stop > ref.shape)
):
    raise ValueError("Box is not an exact subgrid of source masks")
if not np.array_equal(
    start, np.array(meta["original_FCM_crop_start"]) - np.array(meta["crop_start"])
):
    raise ValueError("Box origin mismatch")
box = np.zeros(ref.shape, bool)
box[tuple(slice(a, b) for a, b in zip(start, stop))] = True
full = arr(src / "primary/LC_Ye25.nii.gz")
cropped = full & box
removed = full & ~box
n = int(full.sum())
kept = int(cropped.sum())
lost = int(removed.sum())
if not kept:
    raise ValueError("Empty cropped LC")
if not np.array_equal(full, arr(src / "hard/LC_Ye25.nii.gz")):
    raise ValueError("Primary/hard LC mismatch")
cl = arr(src / "FCM_K4.nii.gz", False)
av = arr(src / "Allen_4V.nii.gz")
if not np.all(np.isin(cl, [0, 1, 2, 3, 4])) or np.any((cl > 0) & ~box):
    raise ValueError("Unexpected FCM labels outside box")
vol = float(abs(np.linalg.det(ref.affine[:3, :3])))
counts = []
labels = {}
preserved = {}
for tag in ("primary", "hard"):
    lab = np.zeros(ref.shape, np.uint8)
    oldlab = lab.copy()
    for i, k in enumerate(("LC_Ye25", "GM", "WM", "CSF"), 1):
        p = src / tag / (k + ".nii.gz")
        a = arr(p)
        old = full if i == 1 else a
        if np.any(oldlab[old]):
            raise ValueError("Source masks overlap")
        oldlab[old] = i
        if i == 1:
            a = cropped
        else:
            if np.any(a & ~box):
                raise ValueError(f"Reference tissue outside original box: {p}")
            preserved[f"{tag}/{p.name}"] = sha(p)
        if np.any(lab[a]):
            raise ValueError("New masks overlap")
        lab[a] = i
        counts.append(
            dict(
                set=tag,
                mask=k,
                voxels=int(a.sum()),
                volume_mm3=float(a.sum() * vol),
                Allen4V_overlap_voxels=int((a & av).sum()),
            )
        )
    if not np.array_equal(oldlab, arr(src / tag / "Combined_Tissue_Labels.nii.gz", False)):
        raise ValueError("Source combined label mismatch")
    labels[tag] = lab
print(f"Full Ye25: {n} voxels; kept: {kept}; removed: {lost} ({100 * lost / n:.2f}%)")
out.parent.mkdir(parents=True, exist_ok=True)
lock = out.parent / ("." + out.name + ".lock")
lock.mkdir()
stage = None
try:
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage = Path(tempfile.mkdtemp(prefix="." + out.name + ".", dir=out.parent))
    shutil.copytree(src, stage, dirs_exist_ok=True)
    for tag in ("primary", "hard"):
        save(stage / tag / "LC_Ye25.nii.gz", cropped)
        save(stage / tag / "Combined_Tissue_Labels.nii.gz", labels[tag])
    for name, a in {
        "LC_Ye25_full": full,
        "LC_Ye25_removed": removed,
        "FCM_Bounding_Box": box,
        "LC_Ye25_intersect_GM": cropped & (cl == 2),
        "LC_Ye25_nonGM": cropped & (cl != 2),
    }.items():
        save(stage / (name + ".nii.gz"), a)
    for rel, h in preserved.items():
        if sha(stage / rel) != h or sha(src / rel) != h:
            raise RuntimeError(f"Reference mask changed: {rel}")
    with (stage / "mask_counts.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0]))
        w.writeheader()
        w.writerows(counts)
    meta.update(
        LC_definition="Distributed Ye prob25 intersected with original rectangular FCM Bounding_Box; independent of class IDs and effective FCM support",
        LC25_voxels=kept,
        LC25_in_FCM_support=int((cropped & (cl > 0)).sum()),
        LC25_intersect_original_GM=int((cropped & (cl == 2)).sum()),
        LC25_nonGM=int((cropped & (cl != 2)).sum()),
        mask_counts=counts,
        LC_trim={
            "source_mask_directory": str(src),
            "source_manifest_sha256": sha(src / "manifest.json"),
            "bounding_box": str(bp),
            "bounding_box_sha256": sha(bp),
            "full_voxels": n,
            "retained_voxels": kept,
            "removed_voxels": lost,
            "removed_percent": 100 * lost / n,
            "removed_volume_mm3": lost * vol,
            "unchanged_reference_mask_sha256": preserved,
        },
        diagnostics_note="class_summary.csv and reference construction diagnostic masks retain build_ye25_references.sh definitions; only LC output and LC-specific overlap diagnostics were updated.",
    )
    (stage / "manifest.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage.rename(out)
    print("PASS: GM, WM and CSF byte-identical in both mask sets.")
    print("Saved:", out)
    for row in counts:
        print(row)
finally:
    if stage is not None and stage.exists():
        shutil.rmtree(stage)
    lock.rmdir()
PYCODE
