#!/usr/bin/env bash
# Clean boundary voxels and connected components in the bounded references.
#
# Uses the prepared bounded crop. Inspect can call prepare_references automatically. Review
# the GM distance rule and the WM and CSF exclusion region before building.
#
# Example from the project root
#     bash tissue_masks/bounded_qmri/clean_reference_edges.sh qc
#
# Source in the original export
#     74_LC-Cleaned-Tissue-Masks.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Build local reference masks from prepare_references.sh's prepared, NEW bounded qMRI K4 results.
set -euo pipefail
ROOT=$LC_DISPLAY_ROOT
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
OUT=${LC_TISSUE_OUT:-$BASE/tissue_segmentation/tissue_characterization/FCM_Bounded_qMRI_K4}
P="$OUT/prepared"
DEST=${LC_CLEANED_MASK_OUT:-$OUT/masks_edge_cleaned}
CONTAINER=$NIGHRES_CONTAINER
MODE=${1:-help}
[[ $# -eq 0 ]] || shift
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing: $1"; }
case "$MODE" in
  help | -h | --help)
    cat <<'EOF'
Usage:
  clean_reference_edges.sh inspect [background]
  clean_reference_edges.sh diagnostics
  clean_reference_edges.sh build GM_ID WM_ID CSF_ID [GM_max_distance_mm]
  clean_reference_edges.sh view [hard|0.7|0.9] [background]
  clean_reference_edges.sh qc
Requires prepare_references.sh prepare (automatically runs it for inspect if missing).
Confirm class IDs using fixed colors and raw qMRI/Allen 4V diagnostics.
GM: after LC exclusion, keep 6-connected components reaching within 2 mm
of Ye >0% (default); optional maximum distance clips connected extensions.
Set LC_GM_SEED_MM to change the 2 mm seed distance.
WM/CSF: hard class assignments minus Ye >0% + 0.5 mm guard.
Optional membership >=0.7 and >=0.9 versions. No rerun or overwrite.
For another attempt, set LC_CLEANED_MASK_OUT to a new absolute directory.
EOF
    exit 0
    ;;
  inspect)
    [[ $# -le 1 ]] || die 'inspect [background]'
    s="$SCRIPT_DIR/prepare_references.sh"
    need "$s"
    if [[ ! -s "$P/manifest.json" ]]; then bash "$s" prepare; fi
    exec bash "$s" inspect "${1:-MTw}"
    ;;
  diagnostics)
    need "$P/class_summary.csv"
    cat "$P/class_summary.csv"; exit 0
    ;;
  qc)
    need "$DEST/manifest.json"
    cat "$DEST/manifest.json"
    echo
    cat "$DEST/gm_components.csv"; exit 0
    ;;
  view)
    [[ $# -le 2 ]] || die 'view [hard|0.7|0.9] [background]'
    case "${1:-hard}" in hard) V="$DEST/hard" ;; 0.7) V="$DEST/membership_0.7" ;; 0.9) V="$DEST/membership_0.9" ;; *) die 'Choose hard, 0.7 or 0.9' ;; esac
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
      *) die 'Choose MTw, R1, R2star, MTsat or PD' ;; esac
    args=(-s default -hc -izv -wl 4.086349 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800)
    add() {
      need "$1"
      args+=("$@")
    }
    add "$p" -ot volume "${dr[@]}" -n "N10 | $bg"
    need "$P/fcm_classes.lut"
    need "$DEST/tissues.lut"
    add "$P/FCM_K4_local.nii.gz" -ot label -l "$P/fcm_classes.lut" -a 70 -n 'Original bounded qMRI FCM K4' -d
    add "$DEST/GM_before_cleanup.nii.gz" -ot mask -mc 0 1 1 -t .5 1 -a 60 -n 'GM before component cleanup' -d
    add "$DEST/GM_removed.nii.gz" -ot mask -mc 1 .5 0 -t .5 1 -a 80 -n 'GM removed by spatial cleanup' -d
    add "$P/LC_Exclusion_Zone.nii.gz" -ot mask -mc 1 .6 0 -t .5 1 -a 40 -n 'Ye >0 plus 0.5 mm guard' -d
    add "$DEST/GM_components.nii.gz" -ot label -l random -a 80 -n 'GM connected component IDs' -d
    if [[ -s "$P/Allen_4V.nii.gz" ]]; then add "$P/Allen_4V.nii.gz" -ot mask -mc .2 .6 1 -t .5 1 -a 55 -n 'Allen fourth ventricle reference' -d; fi
    add "$V/Combined_Tissue_Labels.nii.gz" -ot label -l "$DEST/tissues.lut" -a 75 -n "Cleaned tissue masks | ${1:-hard}"
    add "$V/GM.nii.gz" -ot mask -mc .15 .7 .3 -t .5 1 -a 70 -n 'GM | cleaned' -d
    add "$V/WM.nii.gz" -ot mask -mc .75 .15 .85 -t .5 1 -a 70 -n 'WM | isolated' -d
    add "$V/CSF.nii.gz" -ot mask -mc .6 .9 .15 -t .5 1 -a 70 -n 'CSF | isolated' -d
    add "$V/LC_Ye25.nii.gz" -ot mask -mc 1 0 0 -t .5 1 -a 100 -n 'LC | Ye prob25' -d
    if [[ -s "$ATL/0_Display/full/Ye_combined.nii.gz" && -s "$ATL/0_Display/common_brainstem.lut" ]]; then add "$ATL/0_Display/full/Ye_combined.nii.gz" -ot label -l "$ATL/0_Display/common_brainstem.lut" -a 100 -n 'Ye | original probability bands' -d; fi
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  build) [[ $# -eq 3 || $# -eq 4 ]] || die 'build GM_ID WM_ID CSF_ID [GM_max_distance_mm]' ;;
  *) die 'Use help' ;;
esac
need "$P/manifest.json"
need "$CONTAINER"
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing container runtime'; fi
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$P" "$DEST" "${LC_GM_SEED_MM:-2.0}" "$@" <<'PY'
import sys, json, csv, hashlib, tempfile, shutil
from pathlib import Path
import numpy as np
import nibabel as nib
from scipy.ndimage import label, generate_binary_structure, distance_transform_edt

root, p, dest = map(Path, sys.argv[1:4])
seed = float(sys.argv[4])
ids = list(map(int, sys.argv[5:8]))
cap = float(sys.argv[8]) if len(sys.argv) == 9 else None
if len(set(ids)) != 3 or not all(i in (1, 2, 3, 4) for i in ids):
    raise ValueError("Specify three distinct IDs 1–4 in GM WM CSF order")
if (
    not np.isfinite(seed)
    or seed <= 0.5
    or (cap is not None and (not np.isfinite(cap) or cap <= 0.5))
):
    raise ValueError("Distances must be finite and >0.5 mm")
if cap is not None:
    seed = min(seed, cap)
if dest.exists() or dest.is_symlink():
    raise FileExistsError(f"{dest} already exists; choose a NEW LC_CLEANED_MASK_OUT")


def sha(x):
    h = hashlib.sha256()
    with Path(x).open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


meta = json.loads((p / "manifest.json").read_text())
exp = root / "group_averages/tissue_segmentation/clustering/FCM_Bounded_qMRI_K4"
run = exp / "manifest.json"
rm = json.loads(run.read_text())
if rm.get("channels") != ["R1", "R2star", "MTsat", "PD"] or "4" not in rm.get("experiments", {}):
    raise ValueError("Not the new tetra-contrast qMRI run")
if meta["source_FCM_run_manifest_sha256"] != sha(run):
    raise ValueError("Prepared data do not match current FCM run; prepare again in new directory")
source = Path(meta["source_classification"])
if (
    source.parent.resolve() != (exp / "4_groups").resolve()
    or sha(source) != meta["classification_sha256"]
):
    raise ValueError("Source class provenance mismatch")
im = nib.load(str(p / "FCM_K4_local.nii.gz"))
cl = np.asanyarray(im.dataobj)
src = nib.load(str(source))


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, rtol=0, atol=1e-3)


if not same(im, src) or not np.array_equal(cl, np.asanyarray(src.dataobj)):
    raise ValueError("Prepared and original bounded classifications differ")
if cl.ndim != 3 or not np.all(np.isin(cl, [0, 1, 2, 3, 4])):
    raise ValueError("Invalid classification")


def read(name, binary=True):
    j = nib.load(str(p / name))
    a = np.asanyarray(j.dataobj)
    if not same(im, j) or not np.isfinite(a).all():
        raise ValueError(f"Grid/finite mismatch: {name}")
    if binary:
        if not np.all(np.isin(a, [0, 1])):
            raise ValueError(f"Not binary: {name}")
        return a == 1
    if np.any((a < 0) | (a > 1)):
        raise ValueError(f"Invalid memberships: {name}")
    return a


lc = read("LC_Ye25.nii.gz")
lc0 = read("Ye_prob0_local.nii.gz")
guard = read("LC_Exclusion_Zone.nii.gz")
box = read("Bounding_Box.nii.gz")
if (
    not lc.any()
    or lc.sum() != meta["Ye_prob25_total_N10_voxels"]
    or np.any(lc & ~lc0)
    or np.any(lc0 & ~guard)
):
    raise ValueError(
        "LC atlas clipped or exclusion invalid; verify prepare_references.sh preparation"
    )
if not lc0.any() or not box.all():
    raise ValueError("Expected rectangular prepared box with Ye support")
spacing = nib.affines.voxel_sizes(im.affine)
vol = float(abs(np.linalg.det(im.affine[:3, :3])))
# Use full Ye>0 N10 support near crop, so out-of-box LC voxels contribute to distance.
y0 = nib.load(str(meta["Ye_prob0"]))
inv = np.linalg.inv(y0.affine)
startf = nib.affines.apply_affine(inv, im.affine[:3, 3])
start = np.rint(startf).astype(int)
stop = start + np.array(im.shape)
a = y0.affine.copy()
a[:3, 3] = nib.affines.apply_affine(y0.affine, start)
if not np.allclose(a, im.affine, rtol=0, atol=1e-3) or np.any(start < 0) or np.any(stop > y0.shape):
    raise ValueError("Ye grid mismatch")
pad = np.ceil(max(seed, cap or seed) / spacing).astype(int) + 2
lo = np.maximum(start - pad, 0)
hi = np.minimum(stop + pad, y0.shape)
sl = lambda a, b: tuple(slice(int(x), int(y)) for x, y in zip(a, b))
y = np.asanyarray(y0.dataobj[sl(lo, hi)]) > 0
if not np.array_equal(y[sl(start - lo, stop - lo)], lc0):
    raise ValueError("Prepared Ye>0 differs from source")
dist = distance_transform_edt(~y, sampling=spacing)[sl(start - lo, stop - lo)]
# Distances beyond the padded window are not used for decisions (component min is exact if within seed/cap).
expected_guard = dist <= 0.5 + 1e-6
if not np.array_equal(guard, expected_guard):
    raise ValueError("Prepared guard differs from 0.5 mm physical-distance rule")
mapping = dict(zip(("GM", "WM", "CSF"), ids))
raw = {name: (cl == k) & ~guard for name, k in mapping.items()}
gm = raw["GM"]
# Apply optional distance cap before connectivity so detached extensions cannot reconnect.
candidate = gm.copy() if cap is None else gm & (dist <= cap + 1e-6)
cc, n = label(candidate, structure=generate_binary_structure(3, 1))
kept = np.zeros_like(gm)
rows = []
edge = np.zeros_like(gm)
for axis in range(3):
    s = [slice(None)] * 3
    s[axis] = 0
    edge[tuple(s)] = True
    s[axis] = -1
    edge[tuple(s)] = True
for k in range(1, n + 1):
    m = cc == k
    near = bool(np.any(m & (dist <= seed + 1e-6)))
    touches = bool(np.any(m & edge))
    if near:
        kept |= m
    rows.append(
        {
            "component_id": k,
            "voxels": int(m.sum()),
            "touches_box_face": touches,
            "intersects_LC_neighborhood": near,
            "retained": near,
        }
    )
if not kept.any():
    raise ValueError(
        "No GM component reaches seed neighborhood. Check ID or adjust LC_GM_SEED_MM after visual inspection."
    )
raw["GM"] = kept
masks = {"LC_Ye25": lc, **raw}
if any(not m.any() for m in masks.values()):
    raise ValueError("Empty hard tissue mask; verify mapping")
mem = {name: read(f"FCM_mem{k}.nii.gz", False) for name, k in mapping.items()}
# Preserve connectivity of the hard-mask spatial cleanup; membership variants may be fragmented.
allen = read("Allen_4V.nii.gz") if (p / "Allen_4V.nii.gz").is_file() else None


def save(path, arr, dtype=np.uint8):
    h = im.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(None, None)
    h["cal_min"] = 0
    h["cal_max"] = float(np.max(arr))
    out = nib.Nifti1Image(np.asarray(arr, dtype=dtype), im.affine, h)
    out.set_qform(im.affine, code=2)
    out.set_sform(im.affine, code=2)
    nib.save(out, str(path))


report = {}
dest.parent.mkdir(parents=True, exist_ok=True)
lock = dest.parent / ("." + dest.name + ".lock")
lock.mkdir()
stage = None
try:
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    stage = Path(tempfile.mkdtemp(prefix="." + dest.name + ".", dir=dest.parent))
    save(stage / "GM_before_cleanup.nii.gz", gm)
    save(stage / "GM_removed.nii.gz", gm & ~kept)
    save(stage / "GM_components.nii.gz", cc, np.int32)
    save(stage / "GM_removed_by_distance_cap.nii.gz", gm & ~candidate)
    save(
        stage / "Unassigned_FCM_class.nii.gz",
        (cl == next(k for k in (1, 2, 3, 4) if k not in ids)) & ~guard,
    )
    (stage / "tissues.lut").write_text(
        "0 0 0 0 Background\n1 1 0 0 LC_Ye25\n2 0.15 0.70 0.30 GM\n3 0.75 0.15 0.85 WM\n4 0.60 0.90 0.15 CSF\n"
    )
    with (stage / "gm_components.csv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "component_id",
                "voxels",
                "touches_box_face",
                "intersects_LC_neighborhood",
                "retained",
            ],
        )
        w.writeheader()
        w.writerows(rows)
    for tag, thr in [("hard", None), ("membership_0.7", 0.7), ("membership_0.9", 0.9)]:
        v = stage / tag
        v.mkdir()
        ms = {
            "LC_Ye25": lc,
            **{name: m if thr is None else m & (mem[name] >= thr) for name, m in raw.items()},
        }
        if np.any(np.sum(np.stack(list(ms.values())), axis=0) > 1):
            raise RuntimeError("Overlapping tissue masks")
        combined = np.zeros(cl.shape, np.uint8)
        report[tag] = {}
        for k, (name, m) in enumerate(ms.items(), 1):
            save(v / (name + ".nii.gz"), m)
            combined[m] = k
            count = int(m.sum())
            report[tag][name] = {"voxels": count, "volume_mm3": count * vol}
            if not count:
                print(f"WARNING: {tag} {name} is empty; do not extract intensities")
        save(v / "Combined_Tissue_Labels.nii.gz", combined)
    a4 = (
        None
        if allen is None
        else {
            "overlap_voxels": int((raw["CSF"] & allen).sum()),
            "fraction_of_CSF": float((raw["CSF"] & allen).sum() / raw["CSF"].sum()),
        }
    )
    provenance = {
        "prepared_manifest": str(p / "manifest.json"),
        "prepared_manifest_sha256": sha(p / "manifest.json"),
        "source_classification": str(source),
        "source_classification_sha256": sha(source),
        "class_mapping_selected_by_user": mapping,
        "LC_alignment": meta["Ye_alignment"],
        "guard_mm": 0.5,
        "GM_rule": "6-connected components of hard GM after guard (and optional distance cap), retain only components intersecting LC neighborhood; central component may touch box",
        "GM_seed_distance_mm": seed,
        "GM_max_distance_mm": cap,
        "GM_before_voxels": int(gm.sum()),
        "GM_after_voxels": int(kept.sum()),
        "GM_removed_voxels": int((gm & ~kept).sum()),
        "GM_components_total": n,
        "GM_components_retained": sum(r["retained"] for r in rows),
        "CSF_Allen4V_QC": a4,
        "volumes": report,
        "warning": "Tissue class identities are provisional; confirm from original qMRI and anatomy. Membership is not tissue probability.",
    }
    (stage / "manifest.json").write_text(json.dumps(provenance, indent=2, allow_nan=False) + "\n")
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(dest)
    stage.rename(dest)
    print(json.dumps(provenance, indent=2))
    print("Saved:", dest)
finally:
    if stage is not None and stage.exists():
        shutil.rmtree(stage)
    lock.rmdir()
PY
