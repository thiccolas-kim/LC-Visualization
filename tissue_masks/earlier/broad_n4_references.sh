#!/usr/bin/env bash
# Recreate the earlier broad N4 reference-mask experiment.
#
# Read the original four-class N4 result and choose a local box. This branch is distinct
# from the raw qMRI references used by extraction.
#
# Example from the project root
#     bash tissue_masks/earlier/broad_n4_references.sh qc
#
# Source in the original export
#     71_LC-Tissue-Reference-Masks.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Build local LC/reference masks from the original N4 tetra-contrast FCM K=4.
set -euo pipefail
ROOT=$LC_DISPLAY_ROOT
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
OUT=${LC_TISSUE_OUT:-$BASE/tissue_segmentation/LC_Tissue_Characterization}
CONTAINER=$NIGHRES_CONTAINER
MODE=${1:-help}
if [[ $# -gt 0 ]]; then shift; fi
die() {
  echo "ERROR: $*" >&2; exit 1
}
usage() { cat <<'EOF'
Usage:
  broad_n4_references.sh prepare [xmin xmax ymin ymax zmin zmax]
  broad_n4_references.sh inspect [MTw|R1|R2star|MTsat|PD|LCslab_MTon|LCslab_MToff]
  broad_n4_references.sh build GM_ID WM_ID CSF_ID
  broad_n4_references.sh view [hard|0.7|0.9] [background]
  broad_n4_references.sh qc
Default bounds (world RAS mm): -8 8 -42 -32 -30 -18.
Set LC_TISSUE_OUT to a NEW directory for alternate box/class assignments.
Set LC_FCM_EXP to the original N4 experiment directory if archived lookup fails.
No FCM rerun, no overwrite of existing masks or source images.
EOF
}
need() { [[ -s "$1" ]] || die "Missing: $1"; }
view() {
  local bg=${1:-MTw} p
  local -a dr=() d=()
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
      local s=mt-on
      [[ "$bg" == LCslab_MTon ]] || s=mt-off
      p="$BASE/LCslab/N10/LCslab_${s}_N10_mean.nii.gz"
      dr=(-dr 220 500 -cr .01 100000)
      ;;
    *) die 'Unknown background' ;; esac
  need "$p"
  command -v "$FSLEYES_BIN" >/dev/null || die 'Activate FSL on ohio.'
  args=(-s default -hc -izv -wl 4.086349 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800)
  if [[ "$bg" == LCslab_* ]]; then
    local mtw="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
    need "$mtw"
    args+=("$mtw" -ot volume -dr 750 950 -n 'N10 | MTw anatomy')
  fi
  args+=("$p" -ot volume "${dr[@]}" -n "N10 | $bg | original")
}
mask() {
  local p=$1 name=$2 r=$3 g=$4 b=$5 state=$6
  local -a d=()
  need "$p"
  [[ "$state" == on ]] || d=(-d)
  args+=("$p" -ot mask -mc "$r" "$g" "$b" -t .5 1 -a 55 -n "$name" "${d[@]}")
}
label() {
  local p=$1 lut=$2 name=$3 state=$4
  local -a d=()
  need "$p"
  need "$lut"
  [[ "$state" == on ]] || d=(-d)
  args+=("$p" -ot label -l "$lut" -a 65 -n "$name" "${d[@]}")
}
ye() {
  local p="$ATL/0_Display/full/Ye_combined.nii.gz" l="$ATL/0_Display/common_brainstem.lut"
  if [[ -s "$p" && -s "$l" ]]; then label "$p" "$l" 'Ye | original probability bands (toggle)' off; else echo 'WARNING: original Ye bands unavailable; generated LC25 mask remains available.' >&2; fi
}
case "$MODE" in
  help | -h | --help)
    usage; exit 0
    ;;
  inspect)
    [[ $# -le 1 ]] || die 'inspect takes one optional background'
    view "${1:-MTw}"
    P="$OUT/prepared"
    label "$P/FCM_K4_local.nii.gz" "$P/fcm_classes.lut" 'Original tetra-contrast FCM | local K4' on
    for i in 1 2 3 4; do mask "$P/FCM_class${i}.nii.gz" "FCM class $i | isolated" 0 1 1 off; done
    if [[ -s "$P/Allen_4V.nii.gz" ]]; then mask "$P/Allen_4V.nii.gz" 'Allen | fourth ventricle reference' .2 .6 1 off; fi
    mask "$P/Bounding_Box.nii.gz" 'Local bounding box (toggle)' .7 .7 .7 off
    mask "$P/LC_Exclusion_Zone.nii.gz" 'Ye >0 + 0.5 mm guard' 1 .5 0 off
    ye
    mask "$P/LC_Ye25.nii.gz" 'LC | Ye prob25' 1 0 0 on
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  view)
    [[ $# -le 2 ]] || die 'view [hard|0.7|0.9] [background]'
    v=${1:-hard}
    case "$v" in hard) P="$OUT/masks/hard" ;; 0.7) P="$OUT/masks/membership_0.7" ;; 0.9) P="$OUT/masks/membership_0.9" ;; *) die 'Choose hard, 0.7, or 0.9' ;; esac
    view "${2:-MTw}"
    label "$OUT/prepared/FCM_K4_local.nii.gz" "$OUT/prepared/fcm_classes.lut" 'Original local FCM | K4' off
    mask "$OUT/prepared/Bounding_Box.nii.gz" 'Bounding box' .7 .7 .7 off
    mask "$OUT/prepared/LC_Exclusion_Zone.nii.gz" 'LC exclusion zone' 1 .5 0 off
    label "$P/Combined_Tissue_Labels.nii.gz" "$OUT/masks/tissues.lut" "Tissue masks | $v" on
    mask "$P/GM.nii.gz" 'GM only' 0 .8 .25 off
    mask "$P/WM.nii.gz" 'WM only' .75 .15 .9 off
    mask "$P/CSF.nii.gz" 'CSF only' .3 .75 1 off
    mask "$P/LC_Ye25.nii.gz" 'LC only | Ye prob25' 1 0 0 off
    ye
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  qc)
    need "$OUT/prepared/class_summary.csv"
    cat "$OUT/prepared/class_summary.csv"
    if [[ -s "$OUT/masks/manifest.json" ]]; then cat "$OUT/masks/manifest.json"; fi; exit 0
    ;;
  prepare | build) ;;
  *)
    usage; exit 2
    ;;
esac
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing Singularity/Apptainer'; fi
need "$CONTAINER"
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$OUT" "$MODE" "${LC_FCM_EXP:-$LC_BROAD_FCM}" "$@" <<'PY'
import sys, os, json, csv, hashlib, tempfile, shutil
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
from scipy.ndimage import distance_transform_edt

root, out = map(Path, sys.argv[1:3])
mode = sys.argv[3]
override = sys.argv[4]
cli = sys.argv[5:]
base = root / "group_averages"
atl = root / "atlases"
seg = base / "tissue_segmentation"
prep = out / "prepared"


def req(p):
    if not p.is_file() or not p.stat().st_size:
        raise FileNotFoundError(p)
    return p


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def write_json(p, d):
    p.write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, rtol=0, atol=1e-3)


def read(p):
    return nib.load(str(req(p)))


def save(p, a, ref, dtype=np.uint8):
    h = ref.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(None, None)
    h["cal_min"] = 0
    h["cal_max"] = float(np.max(a))
    im = nib.Nifti1Image(np.asarray(a, dtype=dtype), ref.affine, h)
    im.set_qform(ref.affine, code=2)
    im.set_sform(ref.affine, code=2)
    nib.save(im, str(p))


def binary(p, ref):
    im = read(p)
    a = np.asanyarray(im.dataobj)
    if not same(im, ref) or not np.all(np.isin(a, [0, 1])):
        raise ValueError(f"Invalid binary mask/grid: {p}")
    return a == 1


def stage_for(dest, fn):
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(
            f"{dest} already exists. Use a new LC_TISSUE_OUT for another attempt."
        )
    dest.parent.mkdir(parents=True, exist_ok=True)
    lock = dest.parent / ("." + dest.name + ".lock")
    lock.mkdir()
    temp = None
    try:
        if dest.exists():
            raise FileExistsError(dest)
        temp = Path(tempfile.mkdtemp(prefix="." + dest.name + ".", dir=dest.parent))
        fn(temp)
        if dest.exists():
            raise FileExistsError(dest)
        temp.rename(dest)
        print("Saved:", dest)
    finally:
        if temp is not None and temp.exists():
            shutil.rmtree(temp)
        lock.rmdir()


if mode == "prepare":
    bounds = np.array(list(map(float, cli)) if cli else [-8, 8, -42, -32, -30, -18]).reshape(3, 2)
    if not np.all(np.isfinite(bounds)) or not np.all(bounds[:, 0] < bounds[:, 1]):
        raise ValueError("Invalid bounds: provide 6 ascending world-coordinate values")
    active = seg / "N4_FCM_Allen_Ye_4V_N10"
    prov = seg / "final_mask/archive_provenance.json"
    if override:
        exp = Path(override)
    elif active.is_dir():
        exp = active
    elif prov.is_file():
        info = json.loads(prov.read_text())
        exp = Path(
            info.get("path_relocations", {}).get(
                str(active), str(Path(info["archive_directory"]) / active.name)
            )
        )
    else:
        candidates = list((seg / "archive").glob("*_previous_experiments/N4_FCM_Allen_Ye_4V_N10"))
        if len(candidates) != 1:
            raise RuntimeError(
                f"Missing/ambiguous original experiment: {candidates}; set LC_FCM_EXP"
            )
        exp = candidates[0]
    folder = exp / "04_segmentation/N4/4_groups/qMRI"
    files = sorted(folder.glob("*_rfcm-class.nii.gz")) + sorted(folder.glob("*_rfcm-class.nii"))
    if len(files) != 1:
        raise RuntimeError(
            f"Expected exactly one original N4 qMRI K4 classification in {folder}: {files}"
        )
    cp = files[0]
    cls = read(cp)
    d = np.asanyarray(cls.dataobj)
    if d.ndim != 3 or not np.all(np.isin(d, [0, 1, 2, 3, 4])):
        raise ValueError("Unexpected class IDs")
    ref = read(base / "SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz")
    shape = np.array(ref.shape)
    if len(shape) != 3 or not np.allclose(
        ref.affine[:3, :3], np.diag(np.diag(ref.affine[:3, :3])), atol=1e-5
    ):
        raise ValueError("Expected axis-aligned N10 reference")
    spacing = nib.affines.voxel_sizes(ref.affine)
    if not np.allclose(spacing, 0.5, atol=1e-3, rtol=0):
        raise ValueError("Expected N10 0.5 mm grid")

    def origin(im):
        f = nib.affines.apply_affine(np.linalg.inv(ref.affine), im.affine[:3, 3])
        o = np.rint(f).astype(int)
        a = ref.affine.copy()
        a[:3, 3] = nib.affines.apply_affine(ref.affine, o)
        if (
            len(im.shape) != 3
            or not np.allclose(f, o, rtol=0, atol=1e-3)
            or not np.allclose(a, im.affine, rtol=0, atol=1e-3)
            or np.any(o < 0)
            or np.any(o + np.array(im.shape) > shape)
        ):
            raise ValueError("Image not an exact N10 subgrid")
        return o

    start = origin(cls)
    stop = start + np.array(cls.shape)
    idx = []
    for i in range(3):
        x = ref.affine[i, i] * np.arange(shape[i]) + ref.affine[i, 3]
        a = np.flatnonzero((x >= bounds[i, 0]) & (x <= bounds[i, 1]))
        if not len(a) or bounds[i, 0] < x.min() or bounds[i, 1] > x.max():
            raise ValueError("Box outside N10 field of view")
        idx.append(a)
    lo = np.array([a[0] for a in idx])
    hi = np.array([a[-1] + 1 for a in idx])
    sl = tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))
    size = hi - lo
    affine = ref.affine.copy()
    affine[:3, 3] = nib.affines.apply_affine(ref.affine, lo)
    local = nib.Nifti1Image(np.zeros(tuple(size), np.uint8), affine, ref.header.copy())

    def embed(a, o):
        z = np.zeros(tuple(size), dtype=a.dtype)
        l = np.maximum(lo, o)
        h = np.minimum(hi, o + np.array(a.shape))
        if np.all(h > l):
            z[tuple(slice(int(x), int(y)) for x, y in zip(l - lo, h - lo))] = a[
                tuple(slice(int(x), int(y)) for x, y in zip(l - o, h - o))
            ]
        return z

    cl = embed(d, start).astype(np.uint8)
    # Use the exact same affine-only, nearest-neighbour procedure as combine_allen_ye.sh.
    y0p = atl / "Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz"
    y25p = atl / "Ye/raw/LCTMP_n53_5SD_prob25.nii.gz"
    y0im = read(y0p)
    if not same(y0im, ref):
        raise ValueError("Ye prob0 is not on N10 grid")
    y0data = np.asanyarray(y0im.dataobj)
    if not np.all(np.isin(y0data, [0, 1])):
        raise ValueError("Expected binary Ye prob0")
    y0 = y0data == 1
    y25im = read(y25p)
    y25data = np.asanyarray(
        resample_from_to(y25im, (ref.shape, ref.affine), order=0, cval=0).dataobj
    )
    if not np.isfinite(y25data).all():
        raise ValueError("Nonfinite values in resampled Ye prob25")
    y25 = y25data > 0
    del y25data
    total25 = int(y25.sum())
    total0 = int(y0.sum())
    if not total25 or not total0 or np.any(y25 & ~y0):
        raise ValueError("Ye prob25 is empty or not nested in Ye prob0; verify atlas geometry")
    lc = y25[sl].copy()
    lc0 = y0[sl].copy()
    del y25
    if not lc.any():
        raise ValueError("No Ye prob25 voxels inside box")
    # Pad the crop so LC voxels outside the box contribute to the guard.
    guard_mm = 0.5
    pad = np.ceil(guard_mm / spacing).astype(int) + 1
    lpad = np.maximum(lo - pad, 0)
    hpad = np.minimum(hi + pad, shape)
    padded = y0[tuple(slice(int(a), int(b)) for a, b in zip(lpad, hpad))]
    if not padded.any():
        raise ValueError("No Ye support near box")
    dist = distance_transform_edt(~padded, sampling=spacing)
    guard = (
        dist[tuple(slice(int(a), int(b)) for a, b in zip(lo - lpad, hi - lpad))] <= guard_mm + 1e-6
    )
    del y0, y0data, padded, dist
    if np.any(lc & ~guard):
        raise ValueError("LC not contained in exclusion zone")
    mems = {}
    mp = {}
    stem = cp.name.split("_rfcm-class.nii")[0]
    for k in range(1, 5):
        paths = [
            p
            for p in (
                folder / (stem + f"_rfcm-mem{k}.nii.gz"),
                folder / (stem + f"_rfcm-mem{k}.nii"),
            )
            if p.is_file()
        ]
        if len(paths) != 1:
            raise RuntimeError(f"Missing/ambiguous membership {k}: {paths}")
        im = read(paths[0])
        a = np.asarray(im.dataobj, dtype=np.float32)
        if (
            not same(im, cls)
            or not np.isfinite(a[d > 0]).all()
            or np.any(a[d > 0] < -1e-5)
            or np.any(a[d > 0] > 1 + 1e-5)
        ):
            raise ValueError(f"Invalid membership {k}")
        a = np.where(d > 0, np.clip(a, 0, 1), 0)
        mems[k] = embed(a, start)
        mp[k] = str(paths[0])
    four = atl / "Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz"
    four_full = atl / "Allen/registered_AHEAD/Allen_fourth_ventricle_N10.nii.gz"
    if four_full.is_file():
        four = four_full
    av = None
    if four.is_file():
        im = read(four)
        o = origin(im)
        av = embed(np.asanyarray(im.dataobj) > 0, o)
    qpaths = {
        c: base / f"MPM/{f}/N10/{f}_N10_mean.nii.gz"
        for c, f in [("R1", "R1map"), ("R2star", "R2starmap"), ("MTsat", "MTsat"), ("PD", "PDmap")]
    }
    q = {}
    for c, p in qpaths.items():
        im = read(p)
        if not same(im, ref):
            raise ValueError(f"Raw qMRI grid mismatch {p}")
        q[c] = np.asarray(im.dataobj[sl], dtype=np.float64)
    rows = []
    for k in range(1, 5):
        m = (cl == k) & ~guard
        n = int(m.sum())
        row = {
            "class_id": k,
            "voxels_in_box": int((cl == k).sum()),
            "voxels_after_guard": n,
            "voxels_membership_ge_0.7": int((m & (mems[k] >= 0.7)).sum()),
            "voxels_membership_ge_0.9": int((m & (mems[k] >= 0.9)).sum()),
            "Allen_4V_overlap_voxels": int((m & av).sum()) if av is not None else "",
            "Allen_4V_fraction_of_class": float((m & av).sum() / n) if av is not None and n else "",
        }
        for c, a in q.items():
            v = a[m & np.isfinite(a)]
            row[c + "_median"] = float(np.median(v)) if v.size else ""
            row[c + "_finite_n"] = int(v.size)
        rows.append(row)
    meta = {
        "source_classification": str(cp),
        "classification_sha256": sha(cp),
        "source_memberships": {str(k): {"path": p, "sha256": sha(Path(p))} for k, p in mp.items()},
        "source_qMRI": {c: str(p) for c, p in qpaths.items()},
        "Ye_prob0": str(y0p),
        "Ye_prob25": str(y25p),
        "Ye_alignment": "Header-only nearest-neighbor grid resampling, not independent anatomical registration",
        "Ye_prob25_total_N10_voxels": total25,
        "Ye_prob25_in_box": int(lc.sum()),
        "Ye_prob25_in_FCM_support": int((lc & (cl > 0)).sum()),
        "Ye_prob0_total_N10_voxels": total0,
        "box_world_RAS_mm": bounds.tolist(),
        "crop_start": lo.tolist(),
        "crop_stop": hi.tolist(),
        "voxel_volume_mm3": float(abs(np.linalg.det(affine[:3, :3]))),
        "guard_mm": guard_mm,
        "guard_definition": "voxel-center Euclidean distance <=0.5 mm from any Ye prob0 voxel, including outside box",
        "Allen_4V_reference": str(four) if av is not None else None,
        "FCM_support_in_box_voxels": int((cl > 0).sum()),
        "class_mapping": "Not assigned; inspect and confirm before build",
    }

    def work(p):
        save(p / "FCM_K4_local.nii.gz", cl, local)
        save(p / "Bounding_Box.nii.gz", np.ones(tuple(size), bool), local)
        save(p / "LC_Ye25.nii.gz", lc, local)
        save(p / "Ye_prob0_local.nii.gz", lc0, local)
        save(p / "LC_Exclusion_Zone.nii.gz", guard, local)
        if av is not None:
            save(p / "Allen_4V.nii.gz", av, local)
        for k in range(1, 5):
            save(p / f"FCM_class{k}.nii.gz", cl == k, local)
            save(p / f"FCM_mem{k}.nii.gz", mems[k], local, np.float32)
        # Distinct fixed colors for IDs; no tissue identity implied.
        (p / "fcm_classes.lut").write_text(
            "0 0 0 0 Background\n1 0.60 0.90 0.15 Class_1\n2 0.15 0.70 0.30 Class_2\n3 0.75 0.15 0.85 Class_3\n4 0.55 0.55 0.55 Class_4\n"
        )
        with (p / "class_summary.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        write_json(p / "manifest.json", meta)

    stage_for(prep, work)
    print(f"Ye25 in box: {lc.sum()}/{total25}; inside FCM support: {(lc & (cl > 0)).sum()}")
    if lc.sum() != total25:
        print("WARNING: box clips Ye25. Enlarge box in a NEW LC_TISSUE_OUT before build.")
    print("Class diagnostics (not tissue assignments):")
    for row in rows:
        print(row)
    print("Next: inspect in FSLeyes and supply verified GM WM CSF class IDs.")
else:
    if len(cli) != 3:
        raise ValueError("build requires GM_ID WM_ID CSF_ID (in that order)")
    ids = list(map(int, cli))
    if len(set(ids)) != 3 or not all(i in (1, 2, 3, 4) for i in ids):
        raise ValueError("Specify three distinct class IDs from 1 through 4")
    meta = json.loads(req(prep / "manifest.json").read_text())
    im = read(prep / "FCM_K4_local.nii.gz")
    cl = np.asanyarray(im.dataobj)
    if not np.all(np.isin(cl, [0, 1, 2, 3, 4])):
        raise ValueError("Invalid prepared classification")
    lc = binary(prep / "LC_Ye25.nii.gz", im)
    guard = binary(prep / "LC_Exclusion_Zone.nii.gz", im)
    if not lc.any() or lc.sum() != meta["Ye_prob25_total_N10_voxels"] or np.any(lc & ~guard):
        raise ValueError(
            "Box does not contain complete Ye25 or exclusion zone invalid; prepare a larger box"
        )
    names = ["GM", "WM", "CSF"]
    mapping = dict(zip(names, ids))
    mems = {}
    for k in ids:
        mi = read(prep / f"FCM_mem{k}.nii.gz")
        a = np.asarray(mi.dataobj, dtype=np.float32)
        if not same(mi, im) or not np.isfinite(a).all() or np.any((a < 0) | (a > 1)):
            raise ValueError(f"Invalid prepared membership {k}")
        mems[k] = a
    excluded = next(k for k in (1, 2, 3, 4) if k not in ids)
    results = {}

    def work(p):
        (p / "tissues.lut").write_text(
            "0 0 0 0 Background\n1 1 0 0 LC_Ye25\n2 0 0.8 0.25 GM\n3 0.75 0.15 0.9 WM\n4 0.3 0.75 1 CSF\n"
        )
        for tag, thr in [("hard", None), ("membership_0.7", 0.7), ("membership_0.9", 0.9)]:
            dr = p / tag
            dr.mkdir()
            masks = {"LC_Ye25": lc}
            for name, k in mapping.items():
                a = (cl == k) & ~guard
                if thr is not None:
                    a &= mems[k] >= thr
                masks[name] = a
            if thr is None and any(not a.any() for a in masks.values()):
                raise ValueError(
                    "Empty standard tissue mask; inspect box/class mapping before build"
                )
            stacked = np.stack(list(masks.values()))
            if np.any(stacked.sum(axis=0) > 1):
                raise RuntimeError("Masks overlap")
            lab = np.zeros(cl.shape, np.uint8)
            results[tag] = {}
            for j, (name, a) in enumerate(masks.items(), 1):
                save(dr / (name + ".nii.gz"), a, im)
                lab[a] = j
                n = int(a.sum())
                results[tag][name] = {"voxels": n, "volume_mm3": n * meta["voxel_volume_mm3"]}
                if n == 0:
                    print(f"WARNING: empty {tag} {name}; do not extract statistics from this mask")
            save(dr / "Combined_Tissue_Labels.nii.gz", lab, im)
        save(p / "Unassigned_FCM_class.nii.gz", (cl == excluded) & ~guard, im)
        write_json(
            p / "manifest.json",
            {
                "prepared_manifest": str(prep / "manifest.json"),
                "prepared_manifest_sha256": sha(prep / "manifest.json"),
                "source_classification": meta["source_classification"],
                "class_mapping_user_confirmed": mapping,
                "excluded_class_id": excluded,
                "LC": "Ye prob25, identical across all variants; not intersected with FCM",
                "reference_rule": "hard assignment within box, excluding Ye prob0 plus 0.5 mm guard; optional membership threshold; Allen 4V used for QC only",
                "volumes": results,
            },
        )

    stage_for(out / "masks", work)
    print(json.dumps(results, indent=2))
PY
