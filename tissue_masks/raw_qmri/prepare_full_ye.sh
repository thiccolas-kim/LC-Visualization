#!/usr/bin/env bash
# Prepare the raw four-class qMRI crop containing the full Ye region.
#
# The prepare action reads the broad raw labels, membership maps, box and full Ye mask. It
# adds a 0.5 mm margin without refitting. Use inspect and diagnostics before assigning class
# IDs.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example from the project root
#     bash tissue_masks/raw_qmri/prepare_full_ye.sh diagnostics
#
# Source in the original export
#     80_LC-Raw-qMRI-Local-Reference-Masks-FullYe.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Crop original broad RAW qMRI K4 labels; extend original box to contain full Ye0 and Ye25 plus 0.5 mm. No refit.
set -euo pipefail
ROOT=$LC_DISPLAY_ROOT
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
SEG="$BASE/tissue_segmentation"
RAW="$LC_BROAD_FCM/04_segmentation/raw/4_groups/qMRI"
PREV="${LC_BOX_SOURCE:-$SEG/tissue_characterization/FCM_Bounded_qMRI_K4/masks_intensity_reference_GM_Ye25_LC_boxclipped}"
OUT="$(lc_full_ye_directory)"
CONTAINER=$NIGHRES_CONTAINER
mode=${1:-help}
[[ $# == 0 ]] || shift
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing: $1"; }
shopt -s nullglob
case "$mode" in
  help | -h | --help)
    echo "Usage: $0 prepare | inspect | diagnostics | build GM_ID WM_ID CSF_ID | view [hard|primary] [MTw|R1|R2star|MTsat|PD] | qc"; exit 0
    ;;
  diagnostics)
    need "$OUT/prepared/class_summary.csv"
    cat "$OUT/prepared/class_summary.csv"; exit 0
    ;;
  qc)
    need "$OUT/masks/manifest.json"
    cat "$OUT/masks/manifest.json"
    cat "$OUT/masks/mask_counts.csv"; exit 0
    ;;
  inspect | view)
    P="$OUT/prepared"
    V="$OUT/masks/${1:-hard}"
    bg=${2:-MTw}
    if [[ "$mode" == inspect ]]; then bg=${1:-MTw}; else case "${1:-hard}" in hard | primary) ;; *) die 'Choose hard or primary' ;; esac; fi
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
      local p=$1 n=$2 r=$3 g=$4 b=$5
      add "$p" -ot mask -mc "$r" "$g" "$b" -t .5 1 -a 65 -n "$n" -d
    }
    add "$p" -ot volume "${dr[@]}" -n "N10 | $bg"
    classes=("$RAW/"*_rfcm-class.nii.gz "$RAW/"*_rfcm-class.nii)
    [[ ${#classes[@]} == 1 ]] || die 'Missing or ambiguous original raw K4'
    add "${classes[0]}" -ot label -l random -a 80 -n 'Original broad RAW qMRI K4' -d
    flags=()
    [[ "$mode" == inspect ]] || flags=(-d)
    add "$P/FCM_K4_box.nii.gz" -ot label -l random -a 100 -n 'RAW qMRI K4 | box only' -d
    add "$P/FCM_K4_local.nii.gz" -ot label -l random -a 100 -n 'RAW qMRI K4 | box + 4 mm locality' "${flags[@]}"
    for k in 1 2 3 4; do mask "$P/Class${k}.nii.gz" "Class $k | isolated local" 0 1 1; done
    mask "$P/Bounding_Box.nii.gz" 'Expanded box | full Ye extent' .8 .8 .8
    mask "$P/Original_Bounding_Box.nii.gz" 'Previous bounding box' 1 .5 0
    mask "$P/Local_zone.nii.gz" '4 mm local ROI' .5 .5 .8
    mask "$P/Allen_4V.nii.gz" 'Allen fourth ventricle QC' .2 .6 1
    if [[ "$mode" == view ]]; then
      mask "$OUT/masks/GM_removed.nii.gz" 'GM removed by connectivity/exclusion' 1 .5 0
      mask "$V/GM.nii.gz" 'GM only' .15 .7 .3
      mask "$V/WM.nii.gz" 'WM only' .75 .15 .85
      mask "$V/CSF.nii.gz" 'CSF only' .6 .9 .15
      mask "$V/LC_Ye25.nii.gz" 'LC only' 1 0 0
      add "$V/Combined_Tissue_Labels.nii.gz" -ot label -l "$OUT/masks/tissues.lut" -a 100 -n 'Four local tissue masks'
    else
      add "$P/LC_Ye25.nii.gz" -ot mask -mc 1 0 0 -t .5 1 -a 100 -n 'Full Ye25 | LC' -d
    fi
    flags=()
    [[ "$mode" == inspect ]] || flags=(-d)
    add "$ATL/0_Display/full/Ye_combined.nii.gz" -ot label -l "$ATL/0_Display/common_brainstem.lut" -a 100 -n 'Ye | original probability bands' "${flags[@]}"
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  prepare) [[ $# == 0 ]] || die 'prepare takes no arguments' ;;
  build) [[ $# == 3 ]] || die 'Supply verified GM WM CSF class IDs' ;;
  *) die 'Use help' ;;
esac
need "$CONTAINER"
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing container runtime'; fi
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$RAW" "$PREV" "$OUT" "$mode" "$@" <<'PY'
import sys, json, csv, hashlib, tempfile, shutil
from pathlib import Path
import numpy as np
import nibabel as nib
from scipy.ndimage import distance_transform_edt, label, generate_binary_structure

root, raw, prev, out = map(Path, sys.argv[1:5])
mode = sys.argv[5]
base = root / "group_averages"
atl = root / "atlases"
P = out / "prepared"


def read(p):
    return nib.load(str(p))


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def same(j, r):
    return j.shape == r.shape and np.allclose(j.affine, r.affine, atol=1e-3, rtol=0)


def save(p, a, r, dtype=np.uint8):
    h = r.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(None, None)
    h["cal_min"] = 0
    h["cal_max"] = float(np.max(a))
    j = nib.Nifti1Image(np.asarray(a, dtype=dtype), r.affine, h)
    j.set_qform(r.affine, code=2)
    j.set_sform(r.affine, code=2)
    nib.save(j, str(p))


def csvwrite(p, rows):
    with p.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def js(p, d):
    p.write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")


def publish(dest, fn):
    dest.parent.mkdir(parents=True, exist_ok=True)
    lock = dest.parent / ("." + dest.name + ".lock")
    lock.mkdir()
    stage = None
    try:
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        stage = Path(tempfile.mkdtemp(prefix="." + dest.name + ".", dir=dest.parent))
        fn(stage)
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(dest)
        stage.rename(dest)
    finally:
        if stage is not None and stage.exists():
            shutil.rmtree(stage)
        lock.rmdir()
    print("Saved:", dest)


# Exact subgrid copying: no interpolation, no relabeling.
oldref = read(prev / "FCM_Bounding_Box.nii.gz")
oldbox = np.asanyarray(oldref.dataobj)
if not np.any(oldbox == 1) or not np.all(np.isin(oldbox, [0, 1])):
    raise ValueError("Invalid prior bounding box")
spacing = nib.affines.voxel_sizes(oldref.affine)
vol = float(abs(np.linalg.det(oldref.affine[:3, :3])))
if not np.allclose(spacing, 0.5, atol=1e-3, rtol=0):
    raise ValueError("Expected 0.5 mm N10 grid")


def offset(j, r):
    t = np.linalg.inv(r.affine) @ j.affine
    o = np.rint(t[:3, 3]).astype(int)
    if (
        len(j.shape) != 3
        or not np.allclose(t[:3, :3], np.eye(3), atol=1e-3, rtol=0)
        or not np.allclose(t[:3, 3], o, atol=1e-3, rtol=0)
    ):
        raise ValueError("Not the same voxel lattice")
    return o


def extract(j, r):
    o = offset(j, r)
    l = np.maximum(o, 0)
    h = np.minimum(o + np.array(j.shape), r.shape)
    a = np.zeros(r.shape, np.float32)
    if np.all(h > l):
        a[tuple(slice(x, y) for x, y in zip(l, h))] = np.asarray(
            j.dataobj[tuple(slice(x, y) for x, y in zip(l - o, h - o))], dtype=np.float32
        )
    return a


def load_local(p, binary=False):
    j = read(p)
    a = np.asanyarray(j.dataobj)
    if not same(j, ref) or not np.isfinite(a).all() or (binary and not np.all(np.isin(a, [0, 1]))):
        raise ValueError(f"Bad local image {p}")
    return a.astype(bool) if binary else a


# Expand the rectangular bounds in voxel indices on the common N10 lattice.
# Full Ye25 was explicitly preserved by clip_ye25_to_box.sh, before its LC trimming.
y0p = atl / "Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz"
y0 = read(y0p)
y25p = prev / "LC_Ye25_full.nii.gz"
y25 = read(y25p)
sl = lambda l, h: tuple(slice(int(x), int(y)) for x, y in zip(l, h))


def extents(a):
    if a.ndim != 3 or not np.all(np.isin(a, [0, 1])) or not a.any():
        raise ValueError("Expected nonempty binary 3D mask")
    axes = [np.flatnonzero(np.any(a, axis=tuple(j for j in range(3) if j != i))) for i in range(3)]
    return np.array([v[0] for v in axes]), np.array([v[-1] + 1 for v in axes])


oldlo, oldhi = extents(oldbox)
oldo = offset(oldref, y0)
oldlo += oldo
oldhi += oldo
if int(oldbox.sum()) != int(np.prod(oldhi - oldlo)):
    raise ValueError("Original box is not rectangular")
y0data = np.asanyarray(y0.dataobj)
y0lo, y0hi = extents(y0data)
n0 = int(y0data.sum())
del y0data
y25data = np.asanyarray(y25.dataobj)
y25lo, y25hi = extents(y25data)
n25 = int(y25data.sum())
del y25data
y25o = offset(y25, y0)
y25lo += y25o
y25hi += y25o
margin = np.ceil(0.5 / spacing - 1e-6).astype(int)
start = np.minimum(oldlo, np.minimum(y0lo, y25lo) - margin)
stop = np.maximum(oldhi, np.maximum(y0hi, y25hi) + margin)
if np.any(start < 0) or np.any(stop > np.array(y0.shape)) or np.prod(stop - start) > 10_000_000:
    raise ValueError("Expanded box outside N10 or unexpectedly large; inspect atlas geometry")
aff = y0.affine.copy()
aff[:3, 3] = nib.affines.apply_affine(y0.affine, start)
ref = nib.Nifti1Image(np.zeros(tuple(stop - start), np.uint8), aff, oldref.header.copy())
box = np.ones(ref.shape, bool)
original_box = extract(oldref, ref) > 0
lc = extract(y25, ref) > 0
ye0 = extract(y0, ref) > 0
if lc.sum() != n25 or ye0.sum() != n0 or np.any(lc & ~ye0):
    raise ValueError("Full Ye coverage/nesting check failed")
if original_box.sum() != oldbox.sum():
    raise ValueError("Original box not preserved")


def world_bounds(lo, hi):
    corners = nib.affines.apply_affine(y0.affine, np.array([lo, hi - 1]))
    return np.stack([corners.min(0), corners.max(0)], axis=1).tolist()


print("Previous bounds (voxel centres, mm):", world_bounds(oldlo, oldhi))
print("Expanded bounds (voxel centres, mm):", world_bounds(start, stop))
print(
    f"Full Ye0: {n0} voxels; full Ye25: {n25} voxels; Ye25 restored vs old crop: {int((lc & ~original_box).sum())}"
)
if mode == "prepare":
    files = sorted(raw.glob("*_rfcm-class.nii.gz")) + sorted(raw.glob("*_rfcm-class.nii"))
    if len(files) != 1:
        raise ValueError(f"Expected exactly one broad RAW qMRI K4 classification: {files}")
    cp = files[0]
    j = read(cp)
    cl = extract(j, ref)
    if not np.all(np.isin(cl, [0, 1, 2, 3, 4])):
        raise ValueError("Unexpected class IDs")
    cl = cl.astype(np.uint8)
    cl[~box] = 0
    support = cl > 0
    # Original Ye0 distance calculated with a halo to avoid truncation bias.
    y0p = atl / "Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz"
    y0 = read(y0p)
    o = offset(ref, y0)
    stop = o + np.array(ref.shape)
    pad = np.ceil(4 / spacing).astype(int) + 2
    if np.any(o < 0) or np.any(stop > y0.shape):
        raise ValueError("Box outside Ye N10 grid")
    l = np.maximum(o - pad, 0)
    h = np.minimum(stop + pad, y0.shape)
    a = np.asanyarray(y0.dataobj[tuple(slice(x, y) for x, y in zip(l, h))])
    if not np.all(np.isin(a, [0, 1])) or not a.any():
        raise ValueError("Invalid local Ye0")
    d = distance_transform_edt(a == 0, sampling=spacing)[
        tuple(slice(x, y) for x, y in zip(o - l, stop - l))
    ]
    local = box & (d <= 4 + 1e-6) & support
    guard = d <= 0.5 + 1e-6
    print(
        f"Ye25 outside broad FCM support: {int((lc & ~support).sum())}/{n25}; no labels extrapolated."
    )
    print(f"New local classified voxels outside old box: {int((local & ~original_box).sum())}")
    if np.any(lc & ~guard):
        raise ValueError("Ye25 not nested in Ye0 guard")
    four = atl / "Allen/registered_AHEAD/Allen_fourth_ventricle_N10.nii.gz"
    if not four.is_file():
        four = atl / "Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz"
        print("WARNING: using box-clipped Allen 4V QC atlas; coverage may be limited.")
    av = extract(read(four), ref) > 0
    sources = [cp, y0p, y25p, four, prev / "FCM_Bounding_Box.nii.gz"]
    mem = {}
    for k in range(1, 5):
        p = cp.with_name(cp.name.replace("-class.nii", f"-mem{k}.nii"))
        m = read(p)
        if not same(m, j):
            raise ValueError("Membership grid mismatch")
        a = extract(m, ref)
        a[~box] = 0
        if not np.isfinite(a).all() or np.any(a < -1e-5) or np.any(a > 1 + 1e-5):
            raise ValueError(f"Invalid memberships {k}")
        mem[k] = np.clip(a, 0, 1)
        sources.append(p)
    if not support.any() or np.max(np.abs(sum(mem.values())[support] - 1)) > 1e-4:
        raise ValueError("Bad membership sums in local classification")
    q = {}
    for c, f in [("R1", "R1map"), ("R2star", "R2starmap"), ("MTsat", "MTsat"), ("PD", "PDmap")]:
        p = base / f"MPM/{f}/N10/{f}_N10_mean.nii.gz"
        q[c] = extract(read(p), ref)
        sources.append(p)
    rows = []
    for k in range(1, 5):
        a = (cl == k) & local
        n = int(a.sum())
        row = dict(
            class_id=k,
            local_voxels=n,
            Ye25_overlap=int(((cl == k) & lc).sum()),
            Allen4V_overlap=int((a & av).sum()),
            Allen4V_percent=round(100 * (a & av).sum() / n, 2) if n else None,
        )
        for c, x in q.items():
            v = x[a & np.isfinite(x)]
            row[c + "_raw_median"] = float(np.median(v)) if v.size else None
        rows.append(row)
        print(row)
    hashes = {str(p): sha(p) for p in sources}

    def write(stage):
        for name, a in {
            "FCM_K4_box": cl,
            "FCM_K4_local": np.where(local, cl, 0),
            "Bounding_Box": box,
            "Original_Bounding_Box": original_box,
            "Local_zone": local,
            "LC_Ye25": lc,
            "LC_guard": guard,
            "Allen_4V": av,
        }.items():
            save(stage / (name + ".nii.gz"), a, ref)
        save(stage / "Distance_to_Ye0_mm.nii.gz", d, ref, np.float32)
        for k in range(1, 5):
            save(stage / f"Class{k}.nii.gz", (cl == k) & local, ref)
            save(stage / f"Mem{k}.nii.gz", mem[k], ref, np.float32)
        csvwrite(stage / "class_summary.csv", rows)
        js(
            stage / "manifest.json",
            dict(
                source_classification=str(cp),
                channels=["R1", "R2star", "MTsat", "PD"],
                branch="raw (no N4)",
                source_sha256=hashes,
                local_radius_mm=4,
                guard_mm=0.5,
                box_source=str(prev / "FCM_Bounding_Box.nii.gz"),
                LC_source=str(y25p),
                box_margin_mm=0.5,
                old_bounds_mm=world_bounds(oldlo, oldhi),
                expanded_bounds_mm=world_bounds(start, stop),
                Ye0_voxels=n0,
                Ye25_voxels=n25,
                Ye25_outside_FCM=int((lc & ~support).sum()),
                Ye25_restored=int((lc & ~original_box).sum()),
                classification="Existing broad labels copied exactly; no refit",
                box_voxels=int(box.sum()),
                classified_in_box=int(support.sum()),
                local_classified=int(local.sum()),
            ),
        )

    publish(P, write)
else:
    ids = list(map(int, sys.argv[6:]))
    assert len(ids) == 3 and len(set(ids)) == 3 and all(i in range(1, 5) for i in ids), (
        "Supply distinct verified class IDs 1–4"
    )
    meta = json.loads((P / "manifest.json").read_text())
    cl = load_local(P / "FCM_K4_box.nii.gz")
    local = load_local(P / "Local_zone.nii.gz", True)
    guard = load_local(P / "LC_guard.nii.gz", True)
    av = load_local(P / "Allen_4V.nii.gz", True)
    d = load_local(P / "Distance_to_Ye0_mm.nii.gz")
    if not np.array_equal(lc, load_local(P / "LC_Ye25.nii.gz", True)):
        raise ValueError("LC changed since preparation")
    gm0 = (cl == ids[0]) & local & ~lc
    cc, _ = label(gm0, structure=generate_binary_structure(3, 1))
    keep = np.unique(cc[gm0 & (d <= 2 + 1e-6)])
    gm = gm0 & np.isin(cc, keep[keep > 0])
    hard = {
        "LC_Ye25": lc,
        "GM": gm,
        "WM": (cl == ids[1]) & local & ~guard & ~lc,
        "CSF": (cl == ids[2]) & local & ~guard & ~lc,
    }
    mapping = dict(zip(("GM", "WM", "CSF"), ids))
    primary = {
        k: a if k == "LC_Ye25" else a & (load_local(P / f"Mem{mapping[k]}.nii.gz") >= 0.7)
        for k, a in hard.items()
    }
    rows = []
    for tag, masks in [("hard", hard), ("primary", primary)]:
        if np.any(np.stack(list(masks.values())).sum(0) > 1):
            raise ValueError("Overlapping tissues")
        for k, a in masks.items():
            n = int(a.sum())
            if not n:
                raise ValueError(f"Empty {tag}/{k}; inspect class assignment")
            row = dict(
                set=tag, mask=k, voxels=n, volume_mm3=n * vol, Allen4V_overlap=int((a & av).sum())
            )
            rows.append(row)
            print(row)

    def write(stage):
        save(stage / "GM_removed.nii.gz", gm0 & ~gm, ref)
        (stage / "tissues.lut").write_text(
            "0 0 0 0 Background\n1 1 0 0 LC\n2 0.15 0.70 0.30 GM\n3 0.75 0.15 0.85 WM\n4 0.60 0.90 0.15 CSF\n"
        )
        for tag, masks in [("hard", hard), ("primary", primary)]:
            dest = stage / tag
            dest.mkdir()
            lab = np.zeros(ref.shape, np.uint8)
            for i, (k, a) in enumerate(masks.items(), 1):
                save(dest / (k + ".nii.gz"), a, ref)
                lab[a] = i
            save(dest / "Combined_Tissue_Labels.nii.gz", lab, ref)
        csvwrite(stage / "mask_counts.csv", rows)
        js(
            stage / "manifest.json",
            dict(
                source=meta,
                prepared_manifest_sha256=sha(P / "manifest.json"),
                class_mapping=mapping,
                LC_definition="Full original Ye25 (clip_ye25_to_box.sh preserved full mask); expanded box encloses Ye0 and Ye25 plus 0.5 mm",
                GM_definition="Hard class minus Ye25; 6-connected components within 2 mm of Ye0; 4 mm outer radius and box",
                WM_CSF_definition="Hard class within 4 mm radius and box, excluding Ye0 + 0.5 mm guard",
                primary_membership=0.7,
                counts=rows,
                note="Candidate tissue classes, not independently validated; qMRI comparisons selection-dependent",
            ),
        )

    publish(out / "masks", write)
PY
