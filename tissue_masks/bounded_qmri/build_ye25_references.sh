#!/usr/bin/env bash
# Test the Ye 25 percent LC definition against bounded GM.
#
# Remove Ye25 from GM and retain the separate guard for WM and CSF. Inspect the source class
# IDs before using the build action.
#
# Example from the project root
#     bash tissue_masks/bounded_qmri/build_ye25_references.sh diagnostics
#
# Source in the original export
#     77_LC-Intensity-Reference-Masks-GM-Ye25.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Standalone reference mask construction, using ONLY the new bounded qMRI K4 run.
set -euo pipefail
ROOT=$LC_DISPLAY_ROOT
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
EXP="$BASE/tissue_segmentation/clustering/FCM_Bounded_qMRI_K4"
OUT=${LC_REFERENCE_OUT:-$BASE/tissue_segmentation/tissue_characterization/FCM_Bounded_qMRI_K4/masks_intensity_reference_GM_Ye25}
CONTAINER=$NIGHRES_CONTAINER
MODE=${1:-help}
[[ $# == 0 ]] || shift
die() {
  echo "ERROR: $*" >&2; exit 1
}
need() { [[ -s "$1" ]] || die "Missing: $1"; }
case "$MODE" in
  help | -h | --help)
    cat <<'EOF'
Usage:
  build_ye25_references.sh build [GM_ID WM_ID CSF_ID]
  build_ye25_references.sh diagnostics
  build_ye25_references.sh view [primary|hard] [MTw|R1|R2star|MTsat|PD|LCslab_MTon|LCslab_MToff]
  build_ye25_references.sh qc
Default: original candidate IDs GM=2, WM=4, CSF=1, as in build_intensity_references.sh.
Requires independent anatomical QC before using results as tissue references.
Primary: full Ye prob25 LC; original GM class 2, membership >=0.7,
within 4 mm of Ye prob0; subtract only Ye prob25 from GM (no LC guard).
WM and CSF retain the original Ye prob0 + 0.5 mm exclusion.
GM components must reach within 2 mm; hard masks omit membership cutoff.
LC_REFERENCE_OUT may specify a new output directory; no overwriting.
LC_REF_RADIUS_MM (default 4), LC_REF_GUARD_MM (0.5), LC_REF_MEMBERSHIP (0.7).
No dependency on scripts 73 or 74. No clustering, intensity extraction, or deletion.
EOF
    exit 0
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
    mask "$V/LC_Ye25.nii.gz" 'LC only | entire Ye25' 1 0 0
    add "$V/Combined_Tissue_Labels.nii.gz" -ot label -l "$OUT/tissues.lut" -a 80 -n "Four tissue masks | $v"
    if [[ -s "$ATL/0_Display/full/Ye_combined.nii.gz" && -s "$ATL/0_Display/common_brainstem.lut" ]]; then add "$ATL/0_Display/full/Ye_combined.nii.gz" -ot label -l "$ATL/0_Display/common_brainstem.lut" -a 100 -n 'Ye | original probability bands' -d; fi
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  build) [[ $# == 0 || $# == 3 ]] || die 'build [GM_ID WM_ID CSF_ID]' ;;
  diagnostics) [[ $# == 0 ]] || die 'diagnostics takes no arguments' ;;
  *) die 'Use help' ;;
esac
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside container.'
need "$CONTAINER"
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else die 'Missing container runtime'; fi
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$EXP" "$OUT" "$MODE" "${LC_REF_RADIUS_MM:-4}" "${LC_REF_GUARD_MM:-0.5}" "${LC_REF_MEMBERSHIP:-0.7}" "$@" <<'PY'
import sys, json, csv, hashlib, tempfile, shutil
from pathlib import Path
import numpy as np
import nibabel as nib
from nibabel.processing import resample_from_to
from scipy.ndimage import distance_transform_edt, label, generate_binary_structure

root, exp, out = map(Path, sys.argv[1:4])
mode = sys.argv[4]
radius, guard_mm, thr = map(float, sys.argv[5:8])
cli = sys.argv[8:]
if not np.isfinite([radius, guard_mm, thr]).all() or not 0 <= guard_mm < radius or not 0 < thr <= 1:
    raise ValueError("Invalid distance/membership settings")
base = root / "group_averages"
atl = root / "atlases"


def read(p):
    return nib.load(str(p))


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def same(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, atol=1e-3, rtol=0)


def binary(p, ref):
    im = read(p)
    a = np.asanyarray(im.dataobj)
    if not same(im, ref) or not np.all(np.isin(a, [0, 1])):
        raise ValueError(f"Invalid binary/grid: {p}")
    return a == 1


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


def write_json(p, d):
    p.write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")


def write_csv(p, rows):
    with p.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


manifest = exp / "manifest.json"
meta = json.loads(manifest.read_text())
channels = ["R1", "R2star", "MTsat", "PD"]
if meta.get("channels") != channels or set(meta.get("experiments", {})) != {"4"}:
    raise ValueError("Not the new bounded qMRI-only K4 run")
cp = exp / "4_groups/N10_Bounded_N4_qMRI_K4_fcm_rfcm-class.nii.gz"
im = read(cp)
cl = np.asanyarray(im.dataobj)
if cl.ndim != 3 or not np.all(np.isin(cl, [0, 1, 2, 3, 4])):
    raise ValueError("Invalid class labels")
support = binary(exp / "effective_mask.nii.gz", im)
if not np.array_equal(cl > 0, support):
    raise ValueError("Classification support mismatch")
mem = {}
paths = {}
source_hashes = {
    str(manifest): sha(manifest),
    str(cp): sha(cp),
    str(exp / "effective_mask.nii.gz"): sha(exp / "effective_mask.nii.gz"),
}
for k in range(1, 5):
    p = cp.with_name(cp.name.replace("-class.nii.gz", f"-mem{k}.nii.gz"))
    m = read(p)
    a = np.asarray(m.dataobj, dtype=np.float64)
    if not same(m, im) or not np.isfinite(a).all() or np.any(a < -1e-5) or np.any(a > 1 + 1e-5):
        raise ValueError(f"Invalid membership {k}")
    mem[k] = np.clip(a, 0, 1)
    paths[k] = str(p)
    source_hashes[str(p)] = sha(p)
stack = np.stack(list(mem.values()))
if np.max(np.abs(stack.sum(axis=0)[support] - 1)) > 1e-4 or np.any(stack[:, ~support] > 1e-5):
    raise ValueError("Invalid membership sums/support")
if np.any(
    (
        stack.max(axis=0)
        - np.take_along_axis(stack, np.maximum(cl.astype(int) - 1, 0)[None], axis=0)[0]
    )[support]
    > 1e-4
):
    raise ValueError("Hard labels inconsistent with membership")
ref = read(base / "SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz")
shape = np.array(ref.shape)
spacing = nib.affines.voxel_sizes(im.affine)
if (
    len(ref.shape) != 3
    or not np.allclose(spacing, 0.5, atol=1e-3, rtol=0)
    or not np.allclose(ref.affine[:3, :3], np.diag(np.diag(ref.affine[:3, :3])), atol=1e-5)
):
    raise ValueError("Expected axis-aligned N10 0.5 mm grid")


def origin(j):
    f = nib.affines.apply_affine(np.linalg.inv(ref.affine), j.affine[:3, 3])
    o = np.rint(f).astype(int)
    a = ref.affine.copy()
    a[:3, 3] = nib.affines.apply_affine(ref.affine, o)
    if (
        len(j.shape) != 3
        or not np.allclose(f, o, rtol=0, atol=1e-3)
        or not np.allclose(a, j.affine, rtol=0, atol=1e-3)
        or np.any(o < 0)
        or np.any(o + np.array(j.shape) > shape)
    ):
        raise ValueError("Image not an exact N10 subgrid")
    return o


start = origin(im)
stop = start + np.array(im.shape)
sl = lambda a, b: tuple(slice(int(x), int(y)) for x, y in zip(a, b))
cut = sl(start, stop)
# Preserve the complete Ye25 atlas, independent of FCM tissue classification.
y0p = atl / "Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz"
y25p = atl / "Ye/raw/LCTMP_n53_5SD_prob25.nii.gz"
y0 = binary(y0p, ref)
y25im = read(y25p)
y25data = np.asanyarray(resample_from_to(y25im, (ref.shape, ref.affine), order=0, cval=0).dataobj)
if not np.isfinite(y25data).all():
    raise ValueError("Nonfinite Ye25")
y25 = y25data > 0
del y25data
if not y25.any() or np.any(y25 & ~y0):
    raise ValueError("Ye25 empty/not nested in Ye0; check alignment")
total25 = int(y25.sum())
original_start = start.copy()
original_stop = stop.copy()
# Expand only the output grid if necessary to retain the entire atlas.
if int(y25[cut].sum()) != total25:
    coords = np.array(np.nonzero(y25))
    start = np.minimum(start, coords.min(axis=1))
    stop = np.maximum(stop, coords.max(axis=1) + 1)
    if np.prod(stop - start) > 10_000_000:
        raise ValueError("Ye25 far from FCM box; inspect atlas alignment")
    offsets = original_start - start
    target = sl(offsets, offsets + np.array(cl.shape))
    newshape = tuple(stop - start)

    def expand(a):
        x = np.zeros(newshape, a.dtype)
        x[target] = a
        return x

    cl = expand(cl)
    support = expand(support)
    mem = {k: expand(a) for k, a in mem.items()}
    affine = ref.affine.copy()
    affine[:3, 3] = nib.affines.apply_affine(ref.affine, start)
    im = nib.Nifti1Image(np.zeros(newshape, np.uint8), affine, ref.header.copy())
    cut = sl(start, stop)
    print(
        "WARNING: extended saved mask grid to preserve full Ye25; no new FCM reference voxels added."
    )
lc = y25[cut].copy()
del y25
if lc.sum() != total25:
    raise ValueError("Incomplete LC atlas")
pad = np.ceil(radius / spacing).astype(int) + 2
lo = np.maximum(start - pad, 0)
hi = np.minimum(stop + pad, shape)
local_y0 = y0[sl(lo, hi)]
d = distance_transform_edt(~local_y0, sampling=spacing)[sl(start - lo, stop - lo)].copy()
del y0, local_y0
excl = d <= guard_mm + 1e-6
zone = (~excl) & (d <= radius + 1e-6) & support
if np.any(lc & ~excl):
    raise ValueError("LC exclusion failed")
for p in (y0p, y25p):
    source_hashes[str(p)] = sha(p)
# Anatomical cross-check, not an absolute registration ground truth.
four = atl / "Allen/registered_AHEAD/Allen_fourth_ventricle_N10.nii.gz"
if not four.is_file():
    four = atl / "Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz"
a4 = read(four)
o = origin(a4)
l = np.maximum(start, o)
h = np.minimum(stop, o + np.array(a4.shape))
av = np.zeros(im.shape, bool)
if np.all(h > l):
    av[sl(l - start, h - start)] = np.asanyarray(a4.dataobj[sl(l - o, h - o)]) > 0
if not av.any():
    raise ValueError("Allen 4V does not intersect crop; inspect registration")
source_hashes[str(four)] = sha(four)
q = {}
for c, f in [("R1", "R1map"), ("R2star", "R2starmap"), ("MTsat", "MTsat"), ("PD", "PDmap")]:
    p = base / f"MPM/{f}/N10/{f}_N10_mean.nii.gz"
    j = read(p)
    if not same(j, ref):
        raise ValueError(f"Raw qMRI grid mismatch {p}")
    q[c] = np.asarray(j.dataobj[cut], dtype=np.float64)
cent = meta["experiments"]["4"]["membership_weighted_normalized_means"]
rows = []
for k in range(1, 5):
    m = (cl == k) & zone
    n = int(m.sum())
    row = {
        "class_id": k,
        "voxels_in_FCM": int((cl == k).sum()),
        "local_voxels": n,
        "local_membership_pass": int((m & (mem[k] >= thr)).sum()),
        "Ye25_overlap": int((lc & (cl == k)).sum()),
        "Allen4V_overlap": int((m & av).sum()),
        "Allen4V_fraction": float((m & av).sum() / n) if n else None,
    }
    for c, a in q.items():
        x = a[m & np.isfinite(a)]
        row[c + "_raw_median"] = float(np.median(x)) if x.size else None
        row[c + "_normalized_centroid"] = cent[str(k)][c]
    rows.append(row)
print(
    "Local class diagnostics using original Ye0 guard shell (candidate tissue classes, not histology):"
)
for row in rows:
    print(json.dumps(row, allow_nan=False))
# A deliberately conservative heuristic: require R1, MTsat and inverse PD
# to agree on the ordering. R2* is not a monotone tissue discriminator.
orders = [
    sorted(range(1, 5), key=lambda k: float(cent[str(k)][c]), reverse=(c == "PD"))
    for c in ("R1", "MTsat", "PD")
]
auto = None
if orders[0] == orders[1] == orders[2]:
    order = orders[0]
    csf, gm, _, wm = order
    if rows[csf - 1]["Allen4V_overlap"] > 0 and rows[csf - 1]["Allen4V_overlap"] == max(
        r["Allen4V_overlap"] for r in rows
    ):
        auto = [gm, wm, csf]
print("R1 / MTsat / descending PD centroid orders:", orders)
print("Tentative automatic GM WM CSF IDs:", auto, "(verify visually)")
if mode == "diagnostics":
    sys.exit(0)
if cli:
    ids = list(map(int, cli))
    assignment = "Explicit user-supplied candidate IDs; anatomical QC required"
else:
    ids = [2, 4, 1]
    assignment = "Original build_intensity_references.sh class assignments retained by user request; requires visual QC"
if len(ids) != 3 or len(set(ids)) != 3 or not all(i in range(1, 5) for i in ids):
    raise ValueError("Three distinct class IDs 1–4 required")
if out.exists() or out.is_symlink():
    raise FileExistsError(f"{out} already exists; choose new LC_REFERENCE_OUT")
mapping = dict(zip(("GM", "WM", "CSF"), ids))
print("Selected candidate IDs:", mapping)
gm_full = cl == ids[0]
# Keep the original FCM box, 4 mm distance limit and 6-connected component rule.
# Only the inner GM exclusion changes: no Ye0 exclusion or 0.5 mm guard.
gm_zone = (~lc) & (d <= radius + 1e-6) & support
gm_local = gm_full & gm_zone
# Reconstruct the original hard GM for a direct, same-grid comparison.
old_local = gm_full & zone
old_cc, _ = label(old_local, structure=generate_binary_structure(3, 1))
old_seed = d <= min(radius, max(2.0, guard_mm + 0.5)) + 1e-6
old_ids = np.unique(old_cc[old_seed & old_local])
old_gm = old_local & np.isin(old_cc, old_ids[old_ids > 0])
# Keep components in the local shell that reach the immediate LC neighborhood.
cc, n = label(gm_local, structure=generate_binary_structure(3, 1))
near = d <= min(radius, max(2.0, guard_mm + 0.5)) + 1e-6
keep_ids = np.unique(cc[near & gm_local])
gm = gm_local & np.isin(cc, keep_ids[keep_ids > 0])
if not gm.any():
    raise ValueError("No GM reaches the LC neighborhood; inspect mapping")
if np.any(old_gm & ~gm):
    raise RuntimeError("Relaxing GM exclusion unexpectedly removed original GM voxels")
print(
    "GM hard voxels: original",
    int(old_gm.sum()),
    "new",
    int(gm.sum()),
    "added",
    int((gm & ~old_gm).sum()),
)
hard = {"LC_Ye25": lc, "GM": gm, "WM": (cl == ids[1]) & zone, "CSF": (cl == ids[2]) & zone}
primary = {k: (a if k == "LC_Ye25" else a & (mem[mapping[k]] >= thr)) for k, a in hard.items()}
# Verify the original LC/WM/CSF masks are unchanged if build_intensity_references.sh outputs exist.
baseline = out.parent / "masks_intensity_reference"
if (
    baseline.is_dir()
    and baseline.resolve() != out.resolve()
    and ids == [2, 4, 1]
    and (radius, guard_mm, thr) == (4.0, 0.5, 0.7)
):
    for tag, masks in [("primary", primary), ("hard", hard)]:
        for k in ("LC_Ye25", "WM", "CSF"):
            p = baseline / tag / (k + ".nii.gz")
            if not np.array_equal(binary(p, im), masks[k]):
                raise RuntimeError(f"Original {tag}/{k} differs; refusing to publish")
        original = old_gm if tag == "hard" else old_gm & (mem[ids[0]] >= thr)
        if not np.array_equal(binary(baseline / tag / "GM.nii.gz", im), original):
            raise RuntimeError(
                f"Original {tag}/GM differs from reconstructed baseline; refusing to publish"
            )
    print("PASS: original masks reproduced; LC, WM and CSF unchanged in both sets.")
else:
    print(
        "NOTE: original on-disk mask comparison skipped (baseline missing or nondefault settings)."
    )
counts = []
vol = float(abs(np.linalg.det(im.affine[:3, :3])))
for tag, masks in [("primary", primary), ("hard", hard)]:
    if np.any(np.stack(list(masks.values())).sum(axis=0) > 1):
        raise RuntimeError("Masks overlap")
    for k, a in masks.items():
        if not a.any():
            raise ValueError(
                f"Empty {tag}/{k}; inspect classes and choose a new radius or membership cutoff explicitly"
            )
        counts.append(
            {
                "set": tag,
                "mask": k,
                "voxels": int(a.sum()),
                "volume_mm3": float(a.sum() * vol),
                "Allen4V_overlap_voxels": int((a & av).sum()),
            }
        )
        if a.sum() < 20:
            print(f"WARNING: small mask {tag}/{k}: {a.sum()} voxels")
    if not np.any(masks["CSF"] & av):
        print(f"WARNING: {tag} CSF has no Allen 4V overlap; inspect before use")
out.parent.mkdir(parents=True, exist_ok=True)
lock = out.parent / ("." + out.name + ".lock")
lock.mkdir()
stage = None
try:
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage = Path(tempfile.mkdtemp(prefix="." + out.name + ".", dir=out.parent))
    for name, a in {
        "FCM_K4": cl,
        "Allen_4V": av,
        "LC_exclusion": excl,
        "Local_reference_zone": zone,
        "GM_reference_zone": gm_zone,
        "GM_added_vs_original": gm & ~old_gm,
        "GM_removed": gm_full & ~lc & ~gm,
        "LC_Ye25_intersect_GM": lc & gm_full,
        "LC_Ye25_nonGM": lc & ~gm_full,
        "Unassigned_FCM_class": (cl == next(k for k in range(1, 5) if k not in ids)) & zone,
    }.items():
        save(stage / (name + ".nii.gz"), a, im)
    # Color actual assigned IDs; never infer ID from earlier random LUT.
    colors = {"GM": "0.15 0.70 0.30", "WM": "0.75 0.15 0.85", "CSF": "0.60 0.90 0.15"}
    lut = ["0 0 0 0 Background"]
    for k in range(1, 5):
        t = next((t for t, i in mapping.items() if i == k), "Unassigned")
        lut.append(f"{k} {colors.get(t, '0.55 0.55 0.55')} Class_{k}_{t}")
    (stage / "fcm_classes.lut").write_text("\n".join(lut) + "\n")
    (stage / "tissues.lut").write_text(
        "0 0 0 0 Background\n1 1 0 0 LC_Ye25\n2 0.15 0.70 0.30 GM\n3 0.75 0.15 0.85 WM\n4 0.60 0.90 0.15 CSF\n"
    )
    for tag, masks in [("primary", primary), ("hard", hard)]:
        dest = stage / tag
        dest.mkdir()
        lab = np.zeros(cl.shape, np.uint8)
        for i, (k, a) in enumerate(masks.items(), 1):
            save(dest / (k + ".nii.gz"), a, im)
            lab[a] = i
        save(dest / "Combined_Tissue_Labels.nii.gz", lab, im)
        save(dest / "CSF_Allen4V_overlap.nii.gz", masks["CSF"] & av, im)
    write_csv(stage / "class_summary.csv", rows)
    write_csv(stage / "mask_counts.csv", counts)
    write_json(
        stage / "manifest.json",
        {
            "source_classification": str(cp),
            "source_run_manifest": str(manifest),
            "source_memberships": paths,
            "source_sha256": source_hashes,
            "class_mapping": mapping,
            "assignment_basis": assignment,
            "Ye25_source": str(y25p),
            "Ye0_source": str(y0p),
            "Ye_alignment": "Header-only nearest-neighbor resampling into N10; anatomical alignment must be visually checked",
            "Allen_4V": str(four),
            "LC_definition": "Full distributed Ye prob25, independent of FCM; no clipping or GM intersection",
            "reference_guard_mm": guard_mm,
            "GM_exclusion": "Ye25 only; no Ye0 or guard exclusion; original 4 mm radius measured from Ye0 retained",
            "WM_CSF_exclusion": "Original Ye0 plus guard retained",
            "GM_original_hard_voxels": int(old_gm.sum()),
            "GM_added_hard_voxels": int((gm & ~old_gm).sum()),
            "GM_original_primary_voxels": int((old_gm & (mem[ids[0]] >= thr)).sum()),
            "GM_added_primary_voxels": int((gm & ~old_gm & (mem[ids[0]] >= thr)).sum()),
            "reference_outer_distance_mm": radius,
            "GM_connectivity": 6,
            "GM_component_seed_mm": min(radius, max(2.0, guard_mm + 0.5)),
            "primary_min_membership": thr,
            "hard_sensitivity": "Same revised spatial rules, without membership threshold",
            "LC25_voxels": total25,
            "LC25_in_FCM_support": int((lc & support).sum()),
            "LC25_intersect_original_GM": int((lc & gm_full).sum()),
            "LC25_nonGM": int((lc & ~gm_full).sum()),
            "voxel_volume_mm3": vol,
            "crop_start": start.tolist(),
            "crop_stop": stop.tolist(),
            "original_FCM_crop_start": original_start.tolist(),
            "original_FCM_crop_stop": original_stop.tolist(),
            "mask_counts": counts,
            "note": "FCM assignments and membership thresholds are operational candidate tissue definitions, not independently validated histology. qMRI comparisons of FCM-defined tissues are partly selection-dependent.",
        },
    )
    for p, h in source_hashes.items():
        if sha(p) != h:
            raise RuntimeError(f"Source changed: {p}")
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage.rename(out)
    print("Saved:", out)
    for row in counts:
        print(row)
finally:
    if stage is not None and stage.exists():
        shutil.rmtree(stage)
    lock.rmdir()
PY
