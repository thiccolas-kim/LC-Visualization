#!/usr/bin/env bash
# Fit four N4 qMRI classes inside a bounded region.
#
# Plan shows the earlier output relocation. Organize moves results and creates compatibility
# links. Check validates the six world-space bounds before run.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example from the project root
#     bash tissue_masks/bounded_qmri/fit_bounded_classes.sh plan
#
# Source in the original export
#     72_FCM-Bounded-N4-qMRI-K4-fixed.sh
#     72_FCM-Bounded-N4-qMRI-K4.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Refit N4 qMRI K4 in the bounded anatomical ROI; zero-padded computational grid.
# Fixed: preserve diagnostic staging on failure and validate memberships before publishing.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"
MODE="${1:-run}"
die() {
  echo "ERROR: $*" >&2; exit 1
}

SEG="$ROOT/group_averages/tissue_segmentation"
OUT="$SEG/clustering/FCM_Bounded_qMRI_K4"
case "$MODE" in
  -h | --help | help)
    echo "Usage: $0 [plan|organize|check|run|qc|view|inputs|memberships] [six bounds for check/run; background for view modes]"; exit 0
    ;;
  qc)
    cat "$OUT/manifest.json"; exit 0
    ;;
  plan | organize)
    [[ $# -eq 1 ]] || die 'No extra arguments for organization.'
    python3 -u - "$SEG" "$MODE" <<'ORG'
import sys, os, json
from pathlib import Path
from datetime import datetime, timezone

seg = Path(sys.argv[1])
mode = sys.argv[2]
if not seg.is_dir() or seg.is_symlink():
    raise RuntimeError("Invalid segmentation root")
for p in (seg / "clustering", seg / "tissue_characterization", seg / "archive"):
    if p.is_symlink() or (p.exists() and not p.is_dir()):
        raise RuntimeError(f"Invalid directory: {p}")
stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
moves = [
    (seg / n, seg / "clustering" / n)
    for n in ("FCM_Final_LC_Mask_All9", "FCM_Final_LC_Mask_MTw_Slabs")
]
old = seg / "LC_Tissue_Characterization"
if old.is_dir() and not old.is_symlink():
    moves.append((old, seg / "archive" / f"{stamp}_superseded_LC_Tissue_Characterization"))
items = []
for src, dst in moves:
    if src.is_symlink():
        if src.resolve() != dst.resolve() or not dst.is_dir():
            raise RuntimeError(f"Unexpected compatibility link: {src}")
        continue
    if not src.exists():
        if dst.is_dir():
            print("Already organized:", dst)
        print("Absent, skipping:", src)
        continue
    if not src.is_dir() or dst.exists() or dst.is_symlink():
        raise RuntimeError(f"Unexpected source/destination: {src} -> {dst}")
    items.append((src, dst))
locks = []
for p in seg.iterdir():
    if p.name.endswith(".lock"):
        locks.append(p)
for src, _ in items:
    locks.extend(p for p in src.rglob("*.lock") if not p.is_symlink())
if locks:
    raise RuntimeError(f"Possible active experiment locks: {locks}")
for src, dst in items:
    print(f"MOVE {src} -> {dst}\nLINK {src} -> {os.path.relpath(dst, seg)}")
print("Keep final_mask and all existing archives unchanged. No deletion or data duplication.")
if mode == "plan":
    sys.exit(0)
lock = seg / ".organize_tissue_segmentation.lock"
lock.mkdir()
moved = []
try:
    for sub in ("clustering", "tissue_characterization", "archive"):
        (seg / sub).mkdir(exist_ok=True)
    for src, dst in items:
        if dst.exists() or dst.is_symlink() or src.is_symlink():
            raise RuntimeError("Paths changed; stop")
        src.rename(dst)
        moved.append((src, dst))
        src.symlink_to(os.path.relpath(dst, seg), target_is_directory=True)
    if moved:
        p = seg / "archive" / f"{stamp}_organization.json"
        with p.open("x") as f:
            json.dump(
                {"moves": {str(a): str(b) for a, b in moved}, "legacy_links": True}, f, indent=2
            )
except BaseException:
    for src, dst in reversed(moved):
        if src.is_symlink() and src.resolve() == dst.resolve():
            src.unlink()
        if not src.exists() and not src.is_symlink():
            dst.rename(src)
        else:
            print("Manual rollback required:", dst, src, file=sys.stderr)
    raise
finally:
    lock.rmdir()
ORG
    exit 0
    ;;
  view | inputs | memberships)
    [[ $# -le 2 ]] || die 'Provide at most one background.'
    bg="${2:-MTw}"
    BASE="$ROOT/group_averages"
    ATL="$ROOT/atlases"
    args=(-s default -hc -izv -wl 4.086349 -38.37062 -24.5 -xz 1800 -yz 1800 -zz 1800)
    add() {
      local p="$1"; shift
      [[ -s "$p" ]] || die "Missing $p"
      args+=("$p" "$@")
    }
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
      LCslab_MTon)
        p="$BASE/LCslab/N10/LCslab_mt-on_N10_mean.nii.gz"
        dr=()
        ;;
      LCslab_MToff)
        p="$BASE/LCslab/N10/LCslab_mt-off_N10_mean.nii.gz"
        dr=()
        ;;
      *) die 'Unknown background' ;;
    esac
    add "$p" -ot volume "${dr[@]}" -n "N10 | $bg"
    add "$OUT/requested_mask.nii.gz" -ot mask -mc 0 1 1 -t .5 1 -a 30 -n 'Bounded anatomical ROI' -d
    add "$OUT/effective_mask.nii.gz" -ot mask -mc 0 1 0 -t .5 1 -a 30 -n 'Effective FCM ROI' -d
    add "$OUT/excluded_coverage_mask.nii.gz" -ot mask -mc 1 .5 0 -t .5 1 -a 50 -n 'Excluded coverage' -d
    if [[ "$MODE" == inputs ]]; then
      for c in R1 R2star MTsat PD; do
        opts=(-d)
        [[ "$c" != R1 ]] || opts=()
        add "$OUT/normalized_inputs/${c}_normalized.nii.gz" -ot volume -dr .001 1 -cr .0005 1.01 -n "N4 normalized | $c" "${opts[@]}"
      done
    fi
    opts=(-d)
    [[ "$MODE" != view ]] || opts=()
    add "$OUT/4_groups/N10_Bounded_N4_qMRI_K4_fcm_rfcm-class.nii.gz" -ot label -l random -a 70 -n 'NEW bounded qMRI FCM | K4' "${opts[@]}"
    if [[ "$MODE" == memberships ]]; then
      for i in 1 2 3 4; do
        opts=(-d)
        [[ "$i" != 1 ]] || opts=()
        add "$OUT/4_groups/N10_Bounded_N4_qMRI_K4_fcm_rfcm-mem${i}.nii.gz" -ot volume -cm hot -dr 0 1 -cr .05 1.01 -a 60 -n "Membership $i" "${opts[@]}"
      done
    fi
    add "$ATL/0_Display/full/Ye_combined.nii.gz" -ot label -l "$ATL/0_Display/common_brainstem.lut" -a 100 -n 'Ye | original probability bands'
    exec "$FSLEYES_BIN" "${args[@]}"
    ;;
  check | run) [[ $# -eq 1 || $# -eq 7 ]] || die 'Provide either no bounds or six bounds: xmin xmax ymin ymax zmin zmax' ;;
  *) die 'Use help for usage' ;;
esac
shift
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
if command -v singularity >/dev/null; then
  RUNTIME=singularity
elif command -v apptainer >/dev/null; then
  RUNTIME=apptainer
else die 'Singularity/Apptainer not available'; fi
[[ -f "$CONTAINER" ]] || die "Missing $CONTAINER"
# Pass optional overrides explicitly, including on installations that clean env.
# Overrides must name full-grid N4-corrected images, not normalized or raw inputs.
channels=(R1 R2star MTsat PD)
overrides=()
for c in "${channels[@]}"; do
  v="FCM_N4_${c}"
  overrides+=("${!v:-}")
done
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$MODE" "$CONTAINER" "${FCM_PREPROCESS_ROOT:-$LC_BROAD_FCM}" "${overrides[@]}" "$@" <<'PY'
from pathlib import Path
import hashlib, json, os, re, shutil, sys, tempfile
from datetime import datetime, timezone
from contextlib import contextmanager
import numpy as np

if not hasattr(np, "Inf"):
    np.Inf = np.inf
import nibabel as nib
import nighres

root = Path(sys.argv[1])
mode = sys.argv[2]
container = sys.argv[3]
base = root / "group_averages"
seg = base / "tissue_segmentation"
active = seg / "N4_FCM_Allen_Ye_4V_N10"
finaldir = seg / "final_mask"
out = seg / "clustering/FCM_Bounded_qMRI_K4"
channels = ("R1", "R2star", "MTsat", "PD")
overrides = dict(zip(channels, sys.argv[5:9]))
bounds = np.asarray([float(x) for x in sys.argv[9:]] or [-8, 8, -42, -32, -30, -18]).reshape(3, 2)
if not np.isfinite(bounds).all() or not (bounds[:, 1] > bounds[:, 0]).all():
    raise ValueError("Invalid bounds")
settings = dict(
    max_iterations=50,
    max_difference=0.01,
    smoothing=0.10,
    fuzziness=2.0,
    mask_zero=True,
    map_intensity=False,
    save_data=True,
    overwrite=True,
)
ks = (4,)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def require(p):
    if not p.is_file() or p.stat().st_size == 0:
        raise FileNotFoundError(p)
    return p


def same_grid(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, rtol=0, atol=1e-3)


if not callable(getattr(nighres.segmentation, "fuzzy_cmeans_multi", None)):
    raise RuntimeError("Container lacks fuzzy_cmeans_multi")
if out.exists():
    raise FileExistsError(f"Refusing to overwrite {out}")
if sys.argv[4]:
    exp = Path(sys.argv[4])
elif active.is_dir():
    exp = active
else:
    provenance = json.loads(require(finaldir / "archive_provenance.json").read_text())
    exp = Path(provenance["path_relocations"][str(active)])
    if not exp.resolve().is_relative_to((seg / "archive").resolve()):
        raise ValueError(f"Unexpected archive path: {exp}")
maskpath = require(
    root / "atlases/Allen_Ye/resampled_N10/Allen_Ye_4V_union_dilated_2mm_boxclipped_N10.nii.gz"
)
mask_sha = sha(maskpath)
for lockroot in (seg, exp):
    locks = list(lockroot.glob(".*.lock"))
    if locks:
        raise RuntimeError(f"Possible active experiment lock(s): {locks}")
corrected = exp / "01_N4_corrected"
slab = exp / "05_cluster2_LCslab"
print("Anatomical ROI:", maskpath, "\nPreprocessing source:", exp)
raw = {
    c: base / f"MPM/{folder}/N10/{folder}_N10_mean.nii.gz"
    for c, folder in [("R1", "R1map"), ("R2star", "R2starmap"), ("MTsat", "MTsat"), ("PD", "PDmap")]
}
ref = nib.load(str(require(raw["R1"])))
if (
    len(ref.shape) != 3
    or not np.allclose(nib.affines.voxel_sizes(ref.affine), 0.5, atol=1e-3, rtol=0)
    or not np.allclose(ref.affine[:3, :3], np.diag(np.diag(ref.affine[:3, :3])), atol=1e-5)
):
    raise ValueError("Expected axis-aligned 0.5 mm N10 grid")
roi = nib.load(str(maskpath))
if not same_grid(roi, ref):
    raise ValueError("Anatomical ROI not on N10 grid")
idx = []
for i in range(3):
    coords = ref.affine[i, i] * np.arange(ref.shape[i]) + ref.affine[i, 3]
    low, high = bounds[i]
    if low < coords.min() or high > coords.max():
        raise ValueError("Box outside N10 field of view")
    q = np.flatnonzero((coords >= low - 1e-6) & (coords <= high + 1e-6))
    if not len(q):
        raise ValueError("Empty box axis")
    idx.append(q)
start = np.array([q[0] for q in idx])
stop = np.array([q[-1] + 1 for q in idx])
sl = tuple(slice(int(a), int(b)) for a, b in zip(start, stop))
affine = ref.affine.copy()
affine[:3, 3] = nib.affines.apply_affine(ref.affine, start)
m = np.asanyarray(roi.dataobj[sl])
if not np.all(np.isin(m, [0, 1])) or not m.any():
    raise ValueError("Empty or nonbinary bounded ROI")
mask = m == 1
mi = nib.Nifti1Image(mask.astype(np.uint8), affine, ref.header.copy())
mi.set_data_dtype(np.uint8)
print("World bounds:", bounds.tolist(), "crop shape:", mi.shape)
# Corrected-volume filenames are not known from the server listing. Resolve
# by unambiguous channel tokens in the dedicated corrected-image directory.
# Do not choose an arbitrary file or fall back to raw intensities.
aliases = {
    "R1": ("r1", "r1map"),
    "R2star": ("r2star", "r2starmap", "r2s", "r2smap", "r2*"),
    "MTsat": ("mtsat", "mtsatmap"),
    "PD": ("pd", "pdmap"),
    "MTw": ("mtw",),
    "PDw": ("pdw",),
    "T1w": ("t1w",),
}
allnifti = sorted(
    p
    for p in corrected.rglob("*")
    if p.is_file() and (p.name.endswith(".nii.gz") or p.name.endswith(".nii"))
)


def resolve(c):
    if overrides[c]:
        return require(Path(overrides[c]))
    if c.startswith("LCslab_"):
        s = "mt-on" if c.endswith("MTon") else "mt-off"
        return require(slab / f"LCslab_{s}_N4.nii.gz")
    hits = []
    for p in allnifti:
        rel = str(p.relative_to(corrected)).lower()
        tokens = set(re.split(r"[^a-z0-9*]+", rel))
        if any(t in rel for t in ("bias", "coverage", "normalized", "mask")):
            continue
        if tokens.intersection(aliases[c]):
            hits.append(p)
    if len(hits) != 1:
        raise RuntimeError(
            f"Expected one N4-corrected {c} image; found {hits}.\nCandidates: {allnifti}\nSet FCM_N4_{c}=/absolute/path/to/full_grid_N4_image and retry."
        )
    return require(hits[0])


paths = {c: resolve(c) for c in channels}
if len({p.resolve() for p in paths.values()}) != len(channels):
    raise ValueError("A corrected image was selected for more than one channel")
valid = mask.copy()
crops = {}
excluded = {}
hashes = {}
for c in channels:
    p = paths[c]
    r = require(raw[c])
    im = nib.load(str(p))
    ri = nib.load(str(r))
    if not same_grid(im, ref) or not same_grid(ri, ref):
        raise ValueError(f"{c}: raw or corrected image not on full N10 grid: {p}")
    x = np.asarray(im.dataobj[sl], dtype=np.float32)
    rx = np.asarray(ri.dataobj[sl], dtype=np.float32)
    # Match the positive finite coverage policy used for the previous LC slabs.
    # Check raw coverage too, so correction cannot make unsupported voxels valid.
    good = np.isfinite(x) & (x > 0) & np.isfinite(rx) & (rx > 0)
    if c.startswith("LCslab_") and not overrides[c]:
        s = "mt-on" if c.endswith("MTon") else "mt-off"
        cp = require(slab / f"LCslab_{s}_coverage.nii.gz")
        ci = nib.load(str(cp))
        if not same_grid(ci, ref):
            raise ValueError(f"{c}: slab coverage grid mismatch")
        good &= np.asarray(ci.dataobj[sl]) > 0
        hashes[str(cp)] = sha(cp)
    excluded[c] = int(np.count_nonzero(mask & ~good))
    valid &= good
    crops[c] = x
    hashes[str(p)] = sha(p)
    hashes[str(r)] = sha(r)
    print(f"{c:12s} excluded {excluded[c]:5d} / {mask.sum():5d} | {p}")
n = int(valid.sum())
requested = int(mask.sum())
if n < 100:
    raise ValueError(f"Only {n} common valid voxels; inspect coverage before clustering")
print(
    f"Requested mask: {requested:,} voxels; effective mask: {n:,}; excluded: {requested - n:,} ({100 * (requested - n) / requested:.2f}%)"
)
if n != requested:
    print(
        "WARNING: shared finite positive coverage restricts the requested mask. See excluded_coverage_mask.nii.gz."
    )
normalized = {}
ranges = {}
for c, x in crops.items():
    lo, hi = np.percentile(x[valid], [2, 98])
    lo = float(lo)
    hi = float(hi)
    if not np.isfinite(lo + hi) or hi <= lo:
        raise ValueError(f"{c}: degenerate normalization range {lo}, {hi}")
    y = np.zeros(mi.shape, dtype=np.float32)
    y[valid] = 0.001 + 0.999 * np.clip((x[valid] - lo) / (hi - lo), 0, 1)
    if not np.all(np.isfinite(y)) or np.any(y[valid] <= 0) or np.any(y[~valid] != 0):
        raise ValueError(f"{c}: invalid normalized support")
    normalized[c] = y
    ranges[c] = [lo, hi]
    print(f"{c:12s}  p02={lo:.6g}  p98={hi:.6g}")
print("FCM parameters:", json.dumps(settings), "K:", ks, "\nOutput:", out)
if mode == "check":
    print("PASS: inputs and normalization validated; no files written.")
    sys.exit(0)


def save(a, p, dtype):
    h = mi.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(None, None)
    im = nib.Nifti1Image(a.astype(dtype, copy=False), mi.affine, h)
    im.set_qform(mi.affine, code=2)
    im.set_sform(mi.affine, code=2)
    nib.save(im, str(p))


# Nighres may skip the outer voxel layers of its computational array. Keep
# the actual mask and normalization unchanged; add an external zero halo only.
pad = 2
trim = tuple(slice(pad, pad + size) for size in mi.shape)
pad_affine = mi.affine.copy()
pad_affine[:3, 3] = nib.affines.apply_affine(mi.affine, [-pad] * 3)
pad_shape = tuple(size + 2 * pad for size in mi.shape)


@contextmanager
def diagnostic_stage():
    path = Path(tempfile.mkdtemp(prefix=".FCM_Bounded_qMRI_K4_", dir=out.parent))
    try:
        yield path
    except BaseException:
        print(f"FAILED: diagnostic files retained at {path}", file=sys.stderr, flush=True)
        raise
    else:
        shutil.rmtree(path)


out.parent.mkdir(parents=True, exist_ok=True)
lock = seg / ".FCM_Bounded_qMRI_K4.lock"
lock.mkdir()
try:
    if out.exists():
        raise FileExistsError(out)
    with diagnostic_stage() as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        normdir = stage / "normalized_inputs"
        normdir.mkdir()
        save(mask, stage / "requested_mask.nii.gz", np.uint8)
        save(np.ones(mi.shape, bool), stage / "Bounding_Box.nii.gz", np.uint8)
        save(valid, stage / "effective_mask.nii.gz", np.uint8)
        save(mask & ~valid, stage / "excluded_coverage_mask.nii.gz", np.uint8)
        normpaths = []
        for c in channels:
            p = normdir / f"{c}_normalized.nii.gz"
            save(normalized[c], p, np.float32)
            normpaths.append(p)
        # Save padded inputs separately. They are never published as the
        # analysis images; all permanent outputs retain the original crop.
        work = Path(tmp) / "padded_work"
        work.mkdir()
        padpaths = []
        for c in channels:
            h = mi.header.copy()
            h.set_data_dtype(np.float32)
            h.set_slope_inter(None, None)
            im = nib.Nifti1Image(
                np.pad(normalized[c], pad, mode="constant", constant_values=0), pad_affine, h
            )
            im.set_qform(pad_affine, code=2)
            im.set_sform(pad_affine, code=2)
            p = work / f"{c}_normalized_padded.nii.gz"
            nib.save(im, str(p))
            padpaths.append(p)
        print(
            f"Computational zero halo: {pad} voxels; {mi.shape} -> {pad_shape}; normalization and ROI unchanged"
        )
        reports = {}
        for k in ks:
            d = stage / f"{k}_groups"
            d.mkdir()
            name = f"N10_Bounded_N4_qMRI_K{k}_fcm"
            print(f"\n===== FCM K={k} =====", flush=True)
            wd = work / f"{k}_groups"
            wd.mkdir()
            nighres.segmentation.fuzzy_cmeans_multi(
                images=[str(p) for p in padpaths],
                clusters=k,
                output_dir=str(wd),
                file_name=name + ".nii.gz",
                **settings,
            )
            suffixes = ["class"] + [f"mem{i}" for i in range(1, k + 1)]
            rawfiles = [require(wd / f"{name}_rfcm-{suffix}.nii.gz") for suffix in suffixes]
            images = [nib.load(str(p)) for p in rawfiles]
            if any(
                im.shape != pad_shape or not np.allclose(im.affine, pad_affine, rtol=0, atol=1e-3)
                for im in images
            ):
                raise ValueError(f"K={k}: padded output geometry changed")
            labels = np.asanyarray(images[0].dataobj)[trim]
            if not np.all(np.isin(labels, range(k + 1))) or not np.array_equal(labels > 0, valid):
                print(
                    f"Hard-label support mismatch: missing={np.count_nonzero(valid & (labels == 0))}, extra={np.count_nonzero(~valid & (labels != 0))}"
                )
                raise ValueError(f"K={k}: unexpected labels or classification support")
            counts = {str(i): int(np.count_nonzero(labels == i)) for i in range(1, k + 1)}
            if min(counts.values()) == 0:
                print(f"WARNING: K={k} contains empty hard-label cluster(s)")
            sums = np.zeros(mi.shape, np.float64)
            centers = {}
            mems = []
            for i, im in enumerate(images[1:], 1):
                a = np.asarray(im.dataobj, dtype=np.float64)[trim]
                if not np.all(np.isfinite(a)) or np.any(a < -1e-5) or np.any(a > 1 + 1e-5):
                    raise ValueError(f"K={k}: invalid membership {i}")
                if np.any(np.abs(a[~valid]) > 1e-5):
                    raise ValueError(f"K={k}: nonzero membership {i} outside effective mask")
                mems.append(a)
                sums += a
                w = a[valid] ** settings["fuzziness"]
                denom = float(w.sum())
                centers[str(i)] = {
                    c: float(np.dot(w, normalized[c][valid]) / denom) if denom > 0 else None
                    for c in channels
                }
            err = float(np.max(np.abs(sums[valid] - 1)))
            bad = valid & (np.abs(sums - 1) > 0.02)
            edge = np.zeros(mi.shape, bool)
            for axis in range(3):
                ix = [slice(None)] * 3
                ix[axis] = 0
                edge[tuple(ix)] = True
                ix[axis] = -1
                edge[tuple(ix)] = True
            diagnostic = {
                "sum_min": float(sums[valid].min()),
                "sum_max": float(sums[valid].max()),
                "zero_sum_voxels": int(np.count_nonzero(valid & (sums < 1e-6))),
                "bad_sum_voxels": int(bad.sum()),
                "bad_on_original_crop_faces": int((bad & edge).sum()),
                "bad_in_original_crop_interior": int((bad & ~edge).sum()),
                "max_error": err,
                "first_bad_world_RAS_mm": nib.affines.apply_affine(
                    mi.affine, np.argwhere(bad)[:10]
                ).tolist(),
            }
            print("Membership diagnostic:", json.dumps(diagnostic), flush=True)
            (stage / "membership_diagnostic.json").write_text(
                json.dumps(diagnostic, indent=2) + "\n"
            )
            save(sums, stage / "membership_sum.nii.gz", np.float32)
            if err > 0.02:
                save(bad, stage / "invalid_membership_mask.nii.gz", np.uint8)
                raise ValueError(
                    f"K={k}: membership sum error {err}; see retained diagnostic directory"
                )
            # Hard labels must identify a maximal membership (allow numerical ties).
            stack = np.stack(mems, axis=-1)[valid]
            assigned = stack[np.arange(n), labels[valid].astype(int) - 1]
            mismatch = int(np.count_nonzero(stack.max(axis=1) - assigned > 1e-4))
            if mismatch:
                raise ValueError(f"K={k}: {mismatch} hard labels disagree with maximal membership")
            files = [d / f"{name}_rfcm-{suffix}.nii.gz" for suffix in suffixes]
            save(labels, files[0], np.uint8)
            for p, a in zip(files[1:], mems):
                save(a, p, np.float32)
            reports[str(k)] = {
                "hard_cluster_voxel_counts": counts,
                "max_membership_sum_error": err,
                "membership_weighted_normalized_means": centers,
                "membership_diagnostic": diagnostic,
                "outputs": [str(p.relative_to(stage)) for p in files],
            }
            print("Class counts:", counts, "max membership sum error:", err)
        if sha(maskpath) != mask_sha:
            raise RuntimeError("Anatomical source mask changed")
        # Record all input hashes; fail if files changed during the sweep.
        for p, h in hashes.items():
            if sha(Path(p)) != h:
                raise RuntimeError(f"Input changed during processing: {p}")
        manifest = dict(
            created_utc=datetime.now(timezone.utc).isoformat(),
            mask_source=str(maskpath),
            mask_sha256=mask_sha,
            box_world_RAS_mm=bounds.tolist(),
            crop_start=start.tolist(),
            crop_stop=stop.tolist(),
            requested_mask_sha256=sha(stage / "requested_mask.nii.gz"),
            preprocessing_source=str(exp),
            container=container,
            channels=list(channels),
            corrected_inputs={c: str(p) for c, p in paths.items()},
            raw_inputs={c: str(p) for c, p in raw.items()},
            input_sha256=hashes,
            normalization="Per-channel 2nd/98th percentiles in the shared finite positive raw and corrected coverage within bounded anatomical ROI; clipped to [0.001,1], zero outside",
            percentiles=ranges,
            requested_voxels=requested,
            effective_voxels=n,
            excluded_voxels=requested - n,
            excluded_by_channel=excluded,
            voxel_volume_mm3=float(abs(np.linalg.det(mi.affine[:3, :3]))),
            shape=list(mi.shape),
            affine=mi.affine.tolist(),
            settings=settings,
            computational_padding_voxels=pad,
            computational_shape=list(pad_shape),
            computational_padding_note="Zero outside the original crop; all outputs trimmed to original crop with unchanged affine and mask",
            experiments=reports,
            normalized_input_sha256={p.name: sha(p) for p in normpaths},
        )
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
        print("\nPASS: new K4 experiment saved:", out)
finally:
    lock.rmdir()
PY
