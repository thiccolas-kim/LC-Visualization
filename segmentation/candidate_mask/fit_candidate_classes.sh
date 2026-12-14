#!/usr/bin/env bash
# Fit K=2 through K=5 inside the retained candidate mask.
#
# Choose all9 for every channel or mtw-slabs for the three source channels. Check validates
# the ROI and N4 inputs before run writes under clustering.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example from the project root
#     bash segmentation/candidate_mask/fit_candidate_classes.sh all9 check
#
# Source in the original export
#     66_FCM-Final-LC-Mask-All9.sh
#     68_FCM-Final-LC-Mask-MTw-Slabs.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac
lc_find_broad_experiment || exit 1

# N4-corrected three- or nine-channel FCM on the selected LC candidate mask, K=2..5.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
CONTAINER="$NIGHRES_CONTAINER"
case "${1:-}" in
  all9)
    tag=All9
    channels=(R1 R2star MTsat PD MTw PDw T1w LCslab_MTon LCslab_MToff)
    ;;
  mtw-slabs)
    tag=MTw_Slabs
    channels=(MTw LCslab_MTon LCslab_MToff)
    ;;
  *)
    echo "Choose all9 or mtw-slabs, followed by check, run or qc." >&2; exit 2
    ;;
esac
shift
MODE="${1:-check}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
[[ $# -le 1 ]] || die 'Usage: fit_candidate_classes.sh {all9|mtw-slabs} [check|run|qc]'
case "$MODE" in
  -h | --help | help)
    echo 'Usage: fit_candidate_classes.sh {all9|mtw-slabs} [check|run|qc]'; exit 0
    ;;
  qc)
    cat "$(lc_candidate_directory "$tag")/manifest.json"; exit 0
    ;;
  check | run) ;;
  *) die 'Use check, run or qc' ;;
esac
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
if command -v singularity >/dev/null; then
  RUNTIME=singularity
elif command -v apptainer >/dev/null; then
  RUNTIME=apptainer
else die 'Singularity/Apptainer not available'; fi
[[ -f "$CONTAINER" ]] || die "Missing $CONTAINER"
# Pass optional overrides explicitly, including on installations that clean env.
# Overrides must name full-grid N4-corrected images, not normalized or raw inputs.
overrides=()
for c in "${channels[@]}"; do
  v="FCM_N4_${c}"
  overrides+=("${!v:-}")
done
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$MODE" "$CONTAINER" "${FCM_PREPROCESS_ROOT:-$LC_BROAD_FCM}" "$tag" "${overrides[@]}" <<'PY'
from pathlib import Path
import hashlib, json, os, re, shutil, sys, tempfile
from datetime import datetime, timezone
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
tag = sys.argv[5]
out = seg / "clustering" / f"FCM_Final_LC_Mask_{tag}"
channels = ("R1", "R2star", "MTsat", "PD", "MTw", "PDw", "T1w", "LCslab_MTon", "LCslab_MToff")
if tag == "MTw_Slabs":
    channels = ("MTw", "LCslab_MTon", "LCslab_MToff")
overrides = dict(zip(channels, sys.argv[6:]))
expected_sha = "047582e260847d42cd7745acbe072313db397fd7d5d6ec5c1bbf5b201fa5a4c7"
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
ks = (2, 3, 4, 5)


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
if finaldir.exists():
    maskpath = require(finaldir / "LC_candidate_mask.nii.gz")
    provenance = json.loads(require(finaldir / "archive_provenance.json").read_text())
    exp = Path(provenance["path_relocations"][str(active)])
    if not exp.resolve().is_relative_to((seg / "archive").resolve()):
        raise ValueError(f"Unexpected archived experiment location: {exp}")
    maskmeta = require(finaldir / "manifest.json")
else:
    exp = active
    maskpath = require(
        exp / "06_cluster2_Ye20_union/Cluster2_expanded15_plus_Ye_expanded20_mask.nii.gz"
    )
    maskmeta = require(maskpath.parent / "manifest.json")
if sha(maskpath) != expected_sha:
    raise ValueError("Mask does not match your audited final 15% cluster + 20% Ye union SHA256")
meta0 = json.loads(maskmeta.read_text())
if (
    meta0.get("ye_requested_expansion_percent") != 20.0
    or meta0.get("gray_matter_mask_unchanged") is not True
):
    raise ValueError("Unexpected final union manifest")
if sys.argv[4]:
    exp = Path(sys.argv[4])
for lockroot in (seg, exp):
    locks = list(lockroot.glob(".*.lock"))
    if locks:
        raise RuntimeError(f"Possible active experiment lock(s): {locks}")
corrected = exp / "01_N4_corrected"
slab = exp / "05_cluster2_LCslab"
print("Final mask:", maskpath, "\nPreprocessing source:", exp)
raw = {
    c: base / f"MPM/{folder}/N10/{folder}_N10_mean.nii.gz"
    for c, folder in [("R1", "R1map"), ("R2star", "R2starmap"), ("MTsat", "MTsat"), ("PD", "PDmap")]
}
raw.update({c: base / f"SRC/{c}/N10/{c}_echo-01_N10_mean.nii.gz" for c in ("MTw", "PDw", "T1w")})
raw.update(
    {
        c: base / f"LCslab/N10/LCslab_{s}_N10_mean.nii.gz"
        for c, s in [("LCslab_MTon", "mt-on"), ("LCslab_MToff", "mt-off")]
    }
)
raw = {c: raw[c] for c in channels}
ref = nib.load(str(require(raw["MTw"])))
if len(ref.shape) != 3 or not np.allclose(
    nib.affines.voxel_sizes(ref.affine), 0.5, atol=1e-3, rtol=0
):
    raise ValueError("Expected 0.5 mm N10 MTw reference")
mi = nib.load(str(maskpath))
m = np.asanyarray(mi.dataobj)
if m.ndim != 3 or not np.all(np.isin(m, [0, 1])) or not np.any(m):
    raise ValueError("Invalid binary final mask")
mask = m == 1
if int(mask.sum()) != meta0.get("union_voxels"):
    raise ValueError("Mask voxel count disagrees with final manifest")
startf = nib.affines.apply_affine(np.linalg.inv(ref.affine), mi.affine[:3, 3])
start = np.rint(startf).astype(int)
stop = start + np.array(mi.shape)
affine = ref.affine.copy()
affine[:3, 3] = nib.affines.apply_affine(ref.affine, start)
if (
    not np.allclose(startf, start, rtol=0, atol=1e-3)
    or not np.allclose(mi.affine, affine, rtol=0, atol=1e-3)
    or np.any(start < 0)
    or np.any(stop > ref.shape)
):
    raise ValueError("Final mask is not an exact N10 subgrid; no interpolation attempted")
sl = tuple(slice(int(a), int(b)) for a, b in zip(start, stop))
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
            echoes = re.findall(r"echo[-_ ]?0*(\d+)", rel)
            if c in ("MTw", "PDw", "T1w") and any(int(e) != 1 for e in echoes):
                continue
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


out.parent.mkdir(parents=True, exist_ok=True)
lock = out.parent / f".{out.name}.lock"
lock.mkdir()
try:
    if out.exists():
        raise FileExistsError(out)
    with tempfile.TemporaryDirectory(prefix=f".{out.name}_", dir=out.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        normdir = stage / "normalized_inputs"
        normdir.mkdir()
        shutil.copy2(maskpath, stage / "requested_mask.nii.gz")
        shutil.copy2(maskmeta, stage / "source_mask_manifest.json")
        save(valid, stage / "effective_mask.nii.gz", np.uint8)
        save(mask & ~valid, stage / "excluded_coverage_mask.nii.gz", np.uint8)
        normpaths = []
        for c in channels:
            p = normdir / f"{c}_normalized.nii.gz"
            save(normalized[c], p, np.float32)
            normpaths.append(p)
        reports = {}
        for k in ks:
            d = stage / f"{k}_groups"
            d.mkdir()
            name = f"N10_FinalLC_N4_{tag}_K{k}_fcm"
            print(f"\n===== FCM K={k} =====", flush=True)
            nighres.segmentation.fuzzy_cmeans_multi(
                images=[str(p) for p in normpaths],
                clusters=k,
                output_dir=str(d),
                file_name=name + ".nii.gz",
                **settings,
            )
            files = [
                require(d / f"{name}_rfcm-{suffix}.nii.gz")
                for suffix in ["class"] + [f"mem{i}" for i in range(1, k + 1)]
            ]
            images = [nib.load(str(p)) for p in files]
            if any(not same_grid(im, mi) for im in images):
                raise ValueError(f"K={k}: output geometry changed")
            labels = np.asanyarray(images[0].dataobj)
            if not np.all(np.isin(labels, range(k + 1))) or not np.array_equal(labels > 0, valid):
                raise ValueError(f"K={k}: unexpected labels or classification support")
            counts = {str(i): int(np.count_nonzero(labels == i)) for i in range(1, k + 1)}
            if min(counts.values()) == 0:
                print(f"WARNING: K={k} contains empty hard-label cluster(s)")
            sums = np.zeros(mi.shape, np.float64)
            centers = {}
            for i, im in enumerate(images[1:], 1):
                a = np.asarray(im.dataobj, dtype=np.float64)
                if not np.all(np.isfinite(a)) or np.any(a < -1e-5) or np.any(a > 1 + 1e-5):
                    raise ValueError(f"K={k}: invalid membership {i}")
                sums += a
                w = a[valid] ** settings["fuzziness"]
                denom = float(w.sum())
                centers[str(i)] = {
                    c: float(np.dot(w, normalized[c][valid]) / denom) if denom > 0 else None
                    for c in channels
                }
            err = float(np.max(np.abs(sums[valid] - 1)))
            if err > 0.02:
                raise ValueError(f"K={k}: membership sum error {err}")
            reports[str(k)] = {
                "hard_cluster_voxel_counts": counts,
                "max_membership_sum_error": err,
                "membership_weighted_normalized_means": centers,
                "outputs": [str(p.relative_to(stage)) for p in files],
            }
            print("Class counts:", counts, "max membership sum error:", err)
        if sha(stage / "requested_mask.nii.gz") != expected_sha or sha(maskpath) != expected_sha:
            raise RuntimeError("Final mask changed")
        # Record all input hashes; fail if files changed during the sweep.
        for p, h in hashes.items():
            if sha(Path(p)) != h:
                raise RuntimeError(f"Input changed during processing: {p}")
        manifest = dict(
            created_utc=datetime.now(timezone.utc).isoformat(),
            mask_source=str(maskpath),
            mask_sha256=expected_sha,
            mask_manifest_sha256=sha(stage / "source_mask_manifest.json"),
            preprocessing_source=str(exp),
            container=container,
            channels=list(channels),
            corrected_inputs={c: str(p) for c, p in paths.items()},
            raw_inputs={c: str(p) for c, p in raw.items()},
            input_sha256=hashes,
            normalization="Per-channel 2nd/98th percentiles in the shared finite positive raw and corrected coverage within final union; clipped to [0.001,1], zero outside",
            percentiles=ranges,
            requested_voxels=requested,
            effective_voxels=n,
            excluded_voxels=requested - n,
            excluded_by_channel=excluded,
            voxel_volume_mm3=float(abs(np.linalg.det(mi.affine[:3, :3]))),
            shape=list(mi.shape),
            affine=mi.affine.tolist(),
            settings=settings,
            experiments=reports,
            normalized_input_sha256={p.name: sha(p) for p in normpaths},
        )
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
        print("\nPASS: all four experiments saved:", out)
finally:
    lock.rmdir()
PY
