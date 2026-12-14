#!/usr/bin/env bash
# Repeat the N4 All7 comparison at K=5.
#
# Reuse the four-class input channels with the cluster count changed. Inspect the input
# check and compare saved classes or memberships before interpreting them.
#
# Example from the project root
#     bash segmentation/broad_fcm/test_five_classes.sh check
#
# Source in the original export
#     58_FCM-N4-All7-Five-Groups.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Change only K=4 -> K=5 for the November 26 N4 All7 FCM.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
EXP="${LC_BROAD_BUILD_OUT:-$BASE/tissue_segmentation/N4_FCM_Allen_Ye_4V_N10}"
case "${1:-run}" in
  qc | view | memberships | compare | check) EXP="${LC_BROAD_FCM:-$EXP}" ;;
esac
CONTAINER="$NIGHRES_CONTAINER"
mode="${1:-run}"
[[ $# -le 1 ]] || {
  echo "Usage: $0 [run|check|view|memberships|compare]" >&2; exit 2
}
die() {
  echo "ERROR: $*" >&2; exit 1
}
case "$mode" in
  -h | --help | help)
    echo "Usage: $0 [run|check|view|memberships|compare]"; exit 0
    ;;
  view | memberships | compare)
    FSLEYES="$FSLEYES_BIN"
    command -v "$FSLEYES" >/dev/null || die 'Activate FSL on ohio.'
    shopt -s nullglob
    get_class() {
      local -a files=("$EXP/04_segmentation/N4/$1_groups/All7/"*_rfcm-class.nii.gz "$EXP/04_segmentation/N4/$1_groups/All7/"*_rfcm-class.nii)
      [[ ${#files[@]} -eq 1 && -s "${files[0]:-}" ]] || die "Expected one completed classification in N4/$1_groups/All7"
      printf '%s\n' "${files[0]}"
    }
    cls=$(get_class 5)
    stem="${cls%_rfcm-class.nii*}"
    args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
    add() {
      local path="$1"; shift
      [[ -s "$path" ]] || die "Missing image: $path"
      args+=("$path" "$@")
    }
    add "$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz" -ot volume -dr 0.1 0.75 -n 'N10 | R1'
    add "$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz" -ot volume -dr 0 50 -n 'N10 | R2*' -d
    add "$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" -ot volume -dr 0 0.8 -n 'N10 | MTsat' -d
    add "$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" -ot volume -dr 0 170 -n 'N10 | PD' -d
    add "$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" -ot volume -dr 750 950 -n 'N10 | MTw Echo 1' -d
    add "$BASE/SRC/PDw/N10/PDw_echo-01_N10_mean.nii.gz" -ot volume -n 'N10 | PDw Echo 1' -d
    add "$BASE/SRC/T1w/N10/T1w_echo-01_N10_mean.nii.gz" -ot volume -n 'N10 | T1w Echo 1' -d
    if [[ "$mode" == compare ]]; then
      add "$(get_class 4)" -ot label -l random -a 50 -n 'FCM | N4 | All7 | 4 groups' -d
      echo 'Note: cluster IDs/colors are not matched across K=4 and K=5.'
    fi
    opts=()
    [[ "$mode" != memberships ]] || opts=(-d)
    add "$cls" -ot label -l random -a 50 -n 'FCM | N4 | All7 | 5 groups' "${opts[@]}"
    if [[ "$mode" == memberships ]]; then
      for i in 1 2 3 4 5; do
        mem="${stem}_rfcm-mem${i}.nii.gz"
        [[ -s "$mem" ]] || mem="${stem}_rfcm-mem${i}.nii"
        opts=()
        [[ "$i" == 1 ]] || opts=(-d)
        add "$mem" -ot volume -cm hot -dr 0 1 -cr 0.05 1.01 -a 60 -n "FCM | N4 | All7 | Membership $i" "${opts[@]}"
      done
    fi
    exec "$FSLEYES" "${args[@]}"
    ;;
  run | check) ;;
  *) die "Unknown mode: $mode" ;;
esac
[[ -z "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] || die 'Run outside the container.'
if command -v singularity >/dev/null 2>&1; then
  RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then
  RUNTIME=apptainer
else die 'Singularity/Apptainer not available.'; fi
[[ -f "$CONTAINER" ]] || die "Missing container: $CONTAINER"
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$EXP" "$mode" "$CONTAINER" <<'PY'
from pathlib import Path
import hashlib, json, sys, tempfile
import numpy as np

if not hasattr(np, "Inf"):
    np.Inf = np.inf
import nibabel as nib
import nighres

exp = Path(sys.argv[1])
mode = sys.argv[2]
container = sys.argv[3]
normalized = exp / "03_normalized" / "N4"
baseline = exp / "04_segmentation" / "N4" / "4_groups" / "All7"
out = exp / "04_segmentation" / "N4" / "5_groups" / "All7"
channels = ("R1", "R2star", "MTsat", "PD", "MTw", "PDw", "T1w")
paths = [normalized / f"N10_{c}_normalized.nii.gz" for c in channels]
settings = dict(
    clusters=5,
    max_iterations=50,
    max_difference=0.01,
    smoothing=0.10,
    fuzziness=2.0,
    mask_zero=True,
    map_intensity=False,
    save_data=True,
    overwrite=True,
)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def same_grid(a, b):
    return a.shape == b.shape and np.allclose(a.affine, b.affine, rtol=0, atol=1e-3)


def require(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty: {path}")


if out.exists():
    raise FileExistsError(f"Will not overwrite existing output: {out}")
if not callable(getattr(nighres.segmentation, "fuzzy_cmeans_multi", None)):
    raise RuntimeError("Container is missing fuzzy_cmeans_multi")
classes = sorted(baseline.glob("*_rfcm-class.nii.gz")) + sorted(baseline.glob("*_rfcm-class.nii"))
if len(classes) != 1:
    raise RuntimeError(
        f"Expected exactly one completed K=4 classification in {baseline}: {classes}"
    )
require(classes[0])
old = nib.load(str(classes[0]))
old_data = np.asanyarray(old.dataobj)
if not np.all(np.isin(old_data, [0, 1, 2, 3, 4])):
    raise ValueError("Unexpected K=4 class IDs")
valid = old_data > 0
if np.count_nonzero(valid) < 1000:
    raise ValueError("Unexpectedly small K=4 support")
old_stem = classes[0].name.split("_rfcm-class.nii")[0]
for i in range(1, 5):
    candidates = [
        baseline / f"{old_stem}_rfcm-mem{i}.nii.gz",
        baseline / f"{old_stem}_rfcm-mem{i}.nii",
    ]
    files = [p for p in candidates if p.is_file()]
    if len(files) != 1:
        raise RuntimeError(f"Missing or ambiguous K=4 membership {i}")
    require(files[0])
    if not same_grid(nib.load(str(files[0])), old):
        raise ValueError(f"K=4 membership {i} grid mismatch")

hashes = {}
for c, p in zip(channels, paths):
    require(p)
    im = nib.load(str(p))
    if not same_grid(im, old):
        raise ValueError(
            f"{c}: grid differs from K=4 classification; do not resample or rebuild inputs"
        )
    d = np.asanyarray(im.dataobj)
    if not np.all(np.isfinite(d)) or np.any(d[~valid] != 0) or np.any(d[valid] <= 0):
        raise ValueError(
            f"{c}: input support differs from K=4 classification; inspect original run before proceeding"
        )
    hashes[str(p)] = sha(p)
    print(f"PASS {c}: {p.name}; range within ROI {d[valid].min():.6g} to {d[valid].max():.6g}")
    del d, im
print(f"Original K=4 grid: {old.shape}; effective ROI: {valid.sum():,} voxels")
print("Settings:", json.dumps(settings))
print("Output:", out)
if mode == "check":
    print("Preflight passed. No changes written.")
    sys.exit(0)

# Stage outputs separately and publish only a complete successful run.
out.parent.mkdir(parents=True, exist_ok=True)
lock = out.parent / ".All7_K5.lock"
lock.mkdir()  # refuse concurrent runs; no existing outputs are overwritten
try:
    if out.exists():
        raise FileExistsError(out)
    with tempfile.TemporaryDirectory(prefix=".All7_K5_", dir=out.parent) as tmp:
        stage = Path(tmp) / "All7"
        stage.mkdir()
        name = "N10_N4_All7_5groups_fcm.nii.gz"
        result = nighres.segmentation.fuzzy_cmeans_multi(
            images=[str(p) for p in paths], output_dir=str(stage), file_name=name, **settings
        )
        stem = name[:-7]
        expected = [
            stage / f"{stem}_rfcm-{suffix}.nii.gz"
            for suffix in ["class"] + [f"mem{i}" for i in range(1, 6)]
        ]
        for p in expected:
            require(p)
            if not same_grid(nib.load(str(p)), old):
                raise ValueError(f"Output grid mismatch: {p}")
        labels = np.asanyarray(nib.load(str(expected[0])).dataobj)
        if not np.all(np.isin(labels, range(6))) or not np.array_equal(labels > 0, valid):
            raise ValueError("K=5 classification has unexpected label IDs or ROI support")
        for p in expected[1:]:
            d = np.asanyarray(nib.load(str(p)).dataobj)
            if not np.all(np.isfinite(d)) or np.any(d < -1e-5) or np.any(d > 1 + 1e-5):
                raise ValueError(f"Invalid memberships: {p}")
        if any(sha(p) != hashes[str(p)] for p in paths):
            raise RuntimeError("Normalized inputs changed during execution")
        meta = dict(
            baseline_classification=str(classes[0]),
            baseline_classification_sha256=sha(classes[0]),
            channels=list(channels),
            normalized_inputs=[str(p) for p in paths],
            input_sha256=hashes,
            container=container,
            settings=settings,
            valid_voxels=int(valid.sum()),
            shape=list(old.shape),
            cluster_voxel_counts={str(i): int(np.count_nonzero(labels == i)) for i in range(1, 6)},
            preprocessing="Reuse existing N4 normalized volumes; no N4, normalization, cropping or masking repeated",
            outputs=[str(out / p.name) for p in expected],
        )
        (stage / "experiment.json").write_text(json.dumps(meta, indent=2) + "\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
        print("Cluster voxel counts:", meta["cluster_voxel_counts"])
        print("Completed:", out)
finally:
    lock.rmdir()
PY
