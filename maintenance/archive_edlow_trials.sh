#!/usr/bin/env bash
# Review which Edlow registration experiments can be archived.
#
# Inspect the dependency checks and the planned moves before archive. Preserve all
# transforms needed by the selected projection.
#
# Example from the project root
#     bash maintenance/archive_edlow_trials.sh plan
#
# Source in the original export
#     52_Archive-Edlow-Registrations.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Archive superseded Edlow registration outputs, retaining the chosen chain in place.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
case "${1:-plan}" in plan | archive) MODE="${1:-plan}" ;; *)
  echo "Usage: $0 plan | archive" >&2; exit 2
  ;;
esac
python3 - "$ROOT" "$MODE" <<'PY'
from pathlib import Path
import csv, datetime, os, re, subprocess, sys

root = Path(sys.argv[1]).resolve(strict=True)
mode = sys.argv[2]
atl = root / "atlases/Edlow"
reg = atl / "registered_AHEAD_from_2009c"
linear = reg / "02_brainstem_linear"
work = reg / "03_brainstem_SyN"
exp = work / "03_T1w_PDw"
final = exp / "atlas_final_5"
shared = atl.parent / "0_Display"
archive = atl / "archive"


def within(p, b):
    return p == b or b in p.parents


def need(p):
    if not p.is_file() or p.stat().st_size == 0:
        raise RuntimeError(f"Missing or empty: {p}")


def safe(p):
    if not within(p, root) or p.resolve() != p:
        raise RuntimeError(f"Unexpected symlink or path: {p}")


for p in (atl, reg, linear, work, exp, final, archive, shared):
    safe(p)
for d in (
    reg / "00_reference_QC",
    reg / "01_global_rigid",
    linear / "00_preparation",
    linear / "multi/01_rigid",
    linear / "multi/02_similarity",
    work / "00_preparation",
    exp,
    final,
):
    if not (d / ".complete").is_file():
        raise RuntimeError(f"Incomplete prerequisite: {d}")
if (exp / ".atlas_final_5.lock").exists():
    raise RuntimeError("Atlas build lock exists; do not archive during a build")
for n in (
    "Edlow_03_combined.nii.gz",
    "LC.nii.gz",
    "DR.nii.gz",
    "PAG.nii.gz",
    "PBC.nii.gz",
    "VTA.nii.gz",
    "common_brainstem_Edlow.lut",
    "label_mapping.csv",
    "label_qc.csv",
    "inputs.sha256",
    "forward_transforms.txt",
):
    need(final / n)
chainfile = exp / "forward_transforms_original_Edlow.txt"
need(chainfile)
chain = [Path(s) for s in chainfile.read_text().splitlines() if s.strip()]
if (
    chainfile.read_text().splitlines()
    != (final / "forward_transforms.txt").read_text().splitlines()
):
    raise RuntimeError("Final atlas chain differs from selected registration")
if (
    len(chain) != 5
    or chain[0].parent != exp
    or not chain[0].name.endswith("Warp.nii.gz")
    or "InverseWarp" in chain[0].name
):
    raise RuntimeError("Unexpected selected chain")
expected = [
    linear / "multi/02_similarity/local_0GenericAffine.mat",
    linear / "multi/01_rigid/local_0GenericAffine.mat",
    reg / "01_global_rigid/2009c_to_AHEAD_0GenericAffine.mat",
    atl
    / "template/MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_from-MNI152NLin6Asym_mode-image_xfm.h5",
]
if chain[1:] != expected:
    raise RuntimeError("Unexpected chain dependencies; review manually")
for p in chain:
    safe(p)
    need(p)
# Retain native raw images, all 2009c source/QC files, selected prep and registration stages.
# Explicit allowlist: unknown paths remain untouched rather than guessing their purpose.
items = [
    atl / "registered_AHEAD",
    atl / "template/Edlow-template_AHEAD.nii.gz",
    atl / "template/registration_manifest.json",
    atl / "template/transforms",
    atl / "template/QC_registration",
    atl / "raw/transform_edlow.sh",
    linear / "t1",
    linear / "multi/03_affine",
    work / "01_T1w_control",
    work / "02_T1w_T2w",
    work / "04_three_contrasts",
    work / "comparison.csv",
]
items += sorted(exp.glob(".atlas_final_5_build.*"))
if shared.is_dir():
    for base, dirs, files in os.walk(shared, followlinks=False):
        dirs[:] = [d for d in dirs if not (Path(base) / d).is_symlink()]
        for n in files:
            if re.match(r"^Edlow(?:[_.-]|$)", n, re.I) and n.endswith((".nii", ".nii.gz")):
                items.append(Path(base) / n)
            elif n.lower() == "open_edlow_raw.sh":
                items.append(Path(base) / n)
items = sorted(set(p for p in items if os.path.lexists(p)))
protected = [
    *chain,
    final,
    atl / "template/Edlow-raw-template.nii.gz",
    atl / "template/MNI152NLin2009cAsym",
    reg / "00_reference_QC",
    reg / "01_global_rigid",
    linear / "00_preparation",
    linear / "multi/01_rigid",
    linear / "multi/02_similarity",
    work / "00_preparation",
]
for p in items:
    safe(p)
    if any(within(k, p) or within(p, k) for k in protected):
        raise RuntimeError(f"Plan overlaps retained dependency: {p}")
    if p.stat().st_dev != atl.stat().st_dev or p.parent.stat().st_dev != atl.stat().st_dev:
        raise RuntimeError(f"Cross-filesystem move refused: {p}")
snap = archive / (datetime.datetime.now().strftime("%Y-%m-%d_%H%M%S_%f") + "_retain_experiment03")


def target(p):
    return (
        snap
        / ("Edlow" if within(p, atl) else "shared_0_Display")
        / p.relative_to(atl if within(p, atl) else shared)
    )


print(
    "KEEP: experiment 03, its entire transformation chain, preparation images, original source templates/labels, final five-structure atlas and LUT."
)
print("Archive destination:", snap)
for p in items:
    print("MOVE", p, "->", target(p))
print(f"{len(items)} moves planned.")
if mode == "plan":
    print("Dry run: nothing moved.")
    sys.exit(0)
if not items:
    print("Nothing to archive.")
    sys.exit(0)
# Validate original inputs against checksums written by scripts 50 and 51.
for manifest in (work / "00_preparation/transform_hashes.sha256", final / "inputs.sha256"):
    need(manifest)
    subprocess.run(["sha256sum", "-c", str(manifest)], check=True)
lock = atl / ".archive03.lock"
lock.mkdir()
try:
    snap.mkdir(parents=True, exist_ok=False)
    with (snap / "move_plan.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["original_path", "archived_path"])
        w.writerows((str(p), str(target(p))) for p in items)
    done = []
    try:
        with (snap / "moved_paths.tsv").open("w") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["original_path", "archived_path"])
            f.flush()
            for p in items:
                dst = target(p)
                dst.parent.mkdir(parents=True, exist_ok=True)
                if os.path.lexists(dst):
                    raise FileExistsError(dst)
                os.rename(p, dst)
                done.append((p, dst))
                w.writerow([str(p), str(dst)])
                f.flush()
                os.fsync(f.fileno())
        for p in chain:
            need(p)
        need(final / "Edlow_03_combined.nii.gz")
        need(final / "common_brainstem_Edlow.lut")
    except BaseException:
        print("Archive interrupted; attempting rollback. Check move_plan.tsv.", file=sys.stderr)
        for p, dst in reversed(done):
            if not os.path.lexists(p) and os.path.lexists(dst):
                os.rename(dst, p)
        raise
    (snap / "ARCHIVE_COMPLETE").touch()
    print("Archived:", snap, "\nRestore manifest:", snap / "moved_paths.tsv")
finally:
    lock.rmdir()
PY
