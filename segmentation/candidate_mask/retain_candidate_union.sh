#!/usr/bin/env bash
# Preview retention of the selected LC candidate union.
#
# The archive mode moves earlier experiments and writes final_mask plus provenance. The
# tissue intensity analysis uses separate corrected reference masks.
#
# Example from the project root
#     bash segmentation/candidate_mask/retain_candidate_union.sh plan
#
# Source in the original export
#     64_Consolidate-Final-LC-Mask.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Archive previous segmentation experiments; preserve the exact selected mask.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
SEG="$BASE/tissue_segmentation"
FINAL="$SEG/final_mask"
ATL="$ROOT/atlases"
MODE="${1:-plan}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
[[ $# -le 1 ]] || die 'Usage: script [plan|archive|qc|view]'
case "$MODE" in
  view)
    MTW="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
    YE="$ATL/0_Display/full/Ye_combined.nii.gz"
    LUT="$ATL/0_Display/common_brainstem.lut"
    for p in "$MTW" "$FINAL/LC_candidate_mask.nii.gz" "$YE" "$LUT"; do [[ -s "$p" ]] || die "Missing: $p"; done
    FSLEYES="$FSLEYES_BIN"
    command -v "$FSLEYES" >/dev/null || die 'Activate FSL on ohio.'
    exec "$FSLEYES" -s default -hc -izv \
      -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415 \
      "$MTW" -ot volume -dr 750 950 -n 'N10 | MTw echo-01' \
      "$FINAL/LC_candidate_mask.nii.gz" -ot mask -mc 0.75 0.25 1 -t 0.5 1 -a 55 -n 'Final LC candidate mask | Cluster 2 + expanded Ye' \
      "$YE" -ot label -l "$LUT" -a 100 -n 'Ye | LC probability bands'
    ;;
  plan | archive | qc) ;;
  -h | --help | help)
    echo "Usage: $0 [plan|archive|qc|view]"; exit 0
    ;;
  *) die 'Use plan, archive, qc or view' ;;
esac
command -v python3 >/dev/null || die 'Python 3 required (standard library only).'
python3 -u - "$SEG" "$MODE" <<'PY'
import sys, os, json, shutil, hashlib, gzip
from datetime import datetime, timezone
from pathlib import Path

seg = Path(sys.argv[1]).absolute()
mode = sys.argv[2]
final = seg / "final_mask"
archive = seg / "archive"
lock = seg / ".final_mask_archive.lock"
oldrel = Path("N4_FCM_Allen_Ye_4V_N10/06_cluster2_Ye20_union")
maskname = "Cluster2_expanded15_plus_Ye_expanded20_mask.nii.gz"
canonical = "LC_candidate_mask.nii.gz"
source = seg / oldrel / maskname
manifest = source.parent / "manifest.json"


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def require_file(p):
    if not p.is_file() or p.stat().st_size == 0:
        raise RuntimeError(f"Missing/empty file: {p}")


def require_real_dir(p):
    if p.is_symlink() or not p.is_dir():
        raise RuntimeError(f"Expected real directory: {p}")


def validate_gzip(p):
    with gzip.open(p, "rb") as f:
        for _ in iter(lambda: f.read(1024 * 1024), b""):
            pass


def json_write(p, data):
    with p.open("x") as f:
        json.dump(data, f, indent=2)
        f.write("\n")


def verify_copy(folder, mask_sha, manifest_sha):
    for p, h in ((folder / canonical, mask_sha), (folder / "manifest.json", manifest_sha)):
        require_file(p)
        if sha(p) != h:
            raise RuntimeError(f"Checksum mismatch: {p}")
    validate_gzip(folder / canonical)


require_real_dir(seg)
if mode == "qc":
    require_real_dir(final)
    p = json.loads((final / "archive_provenance.json").read_text())
    verify_copy(final, p["mask_sha256"], p["manifest_sha256"])
    archived_mask = Path(p["archived_original_mask"])
    archived_manifest = archived_mask.parent / "manifest.json"
    require_file(archived_mask)
    require_file(archived_manifest)
    if sha(archived_mask) != p["mask_sha256"] or sha(archived_manifest) != p["manifest_sha256"]:
        raise RuntimeError("Archived originals do not match canonical copies")
    print("PASS: canonical mask and manifest match archived originals byte-for-byte.")
    print("SHA256:", p["mask_sha256"])
    print("Archive:", p["archive_directory"])
    print("Final mask:", final / canonical)
    print((final / "manifest.json").read_text())
    sys.exit(0)

# No overwrite and no second promotion. Locks are checked, not removed.
if final.exists() or final.is_symlink():
    raise RuntimeError(f"Final directory already exists: {final}; use qc/view")
if archive.exists() or archive.is_symlink():
    require_real_dir(archive)
if lock.exists() or lock.is_symlink():
    raise RuntimeError(f"Archive lock exists: {lock}; inspect before proceeding")


# Deliberately archive all immediate entries, including hidden staging leftovers,
# except the existing root archive and final destination. Plan shows exact list.
def candidates():
    return sorted(
        (p for p in seg.iterdir() if p.name not in {"archive", "final_mask", lock.name}),
        key=lambda p: p.name,
    )


def preflight(items):
    for p in (source, manifest):
        require_file(p)
    # Reject symlinked top-level items/source path components and detectable locks.
    for p in (seg / oldrel.parts[0], source.parent):
        require_real_dir(p)
    if source.is_symlink() or manifest.is_symlink():
        raise RuntimeError("Source mask/manifest is a symlink")
    locks = []
    for p in items:
        if p.is_symlink():
            raise RuntimeError(f"Unexpected top-level symlink: {p}")
        if p.name.endswith(".lock"):
            locks.append(p)
        if p.is_dir():
            for d, dirs, files in os.walk(p, followlinks=False):
                # Archives are historical and may contain historical locks.
                dirs[:] = [n for n in dirs if n != "archive"]
                locks.extend(Path(d) / n for n in dirs + files if n.endswith(".lock"))
    if locks:
        raise RuntimeError(
            "Possible active/stale experiment locks; inspect first:\n" + "\n".join(map(str, locks))
        )
    meta = json.loads(manifest.read_text())
    if (
        meta.get("ye_requested_expansion_percent") != 20.0
        or meta.get("gray_matter_mask_unchanged") is not True
        or not isinstance(meta.get("union_voxels"), int)
        or meta["union_voxels"] <= 0
    ):
        raise RuntimeError(
            "Unexpected union manifest; refusing to promote an unverified experiment"
        )
    validate_gzip(source)
    return meta


items = candidates()
meta = preflight(items)
print("Selected mask:", source)
print("Union voxels:", meta["union_voxels"], "| volume mm3:", meta.get("union_volume_mm3"))
print("Destination:", final / canonical)
print("Entries to move into a new timestamped archive (no deletion):")
for p in items:
    print("  ", p.name)
print("Existing root archive, if any, remains untouched.")
print("Old scripts with hard-coded active paths will need archived paths.")
if mode == "plan":
    print("DRY RUN ONLY: no changes made. Run archive when all segmentation jobs have stopped.")
    sys.exit(0)

# Lock against concurrent use of this consolidation script. Other segmentation
# scripts may not honor this lock: user must stop them before archive.
lock.mkdir()
batch = None
stage = None
moved = []
committed = False
try:
    if candidates() != items:
        raise RuntimeError("Directory contents changed since preflight; run plan again")
    if final.exists() or final.is_symlink():
        raise RuntimeError("Final destination appeared during preflight")
    preflight(items)
    archive.mkdir(exist_ok=True)
    require_real_dir(archive)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    batch = archive / (stamp + "_previous_experiments")
    batch.mkdir()
    stage = batch / ".final_mask_staging"
    stage.mkdir()
    mask_sha = sha(source)
    manifest_sha = sha(manifest)
    shutil.copy2(source, stage / canonical)
    shutil.copy2(manifest, stage / "manifest.json")
    verify_copy(stage, mask_sha, manifest_sha)
    provenance = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "archive_directory": str(batch),
        "original_mask": str(source),
        "archived_original_mask": str(batch / oldrel / maskname),
        "canonical_mask": str(final / canonical),
        "mask_sha256": mask_sha,
        "manifest_sha256": manifest_sha,
        "path_relocations": {str(p): str(batch / p.name) for p in items},
        "manifest_note": "Original manifest copied byte-for-byte. Resolve its old paths under a relocated top-level directory using path_relocations. External atlas paths remain unchanged.",
        "geometry_note": "Exact source NIfTI copied; original cropped N10 subgrid and affine retained; no resampling.",
        "operation": "Rename previous experiment entries into archive; copy only final mask and provenance.",
    }
    json_write(stage / "archive_provenance.json", provenance)
    for p in items:
        dest = batch / p.name
        if dest.exists() or dest.is_symlink():
            raise RuntimeError(f"Archive collision: {dest}")
        # os.rename deliberately refuses cross-filesystem moves rather than copying GB.
        os.rename(p, dest)
        moved.append((p, dest))
        print("Archived:", p.name)
    if (
        sha(batch / oldrel / maskname) != mask_sha
        or sha(batch / oldrel / "manifest.json") != manifest_sha
    ):
        raise RuntimeError("Archived originals changed during move")
    if candidates():
        raise RuntimeError("Unexpected new active entries appeared during archiving")
    if final.exists() or final.is_symlink():
        raise RuntimeError("Final destination appeared during archive")
    os.rename(stage, final)
    committed = True
    print("PASS: mask and manifest verified; no images rewritten.")
    print("Active:", final / canonical)
    print("Archive:", batch)
    print("SHA256:", mask_sha)
except BaseException:
    if not committed:
        for original, dest in reversed(moved):
            try:
                if original.exists() or original.is_symlink():
                    raise RuntimeError(f"Rollback collision: {original}")
                os.rename(dest, original)
            except Exception as e:
                print(
                    f"ROLLBACK NEEDS MANUAL ATTENTION: {dest} -> {original}: {e}", file=sys.stderr
                )
        if batch is not None:
            print(f"Incomplete archive/staging retained for inspection: {batch}", file=sys.stderr)
    raise
finally:
    lock.rmdir()
PY
