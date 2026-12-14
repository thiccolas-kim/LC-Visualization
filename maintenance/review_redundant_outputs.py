#!/usr/bin/env python3
# List candidate redundant slab, atlas and mask outputs.
#
# Plan checks the named files. The explicit delete action unlinks files and is irreversible.
# It is unnecessary for organizing these scripts.
#
# Example from the project root
#     python3 maintenance/review_redundant_outputs.py plan all
#
# Source in the original export
#     65_Cleanup-Redundant-LC-Atlas-Outputs.py

"""Conservative cleanup: plan by default; only explicit, checked file unlinks."""

import argparse
import hashlib
import json
import os
import re
import stat
from datetime import datetime, timezone
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("action", nargs="?", choices=["plan", "delete"], default="plan")
p.add_argument("scope", nargs="?", choices=["slabs", "atlas", "masks", "all"], default="slabs")
a = p.parse_args()
root = Path(
    os.environ.get(
        "LC_DISPLAY_ROOT",
        (
            os.environ.get(
                "LC_DISPLAY_ROOT",
                "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
            )
        ),
    )
).resolve(strict=True)
seg = root / "group_averages/tissue_segmentation"
exp = seg / "N4_FCM_Allen_Ye_4V_N10"
finaldir = seg / "final_mask"
expected = "047582e260847d42cd7745acbe072313db397fd7d5d6ec5c1bbf5b201fa5a4c7"
original_name = "Cluster2_expanded15_plus_Ye_expanded20_mask.nii.gz"
# Supports both before and after retain_candidate_union.sh's consolidation.
if finaldir.exists():
    info = json.loads((finaldir / "archive_provenance.json").read_text())
    final = finaldir / "LC_candidate_mask.nii.gz"
    exp = Path(info["path_relocations"][str(exp)])
    if exp.resolve() != exp or not exp.is_relative_to(seg / "archive"):
        raise RuntimeError("Unexpected relocated experiment path")
else:
    final = exp / "06_cluster2_Ye20_union" / original_name
keep = exp / "05_cluster2_LCslab"
previous = [
    exp / "archive" / f"{stamp}_05_cluster2_LCslab_previous"
    for stamp in ("20261202T144907Z", "20261202T150150Z", "20261202T150948Z")
]
previous.append(exp / ".cluster2_15percent.SOxuxE")


def sha(f):
    h = hashlib.sha256()
    with f.open("rb") as s:
        for b in iter(lambda: s.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def realfile(f):
    return f.is_file() and not f.is_symlink() and f.resolve() == f and f.is_relative_to(root)


def require(f):
    if not realfile(f):
        raise RuntimeError(f"Missing or unsafe path: {f}")


require(final)
if sha(final) != expected:
    raise RuntimeError("Final mask SHA256 does not match your audited final mask. Stop.")
require(keep / "Cluster2_expanded15_box_mask.nii.gz")
print("PASS: final union mask matches audited SHA256:", expected)
print("Final mask:", final)
# Do not operate if known build locks are present. User must also stop all jobs.
for top in (seg, exp):
    if top.is_dir():
        for f in top.glob(".*.lock"):
            raise RuntimeError(f"Possible active/stale lock: {f}")

atlas_paths = [
    "Biancardi/archive/2026-11-17_old_symmetric_template_MTw_registration/template/Biancardi-template_AHEAD.nii.gz",
    "Edlow/archive/2026-11-26_165315_931289_retain_experiment03/Edlow/template/QC_registration/Edlow-template_affine_QC.nii.gz",
    "Edlow/archive/20261117T132733Z_before_R1_rigid/template/Edlow-template_AHEAD.nii.gz",
    "Shi/archive/20261117T164745Z_previous_shi_independent_registration/template/Shi-template_AHEAD.nii.gz",
    "Edlow/archive/2026-11-26_165315_931289_retain_experiment03/Edlow/template/QC_registration/AHEAD_R1_SyN/Edlow_SyN_full_transform_displacement_1mm_QC.nii.gz",
    "Edlow/archive/20261117T141618Z_experimental_similarity_registration/QC_registration/AHEAD_R1_similarity/Edlow-template_similarity_QC.nii.gz",
    "Edlow/archive/2026-11-26_165315_931289_retain_experiment03/Edlow/template/QC_registration/AHEAD_R1_SyN/Edlow-template_SyN_QC.nii.gz",
    "Edlow/archive/2026-11-26_165315_931289_retain_experiment03/Edlow/template/Edlow-template_AHEAD.nii.gz",
    "Edlow/archive/2026-11-26_165315_931289_retain_experiment03/Edlow/template/QC_registration/AHEAD_R1_SyN/Edlow_SyN_Jacobian_1mm_QC.nii.gz",
    "Edlow/archive/2026-11-26_165315_931289_retain_experiment03/Edlow/template/QC_registration/Edlow-template_identity-grid_QC.nii.gz",
    "Edlow/archive/20261117T142730Z_intermediate_rigid_body_registration/template/Edlow-template_AHEAD.nii.gz",
    "Edlow/archive/20261117T142730Z_intermediate_rigid_body_registration/QC_registration/AHEAD_R1_rigid/Edlow-template_rigid_QC.nii.gz",
    "Biancardi/archive/2026-11-26_152536_355000_retain_experiment05/Biancardi/template/MNI/Biancardi-template_AHEAD.nii.gz",
]
rows = []
cache = {}


def add(f, reason, reference=None):
    require(f)
    st = f.stat()
    if f == final or f == keep / "Cluster2_expanded15_box_mask.nii.gz":
        raise RuntimeError("Protected file")
    rows.append(
        dict(
            path=str(f),
            reason=reason,
            reference=str(reference) if reference else None,
            bytes=st.st_size,
            blocks=st.st_blocks * 512,
            dev=st.st_dev,
            ino=st.st_ino,
            mtime_ns=st.st_mtime_ns,
            nlink=st.st_nlink,
            sha256=sha(f),
        )
    )


if a.scope in ("slabs", "all"):
    for d in previous:
        if not d.exists():
            continue
        if d.is_symlink() or d.resolve() != d:
            raise RuntimeError(f"Unsafe directory: {d}")
        for f in sorted(d.glob("LCslab_*.nii.gz")):
            ref = keep / f.name
            if not realfile(f) or not realfile(ref):
                print("KEEP (missing or unsafe counterpart):", f)
                continue
            if ref not in cache:
                cache[ref] = sha(ref)
            if f.stat().st_size == ref.stat().st_size and sha(f) == cache[ref]:
                add(f, "Exact duplicate of retained LC slab", ref)
            else:
                print("KEEP (not identical):", f)

if a.scope in ("masks", "all"):
    # Only superseded expanded masks in the known archived/staging attempts.
    # Preserve all baseline, box, ROI, final and component masks and manifests.
    for d in previous:
        if not d.exists():
            continue
        if d.is_symlink() or d.resolve() != d:
            raise RuntimeError(f"Unsafe directory: {d}")
        for f in sorted(d.glob("Cluster2_expanded*_box_mask.nii.gz")):
            if re.fullmatch(r"Cluster2_expanded(?:05|10|15)_box_mask\.nii\.gz", f.name):
                add(f, "Superseded expanded cluster mask (retained active 15% component)")

if a.scope in ("atlas", "all"):
    atl = root / "atlases"
    # Require the selected registration provenance and transforms to exist.
    selected = [
        atl / "Biancardi/registered_AHEAD_from_IIT/03_brainstem_SyN/05_T1w_T2w/atlas_final_5",
        atl / "Edlow/registered_AHEAD_from_2009c/03_brainstem_SyN/03_T1w_PDw/atlas_final_5",
        atl / "Shi/registered_AHEAD_from_Edlow03",
    ]
    protected = set()
    for d in selected:
        f = d / "inputs.sha256"
        require(f)
        for line in f.read_text().splitlines():
            if not line.strip():
                continue
            # GNU sha256sum format. All selected input paths in our scripts are absolute.
            if not re.match(r"^[a-fA-F0-9]{64} [ *]", line):
                raise RuntimeError(f"Unrecognized checksum line in {f}")
            q = Path(line[66:])
            q = q if q.is_absolute() else d / q
            if not q.is_file():
                raise RuntimeError(f"Active input missing: {q}; resolve before atlas cleanup")
            protected.add(q.resolve())
    for d in selected[1:]:
        f = d / "forward_transforms.txt"
        require(f)
        for line in f.read_text().splitlines():
            q = Path(line.strip())
            q = q if q.is_absolute() else d / q
            if not q.is_file():
                raise RuntimeError(f"Active transform missing: {q}")
            protected.add(q.resolve())
    candidates = {atl / x for x in atlas_paths}
    # Detect references in active atlas manifests/scripts and symlinks. Not a complete audit of external jobs.
    refs = set()
    texts = {f: (str(f), str(f.relative_to(root)), str(f.relative_to(atl))) for f in candidates}
    for dp, dirs, files in os.walk(atl, followlinks=False):
        d = Path(dp)
        dirs[:] = [n for n in dirs if n != "archive"]
        for name in dirs + files:
            f = d / name
            if f.is_symlink():
                q = f.resolve()
                if q in candidates:
                    refs.add(q)
                continue
            if (
                not f.is_file()
                or f.suffix not in {".txt", ".json", ".sha256", ".sh", ".csv", ".py", ".lut", ".md"}
                or f.stat().st_size > 4 * 1024 * 1024
            ):
                continue
            content = f.read_text(errors="replace")
            for q, terms in texts.items():
                if any(t in content for t in terms):
                    refs.add(q)
    for f in sorted(candidates):
        if not f.exists():
            print("SKIP (already absent):", f)
            continue
        if f in protected or f in refs:
            print("KEEP (active dependency/reference):", f)
            continue
        add(f, "Obsolete archived resampled or derived QC image; NOT verified duplicate")

# Explicit paths only; no recursive removal, no wildcards during unlink.
print("\nPlanned files:")
for row in rows:
    print(f"{row['bytes'] / 2**20:9.2f} MiB  {row['reason']}  {row['path']}")
print(
    f"\n{len(rows)} files; {sum(r['bytes'] for r in rows) / 2**30:.3f} GiB logical size; actual freed space may differ."
)
if a.action == "plan" or not rows:
    print("No files deleted.")
    raise SystemExit(0)
# Revalidate the complete list before deleting anything. No concurrent jobs.
require(final)
if sha(final) != expected:
    raise RuntimeError("Final mask changed")
for row in rows:
    f = Path(row["path"])
    require(f)
    s = f.stat()
    if (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns) != (
        row["dev"],
        row["ino"],
        row["bytes"],
        row["mtime_ns"],
    ) or sha(f) != row["sha256"]:
        raise RuntimeError(f"File changed since plan: {f}")
    if row["reference"]:
        ref = Path(row["reference"])
        require(ref)
        if sha(ref) != row["sha256"]:
            raise RuntimeError(f"Retained copy changed: {ref}")
# Preserve metadata / checksums for what was deleted, even for unique QC images.
log = (
    seg
    / "archive"
    / ("cleanup_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ") + ".jsonl")
)
log.parent.mkdir(exist_ok=True)
if log.parent.resolve() != log.parent:
    raise RuntimeError("Unsafe log directory")
with log.open("x") as out:
    out.write(
        json.dumps({"final_mask": str(final), "final_sha256": expected, "scope": a.scope}) + "\n"
    )
    out.flush()
    for row in rows:
        f = Path(row["path"])
        require(f)
        s = f.stat()
        if (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns) != (
            row["dev"],
            row["ino"],
            row["bytes"],
            row["mtime_ns"],
        ):
            raise RuntimeError(f"File changed: {f}")
        f.unlink()
        out.write(json.dumps(row) + "\n")
        out.flush()
        print("DELETED:", f)
if sha(final) != expected:
    raise RuntimeError("Final mask checksum failed after cleanup")
print("PASS: final mask unchanged. Deletion log:", log)
