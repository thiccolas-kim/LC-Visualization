#!/usr/bin/env bash
# Preview grouping the early FCM outputs by cluster count.
#
# Run after the three-class experiments. Without --dry-run this moves the completed
# experiments into 3_groups.
#
# Example from the project root
#     bash segmentation/parameter_sweep/group_by_class_count.sh --dry-run
#
# Source in the original export
#     27_Organize-FCM-By-Cluster-Count.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Move completed three-cluster FCM experiments into tissue_segmentation/3_groups.
# No files are deleted or overwritten. --dry-run previews changes.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
if [[ $# -gt 1 || ($# -eq 1 && "$1" != --dry-run) ]]; then
  echo "Usage: $0 [--dry-run]" >&2; exit 2
fi
python3 - "$ROOT/group_averages/tissue_segmentation" "$@" <<'PY'
from pathlib import Path
import json
import re
import sys

root = Path(sys.argv[1])
dry_run = "--dry-run" in sys.argv[2:]
if not root.is_dir():
    raise FileNotFoundError(root)
dest = root / "3_groups"
if dest.is_symlink() or (dest.exists() and not dest.is_dir()):
    raise RuntimeError(f"Unsafe destination: {dest}")
known = {
    "N10_brainstem_test",
    "N10_R1_MTsat_PD",
    "N10_MTw_PDw_T1w",
    "N10_LCslab_MTon_MToff",
    "N10_R1_MTsat_PD_Allen_Ye_4V",
    "N10_R1_MTsat_MTw_Allen_Ye_4V",
    "N10_R1_MTsat_Allen_Ye_4V",
    "N10_R1_MTsat_LCslab_MTon_Allen_Ye_4V",
    "N10_R1_MTsat_SlabCoverage_Allen_Ye_4V",
}
plans = []
for folder in sorted(root.iterdir()):
    if not folder.is_dir() or folder.is_symlink() or folder.name in {"3_groups", "4_groups"}:
        continue
    # Discover complete FCM sets by filename, not just experiment name.
    classes = sorted(
        p
        for p in folder.iterdir()
        if p.is_file() and re.search(r"_rfcm-class\.nii(?:\.gz)?$", p.name)
    )
    if not classes:
        if folder.name in known:
            print(f"WARNING: No classification in {folder.name}; leaving it in place.")
        continue
    valid = True
    for cls in classes:
        stem = re.sub(r"_rfcm-class\.nii(?:\.gz)?$", "", cls.name)
        pat = re.compile(re.escape(stem) + r"_rfcm-mem(\d+)\.nii(?:\.gz)?$")
        numbers = []
        for file in folder.iterdir():
            match = pat.fullmatch(file.name)
            if match and file.is_file():
                numbers.append(int(match.group(1)))
        if sorted(numbers) != [1, 2, 3]:
            print(
                f"WARNING: {folder.name}: membership files {sorted(numbers)}; leaving it in place."
            )
            valid = False
    if not valid:
        continue
    target = dest / folder.name
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Destination already exists; nothing moved: {target}")
    # Check metadata before moving. Only relocate output paths, not source provenance.
    meta = folder / "experiment.json"
    updated = None
    if meta.is_file():
        doc = json.loads(meta.read_text())
        if "outputs" in doc:

            def relocate(value):
                if isinstance(value, str) and value.startswith(str(folder) + "/"):
                    return str(target) + value[len(str(folder)) :]
                if isinstance(value, list):
                    return [relocate(v) for v in value]
                if isinstance(value, dict):
                    return {k: relocate(v) for k, v in value.items()}
                return value

            doc["outputs"] = relocate(doc["outputs"])
            updated = json.dumps(doc, indent=2) + "\n"
    plans.append((folder, target, updated))

print(f"Found {len(plans)} completed three-cluster experiment folder(s).")
for folder, target, _ in plans:
    print(f"{folder.name} -> 3_groups/{target.name}")
if dry_run:
    print("Dry run: no files changed.")
    sys.exit(0)
dest.mkdir(exist_ok=True)
for folder, target, updated in plans:
    # Same-filesystem rename; fail if a destination appeared after preflight.
    if target.exists() or target.is_symlink():
        raise FileExistsError(target)
    folder.rename(target)
    if updated is not None:
        tmp = target / "experiment.json.relocation.tmp"
        with tmp.open("x") as f:
            f.write(updated)
        tmp.replace(target / "experiment.json")
    print("Moved:", target)
print("Done. Existing display and generation scripts may need the new 3_groups path.")
PY
