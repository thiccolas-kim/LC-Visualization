#!/usr/bin/env bash
# Overlay the measured LC, GM, WM and CSF masks on MTw echo one.
#
# Read the extraction manifest so the displayed masks match the measured images. Choose N10
# or one subject such as sub-011.
#
# Example from the project root
#     bash viewers/view_final_masks.sh N10
#
# Source in the original export
#     LC1-Display-Final-Masks-MTw.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Read-only viewer of the exact corrected masks used by extract_intensities.sh.
set -euo pipefail
lc_intensity_paths
# Prefer the mask location and exact source image recorded by extraction.
# Check the recorded hashes so a later edited mask cannot silently be substituted.
exec python3 -c "$(cat <<'PY'
import csv, hashlib, json, os, sys
from pathlib import Path

if len(sys.argv) > 4:
    raise SystemExit("Usage: view_final_masks.sh [N10|sub-004|004]")
out, default_mask = map(Path, sys.argv[1:3])
entity = sys.argv[3] if len(sys.argv) > 3 else "N10"
if entity.isdigit():
    entity = f"sub-{int(entity):03d}"
if entity.lower() == "n10":
    entity = "N10"
# Follow the exact paths recorded when these tables were measured.
if not (out / "manifest.json").is_file():
    raise SystemExit(
        f"No extraction manifest in {out}. Set LC_INTENSITY_OUT to the existing analysis "
        "or run bash intensities/extract_intensities.sh check from the project root."
    )
meta = json.loads((out / "manifest.json").read_text())
maskdir = Path(meta["mask_directory"])
if os.environ.get("LC_INTENSITY_MASKS") and maskdir.resolve() != default_mask.resolve():
    raise SystemExit("Mask override disagrees with extraction manifest")
# Resolve a single registered MTw first echo for the requested subject or N10.
with (out / "image_inventory.csv").open() as f:
    rows = [
        r
        for r in csv.DictReader(f)
        if r["entity"] == entity
        and r["family"] == "SRC"
        and r["contrast"] == "MTw"
        and int(r["echo_number"] or 0) == 1
        and r["status"] == "ready"
    ]
if len(rows) != 1:
    raise SystemExit(f"Expected exactly one ready MTw echo 1 for {entity}; found {len(rows)}")
p = Path(rows[0]["path"])
if not p.is_file():
    raise SystemExit(f"Image missing: {p}")
args = [
    "-s",
    "default",
    "-hc",
    "-izv",
    "-wl",
    "4.086349",
    "-38.37062",
    "-24.5",
    "-xz",
    "1800",
    "-yz",
    "1800",
    "-zz",
    "1800",
    str(p),
    "-ot",
    "volume",
    "-n",
    f"{entity} | MTw echo 01",
]
if entity == "N10":
    args += ["-dr", "750", "950"]
for name, label, rgb in [
    ("GM.nii.gz", "GM", [".15", ".7", ".3"]),
    ("WM.nii.gz", "WM", [".75", ".15", ".85"]),
    ("CSF.nii.gz", "CSF", [".6", ".9", ".15"]),
    ("LC_Ye25.nii.gz", "LC | Ye25 intersect GM", ["1", "0", "0"]),
]:
    p = maskdir / name
    if not p.is_file():
        raise SystemExit(f"Missing mask: {p}")
    if hashlib.sha256(p.read_bytes()).hexdigest() != meta["mask_sha256"].get(name):
        raise SystemExit(f"Mask hash differs from extraction: {p}")
    args += [str(p), "-ot", "mask", "-mc", *rgb, "-t", ".5", "1", "-a", "65", "-n", label]
print(f"Background: {entity} MTw echo 01\nMasks: {maskdir}", flush=True)
exe = os.environ.get("FSLEYES_BIN", "fsleyes")
os.execvp(exe, [exe, *args])
PY
)" "$OUT" "$MASKS" "$@"
