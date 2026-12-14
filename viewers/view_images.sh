#!/usr/bin/env bash
# Select registered subject or group images for FSLeyes.
#
# With no options the script prompts for images and overlays. Use --dry-run to inspect the
# command without launching the viewer.
#
# Example from the project root
#     bash viewers/view_images.sh --subjects 011 --images MTw:1,R1 --masks yes --dry-run
#
# Source in the original export
#     LC2-Interactive-Image-Viewer.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../paths.sh" || exit 1

# Interactive selection from the exact image inventory created by extract_intensities.sh.
set -euo pipefail
lc_intensity_paths
exec python3 -c "$(cat <<'PY'
import argparse, csv, hashlib, json, os, re, shlex, sys
from pathlib import Path
from collections import defaultdict

p = argparse.ArgumentParser(
    description="Display any combination of registered measured AHEAD images in FSLeyes."
)
p.add_argument("--subjects", help="e.g. 004,011,N10 or all (ten subjects; add N10 explicitly)")
p.add_argument(
    "--images",
    help="e.g. MTw:1,PDw:all,R1,MTsat,MT-on or SRC,MPM,LCslab; menu numbers also accepted",
)
p.add_argument("--masks", choices=["yes", "no"], help="Add corrected group-space tissue masks")
p.add_argument(
    "--all-visible", action="store_true", help="Enable all anatomical volumes (default first only)"
)
p.add_argument("--list", action="store_true", help="Print image menu and exit")
p.add_argument(
    "--dry-run", action="store_true", help="Print exact FSLeyes command without opening GUI"
)
a = p.parse_args(sys.argv[2:])
out = Path(sys.argv[1])
# Follow the exact paths recorded when these tables were measured.
if not (out / "manifest.json").is_file():
    raise SystemExit(
        f"No extraction manifest in {out}. Set LC_INTENSITY_OUT to the existing analysis "
        "or run bash intensities/extract_intensities.sh check from the project root."
    )
meta = json.loads((out / "manifest.json").read_text())
subjects = meta["subjects"]
entities = subjects + ["N10"]
rows = list(csv.DictReader((out / "image_inventory.csv").open()))


def key(r):
    return (r["family"], r["contrast"], int(r["echo_number"] or 0))


def label(k):
    return f"{k[0]} | {k[1]}" + (f" echo {k[2]:02d}" if k[2] else "")


order = {"SRC": 0, "MPM": 1, "LCslab": 2}
contrastorder = {
    "MTw": 0,
    "PDw": 1,
    "T1w": 2,
    "R1": 0,
    "R2star": 1,
    "MTsat": 2,
    "PD": 3,
    "MT-on": 0,
    "MT-off": 1,
}
keys = sorted(
    {key(r) for r in rows},
    key=lambda k: (order.get(k[0], 9), contrastorder.get(k[1], 99), k[1], k[2]),
)
lookup = defaultdict(list)
for r in rows:
    lookup[(r["entity"], key(r))].append(r)
print("Available image types (ready images / total entities):")
for i, k in enumerate(keys, 1):
    print(
        f"{i:3d}  {label(k):28s} {sum(any(r['status'] == 'ready' for r in lookup[e, k]) for e in entities)}/{len(entities)}"
    )
if a.list:
    sys.exit(0)


# Accept both the interactive menu and named command-line selections.
def tokens(s):
    return [v for v in re.split(r"[,\s]+", s.strip()) if v]


def uniq(seq):
    return list(dict.fromkeys(seq))


print("\nSubjects:", ", ".join(entities))
raw = (
    a.subjects
    if a.subjects is not None
    else input("Subjects [N10] (e.g. 004,011,N10 or all): ").strip() or "N10"
)
chosen = []
for t in tokens(raw):
    if t.lower() == "all":
        chosen += subjects
        continue
    if t.lower() == "n10":
        t = "N10"
    elif re.fullmatch(r"(?:sub-)?\d+", t, re.I):
        t = f"sub-{int(t.split('-')[-1]):03d}"
    if t not in entities:
        raise SystemExit(f"Unknown subject: {t}")
    chosen.append(t)
chosen = uniq(chosen)
raw = (
    a.images
    if a.images is not None
    else input("Images [MTw:1] (menu numbers, MTw:1,R1,MT-on, or SRC/MPM/LCslab): ").strip()
    or "MTw:1"
)
selected = []
alias = {
    "r1map": "r1",
    "r2*": "r2star",
    "r2starmap": "r2star",
    "pdmap": "pd",
    "mt_on": "mt-on",
    "mt_off": "mt-off",
    "source": "src",
    "slab": "lcslab",
}
for t in tokens(raw):
    if t.isdigit():
        matches = [keys[int(t) - 1]] if 1 <= int(t) <= len(keys) else []
    elif re.fullmatch(r"\d+-\d+", t):
        lo, hi = map(int, t.split("-"))
        matches = keys[lo - 1 : hi] if 1 <= lo <= hi <= len(keys) else []
    else:
        v, sep, echo = t.lower().partition(":")
        v = alias.get(v, v)
        matches = [k for k in keys if v == "all" or v == k[0].lower() or v == k[1].lower()]
        if sep and echo != "all":
            if not echo.isdigit():
                raise SystemExit(f"Invalid echo: {t}")
            matches = [k for k in matches if k[2] == int(echo)]
    if not matches:
        raise SystemExit(f"Unknown image selection: {t}")
    selected += matches
selected = uniq(selected)
if not chosen or not selected:
    raise SystemExit("Nothing selected")
use_masks = (
    a.masks
    if a.masks is not None
    else (input("Display corrected LC/GM/WM/CSF masks? [y/N]: ").strip().lower() or "n")
)
if use_masks not in ("y", "yes", "n", "no"):
    raise SystemExit("Answer yes or no")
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
]
# Collect missing image and grid checks before opening the viewer.
failures = []
count = 0
for e in chosen:
    for k in selected:
        rr = lookup[e, k]
        ready = [r for r in rr if r["status"] == "ready"]
        if len(ready) != 1:
            failures.append(
                f"{e} {label(k)}: "
                + (
                    "; ".join(r["status"] + " " + r.get("detail", "") for r in rr)
                    or "not catalogued"
                )
            )
            continue
        path = Path(ready[0]["path"])
        if not path.is_file():
            failures.append(f"{e} {label(k)}: missing {path}")
            continue
        args += [str(path), "-ot", "volume", "-n", f"{e} | {label(k)}"]
        if e == "N10":
            dr = {
                ("SRC", "MTw", 1): ("750", "950"),
                ("MPM", "R1", 0): (".1", ".75"),
                ("MPM", "R2star", 0): ("0", "50"),
                ("MPM", "MTsat", 0): ("0", ".8"),
                ("MPM", "PD", 0): ("0", "170"),
            }.get(k)
            if dr:
                args += ["-dr", *dr]
        if count and not a.all_visible:
            args += ["-d"]
        count += 1
if failures:
    raise SystemExit(
        "Selection has missing/ambiguous inputs; nothing launched:\n" + "\n".join(failures)
    )
if use_masks in ("yes", "y"):
    maskdir = Path(meta["mask_directory"])
    for name, l, rgb in [
        ("GM.nii.gz", "GM", [".15", ".7", ".3"]),
        ("WM.nii.gz", "WM", [".75", ".15", ".85"]),
        ("CSF.nii.gz", "CSF", [".6", ".9", ".15"]),
        ("LC_Ye25.nii.gz", "LC | Ye25 intersect GM", ["1", "0", "0"]),
    ]:
        path = maskdir / name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != meta[
            "mask_sha256"
        ].get(name):
            raise SystemExit(f"Missing or changed mask: {path}")
        args += [str(path), "-ot", "mask", "-mc", *rgb, "-t", ".5", "1", "-a", "65", "-n", l]
print(
    f"\nSelected {count} image volumes; "
    + (
        "all enabled"
        if a.all_visible
        else "first enabled, others loaded but hidden (toggle in overlay list)."
    ),
    flush=True,
)
if count > 12:
    print("Warning: many full-resolution volumes may consume substantial RAM.", flush=True)
exe = os.environ.get("FSLEYES_BIN", "fsleyes")
if a.dry_run:
    print(shlex.join([exe, *args]))
    sys.exit(0)
os.execvp(exe, [exe, *args])
PY
)" "$OUT" "$@"
