#!/usr/bin/env bash
# Look up tissue values and reproduce the plotted cohort summaries.
#
# Read the extraction tables. Use --list to browse available images, --details for coverage
# and --relative for source or slab contrast.
#
# Example from the project root
#     bash intensities/query_intensities.sh MTw 1 --relative
#
# Source in the original export
#     LC3-Query-Intensity-Values.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../paths.sh" || exit 1

# Query extract_intensities.sh CSVs; reproduce Jupyter Figures 1–3 complete-case statistics.
set -euo pipefail
lc_intensity_paths
exec python3 -c "$(cat <<'PY'
import argparse, csv, json, math, re, statistics, sys
from pathlib import Path
from collections import defaultdict

p = argparse.ArgumentParser(
    description="Look up exact subject ROI means and reproduce Figure 1–3 cohort statistics from extract_intensities.sh CSVs."
)
p.add_argument("image", nargs="*", help="e.g. MTw 1, MTw:1, R1, MT-on, or menu number")
p.add_argument(
    "--coverage",
    type=float,
    default=95,
    help="Minimum valid voxel percentage (default 95; matches notebook)",
)
p.add_argument(
    "--details",
    action="store_true",
    help="Also print within-mask voxel SD, valid coverage and voxel counts for each subject/tissue",
)
p.add_argument(
    "--relative",
    action="store_true",
    help="Also reproduce Figure 4 subject-level relative contrast for SRC or LCslab",
)
p.add_argument("--list", action="store_true", help="Show image menu only")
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
tissues = ["LC", "GM", "WM", "CSF"]
if not 0 <= a.coverage <= 100:
    p.error("coverage must be 0–100")


def num(v):
    try:
        return float(v)
    except (ValueError, TypeError):
        return math.nan


def key(r):
    return (r["family"], r["contrast"], int(r["echo_number"] or 0))


def label(k):
    return f"{k[0]} | {k[1]}" + (f" echo {k[2]:02d}" if k[2] else "")


rows = list(csv.DictReader((out / "intensities_long.csv").open()))
lookup = {}
for r in rows:
    k = (r["entity"], key(r), r["tissue"])
    if k in lookup:
        raise SystemExit(f"Duplicate CSV measurement: {k}")
    lookup[k] = r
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
print("Available images:")
for i, k in enumerate(keys, 1):
    print(f"{i:3d}  {label(k)}")
if a.list:
    sys.exit(0)
raw = (
    " ".join(a.image).strip()
    if a.image
    else input("\nImage (e.g. MTw 1, R1, MT-on, or menu number): ").strip()
)
if raw.isdigit():
    chosen = [keys[int(raw) - 1]] if 1 <= int(raw) <= len(keys) else []
else:
    token = re.sub(r"\s+", " ", raw.strip().lower())
    token = re.sub(r"\s*[: ]\s*(?:echo[- ]*)?(\d+)$", r":\1", token)
    v, sep, echo = token.partition(":")
    v = {
        "r1map": "r1",
        "r2*": "r2star",
        "r2starmap": "r2star",
        "pdmap": "pd",
        "mt_on": "mt-on",
        "mt_off": "mt-off",
    }.get(v, v)
    chosen = [
        k for k in keys if k[1].lower() == v and (not sep or (echo.isdigit() and k[2] == int(echo)))
    ]
if len(chosen) != 1:
    raise SystemExit(
        "Select one image (for source images specify echo, e.g. MTw 1). Matches: "
        + ", ".join(map(label, chosen))
    )
k = chosen[0]
family, contrast, echo = k


# Apply the same coverage and finite-value tests as the plotting notebook.
def good(e, kk, t, positive=False):
    r = lookup.get((e, kk, t), {})
    val = num(r.get("mean_intensity"))
    cov = num(r.get("valid_percent"))
    return math.isfinite(val) and cov >= a.coverage and (not positive or val > 0)


def value(e, kk, t):
    return num(lookup.get((e, kk, t), {}).get("mean_intensity"))


# Replicate notebook Figure 1: infer echo set after filtering within contrast.
# Figure 2 and 3: complete across all four maps / both conditions respectively.
if family == "SRC":
    required = [
        kk
        for kk in keys
        if kk[:2] == k[:2] and any(good(e, kk, t) for e in subjects for t in tissues)
    ]
    fig = "Figure 1"
    rule = "all tissues and all retained echoes of " + contrast
elif family == "MPM" and contrast in ("R1", "R2star", "MTsat", "PD"):
    required = [("MPM", c, 0) for c in ("R1", "R2star", "MTsat", "PD")]
    fig = "Figure 2"
    rule = "all four MPM maps and all four tissues"
elif family == "LCslab" and contrast in ("MT-on", "MT-off"):
    required = [("LCslab", c, 0) for c in ("MT-on", "MT-off")]
    fig = "Figure 3"
    rule = "both slab conditions and all four tissues"
else:
    required = [k]
    fig = "Acquisition-only (not in Figures 1–3)"
    rule = "all four tissues in selected image"
# Use a common set of subjects across the conditions plotted together.
included = [
    e for e in subjects if k in required and all(good(e, kk, t) for kk in required for t in tissues)
]
excluded = [e for e in subjects if e not in included]


def fmt(v):
    if isinstance(v, (int, float)):
        return f"{v:.6g}" if math.isfinite(v) else "NA"
    return str(v)


def table(headers, data):
    rr = [[fmt(v) for v in row] for row in data]
    w = [max([len(str(h))] + [len(r[i]) for r in rr]) for i, h in enumerate(headers)]

    def line(r):
        return "  ".join(
            str(v).ljust(w[i]) if i == 0 else str(v).rjust(w[i]) for i, v in enumerate(r)
        )

    print(line(headers))
    print("  ".join("-" * v for v in w))
    for r in rr:
        print(line(r))


def stat_rows(groups):
    result = []
    for name, vals in groups:
        n = len(vals)
        sd = statistics.stdev(vals) if n >= 2 else math.nan
        result.append(
            [
                name,
                n,
                statistics.mean(vals) if n else math.nan,
                sd,
                sd / math.sqrt(n) if n >= 2 else math.nan,
                statistics.median(vals) if n else math.nan,
                min(vals) if n else math.nan,
                max(vals) if n else math.nan,
            ]
        )
    return result


print("\n" + "=" * 74)
print(label(k))
print(f"{fig} | Coverage >= {a.coverage:g}% | Complete-case rule: {rule}")
print(f"Included: {len(included)}/{len(subjects)} | " + (", ".join(included) or "none"))
if excluded:
    print("Excluded: " + ", ".join(excluded))
if len(included) < 2:
    print("WARNING: notebook would not plot this cohort (fewer than two complete subjects).")
print("\nIndividual subject ROI means (excluded subjects shown for QC only):")
table(
    ["Subject", *tissues, "In figure"],
    [[e, *[value(e, k, t) for t in tissues], "yes" if e in included else "no"] for e in subjects],
)
print("\nAcross-subject statistics (only included subjects; sample SD, ddof=1):")
table(
    ["Tissue", "n", "Mean", "SD", "SEM", "Median", "Min", "Max"],
    stat_rows((t, [value(e, k, t) for e in included]) for t in tissues),
)
print("\nN10 group-average IMAGE (separate; not used in above means/SD):")
table(
    ["Tissue", "Mean", "Voxel SD", "Coverage %"],
    [
        [
            t,
            value("N10", k, t),
            num(lookup.get(("N10", k, t), {}).get("sd_voxel")),
            num(lookup.get(("N10", k, t), {}).get("valid_percent")),
        ]
        for t in tissues
    ],
)
if a.details:
    print("\nWithin-mask voxel statistics (not between-subject SD):")
    tab = []
    for e in subjects + ["N10"]:
        for t in tissues:
            r = lookup.get((e, k, t), {})
            tab.append(
                [
                    e + " " + t,
                    num(r.get("mean_intensity")),
                    num(r.get("sd_voxel")),
                    num(r.get("median_intensity")),
                    num(r.get("min_intensity")),
                    num(r.get("max_intensity")),
                    num(r.get("valid_percent")),
                    num(r.get("valid_voxels")),
                    num(r.get("mask_voxels")),
                ]
            )
    table(
        [
            "Subject/tissue",
            "Mean",
            "Voxel SD",
            "Median",
            "Min",
            "Max",
            "Valid %",
            "Valid vox",
            "Mask vox",
        ],
        tab,
    )
# Relative contrast is calculated per subject before summarizing the cohort.
if a.relative:
    if family not in ("SRC", "LCslab"):
        print("\nFigure 4 does not include MPM maps.")
    else:
        cs = ("MTw", "PDw", "T1w") if family == "SRC" else ("MT-on", "MT-off")
        required4 = [
            kk
            for kk in keys
            if kk[0] == family
            and kk[1] in cs
            and any((e, kk, t) in lookup for e in subjects for t in tissues)
        ]
        if set(kk[1] for kk in required4) != set(cs):
            raise SystemExit("Figure 4: missing acquisition")
        inc4 = [
            e
            for e in subjects
            if k in required4 and all(good(e, kk, t, True) for kk in required4 for t in tissues)
        ]
        refs = tissues[1:]
        rel = lambda e, t: 100 * (value(e, k, "LC") - value(e, k, t)) / value(e, k, t)
        print(
            f"\nFigure 4 | Relative LC contrast (%) | Complete subjects across {family}: {len(inc4)}"
        )
        if len(inc4) < 2:
            print("WARNING: notebook would not plot this cohort.")
        table(
            ["Subject", *["LC vs " + t for t in refs]],
            [[e, *[rel(e, t) for t in refs]] for e in inc4],
        )
        table(
            ["Reference", "n", "Mean %", "SD", "SEM", "Median", "Min", "Max"],
            stat_rows((t, [rel(e, t) for e in inc4]) for t in refs),
        )
print("\nSource:", out / "intensities_long.csv")
print(
    "Values displayed to six significant digits; statistics computed at full CSV precision. No image remeasurement or file modification."
)
PY
)" "$OUT" "$@"
