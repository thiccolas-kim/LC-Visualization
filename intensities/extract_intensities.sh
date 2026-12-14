#!/usr/bin/env bash
# Measure four tissue masks across individual subjects and the N10 images.
#
# Check validates inputs without publishing tables. Run creates a new intensity_analysis
# directory with CSVs, coverage warnings and a manifest. QC reads an existing run.
#
# Run from the host shell. Processing uses the Nighres container.
#
# Example from the project root
#     bash intensities/extract_intensities.sh check
#
# Source in the original export
#     84_LC-Extract-Tissue-Intensities.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../paths.sh" || exit 1

# Read-only extraction from registered AHEAD images; writes CSVs in a new directory.
set -euo pipefail
ROOT=$LC_DISPLAY_ROOT
lc_intensity_paths
CONTAINER=$NIGHRES_CONTAINER
mode=${1:-check}
case "$mode" in
  help | -h | --help)
    echo "Usage: $0 check | run | run --allow-missing | qc"; exit 0
    ;;
  qc)
    [[ -s "$OUT/manifest.json" ]] || {
      echo "Missing $OUT/manifest.json" >&2; exit 1
    }
    cat "$OUT/manifest.json"; exit 0
    ;;
  check | run) ;;
  *)
    echo 'Use check, run or qc' >&2; exit 2
    ;;
esac
shift || true
[[ $# == 0 || ($# == 1 && "$1" == --allow-missing && "$mode" == run) ]] || {
  echo 'Invalid arguments' >&2; exit 2
}
[[ -f "$CONTAINER" ]] || {
  echo "Missing container: $CONTAINER" >&2; exit 1
}
if command -v singularity >/dev/null; then RUNTIME=singularity; elif command -v apptainer >/dev/null; then RUNTIME=apptainer; else
  echo 'Missing Singularity/Apptainer' >&2; exit 1
fi
"$RUNTIME" exec --bind "$ROOT:$ROOT" "$CONTAINER" python3 -u - "$ROOT" "$MASKS" "$OUT" "$mode" "$@" <<'PY'
import sys, re, json, csv, hashlib, math, tempfile, shutil
from pathlib import Path
from datetime import datetime, timezone
from collections import defaultdict
import numpy as np
import nibabel as nib

root, maskdir, out = map(Path, sys.argv[1:4])
mode = sys.argv[4]
allow_missing = "--allow-missing" in sys.argv[5:]
base = root / "group_averages"
subjects = ["sub-%03d" % i for i in (4, 9, 11, 12, 13, 14, 15, 16, 17, 19)]
entities = subjects + ["N10"]
tissues = {"LC": "LC_Ye25.nii.gz", "GM": "GM.nii.gz", "WM": "WM.nii.gz", "CSF": "CSF.nii.gz"}
expected_counts = {"LC": 277, "GM": 4615, "WM": 6816, "CSF": 2748}
map_alias = {
    "r1map": "R1",
    "r1": "R1",
    "r2starmap": "R2star",
    "r2star": "R2star",
    "mtsat": "MTsat",
    "pdmap": "PD",
    "pd": "PD",
}


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def stem(p):
    return re.sub(r"\.nii(?:\.gz)?$", "", p.name)


def niis(d):
    if not d.is_dir():
        return []
    return sorted(p for p in d.iterdir() if p.is_file() and re.search(r"\.nii(?:\.gz)?$", p.name))


def canon_map(s):
    return map_alias.get(s.lower(), s)


def ksort(k):
    return (("SRC", "MPM", "LCslab").index(k[0]), k[1], k[2])


def kname(k):
    return f"{k[0]}/{k[1]}" + (f"/echo-{k[2]:02d}" if k[2] else "")


def keycols(k):
    return dict(family=k[0], contrast=k[1], echo_number=k[2] or "")


def write_csv(p, rows, fields):
    with p.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def read3(p):
    im = nib.load(str(p))
    if len(im.shape) != 3:
        raise ValueError(f"Expected 3D image: {p}, shape {im.shape}")
    if not np.isfinite(im.affine).all() or abs(np.linalg.det(im.affine[:3, :3])) < 1e-10:
        raise ValueError(f"Invalid affine: {p}")
    if int(im.header["sform_code"]) == 0 and int(im.header["qform_code"]) == 0:
        raise ValueError(f"No coded spatial transform: {p}")
    return im


# Confirm exact approved mask version, not the old 12-voxel WM mask.
meta = json.loads((maskdir / "manifest.json").read_text())
if meta.get("class_mapping") != {"GM": 2, "WM": 4, "CSF": 1}:
    raise ValueError("Wrong mask version: expected GM=2, WM=4, CSF=1")
source = meta.get("source", {})
if (
    source.get("channels") != ["R1", "R2star", "MTsat", "PD"]
    or source.get("branch") != "raw (no N4)"
):
    raise ValueError("Unexpected FCM provenance")
ref = read3(maskdir / tissues["LC"])
masks = {}
mask_hash = {}
for t, name in tissues.items():
    p = maskdir / name
    im = read3(p)
    a = np.asanyarray(im.dataobj)
    if (
        im.shape != ref.shape
        or not np.allclose(im.affine, ref.affine, atol=1e-4, rtol=0)
        or not np.all(np.isin(a, [0, 1]))
    ):
        raise ValueError(f"Invalid mask: {p}")
    masks[t] = a.astype(bool)
    n = int(masks[t].sum())
    if n != expected_counts[t]:
        raise ValueError(
            f"{t}: expected approved {expected_counts[t]} voxels, found {n}; inspect mask version"
        )
    mask_hash[name] = sha(p)
if np.any(np.stack(list(masks.values())).sum(0) > 1):
    raise ValueError("Masks overlap")
vol = abs(float(np.linalg.det(ref.affine[:3, :3])))
if not np.isclose(vol, 0.125, atol=1e-5) or not np.allclose(
    nib.affines.voxel_sizes(ref.affine), 0.5, atol=1e-4, rtol=0
):
    raise ValueError("Expected 0.5 mm isotropic N10 masks")
coords = np.argwhere(np.logical_or.reduce(list(masks.values())))
labels = np.zeros(ref.shape, dtype=np.uint8)
for i, t in enumerate(tissues, 1):
    labels[masks[t]] = i
roi_labels = labels[tuple(coords.T)]
print("Approved masks:", maskdir, "| counts:", expected_counts, "| overlap: 0")

# Catalog actual registered data. Never traverse backup or unrelated derivatives.
# Group-average filenames establish additional map names and echo numbers.
catalog = defaultdict(list)
unclassified = []


def add(ent, k, p):
    if p.resolve() not in [q.resolve() for q in catalog[ent, k]]:
        catalog[ent, k].append(p)


def group_file(p, family, contrast=None):
    s = stem(p)
    m = re.fullmatch(r"(.+)_N10_mean", s, re.I)
    if not m:
        return
    tag = m[1]
    if family == "SRC":
        x = re.fullmatch(r"(MTw|PDw|T1w)_echo-(\d+)", tag, re.I)
        if x and x[1].lower() == contrast.lower():
            add("N10", ("SRC", contrast, int(x[2])), p)
        else:
            unclassified.append(str(p))
    elif family == "MPM":
        if canon_map(tag).lower() == canon_map(contrast).lower():
            add("N10", ("MPM", canon_map(contrast), 0), p)
        else:
            unclassified.append(str(p))
    else:
        x = re.fullmatch(r"LCslab_mt-(on|off)", tag, re.I)
        if x:
            add("N10", ("LCslab", "MT-" + x[1].lower(), 0), p)
        else:
            unclassified.append(str(p))


for c in ("MTw", "PDw", "T1w"):
    for p in niis(base / "SRC" / c / "N10"):
        group_file(p, "SRC", c)
mpm_base = base / "MPM"
if mpm_base.is_dir():
    for d in sorted(mpm_base.iterdir()):
        if d.is_dir():
            for p in niis(d / "N10"):
                group_file(p, "MPM", d.name)
for p in niis(base / "LCslab" / "N10"):
    group_file(p, "LCslab")


def subject_file(ent, p, family, contrast=None):
    s = stem(p)
    prefix = ent + "_ses-02_"
    suffix = "_align-ahead_def-img"
    if not s.startswith(prefix) or not s.endswith(suffix):
        return
    body = s[len(prefix) : -len(suffix)]
    if family == "SRC":
        m = re.search(r"(?:^|_)acq-(MTw|PDw|T1w)(?:_|$)", body, re.I)
        e = re.search(r"(?:^|_)echo-(\d+)(?:_|$)", body)
        if m and e and m[1].lower() == contrast.lower() and "_part-mag_" in "_" + body + "_":
            add(ent, ("SRC", contrast, int(e[1])), p)
        else:
            unclassified.append(str(p))
    elif family == "MPM":
        if canon_map(body).lower() == canon_map(contrast).lower():
            add(ent, ("MPM", canon_map(contrast), 0), p)
        else:
            unclassified.append(str(p))
    else:
        m = re.search(r"(?:^|_)mt-(on|off)(?:_|$)", body, re.I)
        if m:
            add(ent, ("LCslab", "MT-" + m[1].lower(), 0), p)
        else:
            unclassified.append(str(p))


for sub in subjects:
    anat = root / sub / "ses-02" / "anat"
    ahead = anat / "AHEAD"
    for c in ("MTw", "PDw", "T1w"):
        for p in niis(ahead / c):
            subject_file(sub, p, "SRC", c)
    d = ahead / "MPM"
    if d.is_dir():
        for subdir in sorted(d.iterdir()):
            if subdir.is_dir():
                for p in niis(subdir):
                    subject_file(sub, p, "MPM", subdir.name)
        # Prefer per-map subdirectories. Keep all ties in the same tier for QC.
        nested = {key for (entity, key), hits in catalog.items() if entity == sub and hits}
        for p in niis(d):
            body = re.sub(
                r"_align-ahead_def-img$",
                "",
                re.sub(r"^" + re.escape(sub + "_ses-02_"), " ", stem(p)).lstrip(),
            )
            if ("MPM", canon_map(body), 0) not in nested:
                subject_file(sub, p, "MPM", body)
    for p in niis(ahead / "LCslab"):
        subject_file(sub, p, "LCslab")
    # Only use a legacy flat anat path if the same key is absent in AHEAD.
    modern_keys = {k for (e, k), v in catalog.items() if e == sub and v}
    for p in niis(anat):
        s = stem(p)
        match = re.search(r"_acq-(MTw|PDw|T1w)_", s, re.I)
        if match:
            c = next(x for x in ("MTw", "PDw", "T1w") if x.lower() == match[1].lower())
            em = re.search(r"_echo-(\d+)_", s)
            if em and ("SRC", c, int(em[1])) not in modern_keys:
                subject_file(sub, p, "SRC", c)
        elif "LCslab" in s:
            m = re.search(r"_mt-(on|off)_", s, re.I)
            if m and ("LCslab", "MT-" + m[1].lower(), 0) not in modern_keys:
                subject_file(sub, p, "LCslab")
        else:
            body = re.sub(
                r"_align-ahead_def-img$",
                "",
                re.sub(r"^" + re.escape(sub + "_ses-02_"), " ", s).lstrip(),
            )
            if body.lower() in map_alias and ("MPM", canon_map(body), 0) not in modern_keys:
                subject_file(sub, p, "MPM", body)

keys = {k for e, k in catalog}
keys.update(("MPM", c, 0) for c in ("R1", "R2star", "MTsat", "PD"))
keys.update(("LCslab", c, 0) for c in ("MT-on", "MT-off"))
keys.update(("SRC", "MTw", i) for i in range(1, 5))
# At minimum require echo 1 of all three source contrasts and fill any gaps in discovered echo sequences.
for c in ("MTw", "PDw", "T1w"):
    mx = max([k[2] for k in keys if k[:2] == ("SRC", c)] + [1])
    keys.update(("SRC", c, i) for i in range(1, mx + 1))
keys = sorted(keys, key=ksort)


# Integer offsets and axis permutations are permitted when physical centers agree.
# Map mask centers to each image grid. Reject off-grid sampling instead of interpolating.
def image_indices(im):
    transform = np.linalg.solve(im.affine, ref.affine)
    A = transform[:3, :3]
    b = transform[:3, 3]
    ar = np.rint(A)
    br = np.rint(b)
    if not (
        np.allclose(A, ar, atol=1e-5, rtol=0)
        and np.allclose(b, br, atol=1e-3, rtol=0)
        and np.all(np.sum(abs(ar), axis=0) == 1)
        and np.all(np.sum(abs(ar), axis=1) == 1)
    ):
        raise ValueError(f"Not the same voxel-center lattice; transform={transform.tolist()}")
    ij = (coords @ ar.T + br).astype(np.int64)
    good = np.all((ij >= 0) & (ij < np.array(im.shape)), axis=1)
    return ij, good


def echo_metadata(p, k):
    if k[0] != "SRC":
        return "", "", ""
    side = p.with_name(stem(p) + ".json")
    if not side.is_file():
        return "", "", "No matching JSON sidecar"
    try:
        v = json.loads(side.read_text()).get("EchoTime")
        if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and v > 0:
            return float(v) * 1000, str(side), ""
        return "", str(side), "EchoTime absent or invalid"
    except Exception as e:
        return "", str(side), f"Sidecar error: {e}"


# Validate the entire image inventory before computing any tissue statistics.
inventory = []
entries = []
issues = []
for k in keys:
    for ent in entities:
        candidates = catalog.get((ent, k), [])
        row = dict(
            entity=ent,
            **keycols(k),
            path="",
            status="",
            detail="",
            echo_time_ms="",
            echo_time_source="",
        )
        if not candidates:
            row.update(status="missing", detail="No matching registered image")
        elif len(candidates) > 1:
            row.update(status="ambiguous", detail=" | ".join(map(str, candidates)))
        else:
            p = candidates[0]
            row["path"] = str(p)
            try:
                im = read3(p)
                ij, g = image_indices(im)
                if not g.any():
                    raise ValueError("No ROI voxel centers inside image")
                te, side, note = echo_metadata(p, k)
                row.update(
                    status="ready",
                    detail=f"{int(g.sum())}/{len(g)} ROI voxel centers in FOV"
                    + ("; " + note if note else ""),
                    echo_time_ms=te,
                    echo_time_source=side,
                )
                entries.append((ent, k, p, te, side))
            except Exception as e:
                row.update(status="geometry_error", detail=str(e))
        inventory.append(row)
        if row["status"] != "ready":
            issues.append(row)
for k in keys:
    ok = sum(
        r["status"] == "ready"
        for r in inventory
        if (r["family"], r["contrast"], int(r["echo_number"] or 0)) == k
    )
    print(f"{kname(k):30s} {ok:2d}/11 images ready")
for r in issues:
    print(
        "ISSUE:",
        r["entity"],
        r["family"],
        r["contrast"],
        r["echo_number"],
        r["status"],
        r["detail"],
    )
for p in unclassified:
    print("UNCLASSIFIED registered/group image (not silently measured):", p)
print(
    f"Preflight: {len(entries)} ready, {len(issues)} issues, {len(unclassified)} unclassified files"
)
if mode == "check":
    print("Read-only preflight; no output written.")
    sys.exit(1 if issues or unclassified else 0)
# Missing images can be explicitly tolerated; ambiguous or wrong geometry always stop.
if any(r["status"] != "missing" for r in issues) or unclassified:
    raise ValueError("Resolve ambiguous, geometry-error or unclassified files before run")
if issues and not allow_missing:
    raise ValueError(
        "Missing inputs; review check output. Use run --allow-missing only if intentional."
    )
if not entries:
    raise ValueError("No measurable images")
if out.exists() or out.is_symlink():
    raise FileExistsError(f"Refusing to overwrite {out}; choose a new LC_INTENSITY_OUT")


# Read only the image region spanning the reference masks.
def sample(p):
    im = read3(p)
    ij, inside = image_indices(im)
    vals = np.full(len(coords), np.nan, dtype=np.float64)
    if inside.any():
        ii = ij[inside]
        lo = ii.min(0)
        hi = ii.max(0) + 1
        crop = np.asarray(
            im.dataobj[tuple(slice(int(a), int(b)) for a, b in zip(lo, hi))], dtype=np.float64
        )
        vals[inside] = crop[tuple((ii - lo).T)]
    return vals, inside


def stats(x):
    if not len(x):
        return dict(
            mean_intensity="", sd_voxel="", median_intensity="", min_intensity="", max_intensity=""
        )
    return dict(
        mean_intensity=float(x.mean()),
        sd_voxel=float(x.std(ddof=1)) if len(x) > 1 else "",
        median_intensity=float(np.median(x)),
        min_intensity=float(x.min()),
        max_intensity=float(x.max()),
    )


rows = []
for n, (ent, k, p, te, side) in enumerate(entries, 1):
    print(f"[{n}/{len(entries)}] {ent} {kname(k)}", flush=True)
    vals, inside = sample(p)
    for i, t in enumerate(tissues, 1):
        sel = roi_labels == i
        v = vals[sel]
        fin = np.isfinite(v)
        nonzero = fin & (v != 0)
        # For magnitude signal, zero/negative is not usable signal. Quantitative
        # map zeros and negatives may be real; retain finite values and expose
        # nonzero-only sensitivity result rather than hiding them.
        valid = fin if k[0] == "MPM" else fin & (v > 0)
        nmask = int(sel.sum())
        nvalid = int(valid.sum())
        zero = int((fin & (v == 0)).sum())
        neg = int((fin & (v < 0)).sum())
        flags = []
        if nvalid < nmask:
            flags.append("incomplete_valid_coverage")
        if zero:
            flags.append("zero_values_present")
        if neg:
            flags.append("negative_values_present")
        if not nvalid:
            flags.append("empty_valid_roi")
        if nvalid / nmask < 0.95:
            flags.append("coverage_below_95_percent")
        rows.append(
            dict(
                entity=ent,
                entity_type="group_image" if ent == "N10" else "subject",
                **keycols(k),
                echo_time_ms=te,
                tissue=t,
                **stats(v[valid]),
                mean_finite_including_zero=float(v[fin].mean()) if fin.any() else "",
                mean_finite_nonzero=float(v[nonzero].mean()) if nonzero.any() else "",
                mask_voxels=nmask,
                in_fov_voxels=int(inside[sel].sum()),
                finite_voxels=int(fin.sum()),
                valid_voxels=nvalid,
                zero_voxels=zero,
                negative_voxels=neg,
                valid_percent=100 * nvalid / nmask,
                mask_volume_mm3=nmask * vol,
                valid_volume_mm3=nvalid * vol,
                qc_flags=";".join(flags),
                source_path=str(p),
                echo_time_source=side,
            )
        )

# Equal-weight group summaries; no pooling of voxels across people.
# Keep between-subject variability separate from spatial variability in the N10 image.
by = defaultdict(list)
n10 = {}
for r in rows:
    k = (r["family"], r["contrast"], int(r["echo_number"] or 0), r["tissue"])
    if r["entity"] == "N10":
        n10[k] = r
    else:
        by[k].append(r)
summary = []
relative = []
for k in keys:
    for t in tissues:
        kk = (*k, t)
        allr = by[kk]
        usable = [r for r in allr if r["mean_intensity"] != ""]
        # Provide both all usable subjects and a >=95% coverage sensitivity summary.
        high = [r for r in usable if r["valid_percent"] >= 95]
        a = np.array([r["mean_intensity"] for r in usable])
        b = np.array([r["mean_intensity"] for r in high])
        g = n10.get(kk, {})
        sd = float(a.std(ddof=1)) if len(a) > 1 else ""
        tes = [r["echo_time_ms"] for r in usable if r["echo_time_ms"] != ""]
        te = tes[0] if len(tes) == len(usable) and tes and max(tes) - min(tes) < 1e-6 else ""
        summary.append(
            dict(
                **keycols(k),
                tissue=t,
                echo_time_ms_if_all_subjects_agree=te,
                subjects_expected=len(subjects),
                subjects_with_mean=len(a),
                subject_mean=float(a.mean()) if len(a) else "",
                subject_sd=sd,
                subject_sem=sd / math.sqrt(len(a)) if sd != "" else "",
                subjects_95pct_coverage=len(b),
                subject_mean_95pct_coverage=float(b.mean()) if len(b) else "",
                N10_image_mean=g.get("mean_intensity", ""),
                N10_image_sd_voxel=g.get("sd_voxel", ""),
                N10_valid_percent=g.get("valid_percent", ""),
                subjects_included=";".join(r["entity"] for r in usable),
            )
        )
# Optional within-image ratios and contrasts for plotting arbitrary-unit source images.
lookup = {(r["entity"], r["family"], r["contrast"], r["echo_number"], r["tissue"]): r for r in rows}
for ent, k, p, te, side in entries:
    a = lookup[(ent, k[0], k[1], k[2] or "", "LC")]
    for t in ("GM", "WM", "CSF"):
        b = lookup[(ent, k[0], k[1], k[2] or "", t)]
        l = a["mean_intensity"]
        r = b["mean_intensity"]
        good = l != "" and r != "" and r != 0
        relative.append(
            dict(
                entity=ent,
                entity_type=a["entity_type"],
                **keycols(k),
                echo_time_ms=te,
                reference=t,
                LC_mean=l,
                reference_mean=r,
                LC_minus_reference=l - r if l != "" and r != "" else "",
                LC_over_reference=l / r if good else "",
                LC_relative_percent=100 * (l - r) / r if good else "",
                LC_valid_percent=a["valid_percent"],
                reference_valid_percent=b["valid_percent"],
            )
        )

out.parent.mkdir(parents=True, exist_ok=True)
# Publish only after all tables and the manifest are complete.
lock = out.parent / ("." + out.name + ".lock")
lock.mkdir()
stage = None
try:
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage = Path(tempfile.mkdtemp(prefix="." + out.name + ".", dir=out.parent))
    write_csv(stage / "image_inventory.csv", inventory, list(inventory[0]))
    write_csv(stage / "intensities_long.csv", rows, list(rows[0]))
    for name, predicate in [
        ("subject_intensities.csv", lambda r: r["entity_type"] == "subject"),
        ("N10_image_intensities.csv", lambda r: r["entity_type"] == "group_image"),
        ("source_echo_intensities.csv", lambda r: r["family"] == "SRC"),
        ("MPM_intensities.csv", lambda r: r["family"] == "MPM"),
        ("LCslab_intensities.csv", lambda r: r["family"] == "LCslab"),
        ("coverage_warnings.csv", lambda r: bool(r["qc_flags"])),
    ]:
        write_csv(stage / name, [r for r in rows if predicate(r)], list(rows[0]))
    write_csv(stage / "group_summary.csv", summary, list(summary[0]))
    write_csv(stage / "LC_relative_contrast.csv", relative, list(relative[0]))
    manifest = dict(
        created_utc=datetime.now(timezone.utc).isoformat(),
        mask_directory=str(maskdir),
        mask_manifest_sha256=sha(maskdir / "manifest.json"),
        mask_sha256=mask_hash,
        mask_counts=expected_counts,
        mask_affine=ref.affine.tolist(),
        mask_shape=list(ref.shape),
        pairwise_overlap_voxels=0,
        subjects=subjects,
        group_image_label="N10",
        images_measured=len(entries),
        missing_images=issues,
        measurement_rows=len(rows),
        coverage_warning_rows=sum(bool(r["qc_flags"]) for r in rows),
        intensity_policy="Source and slab: finite positive samples. MPM: all finite samples including zero and negative; report nonzero-only sensitivity and counts. No interpolation, N4, or normalization. Out-of-FOV samples excluded.",
        group_summary_policy="Equal weight per subject with available mean, separate >=95% coverage summary; N10 spatial mean separate. SD_voxel is sample spatial SD, not subject-level uncertainty.",
        echo_time_policy="Only matching registered NIfTI JSON EchoTime in seconds, converted to ms; blank otherwise; never inferred from echo index.",
        inputs=[
            dict(
                entity=e,
                **keycols(k),
                path=str(p),
                size_bytes=p.stat().st_size,
                mtime_ns=p.stat().st_mtime_ns,
            )
            for e, k, p, te, side in entries
        ],
        caveats=[
            "Tissue masks are group-space operational reference masks, not subject-specific segmentations.",
            "MPM intensities used for FCM mask selection; descriptive comparisons are selection-dependent.",
            "Source signal intensity is in arbitrary units and may differ by subject scaling.",
            "N10 image cohort membership and averaging weights are not independently validated by this script.",
        ],
    )
    (stage / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    stage.rename(out)
finally:
    if stage is not None and stage.exists():
        shutil.rmtree(stage)
    lock.rmdir()
print("Saved:", out, "| rows:", len(rows))
PY
