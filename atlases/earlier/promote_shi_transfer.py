#!/usr/bin/env python3
# Review the earlier Shi transfer and threshold change.
#
# Prepare stages the two registered thresholds and a viewer update. The included viewer
# already has that change, so the repeat-promotion guard can stop preparation. Use the
# separate Shi folder for the selected Edlow 03 transfer.
#
# Example from the project root
#     python3 atlases/earlier/promote_shi_transfer.py check
#
# Source in the original export
#     22_Promote-Shi-Edlow-Transfer.py

"""Promote Edlow-transformed Shi probability maps, 0.25/0.35 cuts and displays.

Run on Ohio in the Python environment with numpy and nibabel.

  python promote_shi_transfer.py prepare
  python promote_shi_transfer.py check
  python promote_shi_transfer.py promote            # dry run
  python promote_shi_transfer.py promote --apply    # archive + swap

No ANTs registration happens here. Prerequisite: ten original Shi maps were
already transformed using the verified Edlow->AHEAD transform and stored at
Shi/template/QC_Edlow_to_AHEAD_R1/probabilistic/*_Atlas.nii.gz.

We normalize to probabilities [0,1] and threshold only AFTER registration.
The old registered Shi data and display composites are archived. Raw Shi,
Edlow, and all other atlases are untouched. The existing `shi` display mode
keeps its custom per-tract FSLeyes colormaps; combined views use the original
common_brainstem.lut labels (LL=16, SCPCR=17, SCPCT=18, SCPSC=19, ML=20).

A narrow, backed-up patch to view_atlas_library.sh makes registered overview
show 0.25 + 0.35 instead of 0.35 + stale 0.50. Raw overview remains 0.35/0.50.
This program never edits the display script during prepare/check/dry run.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile

import nibabel as nib
import numpy as np

ROOT_DEFAULT = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
    )
)
TRACTS = (
    ("LL", 16, "shi_ll"),
    ("SCPCR", 17, "shi_scpcr"),
    ("SCPCT", 18, "shi_scpct"),
    ("SCPSC", 19, "shi_scpsc"),
    ("ML", 20, "shi_ml"),
)
CUTS = (0.25, 0.35)
MAP_NAMES = tuple(f"{tract}{side}" for tract, _, _ in TRACTS for side in ("L", "R"))


def fail(message):
    raise RuntimeError(message)


def require_file(path):
    if not path.is_file() or path.stat().st_size == 0:
        fail(f"Missing/empty file: {path}")


def load3(path):
    require_file(path)
    img = nib.load(str(path))
    if len(img.shape) != 3:
        fail(f"Expected 3D NIfTI: {path}, shape={img.shape}")
    return img


def same_grid(a, b, title):
    if a.shape != b.shape or not np.allclose(a.affine, b.affine, atol=1e-4, rtol=0):
        fail(f"Different shape or affine: {title}: {a.shape} vs {b.shape}")


def save_volume(dest, data, ref, dtype, description):
    dest.parent.mkdir(parents=True, exist_ok=True)
    header = ref.header.copy()
    header.set_data_dtype(dtype)
    header["cal_min"] = 0
    header["cal_max"] = 20 if "combined" in description.lower() else 1
    header.set_slope_inter(1, 0)
    header["descrip"] = description[:79].encode("ascii", errors="replace")
    out = nib.Nifti1Image(data, ref.affine, header=header)
    for get, set_ in ((ref.get_qform, out.set_qform), (ref.get_sform, out.set_sform)):
        affine, code = get(coded=True)
        if affine is not None and code:
            set_(affine, int(code))
    nib.save(out, str(dest))


def scratch_array(folder, shape, dtype):
    """Disk-backed array; avoids keeping full 0.5-mm images in memory."""
    fd, name = tempfile.mkstemp(prefix=".shi_work_", suffix=".dat", dir=folder)
    os.close(fd)
    return Path(name), np.memmap(name, mode="w+", dtype=dtype, shape=shape)


def paths(root, display_script):
    shi = root / "atlases/Shi"
    qc = shi / "template/QC_Edlow_to_AHEAD_R1"
    return dict(
        root=root,
        shi=shi,
        qc=qc,
        stage=qc / "prepared_025_035",
        reg=shi / "registered_AHEAD",
        tmpl=shi / "template",
        disp=root / "atlases/0_Display",
        archive=shi / "archive",
        fixed=root.parent
        / "sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii",
        mtw=root / "group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz",
        display_script=display_script,
    )


def check_colors(p):
    lut = p["disp"] / "common_brainstem.lut"
    require_file(lut)
    codes = {}
    for line in lut.read_text().splitlines():
        split = line.split()
        if split:
            try:
                number = int(split[0])
            except ValueError:
                continue
            codes[number] = " ".join(split[4:]) if len(split) >= 5 else ""
    for tract, number, cmap in TRACTS:
        if number not in codes or tract.lower() not in codes[number].lower():
            fail(f"Common LUT must contain label {number} for {tract}: {lut}")
    if not (p["shi"] / "fsleyes_site").is_dir():
        fail(f"Missing established Shi FSLeyes colormap directory: {p['shi'] / 'fsleyes_site'}")
    print("Verified shared anatomical LUT codes 16-20 and Shi custom colormap directory.")


def inspect_inputs(p):
    template = load3(p["tmpl"] / "Shi-raw-template.nii.gz")
    edlow_raw = load3(p["root"] / "atlases/Edlow/template/Edlow-raw-template.nii.gz")
    same_grid(template, edlow_raw, "original Shi and Edlow templates")
    # Stronger than matching headers: original template bytes were already checked by user.
    fixed = load3(p["fixed"])
    mtw = load3(p["mtw"])
    same_grid(fixed, mtw, "AHEAD R1 and N10 MTw")
    transformed = load3(p["qc"] / "Shi-template_AHEAD_QC.nii.gz")
    same_grid(transformed, fixed, "transformed Shi template vs AHEAD R1")
    for name in MAP_NAMES:
        orig = load3(p["shi"] / "raw" / f"{name}_Atlas.nii.gz")
        same_grid(orig, template, f"raw Shi map {name}")
        moved = load3(p["qc"] / "probabilistic" / f"{name}_Atlas.nii.gz")
        same_grid(moved, fixed, f"transformed Shi map {name}")
    print(
        "Verified 10 raw Shi maps on original template and 10 transformed maps on N10/AHEAD grid."
    )
    check_colors(p)
    return fixed


def display_patch(source):
    """Change REGISTERED Shi overview only. Don't alter raw Shi overlays."""
    old = '''  add_combined_label "Shi 0.35 ($version, full)" hidden \\
    "$dir/Shi${prefix}_0.35_combined.nii.gz"
  add_combined_label "Shi 0.50 ($version, full)" hidden \\
    "$dir/Shi${prefix}_0.50_combined.nii.gz"'''
    new = '''  if [[ "$version" == registered ]]; then
    add_combined_label "Shi 0.25 ($version, full)" hidden \\
      "$dir/Shi_0.25_combined.nii.gz"
  else
    add_combined_label "Shi 0.50 ($version, full)" hidden \\
      "$dir/Shi_raw_0.50_combined.nii.gz"
  fi
  add_combined_label "Shi 0.35 ($version, full)" hidden \\
    "$dir/Shi${prefix}_0.35_combined.nii.gz"'''
    if old not in source:
        if new in source:
            fail(
                "Display script has already been patched for Shi 0.25/0.35. Aborting to avoid repeat promotion."
            )
        fail(
            "view_atlas_library.sh layout differs from expected. No changes made. Inspect its add_combined_set function."
        )
    if source.count(old) != 1:
        fail("Ambiguous Shi display block; refusing patch.")
    return source.replace(old, new, 1)


def preflight_patch(p):
    require_file(p["display_script"])
    source = p["display_script"].read_text()
    patched = display_patch(source)
    return patched


def make_heatmap_viewer(p, outfile):
    """Uses exactly the FSLeyes custom color maps referenced by the user's existing launcher."""
    lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        f"ROOT={str(p['root'])!r}",
        'SHI="$ROOT/atlases/Shi"',
        'MAPS="$SHI/registered_AHEAD/probabilistic"',
        'export FSLEYES_SITE_CONFIG_DIR="$SHI/fsleyes_site"',
        'LOW="${1:-0.25}"',
        '[[ "$LOW" == 0.25 || "$LOW" == 0.35 ]] || { echo "Use 0.25 or 0.35" >&2; exit 2; }',
        '[[ -d "$FSLEYES_SITE_CONFIG_DIR" ]] || { echo "Shi custom maps missing" >&2; exit 1; }',
        'command -v fsleyes >/dev/null || { echo "Load the FSL environment" >&2; exit 1; }',
        "args=(-s default -hc -wl 1.939358 -37.965 -20.10426 -xz 2452 -yz 2452 -zz 2452)",
        'MTW="$ROOT/group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"',
        'args+=("$MTW" -n "MTw N10 Average" -ot volume -dr 750 950)',
    ]
    for tract, _, cmap in TRACTS:
        for side in "LR":
            lines.append(f'file="$MAPS/{tract}{side}_AHEAD.nii.gz"')
            lines.append('[[ -s "$file" ]] || { echo "Missing: $file" >&2; exit 1; }')
            lines.append(
                f'args+=("$file" -n "{tract}_{side} (Shi Probability)" -ot volume -cm {cmap} -dr "$LOW" 1 -cr "$LOW" 1 -a 90)'
            )
    lines.append('exec fsleyes "${args[@]}"')
    outfile.write_text("\n".join(lines) + "\n")
    outfile.chmod(0o755)


def make_binary_viewer(p, outfile):
    lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        f"ROOT={str(p['root'])!r}",
        'LOW="${1:-0.35}"',
        '[[ "$LOW" == 0.25 || "$LOW" == 0.35 ]] || { echo "Use 0.25 or 0.35" >&2; exit 2; }',
        'command -v fsleyes >/dev/null || { echo "Load the FSL environment" >&2; exit 1; }',
        'MTW="$ROOT/group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"',
        'IMAGE="$ROOT/atlases/0_Display/full/Shi_${LOW}_combined.nii.gz"',
        'LUT="$ROOT/atlases/0_Display/common_brainstem.lut"',
        "exec fsleyes -s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415 \\",
        '  "$MTW" -n "N10 MTw" -ot volume -dr 750 950 \\',
        '  "$IMAGE" -n "Shi ${LOW} Combined" -ot label -l "$LUT" -a 65',
    ]
    outfile.write_text("\n".join(lines) + "\n")
    outfile.chmod(0o755)


def prepare(p):
    print("PREPARING Shi 0.25/0.35 hard-cut and continuous probability outputs.")
    fixed = inspect_inputs(p)
    # Check BEFORE writing stage, including the narrow viewer patch.
    patched_viewer = preflight_patch(p)
    stage = p["stage"]
    if stage.exists():
        fail(f"Prepared directory already exists; refusing overwrite: {stage}")
    stage.mkdir(parents=True)
    try:
        reg = stage / "registered_AHEAD"
        for folder in ("probabilistic", "binary_0.25", "binary_0.35"):
            (reg / folder).mkdir(parents=True, exist_ok=True)
        (stage / "display_full").mkdir()
        (stage / "template").mkdir()
        (stage / "launchers").mkdir()
        shutil.copy2(
            p["qc"] / "Shi-template_AHEAD_QC.nii.gz", stage / "template/Shi-template_AHEAD.nii.gz"
        )
        (stage / "patched_2026-11-20_display.sh").write_text(patched_viewer)
        (stage / "patched_2026-11-20_display.sh").chmod(p["display_script"].stat().st_mode)
        make_heatmap_viewer(p, stage / "launchers/view_Shi_heatmaps.sh")
        make_binary_viewer(p, stage / "launchers/view_Shi_combined.sh")

        for name in MAP_NAMES:
            source = load3(p["qc"] / "probabilistic" / f"{name}_Atlas.nii.gz")
            prob_path = reg / "probabilistic" / f"{name}_AHEAD.nii.gz"
            probtmp, prob = scratch_array(stage, source.shape, np.float32)
            binary_buffers = {}
            try:
                # Determine whether original ANTs output contains 0..1 probabilities or 0..100 percentages.
                lo, hi = float("inf"), -float("inf")
                for z in range(0, source.shape[2], 8):
                    chunk = np.asarray(source.dataobj[:, :, z : z + 8], dtype=np.float32)
                    if not np.all(np.isfinite(chunk)):
                        fail(f"Nonfinite Shi probability values: {name}")
                    lo, hi = min(lo, float(chunk.min())), max(hi, float(chunk.max()))
                if lo < -1e-4 or hi > 100.0001 or (1.001 < hi < 2.0):
                    fail(f"Invalid or ambiguous probability range [{lo:.6g}, {hi:.6g}]: {name}")
                factor = 100 if hi >= 2.0 else 1
                for cut in CUTS:
                    tmp, buff = scratch_array(stage, source.shape, np.uint8)
                    binary_buffers[cut] = (tmp, buff)
                for z in range(0, source.shape[2], 8):
                    chunk = np.asarray(source.dataobj[:, :, z : z + 8], dtype=np.float32)
                    values = np.clip(chunk / factor, 0, 1)
                    prob[:, :, z : z + 8] = values
                    for cut in CUTS:
                        binary_buffers[cut][1][:, :, z : z + 8] = (values >= cut).astype(np.uint8)
                prob.flush()
                save_volume(
                    prob_path,
                    prob,
                    fixed,
                    np.float32,
                    f"Shi {name} continuous probability, Edlow->AHEAD",
                )
                for cut in CUTS:
                    bpath = reg / f"binary_{cut:.2f}" / f"{name}_AHEAD.nii.gz"
                    binary_buffers[cut][1].flush()
                    save_volume(
                        bpath,
                        binary_buffers[cut][1],
                        fixed,
                        np.uint8,
                        f"Shi {name} thresholded >= {cut:.2f}, AHEAD",
                    )
                print(
                    f"  {name:<8} range={lo:.4g}..{hi:.4g}, scale /{factor} -> continuous + 0.25, 0.35",
                    flush=True,
                )
            finally:
                del prob
                probtmp.unlink(missing_ok=True)
                for tmp, buff in binary_buffers.values():
                    del buff
                    tmp.unlink(missing_ok=True)

        # Use original 11_Build-Display-Atlases label assignment: 5 tract IDs, L then R;
        # overlaps are assigned to the later tract in the LL,SCPCR,SCPCT,SCPSC,ML order.
        for cut in CUTS:
            temp, labels = scratch_array(stage, fixed.shape, np.uint8)
            labels[:] = 0
            overlap_count = 0
            try:
                for tract, label, _ in TRACTS:
                    for side in "LR":
                        name = f"{tract}{side}"
                        binary = load3(reg / f"binary_{cut:.2f}" / f"{name}_AHEAD.nii.gz")
                        for z in range(0, fixed.shape[2], 8):
                            mask = np.asarray(binary.dataobj[:, :, z : z + 8]) > 0.5
                            slab = labels[:, :, z : z + 8]
                            overlap_count += int(np.count_nonzero(mask & (slab != 0)))
                            slab[mask] = label
                labels.flush()
                destination = stage / "display_full" / f"Shi_{cut:.2f}_combined.nii.gz"
                save_volume(
                    destination,
                    labels,
                    fixed,
                    np.uint8,
                    f"Shi {cut:.2f} combined: LL/SCPCR/SCPCT/SCPSC/ML, LUT 16-20",
                )
                print(
                    f"  Built Shi {cut:.2f} combined; overwritten overlaps={overlap_count:,}",
                    flush=True,
                )
            finally:
                del labels
                temp.unlink(missing_ok=True)

        transform_record = p["qc"] / "transform_source.txt"
        transform_source = (
            transform_record.read_text().strip()
            if transform_record.is_file()
            else "not recorded in upstream QC folder"
        )
        meta = {
            "purpose": "Shi 0.25/0.35 with established tract colors",
            "registered_from": str(p["qc"] / "probabilistic"),
            "source_template": str(p["tmpl"] / "Shi-raw-template.nii.gz"),
            "source_registration_template": str(p["qc"] / "Shi-template_AHEAD_QC.nii.gz"),
            "transform_method": "existing Edlow->AHEAD R1 transform, applied upstream during QC",
            "upstream_transform_path": transform_source,
            "interpolation": "Linear during upstream probability registration",
            "probability_thresholds": CUTS,
            "label_ids": {name: code for name, code, _ in TRACTS},
            "custom_heatmap_cmaps": {name: cmap for name, _, cmap in TRACTS},
            "fixed_space": str(p["fixed"]),
            "prepared_at_utc": datetime.now(timezone.utc).isoformat(),
        }
        (stage / "template/registration_manifest.json").write_text(
            json.dumps(meta, indent=2) + "\n"
        )
        print("\nPREPARED, active Shi files untouched:", stage)
        print("Next: python promote_shi_transfer.py check")
    except Exception:
        print("Prepare failed; deleting ONLY incomplete new staging directory.", file=sys.stderr)
        shutil.rmtree(stage, ignore_errors=True)
        raise


def check(p):
    stage = p["stage"]
    if not stage.exists():
        fail(f"No prepared outputs. Run prepare first: {stage}")
    fixed = load3(p["fixed"])
    for name in MAP_NAMES:
        prob = load3(stage / "registered_AHEAD/probabilistic" / f"{name}_AHEAD.nii.gz")
        same_grid(prob, fixed, f"staged probability {name}")
        for cut in CUTS:
            binary = load3(
                stage / "registered_AHEAD" / f"binary_{cut:.2f}" / f"{name}_AHEAD.nii.gz"
            )
            same_grid(binary, fixed, f"staged binary {cut}: {name}")
    for cut in CUTS:
        both = load3(stage / "display_full" / f"Shi_{cut:.2f}_combined.nii.gz")
        same_grid(both, fixed, f"Shi {cut} combined")
        # Only legal Shi tract labels 0,16..20. Check bounded slices to avoid full RAM copy.
        values = set()
        for z in range(0, fixed.shape[2], 8):
            values.update(int(x) for x in np.unique(np.asarray(both.dataobj[:, :, z : z + 8])))
        if not values <= {0, 16, 17, 18, 19, 20}:
            fail(f"Unexpected combined label IDs in {cut}: {values}")
        print(f"  combined Shi_{cut:.2f}: labels {sorted(values)}, grid {both.shape}")
    same_grid(load3(stage / "template/Shi-template_AHEAD.nii.gz"), fixed, "staged Shi T1")
    for viewer in ("view_Shi_heatmaps.sh", "view_Shi_combined.sh"):
        require_file(stage / "launchers" / viewer)
    print(
        "CHECK PASSED: continuous probabilities, 0.25/0.35 binary and combined outputs on AHEAD/N10 grid."
    )
    print("No current Shi registration has been replaced.")


def promotion_paths(p):
    stage = p["stage"]
    old = [
        (p["reg"], Path("registered_AHEAD")),
        (p["tmpl"] / "Shi-template_AHEAD.nii.gz", Path("template/Shi-template_AHEAD.nii.gz")),
        (p["tmpl"] / "transforms", Path("template/transforms")),
        (p["tmpl"] / "registration_manifest.json", Path("template/registration_manifest.json")),
        (p["tmpl"] / "registration.log", Path("template/registration.log")),
        (
            p["disp"] / "full/Shi_0.25_combined.nii.gz",
            Path("0_Display/full/Shi_0.25_combined.nii.gz"),
        ),
        (
            p["disp"] / "full/Shi_0.35_combined.nii.gz",
            Path("0_Display/full/Shi_0.35_combined.nii.gz"),
        ),
        (
            p["disp"] / "full/Shi_0.50_combined.nii.gz",
            Path("0_Display/full/Shi_0.50_combined.nii.gz"),
        ),
        (p["disp"] / "Shi_0.25_combined.nii.gz", Path("0_Display/legacy/Shi_0.25_combined.nii.gz")),
        (p["disp"] / "Shi_0.35_combined.nii.gz", Path("0_Display/legacy/Shi_0.35_combined.nii.gz")),
        (p["disp"] / "Shi_0.50_combined.nii.gz", Path("0_Display/legacy/Shi_0.50_combined.nii.gz")),
        (p["shi"] / "view_Shi_heatmaps.sh", Path("view_Shi_heatmaps.sh")),
        (p["shi"] / "view_Shi_combined.sh", Path("view_Shi_combined.sh")),
        (p["display_script"], Path("project/view_atlas_library.sh")),
    ]
    # Preserve ancillary outputs of earlier independently-fitted Shi registration.
    for path in sorted(p["tmpl"].glob("*for_registration.nii*")):
        old.append((path, Path("template") / path.name))
    new = [
        (stage / "registered_AHEAD", p["reg"]),
        (stage / "template/Shi-template_AHEAD.nii.gz", p["tmpl"] / "Shi-template_AHEAD.nii.gz"),
        (stage / "template/registration_manifest.json", p["tmpl"] / "registration_manifest.json"),
        (
            stage / "display_full/Shi_0.25_combined.nii.gz",
            p["disp"] / "full/Shi_0.25_combined.nii.gz",
        ),
        (
            stage / "display_full/Shi_0.35_combined.nii.gz",
            p["disp"] / "full/Shi_0.35_combined.nii.gz",
        ),
        (stage / "launchers/view_Shi_heatmaps.sh", p["shi"] / "view_Shi_heatmaps.sh"),
        (stage / "launchers/view_Shi_combined.sh", p["shi"] / "view_Shi_combined.sh"),
        (stage / "patched_2026-11-20_display.sh", p["display_script"]),
    ]
    return old, new


def promote(p, apply):
    check(p)
    # Validate patch against current display again in case user modified it since prepare.
    required_patch = preflight_patch(p)
    staged_patch = (p["stage"] / "patched_2026-11-20_display.sh").read_text()
    if required_patch != staged_patch:
        fail("Display script changed after prepare; refusing promotion. No changes made.")
    old, new = promotion_paths(p)
    print("\nOLD Shi files to ARCHIVE:")
    for src, rel in old:
        if src.exists():
            print(f"  {src} -> archive/<timestamp>/{rel}")
    print("\nNEW Shi files to INSTALL:")
    for src, dst in new:
        require_file(src) if src.is_file() else (
            None if src.is_dir() else fail(f"Missing staged output: {src}")
        )
        print(f"  {dst}")
    if not apply:
        print("\nDRY RUN. To archive old Shi and promote, add --apply.")
        return
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    archive = p["archive"] / f"{stamp}_previous_shi_independent_registration"
    if archive.exists():
        fail(f"Archive name exists: {archive}")
    archived, installed = [], []
    try:
        archive.mkdir(parents=True)
        for src, rel in old:
            if src.exists():
                dst = archive / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(src), str(dst))
                archived.append((src, dst))
        for src, dst in new:
            if dst.exists():
                fail(f"Active target exists, refusing overwrite: {dst}")
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(src), str(dst))
            installed.append((src, dst))
        (archive / "PROMOTION_SUCCESS.txt").write_text(
            "Shi independent registration archived; promoted Edlow-derived AHEAD QC maps, "
            "0.25/0.35 thresholds, registered display overlays, and backed-up 2026-11-20 display script.\n"
        )
    except Exception:
        print("ERROR DURING PROMOTION. Attempting to restore files.", file=sys.stderr)
        for src, dst in reversed(installed):
            if dst.exists():
                src.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(dst), str(src))
        for src, backup in reversed(archived):
            if backup.exists():
                src.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(backup), str(src))
        raise
    print("\nPROMOTED Shi successfully. Old registration archived:", archive)
    print("Open FSLeyes (from your project directory):")
    print(
        "  bash atlases/earlier/view_atlas_library.sh atlases registered     # registered Shi 0.25/0.35"
    )
    print("  bash atlases/earlier/view_atlas_library.sh atlas-maps shi 0.25")
    print("  bash atlases/earlier/view_atlas_library.sh atlas-maps shi 0.35")
    print(
        "  bash atlases/earlier/view_atlas_library.sh shi 0.25          # original tract-color heatmaps"
    )
    print("  bash " + str(p["shi"] / "view_Shi_heatmaps.sh") + " 0.25")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command", choices=("prepare", "check", "promote"))
    ap.add_argument(
        "--apply", action="store_true", help="Actually archive/install, only with promote."
    )
    ap.add_argument("--root", type=Path, default=ROOT_DEFAULT)
    ap.add_argument(
        "--display-script",
        type=Path,
        default=Path(__file__).resolve().parent / "view_atlas_library.sh",
    )
    args = ap.parse_args()
    if args.apply and args.command != "promote":
        ap.error("--apply is only meaningful with promote")
    p = paths(args.root.expanduser().resolve(), args.display_script.expanduser().resolve())
    if args.command == "prepare":
        prepare(p)
    elif args.command == "check":
        check(p)
    else:
        promote(p, args.apply)


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, ValueError, FileNotFoundError, OSError) as exc:
        print("ERROR:", exc, file=sys.stderr)
        sys.exit(1)
