#!/usr/bin/env python3
# Review replacement of an earlier Edlow registration with the rigid result.
#
# Requires the QC template and both label maps. The default checks prerequisites. Only
# --apply archives and changes installed products. Keep both display builders beside this
# file.
#
# Example from the project root
#     python3 atlases/earlier/promote_edlow_rigid.py
#
# Source in the original export
#     16_Promote-Edlow-Rigid.py

"""Archive the old Edlow SyN registration and promote the AHEAD-R1 rigid QC result.

Runs on Ohio under your Nighres/Python environment (numpy+nibabel required).
The rigid QC template and TWO QC label maps must already exist.

    python promote_edlow_rigid.py                 # preflight, no changes
    python promote_edlow_rigid.py --apply         # archive and promote

The original Edlow raw/ folder and other atlases are never changed.
Old data are archived under atlases/Edlow/archive/<timestamp>_before_R1_rigid/.
This also rebuilds both Edlow combined display files for view_atlas_library.sh.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

ROOT = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
    )
)
ANT = ROOT / "atlases"
ED = ANT / "Edlow"
TMPL = ED / "template"
REG = ED / "registered_AHEAD"
QC = TMPL / "QC_registration" / "AHEAD_R1_rigid"
QCLABELS = QC / "labels"
DISP = ANT / "0_Display"
PROJECT = Path(__file__).resolve().parent
FIXED = Path(
    (
        os.environ.get("LC_BIDS_ROOT", "/data/pt_03187/data/in_vivo/bids")
        + "/derivatives/LORAKS/derivatives/nighres/sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii"
    )
)
MTW = ROOT / "group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"

NEEDED = {
    "AHEAD R1 reference": FIXED,
    "N10 MTw reference": MTW,
    "Rigid QC template": QC / "Edlow-template_rigid_QC.nii.gz",
    "Rigid transform": QC / "Edlow_R1_0GenericAffine.mat",
    "Rigid QC brainstem labels": QCLABELS / "AAN_Brainstem_rigid_QC.nii.gz",
    "Rigid QC LC labels": QCLABELS / "AAN_LC_rigid_QC.nii.gz",
    "Old registered Edlow directory": REG,
    "Old registered template": TMPL / "Edlow-template_AHEAD.nii.gz",
    "Edlow original LUT": REG / "Edlow_AAN.lut",
    "Edlow registered-overlay builder": PROJECT / "build_registered_overlays.py",
    "LC-only overlay builder": PROJECT / "build_display_library.py",
}

# Left side: installed location; right side: path inside new archive.
BACKUP = [
    (REG, Path("registered_AHEAD")),
    (TMPL / "Edlow-template_AHEAD.nii.gz", Path("template/Edlow-template_AHEAD.nii.gz")),
    (TMPL / "transforms", Path("template/transforms")),
    (TMPL / "registration_manifest.json", Path("template/registration_manifest.json")),
    (TMPL / "registration.log", Path("template/registration.log")),
    (
        TMPL / "Edlow-moving_1mm_for_registration.nii.gz",
        Path("template/Edlow-moving_1mm_for_registration.nii.gz"),
    ),
    (
        TMPL / "N10_MTw_fixed_1mm_for_registration.nii.gz",
        Path("template/N10_MTw_fixed_1mm_for_registration.nii.gz"),
    ),
    (DISP / "full/Edlow_combined.nii.gz", Path("0_Display/full/Edlow_combined.nii.gz")),
    (DISP / "full/LC/Edlow_LC.nii.gz", Path("0_Display/full/LC/Edlow_LC.nii.gz")),
    # Legacy paths, if present, also need to be updated so no stale Edlow overlay survives.
    (DISP / "Edlow_combined.nii.gz", Path("0_Display/Edlow_combined.nii.gz")),
    (DISP / "LC/Edlow_LC.nii.gz", Path("0_Display/LC/Edlow_LC.nii.gz")),
]


def die(message: str) -> None:
    raise RuntimeError(message)


def load_module(path: Path, alias: str):
    spec = importlib.util.spec_from_file_location(alias, path)
    if spec is None or spec.loader is None:
        die(f"Cannot load atlas builder: {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_grids():
    import numpy as np
    import nibabel as nib

    reference = nib.load(str(FIXED))
    mtw = nib.load(str(MTW))
    if reference.shape != mtw.shape or not np.allclose(reference.affine, mtw.affine, atol=1e-4):
        die("AHEAD R1 and N10 MTw grids differ. Do not promote until resolved.")
    for title, file in [
        ("Rigid template", QC / "Edlow-template_rigid_QC.nii.gz"),
        ("Brainstem labels", QCLABELS / "AAN_Brainstem_rigid_QC.nii.gz"),
        ("LC labels", QCLABELS / "AAN_LC_rigid_QC.nii.gz"),
    ]:
        image = nib.load(str(file))
        if image.shape != reference.shape or not np.allclose(
            image.affine, reference.affine, atol=1e-4
        ):
            die(f"{title} is NOT on the AHEAD R1/MTw grid: {file}")
    print(f"Validated template and both label grids: {reference.shape}, AHEAD R1 == N10 MTw")


def preflight():
    current_manifest = TMPL / "registration_manifest.json"
    if current_manifest.exists():
        try:
            description = json.loads(current_manifest.read_text()).get("registration_method", "")
            if "rigid-only ANTs MI to AHEAD Target 0" in str(description):
                die(
                    "Edlow already appears to have the AHEAD R1 rigid registration promoted. "
                    "Do not rerun; inspect the existing files."
                )
        except json.JSONDecodeError:
            pass
    missing = [(name, path) for name, path in NEEDED.items() if not path.exists()]
    if missing:
        problems = "\n".join(f"  - {name}: {path}" for name, path in missing)
        die(
            "Cannot promote; missing prerequisite(s):\n"
            + problems
            + "\n\nIf the QC labels are missing, first create them with antsApplyTransforms "
            "(GenericLabel interpolation) as described with this script."
        )
    check_grids()
    print("\nOLD Edlow items that will be archived (if present):")
    for src, rel in BACKUP:
        if src.exists():
            print(f"  {src}  ->  archive/<timestamp>/{rel}")
    print("\nNEW files that will retain the SAME display paths:")
    for path in [
        TMPL / "Edlow-template_AHEAD.nii.gz",
        REG / "AAN_Brainstem_AHEAD.nii.gz",
        REG / "AAN_LC_AHEAD.nii.gz",
        DISP / "full/Edlow_combined.nii.gz",
        DISP / "full/LC/Edlow_LC.nii.gz",
    ]:
        print("  " + str(path))


def prepare_stage(staging: Path):
    """Build and validate new outputs BEFORE touching installed data."""
    regstage = staging / "atlases/Edlow/registered_AHEAD"
    tmplstage = staging / "template"
    dispstage = staging / "display"
    regstage.mkdir(parents=True)
    tmplstage.mkdir(parents=True)
    dispstage.mkdir(parents=True)

    shutil.copy2(
        QCLABELS / "AAN_Brainstem_rigid_QC.nii.gz", regstage / "AAN_Brainstem_AHEAD.nii.gz"
    )
    shutil.copy2(QCLABELS / "AAN_LC_rigid_QC.nii.gz", regstage / "AAN_LC_AHEAD.nii.gz")
    shutil.copy2(REG / "Edlow_AAN.lut", regstage / "Edlow_AAN.lut")
    shutil.copy2(QC / "Edlow-template_rigid_QC.nii.gz", tmplstage / "Edlow-template_AHEAD.nii.gz")
    (tmplstage / "transforms").mkdir()
    shutil.copy2(
        QC / "Edlow_R1_0GenericAffine.mat",
        tmplstage / "transforms/Edlow_to_AHEAD_R1_rigid_0GenericAffine.mat",
    )

    record = {
        "atlas": "Edlow",
        "registration_method": "rigid-only ANTs MI to AHEAD Target 0 (candidate R1)",
        "fixed_image": str(FIXED),
        "moving_image": str(ED / "template/Edlow-raw-template.nii.gz"),
        "transform": str(TMPL / "transforms/Edlow_to_AHEAD_R1_rigid_0GenericAffine.mat"),
        "registered_template": str(TMPL / "Edlow-template_AHEAD.nii.gz"),
        "label_interpolation": "GenericLabel",
        "registered_labels": [
            str(REG / "AAN_Brainstem_AHEAD.nii.gz"),
            str(REG / "AAN_LC_AHEAD.nii.gz"),
        ],
        "qc_source": str(QC),
        "status": "Promoted from visual QC; landmark-based quantitative validation still recommended",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
    }
    (tmplstage / "registration_manifest.json").write_text(json.dumps(record, indent=2) + "\n")

    registered_builder = load_module(
        NEEDED["Edlow registered-overlay builder"], "_edlow_reg_builder"
    )
    lc_builder = load_module(NEEDED["LC-only overlay builder"], "_edlow_lc_builder")
    print(
        "\nBuilding new registered Edlow combined overlay (shared color label IDs)...", flush=True
    )
    registered_builder.build_edlow(staging, dispstage)
    print("Building LC-only overlay from the new Edlow combined map...", flush=True)
    (dispstage / "LC").mkdir(exist_ok=True)
    ok = lc_builder.extract_only_lc(
        dispstage / "Edlow_combined.nii.gz", dispstage / "LC/Edlow_LC.nii.gz", True
    )
    if not ok:
        die("Could not build new Edlow LC-only display overlay")

    for required in [
        regstage / "AAN_Brainstem_AHEAD.nii.gz",
        regstage / "AAN_LC_AHEAD.nii.gz",
        dispstage / "Edlow_combined.nii.gz",
        dispstage / "LC/Edlow_LC.nii.gz",
    ]:
        if not required.is_file() or required.stat().st_size == 0:
            die(f"Staging failed: {required}")
    print("New Edlow outputs built and validated before the old data were moved.")


def promote(staging: Path):
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    archive = ED / "archive" / f"{stamp}_before_R1_rigid"
    if archive.exists():
        die(f"Archive destination already exists: {archive}")

    # Installed outputs use precisely the paths expected by the existing FSLeyes script.
    installs = [
        (staging / "atlases/Edlow/registered_AHEAD", REG),
        (staging / "template/Edlow-template_AHEAD.nii.gz", TMPL / "Edlow-template_AHEAD.nii.gz"),
        (staging / "template/transforms", TMPL / "transforms"),
        (staging / "template/registration_manifest.json", TMPL / "registration_manifest.json"),
        (staging / "display/Edlow_combined.nii.gz", DISP / "full/Edlow_combined.nii.gz"),
        (staging / "display/LC/Edlow_LC.nii.gz", DISP / "full/LC/Edlow_LC.nii.gz"),
    ]
    # If pre-existing legacy paths were used, update those too.
    legacy = [
        (
            DISP / "Edlow_combined.nii.gz",
            staging / "legacy/Edlow_combined.nii.gz",
            staging / "display/Edlow_combined.nii.gz",
        ),
        (
            DISP / "LC/Edlow_LC.nii.gz",
            staging / "legacy/Edlow_LC.nii.gz",
            staging / "display/LC/Edlow_LC.nii.gz",
        ),
    ]
    for target, tmp, source in legacy:
        if target.exists():
            tmp.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, tmp)
            installs.append((tmp, target))

    archived = []
    installed = []
    try:
        for src, relative in BACKUP:
            if not src.exists():
                continue
            dest = archive / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists():
                die(f"Unexpected archive name collision: {dest}")
            os.replace(src, dest)
            archived.append((src, dest))
        for prepared, dest in installs:
            if dest.exists():
                die(f"Unexpected destination exists during install: {dest}")
            dest.parent.mkdir(parents=True, exist_ok=True)
            os.replace(prepared, dest)
            installed.append(dest)
    except Exception:
        print(
            "\nERROR: Swap interrupted. Attempting to restore original Edlow files...",
            file=sys.stderr,
        )
        for dest in reversed(installed):
            if dest.is_dir():
                shutil.rmtree(dest)
            else:
                dest.unlink(missing_ok=True)
        for original, backup in reversed(archived):
            original.parent.mkdir(parents=True, exist_ok=True)
            os.replace(backup, original)
        raise

    (archive / "promotion_summary.json").write_text(
        json.dumps(
            {
                "archive": str(archive),
                "promoted_to": str(REG),
                "new_registration": "Edlow rigid to AHEAD R1",
                "registered_label_files": ["AAN_Brainstem_AHEAD.nii.gz", "AAN_LC_AHEAD.nii.gz"],
                "display_combined": str(DISP / "full/Edlow_combined.nii.gz"),
                "display_lc": str(DISP / "full/LC/Edlow_LC.nii.gz"),
                "backed_up_paths": [str(original) for original, _ in archived],
            },
            indent=2,
        )
        + "\n"
    )
    print("\nSUCCESS: Edlow rigid registration promoted to expected paths.")
    print("Original Edlow registration safely archived under:", archive)
    print(
        "Your existing view_atlas_library.sh registered/compare/all commands can remain unchanged."
    )
    print("IMPORTANT: Close and reopen FSLeyes to reload updated image files.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--apply", action="store_true", help="Actually archive and replace the Edlow registration"
    )
    args = ap.parse_args()
    preflight()
    if not args.apply:
        print(
            "\nDRY RUN ONLY: no files have been changed. To perform the swap, rerun with --apply."
        )
        return
    with tempfile.TemporaryDirectory(prefix=".edlow_rigid_promotion_stage_", dir=ED) as folder:
        staging = Path(folder)
        prepare_stage(staging)
        promote(staging)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
