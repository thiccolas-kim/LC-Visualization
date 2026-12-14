#!/usr/bin/env python3
# Test an earlier rigid-initialized Edlow SyN refinement.
#
# Prepare the anatomical ROI and review the generated ANTs job. Check evaluates labels and
# Jacobians. Archive and promotion require explicit --apply.
#
# Example from the project root
#     python3 atlases/earlier/compare_edlow_syn.py check
#
# Source in the original export
#     18_Edlow-Brainstem-SyN.py

"""Edlow -> AHEAD R1: conservative brainstem-focused SyN QC + reversible promotion.

Ohio workflow (run from this script directory with NiBabel, NumPy and SciPy):
  python compare_edlow_syn.py archive-similarity             # preview
  python compare_edlow_syn.py archive-similarity --apply     # moves ONLY similarity QC
  python compare_edlow_syn.py prepare

Inspect ROI in FSL (FSL environment):
  bash /data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni/atlases/Edlow/template/QC_registration/AHEAD_R1_SyN/view_ROI.sh

Run ANTs registration (SCWRAP ants latest):
  bash /data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni/atlases/Edlow/template/QC_registration/AHEAD_R1_SyN/run_SyN_QC.sh

Back in nibabel Python, then FSL:
  python compare_edlow_syn.py check
  bash /data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni/atlases/Edlow/template/QC_registration/AHEAD_R1_SyN/view_SyN_vs_rigid.sh

ONLY if anatomy/LC labels and deformation QC are acceptable:
  python compare_edlow_syn.py promote             # preview
  python compare_edlow_syn.py promote --apply     # archives active rigid + swaps in SyN

Important:
- archive-similarity moves ONLY the unpromoted AHEAD_R1_similarity QC directory
  into Edlow/archive/<stamp>_experimental_similarity_registration/.
- 'prepare', 'run', and 'check' do not alter the currently promoted rigid Edlow.
- 'promote --apply' archives active rigid under
  Edlow/archive/<stamp>_intermediate_rigid_body_registration/ and replaces
  ONLY expected active Edlow/0_Display paths. No other atlas files are touched.
- The mask is an approximate ellipsoid in mm world coordinates, NOT a segmented
  brainstem. It restricts METRIC SAMPLING only; it does NOT mathematically
  confine the deformation to the brainstem. Inspect the Jacobian and boundaries.
- ANTs Composite.h5 includes the initialization transform, so apply ONLY this
  composite to original moving images / atlas labels (never append rigid again).
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import importlib.util
import json
import os
from pathlib import Path
import shlex
import shutil
import tempfile
import sys

import numpy as np
import nibabel as nib
from nibabel.processing import resample_to_output

ROOT = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
    )
)
ED = ROOT / "atlases/Edlow"
ATLAS = ROOT / "atlases"
T = ED / "template"
RAW = ED / "raw"
REG = ED / "registered_AHEAD"
DISP = ATLAS / "0_Display"
ARCHIVE = ED / "archive"
SIM_QC = T / "QC_registration/AHEAD_R1_similarity"
RIGID_QC = T / "QC_registration/AHEAD_R1_rigid"
QC = T / "QC_registration/AHEAD_R1_SyN"
PROJECT = Path(__file__).resolve().parent
FIXED = ROOT.parent / "sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii"
MTW = ROOT / "group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
MOVING = T / "Edlow-raw-template.nii.gz"
RIGID_FINAL = T / "transforms/Edlow_to_AHEAD_R1_rigid_0GenericAffine.mat"
RIGID_FALLBACK = RIGID_QC / "Edlow_R1_0GenericAffine.mat"
SRC_BS = RAW / "AAN_Brainstem_MNI152_1mm_v2p0.nii"
SRC_LC = RAW / "AAN_LC_MNI152_1mm_v2p0.nii"
INIT = QC / "initial_promoted_rigid.mat"
F1 = QC / "AHEAD_R1_fixed_1mm_QC.nii.gz"
M1 = QC / "Edlow_T1_moving_1mm_QC.nii.gz"
MASK = QC / "brainstem_focus_ROI_1mm_QC.nii.gz"
PREFIX = QC / "Edlow_SyN_"
COMPOSITE = QC / "Edlow_SyN_Composite.h5"
SYN_TEMPLATE = QC / "Edlow-template_SyN_QC.nii.gz"
SYN_BS = QC / "labels/AAN_Brainstem_SyN_QC.nii.gz"
SYN_LC = QC / "labels/AAN_LC_SyN_QC.nii.gz"
FIELD = QC / "Edlow_SyN_full_transform_displacement_1mm_QC.nii.gz"
JAC = QC / "Edlow_SyN_Jacobian_1mm_QC.nii.gz"

BACKUPS = [
    (REG, Path("registered_AHEAD")),
    (T / "Edlow-template_AHEAD.nii.gz", Path("template/Edlow-template_AHEAD.nii.gz")),
    (T / "transforms", Path("template/transforms")),
    (T / "registration_manifest.json", Path("template/registration_manifest.json")),
    (T / "registration.log", Path("template/registration.log")),
    (
        T / "Edlow-moving_1mm_for_registration.nii.gz",
        Path("template/Edlow-moving_1mm_for_registration.nii.gz"),
    ),
    (
        T / "N10_MTw_fixed_1mm_for_registration.nii.gz",
        Path("template/N10_MTw_fixed_1mm_for_registration.nii.gz"),
    ),
    (RIGID_QC, Path("QC_registration/AHEAD_R1_rigid")),
    (DISP / "full/Edlow_combined.nii.gz", Path("0_Display/full/Edlow_combined.nii.gz")),
    (DISP / "full/LC/Edlow_LC.nii.gz", Path("0_Display/full/LC/Edlow_LC.nii.gz")),
    (DISP / "Edlow_combined.nii.gz", Path("0_Display/Edlow_combined.nii.gz")),
    (DISP / "LC/Edlow_LC.nii.gz", Path("0_Display/LC/Edlow_LC.nii.gz")),
]


def need(paths):
    missing = [str(p) for p in paths if not p.is_file() or p.stat().st_size == 0]
    if missing:
        raise RuntimeError("Required file(s) missing or empty:\n  " + "\n  ".join(missing))


def same_grid(a, b, desc):
    a = nib.load(str(a)) if isinstance(a, Path) else a
    b = nib.load(str(b)) if isinstance(b, Path) else b
    if a.shape != b.shape or not np.allclose(a.affine, b.affine, rtol=0, atol=1e-4):
        raise RuntimeError(f"Grid mismatch: {desc}: {a.shape} vs {b.shape}")
    return a


def baseline_is_rigid():
    manifest = T / "registration_manifest.json"
    need(
        [
            manifest,
            T / "Edlow-template_AHEAD.nii.gz",
            REG / "AAN_Brainstem_AHEAD.nii.gz",
            REG / "AAN_LC_AHEAD.nii.gz",
        ]
    )
    data = json.loads(manifest.read_text())
    method = str(data.get("registration_method", "")).lower()
    if "rigid" not in method or any(
        s in method for s in ("similarity", "syn", "nonlinear", "deform")
    ):
        raise RuntimeError(
            f"Active Edlow does not appear to be the promoted rigid result: {method!r}. Refusing action."
        )
    init = RIGID_FINAL if RIGID_FINAL.is_file() else RIGID_FALLBACK
    need([init])
    return init


def stamp_dir(suffix):
    return ARCHIVE / (datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "_" + suffix)


def archive_similarity(apply):
    baseline_is_rigid()
    if not SIM_QC.is_dir():
        existing = sorted(
            ARCHIVE.glob(
                "*_experimental_similarity_registration/QC_registration/AHEAD_R1_similarity"
            )
        )
        if existing:
            print("Similarity experiment already archived:")
            for x in existing:
                print(" ", x)
            return
        raise RuntimeError(f"Similarity QC directory not found: {SIM_QC}")
    need(
        [
            SIM_QC / "Edlow_similarity_0GenericAffine.mat",
            SIM_QC / "Edlow-template_similarity_QC.nii.gz",
            SIM_QC / "labels/AAN_LC_similarity_QC.nii.gz",
        ]
    )
    dstroot = stamp_dir("experimental_similarity_registration")
    dest = dstroot / "QC_registration/AHEAD_R1_similarity"
    if dest.exists() or dstroot.exists():
        raise RuntimeError(f"Archive destination already exists: {dstroot}")
    print("MOVE (not copy):")
    print(" ", SIM_QC)
    print("   ->", dest)
    print(
        "Active rigid template, transforms, registered labels, and display overlays WILL NOT change."
    )
    if not apply:
        print("DRY RUN. Use: python compare_edlow_syn.py archive-similarity --apply")
        return
    dest.parent.mkdir(parents=True, exist_ok=False)
    try:
        os.replace(SIM_QC, dest)
        (dstroot / "ARCHIVE_NOTE.json").write_text(
            json.dumps(
                {
                    "type": "unpromoted experimental similarity registration",
                    "source": str(SIM_QC),
                    "archived_at": datetime.now(timezone.utc).isoformat(),
                    "active_registration_unchanged": True,
                    "note": "Original scripts inside this archive may contain absolute paths to their former QC directory.",
                },
                indent=2,
            )
            + "\n"
        )
    except BaseException:
        if dest.exists() and not SIM_QC.exists():
            os.replace(dest, SIM_QC)
        raise
    print("ARCHIVED:", dest)


def make_mask(fixed, center, radii):
    shape, aff = fixed.shape, fixed.affine
    vol = np.zeros(shape, dtype=np.uint8)
    jj = np.arange(shape[1], dtype=float)[:, None]
    kk = np.arange(shape[2], dtype=float)[None, :]
    for i in range(shape[0]):
        x = aff[0, 0] * i + aff[0, 1] * jj + aff[0, 2] * kk + aff[0, 3]
        y = aff[1, 0] * i + aff[1, 1] * jj + aff[1, 2] * kk + aff[1, 3]
        z = aff[2, 0] * i + aff[2, 1] * jj + aff[2, 2] * kk + aff[2, 3]
        vol[i] = (
            ((x - center[0]) / radii[0]) ** 2
            + ((y - center[1]) / radii[1]) ** 2
            + ((z - center[2]) / radii[2]) ** 2
        ) <= 1
    if int(np.count_nonzero(vol)) < 1000:
        raise RuntimeError("ROI covers too few voxels; review center/radii in world mm.")
    tissue = np.asarray(fixed.dataobj)[vol != 0]
    coverage = float(np.mean(np.isfinite(tissue) & (np.abs(tissue) > 1e-6)))
    print(f"ROI: {int(np.count_nonzero(vol)):,} voxels, {coverage:.1%} nonzero fixed intensity")
    if coverage < 0.15:
        raise RuntimeError(
            "ROI does not sufficiently overlap AHEAD anatomy. Adjust before running ANTs."
        )
    nib.save(nib.Nifti1Image(vol, aff), str(MASK))


def cmd(args):
    return shlex.join([str(x) for x in args])


def prepare(center, radii):
    init = baseline_is_rigid()
    need([FIXED, MTW, MOVING, SRC_BS, SRC_LC])
    same_grid(FIXED, MTW, "R1/N10 MTw")
    if any(p.exists() for p in (COMPOSITE, SYN_TEMPLATE, FIELD, JAC, SYN_BS, SYN_LC)):
        raise RuntimeError("SyN QC output exists; refusing to overwrite existing experiment.")
    QC.mkdir(parents=True, exist_ok=True)
    (QC / "labels").mkdir(exist_ok=True)
    fixed = nib.load(str(FIXED))
    moving = nib.load(str(MOVING))
    if len(fixed.shape) != 3 or len(moving.shape) != 3:
        raise RuntimeError("Expected 3D images")
    if F1.exists() or M1.exists() or MASK.exists() or INIT.exists():
        raise RuntimeError(f"Preparation files already present in {QC}. Refusing to overwrite.")
    print("Preparing R1 fixed / Edlow T1 moving on 1-mm grids...", flush=True)
    ref = resample_to_output(fixed, voxel_sizes=(1, 1, 1), order=1)
    mov = resample_to_output(moving, voxel_sizes=(1, 1, 1), order=1)
    nib.save(ref, str(F1))
    nib.save(mov, str(M1))
    make_mask(ref, center, radii)
    shutil.copy2(init, INIT)
    (QC / "experiment.json").write_text(
        json.dumps(
            {
                "purpose": "R1 rigid initialized, brainstem metric focused, regularized SyN QC",
                "fixed_full_resolution": str(FIXED),
                "moving_native": str(MOVING),
                "init_rigid_source": str(init),
                "init_rigid_copy": str(INIT),
                "ROI_center_mm": center,
                "ROI_radii_mm": radii,
                "ROI_is_ellipsoid_not_segmentation": True,
                "ROI_limits_metric_not_warp_domain": True,
                "SyN_parameters": "SyN[0.05,3,1]",
                "registration_voxel_size_mm": 1.0,
                "transform_for_labels": "Composite.h5 (includes initial rigid)",
                "rigid_is_active_through_QC": True,
                "created_utc": datetime.now(timezone.utc).isoformat(),
            },
            indent=2,
        )
        + "\n"
    )

    regcmd = [
        "antsRegistration",
        "-d",
        "3",
        "--float",
        "1",
        "--write-composite-transform",
        "1",
        "--output",
        f"[{PREFIX}]",
        "--initial-moving-transform",
        str(INIT),
        "--interpolation",
        "Linear",
        "--winsorize-image-intensities",
        "[0.005,0.995]",
        "--use-histogram-matching",
        "0",
        "--random-seed",
        "12345",
        "--masks",
        f"[{MASK},NULL]",
        "--transform",
        "SyN[0.05,3,1]",
        "--metric",
        f"MI[{F1},{M1},1,32,Regular,0.5]",
        "--convergence",
        "[70x50x30x10,1e-6,10]",
        "--shrink-factors",
        "8x4x2x1",
        "--smoothing-sigmas",
        "3x2x1x0vox",
        "--verbose",
        "1",
    ]
    log = QC / "SyN_registration.log"
    lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        "# Enter ANTs with SCWRAP ants latest; existing active Edlow is untouched.",
        'for tool in antsRegistration antsApplyTransforms CreateJacobianDeterminantImage; do command -v "$tool" >/dev/null || { echo "Missing ANTs command: $tool" >&2; exit 1; }; done',
        f"test -s {shlex.quote(str(INIT))}",
        f'[[ ! -e {shlex.quote(str(COMPOSITE))} ]] || {{ echo "SyN transform exists; refusing overwrite" >&2; exit 1; }}',
        "export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=4",
        'echo "Running conservative brainstem-focused SyN QC. Active Edlow remains rigid."',
        f'{cmd(regcmd)} > {shlex.quote(str(log))} 2>&1 || {{ echo "Registration failed; inspect {log}" >&2; exit 1; }}',
        f'test -s {shlex.quote(str(COMPOSITE))} || {{ echo "Missing Composite.h5 after registration; inspect {log}" >&2; exit 1; }}',
    ]
    items = [
        (MOVING, SYN_TEMPLATE, "Linear"),
        (SRC_BS, SYN_BS, "GenericLabel"),
        (SRC_LC, SYN_LC, "GenericLabel"),
    ]
    for source, output, inter in items:
        args = [
            "antsApplyTransforms",
            "-d",
            "3",
            "-i",
            source,
            "-r",
            FIXED,
            "-t",
            COMPOSITE,
            "-n",
            inter,
            "-o",
            output,
        ]
        lines.append(f"{cmd(args)} >> {shlex.quote(str(log))} 2>&1")
        lines.append(f"test -s {shlex.quote(str(output))}")
    # Compose the complete rigid+SyN transform on the 1-mm fixed grid for QC.
    lines.append(
        f"{cmd(['antsApplyTransforms', '-d', '3', '-i', M1, '-r', F1, '-t', COMPOSITE, '-o', f'[{FIELD},1]'])} >> {shlex.quote(str(log))} 2>&1"
    )
    lines.append(f"test -s {shlex.quote(str(FIELD))}")
    lines.append(
        f"{cmd(['CreateJacobianDeterminantImage', '3', FIELD, JAC, '0', '1'])} >> {shlex.quote(str(log))} 2>&1"
    )
    lines.append(f"test -s {shlex.quote(str(JAC))}")
    lines += [
        'echo "SyN QC complete. Active rigid registration unchanged."',
        f"echo {shlex.quote('Next: python compare_edlow_syn.py check')}",
    ]
    runner = QC / "run_SyN_QC.sh"
    runner.write_text("\n".join(lines) + "\n")
    runner.chmod(0o755)

    def view_script(path, tail):
        path.write_text(
            '#!/usr/bin/env bash\nset -euo pipefail\ncommand -v fsleyes >/dev/null || { echo "Activate FSL" >&2; exit 1; }\n'
            + cmd(tail)
            + "\n"
        )
        path.chmod(0o755)

    view_script(
        QC / "view_ROI.sh",
        [
            "fsleyes",
            "-s",
            "default",
            "-hc",
            "-wl",
            "4.086349",
            "-38.37062",
            "-24.5",
            "-xz",
            "2415",
            "-yz",
            "2415",
            "-zz",
            "2415",
            F1,
            "-n",
            "AHEAD R1 fixed 1mm",
            "-ot",
            "volume",
            MASK,
            "-n",
            "Brainstem focus ROI",
            "-ot",
            "mask",
            "-mc",
            "1",
            "0",
            "0",
            "-t",
            "0.5",
            "1.5",
            "-a",
            "35",
        ],
    )
    view_script(
        QC / "view_SyN_vs_rigid.sh",
        [
            "fsleyes",
            "-s",
            "default",
            "-hc",
            "-wl",
            "4.086349",
            "-38.37062",
            "-24.5",
            "-xz",
            "2415",
            "-yz",
            "2415",
            "-zz",
            "2415",
            FIXED,
            "-n",
            "AHEAD R1",
            "-ot",
            "volume",
            MTW,
            "-n",
            "N10 MTw",
            "-ot",
            "volume",
            "-dr",
            "750",
            "950",
            "-d",
            T / "Edlow-template_AHEAD.nii.gz",
            "-n",
            "CURRENT rigid template",
            "-ot",
            "volume",
            "-cm",
            "hot",
            "-a",
            "40",
            SYN_TEMPLATE,
            "-n",
            "SyN template QC",
            "-ot",
            "volume",
            "-cm",
            "hot",
            "-a",
            "40",
            "-d",
            REG / "AAN_LC_AHEAD.nii.gz",
            "-n",
            "CURRENT rigid LC",
            "-ot",
            "label",
            "-a",
            "75",
            "-d",
            SYN_LC,
            "-n",
            "SyN LC QC",
            "-ot",
            "label",
            "-a",
            "75",
            "-d",
            SYN_BS,
            "-n",
            "SyN brainstem QC",
            "-ot",
            "label",
            "-a",
            "35",
            "-d",
            JAC,
            "-n",
            "SyN Jacobian 1mm",
            "-ot",
            "volume",
            "-cm",
            "hot",
            "-a",
            "45",
            "-d",
        ],
    )
    print("Prepared; current Edlow rigid unchanged.")
    print("Inspect ROI in FSL: ", QC / "view_ROI.sh")
    print("Run in ANTs:       ", runner)
    print("Review after QC:   ", QC / "view_SyN_vs_rigid.sh")


def check():
    baseline_is_rigid()
    need([FIXED, MTW, F1, MASK, COMPOSITE, SYN_TEMPLATE, SYN_BS, SYN_LC, FIELD, JAC])
    fixed = same_grid(FIXED, MTW, "AHEAD R1 / MTw")
    for p in (SYN_TEMPLATE, SYN_BS, SYN_LC):
        same_grid(fixed, p, f"SyN output {p.name}")
    same_grid(F1, MASK, "ROI mask")
    same_grid(F1, JAC, "Jacobian grid")
    # Label validation done per volume, without keeping both large arrays in RAM.
    details = {}
    for name, path in [("Brainstem", SYN_BS), ("LC", SYN_LC)]:
        data = np.asarray(nib.load(str(path)).dataobj)
        if not np.all(np.isfinite(data)) or np.any(np.abs(data - np.rint(data)) > 1e-3):
            raise RuntimeError(f"Noninteger/nonfinite labels: {path}")
        count = int(np.count_nonzero(data))
        details[name + "_voxels"] = count
        if count == 0:
            raise RuntimeError(f"No nonzero labels in {path}")
        print(f"{name} SyN labels: {count:,} nonzero voxels")
        del data
    jac = np.asarray(nib.load(str(JAC)).dataobj)
    mask = np.asarray(nib.load(str(MASK)).dataobj) > 0
    data = jac[mask]
    if not np.all(np.isfinite(data)):
        raise RuntimeError("Jacobian map includes non-finite values in registration ROI")
    nonpos = int(np.count_nonzero(data <= 0))
    q = np.percentile(data, [0, 1, 5, 50, 95, 99, 100])
    print(
        "Jacobian in brainstem ROI: min/p1/p5/median/p95/p99/max = "
        + " / ".join(f"{x:.3f}" for x in q)
    )
    print(f"Non-positive Jacobian voxels: {nonpos:,}")
    if nonpos > 0:
        raise RuntimeError("Nonpositive Jacobian in ROI; do not promote without investigation.")
    tail_fraction = float(np.mean((data < 0.6) | (data > 1.7)))
    if tail_fraction > 0.01:
        print(
            f"WARNING: {tail_fraction:.1%} of ROI voxels have Jacobian outside 0.6-1.7; investigate deformation."
        )
    if np.min(q) < 0.3 or np.max(q) > 3:
        print("WARNING: extreme local Jacobian values; manual review required.")
    report = {
        "active_baseline": "rigid",
        "SyN_not_promoted": True,
        "grid_shape": list(fixed.shape),
        "labels_nonzero_voxels": details,
        "jacobian_ROI_min_p1_p5_median_p95_p99_max": [float(x) for x in q],
        "jacobian_ROI_nonpositive_voxels": nonpos,
        "jacobian_ROI_outside_0.6_1.7_fraction": tail_fraction,
        "review": "Compare fourth ventricle, dorsal pons, LC, tissue boundaries; mask does NOT confine warp",
        "checked_utc": datetime.now(timezone.utc).isoformat(),
    }
    (QC / "QC_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("QC grid + labels + Jacobian check passed. Visual QC STILL required.")
    print("FSLeyes viewer:", QC / "view_SyN_vs_rigid.sh")
    return report


def load_builder(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import builder: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def stage_syn(staging):
    streg = staging / "atlases/Edlow/registered_AHEAD"
    sttmpl = staging / "template"
    stview = staging / "display"
    shutil.copytree(REG, streg)
    sttmpl.mkdir(parents=True)
    stview.mkdir(parents=True)
    shutil.copy2(SYN_BS, streg / "AAN_Brainstem_AHEAD.nii.gz")
    shutil.copy2(SYN_LC, streg / "AAN_LC_AHEAD.nii.gz")
    shutil.copy2(SYN_TEMPLATE, sttmpl / "Edlow-template_AHEAD.nii.gz")
    (sttmpl / "transforms").mkdir()
    shutil.copy2(COMPOSITE, sttmpl / "transforms/Edlow_to_AHEAD_R1_SyN_Composite.h5")
    rec = {
        "atlas": "Edlow",
        "registration_method": "rigid-initialized conservative brainstem-focused ANTs SyN to AHEAD R1",
        "fixed_image": str(FIXED),
        "moving_image": str(MOVING),
        "transform_final_includes_initial_rigid": True,
        "transform": str(T / "transforms/Edlow_to_AHEAD_R1_SyN_Composite.h5"),
        "registered_template": str(T / "Edlow-template_AHEAD.nii.gz"),
        "registered_labels": [
            str(REG / "AAN_Brainstem_AHEAD.nii.gz"),
            str(REG / "AAN_LC_AHEAD.nii.gz"),
        ],
        "interpolation_labels": "GenericLabel",
        "QC_source": str(QC),
        "status": "Promoted after user visual QC; LC landmark validation remains necessary",
        "created_utc": datetime.now(timezone.utc).isoformat(),
    }
    (sttmpl / "registration_manifest.json").write_text(json.dumps(rec, indent=2) + "\n")
    builder = load_builder(
        PROJECT / "build_registered_overlays.py", "_edlow_registered_syn_builder"
    )
    lc_builder = load_builder(PROJECT / "build_display_library.py", "_edlow_lc_syn_builder")
    print("Rebuilding Edlow registered combined overlay from new SyN labels...", flush=True)
    builder.build_edlow(staging, stview)
    (stview / "LC").mkdir()
    ok = lc_builder.extract_only_lc(
        stview / "Edlow_combined.nii.gz", stview / "LC/Edlow_LC.nii.gz", True
    )
    if not ok:
        raise RuntimeError("Failed to construct Edlow LC-only overlay")
    need(
        [
            streg / "AAN_LC_AHEAD.nii.gz",
            streg / "AAN_Brainstem_AHEAD.nii.gz",
            stview / "Edlow_combined.nii.gz",
            stview / "LC/Edlow_LC.nii.gz",
        ]
    )
    same_grid(FIXED, stview / "Edlow_combined.nii.gz", "SyN Edlow combined display")
    same_grid(FIXED, stview / "LC/Edlow_LC.nii.gz", "SyN Edlow LC display")
    return streg, sttmpl, stview


def promote(apply):
    check()
    need(
        [
            PROJECT / "build_registered_overlays.py",
            PROJECT / "build_display_library.py",
            REG / "Edlow_AAN.lut",
        ]
    )
    unexpected = [
        p.name
        for p in REG.glob("*_AHEAD.nii*")
        if p.name not in {"AAN_Brainstem_AHEAD.nii.gz", "AAN_LC_AHEAD.nii.gz"}
    ]
    if unexpected:
        raise RuntimeError(
            "Unexpected registered Edlow maps would become stale: " + str(unexpected)
        )
    print("Will ARCHIVE the ACTIVE rigid version as intermediate_rigid_body_registration:")
    for src, rel in BACKUPS:
        if src.exists():
            print("  ", src, " -> ", rel)
    print(
        "Will INSTALL SyN registered labels, template, composite transform, and full/ Edlow overlays"
    )
    if not apply:
        print(
            "DRY RUN. After reviewing the SyN overlay, run: python compare_edlow_syn.py promote --apply"
        )
        return
    with tempfile.TemporaryDirectory(prefix=".edlow_syn_stage_", dir=ED) as temporary:
        stage = Path(temporary)
        streg, sttmpl, stview = stage_syn(stage)
        dest_archive = stamp_dir("intermediate_rigid_body_registration")
        if dest_archive.exists():
            raise RuntimeError(f"Archive exists: {dest_archive}")
        installs = [
            (streg, REG),
            (sttmpl / "Edlow-template_AHEAD.nii.gz", T / "Edlow-template_AHEAD.nii.gz"),
            (sttmpl / "transforms", T / "transforms"),
            (sttmpl / "registration_manifest.json", T / "registration_manifest.json"),
            (stview / "Edlow_combined.nii.gz", DISP / "full/Edlow_combined.nii.gz"),
            (stview / "LC/Edlow_LC.nii.gz", DISP / "full/LC/Edlow_LC.nii.gz"),
        ]
        # Keep legacy paths synchronized where present, but do not create them.
        legacy = [
            (DISP / "Edlow_combined.nii.gz", stview / "Edlow_combined.nii.gz"),
            (DISP / "LC/Edlow_LC.nii.gz", stview / "LC/Edlow_LC.nii.gz"),
        ]
        for path, source in legacy:
            if path.exists():
                tmp = stage / "legacy" / path.name
                tmp.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, tmp)
                installs.append((tmp, path))
        archived = []
        installed = []
        try:
            for source, rel in BACKUPS:
                if not source.exists():
                    continue
                dst = dest_archive / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                os.replace(source, dst)
                archived.append((source, dst))
            for source, dst in installs:
                if dst.exists():
                    raise RuntimeError(f"Existing target not archived: {dst}")
                dst.parent.mkdir(parents=True, exist_ok=True)
                os.replace(source, dst)
                installed.append(dst)
        except BaseException as e:
            print(f"Promotion failed ({e}); attempting rollback...", file=sys.stderr)
            for dst in reversed(installed):
                if dst.is_dir():
                    shutil.rmtree(dst)
                elif dst.exists():
                    dst.unlink()
            for source, archived_path in reversed(archived):
                source.parent.mkdir(parents=True, exist_ok=True)
                if source.exists():
                    raise RuntimeError(f"Cannot rollback; unexpected path exists: {source}") from e
                os.replace(archived_path, source)
            print("Rollback complete; active rigid restored.", file=sys.stderr)
            raise
        print("SUCCESS. Active Edlow now SyN, old rigid archived at:", dest_archive)
        print("FSLeyes: bash atlases/earlier/view_atlas_library.sh compare edlow registered")


def cli(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser(
        "archive-similarity", help="Archive unpromoted similarity QC; dry-run by default"
    )
    p.add_argument("--apply", action="store_true")
    p = sub.add_parser("prepare", help="Prepare rigid-initialized SyN QC; current rigid untouched")
    p.add_argument(
        "--center", nargs=3, type=float, default=[0.0, -35.0, -25.0], metavar=("X", "Y", "Z")
    )
    p.add_argument(
        "--radii", nargs=3, type=float, default=[23.0, 28.0, 34.0], metavar=("RX", "RY", "RZ")
    )
    sub.add_parser("check", help="Check outputs, label grids and ROI Jacobians")
    p = sub.add_parser("promote", help="Promote SyN after visual QC; dry-run by default")
    p.add_argument("--apply", action="store_true")
    args = parser.parse_args(argv)
    if args.action == "archive-similarity":
        archive_similarity(args.apply)
    elif args.action == "prepare":
        if not np.all(np.isfinite(args.center + args.radii)) or any(x <= 0 for x in args.radii):
            parser.error("--center and --radii must be finite; radii must be positive.")
        prepare(args.center, args.radii)
    elif args.action == "check":
        check()
    elif args.action == "promote":
        promote(args.apply)


if __name__ == "__main__":
    try:
        cli()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
