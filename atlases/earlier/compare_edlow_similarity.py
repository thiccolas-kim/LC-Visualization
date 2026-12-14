#!/usr/bin/env python3
# Test an earlier Edlow brainstem similarity correction.
#
# Prepare creates the ROI and ANTs runner. After running that script, check validates the
# result and scale. Promote with --apply changes installed atlas products.
#
# Example from the project root
#     python3 atlases/earlier/compare_edlow_similarity.py check
#
# Source in the original export
#     17_Edlow-Brainstem-Similarity_fixed.py

"""Edlow -> AHEAD R1: brainstem-ROI similarity QC and reversible promotion.

Workflow on Ohio:
  (Python with nibabel/numpy, e.g. Nighres environment)
  python compare_edlow_similarity.py prepare

  (Normal Ohio shell: enter ANTs using SCWRAP ants latest)
  bash /data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni/atlases/Edlow/template/QC_registration/AHEAD_R1_similarity/run_similarity_QC.sh

  (Back in Python + nibabel/numpy environment)
  python compare_edlow_similarity.py check

  (After inspection in FSLeyes and acceptance of the QC result)
  python compare_edlow_similarity.py promote       # dry run
  python compare_edlow_similarity.py promote --apply

The current promoted R1-rigid registration is left untouched until promote --apply.
During promotion it is moved into Edlow/archive/<stamp>_intermediate_rigid_body_registration/,
including installed registered_AHEAD/, template image/transform, registered display
composites and its rigid QC source directory. The new similarity result replaces
only the same Edlow paths; the existing view_atlas_library.sh does not change.

Mask is a *world-coordinate ellipsoidal region of interest*, not a segmented
brainstem. Inspect it for anatomical suitability; default center (0,-35,-25) mm,
radii (23,28,34) mm. It restricts similarity-metric sampling to the ROI,
NOT the transformation's spatial action (similarity acts on the whole image).

No affine (12 DOF) or nonlinear transforms are optimized. A 7-DOF Similarity
(rotation + translation + UNIFORM scale) is initialized from the promoted rigid
transform. The ANTs 0GenericAffine.mat includes the initial rigid transform:
apply just that one FINAL transform, never append the rigid transform again.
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
import sys
import tempfile

import nibabel as nib
import numpy as np
from nibabel.processing import resample_to_output

ROOT = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
    )
)
A = ROOT / "atlases"
ED = A / "Edlow"
T = ED / "template"
RAW = ED / "raw"
REG = ED / "registered_AHEAD"
QC = T / "QC_registration" / "AHEAD_R1_similarity"
RIGID_QC = T / "QC_registration" / "AHEAD_R1_rigid"
DISP = A / "0_Display"
PROJECT = Path(__file__).resolve().parent
FIXED = ROOT.parent / "sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii"
MTW = ROOT / "group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
MOVING = T / "Edlow-raw-template.nii.gz"
RIGID_FINAL = T / "transforms/Edlow_to_AHEAD_R1_rigid_0GenericAffine.mat"
RIGID_FALLBACK = RIGID_QC / "Edlow_R1_0GenericAffine.mat"
QC_PREFIX = QC / "Edlow_similarity_"
SIM_TRANSFORM = QC / "Edlow_similarity_0GenericAffine.mat"
SIM_TEMPLATE = QC / "Edlow-template_similarity_QC.nii.gz"
SIM_BS = QC / "labels/AAN_Brainstem_similarity_QC.nii.gz"
SIM_LC = QC / "labels/AAN_LC_similarity_QC.nii.gz"
SRC_BS = RAW / "AAN_Brainstem_MNI152_1mm_v2p0.nii"
SRC_LC = RAW / "AAN_LC_MNI152_1mm_v2p0.nii"
F1 = QC / "AHEAD_R1_fixed_1mm_QC.nii.gz"
M1 = QC / "Edlow_T1_moving_1mm_QC.nii.gz"
MASK = QC / "brainstem_focus_ROI_1mm_QC.nii.gz"

ACTIVE_FILES = [
    REG / "AAN_Brainstem_AHEAD.nii.gz",
    REG / "AAN_LC_AHEAD.nii.gz",
    REG / "Edlow_AAN.lut",
    T / "Edlow-template_AHEAD.nii.gz",
    T / "registration_manifest.json",
    DISP / "full/Edlow_combined.nii.gz",
    DISP / "full/LC/Edlow_LC.nii.gz",
]

# Paths outside Edlow/ are stored in the archive with corresponding 0_Display paths.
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


def require(paths):
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise RuntimeError("Missing input files:\n  " + "\n  ".join(missing))


def validate_grid(a: Path, b: Path, name: str):
    im_a, im_b = nib.load(str(a)), nib.load(str(b))
    if im_a.shape != im_b.shape or not np.allclose(im_a.affine, im_b.affine, atol=1e-4, rtol=0):
        raise RuntimeError(f"{name}: shape or affine mismatch: {a} vs {b}")
    return im_a


def rigid_manifest_check():
    p = T / "registration_manifest.json"
    require([p])
    data = json.loads(p.read_text())
    method = str(data.get("registration_method", ""))
    if "rigid" not in method.lower() or "similarity" in method.lower():
        raise RuntimeError(
            f"Current Edlow registration does not appear to be the promoted rigid result: {method!r}. Refusing to archive it as rigid."
        )


def write_roi(fixed_small: nib.spatialimages.SpatialImage, center, radii):
    """Create an actual sampled ROI mask (NOT an atlas segmentation) at 1mm."""
    shape = fixed_small.shape
    affine = fixed_small.affine
    volume = np.zeros(shape, dtype=np.uint8)
    ny, nz = shape[1], shape[2]
    # Iterate over x slices to avoid allocating large full-volume float arrays.
    jj = np.arange(ny, dtype=np.float64)[:, None]
    kk = np.arange(nz, dtype=np.float64)[None, :]
    for i in range(shape[0]):
        xx = affine[0, 0] * i + affine[0, 1] * jj + affine[0, 2] * kk + affine[0, 3]
        yy = affine[1, 0] * i + affine[1, 1] * jj + affine[1, 2] * kk + affine[1, 3]
        zz = affine[2, 0] * i + affine[2, 1] * jj + affine[2, 2] * kk + affine[2, 3]
        volume[i] = ((xx - center[0]) / radii[0]) ** 2 + ((yy - center[1]) / radii[1]) ** 2 + (
            (zz - center[2]) / radii[2]
        ) ** 2 <= 1.0
    if np.count_nonzero(volume) < 1000:
        raise RuntimeError(
            "Focused ROI contains too few voxels. Check --center/--radii and template geometry."
        )
    ref_img = nib.Nifti1Image(volume, fixed_small.affine)
    nib.save(ref_img, str(MASK))
    print(f"ROI voxels: {np.count_nonzero(volume):,}, center {center}, radii {radii} mm")
    fixed_data = np.asarray(fixed_small.dataobj)
    in_tissue = np.mean(
        np.isfinite(fixed_data[volume > 0]) & (np.abs(fixed_data[volume > 0]) > 1e-6)
    )
    print(f"Nonzero reference within ROI: {in_tissue:.1%} (CSF/background may be zero)")
    if in_tissue < 0.15:
        raise RuntimeError(
            "ROI scarcely overlaps AHEAD reference. Inspect coordinates before running ANTs."
        )


def shell_cmd(argv):
    return shlex.join(list(map(str, argv)))


def prepare(args):
    rigid_manifest_check()
    require([FIXED, MTW, MOVING, SRC_BS, SRC_LC, *ACTIVE_FILES])
    validate_grid(FIXED, MTW, "AHEAD R1 / N10 MTw")
    if SIM_TRANSFORM.exists() or SIM_TEMPLATE.exists():
        raise RuntimeError(
            'Similarity QC results already exist. Do not overwrite an existing experiment. Use "check" or create a separately named experiment.'
        )
    init = RIGID_FINAL if RIGID_FINAL.is_file() else RIGID_FALLBACK
    require([init])
    QC.mkdir(parents=True, exist_ok=True)
    (QC / "labels").mkdir(parents=True, exist_ok=True)
    fixed = nib.load(str(FIXED))
    moving = nib.load(str(MOVING))
    if not (len(fixed.shape) == len(moving.shape) == 3):
        raise RuntimeError("Expected 3D images")
    print("Resampling fixed AHEAD R1 and moving Edlow T1 to 1 mm for optimization...")
    f1 = resample_to_output(fixed, voxel_sizes=(1, 1, 1), order=1)
    m1 = resample_to_output(moving, voxel_sizes=(1, 1, 1), order=1)
    nib.save(f1, str(F1))
    nib.save(m1, str(M1))
    write_roi(f1, args.center, args.radii)
    init_copy = QC / "initial_promoted_rigid.mat"
    shutil.copy2(init, init_copy)
    note = {
        "purpose": "Separate QC experiment: rigid-initialized, brainstem-focused 7DOF similarity",
        "fixed_full_resolution": str(FIXED),
        "moving_native": str(MOVING),
        "initial_rigid_source": str(init),
        "initial_rigid_copy": str(init_copy),
        "center_world_mm": args.center,
        "radii_mm": args.radii,
        "fixed_ROI_is_approximation": True,
        "promoted_registration_unchanged": True,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
    }
    (QC / "experiment.json").write_text(json.dumps(note, indent=2) + "\n")

    cmd = [
        "antsRegistration",
        "-d",
        "3",
        "--float",
        "1",
        "--output",
        f"[{QC_PREFIX}]",
        "--initial-moving-transform",
        str(init_copy),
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
        "Similarity[0.05]",
        "--metric",
        f"MI[{F1},{M1},1,32,Regular,0.5]",
        "--convergence",
        "[400x250x150x80,1e-6,12]",
        "--shrink-factors",
        "8x4x2x1",
        "--smoothing-sigmas",
        "3x2x1x0vox",
        "--verbose",
        "1",
    ]
    applied = [
        (MOVING, SIM_TEMPLATE, "Linear"),
        (SRC_BS, SIM_BS, "GenericLabel"),
        (SRC_LC, SIM_LC, "GenericLabel"),
    ]
    log = QC / "similarity_registration.log"
    runner = QC / "run_similarity_QC.sh"
    lines = [
        "#!/usr/bin/env bash",
        "# ANTs-only step. Enter via SCWRAP ants latest from the normal Ohio shell.",
        "set -euo pipefail",
        'command -v antsRegistration >/dev/null || { echo "Activate ANTs: SCWRAP ants latest" >&2; exit 1; }',
        'command -v antsApplyTransforms >/dev/null || { echo "antsApplyTransforms missing" >&2; exit 1; }',
        f'[[ ! -e {shlex.quote(str(SIM_TRANSFORM))} ]] || {{ echo "Similarity transform already exists; not overwriting" >&2; exit 1; }}',
        "export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=4",
        f"echo {shlex.quote('Running brainstem-focused Edlow similarity registration; current rigid outputs untouched.')}",
        f'{shell_cmd(cmd)} > {shlex.quote(str(log))} 2>&1 || {{ echo "Registration failed; inspect: {log}" >&2; exit 1; }}',
        f'test -s {shlex.quote(str(SIM_TRANSFORM))} || {{ echo "Missing similarity transform: {SIM_TRANSFORM}" >&2; exit 1; }}',
    ]
    for src, dest, interp in applied:
        command = [
            "antsApplyTransforms",
            "-d",
            "3",
            "-i",
            str(src),
            "-r",
            str(FIXED),
            "-t",
            str(SIM_TRANSFORM),
            "-n",
            interp,
            "-o",
            str(dest),
        ]
        lines.append(f"{shell_cmd(command)} >> {shlex.quote(str(log))} 2>&1")
        lines.append(f"test -s {shlex.quote(str(dest))}")
    lines += [
        f"echo {shlex.quote('Similarity QC ready: ' + str(QC))}",
        f"echo {shlex.quote('Next: python compare_edlow_similarity.py check (in nibabel Python environment)')}",
        "",
    ]
    runner.write_text("\n".join(lines))
    runner.chmod(0o755)
    view = QC / "view_similarity_vs_rigid.sh"
    view_lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        'command -v fsleyes >/dev/null || { echo "Activate FSL" >&2; exit 1; }',
        shell_cmd(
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
                str(FIXED),
                "-n",
                "AHEAD R1",
                "-ot",
                "volume",
                str(MTW),
                "-n",
                "N10 MTw",
                "-ot",
                "volume",
                "-dr",
                "750",
                "950",
                "-d",
                str(T / "Edlow-template_AHEAD.nii.gz"),
                "-n",
                "Existing Rigid",
                "-ot",
                "volume",
                "-cm",
                "hot",
                "-a",
                "40",
                "-d",
                str(SIM_TEMPLATE),
                "-n",
                "Similarity QC",
                "-ot",
                "volume",
                "-cm",
                "hot",
                "-a",
                "40",
                str(SIM_BS),
                "-n",
                "Similarity Brainstem",
                "-ot",
                "label",
                "-a",
                "35",
                "-d",
                str(SIM_LC),
                "-n",
                "Similarity LC",
                "-ot",
                "label",
                "-a",
                "70",
                "-d",
            ]
        ),
    ]
    view.write_text("\n".join(view_lines) + "\n")
    view.chmod(0o755)
    print("\nPrepared these files (old active Edlow unchanged):")
    print(" ANTs command:  ", runner)
    print(" FSLeyes compare:", view)
    print(
        " IMPORTANT: visually inspect the ellipsoidal ROI mask over AHEAD R1 before running ANTs: ",
        MASK,
    )


def check_similarity_transform():
    """Validate scale in an ANTs .mat transform (MATLAB binary or ITK text).

    Modern ANTs typically writes ITK transforms as binary MATLAB v4 .mat files.
    Their coefficients are stored under an AffineTransform_*_3_3-style key,
    rather than in an ordinary text file.
    """
    from scipy.io import loadmat

    try:
        mat = loadmat(str(SIM_TRANSFORM))
    except (ValueError, OSError, TypeError, NotImplementedError):
        # Support an ITK text transform if a different ANTs/ITK version wrote one.
        try:
            lines = SIM_TRANSFORM.read_text(encoding="utf-8").splitlines()
        except (UnicodeError, OSError) as exc:
            raise RuntimeError(
                f"Cannot read ANTs transform as MATLAB .mat or ITK text: {SIM_TRANSFORM}"
            ) from exc
        kind = next(
            (ln.partition(":")[2].strip() for ln in lines if ln.startswith("Transform:")), None
        )
        parameters = next(
            (ln.partition(":")[2].strip() for ln in lines if ln.startswith("Parameters:")), None
        )
        if not kind or not parameters:
            raise RuntimeError("No ITK transform header or parameters found")
        values = np.array([float(v) for v in parameters.split()], dtype=np.float64)
        source_format = "ITK text"
    else:
        candidates = [
            (str(k), np.asarray(v, dtype=np.float64).reshape(-1))
            for k, v in mat.items()
            if not str(k).startswith("__") and ("Transform" in str(k) or "MatrixOffset" in str(k))
        ]
        if len(candidates) != 1:
            raise RuntimeError(
                f"Expected exactly one ANTs linear transform in MATLAB .mat; "
                f"found {[k for k, _ in candidates]!r} in {SIM_TRANSFORM}"
            )
        kind, values = candidates[0]
        source_format = "MATLAB binary"

    if not np.all(np.isfinite(values)):
        raise RuntimeError("Non-finite ANTs transform parameters")

    # ANTs usually saves a similarity registration as an AffineTransform
    # with a 3x3 linear part followed by translation parameters.
    if ("AffineTransform" in kind or "MatrixOffsetTransformBase" in kind) and len(values) >= 12:
        linear = values[:9].reshape(3, 3)
        singular_values = np.linalg.svd(linear, compute_uv=False)
        if singular_values.max() - singular_values.min() > 0.008:
            raise RuntimeError(
                "Optimized transform includes nonuniform scale or shear; "
                f"singular values = {singular_values}. Refusing promotion."
            )
        scale = float(np.prod(singular_values) ** (1.0 / 3.0))
        print(f"Linear-part singular values: {singular_values}")
    elif "Similarity3DTransform" in kind and len(values) >= 7:
        scale = float(values[6])
    else:
        raise RuntimeError(f"Unsupported transform {kind!r} ({len(values)} parameters)")

    if not np.isfinite(scale) or scale <= 0:
        raise RuntimeError(f"Invalid similarity scale: {scale!r}")
    print(f"Transform format: {source_format} ({kind})")
    print(f"Estimated final uniform scale: {scale:.5f} (1.0 means no scaling)")
    if not 0.90 <= scale <= 1.10:
        raise RuntimeError(
            f"Uniform scale {scale:.4f} is outside conservative 0.90–1.10 "
            "QC bounds. Inspect the result before proceeding."
        )
    return scale


def check():
    require([FIXED, MTW, *ACTIVE_FILES, SIM_TRANSFORM, SIM_TEMPLATE, SIM_BS, SIM_LC])
    rigid_manifest_check()
    ref = validate_grid(FIXED, MTW, "R1 vs MTw")
    for path in (SIM_TEMPLATE, SIM_BS, SIM_LC):
        validate_grid(FIXED, path, "Similarity output")
    scale = check_similarity_transform()
    for path in (SIM_BS, SIM_LC):
        img = nib.load(str(path))
        vals = np.asanyarray(img.dataobj)
        if not np.all(np.isfinite(vals)) or np.any(np.abs(vals - np.rint(vals)) > 1e-3):
            raise RuntimeError(f"Non-integer label values: {path}")
        if not np.any(vals > 0):
            raise RuntimeError(f"No nonzero label voxels: {path}")
        print(f"{path.name}: {int(np.count_nonzero(vals)):,} nonzero label voxels")
    print(f"All similarity outputs share R1/N10 MTw geometry: {ref.shape}")
    print(f"Visual inspection still required: {QC / 'view_similarity_vs_rigid.sh'}")
    return scale


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import atlas builder at {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def stage_similarity(stage: Path, scale):
    """Build new installed outputs BEFORE anything is moved to archive."""
    streg = stage / "atlases/Edlow/registered_AHEAD"
    sttmp = stage / "template"
    stdisp = stage / "display"
    shutil.copytree(REG, streg)
    sttmp.mkdir(parents=True)
    stdisp.mkdir(parents=True)
    shutil.copy2(SIM_BS, streg / "AAN_Brainstem_AHEAD.nii.gz")
    shutil.copy2(SIM_LC, streg / "AAN_LC_AHEAD.nii.gz")
    shutil.copy2(SIM_TEMPLATE, sttmp / "Edlow-template_AHEAD.nii.gz")
    (sttmp / "transforms").mkdir()
    shutil.copy2(
        SIM_TRANSFORM, sttmp / "transforms/Edlow_to_AHEAD_R1_similarity_0GenericAffine.mat"
    )
    record = {
        "atlas": "Edlow",
        "registration_method": "Brainstem-focused, rigid-initialized ANTs 7DOF similarity to AHEAD R1 (ROI MI)",
        "fixed_reference": str(FIXED),
        "moving_image": str(MOVING),
        "transform_final_includes_initial_rigid": True,
        "final_transform": str(T / "transforms/Edlow_to_AHEAD_R1_similarity_0GenericAffine.mat"),
        "uniform_scale": scale,
        "registered_template": str(T / "Edlow-template_AHEAD.nii.gz"),
        "label_interpolation": "GenericLabel",
        "registered_labels": [
            str(REG / "AAN_Brainstem_AHEAD.nii.gz"),
            str(REG / "AAN_LC_AHEAD.nii.gz"),
        ],
        "QC_files": str(QC),
        "status": "Promoted following user visual QC; independent LC landmark validation still recommended",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
    }
    (sttmp / "registration_manifest.json").write_text(json.dumps(record, indent=2) + "\n")
    reg_builder = load_module(PROJECT / "build_registered_overlays.py", "_edlow_builder_similarity")
    lc_builder = load_module(PROJECT / "build_display_library.py", "_edlow_lc_similarity")
    print("Building Edlow combined registered overlay from new labels...", flush=True)
    reg_builder.build_edlow(stage, stdisp)
    (stdisp / "LC").mkdir()
    if not lc_builder.extract_only_lc(
        stdisp / "Edlow_combined.nii.gz", stdisp / "LC/Edlow_LC.nii.gz", True
    ):
        raise RuntimeError("Cannot build similarity LC-only display overlay")
    require(
        [
            streg / "AAN_Brainstem_AHEAD.nii.gz",
            streg / "AAN_LC_AHEAD.nii.gz",
            stdisp / "Edlow_combined.nii.gz",
            stdisp / "LC/Edlow_LC.nii.gz",
        ]
    )
    validate_grid(FIXED, stdisp / "Edlow_combined.nii.gz", "Combined Edlow overlay")
    validate_grid(FIXED, stdisp / "LC/Edlow_LC.nii.gz", "Edlow LC display")
    return streg, sttmp, stdisp


def promote(apply: bool):
    check()
    require([PROJECT / "build_registered_overlays.py", PROJECT / "build_display_library.py"])
    extra_registered = [
        p.name
        for p in REG.glob("*_AHEAD.nii*")
        if p.name not in {"AAN_Brainstem_AHEAD.nii.gz", "AAN_LC_AHEAD.nii.gz"}
    ]
    if extra_registered:
        raise RuntimeError(
            "Unexpected extra registered Edlow images; would remain stale. Review before promotion: "
            + str(extra_registered)
        )
    print("\nArchive requested: Edlow/archive/<stamp>_intermediate_rigid_body_registration/")
    for original, target in BACKUPS:
        if original.exists():
            print("  ARCHIVE", original, "->", target)
    print(
        "  INSTALL new similarity template, registered labels, transform and Edlow 0_Display overlays"
    )
    if not apply:
        print("\nDRY RUN: active files unchanged. After visual QC, run promote --apply.")
        return
    # Staging happens on same filesystem as Edlow (no remote copy/rename ambiguity).
    with tempfile.TemporaryDirectory(prefix=".edlow_similarity_stage_", dir=ED) as temp:
        stage = Path(temp)
        streg, sttmp, stdisp = stage_similarity(stage, check_similarity_transform())
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        archive = ED / "archive" / f"{stamp}_intermediate_rigid_body_registration"
        if archive.exists():
            raise RuntimeError(f"Archive already exists: {archive}")
        installs = [
            (streg, REG),
            (sttmp / "Edlow-template_AHEAD.nii.gz", T / "Edlow-template_AHEAD.nii.gz"),
            (sttmp / "transforms", T / "transforms"),
            (sttmp / "registration_manifest.json", T / "registration_manifest.json"),
            (stdisp / "Edlow_combined.nii.gz", DISP / "full/Edlow_combined.nii.gz"),
            (stdisp / "LC/Edlow_LC.nii.gz", DISP / "full/LC/Edlow_LC.nii.gz"),
        ]
        for legacy, dest in [
            (DISP / "Edlow_combined.nii.gz", stdisp / "Edlow_combined.nii.gz"),
            (DISP / "LC/Edlow_LC.nii.gz", stdisp / "LC/Edlow_LC.nii.gz"),
        ]:
            if legacy.exists():
                new = stage / "legacy" / legacy.name
                if new.exists():
                    new = stage / "legacy" / f"{len(installs)}_{legacy.name}"
                new.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(dest, new)
                installs.append((new, legacy))
        backed, put = [], []
        try:
            for original, relative in BACKUPS:
                if original.exists():
                    archived = archive / relative
                    archived.parent.mkdir(parents=True, exist_ok=True)
                    os.replace(original, archived)
                    backed.append((original, archived))
            for src, dest in installs:
                if dest.exists():
                    raise RuntimeError(f"Unexpected occupied path during install: {dest}")
                dest.parent.mkdir(parents=True, exist_ok=True)
                os.replace(src, dest)
                put.append(dest)
        except Exception:
            print(
                "Swap failure: removing new files and restoring archived rigid files.",
                file=sys.stderr,
            )
            for dest in reversed(put):
                if dest.is_dir():
                    shutil.rmtree(dest)
                else:
                    dest.unlink(missing_ok=True)
            for original, archived in reversed(backed):
                original.parent.mkdir(parents=True, exist_ok=True)
                os.replace(archived, original)
            raise
        (archive / "archive_manifest.json").write_text(
            json.dumps(
                {
                    "description": "Intermediate rigid body registration replaced by AHEAD R1 brainstem similarity",
                    "archive_created_utc": datetime.now(timezone.utc).isoformat(),
                    "archived_original_paths": [str(p) for p, _ in backed],
                    "new_active_edlow_registration": "Similarity 7DOF to AHEAD R1",
                    "new_transform": str(
                        T / "transforms/Edlow_to_AHEAD_R1_similarity_0GenericAffine.mat"
                    ),
                    "new_composite": str(DISP / "full/Edlow_combined.nii.gz"),
                    "new_lc_composite": str(DISP / "full/LC/Edlow_LC.nii.gz"),
                },
                indent=2,
            )
            + "\n"
        )
        print("\nPROMOTED: similarity is now the active Edlow registration.")
        print("ARCHIVED: intermediate rigid-body registration at:", archive)
        print("Close any existing FSLeyes instance, then reopen with the unchanged display script.")
        print("CAUTION: Re-running register_to_mtw.py for Edlow will overwrite this promotion.")


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser(
        "prepare",
        help="Prepare 1mm inputs/ROI and ANTs shell runner; does not change installed Edlow",
    )
    p.add_argument(
        "--center",
        type=float,
        nargs=3,
        default=[0.0, -35.0, -25.0],
        metavar=("X", "Y", "Z"),
        help="Approximate brainstem ROI center in AHEAD mm",
    )
    p.add_argument(
        "--radii",
        type=float,
        nargs=3,
        default=[23.0, 28.0, 34.0],
        metavar=("RX", "RY", "RZ"),
        help="Ellipsoid ROI radii in mm",
    )
    sub.add_parser(
        "check", help="Validate similarity QC outputs and scale; do not change active Edlow"
    )
    pr = sub.add_parser(
        "promote", help="Archive active rigid version and replace all expected Edlow paths"
    )
    pr.add_argument(
        "--apply", action="store_true", help="Perform the archive-and-replace; otherwise dry run"
    )
    args = parser.parse_args()
    if args.command == "prepare":
        if any(r <= 0 for r in args.radii):
            parser.error("--radii must all be positive")
        prepare(args)
    elif args.command == "check":
        check()
    elif args.command == "promote":
        promote(args.apply)


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
