#!/usr/bin/env python3
# Check original Edlow orientation and alignment against N10 MTw.
#
# The default writes a header-only preview under QC_registration. The optional affine trial
# uses brain masks when supplied.
#
# Example that writes files from the project root
#     python3 atlases/earlier/inspect_edlow_alignment.py
#
# Source in the original export
#     15_Edlow-Registration-QC_updated.py

"""Edlow-only, non-destructive registration QC against N10 MTw.

Run without flags first: produces a no-registration (header/world-coordinate)
preview and prints orientation/grid diagnostics. It does NOT edit outputs of
register_to_mtw.py, other atlases, or anything in raw/ or archive/.

Then optionally use --affine to test rigid+affine alignment (NO SyN), writing
only to Edlow/template/QC_registration/. Optional verified brain masks can
constrain the metric. Inspect images before transforming any Edlow label maps.

Requirements: nibabel, numpy, scipy; additionally antsRegistration and
antsApplyTransforms on PATH for --affine (e.g. SCWRAP ants latest on Ohio).
"""

import argparse
import os
from pathlib import Path
import subprocess
import sys
import shlex

import nibabel as nib
import numpy as np
from nibabel.processing import resample_from_to, resample_to_output

BASE = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
    )
)
FIXED = BASE / "group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
MOVING = BASE / "atlases/Edlow/template/Edlow-raw-template.nii.gz"
EDLOW_TEMPLATE = BASE / "atlases/Edlow/template"
QC = EDLOW_TEMPLATE / "QC_registration"
PREVIOUS = EDLOW_TEMPLATE / "Edlow-template_AHEAD.nii.gz"


def load_image(path):
    if not path.is_file():
        raise RuntimeError(f"Missing input: {path}")
    img = nib.load(str(path))
    if len(img.shape) != 3 or not np.isfinite(img.affine).all():
        raise RuntimeError(f"Invalid 3D image or affine: {path}")
    sform, sc = img.get_sform(coded=True)
    qform, qc = img.get_qform(coded=True)
    if sc and qc and not np.allclose(sform, qform, atol=1e-3):
        raise RuntimeError(f"qform and sform conflict: {path}")
    return img


def print_header(name, image):
    print(f"\n{name}:")
    print(f"  grid: {image.shape[:3]}  voxel sizes: {np.round(image.header.get_zooms()[:3], 3)} mm")
    print(f"  orientation: {nib.aff2axcodes(image.affine)}")
    print(f"  voxel-to-world affine:\n{np.array2string(image.affine, precision=3)}")


def mask_on_grid(input_path, target_image, output_path):
    """Resample a user-verified nonzero brain mask to the optimization grid."""
    m = load_image(Path(input_path))
    binary = resample_from_to(m, target_image, order=0)
    values = np.asarray(binary.dataobj)
    # Mask values must be explicitly binary on ANTs input.
    values = (values > 0).astype(np.uint8)
    if np.count_nonzero(values) < 100:
        raise RuntimeError(f"Mask has fewer than 100 voxels on its target grid: {input_path}")
    nib.save(nib.Nifti1Image(values, target_image.affine), str(output_path))
    print(f"  prepared verified mask: {output_path} ({np.count_nonzero(values):,} voxels)")
    return output_path


def run(command, log):
    print("  $ " + " ".join(map(str, command)))
    with log.open("a", encoding="utf-8") as f:
        f.write("\n$ " + " ".join(map(str, command)) + "\n")
        f.flush()
        subprocess.run(
            list(map(str, command)),
            check=True,
            stdout=f,
            stderr=subprocess.STDOUT,
            env={**os.environ, "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS": "4"},
        )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    method = parser.add_mutually_exclusive_group()
    method.add_argument(
        "--affine",
        action="store_true",
        help="Run QC if both ANTs and nibabel exist in this Python environment",
    )
    method.add_argument(
        "--prepare-affine",
        action="store_true",
        help="Prepare the affine QC inputs and a standalone ANTs shell script",
    )
    parser.add_argument(
        "--fixed-mask", type=Path, help="Verified N10 MTw-space brain mask for ANTs"
    )
    parser.add_argument(
        "--moving-mask", type=Path, help="Verified native Edlow-template-space brain mask for ANTs"
    )
    parser.add_argument(
        "--init",
        choices=["identity", "centers"],
        default="identity",
        help="Registration initialization; identity preserves common MNI spatial coordinates",
    )
    parser.add_argument("--reg-voxel-mm", type=float, default=1.0)
    args = parser.parse_args()
    if not 0.45 <= args.reg_voxel_mm <= 2.0:
        parser.error("--reg-voxel-mm must be 0.45 to 2.0 mm")
    if (args.fixed_mask or args.moving_mask) and not (args.affine or args.prepare_affine):
        parser.error("Brain masks require --affine or --prepare-affine")

    fixed = load_image(FIXED)
    moving = load_image(MOVING)
    print_header("N10 MTw reference", fixed)
    print_header("Original Edlow template", moving)
    print("\nNOTE: matching world-coordinate coverage is NOT proof of anatomical alignment.")
    QC.mkdir(parents=True, exist_ok=True)

    identity_path = QC / "Edlow-template_identity-grid_QC.nii.gz"
    identity = resample_from_to(moving, fixed, order=1, cval=0)
    nib.save(identity, str(identity_path))
    print(f"\nSaved NO-FITTED-REGISTRATION preview: {identity_path}")
    if PREVIOUS.is_file():
        print(f"Existing SyN registered template (UNCHANGED): {PREVIOUS}")
    else:
        print("Existing SyN registered template not found; preview is still valid.")

    if not (args.affine or args.prepare_affine):
        print("\nNEXT: Compare the identity-grid preview and existing SyN result over MTw.")
        print("If identity matches reasonably, avoid new registration until anatomy is reviewed.")
        print(
            "If needed, prepare a SEPARATE affine-only run using --prepare-affine, ideally with verified brain masks."
        )
        return

    if args.affine:
        from shutil import which

        if not which("antsRegistration") or not which("antsApplyTransforms"):
            raise RuntimeError(
                "ANTs not on PATH. On Ohio, use --prepare-affine in your normal Python environment, then run the generated shell script inside ANTs."
            )

    res = args.reg_voxel_mm
    fixed_small = resample_to_output(fixed, voxel_sizes=(res, res, res), order=1)
    moving_small = resample_to_output(moving, voxel_sizes=(res, res, res), order=1)
    fp = QC / f"MTw_N10_fixed_{res:g}mm_QC.nii.gz"
    mp = QC / f"Edlow_moving_{res:g}mm_QC.nii.gz"
    nib.save(fixed_small, str(fp))
    nib.save(moving_small, str(mp))

    prefix = QC / "Edlow_affine_QC_"
    composite = Path(f"{prefix}Composite.h5")
    log = QC / "affine_registration_QC.log"
    # These paths are exclusively QC outputs, and can be replaced by repeat QC runs.
    log.write_text("Edlow ONLY: Rigid+Affine QC, no SyN and no original-output overwrite\n")

    cmd = [
        "antsRegistration",
        "-d",
        "3",
        "--float",
        "1",
        "--output",
        f"[{prefix}]",
        "--write-composite-transform",
        "1",
        "--interpolation",
        "Linear",
        "--winsorize-image-intensities",
        "[0.005,0.995]",
        "--use-histogram-matching",
        "0",
        "--initial-moving-transform",
        "Identity" if args.init == "identity" else f"[{fp},{mp},1]",
    ]

    if args.fixed_mask or args.moving_mask:
        fm = (
            mask_on_grid(
                args.fixed_mask, fixed_small, QC / "fixed_verified_brainmask_1mm_QC.nii.gz"
            )
            if args.fixed_mask
            else "NULL"
        )
        mm = (
            mask_on_grid(
                args.moving_mask, moving_small, QC / "moving_verified_brainmask_1mm_QC.nii.gz"
            )
            if args.moving_mask
            else "NULL"
        )
        # One masks declaration is used for all stages of this ANTs registration.
        cmd += ["--masks", f"[{fm},{mm}]"]
    else:
        print("\nWARNING: No brain masks supplied; unmasked affine is DIAGNOSTIC ONLY.")
        print("Your full-head fixed image may bias even the affine metric toward skull/scalp.")

    for stage in ("Rigid", "Affine"):
        cmd += [
            "--transform",
            f"{stage}[0.1]",
            "--metric",
            f"MI[{fp},{mp},1,32,Regular,0.25]",
            "--convergence",
            "[1000x500x250x100,1e-6,10]",
            "--shrink-factors",
            "8x4x2x1",
            "--smoothing-sigmas",
            "3x2x1x0vox",
        ]
    cmd += ["--verbose", "1"]
    qc_affine = QC / "Edlow-template_affine_QC.nii.gz"
    apply_cmd = [
        "antsApplyTransforms",
        "-d",
        "3",
        "-i",
        str(MOVING),
        "-r",
        str(FIXED),
        "-t",
        str(composite),
        "-n",
        "Linear",
        "-o",
        str(qc_affine),
    ]
    if args.prepare_affine:
        launcher = QC / "run_Edlow_affine_QC.sh"
        launch_text = "\n".join(
            [
                "#!/usr/bin/env bash",
                "# Edlow-only affine QC: generated by inspect_edlow_alignment.py.",
                "# Execute INSIDE the ANTs wrapper environment; no Python imports needed.",
                "set -euo pipefail",
                'command -v antsRegistration >/dev/null || { echo "ANTs not active; run SCWRAP ants latest" >&2; exit 1; }',
                'command -v antsApplyTransforms >/dev/null || { echo "antsApplyTransforms is missing" >&2; exit 1; }',
                "export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=4",
                f"echo {shlex.quote('Running Edlow rigid+affine QC without SyN')}",
                f"{shlex.join([str(x) for x in cmd])} >> {shlex.quote(str(log))} 2>&1",
                f'test -f {shlex.quote(str(composite))} || {{ echo "Missing composite transform; inspect log" >&2; exit 1; }}',
                f"{shlex.join([str(x) for x in apply_cmd])} >> {shlex.quote(str(log))} 2>&1",
                f'test -f {shlex.quote(str(qc_affine))} || {{ echo "Missing affine output; inspect log" >&2; exit 1; }}',
                f"echo {shlex.quote('Saved Edlow affine QC: ' + str(qc_affine))}",
                f"echo {shlex.quote('Log: ' + str(log))}",
                "",
            ]
        )
        launcher.write_text(launch_text, encoding="utf-8")
        launcher.chmod(0o755)
        print(f"\nPrepared ANTs-only command script: {launcher}")
        print("NEXT (in your normal Ohio shell): SCWRAP ants latest")
        print(f"NEXT (inside ANTs): bash {launcher}")
        print("No original Edlow outputs or other atlas files have been overwritten.")
        return
    run(cmd, log)
    if not composite.is_file():
        raise RuntimeError(f"ANTs did not create composite transform: {composite}. See {log}")
    run(apply_cmd, log)
    print(f"\nSaved AFFINE-ONLY preview: {qc_affine}")
    print(f"Transform: {composite}\nLog: {log}")
    print("Compare identity-grid, affine-only, and existing SyN images before rewarping labels.")
    print(
        "IMPORTANT: none of the original Edlow registration outputs or atlas maps were overwritten."
    )


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, subprocess.CalledProcessError, OSError) as exc:
        sys.exit(f"ERROR: {exc}")
