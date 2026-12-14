#!/usr/bin/env python3
# Reproduce independent atlas registrations to the N10 MTw grid.
#
# The early approach estimates transforms separately and handles Ye in world coordinates.
# Keep these registered_AHEAD outputs separate from the later IIT and 2009c branches.
#
# Example from the project root
#     python3 atlases/earlier/register_to_mtw.py --dry-run
#
# Source in the original export
#     14_Register-Atlases.py

"""Fresh atlas-template registration to the N10 MTw/MNI2009b target grid.

Biancardi, Edlow and Shi: independently estimate rigid + affine + nonlinear
MI registration from EACH atlas' own T1 template to N10 MTw, then apply that
new atlas-specific transform to its original maps.
Ye: identity in MNI2009b world coordinates, then exact-grid reindexing if
possible. No nonlinear registration for Ye by default.

Nothing in archive/ is read or modified. Nothing under raw/ is modified.

Before actual execution:  SCWRAP ants latest
Preflight: python register_to_mtw.py --dry-run
Execute:   python register_to_mtw.py --atlas all

Requires Python nibabel, numpy, scipy; ANTs antsRegistration and
antsApplyTransforms on PATH for Biancardi, Edlow and Shi.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import nibabel as nib
import numpy as np
from nibabel.processing import resample_to_output, resample_from_to

BASE = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
    )
)
ATLAS = BASE / "atlases"
MTW = BASE / "group_averages/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
MTSAT = BASE / "group_averages/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"

CONFIG = {
    "Biancardi": {
        "template": "Biancardi-raw-template.nii",
        "sources": [
            ("2a.BrainstemNucleiAtlas_MNI/labels_probabilistic", "probability"),
            ("2b.DiencephalicNucleiAtlas_MNI/labels_probabilistic", "probability"),
        ],
        "thresholds": [0.25, 0.35],
    },
    "Edlow": {
        "template": "Edlow-raw-template.nii.gz",
        "sources": [("AAN_*_MNI152_1mm_v2p0.nii", "label")],
        "thresholds": [],
    },
    "Shi": {
        "template": "Shi-raw-template.nii.gz",
        "sources": [("*_Atlas.nii.gz", "probability")],
        "thresholds": [0.05, 0.10, 0.15, 0.25, 0.35, 0.50, 0.75],
    },
    "Ye": {
        "template": "Ye-raw-template.nii",
        "sources": [("LCTMP_n53_5SD_prob*.nii.gz", "probability")],
        "thresholds": [0.25, 0.35],
    },
}


def fatal(msg):
    raise RuntimeError(msg)


def load(path):
    if not path.is_file():
        fatal(f"Missing file: {path}")
    try:
        img = nib.load(str(path))
    except Exception as ex:
        fatal(f"Cannot read {path}: {ex}. Verify .nii/.nii.gz extension matches compression.")
    if len(img.shape) != 3:
        fatal(f"Expected 3D NIfTI: {path} ({img.shape})")
    if not np.all(np.isfinite(img.affine)) or abs(np.linalg.det(img.affine[:3, :3])) < 1e-12:
        fatal(f"Invalid affine: {path}")
    s, sc = img.get_sform(coded=True)
    q, qc = img.get_qform(coded=True)
    if sc and qc and not np.allclose(s, q, atol=1e-3):
        fatal(f"qform/sform conflict; cannot trust geometry: {path}")
    return img


def world_bounds(img):
    size = np.array(img.shape[:3], dtype=float) - 1
    corners = np.array(
        [[x, y, z, 1] for x in (0, size[0]) for y in (0, size[1]) for z in (0, size[2])]
    )
    xyz = (img.affine @ corners.T).T[:, :3]
    return xyz.min(axis=0), xyz.max(axis=0)


def validate_source_geometry(src, template, path):
    # Every source ROI must be located within (or near) its supplied template
    # in physical coordinates. This catches mislabeled MNI-vs-IIT sources,
    # but cannot establish anatomical registration accuracy.
    low, high = world_bounds(src)
    tlow, thigh = world_bounds(template)
    # A source may have a different global FOV, but its central coverage
    # must plausibly overlap with the moving template.
    overlap = np.maximum(0, np.minimum(high, thigh) - np.maximum(low, tlow))
    span = np.maximum(1, high - low)
    fraction = np.prod(np.clip(overlap / span, 0, 1))
    if fraction < 0.50:
        fatal(
            f"Gross world-coordinate mismatch between source and template: {path}\n"
            f"source world range {low.round(1)}..{high.round(1)}, "
            f"template {tlow.round(1)}..{thigh.round(1)}"
        )
    if fraction < 0.85:
        print(
            f"  WARNING: {path.name} source/template FOV overlaps {fraction:.1%}. Inspect geometry."
        )


def collect_sources(name):
    d = ATLAS / name / "raw"
    sources = []
    for pattern, kind in CONFIG[name]["sources"]:
        if name == "Biancardi":
            loc = sorted((d / pattern).rglob("*.nii*")) if (d / pattern).is_dir() else []
        else:
            loc = sorted(d.glob(pattern))
        for p in loc:
            if p.is_file() and (p.name.endswith(".nii") or p.name.endswith(".nii.gz")):
                sources.append((p, kind))
    if not sources:
        fatal(
            f"No eligible ORIGINAL atlas images in {d}. "
            "For Biancardi, expected 2a/2b .../labels_probabilistic/."
        )
    seen = set()
    for p, _ in sources:
        stem = nii_stem(p)
        if stem in seen:
            fatal(f"Duplicate output ROI name {stem!r}. Check Biancardi input branches.")
        seen.add(stem)
    return sources


def nii_stem(path):
    s = path.name
    return s[:-7] if s.endswith(".nii.gz") else s[:-4] if s.endswith(".nii") else s


def output_stem(name, path):
    s = nii_stem(path)
    if name == "Shi":
        s = s[: -len("_Atlas")] if s.endswith("_Atlas") else s
    elif name == "Edlow":
        s = s[: -len("_MNI152_1mm_v2p0")] if s.endswith("_MNI152_1mm_v2p0") else s
    return f"{s}_AHEAD.nii.gz"


def read_float(path):
    return load(path).get_fdata(dtype=np.float32)


def image_like_ref(data, ref, dtype):
    h = ref.header.copy()
    h.set_data_dtype(dtype)
    h.set_slope_inter(1, 0)
    out = nib.Nifti1Image(np.asarray(data, dtype=dtype), ref.affine, header=h)
    out.set_qform(ref.get_qform(), code=int(ref.header["qform_code"]))
    out.set_sform(ref.get_sform(), code=int(ref.header["sform_code"]))
    return out


def save_checked(img, path, force=False):
    if path.exists() and not force:
        fatal(f"Output already exists (use --overwrite to replace fresh outputs): {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    nib.save(img, str(path))


def normalize_probability(data, src, verbose=True):
    data = np.asarray(data, dtype=np.float32)
    if not np.all(np.isfinite(data)):
        fatal(f"Nonfinite probability values in {src}")
    high = float(data.max())
    low = float(data.min())
    if low < -1e-3:
        fatal(f"Negative probabilistic input values in {src}: {low}")
    if 1.001 < high < 2.0:
        fatal(f"Ambiguous probability scale in {src}: max={high}; check manually")
    if 2.0 <= high <= 100.001:
        # Biancardi and other sources sometimes store percentage 0..100.
        data = data / 100.0
        if verbose:
            print(f"    {src.name}: detected percent-unit values (max={high:.3f}); divided by 100")
    elif high > 100.001:
        fatal(f"Values outside probability or percentage range in {src}: max={high}")
    if high <= 0:
        print(f"    WARNING: no positive probability voxels in {src.name}")
    return np.clip(data, 0, 1)


def call(cmd, log_file=None, env=None):
    print("  $ " + " ".join(str(x) for x in cmd), flush=True)
    if log_file is None:
        subprocess.run([str(x) for x in cmd], check=True, env=env)
    else:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        with log_file.open("a") as f:
            f.write("\n$ " + " ".join(str(x) for x in cmd) + "\n")
            f.flush()
            subprocess.run(
                [str(x) for x in cmd], check=True, stdout=f, stderr=subprocess.STDOUT, env=env
            )


def register(name, atlas_template, fixed, args):
    tdir = ATLAS / name / "template"
    xdir = tdir / "transforms"
    xdir.mkdir(parents=True, exist_ok=True)
    prefix = xdir / f"{name}_to_N10_MTw_"
    h5 = Path(str(prefix) + "Composite.h5")
    reg_template = tdir / f"{name}-template_AHEAD.nii.gz"
    res = args.reg_voxel_mm
    fixed_small = tdir / f"N10_MTw_fixed_{res:g}mm_for_registration.nii.gz"
    moving_small = tdir / f"{name}-moving_{res:g}mm_for_registration.nii.gz"
    log = tdir / "registration.log"
    if h5.exists() and not args.overwrite:
        fatal(f"Existing transform {h5}. Refusing reuse/overwrite; use --overwrite.")

    # Registration grid resolution is configurable, while transform
    # application is ALWAYS to the original full-resolution MTw grid.
    save_checked(
        resample_to_output(fixed, voxel_sizes=(res, res, res), order=1), fixed_small, args.overwrite
    )
    save_checked(
        resample_to_output(atlas_template, voxel_sizes=(res, res, res), order=1),
        moving_small,
        args.overwrite,
    )
    f = str(fixed_small)
    m = str(moving_small)
    command = [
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
        "Identity",
        "--transform",
        "Rigid[0.1]",
        "--metric",
        f"MI[{f},{m},1,32,Regular,0.25]",
        "--convergence",
        "[1000x500x250x100,1e-6,10]",
        "--shrink-factors",
        "8x4x2x1",
        "--smoothing-sigmas",
        "3x2x1x0vox",
        "--transform",
        "Affine[0.1]",
        "--metric",
        f"MI[{f},{m},1,32,Regular,0.25]",
        "--convergence",
        "[1000x500x250x100,1e-6,10]",
        "--shrink-factors",
        "8x4x2x1",
        "--smoothing-sigmas",
        "3x2x1x0vox",
    ]
    if args.registration == "syn":
        command += [
            "--transform",
            "SyN[0.1,3,0]",
            "--metric",
            f"MI[{f},{m},1,32,Regular,0.25]",
            "--convergence",
            "[80x50x30x10,1e-6,10]",
            "--shrink-factors",
            "8x4x2x1",
            "--smoothing-sigmas",
            "3x2x1x0vox",
        ]
    command += ["--verbose", "1"]
    env = os.environ.copy()
    env["ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS"] = str(args.threads)
    if log.exists() and args.overwrite:
        log.unlink()
    call(command, log, env)
    if not h5.is_file():
        fatal(f"ANTs completed but missing fresh composite transform: {h5}")
    if reg_template.exists() and not args.overwrite:
        fatal(f"Existing template output: {reg_template}")
    call(
        [
            "antsApplyTransforms",
            "-d",
            "3",
            "-i",
            str(tdir / CONFIG[name]["template"]),
            "-r",
            str(MTW),
            "-t",
            str(h5),
            "-n",
            "Linear",
            "-o",
            str(reg_template),
        ],
        log,
        env,
    )
    print(f"  Warped template: {reg_template}")
    return h5, reg_template, env


def ye_on_target(src_img, fixed, allow_interpolation):
    ijk = np.linalg.inv(src_img.affine) @ fixed.affine
    integer_grid = np.allclose(ijk, np.rint(ijk), atol=1e-4)
    if integer_grid:
        # No smoothing/interpolation: inverse flips and offsets are honored.
        # Matrix maps fixed indices directly to source voxel indices.
        from scipy.ndimage import affine_transform

        transform = np.rint(ijk).astype(int)
        src_data = np.asarray(src_img.dataobj)
        output = affine_transform(
            src_data,
            transform[:3, :3],
            offset=transform[:3, 3],
            output_shape=fixed.shape[:3],
            order=0,
            mode="constant",
            cval=0,
            prefilter=False,
        )
        return output, "integer-grid reindexing (no interpolation)"
    if not allow_interpolation:
        fatal(
            "Ye grid does not land on integer voxels in MTw. This can be valid "
            "for differing grids, but requires review. Pass "
            "--allow-ye-interpolation ONLY after verifying common MNI2009b space. "
            f"Target-to-Ye voxel matrix:\n{ijk}"
        )
    return resample_from_to(src_img, fixed, order=1).get_fdata(
        dtype=np.float32
    ), "affine-only linear resampling"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas", choices=["all", *CONFIG], default="all")
    p.add_argument(
        "--registration",
        choices=["syn", "affine"],
        default="syn",
        help="independent rigid+affine+SyN MI, or only rigid+affine MI",
    )
    p.add_argument("--threads", type=int, default=4)
    p.add_argument(
        "--reg-voxel-mm",
        type=float,
        default=1.0,
        help="registration optimization resolution (default 1mm; "
        "0.5mm requires substantially more RAM). "
        "Final output always uses the original full-resolution MTw grid.",
    )
    p.add_argument("--dry-run", action="store_true")
    p.add_argument(
        "--overwrite",
        action="store_true",
        help="regenerate transforms and replace NEW outputs; never touches archive/raw",
    )
    p.add_argument("--allow-ye-interpolation", action="store_true")
    p.add_argument(
        "--allow-mtw-grid-mismatch",
        action="store_true",
        help="override safety halt if N10 MTw and N10 MTsat grids differ",
    )
    args = p.parse_args()
    if not 0.45 <= args.reg_voxel_mm <= 2.0:
        p.error("--reg-voxel-mm must be between 0.45 and 2.0")
    if args.threads < 1:
        p.error("--threads must be >= 1")
    names = list(CONFIG) if args.atlas == "all" else [args.atlas]
    fixed = load(MTW)
    check = load(MTSAT)
    grids_match = fixed.shape[:3] == check.shape[:3] and np.allclose(
        fixed.affine, check.affine, atol=1e-4
    )
    print(f"MTw fixed image: {MTW}\n  shape={fixed.shape}, axes={nib.aff2axcodes(fixed.affine)}")
    print(f"MTw matches N10 MTsat grid: {grids_match}")
    if not grids_match and not args.allow_mtw_grid_mismatch:
        fatal(
            "Your MTw and MTsat averaged images have different grids. "
            "Investigate the reference space before running. "
            "(--allow-mtw-grid-mismatch only after validation)"
        )

    jobs = {}
    for name in names:
        t = ATLAS / name / "template" / CONFIG[name]["template"]
        template = load(t)
        sources = collect_sources(name)
        for raw, kind in sources:
            validate_source_geometry(load(raw), template, raw)
        jobs[name] = (template, t, sources)
        print(f"\n{name}: template={t} ({template.shape}, {nib.aff2axcodes(template.affine)})")
        print(f"  {len(sources)} ORIGINAL maps; types={set(kind for _, kind in sources)}")
        print("  examples:", ", ".join(s.name for s, _ in sources[:5]))
        print(
            f"  thresholds={CONFIG[name]['thresholds']}; output={ATLAS / name / 'registered_AHEAD'}"
        )

    if args.dry_run:
        print("\nPREFLIGHT COMPLETE. No files written. Check file selection/template identity.")
        return

    if any(n != "Ye" for n in names):
        if not shutil.which("antsRegistration") or not shutil.which("antsApplyTransforms"):
            fatal("ANTs not on PATH. In Ohio shell run: SCWRAP ants latest")

    for name in names:
        template, template_path, sources = jobs[name]
        tdir = ATLAS / name / "template"
        root = ATLAS / name / "registered_AHEAD"
        root.mkdir(parents=True, exist_ok=True)
        h5 = None
        if name != "Ye":
            print(f"\n=== Fresh independent ANTs registration: {name} -> N10 MTw ===", flush=True)
            h5, reg_template, env = register(name, template, fixed, args)
        else:
            print("\n=== Ye: preserve MNI2009b world coordinates; no deformable warp ===")
            reg_template = tdir / "Ye-template_AHEAD.nii.gz"
            tdata, how = ye_on_target(template, fixed, args.allow_ye_interpolation)
            save_checked(image_like_ref(tdata, fixed, np.float32), reg_template, args.overwrite)
            print(f"  Template: {reg_template}\n  Method: {how}")
        done = []
        for idx, (src, kind) in enumerate(sources, start=1):
            print(f"  [{idx}/{len(sources)}] {src.name} -> {kind}", flush=True)
            dest = root if kind == "label" else root / "probabilistic"
            out = dest / output_stem(name, src)
            if out.exists() and not args.overwrite:
                fatal(f"Existing registered output {out}; refusing to overwrite.")
            if name == "Ye":
                in_data, how = ye_on_target(load(src), fixed, args.allow_ye_interpolation)
            else:
                # Work on a temporary file to avoid output confusion and
                # ensure probability normalization/label verification afterward.
                with tempfile.TemporaryDirectory(prefix="atlaswarp_") as tmp:
                    tmpout = Path(tmp) / "warped.nii.gz"
                    interp = "NearestNeighbor" if kind == "label" else "Linear"
                    call(
                        [
                            "antsApplyTransforms",
                            "-d",
                            "3",
                            "-i",
                            str(src),
                            "-r",
                            str(MTW),
                            "-t",
                            str(h5),
                            "-n",
                            interp,
                            "-o",
                            str(tmpout),
                        ],
                        tdir / "registration.log",
                        env,
                    )
                    in_data = read_float(tmpout)
            if kind == "probability":
                data = normalize_probability(in_data, src)
                save_checked(image_like_ref(data, fixed, np.float32), out, args.overwrite)
                for thr in CONFIG[name]["thresholds"]:
                    mask = (data >= thr).astype(np.uint8)
                    threshold_name = f"binary_{thr:.2f}"
                    maskpath = root / threshold_name / out.name
                    save_checked(image_like_ref(mask, fixed, np.uint8), maskpath, args.overwrite)
            else:
                data = np.rint(in_data).astype(np.int16)
                save_checked(image_like_ref(data, fixed, np.int16), out, args.overwrite)
            done.append(str(out))
        if name == "Edlow":
            lut = ATLAS / "Edlow/raw/AAN_Brainstem_v2p0_Color_LUT_FreeSurfer.txt"
            if lut.is_file():
                lut_out = root / "Edlow_AAN.lut"
                if lut_out.exists() and not args.overwrite:
                    fatal(f"Existing lookup table: {lut_out}")
                shutil.copy2(lut, lut_out)
        manifest = {
            "atlas": name,
            "fixed": str(MTW),
            "fixed_grid": list(fixed.shape[:3]),
            "fixed_affine": fixed.affine.tolist(),
            "moving_template": str(template_path),
            "registered_template": str(reg_template),
            "registration_method": (
                "identity MNI2009b coordinates; no fitted warp"
                if name == "Ye"
                else f"fresh {args.registration} multistage ANTs MI"
            ),
            "registration_optimization_resolution_mm": args.reg_voxel_mm if name != "Ye" else None,
            "transform": str(h5) if h5 else None,
            "source_maps": [str(s) for s, _ in sources],
            "registered_maps": done,
            "thresholds": CONFIG[name]["thresholds"],
            "interpolation": {
                "probability": "linear" if name != "Ye" else "exact if integer-aligned",
                "label": "nearest-neighbor",
            },
            "WARNING": "A matching header/grid is not a validation of pontine or LC registration accuracy.",
        }
        manifest_path = tdir / "registration_manifest.json"
        if manifest_path.exists() and not args.overwrite:
            fatal(f"Existing manifest: {manifest_path}")
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
        print(f"  COMPLETE {name}: {len(done)} registered maps; QC BEFORE ANALYSIS: {reg_template}")

    print("\nALL DONE. Original raw/ and archive/ were not modified.")
    print("Inspect the warped T1 templates on MTw and LC ROIs carefully before quantitative use.")


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        sys.exit(1)
