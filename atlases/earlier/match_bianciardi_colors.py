#!/usr/bin/env python3
# Apply the shared anatomical colors to the Bianciardi displays.
#
# Read existing threshold masks and the common lookup table. Rebuild only the Bianciardi
# display images.
#
# Example that writes files from the project root
#     python3 atlases/earlier/match_bianciardi_colors.py
#
# Source in the original export
#     21_fix_bianciardi_common_colors.py

"""Rebuild only Bianciardi display images using the EXISTING shared FSLeyes LUT.

Reads registered_AHEAD threshold masks; never edits masks, atlas templates,
registration transforms, common_brainstem.lut, or other atlas display files.
Requires numpy and nibabel. Run on the Ohio cluster.
"""

import argparse

if __name__ == "__main__":
    argparse.ArgumentParser(
        description="Apply the shared anatomical colors to the Bianciardi displays. Read existing threshold masks and the common lookup table. Rebuild only the Bianciardi display images."
    ).parse_args()

import os
from pathlib import Path
from datetime import datetime, timezone
import re
import shutil
import tempfile
import csv
import numpy as np
import nibabel as nib

ATLAS = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
        + "/atlases"
    )
)
DISPLAY = ATLAS / "0_Display"
REG = ATLAS / "Biancardi" / "registered_AHEAD"
LUT = DISPLAY / "common_brainstem.lut"

# The original shared palette, NOT newly generated colors.
# Bianciardi was originally displayed with these seven bilateral groups.
COLORS = {
    "LPB": "#F08436",
    "LDTg_CGPn": "#8753C7",
    "PTg": "#23B59C",
    "SubC": "#DC5A96",
    "MPB": "#E7B21F",
    "PnO_PnC": "#986A39",
    "LC": "#2986DE",  # Always last, to preserve LC in overlaps.
}


def lookup_colors(path):
    """Parse FSLeyes LUT rows: value R G B [A] name."""
    result = []
    for line in path.read_text().splitlines():
        bits = line.split()
        if not bits or bits[0].startswith("#") or len(bits) < 4:
            continue
        try:
            value = int(bits[0])
            rgb = np.array([float(x) for x in bits[1:4]], dtype=float)
        except ValueError:
            continue
        if np.max(rgb) > 1.0:
            rgb /= 255.0
        result.append((value, rgb, line))
    if not result:
        raise RuntimeError(f"No valid FSLeyes LUT rows found: {path}")
    return result


def rgb_from_hex(color):
    return np.array([int(color[i : i + 2], 16) / 255 for i in (1, 3, 5)])


def label_mapping():
    lut_rows = lookup_colors(LUT)
    mapping = {}
    for group, hex_color in COLORS.items():
        rgb = rgb_from_hex(hex_color)
        matches = [(idx, row) for idx, c, row in lut_rows if np.max(np.abs(c - rgb)) < 0.012]
        if not matches:
            raise RuntimeError(
                f"{group}: {hex_color} not found in {LUT}. "
                "STOP: cannot safely reproduce the existing color convention."
            )
        # If multiple values share a color, pick the first; the colors remain identical.
        # Maintain original shared numeric IDs rather than inventing 1..76 IDs.
        mapping[group] = matches[0][0]
        print(f"  {group:10s} -> shared LUT ID {matches[0][0]}  {hex_color}")
    if len(set(mapping.values())) != len(mapping):
        raise RuntimeError(
            "Two anatomical groups resolved to the same LUT ID; refusing to merge them."
        )
    if not 0 < max(mapping.values()) < 65536:
        raise RuntimeError("LUT label outside supported uint16 range")
    return mapping


def normalized(name):
    return re.sub("[^a-z0-9]", "", name.lower())


def find_mask(folder, group, side):
    wanted = normalized(group + "_" + side)
    candidates = [
        p
        for p in folder.iterdir()
        if p.is_file()
        and p.name.endswith((".nii", ".nii.gz"))
        and normalized(p.name.removesuffix(".nii.gz").removesuffix(".nii")) == wanted
    ]
    if len(candidates) != 1:
        raise RuntimeError(
            f"Expected one mask for {group}_{side} under {folder}; found: {candidates}"
        )
    return candidates[0]


def save_nifti(dest, data, ref):
    hdr = ref.header.copy()
    hdr.set_data_dtype(np.uint16)
    hdr.set_slope_inter(1, 0)
    out = nib.Nifti1Image(data, ref.affine, hdr)
    out.set_qform(*ref.get_qform(coded=True))
    out.set_sform(*ref.get_sform(coded=True))
    nib.save(out, str(dest))


def main():
    print("Reading existing common palette:", LUT)
    ids = label_mapping()
    stage_files = {}
    with tempfile.TemporaryDirectory(prefix=".bianciardi_common_colors_", dir=DISPLAY) as tmp:
        stage = Path(tmp)
        for threshold in ("0.25", "0.35"):
            folder = REG / f"labels_thresholded_binary_{threshold}"
            if not folder.is_dir():
                raise FileNotFoundError(folder)
            paths = {
                (group, side): find_mask(folder, group, side)
                for group in COLORS
                for side in ("l", "r")
            }
            ref = nib.load(str(paths[("LC", "l")]))
            full = np.zeros(ref.shape, dtype=np.uint16)
            lc_only = np.zeros(ref.shape, dtype=np.uint16)
            summary = []
            for group in COLORS:  # LC last, preserving it in overlaps
                for side in ("l", "r"):
                    path = paths[(group, side)]
                    img = nib.load(str(path))
                    if img.shape != ref.shape or not np.allclose(img.affine, ref.affine, atol=1e-3):
                        raise RuntimeError(f"Grid mismatch: {path}")
                    mask = np.asarray(img.dataobj) > 0
                    count = int(np.count_nonzero(mask))
                    if group == "LC" and not count:
                        raise RuntimeError(f"LC mask unexpectedly empty: {path}")
                    full[mask] = ids[group]
                    if group == "LC":
                        lc_only[mask] = ids["LC"]
                    summary.append([group, side, ids[group], count])
                    print(f"  {threshold} {group}_{side}: {count:,} voxels")
            # Mandatory check: every thresholded LC voxel is the expected shared LUT ID.
            for side in ("l", "r"):
                mask = np.asarray(nib.load(str(paths[("LC", side)])).dataobj) > 0
                assert np.all(full[mask] == ids["LC"])
            for relative, array in (
                (f"full/Biancardi_{threshold}_combined.nii.gz", full),
                (f"full/LC/Biancardi_{threshold}_LC.nii.gz", lc_only),
            ):
                output = stage / relative
                output.parent.mkdir(parents=True, exist_ok=True)
                save_nifti(output, array, ref)
                stage_files[relative] = output
            key = stage / f"full/Biancardi_{threshold}_labels.tsv"
            with key.open("w", newline="") as f:
                writer = csv.writer(f, delimiter="\t")
                writer.writerow(["source", "side", "shared_LUT_ID", "voxels_in_mask"])
                writer.writerows(summary)
            stage_files[str(key.relative_to(stage))] = key
        # After successful staging and LC validation, archive ONLY Bianciardi old displays.
        backup = (
            DISPLAY
            / "archive"
            / (
                "before_Bianciardi_shared_LUT_fix_"
                + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
            )
        )
        for relative in stage_files:
            existing = DISPLAY / relative
            if existing.exists() or existing.is_symlink():
                old = backup / relative
                old.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(existing), str(old))
        for relative, staged in stage_files.items():
            target = DISPLAY / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(staged), str(target))
            print("UPDATED:", target)
        print("Previous Bianciardi displays archived in:", backup)
    print("Done. Original LUT, registrations, and Edlow files unchanged.")
    print("Run: bash atlases/earlier/view_atlas_library.sh compare Biancardi")


if __name__ == "__main__":
    main()
