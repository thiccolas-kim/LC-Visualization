#!/usr/bin/env python3
# Audit LC labels in registered and combined Bianciardi volumes.
#
# Compare the registered LC voxels with the display labels. Use the printed diagnostics
# before rebuilding any overlays.
#
# Example from the project root
#     python3 atlases/earlier/audit_bianciardi_lc.py
#
# Source in the original export
#     20_diagnose_bianciardi_lc.py

"""Read-only LC audit for Bianciardi registered atlas and combined FSLeyes overlays.

No input/output NIfTI files are modified. Requires nibabel and numpy.
"""

from __future__ import annotations
import os

import argparse
import csv
from pathlib import Path
import sys

import nibabel as nib
import numpy as np

DEFAULT_ROOT = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
        + "/atlases"
    )
)


def load(path: Path):
    if not path.is_file():
        print(f"  MISSING: {path}")
        return None
    img = nib.load(str(path))
    if len(img.shape) != 3:
        print(f"  ERROR: Expected 3D image: {path}")
        return None
    data = np.asanyarray(img.dataobj)
    return img, data


def print_stats(label: str, path: Path, ref_img=None):
    item = load(path)
    if item is None:
        return None
    img, data = item
    nonzero = int(np.count_nonzero(data))
    minimum = float(np.nanmin(data))
    maximum = float(np.nanmax(data))
    print(f"  {label}: voxels>0={nonzero:,}  min={minimum:.6g}  max={maximum:.6g}")
    print(f"    {path}")
    if ref_img is not None:
        same = img.shape == ref_img.shape and np.allclose(
            img.affine, ref_img.affine, rtol=0, atol=1e-3
        )
        print(f"    Same grid as composite: {same}")
    return img, data


def label_key(path: Path):
    if not path.is_file():
        return {}
    with path.open(newline="") as f:
        records = csv.DictReader(f, delimiter="\t")
        return {row["source"]: int(row["label_value"]) for row in records}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=DEFAULT_ROOT, help="atlases root")
    args = p.parse_args()
    root = args.root
    reg = root / "Biancardi" / "registered_AHEAD"
    display = root / "0_Display" / "full"

    for threshold in ("0.25", "0.35"):
        print(f"\n========== Bianciardi threshold {threshold} ==========")
        composite_path = display / f"Biancardi_{threshold}_combined.nii.gz"
        composite_item = print_stats("Full composite", composite_path)
        if composite_item is None:
            print("RESULT: Full composite is missing. Rebuild required.")
            continue
        comp_img, comp = composite_item
        key = label_key(display / f"Biancardi_{threshold}_labels.tsv")
        print("  Label IDs according to lookup:", {n: key.get(n) for n in ("LC_l", "LC_r")})

        for name in ("LC_l", "LC_r"):
            print(f"\n  [{name}]")
            prob_path = reg / "labels_probabilistic" / f"{name}.nii.gz"
            prob = print_stats("Registered probability", prob_path, comp_img)
            if prob is not None:
                _, p_data = prob
                print(
                    f"    Probability voxels >= {threshold}: {int(np.count_nonzero(p_data >= float(threshold))):,}"
                )
                del p_data

            mask_path = reg / f"labels_thresholded_binary_{threshold}" / f"{name}.nii.gz"
            mask = print_stats("Thresholded mask", mask_path, comp_img)
            if mask is None:
                continue
            _, m_data = mask
            m = m_data > 0
            mask_n = int(np.count_nonzero(m))
            label_id = key.get(name)
            if label_id is None:
                print(f"    ERROR: {name} absent from label lookup table")
            else:
                composited_n = int(np.count_nonzero(comp == label_id))
                retained_n = int(np.count_nonzero(comp[m] == label_id))
                print(f"    LC label ID in composite: {label_id}")
                print(f"    Voxels bearing that label: {composited_n:,}")
                print(f"    Mask voxels retaining the LC label: {retained_n:,} / {mask_n:,}")
                if mask_n == 0:
                    print(
                        "    DIAGNOSIS: LC mask EMPTY at this threshold; must inspect probability distribution."
                    )
                elif retained_n == mask_n:
                    print(
                        "    DIAGNOSIS: LC is PRESENT in combined file; check FSLeyes settings/position."
                    )
                elif retained_n < mask_n:
                    print(
                        "    DIAGNOSIS: Some LC voxels overwritten or omitted by combination; investigate!"
                    )
            del m_data, m

        lc_path = display / "LC" / f"Biancardi_{threshold}_LC.nii.gz"
        if not lc_path.is_file():
            lc_path = root / "0_Display" / "LC" / f"Biancardi_{threshold}_LC.nii.gz"
        print_stats("LC-only composite", lc_path, comp_img)

    print("\nRead-only diagnostic finished. No images or files were modified.")


if __name__ == "__main__":
    main()
