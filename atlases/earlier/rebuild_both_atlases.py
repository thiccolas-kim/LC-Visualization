#!/usr/bin/env python3
# Rebuild the paired Bianciardi and Edlow displays.
#
# Use the existing AHEAD atlas products. Earlier combined display files move to a
# timestamped backup before replacement.
#
# Example that writes files from the project root
#     python3 atlases/earlier/rebuild_both_atlases.py
#
# Source in the original export
#     19_rebuild-biancardi-edlow.py

"""Rebuild Bianciardi and Edlow combined AHEAD-space display NIfTIs.

Requires: numpy, nibabel. Run on the cluster where the atlas directories live.
Read-only on raw/, template/, and registered_AHEAD/. Any existing display
outputs with the same names are moved to a timestamped 0_Display/archive/ folder.
"""

from __future__ import annotations
import argparse

if __name__ == "__main__":
    argparse.ArgumentParser(
        description="Rebuild the paired Bianciardi and Edlow displays. Use the existing AHEAD atlas products. Earlier combined display files move to a timestamped backup before replacement."
    ).parse_args()

import os

import csv
from datetime import datetime, timezone
from pathlib import Path
import shutil
import tempfile

import nibabel as nib
import numpy as np

ROOT = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
        + "/atlases"
    )
)
REFERENCE = Path(
    (
        os.environ.get("LC_BIDS_ROOT", "/data/pt_03187/data/in_vivo/bids")
        + "/derivatives/LORAKS/derivatives/nighres/sub-004/ses-02/anat/sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii"
    )
)
DISPLAY = ROOT / "0_Display"


def must_exist(path: Path) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"Expected file is missing: {path}")
    return path


def load_checked(path: Path, ref: nib.spatialimages.SpatialImage):
    img = nib.load(str(must_exist(path)))
    if len(img.shape) != 3 or img.shape != ref.shape[:3]:
        raise ValueError(f"AHEAD shape mismatch for {path}: {img.shape} vs {ref.shape}")
    if not np.allclose(img.affine, ref.affine, rtol=0, atol=1e-3):
        raise ValueError(
            f"AHEAD affine mismatch for {path}. This may be an old MTw-space "
            "registration; do not combine images until the spaces match."
        )
    return img


def img_data(path: Path, ref):
    return np.asanyarray(load_checked(path, ref).dataobj)


def write_nifti(path: Path, arr: np.ndarray, ref):
    path.parent.mkdir(parents=True, exist_ok=True)
    header = ref.header.copy()
    header.set_data_dtype(arr.dtype)
    header.set_slope_inter(1, 0)
    image = nib.Nifti1Image(arr, ref.affine, header)
    qform, qcode = ref.get_qform(coded=True)
    sform, scode = ref.get_sform(coded=True)
    if qform is not None:
        image.set_qform(qform, int(qcode))
    if sform is not None:
        image.set_sform(sform, int(scode))
    nib.save(image, str(path))


def write_key(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["label_value", "source", "voxels_in_source_mask"])
        writer.writerows(rows)


def find_nii(directory: Path):
    if not directory.is_dir():
        raise FileNotFoundError(f"Missing directory: {directory}")
    return sorted(
        p for p in directory.iterdir() if p.is_file() and p.name.endswith((".nii", ".nii.gz"))
    )


def stem(path: Path):
    return path.name.removesuffix(".nii.gz").removesuffix(".nii")


def binary_mask(path: Path, ref):
    data = img_data(path, ref)
    if not np.isfinite(data).all():
        raise ValueError(f"Invalid values in {path}")
    if np.any((data != 0) & (data != 1)):
        raise ValueError(f"Not a binary 0/1 mask: {path}")
    return data != 0


def build_bianciardi(stage: Path, ref):
    probability_dir = ROOT / "Biancardi/registered_AHEAD/labels_probabilistic"
    probability_names = {stem(p) for p in find_nii(probability_dir)}
    if len(probability_names) < 40:
        raise ValueError(
            f"Only {len(probability_names)} registered probability maps found; "
            "expected the complete Bianciardi atlas, not a partial set."
        )
    for threshold in ("0.25", "0.35"):
        directory = ROOT / "Biancardi/registered_AHEAD" / f"labels_thresholded_binary_{threshold}"
        maps = find_nii(directory)
        threshold_names = {stem(p) for p in maps}
        if threshold_names != probability_names or len(maps) != len(probability_names):
            raise ValueError(
                f"Threshold-{threshold} masks do not match registered probability maps. "
                f"Missing: {sorted(probability_names - threshold_names)}; "
                f"Extra: {sorted(threshold_names - probability_names)}. "
                "Not creating a partial composite."
            )
        # Keep the same ID order for both thresholds; LC gets final priority.
        maps.sort(key=lambda p: (stem(p).lower().startswith("lc_"), stem(p).lower()))
        by_name = {stem(p).lower(): p for p in maps}
        if not {"lc_l", "lc_r"}.issubset(by_name):
            raise ValueError(f"LC_l and LC_r maps missing from {directory}")
        if len(maps) >= 65535:
            raise ValueError("Too many labels for uint16 output")

        combined = np.zeros(ref.shape[:3], dtype=np.uint16)
        key = []
        for label_id, path in enumerate(maps, 1):
            mask = binary_mask(path, ref)
            count = int(np.count_nonzero(mask))
            combined[mask] = label_id  # LC last: LC takes precedence in overlaps.
            key.append((label_id, stem(path), count))
            if count == 0:
                print(f"WARNING: empty {threshold} mask: {path.name}")
            del mask

        full_name = f"Biancardi_{threshold}_combined.nii.gz"
        write_nifti(stage / "full" / full_name, combined, ref)
        write_key(stage / "full" / f"Biancardi_{threshold}_labels.tsv", key)
        del combined

        lc = np.zeros(ref.shape[:3], dtype=np.uint16)
        lc[binary_mask(by_name["lc_l"], ref)] = 1
        lc[binary_mask(by_name["lc_r"], ref)] = 2
        lc_name = f"Biancardi_{threshold}_LC.nii.gz"
        write_nifti(stage / "LC" / lc_name, lc, ref)
        print(f"Bianciardi {threshold}: {len(maps)} maps, full + LC-only created")
        del lc


def build_edlow(stage: Path, ref):
    directory = ROOT / "Edlow/registered_AHEAD"
    files = {
        name: must_exist(directory / ("AAN_" + name + "_AHEAD.nii.gz"))
        for name in ("Brainstem", "LC", "LC_L", "LC_R")
    }

    # AAN_Brainstem is a discrete labeled volume. Preserve its native IDs.
    base = img_data(files["Brainstem"], ref)
    if not np.isfinite(base).all() or np.any(base < 0):
        raise ValueError("Edlow brainstem label image contains invalid values")
    if not np.allclose(base, np.rint(base), atol=1e-4):
        raise ValueError("Edlow brainstem map is not discrete/integer-valued")
    highest = int(np.max(base))
    if highest > 65532:
        raise ValueError("Edlow label IDs exceed available uint16 range")
    combined = np.asarray(np.rint(base), dtype=np.uint16).copy()
    del base

    lc = np.zeros(ref.shape[:3], dtype=np.uint16)
    # General LC, then left/right override it and the brainstem where they overlap.
    sources = [("LC", 1), ("LC_L", 2), ("LC_R", 3)]
    key = [(0, "background", 0)]
    for name, offset in sources:
        data = img_data(files[name], ref)
        if not np.isfinite(data).all():
            raise ValueError(f"Invalid Edlow LC image: {files[name]}")
        mask = data > 0
        count = int(mask.sum())
        combined[mask] = highest + offset
        lc[mask] = offset
        key.append((highest + offset, name, count))
        if count == 0:
            print(f"WARNING: Edlow {name} is empty")
        del data, mask

    write_nifti(stage / "full/Edlow_combined.nii.gz", combined, ref)
    write_nifti(stage / "LC/Edlow_LC.nii.gz", lc, ref)
    write_key(stage / "full/Edlow_added_LC_labels.tsv", key)
    print(f"Edlow: brainstem IDs preserved (max {highest}), LC overlays added")
    del lc, combined


def main():
    ref = nib.load(str(must_exist(REFERENCE)))
    DISPLAY.mkdir(parents=True, exist_ok=True)
    # Stage everything before replacing any prior user-visible display files.
    with tempfile.TemporaryDirectory(prefix="_new_composites_", dir=DISPLAY) as tmp:
        stage = Path(tmp)
        build_bianciardi(stage, ref)
        build_edlow(stage, ref)

        # Alternate path used by some historical display scripts.
        # Symlinks point to canonical 0_Display/LC without duplicating large files.
        for filename in (
            "Biancardi_0.25_LC.nii.gz",
            "Biancardi_0.35_LC.nii.gz",
            "Edlow_LC.nii.gz",
        ):
            alias = stage / "full/LC" / filename
            alias.parent.mkdir(parents=True, exist_ok=True)
            alias.symlink_to(Path("../../LC") / filename)

        generated = sorted(p for p in stage.rglob("*") if p.is_file() or p.is_symlink())
        existing = [
            p
            for p in generated
            if (DISPLAY / p.relative_to(stage)).exists()
            or (DISPLAY / p.relative_to(stage)).is_symlink()
        ]
        backup = None
        if existing:
            timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            backup = DISPLAY / "archive" / f"before_combined_rebuild_{timestamp}"
            if backup.exists():
                raise FileExistsError(backup)
            for old in existing:
                dest = DISPLAY / old.relative_to(stage)
                archive_dest = backup / old.relative_to(stage)
                archive_dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(dest), str(archive_dest))
        for src in generated:
            dest = DISPLAY / src.relative_to(stage)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(src), str(dest))

        print("\nDone. New outputs:")
        for src in generated:
            print(" ", DISPLAY / src.relative_to(stage))
        if backup:
            print("\nExisting display files archived in:", backup)
        else:
            print("\nNo pre-existing files with these names to archive.")


if __name__ == "__main__":
    main()
