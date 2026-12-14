#!/usr/bin/env python3
# Rebuild the two Bianciardi threshold displays only.
#
# Read registered maps at 0.25 and 0.35. This rebuild leaves the Edlow registrations alone.
#
# Example that writes files from the project root
#     python3 atlases/earlier/rebuild_bianciardi.py
#
# Source in the original export
#     19_rebuild-biancardi-display_only.py

"""Rebuild Bianciardi AHEAD-space combined display overlays (0.25 and 0.35).

Does NOT read, archive, overwrite, or otherwise modify Edlow's registered maps,
transforms, templates, or display images. Edlow SyN composites already exist.

Requires numpy and nibabel in your cluster's Python environment.
"""

from __future__ import annotations
import argparse

if __name__ == "__main__":
    argparse.ArgumentParser(
        description="Rebuild the two Bianciardi threshold displays only. Read registered maps at 0.25 and 0.35. This rebuild leaves the Edlow registrations alone."
    ).parse_args()

import os

import csv
import shutil
import tempfile
from datetime import datetime, timezone
from pathlib import Path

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
REG = ROOT / "Biancardi" / "registered_AHEAD"


def nifti_files(directory: Path) -> dict[str, Path]:
    if not directory.is_dir():
        raise FileNotFoundError(f"Required directory missing: {directory}")
    found = {}
    for p in sorted(directory.iterdir()):
        if not p.is_file() or not p.name.endswith((".nii", ".nii.gz")):
            continue
        name = p.name.removesuffix(".nii.gz").removesuffix(".nii")
        if name in found:
            raise RuntimeError(f"Duplicate NIfTI stem in {directory}: {name}")
        found[name] = p
    return found


def get_binary_mask(path: Path, ref):
    img = nib.load(str(path))
    if len(img.shape) != 3 or img.shape != ref.shape[:3]:
        raise ValueError(f"Shape mismatch: {path}: {img.shape} != {ref.shape}")
    if not np.allclose(img.affine, ref.affine, rtol=0, atol=1e-3):
        raise ValueError(f"Affine mismatch: {path}")
    data = np.asanyarray(img.dataobj)
    if not np.isfinite(data).all() or np.any((data != 0) & (data != 1)):
        raise ValueError(f"Not a finite binary 0/1 mask: {path}")
    return data != 0


def save_nifti(path: Path, data: np.ndarray, ref):
    path.parent.mkdir(parents=True, exist_ok=True)
    header = ref.header.copy()
    header.set_data_dtype(np.uint16)
    header.set_slope_inter(1, 0)
    img = nib.Nifti1Image(data.astype(np.uint16, copy=False), ref.affine, header)
    qform, qc = ref.get_qform(coded=True)
    sform, sc = ref.get_sform(coded=True)
    if qform is not None:
        img.set_qform(qform, int(qc))
    if sform is not None:
        img.set_sform(sform, int(sc))
    nib.save(img, str(path))


def build_composites(stage: Path, ref):
    probabilities = nifti_files(REG / "labels_probabilistic")
    if len(probabilities) < 40:
        raise RuntimeError(f"Only {len(probabilities)} registered probability maps found")
    source_names = set(probabilities)
    print(f"Registered Bianciardi probability maps: {len(probabilities)}")

    for threshold in ("0.25", "0.35"):
        maps = nifti_files(REG / f"labels_thresholded_binary_{threshold}")
        if set(maps) != source_names:
            missing = sorted(source_names - set(maps))
            extra = sorted(set(maps) - source_names)
            raise RuntimeError(
                f"Threshold {threshold} is incomplete: missing={missing}; extra={extra}"
            )
        if not {"LC_l", "LC_r"}.issubset(maps):
            raise RuntimeError(f"Threshold {threshold} is missing LC_l or LC_r")

        # Stable label IDs for both thresholds. Overlapping LC gets priority.
        ordered = sorted(maps, key=lambda name: (name.lower().startswith("lc_"), name.lower()))
        if len(ordered) >= 65535:
            raise RuntimeError("Too many labels for uint16")
        combined = np.zeros(ref.shape[:3], dtype=np.uint16)
        key = []
        for label_id, name in enumerate(ordered, start=1):
            mask = get_binary_mask(maps[name], ref)
            voxel_count = int(np.count_nonzero(mask))
            combined[mask] = label_id
            key.append((label_id, name, voxel_count))
            if voxel_count == 0:
                print(f"WARNING: Empty mask {name} at {threshold}")
            del mask

        out = stage / "full" / f"Biancardi_{threshold}_combined.nii.gz"
        save_nifti(out, combined, ref)
        del combined

        lookup = stage / "full" / f"Biancardi_{threshold}_labels.tsv"
        lookup.parent.mkdir(parents=True, exist_ok=True)
        with lookup.open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["label_value", "source", "voxels_in_source_mask"])
            writer.writerows(key)

        lc = np.zeros(ref.shape[:3], dtype=np.uint16)
        lc[get_binary_mask(maps["LC_l"], ref)] = 1
        lc[get_binary_mask(maps["LC_r"], ref)] = 2
        lc_out = stage / "full" / "LC" / f"Biancardi_{threshold}_LC.nii.gz"
        save_nifti(lc_out, lc, ref)
        del lc

        # Compatibility alias for scripts using 0_Display/LC instead of full/LC.
        alias = stage / "LC" / f"Biancardi_{threshold}_LC.nii.gz"
        alias.parent.mkdir(parents=True, exist_ok=True)
        alias.symlink_to(Path("../full/LC") / lc_out.name)

        print(f"Bianciardi {threshold}: {len(maps)} masks; full and LC overlays staged")


def publish(stage: Path):
    generated = sorted(p for p in stage.rglob("*") if p.is_file() or p.is_symlink())
    # Only Bianciardi names may be generated or replaced.
    if not generated or any(not p.name.startswith("Biancardi_") for p in generated):
        raise RuntimeError("Unsafe output selection: expected only Bianciardi files")

    existing = [
        p
        for p in generated
        if (DISPLAY / p.relative_to(stage)).exists()
        or (DISPLAY / p.relative_to(stage)).is_symlink()
    ]
    if existing:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        backup = DISPLAY / "archive" / f"before_Bianciardi_composite_rebuild_{stamp}"
        for p in existing:
            dest = DISPLAY / p.relative_to(stage)
            old = backup / p.relative_to(stage)
            old.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(dest), str(old))
        print(f"Previous Bianciardi display files archived: {backup}")

    for p in generated:
        dest = DISPLAY / p.relative_to(stage)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(p), str(dest))
        print(f"INSTALLED: {dest}")


def main():
    if not REFERENCE.is_file():
        raise FileNotFoundError(f"AHEAD fixed reference missing: {REFERENCE}")
    ref = nib.load(str(REFERENCE))
    DISPLAY.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="_bianciardi_composites_", dir=DISPLAY) as temp:
        stage = Path(temp)
        build_composites(stage, ref)
        publish(stage)

    print("\nEdlow SyN files were not changed.")
    for path in (
        DISPLAY / "full" / "Edlow_combined.nii.gz",
        DISPLAY / "full" / "LC" / "Edlow_LC.nii.gz",
    ):
        print(f"Edlow existing: {'FOUND' if path.is_file() else 'MISSING'}: {path}")
    print("\nCheck in FSLeyes: bash atlases/earlier/view_atlas_library.sh compare Biancardi")


if __name__ == "__main__":
    main()
