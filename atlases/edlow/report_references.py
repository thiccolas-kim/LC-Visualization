#!/usr/bin/env python3
# Document the actual template and reference grids.
#
# Read the Edlow, Shi and AHEAD reference headers. Write atlas_reference_supplement.txt in
# the working directory. Run from a reports directory to keep the code folder clean.
#
# Example that writes files from the project root
#     python3 atlases/edlow/report_references.py
#
# Source in the original export
#     TDFDF.py

import argparse

if __name__ == "__main__":
    argparse.ArgumentParser(
        description="Document the actual template and reference grids. Read the Edlow, Shi and AHEAD reference headers. Write atlas_reference_supplement.txt in the working directory. Run from a reports directory to keep the code folder clean."
    ).parse_args()

from pathlib import Path
import nibabel as nib
import numpy as np

import os

BASE = Path(
    os.environ.get(
        "LC_DISPLAY_ROOT",
        "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
    )
)
ATL = BASE / "atlases"
AVG = BASE / "group_averages"

EDLOW = ATL / "Edlow"
SHI = ATL / "Shi"

REG = Path(os.environ.get("EDLOW_REG_OUT", EDLOW / "registered_AHEAD_from_2009c"))
QC = REG / "00_reference_QC"

MNI = EDLOW / "template/MNI152NLin2009cAsym"
TPL = "tpl-MNI152NLin2009cAsym_res-01"

PREP = REG / "03_brainstem_SyN/00_preparation"

references = {
    "Original Edlow reference": EDLOW / "template/Edlow-raw-template.nii.gz",
    "Original Shi reference": SHI / "template/Shi-raw-template.nii.gz",
    "MNI2009c full-head T1w": MNI / f"{TPL}_T1w.nii.gz",
    "MNI2009c skull-stripped T1w": MNI / f"{TPL}_desc-brain_T1w.nii.gz",
    "MNI2009c full-head PDw": MNI / f"{TPL}_PD.nii.gz",
    "MNI2009c brain-masked PDw": QC / "2009c_PDw_brain.nii.gz",
    "MNI2009c full-head T2w": MNI / f"{TPL}_T2w.nii.gz",
    "MNI2009c brain-masked T2w": QC / "2009c_T2w_brain.nii.gz",
    "MNI2009c brain mask": MNI / f"{TPL}_desc-brain_mask.nii.gz",
    "Original AHEAD R1 brain reference": BASE.parent / "sub-004/ses-02/anat/"
    "sub-004_ses-02_R1map_brain_ants-def0_tmp_trgimg0.nii",
    "Edlow prepared AHEAD R1 reference": QC / "AHEAD_R1_brain_1mm.nii.gz",
    "Bianciardi prepared AHEAD R1 reference": ATL / "Biancardi/registered_AHEAD_from_IIT/"
    "00_reference_QC/AHEAD_R1_brain_1mm.nii.gz",
    "N10 R1 group average": AVG / "MPM/R1map/N10/R1map_N10_mean.nii.gz",
    "N10 PD group average": AVG / "MPM/PDmap/N10/PDmap_N10_mean.nii.gz",
    "N10 MTsat group average": AVG / "MPM/MTsat/N10/MTsat_N10_mean.nii.gz",
    "N10 R2star group average": AVG / "MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz",
    "N10 MTw group average": AVG / "SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz",
    "SyN fixed R1 registration image": PREP / "fixed_R1_reg.nii.gz",
    "SyN fixed PD registration image": PREP / "fixed_PD_reg.nii.gz",
    "SyN brainstem metric mask": PREP / "brainstem_metric_mask.nii.gz",
    "Final Edlow LC": REG / "03_brainstem_SyN/03_T1w_PDw/atlas_final_5/LC.nii.gz",
}

# Include all N10 group-average source images.
for modality in ["MTw", "T1w", "PDw"]:
    for p in sorted((AVG / "SRC" / modality / "N10").glob("*_mean.nii*")):
        references[p.name] = p

# Include LC slab group averages.
for p in sorted((AVG / "LCslab/N10").glob("*_mean.nii*")):
    references[p.name] = p

output = Path("atlas_reference_supplement.txt")
report = []
headers = {}


def log(message=""):
    print(message)
    report.append(str(message))


for name, path in references.items():
    log("\n" + "=" * 70)
    log(name)
    log("=" * 70)
    log(f"PATH: {path}")

    if not path.is_file():
        log("STATUS: NOT FOUND")
        continue

    try:
        img = nib.load(str(path))
        data = img.get_fdata(dtype=np.float32)
    except Exception as exc:
        log(f"STATUS: ERROR: {exc}")
        continue

    headers[name] = (img.shape, img.affine.copy())

    finite = np.isfinite(data)
    nonzero = finite & (data != 0)

    log("STATUS: EXISTS")
    log(f"Resolved path: {path.resolve()}")
    log(f"Shape: {img.shape}")
    log(f"Voxel sizes (mm): {img.header.get_zooms()}")
    log(f"Orientation: {nib.aff2axcodes(img.affine)}")
    log(f"Data type: {img.get_data_dtype()}")
    log(f"qform code: {int(img.header['qform_code'])}")
    log(f"sform code: {int(img.header['sform_code'])}")

    log(f"Nonzero voxels: {np.count_nonzero(nonzero)}")
    log(f"Zero voxels: {np.mean(finite & (data == 0)) * 100:.2f}%")

    log("Affine:")
    log(np.array2string(img.affine, precision=6))

    if np.any(nonzero):
        values = data[nonzero]
        log(f"Nonzero minimum: {values.min():.6g}")
        log(f"Nonzero maximum: {values.max():.6g}")

    log("NOTE: Zero-valued background alone does not establish that an image is skull-stripped.")

    del data

# Identify references that share the same voxel grid.
log("\n" + "=" * 70)
log("GRID COMPATIBILITY")
log("=" * 70)

for reference_name in [
    "Original Edlow reference",
    "Edlow prepared AHEAD R1 reference",
    "N10 R1 group average",
    "SyN fixed R1 registration image",
]:
    if reference_name not in headers:
        continue

    shape, affine = headers[reference_name]

    log(f"\nImages sharing grid with: {reference_name}")

    for name, (other_shape, other_affine) in headers.items():
        if shape[:3] == other_shape[:3] and np.allclose(affine, other_affine, atol=1e-4, rtol=0):
            log(f"  MATCH: {name}")

output.write_text("\n".join(report) + "\n")
print(f"\nSaved report to: {output.resolve()}")
