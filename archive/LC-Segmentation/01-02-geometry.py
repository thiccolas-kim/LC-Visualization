import nibabel as nib
import numpy as np
import glob

files = sorted(glob.glob(
    "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/"
    "derivatives/LCPCA_distCorr/sub-011/ses-02/anat/"
    "*acq-PDw*part-mag*.nii"
))

assert len(files) == 6, f"Expected 6 echoes, found {len(files)}"

images = [nib.load(f) for f in files]

for img in images[1:]:
    assert img.shape == images[0].shape
    assert np.allclose(img.affine, images[0].affine, atol=1e-4)

print("All six PDw echoes have matching geometry.")
