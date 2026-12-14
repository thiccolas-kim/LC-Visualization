import nibabel as nib
import numpy as np

BIDS = "/data/pt_03187/data/in_vivo/bids"
ANAT = f"{BIDS}/sub-011/ses-02/anat"

off = nib.load(f"{ANAT}/sub-011_ses-02_mt-off_chunk-LCslab_MTR.nii")
on = nib.load(f"{ANAT}/sub-011_ses-02_mt-on_chunk-LCslab_MTR.nii")

print("MT-off shape:", off.shape)
print("MT-on shape:", on.shape)

print("Same shape:", off.shape == on.shape)
print("Same affine:", np.allclose(off.affine, on.affine, atol=1e-4))

print("MT-off sform/qform codes:",
      int(off.header["sform_code"]), int(off.header["qform_code"]))
print("MT-on sform/qform codes:",
      int(on.header["sform_code"]), int(on.header["qform_code"]))
