from pathlib import Path
import numpy as np
import nibabel as nib

base = Path("/data/pt_03187/data/in_vivo/bids")
anat = base / "sub-011/ses-02/anat"

out = (base / "derivatives/LORAKS/derivatives/"
       "LCslab_to_MPM/sub-011/ses-02/anat")
out.mkdir(parents=True, exist_ok=True)

off_img = nib.load(str(anat / "sub-011_ses-02_mt-off_chunk-LCslab_MTR.nii"))
on_img  = nib.load(str(anat / "sub-011_ses-02_mt-on_chunk-LCslab_MTR.nii"))

assert off_img.shape == on_img.shape, "Image shapes differ"
assert np.allclose(off_img.affine, on_img.affine, atol=1e-4), \
    "Image affines differ: verify native registration first"

off = off_img.get_fdata(dtype=np.float32)
on = on_img.get_fdata(dtype=np.float32)

# Exclude background and near-zero denominators
positive = off[np.isfinite(off) & (off > 0)]
assert positive.size > 0, "MT-off has no positive signal"

floor = 0.01 * np.percentile(positive, 99)
valid = np.isfinite(off) & np.isfinite(on) & (off > floor) & (on >= 0)

mtr = np.full(off.shape, np.nan, dtype=np.float32)
mtr[valid] = 100 * (off[valid] - on[valid]) / off[valid]

result = nib.Nifti1Image(mtr, off_img.affine, off_img.header.copy())
result.header.set_data_dtype(np.float32)

path = out / "LCslab_MTR_native.nii.gz"
nib.save(result, str(path))

mask = nib.Nifti1Image(
    valid.astype(np.uint8), off_img.affine, off_img.header.copy()
)
mask.header.set_data_dtype(np.uint8)
nib.save(mask, str(out / "LCslab_MTR_validMask_native.nii.gz"))

print("Saved:", path)
print("Valid voxels:", np.count_nonzero(valid))
print("MTR percentiles (5, 50, 95):",
      np.percentile(mtr[valid], [5, 50, 95]))
