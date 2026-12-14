BIDS="/data/pt_03187/data/in_vivo/bids"

MPM="$BIDS/derivatives/LORAKS/derivatives/LCPCA_distCorr/sub-011/ses-02/anat"

LC="$BIDS/sub-011/ses-02/anat"

OUT="$BIDS/derivatives/LORAKS/derivatives/LCslab_to_MPM/sub-011/ses-02/anat"

LC_OFF="$LC/sub-011_ses-02_mt-off_chunk-LCslab_MTR.nii"
LC_ON="$LC/sub-011_ses-02_mt-on_chunk-LCslab_MTR.nii"

# Initial header registration

flirt \
    -in "$LC_OFF" \
    -ref "$REF" \
    -applyxfm \
    -usesqform \
    -out "$OUT/LCmtOff_in_PDw_header.nii.gz"

# Bad rigid body registration

flirt \
    -in "$LC_OFF" \
    -ref "$REF" \
    -out "$OUT/LCmtOff_in_PDw_flirt.nii.gz" \
    -omat "$OUT/LCmtOff_to_PDw_flirt.mat" \
    -dof 6 \
    -cost normmi

# Code used to register (not very good use the first and fourth options)

flirt \
  -in "$LC_OFF" \
  -ref "$REF" \
  -usesqform \
  -nosearch \
  -cost normmi \
  -schedule "$FSLDIR/etc/flirtsch/sch3Dtrans_3dof" \
  -omat "$OUT/LCmtOff_to_PDw_translation.mat" \
  -out "$OUT/LCmtOff_in_PDw_translation.nii.gz"

# Register the other slab

flirt \
  -in "$LC_ON" \
  -ref "$REF" \
  -applyxfm \
  -usesqform \
  -interp trilinear \
  -out "$OUT/LCmtOn_in_PDw_header.nii.gz"
