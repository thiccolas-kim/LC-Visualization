# run after running sc fsl latest



# find echoes

BIDS="/data/pt_03187/data/in_vivo/bids"

MPM="$BIDS/derivatives/LORAKS/derivatives/LCPCA_distCorr/sub-011/ses-02/anat"

LC="$BIDS/sub-011/ses-02/anat"

OUT="$BIDS/derivatives/LORAKS/derivatives/LCslab_to_MPM/sub-011/ses-02/anat"

mkdir -p "$OUT"

shopt -s nullglob

PDW=(
  "$MPM"/sub-011_ses-02_acq-PDw_rec-loraksRsos_echo-*_flip-1_mt-off_part-mag_desc-LCPCAout_desc-undistortedJac_MPM.nii
)

printf '%s\n' "${PDW[@]}"

echo "Found ${#PDW[@]} PDw echoes"


# perform summation

REF="$OUT/PDw_echoes_sum.nii.gz"

if [[ ${#PDW[@]} -ne 6 ]]; then
    echo "Expected six PDw echoes"
else
    if [[ ! -e "$REF" ]]; then
        fslmaths "${PDW[0]}" \
            -add "${PDW[1]}" \
            -add "${PDW[2]}" \
            -add "${PDW[3]}" \
            -add "${PDW[4]}" \
            -add "${PDW[5]}" \
            "$REF" -odt float
    else
        echo "Reference already exists; not overwriting"
    fi
fi


# check inital alignment using existing alignment (NOT USED TESTING)

LC_OFF="$LC/sub-011_ses-02_mt-off_chunk-LCslab_MTR.nii"
LC_ON="$LC/sub-011_ses-02_mt-on_chunk-LCslab_MTR.nii"

flirt \
    -in "$LC_OFF" \
    -ref "$REF" \
    -applyxfm \
    -usesqform \
    -out "$OUT/LCmtOff_in_PDw_header.nii.gz"

# align using intensities

flirt \
    -in "$LC_OFF" \
    -ref "$REF" \
    -out "$OUT/LCmtOff_in_PDw_flirt.nii.gz" \
    -omat "$OUT/LCmtOff_to_PDw_flirt.mat" \
    -dof 6 \
    -cost normmi
