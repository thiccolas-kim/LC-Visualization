#!/usr/bin/env bash
# View header-aligned MT-on and MT-off LC slabs over the PDw echo-sum reference.
# This script only changes FSLeyes display settings; it does not modify MRI data.
set -euo pipefail

BIDS="/data/pt_03187/data/in_vivo/bids"
OUT="$BIDS/derivatives/LORAKS/derivatives/LCslab_to_MPM/sub-011/ses-02/anat"

REF="$OUT/PDw_echoes_sum.nii.gz"
MT_OFF="$OUT/LCmtOff_in_PDw_header.nii.gz"
MT_ON="$OUT/LCmtOn_in_PDw_header.nii.gz"

if ! command -v fsleyes >/dev/null 2>&1; then
  echo "Error: fsleyes was not found in PATH." >&2
  echo "Start your FSL-enabled environment (e.g. using 'sc fsl') and run this script again." >&2
  exit 1
fi

for image in "$REF" "$MT_OFF" "$MT_ON"; do
  if [[ ! -f "$image" ]]; then
    echo "Error: Image not found: $image" >&2
    exit 1
  fi
done

# Initial crosshair location (scanner/world coordinates in mm):
# X = 4.567116, Y = -16.09998, Z = -17.62556
# Overlay intensity ranges and opacity:
#   PDw summed reference: 0–10000, 100% opacity
#   LC MT-off: 260–600, 50% opacity
#   LC MT-on: 220–500, 50% opacity
exec fsleyes \
  -ds world \
  -wl 4.567116 -16.09998 -17.62556 \
  "$REF" -dr 0 10000 \
  "$MT_OFF" -dr 260 600 -a 50 \
  "$MT_ON" -dr 220 500 -a 50
