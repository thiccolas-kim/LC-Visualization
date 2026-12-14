#!/usr/bin/env bash
# Compare class labels and memberships within the candidate mask.
#
# Use the same all9 or mtw-slabs choice as fit_candidate_classes. Select compare,
# memberships or inputs to inspect the corresponding saved products.
#
# Example from the project root
#     bash segmentation/candidate_mask/view_candidate_classes.sh mtw-slabs compare 4
#
# Source in the original export
#     67_Display-FCM-Final-LC-Mask-All9.sh
#     69_Display-FCM-Final-LC-Mask-MTw-Slabs.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Read-only viewer; one FCM classification visible at a time by default.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
case "${1:-}" in
  all9)
    tag=All9
    channels=(R1 R2star MTsat PD MTw PDw T1w LCslab_MTon LCslab_MToff)
    ;;
  mtw-slabs)
    tag=MTw_Slabs
    channels=(MTw LCslab_MTon LCslab_MToff)
    ;;
  *)
    echo 'Choose all9 or mtw-slabs, followed by compare, memberships or inputs.' >&2; exit 2
    ;;
esac
shift
OUT="$(lc_candidate_directory "$tag")"
ATL="$ROOT/atlases"
FSLEYES="$FSLEYES_BIN"
usage() { echo "Usage: $0 {all9|mtw-slabs} [compare|memberships|inputs] [2|3|4|5] [MTw|PDw|T1w|R1|R2star|MTsat|PD|LCslab_MTon|LCslab_MToff]"; }
die() {
  echo "ERROR: $*" >&2; exit 1
}
case "${1:-}" in -h | --help | help)
  usage; exit 0
  ;;
esac
[[ $# -le 3 ]] || die 'Too many arguments'
mode="${1:-compare}"
k="${2:-4}"
bg="${3:-MTw}"
case "$mode" in compare | memberships | inputs) ;; *)
  usage; exit 2
  ;;
esac
case "$k" in 2 | 3 | 4 | 5) ;; *) die 'K must be 2, 3, 4 or 5' ;; esac
command -v "$FSLEYES" >/dev/null || die 'Activate FSL on ohio.'
[[ -s "$OUT/manifest.json" ]] || die 'Run fit_candidate_classes.sh for the selected channel set first.'
args=(-s default -hc -izv -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
add() {
  local p="$1"; shift
  [[ -s "$p" ]] || die "Missing $p"
  args+=("$p" "$@")
}
case "$bg" in
  MTw)
    p="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
    dr=(-dr 750 950)
    ;;
  PDw | T1w)
    p="$BASE/SRC/$bg/N10/${bg}_echo-01_N10_mean.nii.gz"
    dr=()
    ;;
  R1)
    p="$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz"
    dr=(-dr 0.1 0.75)
    ;;
  R2star)
    p="$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz"
    dr=(-dr 0 50)
    ;;
  MTsat)
    p="$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
    dr=(-dr 0 0.8)
    ;;
  PD)
    p="$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
    dr=(-dr 0 170)
    ;;
  LCslab_MTon)
    p="$BASE/LCslab/N10/LCslab_mt-on_N10_mean.nii.gz"
    dr=()
    ;;
  LCslab_MToff)
    p="$BASE/LCslab/N10/LCslab_mt-off_N10_mean.nii.gz"
    dr=()
    ;;
  *)
    usage; exit 2
    ;;
esac
add "$p" -ot volume "${dr[@]}" -n "N10 | $bg | original background"
# All normalized inputs are tiny cropped images; load only in inputs mode.
if [[ "$mode" == inputs ]]; then
  for c in "${channels[@]}"; do
    opts=(-d)
    [[ "$c" != "$bg" ]] || opts=()
    add "$OUT/normalized_inputs/${c}_normalized.nii.gz" -ot volume -dr 0.001 1 -cr 0.0005 1.01 -cm greyscale -n "FCM input | $c | N4 + normalized" "${opts[@]}"
  done
fi
add "$OUT/requested_mask.nii.gz" -ot mask -mc 0.75 0.25 1 -t 0.5 1 -a 30 -n 'Final LC candidate mask | requested' -d
add "$OUT/effective_mask.nii.gz" -ot mask -mc 0 1 0 -t 0.5 1 -a 30 -n 'FCM | shared effective mask' -d
add "$OUT/excluded_coverage_mask.nii.gz" -ot mask -mc 1 0.4 0 -t 0.5 1 -a 65 -n 'FCM | excluded coverage' -d
for j in 2 3 4 5; do
  opts=(-d)
  if [[ "$mode" == compare && "$j" == "$k" ]]; then opts=(); fi
  add "$OUT/${j}_groups/N10_FinalLC_N4_${tag}_K${j}_fcm_rfcm-class.nii.gz" -ot label -l random -a 50 -n "FCM | N4 | $tag | $j clusters" "${opts[@]}"
done
if [[ "$mode" == memberships ]]; then
  for ((i = 1; i <= k; i++)); do
    opts=(-d)
    [[ "$i" != 1 ]] || opts=()
    add "$OUT/${k}_groups/N10_FinalLC_N4_${tag}_K${k}_fcm_rfcm-mem${i}.nii.gz" -ot volume -cm hot -dr 0 1 -cr 0.05 1.01 -a 60 -n "FCM | K=$k | membership $i" "${opts[@]}"
  done
fi
lut="$ATL/0_Display/common_brainstem.lut"
[[ -s "$lut" ]] || die "Missing $lut"
# Ye can obscure the tiny clusters, so load but initially hide it.
add "$ATL/0_Display/full/Ye_combined.nii.gz" -ot label -l "$lut" -a 100 -n 'Ye | LC probability bands' -d
printf 'Opening %s (K=%s, background=%s). Cluster numbers and colors are not matched across K.\n' "$mode" "$k" "$bg"
exec "$FSLEYES" "${args[@]}"
