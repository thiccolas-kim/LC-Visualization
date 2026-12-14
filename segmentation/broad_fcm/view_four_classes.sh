#!/usr/bin/env bash
# Inspect four-class results from the broad experiment.
#
# Select raw or N4 and choose the channel set. Class, memberships and compare control the
# FSLeyes layers.
#
# Example from the project root
#     bash segmentation/broad_fcm/view_four_classes.sh raw qMRI class
#
# Source in the original export
#     57_Display-N4-FCM-Four-Groups.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Read-only viewer for the November 26 N4/raw FCM experiments.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
SEG="${LC_BROAD_FCM:-$BASE/tissue_segmentation/N4_FCM_Allen_Ye_4V_N10}/04_segmentation"
FSLEYES="$FSLEYES_BIN"
usage() { echo "Usage: $0 [N4|raw] [All7|qMRI|Source|R1_MTsat_PD] [class|memberships|compare]"; }
die() {
  echo "ERROR: $*" >&2; exit 1
}
case "${1:-}" in -h | --help | help)
  usage; exit 0
  ;;
esac
[[ $# -le 3 ]] || {
  usage >&2; exit 2
}
branch="${1:-N4}"
experiment="${2:-All7}"
mode="${3:-class}"
case "$branch" in N4 | raw) ;; *) die 'Choose N4 or raw' ;; esac
case "$experiment" in All7 | qMRI | Source | R1_MTsat_PD) ;; *) die 'Unknown experiment' ;; esac
case "$mode" in class | memberships | compare) ;; *) die 'Choose class, memberships or compare' ;; esac
command -v "$FSLEYES" >/dev/null || die 'FSLeyes not available; activate FSL on ohio.'
shopt -s nullglob
get_class() {
  local folder="$SEG/$1/4_groups/$experiment"
  local -a candidates=("$folder"/*_rfcm-class.nii.gz "$folder"/*_rfcm-class.nii)
  [[ ${#candidates[@]} -eq 1 ]] || {
    echo "Expected exactly one FCM classification in $folder; found ${#candidates[@]}." >&2
    echo 'Check available outputs:' >&2
    find "$SEG" -type f -name '*_rfcm-class.nii*' 2>/dev/null >&2 || true; return 1
  }
  [[ -s "${candidates[0]}" ]] || return 1
  printf '%s\n' "${candidates[0]}"
}
cls=$(get_class "$branch") || die 'Selected result is missing or ambiguous; no fallback to another experiment.'
stem="${cls%_rfcm-class.nii*}"
# Existing image geometry is retained; no resampling or output creation.
args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
add() {
  local path="$1"; shift
  [[ -s "$path" ]] || die "Missing image: $path"
  args+=("$path" "$@")
}
add "$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz" -ot volume -dr 0.1 0.75 -n 'N10 | R1'
add "$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz" -ot volume -dr 0 50 -n 'N10 | R2*' -d
add "$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" -ot volume -dr 0 0.8 -n 'N10 | MTsat' -d
add "$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" -ot volume -dr 0 170 -n 'N10 | PD' -d
add "$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" -ot volume -dr 750 950 -n 'N10 | MTw Echo 1' -d
add "$BASE/SRC/PDw/N10/PDw_echo-01_N10_mean.nii.gz" -ot volume -n 'N10 | PDw Echo 1' -d
add "$BASE/SRC/T1w/N10/T1w_echo-01_N10_mean.nii.gz" -ot volume -n 'N10 | T1w Echo 1' -d
opts=()
[[ "$mode" != memberships ]] || opts=(-d)
add "$cls" -ot label -l random -a 50 -n "FCM | $branch | $experiment | 4 groups" "${opts[@]}"
if [[ "$mode" == memberships ]]; then
  for i in 1 2 3 4; do
    mem="${stem}_rfcm-mem${i}.nii.gz"
    [[ -s "$mem" ]] || mem="${stem}_rfcm-mem${i}.nii"
    opts=()
    [[ "$i" == 1 ]] || opts=(-d)
    add "$mem" -ot volume -cm hot -dr 0 1 -cr 0.05 1.01 -a 60 -n "FCM | $branch | $experiment | Membership $i" "${opts[@]}"
  done
elif [[ "$mode" == compare ]]; then
  other=raw
  [[ "$branch" == N4 ]] || other=N4
  othercls=$(get_class "$other") || die 'Comparison result missing or ambiguous.'
  add "$othercls" -ot label -l random -a 50 -n "FCM | $other | $experiment | 4 groups" -d
fi
printf 'Opening: %s\n' "$cls"
printf 'Backgrounds: original N10 contrasts (not N4-normalized inputs).\n'
[[ "$mode" != compare ]] || printf 'Note: cluster IDs/colors are not necessarily matched across runs.\n'
exec "$FSLEYES" "${args[@]}"
