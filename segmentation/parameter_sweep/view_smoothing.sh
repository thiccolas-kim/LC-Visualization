#!/usr/bin/env bash
# Inspect the parameter sweep in FSLeyes.
#
# Choose a class count or all to toggle smoothing levels against the N10 background. Read an
# earlier sweep only when the organized run is absent.
#
# Example from the project root
#     bash segmentation/parameter_sweep/view_smoothing.sh 4
#
# Source in the original export
#     30_Display-FCM-Cluster-Smoothing-Sweep.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac
lc_find_broad_experiment || exit 1

# View fixed-input FCM cluster/smoothing experiments with common backgrounds.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
SEG="$BASE/tissue_segmentation"
if [[ -d "$LC_EARLIER_SEG/4_groups/smoothing_0.10" ]]; then SEG="$LC_EARLIER_SEG"; fi
SWEEP="${LC_SWEEP_OUT:-$BASE/tissue_segmentation/clustering/FCM_parameter_sweep}"
if [[ -d "$SWEEP/4_groups/smoothing_0.10" ]]; then SEG="$SWEEP"; fi
EXP=N10_R1_MTsat_PD_Allen_Ye_4V
FSLEYES="$FSLEYES_BIN"
if [[ $# -gt 1 ]]; then
  echo "Usage: $0 [all|3|4|5]" >&2; exit 2
fi
mode="${1:-all}"
case "$mode" in all | 3 | 4 | 5) ;; *)
  echo "Usage: $0 [all|3|4|5]" >&2; exit 2
  ;;
esac
command -v "$FSLEYES" >/dev/null || {
  echo 'FSLeyes not on PATH; activate FSL first.' >&2; exit 1
}
args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
add_bg() {
  local p="$1" name="$2" lo="$3" hi="$4" vis="$5"
  [[ -f "$p" ]] || {
    echo "Missing background: $p" >&2; exit 1
  }
  args+=("$p" -n "$name" -ot volume -dr "$lo" "$hi")
  if [[ "$vis" == hidden ]]; then args+=(-d); fi
}
add_bg "$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz" 'N10 R1' 0.1 0.75 visible
add_bg "$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" 'N10 MTsat' 0 0.8 hidden
add_bg "$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" 'N10 PD' 0 170 hidden
add_bg "$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" 'N10 MTw Echo 1' 750 950 hidden
# Default visible result: 4 clusters/0.10 for all and 4; otherwise first available.
case "$mode" in all | 4) preferred='4:0.10' ;; 3) preferred='3:0.10' ;; 5) preferred='5:0.10' ;; esac
loaded=0
visible=0
for spec in "$preferred" 3:0.10 4:0.10 4:0.05 4:0.01 5:0.10; do
  k="${spec%:*}"
  s="${spec#*:}"
  if [[ "$mode" != all && "$mode" != "$k" ]]; then continue; fi
  if [[ "$spec" == "$preferred" && "$visible" == 1 ]]; then continue; fi
  p="$SEG/${k}_groups/smoothing_${s}/$EXP/${EXP}_fcm_rfcm-class.nii.gz"
  if [[ ! -f "$p" ]]; then
    echo "WARNING: missing $p" >&2; continue
  fi
  args+=("$p" -n "FCM R1 + MTsat + PD | ${k} clusters | smoothing ${s}" -ot label -l random -a 50)
  if [[ "$visible" == 1 ]]; then args+=(-d); fi
  visible=1
  loaded=$((loaded + 1))
done
((loaded > 0)) || {
  echo 'No matching segmentations found. Run sweep_smoothing.sh first.' >&2; exit 1
}
echo "Opening $loaded classification(s) in FSLeyes. Toggle one at a time."
exec "$FSLEYES" "${args[@]}"
