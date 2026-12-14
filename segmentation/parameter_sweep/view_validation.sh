#!/usr/bin/env bash
# Review four-class smoothing and confidence overlays.
#
# Open the saved validation outputs with the N10 reference. Select smoothing levels and
# membership thresholds for visual review.
#
# Example from the project root
#     bash segmentation/parameter_sweep/view_validation.sh smoothing
#
# Source in the original export
#     32_Display-FCM-Four-Cluster-Validation.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Display four-cluster smoothing experiments and high-membership candidate ROIs.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
SEG="$BASE/tissue_segmentation"
if [[ -d "$LC_EARLIER_SEG/4_groups/smoothing_0.10" ]]; then SEG="$LC_EARLIER_SEG"; fi
SWEEP="${LC_SWEEP_OUT:-$BASE/tissue_segmentation/clustering/FCM_parameter_sweep}"
if [[ -d "$SWEEP/4_groups/smoothing_0.10" ]]; then SEG="$SWEEP"; fi
ATL="$ROOT/atlases"
EXP=N10_R1_MTsat_PD_Allen_Ye_4V
FSLEYES="$FSLEYES_BIN"
SUMMARY="$SEG/FCM_R1_MTsat_PD_four_cluster_validation"
LOCAL="${LC_FCM_NEIGHBORHOOD:-LC_neighborhood_guard_1mm_outer_5mm}"
usage() { cat <<'HELP'
Usage:
  ./view_validation.sh [smoothing]
  ./view_validation.sh memberships [SMOOTHING] [THRESHOLD]
  ./view_validation.sh local [SMOOTHING] [THRESHOLD]
  ./view_validation.sh compare-local [THRESHOLD]
  ./view_validation.sh fuzzy [SMOOTHING]
  ./view_validation.sh atlas [SMOOTHING]
SMOOTHING: 0.01, 0.05, 0.10 (default), 0.20, 0.50
THRESHOLD: 0.70, 0.80 (default), 0.90
Optional LC_FCM_NEIGHBORHOOD selects a nondefault distance folder.
All modes load R1, MTsat, PD and MTw backgrounds; only R1 starts visible.
HELP
}
die() {
  echo "ERROR: $*" >&2; exit 1
}
mode="${1:-smoothing}"
s=0.10
t=0.80
case "$mode" in
  -h | --help | help)
    usage; exit 0
    ;;
  smoothing) [[ $# -le 1 ]] || die 'smoothing takes no extra arguments' ;;
  memberships | local)
    [[ $# -le 3 ]] || die 'Too many arguments'
    s="${2:-0.10}"
    t="${3:-0.80}"
    ;;
  compare-local)
    [[ $# -le 2 ]] || die 'Too many arguments'
    t="${2:-0.80}"
    ;;
  fuzzy | atlas)
    [[ $# -le 2 ]] || die 'Too many arguments'
    s="${2:-0.10}"
    ;;
  *)
    usage >&2; exit 2
    ;;
esac
case "$s" in 0.01 | 0.05 | 0.10 | 0.20 | 0.50) ;; *) die "Invalid smoothing $s" ;; esac
case "$t" in 0.70 | 0.80 | 0.90) ;; *) die "Invalid membership threshold $t" ;; esac
command -v "$FSLEYES" >/dev/null 2>&1 || die 'FSLeyes not on PATH; run from normal FSL terminal.'
args=(-s default -hc -wl 4.086349 -38.37062 -24.5 -xz 2415 -yz 2415 -zz 2415)
add() {
  local p="$1"; shift
  [[ -s "$p" ]] || die "Missing image: $p"
  args+=("$p" "$@")
}
folder() { printf '%s/4_groups/smoothing_%s/%s' "$SEG" "$1" "$EXP"; }
add "$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz" -n 'N10 R1' -ot volume -dr 0.1 0.75
add "$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" -n 'N10 MTsat' -ot volume -dr 0 0.8 -d
add "$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" -n 'N10 PD' -ot volume -dr 0 170 -d
add "$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" -n 'N10 MTw Echo 1' -ot volume -dr 750 950 -d
add_class() {
  local ss="$1"; shift
  add "$(folder "$ss")/${EXP}_fcm_rfcm-class.nii.gz" -n "FCM R1 + MTsat + PD | 4 clusters | smoothing $ss" -ot label -l random -a 50 "$@"
}
add_high() {
  local ss="$1" tt="$2" region="$3"; shift 3
  local path
  path="$(folder "$ss")/validation"
  if [[ "$region" == local ]]; then path="$path/$LOCAL"; fi
  add "$path/membership_$tt/high_membership_labels.nii.gz" -n "FCM $region | membership >= $tt | smoothing $ss" -ot label -l random -a 65 "$@"
}
add_ye() { add "$ATL/Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz" -n 'Ye LC prob0' -ot mask -mc 1 0 0 -t 0.5 1 -a 70 "$@"; }
case "$mode" in
  smoothing)
    add_class 0.10
    for ss in 0.01 0.05 0.20 0.50; do add_class "$ss" -d; done
    ;;
  memberships | local)
    region=whole
    [[ "$mode" == local ]] && region=local
    add_class "$s" -d
    for tt in "$t" 0.70 0.80 0.90; do
      if [[ "$tt" == "$t" && "${shown:-0}" == 1 ]]; then continue; fi
      if [[ "${shown:-0}" == 0 ]]; then
        add_high "$s" "$tt" "$region"
        shown=1
      else add_high "$s" "$tt" "$region" -d; fi
    done
    if [[ "$mode" == local ]]; then
      add "$SUMMARY/$LOCAL/LC_neighborhood_mask.nii.gz" -n 'LC neighborhood (guard excluded)' -ot mask -mc 0 1 1 -t 0.5 1 -a 25 -d
      add_ye
    fi
    ;;
  compare-local)
    add_high 0.10 "$t" local
    for ss in 0.01 0.05 0.20 0.50; do add_high "$ss" "$t" local -d; done
    add_ye
    ;;
  fuzzy)
    add_class "$s" -d
    for i in 1 2 3 4; do
      opts=()
      if [[ "$i" != 1 ]]; then opts+=(-d); fi
      add "$(folder "$s")/${EXP}_fcm_rfcm-mem$i.nii.gz" -n "FCM cluster $i membership | smoothing $s" -ot volume -cm hot -dr 0 1 -cr 0.05 1.01 -a 60 "${opts[@]}"
    done
    ;;
  atlas)
    add_class "$s"
    add "$ATL/Allen/registered_AHEAD/Allen_fourth_ventricle_boxclipped_N10.nii.gz" -n 'Allen fourth ventricle' -ot mask -mc 0 1 1 -t 0.5 1 -a 65 -d
    add_ye -d
    ed="$ATL/Edlow/registered_AHEAD/AAN_Brainstem_AHEAD.nii.gz"
    if [[ -s "$ed" ]]; then add "$ed" -n 'Edlow brainstem labels' -ot label -l random -a 65 -d; fi
    for roi in ML SCPCR SCPCT SCPSC; do
      for side in L R; do
        path="$ATL/Shi/registered_AHEAD/binary_0.35/${roi}${side}_AHEAD.nii.gz"
        prob="$ATL/Shi/registered_AHEAD/probabilistic/${roi}${side}_AHEAD.nii.gz"
        if [[ -s "$path" ]]; then
          add "$path" -n "Shi $roi $side (0.35)" -ot mask -mc 1 0.8 0 -t 0.5 1 -a 65 -d
        elif [[ -s "$prob" ]]; then
          add "$prob" -n "Shi $roi $side (0.35)" -ot volume -cm hot -dr 0.35 1 -cr 0.35 1.01 -a 65 -d
        else echo "WARNING: missing Shi $roi $side" >&2; fi
      done
    done
    ;;
esac
exec "$FSLEYES" "${args[@]}"
