#!/usr/bin/env bash
# Browse the selected atlas, segmentation and candidate-mask views.
#
# Use list for the preset names or dry-run lc to inspect a command. The selected
# registration branches are IIT 05, Edlow 03 and Shi via Edlow 03.
#
# Example from the project root
#     bash viewers/present_results.sh list
#
# Source in the original export
#     70_LC-Presentation-FSLeyes-fixed.sh
#     70_LC-Presentation-FSLeyes.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../paths.sh" || exit 1
lc_find_broad_experiment || exit 1

# Read-only presentation launcher, using selected atlas registrations and FCM outputs.
set -euo pipefail
shopt -s nullglob
ROOT="$LC_DISPLAY_ROOT"
BASE="$ROOT/group_averages"
ATL="$ROOT/atlases"
SEG="$BASE/tissue_segmentation"
B="${IIT_REG_OUT:-$ATL/Biancardi/registered_AHEAD_from_IIT}"
BS="$B/03_brainstem_SyN/05_T1w_T2w"
BF="$BS/atlas_final_5"
E="${EDLOW_REG_OUT:-$ATL/Edlow/registered_AHEAD_from_2009c}"
ES="$E/03_brainstem_SyN/03_T1w_PDw"
EF="$ES/atlas_final_5"
S="$ATL/Shi/registered_AHEAD_from_Edlow03/display"
Y="$ATL/0_Display/full/Ye_combined.nii.gz"
YL="$ATL/0_Display/common_brainstem.lut"
FSLEYES=$FSLEYES_BIN
SELF=$(realpath "$0")
usage() { cat <<'EOF'
present_results.sh [menu|list|check|dry-run PRESET|PRESET] [arguments]
Atlas registration and anatomy:
  bianciardi [MTw|R1|PD|MTsat]      IIT SyN 05 + selected nuclei + Ye
  edlow [MTw|R1|PD|MTsat]           SyN 03 + full native-ID AAN labels + Ye
  shi [MTw|R1|PD|MTsat]             new Shi tracts + registered 2009c template + Ye
  atlases [background]             all selected atlases + Allen anatomy masks
  lc [background]                  LC-only comparison: Ye, Bianciardi, Edlow
  templates                        all final registered template contrasts (toggle)
  bia-stages [T1w|T2w|FA]           fixed, global, regional rigid, similarity, SyN
  edlow-stages [T1w|T2w|PDw]         same stages for Edlow (and Shi)
  bia-native                       IIT templates + original LC probability maps
  edlow-native                     original MNI6 template + original AAN atlas
  ye-native                        original Ye template + probability threshold maps
  ye [background]                  original Ye bands alone on N10 background
  adil                             native ex-vivo data + labels (if available)
FCM and mask:
  contrasts [background]           original nine MRI contrasts + Ye
  broad [4|5] [background]         earlier N4 qMRI/All7/Source/R1-MTsat-PD results
  broad-inputs [qMRI|All7|Source|R1_MTsat_PD] [N4|raw]
  bias-compare [qMRI|All7|Source|R1_MTsat_PD] [background]
  mask-steps [background]          broad qMRI K4, isolated cluster, expansion, Ye, union
  final-mask [background]          final union + original Ye + LC atlases
  all9 [2|3|4|5] [background]      latest nine-channel sweep
  mtw-slabs [2|3|4|5] [background]  latest three-channel sweep
  compare [2|3|4|5] [background]   All9 vs MTw+slabs at same K (not matched labels)
  inputs [all9|mtw-slabs] [background]  exact normalized input volumes + K2-5 results
  memberships [all9|mtw-slabs] [K] [background]
Backgrounds: MTw (default), R1, R2star, MTsat, PD, PDw, T1w, LCslab_MTon, LCslab_MToff
Run check before the meeting. Missing optional overlays are reported, never substituted
with old registrations. Missing required files stop that preset only. No MRI data modified.
EOF
}
die() {
  echo "ERROR: $*" >&2; exit 1
}
warn() { echo "WARNING: $*" >&2; }
# Select exact archived experiment from retain_candidate_union.sh's provenance, or still-active path.
oldexp() {
  [[ -d "$LC_BROAD_FCM" ]] || die "Missing broad FCM experiment: $LC_BROAD_FCM"
  printf '%s\n' "$LC_BROAD_FCM"
}
finalmask() { if [[ -s "$SEG/final_mask/LC_candidate_mask.nii.gz" ]]; then printf '%s\n' "$SEG/final_mask/LC_candidate_mask.nii.gz"; else printf '%s\n' "$(oldexp)/06_cluster2_Ye20_union/Cluster2_expanded15_plus_Ye_expanded20_mask.nii.gz"; fi; }
# Collect required missing files for a useful preflight report.
args=()
missing=0
optional=0
nimg=0
need() { if [[ ! -s "$1" ]]; then
  echo "MISSING: $1" >&2
  missing=$((missing + 1)); return 1
fi; }
add() {
  local p=$1; shift
  if need "$p"; then
    args+=("$p" "$@")
    nimg=$((nimg + 1))
  fi
}
opt() {
  local p=$1; shift
  if [[ -s "$p" ]]; then add "$p" "$@"; else
    warn "Optional overlay unavailable: $p"
    optional=$((optional + 1))
  fi
}
# State per overlay, rather than simultaneously showing several anatomical images.
vol() {
  local p=$1 name=$2 state=$3; shift 3
  local -a d=()
  [[ "$state" == on ]] || d=(-d)
  add "$p" -ot volume -n "$name" "$@" "${d[@]}"
}
lab() {
  local p=$1 lut=$2 name=$3 state=$4 alpha=${5:-65}
  local -a d=()
  [[ "$state" == on ]] || d=(-d)
  if [[ "$lut" != random ]]; then need "$lut" || return 0; fi
  add "$p" -ot label -l "$lut" -a "$alpha" -n "$name" "${d[@]}"
}
mask() {
  local p=$1 name=$2 state=$3 r=$4 g=$5 b=$6 alpha=${7:-45}
  local -a d=()
  [[ "$state" == on ]] || d=(-d)
  add "$p" -ot mask -mc "$r" "$g" "$b" -t 0.5 1 -a "$alpha" -n "$name" "${d[@]}"
}
zoom() {
  local z=$1 x=$2 y=$3 zz=$4
  args=(-s default -hc -izv -wl "$x" "$y" "$zz" -xz "$z" -yz "$z" -zz "$z")
}
closeup() { zoom 2415 4.086349 -38.37062 -24.5; }
wide() { zoom 1600 0 -38.37062 -17; }
background() {
  local c=${1:-MTw} state=${2:-on} p
  local -a dr=()
  case "$c" in
    MTw)
      p="$BASE/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
      dr=(-dr 750 950)
      ;;
    T1w | PDw) p="$BASE/SRC/$c/N10/${c}_echo-01_N10_mean.nii.gz" ;;
    R1)
      p="$BASE/MPM/R1map/N10/R1map_N10_mean.nii.gz"
      dr=(-dr .1 .75)
      ;;
    R2star)
      p="$BASE/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz"
      dr=(-dr 0 50)
      ;;
    PD)
      p="$BASE/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
      dr=(-dr 0 170)
      ;;
    MTsat)
      p="$BASE/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
      dr=(-dr 0 .8)
      ;;
    LCslab_MTon)
      p="$BASE/LCslab/N10/LCslab_mt-on_N10_mean.nii.gz"
      dr=(-dr 220 500 -cr 0.01 100000)
      ;;
    LCslab_MToff)
      p="$BASE/LCslab/N10/LCslab_mt-off_N10_mean.nii.gz"
      dr=(-dr 220 500 -cr 0.01 100000)
      ;;
    *) die "Unknown background $c" ;; esac
  vol "$p" "N10 | $c | original" "$state" "${dr[@]}"
}
bg() {
  if [[ "$1" == LCslab_* ]]; then background MTw; fi
  background "$1"
}
ye() { lab "$Y" "$YL" 'Ye | original probability bands (header-aligned)' "$1" 100; }
bia() { lab "$BF/display/combined_0.35.nii.gz" "$BF/common_brainstem_IIT.lut" 'Bianciardi 05 | selected 5 nuclei | 0.35' "$1"; }
edlow() { if [[ -s "$EF/AAN_Brainstem_nativeIDs_crop.nii.gz" && -s "$EF/Edlow_full_common_colors.lut" ]]; then lab "$EF/AAN_Brainstem_nativeIDs_crop.nii.gz" "$EF/Edlow_full_common_colors.lut" 'Edlow 03 | full AAN atlas' "$1"; else
  warn 'Full AAN display/LUT unavailable; showing selected five from same registration'
  lab "$EF/Edlow_03_combined.nii.gz" "$EF/common_brainstem_Edlow.lut" 'Edlow 03 | selected 5 nuclei' "$1"
fi; }
shi() { lab "$S/Shi_0.35_combined.nii.gz" "$S/common_brainstem.lut" 'Shi | Edlow 03 chain | selected 5 tracts | 0.35' "$1"; }
# Distinct source colours for LC-only comparison, independent of atlas LUT labels.
# LC maps contain categorical IDs, not necessarily 1: use volume clipping for >0.
lc_layer() {
  local p=$1 name=$2 state=$3 r=$4 g=$5 b=$6
  local -a d=()
  [[ "$state" == on ]] || d=(-d)
  add "$p" -ot mask -mc "$r" "$g" "$b" -t 0.5 100000 -a 55 -n "$name" "${d[@]}"
}
other_lcs() {
  lc_layer "$BF/display/LC_0.35.nii.gz" 'Bianciardi 05 | LC 0.35 (cyan)' "$1" 0 1 1
  lc_layer "$EF/LC.nii.gz" 'Edlow 03 | LC (magenta)' "$1" 1 0 1
}
allen() {
  local f="$ATL/Allen/registered_AHEAD/Allen_fourth_ventricle_N10.nii.gz"
  opt "$ATL/Allen/registered_AHEAD/Allen_brainstem_N10_grid.nii.gz" -ot mask -mc .6 .6 .6 -t .5 1 -a 20 -n 'Allen | brainstem' -d
  opt "$f" -ot mask -mc .2 .6 1 -t .5 1 -a 35 -n 'Allen | fourth ventricle' -d
}
registered_templates() {
  local family=$1 state=$2 c
  case "$family" in bia) for c in T1w T2w FA; do
    vol "$BS/${c}_aligned.nii.gz" "IIT | SyN 05 | $c" "$state"
    state=off
  done ;; edlow) for c in T1w T2w PDw; do
    vol "$ES/${c}_aligned.nii.gz" "2009c | SyN 03 | $c" "$state"
    state=off
  done ;; esac
}
family() {
  case "$1" in all9)
    tag=All9
    channels=(R1 R2star MTsat PD MTw PDw T1w LCslab_MTon LCslab_MToff)
    ;;
  mtw-slabs)
    tag=MTw_Slabs
    channels=(MTw LCslab_MTon LCslab_MToff)
    ;;
  *) die 'Choose all9 or mtw-slabs' ;; esac
  out="$(lc_candidate_directory "$tag")"
}
kcheck() { [[ "$1" =~ ^[2345]$ ]] || die 'K must be 2, 3, 4 or 5'; }
latest_class() {
  local k=$1 state=$2
  lab "$out/${k}_groups/N10_FinalLC_N4_${tag}_K${k}_fcm_rfcm-class.nii.gz" random "$tag | K=$k (labels local to run)" "$state" 50
}
latest_masks() {
  mask "$out/requested_mask.nii.gz" "$tag | requested mask" off .75 .25 1 30
  mask "$out/effective_mask.nii.gz" "$tag | effective coverage" off 0 1 0 30
  mask "$out/excluded_coverage_mask.nii.gz" "$tag | excluded coverage" off 1 .4 0 65
}
latest_inputs() {
  local c
  for c in "${channels[@]}"; do vol "$out/normalized_inputs/${c}_normalized.nii.gz" "$tag | actual N4 normalized input | $c" off -dr .001 1 -cr .0005 1.01; done
}
oldclass() {
  local folder=$1 name=$2 state=$3
  local -a p=("$folder"/*_rfcm-class.nii.gz "$folder"/*_rfcm-class.nii)
  if [[ ${#p[@]} != 1 ]]; then
    echo "MISSING/AMBIGUOUS classification: $folder (${#p[@]} found)" >&2
    missing=$((missing + 1)); return 0
  fi
  lab "${p[0]}" random "$name" "$state" 50
}
# Optional historic K5 runs: do not require results which were never generated.
oldoptional() {
  local folder=$1 name=$2
  local -a p=("$folder"/*_rfcm-class.nii.gz "$folder"/*_rfcm-class.nii)
  if [[ ${#p[@]} == 1 ]]; then lab "${p[0]}" random "$name" off 50; else
    warn "Optional historical result absent/ambiguous: $folder"
    optional=$((optional + 1))
  fi
}
oldchannels() { case "$1" in qMRI) channels=(R1 R2star MTsat PD) ;; All7) channels=(R1 R2star MTsat PD MTw PDw T1w) ;; Source) channels=(MTw PDw T1w) ;; R1_MTsat_PD) channels=(R1 MTsat PD) ;; *) die 'Unknown broad FCM experiment' ;; esac; }
# Native-space presets deliberately never overlay N10 data.
make() {
  local mode=$1; shift
  local c k b0 x branch contrast p lut dir state
  closeup
  case "$mode" in
    bianciardi | edlow | shi)
      wide
      bg "${1:-MTw}"
      if [[ "$mode" == bianciardi ]]; then
        registered_templates bia off
        bia on
      elif [[ "$mode" == edlow ]]; then
        registered_templates edlow off
        edlow on
      else
        registered_templates edlow off
        shi on
      fi
      ye on
      ;;
    ye)
      bg "${1:-MTw}"
      ye on
      ;;
    atlases)
      wide
      bg "${1:-MTw}"
      allen
      bia on
      edlow on
      shi on
      ye on
      ;;
    lc)
      bg "${1:-MTw}"
      other_lcs on
      lab "$BF/display/LC_0.25.nii.gz" "$BF/common_brainstem_IIT.lut" 'Bianciardi | LC 0.25 alternative' off 65
      ye_mask_optional
      ye on
      ;;
    templates)
      wide
      bg R1
      vol "$B/00_reference_QC/AHEAD_R1_brain_1mm.nii.gz" 'AHEAD | fixed R1 1mm' off
      registered_templates bia off
      registered_templates edlow off
      bia off
      edlow off
      shi off
      ye off
      ;;
    bia-stages | edlow-stages)
      wide
      contrast=${1:-T1w}
      if [[ "$mode" == bia-stages ]]; then
        dir=$B
        x=$BS
        case "$contrast" in T1w) b0=R1 ;; T2w) b0=PD ;; FA) b0=MTsat ;; *) die 'Choose T1w/T2w/FA' ;; esac
      else
        dir=$E
        x=$ES
        case "$contrast" in T1w) b0=R1 ;; T2w | PDw) b0=PD ;; *) die 'Choose T1w/T2w/PDw' ;; esac
      fi
      bg "$b0"
      vol "$dir/00_reference_QC/AHEAD_R1_brain_1mm.nii.gz" 'AHEAD | global fixed R1' off
      vol "$dir/01_global_rigid/${contrast}_rigid.nii.gz" "Global rigid | $contrast" off
      vol "$dir/02_brainstem_linear/multi/01_rigid/${contrast}_aligned.nii.gz" "Regional rigid | $contrast" off
      vol "$dir/02_brainstem_linear/multi/02_similarity/${contrast}_aligned.nii.gz" "Regional similarity | $contrast" off
      vol "$x/${contrast}_aligned.nii.gz" "Selected SyN | $contrast" off
      if [[ "$mode" == bia-stages ]]; then bia off; else edlow off; fi
      ye off
      ;;
    bia-native)
      args=(-s default -hc -izv)
      dir="$ATL/Biancardi/template/IIT"
      vol "$dir/IITmean_t1_256.nii.gz" 'IIT native | T1w' on
      vol "$dir/T2w.nii.gz" 'IIT native | T2w' off
      vol "$dir/FA.nii.gz" 'IIT native | FA' off
      dir="$ATL/Biancardi/raw/1a.BrainstemNucleiAtlas_IIT/labels_probabilistic"
      for c in L R; do
        p=("$dir"/[Ll][Cc]_"$c".nii.gz "$dir"/[Ll][Cc]_"${c,,}".nii.gz)
        if [[ ${#p[@]} == 1 ]]; then add "${p[0]}" -ot volume -cm hot -dr 0 1 -cr .25 1.01 -a 65 -n "Native LC $c | probability"; else
          warn "Native LC $c file absent/ambiguous"
          optional=$((optional + 1))
        fi
      done
      ;;
    edlow-native)
      args=(-s default -hc -izv)
      vol "$ATL/Edlow/template/Edlow-raw-template.nii.gz" 'Edlow | original MNI6 template' on
      lut="$EF/Edlow_full_common_colors.lut"
      if [[ -s "$lut" ]]; then lab "$ATL/Edlow/raw/AAN_Brainstem_MNI152_1mm_v2p0.nii" "$lut" 'Edlow | native AAN IDs' on; else lab "$ATL/Edlow/raw/AAN_Brainstem_MNI152_1mm_v2p0.nii" random 'Edlow | native AAN IDs (random colours)' on; fi
      ;;
    ye-native)
      args=(-s default -hc -izv)
      vol "$ATL/Ye/template/Ye-raw-template.nii" 'Ye | original native template' on
      for c in 0 5 25; do
        state=off
        [[ "$c" != 0 ]] || state=on
        vol "$ATL/Ye/raw/LCTMP_n53_5SD_prob${c}.nii.gz" "Ye native | prob$c" "$state" -cm hot -cr .000001 100000 -a 55
      done
      ;;
    adil)
      args=(-s default -hc -izv)
      dir="$ATL/Adil/template/native_nifti"
      vol "$dir/GRE_0p2mm.nii.gz" 'Adil | native GRE' on
      for c in b0 dwi fa md ad rd; do vol "$dir/$c.nii.gz" "Adil | native $c" off; done
      lut="$dir/Adil_native.lut"
      [[ -s "$lut" ]] || lut=random
      lab "$dir/labels_native.nii.gz" "$lut" 'Adil | native labels' on
      ;;
    contrasts)
      bg "${1:-MTw}"
      for c in MTw R1 R2star MTsat PD PDw T1w LCslab_MTon LCslab_MToff; do [[ "$c" == "${1:-MTw}" ]] || { [[ "$c" == MTw && "${1:-MTw}" == LCslab_* ]] || background "$c" off; }; done
      ye on
      ;;
    broad)
      k=${1:-4}
      [[ "$k" == 4 || "$k" == 5 ]] || die 'Broad K must be 4 or 5'
      bg "${2:-MTw}"
      dir=$(oldexp)
      if [[ "$k" == 4 ]]; then for c in qMRI All7 Source R1_MTsat_PD; do
        state=off
        [[ "$c" != qMRI ]] || state=on
        oldclass "$dir/04_segmentation/N4/4_groups/$c" "Broad N4 | $c | K4" "$state"
      done; else
        oldclass "$dir/04_segmentation/N4/5_groups/All7" 'Broad N4 | All7 | K5' on
        for c in qMRI Source R1_MTsat_PD; do oldoptional "$dir/04_segmentation/N4/5_groups/$c" "Broad N4 | $c | K5"; done
      fi
      other_lcs off
      ye on
      ;;
    broad-inputs)
      x=${1:-All7}
      branch=${2:-N4}
      [[ "$branch" == N4 || "$branch" == raw ]] || die 'Use N4 or raw'
      oldchannels "$x"
      dir=$(oldexp)
      bg MTw
      for c in "${channels[@]}"; do vol "$dir/03_normalized/$branch/N10_${c}_normalized.nii.gz" "Broad $branch | actual normalized input | $c" off -dr .001 1 -cr .0005 1.01; done
      oldclass "$dir/04_segmentation/$branch/4_groups/$x" "Broad $branch | $x | K4" off
      ye on
      ;;
    bias-compare)
      x=${1:-All7}
      oldchannels "$x"
      dir=$(oldexp)
      bg "${2:-MTw}"
      oldclass "$dir/04_segmentation/raw/4_groups/$x" "Broad raw | $x | K4" off
      oldclass "$dir/04_segmentation/N4/4_groups/$x" "Broad N4 | $x | K4" on
      ye on
      ;;
    mask-steps)
      bg "${1:-MTw}"
      dir=$(oldexp)
      x="$dir/06_cluster2_Ye20_union"
      oldclass "$dir/04_segmentation/N4/4_groups/qMRI" 'Original broad qMRI K4' off
      mask "$x/Cluster2_isolated.nii.gz" 'Original isolated cluster 2' off 0 1 1
      mask "$dir/05_cluster2_LCslab/Cluster2_expanded15_box_mask.nii.gz" 'Gray matter | 15% expanded + cropped' off 0 1 0
      mask "$x/Ye_prob0_original_mask.nii.gz" 'Ye >0% original binary' off 1 1 0
      mask "$x/Ye_prob0_expanded20_mask.nii.gz" 'Ye | expanded 20%' off 1 .5 0
      mask "$(finalmask)" 'Final LC candidate union' on .75 .25 1
      ye on
      ;;
    final-mask)
      bg "${1:-MTw}"
      mask "$(finalmask)" 'Final LC candidate union' on .75 .25 1
      other_lcs off
      ye on
      ;;
    all9 | mtw-slabs)
      k=${1:-4}
      kcheck "$k"
      bg "${2:-MTw}"
      family "$mode"
      latest_masks
      for x in 2 3 4 5; do
        state=off
        [[ "$x" != "$k" ]] || state=on
        latest_class "$x" "$state"
      done
      other_lcs off
      bia off
      edlow off
      shi off
      ye on
      ;;
    compare)
      k=${1:-3}
      kcheck "$k"
      bg "${2:-MTw}"
      family all9
      latest_masks
      latest_class "$k" off
      family mtw-slabs
      latest_masks
      latest_class "$k" on
      other_lcs off
      bia off
      edlow off
      shi off
      ye on
      ;;
    inputs)
      family "${1:-all9}"
      bg "${2:-MTw}"
      latest_inputs
      latest_masks
      for x in 2 3 4 5; do
        state=off
        [[ "$x" != 4 ]] || state=on
        latest_class "$x" "$state"
      done
      other_lcs off
      ye on
      ;;
    memberships)
      family "${1:-all9}"
      k=${2:-3}
      kcheck "$k"
      bg "${3:-MTw}"
      latest_masks
      latest_class "$k" off
      for ((x = 1; x <= k; x++)); do
        state=off
        [[ "$x" != 1 ]] || state=on
        vol "$out/${k}_groups/N10_FinalLC_N4_${tag}_K${k}_fcm_rfcm-mem${x}.nii.gz" "$tag | K=$k | membership $x" "$state" -cm hot -dr 0 1 -cr .05 1.01 -a 60
      done
      other_lcs off
      ye on
      ;;
    *) die "Unknown preset: $mode" ;; esac
}
ye_mask_optional() { opt "$ATL/Ye/resampled_N10/Ye_prob0_binary_N10.nii.gz" -ot mask -mc 1 1 0 -t .5 1 -a 55 -n 'Ye | >0% (yellow)' -d; }
# Each check is isolated so missing paths don't prevent other presets from being checked.
mode=${1:-menu}
[[ $# == 0 ]] || shift
case "$mode" in
  help | list | -h | --help)
    usage; exit 0
    ;;
  menu)
    presets=(bianciardi edlow shi atlases lc templates bia-stages edlow-stages bia-native edlow-native ye-native adil contrasts broad broad-inputs bias-compare mask-steps final-mask all9 mtw-slabs compare inputs memberships ye)
    while true; do
      echo
      echo 'Choose preset number (close FSLeyes to return), or q to quit:'
      for i in "${!presets[@]}"; do printf '%2d  %s\n' "$((i + 1))" "${presets[i]}"; done
      read -r -p '> ' choice || exit 0
      [[ "$choice" != q ]] || exit 0
      if [[ "$choice" =~ ^[0-9]{1,2}$ ]] && ((10#$choice >= 1 && 10#$choice <= ${#presets[@]})); then bash "$SELF" "${presets[$((10#$choice - 1))]}" || true; else echo 'Invalid selection'; fi
    done
    ;;
  check)
    rc=0
    for spec in 'bianciardi' 'edlow' 'shi' 'atlases' 'lc' 'templates' 'bia-stages T1w' 'bia-stages T2w' 'bia-stages FA' 'edlow-stages T1w' 'edlow-stages PDw' 'edlow-stages T2w' 'bia-native' 'edlow-native' 'ye-native' 'adil' 'contrasts' 'broad 4' 'broad 5' 'broad-inputs All7 N4' 'broad-inputs qMRI raw' 'bias-compare All7' 'mask-steps' 'final-mask' 'all9 4' 'mtw-slabs 4' 'compare 3' 'inputs all9' 'inputs mtw-slabs' 'memberships all9 3' 'memberships mtw-slabs 3' 'ye'; do
      echo "=== $spec ==="
      read -ra words <<<"$spec"
      bash "$SELF" _check "${words[@]}" || rc=1
    done
    command -v "$FSLEYES" >/dev/null || {
      warn 'FSLeyes not in PATH'
      rc=1
    }; exit "$rc"
    ;;
  dry-run | _check)
    [[ $# -ge 1 ]] || die 'Give preset'
    action=$mode
    mode=$1; shift
    ;;
  *) action=launch ;;
esac
make "$mode" "$@"
((missing == 0)) || die "$mode: $missing required file(s) unavailable; no launch"
((nimg > 0)) || die 'No images selected'
printf 'READY: %s (%d overlays, %d optional missing)\n' "$mode" "$nimg" "$optional"
case "$action" in _check) exit 0 ;; dry-run)
  printf '%q ' "$FSLEYES" "${args[@]}"
  printf '\n'; exit 0
  ;;
launch)
  command -v "$FSLEYES" >/dev/null || die 'Activate FSL on ohio'
  exec "$FSLEYES" "${args[@]}"
  ;;
esac
