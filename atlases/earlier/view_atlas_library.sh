#!/usr/bin/env bash
# Inspect the earlier registered and raw display library.
#
# Use the compiled 0_Display products in FSLeyes. The registered Shi overview uses 0.25 and
# 0.35. This is also the viewer checked by promote_shi_transfer.
#
# Example from the project root
#     bash atlases/earlier/view_atlas_library.sh atlases registered
#
# Source in the original export
#     2026-11-20_display.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1

# Launch FSLeyes for LC/qMRI group means, sub-004, atlases and templates.
# Atlas composite paths are from build_display_library.py;
# direct registered map / template paths are from register_to_mtw.py.
set -euo pipefail

ROOT="$LC_DISPLAY_ROOT"
AVG="$ROOT/group_averages"
ATLAS="$ROOT/atlases"
SUB004="$ROOT/sub-004/ses-02/anat/AHEAD"
FSLEYES="$FSLEYES_BIN"

# Shared location and orthographic zoom for N10, N5, 004, atlases, and templates.
XYZ=(4.086349 -38.37062 -24.5)
ZOOM=2415

usage() {
  cat <<'HELP'
Usage:
  ./view_atlas_library.sh n10|n5|004
  ./view_atlas_library.sh atlases [registered|raw|both]
  ./view_atlas_library.sh templates [registered|raw|both]
  ./view_atlas_library.sh all [registered|raw|both]
  ./view_atlas_library.sh compare ATLAS [registered|raw|both] [THRESHOLD]
  ./view_atlas_library.sh atlas-maps ATLAS [THRESHOLD] [NAME_FILTER]
  ./view_atlas_library.sh shi [SHI_LOW]
  ./view_atlas_library.sh segmentation [mpm4|mpm3|source|lcslab] [class|memberships|mask|inputs|normalized|all]
  ./view_atlas_library.sh segmentation compare

Modes (MTw N10 is always loaded first as the background):
  atlases      Pre-combined atlas overlays in 0_Display/full or raw.
               Includes full regions, LC-only maps, and raw Shi gradient.
  templates    Four raw or AHEAD-registered anatomical atlas templates.
               Registered templates are read DIRECTLY from each template/ folder.
  all          Both combined atlases and anatomical templates.
  compare      ONE chosen atlas's combined map(s) plus its anatomical template.
               Loads raw AND registered versions together by default, on MTw.
               ATLAS = ye, biancardi, edlow, shi (case insensitive).
               THRESHOLD = Biancardi 0.25 or 0.35; Shi 0.35 or 0.50.
               Default threshold is 0.35. Ye/Edlow do not take THRESHOLD.
               All extra overlays are individually toggleable in FSLeyes.
  atlas-maps   Read the NEW registered_AHEAD outputs DIRECTLY (not 0_Display).
               ATLAS = biancardi, edlow, shi, ye
               Loads up to 4 maps by default to avoid excessive memory use.
               NAME_FILTER selects filenames containing that text (e.g. LL, LC).
               THRESHOLD: Biancardi 0.25/0.35 (default 0.35);
                          Shi 0.05/0.10/0.15/0.25/0.35/0.50/0.75 (default 0.35);
                          Ye 0.25/0.35 (default 0.35); Edlow no threshold.
  shi          Existing continuous Shi bilateral tract overlays.
  n10/n5/004   Existing group and subject-specific qMRI views.
  segmentation  N10 tissue classification, memberships, ROI mask, and inputs.
                mpm4:   R1 + R2* + MTsat + PD (four-channel baseline).
                mpm3:   R1 + MTsat + PD (R2* excluded).
                source: MTw + PDw + T1w (echo-01).
                lcslab: LC slab MT-on + MT-off, WITH full N10 MTw beneath.
                All original input contrasts are loaded, individually toggleable.
                Only one normal background is visible by default, except LC slab:
                MTw full-field + slab MT-on are both visible initially.
                class (default): coloured hard classification over inputs.
                memberships: cluster 1 visible; clusters 2/3 toggleable.
                mask: original cropped ROI mask visible.
                inputs: display only acquisition images used for that experiment.
                normalized: prepared normalized cropped input images (0.05-1).
                all: class visible, membership maps and mask loaded hidden.
                compare: N10 MTw plus available classifications for all experiments.
                The classes are unlabeled clusters, NOT validated GM/WM/CSF.

Examples:
  ./view_atlas_library.sh atlases registered
  ./view_atlas_library.sh atlases raw
  ./view_atlas_library.sh atlases both
  ./view_atlas_library.sh templates registered
  ./view_atlas_library.sh templates raw
  ./view_atlas_library.sh templates both
  ./view_atlas_library.sh all both
  ./view_atlas_library.sh compare ye
  ./view_atlas_library.sh compare edlow
  ./view_atlas_library.sh compare biancardi both 0.25
  ./view_atlas_library.sh compare shi both 0.35
  ./view_atlas_library.sh atlas-maps shi 0.35 LL
  ./view_atlas_library.sh atlas-maps biancardi 0.25
  ./view_atlas_library.sh shi 0.35
  ./view_atlas_library.sh segmentation mpm4
  ./view_atlas_library.sh segmentation mpm3 class
  ./view_atlas_library.sh segmentation source all
  ./view_atlas_library.sh segmentation lcslab class
  ./view_atlas_library.sh segmentation lcslab memberships
  ./view_atlas_library.sh segmentation source normalized
  ./view_atlas_library.sh segmentation compare

Aliases: mpm-n10, mpm-n5, sub-004, atlas, maps, shi-gradient, atlas-view, seg, tissue
Defaults: VERSION=registered; SHI_LOW=0.35.

Caution: 0_Display/full combined images are NOT automatically rebuilt by
register_to_mtw.py. Re-run build_display_library.py after
registration if you want its latest maps included in those composites.
Raw atlas/template images may be in a DIFFERENT space than MTw. They can
be loaded over MTw to compare headers, but are not necessarily aligned.
Segmentation files must already have been generated under group_averages/
tissue_segmentation. These commands only DISPLAY images; they do not run FCM.
HELP
}

warn() { printf 'WARNING: %s\n' "$*" >&2; }
die()  { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

# Find the first existing path/pattern. Wildcards are supported.
first_match() {
  local pattern match
  for pattern in "$@"; do
    while IFS= read -r match; do
      if [[ -f "$match" ]]; then
        printf '%s\n' "$match"
        return 0
      fi
    done < <(compgen -G "$pattern" || true)
  done
  return 1
}

# FSLeyes accepts per-image options directly after their image pathname.
args=(-s default -hc -wl "${XYZ[@]}" -xz "$ZOOM" -yz "$ZOOM" -zz "$ZOOM")
COUNT=0
MISSING=0

add_volume() {
  local name="$1" lo="$2" hi="$3" visibility="$4" requirement="$5"
  shift 5
  local found
  found="$(first_match "$@" || true)"
  if [[ -z "$found" ]]; then
    if [[ "$requirement" == optional ]]; then
      warn "$name not found; skipping."
    else
      warn "$name not found; check its file location."
      MISSING=$((MISSING + 1))
    fi
    return 0
  fi
  args+=("$found" -n "$name" -ot volume -dr "$lo" "$hi")
  [[ "$visibility" == hidden ]] && args+=(-d)
  COUNT=$((COUNT + 1))
}

# Build candidates for both modern .../N5/... and earlier flat layouts,
# and for both N05 and N5 filename suffixes.
add_group_volume() {
  local cohort="$1" subdir="$2" stem="$3" display_name="$4"
  local lo="$5" hi="$6" visibility="$7" requirement="$8"
  local folder tag
  local -a folders tags candidates=()
  if [[ "$cohort" == N10 ]]; then
    folders=(N10)
    tags=(N10)
  else
    folders=(N5 N05)
    tags=(N05 N5)
  fi
  for folder in "${folders[@]}"; do
    for tag in "${tags[@]}"; do
      candidates+=("$AVG/$subdir/$folder/${stem}_${tag}_mean.nii.gz")
    done
  done
  for tag in "${tags[@]}"; do
    candidates+=("$AVG/$subdir/${stem}_${tag}_mean.nii.gz")
  done
  add_volume "$display_name" "$lo" "$hi" "$visibility" "$requirement" "${candidates[@]}"
}

add_group() {
  local cohort="$1"
  add_group_volume "$cohort" SRC/MTw MTw_echo-01 "MTw $cohort Echo 1" 750 950 visible required
  add_group_volume "$cohort" LCslab LCslab_mt-off "LC mt-off $cohort" 220 500 hidden required
  add_group_volume "$cohort" LCslab LCslab_mt-on "LC mt-on $cohort" 220 500 hidden required
  add_group_volume "$cohort" MPM/PDmap PDmap "PD $cohort" 0 170 visible required
  add_group_volume "$cohort" MPM/MTsat MTsat "MTsat $cohort" 0 0.8 visible required
  add_group_volume "$cohort" MPM/R2starmap R2starmap "R2* $cohort" 0 50 visible required
  add_group_volume "$cohort" MPM/R1map R1map "R1 $cohort" 0.1 0.75 visible required
}

add_subject004() {
  add_volume 'MTw sub-004 Echo 1' 750 950 visible required \
    "$SUB004/MTw/sub-004_ses-02_acq-MTw_rec-loraksRsos_echo-01_flip-1_mt-on_part-mag_desc-LCPCAout_desc-undistortedJac_MPM_reorient_align-ahead_def-img.nii" \
    "$SUB004/MTw/*echo-01*align-ahead_def-img.nii" \
    "$SUB004/MTw/*echo-01*align-ahead_def-img.nii.gz"

  add_volume 'LC mt-off sub-004' 220 500 hidden required \
    "$SUB004/LCslab/sub-004_ses-02_mt-off_chunk-LCslab_MTR_in-PDw_header_align-ahead_def-img.nii.gz" \
    "$SUB004/LCslab/*mt-off*align-ahead_def-img.nii*"

  # In the provided sub-004 listing, only mt-off exists. If an mt-on
  # registered AHEAD image is added later, it will be loaded automatically.
  add_volume 'LC mt-on sub-004' 220 500 hidden optional \
    "$SUB004/LCslab/*mt-on*align-ahead_def-img.nii*"

  add_volume 'PD sub-004' 0 170 visible required \
    "$SUB004/MPM/PDmap/sub-004_ses-02_PDmap_align-ahead_def-img.nii.gz" \
    "$SUB004/MPM/PDmap/*PDmap*align-ahead_def-img.nii*"
  add_volume 'MTsat sub-004' 0 0.8 visible required \
    "$SUB004/MPM/MTsat/sub-004_ses-02_MTsat_align-ahead_def-img.nii.gz" \
    "$SUB004/MPM/MTsat/*MTsat*align-ahead_def-img.nii*"
  add_volume 'R2* sub-004' 0 50 visible required \
    "$SUB004/MPM/R2starmap/sub-004_ses-02_R2starmap_align-ahead_def-img.nii.gz" \
    "$SUB004/MPM/R2starmap/*R2starmap*align-ahead_def-img.nii*"
  add_volume 'R1 sub-004' 0.1 0.75 visible required \
    "$SUB004/MPM/R1map/sub-004_ses-02_R1map_align-ahead_def-img.nii.gz" \
    "$SUB004/MPM/R1map/*R1map*align-ahead_def-img.nii*"
}

# Add a combined atlas display image built by build_display_library.py.
# First path wins, to support both the newer full/LC layout and older LC/ layout.
add_combined_label() {
  local name="$1" visibility="$2"
  shift 2
  local found
  found="$(first_match "$@" || true)"
  if [[ -z "$found" ]]; then
    warn "$name combined image not found; skipping."
    MISSING=$((MISSING + 1))
    return 0
  fi
  local lut="$ATLAS/0_Display/common_brainstem.lut"
  [[ -f "$lut" ]] || die "Missing atlas label LUT: $lut"
  args+=("$found" -n "$name" -ot label -l "$lut" -a 65)
  [[ "$visibility" == hidden ]] && args+=(-d)
  COUNT=$((COUNT + 1))
}

add_combined_probability() {
  local name="$1" visibility="$2" low="$3"
  shift 3
  local found
  found="$(first_match "$@" || true)"
  if [[ -z "$found" ]]; then
    warn "$name probability/gradient image not found; skipping."
    return 0
  fi
  args+=("$found" -n "$name" -ot volume -cm hot -dr "$low" 1 -cr "$low" 1 -a 70)
  [[ "$visibility" == hidden ]] && args+=(-d)
  COUNT=$((COUNT + 1))
}

# "registered" is the older combined display set 0_Display/full; "raw" is
# 0_Display/raw. These products are separate from freshly registered atlas maps.
add_combined_set() {
  local version="$1" first_visible="$2" dir prefix vis
  case "$version" in
    registered) dir="$ATLAS/0_Display/full"; prefix='' ;;
    raw)        dir="$ATLAS/0_Display/raw";  prefix='_raw' ;;
    *) die "Bad atlas version: $version" ;;
  esac
  vis="$first_visible"
  add_combined_label "Ye ($version, full)" "$vis" \
    "$dir/Ye_combined.nii.gz"
  add_combined_label "Biancardi 0.25 ($version, full)" hidden \
    "$dir/Biancardi${prefix}_0.25_combined.nii.gz"
  add_combined_label "Biancardi 0.35 ($version, full)" hidden \
    "$dir/Biancardi${prefix}_0.35_combined.nii.gz"
  add_combined_label "Edlow ($version, full)" hidden \
    "$dir/Edlow${prefix}_combined.nii.gz"
  if [[ "$version" == registered ]]; then
    add_combined_label "Shi 0.25 ($version, full)" hidden \
      "$dir/Shi_0.25_combined.nii.gz"
  else
    add_combined_label "Shi 0.50 ($version, full)" hidden \
      "$dir/Shi_raw_0.50_combined.nii.gz"
  fi
  add_combined_label "Shi 0.35 ($version, full)" hidden \
    "$dir/Shi${prefix}_0.35_combined.nii.gz"

  # The LC overlays were originally in 0_Display/LC, then organized into
  # full/LC and raw/LC. Never substitute old registered LC images in raw mode.
  if [[ "$version" == registered ]]; then
    add_combined_probability "Ye LC (registered)" hidden 0.25 \
      "$dir/LC/Ye_LC_probabilities.nii.gz" \
      "$ATLAS/0_Display/LC/Ye_LC_probabilities.nii.gz"
    add_combined_label "Biancardi LC 0.25 (registered)" hidden \
      "$dir/LC/Biancardi_0.25_LC.nii.gz" \
      "$ATLAS/0_Display/LC/Biancardi_0.25_LC.nii.gz"
    add_combined_label "Biancardi LC 0.35 (registered)" hidden \
      "$dir/LC/Biancardi_0.35_LC.nii.gz" \
      "$ATLAS/0_Display/LC/Biancardi_0.35_LC.nii.gz"
    add_combined_label "Edlow LC (registered)" hidden \
      "$dir/LC/Edlow_LC.nii.gz" \
      "$ATLAS/0_Display/LC/Edlow_LC.nii.gz"
  else
    add_combined_probability "Ye LC (raw)" hidden 0.25 \
      "$dir/LC/Ye_LC_probabilities.nii.gz" \
      "$dir/LC/Ye_raw_LC_probabilities.nii.gz"
    add_combined_label "Biancardi LC 0.25 (raw)" hidden \
      "$dir/LC/Biancardi_raw_0.25_LC.nii.gz" \
      "$dir/LC/Biancardi_0.25_LC.nii.gz"
    add_combined_label "Biancardi LC 0.35 (raw)" hidden \
      "$dir/LC/Biancardi_raw_0.35_LC.nii.gz" \
      "$dir/LC/Biancardi_0.35_LC.nii.gz"
    add_combined_label "Edlow LC (raw)" hidden \
      "$dir/LC/Edlow_raw_LC.nii.gz" \
      "$dir/LC/Edlow_LC.nii.gz"
  fi
  if [[ "$version" == raw ]]; then
    add_combined_probability "Shi raw 0.35 density gradient" hidden 0.35 \
      "$dir/Shi_raw_0.35_probability_gradient.nii.gz"
  fi
}

# Add the combined atlas overlay(s) for ONE named atlas, in ONE image space.
# Intentionally uses the same 0_Display composites as `atlases`/`all`.
# Registered direct individual maps from register_to_mtw.py remain accessible
# through `atlas-maps`; those individual maps are not automatically combined.
add_family_combined() {
  local family="$1" version="$2" threshold="$3" visibility="$4"
  local dir rawflag='' name suffix
  case "$version" in
    registered) dir="$ATLAS/0_Display/full" ;;
    raw) dir="$ATLAS/0_Display/raw"; rawflag='_raw' ;;
    *) die "Unknown family version: $version" ;;
  esac
  name="${family^}"
  suffix="$version"
  case "$family" in
    ye)
      add_combined_label "Ye ($suffix, full)" "$visibility" \
        "$dir/Ye_combined.nii.gz" "$dir/Ye_raw_combined.nii.gz"
      if [[ "$version" == registered ]]; then
        add_combined_probability "Ye LC ($suffix)" hidden 0.25 \
          "$dir/LC/Ye_LC_probabilities.nii.gz" \
          "$ATLAS/0_Display/LC/Ye_LC_probabilities.nii.gz"
      else
        add_combined_probability "Ye LC ($suffix)" hidden 0.25 \
          "$dir/LC/Ye_raw_LC_probabilities.nii.gz" \
          "$dir/LC/Ye_LC_probabilities.nii.gz"
      fi
      ;;
    biancardi)
      add_combined_label "Biancardi $threshold ($suffix, full)" "$visibility" \
        "$dir/Biancardi${rawflag}_${threshold}_combined.nii.gz" \
        "$dir/Biancardi_${threshold}_combined.nii.gz"
      if [[ "$version" == registered ]]; then
        add_combined_label "Biancardi LC $threshold ($suffix)" hidden \
          "$dir/LC/Biancardi_${threshold}_LC.nii.gz" \
          "$ATLAS/0_Display/LC/Biancardi_${threshold}_LC.nii.gz"
      else
        add_combined_label "Biancardi LC $threshold ($suffix)" hidden \
          "$dir/LC/Biancardi_raw_${threshold}_LC.nii.gz" \
          "$dir/LC/Biancardi_${threshold}_LC.nii.gz"
      fi
      ;;
    edlow)
      add_combined_label "Edlow ($suffix, full)" "$visibility" \
        "$dir/Edlow${rawflag}_combined.nii.gz" \
        "$dir/Edlow_combined.nii.gz"
      if [[ "$version" == registered ]]; then
        add_combined_label "Edlow LC ($suffix)" hidden \
          "$dir/LC/Edlow_LC.nii.gz" \
          "$ATLAS/0_Display/LC/Edlow_LC.nii.gz"
      else
        add_combined_label "Edlow LC ($suffix)" hidden \
          "$dir/LC/Edlow_raw_LC.nii.gz" \
          "$dir/LC/Edlow_LC.nii.gz"
      fi
      ;;
    shi)
      add_combined_label "Shi $threshold ($suffix, full)" "$visibility" \
        "$dir/Shi${rawflag}_${threshold}_combined.nii.gz" \
        "$dir/Shi_${threshold}_combined.nii.gz"
      if [[ "$version" == raw && "$threshold" == 0.35 ]]; then
        add_combined_probability "Shi raw 0.35 density gradient" hidden 0.35 \
          "$dir/Shi_raw_0.35_probability_gradient.nii.gz"
      fi
      ;;
    *) die "Unknown atlas family: $family" ;;
  esac
}

# Focused view: N10 MTw + the chosen atlas's combined maps and templates.
# "both" loads registered and raw versions separately (never substituting
# registered LC overlays for missing raw LC overlays).
add_compare() {
  local family="$1" version="$2" threshold="$3" selected_version
  local -a requested_versions=()
  add_mtw_background
  case "$version" in
    both) requested_versions=(registered raw) ;;
    raw|registered) requested_versions=("$version") ;;
    *) die "Compare version must be raw, registered, or both." ;;
  esac
  local vis=visible
  for selected_version in "${requested_versions[@]}"; do
    add_family_combined "$family" "$selected_version" "$threshold" "$vis"
    vis=hidden
  done
  # Keep the templates behind the atlas overlays in the list, but hidden at
  # launch so the reference MTw + first registered/raw atlas remains legible.
  for selected_version in "${requested_versions[@]}"; do
    add_template "${family^}" "$selected_version" hidden
  done
}

# Use anatomical templates located in each atlas's template/ directory.
# These are DIRECT inputs/outputs of register_to_mtw.py and do not depend
# on 0_Display being rebuilt. Intensity ranges are automatically set by FSLeyes.
add_template() {
  local atlas="$1" version="$2" visibility="$3"
  local base="$ATLAS/$atlas/template" found
  if [[ "$version" == registered ]]; then
    found="$(first_match \
      "$base/${atlas}-template_AHEAD.nii.gz" \
      "$base/${atlas}-template_AHEAD.nii" || true)"
  else
    found="$(first_match \
      "$base/${atlas}-raw-template.nii.gz" \
      "$base/${atlas}-raw-template.nii" \
      "$base/${atlas}-raw-template.gz" || true)"
  fi
  if [[ -z "$found" ]]; then
    warn "$atlas $version template not found under $base (registration may not have completed)."
    MISSING=$((MISSING + 1))
    return 0
  fi
  args+=("$found" -n "$atlas Template ($version)" -ot volume -a 45)
  [[ "$visibility" == hidden ]] && args+=(-d)
  COUNT=$((COUNT + 1))
}

add_template_set() {
  local version="$1" first_visible="$2" atlas
  # Registered template images can be switched on individually.
  for atlas in Ye Biancardi Edlow Shi; do
    add_template "$atlas" "$version" "$first_visible"
    first_visible=hidden
  done
}

add_mtw_background() {
  local mtw
  mtw="$(first_match \
    "$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" \
    "$AVG/SRC/MTw/MTw_echo-01_N10_mean.nii.gz" || true)"
  [[ -n "$mtw" ]] || die "Required MTw N10 mean missing (check group_averages/SRC/MTw/N10)."
  args+=("$mtw" -n 'MTw N10 (reference)' -ot volume -dr 750 950)
  COUNT=$((COUNT + 1))
}

add_overview() {
  local category="$1" version="$2"
  add_mtw_background
  if [[ "$category" == atlases || "$category" == all ]]; then
    case "$version" in
      registered) add_combined_set registered visible ;;
      raw) add_combined_set raw visible ;;
      both)
        add_combined_set registered visible
        add_combined_set raw hidden
        ;;
    esac
  fi
  if [[ "$category" == templates || "$category" == all ]]; then
    # If atlases already loaded, templates default to hidden so labels remain
    # visible; otherwise the first template is displayed over MTw.
    local visibility=visible
    [[ "$category" == all ]] && visibility=hidden
    case "$version" in
      registered) add_template_set registered "$visibility" ;;
      raw) add_template_set raw "$visibility" ;;
      both)
        add_template_set registered "$visibility"
        add_template_set raw hidden
        ;;
    esac
  fi
}

# Inspect the registration script's *actual* new binary/label outputs directly.
# Opening ONE family at a time avoids loading >100 large atlas volumes at once.
add_registered_maps() {
  local family="${1,,}" threshold="${2:-}" filter="${3:-}" dir path item
  local -a files=() selected=()
  local limit="${LC_DISPLAY_MAX_MAPS:-4}"
  [[ "$limit" =~ ^[1-9][0-9]*$ ]] || die "LC_DISPLAY_MAX_MAPS must be a positive integer."
  case "$family" in
    biancardi)
      threshold="${threshold:-0.35}"
      [[ "$threshold" == 0.25 || "$threshold" == 0.35 ]] || die 'Biancardi threshold must be 0.25 or 0.35.'
      dir="$ATLAS/Biancardi/registered_AHEAD/binary_${threshold}"
      ;;
    shi)
      threshold="${threshold:-0.35}"
      case "$threshold" in 0.05|0.10|0.15|0.25|0.35|0.50|0.75) ;; *) die 'Shi threshold must be 0.05/0.10/0.15/0.25/0.35/0.50/0.75.' ;; esac
      dir="$ATLAS/Shi/registered_AHEAD/binary_${threshold}"
      ;;
    ye)
      threshold="${threshold:-0.35}"
      [[ "$threshold" == 0.25 || "$threshold" == 0.35 ]] || die 'Ye threshold must be 0.25 or 0.35.'
      dir="$ATLAS/Ye/registered_AHEAD/binary_${threshold}"
      ;;
    edlow)
      [[ -z "$threshold" ]] || die 'Edlow has no threshold argument.'
      dir="$ATLAS/Edlow/registered_AHEAD"
      ;;
    *) die "ATLAS must be biancardi, edlow, shi, or ye (got '$family')." ;;
  esac
  [[ -d "$dir" ]] || die "Registered atlas directory missing: $dir (did register_to_mtw.py run without --dry-run?)"
  # Only images in the chosen directory. No archive/reconstruction files.
  while IFS= read -r -d '' path; do files+=("$path"); done \
    < <(find "$dir" -maxdepth 1 -type f \( -name '*.nii' -o -name '*.nii.gz' \) -print0 | sort -z)
  (( ${#files[@]} > 0 )) || die "No NIfTI map images found under $dir."
  for item in "${files[@]}"; do
    if [[ -z "$filter" || "${item,,}" == *"${filter,,}"* ]]; then
      selected+=("$item")
    fi
  done
  (( ${#selected[@]} > 0 )) || die "No maps matching '$filter' in $dir."
  if (( ${#selected[@]} > limit )); then
    warn "Found ${#selected[@]} maps; loading first $limit to limit memory use. Set LC_DISPLAY_MAX_MAPS or use a NAME_FILTER to select more precisely."
  fi
  add_mtw_background
  local first=1 num=0
  for item in "${selected[@]}"; do
    (( num < limit )) || break
    if [[ "$family" == edlow ]]; then
      args+=("$item" -n "${family^}: $(basename "$item")" -ot volume -cm hot -a 65)
    else
      args+=("$item" -n "${family^}: $(basename "$item")" \
        -ot volume -cm hot -dr 0.5 1 -cr 0.5 1 -a 65)
    fi
    if (( ! first )); then args+=(-d); fi
    first=0
    num=$((num + 1))
    COUNT=$((COUNT + 1))
  done
  printf 'Loaded %s direct %s registered map(s) from %s.\n' "$num" "$family" "$dir"
}

add_shi() {
  local low="$1" roi side cmap file
  local prob="$ATLAS/Shi/registered_AHEAD/probabilistic"
  local site="$ATLAS/Shi/fsleyes_site"
  [[ -d "$prob" ]] || die "Shi probabilistic directory missing: $prob"
  [[ -d "$site" ]] || die "Custom Shi colour-map configuration missing: $site"
  export FSLEYES_SITE_CONFIG_DIR="$site"
  add_group_volume N10 SRC/MTw MTw_echo-01 'MTw N10 Average' 750 950 visible required
  for roi in LL SCPCR SCPCT SCPSC ML; do
    case "$roi" in
      LL)    cmap=shi_ll ;;
      SCPCR) cmap=shi_scpcr ;;
      SCPCT) cmap=shi_scpct ;;
      SCPSC) cmap=shi_scpsc ;;
      ML)    cmap=shi_ml ;;
    esac
    for side in L R; do
      file="$prob/${roi}${side}_AHEAD.nii.gz"
      if [[ ! -f "$file" ]]; then
        warn "Shi $roi $side missing: $file"
        MISSING=$((MISSING + 1))
        continue
      fi
      args+=("$file" -n "${roi}_${side} (Shi Continuous)" \
        -ot volume -cm "$cmap" -dr "$low" 1.0 -cr "$low" 1.0 -a 90)
      COUNT=$((COUNT + 1))
    done
  done
}

# ============================================================================
# Tissue segmentation visualisation (N10). Does NOT alter atlas lookup tables.
# All original inputs are loaded for each experiment, so they can be toggled.
# The hard classification is placed above these inputs as a transparent label.
# ============================================================================
SEG="$AVG/tissue_segmentation"

add_seg_input() {
  local name="$1" visibility="$2" path="$3"
  shift 3
  [[ -f "$path" ]] || die "Segmentation input not found: $path"
  args+=("$path" -n "$name" -ot volume)
  # Optional per-image display options, e.g. -dr LO HI.
  args+=("$@")
  [[ "$visibility" == hidden ]] && args+=(-d)
  COUNT=$((COUNT + 1))
}

add_seg_original_inputs() {
  local experiment="$1"
  case "$experiment" in
    mpm4|mpm3)
      add_seg_input 'N10 R1 (seg input)' visible \
        "$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz" -dr 0.1 0.75
      if [[ "$experiment" == mpm4 ]]; then
        add_seg_input 'N10 R2* (seg input)' hidden \
          "$AVG/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz" -dr 0 50
      fi
      add_seg_input 'N10 MTsat (seg input)' hidden \
        "$AVG/MPM/MTsat/N10/MTsat_N10_mean.nii.gz" -dr 0 0.8
      add_seg_input 'N10 PD (seg input)' hidden \
        "$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz" -dr 0 170
      ;;
    source)
      # Original weighted images. No fixed intensity windows were established.
      add_seg_input 'N10 MTw echo-01 (seg input)' visible \
        "$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
      add_seg_input 'N10 PDw echo-01 (seg input)' hidden \
        "$AVG/SRC/PDw/N10/PDw_echo-01_N10_mean.nii.gz"
      add_seg_input 'N10 T1w echo-01 (seg input)' hidden \
        "$AVG/SRC/T1w/N10/T1w_echo-01_N10_mean.nii.gz"
      ;;
    lcslab)
      # Full-FOV MTw MUST remain underneath the limited-coverage LC slab.
      add_seg_input 'N10 MTw full-field background' visible \
        "$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" -dr 750 950
      # -cr suppresses zeros outside the slab so they do not obscure MTw.
      # -ll unlinks clipping from the chosen slab display intensity range.
      add_seg_input 'N10 LC slab MT-on (seg input)' visible \
        "$AVG/LCslab/N10/LCslab_mt-on_N10_mean.nii.gz" \
        -ll -dr 220 500 -cr 1 5000 -a 90
      add_seg_input 'N10 LC slab MT-off (seg input)' hidden \
        "$AVG/LCslab/N10/LCslab_mt-off_N10_mean.nii.gz" \
        -ll -dr 220 500 -cr 1 5000 -a 90
      ;;
    *) die "Unknown tissue segmentation experiment: $experiment" ;;
  esac
}

seg_paths() {
  case "$1" in
    mpm4)
      SEG_DIR="$SEG/N10_brainstem_test"
      SEG_STEM='N10_brainstem_fcm'
      ;;
    mpm3)
      SEG_DIR="$SEG/N10_R1_MTsat_PD"
      SEG_STEM='N10_R1_MTsat_PD_fcm'
      ;;
    source)
      SEG_DIR="$SEG/N10_MTw_PDw_T1w"
      SEG_STEM='N10_MTw_PDw_T1w_fcm'
      ;;
    lcslab)
      SEG_DIR="$SEG/N10_LCslab_MTon_MToff"
      SEG_STEM='N10_LCslab_MTon_MToff_fcm'
      ;;
    *) die "Unknown tissue segmentation experiment: $1" ;;
  esac
}

add_seg_class() {
  local experiment="$1" visibility="$2" path="$SEG_DIR/${SEG_STEM}_rfcm-class.nii.gz"
  [[ -f "$path" ]] || die "Classification not found for $experiment: $path"
  args+=("$path" -n "$experiment FCM: classification" -ot label -l random -a 55)
  [[ "$visibility" == hidden ]] && args+=(-d)
  COUNT=$((COUNT + 1))
}

add_seg_memberships() {
  local experiment="$1" first_visible="$2" c path vis
  for c in 1 2 3; do
    path="$SEG_DIR/${SEG_STEM}_rfcm-mem${c}.nii.gz"
    [[ -f "$path" ]] || die "Membership map missing: $path"
    vis=hidden
    [[ "$c" == 1 && "$first_visible" == visible ]] && vis=visible
    args+=("$path" -n "$experiment FCM: membership $c" \
      -ot volume -cm hot -dr 0.25 1 -cr 0.25 1 -a 70)
    [[ "$vis" == hidden ]] && args+=(-d)
    COUNT=$((COUNT + 1))
  done
}

add_seg_mask() {
  local experiment="$1" visibility="$2" path="$SEG_DIR/N10_ROI_mask.nii.gz"
  [[ -f "$path" ]] || die "ROI mask missing: $path"
  args+=("$path" -n "$experiment: ROI mask" -ot mask -mc 1 0.25 0.25 -a 40)
  [[ "$visibility" == hidden ]] && args+=(-d)
  COUNT=$((COUNT + 1))
}

add_seg_normalized() {
  local experiment="$1" vis=visible name path
  local -a names=() paths=()
  case "$experiment" in
    mpm4)
      names=(R1 R2star MTsat PD)
      for name in "${names[@]}"; do
        paths+=("$SEG/N10_brainstem_test/N10_${name}_normalized.nii.gz")
      done
      ;;
    mpm3)
      # Three-channel FCM reused the already normalized original inputs.
      names=(R1 MTsat PD)
      for name in "${names[@]}"; do
        paths+=("$SEG/N10_brainstem_test/N10_${name}_normalized.nii.gz")
      done
      ;;
    source)
      names=(MTw PDw T1w)
      for name in "${names[@]}"; do
        paths+=("$SEG_DIR/N10_${name}_echo01_normalized.nii.gz")
      done
      ;;
    lcslab)
      names=(MTon MToff)
      for name in "${names[@]}"; do
        paths+=("$SEG_DIR/N10_${name}_normalized.nii.gz")
      done
      ;;
  esac
  # Even in normalized-only mode, show the full image underneath the LC slab.
  if [[ "$experiment" == lcslab ]]; then
    add_seg_input 'N10 MTw full-field background' visible \
      "$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" -dr 750 950
  fi
  local i
  for i in "${!names[@]}"; do
    path="${paths[$i]}"
    [[ -f "$path" ]] || die "Normalized input not found: $path"
    args+=("$path" -n "$experiment: ${names[$i]} normalized" \
      -ot volume -ll -dr 0.05 1 -cr 0.001 1 -a 95)
    [[ "$vis" == hidden ]] && args+=(-d)
    COUNT=$((COUNT + 1))
    vis=hidden
  done
}

add_segmentation() {
  local experiment="$1" part="$2"
  # Separate LC-centred display preset. Existing atlas modes are unchanged.
  args=(-s default -hc -wl 1.939358 -37.965 -20.10426 \
        -xz 2452 -yz 2452 -zz 2452)
  seg_paths "$experiment"
  if [[ "$part" == normalized ]]; then
    add_seg_normalized "$experiment"
    return
  fi
  add_seg_original_inputs "$experiment"
  case "$part" in
    inputs) ;;
    class) add_seg_class "$experiment" visible ;;
    memberships)
      add_seg_class "$experiment" hidden
      add_seg_memberships "$experiment" visible
      ;;
    mask)
      add_seg_class "$experiment" hidden
      add_seg_mask "$experiment" visible
      ;;
    all)
      add_seg_class "$experiment" visible
      add_seg_memberships "$experiment" hidden
      add_seg_mask "$experiment" hidden
      ;;
    *) die "Segmentation part must be class, memberships, mask, inputs, normalized, or all." ;;
  esac
}

add_segmentation_comparison() {
  # Common anatomical reference for comparing all available classifications.
  # The individual segmentation modes load each experiment's full input set.
  args=(-s default -hc -wl 1.939358 -37.965 -20.10426 \
        -xz 2452 -yz 2452 -zz 2452)
  add_seg_input 'N10 MTw (comparison background)' visible \
    "$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz" -dr 750 950
  local experiment path first=visible found=0
  for experiment in mpm4 mpm3 source lcslab; do
    seg_paths "$experiment"
    path="$SEG_DIR/${SEG_STEM}_rfcm-class.nii.gz"
    if [[ -f "$path" ]]; then
      args+=("$path" -n "$experiment FCM: classification" -ot label -l random -a 55)
      [[ "$first" == hidden ]] && args+=(-d)
      COUNT=$((COUNT + 1))
      first=hidden
      found=$((found + 1))
    else
      warn "$experiment classification not found; skipping: $path"
    fi
  done
  (( found > 0 )) || die 'No FCM classification maps found for comparison.'
}

case "${1:-}" in
  -h|--help|help) usage; exit 0 ;;
  n10|mpm-n10) mode=n10 ;;
  n5|mpm-n5) mode=n5 ;;
  004|sub-004|subject-004) mode=004 ;;
  atlases|atlas) mode=atlases ;;
  templates|template) mode=templates ;;
  all) mode=all ;;
  compare|atlas-view|single-atlas) mode=compare ;;
  atlas-maps|maps) mode="atlas-maps" ;;
  shi|shi-gradient) mode=shi ;;
  segmentation|seg|tissue) mode=segmentation ;;
  *) usage >&2; exit 2 ;;
esac

case "$mode" in
  n10|n5|004)
    [[ $# -eq 1 ]] || die "Mode $mode takes no extra arguments."
    case "$mode" in
      n10) add_group N10 ;;
      n5) add_group N5 ;;
      004) add_subject004 ;;
    esac
    ;;
  atlases|templates|all)
    [[ $# -le 2 ]] || die "Usage: $0 $mode [registered|raw|both]"
    version="${2:-registered}"
    case "$version" in registered|raw|both) ;; *) die "Version must be registered, raw or both." ;; esac
    add_overview "$mode" "$version"
    [[ "$COUNT" -gt 1 ]] || die "No requested $mode overlays were found. Only MTw exists; check the atlas/template paths."
    ;;
  compare)
    [[ $# -ge 2 && $# -le 4 ]] || die "Usage: $0 compare ATLAS [registered|raw|both] [THRESHOLD]"
    family="${2,,}"
    case "$family" in
      ye|biancardi|edlow|shi) ;;
      *) die "Atlas must be ye, biancardi, edlow or shi (got '$2')." ;;
    esac
    version="${3:-both}"
    case "$version" in
      registered|raw|both) ;;
      *) die "Version must be registered, raw or both (got '$version')." ;;
    esac
    threshold="${4:-}"
    case "$family" in
      biancardi) threshold="${threshold:-0.35}"
        case "$threshold" in 0.25|0.35) ;; *) die "Biancardi threshold must be 0.25 or 0.35." ;; esac ;;
      shi) threshold="${threshold:-0.35}"
        case "$threshold" in 0.35|0.50) ;; *) die "Shi combined thresholds are 0.35 or 0.50." ;; esac ;;
      ye|edlow) [[ -z "$threshold" ]] || die "$family has no THRESHOLD argument for the combined atlas." ;;
    esac
    add_compare "$family" "$version" "$threshold"
    [[ "$COUNT" -gt 1 ]] || die "No $family atlas/template overlays found. Only MTw exists; check 0_Display/ and template/ paths."
    ;;
  atlas-maps)
    [[ $# -ge 2 && $# -le 4 ]] || die "Usage: $0 atlas-maps ATLAS [THRESHOLD] [NAME_FILTER]"
    add_registered_maps "$2" "${3:-}" "${4:-}"
    ;;
  segmentation)
    [[ $# -le 3 ]] || die "Usage: $0 segmentation [mpm4|mpm3|source|lcslab|compare] [class|memberships|mask|inputs|normalized|all]"
    experiment="${2:-mpm4}"
    part="${3:-class}"
    case "$experiment" in
      mpm4|mpm3|source|lcslab)
        case "$part" in class|memberships|mask|inputs|normalized|all) ;; *) die "Unknown segmentation view: $part" ;; esac
        add_segmentation "$experiment" "$part"
        ;;
      compare)
        [[ $# -le 2 ]] || die 'Comparison takes no additional view argument.'
        add_segmentation_comparison
        ;;
      *) die "Experiment must be mpm4, mpm3, source, lcslab, or compare (got '$experiment')." ;;
    esac
    ;;
  shi)
    [[ $# -le 2 ]] || die "Usage: $0 shi [SHI_LOW]"
    args=(-s default -hc -wl 1.939358 -37.965 -20.10426 \
          -xz 2452 -yz 2452 -zz 2452)
    low="${2:-0.35}"
    [[ "$low" =~ ^(0(\.[0-9]+)?|\.[0-9]+)$ ]] || die 'SHI_LOW must be in [0, 1).'
    add_shi "$low"
    ;;
esac

[[ "$COUNT" -gt 0 ]] || die "No matching images found for mode '$mode'."
if [[ "$MISSING" -gt 0 ]]; then
  warn "$MISSING requested image(s) could not be found; opening $COUNT available image(s)."
fi
command -v "$FSLEYES" >/dev/null 2>&1 || die "Cannot find '$FSLEYES' on PATH. Activate FSL/FSLeyes first."
printf 'Opening %s images in FSLeyes (mode: %s).\n' "$COUNT" "$mode"
exec "$FSLEYES" "${args[@]}"
