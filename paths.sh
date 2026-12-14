#!/usr/bin/env bash
# Shared project paths. Every Bash script loads this file itself.
# On another machine, export LC_DISPLAY_ROOT before starting a script.
# Source this file in the same shell before launching Python or Jupyter
# if you want to pass on changes made here. No directories are created.
export LC_BIDS_ROOT="${LC_BIDS_ROOT:-/data/pt_03187/data/in_vivo/bids}"
export LC_DISPLAY_ROOT="${LC_DISPLAY_ROOT:-$LC_BIDS_ROOT/derivatives/LORAKS/derivatives/nighres/echoes_to_mni}"
export NIGHRES_CONTAINER="${NIGHRES_CONTAINER:-/data/u_kimn_software/Nighres/nighres_devel_multi.sif}"
export FSLEYES_BIN="${FSLEYES_BIN:-fsleyes}"

# Keep the broad experiment used for reading separate from new experiment outputs.
# Resolve one exact path. Never choose an arbitrary archive by modification date.
lc_find_broad_experiment() {
  local seg="$LC_DISPLAY_ROOT/group_averages/tissue_segmentation"
  local name="N4_FCM_Allen_Ye_4V_N10"
  local pinned="$seg/archive/20261202T161452242521Z_previous_experiments/$name"
  local record="$seg/final_mask/archive_provenance.json" recorded=""
  if [[ -z "${LC_BROAD_FCM:-}" ]]; then
    if [[ -d "$pinned" ]]; then
      LC_BROAD_FCM="$pinned"
    else
      if [[ -s "$record" ]]; then
        recorded=$(python3 - "$record" "$seg/$name" <<'PY'
import json
import sys
from pathlib import Path

record, active = map(Path, sys.argv[1:])
metadata = json.loads(record.read_text())
path = metadata.get("path_relocations", {}).get(str(active))
if not path and metadata.get("archive_directory"):
    path = Path(metadata["archive_directory"]) / active.name
print(path or "")
PY
        ) || return 1
      fi
      if [[ -n "$recorded" ]]; then
        LC_BROAD_FCM="$recorded"
      elif [[ -d "$seg/$name" ]]; then
        LC_BROAD_FCM="$seg/$name"
      else
        LC_BROAD_FCM="$pinned"
      fi
    fi
  fi
  export LC_BROAD_FCM
  export LC_EARLIER_SEG="${LC_EARLIER_SEG:-${LC_BROAD_FCM%/*}}"
  local roi=N10_brainstem_test/N10_ROI_mask.nii.gz
  if [[ -f "$LC_EARLIER_SEG/$roi" ]]; then
    export LC_TEST_ROI="${LC_TEST_ROI:-$LC_EARLIER_SEG/$roi}"
  else
    export LC_TEST_ROI="${LC_TEST_ROI:-$seg/$roi}"
  fi
}

# Resolve a completed candidate-mask experiment for viewers and QC.
lc_candidate_directory() {
  local seg="$LC_DISPLAY_ROOT/group_averages/tissue_segmentation"
  local name="FCM_Final_LC_Mask_$1"
  if [[ -d "$seg/clustering/$name" || ! -d "$seg/$name" ]]; then
    printf '%s\n' "$seg/clustering/$name"
  else
    printf '%s\n' "$seg/$name"
  fi
}

# Fits which start their own Nighres container may run on either host setup.
lc_container_runtime() {
  if command -v singularity >/dev/null; then
    printf '%s\n' singularity
  elif command -v apptainer >/dev/null; then
    printf '%s\n' apptainer
  else
    echo "Load Singularity or Apptainer before running this step." >&2
    return 1
  fi
}

# Reading the final masks and tables must use the same experiment in every viewer.
lc_full_ye_directory() {
  local tissue="$LC_DISPLAY_ROOT/group_averages/tissue_segmentation/tissue_characterization"
  printf '%s\n' "${LC_RAW_REFERENCE_OUT:-$tissue/FCM_Broad_Raw_qMRI_K4_Local_FullYe}"
}

lc_intensity_paths() {
  EXP="$(lc_full_ye_directory)"
  MASKS="${LC_INTENSITY_MASKS:-$EXP/masks_Ye25_intersect_GM_WM_corrected}"
  OUT="${LC_INTENSITY_OUT:-$EXP/intensity_analysis}"
}

# Print the file's own guide before any container, data access or write.
lc_show_guide() {
  sed -n '2,/^$/ {s/^# \{0,1\}//;p;}' "$1"
}
