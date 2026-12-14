#!/usr/bin/env bash
# Preview archiving selected Bianciardi registration products.
#
# Review the generated-path list before --apply. The older reset procedure can move active
# results. Keep it separate from experiment 05 retention.
#
# Example from the project root
#     bash maintenance/archive_iit_trials.sh --dry-run
#
# Source in the original export
#     36_Archive-Bianciardi-Registrations.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../paths.sh" || exit 1

set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ATL="$ROOT/atlases/Biancardi"
MODE="${1:---dry-run}"
case "$MODE" in
  --dry-run | --apply) ;;
  -h | --help)
    echo "Usage: $0 [--dry-run|--apply]"; exit 0
    ;;
  *)
    echo "Usage: $0 [--dry-run|--apply]" >&2; exit 2
    ;;
esac
[[ $# -le 1 ]] || {
  echo 'Too many arguments' >&2; exit 2
}
[[ -d "$ATL/raw" && -d "$ATL/template/IIT" && -d "$ATL/template/MNI" ]] || {
  echo "Missing expected source directories under $ATL; refusing to move anything." >&2; exit 1
}
for name in IITmean_t1_256.nii.gz T2w.nii.gz FA.nii.gz; do
  [[ -f "$ATL/template/IIT/$name" ]] || {
    echo "Missing IIT template: $name; refusing to move anything." >&2; exit 1
  }
done
[[ ! -L "$ATL/archive" ]] || {
  echo 'Archive is a symlink; refusing to proceed.' >&2; exit 1
}
STAMP=$(date +%Y-%m-%d_%H%M%S)
DEST="$ATL/archive/${STAMP}_registration_reset"
# Explicit generated paths only. Preserve all raw data and source templates.
CANDIDATES=(registered_AHEAD registered_AHEAD_from_IIT template/MNI/transforms template/IIT/transforms)
ITEMS=()
for rel in "${CANDIDATES[@]}"; do
  if [[ -e "$ATL/$rel" || -L "$ATL/$rel" ]]; then
    [[ -d "$ATL/$rel" && ! -L "$ATL/$rel" ]] || {
      echo "Unexpected non-directory or symlink: $ATL/$rel" >&2; exit 1
    }
    ITEMS+=("$rel")
  fi
done
if ((${#ITEMS[@]} == 0)); then
  echo 'No matching registration outputs to archive.'; exit 0
fi
printf 'Archive destination: %s\n' "$DEST"
for rel in "${ITEMS[@]}"; do printf '  MOVE %s -> %s\n' "$rel" "archive/$(basename "$DEST")/$rel"; done
printf '\nPreserve: raw/, template/IIT/ source images, template/MNI/ source images, existing archive contents.\n'
if [[ "$MODE" == --dry-run ]]; then
  echo 'Dry run only. Use --apply to perform these moves.'; exit 0
fi
mkdir -p "$ATL/archive"
# mkdir without -p ensures we never merge into an existing archive snapshot.
mkdir "$DEST"
MANIFEST="$DEST/moved_paths.tsv"
printf 'original_path\tarchived_path\n' >"$MANIFEST"
trap 'echo "Archive operation interrupted or failed. Check $MANIFEST and the archive directory before retrying." >&2' ERR
for rel in "${ITEMS[@]}"; do
  src="$ATL/$rel"
  dst="$DEST/$rel"
  mkdir -p "$(dirname "$dst")"
  [[ ! -e "$dst" && ! -L "$dst" ]] || {
    echo "Destination exists: $dst" >&2; exit 1
  }
  mv -T -- "$src" "$dst"
  printf '%s\t%s\n' "$src" "$dst" >>"$MANIFEST"
  printf 'Archived %s\n' "$rel"
done
printf '\nDone. Archive: %s\nManifest: %s\n' "$DEST" "$MANIFEST"
ls -la "$ATL"
