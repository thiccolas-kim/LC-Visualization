#!/usr/bin/env bash
# Fit a rigid initialization from paired landmarks.
#
# Use points and centers to prepare the correspondence files. Inspect moving and fixed
# points before fit. This stage initializes registration without image optimization.
#
# Use the ANTs host environment for transforms and an FSL environment for viewing.
#
# Example from the project root
#     bash atlases/adil/initialize_landmarks.sh qc
#
# Source in the original export
#     56_Adil-Landmark-Initialization.sh

source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../../paths.sh" || exit 1
case "${1:-}" in
  -h|--help)
    lc_show_guide "${BASH_SOURCE[0]}"
    exit 0
    ;;
esac

# Stage 56: manual paired landmark rigid initialization; no optimization or changes to native inputs.
set -euo pipefail
ROOT="$LC_DISPLAY_ROOT"
ADIL="$ROOT/atlases/Adil"
NATIVE="$ADIL/template/native_nifti"
AVG="$ROOT/group_averages"
OUT="${ADIL_REG_OUT:-$ADIL/registered_AHEAD_from_native}/00_landmark_initialization"
CSV="$OUT/landmarks_RAS_mm.csv"
FIT="$OUT/rigid"
MTW="$AVG/SRC/MTw/N10/MTw_echo-01_N10_mean.nii.gz"
R1="$AVG/MPM/R1map/N10/R1map_N10_mean.nii.gz"
PD="$AVG/MPM/PDmap/N10/PDmap_N10_mean.nii.gz"
MTSAT="$AVG/MPM/MTsat/N10/MTsat_N10_mean.nii.gz"
R2="$AVG/MPM/R2starmap/N10/R2starmap_N10_mean.nii.gz"
LUT="$NATIVE/Adil_native.lut"
SIF="${NIGHRES_SIF:-$NIGHRES_CONTAINER}"
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ANTS_THREADS:-4}"
die() {
  echo "ERROR: $*" >&2; exit 1
}
req() { [[ -s "$1" ]] || die "Missing: $1"; }
need() { command -v "$1" >/dev/null || die "Missing command: $1"; }
pysetup() {
  if python3 -c 'import numpy,nibabel' >/dev/null 2>&1; then
    PY=(python3)
  elif command -v singularity >/dev/null && [[ -f "$SIF" ]]; then
    PY=(singularity exec --bind "$ROOT:$ROOT" "$SIF" python3)
  elif command -v apptainer >/dev/null && [[ -f "$SIF" ]]; then
    PY=(apptainer exec --bind "$ROOT:$ROOT" "$SIF" python3)
  else die 'Need Python with numpy/nibabel or the Nighres container'; fi
}
points() {
  mkdir -p "$OUT"
  if [[ ! -e "$CSV" ]]; then
    (
      set -o noclobber
      cat >"$CSV" <<'CSV'
landmark,moving_x,moving_y,moving_z,fixed_x,fixed_y,fixed_z
superior_aqueduct,,,,,,
aqueduct_fourth_ventricle_junction,,,,,,
ventral_pontomesencephalic_junction,,,,,,
ventral_pontomedullary_junction,,,,,,
obex,,,,,,
red_nucleus_right,,,,,,
red_nucleus_left,,,,,,
CSV
    )
  fi
  printf 'Landmark CSV (RAS world coordinates in mm; leave all six fields blank to omit a row):\n%s\n' "$CSV"
  cat "$CSV"
}
centers() {
  pysetup
  req "$NATIVE/labels_native.nii.gz"
  "${PY[@]}" - "$NATIVE/labels_native.nii.gz" <<'PY'
import sys, numpy as np, nibabel as nib

im = nib.load(sys.argv[1])
a = np.asanyarray(im.dataobj)
for id, name in [(2, "red_nucleus_right"), (3, "red_nucleus_left"), (81, "obex")]:
    ijk = np.nonzero(a == id)
    if len(ijk[0]) == 0:
        print(name, "ABSENT")
        continue
    p = nib.affines.apply_affine(im.affine, [x.mean() for x in ijk])
    print(name, ",".join(f"{v:.3f}" for v in p))
print("Suggested native label centroids only; inspect manually before using.")
PY
}
view_moving() {
  need fsleyes
  req "$LUT"
  for f in GRE_0p2mm b0 dwi fa labels_native; do req "$NATIVE/$f.nii.gz"; done
  fsleyes -s default -hc "$NATIVE/GRE_0p2mm.nii.gz" -ot volume -n 'Moving | GRE' \
    "$NATIVE/b0.nii.gz" -ot volume -n 'Moving | b0' -d \
    "$NATIVE/dwi.nii.gz" -ot volume -n 'Moving | DWI' -d \
    "$NATIVE/fa.nii.gz" -ot volume -n 'Moving | FA' -d \
    "$NATIVE/labels_native.nii.gz" -ot label -l "$LUT" -a 45 -n 'Moving | Native labels' &
}
view_fixed() {
  need fsleyes
  for f in "$MTW" "$R1" "$PD" "$MTSAT" "$R2"; do req "$f"; done
  fsleyes -s default -hc -wl 0 -38.37062 -24.5 -xz 1300 -yz 1300 -zz 1300 \
    "$MTW" -ot volume -dr 750 950 -n 'Fixed | MTw' \
    "$R1" -ot volume -dr 0.1 0.75 -n 'Fixed | R1' -d \
    "$PD" -ot volume -dr 0 170 -n 'Fixed | PD' -d \
    "$MTSAT" -ot volume -dr 0 0.8 -n 'Fixed | MTsat' -d \
    "$R2" -ot volume -dr 0 50 -n 'Fixed | R2star' -d &
}
fit() {
  req "$CSV"
  req "$NATIVE/native_geometry.json"
  need antsApplyTransforms
  need antsApplyTransformsToPoints
  pysetup
  for f in "$MTW" "$PD" "$R1" "$MTSAT" "$R2" "$NATIVE/GRE_0p2mm.nii.gz" "$NATIVE/b0.nii.gz" "$NATIVE/dwi.nii.gz" "$NATIVE/fa.nii.gz" "$NATIVE/labels_native.nii.gz"; do req "$f"; done
  [[ ! -e "$FIT" ]] || die "Fit already exists: $FIT. Preserve it and use ADIL_REG_OUT to create a new run."
  STAGE=$(mktemp -d "$OUT/.rigid_partial.XXXXXXXX")
  echo "Working directory: $STAGE (retained for diagnosis on failure)"
  cp "$CSV" "$STAGE/landmarks_RAS_mm.csv"
  "${PY[@]}" - "$STAGE" "$NATIVE" "$MTW" "$PD" "$R1" "$MTSAT" "$R2" <<'PY'
import sys, csv, json, itertools
from pathlib import Path
import numpy as np, nibabel as nib

out, native, mtw, pd, r1, mtsat, r2 = map(Path, sys.argv[1:])
moving = nib.load(native / "GRE_0p2mm.nii.gz")
fixed = nib.load(mtw)
keys = ["moving_x", "moving_y", "moving_z", "fixed_x", "fixed_y", "fixed_z"]
names = []
m = []
f = []
with (out / "landmarks_RAS_mm.csv").open() as fp:
    for row in csv.DictReader(fp):
        vals = [(row.get(k) or "").strip() for k in keys]
        if not any(vals):
            continue
        if not all(vals):
            raise ValueError(f"Incomplete landmark: {row['landmark']}")
        a = np.array([float(x) for x in vals])
        name = row["landmark"].strip()
        if not np.isfinite(a).all() or not name or name in names:
            raise ValueError(f"Invalid/duplicate landmark: {name}")
        names.append(name)
        m.append(a[:3])
        f.append(a[3:])
if len(names) < 4:
    raise ValueError("Enter >=4 paired landmarks; 6–7 well-spread points recommended.")
m = np.array(m)
f = np.array(f)
for a, im, side in [(m, moving, "moving"), (f, fixed, "fixed")]:
    vox = nib.affines.apply_affine(np.linalg.inv(im.affine), a)
    if np.any((vox < -0.5) | (vox > np.array(im.shape[:3]) - 0.5)):
        raise ValueError(
            f"{side} landmarks outside image FOV; check RAS world mm, not voxel indices."
        )
    if np.linalg.matrix_rank(a - a.mean(0), tol=1e-3) < 2:
        raise ValueError(f"{side} points collinear")
    if np.min([np.linalg.norm(x - y) for x, y in itertools.combinations(a, 2)]) < 0.5:
        raise ValueError(f"{side} duplicate/near-duplicate points")
    if np.linalg.matrix_rank(a - a.mean(0), tol=0.5) < 3:
        print(f"WARNING: {side} points approximately planar; add bilateral landmarks if possible.")


def rigid(m, f):
    x = m - m.mean(0)
    y = f - f.mean(0)
    u, s, vt = np.linalg.svd(x.T @ y)
    D = np.eye(3)
    D[-1, -1] = np.linalg.det(vt.T @ u.T)
    R = vt.T @ D @ u.T
    t = f.mean(0) - R @ m.mean(0)
    return R, t


R, t = rigid(m, f)
H = np.eye(4)
H[:3, :3] = R
H[:3, 3] = t
pred = m @ R.T + t
err = np.linalg.norm(pred - f, axis=1)
rms = float(np.sqrt(np.mean(err**2)))
# ANTs resamples images by pulling fixed-space points back into moving space, in LPS.
C = np.diag([-1.0, -1.0, 1.0, 1.0])
pull = C @ np.linalg.inv(H) @ C
p = list(pull[:3, :3].ravel()) + list(pull[:3, 3])
(out / "Adil_to_AHEAD_landmark_rigid.txt").write_text(
    "#Insight Transform File V1.0\n#Transform 0\nTransform: AffineTransform_double_3_3\nParameters: "
    + " ".join(f"{v:.17g}" for v in p)
    + "\nFixedParameters: 0 0 0\n"
)
np.savetxt(out / "moving_to_fixed_RAS_matrix.txt", H, fmt="%.12g")
np.savetxt(out / "fixed_to_moving_LPS_matrix.txt", pull, fmt="%.12g")
with (out / "fixed_points_LPS.csv").open("w") as fp:
    w = csv.writer(fp)
    w.writerow(["x", "y", "z"])
    w.writerows(f * np.array([-1, -1, 1]))
with (out / "landmark_residuals.csv").open("w") as fp:
    w = csv.writer(fp)
    w.writerow(
        ["landmark", "predicted_fixed_x", "predicted_fixed_y", "predicted_fixed_z", "error_mm"]
    )
    w.writerows([[name, *x, e] for name, x, e in zip(names, pred, err)])
scale = float(np.sum((m - m.mean(0)) @ R.T * (f - f.mean(0))) / np.sum((m - m.mean(0)) ** 2))
report = {
    "landmarks": names,
    "rms_mm": rms,
    "max_error_mm": float(err.max()),
    "det_rotation": float(np.linalg.det(R)),
    "diagnostic_similarity_scale_not_applied": scale,
    "moving_to_fixed_RAS": H.tolist(),
    "fixed_to_moving_LPS": pull.tolist(),
}
(out / "fit_report.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
if rms > 3 or err.max() > 5:
    print(
        "WARNING: sizable residuals; inspect correspondences and anatomical fit before registration."
    )
# Crop fixed images on their common native N10 grid; no resampling or coordinate reset.
lo = np.array([-38, -85, -75])
hi = np.array([38, 5, 25])
corners = np.array(list(itertools.product(*zip(lo, hi))))
v = nib.affines.apply_affine(np.linalg.inv(fixed.affine), corners)
start = np.maximum(0, np.floor(v.min(0)).astype(int))
stop = np.minimum(fixed.shape, np.ceil(v.max(0)).astype(int) + 1)
sl = tuple(slice(a, b) for a, b in zip(start, stop))
for name, path in [("MTw", mtw), ("PD", pd), ("R1", r1), ("MTsat", mtsat), ("R2star", r2)]:
    im = nib.load(path)
    if im.shape != fixed.shape or not np.allclose(im.affine, fixed.affine, atol=1e-4, rtol=0):
        raise ValueError(f"Fixed grid mismatch: {path}")
    nib.save(im.slicer[sl], out / f"fixed_{name}_crop.nii.gz")
print("Fixed QC crop voxel bounds:", start, stop)
PY
  XFM="$STAGE/Adil_to_AHEAD_landmark_rigid.txt"
  antsApplyTransformsToPoints -d 3 -i "$STAGE/fixed_points_LPS.csv" -o "$STAGE/pulled_points_LPS.csv" -t "$XFM"
  "${PY[@]}" - "$STAGE" <<'PY'
import sys, csv, numpy as np
from pathlib import Path

p = Path(sys.argv[1])
H = np.loadtxt(p / "fixed_to_moving_LPS_matrix.txt")


def read(n):
    with (p / n).open() as f:
        return np.array([[float(r[k]) for k in ["x", "y", "z"]] for r in csv.DictReader(f)])


x = read("fixed_points_LPS.csv")
y = read("pulled_points_LPS.csv")
expected = x @ H[:3, :3].T + H[:3, 3]
e = np.max(np.linalg.norm(y - expected, axis=1))
print("ANTs point transform max discrepancy (mm):", e)
if not np.isfinite(e) or e > 0.01:
    raise ValueError("ITK transform check failed")
PY
  for name in GRE_0p2mm b0 dwi fa labels_native; do
    interp=Linear
    [[ "$name" != labels_native ]] || interp=GenericLabel
    antsApplyTransforms -d 3 -i "$NATIVE/$name.nii.gz" -r "$STAGE/fixed_MTw_crop.nii.gz" -t "$XFM" -n "$interp" -o "$STAGE/${name}_rigid.nii.gz"
  done
  "${PY[@]}" - "$STAGE" <<'PY'
import sys, numpy as np, nibabel as nib
from pathlib import Path

p = Path(sys.argv[1])
ref = nib.load(p / "fixed_MTw_crop.nii.gz")
for f in sorted(p.glob("*_rigid.nii.gz")):
    im = nib.load(f)
    a = im.get_fdata(dtype=np.float32)
    if (
        im.shape != ref.shape
        or not np.allclose(im.affine, ref.affine, atol=1e-4, rtol=0)
        or not np.isfinite(a).all()
        or not np.any(a)
    ):
        raise ValueError(f"Empty/nonfinite/misaligned output: {f}")
    print(f.name, "nonzero voxels:", np.count_nonzero(a))
PY
  touch "$STAGE/.complete"
  [[ ! -e "$FIT" ]] || die 'Destination appeared during run; staged outputs retained.'
  mv -T --no-clobber "$STAGE" "$FIT"
  [[ ! -d "$STAGE" ]] || die 'Could not promote staged fit; retained for diagnosis.'
  echo "Completed: $FIT"
}
view_fit() {
  need fsleyes
  [[ -f "$FIT/.complete" ]] || die 'Run fit first'
  req "$LUT"
  fsleyes -s default -hc -wl 0 -38.37062 -24.5 -xz 1200 -yz 1200 -zz 1200 \
    "$FIT/fixed_MTw_crop.nii.gz" -ot volume -dr 750 950 -n 'Fixed | MTw' \
    "$FIT/fixed_PD_crop.nii.gz" -ot volume -dr 0 170 -n 'Fixed | PD' -d \
    "$FIT/fixed_R1_crop.nii.gz" -ot volume -dr 0.1 0.75 -n 'Fixed | R1' -d \
    "$FIT/fixed_MTsat_crop.nii.gz" -ot volume -dr 0 0.8 -n 'Fixed | MTsat' -d \
    "$FIT/fixed_R2star_crop.nii.gz" -ot volume -dr 0 50 -n 'Fixed | R2star' -d \
    "$FIT/GRE_0p2mm_rigid.nii.gz" -ot volume -a 55 -n 'Moving | GRE landmark rigid' \
    "$FIT/b0_rigid.nii.gz" -ot volume -n 'Moving | b0 landmark rigid' -d \
    "$FIT/dwi_rigid.nii.gz" -ot volume -n 'Moving | DWI landmark rigid' -d \
    "$FIT/fa_rigid.nii.gz" -ot volume -n 'Moving | FA landmark rigid' -d \
    "$FIT/labels_native_rigid.nii.gz" -ot label -l "$LUT" -a 45 -n 'Moving | Labels landmark rigid' -d &
}
case "${1:-help}" in
  points) points ;; centers) centers ;; moving) view_moving ;; fixed) view_fixed ;; fit) fit ;; view) view_fit ;;
  qc) cat "$FIT/fit_report.json" "$FIT/landmark_residuals.csv" ;;
  *) echo 'Usage: initialize_landmarks.sh {points|centers|moving|fixed|fit|view|qc}' ;;
esac
