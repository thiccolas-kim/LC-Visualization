#!/usr/bin/env python3
# Organize registered and raw atlas overlays and build display helpers.
#
# Read the earlier atlas products, organize the full and raw display folders and preserve
# the common color mapping. The Edlow promotion scripts import this builder by filename.
#
# Example that writes files from the project root
#     python3 atlases/earlier/build_display_library.py
#
# Source in the original export
#     13_Build-Organize-Display-Atlases.py

"""Build and organize FSLeyes atlas overlays into 0_Display/full and 0_Display/raw.

This standalone script can be run AFTER the previous scripts, or instead of
build_display_library.py. It does not re-register atlas images.

  0_Display/
    common_brainstem.lut, color_legend.tsv
    full/                          # previously created registered_AHEAD products
      <combined registered files> # EXCEPT Ye, which remains unregistered
      LC/                         # LC-only registered atlas labels + native Ye
    raw/                           # combined original/native-space atlas products
      <combined raw files + Ye>   # Ye is byte-for-byte identical to full/Ye
      LC/                         # raw LC-only atlas labels + native Ye

Biancardi and Edlow share the registered-color IDs with the original scripts.
Shi's 0.35 probability gradient uses green, yellow, red bins (0.35-0.5,
0.5-0.75, >=0.75). Separate launchers are generated for each raw family.

USAGE:
  python3 build_display_library.py
  python3 build_display_library.py --skip-raw-build
  python3 build_display_library.py --refresh-raw

Requires numpy and nibabel in the same Python environment as your old scripts.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import filecmp
import re
import shlex
import stat
import sys
from pathlib import Path

try:
    import nibabel as nib
    import numpy as np
except ImportError as exc:
    raise SystemExit(
        "Missing dependency. Install with: python3 -m pip install numpy nibabel"
    ) from exc

DEFAULT_ROOT = Path(
    (
        os.environ.get(
            "LC_DISPLAY_ROOT",
            "/data/pt_03187/data/in_vivo/bids/derivatives/LORAKS/derivatives/nighres/echoes_to_mni",
        )
    )
)

# Shared label IDs/colors, matching the prior display script wherever applicable.
STRUCTURES = {
    "LC": (1, "LC | Locus coeruleus", "#2986DE"),
    "LPB": (2, "LPB | Lateral parabrachial", "#F08436"),
    "LDTg-CGPn": (3, "LDTg-CGPn | Laterodorsal tegmental / CGPn", "#8753C7"),
    "PTg": (4, "PTg | Pedunculotegmental", "#23B59C"),
    "SubC": (5, "SubC | Subcoeruleus", "#DC5A96"),
    "MPB": (6, "MPB | Medial parabrachial", "#E7B21F"),
    "PnO-PnC": (7, "PnO-PnC | Oral/caudal pontine reticular", "#986A39"),
    "PBC": (8, "PBC | Parabrachial complex", "#E5A453"),
    "LDTg": (9, "LDTg | Laterodorsal tegmental", "#A17BE1"),
    "MnR": (10, "MnR | Median raphe", "#F0705B"),
    "DR": (11, "DR | Dorsal raphe", "#E64B62"),
    "VTA": (12, "VTA | Ventral tegmental area", "#2CB66E"),
    "PnO": (13, "PnO | Oral pontine reticular", "#B48058"),
    "PAG": (14, "PAG | Periaqueductal gray", "#9CAE2D"),
    "mRt": (15, "mRt | Mesencephalic reticular formation", "#21A6C3"),
    "LL": (16, "LL | Lateral lemniscus", "#4E66D9"),
    "SCPCR": (17, "SCPCR | Cerebellorubral tract", "#B048B3"),
    "SCPCT": (18, "SCPCT | Cerebellothalamic tract", "#ED8231"),
    "SCPSC": (19, "SCPSC | Anterior spinocerebellar tract", "#268D8A"),
    "ML": (20, "ML | Medial lemniscus", "#A97545"),
    "Ye_0": (101, "Ye | 0-5% (green)", "#26B447"),
    "Ye_5": (102, "Ye | 5-25% (yellow)", "#FFDB26"),
    "Ye_25": (103, "Ye | >25% (red)", "#F33F34"),
    "ShiP_35": (121, "ShiProb | 0.35-<0.50 (green)", "#26B447"),
    "ShiP_50": (122, "ShiProb | 0.50-<0.75 (yellow)", "#FFDB26"),
    "ShiP_75": (123, "ShiProb | >=0.75 (red)", "#F33F34"),
}

BIANCARDI_CODES = {
    "PnO-PnC": "PnO_PnC",
    "MPB": "MPB",
    "SubC": "SubC",
    "LPB": "LPB",
    "LDTg-CGPn": "LDTg_CGPn",
    "PTg": "PTg",
    "LC": "LC",
}

SHI_CODES = {
    "LL": ("LLL_Atlas.nii.gz", "LLR_Atlas.nii.gz"),
    "SCPCR": ("SCPCRL_Atlas.nii.gz", "SCPCRR_Atlas.nii.gz"),
    "SCPCT": ("SCPCTL_Atlas.nii.gz", "SCPCTR_Atlas.nii.gz"),
    "SCPSC": ("SCPSCL_Atlas.nii.gz", "SCPSCR_Atlas.nii.gz"),
    "ML": ("MLL_Atlas.nii.gz", "MLR_Atlas.nii.gz"),
}

OUTPUTS = [
    ("Biancardi_raw_0.25", "Biancardi_raw_0.25_combined.nii.gz"),
    ("Biancardi_raw_0.35", "Biancardi_raw_0.35_combined.nii.gz"),
    ("Edlow_raw", "Edlow_raw_combined.nii.gz"),
    ("Shi_raw_0.35", "Shi_raw_0.35_combined.nii.gz"),
    ("Shi_raw_0.50", "Shi_raw_0.50_combined.nii.gz"),
    ("Shi_raw_prob", "Shi_raw_0.35_probability_gradient.nii.gz"),
]


def label_id(name: str) -> int:
    return STRUCTURES[name][0]


def load(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"Required file is missing: {path}")
    img = nib.load(str(path))
    if len(img.shape) != 3:
        raise ValueError(f"Expected a 3D volume, got shape {img.shape}: {path}")
    return img


def same_grid(a, b, source: Path):
    if a.shape != b.shape or not np.allclose(a.affine, b.affine, atol=1e-4, rtol=0):
        raise ValueError(
            f"Different voxel grid/affine: {source}\n"
            "Files within ONE combined raw atlas must already share a grid."
        )


def save_label_volume(outpath: Path, labels, reference, description: str):
    labels = np.asarray(labels)
    if labels.dtype != np.uint8:
        raise TypeError(f"Expected uint8 labels, got {labels.dtype}")
    hdr = reference.header.copy()
    hdr.set_data_dtype(np.uint8)
    hdr["cal_min"] = 0
    hdr["cal_max"] = int(labels.max())
    hdr["descrip"] = description[:79].encode("ascii", errors="replace")
    result = nib.Nifti1Image(labels, reference.affine, header=hdr)
    for getter, setter in (
        (reference.get_qform, result.set_qform),
        (reference.get_sform, result.set_sform),
    ):
        transform, code = getter(coded=True)
        if transform is not None and code:
            setter(transform, int(code))
    tmp = outpath.with_name(f".{outpath.name}.{os.getpid()}.tmp.nii.gz")
    try:
        nib.save(result, str(tmp))
        os.replace(tmp, outpath)
    finally:
        if tmp.exists():
            tmp.unlink()
    print(f"  Saved: {outpath}")


def normalized_stem(path: Path) -> str:
    name = path.name
    if name.endswith(".nii.gz"):
        name = name[:-7]
    elif name.endswith(".nii"):
        name = name[:-4]
    return name.lower()


def find_template(folder: Path) -> Path | None:
    if not folder.exists():
        return None
    cands = sorted(folder.rglob("*.nii*"))
    if not cands:
        return None
    preferred = []
    for p in cands:
        s = normalized_stem(p)
        score = 10
        if "template" in s:
            score -= 3
        if "t1" in s:
            score -= 3
        if "brain" in s:
            score -= 2
        if "struc" in s:
            score -= 1
        preferred.append((score, len(str(p)), p))
    preferred.sort()
    return preferred[0][2]


def recursive_candidates(folder: Path, include_ext=(".nii", ".nii.gz")):
    if not folder.exists():
        return []
    result = []
    for p in folder.rglob("*"):
        if not p.is_file():
            continue
        if any(str(p).endswith(ext) for ext in include_ext):
            result.append(p)
    return sorted(result)


def cutoff_matches(path: Path, cutoff: str) -> bool:
    text = str(path)
    # Flexible enough for names like 0.35, 35, binary_0.35, thresholded_binary_0.35.
    compact = cutoff.replace("0.", "")
    return (cutoff in text) or re.search(
        rf"(^|[^0-9]){re.escape(compact)}([^0-9]|$)", text
    ) is not None


def find_biancardi_mask(raw_root: Path, cutoff: str, base: str, side: str) -> tuple[Path, bool]:
    """Return (path, already_binarized). Prefer explicit cutoff; otherwise raw probability."""
    folder = raw_root / "atlases" / "Biancardi" / "raw" / "2a.BrainstemNucleiAtlas_MNI"
    if not folder.exists():
        raise FileNotFoundError(f"Missing Biancardi raw MNI atlas directory: {folder}")
    target = f"{base}_{side}".lower()
    candidates = []
    for path in recursive_candidates(folder):
        stem = normalized_stem(path)
        # Matches e.g. LC_l, LC_l_MNI, LC_l_something, and side-prefixed L_LC
        prefix = (
            stem == target
            or stem.startswith(target + "_")
            or stem.startswith(target + "-")
            or stem == f"{side}_{base}".lower()
            or stem.startswith(f"{side}_{base}_".lower())
        )
        if prefix:
            candidates.append(path)
    explicit = [p for p in candidates if cutoff_matches(p, cutoff)]
    if explicit:
        ranked = sorted(
            explicit,
            key=lambda p: (
                0 if ("binary" in str(p).lower() or "threshold" in str(p).lower()) else 1,
                len(str(p)),
                str(p),
            ),
        )
        choice = ranked[0]
        if len(ranked) > 1:
            print(
                f"    NOTE: {len(ranked)} explicit Biancardi candidates for {target}; using {choice}"
            )
        return choice, ("binary" in str(choice).lower() or "threshold" in str(choice).lower())
    # Fallback: original unthresholded native MNI probability map.
    if len(candidates) == 1:
        print(
            f"    Using raw probabilities for {base}_{side} (threshold {cutoff}): {candidates[0].name}"
        )
        return candidates[0], False
    if len(candidates) > 1:
        raise ValueError(
            f"Ambiguous Biancardi source for {target}, cutoff {cutoff}:\n  "
            + "\n  ".join(str(p) for p in candidates)
            + "\nPlease inspect these files rather than choosing silently."
        )
    raise FileNotFoundError(
        f"No Biancardi MNI mask for {base}_{side} in {folder}.\n"
        "List the inner files in 2a.BrainstemNucleiAtlas_MNI to adjust filename matching."
    )


def biancardi_files(root: Path, cutoff: str) -> list[tuple[str, Path, bool]]:
    result = []
    for struct, base in BIANCARDI_CODES.items():
        for side in ("l", "r"):
            path, is_binary = find_biancardi_mask(root, cutoff, base, side)
            result.append((struct, path, is_binary))
    return result


def normalize_probability(data: np.ndarray, path: Path) -> np.ndarray:
    """Accept probabilities in [0,1] or [0,100]; reject ambiguous/unusable ranges."""
    x = np.asarray(data, dtype=np.float32)
    if not np.all(np.isfinite(x)):
        raise ValueError(f"Non-finite probabilities: {path}")
    lo, hi = float(x.min()), float(x.max())
    if lo < -1e-5 or hi > 100.001:
        raise ValueError(f"Unexpected probability range [{lo}, {hi}] in {path}")
    if hi > 1.001:
        x = x / 100.0
    return x


def combine_biancardi(
    outpath: Path, mask_files: list[tuple[str, Path, bool]], cutoff: float, name: str
):
    reference = load(mask_files[0][1])
    labels = np.zeros(reference.shape, dtype=np.uint8)
    total_overwritten = 0
    print(f"\n[{name}] grid={reference.shape}, threshold={cutoff}")
    for struct, path, already_binary in mask_files:
        img = load(path)
        same_grid(reference, img, path)
        data = np.asanyarray(img.dataobj)
        if already_binary:
            mask = np.isfinite(data) & (data > 0.5)
        else:
            mask = normalize_probability(data, path) >= cutoff
        overlap = int(np.count_nonzero(mask & (labels != 0)))
        labels[mask] = label_id(struct)
        total_overwritten += overlap
        print(f"  {struct:<11} {path.name:<40} voxels={int(mask.sum()):>8,}; overlap={overlap:,}")
    if total_overwritten:
        print(f"  NOTE: {total_overwritten:,} overlapping assignments; LC is applied last.")
    save_label_volume(outpath, labels, reference, name)


def normalize_edlow_name(name: str) -> str | None:
    tokens = re.findall(r"[a-z0-9]+", name.lower())
    tokens = [t for t in tokens if t not in {"aan", "left", "right", "l", "r", "v2p0", "v2"}]
    flat = "".join(tokens)
    if not flat or flat in {"background", "unknown", "none"}:
        return None
    aliases = {
        "LC": {"lc", "locuscoeruleus", "locuscaeruleus"},
        "PBC": {"pbc", "parabrachialcomplex", "parabrachialnucleus", "parabrachialnuclei"},
        "LDTg": {"ldtg", "laterodorsaltegmental", "laterodorsaltegmentalnucleus"},
        "MnR": {"mnr", "medianraphe", "medianraphenucleus"},
        "DR": {"dr", "dorsalraphe", "dorsalraphenucleus"},
        "VTA": {"vta", "ventraltegmentalarea", "ventraltegmental"},
        "PnO": {
            "pno",
            "oralpontinereticular",
            "oralpontinereticularnucleus",
            "pontinereticularoral",
        },
        "PAG": {"pag", "periaqueductalgray", "periaqueductalgrey"},
        "mRt": {"mrt", "mesencephalicreticularformation", "mesencephalicreticular"},
        "PTg": {
            "ptg",
            "pedunculotegmental",
            "pedunculopontine",
            "pedunculopontinenucleus",
            "pedunculopontinetegmental",
        },
    }
    for key, candidates in aliases.items():
        if flat in candidates:
            return key
    return None


def read_edlow_lut(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"Edlow label dictionary missing: {path}")
    mapping = {}
    raw = {}
    for n, line in enumerate(path.read_text().splitlines(), start=1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split()
        try:
            old_id = int(parts[0])
        except (IndexError, ValueError):
            continue
        if old_id == 0 or len(parts) < 5:
            continue
        try:
            float(parts[1])
            float(parts[2])
            float(parts[3])
            name = " ".join(parts[4:])
        except ValueError:
            name = parts[1]
        if old_id in raw:
            raise ValueError(f"Duplicate Edlow label ID {old_id} in {path}")
        raw[old_id] = name
        mapping[old_id] = normalize_edlow_name(name)
    if not raw:
        raise ValueError(f"Could not read any labels from Edlow LUT: {path}")
    return raw, mapping


def labels_present(data):
    seen = set()
    for z in range(0, data.shape[2], 8):
        slab = data[:, :, z : z + 8]
        if np.issubdtype(slab.dtype, np.floating):
            if not np.all(np.isfinite(slab)):
                raise ValueError("Edlow atlas contains NaN/Inf label values")
            if np.any(np.abs(slab - np.rint(slab)) > 1e-3):
                raise ValueError("Edlow AAN_Brainstem is not a discrete integer-label image.")
        seen.update(int(x) for x in np.unique(slab))
    return seen


def build_edlow(root: Path, out: Path):
    folder = root / "atlases" / "Edlow" / "raw"
    brainstem_path = folder / "AAN_Brainstem_MNI152_1mm_v2p0.nii"
    lc_path = folder / "AAN_LC_MNI152_1mm_v2p0.nii"
    lut_path = folder / "AAN_Brainstem_v2p0_Color_LUT_FreeSurfer.txt"
    first = load(brainstem_path)
    raw, mapping = read_edlow_lut(lut_path)
    data = np.asanyarray(first.dataobj)
    present = labels_present(data) - {0}
    unknown = {
        i: raw.get(i, "NOT IN LUT")
        for i in sorted(present)
        if i not in mapping or mapping[i] is None
    }
    if unknown:
        raise ValueError(
            "Edlow codes cannot be reliably identified from its LUT: "
            f"{unknown}. Add an explicit alias rather than guessing."
        )
    labels = np.zeros(first.shape, dtype=np.uint8)
    print(f"\n[Edlow raw] grid = {first.shape}; using named IDs from the raw LUT")
    for orig in sorted(present):
        key = mapping[orig]
        if key == "LC":
            continue
        mask = data == orig
        labels[mask] = label_id(key)
        print(f"  input={orig:<4} {raw[orig]:<28} => {key:<6} voxels={int(mask.sum()):,}")
    lc_img = load(lc_path)
    same_grid(first, lc_img, lc_path)
    lc_data = np.asanyarray(lc_img.dataobj)
    lc_mask = np.isfinite(lc_data) & (lc_data > 0)
    labels[lc_mask] = label_id("LC")
    print(f"  Separate LC mask: {int(lc_mask.sum()):,} voxels; overwrites overlapping labels")
    save_label_volume(
        out / "Edlow_raw_combined.nii.gz", labels, first, "Edlow raw AAN with shared colors"
    )


def load_probability(path: Path, reference=None):
    img = load(path)
    if reference is not None:
        same_grid(reference, img, path)
    data = np.asanyarray(img.dataobj, dtype=np.float32)
    if not np.all(np.isfinite(data)):
        raise ValueError(f"Non-finite values found in Shi probability map: {path}")
    return img, normalize_probability(data, path)


def build_shi_binary(root: Path, out: Path, cutoff: float):
    folder = root / "atlases" / "Shi" / "raw"
    files = []
    for struct, pair in SHI_CODES.items():
        for fname in pair:
            files.append((struct, folder / fname))
    reference = load(files[0][1])
    labels = np.zeros(reference.shape, dtype=np.uint8)
    total_overwritten = 0
    print(
        f"\n[Shi raw {cutoff:.2f}] grid = {reference.shape}; thresholding probability maps at >= {cutoff:.2f}"
    )
    for struct, path in files:
        _, data = load_probability(path, reference)
        mask = data >= cutoff
        overlap = int(np.count_nonzero(mask & (labels != 0)))
        labels[mask] = label_id(struct)
        total_overwritten += overlap
        print(f"  {struct:<11} {path.name:<24} voxels={int(mask.sum()):>8,}; overlap={overlap:,}")
    if total_overwritten:
        print(
            f"  NOTE: {total_overwritten:,} repeated/overlapping assignments; later structures take precedence."
        )
    outname = out / f"Shi_raw_{cutoff:.2f}_combined.nii.gz"
    save_label_volume(
        outname, labels, reference, f"Shi raw thresholded at {cutoff:.2f} with shared tract colors"
    )


def build_shi_probability_gradient(root: Path, out: Path, lower_cutoff: float = 0.35):
    folder = root / "atlases" / "Shi" / "raw"
    first_path = folder / next(iter(SHI_CODES.values()))[0]
    reference = load(first_path)
    overall_max = np.zeros(reference.shape, dtype=np.float32)
    print(
        f"\n[Shi raw probability gradient] grid = {reference.shape}; using max probability across selected Shi tracts"
    )
    for struct, pair in SHI_CODES.items():
        _, left = load_probability(folder / pair[0], reference)
        _, right = load_probability(folder / pair[1], reference)
        struct_max = np.maximum(left, right)
        overall_max = np.maximum(overall_max, struct_max)
        print(f"  {struct:<11} peak max probability = {float(struct_max.max()):.4f}")
    labels = np.zeros(reference.shape, dtype=np.uint8)
    mask35 = (overall_max >= lower_cutoff) & (overall_max < 0.50)
    mask50 = (overall_max >= 0.50) & (overall_max < 0.75)
    mask75 = overall_max >= 0.75
    labels[mask35] = label_id("ShiP_35")
    labels[mask50] = label_id("ShiP_50")
    labels[mask75] = label_id("ShiP_75")
    print(f"  Voxels {lower_cutoff:.2f}-<0.50: {int(mask35.sum()):,}")
    print(f"  Voxels 0.50-<0.75: {int(mask50.sum()):,}")
    print(f"  Voxels >=0.75:       {int(mask75.sum()):,}")
    save_label_volume(
        out / "Shi_raw_0.35_probability_gradient.nii.gz",
        labels,
        reference,
        "Shi raw probability bins: green 0.35-<0.50, yellow 0.50-<0.75, red >=0.75",
    )


def write_lut(out: Path):
    lines = ["# Shared FSLeyes lookup table: label_value R G B anatomy"]
    for _, (value, name, rgb) in sorted(STRUCTURES.items(), key=lambda x: x[1][0]):
        rgb = rgb.lstrip("#")
        comps = [int(rgb[i : i + 2], 16) / 255 for i in (0, 2, 4)]
        lines.append(f"{value:<4} {comps[0]:.6f} {comps[1]:.6f} {comps[2]:.6f} {name}")
    path = out / "common_brainstem_raw.lut"
    path.write_text("\n".join(lines) + "\n")
    print(f"Saved shared LUT: {path}")


def write_legend(out: Path):
    lines = ["value\tstructure\thex_color"]
    for _, (value, name, rgb) in sorted(STRUCTURES.items(), key=lambda x: x[1][0]):
        lines.append(f"{value}\t{name}\t{rgb}")
    (out / "color_legend_raw.tsv").write_text("\n".join(lines) + "\n")


def write_executable(path: Path, lines: list[str]):
    path.write_text("\n".join(lines) + "\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    print(f"Saved launcher: {path}")


REGISTERED_NAMES = [
    "Ye_combined.nii.gz",
    "Biancardi_0.25_combined.nii.gz",
    "Biancardi_0.35_combined.nii.gz",
    "Edlow_combined.nii.gz",
    "Shi_0.35_combined.nii.gz",
    "Shi_0.50_combined.nii.gz",
]
REGISTERED_LC_NAMES = [
    "Ye_LC_probabilities.nii.gz",
    "Biancardi_0.25_LC.nii.gz",
    "Biancardi_0.35_LC.nii.gz",
    "Edlow_LC.nii.gz",
]
RAW_LC_NAMES = [
    "Ye_LC_probabilities.nii.gz",
    "Biancardi_raw_0.25_LC.nii.gz",
    "Biancardi_raw_0.35_LC.nii.gz",
    "Edlow_raw_LC.nii.gz",
]


def move_without_overwriting(source: Path, destination: Path):
    if not source.exists():
        return
    if destination.exists():
        if (
            source.is_file()
            and destination.is_file()
            and filecmp.cmp(source, destination, shallow=False)
        ):
            source.unlink()  # exact redundant generated copy
            print(f"  Removed duplicate: {source}")
        else:
            print(
                f"  WARNING: both paths exist and differ; leaving both untouched:\n"
                f"    {source}\n    {destination}"
            )
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(source), str(destination))
    print(f"  Moved: {source} -> {destination}")


def atomic_copy(source: Path, destination: Path):
    if not source.is_file():
        raise FileNotFoundError(source)
    if destination.is_file():
        if not filecmp.cmp(source, destination, shallow=False):
            raise ValueError(
                f"Expected identical copies, but the files differ:\n"
                f"  source: {source}\n  target: {destination}\n"
                "No replacement performed. Check the source alignment first."
            )
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    tmp = destination.with_name(f".{destination.name}.{os.getpid()}.tmp")
    try:
        shutil.copy2(source, tmp)
        os.replace(tmp, destination)
    finally:
        if tmp.exists():
            tmp.unlink()
    print(f"  Copied (unchanged spatial data): {source.name} -> {destination}")


def prepare_layout(root: Path):
    atlas_dir = root / "atlases"
    display = atlas_dir / "0_Display"
    full = display / "full"
    raw = display / "raw"
    display.mkdir(parents=True, exist_ok=True)
    full.mkdir(parents=True, exist_ok=True)

    old_raw = atlas_dir / "0_Display_raw"
    if old_raw.is_dir():
        if not raw.exists():
            shutil.move(str(old_raw), str(raw))
            print(f"  Moved existing raw display directory: {old_raw} -> {raw}")
        else:
            for name in [filename for _, filename in OUTPUTS]:
                move_without_overwriting(old_raw / name, raw / name)
            for name in ("common_brainstem_raw.lut", "color_legend_raw.tsv"):
                move_without_overwriting(old_raw / name, raw / name)
            print(f"  Old raw launchers/other files, if any, remain in {old_raw}")
    raw.mkdir(parents=True, exist_ok=True)

    # Previously 'full' contained registered_AHEAD products (plus native Ye).
    for filename in REGISTERED_NAMES:
        move_without_overwriting(display / filename, full / filename)

    old_lc = display / "LC"
    new_lc = full / "LC"
    if old_lc.is_dir() and not new_lc.exists():
        shutil.move(str(old_lc), str(new_lc))
        print(f"  Moved registered LC directory: {old_lc} -> {new_lc}")
    elif old_lc.is_dir():
        for filename in REGISTERED_LC_NAMES:
            move_without_overwriting(old_lc / filename, new_lc / filename)
    new_lc.mkdir(parents=True, exist_ok=True)
    (raw / "LC").mkdir(parents=True, exist_ok=True)
    return display, full, raw


def ensure_registered_lut(display: Path):
    lut = display / "common_brainstem.lut"
    if lut.exists():
        return lut
    # Same fixed anatomical IDs/colors as the earlier script.
    lines = ["# Shared label IDs for registered and raw atlas variants"]
    for _, (value, name, color) in sorted(STRUCTURES.items(), key=lambda x: x[1][0]):
        rgb = color.lstrip("#")
        parts = [int(rgb[i : i + 2], 16) / 255 for i in (0, 2, 4)]
        lines.append(f"{value} {parts[0]:.6f} {parts[1]:.6f} {parts[2]:.6f} {name}")
    lut.write_text("\n".join(lines) + "\n")
    print(f"  Generated shared LUT: {lut}")
    return lut


def build_ye_if_missing(root: Path, full: Path):
    """Build directly from original Ye volumes if prior output isn't available."""
    dest = full / "Ye_combined.nii.gz"
    if dest.is_file():
        return
    folder = root / "atlases" / "Ye" / "LC_7T_prob"
    sources = [folder / f"LCTMP_n53_5SD_prob{x}.nii.gz" for x in (0, 5, 25)]
    first = load(sources[0])
    labels = np.zeros(first.shape, dtype=np.uint8)
    prev = None
    for cutoff, path in zip((0, 5, 25), sources):
        img = load(path)
        same_grid(first, img, path)
        data = np.asanyarray(img.dataobj)
        mask = np.isfinite(data) & (data > 0)
        if prev is not None and np.any(mask & ~prev):
            print(f"  WARNING: Ye >{cutoff}% isn't nested inside previous threshold")
        labels[mask] = label_id(f"Ye_{cutoff}")
        prev = mask
    save_label_volume(dest, labels, first, "Native Ye LC probability bins: 0-5, 5-25, >25")


def extract_only_lc(source: Path, target: Path, overwrite: bool):
    if not source.is_file():
        print(f"  WARNING: LC source not found: {source}")
        return False
    if target.exists() and not overwrite:
        return True
    img = load(source)
    data = np.asanyarray(img.dataobj)
    if np.issubdtype(data.dtype, np.floating):
        if not np.all(np.isfinite(data)) or np.any(np.abs(data - np.rint(data)) > 1e-3):
            raise ValueError(f"Not an integer-label map: {source}")
    labels = np.asarray(data == label_id("LC"), dtype=np.uint8)
    count = int(np.count_nonzero(labels))
    if count == 0:
        raise ValueError(f"No LC voxels (label ID=1) in {source}")
    save_label_volume(target, labels, img, "LC-only label 1; same shared blue color")
    print(f"  LC voxels: {count:,} in {target.name}")
    return True


def make_lc_outputs(full: Path, raw: Path, refresh_lc: bool):
    print("\n[LC-only overlays]")
    registered_map = {
        "Biancardi_0.25_combined.nii.gz": "Biancardi_0.25_LC.nii.gz",
        "Biancardi_0.35_combined.nii.gz": "Biancardi_0.35_LC.nii.gz",
        "Edlow_combined.nii.gz": "Edlow_LC.nii.gz",
    }
    raw_map = {
        "Biancardi_raw_0.25_combined.nii.gz": "Biancardi_raw_0.25_LC.nii.gz",
        "Biancardi_raw_0.35_combined.nii.gz": "Biancardi_raw_0.35_LC.nii.gz",
        "Edlow_raw_combined.nii.gz": "Edlow_raw_LC.nii.gz",
    }
    for source, filename in registered_map.items():
        extract_only_lc(full / source, full / "LC" / filename, refresh_lc)
    for source, filename in raw_map.items():
        extract_only_lc(raw / source, raw / "LC" / filename, refresh_lc)
    # Ye is the same native-space LC probability atlas in both branches.
    ye = full / "Ye_combined.nii.gz"
    atomic_copy(ye, full / "LC" / "Ye_LC_probabilities.nii.gz")
    atomic_copy(ye, raw / "Ye_combined.nii.gz")
    atomic_copy(ye, raw / "LC" / "Ye_LC_probabilities.nii.gz")


def generic_launcher(
    path: Path,
    reference: Path,
    overlays: list[tuple[str, Path]],
    lut: Path,
    mtw: bool = False,
    selected_index: int = 0,
):
    # Avoid generating broken launchers when some build tasks failed.
    if not reference.is_file():
        print(f"  WARNING: launcher not written, missing background: {reference}")
        return
    missing = [str(p) for _, p in overlays if not p.is_file()]
    if missing:
        print(
            f"  WARNING: launcher {path.name} not written; missing overlays:\n  "
            + "\n  ".join(missing)
        )
        return
    prefix = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        f"BG={shlex.quote(str(reference))}",
        f"LUT={shlex.quote(str(lut))}",
        'command -v fsleyes >/dev/null || { echo "FSLeyes is not in PATH" >&2; exit 1; }',
    ]
    opts = [
        "fsleyes",
        "-wl",
        "4.086349",
        "-38.37062",
        "-24.5",
        "-xz",
        "350",
        "-yz",
        "350",
        "-zz",
        "350",
    ]
    if mtw:
        opts += ['"$BG"', "-n", '"MTw N10 average"', "-dr", "750", "950"]
    else:
        opts += ['"$BG"', "-n", '"Native MNI background"']
    cmd = "exec " + " ".join(opts)
    for i, (name, src) in enumerate(overlays):
        cmd += " \\\n  " + shlex.quote(str(src))
        cmd += f' -n {shlex.quote(name)} -ot label -l "$LUT" -a 65'
        if i != selected_index:
            cmd += " -d"
    write_executable(path, prefix + [cmd])


def make_launchers(root: Path, display: Path, full: Path, raw: Path):
    print("\n[Rebuilding FSLeyes launchers]")
    lut_full = ensure_registered_lut(display)
    lut_raw = raw / "common_brainstem_raw.lut"
    mtw = root / "group_averages" / "SRC" / "MTw" / "N10" / "MTw_echo-01_N10_mean.nii.gz"

    full_ov = [
        ("Ye | native (unregistered)", full / "Ye_combined.nii.gz"),
        ("Biancardi | 0.25", full / "Biancardi_0.25_combined.nii.gz"),
        ("Biancardi | 0.35", full / "Biancardi_0.35_combined.nii.gz"),
        ("Edlow | AHEAD", full / "Edlow_combined.nii.gz"),
        ("Shi | 0.35", full / "Shi_0.35_combined.nii.gz"),
        ("Shi | 0.50", full / "Shi_0.50_combined.nii.gz"),
    ]
    registered_lc = [
        ("Ye | native LC probabilities", full / "LC" / "Ye_LC_probabilities.nii.gz"),
        ("Biancardi | LC 0.25", full / "LC" / "Biancardi_0.25_LC.nii.gz"),
        ("Biancardi | LC 0.35", full / "LC" / "Biancardi_0.35_LC.nii.gz"),
        ("Edlow | LC AHEAD", full / "LC" / "Edlow_LC.nii.gz"),
    ]
    generic_launcher(full / "open_fsleyes.sh", mtw, full_ov, lut_full, mtw=True, selected_index=1)
    generic_launcher(
        full / "LC" / "open_fsleyes.sh", mtw, registered_lc, lut_full, mtw=True, selected_index=1
    )

    btemplate = find_template(root / "atlases" / "Biancardi" / "raw" / "2c.Templates_MNI")
    stemplate = root / "atlases" / "Shi" / "raw" / "MNI152_T1_SS_RAS_1mm.nii.gz"
    raw_reference = stemplate if stemplate.is_file() else btemplate
    if btemplate is not None:
        generic_launcher(
            raw / "open_biancardi_raw.sh",
            btemplate,
            [
                ("Biancardi raw | 0.25", raw / "Biancardi_raw_0.25_combined.nii.gz"),
                ("Biancardi raw | 0.35", raw / "Biancardi_raw_0.35_combined.nii.gz"),
            ],
            lut_raw,
        )
    if raw_reference is not None:
        generic_launcher(
            raw / "open_edlow_raw.sh",
            raw_reference,
            [
                ("Edlow raw | full", raw / "Edlow_raw_combined.nii.gz"),
            ],
            lut_raw,
        )
    # Ye has never been transformed to AHEAD. Use its native MNI template
    # for a standalone raw-space viewer (the data are still also in full/).
    ye_template = (
        root
        / "atlases"
        / "Ye"
        / "LC_7T_prob"
        / "mni_icbm152_t1_tal_nlin_asym_09b_hires_FSL_bbox_struc_brain_CSFin.nii"
    )
    if ye_template.is_file():
        generic_launcher(
            raw / "open_ye_raw.sh",
            ye_template,
            [
                ("Ye | original LC probabilities", raw / "Ye_combined.nii.gz"),
            ],
            lut_raw,
        )
    if stemplate.is_file():
        generic_launcher(
            raw / "open_shi_raw.sh",
            stemplate,
            [
                ("Shi raw | binary 0.35", raw / "Shi_raw_0.35_combined.nii.gz"),
                ("Shi raw | binary 0.50", raw / "Shi_raw_0.50_combined.nii.gz"),
                ("Shi raw | probability >=0.35", raw / "Shi_raw_0.35_probability_gradient.nii.gz"),
            ],
            lut_raw,
        )
    if raw_reference is not None:
        generic_launcher(
            raw / "LC" / "open_fsleyes.sh",
            raw_reference,
            [
                ("Ye | native LC probabilities", raw / "LC" / "Ye_LC_probabilities.nii.gz"),
                ("Biancardi raw | LC 0.25", raw / "LC" / "Biancardi_raw_0.25_LC.nii.gz"),
                ("Biancardi raw | LC 0.35", raw / "LC" / "Biancardi_raw_0.35_LC.nii.gz"),
                ("Edlow raw | LC", raw / "LC" / "Edlow_raw_LC.nii.gz"),
            ],
            lut_raw,
        )

    # Preserve the convenient legacy entry points with corrected paths.
    entrypoints = [
        (display / "open_fsleyes.sh", full / "open_fsleyes.sh"),
        (display / "open_LC_fsleyes.sh", full / "LC" / "open_fsleyes.sh"),
        (display / "open_raw_LC_fsleyes.sh", raw / "LC" / "open_fsleyes.sh"),
    ]
    for shortcut, destination in entrypoints:
        if destination.is_file():
            write_executable(
                shortcut,
                [
                    "#!/usr/bin/env bash",
                    "set -euo pipefail",
                    f'exec bash {shlex.quote(str(destination))} "$@"',
                ],
            )
    # If a legacy 0_Display/LC subdir still exists, leave a working shim there.
    legacy_lc = display / "LC"
    if legacy_lc.exists() and (full / "LC" / "open_fsleyes.sh").is_file():
        write_executable(
            legacy_lc / "open_fsleyes.sh",
            [
                "#!/usr/bin/env bash",
                "set -euo pipefail",
                f'exec bash {shlex.quote(str(full / "LC" / "open_fsleyes.sh"))} "$@"',
            ],
        )


def write_layout_readme(display: Path):
    (display / "README_display_layout.txt").write_text("""ATLAS DISPLAY ORGANIZATION

0_Display/full/ = registered_AHEAD combined overlays, except Ye.
0_Display/full/LC/ = LC-only extractions from the registered_AHEAD
  combined overlays, except Ye, which remains in its original space.
0_Display/raw/ = combined original/native-space atlas overlays.
0_Display/raw/LC/ = LC-only extractions from those native atlases.

IMPORTANT: Ye has NEVER BEEN REGISTERED to AHEAD by these scripts.
The Ye_combined.nii.gz files in full/ and raw/ are identical copies
of one native-space probability atlas. The LC/ Ye files are also copies.
Visual alignment with MTw does not establish that Ye is AHEAD-registered.

All masks in a combined atlas share its internal grid; different raw
atlas families may use different MNI variants or resolutions. Compare
native-space overlays with their own family templates first.

Registered MTw background: 750 to 950, coordinates (4.086349, -38.37062, -24.5).
Run from this directory:
  bash open_fsleyes.sh          # original registered-AHEAD full overlays + native Ye
  bash open_LC_fsleyes.sh       # registered-AHEAD LC overlays + native Ye
  bash open_raw_LC_fsleyes.sh   # raw atlas LC overlays + native Ye
  bash raw/open_biancardi_raw.sh
  bash raw/open_edlow_raw.sh
  bash raw/open_shi_raw.sh
  bash raw/open_ye_raw.sh       # if Ye native template exists

The Shi raw 0.35 probability-gradient overlay is a three-bin label map:
  0.35<=prob<0.50 green; 0.50<=prob<0.75 yellow; prob>=0.75 red.
It shows the maximum probability over the five selected bilateral tracts;
it is not a continuous-valued image.
""")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        default=DEFAULT_ROOT,
        help="Path to echoes_to_mni (default: Ohio project path)",
    )
    parser.add_argument(
        "--skip-raw-build",
        action="store_true",
        help="Organize already-built raw overlays without recomputation",
    )
    parser.add_argument(
        "--refresh-raw",
        action="store_true",
        help="Rebuild raw atlas files even if they already exist",
    )
    parser.add_argument(
        "--refresh-lc", action="store_true", help="Rebuild LC-only extracted overlays"
    )
    parser.add_argument(
        "--only",
        choices=[name for name, _ in OUTPUTS],
        nargs="*",
        help="Only build these raw variants (still organizes available files)",
    )
    args = parser.parse_args()
    if args.skip_raw_build and args.refresh_raw:
        parser.error("--skip-raw-build and --refresh-raw are mutually exclusive")
    root = args.root.expanduser().resolve()
    try:
        print("[1/5] Organizing previous display outputs")
        display, full, raw = prepare_layout(root)
        ensure_registered_lut(display)
        build_ye_if_missing(root, full)
        write_lut(raw)
        write_legend(raw)

        print("\n[2/5] Building missing native-space raw combined atlases")
        tasks = [
            (
                "Biancardi_raw_0.25",
                lambda: combine_biancardi(
                    raw / "Biancardi_raw_0.25_combined.nii.gz",
                    biancardi_files(root, "0.25"),
                    0.25,
                    "Biancardi native MNI 0.25",
                ),
            ),
            (
                "Biancardi_raw_0.35",
                lambda: combine_biancardi(
                    raw / "Biancardi_raw_0.35_combined.nii.gz",
                    biancardi_files(root, "0.35"),
                    0.35,
                    "Biancardi native MNI 0.35",
                ),
            ),
            ("Edlow_raw", lambda: build_edlow(root, raw)),
            ("Shi_raw_0.35", lambda: build_shi_binary(root, raw, 0.35)),
            ("Shi_raw_0.50", lambda: build_shi_binary(root, raw, 0.50)),
            ("Shi_raw_prob", lambda: build_shi_probability_gradient(root, raw, 0.35)),
        ]
        failures = []
        selected = set(args.only) if args.only else {key for key, _ in tasks}
        if args.skip_raw_build:
            print("  Skipping rebuild; using existing files (if present).")
        else:
            for name, action in tasks:
                if name not in selected:
                    continue
                target = raw / dict(OUTPUTS)[name]
                if target.is_file() and not args.refresh_raw:
                    print(f"  Already present: {target.name}; skipping")
                    continue
                try:
                    action()
                except (ValueError, OSError) as exc:
                    failures.append(name)
                    print(f"  ERROR [{name}]: {exc}", file=sys.stderr)

        print("\n[3/5] Copying native Ye into BOTH branches")
        atomic_copy(full / "Ye_combined.nii.gz", raw / "Ye_combined.nii.gz")

        print("\n[4/5] Building LC-only files")
        make_lc_outputs(full, raw, args.refresh_lc)

        print("\n[5/5] Updating launcher paths")
        make_launchers(root, display, full, raw)
        write_layout_readme(display)

        print("\nDone. Data are organized under:")
        print(f"  {full}  (AHEAD products, EXCEPT native Ye)")
        print(f"  {raw}   (original/native atlas coordinates)")
        print("Ye is a native/unregistered atlas copied identically into both.")
        print("Main registered view: bash " + str(display / "open_fsleyes.sh"))
        print("Registered LC view:  bash " + str(display / "open_LC_fsleyes.sh"))
        print("Raw Shi view:        bash " + str(raw / "open_shi_raw.sh"))
        if failures:
            print("Failed raw builds: " + ", ".join(failures), file=sys.stderr)
            return 1
        return 0
    except (ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
