#!/usr/bin/env python3
# Compute fixed N05 and N10 means, voxel coverage and subject lists.
#
# Select SRC, LCslab or MPM. Use --progressive --images MTw:1 to trace artifacts from N01 to
# N10. Finite, nonzero voxels contribute to the mean. Run check before run.
#
# Example from the project root
#     python3 preprocessing/average_images.py check --images SRC
#
# Source in the original export
#     03_Average-Echoes.py
#     04_Artifact-Test.py
#     08_Average-LCslab.py
#     10_Average-MPM-AHEAD.py

"""One fixed-cohort averaging implementation for source echoes, slabs and parameter maps."""

from __future__ import annotations

import os
import tempfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import nibabel as nib

import argparse
from collections import defaultdict
import re
from study import (
    Paths,
    ECHOES,
    N10,
    SLABS,
    sort_key,
    Key,
    MAPS,
    ORDER,
    SESSION,
    read_json,
    select_keys,
    write_rows,
)


# Locate aligned inputs by subject. A nested map outranks a loose copy.
# Two different files at the same priority are an error during preflight.
def stem(path):
    return re.sub(r"\.nii(?:\.gz)?$", "", path.name)


def niftis(directory):
    if not directory.is_dir():
        return []
    return sorted(
        p for p in directory.iterdir() if p.is_file() and p.name.endswith((".nii", ".nii.gz"))
    )


def map_name(name):
    for contrast, folder in MAPS.items():
        if name.lower() in (contrast.lower(), folder.lower()):
            return contrast
    return name


def decode(body, family, contrast=None):
    if family == "SRC":
        c = re.search(r"(?:^|_)acq-(MTw|PDw|T1w)(?:_|$)", body, re.I)
        e = re.search(r"(?:^|_)echo-(\d+)(?:_|$)", body)
        if c and e and c[1].lower() == contrast.lower() and "_part-mag_" in f"_{body}_":
            return Key(family, contrast, int(e[1]))
    elif family == "LCslab":
        m = re.search(r"(?:^|_)mt-(on|off)(?:_|$)", body, re.I)
        if m:
            return Key(family, "MT-" + m[1].lower())
    elif family == "MPM" and map_name(body).lower() == map_name(contrast or body).lower():
        return Key(family, map_name(contrast or body))
    return None


class Catalog:
    def __init__(self, paths, subjects=N10):
        self.items = defaultdict(list)
        self.priority = {}
        self.unclassified = []
        for sub in subjects:
            self._subject(paths.anatomy(sub), sub)

    def _add(self, entity, key, path, priority):
        if key is None:
            self.unclassified.append(path)
            return
        pair = entity, key
        old = self.priority.get(pair)
        if old is not None and priority > old:
            return
        if old != priority:
            self.priority[pair] = priority
            self.items[pair] = []
        if path.resolve() not in {p.resolve() for p in self.items[pair]}:
            self.items[pair].append(path)

    def _subject(self, anat, sub):
        prefix, suffix = sub + "_" + SESSION + "_", "_align-ahead_def-img"

        def body(path):
            name = stem(path)
            if name.startswith(prefix) and name.endswith(suffix):
                return name[len(prefix) : -len(suffix)]

        def scan(folder, family, contrast=None, priority=0):
            for path in niftis(folder):
                tag = body(path)
                if tag:
                    self._add(sub, decode(tag, family, contrast), path, priority)

        ahead = anat / "AHEAD"
        for c in ECHOES:
            scan(ahead / c, "SRC", c)
        scan(ahead / "LCslab", "LCslab")
        mpm = ahead / "MPM"
        if mpm.is_dir():
            for folder in sorted(mpm.iterdir()):
                if folder.is_dir():
                    scan(folder, "MPM", folder.name)
            scan(mpm, "MPM", priority=1)
        for path in niftis(anat):
            tag = body(path)
            if not tag:
                continue
            m = re.search(r"(?:^|_)acq-(MTw|T1w|PDw)(?:_|$)", tag, re.I)
            if m:
                c = next(c for c in ECHOES if c.lower() == m[1].lower())
                key = decode(tag, "SRC", c)
            elif "lcslab" in tag.lower():
                key = decode(tag, "LCslab")
            elif map_name(tag) in MAPS:
                key = Key("MPM", map_name(tag))
            else:
                continue
            self._add(sub, key, path, 2)

    def keys(self):
        result = set()
        result.update(Key("MPM", c) for c in MAPS)
        result.update(Key("LCslab", c) for c in SLABS)
        for c, n in ECHOES.items():
            result.update(Key("SRC", c, e) for e in range(1, n + 1))
        return sorted(result, key=sort_key)


# Check spatial compatibility and the provenance of each qMRI map.
def scalar(path):
    img = nib.load(str(path))
    if (
        len(img.shape) < 3
        or any(n != 1 for n in img.shape[3:])
        or not np.isfinite(img.affine).all()
    ):
        raise ValueError(f"Expected a scalar volume with a finite affine: {path}")
    return img


def verify_map(path, key, sub):
    meta = read_json(path.with_name(stem(path) + ".json"))
    expected = {
        "source_type": "original-qmri-canonical",
        "subject": sub,
        "session": SESSION,
        "parameter_map": MAPS.get(key.contrast, key.contrast),
        "canonical_reorientation": True,
        "ahead_resampling_interpolation": "linear",
    }
    for field, want in expected.items():
        if meta.get(field) != want:
            raise ValueError(f"{path}: expected {field}={want!r}")
    if "/derivatives/qMRI/" not in meta.get("source_file", ""):
        raise ValueError(f"{path}: missing original qMRI source provenance")


def destinations(paths, key, n, progressive, target):
    base = target or paths.averages
    if progressive:
        folder = base / "artifact test" / key.stem
    else:
        folder = base / paths.group_dir(key, n).relative_to(paths.averages)
    prefix = f"{key.stem}_N{n:02d}"
    return [folder / (prefix + s) for s in ("_mean.nii.gz", "_coverage.nii.gz", "_subjects.csv")]


def save_nifti(file, array, ref):
    header = ref.header.copy()
    header.set_data_shape(array.shape)
    header.set_data_dtype(array.dtype)
    header.set_slope_inter(None, None)
    nib.save(nib.Nifti1Image(array, ref.affine, header), str(file))


def z_blocks(shape, depth):
    for start in range(0, shape[2], depth):
        yield (slice(None), slice(None), slice(start, start + depth))


# Stage each mean, coverage image and subject list together. Back up overwritten files.
def save_group(files, total, count, ref, provenance, overwrite, depth):
    folder = files[0].parent
    folder.mkdir(parents=True, exist_ok=True)
    lock = folder / ("." + files[0].name + ".lock")
    lock.mkdir()
    try:
        if not overwrite and any(os.path.lexists(f) for f in files):
            raise FileExistsError(f"Existing group product: {files[0]}")
        with tempfile.TemporaryDirectory(dir=folder, prefix=".average-") as tmp:
            tmp = Path(tmp)
            mean = np.memmap(
                tmp / "mean.bin", dtype=np.float32, mode="w+", shape=count.shape, order="F"
            )
            for sl in z_blocks(count.shape, depth):
                mean[sl] = 0
                np.divide(total[sl], count[sl], out=mean[sl], where=count[sl] > 0)
            save_nifti(tmp / files[0].name, mean, ref)
            save_nifti(tmp / files[1].name, count, ref)
            write_rows(tmp / files[2].name, provenance)
            saved, published = {}, []
            backup = tmp / "previous"
            backup.mkdir()
            try:
                for f in files:
                    if f.is_symlink() or (f.exists() and not f.is_file()):
                        raise ValueError(f"Unexpected output: {f}")
                    if f.exists():
                        old = backup / f.name
                        f.rename(old)
                        saved[f] = old
                    os.link(tmp / f.name, f)
                    published.append(f)
                if saved:
                    archive = folder / "archive"
                    archive.mkdir(exist_ok=True)
                    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
                    backup.rename(archive / (stamp + "_" + files[0].name.split("_mean.nii")[0]))
            except BaseException:
                for f in published:
                    f.unlink()
                for f, old in saved.items():
                    old.rename(f)
                raise
    finally:
        lock.rmdir()


def average(paths, args):
    """Validate all inputs first, then accumulate finite nonzero voxels in slices."""
    if args.chunk_slices < 1:
        raise ValueError("--chunk-slices must be positive")
    catalog = Catalog(paths)
    keys = select_keys(args.images, catalog.keys())
    sizes = list(range(1, 11)) if args.progressive else sorted(set(args.sizes))
    subjects = ORDER[: max(sizes)]
    target = Path(args.output).absolute() if args.output else None
    issues = []
    plan = {}
    reference = None
    pdw = paths.group_mean(Key("SRC", "PDw", 1))
    mtw = paths.group_mean(Key("SRC", "MTw", 1))
    # The qMRI branch uses the N10 PDw reference. A combined run can use the registered PDw
    # echo that will generate it, after validating every input on its grid.
    if any(k.family == "MPM" for k in keys):
        if pdw.is_file():
            reference = scalar(pdw)
        elif Key("SRC", "PDw", 1) not in keys:
            raise FileNotFoundError(f"Run the PDw group average first: {pdw}")
        else:
            c = catalog.items[subjects[0], Key("SRC", "PDw", 1)]
            if len(c) == 1:
                reference = scalar(c[0])
    elif any(k.family == "LCslab" for k in keys) and mtw.is_file():
        reference = scalar(mtw)
    for k in keys:
        for sub in subjects:
            hits = catalog.items.get((sub, k), [])
            if k.family == "LCslab":
                hits = [p for p in hits if "_in-PDw_header_align-ahead_" in p.name]
            try:
                if len(hits) != 1:
                    raise ValueError(f"Expected one registered input, found {len(hits)}: {hits}")
                path = hits[0]
                img = scalar(path)
                if reference is None:
                    reference = img
                tol = 0.001 if k.family == "MPM" else 0.00001
                if img.shape[:3] != reference.shape[:3] or not np.allclose(
                    img.affine, reference.affine, atol=tol, rtol=0
                ):
                    raise ValueError(f"Grid mismatch: {path}")
                if k.family == "MPM":
                    verify_map(path, k, sub)
                plan[sub, k] = path
            except (OSError, ValueError, TypeError) as e:
                issues.append(f"{sub} {k.label()}: {e}")
        if args.mode == "run" and not args.overwrite:
            for n in sizes:
                existing = [
                    str(f)
                    for f in destinations(paths, k, n, args.progressive, target)
                    if os.path.lexists(f)
                ]
                if existing:
                    issues.append("Existing output: " + ", ".join(existing))
    if issues:
        raise ValueError("\n".join(issues))
    print(f"{len(plan)} registered inputs, cohort sizes {sizes}.")
    if args.mode == "check":
        return
    for k in keys:
        shape = reference.shape[:3]
        folder = destinations(paths, k, sizes[0], args.progressive, target)[0].parent
        folder.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".sum-", dir=folder) as temp:
            total = np.memmap(
                Path(temp) / "sum.bin", mode="w+", dtype=np.float64, shape=shape, order="F"
            )
            count = np.memmap(
                Path(temp) / "coverage.bin", mode="w+", dtype=np.uint8, shape=shape, order="F"
            )
            members = []
            for n, sub in enumerate(subjects, 1):
                path = plan[sub, k]
                img = nib.load(str(path), keep_file_open=True)
                for sl in z_blocks(shape, args.chunk_slices):
                    block = np.asarray(img.dataobj[sl], dtype=np.float32)
                    block = block.reshape(block.shape[:3])
                    valid = np.isfinite(block) & (block != 0)
                    np.add(total[sl], block, out=total[sl], where=valid)
                    np.add(count[sl], 1, out=count[sl], where=valid)
                members.append(dict(subject=sub, image_path=str(path)))
                if n in sizes:
                    files = destinations(paths, k, n, args.progressive, target)
                    listed = (
                        members if args.progressive else sorted(members, key=lambda r: r["subject"])
                    )
                    save_group(
                        files,
                        total,
                        count,
                        scalar(plan[subjects[0], k]),
                        listed,
                        args.overwrite,
                        args.chunk_slices,
                    )
                    print(files[0], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["check", "run"], nargs="?", default="check")
    parser.add_argument(
        "--images", help="SRC, MPM, LCslab, MTw:1, R1, a comma-separated selection or all"
    )
    parser.add_argument(
        "--sizes",
        type=int,
        choices=range(1, 11),
        nargs="+",
        default=[5, 10],
        help="Group sizes in fixed subject order (default 5 10)",
    )
    parser.add_argument(
        "--progressive",
        action="store_true",
        help="Save N01 through N10 in the artifact test folder. Defaults to MTw:1",
    )
    parser.add_argument(
        "--chunk-slices", type=int, default=12, help="Number of slices to read together"
    )
    parser.add_argument(
        "--output", type=Path, help="Optional separate destination for group averages"
    )
    parser.add_argument(
        "--overwrite", action="store_true", help="Archive old triples when replacing existing means"
    )
    args = parser.parse_args()
    args.images = args.images or ("MTw:1" if args.progressive else "all")
    try:
        average(Paths(), args)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
