"""Shared path and cohort definitions for the preprocessing scripts.

Edit N05 and N10 together only when defining a new experiment.
ORDER starts with the five fixed subjects so progressive N05 is comparable.
All folders below are computed from LC_BIDS_ROOT and LC_DISPLAY_ROOT.
"""

from __future__ import annotations

import csv
import json
import os
import re
from pathlib import Path
from typing import NamedTuple

BIDS_DEFAULT = Path("/data/pt_03187/data/in_vivo/bids")
SESSION = "ses-02"
N10 = tuple(f"sub-{i:03d}" for i in (4, 9, 11, 12, 13, 14, 15, 16, 17, 19))
N05 = tuple(f"sub-{i:03d}" for i in (4, 11, 12, 15, 17))
ORDER = N05 + tuple(s for s in N10 if s not in N05)
ECHOES = {"MTw": 4, "PDw": 6, "T1w": 6}
MAPS = {"R1": "R1map", "R2star": "R2starmap", "MTsat": "MTsat", "PD": "PDmap"}
SLABS = ("MT-on", "MT-off")


def envpath(name, default):
    return Path(os.environ.get(name) or default).expanduser().absolute()


class Paths:
    def __init__(self):
        self.bids = envpath("LC_BIDS_ROOT", BIDS_DEFAULT)
        self.derivatives = self.bids / "derivatives/LORAKS/derivatives"
        self.root = envpath("LC_DISPLAY_ROOT", self.derivatives / "nighres/echoes_to_mni")
        self.averages = self.root / "group_averages"

    def anatomy(self, subject):
        return self.root / subject / SESSION / "anat"

    def group_dir(self, key, size):
        if key.family == "SRC":
            folder = self.averages / "SRC" / key.contrast
        elif key.family == "MPM":
            folder = self.averages / "MPM" / MAPS.get(key.contrast, key.contrast)
        else:
            folder = self.averages / "LCslab"
        return folder / f"N{size:02d}"

    def group_mean(self, key, size=10):
        return self.group_dir(key, size) / f"{key.stem}_N{size:02d}_mean.nii.gz"


class Key(NamedTuple):
    family: str
    contrast: str
    echo: int = 0

    @property
    def stem(self):
        if self.family == "SRC":
            return f"{self.contrast}_echo-{self.echo:02d}"
        if self.family == "MPM":
            return MAPS.get(self.contrast, self.contrast)
        return "LCslab_" + self.contrast.lower()

    def label(self):
        return f"{self.family} | {self.contrast}" + (f" echo {self.echo:02d}" if self.echo else "")


def sort_key(k):
    contrasts = list(ECHOES) + list(MAPS) + list(SLABS)
    return (
        ("SRC", "MPM", "LCslab").index(k.family),
        contrasts.index(k.contrast) if k.contrast in contrasts else len(contrasts),
        k.contrast,
        k.echo,
    )


def protocol_keys():
    return (
        [Key("SRC", c, e) for c, n in ECHOES.items() for e in range(1, n + 1)]
        + [Key("MPM", c) for c in MAPS]
        + [Key("LCslab", c) for c in SLABS]
    )


def select_keys(expression, keys):
    """Examples: MTw:1, R1, PDw:all, LCslab, 2-4, or all."""
    aliases = {v.lower(): k.lower() for k, v in MAPS.items()}
    aliases.update(
        {"r2*": "r2star", "mt_on": "mt-on", "mt_off": "mt-off", "slab": "lcslab", "source": "src"}
    )
    selected = []
    for token in re.split(r"[,\s]+", expression.strip().lower()):
        if re.fullmatch(r"\d+(?:-\d+)?", token):
            ends = list(map(int, token.split("-")))
            matches = keys[ends[0] - 1 : ends[-1]] if 1 <= ends[0] <= ends[-1] <= len(keys) else []
        else:
            name, sep, echo = token.partition(":")
            name = aliases.get(name, name)
            matches = [k for k in keys if name in ("all", k.family.lower(), k.contrast.lower())]
            if sep and echo != "all":
                if not echo.isdigit():
                    raise ValueError(f"Invalid echo: {token}")
                matches = [k for k in matches if k.echo == int(echo)]
        if not matches:
            raise ValueError(f"Unknown image selection: {token}")
        selected.extend(matches)
    return list(dict.fromkeys(selected))


def write_rows(path, data, fields=None):
    if fields is None:
        fields = list(data[0])
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(data)


def read_json(path):
    return json.loads(path.read_text())
