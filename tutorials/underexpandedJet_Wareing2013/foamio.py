"""Minimal readers for ASCII OpenFOAM internalFields (uniform or nonuniform, scalar or vector)."""
import re
from pathlib import Path

import numpy as np


def read_field(path, ncells=None):
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+uniform\s+(\([^)]*\)|[^;]+);", txt)
    if m:
        v = m.group(1).strip()
        val = np.array(v.strip("()").split(), float) if v.startswith("(") else float(v)
        return np.tile(val, (ncells, 1)) if np.ndim(val) else np.full(ncells, val)
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    n = int(m.group(2))
    body = txt[m.end():]
    if m.group(1) == "vector":
        vals = re.findall(r"\(([^()]+)\)", body[: body.find("\n)\n") + 1])[:n]
        return np.array([v.split() for v in vals], float)
    return np.array(body.split(None, n)[:n], float)


def cell_centres(case):
    """Cell centres from `postProcess -func writeCellCentres -time 0` (writes 0/C)."""
    return read_field(Path(case) / "0" / "C")
