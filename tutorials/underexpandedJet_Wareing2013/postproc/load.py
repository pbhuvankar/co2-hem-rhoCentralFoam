"""Shared loader for the Wareing jet postprocessing, k-epsilon run (d = 1 mm, axis = z, radius = x)."""
import sys
from pathlib import Path
import numpy as np

CASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CASE))
from foamio import read_field  # noqa: E402

D = 1e-3
TIMES = sorted((p.name for p in CASE.iterdir()
                if p.is_dir() and (p / "T").exists() and p.name not in ("0", "0.orig")), key=float)
# Cell centres, written by Allrun: postProcess -func writeCellCentres -latestTime
C = read_field(CASE / next(t for t in reversed(TIMES) if (CASE / t / "C").exists()) / "C")
R, Z = C[:, 0] / D, C[:, 2] / D
AXIS = np.where(R < R.min() * 1.01)[0]
AXIS = AXIS[np.argsort(Z[AXIS])]


def field(t, name):
    v = read_field(CASE / t / name, len(R))
    return np.linalg.norm(v, axis=1) if v.ndim == 2 else v


# Dry-ice table map (intS in CO2solid.f90): coordinates beyond the 500 x 500 table are
# clamped by the guardrail, which freezes p and T at the table corner.
A = np.array([[2.8918382, -4.0595087e-4, -5.0744393e-2],
              [1.1739108e-16, 1.3452944e-2, 1.2636264],
              [9.9631548e-4, 1.1397794e-2, 2.0705831]])


def clamped(t):
    v, e1, xs = 1 / field(t, "rho"), field(t, "e") / 1000, field(t, "xsol")
    nm = v * A[2, 0] + e1 * A[2, 1] + A[2, 2]
    v2 = 499 * (v * A[0, 0] + e1 * A[0, 1] + A[0, 2]) / nm + 1
    e2 = 499 * (v * A[1, 0] + e1 * A[1, 1] + A[1, 2]) / nm + 1
    intS = (xs > 0.01) & (np.abs(field(t, "p") - 0.518e6) > 1.0)   # not the trip_props branch
    return intS & ((v2 > 499.999) | (v2 < 1.001) | (e2 < 1.001) | (e2 > 499.999))
