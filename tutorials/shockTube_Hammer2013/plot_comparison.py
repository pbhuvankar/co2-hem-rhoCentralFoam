#!/usr/bin/env python3
"""Compare the OpenFOAM shock-tube solution at t = 0.06 s with Bhuvankar et al. (2023), Fig. 7,
and with Hammer et al. (2013).

Usage (from this case folder, after ./Allrun):   python3 plot_comparison.py
Writes shocktube_t0.06_comparison.png and shocktube_t0.06_comparison_zoom.png.

Reference data:
  bhuvankar2023/fig7{a,b,c}.csv      Bhuvankar et al. (2023), Fig. 7, 'Simulation' curves (P [MPa], T [K],
                                     alpha_s), extracted from the vector paths of the published PDF
  reference/munk_ST_data.m  Hammer et al. (2013), digitized (pk, Tk, ak)
OpenFOAM dry-ice volume fraction alpha_s = xsol * rho / rho_s(T), with the solid density fit used in
Bhuvankar et al. (2023) (reference/density.m).
"""
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TIME = "0.06"
REF_LABEL = "Bhuvankar et al. (2023)"


def rho_solid(T):
    return -0.0224 * T * T + 6.8896 * T + 1070.8


def read_foam_scalar(time, field):
    """Read the internalField of an ASCII OpenFOAM volScalarField."""
    s = open(os.path.join(HERE, time, field)).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", s)
    if m is None:
        raise ValueError(f"{field}: expected a nonuniform internalField")
    n = int(m.group(1))
    return np.array(s[m.end():].split(")")[0].split(), dtype=float)[:n]


def read_hammer(path):
    s = open(path).read()
    out = {}
    for name in ("pk", "Tk", "ak"):
        block = re.search(name + r"\s*=\s*\[(.*?)\]", s, re.S).group(1)
        rows = [[float(v) for v in re.split(r"[,\s]+", line.strip()) if v]
                for line in block.strip().split("\n") if line.strip()]
        out[name] = np.array(rows)
    return out


# OpenFOAM
p, T = read_foam_scalar(TIME, "p") / 1e6, read_foam_scalar(TIME, "T")
rho, xsol = read_foam_scalar(TIME, "rho"), read_foam_scalar(TIME, "xsol")
x = (np.arange(len(p)) + 0.5) * 100.0 / len(p)
of = {"p": p, "T": T, "as": xsol * rho / rho_solid(T)}

# Bhuvankar et al. (2023) and Hammer et al. (2013)
ref = {k: np.loadtxt(os.path.join(HERE, "bhuvankar2023", f"fig7{c}.csv"), delimiter=",", skiprows=1)
       for k, c in (("p", "a"), ("T", "b"), ("as", "c"))}
H = read_hammer(os.path.join(HERE, "reference", "munk_ST_data.m"))
ham = {"p": H["pk"], "T": H["Tk"], "as": H["ak"]}

plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
STYLE = [("OpenFOAM (Tadmor + Minmod)", dict(color="#2a78d6", lw=2)),
         (REF_LABEL, dict(color="#0b0b0b", lw=1.3)),
         ("Hammer et al. (2013)", dict(color="#eb6834", lw=1.5, ls="-."))]
PANELS = [("p", "P (MPa)", "(a) Pressure"), ("T", "T (K)", "(b) Temperature"),
          ("as", r"$\alpha_s$", "(c) Dry-ice volume fraction")]


def figure(xlim, ylims, fname, title):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
    for ax, (k, ylabel, ptitle), ylim in zip(axes, PANELS, ylims):
        ax.plot(x, of[k], label=STYLE[0][0], **STYLE[0][1])
        ax.plot(ref[k][:, 0], ref[k][:, 1], label=STYLE[1][0], **STYLE[1][1])
        ax.plot(ham[k][:, 0], ham[k][:, 1], label=STYLE[2][0], **STYLE[2][1])
        ax.set(xlim=xlim, ylim=ylim, xlabel="x (m)", ylabel=ylabel, title=ptitle)
    axes[0].legend(frameon=False, loc="upper right", fontsize=9)
    fig.suptitle(title, fontsize=11)
    fig.savefig(os.path.join(HERE, fname), dpi=130)
    print("wrote", fname)


figure((0, 100), [(0, 3.5), (190, 340), (0, 0.01)], "shocktube_t0.06_comparison.png",
       "Shock tube with dry-ice formation: 3 MPa / 0.1 MPa, 250 K, t = 0.06 s")
figure((45, 80), [(0, 1.2), (190, 340), (0, 0.01)], "shocktube_t0.06_comparison_zoom.png",
       "Shock tube with dry-ice formation, zoom on x = 45-80 m")
