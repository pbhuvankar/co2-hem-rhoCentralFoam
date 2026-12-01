"""Filled contours of axial velocity Uz, temperature T and solid mass fraction xsol over the
0-6 d near field (the region Wareing et al. 2013 plot), k-epsilon run, last time."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from load import *  # noqa: F401,F403

OUT = Path(__file__).resolve().parent
t = TIMES[-1]
INK, MUTED = "#1f2328", "#59636e"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "savefig.dpi": 160})

n, ext = 32, 6                                   # uniform block: dx = d/32 over 0..6 d
m = (R < ext) & (Z < ext)
i, j = (R[m] * n).astype(int), (Z[m] * n).astype(int)
xc = (np.arange(ext * n) + 0.5) / n


def grid(v):
    g = np.full((ext * n, ext * n), np.nan)
    g[j, i] = v[m]
    return g


Uz = read_field(CASE / t / "U", len(R))[:, 2]
panels = [(Uz, "Axial velocity  U$_z$ [m/s]", "RdBu_r", np.r_[np.linspace(-50, 0, 5, endpoint=False), np.linspace(0, 450, 19)]),
          (field(t, "T"), "Temperature  T [K]", "coolwarm", np.linspace(170, 290, 25)),
          (field(t, "xsol"), "Solid mass fraction  x$_{sol}$ [-]", "Greens", np.linspace(0, 0.5, 21))]
fig, axs = plt.subplots(1, 3, figsize=(14, 4.9), constrained_layout=True)
for ax, (v, lab, cm, lev) in zip(axs, panels):
    norm = TwoSlopeNorm(0, lev[0], lev[-1]) if lev[0] < 0 else None
    cf = ax.contourf(xc, xc, grid(v), levels=lev, cmap=cm, norm=norm, extend="both")
    ax.set_aspect("equal"); ax.set_xlim(0, ext); ax.set_ylim(0, ext)
    ax.set_title(lab, loc="left", color=INK)
    ax.set_xlabel("r / d"); ax.set_ylabel("z / d")
    fig.colorbar(cf, ax=ax, shrink=0.85)
fig.suptitle(f"Under-expanded CO$_2$ jet (Wareing et al. 2013 conditions), k-ε, t = {float(t)*1e6:.0f} µs",
             color=INK, x=0.01, ha="left")
fig.savefig(OUT / "jet_contours.png")
print("wrote", OUT / "jet_contours.png")
