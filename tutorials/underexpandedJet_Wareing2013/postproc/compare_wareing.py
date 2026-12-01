"""Axis T, |U|, log10(p): k-epsilon run vs Wareing et al. (2013) composite EOS (Figs. 8d, 9d, 10d, solid)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from load import *  # noqa: F401,F403
INK, GRID = "#1f2328", "#d0d7de"

OUT = Path(__file__).resolve().parent
REFDIR = OUT / "wareing2013"
t = TIMES[-1]
za = Z[AXIS]
ours = {"T": field(t, "T")[AXIS], "U": field(t, "U")[AXIS], "p": np.log10(field(t, "p")[AXIS])}
OURS, PAPER = "#1f5fbf", "#c4581a"


def thin(z, v, n=45):
    """Pick ~n digitized points evenly spaced along the curve (arc length in axis-normalised
    units), so the steep parts such as the Mach disk keep markers too."""
    zs = (z - z.min()) / np.ptp(z)
    vs = (v - v.min()) / np.ptp(v)
    s = np.r_[0, np.cumsum(np.hypot(np.diff(zs), np.diff(vs)))]
    idx = np.unique(np.searchsorted(s, np.linspace(0, s[-1], n)).clip(0, len(z) - 1))
    return z[idx], v[idx]


panels = [("T", "fig8d_solid", "T [K]", "Temperature (cf. Fig. 8d)"),
          ("U", "fig9d_solid", "|U| [m/s]", "Velocity magnitude (cf. Fig. 9d)"),
          ("p", "fig10d_solid", "log$_{10}$ p [Pa]", "Pressure (cf. Fig. 10d)")]
fig, axs = plt.subplots(3, 1, figsize=(8, 10), sharex=True, constrained_layout=True)
for ax, (k, ref, ylab, title) in zip(axs, panels):
    zr, vr = np.loadtxt(REFDIR / f"{ref}.csv", delimiter=",", unpack=True)
    ax.plot(za, ours[k], color=OURS, lw=2,
            label=f"This work, OpenFOAM + HEM EOS, k-ε, t = {float(t)*1e6:.0f} µs")
    ax.plot(*thin(zr, vr), "o", ls="none", ms=5, mfc="none", mew=1.3, color=PAPER,
            label="Wareing et al. 2013, composite EOS (digitized)")
    ax.set_ylabel(ylab); ax.set_title(title, loc="left", color=INK, fontsize=10)
    ax.grid(color=GRID, lw=0.6); ax.set_xlim(0, 6)
axs[0].legend(loc="upper right", frameon=False, fontsize=8)
axs[-1].set_xlabel("z / d  (on axis)")
fig.suptitle("Axis profiles: this work (k-ε) vs Wareing et al. (2013)", color=INK, x=0.01, ha="left")
fig.savefig(OUT / "jet_vs_wareing.png", dpi=160)

# Mach disk position in the digitized curves: the largest drop in |U|
zr, vr = np.loadtxt(REFDIR / "fig9d_solid.csv", delimiter=",", unpack=True)
i = np.argmax(-np.diff(vr))
print(f"Wareing Mach disk from Fig 9d: z = {zr[i]:.2f}-{zr[i+1]:.2f} d; pre-shock |U| max {vr.max():.0f} m/s")
zr, vr = np.loadtxt(REFDIR / "fig8d_solid.csv", delimiter=",", unpack=True)
pre = zr < 4.4
print(f"Wareing Tmin pre-shock {vr[pre].min():.1f} K, post-shock T (z 5-6) {vr[zr > 5].mean():.1f} K")
zr, vr = np.loadtxt(REFDIR / "fig10d_solid.csv", delimiter=",", unpack=True)
print(f"Wareing pmin pre-shock {10**vr[zr < 4.6].min():.0f} Pa")
