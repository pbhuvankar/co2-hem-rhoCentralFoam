# Under-expanded CO2 jet with dry-ice formation

2D axisymmetric case for **co2-hem-rhoCentralFoam** (solver executable `co2RhoCentralFoam`): a high-pressure liquid
CO2 release that flashes at the nozzle, expands through the triple point into the solid-gas region and ends in a
Mach disk. The conditions are those of Wareing, Woolley, Fairweather & Falle (2013), who solved the same problem with
a composite CO2 equation of state, and their axis profiles are used for comparison.

![Near field at t = 300 us](postproc/jet_contours.png)

## Problem setup

| | |
|---|---|
| Reservoir | 10 MPa, 283 K (Wareing et al. 2013) |
| Nozzle exit (inlet patch, z = 0, r < 0.5 d) | Their Table 2: 2.79 MPa, saturated, 82.43 % liquid by mass. rho = 314.88 kg/m3, e = 216455.6 J/kg, U = (0 0 71.62) m/s, all fixed every step |
| Ambient | Pure CO2 gas, 0.1 MPa / 290 K: rho = 1.835234 kg/m3, e = 444463.1 J/kg |
| Geometry | 2D axisymmetric wedge (half-angle 2.5 deg, axis = z), domain 20 d x 20 d, nozzle diameter d = 1 mm |
| Mesh | `system/genBlockMeshDict.py N`: uniform d/N over 0-6 d, geometrically stretched to 20 d. N = 32 (default, as in the paper's finest AMR level): 63,504 cells |
| Boundaries | plate (z = 0, r > 0.5 d): no-slip wall, wall functions. farfield (r = 20 d) and outlet (z = 20 d): zeroGradient U; `inletOutlet` on rho, e, k, epsilon, so only ambient CO2 can flow back in. p and T are `calculated`: the solver sets them from the EOS |
| Turbulence | Standard k-epsilon (RAS `kEpsilon`). Inlet: 1 % intensity, mixing length 0.07 d (k = 0.769 m2/s2, epsilon = 1.58e3 m2/s3). Ambient k = 1e-6, epsilon = 1e-3 |
| Schemes | As in the [shock tube](../shockTube_Hammer2013/README.md): Tadmor flux, Minmod limiter, `maxCo 0.2` |
| End time | t = 300 us, written every 10 us |

The solver's `e` uses the PARIS energy convention, `e = e_EOS + 506.78e3 J/kg` (see the shock-tube README). The inlet
state round-trips through `CO2EOS_cell` to p = 2.7900 MPa, T = 264.99 K, c = 123.3 m/s.

## Running

Build the solver with `./Allwmake` in the repository root first; it also unpacks the EOS tables (see the top-level [README](../../README.md)).

```bash
./Allrun            # 16 MPI ranks, N = 32: about 4-6 h on 16 cluster cores
./Allrun 1 16       # serial, coarse mesh (N = 16): a quick check, but still many hours
cd postproc
python3 plot_contours.py    # -> jet_contours.png
python3 compare_wareing.py  # -> jet_vs_wareing.png, and prints the paper's key values
```

`Allrun [nProcs] [N]` generates the mesh, runs the solver, reconstructs, and writes cell centres for the Python
scripts (`postProcess -func writeCellCentres -latestTime`). `system/decomposeParDict` is set up for 16 ranks
(`simple (4 1 4)`, exactly 3969 cells per rank). For any other count, `Allrun` switches it to `scotch`. On a cluster,
call `Allrun` from your batch script after sourcing OpenFOAM. `startFrom latestTime` lets a job that hits its time
limit continue from the last written time: in that case run the solver step again instead of `Allrun`, which starts
from scratch.

The time step is about 1.9e-9 s on the N = 32 mesh (about 155,000 steps). It is set by the wedge faces of the cells
on the axis, not by the flow (see "Known issues").

## Results: axis profiles vs Wareing et al. (2013)

![Axis profiles vs Wareing et al. 2013](postproc/jet_vs_wareing.png)

Wareing et al.'s curves (open circles) are digitized from the solid lines (composite EOS) of their Figs. 8d, 9d and
10d and stored in `postproc/wareing2013/*.csv`.

| Quantity on the axis | This case (k-epsilon, t = 300 us) | Wareing et al. (2013) |
|---|---|---|
| Mach disk position | 4.31 +/- 0.05 d | about 4.49 d |
| Pre-shock velocity | 437 m/s | 453 m/s |
| Pre-shock temperature | 173.4 K (EOS table limit, see below) | 168.7 K |
| Post-shock temperature | 194.9 K | 193.8 K (sublimation temperature at 1 bar: 194.7 K) |
| Triple-point plateau (0.518 MPa, 216.6 K) | z = 0.83-1.02 d | T plateau to about 1.25 d |
| Post-shock velocity (z = 5-6 d) | about 75 m/s | 40-55 m/s |

Up to z = 3.6 d the profiles agree closely, through the flash, the triple-point plateau and the expansion into the
solid-gas region. The post-shock state of the solid-gas mixture is at the sublimation temperature in both. The
near field (0-6 d) is steady from about 40 us.

## Differences from Wareing et al. (2013)

- **Ambient gas:** pure CO2 at 0.1 MPa / 290 K instead of air. The solver is single-component. Wareing et al. report
  that the near field is pure CO2 and mixing is confined to a thin outer layer. The ambient density is 1.83 vs
  1.2 kg/m3.
- **Physical nozzle size and viscosity:** the paper is nondimensional; here d = 1 mm and the flow is viscous, because
  the solver needs mu > 0 (see "Known issues").
- **Inlet Mach number:** with this EOS the sound speed at the inlet state is 123.3 m/s, so the inlet Mach number is
  0.58. The paper gives 1.18, which implies c of about 61 m/s; we believe the paper's value is a misprint. As in the
  paper, all inlet variables are fixed, which over-specifies a subsonic inlet by one characteristic.
- **Saturation temperature at 2.79 MPa:** 264.99 K here vs 265.51 K in the paper (different saturation curves).
- **Turbulence model:** standard k-epsilon; Wareing et al. use a compressibility-corrected k-epsilon.
- **Mesh and scheme:** a fixed mesh with d/32 over 0-6 d, which matches their finest AMR level in the compared
  region but is coarser beyond 6 d. Their scheme is a 2nd-order Godunov method with an HLL Riemann solver, so equal
  cell size does not mean equal effective resolution.

## Caveats

- **Pre-shock state is limited by the dry-ice table.** From z = 3.64 to 4.33 d on the axis, just upstream of the Mach
  disk, p, T and U stay at 14.3 kPa / 173.44 K while the density keeps falling. Here the expanding solid-gas state
  leaves the low-density edge of `DryIce.dat`, and the table lookup (`intS` in `src/eos/CO2solid.f90`) clamps its
  coordinates to the table edge, which holds p and T at the corner value. About 3,400 cells are affected. This is a
  table-range limitation, not physics: Wareing et al. reach 168.7 K. It probably also places the Mach disk slightly
  upstream. The fix is to extend `DryIce.dat` to lower pressures or to extrapolate in `intS`.
- **Only the near field is converged.** At t = 300 us the jet has passed through the domain about once: the front
  reaches z = 20 d at about 245 us, and the starting vortex ring is still inside the domain. The region beyond about
  6 d is still developing. The jet edge shows Kelvin-Helmholtz roll-up from z of about 4 d, which in 2D axisymmetry
  stays as coherent rings instead of breaking up as in 3D. The post-shock velocity difference above may come from
  this, or from the air ambient in the paper. A longer, time-averaged run would be needed to compare with a steady
  RANS solution there.
- **The turbulence model has little effect here.** A laminar run on the same mesh gives nearly the same axis
  profiles (Mach disk 4.32 d). In the shear layer the eddy viscosity (median about 7e-4 m2/s) is smaller than the
  scheme's numerical dissipation (at most about 5e-3 m2/s), so the numerics, not the model, set the shear-layer
  diffusion at this resolution.
- **Outflow boundaries are not non-reflective.** Pressure maps show the start-up pulse leaving through the farfield
  and outlet between 60 and 110 us with no visible reflected front.

## Known issues

- **Small time step.** `centralCourantNo.H` sums c|Sf| over all faces, including the two wedge faces. On cells next
  to the axis the cell volume scales with r, so these faces set dt (about 3x smaller than the flow needs). Excluding
  `wedge` and `empty` patches from the sum would fix this.
- **Inviscid runs diverge.** As noted in the shock-tube README, the solver applies the U and e boundary corrections
  only in its viscous branch.

## Files

| File | Contents |
|---|---|
| `Allrun` | Mesh, decomposition, run, reconstruction, cell centres |
| `0.orig/`, `constant/`, `system/` | OpenFOAM case. `system/blockMeshDict` is pre-generated for N = 32 |
| `system/genBlockMeshDict.py` | Mesh generator: `python3 system/genBlockMeshDict.py N` |
| `foamio.py` | Minimal reader for ASCII OpenFOAM fields |
| `postproc/load.py` | Loads the mesh and fields; shared by the plotting scripts |
| `postproc/plot_contours.py` | Near-field contours of U_z, T and solid mass fraction |
| `postproc/compare_wareing.py` | Axis profiles vs Wareing et al. (2013) |
| `postproc/wareing2013/*.csv` | Digitized axis curves from Wareing et al. (2013), Figs. 8d (T), 9d (\|U\|), 10d (p) |
| `postproc/*.png` | The two figures above, from the run described here |

## References

- Wareing, C. J., Woolley, R. M., Fairweather, M., Falle, S. A. E. G. (2013). A composite equation of state for the
  modeling of sonic carbon dioxide jets in carbon capture and storage scenarios. *AIChE J.*, 59, 3928-3942.
  doi:10.1002/aic.14102
- Fang, Y., De Lorenzo, M., Lafon, P., Poncet, S., Bartosiewicz, Y. (2018). An accurate and efficient look-up table
  equation of state for two-phase compressible flow simulations of carbon dioxide. *Ind. Eng. Chem. Res.*, 57,
  7676-7691. doi:10.1021/acs.iecr.8b00507
- Bhuvankar, P., et al. (2023). A framework to simulate the blowout of CO2 through wells in geologic carbon storage.
  *International Journal of Greenhouse Gas Control*, 127, 103921. doi:10.1016/j.ijggc.2023.103921
