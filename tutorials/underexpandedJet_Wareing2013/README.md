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
