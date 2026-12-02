# co2-hem-rhoCentralFoam

A density-based compressible solver for CO2 flows with phase change down to the solid (dry-ice) region, built on
OpenFOAM v2312. `co2RhoCentralFoam` is a fork of OpenFOAM's `rhoCentralFoam` in which the ideal-gas thermophysics are
replaced by a homogeneous equilibrium model (HEM) equation of state for CO2 that covers liquid, gas, the liquid-gas
dome, the triple point and the solid-gas (sublimation) region.

| Shock tube with dry-ice formation | Under-expanded CO2 jet |
|---|---|
| ![](tutorials/shockTube_Hammer2013/shocktube_t0.06_comparison.png) | ![](tutorials/underexpandedJet_Wareing2013/postproc/jet_contours.png) |

## What is in this repository

| Path | Contents |
|---|---|
| `src/eos/fang.f90` | Two-phase (liquid-gas) CO2 EOS: Span-Wagner (1996) evaluated through the look-up tables of Fang et al. (2018). Modified from [yufang67/CO2-look-up-table](https://github.com/yufang67/CO2-look-up-table) (Apache-2.0, see `src/eos/LICENSE-APACHE`) |
| `src/eos/CO2solid.f90` | Solid-gas and triple-point (dry-ice) HEM extension, table-based (module `pEOS`) |
| `src/eos/CO2EOS_OpenFOAM.f90` | Single-cell interface: (e, rho) -> (p, T, c, mu, k, cp, solid fraction, vapour quality), plus dT/drho and dT/de for heat conduction in (rho, e) form |
| `solver/` | `co2RhoCentralFoam` (fork of `rhoCentralFoam`) and the headers that call the Fortran EOS |
| `data/` | EOS look-up tables (the two large ones compressed in `eos-tables.tar.gz`, unpacked by `Allwmake`) |
| `tutorials/shockTube_Hammer2013/` | 1D shock tube with dry-ice formation, compared with Bhuvankar et al. (2023) and Hammer et al. (2013) |
| `tutorials/underexpandedJet_Wareing2013/` | 2D axisymmetric under-expanded jet, compared with Wareing et al. (2013) |

### How the EOS is coupled

The solver transports rho, rho U and rho E like `rhoCentralFoam`. After each step, `propCalc.H` calls the Fortran EOS
cell by cell with (e, rho) and overwrites p, T, the sound speed c, the viscosity mu and the conductivity k in cells
and on boundaries. Heat conduction is written in the solver's own variables,
`div(k grad T) = div(k dT/de grad e) + div(k dT/drho grad rho)`, with the derivatives from the EOS.
The approach of calling a Fortran EOS from `rhoCentralFoam` follows
[yufang67/rhoCentralFoam-CO2](https://github.com/yufang67/rhoCentralFoam-CO2); no code was taken from it.

## Requirements

- OpenFOAM v2312 (ESI/OpenCFD), sourced in the shell
- gfortran, LAPACK and BLAS (e.g. `sudo apt install gfortran liblapack-dev libblas-dev`)
- Python 3 with NumPy and Matplotlib for the plotting scripts

## Build

```bash
./Allwmake
```

This unpacks the large EOS tables into `data/`, builds `solver/lib/libco2eos.a` from `src/eos/`, and then builds
`co2RhoCentralFoam` into `$FOAM_USER_APPBIN`. If LAPACK/BLAS are not installed system-wide (common on clusters), edit the last line of
`solver/co2RhoCentralFoam/Make/options`, e.g. `-L/path/to/lapack -llapack -lrefblas`.

## EOS tables

The EOS reads five look-up tables from the case directory. They all live in `data/`, and each tutorial's `Allrun`
links them into the case. `Sg_speeds.dat`, `pT_E_rho.dat` and `out_state.dat` are stored as they are. The two large
tables, `Integrated.dat` (104 MB) and `DryIce.dat` (39 MB), are stored compressed as `data/eos-tables.tar.gz`
(28 MB), because GitHub limits single files to 100 MB. `Allwmake` unpacks them into `data/` automatically, so a
fresh clone needs no extra step. To unpack them by hand:

```bash
tar -xzf data/eos-tables.tar.gz -C data
```

## Running the tutorials

```bash
cd tutorials/shockTube_Hammer2013 && ./Allrun                 # about a minute, serial
cd tutorials/underexpandedJet_Wareing2013 && ./Allrun 16       # hours, 16 MPI ranks
```

Each tutorial README describes the setup, the results and their limitations.

## Limitations

- Single component: pure CO2 only (no air or impurities).
- Homogeneous equilibrium: the phases share one velocity and temperature, and phase change is instantaneous.
- The solid-gas table `DryIce.dat` has a lower pressure limit. Below it, the lookup clamps p and T at the table edge
  (see the jet tutorial README).
- Inviscid runs (mu = 0) diverge: the solver applies the U and e boundary corrections only in its viscous branch.
- On wedge (axisymmetric) meshes the time step is limited by the wedge faces of the cells on the axis, about 3x
  smaller than the flow requires.

## Citing

If you use this code, please cite the papers below; see also `CITATION.cff`. The EOS (`src/eos/`), the governing
equations and the physics are the same as in these papers, which used the in-house PARIS code. The 2026 preprint
also describes further validation cases that can be set up with this solver.

- Bhuvankar, P., Cihan, A., Birkholzer, J. (2023). A framework to simulate the blowout of CO2 through wells in
  geologic carbon storage. *International Journal of Greenhouse Gas Control*, 127, 103921.
  doi:10.1016/j.ijggc.2023.103921
- Bhuvankar, P., Cihan, A. Localized cooling during dense-phase CO2 decompression through millimeter-scale holes.
  Preprint (under revision), SSRN: https://ssrn.com/abstract=7271155
- Fang, Y., De Lorenzo, M., Lafon, P., Poncet, S., Bartosiewicz, Y. (2018). An accurate and efficient look-up table
  equation of state for two-phase compressible flow simulations of carbon dioxide. *Ind. Eng. Chem. Res.*, 57,
  7676-7691. doi:10.1021/acs.iecr.8b00507

## Credits

- Yu Fang and Marco De Lorenzo for the two-phase CO2 look-up-table EOS (`src/eos/fang.f90`, Apache-2.0).
- OpenCFD Ltd (ESI Group) for OpenFOAM and `rhoCentralFoam` (GPL v3).
- [yufang67/rhoCentralFoam-CO2](https://github.com/yufang67/rhoCentralFoam-CO2) as the precedent for coupling a
  Fortran EOS to `rhoCentralFoam`.

## License

GNU General Public License v3.0 (see `LICENSE`), as required for a derivative of OpenFOAM. `src/eos/fang.f90` is
derived from Apache-2.0 code and keeps that notice (`src/eos/LICENSE-APACHE`).
