# Shock tube with dry-ice formation

1D verification case for **co2-hem-rhoCentralFoam** (solver executable `co2RhoCentralFoam`): CO2 decompressing from
compressed liquid into gas, crossing the liquid-gas dome, the triple point and the solid-gas (sublimation) region.
It is the shock tube of Hammer et al. (2013), also used in Bhuvankar et al. (2023), Sec. 3.3 / Fig. 7, where it was
solved with the same CO2 equation of state (EOS) in the in-house PARIS code. The plots compare with the published
Fig. 7 curves (extracted from the paper's PDF) and with Hammer et al. (2013).

![Comparison at t = 0.06 s](shocktube_t0.06_comparison.png)

## Problem setup

| | |
|---|---|
| Tube | L = 100 m, closed at both ends (u = 0, zero heat flux), diaphragm at x = 50 m |
| Left state | 3 MPa, 250 K (compressed liquid): rho = 1051.0193 kg/m3 |
| Right state | 0.1 MPa, 250 K (gas): rho = 2.1363 kg/m3 |
| Mesh | 1000 uniform cells (dx = 0.1 m), 1D (`empty` side patches) |
| Physics | Laminar; molecular viscosity and conductivity from the EOS (conduction changes T by < 1e-4 K here) |
| End time | t = 0.06 s |

Initial `rho` and `e` come from the EOS itself: Span-Wagner inverted at (p, T), then round-tripped through
`CO2EOS_cell`, which returns 3.0007 MPa / 250.000 K and 0.09999 MPa / 249.98 K. The solver's `e` field uses the PARIS
energy convention, `e = e_EOS + e_ref` with `e_ref = 506.78e3 J/kg`, so the values in `system/setFieldsDict` are
144731.1 J/kg (left) and 419190.6 J/kg (right). These are the same as `init_CO2` in PARIS (144.73e3 / 419.19e3).

## Running

Build the solver with `./Allwmake` in the repository root first; it also unpacks the EOS tables (see the top-level [README](../../README.md)).

```bash
./Allrun                    # links the EOS tables, then blockMesh, setFields, co2RhoCentralFoam: about 1100 steps, under a minute on 1 core
python3 plot_comparison.py  # regenerates shocktube_t0.06_comparison(_zoom).png
```

## Numerical schemes: PARIS (Bhuvankar et al. 2023) vs co2-hem-rhoCentralFoam

| | PARIS (in-house code of Bhuvankar et al. 2023) | co2-hem-rhoCentralFoam (this case) |
|---|---|---|
| Method | Finite volume, density-based, conservative variables (rho, rho u, rho E) | Same (OpenFOAM `rhoCentralFoam` fork) |
| **Convective flux** | **HLL approximate Riemann solver** (Toro et al. 1994), Davis wave speeds: S_L = min(u_i - c_i, u_i+1 - c_i+1), S_R = max(u_i + c_i, u_i+1 + c_i+1) | **Central scheme of Kurganov & Tadmor (2000)** (`fluxScheme Tadmor`), one symmetric local wave speed a = max\|u +/- c\| |
| Face states (rho, u, e) | None: cell values go straight to the faces. **1st order** in space | **MUSCL-type reconstruction with Minmod TVD limiter**: 2nd order in smooth regions, 1st order at extrema and discontinuities |
| Face pressure | Cell pressure from the EOS (always consistent with cell rho, e) | Reconstructed with Minmod, separately from rho and e |
| Sound speed c | From the EOS, cell values | From the EOS (cell), reconstructed to faces with Minmod |
| Viscous stress | Yes, explicit, 2nd-order central differences | Yes, implicit (Euler), 2nd-order central (`Gauss linear corrected`) |
| Heat conduction | Yes, explicit, k dT/dx with T from the EOS | Yes, implicit, written in (rho, e) form: k dT/dx = k (dT/de de/dx + dT/drho drho/dx) |
| Time integration | Explicit forward Euler, **1st order** | Explicit forward Euler for convection, **1st order** |
| Time step | Fixed acoustic CFL: dt = 0.25 dx / (\|u\| + c) (plus a viscous limit) | `maxCo 0.2`. rhoCentralFoam's Courant number is half the acoustic one at rest, so this is an **acoustic CFL of 0.4** |
| Overall order | 1st order in space and time | 2nd order in space (TVD), 1st order in time |

## Files

| File | Contents |
|---|---|
| `Allrun` | Mesh, initial fields, run |
| `system/`, `constant/`, `0.orig/` | OpenFOAM case; `system/fvSchemes` explains the scheme choice in comments |
| `plot_comparison.py` | Comparison plots against the two references below |
| `bhuvankar2023/fig7{a,b,c}.csv` | Bhuvankar et al. (2023), Fig. 7 'Simulation' curves (P [MPa], T [K], alpha_s), extracted from the vector paths of the published PDF |
| `reference/munk_ST_data.m` | Hammer et al. (2013), digitized p, T, alpha_s |
| `reference/density.m` | Solid density fit rho_s(T) used for alpha_s = x_s rho / rho_s |
| `*.dat` | EOS look-up tables, symlinked from `../../data/` by `Allrun` |


## References

- Bhuvankar, P., et al. (2023). A framework to simulate the blowout of CO2 through wells in geologic carbon storage.
  *International Journal of Greenhouse Gas Control*, 127, 103921. doi:10.1016/j.ijggc.2023.103921
- Bhuvankar, P., Cihan, A. Localized cooling during dense-phase CO2 decompression through millimeter-scale holes.
  Preprint (under revision), SSRN: https://ssrn.com/abstract=7271155
- Hammer, M., Ervik, Å., Munkejord, S. T. (2013). Method using a density-energy state function with a reference
  equation of state for fluid-dynamics simulation of vapor-liquid-solid carbon dioxide. *Ind. Eng. Chem. Res.*, 52,
  9965-9978.
- Fang, Y., De Lorenzo, M., Lafon, P., Poncet, S., Bartosiewicz, Y. (2018). An accurate and efficient look-up table
  equation of state for two-phase compressible flow simulations of carbon dioxide. *Ind. Eng. Chem. Res.*, 57,
  7676-7691. doi:10.1021/acs.iecr.8b00507
- Span, R., Wagner, W. (1996). A new equation of state for carbon dioxide covering the fluid region from the
  triple-point temperature to 1100 K at pressures up to 800 MPa. *J. Phys. Chem. Ref. Data*, 25, 1509-1596.
- Kurganov, A., Tadmor, E. (2000). New high-resolution central schemes for nonlinear conservation laws and
  convection-diffusion equations. *J. Comput. Phys.*, 160, 241-282.
- Toro, E. F., Spruce, M., Speares, W. (1994). Restoration of the contact surface in the HLL-Riemann solver.
  *Shock Waves*, 4, 25-34.
