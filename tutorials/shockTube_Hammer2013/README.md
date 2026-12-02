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

## Comparison with the published curves (Bhuvankar et al. 2023, Fig. 7)

| | Min p at x = 55.5-58 m (MPa) | Shocked gas p (MPa) / T (K) | Contact / shock x (m) | alpha_s peak / plateau |
|---|---|---|---|---|
| Bhuvankar et al. (2023), Fig. 7 | 0.367 (sloped, no plateau) | 0.251 -> 0.239 / 325.8 -> about 309 (sloped) | 62.0 / 72.5 | 0.0096 / none (decays to 0 at 61.7 m) |
| Hammer et al. (2013), digitized | 0.296 | 0.293 / 324.7 | 62.9 / 72.8 | 0.0098 / 0.0055 |
| **Tadmor + Minmod (this case)** | **0.2871** | **0.2884 / 327.7** | **64.2 / 73.7** | **0.0088 / 0.0055** |

The left-going rarefaction, the triple-point plateau (0.518 MPa, 216.6 K) and the dry-ice peak agree with the
published curves. In the shocked region the published solution is sloped ("wedge" shaped): p and T fall from the
contact towards the shock, and the dry-ice fraction decays behind its peak instead of forming a plateau. Hammer et
al. (2013) and this case both have flat plateaus there, and this case agrees more closely with Hammer et al. in that
region.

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

### Equation of state: identical in both codes

| | PARIS | co2-hem-rhoCentralFoam |
|---|---|---|
| Liquid-gas EOS | `fang.f90`: Span-Wagner (1996) + look-up tables of Fang et al. (2018) | Same file (byte-identical) |
| Solid / triple point (HEM) | `CO2solid.f90`, module `pEOS` | Same module (thermodynamics identical; see note) |
| Tables | `Integrated.dat`, `DryIce.dat`, `Sg_speeds.dat`, `pT_E_rho.dat` | Same files (byte-identical) |
| Branch logic | `trip` -> `pFlag3` -> `CO2BLLT_EQUI` / `intP` / `intS` / `trip_props` (`EqOSt`) | Same, in `CO2EOS_cell` (`src/eos/CO2EOS_OpenFOAM.f90`) |
| Negative mu / k | `abs()` applied after the EOS call | `abs()` applied after the EOS call (added Nov 2026) |

Note: in `CO2solid.f90` the solid-gas branch (`intS`) divides the tabulated viscosity and conductivity by 1000 in the
OpenFOAM copy. This affects transport only, not p, T or c.

## How the scheme was chosen

![Scheme and mesh study](shocktube_scheme_study.png)

| Setup (1000 cells unless noted) | Min p at x = 55.5-58 m (MPa) | Shocked gas p (MPa) / T (K) | Contact / shock x (m) | alpha_s peak / plateau |
|---|---|---|---|---|
| Kurganov + van Leer (OpenFOAM default) | **0.129** (spurious dip) | 0.2883 / 329.3 | 64.5 / 74.6 | 0.0061 / 0.0045 |
| Kurganov + 1st order (equivalent to HLL with Davis wave speeds) | 0.2847 | 0.2814 / 324.2 | 65.3 / 73.5 | 0.0094 / 0.0054 |
| Kurganov + 1st order, **4000 cells** | 0.2864 | 0.2869 / 327.0 | 64.3 / 73.8 | 0.0095 / 0.0055 |
| **Tadmor + Minmod (this case)** | **0.2871** | **0.2884 / 327.7** | **64.2 / 73.7** | **0.0088 / 0.0055** |

What this shows:
1. **Van Leer produces a spurious low-pressure, low-temperature dip** (0.13 MPa, 198 K, about 2.5 m wide) just
   downstream of the triple-point plateau. Refining the mesh does not shrink it (0.129 vs 0.128 MPa at 1000 vs 2000
   cells), so it is a numerical artifact. Van Leer reconstructs rho, e and p separately, and is compressive enough
   that the face states stop being consistent with the EOS across its phase-boundary kinks. It also caused T wiggles
   of about ±2 K in the shocked gas and pressure wiggles of about 36 kPa near the contact. Minmod removes all of
   these. Kurganov + Minmod still left about 60 kPa wiggles at the contact; Tadmor + Minmod leaves about 2 kPa.
2. **Tadmor + Minmod at 1000 cells is close to the converged solution.** The 1st-order shocked-gas temperature
   moves from 324.2 K to 326.1 K to 327.0 K at 1000, 2000 and 4000 cells, towards the 2nd-order value, and
   Tadmor + Minmod at 1000 cells overlays the 4000-cell 1st-order solution. At 1000 cells the 1st-order solution is
   still smeared by numerical diffusion.
3. **The shock satisfies the jump conditions.** Solving Rankine-Hugoniot exactly with this EOS from
   (0.1 MPa, 250 K): post-shock 0.2812 MPa gives 325.4 K and post-shock 0.2912 MPa gives 328.8 K. Each setup's
   shocked temperature agrees with its own post-shock pressure (Tadmor + Minmod: 0.2884 MPa, 327.7 K). The
   differences between setups come from how the expansion through the phase transitions is resolved, not from the
   shock.
4. **Time step.** With `maxCo 0.4` (acoustic CFL 0.8), grid-scale noise grows in the very stiff liquid
   (dp/drho = c^2 ≈ 5.5e5 Pa per kg/m3) and the run stops at about 30 ms when the EOS sees p > 50 MPa. Runs at
   `maxCo 0.2` and `0.1` are stable and agree with each other. OpenFOAM's own rhoCentralFoam tutorials use 0.2.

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

## Known issue (does not affect this case)

The forked solver applies the U and e boundary-condition corrections (and the rhoU / rhoE boundary sync) only
inside its viscous branch, while stock `rhoCentralFoam.C` applies them every step (lines 232-233 and 265-268 in
v2312). A purely inviscid run (mu = 0) therefore has unenforced boundary values and diverges. This case is viscous,
so it is not affected.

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
