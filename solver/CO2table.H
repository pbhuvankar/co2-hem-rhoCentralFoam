// extern "C" bindings to src/eos/CO2EOS_OpenFOAM.f90 (CO2 dry-ice/gas-mixture EOS).
//
// Symbol names confirmed with `nm` against gfortran 13.3.0 - co2eos_cell_ and
// co2eos_derivs_ are bare (non-module) Fortran subroutines, so they mangle as
// lowercase + trailing underscore. init_pEOS (module pEOS) and MAKE_GRID
// (module Grid, in fang.f90) are module procedures, so they mangle as
// __modname_MOD_procname instead - do not assume one convention covers both;
// re-check with `nm` if these wrapper sources are ever changed.
//
// All arguments are passed by reference (gfortran default for non-BIND(C)
// subroutines), matching plain doubles/ints passed by address from C++.

extern "C"
{
    // one-time setup, call once before the time loop (mirrors init_CO2 in paris.f90)
    void __grid_MOD_make_grid();
    void __peos_MOD_init_peos();

    // per-cell EOS evaluation: (E,rho) -> (p,T,c,mu,kt,cp,xsol,x,F)
    // F: 0 = CO2BLLT_EQUI/intP/intS branch, 1 = exact triple-point mixture (trip_props)
    // xsol: solid mass fraction, x: vapor quality (only meaningful where xsol<1)
    void co2eos_cell_
    (
        double* Ein,     double* rhoin,
        double* pout,    double* Tout,    double* cout,
        double* muout,   double* ktout,   double* cpout,
        double* xsolout, double* xqout,   double* Fout
    );

    // dT/drho|_e and dT/de|_rho via central finite differencing of co2eos_cell_.
    // See sign-convention note in CO2EOS_OpenFOAM.f90 before wiring these into
    // the energy-diffusion term: both must enter with the SAME sign, unlike
    // Fang's alphaEff/beta pair (his beta is built from (de/drho)|_T, not
    // (dT/drho)|_e directly, so it carries the opposite sign by construction).
    void co2eos_derivs_
    (
        double* Ein,    double* rhoin,
        double* dTdrho, double* dTde
    );
}
