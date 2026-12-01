// energyDiffusion.H - heat-conduction term of the energy equation, written in
// (rho,e) variables instead of T, for the forked rhoCentralFoam_CO2 solver.
// Modeled on Fang's rhoCentralFoam_CO2.C, with the molecular-conductivity/Cv
// route replaced by the dTdrho/dTde fields from propCalc.H (see the note in
// CO2EOS_OpenFOAM.f90 on why this changes the sign of the rho-gradient term).
//
// Requires: createFields.H, propCalc.H already included, and a `muEff`
// already in scope from the caller's momentum-equation viscous term, defined
// as (mu + turbulence->mut()) - NOT turbulence->muEff(), which would pull
// the placeholder thermo's dummy molecular viscosity instead of our real
// CO2 mu from propCalc.H. i.e. this can only be compiled inside the real
// forked solver (task #8), not the standalone test app used for tasks #3-5.
//
// Derivation: T=T(rho,e), so
//   grad(T) = (dT/de)|_rho * grad(e) + (dT/drho)|_e * grad(rho)
// Both coefficients are already what propCalc.H computed directly via finite
// differencing of co2eos_cell_, so
//   div(lambda*grad(T)) = div(lambda*dTde*grad(e)) + div(lambda*dTdrho*grad(rho))
// with BOTH terms entering with the SAME sign - unlike Fang's beta (built
// from (de/drho)|_T via dedrCO2/Cv), which carries an extra minus sign from
// the triple-product rule and so enters his energy equation with the
// opposite sign on the rho-gradient term.

volScalarField lambda_t("lambda_t", cp*turbulence->mut()/0.85);     // Pr_t = 0.85, same convention as EqOSt's ktt
volScalarField lambda_eff("lambda_eff", lambda_l + lambda_t);

volScalarField alphaEff("alphaEff", lambda_eff*dTde);
volScalarField beta("beta", lambda_eff*dTdrho);

surfaceScalarField betaDotdRho
(
    "betaDotdRho",
    fvc::interpolate(beta)*fvc::snGrad(rho)*mesh.magSf()
);

solve
(
    fvm::ddt(rho, e) - fvc::ddt(rho, e)
  - fvm::laplacian(alphaEff, e)
  - fvc::div(betaDotdRho)
);

rhoE = rho*(e + 0.5*magSqr(U));
