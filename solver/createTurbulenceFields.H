// createTurbulenceFields.H - placeholder psiThermo + phi + turbulence model.
//
// compressible::turbulenceModel::New(rho,U,phi,thermo) requires a fluidThermo
// reference purely for compile-time typing; OUR rho/U/phi fields (declared in
// createFields.H) are passed in separately and are what the turbulence
// model's own transport equations actually discretize against. The
// `thermo` object below uses a stock placeholder (perfectGas/hConst/const) -
// its computed values are NEVER read anywhere in this solver. correct() on
// it is never called either; propCalc.H is the only thing that sets the real
// p,T,c,mu,lambda_l,cp,xsol,x,dTdrho,dTde fields, every iteration, from the
// real CO2 EOS. See constant/thermophysicalProperties in the case directory.

autoPtr<psiThermo> pThermo(psiThermo::New(mesh));
psiThermo& thermo = pThermo();

surfaceScalarField phi("phi", fvc::flux(rhoU));

Info<< "Creating turbulence model\n" << endl;
autoPtr<compressible::turbulenceModel> turbulence
(
    compressible::turbulenceModel::New(rho, U, phi, thermo)
);
