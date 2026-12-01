// createFields.H - conserved/primary fields plus the CO2 EOS property fields
// filled by propCalc.H, and the one-time EOS table/grid setup (mirrors
// init_CO2 in paris.f90: MAKE_GRID() + init_pEOS() before anything else runs).
//
// Requires #include "CO2table.H" in the parent solver .C file before this.
//
// e_ref must equal Eref in paris.f90's init_CO2 (506.78e3 J/kg) - the e field
// read in below is assumed to already be in the same absolute specific-
// internal-energy convention PARIS uses, so that "e - e_ref" recovers exactly
// the Eg(i,j,k) convention EqOSt/EqOStE operate on. If the case's IC/BC
// convention for e changes (task #10), revisit this constant together with it.

dimensionedScalar e_ref("e_ref", dimEnergy/dimMass, 506.78e3);

Info<< "Initialising CO2 EOS (pEOS/fang.f90 tables)\n" << endl;
__grid_MOD_make_grid();
__peos_MOD_init_peos();

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

Info<< "Reading field rho\n" << endl;
volScalarField rho
(
    IOobject("rho", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

Info<< "Reading field e\n" << endl;
volScalarField e
(
    IOobject("e", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

volVectorField rhoU
(
    IOobject("rhoU", runTime.timeName(), mesh, IOobject::READ_IF_PRESENT, IOobject::NO_WRITE),
    rho*U
);

volScalarField rhoE
(
    IOobject("rhoE", runTime.timeName(), mesh, IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE),
    rho*(e + 0.5*magSqr(U))
);

// --- CO2 EOS-derived property fields, filled every outer iteration by propCalc.H ---

// non-zero defaults matter here: psiThermo's basicThermo base class does
// lookupOrConstruct(mesh,"p",...)/("T",...), which ADOPTS these exact field
// objects (see createTurbulenceFields.H) rather than making its own. T=0
// would make its internal psi=1/(R*T) divide by zero before propCalc.H ever
// gets a chance to overwrite these with real values.
volScalarField p
(
    IOobject("p", runTime.timeName(), mesh, IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE),
    mesh, dimensionedScalar("p", dimPressure, 1e5)
);

volScalarField T
(
    IOobject("T", runTime.timeName(), mesh, IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE),
    mesh, dimensionedScalar("T", dimTemperature, 300.0)
);

volScalarField c
(
    IOobject("c", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimVelocity
);

volScalarField mu
(
    IOobject("mu", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimDynamicViscosity
);

volScalarField lambda_l
(
    IOobject("lambda_l", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimensionSet(1, 1, -3, -1, 0, 0, 0)   // W/(m.K)
);

volScalarField cp
(
    IOobject("cp", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimensionSet(0, 2, -2, -1, 0, 0, 0)   // J/(kg.K)
);

volScalarField xsol
(
    IOobject("xsol", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimless
);

volScalarField x
(
    IOobject("x", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimless
);

volScalarField dTdrho
(
    IOobject("dTdrho", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimensionSet(-1, 3, 0, 1, 0, 0, 0)     // K/(kg/m^3) = K.m^3/kg
);

volScalarField dTde
(
    IOobject("dTde", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimensionSet(0, -2, 2, 1, 0, 0, 0)    // K/(J/kg)
);

// only meaningful on solid wall patches (throatWall, plateUpstream,
// plateDownstream) - filled by yPlusCalc.H every iteration. Internal field
// stays zero, matching the convention stock OpenFOAM's own yPlus function
// object uses.
volScalarField yPlus
(
    IOobject("yPlus", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh, dimensionedScalar("yPlus", dimless, 0.0)
);
