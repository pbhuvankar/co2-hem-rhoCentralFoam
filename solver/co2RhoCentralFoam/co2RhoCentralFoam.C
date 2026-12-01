/*---------------------------------------------------------------------------*\
Application
    co2RhoCentralFoam

Description
    Density-based compressible flow solver based on central-upwind schemes
    of Kurganov and Tadmor (forked from stock rhoCentralFoam), with the
    thermophysical closure replaced entirely by a direct (rho,e) -> (p,T,c,
    mu,lambda,cp,xsol,x) call into the CO2 dry-ice/gas-mixture EOS
    (src/eos/fang.f90 + CO2solid.f90, via CO2EOS_OpenFOAM.f90), following
    the precedent in github.com/yufang67/rhoCentralFoam-CO2. No psiThermo
    correct()/p=rho/psi step anywhere - p,T,c,mu,lambda_l,cp,xsol,x,dTdrho,
    dTde come only from propCalc.H, every outer iteration, directly from the
    real conserved (rho,e) state.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "CO2table.H"
#include "psiThermo.H"
#include "turbulentFluidThermoModel.H"
#include "directionInterpolate.H"
#include "fvcSmooth.H"
#include "wallFvPatch.H"

int main(int argc, char *argv[])
{
    #include "postProcess.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    #include "createFields.H"
    #include "createTurbulenceFields.H"

    // populate p,T,c,mu,lambda_l,cp,xsol,x,dTdrho,dTde once before the
    // inviscid check and before the first writeable time, so they hold real
    // values rather than createFields.H's NO_READ zero default
    #include "propCalc.H"

    #include "createFieldRefs.H"

    turbulence->validate();

    #include "readFluxScheme.H"
    #include "createTimeControls.H"

    surfaceScalarField pos
    (
        IOobject("pos", runTime.timeName(), mesh),
        mesh, dimensionedScalar("pos", dimless, 1.0)
    );
    surfaceScalarField neg
    (
        IOobject("neg", runTime.timeName(), mesh),
        mesh, dimensionedScalar("neg", dimless, -1.0)
    );

    dimensionedScalar v_zero("v_zero", dimVolume/dimTime, 0.0);

    scalar CoNum = 0.0;
    scalar meanCoNum = 0.0;

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "propCalc.H"

        // --- Directed interpolation of primitive fields onto faces

        surfaceScalarField rho_pos(interpolate(rho, pos, rho.name()));
        surfaceScalarField rho_neg(interpolate(rho, neg, rho.name()));

        surfaceScalarField e_pos(interpolate(e, pos, e.name()));
        surfaceScalarField e_neg(interpolate(e, neg, e.name()));

        surfaceVectorField U_pos(interpolate(U, pos, U.name()));
        surfaceVectorField U_neg(interpolate(U, neg, U.name()));

        surfaceVectorField rhoU_pos(interpolate(rhoU, pos, U.name()));
        surfaceVectorField rhoU_neg(interpolate(rhoU, neg, U.name()));

        surfaceScalarField p_pos(interpolate(p, pos, p.name()));
        surfaceScalarField p_neg(interpolate(p, neg, p.name()));

        surfaceScalarField cSf_pos
        (
            "cSf_pos",
            interpolate(c, pos, rho.name())*mesh.magSf()
        );
        surfaceScalarField cSf_neg
        (
            "cSf_neg",
            interpolate(c, neg, rho.name())*mesh.magSf()
        );

        surfaceScalarField phiv_pos("phiv_pos", U_pos & mesh.Sf());
        // extracted out the orientation so becomes unoriented (matches stock
        // rhoCentralFoam.C - needed since this gets added to cSf_pos below,
        // which is unoriented)
        phiv_pos.setOriented(false);
        surfaceScalarField phiv_neg("phiv_neg", U_neg & mesh.Sf());
        phiv_neg.setOriented(false);

        surfaceScalarField ap
        (
            "ap",
            max(max(phiv_pos + cSf_pos, phiv_neg + cSf_neg), v_zero)
        );
        surfaceScalarField am
        (
            "am",
            min(min(phiv_pos - cSf_pos, phiv_neg - cSf_neg), v_zero)
        );

        surfaceScalarField a_pos("a_pos", ap/(ap - am));

        surfaceScalarField amaxSf("amaxSf", max(mag(am), mag(ap)));
        surfaceScalarField aSf("aSf", am*a_pos);

        if (fluxScheme == "Tadmor")
        {
            aSf = -0.5*amaxSf;
            a_pos = 0.5;
        }

        surfaceScalarField a_neg("a_neg", 1.0 - a_pos);

        phiv_pos *= a_pos;
        phiv_neg *= a_neg;

        surfaceScalarField aphiv_pos("aphiv_pos", phiv_pos - aSf);
        surfaceScalarField aphiv_neg("aphiv_neg", phiv_neg + aSf);

        // Reuse amaxSf for the maximum positive and negative fluxes
        // estimated by the central scheme
        amaxSf = max(mag(aphiv_pos), mag(aphiv_neg));

        #include "centralCourantNo.H"
        #include "readTimeControls.H"
        #include "setDeltaT.H"

        runTime++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        phi = aphiv_pos*rho_pos + aphiv_neg*rho_neg;

        surfaceVectorField phiU(aphiv_pos*rhoU_pos + aphiv_neg*rhoU_neg);
        // reassembled orientation from the pos and neg parts so becomes
        // oriented again (matches stock rhoCentralFoam.C)
        phiU.setOriented(true);

        surfaceVectorField phiUp(phiU + (a_pos*p_pos + a_neg*p_neg)*mesh.Sf());

        surfaceScalarField phiEp
        (
            "phiEp",
            aphiv_pos*(rho_pos*(e_pos + 0.5*magSqr(U_pos)) + p_pos)
          + aphiv_neg*(rho_neg*(e_neg + 0.5*magSqr(U_neg)) + p_neg)
          + aSf*p_pos - aSf*p_neg
        );

        // molecular CO2 viscosity (mu, from propCalc.H) + eddy viscosity -
        // deliberately NOT turbulence->muEff(), which would use the
        // placeholder thermo's dummy mu instead of the real CO2 value
        volScalarField muEff("muEff", mu + turbulence->mut());
        volTensorField tauMC("tauMC", muEff*dev2(Foam::T(fvc::grad(U))));

        // --- Solve density (rho)
        solve(fvm::ddt(rho) + fvc::div(phi));

        // --- Solve momentum (rhoU)
        solve(fvm::ddt(rhoU) + fvc::div(phiUp));

        U = rhoU/rho;

        if (!inviscid)
        {
            U.correctBoundaryConditions();
            solve
            (
                fvm::ddt(rho, U) - fvc::ddt(rho, U)
              - fvm::laplacian(muEff, U)
              - fvc::div(tauMC)
            );
            rhoU = rho*U;
        }

        // --- Solve energy (rhoE)
        surfaceScalarField sigmaDotU
        (
            "sigmaDotU",
            (
                fvc::interpolate(muEff)*mesh.magSf()*fvc::snGrad(U)
              + fvc::dotInterpolate(mesh.Sf(), tauMC)
            )
          & (a_pos*U_pos + a_neg*U_neg)
        );

        solve
        (
            fvm::ddt(rhoE)
          + fvc::div(phiEp)
          - fvc::div(sigmaDotU)
        );

        e = rhoE/rho - 0.5*magSqr(U);

        if (!inviscid)
        {
            e.correctBoundaryConditions();
            #include "energyDiffusion.H"
        }

        turbulence->correct();

        #include "yPlusCalc.H"

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
