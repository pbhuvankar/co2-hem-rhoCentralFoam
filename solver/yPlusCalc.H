// yPlusCalc.H - y+ on solid wall patches (throatWall, plateUpstream,
// plateDownstream), using OUR real CO2 mu/rho (from propCalc.H) rather than
// turbulence->nu()/turbulence->mu(), which would silently use the
// placeholder thermo's dummy constant viscosity instead of the real EOS
// value - same underlying gotcha as muEff in co2RhoCentralFoam.C/
// energyDiffusion.H. Verified by reading nutkWallFunction::yPlus() and
// CompressibleTurbulenceModel::nu(patchi) directly: the latter computes
// transport_.mu(patchi)/rho_, where transport_ is the placeholder thermo -
// so the stock yPlus function object would be wrong here, not just
// differently-named.
//
// Formula matches nutkWallFunction::yPlus() (inertial-sublayer branch only,
// no viscous-sublayer blend - fine for a diagnostic output field):
//   yPlus = Cmu^0.25 * y * sqrt(k_wallAdjacentCell) / nu_wall

const scalar Cmu25 = pow025(0.09); // Cmu, matches kEpsilon defaults (see RAS log at startup)
const tmp<volScalarField> tk = turbulence->k();
const volScalarField& k = tk();

forAll(mesh.boundary(), patchID)
{
    if (isA<wallFvPatch>(mesh.boundary()[patchID]))
    {
        const scalarField& yWall = turbulence->y()[patchID];
        const scalarField kwc(k.boundaryField()[patchID].patchInternalField());
        const scalarField& muWall = mu.boundaryField()[patchID];
        const scalarField& rhoWall = rho.boundaryField()[patchID];

        scalarField& yPlusp = yPlus.boundaryFieldRef()[patchID];

        forAll(yPlusp, facei)
        {
            const scalar nuWall = muWall[facei]/rhoWall[facei];
            yPlusp[facei] = Cmu25*yWall[facei]*Foam::sqrt(kwc[facei])/nuWall;
        }
    }
}
