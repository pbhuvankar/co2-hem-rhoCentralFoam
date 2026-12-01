// propCalc.H - per-cell/per-face CO2 EOS update from (rho,e).
//
// Included once per outer time-loop iteration, before flux reconstruction -
// same place Fang's propCalc.H is included in rhoCentralFoam_CO2.C. Assumes
// the parent solver .C file has already done #include "CO2table.H" and
// #include "createFields.H" (which declares p,T,c,mu,lambda_l,cp,xsol,x,
// dTdrho,dTde and the e_ref constant) before this file is included.
//
// e_ref must equal Eref in paris.f90's init_CO2 (506.78e3 J/kg) for the
// (rho,e) state handed to co2eos_cell_ to land in the same energy convention
// as the pEOS/fang.f90 tables expect. If the case's IC/BC convention for e
// ever changes, e_ref must change with it - see createFields.H.

{
    double Ein, rhoin;
    double pp, TT, cc, muv, ktv, cpv, xsolv, xqv, Fv;
    double dTdrho_v, dTde_v;

    forAll(e, celli)
    {
        Ein   = e[celli] - e_ref.value();
        rhoin = rho[celli];

        co2eos_cell_(&Ein, &rhoin, &pp, &TT, &cc, &muv, &ktv, &cpv, &xsolv, &xqv, &Fv);

        p[celli]        = pp;
        T[celli]        = TT;
        c[celli]        = cc;
        mu[celli]       = muv;
        lambda_l[celli] = ktv;
        cp[celli]       = cpv;
        xsol[celli]     = xsolv;
        x[celli]        = xqv;

        co2eos_derivs_(&Ein, &rhoin, &dTdrho_v, &dTde_v);
        dTdrho[celli] = dTdrho_v;
        dTde[celli]   = dTde_v;
    }

    forAll(mesh.boundary(), patchID)
    {
        forAll(mesh.boundary()[patchID], facei)
        {
            Ein   = e.boundaryField()[patchID][facei] - e_ref.value();
            rhoin = rho.boundaryField()[patchID][facei];

            co2eos_cell_(&Ein, &rhoin, &pp, &TT, &cc, &muv, &ktv, &cpv, &xsolv, &xqv, &Fv);

            p.boundaryFieldRef()[patchID][facei]        = pp;
            T.boundaryFieldRef()[patchID][facei]        = TT;
            c.boundaryFieldRef()[patchID][facei]        = cc;
            mu.boundaryFieldRef()[patchID][facei]       = muv;
            lambda_l.boundaryFieldRef()[patchID][facei] = ktv;
            cp.boundaryFieldRef()[patchID][facei]       = cpv;
            xsol.boundaryFieldRef()[patchID][facei]     = xsolv;
            x.boundaryFieldRef()[patchID][facei]        = xqv;

            co2eos_derivs_(&Ein, &rhoin, &dTdrho_v, &dTde_v);
            dTdrho.boundaryFieldRef()[patchID][facei] = dTdrho_v;
            dTde.boundaryFieldRef()[patchID][facei]   = dTde_v;
        }
    }
}
