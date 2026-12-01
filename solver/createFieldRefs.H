// createFieldRefs.H - trimmed from stock rhoCentralFoam's version, which
// pulled p,T,psi,mu as references off the thermo object. We don't use psi at
// all, and p,T,mu are already our own plain fields from createFields.H -
// this just keeps the `inviscid` flag stock rhoCentralFoam derives from mu.
//
// Run once, AFTER an initial propCalc.H call (see co2RhoCentralFoam.C) so mu
// already holds real values - otherwise it would still be all zeros from
// createFields.H's NO_READ default and inviscid would wrongly latch true.

bool inviscid(true);
if (max(mu.primitiveField()) > 0.0)
{
    inviscid = false;
}
