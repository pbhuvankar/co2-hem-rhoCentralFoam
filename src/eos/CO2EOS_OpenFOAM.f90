!=================================================================================================
! OpenFOAM-port interface layer for the CO2 dry-ice/gas-mixture EOS (pEOS module, CO2solid.f90)
! Author: Pramod Bhuvankar
!
! Exposes:
!   CO2EOS_cell    - single-cell (E,rho) -> (p,T,c,mu,kt,cp,xsol,x,F) evaluator. This is the
!                    per-cell body of EqOSt/EqOStE (paris.f90) pulled out into a standalone,
!                    grid-independent routine, with no PARIS array indexing, MPI, ghost-cell or
!                    masking logic, for direct extern "C" use from a propCalc.H-style loop in a
!                    forked rhoCentralFoam solver (cf. github.com/yufang67/rhoCentralFoam-CO2).
!
!   CO2EOS_derivs  - dT/drho|_e and dT/de|_rho via central finite differencing of CO2EOS_cell
!                    itself. Needed for the heat-conduction term written in (rho,e) variables:
!                       div(lambda*grad(T)) = div(lambda*dTde*grad(e)) + div(lambda*dTdrho*grad(rho))
!                    FD (rather than the analytic Cv/dedrCO2 route used in fang.f90's pure-fluid
!                    branch) is used uniformly across all four EOS branches (CO2BLLT_EQUI / intP /
!                    intS / trip_props) so the two derivatives stay consistent with whichever
!                    branch the (E,rho) state actually falls into - intP/intS/trip_props have no
!                    closed-form Helmholtz derivative to differentiate analytically, since T is an
!                    output of those tables, not an input coordinate.
!
! Sign convention note for the C++ side: dTdrho computed here is the direct (dT/drho)|_e, NOT
! Fang's "dedr" (which is (de/drho)|_T, combined with Cv via the triple-product rule and entering
! his energy equation with a flipped sign). If wiring this into rhoCentralFoam_CO2.C, the energy
! diffusion term should be built as:
!     alphaEff = lambda_eff*dTde            ! same role as Fang's lambda_eff/cv
!     beta     = lambda_eff*dTdrho          ! NOT lambda_eff*dedr/cv - opposite sign to Fang's beta
!     ddt(rho*e) = div(alphaEff*grad(e)) + div(beta*grad(rho))
! i.e. both diffusive terms enter with the SAME sign, since dTdrho/dTde are the direct chain-rule
! pieces of grad(T). Fang's "-fvc::div(betaDotdRho)" becomes "-fvc::div(betaDotdRho)" only if beta
! is built his way (via dedr/Cv); if beta is built directly as lambda_eff*dTdrho as above, the term
! must enter with the SAME sign as the alphaEff*grad(e) term, not the opposite one.
!=================================================================================================
subroutine CO2EOS_cell(Ein, rhoin, pout, Tout, cout, muout, ktout, cpout, xsolout, xqout, Fout)
  use pEOS
  use def_constants
  use def_variables
  use Grid
  use Interp_table
  use Transprop
  implicit none
  real(8), intent(in)  :: Ein, rhoin
  real(8), intent(out) :: pout, Tout, cout, muout, ktout, cpout, xsolout, xqout, Fout

  integer :: pfl, trF, flag
  real(8) :: vv, a_out, res, crd(2), xy(2), vp_out

  vv = 1d0/rhoin
  call trip(Ein, vv, trF, xy)

  if (trF.ne.1) then
    call pFlag3(Ein+506.78e3, vv, pfl, crd)

    if (pfl==0) then
      call CO2BLLT_EQUI(pout, Tout, cout, xqout, a_out, res, Ein, vv, flag)
      call CO2VISCO(muout, vv, Tout, xqout, pout, flag)
      call CO2CONDUC(Tout, vv, ktout)
      call cpCO2(cpout, vv, vp_out, xqout, Tout, pout, flag)
      xsolout = 0d0
    else if (pfl==1) then
      call intP(crd, Tout, pout, muout, ktout, cout)
      xqout   = 1d0
      xsolout = 0d0
      cpout   = 850d0
    else if (pfl==2) then
      call intS(Ein, vv, Tout, pout, muout, ktout, cout, xqout)
      xsolout = 1d0 - xqout
      cpout   = 850d0
    endif
    Fout = 0d0
  else
    call trip_props(xy, Tout, pout, muout, ktout, cout)
    xqout   = xy(1)
    xsolout = 1d0 - xy(1) - xy(2)
    cpout   = 850d0
    Fout    = 1d0
  endif

  ! Same as PARIS EqOSt: the transport correlations can return negative values outside their
  ! fitted range (e.g. single-phase CO2CONDUC evaluated at a liquid-gas mixture density gives
  ! kt ~ -0.026 W/m/K), which would make the viscous/conduction terms anti-diffusive.
  muout = abs(muout)
  ktout = abs(ktout)

end subroutine CO2EOS_cell
!=================================================================================================
subroutine CO2EOS_derivs(Ein, rhoin, dTdrho, dTde)
  implicit none
  real(8), intent(in)  :: Ein, rhoin
  real(8), intent(out) :: dTdrho, dTde

  real(8) :: drho, de
  real(8) :: p_dum, c_dum, mu_dum, kt_dum, cp_dum, xs_dum, xq_dum, F_dum
  real(8) :: T_rp, T_rm, T_ep, T_em

  real(8), parameter :: rel_step  = 1d-5
  real(8), parameter :: rho_floor = 1d-6
  real(8), parameter :: e_floor   = 1d0

  drho = max(rel_step*abs(rhoin), rho_floor)
  de   = max(rel_step*abs(Ein),   e_floor)

  call CO2EOS_cell(Ein, rhoin+drho, p_dum,T_rp,c_dum,mu_dum,kt_dum,cp_dum,xs_dum,xq_dum,F_dum)
  call CO2EOS_cell(Ein, rhoin-drho, p_dum,T_rm,c_dum,mu_dum,kt_dum,cp_dum,xs_dum,xq_dum,F_dum)
  dTdrho = (T_rp - T_rm)/(2d0*drho)

  call CO2EOS_cell(Ein+de, rhoin, p_dum,T_ep,c_dum,mu_dum,kt_dum,cp_dum,xs_dum,xq_dum,F_dum)
  call CO2EOS_cell(Ein-de, rhoin, p_dum,T_em,c_dum,mu_dum,kt_dum,cp_dum,xs_dum,xq_dum,F_dum)
  dTde = (T_ep - T_em)/(2d0*de)

end subroutine CO2EOS_derivs
!=================================================================================================
