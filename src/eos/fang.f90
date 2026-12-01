!===================================================================================================
! fang.f90 - two-phase (liquid-gas) CO2 equation of state: Span-Wagner (1996) with the look-up
! tables of Fang et al. (2018).
!
! Original code: Yu Fang and Marco De Lorenzo, https://github.com/yufang67/CO2-look-up-table
! (commit 2acfb66, 2020-05-15). Licensed under the Apache License, Version 2.0; see
! LICENSE-APACHE in this directory. The original @authors headers below are kept.
!
! Modified by Pramod Bhuvankar:
!   - The upstream .f90 module files are concatenated into this single file.
!   - def_constants: p_max raised from 50 MPa to 80 MPa; delta_R set to 0 (was 5).
!   - Transprop: viscosity floor vis_out = 1e-6 instead of 0 outside the fitted range.
!   - Interp_table: a few diagnostic write statements added; some commented-out lines removed.
!===================================================================================================

!---------------------------------------------------------------------------------------------------
! All the coefficients have been taken from the original
! article,the Span-Wagner EoS for CO2.
! The EoS has been published in J. Phys. Chem. Ref. Data, Vol.25,
! pp. 1509-1596, 1996.
!---------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
! MODULE   def_constants 
! @brief   Module for all coefficents in EoS
! @authors Marco De Lorenzo, Yu Fang 
! @date    25-10-2016
!----------------------------------------------------------------------------------------------------
MODULE def_constants

! USE mod_prec_defs, ONLY: pr

  IMPLICIT NONE

  INTEGER, PARAMETER :: pr = selected_real_kind(15,307)  !< working precision consistent with AVBP (here double precision)
!  INTEGER, PARAMETER :: pr = selected_real_kind(32)  !< working precision consistent with AVBP (here double precision)

!-----------------------------------------------------------------------------------------------------
!
! Coefficients for phi_0 (ideal gas part)    FROM p. 1540 of the paper, Table 27
!
!----------------------------------------------------------------------------------------------------

! Coefficient a_i_0
  REAL(pr), PARAMETER :: a1_0= 8.37304456_pr 
  REAL(pr), PARAMETER :: a2_0=-3.70454304_pr
  REAL(pr), PARAMETER :: a3_0= 2.50000000_pr
  REAL(pr), PARAMETER :: a4_0= 1.99427042_pr
  REAL(pr), PARAMETER :: a5_0= 0.62105248_pr
  REAL(pr), PARAMETER :: a6_0= 0.41195293_pr
  REAL(pr), PARAMETER :: a7_0= 1.04028922_pr
  REAL(pr), PARAMETER :: a8_0= 0.08327678_pr

! Coefficients thi_0
  REAL(pr), PARAMETER :: th4_0= 3.151630_pr
  REAL(pr), PARAMETER :: th5_0= 6.111900_pr
  REAL(pr), PARAMETER :: th6_0= 6.777080_pr
  REAL(pr), PARAMETER :: th7_0= 11.32384_pr
  REAL(pr), PARAMETER :: th8_0= 27.08792_pr

!-------------------------------------------------------------------------------------------------
! Physical parameters for CO2
!-------------------------------------------------------------------------------------------------
  REAL(pr), PARAMETER :: W      = 0.0440098_pr        ! Molar mass               [kg/mol]
  REAL(pr), PARAMETER :: R      = 188.9241_pr         ! specific gas constant    [J/kg/K]
! Critical Point 
  REAL(pr), PARAMETER :: T_cr   = 304.1282_pr         ! critical temperature     [K]
  REAL(pr), PARAMETER :: rho_cr = 467.6_pr            ! critical density         [kg/m3]
  REAL(pr), PARAMETER :: P_cr   = 7377300.0_pr        ! critical pressure        [Pa] 
  REAL(pr), PARAMETER :: e_cr   = -190311.39561_pr    ! critical internal energy [J/kg] 
  REAL(pr), PARAMETER :: c_cr   = 130_pr              ! singularity in EoS, average of the previous (T,v)
  REAL(pr), PARAMETER :: cp_cr   = 2000e3_pr              ! singularity in EoS, average of the previous (T,v)
! Triple Point 
  REAL(pr), PARAMETER :: T_tri  = 216.592_pr          ! triple point temperature [K]
  REAL(pr), PARAMETER :: P_tri  = 517950_pr       ! triple point pressure    [Pa]
! e = h-pv
!  REAL(pr), PARAMETER :: e_tri_L  = -427167.1751487_pr! liquid triple point internal energy      [J/kg]
  REAL(pr), PARAMETER :: e_tri_L  = -427183.310638_pr
  REAL(pr), PARAMETER :: e_tri_R  = -114003.706_pr    ! vapor triple point internal energy       [J/kg]
  REAL(pr), PARAMETER :: rho_tri_R  = 13.761_pr       ! vapor triple point density               [kg/m3]
  REAL(pr), PARAMETER :: rho_tri_L  = 1178.46_pr       ! liquid triple point density              [kg/m3]
  REAL(pr), PARAMETER :: v_tri_R  = 1_pr / 13.761_pr  ! vapor triple point specific volume      [m3/kg]
  REAL(pr), PARAMETER :: v_tri_L  = 1_pr / 1178.4_pr  ! liquid triple point specific volume      [m3/kg]
  REAL(pr), PARAMETER :: c_tri_L  = 975.85_pr         ! liquid triple point speed of sound       [m/s]
  REAL(pr), PARAMETER :: c_tri_R  = 222.78_pr         ! vapor triple point speed of sound        [m/s]
  REAL(pr), PARAMETER :: h_tri_L  = -426740_pr        ! liquid triple point specific enthalpy    [J/kg]
  REAL(pr), PARAMETER :: h_tri_R  = -76364_pr         ! vapor  point liquid specific enthalpy    [J/kg]
!  
!  The U maximum point along the saturation curve
  REAL(pr), PARAMETER :: T_umax   = 252.0757_pr       ! Umax temperature     [K]
  REAL(pr), PARAMETER :: rho_umax = 49.9239758_pr     ! Umax density         [kg/m3]
  REAL(pr), PARAMETER :: v_umax   = 2.003045597d-2    ! Umax specific volume [m3/kg]
  REAL(pr), PARAMETER :: P_umax   = 1905180.51_pr     ! Umax pressure        [Pa] 
  REAL(pr), PARAMETER :: e_umax   = -107978.7379_pr   ! Umax internal energy [J/kg] 
  REAL(pr), PARAMETER :: c_umax   = 220.697963_pr     ! Umax speed of sound  [m/s]
 
  REAL(pr), PARAMETER :: T_B      = 432_pr
  REAL(pr), PARAMETER :: v_B      = 1.502084e-3_pr
!  REAL(pr), PARAMETER :: T_B      = 336.94_pr         ! values computed by corner_B
!  REAL(pr), PARAMETER :: v_B      = 3.69e-3_pr
  
  REAL(pr), PARAMETER :: T_C      = 225.553_pr        ! values computed by corner_C
  REAL(pr), PARAMETER :: v_C      = 7.6597e-2_pr
!  
  REAL(pr), PARAMETER :: T_D      = 216.59199_pr        ! values computed by corner_D
  REAL(pr), PARAMETER :: v_D      = 5.51702987d-2
!
  REAL(pr), PARAMETER :: T_E      = 278.2886799_pr        ! values computed by corner_E
  REAL(pr), PARAMETER :: v_E      = 8.68527009d-3
!
  REAL(pr), PARAMETER :: e_F      = -111810.3809_pr   ! point F at saturation line before Umax
  REAL(pr), PARAMETER :: v_F      = 1.41627e-2_pr
  REAL(pr), PARAMETER :: P_F      = 1.905180d6
!  
  REAL(pr), PARAMETER :: e_G      = -170d3   ! point F at saturation line before Umax
  REAL(pr), PARAMETER :: v_G      = 2.126d-3
!------------------------------------------------------------------------------------------------
!
! Coefficients FOR phi_r (residual part)    FROM p. 1544 of the paper Table 31
!
! Some of the coefficients reported in Table 31 of p. 1544, have not
! been rewritten here as parameters but directly into the formulas.
!
! Namely, coefficients d_i, t_i and c_i are not needed since we will
! express differently the powers of 'tau' and 'delta'.
!
!------------------------------------------------------------------------------------------------
   REAL(pr), PARAMETER :: n1 =  0.38856823203161_pr
   REAL(pr), PARAMETER :: n2 =  0.29385475942740e+1_pr
   REAL(pr), PARAMETER :: n3 = -0.55867188534934e+1_pr
   REAL(pr), PARAMETER :: n4 = -0.76753199592477e+0_pr
   REAL(pr), PARAMETER :: n5 =  0.31729005580416e+0_pr
   REAL(pr), PARAMETER :: n6 =  0.54803315897767e+0_pr
   REAL(pr), PARAMETER :: n7 =  0.12279411220335e+0_pr
   REAL(pr), PARAMETER :: n8 =  0.21658961543220e+1_pr
   REAL(pr), PARAMETER :: n9 =  0.15841735109724e+1_pr
   REAL(pr), PARAMETER :: n10= -0.23132705405503e+0_pr
   REAL(pr), PARAMETER :: n11=  0.58116916431436e-1_pr
   REAL(pr), PARAMETER :: n12= -0.55369137205382e+0_pr
   REAL(pr), PARAMETER :: n13=  0.48946615909422e+0_pr
   REAL(pr), PARAMETER :: n14= -0.24275739843501e-1_pr
   REAL(pr), PARAMETER :: n15=  0.62494790501678e-1_pr
   REAL(pr), PARAMETER :: n16= -0.12175860225246e+0_pr
   REAL(pr), PARAMETER :: n17= -0.37055685270086e+0_pr
   REAL(pr), PARAMETER :: n18= -0.16775879700426e-1_pr
   REAL(pr), PARAMETER :: n19= -0.11960736637987e+0_pr
   REAL(pr), PARAMETER :: n20= -0.45619362508778e-1_pr
   REAL(pr), PARAMETER :: n21=  0.35612789270346e-1_pr
   REAL(pr), PARAMETER :: n22= -0.74427727132052e-2_pr
   REAL(pr), PARAMETER :: n23= -0.17395704902432e-2_pr
   REAL(pr), PARAMETER :: n24= -0.21810121289527e-1_pr
   REAL(pr), PARAMETER :: n25=  0.24332166559236e-1_pr
   REAL(pr), PARAMETER :: n26= -0.37440133423463e-1_pr
   REAL(pr), PARAMETER :: n27=  0.14338715756878e+0_pr
   REAL(pr), PARAMETER :: n28= -0.13491969083286e+0_pr
   REAL(pr), PARAMETER :: n29= -0.23151225053480e-1_pr
   REAL(pr), PARAMETER :: n30=  0.12363125492901e-1_pr
   REAL(pr), PARAMETER :: n31=  0.21058321972940e-2_pr
   REAL(pr), PARAMETER :: n32= -0.33958519026368e-3_pr
   REAL(pr), PARAMETER :: n33=  0.55993651771592e-2_pr
   REAL(pr), PARAMETER :: n34= -0.30335118055646e-3_pr
   REAL(pr), PARAMETER :: n35= -0.21365488688320e+3_pr
   REAL(pr), PARAMETER :: n36=  0.26641569149272e+5_pr
   REAL(pr), PARAMETER :: n37= -0.24027212204557e+5_pr
   REAL(pr), PARAMETER :: n38= -0.28341603423999e+3_pr
   REAL(pr), PARAMETER :: n39=  0.21247284400179e+3_pr
   REAL(pr), PARAMETER :: n40= -0.66642276540751e+0_pr
   REAL(pr), PARAMETER :: n41=  0.72608632349897e+0_pr
   REAL(pr), PARAMETER :: n42=  0.55068668612842e-1_pr
!
!
   REAL(pr), PARAMETER :: d1 =  1.0_pr
   REAL(pr), PARAMETER :: d2 =  1.0_pr
   REAL(pr), PARAMETER :: d3 =  1.0_pr
   REAL(pr), PARAMETER :: d4 =  1.0_pr
   REAL(pr), PARAMETER :: d5 =  2.0_pr
   REAL(pr), PARAMETER :: d6 =  2.0_pr
   REAL(pr), PARAMETER :: d7 =  3.0_pr
   REAL(pr), PARAMETER :: d8 =  1.0_pr
   REAL(pr), PARAMETER :: d9 =  2.0_pr
   REAL(pr), PARAMETER :: d10=  4.0_pr
   REAL(pr), PARAMETER :: d11=  5.0_pr
   REAL(pr), PARAMETER :: d12=  5.0_pr
   REAL(pr), PARAMETER :: d13=  5.0_pr
   REAL(pr), PARAMETER :: d14=  6.0_pr
   REAL(pr), PARAMETER :: d15=  6.0_pr
   REAL(pr), PARAMETER :: d16=  6.0_pr
   REAL(pr), PARAMETER :: d17=  1.0_pr
   REAL(pr), PARAMETER :: d18=  1.0_pr
   REAL(pr), PARAMETER :: d19=  4.0_pr
   REAL(pr), PARAMETER :: d20=  4.0_pr
   REAL(pr), PARAMETER :: d21=  4.0_pr
   REAL(pr), PARAMETER :: d22=  7.0_pr
   REAL(pr), PARAMETER :: d23=  8.0_pr
   REAL(pr), PARAMETER :: d24=  2.0_pr
   REAL(pr), PARAMETER :: d25=  3.0_pr
   REAL(pr), PARAMETER :: d26=  3.0_pr
   REAL(pr), PARAMETER :: d27=  5.0_pr
   REAL(pr), PARAMETER :: d28=  5.0_pr
   REAL(pr), PARAMETER :: d29=  6.0_pr
   REAL(pr), PARAMETER :: d30=  7.0_pr
   REAL(pr), PARAMETER :: d31=  8.0_pr
   REAL(pr), PARAMETER :: d32=  10.0_pr
   REAL(pr), PARAMETER :: d33=  4.0_pr
   REAL(pr), PARAMETER :: d34=  8.0_pr
   REAL(pr), PARAMETER :: d35=  2.0_pr
   REAL(pr), PARAMETER :: d36=  2.0_pr
   REAL(pr), PARAMETER :: d37=  2.0_pr
   REAL(pr), PARAMETER :: d38=  3.0_pr
   REAL(pr), PARAMETER :: d39=  3.0_pr
!   
!
!
! Coefficients alpha_i for summation i=35,39
   REAL(pr), PARAMETER :: alp35= 25_pr
   REAL(pr), PARAMETER :: alp36= 25_pr
   REAL(pr), PARAMETER :: alp37= 25_pr
   REAL(pr), PARAMETER :: alp38= 15_pr
   REAL(pr), PARAMETER :: alp39= 20_pr

! Coefficients beta_i for summation i=35,42
   REAL(pr), PARAMETER :: bet35= 325_pr
   REAL(pr), PARAMETER :: bet36= 300_pr
   REAL(pr), PARAMETER :: bet37= 300_pr
   REAL(pr), PARAMETER :: bet38= 275_pr
   REAL(pr), PARAMETER :: bet39= 275_pr
   REAL(pr), PARAMETER :: bet40= 0.3_pr
!   REAL(pr), PARAMETER :: bet41= 0.3d0)
!   REAL(pr), PARAMETER :: bet42= 0.3d0)

! Coefficients gamma_i for summation i=35,39
   REAL(pr), PARAMETER :: gam35= 1.16_pr
   REAL(pr), PARAMETER :: gam36= 1.19_pr
   REAL(pr), PARAMETER :: gam37= 1.19_pr
   REAL(pr), PARAMETER :: gam38= 1.25_pr
   REAL(pr), PARAMETER :: gam39= 1.22_pr

! Coefficients a_i for summation i=40,42
   REAL(pr), PARAMETER :: a40= 3.5_pr
   REAL(pr), PARAMETER :: a41= 3.5_pr
   REAL(pr), PARAMETER :: a42= 3.0_pr

! Coefficients b_i for summation i=40,42
   REAL(pr), PARAMETER :: b40= 0.875_pr
   REAL(pr), PARAMETER :: b41= 0.925_pr
   REAL(pr), PARAMETER :: b42= 0.875_Pr

! Coefficients A_i for summation i=40,42
   REAL(pr), PARAMETER :: AA40= 0.7_pr

! Coefficients B_i for summation i=40,42
   REAL(pr), PARAMETER :: BB40= 0.3_pr
   REAL(pr), PARAMETER :: BB41= 0.3_pr
   REAL(pr), PARAMETER :: BB42= 1.0_pr

! Coefficients C_i for summation i=40,42
   REAL(pr), PARAMETER :: CC40= 10.0_pr
   REAL(pr), PARAMETER :: CC41= 10.0_pr
   REAL(pr), PARAMETER :: CC42= 12.5_pr

! Coefficients D_i for summation i=40,42
   REAL(pr), PARAMETER :: DD40= 275_pr
!
!
! Definition of vertices of the cell in the (x,y) diagram for bicubic
! coefficient construction
!
!REAL(pr) :: x1 = 0d0, y1 = 0d0
!REAL(pr) :: x2 = 0d0, y2 = 1d0
!REAL(pr) :: x3 = 1d0, y3 = 1d0
!--------------------------------------------------------------------
!
! Parameters for the creation of the mesh in physical domains
!
!--------------------------------------------------------------------
! Order of polyfit for spline line
   INTEGER, PARAMETER :: ord_spline = 3
! Left boundary isobar  50MPa
   REAL(pr), PARAMETER :: p_max = 80.0d6
! Residu error
   REAL(pr), PARAMETER :: res_ref = 1.0d-7
! Maximum internal energy smaller than  1000K [J/kg]
   REAL(pr), PARAMETER :: u_end = 540.0e3_pr 
!   REAL(pr), PARAMETER :: e_ref = 500.0e3_pr 
   REAL(pr), PARAMETER :: e_ref = 506.78993e3_pr ! caliberated with NIST
! delta_R = u_min - u_triple in the Right region 
   REAL(pr), PARAMETER, PUBLIC  :: delta_R    = 0d0!5e0_pr
! X interval in transformed domain   
   REAL(pr), PARAMETER :: x_mesh_max = 101_pr
   REAL(pr), PARAMETER :: x_mesh_min = 1_pr
!   
   REAL(pr), PARAMETER :: x_mesh2_max = 101_pr
   REAL(pr), PARAMETER :: x_mesh2_min = 1_pr
! MESH GRID PARAMETERS
   INTEGER, PARAMETER :: NNN_LL = 100, MMM_LL = 100, NNN_sat_LL = 3*(NNN_LL-1)+1
   INTEGER, PARAMETER :: NNN_LH = 100, MMM_LH = 100, NNN_sat_LH = 3*(NNN_LH-1)+1
   INTEGER, PARAMETER :: NNN_R  = 100, MMM_R  = 100, NNN_sat_R  = 3*(NNN_R-1) +1
   INTEGER, PARAMETER :: NNN_HT = 100, MMM_HT = 100, NNN_sat_HT = 3*(NNN_HT-1)+1
!
! MESH GRID PARAMETERS TWO-PHASE REGION
   INTEGER, PARAMETER :: NNN_TPL = 100, MMM_TPL = 100, NNN_isop_TPL = 3*(NNN_TPL-1)+1
   INTEGER, PARAMETER :: NNN_TPM = 100, MMM_TPM = 100, NNN_sat_TPM = 3*(NNN_TPM-1)+1
   INTEGER, PARAMETER :: NNN_TPH = 100, MMM_TPH = 100, NNN_sat_TPH = 3*(NNN_TPH-1)+1
!
! NUMBER OF POINTS ON THE SATURATION CURVE FOR THE TWO-PHASE ANALYSIS
   INTEGER, PARAMETER :: NNN_TP = 600, NNN_sat_TP = 3*(NNN_TP-1)+1
   INTEGER, PARAMETER :: NNN_TP2 = 600, NNN_sat_TP2 = 5*(NNN_TP2-1)+1
!
!
!===========================================================================
!
! Parameters for transport properties
!
!============================================================================
!
!---------------------------------------------------------------
!
! Viscosity, project summary report: 
! Thermophysical Properties of CO2 and CO2-Rich Mixture
!
!--------------------------------------------------------------
REAL(pr), PARAMETER :: av_00= 1749.35489318835_pr
REAL(pr), PARAMETER :: av_01=-369.069300007128_pr
REAL(pr), PARAMETER :: av_02= 5423856.34887691_pr
REAL(pr), PARAMETER :: av_03=-2.21283852168356_pr
REAL(pr), PARAMETER :: av_04=-269503.247933569_pr
REAL(pr), PARAMETER :: av_05= 73145.021531826_pr
REAL(pr), PARAMETER :: av_06= 5.34368649509278_pr
!
REAL(pr), PARAMETER :: bv_00=-19.572881_pr
REAL(pr), PARAMETER :: bv_01= 219.73999_pr 
REAL(pr), PARAMETER :: bv_02=-1015.3226_pr
REAL(pr), PARAMETER :: bv_03= 2471.0125_pr
REAL(pr), PARAMETER :: bv_04=-3375.1717_pr
REAL(pr), PARAMETER :: bv_05= 2491.6597_pr
REAL(pr), PARAMETER :: bv_06=-787.26086_pr
REAL(pr), PARAMETER :: bv_07= 14.085455_pr
REAL(pr), PARAMETER :: bv_08=-0.34664158_pr
!
REAL(pr), PARAMETER :: tv_01= 0.25_pr
REAL(pr), PARAMETER :: tv_02= 0.5_pr
REAL(pr), PARAMETER :: tv_03= 0.75_pr
REAL(pr), PARAMETER :: tv_04= 1.0_pr 
REAL(pr), PARAMETER :: tv_05= 1.25_pr
REAL(pr), PARAMETER :: tv_06= 1.5_pr
REAL(pr), PARAMETER :: tv_07= 2.5_pr
REAL(pr), PARAMETER :: tv_08= 5.5_pr
!
REAL(pr), PARAMETER :: gamm_v= 8.06282737481277_pr
REAL(pr), PARAMETER :: cv_01 = 0.360603235428487_pr
REAL(pr), PARAMETER :: cv_02 = 0.121550806591497_pr
!
!---------------------------------------------------------------
!
! Thermal conductivity, project summary report: 
! Thermophysical Properties of CO2 and CO2-Rich Mixture
!
!--------------------------------------------------------------
!
!
REAL(pr), PARAMETER :: lc_00= 0.0151873407_pr
REAL(pr), PARAMETER :: lc_01= 0.0280674040_pr
REAL(pr), PARAMETER :: lc_02= 0.0228564190_pr
REAL(pr), PARAMETER :: lc_03=-0.0074162421_pr
!
REAL(pr), PARAMETER :: b1c_01= 0.0100128_pr
REAL(pr), PARAMETER :: b1c_02= 0.0560488_pr
REAL(pr), PARAMETER :: b1c_03=-0.0811620_pr
REAL(pr), PARAMETER :: b1c_04= 0.0624337_pr
REAL(pr), PARAMETER :: b1c_05=-0.0206336_pr
REAL(pr), PARAMETER :: b1c_06= 0.00253248_pr
!
REAL(pr), PARAMETER :: b2c_01= 0.00430829_pr
REAL(pr), PARAMETER :: b2c_02=-0.0358563_pr
REAL(pr), PARAMETER :: b2c_03= 0.0671480_pr
REAL(pr), PARAMETER :: b2c_04=-0.0522855_pr
REAL(pr), PARAMETER :: b2c_05= 0.0174571_pr
REAL(pr), PARAMETER :: b2c_06=-0.00196414_pr
!

END MODULE def_constants
!--------------------------------------------------------------------------------------------------
! MODULE   def_variables 
! @brief   Module for the definitions of all variables of tabulation 
! @authors Yu Fang, Marco De Lorenzo 
! @date    20-03-2017
!----------------------------------------------------------------------------------------------------
MODULE def_variables

  USE def_constants, ONLY: NNN_LL, MMM_LL, NNN_sat_LL,&
&                          NNN_LH, MMM_LH, NNN_sat_LH,&
&                          NNN_R , MMM_R , NNN_sat_R ,&
&                          NNN_HT, MMM_HT, NNN_sat_HT,&
&                          NNN_TPL,MMM_TPL,NNN_isop_TPL,&
&                          NNN_TPM,MMM_TPM,NNN_sat_TPM,&
&                          NNN_TPH,MMM_TPH,NNN_sat_TPH,&
&                          ord_spline, pr, NNN_sat_TP,NNN_TP,&
&                          NNN_sat_TP2,NNN_TP2 
  IMPLICIT NONE
!----------------------------------------------------------------------------------------
!
!Variables for the construction of the mesh
!
!----------------------------------------------------------------------------------------
!
! Derivatives for bicubic 
!
!REAL(pr), DIMENSION (NNN_LL,MMM_LL) :: dpdv_LL, dpdu_LL,   &
!&                  d2p_dv2_LL, d2p_du2_LL, d2p_dudv_LL
!REAL(pr), DIMENSION (NNN_LH,MMM_LH) :: dpdv_LH, dpdu_LH,   &
!&                  d2p_dv2_LH, d2p_du2_LH, d2p_dudv_LH
!REAL(pr), DIMENSION (NNN_R,MMM_R)   :: dpdv_R,  dpdu_R,    &
!&                   d2p_dv2_R,  d2p_du2_R, d2p_dudv_R
!REAL(pr), DIMENSION (NNN_HT,MMM_HT) :: dpdv_HT, dpdu_HT,   &
!&                  d2p_dv2_HT, d2p_du2_HT, d2p_dudv_HT
!
! Arrays for the definition of the grid (transformed space)
!
REAL(pr), DIMENSION (MMM_LL)  :: x_mesh_LL
REAL(pr), DIMENSION (MMM_LH)  :: x_mesh_LH
REAL(pr), DIMENSION (MMM_R)   :: x_mesh_R
REAL(pr), DIMENSION (MMM_HT)  :: x_mesh_HT
!
REAL(pr), DIMENSION (NNN_LL)  :: y_mesh_LL
REAL(pr), DIMENSION (NNN_LH)  :: y_mesh_LH
REAL(pr), DIMENSION (NNN_R)   :: y_mesh_R
REAL(pr), DIMENSION (NNN_HT)  :: y_mesh_HT
!
! Arrays for the grid in the Two-Phase Region
!
REAL(pr), DIMENSION (MMM_TPL)  :: x_mesh_TPL
REAL(pr), DIMENSION (MMM_TPM)  :: x_mesh_TPM
REAL(pr), DIMENSION (MMM_TPH)  :: x_mesh_TPH
!
REAL(pr), DIMENSION (NNN_TPL)  :: y_mesh_TPL
REAL(pr), DIMENSION (NNN_TPM)  :: y_mesh_TPM
REAL(pr), DIMENSION (NNN_TPH)  :: y_mesh_TPH
!
! Arrays for the left and right boundaries of LL, LH, R , HT, TPL, TPM, TPH
!
REAL(pr), DIMENSION (NNN_sat_LL)  :: y_mesh_sat_LL, v_Lsat_LL, v_Lpmax_LL,v_liq_meta
REAL(pr), DIMENSION (NNN_sat_LH)  :: y_mesh_sat_LH, v_Lsat_LH, v_Lpmax_LH
REAL(pr), DIMENSION (NNN_sat_R)   :: y_mesh_sat_R,  v_Vsat,    v_Vpmin
REAL(pr), DIMENSION (NNN_sat_HT)  :: y_mesh_sat_HT, v_left_HT, v_right_HT
REAL(pr), DIMENSION (NNN_isop_TPL):: y_mesh_Ptri_TPL, v_right_TPL
REAL(pr), DIMENSION (NNN_sat_TPM) :: y_mesh_sat_TPM, v_right_TPM,v_left_TPM
REAL(pr), DIMENSION (NNN_sat_TPH) :: y_mesh_sat_TPH, v_left_TPH
!
REAL(pr), DIMENSION (ord_spline+1,NNN_LL-1)  :: spline_Lsat_LL, spline_pmax_LL,spline_meta_LL
REAL(pr), DIMENSION (ord_spline+1,NNN_LH-1)  :: spline_Lsat_LH, spline_pmax_LH
REAL(pr), DIMENSION (ord_spline+1,NNN_R -1)  :: spline_pmin, spline_Vsat
REAL(pr), DIMENSION (ord_spline+1,NNN_HT-1)  :: spline_left_HT, spline_right_HT
REAL(pr), DIMENSION (ord_spline+1,NNN_TPL-1) :: spline_right_TPL
REAL(pr), DIMENSION (ord_spline+1,NNN_TPM-1) :: spline_right_TPM,spline_left_TPM
REAL(pr), DIMENSION (ord_spline+1,NNN_TPH-1) :: spline_left_TPH
!
! Values and spline coefficients for saturation curve and TP purposes
!
REAL(pr), DIMENSION (NNN_TP) :: saturP
REAL(pr), DIMENSION (NNN_sat_TP) :: saturP_sat
REAL(pr), DIMENSION (ord_spline+1,NNN_TP-1) :: vL_psat_spline, vV_psat_spline,&
&                                             uL_psat_spline, uV_psat_spline, Tsat_psat_spline
! 5 order spline for saturation curve
REAL(pr), DIMENSION (NNN_TP2) :: saturP2
REAL(pr), DIMENSION (NNN_sat_TP2) :: saturP_sat2
REAL(pr), DIMENSION (6,NNN_TP2-1) :: vL_psat_spline2, vV_psat_spline2,&
&                                             uL_psat_spline2, uV_psat_spline2, Tsat_psat_spline2
! Arrays of properties at the nodes
!
REAL(pr), DIMENSION (NNN_LL,MMM_LL) :: ppp_LL, TTT_LL, vvv_LL, ccc_LL,cpcp_LL
REAL(pr), DIMENSION (NNN_LH,MMM_LH) :: ppp_LH, TTT_LH, vvv_LH, ccc_LH,cpcp_LH
REAL(pr), DIMENSION (NNN_R,MMM_R)   :: ppp_R,  TTT_R,  vvv_R,  ccc_R ,cpcp_R
REAL(pr), DIMENSION (NNN_HT,MMM_HT) :: ppp_HT, TTT_HT, vvv_HT, ccc_HT,cpcp_HT
!
! Arrays of properties at the nodes in the Two-Phase region
!
REAL(pr), DIMENSION (NNN_TPL,MMM_TPL) :: ppp_TPL, vvv_TPL, xxx_TPL, ccc_TPL, TTT_TPL, cpcp_TPL
REAL(pr), DIMENSION (NNN_TPM,MMM_TPM) :: ppp_TPM, vvv_TPM, xxx_TPM, ccc_TPM, TTT_TPM, cpcp_TPM
REAL(pr), DIMENSION (NNN_TPH,MMM_TPH) :: ppp_TPH, vvv_TPH, xxx_TPH, ccc_TPH, TTT_TPH, cpcp_TPH
!
! Bicubic interpolation coefficients 
!
!REAL(pr), DIMENSION (NNN_LL-1,MMM_LL-2,16) :: coeffs_bicub_LL
!REAL(pr), DIMENSION (NNN_LH-1,MMM_LH-2,16) :: coeffs_bicub_LH
!REAL(pr), DIMENSION (NNN_R-1, MMM_R -2,16) :: coeffs_bicub_R
!REAL(pr), DIMENSION (NNN_HT-1,MMM_HT-2,16) :: coeffs_bicub_HT
!
REAL(pr) :: v_corner_A, T_corner_A, v_corner_B, T_corner_B, &
&          v_corner_C, T_corner_C, u_corner_C!,             &
!&          v_corner_D, T_corner_D, u_corner_D,             &
!&          v_corner_E, T_corner_E
!
!
END MODULE def_variables
!---------------------------------------------------------------------------------------------------
! All the formulations  have been taken from the original
! article,the Span-Wagner EoS for CO2.
! The EoS has been published in J. Phys. Chem. Ref. Data, Vol.25,
! pp. 1509-1596, 1996.
!---------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
! MODULE   properties
! @brief   Compute thermodynamic properties  in IS p.1517 Table3:
!          Pressure, specific internal energy , specific Cv, specific Cp, speed of sound,
!          specific entropy, specific helmholtz energy, specific gibbs energy
! @routine helmholtz_deriv.f90, helmholtz_dimless.f90
! @authors Yu Fang
! @date    10-02-2017
! NOTE: derivatives are added 27/11/2017
!--------------------------------------------------------------------------------------------------

MODULE properties
!
       USE def_constants 
!
       USE def_variables, ONLY: saturP, saturP_sat, vL_psat_spline, vV_psat_spline,&
&                             uL_psat_spline, uV_psat_spline, Tsat_psat_spline,  &
&                             saturP2, saturP_sat2, vL_psat_spline2, vV_psat_spline2,&
&                             uL_psat_spline2, uV_psat_spline2, Tsat_psat_spline2
       IMPLICIT NONE
! 
       PRIVATE
       PUBLIC :: pressure, inter_energy, heat_cap_v, heat_cap_p,dpdv_T, dpdT_v,&
&                sound_speed, entropy, helmho, gibbs,dpdu_v, dpdr_u, satprop, satderiv, axlpress,&
&                dedr_T
       CONTAINS
!
!
!===============================================================================================
       SUBROUTINE pressure(T,v,p)  !Pa
!===============================================================================================
        IMPLICIT NONE
!
!IN/OUT
        REAL(pr) :: T,v
        REAL(pr) :: p              
!LOCAL
        REAL(pr) :: rho,delt
!
!for helmholtz_deriv
!
        REAL(pr) :: phi_r_ddelt, phi_r_dtau,&
                    phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
!Pre-compute
!
        rho      = 1_pr  / v
        delt     = 1_pr   / (rho_cr*v)
!
        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
                            phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!       print*, phi_r_ddelt, phi_r_dtau,phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
!
        p = (1_pr + delt * phi_r_ddelt) * R * T * rho
!
       END SUBROUTINE pressure
!
!=================================================================================================
       SUBROUTINE inter_energy(T,v,e) !J/kg
!=================================================================================================
        IMPLICIT NONE
!
!IN/OUT
        REAL(pr) :: T,v,e
!LOCAL
        REAL(pr) :: tau
!for helmholtz_deriv

        REAL(pr) :: phi_r_ddelt, phi_r_dtau,&
                    phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau

!for helmholtz_dimless

        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                    phi0_dddelt,phi0_ddtau
!
!Pre-compute

        tau      = T_cr  / T
!initialisation
      phi_0 = 0_pr
      phi_r = 0_pr
      phi0_ddelt = 0_pr
      phi0_dtau = 0_pr
      phi0_dddelt = 0_pr
      phi0_ddtau = 0_pr
      phi_r_ddelt= 0_pr
      phi_r_dtau = 0_pr
      phi_r_dddelt = 0_pr
      phi_r_ddtau = 0_pr
      phi_r_ddeltdtau = 0_pr
!
        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
!       print*, phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau
!
!        print*, T,v
        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
                            phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!       print*, phi_r_ddelt, phi_r_dtau,phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
!
!
        e = tau * ( phi0_dtau + phi_r_dtau) * R * T
!
!        print*, 'phi_r_dtau(properties) = ',phi_r_dtau
!
       END SUBROUTINE inter_energy
!
!============================================================================================================
       SUBROUTINE heat_cap_v(T,v,cv)  !J/kgK
!============================================================================================================
        IMPLICIT NONE
!
!IN/OUT
        REAL(pr) :: T,v,cv
!LOCAL
        REAL(pr) :: tau, tau2
!for helmholtz_deriv

        REAL(pr) :: phi_r_ddelt, phi_r_dtau,&
                    phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau

!for helmholtz_dimless

        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                    phi0_dddelt,phi0_ddtau
!
!Pre-compute

        tau      = T_cr  / T
        tau2     = tau   * tau
!initialisation
      phi_0 = 0_pr
      phi_r = 0_pr
      phi0_ddelt = 0_pr
      phi0_dtau = 0_pr
      phi0_dddelt = 0_pr
      phi0_ddtau = 0_pr
      phi_r_ddelt= 0_pr
      phi_r_dtau = 0_pr
      phi_r_dddelt = 0_pr
      phi_r_ddtau = 0_pr
      phi_r_ddeltdtau = 0_pr


        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
!       print*, phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau

        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
                            phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!       print*, phi_r_ddelt, phi_r_dtau,phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
!
!
!
        cv = -tau2 * ( phi0_ddtau + phi_r_ddtau ) * R

!       print*, phi0_ddtau , phi_r_ddtau , tau2
!
!
       END SUBROUTINE heat_cap_v
!
!================================================================================================================        
       SUBROUTINE heat_cap_p(T,v,cp)  !J/kgK
!================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,cp
!LOCAL
        REAL(pr) :: rho,delt,tau,tau2,delt2

!for helmholtz_deriv

        REAL(pr) :: phi_r_ddelt, phi_r_dtau,&
                    phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau

!for helmholtz_dimless

        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                    phi0_dddelt,phi0_ddtau


!Pre-compute

        rho      = 1_pr  / v
        delt     = rho   / rho_cr
        tau      = T_cr  / T
        tau2     = tau   * tau
        delt2    = delt  * delt
!initialisation
      phi_0 = 0_pr
      phi_r = 0_pr
      phi0_ddelt = 0_pr
      phi0_dtau = 0_pr
      phi0_dddelt = 0_pr
      phi0_ddtau = 0_pr
      phi_r_ddelt= 0_pr
      phi_r_dtau = 0_pr
      phi_r_dddelt = 0_pr
      phi_r_ddtau = 0_pr
      phi_r_ddeltdtau = 0_pr

        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
!       print*, phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau

        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
                            phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!       print*, phi_r_ddelt, phi_r_dtau,phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
!
!
        cp = ( -tau2   * ( phi0_ddtau + phi_r_ddtau ) + &
             (1_pr+delt*phi_r_ddelt-delt*tau*phi_r_ddeltdtau)**(2_pr) / &
             (1_pr+2_pr*delt*phi_r_ddelt+delt2*phi_r_dddelt) ) * R
!
!
       END SUBROUTINE heat_cap_p
!
!=============================================================================================================
       SUBROUTINE sound_speed(T,v,c)   !m/s
!=============================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,c
!LOCAL
        REAL(pr) :: rho,delt,tau,tau2,delt2,c_2

!for helmholtz_deriv

        REAL(pr) :: phi_r_ddelt, phi_r_dtau,&
                    phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau

!for helmholtz_dimless

        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                    phi0_dddelt,phi0_ddtau


!Pre-compute

        rho      = 1_pr  / v
        delt     = 1_pr  / (rho_cr*v)
        tau      = T_cr  / T
        tau2     = tau   * tau
        delt2    = delt  * delt

!initialisation
      phi_0 = 0_pr
      phi_r = 0_pr
      phi0_ddelt = 0_pr
      phi0_dtau = 0_pr
      phi0_dddelt = 0_pr
      phi0_ddtau = 0_pr
      phi_r_ddelt= 0_pr
      phi_r_dtau = 0_pr
      phi_r_dddelt = 0_pr
      phi_r_ddtau = 0_pr
      phi_r_ddeltdtau = 0_pr

        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
!       print*, phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau

        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
                            phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!       print*, phi_r_ddelt, phi_r_dtau,phi_r_dddelt, phi_r_ddtau,
!       phi_r_ddeltdtau
!
!
        c_2 = ( 1_pr + 2_pr*delt*phi_r_ddelt + delt2*phi_r_dddelt - &
              (1_pr + delt*phi_r_ddelt  - delt*tau*phi_r_ddeltdtau)**(2_pr) / &
              ( tau2 * (phi0_ddtau+phi_r_ddtau) ) ) * R * T
!        print*, tau2 * (phi0_ddtau+phi_r_ddtau)
!         print*, delt*phi_r_dddelt,delt*tau* phi_r_ddeltdtau
!         print*, (1_pr + delt*phi_r_ddelt  - delt*tau*phi_r_ddeltdtau)
!         print*, delt*phi_r_ddelt
        c = abs( sqrt(c_2) )
!
!
       END SUBROUTINE sound_speed
!
!
!====================================================================================================================
       SUBROUTINE entropy(T,v,s)  !J/kgK
!====================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,s
!LOCAL
        REAL(pr) :: tau
!for helmholtz_deriv

        REAL(pr) :: phi_r_ddelt, phi_r_dtau,&
                    phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau

!for helmholtz_dimless

        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                    phi0_dddelt,phi0_ddtau


!Pre-compute

        tau      = T_cr  / T
!
!initialisation
      phi_0 = 0_pr
      phi_r = 0_pr
      phi0_ddelt = 0_pr
      phi0_dtau = 0_pr
      phi0_dddelt = 0_pr
      phi0_ddtau = 0_pr
      phi_r_ddelt= 0_pr
      phi_r_dtau = 0_pr
      phi_r_dddelt = 0_pr
      phi_r_ddtau = 0_pr
      phi_r_ddeltdtau = 0_pr
 
        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
!       print*, phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau

        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
                            phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!       print*, phi_r_ddelt, phi_r_dtau,phi_r_dddelt, phi_r_ddtau,
!       phi_r_ddeltdtau
!
!
        s = (tau * ( phi0_dtau + phi_r_dtau) - phi_0 - phi_r) * R
!
!
       END SUBROUTINE entropy
!
!================================================================================================================
       SUBROUTINE helmho(T,v,h_helmho) !J/kg
!================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,h_helmho
!LOCAL
        REAL(pr) :: phi
!for helmholtz_dimless

        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                    phi0_dddelt,phi0_ddtau
!
!initialisation
      phi_0 = 0_pr
      phi_r = 0_pr
      phi0_ddelt = 0_pr
      phi0_dtau = 0_pr
      phi0_dddelt = 0_pr
      phi0_ddtau = 0_pr

!
        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
!
!
        phi = phi_0 + phi_r
! print*, 'propoerties phi0, phir',phi_0, phi_r
! phi is a dimensionless magnitude, R is in [J/kg/K], T in [K]:
!
        h_helmho   = phi * R * T                      ! [J/kg]
!
!
       END SUBROUTINE helmho
!
!
!=================================================================================================================
       SUBROUTINE gibbs(T,v,g) !J/kg
!=================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,g
!LOCAL
        REAL(pr) :: h_helmho, p
!
!
        CALL helmho(T,v,h_helmho)
        CALL pressure(T,v,p)
!
!
        g = h_helmho + p * v
!
!
       END SUBROUTINE gibbs
!
!
!==================================================================================================================
      SUBROUTINE dpdr_u(T,v,deriv) !Pa.m3/kg
!=================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,deriv
!LOCAL
        REAL(pr) :: rho, delt, phi_r_ddelt, phi_r_dtau,&
&                   phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau,tau
        REAL(pr) :: dp_dr_T, dp_du_r, du_dr_T
!
        rho      = 1_pr  / v
        delt     = 1_pr  / (rho_cr*v)
        tau      = T_cr/T
        phi_r_ddelt = 0_pr
        phi_r_dtau  = 0_pr
        phi_r_dddelt= 0_pr
        phi_r_ddtau = 0_pr
        phi_r_ddeltdtau = 0_pr


!
        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)

        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
&                             phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!
        CALL dpdu_v(T,v,dp_du_r)
        dp_dr_T  = (1_pr + 2_pr*delt*phi_r_ddelt + delt*delt*phi_r_dddelt) *R *T
        du_dr_T  = R*T*tau/rho_cr * phi_r_ddeltdtau
!
        deriv = dp_dr_T - dp_du_r*du_dr_T

      END SUBROUTINE dpdr_u
!==================================================================================================================
      SUBROUTINE dpdv_T(T,v,deriv) !Pa.m3/kg
!=================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,deriv
!LOCAL
        REAL(pr) :: rho, delt, phi_r_ddelt, phi_r_dtau,&
&                   phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau,tau
        REAL(pr) :: dp_dr_T, dp_du_r, du_dr_T
!
        rho      = 1_pr  / v
        delt     = 1_pr  / (rho_cr*v)
        tau      = T_cr/T
        phi_r_ddelt = 0_pr
        phi_r_dtau  = 0_pr
        phi_r_dddelt= 0_pr
        phi_r_ddtau = 0_pr
        phi_r_ddeltdtau = 0_pr


!
        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)

        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
&                             phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!
        CALL dpdu_v(T,v,dp_du_r)
        dp_dr_T  = (1_pr + 2_pr*delt*phi_r_ddelt + delt*delt*phi_r_dddelt) *R *T
!
        deriv = dp_dr_T *(-rho*rho)

      END SUBROUTINE dpdv_T
!
!==================================================================================================================
      SUBROUTINE dpdT_v(T,v,deriv) 
!=================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,deriv
!LOCAL
        REAL(pr) :: rho, delt, phi_r_ddelt, phi_r_dtau,&
&                   phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
        REAL(pr) :: tau
!
        REAL(pr) :: dp_dT_v, du_dT_v
        rho      = 1_pr  / v
        delt     = 1_pr  / (rho_cr*v)
        tau      = T_cr/T
        phi_r_ddelt = 0_pr
        phi_r_dtau  = 0_pr
        phi_r_dddelt= 0_pr
        phi_r_ddtau = 0_pr
        phi_r_ddeltdtau = 0_pr
!
! 
        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
&                             phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!        
        dp_dT_v = rho * R * (1_pr+delt*phi_r_ddelt-tau*delt*phi_r_ddeltdtau )


        deriv = dp_dT_v


      END SUBROUTINE dpdT_v
!

!
!==================================================================================================================
      SUBROUTINE dpdu_v(T,v,deriv) !Pa/J.kg/m3
!=================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,deriv
!LOCAL
        REAL(pr) :: rho, delt, phi_r_ddelt, phi_r_dtau,&
&                   phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
        REAL(pr) :: phi_0,phi_r,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau,tau
!
        REAL(pr) :: dp_dT_v, du_dT_v
        rho      = 1_pr  / v
        delt     = 1_pr  / (rho_cr*v)
        tau      = T_cr/T
        phi_r_ddelt = 0_pr
        phi_r_dtau  = 0_pr
        phi_r_dddelt= 0_pr
        phi_r_ddtau = 0_pr
        phi_r_ddeltdtau = 0_pr
!
!
!
        CALL helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
! 
        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
&                             phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!        
        dp_dT_v = rho * R * (1_pr+delt*phi_r_ddelt-tau*delt*phi_r_ddeltdtau )
        du_dT_v = -R*tau*tau*( phi0_ddtau + phi_r_ddtau ) 


        deriv = dp_dT_v / du_dT_v


      END SUBROUTINE dpdu_v
!
!
!=================================================================================
!     
     SUBROUTINE satprop(mode, psat, Tsat, vvsat, vlsat, uvsat, ulsat)
!
!=================================================================================
      IMPLICIT NONE
!
      INTEGER  :: i, j, j_sat
!
      REAL(pr), INTENT(in)  :: psat
      INTEGER , INTENT(in)  :: mode
!
      REAL(pr), INTENT(out) :: Tsat, vvsat,vlsat,uvsat,ulsat
!
      REAL(pr) :: delta, pp, temp
      REAL(pr) :: vL, uL, vV, uV
!
!
!use 3e order spline
!
      IF (mode == 3) THEN
!
       delta = saturP(2) - saturP(1)
       j_sat = INT((psat  - saturP(1))/delta) + 1
!
!##computing saturation quantities
!
       vL = 0_pr; uL = 0_pr;  vV = 0_pr;  uV = 0_pr; temp = 0_pr
       DO i = 1, ord_spline+1
          pp = psat**(i-1)
          vL   = vL  + vL_psat_spline  (ord_spline+2-i, j_sat) * pp
          uL   = uL  + uL_psat_spline  (ord_spline+2-i, j_sat) * pp
          vV   = vV  + vV_psat_spline  (ord_spline+2-i, j_sat) * pp
          uV   = uV  + uV_psat_spline  (ord_spline+2-i, j_sat) * pp
          temp = temp+ Tsat_psat_spline(ord_spline+2-i, j_sat) * pp
       ENDDO
!
!##for output saturation quantities
!
       Tsat  = temp
       vvsat = vV
       vlsat = vL
       uvsat = uV
       ulsat = uL
!
!use 5e order spline
!
      ELSEIF (mode == 5) THEN
!
       delta = saturP2(2) - saturP2(1)
       j_sat = INT((psat  - saturP2(1))/delta) + 1
!
!##computing saturation quantities
!
       vL = 0_pr; uL = 0_pr;  vV = 0_pr;  uV = 0_pr
       DO i = 1, 6
          pp = psat**(i-1)
          vL   = vL  + vL_psat_spline2  (5+2-i, j_sat) * pp
          uL   = uL  + uL_psat_spline2  (5+2-i, j_sat) * pp
          vV   = vV  + vV_psat_spline2  (5+2-i, j_sat) * pp
          uV   = uV  + uV_psat_spline2  (5+2-i, j_sat) * pp
          temp = temp+ Tsat_psat_spline2(5+2-i, j_sat) * pp
       ENDDO
!
!##for output saturation quantities
!
       Tsat  = temp
       vvsat = vV
       vlsat = vL
       uvsat = uV
       ulsat = uL
!
      ENDIF
     END SUBROUTINE satprop
!
!=================================================================================
!     
     SUBROUTINE satderiv(mode, psat, duL_dp, duV_dp, dvL_dp, dvV_dp)
!
!=================================================================================
      IMPLICIT NONE
!
      INTEGER  :: i, j, j_sat
!
      REAL(pr), INTENT(in)  :: psat
      INTEGER , INTENT(in)  :: mode
!
      REAL(pr), INTENT(out) :: duL_dp, duV_dp, dvL_dp, dvV_dp
!
      REAL(pr) :: delta, pp
      REAL(pr) :: duLdp, duVdp, dvLdp, dvVdp
!
!
!use 3e order spline
!
      IF (mode == 3) THEN
!
       delta = saturP(2) - saturP(1)
       j_sat = INT((psat  - saturP(1))/delta) + 1
!
!##computing derivatives
!
       duLdp = 0_pr;  duVdp = 0_pr;  dvLdp = 0_pr;  dvVdp = 0_pr
       DO i = 1, ord_spline
          pp      = psat**(ord_spline - i)
          duLdp  = duLdp + (ord_spline+1-i) * uL_psat_spline(i,j_sat) *pp
          duVdp  = duVdp + (ord_spline+1-i) * uV_psat_spline(i,j_sat) *pp
          dvLdp  = dvLdp + (ord_spline+1-i) * vL_psat_spline(i,j_sat) *pp
          dvVdp  = dvVdp + (ord_spline+1-i) * vV_psat_spline(i,j_sat) *pp
       ENDDO
!
!##for output saturation quantities
!
       duL_dp = duLdp
       duV_dp = duVdp
       dvL_dp = dvLdp
       dvV_dp = dvVdp
!
!use 5e order spline
!
      ELSEIF (mode == 5) THEN
!
       delta = saturP2(2) - saturP2(1)
       j_sat = INT((psat  - saturP2(1))/delta) + 1
!
!##computing derivatives
!
       duLdp = 0_pr;  duVdp = 0_pr;  dvLdp = 0_pr;  dvVdp = 0_pr
       DO i = 1, 5
          pp      = psat**(5 - i)
          duLdp  = duLdp + (5+1-i) * uL_psat_spline2(i,j_sat) *pp
          duVdp  = duVdp + (5+1-i) * uV_psat_spline2(i,j_sat) *pp
          dvLdp  = dvLdp + (5+1-i) * vL_psat_spline2(i,j_sat) *pp
          dvVdp  = dvVdp + (5+1-i) * vV_psat_spline2(i,j_sat) *pp
       ENDDO
!
!##for output saturation quantities
!
       duL_dp = duLdp
       duV_dp = duVdp
       dvL_dp = dvLdp
       dvV_dp = dvVdp
!
      ENDIF
     END SUBROUTINE satderiv
!==================================================================================================================
      SUBROUTINE axlpress(T,vvap, vliq, p1, p2, p3) !Pa
!=================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr), INTENT(IN)  :: vvap,vliq,T
        REAL(pr), INTENT(OUT) :: p1,p2,p3
!LOCAL
        REAL(pr) :: deltp,deltpp,tau 
        REAL(pr) :: phi_r_ddelt1, phi_r_ddelt2, phi_r_dtau,&
&                   phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
        REAL(pr) :: phi_0,phi_r1,phi_r2,phi0_ddelt,phi0_dtau,phi0_dddelt,phi0_ddtau
!
       
        deltp      = 1_pr  / (rho_cr*vliq)
        deltpp     = 1_pr  / (rho_cr*vvap)
        tau        = T_cr/T
!
        phi_r1 = 0_pr
        phi_r2 = 0_pr
        phi_r_ddelt1 = 0_pr
        phi_r_ddelt2 = 0_pr
        phi_r_dtau  = 0_pr
        phi_r_dddelt= 0_pr
        phi_r_ddtau = 0_pr
        phi_r_ddeltdtau = 0_pr
!
!
!
        CALL helmholtz_dimless (T,vliq,phi_0,phi_r1,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
! 
        CALL helmholtz_deriv( T, vliq, phi_r_ddelt1, phi_r_dtau,&
&                             phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!        
        CALL helmholtz_dimless (T,vvap,phi_0,phi_r2,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)
! 
        CALL helmholtz_deriv( T, vvap, phi_r_ddelt2, phi_r_dtau,&
&                             phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!----------eq2.2a, 2.2b, 2.2C--------------
        p1 = R*T/vliq * (1.0+deltp*phi_r_ddelt1)
        p2 = R*T/vvap * (1.0+deltpp*phi_r_ddelt2)
        p3 = ( phi_r1 - phi_r2 + dlog(vvap/vliq) ) * R*T / (vvap-vliq)
!
!
      END SUBROUTINE axlpress
!
!==================================================================================================================
      SUBROUTINE dedr_T(T,v,deriv)
!=================================================================================================================
        IMPLICIT NONE
!IN/OUT
        REAL(pr) :: T,v,deriv
!LOCAL
        REAL(pr) :: rho, delt, phi_r_ddelt, phi_r_dtau,&
&                   phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau
!
        REAL(pr) :: de_dr_T, tau
        rho      = 1_pr  / v
        delt     = 1_pr  / (rho_cr*v)
        tau      = T_cr/T
        phi_r_ddelt = 0_pr
        phi_r_dtau  = 0_pr
        phi_r_dddelt= 0_pr
        phi_r_ddtau = 0_pr
        phi_r_ddeltdtau = 0_pr
!
! 
        CALL helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
&                             phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
!        
        de_dr_T = R * T_cr / rho_cr * phi_r_ddeltdtau


        deriv = de_dr_T


      END SUBROUTINE dedr_T
!
!
END MODULE properties
MODULE non_linear_solvers
!
! It contains algorithms and numerical methods used for the inversion of the
! Span-Wagner EoS, necessary for the evaluation of properties in each node of the
! grid.
! 
! It contains a 2D Newton-Raphson algorithm, a 1D Newton-Raphson algorithm, a
! Brent algorithm and the corresponding functions of which we seek the zeros.
!==============================================================================
!============================================================================== 
!
USE def_constants
USE properties
!USE def_variables, ONLY: vL_psat_spline, vV_psat_spline,&
!                        &uL_psat_spline, uV_psat_spline,&
!                        &Tsat_psat_spline, saturP
!USE Interp_table
IMPLICIT NONE
!
PRIVATE
PUBLIC  New_Rap2D, New_Rap3D, New_Rap1D, BrentRoots
CONTAINS
!
!
!
!===============================================================================
      SUBROUTINE New_Rap2D(MODE, out1_NewRap, out2_NewRap, &
     &           resnorm, Niter, exitflag, in_1, in_2, guess_1, guess_2)
!===============================================================================
!-------------------------------------------------------------------      
!         2D         TWO-PHASE or SINGLE-PHASE
!-------------------------------------------------------------------
!
!  Input :
!  -------
!     MODE              =  1 saturation, 2 to be added, etc. 
!     in_1, in_2        =  Input values (optional, not always needed),
!                          For MODE=1: in_1 is the T_sat
!                          For MODE=2: in_1 is the pressure, in_2 is the internal energy
!     guess_1, guess_2  =  Initial guess
!                          For MODE=1: guess_1 is v_liquid, guess_2 is v_vapor
!                          For MODE=2: guess_1 is the Temperature, guess_2 is the specific volume
!
!  Output :
!  -------
!     resnorm           =  Norm of the "residual vector"
!     Niter             =  Number of iterations
!     exitflag          =  1 "normal exit", < 1 "a problem occurred"
!
!     out1_NewRap, out2_NewRap depend on the MODE used
!
!-----------------------------------------------------------------------
!                                         M. De Lorenzo      07/10/2016
!-----------------------------------------------------------------------
!
!
      IMPLICIT NONE
!
! Global variables
      INTEGER, INTENT(IN)  :: MODE
      INTEGER, INTENT(OUT) :: exitflag, Niter
      REAL(8),INTENT(IN)  :: guess_1, guess_2, in_1, in_2
      REAL(8),INTENT(OUT) :: out1_NewRap, out2_NewRap, resnorm
!
! Local variables                      
      INTEGER              :: n, nx, nf, INFO, MAX_ITER                 
      INTEGER,POINTER      :: IPIV(:)
      REAL(8) ::   x, TOL_X,  TOL_FUN, ALPHA,  MIN_LAMBDA, MAX_LAMBDA,&
     &          Dx_J, lambda, slope,   fffold, lambda_min, fff,        &
     &          fff2, A_l, lambda2, lambda_OLD, aa, bb, discriminant 
      REAL(8), DIMENSION (2,1)  ::  XXX, F, delta, XXX_forw, XXX_back,&
     &       F_forw, F_back, dF, TYPX, dx_star, dx, XXX_old, C_l, aabb  
      REAL(8), DIMENSION (1,2)  ::  g
      REAL(8), DIMENSION (2,2)  ::  J, J0, Jstar, AAA, B_l
      !
      ! ------------- INITIALIZATION ----------
      XXX(1,1) = guess_1 
      XXX(2,1) = guess_2
      !
      !   Options
      !
      TOL_X      = 1.d-20           ! relative max step tolerance
      TOL_FUN    = 1.d-12           ! function tolerance
      MAX_ITER   = 500             ! max number of iterations
      ALPHA      = 1.d-4            ! criteria for decrease
      MIN_LAMBDA = 0.1d0            ! min lambda
      MAX_LAMBDA = 0.5d0 
      TYPX       = abs(XXX)         ! x scaling value, remove zeros
      !
      !
      call F_New_Rap2D (MODE, F, XXX, in_1, in_2)
      !
      ! ---- Jacobian estimation
      !
      Dx_J = 1.d-6         ! finite difference delta
      nx   = 2             ! degrees of freedom
      nf   = 2             ! number of functions
      DO n = 1,nx
         delta(1,1) = 0.d0; delta(2,1)    = 0.d0
         delta(n,1) = delta(n,1) + Dx_J 
         XXX_forw   = XXX + delta 
         XXX_back   = XXX - delta
         call F_New_Rap2D (MODE, F_forw, XXX_forw, in_1, in_2)
         call F_New_Rap2D (MODE, F_back, XXX_back, in_1, in_2)
         dF      = F_forw - F_back   ! delta F
         J(1, n) = dF(1,1)/Dx_J/2.d0 ! derivatives dF/d_n
         J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
      ENDDO
      J0(1,1) = 1.d0 / TYPX(1,1)  ! Jacobian scaling matrix
      J0(1,2) = 1.d0 / TYPX(2,1)
      J0(2,1) = J0(1,1)
      J0(2,2) = J0(1,2)
      Jstar   = J/J0;             ! scale Jacobian
      !
      resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1))
      exitflag = 1
      !
      !--- SOLVER -------------------
      !
      Niter  = 0     ! start counter
      lambda = 1.d0  ! backtracking
      lambda_OLD = lambda
!
      allocate(IPIV(nf))
!           
 1    DO WHILE (((resnorm .GT. TOL_FUN) .OR. (lambda .LT. 1.d0)) &
     &        .AND.  (exitflag >= 0)   .AND. (Niter <= MAX_ITER)) 
               Niter = Niter + 1
              ! 
               IF (lambda==1.d0) THEN       
              ! Newton-Raphson solver
              ! dx_star  = -Jstar\F      calculate Newton step
                 AAA     = -Jstar
                 dx_star = F
                !call PLU decomposition routine from LAPACK
                 call DGETRF( nf, nf,  AAA,nf, IPIV, INFO)
                 call DGETRS('N', nf,1,AAA,nf, IPIV, dx_star,nf,INFO)   
                 dx      = dx_star*TYPX
                 g       = MATMUL(TRANSPOSE(F),Jstar)
                 slope   = g(1,1)*dx_star(1,1) + g(1,2)*dx_star(2,1)
                 fffold  = SUM(F*F)
                 XXX_old = XXX      
                 lambda_min = TOL_X/MAXVAL(ABS(dx)/ABS(XXX_old))
               ENDIF
!      
!        print*, 'LAMBDA = ', lambda, 'resnorm',resnorm
               IF (lambda < lambda_min) THEN
                  exitflag = -2; ! XXX is too close to XXX_OLD 
               !   print*,'XXX is too close to XXX_OLD'
               !ELSEIF any(isnan(dx)) || any(isinf(dx))
               !    exitflag = -1; ! matrix may be singular
               !    STOP
               ENDIF
! 
! XXX at new step  
!     
         XXX = XXX_old + dx*lambda
!        print*, 'resnorm',resnorm
!        print*,'dx*lambda= ',dx*lambda
!        print*,'xxx', XXX
!        print*, 'lambda_min', lambda_min
         call F_New_Rap2D (MODE, F, XXX, in_1, in_2)
         !
         ! ---- Jacobian estimation
         !
         DO n = 1,nx
        delta(1,1)    = 0.d0; delta(2,1)    = 0.d0
        delta(n,1)    = delta(n,1) + Dx_J 
        XXX_forw   = XXX + delta 
        XXX_back   = XXX - delta
          call F_New_Rap2D (MODE, F_forw, XXX_forw, in_1, in_2)
          call F_New_Rap2D (MODE, F_back, XXX_back, in_1, in_2)
        dF      = F_forw - F_back    ! delta F
        J(1, n) = dF(1,1)/Dx_J/2.d0  ! derivatives dF/d_n
        J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
        ENDDO      
        Jstar  = J/J0        ! scale Jacobian
        fff    = SUM(F*F)    ! f to be minimized
!      
! Optimization
!      
          IF (fff > fffold + ALPHA*lambda*slope) THEN
              IF (lambda .eq. 1.d0) THEN
                  lambda = -slope/2.d0/(fff-fffold-slope) ! calculate lambda
              ELSE
                  A_l      =  1.d0/(lambda_OLD - lambda2)
                  B_l(1,1) =  1.d0/lambda_OLD**2.d0
                  B_l(1,2) = -1.d0/lambda2**2.d0
                  B_l(2,1) = -lambda2/lambda_OLD**2.d0
                  B_l(2,2) =  lambda_OLD/lambda2**2.d0
                  C_l(1,1) =  fff-fffold-lambda_OLD*slope
                  C_l(2,1) =  fff2-fffold-lambda2*slope
                  !
                  aabb = A_l* MATMUL(B_l,C_l)
                  aa   = aabb(1,1)
                  bb   = aabb(2,1)
                 IF (aa == 0.d0) THEN
                      lambda = -slope/2.d0/bb;
                 ELSE
                      discriminant = bb**2.d0 - 3.d0*aa*slope;
                      IF (discriminant < 0.d0) THEN
                          lambda = MAX_LAMBDA*lambda_OLD;
                      ELSEIF (bb <= 0.d0) THEN
                          lambda = (-bb + sqrt(discriminant))/3.d0/aa
                      ELSE
                          lambda = -slope/(bb + sqrt(discriminant))
                      ENDIF
           ENDIF
                 lambda = min(lambda,MAX_LAMBDA*lambda_OLD)! minimum step length
              ENDIF      
          ELSE
              lambda = 1.d0; ! fraction of Newton step
          ENDIF      
          IF (lambda < 1.d0) THEN
              lambda2 = lambda_OLD;
              fff2    = fff;                     ! save 2nd most previous value
              lambda  = max(lambda,MIN_LAMBDA*lambda_OLD) ! minimum step length
              GO TO 1
          ENDIF
      !
      !
          resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1))
      !
      ENDDO
      !
      deallocate(IPIV)
      out1_NewRap = XXX(1,1)
      out2_NewRap = XXX(2,1)     
      END SUBROUTINE New_Rap2D
!
!
!
      SUBROUTINE F_New_Rap2D (MODE, F, XXX, in_1, in_2)     
      IMPLICIT NONE 
      INTEGER,  INTENT(IN) :: MODE         
      REAL(8), INTENT(IN) :: in_1, in_2
      REAL(8), DIMENSION (2,1), INTENT(IN)   :: XXX
      REAL(8), DIMENSION (2,1), INTENT(OUT)  :: F
!      REAL(8), DIMENSION (2,1)  :: F_out
      REAL(8) :: F1_MODE, F2_MODE, Helmholtz, T, v, p, e, cv, cp, s, c, &
     &            v_l, p_l, s_l, e_l, g_l, v_v, p_v, s_v, e_v, g_v,&
     &            helmho_v,helmho_l,deriv,dummy1,dummy2,x_out,a_out,entropy,enth
!           
      IF     (MODE .EQ. 1) THEN
! Calculation of the saturation specific volumes of vapor 
! and liquid phase.
! The saturation specific volume is obtained by imposing:
!  p_l = p_v         pressure equality
!  g_l = g_v         Gibbs free enthalpy equality
!
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = in_1
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v) 
!          g_l    = Helmholtz(v_l,T) + p_l*v_l*1e-3_pr      ! kJ / kg
!          g_v    = Helmholtz(v_v,T) + p_v*v_v*1e-3_pr      ! kJ / kg
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
!
      ELSEIF (MODE .EQ. 2) THEN
! Calculation of temperature and specific volume for imposed pressure p
! and specific internal energy, e.
! 
! For this function:
!         in_1     = p
!         in_2     = e
!         XXX(1,1) = T
!         XXX(2,1) = v
!
! 
          T   = XXX(1,1)
          v   = XXX(2,1)
          CALL pressure(T,v,p)
          CALL inter_energy(T,v,e)

!print*, 'T',T,'v',v,'p',p,'e',e
          F(1,1) = (in_1 - p)*1d-6         ! Pa
          F(2,1) = (in_2 - e)*1d-3         ! J/kg
!print*, F(1,1),F(2,1)
!print*, in_1,in_2, p,e
!
!
      ELSEIF (MODE .EQ. 3) THEN
! META liquid: dpdv_T  = 0 and e(t,v) = e_in
! For this function:
!         in_1     = e
!         in_2     = 
!         XXX(1,1) = T
!         XXX(2,1) = v_l
!
! 
          T   = XXX(1,1)
          v_l   = XXX(2,1)
!
        CALL inter_energy(T,v_l,e)
        CALL dpdv_T(T,v_l,deriv)
!
          F(1,1) = deriv * 1e-6_pr
          F(2,1) = (in_1 - e) *1e-3_pr          
       ELSEIF (MODE .EQ. 4) THEN
! META liquid: p  = 0 and e(t,v) = e_in
! For this function:
!         in_1     = e
!         in_2     = 
!         XXX(1,1) = T
!         XXX(2,1) = v_l
!
! 
          T   = XXX(1,1)
          v_l   = XXX(2,1)
!
        CALL inter_energy(T,v_l,e)
        CALL pressure(T,v_l,p)
!
          F(1,1) = p * 1e-6_pr
          F(2,1) = (in_1 - e) *1e-3_pr

!
!
      ELSE
         print*,'MODE of New_Rap2D unknown'
         STOP
      ENDIF
!
      END SUBROUTINE F_New_Rap2D
!

!
!===============================================================================
      SUBROUTINE New_Rap3D(MODE, out1_NewRap, out2_NewRap, out3_NewRap, &
     &           resnorm, Niter, exitflag, in_1,in_2, guess_1, guess_2, guess_3)
!===============================================================================
!
      IMPLICIT NONE
!
! Global variables
      INTEGER, INTENT(IN)  :: MODE
      INTEGER, INTENT(OUT) :: exitflag, Niter
      REAL(pr),INTENT(IN)  :: guess_1, guess_2, guess_3, in_1, in_2!,in_3
      REAL(pr),INTENT(OUT) :: out1_NewRap, out2_NewRap, out3_NewRap, resnorm
!
! Local variables                      
      INTEGER              :: n, nx, nf, INFO, MAX_ITER                 
      INTEGER,POINTER      :: IPIV(:)
      REAL(8) ::   x, TOL_X,  TOL_FUN, ALPHA,  MIN_LAMBDA, MAX_LAMBDA,&
     &          Dx_J, lambda, slope,   fffold, lambda_min, fff,        &
     &          fff2, A_l, lambda2, lambda_OLD, aa, bb, discriminant 
      REAL(8), DIMENSION (3,1)  ::  XXX, F, delta, XXX_forw, XXX_back,&
     &       F_forw, F_back, dF, TYPX, dx_star, dx, XXX_old, C_l, aabb  
      REAL(8), DIMENSION (1,3)  ::  g
      REAL(8), DIMENSION (3,3)  ::  J, J0, Jstar, AAA, B_l
      !
      ! ------------- INITIALIZATION ----------
      XXX(1,1) = guess_1 
      XXX(2,1) = guess_2
      XXX(3,1) = guess_3
      !
      !   Options
      !
      TOL_X      = 1.d-20           ! relative max step tolerance
      TOL_FUN    = 1.d-9           ! function tolerance
      MAX_ITER   = 500             ! max number of iterations
      ALPHA      = 1.d-4            ! criteria for decrease
      MIN_LAMBDA = 0.1d0            ! min lambda
      MAX_LAMBDA = 0.5d0 
      TYPX       = abs(XXX)         ! x scaling value, remove zeros
      !
      !
      call F_New_Rap3D (MODE, F, XXX, in_1,in_2)
      !
      ! ---- Jacobian estimation
      !
      Dx_J = 1.d-6         ! finite difference delta
      nx   = 3             ! degrees of freedom
      nf   = 3             ! number of functions
      DO n = 1,nx
         delta(1,1) = 0.d0; delta(2,1) = 0.d0; delta(3,1) = 0.d0
         delta(n,1) = delta(n,1) + Dx_J 
         XXX_forw   = XXX + delta 
         XXX_back   = XXX - delta
         call F_New_Rap3D (MODE, F_forw, XXX_forw, in_1,in_2)
         call F_New_Rap3D (MODE, F_back, XXX_back, in_1,in_2)
         dF      = F_forw - F_back   ! delta F
         J(1, n) = dF(1,1)/Dx_J/2.d0 ! derivatives dF/d_n
         J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
         J(3, n) = dF(3,1)/Dx_J/2.d0 ! derivatives dF/d_n
      ENDDO
      J0(1,1) = 1.d0 / TYPX(1,1)  ! Jacobian scaling matrix
      J0(1,2) = 1.d0 / TYPX(2,1)
      J0(1,3) = 1.d0 / TYPX(3,1)
      J0(2,1) = J0(1,1)
      J0(2,2) = J0(1,2)
      J0(2,3) = J0(1,3)
      J0(3,1) = J0(1,1)
      J0(3,2) = J0(1,2)
      J0(3,3) = J0(1,3)
      Jstar   = J/J0;             ! scale Jacobian
      !
      resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1)+ F(3,1)*F(3,1))
      exitflag = 1
      !
      !--- SOLVER -------------------
      !
      Niter  = 0     ! start counter
      lambda = 1.d0  ! backtracking
      lambda_OLD = lambda
!
      allocate(IPIV(nf))
!           
 1    DO WHILE (((resnorm .GT. TOL_FUN) .OR. (lambda .LT. 1.d0)) &
     &        .AND.  (exitflag >= 0)   .AND. (Niter <= MAX_ITER)) 
               Niter = Niter + 1
              ! 
               IF (lambda==1.d0) THEN       
              ! Newton-Raphson solver
              ! dx_star  = -Jstar\F      calculate Newton step
                 AAA     = -Jstar
                 dx_star = F
                !call PLU decomposition routine from LAPACK
                 call DGETRF( nf, nf,  AAA,nf, IPIV, INFO)
                 call DGETRS('N', nf,1,AAA,nf, IPIV, dx_star,nf,INFO)   
                 dx      = dx_star*TYPX
                 g       = MATMUL(TRANSPOSE(F),Jstar)
                 slope   = g(1,1)*dx_star(1,1) + g(1,2)*dx_star(2,1) +&
                &          g(1,3)*dx_star(3,1)
                 fffold  = SUM(F*F)
                 XXX_old = XXX      
                 lambda_min = TOL_X/MAXVAL(ABS(dx)/ABS(XXX_old))
               ENDIF
!      
!        print*, 'LAMBDA = ', lambda, 'resnorm',resnorm
               IF (lambda < lambda_min) THEN
                  exitflag = -2; ! XXX is too close to XXX_OLD 
               !   print*,'XXX is too close to XXX_OLD'
               !ELSEIF any(isnan(dx)) || any(isinf(dx))
               !    exitflag = -1; ! matrix may be singular
               !    STOP
               ENDIF
! 
! XXX at new step  
!     
         XXX = XXX_old + dx*lambda
!        print*, 'resnorm',resnorm
!        print*,'dx*lambda= ',dx*lambda
!        print*,'xxx', XXX
!        print*, 'lambda_min', lambda_min
         call F_New_Rap3D (MODE, F, XXX, in_1,in_2)
         !
         ! ---- Jacobian estimation
         !
         DO n = 1,nx
        delta(1,1)    = 0.d0; delta(2,1) = 0.d0; delta(3,1)=0.d0
        delta(n,1)    = delta(n,1) + Dx_J 
        XXX_forw   = XXX + delta 
        XXX_back   = XXX - delta
          call F_New_Rap3D (MODE, F_forw, XXX_forw, in_1,in_2)
          call F_New_Rap3D (MODE, F_back, XXX_back, in_1,in_2)
        dF      = F_forw - F_back    ! delta F
        J(1, n) = dF(1,1)/Dx_J/2.d0  ! derivatives dF/d_n
        J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
        J(3, n) = dF(3,1)/Dx_J/2.d0 ! derivatives dF/d_n
        ENDDO      
        Jstar  = J/J0        ! scale Jacobian
        fff    = SUM(F*F)    ! f to be minimized
!      
! Optimization
!      
          IF (fff > fffold + ALPHA*lambda*slope) THEN
              IF (lambda .eq. 1.d0) THEN
                  lambda = -slope/2.d0/(fff-fffold-slope) ! calculate lambda
              ELSE
                  A_l      =  1.d0/(lambda_OLD - lambda2)
                  B_l(1,1) =  1.d0/lambda_OLD**2.d0
                  B_l(1,2) = -1.d0/lambda2**2.d0
                  B_l(2,1) = -lambda2/lambda_OLD**2.d0
                  B_l(2,2) =  lambda_OLD/lambda2**2.d0
                  C_l(1,1) =  fff-fffold-lambda_OLD*slope
                  C_l(2,1) =  fff2-fffold-lambda2*slope
                  !
                  aabb = A_l* MATMUL(B_l,C_l)
                  aa   = aabb(1,1)
                  bb   = aabb(2,1)
                 IF (aa == 0.d0) THEN
                      lambda = -slope/2.d0/bb;
                 ELSE
                      discriminant = bb**2.d0 - 3.d0*aa*slope;
                      IF (discriminant < 0.d0) THEN
                          lambda = MAX_LAMBDA*lambda_OLD;
                      ELSEIF (bb <= 0.d0) THEN
                          lambda = (-bb + sqrt(discriminant))/3.d0/aa
                      ELSE
                          lambda = -slope/(bb + sqrt(discriminant))
                      ENDIF
           ENDIF
                 lambda = min(lambda,MAX_LAMBDA*lambda_OLD)! minimum step length
              ENDIF      
          ELSE
              lambda = 1.d0; ! fraction of Newton step
          ENDIF      
          IF (lambda < 1.d0) THEN
              lambda2 = lambda_OLD;
              fff2    = fff;                     ! save 2nd most previous value
              lambda  = max(lambda,MIN_LAMBDA*lambda_OLD) ! minimum step length
              GO TO 1
          ENDIF
      !
      !
          resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1) + F(3,1)*F(3,1))
      !
      ENDDO
      !
      deallocate(IPIV)
      out1_NewRap = XXX(1,1)
      out2_NewRap = XXX(2,1)     
      out3_NewRap = XXX(3,1)     
      END SUBROUTINE New_Rap3D
!
!
!
      SUBROUTINE F_New_Rap3D (MODE, F, XXX, in_1,in_2)     
      IMPLICIT NONE 
      INTEGER,  INTENT(IN) :: MODE         
      REAL(pr), INTENT(IN) :: in_1, in_2!, in_3
      REAL(pr), DIMENSION (3,1), INTENT(IN)   :: XXX
      REAL(pr), DIMENSION (3,1), INTENT(OUT)  :: F
      REAL(pr), DIMENSION (3,1)  :: F_out
      REAL(pr) :: F1_MODE, F2_MODE, Helmholtz, T, v, p, e, cv, cp, s, c, &
     &            v_l, p_l, s_l, e_l, g_l, v_v, p_v, s_v, e_v, g_v,&
     &            helmho_v,helmho_l,x,y,z,qual         
!           
      IF (MODE .EQ. 1) THEN
! FOR LL right boundary (liquid saturation line):
!  p_l = p_v         pressure equality
!  g_l = g_v         Gibbs free enthalpy equality
!  el = e            at one interal energy
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)                
          T   = XXX(3,1)
          e = in_1      
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
          CALL inter_energy(T,v_l,e_l)         
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
          F(3,1) = (e_l - e)*1e-3_pr      
!cas test for 3D solver
      ELSEIF (MODE .EQ. 2) THEN
          x=  XXX(1,1)
          y=  XXX(2,1)
          z=  XXX(3,1)
!
          F(1,1) = sin(x)
          F(2,1) = cos(y)
          F(3,1) = z*z*z - 6_pr*z*z + 11_pr*z -6
!
!           
      ELSEIF (MODE .EQ. 3) THEN
!  FOR TP region
!  p=p_l         pressure equality
!  p =p_v        pressure equality
!  g_l = g_v     Gibbs free enthalpy equality
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = XXX(3,1)
          p = in_1
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
!
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (p_v - p)*1e-6_pr
          F(3,1) = (g_l - g_v)*1e-3_pr
      ELSEIF (MODE .EQ. 4) THEN
!  FOR LH right boundary (vapor saturation line)
!  p_l = p_v         pressure equality
!  g_l = g_v         Gibbs free enthalpy equality
!  ev = e            at one interal energy
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = XXX(3,1)
          e = in_1
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
          CALL inter_energy(T,v_v,e_v)
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
          F(3,1) = (e_v - e)*1e-3_pr
!
     ELSEIF (MODE .EQ. 5) THEN
! for a given input couple of values of specific internal energy and
! specific volume, the temperature, vapor specific volume, liquid specific
! volume, are evalued at sauration and the corresponding quality is
! computed. (TP region)
!   (v,e)--> (Vv, Vl, T, x)  
!   F1 = pv = pl
!   F2 = gv = gl
!   F3 = e - x*ev - (1-x)*el
!   x = (v-Vl)/(Vv - Vl)
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = XXX(3,1)
          e = in_1
          v = in_2
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
          CALL inter_energy(T,v_v,e_v)
          CALL inter_energy(T,v_l,e_l)
!         
          qual = (v - v_l)/(v_v-v_l)
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
!
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
          F(3,1) = (e - qual*e_v - (1_pr - qual)*e_l)*1e-3_pr        
!
      ELSE
         print*,'MODE of New_Rap3D unknown'
         STOP
      ENDIF
    END SUBROUTINE F_New_Rap3D
!
!===============================================================================
          SUBROUTINE New_Rap1D(MODE, out_1, out_2, resnorm, Niter,&      
     &                             exitflag, GGG, X0, in_1, out3)
!===============================================================================
!         1D         TWO-PHASE or SINGLE-PHASE
!-------------------------------------------------------------------
!
!  Input :
!  -------
!     MODE        =  it will depend on the used function
!     GGG         =  idem
!     in_1        =  idem
!     in_2        =  idem
!     X0          =  idem
!
!
!  Output :
!  -------
!
!     out_1       =  idem
!     out_2       =  idem
!
!-------------------------------------------------------------------
!                                         M. De Lorenzo      03/2016
!-------------------------------------------------------------------
!
!
      IMPLICIT NONE
!
      INTEGER             ::  MAX_ITER
      INTEGER, INTENT(IN) ::  MODE
      INTEGER, INTENT(OUT) :: exitflag, Niter
      REAL(8), INTENT(IN)   :: GGG, X0, in_1
      REAL(8), INTENT(OUT)  :: out_1, out_2, resnorm, out3
      REAL(8)  ::  TOL_X, TOL_FUN, ALPHA, MIN_LAMBDA, MAX_LAMBDA, Jstar,&
     &  lambda, slope, fffold, lambda_min, fff, fff2, A_l, aa, bb, Dx_J,&
     &  discriminant, lambda2, lambda_OLD, XXX, F, delta, XXX_forw, J0,&
     &  XXX_back, F_forw, F_back, dF, TYPX, dx_star, dx, XXX_old, g, J  
      REAL(8), DIMENSION (2,2)  ::  B_l
      REAL(8), DIMENSION (2,1)  ::  C_l, aabb
!
!
      XXX = X0                        ! Initial value
!
!   Options
!
      TOL_X      = 1d-20            ! relative max step tolerance
      TOL_FUN    = 1d-12            ! function tolerance
      MAX_ITER   = 500              ! max number of iterations
      ALPHA      = 1d-4             ! criteria for decrease
      MIN_LAMBDA = 1d-1             ! min lambda
      MAX_LAMBDA = 5d-1
      TYPX       = abs(XXX)           ! x scaling value, remove zeros
!
! ---- Function F definition
!      F       = GGG_input - GGG
!
      call F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out3)
!
!
! --------- Jacobian estimation-----------------
!
      Dx_J       = 1d-6         ! finite difference delta
      delta      = Dx_J
      XXX_forw   = XXX + delta
      XXX_back   = XXX - delta
      call F_New_Rap1D(MODE, F_forw, out_2, XXX_forw, GGG, in_1, out3)
      call F_New_Rap1D(MODE, F_back, out_2, XXX_back, GGG, in_1, out3)
      dF       = F_forw - F_back    ! delta F
      J        = dF/Dx_J/2d0        ! derivatives dF/d_n
      J0       = 1d0 / TYPX         ! Jacobian scaling factor
      Jstar    = J/J0;              ! scale Jacobian
      resnorm  = abs(F)             ! Norm of residues
      exitflag = 1
!
!
!--- SOLVER -------------------
!
      Niter  = 0
      lambda = 1d0                ! backtracking
      lambda_OLD = lambda
!
!
!
1       DO WHILE ( ((resnorm>TOL_FUN) .OR. (lambda<1d0)) .AND. &
     &             (exitflag>=0) .AND. (Niter<=MAX_ITER))
             Niter = Niter + 1
!
!--------- Newton-Raphson solver
!
             IF (lambda .eq. 1.0d0) THEN
               dx_star = -F/Jstar        ! calculate Newton step
               dx      = dx_star*TYPX
               g       = F*Jstar
               slope   = g*dx_star
               fffold  = F*F  
               XXX_old = XXX
               lambda_min = TOL_X/(ABS(dx)/ABS(XXX_old))
            ENDIF
!
!--------- Check about proximity of XXX and XXX_OLD
!
             IF (lambda < lambda_min) THEN
                exitflag = 2;
                !print*,'XXX is too close to XXX_OLD'
                !EXIT ! OUT NewRap
             ENDIF
!
!--------- Eventually, backtracking of New-Rap step
!
             XXX = XXX_old + dx*lambda
             call F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out3)
!
!--------- Jacobian estimation
!
             XXX_forw   = XXX + delta
             XXX_back   = XXX - delta
             call F_New_Rap1D(MODE, F_forw, out_2, XXX_forw, GGG, in_1,&
     & out3)
             call F_New_Rap1D(MODE, F_back, out_2, XXX_back, GGG, in_1,&
     & out3)
             dF     = F_forw - F_back    ! delta F
             J      = dF/Dx_J/2d0        ! derivatives dF/d_n
             Jstar  = J/J0               ! scale Jacobian
             fff    = F*F                ! f to be minimized
!
!--------- Optimization technique (minimizing fff = SUM(F*F) )
!
             IF (fff > fffold + ALPHA*lambda*slope) THEN
                 IF (lambda .eq. 1d0) THEN
                     lambda = -slope/2d0/(fff-fffold-slope) ! calculate lambda
                 ELSE
                     A_l      =  1d0/(lambda_OLD - lambda2)
                     B_l(1,1) =  1d0/lambda_OLD/lambda_OLD
                     B_l(1,2) = -1d0/lambda2/lambda2
                     B_l(2,1) = -lambda2/lambda_OLD/lambda_OLD
                     B_l(2,2) =  lambda_OLD/lambda2/lambda2
                     C_l(1,1) =  fff-fffold-lambda_OLD*slope
                     C_l(2,1) =  fff2-fffold-lambda2*slope
                     !
                     aabb = A_l* MATMUL(B_l,C_l)
                     aa   = aabb(1,1)
                     bb   = aabb(2,1)
                     IF (aa .EQ. 0.0d0) THEN
                         lambda = -slope/2d0/bb;
                     ELSE
                         discriminant = bb**2d0 - 3d0*aa*slope;
                         IF (discriminant < 0d0) THEN
                             lambda = MAX_LAMBDA*lambda_OLD;
                         ELSEIF (bb <= 0d0) THEN
                             lambda = (-bb + sqrt(discriminant))/3d0/aa
                         ELSE
                             lambda = -slope/(bb + sqrt(discriminant))
                         ENDIF
                     ENDIF
                 lambda = min(lambda,MAX_LAMBDA*lambda_OLD)     ! minimum step length
                 ENDIF
             ELSE
                 lambda = 1d0; ! fraction of Newton step
             ENDIF
             IF (lambda < 1d0) THEN
                 lambda2 = lambda_OLD;
                 fff2    = fff;       ! save 2nd most previous value
                 lambda  = max(lambda,MIN_LAMBDA*lambda_OLD) ! minimum step length
                 GO TO 1
             ENDIF
!
             resnorm = abs(F)
!
      END DO
!
      out_1 = XXX
!
      
      END SUBROUTINE New_Rap1D
!
!
!===============================================================================
      SUBROUTINE F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out_3)
!===============================================================================
          IMPLICIT NONE
          INTEGER, INTENT(IN)  :: MODE
          REAL(8), INTENT(IN)  :: in_1, XXX, GGG
          REAL(8), INTENT(OUT) :: F, out_2,out_3
!
!LOCAL
          INTEGER :: i,j
          REAL(8) :: temp, e, v
          REAL(8) :: delta_p,press,e_l,e_v,V_v,V_l,qual 
          
          IF (MODE .EQ. 1) THEN
! (v,e) --> T: v=in_1, e=GGG, T=XXX
                v = in_1
                temp = XXX
!                
                CALL inter_energy(temp, v, e)
!                
                F = (e - GGG) * 1e-3_pr
                out_2 = 0.0_pr
                out_3 = 0.0_pr
!
!        
        ELSEIF (MODE .EQ. 2) THEN
! In two-phase region, (e,v) --> (psat,x,Tsat) 
!       
        press = XXX
        v = in_1
        e = GGG 
        CALL satprop(3, press, temp, v_v, v_l, e_v, e_l)

!        print*, 'iter process',v,v_l, v_v
        out_3 = temp 
        qual = (v - v_l)/(v_v-v_l)
        out_2 = qual
        F = (e - qual*e_v - (1_pr - qual)*e_l) * 1e-3_pr
!
!       
        ELSEIF (MODE .EQ. 3) THEN
        v     = XXX
        temp  = in_1 
        CALL pressure(temp,v,press)
        F = (press - GGG) * 1e-6_pr
              
        ELSE
                print*,'MODE of New_Rap1D unknown'
                STOP
          ENDIF
!
      END SUBROUTINE F_New_Rap1D

!=======================================================================================
!
SUBROUTINE BrentRoots(MODE, out_1, out_2, residue, Niter, GGG, lower, upper, in_1, in_2)
!
!=======================================================================================
!
      IMPLICIT NONE
      INTEGER, INTENT(IN)  :: MODE
      INTEGER, INTENT(OUT) :: Niter
      REAL(8), INTENT(IN)  :: lower, upper, GGG, in_1, in_2
      REAL(8), INTENT(OUT) :: out_1, out_2, residue

      INTEGER              :: done
      REAL(8), PARAMETER   :: FPP      = 1d-16 ! floating-point precision
      REAL(8), PARAMETER   :: MAX_ITER = 2d2   ! maximum allowed number of iterations
      REAL(8), PARAMETER   :: nearzero = 1d-16
      REAL(8) :: TOL, AA, BB, CC, DD, EE, FA, FB, FC, xm, PP, SS, QQ, RR,&
&                Tol1, Root, Minimum

      TOL    = 1d-12
      done   = 0
      Niter  = 0
!
      AA = lower
      BB = upper
      CALL F_Brent(MODE, FA, out_2, AA, GGG, in_1, in_2)
      IF (abs(FA) .LT. TOL) THEN
       out_1 = AA
       RETURN
      ENDIF
!
      CALL F_Brent(MODE, FB, out_2, BB, GGG, in_1, in_2)
      IF (abs(FB) .LT. TOL) THEN
       out_1 = BB
       RETURN
      ENDIF
!
! Check if root is bracketed
      IF (((FA .GT. 0d0) .AND. (FB .GT. 0d0)) .OR. ((FA .LT. 0d0) .AND.&
     & (FB .LT. 0d0))) THEN
       print*, 'ERROR: Root is not bracketed in MODE', MODE
       STOP
      ELSE
       FC = FB
       DO WHILE ((done .EQ. 0) .AND. (Niter .LT. MAX_ITER))
                Niter =  Niter + 1
!
                 IF (((FC .GT. 0d0) .AND. (FB .GT. 0d0)) .OR.&
     &                        ((FC .LT. 0d0) .AND. (FB .LT. 0d0))) THEN
                 ! rename AA, BB, CC and adjust bounding interval DD
                    CC = AA
                    FC = FA
                    DD = BB - AA
                    EE = DD
                 ENDIF
                 IF (abs(FC) .LT. abs(FB)) THEN
                    AA = BB
                    BB = CC
                    CC = AA
                    FA = FB
                    FB = FC
                    FC = FA
                 ENDIF
                 Tol1 = 2d0 * FPP * abs(BB) + 0.5d0 * TOL  ! convergence check
                 xm   = 0.5d0 * (CC - BB)
                 IF((abs(xm) .LE.Tol1) .OR. (abs(FA) .LT.nearzero)) THEN
                 ! a root has been found
                     Root        = BB
                     done        = 1
                     CALL F_Brent(MODE, residue, out_2,BB,GGG,in_1,in_2)
                 ELSE
                     IF ((abs(EE) .GE. Tol1) .AND.&
     &                                 (abs(FA) .GT. abs(FB))) THEN
                         SS = FB / FA  ! attempt inverse quadratic function
                         IF (abs(AA - CC) .LT. nearzero) THEN
                             PP = 2d0 * xm * SS
                             QQ = 1d0 - SS
                         ELSE
                             QQ = FA / FC
                             RR = FB / FC
                             PP = SS * (2d0 * xm * QQ * (QQ - RR) -&
     &                                           (BB- AA) * (RR - 1d0))
                             QQ = (QQ - 1d0) * (RR - 1d0) * (SS - 1d0)
                         ENDIF
                         IF (PP .GT. nearzero) THEN
                             QQ = -QQ
                         ENDIF
                         PP = abs(PP)
                         ! Evaluation of the minimum
                         IF ((3d0 * xm * QQ - abs(Tol1 * QQ)) .LT.&
     &                                             (abs(EE * QQ))) THEN
                            Minimum = 3d0 * xm * QQ - abs(Tol1 * QQ)
                         ELSE
                            Minimum = abs(EE * QQ)
                         ENDIF
!
                         IF ((2d0 * PP) .LT. Minimum) THEN
                         ! accept interpolation
                             EE = DD
                             DD = PP / QQ
                         ELSE
                         ! interpolation failed, use bisection
                             DD = xm
                             EE = DD
                         ENDIF
                     ELSE
                     ! bounds decreasing too slowly, use bisection
                         DD = xm
                         EE = DD
                     ENDIF
                     AA = BB  ! move last best guess to AA
                     FA = FB
                     IF (abs(DD) .GT. Tol1) THEN
                     ! evaluate new trial root
                         BB = BB + DD
                     ELSE
                         IF (xm .GT. 0d0) THEN
                             BB = BB + abs(Tol1)
                         ELSE
                             BB = BB - abs(Tol1)
                         ENDIF
                     ENDIF
                     CALL F_Brent(MODE, FB, out_2, BB, GGG, in_1, in_2)
                     IF (Niter .GT. MAX_ITER) THEN
                        print*, 'Max N iteration exceeded in Brent'
                        STOP
                     ENDIF
                 ENDIF
       END DO
      ENDIF
!
      out_1 = Root
!
END SUBROUTINE BrentRoots
!
!
!===============================================================================
      SUBROUTINE F_Brent(MODE, F, out_2, XXX, GGG, in_1, in_2)
!===============================================================================
          IMPLICIT NONE
          INTEGER, INTENT(IN)  :: MODE
          REAL(8), INTENT(IN)  :: XXX, GGG, in_1, in_2
          REAL(8), INTENT(OUT) :: F, out_2
          REAL(8)              :: temp, v_v, v_l, e_v, e_l,e,press,v,qual


    IF (MODE .EQ. 1) THEN
!
! In two-phase region, (e,v) --> (psat,x,Tsat)        
        press = XXX
        v = in_1
        e = GGG
        CALL satprop(3, press, temp, v_v, v_l, e_v, e_l)

!        print*, 'iter process',v,v_l, v_v
        out_2 = temp
        qual = (v - v_l)/(v_v-v_l)
        F = (e - qual*e_v - (1_pr - qual)*e_l) * 1e-3_pr
!
!
 
    ELSE
             STOP 'MODE of BrentRoots unknown'
    ENDIF
!
     END SUBROUTINE F_Brent
!
!
!
!
!
!
!
END MODULE non_linear_solvers
!========================================================================
!@ The Module contains the routine to help construct the grid.
!
!@ polyfit: compute the coefficients for the construction of splines.
!  Max_point: compute the point on the sautration line with maximun e
!  corner_A, corner_B, corner_c: compute some points at the intersection
!  between domains.
!=======================================================================
!
!
MODULE grid_functions

     USE def_constants
     USE def_variables
     USE non_linear_solvers
     USE properties
!
      IMPLICIT NONE
!
     PRIVATE
!
     PUBLIC   polyfit, Max_point,&  
&               corner_A, corner_B, corner_C, corner_D, corner_E
!
       CONTAINS
!
! ===================================================================
!
!                              polyfit 
!
! ===================================================================
      SUBROUTINE polyfit(p,x,y,N)
!POLYFIT Fit polynomial to data.
!   P = POLYFIT(X,Y,N) finds the coefficients of a polynomial P(X) of
!   degree N that fits the data Y best in a least-squares sense. P is a
!   row vector of length N+1 containing the polynomial coefficients in
!   descending powers, P(1)*X^N + P(2)*X^(N-1) +...+ P(N)*X + P(N+1).
!
!   [P,S] = POLYFIT(X,Y,N) returns the polynomial coefficients P and a
!   structure S for use with POLYVAL to obtain error estimates for
!   predictions.  S contains fields for the triangular factor (R) from a
!   QR
!   decomposition of the Vandermonde matrix of X, the degrees of freedom
!   (df), and the norm of the residuals (normr).  If the data Y are
!   random,
!   an estimate of the covariance matrix of P is
!   (Rinv*Rinv')*normr^2/df,
!   where Rinv is the inverse of R.
!
!   [P,S,MU] = POLYFIT(X,Y,N) finds the coefficients of a polynomial in
!   XHAT = (X-MU(1))/MU(2) where MU(1) = MEAN(X) and MU(2) = STD(X).
!   This
!   centering and scaling transformation improves the numerical
!   properties
!   of both the polynomial and the fitting algorithm.
!
!   Warning messages result if N is >= length(X), if X has repeated, or
!   nearly repeated, points, or if X might need centering and scaling.
!
        INTEGER, INTENT(IN)  ::  N
        INTEGER           ::  i, j, INFO
        INTEGER,allocatable   ::  IPIV(:)
        REAL(pr), DIMENSION (N+1), INTENT(OUT)     ::  p
        REAL(pr), DIMENSION (N+1), INTENT(IN)      ::  x, y
        REAL(pr), DIMENSION (N+1)     ::  TAU, b
        REAL(pr), DIMENSION (N+1,N+1) ::  Q, WORK, V, QR, R

        IF (size(x) .NE. size(y)) THEN
            print*, 'polyfit: XYSizeMismatch'
        ENDIF

!if nargout > 2
!   mu = [mean(x); std(x)];
!   x = (x - mu(1))/mu(2);
!end

! Construct Vandermonde matrix.
        V         = 0_pr
        V(:, N+1) = 1_pr
        DO j = N,1,-1
           V(:,j) = x*V(:,j+1);
        ENDDO
!
! QR factorization
!
        QR = V
         CALL DGEQRF( N+1, N+1, QR, N+1, TAU, WORK, N+1, INFO)
        IF (INFO .NE. 0) STOP 'ERROR in DGEQRF'
! getting R from QR
        R = 0_pr
        DO I=1,N+1
            R(I,I:N+1) = QR(I,I:N+1)
        ENDDO
! getting Q from QR
        Q = 0_pr
        DO I=1,N+1
        Q(I,I) = 1_pr
        ENDDO
         CALL DORMQR('L','N', N+1, N+1, N+1, QR, N+1, TAU, Q, N+1, WORK, N+1,INFO)
        IF (INFO .NE. 0) STOP 'ERROR in DORMQR'
!
! solving linear system to get coefficients
!
        b = MATMUL(TRANSPOSE(Q),y)
!
! PLU factorization of matrix
!
        allocate(IPIV(N+1))
! maybe not needed because R is triangular
         CALL DGETRF(N+1, N+1, R, N+1, IPIV, INFO)
        IF (INFO .NE. 0) STOP 'ERROR in DGETRF'
!

! Solving the system factorized
!
        p = b
         CALL DGETRS('N' , N+1, 1, R, N+1, IPIV, p, N+1, INFO)
        deallocate(IPIV)
!
      END SUBROUTINE polyfit
!
!
!
!
!
!
!
!===============================================================================
      SUBROUTINE corner_A()
!===============================================================================
!
! It is necessary to evaluate the properties of the point A on the Pmax isobar
! line at the intersection between the LL and the LH domains;
!
!
!
! Declaration of variables
        INTEGER            :: N, flag
        REAL(pr) :: p_corner_A, T_guess, v_guess, u_corner_A, res
!
!
        p_corner_A   = p_max    ! MPa
        u_corner_A   = e_cr  ! kJ/kg
        T_guess      = 319_pr          ! K ???
        v_guess      = 1.9e-3_pr       ! m3/kg
!
!
        call New_Rap2D(2, T_corner_A, v_corner_A, res, N, flag, p_corner_A, u_corner_A, T_guess, v_guess)
        call New_Rap2D(2, T_corner_A, v_corner_A, res, N, flag, p_corner_A, u_corner_A, T_corner_A, v_corner_A)
        call New_Rap2D(2, T_corner_A, v_corner_A, res, N, flag, p_corner_A, u_corner_A, T_corner_A, v_corner_A)
!      
      END SUBROUTINE corner_A
!
!
!
!===============================================================================
      SUBROUTINE corner_B()
!===============================================================================
!
! It is necessary to evaluate the properties of the point B on the Pmax isobar
! line at the intersection between the LH and HT domains;
!
! Declaration of variables
        INTEGER            :: N, flag
        REAL(pr)   :: p_corner_B, T_guess, v_guess, u_corner_B, res
!
!
        p_corner_B   = p_max        ! Pa
        u_corner_B   = e_umax       ! J/kg
        T_guess      = 336.94_pr    ! K
        v_guess      = 3.69e-3_pr   ! m3/kg
!
      CALL New_Rap2D(2, T_corner_B, v_corner_B, res, N, flag, p_corner_B,u_corner_B, T_guess, v_guess)
      CALL New_Rap2D(2, T_corner_B, v_corner_B, res, N, flag, p_corner_B,u_corner_B, T_corner_B, v_corner_B)
      CALL New_Rap2D(2, T_corner_B, v_corner_B, res, N, flag, p_corner_B,u_corner_B, T_corner_B, v_corner_B)
! 
!
     END SUBROUTINE corner_B
!
!
!
!===============================================================================
      SUBROUTINE corner_C()
!===============================================================================
!
! It is necessary to evaluate the properties on the Pmin isobar line at the
! intersection between R and HT domains;
!
! Declaration of variables
        INTEGER   :: N, flag
        REAL(pr)   :: p_corner_C, T_guess, v_guess, u_corner_C, res
!
!
        p_corner_C   = p_tri  ! Pa
        u_corner_C   = e_umax  ! J/kg
        v_guess      = 7.6597e-2_pr  ! K
        T_guess      = 225.553  ! m3/kg
!
      CALL New_Rap2D(2, T_corner_C, v_corner_C, res, N, flag, p_corner_C,u_corner_C, T_guess, v_guess)
      CALL New_Rap2D(2, T_corner_C, v_corner_C, res, N, flag, p_corner_C,u_corner_C, T_corner_C, v_corner_C)
      CALL New_Rap2D(2, T_corner_C, v_corner_C, res, N, flag, p_corner_C,u_corner_C, T_corner_C, v_corner_C)



      END SUBROUTINE corner_C
!
!
!
!
!===============================================================================
      SUBROUTINE corner_D()
!===============================================================================
!
!         USE saturation, ONLY: saturation_curve
         REAL(8)   :: p_corner_D, v_corner_D, T_corner_D, u_corner_D
         REAL(8)   :: press,delta_p, e_l,e_v,v_v,v_l,temp,qual
         integer   :: i,j
!
         p_corner_D = P_tri
         u_corner_D = e_cr 
!
!       CALL saturation_curve()
        press = p_corner_D
        delta_p = saturP(2) - saturP(1)
        i = INT((press - saturP(1))/delta_p) + 1
!
        print*, press,delta_p,i,p_corner_D,u_corner_D 
        e_l = 0_pr
        e_v = 0_pr
        v_l = 0_pr
        v_v = 0_pr
        temp = 0_pr
!
        DO j = 1, ord_spline + 1
        e_l = e_l + uL_psat_spline(ord_spline+2-j,i) * press**(j-1)
        e_v = e_v + uV_psat_spline(ord_spline+2-j,i) * press**(j-1)
        v_l = v_l + vL_psat_spline(ord_spline+2-j,i) * press**(j-1)
        v_v = v_v + vV_psat_spline(ord_spline+2-j,i) * press**(j-1)
        temp = temp + Tsat_psat_spline(ord_spline+2-j,i) * press**(j-1)
!
        ENDDO
        print*, e_v,e_l,v_v,v_l
        qual = (u_corner_D - e_l)/(e_v - e_l)
        v_corner_D = qual*v_v + (1_pr-qual)*v_l
        print*, 'v',v_corner_D, 'x',qual,temp 
!
      END SUBROUTINE corner_D
!
!
!
!===============================================================================
      SUBROUTINE corner_E()
!===============================================================================
!
!         USE saturation, ONLY: saturation_curve
         REAL(8)   :: p_corner_E, v_corner_E, T_corner_E, u_corner_E
         REAL(8)   :: pguess,vlguess,vvguess,Tguess,in_2,res
         REAL(8)   :: Tsat,vv,vl
         integer   :: Niter, flag
         REAL(8)   :: press,delta_p, e_l,e_v,v_v,v_l,temp,qual
         integer   :: i,j
!
         pguess = 6d6
         u_corner_E = e_tri_R
         vlguess    = 0.9d-3
         vvguess    = 1.0475d-2
         Tguess     = 255d0 


         CALL New_Rap3D(4,vl,vv,Tsat,&
              & res, Niter, flag, u_corner_E,in_2,&
              & vlguess,vvguess,Tguess) 
     
      print*,'RES', res
      print*, 'vv',vv,'vl',vl,'T',Tsat
      print*, 'vvguess',vvguess,'vlguess',vlguess,'Tguess',Tguess

!
       CALL pressure(Tsat,vv,press)
!       CALL saturation_curve()
      print*, 'pressure', press
        delta_p = saturP(2) - saturP(1)
        i = INT((press - saturP(1))/delta_p) + 1
!
!        print*, press,delta_p,i,p_corner_D,u_corner_D
        e_l = 0_pr
        e_v = 0_pr
        v_l = 0_pr
        v_v = 0_pr
        temp = 0_pr
!
        DO j = 1, ord_spline + 1
        e_l = e_l + uL_psat_spline(ord_spline+2-j,i) * press**(j-1)
        e_v = e_v + uV_psat_spline(ord_spline+2-j,i) * press**(j-1)
        v_l = v_l + vL_psat_spline(ord_spline+2-j,i) * press**(j-1)
        v_v = v_v + vV_psat_spline(ord_spline+2-j,i) * press**(j-1)
        temp = temp + Tsat_psat_spline(ord_spline+2-j,i) * press**(j-1)
!
        ENDDO
        print*,'spline', e_v,e_l,v_v,v_l,temp
!
      END SUBROUTINE corner_E

!
!===============================================================================
      SUBROUTINE Max_point(u_max, v_umax, T_umax, p_umax, c_umax)
!===============================================================================
! Compute the maximum internal enregy at the saturation line. The solutions
! are very sensible to the initial guesses, so the domaine of the computaion is
! limited from 236K to 268K at saturation line. Once the maximum is found, it is
! considered as a constant point as same as critial point and triple point.
!-------------------------------------------------------------------------------
! 
! Global variables
        REAL(pr), INTENT(OUT)  :: T_umax, u_max, v_umax, p_umax, c_umax
!
! Local variables
        INTEGER  :: N_iter, Niter, exitflag
        REAL(pr)  :: TOL, tau, deltaK, T_right, T_left, &
        &   s, T_c, T_d, p, v, u_c, u_d, u_left, u_right, &
        &   guess_1_c, guess_2_c, v_l_c, v_v_c, resnorm_c, resnorm_d, in_2,&
        &   guess_1_d, guess_2_d, press, sound, energy, v_left,&
        &   v_right, v_l_d, v_v_d
!
!----------------------------------------------------------------------------
! EVALUATION OF THE MAXIMUM POINT USING GSS (Golden Section Search)
! ALGORITHM
!----------------------------------------------------------------------------
!
        tau = 2_pr/(1_pr + 5_pr**(0.5_pr)) ! Golden ratio for the GSS
!        
!        guess_1_c = 1_pr / rho_cr - tau*(1_pr/rho_cr - 1_pr/rho_tri_L)
!        guess_2_c = 1_pr / rho_cr + tau*(1_pr/rho_tri_R - 1_pr/rho_cr)
!        guess_1_d = 1_pr / rho_tri_L + tau*(1_pr/rho_cr - 1_pr/rho_tri_L)
!        guess_1_d = 1_pr / rho_tri_L 
!        guess_2_d = 1_pr / rho_cr + 0.2_pr*(1_pr/rho_tri_R - 1_pr/rho_cr)
!
!        
! 
        in_2 = 0_pr
!
!         
!
        TOL = 1e-12_pr                 ! Tolerance
        N_iter = 0
!
        deltaK  = 1_pr               ! for the definition of the initial extremes
        T_right = 236_pr+ deltaK
        T_left  = 268_pr - deltaK
!
        guess_1_c = 1_pr/1105.12_pr
        guess_2_c = 1_pr/28.935_pr
        guess_1_d = 1_pr/957.04_pr
        guess_2_d = 1_pr/82.965_pr
!
        DO WHILE (abs(T_right - T_left) .GT. TOL)
!         do while (N_iter < 10) 
          N_iter = N_iter + 1
          s      = tau * (T_right - T_left)
! Two additional points are necessary
          T_c = T_left + s
          T_d = T_right - s
! Evaluation of internal energy in c and d
! Iterative routine in the iterative routine, cost!!
!
        CALL New_Rap2D(1, v_l_c, v_v_c, resnorm_c, Niter, exitflag, T_c, in_2, guess_1_c, guess_2_c)
        CALL inter_energy(T_c,v_v_c,energy)
!       
          u_c = energy
!print*, "temp",T_c,"vl_c",v_l_c,"vv_c",v_v_c,"res_c",resnorm_c,"N",Niter                     
!
        CALL New_Rap2D(1, v_l_d, v_v_d, resnorm_d, Niter, exitflag, T_d, in_2, guess_1_d, guess_2_d)
        CALL inter_energy(T_d,v_v_d,energy)
!print*, "temp",T_d,"vl_d",v_l_d,"vv_d",v_v_d,"res_d",resnorm_d,"N",Niter                      
!       
          u_d = energy
!
          IF (u_d .LT. u_c) THEN
              T_left  = T_d
              v_left = v_v_d
              T_right = T_right
              guess_1_d = v_l_c
              guess_2_d = v_left             
!              guess_1_c = v_l_d + tau*(1_pr/rho_tri_L - v_l_d)
!              guess_2_c = v_v_d + tau*(1_pr/rho_tri_R - v_v_d)
          ELSE
              T_left  = T_left
              T_right = T_c
              v_right = v_v_c
                guess_1_c = v_l_d
                guess_2_c = v_right
!              guess_1_d = v_l_c + tau*(1_pr/rho_cr - v_l_c)
!              guess_2_d = v_v_c + tau*(1_pr/rho_cr - v_v_c )
          ENDIF
!print*, N_iter,"res",resnorm_c,resnorm_d, abs(T_right-T_left)/TOL
!print*, "Tleft",T_left,"rho_left",1_pr/v_left
!print*, "Tright",T_right,"rho_right",1_pr/v_right
!print*,"-----------------------------------"
!print*," "
        ENDDO   
! once that the loop ends, the range is sufficiently small; so it is possible to evaluate 
! in which point the maximum is and what is the value of the maximum itself
!
     CALL inter_energy(T_left,v_left,energy)
        u_left = energy
!
     CALL inter_energy(T_right,v_right,energy)
        u_right = energy
!
        IF (u_left .LT. u_right) THEN
            T_umax = T_right      ! K
            u_max  = u_right      ! J/kg
            v_umax = v_right
        ELSE
            T_umax = T_left       ! K
            u_max  = u_left       ! J/kg
            v_umax = v_left
        ENDIF
!
!
        print*, v_l_c
        print*, v_l_d
        CALL pressure(T_umax, v_umax, press)
        p_umax = press   ! Pa
!
        CALL sound_speed(T_umax, v_umax, sound)
        c_umax = sound
!
      END SUBROUTINE Max_point
!
!
END MODULE grid_functions
! ===================================================================
!
!                      Saturation_Curve 
!
! ===================================================================
! This subroutine create a grid in the 2-phase region by discretizing P_sat
! from P_tri to P_crit to obtain a table of the saturation properties:
!
!                 P_sat, V_v, V_l, e_v, e_l, T_sat 
!
! The spline coefficients are also computed, so for given values of 
! saturation pressure, coefficients of spline are ble to express 
!                   u(p_sat), v(p_sat) , T(p_sat)
!
! ===================================================================
MODULE saturation
!
     USE def_constants, ONLY: pr, ord_spline, P_cr,P_tri, NNN_TP, NNN_sat_TP,&
&                             rho_tri_L, rho_tri_R, T_tri,e_cr,NNN_TP2, NNN_sat_TP2,&
&                             rho_cr, T_cr,e_tri_L,e_tri_R
     USE def_variables, ONLY: saturP, saturP_sat, vL_psat_spline, vV_psat_spline,&
&                             uL_psat_spline, uV_psat_spline, Tsat_psat_spline,  &
&                             saturP2, saturP_sat2, vL_psat_spline2, vV_psat_spline2,&
&                             uL_psat_spline2, uV_psat_spline2, Tsat_psat_spline2
     USE non_linear_solvers, ONLY: New_Rap3D
     USE properties, ONLY: inter_energy
     USE grid_functions, ONLY: polyfit

     PRIVATE
     PUBLIC  saturation_curve, sat_curve
     CONTAINS     
!========================================================================
!
     SUBROUTINE saturation_curve()
!
!========================================================================       
        IMPLICIT NONE        
!
        INTEGER  :: i, j, exitflag,Niter
!
        REAL(pr)  :: delta, delta_sat,v_v,v_l,Tsat,u_l,u_v,&
 &                   resnorm, guess1,guess2,guess3,in_2
!
        REAL(pr), DIMENSION (NNN_sat_TP) :: vL, vV, uL, uV,saturT
!
!
!
        delta      = (P_cr - P_tri) / (NNN_TP-1)
        saturP     = P_tri + (/(i*delta, i=0, NNN_TP-1)/)
        delta_sat  = (P_cr - P_tri) / (NNN_sat_TP-1)
        saturP_sat = P_tri + (/(i*delta_sat, i=0,NNN_sat_TP-1)/)
!
! points on saturation curve 
!
        guess1 = 1_pr/rho_tri_L
        guess2 = 1_pr/rho_tri_R
        guess3 = T_tri
!
        DO i = 1, NNN_sat_TP-1

         CALL New_Rap3D(3,v_l , v_v, Tsat, &
     &   resnorm, Niter, exitflag, saturP_sat(i),in_2, guess1, guess2,guess3)
        
        IF (resnorm > 1e-7_pr) THEN
        print*, "saturation curve", resnorm, i
        STOP
        ENDIF
!
!        print*, v_l,v_v
!        print*, u_l,u_v
!        print*," "
         CALL inter_energy(Tsat,v_v,u_v)
         CALL inter_energy(Tsat,v_l,u_l)
           vL(i)     = v_l
           vV(i)     = v_v
           uL(i)     = u_l
           uV(i)     = u_v
           saturT(i) = Tsat
!
           guess1 = v_l
           guess2 = v_v
           guess3 = Tsat
        ENDDO
!
        vL(NNN_sat_TP)     = 1_pr/rho_cr
        vV(NNN_sat_TP)     = 1_pr/rho_cr
        uL(NNN_sat_TP)     = e_cr
        uV(NNN_sat_TP)     = e_cr
        saturT(NNN_sat_TP) = T_cr
! intervals on saturation curve
!
        DO i = 1, NNN_TP-1
           j = 3 * (i-1) + 1
             CALL polyfit(vL_psat_spline(:,i), saturP_sat (j:j+3), vL(j:j+3),ord_spline)
             CALL polyfit(vV_psat_spline(:,i), saturP_sat (j:j+3), vV(j:j+3),ord_spline)
             CALL polyfit(uL_psat_spline(:,i), saturP_sat (j:j+3), uL(j:j+3),ord_spline)
             CALL polyfit(Tsat_psat_spline(:,i), saturP_sat(j:j+3),saturT(j:j+3), ord_spline)
             CALL polyfit(uV_psat_spline(:,i), saturP_sat (j:j+3), uV(j:j+3),ord_spline)
        ENDDO
!print*,'-------------------------------------------------------------------------'
!print*,'           construction for saturation curve with 3e order spline        '
!print*,'-------------------------------------------------------------------------'
!
!
     END SUBROUTINE saturation_curve
!
!===================================================================================
!
     SUBROUTINE sat_curve()
!
!===================================================================================       
        IMPLICIT NONE
!
        INTEGER  :: i, j, exitflag,Niter
!
        REAL(pr)  :: delta, delta_sat,v_v,v_l,Tsat,u_l,u_v,&
 &                   resnorm, guess1,guess2,guess3,in_2
!
        REAL(pr), DIMENSION (NNN_sat_TP2) :: vL, vV, uL, uV,saturT
!
!
!
        delta      = (P_cr - P_tri) / (NNN_TP2-1)
        saturP2     = P_tri + (/(i*delta, i=0, NNN_TP2-1)/)
        delta_sat  = (P_cr - P_tri) / (NNN_sat_TP2-1)
        saturP_sat2 = P_tri + (/(i*delta_sat, i=0,NNN_sat_TP2-1)/)
!
! points on saturation curve 
!
        guess1 = 1_pr/rho_tri_L
        guess2 = 1_pr/rho_tri_R
        guess3 = T_tri
!
        DO i = 2, NNN_sat_TP2-1

         CALL New_Rap3D(3,v_l , v_v, Tsat, &
     &   resnorm, Niter, exitflag, saturP_sat2(i),in_2, guess1, guess2,guess3)

        IF (resnorm > 1e-12_pr) THEN
        print*, "sat  curve", resnorm, i, Niter
        STOP
        ENDIF
!
!        print*, v_l,v_v
!        print*, u_l,u_v
!        print*," "
         CALL inter_energy(Tsat,v_v,u_v)
         CALL inter_energy(Tsat,v_l,u_l)
           vL(i)     = v_l
           vV(i)     = v_v
           uL(i)     = u_l
           uV(i)     = u_v
           saturT(i) = Tsat
!
           guess1 = v_l
           guess2 = v_v
           guess3 = Tsat
        ENDDO
!
        vL(NNN_sat_TP2)     = 1_pr/rho_cr
        vV(NNN_sat_TP2)     = 1_pr/rho_cr
        uL(NNN_sat_TP2)     = e_cr
        uV(NNN_sat_TP2)     = e_cr
        saturT(NNN_sat_TP2) = T_cr
!
        vL(1)     = 1_pr/rho_tri_L
        vV(1)     = 1_pr/rho_tri_R
        uL(1)     = e_tri_L
        uV(1)     = e_tri_R
        saturT(1) = T_tri

! intervals on saturation curve
!
        DO i = 1, NNN_TP2-1
           j = 5 * (i-1) + 1
             CALL polyfit(vL_psat_spline2(:,i),   saturP_sat2 (j:j+5), vL(j:j+5),     5)
             CALL polyfit(vV_psat_spline2(:,i),   saturP_sat2 (j:j+5), vV(j:j+5),     5)
             CALL polyfit(uL_psat_spline2(:,i),   saturP_sat2 (j:j+5), uL(j:j+5),     5)
             CALL polyfit(Tsat_psat_spline2(:,i), saturP_sat2 (j:j+5), saturT(j:j+5), 5)
             CALL polyfit(uV_psat_spline2(:,i),   saturP_sat2 (j:j+5), uV(j:j+5),     5)
        ENDDO
!print*,'-------------------------------------------------------------------------'
!print*,'construction for saturation curve with 5e order spline                   '
!print*,'-------------------------------------------------------------------------'
!
!
     END SUBROUTINE sat_curve
!
!=================================================================================
!     
!     SUBROUTINE satprop(mode, psat, Tsat, vvsat, vlsat, uvsat, ulsat)
!
!=================================================================================
!      IMPLICIT NONE
!!
!      INTEGER  :: i, j, j_sat
!!
!      REAL(pr), INTENT(in)  :: psat
!      INTEGER , INTENT(in)  :: mode
!!
!      REAL(pr), INTENT(out) :: Tsat, vvsat,vlsat,uvsat,ulsat
!!
!      REAL(pr) :: delta, pp, ratio, c_out, a_out, x_out, v_in, du_dp_x, dv_dp_x, temp
!      REAL(pr) :: duL_dp, duV_dp, dvL_dp, dvV_dp 
!      REAL(pr) :: vL, uL, vV, uV
!
!
!use 3e order spline
!
!      IF (mode == 3) THEN 
!!
!       delta = saturP(2) - saturP(1)
!       j_sat = INT((psat  - saturP(1))/delta) + 1
!!
!!##computing derivatives
!!
!       duL_dp = 0_pr;  duV_dp = 0_pr;  dvL_dp = 0_pr;  dvV_dp = 0_pr
!       DO i = 1, ord_spline
!          pp      = psat**(ord_spline - i)
!          duL_dp  = duL_dp + (ord_spline+1-i) * uL_psat_spline(i,j_sat) *pp
!          duV_dp  = duV_dp + (ord_spline+1-i) * uV_psat_spline(i,j_sat) *pp
!          dvL_dp  = dvL_dp + (ord_spline+1-i) * vL_psat_spline(i,j_sat) *pp
!          dvV_dp  = dvV_dp + (ord_spline+1-i) * vV_psat_spline(i,j_sat) *pp
!       ENDDO
!
!##computing saturation quantities
!
!       vL = 0_pr; uL = 0_pr;  vV = 0_pr;  uV = 0_pr; temp = 0_pr
!       DO i = 1, ord_spline+1
!          pp = psat**(i-1)
!          vL   = vL  + vL_psat_spline  (ord_spline+2-i, j_sat) * pp
!          uL   = uL  + uL_psat_spline  (ord_spline+2-i, j_sat) * pp
!          vV   = vV  + vV_psat_spline  (ord_spline+2-i, j_sat) * pp
!          uV   = uV  + uV_psat_spline  (ord_spline+2-i, j_sat) * pp
!          temp = temp+ Tsat_psat_spline(ord_spline+2-i, j_sat) * pp 
!       ENDDO
!
!       ratio = ((uV - uL)/(vV - vL))   ! (J/kg)/(m3/kg)
!       du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
!       dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp
!
!       c_out = SQRT((psat  + ratio)/(du_dp_x - ratio * dv_dp_x)) * v_in ! (m/s)
!
!       a_out = x_out*vV/v_in
!
!##for output saturation quantities
!
!       Tsat  = temp 
!       vvsat = vV
!       vlsat = vL
!       uvsat = uV
!       ulsat = uL
!
!use 5e order spline
!
!      ELSEIF (mode == 5) THEN
!
!       delta = saturP2(2) - saturP2(1)
!       j_sat = INT((psat  - saturP2(1))/delta) + 1
!
!##computing derivatives
!
!       duL_dp = 0_pr;  duV_dp = 0_pr;  dvL_dp = 0_pr;  dvV_dp = 0_pr; temp=0_pr
!       DO i = 1, 5
!          pp      = psat**(5 - i)
!          duL_dp  = duL_dp + (5+1-i) * uL_psat_spline2(i,j_sat) *pp
!          duV_dp  = duV_dp + (5+1-i) * uV_psat_spline2(i,j_sat) *pp
!          dvL_dp  = dvL_dp + (5+1-i) * vL_psat_spline2(i,j_sat) *pp
!          dvV_dp  = dvV_dp + (5+1-i) * vV_psat_spline2(i,j_sat) *pp
!       ENDDO
!
!##computing saturation quantities
!
!       vL = 0_pr; uL = 0_pr;  vV = 0_pr;  uV = 0_pr
!       DO i = 1, 6
!          pp = psat**(i-1)
!          vL   = vL  + vL_psat_spline2  (5+2-i, j_sat) * pp
!          uL   = uL  + uL_psat_spline2  (5+2-i, j_sat) * pp
!          vV   = vV  + vV_psat_spline2  (5+2-i, j_sat) * pp
!          uV   = uV  + uV_psat_spline2  (5+2-i, j_sat) * pp
!          temp = temp+ Tsat_psat_spline2(5+2-i, j_sat) * pp
!       ENDDO
!
!       ratio = ((uV - uL)/(vV - vL))   ! (J/kg)/(m3/kg)
!       du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
!       dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp
!
!       c_out = SQRT((psat  + ratio)/(du_dp_x - ratio * dv_dp_x)) * v_in ! (m/s)
!
!       a_out = x_out*vV/v_in
!
!##for output saturation quantities
!
!       Tsat  = temp
!       vvsat = vV
!       vlsat = vL
!       uvsat = uV
!       ulsat = uL
!
!      ENDIF
!     END SUBROUTINE satprop
!
!
!
END MODULE saturation
!-------Yallll......
! ===================================================================
!
!                   Grid_construction_High_Temperature 
!
! ===================================================================
!
! Region High Temperature (HT): 
!
! From the specific internal energy value referred to the maximum point
! on the saturation curve up to T = 500K (internal energy).
! Left boundary: Maximum pressure 50MPa
! Right boundary: Minimum pressure 0.5MPa
! note: discritization log on vvv_HT to minimize errors 
! ===================================================================
SUBROUTINE grid_construction_high_temperature()
!
     USE def_constants
     USE def_variables, ONLY: y_mesh_HT,x_mesh_HT,y_mesh_sat_HT,v_left_HT,v_right_HT,&
&                             spline_left_HT, spline_right_HT,ppp_HT,vvv_HT,ccc_HT,TTT_HT,cpcp_HT
     USE non_linear_solvers
     USE properties
     USE grid_functions
!
INTEGER  ::  i, j, Niter, exitflag
!INTEGER, DIMENSION (NNN_HT,MMM_HT)  ::  
!
REAL(pr)   ::  u_min, res, delta, T_guess, v_guess, p_min,&
&              temp,press,out_2, sound
!
REAL(pr), DIMENSION (NNN_HT)     :: T_pmax, p_HT, T_pmin
REAL(pr), DIMENSION (NNN_sat_HT) :: T_sat_pmax, T_sat_pmin, p_sat_HT
REAL(pr), DIMENSION (NNN_HT,MMM_HT) :: res_pT_HT, vvv_log
!
! data used for bicubic interpolation
!
!REAL(8) :: v1, v2, v3, v4, u1, u2, u3, u4
!REAL(8) :: F1, F2, F3, F4, G1, G2, G3, G4
!REAL(8) :: a1, a2, a3, a4, b1, b2, b3, b4
!REAL(8) :: dF1v, dF2v, dF3v, dF4v, dF1u, dF2u, dF3u, dF4u, dF1vu, dF2vu,
!dF3vu, dF4vu
!REAL(8) :: dF1vv, dF2vv, dF3vv, dF4vv, dF1uu, dF2uu, dF3uu, dF4uu
!REAL(8) :: dF1x, dF2x, dF3x, dF4x, dF1y, dF2y, dF3y, dF4y, dF1xy, dF2xy,
!dF3xy, dF4xy
!REAL(8), DIMENSION (4, 4) :: A_bicub, C_bicub
!
!--------------------------------------------------
! 
!1) DEFINITION OF ARRAY u:
!
!--------------------------------------------------
u_min = e_umax
!
! arrays x_mesh_HT, y_mesh_HT
!
delta       = (u_end - u_min)/(NNN_HT-1)
y_mesh_HT   =  u_min + (/(i*delta, i=0,NNN_HT-1)/)
delta       = (x_mesh_max - x_mesh_min)/(MMM_HT-1)
x_mesh_HT   =  x_mesh_min + (/(i*delta, i=0,MMM_HT-1)/)
!
! array y_mesh_sat_HT
!
delta         = (u_end - u_min)/(NNN_sat_HT-1)
y_mesh_sat_HT = u_min + (/(i*delta, i=0,NNN_sat_HT-1)/)
!
!-----------------------------------------------------------------------
! 
!2) EVALUATION OF v_max(u) AND v_min(u) FOR EACH ELEMENT OF THE ARRAY u:
!
! Concerning the evaluation of v_min(u): P = 10MPa, vmin = v_B
! V_max: P = 0.5MPa, vmax = v_C
!
!-----------------------------------------------------------------------
!print*, 'start left'
!
!Left boundary, vmin
!
        T_guess = T_B
        v_guess = v_B

        ppp_HT(:,1) = p_max
!
        DO i=1,NNN_HT
!print*,i, 'in', ppp_HT(i,1), y_mesh_HT(i),T_guess, v_guess
!        
              CALL New_Rap2D(2, TTT_HT(i,1), vvv_HT(i,1), &
              & res, Niter, exitflag, ppp_HT(i,1), y_mesh_HT(i),&
              & T_guess, v_guess)
!
             CALL sound_speed(TTT_HT(i,1),vvv_HT(i,1), sound)
             ccc_HT(i,1) = sound
!print*,'out',TTT_HT(i,1), vvv_HT(i,1),res, Niter, exitflag,ccc_HT(i,1)
!
              IF (res > res_ref) THEN
                print*, "left_HT", res,i, "iter", Niter,"flag",exitflag
                STOP
              ENDIF
              T_guess = TTT_HT(i,1)
              v_guess = vvv_HT(i,1)              
         END DO
!
! Right boundary of HT domain. 
!
!print*, 'start right'
        T_guess = T_C
        v_guess = v_C
        ppp_HT(:,MMM_HT) = p_tri
!
        DO i=1,NNN_HT
!        
              CALL New_Rap2D(2, TTT_HT(i,MMM_HT), vvv_HT(i,MMM_HT), &
              & res, Niter, exitflag, ppp_HT(i,MMM_HT), y_mesh_HT(i),&
              & T_guess, v_guess)
!
             CALL sound_speed(TTT_HT(i,MMM_HT),vvv_HT(i,MMM_HT), sound)
             ccc_HT(i,MMM_HT) = sound
!
              IF (res > res_ref) THEN
                print*, "right_HT", res,i, "iter", Niter,"flag",exitflag
                STOP
              ENDIF
              T_guess = TTT_HT(i,MMM_HT)
              v_guess = vvv_HT(i,MMM_HT)
!              print*, vvv_HT(i,MMM_HT) 
         ENDDO
!   
! Middle domain of the two boundaries. v_min-->v_max, u_min-->u_max
! vvv_HT in the physical space is built by the X in the transformed
! space with a LINEAR SCALING TRANSFORMATION 
!print*, 'start middle'
!
        T_guess = TTT_HT(1,1)
        DO j=2,MMM_HT-1
           DO i=1, NNN_HT
!
        vvv_log(i,j) = ((x_mesh_HT(j) - x_mesh_min)/(x_mesh_max - x_mesh_min))*&
     &               (LOG10(vvv_HT(i,MMM_HT))-LOG10(vvv_HT(i,1)))+ LOG10(vvv_HT(i,1))
       vvv_HT(i,j) = 10_pr **vvv_log(i,j)
!                vvv_HT(i,j) = ((x_mesh_HT(j) - x_mesh_min) /&
!                & (x_mesh_max - x_mesh_min)) *(vvv_HT(i,MMM_HT)-vvv_HT(i,1))+&
!                & vvv_HT(i,1)
!                
                CALL New_Rap1D(1, temp, out_2, res, Niter,&
               & exitflag, y_mesh_HT(i), T_guess,&
               & vvv_HT(i,j), out_2)
!                
                TTT_HT(i,j) = temp
                T_guess = temp
!                
!
              CALL pressure(TTT_HT(i,j),vvv_HT(i,j),press)
              ppp_HT(i,j) = press
!
             CALL sound_speed(TTT_HT(i,j),vvv_HT(i,j), sound)
             ccc_HT(i,j) = sound
!
                IF (res > res_ref) THEN
                  print*, "middle_HT", res,i, "iter", Niter
                  STOP
                ENDIF
           END DO
        END DO
!        
!
!
!
! grid for Cp
!
!        DO j = 1,MMM_HT
!           DO  i = 1, NNN_HT
!               CALL heat_cap_p(TTT_HT(i,j),vvv_HT(i,j),cpcp_HT(i,j))
!               
!               IF ( (cpcp_HT(i,j) /= cpcp_HT(i,j)) .OR. (cpcp_HT(i,j) <= 0.0) .OR.&
!&                   (cpcp_HT(i,j) >  cp_cr  ) ) THEN
!                  print*,'cp no values in HT kJ/(kgK)', cpcp_HT(i,j)/1000.0,i,j
!                  cpcp_HT(i,j) = cp_cr
!               ENDIF
!
!             ENDDO
!        ENDDO
!
!

!------------------------------------------------------------------
!       
! Spline coeff construction
!
!---------------------------------------------------------------------
!print*, 'start spline left'
        T_guess = T_B
        v_guess = v_B
!
        DO i=1,NNN_sat_HT
!        
              CALL New_Rap2D(2, T_sat_pmax(i), v_left_HT(i), &
              & res, Niter, exitflag, p_max, y_mesh_sat_HT(i),&
              & T_guess, v_guess)
!
              IF (res > res_ref) THEN
                print*, "left_sp_HT", res,i, "iter", Niter,"flag",exitflag
                STOP
              ENDIF
              T_guess = T_sat_pmax(i)
              v_guess = v_left_HT(i)
!                
         END DO
!
!print*, 'start spline right'
        T_guess = T_C
        v_guess = v_C
!
        DO i=1,NNN_sat_HT
!        
              CALL New_Rap2D(2, T_sat_pmin(i), v_right_HT(i), &
              & res, Niter, exitflag, p_tri, y_mesh_sat_HT(i),&
              & T_guess, v_guess)
!
              IF (res > res_ref) THEN
                print*, "right_sp_HT", res,i, "iter", Niter,"flag",exitflag
                STOP
              ENDIF
              T_guess = T_sat_pmin(i)
              v_guess = v_right_HT(i)
!                
         END DO
!
! construction of spline coefficients associated to the boundary curves
!
DO i = 1, NNN_HT-1
   j = 3 * (i-1) + 1
   call polyfit(spline_left_HT(:,i), y_mesh_sat_HT(j:j+3), v_left_HT(j:j+3),ord_spline)
   call polyfit(spline_right_HT(:,i), y_mesh_sat_HT(j:j+3), v_right_HT(j:j+3),ord_spline)
ENDDO
!print*,'------------------------------------------------------'
print*,           'HT GRID FINISH'
!print*,'------------------------------------------------------'
!
!
END SUBROUTINE Grid_construction_High_Temperature
!
! ===================================================================
!
!                      Grid_construction_Left_High
!
! ===================================================================
!
! Region Left High (LH): 
!
! From the Critical Point specific internal energy value up to the 
! specific internal energy value referred to the maximum point on
! the saturation curve. e_cr --> e_umax
! Bounded by the saturated vapour curve and the maximum pressure line
!
! ===================================================================
SUBROUTINE grid_construction_left_high()
!
USE def_constants
USE def_variables
USE non_linear_solvers
USE properties
USE grid_functions
!
INTEGER  ::  i, j, Niter, exitflag
!INTEGER, DIMENSION (NNN_LH,MMM_LH)  ::  
!
REAL(pr)   ::  utest_max, u_min, res, delta, vliq_guess_sat,&
 & T_guess_sat, p_guess, vliq_guess, out_2,v_guess_sat,in_2,&
 & press, sound, temp, v_guess2, T_guess2, delta_LH, u_six, v_six
!
!REAL(pr), DIMENSION (NNN_LH)     :: T_sat, p_sat, T_pmax, v_max, v_min, c_vmax, c_vmin
REAL(pr), DIMENSION (NNN_LH)     :: vliq_LH
REAL(pr), DIMENSION (NNN_sat_LH) :: T_sat_sat,T_sat_pmax,res_sat_LH,res_pmax_LH,vliq_sat_LH
REAL(pr), DIMENSION (NNN_LH,MMM_LH) :: res_LH,T_guess,v_guess, vvv_log
!
! data used for bicubic interpolation
!
!REAL(pr) :: v1, v2, v3, v4, u1, u2, u3, u4
!REAL(pr) :: F1, F2, F3, F4, G1, G2, G3, G4
!REAL(pr) :: a1, a2, a3, a4, b1, b2, b3, b4
!REAL(pr) :: dF1v, dF2v, dF3v, dF4v, dF1u, dF2u, dF3u, dF4u, dF1vu, dF2vu, dF3vu, dF4vu
!REAL(pr) :: dF1vv, dF2vv, dF3vv, dF4vv, dF1uu, dF2uu, dF3uu, dF4uu
!REAL(pr) :: dF1x, dF2x, dF3x, dF4x, dF1y, dF2y, dF3y, dF4y, dF1xy, dF2xy, dF3xy, dF4xy
!REAL(pr), DIMENSION (4, 4) :: A_bicub, C_bicub
!
!--------------------------------------------------
!
        v_six        = 2.2530239912767237d-3
!
!        T_guess(:,1) = 317.221 
!        v_guess(:,1) = 2.3348d-3
!guess for 50MPa too sensible for c++ not for fortran.
        T_guess(:,1) = 375.87 
        v_guess(:,1) = 1.23186d-3
!        
        TTT_LH(1,MMM_LH) = T_cr
        T_guess(1,MMM_LH) = T_cr+2_pr
        vvv_LH(1,MMM_LH) = 1_pr / rho_cr
        v_guess(1,MMM_LH) = 1_pr / rho_cr + 1d-4    !Values of the critical point fixed
        ppp_LH(1,MMM_LH) = P_cr
        vliq_guess = 1_pr / rho_cr - 1.5d-4
        vliq_LH(1) = 1_pr / rho_cr 
        ccc_LH(1,MMM_LH) = c_cr
!
        Niter = 0
        exitflag=0
!--------------------------------------------------------------------------
!
! Construct vector y_mesh_LH(physical domain), x_mesh_LH(tansformed
! domain)
!
!-------------------------------------------------------------------------
        utest_max = e_umax 
!        u_min     = e_cr+ (e_umax-e_cr)*0.05_pr
        
        delta_LH  = (e_umax - e_cr) / (NNN_LH - 1)
!        u_six     = 6d0 * delta_LH + e_cr
!
!        delta     = (utest_max - u_min) / (NNN_LH - 1)
        y_mesh_LH = e_cr + (/(i*delta_LH,i=0,NNN_LH-1)/)
!        y_mesh_LH(NNN_LH) = utest_max
! 
        delta     = (x_mesh_max - x_mesh_min) / (MMM_LH -1)
        x_mesh_LH = x_mesh_min + (/(i*delta, i=0,MMM_LH-1)/)
!        x_mesh_LH(NNN_LH) = x_mesh_max
!
! array y_mesh_sat_LH
!
        delta_LH          = (e_umax - e_cr)/(NNN_sat_LH-1)
        y_mesh_sat_LH     = e_cr + (/(i*delta_LH, i=0,NNN_sat_LH-1)/)
!
!
!--------------------------------------------------------------------------
!       
! Left boundary of LH domain. isobar Pmax,  and u_min-->u_max
!
!--------------------------------------------------------------------------
!
!P (iso) at each point of  left boundary
!
        ppp_LH(:,1) = p_max
!
!print*, 'start left BC'
        DO i=1,NNN_LH
!print*,i, y_mesh_LH(i),ppp_LH(i,1),T_guess(i,1), v_guess(i,1)
!
!        
              CALL New_Rap2D(2, TTT_LH(i,1), vvv_LH(i,1), &
              & res_LH(i,1), Niter, exitflag, ppp_LH(i,1), y_mesh_LH(i),&
              & T_guess(i,1), v_guess(i,1))
!
             CALL sound_speed(TTT_LH(i,1),vvv_LH(i,1), sound)
             ccc_LH(i,1) = sound
!
!print*,'c',ccc_LH(i,1)
              IF (res_LH(i,1) > res_ref) THEN
                print*, "left_res IN LH", res_LH(i,1), "iter", Niter,"flag",exitflag
                STOP
              ENDIF
              T_guess(i+1,1) = TTT_LH(i,1)
              v_guess(i+1,1) = vvv_LH(i,1)
!                
        END DO
!---------------------------------------------------------------------------
!
! Right boundary of LH domain. Saturation line u_min-->u_max **************
!
!--------------------------------------------------------------------------
!print*, 'start right BC'
        DO i = 2, 6
!        ! Calculation of the volumes in the linear part
           vvv_LH(i,MMM_LH) = (y_mesh_LH(i) - e_cr) / ( y_mesh_LH(7) - e_cr) * &
          & (v_six - 1d0 / rho_cr) + 1d0 / rho_cr
!       
           CALL New_Rap1D(1, TTT_LH(i,MMM_LH), out_2, res_LH(i,MMM_LH), Niter, &
           & exitflag, y_mesh_LH(i), TTT_LH(i-1,MMM_LH),&
           & vvv_LH(i,MMM_LH), out_2)
!           
           CALL pressure(TTT_LH(i,MMM_LH),vvv_LH(i,MMM_LH),press)
              ppp_LH(i,MMM_LH) = press
!!
           CALL sound_speed(TTT_LH(i,MMM_LH),vvv_LH(i,MMM_LH), sound)
              ccc_LH(i,MMM_LH) = sound
!        
           IF (res_LH(i,MMM_LH) > res_ref) THEN
                print*, "right_res IN LH", res_LH(i,MMM_LH),i
                STOP
           ENDIF
!           print*,i, 'press',press, 'c',sound,'v', vvv_LH(i,MMM_LH)     
!           print*, ' '
!           IF ( i == 5) THEN
!              T_guess(i,MMM_LH) = T_cr-0.5_pr
!              v_guess(i,MMM_LH) = 1_pr / rho_cr + 1e-4_pr
!              vliq_guess = 1_pr / rho_cr - 1e-4_pr
!           
!           ENDIF
!       
        ENDDO 
!
!        DO i=6, NNN_LH-1
!print*, 'start right BC 2'
        DO i=2, NNN_LH-1
!        
           IF (i<=6) THEN
              T_guess(i,MMM_LH) = TTT_LH(i,MMM_LH)
              v_guess(i,MMM_LH) = vvv_LH(i,MMM_LH) 
           ELSE
              T_guess(i,MMM_LH) = TTT_LH(i-1,MMM_LH)
              v_guess(i,MMM_LH) = vvv_LH(i-1,MMM_LH)
           ENDIF
!
              CALL New_Rap3D(4,vliq_LH(i),vvv_LH(i,MMM_LH),TTT_LH(i,MMM_LH),&
              & res_LH(i,MMM_LH), Niter, exitflag, y_mesh_LH(i),in_2,&
              & vliq_guess,v_guess(i,MMM_LH),T_guess(i,MMM_LH))
!!
              CALL pressure(TTT_LH(i,MMM_LH),vvv_LH(i,MMM_LH),press)
              ppp_LH(i,MMM_LH) = press
!!
              CALL sound_speed(TTT_LH(i,MMM_LH),vvv_LH(i,MMM_LH), sound)
              ccc_LH(i,MMM_LH) = sound
!!
              IF (res_LH(i,MMM_LH) > 1d-7) THEN
                print*, "right_res IN LH", res_LH(i,MMM_LH),i
                STOP
              ENDIF
!              T_guess(i,MMM_LH) = TTT_LH(i,MMM_LH)
!              v_guess(i,MMM_LH) = vvv_LH(i,MMM_LH)
              vliq_guess = vliq_LH(i) - 2.0d-4
!        print*, i,'press',press,'c',sound,'v', vvv_LH(i,MMM_LH),y_mesh_LH(i)
        END DO
!        print*, vvv_LH(NNN_LH-1,MMM_LH) 
        vvv_LH(NNN_LH,MMM_LH) = v_umax
!        vvv_LH(NNN_LH,MMM_LH) = 1.5e-2_pr
         
!        CALL New_Rap1D(1, temp, out_2, res_LH(NNN_LH,MMM_LH), Niter,&
!&                      exitflag, y_mesh_LH(NNN_LH), T_umax,&
!&                      vvv_LH(NNN_LH,MMM_LH), out_2)
!       print*, vvv_LH(NNN_LH,MMM_LH), vvv_LH(NNN_LH-1,MMM_LH)
        TTT_LH(NNN_LH,MMM_LH) = T_umax
!        print*, res_LH(NNN_LH,MMM_LH), temp
!        TTT_LH(NNN_LH,MMM_LH) = temp
        CALL pressure(TTT_LH(NNN_LH,MMM_LH),vvv_LH(NNN_LH,MMM_LH),press)
              ppp_LH(NNN_LH,MMM_LH) = press
!!
        CALL sound_speed(TTT_LH(NNN_LH,MMM_LH),vvv_LH(NNN_LH,MMM_LH), sound)
              ccc_LH(NNN_LH,MMM_LH) = sound
              
!        print*, 'Umax ',' press',press,'sound',sound,'v', vvv_LH(NNN_LH,MMM_LH),

        
!        DO i = NNN_LH,1,-1   ! 1, NNN_LH-1
!             
!              IF (i == 1) THEN
!                 v_guess2   = 1_pr / rho_cr + 1e-4_pr
!                 T_guess2   = T_cr - 1_pr
!                 vliq_guess = 1_pr / rho_cr - 1e-4_pr
!              ELSEIF(i == NNN_LH) THEN
!                 v_guess2   = v_umax
!                 T_guess2   = T_umax
!                 vliq_guess = 9.647d-4 !vvv_LL(INT(NNN_LL/2_pr),MMM_LL)
!              ELSEIF(i .GT. NNN_LH - 20) THEN
!                 v_guess2   = vvv_LH(i+1,MMM_LH) !/ 3d0
!                 T_guess2   = TTT_LH(i+1,MMM_LH) !+ 1d0
!                 vliq_guess = vliq_LH(i+1)  
!              ELSE
!                 v_guess2   = vvv_LH(i+1,MMM_LH) !/ 1.2d0
!                 T_guess2   = TTT_LH(i+1,MMM_LH) !+ 1d0
!                 vliq_guess = vliq_LH(i+1)
!              ENDIF
              
!              IF (i == 1) THEN
!                 v_guess2   = 1_pr / rho_cr + 1e-4_pr
!                 T_guess2   = T_cr - 1_pr
!                 vliq_guess = 1_pr / rho_cr - 1e-4_pr 
!              ELSE
!                 v_guess2   = vvv_LH(i-1,MMM_LH) !* 1.2d0
!                 T_guess2   = TTT_LH(i-1,MMM_LH) - 1d0
!                 vliq_guess = vliq_LH(i-1)
!              ENDIF
               
!               print*, 'guess i', i, vliq_guess,v_guess2,T_guess2
!                

!             CALL New_Rap3D(4,vliq_LH(i),vvv_LH(i,MMM_LH),TTT_LH(i,MMM_LH),&
!              & res_LH(i,MMM_LH), Niter, exitflag, y_mesh_LH(i),in_2,&
!              & vliq_guess,v_guess2,T_guess2)
              
!             print*, i, 'vliq',vliq_LH(i),'vvap',vvv_LH(i,MMM_LH),'T',TTT_LH(i,MMM_LH)
!
!             IF ((res_LH(i,MMM_LH) > 1e-3) .OR. (vvv_LH(i,MMM_LH) <0.0)) THEN
!                print*, "right_boundary IN LH", res_LH(i,MMM_LH), "iter", Niter
!                STOP
!              ENDIF
!
!              CALL pressure(TTT_LH(i,MMM_LH),vvv_LH(i,MMM_LH),press)
!              ppp_LH(i,MMM_LH) = press
!!!
!              CALL sound_speed(TTT_LH(i,MMM_LH),vvv_LH(i,MMM_LH), sound)
!              ccc_LH(i,MMM_LH) = sound
!
!             ENDDO              
!
         
!              IF (i .LT. 76) THEN
!                 T_guess(i,MMM_LH) = TTT_LH(i,MMM_LH)
!                 v_guess(i,MMM_LH) = vvv_LH(i,MMM_LH)
!                 vliq_guess = vliq_LH(i)
!              ELSE
!                 T_guess(i,MMM_LH) = 0.5d0*(TTT_LH(i,MMM_LH) + T_umax)
!                 v_guess(i,MMM_LH) = vvv_LH(i,MMM_LH)
!                 v_guess(i,MMM_LH) = 0.5d0*(vvv_LH(i,MMM_LH) + v_umax)
!                 vliq_guess = 0.5d0*(vliq_LH(i) + 1d0 / rho_cr) 
!              ENDIF
!
!
!print*, vvv_LH(1,MMM_LH), y_mesh_LH(1) , 'LH'
!---------------------------------------------------------------------------
!
! Middle domain of the two boundaries. v_min-->v_max, u_min-->u_max
! vvv_LH in the physical space is built by the X in the transformed
! space with a LINEAR SCALING TRANSFORMATION 
!
!--------------------------------------------------------------------------         
!print*, 'start middle'
        DO j=2,MMM_LH-1
           DO i=1, NNN_LH
!

                vvv_log(i,j) = ((x_mesh_LH(j) - x_mesh_min) /&
                & (x_mesh_max - x_mesh_min)) *(LOG10(vvv_LH(i,MMM_LH))-LOG10(vvv_LH(i,1)))+&
                & LOG10(vvv_LH(i,1))
                vvv_LH(i,j) = 10d0 ** vvv_log(i,j)
!                vvv_LH(i,j) = ((x_mesh_LH(j) - x_mesh_min)/(x_mesh_max - x_mesh_min)) *&
!                               (vvv_LH(i,MMM_LH)-vvv_LH(i,1)) + vvv_LH(i,1)
!                
                CALL New_Rap1D(1, temp, out_2, res_LH(i,j), Niter,&
               & exitflag, y_mesh_LH(i), TTT_LH(i,j-1),&
               & vvv_LH(i,j), out_2)
                CALL New_Rap1D(1, temp, out_2, res_LH(i,j), Niter,&
               & exitflag, y_mesh_LH(i), temp,&
               & vvv_LH(i,j), out_2)
!                 
                TTT_LH(i,j) = temp
!                
!
              CALL pressure(TTT_LH(i,j),vvv_LH(i,j),press)
              ppp_LH(i,j) = press
!
             CALL sound_speed(TTT_LH(i,j),vvv_LH(i,j), sound)
             ccc_LH(i,j) = sound
!
                IF (res_LH(i,j) > res_ref) THEN
                  print*, "middle_res_LH", res_LH(i,j), "iter", Niter, 'row', i, 'column', j
                  STOP
                ENDIF
!           
           END DO
        END DO
!        print*, 'LH ','2,max ',  'e ', y_mesh_LH(2), vvv_LH(2,MMM_LH),&
!&                                 TTT_LH(2,MMM_LH),ppp_LH(2,MMM_LH),ccc_LH(2,MMM_LH)  
!        print*, 'LH ','1,max-1 ','e ', y_mesh_LH(1), vvv_LH(1,MMM_LH-1),&
!&                                 TTT_LH(1,MMM_LH-1),ppp_LH(1,MMM_LH-1),ccc_LH(1,MMM_LH-1)  
!        print*, 'LH ','1,max ','e ', y_mesh_LH(1), vvv_LH(1,MMM_LH),&
!&                                 TTT_LH(1,MMM_LH),ppp_LH(1,MMM_LH),ccc_LH(1,MMM_LH)  
!        print*, 'LH ','2,max-1 ','e ', y_mesh_LH(2), vvv_LH(2,MMM_LH-1),&
!&                                 TTT_LH(2,MMM_LH-1),ppp_LH(2,MMM_LH-1),ccc_LH(2,MMM_LH-1)  
!        print*, vvv_LH(NNN_LH,MMM_LH), vvv_LH(NNN_LH,MMM_LH-1),vvv_LH(NNN_LH,MMM_LH-14)
!
!
! grid for Cp
!
!        DO j = 1,MMM_LH
!           DO  i = 1, NNN_LH
!               CALL heat_cap_p(TTT_LH(i,j),vvv_LH(i,j),cpcp_LH(i,j))
!!               
!               IF ( (cpcp_LH(i,j) /= cpcp_LH(i,j)) .OR. (cpcp_LH(i,j) <= 0.0) .OR.&
!&                   (cpcp_LH(i,j) >  3000e3_pr  ) ) THEN
!!                  print*,'cp in LH (kJ/(kgK))', cpcp_LH(i,j)/1000.0,i,j
!                  cpcp_LH(i,j) = 3000e3_pr
!               ENDIF
!!
!             ENDDO
!        ENDDO
!!
!
!------------------------------------------------------------
! 
!          MESH CONSTRUCTION for spline coefficients
!
!------------------------------------------------------------
!print*, 'start spline BC'
!
! SATURATION
!
        T_sat_sat(1) = T_cr
        v_Lsat_LH(1) = 1_pr/rho_cr
        vliq_sat_LH(1)= 1_pr/rho_cr
!        T_guess_sat = T_cr - 0.1_pr
!        v_guess_sat = v_Lsat_LH(1) + 1d-5
!        vliq_guess_sat = vliq_sat_LH(1) - 1d-5
        T_guess_sat = 304.12813
        v_guess_sat = 2.144818d-3
        vliq_guess_sat = 2.13175969d-3
!
        DO i=2, NNN_sat_LH-1
!              T_guess_sat = T_sat_sat(i-1)
!              v_guess_sat = v_Lsat_LH(i-1)
!              vliq_guess_sat = vliq_sat_LH(i-1)
!           IF( i == 2) THEN
!print*, 'in',y_mesh_sat_LH(i),in_2,vliq_guess_sat,v_guess_sat, T_guess_sat

                CALL New_Rap3D(4,vliq_sat_LH(i),v_Lsat_LH(i),T_sat_sat(i),&
              & res_sat_LH(i), Niter, exitflag, y_mesh_sat_LH(i),in_2,&
              & vliq_guess_sat,v_guess_sat, T_guess_sat)

!print*, 'out',vliq_sat_LH(i),v_Lsat_LH(i),T_sat_sat(i),res_sat_LH(i), Niter, exitflag
!              
!                CALL New_Rap3D(4,vliq_sat_LH(i),v_Lsat_LH(i),T_sat_sat(i),&
!              & res_sat_LH(i), Niter, exitflag, y_mesh_sat_LH(i),in_2,&
!              & vliq_sat_LH(i),v_Lsat_LH(i),T_sat_sat(i))
!
!           ELSE
! 
!               CALL New_Rap3D(4,vliq_sat_LH(i),v_Lsat_LH(i),T_sat_sat(i),&
!              & res_sat_LH(i), Niter, exitflag, y_mesh_sat_LH(i),in_2,&
!              & vliq_guess_sat,v_guess_sat, T_guess_sat)
!           ENDIF

              T_guess_sat = T_sat_sat(i)
              v_guess_sat = v_Lsat_LH(i)
              vliq_guess_sat = vliq_sat_LH(i)
!
!
              IF (res_sat_LH(i) > res_ref) THEN
                print*, "right_sat_res", res_sat_LH(i), "i", i,&
               &        'T=',T_sat_sat(i)
                print*, 'IN LH CONSTRUCTION'
                STOP
              ENDIF
!
        END DO
!        v_Lsat_LH(NNN_sat_LH) = 1.5e-2_pr
        v_Lsat_LH(NNN_sat_LH) = v_umax
        
!
!---------------------------------------------------------------------------

!
!print*, 'start spline2 BC'
! p_max
!
!
!        T_guess(1,1) = 316.44
!        v_guess(1,1) = 1.8266d-3
        T_guess_sat = 375.87
        v_guess_sat = 1.23186d-3
!        
        DO i=1,NNN_sat_LH
!        
              CALL New_Rap2D(2, T_sat_pmax(i), v_Lpmax_LH(i), &
              & res_pmax_LH(i), Niter, exitflag, p_max, y_mesh_sat_LH(i),&
              & T_guess_sat, v_guess_sat)
!
              IF (res_pmax_LH(i) > res_ref) THEN
                print*, "left_pmax_res IN LH", res_pmax_LH(i), "iter", Niter
                STOP
              ENDIF
              T_guess_sat = T_sat_pmax(i)
              v_guess_sat = v_Lpmax_LH(i)
!                
         END DO

! construction of spline coefficients associated to saturation
! curve nodes(What I need), meta curve nodes and pmax curve nodes(What I
! need)
!
DO i = 1, NNN_LH-1
   j = 3 * (i-1) + 1
!   CALL polyfit(spline_Lsat_LH(:,i), y_mesh_sat_LH(j:j+3),LOG10(v_Lsat_LH(j:j+3)),ord_spline)
   CALL polyfit(spline_Lsat_LH(:,i), y_mesh_sat_LH(j:j+3),v_Lsat_LH(j:j+3),ord_spline)
   CALL polyfit(spline_pmax_LH(:,i), y_mesh_sat_LH(j:j+3),v_Lpmax_LH(j:j+3),ord_spline)
ENDDO
!print*,'------------------------------------------------------'
print*,           'LH GRID FINISH'
!print*,'------------------------------------------------------'
!
!       
!
END SUBROUTINE grid_construction_left_high
!============================================================================
      SUBROUTINE grid_construction_left_low()
!============================================================================
! Region Left Low (LL)
! 
! The specific internal energy along from Triple point to Critical
! point. The liquid region is bounded by the saturation line and the maximum
! pressure line, the minimum internal energy and the critical internal
! energy. 
!
!  ** left isobar boundary (e,P)-->(T,v) 2D New_Raph
!     right saturation boundary (e)-->(vl,vv,T)-->(P) 3D New_Raph
!     middle (v,e)-->(T)--(P) 1D New_Raph
! 
! The bilinear mapping is used for the interpolation from physical (v,e)
! doamin to the transformed domaine (X,Y).(Bicubic can be
! considered later by using also the derivatives)
!========================================================================
!
     USE def_constants
     USE def_variables
     USE non_linear_solvers
     USE properties
     USE grid_functions
!        
      IMPLICIT NONE
!
      INTEGER  ::  i, j, N, exitflag, i1, i2, Niter
!      INTEGER, DIMENSION (NNN_LL,MMM_LL) ::  flag_pT_LL, N_pT_LL
!
      REAL(pr)  ::  u_min, res, delta, p_guess, extern, utest_max,&
&                   T_guess_sat,v_guess_sat, vap_guess_sat
!      REAL(pr)  :: p0, v_inters, T_inters, u_inters
!
      REAL(pr), DIMENSION (NNN_LL)  ::  vap_guess, vap_LL
!      
      REAL(pr), DIMENSION (NNN_LL,MMM_LL)  ::  res_pT_LL, res_LL,&
      &                                        T_guess, v_guess,vvv_LL_log
      REAL(pr), DIMENSION (NNN_sat_LL) :: res_sat_LL,vap_sat_LL, T_sat_sat,&
&                                         T_sat_pmax,res_pmax_LL,T_liq_meta
      REAL(pr)  ::  energy,press, temp, out_2, sound,in_2,guess3,out3
!
! data used for bicubic interpolation
!
!REAL(8) :: v1, v2, v3, v4, u1, u2, u3, u4
!REAL(8) :: F1, F2, F3, F4, G1, G2, G3, G4
!REAL(8) :: a1, a2, a3, a4, b1, b2, b3, b4
!REAL(8) :: dF1v, dF2v, dF3v, dF4v, dF1u, dF2u, dF3u, dF4u, dF1vu, dF2vu,
!dF3vu, dF4vu
!REAL(8) :: dF1vv, dF2vv, dF3vv, dF4vv, dF1uu, dF2uu, dF3uu, dF4uu
!REAL(8) :: dF1x, dF2x, dF3x, dF4x, dF1y, dF2y, dF3y, dF4y, dF1xy, dF2xy,
!dF3xy, dF4xy
!
!REAL(8), DIMENSION (4, 4) :: A_bicub, C_bicub
!
!
! Initial guess for point (1,1) and (1,MMM_LL)
!
        T_guess(1,1) = T_tri 
        v_guess(1,1) = 1_pr / rho_tri_L
!        
        TTT_LL(1,MMM_LL) = T_tri
        T_guess(1,MMM_LL) = T_tri
!
        vvv_LL(1,MMM_LL) = 1_pr / rho_tri_L
        v_guess(1,MMM_LL) = 1_pr / rho_tri_L
        ppp_LL(1,MMM_LL) = P_tri
        vap_guess(1) = 1_pr / rho_tri_R
        vap_LL(1) = 1_pr / rho_tri_R
        ccc_LL(1,MMM_LL) = c_tri_L
!--------------------------------------------------------------------------
!
! Construct vector y_mesh_LL(physical domain), x_mesh_LL(tansformed
! domain)
!
!-------------------------------------------------------------------------
        utest_max = 1.0_pr*e_cr ! interal energy smaller than cirtical internal energy
        u_min = e_tri_L       
!
        delta = (utest_max - u_min) / (NNN_LL - 1)             
        y_mesh_LL = u_min + (/(i*delta,i=0,NNN_LL-1)/)
!        y_mesh_LL(NNN_LL) = utest_max
! 
        delta = (x_mesh_max - x_mesh_min) / (MMM_LL -1)
        x_mesh_LL = x_mesh_min + (/(i*delta, i=0,MMM_LL-1)/)
!        x_mesh_LL(NNN_LL) = x_mesh_max
!
! array y_mesh_sat_LL
!
        delta             = (utest_max - u_min)/(NNN_sat_LL-1)
        y_mesh_sat_LL     = u_min + (/(i*delta, i=0,NNN_sat_LL-1)/)
!
!
!--------------------------------------------------------------------------
!       
! Left boundary of LL domain. isobar Pmax,  and u_min-->u_max
!
!--------------------------------------------------------------------------
!
!P (iso) at each point of  left boundary
!
        ppp_LL(:,1) = p_max
!
        DO i=1,NNN_LL
!        
              CALL New_Rap2D(2, TTT_LL(i,1), vvv_LL(i,1), &
              & res_LL(i,1), Niter, exitflag, ppp_LL(i,1), y_mesh_LL(i),&
              & T_guess(i,1), v_guess(i,1))
!
             CALL sound_speed(TTT_LL(i,1),vvv_LL(i,1), sound)
             ccc_LL(i,1) = sound
!
!             CALL inter_energy(TTT_LL(i,1),vvv_LL(i,1),energy)
!        print*, i, abs(y_mesh_LL(i) - energy ) / y_mesh_LL(i)
              IF (res_LL(i,1) > res_ref) THEN
                print*, "left_res IN LL", res_LL(i,1), "iter", Niter,"flag",exitflag
                STOP
              ENDIF
              T_guess(i+1,1) = TTT_LL(i,1)
              v_guess(i+1,1) = vvv_LL(i,1)
!                
         END DO

!---------------------------------------------------------------------------
!
! Right boundary of LL domain. Saturation line u_min-->u_max
!
!--------------------------------------------------------------------------
        DO i=2, NNN_LL-1
              T_guess(i,MMM_LL) = TTT_LL(i-1,MMM_LL)
              v_guess(i,MMM_LL) = vvv_LL(i-1,MMM_LL)
              vap_guess(i) = vap_LL(i-1)
!         
              CALL New_Rap3D(1,vvv_LL(i,MMM_LL),vap_LL(i),TTT_LL(i,MMM_LL),&
              & res_LL(i,MMM_LL), Niter, exitflag, y_mesh_LL(i),in_2,&
              & v_guess(i,MMM_LL), vap_guess(i),T_guess(i,MMM_LL))
!
              CALL pressure(TTT_LL(i,MMM_LL),vvv_LL(i,MMM_LL),press)
              ppp_LL(i,MMM_LL) = press
!
              CALL sound_speed(TTT_LL(i,MMM_LL),vvv_LL(i,MMM_LL), sound)
              ccc_LL(i,MMM_LL) = sound
!
!        print*, "vap_v", vap_LL(i)
              IF (res_LL(i,MMM_LL) > res_ref) THEN
                print*, "right_res IN LL", res_LL(i,MMM_LL), "iter", Niter
                print*, 'i',i,'v',vvv_LL(i,MMM_LL),'vap',vap_LL(i),'e',y_mesh_LL(i)
                STOP
              ENDIF
!
!        print*, "v_right", vvv_LL(i,MMM_LL), 't_right',TTT_LL(i,MMM_LL)
!        print*, 'e', y_mesh_LL()                        
        END DO
! Last point is fixed to critical point values
        vvv_LL(NNN_LL,MMM_LL) = 1_pr/rho_cr
        TTT_LL(NNN_LL,MMM_LL) = T_cr        
        ppp_LL(NNN_LL,MMM_LL) = P_cr
        ccc_LL(NNN_LL,MMM_LL) = c_cr
!        print*, 'LL','n-1','e', y_mesh_LL(NNN_LL-1), vvv_LL(NNN_LL-1,MMM_LL),&
!&                               TTT_LL(NNN_LL-1,MMM_LL),ppp_LL(NNN_LL-1,MMM_LL),ccc_LL(NNN_LL-1,MMM_LL)                         
!        print*, 'LL','n',  'e', y_mesh_LL(NNN_LL), vvv_LL(NNN_LL,MMM_LL),&
!&                               TTT_LL(NNN_LL,MMM_LL),ppp_LL(NNN_LL,MMM_LL),ccc_LL(NNN_LL,MMM_LL)        

!
!              T_guess(NNN_LL-2,MMM_LL) = TTT_LL(NNN_LL-3,MMM_LL)
!              v_guess(NNN_LL-2,MMM_LL) = 1_pr/rho_cr
!              vap_guess(NNN_LL-2) = vap_LL(NNN_LL-3)
!        DO i=NNN_LL-2, NNN_LL
!         
!              CALL New_Rap3D(1,vvv_LL(i,MMM_LL),vap_LL(i),TTT_LL(i,MMM_LL),&
!              & res_LL(i,MMM_LL), Niter, exitflag, y_mesh_LL(i),&
!              & v_guess(i,MMM_LL), vap_guess(i),T_guess(i,MMM_LL))
!
!              CALL pressure(TTT_LL(i,MMM_LL),vvv_LL(i,MMM_LL),press)
!              ppp_LL(i,MMM_LL) = press
!
!             CALL sound_speed(TTT_LL(i,MMM_LL),vvv_LL(i,MMM_LL), sound)
!             ccc_LL(i,MMM_LL) = sound
!              T_guess(i+1,MMM_LL) = TTT_LL(i,MMM_LL)
!              v_guess(i+1,MMM_LL) = vvv_LL(i,MMM_LL)
!              vap_guess(i+1) = vap_LL(i)
!
!       print*, Niter, res_LL(i,MMM_LL)
!              IF (res_LL(i,MMM_LL) > res_ref) THEN
!                print*, "right_res", res_LL(i,MMM_LL), "iter", Niter
!                STOP
!              ENDIF
!
!        print*, "v_right", vvv_LL(i,MMM_LL), 't_right',TTT_LL(i,MMM_LL)
!        print*, 'e', y_mesh_LL(i)                        
!        END DO

!---------------------------------------------------------------------------
!
! Middle domain of the two boundaries. v_min-->v_max, u_min-->u_max
! vvv_LL in the physical space is built by the X in the transformed
! space with a LINEAR SCALING TRANSFORMATION 
!
!--------------------------------------------------------------------------         
        DO j=2,MMM_LL-1
           DO i=1, NNN_LL
!
                vvv_LL(i,j) = ((x_mesh_LL(j) - x_mesh_min) /&
                & (x_mesh_max - x_mesh_min)) *(vvv_LL(i,MMM_LL)-vvv_LL(i,1))+&
                & vvv_LL(i,1)
!                vvv_LL_log(i,j) = ((x_mesh_LL(j) - x_mesh_min) /&
!                & (x_mesh_max - x_mesh_min)) *(log10(vvv_LL(i,MMM_LL))-log10(vvv_LL(i,1)))+&
!                & log10(vvv_LL(i,1))
!               vvv_LL(i,j) = 10_pr**vvv_LL_log(i,j)
!                
                CALL New_Rap1D(1, temp, out_2, res_LL(i,j), Niter,&
               & exitflag, y_mesh_LL(i), TTT_LL(i,j-1),&
               & vvv_LL(i,j), out3)
!                
                CALL New_Rap1D(1, temp, out_2, res_LL(i,j), Niter,&
               & exitflag, y_mesh_LL(i), temp,&
               & vvv_LL(i,j), out3)

!                
                TTT_LL(i,j) = temp
!                
!
              CALL pressure(TTT_LL(i,j),vvv_LL(i,j),press)
              ppp_LL(i,j) = press
!
             CALL sound_speed(TTT_LL(i,j),vvv_LL(i,j), sound)
             ccc_LL(i,j) = sound
!
                IF (res_LL(i,j) > res_ref) THEN
                  print*, "middle_res_LL", res_LL(i,j), "iter", Niter,i,j
                  STOP
                ENDIF
!           
!                CALL inter_energy(temp, vvv_LL(i,j),energy)
!                print*, "error e", (y_mesh_LL(i) - energy)/y_mesh_LL(i)
!                print*, "residu", res_LL(i,j)   
           END DO
        END DO
!        print*, 'LL ','n-1 ','e ', y_mesh_LL(NNN_LL), vvv_LL(NNN_LL,MMM_LL-1),&
!&                                  TTT_LL(NNN_LL,MMM_LL-1),ppp_LL(NNN_LL,MMM_LL-1),ccc_LL(NNN_LL,MMM_LL-1)  
!
!
!print*, 'grid Cp'
! grid for Cp
!
!        DO j = 1,MMM_LL
!           DO  i = 1, NNN_LL
!               CALL heat_cap_p(TTT_LL(i,j),vvv_LL(i,j),cpcp_LL(i,j))
!               IF ( (cpcp_LL(i,j) /= cpcp_LL(i,j)) .OR. (cpcp_LL(i,j) <= 0.0) .OR.&
!&                   (cpcp_LL(i,j) >  cp_cr  ) ) THEN
!!                  print*,'cp in LL kJ/(kgK)', cpcp_LL(i,j)/1000.0,i,j
!                  cpcp_LL(i,j) = cp_cr
!                ENDIF
!             ENDDO
!        ENDDO        
!
!------------------------------------------------------------
! 
!          MESH CONSTRUCTION for spline coefficients
!
!------------------------------------------------------------
!print*, 'start spline'
!
! SATURATION
!
        T_sat_sat(1) = T_tri
        v_Lsat_LL(1) = 1_pr/rho_tri_L
        vap_sat_LL(1)= 1_pr/rho_tri_R
! 21/08/2017 fix last point to critical point
        T_sat_sat(NNN_sat_LL) = T_cr
        v_Lsat_LL(NNN_sat_LL) = 1_pr/rho_cr
        vap_sat_LL(NNN_sat_LL)= 1_pr/rho_cr
!
        T_sat_sat(NNN_sat_LL-1) = 304.1281
        v_Lsat_LL(NNN_sat_LL-1) = 1_pr/rho_cr - 2d-5 
        vap_sat_LL(NNN_sat_LL-1)= 1_pr/rho_cr + 2d-5
! 20/05/2018 fix (NNN_sat_LL-1) point value
        DO i=2, NNN_sat_LL-2
              T_guess_sat = T_sat_sat(i-1)+4d-6
              v_guess_sat = v_Lsat_LL(i-1)!+1d-6
              vap_guess_sat = vap_sat_LL(i-1)!-1d-6
!print*, i, T_guess_sat, v_guess_sat,vap_guess_sat
!         
              CALL New_Rap3D(1,v_Lsat_LL(i),vap_sat_LL(i),T_sat_sat(i),&
              & res_sat_LL(i), Niter, exitflag, y_mesh_sat_LL(i),in_2,&
              & v_guess_sat, vap_guess_sat,T_guess_sat)

!              CALL New_Rap3D(1,v_Lsat_LL(i),vap_sat_LL(i),T_sat_sat(i),&
!              & res_sat_LL(i), Niter, exitflag, y_mesh_sat_LL(i),in_2,&
!              & v_Lsat_LL(i), vap_sat_LL(i), T_sat_sat(i))
!
!print*, i, T_sat_sat(i), v_Lsat_LL(i), vap_sat_LL(i)
!
              IF (res_sat_LL(i) > res_ref) THEN
                print*, "right_sat_res", res_sat_LL(i), "iter", Niter,&
              &         'T=',T_sat_sat(i),i
                print*, 'Tguess',T_guess_sat,'vlquess',v_guess_sat,vap_guess_sat
                print*,'IN LL CONSTRUCTION'
                STOP
              ENDIF
!
        END DO
!
!
! META: compute spinodal liquid between  -290;004 - -190.3 (kj/kg)
!
!e = -427.18 - -290.004  (kj/kg) p = 0
!      T_guess_sat = 263.0
!      v_guess_sat = 1.1e-3_pr
! DO i = 1, 172
!    CALL New_Rap2D(4, T_liq_meta(i), v_liq_meta(i), &
!              & res, N, exitflag, y_mesh_sat_LL(i),in_2,&
!              & T_guess_sat,v_guess_sat)
!!
!   IF (res > 1e-5) THEN
!       print*,'LL_sat_spin-Convergence failed calculating T_sat_sat at spinodal(',i,')'
!       print*,'resnorm     = ',res ,'N_iter = ',N
!       STOP
!   ENDIF
!      T_guess_sat = T_liq_meta(i)
!      v_guess_sat = v_liq_meta(i)+0.1e-4_pr
!      CALL pressure(T_liq_meta(i),v_liq_meta(i), press)
!   print*, 'meta T_liqmeta', T_liq_meta(i), 'vliqmeta', v_liq_meta(i), y_mesh_sat_LL(i),i
!   print*,' press', press
!    T_liq_meta(i) = T_sat_sat(i)
!    v_liq_meta(i) = v_Lsat_LL(i)
! ENDDO
!STOP
!
!
!
!
!e = -290.004 - -201.476 (kj/kg) dp/dv_T = 0
!      T_guess_sat = 275.0
!      v_guess_sat = v_tri_L +1e-4_pr
! DO i = 173, 284
!!
!        CALL New_Rap2D(3, T_liq_meta(i), v_liq_meta(i), &
!              & res, N, exitflag, y_mesh_sat_LL(i),in_2,&
!              & T_guess_sat,v_guess_sat)
!!
!   IF (res > 1e-5) THEN
!       print*,'LL_sat_spin-Convergence failed calculating T_sat_sat at spinodal(',i,')'
!       print*,'resnorm     = ',res ,'N_iter = ',N
!       STOP
!   ENDIF
!   IF (i<200) THEN
!      T_guess_sat = T_liq_meta(i)
!      v_guess_sat = v_liq_meta(i)+1e-4_pr
!!   ELSEIF (i>=284) THEN
!!      T_guess_sat = T_liq_meta(i)+0.1_pr
!!      v_guess_sat = v_liq_meta(i)
!   ELSE 
!      T_guess_sat = T_liq_meta(i)
!      v_guess_sat = v_liq_meta(i)-1e-4_pr
   
!   ENDIF
!      CALL pressure(T_liq_meta(i),v_liq_meta(i), press)
!   print*, 'meta T_liqmeta', T_liq_meta(i), 'vliqmeta', v_liq_meta(i), y_mesh_sat_LL(i),i
!   print*,' press', press
!   print*, 'sat', v_Lsat_LL(i), T_sat_sat(i)
! ENDDO
!!e = -201.476 - -190.3 (kj/kg) saturation line
!   DO i = 285, NNN_sat_LL
!      T_liq_meta(i) = T_sat_sat(i)
!      v_liq_meta(i) = v_Lsat_LL(i)
! ENDDO
!!   v_liq_meta(NNN_sat_LL)  = 1_pr/rho_cr
!
!
!print*, 'start p_max spline'
! P_max
!
!
        T_guess(1,1) = T_tri
        v_guess(1,1) = 1_pr/rho_tri_L
!        
        DO i=1,NNN_sat_LL
!        
              CALL New_Rap2D(2, T_sat_pmax(i), v_Lpmax_LL(i), &
              & res_pmax_LL(i), Niter, exitflag, p_max, y_mesh_sat_LL(i),&
              & T_guess(i,1), v_guess(i,1))
!
              IF (res_pmax_LL(i) > res_ref) THEN
                print*, "left_pmax_res IN LL ", res_pmax_LL(i), "iter", Niter
                STOP
              ENDIF
              T_guess(i+1,1) = T_sat_pmax(i)
              v_guess(i+1,1) = v_Lpmax_LL(i)
!                
         END DO
         
!
!
! construction of spline coefficients associated to saturation
! curve nodes(What I need), meta curve nodes and pmax curve nodes(What I  need)
!
DO i = 1, NNN_LL-1
   j = ord_spline * (i-1) + 1
   CALL polyfit(spline_Lsat_LL(:,i), y_mesh_sat_LL(j:j+ord_spline),v_Lsat_LL(j:j+ord_spline), ord_spline)
!   CALL polyfit(spline_Lsat_LL(:,i), y_mesh_sat_LL(j:j+3),LOG10(v_Lsat_LL(j:j+3)), ord_spline)
!   CALL polyfit(spline_meta_LL(:,i), y_mesh_sat_LL(j:j+ord_spline),v_liq_meta(j:j+ord_spline), ord_spline)
   CALL polyfit(spline_pmax_LL(:,i), y_mesh_sat_LL(j:j+ord_spline),v_Lpmax_LL(j:j+ord_spline), ord_spline)
ENDDO
!print*,'------------------------------------------------------'
print*,           'LL GRID FINISH'
!print*,'------------------------------------------------------'
!
!
!
      END SUBROUTINE grid_construction_left_low

! ===================================================================
!
!                      Grid_construction_Right 
!
! ===================================================================
!
! Region Right (R): 
!
! From the Triple Point specific internal energy in the vapour region
! up to the specific internal energy value referred to the maximum point
! on the saturation curve.
! Bounded by the saturated vapour curve and the minimum pressure line
!
! note: 23/11/2017 equidistance on vvv_R for derivatives
! ===================================================================
SUBROUTINE grid_construction_right()

     USE def_constants
     USE def_variables
     USE non_linear_solvers
     USE properties
     USE grid_functions
!        
      IMPLICIT NONE
!
INTEGER                           ::  i, j, Niter, exitflag
INTEGER, DIMENSION (NNN_R,MMM_R)  ::  res_R
!
REAL(pr)   ::  u_min, res, delta, T_guess,v_guess,  vliq,vliq_guess,&
&              sound, press, temp, out_2,in_2 
!
REAL(pr), DIMENSION (NNN_sat_R) :: T_sat_sat, T_pmin,  res_sp
REAL(pr), DIMENSION (NNN_R,MMM_R) ::  vvv_log
REAL(pr), DIMENsION (NNN_R) :: v_max, v_min
!
! data used for bicubic interpolation
!
!REAL(pr) :: v1, v2, v3, v4, u1, u2, u3, u4
!REAL(pr) :: F1, F2, F3, F4, G1, G2, G3, G4
!REAL(pr) :: a1, a2, a3, a4, b1, b2, b3, b4
!REAL(pr) :: dF1v, dF2v, dF3v, dF4v, dF1u, dF2u, dF3u, dF4u, dF1vu, dF2vu,dF3vu, dF4vu
!REAL(pr) :: dF1vv, dF2vv, dF3vv, dF4vv, dF1uu, dF2uu, dF3uu, dF4uu
!REAL(pr) :: dF1x, dF2x, dF3x, dF4x, dF1y, dF2y, dF3y, dF4y, dF1xy, dF2xy,dF3xy, dF4xy
!REAL(pr), DIMENSION (4, 4) :: A_bicub, C_bicub
!
!--------------------------------------------------
! 
!1) DEFINITION OF ARRAY u:
!
!--------------------------------------------------
!
u_min = e_tri_R
!
! arrays x_mesh_R, y_mesh_R
!
delta    = (e_umax - u_min)/(NNN_R-1)
y_mesh_R = u_min + (/(i*delta, i=0,NNN_R-1)/)
delta    = (x_mesh_max - x_mesh_min)/(MMM_R-1)
x_mesh_R = x_mesh_min + (/(i*delta, i=0,MMM_R-1)/)
!
! array y_mesh_sat_R
!
delta         = (e_umax - u_min)/(NNN_sat_R-1)
y_mesh_sat_R  = u_min + (/(i*delta, i=0,NNN_sat_R-1)/)
!
!-----------------------------------------------------------------------
! 
!2) EVALUATION OF v_max(u) AND v_min(u) FOR EACH ELEMENT OF THE ARRAY u:
!
! Since the vapour part is now analyzed, v_max(u) is referred to points 
! corresponding to the p_min curve, while v_min(u) is referred to points
! associated to the saturated vapour line.vmax(1,1) = vmin(1,1)
!
!-----------------------------------------------------------------------
!
!-----------------vmax(pmin = p_tri)-----------------------------------
vvv_R(1,:) = v_tri_R
TTT_R(1,:) = T_tri
ppp_R(1,:) = p_tri
ppp_R(:,MMM_R) = p_tri
ccc_R(1,:) = c_tri_R
!
T_guess = T_tri
v_guess = v_tri_R
!
        DO i=2,NNN_R
!        
              CALL New_Rap2D(2, TTT_R(i,MMM_R), vvv_R(i,MMM_R), &
              & res, Niter, exitflag, ppp_R(i,MMM_R), y_mesh_R(i),&
              & T_guess, v_guess)
!
             CALL sound_speed(TTT_R(i,MMM_R),vvv_R(i,MMM_R), sound)
             ccc_R(i,MMM_R) = sound
!
              IF (res > res_ref) THEN
                print*, "right_R", res, i ,"flag",exitflag
                STOP
              ENDIF
              T_guess = TTT_R(i,MMM_R)
              v_guess = vvv_R(i,MMM_R)  
!       print*, "v_left", vvv_LL(i,1)
         END DO
         
!---------------------------------------------------------------------------
!---------------vmin(saturation line from triple point to umax)-----------
!
v_guess = v_tri_R
T_guess = T_tri
vliq_guess = v_tri_L
!
        DO i=2, NNN_R-1
!         
              CALL New_Rap3D(4,vliq,vvv_R(i,1),TTT_R(i,1),&
              & res, Niter, exitflag, y_mesh_R(i),in_2,&
              & vliq_guess, v_guess,T_guess)
!
              CALL pressure(TTT_R(i,1),vvv_R(i,1),press)
              ppp_R(i,1) = press
!
             CALL sound_speed(TTT_R(i,1),vvv_R(i,1), sound)
             ccc_R(i,1) = sound
!
              IF (res > res_ref) THEN
                print*, "left R", res,i, "iter", Niter
                STOP
              ENDIF
!
        v_guess = vvv_R(i,1)
        T_guess = TTT_R(i,1)
        vliq_guess = vliq
        
        END DO
        vvv_R(NNN_R,1) = v_umax
        ppp_R(NNN_R,1) = p_umax
        TTT_R(NNN_R,1) = T_umax
        ccc_R(NNN_R,1) = c_umax
        
        
!--------------------------------------------------------------------------
!------------vmin < v < vmax ---------------------------------------------
!
DO i = 2,NNN_R 
    DO j = 2,MMM_R - 1
!       vvv_log(i,j) = ((x_mesh_R(j) - x_mesh_min)/(x_mesh_max - x_mesh_min))*&
!     &               (LOG10(vvv_R(i,MMM_R))-LOG10(vvv_R(i,1)))+ LOG10(vvv_R(i,1))
!       vvv_R(i,j) = 10_pr **vvv_log(i,j)
       vvv_R(i,j) = ((x_mesh_R(j) - x_mesh_min)/(x_mesh_max - x_mesh_min))*&
  &               (vvv_R(i,MMM_R)-vvv_R(i,1))+ vvv_R(i,1)



       IF (vvv_R(i,j) .GT. vvv_R(i,MMM_R)) THEN
         print*, vvv_R(i,1),vvv_R(i,MMM_R), x_mesh_R(j)
         print*, ''
         print*, vvv_R(i,j), i, j
         print*, LOG10(vvv_R(i,1)), LOG10(vvv_R(i,MMM_R)) 
         stop
       ENDIF

    ENDDO
ENDDO
!
! ppp_R, TTT_R, ccc_R
!
T_guess = T_tri
!
        DO j=2,MMM_R-1
           DO i=2, NNN_R
!
              CALL New_Rap1D(1, temp, out_2, res, Niter,&
               & exitflag, y_mesh_R(i), T_guess,&
               & vvv_R(i,j), out_2)
!                
                TTT_R(i,j) = temp
!                
!
              CALL pressure(TTT_R(i,j),vvv_R(i,j),press)
              ppp_R(i,j) = press
!
              CALL sound_speed(TTT_R(i,j),vvv_R(i,j), sound)
              ccc_R(i,j) = sound
!
                IF (res > res_ref) THEN
                  print*, "middle R", res, i,j, "iter", Niter
                  STOP
                ENDIF
!          
        T_guess = temp
           END DO
        END DO
!
!
!
!
! grid for Cp
!
        DO j = 1,MMM_R
           DO  i = 1, NNN_R
               CALL heat_cap_p(TTT_R(i,j),vvv_R(i,j),cpcp_R(i,j))
!               
               IF ( (cpcp_R(i,j) /= cpcp_R(i,j)) .OR. (cpcp_R(i,j) <= 0.0) .OR.&
&                   (cpcp_R(i,j) >  cp_cr  ) ) THEN
                  print*,'cp no values in R (kJ/kgK)', cpcp_R(i,j)/1000.0,i,j
                  cpcp_R(i,j) = cp_cr
               ENDIF
!
             ENDDO
        ENDDO
!
!
        
!---------------------------------------------------------------- 
!
! MESH CONSTRUCTION for spline coefficients
!------------------------------------------------------------
!
v_Vsat(1) = v_tri_R
v_Vsat(NNN_sat_R) = v_umax
v_Vpmin(1) = v_tri_R
!Pmin line(right boundary)
!
T_guess = T_tri
v_guess = v_tri_R
!
DO i = 2, NNN_sat_R
!
     CALL New_Rap2D(2, T_pmin(i), v_Vpmin(i), &
     & res_sp(i), Niter, exitflag, p_tri, y_mesh_sat_R(i),&
     & T_guess, v_guess)
!
     T_guess = T_pmin(i)
     v_guess = v_Vpmin(i)
!
   IF (res_sp(i) > res_ref) THEN
       print*,'R-Convergence failed calculating v_Vpmin(',i,')'
       print*,'resnorm    = ',res_sp(i),'N_iter_New = ',Niter
   ENDIF
ENDDO
 
!
!v_Vsat(NNN_sat_R) = v_Vsat(NNN_sat_R-1)  ! near the maximum on the saturation curve
!
! saturation line
v_guess = v_tri_R
T_guess = T_tri
vliq_guess = v_tri_L
!
        DO i=2, NNN_sat_R-1
!         
              CALL New_Rap3D(4,vliq,v_Vsat(i),T_sat_sat(i),&
              & res_sp(i), Niter, exitflag, y_mesh_sat_R(i),in_2,&
              & vliq_guess, v_guess,T_guess)
!
        IF (res_sp(i) > res_ref) THEN
                print*, 'R-Convergence failed calculating v_Vsat(',i,')'
                print*,'resnorm    = ',res_sp(i),'N_iter_New = ',Niter
        ENDIF
!
        v_guess = v_Vsat(i)
        T_guess = T_sat_sat(i)
        vliq_guess = vliq
        END DO


 
      
!
! construction of spline coefficients associated to saturation curve nodes and
! pmin curve nodes
!
DO i = 1, NNN_R-1
   j = 3 * (i-1) + 1
   call polyfit(spline_Vsat(:,i), y_mesh_sat_R(j:j+3), v_Vsat (j:j+3),ord_spline)
   call polyfit(spline_pmin(:,i), y_mesh_sat_R(j:j+3), v_Vpmin(j:j+3),ord_spline)
ENDDO
!print*,'------------------------------------------------------'
print*,           'R GRID FINISH'
!print*,'------------------------------------------------------'
!
!
END SUBROUTINE grid_construction_right
!============================================================================
      SUBROUTINE grid_construction_TPH()
!============================================================================
! Region two-phase (TP)
! 
! The specific internal energy along from triple to umax. 
! The region is bounded by the saturation line LH and the left of R
! the triple point internal, point E energy. 
! 
!NNN_TPH = NNN_R 
! The bilinear mapping is used for the interpolation from physical (v,e)
! doamin to the transformed domaine (X,Y).(Bicubic can be
! considered later by using also the derivatives)
!========================================================================
!
     USE def_constants
     USE def_variables, ONLY: x_mesh_TPH,y_mesh_TPH,y_mesh_sat_TPH,v_left_TPH,&
&        spline_left_TPH,saturP,ppp_TPH,vvv_TPH,xxx_TPH,ccc_TPH,TTT_TPH,&
&        ppp_R,  TTT_R,  vvv_R,  ccc_R
!&        vL_psat_spline, vV_psat_spline,uL_psat_spline, uV_psat_spline, Tsat_psat_spline
     USE non_linear_solvers
     USE properties
     USE grid_functions
!        
      IMPLICIT NONE
!     
      REAL(pr) :: u_max, u_min , delta, deltap, vvv_TPH_log
      REAL(pr) :: ev,el,vv,vl,qual,sound,pp,ratio,press,temp,Tsat
      INTEGER  :: i,k,j_tpl, Niter, flag,j
      REAL(pr) :: duL_dp, duV_dp, dvL_dp, dvV_dp,du_dp_x,dv_dp_x
      REAL(pr) :: pguess,res, T_guess,v_six,in_2,out_2,v_guess,vliq,vliq_guess,pguess1i,dummy,pguess1




!--------------------------------------------------------------------------
!
! Construct vector y_mesh_TPL(physical domain), x_mesh_TPL(tansformed
! domain)
!
!-------------------------------------------------------------------------
        u_max = e_umax
        u_min = e_tri_R
!
        delta = (u_max - u_min) / (NNN_TPH - 1)
        y_mesh_TPH = u_min + (/(i*delta,i=0,NNN_TPH-1)/)
! 
        delta = (x_mesh_max - x_mesh_min) / (MMM_TPH -1)
        x_mesh_TPH = x_mesh_min + (/(i*delta, i=0,MMM_TPH-1)/)
!
        delta             = (u_max - u_min)/(NNN_sat_TPH-1)
        y_mesh_sat_TPH   = u_min + (/(i*delta, i=0,NNN_sat_TPH-1)/)
!
       
! Right boundary = saturation line of R
!
        vvv_TPH(:,MMM_TPH) = vvv_R(:,1)
        ppp_TPH(:,MMM_TPH) = ppp_R(:,1)
        TTT_TPH(:,MMM_TPH) = TTT_R(:,1)
        ccc_TPH(:,MMM_TPH) = ccc_R(:,1)
        xxx_TPH(:,MMM_TPH) = 1_pr
!DO i=1,NNN_TPH
!print*, i, 'eint', y_mesh_TPH(i)
!print*, vvv_TPH(i,MMM_TPH), TTT_TPH(i,MMM_TPH)
!ENDDO
!
! Left boundary == a part of right boundary of LH
        vvv_TPH(NNN_TPH,1) = v_umax
        ppp_TPH(NNN_TPH,1) = P_umax
        TTT_TPH(NNN_TPH,1) = T_umax
        ccc_TPH(NNN_TPH,1) = c_umax
!
        T_guess    = T_E 
        v_guess    = v_E
        vliq_guess = 1.117e-3_pr
        DO i=1, NNN_TPH-1
!         
         CALL New_Rap3D(4,vliq,vvv_TPH(i,1),TTT_TPH(i,1),&
     &        res, Niter, flag, y_mesh_TPH(i),in_2,&
     &        vliq_guess,v_guess,T_guess)
!
         v_guess = vvv_TPH(i,1)
         vliq_guess = vliq
         T_guess = TTT_TPH(i,1)
!
         CALL pressure(TTT_TPH(i,1),vvv_TPH(i,1),press)
         ppp_TPH(i,1) = press
!
         CALL sound_speed(TTT_TPH(i,1),vvv_TPH(i,1), sound)
         ccc_TPH(i,1) = sound
!
         IF (res > 1e-7) THEN
            print*, "Left in TPH", res, "iter", Niter
            STOP
         ENDIF
!       print*, 'e_mesh', y_mesh_TPH(i)
!      print*, i, vvv_TPH(i,1), ppp_TPH(i,1),TTT_TPH(i,1),ccc_TPH(i,1)
        END DO
        xxx_TPH(:,1) = 1_pr
!      STOP
!
! Middle points
         pguess1 = 3.8e6_pr
         DO j=2,MMM_TPH-1
          pguess = pguess1
          DO i=1, NNN_TPH-1
!
!           vvv_TPH(i,j) = ((x_mesh_TPH(j) - x_mesh_min) /&
!     &    (x_mesh_max - x_mesh_min)) *(vvv_TPH(i,MMM_TPH)-vvv_TPH(i,1))&
!     &     +vvv_TPH(i,1)
           vvv_TPH_log = ((x_mesh_TPH(j) - x_mesh_min) /&
                & (x_mesh_max - x_mesh_min)) *(log10(vvv_TPH(i,MMM_TPH))-log10(vvv_TPH(i,1)))+&
                & log10(vvv_TPH(i,1))
           vvv_TPH(i,j) = 10_pr**vvv_TPH_log
!
!      print*, vvv_TPL(i,MMM_TPL), vvv_TPL(i,1)
!      print*, y_mesh_TPL(i),vvv_TPL(i,j),pguess            
           CALL New_Rap1D(2, press, qual, res, Niter, flag,&
     &           y_mesh_TPH(i), pguess, vvv_TPH(i,j), temp)
!
           ppp_TPH(i,j) = press
           TTT_TPH(i,j) = temp
           xxx_TPH(i,j) = qual
           pguess       = press
           IF (i==2) THEN
            pguess1 = press
           ENDIF 
!
           IF (res  > 1e-7_pr) THEN
             print*, "middle points TPH", res, "iter", Niter,i,j
             STOP
           ENDIF
!          
! Speed of sound  
!         
           CALL satprop(3, press, dummy, vv, vl, ev, el)
           CALL satderiv(3, press, duL_dp, duV_dp, dvL_dp, dvV_dp)
         
!
!           qual = (vvv_TPH(i,j)-vl) / (vv-vl)
!
           ratio = ((ev - el)/(vv - vl))   ! (J/kg)/(m3/kg)
           du_dp_x = qual * duV_dp + (1_pr - qual) * duL_dp
           dv_dp_x = qual * dvV_dp + (1_pr - qual) * dvL_dp
!
           sound = SQRT((press + ratio)/(du_dp_x - ratio * dv_dp_x)) * vvv_TPH(i,j)
!
           ccc_TPH(i,j) = sound
           xxx_TPH(i,j) = qual

!
!      print*,j,i, ppp_TPH(i,j), TTT_TPH(i,j), xxx_TPH(i,j)
         END DO
        END DO
!STOP
!
! Spline line coefficient left boundary
!
        v_left_TPH(1) = v_E
!
        T_guess = T_E
        v_guess = v_E
        vliq_guess = 1.117e-3_pr
!
        DO i=2, NNN_sat_TPH
          CALL New_Rap3D(4,vliq,v_left_TPH(i),Tsat,&
      &        res, Niter, flag, y_mesh_sat_TPH(i),in_2,&
      &        vliq_guess,v_guess, T_guess)
!              
          CALL New_Rap3D(4,vliq,v_left_TPH(i),Tsat,&
      &        res,Niter,flag, y_mesh_sat_TPH(i),in_2,&
      &        vliq,v_left_TPH(i),Tsat)
!
              T_guess    = Tsat
              v_guess    = v_left_TPH(i)
              vliq_guess = vliq
!!
              IF (res > 1e-7) THEN
               print*, "Left spline TPH", res, "i", i,&
               &        'T=',Tsat
               STOP
              ENDIF
!      print*, i, v_left_TPH(i)
        END DO
!
!
      DO i = 1, NNN_TPH-1
        j = 3 * (i-1) + 1
       CALL polyfit(spline_left_TPH(:,i), y_mesh_sat_TPH(j:j+3),v_left_TPH(j:j+3),ord_spline)
!        CALL polyfit(spline_left_TPH(:,i), y_mesh_sat_TPH(j:j+3),LOG10(v_left_TPH(j:j+3)),ord_spline)
      ENDDO 
!
!     print*,'------------------------------------------------------'
     print*,           'TPH GRID FINISH'
!     print*,'------------------------------------------------------'
!
!
      END SUBROUTINE grid_construction_TPH
!============================================================================
      SUBROUTINE grid_construction_TPL()
!============================================================================
! Region two-phase (TP)
! 
! The specific internal energy along from Triple point to Critical
! point. The region is bounded by the saturation line and the triple
! pressure line, the minimum internal energy and the critical internal
! energy. 
! NNN_LL = NNN_TPL
! 
! The bilinear mapping is used for the interpolation from physical (v,e)
! doamin to the transformed domaine (X,Y).(Bicubic can be
! considered later by using also the derivatives)
!========================================================================
!
     USE def_constants
     USE def_variables, ONLY: x_mesh_TPL,y_mesh_TPL,y_mesh_Ptri_TPL, v_right_TPL,&
&        spline_right_TPL,ppp_TPL, vvv_TPL, xxx_TPL, ccc_TPL, TTT_TPL,&
&        vvv_LL, ppp_LL, ccc_LL, TTT_LL
!     &   vL_psat_spline, vV_psat_spline,uL_psat_spline, uV_psat_spline,&
!     &   Tsat_psat_spline, SaturP
     USE non_linear_solvers
     USE properties
     USE grid_functions
!        
      IMPLICIT NONE
!     
      REAL(pr) :: u_max, u_min , delta, deltap,vvv_TPL_log
      REAL(pr) :: ev,el,vv,vl,qual,sound,pp,ratio,press,temp
      INTEGER  :: i,k,j_tpl, Niter, flag,j
      REAL(pr) :: duL_dp, duV_dp, dvL_dp, dvV_dp,du_dp_x,dv_dp_x
      REAL(pr) :: pguess,res,vvguess,vlguess,Tguess,dummy
      REAL(pr) :: T_guess,v_guess,vap_guess,in_2,lower,upper
      REAL(pr), DIMENSION(NNN_TPL) :: vap_TPL



!--------------------------------------------------------------------------
!
! Construct vector y_mesh_TPL(physical domain), x_mesh_TPL(tansformed
! domain)
!
!-------------------------------------------------------------------------
        u_max = e_cr
        u_min = e_tri_L
!
        delta = (u_max - u_min) / (NNN_TPL - 1)
        y_mesh_TPL = u_min + (/(i*delta,i=0,NNN_TPL-1)/)
! 
        delta = (x_mesh_max - x_mesh_min) / (MMM_TPL -1)
        x_mesh_TPL = x_mesh_min + (/(i*delta, i=0,MMM_TPL-1)/)
!
        delta             = (u_max - u_min)/(NNN_isop_TPL-1)
        y_mesh_Ptri_TPL   = u_min + (/(i*delta, i=0,NNN_isop_TPL-1)/)
!
!
! Bottom point
         ccc_TPL(1,:) = c_tri_L
         ppp_TPL(1,:) = p_tri
         vvv_TPL(1,:) = v_tri_L
         TTT_TPL(1,:) = T_tri
         xxx_TPL(1,:) = 0_pr
!
! Right boundary = iso triple pressure line
        ev = e_tri_R
        el = e_tri_L
        vv = v_tri_R
        vl = v_tri_L
        ppp_TPL(:,MMM_TPL) = P_tri
        TTT_TPL(:,MMM_TPL) = T_tri
        DO k=2,NNN_TPL
!        
           xxx_TPL(k,MMM_TPL) = (y_mesh_TPL(k) - el) / (ev - el)
           qual = (y_mesh_TPL(k) - el) / (ev - el)
           vvv_TPL(k,MMM_TPL) = qual*vv + (1_pr-qual)*vl 
! Speed of sound  
!
           CALL satderiv(3, ppp_TPL(k,MMM_TPL), duL_dp, duV_dp, dvL_dp, dvV_dp)
!
           ratio = ((ev - el)/(vv - vl))   ! (J/kg)/(m3/kg)
           du_dp_x = qual * duV_dp + (1_pr - qual) * duL_dp
           dv_dp_x = qual * dvV_dp + (1_pr - qual) * dvL_dp
!
           sound = SQRT((P_tri + ratio)/(du_dp_x - ratio * dv_dp_x)) * vvv_TPL(k,MMM_TPL)
!
           ccc_TPL(k,MMM_TPL) = sound
!      print*,k,'v', vvv_TPL(k,MMM_TPL),'x',qual,'sound',ccc_TPL(k,MMM_TPL),y_mesh_TPL(k)
        END DO
!      STOP
!
!
! Left boundary
!
        vvv_TPL(NNN_TPL,1) = 1_pr/rho_cr
        TTT_TPL(NNN_TPL,1) = T_cr
        ppp_TPL(NNN_TPL,1) = P_cr
        ccc_TPL(NNN_TPL,1) = c_cr
        xxx_TPL(:,1)       = 0_pr
!
         T_guess   = T_tri
         v_guess   = 1_pr / rho_tri_L
         vap_guess = 1_pr / rho_tri_R
          DO i=2, NNN_TPL-1
!         
              CALL New_Rap3D(1,vvv_TPL(i,1),vap_TPL(i),TTT_TPL(i,1),&
              & res, Niter, flag, y_mesh_TPL(i),in_2,&
              & v_guess, vap_guess,T_guess)
!
              T_guess   = TTT_TPL(i,1)
              v_guess   = vvv_TPL(i,1)
              vap_guess = vap_TPL(i)

              CALL pressure(TTT_TPL(i,1),vvv_TPL(i,1),press)
              ppp_TPL(i,1) = press
!
              CALL sound_speed(TTT_TPL(i,1),vvv_TPL(i,1), sound)
              ccc_TPL(i,1) = sound
!
!        print*, "vap_v", vap_LL(i)
              IF (res > res_ref) THEN
                print*, "res in TPL left", res, "iter", Niter
                print*, 'i',i,'v',vvv_TPL(i,1),'vap',vap_TPL(i),'e',y_mesh_TPL(i)
                STOP
              ENDIF
!
!        print*, "left boundary", vvv_TPL(i,1), 't_right',TTT_TPL(i,1)
!        print*, 'e', y_mesh_TPL(i),i
        END DO

!STOP
!              
! Middle points

!         DO j=2,MMM_TPL
          DO i=2, NNN_TPL
!              pguess = 0.6e6_pr
              pguess = ppp_TPL(i,1) - 0.0001e6_pr
!              pguess = P_tri + 0.00001e6_pr
!          DO i=2, NNN_TPL
           DO j=2,MMM_TPL-1
!
!           vvv_TPL(i,j) = ((x_mesh_TPL(j) - x_mesh_min) /&
!     &    (x_mesh_max - x_mesh_min)) *(vvv_TPL(i,MMM_TPL)-vvv_TPL(i,1))&
!     &     +vvv_TPL(i,1)
           vvv_TPL_log  = ((x_mesh_TPL(j) - x_mesh_min) /&
     &     (x_mesh_max - x_mesh_min)) *(log10(vvv_TPL(i,MMM_TPL))-log10(vvv_TPL(i,1)))+&
     &      log10(vvv_TPL(i,1))
           vvv_TPL(i,j) = 10_pr**vvv_TPL_log
!
!      print*, vvv_TPL(i,MMM_TPL), vvv_TPL(i,1)
!      print*,i,j, y_mesh_TPL(i),vvv_TPL(i,j),pguess            
!           CALL New_Rap1D(2, press, qual, res, Niter, flag,&
!     &                    y_mesh_TPL(i), pguess, vvv_TPL(i,j), temp)
!
           lower = p_tri 
           upper = p_cr-0.001e6_pr
!           upper = pguess + 1.0e6_pr
!      print*, lower,upper, vvv_TPL(i,j),y_mesh_TPL(i)
           CALL BrentRoots(1, press, temp, res, Niter, y_mesh_TPL(i), lower, upper, vvv_TPL(i,j), dummy)
!
            IF (res  > 1e-10) THEN
             print*, "middle points TPL", res, "iter", Niter,i,j
             print*, 'v',vvv_TPL(i,j),'u',y_mesh_TPL(i), pguess, press
             !STOP
           ENDIF
           ppp_TPL(i,j) = press
           TTT_TPL(i,j) = temp
           pguess       = press !- 0.0003d6
!           pguess       = press + 0.00014d6
!          
! Speed of sound  
!       
           CALL satprop(3, press, dummy, vv, vl, ev, el) 
           CALL satderiv(3, press, duL_dp, duV_dp, dvL_dp, dvV_dp)
!
           qual = (vvv_TPL(i,j)-vl) / (vv-vl)
           ratio = ((ev - el)/(vv - vl))   ! (J/kg)/(m3/kg)
           du_dp_x = qual * duV_dp + (1_pr - qual) * duL_dp
           dv_dp_x = qual * dvV_dp + (1_pr - qual) * dvL_dp
!
           sound = SQRT((press + ratio)/(du_dp_x - ratio * dv_dp_x)) * vvv_TPL(i,j)
!
           xxx_TPL(i,j) = qual
           ccc_TPL(i,j) = sound
!           xxx_TPL(i,j) = qual
!
!      print*,j,i, 'p,t,x,c',ppp_TPL(i,j), TTT_TPL(i,j), xxx_TPL(i,j),ccc_TPL(i,j)
!      print*,j,i, press + ratio,du_dp_x - ratio * dv_dp_x
!      print*,j,i, 'ev,el,vv,vl',ev,el, vv, vl
!      STOP 
          END DO
!      STOP
         END DO

!  print*, 'TPL','max-1,1', y_mesh_TPL(NNN_TPL-1),  vvv_TPL(NNN_TPL-1,1),&
!&                          TTT_TPL   (NNN_TPL-1,1),ppp_TPL(NNN_TPL-1,1),ccc_TPL(NNN_TPL-1,1)
!  print*, 'TPL','max-1,2   ', y_mesh_TPL(NNN_TPL-1),  vvv_TPL(NNN_TPL-1,2),&
!&                          TTT_TPL   (NNN_TPL-1,2),ppp_TPL(NNN_TPL-1,2),ccc_TPL(NNN_TPL-1,2)
!  print*, 'TPL','max,2   ', y_mesh_TPL(NNN_TPL),  vvv_TPL(NNN_TPL,2),&
!&                          TTT_TPL   (NNN_TPL,2),ppp_TPL(NNN_TPL,2),ccc_TPL(NNN_TPL,2)


!
! Spline line coefficient right boundary
!
        ev = e_tri_R
        el = e_tri_L
        vv = v_tri_R
        vl = v_tri_L 
       DO i=1,NNN_isop_TPL
           qual = (y_mesh_Ptri_TPL(i) - el) / (ev - el)
           v_right_TPL(i) = qual*vv + (1_pr-qual)*vl
       ENDDO
       DO i = 1, NNN_TPL-1
          j = ord_spline * (i-1) + 1
          CALL polyfit(spline_right_TPL(:,i), &
     &               y_mesh_Ptri_TPL(j:j+ord_spline),&
     &               v_right_TPL(j:j+ord_spline), ord_spline)
       ENDDO
!     
!     print*,'------------------------------------------------------'
     print*,           'TPL GRID FINISH'
!     print*,'------------------------------------------------------'
!
!
      END SUBROUTINE grid_construction_TPL
!============================================================================
      SUBROUTINE grid_construction_TPM()
!============================================================================
! Region two-phase (TP)
! 
! The specific internal energy along from critical point to triple
! point. The region is bounded by the saturation line LH and the triple
! pressure line, the critical internal, point E energy. 
! 
! 
! The bilinear mapping is used for the interpolation from physical (v,e)
! doamin to the transformed domaine (X,Y).(Bicubic can be
! considered later by using also the derivatives)
!========================================================================
!
     USE def_constants, ONLY: pr,ord_spline,e_tri_R,e_cr,x_mesh_max,x_mesh_min,&
&                             e_tri_R,e_tri_L,v_tri_R,v_tri_L,P_tri,T_tri,c_cr,MMM_TPM,NNN_TPM,NNN_sat_TPM,&
&                             P_cr,T_cr,rho_cr
     USE def_variables, ONLY: x_mesh_TPM,y_mesh_TPM,y_mesh_sat_TPM,v_right_TPM,v_left_TPM,&
&        spline_right_TPM,spline_left_TPM,saturP,ppp_TPM,vvv_TPM,xxx_TPM,ccc_TPM,TTT_TPM
!&        vL_psat_spline, vV_psat_spline,uL_psat_spline, uV_psat_spline, Tsat_psat_spline
     USE non_linear_solvers,ONLY: New_Rap3D, BrentRoots
     USE properties, ONLY: pressure,sound_speed,satderiv,satprop
     USE grid_functions,ONLY: polyfit
!        
      IMPLICIT NONE
!     
      REAL(pr) :: u_max, u_min , delta, deltap, vvv_TPM_log
      REAL(pr) :: ev,el,vv,vl,qual,sound,pp,ratio,press,temp,Tsat
      INTEGER  :: i,k,j_tpl, Niter, flag,j
      REAL(pr) :: duL_dp, duV_dp, dvL_dp, dvV_dp,du_dp_x,dv_dp_x
      REAL(pr) :: pguess,res, T_guess,v_six,in_2,out_2,v_guess,vliq,vliq_guess,pguess1,&
&                 Tguess,vvguess,vlguess, res1,dummy,upper, lower




!--------------------------------------------------------------------------
!
! Construct vector y_mesh_TPM(physical domain), x_mesh_TPM(tansformed
! domain)
!
!-------------------------------------------------------------------------
        u_max = e_tri_R
        u_min = e_cr
!
        delta = (u_max - u_min) / (NNN_TPM - 1)
        y_mesh_TPM = u_min + (/(i*delta,i=0,NNN_TPM-1)/)
! 
        delta = (x_mesh_max - x_mesh_min) / (MMM_TPM -1)
        x_mesh_TPM = x_mesh_min + (/(i*delta, i=0,MMM_TPM-1)/)
!
        delta             = (u_max - u_min)/(NNN_sat_TPM-1)
        y_mesh_sat_TPM   = u_min + (/(i*delta, i=0,NNN_sat_TPM-1)/)
!
       
! Right boundary = iso triple pressure line
!print*, 'stat right'
        ev = e_tri_R
        el = e_tri_L
        vv = v_tri_R
        vl = v_tri_L
        ppp_TPM(:,MMM_TPM) = P_tri
        TTT_TPM(:,MMM_TPM) = T_tri
!
        DO k=1,NNN_TPM
!        
           xxx_TPM(k,MMM_TPM) = (y_mesh_TPM(k) - el) / (ev - el)
           qual = (y_mesh_TPM(k) - el) / (ev - el)
           vvv_TPM(k,MMM_TPM) = qual*vv + (1_pr-qual)*vl 
! Speed of sound  
!         
           CALL satderiv(3, ppp_TPM(k,MMM_TPM), duL_dp, duV_dp, dvL_dp, dvV_dp)
!
           ratio = ((ev - el)/(vv - vl))   ! (J/kg)/(m3/kg)
           du_dp_x = qual * duV_dp + (1_pr - qual) * duL_dp
           dv_dp_x = qual * dvV_dp + (1_pr - qual) * dvL_dp
!
           sound = SQRT((P_tri + ratio)/(du_dp_x - ratio * dv_dp_x)) * vvv_TPM(k,MMM_TPM)
!
           ccc_TPM(k,MMM_TPM) = sound
!        print*,k,'v', vvv_TPM(k,MMM_TPM),'x',qual,'sound',ccc_TPM(k,MMM_TPM),y_mesh_TPM(k) 
        END DO
!stop
!        vvv_TPM(1,MMM_TPM) = v_D
!        xxx_TPM(1,MMM_TPM) = (e_cr - el) / (ev - el)
!
! Left boundary == a part of right boundary of LH
!print*, 'stat left'
        vvv_TPM(1,1) = 1_pr/rho_cr
        ppp_TPM(1,1) = P_cr
        TTT_TPM(1,1) = T_cr
        ccc_TPM(1,1) = c_cr
        xxx_TPM(:,1) = 1_pr
!                 
!        v_six = 2.2530239912767237e-3_pr
!        DO i = 2, 18
!        ! Calculation of the volumes in the linear part for 100*100 mesh
!          vvv_TPM(i,1) = (y_mesh_TPM(i) - e_cr) / ( y_mesh_TPM(19) - e_cr) * &
!     &    (v_six - 1d0 / rho_cr) + 1d0 / rho_cr
!
!          CALL New_Rap1D(1, TTT_TPM(i,1), out_2, res, Niter, &
!     &         flag, y_mesh_TPM(i), T_cr-0.01,&
!     &         vvv_TPM(i,1), out_2)
!
!          CALL pressure(TTT_TPM(i,1),vvv_TPM(i,1),press)
!          ppp_TPM(i,1) = press
!!
!          CALL sound_speed(TTT_TPM(i,1),vvv_TPM(i,1), sound)
!          ccc_TPM(i,1) = sound
!
!          IF (res > 1e-12) THEN
!             print*, "Left in TPM", res, "iter", Niter,i
!             STOP
!          ENDIF
!
!  print*, i, vvv_TPM(i,1), ppp_TPM(i,1),TTT_TPM(i,1),ccc_TPM(i,1)
!        ENDDO
             T_guess = T_cr-0.001_pr
             v_guess = 1_pr / rho_cr + 1e-4_pr
             vliq_guess = 1_pr / rho_cr - 1e-4_pr
!             T_guess = TTT_TPM(18,1)
!             v_guess = vvv_TPM(18,1)
!             vliq_guess = 1_pr / rho_cr - 2e-4_pr
        DO i=2, NNN_TPM
!         
         CALL New_Rap3D(4,vliq,vvv_TPM(i,1),TTT_TPM(i,1),&
     &        res, Niter, flag, y_mesh_TPM(i),in_2,&
     &        vliq_guess,v_guess,T_guess)
!
         v_guess = vvv_TPM(i,1)
         vliq_guess = vliq
         T_guess = TTT_TPM(i,1)
!
         CALL pressure(TTT_TPM(i,1),vvv_TPM(i,1),press)
         ppp_TPM(i,1) = press
!
         CALL sound_speed(TTT_TPM(i,1),vvv_TPM(i,1), sound)
         ccc_TPM(i,1) = sound
!
         IF (res > 1e-7) THEN
            print*, "Left in TPM", res, "iter", Niter
            STOP
         ENDIF
!      print*, i, vvv_TPM(i,1), ppp_TPM(i,1),TTT_TPM(i,1),ccc_TPM(i,1)
        END DO
!STOP
!
!              
! Middle points
!
!
!print*, 'stat middle'
!         DO j=2,MMM_TPM-1
          DO i=1, NNN_TPM
!             pguess = ppp_TPM(i,1)
!          DO i=1, NNN_TPM
             DO j=2,MMM_TPM-1
!
!           vvv_TPM(i,j) = ((x_mesh_TPM(j) - x_mesh_min) /&
!     &    (x_mesh_max - x_mesh_min)) *(vvv_TPM(i,MMM_TPM)-vvv_TPM(i,1))&
!     &     +vvv_TPM(i,1)
           vvv_TPM_log = ((x_mesh_TPM(j) - x_mesh_min) /&
     &     (x_mesh_max - x_mesh_min)) *(log10(vvv_TPM(i,MMM_TPM))-log10(vvv_TPM(i,1)))+&
     &     log10(vvv_TPM(i,1))
           vvv_TPM(i,j) = 10_pr**vvv_TPM_log
!
!      print*, vvv_TPL(i,MMM_TPL), vvv_TPL(i,1)
!      print*, y_mesh_TPL(i),vvv_TPL(i,j),pguess            
!           CALL New_Rap1D(2, press, qual, res1, Niter, flag,&
!     &           y_mesh_TPM(i), pguess, vvv_TPM(i,j), temp)
!
           lower = P_tri
           upper = P_cr - 0.01e6_pr
!           upper = pguess+2.0e6_pr
!print*, i,j,'lower',lower,'upper',upper
           CALL BrentRoots(1, press, temp, res, Niter, y_mesh_TPM(i), lower, upper, vvv_TPM(i,j), dummy)           
!
!print*, 'v',vvv_TPM(i,j),'e',y_mesh_TPM(i), 'p,T',press,temp
!print*, ' '
           ppp_TPM(i,j) = press
           TTT_TPM(i,j) = temp
!           pguess       = press !- 1e4_pr 
!
           IF (res  > 1e-10_pr) THEN
             print*, "middle points TPM", res, "iter", Niter,i,j
             !STOP
           ENDIF
!          
! Speed of sound  
!         
           CALL satprop(3, press, dummy, vv, vl, ev, el)
           CALL satderiv(3, press, duL_dp, duV_dp, dvL_dp, dvV_dp)
!
           qual = (vvv_TPM(i,j)-vl) / (vv-vl)
!
           ratio = ((ev - el)/(vv - vl))   ! (J/kg)/(m3/kg)
           du_dp_x = qual * duV_dp + (1_pr - qual) * duL_dp
           dv_dp_x = qual * dvV_dp + (1_pr - qual) * dvL_dp
!
           sound = SQRT((press + ratio)/(du_dp_x - ratio * dv_dp_x)) * vvv_TPM(i,j)
!
           ccc_TPM(i,j) = sound
           xxx_TPM(i,j) = qual
!
!      print*,j,i, ppp_TPM(i,j), TTT_TPM(i,j), xxx_TPM(i,j)
          END DO
         END DO
!STOP
!  print*, 'TPM','1,1', y_mesh_TPM(1),  vvv_TPM(1,1),&
!&                          TTT_TPM   (1,1),ppp_TPM(1,1),ccc_TPM(1,1)
!  print*, 'TPM','2,1   ', y_mesh_TPM(2),  vvv_TPM(2,1),&
!&                          TTT_TPM   (2,1),ppp_TPM(2,1),ccc_TPM(2,1)
!  print*, 'TPM','1,2   ', y_mesh_TPM(1),  vvv_TPM(1,2),&
!&                          TTT_TPM   (1,2),ppp_TPM(1,2),ccc_TPM(1,2)
!
! Spline line coefficient right boundary
!
!print*, 'stat spline right'
        ev = e_tri_R
        el = e_tri_L
        vv = v_tri_R
        vl = v_tri_L 
       DO i=1,NNN_sat_TPM
           qual = (y_mesh_sat_TPM(i) - el) / (ev - el)
           v_right_TPM(i) = qual*vv + (1_pr-qual)*vl
       ENDDO
       DO i = 1, NNN_TPM-1
          j = ord_spline * (i-1) + 1
          CALL polyfit(spline_right_TPM(:,i), &
     &               y_mesh_sat_TPM(j:j+ord_spline),&
     &               v_right_TPM(j:j+ord_spline), ord_spline)
       ENDDO
! 
! Spline line coefficient left boundary
!
!print*, 'stat spline left'
        v_left_TPM(1) = 1_pr/rho_cr

!        T_guess = T_cr - 0.0001_pr
!        v_guess =  1_pr/rho_cr + 1e-5_pr
!        vliq_guess = 1_pr/rho_cr - 1e-5_pr
!
! USE test_grid to compute T_guess, v_guess, vliq_guess
        T_guess = 304.1281 
        v_guess =  2.1443612972628459E-003 
        vliq_guess = 2.1322415401290890E-003 

        DO i=2, NNN_sat_TPM
!              T_guess_sat = T_sat_sat(i-1)
!              v_guess_sat = v_Lsat_LH(i-1)
!              vliq_guess_sat = vliq_sat_LH(i-1)
!           IF( i == 2) THEN
!print*,i, 'in', y_mesh_sat_TPM(i),in_2,vliq_guess,v_guess, T_guess

          CALL New_Rap3D(4,vliq,v_left_TPM(i),Tsat,&
      &        res, Niter, flag, y_mesh_sat_TPM(i),in_2,&
      &        vliq_guess,v_guess, T_guess)
!
!print*, 'out', vliq,v_left_TPM(i),Tsat,res,Niter,flag              

          CALL New_Rap3D(4,vliq,v_left_TPM(i),Tsat,&
      &        res,Niter,flag, y_mesh_sat_TPM(i),in_2,&
      &        vliq,v_left_TPM(i),Tsat)
!
!           ELSE
! 
!               CALL New_Rap3D(4,vliq_sat_LH(i),v_Lsat_LH(i),T_sat_sat(i),&
!              & res_sat_LH(i), Niter, exitflag, y_mesh_sat_LH(i),in_2,&
!              & vliq_guess_sat,v_guess_sat, T_guess_sat)
!           ENDIF

              T_guess    = Tsat
              v_guess    = v_left_TPM(i)
              vliq_guess = vliq
!
              IF (res > 1e-8) THEN
               print*, "Left spline TPM", res, "i", i,&
               &        'T=',Tsat
               STOP
              ENDIF
!      print*, i, v_left_TPM(i)
        END DO
!
!
      DO i = 1, NNN_TPM-1
        j = 3 * (i-1) + 1
        CALL polyfit(spline_right_TPM(:,i), y_mesh_sat_TPM(j:j+3),v_right_TPM(j:j+3),ord_spline)
       CALL polyfit(spline_left_TPM(:,i), y_mesh_sat_TPM(j:j+3),v_left_TPM(j:j+3),ord_spline)
!        CALL polyfit(spline_left_TPM(:,i), y_mesh_sat_TPM(j:j+3),LOG10(v_left_TPM(j:j+3)),ord_spline)
      ENDDO 
!
!     print*,'------------------------------------------------------'
     print*,           'TPM GRID FINISH'
!     print*,'------------------------------------------------------'
!
!
      END SUBROUTINE grid_construction_TPM
!===========================================================================
!@ Module to create the grid in (e,v) domaine for LL, LH, R, HT and TP 
!@ The values of the properties (e,v,T,P,c) are computed by EoS Span-Wagner
!@ and available at each node of the grid.
!==========================================================================
MODULE Grid
!
!        USE def_constants
!        USE def_variables
!        USE non_linear_solvers
!      
        IMPLICIT NONE
!
        PRIVATE
!
        PUBLIC MAKE_GRID
CONTAINS
!       
!
!
!==========================================================================
        SUBROUTINE MAKE_GRID()
!==========================================================================
!
         USE saturation, ONLY: sat_curve, saturation_curve
!         USE mod_param_defs
!         USE mod_error, ONLY: print_error_and_quit, print_message
         IMPLICIT NONE

!         CHARACTER(LEN=strl) :: message



                CALL grid_construction_left_low
                CALL grid_construction_left_high
                CALL grid_construction_right
                CALL grid_construction_high_temperature
                CALL saturation_curve
!                CALL sat_curve
                CALL grid_construction_TPL
                CALL grid_construction_TPM
                CALL grid_construction_TPH
!
         print*,  " ----> Look-up table CO2 MESH CONSTRUCTION ----"
!         CALL print_message ( message )
!
        END SUBROUTINE MAKE_GRID
!
!
END MODULE Grid
MODULE interp_functions
!
     USE def_variables
     USE def_constants

     IMPLICIT NONE
     PRIVATE
     PUBLIC :: Lin_int_Left_Low ,Lin_int_Left_High,Lin_int_Log10,&
&              Lin_TP_Log10,Lin_TP,Lin_int
!
!
     CONTAINS
!
! ===================================================================
!
!                         Lin_int_Left_Low
!
! ===================================================================
!
! It receives as input a couple of values (u_in, v_in),
! identifies the cell of the grid within the point is, and, finally,
! evaluates properties using the matrices already computed, by using
! a bilinear interpolation between the vertices of the cell.
!
! * Lin_int_Left_Low - linear scaling transformation and spline 
!                      coefficients "linearly" determined
! ===================================================================
SUBROUTINE Lin_int_Left_Low(T_out, p_out, c_out, u_in, v_in)
!
! Global Variables
REAL(pr), INTENT(OUT) :: T_out, p_out, c_out
REAL(pr), INTENT(IN)  :: u_in, v_in
!
! Local Variables
INTEGER :: i, j
REAL(pr) :: x_mesh_test, delta_u, delta_v, v_min_li, v_max_li,v_max_li_log, &
&           T_down_left, T_down_right, T_up_left, T_up_right, &
&           p_down_left, p_down_right, p_up_left, p_up_right, &
&           c_down_left, c_down_right, c_up_left, c_up_right, &
&           DEN, A, B, D, E
!
! to identify the cell within the test-point is:
!
delta_u = y_mesh_LL(2) - y_mesh_LL(1)
i = INT((u_in - y_mesh_LL(1))/delta_u) + 1
!
! once that the interval on the vertical axis has been identified, 
! it is possible to know the spline coefficients associated to it. 
! By simply using them it is possible to evaluate the v_min_li 
! (related to the pmax curve) and the v_max_li 
! (related to the sat curve) for that u_in:
!
v_min_li = 0_pr
v_max_li = 0_pr
v_max_li_log = 0_pr
!
!
DO j = 1, ord_spline + 1
   v_min_li = v_min_li + spline_pmax_LL(ord_spline+2-j,i) * u_in**(j-1)
!Evaluate Vmin e Vmax, on the row i(high already identified)
   v_max_li = v_max_li + spline_Lsat_LL(ord_spline+2-j,i) * u_in**(j-1)
!   v_max_li_log = v_max_li_log + spline_Lsat_LL(ord_spline+2-j,i) * u_in**(j-1)
!   v_max_li     = 10_pr ** v_max_li_log
!Approximated through the spline 
ENDDO
!
! Evaluation of x_mesh_test: Lin_int_Left_Low
! We have the X to identify
x_mesh_test = ((x_mesh_LL(MMM_LL) - x_mesh_LL(1)) / &   
& (v_max_li - v_min_li)) * (v_in - v_min_li) + x_mesh_LL(1)
!x_mesh_test = ((x_mesh_LL(MMM_LL) - x_mesh_LL(1)) / (LOG10(v_max_li) - LOG10(v_min_li)))&
!&* (LOG10(v_in) - LOG10(v_min_li)) +  x_mesh_LL(1)
!
! to identify the interval on the horizontal axis
delta_v = x_mesh_LL(2) - x_mesh_LL(1)
j = INT((x_mesh_test - x_mesh_LL(1))/delta_v) + 1 !X of the cell identified
! 
! once that the cell has been identified, 
! it is possible to evaluate properties at the vertices:
T_down_left  = TTT_LL(i,j)
T_down_right = TTT_LL(i,j+1)
T_up_left    = TTT_LL(i+1,j)
T_up_right   = TTT_LL(i+1,j+1)
!
p_down_left  = ppp_LL(i,j)
p_down_right = ppp_LL(i,j+1)
p_up_left    = ppp_LL(i+1,j)
p_up_right   = ppp_LL(i+1,j+1)
!
c_down_left  = ccc_LL(i,j)
c_down_right = ccc_LL(i,j+1)
c_up_left    = ccc_LL(i+1,j)
c_up_right   = ccc_LL(i+1,j+1)
!
! Bilinear Interpolation:
!
DEN = (x_mesh_LL(j+1)- x_mesh_LL(j))*(y_mesh_LL(i)- y_mesh_LL(i+1))
A   = (x_mesh_LL(j+1)- x_mesh_test) *(y_mesh_LL(i)- u_in)
B   = (x_mesh_test   - x_mesh_LL(j))*(y_mesh_LL(i)- u_in)
D   = (x_mesh_LL(j+1)- x_mesh_test) *(u_in - y_mesh_LL(i+1))
E   = (x_mesh_test   - x_mesh_LL(j))*(u_in - y_mesh_LL(i+1))
!
T_out = (A/DEN) * T_up_left + (B/DEN) * T_up_right + (D/DEN) * T_down_left + &
&    (E/DEN) * T_down_right
!
p_out = (A/DEN) * p_up_left + (B/DEN) * p_up_right + (D/DEN) * p_down_left + &
&    (E/DEN) * p_down_right
!
c_out = (A/DEN) * c_up_left + (B/DEN) * c_up_right + (D/DEN) * c_down_left + &
&    (E/DEN) * c_down_right
!
END SUBROUTINE Lin_int_Left_Low
!
!
! ===================================================================
!
!                              Lin_int_Left_High
!
! ===================================================================
!
! It receives as input a couple of values (u_in, v_in),
! identifies the cell of the grid within the point is, and, finally,
! evaluates properties using the matrices already computed, by using
! a bilinear interpolation between the vertices of the cell.
!
! * Lin_int_Left_High - linear scaling transformation and spline 
!                       coefficients "logaritmically" determined
!                       at the saturation
! ===================================================================
SUBROUTINE Lin_int_Left_High(T_out, p_out, c_out, u_in, v_in)
!
!
! Global Variables
REAL(pr), INTENT(OUT)  :: T_out, p_out, c_out
REAL(pr), INTENT(IN)    :: u_in, v_in
!
! Local Variables
INTEGER  :: i, j
REAL(pr)  :: x_mesh_test, delta_u, delta_v, v_min_li, v_max_li, v_max_li_log, &
&           T_down_left, T_down_right, T_up_left, T_up_right, &
&           p_down_left, p_down_right, p_up_left, p_up_right, &
&           c_down_left, c_down_right, c_up_left, c_up_right, &
&           DEN, A, B, D, E
!
!
! to identify the cell within the test-point is:
!
delta_u = y_mesh_LH(2)     - y_mesh_LH(1)
i       = INT((u_in - y_mesh_LH(1))/delta_u) + 1
!
! Initialization of v_min_li and v_max_li
v_min_li     = 0_pr
v_max_li     = 0_pr
v_max_li_log = 0_pr
!
DO j = 1, ord_spline + 1
   v_min_li     = v_min_li     + spline_pmax_LH(ord_spline+2-j,i) * u_in**(j-1)
   v_max_li     = v_max_li     + spline_Lsat_LH(ord_spline+2-j,i) * u_in**(j-1)
!   v_max_li_log = v_max_li_log + spline_Lsat_LH(ord_spline+2-j,i) * u_in**(j-1)
!   v_max_li     = 10_pr ** v_max_li_log
ENDDO
!
! Evaluation of x_mesh_test:
! In the middle of the LH region v is discretized logarithmic
x_mesh_test = ((x_mesh_LH(MMM_LH) - x_mesh_LH(1)) / (LOG10(v_max_li) - LOG10(v_min_li)))&
&* (LOG10(v_in) - LOG10(v_min_li)) +  x_mesh_LH(1)
!x_mesh_test = ((x_mesh_LH(MMM_LH) - x_mesh_LH(1)) / &
!& (v_max_li - v_min_li)) * (v_in - v_min_li) + x_mesh_LH(1)
!
! to identify the interval on the horizontal axis
delta_v = x_mesh_LH(2)     - x_mesh_LH(1)
j       = INT((x_mesh_test - x_mesh_LH(1))/delta_v) + 1
!
! once that the cell has been identified,it is possible to evaluate properties at the vertices:
T_down_left  = TTT_LH(i,j)
T_down_right = TTT_LH(i,j+1)
T_up_left    = TTT_LH(i+1,j)
T_up_right   = TTT_LH(i+1,j+1)
!
p_down_left  = ppp_LH(i,j)
p_down_right = ppp_LH(i,j+1)
p_up_left    = ppp_LH(i+1,j)
p_up_right   = ppp_LH(i+1,j+1)
!
c_down_left  = ccc_LH(i,j)
c_down_right = ccc_LH(i,j+1)
c_up_left    = ccc_LH(i+1,j)
c_up_right   = ccc_LH(i+1,j+1)
!
! Bilinear Interpolation:
!
DEN = (x_mesh_LH(j+1)- x_mesh_LH(j))* (y_mesh_LH(i)- y_mesh_LH(i+1))
A   = (x_mesh_LH(j+1)- x_mesh_test) * (y_mesh_LH(i)- u_in)
B   = (x_mesh_test   - x_mesh_LH(j))* (y_mesh_LH(i)- u_in)
D   = (x_mesh_LH(j+1)- x_mesh_test) * (u_in - y_mesh_LH(i+1))
E   = (x_mesh_test   - x_mesh_LH(j))* (u_in - y_mesh_LH(i+1))
!
T_out = (A/DEN) * T_up_left + (B/DEN) * T_up_right + (D/DEN) * T_down_left + &
&    (E/DEN) * T_down_right
!
p_out = (A/DEN) * p_up_left + (B/DEN) * p_up_right + (D/DEN) * p_down_left + &
&    (E/DEN) * p_down_right
!
c_out = (A/DEN) * c_up_left + (B/DEN) * c_up_right + (D/DEN) * c_down_left + &
&    (E/DEN) * c_down_right
!
END SUBROUTINE Lin_int_Left_High
!
!
!
! ===================================================================
!
!                              Lin_int_Log10 
!
! ===================================================================
!
! It receives as input a couple of values (u_in, v_in),
! identifies the cell of the grid within the point is, and, finally,
! evaluates properties using the matrices already computed, by using
! a bilinear interpolation between the vertices of the cell.
!
! * Lin_int_Log10 - log scaling transformation
! note : 23/23/2017 not log scaling any more 
! ===================================================================
!
SUBROUTINE Lin_int_Log10(T_out, p_out, c_out, u_in, v_in, NNN, MMM, x_mesh,&
&y_mesh, spline_pmin, spline_Vsat, TTT, ppp, ccc)
!
! Global Variables
REAL(pr), INTENT(OUT) :: T_out, p_out, c_out
REAL(pr), INTENT(IN)  :: u_in, v_in
INTEGER, INTENT(IN)  :: NNN, MMM
REAL(pr), DIMENSION(NNN), INTENT(IN)  :: y_mesh
REAL(pr), DIMENSION(MMM), INTENT(IN)  :: x_mesh
REAL(pr), DIMENSION(ord_spline+1,NNN-1), INTENT(IN) :: spline_pmin, spline_Vsat
REAL(pr), DIMENSION(NNN,MMM), INTENT(IN) :: TTT, ppp, ccc
!
! Local Variables
INTEGER  :: i, j
REAL(pr)  :: x_mesh_test, delta_u, delta_v, v_min_li, v_max_li, &
&            T_down_left, T_down_right, T_up_left, T_up_right, &
&            p_down_left, p_down_right, p_up_left, p_up_right, &
&            c_down_left, c_down_right, c_up_left, c_up_right, &
&            DEN, A, B, D, E
!
! to identify the cell within the test-point is:
!
delta_u = y_mesh(2) - y_mesh(1)
i       = INT((u_in - y_mesh(1))/delta_u) + 1 ! to identify the interval on the vertical axis
!
! Initialization of v_min_li and v_max_li
v_min_li = 0_pr
v_max_li = 0_pr
!
DO j = 1, ord_spline + 1
   v_min_li = v_min_li + spline_Vsat(ord_spline+2-j,i) * u_in**(j-1)
   v_max_li = v_max_li + spline_pmin(ord_spline+2-j,i) * u_in**(j-1)
ENDDO
!
! Evaluation of x_mesh_test:
!
x_mesh_test = ((x_mesh(MMM) - x_mesh(1)) / (LOG10(v_max_li) - LOG10(v_min_li)))&
&* (LOG10(v_in) - LOG10(v_min_li)) +  x_mesh(1)
!
!x_mesh_test = ((x_mesh(MMM) - x_mesh(1)) / (v_max_li - v_min_li))&
!&* (v_in - v_min_li) +  x_mesh(1)
!
delta_v = x_mesh(2) - x_mesh(1)
j = INT((x_mesh_test - x_mesh(1))/delta_v) + 1 ! to identify the interval on the horizontal axis
!
!
! once that the cell has been identified, 
! it is possible to evaluate properties at the vertices:
!
T_down_left  = TTT(i,j)
T_down_right = TTT(i,j+1)
T_up_left    = TTT(i+1,j)
T_up_right   = TTT(i+1,j+1)
!
p_down_left  = ppp(i,j)
p_down_right = ppp(i,j+1)
p_up_left    = ppp(i+1,j)
p_up_right   = ppp(i+1,j+1)
!
c_down_left  = ccc(i,j)
c_down_right = ccc(i,j+1)
c_up_left    = ccc(i+1,j)
c_up_right   = ccc(i+1,j+1)
!
! Bilinear Interpolation:
!
DEN = (x_mesh(j+1) - x_mesh(j))   * (y_mesh(i) - y_mesh(i+1))
A   = (x_mesh(j+1) - x_mesh_test) * (y_mesh(i) - u_in)
B   = (x_mesh_test - x_mesh(j))   * (y_mesh(i) - u_in)
D   = (x_mesh(j+1) - x_mesh_test) * (u_in - y_mesh(i+1))
E   = (x_mesh_test - x_mesh(j))   * (u_in - y_mesh(i+1))
!
T_out = (A/DEN) * T_up_left + (B/DEN) * T_up_right + (D/DEN) * T_down_left + &
&    (E/DEN) * T_down_right
!
p_out = (A/DEN) * p_up_left + (B/DEN) * p_up_right + (D/DEN) * p_down_left + &
&    (E/DEN) * p_down_right
!
c_out = (A/DEN) * c_up_left + (B/DEN) * c_up_right + (D/DEN) * c_down_left + &
&    (E/DEN) * c_down_right
!
END SUBROUTINE Lin_int_Log10
!
!=============================================================================
!
!Bilinear_interp
!
!============================================================================
SUBROUTINE Lin_int(T_out, p_out, c_out, u_in, v_in, NNN, MMM, x_mesh,&
&y_mesh, spline_pmin, spline_Vsat, TTT, ppp, ccc)
!
! Global Variables
REAL(pr), INTENT(OUT) :: T_out, p_out, c_out
REAL(pr), INTENT(IN)  :: u_in, v_in
INTEGER, INTENT(IN)  :: NNN, MMM
REAL(pr), DIMENSION(NNN), INTENT(IN)  :: y_mesh
REAL(pr), DIMENSION(MMM), INTENT(IN)  :: x_mesh
REAL(pr), DIMENSION(ord_spline+1,NNN-1), INTENT(IN) :: spline_pmin, spline_Vsat
REAL(pr), DIMENSION(NNN,MMM), INTENT(IN) :: TTT, ppp, ccc
!
! Local Variables
INTEGER  :: i, j
REAL(pr)  :: x_mesh_test, delta_u, delta_v, v_min_li, v_max_li, &
&            T_down_left, T_down_right, T_up_left, T_up_right, &
&            p_down_left, p_down_right, p_up_left, p_up_right, &
&            c_down_left, c_down_right, c_up_left, c_up_right, &
&            DEN, A, B, D, E
!
! to identify the cell within the test-point is:
!
delta_u = y_mesh(2) - y_mesh(1)
i       = INT((u_in - y_mesh(1))/delta_u) + 1 ! to identify the interval on the vertical axis
!
! Initialization of v_min_li and v_max_li
v_min_li = 0_pr
v_max_li = 0_pr
!
DO j = 1, ord_spline + 1
   v_min_li = v_min_li + spline_Vsat(ord_spline+2-j,i) * u_in**(j-1)
   v_max_li = v_max_li + spline_pmin(ord_spline+2-j,i) * u_in**(j-1)
ENDDO
!
! Evaluation of x_mesh_test:
!
!
x_mesh_test = ((x_mesh(MMM) - x_mesh(1)) / (v_max_li - v_min_li))&
&* (v_in - v_min_li) +  x_mesh(1)
!
delta_v = x_mesh(2) - x_mesh(1)
j = INT((x_mesh_test - x_mesh(1))/delta_v) + 1 ! to identify the interval on the horizontal axis
!
!
! once that the cell has been identified, 
! it is possible to evaluate properties at the vertices:
!
T_down_left  = TTT(i,j)
T_down_right = TTT(i,j+1)
T_up_left    = TTT(i+1,j)
T_up_right   = TTT(i+1,j+1)
!
p_down_left  = ppp(i,j)
p_down_right = ppp(i,j+1)
p_up_left    = ppp(i+1,j)
p_up_right   = ppp(i+1,j+1)
!
c_down_left  = ccc(i,j)
c_down_right = ccc(i,j+1)
c_up_left    = ccc(i+1,j)
c_up_right   = ccc(i+1,j+1)
!
! Bilinear Interpolation:
!
DEN = (x_mesh(j+1) - x_mesh(j))   * (y_mesh(i) - y_mesh(i+1))
A   = (x_mesh(j+1) - x_mesh_test) * (y_mesh(i) - u_in)
B   = (x_mesh_test - x_mesh(j))   * (y_mesh(i) - u_in)
D   = (x_mesh(j+1) - x_mesh_test) * (u_in - y_mesh(i+1))
E   = (x_mesh_test - x_mesh(j))   * (u_in - y_mesh(i+1))
!
T_out = (A/DEN) * T_up_left + (B/DEN) * T_up_right + (D/DEN) * T_down_left + &
&    (E/DEN) * T_down_right
!
p_out = (A/DEN) * p_up_left + (B/DEN) * p_up_right + (D/DEN) * p_down_left + &
&    (E/DEN) * p_down_right
!
c_out = (A/DEN) * c_up_left + (B/DEN) * c_up_right + (D/DEN) * c_down_left + &
&    (E/DEN) * c_down_right
!
END SUBROUTINE Lin_int
! ===================================================================
!
!                         Bilinear_interp_Log10_TP 
!
! ===================================================================
!
! It receives as input a couple of values (u_in, v_in),
! identifies the cell of the grid within the point is, and, finally,
! evaluates properties using the matrices already computed, by using
! a bilinear interpolation between the vertices of the cell.
!
! * Lin_int_Log10 - log scaling transformation
! BUG: v_in ~ vsat => j=0 but 1<j<100 
! ===================================================================
!
SUBROUTINE Lin_TP_Log10(T_out, p_out, c_out, x_out, u_in, v_in, NNN, MMM, x_mesh,&
&y_mesh, spline_pmin, spline_Vsat, TTT, ppp, ccc, xxx)
!
! Global Variables
REAL(pr), INTENT(OUT) :: T_out, p_out, c_out, x_out
REAL(pr), INTENT(IN)  :: u_in, v_in
INTEGER, INTENT(IN)  :: NNN, MMM
REAL(pr), DIMENSION(NNN), INTENT(IN)  :: y_mesh
REAL(pr), DIMENSION(MMM), INTENT(IN)  :: x_mesh
REAL(pr), DIMENSION(ord_spline+1,NNN-1), INTENT(IN) :: spline_pmin, spline_Vsat
REAL(pr), DIMENSION(NNN,MMM), INTENT(IN) :: TTT, ppp, ccc, xxx
!
! Local Variables
INTEGER  :: i, j
REAL(pr)  :: x_mesh_test, delta_u, delta_v, v_min_li, v_max_li, &
&            T_down_left, T_down_right, T_up_left, T_up_right, &
&            p_down_left, p_down_right, p_up_left, p_up_right, &
&            c_down_left, c_down_right, c_up_left, c_up_right, &
&            x_down_left, x_down_right, x_up_left, x_up_right, &
&            DEN, A, B, D, E
!
! to identify the cell within the test-point is:
!
delta_u = y_mesh(2) - y_mesh(1)
i       = INT((u_in - y_mesh(1))/delta_u) + 1 ! to identify the interval on the vertical axis
!
! Initialization of v_min_li and v_max_li
v_min_li = 0_pr
v_max_li = 0_pr
!
DO j = 1, ord_spline + 1
   v_min_li = v_min_li + spline_Vsat(ord_spline+2-j,i) * u_in**(j-1)
   v_max_li = v_max_li + spline_pmin(ord_spline+2-j,i) * u_in**(j-1)
ENDDO
!
! Evaluation of x_mesh_test:
!
!print*, x_mesh(MMM), x_mesh(1)
!print*, LOG10(v_max_li),LOG10(v_min_li)
!print*, LOG10(v_in),LOG10(v_min_li)
x_mesh_test = ((x_mesh(MMM) - x_mesh(1)) / (LOG10(v_max_li) - LOG10(v_min_li)))&
&* (LOG10(v_in) - LOG10(v_min_li)) +  x_mesh(1)
!
delta_v = x_mesh(2) - x_mesh(1)
j = INT((x_mesh_test - x_mesh(1))/delta_v) + 1 ! to identify the interval on the horizontal axis
! for v_in very close to the saturation curve
IF (j==0) THEN 
    j=1
ENDIF
!print*, 'x_mesh_test', x_mesh_test, x_mesh(1),delta_v
!
! once that the cell has been identified, 
! it is possible to evaluate properties at the vertices:
!
T_down_left  = TTT(i,j)
T_down_right = TTT(i,j+1)
T_up_left    = TTT(i+1,j)
T_up_right   = TTT(i+1,j+1)
!
p_down_left  = ppp(i,j)
p_down_right = ppp(i,j+1)
p_up_left    = ppp(i+1,j)
p_up_right   = ppp(i+1,j+1)
!print*, p_down_left,p_down_right,p_up_left,p_up_right
!print*, i,j
!
c_down_left  = ccc(i,j)
c_down_right = ccc(i,j+1)
c_up_left    = ccc(i+1,j)
c_up_right   = ccc(i+1,j+1)
!
x_down_left  = xxx(i,j)
x_down_right = xxx(i,j+1)
x_up_left    = xxx(i+1,j)
x_up_right   = xxx(i+1,j+1)
!
! Bilinear Interpolation:
!
DEN = (x_mesh(j+1) - x_mesh(j))   * (y_mesh(i) - y_mesh(i+1))
A   = (x_mesh(j+1) - x_mesh_test) * (y_mesh(i) - u_in)
B   = (x_mesh_test - x_mesh(j))   * (y_mesh(i) - u_in)
D   = (x_mesh(j+1) - x_mesh_test) * (u_in - y_mesh(i+1))
E   = (x_mesh_test - x_mesh(j))   * (u_in - y_mesh(i+1))
!
T_out = (A/DEN) * T_up_left + (B/DEN) * T_up_right + (D/DEN) * T_down_left + &
&    (E/DEN) * T_down_right
!
p_out = (A/DEN) * p_up_left + (B/DEN) * p_up_right + (D/DEN) * p_down_left + &
&    (E/DEN) * p_down_right
!
c_out = (A/DEN) * c_up_left + (B/DEN) * c_up_right + (D/DEN) * c_down_left + &
&    (E/DEN) * c_down_right
!
x_out = (A/DEN) * x_up_left + (B/DEN) * x_up_right + (D/DEN) * x_down_left + &
&    (E/DEN) * x_down_right
!
END SUBROUTINE Lin_TP_Log10
!
!
! ===================================================================
!
!                         Bilinear_interp_TP
!
! ===================================================================
!
! It receives as input a couple of values (u_in, v_in),
! identifies the cell of the grid within the point is, and, finally,
! evaluates properties using the matrices already computed, by using
! a bilinear interpolation between the vertices of the cell.
!
! ===================================================================
!
SUBROUTINE Lin_TP(T_out, p_out, c_out, x_out, u_in, v_in, NNN, MMM, x_mesh,&
&y_mesh, spline_pmin, spline_Vsat, TTT, ppp, ccc, xxx)
!
! Global Variables
REAL(pr), INTENT(OUT) :: T_out, p_out, c_out, x_out
REAL(pr), INTENT(IN)  :: u_in, v_in
INTEGER, INTENT(IN)  :: NNN, MMM
REAL(pr), DIMENSION(NNN), INTENT(IN)  :: y_mesh
REAL(pr), DIMENSION(MMM), INTENT(IN)  :: x_mesh
REAL(pr), DIMENSION(ord_spline+1,NNN-1), INTENT(IN) :: spline_pmin, spline_Vsat
REAL(pr), DIMENSION(NNN,MMM), INTENT(IN) :: TTT, ppp, ccc, xxx
!
! Local Variables
INTEGER  :: i, j
REAL(pr)  :: x_mesh_test, delta_u, delta_v, v_min_li, v_max_li, &
&            T_down_left, T_down_right, T_up_left, T_up_right, &
&            p_down_left, p_down_right, p_up_left, p_up_right, &
&            c_down_left, c_down_right, c_up_left, c_up_right, &
&            x_down_left, x_down_right, x_up_left, x_up_right, &
&            DEN, A, B, D, E
!
! to identify the cell within the test-point is:
!
delta_u = y_mesh(2) - y_mesh(1)
i       = INT((u_in - y_mesh(1))/delta_u) + 1 ! to identify the interval on the vertical axis
!
! Initialization of v_min_li and v_max_li
v_min_li = 0_pr
v_max_li = 0_pr
!
DO j = 1, ord_spline + 1
   v_min_li = v_min_li + spline_Vsat(ord_spline+2-j,i) * u_in**(j-1)
   v_max_li = v_max_li + spline_pmin(ord_spline+2-j,i) * u_in**(j-1)
ENDDO
!
! Evaluation of x_mesh_test:
!
x_mesh_test = ((x_mesh(MMM) - x_mesh(1)) / &
& (v_max_li - v_min_li)) * (v_in - v_min_li) + x_mesh(1)
!
delta_v = x_mesh(2) - x_mesh(1)
j = INT((x_mesh_test - x_mesh(1))/delta_v) + 1 ! to identify the interval on the horizontal axis
!
!
! once that the cell has been identified, 
! it is possible to evaluate properties at the vertices:
!
T_down_left  = TTT(i,j)
T_down_right = TTT(i,j+1)
T_up_left    = TTT(i+1,j)
T_up_right   = TTT(i+1,j+1)
!
p_down_left  = ppp(i,j)
p_down_right = ppp(i,j+1)
p_up_left    = ppp(i+1,j)
p_up_right   = ppp(i+1,j+1)
!
c_down_left  = ccc(i,j)
c_down_right = ccc(i,j+1)
c_up_left    = ccc(i+1,j)
c_up_right   = ccc(i+1,j+1)
!
x_down_left  = xxx(i,j)
x_down_right = xxx(i,j+1)
x_up_left    = xxx(i+1,j)
x_up_right   = xxx(i+1,j+1)
!
! Bilinear Interpolation:
!
DEN = (x_mesh(j+1) - x_mesh(j))   * (y_mesh(i) - y_mesh(i+1))
A   = (x_mesh(j+1) - x_mesh_test) * (y_mesh(i) - u_in)
B   = (x_mesh_test - x_mesh(j))   * (y_mesh(i) - u_in)
D   = (x_mesh(j+1) - x_mesh_test) * (u_in - y_mesh(i+1))
E   = (x_mesh_test - x_mesh(j))   * (u_in - y_mesh(i+1))
!
T_out = (A/DEN) * T_up_left + (B/DEN) * T_up_right + (D/DEN) * T_down_left + &
&    (E/DEN) * T_down_right
!
p_out = (A/DEN) * p_up_left + (B/DEN) * p_up_right + (D/DEN) * p_down_left + &
&    (E/DEN) * p_down_right
!
c_out = (A/DEN) * c_up_left + (B/DEN) * c_up_right + (D/DEN) * c_down_left + &
&    (E/DEN) * c_down_right
!
x_out = (A/DEN) * x_up_left + (B/DEN) * x_up_right + (D/DEN) * x_down_left + &
&    (E/DEN) * x_down_right
!
END SUBROUTINE Lin_TP

END MODULE interp_functions
MODULE var_const
!  USE mod_param_defs

  IMPLICIT NONE
  
!-----------------------------------------------------------------
!
!-----------------------------------------------------------------
!    real(8),parameter :: e_const = 1.0d6 
!    integer,parameter :: Ngost   = 2
!    integer,parameter :: Nxmax   = 100
!    integer,parameter :: Nymax   = 40
!    integer,parameter :: N_1d    = 1000




!-----------------------------------------------------------------
!
!-----------------------------------------------------------------

!    real(8),dimension(1-Ngost:Nxmax+Ngost,1-Ngost:Nymax+Ngost) :: Tguess
!    real(8),dimension(1-Ngost:Nxmax+Ngost,1-Ngost:Nymax+Ngost) :: guessP
!    real(8),dimension(1-Ngost:Nxmax+Ngost,1-Ngost:Nymax+Ngost) :: c_BC
!    real(8),dimension(1-Ngost:N_1d+Ngost) :: guessp_1d
!    real(8),dimension(1-Ngost:Nymax+Ngost) :: guessp_BC
!    real(8),dimension(1-Ngost:Nymax+Ngost) :: vguess_r
!    real(8),dimension(1-Ngost:Nymax+Ngost) :: guessE
    integer :: i_bc
    integer :: flag_diagno
!    integer :: flag_loca        
    integer :: f_out
    REAL(8) :: xloc, yloc
    CHARACTER(LEN=240) :: mess1, mess2


END MODULE var_const
MODULE Interp_table
!
!
     USE def_variables     
     USE def_constants
     USE properties
     USE interp_functions
     USE non_linear_solvers, ONLY:New_Rap1D
     USE var_const, ONLY : f_out!,xloc, yloc, mess1,mess2


!      
     IMPLICIT NONE
!
     PRIVATE
     PUBLIC  CO2BLLT_EQUI !,CO2BLLT_META, CO2BCLT_EQUI, CO2BCLT_META
!
!
     CONTAINS
!
!===============================================================================
!
!SUBROUTINE CO2BLLT_EQUI(p_out, T_out, c_out, x_out, a_out, xxx, u_in,v_in,flag) 
SUBROUTINE CO2BLLT_EQUI(p_out, T_out, c_out, x_out, vp_out, xxx, u_in,v_in,flag) 
!
!===============================================================================
!
!                       CO2 BILINEAR LOOK-UP TABLES
!
! Input: u_in (the specific internal energy)
!        v_in (the specific volume v_in) 
! Output: p_out (pressure) 
!         T_out (temerature)
!         c_out (speed of sound)
!         x_out (thermodynamic quality for two-phase regions) 
!
! NOTE: TP region tabulated and mix with NewtonRaph to optimise the errors except 
!       a small region close to the critical point 27/11/2017.
!       The boundary between LH and HT is optimised. 25/11/2017.
!    f_out = 0(init),1(LL),2(LH),3(R),4(HT),6(LP),7(TPH),8(TPM),9(TPL),10(S),11(S)
!===============================================================================
REAL(pr),INTENT(OUT)  :: p_out, T_out, x_out, c_out, vp_out
INTEGER, INTENT(OUT)  :: flag 
REAL(pr),INTENT(IN)   :: xxx !p_guess,res
!
!Local Variables
INTEGER :: i, j, flag_TP, j_sat, i_R, i_L, flag_loca,Niter,exitflag
REAL(pr) :: v_min, v_max, v_sat, v_sat_log, delta,&
&            qual,press,temp,sound,T_guess,out2, a_out
REAL(pr) :: duL_dp,  duV_dp,  dvL_dp,  dvV_dp
REAL(pr) :: vL, uL, vV, uV, pp, ratio, du_dp_x, dv_dp_x, entrov, entrol
REAL(pr) :: x_check, v_check
REAL(pr) :: gamma_pg, e_pg, v_in, u_in,speed
REAL(pr) :: resnorm,out3,T_gs, p_gs, c_gs, u_ori,v_ori,dummy
REAL(pr) :: soundv, soundl
!
!=======================================================================================
!
! 1 step: locating the couple (v,e) in the domain physique
!        - HT: if the input value of internal energy is higher than the value of the
!          maximum point on the saturation curve, the point lies in the HT
!          Region.
!
!          If the input value of internal energy is lower than the value which
!          corresponds to the maximum saturation point, it is necessary to 
!          compare the input value of the specific volume with the specific
!          volume of the maximum point of the curve. If the input volume is lower, 
!          the input point is in the left part with respect to the maximum, so the 
!          loop enters the LL_LH section
!
!        - LL_LH:it is necessary to ensure that the point is inside the defined 
!          and tabulated range of validity. The loop stops working if the input 
!          point is outside (internal energy lower than the one referred to the 
!          triple point, pressure higher than the maximum allowed). 
!          If it inside, a comparison between its value of specific internal energy 
!          and the critical one, leads to the choice between LL Region and LH Region.

!        - if the point is instead in the right part with respect to the maximum,
!          a similar reasoning is required. It is checked that the point 
!          belongs to the tabulated range (its pressure cannot be lower than the
!          Triple Point pressure). Then, through a comparison between values of 
!          internal energy and specific volume with respect to the ones at the 
!          saturation, R Region or TP Region are chosen respectively. 
!           
!
!2 step:   choose suitable subroutine to evaluate properties.  
!
!==========================================================================================
!flag_TP = 1
flag_loca = 0
x_out   = 1_pr
a_out   = 1_pr
!res     = 0_pr
f_out   = 0
u_ori   = u_in
v_ori   = v_in
! write(*,*)'u,v',u_ori,v_ori
!check input
IF ( (u_in /= u_in) .OR. (v_in /= v_in) .OR. (v_in < 0.0) ) THEN
!
!   write(*,*) 'INPUT ERRORS FOR CO2 TABLE from ', mess2,' CALLED by ',mess1
!   write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
    write(*,*) 'INPUT ERRORS FOR CO2 TABLE ','u_in=',u_in,' v_in=',v_in, ' x= ',xxx
   STOP
ENDIF


IF (u_in .GT. e_umax) THEN
! 
          IF (u_in .GT. u_end) THEN
!             write(*,*) 'Too high eint for CO2_TABLE from ',mess2,' CALLED by',mess1
!             write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
             write(*,*) 'Too high eint for CO2_TABLE ','u_in=',u_in,' v_in=',v_in,' x= ',xxx
             STOP
          ENDIF
!
! To evaluate the interval on the vertical axis, BC of HT
          delta = y_mesh_HT(2) - y_mesh_HT(1)
          i     = INT((u_in    - y_mesh_HT(1))/delta) + 1 !location indice 
!
          v_min = 0_pr
          v_max = 0_pr
          DO j = 1, ord_spline + 1
             v_min = v_min + spline_left_HT (ord_spline+2-j,i) * u_in**(j-1)
             v_max = v_max + spline_right_HT(ord_spline+2-j,i) * u_in**(j-1)
          ENDDO
!
          IF (v_in .LT. v_min) THEN
!             write(*,*) 'Pressure higher than 50 MPa in HT, from ',mess2,'CALLED by',mess1
!             write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
              write(*,*) 'Pressure higher than 50 MPa in HT ','u_in=',u_in,'v_in=',v_in, ' x= ',xxx
             STOP
          ELSEIF (v_in .GT. v_max) THEN
! In Low pressure (LP)
             flag_loca = 6
          ELSE
! In HT
             flag_loca = 4
          END IF
ELSEIF ((u_in .LE. e_umax) .AND. (v_in .LE. v_umax)) THEN 
! Left part:   LL or LH or TP
       IF (u_in .LE. e_cr) THEN
! In LL
           IF (u_in .LT. e_tri_L) THEN
!             write(*,*) 'Too low eint in LL from ',mess2,' CALLED by',mess1
!             write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
              write(*,*) 'Too low eint in LL ','u_in=',u_in,' v_in=',v_in, ' x= ',xxx
              STOP
           ENDIF  
!
! To evaluate the interval on the vertical axis, BC of LL
          delta  = y_mesh_LL(2) - y_mesh_LL(1)
          i      = INT((u_in    - y_mesh_LL(1))/delta) + 1
!
          v_min = 0_pr;          v_sat = 0_pr
          DO j = 1, ord_spline + 1
             v_min = v_min + spline_pmax_LL(ord_spline+2-j,i) * u_in**(j-1)
             v_sat = v_sat + spline_Lsat_LL(ord_spline+2-j,i) * u_in**(j-1)
!             v_sat_log = v_sat_log + spline_Lsat_LL(ord_spline+2-j,i) *u_in**(j-1)
!             v_sat     = 10_pr ** v_sat_log
          ENDDO
!          
          IF (v_in .LT. v_min) THEN
!             write(*,*) 'Pressure higher than 50 MPa in LL from ',mess2,' CALLED by',mess1
!             write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
              write(*,*) 'Pressure higher than 50 MPa ','u_in=',u_in,'v_in=',v_in, ' x= ',xxx
               write(*,*)'u,v',u_ori,v_ori
             STOP
          ELSEIF (v_in .GT. v_sat) THEN
! Region Two-phase (TPL)
             x_check = (u_in - e_tri_L)/(e_tri_R - e_tri_L)
             v_check = x_check*v_tri_R + (1_pr-x_check)*v_tri_L
             IF (v_in .GT. v_check) THEN
! In Solid, we put it back to TP
                v_in = v_check - 1e-5_pr
                f_out = 10
             ENDIF
             flag_loca = 5  
          ELSE
! Region Left Low (LL) 
             flag_loca = 1 
          ENDIF
! End in LL and begin in LH
       ELSE
!
! To evaluate the interval on the vertical axis, BC of LH
          delta = y_mesh_LH(2)- y_mesh_LH(1)
          i     = INT((u_in - y_mesh_LH(1))/delta) + 1
!
          v_min = 0_pr;          v_sat = 0_pr
          v_sat_log = 0_pr
          DO j = 1, ord_spline + 1
             v_min     = v_min     + spline_pmax_LH(ord_spline+2-j,i) *u_in**(j-1)
             v_sat     = v_sat     + spline_Lsat_LH(ord_spline+2-j,i) *u_in**(j-1)
!             v_sat_log = v_sat_log + spline_Lsat_LH(ord_spline+2-j,i) *u_in**(j-1)
!             v_sat     = 10_pr ** v_sat_log
          ENDDO
!
          IF (v_in .LT. v_min) THEN
!             write(*,*) 'Pressure higher than 50 MPa in LH from ',mess2,' CALLED by',mess1
!             write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
             write(*,*) 'Pressure higher than 50 MPa ', 'u_in=',u_in,'v_in=',v_in, ' x= ',xxx
             write(*,*)'u,v',u_ori,v_ori
             STOP
          ELSEIF (v_in .GT. v_sat) THEN
! Region Two-phase (TPH + TPM)   
             x_check = (u_in - e_tri_L)/(e_tri_R - e_tri_L)
             v_check = x_check*v_tri_R + (1_pr-x_check)*v_tri_L
             IF (v_in .GT. v_check) THEN
! In Solid, we put it back to TP
                v_in = v_check - 1e-5_pr
                f_out = 10
             ENDIF
                flag_loca = 5
          ELSE
! Region Left High (LH)
                flag_loca = 2
          ENDIF
       ENDIF
! Right part: R or TP or LP or solid
ELSE
! 
       IF ((u_in .LT. e_tri_R) .AND. (u_in .GT. e_tri_L)) THEN
          x_check = (u_in - e_tri_L)/(e_tri_R - e_tri_L)
          v_check = x_check*v_tri_R + (1_pr-x_check)*v_tri_L
          IF (v_in .GT. v_check) THEN
! In Solid, we put it back to TP
             v_in = v_check - 1e-5_pr
             flag_loca = 5
             f_out = 10
          ENDIF
! In TP
          flag_loca = 5
       ELSEIF (u_in .LT. e_tri_L) THEN
          x_check = (v_in - v_tri_L)/(v_tri_R - v_tri_L) 
          u_in    = x_check*e_tri_R + (1_pr-x_check)*e_tri_L
          flag_loca = 5

       ELSE      
! To evaluate the interval on the vertical axis, BC of R
          delta = y_mesh_R(2) - y_mesh_R(1)
          i     = INT((u_in   - y_mesh_R(1))/delta) + 1
!
          v_sat = 0_pr;       v_max = 0_pr
          DO j = 1, ord_spline + 1
            v_sat = v_sat + spline_Vsat(ord_spline+2-j,i) * u_in**(j-1)
            v_max = v_max + spline_pmin(ord_spline+2-j,i) * u_in**(j-1)
          ENDDO
!
          IF (v_in .GT. v_max) THEN
! In LP
            flag_loca=6
          ELSEIF (v_in .LT. v_sat) THEN
! In TP
            flag_loca = 5
          ELSE
! In Region Right (R)
            flag_loca = 3
          ENDIF
       ENDIF
!
ENDIF
!
!print*, "location", flag_loca
!
flag = flag_loca
IF (f_out==10) THEN
   write(*,*) 'solid phase !',' u_ori=',u_ori,' v_ori=',v_ori, ' x= ',xxx
   write(*,*) 'u_in',u_in,'v_in',v_in
!   STOP 

   IF (v_ori > v_tri_R) THEN
      v_in  = v_ori
      u_in  = e_tri_R
      flag_loca = 6
      flag = 6
   ENDIF
!   STOP
ENDIF
f_out= flag_loca
!
SELECT CASE (flag_loca)
!
CASE( 0 )
write(*,*)  'Locating the points in the physical domaion failed '
STOP
!
!###### LL #####
CASE( 1 )
     CALL Lin_int_Left_Low(T_out, p_out, c_out, u_in, v_in)

! sound speed correction
!
     IF ( (u_in >-200.0e3_pr) .AND. (v_in >1.9e-3_pr) ) THEN
        CALL sound_speed(T_out,v_in,c_out)        
     ENDIF 
!
!     CALL entropy(T_out, v_in, entro)
     x_out   = 0_pr
     a_out   = 0_pr
!
!###### LH #####
CASE( 2 )
!
!   IF ( (u_in > e_F) .OR. ((u_in < e_G) .AND. (v_in>v_G)) ) THEN
    IF ( u_in > e_F) THEN
    CALL Lin_int_Left_High(T_gs, p_gs, c_gs, u_in, v_in)
!   
    CALL  New_Rap1D(1, T_out, out2, resnorm, Niter,&
     &              exitflag, u_in,T_gs,v_in, out3) 
    CALL  pressure(T_out,v_in,p_out)
    CALL  sound_speed(T_out,v_in,c_out)
!
   ELSE 
     CALL Lin_int_Left_High(T_out, p_out, c_out, u_in, v_in)
   ENDIF
! speed sound correction
   IF ( (u_in < e_G) .AND. (v_in >v_G) ) THEN
        CALL sound_speed(T_out,v_in,c_out)
   ENDIF
!   
   IF ( (p_out > p_cr) .AND. (T_out > T_cr) ) THEN
       x_out   = 0_pr
       a_out   = 0_pr
   ENDIF
!
!
!###### R ######
CASE( 3 )
     delta        = (x_mesh_max - x_mesh_min)/(MMM_R-1)
     x_mesh_R     = x_mesh_min + (/(i*delta, i=0,MMM_R-1)/)
     CALL Lin_int(T_out, p_out, c_out, u_in, v_in, NNN_R, MMM_R, x_mesh_R, y_mesh_R, &
&         spline_pmin, spline_Vsat, TTT_R, ppp_R, ccc_R) 

!## HT ## 
CASE( 4 )
     delta       = (x_mesh_max - x_mesh_min)/(MMM_HT-1)
     x_mesh_HT   =  x_mesh_min + (/(i*delta, i=0,MMM_HT-1)/)
     CALL Lin_int_Log10(T_out, p_out, c_out, u_in, v_in, NNN_HT, MMM_HT, x_mesh_HT, y_mesh_HT, &
&         spline_right_HT, spline_left_HT, TTT_HT, ppp_HT, ccc_HT)
!
!
   IF ( (p_out > p_cr) .AND. (T_out > T_cr) ) THEN
       x_out   = 0_pr
       a_out   = 0_pr
   ENDIF
!
!
!######## TP #########
CASE( 5 )
!----------------- Spline Tsat and Psat construction flag_TP=0-------------------------
!  IF (flag_TP==0) THEN
!-----------------     ITERATIF PROCESS NOT USE ANY MORE    -------------------------
! initial guess for the saturation pressure (p_guess) 
!
!        CALL New_Rap1D(2, press, qual, res, Niter,&
!     &                exitflag, u_in, p_guess, v_in, temp)
!!        
!        IF (res > 1e-5) THEN
!          print*, "res IN Interp_table", res, "u,v",u_in,v_in,&
!     &            'T=',temp,'p=',press,'x=',qual
!          STOP '** Interpolation in two-phase region failed in Interp_table case(5)'
!        ENDIF
!p_out = press
!x_out = qual
!T_out = temp
!!
!! SPEED OF SOUND CALCULATION for the HEM:
!!
!       delta = saturP(2) - saturP(1)
!       j_sat = INT((p_out  - saturP(1))/delta) + 1
!!
!       duL_dp = 0_pr;  duV_dp = 0_pr;  dvL_dp = 0_pr;  dvV_dp = 0_pr
!       DO i = 1, ord_spline
!          pp      = p_out**(ord_spline - i)
!          duL_dp  = duL_dp + (ord_spline+1-i) * uL_psat_spline(i,j_sat) *pp
!          duV_dp  = duV_dp + (ord_spline+1-i) * uV_psat_spline(i,j_sat) *pp
!          dvL_dp  = dvL_dp + (ord_spline+1-i) * vL_psat_spline(i,j_sat) *pp
!          dvV_dp  = dvV_dp + (ord_spline+1-i) * vV_psat_spline(i,j_sat) *pp
!       ENDDO
!!
!!
!       vL = 0_pr; uL = 0_pr;  vV = 0_pr;  uV = 0_pr
!       DO i = 1, ord_spline+1
!          pp = p_out**(i-1)
!          vL = vL + vL_psat_spline(ord_spline+2-i, j_sat) * pp
!          uL = uL + uL_psat_spline(ord_spline+2-i, j_sat) * pp
!          vV = vV + vV_psat_spline(ord_spline+2-i, j_sat) * pp
!          uV = uV + uV_psat_spline(ord_spline+2-i, j_sat) * pp
!       ENDDO
!!
!       ratio = ((uV - uL)/(vV - vL))   ! (J/kg)/(m3/kg)
!       du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
!       dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp
!!
!       c_out = SQRT((p_out  + ratio)/(du_dp_x - ratio * dv_dp_x)) * v_in ! (m/s)
!!
!       a_out = x_out*vV/v_in
!!
!       IF (((a_out .GT. 1_pr) .AND. (x_out .GT. 8e-1_pr)) .OR. (x_out .GT. a_out)) THEN  
!             a_out = x_out
!       ENDIF 
!---------------------------------------------------------------------------------------------
!!                     LOOK_UP TABLE TWOPHASE in TPL, TPM and TPH, flag_TP=1
!---------------------------------------------------------------------------------------------
!  ELSEIF (flag_TP==1) THEN
!@@@@@@@@@@ TPH @@@@@@@@@@
   IF (u_in .GE. e_tri_R) THEN  
!
         f_out=7
!print*, 'TPH','f_out',f_out,u_in,v_in
         delta       = (x_mesh_max - x_mesh_min)/(MMM_TPH-1)
         x_mesh_TPH  =  x_mesh_min + (/(i*delta, i=0,MMM_TPH-1)/)
         CALL Lin_TP_Log10(T_out, p_out, c_out, x_out, u_in, v_in, NNN_TPH, MMM_TPH,&
&             x_mesh_TPH, y_mesh_TPH,spline_Vsat, spline_left_TPH,&
&             TTT_TPH, ppp_TPH, ccc_TPH, xxx_TPH)
!
!         CALL New_Rap1D(2, press, qual, res, Niter,&
!&                       exitflag, u_in, p_out, v_in, temp)
!print*, p_out
!         p_out = press
!         T_out = temp
!         x_out = qual
        IF (u_in .GE. y_mesh_TPH(NNN_TPH-1)) THEN
           p_out = P_umax
           T_out = T_umax
           c_out = c_umax
        ENDIF
! 
        CALL satprop (3, p_out, dummy, vV, vL, uV, uL)
!        CALL satderiv(3, p_out, duL_dp, duV_dp, dvL_dp, dvV_dp)
!!
        x_out   = (v_in - vL) / (vV - vL)
        IF ( (0.998<x_out) .AND. (x_out<1.01) )THEN
         x_out = 1.0
        ENDIF
!        ratio   = ((uV - uL)/(vV - vL))   ! (J/kg)/(m3/kg)
!        du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
!        dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp
!!
!       c_out = SQRT((p_out  + ratio)/(du_dp_x - ratio * dv_dp_x)) * v_in ! (m/s)
!!         
        a_out = x_out*vV/v_in
        vp_out= vV
!!
         IF (((a_out .GT. 1_pr) .AND. (x_out .GT. 8e-1_pr)) .OR. (x_out .GT. a_out)) THEN
            a_out = x_out
         ENDIF

!! speed of sound Wood
        CALL sound_speed(T_out,vV,soundv)
        CALL sound_speed(T_out,vL,soundl)

        c_out = v_in * 1_pr/(a_out*vV/(soundv*soundv) + (1_pr-a_out)*vL/(soundl*soundl))
!! Naka
!        c_out = p_out / (a_out*(a_out/vV) + (1.0-a_out)/vL)
        if (c_out <0.0) then
           write(*,*) 'c < 0 in TPH ', 'u_in=',u_in,'v_in=',v_in, ' x= ',xxx
           STOP
        endif
        c_out = sqrt(c_out)

!@@@@@@@@@@@@@ TPL @@@@@@@@@@@@@
   ELSEIF (u_in .LE. e_cr) THEN
!
         f_out=9
         delta       = (x_mesh_max - x_mesh_min)/(MMM_TPL-1)
         x_mesh_TPL  =  x_mesh_min + (/(i*delta, i=0,MMM_TPL-1)/)
         CALL Lin_TP_Log10(T_out, p_out, c_out, x_out, u_in, v_in, NNN_TPL, MMM_TPL,&
&             x_mesh_TPL,y_mesh_TPL,spline_right_TPL, spline_Lsat_LL,&
&             TTT_TPL, ppp_TPL, ccc_TPL, xxx_TPL)
!      
!      IF( (u_in < -199e3_pr) .OR.(v_in > 2.34e-3_pr) )THEN 
!         CALL New_Rap1D(2, press, qual, res, Niter,&
!&                       exitflag, u_in, p_out, v_in, temp)
!!
!         IF (res > 1_pr) THEN
!            print*, 'TPL interpolation guess prob', res 
!!           print*, 'u,v',u_in,v_in, 'p_iter',press, 'p_tb', p_out
!        ENDIF
!        p_out = press
!!       T_out = temp
!!       x_out = qual
         CALL satprop (3, p_out, dummy, vV, vL, uV, uL)
!        CALL satderiv(3, p_out, duL_dp, duV_dp, dvL_dp, dvV_dp)
!!
         x_out   = abs(v_in - vL) / (vV - vL)
!
!       ratio = ((uV - uL)/(vV - vL))   ! (J/kg)/(m3/kg)
!       du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
!!      dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp
!
!       c_out = SQRT((p_out  + ratio)/(du_dp_x - ratio * dv_dp_x)) * v_in ! (m/s)
!!         
         a_out = x_out*vV/v_in
         vp_out= vV
!!
         IF ( abs(x_out) < 1e-4 ) THEN
            x_out =0.0
            flag=1
         ENDIF
!
         IF (((a_out .GT. 1_pr) .AND. (x_out .GT. 8e-1_pr)) .OR. (x_out .GT. a_out)) THEN
            a_out = x_out
         ENDIF
!! speed of sound Wood
        CALL sound_speed(T_out,vV,soundv)
        CALL sound_speed(T_out,vL,soundl)

        c_out = v_in * 1_pr/(a_out*vV/(soundv*soundv) + (1_pr-a_out)*vL/(soundl*soundl))
! Naka
!        c_out = p_out / (a_out*(a_out/vV) + (1.0-a_out)/vL)
        if (c_out <0.0) then
           write(*,*) 'c < 0 in TPL ', 'u_in=',u_in,'v_in=',v_in, ' x= ',xxx
           STOP
        endif
        c_out = sqrt(c_out)
!      ENDIF
!@@@@@@@@@@@@@ TPM @@@@@@@@@@@@@@@@
   ELSE  
!
         f_out=8
         delta       = (x_mesh_max - x_mesh_min)/(MMM_TPM-1)
         x_mesh_TPM  =  x_mesh_min + (/(i*delta, i=0,MMM_TPM-1)/)
         CALL Lin_TP_Log10(T_out, p_out, c_out, x_out, u_in, v_in, NNN_TPM, MMM_TPM,&
&             x_mesh_TPM,y_mesh_TPM,spline_right_TPM, spline_left_TPM,&
&             TTT_TPM, ppp_TPM, ccc_TPM, xxx_TPM)
!
!       IF ( (u_in > -183e3_pr) .OR. (v_in >2.3408e-3_pr) ) THEN    
!         CALL New_Rap1D(2, press, qual, res, Niter,&
!     &                exitflag, u_in, p_out, v_in, temp)
!
!         IF (res > 1_pr) THEN
!            print*, 'TPM interpolation guess prob', res
!            print*, 'u,v',u_in,v_in, 'p_iter',press, 'p_tb', p_out
!         ENDIF
!!        p_out = press
!         T_out = temp
!         x_out = qual
!
         CALL satprop (3, p_out, dummy, vV, vL, uV, uL)
!        CALL satderiv(3, p_out, duL_dp, duV_dp, dvL_dp, dvV_dp)
!
         x_out   = (v_in - vL) / (vV - vL)
!
!       ratio = ((uV - uL)/(vV - vL))   ! (J/kg)/(m3/kg)
!       du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
!       dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp
!
!       c_out = SQRT((p_out  + ratio)/(du_dp_x - ratio * dv_dp_x)) * v_in ! (m/s)
!!         
        a_out = x_out*vV/v_in
        vp_out= vV
!
        IF (((a_out .GT. 1_pr) .AND. (x_out .GT. 8e-1_pr)) .OR. (x_out .GT. a_out)) THEN
            a_out = x_out
        ENDIF
!! speed of sound Wood
        CALL sound_speed(T_out,vV,soundv)
        CALL sound_speed(T_out,vL,soundl)

        c_out = v_in * 1_pr/(a_out*vV/(soundv*soundv) + (1_pr-a_out)*vL/(soundl*soundl))
! Naka
!        c_out = p_out / (a_out*(a_out/vV) + (1.0-a_out)/vL)
        if (c_out <0.0) then
           write(*,*) 'c < 0 in TPM ', 'u_in=',u_in,'v_in=',v_in, ' x= ',xxx
           STOP
        endif
        c_out = sqrt(c_out)
!    ENDIF    
   ENDIF
! ENDIF
!################## LP ###############  perfect gas OR  span-wagner (iterative)
CASE( 6 )
!        
        IF (u_in .LT. -123.74e3_pr) THEN
! In Solid phase, but we push it back to LP
         u_in  = -123.74e3_pr + 1e3_pr
         f_out = 11
         write(*,*) 'Maybe in solid phase in LP'
        ENDIF
! Using directly the EoS of span-wagner for small pressure region
!
!        CALL New_Rap1D(1,temp,out2,res,Niter,&
!                        exitflag,u_in,T_guess,v_in,out2)
!        IF (res > 10e-10) THEN
!          print*, "res IN Interp_table", res, "iter", Niter
!          STOP '** conversion from internal energy to temperature in small pressure  region failed in Interp_table case(6)'
!        ENDIF        
!
!        CALL pressure(temp, v_in, press)
!        CALL sound_speed(temp, v_in, sound)
!
!        T_out = temp
!        p_out = press
!        c_out = sound
!
!        IF ((p_out .GE. 0.5_pr) .OR. (p_out .LT. 0_pr)) THEN
!         STOP '** Problem in small pressure region in Interp_table case (6)' 
!        ENDIF
!--------------  perfect gas formulation--------------------------------------------- 
         gamma_pg = 1.313_pr
         e_pg     = 236.0294e3_pr
         p_out    = (gamma_pg-1_pr)*(u_in+e_pg)/v_in
         c_out    = sqrt(gamma_pg*p_out*v_in)
         T_out    = p_out*v_in/R
         x_out    = 1_pr
         a_out    = 1_pr
         IF ((p_out .GE. 0.6e6_pr) .OR. (p_out .LT. 1e-2_pr) .OR.& 
&            (c_out .LT. 1e-2_pr ) .OR. (T_out .LT. 1e-2_pr)) THEN
!
             write(*,*) 'Problem Perfect gas formulation in LP' 
             write(*,*) 'u_in=',u_in,' v_in=',v_in, ' x= ',xxx
             STOP
         ENDIF
END SELECT
!
!
!######### CHECK #########
! Pressure
  IF ( (p_out /= p_out) .OR. (p_out < 0.0) ) THEN
     write(*,*) 'LOOK_UP TABLE pressure negative or inf',p_out,' f_out=',f_out,'flag=',flag
     write(*,*) 'u_in=',u_in,' v_in=',v_in, ' x= ',xxx
     STOP
  ENDIF
! Temperature
  IF ( (T_out /= T_out) .OR. (T_out < 0.0) ) THEN
     write(*,*) 'LOOK_UP TABLE Temperature negative or inf',T_out,'f_out=',f_out, 'flag=',flag
     write(*,*) 'u_in=',u_in,' v_in=',v_in, ' x= ',xxx
     STOP
  ENDIF 
! Speed of sound
  IF ( (c_out /= c_out) .OR. (c_out < 0.0) ) THEN
     write(*,*) 'LOOK_UP TABLE sound speed negative or inf',c_out,'f_out=',f_out, 'flag=',flag
     write(*,*) 'u_in=',u_in,' v_in=',v_in, ' x= ',xxx
     write(*,*) 'output, T,p,c,x',T_out, p_out, c_out, x_out
     write(*,*) '------------------------------'
     STOP
  ENDIF
! Quality and mass fraction
  IF ( (x_out /= x_out) .OR. (x_out < 0.0) .OR. &
&      (a_out /= a_out) .OR. (a_out < 0.0) ) THEN
     write(*,*) 'LOOK_UP TABLE quanlity and mass fraction  negative or inf',x_out,a_out,' f_out=',f_out, 'flag=',flag
     write(*,*) 'u_in=',u_in,' v_in=',v_in, ' x= ',xxx
     STOP
  ENDIF
!
  IF ( (T_out<200.0) .OR. (T_out>400) ) THEN
!       write(*,*) 'LOOK_UP TABLE anomal',' f_out=',f_out, 'flag=',flag,'u_in=',u_in,' v_in=',v_in
!       write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
  ENDIF

!
END SUBROUTINE CO2BLLT_EQUI
!
!
END MODULE Interp_table
MODULE derivees
!
!
     USE def_variables     
     USE def_constants
     USE properties, ONLY: dpdu_v, dpdr_u 
!     USE interp_der
!      
     IMPLICIT NONE
!
     PRIVATE
     PUBLIC  CO2DER
!
     CONTAINS
!
!===============================================================================
!
SUBROUTINE CO2DER(dp_dv_u, dp_du_v , u_in,v_in, T_in, p_TP,res2,res3,res4) 
!
!===============================================================================
!
!                       CO2 DERIVATIVES
!
! Input: u_in (the specific internal energy)
!        v_in (the specific volume)
!        T_in (Temperature)
!        P_TP (saturation pressure for two-phase) 
! Output: dp_dv_u, dp_du_v 
!
!===============================================================================
REAL(pr),INTENT(OUT)  :: dp_dv_u, dp_du_v
REAL(pr),INTENT(IN)   :: T_in,p_TP
!
!Local Variables
INTEGER :: i, j, flag_TP, j_sat, i_R, i_L, flag_loca,Niter,exitflag
REAL(pr) :: v_min, v_max, v_sat, v_sat_log, delta,&
&            qual,press,temp,sound,T_guess,out2
REAL(pr) :: duL_dp,  duV_dp,  dvL_dp,  dvV_dp
REAL(pr) :: vL, uL, vV, uV, pp, ratio
REAL(pr) :: du_dp_x, dv_dp_x, du_dr_p
REAL(pr) :: x_check, v_check, f_out
REAL(pr) :: gamma_pg, e_pg, x_out,dT_dv_u, dT_du_vi,deriv
REAL(pr) :: res2,res3,res4,u_in,v_in
!
!
!
flag_TP = 1
flag_loca = 0
f_out   = 0_pr
!
!check input
IF ( (u_in /= u_in) .OR. (v_in /= v_in) .OR. (v_in < 0.0) ) THEN
!
!   write(*,*) 'INPUT ERRORS FOR CO2 TABLE from ', mess2,' CALLED by ',mess1
!   write(*,*) 'u_in=',u_in,' v_in=',v_in, ' at node, x=',xloc,' y=',yloc
    write(*,*) 'INPUT ERRORS FOR CO2 TABLE ','u_in=',u_in,' v_in=',v_in
    STOP
ENDIF
!
IF (u_in .GT. e_umax) THEN
! 
          IF (u_in .GT. u_end) THEN
!             STOP '** Out of range. Too high specific internal energy'
              write(*,*) 'Too high eint for CO2_TABLE ','u_in=',u_in,' v_in=',v_in
              STOP
          ENDIF
!
! To evaluate the interval on the vertical axis, BC of HT
          delta = y_mesh_HT(2) - y_mesh_HT(1)
          i     = INT((u_in    - y_mesh_HT(1))/delta) + 1 !location indice 
!
          v_min = 0_pr
          v_max = 0_pr
          DO j = 1, ord_spline + 1
             v_min = v_min + spline_left_HT (ord_spline+2-j,i) * u_in**(j-1)
             v_max = v_max + spline_right_HT(ord_spline+2-j,i) * u_in**(j-1)
          ENDDO
!
          IF (v_in .LT. v_min) THEN
!             STOP '** Out of range. Pressure higher than 50 MPa in HT'
             write(*,*) 'Pressure higher than 50 MPa in HT','u_in=',u_in,'v_in=',v_in
             STOP
          ELSEIF (v_in .GT. v_max) THEN
! In LP
             flag_loca = 6
          ELSE
! In HT
             flag_loca = 4
          END IF
ELSEIF ((u_in .LE. e_umax) .AND. (v_in .LE. v_umax)) THEN 
! Left part LL or LH or TP
       IF (u_in .LE. e_cr) THEN
! In LL
           IF (u_in .LT. e_tri_L) THEN
!           STOP '** Out of range. Too low specific internal energy value in LL'
             write(*,*) 'Too low eint in LL ','u_in=',u_in,' v_in=',v_in
             STOP
           ENDIF  
!
! To evaluate the interval on the vertical axis, BC of LL
          delta  = y_mesh_LL(2) - y_mesh_LL(1)
          i      = INT((u_in    - y_mesh_LL(1))/delta) + 1
!
          v_min = 0_pr;          v_sat = 0_pr
          DO j = 1, ord_spline + 1
             v_min = v_min + spline_pmax_LL(ord_spline+2-j,i) * u_in**(j-1)
             v_sat = v_sat + spline_Lsat_LL(ord_spline+2-j,i) * u_in**(j-1)
!             v_sat_log = v_sat_log + spline_Lsat_LL(ord_spline+2-j,i) *u_in**(j-1)
!             v_sat     = 10_pr ** v_sat_log
!print*, spline_Lsat_LL(ord_spline+2-j,i)
          ENDDO
!          
          IF (v_in .LT. v_min) THEN
!             STOP '** Out of range. Pressure higher than 50 MPa in LL'
             write(*,*) 'P > 50 MPa in LL','u_in=',u_in,'v_in=',v_in
             STOP
          ELSEIF (v_in .GT. v_sat) THEN
! Region Two-phase (TP)
             x_check = (u_in - e_tri_L)/(e_tri_R - e_tri_L)
             v_check = x_check*v_tri_R + (1_pr-x_check)*v_tri_L
             IF (v_in .GT. v_check) THEN
! In Solid, we put it back to TP
                v_in = v_check - 1e-5_pr
                f_out = 10
             ENDIF
             flag_loca = 5  
          ELSE
! Region Left Low (LL) 
             flag_loca = 1 
          ENDIF
! End in LL and begin in LH
       ELSE
!
! To evaluate the interval on the vertical axis, BC of LH
          delta = y_mesh_LH(2)- y_mesh_LH(1)
          i     = INT((u_in - y_mesh_LH(1))/delta) + 1
!
          v_min = 0_pr;          v_sat = 0_pr
          v_sat_log = 0_pr
          DO j = 1, ord_spline + 1
             v_min     = v_min     + spline_pmax_LH(ord_spline+2-j,i) *u_in**(j-1)
             v_sat     = v_sat     + spline_Lsat_LH(ord_spline+2-j,i) *u_in**(j-1)
!             v_sat_log = v_sat_log + spline_Lsat_LH(ord_spline+2-j,i) *u_in**(j-1)
!             v_sat     = 10_pr ** v_sat_log
          ENDDO
!
          IF (v_in .LT. v_min) THEN
!             STOP '** Out of range. Pressure higher than 10 MPa in LH'
             write(*,*) 'P > 50 MPa in LH ','u_in=',u_in,'v_in=',v_in
             STOP
          ELSEIF (v_in .GT. v_sat) THEN
! Region Two-phase (TPH + TPM)   
             x_check = (u_in - e_tri_L)/(e_tri_R - e_tri_L)
             v_check = x_check*v_tri_R + (1_pr-x_check)*v_tri_L
             IF (v_in .GT. v_check) THEN
! In Solid, we put it back to TP
                v_in = v_check - 1e-5_pr
                f_out = 10
             ENDIF
             flag_loca = 5
          ELSE
! Region Left High (LH)
             flag_loca = 2
          ENDIF
       ENDIF
! Right part R or TP or LP or solid(not considered yet) 
ELSE
! 
       IF (u_in .LT. e_tri_R) THEN
          x_check = (u_in - e_tri_L)/(e_tri_R - e_tri_L)
          v_check = x_check*v_tri_R + (1_pr-x_check)*v_tri_L
          IF (v_in .GT. v_check) THEN
! In Solid, we put it back to TP
             v_in = v_check - 1e-5_pr
             flag_loca = 5
             f_out = 10_pr
          ENDIF
! In TP
          flag_loca = 5
       ELSEIF (u_in .LT. e_tri_L) THEN
          x_check = (v_in - v_tri_L)/(v_tri_R - v_tri_L)
          u_in    = x_check*e_tri_R + (1_pr-x_check)*e_tri_L
          flag_loca = 5
       ELSE      
! BC of R
          delta = y_mesh_R(2) - y_mesh_R(1)
          i     = INT((u_in   - y_mesh_R(1))/delta) + 1
!
          v_sat = 0_pr;       v_max = 0_pr
          DO j = 1, ord_spline + 1
            v_sat = v_sat + spline_Vsat(ord_spline+2-j,i) * u_in**(j-1)
            v_max = v_max + spline_pmin(ord_spline+2-j,i) * u_in**(j-1)
          ENDDO
!
          IF (v_in .GT. v_max) THEN
! In LP
            flag_loca=6
          ELSEIF (v_in .LT. v_sat) THEN
! In TP
            flag_loca = 5
          ELSE
! In Region Right (R)
            flag_loca = 3
          ENDIF
       ENDIF
!
ENDIF
!print*, "location", flag_loca
!
!
!
!SELECT CASE (flag_loca)
!
!CASE( 0 )
!STOP '** Locating the points in the physical domaion failed '
!
!## LL ##
!CASE( 1 )
!
!     delta         = (x_mesh_max - x_mesh_min)/(MMM_LL-1)
!     x_mesh_LL     = x_mesh_min + (/(i*delta, i=0,MMM_LL-1)/)
!
!     CALL Lin_der(dT_dv_u, dT_du_v, dp_dv_u, dp_du_v,&
!&                 NNN_LL,MMM_LL,x_mesh_LL,y_mesh_LL, spline_Lsat_LL, spline_pmax_LL,&
!&                 u_in, v_in, TTT_LL, ppp_LL, vvv_LL)
!
!## LH ##
!CASE( 2 )
!
!     delta         = (x_mesh_max - x_mesh_min)/(MMM_LH-1)
!     x_mesh_LH     = x_mesh_min + (/(i*delta, i=0,MMM_LH-1)/)
!
!     CALL Lin_der_Log10(dT_dv_u, dT_du_v, dp_dv_u, dp_du_v,&
!&                       NNN_LH,MMM_LH,x_mesh_LH,y_mesh_LH, spline_Lsat_LH, spline_pmax_LH,&
!&                       u_in, v_in, TTT_LH, ppp_LH, vvv_LH)
!
!## R ##
!CASE( 3 )
!
!     delta        = (x_mesh_max - x_mesh_min)/(MMM_R-1)
!     x_mesh_R     = x_mesh_min + (/(i*delta, i=0,MMM_R-1)/)
!
!     CALL Lin_der_Log10(dT_dv_u, dT_du_v, dp_dv_u, dp_du_v,&
!&                       NNN_R, MMM_R,x_mesh_R,y_mesh_R, spline_pmin, spline_Vsat,&
!                        u_in, v_in, TTT_R, ppp_R, vvv_R)
!     CALL Lin_der(dT_dv_u, dT_du_v, dp_dv_u, dp_du_v,&
!&                 NNN_R, MMM_R,x_mesh_R,y_mesh_R, spline_pmin, spline_Vsat,&
!                  u_in, v_in, TTT_R, ppp_R, vvv_R)
!
!## HT ## 
!CASE( 4 )
!
!     delta       = (x_mesh_max - x_mesh_min)/(MMM_HT-1)
!     x_mesh_HT   =  x_mesh_min + (/(i*delta, i=0,MMM_HT-1)/)
!
!!     CALL Lin_der(dT_dv_u, dT_du_v, dp_dv_u, dp_du_v,&
!!&                 NNN_HT,MMM_HT,x_mesh_HT,y_mesh_HT, spline_right_HT,spline_left_HT,&
!!&                 u_in, v_in, TTT_HT, ppp_HT, vvv_HT)
!
!     CALL Lin_der_Log10(dT_dv_u, dT_du_v, dp_dv_u, dp_du_v,&
!                        NNN_HT,MMM_HT,x_mesh_HT,y_mesh_HT, spline_right_HT,spline_left_HT,&
!                        u_in, v_in, TTT_HT, ppp_HT, vvv_HT)
!
!## TP ##
IF (flag_loca == 5) THEN
!CASE( 5 )
!! derivatives computed by spline with saturation pressure p_TP
!
       delta = saturP(2) - saturP(1)
       j_sat = INT((p_TP  - saturP(1))/delta) + 1
!
       duL_dp = 0_pr;  duV_dp = 0_pr;  dvL_dp = 0_pr;  dvV_dp = 0_pr
       DO i = 1, ord_spline
          pp      = p_TP**(ord_spline - i)
          duL_dp  = duL_dp + (ord_spline+1-i) * uL_psat_spline(i,j_sat) *pp
          duV_dp  = duV_dp + (ord_spline+1-i) * uV_psat_spline(i,j_sat) *pp
          dvL_dp  = dvL_dp + (ord_spline+1-i) * vL_psat_spline(i,j_sat) *pp
          dvV_dp  = dvV_dp + (ord_spline+1-i) * vV_psat_spline(i,j_sat) *pp
       ENDDO
!
!
       vL = 0_pr; uL = 0_pr;  vV = 0_pr;  uV = 0_pr
       DO i = 1, ord_spline+1
          pp = p_TP**(i-1)
          vL = vL + vL_psat_spline(ord_spline+2-i, j_sat) * pp
          uL = uL + uL_psat_spline(ord_spline+2-i, j_sat) * pp
          vV = vV + vV_psat_spline(ord_spline+2-i, j_sat) * pp
          uV = uV + uV_psat_spline(ord_spline+2-i, j_sat) * pp
       ENDDO
!
       x_out   = (v_in - vL) / (vV - vL)
       ratio   = ((uV - uL)/(vV - vL))   ! (J/kg)/(m3/kg)
       du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
       dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp
       du_dr_p = -v_in*v_in*ratio
!
!
       dp_du_v = 1_pr / (du_dp_x - ratio*dv_dp_x)
       dp_dv_u = du_dr_p / dp_du_v * 1_pr/(v_in*v_in) 
!
!       dT_du_v = 0.0
!       dT_dv_u = 0.0       
!
!       print*, 'du_dr_p',du_dr_p, 'dp_du_v',dp_du_v
       IF ((dp_du_v /= dp_du_v) .OR. (dp_dv_u /=  dp_dv_u) ) THEN
         STOP '**TP Derivatives problem in CO2DER case (5)'
       ENDIF
!
!
!CASE( 6 )
ELSEIF (flag_loca == 6) THEN
!        
        IF (u_in .LT. -123.74e3_pr) THEN
! In Solid phase, but we push it back to LP
         u_in  = -123.74e3_pr + 1e3_pr
         f_out = 2_pr
         Print*,'** out of range (SOLID) in Interp_table case(6)'
        ENDIF
         gamma_pg = 1.313_pr
         e_pg     = 236.0294e3_pr
!
         dp_du_v  = (gamma_pg-1_pr)/v_in
         dp_dv_u  = -(gamma_pg-1_pr)*(u_in+e_pg)/(v_in*v_in)         
!
!         dT_du_v  = (gamma_pg-1_pr)/R
!         dT_dv_u  = 0.0
!
         IF ((dp_du_v /= dp_du_v) .OR. (dp_dv_u /=  dp_dv_u) ) THEN
           STOP '**PG Derivatives problem in CO2DER case (6)'
         ENDIF
!
!END SELECT
!
ELSE
         CALL dpdu_v(T_in, v_in, deriv)
         dp_du_v = deriv
!
         CALL dpdr_u(T_in, v_in, deriv)
         dp_dv_u = - deriv * 1_pr/(v_in*v_in)
ENDIF
END SUBROUTINE CO2DER
!
END MODULE derivees
MODULE axl_solvers
!
! It contains algorithms and numerical methods used for the inversion of the
! Span-Wagner EoS, necessary for the evaluation of properties in each node of the
! grid.
! 
! It contains a 2D Newton-Raphson algorithm, a 1D Newton-Raphson algorithm, a
! Brent algorithm and the corresponding functions of which we seek the zeros.
!==============================================================================
!============================================================================== 
!
USE def_constants
USE properties
!USE def_variables, ONLY: vL_psat_spline, vV_psat_spline,&
!                        &uL_psat_spline, uV_psat_spline,&
!                        &Tsat_psat_spline, saturP
!USE Interp_table
IMPLICIT NONE
!
!PRIVATE
!PUBLIC  New_Rap2D, New_Rap3D, New_Rap1D, BrentRoots
CONTAINS
!
!
!
!===============================================================================
      SUBROUTINE New_Rap2Daxl(MODE, out1_NewRap, out2_NewRap, &
     &           resnorm, Niter, exitflag, in_1, in_2,in_3,in_4, guess_1, guess_2)
!===============================================================================
!
      IMPLICIT NONE
!
! Global variables
      INTEGER, INTENT(IN)  :: MODE
      INTEGER, INTENT(OUT) :: exitflag, Niter
      REAL(pr),INTENT(IN)  :: guess_1, guess_2, in_1, in_2,in_3,in_4
      REAL(pr),INTENT(OUT) :: out1_NewRap, out2_NewRap, resnorm
!
! Local variables                      
      INTEGER              :: n, nx, nf, INFO, MAX_ITER                 
      INTEGER,POINTER      :: IPIV(:)
      REAL(8) ::   x, TOL_X,  TOL_FUN, ALPHA,  MIN_LAMBDA, MAX_LAMBDA,&
     &          Dx_J, lambda, slope,   fffold, lambda_min, fff,        &
     &          fff2, A_l, lambda2, lambda_OLD, aa, bb, discriminant 
      REAL(8), DIMENSION (2,1)  ::  XXX, F, delta, XXX_forw, XXX_back,&
     &       F_forw, F_back, dF, TYPX, dx_star, dx, XXX_old, C_l, aabb  
      REAL(8), DIMENSION (1,2)  ::  g
      REAL(8), DIMENSION (2,2)  ::  J, J0, Jstar, AAA, B_l
      !
      ! ------------- INITIALIZATION ----------
      XXX(1,1) = guess_1 
      XXX(2,1) = guess_2
      !
      !   Options
      !
      TOL_X      = 1.d-20           ! relative max step tolerance-20
      TOL_FUN    = 1.d-12           ! function tolerance -12
      MAX_ITER   = 500             ! max number of iterations
      ALPHA      = 1.d-4            ! criteria for decrease -4
      MIN_LAMBDA = 0.1d0            ! min lambda 0.1,0.5
      MAX_LAMBDA = 0.5d0 
      TYPX       = abs(XXX)         ! x scaling value, remove zeros
      !
      !
      call F_New_Rap2D (MODE, F, XXX, in_1, in_2,in_3,in_4)
      !
      ! ---- Jacobian estimation
      !
      Dx_J = 0.7d-9        ! finite difference delta
      nx   = 2             ! degrees of freedom
      nf   = 2             ! number of functions
      DO n = 1,nx
         delta(1,1) = 0.d0; delta(2,1)    = 0.d0
         delta(n,1) = delta(n,1) + Dx_J 
         XXX_forw   = XXX + delta 
         XXX_back   = XXX - delta
         call F_New_Rap2D (MODE, F_forw, XXX_forw, in_1, in_2,in_3,in_4)
         call F_New_Rap2D (MODE, F_back, XXX_back, in_1, in_2,in_3,in_4)
         dF      = F_forw - F_back   ! delta F
         J(1, n) = dF(1,1)/Dx_J/2.d0 ! derivatives dF/d_n
         J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
      ENDDO
      J0(1,1) = 1.d0 / TYPX(1,1)  ! Jacobian scaling matrix
      J0(1,2) = 1.d0 / TYPX(2,1)
      J0(2,1) = J0(1,1)
      J0(2,2) = J0(1,2)
      Jstar   = J/J0;             ! scale Jacobian
      !
      resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1))
      exitflag = 1
      !
      !--- SOLVER -------------------
      !
      Niter  = 0     ! start counter
      lambda = 1.d0  ! backtracking
      lambda_OLD = lambda
!
      allocate(IPIV(nf))
!           
 1    DO WHILE (((resnorm .GT. TOL_FUN) .OR. (lambda .LT. 1.d0)) &
     &        .AND.  (exitflag >= 0)   .AND. (Niter <= MAX_ITER)) 
               Niter = Niter + 1
              ! 
               IF (lambda==1.d0) THEN       
              ! Newton-Raphson solver
              ! dx_star  = -Jstar\F      calculate Newton step
                 AAA     = -Jstar
                 dx_star = F
                !call PLU decomposition routine from LAPACK
                 call DGETRF( nf, nf,  AAA,nf, IPIV, INFO)
                 call DGETRS('N', nf,1,AAA,nf, IPIV, dx_star,nf,INFO)   
                 dx      = dx_star*TYPX
                 g       = MATMUL(TRANSPOSE(F),Jstar)
                 slope   = g(1,1)*dx_star(1,1) + g(1,2)*dx_star(2,1)
                 fffold  = SUM(F*F)
                 XXX_old = XXX      
                 lambda_min = TOL_X/MAXVAL(ABS(dx)/ABS(XXX_old))
               ENDIF
!      
!        print*, 'LAMBDA = ', lambda, 'resnorm',resnorm
               IF (lambda < lambda_min) THEN
                  exitflag = -2; ! XXX is too close to XXX_OLD 
               !   print*,'XXX is too close to XXX_OLD'
               !ELSEIF any(isnan(dx)) || any(isinf(dx))
               !    exitflag = -1; ! matrix may be singular
               !    STOP
               ENDIF
! 
! XXX at new step  
!     
         XXX = XXX_old + dx*lambda
!        print*, 'resnorm',resnorm
!        print*,'dx*lambda= ',dx*lambda
!        print*,'xxx', XXX
!        print*, 'lambda_min', lambda_min
         call F_New_Rap2D (MODE, F, XXX, in_1, in_2,in_3,in_4)
         !
         ! ---- Jacobian estimation
         !
         DO n = 1,nx
        delta(1,1)    = 0.d0; delta(2,1)    = 0.d0
        delta(n,1)    = delta(n,1) + Dx_J 
        XXX_forw   = XXX + delta 
        XXX_back   = XXX - delta
          call F_New_Rap2D (MODE, F_forw, XXX_forw, in_1, in_2,in_3,in_4)
          call F_New_Rap2D (MODE, F_back, XXX_back, in_1, in_2,in_3,in_4)
        dF      = F_forw - F_back    ! delta F
        J(1, n) = dF(1,1)/Dx_J/2.d0  ! derivatives dF/d_n
        J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
        ENDDO      
        Jstar  = J/J0        ! scale Jacobian
        fff    = SUM(F*F)    ! f to be minimized
!      
! Optimization
!      
          IF (fff > fffold + ALPHA*lambda*slope) THEN
              IF (lambda .eq. 1.d0) THEN
                  lambda = -slope/2.d0/(fff-fffold-slope) ! calculate lambda
              ELSE
                  A_l      =  1.d0/(lambda_OLD - lambda2)
                  B_l(1,1) =  1.d0/lambda_OLD**2.d0
                  B_l(1,2) = -1.d0/lambda2**2.d0
                  B_l(2,1) = -lambda2/lambda_OLD**2.d0
                  B_l(2,2) =  lambda_OLD/lambda2**2.d0
                  C_l(1,1) =  fff-fffold-lambda_OLD*slope
                  C_l(2,1) =  fff2-fffold-lambda2*slope
                  !
                  aabb = A_l* MATMUL(B_l,C_l)
                  aa   = aabb(1,1)
                  bb   = aabb(2,1)
                 IF (aa == 0.d0) THEN
                      lambda = -slope/2.d0/bb;
                 ELSE
                      discriminant = bb**2.d0 - 3.d0*aa*slope;
                      IF (discriminant < 0.d0) THEN
                          lambda = MAX_LAMBDA*lambda_OLD;
                      ELSEIF (bb <= 0.d0) THEN
                          lambda = (-bb + sqrt(discriminant))/3.d0/aa
                      ELSE
                          lambda = -slope/(bb + sqrt(discriminant))
                      ENDIF
           ENDIF
                 lambda = min(lambda,MAX_LAMBDA*lambda_OLD)! minimum step length
              ENDIF      
          ELSE
              lambda = 1.d0; ! fraction of Newton step
          ENDIF      
          IF (lambda < 1.d0) THEN
              lambda2 = lambda_OLD;
              fff2    = fff;                     ! save 2nd most previous value
              lambda  = max(lambda,MIN_LAMBDA*lambda_OLD) ! minimum step length
              GO TO 1
          ENDIF
      !
      !
          resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1))
      !
      ENDDO
      !
      deallocate(IPIV)
      out1_NewRap = XXX(1,1)
      out2_NewRap = XXX(2,1)     
      END SUBROUTINE New_Rap2Daxl
!
!
!
      SUBROUTINE F_New_Rap2D (MODE, F, XXX, in_1, in_2,in_3,in_4)     
      IMPLICIT NONE 
      INTEGER,  INTENT(IN) :: MODE         
      REAL(pr), INTENT(IN) :: in_1, in_2, in_3,in_4
      REAL(pr), DIMENSION (2,1), INTENT(IN)   :: XXX
      REAL(pr), DIMENSION (2,1), INTENT(OUT)  :: F
      REAL(pr), DIMENSION (2,1)  :: F_out
      REAL(pr) :: F1_MODE, F2_MODE, Helmholtz, T, v, p, e, cv, cp, s, c, &
     &            v_l, p_l, s_l, e_l, g_l, v_v, p_v, s_v, e_v, g_v,&
     &            helmho_v,helmho_l,deriv,dummy1,dummy2,x_out,a_out,entro,enth
      REAL(pr) :: psat, Tsat, vvsat, vlsat, uvsat, ulsat,sv,sl,qual,velo,rhoinv
      REAL(pr) :: p1,p2,p3,duL_dp, duV_dp, dvL_dp, dvV_dp,sound,du_dp_x,dv_dp_x,ratio
!           
      IF     (MODE .EQ. 1) THEN
! Calculation of the saturation specific volumes of vapor 
! and liquid phase.
! The saturation specific volume is obtained by imposing:
!  p_l = p_v         pressure equality
!  g_l = g_v         Gibbs free enthalpy equality
!
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = in_1
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v) 
!          g_l    = Helmholtz(v_l,T) + p_l*v_l*1e-3_pr      ! kJ / kg
!          g_v    = Helmholtz(v_v,T) + p_v*v_v*1e-3_pr      ! kJ / kg
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
!
      ELSEIF (MODE .EQ. 2) THEN
! Calculation of temperature and specific volume for imposed pressure p
! and specific internal energy, e.
! 
! For this function:
!         in_1     = p
!         in_2     = e
!         XXX(1,1) = T
!         XXX(2,1) = v
!
! 
          T   = XXX(1,1)
          v   = XXX(2,1)
          CALL pressure(T,v,p)
          CALL inter_energy(T,v,e)
          F(1,1) = (in_1 - p)*1e-6_pr         ! Pa
          F(2,1) = (in_2 - e)*1e-3_pr         ! J/kg
!print*, in_1,in_2, p,e
!
!
      ELSEIF (MODE .EQ. 3) THEN
! META liquid: dpdv_T  = 0 and e(t,v) = e_in
! For this function:
!         in_1     = e
!         in_2     = 
!         XXX(1,1) = T
!         XXX(2,1) = v_l
!
! 
          T   = XXX(1,1)
          v_l   = XXX(2,1)
!
        CALL inter_energy(T,v_l,e)
        CALL dpdv_T(T,v_l,deriv)
!
          F(1,1) = deriv * 1e-6_pr
          F(2,1) = (in_1 - e) *1e-3_pr          
!
!
      ELSEIF (MODE .EQ. 4) THEN
! isentropic
          psat      = XXX(1,1)
          rhoinv    = XXX(2,1)
!          s      = in1
!          htot   = in_2 
!          dA     = in_3
!          u(i-1) = in_4
!
          CALL satprop(3, psat, Tsat, vvsat, vlsat, uvsat, ulsat)
          CALL axlpress(Tsat,vvsat,vlsat,p1,p2,p3)
          psat = (psat+p1+p2+p3)/4.0
          CALL satprop(3, psat, Tsat, vvsat, vlsat, uvsat, ulsat)

          CALL entropy(Tsat, vvsat, sv)       
          CALL entropy(Tsat, vlsat, sl)
!     
         qual = abs((rhoinv - vlsat) / (vvsat-vlsat))
!         print*, 'v',rhoinv, 'qual',qual, vlsat
        CALL satderiv(3, psat, duL_dp, duV_dp, dvL_dp, dvV_dp)


!!
        ratio   = ((uvsat - ulsat)/(vvsat - vlsat))   ! (J/kg)/(m3/kg)
        du_dp_x = x_out * duV_dp + (1_pr - x_out) * duL_dp
        dv_dp_x = x_out * dvV_dp + (1_pr - x_out) * dvL_dp

!!
        sound    = SQRT((psat  + ratio)/(du_dp_x - ratio * dv_dp_x)) * vlsat
        velo     = 1.0/((in_4/sound)-1) * in_4*in_3 + in_4 

!        print*, 'velo', velo
!         velo = in_3 * rhoinv

         enth = in_2 - 0.5*velo*velo  
!       print*, 'p,x',psat,qual,'T',Tsat
!       print*, 'Sv',sv, 'Sl',sl
!       print*, ' '
          F(1,1) =   (in_1 - qual*sv + (1.0-qual)*sl) *1e-3_pr
          F(2,1) =  (enth - (uvsat+psat*vvsat)*qual - (ulsat+psat*vlsat)*(1.0-qual))  *1e-3_pr

      ELSE
         print*,'MODE of New_Rap2D unknown'
         STOP
      ENDIF
!
      END SUBROUTINE F_New_Rap2D
!

!
!===============================================================================
      SUBROUTINE New_Rap3Daxl(MODE, out1_NewRap, out2_NewRap, out3_NewRap, &
     &           resnorm, Niter, exitflag, in_1,in_2, guess_1, guess_2, guess_3)
!===============================================================================
!
      IMPLICIT NONE
!
! Global variables
      INTEGER, INTENT(IN)  :: MODE
      INTEGER, INTENT(OUT) :: exitflag, Niter
      REAL(pr),INTENT(IN)  :: guess_1, guess_2, guess_3, in_1, in_2!,in_3
      REAL(pr),INTENT(OUT) :: out1_NewRap, out2_NewRap, out3_NewRap, resnorm
!
! Local variables                      
      INTEGER              :: n, nx, nf, INFO, MAX_ITER                 
      INTEGER,POINTER      :: IPIV(:)
      REAL(8) ::   x, TOL_X,  TOL_FUN, ALPHA,  MIN_LAMBDA, MAX_LAMBDA,&
     &          Dx_J, lambda, slope,   fffold, lambda_min, fff,        &
     &          fff2, A_l, lambda2, lambda_OLD, aa, bb, discriminant 
      REAL(8), DIMENSION (3,1)  ::  XXX, F, delta, XXX_forw, XXX_back,&
     &       F_forw, F_back, dF, TYPX, dx_star, dx, XXX_old, C_l, aabb  
      REAL(8), DIMENSION (1,3)  ::  g
      REAL(8), DIMENSION (3,3)  ::  J, J0, Jstar, AAA, B_l
      !
      ! ------------- INITIALIZATION ----------
      XXX(1,1) = guess_1 
      XXX(2,1) = guess_2
      XXX(3,1) = guess_3
      !
      !   Options
      !
      TOL_X      = 1.d-20           ! relative max step tolerance
      TOL_FUN    = 1.d-12           ! function tolerance
      MAX_ITER   = 500             ! max number of iterations
      ALPHA      = 1.d-4            ! criteria for decrease
      MIN_LAMBDA = 0.1d0            ! min lambda
      MAX_LAMBDA = 0.5d0 
      TYPX       = abs(XXX)         ! x scaling value, remove zeros
      !
      !
      call F_New_Rap3D (MODE, F, XXX, in_1,in_2)
      !
      ! ---- Jacobian estimation
      !
      Dx_J = 1.d-6         ! finite difference delta
      nx   = 3             ! degrees of freedom
      nf   = 3             ! number of functions
      DO n = 1,nx
         delta(1,1) = 0.d0; delta(2,1) = 0.d0; delta(3,1) = 0.d0
         delta(n,1) = delta(n,1) + Dx_J 
         XXX_forw   = XXX + delta 
         XXX_back   = XXX - delta
         call F_New_Rap3D (MODE, F_forw, XXX_forw, in_1,in_2)
         call F_New_Rap3D (MODE, F_back, XXX_back, in_1,in_2)
         dF      = F_forw - F_back   ! delta F
         J(1, n) = dF(1,1)/Dx_J/2.d0 ! derivatives dF/d_n
         J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
         J(3, n) = dF(3,1)/Dx_J/2.d0 ! derivatives dF/d_n
      ENDDO
      J0(1,1) = 1.d0 / TYPX(1,1)  ! Jacobian scaling matrix
      J0(1,2) = 1.d0 / TYPX(2,1)
      J0(1,3) = 1.d0 / TYPX(3,1)
      J0(2,1) = J0(1,1)
      J0(2,2) = J0(1,2)
      J0(2,3) = J0(1,3)
      J0(3,1) = J0(1,1)
      J0(3,2) = J0(1,2)
      J0(3,3) = J0(1,3)
      Jstar   = J/J0;             ! scale Jacobian
      !
      resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1)+ F(3,1)*F(3,1))
      exitflag = 1
      !
      !--- SOLVER -------------------
      !
      Niter  = 0     ! start counter
      lambda = 1.d0  ! backtracking
      lambda_OLD = lambda
!
      allocate(IPIV(nf))
!           
 1    DO WHILE (((resnorm .GT. TOL_FUN) .OR. (lambda .LT. 1.d0)) &
     &        .AND.  (exitflag >= 0)   .AND. (Niter <= MAX_ITER)) 
               Niter = Niter + 1
              ! 
               IF (lambda==1.d0) THEN       
              ! Newton-Raphson solver
              ! dx_star  = -Jstar\F      calculate Newton step
                 AAA     = -Jstar
                 dx_star = F
                !call PLU decomposition routine from LAPACK
                 call DGETRF( nf, nf,  AAA,nf, IPIV, INFO)
                 call DGETRS('N', nf,1,AAA,nf, IPIV, dx_star,nf,INFO)   
                 dx      = dx_star*TYPX
                 g       = MATMUL(TRANSPOSE(F),Jstar)
                 slope   = g(1,1)*dx_star(1,1) + g(1,2)*dx_star(2,1) +&
                &          g(1,3)*dx_star(3,1)
                 fffold  = SUM(F*F)
                 XXX_old = XXX      
                 lambda_min = TOL_X/MAXVAL(ABS(dx)/ABS(XXX_old))
               ENDIF
!      
!        print*, 'LAMBDA = ', lambda, 'resnorm',resnorm
               IF (lambda < lambda_min) THEN
                  exitflag = -2; ! XXX is too close to XXX_OLD 
               !   print*,'XXX is too close to XXX_OLD'
               !ELSEIF any(isnan(dx)) || any(isinf(dx))
               !    exitflag = -1; ! matrix may be singular
               !    STOP
               ENDIF
! 
! XXX at new step  
!     
         XXX = XXX_old + dx*lambda
!        print*, 'resnorm',resnorm
!        print*,'dx*lambda= ',dx*lambda
!        print*,'xxx', XXX
!        print*, 'lambda_min', lambda_min
         call F_New_Rap3D (MODE, F, XXX, in_1,in_2)
         !
         ! ---- Jacobian estimation
         !
         DO n = 1,nx
        delta(1,1)    = 0.d0; delta(2,1) = 0.d0; delta(3,1)=0.d0
        delta(n,1)    = delta(n,1) + Dx_J 
        XXX_forw   = XXX + delta 
        XXX_back   = XXX - delta
          call F_New_Rap3D (MODE, F_forw, XXX_forw, in_1,in_2)
          call F_New_Rap3D (MODE, F_back, XXX_back, in_1,in_2)
        dF      = F_forw - F_back    ! delta F
        J(1, n) = dF(1,1)/Dx_J/2.d0  ! derivatives dF/d_n
        J(2, n) = dF(2,1)/Dx_J/2.d0 ! derivatives dF/d_n
        J(3, n) = dF(3,1)/Dx_J/2.d0 ! derivatives dF/d_n
        ENDDO      
        Jstar  = J/J0        ! scale Jacobian
        fff    = SUM(F*F)    ! f to be minimized
!      
! Optimization
!      
          IF (fff > fffold + ALPHA*lambda*slope) THEN
              IF (lambda .eq. 1.d0) THEN
                  lambda = -slope/2.d0/(fff-fffold-slope) ! calculate lambda
              ELSE
                  A_l      =  1.d0/(lambda_OLD - lambda2)
                  B_l(1,1) =  1.d0/lambda_OLD**2.d0
                  B_l(1,2) = -1.d0/lambda2**2.d0
                  B_l(2,1) = -lambda2/lambda_OLD**2.d0
                  B_l(2,2) =  lambda_OLD/lambda2**2.d0
                  C_l(1,1) =  fff-fffold-lambda_OLD*slope
                  C_l(2,1) =  fff2-fffold-lambda2*slope
                  !
                  aabb = A_l* MATMUL(B_l,C_l)
                  aa   = aabb(1,1)
                  bb   = aabb(2,1)
                 IF (aa == 0.d0) THEN
                      lambda = -slope/2.d0/bb;
                 ELSE
                      discriminant = bb**2.d0 - 3.d0*aa*slope;
                      IF (discriminant < 0.d0) THEN
                          lambda = MAX_LAMBDA*lambda_OLD;
                      ELSEIF (bb <= 0.d0) THEN
                          lambda = (-bb + sqrt(discriminant))/3.d0/aa
                      ELSE
                          lambda = -slope/(bb + sqrt(discriminant))
                      ENDIF
           ENDIF
                 lambda = min(lambda,MAX_LAMBDA*lambda_OLD)! minimum step length
              ENDIF      
          ELSE
              lambda = 1.d0; ! fraction of Newton step
          ENDIF      
          IF (lambda < 1.d0) THEN
              lambda2 = lambda_OLD;
              fff2    = fff;                     ! save 2nd most previous value
              lambda  = max(lambda,MIN_LAMBDA*lambda_OLD) ! minimum step length
              GO TO 1
          ENDIF
      !
      !
          resnorm = sqrt(F(1,1)*F(1,1) + F(2,1)*F(2,1) + F(3,1)*F(3,1))
      !
      ENDDO
      !
      deallocate(IPIV)
      out1_NewRap = XXX(1,1)
      out2_NewRap = XXX(2,1)     
      out3_NewRap = XXX(3,1)     
      END SUBROUTINE New_Rap3Daxl
!
!
!
      SUBROUTINE F_New_Rap3D (MODE, F, XXX, in_1,in_2)     
      IMPLICIT NONE 
      INTEGER,  INTENT(IN) :: MODE         
      REAL(pr), INTENT(IN) :: in_1, in_2!, in_3
      REAL(pr), DIMENSION (3,1), INTENT(IN)   :: XXX
      REAL(pr), DIMENSION (3,1), INTENT(OUT)  :: F
      REAL(pr), DIMENSION (3,1)  :: F_out
      REAL(pr) :: F1_MODE, F2_MODE, Helmholtz, T, v, p, e, cv, cp, s, c, &
     &            v_l, p_l, s_l, e_l, g_l, v_v, p_v, s_v, e_v, g_v,&
     &            helmho_v,helmho_l,x,y,z,qual         
!           
      IF (MODE .EQ. 1) THEN
! FOR LL right boundary (liquid saturation line):
!  p_l = p_v         pressure equality
!  g_l = g_v         Gibbs free enthalpy equality
!  el = e            at one interal energy
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)                
          T   = XXX(3,1)
          e = in_1      
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
          CALL inter_energy(T,v_l,e_l)         
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
          F(3,1) = (e_l - e)*1e-3_pr      
!cas test for 3D solver
      ELSEIF (MODE .EQ. 2) THEN
          x=  XXX(1,1)
          y=  XXX(2,1)
          z=  XXX(3,1)
!
          F(1,1) = sin(x)
          F(2,1) = cos(y)
          F(3,1) = z*z*z - 6_pr*z*z + 11_pr*z -6
!
!           
      ELSEIF (MODE .EQ. 3) THEN
!  FOR TP region
!  p=p_l         pressure equality
!  p =p_v        pressure equality
!  g_l = g_v     Gibbs free enthalpy equality
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = XXX(3,1)
          p = in_1
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
!
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (p_v - p)*1e-6_pr
          F(3,1) = (g_l - g_v)*1e-3_pr
      ELSEIF (MODE .EQ. 4) THEN
!  FOR LH right boundary (vapor saturation line)
!  p_l = p_v         pressure equality
!  g_l = g_v         Gibbs free enthalpy equality
!  ev = e            at one interal energy
! That is the Maxwell criterion for saturation.
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = XXX(3,1)
          e = in_1
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
          CALL inter_energy(T,v_v,e_v)
!         
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
          F(3,1) = (e_v - e)*1e-3_pr
!
     ELSEIF (MODE .EQ. 5) THEN
! for a given input couple of values of specific internal energy and
! specific volume, the temperature, vapor specific volume, liquid specific
! volume, are evalued at sauration and the corresponding quality is
! computed. (TP region)
!   (v,e)--> (Vv, Vl, T, x)  
!   F1 = pv = pl
!   F2 = gv = gl
!   F3 = e - x*ev - (1-x)*el
!   x = (v-Vl)/(Vv - Vl)
!
          v_l = XXX(1,1)
          v_v = XXX(2,1)
          T   = XXX(3,1)
          e = in_1
          v = in_2
!          
          CALL pressure(T,v_l,p_l)
          CALL pressure(T,v_v,p_v)
!         
          CALL helmho(T,v_l,helmho_l)
          CALL helmho(T,v_v,helmho_v)
!
          CALL inter_energy(T,v_v,e_v)
          CALL inter_energy(T,v_l,e_l)
!         
          qual = (v - v_l)/(v_v-v_l)
          g_l    = helmho_l + p_l*v_l      ! J / kg
          g_v    = helmho_v + p_v*v_v
!
          F(1,1) = (p_l - p_v)*1e-6_pr
          F(2,1) = (g_l - g_v)*1e-3_pr
          F(3,1) = (e - qual*e_v - (1_pr - qual)*e_l)*1e-3_pr        
!
      ELSE
         print*,'MODE of New_Rap3D unknown'
         STOP
      ENDIF
    END SUBROUTINE F_New_Rap3D
!
!===============================================================================
          SUBROUTINE New_Rap1Daxl(MODE, out_1, out_2, resnorm, Niter,&      
     &                             exitflag, GGG, X0, in_1, out3)
!===============================================================================
!         1D         TWO-PHASE or SINGLE-PHASE
!-------------------------------------------------------------------
!
!  Input :
!  -------
!     MODE        =  it will depend on the used function
!     GGG         =  idem
!     in_1        =  idem
!     in_2        =  idem
!     X0          =  idem
!
!
!  Output :
!  -------
!
!     out_1       =  idem
!     out_2       =  idem
!
!-------------------------------------------------------------------
!                                         M. De Lorenzo      03/2016
!-------------------------------------------------------------------
!
!
      IMPLICIT NONE
!
      INTEGER             ::  MAX_ITER
      INTEGER, INTENT(IN) ::  MODE
      INTEGER, INTENT(OUT) :: exitflag, Niter
      REAL(8), INTENT(IN)   :: GGG, X0, in_1
      REAL(8), INTENT(OUT)  :: out_1, out_2, resnorm, out3
      REAL(8)  ::  TOL_X, TOL_FUN, ALPHA, MIN_LAMBDA, MAX_LAMBDA, Jstar,&
     &  lambda, slope, fffold, lambda_min, fff, fff2, A_l, aa, bb, Dx_J,&
     &  discriminant, lambda2, lambda_OLD, XXX, F, delta, XXX_forw, J0,&
     &  XXX_back, F_forw, F_back, dF, TYPX, dx_star, dx, XXX_old, g, J  
      REAL(8), DIMENSION (2,2)  ::  B_l
      REAL(8), DIMENSION (2,1)  ::  C_l, aabb
!
!
      XXX = X0                        ! Initial value
!
!   Options
!
      TOL_X      = 1d-20            ! relative max step tolerance
      TOL_FUN    = 1d-12            ! function tolerance
      MAX_ITER   = 500              ! max number of iterations
      ALPHA      = 1d-4             ! criteria for decrease
      MIN_LAMBDA = 1d-1             ! min lambda
      MAX_LAMBDA = 5d-1
      TYPX       = abs(XXX)           ! x scaling value, remove zeros
!
! ---- Function F definition
!      F       = GGG_input - GGG
!
      call F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out3)
!
!
! --------- Jacobian estimation-----------------
!
      Dx_J       = 1d-6         ! finite difference delta
      delta      = Dx_J
      XXX_forw   = XXX + delta
      XXX_back   = XXX - delta
      call F_New_Rap1D(MODE, F_forw, out_2, XXX_forw, GGG, in_1, out3)
      call F_New_Rap1D(MODE, F_back, out_2, XXX_back, GGG, in_1, out3)
      dF       = F_forw - F_back    ! delta F
      J        = dF/Dx_J/2d0        ! derivatives dF/d_n
      J0       = 1d0 / TYPX         ! Jacobian scaling factor
      Jstar    = J/J0;              ! scale Jacobian
      resnorm  = abs(F)             ! Norm of residues
      exitflag = 1
!
!
!--- SOLVER -------------------
!
      Niter  = 0
      lambda = 1d0                ! backtracking
      lambda_OLD = lambda
!
!
!
1       DO WHILE ( ((resnorm>TOL_FUN) .OR. (lambda<1d0)) .AND. &
     &             (exitflag>=0) .AND. (Niter<=MAX_ITER))
             Niter = Niter + 1
!
!--------- Newton-Raphson solver
!
             IF (lambda .eq. 1.0d0) THEN
               dx_star = -F/Jstar        ! calculate Newton step
               dx      = dx_star*TYPX
               g       = F*Jstar
               slope   = g*dx_star
               fffold  = F*F  
               XXX_old = XXX
               lambda_min = TOL_X/(ABS(dx)/ABS(XXX_old))
            ENDIF
!
!--------- Check about proximity of XXX and XXX_OLD
!
             IF (lambda < lambda_min) THEN
                exitflag = 2;
                !print*,'XXX is too close to XXX_OLD'
                !EXIT ! OUT NewRap
             ENDIF
!
!--------- Eventually, backtracking of New-Rap step
!
             XXX = XXX_old + dx*lambda
             call F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out3)
!
!--------- Jacobian estimation
!
             XXX_forw   = XXX + delta
             XXX_back   = XXX - delta
             call F_New_Rap1D(MODE, F_forw, out_2, XXX_forw, GGG, in_1,&
     & out3)
             call F_New_Rap1D(MODE, F_back, out_2, XXX_back, GGG, in_1,&
     & out3)
             dF     = F_forw - F_back    ! delta F
             J      = dF/Dx_J/2d0        ! derivatives dF/d_n
             Jstar  = J/J0               ! scale Jacobian
             fff    = F*F                ! f to be minimized
!
!--------- Optimization technique (minimizing fff = SUM(F*F) )
!
             IF (fff > fffold + ALPHA*lambda*slope) THEN
                 IF (lambda .eq. 1d0) THEN
                     lambda = -slope/2d0/(fff-fffold-slope) ! calculate lambda
                 ELSE
                     A_l      =  1d0/(lambda_OLD - lambda2)
                     B_l(1,1) =  1d0/lambda_OLD/lambda_OLD
                     B_l(1,2) = -1d0/lambda2/lambda2
                     B_l(2,1) = -lambda2/lambda_OLD/lambda_OLD
                     B_l(2,2) =  lambda_OLD/lambda2/lambda2
                     C_l(1,1) =  fff-fffold-lambda_OLD*slope
                     C_l(2,1) =  fff2-fffold-lambda2*slope
                     !
                     aabb = A_l* MATMUL(B_l,C_l)
                     aa   = aabb(1,1)
                     bb   = aabb(2,1)
                     IF (aa .EQ. 0.0d0) THEN
                         lambda = -slope/2d0/bb;
                     ELSE
                         discriminant = bb**2d0 - 3d0*aa*slope;
                         IF (discriminant < 0d0) THEN
                             lambda = MAX_LAMBDA*lambda_OLD;
                         ELSEIF (bb <= 0d0) THEN
                             lambda = (-bb + sqrt(discriminant))/3d0/aa
                         ELSE
                             lambda = -slope/(bb + sqrt(discriminant))
                         ENDIF
                     ENDIF
                 lambda = min(lambda,MAX_LAMBDA*lambda_OLD)     ! minimum step length
                 ENDIF
             ELSE
                 lambda = 1d0; ! fraction of Newton step
             ENDIF
             IF (lambda < 1d0) THEN
                 lambda2 = lambda_OLD;
                 fff2    = fff;       ! save 2nd most previous value
                 lambda  = max(lambda,MIN_LAMBDA*lambda_OLD) ! minimum step length
                 GO TO 1
             ENDIF
!
             resnorm = abs(F)
!
      END DO
!
      out_1 = XXX
!
      
      END SUBROUTINE New_Rap1Daxl
!
!
!===============================================================================
      SUBROUTINE F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out_3)
!===============================================================================
          IMPLICIT NONE
          INTEGER, INTENT(IN)  :: MODE
          REAL(8), INTENT(IN)  :: in_1, XXX, GGG
          REAL(8), INTENT(OUT) :: F, out_2,out_3
!
!LOCAL
          INTEGER :: i,j
          REAL(8) :: temp, e, v
          REAL(8) :: delta_p,press,e_l,e_v,V_v,V_l,qual 
          
          IF (MODE .EQ. 1) THEN
! (v,e) --> T: v=in_1, e=GGG, T=XXX
                v = in_1
                temp = XXX
!                
                CALL inter_energy(temp, v, e)
!                
                F = (e - GGG) * 1e-3_pr
                out_2 = 0.0_pr
                out_3 = 0.0_pr
!
!        
        ELSEIF (MODE .EQ. 2) THEN
! In two-phase region, (e,v) --> (psat,x,Tsat) 
!       
        press = XXX
        v = in_1
        e = GGG 
!        CALL satprop(3, press, temp, v_v, v_l, e_v, e_l)

!        print*, 'iter process',v,v_l, v_v
        out_3 = temp 
        qual = (v - v_l)/(v_v-v_l)
        out_2 = qual
        F = (e - qual*e_v - (1_pr - qual)*e_l) * 1e-3_pr
!
!       
        ELSEIF (MODE .EQ. 3) THEN
        v     = XXX
        temp  = in_1 
        CALL pressure(temp,v,press)
        F = (press - GGG) * 1e-6_pr
              
        ELSE
                print*,'MODE of New_Rap1D unknown'
                STOP
          ENDIF
!
      END SUBROUTINE F_New_Rap1D

!=======================================================================================
!
SUBROUTINE BrentRootsaxl(MODE, out_1, out_2, residue, Niter, GGG, lower, upper, in_1, in_2)
!
!=======================================================================================
!
      IMPLICIT NONE
      INTEGER, INTENT(IN)  :: MODE
      INTEGER, INTENT(OUT) :: Niter
      REAL(8), INTENT(IN)  :: lower, upper, GGG, in_1, in_2
      REAL(8), INTENT(OUT) :: out_1, out_2, residue

      INTEGER              :: done
      REAL(8), PARAMETER   :: FPP      = 1d-16 ! floating-point precision
      REAL(8), PARAMETER   :: MAX_ITER = 2d2   ! maximum allowed number of iterations
      REAL(8), PARAMETER   :: nearzero = 1d-16
      REAL(8) :: TOL, AA, BB, CC, DD, EE, FA, FB, FC, xm, PP, SS, QQ, RR,&
&                Tol1, Root, Minimum

      TOL    = 1d-12
      done   = 0
      Niter  = 0
!
      AA = lower
      BB = upper
      CALL F_Brent(MODE, FA, out_2, AA, GGG, in_1, in_2)
      IF (abs(FA) .LT. TOL) THEN
       out_1 = AA
       RETURN
      ENDIF
!
      CALL F_Brent(MODE, FB, out_2, BB, GGG, in_1, in_2)
      IF (abs(FB) .LT. TOL) THEN
       out_1 = BB
       RETURN
      ENDIF
!
! Check if root is bracketed
      IF (((FA .GT. 0d0) .AND. (FB .GT. 0d0)) .OR. ((FA .LT. 0d0) .AND.&
     & (FB .LT. 0d0))) THEN
       print*, 'ERROR: Root is not bracketed in MODE', MODE
       STOP
      ELSE
       FC = FB
       DO WHILE ((done .EQ. 0) .AND. (Niter .LT. MAX_ITER))
                Niter =  Niter + 1
!
                 IF (((FC .GT. 0d0) .AND. (FB .GT. 0d0)) .OR.&
     &                        ((FC .LT. 0d0) .AND. (FB .LT. 0d0))) THEN
                 ! rename AA, BB, CC and adjust bounding interval DD
                    CC = AA
                    FC = FA
                    DD = BB - AA
                    EE = DD
                 ENDIF
                 IF (abs(FC) .LT. abs(FB)) THEN
                    AA = BB
                    BB = CC
                    CC = AA
                    FA = FB
                    FB = FC
                    FC = FA
                 ENDIF
                 Tol1 = 2d0 * FPP * abs(BB) + 0.5d0 * TOL  ! convergence check
                 xm   = 0.5d0 * (CC - BB)
                 IF((abs(xm) .LE.Tol1) .OR. (abs(FA) .LT.nearzero)) THEN
                 ! a root has been found
                     Root        = BB
                     done        = 1
                     CALL F_Brent(MODE, residue, out_2,BB,GGG,in_1,in_2)
                 ELSE
                     IF ((abs(EE) .GE. Tol1) .AND.&
     &                                 (abs(FA) .GT. abs(FB))) THEN
                         SS = FB / FA  ! attempt inverse quadratic function
                         IF (abs(AA - CC) .LT. nearzero) THEN
                             PP = 2d0 * xm * SS
                             QQ = 1d0 - SS
                         ELSE
                             QQ = FA / FC
                             RR = FB / FC
                             PP = SS * (2d0 * xm * QQ * (QQ - RR) -&
     &                                           (BB- AA) * (RR - 1d0))
                             QQ = (QQ - 1d0) * (RR - 1d0) * (SS - 1d0)
                         ENDIF
                         IF (PP .GT. nearzero) THEN
                             QQ = -QQ
                         ENDIF
                         PP = abs(PP)
                         ! Evaluation of the minimum
                         IF ((3d0 * xm * QQ - abs(Tol1 * QQ)) .LT.&
     &                                             (abs(EE * QQ))) THEN
                            Minimum = 3d0 * xm * QQ - abs(Tol1 * QQ)
                         ELSE
                            Minimum = abs(EE * QQ)
                         ENDIF
!
                         IF ((2d0 * PP) .LT. Minimum) THEN
                         ! accept interpolation
                             EE = DD
                             DD = PP / QQ
                         ELSE
                         ! interpolation failed, use bisection
                             DD = xm
                             EE = DD
                         ENDIF
                     ELSE
                     ! bounds decreasing too slowly, use bisection
                         DD = xm
                         EE = DD
                     ENDIF
                     AA = BB  ! move last best guess to AA
                     FA = FB
                     IF (abs(DD) .GT. Tol1) THEN
                     ! evaluate new trial root
                         BB = BB + DD
                     ELSE
                         IF (xm .GT. 0d0) THEN
                             BB = BB + abs(Tol1)
                         ELSE
                             BB = BB - abs(Tol1)
                         ENDIF
                     ENDIF
                     CALL F_Brent(MODE, FB, out_2, BB, GGG, in_1, in_2)
                     IF (Niter .GT. MAX_ITER) THEN
                        print*, 'Max N iteration exceeded in Brent'
                        STOP
                     ENDIF
                 ENDIF
       END DO
      ENDIF
!
      out_1 = Root
!
END SUBROUTINE BrentRootsaxl
!
!
!===============================================================================
      SUBROUTINE F_Brent(MODE, F, out_2, XXX, GGG, in_1, in_2)
!===============================================================================
          IMPLICIT NONE
          INTEGER, INTENT(IN)  :: MODE
          REAL(8), INTENT(IN)  :: XXX, GGG, in_1, in_2
          REAL(8), INTENT(OUT) :: F, out_2
          REAL(8)              :: temp, v_v, v_l, e_v, e_l,e,press,v,qual,du_dp_x,dv_dp_x,ratio
          REAL(8)              :: enth, htot,velo,sv,sl,entro,duL_dp, duV_dp, dvL_dp, dvV_dp


    IF (MODE .EQ. 1) THEN
!
! In two-phase region, (e,v) --> (psat,x,Tsat)        
        press = XXX
        v = in_1
        e = GGG
!        CALL satprop(3, press, temp, v_v, v_l, e_v, e_l)

!        print*, 'iter process',v,v_l, v_v
        out_2 = temp
        qual = (v - v_l)/(v_v-v_l)
        F = (e - qual*e_v - (1_pr - qual)*e_l) * 1e-3_pr
!
!
    ELSEIF (MODE .EQ. 2) THEN
! isentropic
          press    = XXX
          enth     = GGG
!          velo     = in_1
!
          CALL satprop(3, press, temp, v_v, v_l, e_v, e_l)
! 
!          print*, 'T=',temp,'v_L',v_l, 'P', press
!         velo = in_1 * v_l
!        CALL satderiv(3, press, duL_dp, duV_dp, dvL_dp, dvV_dp)


!!
!        ratio   = ((e_v - e_l)/(v_v - v_l))   ! (J/kg)/(m3/kg)
!        du_dp_x =  duL_dp
!        dv_dp_x =  dvL_dp
!!
!        velo    = SQRT((press  + ratio)/(du_dp_x - ratio * dv_dp_x)) * v_l
         print*, 'sound liquid', velo
          
         F =  (enth - e_l - press*v_l - 0.5*velo*velo )  *1e-3_pr
!         F =  (entro - sl)  *1e-3_pr

    ELSE
         STOP 'MODE of BrentRoots unknown'
    ENDIF
!
     END SUBROUTINE F_Brent
!
!
!
!
!
!
!
END MODULE axl_solvers
!---------------------------------------------------------------------------------------------------
! All the formulations  have been taken from the original
! article,the Span-Wagner EoS for CO2.
! The EoS has been published in J. Phys. Chem. Ref. Data, Vol.25,
! pp. 1509-1596, 1996.
!---------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
! SUBROUTINE   deriv_disfonc
! @brief   Compute distance fuction p.1545 Table 32
! @comments All distance fuctions and their derivatives are involved only in
!           termes 40-42 of the residual part
! @authors Yu Fang
! @date    26-10-2016
!----------------------------------------------------------------------------------------------------
SUBROUTINE   deriv_disfonc ( T,v,trib40, trib41, trib42,&
                             dtrib_ddelt40, dtrib_ddelt41, dtrib_ddelt42,&
                             dtrib_dtau40, dtrib_dtau41, dtrib_dtau42,&
                             ddtrib_dddelt40, ddtrib_dddelt41, ddtrib_dddelt42,&
                             ddtrib_ddtau40,ddtrib_ddtau41, ddtrib_ddtau42,&
                             ddtrib_ddeltdtau40, ddtrib_ddeltdtau41,ddtrib_ddeltdtau42 )
     
     USE def_constants

     IMPLICIT NONE
   
!IN/OUT
     REAL(pr) :: T,v

     REAL(pr) :: trib40, trib41, trib42

     REAL(pr) :: dtrib_ddelt40, dtrib_ddelt41, dtrib_ddelt42,&
                 dtrib_dtau40, dtrib_dtau41, dtrib_dtau42

     REAL(pr) :: ddtrib_dddelt40, ddtrib_dddelt41, ddtrib_dddelt42,&
                 ddtrib_ddtau40,ddtrib_ddtau41, ddtrib_ddtau42,&
                 ddtrib_ddeltdtau40,ddtrib_ddeltdtau41,ddtrib_ddeltdtau42

!LOCAL
    REAL(pr) :: tri40,tri41,tri42,th

    REAL(pr) :: tau, delt, rho
    
    REAL(pr) :: dtri_ddelt40, dtri_ddelt41, dtri_ddelt42,&
                 ddtri_dddelt40, ddtri_dddelt41, ddtri_dddelt42

    
    REAL(pr) :: deltm1,invdeltm1,deltm1_s,invbet,inv2betm1,inv2betm2


!Preparation of  variables
 
    rho        = 1_pr    / v
    delt       = 1_pr     / (rho_cr*v)   
    tau        = T_cr    / T
!
!   
    deltm1     = delt    - 1_pr
    invdeltm1  = 1_pr    / deltm1
    deltm1_s  = deltm1 * deltm1
    invbet     = 1_pr    / bet40 
    inv2betm1  = 1_pr    / (2_pr * bet40) - 1_pr
    inv2betm2  = 1_pr    / (2_pr * bet40) - 2_pr
    
    th       = 1_pr - tau + AA40 * deltm1_s**(invbet/2_pr)
    tri40    = th**2_pr + BB40 * deltm1_s**a40
    tri41    = th**2_pr + BB41 * deltm1_s**a41
    tri42    = th**2_pr + BB42 * deltm1_s**a42   
!
!
!------------------------------------------------------------------------------------------------------------------------
!Compute triangle (DELTA)^bi 40-42
!------------------------------------------------------------------------------------------------------------------------
    trib40 = tri40**(b40)
    trib41 = tri41**(b41)
    trib42 = tri42**(b42)
!
!
!--------------------------------------------------------------------------------------------------------------------------
!Compute derivatives of triangle (DELTA) 40-42
!--------------------------------------------------------------------------------------------------------------------------

    dtri_ddelt40 = deltm1 * (AA40 * th * 2_pr / bet40 * deltm1_s**inv2betm1 + 2_pr * BB40 * a40 * deltm1_s**(a40-1_pr))
!    print*, dtri_ddelt40
    dtri_ddelt41 = deltm1 * (AA40 * th * 2_pr / bet40 * deltm1_s**inv2betm1 + 2_pr * BB41 * a41 * deltm1_s**(a41-1_pr))
 
    dtri_ddelt42 = deltm1 * (AA40 * th * 2_pr / bet40 * deltm1_s**inv2betm1 + 2_pr * BB42 * a42 * deltm1_s**(a42-1_pr))

!
!
    ddtri_dddelt40 =  invdeltm1 * dtri_ddelt40 + deltm1_s * (4_pr * BB40 * a40 * (a40 - 1_pr) * deltm1_s**(a40-2_pr) + &
                                                              2_pr * AA40**2_pr * invbet**2_pr * (deltm1_s**inv2betm1)**2_pr +&
                                                              AA40 * th * 4_pr * invbet * inv2betm1 * deltm1_s**inv2betm2) 

    ddtri_dddelt41 =  invdeltm1 * dtri_ddelt41 + deltm1_s * (4_pr * BB41 * a41 * (a41 - 1_pr) * deltm1_s**(a41-2_pr) + &
                                                              2_pr * AA40**2_pr * invbet**2_pr * (deltm1_s**inv2betm1)**2_pr +&
                                                              AA40 * th * 4_pr* invbet * inv2betm1 * deltm1_s**inv2betm2)

    ddtri_dddelt42 =  invdeltm1 * dtri_ddelt42 + deltm1_s * (4_pr * BB42 * a42 * (a42 - 1_pr) * deltm1_s**(a42-2_pr) + &
                                                              2_pr * AA40**2_pr * invbet**2_pr * (deltm1_s**inv2betm1)**2_pr +&
                                                              AA40 * th *4_pr* invbet * inv2betm1 * deltm1_s**inv2betm2)
!
!
!--------------------------------------------------------------------------------------------------------------------------------
!Compute derivatives of triangle^bi  40-42
!--------------------------------------------------------------------------------------------------------------------------------

    dtrib_ddelt40 = b40 * tri40**(b40-1_pr) * dtri_ddelt40
!    print*, dtrib_ddelt40,b40,tri40,dtri_ddelt40

    dtrib_ddelt41 = b41 * tri41**(b41-1_pr) * dtri_ddelt41
  
    dtrib_ddelt42 = b42 * tri42**(b42-1_pr) * dtri_ddelt42
!
!
    dtrib_dtau40  =  - 2_pr * th * b40 * tri40**(b40-1_pr)

    dtrib_dtau41  =  - 2_pr * th * b41 * tri41**(b41-1_pr)

    dtrib_dtau42  =  - 2_pr * th * b42 * tri42**(b42-1_pr)
!
!
    ddtrib_dddelt40 = b40 * (tri40**(b40-1_pr) * ddtri_dddelt40 + (b40 - 1_pr) * tri40**(b40-2_pr) * dtri_ddelt40**2_pr)
 
    ddtrib_dddelt41 = b41 * (tri41**(b41-1_pr) * ddtri_dddelt41 + (b41 - 1_pr) * tri41**(b41-2_pr) * dtri_ddelt41**2_pr)
 
    ddtrib_dddelt42 = b42 * (tri42**(b42-1_pr) * ddtri_dddelt42 + (b42 - 1_pr) * tri42**(b42-2_pr) * dtri_ddelt42**2_pr)
!
!
    ddtrib_ddtau40 = 2_pr * b40 * tri40**(b40-1_pr) + 4_pr * th**2_pr * b40 * (b40 - 1_pr) * tri40**(b40-2_pr)
  
    ddtrib_ddtau41 = 2_pr * b41 * tri41**(b41-1_pr) + 4_pr * th**2_pr * b41 * (b41 - 1_pr) * tri41**(b41-2_pr)
  
    ddtrib_ddtau42 = 2_pr * b42 * tri42**(b42-1_pr) + 4_pr * th**2_pr * b42 * (b42 - 1_pr) * tri42**(b42-2_pr)
!
!
    ddtrib_ddeltdtau40 = - AA40 * b40 * 2_pr * invbet * tri40**(b40-1_pr) * deltm1 * deltm1_s**inv2betm1&
                         - 2_pr * th * b40 * (b40 - 1_pr) * tri40**(b40-2_pr) * dtri_ddelt40
  
    ddtrib_ddeltdtau41 = - AA40 * b41 * 2_pr * invbet * tri41**(b41-1_pr) * deltm1 * deltm1_s**inv2betm1&
                         - 2_pr * th * b41 * (b41 - 1_pr) * tri41**(b41-2_pr) * dtri_ddelt41

    ddtrib_ddeltdtau42 = - AA40 * b42 * 2_pr * invbet * tri42**(b42-1_pr) * deltm1 * deltm1_s**inv2betm1&
                         - 2_pr * th * b42 * (b42 - 1_pr) * tri42**(b42-2_pr) * dtri_ddelt42
  
!
!
END SUBROUTINE deriv_disfonc
!---------------------------------------------------------------------------------------------------
! All the formulations  have been taken from the original
! article,the Span-Wagner EoS for CO2.
! The EoS has been published in J. Phys. Chem. Ref. Data, Vol.25,
! pp. 1509-1596, 1996.
!---------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
! SUBROUTINE   deriv_expfonc
! @brief   Compute expotential fuction Psi p.1545 Table 32
! @comments All exponential fuctions and their derivatives are involved
! only in termes 40-42 of the residual parts
! @authors Yu Fang
! @date    26-10-2016
!----------------------------------------------------------------------------------------------------
SUBROUTINE   deriv_expfonc( T, v, psi40, psi41, psi42,&
                            dpsi_ddelt40, dpsi_ddelt41, dpsi_ddelt42,&
                            dpsi_dtau40, dpsi_dtau41, dpsi_dtau42,&
                            ddpsi_dddelt40, ddpsi_dddelt41, ddpsi_dddelt42,&
                            ddpsi_ddtau40, ddpsi_ddtau41, ddpsi_ddtau42,&
                            ddpsi_ddeltdtau40, ddpsi_ddeltdtau41, ddpsi_ddeltdtau42 )





     USE def_constants

     IMPLICIT NONE

!IN/OUT

     REAL(pr) :: T,v
    
     REAL(pr) :: psi40, psi41, psi42

     REAL(pr) :: dpsi_ddelt40, dpsi_ddelt41, dpsi_ddelt42,&
                 dpsi_dtau40, dpsi_dtau41, dpsi_dtau42
  
     REAL(pr) :: ddpsi_dddelt40, ddpsi_dddelt41, ddpsi_dddelt42,&
                 ddpsi_ddtau40, ddpsi_ddtau41, ddpsi_ddtau42,&
                 ddpsi_ddeltdtau40, ddpsi_ddeltdtau41,ddpsi_ddeltdtau42

!LOCAL

    REAL(pr) :: tau, delt, rho
   
    REAL(pr) :: deltm1,deltm1_s, taum1,taum1_s

!Preparation of  variables

    rho        = 1_pr    / v
    delt       = 1_pr    / (rho_cr*v)
    tau        = T_cr    / T
!
!
    deltm1     = delt    - 1_pr
    deltm1_s   = deltm1  * deltm1
    taum1      = tau     - 1_pr
    taum1_s    = taum1   * taum1
!
!
    psi40 = exp(- CC40 * deltm1_s - DD40 * taum1_s)
    psi41 = exp(- CC41 * deltm1_s - DD40 * taum1_s)
    psi42 = exp(- CC42 * deltm1_s - DD40 * taum1_s)
!
!
!-----------------------------------------------------------------------------------------------------------
!Compute derivatives of psi 40-42
!-----------------------------------------------------------------------------------------------------------

    dpsi_ddelt40 = - 2_pr * CC40 * deltm1 * psi40

    dpsi_ddelt41 = - 2_pr * CC41 * deltm1 * psi41

    dpsi_ddelt42 = - 2_pr * CC42 * deltm1 * psi42
!
!
    dpsi_dtau40  = - 2_pr * DD40 * taum1 * psi40

    dpsi_dtau41  = - 2_pr * DD40 * taum1 * psi41

    dpsi_dtau42  = - 2_pr * DD40 * taum1 * psi42
!
!
    ddpsi_dddelt40 = (2_pr * CC40 * deltm1_s - 1_pr) * 2_pr * CC40 * psi40

    ddpsi_dddelt41 = (2_pr * CC41 * deltm1_s - 1_pr) * 2_pr * CC41 * psi41

    ddpsi_dddelt42 = (2_pr * CC42 * deltm1_s - 1_pr) * 2_pr * CC42 * psi42
!
!
    ddpsi_ddtau40 = (2_pr * DD40 * taum1_s - 1_pr) * 2_pr * DD40 * psi40

    ddpsi_ddtau41 = (2_pr * DD40 * taum1_s - 1_pr) * 2_pr * DD40 * psi41

    ddpsi_ddtau42 = (2_pr * DD40 * taum1_s - 1_pr) * 2_pr * DD40 * psi42
!
!
    ddpsi_ddeltdtau40 = 4_pr * CC40 * DD40 * deltm1 * taum1 * psi40

    ddpsi_ddeltdtau41 = 4_pr * CC41 * DD40 * deltm1 * taum1 * psi41

    ddpsi_ddeltdtau42 = 4_pr * CC42 * DD40 * deltm1 * taum1 * psi42
!
!
END SUBROUTINE deriv_expfonc
!---------------------------------------------------------------------------------------------------
! All the formulations  have been taken from the original
! article,the Span-Wagner EoS for CO2.
! The EoS has been published in J. Phys. Chem. Ref. Data, Vol.25,
! pp. 1509-1596, 1996.
!---------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
! SUBROUTINE   helmholtz_deriv
! @brief   Compute derivatives of dimensionless helmotz energy p.1545 Table32:
!           phi_r_dtau,phi_ddelt,phi_r_ddtau,phi_r_dddelt,phi_r_ddeltdtau
! @routine deriv_disfonc.f90, deriv_expfonc.f90
! @authors Yu Fang
! @date    26-10-2016
!----------------------------------------------------------------------------------------------------
SUBROUTINE helmholtz_deriv( T, v, phi_r_ddelt, phi_r_dtau,&
                            phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau )
  
     USE def_constants

     IMPLICIT NONE

!IN/OUT

    REAL(pr) :: v, T
    REAL(pr) :: phi_r_ddelt, phi_r_dtau
    REAL(pr) :: phi_r_dddelt, phi_r_ddtau, phi_r_ddeltdtau


!LOCAL
    REAL(pr) ::  tau,tau2,tau3,tau4,tau5,tau6,tau7,tau8,tau10,tau11,tau13,&
                 tau12,tau14,tau15,tau16,tau20,tau22,tau24,tau26,tau28,tau0_75,tau1_5,  &
                 tau2_5,taum1,taum1_s,tau21,tau23,tau27,tau0_75m1,tau1_5m1,&
                 rho,delt,delt2,delt3,delt4,delt5,delt6,delt7,         &
                 delt8,delt9,delt10,deltm1,deltm1_s,delt_m1
!
    REAL(pr) ::  tau_g2_35,  tau_g2_36, tau_g2_37, tau_g2_38,  tau_g2_39
!
!funciton distance trib
    REAL(pr) ::  trib40, trib41, trib42,&
                 dtrib_ddelt40, dtrib_ddelt41, dtrib_ddelt42,&
                 dtrib_dtau40, dtrib_dtau41, dtrib_dtau42,&
                 ddtrib_dddelt40, ddtrib_dddelt41, ddtrib_dddelt42,&
                 ddtrib_ddtau40,ddtrib_ddtau41, ddtrib_ddtau42,&
                 ddtrib_ddeltdtau40,ddtrib_ddeltdtau41,ddtrib_ddeltdtau42
!
!function exponential psi 
   REAL(pr) ::   psi40, psi41, psi42,&
                 dpsi_ddelt40, dpsi_ddelt41, dpsi_ddelt42,&
                 dpsi_dtau40, dpsi_dtau41, dpsi_dtau42,&
                 ddpsi_dddelt40, ddpsi_dddelt41, ddpsi_dddelt42,&
                 ddpsi_ddtau40, ddpsi_ddtau41, ddpsi_ddtau42,&
                 ddpsi_ddeltdtau40, ddpsi_ddeltdtau41,ddpsi_ddeltdtau42 
!
!
!
    REAL(pr) ::  sum1_phir_ddelt,sum2_phir_ddelt,sum3_phir_ddelt,sum4_phir_ddelt,&
                 sum1_phir_dtau,sum2_phir_dtau,sum3_phir_dtau,sum4_phir_dtau

    REAL(pr) ::  sum1_phir_dddelt,sum2_phir_dddelt,sum3_phir_dddelt,sum4_phir_dddelt,&
                 sum1_phir_ddtau,sum2_phir_ddtau,sum3_phir_ddtau,sum4_phir_ddtau,&
                 sum1_phir_ddeltdtau,sum2_phir_ddeltdtau,sum3_phir_ddeltdtau,sum4_phir_ddeltdtau
!--------------------------------------------------------------------------------------------------------
! Normalization of temperature and density and powers useful to speed up
! calculations
!-------------------------------------------------------------------------------------------------------
    tau     = T_cr / T
    tau2    = tau  * tau
    tau3    = tau2 * tau
    tau4    = tau2 * tau2
    tau5    = tau2 * tau3
    tau6    = tau3 * tau3
    tau7    = tau4 * tau3
    tau8    = tau4 * tau4
    tau10   = tau4 * tau6
    tau11   = tau8 * tau3
    tau12   = tau6 * tau6
    tau13   = tau6 * tau7
    tau14   = tau7 * tau7
    tau15   = tau7 * tau8
    tau16   = tau8 * tau8
    tau20   = tau10* tau10
    tau21   = tau13* tau8 
    tau22   = tau14* tau8
    tau23   = tau11* tau12
    tau24   = tau12* tau12
    tau26   = tau12* tau14
    tau27   = tau13* tau14
    tau28   = tau14* tau14
    tau0_75 = tau**(0.75_pr)
    tau1_5  = tau0_75 * tau0_75
    tau2_5  = tau1_5  * tau
    taum1   = tau  - 1.0_pr
    taum1_s = taum1 * taum1
    tau0_75m1 = tau0_75/tau
    tau1_5m1  = tau1_5/tau
!
!
!    rho      = 1.0_pr  / v
    delt     = 1.0_pr   / (rho_cr *v)
    delt_m1  = 1.0_pr  / delt
    delt2    = delt  * delt
    delt3    = delt2 * delt
    delt4    = delt2 * delt2
    delt5    = delt3 * delt2
    delt6    = delt3 * delt3
    delt7    = delt4 * delt3
    delt8    = delt4 * delt4
    delt9    = delt4 * delt5
    delt10   = delt5 * delt5
    deltm1   = delt  - 1.0_pr
    deltm1_s = deltm1 * deltm1
!
!
    tau_g2_35 = (tau-gam35)*(tau-gam35)
    tau_g2_36 = (tau-gam36)*(tau-gam36)
    tau_g2_37 = (tau-gam37)*(tau-gam37)
    tau_g2_38 = (tau-gam38)*(tau-gam38)
    tau_g2_39 = (tau-gam39)*(tau-gam39) 


    CALL deriv_disfonc ( T,v,trib40, trib41, trib42,&
                         dtrib_ddelt40, dtrib_ddelt41, dtrib_ddelt42,&
                         dtrib_dtau40, dtrib_dtau41, dtrib_dtau42,&
                         ddtrib_dddelt40, ddtrib_dddelt41, ddtrib_dddelt42,&
                         ddtrib_ddtau40,ddtrib_ddtau41, ddtrib_ddtau42,&
                         ddtrib_ddeltdtau40,ddtrib_ddeltdtau41,ddtrib_ddeltdtau42 )

    CALL deriv_expfonc( T, v, psi40, psi41, psi42,&
                        dpsi_ddelt40, dpsi_ddelt41, dpsi_ddelt42,&
                        dpsi_dtau40, dpsi_dtau41, dpsi_dtau42,&
                        ddpsi_dddelt40, ddpsi_dddelt41, ddpsi_dddelt42,&
                        ddpsi_ddtau40, ddpsi_ddtau41, ddpsi_ddtau42,&
                        ddpsi_ddeltdtau40, ddpsi_ddeltdtau41,ddpsi_ddeltdtau42 )

!-----------------------------------------------------------------------------------------------------
!Compute dphi_r/ddelt 
!-------------------------------------------------------------------------------------------------------
!sum1 terms 1-7

    sum1_phir_ddelt = n1 * d1                       +  n2 * d2         * tau0_75      + &
    &                 n3 * d3            * tau      +  n4 * d4         * tau2         + &
    &                 n5 * d5 * delt     * tau0_75  +  n6 * d6 * delt  * tau2         + &
    &                 n7 * d7 * delt2    * tau0_75

!sum2 terms 8-34
   
    sum2_phir_ddelt = n8         * tau1_5 *exp(-delt)  * (d8-delt)  + n9 * delt  * tau1_5 *exp(-delt) * (d9-delt)      +&
    &                 n10* delt3 * tau2_5 *exp(-delt)  * (d10-delt) + n11* delt4         *exp(-delt) * (d11-delt)      +&
    &                 n12* delt4 * tau1_5 *exp(-delt)  * (d12-delt) + n13* delt4 * tau2  *exp(-delt) * (d13-delt)      +&
    &                 n14* delt5          *exp(-delt)  * (d14-delt) + n15* delt5 * tau   *exp(-delt) * (d15-delt)      +&
    &                 n16* delt5 * tau2   *exp(-delt)  * (d16-delt) + n17        * tau3  *exp(-delt2)* (d17-2_pr*delt2)+&
    &                 n18        * tau6   *exp(-delt2) * (d18-2_pr*delt2) + &
    &                 n19* delt3 * tau3   *exp(-delt2) * (d19-2_pr*delt2) + &
    &                 n20* delt3 * tau6   *exp(-delt2) * (d20-2_pr*delt2) + &
    &                 n21* delt3 * tau8   *exp(-delt2) * (d21-2_pr*delt2) + &
    &                 n22* delt6 * tau6   *exp(-delt2) * (d22-2_pr*delt2) + & 
    &                 n23* delt7          *exp(-delt2) * (d23-2_pr*delt2) + &
    &                 n24* delt  * tau7   *exp(-delt3) * (d24-3_pr*delt3) + & 
    &                 n25* delt2 * tau12  *exp(-delt3) * (d25-3_pr*delt3) + &
    &                 n26* delt2 * tau16  *exp(-delt3) * (d26-3_pr*delt3) + &
    &                 n27* delt4 * tau22  *exp(-delt4) * (d27-4_pr*delt4) + &
    &                 n28* delt4 * tau24  *exp(-delt4) * (d28-4_pr*delt4) + &
    &                 n29* delt5 * tau16  *exp(-delt4) * (d29-4_pr*delt4) + &
    &                 n30* delt6 * tau24  *exp(-delt4) * (d30-4_pr*delt4) + &
    &                 n31* delt7 * tau8   *exp(-delt4) * (d31-4_pr*delt4) + &
    &                 n32* delt9 * tau2   *exp(-delt4) * (d32-4_pr*delt4) + &
    &                 n33* delt3 * tau28  *exp(-delt5) * (d33-5_pr*delt5) + &
    &                 n34* delt7 * tau14  *exp(-delt6) * (d34-6_pr*delt6)

!sum3 terms 35-39

    sum3_phir_ddelt =  n35 * delt2 * tau  *exp(-alp35*deltm1_s - bet35*tau_g2_35)  *(d35/delt - 2_pr*alp35*deltm1) +  &
    &                  n36 * delt2        *exp(-alp36*deltm1_s - bet36*tau_g2_36)  *(d36/delt - 2_pr*alp36*deltm1) +  &
    &                  n37 * delt2 * tau  *exp(-alp37*deltm1_s - bet37*tau_g2_37)  *(d37/delt - 2_pr*alp37*deltm1) +  &
    &                  n38 * delt3 * tau3 *exp(-alp38*deltm1_s - bet38*tau_g2_38)  *(d38/delt - 2_pr*alp38*deltm1) +  &
    &                  n39 * delt3 * tau3 *exp(-alp39*deltm1_s - bet39*tau_g2_39)  *(d39/delt - 2_pr*alp39*deltm1)

!sum4 terms 40-42 

    sum4_phir_ddelt = n40 * ( trib40 *(psi40 + delt*dpsi_ddelt40) + dtrib_ddelt40*delt*psi40  ) + &
    &                 n41 * ( trib41 *(psi41 + delt*dpsi_ddelt41) + dtrib_ddelt41*delt*psi41  ) + &
    &                 n42 * ( trib42 *(psi42 + delt*dpsi_ddelt42) + dtrib_ddelt42*delt*psi42  ) 
!
!   
    
!    print*, sum1_phir_ddelt, sum2_phir_ddelt,sum3_phir_ddelt,sum4_phir_ddelt
!    print*, trib40,psi40,dpsi_ddelt40,dtrib_ddelt40
    phi_r_ddelt = sum1_phir_ddelt + sum2_phir_ddelt + sum3_phir_ddelt + sum4_phir_ddelt
!
!
!-----------------------------------------------------------------------------------------------------------------------------
!Compute dphi_r/dtau
!-----------------------------------------------------------------------------------------------------------------------------
!sum1 terms 1-7

    sum1_phir_dtau =                                    n2 * delt * 0.75_pr * tau0_75m1      + &
    &                 n3 * delt                       + n4 * delt * 2.0_pr  * tau            + &
    &                 n5 * delt2* 0.75_pr * tau0_75m1 + n6 * delt2* 2.0_pr  * tau            + &
    &                 n7 * delt3* 0.75_pr * tau0_75m1
!
!
!sum2 terms 8-34
  
    sum2_phir_dtau = 0_pr
    sum2_phir_dtau =   n8 * delt  * 1.5_pr * tau1_5m1 *exp(-delt)  + n9 * delt2 * 1.5_pr * tau1_5m1 *exp(-delt) +&
    &                  n10* delt4 * 2.5_pr * tau1_5   *exp(-delt)                                               +&
    &                  n12* delt5 * 1.5_pr * tau1_5m1 *exp(-delt)  + n13* delt5 * 2.0_pr * tau      *exp(-delt) +&
    &                                                                n15* delt6                     *exp(-delt) +&
    &                  n16* delt6 * 2.0_pr * tau      *exp(-delt)  + n17* delt  * 3.0_pr * tau2     *exp(-delt2)+&
    &                  n18* delt  * 6.0_pr * tau5     *exp(-delt2) + &
    &                  n19* delt4 * 3.0_pr * tau2     *exp(-delt2)+& 
    &                  n20* delt4 * 6.0_pr * tau5     *exp(-delt2) + n21* delt4 * 8.0_pr * tau7     *exp(-delt2)+&
    &                  n22* delt7 * 6.0_pr * tau5     *exp(-delt2)                                              +&
    &                  n24* delt2 * 7.0_pr * tau6     *exp(-delt3) + n25* delt3 * 12.0_pr * tau11    *exp(-delt3)+&
    &                  n26* delt3 * 16.0_pr* tau15    *exp(-delt3) + n27* delt5 * 22.0_pr * tau21    *exp(-delt4)+&
    &                  n28* delt5 * 24.0_pr* tau23    *exp(-delt4) + n29* delt6 * 16.0_pr * tau15    *exp(-delt4)+&
    &                  n30* delt7 * 24.0_pr* tau23    *exp(-delt4) + n31* delt8 * 8.0_pr  * tau7     *exp(-delt4)+&
    &                  n32* delt10* 2.0_pr * tau      *exp(-delt4) + n33* delt4 * 28.0_pr *tau27     *exp(-delt5)+&
    &                  n34* delt8 * 14.0_pr* tau13    *exp(-delt6)
!
!        print*,' tau5  ', tau5  
!sum2 terms 35-39
  
    sum3_phir_dtau =  n35 * delt2 * tau  *exp(-alp35*deltm1_s - bet35*tau_g2_35) * ( 1.0_pr/tau - 2.0_pr * bet35 * (tau-gam35) ) + &
    &                 n36 * delt2        *exp(-alp36*deltm1_s - bet36*tau_g2_36) * (            - 2.0_pr * bet36 * (tau-gam36) ) + &
    &                 n37 * delt2 * tau  *exp(-alp37*deltm1_s - bet37*tau_g2_37) * ( 1.0_pr/tau - 2.0_pr * bet37 * (tau-gam37) ) + &
    &                 n38 * delt3 * tau3 *exp(-alp38*deltm1_s - bet38*tau_g2_38) * ( 3.0_pr/tau - 2.0_pr * bet38 * (tau-gam38) ) + &
    &                 n39 * delt3 * tau3 *exp(-alp39*deltm1_s - bet39*tau_g2_39) * ( 3.0_pr/tau - 2.0_pr * bet39 * (tau-gam39) )
!sum3 terms 40-42

    sum4_phir_dtau = n40 * delt * ( dtrib_dtau40*psi40 + trib40*dpsi_dtau40 ) + &
    &                 n41 * delt * ( dtrib_dtau41*psi41 + trib41*dpsi_dtau41 ) + &
    &                 n42 * delt * ( dtrib_dtau42*psi42 + trib42*dpsi_dtau42 ) 
!
!
    phi_r_dtau = sum1_phir_dtau +  sum2_phir_dtau + sum3_phir_dtau + sum4_phir_dtau
!     phi_r_dtau = sum1_phir_dtau + sum3_phir_dtau + sum4_phir_dtau
!print*,  'sum2 = ' , sum2_phir_dtau 
!
!
!-----------------------------------------------------------------------------------------------------------------------------------
!Compute ddphi_r / dddelt
!-------------------------------------------------------------------------------------------------------------------------------------
!sum1 terms 1-7 
 
    sum1_phir_dddelt =  n5 * d5                     * tau0_75  +  n6 * d6   * tau2  + &
    &                   n7 * d7 * (d7-1_pr) * delt  * tau0_75
!
!sum2 terms 8-34
    sum2_phir_dddelt =n8 * exp(-delt)  * ( tau1_5*delt**(d8-2_pr) * ((d8-delt) *(d8-1_pr-delt)  - delt ) )       + & 
    &                 n9 * exp(-delt)  * ( tau1_5*delt**(d9-2_pr) * ((d9-delt) *(d9-1_pr-delt)  - delt ) )       + &
    &                 n10* exp(-delt)  * ( tau2_5*delt**(d10-2_pr)* ((d10-delt)*(d10-1_pr-delt) - delt ) )       + &
    &                 n11* exp(-delt)  * (        delt**(d11-2_pr)* ((d11-delt)*(d11-1_pr-delt) - delt ) )       + &
    &                 n12* exp(-delt)  * ( tau1_5*delt**(d12-2_pr)* ((d12-delt)*(d12-1_pr-delt) - delt ) )       + &
    &                 n13* exp(-delt)  * ( tau2  *delt**(d13-2_pr)* ((d13-delt)*(d13-1_pr-delt) - delt ) )       + &
    &                 n14* exp(-delt)  * (        delt**(d14-2_pr)* ((d14-delt)*(d14-1_pr-delt) - delt ) )       + &
    &                 n15* exp(-delt)  * ( tau   *delt**(d15-2_pr)* ((d15-delt)*(d15-1_pr-delt) - delt ) )       + &
    &                 n16* exp(-delt)  * ( tau2  *delt**(d16-2_pr)* ((d16-delt)*(d16-1_pr-delt) - delt ) )       + &
                      n17* exp(-delt2) * ( tau3  *delt**(d17-2_pr)* ((d17-2_pr*delt2)*(d17-1_pr-2_pr*delt2) - 4_pr*delt2 )) +&
    &                 n18* exp(-delt2) * ( tau6  *delt**(d18-2_pr)* ((d18-2_pr*delt2)*(d18-1_pr-2_pr*delt2) - 4_pr*delt2 )) +&
    &                 n19* exp(-delt2) * ( tau3  *delt**(d19-2_pr)* ((d10-2_pr*delt2)*(d19-1_pr-2_pr*delt2) - 4_pr*delt2 )) +&
    &                 n20* exp(-delt2) * ( tau6  *delt**(d20-2_pr)* ((d20-2_pr*delt2)*(d20-1_pr-2_pr*delt2) - 4_pr*delt2 )) +&
    &                 n21* exp(-delt2) * ( tau8  *delt**(d21-2_pr)* ((d21-2_pr*delt2)*(d21-1_pr-2_pr*delt2) - 4_pr*delt2 )) +&
    &                 n22* exp(-delt2) * ( tau6  *delt**(d22-2_pr)* ((d22-2_pr*delt2)*(d22-1_pr-2_pr*delt2) - 4_pr*delt2 )) +&
    &                 n23* exp(-delt2) * (        delt**(d23-2_pr)* ((d23-2_pr*delt2)*(d23-1_pr-2_pr*delt2) - 4_pr*delt2 )) +&
    &                 n24* exp(-delt3) * ( tau7  *delt**(d24-2_pr)* ((d24-3_pr*delt3)*(d24-1_pr-3_pr*delt3) - 9_pr*delt3 )) +&
    &                 n25* exp(-delt3) * ( tau12 *delt**(d25-2_pr)* ((d25-3_pr*delt3)*(d25-1_pr-3_pr*delt3) - 9_pr*delt3 )) +&
    &                 n26* exp(-delt3) * ( tau16 *delt**(d26-2_pr)* ((d26-3_pr*delt3)*(d26-1_pr-3_pr*delt3) - 9_pr*delt3 )) +&
    &                 n27* exp(-delt4) * ( tau22 *delt**(d27-2_pr)* ((d27-4_pr*delt4)*(d27-1_pr-4_pr*delt4) - 16_pr*delt4 )) +&
    &                 n28* exp(-delt4) * ( tau24 *delt**(d28-2_pr)* ((d28-4_pr*delt4)*(d28-1_pr-4_pr*delt4) - 16_pr*delt4 )) +&
    &                 n29* exp(-delt4) * ( tau16 *delt**(d29-2_pr)* ((d29-4_pr*delt4)*(d29-1_pr-4_pr*delt4) - 16_pr*delt4 )) +&
    &                 n30* exp(-delt4) * ( tau24 *delt**(d30-2_pr)* ((d30-4_pr*delt4)*(d30-1_pr-4_pr*delt4) - 16_pr*delt4 )) +&
    &                 n31* exp(-delt4) * ( tau8  *delt**(d31-2_pr)* ((d31-4_pr*delt4)*(d31-1_pr-4_pr*delt4) - 16_pr*delt4 )) +&
    &                 n32* exp(-delt4) * ( tau2  *delt**(d32-2_pr)* ((d32-4_pr*delt4)*(d32-1_pr-4_pr*delt4) - 16_pr*delt4 )) +&
    &                 n33* exp(-delt5) * ( tau28 *delt**(d33-2_pr)* ((d33-5_pr*delt5)*(d33-1_pr-5_pr*delt5) - 25_pr*delt5 )) +&
    &                 n34* exp(-delt6) * ( tau14 *delt**(d34-2_pr)* ((d34-6_pr*delt6)*(d34-1_pr-6_pr*delt6) - 36_pr*delt6 ))
!
!sum3 terms 35-39
   
    sum3_phir_dddelt = n35  * tau  *exp(-alp35*deltm1_s - bet35*tau_g2_35)*  &
    &                  ( -2_pr*alp35*delt2 + 4_pr*alp35*alp35*delt2*deltm1_s - 4_pr*d35*alp35*delt*deltm1 + d35*(d35-1_pr) ) + &
    &                  n36         *exp(-alp36*deltm1_s - bet36*tau_g2_36)*  &
    &                  ( -2_pr*alp36*delt2 + 4_pr*alp36*alp36*delt2*deltm1_s - 4_pr*d36*alp36*delt*deltm1 + d36*(d36-1_pr) ) + &
    &                  n37  * tau  *exp(-alp37*deltm1_s - bet37*tau_g2_37)*  &
    &                  ( -2_pr*alp37*delt2 + 4_pr*alp37*alp37*delt2*deltm1_s - 4_pr*d37*alp37*delt*deltm1 + d37*(d37-1_pr) ) + &
    &                  n38  * tau3 *exp(-alp38*deltm1_s - bet38*tau_g2_38)*  &
    &                  ( -2_pr*alp38*delt3 + 4_pr*alp38*alp38*delt3*deltm1_s - 4_pr*d38*alp38*delt2*deltm1+ d38*(d38-1_pr)*delt )+&
    &                  n39  * tau3 *exp(-alp39*deltm1_s - bet39*tau_g2_39)*  &
                       ( -2_pr*alp39*delt3 + 4_pr*alp39*alp39*delt3*deltm1_s - 4_pr*d39*alp39*delt2*deltm1+ d39*(d39-1_pr)*delt )
!
!
!sum4 terms 40-42
   
    sum4_phir_dddelt = n40 * ( trib40*(2_pr*dpsi_ddelt40 + delt*ddpsi_dddelt40) + 2_pr*dtrib_ddelt40*(psi40 + delt*dpsi_ddelt40) + &
    &                           ddtrib_dddelt40*delt*psi40 ) +&
    &                  n41 * ( trib41*(2_pr*dpsi_ddelt41 + delt*ddpsi_dddelt41) + 2_pr*dtrib_ddelt41*(psi41 + delt*dpsi_ddelt41) + &
    &                           ddtrib_dddelt41*delt*psi41 ) +&
    &                  n42 * ( trib42*(2_pr*dpsi_ddelt42 + delt*ddpsi_dddelt42) + 2_pr*dtrib_ddelt42*(psi42 + delt*dpsi_ddelt42) + &
                                ddtrib_dddelt42*delt*psi42 )
!
!
    phi_r_dddelt = sum1_phir_dddelt + sum2_phir_dddelt + sum3_phir_dddelt + sum4_phir_dddelt
!
!
!-------------------------------------------------------------------------------------------------------------------------------------------------------------
!Compute dphi_r / ddtau
!-------------------------------------------------------------------------------------------------------------------------------------------------------------
!sum1 terms 1-7
   
     sum1_phir_ddtau = n2 * delt * 0.75_pr * (0.75_pr-1_pr)*tau**(0.75_pr-2_pr)  + &
    &                  n4 * delt * 2.0_pr                                        + &
    &                  n5 * delt2* 0.75_pr * (0.75_pr-1_pr)*tau**(0.75_pr-2_pr)  + &
    &                  n6 * delt2 * 2.0_pr                                       + &
    &                  n7 * delt3* 0.75_pr * (0.75_pr-1_pr)*tau**(0.75_pr-2_pr)
!
!
!sum2 terms 8-34
   
    sum2_phir_ddtau =  n8 * delt  * 1.5_pr *0.5_pr  * tau**(1.5_pr-2_pr) *exp(-delt)  +& 
    &                  n9 * delt2 * 1.5_pr *0.5_pr  * tau**(1.5_pr-2_pr) *exp(-delt)  +&
    &                  n10* delt4 * 2.5_pr *1.5_pr  * tau1_5m1           *exp(-delt)  +&
    &                  n12* delt5 * 1.5_pr *0.5_pr  * tau**(1.5_pr-2_pr) *exp(-delt)  +& 
    &                  n13* delt5 * 2.0_pr                               *exp(-delt)  +&
    &                  n16* delt6 * 2.0_pr                               *exp(-delt)  +& 
    &                  n17* delt  * 3.0_pr *2_pr    * tau                *exp(-delt2) +&
    &                  n18* delt  * 6.0_pr *5_pr    * tau4               *exp(-delt2) +& 
    &                  n19* delt4 * 3.0_pr *2_pr    * tau                *exp(-delt2 )+&
    &                  n20* delt4 * 6.0_pr *5_pr    * tau4               *exp(-delt2) +& 
    &                  n21* delt4 * 8.0_pr *7_pr    * tau6               *exp(-delt2) +&
    &                  n22* delt7 * 6.0_pr *5_pr    * tau4               *exp(-delt2) +&
    &                  n24* delt2 * 7.0_pr *6_pr    * tau5               *exp(-delt3) +& 
    &                  n25* delt3 * 12.0_pr*11_pr   * tau10              *exp(-delt3) +&
    &                  n26* delt3 * 16.0_pr*15_pr   * tau14              *exp(-delt3) +& 
    &                  n27* delt5 * 22.0_pr*21_pr   * tau20              *exp(-delt4) +&
    &                  n28* delt5 * 24.0_pr*23_pr   * tau22              *exp(-delt4) +& 
    &                  n29* delt6 * 16.0_pr*15_pr   * tau14              *exp(-delt4) +&
    &                  n30* delt7 * 24.0_pr*23_pr   * tau22              *exp(-delt4) +&
    &                  n31* delt8 * 8.0_pr *7_pr    * tau6               *exp(-delt4) +&
    &                  n32* delt10* 2.0_pr                               *exp(-delt4) +& 
    &                  n33* delt4 * 28.0_pr*27_pr   * tau26              *exp(-delt5) +&
    &                  n34* delt8 * 14.0_pr*13_pr   * tau12              *exp(-delt6)
!
!
!sum3 terms 35-39
 
    sum3_phir_ddtau = n35 * delt2 * tau  *exp(-alp35*deltm1_s - bet35*tau_g2_35) * &
    &                        ( (1.0_pr/tau - 2.0_pr * bet35 * (tau-gam35))**(2_pr) - 1_pr/tau2 - 2_pr*bet35 )   +& 
    &                 n36 * delt2        *exp(-alp36*deltm1_s - bet36*tau_g2_36) * &
    &                        ( (           - 2.0_pr * bet36 * (tau-gam36))**(2_pr)             - 2_pr*bet36)    +&
    &                 n37 * delt2 * tau  *exp(-alp37*deltm1_s - bet37*tau_g2_37) * &
    &                        ( (1.0_pr/tau - 2.0_pr * bet37 * (tau-gam37))**(2_pr) - 1_pr/tau2 - 2_pr*bet37  )  +&
    &                 n38 * delt3 * tau3 *exp(-alp38*deltm1_s - bet38*tau_g2_38) * &
    &                        ( (3.0_pr/tau - 2.0_pr * bet38 * (tau-gam38))**(2_pr) - 3_pr/tau2 - 2_pr*bet38   ) +&
    &                 n39 * delt3 * tau3 *exp(-alp39*deltm1_s - bet39*tau_g2_39) * &
    &                        ( (3.0_pr/tau - 2.0_pr * bet39 * (tau-gam39))**(2_pr) - 3_pr/tau2 - 2_pr*bet39  )
    
!    print*, sum1_phir_ddtau,sum2_phir_ddtau,sum3_phir_ddtau,sum4_phir_ddtau
!
!
!sum4 terms 40-42
    sum4_phir_ddtau = n40 * delt * ( ddtrib_ddtau40*psi40 + 2_pr*dtrib_dtau40*dpsi_dtau40 + trib40*ddpsi_ddtau40 ) + &
                      n41 * delt * ( ddtrib_ddtau41*psi41 + 2_pr*dtrib_dtau41*dpsi_dtau41 + trib41*ddpsi_ddtau41 ) + &
                      n42 * delt * ( ddtrib_ddtau42*psi42 + 2_pr*dtrib_dtau42*dpsi_dtau42 + trib42*ddpsi_ddtau42 ) 
!
!
    phi_r_ddtau = sum1_phir_ddtau + sum2_phir_ddtau + sum3_phir_ddtau + sum4_phir_ddtau
!
!
!------------------------------------------------------------------------------------------------------------------------------------------
!Compute ddphi_r / ddeltdtau
!------------------------------------------------------------------------------------------------------------------------------------------
!sum1 terms 1-7

    sum1_phir_ddeltdtau =  n2 * 0.75_pr  * tau0_75m1                                                + &
    &                      n3                                     +  n4 * 2_pr  * tau               + &
    &                      n5 * 2_pr * 0.75_pr * delt * tau0_75m1 +  n6 * 2_pr  *2_pr * delt * tau  + &
    &                      n7 * 3_pr * 0.75_pr * delt2* tau0_75m1

!
!sum2 terms 8-34

    sum2_phir_ddeltdtau = n8        * 1.5_pr * tau1_5m1  *exp(-delt)  * (d8-delt)  +&
    &                     n9 * delt * 1.5_pr * tau1_5m1  *exp(-delt)  * (d9-delt)  +&
    &                     n10* delt3* 2.5_pr * tau1_5    *exp(-delt)  * (d10-delt) +&
    &                     n12* delt4* 1.5_pr * tau1_5m1  *exp(-delt)  * (d12-delt) +&
    &                     n13* delt4* 2.0_pr * tau       *exp(-delt)  * (d13-delt) +&
    &                     n15* delt5                     *exp(-delt)  * (d15-delt) +&
    &                     n16* delt5* 2.0_pr * tau       *exp(-delt)  * (d16-delt) +&
    &                     n17       * 3.0_pr * tau2      *exp(-delt2) * (d17-2_pr*delt2)+&
    &                     n18       * 6.0_pr * tau5      *exp(-delt2) * (d18-2_pr*delt2)+&
    &                     n19* delt3* 3.0_pr * tau2      *exp(-delt2) * (d19-2_pr*delt2)+&
    &                     n20* delt3* 6.0_pr * tau5      *exp(-delt2) * (d20-2_pr*delt2)+&
    &                     n21* delt3* 8.0_pr * tau7      *exp(-delt2) * (d21-2_pr*delt2)+&
    &                     n22* delt6* 6.0_pr * tau5      *exp(-delt2) * (d22-2_pr*delt2)+&
    &                     n24* delt * 7.0_pr * tau6      *exp(-delt3) * (d24-3_pr*delt3)+&
    &                     n25* delt2* 12.0_pr* tau11     *exp(-delt3) * (d25-3_pr*delt3)+&
    &                     n26* delt2* 16.0_pr* tau15     *exp(-delt3) * (d26-3_pr*delt3)+&
    &                     n27* delt4* 22.0_pr* tau21     *exp(-delt4) * (d27-4_pr*delt4)+&
    &                     n28* delt4* 24.0_pr* tau23     *exp(-delt4) * (d28-4_pr*delt4)+&
    &                     n29* delt5* 16.0_pr* tau15     *exp(-delt4) * (d29-4_pr*delt4)+&
    &                     n30* delt6* 24.0_pr* tau23     *exp(-delt4) * (d30-4_pr*delt4)+&
    &                     n31* delt7* 8.0_pr * tau7      *exp(-delt4) * (d31-4_pr*delt4)+&
    &                     n32* delt9* 2.0_pr * tau       *exp(-delt4) * (d32-4_pr*delt4)+&
    &                     n33* delt3* 28.0_pr* tau27     *exp(-delt5) * (d33-5_pr*delt5)+&
    &                     n34* delt7* 14.0_pr* tau13     *exp(-delt6) * (d34-6_pr*delt6)
!
!sum3 terms 35-39

    sum3_phir_ddeltdtau = n35 * delt2 * tau  *exp(-alp35*deltm1_s - bet35*tau_g2_35)  *&
    &                         (d35/delt - 2_pr*alp35*deltm1) * (1_pr/tau - 2_pr*bet35*(tau-gam35)) +  &
    &                     n36 * delt2        *exp(-alp36*deltm1_s - bet36*tau_g2_36) *&
    &                         (d36/delt - 2_pr*alp36*deltm1) * (         - 2_pr*bet36*(tau-gam36)) +  &
    &                     n37 * delt2 * tau  *exp(-alp37*deltm1_s - bet37*tau_g2_37) *&
    &                         (d37/delt - 2_pr*alp37*deltm1) * (1_pr/tau - 2_pr*bet37*(tau-gam37)) +  &
    &                     n38 * delt3 * tau3 *exp(-alp38*deltm1_s - bet38*tau_g2_38) *&
    &                         (d38/delt - 2_pr*alp38*deltm1) * (3_pr/tau - 2_pr*bet38*(tau-gam38)) +  &
    &                     n39 * delt3 * tau3 *exp(-alp39*deltm1_s - bet39*tau_g2_39)*&
                              (d39/delt - 2_pr*alp39*deltm1) * (3_pr/tau - 2_pr*bet39*(tau-gam39))
!
!
!sum4 terms 40-42
    
    sum4_phir_ddeltdtau = n40 * ( trib40*(dpsi_dtau40+delt*ddpsi_ddeltdtau40) + delt*dtrib_ddelt40*dpsi_dtau40 +&
    &                             dtrib_dtau40*(psi40+delt*dpsi_ddelt40)      + ddtrib_ddeltdtau40*delt*psi40 )        +&
    &                     n41 * ( trib41*(dpsi_dtau41+delt*ddpsi_ddeltdtau41) + delt*dtrib_ddelt41*dpsi_dtau41 +&
    &                             dtrib_dtau41*(psi41+delt*dpsi_ddelt41)      + ddtrib_ddeltdtau41*delt*psi41 )        +&
    &                     n42 * ( trib42*(dpsi_dtau42+delt*ddpsi_ddeltdtau42) + delt*dtrib_ddelt42*dpsi_dtau42 +&
    &                             dtrib_dtau42*(psi42+delt*dpsi_ddelt42)      + ddtrib_ddeltdtau42*delt*psi42 )     
    
!
!
    phi_r_ddeltdtau =  sum1_phir_ddeltdtau + sum2_phir_ddeltdtau + sum3_phir_ddeltdtau + sum4_phir_ddeltdtau
!
!
END SUBROUTINE helmholtz_deriv
!---------------------------------------------------------------------------------------------------
! All the formulations  have been taken from the original
! article,the Span-Wagner EoS for CO2.
! The EoS has been published in J. Phys. Chem. Ref. Data, Vol.25,
! pp. 1509-1596, 1996.
!---------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
! SUBROUTINE   helmholtz_dimless
! @brief   Compute dimensionless helmotz energy:  phi_0 (perfect gas part) and  phi_r (residul part)
!                                                 derivative of phi_0
! @authors Marco De Lorenzo, Yu Fang
! @date    25-10-2016
!----------------------------------------------------------------------------------------------------
SUBROUTINE helmholtz_dimless (T,v,phi_0,phi_r,phi0_ddelt,phi0_dtau,&
                              phi0_dddelt,phi0_ddtau)

    USE def_constants
       
    IMPLICIT NONE

!IN/OUT
    REAL(pr) :: v, T
    REAL(pr) :: phi_0,phi_r
    REAL(pr) :: phi0_ddelt
    REAL(pr) :: phi0_dtau,phi0_dddelt,phi0_ddtau                    !,phi_0_ddeltdtau

!Local
    REAL(pr) ::  tau,   tau2,  tau3,  tau4,  tau6,  tau7,    tau8,           &
                tau12,  tau14, tau16, tau22, tau24, tau28, tau0_75, tau1_5,  &
                tau2_5, taum1, taum1_s,                                      &
                rho,    del,   del2,  del3,  del4,  del5,  del6,    del7,    &
                del8,   del10, delm1, delm1_s
!
    REAL(pr) :: phi_r_sum1, phi_r_sum2, phi_r_sum3, phi_r_sum4,              & 
                tau_g2_35,  tau_g2_36, tau_g2_37, tau_g2_38,  tau_g2_39,     &
                braces,     braces_s


!--------------------------------------------------------------------------------------------------------
! Normalization of temperature and density and powers useful to speed up calculations
! di in Table31 is computed in this part 
!-------------------------------------------------------------------------------------------------------
    tau     = T_cr / T
    tau2    = tau  * tau
    tau3    = tau2 * tau
    tau4    = tau2 * tau2
    tau6    = tau3 * tau3
    tau7    = tau4 * tau3
    tau8    = tau4 * tau4
    tau12   = tau6 * tau6
    tau14   = tau7 * tau7
    tau16   = tau8 * tau8
    tau22   = tau14* tau8
    tau24   = tau12* tau12
    tau28   = tau14* tau14
    tau0_75 = tau**0.75_pr
    tau1_5  = tau0_75 * tau0_75
    tau2_5  = tau1_5  * tau
    taum1   = tau  - 1_pr
    taum1_s = taum1 * taum1
!
!
!    rho     = 1_pr  / v
    del     = 1.0_pr / (rho_cr*v)
    del2    = del  * del
    del3    = del2 * del
    del4    = del2 * del2
    del5    = del3 * del2
    del6    = del3 * del3
    del7    = del4 * del3
    del8    = del4 * del4
    del10   = del5 * del5
    delm1   = del  - 1_pr
    delm1_s = delm1 * delm1
!
!-----------------------------------------------------------------------------------------------------
!
!Compute the perfect gas part of helhmoltz energy (p.1543 Eq.6.3)
!
!-----------------------------------------------------------------------------------------------------

    phi_0 = a1_0  +  a2_0 * tau + a3_0 * log(tau)  + log(del)+ &     !!!
    &       a4_0 * log(1_pr - exp(-tau*th4_0))                  +& 
    &       a5_0 * log(1_pr - exp(-tau*th5_0))                  +& 
    &       a6_0 * log(1_pr - exp(-tau*th6_0))                   + &
    &       a7_0 * log(1_pr - exp(-tau*th7_0))                   + &
    &       a8_0 * log(1_pr - exp(-tau*th8_0))

!-----------------------------------------------------------------------------------------------------
!
!Compute the  derivatives of the gas part of helhmoltz energy (p.1541 Table28)
!
!-----------------------------------------------------------------------------------------------------
    phi0_ddelt  = 1_pr/del
!
!
    phi0_dddelt = -1_pr/del2
!
!
!   phi_0_ddeltdtau 
!
     phi0_dtau  =  a2_0 + a3_0 / tau +&
     &             a4_0 * th4_0* ( (1.0_pr - exp(-tau*th4_0))**(-1.0_pr) - 1.0_pr )  + &
     &             a5_0 * th5_0* ( (1.0_pr - exp(-tau*th5_0))**(-1.0_pr) - 1.0_pr )  + &
     &             a6_0 * th6_0* ( (1.0_pr - exp(-tau*th6_0))**(-1.0_pr) - 1.0_pr )  + & 
     &             a7_0 * th7_0* ( (1.0_pr - exp(-tau*th7_0))**(-1.0_pr) - 1.0_pr )  + &
     &             a8_0 * th8_0* ( (1.0_pr - exp(-tau*th8_0))**(-1.0_pr) - 1.0_pr )
!
!
    phi0_ddtau = -a3_0/tau2 - (&
    &            a4_0 * th4_0*th4_0 * exp(-tau*th4_0) *  (1_pr - exp(-tau*th4_0))**(-2_pr)    + &
    &            a5_0 * th5_0*th5_0 * exp(-tau*th5_0) *  (1_pr - exp(-tau*th5_0))**(-2_pr)    + &
    &            a6_0 * th6_0*th6_0 * exp(-tau*th6_0) *  (1_pr - exp(-tau*th6_0))**(-2_pr)    + &
    &            a7_0 * th7_0*th7_0 * exp(-tau*th7_0) *  (1_pr - exp(-tau*th7_0))**(-2_pr)    + &
    &            a8_0 * th8_0*th8_0 * exp(-tau*th8_0) *  (1_pr - exp(-tau*th8_0))**(-2_pr))
!
!
!
!-----------------------------------------------------------------------------------------------------
!
!Compute the residul part of helhmoltz energy (p.1544 Eq.6.5)
!
!-----------------------------------------------------------------------------------------------------
! It is composed by 4 summations, here splitted in 4 different variables
! for easiness.
!
    phi_r_sum1 = n1 * del            +  n2 * del * tau0_75      + &
    &            n3 * del * tau      +  n4 * del * tau2         + &
    &            n5 * del2* tau0_75  +  n6 * del2* tau2         + &
    &            n7 * del3* tau0_75
!
!
    phi_r_sum2 =                                                      &
    & n8 * del  * tau1_5 *exp(-del)  + n9 * del2 * tau1_5 *exp(-del) +&
    & n10* del4 * tau2_5 *exp(-del)  + n11* del5          *exp(-del) +&
    & n12* del5 * tau1_5 *exp(-del)  + n13* del5 * tau2   *exp(-del) +&
    & n14* del6          *exp(-del)  + n15* del6 * tau    *exp(-del) +&
    & n16* del6 * tau2   *exp(-del)  + n17* del  * tau3   *exp(-del2)+&
    & n18* del  * tau6   *exp(-del2) + n19* del4 * tau3   *exp(-del2)+&
    & n20* del4 * tau6   *exp(-del2) + n21* del4 * tau8   *exp(-del2)+&
    & n22* del7 * tau6   *exp(-del2) + n23* del8          *exp(-del2)+&
    & n24* del2 * tau7   *exp(-del3) + n25* del3 * tau12  *exp(-del3)+&
    & n26* del3 * tau16  *exp(-del3) + n27* del5 * tau22  *exp(-del4)+&
    & n28* del5 * tau24  *exp(-del4) + n29* del6 * tau16  *exp(-del4)+&
    & n30* del7 * tau24  *exp(-del4) + n31* del8 * tau8   *exp(-del4)+&
    & n32* del10* tau2   *exp(-del4) + n33* del4 * tau28  *exp(-del5)+&
    & n34* del8 * tau14  *exp(-del6)
!
!
    tau_g2_35 = (tau-gam35)*(tau-gam35)
    tau_g2_36 = (tau-gam36)*(tau-gam36)
    tau_g2_37 = (tau-gam37)*(tau-gam37)
    tau_g2_38 = (tau-gam38)*(tau-gam38)
    tau_g2_39 = (tau-gam39)*(tau-gam39)
!
    phi_r_sum3 =                                                   &
    & n35 * del2 * tau  *exp(-alp35*delm1_s - bet35*tau_g2_35)  +  &
    & n36 * del2        *exp(-alp36*delm1_s - bet36*tau_g2_36)  +  &
    & n37 * del2 * tau  *exp(-alp37*delm1_s - bet37*tau_g2_37)  +  &
    & n38 * del3 * tau3 *exp(-alp38*delm1_s - bet38*tau_g2_38)  +  &
    & n39 * del3 * tau3 *exp(-alp39*delm1_s - bet39*tau_g2_39)
!
!
    braces   = - taum1 + AA40 * delm1_s**(0.5_pr/bet40)
    braces_s = braces * braces
!
!
    phi_r_sum4 =                                           &
    & n40 * del *exp(-CC40*delm1_s - DD40*taum1_s)         &
    &           *   (braces_s + BB40*delm1_s**a40)**b40  + &
    & n41 * del *exp(-CC41*delm1_s - DD40*taum1_s)         &
    &           *   (braces_s + BB41*delm1_s**a41)**b41  + &
    & n42 * del *exp(-CC42*delm1_s - DD40*taum1_s)         &
    &           *   (braces_s + BB42*delm1_s**a42)**b42
!
!
    phi_r =  phi_r_sum1 + phi_r_sum2 + phi_r_sum3 + phi_r_sum4
!
!
END SUBROUTINE helmholtz_dimless
MODULE Transprop
!
!
!     USE def_variables     
     USE def_constants
     USE properties, ONLY: satprop,heat_cap_p,heat_cap_v,entropy,&
&                          inter_energy, dedr_T
!     USE interp_functions
!     USE non_linear_solvers
!      
     IMPLICIT NONE
!
     PRIVATE
     PUBLIC  CO2visco, CO2conduc, cpCO2, cvCO2, entropyCO2,CO2conduc2phase,dedrCO2
!
!
     CONTAINS
!
!===============================================================================
!
SUBROUTINE CO2visco(vis_out, v_in, T_in, x_in, p_in, flag_loca) 
!
!===============================================================================
!
!
! Input: T_in      (the temperature)
!        v_in      (the specific volume v_in) 
!        flag_loca (the location flag) 
! Output: 
!         vis_out (viscosity)
!
!===============================================================================
REAL(pr),INTENT(OUT)  :: vis_out
INTEGER,INTENT(IN)   :: flag_loca
REAL(pr),INTENT(IN)   :: v_in, T_in, x_in,p_in
!
!Local Variables
INTEGER :: i, j,flag
REAL(pr) :: eta0, eta1, delta_etar, delta_etac
REAL(pr) :: b_etas, T_s, sigma, NA, eta_tL, Tr, rhor,rho_tL
REAL(pr) :: delta,qual,press,temp, rho
!REAL(pr) :: duL_dp,  duV_dp,  dvL_dp,  dvV_dp
REAL(pr) :: rhol, rhov,rhorl,rhorv,delta_etarl,delta_etarv
REAL(pr) :: dummy1,dummy2,dummy3, vvsat, vlsat
!
flag = flag_loca
!
!   IF ( (T_in <= 304.99) .AND. (rho>=300.0) .AND. (rho<=700.0) ) THEN
!      temp = 304.99
!   ENDIF
rho  = 1.0/v_in
temp = T_in
!
!
eta0 = 1.0055*sqrt(temp) / ( av_00 + av_01*temp**(1.0/6.0) + av_02*exp(av_03*temp**(1.0/3.0)) + &
&                            (av_04+av_05*temp**(1.0/3.0))/exp(temp**(1.0/3.0)) + av_06*sqrt(temp) )
!
!
T_s    = temp/200.76
sigma  = 3.78421e-10_pr 
NA     = 6.022140857e23_pr
b_etas = bv_00 +&
&        bv_01/(T_s**(tv_01))+&
&        bv_02/(T_s**(tv_02))+&
&        bv_03/(T_s**(tv_03))+&
&        bv_04/(T_s**(tv_04))+&
&        bv_05/(T_s**(tv_05))+&
&        bv_06/(T_s**(tv_06))+&
&        bv_07/(T_s**(tv_07))+&
&        bv_08/(T_s**(tv_08))
!
!
eta1 = eta0 * b_etas * sigma**3.0 * NA / W 
!
!
rho_tL = 1178.56 ! 1178.46
Tr     = T_in / 216.592
IF (flag /= 5) THEN
   rhor   = rho  / rho_tL
   eta_tL = rho_tL**(2.0/3.0) * sqrt(8.3144598*T_tri) / ( W**(1.0/6.0) * NA**(1.0/3.0) )
!print*,'eta_tL', eta_tL
!
!
   delta_etar = eta_tL * ( cv_01*Tr*rhor**(3.0) + (rhor**(2.0)+rhor**(gamm_v)) / (Tr-cv_02) ) * 1e3_pr 
!
!
   delta_etac = 0.0
!
!
   vis_out = (eta0 +  rho*eta1 + delta_etar + delta_etac) * 1e-3_pr
!
!print*, eta0, rho*eta1, delta_etar
!
ELSE 
   CALL satprop(3, p_in, dummy1, vvsat, vlsat, dummy2, dummy3) 
   rhov  = 1.0 /vvsat
   rhol  = 1.0 /vlsat
   temp = T_in
!
   rhorl   = rhol  / rho_tL
   rhorv   = rhov  / rho_tL
!
   eta_tL = rho_tL**(2.0/3.0) * sqrt(8.3144598*T_tri) / ( W**(1.0/6.0) * NA**(1.0/3.0) )
!print*,'eta_tL', eta_tL
!
!
   delta_etarl = eta_tL * ( cv_01*Tr*rhorl**(3.0) + (rhorl**(2.0)+rhorl**(gamm_v)) / (Tr-cv_02) ) * 1e3_pr
   delta_etarv = eta_tL * ( cv_01*Tr*rhorv**(3.0) + (rhorv**(2.0)+rhorv**(gamm_v)) / (Tr-cv_02) ) * 1e3_pr
!
!
   delta_etac = 0.0
!
!
   vis_out = (eta0 +  rhol*eta1 + delta_etarl + delta_etac) * 1e-3_pr * (1.0-x_in) + &
&            (eta0 +  rhov*eta1 + delta_etarv + delta_etac) * 1e-3_pr * x_in
!
!
ENDIF
!######### CHECK #########
! viscosity
  IF ( (vis_out /= vis_out) .OR. (vis_out < 0.0) .OR. (vis_out >1.0)) THEN
     print*, 'viscosity error',vis_out
     print*, 'CO2 TRANSPROP, Tin= ', T_in, 'vin= ',v_in, 'flag',flag
     vis_out = 1e-6!0.0!UNCOMMENT
!     STOP
  ENDIF
END SUBROUTINE CO2visco
!
!
!
!===============================================================================
!
SUBROUTINE CO2conduc(T_in, v_in, conduc_out)
!
!===============================================================================
!
!
! Input: T_in      (the temperature)
!        v_in      (the specific volume v_in) 
!        flag_loca (the location flag) 
!        x_in      (the quality for two-phase) 
! Output: 
!         conduc_out (the thermal conductivity)
!
!===============================================================================
REAL(pr),INTENT(OUT)  :: conduc_out
!INTEGER,INTENT(IN)   :: flag_loca
REAL(pr),INTENT(IN)   :: v_in, T_in!, x_in
!
!Local Variables
INTEGER :: i, j,flag
REAL(pr) :: lamb0, delta_lamb, delta_lambc
REAL(pr) :: b_etas, T_s, sigma, NA, eta_tL, Tr, rhor,rho_tL
REAL(pr) :: delta,qual,press,temp, rho
!REAL(pr) :: duL_dp,  duV_dp,  dvL_dp,  dvV_dp
REAL(pr) :: rhol, rhov,rhorl,rhorv,delta_etarl,delta_etarv

!
!flag = flag_loca
rho  = 1.0/v_in
temp = T_in
!
!
Tr   = temp/T_cr
!
lamb0 = sqrt(Tr) / ( lc_00 + lc_01/Tr + lc_02/Tr**2.0 + lc_03/Tr**3.0) * 1e-3   !W/(m*K)
!
!
rhor = rho/rho_cr
!
delta_lamb = (b1c_01 + b2c_01*Tr) * rhor      + &                !W/(m*K)
&            (b1c_02 + b2c_02*Tr) * rhor**2.0 + &
&            (b1c_03 + b2c_03*Tr) * rhor**3.0 + &
&            (b1c_04 + b2c_04*Tr) * rhor**4.0 + &
&            (b1c_05 + b2c_05*Tr) * rhor**5.0 + &
&            (b1c_06 + b2c_06*Tr) * rhor**6.0
!
!
! delta_lambc has empirical formulation
delta_lambc = ( -17.47 - 44.88*(Tr-1.0) ) / ( 0.8563 - &
&             exp(8.865*(Tr-1.0) + 4.16*(rhor-1.0)**2.0 + 2.302*(Tr-1.0)*(rhor-1.0) - (rhor-1.0)**3.0) -&
&             0.4503*(rhor-1.0) - 7.197*(Tr -1.0)) * 1e-3    ! W/(mK)
!
!
conduc_out = lamb0 + delta_lamb + delta_lambc
!
!
!
END SUBROUTINE CO2conduc
!
!
!
!===============================================================================
!
SUBROUTINE CO2cp(cp_out, v_in, u_in, x_in, flag_loca)
!
!===============================================================================
!
USE def_variables
USE interp_functions
!
REAL(pr), INTENT(OUT) :: cp_out
REAL(pr), INTENT(IN)  :: u_in, v_in,x_in
INTEGER, INTENT(IN)   :: flag_loca
!
! Local Variables
INTEGER :: i, j
REAL(pr) :: x_mesh_test, delta_u, delta_v, v_min_li, v_max_li,v_max_li_log, &
!&           T_down_left, T_down_right, T_up_left, T_up_right, &
!&           p_down_left, p_down_right, p_up_left, p_up_right, &
&           cp_down_left, cp_down_right, cp_up_left, cp_up_right, &
&           DEN, A, B, D, E
REAL(pr) :: delta
!
!
IF (flag_loca == 1) THEN ! ### LL ###
  delta_u = y_mesh_LL(2) - y_mesh_LL(1)
  i = INT((u_in - y_mesh_LL(1))/delta_u) + 1
!
v_min_li = 0_pr
v_max_li = 0_pr
v_max_li_log = 0_pr
!
!
  DO j = 1, ord_spline + 1
     v_min_li = v_min_li + spline_pmax_LL(ord_spline+2-j,i) * u_in**(j-1)
!Evaluate Vmin e Vmax, on the row i(high already identified)
     v_max_li = v_max_li + spline_Lsat_LL(ord_spline+2-j,i) * u_in**(j-1)
!     v_max_li_log = v_max_li_log + spline_Lsat_LL(ord_spline+2-j,i) * u_in**(j-1)
!     v_max_li     = 10_pr ** v_max_li_log
!Approximated through the spline 
  ENDDO
!
!
  x_mesh_test = ((x_mesh_LL(MMM_LL) - x_mesh_LL(1)) / &
& (v_max_li - v_min_li)) * (v_in - v_min_li) + x_mesh_LL(1)
!  
  delta_v = x_mesh_LL(2) - x_mesh_LL(1)
  j = INT((x_mesh_test - x_mesh_LL(1))/delta_v) + 1
!
!
  cp_down_left  = cpcp_LL(i,j)
  cp_down_right = cpcp_LL(i,j+1)
  cp_up_left    = cpcp_LL(i+1,j)
  cp_up_right   = cpcp_LL(i+1,j+1)
!
! Bilinear Interpolation:
!
  DEN = (x_mesh_LL(j+1)- x_mesh_LL(j))*(y_mesh_LL(i)- y_mesh_LL(i+1))
  A   = (x_mesh_LL(j+1)- x_mesh_test) *(y_mesh_LL(i)- u_in)
  B   = (x_mesh_test   - x_mesh_LL(j))*(y_mesh_LL(i)- u_in)
  D   = (x_mesh_LL(j+1)- x_mesh_test) *(u_in - y_mesh_LL(i+1))
  E   = (x_mesh_test   - x_mesh_LL(j))*(u_in - y_mesh_LL(i+1))
!
  cp_out = (A/DEN) * cp_up_left + (B/DEN) * cp_up_right + (D/DEN) * cp_down_left + &
&    (E/DEN) * cp_down_right
!
!
!
ELSEIF (flag_loca == 2) THEN ! ### LH ###
  delta_u = y_mesh_LH(2)     - y_mesh_LH(1)
  i       = INT((u_in - y_mesh_LH(1))/delta_u) + 1
!
  v_min_li     = 0_pr
  v_max_li     = 0_pr
  v_max_li_log = 0_pr
!
  DO j = 1, ord_spline + 1
    v_min_li     = v_min_li     + spline_pmax_LH(ord_spline+2-j,i) * u_in**(j-1)
    v_max_li     = v_max_li     + spline_Lsat_LH(ord_spline+2-j,i) * u_in**(j-1)
!   v_max_li_log = v_max_li_log + spline_Lsat_LH(ord_spline+2-j,i) * u_in**(j-1)
!   v_max_li     = 10_pr ** v_max_li_log
  ENDDO
!
  x_mesh_test = ((x_mesh_LH(MMM_LH) - x_mesh_LH(1)) / (LOG10(v_max_li) - LOG10(v_min_li)))&
& * (LOG10(v_in) - LOG10(v_min_li)) +  x_mesh_LH(1)
!x_mesh_test = ((x_mesh_LH(MMM_LH) - x_mesh_LH(1)) / &
!& (v_max_li - v_min_li)) * (v_in - v_min_li) + x_mesh_LH(1)
!
  delta_v = x_mesh_LH(2)     - x_mesh_LH(1)
  j       = INT((x_mesh_test - x_mesh_LH(1))/delta_v) + 1
!
  cp_down_left  = cpcp_LH(i,j)
  cp_down_right = cpcp_LH(i,j+1)
  cp_up_left    = cpcp_LH(i+1,j)
  cp_up_right   = cpcp_LH(i+1,j+1)
!
! Bilinear Interpolation:
!
  DEN = (x_mesh_LH(j+1)- x_mesh_LH(j))* (y_mesh_LH(i)- y_mesh_LH(i+1))
  A   = (x_mesh_LH(j+1)- x_mesh_test) * (y_mesh_LH(i)- u_in)
  B   = (x_mesh_test   - x_mesh_LH(j))* (y_mesh_LH(i)- u_in)
  D   = (x_mesh_LH(j+1)- x_mesh_test) * (u_in - y_mesh_LH(i+1))
  E   = (x_mesh_test   - x_mesh_LH(j))* (u_in - y_mesh_LH(i+1))
!
  cp_out = (A/DEN) * cp_up_left + (B/DEN) * cp_up_right + (D/DEN) * cp_down_left + &
&    (E/DEN) * cp_down_right
!
!
!
!
ELSEIF (flag_loca == 3) THEN !### R ###
  delta        = (x_mesh_max - x_mesh_min)/(MMM_R-1)
  x_mesh_R     = x_mesh_min + (/(i*delta, i=0,MMM_R-1)/)
     
  CALL Lin_int(cp_out, cp_out, cp_out, u_in, v_in, NNN_R, MMM_R, x_mesh_R, y_mesh_R, &
&         spline_pmin, spline_Vsat, cpcp_R, cpcp_R, cpcp_R)
!
!
!
!
ELSEIF (flag_loca ==4) THEN ! ### HT ###
     delta       = (x_mesh_max - x_mesh_min)/(MMM_HT-1)
     x_mesh_HT   =  x_mesh_min + (/(i*delta, i=0,MMM_HT-1)/)
     CALL Lin_int_Log10(cp_out, cp_out, cp_out, u_in, v_in, NNN_HT, MMM_HT, x_mesh_HT, y_mesh_HT, &
&         spline_right_HT, spline_left_HT, cpcp_HT, cpcp_HT, cpcp_HT)
!
!
!
!
ELSE
  print*, 'two-phase cp'
  STOP
!
!
!
!
ENDIF 
END SUBROUTINE CO2cp
!
!===============================================================================
!
SUBROUTINE cpCO2(cp_out, v_in, vp_out, x_in, T_in, p_in, flag_loca)
!
!===============================================================================
!
!   USE def_variables
!   USE interp_functions

REAL(pr), INTENT(OUT) :: cp_out,vp_out
REAL(pr), INTENT(IN)  :: v_in,x_in, T_in, p_in
INTEGER, INTENT(IN)   :: flag_loca
!
REAL(pr):: heatcp,cpv,cpl
REAL(pr):: vvsat,vlsat
REAL(pr):: dummy1,dummy2,dummy3
REAL(pr)::vl
!
!
IF (flag_loca /= 5) THEN 

   CALL heat_cap_p(T_in,v_in,heatcp)
   cp_out = heatcp

ELSE 
   CALL satprop(3, p_in, dummy1, vvsat, vlsat, dummy2, dummy3)
!   vl   = (v_in - x_in*vp_in) / (1.0-x_in)

   CALL heat_cap_p(T_in,vvsat,cpv)
   CALL heat_cap_p(T_in,vlsat   ,cpl)

   cp_out = x_in*cpv + (1.0-x_in)*cpl
   vp_out  = vvsat

ENDIF

!######### CHECK #########

IF ( (cp_out /= cp_out) .OR. (cp_out < 0.0) .OR. (cp_out >1e6)) THEN
   print*, 'Cp error',cp_out
   print*, 'CO2 TRANSPROP, Tin= ', T_in,'p_in= ',p_in, 'vin= ',v_in, 'flag',flag_loca
   cp_out = 0.0
!     STOP
ENDIF

END SUBROUTINE cpCO2
!
!===============================================================================
!
SUBROUTINE cvCO2(cv_out, v_in, vp_out, x_in, T_in, p_in, flag_loca)
!
!===============================================================================
!
!   USE def_variables
!   USE interp_functions

REAL(pr), INTENT(OUT) :: cv_out,vp_out
REAL(pr), INTENT(IN)  :: v_in,x_in, T_in, p_in
INTEGER, INTENT(IN)   :: flag_loca
!
REAL(pr):: heatcv,cvv,cvl
REAL(pr):: vvsat,vlsat
REAL(pr):: dummy1,dummy2,dummy3
!
REAL(pr)::vl
!
IF (flag_loca /= 5) THEN 

   CALL heat_cap_v(T_in,v_in,heatcv)
   cv_out = heatcv

ELSE 
   CALL satprop(3, p_in, dummy1, vvsat, vlsat, dummy2, dummy3)
!   vl   = (v_in - x_in*vp_in) / (1.0-x_in)

   CALL heat_cap_v(T_in,vvsat,cvv)
   CALL heat_cap_v(T_in,vlsat,cvl)

   cv_out = x_in*cvv + (1.0-x_in)*cvl
   vp_out  = vvsat

ENDIF

!######### CHECK #########

IF ( (cv_out /= cv_out) .OR. (cv_out < 0.0) .OR. (cv_out >1e6)) THEN
   print*, 'Cv error',cv_out
   print*, 'CO2 TRANSPROP, Tin= ', p_in, 'vin= ',v_in, 'flag',flag_loca
   cv_out = 0.0
!     STOP
ENDIF

END SUBROUTINE cvCO2
!
!
!===============================================================================
!
SUBROUTINE entropyCO2(s_out, v_in, vp_out, x_in, T_in, p_in, flag_loca)
!
!===============================================================================
!
!   USE def_variables
!   USE interp_functions

REAL(pr), INTENT(OUT) :: s_out,vp_out
REAL(pr), INTENT(IN)  :: v_in,x_in, T_in, p_in
INTEGER, INTENT(IN)   :: flag_loca
!
REAL(pr):: s,sv,sl
REAL(pr):: vvsat,vlsat
REAL(pr):: dummy1,dummy2,dummy3
!
REAL(pr)::vl
!
IF (flag_loca /= 5) THEN 

   CALL entropy(T_in,v_in,s)
   s_out = s

ELSE 
   CALL satprop(3, p_in, dummy1, vvsat, vlsat, dummy2, dummy3)
!   vl   = (v_in - x_in*vp_in) / (1.0-x_in)

   CALL entropy(T_in,vvsat,sv)
   CALL entropy(T_in,vlsat,sl)

   s_out = x_in*sv + (1.0-x_in)*sl
   vp_out  = vvsat

ENDIF

!######### CHECK #########

IF ( (s_out /= s_out) .OR. (s_out >1e6)) THEN
   print*, 'entropy error',s_out
   print*, 'CO2 TRANSPROP, Tin= ', p_in, 'vin= ',v_in, 'flag',flag_loca
   s_out = 0.0
!     STOP
ENDIF

END SUBROUTINE entropyCO2


!===============================================================================
!
SUBROUTINE CO2conduc2phase(lambda_out, v_in, vp_out, x_in, T_in, p_in, flag_loca)
!
!===============================================================================
!
!   USE def_variables
!   USE interp_functions

REAL(pr), INTENT(OUT) :: lambda_out,vp_out
REAL(pr), INTENT(IN)  :: v_in,x_in, T_in, p_in
INTEGER, INTENT(IN)   :: flag_loca
!
REAL(pr):: lam,lamv,laml
REAL(pr):: vvsat,vlsat
REAL(pr):: dummy1,dummy2,dummy3
!
REAL(pr)::vl
!
IF (flag_loca /= 5) THEN 

   CALL CO2conduc(T_in,v_in,lam)
   lambda_out = lam

ELSE 
   CALL satprop(3, p_in, dummy1, vvsat, vlsat, dummy2, dummy3)
!   vl   = (v_in - x_in*vp_in) / (1.0-x_in)

   CALL CO2conduc(T_in,vvsat,lamv)
   CALL CO2conduc(T_in,vlsat,laml)

   lambda_out = x_in*lamv + (1.0-x_in)*laml
   vp_out  = vvsat

ENDIF

!######### CHECK #########

IF ( (lambda_out /= lambda_out) .OR. (lambda_out >1e6)) THEN
   print*, 'lambda error',lambda_out
   print*, 'CO2 TRANSPROP, Tin= ', p_in, 'vin= ',v_in, 'flag',flag_loca
   lambda_out = 0.0
!     STOP
ENDIF

END SUBROUTINE CO2conduc2phase
!
!
!===============================================================================
!
SUBROUTINE dedrCO2(dedr_out, v_in, vp_out, x_in, T_in, p_in, flag_loca)
!
!===============================================================================
!
!   USE def_variables
!   USE interp_functions

REAL(pr), INTENT(OUT) :: dedr_out,vp_out
REAL(pr), INTENT(IN)  :: v_in,x_in, T_in, p_in
INTEGER, INTENT(IN)   :: flag_loca
!
REAL(pr):: dedr
REAL(pr):: vvsat,vlsat,eev,eel
REAL(pr):: dummy1,dummy2,dummy3
!
REAL(pr)::vl
!
IF (flag_loca /= 5) THEN 

   CALL dedr_T(T_in,v_in,dedr)
   dedr_out = dedr

ELSE 
   CALL satprop(3, p_in, dummy1, vvsat, vlsat, dummy2, dummy3)
   CALl inter_energy(T_in,vvsat,eev)
   CALl inter_energy(T_in,vlsat,eel)
!   vl   = (v_in - x_in*vp_in) / (1.0-x_in)


   dedr_out = -v_in*v_in*(eev-eel)/(vvsat-vlsat)
   vp_out  = vvsat

ENDIF

!######### CHECK #########

IF (dedr_out /= dedr_out) THEN
   print*, 'dedr error',dedr_out
   print*, 'CO2 TRANSPROP, Tin= ', p_in, 'vin= ',v_in, 'flag',flag_loca
   dedr_out = 0.0
!     STOP
ENDIF

END SUBROUTINE dedrCO2
!
!
!
END MODULE Transprop
MODULE solver_eos
!
!
USE def_constants, ONLY: pr
USE properties
!USE peng_robinson
USE interp_table
!USE var_const, ONLY: guessP, guessp_BC, i_bc
!
IMPLICIT NONE
PRIVATE F_Brent
PUBLIC eos_1d,BrentRoots2

CONTAINS


!===============================================================================
          SUBROUTINE eos_1d(MODE, out_1, out_2, resnorm, Niter,&
     &                             exitflag, GGG, X0, in_1, out3)
!===============================================================================
!         1D        inverse the internal energy to find the temperature
!------------------------------------------------------------------------------
!
!  Input :
!  -------
!     MODE        =  2 Peng-robinson, 4 span-wagner, 5 (P,T)--> v and e
!     GGG         =  e
!     in_1        =  v
!     X0          =  initial guess of T
!
!
!  Output :
!  -------
!
!     out_1       =  final T
!     out_2       =  idem
!     out3       =  idem
!
!-------------------------------------------------------------------
!                                         M. De Lorenzo      03/2016
!-------------------------------------------------------------------
!
!
      IMPLICIT NONE
!
      INTEGER             ::  MAX_ITER
      INTEGER, INTENT(IN) ::  MODE
      INTEGER, INTENT(OUT) :: exitflag, Niter
      REAL(8), INTENT(IN)   :: GGG, X0, in_1
      REAL(8), INTENT(OUT)  :: out_1, out_2, resnorm, out3
      REAL(8)  ::  TOL_X, TOL_FUN, ALPHA, MIN_LAMBDA, MAX_LAMBDA, Jstar,&
     &  lambda, slope, fffold, lambda_min, fff, fff2, A_l, aa, bb, Dx_J,&
     &  discriminant, lambda2, lambda_OLD, XXX, F, delta, XXX_forw, J0,&
     &  XXX_back, F_forw, F_back, dF, TYPX, dx_star, dx, XXX_old, g, J
      REAL(8), DIMENSION (2,2)  ::  B_l
      REAL(8), DIMENSION (2,1)  ::  C_l, aabb
!
!
      XXX = X0                        ! Initial value
!
!   Options
!
      TOL_X      = 1d-20            ! relative max step tolerance
      TOL_FUN    = 1d-12            ! function tolerance
      MAX_ITER   = 500              ! max number of iterations
      ALPHA      = 1d-4             ! criteria for decrease
      MIN_LAMBDA = 1d-1             ! min lambda
      MAX_LAMBDA = 5d-1
      TYPX       = abs(XXX)           ! x scaling value, remove zeros
!
! ---- Function F definition
!      F       = GGG_input - GGG
!
      call F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out3)
!
!
! --------- Jacobian estimation-----------------
!
      Dx_J       = 1d-6         ! finite difference delta
      delta      = Dx_J
      XXX_forw   = XXX + delta
      XXX_back   = XXX - delta
      call F_New_Rap1D(MODE, F_forw, out_2, XXX_forw, GGG, in_1, out3)
      call F_New_Rap1D(MODE, F_back, out_2, XXX_back, GGG, in_1, out3)
      dF       = F_forw - F_back    ! delta F
      J        = dF/Dx_J/2d0        ! derivatives dF/d_n
      J0       = 1d0 / TYPX         ! Jacobian scaling factor
      Jstar    = J/J0;              ! scale Jacobian
      resnorm  = abs(F)             ! Norm of residues
      exitflag = 1
!
!
!--- SOLVER -------------------
!
      Niter  = 0
      lambda = 1d0                ! backtracking
      lambda_OLD = lambda
!
!
!
1       DO WHILE ( ((resnorm>TOL_FUN) .OR. (lambda<1d0)) .AND. &
     &             (exitflag>=0) .AND. (Niter<=MAX_ITER))
             Niter = Niter + 1
!
!--------- Newton-Raphson solver
!
             IF (lambda .eq. 1.0d0) THEN
               dx_star = -F/Jstar        ! calculate Newton step
               dx      = dx_star*TYPX
               g       = F*Jstar
               slope   = g*dx_star
               fffold  = F*F
               XXX_old = XXX
               lambda_min = TOL_X/(ABS(dx)/ABS(XXX_old))
            ENDIF
!
!--------- Check about proximity of XXX and XXX_OLD
!
             IF (lambda < lambda_min) THEN
                exitflag = 2;
                !print*,'XXX is too close to XXX_OLD'
                !EXIT ! OUT NewRap
             ENDIF
!
!--------- Eventually, backtracking of New-Rap step
!
             XXX = XXX_old + dx*lambda
             call F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out3)
!
!--------- Jacobian estimation
!
             XXX_forw   = XXX + delta
             XXX_back   = XXX - delta
             call F_New_Rap1D(MODE, F_forw, out_2, XXX_forw, GGG, in_1,&
     & out3)
             call F_New_Rap1D(MODE, F_back, out_2, XXX_back, GGG, in_1,&
     & out3)
             dF     = F_forw - F_back    ! delta F
             J      = dF/Dx_J/2d0        ! derivatives dF/d_n
             Jstar  = J/J0               ! scale Jacobian
             fff    = F*F                ! f to be minimized
!
!--------- Optimization technique (minimizing fff = SUM(F*F) )
!
             IF (fff > fffold + ALPHA*lambda*slope) THEN
                 IF (lambda .eq. 1d0) THEN
                     lambda = -slope/2d0/(fff-fffold-slope) ! calculate lambda
                 ELSE
                     A_l      =  1d0/(lambda_OLD - lambda2)
                     B_l(1,1) =  1d0/lambda_OLD/lambda_OLD
                     B_l(1,2) = -1d0/lambda2/lambda2
                     B_l(2,1) = -lambda2/lambda_OLD/lambda_OLD
                     B_l(2,2) =  lambda_OLD/lambda2/lambda2
                     C_l(1,1) =  fff-fffold-lambda_OLD*slope
                     C_l(2,1) =  fff2-fffold-lambda2*slope
                     !
                     aabb = A_l* MATMUL(B_l,C_l)
                     aa   = aabb(1,1)
                     bb   = aabb(2,1)
                     IF (aa .EQ. 0.0d0) THEN
                         lambda = -slope/2d0/bb;
                     ELSE
                         discriminant = bb**2d0 - 3d0*aa*slope;
                         IF (discriminant < 0d0) THEN
                             lambda = MAX_LAMBDA*lambda_OLD;
                         ELSEIF (bb <= 0d0) THEN
                             lambda = (-bb + sqrt(discriminant))/3d0/aa
                         ELSE
                             lambda = -slope/(bb + sqrt(discriminant))
                         ENDIF
                     ENDIF
                 lambda = min(lambda,MAX_LAMBDA*lambda_OLD)     ! minimum step length
                 ENDIF
             ELSE
                 lambda = 1d0; ! fraction of Newton step
             ENDIF
             IF (lambda < 1d0) THEN
                 lambda2 = lambda_OLD;
                 fff2    = fff;       ! save 2nd most previous value
                 lambda  = max(lambda,MIN_LAMBDA*lambda_OLD) ! minimum step length
                 GO TO 1
             ENDIF
!
             resnorm = abs(F)
!
      END DO
!
      out_1 = XXX
!

      END SUBROUTINE eos_1d
!
!
!===============================================================================
      SUBROUTINE F_New_Rap1D(MODE, F, out_2, XXX, GGG, in_1, out_3)
!===============================================================================
          IMPLICIT NONE
          INTEGER, INTENT(IN)  :: MODE
          REAL(8), INTENT(IN)  :: in_1, XXX, GGG
          REAL(8), INTENT(OUT) :: F, out_2,out_3
!
!LOCAL
          INTEGER :: i,j
          REAL(8) :: temp, e, v,sound,a_out,res,p_guess
          REAL(8) :: delta_p,press,e_l,e_v,V_v,V_l,qual
          
         

! (v,e) --> T: v=in_1, e=GGG, T=XXX
!          v = in_1
!          temp = XXX
         
          IF (MODE .EQ. 4) THEN
                v = in_1
                temp = XXX
!                       
                CALL inter_energy(temp, v, e)
                F = (e - GGG) * 1d-3
                out_2 = 0.0d0
                out_3 = 0.0d0
!               
          ELSEIF (MODE .EQ. 2) THEN
!               
                v = in_1
                temp = XXX              
 
!                CALL interenergy_pr(temp, v, e)
                F = (e - GGG) * 1d-3
                out_2 = 0.0d0
                out_3 = 0.0d0
!
          ELSEIF (MODE .EQ. 5) THEN
! (T,p) --> rho,e, temp=in_1,
                temp = in_1     
                v = XXX
                CALL pressure(temp,v,press)
                F = (press - GGG) * 10d-6 
               
                CALL inter_energy(temp,v,e)  
                out_2 = e
          ELSEIF (MODE .EQ. 3) THEN
! (v,p) --> e  for outletBC using LOOKUP-table
                v = in_1
                e = XXX
!                       
                CALL CO2BLLT_EQUI(press,temp,sound,&
      &              qual, a_out, res, e,v,i)
                F = (press - GGG) * 1d-6
!                guessp_BC(i_bc) = press
!
                out_2 = 0.0d0
                out_3 = 0.0d0                
!
          ELSEIF (MODE .EQ. 6) THEN
!(e,p)--> v  for outlet BC
                e = in_1
                v = XXX
!                       
!                guessp_BC(i_bc) = (guessp_BC(i_bc)*2.0+guessP(100,i_bc))/3.0
!                print*,'guessp_BC', guessp_BC(i_bc)
!                CALL CO2BLLT_EQUI(press,temp,sound,&
!      &              qual, a_out, res, e,v,guessp_BC(i_bc))
                F = (press - GGG) * 1d-6
!                print*, 'press_outlet',press
!                guessp_BC(i_bc) = press
!
                out_2 = 0.0d0
                out_3 = 0.0d0
          ELSE

                print*,'MODE of EOS unknown'
                STOP
          ENDIF          
!
      END SUBROUTINE F_New_Rap1D
!!
!!
!=======================================================================================
!
SUBROUTINE BrentRoots2(MODE, out_1, out_2, residue, Niter, GGG, lower, upper, in_1, in_2)
!
!=======================================================================================
!
      IMPLICIT NONE
      INTEGER, INTENT(IN)  :: MODE
      INTEGER, INTENT(OUT) :: Niter
      REAL(8), INTENT(IN)  :: lower, upper, GGG, in_1, in_2
      REAL(8), INTENT(OUT) :: out_1, out_2, residue

      INTEGER              :: done
      REAL(8), PARAMETER   :: FPP      = 1d-16 ! floating-point precision
      REAL(8), PARAMETER   :: MAX_ITER = 2d2   ! maximum allowed number of iterations
      REAL(8), PARAMETER   :: nearzero = 1d-16
      REAL(8) :: TOL, AA, BB, CC, DD, EE, FA, FB, FC, xm, PP, SS, QQ, RR,&
&                Tol1, Root, Minimum

      TOL    = 1d-12
      done   = 0
      Niter  = 0
!
      AA = lower
      BB = upper
      CALL F_Brent(MODE, FA, out_2, AA, GGG, in_1, in_2)
      IF (abs(FA) .LT. TOL) THEN
       out_1 = AA
       RETURN
      ENDIF
!
      CALL F_Brent(MODE, FB, out_2, BB, GGG, in_1, in_2)
      IF (abs(FB) .LT. TOL) THEN
       out_1 = BB
       RETURN
      ENDIF
!
! Check if root is bracketed
      IF (((FA .GT. 0d0) .AND. (FB .GT. 0d0)) .OR. ((FA .LT. 0d0) .AND.&
     & (FB .LT. 0d0))) THEN
       print*, 'ERROR: Root is not bracketed in MODE', MODE
       STOP
      ELSE
       FC = FB
       DO WHILE ((done .EQ. 0) .AND. (Niter .LT. MAX_ITER))
                Niter =  Niter + 1
!
                 IF (((FC .GT. 0d0) .AND. (FB .GT. 0d0)) .OR.&
     &                        ((FC .LT. 0d0) .AND. (FB .LT. 0d0))) THEN
                 ! rename AA, BB, CC and adjust bounding interval DD
                    CC = AA
                    FC = FA
                    DD = BB - AA
                    EE = DD
                 ENDIF
                 IF (abs(FC) .LT. abs(FB)) THEN
                    AA = BB
                    BB = CC
                    CC = AA
                    FA = FB
                    FB = FC
                    FC = FA
                 ENDIF
                 Tol1 = 2d0 * FPP * abs(BB) + 0.5d0 * TOL  ! convergence check
                 xm   = 0.5d0 * (CC - BB)
                 IF((abs(xm) .LE.Tol1) .OR. (abs(FA) .LT.nearzero)) THEN
                 ! a root has been found
                     Root        = BB
                     done        = 1
                     CALL F_Brent(MODE, residue, out_2,BB,GGG,in_1,in_2)
                 ELSE
                     IF ((abs(EE) .GE. Tol1) .AND.&
     &                                 (abs(FA) .GT. abs(FB))) THEN
                         SS = FB / FA  ! attempt inverse quadratic function
                         IF (abs(AA - CC) .LT. nearzero) THEN
                             PP = 2d0 * xm * SS
                             QQ = 1d0 - SS
                         ELSE
                             QQ = FA / FC
                             RR = FB / FC
                             PP = SS * (2d0 * xm * QQ * (QQ - RR) -&
     &                                           (BB- AA) * (RR - 1d0))
                             QQ = (QQ - 1d0) * (RR - 1d0) * (SS - 1d0)
                         ENDIF
                         IF (PP .GT. nearzero) THEN
                             QQ = -QQ
                         ENDIF
                         PP = abs(PP)
                         ! Evaluation of the minimum
                         IF ((3d0 * xm * QQ - abs(Tol1 * QQ)) .LT.&
     &                                             (abs(EE * QQ))) THEN
                            Minimum = 3d0 * xm * QQ - abs(Tol1 * QQ)
                         ELSE
                            Minimum = abs(EE * QQ)
                         ENDIF
!
                         IF ((2d0 * PP) .LT. Minimum) THEN
                         ! accept interpolation
                             EE = DD
                             DD = PP / QQ
                         ELSE
                         ! interpolation failed, use bisection
                             DD = xm
                             EE = DD
                         ENDIF
                     ELSE
                     ! bounds decreasing too slowly, use bisection
                         DD = xm
                         EE = DD
                     ENDIF
                     AA = BB  ! move last best guess to AA
                     FA = FB
                     IF (abs(DD) .GT. Tol1) THEN
                     ! evaluate new trial root
                         BB = BB + DD
                     ELSE
                         IF (xm .GT. 0d0) THEN
                             BB = BB + abs(Tol1)
                         ELSE
                             BB = BB - abs(Tol1)
                         ENDIF
                     ENDIF
                     CALL F_Brent(MODE, FB, out_2, BB, GGG, in_1, in_2)
                     IF (Niter .GT. MAX_ITER) THEN
                        print*, 'Max N iteration exceeded in Brent'
                        STOP
                     ENDIF
                 ENDIF
       END DO
      ENDIF
!
      out_1 = Root
!
END SUBROUTINE BrentRoots2
!
!
!===============================================================================
      SUBROUTINE F_Brent(MODE, F, out_2, XXX, GGG, in_1, in_2)
!===============================================================================
          IMPLICIT NONE
          INTEGER, INTENT(IN)  :: MODE
          REAL(8), INTENT(IN)  :: XXX, GGG, in_1, in_2
          REAL(8), INTENT(OUT) :: F, out_2
          REAL(8)              :: temp, v_v, v_l, e_v, e_l,e,press,v,qual
          REAL(8)              :: a_out,sound,res
          INTEGER              :: flag


        IF (MODE .EQ. 1) THEN
!
! In two-phase region, (e,v) --> (psat,x,Tsat)        
           press = XXX
           v = in_1
           e = GGG
           CALL satprop(5, press, temp, v_v, v_l, e_v, e_l)

!        print*, 'iter process',v,v_l, v_v
           out_2 = temp
           qual = (v - v_l)/(v_v-v_l)
           F = (e - qual*e_v - (1_pr - qual)*e_l) * 1e-3_pr
!
!
        ELSEIF (MODE .EQ. 2) THEN
! (v,p) --> e  for outletBC using LOOKUP-table
           e = XXX
           v = in_1
!                       
           CALL CO2BLLT_EQUI(press,temp,sound,&
&                            qual, a_out, res,e,v,flag)
!           print*, 'pressure ', press
           F = (GGG - press) * 1d-6
           out_2 = 0.0d0



        ELSE
             STOP 'MODE of BrentRoots unknown'
        ENDIF
!
     END SUBROUTINE F_Brent
!
END MODULE solver_eos

