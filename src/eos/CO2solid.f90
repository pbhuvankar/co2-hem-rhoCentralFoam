!=============Modules used for CO2-dry-ice Equations of state=====================================
! Author: Pramod Bhuvankar 2024
! Lawrence Berkeley National Laboratory, CA 94709
!=================================================================================================  
module pEOS
  implicit none
  save
  real(8), dimension(:,:), allocatable :: mg, kg, pg, tg, cg
  real(8), dimension(:,:), allocatable :: ms, ksl, ps, ts, cs, xs
  real(8), dimension(:), allocatable :: etb, etp, vg, ug
  real(8), dimension(200) :: vex, eex
  real(8) :: dvg, dug, usol, ugas, uliq, vsol, vliq, vgas
  real(8) :: csol, cliq, cgas, ksol, kliq, kgas, mliq, mgas, msol
  integer :: Nv, Nu, Nd
  real(8), dimension(3,3) :: AA
  real(8), dimension(200,200):: einv,rinv
  real(8), dimension(200):: pinv,Tinv
  real(8), dimension(100,100) :: Csg
  real(8) :: Tlower, Ttrip, delTr, delxr
  contains 
!===========================================================================    
subroutine init_pEOS
  implicit none
  integer :: i

  Nv = 914
  Nu = 900
  Nd = 500
  allocate( vg(1:Nv), ug(1:Nu), mg(1:Nv,1:Nu), kg(1:Nv,1:Nu), pg(1:Nv,1:Nu), &
           etb(1:Nv), etp(1:Nv), tg(1:Nv,1:Nu), cg(1:Nv,1:Nu), ts(1:Nd,1:Nd), ps(1:Nd,1:Nd), &
           ms(1:Nd,1:Nd), ksl(1:Nd,1:Nd), xs(1:Nd,1:Nd), cs(1:Nd,1:Nd))

  vex(1:200) = 0.0
  eex(1:200) = 0.0
!-----Reading Pure Gas-Phase (...& some dry ice) Lookup table------------
  open(unit=961,file='Integrated.dat',action='read')
   do i=1,Nu
   read(961,*)tg(:,i)
   read(961,*)pg(:,i)
   read(961,*)mg(:,i)
   read(961,*)kg(:,i)
   read(961,*)cg(:,i)
  enddo
  do i=1,100
   read(961,*)ts(1:100,i)
   read(961,*)ps(1:100,i)
   read(961,*)ms(1:100,i)
   read(961,*)ksl(1:100,i)
   read(961,*)xs(1:100,i)
   read(961,*)cs(1:100,i)
  enddo
  do i=1,3
   read(961,*)AA(:,i)
  enddo  
  do i=1,200
   read(961,*)vex(i),eex(i)
  enddo
  do i=1,Nv
    read(961,*)vg(i)
    read(961,*)etb(i)
    read(961,*)etp(i)
  enddo
  do i=1,Nu
    read(961,*)ug(i)
  enddo
  close(961)
!--------------Reading dry-ice lookup table------------------------------
  open(unit=909,file='DryIce.dat',action='read')
  do i=1,Nd
   read(909,*)ts(:,i)
   read(909,*)ps(:,i)!(:,i)
   read(909,*)ms(:,i)!(:,i)
   read(909,*)ksl(:,i)!(:,i)   
   read(909,*)xs(:,i)!(:,i)
   read(909,*)cs(:,i)!(:,i)
  enddo
  do i=1,3
   read(909,*)AA(i,:)
  enddo
  close(909)
!------------------------------------------------------------------------
  open(unit=222,file='out_state.dat')
  read(222,*)eex
  read(222,*)vex
  close(222)
  
  !eex = (eex - 506.78d0)*(1000d0)
  dvg = vg(11)-vg(10); dug = ug(11)-ug(10)
!----------TRIPLE POINT PROPERTIES---------------------------------------
  usol = -119.53e3
  uliq = 79.599e3
  ugas = 392.78e3
  
  vliq = 0.00084856
  vgas = 0.072672
  vsol = 6.613e-4
  
  usol = usol - 506.78e3; uliq = uliq - 506.78e3; ugas = ugas - 506.78e3;
  !csol = 975.85
  cliq = 975.85d0
  cgas = 222.78d0
  csol = 1600d0!cliq

  kliq = 0.18063d0
  kgas = 0.011014d0
  ksol = kliq

  mliq = 0.00025670
  mgas = 1.0951e-5
  msol = mliq
!-----------------------------------------------------------------------
!---Reading for inverse EoS ([e,rho]=f(p,T))----------------------------
  open(unit=348,file='pT_E_rho.dat')
  do i=1,200
    read(348,*)pinv(i)
    read(348,*)Tinv(i)
    read(348,*)einv(i,:)
    read(348,*)rinv(i,:)
  enddo   
  close(348)
!-----------------------------------------------------------------------
  Csg = 0.0
  open(unit=499,file='Sg_speeds.dat')
  read(499,*)Csg
  close(499) 
  Tlower = 183.15d0
  Ttrip = 216.45d0
  delTr=(Ttrip-Tlower)/99d0
  delxr=1d0/99d0
!-----------------------------------------------------------------------   
end subroutine init_pEOS
!===========================================================================
subroutine bilin(p1,p2,p3,p4,x1,x2,y1,y2,x0,y0,res)
  implicit none
  real(8):: p1,p2,p3,p4,x1,x2,y1,y2,x0,y0,res
  real(8):: del11,del22
  del11=(x0-x1)/(x2-x1)
  del22=(y0-y1)/(y2-y1)
  
  res=(p1*(1d0-del11)*(1d0-del22))+(p2*del11*(1d0-del22))+&
      (p3*del11*del22)+(p4*(1d0-del11)*del22)
end subroutine bilin
!===========================================================================
subroutine cgas_ice(Tin, xin, c_sg)!Units: Tin (kelvin); xin (-)
  implicit none
  real(8), intent(in) :: Tin, xin
  real(8), intent(out):: c_sg
  integer :: i,j
  real(8)::Tbase, xbase

  i = floor((Tin-Tlower)/delTr)+1
  j = floor((xin)/delxr)+1
  Tbase = Tlower+(dfloat(i-1)*delTr)
  xbase = (dfloat(j-1)*delxr)

  call bilin(Csg(i,j),Csg(i+1,j),Csg(i+1,j+1),Csg(i,j+1),&
    Tbase, Tbase+delTr, xbase, xbase+delxr, &
    Tin, xin, c_sg)
 ! write(*,*)'cgas:',c_sg

end subroutine cgas_ice
!===========================================================================
subroutine pFlag(uin0, vin, flg, crd)
  implicit none
  real(8), intent(in) :: uin0, vin
  real(8), intent(out) :: crd(2)
  integer, intent(out) :: flg  
  real(8) :: uin, ut1, ub1, vi, uj, u0, v0
  integer :: indx, indy
  
  uin = uin0/1000d0
  flg = 0
  crd(1:2) = 0.0d0
  !write(*,*)'AAA',vg(1)
  if(vin>vg(1))then
    !write(*,*)'BBB'
    vi = (vin-vg(1))/dvg
    uj = (uin-ug(1))/dug
    indx = floor(vi); indy = floor(uj)
    ub1 = etb(indx) + ((vi - dfloat(indx))*(etb(indx+1)-etb(indx)))
    ut1 = etp(indx) + ((vi - dfloat(indx))*(etp(indx+1)-etp(indx)))
    !write(*,*)'v,u,vi,uj,dv,du',vin,uin,vi,uj,dvg,dug
    if((uin>=ub1).and.(uin<=ut1))then
      flg = 1
      crd(1) = vi
      crd(2) = uj
    endif
  endif    
end subroutine pFlag
!===========================================================================  
subroutine pFlag2(uin0, vin, flg, crd)
  implicit none
  real(8), intent(in) :: uin0, vin
  real(8), intent(out) :: crd(2)
  integer, intent(out) :: flg  
  real(8) :: uin, ut1, ub1, vi, uj, u0, v0
  integer :: indx, indy
  
  uin = uin0/1000d0
  flg = 0
  crd(1:2) = 0.0d0
  !write(*,*)'AAA',vg(1)
  if((vin>vg(1)).and.(uin>etb(1)))then
    !write(*,*)'BBB'
    vi = (vin-vg(1))/dvg
    uj = (uin-ug(1))/dug
    indx = floor(vi); indy = floor(uj)
    ub1 = etb(indx) + ((vi - dfloat(indx))*(etb(indx+1)-etb(indx)))
    ut1 = etp(indx) + ((vi - dfloat(indx))*(etp(indx+1)-etp(indx)))
    flg = 1
    crd(1) = vi
    crd(2) = uj
  else if((vin>((uin+124.23d0)/7114.4d0)).and.(uin<=etb(1)))then
    flg = 2
  endif    
end subroutine pFlag2
!===========================================================================  
subroutine pFlag3(uin0, vin, flg, crd)
  implicit none
  real(8), intent(in) :: uin0, vin
  real(8), intent(out) :: crd(2)
  integer, intent(out) :: flg  
  real(8) :: uin, ut1, ub1, vi, uj, u0, v0
  integer :: indx, indy
  
  uin = uin0/1000d0
  flg = 0
  crd(1:2) = 0.0d0  
  if((vin>vg(1)).and.(uin>etb(1)))then
    vi = ((vin-vg(1))/dvg) + 1d0
    uj = ((uin-ug(1))/dug) + 1d0
    indx = floor(vi); indy = floor(uj)
    ub1 = etb(indx) + ((vi - dfloat(indx))*(etb(indx+1)-etb(indx)))
    ut1 = etp(indx) + ((vi - dfloat(indx))*(etp(indx+1)-etp(indx)))
    flg = 1
    crd(1) = vi
    crd(2) = uj
  else if((vin>((uin+124.23d0)/7114.4d0)).and.(uin<=etb(1)))then
    flg = 2
  endif    
end subroutine pFlag3
!===========================================================================  
subroutine trip(uin, vin, flg, xy)
  implicit none
  real(8), intent(in) :: uin, vin
  real(8), intent(out) :: xy(2)
  integer, intent(out) :: flg 
  real(8) :: uins, vins, uls, vls, ugs, vgs, dxy

  uins = uin-usol; vins = vin-vsol
  uls = uliq-usol; vls = vliq-vsol
  ugs = ugas-usol; vgs = vgas-vsol

  xy(1) = ((uins*vls)-(vins*uls))/((ugs*vls)-(vgs*uls))
  xy(2) = ((uins*vgs)-(vins*ugs))/((uls*vgs)-(vls*ugs))
  
  flg = 0
  dxy = 1d0 - xy(1) - xy(2)
  if((xy(1)>0d0).and.(xy(2)>0d0).and.(dxy>-0.0001d0)) flg = 1
!  if((xy(1)>=0d0).and.(xy(1)<=1d0))then
!    if((xy(2)>=0d0).and.(xy(2)<=1d0))then
!      dxy = 1d0 - xy(1) - xy(2)
!      if((dxy>=0d0).and.(dxy<=1d0))then
!        flg = 1
!      endif
!    endif
!  endif 
end subroutine trip
!===========================================================================  
subroutine trip_props(xy,tout,pout,mout,kout,cout)
  implicit none
  real(8), intent(in) :: xy(2)
  real(8), intent(out) :: tout,pout,mout,kout,cout
  real(8) :: rhomix,vmix

  tout = 216.592d0
  pout = 0.518e6
  cout = 0.0!((cgas*xy(1)) + (cliq*xy(2)))/(xy(1)+xy(2))

  vmix=(vgas*xy(1)) + (vliq*xy(2)) + (vsol*(1d0-xy(1)-xy(2)))
  rhomix=1d0/vmix
  cout = sqrt((vmix**2d0)/(((vgas**2)*xy(1)/(cgas**2))+((vliq**2)*xy(2)/(cliq**2)) + &
          ((vsol**2)*(1d0-xy(1)-xy(2))/(csol**2))))
  !cout = (cgas*xy(1)) + (cliq*xy(2)) + (csol*(1d0-xy(1)-xy(2)))!(csol*(1d0-xy(1))*(1d0-xy(2)))
  kout = (kgas*xy(1)) + (kliq*xy(2)) + (ksol*(1d0-xy(1)-xy(2)))!(1d0-xy(1))*(1d0-xy(2)))
  mout = (mgas*xy(1)) + (mliq*xy(2)) + (msol*(1d0-xy(1)-xy(2)))!(1d0-xy(1))*(1d0-xy(2)))  
end subroutine trip_props
!===========================================================================  
subroutine intS(esin,vsin,tout,pout,mout,kout,cout,xout)
  implicit none
  real(8), intent(in) :: esin,vsin
  real(8), intent(out) :: tout,pout,mout,kout,cout,xout
  !integer, intent(out) :: jj
  real(8) :: e2,v2,e1,v1,nm,di,dj,phin, phic, phine
  integer :: i,j
  
  e1 = (esin/1000d0)+506.78d0
  v1 = vsin

  v2 = (v1*AA(1,1))+(e1*AA(1,2))+AA(1,3)
  e2 = (v1*AA(2,1))+(e1*AA(2,2))+AA(2,3)
  nm = (v1*AA(3,1))+(e1*AA(3,2))+AA(3,3)

!  v2 = 100d0*v2/nm
!  e2 = 100d0*e2/nm

  v2 = (dfloat(Nd-1)*v2/nm)+1d0!(99d0*v2/nm)+1d0
  e2 = (dfloat(Nd-1)*e2/nm)+1d0!(99d0*e2/nm)+1d0

  !-------added only as a guardrail!!----------
  v2=max(v2,1.001d0); v2=min(v2,dfloat(Nd-1)+0.999d0)
  e2=max(e2,1.001d0); e2=min(e2,dfloat(Nd-1)+0.999d0)
  !--------------------------------------------
  
  i = floor(v2)
  j = floor(e2)

  di = v2 - dfloat(i)
  dj = e2 - dfloat(j)
!  i = i + 1
!  j = j + 1
  !if(j<0)write(*,*)'IntS warning...'
  !j = max(j,1) !
  
  if(j.ne.(Nd+1))then
    tout = interpS(ts(i,j),ts(i,j+1),ts(i+1,j+1),di,dj)
    pout = (interpS(ps(i,j),ps(i,j+1),ps(i+1,j+1),di,dj))*(1e6)
    mout = interpS(ms(i,j),ms(i,j+1),ms(i+1,j+1),di,dj)/1000d0
    kout = interpS(ksl(i,j),ksl(i,j+1),ksl(i+1,j+1),di,dj)/1000d0
    cout = interpS(cs(i,j),cs(i,j+1),cs(i+1,j+1),di,dj)
    xout = interpS(xs(i,j),xs(i,j+1),xs(i+1,j+1),di,dj)
  else
    tout = interpN(ts(i,j),ts(i,j-1),ts(i+1,j),di,dj)
    pout = (interpN(ps(i,j),ps(i,j-1),ps(i+1,j),di,dj))*(1e6)
    mout = interpN(ms(i,j),ms(i,j-1),ms(i+1,j),di,dj)/1000d0
    kout = interpN(ksl(i,j),ksl(i,j-1),ksl(i+1,j),di,dj)/1000d0
    cout = interpN(cs(i,j),cs(i,j-1),cs(i+1,j),di,dj)
    xout = interpN(xs(i,j),xs(i,j-1),xs(i+1,j),di,dj)
  endif
!-----New speeds of sound------
!  call cgas_ice(tout,1d0-xout,cout)
  
!---------------------------------------------------------------------------
  contains
  real(8) function interpS(phc,phn,phne,di,dj)
   implicit none
   real(8) :: phc,phn,phne,di,dj
   real(8) :: dphdy,dphdx   
   dphdy = phn-phc
   dphdx = phne-phn
   interpS = phc + (dphdy*dj) + (dphdx*di)
  end function interpS
!---------------------------------------------------------------------------  
  real(8) function interpN(phc,phs,phe,di,dj)
   implicit none
   real(8) :: phc,phs,phe,di,dj
   real(8) :: dphdy,dphdx   
   dphdy = phc-phs
   dphdx = phe-phc
   interpN = phc + (dphdy*dj) + (dphdx*di)
  end function interpN
end subroutine intS
!===========================================================================  
subroutine intP(crd,tout,pout,mout,kout,cout)
  implicit none
  real(8), intent(in) :: crd(2)
  real(8), intent(out) :: tout,pout,mout,kout,cout
  real(8) :: xr, yr
  integer :: i, j
  i = floor(crd(1))
  j = floor(crd(2))
  xr = crd(1) - dfloat(i)
  yr = crd(2) - dfloat(j)
  tout = (tg(i,j)*(1d0-xr)*(1d0-yr)) + (tg(i+1,j)*(1d0-yr)*xr) + &
         (tg(i,j+1)*(1d0-xr)*yr) + (tg(i+1,j+1)*yr*xr)

  pout = (pg(i,j)*(1d0-xr)*(1d0-yr)) + (pg(i+1,j)*(1d0-yr)*xr) + &
         (pg(i,j+1)*(1d0-xr)*yr) + (pg(i+1,j+1)*yr*xr)

  mout = (mg(i,j)*(1d0-xr)*(1d0-yr)) + (mg(i+1,j)*(1d0-yr)*xr) + &
         (mg(i,j+1)*(1d0-xr)*yr) + (mg(i+1,j+1)*yr*xr)

  kout = (kg(i,j)*(1d0-xr)*(1d0-yr)) + (kg(i+1,j)*(1d0-yr)*xr) + &
         (kg(i,j+1)*(1d0-xr)*yr) + (kg(i+1,j+1)*yr*xr)

  cout = (cg(i,j)*(1d0-xr)*(1d0-yr)) + (cg(i+1,j)*(1d0-yr)*xr) + &
         (cg(i,j+1)*(1d0-xr)*yr) + (cg(i+1,j+1)*yr*xr)         
  
  pout = pout*(1e6)
  mout = mout/1000d0 
  kout = kout/1000d0
end subroutine intP
!===========================================================================  
end module pEOS
