PROGRAM Casimir

!skip definitions and go down to the program!

!some of these parameters are no longer in use		
DOUBLE PRECISION :: x1,x2,wp,x,G 	
DOUBLE PRECISION :: vikt,viktb,sum,sumb,sum3W,sum3IN
DOUBLE PRECISION :: dq,q,D1,D2,D3,D2b,D3b
INTEGER :: L,k,dloop,ii,jj,jjj

INTEGER, PARAMETER :: kmax=7000 !steps in q integration vary to test accuracy 
	
DOUBLE PRECISION :: bsum,bsum2,bsum3,qmax
DOUBLE PRECISION :: qsum,qsum2,qsum3,D,qweight,qbweight
DOUBLE PRECISION :: weight,bweight
DOUBLE PRECISION :: qe, pi 
DOUBLE PRECISION :: eps1,eps2,eps3,eps4
DOUBLE PRECISION :: gamma1,gamma2,gamma3,gamma4 
DOUBLE PRECISION :: D234,D241,D232,D134,D141,D132
DOUBLE PRECISION :: film1,film2,bdist 
DOUBLE PRECISION :: Kb,T,qmin,c,s,h,Ng
DOUBLE PRECISION :: dist,D21,D43,D12,D20,D10,Gdisp,Gdisp1,Gdisp2
DOUBLE PRECISION :: wp1,wp2,wp3,DTM12,DTM23,DTE12,DTE23	
DOUBLE PRECISION :: B1,B2, wIR,wUV,CIR,CUV

!parameters for dielectric function of silica
DOUBLE PRECISION :: eps0,epsINF,Wlo,wto,epsII,GGG1, GGG2, GGG3,SiO2epsp3
DOUBLE PRECISION :: SiO2alphaModal_1,SiO2alphaModal_2,SiO2alphaModal_3,SiO2alphaModal_4
DOUBLE PRECISION :: SiO2freqModal_1,SiO2freqModal_2,SiO2freqModal_3,SiO2freqModal_4

!ignore these parameters or check which are not used and remove those
DOUBLE PRECISION :: e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11
DOUBLE PRECISION :: f1,f2,f3,f4,f5,f6,f7,f8,f9,f10,f11
DOUBLE PRECISION :: g1,g2,g3,g4,g5,g6,g7,g8,g9,g10,g11
DOUBLE PRECISION :: ee1,ee2,ee3,ee4,ee5,ee6,ee7,ee8,ee9
DOUBLE PRECISION :: ff1,ff2,ff3,ff4,ff5,ff6,ff7,ff8,ff9
DOUBLE PRECISION :: gg1,gg2,gg3,gg4,gg5,gg6,gg7,gg8,gg9
DOUBLE PRECISION :: W1,W2,W3,W4,W5,A1,A2,A3,A4,A5
DOUBLE PRECISION :: tau1,tau2,temp,omega
DOUBLE PRECISION :: ome1,ome2,ome3,ome4,ome5,ome6,ome7,ome8
DOUBLE PRECISION :: ome9,ome10,ome11,ome12,ome13,ome14,ome15,ome16
DOUBLE PRECISION :: c1,c2,c3,c4,c5,c6,c7,c8,c9
DOUBLE PRECISION :: c10,c11,c12,c13,c14,c15,c16
DOUBLE PRECISION :: amma1,amma2,amma3,amma4,amma5 
DOUBLE PRECISION :: amma6,amma7,amma8
DOUBLE PRECISION :: amma9,amma10,amma11,amma12 
DOUBLE PRECISION :: amma13,amma14,amma15,amma16
DOUBLE PRECISION :: epswaterES,phi,epsLaTE
DOUBLE PRECISION :: alphaModal_1,freqModal_1,alphaModal_2,freqModal_2,alphaModal_3,freqModal_3
DOUBLE PRECISION :: alphaModal_4,freqModal_4,alphaModal_5,freqModal_5,alphaModal_6,freqModal_6
DOUBLE PRECISION :: alphaModal_7,freqModal_7,alphaModal_8,freqModal_8,alphaModal_9,freqModal_9
DOUBLE PRECISION :: alphaModal_10,freqModal_10,alphaModal_11,freqModal_11,alphaModal_12,freqModal_12
DOUBLE PRECISION :: alphaModal_13,freqModal_13


DOUBLE PRECISION :: cc1,cc2,cc3,cc4,cc5,cc6,cc7,ratio
DOUBLE PRECISION :: ww1,ww2,ww3,ww4,ww5,ww6,ww7, epsBrBe,epsMe
DOUBLE PRECISION :: bc1,bc2,bc3,bc4,bc5,bc6,bc7 
DOUBLE PRECISION :: bw1,bw2,bw3,bw4,bw5,bw6,bw7
DOUBLE PRECISION :: ic1,ic2,ic3,ic4,ic5,ic6,ic7 
DOUBLE PRECISION :: iw1,iw2,iw3,iw4,iw5,iw6,iw7,epsIBe 

DOUBLE PRECISION :: Cbc1,Cbc2,Cbc3,Cbc4,Cbc5,Cbc6
DOUBLE PRECISION :: Cbw1,Cbw2,Cbw3,Cbw4,Cbw5,Cbw6,epsCb 
 

!!! Please focus on the lines below!!
!!! You need to define pi as a real or double precision in your own program and so on
!!! similar with integers like dloop
 

pi=3.14159265359D0
h=1.054571800D-34  !as noted by the numbers this is what is usually called "hbar" 
Kb=1.38064852D-23  !Boltzmann constant
c=2.99792458D8     !velocity of light 
T=300.0D0          !temperature in K
qe=1.60217662D-19 !unit charge in SI units
dist=0D-10    !thickness air gap


! Savinf file for the free energy associated the gapped metal and methanol
OPEN(UNIT=40, FILE = "Iodobenzene_Ca6Al7O16") 
DO dloop=1,3000

dist=dist+1.D-10  ! calculate at different air gap thicknesses in SI units



bsum=0.D0
bsum2=0.D0
bsum3=0.D0


!saving file for the matsubara frequency 
OPEN(UNIT=30, FILE = "Iodobenzene_Ca6Al7O16_wp_eps1") !GM
OPEN(UNIT=31, FILE = "Iodobenzene_Ca6Al7O16_wp_eps2") !Teflon
OPEN(UNIT=32, FILE = "Iodobenzene_Ca6Al7O16_wp_eps3") ! Bromobenzene

DO i=0,2000 !3998 !2000      		

wp=(2.D0*pi*(i)*Kb*T/h) !Matsubara frequencies


!Parameterised dielectric function for a specific gapped metal surface
!

 !Ca6Al7O16, composition_6_7_16, k-points_20_20_20, Pristine

alphaModal_1 =58.9601D0
freqModal_1 =0.0206D0*(qe/h)
alphaModal_2 =91.1774D0
freqModal_2 =0.0347D0*(qe/h)
alphaModal_3 =57.4068D0
freqModal_3 =0.0587D0*(qe/h)
alphaModal_4 =16.4729D0
freqModal_4 =0.1013D0*(qe/h)
alphaModal_5 =73.0451D0
freqModal_5 =0.1996D0*(qe/h)
alphaModal_6 =0.3949D0
freqModal_6 =0.3938D0*(qe/h)
alphaModal_7 =0.0706D0
freqModal_7 =0.9556D0*(qe/h)
alphaModal_8 =0.0987D0
freqModal_8 =2.2773D0*(qe/h)
alphaModal_9 =0.4594D0
freqModal_9 =6.4732D0*(qe/h)
alphaModal_10 =0.7938D0
freqModal_10 =10.2048D0*(qe/h)
alphaModal_11 =0.3705D0
freqModal_11 =18.2421D0*(qe/h)
alphaModal_12 =0.1655D0
freqModal_12 =30.9018D0*(qe/h)
alphaModal_13 =0.0059D0
freqModal_13 =54.455D0*(qe/h)

 	
epsLaTE=1.D0+(alphaModal_1/(1.D0+(wp/freqModal_1)**2.D0))+&
&(alphaModal_2/(1.D0+(wp/freqModal_2)**2.D0))+&
&(alphaModal_3/(1.D0+(wp/freqModal_3)**2.D0))+&
&(alphaModal_4/(1.D0+(wp/freqModal_4)**2.D0))+&
&(alphaModal_5/(1.D0+(wp/freqModal_5)**2.D0))+&
&(alphaModal_6/(1.D0+(wp/freqModal_6)**2.D0))+&
&(alphaModal_7/(1.D0+(wp/freqModal_7)**2.D0))+&
&(alphaModal_8/(1.D0+(wp/freqModal_8)**2.D0))+&
&(alphaModal_9/(1.D0+(wp/freqModal_9)**2.D0))+&
&(alphaModal_10/(1.D0+(wp/freqModal_10)**2.D0))+&
&(alphaModal_11/(1.D0+(wp/freqModal_11)**2.D0))+&
&(alphaModal_12/(1.D0+(wp/freqModal_12)**2.D0))+&
&(alphaModal_13/(1.D0+(wp/freqModal_13)**2.D0))

!gapped metal 
eps1=epsLaTE !dielectric function for gapped metal surface
eps4=eps1



! Teflon surface

tpc1=9.30D-3	! teflon PTFE van Zwol PRA2010
tpc2=1.83D-2
tpc3=1.39D-1
tpc4=1.12D-1
tpc5=1.95D-1
tpc6=4.38D-1
tpc7=1.06D-1
tpc8=3.86D-2



!! teflon PTFE van Zwol PRA2010
tpw1=(1.602177D-19/1.0545D-34)*3.00D-4
tpw2=(1.602177D-19/1.0545D-34)*7.60D-3
tpw3=(1.602177D-19/1.0545D-34)*5.57D-2
tpw4=(1.602177D-19/1.0545D-34)*1.26D-1
tpw5=(1.602177D-19/1.0545D-34)*6.71D0
tpw6=(1.602177D-19/1.0545D-34)*1.86D1
tpw7=(1.602177D-19/1.0545D-34)*4.21D1
tpw8=(1.602177D-19/1.0545D-34)*7.76D1


eps2=1.D0+(tpc1/(1.D0+(wp/tpw1)**2.D0))+(tpc2/(1.D0+(wp/tpw2)**2.D0))+&
&(tpc3/(1.D0+(wp/tpw3)**2.D0))+&
&(tpc4/(1.D0+(wp/tpw4)**2.D0))+(tpc5/(1.D0+(wp/tpw5)**2.D0))+&
&(tpc6/(1.D0+(wp/tpw6)**2.D0))+&
&(tpc7/(1.D0+(wp/tpw7)**2.D0)) +&
&(tpc8/(1.D0+(wp/tpw8)**2.D0))



IF (i==0) THEN
eps2=2.1D0  ! 2.1 teflon  PTFE van Zwol PRA 2010
END IF


!Liquid----- Iodobenzene

ic1=4.08D-3		!iodobenzene van Zwol PRA 2010
ic2=7.98D-2
ic3=7.98D-3
ic4=4.20D-1
ic5=7.40D-1
ic6=4.46D-1
ic7=1.26D-2

iw1=(1.602177D-19/1.0545D-34)*2.60D-2
iw2=(1.602177D-19/1.0545D-34)*9.4D-2
iw3=(1.602177D-19/1.0545D-34)*1.88D0
iw4=(1.602177D-19/1.0545D-34)*6.37D0
iw5=(1.602177D-19/1.0545D-34)*1.09D1
iw6=(1.602177D-19/1.0545D-34)*2.14D1
iw7=(1.602177D-19/1.0545D-34)*8.86D1

epsIBe=1.D0+(ic1/(1.D0+(wp/iw1)**2.D0))+(ic2/(1.D0+(wp/iw2)**2.D0))+&
&(ic3/(1.D0+(wp/iw3)**2.D0))+&
&(ic4/(1.D0+(wp/iw4)**2.D0))+(ic5/(1.D0+(wp/iw5)**2.D0))+&
&(ic6/(1.D0+(wp/iw6)**2.D0))+&
&(ic7/(1.D0+(wp/iw7)**2.D0))



IF (i==0) THEN

epsIBe =4.6D0
END IF

!ratio=0.5D0
eps3=epsIBe  !(1.D0-ratio)*epsIBe+ratio*epsMe



!q-integration

qsum=0.D0
qsum2=0.D0
qsum3=0.D0



qmax=(25D0)/(dist)
qmin=0.D0     

  
dq= (qmax-qmin)/DFLOAT(kmax)

 

DO k=1,kmax  !q integration from qmin to qmax using simpson's rule

q=qmin+k*dq

 

	

! weight in simpsons formula
	
  	
IF (k/2*2/=k) THEN 
  		
qweight=4.D0 
		
qbweight=0.D0
  	
END IF
  
  	
IF (k/2*2==k) THEN 
  		 
qweight=2.D0
		
IF ((k)/4*4/=k) THEN
		
qbweight=4.D0
		
END IF
		
IF ((k)/4*4==k) THEN
		 
qbweight=2.D0
		
END IF
	
   	
END IF


	
IF ((k==0) .OR. (k==kmax) ) THEN 
  		
qweight=1.D0 
		
qbweight=1.D0
  	
END IF


!Reflection-coefficients

gamma1=DSQRT(q*q+eps1*wp*wp/(c*c) )	!retarded wave vectors in media 1
gamma2=DSQRT(q*q+eps2*wp*wp/(c*c) )
gamma3=DSQRT(q*q+eps3*wp*wp/(c*c) )
gamma4=DSQRT(q*q+eps4*wp*wp/(c*c) )

D234=-(eps4*gamma3-eps3*gamma4)/(eps4*gamma3+eps3*gamma4) !the 2 indicated that it is TM refl coeff
D241=-(eps1*gamma4-eps4*gamma1)/(eps1*gamma4+eps4*gamma1) ! for this case eps1 = eps4
D232=-(eps2*gamma3-eps3*gamma2)/(eps2*gamma3+eps3*gamma2)


D134=-(gamma3-gamma4)/(gamma3+gamma4)			!!the 1 indicated that it is TE refl coeff
D141=-(gamma4-gamma1)/(gamma4+gamma1)
D132=-(gamma3-gamma2)/(gamma3+gamma2)

film1=D234*D232         !product of TM reflection coefficient
film2=D134*D132		!product of TE reflection coefficient


!(see the expression for Lifshitz energy contributions from TM and TE gives below)

Gdisp1=1.D0-DEXP(-2.D0*dist*gamma3)*film1	!retardation TM thin films 
Gdisp2=1.D0-DEXP(-2.D0*dist*gamma3)*film2	!retardation TE thin films

s=(Kb*T/(2.D0*pi))*(LOG(Gdisp1)+LOG(Gdisp2) ) 

! This is for the prime factor that is given the expression
IF (i==0) THEN
	s=s/2.D0	!original sum is from minus to plus infinity so when going over to sum
			!from zero to infinity the zero frequency term should be multiplied by 0.5
END IF
 

qsum=qsum+s*dq*q*qweight/3.D0           !q integration

END DO		!end of q loop
qsum3=qsum
bsum=bsum+qsum3 		!summand in frequency summation

WRITE(30,*) wp,', ',eps1
WRITE(31,*) wp,' , ',eps2
WRITE(32,*) wp,' , ',eps3

END DO		!End of i loop (Matsubara frequency summation)
close(30)
close(31)
close(32)

WRITE(*,*) dist*1D9,'   ',bsum   !print on screen dist in nm and free energy in J/m^2
WRITE(40,*) dist*1D9,' , ',bsum !print to file dist in nm and free energy in J/m^2

END DO      !dloop
close(40)

END PROGRAM Casimir





































