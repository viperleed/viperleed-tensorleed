C  Tensor LEED subroutines for delta amplitude calculation
C  v1.72, LH,MR,AMI 13.10.2021
C  for use with delta.f v1.7+
C
C  as described in
C
C  V. Blum, K. Heinz, submitted to Comp. Phys. Comm. (2000).
C
C  Please cite this reference when using this program.
C
C  Welcome to the Erlangen Tensor LEED program package. Permission is granted
C  to use these programs freely, and to modify them as you may find appropriate.
C  However, we cannot take any responsibility for possible bugs or other
C  limitations you may encounter. If you find a bug or worthwhile improvement,
C  please notify us at
C
C                       tleed@fkp.physik.uni-erlangen.de
C
C  so we can make the updated code available to everyone. Likewise, in re-
C  distributing the code please refer back to us first to ensure the latest version
C  of the package is passed on.
C
C**********************************************************************************
C
C  Please read the comment in delta.f .
C
C  Most subroutines are derived from those described in
C
C  Van Hove / Tong, "Surface Crystallography by LEED" (Springer, Berlin 1979),
C
C  with modifications for Tensor LEED where appropriate.
C  Initial modifications were made by P.J. Rous for Tensor LEED,
C  further ones by N. Bickel, W. Oed, R. Doell, U. Loeffler, M. Kottcke and others.
C
C  For this version, subroutines were modified resulting in some
C  loss of generality compared to original VHT subroutines. E.g., the MPERTI
C  subroutine is no longer compatible with the current version.
C
C  One word of advice: If you find a bug in these subroutines, do not ignore
C  it or just patch it somehow. Look into the code, find the bug and fix it
C  once and for all (and let others using the code know). It'll help a lot
C  of people avoid hitting the same trap over and over again.
C  Another one: Please write your comments in English!!
C
C  Subroutines are included in alphabetical order

C-----------------------------------------------------------------------
C  Subroutine Bessel generates the spherical Bessel functions by direct
C  evaluation of Pendry's expression (A.27). Since the argument is complex,
C  downward recursion is said to be more stable. For the range of interest
C  here, I have tested downward recursion vs. the current subroutine, and
C  find no deviations whatsoever. This one is more straightforward though
C  less elegant. VB.

      subroutine BESSEL(BJ, Z, N1)

C  note N1 is highest angular momentum for which BJ are calculated - here
C  2 * LMAX + 1. For low LMAX, the sums required when calculating temperature-
C  dependent phase shifts do not converge fast enough. For high LMAX, 2*LMAX+1
C  is a bit of an overkill, I guess ...

      complex Z
      complex*16 BJ(N1)

      complex*16 PRE,TERM,SUM,ZSQ
      integer K,L

C  begin computation

      ZSQ = Z*Z/2.

C  L is indeed the angular momentum in question. PRE is the L-dependent
C  pre-factor.

      PRE = 1.

      DO L = 0,N1-1,1

C  K is index of series expansion.

        TERM = 1.
        SUM = 1.
        K = 1

C  repeat the loop defined by 100 ...

 100    CONTINUE

          TERM = - TERM * (ZSQ/FLOAT(K*(2*L+2*K+1)))
          SUM = SUM + TERM

          K = K+1

C  ... until TERM really small!
        IF (CABS(CMPLX(TERM)).gt.1.E-16) GO TO 100

C  evaluate j_L(Z), i.e. BJ(L+1)

        BJ(L+1) = PRE * SUM

        PRE = PRE * Z / (2.*FLOAT(L+1)+1.0)
      ENDDO

      RETURN
      END

C-----------------------------------------------------------------------
COMMENT CPPP TABULATES THE FUNCTION PPP(I1,I2,I3), EACH ELEMENT        ! TODO: some code-style edits can be incorporated from MRiva_0.56_rtinv
C       CONTAINING THE INTEGRAL OF THE PRODUCT OF THREE LEGENDRE
C       FUNCTIONS P(I1),P(I2),P(I3). THE INTEGRALS ARE CALCULATED
C       FOLLOWING GAUNT'S SUMMATION SCHEME SET OUT BY SLATER
C       ATOMIC STRUCTURE, VOL1, 309,310
C  PPP IS USED BY SUBROUTINE PSTEMP IN COMPUTING TEMPERATURE-DEPENDENT
C  PHASE SHIFTS
C  AUTHOR  PENDRY
C  DIMENSION 42 REQUIRES N1+N2+N3-1 = 4*LMAX+2 .LE. 42
      SUBROUTINE  CPPP (PPP, N1, N2, N3, NFAC,F)
      ! DOUBLE PRECISION F
      REAL*8 F, SUM  ! MRiva 2021-10-14: Fixes divergence to +-Infinity, leading in turn to NaNs in spectra
      DIMENSION  PPP(N1,N2,N3), F(NFAC)
      F(1) = 1.0
      DO 370 I = 1, NFAC-1
  370 F(I + 1) = F(I) * DBLE(I)
      DO 460 I1 = 1, N1
      DO 460 I2 = 1, N2
      DO 460 I3 = 1, N3
      IM1 = I1
      IM2 = I2
      IM3 = I3
      IF (I1-I2)  380, 390, 390
  380 IM1 = I2
      IM2 = I1
  390 IF (IM2-I3)  400, 420, 420
  400 IM3 = IM2
      IM2 = I3
      IF (IM1-IM2)  410, 420, 420
  410 J = IM1
      IM1 = IM2
      IM2 = J
  420 A = 0.0
      IS = I1 + I2 + I3 - 3
      IF (MOD(IS,2)-1)  430, 460, 430
  430 IF (IABS(IM2-IM1)-IM3+1)  440, 440, 460
  440 SUM = 0.0
      IS = IS/2
      SIGN = 1.0
      DO 450 IT = 1, IM3
      SIGN =  - SIGN
      IA1 = IM1 + IT - 1
      IA2 = IM1 - IT + 1
      IA3 = IM3 - IT + 1
      IA4 = IM2 + IM3 - IT
      IA5 = IM2 - IM3 + IT
  450 SUM = SUM - SIGN * F(IA1) * F(IA4)/(F(IA2) * F(IA3) * F(IA5) * F(
     1IT))
      IA1 = 2 + IS - IM1
      IA2 = 2 + IS - IM2
      IA3 = 2 + IS - IM3
      IA4 = 3 + 2 * (IS - IM3)
      A =  - ( - 1.0)**(IS - IM2) * F(IA4) * F(IS + 1) * F(IM3) * SUM/(
     1F(IA1) * F(IA2) * F(IA3) * F(2 * IS + 2))
  460 PPP(I1,I2,I3) = A
      RETURN
      END

C-----------------------------------------------------------------------
C  SUBROUTINE PSTEMP INCORPORATES THE THERMAL VIBRATION EFFECTS IN THE ! TODO: some code-style edits can be incorporated from MRiva_0.56_rtinv
C  PHASE SHIFTS, THROUGH A DEBYE-WALLER FACTOR. ISOTROPIC VIBRATION
C  AMPLITUDES ARE ASSUMED.
C   PPP= CLEBSCH-GORDON COEFFICIENTS FROM SUBROUTINE CPPP.
C   N3= NO. OF INPUT PHASE SHIFTS.
C   N2= DESIRED NO. OF OUTPUT TEMPERATURE-DEPENDENT PHASE SHIFTS.
C   N1= N2+N3-1.
C   DR0= 4TH POWER OF RMS ZERO-TEMPERATURE VIBRATION AMPLITUDES.
C   DR= ISOTROPIC RMS VIBRATION AMPLITUDE AT REFERENCE TEMPERATURE T0.
C   T0= ARBITRARY REFERENCE TEMPERATURE FOR DR.
C   TEMP= ACTUAL TEMPERATURE.
C   E= CURRENT ENERGY (REAL NUMBER).
C   PHS= INPUT PHASE SHIFTS.
C   DEL= OUTPUT (COMPLEX) PHASE SHIFTS.
C   11.01.95 UL: uses BESSEL from TLEED package to calculate spherical
C   bessel-functions. Yield better convergence for higher vibration amplitudes
C   than original calculation scheme                                     110195
      SUBROUTINE  PSTEMP (PPP, N1, N2, N3, DR0, DR, T0, TEMP, E, PHS,
     1DEL,CTAB,SUM,BJ)
      COMPLEX  DEL, SUM, CTAB
      COMPLEX*16 BJ(N1)
      COMPLEX  Z, CI, CS, CL
      COMPLEX EXP,LOG
      DIMENSION  PPP(N1,N2,N3), PHS(N3), DEL(N2), SUM(N2)
      DIMENSION  CTAB(N3)

      PI = 3.14159265
      CI = CMPLX(0.0,1.0)
      DO 170 J = 1, N2
  170 DEL(J) = (0.0,0.0)
      ALFA = DR * DR * TEMP/T0
      ALFA = 0.166667 * SQRT(ALFA * ALFA + DR0)
      FALFE =  - 4.0 * ALFA * E
      IF (ABS(FALFE)-1.0E-3)  180, 200, 200
  180 DO 190 J = 1, N3
  190 DEL(J) = CMPLX(PHS(J),0.0)
      GO TO 360
C
COMMENT BJ(N1) IS LOADED WITH SPHERICAL BESSEL FUNCTIONS OF
C       THE FIRST KIND; ARGUMENT Z
  200 Z = FALFE * CI
c
c     use subroutine BESSEL
      call bessel(BJ,Z,N1)
c
  270 CS = CMPLX(1.0,0.0)
      FL = 1.0
      DO 280 I = 1, N1

      BJ(I) = EXP(FALFE) * FL * CS * BJ(I)

      FL = FL + 2.0
  280 CS = CS * CI
C
      FL = 1.0
      DO 290 I = 1, N3
      CTAB(I) = (EXP(2.0 * PHS(I) * CI) - (1.0,0.0)) * FL
  290 FL = FL + 2.0
C
      ITEST = 0
      LLLMAX = N2
      FL = 1.0
      DO 350 LLL = 1, N2
      SUM(LLL) = CMPLX(0.0,0.0)
      DO 300 L = 1, N3
      LLMIN = IABS(L - LLL) + 1
      LLMAX = L + LLL - 1
      DO 300 LL = LLMIN, LLMAX
  300 SUM(LLL) = SUM(LLL) + PPP(LL,LLL,L) * CTAB(L) * BJ(LL)

cvb  now, sum(LLL) is already the temperature-dependent t-matrix we were
C    looking for. It is next converted to a temp-dependent phase shift, only
C    to be converted back right after the pstemp call in tscatf. Kept for
C    the sake of compatibility with van Hove / Tong book only.

      DEL(LLL) =  - CI * LOG(SUM(LLL) + (1.0,0.0))/(2.0,0.0)
      ABSDEL = CABS(DEL(LLL))
      IL = LLL - 1
      IF (ABSDEL-1.0E-2)  320, 310, 310
  310 ITEST = 0
      GO TO 350
  320 IF (ITEST-1)  340, 330, 340
  330 LLLMAX = LLL
      GO TO 360
  340 ITEST = 1
  350 FL = FL + 2.0
  360 RETURN
      END
C-----------------------------------------------------------------------
C  SUBROUTINE TSCATF INTERPOLATES TABULATED PHASE SHIFTS AND PRODUCES
C  THE ATOMIC T-MATRIX ELEMENTS (OUTPUT IN AF). THESE ARE ALSO
C  CORRECTED FOR THERMAL VIBRATIONS (OUTPUT IN CAF). AF AND CAF
C  ARE MEANT TO BE STORED IN ARRAY TMAT FOR LATER USE IN RSMF, RTINV.
C
C   IEL= CHEMICAL ELEMENT TO BE TREATED NOW, IDENTIFIED BY THE INPUT
C    SEQUENCE ORDER OF THE PHASE SHIFTS (IEL=1,2 OR 3).
C   L1= LMAX+1.
C   ES= LIST OF ENERGIES AT WHICH PHASE SHIFTS ARE TABULATED.
C   PHSS= TABULATED PHASE SHIFTS.
C   NPSI= NO. OF ENERGIES AT WHICH PHASE SHIFTS ARE GIVEN.
C   EB-V= CURRENT ENERGY (V CAN BE USED TO DESCRIBE LOCAL VARIATIONS
C    OF THE MUFFIN-TIN CONSTANT).
C   PPP= CLEBSCH-GORDON COEFFICIENTS FROM SUBROUTINE CPPP.
C   NN1= NN2+NN3-1.
C   NN2= NO. OF OUTPUT TEMPERATURE-CORRECTED PHASE SHIFTS DESIRED.
C   NN3= NO. OF INPUT PHASE SHIFTS.
C   DR0= FOURTH POWER OF RMS ZERO-TEMPERATURE VIBRATION AMPLITUDE.
C   DRPER= RMS VIBRATION AMPLITUDE PERPENDICULAR TO SURFACE.
C   DRPAR= RMS VIBRATION AMPLITUDE PARALLEL TO SURFACE.
C   T0= TEMPERATURE AT WHICH DRPER AND DRPAR HAVE BEEN COMPUTED.
C   T= CURRENT TEMPERATURE.
C   TSF0,TSF,AF,CAF  SEE ABOVE.
      SUBROUTINE TSCATF(IEL,L1,ES,PHSS,NPSI,EB,V,PPP,NN1,NN2,NN3,
     +DR0,DRPER,DRPAR,T0,T,AF,CAF,NEL,LMAX1,PHS,DEL,CTAB,SUM,BJ)

      DIMENSION PHSS(NPSI,NEL,LMAX1),PHS(LMAX1),ES(NPSI)
      DIMENSION PPP(NN1,NN2,NN3)
      COMPLEX CTAB,SUM
      DIMENSION CTAB(NN3),SUM(NN2)
      COMPLEX*16 BJ(NN1)
      COMPLEX CI,DEL(L1),CA,AF(L1),CAF(L1)

  700 FORMAT(42H TOO LOW ENERGY FOR AVAILABLE PHASE SHIFTS)
      CI=(0.0,1.0)
      E=EB-V
      IF (E.LT.ES(1)) GO TO 850
C  FIND SET OF PHASE SHIFTS APPROPRIATE TO DESIRED CHEMICAL ELEMENT
C  AND INTERPOLATE LINEARLY TO CURRENT ENERGY (OR EXTRAPOLATE TO ENERGIES
C  ABOVE THE RANGE GIVEN FOR THE PHASE SHIFTS)

  710 I = 1
  720 IF ((E-ES(I))*(E-ES(I+1)))  750, 750, 730
  730 I = I + 1
      IF (I-NPSI)  720, 740, 740
  740 I = I - 1
  750 FAC = (E - ES(I))/(ES(I + 1) - ES(I))
      DO 760 L = 1, L1
  760 PHS(L) = PHSS(I,IEL,L) + FAC * (PHSS(I + 1,IEL,L)
     +       - PHSS(I,IEL,L))
C  COMPUTE TEMPERATURE-INDEPENDENT T-MATRIX ELEMENTS
      DO 790 L = 1, L1
      A = PHS(L)
      AF(L) = A * CI
      AF(L) = EXP(AF(L))
      A = SIN(A)
      AF(L) = A * AF(L)
  790 CONTINUE
C  AVERAGE ANY ANISOTROPY OF RMS VIBRATION AMPLITUDES
      DR=SQRT((DRPER*DRPER+2.0*DRPAR*DRPAR)/3.0)
C  COMPUTE TEMPERATURE-DEPENDENT PHASE SHIFTS (DEL)
      CALL  PSTEMP (PPP,NN1,NN2,NN3,DR0,DR,T0,T,E,PHS,DEL,CTAB,SUM,BJ)
C  PRODUCE TEMPERATURE-DEPENDENT T-MATRIX ELEMENTS
      DO 840 L = 1, L1
      CA = DEL(L)
      CAF(L) = CA * CI
      CAF(L) = EXP(CAF(L))
      CA = SIN(CA)
      CAF(L) = CA * CAF(L)
  840 CONTINUE
      RETURN
  850 WRITE(6,700)
      STOP
      END
