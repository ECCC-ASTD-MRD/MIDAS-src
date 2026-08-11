      SUBROUTINE ALPNM2(ALP,LALP,LM,SINLAT,EPSI,KHEM)
      IMPLICIT NONE
      REAL SINLAT
      REAL EPSI(*),ALP(*)
      INTEGER LM,KHEM
      INTEGER LALP(LM)
!
!     *****   OCT 1975  -  JOHN D. HENDERSON  ****
!     * PUTS LEGENDRE POLYNOMIALS IN ALP FOR ONE LATITUDE.
!     * SINLAT IS THE SINE OF THE REQUIRED LATITUDE.
!     * EPSI IS A FIELD OF CONSTANTS THE SAME SIZE AS ALP.
!
!     * THE SYMMETRIC AND ANTISYMMETRIC VALUES IN ALP ARE INTERLEAVED
!     *  IN EACH ROW.   E.G. ROW 1 = ( 0,1,2,3....LALP ).
!
!     MODIFIED MAR. 95  B. BRASNETT
!            - SOME VARIABLES DOUBLE PRECISION TO GIVE SAME RESULT
!              IN 32 BIT MODE (TO ABOUT 3 SIG. FIGURES)
!            - IMPLICIT NONE ADDED
!-----------------------------------------------------------------------
      INTEGER MULT,MR,MN,M,LR,N
!      DOUBLE PRECISION ALPILM,PROD,A,B,COS2
      REAL (KIND=8) ALPILM,PROD,A,B,COS2
!
      MULT = 1
      IF(KHEM.NE.0) MULT = 2
      COS2=1.-SINLAT**2
      PROD=1.
      A=1.
      B=0.
!
!_____LOOP 30 COVERS LONGITUDINAL WAVE NUMBERS 0 TO LM-1.
!
      MR = 0
      DO M=1,LM
!
!_______COMPUTE THE FIRST TWO ELEMEMTS OF THE ROW.
!
        MN=MR+1
        ALP(MN) = SQRT(.5*PROD)
!
!_______NOW COMPUTE ELEMENTS 2 TO LR
!
        LR = LALP(M)*MULT
        IF(LR.EQ.1) cycle
        ALPILM=0.
        DO N=2,LR
          MN = MR+N
          ALP(MN)=(SINLAT*ALP(MN-1)-EPSI(MN-1)*ALPILM)/EPSI(MN)
          ALPILM=ALP(MN-1)
        end DO
!
        A=A+2.
        B=B+2.
        PROD=PROD*COS2*A/B
!
        MR = MR + LR
      end DO
!
      RETURN
      END
