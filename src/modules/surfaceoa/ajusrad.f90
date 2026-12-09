!
!**S/P  AJUSRAD - AJUSTEMENT A SYMETRIE RADIALE
!
      SUBROUTINE AJUSRAD(F, LAT, NI, NJ, LATE, LAT0)
!
      include "impnone.cdk90"
      INTEGER NI, NJ
      REAL    LATE,  LAT0
      REAL    F(NI,NJ), LAT(NI,NJ)
!
!AUTEUR   - C.CHOUINARD-  RPN  -  AVRIL 1990
!
!REVISION 001 - C. THIBEAULT  AOU 91
!               CONVERSION UNIX
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!   E/S   - F     - CHAMP FILTRE..............................F(NI,NJ)
!    E    - LAT   - CHAMP DES LATITUDES DES POINTS I, J.....LAT(NI,NJ)
!    E    - NI,NJ - DIMENSION DE LAT ET F
!    E    - LATE  - LATITUDE FRONTIERE SUD DE L'AJUSTEMENT
!    E    - LAT0  - LATITUDE FRONTIERE NORD DE L'AJUSTEMENT
!
!NOTES
!
!     L'AJUSTEMENT A UNE SYMETRIE RADIALE P/R AU POLE NORD (X,Y)=0,0
!     ET UTILISE UNE FONCTION CUBIQUE ENTRE LES LATITUDES
!     ET  LAT0 ET  LATE (DEGRES).
!
!     LA FONCTION CUBIQUE EST:   P(R)=3R**2 - 2R**3
!     OU  R = ( LAT- LATE)/( LAT0- LATE)
!     DONC   P(0)=0 ,P'(0)=0,    A   LAT =  LATE
!     DONC   P(1)=1, P'(1)=0,    A   LAT =  LAT0
!     IF (R.LT.0) ON PREND P(R) = P(0)
!     IF (R.GT.1) ON PREND P(R) = P(1)
!*
!-----------------------------------------------------------------------
!
      INTEGER I, J
      REAL    BOUND, W, DELI
!
      BOUND = 0.
      DELI = 1.0/( LAT0 - LATE )
!
!_____ON FAIT L'AJUSTEMENT
!
      DO 40 J=1,NJ
         DO 30 I=1,NI
!           LATITUDES EN DEGRES
            W = LAT(I,J)
            W = MAX(0.,MIN(DELI*(W- LATE),1.))
            W = W*W*(3.-2.*W)
            F(I,J) = W*(F(I,J)-BOUND) + BOUND
30       CONTINUE
40    CONTINUE
!
      RETURN
      END
