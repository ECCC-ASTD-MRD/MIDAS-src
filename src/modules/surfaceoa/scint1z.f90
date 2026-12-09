       subroutine scint1z (X,Y,NI,NJ,IUTRL,ISTAT)
!
 
      IMPLICIT NONE
!
      INTEGER ISTAT,IUTRL,NI,NJ
      REAL    X(NI)
      REAL    Y(NJ)
!
!AUTEUR   - C. CHOUINARD  C. THIBEAULT   MARS 88
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION AUX FICHIERS STANDARDS 1989
!
!LANGAGE  - FORTRAN
!
!ARGUMENTS
!    I    - X     - VECTEUR DES POSITIONS X DE LA GRILLE
!    I    - Y     - VECTEUR DES POSITIONS Y DE LA GRILLE
!    I    - NI    - NOMBRE DE POINTS DANS LA DIRECTION X
!    I    - NJ    - NOMBRE DE POINTS DANS LA DIRECTION Y
!    I    - IUTRL - NO. D'UNITE
!    I    - ISTAT - INDICATEUR D'ERREUR
!
!IMPLICITES
 
            INTEGER N2G
            PARAMETER (N2G=22)
            REAL            CHAMP(N2G)
            INTEGER         NIS,NJS,DUM1,DUM2,NILA,NJLA,DUM3,MLEFT,MBOT
            REAL            XL,YL,DXLA,DYLA,X0,Y0,X0LA,Y0LA
            REAL            DGRW,R1,R2,S1,S2
            COMMON /SCT12Z/ NIS,NJS,DUM1,DUM2,NILA,NJLA,DUM3,MLEFT,                     &
                            MBOT,XL,YL,DXLA,DYLA,X0,Y0,X0LA,Y0LA,                       &
                            DGRW,R1,R2,S1,S2
!
!MODULES  -
            INTEGER  FSTLIR
            EXTERNAL FSTLIR
!*
!-----------------------------------------------------------------------
!
      INTEGER NI2,NJ2,NK2,NIX,NJX,NKX,NUM
!
      WRITE(6,*)' SCINT1Z-IUTRL ',IUTRL
      NUM = FSTLIR(CHAMP,IUTRL,NI2,NJ2,NK2,-1,' ',-1,-1,-1,' ','2G')
      IF (NUM .LT. 0) THEN
        WRITE(6,*)' CHAMP 2G INEXISTANT'
        ISTAT = 0
        RETURN
      ENDIF
      WRITE(6,*)' SCINT1Z-CHAMP ',CHAMP
      NIS   = INT(CHAMP(1))
      NJS   = INT(CHAMP(2))
      DUM1  = INT(CHAMP(3))
      DUM2  = INT(CHAMP(4))
      NILA  = INT(CHAMP(5))
      NJLA  = INT(CHAMP(6))
      DUM3  = INT(CHAMP(7))
      MLEFT = INT(CHAMP(8))
      MBOT  = INT(CHAMP(9))
      XL    = CHAMP(10)
      YL    = CHAMP(11)
      DXLA  = CHAMP(12)
      DYLA  = CHAMP(13)
      X0    = CHAMP(14)
      Y0    = CHAMP(15)
      X0LA  = CHAMP(16)
      Y0LA  = CHAMP(17)
      DGRW  = CHAMP(18)
      R1    = CHAMP(19)
      R2    = CHAMP(20)
      S1    = CHAMP(21)
      S2    = CHAMP(22)
!
      NUM = FSTLIR(X,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','>>')
      IF (NUM .LT. 0) THEN
        WRITE(6,*)' CHAMP >> INEXISTANT'
        ISTAT = 0
      ENDIF
!
      NUM = FSTLIR(Y,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','^^')
      IF (NUM .LT. 0) THEN
        WRITE(6,*)' CHAMP ^^ INEXISTANT'
        ISTAT = 0
      ENDIF
!
      RETURN
      END
