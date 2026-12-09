      subroutine bndadj (FLD,XLAT,NINJ,ITEM,LEVEL)
!
      include "impnone.cdk90"
      INTEGER ITEM,LEVEL,NINJ
      REAL    FLD(NINJ)
      REAL    XLAT(NINJ)
!
!AUTEUR   - P. SARRAZIN  JAN 77
!
!REVISION 001 - D. W. SHANTZ  JUN 77 (GAUSSIAN GRID O. A.)
!
!REVISION 002 - H. MITCHELL  C. CHARETTE  NOV 85
!               CHANGED FROM COLATITUDE TO LATITUDE
!
!REVISION 003 - C. THIBEAULT  AVR 91
!               NETTOYAGE ET DOCUMENTATION
!
!ARGUMENTS-
!   E/S   - FLD   - CHAMP NON AJUSTE (ENTREE)
!                   CHAMP AJUSTE     (SORTIE)
!    E    - XLAT  - LATITUDES DES RANGEES DE LA GRILLE
!    E    - NINJ  - DIMENSIONS DES CHAMPS
!    E    - ITEM  - NUMERO DE L'ITEM
!    E    - LEVEL - NIVEAU
!*
!------------------------------------------------------------------
!
      INTEGER I
      REAL    ADJ(5)
      REAL    ALPH,B,CLAT,DGTORD,DLAT
      REAL    CNORM(5,11)
!
      DATA ADJ /0.01,0.01,0.01,0.01,0.2/
!
!_____TABLE  FOR NORMAL (CLIMATOLOGY)
!
      DATA CNORM(1,1),CNORM(2,1),CNORM(3,1),CNORM(4,1),CNORM(5,1),                      &
           CNORM(1,2),CNORM(2,2),CNORM(3,2),CNORM(4,2),CNORM(5,2),                      &
           CNORM(1,3),CNORM(2,3),CNORM(3,3),CNORM(4,3),CNORM(5,3),                      &
           CNORM(1,4),CNORM(2,4),CNORM(3,4),CNORM(4,4),CNORM(5,4),                      &
           CNORM(1,5),CNORM(2,5),CNORM(3,5),CNORM(4,5),CNORM(5,5),                      &
           CNORM(1,6),CNORM(2,6),CNORM(3,6),CNORM(4,6),CNORM(5,6),                      &
           CNORM(1,7),CNORM(2,7),CNORM(3,7),CNORM(4,7),CNORM(5,7),                      &
           CNORM(1,8),CNORM(2,8),CNORM(3,8),CNORM(4,8),CNORM(5,8),                      &
           CNORM(1,9),CNORM(2,9),CNORM(3,9),CNORM(4,9),CNORM(5,9),                      &
           CNORM(1,10),CNORM(2,10),CNORM(3,10),CNORM(4,10),CNORM(5,10)                  &
          /      0.0  ,    0.0  ,       10.  ,      25.4   ,    15.  ,                  &
                 0.0  ,    0.0  ,      150.  ,      17.6   ,    15.  ,                  &
                 0.0  ,    0.0  ,      313.  ,       9.6   ,    15.  ,                  &
                 0.0  ,    0.0  ,      584.  ,      -6.0   ,    15.  ,                  &
                 0.0  ,    0.0  ,      755.  ,     -16.6   ,    15.  ,                  &
                 0.0  ,    0.0  ,      964.  ,     -32.0   ,    16.  ,                  &
                 0.0  ,    0.0  ,     1089.  ,     -42.0   ,    20.  ,                  &
                 0.0  ,    0.0  ,     1237.  ,     -54.0   ,    25.  ,                  &
                 0.0  ,    0.0  ,     1417.  ,     -67.3   ,    30.  ,                  &
                 0.0  ,    0.0  ,     1655.  ,     -78.2   ,    30.  /
      DATA CNORM(1,11),CNORM(2,11),CNORM(3,11),CNORM(4,11),CNORM(5,11)                  &
          /      0.0  ,    0.0  ,     2051.  ,     -78.2   ,    30.  /
      B      = CNORM(ITEM,LEVEL)
      CLAT   = 10.0
      DGTORD = ACOS(-1.) / 180.
!
      DO 20 I=1,NINJ
          DLAT = ABS(XLAT(I))
          ALPH = ADJ(ITEM)*0.5*(1.+TANH((CLAT-DLAT)*DGTORD*7.))
!
          FLD(I)= (1.0-ALPH)* FLD(I) + ALPH * B
   20 CONTINUE
!
      RETURN
!
      END
