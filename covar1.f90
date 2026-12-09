!**S/P COVAR1 - COVARIANCES, ONE LEVEL NON CONSTANT VARIABLE PAIRING
!
      SUBROUTINE COVAR1(COV,C,V,XD,YD,ITM2,M,ITM1,LEV,ITEM0,ALPHA,                      &
                        CITANL,ED,CGRTMIN)
!
      IMPLICIT NONE
      include "maxparm.cdk90"
      INTEGER M,ITM1,LEV,ITEM0
      INTEGER ITM2(M)
      REAL    ALPHA
      REAL    COV(M),XD(M),YD(M),ED(M)
      REAL    C(ITEMS,MAXLEV),V(ITEMS,ITEMS,MAXLEV)
      CHARACTER*4 CITANL(ITEMS)
      CHARACTER*1 CGRTMIN
!
!AUTEUR   - M. VALIN  DEC 84
!
!REVISION 001 - B.BRASNETT DEC 88
!               CHANGEMENT DES FONCTIONS DE CORRELATION
!
!REVISION 002 - C. THIBEAULT  AVR 91
!               DOCUMENTATION
!
!OBJET    - CALCULE LA COVARIANCE ENTRE UN PREDICTEUR FIXE DE TYPE
!           ITM1 ET UN ENSEMBLE D'AUTRES PREDICTEURS DE TYPE ITM2.
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!    S    - COV   - COVARIANCES
!    E    - C     - COEFFICIENTS DES FONCTIONS DE COVARIANCE
!                   HORIZONTALE.
!    E    - V     - RELIE AUX FONCTIONS DE COVARIANCE
!                   (INITIALISE PAR SETMVMX).
!    E    - XD    - DISTANCES EN X  ENTRE LE PREDICTEUR FIXE (ITM1) ET
!                   LES ITM2
!    E    - YD    - DISTANCES EN Y  ENTRE LE PREDICTEUR FIXE (ITM1) ET
!                   LES ITM2
!    E    - ITM2  - TYPE DE CHACUN DES AUTRES PREDICTEURS
!    E    - M     - NOMBRE DE PREDICTEURS DANS ITM2
!    E    - ITM1  - TYPE DU PREDICTEUR FIXE
!    E    - LEV   - NIVEAU
!    E    - ITEMO - TYPE DE LA VARIABLE A ANALYSER
!    E    - ALPHA - POIDS POUR DEUXIEME TERME DANS LES FONCTIONS DE
!                   CORRELATION
!    E    - ED    - VERTICAL SEPARATION BETWEEN ALL PAIRS OF PREDICTORS (M)
!*
!-----------------------------------------------------------------------
!
!
      include "outfils.cdk90"
!
      INTEGER IUX, I
      REAL    ECR,ECR3,ALFN2,ALFN4,CR,COMFAC,SUM,CR23,THIRD
      REAL    RATIO1,RATIO2,RATIO3
!
      RATIO1 = 1./(1. + ALPHA)
      THIRD  = 1./3.
      ALFN2  = ALPHA / 9.
      RATIO2 = 1. /(1.+ALFN2)
      RATIO3 = SQRT(RATIO1*RATIO2/3.)
      ALFN4  = ALPHA / 81.
      IF(ITEM0.EQ.4) THEN
         IUX = 4
      ELSE
         IUX = 3
      ENDIF
 
      IF(ITM1.LT.1 .OR. ITM1.GT.5) THEN
         WRITE(IULIST,*)' COVAR1 - BAD VALUE OF ITEM1 ',ITM1
         RETURN
      ENDIF
      GOTO (10,30,50,70,90),ITM1
 
10    DO 20 I = 1 , M
        CR   = C(1,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
        ECR3 = EXP(-CR/3.)
        ECR  = ECR3*ECR3*ECR3
        COMFAC = (1. + CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
        SUM    = ECR + ALFN4 * ECR3
        IF(ITM2(I).EQ.1) THEN
          COV(I) = V(1,1,LEV)*RATIO2*(COMFAC                                            &
                 - YD(I)*YD(I)*C(1,LEV)*C(1,LEV)*SUM)                   !UU
        ELSE
          IF (ITM2(I).EQ.2) THEN
            COV(I) = V(1,2,LEV)*RATIO2*C(1,LEV)*C(1,LEV)*                               &
                     XD(I)*YD(I)*SUM                                    !UV
          ELSE
            COV(I) = V(1,IUX,LEV)*RATIO3*C(1,LEV)*YD(I)*COMFAC       !UZ/UT
          ENDIF
        ENDIF
20    CONTINUE
      RETURN
 
30    DO 40 I = 1 , M
        CR   = C(2,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
        ECR3 = EXP(-CR/3.)
        ECR  = ECR3*ECR3*ECR3
        COMFAC = (1. + CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
        SUM    = ECR + ALFN4 * ECR3
        IF (ITM2(I).EQ.1) THEN
          COV(I) = V(2,1,LEV)*RATIO2*C(2,LEV)*C(2,LEV)*XD(I)*YD(I)*SUM   !VU
	ELSE
          IF (ITM2(I).EQ.2) THEN
            COV(I) = V(2,2,LEV)*RATIO2*(COMFAC -                                        &
                     XD(I)*XD(I)*C(2,LEV)*C(2,LEV)*SUM)                  !VV
          ELSE
            COV(I) = V(2,IUX,LEV)*RATIO3*C(2,LEV)*XD(I)*COMFAC        !VZ/VT
          ENDIF
        ENDIF
40    CONTINUE
      RETURN
 
50    DO 60 I = 1 , M
        CR   = C(3,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
        ECR3 = EXP(-CR/3.)
        ECR  = ECR3*ECR3*ECR3
        CR23 = CR*CR/3.
        IF(ITM2(I).EQ.3) THEN
          COV(I) = V(3,3,LEV)*RATIO1*((1.+CR+CR23)*ECR                                  &
                   + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)              !ZZ
        ELSE
          IF (ITM2(I).EQ.1) THEN
            COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)*                            &
                     V(3,1,LEV)*RATIO3*C(3,LEV)*YD(I)                   !ZU
          ELSE
            COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)*                            &
                     V(3,2,LEV)*RATIO3*C(3,LEV)*XD(I)             !ZV
          ENDIF
        ENDIF
60    CONTINUE
 
      RETURN
70    DO 80 I = 1 , M
        CR   = C(4,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
        ECR3 = EXP(-CR/3.)
        ECR  = ECR3*ECR3*ECR3
        CR23 = CR*CR/3.
        IF(ITM2(I).EQ.4) THEN
          IF (.NOT. (CITANL(4) .EQ. 'TS' .or. CITANL(4) .EQ. 'TT2M')) THEN
            COV(I) = V(4,4,LEV)*RATIO1*((1.+CR+CR23)*ECR                                &
                     + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)              !TT
          ELSE
            IF (CGRTMIN .EQ. 'Z' .or. CGRTMIN .EQ. 'U') THEN
              COV(I) = V(4,4,LEV)*RATIO1*((1.+CR+CR23)*ECR                              &
                     + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)*                             &
                        EXP(-1.*(ED(I)*0.00125)**2)                   !TT
!  change vertical e-folding distance from 400 m to 200 m for TS - jan. 2002
!     2                  EXP(-1.*(ED(I)*0.0025)**2)                   !TT
!  change vertical e-folding distance from 800 m to 400 m for TS - nov. 2001
!     2                  EXP(-1.*(ED(I)*0.00125)**2)                  !TT
            ELSE
              COV(I) = V(4,4,LEV)*RATIO1*((1.+CR+CR23)*ECR                              &
                     + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)*                             &
                        EXP(-1.*(ED(I)*0.00125)**2)                  !TT
            ENDIF
          ENDIF
	ELSE
          IF (ITM2(I).EQ.1) THEN
            COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)*                            &
                     V(4,1,LEV)*RATIO3*C(4,LEV)*YD(I)             !TU
          ELSE
            COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)*                            &
                     V(4,2,LEV)*RATIO3*C(4,LEV)*XD(I)             !TV
          ENDIF
        ENDIF
80    CONTINUE
      RETURN
!
90    IF (.NOT. (CITANL(5) .EQ. 'SD' .or. CITANL(5) .EQ. 'TD')) THEN
        DO 100 I = 1 , M
          CR     = C(5,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
          COV(I) = V(5,5,LEV)*(1.0+CR)*EXP(-CR)                      !DD
100     CONTINUE
      ELSE
        IF (CITANL(5) .EQ. 'SD') THEN
          DO 110 I = 1 , M
            CR     = C(5,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
            COV(I) = V(5,5,LEV)*(1.0+CR)*EXP(-CR)*                                      &
                     EXP(-1.*(ED(I)*0.00125)**2)                      !DD
110       CONTINUE
        ELSE
          DO 120 I = 1 , M
            CR     = C(5,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
            COV(I) = V(5,5,LEV)*(1.0+CR)*EXP(-CR)*                                      &
                     EXP(-1.*(ED(I)*0.005)**2)                        !DD
120       CONTINUE
        ENDIF
      ENDIF
      RETURN
 
      END
