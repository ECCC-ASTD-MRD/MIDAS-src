!**S/P COVARN COVARIANCES N NIVEAUX M POINTS
!
      SUBROUTINE COVARN(CO,C,V,DX,DY,M,I1,N,N1,N2,ALPHA,CITANL,DELEV,                   &
                        CGRTMIN)
!
      IMPLICIT NONE
      include "maxparm.cdk90"
      INTEGER M,I1,N,N1,N2
      REAL    ALPHA
      REAL    DX(M), DY(M), CO(M,N,3), DELEV(M)
      REAL    C(ITEMS,MAXLEV),V(ITEMS,ITEMS,MAXLEV)
      CHARACTER *4 CITANL(ITEMS)
      CHARACTER *1 CGRTMIN
!
!AUTHOR   - B. BRASNETT  MAY 97 (ADAPTED FROM COVARN)
!
!REVISION
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!    S    - CO   - COVARIANCES
!    E    - C    - COEFFICIENTS DES FONCTIONS DE COVARIANCE HORIZONTALE
!    E    - V    - RELIE AUX FONCTIONS DE COVARIANCE
!                  (INITIALIZE PAR SETMVMX).
!    E    - DX   - DISTANCES EN X ENTRE LE POINT CIBLE ET CHACUNE DES
!                  STATIONS.
!    E    - DY   - DISTANCES EN Y ENTRE LE POINT CIBLE ET CHACUNE DES
!                  STATIONS.
!    E    - M    - NOMBRE DE POINTS
!    E    - I1   - ITEM
!    E    - N    - NOMBRE DE NIVEAUX
!    E    - N1   - NIVEAU DE DEPART
!    E    - N2   - DERNIER NIVEAU
!    E    - ALPHA- POIDS POUR DEUXIEME TERME DANS LES FONCTIONS DE
!                  CORRELATION
!    E    - CITANL-LIST OF ITEMS TO ANALYSE
!    E    - DELEV- LIST OF ELEVATION DIFFERENCES
!
!MODULES  -
            EXTERNAL ABORT
!*
!-----------------------------------------------------------------------
!
!
!
      include "outfils.cdk90"
!
      INTEGER I,JJJ,K
      REAL    ECR,CR,THIRD,ECR3,ALFN2,ALFN4
      REAL    R,RATIO1,RATIO2,RATIO3
      R(JJJ) = SQRT(DX(JJJ)*DX(JJJ) + DY(JJJ)*DY(JJJ))
!
!_____COVARIANCE OF I1 AND I2 - SEE NOTES IAN RUTHERFORD JAN 1974
!
      ALFN2  = ALPHA / 9.
      THIRD  = 1./3.
      ALFN4  = ALPHA / 81.
      RATIO1 = 1./(1. + ALPHA)
      RATIO2 = 1./(1. + ALFN2)
      RATIO3 = SQRT(RATIO1*RATIO2*THIRD)
      IF(I1.LT.1 .OR. I1.GT.5) THEN
         WRITE(IULIST,*)' HVCOVAR - BAD VALUE OF ITEM1 ',I1
         RETURN
      ENDIF
      GO TO (10,40,70,100,130),I1
!
!_____UU UV UZ
!
   10 IF (M .GT. N) THEN
        DO K=N1,N2
          DO I=1,M
            CR   = C(1,K)*R(I)
            ECR3 = EXP(-CR/3.)
            ECR  = ECR3*ECR3*ECR3
            CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
            CO(I,K,1) = ECR + ALFN4 * ECR3
            CO(I,K,2) = V(1,2,K)*RATIO2*C(1,K)*C(1,K)                                     &
                                              *DX(I)*DY(I)*CO(I,K,1)  ! UV
            CO(I,K,1) = V(1,1,K)*RATIO2*(CO(I,K,3)                                        &
                               - C(1,K)*C(1,K)*DY(I)*DY(I)*CO(I,K,1)) ! UU
            CO(I,K,3) = V(1,3,K)*RATIO3*C(1,K)*DY(I)*CO(I,K,3)        ! UZ
          end DO
        end DO
      ELSE
        DO I=1,M
          DO K=N1,N2
            CR   = C(1,K)*R(I)
            ECR3 = EXP(-CR/3.)
            ECR  = ECR3*ECR3*ECR3
            CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
            CO(I,K,1) = ECR + ALFN4 * ECR3
            CO(I,K,2) = V(1,2,K)*RATIO2*C(1,K)*C(1,K)                                     &
                                              *DX(I)*DY(I)*CO(I,K,1)  ! UV
            CO(I,K,1) = V(1,1,K)*RATIO2*(CO(I,K,3)                                        &
                               - C(1,K)*C(1,K)*DY(I)*DY(I)*CO(I,K,1)) ! UU
            CO(I,K,3) = V(1,3,K)*RATIO3*C(1,K)*DY(I)*CO(I,K,3)        ! UZ
          end DO
        end DO
      ENDIF
      RETURN
!
!_____VU VV VZ
!
   40 IF (M .GT. N) THEN
        DO K=N1,N2
          DO I=1,M
            CR   = C(2,K)*R(I)
            ECR3 = EXP(-CR/3.)
            ECR  = ECR3*ECR3*ECR3
            CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
            CO(I,K,1) = ECR + ALFN4 * ECR3
            CO(I,K,2) = V(2,2,K)*RATIO2*(CO(I,K,3) -                                      &
                             C(2,K)*C(2,K)*DX(I)*DX(I)*CO(I,K,1))   ! VV
            CO(I,K,1) = V(2,1,K)*RATIO2*C(2,K)*C(2,K)*DX(I)*DY(I)*                        &
                        CO(I,K,1)                                   ! VU
            CO(I,K,3) = V(2,3,K)*RATIO3*C(2,K)*DX(I)*CO(I,K,3)        ! VZ
          end DO
        end DO
      ELSE
        DO I=1,M
          DO K=N1,N2
            CR   = C(2,K)*R(I)
            ECR3 = EXP(-CR/3.)
            ECR  = ECR3*ECR3*ECR3
            CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
            CO(I,K,1) = ECR + ALFN4 * ECR3
            CO(I,K,2) = V(2,2,K)*RATIO2*(CO(I,K,3) -                                      &
                             C(2,K)*C(2,K)*DX(I)*DX(I)*CO(I,K,1))   ! VV
            CO(I,K,1) = V(2,1,K)*RATIO2*C(2,K)*C(2,K)*DX(I)*DY(I)*                        &
                        CO(I,K,1)                                   ! VU
            CO(I,K,3) = V(2,3,K)*RATIO3*C(2,K)*DX(I)*CO(I,K,3)        ! VZ
          end DO
        end DO
      ENDIF
      RETURN
!
!_____ZU ZV ZZ
!
   70 IF (M .GT. N) THEN
        DO K=N1,N2
          DO I=1,M
            CR   = C(3,K)*R(I)
            ECR3 = EXP(-CR/3.)
            ECR  = ECR3*ECR3*ECR3
            CO(I,K,1) = (1. + CR)*ECR
            CO(I,K,3) = (1.+THIRD*CR)*ECR3
            CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
            CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
            CO(I,K,1) = V(3,1,K)*RATIO3*C(3,K)*DY(I)*CO(I,K,2)        ! ZU
            CO(I,K,2) = V(3,2,K)*RATIO3*C(3,K)*DX(I)*CO(I,K,2)        ! ZV
            CO(I,K,3) = V(3,3,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR                           &
                         + ALFN2*ECR3)*THIRD)                          !ZZ
          end DO
        end DO
      ELSE
        DO I=1,M
          DO K=N1,N2
            CR   = C(3,K)*R(I)
            ECR3 = EXP(-CR/3.)
            ECR  = ECR3*ECR3*ECR3
            CO(I,K,1) = (1. + CR)*ECR
            CO(I,K,3) = (1.+THIRD*CR)*ECR3
            CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
            CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
            CO(I,K,1) = V(3,1,K)*RATIO3*C(3,K)*DY(I)*CO(I,K,2)        ! ZU
            CO(I,K,2) = V(3,2,K)*RATIO3*C(3,K)*DX(I)*CO(I,K,2)        ! ZV
            CO(I,K,3) = V(3,3,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR                           &
                        + ALFN2*ECR3)*THIRD)                          !ZZ
          end DO
        end DO
      ENDIF
      RETURN
!
!_____TU TV TT
!
 100  IF ( .NOT. (CITANL(4) .EQ. 'TS' .or. CITANL(4) .EQ. 'TT2M')) THEN
        IF (M .GT. N) THEN
          DO K=N1,N2
            DO I=1,M
              CR   = C(4,K)*R(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,1) = (1. + CR)*ECR
              CO(I,K,3) = (1.+THIRD*CR)*ECR3
              CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
              CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
              CO(I,K,1) = V(4,1,K)*RATIO3*C(4,K)*DY(I)*CO(I,K,2)       ! TU
              CO(I,K,2) = V(4,2,K)*RATIO3*C(4,K)*DX(I)*CO(I,K,2)       ! TV
              CO(I,K,3) = V(4,4,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR +                       &
                            ALFN2*ECR3)*THIRD)                         !TT
            end DO
          end DO
        ELSE
          DO I=1,M
            DO K=N1,N2
              CR   = C(4,K)*R(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,1) = (1. + CR)*ECR
              CO(I,K,3) = (1.+THIRD*CR)*ECR3
              CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
              CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
              CO(I,K,1) = V(4,1,K)*RATIO3*C(4,K)*DY(I)*CO(I,K,2)       ! TU
              CO(I,K,2) = V(4,2,K)*RATIO3*C(4,K)*DX(I)*CO(I,K,2)       ! TV
              CO(I,K,3) = V(4,4,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR +                       &
                             ALFN2*ECR3)*THIRD)                         !TT
            end DO
          end DO
        ENDIF
      ELSE
        DO I=1,M
          CR   = C(4,1)*R(I)
          ECR3 = EXP(-CR/3.)
          ECR  = ECR3*ECR3*ECR3
          CO(I,1,3) = (1. + CR)*ECR + ALPHA*(1. + THIRD*CR)*ECR3
          IF (CGRTMIN .EQ. 'Z' .OR. CGRTMIN .EQ. 'U') THEN
            CO(I,1,3) = V(4,4,1)*RATIO1*(CO(I,1,3) + CR*CR*(ECR +                       &
                        ALFN2*ECR3)*THIRD)*                                             &
                        EXP(-1.*(DELEV(I)*0.00125)**2)               !TT
!  change vertical e-folding distance from 400 m to 200 m for TS - jan. 2002
!     2                  EXP(-1.*(DELEV(I)*0.0025)**2)               !TT
!  change vertical e-folding distance from 800 m to 400 m for TS - nov. 2001
!     2                  EXP(-1.*(DELEV(I)*0.00125)**2)              !TT
          ELSE
            CO(I,1,3) = V(4,4,1)*RATIO1*(CO(I,1,3) + CR*CR*(ECR +                       &
                        ALFN2*ECR3)*THIRD)*                                             &
                        EXP(-1.*(DELEV(I)*0.00125)**2)              !TT
          ENDIF
        end DO
      ENDIF
      RETURN
!
!_____DD
!
 130  IF ( .NOT. (CITANL(5) .EQ. 'SD' .or. CITANL(5) .EQ. 'TD')) THEN
        IF (M .GT. N) THEN
          DO K=N1,N2
            DO I=1,M
              CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*R(I))*EXP(-C(5,K)*R(I)) !DD
            end DO
          end DO
        ELSE
          DO I=1,M
            DO K=N1,N2
              CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*R(I))*EXP(-C(5,K)*R(I)) !DD
            end DO
          end DO
        ENDIF
      ELSE
        IF ( CITANL(5) .EQ. 'SD' ) THEN
          DO K=N1,N2
            DO I=1,M
              CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*R(I))*EXP(-C(5,K)*R(I))                    &
                          *EXP(-1.*(DELEV(I)*0.00125)**2)
  160     CONTINUE
            end DO
          end DO
        ELSE
          DO K=N1,N2
            DO I=1,M
              CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*R(I))*EXP(-C(5,K)*R(I))                    &
                          *EXP(-1.*(DELEV(I)*0.005)**2)
            end DO
          end DO
        ENDIF
      ENDIF
!
      RETURN
      END
