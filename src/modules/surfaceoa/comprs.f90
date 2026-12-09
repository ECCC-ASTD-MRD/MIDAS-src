      subroutine comprs(A,NA1,B,NB1,N2,N3,LIST,NLEV,ICOVS,MTYPE)
!
      include "impnone.cdk90"
!
      INTEGER NA1,NB1,N2,N3,NLEV,ICOVS,MTYPE
      INTEGER LIST(*)
      REAL    A(NA1,N2,N3), B(NB1,N2,N3)
!
!OBJET    - FAIT LA COMPRESSION DES TABLEAUX DE COVARIANCE
!           SELON LES NIVEAUX CONTENUS DANS LE VECTEUR 'LIST'.
!           ECRIT LE TABLEAU REDUIT SUR LE FICHIER SEQ 'ICOVS'.
!
!AUTEUR   - C CHARETTE  RPN  OCT 1984
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!ARGUMENTS
!   E     - A       - TABLEAU A COMPRESSER
!   S     - B       - TABLEAU REDUIT
!   E     - NA1     - PREMIERE DIMENSION DU TABLEAU 'A'
!   E     - NB1     - PREMIERE DIMENSION DU TABLEAU 'B'
!   E     - N2      - DEUXIEME DIMENSION  DES TABLEAUX 'A' ET 'B'
!   E     - N3      - TROISIEME DIMENSION DES TABLEAUX 'A' ET 'B'
!   E     - LIST    - LISTE DES NIVEAUX(-1 INDIQUE NIV A ENLEVER)
!   E     - NLEV    - NOMBRE DE NIVEAUX ORIGINAUX CONTENUS DANS  'A'
!   E     - ICOVS   - UNITE DU FICHIER DE SORTIE
!   E     - MTYPE   - GENRE DE TABLEAUX IMPLIQUES
!
!LANGAGE  - FORTRAN 77
!*
!-----------------------------------------------------------------------
!
      INTEGER I1, I2, I1J1, I3,  IIJJ, J1
      INTEGER I,J,K
!
      IF (NA1.EQ.NB1) THEN
        DO 10 I=1,N3
          DO 10 J=1,N2
            DO 10 K=1,NA1
              B(K,J,I)=A(K,J,I)
  10    CONTINUE
        GO TO 500
      ENDIF
!
      DO 80 I3=1,N3
        DO 70 I2=1,N2
          IIJJ=0
!
!_________LINEAIRE
!
          IF(MTYPE.EQ.0)THEN
            DO 20 I1=1,NLEV
              IF(LIST(I1).NE.-1)THEN
                IIJJ=IIJJ+1
                B(IIJJ,I2,I3)=A(I1,I2,I3)
              ELSE
                GOTO 20
              ENDIF
  20        CONTINUE
          ENDIF
!
!_________TRIANGULAIRE
!
          IF(MTYPE.EQ.1)THEN
            DO 40 I1=1,NLEV
              IF(LIST(I1).NE.-1)THEN
                DO 30 J1=1,I1
                  IF(LIST(J1).NE.-1)THEN
                    IIJJ=IIJJ+1
                    I1J1=J1+I1*(I1-1)/2
                    B(IIJJ,I2,I3)=A(I1J1,I2,I3)
                  ELSE
                    GO TO 30
                  ENDIF
  30            CONTINUE
              ELSE
                GO TO 40
              ENDIF
  40        CONTINUE
          ENDIF
!
!_________CARRE
!
          IF(MTYPE.EQ.2)THEN
            DO 60 I1=1,NLEV
              IF(LIST(I1).NE.-1)THEN
                DO 50 J1=1,NLEV
                  IF(LIST(J1).NE.-1)THEN
                    IIJJ=IIJJ+1
                    I1J1=NLEV*(I1-1)+J1
                    B(IIJJ,I2,I3)=A(I1J1,I2,I3)
                  ELSE
                    GO TO 50
                  ENDIF
   50           CONTINUE
              ELSE
                GO TO 60
              ENDIF
   60       CONTINUE
          ENDIF
!
   70   CONTINUE
   80 CONTINUE
!
  500 WRITE(ICOVS) B
      RETURN
      END
