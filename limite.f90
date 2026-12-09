      subroutine limite(DONIALT,NELE,NVAL,NT,NPOP,NRAPP,                                &
                        NRJLALO,INDLAT,INDLON,LAT,LON,QLIM,QGROUP,                      &
                        QCLUST,QDCLUS,LATTROP,CGTPTRL,CGRREF,D60TRL,                    &
                        DGRWTRL,PITRL,PJTRL,XLIM1,XLIM2,YLIM1,YLIM2)
!
      include "impnone.cdk90"
!
      INTEGER INDLAT,INDLON,NELE,NPOP,NRAPP,NRJLALO,NT,NVAL
!      INTEGER LATTROP,LAT(MAX(NPOP,NRAPP)),LON(MAX(NPOP,NRAPP))
      INTEGER LATTROP,LAT(*),LON(*)
      REAL    DGRWTRL,D60TRL,DONIALT(NELE,NVAL,NT)
      REAL    PITRL,PJTRL,XLIM1,XLIM2,YLIM1,YLIM2
!
      CHARACTER *1 CGTPTRL,CGRREF
!      LOGICAL QCLUST,QDCLUS,QGROUP,QLIM(MAX(NPOP,NRAPP))
      LOGICAL QCLUST,QDCLUS,QGROUP,QLIM(*)
!
!AUTEUR   - C. CHARETTE RPN JUL 91
!
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    I    - DONOALT - TABLEAU DES DONNEES (REGROUPEES OU NON)
!    I    - NELE    - NOMBRE DES ELEMENTS DE DONNEES A CONSIDERER
!                      1 IERE DIMENSION DE DONOALT
!    I    - NVAL    - 2 IEME DIMENSION DE DONOALT
!    I    - NT      - 3 IEME DIMENSION DE DONOALT
!    I    - NPOP    - NOMBRE DE RAPPORTS REGROUPES
!    I    - NRAPP   - NOMBRE DE RAPPORTS NON REGROUPES
!    I/O  - NRJLALO - COMPTEUR DES RAPPORTS A L EXTERIEUR DU DOMAINE
!    I    - INDLAT  - INDEX DE LA LATITUDE (DONNEES REGROUPEES)
!    I    - INDLON  - INDEX DE LA LONGITUDE (DONNEES REGROUPEES)
!    I    - LAT     - LISTES DES LATITUDES (RAPPORT NON REGROUPE)
!    I    - LONG    - LISTE DES LONGITUDES (RAPPORT NON REGROUPE)
!    I/O  - QLIM    - VECTEUR DE CLE LOGIQUE INDIQUANT LESQUELS
!                     DES NPOP RAPPORTS EST A L INTERIEUR DU DOMAINE
!                     QLIM( )  .TRUE. ---STN HORS DU DOMAINE
!    I    - QGROUP  - CLE LOGIQUE = .TRUE.--DONNEES REGROUPEES
!    I    - LATTROP - LATITUDE QUI DETERMINE LA FRONTIERE DU
!    I                DOMAINE D EXTRACTION DES RAPPORTS POUR
!                     CERTAINES ANALYSES
!    I    - CGTPTRL - TYPE DE GRILLE DU CHAMP D ESSAI
!    I    - D60TRL  - LONGUEUR DE GRILLE DU CHAMP D ESSAI
!                     (ANALYSE REGIONALE)
!    I    - DRGWTRL - ORIENTATION DE LA GRILLE DU CHAMP D ESSAI
!                     (ANALYSE REGIONALE)
!    I    - PITRL   - COORDONNEE DU POLE
!    I    - PJTRL   - COORDONNEE DU POLE
!    I    - XLIM1   - LIMITE INFERIEURE GAUCHE DU DOMAINE
!    I    - XLIM2   - LIMITE SUPERIEURE DROITE DU DOMAINE
!    I    - YLIM1   - LIMITE INFERIEURE BAS    DU DOMAINE
!    I    - YLIM2   - LIMITE INFERIEURE HAUT   DU DOMAINE
!
      EXTERNAL XYFLL
!
!*
!
      INTEGER MXSTN,NP
      REAL    DLT,DLO,TMPDLO,XSTN,YSTN
!
!_____ON TEST POUR S'ASSURER QUE LA DONNEE EST A L'INTERIEUR DU DOMAINE
!     SINON ON INDIQUE...QLIM=.TRUE., QDCLUS=.TRUE.
!
!
      MXSTN = NRAPP
      IF(QGROUP) MXSTN = NPOP
      DO 40 NP=1,MXSTN
        QLIM(NP) = .FALSE.
        IF(QGROUP) THEN
          DLT = DONIALT(INDLAT,1,NP) - 90.0
          DLO = DONIALT(INDLON,1,NP)
        ELSE
          DLT = FLOAT(LAT(NP))/100.0-90.
          DLO = FLOAT(LON(NP))/100.0
        ENDIF
!
!_______V E R I F I E R *** LATITUDE LONGITUDE
!
        IF(ABS(DLT).GT.90.0 .OR. DLO.LT.0.0 .OR. DLO.GT.360.0) THEN
      write(6,777) np
 777  format('qlim(',i3,')=.true.')
          QLIM(NP) = .TRUE.
          NRJLALO  = NRJLALO + 1
          IF(QCLUST) QDCLUS   = .TRUE.
          GO TO 40
        ENDIF
!
        XSTN = 9999999.
        YSTN = 9999999.
!
!___A T T E N T I O N*** AU 'CLUSTERS' PRES DES LIMITES DE LA GRILLE
!                        QUAND CGTPTRL = 'N'.
!
        IF (CGTPTRL .EQ. 'N' .AND. DLT .GT. -FLOAT(LATTROP)) THEN
          TMPDLO = DLO
          IF (DLO .GT. 180.) TMPDLO = DLO-360.
          CALL XYFLL(XSTN,YSTN,DLT,TMPDLO,D60TRL,DGRWTRL,1)
          XSTN = XSTN + PITRL
          YSTN = YSTN + PJTRL
        ELSE IF (CGTPTRL .EQ. 'G') THEN
          XSTN = DLO
          YSTN = DLT
        ELSE IF (CGTPTRL .EQ. 'B') THEN
          XSTN = DLO
          YSTN = DLT
        ELSE IF (CGTPTRL .EQ. 'Z' .OR. CGTPTRL .EQ. 'U') THEN
          IF (CGRREF .EQ. 'E' .OR. CGRREF .EQ. 'F') THEN
            XSTN = DLO
            YSTN = DLT
          ELSEIF (CGRREF .EQ. 'N') THEN
!
!___________SPECIFY WINDOW OF ACCEPTABLE OBSERVATIONS FOR
!           REGIONAL PCPN ANALYSIS ON PS GRID
!
            IF (DLT .GT. 25. .AND.                                                      &
               (DLO .GT. 190. .AND. DLO .LT. 340)) THEN
              XSTN = 0.
              YSTN = 0.
            ENDIF
          ELSEIF (DLT .GT. -FLOAT(LATTROP)) THEN
            TMPDLO = DLO
            IF (DLO .GT. 180.) TMPDLO = DLO-360.
            CALL XYFLL(XSTN,YSTN,DLT,TMPDLO,1000.,DGRWTRL,1)
          ENDIF
        ENDIF
!
!        write(6,*)' limite-xst-yst-xl1-xl2-yl1-yl2 ',xstn,ystn,
!     1            xlim1,xlim2,ylim1,ylim2
        IF (NINT(XSTN*100.).LT.NINT(XLIM1*100.) .OR.                                    &
            NINT(XSTN*100.).GT.NINT(XLIM2*100.) .OR.                                    &
            NINT(YSTN*100.).LT.NINT(YLIM1*100.) .OR.                                    &
            NINT(YSTN*100.).GT.NINT(YLIM2*100.))    THEN
          QLIM(NP) = .TRUE.
          NRJLALO  = NRJLALO + 1
          IF(QCLUST) QDCLUS   = .TRUE.
        ENDIF
   40 CONTINUE
!
      RETURN
      END
