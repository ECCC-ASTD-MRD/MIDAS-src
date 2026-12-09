!
!**S/P PSRSGG - RESIDUS ANALYSES SUR GRILLE GAUSSIENNE.
!
      SUBROUTINE PSRSGG(FLD,FLD2,NITRAV,WRKL,WRKS,FACTLV,IEXLV,                         &
                        NITAR,NJTAR,N1N2MIN,NLANL,CITANL,LVANL,                         &
                        ILATH,QFILT,NKNIV,DGRW,CETIK,CGTPTAR,                           &
                        IG1TAR,IG2TAR,IG3TAR,IG4TAR,LIMLVHU,                            &
                        ISTAMP,NPACK,ISTAT,QPSPC,IUNI,IUNO,CTYPVAR)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      INTEGER IG1TAR,IG2TAR,IG3TAR,IG4TAR,ISTAMP,IUNI,IUNO
      INTEGER ILATH,ISTAT,LIMLVHU,N1N2MIN
      INTEGER NITAR,NJTAR,NKNIV,NLANL,NPACK
      INTEGER IEXLV(NLANL,ITEMS4)
      INTEGER LVANL(NLANL)
      INTEGER NITRAV(NJTAR)
      REAL    DGRW
      REAL    FLD(NITAR*NJTAR,NKNIV,2),FLD2(N1N2MIN)
      REAL    FACTLV(NLANL,ITEMS4)
      REAL    WRKL(2*NITAR), WRKS(2*NITAR)
      LOGICAL QFILT, QPSPC
      CHARACTER *12 CETIK
      CHARACTER *1 CGTPTAR
      CHARACTER *4 CITANL(ITEMS)
!
!AUTEUR   - C. THIBEAULT  C. CHARETTE  - FEV 88
!
!REVISION 001 - C. THIBEAULT  MAI 91
!               CONVERSION AUX FICHIERS STANDARDS 1989
!REVISION 002 - B. BRASNETT APR 93
!               ADD DEWPOINT DEPRESSION ANALYSIS (SURFACE)
!         003 - B. BRASNETT MAR 09
!               ADD OPTION TO PROCESS FIELDS ON B GRID
!
!OBJET    -
!           LIT LES CHAMPS DE RESIDUS PRODUIT PAR OAHOR
!           FAIT L'EXPANSION A UNE GRILLE GAUSSIENNE COMPLETE
!           SI NECESSAIRE. FAIT LA PROJECTION SPECTRALE DES CHAMPS
!           (QPSPEC = .T.). APPLIQUE UN FILTRE SPECTRAL (QFILT = .T.)
!           TRANSFORME LES RESIDUS DE U,V DE P.S. A LAT-LON.
!           ECRIT LES CHAMPS DE RESIDUS ANALYSES SUR LE FICHIER
!           DE SORTIE
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    S    - FLD    - TABLEAU POUR LA GRILLE "TARGET"
!    S    - FLD2   - TABLEAU POUR LA GRILLE "TRAVAIL"
!    E    - NITRAV - NOMBRE DE POINTS DE GRILLE PAR CERCLE DE
!                    LATITUDE DE LA GRILLE "TRAVAIL"
!    S    - WRKL,WRKS - CHAMPS DE TRAVAIL POUR LA GRILLE DE
!                       "TRAVAIL" REDUITE
!    E    - FACTLV,IEXLV - FACTEURS POUR LE FILTRE SPECTRAL
!    E    - NITAR,NJTAR  - DIMENSIONS DE LA GRILLE "TARGET"
!    E    - N1N2MIN- NOMBRE DE POINTS DE LA GRILLE "TRAVAIL"
!    E    - NLANL  - NOMBRE DE NIVEAUX D'ANALYSE
!    E    - CITANL - NOM DES VARIABLES D'ANALYSE
!    E    - LVANL  - NIVEAUX D'ANALYSE EN MBALE
!    E    - ILATH  - NOMBRE DE CERCLE DE LATITUDES DANS UN HEMISPHERE
!                    DE LA GRILLE "TARGET"
!    E    - QFILT  - INDICATEUR POUR FILTRE SPECTRAL
!    E    - NKNIV  - NOMBRE DE NIVEAUX A PROCESSER DANS UN BLOC
!    E    - DGRW   - ORIENTATION DE LA GRILLE PS
!                    (SERT A LA ROTATION DU VENT)
!    E    - CETIK  - ETIQUETTE DES ANALYSES
!    E    - CGTPTAR,IG(1-4) - PARAMETRES DE LA GRILLE "TARGET"
!    E    - LIMLVHU- NIVEAU SUPERIEUR DES ANALYSES T-TD EN MB
!    E    - ISTAMP - DATE DE L'ANALYSE
!    E    - NPACK  - FACTEUR DE COMPACTION
!    E    - ISTAT  - INDICATEUR D'ERREUR
!    E    - QPSPC  - INDICATEUR POUR PROJECTION SPECTRALE
!    E    - IUNI   - NUMERO D'UNITE DU FICHIER DE RESIDUS SUR
!                    LA GRILLE DE TRAVAIL
!    E    - IUNO   - NUMERO D'UNITE DU FICHIER DE RESIDUS SUR
!                    LA GRILLE "TARGET"
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL CMPLTAR,DATMGP,GGFILN,SENDMSG,WXYTL2
!*
!----------------------------------------------------------------
!
      INTEGER IHOUR,I,IER,IREC,IT,ITT,IVALID,KSYM
      INTEGER LEVX,NPAS,K,K0,K2,KHEM,NLEVHU,NLEV
      INTEGER IDAT(14)
      CHARACTER *4 CNOMX
      CHARACTER *1 CTYPVAR
!
!
!
      KSYM = 1
      KHEM = 0
!
      IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                         &
          CITANL(ITEMT).EQ.'TM' .OR. CITANL(ITEMH).EQ.'SD' .OR.                         &
          CITANL(ITEMT).EQ.'UV' .OR. CITANL(ITEMT).EQ.'BIAS' .OR.                       &
          CITANL(ITEMH).EQ.'PR' .OR. CITANL(ITEMT).EQ.'SSSA')  THEN
        IDAT(14) = ISTAMP
        CALL DATMGP(IDAT)
      ENDIF
!
!_____CALCULER LE NOMBRE DE NIVEAUX DE LA VARIABLE D'HUMIDITE
!
      NLEVHU = 0
      DO 20 K=1,NLANL
        IF(LVANL(K).GE.LIMLVHU) NLEVHU = NLEVHU + 1
   20 CONTINUE
!
      DO 100 K0=1,NLANL,NKNIV
!
!_____FILTER WIND COMPONENTS SEPARATELY , ITEMS 1 AND 2
!     TRANSFORM GRID WINDS TO SPECTRAL VORTICITY AND DIVERGENCE FIELDS
!     SUCH THAT SPECTRAL TRUNCATION IS APPLIED TO VORTICITY AND
!     DIVERGENCE NOT DIRECTLY TO THE WIND COMPONENTS
!     THEN TRANSFORM BACK TO GRID WIND COMPONENTS
!
        DO 50 IT=1,ITEMS4
          ITT = IT
          IF (IT .GT. 1) ITT = ITT+1
          IF (CITANL(ITT) .EQ. 'YY') GO TO 50
          IF (CITANL(ITT) .EQ. 'YY') GO TO 50
          REWIND IUNI
 25       CONTINUE
          READ(IUNI,IOSTAT=IREC,END=27)CNOMX,LEVX
          IF (.NOT.(LVANL(K0) .EQ. LEVX .AND. CITANL(ITT) .EQ. CNOMX))                  &
                                                                  THEN
            READ(IUNI,IOSTAT=IREC,END=27)FLD2
            GO TO 25
          ENDIF
 27       CONTINUE
          IF (IREC .NE. 0) THEN
            ISTAT = 0
            WRITE(6,*) ' PSRSGG-CHAMP DESIRE NON DISPONIBLE'
            RETURN
          ENDIF
!
!_________LECTURE DES RESIDUS SUR LA GRILLE TRAVAIL
!
          READ(IUNI,IOSTAT=IREC,END=27)FLD2
          NLEV = NLANL
!
            CALL CMPLTAR(FLD2,N1N2MIN,NITRAV,NJTAR,                                     &
                         FLD(1,1,1),NITAR,WRKL,WRKS,CGTPTAR)
!
            IF (IT .EQ. 1) THEN
              CALL CMPLTAR(FLD2,N1N2MIN,NITRAV,NJTAR,                                   &
                           FLD(1,1,2),NITAR,WRKL,WRKS,CGTPTAR)
!
              I = NITAR*NJTAR/2 + 1
!
!_____________NE PAS FAIRE DE ROTATION QUAND ON TRAITE
!             L'ERREUR D'ANALYSE
!
              IF (CTYPVAR .EQ.'E' ) GO TO 30
!
              IF (KHEM .EQ. 1) THEN       ! NORD
                CALL WXYTL2(FLD(1,1,1),FLD(1,1,2),NJTAR,NITAR,DGRW,                     &
                            360./FLOAT(NITAR))
              ELSE IF(KHEM .EQ. 2) THEN   ! SUD
                CALL WXYTL2(FLD(1,1,1),FLD(1,1,2),NJTAR,NITAR,                          &
                            -DGRW+180.,-360./FLOAT(NITAR))
              ELSE                        ! GLOBAL
                CALL WXYTL2(FLD(I,1,1),FLD(I,1,2),NJTAR/2,NITAR,DGRW,                   &
                            360./FLOAT(NITAR))
                CALL WXYTL2(FLD(1,1,1),FLD(1,1,2),NJTAR/2,NITAR,                        &
                            -DGRW+180.,-360./FLOAT(NITAR))
              ENDIF
            ENDIF
   30     CONTINUE
!
!
          IF (QFILT .OR. QPSPC ) THEN
            IF(KHEM .EQ. 0 ) KSYM = 0
            CALL GGFILN(FLD(1,1,1),FLD(1,1,2),FACTLV(K0,IT),                            &
                        IEXLV(K0,IT),NITAR,ILATH,NJTAR,IG1TAR,KSYM,                     &
                        ITT,MIN(NKNIV,NLEV+1-K0),QFILT)
          ENDIF
!
!_________ECRITURE DES RESIDUS SUR LA GRILLE TARGET
!
          DO 40 K=K0,MIN(NLEV,K0+NKNIV-1)
            K2=K-K0+1
!
            IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                   &
                CITANL(ITT).EQ.'TM' .OR. CITANL(ITT).EQ.'SD' .OR.                       &
                CITANL(ITT).EQ.'UV' .OR. CITANL(ITT).EQ.'BIAS' .OR.                     &
                CITANL(ITT).EQ.'PR' .OR. CITANL(ITT).EQ.'SSSA')  THEN
              IER = FSTECR(FLD(1,K2,1),FLD(1,K2,1),NPACK,IUNO,ISTAMP,0,                 &
                           0,NITAR,NJTAR,1,0,0,IDAT(5),CTYPVAR,                         &
                           CITANL(ITT),CETIK,CGTPTAR,IG1TAR,IG2TAR,                     &
                           IG3TAR,IG4TAR,1,.TRUE.)
            ELSE
!
              IER = FSTECR(FLD(1,K2,1),FLD(1,K2,1),NPACK,IUNO,ISTAMP,                   &
                           IVALID,NPAS,NITAR,NJTAR,1,LVANL(K),IHOUR,0,                  &
                           CTYPVAR,CITANL(ITT),CETIK,CGTPTAR,                           &
                           IG1TAR,IG2TAR,IG3TAR,IG4TAR,1,.TRUE.)
!
            ENDIF
            IF (IT .EQ. 1) THEN
              IER = FSTECR(FLD(1,K2,2),FLD(1,K2,2),NPACK,IUNO,ISTAMP,                   &
                           IVALID,NPAS,NITAR,NJTAR,1,LVANL(K),IHOUR,0,                  &
                           CTYPVAR,CITANL(ITEMV),CETIK,CGTPTAR,                         &
                           IG1TAR,IG2TAR,IG3TAR,IG4TAR,1,.TRUE.)
            ENDIF
   40     CONTINUE
   50   CONTINUE
  100 CONTINUE
!
  625 FORMAT (' FILTER CUTOFF AT IR',I4,' NTRUNC',I4,' LA',I9)
!
      RETURN
      END
