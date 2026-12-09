!
!**S/P PSANGG - ANALYSES SUR GRILLE GAUSSIENNE.
!
      SUBROUTINE PSANGG(FLD,FLD2,NITAR,NJTAR,NITRL,NJTRL,                               &
                        NLANL,CITANL,LVANL,DGRW,INDTRL,CETKANL,                         &
                        CGTPTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR,                            &
                        LIMLVHU,ISTAMP,NPACK,WRK,ISTAT)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      INTEGER IG1TAR,IG2TAR,IG3TAR,IG4TAR,INDTRL,ISTAMP
      INTEGER LIMLVHU,NITRL,NJTRL,NLANL,NPACK
      INTEGER ISTAT,NITAR,NJTAR
      INTEGER LVANL(NLANL)
      REAL    DGRW, PRS1, PRS2
      REAL    FLD(NITAR,NJTAR),FLD2(NITRL,NJTRL,4)
      REAL    WRK(NITAR,4)
      CHARACTER *12 CETKANL
      CHARACTER *1 CGTPTAR
      CHARACTER *4 CITANL(ITEMS)
!
!AUTEUR   - C. THIBEAULT  C. CHARETTE  - JAN 86
!
!REVISION 001 - C. THIBEAULT  MAI 91
!               CONVERSION AUX FICHIERS STANDARDS 1989
!
!REVISION 002 - J. HALLE MARS 92
!               CHAMPS DE TRAVAIL ADDITIONNELS PASSES EN ARGUMENTS.
!               NECESSAIRES A PSANGG POUR L'UTILISATION DES FONCTIONS
!               THERMODYNAMIQUES DU MODELE. ES ANALYSE AU-DESSUS DE
!               LIMLVHU. RESIDUS DE ES AUSSI CALCULES
!               AU-DESSUS DE LIMLVHU.
!
!REVISION 003 - J. HALLE JANVIER 93
!               DONNEES HUMSAT.
!
!REVISION 004 - J. HALLE  MAR 93
!               TRANSFORMATIONS DE LA VARIABLE D'HUMIDITE.
!               SATURATION PAR RAPPORT A L'EAU AU LIEU DE LA GLACE
!               QUAND LA TEMPERATURE EST SOUS ZERO DEGRES CELSIUS.
!
!REVISION 005 - J. HALLE  MAR 93
!               MODIFIER LE TRAITEMENT DE L'HUMIDITE AU-DESSUS DE
!               300MB, SELON UNE METHODE DEVELOPPEE PAR CLAUDE GIRARD.
!
!REVISION 006 - B. BRASNETT APR 93
!               ADD A SURFACE DEWPOINT DEPRESSION ANALYSIS
!
!OBJET    - PRODUIRE LES ANALYSES SUR LA GRILLE GAUSSIENNE "TARGET".
!           LIT LES CHAMPS D'ESSAI
!           LIT LES RESIDUS ANALYSES ET LES ADDITIONNENT AU
!           CHAMP D'ESSAI POUR PRODUIRE LES CHAMPS ANALYSES. DES
!           LIMITES SONT IMPOSEES SUR LES VALEURS DES ANALYSES DE T-TD.
!           (APPEL A BOUNDS)
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    S    - FLD    - TABLEAU POUR LA GRILLE "TARGET"
!    S    - FLD2   - TABLEAU POUR LA GRILLE "TRIAL"
!    E    - NITAR,NJTAR - DIMENSIONS DE LA GRILLE "TARGET"
!    E    - NITRL,NJTRL - DIMENSIONS DE LA GRILLE "TRIAL"
!    E    - NLANL  - NOMBRE DE NIVEAUX D'ANALYSES
!    E    - CITANL - NOM DES VARIABLES ANALYSEES
!    E    - LVANL  - NIVEAUX D'ANALYSE EN MB
!    E    - DGRW   - ORIENTATION DE LA GRILLE PS
!                    (SERT A LA ROTATION DE U,V DU CHAMP D'ESSAI)
!    E    - INDTRL - INDEX DANS LE CHAMP D'ESSAI QUI CORRESPOND A LA
!                    GRILLE "TARGET".
!    E    - CETKANL- ETIQUETTE DES CHAMPS ANALYSES
!    E    - CGTPTAR,IG(1-4) - PARAMETRES DE LA GRILLE "TARGET"
!    E    - LIMLVHU- NIVEAU SUPERIEUR POUR LES ANALYSES DE T-TD EN MB
!    E    - ISTAMP - DATE DES ANALYSES
!    E    - NPACK  - FACTEUR DE COMPACTION
!    E    - WRK    - TABLEAU DE TRAVAIL (DIMENSION (NITAR,4) )
!   E/S   - ISTAT  - INDICATEUR D'ERREUR
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL BOUNDS,DATMGP,SENDMSG
            EXTERNAL MESAHU,MHUAES,MFOEW
!
!----------------------------------------------------------------
!
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      INTEGER IGX2,IGX3,IGX4,IHOUR,ILG,ITIME
      INTEGER I,IER,IREC,IREC1,IRR,IRV,IT,ITT,IVALID,IXX2,J
      INTEGER LEVX,NIX,NJX,NK2,NKX,NLAT,NPAS,KHEM,KSYM,K0
      INTEGER IDAT(14)
      INTEGER  MODP
      LOGICAL  SWTT, SWPH
      CHARACTER *12 CETIKET
      CHARACTER *4 CNOMX
      CHARACTER *1 CGRTYP,CTYPVAR
!
!
!
      KSYM = 1
      MODP = 0
      SWTT = .TRUE.
      SWPH = .FALSE.
      DO 5 IT=1, 14
        IDAT(IT) = 0
 5    CONTINUE
!
      IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                         &
          CITANL(ITEMT).EQ.'TM' .OR.                                                    &
          CITANL(ITEMT).EQ.'UV' .OR. CITANL(ITEMT).EQ.'BIAS' .OR.                       &
          CITANL(ITEMH).EQ.'PR' .OR. CITANL(ITEMT).EQ.'SSSA') THEN
        IDAT(14) = ISTAMP
        CALL DATMGP(IDAT)
      ENDIF
!
      DO 100 K0=1,NLANL
!
        DO 50 IT=1, ITEMS4
          ITT = IT
          IF (IT .GT. 1) ITT = ITT+1
          IF(CITANL(ITT) .EQ. 'YY' ) GO TO 50
!___BYPASS DES CALCULS D'HUMIDITE AU-DESSUS DE LIMLVHU
          IF (.NOT. (CITANL(ITEMZ) .EQ. 'PN' .OR.                                       &
                     CITANL(ITEMT) .EQ. 'TS' .OR.                                       &
                     CITANL(ITEMT) .EQ. 'TM' .OR.                                       &
                     CITANL(ITEMT) .EQ. 'BIAS' .OR.                                     &
                     CITANL(ITEMT) .EQ. 'SSSA' .OR.                                     &
                     CITANL(ITEMH) .EQ. 'PR') .AND. ITT.EQ.ITEMH                        &
              .AND. LVANL(K0).LT.LIMLVHU) GO TO 50
!
          IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                     &
              CITANL(ITT).EQ.'TM' .OR. CITANL(ITT).EQ.'SD' .OR.                         &
              CITANL(ITT).EQ.'UV' .OR. CITANL(ITT).EQ.'BIAS' .OR.                       &
              CITANL(ITT).EQ.'PR' .OR. CITANL(ITT).EQ.'SSSA') THEN
            IREC  = FSTINF(70,NIX,NJX,NKX,-1,' ',-1,-1,-1,                              &
                           ' ',CITANL(ITT))
            IREC1 = FSTINF(71,NIX,NJX,NKX,-1,' ',-1,-1,-1,                              &
                           ' ',CITANL(ITT))
          ELSE
            IREC  = FSTINF(70,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,                       &
                           ' ',CITANL(ITT))
            IREC1 = FSTINF(71,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,                       &
                           ' ',CITANL(ITT))
          ENDIF
!
          IF (IREC .LT. 0  .OR.  IREC1 .LT. 0) THEN
            ISTAT = 0
            CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1,                   &
                         'NON')
            ISTAT = 0
            RETURN
          ENDIF
          IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                  &
                       LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,                    &
                       KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,                  &
                       EXT3)
!
!_________LECTURE DES CHAMPS D'ESSAI (TRIAL)
!
          IRR = FSTLIR(FLD2(1,1,1),70,NIX,NJX,NKX,-1,CETIKET,LVANL(K0),                 &
                       IHOUR,-1,CTYPVAR,CITANL(ITT))
!
          IF (IT .EQ. 1) THEN
            IRV = FSTLIR(FLD2(1,1,2),70,NIX,NJX,NKX,-1,CETIKET,                         &
                         LVANL(K0),IHOUR,-1,CTYPVAR,CITANL(ITEMV))
          ENDIF
          WRITE(6,*)' PSANGG-IRR ',IRR
!
!_________LECTURE DES CHAMPS TARGET
!
          IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                     &
              CITANL(ITT).EQ.'TM' .OR. CITANL(ITT).EQ.'SD' .OR.                         &
              CITANL(ITT).EQ.'UV' .OR. CITANL(ITT).EQ.'BIAS' .OR.                       &
              CITANL(ITT).EQ.'PR' .OR. CITANL(ITT).EQ.'SSSA') THEN
            IREC = FSTLIR(FLD(1,1),71,NIX,NJX,NK2,-1,' ',-1,                            &
                          -1,-1,'R',CITANL(ITT))
          ELSE
            IREC = FSTLIR(FLD(1,1),71,NIX,NJX,NK2,-1,' ',LVANL(K0),                     &
                          -1,-1,'R',CITANL(ITT))
          ENDIF
          DO 30 I=1,NITAR
          DO 30 J=1,NJTAR
            FLD(I,J) = FLD(I,J) + FLD2(I,J+INDTRL-1,1)
   30     CONTINUE
!
!_________ECRITURE DES ANALYSES
!
          IF (CITANL(ITT).EQ.'ES' .AND. LVANL(K0).GE.LIMLVHU)                           &
              CALL BOUNDS(FLD(1,1),0.0,30.0,NITAR*NJTAR)
          IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                     &
              CITANL(ITT).EQ.'TM' .OR. CITANL(ITT).EQ.'SD' .OR.                         &
              CITANL(ITT).EQ.'UV' .OR. CITANL(ITT).EQ.'BIAS' .OR.                       &
              CITANL(ITT).EQ.'PR' .OR. CITANL(ITT).EQ.'SSSA') THEN
            IF (CITANL(ITT) .EQ. 'SD') THEN
              DO 35 I=1,NITAR
                DO 35 J=1,NJTAR
                  FLD(I,J) = AMAX1(0.0,FLD(I,J))
 35           CONTINUE
              NPACK = -1*NBITS
            ENDIF
            IER = FSTECR(FLD(1,1),FLD(1,1),NPACK,69,ISTAMP,0,                           &
                         0,NITAR,NJTAR,1,0,0,IDAT(5),'A',                               &
                         CITANL(ITT),CETKANL,CGTPTAR,IG1TAR,IG2TAR,                     &
                         IG3TAR,IG4TAR,1,.TRUE.)
          ELSE
!
            IER = FSTECR(FLD(1,1),FLD(1,1),NPACK,69,ISTAMP,0,                           &
                         NPAS,NITAR,NJTAR,1,LVANL(K0),0,0,'A',                          &
                         CITANL(ITT),CETKANL,CGTPTAR,IG1TAR,IG2TAR,                     &
                         IG3TAR,IG4TAR,1,.TRUE.)
          ENDIF
!
          IF (IT .EQ. 1) THEN
            IREC = FSTLIR(FLD(1,1),71,NIX,NJX,NK2,-1,' ',LVANL(K0),                     &
                          -1,-1,'R',CITANL(ITEMV))
            DO 40 I=1,NITAR
            DO 40 J=1,NJTAR
              FLD(I,J) = FLD(I,J) + FLD2(I,J+INDTRL-1,2)
   40       CONTINUE
!
            IER = FSTECR(FLD(1,1),FLD(1,1),NPACK,69,ISTAMP,0,                           &
                         NPAS,NITAR,NJTAR,1,LVANL(K0),0,0,'A',                          &
                         CITANL(ITEMV),CETKANL,CGTPTAR,IG1TAR,IG2TAR,                   &
                         IG3TAR,IG4TAR,1,.TRUE.)
          ENDIF
!
   50   CONTINUE
  100 CONTINUE
!
!____TRAITEMENT DE L'HUMIDITE AU-DESSUS DE 300MB,
!    SELON UNE METHODE DEVELOPPEE PAR CLAUDE GIRARD,
!    C'EST-A-DIRE:
!          MODIFIER L'HUMIDITE SPECIFIQUE EN HAUT DE 300 MB.
!          EN FAIT, RECALCULER CETTE HUMIDITE, EN EXTRAPOLANT
!          A L'ORDRE ZERO, I.E. EN MAINTENANT CONSTANT:
!            A) L'HUMIDITE RELATIVE LORSQUE LA TEMPERATURE DIMINUE
!               AFIN DE SIMULER CE QUI SE PASSE SOUS LA TROPOPAUSE.
!            B) L'HUMIDITE SPECIFIQUE LORSQUE LA TEMPERATURE AUGMENTE.
!               AFIN DE SIMULER CE QUI SE PASSE AU-DESSUS DE LA TROPOPAUSE.
!
      IF (CITANL(ITEMH).NE.'ES')  RETURN
!
!_____RETURN FROM THIS POINT IF ONLY 1000 MB LEVEL IS BEING ANALYSED
!     (SFC ANALYSES)
!
      IF (NLANL .EQ. 1 .AND. LVANL(1) .EQ. 1000)  RETURN
!
!____D'ABORD CALCULER HU A LIMLVHU.
!    AUSSI GARDER EN MEMOIRE HU (FLD2(1,1,3) ET
!                            TT (FLD2(1,1,4)
!
!
!___LECTURE DE LA TEMPERATURE DE L'ANALYSE A LIMLVHU
!
      IREC = FSTINF(69,NIX,NJX,NKX,-1,' ',LIMLVHU,-1,-1,                                &
                    ' ','TT')
      IF (IREC .LT. 0 ) THEN
        ISTAT = 0
        CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1,                       &
                     'NON')
        ISTAT = 0
        RETURN
      ENDIF
!
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                      &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,                        &
                   KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,                      &
                   EXT3)
!
      IRR = FSTLIR(FLD2(1,1,3),69,NIX,NJX,NKX,-1,CETIKET,LIMLVHU,                       &
                   IHOUR,-1,CTYPVAR,'TT')
      WRITE(6,*)' PSANGG-IRR ',IRR
!
!___LECTURE DE (T-TD) DE L'ANALYSE A LIMLVHU
!
!
      IRR = FSTLIR(FLD2(1,1,4),69,NIX,NJX,NKX,-1,CETIKET,LIMLVHU,                       &
                   IHOUR,-1,CTYPVAR,'ES')
      WRITE(6,*)' PSANGG-IRR ',IRR
      IF (IREC .LT. 0 ) THEN
        ISTAT = 0
        CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1,                       &
                     'NON')
        ISTAT = 0
        RETURN
      ENDIF
!
!__CALCULER HU A LIMLVHU
!
      DO 80 J=1,NJTAR
        DO 70 I=1,NITAR
          WRK(I,1) =  FLD2(I,J,4)
          WRK(I,2) =  FLD2(I,J,3) + 273.16
          WRK(I,3) =  FLOAT(LIMLVHU) * 100.0
          WRK(I,4) =  0.0
 70     CONTINUE
        CALL  MESAHU ( FLD2(1,J,4), WRK(1,1), WRK(1,2), WRK(1,3),                       &
                    WRK(1,4), MODP, SWTT, SWPH, NITAR, 1, NITAR )
 80   CONTINUE
!
!__CALCULS DE L'HUMIDITE AU DESSUS DE LIMLVHU.
!  LES CHAMPS ES ANALYSES ET LEURS RESIDUS SONT ECRITS SUR DISQUE.
!
      DO 500 K0=1,NLANL
        IF ( LVANL(K0).GE.LIMLVHU ) GO TO 500
!
!___LECTURE DE LA TEMPERATURE DE L'ANALYSE AU NIVEAU K0
!
        IREC = FSTINF(69,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,                            &
                       ' ','TT')
        IF (IREC .LT. 0 ) THEN
          ISTAT = 0
          CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1,                     &
                       'NON')
          ISTAT = 0
          RETURN
        ENDIF
!
        IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                    &
                     LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,                      &
                     KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,                    &
                     EXT3)
!
        IRR = FSTLIR(FLD2(1,1,1),69,NIX,NJX,NKX,-1,CETIKET,LVANL(K0),                   &
                     IHOUR,-1,CTYPVAR,'TT')
        WRITE(6,*)' PSANGG-IRR ',IRR
!
!__CALCULER HU PUIS ES AU NIVEAU K0
!
        PRS1 =  FLOAT(LVANL(K0-1)) * 100.0
        PRS2 =  FLOAT(LVANL(K0  )) * 100.0
        DO 110 J=1,NJTAR
          DO 85 I=1,NITAR
            WRK(I,3) =  FLD2(I,J,1) + 273.16
            WRK(I,4) =  FLD2(I,J,3) + 273.16
 85       CONTINUE
          CALL  MFOEW ( WRK(1,1), WRK(1,3), NITAR, 1, NITAR )
          CALL  MFOEW ( WRK(1,2), WRK(1,4), NITAR, 1, NITAR )
          DO 90 I=1,NITAR
            FLD2(I,J,4) = AMIN1( (WRK(I,1)*PRS1)/                                       &
                          (WRK(I,2)*PRS2), 1.0 ) *FLD2(I,J,4)
            IF ( LVANL(K0) .LE. 100.0 ) THEN
                FLD2(I,J,4) = AMIN1 ( 2.5E-6, FLD2(I,J,4) )
            ENDIF
 90       CONTINUE
          DO 95 I=1,NITAR
            WRK(I,1) =  FLD2(I,J,4)
            WRK(I,2) =  FLD2(I,J,1) + 273.16
            WRK(I,3) =  PRS2
            WRK(I,4) =  0.0
 95       CONTINUE
          CALL  MHUAES ( FLD2(1,J,2), WRK(1,1), WRK(1,2), WRK(1,3),                     &
                      WRK(1,4), MODP, SWTT, SWPH, NITAR, 1, NITAR )
110     CONTINUE
!
!___ECRITURE DES ANALYSES
!
      CALL BOUNDS(FLD2(1,1,2),0.0,300.0,NITAR*NJTAR)
      IER = FSTECR(FLD2(1,1,2),FLD(1,1),NPACK,69,ISTAMP,0,                              &
                   0,NITAR,NJTAR,1,LVANL(K0),0,0,'A',                                   &
                   CITANL(ITEMH),CETKANL,CGTPTAR,IG1TAR,IG2TAR,                         &
                   IG3TAR,IG4TAR,1,.TRUE.)
!
!**  GARDER EN MEMOIRE LA TEMPERATURE DE CE NIVEAU
!
      DO 190 I=1,NITAR
        DO 180 J=1,NJTAR
          FLD2(I,J,3) = FLD2(I,J,1)
180     CONTINUE
190   CONTINUE
!
!___LECTURE DE L'HUMIDITE (ES) DU CHAMP D'ESSAI AU NIVEAU K0
!
!
      IREC = FSTINF(70,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,                              &
                     ' ',CITANL(ITEMH))
      IF (IREC .LT. 0 ) THEN
        ISTAT = 0
        CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1,                       &
                     'NON')
        ISTAT = 0
        RETURN
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                      &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,                        &
                   KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,                      &
                   EXT3)
      IRR = FSTLIR(FLD2(1,1,1),70,NIX,NJX,NKX,-1,CETIKET,LVANL(K0),                     &
                   IHOUR,-1,CTYPVAR,CITANL(ITEMH))
      WRITE(6,*)' PSANGG-IRR ',IRR
!
!**  CALCULER LES RESIDUS DE ES SUR PRESSION
!
      DO 400 I=1,NITAR
        DO 200 J=1,NJTAR
          FLD2(I,J,1) = FLD2(I,J,2) - FLD2(I,J+INDTRL-1,1)
200     CONTINUE
400   CONTINUE
!
!___ECRITURE DES RESIDUS ES SUR PRESSION
!
      IER = FSTECR(FLD2(1,1,1),FLD(1,1),NPACK,71,ISTAMP,0,                              &
                   0,NITAR,NJTAR,1,LVANL(K0),0,0,'R',                                   &
                   CITANL(ITEMH),CETKANL,CGTPTAR,IG1TAR,IG2TAR,                         &
                   IG3TAR,IG4TAR,1,.TRUE.)
!
500   CONTINUE
!
      RETURN
      END
