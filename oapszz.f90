      PROGRAM OAPSZZ
!
      include "impnone.cdk90"
!
!**PROGRAM OAPSZZ - POST PROCESSEUR DES RESIDUS DE L'ANALYSE REGIONALE.
!
!AUTEUR   - C. THIBEAULT  C. CHOUINARD  AVR 89
!
!REVISION 001 - C. THIBEAULT  JUIN 91
!               CONVERSION AUX FICHIERS STANDARDS 89
!
!REVISION 002 - N. WAGNEUR    MAI 92
!               AJOUT D'UN SOUS PROGRAMME D'ADDITION DES
!               RESIDUS AUX CHAMPS D'ESSAI
!
!REVISION 003 - J. HALLE  JUIN 92
!               CONVERSION AU NEC.
!
!
!REVISION 004 - B. BRASNETT OCT 93
!               MODIFICATIONS POUR ANALYSES REGIONALES DE SURFACE
!
!REVISION 005 - B. BRASNETT NOV 93
!               IP3 KEY SET TO ZERO FOR SURFACE ANALYSES
!
!REVISION 006 - B. Brasnett Mar 04
!               Add capability to write analysis error in std file format
!
      include "oalib.cdk90"
!
!USAGE    -
            CHARACTER *9   LIST(12)
            CHARACTER *128 DEF1(12), DEF2(12)
            DATA LIST /'L.'    ,'I.'     ,'IFRESI.','OMRESI.','IWOBRS.',                &
                      'IMTRIL.','OMANAL.', 'FILTRE', 'AJURAD','CETKANL',                &
                      'IFERAN.','OMERRA.'/
            DATA DEF1 /'$OUT'   ,'$IN'   ,'tape69' ,'tape70' ,'tape16' ,                &
                       'tape71' ,'tape72','OUI'    ,    'OUI','ANAL ZZ',                &
                       'tape73' ,'tape74'/
            DATA DEF2 /'$OUT'   ,'$IN'   ,'tape69' ,'tape70' ,'tape16' ,                &
                       'tape71' ,'tape72','OUI'    ,    'OUI','ANAL ZZ',                &
                       'tape73' ,'tape74'/
!
!ARGUMENTS-
!           L      - SORTIE SUR IMPRIMANTE                  (SEQ)
!           I      - DIRECTIVES DE L'USAGER                 (SEQ)
!           IFRESI - FICHIER DE RESIDUS (ENTREE)            (FORTRAN)
!           OMRESI - FICHIER DE RESIDUS (SORTIE)            (RND STD)
!           IWOBRS - FICHIER CONTENANT LE LABEL             (DA)
!           IMTRIL - FICHIER DU CHAMP D'ESSAI (ENTREE)      (RND STD)
!           OMANAL - FICHIER DE L'ANALYSE (SORTIE)          (RND STD)
!           IFERAN - FICHIER D'ERREUR D'ANALYSE (DE OAHOR)  (FORTRAN)
!           OMERRA - FICHIER D'ERREUR D'ANALYSE             (RND STD)
!           CETKANL- ETIQUETTE POUR LE FICHIER DE SORTIE
!           FILTRE - CLE, OUI=FILTRE NON=PAS FILTRE
!           AJURAD - CLE, OUI=AJUSTEMENT RADIAL DES RESI
!
!LANGUAGE - FORTRAN
!
!IMPLICITES
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      include "oalabe2.cdk90"
!
!MODULES  -
            INTEGER  EXDB,EXFIN,FCLOS,FNOM
            INTEGER  FSTECR,FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM
            EXTERNAL FSTECR,FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM
            EXTERNAL CCARD,CLOSDA,CHECDA,EXDB,EXFIN,FNOM,READDA,OPENDA
            EXTERNAL ABORT,AJUSRAD,FCLOS,FILTRES,MEMOIR,SENDMSG
            EXTERNAL READLBL,WRITLBL
            EXTERNAL SFANZZ,READFT
!
!CARTES/CONTROLE
!           1. READ(5,*) NITF,(CITFIL(I),I=1,NITF)
!         - NITF  - NOMBRE D'ITEMS A FILTRER
!         - CITFIL - LISTE DES ITEMS A FILTRER
!           EX: 3 "UU" "GZ" "TT"
!
!           2. READ(5,*) NLVF,(LVFIL(I),I=1,NLVF)
!         - NLVF  - NOMBRE DE NIVEAUX A FILTRER
!         - LVFIL - LISTE DES NIVEAUX A FILTRER
!           EX: 5 1000 700 500 250
!
!           3. READ(5,*) I0,J0,LL,MM)
!         - I0 - COORDONNEE DU POINT INFERIEUR GAUCHE DE LA FENETRE
!         - J0 - COORDONNEE DU POINT INFERIEUR DROIT DE LA FENETRE
!         - LL - NOMBRE DE POINTS SUR L'AXE X
!         - MM - NOMBRE DE POINTS SUR L'AXE Y
!           EX: 3 3 12 14
!
!           4. READ(5,*) LATE,LATO
!         - LATE - LATITUDES FRONTIERES
!         - LATO   DE L'AJUSTEMENT RADIAL
!
!           5. READ(5,*,END=70,ERR=400) CF
!         - CF - LISTE DES COEFFICIENTS DE FILTRAGE
!           EX: 0.4 -0.4 0.25 -0.25
!*
!-----------------------------------------------------------------------
!
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      INTEGER I,IER,IT,JUNK,K,N,NITF,NITMS,NLV,NLVF,NUM
      INTEGER DATE,DEET,IG1,IG2,IG3,IG4,IP1,IP2,IP3
      INTEGER IREC,NC,NI,NII,NJ,NJJ,NK,NKK,NPAS,NPOSIT
      INTEGER ILABL,IRESI,IRESO,ITRLI,IANLO,I0,J0,LL,MM,NPACTIC,NPACFLD
      INTEGER ISTAT,DIM,IERR,IERRI,IERRO
      INTEGER LVFIL(MAXLEV),IDAT(14)
      REAL    CF(50), LATE, LAT0
      REAL    FLD(1),WK(1),LAT(1),TRL(1),ERIN(1)
      LOGICAL ITFLG(ITEMS)
      LOGICAL LVFLG(MAXLEV)
      LOGICAL QFILT, QAJUS, QTICTAC
      CHARACTER *12 CETIK,CETKANL
      CHARACTER *4 CITFIL(ITEMS)
      CHARACTER *4 CNOMV
      CHARACTER *1 CGRTYP,CTYPV,CTYPVAR
      CHARACTER *8 CSTATUS
      POINTER (IPFLD,FLD)
      POINTER (IPWK,WK)
      POINTER (IPLAT,LAT)
      POINTER (IPTRL,TRL)
      POINTER (IPERIN,ERIN)
!
      DATA CF / 50 * 999. /
      DATA ILABL,IRESI,IRESO,ITRLI,IANLO,IERRI,IERRO                                    &
            / 16,   69,   70,   71,   72,   73,   74/
      DATA ITFLG / ITEMS * .FALSE. /
      DATA LVFLG / MAXLEV * .FALSE. /
      DATA NPACTIC, NPACFLD / -32, -16 /
      DATA CTYPVAR/ 'R' /
!
      CSTATUS = 'OK'
      NPOSIT  = -1
      CALL CCARD(LIST,DEF1,DEF2,12,NPOSIT)
!
      IER = FNOM(6,DEF2(1),'SEQ',0)
      IER = FNOM(5,DEF2(2),'SEQ',0)
      OPEN(UNIT=IRESI,FILE=DEF2(3),ACCESS='SEQUENTIAL',                                 &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(IRESO,DEF2(4),'RND',0)
      IER = FNOM(ILABL,DEF2(5),'RND',0)
      IER = FNOM(ITRLI,DEF2(6),'RND',0)
      IER = FNOM(IANLO,DEF2(7),'RND',0)
      OPEN(UNIT=IERRI,FILE=DEF2(11),ACCESS='SEQUENTIAL',                                &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(IERRO,DEF2(12),'RND',0)
!
      JUNK = EXDB('sfc.oapszz',VERSION,'NON')
!
!_____OUVERTURE DES FICHIERS
!
      IER = FSTOUV (IRESO,'RND')
      IER = FSTOUV (ITRLI,'RND')
      IER = FSTOUV (IANLO,'RND')
      IER = FSTOUV (IERRO,'RND')
!
!_____LECTURE DU LABEL
!
      CALL OPENDA(ILABL)
      CALL READLBL(ILABL)
      IDAT(14) = ISTAMP
      CALL DATMGP(IDAT)
!
!_____ON FILTRE?   OUI/NON
!
      IF(DEF2(8).EQ.'OUI') THEN
        QFILT = .TRUE.
      ELSE
        QFILT = .FALSE.
      ENDIF
!
!_____ON AJUSTE?   OUI/NON
!
      IF(DEF2(9).EQ.'OUI') THEN
         QAJUS = .TRUE.
      ELSE
         QAJUS = .FALSE.
      ENDIF
!
!_____ON LIT L'ETIQUETTE DE L'ANALYSE EN PRESSION
!
      READ(DEF2(10),'(A12)') CETKANL
!
!_____LIRE LA LISTE DES ITEMS A FILTRER
!
      IF (QFILT .OR. QAJUS) THEN
        READ(5,*) NITF,(CITFIL(I),I=1,NITF)
        IF (NITF .GT. ITEMS) THEN
          WRITE(6,602) NITF,ITEMS
          CSTATUS = 'ABORT'
          GO TO 400
        ENDIF
        IF (QFILT) WRITE(6,606) (CITFIL(I),I=1,NITF)
        NITMS = 0
        DO 40 N=1,NITF
          DO 30 K=1,ITEMS
            IF(CITFIL(N) .EQ. CITANL(K)) THEN
              ITFLG(K) = .TRUE.
              NITMS = NITMS + 1
              GO TO 40
            ENDIF
   30     CONTINUE
          WRITE(6,600) CITFIL(N)
   40   CONTINUE
!
!_____LIRE LA LISTE DES NIVEAUX A FILTRER
!
        READ(5,*) NLVF,(LVFIL(I),I=1,NLVF)
        IF (QFILT) WRITE(6,607) (LVFIL(I),I=1,NLVF)
        IF (NLVF .GT. NLANL) THEN
          WRITE(6,603) NLVF,NLANL
          CSTATUS = 'ABORT'
          GO TO 400
        ENDIF
        NLV = 0
        DO 60 N=1,NLVF
          DO 50 K=1,NLANL
            IF(LVFIL(N) .EQ. LVANL(K)) THEN
              LVFLG(K) = .TRUE.
              NLV = NLV + 1
              GO TO 60
            ENDIF
   50     CONTINUE
          WRITE(6,601) LVFIL(N)
   60   CONTINUE
!
!_____LIRE LA LISTE DES COORDONNEES DE LA FENETRE A FILTRER
!
        READ(5,*) I0,J0,LL,MM
        IF (QFILT) WRITE(6,605) I0,J0,LL,MM
!
!_____LIRE LES LATITUDES FRONTIERE DE L'AJUSTEMENT RADIAL
!
        READ(5,*) LATE,LAT0
        IF (QAJUS) WRITE(6,609) LATE,LAT0
!
!_____LIRE LES COEFFICIENTS DE FILTRAGE
!
        READ(5,*,END=70,ERR=400) CF
   70   NC = 0
        DO 80 I=1,50
           IF (CF(I) .EQ. 999.) GO TO 90
           NC = NC + 1
   80   CONTINUE
   90   CONTINUE
        IF (QFILT) WRITE(6,608) (CF(I),I=1,NC)
      ENDIF
!
!_____IT IS ASSUMED THAT THE RESIDUALS ARE ALREADY ON THE TARGET GRID
!     (OTHERWISE, ONE WOULD HAVE TO INTERPOLATE THEM TO THE TARGET GRID
!     AT THIS POINT)
!
      DIM = N1MIN*N2MIN
      CALL HPALLOC(IPFLD,DIM,IERR,1)
      CALL HPALLOC(IPERIN,DIM,IERR,1)
      CALL HPALLOC(IPWK,DIM,IERR,1)
      qtictac = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^^') .ge. 0 .and.       &
                FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>') .ge. 0
      IF (qtictac) THEN
        IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^^')
        IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                           &
                     IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                      &
                     IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,                        &
                     ' ','^^')
        IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,                                   &
                     NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
                     CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,                                   &
                     NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
                     CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>')
        IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                           &
                     IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                      &
                     IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,                        &
                     ' ','>>')
        IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,                                   &
                     NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
                     CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,                                   &
                     NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
                     CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      ELSE
        IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^>')
        if (irec .ge. 0) then
          IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                         &
                       IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                    &
                       IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,                      &
                       ' ','^>')
          IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,                                 &
                       NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                        &
                       CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,                                 &
                       NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                        &
                       CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        ELSE
          write(6,615)
 615      format('found neither ^^ and >> fields nor ^> field')
          CSTATUS = 'ABORT'
          go to 400
        ENDIF
      ENDIF
      IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','LA')
      IF (IREC .LT.0) THEN
        WRITE(6,621) CITFIL(1)
        CSTATUS = 'ABORT'
        GO TO 400
      ENDIF
!
      IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                             &
                   IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                        &
                   IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IF (QFILT) WRITE (6,620) DATE,NI,NJ,IP2,CTYPVAR,CETIK
!
!
      CALL HPALLOC(IPLAT,NI*NJ,IERR,1)
      NUM = FSTLIR(LAT,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,' ','LA')
      IF (NUM.LT.0 .AND. QAJUS) THEN
        PRINT *,' PAS TROUVE LE CHAMP DE LATITUDES '
        CSTATUS = 'ABORT'
        GO TO 400
      ENDIF
!
      REWIND IRESI
      READ(IRESI,IOSTAT=IREC)CNOMV,IP1
      REWIND IRESI
      DO 110 N=1,NLANL
        DO 100 IT=1,ITEMS
          IF (CITANL(IT) .NE. 'YY') THEN
            READ(IRESI,IOSTAT=IREC)CNOMV,IP1
            CALL READFT(FLD,DIM,IRESI,ISTAT)
            IF (ISTAT .NE. 0) THEN
              ISTAT = 0
              WRITE(6,*) ' OAPSZZ-CHAMP DESIRE NON DISPONIBLE'
              GO TO 400
            ENDIF
!
            IF (QAJUS)                                                                  &
              CALL AJUSRAD (FLD,LAT,NII,NJJ,LATE,LAT0)
            IF (QFILT .AND. LVFLG(N) .AND. ITFLG(IT)) THEN
              CALL FILTRES(FLD,NII,NJJ,NKK,I0,J0,LL,MM,CF,NC,WK)
            ENDIF
            IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                   &
                CITANL(ITEMT).EQ.'TM' .OR. CITANL(ITEMH).EQ.'SD' .OR.                   &
                CITANL(ITEMH).EQ.'UV' .OR. CITANL(ITEMH).EQ.'ES' .OR.                   &
                CITANL(ITEMH).EQ.'HR' .OR. CITANL(ITEMH).EQ.'DM' .OR.                   &
                CITANL(ITEMT).EQ.'TT2M') THEN
              IER = FSTECR(FLD,WK,NPACFLD,IRESO,ISTAMP,0,                               &
                           0,NII,NJJ,1,0,0,0,CTYPVAR,CITANL(IT),CETKANL,                &
                           CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
            ELSE
              IER = FSTECR(FLD,WK,NPACFLD,IRESO,DATE,DEET,NPAS,NII,NJJ,                 &
                           NKK,LVANL(N),IP2,IP3,CTYPVAR,CITANL(IT),                     &
                           CETIK,CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
            ENDIF
          ENDIF
  100   CONTINUE
  110 CONTINUE
      CALL HPDEALLC(IPLAT,IERR,1)
!
! ADDITION DES RESIDUS AUX CHAMPS D'ESSAI
!
      CALL HPALLOC(IPTRL,NI*NJ,IERR,1)
      ISTAT=1
      CALL SFANZZ(TRL,FLD,NI,NJ,ITRLI,IRESO,IANLO,                                      &
                  CETKANL,NLANL,CITANL,LVANL,IDAT(5),ISTAT)
      IF(ISTAT.EQ.0 ) THEN
            CALL SENDMSG('OA','OAPSZZ-PROBLEME CHAMP DE RESIDUS',1,                     &
                         'NON')
        WRITE(6,*) ' **************************************** '
        WRITE(6,*) ' OAPSZZ - CHAMP DE RESIDUS NON DISPONIBLE '
        WRITE(6,*) ' **************************************** '
        CSTATUS = 'ABORT'
        GO TO 400
      ENDIF
!
!_____NOW READ AND WRITE ANALYSIS ERROR
!
      REWIND IERRI
      READ(IERRI,IOSTAT=IREC)CNOMV,IP1
      REWIND IERRI
      DO 130 N=1,NLANL
        DO 120 IT=1,ITEMS
          IF (CITANL(IT) .NE. 'YY') THEN
            READ(IERRI,IOSTAT=IREC)CNOMV,IP1
            CALL READFT(ERIN,DIM,IERRI,ISTAT)
            IF (ISTAT .NE. 0) THEN
              ISTAT = 0
              WRITE(6,*) ' OAPSZZ-CHAMP DESIRE NON DISPONIBLE'
              GO TO 400
            ENDIF
!
            CTYPVAR = 'E'
            IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                   &
                CITANL(ITEMT).EQ.'TM' .OR. CITANL(ITEMH).EQ.'SD' .OR.                   &
                CITANL(ITEMH).EQ.'UV' .OR. CITANL(ITEMZ).EQ.'ES' .OR.                   &
                CITANL(ITEMH).EQ.'HR' .OR. CITANL(ITEMH).EQ.'DM' .OR.                   &
                CITANL(ITEMT).EQ.'TT2M')  THEN
              IER = FSTECR(ERIN,WK,NPACFLD,IERRO,ISTAMP,0,                              &
                           0,NII,NJJ,1,0,0,0,CTYPVAR,CITANL(IT),CETKANL,                &
                           CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
            ELSE
              IER = FSTECR(ERIN,WK,NPACFLD,IERRO,DATE,DEET,NPAS,NII,NJJ,                &
                           NKK,LVANL(N),IP2,IP3,CTYPVAR,CITANL(IT),                     &
                           CETIK,CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
            ENDIF
          ENDIF
  120   CONTINUE
  130 CONTINUE
      CALL HPDEALLC(IPTRL,IERR,1)
      CALL HPDEALLC(IPFLD,IERR,1)
      CALL HPDEALLC(IPERIN,IERR,1)
      CALL HPDEALLC(IPWK,IERR,1)
!
!___FIN DU TRAVAIL, FERMETURE DES FICHIERS
!
 400  CONTINUE
      IER = FSTFRM (IRESO)
      IER = FSTFRM (ITRLI)
      IER = FSTFRM (IANLO)
      IER = FSTFRM (IERRO)
      CALL CLOSDA(ILABL)
!
      JUNK = EXFIN('OAPSZZ','UPAIR-OA','NON')
!
      IER = FCLOS(5)
      IER = FCLOS(6)
      IF (CSTATUS .NE. 'OK') CALL ABORT
!
      STOP
!
  600 FORMAT(//1X,'OAPSZZ -',A4,' N EST PAS UN ITEM DISPONIBLE')
  601 FORMAT(//1X,'OAPSZZ -',A4,' N EST PAS UN NIVEAU DISPONIBLE')
  602 FORMAT(//' ON DEMANDE ',I3,' ITEMS ALORS QUE LE MAXIMUM ',                        &
               'DISPONIBLE EST ',I3)
  603 FORMAT(//' ON DEMANDE ',I3,' NIVEAUX ALORS QUE LE MAXIMUM ',                      &
               'DISPONIBLE EST ',I3)
  605 FORMAT(//' LES COORDONNEES DE LA FENETRE A FILTRER SONT ',4I4)
  606 FORMAT(//' LES ITEMS A FILTRER SONT ',5(A4,1x))
  607 FORMAT(//' LES NIVEAUX A FILTRER SONT ',18I5)
  608 FORMAT(//' LES COEFFICIENTS DE FILTRAGE SONT ',10F6.2)
  609 FORMAT(//' LES FRONTIERES DE L AJUSTEMENT SONT ',2F6.2)
  620 FORMAT(' FILTER FILE FOR DATE  ',I12,' DIMENSIONS ',2I5,                          &
             ' FORECAST LENGTH ',I4,' FILE TYPE ',3X,A1,3X,A10)
  621 FORMAT(//' PAS TROUVE L ITEM ',A4,' SUR LE FICHIER D ENTREE')
      END
