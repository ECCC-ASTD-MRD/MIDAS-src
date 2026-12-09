!
!**PROGRAM OAPSGG - POST PROCESSEUR DES ANALYSES GAUSSIENNES.
!
!      SUBROUTINE OAPSGG
      PROGRAM OAPSGG
!
      include "impnone.cdk90"
!
!AUTEUR - C.THIBEAULT C.CHARETTE FEV.88
!
!REVISION 001 - C CHARETTE  C THIBEAULT  FEV 88
!               DEFINITION DES PARAMETRES DE LA GRILLE 'TRAVAIL'
!               DOCUMENTATION SELON LES NORMES
!
!REVISION 002 - C. THIBEAULT  MAI 91
!               CONVERSION AUX FICHIERS STANDARDS 1989
!
!REVISION 003 - J. HALLE MARS 92
!               RESERVER DES CHAMPS DE TRAVAIL ADDITIONNELS ET
!               PASSER CEUX-CI DANS L'APPEL A PSANGG. NECESSAIRES A
!               PSANGG POUR L'UTILISATION DES FONCTIONS
!               THERMODYNAMIQUES DU MODELE.
!
!REVISION 004 - J. HALLE  MAI 92
!               CONVERSION AU NEC.
!
!REVISION 005 - C. CHARETTE R. HOGUE FEV 93
!               EXPANSION DES RESIDUS ANALYSES DE LA GRILLE
!               TARGET A LA GRILLE TRIAL. PRODUIRE LES ANALYSES
!               (PRESSION) SUR LA GRILLE TRIAL.
!
!REVISION 006 - J. HALLE  MARS 93
!               TRAITEMENT D'HUMIDITE AU-DESSUS DE 300MB.
!               AJOUTER DEUX CHAMPS DE TRAVAIL QUE PSANGG UTILISE.
!
!OBJET  -
!         PRODUIT LES CHAMPS DE RESIDUS ANALYSES ET DE L'ANALYSE
!         FINALE SOUR LA GRILLE GAUSIENNE 'TARGET'. FAIT L'EXPANSION
!         A UNE GRILLE COMPLETE QUAND LA GRILLE DE TRAVAIL EST REDUITE.
!         APPLIQUE LE FILTRE SPECTRAL SUR LES RESIDUS QUAND LA CLE
!         FILTRE = OUI.
!         FAIT UNE PROJECTION SPECTRALE DES RESIDUS QUAND PSPEC = OUI.
      include "oalib.cdk90"
!
!USAGE  -
            CHARACTER *9   CLIST(15)
            CHARACTER *128 CDEF1(15), CDEF2(15)
            DATA CLIST / 'L.'    , 'IFRES.'  , 'IMTRL.'  , 'OMANL.'  ,                  &
                       'IWOBRS.' , 'DATE'    , 'LOGKEY'  , 'CETKANL' ,                  &
                       'OMARES.' , 'FILTRE'  , 'NIVEAU'  , 'PSPEC'   ,                  &
                       'IFERAN.' , 'OMERRA.' , 'IFGRID.'/
            DATA CDEF1 / '$OUT'  , 'tape1'   , 'tape70'  , 'tape69'  ,                  &
                        'tape2'  , 'NON'     , 'NON'     , 'ANAL GG' ,                  &
                        'tape71' , 'NON'     , '1'       , 'NON'     ,                  &
                        'xyxyxy' , 'tape73'  , 'tape74'/
            DATA CDEF2 / '$OUT'  , 'tape1'   , 'tape70'  , 'tape69'  ,                  &
                        'tape2'  , 'NON'     , 'NON'     , 'ANAL GG' ,                  &
                        'tape71' , 'NON'     , '1'       , 'NON'     ,                  &
                        'xyxyxY' , 'tape73'  , 'tape74'/
!
!ARGUMENTS-
!          L       - SORTIE SUR IMPRIMANTE                  (OUTPUT)
!          IFRES   - FICHIER DE RESIDUS (ENTREE)            (FORTRAN)
!          IMTRL   - FICHIER DE TRIAL (ENTREE)              (RND-STD)
!          OMANL   - FICHIER D'ANALYSE (SORTIE)             (RND-STD)
!          IWOBRS  - FICHIER DE TRAVAIL (ENTREE)            (DA)
!          DATE    - DATE DE L'ANALYSE
!          LOGKEY  - CLE POUR SENDMSG                       (NON)
!          CETKANL - ETIQUETTE POUR LE FICHIER DE SORTIE
!          OMARES  - FICHIER DE RESIDUS (SORTIE)            (RND-STD)
!          FILTRE  - OUI = FILTRE SPECTRAL                  ( NON )
!          NIVEAU  - NOMBRE DE NIVEAUX A FAIRE EN BLOCK     (  1  )
!          PSPEC   - OUI=PROJECTION SPECTRALE (SANS FILTRE) ( NON )
!          IFERAN  - FICHIER DES ERREURS D'ANALYSE          (FORTRAN)
!          OMERRA  - FICHIER DES ERREURS D'ANALYSE          (RND-STD)
!          IFGRID  - FILE CONTAINING A LIST OF WORKING GRID
!                    LATITUDES AND LONGITUDES               (FORTRAN)
!
!IMPLICITES-
!
           INTEGER  EXDB,EXFIN,FNOM,STAT
           INTEGER  FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM
           EXTERNAL ABORT,CCARD,CLOSDA
           EXTERNAL EXDB,EXFIN,FNOM
           EXTERNAL FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM
           EXTERNAL HPALLOC,HPDEALLC,OPENDA,READDA,READLBL,CHECDA
           EXTERNAL DOGGGG,PREFIL,PSRSGG,PSANGG,SENDMSG,READFT
!*
!----------------------------------------------------------------------
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
      include "itmdecl.cdk90"
!
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      INTEGER IREC,DATE,DEET,NPAS,NI,NJ,NK
      INTEGER IP1,IP2,IP3,INDTRL,ISTAT
      INTEGER IER,JUNK,NITRL,NJMIN
      INTEGER KHEM,ILATH,NTRUNC,NPACK
      INTEGER IR,IT,NC,IERR
      INTEGER NJTRL2,NJTRL,NPOSIT,NKNIV
      INTEGER NITRI,NJTRI,IG1TRI,IG2TRI,IG3TRI,IG4TRI
      INTEGER NITAR,NJTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR
      INTEGER LATE,LATS,LONE,LONS,MXLATH,MXLON,NLATHE,NLATHS
      INTEGER IUGRID
      INTEGER ITAR(*),ITRV(*),INTRV(*),IWRKL(*),IWRKS(*)
      INTEGER ISFA(*),ISIE(*),IF1IN(*),IF2IN(*),IF3OU(*)
      INTEGER IF4OU(*),ITRL(*),ITRV2(*)
      POINTER (IPITAR,ITAR)
      POINTER (IPITRV,ITRV)
      POINTER (IPINTRV,INTRV)
      POINTER (IPIWRKL,IWRKL)
      POINTER (IPIWRKS,IWRKS)
      POINTER (IPISFA,ISFA)
      POINTER (IPISIE,ISIE)
      POINTER (IPIF1IN,IF1IN)
      POINTER (IPIF2IN,IF2IN)
      POINTER (IPIF3OU,IF3OU)
      POINTER (IPIF4OU,IF4OU)
      POINTER (IPITRL,ITRL)
      POINTER (IPITRV2,ITRV2)
      LOGICAL QFILT, QPSPC
      CHARACTER *8 CSTATUS,CLOGKEY
      CHARACTER *12 CETKTMP,CETKANL,CETKTRI,CETKTAR
      CHARACTER *1 CGTPTAR,CGTPTRA,CGTPTRI,CTYPV
      CHARACTER *4 CNOMTRI,CNOMTAR,CITMPRE(ITEMS)
      DATA IUGRID /74/
!
      NPOSIT = 1
      CALL CCARD(CLIST,CDEF1,CDEF2,15,NPOSIT)
!
      IER = FNOM(6 ,CDEF2(1) ,'SEQ'    ,0)
      OPEN(UNIT=1,FILE=CDEF2(2),ACCESS='SEQUENTIAL',                                    &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(70,CDEF2(3) ,'RND+R/O',0)
      IER = FNOM(69,CDEF2(4) ,'RND'    ,0)
      IER = FNOM(2 ,CDEF2(5) ,'RND+R/O',0)
      IER = FNOM(71,CDEF2(9) ,'RND'    ,0)
      OPEN(UNIT=72,FILE=CDEF2(13),ACCESS='SEQUENTIAL',                                  &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(73,CDEF2(14),'RND'    ,0)
      OPEN(UNIT=IUGRID,FILE=CDEF2(15),ACCESS='SEQUENTIAL',                              &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
!
      JUNK=EXDB('sfc.oapsgg',VERSION,CDEF2(6))
      READ(CDEF2(6),*,IOSTAT=STAT) JUNK
      CSTATUS='OK'
      CLOGKEY=CDEF2(7)
!
      IF( CDEF2(8) .NE. 'ANAL GG' ) THEN
        READ(CDEF2(8),'(A12)') CETKANL
      ELSE
        CETKTMP = VERSION
        READ(CETKTMP,'(A12)') CETKANL
      ENDIF
!
      ISTAT = 1
      READ(CDEF2(11),'(I8)') NKNIV
      QFILT = .FALSE.
      QPSPC = .FALSE.
      IF (CDEF2(10) .EQ. 'OUI') QFILT = .TRUE.
      IF (CDEF2(12) .EQ. 'OUI') QPSPC = .TRUE.
!
!_____OUVERTURE DES FICHIERS
!
      IER = FSTOUV(69,'RND')
      IER = FSTOUV(71,'RND')
      IER = FSTOUV(70,'RND')
      IER = FSTOUV(73,'RND')
!
!_____LECTURE DU LABEL
!
      CALL OPENDA(2)
      CALL READLBL(2)
!
      REWIND IUGRID
      READ(IUGRID,IOSTAT=IREC)CGTPTRA
      READ(IUGRID,IOSTAT=IREC)NJMIN
      IF (IREC .NE. 0) THEN
        CALL SENDMSG('OA','FLD NITRAV .NOT. IN GRID DEF FILE',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
      IREC = FSTINF(70,NITAR,NJTAR,NK,-1,'TARGET',-1,-1,-1,'C','LA')
      IF (IREC .LT. 0) THEN
        CALL SENDMSG('OA','FLDS LA,LO .NOT. IN TRL FLD FILE',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
      IER = FSTPRM(IREC,DATE,DEET,NPAS,NITAR,NJTAR,NK,NBITS,DTYP,IP1,                   &
                   IP2,IP3,CTYPV,CNOMTAR,CETKTAR,CGTPTAR,IG1TAR,IG2TAR,                 &
                   IG3TAR,IG4TAR,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
      IF (NJTAR .NE. NJMIN) THEN
        CALL SENDMSG ('OA','TARGET AND TRAVAIL NOT ON SAME LAT CIRCLES'                 &
                   ,1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
!_____ON PREND POUR ACQUIS QUE "TARGET" ET "TRAVAIL"
!     SONT DEFINIS AUX MEMES CERCLES DE LATITUDES.
!
      IREC = FSTINF(70,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,'C','LA')
      IF (IREC .LT. 0) THEN
        CALL SENDMSG('OA','FLDS LA,LO .NOT. IN TRL FLD FILE',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
      IER = FSTPRM(IREC,DATE,DEET,NPAS,NITRI,NJTRI,NK,NBITS,DTYP,IP1,                   &
                   IP2,IP3,CTYPV,CNOMTRI,CETKTRI,CGTPTRI,IG1TRI,IG2TRI,                 &
                   IG3TRI,IG4TRI,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
      IF(NKNIV.EQ.0) NKNIV=NLANL
      IF (CGTPTAR .EQ. 'B' .AND. NITAR .EQ. (NITRI-1)) NITAR = NITRI
      KHEM = IG1TAR
      IF (KHEM.EQ.0) THEN
        ILATH = NJTAR/2
      ELSE
        ILATH = NJTAR
      ENDIF
!
!_____RESERVE L'ESPACE NECESSAIRE POUR LES VARIABLES ET
!     CHAMPS DE TRAVAIL
!
      CALL HPALLOC(IPITAR,NITAR*NJTAR*NKNIV*2,IERR,1)
      CALL HPALLOC(IPITRV,N1MIN*N2MIN,IERR,1)
      CALL HPALLOC(IPINTRV,NJTAR,IERR,1)
      CALL HPALLOC(IPIWRKL,2*NITAR,IERR,1)
      CALL HPALLOC(IPIWRKS,2*NITAR,IERR,1)
!
!_____VERIFIER SI LA GRILLE TARGET ET LA GRILLE TRAVAIL SONT COMPATIBLES
!
      IF (CGTPTRA.NE.CGTPTAR) THEN
          CALL SENDMSG('OA','GRILLE TRAVAIL ET GRILLE TARGET PAS ',                     &
                       'COMPATIBLE',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 500
      ENDIF
!
!_____VERIFIER SI LA GRILLE TARGET ET LA GRILLE TRIAL SONT COMPATIBLES
!
      IF (IG1TRI .EQ. 1) THEN   ! TRIAL NORD
        IF (IG1TAR.EQ.1) THEN   ! TARGET NORD
          INDTRL = 1
          LATS   = NJTRL
          LONS   = NITRL
        ELSE
          CALL SENDMSG('OA','GRILLE TRIAL ET GRILLE TARGET PAS ',                       &
                       'COMPATIBLE',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
      ELSE IF(IG1TRI .EQ. 0) THEN   ! TRIAL GLOBAL
        NJTRL2 = NJTRL/2
        IF (IG1TAR .EQ. 0 ) THEN    ! TARGET GLOBAL
          INDTRL = 1
          LATS   = NJTRL
          LONS   = NITRL
        ELSE IF(IG1TAR.EQ.1) THEN ! TARGET NORD
          INDTRL = NJTRL/2 + 1
          LATS   = NJTRL/2
          IF (CGTPTRA .EQ. 'B') LATS = (NJTRL-1)/2 + 1
          LONS   = NITRL
        ELSE IF(IG1TAR.EQ.2)THEN  ! TARGET SUD
          INDTRL = 1
          LATS   = NJTRL/2
          IF (CGTPTRA .EQ. 'B') LATS = (NJTRL-1)/2 + 1
          LONS   = NITRL
        ENDIF
      ELSE     ! GRILLE INCOMPATIBLE
        CALL SENDMSG('OA','GRILLE TRIAL ET GRILLE TARGET PAS ',                         &
                     'COMPATIBLE',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
!_____LIRE LE VECTEUR NITRAV
!
      CALL READFT(INTRV,NJMIN,IUGRID,IREC)
!
      IF (QFILT) THEN
        IREC = FSTINF(70,NI,NJ,NK,-1,' ',-1,-1,-1,'K','FA')
        IF (IREC .LT. 0) THEN
          CALL SENDMSG('OA','PARAM. FILTRE PAS DISP. EXEC SANS FILTRE',                 &
                       2,CLOGKEY)
          QFILT = .FALSE.
          GO TO 10
        ENDIF
        CALL HPALLOC(IPISFA,NI*NJ*NK,IERR,1)
        IREC = FSTLIR(ISFA,70,NI,NJ,NK,-1,' ',-1,-1,-1,                                 &
                      'K','FA')
        IREC = FSTINF(70,NI,NJ,NK,-1,' ',-1,-1,-1,'K','IE')
        IF (IREC .LT. 0) THEN
          CALL SENDMSG('OA','PARAMETRES DU FILTRE PAS DISPONIBLE ',                     &
                       ' = EXEC SANS FILTRE',2,CLOGKEY)
          QFILT = .FALSE.
          GO TO 10
        ENDIF
        CALL HPALLOC(IPISIE,NI*NJ*NK,IERR,1)
        IREC = FSTLIR(ISIE,70,NI,NJ,NK,-1,' ',-1,-1,-1,                                 &
                   'K','IE')
!
      ENDIF
!
      IF(QFILT .OR. QPSPC) THEN
        NTRUNC = 2   !TRONCATRURE TRIANGULAIRE
        CALL PREFIL(ILATH,NITAR,NTRUNC,KHEM,NKNIV,-1)
      ENDIF
!
 10   CONTINUE
      CTYPV = 'R'
      NPACK = -32
      CALL PSRSGG(ITAR,ITRV,INTRV,IWRKL,IWRKS,ISFA,ISIE,NITAR,NJTAR,                    &
                  N1MIN*N2MIN,NLANL,CITANL,LVANL,ILATH,QFILT,NKNIV,                     &
                  DGRW,CETKANL,CGTPTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR,                     &
                  LIMLVHU,ISTAMP,NPACK,ISTAT,QPSPC,1,71,CTYPV)
      IF(ISTAT.EQ.0 ) THEN
            CALL SENDMSG('OA','OAPSGG-PROBLEME CHAMP DE RESIDUS',1,                     &
                         'NON')
        WRITE(6,*) ' **************************************** '
        WRITE(6,*) ' OAPSGG - CHAMP DE RESIDUS NON DISPONIBLE '
        WRITE(6,*) ' **************************************** '
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
!_____CHAMP D'ERREUR D' ANALYSE
!
      CTYPV = 'E'
      CALL PSRSGG(ITAR,ITRV,INTRV,IWRKL,IWRKS,ISFA,ISIE,NITAR,NJTAR,                    &
                  N1MIN*N2MIN,NLANL,CITANL,LVANL,ILATH,.FALSE.,NKNIV,                   &
                  DGRW,CETKANL,CGTPTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR,                     &
                  LIMLVHU,ISTAMP,NPACK,ISTAT,.FALSE.,72,73,CTYPV)
      CALL HPDEALLC(IPITRV,IERR,1)
      CALL HPDEALLC(IPINTRV,IERR,1)
      CALL HPDEALLC(IPIWRKL,IERR,1)
      CALL HPDEALLC(IPIWRKS,IERR,1)
!
      IF(ISTAT.EQ.0 ) THEN
            CALL SENDMSG('OA','OAPSGG-PROBLEME CHAMP D ERREUR ANAL',2,                  &
                         'NON')
        WRITE(6,*) ' ********************************************** '
        WRITE(6,*) ' OAPSGG - CHAMP D ERREUR ANALYSE NON DISPONIBLE '
        WRITE(6,*) ' ********************************************** '
        ISTAT = 1
      ENDIF
!
!_____FAIRE UNE LISTE DES ITEMS PRESENTS DANS LE FICHIER D'ENTREE
!
      NC = 0
      DO 100 IT=1,ITEMS
        IREC = FSTINF(71,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CITANL(IT))
        IF (IREC .GE. 0) THEN
          NC = NC + 1
          CITMPRE(NC) = CITANL(IT)
        ENDIF
  100 CONTINUE
!
      IF (NC .EQ. 0) THEN
        WRITE(6,601) CITANL
        CSTATUS = 'ABORT'
        CALL SENDMSG('OA','PROBLEMES AVEC FICHIER D ENTREE',1,'NON')
        GO TO 500
      ENDIF
!
      LATE = NJTAR
      LONE = NITAR
      KHEM = IG1TAR
      IF (KHEM .EQ. 0) THEN
        NLATHE = LATE/2
        NLATHS = LATS/2
      ELSE
        NLATHE = LATE
        NLATHS = LATS
      ENDIF
!
      IF(.NOT.(LATE.EQ.LATS .AND. LONE.EQ.LONS)) THEN
!
        CALL HPALLOC(IPIF1IN,LATE*LONE*NKNIV,IERR,1)
        CALL HPALLOC(IPIF2IN,LATE*LONE*NKNIV,IERR,1)
        CALL HPALLOC(IPIF3OU,LATS*LONS*NKNIV,IERR,1)
        CALL HPALLOC(IPIF4OU,LATS*LONS*NKNIV,IERR,1)
!
        IR = MIN0((NLATHE*2*2-1)/2,(LONE-1)/2)
!
        MXLATH = MAX0(NLATHE,NLATHS)
        MXLON  = MAX0(LONE,LONS)
!
        CALL PREFIL(MXLATH,MXLON,NTRUNC,KHEM,NKNIV,IR)
!
        CALL DOGGGG(IF1IN,IF2IN,IF3OU,IF4OU,                                            &
                    LONE,NLATHE,LATE,LONS,NLATHS,LATS,CITMPRE,NC,                       &
                    NKNIV,NPACK,71,71)
        CALL HPDEALLC(IPIF1IN,IERR,1)
        CALL HPDEALLC(IPIF2IN,IERR,1)
        CALL HPDEALLC(IPIF3OU,IERR,1)
        CALL HPDEALLC(IPIF4OU,IERR,1)
      ENDIF
!
      CALL HPDEALLC(IPITAR,IERR,1)
      CALL HPALLOC(IPITAR,LATS*LONS,IERR,1)
      CALL HPALLOC(IPITRL,NITRL*NJTRL*4,IERR,1)
      CALL HPALLOC(IPITRV2,LONS*4,IERR,1)
      CALL PSANGG(ITAR,ITRL,LONS,LATS,NITRL,NJTRL,NLANL,                                &
                  CITANL,LVANL,DGRW,INDTRL,CETKANL,CGTPTAR,IG1TAR,                      &
                  IG2TAR,IG3TAR,IG4TAR,LIMLVHU,ISTAMP,NPACK,                            &
                  ITRV2,ISTAT)
      CALL HPDEALLC(IPITAR,IERR,1)
      CALL HPDEALLC(IPITRL,IERR,1)
      CALL HPDEALLC(IPITRV2,IERR,1)
      IF (ISTAT .EQ. 0) THEN
        CALL SENDMSG('OA','OAPSGG-PROBLEME CHAMP D ANALYSE',2,                          &
                     'NON')
        WRITE(6,*) ' *************************************** '
        WRITE(6,*) ' OAPSGG - CHAMP D ANALYSE NON DISPONIBLE '
        WRITE(6,*) ' *************************************** '
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
!_____FERMETURE DES FICHIERS
!
  500 CALL CLOSDA(2)
      IER = FSTFRM(69)
      IER = FSTFRM(70)
      IER = FSTFRM(71)
      IER = FSTFRM(73)
      CLOSE(1)
      CLOSE(72)
      CLOSE(IUGRID)
!
      JUNK = EXFIN('OAPSGG',CSTATUS,'V1.O.O')
      IF (CSTATUS .NE. 'OK') CALL ABORT
  601 FORMAT('0 AUCUN DES ITEMS SUIVANTS N EST PRESENT SUR LE',                         &
             ' FICHIER D ENTREE ', 12A4)
      STOP
      END
