      PROGRAM OAPRGG
!
      include "impnone.cdk90"
!
!AUTEUR   - C. CHARETTE  C. THIBEAULT  DEC 85 - VERSION INITIALE
!
!REVISION 1.1  C. CHARETTE  C. THIBEAULT  MAI 86 - VERSION COMPLETEE
!
!REVISION 1.2  P. SARRAZIN  M. VALIN   JUIN 86
!              CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
!              NIVEAUX ET ITEMS VERIFICATION AVEC TEST CASE DE
!              C. THIBEAULT C. CHARRETTE
!              INCLURE NOMBRE DE NIVEAUX SUR LA CARTE DE CONTROLE
!
!REVISION 1.3  C. THIBEAULT - C. CHOUINARD  JUI 86
!              AJOUTE LE CODE POUR FAIRE UNE ANALYSE REGIONALE
!
!REVISION 1.4  B. BRASNETT  JUI 86
!              AJOUTER LE CODE POUR PRODUIRE UN CHAMP D'ESSAI
!              QUI SERT A L'ANALYSE DE LA PNM.
!
!REVISION 1.5  C. CHOUINARD  C. THIBEAULT  MARS 88
!              AJOUTER LE CODE POUR UTILISER LE MODELE REGIONAL EFR
!              OU AUTRES POUR PRODUIRE LES CHAMPS D'ESSAI.
!
!REVISION 1.6  C. THIBEAULT  AVRIL 91
!              DEBUT DE LA CONVERSION A UNIX
!              CONVERTIR AUX FICHIERS STANDARDS 1989
!
!REVISION 1.7  C. THIBEAULT  NOV 91
!              RAJOUTER LE PARAMETRE NPACK A GGLALO ET RRLALO
!
!REVISION 1.8  R. HOGUE JUN 92
!              REMPLACER NBITS PAR -NBITS DANS LES APPELS A
!              FSTECR QUAND CASNZ = .TRUE.
!
!OBJET    - CE PROGRAMME EST LE PRE-PROCESSEUR NECESSAIRE POUR FAIRE
!           UNE ANALYSE OBJECTIVE A PARTIR D'UN CHAMP D'ESSAI
!           DEFINIT SUR UNE GRILLE GAUSSIENNE.
!           LE PROGRAMME PREPARE D'ABORD TROIS ENSEMBLE DE CHAMPS
!           DE LAT, LONG.
!           A) LA,LO  "TRIAL" QUI CONTIENT LES LA, LO DE LA GRILLE
!              GLOBALE DES CHAMPS D'ESSAI (SI LES CHAMPS D'ESSAI SONT
!              SUR UNE GRILLE HEMISPHERIQUE A L'ENTREE, ILS SONT
!              TRANSFORMES EN CHAMPS GLOBAUX SELON LES PROPRIETES DE
!              SYMMETRIE ET D'ANTI-SYMMETRIE).
!           B) LA,LO  "CLIP" QUI CONTIENT LES LA, LO DE LA GRILLE
!              D'ANALYSE (GRILLE SUR LAQUELLE L'ANALYSE SERA PRODUITE).
!           C) LA,LO  "TARGET" QUI CONTIENT LES LA, LO DE LA GRILLE
!              GAUSSIENNE DE SORTIE (NORMALEMENT EGAL A LA GRILLE
!              D'ENTREE DES CHAMPS D'ESSAI).
!           LE PROGRAMME PREPARE AUSSI UN CHAMP "NI", "CLIP" QUI
!           CONTIENT LE NOMBRE DE POINT A ANALYSER SUR CHAQUE CERCLE
!           DE LATITUDE DE LA GRILLE D'ANALYSE DEFINIE PAR "LA",
!           "LO", "CLIP".
!           EN PLUS, LE PROGRAMME PERMET DE FAIRE UN FILTRE SPECTRAL
!           SI ON LE DESIRE POUR CHAQUE CHAMP D'ENTREE HEMISPHERIQUE
!           SEULEMENT. LA TRUNCATURE SPECTRAL EST OPTIONNELLE.
!                     TRUNC = T ---> TRUNCATURE TRIANGULAIRE
!                                    (DETERMINEE PAR LES DIMENSIONS
!                                    DE LA GRILLE).
!                     TRUNC = R ---> TRUNCATURE RHOMBOIDALE
!                                    (POUR L'INSTANT FIXEE A IR = 31
!                                    ET S'APPLIQUE A UNE GRILLE 96 X 32)
!         - CETTE PARTIE DU PROGRAMME EST BASEE SUR LE PROGRAMME SPECFIL
!           ECRIT PAR D. SHANTZ.
!         - LES NIVEAUX FILTRES SONT LES NIVEAUX "LV" DU FICHIER DE
!           STATISTIQUES.
!           LES FACTEURS DE FILTRE SONT AUSSI LUS DU FICHIER DE
!           STATISTIQUES.
!         - REV. 1.5
!           A) LA-LO DE LA GRILLE DES CHAMPS D'ESSAI "Z", "U" OU "N" (TRIAL)
!           B) LA-LO DE LA GRILLE DE TRAVAIL (CLIP) DOIT ETRE LA MEME
!              QUE CELLE DU TRIAL
!           C) LA-LO DE LA GRILLE DE SORTIE (TARGET) DOIT ETRE LA MEME
!              QUE LES GRILLES ENTREE ET TRAVAIL.
!         - REVISED BY B. BRASNETT MAR. 96
!           WRITE LIST OF WORKING GRID LATS AND LONGS TO A FORTRAN
!           UNFORMATTED SEQUENTIAL FILE INSTEAD OF AMTRIL. THIS ALLOWS
!           GLOBAL GRIDS OF MORE THAN 65536 POINTS
!
!USAGE    -
            CHARACTER *9   LIST(15)
            CHARACTER *128 DEF1(15), DEF2(15)
!ARGUMENTS-
!           L       - SORTIE SUR IMPRIMANTE                 (OUTPUT)
!           IMTRIL  - CHAMP D'ESSAI                         (STD)
!           AMTRIL  - CHAMP D'ESSAI FILTRE                  (STD)
!           IMCOV   - CHAMP DE STATISTIQUES                 (STD)
!           FILTRE  - FILTRE SPECTRAL, OUI = ON VEUT UN FILTRE
!                                      NON = PAS DE FILTRE
!           CLIP    - GRILLE DE TRAVAIL REDUITE (OUI)
!           TARGET  - GRILLE DE SORTIE
!           TRUNC   - TRUNCATURE, T = TRUNCATURE TRIANGULAIRE
!                                 R = TRUNCATURE RHOMBOIDALE
!           NHR     - LONGUEUR DE LA PREVISION
!           QAPPLIC - APPLICATION PN-PNM,TSFC
!           NIVEAU  - NOMBRE DE NIVEAU A TRAITER EN MEME TEMPS
!           HUMIDE  - OUI - T-TD PRESENT  NON- T-TD ABSENT
      include "oalib.cdk90"
!
!REF:     - POUR LE FILTRE SPECTRAL
!           1. REPRESENTATION OF THE EARTH TOPOGRAPHY USING SPHERICAL
!              HARMONICS.
!              B.J. HOSKINS - M.W.R. 1980, VOL. 108 P. 111-115
!
!           2. SPATIAL SMOOTHING ON THE SPHERE.
!              P.D. SARDESHMUKH AND B.J. HOSKINS -
!              M.W.R. 1984, VOL. 112 P. 2524-2529
!
!MODULES
           INTEGER  EXDB,EXFIN,FNOM,FSTECR,FSTFRM,FSTINF
           INTEGER  FSTLIR,FSTNBR,FSTOUV,FSTPRM
           EXTERNAL ABORT,CCARD,CLOSDA,EXDB,EXFIN
           EXTERNAL GGLALO,GRGG,FNOM,FRETOUR,FSTECR,FSTFRM
           EXTERNAL FSTINF,FSTLIR,FSTNBR,FSTOUV,FSTPRM
           EXTERNAL HPALLOC,HPDEALLC,OPENDA,PREPNGG,PREUAGG
           EXTERNAL PREUNGG,RRLALO,SENDMSG
           EXTERNAL DIMCAL,PREPNRG,PREUNRG,WRTLALO,BLALO
           EXTERNAL HPCHECK,GRLL
!*
!-----------------------------------------------------------------------
!
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      INTEGER ISIE(*),ISFA(*),IFLD(*),ICLIP(*),WRK(*)
      INTEGER FSTWRK(*),ILA(*),ILO(*),IREGWK(*),IREG2(*),IXX(*),IYY(*)
      REAL WFLD(*),IFLD2(*)
      POINTER(IPISIE,ISIE)
      POINTER(IPISFA,ISFA)
      POINTER(IPIFLD,IFLD)
      POINTER(IPICLIP,ICLIP)
      POINTER(IPWRK,WRK)
      POINTER(IPFSTWK,FSTWRK)
      POINTER(IPIFLD2,IFLD2)
      POINTER(IPILA,ILA)
      POINTER(IPILO,ILO)
      POINTER(IPIREGW,IREGWK)
      POINTER(IPWFLD,WFLD)
      POINTER(IPIREG2,IREG2)
      POINTER(IPIXX,IXX)
      POINTER(IPIYY,IYY)
!
      INTEGER NLATG,NKNIV,STAT
      INTEGER ILG,KHEM,ILATH,NTRUNC,NONDES
      INTEGER LEVMB(MAXLEV)
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,NBITS,LNG,NHR,NLEV,SWA,UBC
      INTEGER IER,IG1X,IGX2,IGX3,IGX4,IHOUR,NIX,IREC,ISTAT,IT
      INTEGER ITIME,IUTRL,IUCOV,IUTARG,IVALID,IXX2,JUNK,LEVX
      INTEGER DATE,DEET,IG1,IG2,IG3,IG4,IP1,IP2,IP3,IUGRID
      INTEGER NI,NJ,NK,NKX,NJX,NOUT,NX,NY,DIM
      INTEGER NPACK,NPAS,NPOSIT,EXPONT,INDXFA,LATTAR,LONTAR,ILTARH
      INTEGER INX,IERR
      REAL    DLA0,DLO0
      LOGICAL QFILT,QGG,QHEM,QHUM,QPN,QREG,QUA,QTM,QSD,QUV,QPR,QTS,QDM
      LOGICAL CASNZ,CASU,QHR,QTD,QBIAS,QTT2M,QSSS
      CHARACTER *12 CETIK,CETIKV
      CHARACTER *1 CGRTYP,CGTYP,CTYPV,CTYPVTR,CTYPBAK
      CHARACTER *4 CNOMV
      CHARACTER *4 CNOMVAR(ITEMS)
      CHARACTER *8 CSTATUS,CLIP,TARGET
!
      DATA LIST /'L.'    ,'IMTRIL.','AMTRIL.','IMCOV.','FILTRE' ,                       &
                 'CLIP'  ,'TARGET' ,'TRUNC'  ,'NHR'   ,'QAPPLIC',                       &
                 'NIVEAU','HUMIDE' ,'DATE'   ,'LATTAR','OFGRID.'/
      DATA DEF1 /'$OUT'  ,'tape69' ,'tape70' ,'tape72','OUI'     ,                      &
                 'NON'   ,'NORD'   ,'T'      ,'6'     ,'PN'      ,                      &
                 '1'     ,'OUI'    , 'NON'   ,'00'    ,'tape73'/
      DATA DEF2 /'$OUT'  ,'tape69' ,'tape70' ,'tape72','OUI'     ,                      &
                 'NON'   ,'NORD'   ,'T'      ,'6'     ,'UA'      ,                      &
                 '1'     ,'OUI'    , 'NON'   ,'00'    ,'tape73'/
!
      DATA NPACK   / -32 /
      DATA IUTRL,IUTARG,IUCOV,IUGRID / 69, 70, 72, 73 /
      DATA CNOMVAR / 'UU', 'VV', 'GZ', 'TT', 'ES'/
      DATA CTYPV, CGRTYP / 'A', 'G' /
      DATA CTYPVTR / 'P' /
!
!
!___GATHER PARAMETERS AND OPEN FILES
!
      CSTATUS = 'OK'
      ISTAT   = 1
      NPOSIT = 1
      CALL CCARD(LIST,DEF1,DEF2,15,NPOSIT)
!
      JUNK = EXDB('sfc.oaprgg',VERSION,DEF2(13))
      READ(DEF2(13),*,IOSTAT=STAT) JUNK
      IER = FNOM(6,DEF2(1),'SEQ+R/W',0)
      IER = FNOM(IUTRL,DEF2(2),'RND+R/O',0)
      IER = FNOM(IUTARG,DEF2(3),'RND+APPEND',0)
      IER = FNOM(IUCOV,DEF2(4),'RND+R/O',0)
      IER = FSTOUV (IUTRL,'RND')
      IER = FSTOUV (IUTARG,'RND')
      IER = FSTOUV (IUCOV,'RND')
      OPEN(UNIT=IUGRID,FILE=DEF2(15),ACCESS='SEQUENTIAL',                               &
           STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)
!
      QFILT = .TRUE.
      IF (DEF2(5) .EQ. 'NON') QFILT = .FALSE.
!
      QHUM = .TRUE.
      IF (DEF2(12) .EQ. 'NON') QHUM = .FALSE.
      CLIP   = DEF2(6)
      TARGET = DEF2(7)
!
      IF (QFILT) THEN
        IF (DEF2(8) .EQ. 'R') THEN
          NTRUNC = 1
        ELSE IF (DEF2(8) .EQ. 'T') THEN
          NTRUNC = 2
        ELSE
          CALL SENDMSG('OA','OAPRGG-TRONCATURE NON VALIDE',1,'NON')
          WRITE(6,*) 'TRUNC',DEF2(8),' DOIT ETRE R OU T'
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
      ENDIF
!
      READ(DEF2(9),'(I8)') NHR
!
!_____LAT-LON OF THE TARGET GRID - LATTAR
!
      READ(DEF2(14),'(I8)') LATTAR
      QTM = .FALSE.
      QUA = .FALSE.
      QPN = .FALSE.
      QSD = .FALSE.
      QUV = .FALSE.
      QPR = .FALSE.
      QTS = .FALSE.
      QDM = .FALSE.
      QHR = .FALSE.
      QTD = .FALSE.
      QTT2M = .FALSE.
      QSSS = .FALSE.
      QBIAS = .FALSE.
      IF (DEF2(10) .EQ. 'UA') THEN
        QUA = .TRUE.
      ELSE
        IF (DEF2(10) .EQ. 'PN') THEN
          QPN = .TRUE.
        ELSE
          IF (DEF2(10) .EQ. 'TM') THEN
            QTM = .TRUE.
            CNOMVAR(4) = 'TM'
          ELSE
            IF (DEF2(10) .EQ. 'SD') THEN
              QSD = .TRUE.
              CNOMVAR(ITEMH) = 'SD'
            ELSE
              IF (DEF2(10) .EQ. 'UV') THEN
                QUV = .TRUE.
                CNOMVAR(ITEMH) = 'UV'
              ELSE
                IF (DEF2(10) .EQ. 'PR') THEN
                  QPR = .TRUE.
                  CNOMVAR(ITEMH) = 'PR'
                ELSE
                  IF (DEF2(10) .EQ. 'TS') THEN
                    QTS = .TRUE.
                    CNOMVAR(4) = 'TT'
                  ELSE
                    IF (DEF2(10) .EQ. 'DM') THEN
                      QDM = .TRUE.
                      CNOMVAR(ITEMH) = 'DM'
                    ELSE
                      IF (DEF2(10) .EQ. 'HR') THEN
                        QHR = .TRUE.
                        CNOMVAR(ITEMH) = 'HR'
                      ELSE
                        IF (DEF2(10) .EQ. 'BIAS') THEN
                          QBIAS = .TRUE.
                          CNOMVAR(4) = 'BIAS'
                        ELSE
                          IF (DEF2(10) .EQ. 'TD') THEN
                            QTD = .TRUE.
                            CNOMVAR(ITEMH) = 'TD'
                          ELSE
                            IF (DEF2(10) .EQ. 'TT2M') THEN
                              QTT2M = .TRUE.
                              CNOMVAR(ITEMT) = 'TT'
                              CNOMVAR(ITEMH) = 'TD'
                            ELSE
                              IF (DEF2(10) .EQ. 'SSSA') THEN
                                QSSS = .TRUE.
                                CNOMVAR(ITEMT) = 'SSSA'
                              ELSE
                                CALL SENDMSG('OA',                                      &
                                             'APPLICATION NON VALIDE',1,                &
                                             'NON')
                                WRITE(6,600) DEF2(10)
 600                            FORMAT(' QAPPLIC:',A8,                                  &
                                 ' MUST BE UA,PN,TM,PR,DM,SD,TS,HR,TD,'                 &
                                 'TT2M, SSSA OR BIAS')
                                CSTATUS = 'ABORT'
                                GO TO 500
                              ENDIF
                            ENDIF
                          ENDIF
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
!
      READ (DEF2(11),'(I8)',ERR=10) NKNIV
   10 CONTINUE
!
!_____REGARDE SI CE SONT DES ANALYSES
!
      DO 20 IT = 1,ITEMS
        IREC = FSTINF (IUTRL,NIX,NJX,NKX,-1,' ',-1,                                     &
                       0,-1,CTYPV,CNOMVAR(IT))
        IF (IREC.GE.0) GO TO 40
   20 CONTINUE
!
!_____REGARDE SI CE SONT DES PREVISIONS
!
      DO 30 IT = 1,ITEMS
        IREC = FSTINF (IUTRL,NIX,NJX,NKX,-1,' ',-1,                                     &
                       NHR,-1,CTYPVTR,CNOMVAR(IT))
        IF (IREC.GE.0) GO TO 40
   30 CONTINUE
!
!_____FICHIER VIDE, ON TERMINE
!
      WRITE (6,610)
      CSTATUS = 'ABORT'
      GO TO 500
   40 CONTINUE
!
      IER = FSTPRM (IREC,ITIME,IVALID,NPAS,NIX,NJX,NKX,NBITS,DTYP,                      &
                    LEVX,IHOUR,IXX2,CTYPV,CNOMV,CETIK,CGRTYP,IG1X,                      &
                    IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
!_____VA CHERCHER LA LISTE DE NIVEAUX EN SE SERVANT DE ETIK, 'K', 'LV'
!
      IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','LV')
      IF (IREC .LT. 0) THEN
        CALL SENDMSG('OA','OAPRGG-CHAMP DESIRE NON DISPONIBLE',1,'NON')
        WRITE(6,*) ' OAPRGG-ETIK-K-LV'
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
      IREC = FSTLIR(LEVMB,IUCOV,NLEV,NJ,NK,-1,' ',-1,-1,-1,'K','LV')
      IF(NKNIV.EQ.0) NKNIV=NLEV
!
!_____EMBRANCHEMENT REGIONAL OU HEMISPHERIQUE
!
      IF (CGRTYP .EQ. 'G' .OR. CGRTYP .EQ. 'B') THEN
        QHEM = .TRUE.
        QREG = .FALSE.
      ELSE IF(CGRTYP.EQ.'N' .OR. CGRTYP.EQ.'Z' .OR. CGRTYP .EQ. 'U') THEN
        QHEM = .FALSE.
        QREG = .TRUE.
      ELSE
        WRITE(6,613)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
      IF (QHEM) THEN     !  CAS HEMISPHERIQUE OU GLOBAL A L'ENTREE
        KHEM = IG1X
        IF (KHEM.EQ.0) THEN
          NLATG = NJX
          ILATH = NJX/2
          DLA0 = 180./FLOAT(NJX-1)
          DLO0 = 360./FLOAT(NIX-1)
        ELSE
          NLATG = NJX*2
          ILATH = NJX
        ENDIF
!
!_______TROUVE LA SORTE DE GRILLE DESIREE
!
        QGG = FSTINF(IUTARG,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA').LT.0 .OR.                &
              FSTINF(IUTARG,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LO').LT.0
!
!_______DEFINE GAUSSIAN GRIDS
!
	CALL HPALLOC(IPIFLD,NIX*NJX*2*NKNIV,IERR,1)
        IF (QPN) CALL HPALLOC(IPIFLD2,NIX*NLATG*3,IERR,1)
        IF (QTM .OR. QSD .OR. QUV .OR. QPR .OR. QTS .OR. QBIAS .OR.                     &
            QSSS)                                                                       &
        CALL HPALLOC(IPIFLD2,NIX*NLATG*2,IERR,1)
	CALL HPALLOC(IPFSTWK,NIX*NLATG+200,IERR,1)
	CALL HPALLOC(IPWRK,3*NLATG,IERR,1)
!
!_______COMPUTE LATITUDES AND LONGITUDES (GLOBAL)
!
        IF (CGRTYP .EQ. 'G') THEN
          CALL GRGG(IFLD2,IFLD2(1+NIX*NLATG),NIX,NLATG,WRK,0)
        ELSE
          CALL GRLL(IFLD2,IFLD2(1+NIX*NLATG),NIX,NLATG,-90.,0.,DLA0,                    &
                    DLO0)
        ENDIF
!
        IER = FSTECR(IFLD2,FSTWRK,NPACK,IUTARG,0,0,0,NIX,                               &
                     NLATG,1,0,0,0,'C','LA','TRIAL',CGRTYP,0,0,0,0,                     &
                     1,.TRUE.)
        IER = FSTECR(IFLD2(1+NIX*NLATG),FSTWRK,NPACK,                                   &
                     IUTARG,0,0,0,NIX,NLATG,1,0,0,0,'C','LO','TRIAL',                   &
                     CGRTYP,0,0,0,0,1,.TRUE.)
!
        IF (QGG) THEN
          IF (CGRTYP .EQ. 'B') THEN
            IF(LATTAR .EQ. 0) LATTAR = NLATG
            LONTAR= 2*(LATTAR-1) + 1
            ILTARH = LATTAR/2
            CALL HPALLOC(IPWFLD,2*(NIX/2 + 1)*(NIX/2 + 1),IERR,1)
            CALL HPALLOC(IPICLIP,NLATG,IERR,1)
            CALL BLALO(IUTARG,LATTAR,ILTARH,LONTAR,KHEM,ISTAT,                          &
                       ICLIP,CLIP,TARGET,WRK,IFLD2,WFLD,WRK(1 + LATTAR),                &
                       FSTWRK,NPACK,DLA0,DLO0,IUGRID)
            CALL HPDEALLC(IPWFLD,IERR,1)
            CALL HPDEALLC(IPICLIP,IERR,1)
            IF (ISTAT .EQ. 0) THEN
              CSTATUS = 'ABORT'
              GO TO 500
            ENDIF
          ENDIF
          IF (CGRTYP .EQ. 'G') THEN
!
!___________ON APPELLE GGLALO AVEC LES PARAMETRES DE LA GRILLE TARGET
!                        (LONTAR ET LATTAR)
!           SI LATTAR .EQ. ZERO, LATTAR EST EGAL AU NOMBRE DE LATITUDE GLOBAL
!           DE LA GRILLE DU CHAMP D'ESSAI
!
            IF(LATTAR .EQ. 0) LATTAR = NLATG
!
            LONTAR= 2*LATTAR
            ILTARH = LATTAR/2
            CALL HPALLOC(IPWFLD,2*(NIX/2 + 1)*(NIX/2 + 1),IERR,1)
            CALL HPALLOC(IPICLIP,NLATG,IERR,1)
            CALL GGLALO(IUTARG,LATTAR,ILTARH,LONTAR,KHEM,ISTAT,                         &
                      ICLIP,CLIP,TARGET,WRK,IFLD2,WFLD,WRK(1 + LATTAR),                 &
                      FSTWRK,NPACK,IUGRID)
            CALL HPDEALLC(IPWFLD,IERR,1)
            CALL HPDEALLC(IPICLIP,IERR,1)
            IF (ISTAT .EQ. 0) THEN
              CSTATUS = 'ABORT'
              GO TO 500
            ENDIF
          ENDIF
        ELSE           ! ENTREE GAUSSIENNE, TRAVAIL ET SORTIE REGIONALE
!
          CALL RRLALO(IUTARG,IFLD2,NIX,NLATG,ISTAT,FSTWRK)
          IF(ISTAT .EQ. 0) THEN
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
        ENDIF
!
!_______LIRE LES FACTEURS DU FICHIER DE STATISTIQUES
!
        IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','FA')
        CALL HPALLOC(IPISFA,NI*NJ*NK,IERR,1)
        IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','IE')
        CALL HPALLOC(IPISIE,NI*NJ*NK,IERR,1)
        IF (QFILT) THEN
          IREC = FSTLIR(ISFA,IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,                            &
                        'K','FA')
          IREC = FSTLIR(ISIE,IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,                            &
                        'K','IE')
          ILG = NIX
          NONDES = -1
!
!-----------------------------------------------------------------------
!
          WRITE (6,620) ITIME,NIX,NJX,IHOUR,CTYPV,CETIK
        ENDIF
!
!_______IF (QFILT) FILTER TRIAL FIELDS.  ALSO IF TRIAL FIELDS ARE
!       HEMISPHERIC, EXPAND TO GLOBAL USING SYMMETRIE AND
!       ANTISYMMETRIE PROPERTIES.
!
        IF (QPN) CALL PREPNGG(IFLD,ISFA,ISIE,IUTRL,                                     &
                              IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,                  &
                              NHR,NPACK,CNOMVAR,CTYPV,LEVMB,QFILT,                      &
                              FSTWRK,NONDES,NTRUNC)
!
        IF (QTM) THEN
          INDXFA = 1 + (2*NLEV)
          EXPONT = ISIE(1 + 2*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,                                  &
                       IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,                     &
                       NPACK,CTYPV,LEVMB,QFILT,'TM  ','TM  ',                           &
                       FSTWRK,NONDES,NTRUNC,0)
        ENDIF
        IF (QSSS) THEN
          INDXFA = 1 + (2*NLEV)
          EXPONT = ISIE(1 + 2*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,                                  &
                       IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,                     &
                       NPACK,CTYPV,LEVMB,QFILT,'SSSA','SSSA',                           &
                       FSTWRK,NONDES,NTRUNC,0)
        ENDIF
        IF (QBIAS) THEN
          INDXFA = 1 + (2*NLEV)
          EXPONT = ISIE(1 + 2*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,                                  &
                       IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,                     &
                       NPACK,CTYPV,LEVMB,QFILT,'BIAS','BIAS',                           &
                       FSTWRK,NONDES,NTRUNC,0)
        ENDIF
        IF (QSD) THEN
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'SD  ','SD  ',FSTWRK,NONDES,                   &
                       NTRUNC,0)
        ENDIF
        IF (QDM) THEN
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'DM  ','DM  ',FSTWRK,NONDES,                   &
                       NTRUNC,0)
        ENDIF
        IF (QHR) THEN
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          IP1 = 12000
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'HR  ','HR  ',FSTWRK,NONDES,                   &
                       NTRUNC,IP1)
        ENDIF
        IF (QTD) THEN
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          IP1 = 12000
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'TD  ','TD  ',FSTWRK,NONDES,                   &
                       NTRUNC,IP1)
        ENDIF
        IF (QTT2M) THEN
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          IP1 = 12000
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'TD  ','TD  ',FSTWRK,NONDES,                   &
                       NTRUNC,IP1)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'TT  ','TT2M',FSTWRK,NONDES,                   &
                       NTRUNC,IP1)
        ENDIF
        IF (QUV) THEN
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'UV  ','UV  ',FSTWRK,NONDES,                   &
                       NTRUNC,0)
          INDXFA = 1 + (ITEMZ - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMZ - 2)*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'OP  ','OP  ',FSTWRK,NONDES,                   &
                       NTRUNC,0)
        ENDIF
        IF (QPR) THEN
          QFILT = .FALSE.
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'PR  ','PR  ',FSTWRK,NONDES,                   &
                       NTRUNC,0)
        ENDIF
        IF (QTS) THEN
          QFILT = .FALSE.
          INDXFA = 1 + (ITEMH - 2)*NLEV
          EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
          IP1 = 12000
          CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,                           &
                       NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,                      &
                       CTYPV,LEVMB,QFILT,'TT  ','TS  ',FSTWRK,NONDES,                   &
                       NTRUNC,IP1)
        ENDIF
        IF (ISTAT .EQ. 0) THEN
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
        IF(QFILT) THEN
          CALL HPDEALLC(IPISFA,IERR,1)
          CALL HPDEALLC(IPISIE,IERR,1)
        ENDIF
        CALL HPDEALLC(IPIFLD2,IERR,1)
        CALL HPDEALLC(IPWRK,IERR,1)
        CALL HPDEALLC(IPIFLD,IERR,1)
        CALL HPDEALLC(IPFSTWK,IERR,1)
!
      ELSE     ! CAS REGIONAL BRANCHE ENTREE / TRAVAIL SORTIE REGIONALE
       CASNZ= FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^^').GE.0                      &
        .OR.   FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','>>').GE.0
        IREC = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','LA')
       CASU = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^>') .GE.0                       
!
        IF(CASNZ) THEN
          IREC = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','>>')
          IREC = FSTINF(IUTRL,INX,NY,NK,-1,' ',-1,-1,-1,' ','^^')
          CTYPBAK = CTYPV
          DIM = NX*NY*NK
          CALL HPALLOC(IPILA,DIM,IERR,1)
          CALL HPALLOC(IPILO,DIM,IERR,1)
          CALL HPALLOC(IPIREGW,DIM+200,IERR,1)
          CALL HPALLOC(IPIREG2,DIM+200,IERR,1)
          CALL HPALLOC(IPIXX,NX,IERR,1)
          CALL HPALLOC(IPIYY,NY,IERR,1)
          IF (QPR) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                   &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'PR  ')
          IF (QTD) THEN
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                          &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'TD  ')
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                          &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'TT2M')
          ENDIF
          IF (QTT2M) THEN
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                          &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'TD  ')
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                          &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'TT2M')
          ENDIF
          IF (QTM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                   &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'TM  ')
          IF (QTS) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                   &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'TS  ')
          IF (QSD) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                   &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'SD  ')
          IF (QDM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                   &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK,'DM  ')
          IF (QHR) CALL PREHRRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY,                   &
                                NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                     &
                                LEVMB,IREGWK)
!
          IF (QPN) CALL PREPNRG(ILA,IUTRL,IUTARG,NX,NY,NLEV,ISTAT,                      &
                                CETIK,NHR,NPACK,CTYPBAK,LEVMB,IREGWK)
          IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^^')
          IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                        &
                        IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                           &
                        IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          PRINT*,' NBITS ',NBITS
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRIAL',                  &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL',                &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TARGET',                 &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,                                          &
                        ' ',-1,-1,-1,' ','>>')
          IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                        &
                        IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                           &
                        IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          PRINT*,' NBITS ',NBITS
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRIAL',                  &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL',                &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TARGET',                 &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        ELSEIF (CASU) THEN
          IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA')
          IF (IREC .LT. 0) THEN
            ISTAT=0
            CALL SENDMSG('OAPRGG','FIELD LA NOT AVAILABLE',1,'NON')
            WRITE(6,630)
 630        FORMAT(' NO LA FIELD FOUND. ABORTING.')
            CSTATUS = 'ABORT'
            GO TO 500
          ELSE
!
            DIM = NI*NJ*NK
            CALL HPALLOC(IPILA,DIM,IERR,1)
            CALL HPALLOC(IPILO,DIM,IERR,1)
            IREC = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^>')
            DIM = NX*NY*NK
            CTYPBAK = CTYPV
            CALL HPALLOC(IPIREGW,DIM+200,IERR,1)
            CALL HPALLOC(IPIREG2,DIM+200,IERR,1)
            CALL HPALLOC(IPIXX,DIM,IERR,1)
            CALL HPALLOC(IPIYY,DIM,IERR,1)
            IF (QPR) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                 &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'PR  ')
            IF (QTD) THEN
              CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                        &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'TD  ')
              CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                        &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'TT2M')
            ENDIF
            IF (QTT2M) THEN
              CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                        &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'TD  ')
              CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                        &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'TT2M')
            ENDIF
            IF (QTM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                 &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'TM  ')
            IF (QTS) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                 &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'TS  ')
            IF (QSD) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                 &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'SD  ')
            IF (QDM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                 &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK,'DM  ')
            IF (QHR) CALL PREHRRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,                 &
                                  NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,                   &
                                  LEVMB,IREGWK)
!
            IF (QPN) CALL PREPNRG(ILA,IUTRL,IUTARG,NI,NJ,NLEV,ISTAT,                    &
                                  CETIK,NHR,NPACK,CTYPBAK,LEVMB,IREGWK)
            IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^>')
            IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                      &
                          IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                         &
                          IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
            PRINT*,' NBITS ',NBITS
            IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                           &
                          NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRIAL',                &
                          CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
            IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                           &
                          NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL',              &
                          CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
            IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                           &
                          NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TARGET',               &
                          CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          ENDIF
        ELSE
          WRITE(6,*)'LES RECORDS >> ET ^^ OU ^> MANQUENT '
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
!
        IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','LA')
        IF (IREC.GE.0) THEN
          IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                        &
                        IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                           &
                        IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          PRINT*,' NBITS ',NBITS
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRIAL',                    &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',                  &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TARGET',                   &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
!
        ELSE
          WRITE(6,*)'LES RECORDS LA ET/OU LO SONT MANQUANTS'
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
        IREC = FSTLIR(ILO,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','LO')
        IF (IREC.GE.0) THEN
          IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                        &
                        IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                           &
                        IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          PRINT*,' NBITS ',NBITS
          IER = FSTECR (ILO,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRIAL',                    &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILO,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',                  &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILO,IREGWK,-NBITS,IUTARG,DATE,DEET,                             &
                        NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TARGET',                   &
                        CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        ELSE
          WRITE(6,*)'LES RECORDS LA ET/OU LO SONT MANQUANTS'
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
        CALL HPALLOC(IPICLIP,NX,IERR,1)
        CALL WRTLALO(ILA,ILO,NX,NY,ICLIP,IUGRID,CGTYP)
!
!        IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','2G')
!        IF (IREC.GE.0) THEN
!          IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,
!     1                  IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,
!     2                  IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!	  PRINT*,' NBITS ',NBITS
!          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,
!     1                  NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRIAL',
!     2                  CGTYP,IG1,IG2,IG3,IG4,DTYP,.TRUE.)
!          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,
!     1                  NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',
!     2                  CGTYP,IG1,IG2,IG3,IG4,DTYP,.TRUE.)
!          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,
!     1                  NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TARGET',
!     2                  CGTYP,IG1,IG2,IG3,IG4,DTYP,.TRUE.)
!        ELSE
!          WRITE(6,*)'LE RECORD 2G EST MANQUANT'
!          CSTATUS = 'ABORT'
!          GO TO 500
!        ENDIF
!
        CALL HPDEALLC(IPIREGW,IERR,1)
        CALL HPDEALLC(IPICLIP,IERR,1)
        CALL HPDEALLC(IPILA,IERR,1)
        CALL HPDEALLC(IPILO,IERR,1)
      ENDIF
!
  500 CONTINUE
      IER = FSTFRM (IUTRL)
      IER = FSTFRM (IUTARG)
      CLOSE(IUGRID)
!
      NOUT = FSTNBR (IUTARG)
      WRITE (6,650) NOUT
!
!_____END OF JOB, CLOSE ALL FILES
!
      JUNK = EXFIN('OAPRGG',CSTATUS,'UPAIR-OA')
      IF (CSTATUS .NE. 'OK') CALL ABORT
!
      STOP
  610 FORMAT (' WARNING, NO FIELDS FOUND OF CORRECT TYPE AND VALID TIME,                &
       PROGRAM ABORTS.')
  611 FORMAT(' ATTENTION - LATITUDE MANQUANTE SUR LE tape4 ')
  612 FORMAT(' ATTENTION - LONGITUDE MANQUANTE SUR LE tape 4 ')
  613 FORMAT(' ATTENTION - TYPE DE GRILLE INCONNU ')
  620 FORMAT (' FILTER FILE FOR DATE  ',I10.9,' DIMENSIONS ',2I5,                       &
              ' FORECAST LENGTH ',I4,' FILE TYPE ',3X,A1,3X,A10)
  650 FORMAT (' THERE ARE ',I4,' RECORDS ON THE OUTPUT FILE.')
      END
