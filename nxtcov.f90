      subroutine nxtcov(LISTNR,NLEVR,CETIKET,ICOVS,ICOVM,ISTAT,                         &
                        CLOGKEY,QBIAS)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER ICOVS,ICOVM,ISTAT,NLEVR
      INTEGER LISTNR(MAXLEV)
      LOGICAL QBIAS
      CHARACTER *8  CLOGKEY
      CHARACTER *12 CETIKET
!
!AUTEUR   - C CHARETTE  RPN  DEC 88
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!OBJET    - EXTRAIT LES STATISTIQUES ET LES COEFFICIENTS
!           ASSOCIES AU MODELE DEFINI DANS 'CETIKET'.
!         - EN CAS DE PROBLEME UTILISE LES STATISTIQUES DE SOUTIEN.
!         - IMPRIME DIVERS MESSAGES D'ERREUR.
!
      include "oalib.cdk90"
!
!LANGAGE  - FORTRAN 77
!
!ARGUMENTS
!  E/S    - LISTNR  - LISTE DE NIVEAUX DE RESIDUS OU DE
!                     STATISTIQUES SELON LE CAS
!  E/S    - NLEVR   - NOMBRE DE NIVEAUX DE RESIDUS OU DE
!                     STATISTIQUES SELON LE CAS
!   E     - CETIKET - ETIKET DU MODELE DONT LES STATISTIQUES
!                     SONT DESIREES.
!   E     - ICOVS   - UNITE DU FICHIER SEQ A ECRIRE
!   E     - ICOVM   - UNITE DU FICHIER STD A LIRE
!   S     - ISTAT   - INDICATEUR D'ERREUR FATALE (0 = ERREUR)
!   E     - CLOGKEY - INDICATEUR POUR MESSAGES AU CONTOLEUR DE PASSES
!                                             (-1= OK)
!   E     - QBIAS   - CLE LOGIQUE, .TRUE.  =
!                                  .FALSE. =
!
!MODULES
            INTEGER  FSTINF
            EXTERNAL COMPRS,FSTINF,INCDATR
            EXTERNAL OAPREN,SENDMSG
!
!NOTE     - SI NLEVR=0, NLEVR EST MIS EGAL A NOMBRE DE NIVEAUX
!           DE STATISTIQUES LU DU FICHIER ICOVM. EN PLUS LA LISTE
!           DES NIVEAUX LUS EST COPIEE DANS LISTNR.
!*
!-----------------------------------------------------------------------
!
      INTEGER NCONH, NLEV,  NLBAND, NSYMTX
      INTEGER INDTP,MEM,NSYMTR,NLVRSQR
      INTEGER IREC,DATE,DEET,NPAS,NI,NJ,NK
      INTEGER IG1,IG2,IG3,IG4
      INTEGER ISTMPS
      INTEGER I, J, K, MNS, MMR, IT
      INTEGER IDTYP(MAXIDTP)
      INTEGER LIST(MAXLEV),LISTNS(MAXLEV)
      INTEGER IERR,NHRS,DIMEN,LLL
      real *8 xnhrs
      REAL    INDB1(*), INDB2(*)
      POINTER (IPINDB1,INDB1)
      POINTER (IPINDB2,INDB2)
      LOGICAL QPRESEN
      CHARACTER *1 CGRTYP
      CHARACTER *4 CIT4(ITEMS4),CIT5(ITEMS),CZTTH(2)
      CHARACTER *40 MSG1,MSG2
      EXTERNAL HPALLOC,HPDEALLC
      DATA IDTYP /1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,                      &
                  20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,                      &
                  36,37,38,39,40,41,42,43,44,45,46,47/
      DATA CIT4   / 'UU' , 'GZ' , 'TT' , 'ES' /
      DATA CIT5   / 'UU' , 'VV' , 'GZ' , 'TT' , 'ES' /
      DATA CZTTH  / 'ZT' , 'TH' /
!
!------------------------------------------------------------------
!
      MSG1='STATISTICS MISSING - NO BACKUP'
      MSG2='STATISTICS BAD OR MISSING - BCKUP USED'
!
      ISTAT =-1
!
!_____INITIALISE LIST
!
      DO 10 I=1,MAXLEV
        LIST(I)=-1
   10 CONTINUE
!****************************************************************
!
!_____OBTENIR NLEV, NLBAND DU CHAMP 'GZ','H'
!
      IREC = FSTINF(ICOVM,NI,NJ,NK,-1,CETIKET,-1,-1,IDTYP(1),'H','GZ')
!
      IF(IREC.LT.0)  THEN
          ISTAT=0
          WRITE(6,*)'DE NXTCOV - CHAMP  GZ, H -MANQUE  '
          CALL SENDMSG('OA','NXTCOV-PROBLEME FICHIER DE STATISTIQUES',                  &
                       1,CLOGKEY)
          RETURN
      ENDIF
!
      NLEV  =NI
      NLBAND=NJ
      NCONH =NK
      NSYMTX=NLEV*(NLEV+1)/2
      MEM   =MAX(NSYMTX*NLBAND*ITEMS4,NLEV*NLEV*NLBAND*ITEMS2)
      CALL HPALLOC(IPINDB1,MEM,IERR,1)
      CALL HPALLOC(IPINDB2,MEM,IERR,1)
!
!****************************************************************
!
!_____OBTENIR LA LISTE DE NIVEAU DE STATS
!
      DATE=-1
      CALL OAPREN(LISTNS,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,                         &
                  CETIKET,-1,-1,IDTYP(1),'K','LV  ',CGRTYP,                             &
                  IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN)THEN
        ISTAT=0
        WRITE(6,*)'DE NXTCOV - LISTE DE NIVEAUX DE STATS MANQUE-AVORTER'
        RETURN
      ENDIF
!
      NHRS = (DEET*NPAS)/3600
      XNHRS = NHRS
      CALL INCDATR(ISTMPS,DATE,XNHRS)
!
      WRITE(6,640)
      WRITE(6,641) CETIKET,ISTMPS
      WRITE(6,642) NLEV,NLBAND
!
!_____PROCESSING DES NIVEAUX
!
      IF(NLEVR.EQ.0)THEN
!
!__________NIVEAUX DE RESIDUS = NIVEAUX DE STATISTIQUES
!
           DO 20 I=1,NLEV
             LISTNR(I) = LISTNS(I)
             LIST(I)   = LISTNS(I)
   20      CONTINUE
           NLEVR=NLEV
      ELSE
!
!__________NIVEAUX DE RESIDUS = SOUS-ENS DES NIEAUX DE STATS
!
           DO 40 I=1,NLEVR
             DO 30 J=1,NLEV
               IF(LISTNR(I).EQ.LISTNS(J))THEN
                  LIST(J) = LISTNS(J)
                  GO TO 40
               ENDIF
   30        CONTINUE
!
!____________ERREUR DANS LES NIVEAUX DE RESIDUS
!
             WRITE(6,600)
             WRITE(6,630)
             WRITE(6,610)(LISTNR(K),K=1,NLEVR)
             WRITE(6,620)(LISTNS(K),K=1,NLEV)
             ISTAT=0
             RETURN
   40      CONTINUE
!
      ENDIF
!
      WRITE(6,630)
      WRITE(6,610)(LISTNR(K),K=1,NLEVR)
      WRITE(6,620)(LISTNS(K),K=1,NLEV)
!
!_____ECRIRE NLEVR,NLBAND,ISTMPS, NCONH SUR ICOVS
!
      WRITE(ICOVS) NLEVR,NLBAND,ISTMPS,NCONH
!
      NSYMTR=NLEVR*(NLEVR+1)/2
      NLVRSQR=NLEVR*NLEVR
!****************************************************************
!
!_____LIRE NOMBRE DE STATIONS UTILISEES/BANDE/ITEM OU PAIRES D'ITEMS
!
!     AUTO COVARIANCES
!
      INDTP = 1
      DO 60 IT=1,ITEMS4  ! LOOP SUR (UU-GZ-TT-ES)
        DATE=ISTMPS
        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,                 &
                    CETIKET,-1,-1,IDTYP(1),'N',CIT4(IT),CGRTYP,                         &
                    IG1,IG2,IG3,IG4)
!
        IF(.NOT.QPRESEN)THEN
          MNS=NSYMTR*NLBAND*ITEMS4
          WRITE(6,*)'DE NXTCOV - NOMBRE DE STATIONS MANQUE-MIS A ZERO'
          CALL SENDMSG('OA',MSG2,2,CLOGKEY)
          DO 50 I=1,MNS
            INDB1(INDTP+I-1)=0.0
   50     CONTINUE
          NJ = NLBAND
          GO TO 70
        ENDIF
!
        INDTP = INDTP + NI*NJ*NK
   60 CONTINUE
!
!_____ECRIRE LE NOMBRE MOYEN DE STATIONS POUR STATISTIQUES (UU,GZ,TT,ES)
!
   70 CALL COMPRS(INDB1,NI,INDB1,NSYMTR,NJ,                                             &
                  ITEMS4,LIST,NLEV,ICOVS,1)
!
!_____AUTO COVARIANCES
!
      INDTP = 1
      DO 90 IT=1,ITEMS2    ! LOOP SUR (ZT-TH)
        DATE=ISTMPS
!        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,
!     1              CETIKET,-1,-1,IDTYP(1),'N',CZTTH(IT),CGRTYP,
!     2              IG1,IG2,IG3,IG4)
!        IF(.NOT.QPRESEN)THEN
          MNS=NLVRSQR*NLBAND*ITEMS2
!          WRITE(6,*)'DE NXTCOV - NOMBRE DE STATIONS MANQUE-MIS A ZERO'
!          CALL SENDMSG('OA',MSG2,2,CLOGKEY)
          DO 80 I=1,MNS
            INDB1(INDTP+I-1)=0.0
   80     CONTINUE
          NJ = NLBAND
          GO TO 100
!        ENDIF
!        INDTP = INDTP + NI*NJ*NK
   90 CONTINUE
!
!_____ECRIRE LE NOMBRE MOYEN DE STATIONS POUR STATISTIQUES (ZT,TH)
!
  100 CALL COMPRS(INDB1,NI,INDB1,NLVRSQR,                                               &
                  NJ,ITEMS2,LIST,NLEV,ICOVS,2)
!
!****************************************************************
!
!_____LIRE LES COEFFICIENTS HORIZONTAUX
!
      DATE = ISTMPS
      CALL OAPREN(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,                          &
                  CETIKET,-1,-1,IDTYP(1),'H',CIT4(1),CGRTYP,                            &
                  IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN) THEN
        ISTAT=0
        WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
        CALL SENDMSG('OA',MSG1,1,CLOGKEY)
        RETURN
      ENDIF
!
      CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,                                           &
                  LIST,NLEV,ICOVS,0)
!
      DATE = ISTMPS
      CALL OAPREN(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,                          &
                  CETIKET,-1,-1,IDTYP(1),'H',CIT4(2),CGRTYP,                            &
                  IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN) THEN
        ISTAT=0
        WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
        CALL SENDMSG('OA',MSG1,1,CLOGKEY)
        RETURN
      ENDIF
!
      CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,                                           &
                  LIST,NLEV,ICOVS,0)
!
      DATE = ISTMPS
      CALL OAPREN(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,                          &
                  CETIKET,-1,-1,IDTYP(1),'H',CIT4(3),CGRTYP,                            &
                  IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN) THEN
        ISTAT=0
        WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
        CALL SENDMSG('OA',MSG1,1,CLOGKEY)
        RETURN
      ENDIF
!
      CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,                                           &
                  LIST,NLEV,ICOVS,0)
      DATE = ISTMPS
      CALL OAPREN(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,                               &
                  NPAS,CETIKET,-1,-1,IDTYP(1),'H',CIT4(4),CGRTYP,                       &
                  IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN) THEN
        ISTAT=0
        WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
        CALL SENDMSG('OA',MSG1,1,CLOGKEY)
        RETURN
      ENDIF
!
      CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,                                           &
                  LIST,NLEV,ICOVS,0)
!
!****************************************************************
!
!_____LIRE LES ERREURS DE PREVISION MOYENNES (BIAS)
!
      INDTP = 1
      DO 120 IT=1,ITEMS   ! LOOP SUR (UU-VV-GZ-TT-ES)
!
        IF (QBIAS) THEN
          DATE = -1
          CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,                              &
                      DATE,DEET,NPAS,CETIKET,-1,-1,IDTYP(1),'M',                        &
                      CIT5(IT),CGRTYP,IG1,IG2,IG3,IG4)
          IF (.NOT. QPRESEN) CALL SENDMSG('OA',MSG2,2,CLOGKEY)
        ELSE
          QPRESEN = .FALSE.
        ENDIF
!
        IF(.NOT. QPRESEN) THEN
          WRITE(6,*)'AUCUNE CORRECTION DES CHAMPS D ESSAI PAR L ERREUR SYSTEMATIQUE (BIAS)'
          NI=NLEV
          NJ=NLBAND
          NK=1
          MMR=NI*NJ*NK
          DO 110 I=1,MMR
            INDB1(INDTP+I-1)=0.0
  110     CONTINUE
        ENDIF
        INDTP = INDTP + NI*NJ*NK
  120 CONTINUE
!
      CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,ITEMS,                                        &
                  LIST,NLEV,ICOVS,0)
!
!****************************************************************
!
!_____LIRE L'AUTOCOV DES ERREURS DE PREVISION
!
      INDTP = 1
      DO 130 IT=1,ITEMS4   ! LOOP SUR (UU-GZ-TT-ES)
        DATE=ISTMPS
        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,                 &
                    CETIKET,-1,-1,IDTYP(1),'P',CIT4(IT),CGRTYP,                         &
                    IG1,IG2,IG3,IG4)
        IF(.NOT.QPRESEN) THEN
          WRITE(6,*) 'NXTCOV - ERREUR DE PREVISION MANQUE - AVORTER'
          ISTAT = 0
          CALL SENDMSG('OA',MSG1,1,CLOGKEY)
          RETURN
        ENDIF
        INDTP = INDTP + NI*NJ*NK
  130 CONTINUE
!
!****************************************************************
!
!_____LIRE LES ERREURS DE'OBSERVATIONS DES RADIO-SONDES
!
      INDTP = 1
      DO 140 IT=1,ITEMS4   ! LOOP SUR (UU-GZ-TT-ES)
        DATE=ISTMPS
        CALL OAPREN(INDB2(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,                 &
                    CETIKET,-1,-1,IDTYP(1),'O',CIT4(IT),CGRTYP,                         &
                    IG1,IG2,IG3,IG4)
        IF(.NOT.QPRESEN) THEN
          WRITE(6,*) 'NXTCOV - ERREUR D OBSERVATION MANQUE - AVORTER'
          ISTAT = 0
          CALL SENDMSG('OA',MSG1,1,CLOGKEY)
          RETURN
        ENDIF
        INDTP = INDTP + NI*NJ*NK
  140 CONTINUE
!
      DATE =-1
!
      CALL COMPRS(INDB1,NI,INDB1,NSYMTR,NJ,                                             &
                  ITEMS4,LIST,NLEV,ICOVS,1)
!
      CALL COMPRS(INDB2,NI,INDB2,NSYMTR,NJ,                                             &
                  ITEMS4,LIST,NLEV,ICOVS,1)
!
!****************************************************************
!
!_____LIRE LES COV-CROISEES DES ERREURS DE PREVISION
!
      INDTP = 1
      DO 160 IT=1,ITEMS2   ! LOOP SUR (ZT-TH)
        DATE=ISTMPS
!
!_______turn off satem temperatures (B. Brasnett July 2000)
!
!        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,
!     1              CETIKET,-1,-1,IDTYP(1),'P',CZTTH(IT),CGRTYP,
!     2              IG1,IG2,IG3,IG4)
!        IF(.NOT. QPRESEN) THEN
!          WRITE(6,*) 'NXTCOV - COVARIANCE CROISEE MANQUE - AVORTER'
!          ISTAT = 0
!          CALL SENDMSG('OA',MSG1,1,CLOGKEY)
!          RETURN
!        ENDIF
         DIMEN=NLBAND*NLEVR*NLEVR
         DO 150 LLL=1,DIMEN
           INDB1(INDTP + LLL - 1) = 0.0
 150     CONTINUE
        INDTP = INDTP + NI*NJ*NK
  160 CONTINUE
!
      CALL COMPRS(INDB1,NI,INDB1,NLVRSQR,                                               &
                  NJ,ITEMS2,LIST,NLEV,ICOVS,2)
!
!****************************************************************
!
!_____LIRE LES ERREURS D"OBSERVATION DES SATELLITES
!
      INDTP = 1
      DO 200 IT=1,ITEMS4   ! LOOP SUR (UU-GZ-TT-ES)
        DATE=-1
!        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,
!     1              CETIKET,-1,-1,IDTYP(7),'O',CIT4(IT),CGRTYP,
!     2              IG1,IG2,IG3,IG4)
!        IF(.NOT.QPRESEN) THEN
!            ISTAT=0
!            WRITE(6,*)'DE NXTCOV-OBSERR DE SATELLITE MANQUE'
!            CALL SENDMSG('OA',MSG1,1,CLOGKEY)
!            RETURN
!        ENDIF
!
!________SATEMS NO LONGER TREATED
!
         DIMEN=NLBAND*NLEVR*(NLEVR+1)/2
         DO 170 LLL=1,DIMEN
           INDB1(INDTP + LLL - 1) = 999.0
 170     CONTINUE
        INDTP = INDTP + NI*NJ*NK
  200 CONTINUE
      CALL COMPRS(INDB1,NI,INDB1,NSYMTR,                                                &
                  NLBAND,4,LIST,NLEV,ICOVS,1)
!****************************************************************
      CALL HPDEALLC(IPINDB1,IERR,1)
      CALL HPDEALLC(IPINDB2,IERR,1)
!
  600 FORMAT(1X,'*****AVORTEMENT******'/                                                &
             5X,'ERREUR NIVEAUX DE RESIDUS')
  601 FORMAT(1X,'NXTCOV-LES STATISTIQUES SONT VIEILLES DE ',                            &
             I10,3X,'HEURES')
  610 FORMAT(5X,'RESIDUS',21I5)
  620 FORMAT(5X,'STATS  ',21I5)
  630 FORMAT(1X,'LISTE DES NIVEAUX')
  640 FORMAT(1X,//' ****SOMMAIRE STATISTIQUES********************')
  641 FORMAT(1X,/' LES STATISTIQUES DU MODELE ',2X,A12,2X,'DE LA ',                     &
             'PERIODE TERMINANT LE ',2X,I10,2X,'SONT UTILISEES')
  642 FORMAT(1X,' NOMBRE DE NIVEAUX',I10,/1X,' NOMBRE DE BANDES',I10)
  650 FORMAT(//////////' COVARIANCE TABLES FROM DISK FILE, ',I10,                       &
             ' RECORDS HAVE BEEN READ')
  660 FORMAT ('0ERROR READING COVARIANCES, EOF ON RECORD ',I10)
  680 FORMAT (/////' WARNING, THE AVERAGE NO. OF STATIONS IN ONE OR',                   &
              ' MORE LATITUDE BANDS IS LOW',                                            &
              /,' STATISTICS MAY BE UNRELIABLE')
      RETURN
      END
