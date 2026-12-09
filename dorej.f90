!**S/P DOREJ - TRANSFERER LES MARQUEURS DE REJETS DU FICHIER PIVOT
!              AU FICHIER DERIVATE DE SORTIE DE L AO.
!
      SUBROUTINE DOREJ(BOBS,BRES,BCHK,BCOORD,NREPTOT,BUFIN,                             &
                       LNMX,LSTTYP,IDATE,IHOURS,MINS,IDER,QOAALT,                       &
                       QOASFC,QOAGLB,QOARGN,CLOGKEY,CITRES,ISTAT,                       &
                       QCOBS,IUOUT)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
!
       INTEGER IDATE(14),IDER,IHOURS,ISTAT,LNMX,MINS,NREPTOT,IUOUT
!       INTEGER BCHK(12,*),BCOORD(3,5,*),BOBS(12,*),BRES(12,*),BVER(12,*)
       INTEGER BCHK(12,*),BCOORD(3,5,*),BOBS(12,*),BRES(12,*)
       INTEGER BUFIN(LNMX),LSTTYP(MAXIDTP,ITEMS,MAXLEV)
       CHARACTER *8,CLOGKEY
       CHARACTER *4 CITRES(ITEMS)
       LOGICAL QOAALT,QOASFC,QOAGLB,QOARGN,BTEST,QCOBS
!
!
!AUTEUR -  C CHARETTE RPN  JAN 92
!
!REVISION 001  -  J. HALLE C .CHARETTE FEVRIER 1993
!                 (JH) POINTEUR FICHIER PIVOT.
!                 (CC) APPEL A MSKTRF. ENONCE IF POUR MGDOM
!
      include "oalib.cdk90"
!
!LANGAGE - FORTRAN
!
!ARGUMENTS-
!    I    - BOBS    - TABLEAU DES OBSERVATIONS LU DU FICHIER PIVOT
!    I    - BRES    - TABLEAU DES RESIDUS (OACHK) LU DU FICHIER PIVOT
!    I    - BCHK    - TABLEAU DES RESIDUS ANALYSES DU FICHIER PIVOT
!                     (LORS DU CONTROLE DE QUALITE DANS OACHK)
!    I    - BVER    - TABLEAU DES RESIDUS (OAVER) LU DU FICHIER PIVOT
!    I    - BCOORD  - COORDONNEES DES STATIONS SUR LE FICHIER PIVOT
!    I    - NREPTOT - NOMBRE DE RAPPORTS SUR LE FICHIER PIVOT
!    I    - BUFIN   - TABLEAU DE TRAVAIL POUR STORER UN ENR. BURP
!    I    - LNMX    - LONGUEUR MAXIMALE D UN ENR. BURP
!    O    - LSTTYP  - TABLEAU DU NOMBRE DE REJETS PAR IDTYP
!    I    - IDATE   - DATE TIME STAMP
!    I    - IHOURS  - MINS - HEURE DE TOMBEE DES OBSERVATIONS
!    I    - IDER    - NUMERO D UNITE DU FICHIER DERIVATE D'ENTREE
!    I    - QOAALT  - CLE LOGIQUE (.TRUE.-->AO EN ALTITUDE)
!    I    - QOASFC  - CLE LOGIQUE (.TRUE.-->AO EN SURFACE)
!    I    - QOAGLB  - CLE LOGIQUE (.TRUE.-->AO GLOBAL)
!    I    - QOARN   - CLE LOGIQUE (.TRUE.-->AO REGIONAL)
!    O    - CLOGKEY - INDICATEUR POUR TRANSMETTRE UN MESSAGE D ERREUR
!    I/O  - ISTAT   - INDICATEUR DU STATUT DE L EXECUTION
!    I    - QCOBS   - .TRUE. --> WRITE EXTRA BLOCKS IN BURP FILE
!                     .FALSE. -> DO NOT WRITE EXTRA BLOCKS
!    i    - IUOUT   - UNIT NUMBER OF OUTPUT BURP FILE (POST FILE)
!
!MODULES
      INTEGER  MRBCOL,MRBDCL,IDTYPOA,MRFGOR,MRBCVT,MRBTYP,MRBADD
      INTEGER  MRBHDR,MRBLOCX,MRBPRM,MRBREP,MRBUPD,MRBXTR
      INTEGER  MRFGET,MRFNBR,MRFLOC,MRFPRM,MRFPUT,MRBLOC,MRFOPC
      EXTERNAL MRBCOL,MRBDCL,IDTYPOA,MRFGOR,MRBCVT,MRBTYP,MRBADD
      EXTERNAL MRBHDR,MRBLOCX,MRBPRM,MRBREP,MRBUPD,MRBXTR
      EXTERNAL MRFGET,MRFNBR,MRFLOC,MRFPRM,MRFPUT
      EXTERNAL GETCOO,MSKTRF,REJCOA,UNPDATA,MRBLOC,MRFOPC
!*
!----------------------------------------------------------------------
!
      include "maxres.cdk90"
      include "itmdecl.cdk90"
      include "brpparm.cdk90"
      include "brpmarq.cdk90"
      INTEGER ELMALT(MXELM),LSELM(MXELM),MARIALT(MXELM*MXVAL*MXNT)
      INTEGER ELDALT(MXELM),TBVALD(MXELM*MXVAL*MXNT)
      INTEGER ELMWK(MXELM),MARWK(MXELM),NELMW,NTW,NVALW,ICOUNT
      INTEGER DATE,DX,DY,GFLGS,HANDLE,IDBURP,LATI,LONG,NSUP,SUP
      INTEGER DRCV,ELEV,NBLK,NXAUX,OARS,RUNN,TEMPS,XAUX
      INTEGER BDESC,BFAM,BIT0,BKNO,BLK0,DATYP,NBIT,BKNAT,BTYP
      INTEGER BTYPMO,IDTYP,IDOBRS,NEXTRA,SBKNAT,SBKTYP,SBKSTP
      INTEGER BKSTP,BKTYP,BKTYPI,BKTPSAT,BKTPSAR,BKTPGEN
      INTEGER NELMA,NTDA,NVALDA,NELDA,BKNOD,NVALX,NTX,BTYPDO,NBITD
      INTEGER BDUM(2,MAXLEV),II,ISTN,IT,L1,L2,LL1,LL2,N,NREC
      INTEGER IER,INITPT,LEV,NBENR,NPAG,IDAPP
      INTEGER ELMEXTRA(ITEMS)
      REAL    CHK(MAXLEV,ITEMS),OBS(MAXLEV,ITEMS),RES(MAXLEV,ITEMS)
      REAL    DLAT,DLON,SLAT,SLON,XMSDATA
      REAL    DONIALT(MXELM*MXVAL*MXNT),DUMMY(MAXLEV,ITEMS)
      REAL    DATOMB(ITEMS),DATOMI(ITEMS),DSIGCHK(ITEMS),DSIGOBS(ITEMS)
      REAL    ESQ(MAXLEV,ITEMS)
      CHARACTER *9 STNID
      include "brpelem.cdk90"
      include "bitdecl.cdk90"
!
      DATA    BKTPSAT,BKTPSAR / 72, 73 /
!
      NPAG   = 0
      HANDLE = 0
      SUP    = 0
      XAUX   = 0
      NSUP   = 0
      NXAUX  = 0
      NBENR = MRFNBR(IDER)
!
      IER     = MRFGOR('MISSING',XMSDATA)
      IER     = MRFOPC('MSGLVL','WARNING')
!
      BKSTP = 0
      IF(QOAGLB .AND. QOAALT) THEN
        BKTPGEN = IBSET(KGALTOA,BITTYP)
      ELSEIF(QOARGN .AND. QOAALT) THEN
        BKTPGEN = IBSET(KRALTOA,BITTYP)
      ELSEIF(QOAGLB .AND. QOASFC) THEN
        BKTPGEN =  KGSFCOA
      ELSEIF(QOARGN .AND. QOASFC) THEN
        IF (CITRES(4) .EQ. 'TM' .or. CITRES(4) .EQ. 'SSSA') THEN
          BKTPGEN = KRSFCOA
        ELSE
          BKTPGEN = KGSFCOA
        ENDIF
      ELSE
        WRITE(6,*)' DOREJ-***BKTYP NON DEFINI***-QOAGLB-',                              &
                  'QOARGN-QOAALT-QOASFC ', QOAGLB,QOARGN,                               &
                   QOAALT,QOASFC
      ENDIF
!
!_______BOUCLE SUR LE FICHIER IDER
!
      ICOUNT = 0
      BUFIN(1) = LNMX
      DO 100 NREC = 1,NBENR
!
        HANDLE = MRFLOC(IDER,HANDLE,'*********',                                        &
                        -1,-1,-1,-1,-1,SUP,NSUP)
!
        IER = MRFGET(HANDLE,BUFIN)
        IER = MRBHDR(BUFIN,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,                    &
                     ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
!
!_______NE PAS CONSIDERER LES ENREGISTREMENTS SPECIAUX
!_______NE PAS CONSIDERER LES ENREGISTREMENTS A EVALUER
!_______NE PAS CONSIDERER LES ENREGISTREMENTS HORS DU DOMAINE DE L'AO
!
        IF (STNID(1:2) .EQ.'^^' .or. stnid(1:2) .eq. '>>' .OR.                          &
            BTEST(GFLGS,MGDOM) .OR. BTEST(GFLGS,MGEVAL)) THEN
          IER = MRFPUT(IUOUT,0,BUFIN)
          GO TO 100
        ENDIF
!
!
!_______ASSUME OBSERVATIONS IN OBRS FILE CORRESPOND ONE-TO-ONE WITH BURP FILE
!
        ICOUNT = ICOUNT + 1
        ISTN = ICOUNT
!
        L1 = BCOORD(2,1,ISTN)
        L2 = BCOORD(3,1,ISTN)
!
        LL1 = L1
        LL2 = L2
!
!_______FOR OFF-LEVEL REPORTS WE WANT TO SET LL1 AND LL2 TO
!       BE ABLE TO DO THE VERTICAL INTERPOLATION.
!
!       1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
!          ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
!
!       2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
!          ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
!
        IF (LL1 .EQ. 0) LL1 = LL2
        IF (LL2 .EQ. 0) LL2 = LL1
!
          NELMA  = 1
          NVALDA = 1
          NTDA   = 1
!
!_________INITIALIZE ARRAYS TO ZERO
!
          DO 20 N = 1,MXELM
            ELMALT(N) = -1
   20     CONTINUE
!
          DO 60 IT=1,ITEMS
          DO 60 LEV = 1,MAXLEV
            OBS(LEV,IT) = 0.
            RES(LEV,IT)= 0.
            CHK(LEV,IT)=0.
   60     CONTINUE
!
          CALL GETCOO(BCOORD,NREPTOT,ISTN,LL1,LL2,                                      &
                      DLAT,DLON,INITPT)
!
!
!_________DECODER L'IDTYP DU RAPPORT SELON LA CONVENTION DE L AO
!
!
          IDTYP = IDTYPOA(IDBURP)
          IF (IDTYP .EQ. 8 .AND. QOASFC) THEN
            IF (STNID(1:4) .EQ. 'ATSR') IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (STNID(1:4) .EQ. 'ENVI') IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (STNID(1:2) .EQ. 'NO'  ) IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (STNID(1:3) .EQ. 'MET' ) IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (STNID(1:2) .EQ. 'PD'  ) IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (STNID(1:4) .EQ. 'AMSR') IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (STNID(1:4) .EQ. 'TRMM') IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (STNID(1:4) .EQ. 'WSAT') IDTYP=IBITS(BRES(10,INITPT),0,6)
            IF (QOAGLB) BKTYP = BKTPSAT
            IF (QOARGN) BKTYP = BKTPSAR
          ELSE
            BKTYP = BKTPGEN
          ENDIF
!
          IDOBRS   = IBITS(BRES(10,INITPT),0,6)
          IF( IDTYP .NE. IDOBRS ) GO TO 100
!
          SLAT   = FLOAT(LATI)/100.0-90.
          SLON   = FLOAT(LONG)/100.0
!
          IF( (ABS(SLON-DLON) .GT. 0.1) .OR.                                            &
              (ABS(SLAT-DLAT) .GT. 0.1)       )   THEN
!
            WRITE(6,*)' DOREJ- NO MATCH OF LOCATIONS '
            WRITE(6,606) IDOBRS,DLAT,DLON,STNID,IDTYP,SLAT,SLON
            ISTAT = 0
            RETURN
          ENDIF
!
          CALL UNPDATA(BOBS(1,INITPT),OBS,BDUM,DUMMY,ITEMS,                             &
                       LL1,LL2,MAXLEV,NREPTOT)
!
          CALL UNPDATA(BRES(1,INITPT),RES,BDUM,OBSERR,ITEMS,                            &
                       LL1,LL2,MAXLEV,NREPTOT)
!
!________________bres was packed with the following
!                CALL PACDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,
!     1                       ITEMS,LEV,LEV,MAXLEV,NUMREP)
!
!          CALL UNPDATA(BCHK(1,INITPT),CHK,BDUM,ESQ,ITEMS,                               &
          CALL UNPDATA(BCHK(1,INITPT),CHK,BFLAGS,ESQ,ITEMS,                               &
                       LL1,LL2,MAXLEV,NREPTOT)
!
!__________bchk was packed with the following
!          CALL PACDATA(BCHK(1,INX0),PRES,BFLAGS,ESQ,ITEMS,
!     1                 LL1,LL2,MAXLEV,NREP)
!
!          CALL UNPDATA(BVER(1,INITPT),DUMMY,BFLAGS,DUMMY,ITEMS,                         &
!                       LL1,LL2,MAXLEV,NREPTOT)
!
!_______BLOC MARQUEUR DES DONNEES VUES PAR L AO
!
        BFAM = 0
        BDESC= 0
        BLK0 = 0
        BLK0 = 0
        NELDA = -1
        IDAPP = -1
        BKNO = MRBLOCX(BUFIN,-1,-1,NATMUNI,-1,-1,BLK0)
        IF(BKNO.LE.0) THEN
          BKNO = MRBLOCX(BUFIN,-1,-1,NATMMUL,BKTYP,BKSTP,BLK0)
          IF(BKNO.LE.0) THEN
            WRITE(6,*)' DOREJ -PAS TROUVE BLOC:BKTYP-NATMUNI-',                         &
                      'NATMMUL-BKSTP-QOAALT-QOASFC-QOAGLB-QOARGN ',                     &
                      BKTYP,NATMUNI,NATMMUL,BKSTP,QOAALT,QOASFC,                        &
                      QOAGLB,QOARGN
            BKNO = MRBLOC(BUFIN,-1,-1,-1,0)
            IER  = MRBPRM(BUFIN,BKNO,NELMA,NVALDA,NTDA,BFAM,BDESC,                      &
                        BTYPMO,NBIT,BIT0,DATYP)
            WRITE(6,799) STNID,BKNO,NELMA,NVALDA,BTYPMO
 799        FORMAT(' FOR ',A9,', BLKNO=',I2,', NELEM=',I3,                              &
                   ', NLEV=',I2,', BTYPMO=',I7)
            GO TO 100
          ENDIF
        ENDIF
        IER  = MRBPRM(BUFIN,BKNO,NELMA,NVALDA,NTDA,BFAM,BDESC,                          &
                        BTYPMO,NBIT,BIT0,DATYP)
!
!_______EXTRAIRE LES PARAMETRES DU BLOC DE DONNEES EN ALTITUDE
!
        IF(QOAALT) THEN
          BKNOD = MRBLOCX(BUFIN,-1,-1,NATDUNI,BKTYP,BKSTP,BLK0)
          IF(BKNOD.LE.0) THEN
            BKNOD = MRBLOCX(BUFIN,-1,-1,NATDMUL,BKTYP,BKSTP,BLK0)
          ENDIF
          IER  = MRBPRM(BUFIN,BKNOD,NELDA,NVALX,NTX,BFAM,BDESC,                         &
                        BTYPDO,NBITD,BIT0,DATYP)
        ENDIF
!
        NVALX = MAX(NELDA,NELMA)
        DO 80 N = 1,NVALX*NVALDA*NTDA
          DONIALT(N) = XMSDATA
          MARIALT(N) = 0
   80   CONTINUE
!
        IER  = MRBXTR(BUFIN,BKNO,LSELM,MARIALT)
        IER  = MRBDCL(LSELM,ELMALT,NELMA)
!
!_______LIRE LE  BLOC DE DONNEES EN ALTITUDE
!
        IF(QOAALT) THEN
          IER  = MRBXTR(BUFIN,BKNOD,LSELM,TBVALD)
          IER  = MRBCVT(LSELM,TBVALD,DONIALT,NELDA,NVALDA,NTDA,0)
          IER  = MRBDCL(LSELM,ELDALT,NELDA)
!
!_________CALCULER L'INDEX DE LA PRESSION
!
          IDAPP = -1
          DO 90 N=1,NELDA
            IF(ELDALT(N).EQ.ELEMENT(ELMPP)) IDAPP = N
  90      CONTINUE
!
        ENDIF
!
        CALL REJCOA(OBS,RES,CHK,BFLAGS,LL1,LL2,ISTN,                                    &
                    DLAT,DLON,NPAG,ISTAT,LSTTYP,STNID,                                  &
                    IDTYP,ELMALT,MARIALT,NELMA,NVALDA,GFLGS,                            &
                    DONIALT,NELDA,IDAPP,DATOMB,DATOMI,DSIGCHK,DSIGOBS,                  &
                    OBSERR,ESQ,NEXTRA,ELMEXTRA,XMSDATA)
!
        IER = MRBCOL(ELMALT,LSELM,NELMA)
        IER = MRBUPD(IDER,BUFIN,-1,GFLGS,'*********',-1,                                &
                     -1,-1,-1,-1,-1,-1,-1,-1,-1,                                        &
                     SUP,NSUP,XAUX,NXAUX)
        IER = MRBREP(BUFIN,BKNO,MARIALT)
!
!_____TRAITEMENT SPECIAL DES 'OFF-LEVEL'
!     ON COPIE LES MARQUEURS DES ELEMENTS PREPARES PAR L AO
!     DANS LE BLOC DES DONNEES D ENTRE A L AO DE CES STATIONS.
!
        IF(QOAALT .AND. (IDTYP.EQ.8 .OR. IDTYP.EQ.9)) THEN
          BKTYPI = IBSET(KGALTIN,BITTYP)
          BLK0 = 0
          BLK0 = 0
          BKNO = MRBLOCX(BUFIN,BFAM,BDESC,NATMUNI,BKTYPI,BKSTP,BLK0)
          IF(BKNO.LE.0) THEN
            BKTYPI = IBSET(KRALTIN,BITTYP)
            BKNO = MRBLOCX(BUFIN,BFAM,BDESC,NATMUNI,BKTYPI,BKSTP,BLK0)
            IF(BKNO.LE.0) THEN
              WRITE(6,*)' DOREJ -OFFLVL PAS DE BLOC MARQUEUR ',                         &
                        'ENTREE AO-IDTYP-LATI-LONG-STNID ',                             &
                        IDTYP,LATI,LONG,STNID
              GO TO 100
            ENDIF
          ENDIF
          IER  = MRBPRM(BUFIN,BKNO,NELMW,NVALW,NTW,BFAM,BDESC,                          &
                        BTYPMO,NBIT,BIT0,DATYP)
          IF(NVALW.EQ.1 .AND. NVALDA.EQ.1 .AND. NTW.EQ.1) THEN
            IER  = MRBXTR(BUFIN,BKNO,LSELM,MARWK)
            IER  = MRBDCL(LSELM,ELMWK,NELMW)
            CALL MSKTRF(ELMALT,MARIALT,NELMA,ELMWK,MARWK,NELMW,9,1)
            IER = MRBCOL(ELMALT,LSELM,NELMW)
            IER = MRBREP(BUFIN,BKNO,MARWK)
          ENDIF
        ENDIF
        if (QCOBS) THEN
          bdesc = 0
          nbitd = 1
          datyp = 4
!
!_________O - B (BACKGROUND)
!
          IER = MRBCOL(elmextra,LSELM,nextra)
          IER = MRBCVT(LSELM,TBVALD,datomb,nextra,1,1,1)
          sbknat = 0
          sbktyp = 9
          sbkstp = 10
          bfam  = 14
          btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
          IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,                                      &
                       BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)
!
!_________O - I (OI INTERPOLATED VALUE)
!
          IER = MRBCVT(LSELM,TBVALD,datomi,nextra,1,1,1)
          sbknat = 0
          sbktyp = 9
          sbkstp = 10
          bfam  = 21
          btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
          IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,                                      &
                       BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)
!
!_________STANDARD DEVIATION OF OI INTERPOLATED VALUE
!
          IER = MRBCVT(LSELM,TBVALD,dsigchk,nextra,1,1,1)
          sbknat = 0
          sbktyp = 9
          sbkstp = 13
          bfam  = 10
          btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
          IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,                                      &
                       BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)
!
!_________STANDARD DEVIATION OF OBSERVATIONAL ERROR
!
          IER = MRBCVT(LSELM,TBVALD,dsigobs,nextra,1,1,1)
          sbknat = 0
          sbktyp = 9
          sbkstp = 14
          bfam  = 10
          btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
          IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,                                      &
                       BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)
        ENDIF
        IER = MRFPUT(IUOUT,0,BUFIN)
!
        IF(NPAG.GT.56) THEN
          WRITE(6,600) (IDATE(II),II=7,11), IHOURS, MINS
          WRITE(6,610)
          NPAG=0
        ENDIF
  100 CONTINUE
!
  600 FORMAT ('1DATA REJECTED AND REACCEPTED BY OA FOR ',5A4,                           &
              ' WITH DATA CUTOFF TIME OF +',I5,3X,'HOURS',                              &
              I5,3X,'MINUTES')
  606 FORMAT(' DOREJ-RESFILE-ISTN-IDOBRS-LAT-LON ',I5,2X,2(F5.1,1X),                    &
              ' DERFILE-STN-IDOA-LAT-LON ',A9,2X,I5,2X,2(F5.1,1x))
  610 FORMAT('0 INDEX   IDENT      TYPE         LAT   LONG  LEVEL ITEM',                &
           '     OBSVD     FCST    CHECK  REJ HRA VRJ VRA VTP OMT')
      RETURN
      END
