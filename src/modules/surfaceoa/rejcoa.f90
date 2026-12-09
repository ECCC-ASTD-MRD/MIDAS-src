!DECK REJCOA
!**S/P REJCOA - LIST REJCOA ITEMS, SET REJECT FLAG
!
      SUBROUTINE REJCOA (OBS,RES,CHK,BFLAGS,LL1,LL2,ISTN,                               &
                      DLAT,DLON,NPAG,ISTAT,LSTTYP,STNID,                                &
                      IDTYP,ELMALT,MARIALT,NELMA,NVALDA,GFLGS,                          &
                      DONIALT,NELDA,IDAPP,DATOMB,DATOMI,DSIGCHK,DSIGOBS,                &
                      OBSERR,ESQ,NEXTRA,elmextra,xmsdata)
!
      include "impnone.cdk90"
!
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
      INTEGER ISTAT,LL1,LL2,NPAG,IDAPP,NELDA,NEXTRA
      INTEGER BFLAGS(2,MAXLEV)
      INTEGER LSTTYP(MAXIDTP,ITEMS,NLANL),elmextra(items)
      INTEGER IDTYP,GFLGS,NELMA,NVALDA
      INTEGER ELMALT(NELMA),MARIALT(NELMA,NVALDA),LVBRP(MAXLEV)
      REAL    DLAT,DLON,GRROT,xmsdata
      REAL    OBS(MAXLEV,ITEMS),RES(MAXLEV,ITEMS),CHK(MAXLEV,ITEMS)
      REAL    DONIALT(NELDA,NVALDA)
      REAL    DATOMB(ITEMS),DATOMI(ITEMS),DSIGCHK(ITEMS),DSIGOBS(ITEMS)
      REAL    ESQ(MAXLEV,ITEMS),OBSERR(MAXLEV,ITEMS)
!
!AUTEUR -  C CHARETTE RPN  JAN 85
!
!REVISION 001 - C.CHARETTE, C.THIBEAULT OCT.86
!               INDICATEURS DE REJETS DANS LE NOUVEAU DERIVATE
!REVISION 002 - C CHARETTE  FEV 88
!               APPEL A DSFUV SELON L'HEMISPHERE DE LA STATION
!
!REVISION 003 - C. THIBEAULT  MAI 91
!               CONVERSION UNIX
!
!REVISION 004 - J. HALLE JANVIER 93
!               DONNEES HUMSAT.
!
!REVISION 005 - J. HALLE DECEMBER 93
!               DONNEES AMDARS/ACARS
!
!REVISION 006 - B. BRASNETT SEPT 06
!               SAVE O-B, O-I (INTERPOLATED), SIGMA O AND SIGMA I
!
!OBJET  -
!         FOR EACH ITEM REJECTED OR REACCEPTED COMPUTE FORCASTED VALUE
!         FROM OBSERVATION AND RESIDUAL. PRINT LEVEL,STN ID, ITEM,
!         LOCATION, OBSVD, FCST, ANALYSED VALUE FROM OACHK, AND
!         ALL PERTINENT FLAGS.
!         SET REJECT FLAG IN DATA FILE(tape4)
!         PRINT ERROR MSG AND SET ERREUR FLAG IF LOCATIONS DO NOT
!         MATCH DTW THE TWO FILES (tape2,tape3)
      include "oalib.cdk90"
!
!LANGAGE - FORTRAN
!
!ARGUMENTS-
!    I    - OBS     - OBSERVATIONS
!    I    - RES     - RESIDUALS
!    I    - CHK     - ANALYSED VALUE FROM OACHK
!    I    - BFLAGS  - WORD CONTAINING FLAGS
!    I    - LL1     - LOWEST LEVEL OF REPORT
!    I    - LL2     - HIGHEST LEVEL OF REPORT
!    I    - DLAT    - LATITUDE AS DECODED FROM RESIDUAL FILE(tape3)
!    I    - DLON    - LONGITUDE OF STATION
!    I/O  - NPAG    - NUMBER OF LINES FOR PAGING OUTPUT
!    O    - ISTAT   - ERROR FLAG
!    I    - LSTTYP  - TABLEAU DE NOMBRE DE REJETS PAR IDTYP
!    I    - STNID   - NOM DE LA STATION
!    I    - IDTYP   - IDTYP DE LA STATION (CONVENTION AO)
!    I    - ELMALT  - LISTE DES ELEMENTS MARQUEURS
!    I/O  - MARIALT - TABLEAU DES MARQUEURS
!    I    - NELMA   - NOMBRE D ELEMENTS MARQEURS
!    I    - NVALDA  - NOMBRE DE NIVEAUX (2 IEME DIMENSION DU TABLEAU)
!    I/O  - GFLGS   - MARQUEURS GLOBAUX
!    i    - obserr  - variance of observational error
!    i    - esq     - variance of the analysis error at stations
!    o    - nextra  - number of elements in extra data blocks
!    o    - elmextra- burp descriptors of elements in the extra data
!                     blocks
!
!MODULES-
            EXTERNAL B40TOC,DSFUV,SENDMSG
!*
!----------------------------------------------------------------------
!
      include "brpmarq.cdk90"
      include "brpparm.cdk90"
      include "brpelem.cdk90"
      INTEGER JTYP(ITEMS)
      INTEGER IT, ITYP, LEV, LL, N
      INTEGER IDDO, ISPO, IDDF, ISPF, IDDC, ISPC
      INTEGER IMADR,IMAES,IMAGZ,IMATT,IMAVT
      INTEGER IMSDR,IMSDM,IMSPN,IMSSD,IMSTM,IMSTS,IMSTD,IMSUV,IMSVT
      INTEGER ITMUU, ITMVV, ITMGZ, ITMTT, ITMES, ITMPN, ITMTS
      INTEGER ITMTM, ITMSD, ITMUV, ITMDM, ITMHR, ITMBIAS, ITMTD, IMSSS
      INTEGER ITMTT2M, ITMSSSA
      INTEGER XFLAG, XFLAGV, XFLAGZ, XFLAGT, XFLAGH
      INTEGER ISTN, DESMKAN,ITMPR,DESCPR,IMSPR,IMANO,IMSHR
      INTEGER DESCHR,DESCDM,DESCSSS
      REAL    SLON, UFCST, VFCST, UCHK, VCHK, FCSTIT,CHKIT,SCALEUV
      CHARACTER *9 STNID
      CHARACTER *8,CIDTYP(MAXIDTP)
      CHARACTER *3,CITM(ITEMS),CSHPUNC
      CHARACTER *4 CITCHK(ITEMS+13)
      LOGICAL QREJITM,QHREACC,QOMITED,QVREJEC,QVREACC,QVTERP,QOBBOG
      LOGICAL QSHPUNC,QLEVMSG,BTEST
      LOGICAL QDIR,QES,QGZ,QTT,QVIT,QSTD,QSSSA
      LOGICAL QSDR,QSDM,QSPN,QSSD,QSTM,QSTS,QSUV,QSVT,QSPR,QANO,QSHR
      include "itmdecl.cdk90"
      include "bitdecl.cdk90"
!
      DATA CITM(1), CITM(2), CITM(3), CITM(4), CITM(5)                                  &
      /     'WND' ,  'WND' ,  'HGT' ,  'TMP' ,  'DPD'  /
!
      DATA CIDTYP(1), CIDTYP(2), CIDTYP(3), CIDTYP(4), CIDTYP(5)                        &
      / 'LANDSND'  ,'SHIPSND'  ,'LANDPIB'  ,'SHIPPIB'  ,'LANDSFC'  /
      DATA CIDTYP(6), CIDTYP(7), CIDTYP(8), CIDTYP(9), CIDTYP(10)                       &
      / 'SHIPSFC' ,'SATTEMP' ,'SATWIND'  ,'AIREP' ,'ANLBOG'    /
      DATA CIDTYP(11), CIDTYP(12), CIDTYP(13), CIDTYP(14), CIDTYP(15)                   &
      /      'REPBOG', 'FIXBUOY' , 'DRIBUOY' , 'DROPSND' , 'WSAT' /
      DATA CIDTYP(16), CIDTYP(17), CIDTYP(18), CIDTYP(19)                               &
       /  'SUPRSFC',      'AMSR', 'BATHY   ',   'AMD&ACR'/
      DATA CIDTYP(20), CIDTYP(21), CIDTYP(22), CIDTYP(23), CIDTYP(24)                   &
       /      'TRMM', 'ATSR DAY', 'ATSRNITE', 'MCSSTDAY', 'MCSSTNIT'/
      DATA CIDTYP(25), CIDTYP(26)                                                       &
       /      'TESAC','MODIS 4u'/
      DATA (CIDTYP(LL),LL=27,46) / 20*'UNUSED' /
      DATA CIDTYP(47) /'BAD FLAG'/
      DATA CITCHK / 'UU' , 'VV' , 'GZ' , 'TT' , 'ES' , 'PN' , 'TS' ,                    &
                    'TM' , 'SD' , 'UV' , 'DM' , 'PR' , 'HR' ,'BIAS',                    &
                    'TD' ,'TT2M','SSSA', 'YY' /
      DATA         ITMUU, ITMVV, ITMGZ, ITMTT, ITMES, ITMPN, ITMTS                      &
                  /    1,     2,     3,     4,     5,     6,     7 /
      DATA         ITMTM, ITMSD, ITMUV, ITMDM, ITMPR, ITMHR, ITMBIAS                    &
                  /    8,     9,    10,    11,    12,    13,    14 /
      DATA         ITMTD,ITMTT2M,ITMSSSA                                                &
                  /   15,    16,      17/
      DATA DESMKAN,DESCPR,DESCDM,DESCHR / 22192, 13021, 7001, 13215/
      DATA DESCSSS / 22064 /
      DATA SCALEUV / 0.5148 /
!
!_____JTYP(IT)INDEX TO FIND PROPER OBJ BOGUS FLAG BIT
!
!            U          V          Z          T          D
      DATA JTYP(1),   JTYP(2),   JTYP(3),   JTYP(4),   JTYP(5)                          &
          / 14    ,    14    ,    11    ,    12    ,    13     /
!
      ISTAT = 1
      IMADR = -1
      IMAES = -1
      IMAGZ = -1
      IMATT = -1
      IMAVT = -1
      IMSDR = -1
      IMSDM = -1
      IMSPN = -1
      IMSSD = -1
      IMSTM = -1
      IMSTS = -1
      IMSTD = -1
      IMSSS = -1
      IMSUV = -1
      IMSVT = -1
      IMSPR = -1
      IMANO = -1
      IMSHR = -1
      QGZ   = .FALSE.
      QTT   = .FALSE.
      QES   = .FALSE.
      QDIR  = .FALSE.
      QVIT  = .FALSE.
      QSDR  = .FALSE.
      QSDM  = .FALSE.
      QSPN  = .FALSE.
      QSSD  = .FALSE.
      QSTM  = .FALSE.
      QSTS  = .FALSE.
      QSTD  = .FALSE.
      QSSSA = .FALSE.
      QSUV  = .FALSE.
      QSVT  = .FALSE.
      QSPR  = .FALSE.
      QANO  = .FALSE.
      QSHR  = .FALSE.
!
!_____FILL LVBRP WITH THE LEVELS PRESENT IN THE BURP RECORD
!
      IF (IDAPP .NE. -1) THEN
        DO 10 N=1, NVALDA
          LVBRP(N) = NINT(DONIALT(IDAPP,N)*CONPP)
 10     CONTINUE
      ENDIF
      DO 15 N = 1,NELMA
        IF(ELMALT(N).EQ.ELEMENT(ELMGZ)+MARCON ) IMAGZ = N
        IF(ELMALT(N).EQ.ELEMENT(ELMTT)+MARCON ) IMATT = N
        IF(ELMALT(N).EQ.ELEMENT(ELMES)+MARCON ) IMAES = N
        IF(ELMALT(N).EQ.ELEMENT(ELMDR)+MARCON ) IMADR = N
        IF(ELMALT(N).EQ.ELEMENT(ELMVT)+MARCON ) IMAVT = N
        IF(ELMALT(N).EQ.ELEMENT(ELMSDR)+MARCON) IMSDR = N
        IF(ELMALT(N).EQ.descdm         +MARCON) IMSDM = N
        IF(ELMALT(N).EQ.deschr         +MARCON) IMSHR = N
        IF(ELMALT(N).EQ.ELEMENT(ELMPN)+MARCON ) IMSPN = N
        IF(ELMALT(N).EQ.ELEMENT(ELMSD)+MARCON ) IMSSD = N
        IF(ELMALT(N).EQ.ELEMENT(ELMTM)+MARCON ) IMSTM = N
        IF(ELMALT(N).EQ.DESCPR        +MARCON ) IMSPR = N
        IF(ELMALT(N).EQ.ELEMENT(ELMTS)+MARCON ) IMSTS = N
        IF(ELMALT(N).EQ.ELEMENT(ELMUV)+MARCON ) IMSUV = N
        IF(ELMALT(N).EQ.ELEMENT(ELMSVT)+MARCON) IMSVT = N
        IF(ELMALT(N).EQ.ELEMENT(ELMANO)+MARCON) IMANO = N
        IF(ELMALT(N).EQ.ELEMENT(ELMTD)+MARCON ) IMSTD = N
        IF(ELMALT(N).EQ.DESCSSS       +MARCON ) IMSSS = N
   15 CONTINUE
      IF(IMAGZ.NE.-1 ) QGZ   = .TRUE.
      IF(IMATT.NE.-1 ) QTT   = .TRUE.
      IF(IMAES.NE.-1 ) QES   = .TRUE.
      IF(IMADR.NE.-1 ) QDIR  = .TRUE.
      IF(IMAVT.NE.-1 ) QVIT  = .TRUE.
      IF(IMSDR.NE.-1 ) QSDR  = .TRUE.
      IF(IMSDM.NE.-1 ) QSDM  = .TRUE.
      IF(IMSPN.NE.-1 ) QSPN  = .TRUE.
      IF(IMSSD.NE.-1 ) QSSD  = .TRUE.
      IF(IMSTM.NE.-1 ) QSTM  = .TRUE.
      IF(IMSTS.NE.-1 ) QSTS  = .TRUE.
      IF(IMSTD.NE.-1 ) QSTD  = .TRUE.
      IF(IMSSS.NE.-1 ) QSSSA = .TRUE.
      IF(IMSUV.NE.-1 ) QSUV  = .TRUE.
      IF(IMSVT.NE.-1 ) QSVT  = .TRUE.
      IF(IMSPR.NE.-1 ) QSPR  = .TRUE.
      IF(IMANO.NE.-1 ) QANO  = .TRUE.
      IF(IMSHR.NE.-1 ) QSHR  = .TRUE.
!*
      CSHPUNC = '   '
      QSHPUNC = IAND(BFLAGS(1,LL1),BSHPUNC) .EQ. BSHPUNC
      IF(QSHPUNC .AND. (IDTYP.EQ.2 .OR. IDTYP.EQ.4                                      &
         .OR. IDTYP.EQ.6)) CSHPUNC='OFF'
      ITYP=IDTYP
      IF (ITYP .LT. 1 .OR. ITYP .GT. MAXIDTP-1) ITYP = MAXIDTP
!
      IF (DLAT .GE. -0.0001) THEN
        GRROT = DGRW
        SLON  = DLON
      ELSE
        GRROT = -DGRW + 180.
        SLON  = -DLON
      ENDIF
      LL = 0
      DO 30 LEV=LL1,LL2
        QLEVMSG=.FALSE.
        IDTYP = IBITS(BFLAGS(1,LEV),0,6)
        XFLAGV=IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(ITEMV-2)),7),BOMITED)
        XFLAGZ=IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(ITEMZ-2)),7),BOMITED)
        XFLAGT=IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(ITEMT-2)),7),BOMITED)
        XFLAGH=IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(ITEMH-2)),7),BOMITED)
        QLEVMSG = BOMITED .EQ. XFLAGV     .AND.                                         &
                  BOMITED .EQ. XFLAGZ     .AND.                                         &
                  BOMITED .EQ. XFLAGT     .AND.                                         &
                  BOMITED .EQ. XFLAGH
!
        IF(QLEVMSG) THEN
!
!_________AUGMENTER L'INDEX DE BURP SI LE NIVEAU CORRESPOND
!         A UN NIVEAU AVEC ELEMENT SUR LA LISTE NOIRE (OAALT)
!
          IF(IDAPP.NE.-1 .AND. LVRES(LEV).EQ.LVBRP(LL+1)) THEN
            IF(((QDIR .AND.BTEST(MARIALT(IMADR,LL+1),MEONOIR)) .OR.                     &
                (QVIT .AND.BTEST(MARIALT(IMAVT,LL+1),MEONOIR)) .OR.                     &
                (QGZ .AND.BTEST(MARIALT(IMAGZ,LL+1),MEONOIR)) .OR.                      &
                (QTT .AND.BTEST(MARIALT(IMATT,LL+1),MEONOIR)) .OR.                      &
                (QES .AND.BTEST(MARIALT(IMAES,LL+1),MEONOIR))))   THEN
!
               LL = LL + 1
              ENDIF
          ENDIF
          GO TO 30
        ELSE
          LL = LL + 1
        ENDIF
!
      DO 20 IT=2,ITEMS
        XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BREJITM)
        QREJITM=BREJITM .EQ. XFLAG
        XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BVREACC)
        QVREACC=BVREACC .EQ. XFLAG
        XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BHREACC)
        QHREACC=BHREACC .EQ. XFLAG
        IF(QREJITM .OR. QHREACC .OR. QVREACC)THEN
          IF (QREJITM) LSTTYP(ITYP,IT,LEV) = LSTTYP(ITYP,IT,LEV) + 1
          NPAG = NPAG +1
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BVREJEC)
          QVREJEC=BVREJEC .EQ. XFLAG
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BVTERP)
          QVTERP=BVTERP .EQ. XFLAG
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BOMITED)
          QOMITED=BOMITED .EQ. XFLAG
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BOBBOG)
          QOBBOG=BOBBOG .EQ. XFLAG
!
!_________PRINT WINDS
!
          IF(CITRES(IT).EQ. CITCHK(ITMVV)) THEN
!
!___________CALCULATE OBSVD WIND SPEED AND DIRECTION
!
            CALL DSFUV(IDDO,ISPO,OBS(LEV,ITEMU),OBS(LEV,ITEMV)                          &
                       ,SLON,GRROT)
            UFCST=OBS(LEV,ITEMU)-RES(LEV,ITEMU)
            VFCST=OBS(LEV,ITEMV)-RES(LEV,ITEMV)
            CALL DSFUV(IDDF,ISPF,UFCST,VFCST,SLON,GRROT)
            UCHK=CHK(LEV,ITEMU)+UFCST
            VCHK=CHK(LEV,ITEMV)+VFCST
            CALL DSFUV(IDDC,ISPC,UCHK,VCHK,SLON,GRROT)
!
!___________PRINT WIND  REPORTS
!
            WRITE(6,603)ISTN,STNID,CIDTYP(ITYP),CSHPUNC,DLAT,DLON,                      &
            LVRES(LEV),CITM(IT),IDDO,ISPO,IDDF,ISPF,IDDC,ISPC,                          &
            QREJITM,QHREACC,QVREJEC,QVREACC,QVTERP,QOMITED,QOBBOG
!
            IF(QREJITM) THEN
              GFLGS =  IBSET(GFLGS,MGREJ)
              IF(QDIR .AND. QVIT ) THEN
                MARIALT(IMADR,LL) = IBSET(MARIALT(IMADR,LL),MEOREJ)
                MARIALT(IMAVT,LL) = IBSET(MARIALT(IMAVT,LL),MEOREJ)
              ENDIF
              IF(QSDR .AND. QSVT ) THEN
                MARIALT(IMSDR,LL) = IBSET(MARIALT(IMSDR,LL),MEOREJ)
                MARIALT(IMSVT,LL) = IBSET(MARIALT(IMSVT,LL),MEOREJ)
              ENDIF
            ENDIF
          ELSE
!
!___________PRINT OTHER ITEMS
!
            FCSTIT=OBS(LEV,IT)-RES(LEV,IT)
            CHKIT=CHK(LEV,IT)+FCSTIT
            IF(CITRES(IT) .EQ. CITCHK(ITMPR)) THEN
              CHKIT= EXP(CHK(LEV,IT)+FCSTIT) - 1.0
              FCSTIT= EXP(OBS(LEV,IT)-RES(LEV,IT)) - 1.0
              OBS(LEV,IT) = EXP(OBS(LEV,IT)) - 1.0
            ENDIF
!
            IF(CITRES(IT) .EQ. CITCHK(ITMSSSA)) THEN
            WRITE(6,604)ISTN,STNID,CIDTYP(ITYP),CSHPUNC,DLAT,DLON,                      &
            LVRES(LEV),OBS(LEV,IT),FCSTIT,CHKIT,                                        &
            QREJITM,QHREACC,QVREJEC,QVREACC,QVTERP,QOMITED
            ELSE
            WRITE(6,605)ISTN,STNID,CIDTYP(ITYP),CSHPUNC,DLAT,DLON,                      &
            LVRES(LEV),CITM(IT),OBS(LEV,IT),FCSTIT,CHKIT,                               &
            QREJITM,QHREACC,QVREJEC,QVREACC,QVTERP,QOMITED
            ENDIF
!
            IF(QREJITM) THEN
              GFLGS =  IBSET(GFLGS,MGREJ)
              IF(CITRES(IT) .EQ.CITCHK(ITMGZ)) THEN
                IF(QGZ ) THEN
                  MARIALT(IMAGZ,LL) = IBSET(MARIALT(IMAGZ,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ.CITCHK(ITMTT)) THEN
                IF(QTT ) THEN
                  MARIALT(IMATT,LL) = IBSET(MARIALT(IMATT,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMES)) THEN
                IF(QES ) THEN
                  MARIALT(IMAES,LL) = IBSET(MARIALT(IMAES,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMDM)) THEN
                IF(QSDM ) THEN
                  MARIALT(IMSDM,LL) = IBSET(MARIALT(IMSDM,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMPN)) THEN
                IF(QSPN ) THEN
                  MARIALT(IMSPN,LL) = IBSET(MARIALT(IMSPN,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMSD)) THEN
                IF(QSSD ) THEN
                  MARIALT(IMSSD,LL) = IBSET(MARIALT(IMSSD,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTM)) THEN
                IF(QSTM ) THEN
                  MARIALT(IMSTM,LL) = IBSET(MARIALT(IMSTM,LL),MEOREJ)
                ENDIF
                IF(QANO ) THEN
                  MARIALT(IMANO,LL) = IBSET(MARIALT(IMANO,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMBIAS)) THEN
                IF(QANO ) THEN
                  MARIALT(IMANO,LL) = IBSET(MARIALT(IMANO,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMSSSA)) THEN
                IF(QSSSA) THEN
                  MARIALT(IMSSS,LL) = IBSET(MARIALT(IMSSS,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTD)) THEN
                IF(QSTD ) THEN
                  MARIALT(IMSTD,LL) = IBSET(MARIALT(IMSTD,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMPR)) THEN
                IF(QSPR ) THEN
                  MARIALT(IMSPR,LL) = IBSET(MARIALT(IMSPR,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTS)) THEN
                IF(QSTS ) THEN
                  MARIALT(IMSTS,LL) = IBSET(MARIALT(IMSTS,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTT2M)) THEN
                IF(QSTS ) THEN
                  MARIALT(IMSTS,LL) = IBSET(MARIALT(IMSTS,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMUV)) THEN
                IF(QSUV ) THEN
                  MARIALT(IMSUV,LL) = IBSET(MARIALT(IMSUV,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMHR)) THEN
                IF(QSHR ) THEN
                  MARIALT(IMSHR,LL) = IBSET(MARIALT(IMSHR,LL),MEOREJ)
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
 20   CONTINUE
      NEXTRA = 0
      DO 25 IT=1,ITEMS
!
!_______convert knots (units of the oi) to m/s using scaleuv
!
        IF(CITRES(IT) .EQ. CITCHK(ITMUU)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 11215
          IF(QSDR .AND. QSVT ) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)*SCALEUV
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*SCALEUV
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*SCALEUV
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*SCALEUV
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          endif
        endif
        IF(CITRES(IT) .EQ. CITCHK(ITMVV)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 11216
          IF(QSDR .AND. QSVT ) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)*SCALEUV
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*SCALEUV
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*SCALEUV
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*SCALEUV
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          endif
        endif
        IF(CITRES(IT) .EQ. CITCHK(ITMPN)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 10051
          IF(QSPN ) THEN
!
!___________convert millibars (units of the oi) to pascals (factor of 100)
!
            DATOMB(NEXTRA) = RES(LEV,IT)*100.
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*100.
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*100.
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*100.
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMTS)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12004
          IF (QSTS) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMB(NEXTRA) = XMSDATA
            DATOMI(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMTT2M)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12004
          IF (QSTS) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMB(NEXTRA) = XMSDATA
            DATOMI(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMES)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12192
          IF (QES) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMTD)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12006
          IF (QSTD) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMB(NEXTRA) = XMSDATA
            DATOMI(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMPR)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 13021
          IF(QSPR ) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)*10.
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*10.
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*10.
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*10.
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
 25   CONTINUE
 30   CONTINUE
!
  603 FORMAT(I6,4X,A8,2X,A8,A3,F6.2,1X,F6.2,3X,I4,2X,A3,2X,I4,                          &
        '/',I3,1X,I4,'/',I3,1X,I4,'/',I3,7(3X,L1))
!  605 FORMAT(I5,2X,3X,A8,2X,A8,A3,2X,F5.1,2X,F5.1,2X,I4,2X,A3,2X,F8.1,
!     1  1X,F8.1,1X,F8.1,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1)
  604 FORMAT(I6,4X,A8,2X,A8,A3,F6.2,1X,F6.2,3X,I4,1X,'SSSA',2X,F8.2,                    &
        1X,F8.2,1X,F8.2,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1)
  605 FORMAT(I6,4X,A8,2X,A8,A3,F6.2,1X,F6.2,3X,I4,2X,A3,2X,F8.2,                        &
        1X,F8.2,1X,F8.2,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1)
      RETURN
      END
