!
!**S/P  SFCDECO - DECODE UN RAPPORT DU DERIVATE EN SURFACE
!
      subroutine sfcdeco(TBVALD,NELDS,NVALDS,NTDS,DATAELM,                              &
                         BDATA,MARKER,ELMARK,NELMA,DLT,DLO,CIDENT,                      &
                         IDTYP,LSTREP,NLRES,CITRES,DGRW,GFLGS,                          &
                         XMSDATA,QDELETE,QLAND,ELEV)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
!
      INTEGER MXELM,MARCON
      PARAMETER(MXELM=32,MARCON=200000)
      REAL    CONTT,CONVV,ZTHRESH
      PARAMETER(CONTT=273.2,CONVV=1.9425,ZTHRESH=90.0)
!
      INTEGER IDTYP,NLRES,NELDS,NVALDS,NTDS,NELMA,ELEV
      INTEGER LSTREP(MAXIDTP,ITEMS,MAXLEV)
      INTEGER DATAELM(MXELM),ELMARK(MXELM)
      INTEGER MARKER(MXELM),TBVALD(MXELM,NVALDS,NTDS)
      INTEGER GFLGS,I
      REAL    DLT,DLO,XMSDATA
      REAL    BDATA(MXELM),DGRW
      LOGICAL QSDR,QSTD,QPN,QSVT,QDELETE,QLAND,QUSEUV
      CHARACTER *9 CIDENT
      CHARACTER *4 CITRES(ITEMS)
!
!
!AUTHOR   - B. BRASNETT JAN 92 (ADAPTED FROM ALTDECO)
!
!REVISION 001 - ADD DECODING OF DEWPOINT TEMPERATURE AND ENCODING
!               OF DEWPOINT DEPRESSION ON OUTPUT DERIVATE
!
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    I/O  - TBVALD  - OBSERVATIONS CODED IN UNSIGNED INTEGER FORM
!     I   - MXELM   - MAXIMUM NUMBER OF ELEMENTS
!    I/O  - NELDS   - ACTUAL NUMBER OF ELEMENTS IN CURRENT REPORT
!     I   - NVALDS  - NUMBER OF LEVELS IN DATA BLOCK
!                     (NORMALLY 1 FOR DATA BLOCKS HANDLED HERE)
!     I   - NTDS    - NUMBER OF TIME SERIES (NORMALLY 1)
!    I/O  - DATAELM - LIST OF ELEMENT DESCRIPTORS FOR DATA
!    I/O  - BDATA   - OBSERVATIONS IN FLOATING POINT FORM (MKS UNITS)
!    I/O  - MARKER  - TABLE OF MARKERS FOR EACH ELEMENT ON INPUT
!                     TABLE OF MODIFIED MARKERS ON OUPUT
!    I/O  - ELMARK  - LIST OF ELEMENT DESCRIPTORS FOR MARKERS
!    I/O  - NELMA   - NUMBER OF MARKER ELEMENTS
!    I    - DLT     - LATITUDE DU RAPPORT A CONSIDERER
!    I    - DLO     - LONGITUDE DU RAPPORT A CONSIDERER
!    I    - CIDENT  - STNID DU RAPPORT A CONSIDERER
!   I/O   - IDTYP   - TYPE DE RAPPORT (CONVENTION AO)
!    I/O  - LSTREP  - TABLEAU D INFO SUR LES RAPPORTS ACCEPTES
!    I    - NLRES   - NOMBRE DE NIVEAUX A CONSIDERER
!    I    - CITRES  - NOM DES ITEMS A CONSIDER (CAR *2)
!    I    - DGRW    - ORIENTATION DE LA GRILLE MAJEURE PS
!    I/O  - GFLGS   - INDICATEURS GLOBAUX DE L ENTETE DU RAPPORT
!    I    - XMSDATA - INDIQUE UNE DONNEE NON RAPPORTEE DANS LE
!                     TABLEAU DE DONNEES
!    O    - QDELETE - FLAG INDICATING THE CURRENT REPORT CONTAINS
!                     NO INFORMATION FOR THE CURRENT ANALYSIS
!    I    - QLAND   - .TRUE. = REPORT IS OVER LAND
!    I    - ELEV    - ELEVATION OF STATION FROM REPORT HEADER
!
      REAL    SHUAHR,SESAHU
      EXTERNAL SHUAHR,SESAHU
!*
!----------------------------------------------------------------------
!
!
!
      include "maxres.cdk90"
      include "brpelem.cdk90"
!
      INTEGER IDXPN,IDXDR,IDXTD,IDXVT,IDXTS,IDXTM,IDXSD,L,IDXTT,IDXZEN
      INTEGER IDXANO,XFLAG,IT,BFLAGS2,IITYP,MARKGEN,BITBLAK,DEMKPRT
      INTEGER DESCTM,DESCSD,IMXANO,IMXTM,IMXVT,IMXDR,MARKBL,IDXSI,IDXP12
      INTEGER DESMKTM,DESMKSD,DESMKVT,DESMKDR,DSIGNIF,DESMKTT
      INTEGER DESZEN,DESCPS,IDXPS,DESCHR,COUNTR,LLL
      INTEGER DESCANO,DESMKAN,IDXPR,IDXPRT,DESCPR6,DESCPRT,DEMKPR6
      INTEGER DESCSSSA,DESMSSS
      REAL    DDD,DGTORD,SPEED,THETA,TMTD,ESOBS,LPROFFS,PRDATA,DESCP12
      REAL    SPECIFIC,LNPS,HR,SALOFF
      LOGICAL QOMITED,QBLACKL,QH2OANDICE,QPASSTT
      include "itmdecl.cdk90"
      DATA DESCTM,DESCSD,DESCANO,DESCPR6,DESCPRT,BITBLAK,MARKBL,MARKGEN                 &
          /022042,013013, 022192, 013021, 013014,      7,     8,     10/
      DATA DESMKTM,DESMKSD,DESMKVT,DESMKDR,DESMKTT,DSIGNIF,DESMKAN                      &
          / 222042, 213013, 211012, 211011, 212001,   8003,222192/
      DATA DEMKPR6, DEMKPRT, DESCP12, DESZEN, descps, deschr, descsssa                  &
          / 213021,  213014,   13022,   7025,  10004,  13215,    22064 /
      data desmsss / 222064 /
      DATA LPROFFS, SALOFF / 1.0, 40.0 /
 
!
      include "bitdecl.cdk90"
!
!-------------------------------------------------------------------
!
      IDXSI = -1
      IDXPN = -1
      IDXDR = -1
      IDXVT = -1
      QPN   = .FALSE.
      QSTD  = .FALSE.
      QSDR  = .FALSE.
      QSVT  = .FALSE.
      QDELETE = .TRUE.
!
      QOMITED = .FALSE.
      DGTORD = ACOS(-1.)/180.
!
!_____FILL ARRAY ADATA WITH MISSING INDICATOR
!     FILL ARRAY OBSERR WITH ZERO
!
      DO 10 IT=1,ITEMS
        ADATA(1,IT) = -1000000.
        OBSERR(1,IT) = 0.
   10 CONTINUE
!
!_____CONSISTENCY CHECK.  SHIPS MUST BE IN WATER.
!
      IF (IDTYP .EQ. 6 .AND. QLAND) THEN
        GFLGS = IBSET(GFLGS,BITBLAK)
        WRITE(6,630) CIDENT,DLT,DLO
      ELSE
!
        IF (CITRES(ITEMZ) .EQ. 'PN') THEN
!
!_____FIND THE INDICES OF THE DATA PERTINENT TO THE MSL ANALYSIS
!
          DO 20 I = 1,NELDS
            IF(DATAELM(I).EQ.ELEMENT(ELMPN )) IDXPN  = I
            IF(DATAELM(I).EQ.ELEMENT(ELMSDR)) IDXDR  = I
            IF(DATAELM(I).EQ.ELEMENT(ELMSVT)) IDXVT  = I
 20       CONTINUE
          IF(IDXPN .NE. -1) QPN   = .TRUE.
          IF(IDXDR .NE. -1) QSDR  = .TRUE.
          IF(IDXVT .NE. -1) QSVT  = .TRUE.
          DO 30 I=1,NELMA
            IF (ELMARK(I) .EQ. DESMKVT) IMXVT = I
            IF (ELMARK(I) .EQ. DESMKDR) IMXDR = I
 30       CONTINUE
!
!_______DECODER LES VENTS.
!       CHANGER DIRECTION VITESSE EN M/S A
!       COMPOSANTES U,V (NOEUDS) PAR RAPPORT A PS (DGRW)
!
          QUSEUV = .TRUE.
          IF (IDTYP .EQ. 5 .AND. .NOT. BTEST(GFLGS,1)) QUSEUV = .FALSE.
          IF (CITRES(ITEMU).NE.'YY' .AND. QUSEUV) THEN
            IF(QSDR .AND. QSVT) THEN
              QDELETE = .FALSE.
              DDD   = FLOAT(TBVALD(IDXDR,1,1))
              SPEED = TBVALD(IDXVT,1,1)*0.1*CONVV
!
!___________REJETE UN VENT AVEC UNE DIRECTION DE 000 ET UNE
!           VITESSE NON NULLE
!___________REJETE UN VENT AVEC UNE DIRECTION NEGATIVE OU PLUS GRANDE QUE 360.
!           SI LA VITESSE EGALE ZERO, ON ASSUME QUE LE VENT EST CALME.
!
              IF (SPEED.EQ.0.0) THEN
                DDD = 0.
              ENDIF
!
              IF ((DDD.GT.360. .OR. DDD.LT.0.) .OR.                                     &
                  (DDD.EQ.0. .AND. SPEED.GT.0.)) THEN
                IF (DDD .GT. 998. .AND. SPEED .LT. 5.0) THEN
                  SPEED = 0.0
                ELSE
                  WRITE(6,*) ' SFCDECO-VENT REJETE-STN-LT-LO-DIR-VIT ',                 &
                            CIDENT,DLT,DLO,DDD,SPEED
                  DDD   = XMSDATA
                  SPEED = XMSDATA
                  MARKER(IMXVT) = IBSET(MARKER(IMXVT),MARKBL)
                  MARKER(IMXDR) = IBSET(MARKER(IMXDR),MARKBL)
                  GFLGS = IBSET(GFLGS,BITBLAK)
                ENDIF
              ENDIF
!
              IF(DDD .NE. XMSDATA .AND.                                                 &
                .NOT.(DDD .EQ. 0. .AND. SPEED .NE. 0.).AND.                             &
                .NOT.(DDD .NE. 0. .AND. SPEED .EQ. 0.))    THEN
                IF (DLT .GE. -0.0001) THEN
                  THETA=(DGRW + DLO -DDD)*DGTORD
                ELSE
                  THETA=(-DGRW+180. - DLO -DDD)*DGTORD
                ENDIF
                ADATA(1,ITEMU)=SPEED*COS(THETA)
                ADATA(1,ITEMV)=SPEED*SIN(THETA)
              ENDIF
            ENDIF
          ENDIF
!
!_______DECODE MEAN SEA LEVEL PRESSURE
!
          IF (QPN) THEN
            ADATA(1,ITEMZ) = TBVALD(IDXPN,1,1) * 0.1
            QDELETE = .FALSE.
          ENDIF
        ENDIF
!
!_______DECODE THE SURFACE TEMPERATURE AND CONVERT TO CELCIUS
!
        IF (CITRES(ITEMT) .EQ. 'TS') THEN
          IDXTS = -1
          IDXTT = -1
          DO 21 I=1, NELDS
            IF(DATAELM(I).EQ.ELEMENT(ELMTS )) IDXTS  = I
            IF(DATAELM(I).EQ.ELEMENT(ELMTT))  IDXTT  = I
            IF(DATAELM(I).EQ.DSIGNIF)         IDXSI  = I
 21       CONTINUE
          IF (IDXSI .NE. -1) THEN
            IF (TBVALD(IDXSI,1,1) .EQ.0) IDXTS = IDXTT
          ENDIF
          IF (IDXTS .NE. -1) THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMT) = TBVALD(IDXTS,1,1)*0.1 - CONTT
          ENDIF
          IF (IDXTT .NE. -1 .AND. CITRES(ITEMH) .EQ. 'HR') THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMT) = TBVALD(IDXTT,1,1)*0.1 - CONTT
          ENDIF
        ENDIF
!
!_______DECODE T-TD
!
        IF (CITRES(ITEMH) .EQ. 'ES') THEN
          IDXTS = -1
          IDXTD = -1
          DO 26 I=1, NELDS
            IF(DATAELM(I).EQ.ELEMENT(ELMTD )) IDXTD  = I
            IF(DATAELM(I).EQ.ELEMENT(ELMTS )) IDXTS  = I
 26       CONTINUE
!
          IF (IDXTD .NE. -1 .AND. IDXTS .NE. -1) THEN
            QDELETE = .FALSE.
            TMTD  = BDATA(IDXTS) - BDATA(IDXTD)
            ESOBS = TMTD
            ESOBS = MIN (30.0, ESOBS)
            ESOBS = MAX (00.0, ESOBS)
            ADATA(1,ITEMH) = ESOBS
            NELDS = NELDS + 1
            BDATA(NELDS) = ESOBS
            NELMA = NELMA + 1
            MARKER(NELMA) = IBSET(0,MARKGEN)
            DATAELM(NELDS) = ELEMENT(ELMES)
            ELMARK(NELMA) = MARCON + ELEMENT(ELMES)
          ENDIF
        ENDIF
!
!_______DECODE TD
!
        IF (CITRES(ITEMH) .EQ. 'TD') THEN
          IDXTD = -1
          DO 28 I=1, NELDS
            IF(DATAELM(I).EQ.ELEMENT(ELMTD )) IDXTD  = I
 28       CONTINUE
!
          IF (IDXTD .NE. -1) THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMH) = BDATA(IDXTD) - CONTT
          ENDIF
        ENDIF
!
!_______DECODE TT2M
!
        IF (CITRES(ITEMT) .EQ. 'TT2M') THEN
          IDXTS = -1
          IDXTT = -1
          DO 29 I=1, NELDS
            IF(DATAELM(I).EQ.ELEMENT(ELMTS )) IDXTS  = I
            IF(DATAELM(I).EQ.ELEMENT(ELMTT))  IDXTT  = I
            IF(DATAELM(I).EQ.DSIGNIF)         IDXSI  = I
 29       CONTINUE
          IF (IDXSI .NE. -1) THEN
            IF (TBVALD(IDXSI,1,1) .EQ.0) IDXTS = IDXTT
          ENDIF
          IF (IDXTS .NE. -1) THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMT) = TBVALD(IDXTS,1,1)*0.1 - CONTT
          ENDIF
          IF (IDXTT .NE. -1 .AND. CITRES(ITEMH) .EQ. 'HR') THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMT) = TBVALD(IDXTT,1,1)*0.1 - CONTT
          ENDIF
        ENDIF
!
!_____DECODE SEA-SURFACE TEMPERATURE
!
        IF (CITRES(ITEMT) .EQ. 'TM') THEN
          IDXTM = -1
          IDXANO = -1
          IDXTT = -1
          IDXSI = -1
          IDXZEN = -1
          IMXANO = -1
          IMXTM = -1
          DO 40 I=1,NELDS
            IF(DATAELM(I).EQ. DESCTM)        IDXTM = I
            IF(DATAELM(I).EQ. DESCANO)       IDXANO= I
            IF(DATAELM(I).EQ.ELEMENT(ELMTT)) IDXTT = I
            IF(DATAELM(I).EQ.DSIGNIF)        IDXSI  = I
            IF(DATAELM(I).EQ. DESZEN)        IDXZEN = I
 40       CONTINUE
          IF (IDXSI .NE. -1) THEN
            IF ((IDTYP .EQ. 7 .OR. IDTYP .EQ. 8)                                        &
               .AND. TBVALD(IDXSI,1,1) .EQ. 0) IDXTM = IDXTT
          ENDIF
          IF(IDXTM .NE. -1) THEN
            QBLACKL = BTEST(GFLGS,BITBLAK)
            IF (.NOT. QBLACKL) THEN
              DO 50 I = 1,NELMA
                IF(ELMARK(I).EQ. DESMKAN) IMXANO = I
                IF(ELMARK(I).EQ. DESMKTM) IMXTM = I
 50           CONTINUE
              IF (IDXANO .NE. -1) THEN
                QDELETE = .FALSE.
                ADATA(1,ITEMT) = BDATA(IDXANO)
                IF (IDXZEN .NE. -1 .AND. (CIDENT(1:4) .EQ. 'ATSR' .OR.                  &
                                         CIDENT(1:7) .EQ. 'ENVISAT' .OR.                &
                      (IDTYP .EQ. 8 .AND. CIDENT(1:2) .EQ. 'PD'))) THEN
                  IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
!                   TYPE 21  ATSR - DAY
                    IDTYP = 21
                  ELSE
!                   TYPE 22  ATSR - NIGHT
                    IDTYP = 22
                  ENDIF
                ENDIF
                IF (IDXZEN .NE. -1 .AND. (CIDENT(1:4) .EQ. 'NOAA' .OR.                  &
                                          CIDENT(1:3) .EQ. 'MET')) THEN
                  IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
!                   TYPE 23  MCSST - DAY
                    IDTYP = 23
                  ELSE
!                   TYPE 24  MCSST - NIGHT
                    IDTYP = 24
                  ENDIF
                ENDIF
                IF (CIDENT(1:4) .EQ. 'AMSR') THEN
!                 TYPE 17  AMSR SST
                  IDTYP = 17
                ENDIF
                IF (CIDENT(1:4) .EQ. 'TRMM') THEN   
!                 TYPE 20  TRMM SST                  
                  IDTYP = 20
                ENDIF
                IF (CIDENT(1:4) .EQ. 'WSAT') THEN
!                 TYPE 15  WSAT SST
                  IDTYP = 15
                ENDIF
                IF (CIDENT(1:4) .EQ. 'MODI') THEN
!                 TYPE 26  MODIS 4u
                  IDTYP = 26
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
!
!_____DECODE SEA-SURFACE TEMPERATURE BIAS
!
        IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
          IDXANO = -1
          IDXTM = -1
          IMXANO = -1
          IMXTM = -1
          IDXZEN = -1
          DO 90 I=1,NELDS
            IF(DATAELM(I).EQ. DESCTM)        IDXTM = I
            IF(DATAELM(I).EQ. DESCANO)       IDXANO= I
            IF(DATAELM(I).EQ.ELEMENT(ELMTT)) IDXTT = I
            IF(DATAELM(I).EQ.DSIGNIF)         IDXSI  = I
            IF(DATAELM(I).EQ. DESZEN)         IDXZEN = I
 90       CONTINUE
          IF ((IDTYP .EQ. 7 .OR. IDTYP .EQ. 8)                                          &
               .AND. TBVALD(IDXSI,1,1) .EQ. 0) IDXTM = IDXTT
          IF(IDXTM .NE. -1) THEN
            QBLACKL = BTEST(GFLGS,BITBLAK)
            IF (.NOT. QBLACKL) THEN
              DO 95 I = 1,NELMA
                IF(ELMARK(I).EQ. DESMKAN) IMXANO = I
                IF(ELMARK(I).EQ. DESMKTM) IMXTM = I
 95           CONTINUE
              IF (IDXANO .NE. -1) THEN
                QDELETE = .FALSE.
                ADATA(1,ITEMT) = BDATA(IDXANO)
                IF (IDXZEN .NE. -1 .AND. (CIDENT(1:4) .EQ. 'ATSR' .OR.                  &
                      (IDTYP .EQ. 8 .AND. CIDENT(1:2) .EQ. 'PD'))) THEN
                  IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
!                   TYPE 21  ATSR - DAY
                    IDTYP = 21
                  ELSE
!                   TYPE 22  ATSR - NIGHT
                    IDTYP = 22
                  ENDIF
                ENDIF
                IF (IDXZEN .NE. -1 .AND. (CIDENT(1:4) .EQ. 'NOAA' .OR.                  &
                                          CIDENT(1:3) .EQ. 'MET')) THEN
                  IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
!                   TYPE 23  MCSST - DAY
                    IDTYP = 23
                  ELSE
!                   TYPE 24  MCSST - NIGHT
                    IDTYP = 24
                  ENDIF
                ENDIF
                IF (CIDENT(1:4) .EQ. 'AMSR') THEN
!                 TYPE 17  AMSR SST
                  IDTYP = 17
                ENDIF
                IF (CIDENT(1:4) .EQ. 'TRMM') THEN   
!                 TYPE 20  TRMM SST                  
                  IDTYP = 20
                ENDIF
                IF (CIDENT(1:4) .EQ. 'WSAT') THEN
!                 TYPE 15  WSAT SST
                  IDTYP = 15
                ENDIF
                IF (CIDENT(1:4) .EQ. 'MODI') THEN
!                 TYPE 26  MODIS 4u
                  IDTYP = 26
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
!
!_____DECODE SEA-SURFACE SALINITY
!
        IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
          IDXANO = -1
          IMXANO = -1
          DO 43 I=1,NELMA
            IF (ELMARK(I).EQ. DESMSSS) IDXANO = I
 43       CONTINUE
          IF ( .not. BTEST(MARKER(IDXANO),8)) THEN
            DO 45 I=1,NELDS
              IF(DATAELM(I).EQ. DESCSSSA) IDXANO = I
 45         CONTINUE
            IF (IDXANO .NE. -1) THEN
              QDELETE = .FALSE.
              ADATA(1,ITEMT) = BDATA(IDXANO) - SALOFF
            ENDIF
          ENDIF
        ENDIF
!
!_____DECODE THE SNOW DEPTH
!
        IF (CITRES(ITEMH) .EQ. 'SD') THEN
          IDXSD = -1
          DO 60 I=1, NELDS
            IF (DATAELM(I) .EQ. DESCSD) IDXSD = I
 60       CONTINUE
          IF (IDXSD .NE. -1) THEN
            QDELETE = .FALSE.
!
!___________DECODE PATCHY SNOW (DEPTH -0.02 METRES) AND
!           A TRACE OF SNOW (DEPTH -0.01 METRES) AS 1CM OF SNOW
!
            IF (BDATA(IDXSD) .LT. -0.005)BDATA(IDXSD) = 0.01
            ADATA(1,ITEMH) = BDATA(IDXSD)*100.0
          ENDIF
        ENDIF
!
!_____DECODE THE PRECIPITATION
!
        IF (CITRES(ITEMH) .EQ. 'PR') THEN
          IDXPR = -1
          IDXP12 = -1
          IDXPRT = -1
          DO 65 I=1, NELDS
            IF (DATAELM(I) .EQ. DESCPR6) IDXPR = I
            IF (DATAELM(I) .EQ. DESCP12) IDXP12 = I
            IF (DATAELM(I) .EQ. DESCPRT) IDXPRT = I
 65       CONTINUE
          IF (IDXPR .NE. -1) THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMH) = BDATA(IDXPR)
          ELSE IF (IDXPRT .NE. -1) THEN
!         CONVERT FROM PRECIP RATE (MM/S) TO 6 HOUR ACCUMULATION (MM)
            ADATA(1,ITEMH) = 6.*60.*60.*BDATA(IDXPRT)
            IF (IDXP12 .NE. -1) THEN
              IF (ADATA(1,ITEMH) .GT. BDATA(IDXP12))THEN
                WRITE(6,625)ADATA(1,ITEMH),BDATA(IDXP12)
 625            FORMAT('6H PCPN COMPUTED FROM RAIN RATE > REPORTED 12H',                &
                       ' PCPN. USING 12H PCPN. 6HPCPN=',F8.2,                           &
                       ', 12HPCPN=',F8.2)
                QDELETE = .FALSE.
                ADATA(1,ITEMH) = BDATA(IDXP12)
              ENDIF
            ENDIF
          ENDIF
          IF (.NOT.(IDXPR .EQ. -1 .AND. IDXPRT .EQ. -1)) THEN
!
!___________THE PRECIP DATA FROM BURP IS NOW IN UNITS OF MM.
!           PRECISION OF SYNOPTIC PRECIPITATION MEASUREMENTS IS 0.1MM.
!           TRACE PRECIP IS CODED AS -0.1MM.
!           FOR TAKING LOGARITHMS OF PRECIP FIELD, ASSUME AN OFFSET IS
!           APPLIED WITH A VALUE OF LPROFFS.
!           A TRANSFORM IS THEREFORE APPLIED TO PRECIPITATION WITH THE
!           FORM ALOG(PRECIP + OFFSET).
!           AFTER ANALYSIS OF PRECIP. THE INVERSE TRANSFORM MUST BE
!           APPLIED.
!
!           DO LOG TRANSFORM, ADDING OFFSET LPROFFS
!
            PRDATA = MAX(ADATA(1,ITEMH),0.0) + LPROFFS
            ADATA(1,ITEMH) = ALOG(PRDATA)
          ENDIF
        ENDIF
!
!_____DECODE STATION ELEVATION
!
        IF (CITRES(ITEMH) .EQ. 'DM') THEN
          ADATA(1,ITEMH) = 10.*ALOG(FLOAT(ELEV))
          QDELETE = .FALSE.
          NELDS = NELDS + 1
          DATAELM(NELDS) = 7001
          BDATA(NELDS) = FLOAT(ELEV - 400)
          NELMA = NELMA + 1
          ELMARK(NELMA) = 207001
          MARKER(NELMA) = IBSET(0,MARKGEN)
        ENDIF
!
!_____DECODE WIND SPEED AND MSL FOR SHIPS, BUOYS AND DRIFTERS
!
        IF (CITRES(ITEMH) .EQ. 'UV') THEN
          IF (IDTYP .NE. 5 .AND. IDTYP .NE. 7 .AND.                                     &
              IDTYP .NE. 8) THEN
            DO 70 I=1, NELDS
              IF (DATAELM(I) .EQ. ELEMENT(ELMSVT)) IDXVT = I
              IF (DATAELM(I) .EQ. ELEMENT(ELMPN))  IDXPN = I
 70         CONTINUE
            IF (IDXVT .NE. -1) THEN
              QDELETE = .FALSE.
              ADATA(1,ITEMH) = TBVALD(IDXVT,1,1) * 0.1
            ENDIF
            IF (IDXPN .NE. -1) THEN
              QDELETE = .FALSE.
              ADATA(1,ITEMZ) = TBVALD(IDXPN,1,1) * 0.1
            ENDIF
          ENDIF
        ENDIF
!
!_____DECODE TEMPERATURE, PRESSURE AND DEWPOINT TO COMPUTE
!     RELATIVE HUMIDITY
!
        IF (CITRES(ITEMH) .EQ. 'HR') THEN
          QH2OANDICE = .FALSE.
          QPASSTT = .TRUE.
          IDXPS = -1
          IDXTS = -1
          IDXTD = -1
          DO 80 I=1, NELDS
            IF(DATAELM(I).EQ.ELEMENT(ELMTD )) IDXTD  = I
            IF(DATAELM(I).EQ.ELEMENT(ELMTS )) IDXTS  = I
            IF(DATAELM(I).EQ.DESCPS         ) IDXPS  = I
 80       CONTINUE
          IF (IDXTD .NE. -1 .AND. IDXTS .NE. -1 .AND. IDXPS .NE. -1)                    &
                                                                 THEN
            QDELETE = .FALSE.
            TMTD  = BDATA(IDXTS) - BDATA(IDXTD)
            ESOBS = TMTD
            ESOBS = MIN (30.0, ESOBS)
            ESOBS = MAX (00.0, ESOBS)
            lnps = 0.
            SPECIFIC = SESAHU(ESOBS,BDATA(IDXTS),BDATA(IDXPS),LNPS,0,                   &
                              QPASSTT,QH2OANDICE)
            HR = SHUAHR(SPECIFIC,BDATA(IDXTS),BDATA(IDXPS),LNPS,0,                      &
                        QPASSTT,QH2OANDICE)
            ADATA(1,ITEMH) = HR
            NELDS = NELDS + 1
!
!___________burp unit for relative humidity is percent
!
            BDATA(NELDS) = HR*100.
            NELMA = NELMA + 1
            MARKER(NELMA) = IBSET(0,MARKGEN)
            DATAELM(NELDS) = DESCHR
            ELMARK(NELMA) = MARCON + DESCHR
          ENDIF
        ENDIF
      ENDIF
!
      IITYP = IDTYP
      IF (IITYP.LT.1 .OR. IITYP.GT.MAXIDTP) IITYP = MAXIDTP
!
!___SET INTERNAL O. A. FLAGS
!
      BFLAGS(1,1) = IITYP
!
      BFLAGS2 = 0
      DO 350 IT = 1,ITEMS
!
!_______SET INTERNAL OA FLAGS
!       CHECK FOR OBJECTIVE BOGUS
!       CHECK FOR MISSING DATA
!
        QOMITED = .FALSE.
        IF (ADATA(1,IT).LT.-999999.) THEN
          QOMITED = .TRUE.
          IF (CITRES(IT).NE.'YY') THEN
            COUNTR = 0
            DO LLL = 1,ITEMS
              IF (CITRES(LLL) .NE. 'YY') COUNTR = COUNTR + 1
            ENDDO
            IF (COUNTR .EQ. 1) THEN
              QDELETE = .TRUE.
!              WRITE(6,600)CIDENT,CITRES(IT),ADATA(1,IT)
 600          FORMAT('REJECTING REPORT FROM ',A9,' FOR ITEM:',A4,                       &
                     ' DUE TO DATA=',F9.0)
            ENDIF
          ENDIF
        ENDIF
        IF (.NOT. QOMITED) THEN
          LSTREP(IITYP,IT,1) = LSTREP(IITYP,IT,1) + 1
        ELSE
          XFLAG = 0
          CALL MVBITS (BOMITED,0,7,XFLAG,7*MAX0(0,(IT-2)))
          BFLAGS2 = IOR(XFLAG,BFLAGS2)
        ENDIF
  350 CONTINUE
      BFLAGS(2,1) = BFLAGS2
!
 605  FORMAT (' FLAG WORD ',10X,O20)
 610  FORMAT(8X,5F10.2)
 630  FORMAT(' SHIP REPORT ',A9,', WITH LAT=',F7.1,                                     &
             ', AND LONG=',F7.1,' IS OVER LAND. NOT USED.')
!
!
      RETURN
      END
