      subroutine doclus(CLUSNO,NCLS,IDTYP,CLUS,ICOORD,CMOT3,BFLAGS,                     &
                        LVRES,LEV1,LEV2,MAXLEV,ITEMS,IOUTDER,QLIST,                     &
                        OBSERR,COMPAT,AGRMNTS,QCOPY,SUPOBS,SUPERR,                      &
                        SUPLEV1,SUPLEV2,SUPCOO,SUPFLG,CSPUSD,NUMREP,                    &
                        IDSUOA,IDSUBP,RDTODG,DGRW,NSUP,GSUP,GUSED,                      &
                        GCLUSR,ANTIME,DATE,RUNN,BUFOUT,LNMX,BFAM,                       &
                        BDESC,BTYPD,BTYPM,NBITD,NBITM,XMSDATA,CSUP,                     &
                        CITRES)
      include "impnone.cdk90"
!
      INTEGER ANTIME,CLUSNO,IDSUOA,IDSUBP,IDTYP,ITEMS,MAXLEV,NCLS,NSUP
      INTEGER DATE,GSUP,GUSED,GCLUSR,LEV1(NCLS),LEV2(NCLS),LNMX,RUNN
      INTEGER BFAM,BDESC,BTYPD,BTYPM,NBITD,NBITM,NUMREP
      INTEGER AGRMNTS(NCLS), BUFOUT(LNMX),ICOORD(3,NCLS),LVRES(MAXLEV)
      INTEGER BFLAGS(2,MAXLEV,NCLS), IOUTDER, SUPFLG(2,MAXLEV,NCLS)
      INTEGER SUPCOO(3,NCLS),SUPLEV1(NCLS),SUPLEV2(NCLS)
      REAL    CLUS(MAXLEV,2*ITEMS+2,NCLS)
      REAL    SUPOBS(MAXLEV,2*ITEMS+2,NCLS),SUPERR(MAXLEV,ITEMS,NCLS)
      REAL    OBSERR(MAXLEV,ITEMS,NCLS)
      REAL    DGRW,RDTODG,XMSDATA
      LOGICAL QLIST(NCLS), QCOPY(NCLS)
      LOGICAL COMPAT(NCLS,NCLS)
      CHARACTER *9 CMOT3(NCLS),CSPUSD(NUMREP),CSUP(NCLS)
      CHARACTER *4 CITRES(ITEMS)
!
!AUTHOR   - B. BRASNETT MAY 87
!
!ARGUMENTS
!    I    - CLUSNO  - CLUSTER NUMBER
!    I    - NCLS    - NUMBER OF REPORTS IN THE CLUSTER
!    I    - IDTYP   - TYPE OF THE OBSERVATIONS IN THE CLUSTER
!    I    - CLUS    - DATA FROM THE CLUSTERED REPORTS
!    I    - ICOORD  - LATITUDES LONGITUDES AND HRS OF CLUSTERED REPORTS
!    I    - CMOT3   - VECTOR CONTAINING NAME OF EACH STATION
!                     IN THE CLUSTER
!    I    - BFLAGS  - INFORMATION FOR EACH OF THE CLUSTERED REPORTS
!    I    - LVRES   - VECTOR OF STANDARD LEVELS
!    I    - LEV1    - FIRST LEVEL OF THE CLUSTERED REPORTS
!    I    - LEV2    - LAST LEVEL OF THE CLUSTERED REPORTS
!    I    - MAXLEV  - MAXIMUM NUMBER OF LEVELS POSSIBLE
!    I    - ITEMS   - NUMBER OF ITEMS
!    I    - IOUTDER - UNIT NUMBER OF DERIVATE FILE FOR SUPEROBS
!   I/O   - QLIST   - FLAGS FOR EACH ELEMENT OF THE CLUSTER.
!                     TRUE: REPORT WAS USED TO FORM A SUPEROB
!                     FALSE:REPORT WAS NOT USED TO FORM A SUPEROB
!    I    - OBSERR  - OBSERVATION ERROR
!    I    - COMPAT  - WORK FIELD (TYPE LOGICAL)
!    I    - AGRMNTS - WORK ARRAY (TYPE INTEGER)
!    I    - QCOPY   - WORK ARRAY (TYPE LOGICAL)
!    O    - SUPOBS  - ARRAY TO CONTAIN THE DATA FOR THE
!                     SUPEROBSERVATIONS
!    O    - SUPERR  - ARRAY TO CONTAIN THE OBSERVATIONAL ERRORS
!                     FOR THE SUPEROBSERVATIONS
!    O    - SUPLEV1 - ARRAY TO CONTAIN THE LEV1 VALUES FOR THE SUPEROBS
!    O    - SUPLEV2 - ARRAY TO CONTAIN THE LEV2 VALUES FOR THE SUPEROBS
!    O    - SUPCOO  - ARRAY TO CONTAIN THE COORDINATES OF THE SUPEROBS
!    O    - SUPFLG  - THE BFLAGS FOR EACH OF THE SUPEROBSERVATIONS
!    O    - CSPUSD  - VECTOR CONTAINING THE NAME OF THE SUPEROB
!                     TO WHICH EACH OF THE USED REPORT BELONGS
!    I    - NUMREP  - DIMENSION SPECIFIED AS AN EXECUTION-TIME
!                     PARAMETER FOR ARRAYS OF OBSERVATIONS
!    I    - IDSUOA  - IDTYP OF SUPEROBSERVATION (OA)
!    I    - IDSUBP  - IDTYP OF SUPEROBSERVATION (BURP)
!    I    - DGRW    - ANGLE BETWEEN THE X AXIS AND GREENWICH
!    I    - RDTODG  - CONSTANT (=180./PI)
!    O    - NSUP    - NUMBER OF SUPEROBSERVATIONS IN ONE CLUSTER
!   I/O   - GSUP    - GLOBAL COUNTER OF SUPEROBSERVATIONS
!   I/O   - GUSED   - GLOBAL COUNTER OF USED OBSERVATIONS
!   I/O   - GCLUSR  - GLOBAL COUNTER OF NUMBER OF CLUSTERS
!                     GIVING RISE TO SUPEROBSERVATIONS
!    I    - ANTIME  - ANALYSIS TIME
!    I    - DATE    - DATE STAMP READ FROM IOUTDER
!    I    - RUNN    - RUN NUMBER
!   I/O   - BUFOUT   - WORKING ARRAY
!    I    - LNMX    - MAXIMUM LENGTH OF ARRAY BUFOUT
!    I    - BFAM    - FAMILY OF BLOCS READ FROM IOUTDER
!    I    - BDESC   - DESCRIPTION OF BLOCS READ FROM IOUTDER
!    I    - BTYPD   - BTYPE DES BLOCS DE DONNEES DES SUPEROBS
!    I    - BTYPM   - BTYPE DES BLOCS DE MARQUEURS DES SUPEROBS
!    I    - NBITD   - NUMBER OF BITS FOR EACH ELEMENT IN DATA BLOCS
!    I    - NBITM   - NUMBER OF BITS FOR EACH ELEMENT IN INDICATOR BLOCS
!    O    - CSUP    - LIST OF THE NAMES OF THE SUPEROBS FORMED
!
      INTEGER  MRBADD,MRBCOL,MRBCVT,MRBDCL,MRBINI,MRFPUT
      EXTERNAL MRBADD,MRBCOL,MRBCVT,MRBDCL,MRBINI,MRFPUT
      EXTERNAL BRPSUP,GENSUP,SFBSUP,JDATEC,DATEC
!
!*
!-----------------------------------------------------------------------
!
      include "brpmarq.cdk90"
      include "brpparm.cdk90"
      include "brpelem.cdk90"
!
      INTEGER ELDALT(MXELM),ELMALT(MXELM),LSELM(MXELM)
      INTEGER MARIALT(MXELM*MXVAL*MXNT),TBVALD(MXELM*MXVAL*MXNT)
      INTEGER IER,LVFL,LV1,LV2,IDUM2,JULI,JUL50,YEAR,MONTH,DAY
      INTEGER LSTUSED,NUMUSED,NCLS2,ITEMP1,ITEMP2
      INTEGER LEV,I,KK,N,NNN,NUSED,IDUM,IHRE,J
      INTEGER DRCV,DX,DY,ELEV,GFLGS,LATI,LONG,OARS,TEMPS
      INTEGER NNSUP,NXAUX,SUP,XAUX
      INTEGER BKNO,BIT0,DATYP,NELDA,NELMA,NVALDA
      REAL    CUTOFF(5),DONIALT(MXELM*MXVAL*MXNT),XMISS
      LOGICAL QPRESEN(5)
      CHARACTER *3 CNUM,CSUTYP(24)
      CHARACTER *9 CIDENT
!
      include "itmdecl.cdk90"
      include "bitdecl.cdk90"
!
!
      DATA    XMISS                                                                     &
            / -4999. /
!
      DATA CSUTYP/'SRA','SRA','SPI','SPI','SSF','SSH','SAT','SSW',                      &
                  'SAR','SBO','SRB','SBY','SDB','SDS','OOP','OOP','SNB',                &
                  'SNB','SAS','SCB','GOE','MET','JAP','STM'/
!
      NNN     = GUSED
      DRCV    = 0
      DX      = 0
      DY      = 0
      OARS    = NBIT16
      SUP     = 0
      NNSUP   = 0
      XAUX    = 0
      NXAUX   = 0
!
!_____SET UP A TABLE TO LIST THE CLUSTER DATA.
!
      WRITE(66,604)
 604  FORMAT(//)
      WRITE(66,605)
 605  FORMAT(1X, 109('*'))
      DO I=1,5
        CUTOFF(I) = OBSERR(LEV1(1),I,1)*2.
      end DO
      WRITE(66,610) CLUSNO,(CUTOFF(KK),KK=1,5),IDTYP
 610  FORMAT(' *  #',I4,'.',17X,5(F10.1,2X),2X,'OBSERVATION TYPE',I2,                   &
             '. *')
      WRITE(66,605)
      DO I=1,NCLS
        DO LEV=LEV1(I),LEV2(I)
          ITEMP1 = ICOORD(1,I) - 9000
          ITEMP2 = (ICOORD(3,I) - (ICOORD(3,I)/2400)*2400)/100
          WRITE(66,615)I,CMOT3(I),CLUS(LEV,1,I),CLUS(LEV,12,I),                         &
                       (CLUS(LEV,KK,I),KK=7,11),ITEMP2,ITEMP1,                          &
                       ICOORD(2,I)
 615      FORMAT(' * ',I2,2X,A9,7(F8.1, 2X),I4,2X,I6,2X,I6,3X,'*')
        end DO
      end DO
      WRITE(66,605)
!
      NSUP = 0
      LSTUSED = 0
      NUMUSED = 0
!
      DO I=1, NCLS
        QLIST(I) = .FALSE.
      end DO
!
!  TRAITER LES CLUSTERS ET FAIRE UNE 'SUPER OB'
!
 100  CALL GENSUP(ICOORD,CLUS,MAXLEV,QLIST,SUPOBS(1,1,NSUP+1),                          &
                  LATI,LONG,TEMPS,SUPERR(1,1,NSUP+1),SUPCOO(1,NSUP+1),                  &
                  LEV1,LEV2,NCLS,NUMUSED,COMPAT,AGRMNTS,QCOPY,OBSERR,                   &
                 ITEMS,ANTIME,CMOT3)
!
!  TEST TO SEE IF GENSUP FORMED A SUPEROBSERVATION
!
      IF (NUMUSED .GT. LSTUSED) THEN
        NUSED = NUMUSED-LSTUSED
        NSUP = NSUP + 1
        GSUP = GSUP + 1
!
        WRITE(CNUM,'(I3.3)') GSUP
        CIDENT = CSUTYP(IDTYP)//CNUM//'   '
        IF (CITRES(ITEMT) .EQ. 'TM' .AND. (IDTYP .EQ. 12 .OR.                           &
            IDTYP .EQ. 13 .OR. IDTYP .EQ. 8)) CIDENT = CMOT3(NCLS)
!
        DO I = 1,NUSED
          NNN = NNN + 1
          CSPUSD(NNN) = CIDENT
        end DO
        CSUP(NSUP) = CIDENT
!
! HANDLE OFF LEVEL SUPEROBSERVATIONS
!     FLAG OFF LEVEL REPORT (LEV1 OR LEV2 = 0) AND LOCATE
!     LVFL WITH RESPECT TO THE NEAREST ANALYSIS LEVEL
!     LEV1=0 INDICATES LVFL IS BELOW ASSIGNED ANALYSIS LEVEL
!            STORED IN LEV2
!     LEV2=0 INDICATES LVFL IS ABOVE ASSIGNED ANALYSIS LEVEL
!            STORED IN LEV1 IN THIS CASE
!
        LV1 = LEV1(AGRMNTS(1))
        LV2 = LEV2(AGRMNTS(1))
        SUPLEV1(NSUP) = LV1
        SUPLEV2(NSUP) = LV2
!        IF (IDTYP .EQ. 8 .OR. IDTYP .EQ. 9 .OR. IDTYP .EQ. 19) THEN
!          LVFL = SUPOBS(SUPLEV1(NSUP),1,NSUP) + .5
!          IF (LVRES(SUPLEV1(NSUP)) .GT. LVFL) SUPLEV2(NSUP) = 0
!          IF (LVRES(SUPLEV1(NSUP)) .LT. LVFL) SUPLEV1(NSUP) = 0
!        ENDIF
        DO LEV=LV1, LV2
          SUPFLG(1,LEV,NSUP) = BFLAGS(1,LEV,AGRMNTS(1))
          SUPFLG(2,LEV,NSUP) = BFLAGS(2,LEV,AGRMNTS(1))
          CALL MVBITS(IDSUOA,0,6,SUPFLG(1,LEV,NSUP),0)
        end DO
!
        ELEV   = 0
        GFLGS  = 0
        GFLGS = IBSET(GFLGS,12)
!
!_______WRITE OUT THE SUPER OBSERVATION
!
        DO LEV=LV1,LV2
          IDUM = LATI - 9000
          IDUM2 = (TEMPS - ((TEMPS/100)/24)*2400)/100
          WRITE(66,640) CIDENT,SUPOBS(LEV,1,NSUP),SUPOBS(LEV,12,NSUP),                  &
                       (SUPOBS(LEV,KK,NSUP),KK=7,11),                                   &
                       IDUM2,LATI,LONG,(AGRMNTS(J),J=1,NUSED)
 640      FORMAT(7X,A9, 7(F8.1, 2X), I4, 2X, I6, 2X, I6,2X,I2,                          &
                 12(1X,I2))
        end DO
!
        IDUM2 = (TEMPS/100)/24
        CALL JDATEC(JUL50,1950,1,1)
        JULI = JUL50 + IDUM2
        CALL DATEC(JULI,YEAR,MONTH,DAY)
        DATE = YEAR*10000 + MONTH*100 + DAY
        IHRE = TEMPS - IDUM2*2400
        IER = MRBINI(IOUTDER,BUFOUT,IHRE,GFLGS,CIDENT,IDSUBP,LATI,LONG,                 &
                     DX,DY,ELEV,DRCV,DATE,OARS,RUNN,SUP,NNSUP,XAUX,                     &
                     NXAUX)
!
        DO I = 1,ITEMS
          QPRESEN(I) = .FALSE.
        end DO
!
        DO LEV= LV1,LV2
          DO I  = 2,ITEMS+1
            IF(SUPOBS(LEV,I,NSUP).GT.XMISS) THEN
              QPRESEN(I-1) = .TRUE.
            ENDIF
          end DO
        end DO
!
        DO I = 1,MXELM
          ELDALT(I) = -1
          ELMALT(I) = -1
        end DO
        DO I = 1,MXELM*MXVAL*MXNT
          DONIALT(I) = XMSDATA
          MARIALT(I) = 0
        end DO
!
        IF (CITRES(ITEMT) .EQ. 'TM' .OR. CITRES(ITEMT) .EQ. 'TS') THEN
          CALL SFBSUP(ELDALT,ELMALT,DONIALT,MARIALT,NELDA,                              &
                      SUPOBS(1,1,NSUP),MAXLEV,ITEMS,DGRW,RDTODG,                        &
                      LONG,CITRES)
          NELMA = NELDA
          NVALDA = 1
        ELSE
          N = 1
          ELDALT(N) = ELEMENT(ELMPP)
          ELMALT(N) = ELEMENT(ELMPP) + MARCON
          DO I = 1,ITEMS
            IF(QPRESEN(I)) THEN
              IF(I.EQ.1) THEN
                N = N + 1
                ELDALT(N)  = ELEMENT(ELMDR)
                ELMALT(N) = ELEMENT(ELMDR) + MARCON
              ENDIF
              IF(I.EQ.2) THEN
                N = N + 1
                ELDALT(N)  = ELEMENT(ELMVT)
                ELMALT(N) = ELEMENT(ELMVT) + MARCON
              ENDIF
              IF(I.EQ.3) THEN
                N = N + 1
                ELDALT(N)  = ELEMENT(ELMGZ)
                ELMALT(N) = ELEMENT(ELMGZ) + MARCON
              ENDIF
              IF(I.EQ.4) THEN
                N = N + 1
                ELDALT(N)  = ELEMENT(ELMTT)
                ELMALT(N) = ELEMENT(ELMTT) + MARCON
              ENDIF
              IF(I.EQ.5) THEN
                N = N + 1
                ELDALT(N)  = ELEMENT(ELMES)
                ELMALT(N) = ELEMENT(ELMES) + MARCON
              ENDIF
            ENDIF
          end DO
          NELDA  = N
          NELMA  = NELDA
          NVALDA = LV2-LV1 + 1
!
          CALL BRPSUP(ELDALT,ELMALT,DONIALT,MARIALT,NELDA,NELMA,NVALDA,                 &
                      SUPOBS(1,1,NSUP),LV1,LV2,MAXLEV,ITEMS,DGRW,                       &
                      RDTODG,LONG)
        ENDIF
!
        IER  = MRBCOL(ELDALT,LSELM,NELDA)
        IER  = MRBCVT(LSELM,TBVALD,DONIALT,NELDA,NVALDA,1,1)
        DATYP = 2
        IER  = MRBADD(BUFOUT,BKNO,NELDA,NVALDA,1,BFAM,BDESC,BTYPD,                      &
                      NBITD,BIT0,DATYP,LSELM,TBVALD)
!
        IER  = MRBCOL(ELMALT,LSELM,NELMA)
        DATYP = 2
        IER  = MRBADD(BUFOUT,BKNO,NELMA,NVALDA,1,BFAM,BDESC,BTYPM,                      &
                      NBITM,BIT0,DATYP,LSELM,MARIALT)
!
        IER = MRFPUT(IOUTDER,0,BUFOUT)
        LSTUSED = NUMUSED
        NCLS2 = NCLS - NUMUSED
        IF (NCLS2 .GT. 1) GO TO 100
      ENDIF
!
!  THIS CLUSTER EXHAUSTED. INCREMENT COUNTERS AND RETURN.
!
      GUSED = GUSED + NUMUSED
      IF (NUMUSED .GT. 0) GCLUSR = GCLUSR + 1
      RETURN
      END
