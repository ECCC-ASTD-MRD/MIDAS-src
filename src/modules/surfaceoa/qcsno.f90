      SUBROUTINE QCSNO(ST1,ST2,ST3,ST4,SOG,NUM,IUSMIN,IUSMOUT,BURPREC,                  &
                       LNMX,BUFOUT,IUREJ,ELEV,NOST,BLAK,NBLAK,QCLIST,NQC)
      IMPLICIT NONE
      INTEGER NUM,IUSMIN,IUSMOUT,LNMX,IUREJ,NBLAK,NQC
      INTEGER BURPREC(LNMX),BUFOUT(LNMX)
      REAL    ST1(NUM),ST2(NUM),ST3(NUM),ST4(NUM),SOG(NUM),ELEV(NUM)
      REAL    NOST(NUM)
      CHARACTER *9 BLAK(NBLAK)
      CHARACTER *9 QCLIST(NQC)
!
!AUTHOR: B. BRASNETT  OCT. 1995
!
!REVISION: D. CHARPENTIER OCT. 2022
!          REJECT CANADIAN AUTOMATIC STATIONS (CODTYP=144)
!          WHEN TRIAL FIELD (INSTEAD OF SDNO) IS LESS THAN 1 CM
!          B. BILODEAU NOV. 2022
!          REJECT STATIONS FROM QUALITY CONTROLLED LIST
!
!PURPOSE:  CHECKS CONSISTENCY OF SNOW REPORTS WHEN THERE WAS
!          NO SNOW PRESENT PREVIOUSLY.  REPORTS WHICH ARE FOUND
!          TO BE INCONSISTENT WITH OTHER INFORMATION ARE REMOVED
!          FROM THE FILE.  ALSO REMOVES OBSERVATIONS WHICH ARE NOT
!          WITHIN SOME THRESHOLD OF THE MEAN TOPOGRAPHY
!
!ARGUMENTS:
!  I   ST1,ST2,ST3,ST4 - ANALYZED SURFACE TEMPERATURES FOR THE PAST 18H
!                        (EVERY 6H) INTERPOLATED TO THE STATIONS
!  I   SOG         - SNOW ON THE GROUND FROM THE MOST RECENT
!                    SNOW ANALYSIS (12H OLD) INTERPOLATED TO STATIONS
!  I   NUM         - NUMBER OF STATIONS ON BURP FILE
!  I   IUSMIN      - UNIT NUMBER OF INPUT BURP FILE
!  I   IUSMOUT     - UNIT NUMBER OF OUTPUT BURP FILE
!  I   BURPREC     - WORK ARRAY
!  I   LNMX        - LENGTH OF BURPREC
!  I   IUREJ       - UNIT NUMBER OF REJECT FILE
!  I   ELEV        - TOPOGRAPHY FIELD INTERPOLATED TO EACH STATION
!  I   NOST        - ANALYSIS WITH NO STATION DATA USED (VALID AT THE
!                    TIME OF THE CURRENT OBSERVATIONS)
!
!IMPLICITS:
      INTEGER MXELM,MXVAL,MXBLKS
      PARAMETER (MXELM=32, MXVAL=43, MXBLKS=8)
!
!EXTERNALS:
      INTEGER MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFDEL,MRBLOC,MRBPRM,MRFCLS
      EXTERNAL MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFDEL,MRBLOC,MRBPRM,MRFCLS
      INTEGER MRBXTR,MRBCVT,MRBDCL,MRBTYP,MRFPUT,MRBREP,MRBUPD,MRFOPN
      EXTERNAL MRBXTR,MRBCVT,MRBDCL,MRBTYP,MRFPUT,MRBREP,MRBUPD,MRFOPN
      INTEGER MRFGOR,MRBINI,MRBADD
      EXTERNAL MRFGOR,MRBINI,MRBADD
!***********************************************************************
!
      REAL    SNOW,TSLIM,DBELEV,DELTAZ,DIFF,XMSDATA,LWRLIM,SNODIF
      INTEGER NSTN,NSUP,IER,HANDLE,TEMPS,GFLGS,IDTYP,LATI,LONG,DX,DY
      INTEGER ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,XAUX,NXAUX,II,CURBLK
      INTEGER CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0,COUNT
      INTEGER DATYP,LNAT,LTYP,LSTYP,DESCSNO,INDSNO,I,IOB,UNREP,NREJ
      INTEGER DESCP12,DESCP24,INDP12,INDP24,P12,P24,DESCMK,MBLKNO,IMKS
      INTEGER NSMALL,DBLKNO,NUMMODEL,NUMLAST,NUMBLAK,NUMQUALCTRL,BTYPDVU,BTYPMVU,BKNOUT
      INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
      INTEGER MARKER(MXELM)
      REAL    BDATA(MXELM)
      CHARACTER *9 STNID
      LOGICAL QNOPCPN,QBLACK,QQC
      DATA TSLIM,DELTAZ,DESCSNO,DESCP12,DESCP24,DESCMK,LWRLIM                           &
            /3.0,  400., 013013,  13022,  13023,213013,   -40./
      DATA BTYPDVU,BTYPMVU                                                              &
            /  128,   6272/
!
!_____OPEN THE OUTPUT DERIVATE FILE
!
      IER = MRFOPN(IUSMOUT,'CREATE')
!
!_____OPEN THE REJECT FILE
!
      IER = MRFOPN(IUREJ, 'CREATE')
!
      BUFOUT(1) = LNMX
      COUNT = 0
      UNREP = 0
      NREJ = 0
      NSMALL = 0
      NUMMODEL = 0
      NUMLAST = 0
      NUMBLAK = 0
      NUMQUALCTRL = 0
      NSTN = 0
      NSUP   = 0
      NXAUX  = 0
      IER = MRFOPC('MSGLVL','WARNING')
      HANDLE = 0
      XMSDATA = 0.
      IER     = MRFGOR('MISSING',XMSDATA)
 10   HANDLE = MRFLOC(IUSMIN,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
      QBLACK = .FALSE.
      QQC    = .FALSE.
      IF (HANDLE .GE. 0) THEN
        IER = MRFGET(HANDLE,BURPREC)
        IER = MRBHDR(BURPREC,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                      &
                     DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                  &
                     NXAUX)
        DO 15 II=1, NBLAK
          IF (STNID .EQ. BLAK(II)) QBLACK = .TRUE.
 15     CONTINUE
        DO 16 II=1, NQC
          IF (STNID .EQ. QCLIST(II)) QQC = .TRUE.
 16     CONTINUE
        IF (.NOT. (STNID(1:2) .EQ. '>>')) THEN
          INDP12 = -1
          INDP24 = -1
          INDSNO = -1
          DO 40 II=1,NBLK
            CURBLK = II - 1
            CODDBLK = MRBLOC(BURPREC,-1,-1,-1,CURBLK)
            IER = MRBPRM(BURPREC,CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                         BTYP,NBIT,BIT0,DATYP)
            IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
            DO 20 I = 1,MXELM
              LISTELE(I) = -1
 20         CONTINUE
!
!_________EXTRACT OBSERVATIONAL DATA
!
            IER = MRBXTR(BURPREC,CODDBLK,LSELM,TBVALD(1,1,1))
            IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
            IER = MRBDCL(LSELM,LISTELE,NELEM)
            DO 30 I=1,NELEM
              IF (LISTELE(I) .EQ. DESCSNO) THEN
                INDSNO = I
                IOB = NINT(BDATA(INDSNO)*100.)
                IMKS = NINT(BDATA(INDSNO))
                DBLKNO = CODDBLK
              ENDIF
              IF (LISTELE(I) .EQ. DESCP24) THEN
                INDP24 = I
                P24 = NINT(BDATA(INDP24))
              ENDIF
              IF (LISTELE(I) .EQ. DESCMK) MBLKNO = CODDBLK
 30         CONTINUE
 40       CONTINUE
!
          NSTN = NSTN + 1
!
!_________CHECK TO SEE IF A SNOW REPORT HAS BEEN FOUND
!
          ! Note from Andre Plante dec 2014
          ! nint(xmsdata) produces a floating invalid on intel compiler which is ok
          ! since the missing value is 1.0e+30. One cannot take the nint of this number.
          ! The intent of the programer here was to check if IMKS equals XMSDATA
          ! To do this we float IMKS and test if the absolute difference with XMSDATA is
          ! less or equal the smallest value of the type of XMSDATA (function  epsilon(XMSDATA))
          ! Original code:
          ! IF (.NOT. (INDSNO .EQ. -1 .OR. IMKS .EQ. NINT(XMSDATA))) THEN
          !
          ! Mieux encore, IMKS .EQ. NINT(XMSDATA) est toujours false car un entier ne peut jamais etre egale a 1.E+30
          ! Donc la condition devient
          ! IF (.NOT. (INDSNO .EQ. -1) ) THEN
          ! Ou plus simplement
          ! IF (INDSNO .NE. -1) THEN
          
          !IF (.NOT. (INDSNO .EQ. -1 .OR. ( abs(float(IMKS)-XMSDATA) <= epsilon(XMSDATA) ) ) ) THEN
          IF (INDSNO .NE. -1) THEN
            COUNT = COUNT + 1
            SNOW = AMAX1(SOG(NSTN),0.0)
!           IF (QBLACK .OR. (NOST(NSTN) .LT. 1.                                         &
!                     .AND. (IDTYP .EQ. 146 .OR. IDTYP .EQ. 144))) THEN
            IF (QBLACK                                       .OR.                       &
               (QQC.AND.IDTYP.EQ.144)                        .OR.                       &
               (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146))   .OR.                       &
               (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)))        THEN

!
!_____________WRITE THE RECORD TO THE REJECTS FILE
!
!             HEADER MARKERS
              IF (QQC.AND.IDTYP.NE.144) THEN
!                CLEAR HEADER FLAG FOR QUALITY-CONTROLLED STATIONS OUTSIDE OF CANADA,
!                WHICH ARE NOT REJECTED
                 GFLGS = IBCLR(GFLGS,4)
              ENDIF
              IF (QBLACK) THEN
                 GFLGS = IBSET(GFLGS,7)
              ELSE IF (QQC.AND.IDTYP.EQ.144) THEN
                 GFLGS = IBSET(GFLGS,4)
              ELSE IF (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146)) THEN
                 GFLGS = IBSET(GFLGS,6)
              ELSE IF (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)) THEN
                 GFLGS = IBSET(GFLGS,6)
              ENDIF
              GFLGS = IBSET(GFLGS,12)
              IER = MRBINI(IUREJ,BUFOUT,TEMPS,GFLGS,STNID,IDTYP,                        &
                           LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                       &
                           RUNN,SUP,NSUP,XAUX,NXAUX)
              IER = MRBPRM(BURPREC,DBLKNO,NELEM,NVALX,NTX,BFAM,BDESC,                   &
                           BTYP,NBIT,BIT0,DATYP)
              IER = MRBXTR(BURPREC,DBLKNO,LSELM,TBVALD(1,1,1))
              IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,                          &
                           BDESC,BTYPDVU,NBIT,BIT0,DATYP,LSELM,TBVALD)
              IER = MRBPRM(BURPREC,MBLKNO,NELEM,NVALX,NTX,BFAM,BDESC,                   &
                           BTYP,NBIT,BIT0,DATYP)
              IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
 
!             RECORD MARKERS
              IF (QBLACK) THEN
                 MARKER(INDSNO) = IBSET(MARKER(INDSNO),8)
              ELSE IF (QQC.AND.IDTYP.EQ.144) THEN
                 MARKER(INDSNO) = IBSET(MARKER(INDSNO),21)
              ELSE IF (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146)) THEN
                 MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
              ELSE IF (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)) THEN
                 MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
              ENDIF

              NBIT = 13
              IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                           BTYPMVU,NBIT,BIT0,DATYP,LSELM,MARKER)
              IER = MRFPUT(IUREJ,0,BUFOUT)
!             WRITE(6,620)STNID
!620          FORMAT('REJECT STATION ',A9,'BECAUSE IT IS ON BLACKLIST')
              IF (QBLACK) THEN
               WRITE(6,620)STNID(1:5)
 620           FORMAT('REJECT ',A5,' BECAUSE IT IS ON BLACKLIST')
               NUMBLAK = NUMBLAK + 1
              ELSE IF (QQC.AND.IDTYP.EQ.144) THEN
               WRITE(6,624)STNID(1:5)
 624           FORMAT('REJECT ',A5,' BECAUSE IT IS ON QUALITY CONTROL LIST')
               NUMQUALCTRL = NUMQUALCTRL + 1
              ELSE IF (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146)) THEN
               WRITE(6,621)STNID(1:5),IOB,NOST(NSTN)
 621           FORMAT('REJECT ',A5,                                                     &
                     ', SDNO < 1cm, OBS=',I4,'CM',', MODEL=',F6.1,'CM')
               NUMMODEL = NUMMODEL + 1
              ELSE IF (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)) THEN
               WRITE(6,622)STNID(1:5),IOB,SNOW
 622           FORMAT('REJECT ',A5,                                                     &
                    ', SNO < 1cm, OBS=',I4,'CM',', LAST=',F6.1,'CM')
               NUMLAST = NUMLAST + 1
              ENDIF
                        
            ELSE
              SNOW = AMAX1(SOG(NSTN),0.0)
              SNODIF = FLOAT(IOB) - NOST(NSTN)
              DBELEV = FLOAT(ELEVATN - 400)
              DIFF = DBELEV - ELEV(NSTN)
              IF (IDTYP .NE. 150 .AND. IDTYP .NE. 152) THEN
                IF (ABS(DIFF) .GT. DELTAZ) THEN
                  GFLGS = IBSET(GFLGS,7)
                  GFLGS = IBSET(GFLGS,12)
                  IF (QQC.AND.IDTYP.NE.144) THEN
                    GFLGS = IBCLR(GFLGS,4)
                  ENDIF
                  IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                  &
                               LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                   &
                               RUNN,SUP,NSUP,XAUX,NXAUX)
                  IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                  MARKER(INDSNO) = IBSET(MARKER(INDSNO),8)
                  IER = MRBREP(BURPREC,MBLKNO,MARKER)
                  IER = MRFPUT(IUREJ,0,BURPREC)
                  UNREP = UNREP + 1
                ELSEIF (SNOW .LT. 0.01 .AND. IOB .GE. 1) THEN
                  QNOPCPN = .FALSE.
                  IF (.NOT.(INDP24 .EQ. -1 .OR. IDTYP .EQ. 144 .OR.                     &
                             IDTYP .EQ. 146)) THEN
                    IF (P24 .EQ. 0)QNOPCPN = .TRUE.
                  ENDIF
                  IF (ST1(NSTN) .GT. TSLIM .AND.                                        &
                      ST2(NSTN) .GT. TSLIM .AND.                                        &
                      ST3(NSTN) .GT. TSLIM .AND.                                        &
                      ST4(NSTN) .GT. TSLIM) THEN
                    IF (INDP24 .EQ. -1) THEN
                      WRITE(6,610)STNID(1:5),SNOW,IOB,                                  &
                                ST1(NSTN),ST2(NSTN),ST3(NSTN),ST4(NSTN)
 610                  FORMAT('REJECT ',A5,', LAST=',                                    &
                             F6.1,'CM',', OBS=',I4,'CM',',  6H TEMPERATURES:',          &
                             4(F6.1,'C'))
                    ELSE
                      WRITE(6,630)STNID(1:5),SNOW,IOB,                                  &
                            ST1(NSTN),ST2(NSTN),ST3(NSTN),ST4(NSTN),P24
 630                  FORMAT('REJECT ',A5,', LAST=',                                    &
                             F6.1,'CM',', OBS=',I4,'CM',',  6H TEMPERATURES:',          &
                             4(F6.1,'C'),', 24H PCPN:',I4)
                    ENDIF
!
!___________________TEMPERATURE CHECK FAILED: WRITE THE RECORD TO THE
!                   REJECTS FILE
!
                    GFLGS = IBSET(GFLGS,6)
                    GFLGS = IBSET(GFLGS,12)
                    IF (QQC.AND.IDTYP.NE.144) THEN
                      GFLGS = IBCLR(GFLGS,4)
                    ENDIF
                    IER = MRBINI(IUREJ,BUFOUT,TEMPS,GFLGS,STNID,IDTYP,                  &
                                 LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                 &
                                 RUNN,SUP,NSUP,XAUX,NXAUX)
                    IER = MRBPRM(BURPREC,DBLKNO,NELEM,NVALX,NTX,BFAM,                   &
                                 BDESC,BTYP,NBIT,BIT0,DATYP)
                    IER = MRBXTR(BURPREC,DBLKNO,LSELM,TBVALD(1,1,1))
                    IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,                    &
                                 BDESC,BTYPDVU,NBIT,BIT0,DATYP,LSELM,                   &
                                 TBVALD)
                    IER = MRBPRM(BURPREC,MBLKNO,NELEM,NVALX,NTX,BFAM,                   &
                                 BDESC,BTYP,NBIT,BIT0,DATYP)
                    IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                    MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
                    NBIT = 13
                    IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,                    &
                                 BDESC,BTYPMVU,NBIT,BIT0,DATYP,LSELM,                   &
                                 MARKER)
                    IER = MRFPUT(IUREJ,0,BUFOUT)
                    NREJ = NREJ + 1
                  ELSEIF (QNOPCPN) THEN
                    WRITE(6,650)STNID(1:5),SNOW,IOB,P24,                                &
                                ST1(NSTN),ST2(NSTN),ST3(NSTN),ST4(NSTN)
 650                FORMAT('REJECT ',A5,', LAST=',F6.1,'CM',                            &
                           ', OBS=',I4,'CM',',  24H PRECIPITATION:',                    &
                           I2,', 6H TEMPS:',4(F6.1,'C'))
!
!___________________WRITE THE RECORD TO THE REJECTS FILE
!
                    GFLGS = IBSET(GFLGS,6)
                    GFLGS = IBSET(GFLGS,12)
                    IF (QQC.AND.IDTYP.NE.144) THEN
                      GFLGS = IBCLR(GFLGS,4)
                    ENDIF
                    IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                &
                                 LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                 &
                                 RUNN,SUP,NSUP,XAUX,NXAUX)
                    IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                    MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
                    IER = MRBREP(BURPREC,MBLKNO,MARKER)
                    IER = MRFPUT(IUREJ,0,BURPREC)
                    NREJ = NREJ + 1
                  ELSE
                    IER = MRFPUT(IUSMOUT,0,BURPREC)
                  ENDIF
                ELSEIF (SNODIF .LT. LWRLIM) THEN
                  WRITE(6,670)STNID(1:5),SNODIF,SNOW,IOB,NOST(NSTN)
 670              FORMAT('REJECT ',A5,', SNODIF=',F6.1,', LAST=',F6.1,                  &
                         'CM',', OBS=',I4,'CM',', MODEL=',                              &
                         F6.1,'CM')
!
!_________________WRITE THE RECORD TO THE REJECTS FILE
!
                  GFLGS = IBSET(GFLGS,6)
                  GFLGS = IBSET(GFLGS,12)
                  IF (QQC.AND.IDTYP.NE.144) THEN
                    GFLGS = IBCLR(GFLGS,4)
                  ENDIF
                  IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                  &
                               LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                   &
                               RUNN,SUP,NSUP,XAUX,NXAUX)
                  IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                  MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
                  IER = MRBREP(BURPREC,MBLKNO,MARKER)
                  IER = MRFPUT(IUREJ,0,BURPREC)
                  NSMALL = NSMALL + 1
                ELSE
                  IER = MRFPUT(IUSMOUT,0,BURPREC)
                ENDIF
              ELSE
!
!_______________WRITE BOGUS TO OUTPUT FILE WITH ZERO ELEVATION DIFFERENCE
!
                ELEVATN = 400 + NINT(ELEV(NSTN))
                IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                    &
                             LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,RUNN,                &
                             SUP,NSUP,XAUX,NXAUX)
                IER = MRFPUT(IUSMOUT,0,BURPREC)
              ENDIF
            ENDIF
          ENDIF
        ELSE
          IER = MRFPUT(IUSMOUT,0,BURPREC)
        ENDIF
        GO TO 10
      ENDIF
      WRITE(6,600)COUNT
 600  FORMAT(I4,' STATIONS REPORTING SNOW WERE FOUND, OF WHICH')
      WRITE(6,660)NUMMODEL,NUMLAST,NUMBLAK,NUMQUALCTRL,NREJ,UNREP,NSMALL
660   FORMAT(I4,' STATIONS WERE REJECTED WHERE SNOMODEL INF 1 CM, '/                   &
             I4,' STATIONS WERE REJECTED WHERE SNOLAST INF 1 CM, '/                    &
             I4,' STATIONS WERE FOUND ON THE BLACKLIST, '/                              &
             I4,' STATIONS WERE FOUND ON THE QUALITY CONTROL LIST, '/                   &
             I4,' STATIONS WERE REJECTED WHERE NO SNOW',                                &
                ' WAS PRESENT IN PREVIOUS ANALYSIS WITH TEMPERATURE CHECK,'/            &
             I4,' STATIONS WERE REJECTED DUE TO UNREPRESENTATIVE ',                     &
                ' STATION ELEVATION AND'/                                               &
             I4,' STATIONS WERE REJECTED',                                              &
                ' BECAUSE OF REPORTED SNOW AMOUNTS BIASED LOW : OBS-MODEL.')
!
!_____CLOSE REJECT FILE
!
      IER = MRFCLS(IUREJ)
      IER = MRFCLS(IUSMOUT)
      IER = MRFCLS(IUSMIN)
      RETURN
      END
