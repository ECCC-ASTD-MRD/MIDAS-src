      SUBROUTINE MLAPSE(NUM,IUSMIN,IUSMOUT,IUREJ,BURPREC,LNMX,ELEV,                     &
                        NEWREC,QADJTD,QADJTT,CSTATUS)
      include "impnone.cdk90"
      INTEGER NUM,IUSMIN,IUSMOUT,LNMX,IUREJ
      INTEGER BURPREC(LNMX),NEWREC(LNMX)
      REAL    ELEV(NUM)
      LOGICAL QADJTD,QADJTT
      CHARACTER *8 CSTATUS
!
!AUTHOR: B. BRASNETT  MAY 2005
!
!REVISION: B. BRASNETT  FEBRUARY 2011
!          SET LAPSE RATE TO 0.0065 AND SCREEN OUT DATA FROM STATIONS
!          MORE THAN ELIMIT METRES FROM TOPOGRAPHY FIELD (ELIMIT
!          CURRENTLY SET TO 400)
!          B. BRASNETT  MARCH 2011
!          ADD OPTION TO ADJUST DEWPOINT TEMPERATURE AS WELL AS
!          TEMPERATURE
!          B. Brasnett  June 2011
!          Save observations that are not selected (iurej)
!
!PURPOSE:  CHECKS ELEVATION OF STATIONS REPORTING TEMPERATURE
!          AND ADJUSTS THE OBSERVED TEMPERATURE USING A LAPSE RATE OF
!          6.5 K/KM
!
!ARGUMENTS:
!  I   NUM         - NUMBER OF STATIONS ON BURP FILE
!  I   IUSMIN      - UNIT NUMBER OF INPUT BURP FILE
!  I   IUSMOUT     - UNIT NUMBER OF OUTPUT BURP FILE
!  I   BURPREC     - WORK ARRAYS
!  I   LNMX        - LENGTH OF BURPREC
!  I   ELEV        - TOPOGRAPHY FIELD INTERPOLATED TO EACH STATION
!  I   QADJTD      - SWITCH TO ACTIVATE ADJUSTMENT OF DEWPOINT
!                    TEMPERATURE
!  I   QADJTT      - SWITCH TO ACTIVATE ADJUSTMENT OF TEMPERATURE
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
      INTEGER MRFGOR,MRBINI,MRBCOL,MRBADD
      EXTERNAL MRFGOR,MRBINI,MRBCOL,MRBADD
!***********************************************************************
!
      REAL    DELTAZ,DBELEV,DIFF,XMSDATA,LAPSE,CORRECTION,ELIMIT
      INTEGER NSTN,NSUP,IER,HANDLE,TEMPS,GFLGS,IDTYP,LATI,LONG,DX,DY
      INTEGER ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,XAUX,NXAUX,II,CURBLK
      INTEGER CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0,NTAIL
      INTEGER DATYP,LNAT,LTYP,LSTYP,DESCTS,INDTS,I,NUMREP,BLOCKNO,TRUNC
      INTEGER DESCMK,MBLKNO,MBLKNOTD,IMKS,DESCTT,DESMTT,BKNOUT,NBITM
      INTEGER IUPPER,NMETAR0,NBOGUS,NUMNOTS,DESCTD,DESCMKTD,indtd
      integer imkstd,ntdonly,nrej,numreptd
      INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
      INTEGER MARKER(MXELM*MXVAL*MXBLKS)
      INTEGER COUNTS(-10:9)
      REAL    BDATA(MXELM*MXVAL*MXBLKS)
      CHARACTER *9 STNID
      DATA DESCTS,DESCMK,  LAPSE, DESCTT, DESMTT, ELIMIT                                &
          / 12004,212004, 0.0065,  12001, 212001,   400./
      DATA DESCTD,DESCMKTD                                                              &
          / 12006,  212006 /
!
!_____OPEN THE OUTPUT DERIVATE FILE
!
      IER = MRFOPN(IUSMOUT,'CREATE')
      IER = MRFOPN(IUREJ,'CREATE')
!
      NEWREC(1) = LNMX
!
      DO II=-10,9
        COUNTS(II) = 0
      ENDDO
      NMETAR0 = 0
      nrej = 0
      NBOGUS  = 0
      NUMNOTS = 0
      NTDONLY = 0
      NUMREP = 0
      NUMREPTD = 0
      NSTN = 0
      NSUP   = 0
      NXAUX  = 0
      IER = MRFOPC('MSGLVL','WARNING')
      HANDLE = 0
      XMSDATA = 0.
      IER     = MRFGOR('MISSING',XMSDATA)
 10   HANDLE = MRFLOC(IUSMIN,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
      IF (HANDLE .GE. 0) THEN
        IER = MRFGET(HANDLE,BURPREC)
        IER = MRBHDR(BURPREC,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                      &
                     DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                  &
                     NXAUX)
        IF (STNID(1:2) .NE. '>>') THEN
          INDTS = -1
          INDTD = -1
          DO 40 II=1,NBLK
            CURBLK = II - 1
            CODDBLK = MRBLOC(BURPREC,-1,-1,-1,CURBLK)
            IER = MRBPRM(BURPREC,CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                         BTYP,NBIT,BIT0,DATYP)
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
              IF (LISTELE(I) .EQ. DESCTS) THEN
                INDTS = I
                IMKS = NINT(BDATA(INDTS))
                BLOCKNO = CODDBLK
              ENDIF
              IF (LISTELE(I) .EQ. DESCTD) THEN
                INDTD = I
                IMKSTD = NINT(BDATA(INDTD))
                BLOCKNO = CODDBLK
              ENDIF
              IF (LISTELE(I) .EQ. DESCMK) MBLKNO = CODDBLK
              IF (LISTELE(I) .EQ. DESCMKTD) MBLKNOTD = CODDBLK
 30         CONTINUE
 40       CONTINUE
!
          NSTN = NSTN + 1
          DBELEV = FLOAT(ELEVATN - 400)
!
!         DELTAZ = STATION - MODEL
!
          DELTAZ = DBELEV - ELEV(NSTN)
!
!_________SCREEN OUT STATIONS NOT REPORTING TEMPERATURE AND
!         STATIONS MORE THAN ELIMIT FROM MODEL TOPOGRAPHY
!
          IF (.NOT. (INDTS .EQ. -1 .OR. IMKS .EQ. NINT(XMSDATA) .OR.                    &
             ABS(DELTAZ) .GT. ELIMIT)) THEN
            IER = MRBPRM(BURPREC,BLOCKNO,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                         BTYP,NBIT,BIT0,DATYP)
!
!_________EXTRACT OBSERVATIONAL DATA
!
            IER = MRBXTR(BURPREC,BLOCKNO,LSELM,TBVALD(1,1,1))
            IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
            IER = MRBDCL(LSELM,LISTELE,NELEM)
            NELEM = NELEM + 1
            LISTELE(NELEM) = DESCTT
            CORRECTION = DELTAZ*LAPSE
!
!___________DO NOT MAKE ADJUSTMENT FOR BOGUS
!
            IF (IDTYP .EQ. 150 .OR. IDTYP .EQ. 152) THEN
              CORRECTION = 0.0
              NBOGUS = NBOGUS + 1
            ENDIF
            IF (IDTYP .EQ. 15 .AND. ELEVATN .EQ. 400) THEN
              CORRECTION = 0.0
              NMETAR0 = NMETAR0 + 1
            ENDIF
            TRUNC = CORRECTION
            IF (CORRECTION .LT. 0.0) TRUNC = TRUNC -1
            IF (CORRECTION .GT. -10.0 .AND. CORRECTION .LE. 10.)                        &
                COUNTS(TRUNC) = COUNTS(TRUNC) + 1
!
!___________SAVE ORIGINAL SCREEN LEVEL TEMPERATURE
!
            BDATA(NELEM) = BDATA(INDTS)
            if (qadjtt) then
              BDATA(INDTS) = BDATA(INDTS) + CORRECTION
              NUMREP = NUMREP + 1
            endif
            if (.not. (indtd .eq. -1 .or. imkstd .eq. nint(xmsdata))                    &
                .and. qadjtd) THEN
              BDATA(INDTD) = BDATA(INDTD) + CORRECTION
              NUMREPTD = NUMREPTD + 1
            ENDIF
            IER = MRBINI(IUSMOUT,NEWREC,TEMPS,GFLGS,STNID,IDTYP,                        &
                         LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                         &
                         RUNN,SUP,NSUP,XAUX,NXAUX)
!
!___________START WITH MODIFIED DATA BLOCK
!
            IER = MRBCOL(LISTELE,LSELM,NELEM)
            IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,1)
            IER = MRBADD(NEWREC,BKNOUT,NELEM,NVALX,NTX,BFAM,                            &
                         BDESC,BTYP,NBIT,BIT0,DATYP,LSELM,TBVALD)
!
!___________NOW ADD MARKER BLOCK
!
            IER = MRBPRM(BURPREC,MBLKNO,NELEM,NVALX,NTX,BFAM,BDESC,                     &
                         BTYP,NBIT,BIT0,DATYP)
            IER = MRBXTR(BURPREC,MBLKNO,LSELM,TBVALD)
            IER = MRBDCL(LSELM,LISTELE,NELEM)
            NELEM = NELEM + 1
            LISTELE(NELEM) = DESMTT
            TBVALD(NELEM,1,1) = 1024
            NBITM = 13
            IER = MRBCOL(LISTELE,LSELM,NELEM)
            IER = MRBADD(NEWREC,BKNOUT,NELEM,NVALX,NTX,BFAM,BDESC,                      &
                         BTYP,NBITM,BIT0,DATYP,LSELM,TBVALD)
            IF (NBLK .GT. 2) THEN
              DO 160 I=0, NBLK-1
                CODDBLK = MRBLOC(BURPREC,-1,-1,-1,I)
                IF (CODDBLK .NE. BLOCKNO .AND. CODDBLK .NE. MBLKNO) THEN
                  IER = MRBPRM(BURPREC,I,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                               BTYP,NBIT,BIT0,DATYP)
                  IER = MRBXTR(BURPREC,CODDBLK,LSELM,TBVALD)
                  IER = MRBADD(NEWREC,BKNOUT,NELEM,NVALX,NTX,BFAM,                      &
                               BDESC,BTYP,NBIT,BIT0,DATYP,LSELM,                        &
                               TBVALD)
                ENDIF
 160          CONTINUE
            ENDIF
            IER = MRFPUT(IUSMOUT,0,NEWREC)
          ELSEIF (.NOT. (INDTD .EQ. -1 .OR. IMKSTD .EQ. NINT(XMSDATA)                   &
                  .OR. ABS(DELTAZ) .GT. ELIMIT) .AND. QADJTD) THEN
            IER = MRBPRM(BURPREC,BLOCKNO,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                         BTYP,NBIT,BIT0,DATYP)
!
!_________EXTRACT OBSERVATIONAL DATA
!
            IER = MRBXTR(BURPREC,BLOCKNO,LSELM,TBVALD(1,1,1))
            IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
            IER = MRBDCL(LSELM,LISTELE,NELEM)
            CORRECTION = DELTAZ*LAPSE
!
!___________DO NOT MAKE ADJUSTMENT FOR BOGUS
!
            IF (IDTYP .EQ. 150 .OR. IDTYP .EQ. 152) THEN
              CORRECTION = 0.0
              NBOGUS = NBOGUS + 1
            ENDIF
            IF (IDTYP .EQ. 15 .AND. ELEVATN .EQ. 400) THEN
              CORRECTION = 0.0
              NMETAR0 = NMETAR0 + 1
            ENDIF
!
!___________NOW MODIFY DEWPOINT TEMPERATURE
!
            BDATA(INDTD) = BDATA(INDTD) + CORRECTION
            NUMREPTD = NUMREPTD + 1
            IER = MRBINI(IUSMOUT,NEWREC,TEMPS,GFLGS,STNID,IDTYP,                        &
                         LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                         &
                         RUNN,SUP,NSUP,XAUX,NXAUX)
!
!___________START WITH MODIFIED DATA BLOCK
!
            IER = MRBCOL(LISTELE,LSELM,NELEM)
            IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,1)
            IER = MRBADD(NEWREC,BKNOUT,NELEM,NVALX,NTX,BFAM,                            &
                         BDESC,BTYP,NBIT,BIT0,DATYP,LSELM,TBVALD)
!
!___________NOW ADD MARKER BLOCK
!
            IER = MRBPRM(BURPREC,MBLKNOTD,NELEM,NVALX,NTX,BFAM,BDESC,                   &
                         BTYP,NBIT,BIT0,DATYP)
            IER = MRBXTR(BURPREC,MBLKNOTD,LSELM,TBVALD)
            NBITM = 13
            IER = MRBADD(NEWREC,BKNOUT,NELEM,NVALX,NTX,BFAM,BDESC,                      &
                         BTYP,NBITM,BIT0,DATYP,LSELM,TBVALD)
            IF (NBLK .GT. 2) THEN
              DO 170 I=0, NBLK-1
                CODDBLK = MRBLOC(BURPREC,-1,-1,-1,I)
                IF (CODDBLK .NE. BLOCKNO .AND. CODDBLK .NE. MBLKNOTD)                   &
                                                                  THEN
                  IER = MRBPRM(BURPREC,I,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                               BTYP,NBIT,BIT0,DATYP)
                  IER = MRBXTR(BURPREC,CODDBLK,LSELM,TBVALD)
                  IER = MRBADD(NEWREC,BKNOUT,NELEM,NVALX,NTX,BFAM,                      &
                               BDESC,BTYP,NBIT,BIT0,DATYP,LSELM,                        &
                               TBVALD)
                ENDIF
 170          CONTINUE
            ENDIF
            IER = MRFPUT(IUSMOUT,0,NEWREC)
            NUMNOTS = NUMNOTS + 1
            NTDONLY = NTDONLY + 1
          ELSE
            if (ABS(DELTAZ) .GT. ELIMIT .and. (.NOT. (INDTS .EQ. -1                     &
                                 .OR. IMKS .EQ. NINT(XMSDATA)))) then
              IER = MRFPUT(IUREJ,0,BURPREC)
              nrej = nrej + 1
            endif
            NUMNOTS = NUMNOTS + 1
          ENDIF
        ELSE
          IER = MRFPUT(IUSMOUT,0,BURPREC)
        ENDIF
        GO TO 10
      ENDIF
      write(6,645) nrej
 645  format(i6,' reported temperatures were screened out due to ',                     &
                'distance to model topography')
      IF (QADJTD) THEN
        WRITE(6,650)NUMREP,NUMNOTS,NTDONLY,NUMREPTD
 650    FORMAT(//I6,' REPORTED TEMPERATURES WERE ADJUSTED TO MODEL ',                   &
                  'TOPOGRAPHY HEIGHT.'/,I6,' REPORTS WERE MISSING A ',                  &
                  'TEMPERATURE OR WERE SCREENED OUT'/,i6,' REPORTS ',                   &
                  'CONTAINED A TD BUT NO TEMPERATURE.'/,i6,                             &
                  ' REPORTED DEWPOINT TEMPERATURES WERE ADJUSTED.'//)
      ELSE
        WRITE(6,660)NUMREP,NUMNOTS
 660    FORMAT(//I6,' REPORTED TEMPERATURES WERE ADJUSTED TO MODEL ',                   &
                  'TOPOGRAPHY HEIGHT.'/,I6,' REPORTS WERE MISSING A ',                  &
                  'TEMPERATURE OR WERE SCREENED OUT'//)
      ENDIF
      NTAIL = 0
      if (qadjtt) then
        DO II=-10,9
          IUPPER = II + 1
          ntail = ntail + counts(ii)
          if (ii .eq. -4) write(6,669) IUPPER, NTAIL
 669      FORMAT('NUMBER OF TEMPERATURE ADJUSTMENTS LESS THAN   ',I4,                   &
                 '.............',I5)
          if (ii .gt. -4 .and. ii .lt. 3)WRITE(6,670)II,IUPPER,                         &
                                                           COUNTS(II)
 670      FORMAT('NUMBER OF TEMPERATURE ADJUSTMENTS IN THE RANGE',I4,                   &
                 ' -',I3,'........',I5)
          if (ii .eq. 2 ) ntail = 0
        ENDDO
        write(6,675) NTAIL
 675    FORMAT('NUMBER OF TEMPERATURE ADJUSTMENTS GREATER THAN   3',                    &
                 '.............',I5)
      endif
      WRITE(6,680)NMETAR0
 680  FORMAT(//'NUMBER OF METARS WITH AN ELEVATION OF ZERO',                            &
             ' (NO ADJUSTMENT):',I5)
      WRITE(6,690)NBOGUS
 690  FORMAT('NUMBER OF BOGUS (PSEUDO-OBSERVATIONS, NO ADJUSTMENT',                     &
             ' APPLIED):',I3)
!
!_____CLOSE REJECT FILE
!
      IER = MRFCLS(IUSMOUT)
      IER = MRFCLS(IUREJ)
      IER = MRFCLS(IUSMIN)
      RETURN
      END
