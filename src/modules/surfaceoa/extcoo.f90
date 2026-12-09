!** S/R EXTCOO - a first pass through the input file to extract the
!                coordinates of the satellite data
!
      SUBROUTINE EXTCOO(ISM1,BURPREC,LNMX,XLATS,XLONS,DIMTERP,                          &
                        NSTNS,TODAYS,CSTATUS,ONEID,MXSAT,STARTAD,                       &
                        NSAT,NREPTOT)
      IMPLICIT NONE
      INTEGER ISM1,LNMX,TODAYS,MXSAT
      INTEGER DIMTERP,NSTNS,NSAT
      REAL    XLATS(DIMTERP),XLONS(DIMTERP)
      INTEGER STARTAD(MXSAT),NREPTOT(MXSAT)
      INTEGER BURPREC(LNMX)
      CHARACTER *8 CSTATUS
      CHARACTER *9 ONEID(MXSAT)
!
!AUTHOR: B. BRASNETT SEPTEMBER, 2010
!
!ARGUMENTS:
!  I    ISM1   - UNIT NUMBER FOR CURRENT OBSERVATIONS (NORMALLY
!                THE INPUT FILE TO THE OBJECTIVE ANALYSIS)
!  I    BURPREC- BURP WORK SPACE
!  I    LNMX   - DIMENSION OF BURPREC
!  O    XLATS  - LATITUDES OF OBSERVATIONS ON THE INPUT FILE
!  O    XLONS  - LONGITUDES OF OBSERVATIONS ON THE INPUT FILE
!  I    DIMTERP- DIMENSION OF XLATS AND XLONS
!  O    NSTNS  - NUMBER OF SATELLITE (TYPE 88) OBSERVATIONS FOUND ON
!                THE INPUT FILE
!  O    TODAYS - TODAYS DATE FROM THE STANDARD FILE RECORD
!  O    NSAT   - NUMBER OF SATELLITES PROVIDING DATA IN CURRENT FILE
!  I    CSTATUS- STATUS WORD
!
!
!IMPLICITS:
      INTEGER MXELM,MXVAL,MXBLKS
      PARAMETER (MXELM=32, MXVAL=43, MXBLKS=8)
!
!EXTERNALS:
      INTEGER  NUMBLKS,MRFOPN,MRFOPC,MRFVOI,MRFCLS,MRFLOC,MRFGET,MRBHDR
      INTEGER  MRBUPD,MRFPUT,MRBLOC,MRBPRM,MRBXTR,MRBDCL,MRBCVT,MRBTYP
      EXTERNAL NUMBLKS,MRFOPN,MRFOPC,MRFVOI,MRFCLS,MRFLOC,MRFGET,MRBHDR
      EXTERNAL MRBUPD,MRFPUT,MRBLOC,MRBPRM,MRBXTR,MRBDCL,MRBCVT,MRBTYP
      EXTERNAL DERDATE
!
!*********************************************************************
      INTEGER IER,NRECO,TOT,NBLK1,NBLKO,LSTAMP,NHRS,IERR,IDATRL,NFHRS
      INTEGER IREC,IDATE,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0,DATYP
      INTEGER ISTAMP,INDEX,BLOCK,LBND,UBND,DESC2
      INTEGER TEMPS,GFLGS,RUNN,NBLK,SUP,XAUX,NXAUX,NSUP,HANDLE,I,JJJ,LL
      INTEGER IDTYP,LATI,LONG,DX,DY,ELEV,DRCV,DATE,OARS,TYPVURG
      INTEGER RDATTRL,RTIMTRL,RDATOBS,RTIMOBS,II,CURBLK,CODDBLK
      INTEGER LTYP,LNAT,LSTYP,NATDATA,NATMARK,TYPGLOB,TYPRGNL,TYPVUGL
      INTEGER TYPSATG,TYPSATR,TYPVGSA,TYPVRSA,DBLKNO,BLK0,BKNO,NBITD
      INTEGER TYPDATA,NVALDS,BTYPDS,NTDS,DESC
      INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
      REAL    BDATA(MXELM)
      REAL *8 XNHRS
      CHARACTER *9 STNID,CPREVIOUS
      CHARACTER *1 CGTYP,CTYP
      CHARACTER *8 CETIK
      LOGICAL QPROFIL,QPROB,QDATA,QREJ
      DATA NATDATA,NATMARK,TYPGLOB,TYPRGNL,TYPVUGL,TYPVURG                              &
           /     0,      3,      4,      5,      8,      9/
      DATA TYPSATG,TYPSATR,TYPVGSA,TYPVRSA                                              &
           /    68,     69,     72,     73/
      DATA DESC, DESC2 / 22042, 7025 /
!
!
      CSTATUS = 'OK'
      DO JJJ=1, MXSAT
        ONEID(JJJ) = 'YYYYYYYYY'
      ENDDO
      CPREVIOUS = '         '
!
!_____NORMAL OPTION FOR BURP DIAGNOSTIC MESSAGES
!
      IER = MRFOPC('MSGLVL','WARNING')
      BURPREC(1) = LNMX
!
!_____NOW STORE THE LATS AND LONGS OF ALL SATELLITE OBSERVATIONS PRESENT
!     ON THE INPUT FILE
!
      NSAT   = 0
      NSUP   = 0
      NXAUX  = 0
      NSTNS  = 0
      HANDLE = 0
 20   HANDLE = MRFLOC(ISM1,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
      IF (HANDLE .GE. 0) THEN
        IER = MRFGET(HANDLE,BURPREC(1))
        IER = MRBHDR(BURPREC,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                      &
                     DY,ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                    &
                     NXAUX)
        QREJ = BTEST(GFLGS,6)
        IF (STNID(1:2) .NE. '>>' .AND.                                                  &
            STNID(1:6) .NE. 'NOAAXX' .AND. STNID(1:6) .NE. 'NOAA14'                     &
                 .AND. IDTYP .EQ. 88 .AND.                                              &
         (STNID(1:2) .EQ. 'NO'   .OR. STNID(1:2) .EQ. 'PD'   .OR.                       &
          STNID(1:4) .EQ. 'AMSR' .OR. STNID(1:4) .EQ. 'ATSR' .OR.                       &
          STNID(1:4) .EQ. 'ENVI' .OR. STNID(1:3) .EQ. 'MET'  .OR.                       &
          STNID(1:4) .EQ. 'TRMM' .OR. STNID(1:4) .EQ. 'WSAT' .OR.                       &
          STNID(1:4) .EQ. 'MODI' )) THEN
!
          NSTNS = NSTNS + 1
          IF (STNID(1:2) .EQ. 'PD'  ) STNID(1:8) = 'PD______'
          IF (STNID(7:7) .EQ. ' ') STNID(7:7) = '_'
          IF (STNID(6:6) .EQ. ' ') STNID(6:6) = '_'
          IF (STNID(5:5) .EQ. ' ') STNID(5:5) = '_'
          IF (STNID(4:4) .EQ. ' ') STNID(4:4) = '_'      
!
!_________FOR CONVENIENCE, ASSUME THAT ALL DATA FROM A GIVEN SATELLITE
!         IS TOGETHER IN A SINGLE BLOCK (CONTIGUOUS) ON THE INPUT FILE
!
          IF (STNID .NE. CPREVIOUS) THEN
!
!_______RETAIN SAT IDENTIFIERS IN ONEID
!
            JJJ = 1
            DO WHILE (JJJ .LE. MXSAT .AND. ONEID(JJJ) .NE. 'YYYYYYYYY')
              JJJ = JJJ + 1
            ENDDO
            IF (JJJ .GT. MXSAT) THEN
              WRITE(6,625)MXSAT,(oneid(ll),ll=1,mxsat),STNID
 625          FORMAT('DATA FROM MORE THAN',I2,' SATELLITES. STNID=',                    &
                     6(A9,', '))
              CSTATUS='ABORT'
              RETURN
            ELSE
              CPREVIOUS = STNID
              ONEID(JJJ)(1:1) = '^'
              ONEID(JJJ)(2:9) = STNID(1:8)
              STARTAD(JJJ) = NSTNS
            ENDIF
          ENDIF
          NREPTOT(JJJ) = NREPTOT(JJJ) + 1
          LTYP   = 0
          LNAT   = 0
          LSTYP  = 0
!
          DO 25 I = 1,MXELM
            LISTELE(I) = -1
 25       CONTINUE
!
!_____VALIDITY TEST FOR THE NATURE, TYPE AND SUP-TYPE OF THE BLOCK.
!     FOR SURFACE APPLICATIONS, THE NATURE MUST BE (IN BINARY)
!     0000 FOR DATA, OR 0011 FOR MARKERS.  THE TYPE MUST BE:
!     0000100 SURFACE GLOBAL, OR 0000101 SURFACE REGIONAL.
!
          QPROFIL = .FALSE.
          QPROB   = .FALSE.
          QDATA   = .FALSE.
          DBLKNO  = 0
          DO 30 I=1, NBLK
            BLK0 = I - 1
            BKNO = MRBLOC(BURPREC,-1,-1,-1,BLK0)
            IER = MRBPRM(BURPREC,BKNO,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,                  &
                         NBITD,BIT0,DATYP)
            IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
!
!_______BLOCKS CODED AS MULTI-LEVEL (LNAT GE 4) CONTAIN PRESENT WX,
!       OR CLOUD, ETC.  SINCE THESE ELEMENTS ARE NOT NEEDED, THEY WILL
!       BE IGNORED FOR NOW.  THE EXCEPTION IS FOR SATEMS, WHICH ARE
!       MULTI-LEVEL IN NATURE, AND MUST BE HANDLED AS A SPECIAL CASE.
!
            IF (LNAT .LT. 4) THEN
              IF (NVALX .NE. 1) QPROFIL = .TRUE.
              IF((LTYP .EQ. TYPVUGL .OR. LTYP .EQ. TYPVURG .OR.                         &
                  LTYP .EQ. TYPVGSA .OR. LTYP .EQ. TYPVRSA .OR.                         &
                  LTYP .EQ. TYPGLOB .OR. LTYP .EQ. TYPSATG .OR.                         &
                  LTYP .EQ. TYPRGNL .OR. LTYP .EQ. TYPSATR) .AND.                       &
                  LSTYP .EQ. 0) THEN
                IF (LNAT .EQ. NATDATA) THEN
                  QDATA = .TRUE.
                  TYPDATA = LTYP
                  DBLKNO = BKNO
                ELSEIF(LNAT .NE. NATMARK) THEN
                  QPROB = .TRUE.
                ENDIF
              ENDIF
            ENDIF
 30       CONTINUE
          IF (QPROB) WRITE(6,650)IDTYP,LTYP,STNID,LNAT
          IF (.NOT. QPROB .AND. (.NOT. QPROFIL)) THEN
            IF (QDATA) THEN
!
!___________EXTRACT DATA ELEMENT DESCRIPTORS
!
              IER = MRBPRM(BURPREC,DBLKNO,NELEM,NVALDS,NTDS,BFAM,BDESC,                 &
                           BTYPDS,NBITD,BIT0,DATYP)
              IF (NBITD .GT. 14) NBITD = 14
              IER = MRBXTR(BURPREC,DBLKNO,LSELM,TBVALD)
              IER = MRBDCL(LSELM,LISTELE,NELEM)
              IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALDS,NTDS,0)
              XLATS(NSTNS) = 0.01*LATI - 90.0
              XLONS(NSTNS) = 0.01*LONG
              IF (LONG .GT. 18000) XLONS(NSTNS) = 0.01*LONG - 360.0
            ELSE
              WRITE(6,630) STNID,IDTYP,LATI,LONG
            ENDIF
          ENDIF
        ENDIF
        GO TO 20
      ENDIF
!
!_____GET DATE FROM DERIVED DATA FILE
!
      CALL DERDATE(ISM1,ISTAMP,BURPREC,LNMX,'>>*******',DATE,TEMPS,                     &
                   CSTATUS)
      IF (CSTATUS .NE. 'OK') RETURN
      TODAYS = ISTAMP
      DO JJJ=1, MXSAT
        if (ONEID(JJJ) .ne. 'YYYYYYYYY') nsat = nsat + 1
      ENDDO
!
 630  FORMAT(' RECORD HAS NO DATA BLOCK. STNID=',A9,', IDTYP=',                         &
             I2,', LAT=',I8,', LONG=',I8)
 650  FORMAT(' QPROB IS ON. IDTYP=',I3,', LTYP=',I5,', STNID=',A9,                      &
             ', LNAT=',I2)
      RETURN
      END
