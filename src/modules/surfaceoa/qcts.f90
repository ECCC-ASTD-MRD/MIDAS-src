      SUBROUTINE QCTS(NUM,IUSMIN,IUSMOUT,BURPREC,LNMX,IUREJ,ELEV,                       &
                      DELTAZ,QDRIBU,CSTATUS)
      IMPLICIT NONE
      INTEGER NUM,IUSMIN,IUSMOUT,LNMX,IUREJ
      INTEGER BURPREC(LNMX)
      REAL    DELTAZ
      REAL    ELEV(NUM)
      CHARACTER *8 CSTATUS
      LOGICAL QDRIBU
!
!AUTHOR: B. BRASNETT  MAY 1997
!
!PURPOSE:  CHECKS ELEVATION OF STATIONS REPORTING TEMPERATURE
!          AND REJECTS THOSE STATIONS MORE THAN 400M FROM THE
!          MEAN TOPOGRAPHY (ARRAY ELEV)
!
!ARGUMENTS:
!  I   NUM         - NUMBER OF STATIONS ON BURP FILE
!  I   IUSMIN      - UNIT NUMBER OF INPUT BURP FILE
!  I   IUSMOUT     - UNIT NUMBER OF OUTPUT BURP FILE
!  I   BURPREC     - WORK ARRAY
!  I   LNMX        - LENGTH OF BURPREC
!  I   IUREJ       - UNIT NUMBER OF REJECT FILE
!  I   ELEV        - TOPOGRAPHY FIELD INTERPOLATED TO EACH STATION
!  I   DELTAZ      - ALLOWED DIFFERENCE BETWEEN STATION ELEVATION AND
!                    TOPOGRAPHY
!  I   QDRIBU      - INCLUDE TEMPERATURES FROM ARCTIC OCEAN DRIFTERS
!                    WHEN .TRUE.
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
      INTEGER MRFGOR
      EXTERNAL MRFGOR
!***********************************************************************
!
      REAL    DBELEV,DIFF,XMSDATA
      INTEGER NSTN,NSUP,IER,HANDLE,TEMPS,GFLGS,IDTYP,LATI,LONG,DX,DY
      INTEGER ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,XAUX,NXAUX,II,CURBLK
      INTEGER CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0,COUNT
      INTEGER DATYP,LNAT,LTYP,LSTYP,DESCTS,INDTS,I,UNREP
      INTEGER DESCMK,MBLKNO,IMKS
      INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
      INTEGER MARKER(MXELM*MXVAL*MXBLKS)
      REAL    BDATA(MXELM*MXVAL*MXBLKS)
      CHARACTER *9 STNID
      LOGICAL QWRITE
      DATA DESCTS,DESCMK                                                                &
          / 12004,212004/
!
!_____OPEN THE OUTPUT DERIVATE FILE
!
      IER = MRFOPN(IUSMOUT,'CREATE')
!
!_____OPEN THE REJECT FILE
!
      IER = MRFOPN(IUREJ, 'CREATE')
!
      COUNT = 0
      UNREP = 0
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
              IF (LISTELE(I) .EQ. DESCTS) THEN
                INDTS = I
                IMKS = NINT(BDATA(INDTS))
              ENDIF
              IF (LISTELE(I) .EQ. DESCMK) MBLKNO = CODDBLK
 30         CONTINUE
 40       CONTINUE
!
          NSTN = NSTN + 1
!
!_________SCREEN OUT MARITIME STATIONS AND STATIONS NOT REPORTING
!         TEMPERATURE EXCEPT DRIFTERS ON ICE PACK OF ARCTIC OCEAN
!
          ! Note from Andre Plante dec 2014
          ! nint(xmsdata) produces a floating invalid on intel compiler which is ok
          ! since the missing value is 1.0e+30. One cannot take the nint of this number.
          ! The intent of the programer here was to check if IMKS is not equals to XMSDATA
          ! To do this we float IMKS and test if the absolute difference with XMSDATA is
          ! grather the smallest value of the type of XMSDATA (function  epsilon(XMSDATA))
          ! Origibal code:
          ! IF ( INDTS .NE. -1 .AND. IMKS .NE. NINT(XMSDATA) .AND.                       &
          !
          ! Encode mieux
          ! IMKS .NE. NINT(XMSDATA) est toujours vrai car un entier de peut pas egale 1 e+30
          ! Donc
          ! IF ( INDTS .NE. -1 .AND. .true. .AND.                       &
          ! Plus simplement
          ! IF ( INDTS .NE. -1 .AND.                       &
          
!           IF ( INDTS .NE. -1 .AND. ( abs(float(IMKS) - XMSDATA) > epsilon(XMSDATA) ) .AND.                       &
           IF ( INDTS .NE. -1 .AND.                      &
                IDTYP .NE. 13 .AND. IDTYP .NE. 147 .AND.                                &
                ELEV(NSTN) .GT. -99900.) THEN
             QWRITE = .FALSE.
             IF (IDTYP .EQ. 18) THEN
               IF (QDRIBU .AND. LATI .GT. 15000) QWRITE = .TRUE.
             ELSE
               QWRITE = .TRUE.
             ENDIF
!          IF (.NOT. (INDTS .EQ. -1 .OR. IMKS .EQ. NINT(XMSDATA) .OR.
!     1       IDTYP .EQ. 13 .OR. IDTYP .EQ. 18 .OR. IDTYP .EQ. 147)) THEN
!
!     1       IDTYP .EQ. 13 .OR. IDTYP .EQ. 147 .OR.
!     2      (IDTYP .EQ. 18 .AND. LATI .LT. 15000))) THEN
            IF (QWRITE) THEN
              COUNT = COUNT + 1
              DBELEV = FLOAT(ELEVATN - 400)
              DIFF = DBELEV - ELEV(NSTN)
              IF (ABS(DIFF) .GT. DELTAZ) THEN
                GFLGS = IBSET(GFLGS,7)
                GFLGS = IBSET(GFLGS,12)
                IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                    &
                             LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,RUNN,                &
                             SUP,NSUP,XAUX,NXAUX)
                IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                MARKER(INDTS) = IBSET(MARKER(INDTS),8)
                IER = MRBREP(BURPREC,MBLKNO,MARKER)
                IER = MRFPUT(IUREJ,0,BURPREC)
                UNREP = UNREP + 1
              ELSE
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
 600  FORMAT(I4,' STATIONS REPORTING TEMPERATURE WERE FOUND, OF WHICH')
      WRITE(6,660)UNREP
 660  FORMAT(I4,' STATIONS WERE BLACKLISTED DUE TO UNREPRESENTATIVE ',                  &
             'STATION ELEVATION.')
!
!_____CLOSE REJECT FILE
!
      IER = MRFCLS(IUREJ)
      IER = MRFCLS(IUSMOUT)
      IER = MRFCLS(IUSMIN)
      RETURN
      END
