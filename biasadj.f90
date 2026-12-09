!**S/R BIASADJ - READS SATELLITE BIASES ON A GRID AND INTERPOLATES THEM
!                TO RETRIEVAL LOCATIONS.  WRITES OUT RETRIEVALS WITH BIAS
!                REMOVED
!
      SUBROUTINE BIASADJ(IUDERI,IUOUT,IUBIAS,DESC,DMEAN,NMEAN,                          &
                         NSDIM,EWDIM,WRK,WRK2,LNMX,DINTRP,                              &
                         NINTRP,NSTNS,NSAT,NUMREC,ONEID,NNUMDBD,DNUMDBD,                &
                         NMEANABS,DMEANABS,NCOUNT,DCOUNT,MXELM,                         &
                         LISTELE, STARTAD,NREPTOT,TODAYS,XLATS,XLONS)
      IMPLICIT NONE
      INTEGER IUDERI,IUOUT,IUBIAS,DESC,NSDIM,EWDIM
      INTEGER LNMX,NSTNS,NSAT,MXELM
      INTEGER TODAYS
      INTEGER WRK(LNMX),WRK2(LNMX),STARTAD(NSAT),NREPTOT(NSAT)
      INTEGER NUMREC(NSAT)
      INTEGER NNUMDBD(NSAT),DNUMDBD(NSAT)
      INTEGER NCOUNT(0:20,NSAT),DCOUNT(0:20,NSAT)
      REAL    NMEANABS(NSAT),DMEANABS(NSAT)
      REAL    DMEAN(EWDIM,NSDIM,NSAT),NMEAN(EWDIM,NSDIM,NSAT)
      REAL    DINTRP(NSTNS),NINTRP(NSTNS),XLATS(NSTNS),XLONS(NSTNS)
      CHARACTER *9 ONEID(NSAT)
      INTEGER LISTELE(MXELM)
!
!AUTHOR: B. BRASNETT  September, 2010
!
!ARGUMENTS:
!   I   IUDERI - UNIT NUMBER FOR CURRENT OBSERVATIONS
!   I   IUOUT  - UNIT NUMBER FOR CURRENT OBSERVATIONS WITH BIAS REMOVED
!   I   DESC   - BURP DESCRIPTOR FOR ELEMENT TO BE DEBIASED
!   I   NSDIM,EWDIM - DIMENSIONS OF MEAN
!   I   WRK    - BURP WORK SPACE
!   I   WRK2   - BURP WORK SPACE
!   I   LNMX   - LENGTH OF WRK, WRK2
!   I   LATS   - VECTOR OF LATITUDES OF REPORTS
!   I   LONGS  - VECTOR OF LONGITUDES OF REPORTS
!   I   NSTNS  - DIMENSIONS OF ARRAYS DINTRP, NINTRP, LATS AND LONGS
!   I   D(N)INTERP - WORK ARRAYS TO HOLD THE BIASES INTERPOLATED TO OBS
!   I   NUMREC - LIST CONTAINING THE NUMBER OF RECORDS ON THE HISTORY FILE
!                ASSOCIATED WITH EACH SATELLITE
!   I   ONEID  - LIST OF IDENTIFIERS FOR THE DIFFERENT SATELLITE RECORDS
!                OF THE HISTORY FILE
!   I   STARTAD- INDEX (IN ARRAYS LATS AND LONGS) OF THE FIRST REPORT FOR EACH
!                SATELLITE
!   I   NREPTOT- NUMBER OF REPORT FOR CURRENT DAY FOR EACH SATELLITE
!   I   TODAYS - TODAYS DATE FROM THE CURRENT ANALYSIS RECORD
!
!
!IMPLICITS:
      INTEGER ELEMIN
      PARAMETER(ELEMIN=255)
      REAL    ZTHRESH
      PARAMETER (ZTHRESH = 90.)
!
!EXTERNALS:
      INTEGER NUMBLKS,MRFOPN,MRFCLS,MRFLOC,MRFGET,MRBLOC,MRBHDR,MRBPRM
      INTEGER MRBXTR,MRBDCL,MRBCVT,MRBINI,MRBCOL,MRBADD,MRFPUT
      INTEGER EZQKDEF,EZSETOPT,GDLLSVAL,MRFOPC,FSTPRM,FSTLIR
      INTEGER MRFVOI,FSTVOI,FSTINF,FSTOPC
      EXTERNAL NUMBLKS,MRFOPN,MRFCLS,MRFLOC,MRFGET,MRBLOC,MRBHDR,MRBPRM
      EXTERNAL MRBXTR,MRBDCL,MRBCVT,MRBINI,MRBCOL
      EXTERNAL MRBADD,MRFPUT,NEWDATE,MRFOPC,FSTPRM,FSTLIR
      EXTERNAL EZQKDEF,EZSETOPT,GDLLSVAL,MRFVOI,FSTVOI,FSTINF,FSTOPC
!
!***********************************************************************
      INTEGER I,J,K,IER,NBLKO,HANDLE,IG1,IG2,IG3,IG4
      INTEGER NSUP,TEMPS,GFLGS,BTYPDS,NBITD,BIT0,DATYP,NUMDIF,REMAINDR
      INTEGER IDTYP,LATI,LONG,DX,DY,ELEV,DRCV,DATE,OARS,RUNN,NBLK,RNUM
      INTEGER SUP, XAUX,NXAUX,BKNO,BLK0,NELEM,NVALDS,NTDS,BFAM,BDESC,IND
      INTEGER NVALX,BTYP,NTX,IDX,BLKOUT,II,INDEX
      INTEGER DESCAN,IDXAN,GDGEM,DESCSOL,LLL
      INTEGER NIX,NJX,NKX
      INTEGER IREC,NI,NJ,NK,STIME,SVALID,NPAS,NBITS,UBC
      INTEGER LEVEL,IP2,IP3,EXT1,EXT2,EXT3,SWA,LNG,DLTF
      REAL    DIFF,OBS,LWRBND,UPRBND,ANOBS,SOLAR
      INTEGER LSELM(ELEMIN),TBVALD(ELEMIN)
      REAL    BDATA(ELEMIN),DIFFMAX(3)
      LOGICAL QFOUND
      CHARACTER *9 STNID,CDERSFC
      CHARACTER *12 CETIKET,CETIK
      CHARACTER *1 CGTYP,CTYP,CGRTYP
      character *4 CNOM
      DATA    CDERSFC / '>>DERISFC' /
      DATA    DESCAN, DESCSOL                                                           &
             / 22192,    7025 /
!
      WRK2(1) = LNMX
      DO 3 LLL=1,NSAT
        DO 3 I=0,20
          NCOUNT(I,LLL) = 0
          DCOUNT(I,LLL) = 0
 3    CONTINUE
!
!_____OPEN THE OUTPUT DERIVATE FILE
!
      NBLKO = NUMBLKS (IUOUT)
      WRITE(6,600)IUOUT,NBLKO
      IF (NBLKO .LE. 0) THEN
        IER = MRFOPN(IUOUT,'CREATE')
      ELSE
        IER = MRFOPN(IUOUT,'APPEND')
      ENDIF
      NSUP = 0
      NXAUX = 0
!
      CETIKET(1:12) = '            '
      IER = FSTOPC('MSGLVL','INFORM',0)
      WRITE(6,640) NSAT                                  
 640  FORMAT('NUMBER OF SATELLITES:',I2)                            
      DO LLL = 1, NSAT
!
!_______DO NO BIAS ADJUSTMENT IF ALL RECORDS ARE NOT PRESENT
!
        CETIKET(1:6) = ONEID(LLL)(2:7)
        CETIKET(7:7) = 'N'
        write(6,645) cetiket                    
 645    format('searching for bias analysis with etiquette:',a12)
        IREC = FSTINF(IUBIAS,NIX,NJX,NKX,-1,CETIKET,-1,-1,-1,'A','BIAS')
        IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,                    &
                     LEVEL,IP2,IP3,CTYP,CNOM,CETIK,CGRTYP,IG1,IG2,                      &
                     IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(NMEAN(1,1,LLL),IUBIAS,NIX,NJX,NKX,STIME,CETIKET,                  &
                      LEVEL,IP2,IP3,'A','BIAS')
        CETIKET(7:7) = 'D'
        write(6,645) cetiket                    
        IER = FSTLIR(DMEAN(1,1,LLL),IUBIAS,NIX,NJX,NKX,-1,CETIKET,LEVEL,                &
                     IP2,IP3,'A','BIAS')
!
!_______INTERPOLATE THE BIASES TO THE CURRENT OBSERVATIONS
!       DEFINE INPUT GRID
!
        IER = EZSETOPT('INTERP_DEGREE','LINEAR')
        GDGEM = EZQKDEF(EWDIM,NSDIM,'B',IG1,IG2,IG3,IG4,0)
        IER = GDLLSVAL(GDGEM,NINTRP(STARTAD(LLL)),NMEAN(1,1,LLL),                       &
               XLATS(STARTAD(LLL)),XLONS(STARTAD(LLL)),NREPTOT(LLL))
        IER = GDLLSVAL(GDGEM,DINTRP(STARTAD(LLL)),DMEAN(1,1,LLL),                       &
               XLATS(STARTAD(LLL)),XLONS(STARTAD(LLL)),NREPTOT(LLL))
      ENDDO
      IER = FSTOPC('MSGLVL','ERRORS',0)
!
!_____READ THE CURRENT OBSERVATIONS AND SUBTRACT BIASES
!
      INDEX = 0
      NNUMDBD = 0
      DNUMDBD = 0
      NMEANABS = 0.
      DMEANABS = 0.
      HANDLE = 0
      IER = MRFOPC('ERRTOLR','INFORMATIF')
 60   HANDLE = MRFLOC(IUDERI,HANDLE,'*********',-1,-1,-1,-1,-1,-1,                      &
                      NSUP)
      IF (HANDLE .GE. 0) THEN
        IER = MRFGET(HANDLE,WRK)
        IER = MRBHDR(WRK,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,DY,                       &
                    ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
        IF (STNID(1:2) .NE. '>>' .AND. IDTYP .EQ. 88 .AND.                              &
           (STNID(1:2) .EQ. 'NO'   .OR. STNID(1:2) .EQ. 'PD'   .OR.                     &
            STNID(1:4) .EQ. 'AMSR' .OR. STNID(1:4) .EQ. 'ATSR' .OR.                     &
            STNID(1:3) .EQ. 'MET'  .OR. STNID(1:4) .EQ. 'ENVI' .OR.                     &
            STNID(1:4) .EQ. 'TRMM' .OR. STNID(1:4) .EQ. 'WSAT' .OR.                     &
            STNID(1:4) .EQ. 'MODI')) THEN
          INDEX = INDEX + 1
          IER = MRBINI(IUOUT,WRK2,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,                    &
                       DX,DY,ELEV,DRCV,DATE,OARS,RUNN,SUP,NSUP,XAUX,                    &
                       NXAUX)
          DO II = 1, NSAT
            IF (STNID(1:2) .EQ. 'PD'  ) STNID(3:6) = '____'
            IF (STNID(1:4) .EQ. 'AMSR') STNID(6:6) = '_'
            IF (STNID(1:4) .EQ. 'TRMM') STNID(5:6) = '__'
            IF (STNID(1:4) .EQ. 'WSAT') STNID(5:6) = '__'
            IF (STNID(1:4) .EQ. 'ATSR') STNID(6:6) = '_'
            IF (STNID(1:2) .EQ. 'NO'  ) then      
              if (STNID(5:6) .EQ. '  ') STNID(5:6) = '__'                       
            ENDIF                                   
            IF (STNID(1:6) .EQ. ONEID(II)(2:7)) LLL = II
          ENDDO
          DO 80 J=1,NBLK
            QFOUND = .FALSE.
            BLK0 = J-1
            BKNO = MRBLOC(WRK,-1,-1,-1,BLK0)
            IER = MRBPRM(WRK,BKNO,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,                      &
                         NBITD,BIT0,DATYP)
            IER = MRBXTR(WRK,BKNO,LSELM,TBVALD)
            IER = MRBDCL(LSELM,LISTELE,NELEM)
            IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
            IDX = -1
            DO 70 I=1,NELEM
              IF (LISTELE(I) .EQ. DESC) THEN
                QFOUND = .TRUE.
                OBS = BDATA(I)
                IDX = I
              ENDIF
              IF (LISTELE(I) .EQ. DESCAN) THEN
                IDXAN = I
                ANOBS = BDATA(I)
              ENDIF
              IF (LISTELE(I) .EQ. DESCSOL) SOLAR = BDATA(I)
 70         CONTINUE
!
            IF (QFOUND) THEN
              IF (SOLAR .LE. ZTHRESH) THEN
!                  if (lll .eq. 1) then
!                  write(6,789)stnid,lati,xlats(index),long,xlons(index),
!     1                   DINTRP(index)
! 789              format('stnid=',a9,', lati=',i6,', la=',f6.2,
!     1                   ', long=',i6,', lo=',f7.2,', DINTRP=',f9.5)
!                  endif
                  BDATA(IDX) = OBS - DINTRP(INDEX)
                  DMEANABS(LLL) = DMEANABS(LLL) +                                       &
                                  ABS(DINTRP(INDEX))
                  IND = (0.05 + ABS(DINTRP(INDEX)))*10.
                  DCOUNT(MIN0(IND,20),LLL) = DCOUNT(MIN0(IND,20),LLL)+ 1
                  DNUMDBD(LLL) = DNUMDBD(LLL) + 1
                  IF (IDXAN .NE. -1) THEN
                    BDATA(IDXAN) = ANOBS - DINTRP(INDEX)
                  ENDIF
              ELSE
                  BDATA(IDX) = OBS - NINTRP(INDEX)
                  NMEANABS(LLL) = NMEANABS(LLL) +                                       &
                                  ABS(NINTRP(INDEX))
                  IND = (0.05 + ABS(NINTRP(INDEX)))*10.
                  NCOUNT(MIN0(IND,20),LLL) = NCOUNT(MIN0(IND,20),LLL)+ 1
                  NNUMDBD(LLL) = NNUMDBD(LLL) + 1
                  IF (IDXAN .NE. -1) THEN
                    BDATA(IDXAN) = ANOBS - NINTRP(INDEX)
                  ENDIF
              ENDIF
              IER = MRBCOL(LISTELE,LSELM,NELEM)
              IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,1)
            ENDIF
            IER = MRBADD(WRK2,BLKOUT,NELEM,NVALX,NTX,BFAM,BDESC,                        &
                         BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)
 80       CONTINUE
          IER = MRFPUT(IUOUT,0,WRK2)
        ELSE
!
!_________INCLUDE THE IN SITU DATA IN THE OUTPUT FILE
!
          IER = MRFPUT(IUOUT,0,WRK)
        ENDIF
        GO TO 60
      ENDIF
      DO LLL=1,NSAT
        IF (ONEID(LLL)(2:3) .EQ. 'NO'   .OR.                                            &
            ONEID(LLL)(2:3) .EQ. 'PD'   .OR.                                            &
            ONEID(LLL)(2:5) .EQ. 'AMSR' .OR.                                            &
            ONEID(LLL)(2:5) .EQ. 'ATSR' .OR.                                            &
            ONEID(LLL)(2:5) .EQ. 'ENVI' .OR.                                            &
            ONEID(LLL)(2:4) .EQ. 'MET'  .OR.                                            &
            ONEID(LLL)(2:5) .EQ. 'TRMM' .OR.                                            &
            ONEID(LLL)(2:5) .EQ. 'MODI' .OR.                                            &
            ONEID(LLL)(2:5) .EQ. 'WSAT') THEN
          WRITE(6,625)
          NMEANABS(LLL) = NMEANABS(LLL)/FLOAT(NNUMDBD(LLL))
          DMEANABS(LLL) = DMEANABS(LLL)/FLOAT(DNUMDBD(LLL))
          WRITE(6,610) ONEID(LLL)(2:8),NNUMDBD(LLL),NMEANABS(LLL)
 610      FORMAT('NUMBER OF NIGHTTIME RETRIEVALS DEBIASED FOR ',A7,                     &
               ' IS',I7,', AND THE MEAN ABSOLUTE VALUE OF THE ',                        &
               'BIASES REMOVED=',F5.3)
          DO 90 I=0,20
            LWRBND = AMAX1(FLOAT(I)*0.1 - 0.05,0.0)
            UPRBND = FLOAT(I)*0.1 + 0.05
            IF (I .EQ. 20) UPRBND = 5.0
            WRITE(6,620)LWRBND,UPRBND,NCOUNT(I,LLL)
 620        FORMAT(F4.2,'<ABS(BIAS)<',F4.2,                                             &
                   ', NUMBER OF CASES(NIGHT):',I6)
 90       CONTINUE
          WRITE(6,625)
 625      FORMAT(/)
          WRITE(6,627) ONEID(LLL)(2:8),DNUMDBD(LLL),DMEANABS(LLL)
 627      FORMAT('NUMBER OF DAYTIME RETRIEVALS DEBIASED FOR ',A7,                       &
                 ' IS',I7,', AND THE MEAN ABSOLUTE VALUE OF THE ',                      &
                 'BIASES REMOVED=',F5.3)
          DO 100 I=0,20
            LWRBND = AMAX1(FLOAT(I)*0.1 - 0.05,0.0)
            UPRBND = FLOAT(I)*0.1 + 0.05
            IF (I .EQ. 20) UPRBND = 5.0
            WRITE(6,630)LWRBND,UPRBND,DCOUNT(I,LLL)
 630        FORMAT(F4.2,'<ABS(BIAS)<',F4.2,', NUMBER OF CASES(DAY):',I6)
 100      CONTINUE
        ENDIF
      ENDDO
!      IER = MRFVOI(IUOUT)
      IER = MRFCLS(IUOUT)
 600  FORMAT(' NUMBER OF BLOCKS IN FILE',I3,' IS',I6)
      RETURN
      END
