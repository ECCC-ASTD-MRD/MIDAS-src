!DECK OAREJ
!
!**PROGRAM OAREJ - PRINT OUT REPORTS REJECTD BY ANALYSIS
!
!      SUBROUTINE OAREJ
      PROGRAM OAREJ
!
      include "impnone.cdk90"
!
!AUTEUR   - C. CHARETTE
!
!REVISION 001 - C.THIBEAULT C.CHARETTE OCT 86
!               NOUVEAU FICHIER DERIVATE. SUPERAIREPS.
!
!REVISION 002 - C. THIBEAULT  MAI 91
!               CONVERSION UNIX
!REVISION 003 - C. CHARETTE DEC 91
!               CONVERSION AU FICHIER FORMAT BURP
!REVISION 004 - C. CHARETTE AVR 92
!               CONVERSION A LA NEC
!
!REVISION 005 - J. HALLE JANVIER 93
!               DONNEES HUMSAT.
!REVISION 006 - J. HALLE DECEMBER 93
!               DONNEES AMDARS/ACARS.
!
!OBJECT   - WRITES ON LINE PRINTER A LIST OF REJECTED REPORTS.
!           REWRITES THE DERIVED DATA FILE WITH FLAGS FOR REJECTS SET
!           FOR THE PLOTTING PROGRAM
!
!LANGUAGE - FORTRAN 77
!
!USAGE    -
!
!ARGUMENTS-
!           ASDER - DERIVED DATA             (RND)
!           IWOBRS- RESIDUAL FILE            (WORD/ADD)
!           L      - LINE PRINTER            (SEQ)
!           DATE   - DATE FOR EXDB
!           LOGREC - LOG FOR ERROR MESSAGES  (INACTIVE)
!           QCOBS  - WRITE EXTRA BLOCKS OF STATISTICS TO POST FILE
!                    FOR QUALITY CONTROL PURPOSES
      include "oalib.cdk90"
!
!MODULES  -
            INTEGER EXDB,EXFIN,IDATMG,FNOM,STAT
            INTEGER  MRFCLS,MRFOPC,MRFOPN,NUMBLKS
            INTEGER  MRFLOC,MRFMXL,MRFPRM,MRFGET,MRBHDR
            EXTERNAL DOREJ,IDATMG,SENDMSG,READELM
            EXTERNAL FNOM, HPALLOC, OPENDA, READDA,CHECDA,CLOSDA
            EXTERNAL ABORT, CCARD, DATMGP,DIFDATR,EXDB,EXFIN,READLBL
            EXTERNAL MRFCLS,MRFOPC,MRFOPN,NUMBLKS
            EXTERNAL MRFLOC,MRFMXL,MRFPRM,MRFGET,MRBHDR
!*
!-----------------------------------------------------------------------
      INTEGER NPOSIT, IER, JUNK
      INTEGER NHRS, IHOURS, MINS
      INTEGER I,IT,LEV,NBENR
      INTEGER IDER,IOER,ISTAT
      LOGICAL QCOBS
      REAL *8 XNHRS
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
      include "brpparm.cdk90"
      include "brpelem.cdk90"
!
      INTEGER ITOT(ITEMS), IDATE(14)
      INTEGER IDA(*),ICOO(*),IOBS(*),IRES(*),ICHK(*)
      POINTER(IPIDA,IDA)
      POINTER(IPICOO,ICOO)
      POINTER(IPIOBS,IOBS)
      POINTER(IPIRES,IRES)
      POINTER(IPICHK,ICHK)
!
      INTEGER DATE,DX,DY,GFLGS,HANDLE,IDBURP,LATI,LONG,LNGR,NSUP,SUP
      INTEGER NXAUX,TEMPS,XAUX,RUNN,DRCV,ELEV,OARS,NBLK,IUOUT
      INTEGER LSTTYP(MAXIDTP,ITEMS,MAXLEV),JSTAMP,LNMX
      CHARACTER *4 LSTITM(ITEMS)
      CHARACTER *8 CSTATUS, CLOGKEY
      CHARACTER *9 CPOIALT,CPOISFC,STNID
      LOGICAL QOAALT,QOASFC,QOAGLB,QOARGN
!
!*-------------------------------------------------------------
!
      CHARACTER *9 CLIST(7)
      CHARACTER *128 CDEF1(7), CDEF2(7)
      DATA CLIST / 'ISDER.' , 'IWOBRS.' , 'L.'    ,                                     &
                    'DATE.' ,  'LOGREC.', 'QCOBS.' , 'OSDER.' /
      DATA CDEF1 /  'tape2' ,  'tape3'  ,  '$OUT' ,                                     &
                    'OPRUN' ,   'NON'   ,   'NON' , 'tape70' /
      DATA CDEF2 /  'tape2' ,  'tape3'  ,  '$OUT' ,                                     &
                      'NON' ,   'NON'   ,   'NON' , 'tape70' /
!
      DATA LSTITM /'UU' , 'WW' , 'PN' , 'TT' , 'ES' /
      DATA CPOIALT,CPOISFC / '>>POSTALT','>>POSTSFC' /
      DATA IDER, IOER, IUOUT   / 2, 68, 70 /
!
!_____GATHER PARAMETERS AND OPEN FILES
!
      NPOSIT = 1
      CALL CCARD(CLIST,CDEF1,CDEF2,7,NPOSIT)
!
      IER = FNOM(IDER,CDEF2(1),'RND',0)
      IER = FNOM(IUOUT,CDEF2(7),'RND',0)
      IER = FNOM(6,CDEF2(3),'SEQ',0)
      IER = FNOM(IOER,CDEF2(2),'RND',0)
!
      JUNK=EXDB('sfc.oarej',VERSION,CDEF2(4))
      READ(CDEF2(4),*,IOSTAT=STAT) JUNK
      CSTATUS='OK'
      CLOGKEY=CDEF2(5)
      QCOBS = .FALSE.
      IF(CDEF2(6) .NE. 'NON' ) QCOBS=.TRUE.
!
!_____VERIFIER SI LE FICHIER DERIVAT EST VIDE
      IER = NUMBLKS(IDER)
      IF (IER .EQ. 0 ) GO TO 35
!
!_____READ LABEL RECORD
!
      CALL OPENDA(IOER)
      CALL READLBL(IOER)
!
!
      NBENR = MRFOPN(IDER, 'APPEND')
!
      WRITE(6,*)' OAREJ-LE NOMBRE D ENREG SUR LE FICHIER ',NBENR
!
      IER = MRFOPN(IUOUT, 'CREATE')
      IF(NBENR .LE. 1 ) GO TO 35
!
!_____OPTION REGULIERE POUR DIAGNOSTIQUES DES ROUTINES BURP
!
      IER = MRFOPC('MSGLVL','FATAL')
!
!
!_____LIRE LES ELEMENTS DE BURP
!
      CALL READELM
!      WRITE(6,NML=LSTELM)
!
!_____LIRE L'ENREGISTREMENT RESUME
!
      QOAALT = .FALSE.
      QOASFC = .FALSE.
      QOAGLB = .FALSE.
      QOARGN = .FALSE.
      HANDLE = 0
      SUP    = 0
      XAUX   = 0
      NSUP   = 0
      NXAUX  = 0
      NSUP   = 0
      HANDLE = 0
      LNMX = MRFMXL(IDER)
      LNMX = LNMX + 10
      HANDLE = MRFLOC(IDER,0,'>>*******',-1,-1,-1,-1,-1,SUP,NSUP)
      IER    = MRFPRM(HANDLE,STNID,IDBURP,LATI,ICUTOFF,DX,DY,                           &
                      DATE,TEMPS,GFLGS,SUP,NSUP,LNGR)
!
!      WRITE(6,*)' OAREJ-DBUG-HANDLE-STNID-IDBURP-LATI-ICUTOFF-DX-DY-',
!     1          'DATE-TEMPS-GFLGS-SUP-NSUP-LNGR ',HANDLE,STNID,IDBURP,
!     2          LATI,ICUTOFF,DX,DY,DATE,TEMPS,GFLGS,SUP,NSUP,LNGR
!
!_____VERIFIER LE TYPE DE FICHIER (ALTITUDE OU SURFACE)
!
      IF(STNID .EQ. CPOIALT) THEN
        QOAALT = .TRUE.
      ELSEIF(STNID .EQ. CPOISFC) THEN
        QOASFC = .TRUE.
      ELSE
        WRITE(6,*)' EXTBURP ***ATTN*** - MAUVAIS FICHIER-ABORT '
        CSTATUS = 'ABORT'
        GO TO 550
      ENDIF
!
      WRITE(6,*)' OAREJ- ENREGISTREMENT RESUME-STNID-QOAALT-QOASFC ',                   &
                  STNID,QOAALT,QOASFC
!
!_____VERIFIER LE TYPE DE AO (GLOBAL OU REGIONAL)
!
      CALL HPALLOC(IPIDA,LNMX,IER,1)
      IDA(1) = LNMX
      IER = MRFGET(HANDLE,IDA)
      IER = MRBHDR(IDA,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,ELEV,                   &
                   DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
      IF(.NOT.BTEST(RUNN,BITRUN)) THEN
        QOAGLB = .TRUE.
      ELSE
        QOARGN = .TRUE.
      ENDIF
!
      WRITE(6,*)' OAREJ- TYPE D ANALYSE-QOAGLB-QOARGN ',                                &
                  QOAGLB,QOARGN
!
      IDATE(1) = 0
      IDATE(4) = DATE/10000
      IDATE(2) = (DATE-IDATE(4)*10000)/100
      IDATE(3) = DATE-(10000*IDATE(4) + 100*IDATE(2))
      IDATE(5) = TEMPS/100
      IDATE(6) = TEMPS-(IDATE(5)*100)
      JSTAMP   = IDATMG(IDATE)
!
      LNMX = MRFMXL(IDER)
      LNMX = LNMX + 10
!
!_____INITIALISER LSTTYP A ZERO
!
      DO 30 I=1,MAXIDTP
        DO 20 IT=1,ITEMS
          DO 10 LEV=1,MAXLEV
            LSTTYP(I,IT,LEV) = 0
   10     CONTINUE
   20   CONTINUE
   30 CONTINUE
!
      IF (NREPTOT.EQ.0) THEN
        CSTATUS = 'ANORMAL'
        WRITE(6,620)
        GO TO 550
      ENDIF
!
      GO TO 36
!************************************************************
!
!_____LE FICHIER DERIVAT EST VIDE (AUCUN RAPPORT N EST PRESENT
!
   35 CONTINUE
        WRITE(6,*)' OAREJ-DERIVED DATA FILE EMPTY'
        CALL SENDMSG('OA','OAREJ CANNOT LIST REJECTED DATA',                            &
                     2,CLOGKEY)
        CSTATUS='ABNORMAL'
        GO TO 550
!
!************************************************************
!
!_____CHECK DATE TIME STAMPS
!
   36 CONTINUE
      CALL DIFDATR(ISTAMP,JSTAMP,XNHRS)
      NHRS = NINT(XNHRS)
      IF(NHRS.NE.0 ) THEN
        WRITE(6,*)' OAREJ- RESIDUAL STAMP .NE. DERIVATE STAMP'
        WRITE(6,601) ISTAMP,JSTAMP
        CALL SENDMSG('OA','OAREJ- CANNOT LIST REJECTED DATA',                           &
                     2,CLOGKEY)
        CSTATUS='ABNORMAL'
        GO TO 550
      ENDIF
!
!************************************************************
!_____CALCULATE CUTOFF TIME W.R.T. DATE TIME OF RUN
!
      IHOURS    = ICUTOFF/60
      MINS      = ICUTOFF- 60 * IHOURS
      IDATE(14) = ISTAMP
      CALL DATMGP(IDATE)
      WRITE(6,600) (IDATE(I),I=7,11), IHOURS, MINS
      WRITE(6,610)
!****************************************************************
!_____RESERVE MEMORY
!
      CALL HPALLOC(IPICOO,NSCOO*NWSECT,IER,1)
      CALL HPALLOC(IPIOBS,NSOBS*NWSECT,IER,1)
      CALL HPALLOC(IPIRES,NSRES*NWSECT,IER,1)
      CALL HPALLOC(IPICHK,NSCHK*NWSECT,IER,1)
      CALL READDA(IOER,ICOO,NSCOO,ISCOO)
      CALL CHECDA(IOER)
      CALL READDA(IOER,IOBS,NSOBS,ISOBS)
      CALL CHECDA(IOER)
      CALL READDA(IOER,IRES,NSRES,ISRES)
      CALL CHECDA(IOER)
      CALL READDA(IOER,ICHK,NSCHK,ISCHK)
      CALL CHECDA(IOER)
!      CALL READDA(IOER,IVER,NSVER,ISVER)
!      CALL CHECDA(IOER)
!
!_____PROCESS STATIONS
!
      ISTAT = -1
!      CALL DOREJ (IOBS,IRES,ICHK,IVER,                                                  &
      CALL DOREJ (IOBS,IRES,ICHK,                                                  &
                  ICOO,NREPTOT,IDA,LNMX,LSTTYP,IDATE,                                   &
                  IHOURS,MINS,IDER,QOAALT,QOASFC,QOAGLB,                                &
                  QOARGN,CLOGKEY,CITRES,ISTAT,QCOBS,IUOUT)
!
      IF(ISTAT.EQ.0) THEN
        WRITE(6,*)' OAREJ-PROBLEME DANS DOREJ '
        CALL SENDMSG('OA','OAREJ CANNOT LIST >REJECTED DATA',                           &
                     2,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 550
      ENDIF
!
      WRITE(6,630)
      WRITE(6,635)
      WRITE(6,633)
      WRITE(6,650)
!
      DO 140 LEV=1,NLRES
        WRITE(6,660)
!
        DO 120 IT =2,ITEMS
          ITOT(IT) = 0
          DO 110 I=1,MAXIDTP
            ITOT(IT) = ITOT(IT) + LSTTYP(I,IT,LEV)
  110     CONTINUE
          WRITE(6,640) LVRES(LEV),LSTITM(IT)(1:2),(LSTTYP(I,IT,LEV),                    &
                       I=1,24)
  120   CONTINUE
        WRITE(6,670)
        DO 130 IT=2,ITEMS
          WRITE(6,640)LVRES(LEV),LSTITM(IT)(1:2),(LSTTYP(I,IT,LEV),                     &
                      I=25,MAXIDTP),ITOT(IT)
  130   CONTINUE
  140 CONTINUE
  550 CONTINUE
      CALL CLOSDA(IOER)
      IER = MRFCLS(IDER)
      IER = MRFCLS(IUOUT)
      JUNK= EXFIN('OAREJ',CSTATUS,'UPAIR-OA')
      IF(CSTATUS.EQ.'ABORT') CALL ABORT
!***********************************************************
  600 FORMAT ('1DATA REJECTED AND REACCEPTED BY OA FOR ',5A4,                           &
              ' WITH DATA CUTOFF TIME OF +',I5,3X,'HOURS',                              &
              I5,3X,'MINUTES')
  601 FORMAT(1X,'RESIDUAL DATE STAMP = ',I10,5X,                                        &
            'DERIVATE STAMP = ',I10)
  607 FORMAT(1X,'OARJD-RESFILE-IDTYP ',I5,' DERFILE-IDTYP ',I5)
  610 FORMAT('0 INDEX   IDENT      TYPE         LAT   LONG  LEVEL ITEM',                &
           '     OBSVD     FCST    CHECK  REJ HRA VRJ VRA VTP OMT')
  620 FORMAT (/////' NO REPORTS     NO REJECTS')
  630 FORMAT('1REJECTED REPORTS BY TYPE FOUND IN O. A.',/                               &
             '0        LAND RAWINSONDE  =  1',                                          &
              /T7, '   SHIP RAWINSONDE  =  2',                                          &
              /T7, '   LAND PIBAL       =  3',                                          &
              /T7, '   SHIP PIBAL       =  4',                                          &
              /T7, '   LAND SURFACE     =  5',                                          &
              /T7, '   SHIP SURFACE     =  6',                                          &
              /T7, '   SATEM            =  7',                                          &
              /T7, '   SATOB            =  8',                                          &
              /T7, '   AIRCRAFT         =  9',                                          &
              /T7, '   ANAL BOGUS       = 10',                                          &
              /T7, '   REPAIR BOGUS     = 11',                                          &
              /T7, '   BUOYS            = 12',                                          &
              /T7, '   DRIFTING BUOYS   = 13',                                          &
              /T7, '   DROP SONDES      = 14',                                          &
              /T7, '   WSAT SST         = 15',                                          &
              /T7, '   SUPER SURFACE    = 16',                                          &
              /T7, '   AMSR SST         = 17',                                          &
              /T7, '   BATHY            = 18')
  635 FORMAT('         AMDARS ACARS     = 19',                                          &
              /T7, '   TRMM SST         = 20',                                          &
              /T7, '   ATSR DAY         = 21',                                          &
              /T7, '   ATSR NIGHT       = 22',                                          &
              /T7, '   MCSST DAY        = 23',                                          &
              /T7, '   MCSST NIGHT      = 24',                                          &
              /T7, '   TESAC            = 25',                                          &
              /T7, '   MODIS 4u NIGHT   = 26',                                          &
              /T7, '   UNUSED           = 27',                                          &
              /T7, '   UNUSED           = 28',                                          &
              /T7, '   UNUSED           = 29',                                          &
              /T7, '   UNUSED           = 30',                                          &
              /T7, '   UNUSED           = 31',                                          &
              /T7, '   UNUSED           = 32',                                          &
              /T7, '   UNUSED           = 33',                                          &
              /T7, '   UNUSED           = 34',                                          &
              /T7, '   UNUSED           = 35',                                          &
              /T7, '   UNUSED           = 36')
  633 FORMAT('         UNUSED           = 37',                                          &
              /T7, '   UNUSED           = 38',                                          &
              /T7, '   UNUSED           = 39',                                          &
              /T7, '   UNUSED           = 40',                                          &
              /T7, '   UNUSED           = 41',                                          &
              /T7, '   UNUSED           = 42',                                          &
              /T7, '   UNUSED           = 43',                                          &
              /T7, '   UNUSED           = 44',                                          &
              /T7, '   UNUSED           = 45',                                          &
              /T7, '   UNUSED           = 46',                                          &
              /T7, '   NONE OF THE ABOVE= 47',                                          &
              /T7, '   TOTAL            = 48')
  640 FORMAT(1X,I5,1X,A2,24I5)
  650 FORMAT('-IDTYPE      1    2    3    4    5    6    7    8',                       &
                      '    9   10   11   12   13   14   15   16',                       &
                      '   17   18   19   20   21   22   23   24')
  660 FORMAT(1X)
  670 FORMAT('0TYPE       25   26   27   28   29   30   31   32',                       &
                      '   33   34   35   36   37   38   39   40',                       &
                      '   41   42   43   44   45   46   47   48')
!
      STOP
      END
