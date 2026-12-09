!**PROGRAM OACHK - OBJECTIVE ANALYSIS, DATA CHECKING PHASE
!
!      SUBROUTINE OACHK
      PROGRAM OACHK
!
      IMPLICIT NONE
!
      include "histo.cdk90"
!
!LANGUAGE - FORTRAN
!
!REVISION 001 - C CHARETTE  FEV 88
!               MODIFICATIONS POUR ANALYSE GLOBALE
!
!REVISION 002 - C.CHARETTE DEC 88
!               APPEL A NRDCOV ET A DOPASS
!
!REVISION 003 - M. VALIN  C. THIBEAULT  MAR 90
!               AJOUTER LE CODE MULTITASKING
!
!REVISION 004 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!REVISION 005 - C. CHARETTE AVR 92
!               CONVERSION A LA NEC
!REVISION 006 - B. BRASNETT JUNE 2006
!               ADD PARAMETER SUPCOL
!
!OBJECT   - CHECK OBSERVED MINUS FORECAST RESIDUALS FOR CONSISTENCY
!           WITH EACH OTHER AND WITH TRIAL FIELDS. FLAG REJECTED DATA
!           AND PUT COMPUTED RESIDUALS INFORMATION BACK INTO FILE.
      include "oalib.cdk90"
!
!USAGE    -
!
!ARGUMENTS
!           ISCOV  - COVARIANCE STATISTICS  (SEQUENTIAL)
!           AWRES  - RESIDUAL FILE          (READDA/WRITDA)
!           L      - LINE PRINTER           (OUTPUT)
!           LD     - LINE PRINTER           (DIAGNOSTIC OUTPUT)
!           SUPCOL - SUPPRESSES CO-LOCATED REPORTS
!           DATE   - DATE
!           CPU    - NOMBRE DE CPU UTILISER
!
!MODULES  -
            INTEGER EXDB, FNOM, EXFIN, FCLOS,STAT
            EXTERNAL EXDB,EXFIN,FNOM,CCARD,FCLOS
            EXTERNAL OPENDA,READDA,WRITDA,CLOSDA,CHECDA
            EXTERNAL DOPASS,HPALLOC,NRDCOV,HPCHECK
            EXTERNAL LOCKASGN,READLBL,TSKSTART,TSKWAIT,WRITLBL
!
      include "notes.cdk90"
!
!  TO PERFORM A HORIZONTAL ANALYSIS AT A GIVEN POINT THE NSTNEAR CLOSEST
!  REPORTS TO THE POINT WILL INITIALLY BE SELECTED. OF THESE THE NSTUSED
!  REPORTS THOUGHT TO BE MOST HIGHLY CORRELATED WITH THE UNKNOWN VALUE
!  WILL ACTUALLY BE USED TO OBTAIN THE ESTIMATE.
!
!  NUMACC IS THE ARRAY FOR ACCEPTED ITEM
!  NUMREJ IS THE ARRAY FOR REJECTED ITEM
!  SSQACC IS THE ARRAY FOR   R M S  ACCEPTED  ITEM
!*
!-----------------------------------------------------------------------
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
!
      include "outfils.cdk90"
      include "locks.cdk90"
!
      INTEGER IAP(*),ICF(*),ICP(*),ICOORD(*)
      INTEGER INMAJR(*),IRESID(*),IACHK(*)
      INTEGER ICOVS(*),IDATA(*),IBFLGS(*),IOBSER(*)
      INTEGER ISCALE(*),IEMOD(*),IPASS1(*)
      POINTER (IPIAP,IAP)
      POINTER (IPICF,ICF)
      POINTER (IPICP,ICP)
      POINTER (IPICOO,ICOORD)
      POINTER (IPINMAJ,INMAJR)
      POINTER (IPIRESI,IRESID)
      POINTER (IPIACHK,IACHK)
      POINTER (IPICOVS,ICOVS)
      POINTER (IPIDATA,IDATA)
      POINTER (IPIBFLG,IBFLGS)
      POINTER (IPIOBSE,IOBSER)
      POINTER (IPISCAL,ISCALE)
      POINTER (IPIPASS,IPASS1)
      POINTER (IPIEMOD,IEMOD)
      INTEGER IERR
      INTEGER I,IER,IPASS,NCONH
      INTEGER ISTAMP2,ISTAT,IT,ITEM,IUCOV,JUNK,LEV,NLRES2
      INTEGER IHEM,IURESD,NLBAND,NPOSIT,NSYMTX
      INTEGER NCP,NCPU,NW1,NW2,NW3,NW4
      INTEGER NUMREJ(ITEMS,MAXLEV,0:MAXCPU)
      INTEGER NUMACC(ITEMS,MAXLEV,0:MAXCPU)
      INTEGER NUMREAC(ITEMS,MAXLEV,0:MAXCPU)
      INTEGER IWORD2,IWORD3,TSKAR(3,8)
      REAL    DUMMY
      REAL    RMS(ITEMS,MAXLEV),BIAS(ITEMS,MAXLEV)
      REAL    ARMS(ITEMS,MAXLEV),ABIAS(ITEMS,MAXLEV)
      REAL    SSQACC(ITEMS,MAXLEV,0:MAXCPU),SUMACC(ITEMS,MAXLEV,0:MAXCPU)
      REAL    ASSQACC(ITEMS,MAXLEV,0:MAXCPU),ASUMACC(ITEMS,MAXLEV,0:MAXCPU)
      CHARACTER *8 CSTATUS
      LOGICAL QVCORR,QSUPCOL
!
      COMMON  /IPRNT/ IPRNT
      LOGICAL IPRNT
      LOGICAL QPRNT
!
            CHARACTER *9 LISTE(8)
            CHARACTER *128 DEF1(8), DEF2(8)
            DATA LISTE/ 'ISCOV.' , 'AWRES.'  , 'L.'     , 'LD.' ,                       &
                        'SUPCOL' ,  'DATE'   , 'CPU.'   , 'VCORR' /
            DATA DEF1 / 'tape2'  , 'tape68'  , '$OUT'   , 'tape66' ,                    &
                          'NON'  ,  'OPRUN'  , '4'       , 'NON'   /
            DATA DEF2 / 'tape2'  , 'tape68'  , '$OUT'   , 'tape66' ,                    &
                          'NON'  ,  'OPRUN'  , '4'       , 'NON'   /
!
      DATA IURESD /68/                  ! COVARIANCE FILE (SEQ)
      DATA IUCOV  /2 /                  ! MIXED INTERFACE FILE  (DA)
!                                       ! OBSERVATIONS/RESIDUALS/COORDINATES
!
      IPRNT   = .FALSE.
      CSTATUS = 'OK'
      IULIST  = 6                   ! LIST FILE (SEQ)
      IULISTD = 66                  ! DIAGNOSTIC LISTING FILE (SEQ)
!
!_____GATHER PARAMETERS AND OPEN FILES
!
      NPOSIT = -1                       ! POSITIONAL PARAMS NOT ALLOWED
      CALL CCARD(LISTE,DEF1,DEF2,8,NPOSIT)
!
!      IER = FNOM(IUCOV,DEF2(1),'SEQ',0)
      OPEN(UNIT=IUCOV,FILE=DEF2(1),ACCESS='SEQUENTIAL',                                 &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(IULIST,DEF2(3),'SEQ',0)
      IER = FNOM(IULISTD,DEF2(4),'SEQ',0)
      IER = FNOM(IURESD,DEF2(2),'RND',0)
!
      READ(DEF2(7),'(I2)') NCPU
!
      JUNK=EXDB('sfc.oachk',VERSION,DEF2(6))
      READ(DEF2(6),*,IOSTAT=STAT) JUNK
      QVCORR = .FALSE.
      IF (DEF2(8) .NE. 'NON') QVCORR = .TRUE.
      QSUPCOL = .FALSE.
      IF (DEF2(5) .NE. 'NON') QSUPCOL = .TRUE.
!
!_____READ OALABEL
!
      CALL OPENDA(IURESD)
      CALL READLBL(IURESD)
!
      IF (NREPTOT.EQ.0) THEN
        CSTATUS = 'ANORMAL'
        WRITE(IULIST,620)
        GO TO 160
      ENDIF
!
!_____READ COVARIANCES
!
      REWIND IUCOV
      READ(IUCOV)NLRES2,NLBAND,ISTAMP2,NCONH
!
      QPRNT  = .FALSE.
      NSYMTX = NLRES*(NLRES + 1)/2
      CALL HPALLOC(IPICF,NLRES*NLBAND*ITEMS,IERR,1)
      CALL HPALLOC(IPIAP,NSYMTX*NLBAND*ITEMS4,IERR,1)
      CALL HPALLOC(IPICP,NLRES*NLRES*NLBAND*ITEMS2,IERR,1)
!*            CALL HPCHECK(IERR)
!
!_____READ COVARIANCES TABLES
!
      CALL NRDCOV(DUMMY,DUMMY,.FALSE.,ICF,       .TRUE.,                                &
                  DUMMY,      .FALSE.,IAP,       .TRUE.,                                &
                  ICP,        .TRUE.,DUMMY,      .FALSE.,                               &
                  DUMMY,      .FALSE.,LVRES,                                            &
                  NLRES,NLBAND,1,QPRNT,IUCOV,ISTAT)
!
!
!_____INITIALIZE COUNTERS
!
      DO 30 LEV = 1 , NLRES
        DO 20  I= 1, ITEMS
          RMS(I,LEV) = 0.0
          BIAS(I,LEV) = 0.0
          DO 10 NCP=0,MAXCPU
            NUMACC(I,LEV,NCP)  = 0
            NUMREJ(I,LEV,NCP)  = 0
            NUMREAC(I,LEV,NCP) = 0
            SSQACC(I,LEV,NCP)  = 0.0
            SUMACC(I,LEV,NCP)  = 0.0
            ASSQACC(I,LEV,NCP)  = 0.0
            ASUMACC(I,LEV,NCP)  = 0.0
   10     CONTINUE
   20   CONTINUE
   30 CONTINUE
!
!_____READ COORDINATE TABLES, RESIDUALS
!
      CALL HPALLOC(IPICOO,NSCOO*512,IERR,1)
      CALL HPALLOC(IPINMAJ,NSMAJ*512,IERR,1)
      CALL HPALLOC(IPIRESI,NSRES*512,IERR,1)
      CALL HPALLOC(IPIACHK,NSCHK*512,IERR,1)
!*            CALL HPCHECK(IERR)
 
      CALL READDA(IURESD,ICOORD,NSCOO,ISCOO)
      CALL CHECDA(IURESD)                    ! STATION COORDINATES
!
      CALL READDA(IURESD,INMAJR,NSMAJ,ISMAJ)
      CALL CHECDA(IURESD)                    ! MAJOR NODES
!
      CALL READDA(IURESD,IRESID,NSRES,ISRES)
      CALL CHECDA(IURESD)                    ! RESIDUALS
!
      CALL READDA(IURESD,IACHK,NSCHK,ISCHK)
      CALL CHECDA(IURESD)                    ! ANALYSED CHECK VALUES
!
!
!
!_____TWO SCANS ARE MADE.  THE FIRST FLAGS DOUBTFUL STATIONS.
!     THE SECOND CHECKS THE FLAGGED STNS AGAIN, USING ONLY UNFLAGGED
!     NEIGHBORING STNS TO INTERPOLATE.
!
      NW1 = MAXNEIG*NLRES*3
      NW2 = MAXNEIG*NLRES*ITEMS
      NW3 = MAXNEIG*NLRES*2
      NW4 = MAXIDTP*(ITEMS-1)*NLRES
      CALL HPALLOC(IPICOVS,NW1*NCPU,IERR,1)
      CALL HPALLOC(IPIDATA,NW2*NCPU,IERR,1)
      CALL HPALLOC(IPIBFLG,NW3*NCPU,IERR,1)
      CALL HPALLOC(IPIOBSE,NW2*NCPU,IERR,1)
      CALL HPALLOC(IPISCAL,NW2*NCPU,IERR,1)
      CALL HPALLOC(IPIPASS,NREPTOT,IERR,1)
      CALL HPALLOC(IPIEMOD,NSEMOD*NWSECT,IERR,1)
!*            CALL HPCHECK(IERR)
!
      CALL READDA(IURESD,IEMOD,NSEMOD,ISEMOD)
      CALL CHECDA(IURESD)                  ! FACTEUR D AMPLIFICATION
!
      TSKAR(1,1) = 3
      TSKAR(1,2) = 3
      TSKAR(1,3) = 3
      TSKAR(1,4) = 3
      TSKAR(3,1) = 1
      TSKAR(3,2) = 2
      TSKAR(3,3) = 3
      TSKAR(3,4) = 4
!      CALL LOCKASGN(LOCK1)
!      CALL LOCKASGN(LOCK2)
!#if defined(sxmulti)
!      CALL PLASGN(LOCK1)
!      CALL PLASGN(LOCK2)
!#endif
!
      WRITE(IULIST,600)
      DO 150 IPASS = 1 , 2                ! TWO PASSES OVER DATA
        DO 60 IHEM  = 2 , 3               ! NORTH AND SOUTH HEMISPHERE
          IJMAJ0 = 0
          DO 40 NCP=2,NCPU
!*            CALL HPCHECK(IERR)
            PRINT *,' OACHK-IPASS-IHEM-NCP-IERR ',IPASS,IHEM,NCP,IERR
          iword3 = ncp
!            CALL TSKSTART(TSKAR(1,NCP),DOPASS,ICOORD,
!#if defined(sxmulti)
!            CALL ptfork(iword2,iword3,DOPASS,ICOORD,                                    &
!                          INMAJR,IRESID,IACHK,                                          &
!                          LVRES,NLRES,CITRES,LIMLVHU,NREPTOT,                           &
!                          NLBAND, ICF, ICP, IAP,                                        &
!                          SSQACC(1,1,NCP),SUMACC(1,1,NCP),                              &
!                          NUMREJ(1,1,NCP),NUMACC(1,1,NCP),                              &
!                          NUMREAC(1,1,NCP),IPASS,IHEM,                                  &
!                          ICOVS(1+(NCP-1)*NW1),                                         &
!                          IDATA(1+(NCP-1)*NW2),                                         &
!                          IBFLGS(1+(NCP-1)*NW3),                                        &
!                          IOBSER(1+(NCP-1)*NW2),                                        &
!                          ISCALE(1+(NCP-1)*NW2),                                        &
!                          DGRW,IPASS1,IEMOD,QVCORR,CGRTMIN,QSUPCOL)
!#endif
          tskar(2,ncp) = iword2
   40     CONTINUE
!
          CALL DOPASS(ICOORD,INMAJR,IRESID,                                             &
                      IACHK,LVRES,NLRES,CITRES,LIMLVHU,                                 &
                      NREPTOT,NLBAND, ICF, ICP, IAP,                                    &
                      SSQACC(1,1,1),ASSQACC(1,1,1),SUMACC(1,1,1),ASUMACC(1,1,1),        &
                      NUMREJ(1,1,1),NUMACC(1,1,1),NUMREAC(1,1,1),                       &
                      IPASS,IHEM,ICOVS,IDATA,IBFLGS,                                    &
                      IOBSER,ISCALE,DGRW,                                               &
                      IPASS1,IEMOD,QVCORR,CGRTMIN,QSUPCOL)
!
!*            CALL HPCHECK(IERR)
!
!#if defined(sxmulti)
!          DO 50 NCP=2,NCPU
!!            CALL TSKWAIT(TSKAR(1,NCP))
!            CALL PTJOIN(TSKAR(2,NCP))
!   50     CONTINUE
!#endif
   60   CONTINUE
!
!_______SUM ALL COUNTERS
!
        DO 80  LEV=1,NLRES
        DO 80 ITEM=1,ITEMS
          NUMACC(ITEM,LEV,0)  = NUMACC(ITEM,LEV,1)
          NUMREJ(ITEM,LEV,0)  = NUMREJ(ITEM,LEV,1)
          NUMREAC(ITEM,LEV,0) = NUMREAC(ITEM,LEV,1)
          SSQACC(ITEM,LEV,0)  = SSQACC(ITEM,LEV,1)
          ASSQACC(ITEM,LEV,0) = ASSQACC(ITEM,LEV,1)
          SUMACC(ITEM,LEV,0)  = SUMACC(ITEM,LEV,1)
          ASUMACC(ITEM,LEV,0) = ASUMACC(ITEM,LEV,1)
   80   CONTINUE
!
        DO 100 NCP =2,NCPU
        DO 100 LEV =1,NLRES
        DO 100 ITEM=1,ITEMS
          NUMACC(ITEM,LEV,0)  = NUMACC(ITEM,LEV,0)+NUMACC(ITEM,LEV,NCP)
          NUMREJ(ITEM,LEV,0)  = NUMREJ(ITEM,LEV,0)+NUMREJ(ITEM,LEV,NCP)
          NUMREAC(ITEM,LEV,0) = NUMREAC(ITEM,LEV,0)+                                    &
                                NUMREAC(ITEM,LEV,NCP)
          SSQACC(ITEM,LEV,0)  = SSQACC(ITEM,LEV,0)+SSQACC(ITEM,LEV,NCP)
          ASSQACC(ITEM,LEV,0) = ASSQACC(ITEM,LEV,0)+ASSQACC(ITEM,LEV,NCP)
          SUMACC(ITEM,LEV,0)  = SUMACC(ITEM,LEV,0)+SUMACC(ITEM,LEV,NCP)
          ASUMACC(ITEM,LEV,0) = ASUMACC(ITEM,LEV,0)+ASUMACC(ITEM,LEV,NCP)
  100   CONTINUE
!
!*            CALL HPCHECK(IERR)
!_______PRINT STATISTICS AT ALL LEVELS
!
!
!_______PRINT HEADING ON L.P.
!
        WRITE(6,606) IPASS
        WRITE(IULIST,602)
!
        DO 130 LEV=1,NLRES
          DO 120  ITEM = 2,ITEMS
            IF(SSQACC(ITEM,LEV,0) .EQ. 0.0)  GO TO 120
            RMS(ITEM,LEV) = SQRT(SSQACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0))
            BIAS(ITEM,LEV) = SUMACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0)
  120     CONTINUE
!
 
          WRITE(IULIST,604) LVRES(LEV),(NUMREJ(IT,LEV,0),IT=2,ITEMS),                   &
                            (NUMACC(IT,LEV,0),IT=2,ITEMS),                              &
                            (NUMREAC(IT,LEV,0),IT=2,ITEMS),                             &
                            (RMS(IT,LEV),IT=2,ITEMS),                                   &
                            (BIAS(IT,LEV),IT=3,ITEMS)
  130   CONTINUE
        if (ipass .eq. 1) then
          WRITE(IULIST,612)
          DO 180 LEV=1,NLRES
            DO 170  ITEM = 2,ITEMS
              IF(NUMACC(ITEM,LEV,0) .NE. 0) THEN
                RMS(ITEM,LEV) = SQRT(ASSQACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0))
                BIAS(ITEM,LEV) = ASUMACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0)
              ENDIF
  170       CONTINUE
!
 
            WRITE(IULIST,604) LVRES(LEV),(NUMREJ(IT,LEV,0),IT=2,ITEMS),                 &
                              (NUMACC(IT,LEV,0),IT=2,ITEMS),                            &
                              (NUMREAC(IT,LEV,0),IT=2,ITEMS),                           &
                              (RMS(IT,LEV),IT=2,ITEMS),                                 &
                              (BIAS(IT,LEV),IT=3,ITEMS)
  180     CONTINUE
        endif
!
  150 CONTINUE
!
      WRITE(IULIST,630)
      CALL WRITDA(IURESD,IRESID,NSRES,ISRES)
      CALL CHECDA(IURESD)               ! WRITE RESIDUALS BACK
 
      CALL WRITDA(IURESD,IACHK,NSCHK,ISCHK)
      CALL CHECDA(IURESD)               ! WRITE ANALYSED CHECK VALUES
 
      CALL WRITLBL(IURESD)              ! WRITE LABEL BACK
! 
      CALL CLOSDA(IURESD)
!
  160 JUNK = EXFIN('OACHK',CSTATUS,'OACHK')
!
      IER = FCLOS(IURESD)
      IER = FCLOS(IULIST)
      IER = FCLOS(IULISTD)
      CLOSE(IUCOV)
 
  600 FORMAT(/'STATISTICS FOR INNOVATIONS REJECTED AND ACCEPTED, ',                     &
              'BY LEVEL')
  602 format(' LEVEL      NUMBER REJECTED          NUMBER ACCEPTED',                    &
       '        NUMBER RE-ACCEPTED            O-B RMS ACCEPTED   ',                     &
             '       O-B BIAS ACCEPTED',/,                                              &
       '          V    PN     T     D      V    PN     T     D     ',                   &
       ' V    PN     T     D        V       PN       T      D',                         &
       '      PN      T       D')
  612 format(/' LEVEL      NUMBER REJECTED          NUMBER ACCEPTED',                   &
       '        NUMBER RE-ACCEPTED            O-A RMS WITHHELD   ',                     &
             '       O-A BIAS WITHHELD',/,                                              &
       '          V    PN     T     D      V    PN     T     D     ',                   &
       ' V    PN     T     D        V       PN       T      D',                         &
       '      PN      T       D')
  604 FORMAT(I4, 1X, 4I6,1X,4I6,1X, 4I6,2X, 3F8.2, F8.3,2X,2F7.2,F8.3)
  606 FORMAT(//51X,'****** P A S S E  ',I1,' ******'/)
  620 FORMAT (/////' NO REPORTS     NO REJECTS')
  630 FORMAT (//)
!
      STOP
      END
