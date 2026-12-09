!
!**PROGRAM OAHOR - OBJECTIVE ANALYSIS, HORIZONTAL O.I.
!
      PROGRAM OAHOR
!
      include "impnone.cdk90"
!
      include "histo.cdk90"
!
!REVISION 001 - C.CHARETTE, H.MITCHELL, B.BRASNETT OCT 87
!               INTRODUCTION DE NSTNSCH. POSSIBILITE DE COMPTER
!               LES OBSERVATIONS D'UN TYPE DONNE EN SPECIFIANT
!               DEF,COUNT, ET *C OAHOR,DOHOR,NSTNSCH
!
!REVISION 002 - C CHARETTE FEV 88
!               MODIFICATIONS POUR ANALYSE GLOBALE
!REVISION 003 - C.CHARETTE DEC 88
!               APPEL A NRDCOV ET A DOHOR
!
!REVISION 004 - M. VALIN  C. THIBEAULT  MAR 90
!               AJOUTER LE CODE MULTITASKING
!
!REVISION 005 - C. THIBEAULT  MAI 91
!               CONVERTION AUX FICHIERS STANDARDS 1989
!
!REVISION 006 - J. HALLE  MAI 92
!               CONVERSION AU NEC.
!
!REVISION 007 - C. CHARETTE M. VALIN FEV 93
!               MULTITASKING SUR LA SX. REMPLACER LE FORMAT
!               DES FICHIERS DE TRAVAIL DE SEQ FTN A TYPE WA
!
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!USAGE    -
!
!ARGUMENTS
!         - ISCOV  - COVARIANCE STATISTICS  (SEQUENTIAL)
!         - IWRES  - RESIDUAL FILE          (READDA/WRITDA)
!         - L      - LINE PRINTER           (OUTPUT)
!         - LD     - LINE PRINTER           (DIAGNOSTIC OUTPUT)
!         - DATE   - DATE
!         - OFRESI - RESIDUAL FILE          (FORTRAN SEQ)
!         - REGION - REGION ANALYSEE
!         - IDTYP  - TYPE D'OBSERVATION
!         - OFERAN - ERREURS D'ANALYSE      (FORTRAN SEQ)
!         - CPU    - NOMBRE DE CPU UTILISER
!         - IMFAC  - BACKGROUND ERROR FACTOR(STD RND)
!         - SCHRAD - USER SPECIFIED SEARCH RADIUS
!         - IMTOPO - TOPOGRAPHY FIELD (METRES)(STD RND)
!
!MODULES  -
            INTEGER  EXDB,EXFIN,FNOM,FRETOUR,FCLOS,STAT
            INTEGER  FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM
            EXTERNAL ABORT,AFIX,CCARD,CHECDA,CLOSDA,DOHOR
            EXTERNAL ECRRES,EXDB,EXFIN,FNOM,FCLOS,FRETOUR
            EXTERNAL FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM
            EXTERNAL INIT0,INTEMOD,INTHOR1
            EXTERNAL NRDCOV,OPENDA,READDA,READLBL,INTOPO
            EXTERNAL HPALLOC,HPDEALLC,HPCHECK
            EXTERNAL SENDMSG,WAOPEN,WACLOS
            EXTERNAL TSKSTART,TSKWAIT
!
      include "notes.cdk90"
!*
!---------------------------------------------------------------------
!
!  TO PERFORM A HORIZONTAL ANALYSIS AT A GIVEN POINT THE NSTNEAR CLOSEST
!  REPORTS TO THE POINT WILL INITIALLY BE SELECTED. OF THESE THE NSTUSED
!  REPORTS THOUGHT TO BE MOST HIGHLY CORRELATED WITH THE UNKNOWN VALUE
!  WILL ACTUALLY BE USED TO OBTAIN THE ESTIMATE.
!
 
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
!
      include "locks.cdk90"
      include "outfils.cdk90"
      include "dxdyrsq.cdk90"
      include "oabuff.cdk90"
      INTEGER DATYP,DLTF,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC,DIM
      INTEGER IEMOD(*),MINPOS(*),IWRK(*)
      INTEGER IALL(*),ILV(*),IAP(*),ICF(*),ICOORD(*),ICP(*)
      INTEGER INMAJR(*),INMINR(*),IRESID(*),TOPO(*)
      INTEGER IBFLGS(*),ICOVS(*),IDATA(*),IOBSER(*),ISCALE(*),IVCOVS(*)
      POINTER(IPIALL,IALL)
      POINTER(IPILV,ILV)
      POINTER(IPIAP,IAP)
      POINTER(IPICF,ICF)
      POINTER(IPICOO,ICOORD)
      POINTER(IPIRES,IRESID)
      POINTER(IPICP,ICP)
      POINTER(IPMINPO,MINPOS)
      POINTER(IPINMAJ,INMAJR)
      POINTER(IPINMIN,INMINR)
      POINTER(IPIEMOD,IEMOD)
      POINTER(IPIWRK,IWRK)
      POINTER(IPIBFLG,IBFLGS)
      POINTER(IPICOVS,ICOVS)
      POINTER(IPIDATA,IDATA)
      POINTER(IPIOBSE,IOBSER)
      POINTER(IPISCAL,ISCALE)
      POINTER(IPIVCOV,IVCOVS)
      POINTER(IPITOPO,TOPO)
      INTEGER DATE,DEET,IDX,IG1,IG2,IG3,IG4,IHEM
      INTEGER IP1,IP2,IP3,IREC,IUESQF,IURESD,J,LENGTH
      INTEGER IERR,N,NI,NJ,NK,NPAS
      INTEGER ISTAMP2,ISTAT,ITEM,IURESF,IUCOV,JUNK,NLANL2
      INTEGER NCP,NCPU,NMIN,NPACK,NW1,NW2,NW3,NW4,IUTOPO,IREC_MF,IREC_ME
      INTEGER NLBAND,NPOSIT,NSYMTX,IER,IUFAC,IRAD,NRECTOPO
      INTEGER IWORD2,IWORD3,TSKAR(3,8)
      INTEGER IUNITM,IUNESQ
      COMMON  /ITMSCR/ IUNITM(ITEMS), IUNESQ(ITEMS)
      REAL    DUMMY,SCHRAD
      COMMON  /IPRNT/ IPRNT
      LOGICAL IPRNT
      LOGICAL QPRNT
      CHARACTER *8 CSTATUS
      CHARACTER *12 CETIK
      CHARACTER *1 CGRTP,CTYPV
      CHARACTER *4 CNOMV,NMEMOD(2)
!
            CHARACTER *8   LISTE(13)
            CHARACTER *128 DEF1(13), DEF2(13)
            DATA LISTE/ 'ISCOV.' , 'IWRES.'  , 'L.'      , 'LD.'   ,                    &
                        'DATE'   , 'OFRESI.' , 'REGION'  , 'IDTYP' ,                    &
                        'AFERAN.', 'CPU'    ,  'IMFAC.'  , 'SCHRAD',                    &
                        'IMTOPO.' /
            DATA DEF1 / 'tape2'  , 'tape68'  , '$OUT'    , '$OUT'  ,                    &
                        'OPRUN'  , 'tape69'  , 'HNORD'   , '1'     ,                    &
                        'xyxyxy' , '4'       , 'tape71'  , '800'   ,                    &
                        'tape72' /
            DATA DEF2 / 'tape2'  , 'tape68'  , '$OUT'    , '$OUT'  ,                    &
                        'OPRUN'  , 'tape69'  , 'HNORD'   , '1'     ,                    &
                        'xyxyxy' , '4'       , 'tape71'  , '800'   ,                    &
                        'tape72' /
!
      DATA IURESD /68/                  ! COVARIANCE FILE (SEQ)
      DATA IUCOV  /2 /                  ! MIXED INTERFACE FILE  (DA)
      DATA IURESF /69 /                 ! RESIDUAL FLDS
      DATA IUESQF,IUFAC,IUTOPO /70, 71, 72/
      DATA NMEMOD /'FD' , 'FH'/
      DATA NPACK  / -32 /
!
      CSTATUS = 'O.K.'
      IPRNT   = .FALSE.
      IULIST  = 6                    ! LIST FILE (SEQ)
      IULISTD = 66                  ! DIAGNOSTIC LISTING FILE (SEQ)
      IUNITM(1)= 51
      IUNITM(2)= 52
      IUNITM(3)= 53
      IUNITM(4)= 54
      IUNITM(5)= 55
      IUNESQ(1)= 61
      IUNESQ(2)= 62
      IUNESQ(3)= 63
      IUNESQ(4)= 64
      IUNESQ(5)= 65
      IFPTR = 1
      IWPTR = 0
!
!_____GATHER PARAMETERS AND OPEN FILES
!
      NPOSIT = -1
      CALL CCARD (LISTE,DEF1,DEF2,13,NPOSIT)
      READ(DEF2(8),'(I8)')IDX
      READ(DEF2(10),'(I2)') NCPU
      READ(DEF2(12),'(I8)') IRAD
      SCHRAD = FLOAT(IRAD)
!
      OPEN(UNIT=IUCOV,FILE=DEF2(1),ACCESS='SEQUENTIAL',                                 &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(IULIST   ,DEF2(3)  ,'SEQ'    ,0)
      IER = FNOM(IULISTD  ,DEF2(4)  ,'SEQ'    ,0)
      IER = FNOM(IURESD   ,DEF2(2)  ,'RND+R/O',0)
      OPEN(UNIT=IURESF,FILE=DEF2(6),ACCESS='SEQUENTIAL',                                &
           STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)
      OPEN(UNIT=IUESQF,FILE=DEF2(9),ACCESS='SEQUENTIAL',                                &
           STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(IUFAC   ,DEF2(11)  ,'RND'    ,0)
      IER = FNOM(IUTOPO  ,DEF2(13)  ,'RND'    ,0)
      IER = FNOM(IUNITM(1),'xxxx001','RND',0)
      IER = FNOM(IUNITM(2),'xxxx002','RND',0)
      IER = FNOM(IUNITM(3),'xxxx003','RND',0)
      IER = FNOM(IUNITM(4),'xxxx004','RND',0)
      IER = FNOM(IUNITM(5),'xxxx005','RND',0)
      IER = FNOM(IUNESQ(1),'xxxx011','RND',0)
      IER = FNOM(IUNESQ(2),'xxxx012','RND',0)
      IER = FNOM(IUNESQ(3),'xxxx013','RND',0)
      IER = FNOM(IUNESQ(4),'xxxx014','RND',0)
      IER = FNOM(IUNESQ(5),'xxxx015','RND',0)
!
      JUNK=EXDB('sfc.oahor',VERSION,DEF2(5))
      READ(DEF2(5),*,IOSTAT=STAT) JUNK
!
!_____OPEN FAC AND TOPOGRAPHICAL FILES
!
      IER = FSTOUV(IUFAC,'RND')
      IER = FSTOUV(IUTOPO,'RND')
      NRECTOPO = IER
!
!_____READ OALABEL
!
      CALL OPENDA(IURESD)
      CALL READLBL(IURESD)
!
      CALL HPALLOC(IPILV,N1MIN*N2MIN,IERR,1)
      CALL HPALLOC(IPMINPO,N1MIN*N2MIN,IERR,1)
!
!-----OUVRIR LES FICHIERS DE TRAVAIL
!
      DO 10 ITEM = 1,ITEMS
        CALL WAOPEN(IUNITM(ITEM))
        CALL WAOPEN(IUNESQ(ITEM))
   10 CONTINUE
!
!_____READ COVARIANCES
!
      REWIND IUCOV
      READ(IUCOV)NLANL2,NLBAND,ISTAMP2
      WRITE(6,*)' OAHOR-NLANL2-NLBAND-ISTAMP2 ',NLANL2,NLBAND,ISTAMP2
!
      QPRNT  = .FALSE.
      NSYMTX = NLRES*(NLRES + 1)/2
      CALL HPALLOC(IPICF,NLRES*NLBAND*ITEMS,IERR,1)
      CALL HPALLOC(IPIAP,NSYMTX*NLBAND*ITEMS4,IERR,1)
      CALL HPALLOC(IPICP,NLRES*NLRES*NLBAND*ITEMS2,IERR,1)
!
!          CALL HPCHECK(IERR)
!          PRINT*,' IERR AFTER IPICP ',IERR
!
!_____READ COVARIANCE TABLES
!
      CALL NRDCOV(DUMMY,DUMMY,.FALSE. ,ICF      ,  .TRUE.,                              &
                  DUMMY,      .FALSE. ,IAP      ,  .TRUE.,                              &
                  ICP  ,      .TRUE.  ,DUMMY    ,  .FALSE.,                             &
                  DUMMY,      .FALSE. ,LVRES    ,  NLRES,                               &
                  NLBAND,1,QPRNT,IUCOV,ISTAT)
!
!_____READ COORDINATE TABLES, RESIDUALS
!
      IF(NREPTOT .NE. 0) THEN
        CALL HPALLOC(IPICOO,NSCOO*512,IERR,1)
        CALL HPALLOC(IPIRES,NSRES*512,IERR,1)
      ENDIF
!
      CALL HPALLOC(IPINMAJ,NSMAJ*512,IERR,1)
      CALL HPALLOC(IPINMIN,NSMIN*512,IERR,1)
!          CALL HPCHECK(IERR)
!          PRINT*,' IERR AFTER IPINMIN ',IERR
!
      CALL READDA(IURESD,INMAJR,NSMAJ,ISMAJ)
      CALL CHECDA(IURESD)                    ! MAJOR NODES
!
      CALL READDA(IURESD,INMINR,NSMIN,ISMIN)
      CALL CHECDA(IURESD)                    ! MINOR NODES
!
!
      IF (NREPTOT .NE. 0) THEN
        ICOORD(1) = 99999
      ENDIF
      LENGTH = N1MIN * N2MIN
      CALL HPALLOC(IPIEMOD,LENGTH*2,IERR,1)
      CALL HPALLOC(IPITOPO,LENGTH,IERR,1)
      IREC_ME = FSTINF(IUTOPO,NI,NJ,NK,-1,' ',-1,-1,-1,' ','ME')
      IREC_MF = FSTINF(IUTOPO,NI,NJ,NK,-1,' ',-1,-1,-1,' ','MF')
      IF (irec_me .lt. 0 .and. irec_mf .lt. 0) THEN
        WRITE(6,670)
 670    FORMAT(' FIELD MF ABSENT FROM IMTOPO FILE')
        CALL AFIX(TOPO,-1000.0,LENGTH)
      ELSE
        if (irec_mf .lt. 0) irec_mf = irec_me
        IER = FSTPRM(IREC_MF,DATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1,                   &
                     IP2,IP3,CTYPV,CNOMV,CETIK,CGRTP,IG1,IG2,IG3,IG4,                   &
                     SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        DIM = NI*NJ
        CALL HPALLOC(IPIWRK,DIM,IERR,1)
!        now that ME comes from model, date of validity is computed from
!        date of origin, deet and npas
!        IREC = FSTLIR(IWRK,IUTOPO,NI,NJ,NK,-1,CETIK,IP1,
        IREC = FSTLIR(IWRK,IUTOPO,NI,NJ,NK,DATE,CETIK,IP1,                              &
                      IP2,IP3,CTYPV,CNOMV)
        CALL INTOPO(TOPO,LENGTH,IWRK,NI,NJ,INMAJR,NMAJ,INMINR,CGRTP,                    &
                    IG1,IG2,IG3,IG4,IUTOPO,N1MIN,N2MIN,DIM,ISTAT)
        CALL HPDEALLC(IPIWRK,IERR,1)
      ENDIF
!
!_____INITIALISER LES FACTEURS A 1
!
      CALL AFIX(IEMOD,1.0,LENGTH*2)
      PRINT*,"AFIX: THE VALUE OF IEMOD =", IEMOD(1:1)
!
!_____BOUCLE SUR LE NOMBRE DE FACTEURS (2)
!
      DO 20 N=1,2
        IREC = FSTINF(IUFAC,NI,NJ,NK,-1,' ',-1,-1,-1,' ',NMEMOD(N))
        IF (IREC .LT. 0) THEN     ! FACTEUR ABSENT
          WRITE(6,630) NMEMOD(N)
          WRITE(6,640) NMEMOD(N)
          GO TO 20
        ENDIF
!
        IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1,IP2,                  &
                     IP3,CTYPV,CNOMV,CETIK,CGRTP,IG1,IG2,IG3,IG4,                       &
                     SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IF (CGRTMIN.NE.CGRTP .OR. IG1MIN.NE.IG1 .OR. IG2MIN.NE.IG2 .OR.                 &
            IG3MIN.NE.IG3.OR.IG4MIN.NE.IG4) THEN ! GRILLE NON COMPATIBLE
          WRITE(6,650) NMEMOD(N)
          WRITE(6,640) NMEMOD(N)
          GO TO 20
        ELSE     ! COMPATIBLE
          WRITE(6,660) NMEMOD(N)
          DIM = NI*NJ
          CALL HPALLOC(IPIWRK,DIM,IERR,1)
!          CALL HPCHECK(IERR)
!          PRINT*,' IERR AFTER IPIWRK ',IERR
          IREC = FSTLIR(IWRK,IUFAC,NI,NJ,NK,-1,CETIK,IP1,                               &
                      IP2,IP3,CTYPV,CNOMV)
          J = 1 + (N-1) * LENGTH
          IF (NREPTOT .GT. 0) THEN
            CALL INTEMOD(IEMOD(J),LENGTH,IWRK,NI,NJ,INMAJR,                             &
                         NMAJ,INMINR,ICOORD,CGRTP,IG1,IG2,                              &
                         IG3,IG4,IUFAC,N1MIN,N2MIN,ISTAT)
          ENDIF
          CALL HPDEALLC(IPIWRK,IERR,1)
          IF (ISTAT .EQ. 0) THEN
             CSTATUS = 'ABORT'
             GO TO 20
          ENDIF
        ENDIF
   20 CONTINUE
!
   30 NMIN = 0
      IF (NREPTOT .EQ. 0) THEN
        CSTATUS = 'ANORMAL'
        CALL HPALLOC(IPIALL,NLANL*N1MIN*N2MIN,IERR,1)
!          CALL HPCHECK(IERR)
!          PRINT*,' IERR AFTER IPIALL ',IERR
        CALL INIT0(ILV,INMAJR,INMINR,IAP,                                               &
                   ICP,MINPOS,IURESF,N1MIN,                                             &
                   N2MIN,CGRTMIN,IG1MIN,IG2MIN,IG3MIN,IG4MIN,IHEM,                      &
                   CITANL,LVANL,NLANL,ISTAMP,LIMLVHU,NLRES,NLBAND,NMIN,                 &
                   IEMOD)
!
        IALL(1:NLANL*N1MIN*N2MIN) = 0.
        CALL ECRRES(IALL,ILV,MINPOS,IUESQF,N1MIN,                                       &
                    N2MIN,CGRTMIN,IG1MIN,IG2MIN,IG3MIN,IG4MIN,LVANL,                    &
                    NLANL,CITANL,ISTAMP,'ESQANAL','E',IUNESQ,NPACK)
        WRITE(IULIST,620)
        GO TO 80
      ENDIF
!
      CALL READDA(IURESD,ICOORD,NSCOO,ISCOO)
      CALL CHECDA(IURESD)                    ! STATION COORDINATES
!      CALL READDA(IURESD,IRESID,NSVER,ISVER)
!      CALL READDA(IURESD,IRESID,NSCHK,ISCHK)
!
      CALL READDA(IURESD,IRESID,NSRES,ISRES)
      CALL CHECDA(IURESD)                    ! RESIDUALS
!
      NW1 = NLRES*NLRES*8
      NW2 = MAXNEIG*NLRES*3
      NW3 = MAXNEIG*NLRES*ITEMS
      NW4 = MAXNEIG*NLRES*2
      CALL HPALLOC(IPIVCOV,NW1*NCPU,IERR,1)
      CALL HPALLOC(IPICOVS,NW2*NCPU,IERR,1)
      CALL HPALLOC(IPIDATA,NW3*NCPU,IERR,1)
      CALL HPALLOC(IPIBFLG,NW4*NCPU,IERR,1)
      CALL HPALLOC(IPIOBSE,NW3*NCPU,IERR,1)
      CALL HPALLOC(IPISCAL,NW3*NCPU,IERR,1)
!          CALL HPCHECK(IERR)
!          PRINT*,' IERR AFTER IPISCAL ',IERR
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
!_____PERFORMS THE ANALYSIS AT ALL GRID-POINTS
!
      DO 60 IHEM  = 2 , 3               ! NORTH AND SOUTH HEMISPHERE
        IJMAJ0 = 0
        DO 40 NCP=2,NCPU
!          CALL HPCHECK(IERR)
!          PRINT *,' IHEM-NCP-IERR = ',IHEM,NCP,IERR
          IWORD3 = NCP
!          CALL TSKSTART(TSKAR(1,NCP),DOHOR,ICOORD,INMAJR,
!#if defined(sxmulti)
!          CALL PTFORK(IWORD2,IWORD3,DOHOR,ICOORD,INMAJR,                                &
!                        INMINR, IRESID,NLRES,LVRES,                                     &
!                        LVANL,NLANL,CITANL,LIMLVHU,NREPTOT,NLBAND,                      &
!                        ICF,ICP, IAP,IHEM,                                              &
!                        ICOVS(1+(NCP-1)*NW2),                                           &
!                        IVCOVS(1+(NCP-1)*NW1),                                          &
!                        IDATA(1+(NCP-1)*NW3),                                           &
!                        IBFLGS(1+(NCP-1)*NW4),                                          &
!                        IOBSER(1+(NCP-1)*NW3),                                          &
!                        ISCALE(1+(NCP-1)*NW3),MINPOS,                                   &
!                        NMIN,N1MIN,N2MIN,IDX,DGRW,IEMOD,SCHRAD,TOPO,                    &
!                        CGRTMIN)
!#endif
          TSKAR(2,NCP) = IWORD2
   40   CONTINUE
!
        CALL DOHOR(ICOORD,INMAJR,INMINR,                                                &
                   IRESID,NLRES,LVRES,LVANL,NLANL,CITANL,                               &
                   LIMLVHU,NREPTOT,NLBAND,                                              &
                   ICF,ICP, IAP,                                                        &
                   IHEM, ICOVS,IVCOVS,                                                  &
                   IDATA,IBFLGS,                                                        &
                   IOBSER,ISCALE,                                                       &
                   MINPOS,NMIN,N1MIN,N2MIN,IDX,DGRW,IEMOD,SCHRAD,TOPO,                  &
                   CGRTMIN)
!
!#if defined(sxmulti)
!        DO 50 NCP=2,NCPU
!!          CALL TSKWAIT(TSKAR(1,NCP))
!          CALL PTJOIN(TSKAR(2,NCP))
!   50   CONTINUE
!#endif
!
   60 CONTINUE
!
      CALL CLOSDA(IURESD)
      CALL HPDEALLC(IPICF,IERR,1)
      CALL HPDEALLC(IPICP,IERR,1)
      CALL HPDEALLC(IPIAP,IERR,1)
      CALL HPALLOC(IPIALL,NLANL*N1MIN*N2MIN,IERR,1)
!          CALL HPCHECK(IERR)
!          PRINT *,' IERR AFTER IPIALL ',IERR
!
      CALL ECRRES(IALL,ILV,MINPOS,IURESF,N1MIN,                                         &
                  N2MIN,CGRTMIN,IG1MIN,IG2MIN,IG3MIN,IG4MIN,LVANL,                      &
                  NLANL,CITANL,ISTAMP,'RESIANAL','R',IUNITM,NPACK)
!
      CALL ECRRES(IALL,ILV,MINPOS,IUESQF,N1MIN,                                         &
                  N2MIN,CGRTMIN,IG1MIN,IG2MIN,IG3MIN,IG4MIN,LVANL,                      &
                  NLANL,CITANL,ISTAMP,'ESQANAL','E',IUNESQ,NPACK)
  80  CONTINUE
!
      CALL HPDEALLC(IPIALL,IERR,1)
!
      CLOSE(IUCOV)
      CLOSE(IURESF)
      CLOSE(IUESQF)
      IER = FSTFRM(IUFAC)
!
      DO 100 ITEM=1,ITEMS
        CALL WACLOS(IUNITM(ITEM))
        CALL WACLOS(IUNESQ(ITEM))
  100 CONTINUE
!
      IER = FRETOUR('xxxx001')
      IER = FRETOUR('xxxx002')
      IER = FRETOUR('xxxx003')
      IER = FRETOUR('xxxx004')
      IER = FRETOUR('xxxx005')
      IER = FRETOUR('xxxx011')
      IER = FRETOUR('xxxx012')
      IER = FRETOUR('xxxx013')
      IER = FRETOUR('xxxx014')
      IER = FRETOUR('xxxx015')
 
      JUNK = EXFIN('OAHOR',CSTATUS,'UPRAIR')
      IF (CSTATUS .EQ. 'ABORT') CALL ABORT
!
  620 FORMAT (/////' NO REPORTS     NO REJECTS')
  630 FORMAT('0','FACTEUR D AMPLIFICATION ',A4,' N EST PAS SUR LE ',                    &
             'FICHIER')
  640 FORMAT(' FACTEUR ',A4,' = 1')
  650 FORMAT(' LA GRILLE DU FACTEUR D AMPLIFICATION ',A4,' N EST ',                     &
             'PAS COMPATIBLE AVEC CELLE DU LABEL')
  660 FORMAT(' FACTEUR D AMPLIFICATION ',A4,' LU DU FICHIER')
!
      STOP
      END
