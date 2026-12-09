!
!
!**PROGRAM OAFYL - DATA PROCESSING IN PREPARATION FOR O. A.
!
      program  oafyl
      include "impnone.cdk90"
      INTEGER I,IER,IERR,IERREUR,IR1,IR2,IREC
      INTEGER ICOVM,INDERV,IOUTDER,IUTRL,JSTAMP,JUNK
      INTEGER N,NK,NHRS,NPACK,IPOSIT,IHOURS,MINS
      INTEGER ISTAT,ISTMPS,STAT
      INTEGER NI,NJ,NLEVHU
      INTEGER NLBAND,NPOSIT,NSYMTX,NUM,NWBOBS
      INTEGER ITDAT,IDATRL,IDEET,NPAS,NLSTA,INJ,INK,IT,LV
      INTEGER IP1,IP2,IP3,IG1,IG2,IG3,IG4,NSTNS,III
      INTEGER NIX,NJX,NKX,IDATX,IDEETX,NPASX,IP1X,RTIMOBS
      INTEGER IP2X,IP3X,IG1X,IG2X,IG3X,IG4X,RDATTRL,RDATOBS,RTIMTRL
      REAL    DUMMY,RE,WIDTH,WIDTKM,FACP
      REAL *8 XNHRS
!
      INTEGER IUOR
      INTEGER IDA(*),IDB(*),NOEMAJ(*),NOEMIN(*),IBIAS(*)
      INTEGER IWA(*),IWC(*),CF(*),IST(*),BCOORD(*),IM15(*),IDLL(*)
      INTEGER IOBS(*),IRES(*),CMOT3(*),CSPUSD(*)
      REAL XLAT(*),XLON(*),ROER(*),SOER(*),AP(*),CP(*)
      REAL TTRL(*),ZTRL(*),FL(*),EMOD(*),EXTFLG(*),obsla(*),obslo(*)
      POINTER (IPFACP,FACP)
      POINTER (IPIDA,IDA)
      POINTER (IPIDB,IDB)
      POINTER (IPMAJ,NOEMAJ)
      POINTER (IPMIN,NOEMIN)
      POINTER (IPXLAT,XLAT)
      POINTER (IPXLON,XLON)
      POINTER (IPIBIAS,IBIAS)
      POINTER (IPROER,ROER)
      POINTER (IPSOER,SOER)
      POINTER (IPIWA,IWA)
      POINTER (IPIWC,IWC)
      POINTER (IPCF,CF)
      POINTER (IPAP,AP)
      POINTER (IPCP,CP)
      POINTER (IPIST,IST)
      POINTER (IPCOO,BCOORD)
      POINTER (IPIM15,IM15)
      POINTER (IPIDLL,IDLL)
      POINTER (IPIOBS,IOBS)
      POINTER (IPIRES,IRES)
      POINTER (IPTTRL,TTRL)
      POINTER (IPZTRL,ZTRL)
      POINTER (IPFL,FL)
      POINTER (IPEMOD,EMOD)
      POINTER (IPMOT3,CMOT3)
      POINTER (IPPUSD,CSPUSD)
      POINTER (IPEXT,EXTFLG)
      POINTER (IPOLA,OBSLA)
      POINTER (IPOLO,OBSLO)
!
      include "histo.cdk90"
!
!LANGUAGE - FORTRAN
!
!REVISION 001 - C. THIBEAULT, C.CHARETTE  OCT. 86
!               NOUVEAU FORMAT DU FICHIER DERIVATE
!               REMPLACER MAXREP PAR NUMREP
!               AJOUTER UN FICHIER DE SORTIE (tape14)
!REVISION 002 - C CHARETTE AVR 87
!               PASSER CHAMPS D'ESSAI DE TT, GZ A 'ALTEXT' POUR ETRE
!               UTILISES DANS L'EXTRAPOLATION DES DONNEES DE SURFACE
!               LIMITER LES OBSERVATIONS DE 'ES' A 0-30
!
!REVISION 003 - C CHARETTE  FEV 88
!               MODIFICATIONS POUR LA VERSION GLOBALE.
!               UTILISATION DE LA BIT 7 DANS BCOORD(2,*
!               ET BCOORD(3,*) COMME INDICATEUR(VOIR 'ALTEXT')
!               CALCUL DES RESIDUS PAR HEMISPHERE.
!
!REVISION 004 - C.CHARETTE DEC 88
!               APPEL A NXTCOV ET NRDCOV POUR LIRE LE NOUVEAU
!               FORMAT DU FICHIER DE STATISTIQUES
!
!REVISION 005 - C. THIBEAULT  AVR 91
!               CONVERSION AUX FICHIERS STANDARDS 1989
!REVISION 006 - C. CHARETTE JUL 91
!               CONVERSION A FICHIER FORMAT BURP
!REVISION 007 - C. CHARETTE MARS 92
!               CONVERSION A LA NEC
!
!REVISION 008 - J. HALLE JANVIER 93
!               DONNEES HUMSAT.
!REVISION 009 - J. HALLE C. CHARETTE FEVRIER 93
!               (JH)POINTEUR DU FICHIER PIVOT.
!               (CC) LECTURE DU CHAMP D'ESSAI GZ TT A 1000 MB
!                    LECTURE DU CHAMP FACTEUR APPLIFICATION
!                    (CALL MEMOIR)
!REVISION 010 - B. BRASNETT  JUNE 1998
!               YEAR 2000 COMPATIBILITY
!
!OBJECT   - SCREEN DATA FOR UPPER AIR ANALYSIS AND CALCULATE RESIDUALS.
!           ANALYSE 5 ITEMS U, V, Z, T AND D FOR MANDATORY LEVELS.
!           EXTRACT INFORMATION FROM DERIVED DATA FILE, PREPARE
!           COVARIANCE, ADJUST TRIAL FIELDS NEAR BOUNDARY, CALCULATE
!           RESIDUALS AND SAVE ON A FILE
      include "oalib.cdk90"
!
!USAGE    -
      CHARACTER *9   CLIST(20)
      CHARACTER *128 CDEF1(20), CDEF2(20)
!
!FICHIERS
!            L      - LINE PRINTER           (SEQUENTIAL)
!            LD     - DIAGNOSTIQUES          (SEQUENTIAL)
!            I      - USER DIRECTIVES        (SEQ)
!            ISDER  - DERIVED DATA           (SEQUENTIAL)
!            IMCOV  - COVARIANCE STATISTICS  (STANDARD)
!            AMTRL  - TRIAL FIELDS           (STANDARD RND)
!            OSCOV  - COVARIANCE STATISTICS  (SEQUENTIAL)
!            OWOBRS - OBSERVED AND RESIDUAL  (DA)
!            OSDER  - MODIFIED DERIVED DATA FILE (SEQUENTIAL)
!            OSUSED - TRIAL FIELDS(ADJUSTED) (STANDARD RND)
!            PRCOV  - IMPRIME LES TABLEAUX DE STATISTIQUES
!            DATE   - DATE LU PAR EXDB
!            LOGREC - MESSAGES D'ERREUR DANS "LOG" DES PASSES OPERATIONELLES
!            NUMREP - NOMBRE MAXIMUM DE RAPPORTS A UTILISER
!            MAXPLAC- ESPACE MEMOIRE (NUMREP*NOMBRE DE NIVEAUX)
!            LFCST  - LONGUEUR DE LA PREVISION EN HEURES
!            BIAS   - ERREUR SYSTEMATIQUE DES CHAMPS D'ESSAI
!            BND    - AJUSTEMENT DES CHAMPS D'ESSAI PRES DE L'EQUATEUR
!                     (HEMISPHERIQUE)
!            ETIKST - ETIKET DES STATISTIQUES'ESSAI
!            IFGRID - DEFINITION OF WORKING GRID
!            TDSFC  - ACCEPT ALL TEMPERATURES AND HUMIDITIES
!                     AVAILABLE IN SURFACE REPORTS, NOT JUST THOSE
!                     NEAR 1000MB
!
!MODULES
            INTEGER  EXDB,EXFIN,FNOM,FRETOUR,IDATMG,FCLOS,MRFPUT,FSTOPI
            INTEGER  FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM,MRBHDR,MRFGET
            INTEGER  MRFCLS,MRFLOC,MRFMXL,MRFOPC,MRFOPN,MRFPRM,NUMBLKS
            EXTERNAL CCARD,CHECDA,CLOSDA,DATMGP,DFLERMS,EXDB,FSTOPI
            EXTERNAL IDATMG,INTEMOD,NXTCOV,NRDCOV,READFT
            EXTERNAL EXFIN,SFCEXT,ABORT,FCLOS,IDEXTRAP
            EXTERNAL FSTFRM,FSTINF,FSTLIR,FSTOUV,FSTPRM,MRBHDR,MRFGET
            EXTERNAL RESIDE,WRITDA,DIFDATR,INCDATR,QLXINS
            EXTERNAL READLX,OAPREN,LINKBRP,LINKOB,DOSUP,RSFCRES,FACREG
            EXTERNAL FNOM,OAGRID,OPENDA,READELM,NEWDATE
            EXTERNAL HPALLOC,HPDEALLC
            EXTERNAL AFIX,FRETOUR,INTHOR1,SENDMSG,SCINT1,WRITLBL,MRFPUT
            EXTERNAL MRFCLS,MRFLOC,MRFMXL,MRFOPC,MRFOPN,MRFPRM,NUMBLKS
!
!
!            ALTEXT- GET DATA FROM DERIVED DATA FILE, PROCESS AND
!                     SAVE ON SCRATCH FILE
!            RDCOV  - READ COVARIANCE TABLES
!            RESIDE - ADJUST TRIAL FIELDS NEAR BOUNDARY, CALCULATE
!                     RESIDUALS AND WRITE TO FILE
!
      include "notes.cdk90"
!
!            VALIDITY CHECKING IS DONE ON DATE-TIME AND ON SOME DATA.
!            MESSAGES ARE -
!
!            DATE TIME GROUPS DO NOT MATCH
!            BETWEEN DERIVATE AND DATE FILE
!
!            DERIVED DATA IS BAD, RERUN ADE
!            NOTIFY METEOROLOGIST
!
!            NO REPORTS FOUND BY O. A.
!            NOTIFY METEOROLOGIST
!
!            CMCOPOACOVS IS BAD, REPORT AND CONTINUE
!
!            DATE TIME GROUPS DO NOT MATCH
!            BETWEEN TRIAL FIELDS AND DERIVATE
!
!            TRIAL FIELDS MISSING, DROP JOB
!
      include "cdflags.cdk90"
!
!*******************************************************************
!
! BITS LAYOUT OF (NOEMAJ(1,1,N),N=1,3)
! BIT 0 IS ON THE RIGHT OF THE WORD
!
! NOEMAJ(1,1,1)   00-15     0
!                 16-39     LONGITUDE * 10000.
!                 40-63     (LATITUDE+90.) * 10000.
!
! NOEMAJ(1,1,2)   00-15     LNKN2
!                 16-31     LNKN1
!                    32     FLAG
!                    33     FLAG
!                 34-43     0
!                 44-63     X COORD * 10. + 500000.
!
! NOEMAJ(1,1,3)   00-15     LNKS2
!                 16-31     LNKS1
!                    32     FLAG
!                    33     FLAG
!                 34-43     0
!                 44-63     Y COORD * 10. + 500000.
!
! NOEMAJ(1,1,1)   (LATITUDE+90.) * 10000.
! NOEMAJ(1,1,2)   LONGITUDE * 10000.
! NOEMAJ(1,1,3)   LNKN2
! NOEMAJ(1,1,4)   LNKN1
! NOEMAJ(1,1,5)   X COORD * 10. + 500000.
!
! NOEMAJ(1,1,6)   LNKS2
! NOEMAJ(1,1,7)   LNKS1
! NOEMAJ(1,1,8)   Y COORD * 10. + 500000.
! NOEMAJ(1,1,9)   FLAG FOR X AND Y (BITS 0,1,2,3)
!
!
! NOEMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
! NOEMAJ(1,1,1,2)   LONGITUDE * 10000.
! NOEMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
!
! NOEMAJ(1,1,2,1)   LNKN2
! NOEMAJ(1,1,2,2)   LNKN1
! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
!
! NOEMAJ(1,1,3,1)   LNKS2
! NOEMAJ(1,1,3,2)   LNKS1
! NOEMAJ(1,1,3,3)   Y COORD * 10. + 500000.
!
!  IN NEW WORD NOEMAJ(1,1,1,3), BIT PATTERN IS
!
!                 N. HEM.
!   BIT 0 <-  NOEMAJ(1,1,2) BIT 32
!   BIT 1 <-  NOEMAJ(1,1,2) BIT 33
!                 S. HEM.
!   BIT 2 <-  NOEMAJ(1,1,3) BIT 32
!   BIT 3 <-  NOEMAJ(1,1,3) BIT 33
!
! BITS LAYOUT OF (NOEMIN(N,1),N=1,3)
! BIT 0 IS ON THE RIGHT OF THE WORD
!
! NOEMIN(1,1)     00-15     NODE NUMBER
!                 16-39     LONGITUDE * 10000.
!                 40-63     (LATITUDE+90.) * 10000.
!
! NOEMIN(2,1)     00-07     0
!                 08-23     LNKN2
!                 24-43     YN COORD * 10. + 500000.
!                 44-63     XN COORD * 10. + 500000.
!
! NOEMIN(3,1)     00-07     0
!                 08-23     LNKS2
!                 24-43     YS COORD * 10. + 500000.
!                 44-63     XS COORD * 10. + 500000.
!
! NOEMIN(1,1)     NODE NUMBER
! NOEMIN(2,1)     (LATITUDE+90.) * 10000.
! NOEMIN(3,1)     LONGITUDE * 10000.
!
! NOEMIN(4,1)     LNKN2
! NOEMIN(5,1)     YN COORD * 10. + 500000.
! NOEMIN(6,1)     XN COORD * 10. + 500000.
!
! NOEMIN(7,1)     LNKS2
! NOEMIN(8,1)     YS COORD * 10. + 500000.
! NOEMIN(9,1)     XS COORD * 10. + 500000.
!
!
! NOEMIN(1,1,1)   NODE NUMBER
! NOEMIN(1,2,1)   (LATITUDE+90.) * 10000.
! NOEMIN(1,3,1)   LONGITUDE * 10000.
!
! NOEMIN(2,1,1)   LNKN2
! NOEMIN(2,2,1)   YN COORD * 10. + 500000.
! NOEMIN(2,3,1)   XN COORD * 10. + 500000.
!
! NOEMIN(3,1,1)   LNKS2
! NOEMIN(3,2,1)   YS COORD * 10. + 500000.
! NOEMIN(3,3,1)   XS COORD * 10. + 500000.
!
! BITS LAYOUT OF (BCOORD(4,N),N=1,NREP) (STATIONS)
! BIT 0 IS ON THE RIGHT OF THE WORD
!
! BCOORD(1,1)     00-15     POSITION NUMBER
!                 16-37     LONGITUDE * 10000.
!                 38-58     (LATITUDE + 90.) * 10000.
!                 59-63     HOUR OF OBSERVATION
!
! BCOORD(2,1)     00-06     STARTING LEVEL
!                 07-07     -20<= LAT < 0
!                 08-23     LNKN1
!                 24-43     YN COORD * 10. + 500000.
!                 44-63     XN COORD * 10. + 500000.
!
! BCOORD(3,1)     00-06     ENDING LEVEL
!                 07-07      0<= LAT =< 20
!                 08-23     LNKS1
!                 24-43     YS COORD * 10. + 500000.
!                 44-63     XS COORD * 10. + 500000.
!
!MODIFIED:
!
! BITS LAYOUT OF (BCOORD(3,5,N),N=1,NREP) (STATIONS)
!
! BCOORD(1,1,1)   POSITION NUMBER
! BCOORD(1,2,1)   (LATITUDE + 90.) * 10000.
! BCOORD(1,3,1)   LONGITUDE * 10000.
! BCOORD(1,4,1)   HOUR OF OBSERVATION
! BCOORD(1,5,1)   ELEVATION
!
! BCOORD(2,1,1)   STARTING LEVEL
! BCOORD(2,2,1)   -20<= LAT < 0
! BCOORD(2,3,1)   LNKN1
! BCOORD(2,4,1)   YN COORD * 10. + 500000.
! BCOORD(2,5,1)   XN COORD * 10. + 500000.
!
! BCOORD(3,1,1)   ENDING LEVEL
! BCOORD(3,2,1)   0<= LAT =< 20
! BCOORD(3,3,1)   LNKS1
! BCOORD(3,4,1)   YS COORD * 10. + 500000.
! BCOORD(3,5,1)   XS COORD * 10. + 500000.
!
!
! REPRESENTATION DES BITS DANS LES MOTS 1-4 DE BOBS
! LA BIT 0 EST LA PREMIERE A DROITE DU MOT
!
! MOT  1    0-19     Z * 100. + 500000              (DAM)
!          20-39     UERR * 100.
!          40-59     UOBS * 100. + 500000.          (NOEUDS)
!          60-63     0
!
! MOT  2    0-19     ZERR * 100.
!          20-39     VERR * 100.
!          40-59     V OBS * 100 + 500000.          (NOEUDS)
!          60-63     0
!
! MOT  3    0-19     TDERR * 100.
!          20-39     TERR * 100.
!          40-59     T OBS * 100. + 500000.         (CELSIUS)
!          60-63     0
!
! MOT  4    0-11     GLOBAL FLAGS
!          12-18     UV FLAGS
!          19-25     Z FLAGS
!          26-32     T FLAGS
!          33-39     TD FLAGS
!          40-59     TD OBS * 100. + 500000.        (CELSIUS)
!          60-63     0
!MODIFIED
! MOT  1   Z * 100. + 500000              (DAM)
! MOT  2   UERR * 100.
! MOT  3   UOBS * 100. + 500000.          (NOEUDS)
!
! MOT  4   ZERR * 100.
! MOT  5   VERR * 100.
! MOT  6   V OBS * 100 + 500000.          (NOEUDS)
!
! MOT  7   TDERR * 100.
! MOT  8   TERR * 100.
! MOT  9   T OBS * 100. + 500000.         (CELSIUS)
!
! MOT 10   FIRST FLAG WORD
!            BITS    0-11     GLOBAL FLAGS
! MOT 11   SECOND FLAG WORD
!            BITS    0-6      UV FLAGS
!                    7-13     Z FLAGS
!                   14-20     T FLAGS
!                   21-27     TD FLAGS
! MOT 12   TD OBS * 100. + 500000.        (CELSIUS)
!
!
! INDICATEURS GLOBAUX
!           0-5      IDTYP
!           6        SPARE
!           7        SPARE
!           8        SHPUNC
!           9        ASYMMETRIC TEST
!           10,11    SPARE
!
! INDICATEURS INDIVIDUELS (UV + 16, Z + 22, T + 28, TD + 34)
!
!           0        REJITM
!           1        VTERP
!           2        HREACC
!           3        VREACC
!           4        OMITED
!           5        OBBOG
!           6        VREJEC
!
!IMPLICITES
!
      include "maxparm.cdk90"
!
      include "oalabe2.cdk90"
!
      include "maxres.cdk90"
!
      include "itmdecl.cdk90"
!
      include "valxy2.cdk90"
!*
!----------------------------------------------------------------------
!
      include "brpparm.cdk90"
      include "brpelem.cdk90"
!
      INTEGER DTYP,DLTF,EXT1,EXT2,EXT3,LNG,NBITX,SWA,UBC
      INTEGER KEND,KERR,NUMREP,MAXPLAC,NWCOO,NWMAJ,NWMIN
      INTEGER IG1TRL,IG2TRL,IG3TRL,IG4TRL,IP1TRL
      INTEGER IP2TRL,IP3TRL,ITRDAT,ITRDEET,ITRNPAS,NITRL,NJTRL
      INTEGER ICOVS,IDANL,IDRES,IDUM,NCONH,NKTRL
      INTEGER IG1Z,IG2Z,IG3Z,IG4Z,N1Z,N2Z
      INTEGER INITOT
      INTEGER LSTTYP(MAXIDTP), LSTREP(MAXIDTP,ITEMS,MAXLEV)
      INTEGER IDATE(14), J, LFCST, NBENR
      INTEGER LNMX, LVSTA(MAXLEV)
      INTEGER DATE,DX,DY,FLGS,HANDLE,IDTYP,LATI,LNGR,NSUP,SUP,TEMPS,DIM
      INTEGER ELEV,DRCV,LONG,NBLK,OARS,RUNN,RUNNO,XAUX,NXAUX,IUGRID
      INTEGER ITEMP
      REAL    XLIM(4)
      CHARACTER *12 CETITRL,CETIKX
      CHARACTER *1 CGRTYP,CGRTZ,CGRTYPX
      CHARACTER *1 CTYPTRL,CTYPVAR,CTPVARX
      CHARACTER *4 CNOMTRL,CNOMVAR,CNOMX,CITREAD
      CHARACTER *8 CSTATUS,CLOGKEY
      CHARACTER *4 CITCHK(ITEMS+13)
      CHARACTER *4 CNMEMOD(2)
      CHARACTER *9 STNID,CDERALT,CDERSFC,CPOIALT,CPOISFC
      LOGICAL QBIAS,QBND,QF,QPRNT,QT, QNOTRL,QPRESEN,QTDSFC
      LOGICAL QOAALT,QOASFC,QOBGLB,QOBRGN
      LOGICAL BTEST
!
      include "bitdecl.cdk90"
!
!
      DATA CLIST / 'L.'    , 'LD.'   , 'I.'     , 'ISDER.' ,  'IMCOV.',                 &
                   'AMTRL.', 'OSCOV.', 'OWOBRS.', 'OSDER.' ,                            &
                   'PRCOV' , 'DATE'  , 'LOGREC' , 'NUMREP' , 'MAXPLAC',                 &
                   'LFCST' , 'BIAS'  , 'BND'    , 'ETIKST.' , 'IFGRID.',                 &
                   'TDSFC' /
      DATA CDEF1 / '$OUT'  , 'OUT'   , 'IN'     , 'tape13' ,   'tape2',                 &
                   'tape70', 'tape3' , 'tape21' , 'tape14' ,                            &
                   'NON'   , 'NON'   , 'NON'    , '4000'   ,   '50000',                 &
                   '6'     , 'NON'   , 'NON'    , 'MODELE' ,  'tape71',                 &
                   'NON'   /
      DATA CDEF2 / '$OUT'  , 'OUT'   , 'IN'     , 'tape13' ,   'tape2',                 &
                   'tape70', 'tape3' , 'tape21' , 'tape14' ,                            &
                   'NON'   , 'NON'   , 'NON'    , '4000'   ,   '50000',                 &
                   '6'     , 'NON'   , 'NON'    , 'MODELE' ,  'tape71',                 &
                   'NON'   /
!
      DATA CDERALT,CDERSFC / '>>DERIALT', '>>DERISFC' /
      DATA CPOIALT,CPOISFC / '>>POSTALT', '>>POSTSFC' /
      DATA CITCHK / 'UU' , 'VV' , 'GZ' , 'TT' , 'ES' , 'PN' , 'TS' ,                    &
                    'TM' , 'SD' , 'UV' , 'DM' , 'PR' , 'HR' , 'BIAS',                   &
                    'TD' ,'TT2M','SSSA', 'YY' /
      DATA CNMEMOD /'FD' , 'FH'/
      DATA IUTRL, INDERV, IOUTDER, IUOR, ICOVM, ICOVS, IUGRID, ITEMP                    &
          /  70 ,  13   ,   14   ,  21,   2  ,   3   ,     71,    90/
      DATA LSTTYP / MAXIDTP*0 /
      DATA NPACK / -32 /
      DATA XLIM  /0.0, 0.0, 0.0, 0.0/
      DATA LNMX  / 50000 /
!
!
!***********************************************************************
      CITANL(1) = 'UU'
      CITANL(2) = 'VV'
      CITANL(3) = 'GZ'
      CITANL(4) = 'TT'
      CITANL(5) = 'ES'
      CITRES(1) = 'UU'
      CITRES(2) = 'VV'
      CITRES(3) = 'GZ'
      CITRES(4) = 'TT'
      CITRES(5) = 'ES'
      LIMLVHU = 300
      NLANL  = 0
      NLRES = 0
!
!_____GATHER PARAMETERS AND OPEN FILES
!
      QOBGLB = .FALSE.
      QOBRGN = .FALSE.
      QT=.TRUE.
      QF=.FALSE.
      NPOSIT = 1
      CALL CCARD(CLIST,CDEF1,CDEF2,20,NPOSIT)
      ISTAT = -1
      ISTAMP = EXDB('sfc.oafyl',VERSION,CDEF2(11))
      READ(CDEF2(11),*,IOSTAT=STAT) ISTAMP
!
      IER = FNOM(5,CDEF2(3),'SEQ',0)
      IER = FNOM(6,CDEF2(1),'SEQ',0)
      IER = FNOM(ICOVM,CDEF2(5),'RND',0)
      OPEN(UNIT=ICOVS,FILE=CDEF2(7),ACCESS='SEQUENTIAL',                                &
           STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(INDERV,CDEF2(4),'RND',0)
      IER = FNOM(IOUTDER,CDEF2(9),'RND',0)
      IER = FNOM(IUOR,CDEF2(8),'RND',0)
      IER = FNOM(66,CDEF2(2),'SEQ',0)
      IER = FNOM(IUTRL,CDEF2(6),'RND',0)
      OPEN(UNIT=IUGRID,FILE=CDEF2(19),ACCESS='SEQUENTIAL',                              &
           STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
      IER = FNOM(ITEMP,'xyzxyz','RND',0)
!
      CLOGKEY=CDEF2(12)
      READ(CDEF2(13),'(I8)') NUMREP
      READ(CDEF2(14),'(I8)') MAXPLAC
      READ(CDEF2(15), '(I8)') LFCST
      QPRNT=.FALSE.
      IF(CDEF2(10) .EQ. 'OUI' ) QPRNT=.TRUE.
      QBIAS = .FALSE.
      IF (CDEF2(16) .EQ. 'OUI') QBIAS = .TRUE.
      QBND = .FALSE.
      IF (CDEF2(17) .EQ. 'OUI') QBND = .TRUE.
      IF (CDEF2(20) .EQ. 'OUI') QTDSFC = .TRUE.
!
      DO 10 IT=1,ITEMS
        READ(CITANL(IT),'(A2)') ITANL(IT)
        READ(CITRES(IT),'(A2)') ITRES(IT)
   10 CONTINUE
!
!_____LIRE LES DIRECTIVES POUR READLX
!
      CALL QLXINS(ITRES,'ITRES',IDRES,ITEMS,1)
      CALL QLXINS(ITANL,'ITANL',IDANL,ITEMS,1)
      CALL QLXINS(LVRES,'LVRES',NLRES,MAXLEV,1)
      CALL QLXINS(LVANL,'LVANL',NLANL,MAXLEV,1)
      CALL QLXINS(XLIM, 'XLIM' ,IDUM,4,1)
!
!_____EXECUTER LES DIRECTIVES
!
      CALL READLX(5,KEND,KERR)
      IF (KERR .NE. 0) THEN
        CSTATUS = 'ABORT'
        WRITE(6,*) 'OAFYL - MAUVAISES DIRECTIVES - AVORTER '
        GO TO 500
      ENDIF
!
!_____VERIFIER SI LES ITEMS LUT PAR READLX SONT VALIDES
!
      NITANL = ITEMS
      NITRES = ITEMS
      IF (IDRES .NE. 0) THEN
        NITRES = IDRES
        DO 30 I=1,IDRES
          WRITE(CITRES(I),'(A4)') ITRES(I)
          DO 20 IT=1,ITEMS+13
            IF (CITRES(I) .EQ. CITCHK(IT)) GO TO 30
   20     CONTINUE
          CSTATUS = 'ABORT'
          WRITE(6,*) 'OAFYL-MAUVAIS ITEMS (ITRES) LUT PAR READLX-',                     &
                     'AVORTER'
          GO TO 500
   30   CONTINUE
      ENDIF
!
      IF (IDANL .NE. 0) THEN
        NITANL = IDANL
        DO 50 I=1,IDANL
            WRITE(CITANL(I),'(A4)') ITANL(I)
            DO 40 IT=1,ITEMS+13
            IF (CITANL(I) .EQ. CITCHK(IT)) GO TO 50
   40     CONTINUE
          CSTATUS = 'ABORT'
          WRITE(6,*) 'OAFYL-MAUVAIS ITEMS (ITANL) LUT PAR READLX-',                     &
                     'AVORTER'
          GO TO 500
   50   CONTINUE
      ENDIF
!
      CSTATUS = 'OK'
!
!_____OUVERTURE DES FICHIERS
!
      CALL OPENDA(IUOR)
      IER = FSTOUV(IUTRL,'RND')
      IER = FSTOUV(ICOVM,'RND')
!
!_____LIRE LES ELEMENTS DE BURP
!
      CALL READELM
!
!_____READ DATE FROM DERIVED DATA FILE
!
      IER = NUMBLKS(INDERV)
      IF (IER .EQ. 0 ) GO TO 60
!
      NBENR = MRFOPN(INDERV, 'READ')
      IF (NBENR .EQ. 0 ) GO TO 60
!
      WRITE(6,*)' OAFYL-LE NOMBRE D ENREG SUR LE FICHIER ',NBENR
!
      IER = MRFOPN(IOUTDER, 'CREATE')
      IER = MRFOPN(ITEMP, 'CREATE')
!
!_____OPTION REGULIERE POUR DIAGNOSTIQUES DES ROUTINES BURP
!
      IER = MRFOPC('MSGLVL','FATAL')
!
!
!_____LIRE L'ENREGISTREMENT RESUME
!
      SUP    = 0
      NSUP   = 0
      XAUX   = 0
      NXAUX  = 0
      HANDLE = MRFLOC(INDERV,0,'>>*******',-1,-1,-1,-1,-1,SUP,NSUP)
      IER    = MRFPRM(HANDLE,STNID,IDTYP,LATI,ICUTOFF,DX,DY,                            &
                      DATE,TEMPS,FLGS,SUP,NSUP,LNGR)
!
      WRITE(6,*)' OAFYL-DBUG-HANDLE-STNID-IDTYP-LATI-ICUTOFF-DX-DY-',                   &
                'DATE-TEMPS-FLGS-SUP-NSUP-LNGR ',HANDLE,STNID,IDTYP,                    &
                LATI,ICUTOFF,DX,DY,DATE,TEMPS,FLGS,SUP,NSUP,LNGR
!
!
!_____VERIFIER LE TYPE DE FICHIER (ALTITUDE OU SURFACE)
!
      QOAALT = .FALSE.
      QOASFC = .FALSE.
!
      IF(STNID .EQ. CDERALT) THEN
        QOAALT = .TRUE.
      ELSEIF(STNID .EQ. CDERSFC) THEN
        QOASFC = .TRUE.
      ELSEIF(STNID(3:6) .EQ. 'AMSR' .OR. STNID(3:4) .EQ. 'NO'   .OR.                    &
             STNID(3:6) .EQ. 'METO' .OR. STNID(3:6) .EQ. 'PD__' .OR.                    &
             STNID(3:6) .EQ. 'ENVI' .OR. STNID(3:6) .EQ. 'ATSR' .OR.                    &
             STNID(3:6) .EQ. 'TRMM' .OR. STNID(3:6) .EQ. 'WSAT' .OR.                    &
             STNID(3:6) .EQ. 'MODI') THEN
        QOASFC = .TRUE.
      ELSE
        WRITE(6,*)' OAFYL- ***ATTN*** - MAUVAIS FICHIER DERIVATE-ABORT '
        WRITE(6,*)'                     AUCUN ENREGISTREMENT RESUME    '
        CALL SENDMSG ('OA','FICHIER DERIV-AUCUN ENR. RESUME',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
!_____RESERVER LA MEMOIRE POUR LES TABLEAUX DES FICHIERS DERIVATE
!
      CALL HPALLOC(IPIDA,LNMX,IERR,1)
      CALL HPALLOC(IPIDB,LNMX,IERR,1)
      IDA(1) = LNMX
      IDB(1) = LNMX
!
      IER = MRFGET(HANDLE,IDA)
      IER = MRBHDR(IDA,TEMPS,FLGS,STNID,IDTYP,LATI,LONG,DX,DY,                          &
                   ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
      IF(.NOT.BTEST(RUNN,BITRUN)) QOBGLB = .TRUE.
      IF(BTEST(RUNN,BITRUN))  QOBRGN = .TRUE.
!
      WRITE(6,*)' OAFYL- ENR RESUME-QOAALT-QOASFC-QOBGLB-QOBRGN-STNID ',                &
                  QOAALT,QOASFC,QOBGLB,QOBRGN,STNID
!
!_____DECOMPOSER LA DATE
!
      IDATE(1) = 0
      IDATE(4) = DATE/10000
      IDATE(2) = (DATE-IDATE(4)*10000)/100
      IDATE(3) = DATE-(10000*IDATE(4) + 100*IDATE(2))
      IDATE(5) = TEMPS/100
      RUNNO    = IBITS(RUNN,3,3)
      IDATE(6) = RUNNO
      JSTAMP   = IDATMG(IDATE)
      GO TO 70
   60 NREPTOT=0
!
!_____DERIVATE EMPTY (NO DATA)
!
      CALL SENDMSG ('OA','NO REPORTS ON DERIVATE FILE',2,CLOGKEY)
      CSTATUS = 'NODATA'
!
      GO TO 80
!
!_____CHECK DATE TIME
!
   70 IF (CDEF2(11) .NE. 'NON') THEN
        CALL DIFDATR(ISTAMP,JSTAMP,XNHRS)
        NHRS = NINT(XNHRS)
        IF (NHRS.NE.0 ) THEN
          CALL NEWDATE(ISTAMP,RDATTRL,RTIMTRL,-3)
          CALL NEWDATE(JSTAMP,RDATOBS,RTIMOBS,-3)
          RDATTRL = RDATTRL*100 + RTIMTRL/1000000
          RDATOBS = RDATOBS*100 + RTIMOBS/1000000
          WRITE(6,601) RDATOBS,RDATTRL
          CALL SENDMSG ('OA',                                                           &
                  'RUN DATE STAMP .NE. DERIVATE DATE STAMP',1,CLOGKEY)
          CSTATUS= 'ABORT'
          GO TO 500
        ENDIF
      ENDIF
      ISTAMP=JSTAMP
!
!_____CALCULATE CUTOFF TIME W.R.T. DATE TIME OF RUN
!
      IHOURS    = ICUTOFF/60
      MINS      = ICUTOFF- 60 * IHOURS
      IDATE(14) = ISTAMP
      CALL DATMGP(IDATE)
      WRITE(6,610) (IDATE(I),I=7,11), IHOURS, MINS
      IF(NBENR .EQ. 1 ) THEN
        CSTATUS = 'NODATA'
        IER = MRFPUT(IOUTDER,0,IDA)
        IER = MRFCLS(IOUTDER)
        CALL SENDMSG ('OA','NO REPORTS ON DERIVATE FILE',2,CLOGKEY)
      ENDIF
!
 80   CONTINUE
!*******************************************************************
!
!_____SET-UP OF THE GRIDS
!
      RE    = 1.866025*6.371E6/1000.
      RE2KM = RE*RE
      D60   = 900000.
      D60KM = D60 * .001
      CMKM  = 1.866025/(2.0*RE2KM)
      WIDTH = NMAJ*0.5
      WIDTKM= WIDTH * D60KM
      PI    = WIDTH + 1.
      PJ    = WIDTH + 1.
!
!_____VA CHERCHER LE DGRW DE LA GRILLE DE TRAVAIL
!
      REWIND IUGRID
      READ(IUGRID,IOSTAT=IREC)CGRTMIN
      IF (IREC .NE. 0) THEN
        CALL SENDMSG('OA','FLDS LA,LO .NOT. IN GRID DEF FILE',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ELSE
        IF (CGRTMIN.EQ.'G'.OR.CGRTMIN.EQ.'Y' .OR. CGRTMIN .EQ. 'B') THEN
          DGRW = -10.0
        ELSE IF(CGRTMIN.EQ.'N'.OR.CGRTMIN.EQ.'S') THEN
          DGRW = IG3MIN/100.
        ELSE IF(CGRTMIN.EQ.'Z') THEN
          IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','>>')
          IF (IREC .LT. 0) THEN
            CALL SENDMSG('OA','FLDS >>.NOT.IN TRL FILE',1,CLOGKEY)
            CSTATUS = 'ABORT'
            GO TO 500
          ELSE
            IER = FSTPRM (IREC,ITDAT,IDEET,NPAS,N1Z,N2Z,INK,NBITX,DTYP,                 &
                          IP1,IP2,IP3,CTYPVAR,CNOMVAR,CETIKET,                          &
                          CGRTZ,IG1Z,IG2Z,IG3Z,IG4Z,                                    &
                          SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
            CETIKET = ' '
          ENDIF
          IF(CGRTZ.EQ.'N'.OR.CGRTZ.EQ.'S') THEN
            DGRW = IG3Z/100.
          ELSE
            IF (CGRTZ.EQ.'E') THEN
!
!_____________global grid of type Z - follow same approach as for GG grid
!
              DGRW = -10.0
            ENDIF
!            WRITE(6,*)'CAS NON PREVU DE GRILLE Z'
!            CSTATUS = 'ABORT'
!            GO TO 500
          ENDIF
        ELSE IF(CGRTMIN.EQ.'U') THEN
          IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^>')
          IF (IREC .LT. 0) THEN
            CALL SENDMSG('OA','FLDS ^>.NOT.IN TRL FILE',1,CLOGKEY)
            CSTATUS = 'ABORT'
            GO TO 500
          ELSE
            IER = FSTPRM (IREC,ITDAT,IDEET,NPAS,N1Z,N2Z,INK,NBITX,DTYP,                 &
                          IP1,IP2,IP3,CTYPVAR,CNOMVAR,CETIKET,                          &
                          CGRTZ,IG1Z,IG2Z,IG3Z,IG4Z,                                    &
                          SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
            CETIKET = ' '
          ENDIF
          IF(CGRTZ.EQ.'N'.OR.CGRTZ.EQ.'S') THEN
            DGRW = IG3Z/100.
          ELSE
            IF (CGRTZ.EQ.'E' .OR. CGRTZ .EQ. 'F') THEN
!
!_____________global grid of type Z - follow same approach as for GG grid
!
              DGRW = -10.0
            ENDIF
          ENDIF
        ELSE
          WRITE(6,*)'CAS NON PREVU DE GRILLE DE TRAVAIL'
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
        READ(IUGRID,IOSTAT=IREC)DIM
        CALL HPALLOC(IPXLAT,DIM,IERR,1)
        CALL READFT(XLAT,DIM,IUGRID,IREC)
!
!_______READ THE DIMENSION OF THE WORK GRID
!
        READ(IUGRID,IOSTAT=IREC)N1MIN
        N2MIN = 1
        CALL HPDEALLC(IPXLAT,IERR,1)
      ENDIF
!
!_____VA CHERCHER LES DIMENSIONS DE LA GRILLE TRIAL
!
      IREC = FSTINF(IUTRL,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,'C','LA')
      WRITE(6,*)' 2E FSTINF-NITRL-NJTRL ',NITRL,NJTRL
      IF (IREC .LT. 0) THEN
        CALL SENDMSG('OA','FLDS LA,LO .NOT. IN TRL FLD FILE',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
!_____VA CHERCHER LES PARAMETRES DE LA GRILLE TRIAL
!
      IER = FSTPRM(IREC,ITRDAT,ITRDEET,ITRNPAS,NITRL,NJTRL,NKTRL,NBITX,                 &
                   DTYP,IP1TRL,IP2TRL,IP3TRL,CTYPTRL,CNOMTRL,CETITRL,                   &
                   CGTPTRL,IG1TRL,IG2TRL,IG3TRL,IG4TRL,                                 &
                   SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
      NWMAJ = ((NMAJ*NMAJ*3*3+NWSECT-1) / NWSECT) * NWSECT
      NWMIN = ((N1MIN*N2MIN*3*3+NWSECT-1) / NWSECT) * NWSECT
      CALL HPALLOC(IPMAJ,NWMAJ,IERR,1)
      CALL HPALLOC(IPMIN,NWMIN,IERR,1)
      CALL HPALLOC(IPXLAT,MAX(N1MIN*N2MIN,NITRL*NJTRL),IERR,1)
      CALL HPALLOC(IPXLON,MAX(N1MIN*N2MIN,NITRL*NJTRL),IERR,1)
!
!_____GRILLE MINEURE - GAUSSIAN OR TYPE B
!     VA LIRE LES RECORDS LA/LO DE LA GRILLE DE TRAVAIL
!
      CALL READFT(XLAT,N1MIN,IUGRID,IR1)
      CALL READFT(XLON,N1MIN,IUGRID,IR2)
      IF (IR1 .NE. 0 .OR. IR2 .NE. 0 ) THEN
        CALL SENDMSG('OA','FLDS LA,LO .NOT. IN TRL FLD FILE',1,CLOGKEY)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
      CALL OAGRID(NOEMAJ,NOEMIN,XLAT,XLON,                                              &
                  N1MIN*N2MIN,NMAJ,D60,D60KM,                                           &
                  DGRW,PI,PJ,WIDTH,WIDTKM,IUTRL)
!
!_____WRITE LABEL
!
      CETIKET = ' '
      CALL WRITLBL(IUOR)
!
!******************************************************************
!
!_____PREPARE COVARIANCES
!     GET CETIKET FROM TRIAL FIELD FILE
!
      NUM = 0
      DO 90 IT=1,ITEMS
        IF(CITRES(IT) .NE. 'YY') THEN
          NUM = FSTINF(IUTRL,NITRL,NJTRL,NK,-1,' ',-1,LFCST,-1,' ',                     &
                       CITRES(IT))
          WRITE(6,*)' OAFYL-IT-LFCST-NUM ',IT,LFCST,NUM
        ENDIF
  90  CONTINUE
!
      IF(NUM.LT.0) THEN
        WRITE(6,*)' OAFYL-ITEM NOT FOUND IN TRIAL FIELD FILE'
        CALL SENDMSG('OA','ITEM NOT FOUND IN TRIAL FIELD FILE',                         &
                     2,CLOGKEY)
        CSTATUS= 'ABORT'
        GO TO 500
      ENDIF
!
      IER = FSTPRM (NUM,ITDAT,IDEET,NPAS,NLSTA,INJ,INK,NBITX,DTYP,                      &
                    IP1,IP2,IP3,CTYPVAR,CNOMVAR,CETIKET,CGRTYP,                         &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IF(CDEF2(18) .NE. 'MODELE')CETIKET = CDEF2(18)
 
!
!_____VERIFIER SI ON A LUT DES CARTES POUR SPECIFIER LES NIVEAUX
!     D'ANALYSES ET DE RESIDUS. SI OUI, VERIFIER SI VALIDE.
!
      CGRTYPX=' '
      CETIKX=' '
      DATE=-1
      CALL OAPREN(LVSTA,ICOVM,QPRESEN,NLSTA,INJ,INK,DATE,IDEET,NPAS,                    &
                  CETIKX,-1,-1,-1, 'K','LV  ',CGRTYPX,IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN)THEN
        CSTATUS = 'ABORT'
        WRITE(6,*)'OAFYL -  NIVEAUX DE STATISTIQUES MANQUENT-AVORTER'
        GO TO 500
      ENDIF
      IF (NLANL .EQ. 0) THEN
        DO 100 I=1,NLSTA
          LVANL(I) = LVSTA(I)
  100   CONTINUE
        NLANL = NLSTA
      ELSE
        DO 120 LV=1,NLANL
          DO 110 I=1,NLSTA
            IF (LVANL(LV) .EQ. LVSTA(I)) GO TO 120
  110     CONTINUE
          CSTATUS = 'ABORT'
          WRITE(6,*) 'OAFYL-MAUVAIS NIVEAUX (LVANL) LUT PAR READLX ',                   &
                     '-AVORTER'
          GO TO 500
  120   CONTINUE
      ENDIF
!
      IF (NLRES .EQ. 0) THEN
        DO 130 I=1,NLSTA
          LVRES(I) = LVSTA(I)
  130   CONTINUE
        NLRES = NLSTA
      ELSE
        DO 150 LV=1,NLRES
          DO 140 I=1,NLSTA
            IF (LVRES(LV) .EQ. LVSTA(I)) GO TO 150
  140     CONTINUE
          CSTATUS = 'ABORT'
          WRITE(6,*) 'OAFYL-MAUVAIS NIVEAUX (LVRES) LUT PAR READLX ',                   &
                     '-AVORTER'
          GO TO 500
  150   CONTINUE
      ENDIF
!
      IF( NLANL .GT. MAXLEV )THEN
        WRITE(6,*)' OAFYL -NLANL PLUS GRAND QUE MAXLEV ',NLANL,MAXLEV
        CALL SENDMSG('OA',' PROBLEME NIVEAUX ANALYSES ',1,'NON')
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
      IF( NLRES .GT. MAXLEV )THEN
        WRITE(6,*)' OAFYL -NLRES PLUS GRAND QUE MAXLEV ',NLRES,MAXLEV
        CALL SENDMSG('OA',' PROBLEME NIVEAUX RESIDUS ',1,'NON')
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
!_____STOP IF NO DATA IN THE DERIVATE FILE
!
      IF(CSTATUS.EQ.'NODATA')THEN
!
        XNHRS = IP2
        CALL INCDATR(ISTAMP,ITDAT,XNHRS)
        NFHRS = IP2
!
!_______WRITE MAJOR GRID (P.S.)
!
        ISMAJ = 2
        NSMAJ = (NMAJ*NMAJ*3*3+NWSECT-1)/NWSECT
        CALL WRITDA(IUOR,NOEMAJ,NSMAJ,ISMAJ)
        CALL CHECDA(IUOR)
!
!_______WRITE MINOR GRID (GAUSSIAN)
!
        ISMIN = 2 + NSMAJ
        NSMIN = (N1MIN*N2MIN*3*3 + NWSECT -1)/NWSECT
        CALL WRITDA(IUOR,NOEMIN,NSMIN,ISMIN)
        CALL CHECDA(IUOR)
!
!_______CREER LE FICHIER DE STAT DE TRAVAIL (TMPCOV)
!
        CALL NXTCOV(LVRES,NLRES,CETIKET,ICOVS,ICOVM,ISTAT,                              &
                    CLOGKEY,QBIAS)
!
!_______WRITE LABEL
!
        CALL WRITLBL(IUOR)
        GO TO 500
      ENDIF
!
!_____FIND OUT IF TRIAL FLD IS VALID
!
      XNHRS = IP2
      CALL INCDATR(IDATRL,ITDAT,XNHRS)
      CALL DIFDATR(IDATRL,ISTAMP,XNHRS)
      NFHRS = NINT(XNHRS)
      IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
        IF (NFHRS .NE. 0) THEN
          NFHRS = IABS(NFHRS)
          WRITE(6,685) NFHRS,STNID(3:9)
 685      FORMAT('TRIAL FIELD IS OUT OF DATE BY',I7,' HOURS FOR ',A7)
          NFHRS = 0
        ENDIF
      ENDIF
!
      IF(NFHRS.NE.0 .AND. LFCST.NE.-1)THEN
        CALL NEWDATE(IDATRL,RDATTRL,RTIMTRL,-3)
        CALL NEWDATE(ISTAMP,RDATOBS,RTIMOBS,-3)
        RDATTRL = RDATTRL*100 + RTIMTRL/1000000
        RDATOBS = RDATOBS*100 + RTIMOBS/1000000
        WRITE(6,*)' OAFYL-*ABORT*-VLD TIME OF TRL.NE.TIME OF DATA'
        WRITE(6,*)' TRL VLD TIME= ',RDATTRL,' DATA TIME= ',                             &
                  RDATOBS
        CALL SENDMSG('OA','VALID TIME OF TRL FLD NOT CORRECT',1,CLOGKEY)
        CSTATUS= 'ABORT'
        GO TO 500
      ENDIF
!
!_____CALCULATE HOW OLD THE TRIAL FIELD IS
!
      CALL DIFDATR(ITDAT,ISTAMP,XNHRS)
      NFHRS = NINT(XNHRS)
      NFHRS = IABS(NFHRS)
      IF(NFHRS .NE. 6 .AND. .NOT. (CITRES(3).EQ. 'PN' .OR.                              &
              CITRES(4) .EQ. 'TM' .OR. CITRES(4) .EQ. 'TS'                              &
         .OR. CITRES(5) .EQ. 'SD' .OR. CITRES(5) .EQ. 'PR'                              &
         .OR. CITRES(5) .EQ. 'DM' .OR. CITRES(5) .EQ. 'HR'                              &
         .OR. CITRES(4) .EQ. 'BIAS'.OR.CITRES(5) .EQ. 'TD'                              &
         .OR. CITRES(4) .EQ. 'TT2M'.OR.CITRES(4) .EQ. 'SSSA')) THEN
        WRITE(6,*)' OAFYL-*WARNING*-AGE OF TRL FLD.NE. 6 HOURS'
        WRITE(6,*)' OAFYL-TRIAL FIELD IS ',NFHRS,' HOURS OLD '
        CALL SENDMSG('OA','WARNING-TRL FLD .NE. 6 HRS -UPR AIR',2,                      &
                     CLOGKEY)
      ENDIF
!
      LFCST= IP2
!
      CALL NXTCOV(LVRES,NLRES,CETIKET,ICOVS,ICOVM,ISTAT,CLOGKEY,                        &
                  QBIAS)
!
      IF(ISTAT.EQ.0) THEN
         CSTATUS= 'ABORT'
         GO TO 500
      ENDIF
      REWIND ICOVS
      READ(ICOVS,END=490) NLRES,NLBAND,ISTMPS,NCONH
!
!_____RESERVE L'ESPACE POUR LES TABLEAUX DES STATISTIQUES
!
      NSYMTX=NLRES*(NLRES+1)/2
      CALL HPALLOC(IPIBIAS,NLRES*NLBAND*ITEMS,IERR,1)
      CALL HPALLOC(IPROER,NSYMTX*NLBAND*ITEMS4,IERR,1)
      CALL HPALLOC(IPSOER,NSYMTX*NLBAND*ITEMS4,IERR,1)
      CALL HPALLOC(IPIWA,NSYMTX*NLBAND*ITEMS4,IERR,1)
      CALL HPALLOC(IPIWC,NLRES*NLRES*NLBAND*ITEMS2,IERR,1)
      CALL HPALLOC(IPCF,NLRES*NLBAND*NCONH*ITEMS,IERR,1)
      CALL HPALLOC(IPAP,NSYMTX*NLBAND*ITEMS4,IERR,1)
      CALL HPALLOC(IPCP,NLRES*NLRES*NLBAND*ITEMS2,IERR,1)
      IF(QPRNT) THEN
!
        CALL NRDCOV(IWA,IWC,QT , CF,QT ,                                                &
                    IBIAS,QT ,AP,QT ,                                                   &
                    CP,QT ,ROER,QT ,                                                    &
                    SOER,QT ,LVRES,                                                     &
                    NLRES,NLBAND,NCONH,QPRNT,ICOVS,ISTAT)
      ELSE
!
        CALL NRDCOV(DUMMY,DUMMY,QF , DUMMY,QF ,                                         &
                    IBIAS,QT ,DUMMY,QF ,                                                &
                    DUMMY,QF ,ROER,QT ,                                                 &
                    SOER,QT ,LVRES,                                                     &
                    NLRES,NLBAND,NCONH,QPRNT,ICOVS,ISTAT)
      ENDIF
	CALL HPDEALLC(IPIWA,IERR,1)
	CALL HPDEALLC(IPIWC,IERR,1)
	CALL HPDEALLC(IPCF,IERR,1)
	CALL HPDEALLC(IPAP,IERR,1)
	CALL HPDEALLC(IPCP,IERR,1)
      IF(ISTAT.EQ.0) THEN
         CSTATUS= 'ABORT'
         GO TO 500
      ENDIF
!
!*******************************************************************
!
!_____EXTRACTION OF OBSERVED TO STATIONS
!
      NWCOO  = ((NUMREP*3*5+NWSECT-1)  / NWSECT) * NWSECT
      NWBOBS = ((MAXPLAC*12+NWSECT-1) / NWSECT) * NWSECT
      CALL HPALLOC(IPIST,NLRES*ITEMS*NWSECT,IERR,1)
      CALL HPALLOC(IPCOO,NWCOO,IERR,1)
      CALL HPALLOC(IPIM15,NUMREP,IERR,1)
      CALL HPALLOC(IPIDLL,4*NUMREP,IERR,1)
      CALL HPALLOC(IPIOBS,NWBOBS,IERR,1)
      CALL HPALLOC(IPTTRL,NITRL*NJTRL,IERR,1)
      CALL HPALLOC(IPZTRL,NITRL*NJTRL,IERR,1)
      CALL HPALLOC(IPMOT3,3*NUMREP,IERR,1)
      CALL HPALLOC(IPPUSD,3*NUMREP,IERR,1)
      CALL HPALLOC(IPOLA,NUMREP, IERR,1)
      CALL HPALLOC(IPOLO,NUMREP, IERR,1)
      CALL HPALLOC(IPEXT,NUMREP,IERR,1)
!
      IF (.NOT. QOASFC) THEN
        NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',                    &
                     CITRES(ITEMT))
        IER = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',                    &
                     CITRES(ITEMZ))
        IF(NUM .GE. 0 .AND. IER .GE. 0 ) THEN
          IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,                   &
                       IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,                     &
                       IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2,                  &
                       EXT3)
!
          NUM = FSTLIR(ZTRL,IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),                          &
                       LFCST,-1,' ',CITRES(ITEMZ))
          NUM = FSTLIR(TTRL,IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),                          &
                       LFCST,-1,' ',CITRES(ITEMT))
!
          CALL INTHOR1(TTRL,NITRL,NJTRL,IUTRL,IG1X,IG2X,                                &
                       IG3X,IG4X,.TRUE.,ISTAT)
          IF (ISTAT .EQ. 0) THEN
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
          CALL INTHOR1(ZTRL,NITRL,NJTRL,IUTRL,IG1X,IG2X,                                &
                       IG3X,IG4X,.TRUE.,ISTAT)
          IF (ISTAT .EQ. 0) THEN
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
        ELSE
          WRITE(6,*) ' OAFYL - CHAMPS D ESSAI DE GZ ET TT - PAS TROUVER'
          WRITE(6,*) '       - AUCUNE EXTRAPOLATION DE PNM OU PSFC     '
          WRITE(6,*) '       - QUAND TSFC MANQUE                       '
          CALL AFIX(TTRL,999999.,NITRL*NJTRL)
          CALL AFIX(ZTRL,999999.,NITRL*NJTRL)
          PRINT*,"AFIX: THE VALUE OF TTRL =", TTRL(1)
          PRINT*,"AFIX: THE VALUE OF ZTRL =", ZTRL(1)
        ENDIF
      ELSE
        NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',' ')
        IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,                     &
                     IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,                       &
                     IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2,                    &
                     EXT3)
        IF (CGRTYPX .EQ. 'Z' .OR. CGRTYPX .EQ. 'U') THEN
          IG1MIN = IG1X
          IG2MIN = IG2X
          IG3MIN = IG3X
          IG4MIN = IG4X
          IF (CGRTYPX .EQ. 'Z') THEN
            NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','^^')
          ELSE
            NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','^>')
          ENDIF
          IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,                   &
                       IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGTYPX,                      &
                       IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2,                  &
                       EXT3)
          DO III=1, ITEMS
            IF (CITRES(III) .NE. 'YY') CITREAD = CITRES(III)
          ENDDO
          NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',                  &
                       CITREAD)
          IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,                   &
                       IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,                     &
                       IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2,                  &
                       EXT3)
          IER = FSTOPI('MSGLVL',2,0)
          NUM = FSTLIR(TTRL,IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),                          &
                       LFCST,-1,' ',CNOMX)
          CALL IDEXTRAP(INDERV,TTRL,NIX,NJX,IDA,LNMX,OBSLA,OBSLO,                       &
                        EXTFLG,NUMREP,NSTNS,IUTRL,CGRTYPX,IG1X,IG2X,                    &
                        IG3X,IG4X)
          QOBRGN = .TRUE.
        ELSE
          CALL AFIX(TTRL,999999.,NITRL*NJTRL)
          CALL AFIX(ZTRL,999999.,NITRL*NJTRL)
          CALL AFIX(EXTFLG,0.,NUMREP)
          PRINT*,"AFIX: THE VALUE OF TTRL =", TTRL(1)
          PRINT*,"AFIX: THE VALUE OF ZTRL =", ZTRL(1)
          PRINT*,"AFIX: THE VALUE OF EXTFLG =", EXTFLG(1)
        ENDIF
      ENDIF
!
!_____CALCULER LE NIVEAU SUPERIEUR DE L HUMIDITE
!
      DO 175 LV = 1,NLRES
        IF(LVRES(LV).GE.LIMLVHU) NLEVHU = LV
  175 CONTINUE
!
!
      WRITE(6,*)' **********************************************'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' *       DEBUT DE LA PARTIE DECODAGE          *'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' **********************************************'
!
      IF(QOASFC) THEN
        CALL SFCEXT(IOBS,BCOORD,IM15,CMOT3,                                             &
                    NOEMAJ,D60KM,DGRW,PI,PJ,WIDTKM,LSTTYP,LSTREP,                       &
                    IDA,IDB,LNMX,IPOSIT,INDERV,ITEMP,                                   &
                    NREPTOT,NUMREP,MAXPLAC,NLRES,LVRES,LVSTA,NLSTA,                     &
                    NITRL,NJTRL,CITRES,                                                 &
                    IG1TRL,IG2TRL,IG3TRL,IG4TRL,CGRTMIN,IG1MIN,                         &
                    IDLL,XLIM,CDERSFC,CPOISFC,EXTFLG,ISTAT)
        IF (ISTAT .EQ. 0) THEN
          WRITE(6,*)' OAFYL -SFCEXT ERREUR '
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
      ENDIF
!
      IF (NREPTOT .EQ. 0) THEN
        WRITE(6,*)' OAFYL-*****PROBLEME DECODAGE DES DONNEES '
        WRITE(6,*)'       AUCUN RAPPORT NE PEUT ETRE DECODE  '
        IF (CITRES(ITEMH) .NE. 'SD') THEN
          CALL SENDMSG('OA','PROBLEME DECODAGE DES DONNEES',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 400
        ENDIF
      ENDIF
!
      CALL HPALLOC(IPIRES,NWBOBS,IERR,1)
      DO 180 I=1, NWBOBS
        IRES(I) = IOBS(I)
 180  CONTINUE
!
      WRITE(6,*)' **********************************************'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' *       FIN   DE LA PARTIE DECODAGE          *'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' **********************************************'
!
!
!*****************************************************************
!
!_____COMPUTE RESIDUALS
!
!
      WRITE(6,*)' **********************************************'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' *       DEBUT DE LA PARTIE CALCUL RESIDUS    *'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' **********************************************'
!
      IERREUR = 0
      IF (CITRES(ITEMT) .EQ. 'TM' .OR. CITRES(ITEMH) .EQ. 'SD' .OR.                     &
          CITRES(ITEMH) .EQ. 'UV' .OR. CITRES(ITEMH) .EQ. 'PR' .OR.                     &
          CITRES(ITEMH) .EQ. 'DM' .OR. CITRES(ITEMT) .EQ. 'BIAS' .OR.                   &
          CITRES(ITEMT) .EQ. 'SSSA') THEN
        CALL HPALLOC(IPFL,NITRL*NJTRL*2,IERR,1)
      ELSE
        CALL HPALLOC(IPFL,NITRL*NJTRL*5,IERR,1)
      ENDIF
!
      IR1 = FSTLIR(XLAT,IUTRL,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,                       &
                   'C','LA')
      IR2 = FSTLIR(XLON,IUTRL,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,                       &
                   'C','LO')
!
      IF (QOASFC .AND. QOBRGN) THEN
        CALL RSFCRES (IRES,IOBS,BCOORD,IUTRL,NUMREP,QNOTRL,ISTAT,                       &
                      XLON,NITRL,NJTRL)
      ELSE
        CALL RESIDE(IRES,IOBS,IBIAS,BCOORD,XLAT,XLON,FL,ROER,                           &
                    SOER,IUTRL,NPACK,NITRL,NJTRL,NUMREP,                                &
                    NLBAND,QNOTRL,LFCST,QBND,ISTAT)
      ENDIF
      IF (ISTAT .EQ. 0) THEN
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
      IF(QNOTRL) THEN
        CALL SENDMSG('OA','TRIAL FLD IS MISSING',1,CLOGKEY)
        CSTATUS= 'ABORT'
        GO TO 500
      ENDIF
!
      WRITE(6,*)' **********************************************'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' *         FIN DE LA PARTIE CALCUL RESIDUS    *'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' **********************************************'
!
!
      INITOT = NREPTOT
!
!
      WRITE(6,*)' **********************************************'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' *       DEBUT DE LA PARTIE SUPEROBS          *'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' **********************************************'
!
      ISTAT = -1
      IF(QOAALT) THEN
        CALL DOSUP(ITEMP,IM15,CMOT3,IDLL,                                               &
                   CSPUSD,IOBS,IRES,NOEMAJ,                                             &
                   BCOORD,LSTTYP,LSTREP,NUMREP,IPOSIT,MAXPLAC,                          &
                   INITOT,9,19,IDA,IDB,LNMX,QOAALT,                                     &
                   QOASFC,CPOIALT,QOBGLB,QOBRGN,ISTAT)
        IF(ISTAT.EQ.0) THEN
          CALL SENDMSG('OA','PROBLEME DANS DOSUP ',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
!
        CALL DOSUP(ITEMP,IM15,CMOT3,IDLL,                                               &
                   CSPUSD,IOBS,IRES,NOEMAJ,                                             &
                   BCOORD,LSTTYP,LSTREP,NUMREP,IPOSIT,MAXPLAC,                          &
                   INITOT,5,6,IDA,IDB,LNMX,QOAALT,                                      &
                   QOASFC,CPOIALT,QOBGLB,QOBRGN,ISTAT)
        IF(ISTAT.EQ.0) THEN
          CALL SENDMSG('OA','PROBLEME DANS DOSUP ',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
      ENDIF
!
      IF (CITRES(ITEMT) .EQ. 'TM') THEN
        CALL DOSUP(ITEMP,IM15,CMOT3,IDLL,                                               &
                   CSPUSD,IOBS,IRES,NOEMAJ,                                             &
                   BCOORD,LSTTYP,LSTREP,NUMREP,IPOSIT,MAXPLAC,                          &
                   INITOT,12,13,IDA,IDB,LNMX,QOAALT,                                    &
                   QOASFC,CPOISFC,QOBGLB,QOBRGN,ISTAT)
        IF (ISTAT .EQ. 0) THEN
          CALL SENDMSG('OA','PROBLEM WITH DOSUP ',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
        CALL DOSUP(ITEMP,IM15,CMOT3,IDLL,                                               &
                   CSPUSD,IOBS,IRES,NOEMAJ,                                             &
                   BCOORD,LSTTYP,LSTREP,NUMREP,IPOSIT,MAXPLAC,                          &
                   INITOT,5,6,IDA,IDB,LNMX,QOAALT,                                      &
                   QOASFC,CPOISFC,QOBGLB,QOBRGN,ISTAT)
        IF (ISTAT .EQ. 0) THEN
          CALL SENDMSG('OA','PROBLEM WITH DOSUP ',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
        CALL DOSUP(ITEMP,IM15,CMOT3,IDLL,                                               &
                   CSPUSD,IOBS,IRES,NOEMAJ,                                             &
                   BCOORD,LSTTYP,LSTREP,NUMREP,IPOSIT,MAXPLAC,                          &
                   INITOT,8,19,IDA,IDB,LNMX,QOAALT,                                     &
                   QOASFC,CPOISFC,QOBGLB,QOBRGN,ISTAT)
        IF (ISTAT .EQ. 0) THEN
          CALL SENDMSG('OA','PROBLEM WITH DOSUP ',1,CLOGKEY)
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
      ENDIF
!
!
      WRITE(6,*)' **********************************************'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' *         FIN DE LA PARTIE SUPEROBS          *'
      WRITE(6,*)' *                                            *'
      WRITE(6,*)' **********************************************'
!
      CALL LINKOB(IOBS,IRES,IM15,BCOORD,                                                &
                  NOEMAJ,LSTREP,LSTTYP,LVRES,NLRES,WIDTKM,                              &
                  CMOT3,NUMREP,IDLL,DGRW,D60KM,PI,PJ,NREPTOT)
!
!_____FAIRE LE LIEN ENTRE LE FICHIER PIVOT ET LE FICHIER DE SORTIE
!
      ISTAT = -1
      CALL LINKBRP(IDA,LNMX,CMOT3,IDLL,                                                 &
                  NREPTOT,ITEMP,IOUTDER,ISTAT)
!
      IF(ISTAT.EQ.0) THEN
        CALL SENDMSG('OA','PROBLEME DANS LINKBRP ',2,CLOGKEY)
        WRITE(6,*)' OAFYL - VA AFFECTER LE PROGRAMME OAREJ. '
        WRITE(6,*)'         LES MARQUEURS DE REJET NE SERONT PAS '
        WRITE(6,*)'         TOUS PRESENTS SUR LE FICHIER DE SORTIE '
        CSTATUS = 'ANORMAL'
      ENDIF
!
!_____WRITE MAJOR GRID (P.S.)
!
      ISMAJ = 2
      NSMAJ = (NMAJ*NMAJ*3*3+NWSECT-1)/NWSECT
      CALL WRITDA(IUOR,NOEMAJ,NSMAJ,ISMAJ)
      CALL CHECDA(IUOR)
!
!_____WRITE MINOR GRID (GAUSSIAN)
!
      ISMIN = 2 + NSMAJ
      NSMIN = (N1MIN*N2MIN*3*3 + NWSECT -1)/NWSECT
      CALL WRITDA(IUOR,NOEMIN,NSMIN,ISMIN)
      CALL CHECDA(IUOR)
      ISCOO = ISMIN + NSMIN
      NSCOO = JMAX0(1, (NREPTOT*3*5 + NWSECT - 1)/NWSECT )
!
!_____WRITE STATION COORDINATES
!
      CALL WRITDA(IUOR,BCOORD,NSCOO,ISCOO)
      CALL CHECDA(IUOR)
      ISOBS = ISCOO + NSCOO
      NWBOBS = (IPOSIT - 1) * 12
      NSOBS = (NWBOBS + NWSECT - 1)/NWSECT
!
!_____WRITE OBSERVATIONS
!
      CALL WRITDA(IUOR,IOBS,NSOBS,ISOBS)
      CALL CHECDA(IUOR)
!
!_____WRITE RESIDUALS
!
      ISRES = ISOBS + NSOBS
      NSRES = NSOBS
      CALL WRITDA(IUOR,IRES,NSRES,ISRES)
 
      CALL CHECDA(IUOR)
!
!_____INITIALIZE IOBS TO ZERO
!
      DO 190 I=1,NWBOBS
        IOBS(I) = 0
  190 CONTINUE
!
!_____RESERVE SECTORS FOR OACHK
!
      ISCHK = ISRES + NSRES
      NSCHK = NSOBS
!
      CALL WRITDA(IUOR,IOBS,NSCHK,ISCHK)
      CALL CHECDA(IUOR)
!
!_____RESERVE SECTORS FOR OAVER
!
      ISVER = ISCHK + NSCHK
      NSVER = NSOBS
!
      CALL WRITDA(IUOR,IOBS,NSVER,ISVER)
      CALL CHECDA(IUOR)
!
!_____INTERPOLER LES FACTEURS D AMPLIFICATION DES ERREURS DE
!     PREVISION AUX STATIONS
!
      NSEMOD = JMAX0(1, (NREPTOT*2 + NWSECT -1)/NWSECT )
      ISEMOD = ISVER + NSVER
!
      CALL HPALLOC(IPEMOD,NSEMOD*NWSECT,IERR,1)
!
!_____INITIALISER LES FACTEURS A 1
!
      CALL AFIX(EMOD,1.0,NSEMOD*NWSECT)
      PRINT*,"AFIX: THE VALUE OF EMOD =", EMOD(1)
!
      NOEMIN(1)  = 99999
      NOEMIN(2)  = 99999
      NOEMIN(3)  = 99999
!
!_____BOUCLE SUR LE NOMBRE DE FACTEURS (2)
!
      DO 220 N=1,2
        J = 1 + (N-1) * NREPTOT
        IF (QOASFC .AND. QOBRGN) THEN
          CALL FACREG(EMOD(J),BCOORD,NREPTOT,CNMEMOD(N),IUTRL)
        ELSE
          IREC = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ',                          &
                                                       CNMEMOD(N))
          IF (IREC .LT. 0) THEN     ! FACTEUR ABSENT
            WRITE(6,630) CNMEMOD(N)
            WRITE(6,640) CNMEMOD(N)
            GO TO 220
          ENDIF
!
          IER = FSTPRM(IREC,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,                  &
                       IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,                     &
                       IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2,                  &
                       EXT3)
          IF (CGRTMIN.NE.CGRTYPX .OR. IG1MIN.NE.IG1X .OR. IG2MIN.NE.IG2X                &
              .OR. IG3MIN.NE.IG3X .OR. IG4MIN.NE.IG4X) THEN
            WRITE(6,650) CGRTYPX,CNMEMOD(N),CGRTMIN,IG1X,IG1MIN
            WRITE(6,640) CNMEMOD(N)
            GO TO 220
          ELSE     ! COMPATIBLE
            WRITE(6,660) CNMEMOD(N)
            CALL HPALLOC(IPFACP,NIX*NJX*NKX,IERR,1)
            IREC = FSTLIR(FACP,IUTRL,NIX,NJX,NKX,IDATX,CETIKX,                          &
                          IP1X,IP2X,IP3X,CTPVARX,CNOMX)
            CALL INTEMOD(EMOD(J),NREPTOT,FACP,NIX,NJX,                                  &
                         NOEMAJ,NMAJ,NOEMIN,BCOORD,                                     &
                         CGRTYPX,IG1X,IG2X,IG3X,IG4X,IUTRL,                             &
                         N1MIN,N2MIN,ISTAT)
            IF (ISTAT .EQ. 0) THEN
               CSTATUS = 'ABORT'
               GO TO 220
            ENDIF
            CALL HPDEALLC(IPFACP,IERR,1)
          ENDIF
        ENDIF
  220 CONTINUE
!
!_____ECRIRE LE FACTEUR D AMPLIFICATION SUR LE FICHIER
!
      CALL WRITDA(IUOR,EMOD,NSEMOD,ISEMOD)
      CALL CHECDA(IUOR)
!
!_____RE-WRITE LABEL
!
  400 CALL WRITLBL(IUOR)
!
!******************************************************************
!
!_____END OF JOB, CLOSE ALL FILES
!
      GO TO 500
  490 WRITE(6,*) ' DE OAFYL- AUCUNE STATS - AVORTER'
  500 CONTINUE
      IER = FSTFRM(IUTRL)
      IER = FSTFRM(ICOVM)
      IER = MRFCLS(INDERV)
      IER = MRFCLS(IOUTDER)
      IER = MRFCLS(ITEMP)
      CALL CLOSDA(IUOR)
      CLOSE(ICOVS)
!
      JUNK = EXFIN('OAFYL',CSTATUS,'UPAIR-OA')
      IER = FCLOS(6)
      IER = FCLOS(66)
      IF(CSTATUS.EQ.'ABORT')CALL ABORT
!
      STOP
  601 FORMAT(1X,'DERIVATE DATE STAMP = ',I10,5X,                                        &
            'RUN STAMP = ',I10)
  610 FORMAT ('1BEGIN OBJECTIVE ANALYSIS USING DATA VALID AT ',5A4,                     &
              ' WITH DATA CUTOFF TIME OF +',I5,3X,'HOURS',                              &
              I5,3X,'MINUTES')
  630 FORMAT('0','FACTEUR D AMPLIFICATION ',A4,' N EST PAS SUR LE ',                    &
             'FICHIER')
  640 FORMAT(' FACTEUR ',A4,' = 1')
  650 FORMAT('GRID TYPE ',A1,' OF FAC ',A4,' IS NOT THE SAME',                          &
             ' AS TYPE ',A1,' EXPECTED. IG1=',I6,' INSTEAD OF ',I6)
  660 FORMAT(' FACTEUR D AMPLIFICATION ',A4,' LU DU FICHIER')
!
      END
