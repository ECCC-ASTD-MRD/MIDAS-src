      PROGRAM TDEEP
!
      IMPLICIT NONE
!
!AUTHOR   - B. BRASNETT -  JULY 92
!
!REVISED:   B. BRASNETT - JUNE 1998  YEAR 2000 COMPATIBILITY
!
!PURPOSE  - COMPUTES THE DEEP SOIL TEMPERATURE USING THE
!           FORMULA: NEW TP = 0.80*OLD TP + 0.20* CURRENT TS
!
       CHARACTER *78 CLIST(5), DEF1(5), DEF2(5)
       DATA CLIST/   'L',  'IMTS.',   'AMOAS.',     'ETIK', 'DATE'/
       DATA DEF1 /'$OUT', 'tape71',   'tape70', 'TP FM TS', 'G618'/
       DATA DEF2 /'$OUT', 'tape71',   'tape70', 'TP FM TS', 'NON'/
!
!ARGUMENTS-
!           L      - LINE PRINTER OUTPUT                      (OUTPUT)
!           IMTS   - FILE CONTAINING THE LATEST TS ANALYSIS   (RND)
!           AMOAS  - FILE CONTAINING DEEP SOIL TEMPERATURE
!                    ANALYSES                                 (RND)
!           ETIK   - ETIKET TO BE WRITTEN WITH THE DEEP SOIL
!                    TEMPERATURE ANALYSIS
!           DATE   - CMC DATE STAMP
!
!MODULES  -
        INTEGER EXDB,EXFIN,FNOM,FSTFRM,FSTOUV,FSTINF,FSTPRM
        INTEGER FSTLIR,FSTECR,FSTSUI,FSTEFF,STAT
        EXTERNAL CCARD,EXDB,EXFIN,FNOM,FSTFRM,ABORT,DIFDATR
        EXTERNAL FSTOUV,FSTINF,FSTPRM,FSTEFF
        EXTERNAL FSTLIR,FSTECR,FSTSUI,DATMGP
        EXTERNAL HPALLOC,HPDEALLC,NEWDATE
!
!*
!-----------------------------------------------------------------------
!
      include "oalib.cdk90"
      INTEGER DAYOFWK,DATE,MONTH,HOUR,RUN,YEAR,J,K
      INTEGER IUOAS,IUTS
      INTEGER JUNK,IER,NPOSIT,ISTAMP,IP1,IP2,IP3,IREC,NIA,NJA,NKA,NTOT
      INTEGER NI,NJ,NK,NPAS,DEET,IDATE,NBITS,DATYP,IG1,IG2,IG3,IG4
      INTEGER SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3,DATYPR,NPACK,IERR
      INTEGER NHRS,I,ADATE,ADEET,ANPAS,ANBITS,ADATYP,IG1A,IG2A,IG3A,IG4A
      INTEGER IRECTMP,DATEMP,IP3TS,KHEM,VDIR,NLAT,NLATH,NLONG
      INTEGER TOT,IG3TS,IG4TS,KSYM,NIO,NJO,NKO,I0,J0,LL,MM
      INTEGER RDATTS,RTIMTS,RDATTP,RTIMTP
      INTEGER PDATE(14)
      REAL    WEIGHT
      REAL *8 XNHRS
      REAL    CF(4)
      REAL    LA(1),LO(1),WRK1(1),WRK2(1),ANAL(1),SNO(1)
      REAL    NEWTP(1),OLDTP(1)
      CHARACTER *12 CETIK,CETIKA,CETIKET
      CHARACTER *8 CSTATUS
      CHARACTER *10 CHARDAT
      CHARACTER *1 CTYP,CGTP,CTYPA,CGTPA,CTSGTYP
      CHARACTER *4 CNAME,CSEARCH
      POINTER (IPLA,LA)
      POINTER (IPLO,LO)
      POINTER (IPWRK1,WRK1)
      POINTER (IPWRK2,WRK2)
      POINTER (IPANAL,ANAL)
      POINTER (IPSNO,SNO)
      POINTER (IPNEWT,NEWTP)
      POINTER (IPOLDT,OLDTP)
      DATA CF /0.25, -0.25, 0.25, -0.25/
      DATA I0, J0, DATYPR, NPACK, KSYM, WEIGHT /1, 1, 1, -16, 0, 0.20/
      DATA IUOAS,IUTS / 70, 71/
!
      NPOSIT = 1
      CALL CCARD(CLIST,DEF1,DEF2,5,NPOSIT)
!
      ISTAMP = EXDB('sfc.tdeep',VERSION,DEF2(5)(1:8))
      READ(DEF2(5),*,IOSTAT=STAT) ISTAMP

      IER = FNOM(IUTS,DEF2(2),'RND',0)
      IER = FNOM(IUOAS,DEF2(3),'RND',0)
!
      CSTATUS='OK'
!
!_____OPEN STANDARD FILES
!
      IER = FSTOUV(IUTS,'RND')
      WRITE(6,600) IER,DEF2(2)
      IER = FSTOUV(IUOAS,'RND')
      WRITE(6,600) IER,DEF2(3)
!
!_____RECOVER DESIRED ETIKET
!
      READ(DEF2(4),'(A12)') CETIKET
!
!_____FIND THE MOST RECENT SURFACE TEMPERATURE ANALYSIS
!
      IREC = FSTINF(IUTS,NI,NJ,NK,-1,' ',-1,-1,-1,'A','TS')
      IF (IREC .LT. 0) THEN
        WRITE(6,610)DEF2(2)
 610    FORMAT(' TS FIELD NOT FOUND IN FILE ',A78)
        CSTATUS = 'ABORT'
      ELSE
        IER = FSTPRM(IREC,IDATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1,IP2,                 &
                     IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,IG3,IG4,SWA,LNG,                 &
                     DLTF,UBC,EXT1,EXT2,EXT3)
        IP3TS = IP3
!
!_______NOW WRITE AN INFORMATIVE MESSAGE AND READ THE SURFACE TEMPERATURE
!       ANALYSIS
!
        CALL NEWDATE(IDATE,RDATTS,RTIMTS,-3)
        YEAR = RDATTS/10000
        HOUR = RTIMTS/10000
        PDATE(14) = IDATE
        CALL DATMGP(PDATE)
        WRITE(6,620)PDATE(7),PDATE(8),PDATE(9),YEAR,HOUR
 620    FORMAT('-CALCULATING DEEP SOIL TEMPERATURE FOR',3A4,                            &
               ', ',I4,', ',I4.4,'GMT.')
        CALL HPALLOC(IPANAL,NI*NJ,IERR,1)
        CALL HPALLOC(IPWRK1,NI*NJ,IERR,1)
        CALL HPALLOC(IPWRK2,NI*NJ,IERR,1)
        IER = FSTLIR(ANAL,IUTS,NI,NJ,NK,IDATE,CETIK,IP1,IP2,IP3,CTYP,                   &
                     CNAME)
        IF (CGTP .EQ. 'G') THEN
!
!_________GET THE LATITUDES AND LONGITUDES OF THE SURFACE TEMP'S GLOBAL
!         GAUSSIAN GRID
!
          KHEM = IG1
          VDIR = IG2
          NLAT = NJ
          NLATH = NJ/2
          NLONG = NI
          CTSGTYP = CGTP
          IG3TS = IG3
          IG4TS = IG4
          CALL HPALLOC(IPLA,NI*NJ,IERR,1)
          CALL HPALLOC(IPLO,NI*NJ,IERR,1)
          CALL GRGG(LA,LO,NI,NLAT,WRK1,KHEM)
          ! Ensure TOT equals number of gridpoints (NI*NJ) — was missing
          TOT = NI * NJ          
!
          DO 30 I=1, TOT
              WRK2(I) = ANAL(I)
 30       CONTINUE
          CALL HPDEALLC(IPWRK1,IERR,1)
          CALL HPDEALLC(IPLA,IERR,1)
          CALL HPDEALLC(IPLO,IERR,1)
!
!_________NOW LOOK FOR THE LATEST DEEP SOIL TEMPERATURE ANALYSIS
!
          IREC = FSTINF(IUOAS,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','TP')
          IF (IREC .LT. 0) THEN
            WRITE(6,630) DEF2(2)
 630        FORMAT(' TP FIELD NOT FOUND IN FILE ',A78)
            WRITE(6,695)
            IER = FSTECR(ANAL,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                      &
                         NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                     &
                         IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
          ELSE
            IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
                       ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                     &
                         IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
                         EXT2,EXT3)
 40         CONTINUE
            IRECTMP = FSTSUI(IUOAS,NIA,NJA,NKA)
            IF (IRECTMP .GE. 0) THEN
              IER = FSTPRM(IRECTMP,DATEMP,ADEET,ANPAS,NIA,NJA,NKA,                      &
                           ANBITS,ADATYP,IP1,IP2,IP3,CTYPA,CNAME,                       &
                           CETIKA,CGTPA,IG1A,IG2A,IG3A,IG4A,SWA,LNG,                    &
                           DLTF,UBC,EXT1,EXT2,EXT3)
              CALL DIFDATR(ADATE,DATEMP,XNHRS)
              NHRS = NINT(XNHRS)
              IF (NHRS .LT. 0) THEN
                IREC = IRECTMP
                ADATE = DATEMP
              ENDIF
              GO TO 40
            ENDIF
            IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
                         ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                   &
                         IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
                         EXT2,EXT3)
!
!___________CHECK TO SEE IF GRIDS MATCH
!
            IF (CGTPA .EQ. CTSGTYP .AND. IG1A .EQ. KHEM  .AND.                          &
                 IG2A .EQ. VDIR    .AND. IG3A .EQ. IG3TS .AND.                          &
                 IG4A .EQ. IG4TS   .AND.  NIA .EQ. NLONG .AND.                          &
                  NJA .EQ. NLAT)       THEN
!
!_____________CHECK TO SEE IF THIS SURFACE TEMPERATURE FIELD HAS ALREADY
!             BEEN ADDED TO THE DEEP SOIL TEMPERATURE FIELD.
!             IF IT HAS, DO NOT ADD IT.
!
              CALL DIFDATR(IDATE,ADATE,XNHRS)
              NHRS = NINT(XNHRS)
              WRITE(6,640) NHRS
 640          FORMAT(' THE DATE OF THE MOST RECENT TS ANALYSIS ',                       &
                     'DIFFERS FROM THE DATE OF',/,' THE MOST RECENT ',                  &
                     'TP ANALYSIS BY',I3,' HOURS.')
              IF (NHRS .LE. 0) THEN
                CALL NEWDATE(IDATE,RDATTS,RTIMTS,-3)
                CALL NEWDATE(ADATE,RDATTP,RTIMTP,-3)
                RDATTS = RDATTS*100 + RTIMTS/1000000
                RDATTP = RDATTP*100 + RTIMTP/1000000
                WRITE(6,650)RDATTS,RDATTP
 650            FORMAT(' FIELD APPEARS TO HAVE BEEN ADDED ONCE ',                       &
                        'ALREADY.'/,' TS DATE=',I10,', TP DATE=',I10)
              ELSE
                NTOT = NI*NJ*NK
                CALL HPALLOC(IPOLDT,NTOT,IERR,1)
                CALL HPALLOC(IPNEWT,NTOT,IERR,1)
                IER = FSTLIR(OLDTP,IUOAS,NI,NJ,NK,ADATE,CETIKA,IP1,                     &
                             IP2,IP3,'A','TP')
                DO 50 I=1,NTOT
                  NEWTP(I) = (1. - WEIGHT)*OLDTP(I) + WEIGHT*ANAL(I)
 50             CONTINUE
!
!_______________ERASE (OLD) TP ANALYSIS HAVING THE SAME IP1,IP2, AND IP3
!               ATTRIBUTES BUT NOT NECESSARILY THE SAME ETIKET OR
!               RESOLUTION
!
                IREC = FSTINF(IUOAS,NIO,NJO,NKO,-1,' ',IP1,IP2,IP3TS,                   &
                              'A','TP')
                IF (IREC .GE. 0) IER = FSTEFF(IREC)
                IER = FSTECR(NEWTP,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                 &
                             NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                 &
                             IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
                CALL HPDEALLC(IPOLDT,IERR,1)
                CALL HPDEALLC(IPNEWT,IERR,1)
              ENDIF
            ELSE
              WRITE(6,660)CGTPA,IG1A,IG2A,IG3A,IG4A,NIA,NJA,NKA
 660          FORMAT(' TP NOT ON THE SAME GRID AS TS. ABORTING.',/,                     &
                     ' CGTPTP=',A1,', IG1TP=',I5,', IG2TP=',I5,                         &
                     ', IG3TP=',I5,', IG4TP=',I5,', NITP=',I4,                          &
                     ', NJTP=',I4,', NKTP=',I4)
              CSTATUS = 'ABORT'
            ENDIF
          ENDIF
        ELSEIF (CGTP .EQ. 'Z') THEN
          NTOT = NI*NJ
!
!_________REGIONAL MODE
!
          CSEARCH = '>>'
          IREC = FSTINF(IUOAS,I,J,K,-1,' ',-1,-1,-1,' ',CSEARCH)
          IF (IREC .LT. 0) THEN
            WRITE(6,670) CSEARCH,IUOAS
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
          IF (I .NE. NI) THEN
            WRITE(6,680) CSEARCH,I,NI
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
          LL = I
          CSEARCH = '^^'
          IREC = FSTINF(IUOAS,I,J,K,-1,' ',-1,-1,-1,' ',CSEARCH)
          IF (IREC .LT. 0) THEN
            WRITE(6,670) CSEARCH,IUOAS
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
          IF (J .NE. NJ) THEN
            WRITE(6,680) CSEARCH,J,NJ
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
          MM = J
!
          DO 70 I=1, NTOT
              WRK2(I) = ANAL(I)
 70       CONTINUE
          CALL HPDEALLC(IPWRK1,IERR,1)
!
!_________NOW LOOK FOR THE LATEST DEEP SOIL TEMPERATURE ANALYSIS
!
          IREC = FSTINF(IUOAS,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','TP')
          IF (IREC .LT. 0) THEN
            WRITE(6,630) DEF2(2)
            WRITE(6,695)
            IER = FSTECR(ANAL,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                      &
                         NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                     &
                         IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
          ELSE
            IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
                       ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                     &
                         IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
                         EXT2,EXT3)
 80         CONTINUE
            IRECTMP = FSTSUI(IUOAS,NIA,NJA,NKA)
            IF (IRECTMP .GE. 0) THEN
              IER = FSTPRM(IRECTMP,DATEMP,ADEET,ANPAS,NIA,NJA,NKA,                      &
                           ANBITS,ADATYP,IP1,IP2,IP3,CTYPA,CNAME,                       &
                           CETIKA,CGTPA,IG1A,IG2A,IG3A,IG4A,SWA,LNG,                    &
                           DLTF,UBC,EXT1,EXT2,EXT3)
              CALL DIFDATR(ADATE,DATEMP,XNHRS)
              NHRS = NINT(XNHRS)
              IF (NHRS .LT. 0) THEN
                IREC = IRECTMP
                ADATE = DATEMP
              ENDIF
              GO TO 80
            ENDIF
            IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
                         ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                   &
                         IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
                         EXT2,EXT3)
!
!___________CHECK TO SEE IF GRIDS MATCH
!
            IF (CGTPA .EQ. CGTP .AND. IG1A .EQ. IG1 .AND. IG2A .EQ. IG2                 &
                                .AND. IG3A .EQ. IG3 .AND. IG4A .EQ. IG4                 &
              .AND. NIA .EQ. NI .AND. NJA .EQ. NJ) THEN
!
!_____________CHECK TO SEE IF THIS SURFACE TEMPERATURE FIELD HAS ALREADY
!             BEEN ADDED TO THE DEEP SOIL TEMPERATURE FIELD.
!             IF IT HAS, DO NOT ADD IT.
!
              CALL DIFDATR(IDATE,ADATE,XNHRS)
              NHRS = NINT(XNHRS)
              WRITE(6,640) NHRS
              IF (NHRS .LE. 0) THEN
                CALL NEWDATE(IDATE,RDATTS,RTIMTS,-3)
                CALL NEWDATE(ADATE,RDATTP,RTIMTP,-3)
                RDATTS = RDATTS*100 + RTIMTS/1000000
                RDATTP = RDATTP*100 + RTIMTP/1000000
                WRITE(6,650)RDATTS,RDATTP
              ELSE
                CALL HPALLOC(IPNEWT,NTOT,IERR,1)
                CALL HPALLOC(IPOLDT,NTOT,IERR,1)
                IER = FSTLIR(OLDTP,IUOAS,NIA,NJA,NKA,ADATE,CETIKA,IP1,                  &
                             IP2,IP3,'A','TP')
                DO 90 I=1,NTOT
                  NEWTP(I) = (1. - WEIGHT)*OLDTP(I) + WEIGHT*ANAL(I)
 90             CONTINUE
                CALL HPDEALLC(IPOLDT,IERR,1)
!
!_______________ERASE (OLD) TP ANALYSIS HAVING THE SAME IP1,IP2, AND IP3
!               ATTRIBUTES BUT NOT NECESSARILY THE SAME ETIKET OR
!               RESOLUTION
!
                IREC = FSTINF(IUOAS,NIO,NJO,NKO,-1,' ',IP1,IP2,IP3TS,                   &
                              'A','TP')
                IF (IREC .GE. 0) IER = FSTEFF(IREC)
                IER = FSTECR(NEWTP,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                 &
                             NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                 &
                             IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
                CALL HPDEALLC(IPNEWT,IERR,1)
              ENDIF
            ELSE
              WRITE(6,660)CGTPA,IG1A,IG2A,IG3A,IG4A,NIA,NJA,NKA
              CSTATUS = 'ABORT'
            ENDIF
          ENDIF
        ENDIF
        CALL HPDEALLC(IPANAL,IERR,1)
        CALL HPDEALLC(IPWRK2,IERR,1)
      ENDIF
!
!___CLOSE ALL STANDARD FILES
!
 500  CONTINUE
      IER = FSTFRM (IUOAS)
      IER = FSTFRM (IUTS)
!
      JUNK = EXFIN('TDEEP',CSTATUS,'SURF-OA')
      IF(CSTATUS.EQ.'ABORT')CALL ABORT
      STOP
 600  FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',A78)
 670  FORMAT(' RECORD ',A4,' NOT FOUND ON FILE NUMBER',I4)
 680  FORMAT(' DIMENSION OF RECORD ',A4,' INCONSISTENT WITH DIMENSION',                 &
             ' OF TS FIELD.')
 695  FORMAT(' WRITING THE CURRENT SURFACE TEMPERATURE ANALYSIS AS THE',                &
             ' NEW DEEP SOIL TEMPERATURE ANALYSIS')
      END
