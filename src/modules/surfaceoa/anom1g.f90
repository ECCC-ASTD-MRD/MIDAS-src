!**PROGRAM ANOM1G -
!
      PROGRAM ANOM1G
      IMPLICIT NONE
!
!AUTHOR   - B. BRASNETT -  MAR. 94
!
!PURPOSE - MANIPULATES THE FIRST GUESS FIELD (PREVIOUS ANALYSIS)
!          ALSO, COMPUTES THE FORECAST ERROR AMPLIFICATION FACTOR
!
!REVISED - OCTOBER, 1994 - BACKGROUND ERROR AMPLIFICATION FACTOR
!                          MADE EQUAL TO THE SQUARE ROOT OF THE
!                          STANDARD DEVIATION OF THE CLIMATOLOGICAL
!                          MEAN (FROM U.S. NAVY MARINE CLIMATIC ATLAS
!                          OF THE WORLD)
!        - JUNE, 1998 - YEAR 2000 COMPATIBILITY
!        - FEB, 2009 - BACKGROUND ERROR MADE EQUAL TO SEASONAL
!                      AVERAGES OF THE ANALYSIS ERROR
!
       CHARACTER *120 CLIST(7), DEF1(7), DEF2(7)
       DATA CLIST/'L'    ,'IMTRIL','OMBACK',  'OMFD', 'OMVARF',                         &
                 'IMSTDD','DATE'/
       DATA DEF1 /'$OUT' ,'tape72','tape73','tape74', 'tape76',                         &
                 'tape77','G600'/
       DATA DEF2 /'$OUT' ,'tape72','tape73','tape74', 'tape76',                         &
                 'tape77','G600'/
!
!ARGUMENTS-
!       L      - SORTIE SUR IMPRIMANTE                         (OUTPUT)
!       IMTRIL - PREVIOUS SST ANALYSIS                            (RND)
!       OMBACK - MODIFIED VERSION OF PREVIOUS SST ANAL (BACKGOUND)(RND)
!       OMFD   - BACKGROUND ERROR AMPLIFICATION FACTOR            (RND)
!       OMVARF - BACKGROUND VARIANCE AMPLIFICATION FACTOR         (RND)
!       IMSTDD - FILE OF 12 STANDARD DEVIATIONS OF THE CLIMATOLOGICAL
!                MEAN                                             (RND)
!       DATE   - OPERATIONAL RUN DATE STAMP
!
      include "oalib.cdk90"
!
!MODULES  -
      INTEGER EXDB,EXFIN,FNOM,FSTLIR,FSTOUV,FSTINF,FSTPRM,FSTECR,FSTVOI
      INTEGER FSTFRM,FSTEFF,EZQKDEF,EZDEFSET,EZSINT,EZSETOPT,FSTLUK
      EXTERNAL CCARD,EXDB,EXFIN,FNOM,ABORT,FCLOS
      EXTERNAL FSTOUV,FSTPRM,FSTECR,FSTFRM,HPALLOC,HPDEALLC
      EXTERNAL FSTINF,FSTLIR,GGFILN,FSTEFF,FSTLUK
      EXTERNAL JDATEC,NEWDATE,EZQKDEF,EZDEFSET,EZSINT,EXSETOPT,FSTVOI
!
!*
!-----------------------------------------------------------------------
!
      INTEGER IUTRIL,IUBGND,IUFD,IUVARF,IUSTDD,STAT
      INTEGER JUNK,IER,NPOSIT,NI,NJ,NK,IREC,KHEM,ILATH,J,OTHER
      INTEGER NPAS,NIX,NJX,NKX,NLAT,NKNIV,Y2,M2,JNOW,JNEIG,NUMDAYS
      INTEGER IG1,IG2,IG3,IG4,IP1,IP2,IP3,NIC,NJC,NKC,IG1C,IG2C,IG3C
      INTEGER IG4C,NIQ,NJQ,NKQ,NBITS,MONTH,DATE,YEAR,HOUR
      INTEGER NTRUNC,NPACK,NONDES,I,DIM,IRECN,IERR,CTIME,CVALID
      INTEGER KSYM,ISTAMP,IE,LEVEL,SVALID,STIME,TOTPTS,MON_IP3
      INTEGER DATYP,EXT1,EXT2,EXT3,SWA,UBC,LNG,DLTF,ITEMT,NLATG,TIME
      INTEGER GDERR,GDCLIM,ISET,NPTSGG,GDTRIL,INDEX,NINDEX
      INTEGER JFEB,JMAY,JAUG,JNOV
      REAL    FA,MINERR,MAXERR,WGHTN,WGHTHIS,INCR
      CHARACTER *12 CETIKA,CETIK
      CHARACTER *8 CSTATUS
      CHARACTER *4 CNOMX,CNOM
      CHARACTER *1 CTYPV,CGRTYP,CTYP,CGRTPC
      CHARACTER *9 CMONTHS(12)
      LOGICAL QFILT
      REAL    ERR(1),FAC(1),TRIL(1),BGND(1),WRK(1),XTND(1)
      REAL    THIS(1),NEIG(1),AVG(1),FDINT(1),AY(1),AX(1)
      POINTER (IPNEIG,NEIG)
      POINTER (IPAVG,AVG)
      POINTER (IPTHIS,THIS)
      POINTER (IPTRIL,TRIL)
      POINTER (IPBGND,BGND)
      POINTER (IPFDINT,FDINT)
      POINTER (IPIWRK,WRK)
      POINTER (IPIAY,AY)
      POINTER (IPIAX,AX)
      POINTER (IPXTD,XTND)
      DATA NPACK, NTRUNC, NKNIV, ITEMT /-16, 2, 1, 4/
      DATA IUTRIL,IUBGND,IUFD,IUVARF,IUSTDD                                             &
          /    72,    73,  74,    76,    77/
      DATA CMONTHS /'JANUARY'  , 'FEBRUARY', 'MARCH'   , 'APRIL',                       &
                    'MAY'      , 'JUNE'    , 'JULY'    , 'AUGUST',                      &
                    'SEPTEMBER', 'OCTOBER' , 'NOVEMBER', 'DECEMBER'/
!
      KSYM = 1
      NPOSIT = 1
      CALL CCARD(CLIST,DEF1,DEF2,7,NPOSIT)
!
      IER = FNOM(6,DEF2(1),'SEQ',0)
      IER = FNOM(IUTRIL,DEF2(2),'RND',0)
      IER = FNOM(IUBGND,DEF2(3),'RND',0)
      IER = FNOM(IUFD,DEF2(4),'RND',0)
      IER = FNOM(IUVARF,DEF2(5),'RND',0)
      IER = FNOM(IUSTDD,DEF2(6),'STD+RND+R/O',0)
!
      ISTAMP = EXDB('sfc.anom1g',VERSION,DEF2(7)(1:8))
      READ(DEF2(7),*,IOSTAT=STAT) ISTAMP
      CALL NEWDATE(ISTAMP,DATE,TIME,-3)
      YEAR = DATE/10000
      MONTH = (DATE - YEAR*10000)/100
      DATE = DATE - YEAR*10000 - MONTH*100
      HOUR = TIME/1000000
      CSTATUS='OK'
      WRITE(6,600)CMONTHS(MONTH),DATE,YEAR,HOUR
 600  FORMAT(' PREPARING SST FIRST GUESS FIELD FOR ',A9,I3,', ',                        &
             I4,' AT ',I2.2,'00TU')
!
!___OUVERTURE DES FICHIERS
!
      IER = FSTOUV(IUTRIL,'RND')
      WRITE(6,630) IER,DEF2(2)
      IER = FSTOUV(IUBGND,'RND')
      WRITE(6,630) IER,DEF2(3)
      IER = FSTOUV(IUFD,'RND')
      WRITE(6,630) IER,DEF2(4)
      IER = FSTOUV(IUVARF,'RND')
      WRITE(6,630) IER,DEF2(5)
      IER = FSTOUV(IUSTDD,'RND')
      WRITE(6,630) IER,DEF2(6)
!
!_____RETRIEVE SOME INFORMATION ABOUT THE ANALYSIS GRID
!
      CTYP = 'A'
      CNOM = 'TM'
      IREC = FSTINF(IUTRIL,NI,NJ,NK,-1,' ',-1,-1,-1,CTYP,CNOM)
      IF (IREC .LT. 0) THEN
        IER = FSTVOI(IUTRIL,'INFORM')
        WRITE (6,610)CNOM,CTYP,IUTRIL
 610    FORMAT(' PREVIOUS ANALYSIS NOT FOUND. ABORTING.',                               &
                 ' NAME=',A4,', TYPE=',A1,', UNIT NUMBER=',I3)
        CSTATUS = 'ABORT'
      ELSE
        IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,                    &
                     LEVEL,IP2,IP3,CTYPV,CNOMX,CETIKA,CGRTYP,IG1,                       &
                     IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IF (.NOT. (CGRTYP .EQ. 'G' .OR. CGRTYP .EQ. 'Z' .OR.                            &
                   CGRTYP .EQ. 'B')) THEN
          WRITE(6,650) CNOMX,CTYPV,CGRTYP,CETIKA
          CSTATUS = 'ABORT'
          GO TO 500
        ENDIF
        TOTPTS = NIX*NJX
        CALL HPALLOC(IPTRIL,TOTPTS,IER,1)
        CALL HPALLOC(IPFDINT,TOTPTS,IER,1)
!
!_______BGND IS USED TO STORE BACKGROUND AND ALSO FOR PACKING LATER ON
!
!_______EXTRA SPACE IS NEEDED FOR PACKING
!
        CALL HPALLOC(IPBGND,TOTPTS*2,IER,1)
        IER = FSTLIR(TRIL,IUTRIL,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,CNOM)
        DO 10 I=1,TOTPTS
          IF (ABS(TRIL(I)) .LE. 0.01) THEN
            BGND(I) = 0.0
          ELSE
!            BGND(I) = TRIL(I) - SIGN(0.01,TRIL(I))
!            BGND(I) = 0.99*TRIL(I)
!
!___________e-folding time of 58 days
!
            BGND(I) = 0.9829*TRIL(I)
          ENDIF
 10     CONTINUE
        NBITS = -1*NBITS
        IER = FSTECR(BGND,TRIL,NBITS,IUBGND,STIME,SVALID,                               &
                     NPAS,NIX,NJX,NKX,0,0,0,'A','TM','BACKGRND',                        &
                     CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
!
!___LOOK FOR CLIMATOLOGICAL STANDARD DEVIATIONS OF THE SEASONAL MEANS TO BE USED AS
!   BACKGROUND ERROR
!
        CTYP = 'C'
        CNOM = 'TM'
        MON_IP3 = ((MONTH+2)/3)*3
        IREC = FSTINF(IUSTDD,NI,NJ,NK,-1,' ',-1,-1,MON_IP3,CTYP,CNOM)
        IF (IREC .LT. 0) THEN
          WRITE(6,690)CNOM,CTYP,IUSTDD
 690      FORMAT(' STANDARD DEVIATIONS OF CLIMATOLOGICAL MEANS NOT ',                   &
                 'FOUND. NAME='A2,', TYPE=',A1,', UNIT NUMBER=',I3)
          CSTATUS = 'ABORT'
        ELSE
          call jdatec(jfeb,year,2,15)
          call jdatec(jmay,year,5,15)
          call jdatec(jaug,year,8,15)
          call jdatec(jnov,year,11,15)
          call jdatec(jnow,year,month,date)
          if (jnow .lt. jfeb) then
            call jdatec(jnov,year-1,11,15)
          elseif (jnow .gt. jnov) then
            call jdatec(jfeb,year+1,2,15)
          endif
          if (jnow .gt. jfeb .and. jnow .le. jmay) then
            NUMDAYS = jmay - jfeb
            if (mon_ip3 .eq. 6) then
              other = 3
              WGHTN = FLOAT(jmay - jnow)
            else
              other = 6
              WGHTN = FLOAT(jnow - jfeb)
            endif
          elseif (jnow .gt. jmay .and. jnow .le. jaug) then
            NUMDAYS = jaug - jmay
            if (mon_ip3 .eq. 9) then
              other = 6
              WGHTN = FLOAT(jaug - jnow)
            else
              other = 9
              WGHTN = FLOAT(jnow - jmay)
            endif
          elseif (jnow .gt. jaug .and. jnow .le. jnov) then
            NUMDAYS = jnov - jaug
            if (mon_ip3 .eq. 12) then
              other = 9
              WGHTN = FLOAT(jnov - jnow)
            else
              other = 12
              WGHTN = FLOAT(jnow - jaug)
            endif
          else
            NUMDAYS = MOD(jfeb - jnov,365)
            if (mon_ip3 .eq. 3) then
              other = 12
              WGHTN = FLOAT(jfeb - jnow)
            else
              other = 3
              WGHTN = FLOAT(jnow - jnov)
            endif
          endif
          WGHTN = WGHTN/FLOAT(NUMDAYS)
          WGHTHIS = 1.0 - WGHTN
          WRITE(6,670) CMONTHS(other-1),CMONTHS(mon_ip3-1),NUMDAYS
          WRITE(6,680) CMONTHS(other-1),WGHTN,CMONTHS(mon_ip3-1),WGHTHIS
          IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIC,NJC,NKC,NBITS,DATYP,                  &
                       IP1,IP2,IP3,CTYP,CNOM,CETIK,CGRTPC,IG1C,IG2C,                    &
                       IG3C,IG4C,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          nptsgg = nic*njc
          WRITE(6,615)CNOM,CTYP,CETIK,YEAR,MONTH,DATE
          DIM = NIC*NJC
          CALL HPALLOC(IPTHIS,DIM,IER,1)
          IER = FSTLIR(THIS,IUSTDD,NIC,NJC,NKC,-1,' ',-1,-1,mon_ip3,                    &
                       CTYP,CNOM)
          IRECN = FSTINF(IUSTDD,NI,NJ,NK,-1,' ',-1,-1,other,CTYP,CNOM)
          IER = FSTPRM(IRECN,CTIME,CVALID,NPAS,NIQ,NJQ,NKQ,NBITS,DATYP,                 &
                       IP1,IP2,IP3,CTYP,CNOM,CETIK,CGRTPC,IG1C,IG2C,                    &
                       IG3C,IG4C,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          IF (NIQ .NE. NIC .OR. NJQ .NE. NJC .OR. NKQ .NE. NKC) THEN
            WRITE(6,620) NIQ,NIC,NJQ,NJC,NKQ,NKC
 620        FORMAT(' DIMENSIONS NOT CONSISTENT. CURRENT:NEIGHBOURING, ',                &
                   'NI=',I3,':',I3,', NJ=',I3,':',I3,', NK=',I2,':',I2)
          ELSE
            CALL HPALLOC(IPNEIG,DIM,IER,1)
            CALL HPALLOC(IPAVG,DIM,IER,1)
            IER = FSTLIR(NEIG,IUSTDD,NIC,NJC,NKC,-1,' ',-1,-1,other,                    &
                         CTYP,CNOM)
            DO 20 I=1,DIM
              AVG(I) = WGHTN*NEIG(I) + WGHTHIS*THIS(I)
 20         CONTINUE
          ENDIF
          CALL HPDEALLC(IPNEIG,IERR,1)
          CALL HPDEALLC(IPTHIS,IERR,1)
!*
!*_________NOW CONVERT THE FORECAST ERROR AMPLIFICATION FACTOR TO SPECTRAL
!*         COEFFICIENTS TO OBTAIN A SMOOTH FIELD.  BYPASS THE FILTERING PART
!*         BY SETTING QFILT TO FALSE
!*
!          QFILT = .FALSE.
!          FA = 1.0E-4
!          IE = 3
!          NONDES = 45
!          IF (CGRTYP .EQ. 'Z') NONDES = 150
!          KHEM = 0
!          KSYM = 0
!          ILATH = 100
!          NLAT = 200
!          CALL GGFILN(ERR,FAC,FA,IE,400,ILATH,NLAT,KHEM,
!     1                KSYM,ITEMT,NKNIV,QFILT,NONDES,NTRUNC)
!*
!*_________FIND EXTREMA OF FILTERED FIELD
!*
          MINERR = 100.
          MAXERR = -1.0
          DO 30 I=1,NPTSGG
            IF (AVG(I) .LT. MINERR)MINERR=AVG(I)
            IF (AVG(I) .GT. MAXERR)MAXERR=AVG(I)
 30       CONTINUE
!
          WRITE(6,640)MINERR,MAXERR
 640      FORMAT(' MINIMUM OF STANDARD DEVIATION  FIELD IS',F8.3,                       &
                 ', AND MAXIMUM OF STANDARD DEVIATION  FIELD IS',F8.3)
!
!_________INTERPOLATE FD TO THE GRID OF THE BACKGROUND
!
          IF (DIM .EQ. TOTPTS) THEN
            DO I=1, DIM
              FDINT(I) = AVG(I)
            ENDDO
          ELSE
            GDERR = EZQKDEF(NIC,NJC,CGRTPC,IG1C,IG2C,IG3C,IG4C,IUSTDD)
            GDTRIL = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUTRIL)
            ISET = EZDEFSET(GDTRIL,GDERR)
            IER = EZSINT(FDINT,AVG)
          ENDIF
!
!_________OUTPUT THE AMPLIFICATION FACTOR NEEDED BY OAFYL AND OAHOR
!
          IER = FSTECR(fdint,tril,NPACK,IUFD,ISTAMP,SVALID,                             &
                       NPAS,NIX,NJX,NKX,0,0,0,'X','FD','SST FAC',                       &
                       CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
!
!_________OUTPUT THE TRUE BACKGROUND VARIANCE
!         (GAUSSIAN GRID BACKGROUND ONLY)
!
!          IF (CGRTYP .EQ. 'G') THEN
!            do i=1,nptsgg
!              avg(i) = avg(i)*avg(i)
!            enddo
!            IER = FSTECR(avg,tril,NPACK,IUVARF,ISTAMP,SVALID,
!     1                   NPAS,NIX,NJX,NKX,0,0,0,'X','BV','VARIANCE',
!     2                   CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
!          ENDIF
          IF (CGRTYP .EQ. 'Z') THEN
            NPACK = -32
            IREC = FSTINF(IUTRIL,NI,NJ,NK,-1,' ',IG1,IG2,IG3,' ','^^')
            IF (IREC .GE. 0) THEN
              CALL HPALLOC(IPIAY,NJ,IER,1)
              IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIQ,NJQ,NKQ,NBITS,                    &
                           DATYP,IP1,IP2,IP3,CTYP,CNOM,CETIK,CGRTPC,                    &
                           IG1C,IG2C,IG3C,IG4C,SWA,LNG,DLTF,UBC,EXT1,                   &
                           EXT2,EXT3)
              IER = FSTLUK(AY,IREC,NI,NJ,NK)
              IER = FSTECR(AY,BGND,NPACK,IUFD,CTIME,CVALID,                             &
                           NPAS,NIQ,NJQ,NKQ,IP1,IP2,IP3,CTYP,CNOM,CETIK,                &
                           CGRTPC,IG1C,IG2C,IG3C,IG4C,1,.TRUE.)
              IER = FSTECR(AY,BGND,NPACK,IUBGND,CTIME,CVALID,                           &
                           NPAS,NIQ,NJQ,NKQ,IP1,IP2,IP3,CTYP,CNOM,CETIK,                &
                           CGRTPC,IG1C,IG2C,IG3C,IG4C,1,.TRUE.)
            ENDIF
            IREC = FSTINF(IUTRIL,NI,NJ,NK,-1,' ',IG1,IG2,IG3,' ','>>')
            IF (IREC .GE. 0) THEN
              CALL HPALLOC(IPIAX,NI,IER,1)
              IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIQ,NJQ,NKQ,NBITS,                    &
                           DATYP,IP1,IP2,IP3,CTYP,CNOM,CETIK,CGRTPC,                    &
                           IG1C,IG2C,IG3C,IG4C,SWA,LNG,DLTF,UBC,EXT1,                   &
                           EXT2,EXT3)
              IER = FSTLUK(AX,IREC,NI,NJ,NK)
              IER = FSTECR(AX,BGND,NPACK,IUFD,CTIME,CVALID,                             &
                           NPAS,NIQ,NJQ,NKQ,IP1,IP2,IP3,CTYP,CNOM,CETIK,                &
                           CGRTPC,IG1C,IG2C,IG3C,IG4C,1,.TRUE.)
              IER = FSTECR(AX,BGND,NPACK,IUBGND,CTIME,CVALID,                           &
                           NPAS,NIQ,NJQ,NKQ,IP1,IP2,IP3,CTYP,CNOM,CETIK,                &
                           CGRTPC,IG1C,IG2C,IG3C,IG4C,1,.TRUE.)
            ENDIF
            IREC = FSTINF(IUTRIL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA')
            IF (IREC .GE. 0) THEN
              IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIQ,NJQ,NKQ,NBITS,                    &
                           DATYP,IP1,IP2,IP3,CTYP,CNOM,CETIK,CGRTPC,                    &
                           IG1C,IG2C,IG3C,IG4C,SWA,LNG,DLTF,UBC,EXT1,                   &
                           EXT2,EXT3)
              IER = FSTLUK(TRIL,IREC,NI,NJ,NK)
              IER = FSTECR(TRIL,BGND,NPACK,IUBGND,CTIME,CVALID,                         &
                           NPAS,NIQ,NJQ,NKQ,IP1,IP2,IP3,CTYP,CNOM,CETIK,                &
                           CGRTPC,IG1C,IG2C,IG3C,IG4C,1,.TRUE.)
            ENDIF
            IREC = FSTINF(IUTRIL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LO')
            IF (IREC .GE. 0) THEN
              IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIQ,NJQ,NKQ,NBITS,                    &
                           DATYP,IP1,IP2,IP3,CTYP,CNOM,CETIK,CGRTPC,                    &
                           IG1C,IG2C,IG3C,IG4C,SWA,LNG,DLTF,UBC,EXT1,                   &
                           EXT2,EXT3)
              IER = FSTLUK(TRIL,IREC,NI,NJ,NK)
              IER = FSTECR(TRIL,BGND,NPACK,IUBGND,CTIME,CVALID,                         &
                           NPAS,NIQ,NJQ,NKQ,IP1,IP2,IP3,CTYP,CNOM,CETIK,                &
                           CGRTPC,IG1C,IG2C,IG3C,IG4C,1,.TRUE.)
            ENDIF
          ENDIF
          CALL HPDEALLC(IPFDINT,IER,1)
          CALL HPDEALLC(IPBGND,IER,1)
        ENDIF
      ENDIF
 500  CONTINUE
!
!___CLOSE ALL STANDARD FILES
!
      IER = FSTFRM (IUTRIL)
      IER = FSTFRM (IUBGND)
      IER = FSTFRM (IUFD)
      IER = FSTFRM (IUVARF)
      IER = FSTFRM (IUSTDD)
!
      JUNK = EXFIN('ANOM1G',CSTATUS,'V1.0.0')
      IF (CSTATUS .NE. 'OK' .AND. CSTATUS .NE. 'NODATA') CALL ABORT
      STOP
 615  FORMAT(' COMPUTING WEIGHTED AVERAGE FOR ',A4,' FIELDS OF TYPE ',                  &
             A1,' WITH ETIQUETTE ',A12,', AND DATE=',I4,I2.2,I2.2)
 630  FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',A68)
 650  FORMAT(' GRID TYPE NOT PERMITTED FOR FIELD ',A4,', TYPE=',A1,                     &
             ', GRID TYPE=',A1,', AND ETIQUETTE=',A12)
 655  FORMAT(' GRID TYPE OF CLIMATOLOGY: ',A1,' IS NOT THE SAME AS THE',                &
             ' GRID TYPE OF THE ANALYSIS: ',A1,'.')
 660  FORMAT(' DIMENSIONS OF FIELD ',A4,' OF TYPE ',A1,' NOT CORRECT.',                 &
             ' ETIKETTE=',A12,', NI=',I4,', EXPECTED NI=',I4)
 670  FORMAT('-NUMBER OF DAYS BETWEEN THE 15TH OF ',A9,' AND THE 15TH ',                &
             'OF ',A9,' IS',I3,//)
 680  FORMAT(' FOR THE ',A9,' FIELD THE WEIGHT IS ',F5.3,'. FOR THE ',                  &
             A9,' FIELD, THE WEIGHT IS ',F5.3)
      END
