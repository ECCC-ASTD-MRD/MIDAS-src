      PROGRAM SNOAGE
!
      IMPLICIT NONE
!
!AUTHOR   - B. BRASNETT -  FEB. 98
!
!REVISED:   B. BRASNETT -  JULY 1998 YEAR 2000 COMPATIBILITY
!
!PURPOSE - TO KEEP TRACK OF THE AGE OF THE SURFACE LAYER OF SNOW
!
!
       CHARACTER *98 CLIST(7), DEF1(7), DEF2(7)
       DATA CLIST /'L','IMAGE.','OMAGE.','IMSNO6.', 'IMSNO0.', 'ETIKSRT',                &
                  'DATE'/
       DATA DEF1 /'$OUT','tape70','tape71','tape72','tape73', 'SD ANAL',                &
                  'G618'/
       DATA DEF2 /'$OUT','tape70','tape71','tape72','tape73', 'SD ANAL',                &
                  'NON'/
!
!ARGUMENTS-
!           L      - LINE PRINTER OUTPUT                      (OUTPUT)
!           IMAGE  - PREVIOUS AGE OF SURFACE LAYER OF SNOW    (RND)
!           OMAGE  - UPDATED AGE OF SURFACE LAYER OF SNOW     (RND)
!           IMSNO6 - PREVIOUS SNOW DEPTH ANALYSIS             (RND)
!           IMSNO0 - CURRENT SNOW DEPTH ANALYSIS              (RND)
!           ETIKSRT- ETIQUETTE TO BE USED IN WRITING THE
!                    UPDATED AGE FIELD                        (ASCII)
!           DATE   - CMC DATE STAMP
!
!
      include "oalib.cdk90"
!
!
!IMPLICITS:
      REAL MININC
      PARAMETER (MININC=1.0)
!
!MODULES  -
        INTEGER EXDB,EXFIN,FNOM,FSTFRM,FSTOUV,FSTINF,FSTPRM,FSTLIR
        INTEGER FSTECR,STAT
        EXTERNAL CCARD,EXDB,EXFIN,FCLOS,FNOM,FSTFRM,ABORT,FSTINF,FSTPRM
        EXTERNAL FSTLIR,FSTECR,FSTOUV,DIFDATR
!
!*
!-----------------------------------------------------------------------
!
      INTEGER IREC,NI,NJ,NK,IDATE,DEET,NPAS,NBITS,DATYP,IP1,IP2,IP3,IG1
      INTEGER IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3,NPACK,DIM,I
      INTEGER JUNK,IER,NPOSIT,ISTAMP,NHRS,PDATE,NIA,NJA,NKA,ADATE
      INTEGER IUIN,IUOUT,IUSNO6,IUSNO0
      INTEGER RDATANL,RDATAGE,RTIMANL,RTIMAGE
      CHARACTER *1 CTYP,CGTP
      CHARACTER *4 CNAME
      CHARACTER *12 CETIK,CETIKET
      CHARACTER *8  CSTATUS
      REAL    DIFF
      REAL *8 XNHRS
      REAL    IN(1),OUT(1),SD0(1),SD6(1)
      POINTER (IPIN,IN)
      POINTER (IPOUT,OUT)
      POINTER (IPSD0,SD0)
      POINTER (IPSD6,SD6)
      DATA NPACK /-16/
      DATA IUIN,IUOUT,IUSNO6,IUSNO0                                                     &
          /  70,   71,    72,    73/
!
      NPOSIT = 1
      CALL CCARD(CLIST,DEF1,DEF2,7,NPOSIT)
!
      IER = FNOM(IUIN,DEF2(2),'RND',0)
      IER = FNOM(IUOUT,DEF2(3),'RND',0)
      IER = FNOM(IUSNO6,DEF2(4),'RND',0)
      IER = FNOM(IUSNO0,DEF2(5),'RND',0)
!
      ISTAMP = EXDB('sfc.snoage',VERSION,DEF2(7)(1:8))
      READ(DEF2(7),*,IOSTAT=STAT) ISTAMP
!
!_____RECOVER DESIRED ETIKET
!
      READ(DEF2(6),'(A12)') CETIKET
      CSTATUS='OK'
!
!_____OPEN STANDARD FILES
!
      IER = FSTOUV(IUIN,'RND')
      WRITE(6,630) IER,DEF2(2)
      IER = FSTOUV(IUOUT,'RND')
      WRITE(6,630) IER,DEF2(3)
      IER = FSTOUV(IUSNO6,'RND')
      WRITE(6,630) IER,DEF2(4)
      IER = FSTOUV(IUSNO0,'RND')
      WRITE(6,630) IER,DEF2(5)
!
!_____READ AGE FIELD
!
      WRITE(6,600) MININC
 600  FORMAT(' UPDATE AGE OF SURFACE SNOW.  AGE OF SURFACE SNOW IS',                    &
             ' SET TO ZERO IF SNOW DEPTH HAS INCREASED BY MORE THAN',                   &
             F6.2,' CM.')
      IREC = FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,'A','XA')
      IF (IREC .LT. 0) THEN
        WRITE(6,610)DEF2(2)(1:70)
 610    FORMAT(' SNOW AGE FIELD NOT FOUND IN ',A70)
        CSTATUS='ABORT'
        GO TO 500
      ELSE
        IER = FSTPRM(IREC,ADATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1,IP2,                 &
                     IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,IG3,IG4,SWA,LNG,                 &
                     DLTF,UBC,EXT1,EXT2,EXT3)
        DIM = NI*NJ
        CALL HPALLOC(IPIN,DIM,IER,1)
        CALL HPALLOC(IPOUT,DIM,IER,1)
        IER = FSTLIR(IN,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,CTYP,CNAME)
!
!_______READ CURRENT SNOW ANALYSIS
!
        IREC = FSTINF(IUSNO0,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','SD')
        IF (IREC .LT. 0) THEN
          WRITE(6,620)DEF2(5)(1:70)
 620      FORMAT(' SNOW ANAL NOT FOUND ON FILE',A70,/,                                  &
                 ' FIELD XA WRITTEN UNCHANGED.')
          DO 10 I=1,DIM
            OUT(I) = IN(I)
 10       CONTINUE
          IER = FSTECR(OUT,IN,NPACK,IUOUT,IDATE,DEET,NPAS,                              &
                       NI,NJ,NK,IP1,IP2,IP3,CTYP,CNAME,CETIKET,CGTP,IG1,                &
                       IG2,IG3,IG4,DATYP,.TRUE.)
        ELSE
          IER = FSTPRM(IREC,IDATE,DEET,NPAS,NIA,NJA,NKA,NBITS,DATYP,IP1,                &
                       IP2,IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,IG3,IG4,                   &
                       SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          IF (.NOT. (NIA .EQ. NI .AND. NJA .EQ. NJ)) THEN
            WRITE(6,640)IUSNO0
 640        FORMAT(' DIMENSIONS OF SNOW ANAL ON UNIT',I4,                               &
                   ' DO NOT MATCH. ABORT.')
            CSTATUS = 'ABORT'
            GO TO 500
          ENDIF
!
!_________VERIFY THAT SNOW ANALYSIS IS MORE RECENT THAT SNOW AGE FIELD
!
          CALL DIFDATR(IDATE,ADATE,XNHRS)
          NHRS = NINT(XNHRS)
          IF (NHRS .LE. 0) THEN
            CALL NEWDATE(IDATE,RDATANL,RTIMANL,-3)
            CALL NEWDATE(ADATE,RDATAGE,RTIMAGE,-3)
            RDATANL = RDATANL*100 + RTIMANL/1000000
            RDATAGE = RDATAGE*100 + RTIMAGE/1000000
            WRITE(6,650)RDATANL,RDATAGE
 650        FORMAT(' FIELD APPEARS TO HAVE BEEN ADDED ONCE ALREADY.',                   &
                   /,' SNOW ANAL DATE=',I10,', SNOW AGE DATE=',I10)
            DO 15 I=1,DIM
              OUT(I) = IN(I)
 15         CONTINUE
            IER = FSTECR(OUT,IN,NPACK,IUOUT,ADATE,DEET,NPAS,NI,                         &
                         NJ,NK,IP1,IP2,IP3,'A','XA',CETIKET,CGTP,IG1,                   &
                         IG2,IG3,IG4,DATYP,.TRUE.)
          ELSE
            DIM = NIA*NJA
            CALL HPALLOC(IPSD0,DIM,IER,1)
            IER = FSTLIR(SD0,IUSNO0,NIA,NJA,NKA,-1,' ',IP1,IP2,-1,CTYP,                 &
                         CNAME)
!
!_________READ PREVIOUS SNOW ANALYSIS
!
            IREC = FSTINF(IUSNO6,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','SD')
            IF (IREC .LT. 0) THEN
              WRITE(6,620)DEF2(4)(1:70)
              DO 20 I=1,DIM
                OUT(I) = IN(I)
 20           CONTINUE
              IER = FSTECR(OUT,IN,NPACK,IUOUT,ADATE,DEET,NPAS,NI,                       &
                           NJ,NK,IP1,IP2,IP3,'A','XA',CETIKET,CGTP,IG1,                 &
                           IG2,IG3,IG4,DATYP,.TRUE.)
            ELSE
              IER = FSTPRM(IREC,PDATE,DEET,NPAS,NIA,NJA,NKA,NBITS,DATYP,                &
                           IP1,IP2,IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,                   &
                           IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
              IF (.NOT. (NIA .EQ. NI .AND. NJA .EQ. NJ)) THEN
                WRITE(6,640)IUSNO6
                CSTATUS = 'ABORT'
                GO TO 500
              ENDIF
              DIM = NIA*NJA
              CALL HPALLOC(IPSD6,DIM,IER,1)
              IER = FSTLIR(SD6,IUSNO6,NI,NJ,NK,-1,' ',IP1,IP2,-1,CTYP,                  &
                           CNAME)
              CALL DIFDATR(IDATE,PDATE,XNHRS)
              NHRS = NINT(XNHRS)
              WRITE(6,660) NHRS
 660          FORMAT(' THE DATE OF THE CURRENT SNOW ANALYSIS DIFFERS ',                 &
                     'FROM THE DATE OF THE PREVIOUS ONE BY',I4,                         &
                     ' HOURS.')
!
              DO 25 I=1,DIM
                IF (SD0(I) .LE. 0.) THEN
                  OUT(I) = 0.0
                ELSE
                  DIFF = SD0(I) - SD6(I)
                  IF (DIFF .GT. MININC) THEN
                    OUT(I) = 0.0
                  ELSE
                    OUT(I) = AMIN1(IN(I) + FLOAT(NHRS),2000.)
                  ENDIF
                ENDIF
 25           CONTINUE
              IER = FSTECR(OUT,IN,NPACK,IUOUT,IDATE,DEET,NPAS,                          &
                           NI,NJ,NK,IP1,IP2,IP3,'A','XA',CETIKET,CGTP,                  &
                           IG1,IG2,IG3,IG4,DATYP,.TRUE.)
            ENDIF
          ENDIF
        ENDIF
      ENDIF
!
!___CLOSE ALL STANDARD FILES
!
 500  CONTINUE
!
      IER = FSTFRM (IUIN)
      IER = FSTFRM (IUOUT)
      IER = FSTFRM (IUSNO6)
      IER = FSTFRM (IUSNO0)
!
      JUNK = EXFIN('SNOAGE',CSTATUS,'V1.0.0')
      IF (CSTATUS .NE. 'OK') CALL ABORT
      STOP
 630  FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',A80)
      END
