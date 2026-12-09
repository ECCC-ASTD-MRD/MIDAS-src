!**PROGRAM SFCSTA - MODIFIES THE STATISTICS FILE FOR USE BY THE SURFACE
!                     ANALYSES
!
      PROGRAM SFCSTA
!
      IMPLICIT NONE
!
!AUTHOR:  B. BRASNETT  JANUARY 1992
!
!PURPOSE:  VARIOUS FORECAST ERROR VARIANCES AND CORRELATION
!          FUNCTION WIDTHS ARE ESTABLISHED SPECIFICALLY FOR THE
!          APPROPRIATE ANALYSIS
!
!REVISION 001 - B. BRASNETT  APR 93
!               COPY INPUT FILE TO OUTPUT FILE
!               STATISTICS FOR SURFACE DEWPOINT DEPRESSION ANAL ADDED
!REVISION 002 - B. BRASNETT  MAY 94
!               NEW BACKGROUND VARIANCE AND FUNCTION WIDTH FOR SST
!               ANALYSIS
!
!USAGE    -
            CHARACTER *200 LIST(4), DEF1(4), DEF2(4)
            DATA LIST /'L'     , 'IMCOV.' , 'OMCOV.', 'APPLIC'/
            DATA DEF1 /'$OUT'  ,'tape72' ,'tape73', 'NON' /
            DATA DEF2 /'$OUT'  ,'tape72' ,'tape73', 'NON' /
!
!ARGUMENTS-
!           L       - SORTIE SUR IMPRIMANTE                 (OUTPUT)
!           IMCOV   - STATISTICS FILE                       (STD)
!           OMCOV   - MODIFIED STATISTICS FILE              (STD)
!           APPLIC  - APPLICATION PN- PNM,TSFC,ES
!                                 TM- SEA-SURFACE TEMPERATURE
!                                 SD- SNOW DEPTH
!                                 HR- RELATIVE HUMIDITY
!
!
      include "oalib.cdk90"
!
!IMPLICITS:
      INTEGER MAXRECS
      PARAMETER(MAXRECS=2000)
!
!MODULES
      INTEGER EXDB,EXFIN,FNOM,FSTINF,FSTLIR,FSTOUV,FSTPRM,FSTFRM
      INTEGER FSTECR,FSTSUI
      EXTERNAL ABORT,CCARD,EXDB,EXFIN,FSTFRM,FSTSUI
      EXTERNAL FSTINF,HPALLOC,FSTOUV,FSTPRM,FSTLIR,FNOM,FSTECR
!*
!----------------------------------------------------------------------
!
!
      INTEGER SAVREC(MAXRECS)
      INTEGER IVALID,IP3,LEVX,ITIME,IUCOV,JUNK
      INTEGER IER,IP2,NIX,IREC,ISTAT,OREC
      INTEGER IG1,IG2,IG3,IG4
      INTEGER NI,NJ,NK,NKX,NJX,ICOUNT
      INTEGER DATYP,EXT1,EXT2,EXT3,NBITS,SWA,UBC
      INTEGER NPAS,NPOSIT,WRKDIM
      INTEGER I,SPAK,SDATE,SDEET,SPAS,SG1,SG2,SG3,SG4
      INTEGER SNI,SNJ,SNK,SP1,SP2,SP3,LNG,DLTF,IUOUT,IERR
      REAL    VARBAK
      REAL    XBUF(1),YBUF(1)
      POINTER (IPXBUF,XBUF)
      POINTER (IPYBUF,YBUF)
      LOGICAL QPN,QTM,QSD,QUV,REWRIT,QFIRST,QPR,QBIAS,QHR,QTD,QSSS
      CHARACTER *12 CETIK,CSETIK
      CHARACTER *8 CSTATUS
      CHARACTER *1 CGRTYP,CTYPV,CSTYP,CSGR
      CHARACTER *4 CNOMX,CSNOM
!
      DATA SPAK /-32/
      DATA IUCOV,IUOUT / 72, 73 /
      DATA REWRIT / .TRUE. /
!
!
!___GATHER PARAMETERS AND OPEN FILES
!
      CSTATUS = 'OK'
      ISTAT   = 1
      NPOSIT = -1
      CALL CCARD(LIST,DEF1,DEF2,4,NPOSIT)
      IER = FNOM(6,DEF2(1),'SEQ',0)
      IER = FNOM(IUCOV,DEF2(2),'RND',0)
      IER = FNOM(IUOUT,DEF2(3),'RND',0)
!
      JUNK = EXDB('sfc.sfcsta',VERSION,'NON')
      IER = FSTOUV(IUCOV,'RND')
      WRITE(6,605) IER,DEF2(2)
      IER = FSTOUV(IUOUT,'RND')
      WRITE(6,605) IER,DEF2(3)
!
!_____COPY ALL RECORDS TO THE OUTPUT FILE
!
      ICOUNT = 0
      IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,' ',' ')
      IF (IREC .LT. 0) THEN
        WRITE(6,*)' CANNOT FIND ANY RECORDS ON INPUT FILE.'
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
 10   CONTINUE
      ICOUNT = ICOUNT + 1
      SAVREC(ICOUNT) = IREC
      IREC = FSTSUI(IUCOV,NI,NJ,NK)
      IF (IREC .GE. 0) GO TO 10
!
      DO 20 I=1,ICOUNT
        IER = FSTPRM(SAVREC(I),SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                &
                     SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
                     SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        CALL HPALLOC(IPXBUF,SNI*SNJ*SNK,IERR,1)
        WRKDIM = 120+SNI*SNJ*SNK*IABS(SPAK)
        CALL HPALLOC(IPYBUF,WRKDIM,IERR,1)
        IER = FSTLIR(XBUF,IUCOV,SNI,SNJ,SNK,-1,CSETIK,SP1,SP2,SP3,                      &
                      CSTYP,CSNOM)
        OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                             &
                      SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,CSTYP,                   &
                      CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,QFIRST)
 20   CONTINUE
!
      QTM = .FALSE.
      QPN = .FALSE.
      QSD = .FALSE.
      QUV = .FALSE.
      QPR = .FALSE.
      QBIAS = .FALSE.
      QTD = .FALSE.
      QHR = .FALSE.
      QSSS = .FALSE.
      IF (DEF2(4) .EQ. 'PN') THEN
        QPN = .TRUE.
      ELSE
        IF (DEF2(4) .EQ. 'TM') THEN
          QTM = .TRUE.
        ELSE
          IF (DEF2(4) .EQ. 'SD') THEN
            QSD = .TRUE.
          ELSE
            IF (DEF2(4) .EQ. 'UV') THEN
              QUV = .TRUE.
            ELSE
              IF (DEF2(4) .EQ. 'PR') THEN
                QPR = .TRUE.
              ELSE
                IF (DEF2(4) .EQ. 'BIAS') THEN
                  QBIAS = .TRUE.
                ELSE
                  IF (DEF2(4) .EQ. 'HR') THEN
                    QHR = .TRUE.
                  ELSE
                    IF (DEF2(4) .EQ. 'TD') THEN
                      QTD = .TRUE.
                    ELSE
                      IF (DEF2(4) .EQ. 'SSSA') THEN
                        QSSS = .TRUE.
                      ELSE
                        WRITE(6,600) DEF2(4)
 600                    FORMAT(' QAPPLIC:',A8,' MUST BE UV, PN, TM, PR',                &
                             ', BIAS, TD, SD, HR OR SSSA')
                        CSTATUS = 'ABORT'
                        GO TO 500
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
!
!___VA CHERCHER LA LISTE DE NIVEAUX EN SE SERVANT DE 'K', 'LV'
!
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'K','LV')
      IF (IREC .LT. 0) THEN
        WRITE(6,*)' CANNOT FIND RECORD OF TYPE K WITH NAME LV.'
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
!
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,LEVX,                 &
                   IP2,IP3,CTYPV,CNOMX,CETIK,CGRTYP,IG1,IG2,IG3,IG4,                    &
                   SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
!___SET THE FORECAST ERRORS FOR THE SURFACE ANALYSES
!
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,'P','GZ')
        CALL HPALLOC(IPXBUF,NI*NJ*NK,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,SP1,                 &
                     SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,                   &
                     SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IF (QUV .OR. QPN) THEN
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
                        SP3,'P','GZ')
          WRITE(6,610)DEF2(4)(1:2)
 610      FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
                  ' 5.0.')
          DO 50 I=1,NJ
            XBUF((I-1)*NI + 1) = 5.0
 50       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
                        CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
!
!_________SET THE FORECAST ERROR FOR THE SURFACE HUMIDITY ANALYSIS
!
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
                        SP3,'P','ES')
          WRITE(6,615)DEF2(4)(1:2)
 615      FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
                  ' 8.5.')
          DO 55 I=1,NJ
            XBUF((I-1)*NI + 1) = 8.5
 55       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
                        'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
        IF (QHR) THEN
!
!_________SET THE FORECAST ERROR FOR THE RELATIVE HUMIDITY ANALYSIS
!
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
                        SP3,'P','ES')
          WRITE(6,616)DEF2(4)(1:2)
 616      FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
                  ' 0.01')
          DO 56 I=1,NJ
            XBUF((I-1)*NI + 1) = 0.01
 56       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
                        'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
        IF (QTD) THEN
!
!_________SET THE FORECAST ERROR FOR THE DEWPOINT TEMPERATURE ANALYSIS
!
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
                        SP3,'P','ES')
          VARBAK = 6.0
          WRITE(6,617)DEF2(4)(1:2),VARBAK
 617      FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
                  F5.2,'K2')
          DO 57 I=1,NJ
            XBUF((I-1)*NI + 1) = VARBAK
 57       CONTINUE
!_________75N TO 90N
          XBUF(1) = 9.0
!_________60N TO 75N
          XBUF( 1*NI + 1) = 9.0
!_________60S TO 75S
          XBUF(10*NI + 1) = 9.0
!_________75S TO 90S
          XBUF(11*NI + 1) = 9.0
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
                        'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,'P','TT')
          VARBAK = 5.0
          WRITE(6,618)VARBAK
 618      FORMAT(' FOR TT2M. SETTING THE FORECAST ERROR VARIANCE TO',                   &
                  F5.2,'K2')
          DO 58 I=1,NJ
            XBUF((I-1)*NI + 1) = VARBAK
 58       CONTINUE
!_________75N TO 90N
          XBUF(1) = 9.0
!_________60N TO 75N
          XBUF( 1*NI + 1) = 9.0
!_________45S TO 60S
          XBUF(9*NI + 1) = 3.0
!_________60S TO 75S
          XBUF(10*NI + 1) = 9.0
!_________75S TO 90S
          XBUF(11*NI + 1) = 9.0
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
                        'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
        IF (QUV .OR. QSD) THEN
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
                        'P','ES')
          VARBAK = 10.0
          WRITE(6,620)DEF2(4),VARBAK
 620      FORMAT(' SETTING FORECAST ERROR VARIANCE FOR ',A8,' TO',F5.2)
          DO 60 I=1,NJ
            IF (QUV) XBUF((I-1)*NI + 1) = 5.0
            IF (QSD) XBUF((I-1)*NI + 1) = VARBAK
 60       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
                        'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
        IF (QTM) THEN
          VARBAK = 1.00
          WRITE(6,620)DEF2(4),VARBAK
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
                        'P','TT')
          DO 80 I=1,NJ
            XBUF((I-1)*NI + 1) = VARBAK
 80       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
                        'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
        IF (QSSS) THEN
          VARBAK = 1.00
          WRITE(6,620)DEF2(4),VARBAK
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
                        'P','TT')
          DO 83 I=1,NJ
            XBUF((I-1)*NI + 1) = VARBAK
 83       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
                        'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
        IF (QBIAS) THEN
          VARBAK = 0.04
          WRITE(6,620)DEF2(4),VARBAK
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
                        'P','TT')
          DO 85 I=1,NJ
            XBUF((I-1)*NI + 1) = VARBAK
 85       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
                        'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
        IF (QPR) THEN
          VARBAK = 0.20
          WRITE(6,620)DEF2(4),VARBAK
          IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
                        'P','ES')
          DO 95 I=1,NJ
!
!_________MODIFY PREDICTION ERROR FROM VALUE OF 0.023
!
            XBUF((I-1)*NI + 1) = VARBAK
 95       CONTINUE
          OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                           &
                        SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
                        'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        ENDIF
      CALL HPDEALLC(IPXBUF,IERR,1)
      CALL HPDEALLC(IPYBUF,IERR,1)
!
!_____NOW SET THE SURFACE ANALYSIS FUNCTION WIDTHS
!
      IF (QUV .OR. QSD) THEN
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','ES')
        CALL HPALLOC(IPXBUF,NI*NJ*NK,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,SP1,                 &
                     SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,                   &
                     SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
                                       'ES')
        WRITE(6,630)DEF2(4)
 630    FORMAT(' SETTING THE CORRELATION FUNCTION WIDTHS FOR ',A8)
        DO 100 I=1,NJ
          IF (QUV) XBUF((I-1)*NI + 1) = 0.0053
!          IF (QSD) XBUF((I-1)*NI + 1) = 0.013
!          IF (QSD) XBUF((I-1)*NI + 1) = 0.014
          IF (QSD) XBUF((I-1)*NI + 1) = 0.018
 100    CONTINUE
        OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                             &
                      SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                     &
                      'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      ENDIF
      IF (QPR) THEN
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','ES')
        CALL HPALLOC(IPXBUF,NI*NJ*NK,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
                     SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
                     SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
                                       'ES')
!
        DO 130 I=1,NJ
!
!_________MODIFY WIDTH PARAMETER FROM VALUE OF 0.014
!
          XBUF((I-1)*NI + 1) = 0.016
 130    CONTINUE
!
        OREC = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                             &
                      SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                     &
                      'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      ENDIF
      IF (QPN) THEN
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','UU')
        CALL HPALLOC(IPXBUF,NI*NJ*NK*4,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
                     SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
                     SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
                                       'UU')
        IREC = FSTLIR(XBUF(NI*NJ*NK + 1),IUOUT,NI,NJ,NK,-1,CSETIK,                      &
                      -1,-1,-1,'H','GZ')
        IREC = FSTLIR(XBUF(2*NI*NJ*NK + 1),IUOUT,NI,NJ,NK,-1,CSETIK,                    &
                      -1,-1,-1,'H','TT')
        IREC = FSTLIR(XBUF(3*NI*NJ*NK + 1),IUOUT,NI,NJ,NK,-1,CSETIK,                    &
                      -1,-1,-1,'H','ES')
        DO 105 I=1,NJ
          XBUF((I-1)*NI + 1)              = 0.0065
          XBUF(NI*NJ*NK + (I-1)*NI + 1)   = 0.0065
! TS 425km XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.008
! TS 355km XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.0095
! TS 300km XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.0113
          XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.008
! ES 239km XBUF(3*NI*NJ*NK + (I-1)*NI + 1) = 0.009
! ES 200km XBUF(3*NI*NJ*NK + (I-1)*NI + 1) = 0.0107
          XBUF(3*NI*NJ*NK + (I-1)*NI + 1) = 0.009
          IF (I .GT. (NJ/2 - 4) .AND. I .LE. (NJ/2 + 4)) THEN
            XBUF((I-1)*NI + 1)            = 0.0055
            XBUF(NI*NJ*NK + (I-1)*NI + 1) = 0.0055
          ENDIF
          IF (I .GT. (NJ/2 - 2) .AND. I .LE. (NJ/2 + 2)) THEN
!
!___________TROPICS: 30S TO 30N
!
            XBUF((I-1)*NI + 1)              = 0.0045
            XBUF(NI*NJ*NK + (I-1)*NI + 1)   = 0.0045
            XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.006
          ENDIF
 105    CONTINUE
        IER = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                              &
                     SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
                     'UU',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        IER = FSTECR(XBUF(NI*NJ*NK + 1),YBUF,SPAK,                                      &
                     IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                &
                     'GZ',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
        IER = FSTECR(XBUF(2*NI*NJ*NK + 1),YBUF,                                         &
                     SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,                   &
                     SP3,'H','TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,                    &
                     REWRIT)
        IER = FSTECR(XBUF(3*NI*NJ*NK + 1),YBUF,                                         &
                     SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,                   &
                     SP3,'H','ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,                    &
                     REWRIT)
      ENDIF
      IF (QHR .OR. QTD) THEN
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','ES')
        CALL HPALLOC(IPXBUF,NI*NJ*NK*4,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
                     SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
                     SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(XBUF(1),IUOUT,NI,NJ,NK,-1,CSETIK,                                 &
                      -1,-1,-1,'H','TT')
!_______75N TO 90N
        XBUF(1) = 0.017
!_______60N TO 75N
        XBUF( 1*NI + 1) = 0.017
!_______45N TO 60N
        XBUF( 2*NI + 1) = 0.027
!_______30N TO 45N
        XBUF( 3*NI + 1) = 0.023
!
!_______TROPICS: 30N TO EQ
!
        XBUF(4*NI + 1) = 0.0095
        XBUF(5*NI + 1) = 0.011
!
!_______TROPICS: EQ TO 30S
!
        XBUF(6*NI + 1) = 0.016
        XBUF(7*NI + 1) = 0.017
!_______30S TO 45S
        XBUF( 8*NI + 1) = 0.024
!_______45S TO 60S
        XBUF( 9*NI + 1) = 0.024
!_______60S TO 75S
        XBUF(10*NI + 1) = 0.0105
!_______75S TO 90S
        XBUF(11*NI + 1) = 0.0105
        IER = FSTECR(XBUF(1),YBUF,SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,                      &
                     SNJ,SNK,SP1,SP2,SP3,'H','TT',CSETIK,CSGR,SG1,                      &
                     SG2,SG3,SG4,DATYP,REWRIT)
        IREC = FSTLIR(XBUF(1),IUOUT,NI,NJ,NK,-1,CSETIK,                                 &
                      -1,-1,-1,'H','ES')
!_______75N TO 90N
        XBUF(1) = 0.0100
!_______60N TO 75N
        XBUF( 1*NI + 1) = 0.011
!_______45N TO 60N
        XBUF( 2*NI + 1) = 0.013
!_______30N TO 45N
        XBUF( 3*NI + 1) = 0.013
!
!_______TROPICS: 30N TO EQ
!
        XBUF(4*NI + 1) = 0.006
        XBUF(5*NI + 1) = 0.007
!
!_______TROPICS: EQ TO 30S
!
        XBUF(6*NI + 1) = 0.0095
        XBUF(7*NI + 1) = 0.0100
!_______30S TO 45S
        XBUF( 8*NI + 1) = 0.0125
!_______45S TO 60S
        XBUF( 9*NI + 1) = 0.0125
!_______60S TO 75S
        XBUF(10*NI + 1) = 0.013
!_______75S TO 90S
        XBUF(11*NI + 1) = 0.011
        IER = FSTECR(XBUF(1),YBUF,                                                      &
                     SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,                   &
                     SP3,'H','ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,                    &
                     REWRIT)
      ENDIF
      IF (QTM) THEN
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','TT')
        CALL HPALLOC(IPXBUF,NI*NJ*NK,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
                     SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
                     SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H','TT')
        DO 110 I=1,NJ
           XBUF((I-1)*NI + 1) = 0.080
 110    CONTINUE
!*
!*_______formerly used these widths from 45N-60N and from 45S-60S
!*
!           xbuf(9*NI + 1) = 0.060
!           xbuf(2*NI + 1) = 0.060
!
!_______set widths from 30N-45N and from 30S-45S
!
        xbuf(3*NI + 1) = 0.052
        xbuf(8*NI + 1) = 0.052
!
!_______set widths from 15N-30N and from 15S-30S
!
        xbuf(4*NI + 1) = 0.044
        xbuf(7*NI + 1) = 0.044
!
!_______keep broader functions from 15N to 15S
!
        xbuf(5*NI + 1) = 0.034
        xbuf(6*NI + 1) = 0.034
        IER = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                              &
                     SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
                     'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      ENDIF
      IF (QSSS) THEN
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','TT')
        CALL HPALLOC(IPXBUF,NI*NJ*NK,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
                     SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
                     SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H','TT')
        DO 120 I=1,NJ
           XBUF((I-1)*NI + 1) = 0.030
 120    CONTINUE
        IER = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                              &
                     SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
                     'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      ENDIF
!*
      IF (QBIAS) THEN
        IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','TT')
        CALL HPALLOC(IPXBUF,NI*NJ*NK,IERR,1)
        CALL HPALLOC(IPYBUF,NI*NJ*NK,IERR,1)
        IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
                     SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
                     SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
                                       'TT')
        WRITE(6,625)
 625    FORMAT('SEA-SURFACE TEMPERATURE SATELLITE BIAS (BIAS).',                        &
               ' SETTING FUNCTION WIDTH TO 0.00453 (750 KM)')
        DO 115 I=1,NJ
!           XBUF((I-1)*NI + 1) = 0.006
!           XBUF((I-1)*NI + 1) = 0.0052
           XBUF((I-1)*NI + 1) = 0.00453
 115    CONTINUE
!
!_______now set widths from 60N-90N and from 60S-90S
!       0.0060  corresponds to an e-folding distance of 566 km
!       0.0052  corresponds to an e-folding distance of 653 km
!       0.00453 corresponds to an e-folding distance of 750 km
!       0.00340 corresponds to an e-folding distance of 1000 km
!       0.00113 corresponds to an e-folding distance of 3000 km
!
        xbuf(11*NI + 1) = 0.00113
        xbuf(10*NI + 1) = 0.00113
        xbuf( 9*NI + 1) = 0.00340
!        xbuf(1*NI + 1)  = 0.00113
!        xbuf(1)         = 0.00113
        IER = FSTECR(XBUF,YBUF,SPAK,IUOUT,                                              &
                     SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
                     'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      ENDIF
      CALL HPDEALLC(IPXBUF,IERR,1)
      CALL HPDEALLC(IPYBUF,IERR,1)
!
!
  500 CONTINUE
      IER = FSTFRM(IUCOV)
      IER = FSTFRM(IUOUT)
!
!___END OF JOB, CLOSE ALL FILES
!
      JUNK = EXFIN('SFCSTA',CSTATUS,'SURF-OA')
      IF (CSTATUS .NE. 'OK') CALL ABORT
!
 605  FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',/,A)
      STOP
      END
