!**S/P  RSFCRES - FOR A SURFACE ANALYSIS (REGIONAL CASE)
!                 COMPUTES RESIDUALS FOR ALL STATIONS AND ITEMS
!
      subroutine rsfcres (BRES,BOBS,BCOORD,IUTRL,NUMREP,QNOTRL,ISTAT,                   &
                          XLON,NITRL,NJTRL)
 
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
      INTEGER IUTRL,NUMREP,IUBAKR,NITRL,NJTRL
      INTEGER ISTAT
      INTEGER BCOORD(3,5,NREPTOT)
      INTEGER BOBS(12,NUMREP),BRES(12,NUMREP)
      REAL    XLON(NITRL,NJTRL)
      LOGICAL QNOTRL
!
!AUTHOR   - B. Brasnett  Oct. 2001 (Based on routine reside)
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!   I/O   - BRES    - PACKED RESIDUALS (SEE PACDATA FOR DESCRIPTION)
!   I/O   - BOBS    - PACKED OBSERVATIONS (SEE PACDATA FOR DESCRIPTION)
!    I    - BCOORD  - VARIOUS INFO. ON STATIONS (LAT-LON-X-Y-LINK)
!    I    - RAOBER  - OBSERVATIONAL ERRORS FOR RAWINSONDES
!    I    - SATOBER - OBSERVATIONAL ERRORS FOR SATELLITES
!    I    - IUTRL   - FILE UNIT NO. FOR THE TRIAL FIELD
!    I    - IUBAKR  - UNIT NUMBER OF ASCII FILE CONTAINING BACKGROUND
!                     VALUES INTERPOLATED TO STATIONS
!   E/S   - ISTAT   - INDICATEUR D'ERREUR
!    I    - XLON    - LONGITUDES OF EVERY POINT ON THE TRIAL FIELD GRID
!    I    - NITRL,NJTRL - NUMBER OF POINTS IN THE X AND Y DIRECTIONS
!                         FOR TRIAL FIELD GRID
!
!MODULES  -
      INTEGER FSTINF,FSTPRM,FSTLIR,EZQKDEF,EZSETOPT,GDLLSVAL,GDLLWDVAL
      INTEGER FSTOPI
      EXTERNAL FSTINF,FSTPRM,FSTLIR,EZQKDEF,EZSETOPT,GDLLSVAL,GDLLWDVAL
      EXTERNAL PACDATA,UNPDATA,FSTOPI
!*
!-----------------------------------------------------------------------
!
!
!
      include "cdflags.cdk90"
!----------------------------------------------------------------------
!
      INTEGER IDTYP,IFL0,IFL1,IFL2,INITPT,BFLAGS2,XFLAG
      INTEGER IT,JFL0,JFL1,JFL2,K0,LEV,L1,LL1,L2,LL2,IHEM
      REAL    XMISS,XMISST,DLAT,DGTORD,THETA,UUTRL,VVTRL
      PARAMETER (XMISS=-1000000., XMISST=-4999.)
      INTEGER IER,IREC,IP2,IP3,LEVEL,DATYP,NBITS,NIX,NJX,NKX,IREC2
      INTEGER IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3
      INTEGER STIME,SVALID,NPAS,DIM,NI,NJ,NK,ISTN,GDGEM
      CHARACTER *1 CGRTYP,CTYP
      CHARACTER *4 CNOM
      CHARACTER *12 CETIK
      REAL    XLATT(*),XLONT(*),TAR(*),ZGEM(*),TAR2(*),ZGEM2(*)
      POINTER (IPILAT,XLATT)
      POINTER (IPILON,XLONT)
      POINTER (IPITAR,TAR)
      POINTER (IPZGEM,ZGEM)
      POINTER (IPITAR2,TAR2)
      POINTER (IPZGEM2,ZGEM2)
!
      include "itmdecl.cdk90"
      include "maxres.cdk90"
!
!-----------------------------------------------------------------------
!
!
      IER = FSTOPI('MSGLVL',2,0)
!
      IF (NREPTOT .GT. 0) THEN
        CALL HPALLOC(IPILAT,NREPTOT,IER,1)
        CALL HPALLOC(IPILON,NREPTOT,IER,1)
        CALL HPALLOC(IPITAR,NREPTOT,IER,1)
        CALL HPALLOC(IPITAR2,NREPTOT,IER,1)
      ENDIF
!
!_____STORE COORDINATES OF TARGET POINTS IN VECTORS XLATT, XLONT
!
      DO 5 ISTN = 1,NREPTOT
        XLATT(ISTN) = 0.01*FLOAT(BCOORD(1,2,ISTN)/100 - 9000)
        XLONT(ISTN) = 0.01*FLOAT(BCOORD(1,3,ISTN)/100)
 5    CONTINUE
      LEV = 1
!
!_____LOOP OVER ALL ITEMS  (PRESENTLY U,V,Z,T,HU)
!     PROCESS U AND V TOGETHER
!
      QNOTRL = .FALSE.
      DO 100 IT=3,ITEMS
        IF (CITRES(IT) .NE. 'YY') THEN
          IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CITRES(IT))
          IF (IREC .LT. 0) THEN
!
!_______FILE EMPTY, ABORT
!
            WRITE (6,610)CITRES(IT),IUTRL
 610        FORMAT('FIELD ',A4,' NOT FOUND ON UNIT NUMBER',I6)
            QNOTRL = .TRUE.
          ELSE
            IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,                &
                         LEVEL,IP2,IP3,CTYP,CNOM,CETIK,CGRTYP,IG1,IG2,                  &
                         IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
            DIM = NIX*NJX
            CALL HPALLOC(IPZGEM,DIM,IER,1)
            IER = FSTLIR(ZGEM,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,                   &
                         CNOM)
!
!_________DEFINE INPUT GRID
!
            GDGEM = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUTRL)
            IER = EZSETOPT('INTERP_DEGREE','LINEAR')
            IF (NREPTOT .GT. 0) THEN
              IER = GDLLSVAL(GDGEM,TAR,ZGEM,XLATT,XLONT,NREPTOT)
            ENDIF
            DO 10 ISTN = 1,NREPTOT
              L1 = BCOORD(2,1,ISTN)
              L2 = BCOORD(3,1,ISTN)
              INITPT = BCOORD(1,1,ISTN)
!
              LL1 = L1
              LL2 = L2
!
!           1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
!              ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
!
!           2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
!              ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
!
              IF (LL1 .EQ. 0) THEN
                LL1 = L2-1
                LL2 = LL1
              ENDIF
              IF (LL2 .EQ. 0) THEN
                LL2 = LL1
              ENDIF
!
              IF (LEV .GE. LL1 .AND. LEV .LE. LL2) THEN
!
!_____________UNPACK OBSERVATION
!
                CALL UNPDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,                &
                             ITEMS,LEV,LEV,MAXLEV,NUMREP)
!
                IDTYP = IBITS(BFLAGS(1,LEV),0,6)
                IF ( IDTYP.LT.1 .OR.                                                    &
                     IDTYP.GT.MAXIDTP.OR.ADATA(LEV,IT).LT.XMISST) THEN
                  ADATA(LEV,IT)  = XMISS
                  OBSERR(LEV,IT) = 0.0
                ELSE
                  ADATA(LEV,IT) = ADATA(LEV,IT) - TAR(ISTN)
!
!_______________FOR SST ANALYSIS, SET OBSERVATIONAL ERROR
!
                  IF (CITRES(ITEMT) .EQ. 'TM') THEN
                    IF (IDTYP .EQ. 6) OBSERR(LEV,IT) = 0.64
                    IF (IDTYP .EQ. 7) OBSERR(LEV,IT) = 6.0
                    IF (IDTYP .EQ. 8) OBSERR(LEV,IT) = 0.8
                    IF (IDTYP .EQ. 10) OBSERR(LEV,IT) = 1.0
                    IF (IDTYP .EQ. 11) OBSERR(LEV,IT) = 1.0
!                   TYPE 12 - BUOY
                    IF (IDTYP .EQ. 12) OBSERR(LEV,IT) = 0.49
!                   TYPE 13 - DRIFTER
                    IF (IDTYP .EQ. 13) OBSERR(LEV,IT) = 0.36
!                   TYPE 15 - WSAT
                    IF (IDTYP .EQ. 15) OBSERR(LEV,IT) = 0.8
!                   TYPE 17 - AMSR
                    IF (IDTYP .EQ. 17) OBSERR(LEV,IT) = 0.8
!                   TYPE 18 - BATHY
                    IF (IDTYP .EQ. 18) OBSERR(LEV,IT) = 0.09
!                   TYPE 20 - TRMM
                    IF (IDTYP .EQ. 20) OBSERR(LEV,IT) = 1.21
!                   TYPE 21 - ATSR - DAY
                    IF (IDTYP .EQ. 21) OBSERR(LEV,IT) = 0.8
!                   TYPE 22 - ATSR - NIGHT
                    IF (IDTYP .EQ. 22) OBSERR(LEV,IT) = 0.16
!                   TYPE 23 - MCSST - DAY
                    IF (IDTYP .EQ. 23) OBSERR(LEV,IT) = 1.0
!                   TYPE 24 - MCSST - NIGHT
                    IF (IDTYP .EQ. 24) OBSERR(LEV,IT) = 0.64
                  ENDIF
!
!_______________FOR PRECIPITATION ANALYSIS, SET OBSERVATIONAL ERROR
!
                  IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'PR') THEN
!
!___________________SPECIFY THE OBSERVATIONAL ERROR VARIANCE
!
                    OBSERR(LEV,IT) = 0.02
!jfm
!                    OBSERR(LEV,IT) = 0.60*0.60
!jfm
                  ENDIF
                  IF (CITRES(IT) .EQ. 'PN') THEN
                    IF(TAR(ISTN) .LT. 1000.                                             &
                      .AND. ADATA(LEV,ITEMZ) .LT. 0.0                                   &
                      .AND. (IDTYP .EQ.  5 .OR. IDTYP .EQ.  6 .OR.                      &
                             IDTYP .EQ. 12 .OR. IDTYP .EQ. 13))                         &
                             BFLAGS(1,LEV) = IBSET(BFLAGS(1,LEV),9)
                  ENDIF
                  IF (CITRES(ITEMZ) .EQ. 'PN' .OR.                                      &
                      CITRES(ITEMT) .EQ. 'TS' .OR.                                      &
                      CITRES(ITEMT) .EQ. 'TT2M') THEN
                    IF (IT .EQ. ITEMH) THEN
                      IF (CITRES(ITEMH) .EQ. 'TD') THEN
                        OBSERR(LEV,IT) = 4.0
                      ELSE
                        OBSERR(LEV,IT) = 4.50
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF
!
!_____________PACK RESIDUALS AND ASSOCIATED OBSERVATION ERRORS
!             AND FLAGS
!
                IF (CITRES(IT) .EQ. 'PN')   OBSERR(LEV,IT) = 0.5
                IF (CITRES(IT) .EQ. 'UV')   OBSERR(LEV,IT) = 2.75
                IF (CITRES(IT) .EQ. 'SD')   OBSERR(LEV,IT) = 6.0
                IF (CITRES(IT) .EQ. 'DM')   OBSERR(LEV,IT) = 1.0
                IF (CITRES(IT) .EQ. 'TS')   OBSERR(LEV,IT) = 2.25
                IF (CITRES(IT) .EQ. 'TT2M') OBSERR(LEV,IT) = 2.25
                IF (CITRES(IT) .EQ. 'HR')   OBSERR(LEV,IT) = 0.01
!
                CALL PACDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,                &
                             ITEMS,LEV,LEV,MAXLEV,NUMREP)
              ENDIF
 10         CONTINUE
            CALL HPDEALLC(IPZGEM,IER,1)
          ENDIF
        ENDIF
!
!_______NEXT ITEM
!
 100  CONTINUE
!
!_____now do winds if required
!
      IF (CITRES(1) .EQ. 'UU') THEN
        IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','UU')
        IREC2 = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','VV')
        IF (IREC .LT. 0 .OR. IREC2 .LT. 0) THEN
!
!_______FILE EMPTY, ABORT
!
          WRITE (6,620)IUTRL
 620      FORMAT('UU AND VV FIELDS NOT FOUND ON UNIT NUMBER',I6)
          QNOTRL = .TRUE.
        ELSE
          DGTORD = ACOS(-1.)/180.
          IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,                  &
                       LEVEL,IP2,IP3,CTYP,CNOM,CETIK,CGRTYP,IG1,IG2,                    &
                       IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          DIM = NIX*NJX
          CALL HPALLOC(IPZGEM,DIM,IER,1)
          CALL HPALLOC(IPZGEM2,DIM,IER,1)
          IER = FSTLIR(ZGEM2,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,                    &
                       'VV')
          IER = FSTLIR(ZGEM,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,                     &
                       'UU')
          GDGEM = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUTRL)
          IER = EZSETOPT('INTERP_DEGREE','LINEAR')
!
!_________interpolate u and v components as a vector and convert
!         to meteorological speed and direction
!
          ier = gdllwdval(gdgem,tar,tar2,zgem,zgem2,xlatt,xlont,                        &
                          nreptot)
          DO 20 ISTN = 1,NREPTOT
            L1 = BCOORD(2,1,ISTN)
            L2 = BCOORD(3,1,ISTN)
            INITPT = BCOORD(1,1,ISTN)
 
            LL1 = L1
            LL2 = L2
!
!           1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
!              ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
!
!           2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
!              ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
!
            IF (LL1 .EQ. 0) THEN
              LL1 = L2-1
              LL2 = LL1
            ENDIF
            IF (LL2 .EQ. 0) THEN
              LL2 = LL1
            ENDIF
!
            IF (LEV .GE. LL1 .AND. LEV .LE. LL2) THEN
!
!_______________UNPACK OBSERVATION
!
              CALL UNPDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,                  &
                           ITEMS,LEV,LEV,MAXLEV,NUMREP)
!
              IDTYP = IBITS(BFLAGS(1,LEV),0,6)
              IF ( IDTYP.LT.1 .OR.                                                      &
                   IDTYP.GT.MAXIDTP.OR.ADATA(LEV,2).LT.XMISST) THEN
                ADATA(LEV,2)  = XMISS
                OBSERR(LEV,2) = 0.0
                ADATA(LEV,1)  = XMISS
                OBSERR(LEV,1) = 0.0
              ELSE
                IF (XLATT(ISTN) .GE. -0.0001) THEN
                  THETA=(DGRW + XLONT(ISTN) - TAR2(ISTN))*DGTORD
                ELSE
                  THETA=(-DGRW+180. - XLONT(ISTN) - TAR2(ISTN))*DGTORD
                ENDIF
                UUTRL = TAR(ISTN)*COS(THETA)
                VVTRL = TAR(ISTN)*SIN(THETA)
                ADATA(LEV,2) = ADATA(LEV,2) - VVTRL
                ADATA(LEV,1) = ADATA(LEV,1) - UUTRL
                OBSERR(LEV,ITEMU) = 32.0
                OBSERR(LEV,ITEMV) = 32.0
                IF (IDTYP .EQ. 5) THEN
                  OBSERR(LEV,ITEMU) = 25.0
                  OBSERR(LEV,ITEMV) = 25.0
                ENDIF
              ENDIF
!
!_____________PACK RESIDUALS AND ASSOCIATED OBSERVATION ERRORS
!             AND FLAGS
!
              CALL PACDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,                  &
                           ITEMS,LEV,LEV,MAXLEV,NUMREP)
            ENDIF
 20       CONTINUE
          CALL HPDEALLC(IPZGEM,IER,1)
          CALL HPDEALLC(IPZGEM2,IER,1)
        ENDIF
      ENDIF
!
      IF (NREPTOT .GT. 0) THEN
        CALL HPDEALLC(IPILAT,IER,1)
        CALL HPDEALLC(IPILON,IER,1)
        CALL HPDEALLC(IPITAR,IER,1)
        CALL HPDEALLC(IPITAR2,IER,1)
      ENDIF
!
      IER = FSTOPI('MSGLVL',6,0)
      RETURN
      END
