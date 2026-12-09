!**S/P  RESIDE - COMPUTES RESIDUALS FOR ALL STATIONS, LEVELS
!                AND ITEMS
!
      subroutine reside (BRES,BOBS,AVG,BCOORD,XLAT,XLON,FLD,                            &
                         RAOBER,SATOBER,IUTRL,NPACK,NI,NJ,                              &
                         NUMREP,NLBAND,QNOTRL,LFCST,QBND,ISTAT)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      include "oalabe2.cdk90"
      INTEGER IUTRL,NI,NJ,NPACK,NUMREP
      INTEGER NLBAND,LFCST,ISTAT
      INTEGER BCOORD(3,5,NREPTOT)
      INTEGER BOBS(12,NUMREP),BRES(12,NUMREP)
      REAL    AVG(NLRES,NLBAND,ITEMS)
      REAL    FLD(NI,NJ,5)
      REAL    RAOBER((NLRES*(NLRES+1))/2,NLBAND,ITEMS4)
      REAL    SATOBER((NLRES*(NLRES+1))/2,NLBAND,ITEMS4)
      REAL    XLAT(NI,NJ), XLON(NI,NJ)
      LOGICAL QBND,QNOTRL
!
!AUTHOR   - P.SARRAZIN  JAN 77
!
!REVISION 001 - D. W. SHANTZ  JUN 77 (GAUSSIAN GRID O. A. )
!         002 - H. MITCHELL AND C. THIBEAULT  MAR 83  FTN5
!         003 - H. MITCHELL AND C. THIBEAULT  AUG 83  INTRODUCE
!               VARIABLE DIMENSIONS AND GENERAL CLEAN-UP.
!         004 - M. VALIN AND C. THIBEAULT  OCT 84
!               RESTRUCTURE AND OPTIMIZE O.A.
!
!REVISION 005 - CHARETTE  FEV 88
!               BOUCLE EXTERNE SUR LES HEMISPHERES POUR
!               CALCULER LES RESIDUS DE VENT SELON LA P.S.
!               APPROPRIEE.
!REVISION 006 - B.BRASNETT DEC 88
!               ERREUR D'OBSERVATION DES PNM
!
!REVISION 007 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!REVISION 008 - C. CHARETTE MAI 92
!               ENLEVER LE PARAMETRE ICUT DANS APPEL A TRIAL
!REVISION 009 - J. HALLE FEVRIER 93
!               POINTEUR FICHIER PIVOT
!REVISION 010 - B.BRASNETT APR 93
!               OBSERVATION ERROR FOR ES (SURFACE ANAL)
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!   I/O   - BRES    - PACKED RESIDUALS (SEE PACDATA FOR DESCRIPTION)
!   I/O   - BOBS    - PACKED OBSERVATIONS (SEE PACDATA FOR DESCRIPTION)
!    I    - AVG     - BIAS OF RESIDUALS
!    I    - BCOORD  - VARIOUS INFO. ON STATIONS (LAT-LON-X-Y-LINK)
!    I    - XLAT    - LATITUDES
!    I    - XLON    - LONGITUDES
!    I    - FLD     - WORK FIELD FOR TRIAL
!    I    - RAOBER  - OBSERVATIONAL ERRORS FOR RAWINSONDES
!    I    - SATOBER - OBSERVATIONAL ERRORS FOR SATELLITES
!    I    - IUTRL   - FILE UNIT NO. FOR THE TRIAL FIELD
!    I    - NPACK   - PACKING RATIO
!    I    - NI,NJ   - DIMENSIONS OF THE TRIAL FIELD
!    I    - NLBAND  - NO. OF LATITUDE BANDS
!    O    - QNOTRL  - NO TRIAL FLD KEY
!    I    - LFCST   - HOUR
!    I    - QBND    - LOGICAL KEY, TRUE  = BOUNDARY ADJUSTMENT
!                                  FALSE = NO ADJUSTMENT
!   E/S   - ISTAT   - INDICATEUR D'ERREUR
!
!MODULES  -
            EXTERNAL DFLERMS,DORES,PACDATA,TRIAL,UNPDATA
!*
!-----------------------------------------------------------------------
!
!
!
      include "cdflags.cdk90"
!----------------------------------------------------------------------
!
      INTEGER IDTYP,IFL0,IFL1,IFL2,INITPT
      INTEGER ISTN,IT,JFL0,JFL1,JFL2
      INTEGER I,IHEM, NLEVHU, NLV
      INTEGER K0,LEV,L1,LL1,L2,LL2
      INTEGER BFLAGS2,XFLAG
      REAL    DLAT,DLON,TRFLD,XMISS,XMISST
      REAL    OBSOFF(MAXLEV,ITEMS),OFFNIV(MAXLEV,ITEMS)
      PARAMETER (XMISS=-1000000., XMISST=-4999.)
      LOGICAL QLSTSYM(5),QOFFLEV
!
      include "itmdecl.cdk90"
      include "maxres.cdk90"
!
      include "bitdecl.cdk90"
!*
      DATA QLSTSYM /.TRUE. , .TRUE. , .TRUE. , .TRUE. , .TRUE. /
!-----------------------------------------------------------------------
!
!
!
!_____CALCULER LE NOMBRE DE NIVEAUX DE LA VARIABLE DE L'HUMIDITE
!
      NLEVHU = 0
      DO 10 I=1,NLRES
        IF(LVRES(I) .GE. LIMLVHU) NLEVHU = NLEVHU + 1
  10  CONTINUE
!
      DO 20 IT  = 1,ITEMS
      DO 20 LEV = 1,MAXLEV
        OBSOFF(LEV,IT) = XMISS
        OFFNIV(LEV,IT) = 0.
   20 CONTINUE
!
!*        IF (IHEM.EQ.2 .AND. XLAT.LT.0.0 .OR.
!*     1      IHEM.EQ.3 .AND. XLAT.GE.0.0    ) GO TO 50
!*        X0   = (IX0 - 500000) * .1
!*        Y0   = (IY0 - 500000) * .1
!**
!*        CALL UNPDATA(BRES(1,INX0),ADATA,BFLAGS,OBSERR,ITEMS,
!*     1               LL1,LL2,MAXLEV,NREP)
!
!_____LOOP OVER ALL ITEMS  (PRESENTLY U,V,Z,T,HU)
!     PROCESS U AND V TOGETHER
!
      DO 120 IHEM = 1,2
        QNOTRL = .FALSE.
        DO 100 IT=2,ITEMS
          IF (CITRES(IT) .EQ. 'YY') GO TO 100
          IFL1 = 1
          IFL2 = 2
          JFL1 = 3
          JFL2 = 4
!
          CALL TRIAL(AVG,XLAT,XLON,FLD(1,1,IFL1),FLD(1,1,JFL1),LVRES,                   &
                     IT,CITRES,IUTRL,1,NI,NJ,NPACK,DGRW,                                &
                     QNOTRL,QLSTSYM(IT),NLRES,NLBAND,                                   &
                     LFCST,QBND,IHEM,ISTAT,FLD(1,1,5))
!
          IF(ISTAT.EQ.0) THEN
            WRITE(6,*) 'APPEL A TRIAL DANS RESIDE'
            RETURN
          ENDIF
          IF(QNOTRL) RETURN
!
!_________START PROCESSING LEVELS
!
          NLV = NLRES
          IF(IT .EQ. ITEMH) NLV = NLEVHU
!
          BFLAGS2 = 0
          DO 70 LEV = 1,NLV
            IF(LEV .NE. NLV)                                                            &
              CALL TRIAL(AVG,XLAT,XLON,FLD(1,1,IFL2),FLD(1,1,JFL2),                     &
                         LVRES,IT,CITRES,IUTRL,LEV+1,NI,NJ,                             &
                         NPACK,DGRW,QNOTRL,QLSTSYM(IT),NLRES,NLBAND,                    &
                         LFCST,QBND,IHEM,ISTAT,FLD(1,1,5))
!
            IF(ISTAT.EQ.0) THEN
              WRITE(6,*) 'APPEL A TRIAL DANS RESIDE'
              RETURN
            ENDIF
            IF(QNOTRL) RETURN
!
!___________START PROCESSING STATIONS
!
            DO 50 ISTN=1,NREPTOT
              QOFFLEV = .FALSE.
              L1 = BCOORD(2,1,ISTN)
              L2 = BCOORD(3,1,ISTN)
              INITPT = BCOORD(1,1,ISTN)
!
              LL1 = L1
              LL2 = L2
!
!_____________FOR OFF-LEVEL REPORTS WE WANT TO SET LL1 AND LL2 TO
!             BE ABLE TO DO THE VERTICAL INTERPOLATION.
!
!             1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
!                ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
!
!             2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
!                ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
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
                IF(L1.EQ.0 .OR. L2.EQ.0) QOFFLEV = .TRUE.
!
!_______________GET LAT - LONG COORDINATES OF STATION
!
                K0 = BCOORD(1,2,ISTN)
                DLAT = 0.0001*K0 - 90.0
                IF(DLAT.LT.-0.0001 .AND. IHEM.EQ. 1) GO TO 50
                IF(DLAT.GE.-0.0001 .AND. IHEM.EQ. 2) GO TO 50
                K0 = BCOORD(1,3,ISTN)
                DLON = 0.0001*K0
!
!
!_______________UNPACK OBSERVATION
!
                CALL UNPDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,                &
                             ITEMS,LEV,LEV,MAXLEV,NUMREP)
!
                IF(QOFFLEV) THEN
                  CALL UNPDATA(BOBS(1,INITPT+LEV-LL1),OBSOFF,BFLAGS,                    &
                               OFFNIV,ITEMS,LEV,LEV,MAXLEV,NUMREP)
!                  write(6,*)' reside-istn-lev-lv(lev)-nivo-obs orig ',
!     a                      'l1,l2,ll1,ll2,it ',
!     1                      istn,lev,lvres(lev),OFFNIV(lev,1),
!     2                      (obsoff(lev,i),i=1,items),l1,l2,ll1,ll2,it
                  IF(OBSOFF(LEV,IT).LT.XMISST) THEN
	            XFLAG = 0
		    CALL MVBITS (BOBBOG,0,7,XFLAG,7*MAX0(0,(IT-2)))
		    BFLAGS(2,LEV) = IOR(BFLAGS(2,LEV),XFLAG)
                  ENDIF
                ENDIF
!
!
                IDTYP = IBITS(BFLAGS(1,LEV),0,6)
                IF ( IDTYP.LT.1 .OR.                                                    &
                     IDTYP.GT.MAXIDTP.OR.ADATA(LEV,IT).LT.XMISST) THEN
                  ADATA(LEV,IT)  = XMISS
                  OBSERR(LEV,IT) = 0.0
                  OBSOFF(LEV,IT) = XMISS
                  IF (IT .EQ. 2) THEN
                    ADATA(LEV,1)  = XMISS
                    OBSERR(LEV,1) = 0.0
                    OBSOFF(LEV,1) = XMISS
                  ENDIF
                ELSE
                  CALL DORES(FLD(1,1,IFL1),FLD(1,1,IFL2),RAOBER,SATOBER,                &
                             DLAT,DLON,IDTYP,IT,LEV,NLRES,LVRES,NLBAND,                 &
                             L1,L2,NI,NJ,TRFLD,OBSOFF,CITRES,ITEMS,                     &
                             ISTAT)
                  IF (ISTAT .EQ. 0) THEN
                    WRITE(6,*) 'APPEL A DORES DANS RESIDE'
                    RETURN
                  ENDIF
                  IF (IT.EQ.2) THEN
                    CALL DORES(FLD(1,1,JFL1),FLD(1,1,JFL2),RAOBER,                      &
                               SATOBER,DLAT,DLON,IDTYP,1,LEV,NLRES,                     &
                               LVRES,NLBAND,L1,L2,NI,NJ,TRFLD,OBSOFF,                   &
                               CITRES,ITEMS,ISTAT)
                    IF (ISTAT .EQ. 0) THEN
                      WRITE(6,*) 'APPEL A DORES DANS RESIDE'
                      RETURN
                    ENDIF
                  ENDIF
!
                  IF (CITRES(IT) .EQ. 'PN') THEN
                    IF(TRFLD .LT. 1000. .AND. ADATA(LEV,ITEMZ) .LT. 0.0                 &
                      .AND. (IDTYP .EQ.  5 .OR. IDTYP .EQ.  6 .OR.                      &
                             IDTYP .EQ. 12 .OR. IDTYP .EQ. 13))                         &
                             BFLAGS(1,LEV) = IBSET(BFLAGS(1,LEV),9)
                  ENDIF
                  IF (CITRES(ITEMZ) .EQ. 'PN') THEN
                    IF (IT .EQ. ITEMV) THEN
                      IF ((IDTYP .EQ. 6 .OR. IDTYP .EQ. 12) .AND.                       &
                            OBSERR(LEV,IT) .NE. 0.0) THEN
                            OBSERR(LEV,ITEMU) = 32.0
                            OBSERR(LEV,ITEMV) = 32.0
                      ENDIF
                    ENDIF
                    IF (IT .EQ. ITEMH) THEN
                      OBSERR(LEV,IT) = 4.50
                    ENDIF
                  ENDIF
!
!_________________CONDITIONS POUR TEST ASYMMETRIQUE A 1000MB POUR
!                 BATEAUX ET BOUEES
!
                  IF   ((IDTYP.EQ.2 .OR. IDTYP.EQ.6 .OR.                                &
                         IDTYP.EQ.12 .OR. IDTYP.EQ.13) .AND.                            &
                        (CITRES(IT).EQ.'GZ') .AND. (LVRES(LEV).EQ.1000)                 &
                         .AND. (TRFLD .LT. 0.)                                          &
                         .AND. (ADATA(LEV,ITEMZ) .LT. 0.))                              &
                    BFLAGS(1,LEV) = IBSET(BFLAGS(1,LEV),9)
                ENDIF
!
!_______________PACK RESIDUALS AND ASSOCIATED OBSERVATION ERRORS
!               AND FLAGS
                IF (CITRES(IT) .EQ. 'PN') OBSERR(LEV,IT) = 0.5
                IF (CITRES(IT) .EQ. 'UV') OBSERR(LEV,IT) = 2.75
                IF (CITRES(IT) .EQ. 'SD') OBSERR(LEV,IT) = 6.0
                IF (CITRES(IT) .EQ. 'DM') OBSERR(LEV,IT) = 1.0
!
                CALL PACDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,                &
                             ITEMS,LEV,LEV,MAXLEV,NUMREP)
!
!_______________ECRIRE LES OBSERVATIONS EXTRAPOLEES DANS BOBS
!
                IF(QOFFLEV) THEN
!                  write(6,*)' reside-istn-lev-lv(lev)-nivo-obs xtrp ',
!     a                      'l1,l2,ll1,ll2,it ',
!     1                      istn,lev,lvres(lev),offniv(lev,1),
!     2                      (obsoff(lev,i),i=1,items),l1,l2,ll1,ll2,it
                  CALL PACDATA(BOBS(1,INITPT+LEV-LL1),OBSOFF,BFLAGS,                    &
                               OFFNIV,ITEMS,LEV,LEV,MAXLEV,NUMREP)
                ENDIF
              ENDIF
!
!_____________NEXT  STATION
!
   50       CONTINUE
            IFL0 = IFL1
            IFL1 = IFL2
            IFL2 = IFL0
            JFL0 = JFL1
            JFL1 = JFL2
            JFL2 = JFL0
!
!___________NEXT LEVEL
!
   70     CONTINUE
!
!_________NEXT ITEM
!
  100   CONTINUE
!
!_______NEXT HEMISPHERE
!
  120 CONTINUE
!
  620 FORMAT (//' WARNING, DEFAULT OBS ERRORS HAVE BEEN USED, VALUES ON                 &
      DISK MAY BE BAD OR FILE IS MISSING'//)
  630 FORMAT ('0',A10,'OBS ERROR VARIANCES')
  640 FORMAT ('0  LEVEL',6X,11I7,//,16X,11F7.2)
  650 FORMAT ('0     ERROR     OFF LEVELS NOT PROCESSED PROPERLY',2I10)
  665 FORMAT(' APPLYING ASYMMETRIC TEST TO OBSERV',                                     &
             'ATION AT LAT=',F5.2,', LONG=',F6.2,                                       &
             ', OBSERVED RESIDUAL=',F5.2)
!
      RETURN
      END
