      subroutine trial (AVG,XLAT,XLON,FLD,FLD2,LVRES,IT,CITRES,                         &
                        IUTRL,LEV,NNI,NNJ,NPACK,DGRW,QNOTRL,QLSTSYM,                    &
                        NLRES,NLBAND,LFCST,QBND,IHEM,ISTAT,WKFLD)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER IHEM,ISTAT
      INTEGER IT,IUTRL,LEV,LFCST,NNI,NNJ,NPACK,NLRES,NLBAND
      INTEGER LVRES(*)
      REAL    DGRW
      REAL    AVG(NLRES,NLBAND,ITEMS)
      REAL    FLD(*), FLD2(*)
      REAL    WKFLD(*)
      REAL    XLAT(NNI*NNJ), XLON(NNI*NNJ)
      LOGICAL QBND,QLSTSYM, QNOTRL
      CHARACTER *4 CITRES(ITEMS)
!
!AUTHOR   - P.SARRAZIN  JAN 77
!
!REVISION 001 - D. W. SHANTZ  JUN 77 (GAUSSIAN GRID O. A.)
!
!         002 - H. MITCHELL AND C. THIBEAULT  NOV 83
!               INTRODUCE VARIABLES DIMENSION AND GENERAL CLEAN-UP
!
!         003 - M. VALIN AND C. THIBEAULT  OCT 84
!               RESTRUCTURE AND OPTIMIZE O.A.
!
!REVISION 004 - C CHARETTE  FEV 88
!               APPELS A GGWROT SELON IHEM
!               ECRITURE DES CHAMPS D'ESSAI QUAND IHEM = 1
!               (APRES BNDADJ ET BIAS )DANS LES COORDONNEES
!               LAT LON POUR U,V. AU LIEU DE P.S. COMME AVANT.
!
!REVISION 005 - C. THIBEAULT  AVR 91
!               CONVERSION AUX FICHIERS STANDARDS 1989
!REVISION 006 - C. CHARETTE MAI 92
!               ENLEVER LE PARAMETRE ICUT DANS APPEL A FSTECR
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!   I     - AVG     - BIAS OF RESIDUALS
!   I     - XLAT    - LATITUDES
!   I     - XLON    - LONGITUDES
!   I     - FLD     - TRIAL FIELD USED FOR V,GZ,T,TD
!   I     - FLD2    - TRIAL FIELD USED FOR U
!   I     - LVRES   - LIST OF LEVELS
!   I     - IT      - ITEM NUMBER
!   I     - CITRES  - LIST OF ITEMS
!   I     - IUTRL   - FILE UNIT NO. FOR THE TRIAL FIELD
!   I     - LEV     - LEVEL NUMBER
!   I     - NNI,NNJ - DIMENSIONS OF THE TRIAL FIELDS
!   I     - NPACK   - PACKING RATIO
!   I     - DGRW    - ANGLE BETWEEN THE X-AXIS AND GREENWICH
!   I     - QNOTRL  - LOGICAL SWITCH, .TRUE.  = TRIAL MISSING
!                                     .FALSE. = TRIAL AVAILABLE
!   I     - QLSTSYM - LOGICAL SWITCH, .TRUE.  = SYMMETRICAL
!                                     .FALSE. = ANTI=SYMMETRICAL
!   I     - NLRES   - NUMBER OF LEVELS OF RESIDUAL
!   I     - NLBAND  - NUMBER OF LATITUDE BANDS
!   I     - LFCST   - LENGTH OF FORECAST
!   I     - QBND    - LOGICAL SWITCH, TRUE  = BOUNDARY ADJUSTMENT
!                                     FALSE = NO ADJUSTMENT
!   I     - IHEM    - HEMISPHERE, 1=NORTH  2=SOUTH
!  E/S    - ISTAT   - INDICATEUR D'ERREUR
!   I     - WKFLD   - CHAMP DE TRAVAIL
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL BNDADJ,GGWROT,INTHOR1,LATID
!*
!-----------------------------------------------------------------------
!
!
      include "bitdecl.cdk90"
      include "itmdecl.cdk90"
      include "valxy2.cdk90"
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBIT,SWA,UBC
      INTEGER I,IER,IGX1,IGX2,IGX3,IGX4,IPX3,IR,IREC
      INTEGER LAT1,LAT2,LEVX,LFCSIN
      INTEGER NI,NJ,NKX,NXX
      INTEGER IGX12,IGX22,IGX32,IGX42,IPX32,IREC2,LEVX2
      INTEGER LFCSIN2,NI2,NJ2,NKX2,NXX2
      REAL    AV,DATIN,DLAT,DXX,FACT
      REAL    DATIN2,DXX2
      CHARACTER *12 CETIKIN,CETIK2
      CHARACTER *4 CNOMX,CNOMX2
      CHARACTER *1 CIGRTYX,CIGTYX2,CTYPIN,CTYPIN2
!
!------------------------------------------------------------------
!
!_____READ TRIAL FIELD (5) U,V,Z,T,HU
!     DO WINDS SEPARATELY (V-COMP. IN FLD(I,J,1), U-COMP. IN FLD(I,J,2))
!     CONVERT WINDS TO POLAR STEREOGRAPHIC COMPONENTS
!
!     CHECK FOR MISSING TRIAL FIELDS AND DATE AND LABEL NOT MATCHING
!     IF IREC IS LESS THAN ZERO FIELD IS MISSING
!     CALL FSTPRM IF LABEL OR DATE DOES NOT MATCH
!
      IREC = FSTINF (IUTRL,NI,NJ,NKX,-1,' ',LVRES(LEV),                                 &
                     LFCST,-1,' ',CITRES(IT))
      IF (IREC.GE.0 .AND. NI.EQ.NNI .AND. NJ.EQ.NNJ) THEN
        IER = FSTPRM (IREC,DATIN,DXX,NXX,NI,NJ,NKX,NBIT,DTYP,LEVX,                      &
                      LFCSIN,IPX3,CTYPIN,CNOMX,CETIKIN,CIGRTYX,IGX1,                    &
                      IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      ELSE
        QNOTRL = .TRUE.
        RETURN
      ENDIF
!
      IR = FSTLIR (FLD(1),IUTRL,NI,NJ,NKX,-1,CETIKIN,LEVX,                              &
                   LFCSIN,-1,CTYPIN,CNOMX)
!
!_____READ U
!
      IF (IT .EQ. ITEMV) THEN
        IREC2 = FSTINF (IUTRL,NI2,NJ2,NKX2,-1,' ',LVRES(LEV),                           &
                        LFCST,-1,' ',CITRES(ITEMU))
        IF (IREC2.GE.0 .AND. NI2.EQ.NNI .AND. NJ2.EQ.NNJ) THEN
          IER = FSTPRM (IREC2,DATIN2,DXX2,NXX2,NI2,NJ2,NKX2,NBIT,DTYP,                  &
                        LEVX2,LFCSIN2,IPX32,CTYPIN2,CNOMX2,CETIK2,                      &
                        CIGTYX2,IGX12,IGX22,IGX32,IGX42,SWA,LNG,DLTF,                   &
                        UBC,EXT1,EXT2,EXT3)
        ELSE
          QNOTRL = .TRUE.
          RETURN
        ENDIF
!
        IR = FSTLIR (FLD2(1),IUTRL,NI2,NJ2,NKX2,-1,CETIK2,LEVX2,                        &
                     LFCSIN2,-1,CTYPIN2,CNOMX2)
      ENDIF
!
!_____FAIRE LES OPERATION SUIVANTES SEULEMENT A LA PREMIERE PASSE
!     DANS TRIAL (IE LORSQUE IHEM .EQ. 1)
!     ET SEULEMENT POUR L'ANALYSE HEM/GLOBALE.
!
      IF( IHEM.EQ.1 .AND. CGTPTRL.NE.'Z') THEN   ! BIAS BNDABJ ECRIRE
!
!_____ADD BIAS TO OTHER TRIAL FIELDS
!
        DO 10 I=1,NI*NJ
          DLAT = XLAT(I)
          CALL LATID (FACT,LAT1,LAT2,DLAT,NLBAND)
          AV = (1.0-FACT)*AVG(LEV,LAT1,IT)+FACT*AVG(LEV,LAT2,IT)
!
!_________BECAUSE ANTI SYMMETRY HAS BEEN ASSUMED ON ITEMV TRIAL FLDS
!         WE ASSUME THE SAME THING FOR THE BIAS WHEN DLAT IS NEGATIVE
!
          IF (IT.EQ.ITEMV .AND. DLAT.LT.0.) AV = -AV
          FLD(I) = FLD(I) + AV
!
          IF (IT .EQ. ITEMV) THEN
            AV = (1.0-FACT)*AVG(LEV,LAT1,ITEMU)+FACT*                                   &
                 AVG(LEV,LAT2,ITEMU)
            FLD2(I) = FLD2(I) + AV
          ENDIF
   10   CONTINUE
!
        IF (QBND) CALL BNDADJ(FLD,XLAT,NI*NJ,IT,LEV)
!
!_______WARNING IF PACKING IS NEEDED, A WORK ARRAY MUST BE PROVIDED
!
        IER = FSTECR (FLD(1),WKFLD,NPACK,IUTRL,DATIN,DXX,NXX,                           &
                      NI,NJ,1,LVRES(LEV),LFCST,0,CTYPIN,CNOMX,                          &
                      CETIKIN,CIGRTYX,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
        IF (IT.EQ.ITEMV.AND.QBND) CALL BNDADJ(FLD2,XLAT,NI*NJ,ITEMU,LEV)
!
        IF( IT.EQ.ITEMV) THEN       ! U
          IER = FSTECR (FLD2(1),WKFLD,NPACK,IUTRL,DATIN,DXX2,NXX2,                      &
                        NI2,NJ2,1,LVRES(LEV),LFCST,0,CTYPIN2,CNOMX2,                    &
                        CETIK2,CIGTYX2,IGX12,IGX22,IGX32,IGX42,1,                       &
                        .TRUE.)
        ENDIF    !  U
!
      ENDIF      ! BIAS BNDADJ ECRIRE
!
!_____INTERPOLATE WIND COMPONENTS TO POLAR STEREOGRAPHIC GRID AND
!     SETUP FIELDS FOR INTERPOLATION
!
      IF ((CIGRTYX.EQ.'L' .OR. CIGRTYX.EQ.'G' .OR. CIGRTYX.EQ.'A' .OR.                  &
           CIGRTYX.EQ.'B' .OR. CGTYPX .EQ. 'E'.OR. CGTYPX .EQ.'F').AND. IT.EQ.ITEMV     &
          .AND. .NOT.(CGTPTRL.EQ. 'Z' .AND.                                             &
                     (CGTYPX .EQ. 'N' .OR. CGTYPX .EQ. 'S'))) THEN
        IF(IHEM .EQ. 1 ) THEN                ! VENT SUR PS NORD
          CALL GGWROT(FLD2(1),FLD(1),XLON,NNI,NNJ,DGRW,1)
        ELSEIF(IHEM .EQ. 2 ) THEN            ! VENT SUR PS SUD
          CALL GGWROT(FLD2(1),FLD(1),XLON,NNI,NNJ,-DGRW+180.,2)
        ENDIF
        IF(.NOT. QNOTRL) THEN
          CALL INTHOR1(FLD2,NNI,NNJ,IUTRL,IGX1,IGX2,IGX3,IGX4,QLSTSYM,                  &
                       ISTAT)
          IF (ISTAT .EQ. 0) THEN
            WRITE(6,*) 'APPEL A INTHOR1 DANS TRIAL'
            RETURN
          ENDIF
        ENDIF
      ENDIF
!
      IF(.NOT. QNOTRL) THEN
        CALL INTHOR1(FLD,NNI,NNJ,IUTRL,IGX1,IGX2,IGX3,IGX4,QLSTSYM,                     &
                     ISTAT)
        IF (ISTAT .EQ. 0) THEN
          WRITE(6,*) 'APPEL A INTHOR1 DANS TRIAL'
          RETURN
        ENDIF
      ENDIF
!
      RETURN
      END
