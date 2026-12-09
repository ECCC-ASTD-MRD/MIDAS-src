      subroutine prepngg(FLD,FACTLV,IEXLV,IUANL,IUOUT,                                  &
                         ILG,NLATG,NLEV,ISTAT,NLATH,CETIK,NHR,NPACK,                    &
                         CNOMVAR,CTYPV,LEVMB,QFILT,WRK,NONDES,NTRUNC)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      INTEGER ILG,ISTAT,IUANL,IUOUT
      INTEGER NHR,NLATG,NLATH,NLEV,NPACK,I,NONDES,NTRUNC,J
      INTEGER IEXLV(NLEV,ITEMS4)
      INTEGER LEVMB(NLEV)
      REAL    FACTLV(NLEV,ITEMS4)
      REAL    FLD(ILG,NLATG,3)
      REAL WRK(*)
      CHARACTER *12 CETIK
      CHARACTER *1 CTYPV
      CHARACTER *4 CNOMVAR(ITEMS)
      LOGICAL QFILT
!
!AUTEUR -      B. BRASNETT, MAY 1986
!
!REVISION 001  C. THIBEAULT  AVR 91
!              CONVERTIR AUX FICHIERS STANDARDS 1989
!
!OBJECT - THIS SUBROUTINE PREPARES A TRIAL MSL PRESSURE FIELD USING
!         THE HEIGHT FIELDS OF THE LOWEST 3 PRESSURE LEVELS
!         AVAILABLE. THIS SUBROUTINE ALSO PRODUCES THE U AND V WINDS
!         FROM THE 1000MB LEVEL AS TRIAL WINDS TO BE USED IN THE MSL
!         PRESSURE ANALYSIS. TRIAL FIELDS ON A HEMISPHERIC OR GLOBAL
!         DOMAIN MAY BE SPECIFIED. THE LOGICAL VARIABLE QFILT DETER-
!         MINES WHETHER OR NOT A SPECTRAL FILTER WILL BE APPLIED TO
!         THE FIELDS.
!
      include "oalib.cdk90"
!
!ARGUMENTS-
!     E  - FLD    - WORK ARRAY
!     E  - FACTLV - FIELD OF FACTORS FOR THE FILTER
!     E  - IEXLV  - FIELD OF EXPONENTS FOR THE FILTER
!     E  - IUANL  - UNIT NUMBER OF THE INPUT FILE
!     E  - IUOUT  - UNIT NUMBER OF THE OUTPUT FILE
!     E  - ILG    - NUMBER OF POINTS ON A LATITUDE CIRCLE
!     E  - NLATG  - NUMBER OF PARALLELS OF LATITUDE FOR THE GLOBE
!     E  - NLATH  - NUMBER OF PARALLELS OF LATITUDE OF A HEMISPHERE
!     E  - NLEV   - NUMBER OF LEVELS
!    E/S - ISTAT  - ERROR INDICATOR
!     E  - ETIK   - TAG
!     E  - NHR    - HOUR
!     E  - NPACK  - COMPRESSION FACTOR
!     E  - NOMVAR - VARIABLE NAME
!     E  - TYPV   - TYPE OF FIELD (A=ANALYSE, P=PREVISION)
!     E  - LEVMB  - ARRAY OF PRESSURES CORRESPONDING TO LEVELS
!     E  - QFILT  - LOGICAL KEY: SET TO TRUE IF FILTER DESIRED
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM,IP1_ALL
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM,IP1_ALL
!            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
!            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL GGFILN,GGSYM,HAGG
            EXTERNAL SENDMSG, HAPNM
!*
!---------------------------------------------------------------------
!
      INTEGER IHOUR,ITIME,KHEM
      INTEGER IEX,IGX2,IGX3,IGX4,IP1
      INTEGER IER,IREC,IRR,IRV,IT,IVALID,IXX2,KSYM,LEV
      INTEGER LEVX,NKX,NLAT,NPAS
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      REAL    FACT
      CHARACTER *12 CETIKET
      CHARACTER *1 CGRTYP,CTYPVAR
      CHARACTER *4 CNOMX
!
      WRITE(6,*) 'IUANL - ILG - LEVMB - IHO',                                           &
                IUANL,ILG,LEVMB,IHOUR
      KSYM = 1
!
!_____DO U AND V FIELDS FOR ETA=1
!     FILTER WIND COMPONENTS SEPARATELY, ITEMS 1 AND 2
!
      ip1 = 12000
      IREC = FSTINF(IUANL, ILG, NLAT, NKX, -1,' ',IP1, NHR,-1,CTYPV,                    &
                    CNOMVAR(ITEMU))
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0, 5)
        IREC = FSTINF(IUANL, ILG, NLAT, NKX, -1,' ',IP1, NHR,-1,CTYPV,                  &
                      CNOMVAR(ITEMU))
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('OA', 'PREPNGG-CHAMP DESIRE NON DISPONIBLE',                     &
                       1, 'NON')
          WRITE(6,600) IP1,NHR,CTYPV,CNOMVAR(ITEMU)
 600      FORMAT(' SEARCHED FOR IP1=12000 AND IP1=',I9,', NHR=',I5,                     &
                 ', TYPE=',A1,', NAME=',A4)
          RETURN
        ENDIF
      ENDIF
!
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                      &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,                        &
                   KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
      IRR = FSTLIR(FLD(1,1,1),IUANL,ILG,NLAT,NKX,-1,CETIKET,                            &
                   LEVX,IHOUR,-1,CTYPVAR,CNOMVAR(ITEMU))
      IRV = FSTLIR(FLD(1,1,2),IUANL,ILG,NLAT,NKX,-1,CETIKET,                            &
                   LEVX,IHOUR,-1,CTYPVAR,CNOMVAR(ITEMV))
!
      IF(QFILT) THEN
        FACT= FACTLV(1,ITEMU)
        IEX = IEXLV(1,ITEMU)
        IF (KHEM.EQ.0) KSYM = 0
        CALL GGFILN(FLD(1,1,1), FLD(1,1,2), FACT, IEX, ILG,                             &
                    NLATH,NLAT,KHEM,KSYM,ITEMU,1,QFILT,NONDES,NTRUNC)
      ENDIF
!
!_____FINISHED WITH THE PROCESSING OF THE WINDS.  NEXT TRANSFORM WINDS
!     TO A GLOBAL FIELD AND OUTPUT TO THE FILE.
!
      DO 10 IT=1,2
        IF(KHEM .EQ. 1) THEN
          CALL HAGG(FLD(1,1,IT), FLD(1,1,IT), ILG, NLAT, NLATG,                         &
                    KHEM)
          CALL GGSYM(FLD(1,1,IT), ILG, NLAT, NLATG,0.0,KHEM,1)
        ENDIF
        IER = FSTECR(FLD(1,1,IT),WRK,NPACK,IUOUT,                                       &
                     ITIME,IVALID,NPAS,ILG,NLATG,1,LEVMB(1),                            &
                     IHOUR,0,CTYPVAR,CNOMVAR(IT),CETIK,CGRTYP,                          &
                     0,0,0,0,1,.TRUE.)
  10  CONTINUE
!
!_____NOW TEST TO DETERMINE IF THERE IS A PN FIELD AVAILABLE. IF THERE
!     IS, USE IT. IF NOT, ESTIMATE THE PN FIELD USING HEIGHT FIELDS.
!
      IREC = FSTINF(IUANL,ILG,NLAT,NKX,-1,' ',0,NHR,-1,CTYPV,'PN')
      IF (IREC .LT. 0) THEN
        DO 50 LEV=1,3
          IREC = FSTINF(IUANL,ILG,NLAT,NKX,-1,' ',LEVMB(LEV),                           &
                      NHR,-1,CTYPV,CNOMVAR(ITEMZ))
          IF (IREC .LT. 0) THEN
            ISTAT = 0
            CALL SENDMSG('OA', 'PREPNGG-CHAMP DESIRE NON-DISPONIBLE',                   &
                         1, 'NON')
            WRITE(6,*) 'NOT FOUND-CTYPV-CNOM',CTYPV,CNOMVAR(ITEMZ)
            RETURN
          ENDIF
          IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                  &
                       LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,                    &
                       KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,                            &
                       EXT1,EXT2,EXT3)
          IRR = FSTLIR(FLD(1,1,LEV),IUANL,ILG,NLAT,NKX,-1,CETIKET,                      &
                       LEVMB(LEV),IHOUR,-1,CTYPVAR,CNOMVAR(ITEMZ))
  50    CONTINUE
!
!_______SUBROUTINE HAPNM DOES THE CONVERSION FROM THE HEIGHT FIELDS
!       AT THE 3 LOWEST LEVELS TO THE M. S. L. PRESSURE FIELDS.
!
        CALL HAPNM(FLD, ILG, NLATG, LEVMB, NLEV)
      ELSE
        IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                    &
                     LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,                 &
                     IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IRR = FSTLIR(FLD(1,1,1),IUANL,ILG,NLAT,NKX,-1,CETIKET,0,IHOUR,                  &
                     -1,CTYPVAR,'PN')
      ENDIF
!
!_____NOW APPLY A FILTER, TRANSFORM TO A GLOBAL FIELD, AND OUTPUT
!     TO THE OUTPUT FILE.
!
      IF (QFILT) THEN
        FACT = FACTLV(1,2)
        IEX  = IEXLV(1,2)
        IF (KHEM .EQ. 0) KSYM=0
        CALL GGFILN(FLD(1,1,1),FLD(1,1,2),FACT,IEX,ILG,NLATH,NLAT,KHEM,                 &
                    KSYM,ITEMZ,1,QFILT,NONDES,NTRUNC)
      ENDIF
!
      IF(KHEM .EQ. 1) THEN
        CALL HAGG(FLD(1,1,1), FLD(1,1,1), ILG, NLAT, NLATG, KHEM)
        CALL GGSYM(FLD(1,1,1), ILG, NLAT, NLATG, 0.0, KHEM, 1)
      ENDIF
!
      IER = FSTECR(FLD(1,1,1),WRK,NPACK,IUOUT,ITIME,                                    &
                   IVALID,NPAS,ILG,NLATG,1,LEVMB(1),IHOUR,0,                            &
                   CTYPVAR,'PN',CETIK,CGRTYP,0,0,0,0,1,.TRUE.)
!
!_____DO SURFACE TEMPERATURE FIELD
!
      IP1 = 12000
      IREC = FSTINF(IUANL,ILG,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV,'TT')
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0,5)
        IREC = FSTINF(IUANL,ILG,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV,'TT')
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('PREPNGG','CHAMP TT NON DISPONIBLE',1,'NON')
          WRITE(6,600) IP1,NHR,CTYPV,CNOMVAR(ITEMT)
          RETURN
        ENDIF
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                      &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,                   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IRR = FSTLIR(FLD(1,1,1),IUANL,ILG,NLAT,NKX,-1,CETIKET,LEVX,IHOUR,                 &
                   -1,CTYPVAR,'TT')
      IF (QFILT) THEN
        FACT = FACTLV(1,3)
        IEX  = IEXLV(1,3)
        IF (KHEM .EQ. 0) KSYM=0
        CALL GGFILN(FLD(1,1,1),FLD(1,1,2),FACT,IEX,ILG,NLATH,NLAT,                      &
                    KHEM,KSYM,ITEMT,1,QFILT,NONDES,NTRUNC)
      ENDIF
!
      IF(KHEM .EQ. 1) THEN
        CALL HAGG(FLD(1,1,1),FLD(1,1,1),ILG,NLAT,NLATG,KHEM)
        CALL GGSYM(FLD(1,1,1), ILG, NLAT, NLATG, 0.0, KHEM, 1)
      ENDIF
!
      IER = FSTECR(FLD(1,1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,                        &
                   ILG,NLATG,1,LEVMB(1),IHOUR,0,CTYPVAR,'TS',CETIK,                     &
                   CGRTYP,0,0,0,0,1,.TRUE.)
!
!_____DO SURFACE HUMIDITY FIELD
!
      IP1 = 12000
      IREC = FSTINF(IUANL,ILG,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV,                         &
                    CNOMVAR(ITEMH))
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0,5)
        IREC = FSTINF(IUANL,ILG,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV,                       &
                      CNOMVAR(ITEMH))
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('PREPNGG','CHAMP ES NON DISPONIBLE',1,'NON')
          WRITE(6,600) IP1,NHR,CTYPV,CNOMVAR(ITEMH)
          RETURN
        ENDIF
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP,                      &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,                   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IRR = FSTLIR(FLD(1,1,1),IUANL,ILG,NLAT,NKX,-1,CETIKET,LEVX,IHOUR,                 &
                   -1,CTYPVAR,'ES')
      DO 60 I=1,ILG
        DO 55 J=1,NLAT
          FLD(I,J,1) = MAX(0.0, FLD(I,J,1))
          FLD(I,J,1) = MIN(30.0, FLD(I,J,1))
 55     CONTINUE
 60   CONTINUE
      IF (QFILT) THEN
        FACT = 1.0E-8
        IEX  = 2
        IF (KHEM .EQ. 0) KSYM=0
        CALL GGFILN(FLD(1,1,1),FLD(1,1,2),FACT,IEX,ILG,NLATH,NLAT,                      &
                    KHEM,KSYM,ITEMH,1,QFILT,NONDES,NTRUNC)
!
        IF(KHEM .EQ. 1) THEN
          CALL HAGG(FLD(1,1,1),FLD(1,1,1),ILG,NLAT,NLATG,KHEM)
          CALL GGSYM(FLD(1,1,1), ILG, NLAT, NLATG, 0.0, KHEM, 1)
        ENDIF
      ENDIF
!
      IER = FSTECR(FLD(1,1,1),FLD(1,1,1),NPACK,IUOUT,ITIME,IVALID,NPAS,                 &
                   ILG,NLATG,1,LEVMB(1),IHOUR,0,CTYPVAR,'ES',CETIK,                     &
                   CGRTYP,0,0,0,0,1,.TRUE.)
      RETURN
      END
