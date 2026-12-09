      SUBROUTINE PREPNRG(FLD,IUANL,IUOUT,IX,IY,NLEV,ISTAT,                              &
                         CETIK,NHR,NPACK,CTYPV,LEVMB,WRK)
!
      include "impnone.cdk90"
      INTEGER IX,ISTAT,IUANL,IUOUT,NHR,IY,NLEV,NPACK
      INTEGER LEVMB(NLEV)
      REAL    FLD(IX,IY)
      REAL    WRK(*)
      CHARACTER *12 CETIK
      CHARACTER *1 CTYPV
!
!AUTHOR - B. BRASNETT, SEPTEMBER 1993
!
!OBJECT - THIS SUBROUTINE PREPARES TRIAL FIELDS FOR THE MSL ANALYSIS.
!         THERE IS NO SPECIFIC GRID ASSUMED BY THE CODE, HOWEVER THE
!         ROUTINE IS WRITTEN TO PROVIDE TRIAL FIELDS TO THE REGIONAL
!         ANALYSIS OF PN, TS AND ES AT THE SURFACE
!
      include "oalib.cdk90"
!
!ARGUMENTS-
!     E  - FLD    - WORK ARRAY FOR HOLDING FIELDS
!     E  - IUANL  - UNIT NUMBER OF THE INPUT FILE
!     E  - IUOUT  - UNIT NUMBER OF THE OUTPUT FILE
!     E  - IX     - FIRST DIMENSION OF ARRAY FLD
!     E  - IY     - SECOND DIMENSION OF ARRAY FLD
!     E  - NLEV   - NUMBER OF LEVELS
!    E/S - ISTAT  - ERROR INDICATOR
!     E  - CETIK  - ETIQUETTE
!     E  - NHR    - HOUR (IP2 KEY OF RECORDS TO BE SEARCHED FOR)
!     E  - NPACK  - COMPRESSION FACTOR
!     E  - CTYPV  - TYPE OF FIELD (A=ANALYSE, P=PREVISION)
!     E  - LEVMB  - ARRAY OF PRESSURES CORRESPONDING TO LEVELS
!     E  - WRK    - WRK ARRAY FOR FSTECR
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM,IP1_ALL
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM,IP1_ALL
!            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
!            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL SENDMSG
!*
!---------------------------------------------------------------------
!
      INTEGER IHOUR,ITIME,KHEM,IGX2,IGX3,IGX4,NI,NJ,NK,IP1
      INTEGER IER,IREC,IVALID,IXX2,LEVX,NPAS
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      CHARACTER *12 CETIKET
      CHARACTER *1 CGRTYP,CTYPVAR
      CHARACTER *4 CNOMX
!
!_____DO U AND V FIELDS FOR SIGMA=1
!
!      IP1 = IP1_ALL(1.0,1)
      IP1 = 12000
      IREC = FSTINF(IUANL, NI,NJ,NK,-1,' ',IP1,NHR, -1,CTYPV,'UU')
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0,5)
        IREC = FSTINF(IUANL, NI,NJ,NK,-1,' ',IP1,NHR, -1,CTYPV,'UU')
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('OA', 'PREPNRG-CHAMP DESIRE NON DISPONIBLE',                     &
                       1, 'NON')
          WRITE(6,*) ' IT=UU,IP1-NHR-CTYPV ',IP1,NHR,CTYPV
          RETURN
        ENDIF
      ENDIF
      IF (NI .NE. IX .OR. NJ .NE. IY) THEN
         ISTAT=0
         WRITE(6,600)
 600     FORMAT(' DIMENSIONS OF TRIAL FIELDS DO NOT MATCH THE',                         &
                ' DIMENSIONS OF THE LAT-LONG RECORDS.')
         RETURN
      ENDIF
!
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,                          &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,                        &
                   KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
      IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,                   &
                   CTYPVAR,'UU')
      IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,NI,NJ,                    &
                   NK,LEVMB(1),IHOUR,0,CTYPVAR,'UU',CETIK,                              &
                   CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)
      IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,                                 &
                   LEVX,IHOUR,-1,CTYPVAR,'VV')
      IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,NI,NJ,                    &
                   NK,LEVMB(1),IHOUR,0,CTYPVAR,'VV',CETIK,                              &
                   CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)
!
!_____NOW DETERMINE IF THERE IS A PN FIELD AVAILABLE
!
      IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',0,NHR,-1,CTYPV,'PN')
      IF (IREC .LT. 0) THEN
        ISTAT = 0
        CALL SENDMSG('OA', 'PREPNRG-CHAMP DESIRE NON-DISPONIBLE',                       &
                     1, 'NON')
        WRITE(6,*) 'PN NOT FOUND-CTYPV-NHR  ',CTYPV,NHR
        RETURN
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,                          &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,                   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,0,IHOUR,                         &
                   -1,CTYPVAR,'PN')
!
      IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,                                      &
                   IVALID,NPAS,NI,NJ,NK,LEVMB(1),IHOUR,0,                               &
                   CTYPVAR,'PN',CETIK,CGRTYP,KHEM,IGX2,IGX3,IGX4,1,                     &
                   .TRUE.)
!
!_____DO SURFACE TEMPERATURE FIELD
!
!      IP1 = IP1_ALL(1.0,1)
      IP1 = 12000
      IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'TT')
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0,5)
        IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'TT')
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('PREPNRG','CHAMP TT NON DISPONIBLE',1,'NON')
          WRITE(6,*) 'NO TT FIELD FOUND:IP1-NHR-CTYPV',IP1,NHR,CTYPV
          RETURN
        ENDIF
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,                          &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,                   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,                      &
                    -1,CTYPVAR,'TT')
!
      IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,                          &
                   NI,NJ,NK,LEVMB(1),IHOUR,0,CTYPVAR,'TS',CETIK,                        &
                   CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)
!
!_____DO SURFACE HUMIDITY FIELD
!
!      IP1 = IP1_ALL(1.0,1)
      IP1 = 12000
      IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'ES')
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0,5)
        IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'ES')
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('PREPNRG','CHAMP ES NON DISPONIBLE',1,'NON')
          WRITE(6,*) ' NO ES FIELD FOUND:IP1-NHR-CTYPV',IP1,NHR,CTYPV
          RETURN
        ENDIF
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,                          &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,                   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,                      &
                   -1,CTYPVAR,'ES')
!
      IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,                          &
                   NI,NJ,NK,LEVMB(1),IHOUR,0,CTYPVAR,'ES',CETIK,                        &
                   CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)
      RETURN
      END
