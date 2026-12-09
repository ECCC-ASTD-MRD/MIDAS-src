!
!*S/P PREHRRG- PREPROCESSOR FOR ANALYSES OF RELATIVE HUMIDITY AND
!              SURFACE TEMPERATURE ON THE Z GRID
!
      SUBROUTINE PREHRRG(FLD,FLD2,XX,YY,IUIN,IUOUT,IX,IY,NLEV,ISTAT,                    &
                         CETIK,NHR,NPACK,CTYPV,LEVMB,WRK)
!
      include "impnone.cdk90"
      INTEGER IUIN,IUOUT,IX,IY,NLEV,ISTAT
      INTEGER NPACK,NHR
      INTEGER LEVMB(NLEV)
      REAL    FLD(IX,IY),FLD2(IX,IY),XX(IX),YY(IY),WRK(IX,IY)
      CHARACTER *12 CETIK
      CHARACTER *1 CTYPV
!
!AUTHOR   -    B. BRASNETT, April 2005
!
!OBJECT - THIS SUBROUTINE PREPARES TRIAL FIELD FOR A SURFACE ANALYSIS.
!         THE TRIAL FIELD IS WRITTEN TO THE I/O UNIT SPECIFIED BY IUOUT
!
      include "oalib.cdk90"
!
!ARGUMENTS-
!    E    - FLD    - WORK ARRAY
!    E    - FLD2   - WORK ARRAY
!    E    - IUIN   - UNIT NUMBER OF THE INPUT FILE
!    E    - IUOUT  - UNIT NUMBER OF THE OUTPUT FILE
!    E    - IX     - NUMBER OF POINTS ON A LATITUDE CIRCLE
!    E    - IY     - NUMBER OF PARALLELS OF LATITUDE FOR THE GLOBE
!    E    - NLEV   - NUMBER OF LEVELS
!    S    - ISTAT  - ERROR INDICATOR
!    E    - CETIK  - ETIKET
!    E    - NHR    - FOR THIS APPLICATION, NHR REPRESENTS THE TIME
!                    DIFFERENCE IN HOURS BETWEEN SUCCESSIVE ANALYSES
!    E    - NPACK  - COMPACTION FACTOR
!    E    - CTYPV  - TYPE OF FIELD (A=ANALYSE, P=PREVISION)
!    E    - LEVMB  - ARRAY OF PRESSURES CORRESPONDING TO LEVELS
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL SENDMSG
!*
!-----------------------------------------------------------------------
!
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,NBITS,LNG,SWA,UBC
      INTEGER IER,IHOUR,IGX1,IGX2,IGX3,IGX4,IREC,IXX2,LEVX,NPAS,IVALID
      INTEGER ITIME,IRR,IG1,IG2,IG3,IG4,NI,NJ,NK,I,J
      REAL    DGRW
      CHARACTER *12 CETIKET
      CHARACTER *1 CGRTYP,CTYPVAR
      CHARACTER *4 CNOMX
!
!_____SEARCH FOR TRIAL FIELD
!
      IREC = FSTINF(IUIN,NI,NJ,NK,-1,CETIK,-1,-1,-1,CTYPV,'HR')
      IF (IREC .LT. 0) THEN
        ISTAT=0
        CALL SENDMSG('PREHRRG','CHAMP HR NON DISPONIBLE',1,'NON')
        WRITE(6,630)CTYPV,CETIK
 630    FORMAT(' NO HR FIELD FOUND WITH TYPE ',A1,' AND ETIK=',A12)
        RETURN
      ENDIF
!
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,                          &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IGX1,                   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IRR = FSTLIR(FLD,IUIN,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,                          &
                   CTYPVAR,'HR')
!
!_____always write trial fields with a 600 second time step
!     recompute the time step number for consistency
!
      IVALID = 600
      NPAS = (NHR*3600)/IVALID
      IER = FSTECR(FLD,FLD2,NPACK,IUOUT,ITIME,IVALID,NPAS,                              &
                  IX,IY,1,LEVMB(1),NHR,0,CTYPVAR,'HR',CETIKET,                          &
                  CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
!
!_____SEARCH FOR TS TRIAL FIELD
!
      IREC = FSTINF(IUIN,NI,NJ,NK,-1,CETIK,-1,-1,-1,CTYPV,'TT')
      IF (IREC .LT. 0) THEN
        ISTAT=0
        CALL SENDMSG('PREHRRG','CHAMP TT NON DISPONIBLE',1,'NON')
        WRITE(6,635)CTYPV,CETIK
 635    FORMAT(' NO TT FIELD FOUND WITH TYPE ',A1,' AND ETIK=',A12)
        RETURN
      ENDIF
!
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,                          &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IGX1,                   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IRR = FSTLIR(FLD,IUIN,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,                          &
                   CTYPVAR,'TT')
!
!_____always write trial fields with a 600 second time step
!     recompute the time step number for consistency
!
      IVALID = 600
      NPAS = (NHR*3600)/IVALID
      IER = FSTECR(FLD,FLD2,NPACK,IUOUT,ITIME,IVALID,NPAS,                              &
                  IX,IY,1,LEVMB(1),NHR,0,CTYPVAR,'TS',CETIKET,                          &
                  CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
!
!_____LOOK FOR LA AND LO RECORDS ON THE INPUT FILE. IF THEY ARE NOT
!     THERE, GENERATE THEM
!
      IREC = FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA')
      IF (IREC .LT. 0) THEN
        IER = FSTLIR(XX,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','>>')
        IREC= FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^^')
        IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,LEVX,                   &
                     IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IG1,IG2,                   &
                     IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IER = FSTLIR(YY,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^^')
        DGRW = IG3*0.01
        DO 30 I=1, IX
          XX(I) = XX(I)*1000.0
 30     CONTINUE
        DO 40 J=1,IY
          YY(J) = YY(J)*1000.0
 40     CONTINUE
        DO 60 J=1,IY
          DO 50 I=1,IX
            CALL LLFXY(FLD(I,J),FLD2(I,J),XX(I), YY(J),1.0,DGRW,1)
 50       CONTINUE
 60     CONTINUE
        DO 80 J=1,IY
          DO 70 I=1,IX
            FLD2(I,J) = AMOD(FLD2(I,J) + 360.0,360.0)
 70       CONTINUE
 80     CONTINUE
        IER = FSTECR(FLD,WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,IX,IY,NK,0,0,                &
                     0,'S','LA','REGIONAL','Z',IGX1,IGX2,IGX3,IGX4,1,                   &
                     .TRUE.)
        IER = FSTECR(FLD2,WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,IX,IY,NK,0,                 &
                     0,0,'S','LO','REGIONAL','Z',IGX1,IGX2,IGX3,IGX4,1,                 &
                     .TRUE.)
      ENDIF
      RETURN
      END
