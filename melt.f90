      SUBROUTINE MELT(OLD,NEW,NI,NJ,TSFC1,TSFC2,PCPN,INTERVAL,                          &
                      CD,NEWP,VEG,ILIMIT)
      IMPLICIT NONE
!
!AUTHOR  - B. BRASNETT  FEBRUARY 1997
!
!PURPOSE - EMPIRICAL ALGORITHM TO MELT SNOW ACCORDING TO THE
!          SURFACE TEMPERATURE AND INCREASE SNOW DEPTH ACCORDING
!          TO THE PRECIPITATION THAT HAS FALLEN SINCE THE LAST
!          ANALYSIS TIME
!
!ARGUMENTS-
!    I    - OLD    - ORIGINAL SNOW DEPTH FIELD
!    O    - NEW    - MODIFIED SNOW DEPTH FIELD
!    I    - NI,NJ  - DIMENSIONS OF THE SNOW DEPTH FIELDS
!    I    - TSFC1,2- SURFACE TEMPERATURE FIELDS(NORMALLY THE TEMPERATURE
!                    FROM THE START AND END OF THE 6HR INTERVAL)
!    I    - PCPN   - PRECIPITATION ANALYSIS
!    I    - INTERVAL - TIME DIFFERENCE IN HOURS BETWEEN CURRENT TIME AND
!                      TIME OF MOST RECENT ANALYSIS
!    I    - CD     - INITIAL MEAN DENSITY OF SNOW PACK IN KG/M3
!    O    - NEWP   - FINAL MEAN DENSITY OF SNOW PACK IN KG/M3
!    I    - VEG    - VEGETATION TYPE (CODE FROM 0-22)
!    I    - ILIMIT - LIMIT ON SNOW DEPTH (FROM EXECUTION LINE)
!*
!------------------------------------------------------------------------
!
      INTEGER NI,NJ,INTERVAL,ILIMIT
      REAL    OLD(NI*NJ),NEW(NI*NJ),TSFC1(NI*NJ),TSFC2(NI*NJ)
      REAL    PCPN(NI*NJ),CD(NI*NJ),VEG(NI*NJ),NEWP(NI*NJ)
      INTEGER ITOT,K,TIME,IVEG
      REAL    TS1,TS2,GAMMA,RHOMETA,RHOMIN,RHOMAX,DGAIN
      REAL    H2O,DENSITY,NEWDENS,SIXTH,TS,INCREMENT,FRESH
      REAL    RHOBOR,TAU
!     UNITS: RHOMIN, RHOMAX, RHOMETA, RHOBOR: KG/M3
      DATA   RHOMIN, RHOMETA, RHOMAX, RHOBOR / 100., 300., 700., 210. /
!     UNITS: DGAIN KG/(M3-HR-K). GAMMA MM/(HR-K). TAU 1/H
      DATA DGAIN, GAMMA, TAU       / 0.5, 0.15, 0.01 /
!
      SIXTH = 1./FLOAT(INTERVAL)
      INCREMENT = FLOAT(INTERVAL)/24.
      ITOT = NI*NJ
!
      DO 20 K=1,ITOT
        IF (.NOT. (OLD(K) .LE. 0. .AND. TSFC1(K) .GT. 0. .AND.                          &
                                        TSFC2(K) .GT. 0.)) THEN
!
!_______CONVERT SNOW VOLUME TO WATER EQUIVALENT (MM)
!
          DENSITY = CD(K)
          DENSITY = AMAX1(RHOMIN,AMIN1(RHOMAX,DENSITY))
          H2O = OLD(K)*DENSITY*0.01
!
!_______FOR EACH TIMESTEP, APPLY MELTING ALGORITHM FIRST, THEN
!       DENSIFICATION DUE TO MELTING, THEN ADD SNOWFALL ACCUMULATION
!       ADJUST DENSITY FOR NEW SNOW AFTER THE FINAL TIMESTEP
!
          TS1 = AMAX1(0.0,TSFC1(K))
          TS2 = AMAX1(0.0,TSFC2(K))
          NEW(K) = H2O
          NEW(K) = AMAX1(0.0,NEW(K) - 0.5*GAMMA*TS1)
          IF (NEW(K) .GT. 0.)                                                           &
              DENSITY = AMIN1(RHOMAX,DENSITY + 0.5*DGAIN*TS1)
!
!_______PRECIPITATION HAS UNITS OF METRES
!       CONVERT METRES TO MILLIMETERS (I.E. KG/M2) BEFORE USING THE PCPN
!
          IF (TSFC1(K) .LE. 0.0) THEN
            NEW(K) = NEW(K) + 0.5*SIXTH*1000.*AMAX1(0.0,PCPN(K))
          ENDIF
          DO 10 TIME=1, INTERVAL-1
            TS = ((TSFC2(K)-TSFC1(K))*FLOAT(TIME)*SIXTH + TSFC1(K))
            IF (TS .GT. 0.0) NEW(K) = AMAX1(0.0, NEW(K) - GAMMA*TS)
!
!_________DENSIFICATION DUE TO MELT-FREEZE METAMORPHISM
!
            IF (TS .GT. 0.0 .AND. NEW(K) .GT. 0.)                                       &
                DENSITY = AMIN1(RHOMAX,DENSITY+DGAIN*TS)
            IF (TS .LE. 0.0) THEN
              NEW(K) = NEW(K) + SIXTH*1000.*AMAX1(0.0,PCPN(K))
            ENDIF
 10       CONTINUE
          NEW(K) = AMAX1(0.0,NEW(K) - 0.5*GAMMA*TS2)
          IF (NEW(K) .GT. 0.)                                                           &
              DENSITY = AMIN1(RHOMAX,DENSITY + 0.5*DGAIN*TS2)
          IF (TSFC2(K) .LE. 0.0) THEN
            NEW(K) = NEW(K) + 0.5*SIXTH*1000.*AMAX1(0.0,PCPN(K))
          ENDIF
!
!_______UPDATE THE DENSITY TO ACCOUNT FOR AGING OF THE SNOWPACK. APPLY
!       ONLY FOR DENSITIES BELOW RHOMETA (THE MAXIMUM
!       DENSITY POSSIBLE WITHOUT MELT-FREEZE METAMORPHISM)
!
          IF (OLD(K) .GT. 0.) THEN
            IVEG = NINT(VEG(K))
            IF (IVEG .EQ. 4 .OR. IVEG .EQ. 6) THEN
              IF ( DENSITY .LT. RHOBOR) THEN
                DENSITY = (DENSITY - RHOBOR)*                                           &
                          EXP(-1.*TAU*FLOAT(INTERVAL)) + RHOBOR
              ENDIF
            ELSE
              IF ( DENSITY .LT. RHOMETA) THEN
                DENSITY = (DENSITY - RHOMETA)*                                          &
                          EXP(-1.*TAU*FLOAT(INTERVAL)) + RHOMETA
              ENDIF
            ENDIF
          ENDIF
!
!_______WEIGHTED AVERAGE OF DENSITIES TO ACCOUNT FOR NEW SNOW
!       IF THERE HAS BEEN BOTH SNOWFALL AND MELTING OVER THE PERIOD
!       THE FRESH SNOW IS ASSUMED TO MELT BEFORE THE PREVIOUS SNOWPACK
!
          FRESH = AMAX1(0.0,NEW(K) - H2O)
          IF (NEW(K) .GT. 0.) THEN
            NEWDENS = (RHOMIN*FRESH + DENSITY*(NEW(K) - FRESH))                         &
                                                             /NEW(K)
          ELSE
            NEWDENS = DENSITY
          ENDIF
          NEWDENS = AMAX1(RHOMIN,AMIN1(RHOMAX,NEWDENS))
!
!_______CONVERT FROM WATER EQUIVALENT TO DEPTH
!
          NEW(K) = 100.0*NEW(K)/NEWDENS
          NEWP(K) = NEWDENS
!          IF (K .EQ. 450507 .OR. K .EQ. 583000 .OR. K .EQ. 546368)
!     1       WRITE(6,790)K,OLD(K),K,NEW(K),TSFC1(K),TSFC2(K),PCPN(K),
!     2                   DENSITY,NEWP(K)
 790      FORMAT(' OLD(',I6,')=',F9.5,', NEW(',I6,')=',F9.5,', TS1=',                   &
                 F9.5,', TS2=',F9.5,', PCPN=',F9.5,                                     &
                 ', DENSITY=',F9.5,', NEWDEN=',F9.5)
        ELSE
          NEW(K) = 0.0
          NEWP(K) = RHOMIN
        ENDIF
        NEW(K) = AMIN1(NEW(K), FLOAT(ILIMIT))
 20   CONTINUE
!
      RETURN
      END
