!**S/R CALCALB - MODIFIES THE CLIMATOLOGICAL "NO SNOW" ALBEDO USING
!                THE VEGETATION FIELD, A TABLE OF SNOW MASKING DEPTHS
!                FOR EACH VEGETATION TYPE AND THE SNOW DEPTH ANALYSIS.
!                OVER WATER, FOR ICE COVERED REGIONS THE ALBEDO IS SET
!                TO .80.  IT IS ASSUMED THAT THE GRIDS ON WHICH ALL
!                FIELDS ARE DEFINED ARE IDENTICAL (IE ALBEDO CLIMATOLOGY,
!                VEGETATION CLIMATOLOGY, SNOW, ICE AND MASK ARE ALL
!                ON THE SAME GRID). THIS ROUTINE HAS BEEN TESTED FOR
!                BOTH THE GLOBAL GAUSSIAN GRID AND THE REGIONAL VARIABLE
!                GRID.
!
      SUBROUTINE CALCALB(ALB,TOT,VEG,SNO,ANAL,ICE,NI,MASK,MG2,GG2,VG2,                  &
                         AG2,CGR,LAT,LONG)
      IMPLICIT NONE
!
!AUTHOR - B. BRASNETT  - MARCH 1991
!
!ARGUMENTS-
!   I    ALB   - CLIMATOLOGICAL "NO SNOW" ALBEDOS
!   I    TOT   - DIMENSION OF ALL FIELDS
!   I    VEG   - GLOBAL FIELD OF CODED VEGETATION TYPES (SEE BELOW
!                FOR DEFINITION OF CODES)
!   I    SNO   - SNOW DEPTH ANALYSIS (CENTIMETRES)
!   O    ANAL  - ARRAY WHICH WILL CONTAIN THE NEW ALBEDO VALUES
!   I    ICE   - ICE COVER ANALYSIS (0. - 1.)
!   I    NI    - NUMBER OF POINTS IN EAST-WEST DIRECTION FOR GL AND MASK
!   I    MASK  - ARRAY CONTAINING THE LAND SEA MASK FOR THIS RESOLUTION
!   I    MG2   - IG2 PARAMETER FOR LAND-SEA MASK
!   I    GG2   - IG2 PARAMETER FOR ICE ANALYSIS
!   I    CGR   - GRID TYPE
!
!NOTE: THE METHOD USED TO CALCULATE THE ALBEDO WITH SNOW HAS BEEN
!      ADOPTED FROM A. HENDERSON-SELLERS AND J. GRAHAM COGLEY,
!      TRENT U. TECHNICAL NOTE 85-1, OBTAINED FROM CCRN
!
!***********************************************************************
      INTEGER TOT,I,ICODE,MG2,NI,IFACTR,M,G,GG2 ,VG2,AG2,A
      REAL    ALB(TOT),VEG(TOT),SNO(TOT),ICE(TOT),ANAL(TOT),MASK(TOT)
      REAL    LAT(TOT),LONG(TOT)
      REAL    MASKDP(0:24)
      REAL    ALBWSNO,ALBWICE
      REAL    ISNO
      CHARACTER *1 CGR
!
!                                   WATER         GLACIAL ICE
      DATA MASKDP(0), MASKDP(1) /    1.00,               1.00/
!                                 NOT USED             NOT USED
      DATA MASKDP(2),MASKDP(3) /     1.00,               1.00/
!                            EVERGREEN NEEDLELEAF EVERGREEN BROADLEAF
      DATA MASKDP(4),MASKDP(5) /  1200.0,               800.0/
!                            DECIDUOUS NEEDLELEAF DECIDUOUS BROADLEAF
      DATA MASKDP(6),MASKDP(7) /   800.0,               800.0/
!                            TROPICAL BROADLEAF   DROUGHT DECIDUOUS
      DATA MASKDP(8),MASKDP(9) /   800.0,               400.0/
!                             EVERGREEN SHRUB     BROADLEAF SHRUB
      DATA MASKDP(10),MASKDP(11)/  200.0,               100.0/
!                             THORN SHRUB          SHORT GRASS, FORBS
      DATA MASKDP(12),MASKDP(13)/  100.0,                10.0/
!                             LONG GRASS                ARABLE
      DATA MASKDP(14),MASKDP(15)/   15.0,                10.0/
!                                  RICE                 SUGAR
      DATA MASKDP(16),MASKDP(17)/   10.0,                10.0/
!                                  MAIZE                COTTON
      DATA MASKDP(18),MASKDP(19)/   10.0,                10.0/
!                              IRRIGATED CROP           URBAN
      DATA MASKDP(20),MASKDP(21)/   10.0,               400.0/
!                                  TUNDRA                SWAMP
      DATA MASKDP(22),MASKDP(23)/    2.0,                1.00/
!                              SANDY DRY SOIL
      DATA MASKDP(24)      /        1.00                     /
!
      DATA ALBWSNO,ALBWICE /0.8,  0.8/
!**********************************************************************
!
      ISNO = 1.0
      IFACTR = 0
      DO 10 I=1,TOT
        IF (CGR .EQ. 'G') IFACTR = TOT - (2*((I-1)/NI) + 1)*NI
        M = I + MG2*IFACTR
        G = I + GG2*IFACTR
        A = I + AG2*IFACTR
        ICODE = NINT(VEG(TOT - (I + VG2*IFACTR) + 1))
!        IF (SNO(TOT - I + 1) .GT. ISNO) THEN
!           IF (SNO(TOT - I +1) .LE. MASKDP(ICODE)) THEN
!              ANAL(TOT - I +1) = MASK(TOT - M + 1)*(ALB(TOT - A + 1) +
!     1                  (SNO(TOT-I+1)/MASKDP(ICODE))*(ALBWSNO-ALB(TOT-
!     1                   A +1))) + (1 - MASK(TOT - M +1))*(ALB(TOT-A+
!     1                   1)*(1 - ICE(TOT - G +1)) + (ICE(TOT - G +1)*
!     1                   ALBWICE))
!           ELSE
!              ANAL(TOT - I +1) = MASK(TOT-M+1)*ALBWSNO + (1-MASK(TOT-
!     1                   M +1))*(ALB(TOT - A + 1)
!     1                   *(1 - ICE(TOT - G +1)) + (ICE(TOT - G +1)*
!     1                   ALBWICE))
!           ENDIF
!        ELSE
!            ANAL(TOT - I + 1) = MASK(TOT - M +1)*ALB(TOT - A + 1)
!     1                   + (1 - MASK(TOT - M +1))*
!     1                   (ALB(TOT - A +1)*(1 - ICE(TOT - G +1)) +
!     1                   (ICE(TOT - G +1)*ALBWICE))
!        ENDIF
!
!________the following mods were ordered by cpop, Apr. 18, 1996
!
        IF (SNO(TOT - I + 1) .GT. ISNO) THEN
           IF (SNO(TOT - I +1) .LE. MASKDP(ICODE)) THEN
              ANAL(TOT - I +1) = nint(MASK(TOT - M + 1))*                               &
                        (ALB(TOT - A + 1) + (SNO(TOT-I+1)/MASKDP(ICODE))                &
                        *(ALBWSNO-ALB(TOT- A +1))) +                                    &
                        (1 - nint(MASK(TOT - M +1)))*(ALB(TOT-A+ 1)*                    &
                        (1 - ICE(TOT - G +1)) + (ICE(TOT - G +1)*                       &
                         ALBWICE))
           ELSE
              ANAL(TOT - I +1) = nint(MASK(TOT-M+1))*ALBWSNO +                          &
                         (1-nint(MASK(TOT- M +1)))*(ALB(TOT - A + 1)                    &
                         *(1 - ICE(TOT - G +1)) + (ICE(TOT - G +1)*                     &
                         ALBWICE))
           ENDIF
        ELSE
           ANAL(TOT - I + 1) = nint(MASK(TOT - M +1))*ALB(TOT - A + 1)                  &
                         + (1 - nint(MASK(TOT - M +1)))*                                &
                         (ALB(TOT - A +1)*(1 - ICE(TOT - G +1)) +                       &
                         (ICE(TOT - G +1)*ALBWICE))
        ENDIF
 10   CONTINUE
!
      RETURN
      END
 
