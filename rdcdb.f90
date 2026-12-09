      subroutine rdcdb(XLAT,XLON,NI,NJ,LLLAT,QTABLE,NITRAV,KHEM,                        &
                       TOLRNC,GRAND,BUFR,BUFI)
      IMPLICIT NONE
      INTEGER GRAND,NI,NJ,KHEM
      INTEGER NITRAV(NJ), BUFI(NI)
      REAL    TOLRNC,LLLAT
      REAL    XLAT(NI*NJ), XLON(NI*NJ)
      REAL (KIND=8) :: BUFR(1)
      LOGICAL QTABLE
!
!AUTHOR    - B. BRASNETT  March 2009
!
!LANGUAGE  - FORTRAN
!
!  OBJECT  - STORE THE LATITUDE - LONGITUDE PAIRS OF POINTS OF A
!            REDUCED B GRID IN ARRAYS. ALSO STORE THE NUMBER
!            OF POINTS PER LATITUDE CIRCLE IN AN ARRAY. ELIMINATE
!            THE GRID POINTS AT THE NORTH AND/OR SOUTH POLES
!
!  ARGUMENTS
!
!    S    -  XLAT,XLON- ONE DIMENSIONAL ARRAYS TO CONTAIN THE LATITUDES
!                      AND LONGITUDES OF POINTS ON THE "TRAVAIL" GRID
!    E    -  NI     -  NUMBER OF POINTS ON THE FULL B GRID LATITUDE
!                      CIRCLES MINUS 1
!    E    -  NJ     -  NUMBER OF LATITUDE CIRCLES FOR THE REDUCED
!                      B GRID DESIRED (NO POINTS AT POLES)
!    e    -  lllat  -  starting latitude of the target grid
!    E    -  QTABLE -  LOGICAL KEY. PRINTS OUT A TABLE DESCRIBING THE
!                      COMPUTATION OF THE REDUCED B GRID
!    S    -  NITRAV -  ARRAY CONTAINING THE NUMBER OF POINTS PER
!                      LATITUDE CIRCLE ON THE REDUCED B GRID
!    E    -  KHEM   -  GRID TYPE (1 IS N.H., 2 IS S.H., 0 IS GLOBAL)
!    E    -  TOLRNC -  TOLERANCE. WAVE AMPLITUDES GREATER THAN TOLRNC
!                      ARE RETAINED.
!    S    -  GRAND  -  TOTAL POINTS ON THE REDUCED B GRID
!    E    -  BUFR   -  WORK ARRAY (DOUBLE PRECISION) OF
!                      LENGTH (NI/2 + 1)*(NI/2 +1)
!    E    -  BUFI   -  WORK ARRAY (INTEGER) OF LENGTH NI
!
!MODULES  -
             EXTERNAL EPSILO2, ASLPNM2, DIMCAL, PQRINT
!*
!-----------------------------------------------------------------------
!
      INTEGER K, NMMP1,  zero
      INTEGER IR, LM, LA, IALP, L, I, M, LL, ii
      INTEGER PTSKEPT, COUNTP
      INTEGER SUM,FULGRID, INDEX
      LOGICAL QFOUND, PQRINT
      REAL    PIE,RAD, SINLAT, STARTLT
      REAL    RATIO, LENGTH, BETWEEN
      REAL (KIND=8) :: deg360, dlon, lat
      DATA STARTLT, zero, deg360 /60.00, 0, 360.000 /
!
!
      PIE = ACOS(-1.0)
!
      IF (QTABLE) THEN
        WRITE(6,600) TOLRNC
 600    FORMAT('1   TOLERANCE(EPSILON):',E16.4///)
        WRITE(6,610)
  610   FORMAT(5X,'LATITUDE    LENGTH OF A',6X,'NUMBER OF WAVES ',5X,                   &
          'NUMBER OF GRIDPOINTS ',5X,'NUMBER TO BE ',4X,'TOTAL',4X,                     &
            ' SEPARATION')
        WRITE(6,620)
 620    FORMAT(15X,'LATITUDE CIRCLE',7X,'RETAINED',17X, 'NEEDED',                       &
               17X, 'ADDED')
      ENDIF
      GRAND = 0
!
      IR = (NI - 1)/2
      LM = IR + 1
      IALP = (LM/2) * (LM + 2) + 1
      CALL DIMCAL(BUFI, BUFI(LM + 1), LM, LA, IR, 0, 2)
!
!
      CALL EPSILO2(BUFR, BUFI, LM, 0)
      INDEX = 0
!
!_____LOOP OVER LATITUDE CIRCLES
!
      DO 30 L=1, NJ
!
!_______compute latitudes in double precision to minimize differences
!       between hemispheric and global modes
!
        LAT = lllat + (L-1)*(deg360/NI)
        RAD = PIE*(90. - LAT)/180.
        SINLAT = SIN(PIE/2. - RAD)
        LENGTH = 40000.*COS(PIE/2. - RAD)
        IF(ABS(LAT) .GE. STARTLT) THEN
          CALL ASLPNM2(BUFR(IALP), BUFI, LM, SINLAT, BUFR(1), zero)
          QFOUND = .FALSE.
          DO 10 I=1, IR
            IF (.NOT. QFOUND) THEN
            M = IR - I + 1
            NMMP1 = I
            K = 0
            DO 5 LL=1,M
              K = K + BUFI(LL)
  5         CONTINUE
            K = K + NMMP1
!            if (lat .gt. 76. .and. lat .lt. 77.)
!     1          write(6,774)k,bufr(ialp+k-1),l
! 774            format('bufr(',i6,')=',e13.6,', l=',i6)
            IF (ABS(BUFR(IALP + K - 1)) .GT. TOLRNC) QFOUND = .TRUE.
            ENDIF
 10       CONTINUE
        ELSE
          M = IR
        ENDIF
        PTSKEPT = 2*M + 1
        COUNTP = 0
 15     IF (.NOT. PQRINT(PTSKEPT + COUNTP)) THEN
          COUNTP = COUNTP + 1
          GO TO 15
        ENDIF
        IF (ABS(LAT) .GT. 89.99) THEN
          COUNTP = 0
          PTSKEPT = 1
        ENDIF
        SUM = PTSKEPT + COUNTP
        GRAND = GRAND + SUM
        IF (QTABLE) THEN
          BETWEEN = LENGTH/SUM
          WRITE(6,640) LAT, LENGTH, M, PTSKEPT, COUNTP, SUM, BETWEEN
 640      FORMAT( 6X, F6.2, 7X, F6.0, 14X, I3, 21X, I4, 20X, I2, 10X,                   &
          I4, 9X, F5.1)
        ENDIF
!
        NITRAV(L) = PTSKEPT + COUNTP
        DLON = deg360/NITRAV(L)
        DO 20 I=1, NITRAV(L)
          XLAT(INDEX + I) = LAT
          XLON(INDEX + I) = (I - 1)*DLON
 20     CONTINUE
        INDEX = INDEX + NITRAV(L)
 30   CONTINUE
      IF (QTABLE) THEN
        WRITE(6,650)
  650   FORMAT(98X,'====')
        FULGRID = LM*2*NJ
        IF (KHEM .NE. 0) THEN
          WRITE(6,660) GRAND
  660     FORMAT(66X,'TOTAL OVER ENTIRE HEMISPHERE:',I7)
          WRITE(6,670) FULGRID
 670      FORMAT(///' NUMBER OF POINTS ON STANDARD HEMISPHERIC ',                       &
                 'B GRID:', I7)
        ELSE
          WRITE(6,680) GRAND
 680      FORMAT(71X,'TOTAL OVER ENTIRE GLOBE:',I7)
          WRITE(6,690) FULGRID
 690      FORMAT(///' NUMBER OF POINTS ON A STANDARD GLOBAL B GRID:',I7)
        ENDIF
        RATIO = (1. - FLOAT(GRAND)/FLOAT(FULGRID))*100.
        WRITE(6,700) RATIO
 700    FORMAT(/1X,'SAVINGS(PERCENT)',F5.2)
      ENDIF
      RETURN
      END
