      subroutine rdcdgg(XLAT,XLON,NI,NJ,QTABLE,ROOTS,NITRAV,KHEM,                       &
                        TOLRNC, GRAND, BUFR, BUFI)
      IMPLICIT NONE
      INTEGER GRAND,NI,NJ,KHEM
      INTEGER NITRAV(NJ), BUFI(NI)
      REAL    TOLRNC
      REAL    XLAT(NI*NJ), XLON(NI*NJ)
      REAL    ROOTS(NJ), BUFR(1)
      LOGICAL QTABLE
!
!AUTHOR    - B. BRASNETT  DEC 86
!
!REVISION 001 C. THIBEAULT  AVR 91
!             CONVERTIR AUX FICHIERS STANDARDS 1989
!
!LANGUAGE  - FORTRAN
!
!  OBJECT  - STORE THE LATITUDE - LONGITUDE PAIRS OF POINTS OF A
!            REDUCED GAUSSIAN GRID IN ARRAYS. ALSO STORE THE NUMBER
!            OF POINTS PER LATITUDE CIRCLE IN AN ARRAY.
!
!  ARGUMENTS
!
!    S    -  XLAT,XLON- ONE DIMENSIONAL ARRAYS TO CONTAIN THE LATITUDES
!                      AND LONGITUDES OF POINTS ON THE "TRAVAIL" GRID
!    E    -  NI     -  NUMBER OF POINTS ON THE FULL GAUSSIAN GRID
!                      LATITUDE CIRCLES
!    E    -  NJ     -  NUMBER OF LATITUDE CIRCLES FOR THE REDUCED
!                      GAUSSIAN GRID DESIRED
!    E    -  QTABLE -  LOGICAL KEY. PRINTS OUT A TABLE DESCRIBING THE
!                      COMPUTATION OF THE REDUCED GAUSSIAN GRID
!    E    -  ROOTS  -  WORK ARRAY OF LENGTH NJ
!    S    -  NITRAV -  ARRAY CONTAINING THE NUMBER OF POINTS PER
!                      LATITUDE CIRCLE ON THE REDUCED GAUSSIAN GRID
!    E    -  KHEM   -  GRID TYPE (1 IS N.H., 2 IS S.H., 0 IS GLOBAL)
!    E    -  TOLRNC -  TOLERANCE. WAVE AMPLITUDES GREATER THAN TOLRNC
!                      ARE RETAINED.
!    S    -  GRAND  -  TOTAL POINTS ON THE REDUCED GAUSSIAN GRID
!    E    -  BUFR   -  WORK ARRAY (REAL) OF LENGTH (NI/2 + 1)*(NI/2 +1)
!    E    -  BUFI   -  WORK ARRAY (INTEGER) OF LENGTH NI
!
!MODULES  -
             EXTERNAL EPSIL2, ALPNM2, DIMCAL, DGAUSS, PQRINT
!*
!-----------------------------------------------------------------------
!
      INTEGER K, NMMP1,  NPOLY
      INTEGER IR, LM, LA, IALP, L, I, M, LL
      INTEGER PTSKEPT, COUNTP
      INTEGER SUM,FULGRID, INDEX
      LOGICAL QFOUND, PQRINT
      REAL    PIE,RAD, LAT, SINLAT, DLON, STARTLT
      REAL    RATIO, LENGTH, BETWEEN
      DATA STARTLT /60.00/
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
      CALL DIMCAL(BUFI, BUFI(LM + 1), LM, LA, IR, KHEM, 2)
!
!
      CALL EPSIL2(BUFR, BUFI, LM, KHEM)
      NPOLY = NJ
      INDEX = 0
      IF (KHEM .NE. 0) NPOLY=NJ*2
      CALL DGAUSS(NPOLY, ROOTS, KHEM)
!
!_____LOOP OVER LATITUDE CIRCLES
!
      DO 30 L=1, NJ
        RAD = ACOS(ROOTS(NJ+1 - L))
        LAT = 90. - RAD*180./PIE
        SINLAT = SIN(PIE/2. - RAD)
        LENGTH = 40000.*COS(PIE/2. - RAD)
        IF(ABS(LAT) .GE. STARTLT) THEN
          CALL ALPNM2(BUFR(IALP), BUFI, LM, SINLAT, BUFR(1), KHEM)
          QFOUND = .FALSE.
          DO 10 I=1, IR
            IF (.NOT. QFOUND) THEN
            M = IR - I + 1
            NMMP1 = I
            K = 0
            DO 5 LL=1,M
              K = K + BUFI(LL)
  5         CONTINUE
            IF (KHEM .EQ. 0) K = K + NMMP1
            IF (KHEM .NE. 0) K = K*2 + NMMP1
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
        DLON = 360./NITRAV(L)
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
                 'GAUSSIAN GRID:', I7)
        ELSE
          WRITE(6,680) GRAND
 680      FORMAT(71X,'TOTAL OVER ENTIRE GLOBE:',I7)
          WRITE(6,690) FULGRID
 690      FORMAT(///' NUMBER OF POINTS ON A STANDARD GLOBAL GAUSSIAN ',                 &
                  'GRID:', I7)
        ENDIF
        RATIO = (1. - FLOAT(GRAND)/FLOAT(FULGRID))*100.
        WRITE(6,700) RATIO
 700    FORMAT(/1X,'SAVINGS(PERCENT)',F5.2)
      ENDIF
      RETURN
      END
