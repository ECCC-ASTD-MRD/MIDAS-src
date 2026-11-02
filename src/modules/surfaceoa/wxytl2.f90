!
!**S/P WXYTL2 - CONVERT WINDS FROM POLAR STEREOGRAPHIC GRID COMPONENTS
!               TO NORTH-SOUTH, EAST-WEST COMPONENTS WHERE BOTH INPUT
!               AND OUTPUT WINDS ARE ON A GAUSSIAN GRID.
!
      SUBROUTINE WXYTL2 (U,V,NJ,NI,DGRW,DELTA)
!
      include "impnone.cdk90"
!
      INTEGER NI,NJ
      REAL    DELTA,DGRW
      REAL    U(NI,NJ),V(NI,NJ)
!
!AUTHOR   - D.W. SHANTZ
!
!REVISION 001 - C. THIBEAULT  MAI 91
!               DOCUMENTATION
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!   I/O   - U     - WINDS COMPONENTS -  IN,  POLAR STEREOGRAPHIC GRID
!   I/O   - V     -                     OUT, GAUSSIAN GRID
!    I    - NJ    - DIMENSION DE U ET V
!    I    - NI    - DIMENSION DE U ET V
!    I    - DGRW  - ORIENTATION DE LA GRILLE P.S.
!    I    - DELTA - INTERVAL DES NI LONGITUDES (360 / NI)
!*
!----------------------------------------------------------------------
!
      INTEGER I,J
      REAL    COSLON,DEL,DGR,DGTORD,RLONG,SINLON,UT,VT
!
      DGTORD = ACOS(-1.) / 180.
      DGR    = DGRW*DGTORD
      DEL    = DELTA*DGTORD
!
      DO I=1,NI
        RLONG = DEL*FLOAT(I-1)+DGR
        COSLON = COS(RLONG)
        SINLON = SIN(RLONG)
!
        DO J=1,NJ
          UT = -U(I,J)*SINLON + V(I,J)*COSLON
          VT = -U(I,J)*COSLON - V(I,J)*SINLON
          U(I,J) = UT
          V(I,J) = VT
        end DO
      end DO
!
      RETURN
      END
