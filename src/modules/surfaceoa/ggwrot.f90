      subroutine ggwrot (UG,VG,XLON,NI,NJ,DGRW,IHEM)
!
      include "impnone.cdk90"
      INTEGER NI,NJ,IHEM
      REAL    DGRW
      REAL    UG(NI,NJ), VG(NI,NJ)
      REAL    XLON(NI,NJ)
!
!AUTHOR   - R. DALEY - NOV 75
!
!REVISION 001 - D.W. SHANTZ - MAR 76
!
!         002 - M. VALIN - OCT 84
!
!REVISION 003 - C CHARETTE  FEV 88
!               PARAMETRE IHEM POUR CONTROLER LE SIGNE DE
!               XLON (+VE - NORD  -VE - SUD)
!
!REVISION 004 - C. THIBEAULT  AOU 91
!               CONVERSION UNIX
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!   I/O   - UG    - EAST-WEST WIND COMPONENTS
!   I/O   - VG    - NORTH-SOUTH WIND COMPONENTS
!   I     - XLON  - LONGITUDES
!   I     - NI,NJ - DIMENSIONS OF UG-VG
!   I     - DGRW  - ANGLE BETWEEN X-AXIS AND GREENWICH
!   I     - IHEM  - HEMISPHERE (=1-NORD  =2-SUD)
!*
!----------------------------------------------------------------------
!
!
      INTEGER I,J
      REAL    A2,COSLON,DGTORD,DLON,PIE,SINLON,UGT,VGT
      include "bitdecl.cdk90"
!
!---------------------------------------------------------------------
!
      PIE    = ACOS(-1.)
      DGTORD = PIE / 180.
      A2     = PIE/2. + DGRW*DGTORD
!
      DO I=1,NI
        DO J=1,NJ
          DLON = DGTORD*XLON(I,J)
          IF(IHEM.EQ.2) DLON = - DLON
          DLON = DLON + A2
          SINLON = SIN(DLON)
          COSLON = COS(DLON)
          UGT = UG(I,J) * COSLON - VG(I,J) * SINLON
          VGT = UG(I,J) * SINLON + VG(I,J) * COSLON
          UG(I,J) = UGT
          VG(I,J) = VGT
        end DO
      end DO
!
      RETURN
      END
