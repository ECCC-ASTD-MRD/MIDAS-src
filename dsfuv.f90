!**S/P DSFUV - WIND SPEED AND DIR FROM U,V
!
      SUBROUTINE DSFUV(IDD,ISP,U,V,XLON,DGRW)
!
      include "impnone.cdk90"
      INTEGER IDD,ISP
      REAL    DGRW,U,V,XLON
!
!AUTHOR   - P SARRAZIN  RPN
!
!REVISION 001 - C. THIBEAULT  MAI 91
!               DOCUMENTATION
!
!OBJECT   -
!           TO COMPUTE DIRECTION AND SPEED OF WIND (TRUE NORTH)
!
!LANGUAGE - FORTRAN 77
!
!ARGUMENTS-
!    O      IDD  - OUTPUT OF DIRECTION FROM VECTOR U,V
!    O      ISP  - OUTPUT OF SPEED FROM VECTOR U,V (KNOTS)
!    I      U    - INPUT(VECTOR U)
!    I      V    - INPUT(VECTOR V)
!    I      XLON - LONGITUDE  -  WEST OF GREENWHICH
!    I      DGRW - ORIENTATION-DE LA GRILLE P.S.
!                    +  EAST OF GREENWHICH
!*
!----------------------------------------------------------------------
!
      REAL    DDD,DEG,RADIN,SPP,TSX
!
      DATA    TSX  / 360. /
!
!_____DIRECTION AND SPEED SET TO  999 AND 0  IF LESS THAN 3 KNOTS
!
      SPP=SQRT(U*U+V*V)
      IF(SPP.LT.3.) THEN
        IDD=999
        ISP=0
      ELSE
!
        RADIN = 180. / ACOS(-1.)
        DEG=RADIN*ATAN2(V,U)
        DDD = XLON +DGRW - DEG
!
!_______CHECK IF DEG GREATER THAN 360 OR LESS THAN
!
        IF(DDD.GT.TSX) DDD=DDD-TSX
        IF(DDD.LE.0.0) DDD=DDD+TSX
        IDD=NINT(DDD)
        IF(IDD.EQ.0) IDD=360
        ISP=NINT(SPP)
      ENDIF
!
      RETURN
      END
