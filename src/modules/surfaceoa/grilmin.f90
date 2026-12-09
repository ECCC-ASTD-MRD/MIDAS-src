      subroutine grilmin(NOEMAJ,NOEMIN,XLAT,XLON,NA,NMAJ,                               &
                         DGRW,D60KM,PI,PJ,WIDTKM)
!
      include "impnone.cdk90"
      INTEGER NA,NMAJ
      INTEGER NOEMAJ(NMAJ,NMAJ,3,3), NOEMIN(3,3,NA)
      REAL    XLAT(NA), XLON(NA)
      REAL    D60KM,DGRW,PI,PJ,WIDTKM
!
!AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
!
!LANGAGE  - FORTRAN
!
!REVISION 001 - C CHARETTE  FEV 88
!               CHANGER APPEL A XYFLL POUR L'HEMISPHERE SUD
!
!REVISION 002 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
      include "oalib.cdk90"
!
!ARGUMENTS
!   E/S   - NOEMAJ - GRILLE MAJEURE (P.S. NORD)
!    S    - NOEMIN - GRILLE MINEURE
!    E    - XLAT   - CHAMP DE LATITUDE (GRILLE MINEURE)
!    E    - XLON   - CHAMP DE LONGITUDE (GRILLE MINEURE)
!    E    - NA     - DIMENSION DE LA GRILLE MINEURE
!    E    - NMAJ   - DIMENSION DE LA GRILLE MAJEURE
!    E    - DGRW   - ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
!    E    - D60    - DISTANCE EN METRES ENTRE LES POINTS DE LA GRILLE
!                    MAJEURE A 60 DEGRES DE LATITUDE
!    E    - PI,PJ  - COORDONNEES DU POLE DE LA GRILLE MAJEURE
!    E    - WIDTKM - EST LA MOITIE DE LA DIMENSION DE LA GRILLE MAJEURE
!                    (KM)
!
! BITS LAYOUT OF (NOEMAJ(1,1,N),N=1,3)
! BIT 0 IS ON THE RIGHT OF THE WORD
!
! NOEMAJ(1,1,1)   00-15     0
!                 16-39     LONGITUDE * 10000.
!                 40-63     (LATITUDE+90.) * 10000.
!
! NOEMAJ(1,1,2)   00-15     LNKN2
!                 16-31     LNKN1
!                    32     FLAG
!                    33     FLAG
!                 34-43     0
!                 44-63     X COORD * 10. + 500000.
!
! NOEMAJ(1,1,3)   00-15     LNKS2
!                 16-31     LNKS1
!                    32     FLAG
!                    33     FLAG
!                 34-43     0
!                 44-63     Y COORD * 10. + 500000.
!
! NOEMAJ(1,1,1)   (LATITUDE+90.) * 10000.
! NOEMAJ(1,1,2)   LONGITUDE * 10000.
! NOEMAJ(1,1,3)   LNKN2
! NOEMAJ(1,1,4)   LNKN1
! NOEMAJ(1,1,5)   X COORD * 10. + 500000.
!
! NOEMAJ(1,1,6)   LNKS2
! NOEMAJ(1,1,7)   LNKS1
! NOEMAJ(1,1,8)   Y COORD * 10. + 500000.
! NOEMAJ(1,1,9)   FLAG FOR X AND Y (BITS 0,1,2,3)
!
!
! NOEMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
! NOEMAJ(1,1,1,2)   LONGITUDE * 10000.
! NOEMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
!
! NOEMAJ(1,1,2,1)   LNKN2
! NOEMAJ(1,1,2,2)   LNKN1
! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
!
! NOEMAJ(1,1,3,1)   LNKS2
! NOEMAJ(1,1,3,2)   LNKS1
! NOEMAJ(1,1,3,3)   Y COORD * 10. + 500000.
!
!  IN NEW WORD NOEMAJ(1,1,1,3), BIT PATTERN IS
!
!                 N. HEM.
!   BIT 0 <-  NOEMAJ(1,1,2) BIT 32
!   BIT 1 <-  NOEMAJ(1,1,2) BIT 33
!                 S. HEM.
!   BIT 2 <-  NOEMAJ(1,1,3) BIT 32
!   BIT 3 <-  NOEMAJ(1,1,3) BIT 33
!
! BITS LAYOUT OF (NOEMIN(N,1),N=1,3)
! BIT 0 IS ON THE RIGHT OF THE WORD
!
! NOEMIN(1,1)     00-15     NODE NUMBER
!                 16-39     LONGITUDE * 10000.
!                 40-63     (LATITUDE+90.) * 10000.
!
! NOEMIN(2,1)     00-07     0
!                 08-23     LNKN2
!                 24-43     YN COORD * 10. + 500000.
!                 44-63     XN COORD * 10. + 500000.
!
! NOEMIN(3,1)     00-07     0
!                 08-23     LNKS2
!                 24-43     YS COORD * 10. + 500000.
!                 44-63     XS COORD * 10. + 500000.
!
!
! NOEMIN(1,1,1)   NODE NUMBER
! NOEMIN(1,2,1)   (LATITUDE+90.) * 10000.
! NOEMIN(1,3,1)   LONGITUDE * 10000.
!
! NOEMIN(2,1,1)   LNKN2
! NOEMIN(2,2,1)   YN COORD * 10. + 500000.
! NOEMIN(2,3,1)   XN COORD * 10. + 500000.
!
! NOEMIN(3,1,1)   LNKS2
! NOEMIN(3,2,1)   YS COORD * 10. + 500000.
! NOEMIN(3,3,1)   XS COORD * 10. + 500000.
!
!MODULES  -
            EXTERNAL XYFLL
!*
!-----------------------------------------------------------------------
!
!
      INTEGER K0,K1,K3,NODE
      REAL    XN,XS,YN,YS,YLON
!
      include "bitdecl.cdk90"
!
!
      DO 50 NODE=1,NA
!
!_______NORD
!
        K0 = NINT(10000.*(XLAT(NODE) + 90.))
        K1 = NINT(10000.*XLON(NODE))
        NOEMIN(1,1,NODE) = NODE
        NOEMIN(1,2,NODE) = K0
        NOEMIN(1,3,NODE) = K1
!
        YLON = XLON(NODE)
        IF (YLON .GT. 180.) YLON = YLON-360.
        IF (XLAT(NODE) .GE. 0.) THEN
          CALL XYFLL(XN,YN,XLAT(NODE),YLON,1000.,DGRW,1)
          K0 = IFIX( XN / D60KM + PI )
          K1 = IFIX( YN / D60KM + PJ )
          K3 = NOEMAJ(K0,K1,2,1)
          NOEMAJ(K0,K1,2,1) = NODE
          NOEMAJ(K0,K1,1,3) = IOR(1,NOEMAJ(K0,K1,1,3))
!
          K0 = NINT(XN * 10. + 500000.)
          K1 = NINT(YN * 10. + 500000.)
          NOEMIN(2,1,NODE) = K3
          NOEMIN(2,2,NODE) = K1
          NOEMIN(2,3,NODE) = K0
        ELSE
!
!_________SUD
!
          CALL XYFLL(XS,YS,XLAT(NODE),YLON,1000.,-DGRW,2)
          K0 = IFIX( XS / D60KM + PI )
          K1 = IFIX( YS / D60KM + PJ )
          K3 = NOEMAJ(K0,K1,3,1)
          NOEMAJ(K0,K1,3,1) = NODE
          NOEMAJ(K0,K1,1,3) = IOR(4,NOEMAJ(K0,K1,1,3))
          K0 = NINT(XS * 10. + 500000.)
          K1 = NINT(YS * 10. + 500000.)
          NOEMIN(3,1,NODE) = K3
          NOEMIN(3,2,NODE) = K1
          NOEMIN(3,3,NODE) = K0
        ENDIF
   50 CONTINUE
!
      RETURN
      END
