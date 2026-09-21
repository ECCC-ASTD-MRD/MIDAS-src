      subroutine oagrid(NOEMAJ,NOEMIN,XLAT,XLON,NA,NMAJ,D60,D60KM,                      &
                        DGRW,PI,PJ,WIDTH,WIDTKM,IUTRL)
!
      include "impnone.cdk90"
      INTEGER NA,NMAJ,IUTRL
      INTEGER NOEMAJ(NMAJ,NMAJ,3,3),NOEMIN(3,3,NA)
      REAL    D60,D60KM,DGRW,PI,PJ,WIDTH,WIDTKM
      REAL    XLAT(NA), XLON(NA)
!
!AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    S    - NOEMAJ - GRILLE MAJEURE (P.S. NORD)
!    S    - NOEMIN - GRILLE MINEURE
!    E    - XLAT   - LATITUDES DE LA GRILLE MINEURE
!    E    - XLON   - LONGITUDES DE LA GRILLE MINEURE
!    E    - NA     - DIMENSION DE LA GRILLE MINEURE
!    E    - NMAJ   - DIMENSION DE LA GRILLE MAJEURE
!    E    - D60    - DISTANCE EN METRES ENTRE LES POINTS DE LA GRILLE
!                    MAJEURE A 60 DEGRES DE LATITUDE
!    E    - D60KM  - DISTANCE EN KILOMETRES ENTRE LES POINTS DE LA
!                    GRILLE A 60 DEGRES DE LATITUDE
!    E    - DGRW   - ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
!    E    - PI,PJ  - COORDONNEES DU POLE DANS LA GRILLE MAJEURE
!    E    - WIDTH  - EST LA MOITIE DE LA DIMENSION DE LA GRILLE MAJEURE
!    E    - WIDTKM - EST LA MOITIE DE LA DIMENSION DE LA GRILLE MAJEURE
!                    (KM)
!    E    - IUTRL  - NO. DE FICHIER OU RESIDENT LES CHAMPS DE LATITUDE
!                    ET DE LONGITUDE SUR LA GRILLE GAUSSIENNE
!
!MODULES  -
            EXTERNAL GRILMIN,LLFXY
!*
!-----------------------------------------------------------------------
!
!
      INTEGER I,J,K0,K1
      REAL    DLAT,DLON,X,Y
!
      include "bitdecl.cdk90"
!
!
!--------------------------------------------------------------------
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
! NOEMAJ(1,1,2,1)   LNKN2  (link to minor node, northern hem.)
! NOEMAJ(1,1,2,2)   LNKN1  (link to observation, nrn. hem.)
! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
!
! NOEMAJ(1,1,3,1)   LNKS2  (link to minor node, southern hem.)
! NOEMAJ(1,1,3,2)   LNKS1  (link to observation, srn. hem.)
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
      IF (NMAJ .GT. 99) WRITE(6,*)' OAGRID-NMAJ > 99 ',NMAJ
!
      DO J=1,NMAJ
        DO I=1,NMAJ
          NOEMAJ(I,J,1,3) = 0
          NOEMAJ(I,J,2,1) = 0
          NOEMAJ(I,J,2,2) = 0
          NOEMAJ(I,J,3,1) = 0
          NOEMAJ(I,J,3,2) = 0
        end DO
      end DO
!
      DO J=1,NMAJ
        Y = FLOAT(J) - PJ + .5
        DO I=1,NMAJ
          X = FLOAT(I) - PI + .5
          CALL LLFXY(DLAT,DLON,X,Y,D60,DGRW,1)
          IF(DLON.LT.0.) DLON = DLON + 360.
          K0 = NINT(10000.*(90. + DLAT))
          K1 = NINT(10000.*DLON)
          NOEMAJ(I,J,1,1) = K0
          NOEMAJ(I,J,1,2) = K1
          K0 = NINT(X * D60KM * 10. + 500000.)
          K1 = NINT(Y * D60KM * 10. + 500000.)
          NOEMAJ(I,J,2,3) = K0
          NOEMAJ(I,J,3,3) = K1
        end DO
      end DO
!
      CALL GRILMIN(NOEMAJ,NOEMIN,XLAT,XLON,                                             &
                   NA,NMAJ,DGRW,D60KM,PI,PJ,WIDTKM)
!
      RETURN
      END
