!DECK IDTYPOA
!**S/P IDTYPOA - CHANGE L IDTYP D'UN RAPPORT SELON BURP
!                A CELUI SELON L OA
!
      INTEGER FUNCTION IDTYPOA(IWRD)
!
      include "impnone.cdk90"
      INTEGER IWRD
!
!AUTEUR   - C. CHARETTE  JUIN 91
!
!REVISION 001 - J. HALLE JANVIER 93
!               DONNEES HUMSAT.
!
!REVISION 002 - J. HALLE JANVIER 94
!               DONNEES AMDARS/ACARS.
!
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!           I  - IWRD - IDTYP DE BURP
!
!NOTES    - VOIR DOCUMENT "BURPCLE3.DOC" (BANCO)
!           DE ROBERT MAILHOT (CMC)
!           POUR DESCRIPTION DE IDTYP DE BURP
!
!---------------------------------------------------------------------
!
      INTEGER MXIDBRP
      PARAMETER (MXIDBRP = 46)
      INTEGER IDBURP(MXIDBRP), IDOA(MXIDBRP)
      INTEGER I, IDTYP, INDEX
      DATA IDBURP                                                                       &
      /        12,  13,  14,  15,  16,  18,  32,  33,  34,  35,                         &
               36,  37,  38,  42,  63,  64,  86,  88, 128, 131, 132,                    &
              135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145,                    &
              146, 147, 149, 150, 151, 152, 153, 157, 158, 159,                         &
              160, 161, 162, 176 /
      DATA IDOA                                                                         &
      /         5,   6,  13,   5,   5,  13,   3,   4,   2,   1,                         &
                2,  14,   4,  19,  18,  25,   7,   8,   9,  16,  15,                    &
                1,   1,   3,   1,   2,   2,   4,   2,   5,   5,  18,                    &
                5,  12,   5,  10,  10,  11,  11,  19,  18,   2,                         &
                2,   4,   2,   5 /
!
      IDTYP = 0
      INDEX = -1
!
      DO 10 I = 1,MXIDBRP
        IF(IWRD .EQ. IDBURP(I)) THEN
          INDEX = I
          GO TO 20
        ENDIF
   10 CONTINUE
!
   20 IDTYP = IDOA(INDEX)
!
!_____BAD FLAG
!
      IF (IWRD.EQ.0 .OR. IDTYP.LE.0 .OR. INDEX.EQ.-1) IDTYP = 63
!
      IDTYPOA = IDTYP
!
      RETURN
      END
