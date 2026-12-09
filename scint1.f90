      subroutine scint1(ZI,NI,NJ,CGTYP,IG1,IG2,IG3,IG4,SYM)
      REAL ZI(NI,NJ)
!
!AUTEUR   - M. VALIN  -  AOU 84
!
!OBJET(SCINT1)
!         - INTERPOLATION D'UNE GRILLE A UNE AUTRE HORIZONTALEMENT
!           VERIFIER LA SORTE DE GRILLE, RENVERSER LE CHAMP AU BESOIN.
!
!LIBRAIRIES
!         - SOURCE  RMNSOURCELIB,ID=RMNP     DECK=SCINT1
!         - OBJET   RMNLIB,ID=RMNP
!
!ARGUMENTS
!   IN    - ZI    - CHAMP D'ENTREE (NI,NJ)
!   IN    - NI    - NOMBRE DE POINTS DANS DIRECTION EST - OUEST
!   IN    - NJ    - NOMBRE DE POINTS DANS DIRECTION NORD - SUD
!   IN    - CGTYP  - TYPE DE GRILLE(ZI)
!   IN    - IG1   - VOIR OUVRIR DESCRIPTEUR DE GRILLE (GRILLE D'ENTREE)
!   IN    - IG2   - ''      ''      ''           ''        ''       ''
!   IN    - IG3   - ''      ''      ''           ''        ''       ''
!   IN    - IG4   - ''      ''      ''           ''        ''       ''
!   IN    - SYM   - INDICATEUR DE SYMETRIE (VRAI SI VARIABLE EST SYMETRI
!
!LANGAGE  - RATFOR
!
!MODULES  - IGAXG, PERMUT
!
!NOTES    - LE CHAMP D'ENTREE ZI PEUT ETRE DETRUIT AU COURS
!           DE L'INTERPOLATION
!
!----------------------------------------------------------------
!
 
      LOGICAL SYM,VALIDE,OK
      REAL PI,PJ,D60,DGRW
      CHARACTER*1 CGTYP
 
      PARAMETER (MAXROOT=1000)
      COMMON /XYZROOT/ ROOTS(MAXROOT)
      INTEGER GLOBAL,NORTH,SOUTH,NORD,SUD
      PARAMETER(GLOBAL=0,NORTH=1,NORD=1,SOUTH=2,SUD=2)
      COMMON /SCT12/  IKOD,IHMPS,DGRW,DLAT,DLON,D60,PI,PJ,XFAC,XLA0,                    &
      XLO0
      REAL PHI1,PHI2,DS,LAMDA0
      EQUIVALENCE (PHI1,XLA0),(PHI2,XLO0),(DS,D60),(DGRW,LAMDA0)
 
      OK = .TRUE.
      XFAC = -1.0
      IF(CGTYP.EQ.'N'.OR.CGTYP.EQ.'S'.OR.CGTYP.EQ.'F')THEN
         IKOD = 7
         CALL CIGAXG(CGTYP,PI,PJ,D60,DGRW,IG1,IG2,IG3,IG4)
         IF(CGTYP.NE.'S')THEN
            IHMPS=1
         ELSE
            IHMPS=2
         ENDIF
      ELSE
         IF(CGTYP.EQ.'A')THEN
            OK=OK.AND.VALIDE('IG1',IG1,0,2)
            OK=OK.AND.VALIDE('IG2',IG2,0,1)
            IF((IG1.EQ.SOUTH))THEN
               XFAC=1.0
               IF((IG2.EQ.1))THEN
                  CALL PERMUT(ZI,NI,NJ)
               ENDIF
            ELSE
               IF((IG2.EQ.0))THEN
                  CALL PERMUT(ZI,NI,NJ)
               ENDIF
            ENDIF
            IF((IG1.EQ.GLOBAL))THEN
               IKOD=1
            ELSE
               IF((SYM))THEN
                  IKOD=2
               ELSE
                  IKOD=3
               ENDIF
            ENDIF
         ELSE
            IF(CGTYP.EQ.'H')THEN
               IKOD = 10
               CALL CIGAXG(CGTYP,XG1,PHI0,DS,LAMDA0,IG1,IG2,IG3,IG4)
               PHI2= .5*MOD(IG3,200)
               PHI1 = .5*(IG3/200)
               CALL XYFLCC(PI,PJ,PHI0,LAMDA0,PHI2,PHI2,LAMDA0,DS,1)
               PI = .5*(NI+1) - PI
               PJ = .5*(NJ+1) - PJ
            ELSE
               IF(CGTYP.EQ.'G')THEN
                  OK=OK.AND.VALIDE('IG1',IG1,0,2)
                  OK=OK.AND.VALIDE('IG2',IG2,0,1)
                  IF((IG1.EQ.SOUTH))THEN
                     XFAC=1.0
                     IF((IG2.EQ.1))THEN
                        CALL PERMUT(ZI,NI,NJ)
                     ENDIF
                  ELSE
                     IF((IG2.EQ.0))THEN
                        CALL PERMUT(ZI,NI,NJ)
                     ENDIF
                  ENDIF
                  IF((IG1.EQ.GLOBAL))THEN
                     IKOD=4
                  ELSE
                     IF((SYM))THEN
                        IKOD=5
                     ELSE
                        IKOD=6
                     ENDIF
                  ENDIF
               ELSE
                  IF(CGTYP.EQ.'L'.OR.CGTYP.EQ.'C') THEN
                     IKOD = 9
                     CALL CIGAXG(CGTYP,XLA0,XLO0,DLAT,DLON,IG1,IG2,IG3                  &
                     ,IG4)
                  ELSE
                     IF(CGTYP.EQ.'B')THEN
                        IKOD = 9
                        DLON = 360./FLOAT(NI-1)
                        XLO0 = 0.0
                        IF( (IG1.EQ.GLOBAL))THEN
                           DLAT = 180./FLOAT(NJ-1)
                           XLA0 = -90.
                        ELSE
                           IF( (IG1.EQ.NORD))THEN
                              DLAT = 90.0/FLOAT(NJ-1)
                              XLA0 = 0.0
                           ELSE
                              IF( (IG1.EQ.SUD))THEN
                                 DLAT = 90.0/FLOAT(NJ-1)
                                 XLA0 = -90.0
                              ENDIF
                           ENDIF
                        ENDIF
                        IF( (IG2.EQ.1))THEN
                           CALL PERMUT(ZI,NI,NJ)
                        ENDIF
                        WRITE(6,605)CGTYP
 605                    FORMAT(' INTERPOLATING FROM CGTYP=',A1)
                     ELSE
                        WRITE(6,600)
600                     FORMAT(                                                         &
      ' LA GRILLE SOURCE N EST PAS POLAIRE STEREOGRAPHIQUE,')
                        WRITE(6,601)
601                     FORMAT(                                                         &
                        ' GAUSSIENNE OU LATLON STANDARD (SCINT)')
                        IKOD=8
                     ENDIF
                  ENDIF
               ENDIF
            ENDIF
         ENDIF
      ENDIF
      IF((.NOT.OK))THEN
         IKOD=8
      ENDIF
      ROOTS(1) = 100.0
      IF(CGTYP.EQ.'G'.AND. NJ.GT.MAXROOT)THEN
         IKOD=8
         WRITE(6,602)
602      FORMAT(' TROP DE LATITUDES DANS LA GRILLE GAUSSIENNE')
         WRITE(6,603) NJ
603      FORMAT(' SOURCE  NLATS=',I10,' (SCINT)')
      ENDIF
      RETURN
      END
