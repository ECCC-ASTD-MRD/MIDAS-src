      subroutine intemod(EMOD,N,FLD,NI,NJ,BMAJ,NMAJ,BMIN,BCOORD,                        &
                         CGRTP,IG1,IG2,IG3,IG4,IUFAC,N1MIN,N2MIN,                       &
                         ISTAT)
!
      include "impnone.cdk90"
!
            INTEGER IG1,IG2,IG3,IG4,ISTAT,IUFAC,N,NI,NJ,NMAJ
            INTEGER N1MIN,N2MIN
            INTEGER BCOORD(3,5,*)
            INTEGER BMAJ(NMAJ,NMAJ,3,3)
            INTEGER BMIN(3,3,*)
            REAL    FLD(NI,NJ)
            REAL    EMOD(N)
            CHARACTER *1 CGRTP
!
!AUTEUR   - C. CHARETTE  C. THIBEAULT  FEV 90
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!               CORRECTIONS DES BUG SUR BSLICE ET DE LA DECLARATION DE B
!REVISION 002 - R. HOGUE  MAI 92
!               CORRECTIONS CAS REGIONAL:
!                  - MODIF. DU TEST QUI VERIFIE SI INTERPOLATION EST
!                    NECESSAIRE
!                  - LA VARIABLE FLD EST DEFINIE REAL AU LIEU D'INTEGER
!                  - DANS LE CAS SANS INTERP. EMOD = FLD * FLD
!
!LANGAGE  - FORTRAN
!
!ARGUMENTS
!    S    - EMOD   - FACTEUR D'AMPLIFICATION DE L'ERREUR DE PREVISION
!                    INTERPOLE AUX POINTS CIBLES
!    E    - N      - NOMBRE DE POINTS CIBLES
!    E    - FLD    - FACTEUR D'AMPLIFICATION DE L'ERREUR DE PREVISION
!                    SUR LA GRILLE
!    E    - NI,NJ  - DIMENSION DE LA GRILLE
!    E    - BMAJ   - DESCRIPTEURS DE LA GRILLE MAJEURE
!    E    - NMAJ   - DIMENSION DE LA GRILLE MAJEURE
!    E    - BMIN   - DESCRIPTEUR DE LA GRILLE MINEURE
!                    (UTILISE QUAND L'APPEL PROVIENT DE OAHOR)
!                    AUTREMENT BMIN(1,1) = 99999
!    E    - BCOORD - DESCRIPTEURS DES STATIONS
!                    (UTILISE QUAND L'APPEL PROVIENT DE OAFYL)
!    E    - CGRTP  - DESCRIPTEUR DE LA GRILLE
!    E      IG1,IG2- DU CHAMP A INTERPOLER
!    E      IG3,IG4-
!    E    - IUFAC - FICHIER QUI SERT A L INTERPOLATION
!    E    - N1MIN  - PREMIERE DIMENSION DE LA GRILLE MINEURE
!    E    - N2MIN  - DEUXIEME DIMENSION DE LA GRILLE MINEURE
!    E    - ISTAT  - STATUS DE L'EXECUTION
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
!
! NEW LAYOUT OF (BCOORD(3,5,N),N=1,NREP) (STATIONS)
!
! BCOORD(1,1,1)   POSITION NUMBER
! BCOORD(1,2,1)   (LATITUDE + 90.) * 10000.
! BCOORD(1,3,1)   LONGITUDE * 10000.
! BCOORD(1,4,1)   HOUR OF OBSERVATION
! BCOORD(1,5,1)   ELEVATION (M)
!
! BCOORD(2,1,1)   STARTING LEVEL
! BCOORD(2,2,1)   -20<= LAT < 0
! BCOORD(2,3,1)   LNKN1
! BCOORD(2,4,1)   YN COORD * 10. + 500000.
! BCOORD(2,5,1)   XN COORD * 10. + 500000.
!
! BCOORD(3,1,1)   ENDING LEVEL
! BCOORD(3,2,1)   0<= LAT =< 20
! BCOORD(3,3,1)   LNKS1
! BCOORD(3,4,1)   YS COORD * 10. + 500000.
! BCOORD(3,5,1)   XS COORD * 10. + 500000.
!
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
!IMPLICITES
      include "valxy2.cdk90"
!
!MODULES
      INTEGER EZQKDEF,EZSETOPT,GDLLSVAL
      EXTERNAL EZQKDEF,EZSETOPT,GDLLSVAL
!*
!-----------------------------------------------------------------------
!
      INTEGER I,IH,IMAJ,JMAJ,J,K0,LAT,LON,LINK0,IER,GDGEM,RDCDDIM
      INTEGER INDEX
      REAL, allocatable :: XLAT(:),XLON(:),TAR(:)
      LOGICAL QMIN,QSTN
      include "bitdecl.cdk90"
!
!
!_____ON DOIT GARDER L EQUIVALENT ENTIER DU TYPE DE GRILLE POUR
!     LES ROUTINES SCINT1 ET SCINT2 DANS RMNLIB. CES DEUX ROUTINES
!     NE SERONT PAS DISPONIBLES SUR UNIX.
!
      QMIN = .FALSE.
      QSTN = .FALSE.
      IF (BMIN(1,1,1)   .NE. 99999) QMIN = .TRUE.
      IF (BCOORD(1,1,1) .NE. 99999) QSTN = .TRUE.
!
      IF (QMIN) THEN
        IF (NI*NJ .EQ. N) THEN
          WRITE(6,*)'INTERPOLATION DU FACTEUR FD EST NON REQUISE'
          DO J=1,NJ
            DO I=1,NI
              EMOD(I+(J-1)*NI) = FLD(I,J)*FLD(I,J)
            end DO
          end DO
        ELSE
          RDCDDIM = (NI-1)*NJ
          IF (CGRTP .EQ. 'B' .AND. RDCDDIM .EQ. N) THEN
            DO J=1,NJ
              DO I=1,NI-1
                EMOD(I+(J-1)*(NI-1)) = FLD(I,J)*FLD(I,J)
              end DO
            end DO
          ELSE
            IF (N .GT. 0) THEN
              allocate(XLAT(N))
              allocate(XLON(N))
              allocate(TAR(N))
            ENDIF
            DO I=1, N
              LAT   = BMIN(1,2,I)
              LON   = BMIN(1,3,I)
              XLAT(I)  = 0.0001 * LAT - 90.
              XLON(I)  = LON * 0.0001
            end DO
!
!_________DEFINE INPUT GRID
!
            GDGEM = EZQKDEF(NI,NJ,CGRTP,IG1,IG2,IG3,IG4,IUFAC)
            IER = EZSETOPT('INTERP_DEGREE','LINEAR')
            IF (N .GT. 0) THEN
              IER = GDLLSVAL(GDGEM,TAR,FLD,XLAT,XLON,N)
              DO I=1, N
                EMOD(I) = TAR(I)*TAR(I)
              end DO
            ENDIF
            IF (N .GT. 0) THEN
              deallocate(XLAT)
              deallocate(XLON)
              deallocate(TAR)
            ENDIF
          ENDIF
        ENDIF
      ENDIF
      IF (QSTN) THEN
        IF (N .GT. 0) THEN
          allocate(XLAT(N))
          allocate(XLON(N))
          allocate(TAR(N))
        ENDIF
        DO I=1, N
          XLAT(I) = 0.01*FLOAT(BCOORD(1,2,I)/100 - 9000)
          XLON(I) = 0.01*FLOAT(BCOORD(1,3,I)/100)
        end DO
!
!_________DEFINE INPUT GRID
!
        GDGEM = EZQKDEF(NI,NJ,CGRTP,IG1,IG2,IG3,IG4,IUFAC)
        IER = EZSETOPT('INTERP_DEGREE','LINEAR')
        IF (N .GT. 0) THEN
          IER = GDLLSVAL(GDGEM,TAR,FLD,XLAT,XLON,N)
          DO I=1, N
            EMOD(I) = TAR(I)*TAR(I)
          end DO
        ENDIF
        IF (N .GT. 0) THEN
          deallocate(XLAT)
          deallocate(XLON)
          deallocate(TAR)
        ENDIF
      ENDIF
      RETURN
      END
