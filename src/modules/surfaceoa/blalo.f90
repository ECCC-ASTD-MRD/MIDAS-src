      SUBROUTINE BLALO(IUOUT,NLATG,ILATH,ILG,IG1,ISTAT,                                 &
                        NITRAV,CLIP,TARGET,DDUM1,FLD,BUFR,BUFI,                         &
                        FSTWRK,NPACK,DLA0,DLO0,IUGRID)
!
      include "impnone.cdk90"
      INTEGER IG1,ILG,ISTAT,IUOUT,NLATG,ILATH,NPACK,IUGRID
      INTEGER NITRAV(NLATG), BUFI(ILG)
      REAL    FLD(ILG-1,NLATG,2)
      REAL    DDUM1(NLATG)
      REAL    FSTWRK(ILG,NLATG)
      REAL    DLA0,DLO0
      CHARACTER *8 CLIP,TARGET
      REAL (KIND=8) :: BUFR((ILG/2 +1)*(ILG/2 +1))
!
!AUTHOR B. BRASNETT, FEBRUARY 2009
!
!LANGAGE  - FORTRAN
!
!PURPOSE  - TO DEFINE 2 SETS OF LONGITUDES AND LATITUDES THAT CORRESPOND
!           TO THE LOCATIONS OF THE POINTS OF 2 GRIDS:
!             1. "TRAVAIL"  - WORKING GRID (MAY BE REDUCED NEAR POLES)
!             2. "TARGET"   - FINAL GRID ON WHICH THE ANALYSIS WILL BE
!                             WRITTEN
!           FOR REDUCED LAT-LONG GRID, NITRAV WILL CONTAIN THE NUMBER OF
!           POINTS ON EACH LATITUDE CIRCLE OF THE WORKING GRID
      include "oalib.cdk90"
!
!ARGUMENTS
!
!   I     - IUOUT  - NO. DU FICHIER DE SORTIE
!   I     - NLATG  - NOMBRE DE LATITUDE GLOBALE
!   I     - ILATH  - NOMBRE DE LATITUDE HEMISPHERIQUE
!   I     - ILG    - NOMBRE DE POINTS SUR CERCLE DE LATITUDE
!   I     - IG1    - TYPE DE GRILLE (IG1=1-H.N., IG1=2-H.S.,
!                                    IG1=0-GLOBALE)
!  I/S    - ISTAT  - INDICATEUR D'ERREUR
!   S     - NITRAV - VECTEUR CONTENANT LE NOMBRE DE POINTS SUR CHAQUE
!                    CERCLE DE LATITUDE DE LA GRILLE D'ANALYSE
!   I     - CLIP   - CLE POUR DEFINIR LAT LON DE LA GRILLE D'ANALYSE
!                    DE TRAVAIL
!   I     - TARGET - CLE POUR DEFINIR LAT-LON DE LA GRILLE D'ANALYSE
!                    FINALE
!   I     - DDUM1  - VECTEUR DE TRAVAIL POUR S.S. GRGG
!   I     - FLD    - VECTEUR DE TRAVAIL POUR LAT, LONG
!   I     - NPACK  - PACKING RATIO
!   i     - DLA0   - GRID SPACING IN NORTH-SOUTH DIRECTION
!   I     - DLO0   - GRID SPACING IN EAST-WEST DIRECTION
!   I     - IUGRID - UNIT NUMBER OF THE GRID DEFINITION FILE
!
            INTEGER  FSTECR
            EXTERNAL FSTECR,GRLL,SENDMSG,RDCDB
!*
!--------------------------------------------------------------------
!
      INTEGER IER,J,NIMIN,NITRL,NJMIN,NJTRL,RDCDIM
      INTEGER IG1TAR,IG2TAR,IG3TAR,IG4TAR,I,DIM,VECDEX,IN1,IN2
      REAL    TOL,LLLAT,LLLON
      CHARACTER *1 CGRTTAR
      LOGICAL QTABLE
      DATA TOL /0.0002/
!
!
!
!_____COMPUTES LIMITS OF TRIAL AND TARGET
!
      NITRL = ILG
      NJTRL = NLATG
      CGRTTAR = 'B'
!
      IF (IG1.EQ.0 .AND. TARGET.EQ.'GLOBAL') THEN
        NIMIN = ILG - 1
        NJMIN = NLATG
        IG1TAR = 0
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
        lllat = -90.
        lllon = 0.
      ELSE IF (IG1.EQ.0 .AND. TARGET.EQ.'NORD') THEN
        NIMIN = ILG - 1
        NJMIN = (nlatg-1)/2 + 1
        IG1TAR = 1
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
        lllat = 0.
        lllon = 0.
      ELSE IF (IG1.EQ.1 .AND. TARGET.EQ. 'NORD')THEN
        NIMIN=ILG - 1
        NJMIN= (nlatg-1)/2 + 1
        IG1TAR = 1
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
        lllat = 0.
        lllon = 0.
      ELSE IF (IG1.EQ.0 .AND. TARGET.EQ.'SUD') THEN
        NIMIN = ILG - 1
        NJMIN = (nlatg-1)/2 + 1
        IG1TAR = 2
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
        lllat = -90.
        lllon = 0.
      ELSE IF (IG1.EQ.2 .AND. TARGET.EQ.'SUD') THEN
        NIMIN = ILG - 1
        NJMIN = (nlatg-1)/2 + 1
        IG1TAR = 2
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
        lllat = -90.
        lllon = 0.
      ELSE
        WRITE(6,600)IG1,TARGET
 600    FORMAT(' BLALO - IG1=',I3,', MUST BE 0, 1, OR 2 AND',/                          &
              ' PARAMETER *TARGET*=',A8,', MUST BE GLOBAL, NORD OR SUD')
        ISTAT = 0
        CALL SENDMSG('OA','BLALO- IG1 OR PARAMETER *TARGET* NOT VALID',                 &
                     1,'NON')
        RETURN
      ENDIF
!
      CALL GRLL(FLD(1,1,1),FLD(1,1,2),NIMIN,NJMIN,LLLAT,LLLON,DLA0,DLO0)
!
      IER =FSTECR(FLD(1,1,1),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN,                      &
                  1,0,0,0,'C','LA','TARGET',CGRTTAR,IG1TAR,IG2TAR,                      &
                  IG3TAR,IG4TAR,1,.TRUE.)
      IER =FSTECR(FLD(1,1,2),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN,                      &
                  1,0,0,0,'C','LO','TARGET',CGRTTAR,IG1TAR,IG2TAR,                      &
                  IG3TAR,IG4TAR,1,.TRUE.)
!
      IF (CLIP .EQ. 'NON') THEN
        WRITE(IUGRID)CGRTTAR
        WRITE(IUGRID)NJMIN
!
        DO J=1,NJMIN
          NITRAV(J) = NIMIN
        end DO
        WRITE(IUGRID) NITRAV
        DIM = NIMIN*NJMIN
        WRITE(IUGRID) DIM
!
!_______NOW WRITE THE LATITUDES AND LONGITUDES OF THE WORKING GRID
!
        DO J=1,NJMIN
          DO I=1,NIMIN
            VECDEX = (J-1)*NIMIN + I
            IN2 =  1 + (VECDEX - 1)/ILG
            IN1 = VECDEX - (IN2 -1)*ILG
            FSTWRK(IN1,IN2) = FLD(I,J,1)
          end DO
        end DO
        WRITE(IUGRID)FSTWRK
        DO J=1,NJMIN
          DO I=1,NIMIN
            VECDEX = (J-1)*NIMIN + I
            IN2 =  1 + (VECDEX - 1)/ILG
            IN1 = VECDEX - (IN2 -1)*ILG
            FSTWRK(IN1,IN2) = FLD(I,J,2)
          end DO
        end DO
        WRITE(IUGRID)FSTWRK
      ELSE IF (CLIP .EQ. 'OUI') THEN
        QTABLE = .TRUE.
        CALL RDCDB(FLD(1,1,1),FLD(1,1,2),NIMIN,NJMIN,LLLAT,QTABLE,                      &
                   NITRAV,IG1TAR,TOL,RDCDIM,BUFR,BUFI)
        WRITE(IUGRID)CGRTTAR
        WRITE(IUGRID)NJMIN
        WRITE(IUGRID) NITRAV
        WRITE(IUGRID) RDCDIM
        DO J=1,RDCDIM
          FSTWRK(J,1) = FLD(J,1,1)
        end DO
        WRITE(IUGRID)FSTWRK
        DO J=1,RDCDIM
          FSTWRK(J,1) = FLD(J,1,2)
        end DO
        WRITE(IUGRID)FSTWRK
      ELSE
        WRITE(6,*)' BLALO- CLE *CLIP* NON VALIDE ',CLIP
        ISTAT = 0
        CALL SENDMSG('OA',' BLALO- CLE *CLIP* NON VALIDE',1,'NON')
        RETURN
      ENDIF
!
      RETURN
      END
