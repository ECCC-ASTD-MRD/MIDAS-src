      subroutine altxgrp(TBVALD,DONIALT,MARIALT,ELDALT,ELMALT,                          &
                        NELDA,NELMA,NT,DATAONE,MARONE,                                  &
                        ELDONE,ELMONE,NP,CIDENT,DLT,DLO,TEMPS,NELDO)
!
      include "impnone.cdk90"
!
      INTEGER NELDA,NELDO,NELMA,NP,NT,TEMPS
      INTEGER ELDALT(NELDA),ELDONE(NELDA),TBVALD(NELDA,NT)
      INTEGER ELMALT(NELMA),ELMONE(NELMA),MARIALT(NELMA,NT)
      INTEGER MARONE(NELDA)
      REAL    DLT,DLO,DONIALT(NELDA,NT)
      REAL    DATAONE(NELDA)
      CHARACTER *9 CIDENT
!
!AUTEUR   - C. CHARETTE   OCT 91
!
!
!LANGAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    I    - TBVALDA - TABLEAU DES DONNEES COMPACTEES DES RAPPORTS
!                     REGROUPES
!    I    - DONIALT - TABLEAU DES DONNEES DECOMPACTEES DES RAPPORTS
!                     REGROUPES
!    I    - MARIALT - TABLEAU DES MARQUEURS DES RAPPORTS REGROUPES
!    I    - ELDALT  - LISTE DES ELEMENTS DES DONNEES
!    I    - ELMALT  - LISTE DES ELEMENTS DES MARQUEURS
!    I    - NELDA   - NOMBRE D ELEMENTS DES DONNEES
!    I    - NELMA   - NOMBRE D ELEMENTS DES MARQUEURS
!    I    - NT      - NOMBRE TOTAL DE RAPPORTS REGROUPES
!    O    - DATAONE - TABLEAU DES DONNEES DU RAPPORT EXTRAIT
!    O    - MARONE  - TABLEAU DES MARQUEURS DU RAPPORT
!    O    - ELDALT  - LISTE DES ELEMENTS DES DONNEES DU RAPPORT
!    O    - ELMALT  - LISTE DES ELEMENTS DES MARQUEURS DU RAPPORT
!    I    - NP      - INDEX DU RAPPORT A EXTRAIRE
!    O    - DLT     - LATITUDE DU RAPPORT
!    O    - DLO     - LONGITUDE DU RAPPORT
!    O    - TEMPS   - HEURE D OBSERVATION DU RAPPORT(HHMM)
!    O    - NELDO   - NOMBRE D ELEMENTS DES DONNEES DU RAPPORT
!
      EXTERNAL ITOC40
!
!*
!_____________________________________________________________
!
      include "brpparm.cdk90"
      include "brpelem.cdk90"
      INTEGER I,INDHRE,INDIDT,INDLAT,INDLON,INDSTN(3),N
      INTEGER IDADR,IDAES,IDAGZ,IDAPA,IDAPP,IDATT,IDAVT
      INTEGER IMADR,IMAES,IMAGZ,IMAPP,IMATT,IMAVT
      CHARACTER *3 STID(3)
      LOGICAL QDR,QES,QGZ,QHRE,QLAT,QLON,QPA,QPP,QSTN,QTT,QVT
!
!-------------------------------------------------------------------
!
      IDADR  = -1
      IDAES  = -1
      IDAGZ  = -1
      IDAPP  = -1
      IDAPA  = -1
      IDATT  = -1
      IDAVT  = -1
      IMADR  = -1
      IMAES  = -1
      IMAGZ  = -1
      IMAPP  = -1
      IMATT  = -1
      IMAVT  = -1
      INDIDT = -1
      INDLAT = -1
      INDLON = -1
      INDHRE = -1
      INDSTN(1) = -1
      INDSTN(2) = -1
      INDSTN(3) = -1
      QPA   = .FALSE.
      QPP   = .FALSE.
      QGZ   = .FALSE.
      QTT   = .FALSE.
      QES   = .FALSE.
      QDR   = .FALSE.
      QVT   = .FALSE.
      QHRE  = .FALSE.
      QLAT  = .FALSE.
      QLON  = .FALSE.
      QSTN  = .FALSE.
!
!_____TROUVER LES INDEX DES ELEMENTS
!
      DO 10 N = 1,NELDA
        IF(ELDALT(N).EQ.ELEMENT(ELMPA )) IDAPA     = N
        IF(ELDALT(N).EQ.ELEMENT(ELMPP )) IDAPP     = N
        IF(ELDALT(N).EQ.ELEMENT(ELMGZ )) IDAGZ     = N
        IF(ELDALT(N).EQ.ELEMENT(ELMTT )) IDATT     = N
        IF(ELDALT(N).EQ.ELEMENT(ELMES )) IDAES     = N
        IF(ELDALT(N).EQ.ELEMENT(ELMDR )) IDADR     = N
        IF(ELDALT(N).EQ.ELEMENT(ELMVT )) IDAVT     = N
        IF(ELDALT(N).EQ.ELEMENT(ELMID )) INDIDT    = N
        IF(ELDALT(N).EQ.ELEMENT(ELMLT )) INDLAT    = N
        IF(ELDALT(N).EQ.ELEMENT(ELMLO )) INDLON    = N
        IF(ELDALT(N).EQ.ELEMENT(ELMHH )) INDHRE    = N
        IF(ELDALT(N).EQ.ELEMENT(ELMST1)) INDSTN(1) = N
        IF(ELDALT(N).EQ.ELEMENT(ELMST2)) INDSTN(2) = N
        IF(ELDALT(N).EQ.ELEMENT(ELMST3)) INDSTN(3) = N
   10 CONTINUE
      DO 15 N = 1,NELMA
        IF(ELMALT(N).EQ.ELEMENT(ELMGZ )+MARCON ) IMAGZ = N
        IF(ELMALT(N).EQ.ELEMENT(ELMPP )+MARCON ) IMAPP = N
        IF(ELMALT(N).EQ.ELEMENT(ELMTT )+MARCON ) IMATT = N
        IF(ELMALT(N).EQ.ELEMENT(ELMES )+MARCON ) IMAES = N
        IF(ELMALT(N).EQ.ELEMENT(ELMDR )+MARCON ) IMADR = N
        IF(ELMALT(N).EQ.ELEMENT(ELMVT )+MARCON ) IMAVT = N
   15 CONTINUE
      IF(IDAPA.NE.-1     ) QPA   = .TRUE.
      IF(IDAPP.NE.-1     ) QPP   = .TRUE.
      IF(IDAGZ.NE.-1     ) QGZ   = .TRUE.
      IF(IDATT.NE.-1     ) QTT   = .TRUE.
      IF(IDAES.NE.-1     ) QES   = .TRUE.
      IF(IDADR.NE.-1     ) QDR   = .TRUE.
      IF(IDAVT.NE.-1     ) QVT   = .TRUE.
      IF(INDLAT.NE.-1    ) QLAT  = .TRUE.
      IF(INDLON.NE.-1    ) QLON  = .TRUE.
      IF(INDHRE.NE.-1    ) QHRE  = .TRUE.
      IF(INDSTN(1).NE.-1 ) QSTN  = .TRUE.
!
!_____EXTRAIRE LA LATITUDE, LA LONGITUDE ET L HEURE DU RAPPORT
!
        TEMPS = -1
        DLT   = -1
        DLO   = -1
        IF(QLAT .AND. QLON) THEN
          DLT = DONIALT(INDLAT,NP) - 90.
          DLO = DONIALT(INDLON,NP)
        ENDIF
        IF(QHRE) THEN
          TEMPS  = TBVALD(INDHRE,NP)
        ENDIF
!
!_______MAUVAIS RAPPORT
!
        IF(.NOT.QPP) THEN
          WRITE(6,*)' ALTXGRP-***PRESSION MANQUE*** '
          RETURN
        ENDIF
!
!_______COPIER LES ELEMENTS ET LES DONNEES
!       POUR ECRIRE UN ENREGISTREMENT DE CE RAPPORT
!
        N = 0
        NELDO = 0
        IF (QPP) THEN
          N = N + 1
          ELDONE(N) = ELEMENT(ELMPP)
          ELMONE(N) = ELEMENT(ELMPP) + MARCON
          DATAONE(N) = DONIALT(IDAPP,NP)
          MARONE (N) = MARIALT(IMAPP,NP)
        ENDIF
!
        IF (QPA) THEN
          N = N + 1
          ELDONE(N) = ELEMENT(ELMPA)
          DATAONE(N) = DONIALT(IDAPA,NP)
        ENDIF
!
        IF(QGZ ) THEN
          N = N + 1
          ELDONE(N) = ELEMENT(ELMGZ)
          ELMONE(N) = ELEMENT(ELMGZ) + MARCON
          DATAONE(N) = DONIALT(IDAGZ,NP)
          MARONE(N)  = MARIALT(IMAGZ,NP)
        ENDIF
!
        IF(QTT ) THEN
          N = N + 1
          ELDONE(N) = ELEMENT(ELMTT)
          ELMONE(N) = ELEMENT(ELMTT) + MARCON
          DATAONE(N) = DONIALT(IDATT,NP)
          MARONE(N)  = MARIALT(IMATT,NP)
        ENDIF
!
        IF(QES ) THEN
          N = N + 1
          ELDONE(N) = ELEMENT(ELMES)
          ELMONE(N) = ELEMENT(ELMES) + MARCON
          DATAONE(N) = DONIALT(IDAES,NP)
          MARONE(N)  = MARIALT(IMAES,NP)
        ENDIF
!
        IF(QDR ) THEN
          N = N + 1
          ELDONE(N) = ELEMENT(ELMDR)
          ELMONE(N) = ELEMENT(ELMDR) + MARCON
          DATAONE(N) = DONIALT(IDADR,NP)
          MARONE(N)  = MARIALT(IMADR,NP)
        ENDIF
!
        IF(QVT ) THEN
          N = N + 1
          ELDONE(N) = ELEMENT(ELMVT)
          ELMONE(N) = ELEMENT(ELMVT) + MARCON
          DATAONE(N) = DONIALT(IDAVT,NP)
          MARONE(N)  = MARIALT(IMAVT,NP)
        ENDIF
!
        NELDO = N
!
!_______DECODER LE STNID
!
        IF(QSTN)    THEN
          DO 30 I=1,3
            STID(I) = '   '
            CALL ITOC40(STID(I),TBVALD(INDSTN(I),NP),3)
   30     CONTINUE
          CIDENT = STID(1)//STID(2)//STID(3)
        ELSE
          CIDENT = '*INCONNU*'
        ENDIF
!
        RETURN
        END
