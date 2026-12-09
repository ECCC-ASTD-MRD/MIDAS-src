      subroutine brpsup(ELDALT,ELMALT,DONIALT,MARIALT,NELDA,NELMA,                      &
                        NVALDA,SUPOBS,LV1,LV2,                                          &
                         MAXLEV,ITEMS,DGRW,RDTODG,LONG)
      include "impnone.cdk90"
      INTEGER ITEMS,LONG,LV1,LV2,MAXLEV,NELDA,NELMA,NVALDA
      INTEGER ELDALT(NELDA),ELMALT(NELMA),MARIALT(NELMA,NVALDA)
      REAL    SUPOBS(MAXLEV,2*ITEMS+2),DONIALT(NELDA,NVALDA)
      REAL    DGRW,RDTODG
!
!AUTEUR   - C. CHARETTE RPN JAN 92
!
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    I    - ELDALT  - LISTE DES ELEMENTS DE DONNEES
!    I    - ELMALT  - LISTE DES ELEMENTS DE MARQUEURS
!    O    - DONOALT - TABLEAU DES DONNEES
!    O    - MARIALT - TABLEAU DES MARQUEURS
!    I    - NELDA   - NOMBRE D ELEMENTS DE DONNEES
!    I    - NELMA   - NOMBRE D ELEMENTS DE MARQUEURS
!    I    - NVALDA  - NOMBRE DE NIVEAUX A CONSIDER
!    I    - SUPOBS  - OBSERVATIONS DU SUPEROB
!    I    - LV1     - NIVEAU INFERIEUR DU SUPEROB
!    I    - LV2     - NIVEAU SUPERIEUR DU SUPEROB
!    I    - MAXLEV  - NOMBRE MAXIMUM DE NIVEAUX
!    I    - ITEMS   - NOMBRE D ITEMS A CONSIDER
!    I    - DGRW    - ORIENTATION DE LA PROJECTION P.S.
!    I    - RDTODG  - FACTEUR DE CONVERSION DEGRE-RADIAN
!    I    - LONG    - LONGITUDE DE SUPEROB
!*
!----------------------------------------------------------------------
!
      include "brpmarq.cdk90"
      include "brpparm.cdk90"
      include "brpelem.cdk90"
!
      INTEGER IDADR,IDAES,IDAGZ,IDAPP,IDATT,IDAVT
      INTEGER IMADR,IMAES,IMAGZ,IMAPP,IMATT,IMAVT,IT
      INTEGER IWK,LEV,NIV
      REAL    DIR,DLON,U,V,VIT,XMISS
      LOGICAL QDIR,QES,QGZ,QPP,QTT,QVIT
!
      include "itmdecl.cdk90"
      include "bitdecl.cdk90"
!
      DATA    XMISS                                                                     &
            / -4999. /
!
      IDAES  = -1
      IDADR  = -1
      IDAVT  = -1
      IDAPP  = -1
      IDATT  = -1
      IDAGZ  = -1
      IMAES  = -1
      IMADR  = -1
      IMAVT  = -1
      IMAPP  = -1
      IMATT  = -1
      IMAGZ  = -1
      QES    = .FALSE.
      QDIR   = .FALSE.
      QVIT   = .FALSE.
      QPP    = .FALSE.
      QTT    = .FALSE.
      QGZ    = .FALSE.
!
!_____TROUVER LES INDEX DES ELEMENTS DU BLOC EN ALTITUDE
!
        DO 10 IT = 1,NELDA
          IF(ELDALT(IT).EQ.ELEMENT(ELMPP)) IDAPP = IT
          IF(ELDALT(IT).EQ.ELEMENT(ELMGZ)) IDAGZ = IT
          IF(ELDALT(IT).EQ.ELEMENT(ELMTT)) IDATT = IT
          IF(ELDALT(IT).EQ.ELEMENT(ELMES)) IDAES = IT
          IF(ELDALT(IT).EQ.ELEMENT(ELMDR)) IDADR = IT
          IF(ELDALT(IT).EQ.ELEMENT(ELMVT)) IDAVT = IT
   10   CONTINUE
        DO 15 IT = 1,NELMA
          IF(ELMALT(IT).EQ.ELEMENT(ELMGZ)+MARCON) IMAGZ = IT
          IF(ELMALT(IT).EQ.ELEMENT(ELMPP)+MARCON) IMAPP = IT
          IF(ELMALT(IT).EQ.ELEMENT(ELMTT)+MARCON) IMATT = IT
          IF(ELMALT(IT).EQ.ELEMENT(ELMES)+MARCON) IMAES = IT
          IF(ELMALT(IT).EQ.ELEMENT(ELMDR)+MARCON) IMADR = IT
          IF(ELMALT(IT).EQ.ELEMENT(ELMVT)+MARCON) IMAVT = IT
   15   CONTINUE
        IF(IDAPP.NE.-1  ) QPP   = .TRUE.
        IF(IDAGZ.NE.-1  ) QGZ   = .TRUE.
        IF(IDATT.NE.-1  ) QTT   = .TRUE.
        IF(IDAES.NE.-1  ) QES   = .TRUE.
        IF(IDADR.NE.-1 ) QDIR  = .TRUE.
        IF(IDAVT.NE.-1 ) QVIT  = .TRUE.
!
      DLON = FLOAT(LONG) / 100.
      NIV = 0
      DO 100 LEV = LV1,LV2
        NIV = NIV + 1
        DONIALT(IDAPP,NIV) = SUPOBS(LEV,12) / CONPP
        MARIALT(IMAPP,NIV) = IBSET(MARIALT(IMAPP,NIV),MEOGEN)
!
        IF(QDIR .AND. SUPOBS(LEV,ITEMU+1).GT.XMISS) THEN
          U = SUPOBS(LEV,ITEMU+1) / CONVV
          V = SUPOBS(LEV,ITEMV+1) / CONVV
          IF(U.EQ.0.0 .AND. V.EQ.0.0) THEN
            VIT = 0.0
            DIR = 0.0
          ELSE
            VIT = SQRT(U*U + V*V)
            IWK = NINT(VIT)
            VIT = FLOAT(IWK)
            DIR = DGRW - RDTODG*ATAN2(V,U) + DLON
            IF(DIR.LE.0.0) DIR = DIR + 360.
            IF(DIR.GT.360.)DIR = DIR - 360.
          ENDIF
          IWK = NINT(DIR)
          DIR = FLOAT(IWK)
          DONIALT(IDADR,NIV) = DIR
          MARIALT(IMADR,NIV) = IBSET(MARIALT(IMADR,NIV),MEOGEN)
          DONIALT(IDAVT,NIV) = VIT
          MARIALT(IMAVT,NIV) = IBSET(MARIALT(IMAVT,NIV),MEOGEN)
        ENDIF
!
        IF(QGZ .AND. SUPOBS(LEV,ITEMZ+1).GT.XMISS) THEN
          DONIALT(IDAGZ,NIV) = SUPOBS(LEV,ITEMZ+1) / CONGZ
          MARIALT(IMAGZ,NIV) = IBSET(MARIALT(IMAGZ,NIV),MEOGEN)
        ENDIF
!
        IF(QTT .AND. SUPOBS(LEV,ITEMT+1).GT.XMISS) THEN
          DONIALT(IDATT,NIV) = SUPOBS(LEV,ITEMT+1) + CONTT
          MARIALT(IMATT,NIV) = IBSET(MARIALT(IMATT,NIV),MEOGEN)
        ENDIF
!
        IF(QES .AND. SUPOBS(LEV,ITEMH+1).GT.XMISS) THEN
          DONIALT(IDAES,NIV) = SUPOBS(LEV,ITEMH+1)
          MARIALT(IMAES,NIV) = IBSET(MARIALT(IMAES,NIV),MEOGEN)
        ENDIF
!
!
  100 CONTINUE
!
      RETURN
      END
