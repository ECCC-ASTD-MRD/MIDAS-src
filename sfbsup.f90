      SUBROUTINE SFBSUP(ELDALT,ELMALT,BDATA,MARKER,NELDA,                               &
                        SUPOBS,MAXLEV,ITEMS,DGRW,RDTODG,LONG,CITRES)
      include "impnone.cdk90"
      INTEGER ITEMS,LONG,MAXLEV,NELDA
      REAL    DGRW,RDTODG
      CHARACTER *4 CITRES(ITEMS)
      include "brpparm.cdk90"
      INTEGER ELDALT(MXELM),ELMALT(MXELM),MARKER(MXELM)
      REAL    SUPOBS(MAXLEV,2*ITEMS+2),BDATA(MXELM)
!
!AUTHOR   - B. BRASNETT  JAN. 1994
!
!PURPOSE - TO PREPARE THE DATA ARRAY AND THE MARKER ARRAY OF A SUPEROB
!          FOR OUTPUT TO A BURP RECORD
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    I    - ELDALT  - LIST OF DATA ELEMENT DESCRIPTORS
!    I    - ELMALT  - LIST OF MARKER ELEMENT DESCRIPTORS
!    O    - BDATA   - DATA ARRAY
!    O    - MARKER  - MARKER ARRAY
!    I    - NELDA   - NUMBER OF DATA ELEMENTS IN SUPEROB (BURP FORMAT)
!    I    - SUPOBS  - DATA FOR SUPEROB
!    I    - MAXLEV  - NOMBRE MAXIMUM DE NIVEAUX
!    I    - ITEMS   - NOMBRE D ITEMS A CONSIDER
!    I    - DGRW    - ORIENTATION DE LA PROJECTION P.S.
!    I    - RDTODG  - FACTEUR DE CONVERSION DEGRE-RADIAN
!    I    - LONG    - LONGITUDE DE SUPEROB
!    I    - CITRES  - LIST OF ITEMS TO USE IN THE ANALYSIS
!*
!----------------------------------------------------------------------
!
      include "brpmarq.cdk90"
      include "brpelem.cdk90"
      include "itmdecl.cdk90"
!
      INTEGER IWK,LEV,N,DESCANO
      REAL    DIR,DLON,U,V,VIT,XMISS
!
      include "bitdecl.cdk90"
!
      DATA    XMISS, DESCANO  / -4999., 22192 /
!
      LEV = 1
      N = 0
!
      IF (SUPOBS(LEV,ITEMU+1).GT.XMISS .AND. SUPOBS(LEV,ITEMV+1) .GT.                   &
                                                          XMISS) THEN
        N = N + 1
        ELDALT(N)  = ELEMENT(ELMSDR)
        ELMALT(N) = ELEMENT(ELMSDR) + MARCON
        DLON = FLOAT(LONG) / 100.
        U = SUPOBS(LEV,ITEMU+1) / CONVV
        V = SUPOBS(LEV,ITEMV+1) / CONVV
        IF (U.EQ.0.0 .AND. V.EQ.0.0) THEN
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
        BDATA(N) = DIR
        MARKER(N) = IBSET(MARKER(N),MEOGEN)
!
        N = N + 1
        ELDALT(N)  = ELEMENT(ELMSVT)
        ELMALT(N) = ELEMENT(ELMSVT) + MARCON
        BDATA(N) = VIT
        MARKER(N) = IBSET(MARKER(N),MEOGEN)
      ENDIF
      IF (SUPOBS(LEV,ITEMZ+1).GT.XMISS) THEN
        N = N + 1
        ELDALT(N)  = ELEMENT(ELMPN)
        ELMALT(N) = ELEMENT(ELMPN) + MARCON
        BDATA(N) = SUPOBS(LEV,ITEMZ+1) / CONPP
        MARKER(N) = IBSET(MARKER(N),MEOGEN)
      ENDIF
      IF (SUPOBS(LEV,ITEMT+1).GT.XMISS) THEN
        N = N + 1
        IF (CITRES(ITEMT) .EQ. 'TS') THEN
          ELDALT(N)  = ELEMENT(ELMTS)
          ELMALT(N) = ELEMENT(ELMTS) + MARCON
          BDATA(N) = SUPOBS(LEV,ITEMT+1) + CONTT
        ELSEIF (CITRES(ITEMT) .EQ. 'TM') THEN
          ELDALT(N) = DESCANO
          ELMALT(N) = DESCANO + MARCON
          BDATA(N) = SUPOBS(LEV,ITEMT+1)
        ENDIF
        MARKER(N) = IBSET(MARKER(N),MEOGEN)
      ENDIF
      IF (SUPOBS(LEV,ITEMH+1).GT.XMISS) THEN
        N = N + 1
        ELDALT(N)  = ELEMENT(ELMES)
        ELMALT(N) = ELEMENT(ELMES) + MARCON
        BDATA(N) = SUPOBS(LEV,ITEMH+1)
        MARKER(N) = IBSET(MARKER(N),MEOGEN)
      ENDIF
      NELDA  = N
!
      RETURN
      END
