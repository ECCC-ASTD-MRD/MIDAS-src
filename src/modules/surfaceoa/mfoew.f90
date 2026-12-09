!**S/R MFOEW  -  TENSION DE VAPEUR SATURANTE
!
      SUBROUTINE MFOEW(EW,TT,NI,NK,N)
!
      include "impnone.cdk90"
      INTEGER NI, NK, N
      REAL EW(NI,NK), TT(NI,NK)
!
!
!AUTEUR  N. BRUNET - JAN 91
!
!OBJET(MFOEW)
!     CALCULE LA TENSION DE VAPEUR SATURANTE EW OU EI.
!     PHASE EAU OU GLACE CONSIDEREE, SELON LA TEMPERATURE.
!
!ARGUMENTS
!   SORTIE
!     EW - TENSION DE VAPEUR SATURANTE EN PA
!   ENTREE
!     TT - TEMPERATURE EN DEG K
!     NI - DIMENSION HORIZONTALE
!     NK - DIMENSION VERTICALE
!     N - NOMBRE DE POINTS TRAITES
!
!IMPLICITES
      include "consphy.cdk90"
!*
!--------------------------------------------------------------------
      INTEGER K, I
      include "dintern.cdk90"
      include "fintern.cdk90"
!--------------------------------------------------------------------
      include "initcph.cdk90"
!
      DO 10 K=1,NK
      DO 15 I=1,N
         EW(I,K) = FOEW(TT(I,K))
15    CONTINUE
10    CONTINUE
!
      RETURN
      END
