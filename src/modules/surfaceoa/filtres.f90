!
!**S/R - FILTRES APPLIQUE LE FILTRE DE L'USAGER AVANT LA SORTIE
!
      SUBROUTINE FILTRES(F, NI, NJ, NK, I0, J0, LL, MM, CF, NC, W)
      IMPLICIT NONE
      INTEGER  I0, J0, LL, MM, NI, NJ, NK, NC
      REAL     F(NI,NJ,NK), CF(NC), W(*)
!
!AUTEUR   - YVON R BOURASSA AUG 83
!
!REVISION 001 - C. THIBEAULT  C. CHOUINARD - AVR 89
!
!REVISION 002 - C. THIBEAULT  JUIN 91
!               DOCUMENTATION
!
!LANGAGE  -  FTN 77
!
!OBJET(FILTRES)
!             FILTRE LE VECTEUR F OU UN SOUS-ENSEMBLE DE F
!
!ARGUMENTS-
!    E/S  - F   -  VECTEUR A FILTRER......................F(NI,NJ,NK)
!     E   - NI  -  DIMENSIONS DE F
!     E   - NJ  -  DIMENSIONS DE F
!     E   - NK  -  DIMENSIONS DE F
!     E   - I0  -  COORDONNEE DU POINT INFERIEUR GAUCHE DE LA FENETRE
!     E   - J0  -  COORDONNEE DU POINT INFERIEUR DROIT DE LA FENETRE
!     E   - LL  -  NOMBRE DE POINTS SUR L'AXE X DE LA FENETRE
!     E   - MM  -  NOMBRE DE POINTS SUR L'AXE Y DE LA FENETRE
!     E   - CF  -  COEFFICIENTS A UTILISER
!     E   - NC  -  DIMENSION DE CF
!     S   - W   -  ESPACE DE TRAVAIL....................W(MAX(NI,NJ))
!
!*
!---------------------------------------------------------------------
!
      INTEGER I, J, K, L, ID, IG, JB, JH
!
!_____VERIFIER SI LES COORDONNEES DE LA FENETRE SONT A L'INTERIEUR
!     DES LIMITES
!
      IF (I0.GT.1.AND.I0.LT.(NI-1).AND.J0.GT.1.AND.J0.LT.(NJ-1)) THEN
         IG = I0
         JB = J0
      ELSE
         IG = 2
         JB = 2
      ENDIF
!
      IF ((I0+LL).GT.1 .AND. (I0+LL).LE.(NI-1) .AND.                                    &
          (J0+MM).GT.1 .AND. (J0+MM).LE.(NJ-1))   THEN
         ID = I0+LL
         JH = J0+MM
      ELSE
         ID = NI-1
         JH = NJ-1
      ENDIF
!
!_____BOUCLE DES PASSES DE LISSAGE
!
      DO L=1,NC
!
!_______OPERATOR TO F ALONG THE X-AXIS
!
         DO K=1,NK
           DO J=1,NJ
             DO I=IG,ID
               W(I) = F(I-1,J,K) -2.0*F(I,J,K) + F(I+1,J,K)
             end DO
             DO I=IG,ID
               F(I,J,K) = F(I,J,K) + CF(L)*W(I)
             end DO
           end DO
         end DO
!
!________OPERATOR TO F ALONG THE Y-AXIS
!
         DO K=1,NK
           DO I=1,NI
             DO J=JB,JH
               W(J) = F(I,J-1,K) -2.0*F(I,J,K) + F(I,J+1,K)
             end DO
             DO J=JB,JH
               F(I,J,K) = F(I,J,K) + CF(L)*W(J)
             end DO
           end DO
         end DO
       end DO
!
      RETURN
      END
