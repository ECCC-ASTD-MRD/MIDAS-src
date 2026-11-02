!**S/R MHUAES  -  PASSAGE DE HU A ES
!
      SUBROUTINE MHUAES(ES,HU,TX,PX,LNPS,MODP,SWTT,SWPH,                                &
                        NI,NK,N)
!
      include "impnone.cdk90"
      INTEGER NI, NK, N, MODP
      REAL ES(NI,NK), HU(NI,NK), TX(NI,NK)
      REAL PX(NK), LNPS(NI,*)
      REAL TEMP1
!
!
      LOGICAL SWTT, SWPR, SWPH
!
!AUTEUR  N. BRUNET - JAN 91
!
!REVISION 001 B. BILODEAU - AOUT 1991 - ADAPTATION A UNIX
!
!OBJET(MHUAES)
!     CALCULE L'ECART DU POINT DE ROSEE (T-TD=ES) A PARTIR DE
!     L'HUMIDITE SPECIFIQUE, DE LA TEMPERATURE ET DE LA PRESSION.
!     LES 'SWITCHES' LOGIQUES 'SWTT' ET 'SWPH' INDIQUENT SI ON
!     PASSE EN ARGUMENTS TT OU TV, ET SI ON VEUT TENIR COMPTE
!     DE LA PHASE GLACE DANS LES CALCULS DE SATURATION.
!     LA CLE 'MODP' INDIQUE LE MODE DE PASSAGE DE LA PRESSION.
!
!ARGUMENTS
!   SORTIE
!     ES - ECART DU POINT DE ROSEE EN DEG C
!   ENTREE
!     HU - HUMIDITE SPECIFIQUE EN KG/KG
!     TX - TEMP. OU TEMP. VIRTUELLE EN DEG K
!     PX - VOIR 'MODP'
!     LNPS - VOIR 'MODP'
!     MODP - MODE DE PASSAGE DE LA PRESSION
!            (UNITES S.I. SEULEMENT)
!       *MODP=0 SIGNIFIE QU'ON PASSE DES NIVEAUX DE PRESSION
!               DANS 'PX'.
!       *MODP=1 SIGNIFIE QU'ON PASSE LES NIVEAUX SIGMA DANS 'PX'
!               ET LES PS DANS 'LNPS'. (PS=PRESSION EN SURFACE).
!       *MODP=2 SIGNIFIE QU'ON PASSE LES LN NIVEAUX SIGMA DANS 'PX'
!               ET LES LNPS DANS 'LNPS'.
!       *MODP=3 SIGNIFIE QUE LA PRESSION, EN TOUS POINTS,
!               EST PASSEE DANS 'LNPS(NI,*)'.(UNITE = PA).
!       *MODP=4 COMME MODP=2,SAUF QUE LNPS EST EN MB.
!               (EXCEPTION A L'EMPLOI DES UNITES S.I.).
!       *MODP=5 SIGNIFIE QU'ON PASSE LES LN DES NIVEAUX DE
!               PRESSION DANS 'PX' - EN MB.
!               (AUTRE EXCEPTION AU SYSTEME S.I.)
!     SWTT - SI .TRUE., ON PASSE TT EN ARGUMENT
!          - SI .FALSE.,   "     TV      "
!     SWPH - SI .TRUE., PHASE EAU ET GLACE CONSIDEREE
!          - SI .FALSE., PHASE EAU SEULEMENT, POUR TOUTE TEMP.
!     NI - DIMENSION HORIZONTALE
!     NK - DIMENSION VERTICALE
!     N - NOMBRE DE POINTS TRAITES
!
!IMPLICITES
      include "consphy.cdk90"
!MODULES
      EXTERNAL HPALLOC,HPDEALLC
!
!NOTES
!     SI HU EST .LE.0, ON NE CHANGE PAS LA VALEUR DE HU, MAIS
!     ON OFFRE, COMME ARGUMENT AUX FONCTIONS INTERNES,
!     MAX(HU,0.0000000001). CECI POUR EMPECHER L'OCCURENCE
!     D'UN LOG D'UN NOMBRE NEGATIF.
!
!*
!--------------------------------------------------------------------
      REAL, allocatable :: PN(:), TP(:)
!
      REAL E, CTE, TD, PETIT
      INTEGER  K, I, IERR
!
      include "dintern.cdk90"
      include "fintern.cdk90"
!--------------------------------------------------------------------
      include "initcph.cdk90"
!
!
!     ALLOCATION DE L'ESPACE DE TRAVAIL
      allocate(PN(N))
      allocate(TP(N))

      PETIT = 0.0000000001
!
      DO K=1,NK
!
      include "modpr2.cdk90"
!
         IF(SWTT)THEN
            DO I=1,N
               TP(I) = TX(I,K)
             end DO
         ELSE
            DO I=1,N
               TP(I) = FOTTV(TX(I,K), HU(I,K))
             end DO
         END IF
!
         DO I=1,N
           TEMP1 = PN(I)
           E = FOEFQ(MAX(PETIT,HU(I,K)), TEMP1)
           CTE = ALOG(E/610.78)
           TD = (35.86*CTE - 17.269*TRPL)/(CTE - 17.269)
!
           IF(TD.LT.TRPL.AND.SWPH)THEN
!
             TD = (7.66*CTE - 21.875*TRPL)/(CTE - 21.875)
           END IF
!
           ES(I,K) = TP(I) - TD
!
         end DO
!
       end DO
!
!     RELACHEMENT DE L'ESPACE DE TRAVAIL
      deallocate(PN)
      deallocate(TP)
!
      RETURN
      END
