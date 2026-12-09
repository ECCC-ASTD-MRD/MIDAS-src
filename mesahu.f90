!**S/R MESAHU  -  PASSAGE DE ES A HU
!
      SUBROUTINE MESAHU(HU,ES,TX,PX,LNPS,MODP,SWTT,SWPH,                                &
                        NI,NK,N)
!
      include "impnone.cdk90"
      INTEGER NI, NK, N, MODP
      REAL HU(NI,NK), ES(NI,NK), TX(NI,NK)
      REAL PX(NK), LNPS(NI,*)
      REAL TEMP1
!
!
      LOGICAL SWTT, SWPH
!
!AUTEUR  N. BRUNET - JAN 91
!
!REVISION 001 B. BILODEAU - AOUT 1991 - ADAPTATION A UNIX
!
!OBJET(MESAHU)
!     CALCULE L'HUMIDITE SPECIFIQUE A PARTIR DE L'ECART DU POINT
!     DE ROSEE, DE LA TEMPERATURE ET DE LA PRESSION.
!     LES 'SWITCHES' LOGIQUES 'SWTT' ET 'SWPH' INDIQUENT SI ON
!     PASSE EN ARGUMENTS TT OU TV, ET SI ON VEUT TENIR COMPTE
!     DE LA PHASE GLACE DANS LES CALCULS DE SATURATION.
!     LA CLE 'MODP' INDIQUE LE MODE DE PASSAGE DE LA PRESSION.
!
!ARGUMENTS
!   SORTIE
!     HU - HUMIDITE SPECIFIQUE EN KG/KG
!   ENTREE
!     ES - (T-TD) EN DEG C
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
!
!*
!--------------------------------------------------------------------
      EXTERNAL HPALLOC,HPDEALLC
!
      REAL PN, TP
      POINTER (IPN,PN(N))
      POINTER (ITP,TP(N))
!
      REAL E, TD
      INTEGER K, I, ITER, NITER, IERR
!
      include "dintern.cdk90"
      include "fintern.cdk90"
!--------------------------------------------------------------------
      include "initcph.cdk90"
!
!
!     ALLOCATION DE L'ESPACE DE TRAVAIL
      CALL HPALLOC(IPN, (2*N), IERR, 1)
      CALL HPALLOC(ITP, N, IERR, 1)
      IF(SWTT)THEN
         NITER = 1
      ELSE
         NITER = 10
      END IF
!
      DO 10 K=1,NK
!
      include "modpr2.cdk90"
!
         DO 100 I=1,N
100         TP(I) = TX(I,K)
!
         DO 200 ITER=1,NITER
            DO 210 I=1,N
               TD = TP(I) - ES(I,K)
               IF(SWPH)THEN
                  E = FOEW(TD)
               ELSE
                  E = FOEWA(TD)
               END IF
               TEMP1   = PN(I)
               HU(I,K) = FOQFE(E,TEMP1)
               TP(I) = FOTTV(TX(I,K),HU(I,K))
210         CONTINUE
200      CONTINUE
!
10    CONTINUE
!
!
!     RELACHEMENT DE L'ESPACE DE TRAVAIL
      CALL HPDEALLC(IPN,IERR,1)
      CALL HPDEALLC(ITP,IERR,1)
!
      RETURN
      END
