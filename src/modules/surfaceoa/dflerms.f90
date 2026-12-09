      subroutine dflerms(NOM,MSG)
!
      include "impnone.cdk90"
!
      CHARACTER *(*) NOM,MSG
!
!AUTEUR   C CHARETTE RPN  MAI 92
!
!OBJET    - ECRIRE LES MESSAGES SUR L'UNITE NO. 6
!
!LANGAGE  - FORTRAN 77
!
!ARGUMENTS-
!   E     - NOM     - NOM DU PROGRAMME
!   E     - MSG  - MESSAGE A TRANSMETTRE
!
!*
!--------------------------------------------------------------
      WRITE(6,*)' ***************************************************'
      WRITE(6,*)' *                                                 *'
      WRITE(6,*)' *                                                 *'
      WRITE(6,*)' *',' ',NOM,'-',MSG,'*'
      WRITE(6,*)' *                                                 *'
      WRITE(6,*)' *                                                 *'
      WRITE(6,*)' ***************************************************'
      RETURN
      END
