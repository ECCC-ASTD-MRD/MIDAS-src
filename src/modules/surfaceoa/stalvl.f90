      subroutine stalvl(LVASS,NLASS,LVFL,LVSTA,NLSTA)
!
      include "impnone.cdk90"
      INTEGER LVFL,LVASS,NLSTA,LVSTA(NLSTA),NLASS
!
!AUTEUR   - C. THIBEAULT  JUIN 86
!
!LANGAGE  - FORTRAN
!
      include "oalib.cdk90"
!ARGUMENTS
!    S    - LVASS - NIVEAU ASSIGNE
!    S    - NLASS - NO. DU NIVEAU DE LVASS DANS LVSTA
!    E    - LVFL  - NIVEAU DU RAPPORT
!    E    - LVSTA - NIVEAUX DE STATISTIQUES
!    E    - NLSTA - NOMBRE DE NIVEAUX DE STATISTIQUES
!*
!--------------------------------------------------------------------
!
      INTEGER LEV,LVLO,LVUP
!
      LVASS = -1
      IF(LVFL .EQ. 0) RETURN
      IF (LVFL .GT. 1000000) LVFL = LVFL - 1000000
        IF (LVFL .GE. LVSTA(1)) LVASS = LVSTA(1)
        IF (LVFL .GE. LVSTA(1)) NLASS = 1
        IF (LVFL .LE.   LVSTA(NLSTA)) LVASS = LVSTA(NLSTA)
        IF (LVFL .LE.   LVSTA(NLSTA)) NLASS = NLSTA
        IF (LVFL.LT.LVSTA(1) .AND. LVFL.GT.LVSTA(NLSTA)) THEN
          DO 10 LEV =1,NLSTA
            IF (LVSTA(LEV) .LT. LVFL) GO TO 20
   10     CONTINUE
          WRITE(6,*)' DECODER-BUG IN SINGLE LEVEL '
!
   20     LVUP = LVSTA(LEV-1) - LVFL
          LVLO = LVFL - LVSTA(LEV)
          IF (LVUP .GT. LVLO) THEN
            LVASS = LVSTA(LEV)
            NLASS = LEV
          ELSE
            LVASS = LVSTA(LEV-1)
            NLASS = LEV-1
          ENDIF   !  FOUND THE CLOSEST LEVEL
        ENDIF
!
      RETURN
      END
