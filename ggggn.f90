!
!**S/P GGGGN - ANALYSE SPECTRALE DES CHAMPS D'ENTREE
!
      SUBROUTINE GGGGN(FLD1,FLD2,FLD3,FLD4,LONE,NLATHE,LATE,                            &
                       LONS,NLATHS,LATS,KHEM,KSYM,IT,NKNIV,CITMPRE)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      INTEGER IT,LATE,LATS,LONE,LONS,NLATHE,NLATHS,KHEM,KSYM,NKNIV
      REAL    FLD1(LONE*LATE,NKNIV), FLD2(LONE*LATE,NKNIV)
      REAL    FLD3(LONS*LATS,NKNIV), FLD4(LONS*LATS,NKNIV)
      CHARACTER *4 CITMPRE(IT)
!
!AUTEUR   - C. THIBEAULT  C. CHARETTE  JAN 91
!              FAIT A PARTIR DU CODE DE GGFILN
!
!REVISION 1.  B. BRASNETT MAY 1997
!             TEST FOR U COMPONENT OF WIND EXPLICITLY RATHER THAN ITEM 1
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    E    - FLD1,FLD2 - CHAMPS D'ENTREE
!    S    - FLD3,FLD4 - CHAMPS DE SORTIE
!    E    - LONE   - NOMBRE DE POINTS SUR CERCLE DE LATITUDE (ENTREE)
!    E    - NLATHE - NOMBRE DE LATITUDES DANS UNE HEMISPHERE (ENTREE)
!    E    - LATE   - NOMBRE DE LATITUDES LU DU FICHIER       (ENTREE)
!    E    - LONS   - NOMBRE DE POINTS SUR CERCLE DE LATITUDE (SORTIE)
!    E    - NLATHS - NOMBRE DE LATITUDES DANS UNE HEMISPHERE (SORTIE)
!    E    - LATS   - NOMBRE DE LATITUDES LU DU FICHIER       (SORTIE)
!    E    - KHEM   - HEMISPHERE, 1=N, 2=S, 0=G
!    E    - KSYM   - SYMETRIE, +1=SYMETRIQUE, -1=ANTISYMETRIQUE
!    E    - IT     - ITEM
!    E    - NKNIV  - NOMBRE DE NIVEAUX A PROCESSER
!
!MODULES  -
            EXTERNAL GAUSS,GGASPN,GWAQDN,QDAGWN,SPAGGN
!
!NOTES    - DANS LE CAS DE U, V LA TRANSFORMATION SE FAIT D'ABORD
!           A Q, D. CE SONT Q ET D QUI SONT FILTRES SPECTRALEMENT.
!*
!------------------------------------------------------------------------
!
      real, dimension(:), pointer :: ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2
      real, dimension(:), pointer ::IDUM3, IEPSI,ICOEF1
      real, dimension(:), pointer :: ICOEF2,IALP,IDALP,IWRK1,IWRK2
      integer, dimension(:), pointer :: ILRS,ILRA
      integer :: LM,LA
      INTEGER LENALP

      COMMON /RESPAC2/ ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,                       &
                       IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2,                      &
                       LM,LA,LENALP,ILRS,ILRA

            !include "respac2.cdk90"
!

!
!_____COMPOSANTES DES VENTS
!
      IF (CITMPRE(IT) .EQ. 'UU') THEN
         CALL GAUSS(NLATHE,ICOA,IW,ISIA,IRAD,                   &
                    IWOCS,IDUM1,IDUM2,IDUM3)
!
        CALL GWAQDN(ICOEF1,ICOEF2,ILRA,ILRS,                    &
                    LM,FLD1,FLD2,LONE,NLATHE,                                           &
                    ICOA,ISIA,IWOCS,KHEM,                             &
                    IALP,IDALP,IEPSI,ILRS,                      &
                    LA,IWRK1,IWRK2,1.0,LATE,NKNIV)
!
         CALL GAUSS(NLATHS,ICOA,IW,ISIA,IRAD,                   &
                    IWOCS,IDUM1,IDUM2,IDUM3)
!
         CALL QDAGWN(FLD3,FLD4,LONS,NLATHS,ICOEF1,ICOEF2,                   &
                    ILRA,ILRS,LM,ICOA,ISIA,KHEM,                &
                    IALP,IDALP,IEPSI,ILRS,                      &
                    LA,IWRK1,IWRK2,1.0,LATS,NKNIV)
!
!_____SCALAIRES
!
      ELSE
         CALL GAUSS(NLATHE,ICOA,IW,ISIA,IRAD,                   &
                    IWOCS,IDUM1,IDUM2,IDUM3)
!
        CALL GGASPN(ICOEF1,ILRS,LM,KSYM,FLD1,LONE,NLATHE,                   &
                    ICOA,IW,KHEM,IALP,IEPSI,                    &
                    ILRS,LA,IWRK1,IWRK2,LATE,NKNIV)
!
         CALL GAUSS(NLATHS,ICOA,IW,ISIA,IRAD,                   &
                    IWOCS,IDUM1,IDUM2,IDUM3)
!
        CALL SPAGGN(FLD3,LONS,NLATHS,ICOA,KHEM,ICOEF1,                      &
                    ILRS,LM,KSYM,IALP,IEPSI,                          &
                    ILRS,LA,IWRK1,IWRK2,LATS,NKNIV)
      ENDIF
!
      RETURN
      END
