      SUBROUTINE GGFILN(FLD1,FLD2,FACT,IEX,ILG,ILATH,NLAT,KHEM,KSYM,IT,                 &
                        NKNIV,QFILT,NONDES,NTRUNC)
      IMPLICIT NONE
!
!
      include "maxparm.cdk90"
!
      INTEGER ITEMU,ITEMV,ITEMZ,ITEMT,ITEMH
      PARAMETER (ITEMU=1, ITEMV=2, ITEMZ=3, ITEMT=4, ITEMH=5)
!
      INTEGER ILG,IT,KHEM,KSYM,ILATH,NLAT,NKNIV
      INTEGER IEX(NKNIV)
      REAL    FACT(NKNIV)
      REAL    FLD1(ILG*NLAT,NKNIV), FLD2(ILG*NLAT,NKNIV)
      LOGICAL QFILT
      EXTERNAL HPCHECK,HPALLOC,HPDEALLC
!
!AUTEUR   - C. THIBEAULT  C. CHARETTE  JAN 86
!
!REVISION 001 - P. SARRAZIN  M. VALIN   JUIN 86
!               CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
!               NIVEAUX ET ITEMS.
!
!REVISION 002 - C CHARETTE  FEV 88
!               OPTION DE FILTRER (QFILT= .T. ) OU DE FAIRE
!               LA PROJECTION SPECTRALE SEULEMENT (QFILT= .F. )
!
!REVISION 003 - C. THIBEAULT  MAI 91
!               DOCUMENTATION
!
!LANGAGE  - FORTRAN
!
!OBJET    - TRANSFORME LES CHAMPS A FILTRER DANS LE DOMAINE SPECTRAL.
!           APPLIQUE LE FILTRE SPECTRAL ET RETRANSFORME LE CHAMP SUR
!           LA GRILLE ORIGINALE.
!
!ARGUMENTS
!   E/S   - FLD1,FLD2 - CHAMPS D'ESSAI
!    E    - FACT   - FACTEUR POUR FILTRE
!    E    - IEX    - EXPOSANT
!    E    - ILG    - NOMBRE DE POINTS SUR CERCLE DE LATITUDE
!    E    - ILATH  - NOMBRE DE LATITUDES DANS UNE HEMISPHERE
!    E    - NLAT   - NOMBRE DE LATITUDES LU DU FICHIER
!    E    - KHEM   - HEMISPHERE, 1=N, 2=S, 0=G
!    E    - KSYM   - SYMETRIE, +1=SYMETRIQUE, -1=ANTISYMETRIQUE
!    E    - IT     - ITEM
!    E    - NKNIV  - NOMBRE DE NIVEAUX
!    E    - QFILT  - INDICATEUR POUR FILTRE
!
!MODULES  -
            EXTERNAL GGASPN,GWAQDN,QDAGWN,SMTH2,SPAGGN
!
!NOTES    - DANS LE CAS DE U, V LA TRANSFORMATION SE FAIT D'ABORD
!           A Q, D. CE SONT Q ET D QUI SONT FILTRES SPECTRALEMENT.
!*
!----------------------------------------------------------------------
!
      REAL, allocatable :: COA(:),W(:),SIA(:),RAD(:),WOCS(:)
      REAL, allocatable ::  DUM1(:),DUM2(:),DUM3(:)
      INTEGER, allocatable ::  LRS(:),LRA(:)
      REAL, allocatable ::  EPSI(:),COEF1(:),COEF2(:),ALP(:),DALP(:),WRK1(:),WRK2(:)
      REAL, allocatable ::  WRKA(:),WRKB(:),WRKC(:)
!
      INTEGER IR,LM,LA,LENALP
      INTEGER NLATG,NTRUNC,NONDES
      INTEGER KSYM1,KSYM2
      INTEGER K
      INTEGER IERR
      REAL    FACMID,RADIUS
      REAL WCONV
      DATA RADIUS /6.37122E6/  ! RAYON DE LA TERRE EN METRES
      DATA WCONV  /0.514791 /  ! FACTEUR DE CONVERSION M/S A NOEUDS
!
!
!
!
      allocate(COA(ILATH))
      allocate(W(ILATH))
      allocate(SIA(ILATH))
      allocate(RAD(ILATH))
      allocate(WOCS(ILATH))
      allocate(DUM1(ILATH))
      allocate(DUM2(ILATH))
      allocate(DUM3(ILATH))
!
      CALL GAUSS(ILATH,COA,W,SIA,RAD,WOCS,DUM1,DUM2,DUM3)
!
      NLATG = ILATH*2
!
      IF (NTRUNC.EQ.2 .AND. NONDES.EQ.-1) THEN
        IR = MIN0((NLATG*2-1)/2,(ILG-1)/2)
      ELSE
        IR = NONDES
      ENDIF
        LM = IR + 1
      allocate(LRS(LM))
      allocate(LRA(LM))
      CALL DIMCAL(LRS,LRA,LM,LA,IR,KHEM,NTRUNC)
      WRITE (6,625) IR,NTRUNC,LA
      LENALP = LA*2
!
      allocate(EPSI(LENALP))
      CALL EPSIL2(EPSI,LRS,LM,KHEM)
      allocate(COEF1(2*LA*NKNIV))
      allocate(COEF2(2*LA*NKNIV))
      allocate(ALP(LENALP))
      allocate(DALP(LENALP))
      allocate(WRK1(ILG+2))
      allocate(WRK2(2*LA))
      allocate(WRKA(ILG+2))
      allocate(WRKB(ILG+2))
      allocate(WRKC(ILG+2))
!      CALL HPCHECK(IERR)
  625 FORMAT (' FILTER CUTOFF AT IR',I4,' NTRUNC',I4,' LA',I9)
!
      IF (IT .EQ. ITEMU) THEN
!
!_______FILTER WIND COMPONENTS
!
!       WRITE(6,*) ' GGFILN-FACT-IEX-F1 ',FACT,IEX,
!     1              (FLD1(I,1),I=1,ILG)
!       WRITE(6,*) ' GGFILN-FACT-IEX-F2 ',FACT,IEX,
!     1              (FLD2(I,1),I=1,ILG)
!     1              WOCS)
        CALL GWAQDN(COEF1,COEF2,LRA,LRS,                                                &
                    LM,FLD1,FLD2,ILG,ILATH,                                             &
                    COA,SIA,WOCS,KHEM,                                                  &
                    ALP,DALP,EPSI,LRS,                                                  &
                    LA,WRK1,WRK2,WRKA,WRKB,WRKC,                                        &
                    1.0,NLAT,NKNIV)
!
        IF(QFILT) THEN
!
          IF(KHEM.EQ.1 .OR. KHEM.EQ.2 ) THEN
            KSYM1 = -1
            KSYM2 =  1
          ELSEIF(KHEM.EQ.0)             THEN
            KSYM1 = 0
            KSYM2 = 0
          ENDIF
!
          DO K=1,NKNIV
            CALL SMTH2(COEF1(1+(K-1)*LA*2),LRS,LRA,                                     &
                       LM,KHEM,KSYM1,IEX(K),FACT(K),FACMID)
            WRITE(6,*)' GGFILN-K-NKNIV-IT-IEX-FACT-FACMID ',K,NKNIV,IT,                 &
                        IEX(K),FACT(K),FACMID
            CALL SMTH2(COEF2(1+(K-1)*LA*2),LRS,LRA,                                     &
                       LM,KHEM,KSYM2,IEX(K),FACT(K),FACMID)
          end DO
!
        ENDIF
!
        CALL QDAGWN(FLD1,FLD2,ILG,ILATH,COEF1,COEF2,                                    &
                    LRA,LRS,LM,COA,SIA,KHEM,                                            &
                    ALP,DALP,EPSI,LRS,                                                  &
                    LA,WRK1,WRK2,WRKA,WRKB,WRKC,                                        &
                    1.0,NLAT,NKNIV)
!        WRITE(6,*) ' GGFILN-FACT-IEX-F1 ',FACT,IEX,
!     1               (FLD1(I,1),I=1,ILG)
!        WRITE(6,*) ' GGFILN-FACT-IEX-F2 ',FACT,IEX,
!     1               (FLD2(I,1),I=1,ILG)
!
!        WRITE(6,*) ' GGFILN-FACT-IEX-F1 ',FACT,IEX,
!     1               (FLD1(I,1),I=1,ILG)
!        WRITE(6,*) ' GGFILN-FACT-IEX-F2 ',FACT,IEX,
!     1               (FLD2(I,1),I=1,ILG)
!
!
      ELSE
        CALL GGASPN(COEF1,LRS,LM,KSYM,FLD1,ILG,ILATH,                                   &
                    COA,W,KHEM,ALP,EPSI,                                                &
                    LRS,LA,WRK1,WRK2,WRKA,NLAT,NKNIV)
!
        IF(QFILT)  THEN
!
          DO K=1,NKNIV
            CALL SMTH2(COEF1(1+(K-1)*LA*2),LRS,LRA,LM,                                  &
                       KHEM,KSYM,IEX(K),FACT(K),FACMID)
            WRITE(6,*)' GGFILN-K-NKNIV-IT-IEX-FACT-FACMID ',K,NKNIV,IT,                 &
                        IEX(K),FACT(K),FACMID
          end DO
!
        ENDIF
!
        CALL SPAGGN(FLD1,ILG,ILATH,COA,KHEM,COEF1,                                      &
                    LRS,LM,KSYM,ALP,EPSI,                                               &
                    LRS,LA,WRK1,WRK2,WRKA,NLAT,NKNIV)
      ENDIF
!
      deallocate(COA)
      deallocate(W)
      deallocate(SIA)
      deallocate(RAD)
      deallocate(WOCS)
      deallocate(DUM1)
      deallocate(DUM2)
      deallocate(DUM3)
      deallocate(LRS)
      deallocate(LRA)
      deallocate(EPSI)
      deallocate(COEF1)
      deallocate(COEF2)
      deallocate(ALP)
      deallocate(DALP)
      deallocate(WRK1)
      deallocate(WRK2)
      deallocate(WRKA)
      deallocate(WRKB)
      deallocate(WRKC)
!       CALL HPCHECK(IERR)
!
      RETURN
      END
