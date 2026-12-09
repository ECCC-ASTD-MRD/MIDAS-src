!
!**S/P DOGGGG - LECTURE DES CHAMPS. PROJECTION SPECTRALE ET
!               REECRITURE DES CHAMPS SUR LA GRILLE DE SORTIE
!
      SUBROUTINE DOGGGG(FLD1,FLD2,FLD3,FLD4,LONE,NLATHE,LATE,                           &
                        LONS,NLATHS,LATS,CITMPRE,NITEMS,                                &
                        NKNIV,NPACK,IUNI,IUNO)
      include "impnone.cdk90"
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      INTEGER IUNI,IUNO
      INTEGER LATE,LATS,LONE,LONS,NITEMS,NLATHE,NLATHS
      INTEGER NKNIV,NLANL,NPACK
      REAL    FLD1(LONE*LATE,NKNIV),FLD2(LONE*LATE,NKNIV)
      REAL    FLD3(LONS*LATS,NKNIV),FLD4(LONS*LATS,NKNIV)
      CHARACTER *4 CITMPRE(NITEMS)
!
!AUTEUR   - C. THIBEAULT  C. CHARETTE  - JAN 91
!
!REVISION 001 - C. THIBEAULT  AOU 91
!               CONVERSION AUX  FICHIERS STANDARDS 89
!
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    E    - FLD1,FLD2 - CHAMPS D'ENTREE
!    S    - FLD3,FLD4 - CHAMPS DE SORTIE
!    E    - LONE    - NOMBRE DE POINTS SUR CERCLE DE LATITUDE (ENTREE)
!    E    - NLATHE  - NOMBRE DE LATITUDES DANS UNE HEMISPHERE (ENTREE)
!    E    - LATE    - NOMBRE DE LATITUDES LU DU FICHIER       (ENTREE)
!    E    - LONS    - NOMBRE DE POINTS SUR CERCLE DE LATITUDE (SORTIE)
!    E    - NLATHS  - NOMBRE DE LATITUDES DANS UNE HEMISPHERE (SORTIE)
!    E    - LATS    - NOMBRE DE LATITUDES LU DU FICHIER       (SORTIE)
!    E    - NLANL   - NOMBRE DE NIVEAUX D'ANALYSE
!    E    - CITMPRE - NOM DES ITEMS QUI PEUVENT ETRE TRAITES
!    E    - NITEMS  - NOMBRE D'ITEMS
!    E    - NKNIV   - NOMBRE DE NIVEAUX
!    E    - NPACK   - FACTEUR DE COMPACTION
!    E    - IUNI    - NUMERO D'UNITE POUR FICHIER D'ENTREE
!    E    - IUNO    - NUMERO D'UNITE POUR FICHIER DE SORTIE
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTINL,FSTLIR,FSTPRM
            EXTERNAL GGGGN,FSTECR,FSTINF,FSTINL,FSTLIR,FSTPRM
!*
!----------------------------------------------------------------
!
      INTEGER DATE,DEET
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      INTEGER IER,IG1,IG2,IG3,IG4,IP1,IP2,IP3
      INTEGER IREC,IRR,IT,KSYM
      INTEGER K,K0,K2,KHEM
      INTEGER N,NI,NJ,NK,NPAS
      INTEGER LVANL(MAXLEV)
      CHARACTER *12 CETIK
      CHARACTER *1 CGRTYP,CTYPV
      CHARACTER *4 CNOMV
!
!
!
      KSYM = 1
!
      DO 100 IT=1, NITEMS
        IF (CITMPRE(IT) .EQ. 'VV') GO TO 100
        IREC =  FSTINF(IUNI,NI,NJ,NK,-1,' ',-1,-1,-1,                                   &
                       ' ',CITMPRE(IT))
!
!_______TROUVE LA LISTE DE NIVEAUX POUR UN ITEM
!
        IER = FSTINL(IUNI,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CITMPRE(IT),                     &
                     LVANL,NLANL,MAXLEV)
        DO 10 N=1,NLANL
           IER = FSTPRM(LVANL(N),DATE,DEET,NPAS,NI,NJ,NK,NBITS,DTYP,IP1,                &
                        IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,IG3,                   &
                        IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          LVANL(N) = IP1
   10   CONTINUE
!
        DO 50 K0=1,NLANL,NKNIV
!
!_________LECTURE DES CHAMPS
!
          DO 30 K=K0,MIN(NLANL,K0+NKNIV-1)
            K2 = K-K0+1
            IRR = FSTLIR(FLD1(1,K2),IUNI,NI,NJ,NK,-1,CETIK,LVANL(K),                    &
                         IP2,-1,CTYPV,CITMPRE(IT))
!
            IF (CITMPRE(IT) .EQ. 'UU') THEN
              IRR = FSTLIR (FLD2(1,K2),IUNI,NI,NJ,NK,-1,CETIK,                          &
                            LVANL(K),IP2,-1,CTYPV,'VV')
            ENDIF
   30     CONTINUE
!
          KHEM = IG1
          IF(KHEM .EQ. 0 ) KSYM = 0
!      write(6,777)lone,late,lons,lats,khem,ksym,it
! 777  format(' ok to here, dogggg. lone=',i6,', late=',i6,', lons=',i6,
!     1       ', lats=',i6,', khem=',i6,', ksym=',i6,', it=',i2)
!      call flush(6)
          CALL GGGGN(FLD1(1,1),FLD2(1,1),FLD3(1,1),FLD4(1,1),LONE,                      &
                     NLATHE,LATE,LONS,NLATHS,LATS,KHEM,KSYM,IT,                         &
                     MIN(NKNIV,NLANL+1-K0),citmpre)
!
!_________ECRITURE DES CHAMPS
!
          DO 40 K=K0,MIN(NLANL,K0+NKNIV-1)
            K2 = K-K0+1
            IER = FSTECR(FLD3(1,K2),FLD3(1,K2),NPACK,IUNO,DATE,                         &
                         DEET,NPAS,LONS,LATS,1,LVANL(K),IP2,IP3,                        &
                         CTYPV,CITMPRE(IT),CETIK,CGRTYP,                                &
                         IG1,IG2,IG3,IG4,1,.TRUE.)
!
            IF (CITMPRE(IT) .EQ. 'UU') THEN
                IER=FSTECR(FLD4(1,K2),FLD4(1,K2),NPACK,IUNO,DATE,                       &
                           DEET,NPAS,LONS,LATS,1,LVANL(K),IP2,IP3,                      &
                           CTYPV,CITMPRE(IT+1),CETIK,CGRTYP,                            &
                           IG1,IG2,IG3,IG4,1,.TRUE.)
            ENDIF
   40     CONTINUE
   50   CONTINUE
  100 CONTINUE
!
      RETURN
      END
