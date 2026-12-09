      subroutine rrlalo(IUOUT,FLD,NI,NJ,ISTAT,FSTWRK)
!
      IMPLICIT NONE
      INTEGER IUOUT,NI,NJ,ISTAT
      REAL    FLD(NI,NJ,2)
      REAL FSTWRK(*)
!
!AUTEUR   - C. THIBEAULT  JUI 86
!
!REVISION 001 - C. CHOUINARD  SEP 87
!
!REVISION 002 - C. THIBEAULT  AVR 91
!               CONVERSION AUX FICHIERS STANDARDS 89
!
!REVISION 003 - C. THIBEAULT  NOV 91
!               AJOUTER LE PARAMETRE DE COMPRESSION DANS LES FSTECR
!
!LANGAGE  - FORTRAN
!
!OBJET    - DEFINIT DEUX CHAMPS DE LAT ET LON QUI CORRESPONDENT A LA
!           LOCATION GEOGRAPHIQUE DE POINTS DE :
!             1. "TRAVAIL"   - GRILLE DE TRAVAIL
!             2. "TARGET"    - GRILLE DE SORTIE POUR L'ANALYSE FINALE
!
!LIBRAIRIES
!         - SOURCE  PLOAXP3/UN=ARMN017 (MFA)
!         - OBJECT  OALBXP3,ID=ARMN017. (CRAY)
!ARGUMENTS
!
!   E     - IUOUT  - NO. DU FICHIER DE SORTIE
!   E     - NJ     - NOMBRE DE POINTS EN Y
!   E     - NI     - NOMBRE DE POINTS EN X
!   E     - FLD    - VECTEUR DE TRAVAIL POUR LAT, LON
!   S     - ISTAT  - SWITCH LOGIQUE, ISTAT=1(OK)
!                                    ISTAT=0(PROBLEME)
!
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
!*
!--------------------------------------------------------------------
!
      INTEGER DTYP,DLTF,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      INTEGER IER,IREC,NX,NY,NK,DATE,DEET,NPAS
      INTEGER IP1,IP2,IP3
      INTEGER IG1,IG2,IG3,IG4
      LOGICAL CASYZ
      CHARACTER *12 CETIKV
      CHARACTER *1 CGTYP,CTYPV
      CHARACTER *4 CNOMV
!
        CASYZ= FSTINF(IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','^^').GE.0                     &
        .OR.   FSTINF(IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','>>').GE.0
!
      IF(CASYZ) THEN
      IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,                                              &
                    ' ',-1,-1,-1,' ','^^')
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                            &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                               &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK,                    &
                    IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL',                                  &
                    CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,                                              &
                    ' ',-1,-1,-1,' ','>>')
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                            &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                               &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK,                    &
                    IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL',CGTYP,                            &
                    IG1,IG2,IG3,IG4,1,.TRUE.)
      ELSE
        WRITE(6,*)' RRLALO-LES RECORDS >> ET ^^ MANQUENT- CAS UNIFORME'
      ENDIF
!
      IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,                                              &
                    ' ',-1,-1,-1,' ','LA')
      IF (IREC.GE.0) THEN
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                            &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                               &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK,                    &
                    IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',                                    &
                    CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK,                    &
                    IP1,IP2,IP3,'C',CNOMV,'TARGET',                                     &
                    CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
!
      ELSE
        WRITE(6,*)' RRLALO-LES RECORDS LA ET LO SONT MANQUANTS'
        ISTAT = 0
      ENDIF
      IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,                                              &
                    ' ',-1,-1,-1,' ','LO')
      IF (IREC.GE.0) THEN
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,                            &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,                               &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK,                    &
                    IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',CGTYP,                              &
                    IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK,                    &
                    IP1,IP2,IP3,'C',CNOMV,'TARGET',CGTYP,                               &
                    IG1,IG2,IG3,IG4,1,.TRUE.)
      ELSE
        WRITE(6,*)' RRLALO-LES RECORDS LA ET LO SONT MANQUANTS'
        ISTAT = 0
      ENDIF
!
!
      RETURN
      END
