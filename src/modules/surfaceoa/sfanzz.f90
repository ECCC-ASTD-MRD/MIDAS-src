!
!**S/P SFANZZ - ANALYSES SUR GRILLE REGIONALE.
!
      SUBROUTINE SFANZZ(FLD1,FLD2,NI,NJ,ITRLI,IRESO,IANLO,CETKANL,                      &
                        NLANL,CITANL,LVANL,IP3SFC,ISTAT)
!
      include "impnone.cdk90"
      INTEGER NLANL,IP3SFC
      INTEGER LVANL(NLANL)
      INTEGER IRESO,ITRLI,IANLO
      INTEGER NI,NJ,ISTAT
      REAL    FLD1(NI,NJ),FLD2(NI,NJ)
      include "maxparm.cdk90"
      include "itmdecl.cdk90"
      CHARACTER *4 CITANL(ITEMS)
      CHARACTER *12 CETKANL
!
!AUTHOR       - B. BRASNETT SEPT 93
!
!REVISION 001 - B. BRASNETT NOV 93
!               OUTPUT FIELDS PACKED INTO 16 BITS AND IP3=0 FOR SFC
!
!PURPOSE  - READ TRIAL FIELDS FOR SURFACE ANALYSES ON REGIONAL
!           GRID AND ADD RESIDUALS
!
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    S    - FLD1   - TABLEAU POUR LA GRILLE "TRIAL"
!    S    - FLD2   - TABLEAU POUR LA GRILLE "RESIDUS"
!    E    - NLANL  - NOMBRE DE NIVEAUX D'ANALYSES
!    E    - ITEMS  - LE NOMBRE DE VARIABLES ANALYSEES
!    E    - CITANL - NOM DES VARIABLES ANALYSEES
!    E    - ITRLI  - NUMERO DE L'UNITE LOGIQUE FORTRAN CONTENANT
!                    LE CHAMPS D'ESSAI
!    E    - IRESO  - NUMERO DE L'UNITE LOGIQUE FORTRAN CONTENANT
!                    LES RESIDUS
!    E    - IANLO  - NUMERO DE L'UNITE LOGIQUE FORTRAN CONTENANT
!                    L'ANALYSE
!    E    - CETKANL- ETIQUETTE DES CHAMPS ANALYSES
!    E    - NI,NJ  - DIMENSIONS DE LA GRILLE SUR LA QUELLE SE
!                    TROUVENT LES CHAMPS
!    E    - IP3SFC - IP3 KEY TO BE USED WHEN WRITING A SURFACE ANAL
!    E/S  - ISTAT  - INDICATEUR D'ERREUR
!MODULES  -
            INTEGER  FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL FSTECR,FSTINF,FSTLIR,FSTPRM
            EXTERNAL SENDMSG
!
!----------------------------------------------------------------
!
      INTEGER IP1,IP2,IP3
      INTEGER NPACK,IERR
      INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
      INTEGER IGX1,IGX2,IGX3,IGX4,ITIME
      INTEGER I,J,IER,IREC2,IREC1,IT,IVALID
      INTEGER NIR,NJR,NKR,NPAS,K,NIT,NJT,NKT
      CHARACTER *12 CETIKET
      CHARACTER *4 CNOMX
      CHARACTER *1 CGRTYP,CTYPVAR
      DATA  NPACK /-16/
!
      DO K=1,NLANL
        DO IT=1,ITEMS
!
          IF (CITANL(IT) .NE. 'YY') THEN
            IREC1 = FSTINF(ITRLI,NIT,NJT,NKT,-1,' ',LVANL(K),-1,-1,                     &
                     ' ',CITANL(IT))
!
            IREC2 = FSTINF(IRESO,NIR,NJR,NKR,-1,' ',-1,-1,-1,                           &
                     ' ',CITANL(IT))
!
            IF (IREC2 .LT. 0  .OR.  IREC1 .LT. 0) THEN
               ISTAT=0
               CALL SENDMSG('OA','SFANZZ-CHAMP DESIRE NON DISPONIBLE',1,                &
                            'NON')
               ISTAT=0
               RETURN
            ENDIF
!
            IF (NIT .NE. NIR .OR. NJT .NE. NJR) THEN
              ISTAT = 0
              WRITE(6,600)NIT,NIR,NJT,NJR
600           FORMAT(' ANALYSIS GRID NOT THE SAME AS TRIAL FIELD GRID.',                &
                     ' NITRIAL=',I3,', NIANAL=',I3,', NJTRIAL=',I3,                     &
                     ', NJANAL=',I3)
              RETURN
            ENDIF
!
!___________READ TRIAL FIELDS
!
            IER = FSTPRM(IREC1,ITIME,IVALID,NPAS,NIT,NJT,NKT,NBITS,DTYP,                &
                       IP1,IP2,IP3,CTYPVAR,CNOMX,CETIKET,CGRTYP,IGX1,                   &
                       IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
!
            IERR = FSTLIR(FLD1(1,1),ITRLI,NIT,NJT,NKT,-1,' ',IP1,-1,-1,                 &
                          ' ',CITANL(IT))
!
!___________READ RESIDUALS
!
            IER = FSTPRM(IREC2,ITIME,IVALID,NPAS,NIR,NJR,NKR,NBITS,                     &
                         DTYP,IP1,IP2,IP3,CTYPVAR,CNOMX,CETIKET,CGRTYP,                 &
                         IGX1,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,                     &
                         EXT2,EXT3)
!
            IERR = FSTLIR(FLD2(1,1),IRESO,NIR,NJR,NKR,-1,' ',                           &
                       IP1,-1,-1,' ',CITANL(IT))
!
!_________ADDITION DES RESIDUS AUX CHAMPS D'ESSAIS
!
            DO I=1,NI
              DO J=1,NJ
                FLD1(I,J) = FLD1(I,J) + FLD2(I,J)
              end DO
            end DO
!
!_________ENSURE THAT THERE ARE NO NEGATIVE DEWPOINT DEPRESSIONS
!         OR SNOW DEPTHS
!
            IF (CITANL(IT) .EQ. 'ES') THEN
              DO I=1,NI
                DO J=1,NJ
                  FLD1(I,J) = AMAX1(FLD1(I,J),0.0)
                end DO
              end DO
            ENDIF
            IF (CITANL(IT) .EQ. 'SD') THEN
              DO I=1,NI
                DO J=1,NJ
                  FLD1(I,J) = AMAX1(FLD1(I,J),0.0)
                end DO
              end DO
              NPACK = -32
            ENDIF
!
!___________ENSURE THAT THERE ARE NO SUPERSATURATED RELATIVE HUMIDITIES
!
            IF (CITANL(IT) .EQ. 'HR') THEN
              DO I=1,NI
                DO J=1,NJ
                  FLD1(I,J) = AMIN1(FLD1(I,J),1.0)
                end DO
              end DO
            ENDIF
!
!_________ECRITURE DES ANALYSES
!
!            IF (CITANL(IT) .NE. 'TS') THEN
              IER = FSTECR(FLD1(1,1),FLD2(1,1),NPACK,IANLO,ITIME,0,0,                   &
                           NIR,NJR,1,0,0,0,'A',CITANL(IT),CETKANL,                      &
                           CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
!            ELSE
!              IER = FSTECR(FLD1(1,1),FLD2(1,1),NPACK,IANLO,ITIME,0,0,                   &
!                           NIR,NJR,1,0,0,IP3SFC,'A',CITANL(IT),CETKANL,                 &
!                           CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
!            ENDIF
          ENDIF
!
        end DO
      end DO
!
      RETURN
      END
