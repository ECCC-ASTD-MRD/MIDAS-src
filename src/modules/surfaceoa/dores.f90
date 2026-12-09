!**S/P  DORES - CALCULER LE RESIDU ET L'ERREUR D'OBSERVATION
!               POUR UN ITEM A UN CERTAIN NIVEAU
!
      subroutine dores(FLD1,FLD2,RAOBER,SATOBER,DLAT,DLON,IDTYP,                        &
                       ITM,LEV,NLEV,LVRES,NLBAND,L1,L2,NI,NJ,RSTRP,                     &
                       OBSOFF,CITRES,ITS,ISTAT)
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER IDTYP,ISTAT,ITM,LEV,NLEV,NLBAND,L1,L2,NI,NJ,ITS
      INTEGER LVRES(MAXLEV)
      REAL    DLAT,DLON,RSTRP,OBSOFF(MAXLEV,ITEMS)
      REAL    FLD1(NI,NJ), FLD2(NI,NJ)
      REAL    RAOBER((NLEV*(NLEV+1))/2,NLBAND,ITEMS4)
      REAL    SATOBER((NLEV*(NLEV+1))/2,NLBAND,ITEMS4)
      CHARACTER *4 CITRES(ITS)
!
!AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
!
!REVISION 001 - C CHARETTE AVR 87
!               LIMITE DE CHAMP D'ESSAI DE 'ES' A 0-30
!REVISION 002 - C.CHARETTE DEC 88
!               INTRODUCTION DU TABLEAU ERRTBL. MODIFICATIONS DES
!               ERREURS D'OBSERVATION POUR DONNESS DE SURFACE,
!               SATWIND ET AIREPS.
!
!REVISION 003 - C. THIBEAULT  AVR 91
!               NETTOYAGE DU CODE
!
!REVISION 004 - J. HALLE JANVIER 93
!               DONNEES HUMSAT.
!
!REVISION 005 - J. HALLE MARS 93
!               AUGMENTER OBSERR POUR LES (T-TD)=30.
!
!REVISION 006 - C.CHARETTE MAI 94
!               REDUIRE OBSERR GZ DES RAPPORTS EN SURFACE
!               (1.44 A 0.36)
!               0.36 = VALEUR DE OBSERR DE GZ(1000) RAOB
!
!REVISION 007 - B. BRASNETT JULY 2000
!               OBS ERRORS FOR ACARS/AMDARS SET TO RAOB ERRORS
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    E    - FLD1    - 1ER CHAMP D'ESSAI (NIVEAU LEV)
!    E    - FLD2    - 2 IEME CHAMP D'ESSAI (NIVEAU LEV+1)
!    E    - RAOBER  - ERREURS D'OBSERVATION POUR LES RAWINSONDES
!    E    - SATOBER - ERREURS D'OBSERVATION POUR LES SATELLITES
!    E    - DLAT,DLON  - LAT/LON DU POINT OU L'ON VEUT CALCULER
!                        LES RESIDUS
!    E    - IDTYP   - TYPE DE RAPPORT
!    E    - ITM     - ITEM (U,V,Z,T,TD)
!    E    - LEV     - NIVEAU
!    E    - NLEV    - NOMBRE DE NIVEAUX
!    E    - LVRES   - LISTE DES NIVEAUX DE RESIDUS
!    E    - NLBAND  - NOMBRE DE BANDES DE LATITUDE
!    E    - L1,L2   - PREMIER ET DERNIER NIVEAU OBSERVE
!    E    - NI,NJ   - DIMENSIONS DES CHAMPS D'ESSAI
!                         = .TRUE.   CHAMP D'ESSAI MANQUANT
!                         = .FALSE.  CHAMP D'ESSAI DISPONIBLE
!    S    - RSTRP   - VALEUR DU CHAMPS D'ESSAI
!    S      OBSOFF  - OBSERVATIONS EXTRAPOLEES (QOFFLEV = .T.)
!   E/S   - ISTAT   - INDICATEUR D'ERREUR
!
!MODULES
      REAL     INTHOR2
      EXTERNAL LATID,INTHOR2
!*
!---------------------------------------------------------------------
!
!
      include "maxres.cdk90"
      include "valxy2.cdk90"
      INTEGER I,IL,ILP1,IT,ITOER,J,LAT1,LAT2,MES30
      REAL    FACTOR,TRPOBS
      REAL    RESI,RESI2,RSTRP2,OBSAT,OBSAT2,OBSER,OBSER2
      REAL    OBSRA,OBSRA2,WT1
      REAL    FX1(MAXIDTP), FACOBJ(MAXIDTP)
      LOGICAL QOFFLEV
      DATA MES30  / 29/
      REAL ERRTBL(ITEMS,MAXIDTP)
      include "itmdecl.cdk90"
      include "bitdecl.cdk90"
!*
!
      DATA FX1 /MAXIDTP*1.0/
      DATA FACOBJ /MAXIDTP*4.0/
!
!_____TABLEAUX DU CARRES DES ERREURS D'OBSERVATION PAR IDTYP
!     UU,VV(NOEUDS**2)  GZ(DAM**2) TT,ES(DEG**2)
!
!     NOTE1 : -5000 INDIQUE UNE VALEUR A DETERMINER (PAS UTILISEE)
!             -6000 INDIQUE UNE VALEUR EGALE AU RAOB (VOIR CODE)
!             -7000 INDIQUE UNE VALEUR EGALE AU SATEM(VOIR CODE)
!
!     NOTE2 : LES OBSERR DE U,V,Z DES IDTYP (6,8,9) SONT
!             BASEES SUR DES VALEURS TIREES DE L'ARTICLE DE
!             DE SHAW DE ECMWF....
!             (UU,VV,GZ DE IDTYP(5,12,13) SONT EGALES
!              AUX DE IDTYP(6) (IE CE SONT TOUS DES DONNEES
!              DE SURFACE))
!
!     NOTE3 : LES OBSERR DE TT ET ES  POUR LES IDTYP DE SURFACE
!             (5,6,12,13) SONT EGALES A LA MOYENNE DES ERREURS
!             DES RAOBS AU NIVEAU 1000MB.
!
!     NOTE4 : LES OBSERR DE TT DES AIREPS CORRESPONDENT A
!             ENVIRON 4 * ERREURS DES RAOBS A 250MB
!
!                          UU      VV      GZ      TT       ES
      DATA (ERRTBL(I,1 ),I=1,ITEMS) /                                                   &
                          -6000., -6000., -6000., -6000., -6000.   /
      DATA (ERRTBL(I,2 ),I=1,ITEMS) /                                                   &
                          -6000., -6000., -6000., -6000., -6000.   /
      DATA (ERRTBL(I,3 ),I=1,ITEMS) /                                                   &
                          -6000., -6000., -6000., -6000., -6000.   /
      DATA (ERRTBL(I,4 ),I=1,ITEMS) /                                                   &
                          -6000., -6000., -6000., -6000., -6000.   /
      DATA (ERRTBL(I,5 ),I=1,ITEMS) /                                                   &
                            49.0,   49.0,   0.36,   2.25,   9.00   /
      DATA (ERRTBL(I,6 ),I=1,ITEMS) /                                                   &
                            49.0,   49.0,   0.36,   2.25,   9.00   /
      DATA (ERRTBL(I,7 ),I=1,ITEMS) /                                                   &
                          -7000., -7000., -7000., -7000., -7000.   /
!
!_____UU=ERR DU VENT NIVEAUX  INFERIEUR OU EGALE A 500MB
!     VV=ERR DU VENT NIVEAUX  SUPERIEUR  A 500MB
!     VV=ERR DU VENT NIV  INFERIEUR OU EGALE A 500MB
!
      DATA (ERRTBL(I,8 ),I=1,ITEMS) /                                                   &
                            56.0,  225.0, -5000.,   4.50, -5000.   /
      DATA (ERRTBL(I,9 ),I=1,ITEMS) /                                                   &
                            56.0,  100.0, -5000.,   6.25, -5000.   /
      DATA (ERRTBL(I,10),I=1,ITEMS) /                                                   &
                          -6000., -6000., -6000., -6000., -6000.   /
      DATA (ERRTBL(I,11),I=1,ITEMS) /                                                   &
                          -6000., -6000., -6000., -6000., -6000.   /
      DATA (ERRTBL(I,12),I=1,ITEMS) /                                                   &
                            49.0,   49.0,   0.36,   2.25,   9.00   /
      DATA (ERRTBL(I,13),I=1,ITEMS) /                                                   &
                            49.0,   49.0,   0.36,   2.25,   9.00   /
      DATA (ERRTBL(I,14),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000., -5000., -5000.   /
      DATA (ERRTBL(I,15),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000., -5000., -5000.   /
      DATA (ERRTBL(I,16),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000., -5000., -5000.   /
      DATA (ERRTBL(I,17),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000., -5000., -6000.   /
      DATA (ERRTBL(I,18),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000., -5000., -6000.   /
!
!_____ACARS/AMDARS - OBS ERRORS SAME AS RAOB
!
      DATA (ERRTBL(I,19),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000., -5000., -5000.   /
      DATA (ERRTBL(I,20),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000., -5000., -5000.   /
      DATA (ERRTBL(I,21),I=1,ITEMS) /                                                   &
                             20.,    20., -5000.,   4.50, -5000.   /
      DATA (ERRTBL(I,22),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000.,   4.50, -5000.   /
      DATA (ERRTBL(I,23),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000.,   4.50, -5000.   /
      DATA (ERRTBL(I,24),I=1,ITEMS) /                                                   &
                          -5000., -5000., -5000.,   4.50, -5000.   /
      DATA ((ERRTBL(I,J),I=1,ITEMS),J=25,MAXIDTP)    /115*-5000.   /
!-----------------------------------------------------------------------
!
!
      FX1(7) = 0.
      FX1(8) = 2.0
      FX1(9) = 2.0
      FACOBJ(8) = 2.0
      FACOBJ(9) = 2.0
      FACOBJ(19)= 1.0
      FX1(10) = 1.0
      FX1(11) = 1.0
      IL    = LEV + LEV*(LEV-1)/2
      ILP1  = (LEV+1) + (LEV+1)*LEV/2
      ITOER = ITM-1
      IF(ITM .EQ. 1 )ITOER=ITM
      CALL LATID(FACTOR,LAT1,LAT2,DLAT,NLBAND)
      IT = ITM
      QOFFLEV = .FALSE.
      IF(L1.EQ.0 .OR. L2 .EQ. 0)QOFFLEV = .TRUE.
!
!_____INTERPOLATE TRIAL FIELDS AND OBSERVATION ERRORS
!
      RSTRP = INTHOR2(FLD1,NI,NJ,DLAT,DLON,ISTAT)
      IF (ISTAT .EQ. 0) THEN
        RETURN
      ENDIF
      IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND.                                  &
         RSTRP.GT.30.) RSTRP = 30.
      IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND.                                  &
         RSTRP.LT.0.) RSTRP  = 0.
      RESI  =ADATA(LEV,IT) - RSTRP
      OBSRA = (1.0 - FACTOR) * RAOBER(IL,LAT1,ITOER)                                    &
               + FACTOR * RAOBER(IL,LAT2,ITOER)
      OBSAT = (1.0 - FACTOR) * SATOBER(IL,LAT1,ITOER)                                   &
               + FACTOR * SATOBER(IL,LAT2,ITOER)
!
!_____VERTICAL INTERPOLATION FOR OFF LEVEL REPORTS
!     NOTE- OBSERR(LEV,IT) CONTAINS OBS LEVEL OF REPORT IN MB
!
      IF (QOFFLEV .AND. LEV.LT.NLEV) THEN
        RSTRP2 = INTHOR2(FLD2,NI,NJ,DLAT,DLON,ISTAT)
        IF (ISTAT .EQ. 0) THEN
          RETURN
        ENDIF
        OBSRA2 = (1.0 - FACTOR) * RAOBER(ILP1,LAT1,ITOER)                               &
                  + FACTOR * RAOBER(ILP1,LAT2,ITOER)
        OBSAT2 = (1.0 - FACTOR) * SATOBER(ILP1,LAT1,ITOER)                              &
                 + FACTOR * SATOBER(ILP1,LAT2,ITOER)
        WT1 = ALOG(OBSERR(LEV,IT) / FLOAT(LVRES(LEV+1))) /                              &
              ALOG(FLOAT(LVRES(LEV)) / FLOAT(LVRES(LEV+1)))
      ELSE
        RSTRP2 = RSTRP
        OBSRA2 = OBSRA
        OBSAT2 = OBSAT
        WT1 = 1.0
      ENDIF
!
      IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND.                                  &
         RSTRP2.GT.30.) RSTRP2 = 30.
      IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND.                                  &
         RSTRP2.LT.0.) RSTRP2 = 0.
      RESI2 = ADATA(LEV,IT) - RSTRP2
!
!_____INFLATE OBSERVATION ERRORS ACCORDING TO TYPE OF REPORTS
!     AND TYPE OF DATA
!
      IF (IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(IT-2)),7),BOBBOG)                          &
               .NE. 0) THEN
        FACTOR = FACOBJ(IDTYP)
      ELSE
        FACTOR = 1.0
      ENDIF
!
      IF (IDTYP .EQ. 7) THEN
        OBSER = FACTOR * OBSAT
        OBSER2 = FACTOR * OBSAT2
      ELSE
        OBSER = FX1(IDTYP) * OBSRA * FACTOR
        OBSER2 = FX1(IDTYP) * OBSRA2 * FACTOR
      ENDIF
!
!_____OBSERVATIONS EXTRAPOLEES
!     TRPOBS -  CHAMPS D ESSAI INTERPOLE AU NIVEAU DE L OBSERVATION
!     L1 = 0 -  RAPPORT ASSIGNE AU NIVEAU L2
!     L2 = 0 -  RAPPORT ASSIGNE AU NIVEAU L1
!     OBS EXTRAPOLEE = OBS + (ESSAI(NIV ASSIGNE) - ESSAI(NIV OBSERVATION))
!
      IF(QOFFLEV) THEN
        TRPOBS = WT1*RSTRP + (1.-WT1)*RSTRP2
        IF(L1 .EQ. 0) THEN
          OBSOFF(LEV,IT) = ADATA(LEV,IT) + (RSTRP2 - TRPOBS)
        ELSE
          OBSOFF(LEV,IT) = ADATA(LEV,IT) + (RSTRP - TRPOBS)
        ENDIF
      ENDIF
!
      ADATA(LEV,IT) = WT1 * RESI + (1.-WT1) * RESI2
      OBSERR(LEV,IT) = OBSER
!
      IF(IDTYP.EQ.5 .OR. IDTYP.EQ.6 .OR. IDTYP.EQ.12  .OR.                              &
        IDTYP.EQ.13 .OR. IDTYP.EQ.21.OR. IDTYP.EQ.22  .OR.                              &
        IDTYP.EQ.23 .OR. IDTYP.EQ.24                    ) THEN
!
        OBSERR(LEV,IT) = ERRTBL(IT,IDTYP)
!
      ELSEIF((IDTYP.EQ.8 .OR. IDTYP.EQ.9)                                               &
             .AND. LVRES(LEV).LT.500 .AND. IT.LE.ITEMV) THEN
!
        OBSERR(LEV,IT) = ERRTBL(ITEMV,IDTYP)
!
      ELSEIF((IDTYP.EQ.8 .OR. IDTYP.EQ.9)                                               &
             .AND. LVRES(LEV).GE.500 .AND. IT.LE.ITEMV) THEN
!
        OBSERR(LEV,IT) = ERRTBL(ITEMU,IDTYP)
!
      ELSEIF((IDTYP.EQ.8 .OR. IDTYP.EQ.9)                                               &
             .AND. IT.EQ.ITEMT) THEN
!
        OBSERR(LEV,IT) = ERRTBL(ITEMT,IDTYP)
!
      ENDIF
!
!_____OBSERVATION (T-TD)=30. AUGMENTER SON ERREUR D'OBSERVATION.
!
      IF ( IT .EQ. ITEMH .AND. BTEST(BFLAGS(2,LEV),MES30)) THEN
         OBSERR(LEV,IT) = OBSERR(LEV,IT) * 4.0
      ENDIF
!
!_____FOR SST ANALYSIS, SET OBSERVATIONAL ERROR
!
      IF (CITRES(ITEMT) .EQ. 'TM' .OR. CITRES(ITEMT) .EQ. 'BIAS') THEN
        IF (IDTYP .EQ. 6) OBSERR(LEV,IT) = 0.64
        IF (IDTYP .EQ. 7) OBSERR(LEV,IT) = 6.0
        IF (IDTYP .EQ. 8) OBSERR(LEV,IT) = 0.8
        IF (IDTYP .EQ. 10) OBSERR(LEV,IT) = 1.0
        IF (IDTYP .EQ. 11) OBSERR(LEV,IT) = 1.0
!       TYPE 12 - BUOY
        IF (IDTYP .EQ. 12) THEN
          OBSERR(LEV,IT) = 0.49
        ENDIF
!       TYPE 13 - DRIFTER
        IF (IDTYP .EQ. 13) OBSERR(LEV,IT) = 0.36
!       TYPE 15 - WSAT
!        IF (IDTYP .EQ. 15) OBSERR(LEV,IT) = 0.9
        IF (IDTYP .EQ. 15) OBSERR(LEV,IT) = 0.8
!       TYPE 17 - AMSR
        IF (IDTYP .EQ. 17) OBSERR(LEV,IT) = 0.8
!       TYPE 18 - BATHY
        IF (IDTYP .EQ. 18) OBSERR(LEV,IT) = 0.09
!       TYPE 20 - TRMM
!        IF (IDTYP .EQ. 20) OBSERR(LEV,IT) = 1.44
        IF (IDTYP .EQ. 20) OBSERR(LEV,IT) = 1.21
!       TYPE 21 - ATSR - DAY
        IF (IDTYP .EQ. 21) OBSERR(LEV,IT) = 0.8
!       TYPE 22 - ATSR - NIGHT
        IF (IDTYP .EQ. 22) OBSERR(LEV,IT) = 0.16
!       TYPE 23 - MCSST - DAY
        IF (IDTYP .EQ. 23) OBSERR(LEV,IT) = 0.8
!       TYPE 24 - MCSST - NIGHT
        IF (IDTYP .EQ. 24) OBSERR(LEV,IT) = 0.49
!       TYPE 26 - MODIS 4u NIGHT
        IF (IDTYP .EQ. 26) OBSERR(LEV,IT) = 0.49
!        IF (IDTYP .EQ. 26) OBSERR(LEV,IT) = 0.64
      ENDIF
      IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
!       TYPE 13 - DRIFTER
        IF (IDTYP .EQ. 13) OBSERR(LEV,IT) = 0.36
!       TYPE 25 - TESAC
        IF (IDTYP .EQ. 25) OBSERR(LEV,IT) = 0.36
      ENDIF
!
!_____FOR PRECIPITATION ANALYSIS, SET OBSERVATIONAL ERROR
!
      IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'PR') THEN
!
!_______DRAW IN DATA MORE CLOSELY
!       MODIFY OBS ERROR FROM MEASURED VALUE OF 0.035
        OBSERR(LEV,IT) = 0.02
      ENDIF
!
!_____FOR DEWPOINT TEMPERATURE ANALYSIS, SET OBSERVATIONAL ERROR
!
      IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'TD') THEN
        OBSERR(LEV,IT) = 4.0
      ENDIF
!
      RETURN
      END
