!
!**S/P DOHOR - ANALYSE HORIZONTALE DES RESIDUS SUR LA GRILLE DE TRAVAIL
!
      SUBROUTINE DOHOR(BCORD,BMAJ,BMIN,BRES,NLRES,LVRES,LVANL,NLANL,                    &
                       CITANL,LIMLVHU,NREP,NLBAND,B,ZTTD,TABL,IHEM,                     &
                       COVS,VCOVS,RDATA,BFLGS,RANVAR,SCALE,MINPOS,                      &
                       NMIN,N1MIN,N2MIN,IDX,DGRW,EMOD,SCHRAD,TOPO,                      &
                       CGRTMIN)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER IDX,IHEM,LIMLVHU,NLANL,NLRES,NMIN,NREP,NLBAND
      INTEGER N1MIN,N2MIN
      INTEGER BCORD(3,5,NREP), LVANL(NLANL)
      INTEGER BFLGS(2,MAXNEIG*NLRES)
      INTEGER BMAJ(NMAJ,NMAJ,3,3), BMIN(3,3,*)
      INTEGER BRES(12,*)
      INTEGER LVRES(NLRES)
      INTEGER MINPOS(*)
      REAL    DGRW,SCHRAD
      REAL    B(NLRES,NLBAND,ITEMS),EMOD(N1MIN*N2MIN,2)
      REAL    TOPO(N1MIN*N2MIN)
      REAL    COVS(MAXNEIG*NLRES*3), VCOVS(NLRES,NLRES,8)
      REAL    RDATA(MAXNEIG*NLRES*ITEMS), RANVAR(MAXNEIG*NLRES*ITEMS)
      REAL    SCALE(MAXNEIG*NLRES*ITEMS)
      REAL    TABL(NLRES*(NLRES+1)/2,NLBAND,4)
      REAL    ZTTD(NLRES,NLRES,NLBAND,2)
      CHARACTER *4 CITANL(ITEMS)
      CHARACTER *1 CGRTMIN
      include "dxdyrsq.cdk90"
      include "locks.cdk90"
      include "oabuff.cdk90"
!
!AUTEUR   - M. VALIN  DEC 84
!
!REVISION 001 - B. BRASNETT,C.CHARETTE OCT.86
!               FONCTION VARIABLE POUR LE PNM
!
!REVISION 002 - B.BRASNETT, C.CHARETTE, H.MITCHELL OCT. 87. NOUVEAU
!               STNSCH. CAN DISPLAY OBSERVATION COUNT FOR A GIVEN IDTYP
!
!REVISION 003 - C.CHARTTE, H.MITCHELL OCT. 87
!               DEUX APPELS A NSTNSCH - EXCLURE UN IDTYP (IDTYPX)
!
!REVISION 004 - C CHARETTE  FEV 88
!               CHANGER APPEL A 'STNGTHR' ET A 'SETMVMX'
!
!REVISION 005 - C.CHARETTE B.BRASNETT DEC 88
!               CHANGEMENT DE NOM DES VARIABLES ASSOCIEES AUX
!               STATISTIQUES. CHANGEMENT DE LA DEFINITION DE 'CONB'
!               A CAUSE DES NOUVELLES FONCTIONS.(PNM)
!
!REVISION 006 - M. VALIN  C. THIBEAULT  MAR 90
!               AJOUTER LE CODE MULTITASKING
!
!REVISION 007 - C CHARETTE  AVR 90
!               FACTEUR D AMPLIFICATION DES ERREURS
!
!REVISION 008 - C. THIBEAULT  MAI 91
!               CONVERSION UNIX
!
!REVISION 009 - J. HALLE C. CHARETTE JANVIER 93
!               (JH) DONNEES HUMSAT ET POINTEUR FICHIER PIVOT
!               (CC) MULTITASKING.
!
!REVISION 010 - B. BRASNETT APRIL 93
!               REMOVAL OF VARIABLE FUNCTION WIDTHS FOR
!               ANALYSIS OF PN, TS, AND ES
!
!REVISION 011 - B. BRASNETT NOV 06
!               REVERT TO STNSCH INSTEAD OF NSTNSCH
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    E    - BCORD   - TABLE DECRIVANT LES STATIONS
!    E    - BMAJ    - GRILLE MAJEURE
!    E    - BMIN    - GRILLE MINEURE
!    E    - BRES    - RESIDUS
!    E    - NLRES   - NOMBRE DE NIVEAUX
!    E    - LVRES   - NIVEAUX DE RESIDUS
!    E    - LVANL   - NIVEAUX A ANALYSER
!    E    - NLANL   - NOMBRE DE NIVEAUX
!    E    - CITANL  - TABLEAU D'ITEMS A ANALYSER
!    E    - LIMLVHU - DERNIER NIVEAU D'HUMIDITE
!    E    - NREP    - NOMBRE DE RAPPORTS
!    E    - NLBAND  - NOMBRE DE BANDES
!    E    - B       - LARGEUR DES FONCTIONS
!    E    - ZTTD    - COV-CROISEES Z-T ET T-D
!    E    - TABL    - TABLEAUX DE STAT AUTO - COV
!    E    - IHEM    - HEMISPHERE, 2=NORD, SUD=3
!    E    - COVS    - TABLEAUX DE STAT DES MAXNEIG VOISINS
!    E    - VCOVS   - COV VERTICALES AU POINT CIBLE
!    E    - RDATA   - VOISINS DU POINT A ANALYSER
!    E    - BFLAGS  - CHAMP D'INDICATEUR
!    E    - RANVAR  - ERREURS D'OBSERVATIONS POUR RESIDUS OBSERVES
!                     0 POUR RESIDUS INTERPOLES
!    E    - SCALE   - = 1, POUR UN RESIDUS OBSERVE (QVTRP = .F.)
!                     = ERREUR D'ANALYSE, POUR UN RESIDUS INTERPOLE A
!                                         L'Etape VERTICALE DE L'OA
!                                         (OAVER, VRTFILL, QVTRP=.T.)
!    E    - MINPOS  - LISTE DES POINTS DE LA GRILLE MINEURE DANS
!                     L'ORDRE ANALYSE
!    E    - NMIN    - COMPTEUR
!    E    - N1MIN   - DIMENSION DE LA GRILLE DE TRAVAIL
!    E    - N2MIN   - DIMENSION DE LA GRILLE DE TRAVAIL
!    S    - IDX     - TYPE D'OBSERVATION A COMPTER (*DEFINE COUNT,
!                     *C OAHOR, DOHOR, NSTNSCH)
!    E    - DGRW    - ORIENTATION DE LA GRILLE MAJEURE P.S.
!    E    - EMOD    - FACTEUR D AMPLIFICATION DES ERR DE PREVISION
!    E    - SCHRAD  - RADIUS OF SEARCH FOR PREDICTORS
!
!MODULES  -
            EXTERNAL ANAL2D,COVARN,LATID
            EXTERNAL SETMVMX,STNGTHR,STNSCH
!*
!-----------------------------------------------------------------------
!
      include "bitdecl.cdk90"
      include "itmdecl.cdk90"
      INTEGER ITEM,IX0,IY0,LAT,LAT1,LAT2,LEV,LEVR,LON,LV
      INTEGER I,ICOUNT,IFIN,IJMAJ,IMAJ,JMAJ,LINK0
      INTEGER NC,NLEV,NLVHUA,NLVHUR,ITST
      INTEGER NCOP,NCOP0
      INTEGER IUNITM,IUNESQ
      COMMON  /ITMSCR/ IUNITM(ITEMS), IUNESQ(ITEMS)
      REAL    ALPHA,CONB,CONBHU,FACTOR,RAD,RADCRIT
      REAL    RADIUS,WT,XLAT,XLATT,XLON,X0,Y0,TOPO0
      REAL    BT(ITEMS,MAXLEV)
      REAL    C(ITEMS,ITEMS,MAXLEV)
      REAL    ESQ(MAXLEV,ITEMS), PRES(MAXLEV,ITEMS)
      REAL    XIGNOR(ITEMS,MAXLEV)
      COMMON  /IPRNT/ IPRNT
      LOGICAL IPRNT,QSUPCOL
      LOGICAL QFILL
      DATA ALPHA  / 0.2 /
!
!
!_____INITIALISER LES TABLEAUX 'PRES' ET 'ESQ' A ZERO
!
      ITST = -1
!     CALL TSKVALUE(ITST)
!#if defined(sxmulti)
!      ITST = IPTID()
!      WRITE(6,*) ' DOHOR: TSKVALUE-ITST ',ITST
!#endif
!
      DO 20 I = 1,ITEMS
        DO 10 LEV = 1,NLRES
          PRES(LEV,I) = 0.
          ESQ(LEV,I)  = 0.
   10   CONTINUE
   20 CONTINUE
!
      IFIN = MAXNEIG*NLRES*ITEMS
      DO 30 I=1,IFIN
        SCALE(I) = 1.
   30 CONTINUE
!
!_____DETERMINE LE NOMBRE DE NIVEAUX D'ANALYSE D'HUMIDITE
!
      NLVHUA = -1
      DO 40 LEV=1,NLANL
        IF (LVANL(LEV) .GE. LIMLVHU) NLVHUA = LEV
   40 CONTINUE
!
!_____DETERMINE LE NOMBRE DE NIVEAUX DE RESIDUS D'HUMIDITE
!
      DO 50 LEV=1,NLRES
        IF (LVRES(LEV) .GE. LIMLVHU) NLVHUR = LEV
   50 CONTINUE
!
!_____DO NOT IGNORE ANY RESIDUALS
!
   60 DO 70 LEV = 1,NLANL
      DO 70 I   = 1,ITEMS
         XIGNOR(I,LEV) =  999999.
         PRES(LEV,I)   = 0.
         ESQ(LEV,I)    = 0.
   70 CONTINUE
      XLATT = 99999.
!
!_____LOOP OVER MAJOR NODES
!
   90 CONTINUE
!#if defined(sxmulti)
!!     CALL LOCKON(LOCK1)
!      CALL pllock(LOCK1)
!#endif
      IJMAJ  = IJMAJ0
      IJMAJ0 = IJMAJ0 + 1
!#if defined(sxmulti)
!!     CALL LOCKOFF(LOCK1)
!      CALL plunlock(LOCK1)
!#endif
!
      IF (IJMAJ .LT. NMAJ*NMAJ) THEN
        IMAJ = 1 + IJMAJ / NMAJ
        JMAJ = 1 + MOD(IJMAJ,NMAJ)
!
!_______GET POINTER TO ASSOCIATED MINOR NODE.
!
        LINK0 = BMAJ(IMAJ,JMAJ,IHEM,1)
        IPRNT = .FALSE.
!
!_______THE END OF THE LINKED LIST HAS BEEN REACHED WHEN LINK0=0.
!
  100   IF(LINK0 .NE. 0) THEN
!         IF (LINK0 .NE. 451191) GO TO 165
!          iprnt = .true.
!
!_________EXTRAIRE LAT, NIVEAUX, ETC..
!
          LAT = BMIN(1,2,LINK0)
          IX0 = BMIN(IHEM,3,LINK0)
          IY0 = BMIN(IHEM,2,LINK0)
          TOPO0 = TOPO(LINK0)
          IF (IPRNT) THEN
            WRITE(6,*)' DOHOR-IX0-IY0 ',IX0,IY0
          ENDIF
!
          LON  = BMIN(1,3,LINK0)
          XLON = LON * 0.0001
          XLAT = .0001*LAT - 90.
!
          IF (IPRNT) THEN
            WRITE(6,*)' DOHOR-XLAT-XLON-IHEM ',XLAT,XLON,IHEM
          ENDIF
          X0   = .1*FLOAT(IX0 - 500000)
          Y0   = .1*FLOAT(IY0 - 500000)
!
          IF (IPRNT) THEN
            WRITE(6,*)' DOHOR-X0-Y0 ',X0,Y0
          ENDIF
!
          LIST(1) = 0
          X(1)    = X0
          Y(1)    = Y0
          RADIUS  = SCHRAD
!          IF (CITANL(ITEMT) .EQ. 'TM') THEN
!            SCHRAD = 800.
!          ENDIF
!          IF (CITANL(ITEMH) .EQ. 'SD') THEN
!            SCHRAD = 600.
!          ENDIF
!          IF (CITANL(ITEMH) .EQ. 'PR') THEN
!            SCHRAD = 600.
!          ENDIF
!          IF (CITANL(ITEMZ) .EQ. 'PN' .OR. CITANL(ITEMT) .EQ. 'TS') THEN
!            SCHRAD = 1800.
!          ENDIF
!
          CALL STNSCH(BMAJ,BCORD,BRES,NREP,RADIUS,X0,Y0,IHEM,2,0,                       &
                      IDX,ICOUNT,TOPO0)
          CONB = 1.0
!
          CONBHU = 1.
!
          IF(XLAT .NE. XLATT)CALL LATID (FACTOR,LAT1,LAT2,XLAT,NLBAND)
!
          DO 130 LV=1,NLRES
            DO 120 ITEM=1,ITEMS4
              BT(ITEM,LV) = CONB*((1.0-FACTOR)*B(LV,LAT1,ITEM) +                        &
                            FACTOR*B(LV,LAT2,ITEM))
  120       CONTINUE
            BT(ITEMS,LV) = CONBHU*((1.0-FACTOR)*B(LV,LAT1,ITEMS) +                      &
                           FACTOR*B(LV,LAT2,ITEMS))
!
  130     CONTINUE
!
!_________SET C FOR THIS DATA POINT.
!
          CALL SETMVMX (C,TABL,ZTTD,FACTOR,LAT1,LAT2,ITEMS,                             &
                        ITEMS4,NLBAND,NLRES,NLRES*(NLRES+1)/2,XLAT,                     &
                        EMOD(LINK0,1),EMOD(LINK0,2),CITANL,ITEMS)
!
          QFILL = .FALSE.
!
          CALL STNGTHR(RDATA,BFLGS,RANVAR,SCALE,                                        &
                       NLRES,ITEMS,NSTX,BCORD,BRES,VCOVS,NREP,                          &
                       LIST,MAXNEIG,QFILL,NLVHUR,DGRW,IHEM)
!
          DO 160  ITEM = 1,ITEMS   ! BOUCLE SUR LES ITEMS
            IF (CITANL(ITEM) .EQ. 'YY') GO TO 160
!
            NLEV = NLANL
            IF (ITEM.EQ.ITEMH .AND. NLVHUA.EQ.-1)                                       &
                GO TO 160     ! NIVEAU D'HUMIDITE PAS VALIDE
            IF(ITEM .EQ. ITEMH) NLEV = NLVHUA
!
!___________CALCULER LES COVARIANCES
!
            CALL COVARN(COVS,BT,C,DX,DY,NSTX,ITEM,NLRES,1,NLRES,                        &
                        ALPHA,CITANL,DELEV,CGRTMIN)
!
            DO 150 LEV = 1,NLEV          ! BOUCLE SUR LES NIVEAUX (NLEV)
!
!_____________DETERMINE LE NIVEAU DE RESIDUS QUI CORRESPOND
!             AU NIVEAU A ANALYSER
!
              LEVR = 0
              DO 140 LV=1,NLRES
                IF (LVANL(LEV) .EQ. LVRES(LV)) LEVR = LV
  140         CONTINUE
              QSUPCOL = .FALSE.
              CALL ANAL2D (PRES(LEV,ITEM),ESQ(LEV,ITEM),BT,C,COVS,                      &
                           RANVAR,SCALE,RDATA,BFLGS,CITANL,                             &
                           XIGNOR(1,LEV),3,NSTX,ITEM,LEVR,                              &
                           NLRES,XLAT,2,ALPHA,CGRTMIN,QSUPCOL)
              IF (IPRNT) THEN
                WRITE(6,*)' DOHOR-PRES-ESQ-NSTX-ITEM-LEV-NLANL-X0-Y0- ',                &
                PRES(LEV,ITEM),ESQ(LEV,ITEM),NSTX,ITEM,LEV,NLANL,X0,Y0
              ENDIF
  150       CONTINUE
  160     CONTINUE
!
  165     CONTINUE
!#if defined(sxmulti)
!!          CALL LOCKON(LOCK2)
!          CALL pllock(LOCK2)
!#endif
          NMIN = NMIN+1
          MINPOS(NMIN) = LINK0
          NCOP  = MIN(NLANL,OABUFSZ-IWPTR)
          NCOP0 = 0
  170     CONTINUE
!
          DO 180 ITEM = 1,ITEMS
          DO 180 I    = 1,NCOP
            BUFF(IWPTR+I,1,ITEM) = PRES(I+NCOP0,ITEM)
            BUFF(IWPTR+I,2,ITEM) =  ESQ(I+NCOP0,ITEM)
  180     CONTINUE
          NCOP0 = NCOP
          IWPTR = IWPTR + NCOP
          IF(IWPTR .EQ.OABUFSZ) THEN
            DO 181 ITEM = 1,ITEMS
              CALL WAWRIT(IUNITM(ITEM),BUFF(1,1,ITEM),IFPTR,IWPTR)
              CALL WAWRIT(IUNESQ(ITEM),BUFF(1,2,ITEM),IFPTR,IWPTR)
  181       CONTINUE
            IFPTR = IFPTR + IWPTR
            IWPTR = 0
            NCOP  = NLANL - NCOP
            GO TO 170
          ENDIF
!#if defined(sxmulti)
!!          CALL LOCKOFF(LOCK2)
!          CALL plunlock(LOCK2)
!#endif
!
          LINK0 = BMIN(IHEM,1,LINK0)
          XLATT = XLAT
          GO TO 100
        ENDIF
!
        GO TO 90
      ENDIF
!
      RETURN
      END
