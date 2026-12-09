!
!**S/P DOPASS - VERIFICATION DE LA CONSISTENCE HORIZONTALE DES RESIDUS
!               OBSERVES PAR LA METHODE D'INTERPOLATION OPTIMALE
!
      SUBROUTINE DOPASS(BCORD,BMAJ,BRES,BCHK,LVRES,NLRES,CITRES,LIMLVHU,                &
                        NREP,NLBAND,B,ZTTD,TABL,SSQACC,ASSQACC,SUMACC,ASUMACC,          &
                        NUMREJ,NUMACC,NUMREAC,IPASS,IHEM,COVS,RDATA,BFLGS,              &
                        RANVAR,SCALE,DGRW,QRJPAS1,EMOD,QVCORR,CGRTMIN,                  &
                        QSUPCOL)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
!
      INTEGER LIMLVHU, NLRES, NREP, NLBAND, IPASS, IHEM
      INTEGER BCORD(3,5,NREP), LVRES(NLRES)
      INTEGER BFLGS(2,MAXNEIG*NLRES)
      INTEGER BMAJ(NMAJ*NMAJ,3,3)
      INTEGER BRES(12,*)
      INTEGER BCHK(12,*)
      INTEGER NUMREJ(ITEMS,MAXLEV), NUMACC(ITEMS,MAXLEV)
      INTEGER NUMREAC(ITEMS,MAXLEV)
      REAL    DGRW
      REAL    B(NLRES,NLBAND,ITEMS)
      REAL    COVS(MAXNEIG*NLRES*3)
      REAL    EMOD(NREP,2)
      REAL    RDATA(MAXNEIG*NLRES*ITEMS), RANVAR(MAXNEIG*NLRES*ITEMS)
      REAL    SCALE(MAXNEIG*NLRES*ITEMS)
      REAL    SSQACC(ITEMS,MAXLEV),SUMACC(ITEMS,MAXLEV)
      REAL    ASSQACC(ITEMS,MAXLEV),ASUMACC(ITEMS,MAXLEV)
      REAL    TABL(NLRES*(NLRES+1)/2,NLBAND,4)
      REAL    ZTTD(NLRES,NLRES,NLBAND,2)
      CHARACTER *4 CITRES(ITEMS)
      CHARACTER *1 CGRTMIN
      LOGICAL QVCORR,QSUPCOL
      include "dxdyrsq.cdk90"
      include "locks.cdk90"
      LOGICAL QRJPAS1(NREP)
      COMMON  /IPRNT/ IPRNT
      LOGICAL IPRNT
!
!AUTEUR   - M. VALIN  DEC 84
!
!REVISION 001 - B. BRASNETT,C.CHARETTE OCT.86
!               FONCTION VARIABLE POUR LE PNM
!
!REVISION 002 - B.BRASNETT, C.CHARETTE, H.MITCHELL OCT. 87. NOUVEAU
!               STNSCH. CAN DISPLAY OBSERVATION COUNT FOR A GIVEN IDTYP
!REVISION 003 - C.CHARTTE, H.MITCHELL OCT. 87
!               DEUX APPELS A NSTNSCH - EXCLURE UN IDTYP (IDTYPX)
!
!REVISION 004 - C CHARETTE  FEV 88
!               CHANGER APPEL A 'STNGTHR' ET A 'SETMVMX'
!               INTRODUIT VECTEUR QRJPAS1 POUR REMPLACER
!               L'UTILISATION DE BCOORD(3,*) POUR STORER
!               L'INDICATEUR DES STNS REJETEES A LA PASSE 1.
!
!REVISION 005 - C.CHARETTE B.BRASNETT DEC 88
!               CHANGEMENT DE NOM DES VARIABLES ASSOCIEES AUX
!               STATISTIQUES. CHANGEMENT DE LA DEFINITION DE 'CONB'
!               POUR LE PNM. CHANGEMENT DES CRITERES DE REJECTIONS.
!
!REVISION 006 - M. VALIN  C. THIBEAULT   MAR 90
!               AJOUTER LE CODE MULTITASKING
!
!REVISION 007 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!REVISION 008 - J. HALLE C. CHARETTE JANVIER 93
!               (JH) DONNEES HUMSAT ET POINTEUR FICHIER PIVOT
!               (CC) MULTITASKING.
!
!REVISION 009 - B. BRASNETT MAR 93
!               CRITERES DE REJECTION DE TT A 850 MB
!
!REVISION 010 - B. Brasnett Nov. 06
!               REVERT TO USAGE OF STNSCH INSTEAD OF NSTNSCH
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    E    - BCORD   - TABLE DECRIVANT LES STATIONS
!    E    - BMAJ    - GRILLE MAJEURE
!    E    - BRES    - CHAMP COMPACTE
!    E    - BCHK    - RESIDUS ANALYSES A LA STATION
!    E    - LVRES   - NIVEAUX DES RESIDUS
!    E    - NLRES   - NOMBRE DE NIVEAUX
!    E    - CITRES  - ITEMS A VERIFIER
!    E    - LIMLVHU - DERNIER NIVEAU D'HUMIDITE
!    E    - NREP    - NOMBRE DE RAPPORTS
!    E    - NLBAND  - NOMBRE DE BANDES
!    E    - B       - LARGEUR DES FONCTIONS
!    E    - ZTTD    - TABLEAU DE COVARIANCES CROISEES (Z-T, T-TD)
!    E    - TABL    - TABLEAU D'AUTOCOVARIANCES (UU,ZZ,TT,HH)
!    S    - SSQACC  - SOMME DES CARRES DES RESIDUS ACCEPTES
!    S    - ASSQACC - sum of squares of o-a for accepted observations
!    S    - SUMACC  - SOMME DES RESIDUS ACCEPTES
!    S    - ASUMACC - sum of all o-a for accepted observations
!    S    - NUMREJ  - NOMBRE DE REJETS
!    S    - NUMACC  - NOMBRE DE STATIONS ACCEPTEES
!    S    - NUMREAC - NOMBRE DE STATIONS RE-ACCEPTEES
!    E    - IPASS   - PASSE, 1= IDENTIFIE LES STATIONS DOUTEUSES
!                            2= VERIFIE LES STATIONS DOUTEUSES EN SE
!                               SERVANT DES STATIONS VOISINES ACCEPTEES
!                               POUR FAIRE L'INTERPOLATION
!    E    - IHEM    - HEMISPHERE, 2=NORD,3=SUD
!    E    - COVS    - COVARIANCES
!    E    - RDATA   - VOISINS DU POINT A ANALYSER
!    E    - BFLAGS  - CHAMP D'INDICATEUR
!    E    - RANVAR  - ERREURS D'OBSERVATIONS POUR RESIDUS OBSERVES
!                     0 POUR RESIDUS INTERPOLES
!    E    - SCALE   - = 1, POUR UN RESIDUS OBSERVE (QVTRP = .F.)
!                     = ERREUR D'ANALYSE, POUR UN RESIDUS INTERPOLE A
!                                         L'Etape VERTICALE DE L'OA
!                                         (OAVER, VRTFILL, QVTRP=.T.)
!    E    - DGRW    - ORIENTATION DE LA GRILLE MINEURE
!    E    - QRJPAS1 - = .T. QUAND AU MOINS UN ITEM EST REJETE A LA PASSE 1
!    E    - EMOD    - FACTEUR D AMPLIFICATION DES ERREURS DE PREVISION
!    E    - QSUPCOL - SUPRESSES THE USE OF CO-LOCATED DATA AS PREDICTORS
!                     IN THE COMPUTATION OF AN ANALYSED VALUE AT A
!                     STATION LOCATION
!
!MODULES  -
            EXTERNAL ANAL2D,COVARN,LATID
            EXTERNAL STNSCH,PACDATA
            EXTERNAL SETMVMX,STNGTHR,UNPDATA
!*
!-----------------------------------------------------------------------
!
      include "bitdecl.cdk90"
      include "itmdecl.cdk90"
!
      INTEGER DUMMY,I,J,ICOUNT,IDT,IDTYP,IFIN,INX0
      INTEGER ITEM,IX0,IY0,LAT,LAT1,LAT2,LEV,LL1,LL2,LV,NSTN
      INTEGER ITST,IBIT1,IBIT2,XFLAG,MAXLEV2
      INTEGER BFLAGS(2,MAXLEV)
      REAL    ALIMRJ,ALPHA,CONB,CONBHU,CRIT,FACTOR,ESQMIN1,ESQMIN2
      REAL    PFOIS,SCHRAD,TEST,XLAT,XMISST,X0,Y0,ELEV0,XLON
      REAL    ADATA(MAXLEV,ITEMS), OBSERR(MAXLEV,ITEMS)
      REAL    C(ITEMS,ITEMS,MAXLEV)
      REAL    BT(ITEMS,MAXLEV)
      REAL    ESQ(MAXLEV,ITEMS), PRES(MAXLEV,ITEMS)
      REAL    HO_ESQ(MAXLEV,ITEMS), HO_PRES(MAXLEV,ITEMS)
      REAL    XIGNOR(ITEMS,MAXLEV), REJC(ITEMS,MAXLEV)
      LOGICAL QHREJCT, QHREACC
      LOGICAL QPASS1,QPASS2
      LOGICAL QASYM
      PARAMETER (MAXLEV2 = 2*MAXLEV)
!
!_____SET DATA REJECTION CRITERIA SQUARED FOR WINDS AND HEIGHT
!
      DATA ((REJC(I,J),I=1,2),J=1,MAXLEV) / MAXLEV2*16.0 /
      DATA  (REJC(3,J),J=1,MAXLEV) / MAXLEV*12.0 /
!
      DATA ALPHA  / 0.2 /
      DATA PFOIS  / 1.0 /
      DATA XMISST / -4999.0 /
!
      ITST = -1
!      CALL TSKVALUE(ITST)
      IDT = 1
!
!_____SET DATA REJECTION CRITERIA SQUARED FOR TEMPERATURE AND ES
!     ADJUST REJECTION CRITIRIA FOR HEIGHT
!
      DO 3 I=1,MAXLEV
        REJC(4,I) = 12.
        IF (LVRES(I) .EQ. 850) REJC(4,I) = 20.
        REJC(5,I) = 24.
        REJC(ITEMZ,I) = 25.
!        IF (LVRES(I).EQ. 100) REJC(ITEMZ,I) = 20.
!        IF (LVRES(I).EQ. 70) REJC(ITEMZ,I) = 16.
!        IF (LVRES(I).EQ. 50) REJC(ITEMZ,I) = 16.
!        IF (LVRES(I).EQ. 30) REJC(ITEMZ,I) = 12.
!        IF (LVRES(I).EQ. 20) REJC(ITEMZ,I) = 9.
!        IF (LVRES(I).LE. 10) REJC(ITEMZ,I) = 6.
!
        IF (LVRES(I).EQ. 200) REJC(ITEMZ,I) = 18.
        IF (LVRES(I).EQ. 150) REJC(ITEMZ,I) = 18.
        IF (LVRES(I).EQ. 100) REJC(ITEMZ,I) = 18.
        IF (LVRES(I).EQ. 70) REJC(ITEMZ,I) = 16.
        IF (LVRES(I).EQ. 50) REJC(ITEMZ,I) = 16.
        IF (LVRES(I).EQ. 30) REJC(ITEMZ,I) = 6.
        IF (LVRES(I).EQ. 20) REJC(ITEMZ,I) = 5.
        IF (LVRES(I).LE. 10) REJC(ITEMZ,I) = 4.
 3    CONTINUE
!
      QPASS1 = IPASS .EQ. 1             ! USE REJECTED ONLY DURING PASS 1
      QPASS2 = IPASS .EQ. 2
!
!_____INITIALISER LES TABLEAUX 'PRES' ET 'ESQ' A ZERO
!
      DO 20 ITEM = 1,ITEMS
        DO 10 LV = 1,NLRES
          PRES(LV,ITEM) = 0.
          ESQ(LV,ITEM)  = 0.
   10   CONTINUE
   20 CONTINUE
!
      IFIN = MAXNEIG*NLRES*ITEMS
      DO 30 I=1,IFIN
        SCALE(I) = 1.
   30 CONTINUE
!
   50 CONTINUE
!
!#if defined(sxmulti)
!      CALL pllock(LOCK1)
!!      CALL LOCKON(LOCK1)
!#endif
      IJMAJ0 = IJMAJ0 + 1
      NSTN   = IJMAJ0
!#if defined(sxmulti)
!      CALL plunlock(LOCK1)
!!      CALL LOCKOFF(LOCK1)
!#endif
      IF (NSTN .LE. NREP) THEN
!        if (nstn .ne. 62) go to 50
        IPRNT = .FALSE.
        IF (NSTN .EQ. 1) IPRNT = .TRUE.
!
!_______EXTRAIRE LAT, NIVEAUX, ETC..
!
        IF(QPASS2 .AND. .NOT. QRJPAS1(NSTN) ) GO TO 50
        LAT = BCORD(1,2,NSTN)
        IX0 = BCORD(IHEM,5,NSTN)
        IY0 = BCORD(IHEM,4,NSTN)
        IF(IX0.EQ.0 .OR. IY0.EQ.0) GO TO 50     ! WRONG HEMISPHERE
        LL1 = BCORD(2,1,NSTN)
        LL2 = BCORD(3,1,NSTN)
        INX0= BCORD(1,1,NSTN)
        if (qpass2) then
!
!_________store the values of pres and esq calculated in pass 1
!
          CALL UNPDATA(BCHK(1,INX0),HO_PRES,BFLAGS,HO_ESQ,ITEMS,                        &
                       LL1,LL2,MAXLEV,NREP)
        endif
!
!        XLAT = .0001*LAT - 90.
        XLAT = 0.01*FLOAT(BCORD(1,2,NSTN)/100 - 9000)
        XLON = 0.01*FLOAT(BCORD(1,3,NSTN)/100)
        IF (IHEM.EQ.2 .AND. XLAT.LT.0.0 .OR.                                            &
            IHEM.EQ.3 .AND. XLAT.GE.0.0    ) GO TO 50
        X0   = (IX0 - 500000) * .1
        Y0   = (IY0 - 500000) * .1
!
        CALL UNPDATA(BRES(1,INX0),ADATA,BFLAGS,OBSERR,ITEMS,                            &
                     LL1,LL2,MAXLEV,NREP)
!
        IF(LL1.EQ.0) LL1 = LL2
        IF(LL2.EQ.0) LL2 = LL1
!
        IDTYP = IBITS(BFLAGS(1,MAX(LL1,LL2)),0,6)
        IF (IDTYP.EQ.63) GO TO 50              ! BAD REPORT
!
        IF(QPASS1) QRJPAS1(NSTN) = .FALSE.
!
        LIST(1) = NSTN
        SCHRAD  = 1800.
        IF (QVCORR) THEN
          ELEV0 = FLOAT(BCORD(1,5,NSTN))
        ELSE
          ELEV0 = -1000.
        ENDIF
        IF (CITRES(ITEMT) .EQ. 'TM') THEN
          SCHRAD = 450.
        ENDIF
        IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
          SCHRAD = 1000.
        ENDIF
        IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
          SCHRAD = 3000.
        ENDIF
        IF (CITRES(ITEMH) .EQ. 'SD') THEN
          SCHRAD = 600.
        ENDIF
        IF (CITRES(ITEMH) .EQ. 'DM') THEN
          SCHRAD = 600.
        ENDIF
        IF (CITRES(ITEMH) .EQ. 'PR') THEN
          SCHRAD = 600.
        ENDIF
!
        CALL STNSCH(BMAJ,BCORD,BRES,NREP,SCHRAD,X0,Y0,IHEM,2,                           &
                    NSTN,IDT,ICOUNT,ELEV0)
        CONB = 1.
!
        CONBHU = 1.0
!
        CALL LATID (FACTOR,LAT1,LAT2,XLAT,NLBAND)
!
        DO 80 LV=1,NLRES
          DO 70 ITEM=1,ITEMS4
            BT(ITEM,LV) = CONB*((1.0-FACTOR)*B(LV,LAT1,ITEM) +                          &
                                 FACTOR*B(LV,LAT2,ITEM))
   70     CONTINUE
          BT(ITEMS,LV) = CONBHU*((1.0-FACTOR)*B(LV,LAT1,ITEMS) +                        &
                                 FACTOR*B(LV,LAT2,ITEMS))
!
   80   CONTINUE
!       GO TO 50
!
        CALL STNGTHR(RDATA,BFLGS,RANVAR,SCALE,                                          &
                     NLRES,ITEMS,NSTX,BCORD,BRES,DUMMY,NREP,LIST,                       &
                     MAXNEIG,.FALSE.,DUMMY,DGRW,IHEM)
!
!_______SET C FOR THIS DATA POINT.
!
        CALL SETMVMX (C,TABL,ZTTD,FACTOR,LAT1,LAT2,ITEMS,                               &
                      ITEMS4,NLBAND,NLRES,NLRES*(NLRES+1)/2,XLAT,                       &
                      EMOD(NSTN,1),EMOD(NSTN,2),CITRES)
!
!_______IGNORE RESIDUALS LARGER THAN THESE IN DATA CHECKING
!
        DO 90 LEV = LL1 , LL2
          XIGNOR(1,LEV) =  8.0*SQRT(C(1,1,LEV))
          XIGNOR(2,LEV) =  XIGNOR(1,LEV)
          IF (CITRES(ITEMZ) .EQ. 'PN' .OR. CITRES(ITEMT) .EQ. 'TS'                      &
              .OR. CITRES(ITEMT) .EQ. 'TT2M') THEN
            XIGNOR(1,LEV) = 16.0*SQRT(C(1,1,LEV))
            XIGNOR(2,LEV) = XIGNOR(1,LEV)
            XIGNOR(3,LEV) = 10.0*SQRT(C(3,3,LEV))
            XIGNOR(4,LEV) = 12.0*SQRT(C(4,4,LEV))
          ELSE
            XIGNOR(3,LEV) = 9.0*SQRT(C(3,3,LEV))
            XIGNOR(4,LEV) = 9.0*SQRT(C(4,4,LEV))
          ENDIF
          IF (CITRES(ITEMT) .EQ. 'TM') THEN
            IF (CGRTMIN .EQ. 'Z') THEN
              XIGNOR(4,LEV)=4.*SQRT(C(4,4,LEV))
            ELSE
              XIGNOR(4,LEV)=5.*SQRT(C(4,4,LEV))
            ENDIF
            IF (XLAT .GE. 40.5 .AND. XLAT .LE. 42. .AND.                                &
                XLON .GE. 298. .AND. XLON .LE. 301.) THEN
              XIGNOR(4,LEV)=10.*SQRT(C(4,4,LEV))
              WRITE(6,610)NSTN,XLAT,XLON,XIGNOR(4,LEV)
 610          FORMAT('FOR STATION',I6,', LAT=',F9.2,', LONG=',F9.2,                     &
               ', WITHHOLD OBS MORE THAN',F9.2,'C FROM BACKGROUND.')
            ENDIF
          ENDIF
          IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
            XIGNOR(4,LEV)=5.*SQRT(C(4,4,LEV))
          ENDIF
          IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
            XIGNOR(4,LEV)=5.*SQRT(C(4,4,LEV))
          ENDIF
          XIGNOR(5,LEV) = 12.0*SQRT(C(5,5,LEV))
          IF (CITRES(ITEMH) .EQ. 'SD') THEN
            XIGNOR(5,LEV)=25.*SQRT(C(5,5,LEV))
          ENDIF
          IF (CITRES(ITEMH) .EQ. 'DM') THEN
            XIGNOR(5,LEV)=25.*SQRT(C(5,5,LEV))
          ENDIF
          IF (CITRES(ITEMH) .EQ. 'PR') THEN
!
!___________THIS LIMIT APPLIES TO REPORTS ABOUT 400MM/6HOURS GREATER
!           THAN BACKGROUND
!
            XIGNOR(5,LEV)= 6.
          ENDIF
   90   CONTINUE
!
        DO 110  ITEM = 1, ITEMS   ! BOUCLE SUR LES ITEMS
          IF (CITRES(ITEM) .EQ. 'YY') GO TO 110
!
!_________CALCULER LES COVARIANCES
!
          CALL COVARN(COVS,BT,C,DX,DY,NSTX,ITEM,NLRES,LL1,LL2,ALPHA,                    &
                      CITRES,DELEV,CGRTMIN)
!
          DO 100 LEV = LL1 , LL2              ! BOUCLE SUR LES NIVEAUX
!
            PRES(LEV,ITEM) = 0.
            ESQ(LEV,ITEM) = 0.
            QASYM = .FALSE.
!
!___________CHECK IF DATA PRESENT
!
            IBIT1 =                                                                     &
              IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(ITEM-2)),7),BOMITED)
            IF (IBIT1 .EQ. BOMITED) GO TO 100
            IF (LVRES(LEV).LT.LIMLVHU .AND. ITEM.EQ.ITEMH) GO TO 100
!
!___________CHECK GLOBAL BIT INDICATING ASYMMETRIC TEST TO BE APPLIED
!
            IF (BTEST(BFLAGS(1,LEV),9)) THEN
              QASYM = .TRUE.
            ENDIF
!
            IBIT2 =                                                                     &
              IAND(IBITS(BFLAGS(2,LEV),7*MAX0(0,(ITEM-2)),7),BREJITM)
            QHREJCT = IBIT2 .EQ. BREJITM
            QHREACC = .FALSE.
!
!___________ACCEPT REPAIR BOGUS UNCONDITIONALLY
!
            IF (IDTYP.EQ.11) THEN
              PRES(LEV,ITEM) = ADATA(LEV,ITEM)
              ESQ(LEV,ITEM)  = 0.0
            ELSE IF (QPASS1 .OR. QHREJCT) THEN
!
!___________CALCULATE A PREDICTED RESIDUAL USING SURROUNDING DATA
!           CALCULATE RESIDUAL AND ERROR USING OPTIMUM INTERPOLATION
!
            CALL ANAL2D (PRES(LEV,ITEM),ESQ(LEV,ITEM),BT,C,COVS,                        &
                         RANVAR,SCALE,RDATA,BFLGS,CITRES,                               &
                         XIGNOR(1,LEV),IPASS,NSTX,ITEM,LEV,                             &
                         NLRES,XLAT,2,ALPHA,CGRTMIN,QSUPCOL)
!
!___________DEFINIR LA LIMITE DE REJECTION
!
            ALIMRJ = REJC(ITEM,LEV)
!
!___________AJUSTEMENT DES CRITERES SELON IDTYP
!
            IF (IDTYP .EQ. 10) ALIMRJ = 4.0 * ALIMRJ
            IF (IDTYP .EQ. 8)  ALIMRJ = ALIMRJ*0.666667
            IF (IDTYP .EQ. 7)  ALIMRJ = ALIMRJ*0.666667
!
!___________AJUSTEMENT DES CRITERES  DE GZ(1000,925,850)
!           POUR TENIR COMPTE DE LA REDUCTION DE L'ERREUR
!           D'OBSERVATION DES DONNEES DE SURFACE
!
            IF (CITRES(ITEMZ) .EQ. 'GZ' .AND. ITEM .EQ. ITEMZ .AND.                     &
                LVRES(LEV).GE. 850)  ALIMRJ = 30.
!
!___________AJUSTEMENT DU CRITERE POUR GZ 1000 MB < ZERO DAM
!           (QASYM DEFINI DANS OAFYL QUAND OBS < TRIAL A 1000 MB)
!
            IF (CITRES(ITEMZ) .EQ. 'GZ' .AND. ITEM .EQ. ITEMZ .AND.                     &
                LVRES(LEV).EQ.1000 .AND. QASYM)  ALIMRJ = 2.0*ALIMRJ
!
!___________REDUCE THE REJECTION TOLERANCE FOR WINDS FROM ACARS/AMDAR
!
            IF (ITEM.EQ.ITEMV .AND. IDTYP .EQ. 19) ALIMRJ = 8.
!
!___________AUGMENTER LE FACTEUR DE REJECTION POUR PNM
!
            IF( CITRES(ITEM).EQ.'PN' ) ALIMRJ=20.
!
!___________CHECK U, V COMPONENTS TOGETHER
!
            IF (ITEM .EQ. ITEMU) GO TO 100
            IF (ITEM .EQ. ITEMV) THEN
!
!___________NE PAS UTILISER UNE VALEUR DE ESQ PLUS GRANDE QUE PFOIS
!           LA VALEUR DEL ERREUR DE PREVISION NON AMPLIFIEE
!           DANS LE CALCUL DE CRIT,SAUF A 1000MB .
!
              IF(LVRES(LEV) .NE. 1000) THEN
                ESQMIN1 = AMIN1(ESQ(LEV,ITEMU),                                         &
                          PFOIS*C(ITEMU,ITEMU,LEV)/ EMOD(NSTN,1))
                ESQMIN2 = AMIN1(ESQ(LEV,ITEMV),                                         &
                          PFOIS*C(ITEMV,ITEMV,LEV)/ EMOD(NSTN,1))
              ELSE
                ESQMIN1 = ESQ(LEV,ITEMU)
                ESQMIN2 = ESQ(LEV,ITEMV)
                IF (CITRES(ITEMZ) .EQ. 'PN') ALIMRJ = 0.5*ALIMRJ
!
!               SET CRITERION FOR REJECTING WIND FROM LAND SURFACE STN
!
                IF (IDTYP .EQ. 5) ALIMRJ = 4.0
              ENDIF
              CRIT = (ESQMIN1 + ESQMIN2 + 2.*OBSERR(LEV,ITEMV))                         &
                     * ALIMRJ
              TEST = (PRES(LEV,ITEMU) - ADATA(LEV,ITEMU))**2 +                          &
                     (PRES(LEV,ITEMV) - ADATA(LEV,ITEMV))**2
!
            ELSE
              IF (ITEM .EQ. ITEMT) THEN
                IF ((CITRES(ITEMT) .EQ. 'TS') .AND.                                     &
                    CITRES(ITEMH) .NE. 'HR') THEN
                  ALIMRJ = 1.5*ALIMRJ
                ENDIF
              ENDIF
              IF (CITRES(ITEMH) .EQ. 'TD' .AND. ITEM .EQ. ITEMH)                        &
                  ALIMRJ = 16.0
              IF (CITRES(ITEMT) .EQ. 'TT2M' .AND. ITEM .EQ. ITEMT)                      &
                  ALIMRJ = 8.0
              IF (CITRES(ITEMH) .EQ. 'HR' .AND. ITEM .EQ. ITEMH)                        &
                  ALIMRJ = 2.0
              IF (CITRES(ITEMH) .EQ. 'SD' .AND. ITEM .EQ. ITEMH)                        &
                  ALIMRJ = 25.0
              IF (CITRES(ITEMH) .EQ. 'DM' .AND. ITEM .EQ. ITEMH)                        &
                  ALIMRJ = 100.0
              IF (CITRES(ITEMH) .EQ. 'PR' .AND. ITEM .EQ. ITEMH)                        &
                  ALIMRJ = (4. - AMAX1((ABS(XLAT)-30.)/60., 0.))*ALIMRJ
!!jfm
!     1             ALIMRJ = 5.0
!!jfm
              IF ((CITRES(ITEMT) .EQ. 'TM' .OR.                                         &
                   CITRES(ITEMT) .EQ. 'BIAS') .AND. ITEM .EQ. ITEMT)THEN
                IF (IDTYP .EQ. 12) ALIMRJ= 5.0
                IF (CGRTMIN .EQ. 'Z') THEN
                  IF (IDTYP .EQ. 13 .OR. IDTYP .EQ. 12) THEN
                    ALIMRJ = 4.0
                  ELSEIF (IDTYP .EQ. 8  .OR. IDTYP .EQ. 21 .OR.                         &
                          IDTYP .EQ. 22 .OR. IDTYP .EQ. 23 .OR.                         &
                          IDTYP .EQ. 24) THEN
                    ALIMRJ = 4.0
                  ELSE
                    ALIMRJ = 7.0
                  ENDIF
                ELSE
!       TYPE 13 - DRIFTER
!       TYPE 10 - ANALYSIS BOGUS
                  IF (IDTYP .EQ. 13 .OR. IDTYP .EQ. 10) THEN
                    ALIMRJ = 5.00
!       TYPE 17 - AMSR
                  ELSEIF (IDTYP .EQ. 17) THEN
                    alimrj = 4.
!       TYPE 20 - TRMM
                  ELSEIF (IDTYP .EQ. 20) THEN
                    alimrj = 2.0
!       TYPE 15 - WSAT
                  ELSEIF (IDTYP .EQ. 15) THEN
!                    alimrj = 3.6
                    alimrj = 4.0
!       TYPE  8 - SATOB
                  ELSEIF (IDTYP .EQ. 8) THEN
                    ALIMRJ = 4.8
!       TYPE 18 - BATHY (ARGO FLOAT)
                  ELSEIF (IDTYP .EQ. 18) THEN
                    ALIMRJ = 9.0
!       TYPE 26 - MODIS 4u
                  ELSEIF (IDTYP .EQ. 26) THEN
                    ALIMRJ = 7.2
                  ELSE
!       TYPE  6 - SHIP
!       TYPE 12 - MOORED BUOY
!       TYPE 21 - ATSR - DAY
!       TYPE 22 - ATSR - NIGHT
!       TYPE 23 - MCSST - DAY
!       TYPE 24 - MCSST - NIGHT
                    ALIMRJ = 7.2
                  ENDIF
                ENDIF
              ENDIF
              IF ((CITRES(ITEMT) .EQ. 'SSSA')                                           &
                      .AND. ITEM .EQ. ITEMT) THEN
!               TYPE 13 - DRIFTER
                IF (IDTYP .EQ. 13) THEN
                    ALIMRJ = 3.0
                ENDIF
!               TYPE 25 - TESAC
                IF (IDTYP .EQ. 25) THEN
                    ALIMRJ = 5.0
                ENDIF
              ENDIF
              IF (CITRES(ITEMZ) .EQ. 'PN' .AND. ITEM .EQ. ITEMZ .AND.                   &
                  QASYM)  ALIMRJ = 2.0*ALIMRJ
              IF (CITRES(ITEM) .EQ. 'UV') ALIMRJ = 0.3*ALIMRJ
              IF(LVRES(LEV) .NE. 1000) THEN
                IF(CITRES(ITEM) .NE. 'ES') THEN
                  ESQMIN1 = AMIN1(ESQ(LEV,ITEM),                                        &
                               PFOIS*C(ITEM,ITEM,LEV)/ EMOD(NSTN,1))
                ELSE
                  ESQMIN1 = AMIN1(ESQ(LEV,ITEM),                                        &
                               PFOIS*C(ITEM,ITEM,LEV)/ EMOD(NSTN,2))
                ENDIF
              ELSE
                ESQMIN1 = ESQ(LEV,ITEM)
              ENDIF
!
              CRIT = (ESQMIN1 + OBSERR(LEV,ITEM)) * ALIMRJ
              TEST = (PRES(LEV,ITEM) - ADATA(LEV,ITEM))**2
              IF (IDTYP .EQ. 10) CRIT = 4.0 * CRIT
              IF ((LVRES(LEV) .LE. 150 .AND. ITEM .NE. ITEMH) .OR.                      &
                  (CITRES(ITEMT) .NE. 'TM' .AND. IDTYP .EQ. 7)) THEN
                CRIT = CRIT*0.666667
              ENDIF
            ENDIF
!
            QHREJCT = TEST .GT. CRIT
            QHREACC  = QPASS2 .AND. .NOT. QHREJCT
!
            ELSE
              GO TO 100
            ENDIF
!#if defined(sxmulti)
!!            CALL LOCKON(LOCK2)
!            CALL pllock(LOCK2)
!#endif
!
            IF (ITEM .GT. 1) THEN
              IF (QHREJCT) THEN
                IF (QPASS1) THEN
!
!_________________INCREMENT COUNTER FOR REJECTED DATA
!
                  NUMREJ(ITEM,LEV) = NUMREJ(ITEM,LEV) + 1
                  IF(.NOT.QRJPAS1(NSTN)) QRJPAS1(NSTN) = .TRUE.
                  XFLAG = 0
                  CALL MVBITS (BREJITM,0,7,XFLAG,7*MAX0(0,(ITEM-2)))
                  BFLAGS(2,LEV) = IOR(BFLAGS(2,LEV),XFLAG)
                ENDIF
              ELSE
!
!_______________INCREMENT COUNTERS FOR ACCEPTED DATA
!
                NUMACC(ITEM,LEV) = NUMACC(ITEM,LEV) + 1
                SSQACC(ITEM,LEV) = SSQACC(ITEM,LEV) + ADATA(LEV,ITEM)                   &
                                                    * ADATA(LEV,ITEM)
                ASSQACC(ITEM,LEV) = ASSQACC(ITEM,LEV) +                                 & 
                 (ADATA(LEV,ITEM)-PRES(LEV,ITEM))*(ADATA(LEV,ITEM)-PRES(LEV,ITEM))
                SUMACC(ITEM,LEV) = SUMACC(ITEM,LEV) + ADATA(LEV,ITEM)
                ASUMACC(ITEM,LEV) = ASUMACC(ITEM,LEV) +                                 &
                                   (ADATA(LEV,ITEM)-PRES(LEV,ITEM))
                IF (ITEM .EQ. 2) THEN
                  SSQACC(ITEM,LEV) = SSQACC(ITEM,LEV) +                                 &
                                 ADATA(LEV,ITEMU) * ADATA(LEV,ITEMU)
                  ASSQACC(ITEM,LEV) = ASSQACC(ITEM,LEV) +                               &
                   (ADATA(LEV,ITEMU)-PRES(LEV,ITEMU))*                                  &
                   (ADATA(LEV,ITEMU)-PRES(LEV,ITEMU))
                ENDIF
                IF (QPASS2 .AND. QHREACC) THEN
                   NUMREJ(ITEM,LEV) = NUMREJ(ITEM,LEV) - 1
                   NUMREAC(ITEM,LEV) = NUMREAC(ITEM,LEV) + 1
                   XFLAG = 0
                   CALL MVBITS (BHREACC,0,7,XFLAG,7*MAX0(0,(ITEM-2)))
                   BFLAGS(2,LEV) = IOR(BFLAGS(2,LEV),XFLAG)
                   XFLAG = 0
                   CALL MVBITS (BREJITM,0,7,XFLAG,7*MAX0(0,(ITEM-2)))
                   BFLAGS(2,LEV) = IAND(BFLAGS(2,LEV),NOT(XFLAG))
                ENDIF
              ENDIF
            ENDIF
!#if defined(sxmulti)
!!            CALL LOCKOFF(LOCK2)
!            CALL plunlock(LOCK2)
!#endif
!
!___________RESET MODIFIED FLAGS
!
  100     CONTINUE
  110   CONTINUE
!
        IF (QPASS2) THEN
          DO 140 ITEM = 1,ITEMS
            DO 130 LV = 1,NLRES
              IF (ESQ(LV,ITEM) .EQ. 0.) THEN
                PRES(LV,ITEM) = HO_PRES(LV,ITEM)
                ESQ(LV,ITEM)  = HO_ESQ(LV,ITEM)
              ENDIF
 130        CONTINUE
 140      CONTINUE
        ENDIF
        CALL PACDATA(BRES(1,INX0),ADATA,BFLAGS,OBSERR,ITEMS,                            &
                     LL1,LL2,MAXLEV,NREP)
        CALL PACDATA(BCHK(1,INX0),PRES,BFLAGS,ESQ,ITEMS,                                &
                     LL1,LL2,MAXLEV,NREP)
!
        GO TO 50
      ENDIF
      RETURN
      END
