      subroutine nrdcov(WGTA,WGTC,QNS,CFLVL,QCF,AVG,QMR,ACOV,QAP,                       &
                        CCOV,QCP,RAOBER,QRE,SATOBER,QSA,LISTNR,                         &
                        NLEVR,NLBAND,NCONH,QPRNT,ICOVS,ISTAT)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER NLEVR,NLBAND,NCONH
      INTEGER ICOVS, ISTAT
      INTEGER LISTNR(NLEVR)
      INTEGER WGTA(NLEVR*(NLEVR+1)/2,NLBAND,ITEMS4)
      INTEGER WGTC(NLEVR*NLEVR,NLBAND,ITEMS2)
      REAL    CFLVL(NLEVR,NLBAND,NCONH,ITEMS)
      REAL    AVG(NLEVR,NLBAND,ITEMS)
      REAL    ACOV((NLEVR*(NLEVR+1)/2),NLBAND,ITEMS4)
      REAL    CCOV(NLEVR*NLEVR,NLBAND,ITEMS2)
      REAL    RAOBER((NLEVR*(NLEVR+1)/2),NLBAND,ITEMS4)
      REAL    SATOBER((NLEVR*(NLEVR+1)/2),NLBAND,ITEMS4)
      LOGICAL QNS,QCF,QMR,QAP,QCP,QRE,QSA, QPRNT
!
!AUTEUR    - C CHARETTE RPN  DEC 88
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
      include "oalib.cdk90"
!
!OBJET    - LIT LES CHAMPS DONT LES CLES SONT .T.
!         - CORRIGE LES COVARIANCES DES ERREURS DE PREVISION
!           SELON DES FACTEURS DETERMINES
!         - IMPRIME LES STATISTIQUES SI QPRNT = .T. ET
!           TOUTES LES CLES SONT AUSSI EGALES A .T.
!
!LANGAGE  - FORTRAN 77
!
!ARGUMENTS
!   E     - WGTA    - NOMBRE MOYEN DE RAPPORTS POUR LES STATISTIQUES
!                     AUTO-VARIANCES
!   E     - WGTC    - NOMBRE MOYEN DE RAPPORTS POUR LES COVARIANCES
!                     CROISEES
!   E     - QNS     - CLE POUR LECTURE DU CHAMP WEIGHT
!   S     - CFLVL   - COEFFICIENTS DES FONCTIONS HORIZ/NIV/ITEM/BANDE
!   E     - QCF     - CLE POUR LECTURE DU CHAMP CFLVL
!   S     - AVG     - MOYENNES ARITHMETIQUES DES ERREURS DE PREVISION
!                     /NIVEAU/BANDE/ITEM OU PAIRE D'ITEMS
!   E     - QMR     - CLE POUR LECTURE DU CHAMP AVG
!   S     - ACOV    - TABLEAU DES AUTOCOV DES ERREURS DE PREVISION
!   E     - QAP     - CLE POUR LECTURE DU CHAMP ACOV
!   S     - CCOV    - COVARIANCES - CROISEES DES ERREURS DE PREVISION
!   E     - QCP     - CLE POUR LECTURE DU CHAMP CCOV
!   S     - RAOBER  - ERREURS D'OBSERVATION DES RADIO - SONDES
!   E     - QRE     - CLE POUR LECTURE DU CHAMP RAOBER
!   S     - SATOBER - ERREURS D'OBSERVATION DES SATELLITES
!   E     - QSA     - CLE POUR LECTURE DU CHAMP SATOBER
!   E     - LISTNR  - LISTE DES NIVEAUX DE RESIDUS
!   E     - NLEVR   - NOMBRE DE NIVEAUX DE RESIDUS
!   E     - NLBAND  - NOMBRE DE BANDES
!   E     - NCONH   - NOMBRE DE CONSTANTES POUR LES FONCTIONS
!                     HORIZONTALES
!   E     - QPRNT   - CLES POUR ECRIRE LES STATS SUR UNITE 66
!   E     - ICOVS   - UNITE DU FICHIER SEQ A LIRE
!   S     - ISTAT   - INDICATEUR D'ERREUR
!*
!-----------------------------------------------------------------------
!
      INTEGER IDLAT, I, II, IT, ITT, J, JJ, K, LL
      INTEGER LAT, LAT1, LAT2, LEV, LEV1, N
      REAL    ROBSPR(MAXLEV),SOBSPR(MAXLEV)
      REAL    WK(MAXLEV)
      LOGICAL QPRNTIT
      CHARACTER *8 CNAME(ITEMS6)
!
      DATA CNAME / '  W-W  ','  Z-Z  ','  T-T  ' ,                                      &
                   '  D-D  ','  Z-T  ','  T-D  ' /
!
!-----------------------------------------------------------------------
!
      ISTAT=-1
      REWIND ICOVS
!
!_____SAUTER L'ENR NO.1
!
      READ(ICOVS)
!
      IF(QNS) THEN
        READ(ICOVS,END=500) WGTA
        READ(ICOVS,END=500) WGTC
      ELSE
        READ(ICOVS)
        READ(ICOVS)
      ENDIF
!
!_____CONSTANTES DES FONCTIONS HORIZONTALES POUR UU-GZ-TT-ES
!
      IF (QCF) THEN
        READ(ICOVS,END=500) (((CFLVL(I,J,K,1),I=1,NLEVR),J=1,NLBAND),                   &
                             K=1,NCONH)
!
!_____COPIER LES VALEURS POUR LA COMPOSANTE 'VV'
!
      DO 50 I=1,NLEVR
        DO 40 J=1,NLBAND
          DO 30 K=1,NCONH
            CFLVL(I,J,K,2) = CFLVL(I,J,K,1)
   30     CONTINUE
   40   CONTINUE
   50 CONTINUE
!
        READ(ICOVS,END=500) (((CFLVL(I,J,K,3),I=1,NLEVR),J=1,NLBAND),                   &
                             K=1,NCONH)
!
        READ(ICOVS,END=500) (((CFLVL(I,J,K,4),I=1,NLEVR),J=1,NLBAND),                   &
                             K=1,NCONH)
!
        READ(ICOVS,END=500) (((CFLVL(I,J,K,5),I=1,NLEVR),J=1,NLBAND),                   &
                             K=1,NCONH)
!
      ELSE
        READ(ICOVS)
        READ(ICOVS)
        READ(ICOVS)
        READ(ICOVS)
      ENDIF
!
      IF(QMR) READ(ICOVS,END=500) AVG
      IF(.NOT.QMR) READ(ICOVS)
!
      IF(QAP) READ(ICOVS,END=500) ACOV
      IF(.NOT.QAP) READ(ICOVS)
!
      IF(QRE) READ(ICOVS,END=500) RAOBER
      IF(.NOT.QRE) READ(ICOVS)
!
      IF(QCP) READ(ICOVS,END=500) CCOV
      IF(.NOT.QCP) READ(ICOVS)
!
      IF(QSA) READ(ICOVS,END=500) SATOBER
      IF(.NOT.QSA) READ(ICOVS)
!
      QPRNTIT=QPRNT.AND.QNS.AND.QCF.AND.QMR.AND.QAP                                     &
              .AND.QRE.AND.QCP.AND.QSA
      IF (QPRNTIT)  THEN
        IDLAT=180/NLBAND
        DO 120 IT = 1,ITEMS4      ! ITEMS
          WRITE (66,620) CNAME(IT)
          DO 110 LAT=1,NLBAND    ! BANDES
            LAT1=(LAT-1)*IDLAT
            LAT2= LAT*IDLAT
            WRITE (66,600) LAT1,LAT2
            WRITE(66,640)(LISTNR(I),I=1,NLEVR)
            I = 1
!
!___________NOMBRE DE STATIONS PAR ITEMS OU PAIRES D'ITEMS
!
            WRITE(66,*)' NUMBER OF STATIONS '
            DO 60  LEV = 1,NLEVR
              I = I + LEV - 1
              J = I + LEV - 1
              WRITE (66,615) LISTNR(LEV),(WGTA(II,LAT,IT),II=I,J)
   60       CONTINUE
            I = 1
!
!___________AUTOCOV DES ERREURS DE PREVISION
!
            WRITE(66,*)' FCST ERROR AUTO COVARIANCES '
            DO 70  LEV = 1,NLEVR
              I = I + LEV - 1
              J = I + LEV - 1
              ROBSPR(LEV) = RAOBER(J,LAT,IT)
              SOBSPR(LEV)=SATOBER(J,LAT,IT)
              WRITE (66,610) LISTNR(LEV),(ACOV(II,LAT,IT),II=I,J)
   70       CONTINUE
!
            I = 1
            WRITE(66,*) 'RAOB OBS ERROR VARIANCES'
            DO 80  LEV = 1,NLEVR
              I = I + LEV - 1
              J = I + LEV - 1
              WRITE (66,610) LISTNR(LEV),(RAOBER(II,LAT,IT),II=I,J)
   80       CONTINUE
!
!           WRITE (66,630) (ROBSPR(LL),LL=1,NLEVR)
            WRITE (66,631) (SOBSPR(LL),LL=1,NLEVR)
            IF (IT.EQ.1)THEN
              WRITE (66,634) (AVG(LEV,LAT,IT),LEV=1,NLEVR)
              WRITE (66,633) (AVG(LEV,LAT,IT+1),LEV=1,NLEVR)
            ELSE
              WRITE (66,635) (AVG(LEV,LAT,IT+1),LEV=1,NLEVR)
            ENDIF
!
            IF (IT .EQ. 1) THEN
              ITT = IT         ! UU
            ELSE
              ITT = IT+1       ! GZ-TT-ES
            ENDIF
            DO 100 N=1,NCONH
              DO 90 LL=1,NLEVR
                WK(LL) = CFLVL(LL,LAT,N,ITT) * 100000
   90         CONTINUE
              WRITE(66,660) (WK(LL),LL=1,NLEVR)
  100       CONTINUE
  110    CONTINUE
!
  120   CONTINUE
!
        IT = ITEMS4 + 1
        WRITE (66,620) CNAME(IT)
!
        DO 140 LAT = 1,NLBAND
          LAT1=(LAT-1)*IDLAT
          LAT2= LAT*IDLAT
          WRITE (66,600) LAT1,LAT2
          WRITE(66,640)(LISTNR(I),I=1,NLEVR)
!
!_________COV-CROISEES  Z-T
!
          WRITE(66,*)' NUMBER OF STATIONS '
!
          DO 130 LEV1 = 1,NLEVR
            II=(LEV1-1)*NLEVR+1
            JJ=II+NLEVR-1
            WRITE (66,615) LISTNR(LEV1),                                                &
                           (WGTC(LEV,LAT,ITEMS2-1),LEV=II,JJ)
  130     CONTINUE
!
          WRITE(66,*) ' FCST ERROR CROSS-COVARIANCES '
!
        DO 140 LEV1 = 1,NLEVR
          II=(LEV1-1)*NLEVR+1
          JJ=II+NLEVR-1
          WRITE (66,610) LISTNR(LEV1),(CCOV(LEV,LAT,ITEMS2-1),LEV=II,JJ)
  140   CONTINUE
!
        IT = IT + 1
        WRITE (66,620) CNAME(IT)
!
        DO 160 LAT=1,NLBAND
          LAT1=(LAT-1)*IDLAT
          LAT2= LAT*IDLAT
          WRITE (66,600) LAT1,LAT2
          WRITE(66,640)(LISTNR(I),I=1,NLEVR)
!
!_________COV-CROISEES  T-D
!
          WRITE(66,*) ' NUMBER OF STATIONS '
!
          DO 150 LEV1 = 1,NLEVR
            II=(LEV1-1)*NLEVR+1
            JJ=II+NLEVR-1
            WRITE (66,615) LISTNR(LEV1),(WGTC(LEV,LAT,ITEMS2),LEV=II,JJ)
  150     CONTINUE
!
          WRITE(66,*) ' FCST ERROR CROSS COVARIANCES '
!
        DO 160 LEV1 = 1,NLEVR
          II=(LEV1-1)*NLEVR+1
          JJ=II+NLEVR-1
          WRITE (66,610) LISTNR(LEV1),(CCOV(LEV,LAT,ITEMS2),LEV=II,JJ)
  160   CONTINUE
      ENDIF
!
  600 FORMAT('0COLATITUDE BAND',5X,I3,' - ',I3,5X,'DEGREES')
  610 FORMAT(' ',I7, 2X,21F6.1)
  615 FORMAT(' ',I7, 2X,21I6)
  620 FORMAT('1',A8,'STATISTICS AND COEFFICIENTS')
  630 FORMAT(' ','RAOB OBS ERROR VARIANCES'/5X,21F6.1)
  631 FORMAT(' ','SATEL OBS ERROR VARIANCES'/5X,21F6.1)
  634 FORMAT(' ','FORECAST BIAS ERROR'/04X,'U',5X,21F6.1)
  633 FORMAT(' ','FORECAST BIAS ERROR'/04X,'V',5X,21F6.1)
  635 FORMAT(' ','FORECAST BIAS ERROR'/5X,21F6.1)
  640 FORMAT('0  LEVEL',2X,21I6)
  650 FORMAT(//////////' COVARIANCE TABLES FROM DISK FILE',I10,                         &
             ' RECORDS HAVE BEEN READ')
  660 FORMAT(' ','COEFFICIENT FUNCT ATOCOV HORIONTAL * 100000'                          &
             /5X,21(1X,F5.0))
      RETURN
!
  500 ISTAT=0
!
      RETURN
      END
