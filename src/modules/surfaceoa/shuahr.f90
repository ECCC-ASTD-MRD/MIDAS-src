!**FONCTION SHUAHR  -  PASSAGE DE HU A HR
!
      FUNCTION SHUAHR(HU,TX,PX,LNPS,MODP,SWTT,SWPH)
      include "impnone.cdk90"
      REAL SHUAHR, HU, TX, PX, LNPS
      INTEGER MODP
      LOGICAL SWTT, SWPH
!
!Author
!          N. Brunet  (Jan91)
!
!Object
!          to return relative humidity(fraction) calculated from
!          specific humidity, temperature and pressure
!
!Arguments
!
!          - Input -
! HU       specific humidity in kg/kg
! TX       temperature or virtual temperature in Kelvins
! PX       see MODP
! LNPS     see MODP
! MODP     pressure mode(SI units only):
!          =0; pressure level in PX
!          =1; sigma level in PX and PS(surface pressure) in LNPS
!          =2; sigma level in PX and logarithm of sigma level in
!          LNPS
!          =3; all points of pressure in LNPS(NI,*) in Pascals
!          =4; sigma level in PX and logarithm of sigma level in
!          LNPS(in millibars unless using SI units)
!          =5; logarithm of pressure level in PX(in millibars unless
!          using SI units)
! SWTT     .TRUE. to pass TT for argument
!          .FALSE. to pass TV for argument
! SWPH     .TRUE. to consider water and ice phase
!          .FALSE. to consider water phase only
!
!
!IMPLICITES
!#include "consphy.cdk90"
!
!     COMMON CONTENANT LES CONSTANTES COMMUNES CMC-RPN LUES SUR
!     LE FICHIER 'CONSTES'.
!      VOIR DOCUMENTATION POUR SIGNIFICATION ET UNITES.
!      (ON UTILISE LE SYSTEME 'S.I.')
!
      REAL CPD, CPV, RGASD, RGASV, TRPL, TCDK, RAUW, EPS1, EPS2
      REAL DELTA, CAPPA, TGL, CONSOL, GRAV, RAYT, STEFAN, PI
      REAL OMEGA
      REAL KNAMS, STLO, KARMAN, RIC, CHLC, CHLF
      REAL T1S, T2S, AW, BW, AI, BI, SLP
      LOGICAL INIT
!
!*
!--------------------------------------------------------------------
      REAL TP, PN
!
!#include "dintern.cdk90"
!
      REAL TTT,PRS,QQQ,EEE,TVI,QST
      REAL FOEW,FODLE,FOQST,FODQS,FOEFQ,FOQFE,FOTVT,FOTTV,FOHR
      REAL FOEWA,FODLA,FOQSA,FODQA,FOHRA
!
!#include "fintern.cdk90"
!
!   DEFINITION DES FONCTIONS THERMODYNAMIQUES DE BASE
!   POUR LES CONSTANTES, UTILISER LE COMMON /CTESDYN/
!     NOTE: TOUTES LES FONCTIONS TRAVAILLENT AVEC LES UNITES S.I.
!           I.E. TTT EN DEG K, PRS EN PA, QQQ EN KG/KG
!          *** N. BRUNET - MAI 90 ***
!
!     FONCTION DE TENSION DE VAPEUR SATURANTE (TETENS) - EW OU EI SELON TT
      FOEW(TTT) = 610.78*EXP( AMIN1(SIGN(17.269,TTT-TRPL),SIGN                          &
       (21.875,TTT-TRPL))*ABS(TTT-TRPL)/(TTT-35.86+AMAX1(0.,SIGN                        &
       (28.2,TRPL-TTT))))
!
!     FONCTION CALCULANT LA DERIVEE SELON T DE  LN EW (OU LN EI)
      FODLE(TTT)=(4097.93+AMAX1(0.,SIGN(1709.88,TRPL-TTT)))                             &
       /((TTT-35.86+AMAX1(0.,SIGN(28.2,TRPL-TTT)))*(TTT-35.86+AMAX1(0.                  &
       ,SIGN(28.2,TRPL-TTT))))
!
!     FONCTION CALCULANT L'HUMIDITE SPECIFIQUE SATURANTE (QSAT)
      FOQST(TTT,PRS)=EPS1/(PRS/FOEW(TTT)-EPS2)
!
!     FONCTION CALCULANT LA DERIVEE DE QSAT SELON T
      FODQS(QST,TTT)=QST*(1.+DELTA*QST)*FODLE(TTT)
!     QST EST LA SORTIE DE FOQST
!
!     FONCTION CALCULANT TENSION VAP (EEE) FN DE HUM SP (QQQ) ET PRS
      FOEFQ(QQQ,PRS) = (QQQ*PRS) / (EPS1 + EPS2*QQQ)
!
!      FONCTION CALCULANT HUM SP (QQQ) DE TENS. VAP (EEE) ET PRES (PRS)
      FOQFE(EEE,PRS) = EPS1*EEE / (PRS-EPS2*EEE)
!
!      FONCTION CALCULANT TEMP VIRT. (TVI) DE TEMP (TTT) ET HUM SP (QQQ)
      FOTVT(TTT,QQQ) = TTT * (1.0 + DELTA*QQQ)
!
!      FONCTION CALCULANT TTT DE TEMP VIRT. (TVI) ET HUM SP (QQQ)
      FOTTV(TVI,QQQ) = TVI / (1.0 + DELTA*QQQ)
!
!      FONCTION CALCULANT HUM REL DE HUM SP (QQQ), TEMP (TTT) ET PRES (PRS)
!      HR = E/ESAT
       FOHR(QQQ,TTT,PRS) = FOEFQ(QQQ,PRS) / FOEW(TTT)
!
!     LES 5 FONCTIONS SUIVANTES SONT VALIDES DANS LE CONTEXTE OU ON
!     NE DESIRE PAS TENIR COMPTE DE LA PHASE GLACE DANS LES CALCULS
!     DE SATURATION.
!   FONCTION DE VAPEUR SATURANTE (TETENS)
      FOEWA(TTT)=610.78*EXP(17.269*(TTT-TRPL)/(TTT-35.86))
!   FONCTION CALCULANT LA DERIVEE SELON T DE LN EW
      FODLA(TTT)=17.269*(TRPL-35.86)/(TTT-35.86)**2
!   FONCTION CALCULANT L'HUMIDITE SPECIFIQUE SATURANTE
      FOQSA(TTT,PRS)=EPS1/(PRS/FOEWA(TTT)-EPS2)
!   FONCTION CALCULANT LA DERIVEE DE QSAT SELON T
      FODQA(QST,TTT)=QST*(1.+DELTA*QST)*FODLA(TTT)
!   FONCTION CALCULANT L'HUMIDITE RELATIVE
      FOHRA(QQQ,TTT,PRS)=FOEFQ(QQQ,PRS)/FOEWA(TTT)
!
!--------------------------------------------------------------------
!   set constant RGASD/RGASV and 1 minus this quantity
      data EPS1 / 0.6219800221014 /
      data EPS2 / 0.3780199778986 /
!   set triple point of h2o
      data TRPL / 0.273160000E+03 /
!   set  1/EPS1 - 1
      data DELTA / 0.6077686814144 /
!
!
!#include "modpr1.cdk90"
      IF(MODP.EQ.0)THEN
         PN = PX
      ELSE IF(MODP.EQ.1)THEN
         PN = PX * LNPS
      ELSE IF(MODP.EQ.2)THEN
         PN = EXP(PX + LNPS)
      ELSE IF(MODP.EQ.3)THEN
         PN = LNPS
      ELSE IF(MODP.EQ.4)THEN
         PN = EXP(PX + LNPS) * 100.
      ELSE IF(MODP.EQ.5)THEN
         PN = EXP(PX) * 100.
      ELSE
         PRINT *,'***** MAUVAISE SPECIFICATION DE MODP ****'
         STOP
      END IF
!#include "modtp1.cdk90"
      IF(SWTT)THEN
         TP = TX
      ELSE
         TP = FOTTV(TX,HU)
      END IF
      IF(SWPH)THEN
         SHUAHR = FOHR(HU,TP,PN)
      ELSE
         SHUAHR = FOHRA(HU,TP,PN)
      END IF
!
      RETURN
      END
