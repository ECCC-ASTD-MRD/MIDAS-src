       real function scint2z (xlat,xlon,v,x,Y,NI,NJ)
!
      IMPLICIT NONE
!
      INTEGER NI,NJ
      REAL    XLAT,XLON
      REAL    X(NI)
      REAL    Y(NJ)
      REAL    V(NI,NJ)
!
!AUTEUR   - C. CHOUINARD  C. THIBEAULT   MARS 88
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!LANGAGE  - FORTRAN
 
!
!ARGUMENTS
!    I    - XLAT  - LATITUDE DU POINT VISE
!    I    - XLON  - LONGITUDE DU POINT VISE
!    I    - V     - CHAMP SOURCE SUR LA GRILLE VARIABLE
!    I    - X     - VECTEUR DES POSITIONS X DE LA GRILLE
!    I    - Y     - VECTEUR DES POSITIONS Y DE LA GRILLE
!    I    - NI    - NOMBRE DE POINTS DANS LA DIRECTION X
!    I    - NJ    - NOMBRE DE POINTS DANS LA DIRECTION Y
!
!IMPLICITES
 
            INTEGER N2G
            PARAMETER (N2G=22)
            REAL            CHAMP(N2G)
            INTEGER         NIS,NJS,DUM1,DUM2,NILA,NJLA,DUM3,MLEFT,MBOT
            REAL            XL,YL,DXLA,DYLA,X0,Y0,X0LA,Y0LA
            REAL            DGRW,R1,R2,S1,S2
            COMMON /SCT12Z/ NIS,NJS,DUM1,DUM2,NILA,NJLA,DUM3,MLEFT,                     &
                            MBOT,XL,YL,DXLA,DYLA,X0,Y0,X0LA,Y0LA,                       &
                            DGRW,R1,R2,S1,S2
!
!MODULES  -
            EXTERNAL XYFLL
!*
!-----------------------------------------------------------------------
!
      INTEGER I1,I2,J1,J2,NI2,NJ2,NK2,NIX,NJX,NKX,NIY,NJY,NKY
      INTEGER I,J,LHNX,LHNY,LX,LY,MX,MY
      REAL    LEFT,RIGHT,TOP,CENTREX,CENTREY,ISTAR,JSTAR
      REAL    ROUNDUP,RHLAX,RHLAY,R1FX,R1FY,R2FX,R2FY,R1LX,R1LY
      REAL    R2LX,R2LY,XMP1,YMP1,XMPL,YMPL
      REAL    BOTT,HXP,HX0,HX1,HX2,HX3,HYP,HY0,HY1,HY2,HY3
      REAL    QX,QY,XI,XPT,XU,XX,X1,X2,YI,YPT,YU,YY,Y1,Y2
      REAL    VAL(4)
      REAL    CVMGT
      EXTERNAL    CVMGT
!
!
!_____FONCTIONS ASF POUR CALCUL DES VOISINS EN I,J( DE R. BENOIT)
!
      write(6,777)
 777  format('executing scint2z.')
      LEFT(XI)   =MX+1-R1LX*ALOG(1.+MAX(0.,XMP1-XI)*R1FX)
      RIGHT(XI)  =MX+LX+R2LX*ALOG(1.+MAX(0.,XI-XMPL)*R2FX)
      CENTREX(XI)=MX+1+RHLAX*(XI-XMP1)
      ISTAR(XI)  =CVMGT(LEFT(XI),0.,XI.LT.XMP1)                                         &
                  +CVMGT(CENTREX(XI),0.,XI.GE.XMP1.AND.XI.LE.XMPL)                      &
                  +CVMGT(RIGHT(XI),0.,XI.GT.XMPL)
      LHNX(XI)   =INT(ISTAR(XI)*ROUNDUP)
!
      BOTT(YI)   =MY+1-R1LY*ALOG(1.+MAX(0.,YMP1-YI)*R1FY)
      TOP(YI)    =MY+LY+R2LY*ALOG(1.+MAX(0.,YI-YMPL)*R2FY)
      CENTREY(YI)=MY+1+RHLAY*(YI-YMP1)
      JSTAR(YI)  =CVMGT(BOTT(YI),0.,YI.LT.YMP1)                                         &
                  +CVMGT(CENTREY(YI),0.,YI.GE.YMP1.AND.YI.LE.YMPL)                      &
                  +CVMGT(TOP(YI),0.,YI.GT.YMPL)
      LHNY(YI)   =INT(JSTAR(YI)*ROUNDUP)
!
!_____CUBIQUES DE LAGRANGE
!
      HX0(I,XX) =(XX-X(I+1))*(XX-X(I+2))*(XX-X(I+3))
      HX1(I,XX) =(XX-X(I))*(XX-X(I+2))*(XX-X(I+3))
      HX2(I,XX) =(XX-X(I))*(XX-X(I+1))*(XX-X(I+3))
      HX3(I,XX) =(XX-X(I))*(XX-X(I+1))*(XX-X(I+2))
      HXP(I,XX) =HX0(I,XX)+HX1(I,XX)+HX2(I,XX)+HX3(I,XX)
      QX(I,J,XU)=V(I,J)*HX0(I,XU)/HXP(I,X(I))                                           &
                 +V(I+1,J)*HX1(I,XU)/HXP(I,X(I+1))                                      &
                 +V(I+2,J)*HX2(I,XU)/HXP(I,X(I+2))                                      &
                 +V(I+3,J)*HX3(I,XU)/HXP(I,X(I+3))
!
      HY0(I,YY) =(YY-Y(I+1))*(YY-Y(I+2))*(YY-Y(I+3))
      HY1(I,YY) =(YY-Y(I))*(YY-Y(I+2))*(YY-Y(I+3))
      HY2(I,YY) =(YY-Y(I))*(YY-Y(I+1))*(YY-Y(I+3))
      HY3(I,YY) =(YY-Y(I))*(YY-Y(I+1))*(YY-Y(I+2))
      HYP(I,YY) =HY0(I,YY)+HY1(I,YY)+HY2(I,YY)+HY3(I,YY)
      QY(J,YU)  =VAL(1)*HY0(J,YU)/HYP(J,Y(J))                                           &
                 +VAL(2)*HY1(J,YU)/HYP(J,Y(J+1))                                        &
                 +VAL(3)*HY2(J,YU)/HYP(J,Y(J+2))                                        &
                 +VAL(4)*HY3(J,YU)/HYP(J,Y(J+3))
!
      ROUNDUP=2.**(-46)
      ROUNDUP=1+ROUNDUP
!     WRITE(6,*)' SCINT2Z-X ',X
!     WRITE(6,*)' SCINT2X-Y ',Y
!     WRITE(6,*)' SCINT2Z-ROUNDUP ',ROUNDUP
!     WRITE(6,603) NIS,NJS,DUM1,DUM2,NILA,NJLA,DUM3,MLEFT,MBOT
  603 FORMAT(' NIS-NJS-DUM1-DUM2-NILA-NJLA-DUM3-MLEFT-MBOT ',                           &
        9I10)
!     WRITE(6,*)' XL-YL-DXLA-DYLA-X0-Y0-X0LA-Y0LA-DGRW-R1-R2-S1-S2 ',
!    1          XL,YL,DXLA,DYLA,X0,Y0,X0LA,Y0LA,DGRW,R1,R2,S1,S2
!
      MX   =MLEFT
      MY   =MBOT
      LX   =NILA
      LY   =NJLA
      XMP1 =X(MLEFT+1)
      XMPL =X(MLEFT+NILA)
      YMP1 =Y(MBOT+1)
      YMPL =Y(MBOT+NJLA)
      RHLAX=1./DXLA
      RHLAY=1./DYLA
      R1FX =(R1-1.)/(DXLA*R1)
      R1FY =(S1-1.)/(DYLA*S1)
      R2FX =(R2-1.)/(DXLA*R2)
      R2FY =(S2-1.)/(DYLA*S2)
      R1LX =1/ALOG(R1)
      R2LX =1/ALOG(R2)
      R1LY =1/ALOG(S1)
      R2LY =1/ALOG(S2)
!     WRITE(6,*)' SCINT2Z-R1FX-R1FY-R2FX-R2FY-R1LX-R2LX-R1LY-R2LY ',
!    1                  R1FX,R1FY,R2FX,R2FY,R1LX,R2LX,R1LY,R2LY
!
!_____ON CALCULE LA POSITION X,Y EN KILOMETRES
!     ON S'ASSURE QU'ON RESTE A L'INTERIEUR DE LA GRILLE
!
!     WRITE(6,*)' SCINT2Z-X ',X
!     WRITE(6,*)' SCINT2Z-Y ',Y
      CALL XYFLL(XPT,YPT,XLAT,XLON,1000.,DGRW,1)
!     WRITE(6,*)' SCINT2-XPT-YPT-XLAT-XLON ',XPT,YPT,XLAT,XLON
      IF(XPT.GE.X(1).AND.XPT.LE.X(NI).AND.                                              &
         YPT.GE.Y(1).AND.YPT.LE.Y(NJ) ) THEN
!
!_______ON TROUVE LE I1, J1 DU STENCIL CENTRE SUR XPT, YPT.
!
        J2=LHNY(YPT)
!       WRITE(6,*)' SCINT2Z-J2 ',J2
        J1=MAX(J2-3+MIN(NJ-J2,2),1)
!       WRITE(6,*)' SCINT2Z-J1 ',J1
        I2=LHNX(XPT)
!       WRITE(6,*)' SCINT2Z-I2 ',I2
        I1=MAX(I2-3+MIN(NI-I2,2),1)
!       WRITE(6,*)' SCINT2Z-I1 ',I1
!
!_______STENCIL 4X4 COMMENCE A I1,J1
!
        VAL(1) =QX(I1,J1,XPT)
!       WRITE(6,*)' SCINT2Z-VAL1 ',VAL(1)
        VAL(2) =QX(I1,J1+1,XPT)
!       WRITE(6,*)' SCINT2Z-VAL2 ',VAL(2)
        VAL(3) =QX(I1,J1+2,XPT)
!       WRITE(6,*)' SCINT2Z-VAL3 ',VAL(3)
        VAL(4) =QX(I1,J1+3,XPT)
!       WRITE(6,*)' SCINT2Z-VAL4 ',VAL(4)
        SCINT2Z=QY(J1,YPT)
!       WRITE(6,*)' SCINT2 ',SCINT2Z
      ELSE
         WRITE(6,*)'SCINT2Z...FENETRE DEBORDE DOMAINE OU NULLE...'
         WRITE(6,*)'XPT,YPT,X(1),X(NI),Y(1),Y(NJ) ',                                    &
                  XPT,YPT,X(1),X(NI),Y(1),Y(NJ)
         STOP 'SCINT2Z'
      ENDIF
!
      RETURN
      END
