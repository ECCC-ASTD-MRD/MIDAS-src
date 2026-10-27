!
!**S/P ANAL2D - CALCULATE RESIDUAL AND ERROR USING OPTIMUM INTERPOLATION
!
      SUBROUTINE ANAL2D(PRES,ESQ,C,V,COVS,RANVAR,SCALE,ADATA,                           &
                        BFLAGS,CITANL,REJC,IPASS,NNEAR,ITEM1,LEV,                       &
                        NLEV,XLAT,I0,ALPHA,CGRTMIN,QSUPCOL)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER IPASS,ITEM1,I0,LEV,NLEV,NNEAR
      INTEGER BFLAGS(2,NLEV,NNEAR)
      REAL    ALPHA,ESQ,PRES,XLAT
      REAL    ADATA(NLEV,ITEMS,NNEAR)
      REAL    C(ITEMS,MAXLEV),V(ITEMS,ITEMS,MAXLEV)
      REAL    COVS(NNEAR,NLEV,3)
      REAL    RANVAR(NLEV,ITEMS,NNEAR)
      REAL    REJC(ITEMS)
      REAL    SCALE(NLEV,ITEMS,NNEAR)
      COMMON  /IPRNT/ IPRNT
      LOGICAL IPRNT,QSUPCOL
      CHARACTER *4 CITANL(ITEMS)
      CHARACTER *1 CGRTMIN
!
!AUTHOR   - M. VALIN  NOV 89 (VARIANTE DE ANAL2D)
!
!REVISION 001 - C.CHARETTE OCT.86 (ANAL2D)
!               NOMBRE VARIABLE DE PREDICTEURS
!
!REVISION 002 - B.BRASNETT DEC 88 (ANAL2D)
!               CHANGEMENT DU NOM DES VARIABLES ASSOCIEES AUX STATS.
!
!REVISION 003 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!    O    - PRES   - RESIDUAL CALCULATED FROM SURROUNDING REPORTS
!    O    - ESQ    - INTERPOLATION ERROR SQUARED
!    E    - C      - SCALE OF THE PREDICTION ERROR HORIZONTAL FUNCTIONS
!    E    - V      - VARIANCE OF THE PREDICTION ERROR /ITEM/LEVEL
!    I    - COVS   - PREDICTION ERROR COVARIANCES BETWEEN POINT BEING
!                    ANALYSED AND THE NEIGHBORS /ITEM/LEVEL
!    I    - RANVAR - IF (VTERP = .F.) = OBSERVATION ERROR
!                    IF (VTERP = .T.) = 0.
!    I    - SCALE  - IF (VTERP = .F.) = 1.0
!                    IF (VTERP = .T.) 1. - (RELATIVE ERROR OF
!                               INTERPOLATION OF VERTICAL ANALYSIS STEP)
!    I    - ADATA  - RESIDUAL DATA
!    I    - BFLAGS - FLAGS
!    I    - CITANL - LIST OF THE ITEMS TO BE ANALYSED
!    I    - REJC   - MAXIMUM VALUE ALLOWED FOR A RESIDUAL TO BE
!                    CONSIDERED AS A NEIGHBOR
!    I    - IPASS  - = 1, PASS 1 OACHK
!                    = 2, PASS 2 OACHK
!                    = 3, OAHOR
!    I    - NNEAR  - NUMBER OF NEIGHBOURS
!    I    - ITEM1  - ITEM BEING ANALYSED
!    I    - LEV    - LEVEL NUMBER
!    I    - NLEV   - NUMBER OF LEVELS
!    I    - XLAT   - LATITUDE OF THE POINT TO BE ANALYSED
!    I    - I0     - INDEX OF FIRST NEIGBOR
!    I    - ALPHA  - CONSTANT USED IN THE CORRELATION FUNCTIONS
!                    (USED IN COVAR1)
!    I    - QSUPCOL- SUPRESSES THE USE OF CO-LOCATED DATA AS PREDICTORS
!                    IN THE COMPUTATION OF AN ANALYSED VALUE AT A
!                    STATION LOCATION
!
!MODULES  -
            INTEGER  ISMIN
            EXTERNAL COVAR1, ISMIN, STP
!*
!-----------------------------------------------------------------------
!
!
      include "dxdyrsq.cdk90"
      INTEGER    MAXPRED, MPDIM
      PARAMETER (MAXPRED=48)
      PARAMETER (MPDIM=MAXPRED*(MAXPRED-1)/2)
      INTEGER LS(MPDIM), L2(MPDIM), J0
      INTEGER ITM2(MAXPRED)
      REAL    A(MAXPRED,MAXPRED), BB(MAXPRED), BX(MAXPRED)
      REAL    CORLN(MAXPRED), COV(MAXPRED)
      REAL    DNOM2(MAXPRED), R(MAXPRED), SIG2(MAXPRED)
      REAL    XD(MPDIM), YD(MPDIM), COV0(MPDIM) , ED(MPDIM)
      LOGICAL QPASS1,QPASS2,REJCTD
      LOGICAL COND1,COND2,COND3,COND4,COND5
      include "itmdecl.cdk90"
      include "bitdecl.cdk90"
!
      INTEGER BFLG,BFLGI,I,IDTYP,IT,ITEM2,IWORST,J
      INTEGER NCNT,NITSCAN,NUMPRED
      INTEGER ITBL(3,ITEMS), ISTN(MAXPRED)
      REAL    DENOM1, REI, GMPBAR,  RANVAR1, SCALE1, SIG, SIG1
      REAL    WORST, SCL, RNV
      REAL    XCOV(3,MAXNEIG), XDNOM2(3,MAXNEIG), XCORLN(3,MAXNEIG)
!
      DATA ITBL/                                                                        &
                1,  2,  3,                                                              &
                1,  2,  3,                                                              &
                1,  2,  3,                                                              &
                1,  2,  4,                                                              &
                5,  5,  5/
!
!_____INITIALISATION
!
!#if defined (dbug2)
!      IF (IPRNT) THEN
!        WRITE(6,701) ((V(I,J,LEV),I=1,5),J=1,5)
! 701    FORMAT(' ANAL-V ',5E12.5)
!        WRITE(6,702) (C(I,LEV),I=1,5)
! 702    FORMAT(' ANAL-C ',5E12.5)
!      ENDIF
!#endif
      ESQ     = V(ITEM1,ITEM1,LEV)
      PRES    = 0.0
      QPASS1  = IPASS .EQ. 1
      QPASS2  = IPASS .EQ. 2
!
!_____IF MAXPRED IS LARGER THAN 16,
!                   1. USE ONLY 16 PREDICTORS FOR ALL ITEMS IN OACHK
!                   2. USE ONLY 16 PREDICTORS FOR ITEMH IN OAHOR
!                   3. USE MAXPRED PREDICTORS FOR THE OTHER ITEMS
!                      IN OAHOR
!     IF MAXPRED IS LESS THAN 16, USE MAXPRED PREDICTORS EVERYWHERE
!
      IF (CITANL(ITEMT) .EQ. 'TM' .OR. CITANL(ITEMT) .EQ. 'BIAS') THEN
        NUMPRED = MIN0(MAXPRED,48)
      ELSE
        NUMPRED = MIN0(MAXPRED,24)
      ENDIF
!
!_____PASS 3 IS HORIZONTAL ANALYSIS (OAHOR)
!
      IF (IPASS .NE. 3) THEN
        RANVAR1 = RANVAR(LEV,ITEM1,1)
        SCALE1  = SCALE(LEV,ITEM1,1)
        IF (CITANL(ITEMT) .EQ. 'TM' .OR. CITANL(ITEMT) .EQ. 'BIAS') THEN
          IF (CITANL(ITEMT) .EQ. 'BIAS') THEN
            NUMPRED = MIN0(MAXPRED,48)
          ELSE
            NUMPRED = MIN0(MAXPRED,24)
          ENDIF
        ELSE
          NUMPRED = MIN0(MAXPRED,16)
        ENDIF
      ELSE
        RANVAR1 = 0.
        SCALE1  = 1.
      ENDIF
!
      IF (ITEM1.EQ.ITEMH) THEN
        NITSCAN = 1
        NUMPRED = MIN0(MAXPRED,16)
      ELSE
        NITSCAN = 3
      ENDIF
!
      DENOM1 = ESQ*SCALE1+RANVAR1
      SIG1   = SQRT(DENOM1)
      SIG    = 1. / SIG1
!
!
!#if defined (dbug2)
!      IF (IPRNT) THEN
!        WRITE(6,703) ESQ,RANVAR1,SCALE1,DENOM1,SIG
! 703    FORMAT('ANAL2D ESQ=',e10.3,', RANVAR1=',e10.3,', SCAL1=',e10.3, &
!               ', DNOM1=',e10.3,', SIG=',e10.3)
!        WRITE(6,704)LIST(1),X(1),Y(1),DX(1),DY(1)
! 704    FORMAT('ANAL2D LIST=',i6,', X=',e12.5,', Y=',e12.5,', DX=',     &
!               e12.5,', DY=',e12.5)
!      ENDIF
!#endif
      IWORST = 1
      NCNT   = 1
      WORST  = 0.0
!
      ITLoop: DO IT=1,NITSCAN
         ITEM2 = ITBL(IT,ITEM1)
         DO I=I0,NNEAR
            XCOV(IT,I)  = 0.
            XDNOM2(IT,I)= 1.
            XCORLN(IT,I)= 0.
          end DO
!
!________ENSURE ANALYSES OF TS, TM AND BIAS ARE UNIVARIATE
!
         IF ((CITANL(ITEMT) .EQ. 'TS' .OR. CITANL(ITEMT) .EQ. 'TM' .OR.                 &
              CITANL(ITEMT) .EQ. 'BIAS' .OR. CITANL(ITEMT) .EQ. 'TT2M')                 &
              .AND. ITEM1 .EQ. ITEMT .AND. ITEM2 .NE. ITEMT) cycle ITLoop
         DO I=I0,NNEAR
            BFLG  = BFLAGS(1,LEV,I)
            IDTYP = IBITS(BFLG,0,6)
!#if defined (dbug2)
!            IF (IPRNT .AND. IT.EQ.1) THEN
!              WRITE(6,710) I,BFLG ,LIST(I),X(I),Y(I)
!  710         FORMAT(' NEIGHBOUR #',I2,', BFLG=',O16,', LIST=',I6,    &
!                     ', X=',F9.3,', Y=',F9.3)
!            ENDIF
!#endif
            BFLGI =  IBITS(BFLAGS(2,LEV,I),7*MAX0(0,(ITEM2-2)),7)
!            write(6,777) i,bflg,idtyp,bflgi,adata(lev,item2,i)
! 777        format('for i=',i2,', bflg=',i12,', idtyp=',i3,', bflgi=',i12,', adata=',f12.4)
!
            COND1 = IDTYP.LT.1 .OR. IDTYP.GE.MAXIDTP
!
            COND2 = ABS(ADATA(LEV,ITEM2,I)) .GT. REJC(ITEM2)                            &
                    .AND. IDTYP .NE. 10                                                 &
                    .AND. IDTYP .NE. 11
!
            COND3 = IAND(BFLGI,BVTERP)    .EQ. 0 .AND.                                  &
                     (IAND(BFLGI,BOMITED) .NE. 0 .OR.                                   &
                      (.NOT.QPASS1 .AND.                                                &
                       IAND(BFLGI,BREJITM+BVREJEC) .NE. 0))
!
            COND4 = QPASS2 .AND. IAND(BFLGI,BHREACC) .NE. 0
!
            IF (QSUPCOL) THEN
              COND5 = DX(I) .EQ. 0. .AND. DY(I) .EQ. 0.
            ELSE
              COND5 = .FALSE.
            ENDIF
            REJCTD = COND1 .OR. COND2 .OR. COND3 .OR. COND4 .OR. COND5
!
!
!#if defined (dbug2)
!            IF (IPRNT .AND. IT.EQ.1) THEN
!              WRITE(6,705)IDTYP,NITSCAN
! 705          FORMAT('ANAL2D IDTYP=',i4,', NITSCAN=',i5)
!            ENDIF
!#endif
            IF(REJCTD) THEN
              SCL         = 0.0
              RNV         = 1.0
            ELSE
              SCL         = SCALE(LEV,ITEM2,I)
              RNV         = RANVAR(LEV,ITEM2,I)
            ENDIF
            XCOV(IT,I)  = COVS(I,LEV,IT)*SCALE1*SCL
            XDNOM2(IT,I)= V(ITEM2,ITEM2,LEV)*SCL + RNV
            XCORLN(IT,I)= XCOV(IT,I)*XCOV(IT,I)/(DENOM1*XDNOM2(IT,I))
          end DO ! I
        end DO ITLoop
!
      DO I=I0,NNEAR
        DO IT=1,NITSCAN
!           if (itbl(it,item2) .eq. item2) WRITE(6,798)ITEM2,  &
!                                          ADATA(LEV,ITEM2,I), &
!                   REJC(ITEM2),XCOV(IT,I),XCORLN(IT,I),XDNOM2(IT,I)
! 798       FORMAT(' ITEM2=',I1,', ADATA=',F8.2,', REJC=',F9.2,', COV=', &
!                  F9.4,', COR=',F5.3,', XDNOM2=',f9.4)
         IF (WORST .LT. XCORLN(IT,I)) THEN
            COV(IWORST)   = XCOV(IT,I)
            DNOM2(IWORST) = XDNOM2(IT,I)
            ISTN(IWORST)  = I
            CORLN(IWORST) = XCORLN(IT,I)
            ITM2(IWORST)  = ITBL(IT,ITEM1)
!#if defined (dbug2)
!            IF (IPRNT) THEN
!              WRITE(6,706) IWORST,I,LEV,IT,ITEM2
! 706          FORMAT('ANAL2D PRED=',i6,', VOISIN=',i6,', LEV=',i6,   &
!                     ', IT=',i1,', ITEM2=',i1)
!            ENDIF
!#endif
!
            NCNT   = NCNT + 1
            IF (NCNT .LE. NUMPRED) THEN
               IWORST = IWORST+1
            ELSE
               IWORST = ISMIN(NUMPRED,CORLN,1)
               WORST  = CORLN(IWORST)
            ENDIF
         ENDIF
       end DO ! IT
     end DO ! I
     NCNT = MIN0(NCNT-1,NUMPRED)
!
      DO I=1,NCNT
        SIG2(I) = 1.0 / SQRT(DNOM2(I))
        BB(I)   = COV(I)*SIG*SIG2(I)
        BX(I)   = BB(I)
        R(I)    = 0.0
      end DO
!#if defined (dbug2)
!      IF (IPRNT) THEN
!        WRITE(6,707) LEV,ITEM1,NCNT,NITSCAN,NNEAR
! 707    FORMAT('ANAL2D-LEV=',i2,', ITEM1=',i1,', NCNT=',i6,   &
!                    ', NITSCAN=',i1,', NNEAR=',i3)
!      ENDIF
!#endif
      IF (NCNT .GT. 1) THEN
        DO IT=1,NITSCAN
          J0    = 0
          ITEM2 = ITBL(IT,ITEM1)
          DO J=1,NCNT-1
            IF(ITEM2.EQ.ITM2(J)) THEN
              DO I=J+1,NCNT
                LS(J0+I-J) = I + (J-1)*MAXPRED
                L2(J0+I-J) = ITM2(I)
                GMPBAR     = 1. / ((GMS(ISTN(I))+GMS(ISTN(J)))*0.5)
                XD(J0+I-J) = (X(ISTN(J))-X(ISTN(I)))*GMPBAR
                YD(J0+I-J) = (Y(ISTN(J))-Y(ISTN(I)))*GMPBAR
                ED(J0+I-J) = ELEV(ISTN(J))-ELEV(ISTN(I))
!#if defined (dbug2)
!                IF (IPRNT) THEN
!                  WRITE(6,708) J,I,LIST(ISTN(J)),LIST(ISTN(I)),                    &
!                  XD(J0+I-J),YD(J0+I-J),ITM2(J),ITM2(I)
! 708              FORMAT('ANAL2D J=',i2,', I=',i2,', ISTNJ=',i5,   &
!                         ', ISTNI=',i5,', XD=',e12.5,', YD=',e12.5,       &
!                         ', ITM2J=',i1,', ITM2I=',i1)
!                  WRITE(6,709)SCALE(LEV,ITM2(I),ISTN(I)),                    &
!                              SCALE(LEV,ITM2(J),ISTN(J))
! 709              FORMAT('ANAL2D SCALEI=',e12.5,', SCALEJ=',e12.5)
!                ENDIF
!#endif
              end DO ! I
              J0 = J0 + NCNT - J
            ENDIF
          end DO ! J
          IF(J0.GT.0) THEN
            CALL COVAR1(COV0,C,V,XD,YD,L2,J0,ITEM2,LEV,ITEM1,ALPHA,                     &
                        CITANL,ED,CGRTMIN)
            DO I=1,J0
              A(LS(I),1) = COV0(I)
            end DO
          ENDIF
        end DO
        DO J=1,NCNT-1
!DIR$ IVDEP
          DO I=J+1,NCNT
            A(I,J) = A(I,J)*SCALE(LEV,ITM2(I),ISTN(I))*SIG2(I)                            &
                           *SCALE(LEV,ITM2(J),ISTN(J))*SIG2(J)
            A(J,I) = A(I,J)
          end DO
        end DO
        DO I=1,NCNT
          A(I,I) = 1.0
        end DO
!#if defined (dbug2)
!        IF (IPRNT) THEN
!          WRITE(6,700)((A(I,J),I=1,NCNT),J=1,NCNT)
!  700     FORMAT(' ANAL-A ',8E15.8)
!          WRITE(6,*)' ANAL2D-BB ',(BB(I),I=1,NCNT)
!          WRITE(6,*)' ANAL2D-BX ',(BX(I),I=1,NCNT)
!          WRITE(6,*)' ANAL2D-R ',(R(I),I=1,NCNT)
!        ENDIF
!#endif
!#if defined (dbug2)
!        IF(IPRNT)WRITE(6,*)' ANAL-NUMPRD-MAXPD ',NUMPRED,MAXPRED
!#endif
!
!    Call STP to solve matrix problem (Eqn. 8 in Lorenc, MWR 1981)
!
!    A    - LHS Matrix
!    BB   - RHS Vector
!    BX   - First guess vector on input,
!           vector of normalized weights on output
!    NCNT - Order
!    R    - Residual Vector
!    MAXPRED - Dimension of Arrays
!
        CALL STP(A,BB,BX,NCNT,R,MAXPRED)
      ENDIF
!#if defined (dbug2)
!      IF (IPRNT) THEN
!        WRITE(6,*)' ANAL2D-BB ',(BB(I),I=1,NCNT)
!        WRITE(6,*)' ANAL2D-BX ',(BX(I),I=1,NCNT)
!        WRITE(6,*)' ANAL2D-R ',(R(I),I=1,NCNT)
!      ENDIF
!#endif
!
!_____CALCULATE RESIDUAL AND ERROR
!     MULTIPLY THE COMPUTED WEIGHTS BY THE STANDARD ERROR OF
!     THE BACKGROUND AT THE GRIDPOINT AND DIVIDE BY THE STANDARD ERROR
!     OF THE BACKGROUND AT THE OBSERVATION LOCATION (SIG1*SIG2)
!
      REI = 1.
      DO I=1,NCNT
        REI   = REI - BX(I) * (BB(I)+R(I))
        BX(I) = BX(I) * (SIG1*SIG2(I))
        PRES  = PRES + BX(I) * ADATA(LEV,ITM2(I),ISTN(I))
!#if defined (dbug2)
!      IF (IPRNT) THEN
!        WRITE(6,*)' ANAL2D-REI-SIG1-SIG2-BX-ADATA-PRES ',          &
!               REI,SIG1,SIG2(I),BX(I),ADATA(LEV,ITM2(I),ISTN(I)),PRES
!      ENDIF
!#endif

      end DO
!
      ESQ = ESQ * REI
!
      RETURN
      END
