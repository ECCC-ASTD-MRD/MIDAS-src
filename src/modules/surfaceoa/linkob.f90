      subroutine linkob(BOBS,BRES,MOT15,BCOORD,NOEMAJ,LSTREP,LSTTYP,                    &
                        LVRES,NLEV,WIDTKM,CMOT3,NUMREP,IDLTLO,                          &
                        DGRW,D60KM,PI,PJ,NREPTOT)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER NLEV,NREPTOT,NUMREP
      INTEGER BCOORD(3,5,NREPTOT), NOEMAJ(NMAJ*NMAJ,3,3)
      INTEGER BOBS(12,*),BRES(12,*)
      INTEGER LSTREP(MAXIDTP,ITEMS,MAXLEV), LSTTYP(MAXIDTP)
      INTEGER LVRES(MAXLEV)
      INTEGER IDLTLO(4,NREPTOT),MOT15(NREPTOT)
      REAL    DGRW,D60KM,PI,PJ,WIDTKM
      CHARACTER *9 CMOT3(NUMREP)
      LOGICAL BTEST
!
!AUTHOR   - B. BRASNETT JUN 87
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!LANGUAGE - FORTRAN
!
      include "oalib.cdk90"
!
!ARGUMENTS
!  I/O    - BOBS   - PACKED OBSERVATIONS(SEE PACDATA FOR DESCRIPTION)
!  I/O    - BRES   - PACKED RESIDUALS
!   I     - MOT15  - ELEMENTS OF ARRAY MOT15 HAVE A 1 TO 1
!                    CORRESPONDANCE WITH THE ELEMENTS IN ARRAY BCOORD.
!                    MOT15 CONTAINS THE FLAG INDICATING WHETHER AN
!                    OBSERVATION WILL BE RETAINED.
!  I/O    - BCOORD - VARIOUS INFO FOR REPORTS (LAT-LON-X-Y-LINK)
!  I/O    - NOEMAJ - COORDINATE AND OTHER INFORMATION FOR MAJOR NODES
!   I     - LSTREP - ARRAY CONTAINING TOTALS OF DATA BY ID TYPE,
!                    LEVEL, AND ITEM
!   I     - LSTTYP - ARRAY CONTAINING TOTALS OF OBSERVATIONS BY ID TYPE
!   I     - LVRES  - ANALYSIS LEVELS
!   I     - NLEV   - NUMBER OF ANALYSIS LEVELS
!   I     - WIDTKM - IS HALF THE SIZE OF THE MAJOR GRID (KM)
!   I     - DGRW   - ANGLE BETWEEN X-AXIS AND GREENWICH
!   I     - D60KM  - GRIDLENGTH IN KM AT 60N
!   I     - PI,PJ  - X AND Y COORDINATE OF NORTH POLE
!  I/O    - NREPTOT- TOTAL NUMBER OF REPORTS IN BOBS AND BRES
!   I     - NUMREP - DIMENSION SPECIFIED AS AN EXECUTION-TIME
!                    PARAMETER FOR ARRAYS OF OBSERVATIONS
!
!MODULES  -
            EXTERNAL GETCOO,TABLE,XYFLL
!
!*
!-------------------------------------------------------------------
!
      INTEGER I,J,IBOB,ICOO,IPOSIT,ISTN,LEV1,LEV2
      INTEGER K0,K1,K2,K3
      REAL    DLT,DLO
      REAL    XS,YS,XN,YN
!
      include "bitdecl.cdk90"
!
!
      ICOO = 0
      IBOB = 1
!
      DO ISTN = 1,NREPTOT
        IF (.NOT.BTEST(MOT15(ISTN),31)) THEN
!
          ICOO = ICOO + 1
          CMOT3(ICOO)    = CMOT3(ISTN)
          IDLTLO(1,ICOO) = IDLTLO(1,ISTN)
          IDLTLO(2,ICOO) = IDLTLO(2,ISTN)
          IDLTLO(3,ICOO) = IDLTLO(3,ISTN)
          IDLTLO(4,ICOO) = IDLTLO(4,ISTN)
!
          CALL GETCOO(BCOORD,NREPTOT,ISTN,LEV1,LEV2,DLT,DLO,IPOSIT)
          DO I=1, LEV2-LEV1+1
            BOBS(1,IBOB+I-1) = BOBS(1,IPOSIT+I-1)
            BOBS(2,IBOB+I-1) = BOBS(2,IPOSIT+I-1)
            BOBS(3,IBOB+I-1) = BOBS(3,IPOSIT+I-1)
            BOBS(4,IBOB+I-1) = BOBS(4,IPOSIT+I-1)
            BOBS(5,IBOB+I-1) = BOBS(5,IPOSIT+I-1)
            BOBS(6,IBOB+I-1) = BOBS(6,IPOSIT+I-1)
            BOBS(7,IBOB+I-1) = BOBS(7,IPOSIT+I-1)
            BOBS(8,IBOB+I-1) = BOBS(8,IPOSIT+I-1)
            BOBS(9,IBOB+I-1) = BOBS(9,IPOSIT+I-1)
            BOBS(10,IBOB+I-1) = BOBS(10,IPOSIT+I-1)
            BOBS(11,IBOB+I-1) = BOBS(11,IPOSIT+I-1)
            BOBS(12,IBOB+I-1) = BOBS(12,IPOSIT+I-1)
            BRES(1,IBOB+I-1) = BRES(1,IPOSIT+I-1)
            BRES(2,IBOB+I-1) = BRES(2,IPOSIT+I-1)
            BRES(3,IBOB+I-1) = BRES(3,IPOSIT+I-1)
            BRES(4,IBOB+I-1) = BRES(4,IPOSIT+I-1)
            BRES(5,IBOB+I-1) = BRES(5,IPOSIT+I-1)
            BRES(6,IBOB+I-1) = BRES(6,IPOSIT+I-1)
            BRES(7,IBOB+I-1) = BRES(7,IPOSIT+I-1)
            BRES(8,IBOB+I-1) = BRES(8,IPOSIT+I-1)
            BRES(9,IBOB+I-1) = BRES(9,IPOSIT+I-1)
            BRES(10,IBOB+I-1) = BRES(10,IPOSIT+I-1)
            BRES(11,IBOB+I-1) = BRES(11,IPOSIT+I-1)
            BRES(12,IBOB+I-1) = BRES(12,IPOSIT+I-1)
          end DO
!
!_________COPY BCOORD THEN REPLACE THE INDEX IN BCOORD WITH
!         THE NEW VALUE
!
          DO I=1,3
            DO J=1,5
              BCOORD(I,J,ICOO) = BCOORD(I,J,ISTN)
            end DO
          end DO
          BCOORD(1,1,ICOO) = IBOB
          IBOB = IBOB + LEV2 - LEV1 + 1
          IF (DLO .GT. 180.) DLO= DLO -360.
!
!_________COMPUTE  X,Y COORDINATE FROM LAT LON
!
          CALL XYFLL( XN, YN, AMAX1(-89.,DLT), DLO, 1000., DGRW,1)
          CALL XYFLL( XS, YS, AMIN1(89.,DLT), DLO, 1000., -DGRW,2)
!
!_________LINK OBSERVATIONS TO A MAJOR NODE
!
          IF (ABS(XN) .LT. WIDTKM .AND. ABS(YN) .LT. WIDTKM) THEN
            K0 = IFIX( XN / D60KM + PI )
            K1 = IFIX( YN / D60KM + PJ )
            K2 = K0+NMAJ*(K1-1)
            K3 = NOEMAJ(K2,2,2)
            NOEMAJ(K2,2,2)= ICOO
            NOEMAJ(K2,1,3)= IOR(2,NOEMAJ(K2,1,3))
            K0 = NINT(XN * 10. + 500000.)
            K1 = NINT(YN * 10. + 500000.)
            BCOORD(2,3,ICOO) = K3
            BCOORD(2,4,ICOO) = K1
            BCOORD(2,5,ICOO) = K0
          ENDIF
!
          IF (ABS(XS) .LT. WIDTKM .AND. ABS(YS) .LT. WIDTKM) THEN
            K0 = IFIX( XS / D60KM + PI )
            K1 = IFIX( YS / D60KM + PJ )
            K2 = K0+NMAJ*(K1-1)
            K3 = NOEMAJ(K2,3,2)
            NOEMAJ(K2,3,2)= ICOO
            NOEMAJ(K2,1,3)= IOR(8,NOEMAJ(K2,1,3))
            K0 = NINT(XS * 10. + 500000.)
            K1 = NINT(YS * 10. + 500000.)
            BCOORD(3,3,ICOO) = K3
            BCOORD(3,4,ICOO) = K1
            BCOORD(3,5,ICOO) = K0
          ENDIF
        ENDIF
!
      end DO
      WRITE(6,600)NREPTOT, ICOO
      NREPTOT = ICOO
!
      CALL TABLE(LSTREP,LSTTYP,LVRES,NREPTOT,NLEV)
!
 600  FORMAT(' END OF LINKOB. NREPTOT CHANGED FROM:',I7,' TO',I7)
!
      RETURN
      END
