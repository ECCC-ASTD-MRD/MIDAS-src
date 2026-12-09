      subroutine ewfdr2(AF,BF,CF,ILGH,ILEV,LM,Q,IGN)
!
!     ***** NOV 1977 - CLAUDE GIRARD *****
!     * CALCULATE EAST-WEST DERIVATIVE OF FOURIER COEFF  CF
!     * MULTIPLIED BY  Q(A REAL CONSTANT)
!     * IN OPTION ADD(IGN=+1) OR SUBSTRACT(IGN=-1)  BF TO RESULT
!     * STORE FINAL RESULT IN  AF
!
      COMPLEX AF(ILGH,ILEV),BF(ILGH,ILEV),CF(ILGH,ILEV)
      COMPLEX WORK(ILGH,*)
      POINTER(IPTWORK,WORK)
!-----------------------------------------------------------------------
      CALL HPALLOC(IPTWORK,ILGH*2*ILEV,IERR,1)
!
      CALL SCOPY (ILGH*2*ILEV,CF,1,WORK,1)
!
      IF(IGN.EQ. 0)  GO TO 100
      IF(IGN.EQ.+1)  GO TO 200
      IF(IGN.EQ.-1)  GO TO 300
!
      WRITE(6,1000)  IGN
 1000 FORMAT(5H IGN=,I5,13H IS NOT VALID)
      GO TO 400
!
!     IGN= 0
  100 CONTINUE
!
      DO 150 L=1,ILEV
      DO 150 M=1,LM
      FMSQ=FLOAT(M-1)*Q
      AF(M,L)=         CMPLX(-FMSQ*AIMAG(WORK(M,L)),                                    &
                             +FMSQ*REAL(WORK(M,L)))
  150 CONTINUE
      GO TO 400
!
!     IGN=+1
  200 CONTINUE
!
      DO 250 L=1,ILEV
      DO 250 M=1,LM
      FMSQ=FLOAT(M-1)*Q
      AF(M,L)= BF(M,L)+CMPLX(-FMSQ*AIMAG(WORK(M,L)),                                    &
                             +FMSQ*REAL(WORK(M,L)))
  250 CONTINUE
      GO TO 400
!
!     IGN=-1
  300 CONTINUE
!
      DO 350 L=1,ILEV
      DO 350 M=1,LM
      FMSQ=FLOAT(M-1)*Q
      AF(M,L)=-BF(M,L)+CMPLX(-FMSQ*AIMAG(WORK(M,L)),                                    &
                             +FMSQ*REAL(WORK(M,L)))
  350 CONTINUE
!
  400 CONTINUE
      CALL HPDEALLC(IPTWORK,IERR,1)
      RETURN
      END
