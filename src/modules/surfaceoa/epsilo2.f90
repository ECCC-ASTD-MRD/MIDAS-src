       SUBROUTINE epsilo2(EPSI,LALP,LM,KHEM)
!
!     *****   OCT 1975  -  JOHN D. HENDERSON  ****
!     * CALCULATES EPSILON(N,M) = SQRT((N**2-M**2)/(4*N**2 - 1))
!     * FOR N FROM 0 TO LALP(M)-1, AND M FROM 0 TO LM-1.
!     * EPSILON IS A FIELD OF CONSTANTS USED IN THE SPECTRAL MODELS.
!
      DIMENSION LALP(*)
      REAL(KIND=8) :: FNUM,FDEN
      REAL(KIND=8) :: EPSI(*)
!-----------------------------------------------------------------------
!
      MULT = 1
      IF(KHEM.NE.0) MULT=2
      MR = 0
      DO M=1,LM
        MS=M-1
        N1=1
        IF(MS.EQ.0) N1=2
        LR = LALP(M)*MULT
        DO N=N1,LR
          MN = MR+N
          NS=MS+N-1
          FNUM=FLOAT(NS**2 - MS**2)
          FDEN=FLOAT(4*NS**2 - 1)
          EPSI(MN) = SQRT(FNUM/FDEN)
        end DO
        MR = MR+LR
      end DO
      EPSI(1) = 0.
!
      RETURN
      END
