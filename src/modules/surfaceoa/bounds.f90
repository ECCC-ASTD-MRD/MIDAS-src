!
!**S/P BOUNDS - SET LOWER AND UPPER LIMITS ON FIELD
!
      SUBROUTINE BOUNDS (R,BNDL,BNDU,NA)
!
      include "impnone.cdk90"
      INTEGER NA
      REAL    BNDL,BNDU
      REAL    R(NA)
!
!AUTHOR   - H. MITCHELL RPN JAN 87
!
!REVISION 001 - C. THIBEAULT  MAI 91
!               DOCUMENTATION
!
!OBJECT   -
!           BOUNDS SETS A LOWER BOUND BNDL AND AN UPPER BOUND BNDU
!           ON THE FIELD R. IT ALSO CALCULATES MIN, MAX AND THE NUMBER
!           OF POINTS OUTSIDE THE LIMITS.
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!ARGUMENTS-
!   I/O   - R    - IN,  FIELD TO BE BOUNDED
!                  OUT, FIELD BOUNDED BETWEEN BNDL AND BNDU
!    I    - BNDL - LOWER BOUNDARY
!    I    - BNDU - UPPER BOUNDARY
!    I    - NA   - DIMENSION OF ARRAY R
!*
!----------------------------------------------------------------------
!
      INTEGER I,NHI,NLO
      REAL    FMIN,FMAX
!
      FMIN = R(1)
      FMAX = R(1)
!
      NLO = 0
      NHI = 0
!
      DO 10 I=1,NA
!
        FMIN = AMIN1(FMIN,R(I))
        FMAX = AMAX1(FMAX,R(I))
!
        IF (R(I).LT.BNDL) THEN
          R(I) = BNDL
          NLO  = NLO + 1
        ENDIF
!
        IF (R(I).GT.BNDU) THEN
          R(I) = BNDU
          NHI  = NHI + 1
        ENDIF
!
   10 CONTINUE
!
      WRITE (6,*)' BOUNDS MIN-MAX-BNDL-BNDU-NLO-NHI ',FMIN,FMAX,                        &
                   BNDL,BNDU,NLO,NHI
!
      RETURN
      END
