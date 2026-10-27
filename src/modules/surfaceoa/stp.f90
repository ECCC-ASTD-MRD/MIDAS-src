!**S/P STP - SOLUTION OF LINEAR EQUATIONS
!
      SUBROUTINE STP(A,B,X,N,R,M)
!
      include "impnone.cdk90"
      INTEGER M,N
      REAL    A(M,M),B(M),X(M),R(100)
!
!AUTHOR   - I.D.RUTHERFORD   6 JAN 70
!
!REVISION 001 - C.CHARETTE H.MITCHELL DEC 88
!               LIMITER LE NOMBRE D'ITERATIONS A UN MAXIMUM DE 12.
!REVISION 002 - C. THIBEAULT  AVR 91
!               DOCUMENTATION
!
!OBJECT   - SOLUTION OF LINEAR EQUATIONS BY STEEPEST DESCENT
!           ALGORITHM USED IS THE GRADIENT METHOD WITH
!           MINIMAL RESIDUALS. SEE P. 416,
!           D. K. FADDEEV AND V. N. FADDEEVA,
!           COMPUTATIONAL METHODS OF LINEAR ALGEBRA
!           W. H. FREEMAN AND COMPANY(1963)
!
!           IN CASE OF AN ILL-CONDITIONED MATRIX, THE DEFLATED
!           INVERSE RATHER THAN THE EXACT INVERSE WILL BE
!           OBTAINED IF THE NUMBER OF ITERATIONS IS NOT EXCESSIVE.
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS-
!    I    -  A - LHS MATRIX
!    I    -  B - RHS VECTOR
!    O    -  X - SOLUTION VECTOR, FIRST GUESS IN, FINAL OUT
!    I    -  N - ORDER
!    O    -  R - RESIDUAL VECTOR
!    I    -  M - DIMENSION OF ARRAYS
!
!MODULES  -
             INTEGER  ISAMAX
             EXTERNAL ISAMAX
!*
!-----------------------------------------------------------------------
!
      INTEGER I,J,K
      REAL    ALPHA,SUM1,SUM2
      REAL    S(100)
!
      IF(N.EQ.1) RETURN
!
      DO I=1,N
        R(I) = B(I)
      end DO
!
      DO J=1,N
        DO I=1,N
          R(I) = R(I) - A(I,J) * X(J)
        end DO
      end DO
!
      DO K=1,MIN(MAX(N/2,4),12)
        IF (ABS(R(ISAMAX(N,R,1))) .LE. .01) RETURN
!
        DO I=1,N
          S(I) = A(I,1) * R(1)
        end DO
!
        DO J=2,N
          DO I=1,N
            S(I) = S(I) + A(I,J) * R(J)
          end DO
        end DO
!
        SUM1 = 0.
        SUM2 = 0.
!
        DO I=1,N
          SUM1 = SUM1 + R(I) * S(I)
          SUM2 = SUM2 + S(I) * S(I)
        end DO
!
        ALPHA = SUM1 / SUM2
!
        DO I=1,N
          X(I) = X(I) + ALPHA * R(I)
          R(I) = R(I) - ALPHA * S(I)
        end DO
!
      end DO ! K
!
      RETURN
      END
