      function pqrint(n)
      IMPLICIT NONE
!
!  THIS FUNCTION RETURNS TRUE IF THE ARGUMENT IS OF THE FORM
!    P    Q    R
!   2  * 3  * 5    WHERE P IS GREATER THAN OR EQUAL TO 1.
!
      INTEGER N, TEMP
      LOGICAL PQRINT
!
      PQRINT = .TRUE.
      TEMP = N
!
      IF ((TEMP/2)*2 .NE. TEMP) GO TO 80
  10  IF ((TEMP - (TEMP/2)*2) .NE. 0) GO TO 40
        TEMP = TEMP/2
        GO TO 10
  40  CONTINUE
  50  IF((TEMP - (TEMP/3)*3) .NE. 0) GO TO 60
        TEMP = TEMP/3
        GO TO 50
  60  CONTINUE
  70  IF ((TEMP - (TEMP/5)*5) .NE. 0) GO TO 80
        TEMP = TEMP/5
        GO TO 70
  80  CONTINUE
      IF (TEMP .NE. 1) PQRINT = .FALSE.
      RETURN
      END
