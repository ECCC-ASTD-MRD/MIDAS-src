      subroutine c40toi(STR,N,NC)
!
      IMPLICIT NONE
!
! ...  AUTEUR: TOVIESSI, JOSEPH PIERRE
!              CMCOF - 421 4686
!
! ...  DATE: AOUT 1991
!
! ...  LANGAGE: FT77
!
! ... CONVERTIR LA CHAINE STR EN NOMBRE ENTIER BASE 40
!     (STR SERA TRONQUEE A 5 PREMIERS CARACTERES SI ELLE
!     A PLUS 5 CARACTERES )
!
! ... INPUT:
!        STR: CHAINE DE CARACTERES DE LONGUEUR
!        NC:  LONGUEUR DE LA CHAINE STR
! ... OUTPUT:
!        N: NOMBRE ENTIER EN BASE 40
!
      INTEGER N,NC
      CHARACTER *(*) STR
      CHARACTER *30 REF1
      CHARACTER *10 REF2
      CHARACTER *26 REF3
      CHARACTER *66 REF
      INTEGER I,J,K,IREF(66)
      INTEGER I1
      EXTERNAL ABORT
!
      DATA REF1/' -*/ABCDEFGHIJKLMNOPQRSTUVWXYZ'/
      DATA REF2/'0123456789'/
      DATA REF3/'abcdefghijklmnopqrstuvwxyz'/
!
      DATA IREF/  1,  2,  3,  4,                                                        &
                  5,  6,  7,  8,  9, 10, 11, 12,                                        &
                 13, 14, 15, 16, 17, 18, 19, 20, 21,                                    &
                 22, 23, 24, 25, 26, 27, 28, 29, 30,                                    &
                 31, 32, 33, 34, 35, 36, 37, 38, 39, 40,                                &
                  5,  6,  7,  8,  9, 10, 11, 12,                                        &
                 13, 14, 15, 16, 17, 18, 19, 20, 21,                                    &
                 22, 23, 24, 25, 26, 27, 28, 29, 30/
!
      REF = REF1 // REF2 // REF3
!     PRINT*,' C40TOI: ',REF
!
      N = 0
      K = LEN(STR)
      IF (K.GT.NC) K = NC
      IF (K .GT.5) THEN
          J = 5
          WRITE(6,110)
      ELSE IF (K .GT. 0) THEN
          J = K
      ELSE
          WRITE(6, 100)
          N = 0
          RETURN
      ENDIF
100   FORMAT(5X,' ******C40TOI: CHAINE DE LONGUEUR NULLE OU NEGATIVE')
110   FORMAT(5X,' ******C40TOI: CHAINE TRONQUEE A 5 CARACTERES')
!     PRINT*,' N == ',N
      DO 10 I = 1,J
!        N = 40*N + MAX(0,INDEX(REF, STR(I:I)) - 1)
         I1 = INDEX(REF,STR(I:I))
         IF (I1.EQ.0) I1 = INDEX(REF,'/')
         N = 40*N + (IREF(I1) - 1)
!        PRINT*,'I: ',I,' str(i:i):',STR(I:I),' N: ',
!    +    N,' I1: ',I1,' iref: ',IREF(I1)
 10   CONTINUE
      RETURN
      END
