      subroutine itoc40(STR,N,NC)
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
! ... INPUT:
!        N: NOMBRE ENTIER EN BASE 40
!        NC:  LONGUEUR DE LA CHAINE STR
! ... OUTPUT:
!        STR: CHAINE DE CARACTERES DE LONGUEUR NC
!        (5 CARACTERES AU MAXIMUM)
!
! ... REMARQUE: ON RETOURNE DES BLANCS DANS STR SI NC EST 0 OU NEGATIF
!
      INTEGER N,NC
      CHARACTER *(*) STR
      CHARACTER*5 CI, BLANC
      CHARACTER *30 REF1
      CHARACTER *10 REF2
      CHARACTER *26 REF3
      CHARACTER *66 REF
      INTEGER I,J,K,NN,NCI
      INTEGER I1, IREF(66)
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
      DATA BLANC/'    '/
!
      REF = REF1 // REF2 // REF3
!     PRINT*,' ITOC40: ',REF
!
      K = NC
      IF (K .GT.5) THEN
          J = 6
          WRITE(6,110)
      ELSE IF (K .GT. 0) THEN
          J = K
      ELSE
          WRITE(6, 100)
          STR = BLANC
          RETURN
      ENDIF
100   FORMAT(5X,' ******ITOC40: CHAINE DE LONGUEUR NULLE OU NEGATIVE')
110   FORMAT(5X,' ******ITOC40: CHAINE TRONQUEE A 5 CARACTERES')
120   FORMAT(5X,' ******ITOC40: VALEUR B40 NEGATIVE POUR LA CHAINE')
      NN = N
      IF (NN.LT.0) THEN
          WRITE(6, 120)
          STR = BLANC
          RETURN
      ENDIF
      DO 10 I = 1,5
         I1 = 1 + MOD(NN,40)
         K = IREF(I1)
         CI(I:I) = REF(K:K)
         NN = NN / 40
         IF (NN.LE.0) THEN
           NCI = I
           GO TO 20
         ENDIF
 10   CONTINUE
 20   CONTINUE
      J = MIN(J,NCI)
      DO 30 I = 1,J
        STR(I:I) = CI((NCI-I+1):(NCI-I+1))
 30   CONTINUE
      RETURN
      END
