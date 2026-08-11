      SUBROUTINE FFT91A (A,WORK,INC,N,ISIGN)
!
!     TRIGS DOIT AVOIR UNE DIMENSION D'AU MOINS (1.5*N)
!
      PARAMETER(MAXFOUR=6000)
      DIMENSION IFAX(20),TRIGS(MAXFOUR)
      SAVE IFAX,TRIGS,NOTDO
      DIMENSION A(N),WORK(N)
      DATA NOTDO/-1/
!
      IF(N.GE.MAXFOUR/3*2)THEN
         PRINT *,'**** TROP DE POINTS, FFT91A ****'
         PRINT *,'**** UTILISER FFT91         ****'
         CALL ABORT
      ELSEIF (N.LT.8) THEN
         PRINT *,'**** PAS ASSEZ DE POINTS (<8) ****'
         PRINT *,'**** FFT91 BLOQUE             ****'
         CALL ABORT
      ELSEIF (NOTDO.NE.N) THEN
         CALL FAX (IFAX,N,3)
         CALL FFTRIG (TRIGS,N,3)
         NOTDO=N
      ENDIF
!
      NFAX=IFAX(1)
      NPASSB=NFAX/2
      NH=N/2
      INK=INC+INC
      IF (ISIGN.EQ.+1) GO TO 20
!
!     IF NECESSARY, TRANSFER DATA TO WORK AREA
      IGO=50
      IF (MOD(NFAX,2).EQ.1) GOTO 40
!
      I=1
      DO J=1,N
        WORK(J)=A(I)
        I=I+INC
      end DO
!
      IGO=60
      GO TO 40
!
!     PREPROCESSING (ISIGN=+1)
!     ------------------------
!
   20 CONTINUE
      IGO=60
!         A(0) + A(N/2)
      WORK(1)=A(1)+A(N*INC+1)
      WORK(2)=A(1)-A(N*INC+1)
!         REMAINING WAVENUMBERS
      IA=2*INC+1
      IB=(N-2)*INC+1
      JA=3
      JB=N-1
!DIR$ IVDEP
      DO K=3,NH,2
        WORK(JA)=(A(IA)+A(IB))-                                                           &
             (TRIGS(N+K+1)*(A(IA)-A(IB))+TRIGS(N+K)*(A(IA+INC)+A(IB+INC)))
        WORK(JB)=(A(IA)+A(IB))+                                                           &
             (TRIGS(N+K+1)*(A(IA)-A(IB))+TRIGS(N+K)*(A(IA+INC)+A(IB+INC)))
        WORK(JA+1)=                                                                       &
             (TRIGS(N+K)*(A(IA)-A(IB))-TRIGS(N+K+1)*(A(IA+INC)+A(IB+INC)))                 &
             +(A(IA+INC)-A(IB+INC))
        WORK(JB+1)=                                                                       &
             (TRIGS(N+K)*(A(IA)-A(IB))-TRIGS(N+K+1)*(A(IA+INC)+A(IB+INC)))                 &
             -(A(IA+INC)-A(IB+INC))
        IA=IA+INK
        IB=IB-INK
        JA=JA+2
        JB=JB-2
      end DO
!         WAVENUMBER N/4 (IF IT EXISTS)
      IF (IA.NE.IB) GO TO 40
      WORK(JA)=2.0*A(IA)
      WORK(JA+1)=-2.0*A(IA+INC)
      IGO=60
!
!     COMPLEX TRANSFORM
!     -----------------
!
   40 CONTINUE
      IA=1
      LA=1
      DO K=1,NFAX
        IF (IGO.EQ.60) GO TO 60
50      CONTINUE
        IF (K.LE.NPASSB) CALL VPASSB(A(IA),A(IA+INC),WORK(1),WORK(2),                     &
             TRIGS,INK,2,NH,IFAX(K+1),LA)
        IF (K.GT.NPASSB) CALL VPASSA(A(IA),A(IA+INC),WORK(1),WORK(2),                     &
             TRIGS,INK,2,NH,IFAX(K+1),LA)
        IGO=60
        GO TO 70
60      CONTINUE
        IF (K.LE.NPASSB) CALL VPASSB(WORK(1),WORK(2),A(IA),A(IA+INC),                     &
             TRIGS,2,INK,NH,IFAX(K+1),LA)
        IF (K.GT.NPASSB) CALL VPASSA(WORK(1),WORK(2),A(IA),A(IA+INC),                     &
             TRIGS,2,INK,NH,IFAX(K+1),LA)
        IGO=50
70      CONTINUE
        LA=LA*IFAX(K+1)
      end DO
!
      IF (ISIGN.EQ.-1) GO TO 120
!
!     IF NECESSARY, TRANSFER DATA FROM WORK AREA
      IF (MOD(NFAX,2).EQ.1) GO TO 110
!
      J=1
      DO I=1,N
        A(J)=WORK(I)
        J=J+INC
      end DO
!
!     FILL IN ZEROS AT END
  110 CONTINUE
      IB=N*INC+1
      A(IB)=0.0
      A(IB+INC)=0.0
      GO TO 140
!
!     POSTPROCESSING (ISIGN=-1):
!     --------------------------
!
  120 CONTINUE
      JA=1
      JB=N*INC+1
!         A(0) & A(N/2)
      SCALE=1.0/FLOAT(N)
      A(JA)=SCALE*(WORK(1)+WORK(2))
      A(JA+INC)=0.0
      A(JB)=SCALE*(WORK(1)-WORK(2))
      A(JB+INC)=0.0
!         REMAINING WAVENUMBERS
      SCALE=0.5*SCALE
      IA=3
      IB=N-1
      JA=JA+INK
      JB=JB-INK
!DIR$ IVDEP
      DO K=3,NH,2
        A(JA)=SCALE*((WORK(IA)+WORK(IB))+(TRIGS(N+K)*(WORK(IA+1)+                         &
             WORK(IB+1))+TRIGS(N+K+1)*(WORK(IA)-WORK(IB))))
        A(JB)=SCALE*((WORK(IA)+WORK(IB))-(TRIGS(N+K)*(WORK(IA+1)+                         &
             WORK(IB+1))+TRIGS(N+K+1)*(WORK(IA)-WORK(IB))))
        A(JA+INC)=SCALE*((TRIGS(N+K)*(WORK(IA)-WORK(IB))-TRIGS(N+K+1)*                    &
             (WORK(IA+1)+WORK(IB+1)))+(WORK(IB+1)-WORK(IA+1)))
        A(JB+INC)=SCALE*((TRIGS(N+K)*(WORK(IA)-WORK(IB))-TRIGS(N+K+1)*                    &
             (WORK(IA+1)+WORK(IB+1)))-(WORK(IB+1)-WORK(IA+1)))
        IA=IA+2
        IB=IB-2
        JA=JA+INK
        JB=JB-INK
      end DO
!         WAVENUMBER N/4 (IF IT EXISTS)
      IF (IA.NE.IB) GO TO 140
      SCALE=2.0*SCALE
      A(JA)=SCALE*WORK(IA)
      A(JA+INC)=-SCALE*WORK(IA+1)
!
140   CONTINUE
      RETURN
      END
