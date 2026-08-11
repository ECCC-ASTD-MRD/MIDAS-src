!     SUBROUTINE "VPASSA" - VECTORIZED VERSION OF "PASSA"
!     PERFORMS ONE PASS THROUGH DATA
!     AS PART OF COMPLEX FFT ROUTINE
!     A IS REAL INPUT VECTOR
!     B IS IMAGINARY INPUT VECTOR
!     C IS REAL OUTPUT VECTOR
!     D IS IMAGINARY OUTPUT VECTOR
!     TRIGS IS PRECALCULATED TABLE OF SINES ' COSINES
!     INC1 IS ADDRESSING INCREMENT FOR A AND B
!     INC2 IS ADDRESSING INCREMENT FOR C AND D
!     N IS LENGTH OF VECTORS
!     IFAC IS CURRENT FACTOR OF N
!     LA IS PRODUCT OF PREVIOUS FACTORS
!
      SUBROUTINE VPASSA(A,B,C,D,TRIGS,INC1,INC2,N,IFAC,LA)
      DIMENSION A(N),B(N),C(N),D(N),TRIGS(N)
      DATA SIN36/0.587785252292473/,COS36/0.809016994374947/,                           &
           SIN72/0.951056516295154/,COS72/0.309016994374947/,                           &
           SIN60/0.866025403784437/
!
      M=N/IFAC
      IINK=M*INC1
      JINK=LA*INC2
      JUMP=(IFAC-1)*JINK
      I=0
      J=0
      IGO=IFAC-1
      IF (IGO.GT.4) RETURN
      GO TO (10,50,90,130),IGO
!
!     CODING FOR FACTOR 2
!
   10 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
!DIR$ IVDEP
      DO L=1,LA
        C(JA+J)=A(IA+I)+A(IB+I)
        D(JA+J)=B(IA+I)+B(IB+I)
        C(JB+J)=A(IA+I)-A(IB+I)
        D(JB+J)=B(IA+I)-B(IB+I)
        I=I+INC1
        J=J+INC2
      end DO
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      J=J+JUMP
      DO K=LA1,M,LA
        KB=K+K-2
        C1=TRIGS(KB+1)
        S1=TRIGS(KB+2)
!DIR$ IVDEP
        DO L=1,LA
          C(JA+J)=A(IA+I)+A(IB+I)
          D(JA+J)=B(IA+I)+B(IB+I)
          C(JB+J)=C1*(A(IA+I)-A(IB+I))-S1*(B(IA+I)-B(IB+I))
          D(JB+J)=S1*(A(IA+I)-A(IB+I))+C1*(B(IA+I)-B(IB+I))
          I=I+INC1
          J=J+INC2
        end DO
        J=J+JUMP
      end DO
      RETURN
!
!     CODING FOR FACTOR 3
!
   50 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
!DIR$ IVDEP
      DO L=1,LA
        C(JA+J)=A(IA+I)+(A(IB+I)+A(IC+I))
        D(JA+J)=B(IA+I)+(B(IB+I)+B(IC+I))
        C(JB+J)=(A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))
        C(JC+J)=(A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))
        D(JB+J)=(B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I)))
        D(JC+J)=(B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I)))
        I=I+INC1
        J=J+INC2
      end DO
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      J=J+JUMP
      DO K=LA1,M,LA
        KB=K+K-2
        KC=KB+KB
        C1=TRIGS(KB+1)
        S1=TRIGS(KB+2)
        C2=TRIGS(KC+1)
        S2=TRIGS(KC+2)
!DIR$ IVDEP
        DO L=1,LA
          C(JA+J)=A(IA+I)+(A(IB+I)+A(IC+I))
          D(JA+J)=B(IA+I)+(B(IB+I)+B(IC+I))
          C(JB+J)=                                                                          &
               C1*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I))))                &
               -S1*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
          D(JB+J)=                                                                          &
               S1*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I))))                &
               +C1*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
          C(JC+J)=                                                                          &
               C2*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I))))                &
               -S2*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
          D(JC+J)=                                                                          &
               S2*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I))))                &
               +C2*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
          I=I+INC1
          J=J+INC2
        end DO
        J=J+JUMP
      end DO
      RETURN
!
!     CODING FOR FACTOR 4
!
   90 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      ID=IC+IINK
      JD=JC+JINK
!DIR$ IVDEP
      DO L=1,LA
        C(JA+J)=(A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
        C(JC+J)=(A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I))
        D(JA+J)=(B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
        D(JC+J)=(B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I))
        C(JB+J)=(A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I))
        C(JD+J)=(A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I))
        D(JB+J)=(B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I))
        D(JD+J)=(B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I))
        I=I+INC1
        J=J+INC2
      end DO
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      J=J+JUMP
      DO K=LA1,M,LA
        KB=K+K-2
        KC=KB+KB
        KD=KC+KB
        C1=TRIGS(KB+1)
        S1=TRIGS(KB+2)
        C2=TRIGS(KC+1)
        S2=TRIGS(KC+2)
        C3=TRIGS(KD+1)
        S3=TRIGS(KD+2)
!DIR$ IVDEP
        DO L=1,LA
          C(JA+J)=(A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
          D(JA+J)=(B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
          C(JC+J)=                                                                          &
               C2*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))                                      &
               -S2*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
          D(JC+J)=                                                                          &
               S2*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))                                      &
               +C2*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
          C(JB+J)=                                                                          &
               C1*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))                                      &
               -S1*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
          D(JB+J)=                                                                          &
               S1*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))                                      &
               +C1*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
          C(JD+J)=                                                                          &
               C3*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))                                      &
               -S3*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
          D(JD+J)=                                                                          &
               S3*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))                                      &
               +C3*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
          I=I+INC1
          J=J+INC2
        end DO
        J=J+JUMP
      end DO
      RETURN
!
!     CODING FOR FACTOR 5
!
  130 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      ID=IC+IINK
      JD=JC+JINK
      IE=ID+IINK
      JE=JD+JINK
!DIR$ IVDEP
      DO L=1,LA
        C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
        D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
        C(JB+J)=(A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                 &
             -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))
        C(JE+J)=(A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                 &
             +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))
        D(JB+J)=(B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                 &
             +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I)))
        D(JE+J)=(B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                 &
             -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I)))
        C(JC+J)=(A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                 &
             -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))
        C(JD+J)=(A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                 &
             +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))
        D(JC+J)=(B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                 &
             +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I)))
        D(JD+J)=(B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                 &
             -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I)))
        I=I+INC1
        J=J+INC2
      end DO
      IF (LA.EQ.M) RETURN
      LA1=LA+1
      J=J+JUMP
      DO K=LA1,M,LA
        KB=K+K-2
        KC=KB+KB
        KD=KC+KB
        KE=KD+KB
        C1=TRIGS(KB+1)
        S1=TRIGS(KB+2)
        C2=TRIGS(KC+1)
        S2=TRIGS(KC+2)
        C3=TRIGS(KD+1)
        S3=TRIGS(KD+2)
        C4=TRIGS(KE+1)
        S4=TRIGS(KE+2)
!DIR$ IVDEP
        DO L=1,LA
          C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
          D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
          C(JB+J)=                                                                          &
               C1*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                 &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                         &
               -S1*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                 &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JB+J)=                                                                          &
               S1*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                 &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                         &
               +C1*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                 &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JE+J)=                                                                          &
               C4*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                 &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                         &
               -S4*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                 &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JE+J)=                                                                          &
               S4*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                 &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                         &
               +C4*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                 &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JC+J)=                                                                          &
               C2*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                 &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                         &
               -S2*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                 &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JC+J)=                                                                          &
               S2*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                 &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                         &
               +C2*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                 &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          C(JD+J)=                                                                          &
               C3*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                 &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                         &
               -S3*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                 &
               -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JD+J)=                                                                          &
               S3*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                 &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                         &
               +C3*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                 &
               -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          I=I+INC1
          J=J+INC2
        end DO
        J=J+JUMP
      end DO
      RETURN
      END
