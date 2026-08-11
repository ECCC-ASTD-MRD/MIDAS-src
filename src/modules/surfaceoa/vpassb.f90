!     SUBROUTINE 'VPASSB' - VECTORIZED VERSION OF 'PASSB'
!     PERFORMS ONE PASS THROUGH DATA AS PART OF COMPLEX FFT ROUTINE
!
!     'VPASSB' IS INSIDE-OUT VERSION OF 'VPASSA'
!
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
      SUBROUTINE VPASSB(A,B,C,D,TRIGS,INC1,INC2,N,IFAC,LA)
      DIMENSION A(N),B(N),C(N),D(N),TRIGS(N)
      DATA SIN36/0.587785252292473/,COS36/0.809016994374947/,                           &
           SIN72/0.951056516295154/,COS72/0.309016994374947/,                           &
           SIN60/0.866025403784437/
!
      M=N/IFAC
      IINK=M*INC1
      JINK=LA*INC2
      ISTEP=LA*INC1
      JSTEP=IFAC*LA*INC2
      II=0
      JJ=0
      KSTOP=M/LA
      IGO=IFAC-1
      IF (IGO.GT.4) RETURN
      GO TO (10,40,70,100),IGO
!
!     CODING FOR FACTOR 2
!
   10 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      DO L=1,LA
        I=II
        J=JJ
        KK=0
        INKK=2*LA
!DIR$ IVDEP
        DO K=1,KSTOP
          C(JA+J)=A(IA+I)+A(IB+I)
          D(JA+J)=B(IA+I)+B(IB+I)
          C(JB+J)=                                                                          &
               TRIGS(KK+1)*(A(IA+I)-A(IB+I))-TRIGS(KK+2)*(B(IA+I)-B(IB+I))
          D(JB+J)=                                                                          &
               TRIGS(KK+2)*(A(IA+I)-A(IB+I))+TRIGS(KK+1)*(B(IA+I)-B(IB+I))
          I=I+ISTEP
          J=J+JSTEP
          KK=KK+INKK
        end DO
        II=II+INC1
        JJ=JJ+INC2
      end DO
      RETURN
!
!     CODING FOR FACTOR 3
!
   40 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      DO L=1,LA
        I=II
        J=JJ
        KB=0
        KC=0
        INKB=2*LA
        INKC=4*LA
!DIR$ IVDEP
        DO K=1,KSTOP
          C(JA+J)=A(IA+I)+(A(IB+I)+A(IC+I))
          D(JA+J)=B(IA+I)+(B(IB+I)+B(IC+I))
          C(JB+J)=                                                                          &
               TRIGS(KB+1)*                                                                  &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I))))                   &
               -TRIGS(KB+2)*                                                                  &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
          D(JB+J)=                                                                          &
               TRIGS(KB+2)*                                                                  &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I))))                   &
               +TRIGS(KB+1)*                                                                  &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
          C(JC+J)=                                                                          &
               TRIGS(KC+1)*                                                                  &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I))))                   &
               -TRIGS(KC+2)*                                                                  &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
          D(JC+J)=                                                                          &
               TRIGS(KC+2)*                                                                  &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I))))                   &
               +TRIGS(KC+1)*                                                                  &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
          I=I+ISTEP
          J=J+JSTEP
          KB=KB+INKB
          KC=KC+INKC
        end DO
        II=II+INC1
        JJ=JJ+INC2
      end DO
      RETURN
!
!     CODING FOR FACTOR 4
!
   70 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      ID=IC+IINK
      JD=JC+JINK
      DO L=1,LA
        I=II
        J=JJ
        KB=0
        KC=0
        KD=0
        INKB=2*LA
        INKC=4*LA
        INKD=6*LA
!DIR$ IVDEP
        DO K=1,KSTOP
          C(JA+J)=(A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
          D(JA+J)=(B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
          C(JC+J)=                                                                          &
               TRIGS(KC+1)*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))                             &
               -TRIGS(KC+2)*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
          D(JC+J)=                                                                          &
               TRIGS(KC+2)*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))                             &
               +TRIGS(KC+1)*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
          C(JB+J)=                                                                          &
               TRIGS(KB+1)*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))                             &
               -TRIGS(KB+2)*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
          D(JB+J)=                                                                          &
               TRIGS(KB+2)*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))                             &
               +TRIGS(KB+1)*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
          C(JD+J)=                                                                          &
               TRIGS(KD+1)*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))                             &
               -TRIGS(KD+2)*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
          D(JD+J)=                                                                          &
               TRIGS(KD+2)*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))                             &
               +TRIGS(KD+1)*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
          I=I+ISTEP
          J=J+JSTEP
          KB=KB+INKB
          KC=KC+INKC
          KD=KD+INKD
        end DO
        II=II+INC1
        JJ=JJ+INC2
      end DO
      RETURN
!
!     CODING FOR FACTOR 5
!
  100 IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      IC=IB+IINK
      JC=JB+JINK
      ID=IC+IINK
      JD=JC+JINK
      IE=ID+IINK
      JE=JD+JINK
      DO L=1,LA
        I=II
        J=JJ
        KB=0
        KC=0
        KD=0
        KE=0
        INKB=2*LA
        INKC=4*LA
        INKD=6*LA
        INKE=8*LA
!DIR$ IVDEP
        DO K=1,KSTOP
          C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
          D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
          C(JB+J)=                                                                          &
               TRIGS(KB+1)*                                                                  &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                    &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                       &
               -TRIGS(KB+2)*                                                                  &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                    &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JB+J)=                                                                          &
               TRIGS(KB+2)*                                                                  &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                    &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                       &
               +TRIGS(KB+1)*                                                                  &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                    &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JE+J)=                                                                          &
               TRIGS(KE+1)*                                                                  &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                    &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                       &
               -TRIGS(KE+2)*                                                                  &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                    &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JE+J)=                                                                          &
               TRIGS(KE+2)*                                                                  &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))                    &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))                       &
               +TRIGS(KE+1)*                                                                  &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I)))                    &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JC+J)=                                                                          &
               TRIGS(KC+1)*                                                                  &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                    &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                       &
               -TRIGS(KC+2)*                                                                  &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                    &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JC+J)=                                                                          &
               TRIGS(KC+2)*                                                                  &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                    &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                       &
               +TRIGS(KC+1)*                                                                  &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                    &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          C(JD+J)=                                                                          &
               TRIGS(KD+1)*                                                                  &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                    &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                       &
               -TRIGS(KD+2)*                                                                  &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                    &
               -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JD+J)=                                                                          &
               TRIGS(KD+2)*                                                                  &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))                    &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))                       &
               +TRIGS(KD+1)*                                                                  &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I)))                    &
               -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          I=I+ISTEP
          J=J+JSTEP
          KB=KB+INKB
          KC=KC+INKC
          KD=KD+INKD
          KE=KE+INKE
        end DO
        II=II+INC1
        JJ=JJ+INC2
      end DO
      RETURN
      END
