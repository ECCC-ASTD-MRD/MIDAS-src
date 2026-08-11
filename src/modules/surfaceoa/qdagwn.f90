      subroutine qdagwn(UGG,VGG,ILG,ILATH,Q,D,LRQ,LRD,LM,COA,SIA,KHEM,                  &
                        ALP,DALP,EPSI,LALP,LA,WRKS,WRKL,                                &
                        WRKA,WRKB,WRKC,CONV,NLAT,NKNIV)
!
!     *****  DEC 1976 - CLAUDE GIRARD ****
!     * CONVERTS SPECTRAL COEFFICIENTS OF VORTICITY  Q(LRQ,LM)
!     *         AND DIVERGENCE D(LRD,LM)
!     * TO GAUSSIAN GRIDS OF U,V IN UGG,VGG(ILG,NLAT)
!
!     * CONV EST UN FACTEUR DE CONVERSION POUR OBTENIR U, V DANS
!     * NLAT   NOMBRE DE LATITUDE DU FICHIER
!     * NKNIV  NOMBRE DE NIVEAU DE L'USAGER
!     * LES UNITES DESIREES
!     * EX.  SI Q, D SONT EN (1/SEC) ALORS
!     *      CONV = RAYON DE LA TERRE POUR OBTENIR U, V EN (M/S)
!     *      CONV = RAYON DE LA TERRE * FACTEUR DE CONV DE (M/S) A
!     *             NOEUDS POUR OBTENIR U, V EN NOEUDS
!     *
!     * SIA(ILATH) = SINUS DES COLATITUDES (N VERS S)
!
!     * KHEM  0 = GLOBAL,  1 = N HEM ONLY,  2 = S HEM ONLY.
!     * KSM   +1=SYMMETRIC,  0=GLOBAL,  -1=ANTISYMMETRIC
!     * COA(ILATH) CONTAINS THE COSINES OF THE COLATITUDE (N TO S).
!     * W(ILATH) CONTAINS THE GAUSSIAN WEIGHTS (N HEM, N TO S).
!     * ALP IS A WORK FIELD FOR LEGENDRE POLYNOMIALS.
!     * EPSI IS A FIELD OF CONSTANTS THE SAME SIZE AS ALP.
!     * WRKS DOIT AVOIR UNE DIMENSION D'AU MOINS (ILG+1)
!     * WRKL EST UN CHAMP DE TRAVAIL DONT LA DIMENSION DOIT ETRE :
!                MAX(LA,ILG+2) MOTS COMPLEXES
!
!               N.B. - UN MOT COMPLEXE PREND 2 MOTS REELS
!     * FAST FOURIER TRANSFORM REQUIRES THAT ILG BE FACTORIZABLE
!     *                                   P    Q     R
!     * IN THE FORM :          ILG   =  2  * 3   * 5
!     * ILG MUST BE > 8
!
!     * WARNING - KHEM AND KSM MUST BE BOTH ZERO OR BOTH NON-ZERO.
!     *         - ANTISYMMETRIC FIELDS ANALYSED FROM A HEMISPHERE
!     *           WILL ALWAYS HAVE A MEAN OF ZERO.
!
!     * REVISION 1 : M.VALIN  C.CHARETTE RPN FEV 86
!     *            : UTILISATION DE FFT91A AU LIEU DE FFWFG2
!     * REVISION 2   P. SARRAZIN  M. VALIN   JUIN 86
!                    CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
!                    NIVEAUX ET ITEMS.
!
      COMPLEX Q(LA,NKNIV),D(LA,NKNIV),WRKL(*),WRKA(*),WRKB(*),WRKC(*)
      DIMENSION UGG(ILG,NLAT,NKNIV),VGG(ILG,NLAT,NKNIV)
      DIMENSION ALP(*),DALP(*),EPSI(*)
!
      DIMENSION COA(ILATH), SIA(ILATH),WRKS(*)
      DIMENSION LRQ(LM),LRD(LM),LALP(LM)
!-----------------------------------------------------------------------
!     * INITIAL CONSTANTS
!
      ILGH=ILG/2
      ILP=1
      IF(KHEM.NE.0) ILP=LA+1
      MULT=1
      IF(KHEM.NE.0)  MULT=2
      KM1 = ILGH + 2
!
!     * THE NORTHERN HEMISPHERE IS DONE FIRST, FOLLOWED BY THE
!     * SOUTHERN HEMISPHERE. EITHER CAN BE OMITTED IF NOT NEEDED.
!     * NH=1 FOR NORTHERN HEMISPHERE, NH=2 FOR SOUTHERN HEMISPHERE.
!
      DO NH=1,2
        IF(NH.EQ.1.AND.KHEM.EQ.2) cycle
        IF(NH.EQ.2.AND.KHEM.EQ.1) cycle
!
!     * LATITUDE LOOP IN ONE HEMISPHERE.
!     *  IH  COUNTS FROM THE POLE TO THE EQUATOR.
!
        DO IH=1,ILATH
!
!     *  IHGG  COUNTS FROM BOTTOM TO TOP OF GAUSSIAN GRID.
!
          IHGG=IH
          IF(NH.EQ.1.AND.KHEM.EQ.1)  IHGG=ILATH+1-IH
          IF(NH.EQ.1.AND.KHEM.EQ.0)  IHGG=ILATH+1-IH+ILATH
!
          IF(NH.EQ.1)  SINLAT= COA(IH)
          IF(NH.EQ.2)  SINLAT=-COA(IH)
!
!     * COMPUTE ALP,DALP AND REORDER ROWS IF GRIDS ARE HEMISPHERIC.
!
          CALL ALPNM2(ALP,LALP,LM,SINLAT,EPSI,KHEM)
          CALL ALPDR2(DALP,ALP,LALP,LM,SINLAT,EPSI,KHEM)
!
          FNS1=0.
          MR=0
          DO M=1,LM
            NR=LALP(M)*MULT
            DO N=1,NR
              MN=MR+N
              NS=M+N-2
              IF(NS.NE.0)  FNS1= 1./FLOAT(NS*(NS+1))
              ALP(MN)=-FNS1*ALP(MN)
              DALP(MN)=-FNS1*DALP(MN)
            end DO
            MR=MR+NR
          end DO
!
          IF(KHEM.NE.0)  CALL ALPAS2( ALP,LA,LRD,LRQ,LM,WRKL)
          IF(KHEM.NE.0)  CALL ALPAS2(DALP,LA,LRD,LRQ,LM,WRKL)
!
!     * THE  U  COMPONENT
          DO K=1,NKNIV
!
            CALL SPAF2(WRKB,Q(1,K),LRQ,LM,DALP(ILP),LALP)
            CALL SPAF2(WRKC,D(1,K),LRD,LM, ALP     ,LALP)
            CALL EWFDR2(WRKA,WRKB,WRKC,ILGH,1,LM,1.,-1)
!     *
            DO L=LM+1,KM1-1
              WRKA(L) = (0.0,0.0)
            end DO
            CALL FFT91A (WRKA,WRKS,1,ILG,+1)
            CALL MOVLEV (WRKA,UGG(1,IHGG,K),ILG)
!     *
            DO I=1,ILG
              UGG(I,IHGG,K) = UGG(I,IHGG,K)*CONV/SIA(IH)
            end DO
!
!     * THE  V  COMPONENT
!
            CALL SPAF2(WRKB,D(1,K),LRD,LM,DALP     ,LALP)
            CALL SPAF2(WRKC,Q(1,K),LRQ,LM, ALP(ILP),LALP)
            CALL EWFDR2(WRKA,WRKB,WRKC,ILGH,1,LM,1.,+1)
!     *
            DO L=LM+1,KM1-1
              WRKA(L) = (0.0,0.0)
            end DO
!     *
            CALL FFT91A (WRKA,WRKS,1,ILG,+1)
            CALL MOVLEV (WRKA,VGG(1,IHGG,K),ILG)
!     *
            DO I=1,ILG
              VGG(I,IHGG,K) = VGG(I,IHGG,K)*CONV/SIA(IH)
            end DO
!
          end DO
!
        end DO
!
      end DO
!
      RETURN
      END
