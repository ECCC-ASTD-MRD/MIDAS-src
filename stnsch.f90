!S/P STNSCH - FIND NEAREST NEIGHBOURS
 
      SUBROUTINE STNSCH(BMAJ,BCORD,BRES,NREP,RANGE,X0,Y0,IHEM,NSTX0,                    &
                         NSTN,IDX,IDCOUNT,ELEV0)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER IDCOUNT,IDX,IHEM,NREP,NSTN,NSTX0
      INTEGER BMAJ(NMAJ,NMAJ,3,3), BCORD(3,5,NREP)
      INTEGER BRES(12,*)
      REAL    RANGE,X0,Y0,ELEV0
!
!AUTEUR   -  M.VALIN DRPN
!
!REVISION 001 - C.THIBEAULT  C. CHARETTE  - JAN 87 AJOUTER LE CODE
!               GRAPHIQUE ACTIVER PAR *DEF,GVOIS
!
!         002 - B. BRASNETT, OCT. 87 - AJOUTER LE CODE GRAPHIQUE
!
!         003 - C. CHARETTE, H. MITCHELL OCT 87
!               EXCLURE UN IDTYP DE LA LIST D'UN VOISIN
!               ACTIVER PAR *DEF,COUNT
!
!REVISION 004 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!REVISION 005 - C. CHARETTE AVR 92
!               CONVERSION A LA NEC
!
!LANGAGE  - FORTRAN
!
!OBJET(STNSCH)
!         TROUVER LES PLUS PROCHES VOISINS D'UN POINT DONNE POUR
!         L'ANALYSE OBJECTIVE. STNSCH SERT AUSSI BIEN POUR TROUVER
!         LES VOISINS D'UNE STATION QUE D'UN POINT DE LA GRILLE
!         D'ANALYSE
!
!ARGUMENTS
!    E    - BMAJ    - TABLE DECRIVANT LES NOEUDS DE LA GRILLE MAJEURE
!    E    - BCORD   - TABLE DECRIVANT LES STATIONS
!    E    - BRES    - CHAMP COMPACTE
!    E    - NREP    - 2 EME DIMENSION DE BCORD
!    E    - RANGE   - NOMBRE DE MAILLES DE LA GRILLE MAJEURE A FOUILLER
!                     AUTOUR DU POINT CENTRAL X0,Y0.
!    E    - X0,Y0   - COORDONNEES EN POINTS DE GRILLE DU POINT POUR LEQUEL
!                     ON DESIRE OBTENIR LES PLUS PROCHES VOISINS.
!    E    - IHEM    - CODE INDIQUANT SI ON SE SERT DES LISTES DE L'HEMISPHERE
!                     NORD (IHEM = 2) OU DE L'HEMISPHERE SUD (IHEM = 3).
!    E    - NSTX0   - POSITION DE DEPART DANS LA LISTE DE REMPLISSAGE
!    E    - NSTN    - NO DE LA STATION
!    E    - IDX     - TYPE D'OBSERVATION A COMPTER (*DEFINE COUNT,
!                     *C OAHOR, DOHOR, NSTNSCH)
!    S    - IDCOUNT - NOMBRE DE STATIONS DE TYPE IDX TROUVEES
!
! BIT LAYOUT OF (BMAJ(1,1,N),N=1,3)
! BIT 0 IS ON THE RIGHT OF THE WORD
!
!
! BMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
! BMAJ(1,1,1,2)   LONGITUDE * 10000.
! BMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
!
! BMAJ(1,1,2,1)   LNKN2
! BMAJ(1,1,2,2)   LNKN1
! BMAJ(1,1,2,3)   X COORD * 10. + 500000.
!
! BMAJ(1,1,3,1)   LNKS2
! BMAJ(1,1,3,2)   LNKS1
! BMAJ(1,1,3,3)   Y COORD * 10. + 500000.
!
!  IN NEW WORD BMAJ(1,1,1,3), BIT PATTERN IS
!
!                 N. HEM.
!   BIT 0 <-  NOEMAJ(1,1,2) (BIT 32 IN 64 BIT CODE)
!   BIT 1 <-  NOEMAJ(1,1,2) (BIT 33 IN 64 BIT CODE)
!                 S. HEM.
!   BIT 2 <-  NOEMAJ(1,1,3) (BIT 32 IN 64 BIT CODE)
!   BIT 3 <-  NOEMAJ(1,1,3) (BIT 33 IN 64 BIT CODE)
!
!IMPLICITES
      include "dxdyrsq.cdk90"
      REAL RSQ(MAXNEIG)
      INTEGER DSTLIST(MAXNEIG)
      include "oalabe2.cdk90"
!*
!---------------------------------------------------------------------
!
!
      include "bitdecl.cdk90"
 
      INTEGER DISTMAX, I, J, JJ, IX, IX01, IY, IY01, LINK, DIST2
      INTEGER IDTYP,INDEX,KKK
      INTEGER IX02, IY02
      REAL GMP0, GMPBAR,  DLTX, DLTY, RANGEP, XXX, YYY
      INTEGER IBITNO
      REAL XX,YY,GMP
      COMMON /IPRNT/ IPRNT
      LOGICAL IPRNT
      LOGICAL BTEST
!
      GMP(XX,YY) = (XX*XX + YY*YY + RE2KM) * CMKM
      NSTX = NSTX0 - 1
      DSTLIST(NSTX) = 0
      GMP0 = GMP(X0,Y0)
!
      RANGEP = RANGE * GMP0
!
      DISTMAX = NINT(RANGEP*RANGEP)
      IX01 = IFIX( (X0-RANGEP) / D60KM + PI )
      IX02 = IFIX( (X0+RANGEP) / D60KM+0.999999+PI )
      IY01 = IFIX( (Y0-RANGEP) / D60KM+PJ )
      IY02 = IFIX( (Y0+RANGEP) / D60KM+0.999999+PJ )
!
!
      DO 40 I=MAX(1,IX01),MIN(NMAJ,IX02)
!
         DO 30 J=MAX(1,IY01),MIN(NMAJ,IY02)
            IF(IHEM.EQ.2) IBITNO = 1
            IF(IHEM.EQ.3) IBITNO = 3
            IF(BTEST(BMAJ(I,J,1,3),IBITNO)) THEN
            LINK = BMAJ(I,J,IHEM,2)
   10       IF(LINK.NE.NSTN .AND. LINK.NE.0)THEN
               IY = BCORD(IHEM,4,LINK)
               IX = BCORD(IHEM,5,LINK)
               XXX = (IX - 500000) * 0.1
               YYY = (IY - 500000) * 0.1
!               GMPBAR = 1.0 / (.5*(GMP0 + GMP(XXX,YYY)))
!               DLTX = GMPBAR*(XXX - X0)
!               DLTY = GMPBAR*(YYY - Y0)
               DLTX = XXX - X0
               DLTY = YYY - Y0
               DIST2 = NINT(DLTX*DLTX + DLTY*DLTY)
               IF (DIST2 .LE. DISTMAX) THEN
                    NSTX = MIN(NSTX+1,MAXNEIG)
!
                    JJ = NSTX
   20               IF (DSTLIST(JJ-1).GT.DIST2 .AND. JJ.GT.NSTX0) THEN
                       LIST(JJ) = LIST(JJ-1)
                       DSTLIST(JJ) = DSTLIST(JJ-1)
                       JJ = JJ-1
                       GO TO 20
                    ENDIF
                    LIST(JJ) = LINK
                    DSTLIST(JJ) = DIST2
                    IF (NSTX.GE.MAXNEIG) DISTMAX = DSTLIST(NSTX)
                 ENDIF
            ENDIF
            IF (LINK .NE. 0) THEN
              LINK = BCORD(IHEM,3,LINK)
              GOTO 10
            ENDIF
         ENDIF
   30    CONTINUE
   40 CONTINUE
!
      DO 80 I=1 , NSTX
         LINK = LIST(I)
         IF (LINK .NE. 0) THEN
           IY = BCORD(IHEM,4,LINK)
           IX = BCORD(IHEM,5,LINK)
!
           X(I) = (IX - 500000) * 0.1
           Y(I) = (IY - 500000) * 0.1
         ENDIF
         GMS(I) = GMP(X(I),Y(I))
         GMPBAR = 1.0 / (.5*(GMP0 + GMS(I)))
         DX(I) = GMPBAR*(X0 - X(I))
         DY(I) = GMPBAR*(Y0 - Y(I))
         RSQ(I) = DX(I)*DX(I) + DY(I)*DY(I)
         IF (ELEV0 .LT. -999.) THEN
           DELEV(I) = 0.
           ELEV(I) = 0.
         ELSE
           ELEV(I) = FLOAT(BCORD(1,5,LINK))
           DELEV(I) = ELEV(I) - ELEV0
         ENDIF
!       WRITE(6,702)X0,Y0,GMP0,GMS(I),GMPBAR
! 702   FORMAT('STNSCH X0=',e12.5,', Y0=',e12.5,', GMP0=',e12.5,', GMS=', &
!              e12.5,', GMPBAR=',e12.5)
   80 CONTINUE
!        WRITE(6,703)(RSQ(kkk),kkk=1,maxneig)
! 703    FORMAT('STNSCH RSQ ',5(e13.6,1x))
!
      RETURN
      END
