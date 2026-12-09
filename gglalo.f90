      subroutine gglalo(IUOUT,NLATG,ILATH,ILG,IG1,ISTAT,                                &
                        NITRAV,CLIP,TARGET,DDUM1,FLD,BUFR,BUFI,                         &
                        FSTWRK,NPACK,IUGRID)
!
      include "impnone.cdk90"
      INTEGER IG1,ILG,ISTAT,IUOUT,NLATG,ILATH,NPACK,IUGRID
      INTEGER NITRAV(NLATG), BUFI(ILG)
      REAL    FLD(ILG,NLATG,2)
      REAL    DDUM1(NLATG),BUFR((ILG/2 +1)*(ILG/2 +1))
      REAL    FSTWRK(ILG,NLATG)
      CHARACTER *8 CLIP,TARGET
!
!AUTEUR   - C. THIBEAULT  C. CHARETTE JAN 86
!
!REVISION 001  C. THIBEAULT  AVR 91
!              CONVERTIR AUX FICHIERS STANDARDS 1989
!
!REVISION 002  C. THIBEAULT  NOV 91
!              RAJOUTER LE FACTEUR DE COMPRESSION COMME PARAMETRE DE
!              L'APPEL
!
!LANGAGE  - FORTRAN
!
!OBJET    - DEFINIT DEUX CHAMPS DE LAT ET LON QUI CORRESPONDENT A LA
!           LOCATION GEOGRAPHIQUE DE POINTS DE :
!             1. "TRAVAIL"   - GRILLE DE TRAVAIL
!             2. "TARGET" - GRILLE GAUSSIENNE DE SORTIE POUR L'ANALYSE
!                           FINALE
!           STORE DANS NITRAV LE NOMBRE DE POINTS PAR CERCLE DE LATITUDE
!           DE LA GRILLE "TRAVAIL"
      include "oalib.cdk90"
!
!ARGUMENTS
!
!   E     - IUOUT  - NO. DU FICHIER DE SORTIE
!   E     - NLATG  - NOMBRE DE LATITUDE GLOBALE
!   E     - ILATH  - NOMBRE DE LATITUDE HEMISPHERIQUE
!   E     - ILG    - NOMBRE DE POINTS SUR CERCLE DE LATITUDE
!   E     - IG1    - TYPE DE GRILLE (IG1=1-H.N., IG1=2-H.S.,
!                                    IG1=0-GLOBALE)
!  E/S    - ISTAT  - INDICATEUR D'ERREUR
!   S     - NITRAV - VECTEUR CONTENANT LE NOMBRE DE POINTS SUR CHAQUE
!                    CERCLE DE LATITUDE DE LA GRILLE D'ANALYSE
!   E     - CLIP   - CLE POUR DEFINIR LAT LON DE LA GRILLE D'ANALYSE
!                    DE TRAVAIL
!   E     - TARGET - CLE POUR DEFINIR LAT-LON DE LA GRILLE D'ANALYSE
!                    FINALE
!   E     - DDUM1  - VECTEUR DE TRAVAIL POUR S.S. GRGG
!   E     - FLD    - VECTEUR DE TRAVAIL POUR LAT, LONG
!   E     - NPACK  - FACTEUR DE COMPRESSION
!
            INTEGER  FSTECR
            EXTERNAL FSTECR,GRGG,SENDMSG,RDCDGG
!*
!--------------------------------------------------------------------
!
      INTEGER IER,J,NIMIN,NITRL,NJMIN,NJTRL,RDCDIM
      INTEGER IG1TAR,IG2TAR,IG3TAR,IG4TAR,I,DIM
      REAL    TOL
      CHARACTER *1 CGRTTAR
      LOGICAL QTABLE
      DATA TOL /0.0002/
!
!
!
!_____COMPUTES LIMITS OF TRIAL AND TARGET
!
      NITRL = ILG
      NJTRL = NLATG
      CGRTTAR = 'G'
!
      IF (IG1.EQ.0 .AND. TARGET.EQ.'GLOBAL') THEN
        NIMIN = ILG
        NJMIN = NLATG
        IG1TAR = 0
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
      ELSE IF (IG1.EQ.0 .AND. TARGET.EQ.'NORD') THEN
        NIMIN = ILG
        NJMIN = ILATH
        IG1TAR = 1
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
      ELSE IF (IG1.EQ.1 .AND. TARGET.EQ. 'NORD')THEN
        NIMIN=ILG
        NJMIN=ILATH
        IG1TAR = 1
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
      ELSE IF (IG1.EQ.0 .AND. TARGET.EQ.'SUD') THEN
        NIMIN = ILG
        NJMIN = ILATH
        IG1TAR = 2
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
      ELSE IF (IG1.EQ.2 .AND. TARGET.EQ.'SUD') THEN
        NIMIN = ILG
        NJMIN = ILATH
        IG1TAR = 2
        IG2TAR = 0
        IG3TAR = 0
        IG4TAR = 0
      ELSE
        WRITE(6,*) ' GGLALO- IG1 OU CLE *TARGET* NON VALIDE',IG1,TARGET
        ISTAT = 0
        CALL SENDMSG('OA','GGLALO- IG1-OU CLE *TARGET* NON VALIDE',                     &
                     1,'NON')
        RETURN
      ENDIF
!
      CALL GRGG(FLD(1,1,1),FLD(1,1,2),NIMIN,NJMIN,DDUM1,IG1TAR)
      IER =FSTECR(FLD(1,1,1),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN,                      &
                  1,0,0,0,'C','LA','TARGET',CGRTTAR,IG1TAR,IG2TAR,                      &
                  IG3TAR,IG4TAR,1,.TRUE.)
      IER =FSTECR(FLD(1,1,2),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN,                      &
                  1,0,0,0,'C','LO','TARGET',CGRTTAR,IG1TAR,IG2TAR,                      &
                  IG3TAR,IG4TAR,1,.TRUE.)
!
      IF (CLIP .EQ. 'NON') THEN
        WRITE(IUGRID)CGRTTAR
        WRITE(IUGRID)NJMIN
!
        DO 10 J=1,NJMIN
          NITRAV(J) = NIMIN
   10   CONTINUE
        WRITE(IUGRID) NITRAV
        DIM = NIMIN*NJMIN
        WRITE(IUGRID) DIM
        DO 11 J=1,NJMIN
          DO 11 I=1,NIMIN
            FSTWRK(I,J) = FLD(I,J,1)
 11     CONTINUE
        WRITE(IUGRID)FSTWRK
        DO 12 J=1,NJMIN
          DO 12 I=1,NIMIN
            FSTWRK(I,J) = FLD(I,J,2)
 12     CONTINUE
        WRITE(IUGRID)FSTWRK
      ELSE IF (CLIP .EQ. 'OUI') THEN
        QTABLE = .TRUE.
        CALL RDCDGG(FLD(1,1,1),FLD(1,1,2),NIMIN,NJMIN,QTABLE,DDUM1,                     &
                    NITRAV,IG1TAR,TOL,RDCDIM,BUFR,BUFI)
        IF ((RDCDIM/2)*2 .NE. RDCDIM) THEN
          WRITE(6,*)' GGLALO. RDCDIM IMPAIR ',RDCDIM
          ISTAT = 0
          CALL SENDMSG('OA',' GGLALO- RDCDIM NON VALIDE',1,'NON')
          RETURN
        ELSE
          WRITE(IUGRID)CGRTTAR
          WRITE(IUGRID)NJMIN
          WRITE(IUGRID) NITRAV
          WRITE(IUGRID) RDCDIM
          DO 14 J=1,RDCDIM
            FSTWRK(J,1) = FLD(J,1,1)
 14       CONTINUE
          WRITE(IUGRID)FSTWRK
          DO 16 J=1,RDCDIM
            FSTWRK(J,1) = FLD(J,1,2)
 16       CONTINUE
          WRITE(IUGRID)FSTWRK
        ENDIF
      ELSE
        WRITE(6,*)' GGLALO- CLE *CLIP* NON VALIDE ',CLIP
        ISTAT = 0
        CALL SENDMSG('OA',' GGLALO- CLE *CLIP* NON VALIDE',1,'NON')
        RETURN
      ENDIF
!
      RETURN
      END
