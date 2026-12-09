      subroutine linkbrp(BUFIN,LNMX,CMOT3,IDLTLO,NREPTOT,ITEMP,IOUTDER,                 &
                         ISTAT)
!
      include "impnone.cdk90"
!
      INTEGER ITEMP,IOUTDER,ISTAT,LNMX,NREPTOT
      INTEGER BUFIN(LNMX),IDLTLO(4,NREPTOT)
      CHARACTER *9 CMOT3(NREPTOT)
!
!AUTEUR   - C. CHARETTE  RPN NOV 91
!
!LANGAGE  - FORTRAN 77
      include "oalib.cdk90"
!
!ARGUMENTS-
!    E/S  - BUFIN    - TABLEAU CONTENANT UN ENREGISTREMENT DE BURP
!    E    - LNMX     - LONGUEUR DE BUFIN
!    E    - CMOT3    - LISTE DES STNID DES STATIONS SUR LE FICHIER PIVOT
!    E    - IDLTLO   - STNID,LAT,LON DES STATIONS SUR LE FICHIER PIVOT
!    E    - ITEMP    - UNIT NUMBER OF SCRATCH FILE HOLDING BURP RECORDS
!    E    - NREPTOT  - NOMBRE DE STATIONS DANS LE FICHIER PIVOT
!    E    - IOUTDER  - NUMERO D UNITE DU FICHIER DERIVATE DE SORTIE
!    E    - ISTAT    - INDICATEUR D ERREUR D EXECUTION
!
!MODULES
            INTEGER  MRBHDR,MRBUPD,MRFGET,MRFLOC,MRFPRM,MRFPUT
            EXTERNAL MRBHDR,MRBUPD,MRFGET,MRFLOC,MRFPRM,MRFPUT
!*
!
      INTEGER DATE,DX,DY,GFLGS,HANDLE,IDBURP,LATI,LONG,NSUP,SUP
      INTEGER DRCV,ELEV,I,IER,ISTN,NBLK,NXAUX,OARS,RUNN,TEMPS,XAUX
      INTEGER DUM1
      CHARACTER *9 STNID
!
      HANDLE = 0
      SUP    = 0
      XAUX   = 0
      NSUP   = 0
      NXAUX  = 0
      NSUP   = 0
      HANDLE = 0
!
      DO 100 ISTN = 1,NREPTOT
        DUM1 = IDLTLO(4,ISTN) - ((IDLTLO(4,ISTN)/100)/24)*2400
        HANDLE = MRFLOC(ITEMP,HANDLE,CMOT3(ISTN),IDLTLO(1,ISTN),                        &
                        IDLTLO(2,ISTN),IDLTLO(3,ISTN),-1,                               &
                        DUM1,SUP,NSUP)
!
!_______ESSAYER LA RECHERCHE A PARTIR DU DEBUT DU FICHIER
!
        IF(HANDLE .LT. 0 ) THEN
          DUM1 = IDLTLO(4,ISTN) - ((IDLTLO(4,ISTN)/100)/24)*2400
          HANDLE = MRFLOC(ITEMP,0,CMOT3(ISTN),IDLTLO(1,ISTN),                           &
                        IDLTLO(2,ISTN),IDLTLO(3,ISTN),-1,                               &
                        DUM1,SUP,NSUP)
        ENDIF
!
        IF(HANDLE .LT. 0 ) THEN
          WRITE(6,600) ISTN,CMOT3(ISTN),(IDLTLO(I,ISTN),I=1,3),DUM1
 600      FORMAT('LINKBRP-REPORT NOT AVAILABLE ON BURP FILE. ',                         &
                'ISTN=',I9,', ID=',A9,', IDTYP=',I3,', LAT=',I6,                        &
                ', LONG=',I6,', TIME=',I5.4)
          ISTAT = 0
          RETURN
        ENDIF
!
!
        IER    = MRFGET(HANDLE,BUFIN)
!        IER = MRBHDR(BUFIN,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,
!     1             ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
!
!        IF (NREPTOT .GE. 65535) THEN
!          OARS = 0
!        ELSE
!          OARS = ISTN
!        ENDIF
!        IER = MRBUPD(IOUTDER,BUFIN,-1,-1,'*********',-1,
!     1               -1,-1,-1,-1,-1,-1,-1,OARS,-1,
!     2               SUP,NSUP,XAUX,NXAUX)
        IER = MRFPUT(IOUTDER,0,BUFIN)
  100 CONTINUE
!
!_____NOW COPY THE RESUME RECORD
!
      HANDLE = MRFLOC(ITEMP,0,'>>*******',-1,-1,-1,-1,                                  &
                        -1,SUP,NSUP)
      IER    = MRFGET(HANDLE,BUFIN)
      IER = MRFPUT(IOUTDER,0,BUFIN)
      RETURN
      END
