!
!**S/P  SFCEXT - DECODE LES RAPPORTS DU FICHIER DES DONNEES DERIVATE
!                EN SURFACE. DETERMINE LES RAPPORTS ACCEPTABLES SELON
!                LE TYPE DE L ANALYSE. PREPARE LE FICHIER DE POINTAGE.
!                COMPACTE LES DONNEES DECODEES POUR LE FICHIER PIVOT.
!                IMPRIME DIVERS TABLEAUX D INFORMATION SUR LES
!                RAPPORTS ET LES DONNEES ACCEPTEES.
!
      subroutine sfcext(BOBS,BCOORD,MOT15,CMOT3,NOEMAJ,D60KM,DGRW,                      &
                         PI,PJ,WIDTKM,LSTTYP,LSTREP,BUFIN,BUFOUT,                       &
                         LNMX,IPOSIT,INDERV,IOUTDER,NREPTOT,NUMREP,                     &
                         MAXPLAC,NLRES,LVRES,LVSTA,NLSTA,                               &
                         NITRL,NJTRL,CITRES,IG1TRL,IG2TRL,IG3TRL,                       &
                         IG4TRL,CGTPMIN,IG1MIN,IDLTLO,XLIM,                             &
                         CDERSFC,CPOISFC,EXTFLG,ISTAT)
!
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER IPOSIT,INDERV,IOUTDER,NREPTOT,NUMREP,MAXPLAC,NLRES,NLSTA
      INTEGER IG1MIN,IG1TRL,IG2TRL,IG3TRL,IG4TRL,LNMX,ISTAT,NITRL,NJTRL
      INTEGER BOBS(12,NUMREP)
      INTEGER BCOORD(3,5,NUMREP),IDLTLO(4,NUMREP),MOT15(NUMREP)
      INTEGER BUFIN(LNMX),BUFOUT(LNMX),LVRES(NLRES),LVSTA(NLSTA)
      REAL    D60KM,DGRW,PI,PJ,WIDTKM
      REAL    XLIM(*),EXTFLG(NUMREP)
      CHARACTER *1 CGTPMIN
      CHARACTER *9 CDERSFC,CPOISFC,CMOT3(NUMREP)
      CHARACTER *4 CITRES(ITEMS)
!
!
!AUTHOR   - B. BRASNETT AND C. CHARETTE  JAN. 92
!
!REVISION 001 - ADD DECODING OF DEWPOINT TEMPERATURE AND ENCODING
!               OF DEWPOINT DEPRESSION ON OUTPUT DERIVATE
!
!LANGUAGE - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    O    - BOBS    - DONNEES COMPACTEES (VOIR PACDATA POUR DESCRIPTION)
!    O    - BCOORD  - COORDONNEES SUR CHAQUE STATION
!    O      MOT15   - INFO POUR SUPEROBBING DES RAPPORTS
!                     (=0 POUR RAPPORT A NE PAS CONSIDERER POUR SUPOBS)
!    O    - CMOT3   - STNID DE CHAQUE STATION SELECTIONNEE
!    I      NOEMAJ  - TABLEAU(NMAJ,NMAJ) DES NOEUDS MAJEURS
!    I    - D60KM   - RESOLUTION DE LA GRILLE MAJEURE PS A 60N EN KM
!    I    - DGRW    - ORIENTATION DE LA GRILLE MAJEURE
!    I    - PI,PJ   - COORDONNEES X,Y DU POLE DANS LA GRILLE MAJEURE
!    I    - WIDTKM  - DISTANCE ENTRE LE POLE ET LE BORD DE LA GRILLE
!                     MAJEURE (KM). GRILLE CENTREE SUR LE POLE
!    O    - LSTTYP  - TABLEAU DES RAPPORTS ACCEPTES PAR IDTYP
!    O    - LSTREP  - TABLEAU DES DONNEES ACCEPTEES PAR ITEM, PAR NIVEAU
!    I    - BUFIN   - TABLEAU POUR STORER UN ENREGISTREMENT
!                     LU DE DERIVATE ENTREE
!    I    - BUFOUT  - TABLEAU POUR STORE UN ENREGISTREMENT A ECRIRE
!                     SUR DERIVATE SORTIE
!    I    - LNMX    - LONGUEUR MAXIMALE D UN ENREGISTREMENT DE DERIVATE
!    O    - IPOSIT  - POINTEUR D UN RAPPORT DANS LA LISTE DES DONNEES
!                     COMPACTEES(VOIR DOC DANS OAFYL ET PACDATA)
!    I    - INDERV  - NUMERO D UNITE FICHIER DERIVATE ENTREE
!    I    - IOUTDER - NUMERO D UNITE FICHIER DERIVATE SORTIE
!    O    - NREPTOT - NOMBRE DE RAPPORTS ACCEPTES
!    I    - NUMREP  - NOMBRE MAXIMUM DE RAPPORTS A ACCEPTER
!    I    - MAXPLAC - ESPACE MAXIMALE MEMOIRE (NUMREP*NOMBRE DE NIVEAUX)
!    I    - NLRES   - NOMBRE DE NIVEAUX DE RESIDUS A CONSIDERER
!    I    - LVRES   - LISTE DES NIVEAUX DE RESIDUS EN MB
!    I    - LVSTA   - LISTE DES NIVEAUX DE STATISTIQUES
!    I    - NLSTA   - NOMBRE DE NIVEAUX DE STATISTIQUES
!    I    - NITRL   - DIMENSION-X DU CHAMP D ESSAI
!    I    - NJTRL   - DIMENSION-Y DU CHAMP D ESSAI
!    I    - IG1TRL  - DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
!    I    - IG2TRL  - DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
!    I    - IG3TRL  - DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
!    I    - IG4TRL  - DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
!    I    - CGTPMIN - TYPE DE LA GRILLE DE TRAVAIL (GRILLE MINEURE)
!    I    - IG1MIN  - DESCRIPTEUR DE LA GRILLE DE TRAVAIL
!    I    - XLIM    - QUATRE PARAMETRES DEFINISSANT DES LARGEURS
!                   - DE BANDES OU  AUCUNE EXTRACTION DE DONNEES
!                     NE SERA FAITE (ANALYSE REGIONALE)
!    I    - CDERSFC - ETIQUETTE DU FICHIER DERIVATE ENTREE
!    I    - CPOISFC - ETIQUETTE DU FICHIER DERIVATE SORTIE
!    I/O  - ISTAT   - INDICATEUR D ERREUR D EXECUTION
!
            INTEGER  IDTYPOA,MRBCVT,MRBADD,MRBCOL
            INTEGER  MRBDCL,MRBHDR,MRBINI,MRBLOC,MRBPRM,MRBXTR,MRBTYP
            INTEGER  MRBUPD,MRFGET,MRFGOR,MRFLOC,MRFPRM,MRFPUT,MRFOPC
            EXTERNAL IDTYPOA
            EXTERNAL MRBDCL,MRBHDR,MRBINI,MRBLOC,MRBPRM,MRBXTR,MRBTYP
            EXTERNAL MRBUPD,MRFGET,MRFGOR,MRFLOC,MRFPRM,MRFPUT,MRBCOL
            EXTERNAL PACSTN,SENDMSG,MRBCVT,MRFOPC,MRBADD
            EXTERNAL SFCDECO,ALTXGRP,LIMITE,TABLE,RGOPTC
!*
!---------------------------------------------------------------------
!
!
!
      include "cdflags.cdk90"
!------------------------------------------------------------------
!
      include "maxres.cdk90"
      include "valxy2.cdk90"
!
      include "brpparm.cdk90"
      include "brpelem.cdk90"
!
      INTEGER LSELM(MXELM),ELDOUT(MXELM),ELMOUT(MXELM)
      INTEGER MARKER(MXELM*MXVAL*MXNT)
      INTEGER ELDALT(MXELM),ELMALT(MXELM),DATAELM(MXELM),ELMARK(MXELM)
      INTEGER INDIDT,INDLAT,INDLON,HRSTN,LATSTN,LONSTN,NSCAN,HOLDCLN
      INTEGER MARIALT(MXELM*MXVAL*MXNT),TBVALD(MXELM*MXVAL*MXNT)
      INTEGER I,IDTYP,IER,IT,LATTROP,HR,LEV,L,YEAR,MONTH,DAY,JULI,JUL50
      INTEGER NP,NPOP,NRJLALO,ICLGRP,ICLNO,NR,NRAPP,NTOT,ICOUNT
      INTEGER HANDCL,LATCL(MAXREP),LONCL(MAXREP)
      INTEGER DATE,DX,DY,HANDLE,IDBURP,LATI,LONG,LNGR,NSUP,SUP
      INTEGER DRCV,ELEV,GFLGS,GFLENR,NBLK,NXAUX,OARS,RUNN,TEMPS,XAUX
      INTEGER BDESC,BFAM,BIT0,BKNO,BKNOUT,BLK0,BTYP,BTYPDS,DATYP
      INTEGER BITEVA,BITEXT,BTYPMS,NBITD,NBITM,BTYPD,BTYPM
      INTEGER DATYPD,CSTAT,NELDA,NELDS,NELMA,NTDA,NTDS,NVALDS
      INTEGER LNAT,LSTYP,LTYP,NELMX,NTX,NVALX,MINONE
      INTEGER LSTREP(MAXIDTP,ITEMS,MAXLEV),LSTTYP(MAXIDTP)
      INTEGER NOEMAJ(NMAJ*NMAJ,3,3)
      INTEGER DATEX,DXX,DYX,TEMPSX,GFLGSX,NELDO,NVALDO,BITVUOA,BITLAND
      INTEGER NATDATA,NATMARK,TYPGLOB,TYPRGNL,DBLKNO,MBLKNO,TYPVUOA
      INTEGER NATMDAT,NATMMAR,TYPSATG,TYPSATR,NATDA3D
      REAL    DONIALT(MXELM*MXVAL*MXNT)
      REAL    BDATA(MXELM),DUMMY
      REAL    DLO,DLT,DGRWTRL,D60TRL,XMSDATA,PITRL,PJTRL
      REAL    XLIM1,XLIM2,YLIM1,YLIM2
!
      INTEGER MXQLIM
!      PARAMETER (MXQLIM=MAX(MAXREP,MXNT))
!
!     TEMPORAIRE POUR CONTOURNER LE PROBLEME
!
      PARAMETER (MXQLIM=MXNT)
!
      LOGICAL QCLUST,QDCLUS,QGROUP,QLIM(MXQLIM)
      LOGICAL QRJENR,QPROB,QPROFIL,QDATA,QDELETE,QGLOBAL,QLAND
      LOGICAL BTEST,QSUDONE,QSET
      CHARACTER *9 CIDENT,STNID
!
      include "bitdecl.cdk90"
!
      DATA LATTROP, MINONE / 20 , -1/
      DATA INDIDT, INDLAT, INDLON, NATDATA, NATMARK, TYPGLOB, TYPRGNL                   &
          /    -1,     -1,     -1,       0,       3,       4,       5/
      DATA NATMDAT,NATMMAR,TYPSATG,TYPSATR,NATDA3D                                      &
          /      4,      7,     68,     69,      6/
      DATA BITEXT,BITEVA,BITVUOA,BITLAND / 5, 8, 12, 0/
!----------------------------------------------------------------
!
!
!
      QSUDONE = .FALSE.
      QSET = .TRUE.
      HANDLE = 0
      HOLDCLN = 0
      SUP    = 0
      XAUX   = 0
      NSUP   = 0
      NXAUX  = 0
      WRITE(6,*)' SFCEXT-D60KM ',D60KM
      CSTAT = MRFOPC('MSGLVL','WARNING')
!
      DO 10 L=1,MAXLEV
      DO 10 I=1, MAXIDTP
      DO 10 IT =1,ITEMS
        LSTREP(I,IT,L) = 0
   10 CONTINUE
!
!_____LEV IS THE LEVEL INDEX.  FOR THIS APPLICATION (SURFACE
!     ANALYSIS) ALL DATA IS SINGLE LEVEL, AND THE ANALYSIS TREATS
!     THE DATA LIKE 1000MB DATA
!
      LEV = 0
      DO 15 L=1,NLRES
        IF (LVRES(L) .EQ. 1000) LEV = L
 15   CONTINUE
      IF (LEV .NE. 1) THEN
        CALL SENDMSG('OA','SFCEXT - LVRES MUST BE 1000 FOR SFC OA',                     &
                     1,'NON')
        ISTAT = 0
        RETURN
      ENDIF
!
      IPOSIT = 1
      NTOT = 0
      NREPTOT = 0
      QGLOBAL = .FALSE.
      IF (CGTPMIN .EQ. 'G' .OR. CGTPMIN .EQ. 'B') QGLOBAL = .TRUE.
!
!_____GRILLE IMPOSSIBLE
!
      IF (CGTPTRL.NE.'G' .AND. CGTPTRL.NE.'N' .AND.                                     &
          CGTPTRL.NE.'Z' .AND. CGTPTRL.NE.'B' .AND. CGTPTRL .NE. 'U') THEN
        CALL SENDMSG('OA','SFCEXT-TYPE DE GRILLE TRIAL IMPOSSIBLE',                     &
                     1,'NON')
        ISTAT = 0
        RETURN
      ENDIF
!
!_____GRILLE TRIAL GLOBALE
!
      IF (CGTPTRL .EQ. 'G' .OR. CGTPTRL .EQ. 'B') THEN
        XLIM1 = 0.
        XLIM2 = 360.
        IF ((CGTPMIN.EQ.'G' .OR. CGTPMIN .EQ. 'B') .AND.                                &
                                                  IG1MIN.EQ.0) THEN
          YLIM1 = -90.
          YLIM2 =  90.
        ELSE IF((CGTPMIN.EQ.'G' .OR. CGTPMIN .EQ. 'B') .AND.                            &
                                                  IG1MIN.EQ.1) THEN
          YLIM1 = -FLOAT(LATTROP)
          YLIM2 =  90.
        ELSE IF((CGTPMIN.EQ.'G' .OR. CGTPMIN .EQ. 'B') .AND.                            &
                                                  IG1MIN.EQ.2) THEN
          YLIM1 = -90.
          YLIM2 =  FLOAT(LATTROP)
        ELSE IF(CGTPMIN.EQ.'N' .OR. CGTPMIN.EQ.'Z' .OR.                                 &
                CGTPMIN.EQ.'Y')    THEN
          YLIM1 = -FLOAT(LATTROP)
          YLIM2 = 90.
        ELSE
          CALL SENDMSG('OA','SFCEXT-TYPE DE GRILLE TRAVAIL IMPOSSIBLE',                 &
                       1,'NON')
          ISTAT = 0
          RETURN
        ENDIF
      ENDIF
!
!_____GRILLE TRIAL HEMISPHERIQUE NORD
!
      IF (CGTPTRL .EQ. 'N') THEN
        XLIM1 = 1.0
        XLIM2 = NITRL
        YLIM1 = 1.0
        YLIM2 = NJTRL
!
        PJTRL   = IG1TRL/10.
        PITRL   = IG2TRL/10.
        D60TRL  = IG4TRL*100.
        DGRWTRL = IG3TRL/100.
      ELSE IF(CGTPTRL .EQ. 'Z' .OR. CGTPTRL .EQ. 'U') THEN
!
!_______CGTYPX IS A DESCRIPTOR OF THE REFERENCE GRID FOR THE TRIAL
!       GRID (E.G. EFR GRID USES A REFERENCE GRID WHICH IS POLAR
!       STEREOGRAPHIC)
!
        IF (CGTYPX .EQ. 'E' .OR. CGTYPX .EQ. 'F') THEN
          XLIM1 = 0.
          XLIM2 = 360.
          YLIM1 = -90.
          YLIM2 =  90.
        ELSEIF (CGTYPX .EQ. 'N') THEN
!
!_______ON AJUSTE LA REGION D'EXTRACTION PAR RAPPORT AU CADRE
!       DE LA GRILLE 'Z' AVEC QUATRE LARGEURS DE BANDE PASSER PAR
!       LE PROGRAMME OAFYL XLIM(1)..(4) SONT RESPECTIVEMENT
!       LES LARGEURS DES COTES OUEST, EST, SUD, NORD.
!
          XLIM1 = X(1) + XLIM(1)
          XLIM2 = X(NITRL) - XLIM(2)
          YLIM1 = Y(1) + XLIM(3)
          YLIM2 = Y(NJTRL) - XLIM(4)
          DGRWTRL = DGRW
          WRITE(6,*)'DGRWTRL,XLIM1,XLIM2,YLIM1,YLIM2',DGRWTRL,XLIM1,                    &
                    XLIM2,YLIM1,YLIM2
        ELSE
          WRITE(6,605)CGTPTRL,CGTYPX
        ENDIF
      ENDIF
!
!_____LOOP OVER INPUT DATA FILE
!     TOP OF LOOP
!
      NRJLALO = 0
      HANDLE  = 0
      ICOUNT  = 0
      XMSDATA = 0.
      IER     = MRFGOR('MISSING',XMSDATA)
   20 HANDLE = MRFLOC(INDERV,HANDLE,'*********',-1,-1,-1,-1,-1,SUP,NSUP)
      IF(HANDLE .LT. 0 ) GO TO 400
      QCLUST  = .FALSE.
      QDCLUS  = .FALSE.
      QGROUP = .FALSE.
!
      IER = MRFGET(HANDLE,BUFIN)
      IER = MRBHDR(BUFIN,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,                      &
                   ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
      IF (STNID(1:2) .NE. '>>') ICOUNT = ICOUNT + 1
!
!_____SUMMARY RECORD
!
      IF(STNID(1:2) .EQ. '>>') THEN
        WRITE(6,665) DATE,TEMPS,STNID
        IER = MRBUPD(IOUTDER,BUFIN,-1,-1,CPOISFC,-1,-1,-1,-1,-1,-1,                     &
                     -1,-1,-1,-1,SUP,NSUP,XAUX,NXAUX)
        IF (.NOT. QSUDONE) THEN
          IER = MRFPUT(IOUTDER,0,BUFIN)
          QSUDONE = .TRUE.
          WRITE(6,670) DATE,TEMPS,CPOISFC
        ENDIF
        GO TO 20
      ENDIF
!
      NRAPP     = 1
      LATCL(1) = LATI
      LONCL(1) = LONG
!
!_____VERIFIER SI ON A UN ENR. DE RAPPORTS GROUPES
!
      IF(STNID(1:1) .EQ. '^') QGROUP = .TRUE.
!
!_____VERIFIER SI ON A UN 'CLUSTER'
!
!     DY   = NUMBER OF REPORTS REMAINING IN CLUSTER
!     DX   = CLUSTER NUMBER
!     OARS = NUMERO DU GROUPE DE 'CLUSTER'
!
!     SI LES 16 BITS RESERVES POUR OARS SONT A '1',
!     LE RAPPORT N EST PAS MEMBRE D UN 'CLUSTER'
!
!      IF(OARS  .LT. 2**16 - 1) THEN
      IF (DX  .NE. 0) THEN
        NRAPP  = DY + 1
        ICLNO  = DX
        ICLGRP = OARS
        QCLUST = .TRUE.
!
!_______EXTRAIRE LAT, LON DES MEMBRES DU 'CLUSTER'
!       ASSUME QUE LES RAPPORTS SE SUIVENT SUR LE FICHIER
!
        HANDCL   = HANDLE
        DO 30 NR = 2,NRAPP
          HANDCL = MRFLOC(INDERV,HANDCL,'*********',-1,-1,-1,                           &
                          -1,-1,SUP,NSUP)
           IF(HANDCL .LT. 0 ) GO TO 400
           IER  = MRFPRM(HANDCL,STNID,IDBURP,LATCL(NR),LONCL(NR),                       &
                         DXX,DYX,DATEX,TEMPSX,GFLGSX,SUP,NSUP,LNGR)
   30   CONTINUE
      ENDIF
!
!_____VERIFIER SI LE RAPPORT SIMPLE EST A L INTERIEUR DU DOMAINE.
!     VERIFIER SI LES MEMBRES DU 'CLUSTER' SONT A L INTERIEUR DU
!     DOMAINE.
!
      IF(.NOT.QGROUP) THEN
        IF (EXTFLG(ICOUNT) .LT. -99998.) THEN
          NRJLALO = NRJLALO + 1
          QLIM(1) = .TRUE.
        ELSE
          CALL LIMITE(DUMMY,1,1,1,0,NRAPP,NRJLALO,INDLAT,INDLON,LATCL,                  &
                      LONCL,QLIM,QGROUP,QCLUST,QDCLUS,LATTROP,CGTPTRL,                  &
                      CGTYPX,D60TRL,DGRWTRL,PITRL,PJTRL,XLIM1,XLIM2,                    &
                      YLIM1,YLIM2)
        ENDIF
      ENDIF
!
      DO 300 NR = 1,NRAPP
        IF(NR.GT.1) THEN
          HANDLE = MRFLOC(INDERV,HANDLE,'*********',                                    &
                          -1,-1,-1,-1,-1,SUP,NSUP)
          IER    = MRFGET(HANDLE,BUFIN)
        ENDIF
        NPOP   = 1
        IF(.NOT.QGROUP) QLIM(1) = QLIM(NR)
        NELDA  = 1
        NTDA   = 1
        NELDS  = 1
        NVALDS = 1
        LTYP   = 0
        LNAT   = 0
        LSTYP  = 0
!
        DO 210 I = 1,MXELM
          ELDALT(I) = -1
          ELMALT(I) = -1
          ELDOUT(I) = -1
          ELMOUT(I) = -1
          DATAELM(I) = -1
          ELMARK(I) = -1
          BDATA(I) = XMSDATA
          MARKER (I) = 0
  210   CONTINUE
!
        IER  = MRFPRM(HANDLE,STNID,IDBURP,LATI,LONG,DX,DY,                              &
                      DATE,TEMPS,GFLGS,SUP,NSUP,LNGR)
!
        GFLENR = GFLGS
!
!_______DECODER L'IDTYP ET VERIFIER S'IL EST VALIDE
!
        IDTYP = IDTYPOA(IDBURP)
        IF(IDTYP .EQ. 63 ) THEN
          WRITE(6,*)' SFCEXT-**ATTN**-INVALID BURP IDTYP-',                             &
                    'STN-ID-LAT-LON ', STNID,IDBURP,LATI,LONG
          IER  = MRFPUT(IOUTDER,0,BUFIN)
          GO TO 300
        ENDIF
!
        IF(BTEST(GFLGS,BITEVA)) THEN ! STATION A EVALUER
          WRITE(6,*)' SFCEXT-**ATTN**-STATION A EVALUER-',                              &
                    'STN-ID-LAT-LON ', STNID,IDBURP,LATI,LONG
          IER    = MRFPUT(IOUTDER,0,BUFIN)
          GO TO 300
        ENDIF
!
!_______USE TYPES 7 AND 8 (SATEMS AND SATOBS) ONLY IF OVER WATER AND
!       ONLY IN THE SST ANALYSIS
!
        QLAND = BTEST(GFLGS,BITLAND)
        IF (IDTYP .EQ. 7 .OR. IDTYP .EQ. 8) THEN
          IF (CITRES(4) .EQ. 'TS' .OR. CITRES(4) .EQ. 'TT2M') GO TO 300
          IF (QLAND .AND. CITRES(4) .EQ. 'TM') THEN
            GO TO 300
          ENDIF
        ENDIF
!
        IER = MRBHDR(BUFIN,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,                    &
                     ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
!
!_______VALIDITY TEST FOR THE NATURE, TYPE AND SUB-TYPE OF THE BLOCK.
!       FOR SURFACE APPLICATIONS, THE NATURE MUST BE (IN BINARY)
!       0000 FOR DATA, OR 0011 FOR MARKERS.  THE TYPE MUST BE:
!       0000100 SURFACE GLOBAL, OR 0000101 SURFACE REGIONAL, EXCEPT
!       FOR SATEMS AND SATOBS FOR WHICH THE TYPE IS 1000100 (GLOBAL)
!       AND 1000101 (REGIONAL)
!
        QPROFIL = .FALSE.
        QPROB   = .FALSE.
        QDATA   = .FALSE.
        DBLKNO  = 0
        MBLKNO  = 0
        DO 270 I = 1,NBLK
          BLK0 = I-1
          BKNO = MRBLOC(BUFIN,-1,-1,-1,BLK0)
          IER  = MRBPRM(BUFIN,BKNO,NELMX,NVALX,NTX,BFAM,BDESC,BTYP,                     &
                        NBITD,BIT0,DATYP)
          IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
!
!_________BLOCKS CODED AS MULTI-LEVEL (LNAT GE 4) CONTAIN PRESENT WX,
!         OR CLOUD, ETC. SINCE THESE ELEMENTS ARE NOT NEEDED BY THE
!         ANALYSIS, THEY WILL BE IGNORED FOR NOW, AND WRITTEN TO THE
!         OUTPUT FILE LATER.  THE EXCEPTION IS FOR SATEMS, WHICH ARE
!         MULTI-LEVEL IN NATURE AND MUST BE HANDLED AS A SPECIAL CASE.
!         INFO BLOCKS (LNAT=1) CONTAIN NO ESSENTIAL INFORMATION FOR THE
!         SURFACE OA AND ARE BYPASSED
!
          IF (LNAT .NE. 1) THEN
            IF (LNAT .LT. 4) THEN
              IF (NVALX .NE. 1) QPROFIL = .TRUE.
              IF((LTYP .EQ. TYPGLOB .OR. LTYP .EQ. TYPSATG .OR.                         &
                  LTYP .EQ. TYPRGNL .OR. LTYP .EQ. TYPSATR) .AND.                       &
                 LSTYP.EQ.0) THEN
                TYPVUOA = LTYP + 4
                IF(LNAT .EQ. NATDATA) THEN
                  QDATA = .TRUE.
                  DBLKNO = BKNO
                ELSEIF(LNAT .EQ. NATMARK) THEN
                  MBLKNO = BKNO
                ELSE
                  QPROB = .TRUE.
                ENDIF
              ELSE
                QPROB = .TRUE.
              ENDIF
            ELSE
              IF (IDTYP .EQ. 7) THEN
                IF((LTYP .EQ. TYPSATG .OR. LTYP .EQ. TYPSATR) .AND.                     &
                   LSTYP.EQ.0) THEN
                  TYPVUOA = LTYP + 4
                  IF(LNAT .EQ. NATMDAT) THEN
                    QDATA = .TRUE.
                    DBLKNO = BKNO
                  ELSEIF(LNAT .EQ. NATMMAR) THEN
                    MBLKNO = BKNO
                  ELSE
                    QPROB = .TRUE.
                  ENDIF
                ELSE
                  QPROB = .TRUE.
                ENDIF
              ELSEIF(IDTYP .EQ. 13) THEN
                IF (LNAT .EQ. NATDA3D) THEN
                  QDATA = .TRUE.
                  DBLKNO = BKNO
                  TYPVUOA = LTYP + 4
                ELSE
                  QPROB = .TRUE.
                ENDIF
              ENDIF
            ENDIF
          ENDIF
 270    CONTINUE
        IF (QDATA .AND. (.NOT. QPROB) .AND. (.NOT. QPROFIL)) THEN
!
!_________EXTRACT MARKER
!
          IF(MBLKNO .GT. 0 ) THEN
            IER  = MRBPRM(BUFIN,MBLKNO,NELMA,NVALDS,NTDS,BFAM,                          &
                          BDESC,BTYPMS,NBITM,BIT0,DATYP)
            IER  = MRBXTR(BUFIN,MBLKNO,LSELM,MARKER)
            IER  = MRBDCL(LSELM,ELMARK,NELMA)
          ELSE
            WRITE(6,*)' SFCEXT-NO MARKER BLOCK FOR STATION-',                           &
                      STNID,IDTYP,LATI,LONG
          ENDIF
!
!_________EXTRACT DATA
!
          IER  = MRBPRM(BUFIN,DBLKNO,NELDS,NVALDS,NTDS,BFAM,BDESC,                      &
                        BTYPDS,NBITD,BIT0,DATYP)
          IER  = MRBXTR(BUFIN,DBLKNO,LSELM,TBVALD)
          IER  = MRBCVT(LSELM,TBVALD,BDATA,NELDS,NVALDS,NTDS,0)
          IER  = MRBDCL(LSELM,DATAELM,NELDS)
          NVALDO = NVALDS
          IF (BFAM .NE. 0) THEN
            WRITE(6,660)STNID,BFAM,NBLK
          ENDIF
!
!_______VERIFIER SI TOUT L ENREGISTREMENT EST A L EXTERIEUR DES LIMITES
!
          QRJENR = .TRUE.
          DO 290 NP = 1,NPOP
            IF(.NOT.QLIM(NP)) QRJENR = .FALSE.
 290      CONTINUE
!
          IF(QRJENR) THEN
!
!_________IF THE REPORT IS OUTSIDE THE DOMAIN, SET FLAG
!
            GFLGS = IBSET(GFLGS,BITEXT)
            IER = MRBUPD(IOUTDER,BUFIN,-1,GFLGS,'*********',-1,                         &
                         -1,-1,-1,-1,-1,-1,-1,-1,-1,                                    &
                         SUP,NSUP,XAUX,NXAUX)
            IER = MRFPUT(IOUTDER,0,BUFIN)
            GO TO 300
          ENDIF
          YEAR = DATE/10000
          MONTH = (DATE - YEAR*10000)/100
          DAY = DATE - YEAR*10000 - MONTH*100
          CALL JDATEC(JULI,YEAR,MONTH,DAY)
          CALL JDATEC(JUL50,1950,1,1)
          HR = (JULI - JUL50)*2400 + TEMPS
!
!_______DECODE THE GROUPED REPORTS FIRST
!
          DO 200 NP=1,NPOP
            IF(QGROUP) THEN
              GFLGS = GFLENR
              CALL ALTXGRP(TBVALD,DONIALT,MARIALT,ELDALT,ELMALT,                        &
                           NELDA,NELMA,NTDA,BDATA,MARKER,                               &
                           DATAELM,ELMARK,NP,CIDENT,DLT,DLO,HR,NELDS)
              NELDO = NELDS
              NELMA = NELDS - 1
              NVALDO = 1
              DO 140 I = 1,MXELM
                ELDOUT(I) = DATAELM(I)
                ELMOUT(I) = ELMARK(I)
  140         CONTINUE
            ELSE
              CIDENT = STNID
              DLT = FLOAT(LATI)/100.0-90.
              DLO = FLOAT(LONG)/100.0
            ENDIF
!
            GFLGS = IBSET(GFLGS,BITVUOA)
!            IF (.NOT. QGLOBAL) RUNN = IBSET(RUNN,7)
            IF (.NOT. QGLOBAL) RUNN = IBSET(RUNN,6)
            DATYPD = 2
            BTYPD = MRBTYP(NATDATA,TYPVUOA,LSTYP,MINONE)
            BTYPM = MRBTYP(NATMARK,TYPVUOA,LSTYP,MINONE)
            IF (.NOT.QLIM(NP))  THEN
!
!
!___________DECODE MSL PRESSURE
!           DECODE WIND DIRECTION AND SPEED (DDDSP) CONVERT TO U,V VECTOR
!           DECODE TEMPERATURE AND DEW-POINT DEPRESSION (TPDPD)
!           DECODE SST OR SNOW DEPENDING ON APPLICATION
!
              CALL SFCDECO(TBVALD,NELDS,NVALDS,NTDS,DATAELM,                            &
                           BDATA,MARKER,ELMARK,NELMA,DLT,DLO,CIDENT,                    &
                           IDTYP,LSTREP,NLRES,CITRES,DGRW,                              &
                           GFLGS,XMSDATA,QDELETE,QLAND,ELEV)
              IF (.NOT. QDELETE) THEN
                NREPTOT=NREPTOT+1
!
                IF(NREPTOT.GT.NUMREP) THEN
                  WRITE(6,*)' SFCEXT-LIMITE DE NUMREP ATTEINTE '
                  CALL SENDMSG('SFCEXT','LIMITE DE NUMREP ATTEINTE',1,                  &
                               'NON')
                  ISTAT = 0
                  RETURN
                ENDIF
!
!___________LIMITE DE MAXPLAC ATTEINTE
!
                IF((IPOSIT+1).GT.MAXPLAC ) THEN
                  WRITE(6,*)' SFCEXT- LIMITE DE MAXPLAC ATTEINTE.',                     &
                           ' DOIT ETRE > OU = NOMBRE TOTAL DE NIVEAUX ',                &
                           ' DANS LES NUMREP RAPPORTS A CONSIDERER. '
                  CALL SENDMSG('SFCEXT','LIMITE DE MAXPLAC ATTEINTE',1,                 &
                               'NON')
                  ISTAT = 0
                  RETURN
                ENDIF
!
!___________SET COUNTERS FOR EACH TYPE OF REPORT
!
                IF (IDTYP .GE. 1 .AND. IDTYP .LT. MAXIDTP) THEN
                  LSTTYP(IDTYP) = LSTTYP(IDTYP) + 1
                  NTOT = NTOT+1
                ELSE
                  WRITE(6,649)IDTYP,STNID,NELMA,MXELM
                  LSTTYP(MAXIDTP) = LSTTYP(MAXIDTP) + 1
                ENDIF
!
!___________COMPACTER LES DONNEES POUR LE FICHIER PIVOT
!
                IF (LONG .GE. 36000) THEN
                  DLO = FLOAT(LONG - 36000)/100.0
                  LONG = NINT(DLO * 100.)
                ENDIF
                CALL PACSTN(BOBS,BCOORD,IPOSIT,NREPTOT,IDTYP,DLT,DLO,                   &
                            HR,LEV,LEV,LATTROP,ELEV,NUMREP)
                IPOSIT = IPOSIT+1
                IF(QGROUP) THEN
!                  OARS = 2**16 - 1
                  DX   = 0
                  DY   = 0
                  DRCV = 0
                  LATSTN  = NINT((DLT + 90.) * 100.)
                  LONSTN  = NINT(DLO * 100.)
                  HRSTN   = HR * 100
                ELSE
!                  OARS = 2**16 - 1
                  DX   = 0
                  DY   = 0
                  DRCV = 0
                  LATSTN = LATI
                  LONSTN = LONG
                  HRSTN  = TEMPS
                ENDIF
!
!___________DEFINITION DU MOT15(NREPTOT)
!
!           LE MOT15 DE CHAQUE MEMBRE D UN 'CLUSTER' CONTIENT DE L INFO
!           QUI PERMET DE FAIRE LE LIEN AVEC LES AUTRES MEMBRES.
!           8/IDTYP,12/ICLNO/,8/CLPOP,3/ICLGRP,1/FLAG
!           0-7    ,8-19     ,20-27  ,28-30   ,31
!
                IF (ICLNO .EQ. HOLDCLN .AND. QCLUST) QDCLUS = .TRUE.
                IF(.NOT.QCLUST .OR. QDCLUS) THEN
                  MOT15(NREPTOT) = 0
                ELSEIF(QCLUST .AND. .NOT.QDCLUS) THEN
                  MOT15(NREPTOT) = IOR(IOR(IOR(ISHFT(ICLGRP,28),                        &
                                               ISHFT(NRAPP,20)),                        &
                                               ISHFT(ICLNO,08)),IDTYP)
                ENDIF
                CMOT3(NREPTOT) = CIDENT
                IDLTLO(1,NREPTOT) = IDBURP
                IDLTLO(2,NREPTOT) = LATSTN
                IDLTLO(3,NREPTOT) = LONSTN
                IDLTLO(4,NREPTOT) = HR
!
!_____________WRITE ACCEPTED OBSERVATIONS TO THE OUTPUT DERIVATE FILE
!             STARTING WITH THE SINGLE LEVEL DATA AND MARKER BLOCKS
!             AND THEN ADDING ALL MULTI-LEVEL BLOCKS
!
                IER = MRBINI(IOUTDER,BUFOUT,HRSTN,GFLGS,CIDENT,IDBURP,                  &
                             LATSTN,LONSTN,DX,DY,ELEV,DRCV,DATE,OARS,                   &
                             RUNN,SUP,NSUP,XAUX,NXAUX)
                IER = MRBCOL(DATAELM,LSELM,NELDS)
                IER = MRBCVT(LSELM,TBVALD,BDATA,NELDS,NVALDS,NTDS,1)
                IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM,                      &
                             BDESC,BTYPD,NBITD,BIT0,DATYPD,LSELM,TBVALD)
                NBITM = 13
                IER = MRBCOL(ELMARK,LSELM,NELMA)
                IER = MRBADD(BUFOUT,BKNOUT,NELMA,NVALDS,NTDS,BFAM,BDESC,                &
                             BTYPM,NBITM,BIT0,DATYPD,LSELM,MARKER)
                IF (NBLK .GT. 2) THEN
                  DO 160 I=1, NBLK
                    IF (I .NE. DBLKNO .AND. I .NE. MBLKNO) THEN
                      IER = MRBPRM(BUFIN,I,NELDS,NVALDS,NTDS,BFAM,BDESC,                &
                                   BTYP,NBITD,BIT0,DATYP)
                      IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
                      BTYP = MRBTYP(LNAT,TYPVUOA,LSTYP,MINONE)
                      IER = MRBXTR(BUFIN,I,LSELM,TBVALD)
                      IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM,                &
                                   BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,                   &
                                   TBVALD)
                    ENDIF
 160              CONTINUE
                ENDIF
                IF(IER .LT. 0) THEN
                  WRITE(6,*)' SFCEXT- ERROR IN CODING BURP RECORD ',                    &
                            CIDENT,IDBURP,IER
                  ISTAT = 0
                  RETURN
                ENDIF
!
                IER = MRFPUT(IOUTDER,0,BUFOUT)
              ELSE
                IF (QCLUST) THEN
                  NSCAN = NREPTOT
 150              CONTINUE
                  IF (NSCAN .GT. 0) THEN
                    IF (ICLNO .EQ. IBITS(MOT15(NSCAN),8,12)) THEN
                      MOT15(NSCAN) = 0
                      NSCAN = NSCAN - 1
                      GO TO 150
                    ENDIF
                  ENDIF
                  HOLDCLN = ICLNO
                ENDIF
              ENDIF
            ELSE
!
!___________NOW OUTPUT STATIONS NOT RETAINED BECAUSE THEY ARE OUTSIDE
!           THE DOMAIN
!
              IF(QGROUP) THEN
!                OARS = 2**16 - 1
                DX   = 0
                DY   = 0
                DRCV = 0
                LATSTN  = NINT((DLT + 90.) * 100.)
                LONSTN  = NINT(DLO * 100.)
                HRSTN   = HR * 100
              ELSE
!                OARS = 2**16 - 1
                DX   = 0
                DY   = 0
                DRCV = 0
                LATSTN = LATI
                LONSTN = LONG
                HRSTN  = TEMPS
              ENDIF
              GFLGS = IBSET(GFLGS,BITEXT)
              IER = MRBINI(IOUTDER,BUFOUT,HRSTN,GFLGS,CIDENT,IDBURP,                    &
                           LATSTN,LONSTN,DX,DY,ELEV,DRCV,DATE,OARS,                     &
                           RUNN,SUP,NSUP,XAUX,NXAUX)
              IER = MRBCOL(DATAELM,LSELM,NELDS)
              IER = MRBCVT(LSELM,TBVALD,BDATA,NELDS,NVALDS,NTDS,1)
              IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM,                        &
                           BDESC,BTYPD,NBITD,BIT0,DATYPD,LSELM,TBVALD)
              NBITM = 13
              IER = MRBCOL(ELMARK,LSELM,NELMA)
              IER = MRBADD(BUFOUT,BKNOUT,NELMA,NVALDS,NTDS,BFAM,BDESC,                  &
                             BTYPM,NBITM,BIT0,DATYPD,LSELM,MARKER)
              IF (NBLK .GT. 2) THEN
                DO 170 I=1, NBLK
                  IF (I .NE. DBLKNO .AND. I .NE. MBLKNO) THEN
                    IER = MRBPRM(BUFIN,I,NELDS,NVALDS,NTDS,BFAM,BDESC,                  &
                                 BTYP,NBITD,BIT0,DATYP)
                    IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
                    BTYP = MRBTYP(LNAT,TYPVUOA,LSTYP,MINONE)
                    IER = MRBXTR(BUFIN,I,LSELM,TBVALD)
                    IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM,                  &
                                 BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,                     &
                                 TBVALD)
                  ENDIF
 170            CONTINUE
              ENDIF
              IF(IER .LT. 0) THEN
                WRITE(6,*)' SFCEXT- ERROR IN CODING BURP RECORD ',                      &
                            CIDENT,IDBURP,IER
                ISTAT = 0
                RETURN
              ENDIF
              IER = MRFPUT(IOUTDER,0,BUFOUT)
            ENDIF
!                      LINE 200 ENDS LOOP NP=1, NPOP
 200      CONTINUE
        ELSE
          IF (QPROB) THEN
            WRITE(6,610)STNID,IDBURP,LNAT,LTYP,LSTYP
          ELSEIF (QPROFIL) THEN
            WRITE(6,620)NVALX,STNID,IDTYP
          ELSEIF (.NOT. QDATA) THEN
            WRITE(6,630) STNID,IDTYP,LATI,LONG,NBLK,LNAT,LTYP
          ENDIF
        ENDIF
  300 CONTINUE
!
!_____BOTTOM OF LOOP OVER RECORDS. RETURN TO READ THE NEXT RECORD
!
      GO TO 20
!
!  400 IF (NREPTOT .EQ. 0 .AND. CITRES(ITEMH) .NE. 'SD') THEN
  400 IF (NREPTOT .EQ. 0 .AND. NRJLALO .EQ. 0) THEN
        CALL SENDMSG('SFCEXT','NO REPORTS, INVESTIGATE',0,'NON')
      ENDIF
      IF (NREPTOT .EQ. 0 .AND. NRJLALO .GT. 0) THEN
        CALL SENDMSG('SFCEXT','ALL OBSERVATIONS OUTSIDE DOMAIN',0,'NON')
      ENDIF
!
!_____ECRIRE LES STATS SUR LES RAPPORTS REJETES ET ACCEPTES
!
      WRITE(6,682) NRJLALO
!
      CALL TABLE(LSTREP,LSTTYP,LVRES,NTOT,NLRES)
!
!-----------------------------------------------------------------
!
 600  FORMAT(//' BAD FLAG DATA NOT USED IN SBRT SFCEXT')
 605  FORMAT(' TRIAL GRID TYPE ',A1,' AND REFERENCE TYPE ',A1,                          &
             ' NOT PERMITTED.')
 610  FORMAT(' QUESTIONABLE RECORD. BTYP NOT VALID',                                    &
             '. STNID=',A9,', IDBURP=',I9,', LNAT=',I2,', LTYP=',I2,                    &
             ', LSTYP=',I4)
 620  FORMAT(' NVAL HAS VALUE:',I7,'. NVAL MUST BE 1 FOR SFC ',                         &
             'APPLICATIONS. STNID=',A9,', IDTYP=',I2)
 630  FORMAT(' STATION ',A9,' HAS NO DATA BLOCK. IDTYP=',I2,', LAT=',                   &
             I6,', LONG=',I6,', NBLKS=',I2,', NATURE=',I2,', TYPE=',I2)
 649  FORMAT(' ***IDTYP OUT OF RANGE. IDTYP=',I2,', STNID=',A9,/,                       &
             ' NUMBER OF ELEMENTS=',I3,', MAXIMUM NO. OF ELEMNTS=',I3)
 650  FORMAT (//' WARNING, NO REPORTS FOUND BY SUBROUTINE SFCEXT')
 660  FORMAT (' REPORT WITH BFAM .NE. 0. STATION=',A9,', BFAM=',I2,                     &
              ', NUMBER OF BLOCKS=',I2)
 665  FORMAT (' SUMMARY RECORD BEING READ.    DATE=',I8,', TIME=',I6,                   &
              ', LABEL=',A9)
 670  FORMAT (' SUMMARY RECORD BEING WRITTEN. DATE=',I8,', TIME=',I6,                   &
              ', LABEL=',A9)
 682  FORMAT(//' A TOTAL OF',I10,' REPORTS WERE OUTSIDE THE DOMAIN'//)
!
      RETURN
      END
