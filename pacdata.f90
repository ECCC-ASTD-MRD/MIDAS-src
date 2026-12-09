      subroutine pacdata(BOBS,ADATA,BFLAGS,OBSERR,ITEMS,LEV1,LEV2,                      &
                         MAXLEV,NUMREP)
!
      include "impnone.cdk90"
      INTEGER ITEMS,LEV1,LEV2,MAXLEV,NUMREP
      INTEGER BFLAGS(2,MAXLEV), BOBS(12,NUMREP)
      REAL    ADATA(MAXLEV,ITEMS), OBSERR(MAXLEV,ITEMS)
!
!AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
!
!REVISION 001 - C. THIBEAULT OCT. 86
!               CORRECTION D'UNE ERREUR DE TRONCATURE
!               LORS DE LA COMPACTION
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!   E/S   - BOBS   - CHAMP A COMPACTER/DE-COMPACTER
!   E/S   - ADATA  - CHAMP DE DONNEES
!   E/S   - BFLAGS - CHAMP D'INDICATEURS
!   E/S   - OBSERR - CHAMP D'ERREURS D'OBSERVATION (DANS LE CAS
!                    OFFLEV, HAUTEUR D'OBSERVATION EN MB)
!    E    - ITEMS  - NOMBRE D'ITEMS
!    E    - LEV1   - PREMIER NIVEAU OBSERVE
!    E    - LEV2   - DERNIER NIVEAU OBSERVE
!    E    - MAXLEV - NOMBRE MAXIMUM DE NIVEAUX
!*
!-----------------------------------------------------------------------
!
!
! Description of old 64-bit array
! REPRESENTATION DES BITS DANS LES MOTS 1-4 DE BOBS
! LA BIT 0 EST LA PREMIERE A DROITE DU MOT
!
! MOT  1    0-19     Z * 100. + 500000              (DAM)
!          20-39     UERR * 100.
!          40-59     UOBS * 100. + 500000.          (NOEUDS)
!          60-63     0
!
! MOT  2    0-19     ZERR * 100.
!          20-39     VERR * 100.
!          40-59     V OBS * 100 + 500000.          (NOEUDS)
!          60-63     0
!
! MOT  3    0-19     TDERR * 100.
!          20-39     TERR * 100.
!          40-59     T OBS * 100. + 500000.         (CELSIUS)
!          60-63     0
!
! MOT  4    0-11     GLOBAL FLAGS
!          12-18     UV FLAGS
!          19-25     Z FLAGS
!          26-32     T FLAGS
!          33-39     TD FLAGS
!          40-59     TD OBS * 100. + 500000.        (CELSIUS)
!          60-63     0
!MODIFIED
! MOT  1   Z * 100. + 500000              (DAM)
! MOT  2   UERR * 100.
! MOT  3   UOBS * 100. + 500000.          (NOEUDS)
!
! MOT  4   ZERR * 100.
! MOT  5   VERR * 100.
! MOT  6   V OBS * 100 + 500000.          (NOEUDS)
!
! MOT  7   TDERR * 100.
! MOT  8   TERR * 100.
! MOT  9   T OBS * 100. + 500000.         (CELSIUS)
!
! MOT 10   FIRST FLAG WORD
!            BITS    0-11     GLOBAL FLAGS
! MOT 11   SECOND FLAG WORD
!            BITS    0-6      UV FLAGS
!                    7-13     Z FLAGS
!                   14-20     T FLAGS
!                   21-27     TD FLAGS
! MOT 12   TD OBS * 100. + 500000.        (CELSIUS)
!
!
! INDICATEURS GLOBAUX
!           0-5      IDTYP
!           6        SPARE
!           7        SPARE
!           8        SHPUNC
!           9        ASYMETRIC TEST
!           10,11    SPARE
!
! INDICATEURS INDIVIDUELS (UV + 16, Z + 22, T + 28, TD + 34)
!
!           0        REJITM
!           1        VTERP
!           2        HREACC
!           3        VREACC
!           4        OMITED
!           5        OBBOG
!           6        VREJEC
!
!********************************************************
!
! REPRESENTATION DES BITS DANS BFLAGS
! LA BIT 0 EST LA PREMIERE A DROITE DU MOT
!
!           0-11     GLOBAL FLAGS
!          12-18     U
!          19-25     V
!          26-32     Z
!          33-39     T
!          40-46     TD
!          47-63     0
!
!---------------------------------------------------------
!
      ! Correction par Andre Plante juillet 2015 pour floating invalid cause par NINT d'un reel trop grand
      !    Le plus grand entier a 32 bits est 2**31 - 1 = 2147483647
      !    On utilise donc 1.0E+09
      real :: maxval = 1.0E+09

      INTEGER L,LV1,LV2,IW1,IW2,IW3
      include "itmdecl.cdk90"
!
      include "bitdecl.cdk90"
!
!
!--------------------------------------------------------------------
!
!_____COMPACTER LES DONNEES
!
      
      LV1 = LEV1
      LV2 = LEV2
      IF (LV1 .EQ. 0) LV1 = LEV2
      IF (LV2 .EQ. 0) LV2 = LEV1
      IF ((LEV2+LEV1) .EQ. 0) THEN
        WRITE(6,*)'PACDATA - LEV1, LEV2 = 0.... IMPOSSIBLE '
        RETURN
      ENDIF
!
      DO 10 L=LV1,LV2
        IW1 = NINT(MAX(0.,min(maxval, ADATA(L,ITEMZ) * 100. + 500000.)))
        IW2 = NINT(MAX(0.,min(maxval, OBSERR(L,ITEMU) * 100.)))
        IW3 = NINT(MAX(0.,min(maxval, ADATA(L,ITEMU) *100. + 500000.)))
        BOBS(1,L-LV1+1) = IW1
        BOBS(2,L-LV1+1) = IW2
        BOBS(3,L-LV1+1) = IW3
!
        IW1 = NINT(MAX(0.,min(maxval, OBSERR(L,ITEMZ) * 100.)))
        IW2 = NINT(MAX(0.,min(maxval, OBSERR(L,ITEMV) * 100.)))
        IW3 = NINT(MAX(0.,min(maxval, ADATA(L,ITEMV) * 100. + 500000.)))
        BOBS(4,L-LV1+1) = IW1
        BOBS(5,L-LV1+1) = IW2
        BOBS(6,L-LV1+1) = IW3
!
        IW1 = NINT(MAX(0.,min(maxval, OBSERR(L,ITEMH) * 100.)))
        IW2 = NINT(MAX(0.,min(maxval, OBSERR(L,ITEMT) * 100.)))
        IW3 = NINT(MAX(0.,min(maxval, ADATA(L,ITEMT) * 100. + 500000.)))
        BOBS(7,L-LV1+1) = IW1
        BOBS(8,L-LV1+1) = IW2
        BOBS(9,L-LV1+1) = IW3
!
        IW1 = BFLAGS(1,L)
        IW2 = BFLAGS(2,L)
        IW3 = NINT(MAX(0.,min(maxval, ADATA(L,ITEMH) * 100. + 500000.)))
        BOBS(10,L-LV1+1) = IW1
        BOBS(11,L-LV1+1) = IW2
        BOBS(12,L-LV1+1) = IW3
   10   CONTINUE
      RETURN
      END
