!**S/P TABLE - PRINTS A TABLE SHOWING THE NUMBER OF PIECES OF DATA
!              SEEN BY THE ANALYSIS. THIS DATA IS CATAGORIZED ACCORDING
!              TO ID TYPE, LEVEL AND ITEM.
!
      subroutine table(lSTREP,LSTTYP,LVRES,NTOT,NLEV)
      include "impnone.cdk90"
      include "maxparm.cdk90"
      INTEGER NLEV,NTOT
      INTEGER LSTTYP(MAXIDTP), LSTREP(MAXIDTP,ITEMS,MAXLEV)
      INTEGER LVRES(NLEV)
!
!AUTEUR   - C. CHARETTE
!
!REVISION 001 - C. THIBEAULT  AVR 91
!               CONVERSION UNIX
!
!REVISION 002 - J. HALLE JANVIER 93
!               DONNEES HUMSAT.
!
!REVISION 003 - J. HALLE DECEMBRE 93
!               DONNEES AMDARS/ACARS
!
!LANGAGE  - FORTRAN
      include "oalib.cdk90"
!
!ARGUMENTS
!    I    - LSTREP - ARRAY CONTAINING THE TOTALS (OF DATA) BY ID TYPE,
!                    LEVEL AND ITEM.
!    I    - LSTTYP - ARRAY CONTAINING THE TOTALS (OF DATA) BY ID TYPE
!    I    - LVRES  - ARRAY CONTAINING THE ANALYSIS LEVELS
!    I    - NTOT   - TOTAL NUMBER OF OBSERVATIONS (SUM OF ELEMENTS OF
!                    LSTTYP)
!    I    - NLEV   - NUMBER OF ANALYSIS LEVELS
!
!*
!---------------------------------------------------------------------
      INTEGER IT,LEV,I,ITOT(ITEMS)
      CHARACTER *2 CLSTITM(ITEMS)
      DATA CLSTITM / 'UU', 'WW', 'PN', 'TT', 'ES' /
!
      WRITE(6,630) (LSTTYP(I),I=1,18)
      WRITE(6,632) (LSTTYP(I),I=19,36)
      WRITE(6,633) (LSTTYP(I),I=37,MAXIDTP),NTOT
!
      DO 60 LEV=1,NLEV
        WRITE(6,691)
        WRITE(6,692)
!
        DO 40 IT=2,ITEMS
          ITOT(IT) = 0
          DO 30 I=1,24
            ITOT(IT) = ITOT(IT) + LSTREP(I,IT,LEV)
 30       CONTINUE
          WRITE(6,693) LVRES(LEV),CLSTITM(IT),                                          &
                       (LSTREP(I,IT,LEV),I=1,24)
 40     CONTINUE
!
        WRITE(6,694)
        DO 60 IT=2,ITEMS
          DO 50 I=25,MAXIDTP
            ITOT(IT) = ITOT(IT) + LSTREP(I,IT,LEV)
 50       CONTINUE
          WRITE(6,693) LVRES(LEV),CLSTITM(IT),                                          &
                       (LSTREP(I,IT,LEV),I=25,MAXIDTP),ITOT(IT)
   60 CONTINUE
!
 630  FORMAT('1NUMBER OF REPORTS ACTUALLY FOUND BY O. A., BY TYPE',/                    &
             '0     TYPE  1 (LAND RAWINSONDE  )',I6,                                    &
              /T7, 'TYPE  2 (SHIP RAWINSONDE  )',I6,                                    &
              /T7, 'TYPE  3 (LAND PIBAL       )',I6,                                    &
              /T7, 'TYPE  4 (SHIP PIBAL       )',I6,                                    &
              /T7, 'TYPE  5 (LAND SURFACE     )',I6,                                    &
              /T7, 'TYPE  6 (SHIP SURFACE     )',I6,                                    &
              /T7, 'TYPE  7 (SATEM            )',I6,                                    &
              /T7, 'TYPE  8 (SATOB            )',I6,                                    &
              /T7, 'TYPE  9 (AIRCRAFT         )',I6,                                    &
              /T7, 'TYPE 10 (ANAL BOGUS       )',I6,                                    &
              /T7, 'TYPE 11 (REPAIR BOGUS     )',I6,                                    &
              /T7, 'TYPE 12 (BUOYS            )',I6,                                    &
              /T7, 'TYPE 13 (DRIFTING BUOYS   )',I6,                                    &
              /T7, 'TYPE 14 (DROP SONDES      )',I6,                                    &
              /T7, 'TYPE 15 (WSAT SST         )',I6,                                    &
              /T7, 'TYPE 16 (SUPER SURFACE    )',I6,                                    &
              /T7, 'TYPE 17 (AMSR SST         )',I6,                                    &
              /T7, 'TYPE 18 (BATHY            )',I6)
 632  FORMAT('      TYPE 19 (AMDARS ACARS     )',I6,                                    &
              /T7, 'TYPE 20 (TRMM SST         )',I6,                                    &
              /T7, 'TYPE 21 (ATSR DAY         )',I6,                                    &
              /T7, 'TYPE 22 (ATSR NIGHT       )',I6,                                    &
              /T7, 'TYPE 23 (MCSST DAY        )',I6,                                    &
              /T7, 'TYPE 24 (MCSST NIGHT      )',I6,                                    &
              /T7, 'TYPE 25 (TESAC            )',I6,                                    &
              /T7, 'TYPE 26 (MODIS 4u NIGHT   )',I6,                                    &
              /T7, 'TYPE 27 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 28 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 29 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 30 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 31 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 32 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 33 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 34 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 35 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 36 (UNUSED           )',I6)
 633  FORMAT('      TYPE 37 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 38 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 39 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 40 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 41 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 42 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 43 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 44 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 45 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 46 (UNUSED           )',I6,                                    &
              /T7, 'TYPE 47 (NONE OF THE ABOVE)',I6,                                    &
              /T7, 'TYPE 48 (TOTAL            )',I6)
!
 693  FORMAT(1X,I5,1X,A2,24I5)
 691  FORMAT('-TYPE        1    2    3    4    5    6    7    8',                       &
                      '    9   10   11   12   13   14   15   16',                       &
                      '   17   18   19   20   21   22   23   24')
 692  FORMAT(1X)
 694  FORMAT('0TYPE       25   26   27   28   29   30   31   32',                       &
                      '   33   34   35   36   37   38   39   40',                       &
                      '   41   42   43   44   45   46   47   48')
!
      RETURN
      END
