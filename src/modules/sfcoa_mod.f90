!COMDECK BRPPARM
!
module sfcoa_brpparameters
  implicit none

  save
  private

  integer, parameter, public :: MXELM = 64
  integer, parameter, public :: MXVAL = 43
  integer, parameter, public :: MXNT = 200
  !integer, parameter, public :: MARCON = 200000
  integer, parameter, public :: LNATD = 00
  integer, parameter, public :: LNATM = 03
  integer, parameter, public :: LTYPDER = 08
  integer, parameter, public :: LTYPOA = 09
  integer, parameter, public :: LSTYPS = 00
  integer, parameter, public :: LSTYPA = 01
  integer, parameter, public :: NBIT16 = 2**16-1
  real(4), parameter, public :: CONES = 1.0E-01
  real(4), parameter, public :: CONELEV = 400.
  real(4), parameter, public :: CONGZ = 1.0E-01
  real(4), parameter, public :: CONPP = 1.0E-02
  real(4), parameter, public :: CONTT = 273.2
  real(4), parameter, public :: CONVV = 1.9425
  !
  !_____PARAMETRES DU BTYPE DES BLOC (15 BITS)
  !
  !_____NATURE DU BLOC BKNAT (4 BITS)
  !            PARTIE A (2 BITS;GAUCHE;UNI=00;MULTI=01)
  !            PARTIE B (2 BITS;DROITE;DONNEE=00;MARQUEUR=03)
  integer, parameter, public :: NATDUNI = 00
  integer, parameter, public :: NATDMUL = 04
  integer, parameter, public :: NATMUNI = 03
  integer, parameter, public :: NATMMUL = 07
  !
  !_____TYPE DU BLOC BKTYP (7 BITS)
  !            PARTIE A (1 BIT ;GAUCHE)
  !     (=0;BLOC DE DONNEES EN SURFACE  =1;BLOC DE DONNEES EN ALTITUDE)
  integer, parameter, public :: BITTYP = 6
  !            PARTIE B (6 BITS;DROITE)
  integer, parameter, public :: KGALTIN = 02
  integer, parameter, public :: KRALTIN = 03
  integer, parameter, public :: KGALTOA = 06
  integer, parameter, public :: KRALTOA = 07
  integer, parameter, public :: KGSFCIN = 04
  integer, parameter, public :: KRSFCIN = 05
  integer, parameter, public :: KGSFCOA = 08
  integer, parameter, public :: KRSFCOA = 09

  !
  !_____SOUS-TYPE DU BLOC BKSTP4 BITS)
  !     EN GENERAL = 0000 SAUF POUR LE BLOC DE SURFACE DES STATIONS
  !     TEMP ET PILOT OU LE SOUS-TYPE INDIQUE LA SOURCE DES DONNEES
  !     DE SURFACE.
  !     DANS CE CAS (BKSTP=00:INCONNU;BKSTP=01:SYNOP)
  !                 (BKSTP=02:TEMP/PILOT)
  !
  !_____TYPE DE L ENSEMBLE DES DONNEES (1 BIT;BIT # 6 DU PARAMETRE RUNN)
  !     ENTREE:BIT # 6 = 0;DERIVATE GLOBAL  BIT # 6 = 1;REGIOANAL
  !     SORTIE:BIT # 6 = 0;AO       GLOBAL  BIT # 6 = 1;REGIOANAL
  integer, parameter, public :: BITRUN = 6

end module sfcoa_brpparameters

!--------------------------------------------------------------------------
! sfcoa_maxParm_mod (private)
!--------------------------------------------------------------------------
module sfcoa_maxParm_mod

  implicit none

  ! from 'maxparm.cdk90'
  integer, PARAMETER, public :: sfcoa_ITEMS=5
  integer, PARAMETER :: ITEMS4=4
  integer, PARAMETER :: ITEMS6=6
  integer, PARAMETER :: ITEMS2=2
  integer, PARAMETER :: LTRL=800
  integer, PARAMETER :: LTRA=800
  integer, PARAMETER :: LCOV=200
  integer, PARAMETER :: MAXIDTP=47
  integer, PARAMETER :: LANL=800
  integer, PARAMETER :: LRES=800
  integer, PARAMETER :: LARS=800
  integer, PARAMETER :: LERR=800
  integer, PARAMETER :: LEAN=800
  integer, PARAMETER :: MAXLEV=21
  integer, PARAMETER :: NMAJ=32
  integer, PARAMETER :: NWSECT=512
  integer, PARAMETER :: MAXREGI=17
  integer, PARAMETER :: MAXREP=40
  integer, PARAMETER :: MAXNEIG=79
  integer, PARAMETER :: MAXCPU=8
  INTEGER, parameter :: MXELM = 32

  INTEGER, parameter :: MXVAL = 43
  INTEGER, parameter :: MXBLKS = 8

  ! from 'itmdecl.cdk90'
  integer, PARAMETER :: ITEMU=1
  integer, PARAMETER :: ITEMV=2
  integer, PARAMETER :: ITEMZ=3
  integer, PARAMETER :: ITEMT=4
  integer, PARAMETER :: ITEMH=5
  ! from 'valxy2.cdk90'
  INTEGER, PARAMETER :: NX=400
  INTEGER, PARAMETER :: NY=400

end module sfcoa_maxParm_mod

!--------------------------------------------------------------------------
! burpElements_mod (private)
!--------------------------------------------------------------------------
module burpElements_mod
  !
  ! MODULE burpElements_mod (prefix='burpElem' category='1. High-level functionality')
  !
  !:Purpose:  ECRIT LE CODE DE CHAQUE ELEMENT BURP UTILISE PAR L AO
  !
  use sfcoa_maxParm_mod

  implicit none

  save
  private

  ! ------------------ LISTE DES CODES BUFFER -------------------------
  !
  !  .......  DEFINITION DU TABLEAU ELEMENT(MXELM) ......................
  !  INDICE   SIGNIFICATION                  CODE BUFFER
  !  ELMGZ    HAUTEUR                        0 10 194
  !  ELMTT    TEMPERATURE                    0 12 001
  !  ELMES    T - TD                         0 12 192
  !  ELMDR    DIRECTION DU VENT              0 11 001
  !  ELMVT    VITESSE DU VENT                0 11 002
  !  ELMPP    PRESSION QUELCONQUE            0 07 004
  !  ELMPN    PRESSION PNM                   0 10 051
  !  ELMPS    PRESSION A LA STATION          0 10 004
  !  ELMLT    LATITUDE (00.00 180.00)        0 05 192
  !  ELMLO    LONGITUDE(00.00 359.99)        0 06 192
  !  ELMST1   CARACTERE  B40  CAR1 STATION   0 01 192
  !  ELMST2   CARACTERE  B40  CAR2 STATION   0 01 193
  !  ELMST3   CARACTERE  B40  CAR3 STATION   0 01 194
  !  ELMHH    HEURE D OBSERVATION            0 04 005
  !  ELMSDR   DIRECTION VENT SURFACE         0 11 011
  !  ELMSVT   VITESSE DU VENT SURFACE        0 11 012
  !  ELMTS    TEMPERATURE SURFACE            0 12 004
  !  ELMSP1   CARACTERE  B40  CAR1 SUPEROB   0 01 197
  !  ELMSP2   CARACTERE  B40  CAR2 SUPEROB   0 01 198
  !  ELMSP3   CARACTERE  B40  CAR3 SUPEROB   0 01 199
  !  ELMVSS   VERTICAL SOUNDING SIGNIFICANCE 0 08 001
  !  ELMTM    TEMPERATURE DE LA MER          0 22 042
  !  ELMSD    EPAISSEUR DE LA NEIGE          0 13 013
  !  ELMPA    PRES. ASS. PAR AO OBS. TRANSF. 0 07 195
  !  ELMUV
  !  ELMPR6   PRECIP 6 HR. ACCUMULATION      0 13 021
  !  ELMRT    PRECIP RATE                    0 13 014
  !  ELMANO   SST ANOMALY FROM CLIMATOLOGY   0 22 192
  !  ELMTD    DEWPOINT TEMPERATURE AT 2M     0 12 006
  !  ELMRCZ   CORRECTION RADIATION HAUTEUR   0 10 196
  !

  integer, parameter, public :: burpElements_ELEMENT(MXELM) = (/ 007004, 010004, 010051, 010194, 012001, &
                                                                 012192, 011001, 011002, 005192, 006192, &
                                                                 004197, 001192, 001193, 001194, 001200, &
                                                                 001197, 001198, 001199, 011011, 011012, &
                                                                 012004, 008001, 022042, 013013, 007195, &
                                                                 012006, -1, 022192, -1, -1, 010196, -1 /)

  integer, parameter, public :: burpElements_ELMPP = 1
  integer, parameter, public :: burpElements_ELMPS = 2
  integer, parameter, public :: burpElements_ELMPN = 3
  integer, parameter, public :: burpElements_ELMGZ = 4
  integer, parameter, public :: burpElements_ELMTT = 5
  integer, parameter, public :: burpElements_ELMES = 6
  integer, parameter, public :: burpElements_ELMDR = 7
  integer, parameter, public :: burpElements_ELMVT = 8
  integer, parameter, public :: burpElements_ELMLT = 9
  integer, parameter, public :: burpElements_ELMLO = 10
  integer, parameter, public :: burpElements_ELMHH = 11
  integer, parameter, public :: burpElements_ELMST1 = 12
  integer, parameter, public :: burpElements_ELMST2 = 13
  integer, parameter, public :: burpElements_ELMST3 = 14
  integer, parameter, public :: burpElements_ELMID = 15
  integer, parameter, public :: burpElements_ELMSP1 = 16
  integer, parameter, public :: burpElements_ELMSP2 = 17
  integer, parameter, public :: burpElements_ELMSP3 = 18
  integer, parameter, public :: burpElements_ELMSDR = 19
  integer, parameter, public :: burpElements_ELMSVT = 20
  integer, parameter, public :: burpElements_ELMTS = 21
  integer, parameter, public :: burpElements_ELMVSS = 22
  integer, parameter, public :: burpElements_ELMTM = 23
  integer, parameter, public :: burpElements_ELMSD = 24
  integer, parameter, public :: burpElements_ELMPA = 25
  integer, parameter, public :: burpElements_ELMTD = 26
  integer, parameter, public :: burpElements_ELMUV = 27
  integer, parameter, public :: burpElements_ELMANO = 28
  integer, parameter, public :: burpElements_ELMRCZ = 31

  ! from 'brpparm.cdk90'
  integer, parameter, public :: burpElements_MARCON=200000

end module burpElements_mod

module bitFlags_mod
  implicit none
  public

  !
  !     GLOBAL FLAG BITS
  !     * BSHPUNC     SHIP WITH POSITION UNCERTAIN
  !
  INTEGER, PARAMETER :: BSHPUNC = 256

  !
  !     INDIVIDUAL ITEM FLAG BITS
  ! LOGICAL VARIABLE        MEANING WITH VALUE .TRUE.
  !
  !     * BVREJEC  DATA REJECTED
  !     * BREJITM  COMPLETE SOUNDING REJECTED
  !     * BOBBOG   DATA IS OBJECTIVE BOGUS
  !     * BVTERP   VERTICALLY INTERPOLATED VALUE
  !     * BHREACC  VALUE HAS BEEN REJECTED ON FIRST
  !                PASS OF HORIZONTAL DATA CHECK AND
  !                REACCEPTED ON SECOND
  !     * BVREACC  VALUE HAS BEEN REJECTED BY HORIZONTAL
  !                DATA CHECK AND REACCEPTED BY VERTICAL
  !                DATA CHECK
  !     * BOMITED  DATA NOT USED OR MISSING
  !

  INTEGER, PARAMETER :: BREJITM = 001
  INTEGER, PARAMETER :: BVTERP  = 002
  INTEGER, PARAMETER :: BHREACC = 004
  INTEGER, PARAMETER :: BVREACC = 008
  INTEGER, PARAMETER :: BOMITED = 016
  INTEGER, PARAMETER :: BOBBOG  = 032
  INTEGER, PARAMETER :: BVREJEC = 064

end module bitFlags_mod

module sfcoa_mod
  !
  ! MODULE sfcoa_mod (prefix='sfcoa' category='1. High-level functionality')
  !
  !:Purpose: Perform the IO surface analysis
  !
  use rmn_fst98
  use runtimeInfo_mod
  use message_mod
  use timeCoord_mod
  use sfcoa_maxParm_mod

  implicit none

  save
  private

  ! Public routines
  public :: sfcoa_sfcsta
  public :: sfcoa_deepsoiltemperature
  public :: sfcoa_topographyFilter
  public :: sfcoa_snowage
  public :: sfcoa_snow1gs
  public :: sfcoa_oapszz
  public :: sfcoa_oaprgg
  public :: sfcoa_oafyl
  public :: sfcoa_oachk
  public :: sfcoa_oarej
  public :: sfcoa_oahor
  public :: sfcoa_oapsgg

  !private module variables
  integer :: N1MIN

  !Constants:
  integer, parameter :: NBIT16=2**16-1
  integer, parameter :: MXNT=200
  integer, parameter :: MAXROOT=1000 ! or 600

  !     CONTIENT L'INFORMATION NECESSAIRE POUR ACTIVER TOUTES LES
  !     ETAPES DE L'ANALYSE OBJECTIVE DANS L'ORDRE SUIVANT:
  !     (ANCNOU-CLUSTR-DECLUS-OAPRGG-OAFYL-OACHK-OAVER-OAREJ-OAHOR-
  !     OAPSGG-OASTA-OACOV )
  !
  !     * CMKM-RE2KM  CONSTANTES SERVANT A CALCULER LES FACTEURS D'ECHELLE
  !     * DGRW        ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
  !     * D60         DISTANCE EN METRES ENTRE LES POINTS DE LA GRILLE
  !                   A 60 DEGRES DE LATITUDE.
  !     * D60KM       DISTANCE EN KILOMETRES ENTRE LES POINTS DE LA GRILLE
  !                   A 60 DEGRES DE LATITUDE.
  !     * ICUTOFF     CUT OFF TIME IN MINUTES
  !     * ISTAMP      DATE DES OBSERVATIONS
  !     * ISMAJ-NSMAJ POSITION DE DEPART ET NOMBRE DE SECTEURS POUR LES
  !                   NOEUDS MAJEURS.
  !     * ISMIN-NSMIN IDEM POUR LES NOEUDS MINEURS
  !     * ISCOO-NSCOO IDEM POUR LES COORDONNEES DES STATIONS
  !     * ISRES-NSRES IDEM POUR LES RESIDUS ORIGINAUX
  !     * ISCHK-NSCHK IDEM POUR LES RESIDUS CALCULES (OACHK)
  !     * ISVER-NSVER IDEM POUR LES RESIDUS FINAUX (OAVER)
  !     * ISEMOD-NSEMOD IDEM POUR LES FACTEURS D AMPLIFICATION
  !     * NREPTOT     NOMBRE DE RAPPORTS
  !     * NLANL       NOMBRE DE NIVEAUX
  !     * LVANL       LISTE DES NIVEAUX A ANALYSER (MAXLEV)
  !     * NLRES       NOMBRE DE NIVEAUX
  !     * LVRES       LISTE DES NIVEAUX RESIDUS (OU OBS.) (MAXLEV)
  !     * ITANL       LISTE DES ITEMS A ANALYSER (ITEMS)
  !     * ITRES       LISTE DES ITEMS DES RESIDUS (ITEMS)
  !     * LIMLVHU     DERNIER NIVEAU D'HUMIDITE (MB)
  !     * PI,PJ       COORDONNEES X,Y DU POLE
  !     * ETIKET      ETIQUETTE DU CHAMP D'ESSAI
  !     * N1MIN       PREMIERE DIMENSION DE LA GRILLE DE TRAVAIL
  !     * N2MIN       DEUXIEME DIMENSION DE LA GRILLE DE TRAVAIL
  !     * GRTMIN      TYPE DE LA GRILLE DE TRAVAIL
  !     * IG(1-4)MIN  PARAMETRES DE LA GRILLE DE TRAVAIL
  real(4), parameter :: RE     = 1.866025*6.371E6/1000.
  real(4), parameter :: RE2KM  = RE*RE
  real(4), parameter :: D60    = 900000.
  real(4), parameter :: D60KM  = D60 * .001
  real(4), parameter :: CMKM   = 1.866025/(2.0*RE2KM)
  real(4), parameter :: WIDTH  = NMAJ*0.5
  real(4), parameter :: WIDTKM = WIDTH * D60KM
  real(4), parameter :: PI     = WIDTH + 1.
  real(4), parameter :: PJ     = WIDTH + 1.
  real(4), parameter :: CONTT = 273.2
  real(4), parameter :: CONVV = 1.9425
  real(4), parameter :: CONPP = 1.0E-02
  real(4), parameter :: CONES = 1.0E-01
  real(4), parameter :: CONGZ = 1.0E-01
  real(4), parameter :: CONELEV = 400.

  integer, parameter :: MEOGEN = 10 ! ELEMENT GENERE PAR L'AO
  integer, parameter :: MEONOIR = 8 ! ELEMENT MIS SUR LA LISTE NOIRE
  integer, parameter :: MEOREJ = 9 ! ELEMENT REJETE PAR CONTROLE DE QUALITE
  integer, parameter :: MGREJ = 6 ! STN DONT ELEMENT REJETE PAR C.Q.DE AO
  integer, parameter :: MGDOM=5 ! STN HORS DU DOMAINE D'INTERET (AO)
  integer, parameter :: MGEVAL=8 ! STN A EVALUER MAIS NON UTILISE PAR AO

  integer, parameter :: N2MIN  = 1
  integer, parameter :: LIMLVHU = 300
  integer, parameter :: NLANL = 1

  INTEGER, parameter :: GLOBAL = 0
  INTEGER, parameter :: NORTH  = 1
  INTEGER, parameter :: NORD   = 1
  INTEGER, parameter :: SOUTH  = 2
  INTEGER, parameter :: SUD    = 2

  !_____TYPE DE L ENSEMBLE DES DONNEES (1 BIT;BIT # 6 DU PARAMETRE RUNN)
  !     ENTREE:BIT # 6 = 0;DERIVATE GLOBAL  BIT # 6 = 1;REGIOANAL
  !     SORTIE:BIT # 6 = 0;AO       GLOBAL  BIT # 6 = 1;REGIOANAL
  integer, parameter :: BITRUN = 6

  !
  !_____TYPE DU BLOC BKTYP (7 BITS)
  !            PARTIE A (1 BIT ;GAUCHE)
  !     (=0;BLOC DE DONNEES EN SURFACE  =1;BLOC DE DONNEES EN ALTITUDE)
  integer, parameter :: BITTYP = 6
  !            PARTIE B (6 BITS;DROITE)
  integer, parameter :: KGALTIN=02
  integer, parameter :: KRALTIN=03
  integer, parameter :: KGALTOA=06
  integer, parameter :: KRALTOA=07
  integer, parameter :: KGSFCIN=04
  integer, parameter :: KRSFCIN=05
  integer, parameter :: KGSFCOA=08
  integer, parameter :: KRSFCOA=09
  !
  !_____SOUS-TYPE DU BLOC BKSTP4 BITS)
  !     EN GENERAL = 0000 SAUF POUR LE BLOC DE SURFACE DES STATIONS
  !     TEMP ET PILOT OU LE SOUS-TYPE INDIQUE LA SOURCE DES DONNEES
  !     DE SURFACE.
  !     DANS CE CAS (BKSTP=00:INCONNU;BKSTP=01:SYNOP)
  !                 (BKSTP=02:TEMP/PILOT)

  !
  !_____PARAMETRES DU BTYPE DES BLOC (15 BITS)
  !
  !_____NATURE DU BLOC BKNAT (4 BITS)
  !            PARTIE A (2 BITS;GAUCHE;UNI=00;MULTI=01)
  !            PARTIE B (2 BITS;DROITE;DONNEE=00;MARQUEUR=03)
  integer, parameter :: NATDUNI=00
  integer, parameter :: NATDMUL=04
  integer, parameter :: NATMUNI=03
  integer, parameter :: NATMMUL=07

  ! integer, parameter :: NSCOO = MAX(1, (NREPTOT*3*5 + NWSECT - 1)/NWSECT)
  ! integer, parameter :: ISOBS = ISCOO + NSCOO
  ! integer, parameter :: NWBOBS = (IPOSIT - 1) * 12
  ! integer, parameter :: NSOBS = (NWBOBS + NWSECT - 1)/NWSECT
  ! integer, parameter :: ISRES = ISOBS + NSOBS
  ! integer, parameter :: NSRES = NSOBS
  ! integer, parameter :: ISCHK = ISRES + NSRES
  ! integer, parameter :: NSCHK = NSOBS
  ! integer, parameter :: NSEMOD = MAX(1, (NREPTOT*2 + NWSECT -1)/NWSECT)
  ! integer, parameter :: ISEMOD = ISVER + NSVER

  ! DO NOT CHANGE THE ORDER OF DEFINITION BELOW
  ! THE READING AND WRITING BLOCKS DEPENDS ON THIS ORDER
  !real(4), target :: CMKM ! 1
  ! real(4) :: CMKM,DGRW,D60,D60KM ! 4
  !integer :: ICUTOFF,ISTAMP       ! 6
  !real(4) :: PI,PJ !,RE2KM       ! 9
  !integer :: ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO ! 15
  !integer :: ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK ! 21
  !integer :: ISVER,NSVER,ISEMOD,NSEMOD           ! 25
  !integer :: LIMLVHU,LVANL(MAXLEV),NLANL,NFHRS   ! 28 + 1*MAXLEV
  !integer :: NREPTOT,ETIKET(3),LVRES(MAXLEV),NLRES  ! 31 + 1*MAXLEV + 1*MAXLEV
  !integer :: ITRES(ITEMS),NITRES,ITANL(ITEMS),NITANL ! 33 + 2*ITEMS + 1*MAXLEV + 1*MAXLEV
  !integer :: N1MIN,N2MIN,GRTMIN,IG1MIN,IG2MIN,IG3MIN,IG4MIN ! 40 + 2*ITEMS + 1*MAXLEV + 1*MAXLEV = 40 + 2*5 + 21 + 21 = 92
  !integer :: N1MIN,N2MIN,GRTMIN,IG1MIN,IG2MIN,IG3MIN ! 39 + 2*ITEMS + 1*MAXLEV + 1*MAXLEV = 40 + 2*5 + 21 + 21 = 92
  !integer, target :: IG4MIN ! 40 + 2*ITEMS + 1*MAXLEV + 1*MAXLEV = 40 + 2*5 + 21 + 21 = 92

  !character(len=12) :: CETIKET
  !character(len=4)  :: CITANL(ITEMS),CITRES(ITEMS)

  !Constants used in the functions 'shuahr' and 'sesahu'
  real, parameter :: EPS1  = 0.6219800221014
  real, parameter :: EPS2  = 0.3780199778986
  real, parameter :: TRPL  = 0.273160000E+03
  real, parameter :: DELTA = 0.6077686814144

  ! This is the content of 'oalabe2.cdk90' in the original code
  type OALABEL_struct
    SEQUENCE

    real    :: CMKM,DGRW,D60,D60KM
    integer :: ICUTOFF,ISTAMP
    real    :: PI,PJ,RE2KM

    integer :: ISMAJ,NSMAJ
    integer :: ISMIN,NSMIN
    integer :: ISCOO,NSCOO

    integer :: ISOBS,NSOBS
    integer :: ISRES,NSRES
    integer :: ISCHK,NSCHK

    integer :: ISVER,NSVER
    integer :: ISEMOD,NSEMOD

    integer :: LIMLVHU
    integer :: LVANL(MAXLEV)
    integer :: NLANL,NFHRS

    integer :: NREPTOT
    integer :: ETIKET(3)

    integer :: LVRES(MAXLEV)
    integer :: NLRES

    integer :: ITRES(sfcoa_ITEMS)
    integer :: NITRES

    integer :: ITANL(sfcoa_ITEMS)
    integer :: NITANL

    integer :: N1MIN,N2MIN
    integer :: GRTMIN
    integer :: IG1MIN,IG2MIN,IG3MIN,IG4MIN

  end type OALABEL_struct

  !Constants:
  integer, parameter :: labelSize = 512

contains

  !--------------------------------------------------------------------------
  ! sfcoa_sfcsta
  !--------------------------------------------------------------------------
  subroutine sfcoa_sfcsta(analysisCovariance, screenCovariance, nomvar)
    !
    !AUTHOR:  B. BRASNETT  JANUARY 1992
    !
    !:Purpose: VARIOUS FORECAST ERROR VARIANCES AND CORRELATION
    !          FUNCTION WIDTHS ARE ESTABLISHED SPECIFICALLY FOR THE
    !          APPROPRIATE ANALYSIS
    !
    !REVISION 001 - B. BRASNETT  APR 93
    !               COPY INPUT FILE TO OUTPUT FILE
    !               STATISTICS FOR SURFACE DEWPOINT DEPRESSION ANAL ADDED
    !REVISION 002 - B. BRASNETT  MAY 94
    !               NEW BACKGROUND VARIANCE AND FUNCTION WIDTH FOR SST
    !               ANALYSIS
    !
    implicit none

    ! Arguments:
    CHARACTER(len=*), intent(in) :: analysisCovariance ! input statistics file
    CHARACTER(len=*), intent(in) :: screenCovariance ! output statistics file
    CHARACTER(len=*), intent(in) :: nomvar ! variable to process ('PN', 'TM', 'SD' or 'HR')

    ! Constants
    integer, parameter :: MAXRECS = 2000
    integer, parameter :: SPAK = -32
    logical, parameter :: REWRIT = .true.

    ! Locals:
    INTEGER :: SAVREC(MAXRECS)
    INTEGER :: IVALID,IP3,LEVX,ITIME,IUCOV
    INTEGER :: IER,IP2,NIX,IREC,ISTAT,OREC
    INTEGER :: IG1,IG2,IG3,IG4
    INTEGER :: NI,NJ,NK,NKX,NJX,ICOUNT
    INTEGER :: DATYP,EXT1,EXT2,EXT3,NBITS,SWA,UBC
    INTEGER :: NPAS
    INTEGER :: I,SDATE,SDEET,SPAS,SG1,SG2,SG3,SG4
    INTEGER :: SNI,SNJ,SNK,SP1,SP2,SP3,LNG,DLTF,IUOUT
    REAL    :: VARBAK, FSTECR_WORK_ARRAY
    LOGICAL :: QPN,QTM,QSD,QUV,QFIRST,QPR,QBIAS,QHR,QTD,QSSS
    CHARACTER(len=12) :: CETIK,CSETIK
    CHARACTER(len=1)  :: CGRTYP,CTYPV,CSTYP,CSGR
    CHARACTER(len=4)  :: CNOMX,CSNOM
    REAL, ALLOCATABLE :: XBUF(:)

    !
    !
    !___GATHER PARAMETERS AND OPEN FILES
    !
    ISTAT = 1
    IUCOV = 0
    IER = FNOM(IUCOV,analysisCovariance,'STD+RND+OLD+R/O',0)
    IUOUT = 0
    IER = FNOM(IUOUT,screenCovariance,'STD+RND',0)
    !
    IER = FSTOUV(IUCOV,'RND')
    IER = FSTOUV(IUOUT,'RND')
    !
    !_____COPY ALL RECORDS TO THE OUTPUT FILE
    !
    ICOUNT = 0
    IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,' ',' ')
    IF (IREC .LT. 0) THEN
      IER = FSTFRM(IUCOV)
      IER = FSTFRM(IUOUT)
      IER = FCLOS(IUCOV)
      IER = FCLOS(IUOUT)
      call rti_abort('sfcoa_sfcsta: CANNOT FIND ANY RECORDS ON INPUT FILE: ' // trim(analysisCovariance))
    ENDIF

10  CONTINUE

    ICOUNT = ICOUNT + 1
    SAVREC(ICOUNT) = IREC
    IREC = FSTSUI(IUCOV,NI,NJ,NK)
    IF (IREC .GE. 0) GO TO 10
    !
    DO I=1,ICOUNT
      IER = FSTPRM(SAVREC(I),SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                &
           SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
           SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      allocate(XBUF(SNI*SNJ*SNK))
      IER = FSTLIR(XBUF,IUCOV,SNI,SNJ,SNK,-1,CSETIK,SP1,SP2,SP3,                      &
           CSTYP,CSNOM)
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                &
           SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,CSTYP,                   &
           CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,QFIRST)
      deallocate(XBUF)
    end DO

    !
    QTM = .FALSE.
    QPN = .FALSE.
    QSD = .FALSE.
    QUV = .FALSE.
    QPR = .FALSE.
    QBIAS = .FALSE.
    QTD = .FALSE.
    QHR = .FALSE.
    QSSS = .FALSE.
    IF (nomvar .EQ. 'PN') THEN
      QPN = .TRUE.
    ELSE
      IF (nomvar .EQ. 'TM') THEN
        QTM = .TRUE.
      ELSE
        IF (nomvar .EQ. 'SD') THEN
          QSD = .TRUE.
        ELSE
          IF (nomvar .EQ. 'UV') THEN
            QUV = .TRUE.
          ELSE
            IF (nomvar .EQ. 'PR') THEN
              QPR = .TRUE.
            ELSE
              IF (nomvar .EQ. 'BIAS') THEN
                QBIAS = .TRUE.
              ELSE
                IF (nomvar .EQ. 'HR') THEN
                  QHR = .TRUE.
                ELSE
                  IF (nomvar .EQ. 'TD') THEN
                    QTD = .TRUE.
                  ELSE
                    IF (nomvar .EQ. 'SSSA') THEN
                      QSSS = .TRUE.
                    ELSE
                      IER = FSTFRM(IUCOV)
                      IER = FSTFRM(IUOUT)
                      IER = FCLOS(IUCOV)
                      IER = FCLOS(IUOUT)

                      call rti_abort('sfcoa_sfcsta: QAPPLIC' // trim(nomvar) // ' MUST BE UV, PN, TM, PR, BIAS, TD, SD, HR OR SSSA')
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDIF
    !
    !___VA CHERCHER LA LISTE DE NIVEAUX EN SE SERVANT DE 'K', 'LV'
    !
    IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'K','LV')
    IF (IREC .LT. 0) THEN
      IER = FSTFRM(IUCOV)
      IER = FSTFRM(IUOUT)
      IER = FCLOS(IUCOV)
      IER = FCLOS(IUOUT)
      call rti_abort('sfcoa_sfcsta: CANNOT FIND RECORD OF TYPE K WITH NAME LV IN FILE: ' // trim(screenCovariance))
    ENDIF
    !
    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,LEVX,                 &
         IP2,IP3,CTYPV,CNOMX,CETIK,CGRTYP,IG1,IG2,IG3,IG4,                    &
         SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    !
    !___SET THE FORECAST ERRORS FOR THE SURFACE ANALYSES
    !
    IREC = FSTINF(IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,'P','GZ')
    allocate(XBUF(NI*NJ*NK))
    IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,SP1,                 &
         SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,                   &
         SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IF (QUV .OR. QPN) THEN
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
           SP3,'P','GZ')
      WRITE(6,610)nomvar(1:2)
610   FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
           ' 5.0.')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = 5.0
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
           CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      !
      !_________SET THE FORECAST ERROR FOR THE SURFACE HUMIDITY ANALYSIS
      !
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
           SP3,'P','ES')
      WRITE(6,615)nomvar(1:2)
615   FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
           ' 8.5.')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = 8.5
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
           'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF

    IF (QHR) THEN
      !
      !_________SET THE FORECAST ERROR FOR THE RELATIVE HUMIDITY ANALYSIS
      !
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
           SP3,'P','ES')
      WRITE(6,616)nomvar(1:2)
616   FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
           ' 0.01')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = 0.01
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
           'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF

    IF (QTD) THEN
      !
      !_________SET THE FORECAST ERROR FOR THE DEWPOINT TEMPERATURE ANALYSIS
      !
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,SP1,SP2,                          &
           SP3,'P','ES')
      VARBAK = 6.0
      WRITE(6,617)nomvar(1:2),VARBAK
617   FORMAT(' FOR ',A2,'. SETTING THE FORECAST ERROR VARIANCE TO',                 &
           F5.2,'K2')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = VARBAK
      enddo

      !_________75N TO 90N
      XBUF(1) = 9.0
      !_________60N TO 75N
      XBUF( 1*NI + 1) = 9.0
      !_________60S TO 75S
      XBUF(10*NI + 1) = 9.0
      !_________75S TO 90S
      XBUF(11*NI + 1) = 9.0
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,CSTYP,                    &
           'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,'P','TT')
      VARBAK = 5.0
      WRITE(6,618)VARBAK
618   FORMAT(' FOR TT2M. SETTING THE FORECAST ERROR VARIANCE TO',                   &
           F5.2,'K2')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = VARBAK
      end DO
      !_________75N TO 90N
      XBUF(1) = 9.0
      !_________60N TO 75N
      XBUF( 1*NI + 1) = 9.0
      !_________45S TO 60S
      XBUF(9*NI + 1) = 3.0
      !_________60S TO 75S
      XBUF(10*NI + 1) = 9.0
      !_________75S TO 90S
      XBUF(11*NI + 1) = 9.0
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
           'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF

    IF (QUV .OR. QSD) THEN
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
           'P','ES')
      VARBAK = 10.0
      WRITE(6,620)nomvar,VARBAK
620   FORMAT(' SETTING FORECAST ERROR VARIANCE FOR ',A8,' TO',F5.2)
      DO I=1,NJ
        IF (QUV) XBUF((I-1)*NI + 1) = 5.0
        IF (QSD) XBUF((I-1)*NI + 1) = VARBAK
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
           'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF

    IF (QTM) THEN
      VARBAK = 1.00
      WRITE(6,620)nomvar,VARBAK
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
           'P','TT')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = VARBAK
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
           'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF

    IF (QSSS) THEN
      VARBAK = 1.00
      WRITE(6,620)nomvar,VARBAK
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
           'P','TT')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = VARBAK
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
           'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF

    IF (QBIAS) THEN
      VARBAK = 0.04
      WRITE(6,620)nomvar,VARBAK
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
           'P','TT')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = VARBAK
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
           'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF
    IF (QPR) THEN
      VARBAK = 0.20
      WRITE(6,620)nomvar,VARBAK
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CETIK,-1,-1,-1,                          &
           'P','ES')
      DO I=1,NJ
        !
        !_________MODIFY PREDICTION ERROR FROM VALUE OF 0.023
        !
        XBUF((I-1)*NI + 1) = VARBAK
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                           &
           SDATE,SDEET,SPAS,NI,NJ,NK,SP1,SP2,SP3,'P',                      &
           'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
    ENDIF
    deallocate(XBUF)
    !
    !_____NOW SET THE SURFACE ANALYSIS FUNCTION WIDTHS
    !
    IF (QUV .OR. QSD) THEN
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','ES')
      allocate(XBUF(NI*NJ*NK))
      IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,SP1,                 &
           SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,SG4,                   &
           SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
           'ES')
      WRITE(6,630)nomvar
630   FORMAT(' SETTING THE CORRELATION FUNCTION WIDTHS FOR ',A8)
      DO I=1,NJ
        IF (QUV) XBUF((I-1)*NI + 1) = 0.0053
        !          IF (QSD) XBUF((I-1)*NI + 1) = 0.013
        !          IF (QSD) XBUF((I-1)*NI + 1) = 0.014
        IF (QSD) XBUF((I-1)*NI + 1) = 0.018
      end DO
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                             &
           SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                     &
           'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      deallocate(XBUF)
    ENDIF

    IF (QPR) THEN
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','ES')

      allocate(XBUF(NI*NJ*NK))

      IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
           SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
           SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
           'ES')
      !
      DO I=1,NJ
        !
        !_________MODIFY WIDTH PARAMETER FROM VALUE OF 0.014
        !
        XBUF((I-1)*NI + 1) = 0.016
      end DO
      !
      OREC = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                             &
           SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                     &
           'ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)

      deallocate(XBUF)
    ENDIF

    IF (QPN) THEN
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','UU')

      allocate(XBUF(NI*NJ*NK*4))

      IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
           SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
           SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
           'UU')
      IREC = FSTLIR(XBUF(NI*NJ*NK + 1),IUOUT,NI,NJ,NK,-1,CSETIK,                      &
           -1,-1,-1,'H','GZ')
      IREC = FSTLIR(XBUF(2*NI*NJ*NK + 1),IUOUT,NI,NJ,NK,-1,CSETIK,                    &
           -1,-1,-1,'H','TT')
      IREC = FSTLIR(XBUF(3*NI*NJ*NK + 1),IUOUT,NI,NJ,NK,-1,CSETIK,                    &
           -1,-1,-1,'H','ES')
      DO I=1,NJ
        XBUF((I-1)*NI + 1)              = 0.0065
        XBUF(NI*NJ*NK + (I-1)*NI + 1)   = 0.0065
        ! TS 425km XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.008
        ! TS 355km XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.0095
        ! TS 300km XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.0113
        XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.008
        ! ES 239km XBUF(3*NI*NJ*NK + (I-1)*NI + 1) = 0.009
        ! ES 200km XBUF(3*NI*NJ*NK + (I-1)*NI + 1) = 0.0107
        XBUF(3*NI*NJ*NK + (I-1)*NI + 1) = 0.009
        IF (I .GT. (NJ/2 - 4) .AND. I .LE. (NJ/2 + 4)) THEN
          XBUF((I-1)*NI + 1)            = 0.0055
          XBUF(NI*NJ*NK + (I-1)*NI + 1) = 0.0055
        ENDIF
        IF (I .GT. (NJ/2 - 2) .AND. I .LE. (NJ/2 + 2)) THEN
          !
          !___________TROPICS: 30S TO 30N
          !
          XBUF((I-1)*NI + 1)              = 0.0045
          XBUF(NI*NJ*NK + (I-1)*NI + 1)   = 0.0045
          XBUF(2*NI*NJ*NK + (I-1)*NI + 1) = 0.006
        ENDIF
      end DO

      IER = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                              &
           SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
           'UU',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      IER = FSTECR(XBUF(NI*NJ*NK + 1),FSTECR_WORK_ARRAY,SPAK,                                      &
           IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                &
           'GZ',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)
      IER = FSTECR(XBUF(2*NI*NJ*NK + 1),FSTECR_WORK_ARRAY,                                         &
           SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,                   &
           SP3,'H','TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,                    &
           REWRIT)
      IER = FSTECR(XBUF(3*NI*NJ*NK + 1),FSTECR_WORK_ARRAY,                                         &
           SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,                   &
           SP3,'H','ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,                    &
           REWRIT)

      deallocate(XBUF)
    ENDIF

    IF (QHR .OR. QTD) THEN
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','ES')

      allocate(XBUF(NI*NJ*NK*4))

      IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
           SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
           SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,                                 &
           -1,-1,-1,'H','TT')
      !_______75N TO 90N
      XBUF(1) = 0.017
      !_______60N TO 75N
      XBUF( 1*NI + 1) = 0.017
      !_______45N TO 60N
      XBUF( 2*NI + 1) = 0.027
      !_______30N TO 45N
      XBUF( 3*NI + 1) = 0.023
      !
      !_______TROPICS: 30N TO EQ
      !
      XBUF(4*NI + 1) = 0.0095
      XBUF(5*NI + 1) = 0.011
      !
      !_______TROPICS: EQ TO 30S
      !
      XBUF(6*NI + 1) = 0.016
      XBUF(7*NI + 1) = 0.017
      !_______30S TO 45S
      XBUF( 8*NI + 1) = 0.024
      !_______45S TO 60S
      XBUF( 9*NI + 1) = 0.024
      !_______60S TO 75S
      XBUF(10*NI + 1) = 0.0105
      !_______75S TO 90S
      XBUF(11*NI + 1) = 0.0105
      IER = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,                      &
           SNJ,SNK,SP1,SP2,SP3,'H','TT',CSETIK,CSGR,SG1,                      &
           SG2,SG3,SG4,DATYP,REWRIT)
      IREC = FSTLIR(XBUF(1),IUOUT,NI,NJ,NK,-1,CSETIK,                                 &
           -1,-1,-1,'H','ES')
      !_______75N TO 90N
      XBUF(1) = 0.0100
      !_______60N TO 75N
      XBUF( 1*NI + 1) = 0.011
      !_______45N TO 60N
      XBUF( 2*NI + 1) = 0.013
      !_______30N TO 45N
      XBUF( 3*NI + 1) = 0.013
      !
      !_______TROPICS: 30N TO EQ
      !
      XBUF(4*NI + 1) = 0.006
      XBUF(5*NI + 1) = 0.007
      !
      !_______TROPICS: EQ TO 30S
      !
      XBUF(6*NI + 1) = 0.0095
      XBUF(7*NI + 1) = 0.0100
      !_______30S TO 45S
      XBUF( 8*NI + 1) = 0.0125
      !_______45S TO 60S
      XBUF( 9*NI + 1) = 0.0125
      !_______60S TO 75S
      XBUF(10*NI + 1) = 0.013
      !_______75S TO 90S
      XBUF(11*NI + 1) = 0.011
      IER = FSTECR(XBUF,FSTECR_WORK_ARRAY,                                                      &
           SPAK,IUOUT,SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,                   &
           SP3,'H','ES',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,                    &
           REWRIT)

      deallocate(XBUF)
    ENDIF

    IF (QTM) THEN
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','TT')

      allocate(XBUF(NI*NJ*NK))

      IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
           SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
           SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H','TT')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = 0.080
      end DO
      !*
      !*_______formerly used these widths from 45N-60N and from 45S-60S
      !*
      !           xbuf(9*NI + 1) = 0.060
      !           xbuf(2*NI + 1) = 0.060
      !
      !_______set widths from 30N-45N and from 30S-45S
      !
      xbuf(3*NI + 1) = 0.052
      xbuf(8*NI + 1) = 0.052
      !
      !_______set widths from 15N-30N and from 15S-30S
      !
      xbuf(4*NI + 1) = 0.044
      xbuf(7*NI + 1) = 0.044
      !
      !_______keep broader functions from 15N to 15S
      !
      xbuf(5*NI + 1) = 0.034
      xbuf(6*NI + 1) = 0.034
      IER = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                              &
           SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
           'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)

      deallocate(XBUF)
    ENDIF

    IF (QSSS) THEN
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','TT')

      allocate(XBUF(NI*NJ*NK))

      IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
           SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
           SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H','TT')
      DO I=1,NJ
        XBUF((I-1)*NI + 1) = 0.030
      end DO
      IER = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                              &
           SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
           'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)

      deallocate(XBUF)
    ENDIF

    IF (QBIAS) THEN
      IREC = FSTINF(IUOUT,NI,NJ,NK,-1,' ',-1,-1,-1,'H','TT')

      allocate(XBUF(NI*NJ*NK))

      IER = FSTPRM(IREC,SDATE,SDEET,SPAS,SNI,SNJ,SNK,NBITS,DATYP,                     &
           SP1,SP2,SP3,CSTYP,CSNOM,CSETIK,CSGR,SG1,SG2,SG3,                   &
           SG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IREC = FSTLIR(XBUF,IUOUT,NI,NJ,NK,-1,CSETIK,-1,-1,-1,'H',                       &
           'TT')
      WRITE(6,625)
625   FORMAT('SEA-SURFACE TEMPERATURE SATELLITE BIAS (BIAS).',                        &
           ' SETTING FUNCTION WIDTH TO 0.00453 (750 KM)')
      DO I=1,NJ
        !           XBUF((I-1)*NI + 1) = 0.006
        !           XBUF((I-1)*NI + 1) = 0.0052
        XBUF((I-1)*NI + 1) = 0.00453
      end DO
      !
      !_______now set widths from 60N-90N and from 60S-90S
      !       0.0060  corresponds to an e-folding distance of 566 km
      !       0.0052  corresponds to an e-folding distance of 653 km
      !       0.00453 corresponds to an e-folding distance of 750 km
      !       0.00340 corresponds to an e-folding distance of 1000 km
      !       0.00113 corresponds to an e-folding distance of 3000 km
      !
      xbuf(11*NI + 1) = 0.00113
      xbuf(10*NI + 1) = 0.00113
      xbuf( 9*NI + 1) = 0.00340
      !        xbuf(1*NI + 1)  = 0.00113
      !        xbuf(1)         = 0.00113
      IER = FSTECR(XBUF,FSTECR_WORK_ARRAY,SPAK,IUOUT,                                              &
           SDATE,SDEET,SPAS,SNI,SNJ,SNK,SP1,SP2,SP3,'H',                      &
           'TT',CSETIK,CSGR,SG1,SG2,SG3,SG4,DATYP,REWRIT)

      deallocate(XBUF)
    ENDIF

    !___END OF JOB, CLOSE ALL FILES
    IER = FSTFRM(IUCOV)
    IER = FSTFRM(IUOUT)
    IER = FCLOS(IUCOV)
    IER = FCLOS(IUOUT)

605 FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',/,A)
    STOP

  end subroutine sfcoa_sfcsta

  !--------------------------------------------------------------------------
  ! sfcoa_deepsoiltemperature
  !--------------------------------------------------------------------------
  subroutine sfcoa_deepsoiltemperature(tsAnal, deepSoilTemperature, cetiket)
    !
    !AUTHOR   - B. BRASNETT -  JULY 92
    !
    !REVISED:   B. BRASNETT - JUNE 1998  YEAR 2000 COMPATIBILITY
    !
    !:Purpose: COMPUTES THE DEEP SOIL TEMPERATURE USING THE
    !          FORMULA: NEW TP = 0.80*OLD TP + 0.20* CURRENT TS
    !
    implicit none

    ! Arguments:
    CHARACTER(len=*), intent(in) :: tsAnal ! file containing the latest TS analysis
    CHARACTER(len=*), intent(in) :: deepSoilTemperature ! file containing the deep soil temperature analyses (will be updated)
    CHARACTER(len=*), intent(in) :: cetiket ! Etiket used to write the field in the file 'deepSoilTemperature'

    ! Constants
    integer, parameter :: DATYPR = 1
    integer, parameter :: NPACK = -16
    real(4), parameter :: WEIGHT = 0.20

    ! Locals:
    INTEGER HOUR,YEAR,J,K
    INTEGER IUOAS,IUTS
    INTEGER IER,IP1,IP2,IP3,IREC,NIA,NJA,NKA,NTOT
    INTEGER NI,NJ,NK,NPAS,DEET,IDATE,NBITS,DATYP,IG1,IG2,IG3,IG4
    INTEGER SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3
    INTEGER NHRS,I,ADATE,ADEET,ANPAS,ANBITS,ADATYP,IG1A,IG2A,IG3A,IG4A
    INTEGER IRECTMP,DATEMP,IP3TS,KHEM,VDIR,NLAT,NLATH,NLONG
    INTEGER TOT,IG3TS,IG4TS,NIO,NJO,NKO,LL,MM
    INTEGER RDATTS,RTIMTS,RDATTP,RTIMTP
    INTEGER PDATE(14)
    REAL(8) :: XNHRS
    REAL, allocatable :: LA(:),LO(:),WRK1(:),WRK2(:),ANAL(:)
    REAL, allocatable :: NEWTP(:),OLDTP(:)
    CHARACTER(len=12) :: CETIK, CETIKA
    CHARACTER(len=1)  :: CTYP,CGTP,CTYPA,CGTPA,CTSGTYP
    CHARACTER(len=4)  :: CNAME,CSEARCH

    IUTS = 0
    IER = FNOM(IUTS,tsAnal,'RND',0)
    IUOAS = 0
    IER = FNOM(IUOAS,deepSoilTemperature,'RND',0)
    !
    !_____OPEN STANDARD FILES
    !
    IER = FSTOUV(IUTS,'RND')
    IER = FSTOUV(IUOAS,'RND')
    !
    !_____FIND THE MOST RECENT SURFACE TEMPERATURE ANALYSIS
    !
    IREC = FSTINF(IUTS,NI,NJ,NK,-1,' ',-1,-1,-1,'A','TS')
    IF (IREC .LT. 0) THEN
      IER = FSTFRM (IUOAS)
      IER = FSTFRM (IUTS)
      call rti_abort(' TS FIELD NOT FOUND IN FILE ' // trim(tsAnal))
    ELSE
      IER = FSTPRM(IREC,IDATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1,IP2,                 &
           IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,IG3,IG4,SWA,LNG,                 &
           DLTF,UBC,EXT1,EXT2,EXT3)
      IP3TS = IP3
      !
      !_______NOW WRITE AN INFORMATIVE MESSAGE AND READ THE SURFACE TEMPERATURE
      !       ANALYSIS
      !
      CALL NEWDATE(IDATE,RDATTS,RTIMTS,-3)
      YEAR = RDATTS/10000
      HOUR = RTIMTS/10000
      PDATE(14) = IDATE
      CALL DATMGP(PDATE)
      WRITE(6,620)PDATE(7),PDATE(8),PDATE(9),YEAR,HOUR
620   FORMAT('-CALCULATING DEEP SOIL TEMPERATURE FOR',3A4,', ',I4,', ',I4.4,'GMT.')
      allocate(ANAL(NI*NJ))
      allocate(WRK1(NI*NJ))
      allocate(WRK2(NI*NJ))
      IER = FSTLIR(ANAL,IUTS,NI,NJ,NK,IDATE,CETIK,IP1,IP2,IP3,CTYP,CNAME)
      IF (CGTP .EQ. 'G') THEN
        !
        !_________GET THE LATITUDES AND LONGITUDES OF THE SURFACE TEMP'S GLOBAL
        !         GAUSSIAN GRID
        !
        KHEM = IG1
        VDIR = IG2
        NLAT = NJ
        NLATH = NJ/2
        NLONG = NI
        CTSGTYP = CGTP
        IG3TS = IG3
        IG4TS = IG4
        allocate(LA(NI*NJ))
        allocate(LO(NI*NJ))
        CALL GRGG(LA,LO,NI,NLAT,WRK1,KHEM)
        ! Ensure TOT equals number of gridpoints (NI*NJ) — was missing
        TOT = NI * NJ
        !
        DO I=1, TOT
          WRK2(I) = ANAL(I)
        end DO
        deallocate(WRK1)
        deallocate(LA)
        deallocate(LO)
        !
        !_________NOW LOOK FOR THE LATEST DEEP SOIL TEMPERATURE ANALYSIS
        !
        IREC = FSTINF(IUOAS,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','TP')
        IF (IREC .LT. 0) THEN
          WRITE(6,630) tsAnal
630       FORMAT(' TP FIELD NOT FOUND IN FILE ',A78)
          WRITE(6,695)
          IER = FSTECR(ANAL,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                      &
               NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                     &
               IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
        ELSE
          IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
               ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                     &
               IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
               EXT2,EXT3)
40        CONTINUE
          IRECTMP = FSTSUI(IUOAS,NIA,NJA,NKA)
          IF (IRECTMP .GE. 0) THEN
            IER = FSTPRM(IRECTMP,DATEMP,ADEET,ANPAS,NIA,NJA,NKA,                      &
                 ANBITS,ADATYP,IP1,IP2,IP3,CTYPA,CNAME,                       &
                 CETIKA,CGTPA,IG1A,IG2A,IG3A,IG4A,SWA,LNG,                    &
                 DLTF,UBC,EXT1,EXT2,EXT3)
            CALL DIFDATR(ADATE,DATEMP,XNHRS)
            NHRS = INT(XNHRS)
            IF (NHRS .LT. 0) THEN
              IREC = IRECTMP
              ADATE = DATEMP
            ENDIF
            GO TO 40
          ENDIF
          IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
               ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                   &
               IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
               EXT2,EXT3)
          !
          !___________CHECK TO SEE IF GRIDS MATCH
          !
          IF (CGTPA .EQ. CTSGTYP .AND. IG1A .EQ. KHEM  .AND.                          &
               IG2A .EQ. VDIR    .AND. IG3A .EQ. IG3TS .AND.                          &
               IG4A .EQ. IG4TS   .AND.  NIA .EQ. NLONG .AND.                          &
               NJA .EQ. NLAT)       THEN
            !
            !_____________CHECK TO SEE IF THIS SURFACE TEMPERATURE FIELD HAS ALREADY
            !             BEEN ADDED TO THE DEEP SOIL TEMPERATURE FIELD.
            !             IF IT HAS, DO NOT ADD IT.
            !
            CALL DIFDATR(IDATE,ADATE,XNHRS)
            NHRS = INT(XNHRS)
            WRITE(6,640) NHRS
640         FORMAT(' THE DATE OF THE MOST RECENT TS ANALYSIS ',                       &
                 'DIFFERS FROM THE DATE OF',/,' THE MOST RECENT ',                  &
                 'TP ANALYSIS BY',I3,' HOURS.')
            IF (NHRS .LE. 0) THEN
              CALL NEWDATE(IDATE,RDATTS,RTIMTS,-3)
              CALL NEWDATE(ADATE,RDATTP,RTIMTP,-3)
              RDATTS = RDATTS*100 + RTIMTS/1000000
              RDATTP = RDATTP*100 + RTIMTP/1000000
              WRITE(6,650)RDATTS,RDATTP
650           FORMAT(' FIELD APPEARS TO HAVE BEEN ADDED ONCE ',                       &
                   'ALREADY.'/,' TS DATE=',I10,', TP DATE=',I10)
            ELSE
              NTOT = NI*NJ*NK
              allocate(OLDTP(NTOT))
              allocate(NEWTP(NTOT))
              IER = FSTLIR(OLDTP,IUOAS,NI,NJ,NK,ADATE,CETIKA,IP1,                     &
                   IP2,IP3,'A','TP')
              DO I=1,NTOT
                NEWTP(I) = (1. - WEIGHT)*OLDTP(I) + WEIGHT*ANAL(I)
              end DO
              !
              !_______________ERASE (OLD) TP ANALYSIS HAVING THE SAME IP1,IP2, AND IP3
              !               ATTRIBUTES BUT NOT NECESSARILY THE SAME ETIKET OR
              !               RESOLUTION
              !
              IREC = FSTINF(IUOAS,NIO,NJO,NKO,-1,' ',IP1,IP2,IP3TS,                   &
                   'A','TP')
              IF (IREC .GE. 0) IER = FSTEFF(IREC)
              IER = FSTECR(NEWTP,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                 &
                   NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                 &
                   IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
              deallocate(OLDTP)
              deallocate(NEWTP)
            ENDIF
          ELSE
            WRITE(6,660)CGTPA,IG1A,IG2A,IG3A,IG4A,NIA,NJA,NKA
660         FORMAT(' TP NOT ON THE SAME GRID AS TS. ABORTING.',/,                     &
                 ' CGTPTP=',A1,', IG1TP=',I5,', IG2TP=',I5,                         &
                 ', IG3TP=',I5,', IG4TP=',I5,', NITP=',I4,                          &
                 ', NJTP=',I4,', NKTP=',I4)
            IER = FSTFRM (IUOAS)
            IER = FSTFRM (IUTS)
            call rti_abort('sfcoa_deepsoiltemperature: abort!')
          ENDIF
        ENDIF
      ELSEIF (CGTP .EQ. 'Z') THEN
        NTOT = NI*NJ
        !
        !_________REGIONAL MODE
        !
        CSEARCH = '>>'
        IREC = FSTINF(IUOAS,I,J,K,-1,' ',-1,-1,-1,' ',CSEARCH)
        IF (IREC .LT. 0) THEN
          IER = FSTFRM (IUOAS)
          IER = FSTFRM (IUTS)
          call rti_abort('sfcoa_deepsoiltemperature: RECORD ' // trim(CSEARCH) // ' NOT FOUND ON FILE NUMBER ' // str(IUOAS))
        ENDIF
        IF (I .NE. NI) THEN
          IER = FSTFRM (IUOAS)
          IER = FSTFRM (IUTS)
          call rti_abort('sfcoa_deepsoiltemperature: DIMENSION OF RECORD ' // trim(CSEARCH) // ' INCONSISTENT WITH DIMENSION OF TS FIELD.')
        ENDIF
        LL = I
        CSEARCH = '^^'
        IREC = FSTINF(IUOAS,I,J,K,-1,' ',-1,-1,-1,' ',CSEARCH)
        IF (IREC .LT. 0) THEN
          IER = FSTFRM (IUOAS)
          IER = FSTFRM (IUTS)
          call rti_abort('sfcoa_deepsoiltemperature: RECORD ' // trim(CSEARCH) // ' NOT FOUND ON FILE NUMBER ' // str(IUOAS))
        ENDIF
        IF (J .NE. NJ) THEN
          IER = FSTFRM (IUOAS)
          IER = FSTFRM (IUTS)
          call rti_abort('sfcoa_deepsoiltemperature: DIMENSION OF RECORD ' // trim(CSEARCH) // ' INCONSISTENT WITH DIMENSION OF TS FIELD.')
        ENDIF
        MM = J
        !
        DO I=1, NTOT
          WRK2(I) = ANAL(I)
        end DO
        deallocate(WRK1)
        !
        !_________NOW LOOK FOR THE LATEST DEEP SOIL TEMPERATURE ANALYSIS
        !
        IREC = FSTINF(IUOAS,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','TP')
        IF (IREC .LT. 0) THEN
          WRITE(6,630) tsAnal
          WRITE(6,695)
          IER = FSTECR(ANAL,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                      &
               NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                     &
               IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
        ELSE
          IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
               ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                     &
               IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
               EXT2,EXT3)
80        CONTINUE
          IRECTMP = FSTSUI(IUOAS,NIA,NJA,NKA)
          IF (IRECTMP .GE. 0) THEN
            IER = FSTPRM(IRECTMP,DATEMP,ADEET,ANPAS,NIA,NJA,NKA,                      &
                 ANBITS,ADATYP,IP1,IP2,IP3,CTYPA,CNAME,                       &
                 CETIKA,CGTPA,IG1A,IG2A,IG3A,IG4A,SWA,LNG,                    &
                 DLTF,UBC,EXT1,EXT2,EXT3)
            CALL DIFDATR(ADATE,DATEMP,XNHRS)
            NHRS = INT(XNHRS)
            IF (NHRS .LT. 0) THEN
              IREC = IRECTMP
              ADATE = DATEMP
            ENDIF
            GO TO 80
          ENDIF
          IER = FSTPRM(IREC,ADATE,ADEET,ANPAS,NIA,NJA,NKA,ANBITS,                     &
               ADATYP,IP1,IP2,IP3,CTYPA,CNAME,CETIKA,CGTPA,                   &
               IG1A,IG2A,IG3A,IG4A,SWA,LNG,DLTF,UBC,EXT1,                     &
               EXT2,EXT3)
          !
          !___________CHECK TO SEE IF GRIDS MATCH
          !
          IF (CGTPA .EQ. CGTP .AND. IG1A .EQ. IG1 .AND. IG2A .EQ. IG2                 &
               .AND. IG3A .EQ. IG3 .AND. IG4A .EQ. IG4                 &
               .AND. NIA .EQ. NI .AND. NJA .EQ. NJ) THEN
            !
            !_____________CHECK TO SEE IF THIS SURFACE TEMPERATURE FIELD HAS ALREADY
            !             BEEN ADDED TO THE DEEP SOIL TEMPERATURE FIELD.
            !             IF IT HAS, DO NOT ADD IT.
            !
            CALL DIFDATR(IDATE,ADATE,XNHRS)
            NHRS = INT(XNHRS)
            WRITE(6,640) NHRS
            IF (NHRS .LE. 0) THEN
              CALL NEWDATE(IDATE,RDATTS,RTIMTS,-3)
              CALL NEWDATE(ADATE,RDATTP,RTIMTP,-3)
              RDATTS = RDATTS*100 + RTIMTS/1000000
              RDATTP = RDATTP*100 + RTIMTP/1000000
              WRITE(6,650)RDATTS,RDATTP
            ELSE
              allocate(NEWTP(NTOT))
              allocate(OLDTP(NTOT))
              IER = FSTLIR(OLDTP,IUOAS,NIA,NJA,NKA,ADATE,CETIKA,IP1,                  &
                   IP2,IP3,'A','TP')
              DO I=1,NTOT
                NEWTP(I) = (1. - WEIGHT)*OLDTP(I) + WEIGHT*ANAL(I)
              end DO
              deallocate(OLDTP)
              !
              !_______________ERASE (OLD) TP ANALYSIS HAVING THE SAME IP1,IP2, AND IP3
              !               ATTRIBUTES BUT NOT NECESSARILY THE SAME ETIKET OR
              !               RESOLUTION
              !
              IREC = FSTINF(IUOAS,NIO,NJO,NKO,-1,' ',IP1,IP2,IP3TS,                   &
                   'A','TP')
              IF (IREC .GE. 0) IER = FSTEFF(IREC)
              IER = FSTECR(NEWTP,WRK2,NPACK,IUOAS,IDATE,DEET,NPAS,NI,                 &
                   NJ,NK,IP1,IP2,IP3TS,'A','TP',CETIKET,CGTP,                 &
                   IG1,IG2,IG3,IG4,DATYPR,.TRUE.)
              deallocate(NEWTP)
            ENDIF
          ELSE
            WRITE(6,660)CGTPA,IG1A,IG2A,IG3A,IG4A,NIA,NJA,NKA
            IER = FSTFRM (IUOAS)
            IER = FSTFRM (IUTS)
            call rti_abort('sfcoa_deepsoiltemperature: abort!')
          ENDIF
        ENDIF
      ENDIF
      deallocate(ANAL)
      deallocate(WRK2)
    ENDIF

    !
    !___CLOSE ALL STANDARD FILES
    !
    IER = FSTFRM (IUOAS)
    IER = FSTFRM (IUTS)

600 FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',A78)
670 FORMAT(' RECORD ',A4,' NOT FOUND ON FILE NUMBER',I4)
680 FORMAT(' DIMENSION OF RECORD ',A4,' INCONSISTENT WITH DIMENSION',                 &
         ' OF TS FIELD.')
695 FORMAT(' WRITING THE CURRENT SURFACE TEMPERATURE ANALYSIS AS THE',                &
         ' NEW DEEP SOIL TEMPERATURE ANALYSIS')

  end subroutine sfcoa_deepsoiltemperature

  !--------------------------------------------------------------------------
  ! grgg (private)
  !--------------------------------------------------------------------------
  subroutine grgg(XLAT,XLON,NI,NJ,ROOTS,MODE)
    !
    !AUTEUR   - M. VALIN  -  JAN 82
    !
    !REVISION 001  C. THIBEAULT  -  MARS 83   CONVERSION AU CODE CRAY
    !
    !:Purpose: CALCULE LA LATITUDE ET LA LONGITUDE DE CHACUN
    !          DES POINTS D'UNE GRILLE GAUSSIENNE.
    !
    implicit none

    ! Arguments:
    integer, intent(in)  :: ni
    integer, intent(in)  :: nj
    REAL(4), intent(out) :: XLAT(NI,NJ)
    REAL(4), intent(out) :: XLON(NI,NJ)
    REAL(4), intent(out) :: ROOTS(NJ)
    integer, intent(in)  :: mode

    ! RDTODG = 180/PIE, DGTORD = PIE/180
    real(4), parameter :: PIE = 3.1415926535898
    real(4), parameter :: RDTODG = 57.295779513082
    real(4), parameter :: DGTORD = 1.7453292519943E-2

    ! Locals:
    integer :: npoly, i, j
    real(4) :: dlon, xla

    DLON = 360. / NI
    NPOLY = NJ
    IF (MODE.NE. GLOBAL) THEN
      NPOLY = NJ*2
    ENDIF
    CALL DGAUSS(NPOLY,ROOTS,MODE)
    DO J=1,NJ
      XLA = 90. - RDTODG * ACOS(ROOTS(NJ+1-J))
      DO I=1,NI
        XLAT(I,J) = XLA
        XLON(I,J) = (I-1) * DLON
      end DO
    endDO

  end SUBROUTINE GRGG

  !--------------------------------------------------------------------------
  ! sfcoa_topographyFilter
  !--------------------------------------------------------------------------
  subroutine sfcoa_topographyFilter(derisfc, filteredObs, rejects, climato, deltaZ, qdribu)
    !
    !AUTHOR   - B. BRASNETT -  MAY 1997
    !
    !:Purpose: ELIMINATES TEMPERATURE REPORTS FROM STATIONS THAT ARE MORE
    !          THAN 400M FROM THE GRIDDED TOPOGRAPHY
    !

    implicit none

    ! Arguments:
    character(len=*), intent(in) :: derisfc ! input observations
    character(len=*), intent(in) :: filteredObs ! observations accepted by the topography filter
    character(len=*), intent(in) :: rejects ! observations rejected by the topography filter
    character(len=*), intent(in) :: climato ! topography and land-sea mask on a global gaussian grid
    real(4),          intent(in) :: deltaZ  ! allowed diffrence in elevation between the station and the topography in meters
    logical,          intent(in) :: qdribu  ! include drifters in the arctic ocean

    ! Constants
    integer, parameter :: LNMX  = 10000
    integer, parameter :: NPACK = -16
    integer, parameter :: DATYPR = 1

    ! Locals:
    INTEGER BURPREC(LNMX)
    INTEGER IUSM1,IUSMOUT,IUREJ
    INTEGER IUCLIM,IER,NI,NJ,NK,IREC
    INTEGER NPAS,LEVEL
    INTEGER CVALID,CTIME,G1CL,G2CL,G3CL,G4CL
    INTEGER IP2,IP3,NIC,NJC,NKC
    INTEGER NBITS,TOTOUT,ITOTC
    INTEGER KSYM
    INTEGER DATYP,EXT1,EXT2,EXT3,SWA,UBC,LNG,DLTF
    INTEGER TEMPS,GFLGS,RUNN,NBLK,SUP,XAUX,NXAUX,NSUP,NSTNS,HANDLE
    INTEGER IDTYP,LATI,LONG,DX,DY,ELEVATN,DRCV,OARS,YMD,GDGEM
    LOGICAL QREG
    CHARACTER(len=9) :: STNID
    CHARACTER(len=12) :: CETIKCL
    CHARACTER(len=8) :: CSTATUS
    CHARACTER(len=4) :: CNOMC
    CHARACTER(len=1) :: CTYPCL,CGTPCL
    REAL, allocatable :: ELEV(:),LAT(:),LON(:),MEFLD(:)

    ! Externals:
    integer, external :: EZQKDEF,GDLLSVAL,EZSETVAL,EZSETOPT
    integer, external :: MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFOPN,MRFCLS,NUMBLKS

    KSYM = 1
    QREG = .FALSE.
    CSTATUS='OK'

    IUSM1 = 0
    IER = FNOM(IUSM1,derisfc,'RND',0)
    IUSMOUT = 0
    IER = FNOM(IUSMOUT,filteredObs,'RND',0)
    IUREJ = 0
    IER = FNOM(IUREJ,rejects,'RND',0)
    IUCLIM = 0
    IER = FNOM(IUCLIM,climato,'RND+OLD+R/O',0)

    IF (QDRIBU) WRITE(6,600)
600 FORMAT('INCLUDING TEMPERATURES FROM DRIFTERS IN THE ARCTIC OCEAN')

    !
    !_____OUVERTURE DES FICHIERS
    !
    IER = FSTOUV(IUCLIM,'RND')
    WRITE(6,630) IER,climato
    !
    !_____OPEN THE INPUT DERIVATE
    !
    IER = NUMBLKS(IUSM1)
    IF (IER .EQ. 0 ) THEN
      WRITE(6,640)
640   FORMAT(' NO RECORDS FOUND ON DERIVATE FILE #1.')
      CSTATUS = 'NODATA'
      TOTOUT = 0
    ELSE
      TOTOUT = MRFOPN(IUSM1, 'READ')
      WRITE(6,635)TOTOUT,derisfc
635   FORMAT(' THERE ARE',I6,' RECORDS ON ',A98)
    ENDIF
    !
    !_____NOW READ THE LATS AND LONGS OF ALL OBSERVATIONS IN THE DERIVATE FILE
    !
    IF (TOTOUT .NE. 0) THEN
      allocate(LAT(TOTOUT))
      allocate(LON(TOTOUT))
      allocate(ELEV(TOTOUT))
      BURPREC(1) = LNMX
      NSUP   = 0
      NXAUX  = 0
      IER = MRFOPC('MSGLVL','WARNING')
      HANDLE = 0
      NSTNS = 0
10    HANDLE = MRFLOC(IUSM1,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
      IF (HANDLE .GE. 0) THEN
        IER = MRFGET(HANDLE,BURPREC(1))
        IER = MRBHDR(BURPREC(1),TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,  &
                     DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX, &
                     NXAUX)
        IF (STNID(1:2) .NE. '>>') THEN
          NSTNS = NSTNS + 1
          LAT(NSTNS) = 0.01*real(LATI - 9000)
          LON(NSTNS) = 0.01*real(LONG)
        ENDIF
        GO TO 10
      ENDIF
      TOTOUT = NSTNS
    ENDIF
    IF (TOTOUT .NE. 0) THEN
      !
      !_______LOOK FOR TOPOGRAPHY FIELD AND VERIFY THAT GRID IS ACCEPTABLE
      !
      IREC = FSTINF(IUCLIM,NI,NJ,NK,-1,' ',-1,-1,-1,' ','ME')
      IF (IREC .LT. 0) THEN
        IER = FSTFRM (IUCLIM)
        call rti_abort('sfcoa_topographyFilter: WARNING, NO FIELDS FOUND OF CORRECT TYPE AND/OR VALID in ' // trim(climato))
      ENDIF
      IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIC,NJC,NKC,NBITS,DATYP, &
                   LEVEL,IP2,IP3,CTYPCL,CNOMC,CETIKCL,CGTPCL,G1CL, &
                   G2CL,G3CL,G4CL,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      !
      !_______ALLOCATE MEMORY AND READ FIELD
      !
      ITOTC = NIC*NJC
      allocate(MEFLD(ITOTC))
      IER = FSTOPC('MSGLVL','INFORM',0)
      IER = FSTLIR(MEFLD,IUCLIM,NIC,NJC,NKC,-1,' ',-1,-1,-1,CTYPCL,'ME')
      !
      !_______INTERPOLATE THE TOPOGRAPHY TO THE STATIONS (IF ANY)
      !
      !_______DEFINE INPUT GRID
      !
      GDGEM = EZQKDEF(NIC,NJC,CGTPCL,G1CL,G2CL,G3CL,G4CL,IUCLIM)
      !
      !_______FOR GRIDS THAT DO NOT COVER A GLOBAL DOMAIN (GEMLAM)
      !       SCREEN OUT OBSERVATIONS THAT FALL OUTSIDE THE GRID
      !
      IER = EZSETVAL('EXTRAP_VALUE',-99999.)
      IER = EZSETOPT ('EXTRAP_DEGREE','VALUE')
      IER = GDLLSVAL(GDGEM,ELEV,MEFLD,LAT,LON,NSTNS)
      IF (CGTPCL .EQ. 'Z') QREG = .TRUE.
      deallocate(MEFLD)
      deallocate(LAT)
      deallocate(LON)
      CALL QCTS(TOTOUT,IUSM1,IUSMOUT,BURPREC,LNMX,IUREJ,ELEV,DELTAZ,QDRIBU)
      deallocate(ELEV)
    ENDIF

    !
    !___CLOSE ALL STANDARD FILES
    !
    IER = FSTFRM (IUCLIM)
    !
630 FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',A48)

  end subroutine sfcoa_topographyFilter

  SUBROUTINE QCTS(NUM,IUSMIN,IUSMOUT,BURPREC,LNMX,IUREJ,ELEV,DELTAZ,QDRIBU)
!
!AUTHOR: B. BRASNETT  MAY 1997
!
!:Purpose: CHECKS ELEVATION OF STATIONS REPORTING TEMPERATURE
!          AND REJECTS THOSE STATIONS MORE THAN 400M FROM THE
!          MEAN TOPOGRAPHY (ARRAY ELEV)
!
    implicit none

    ! Arguments:
    INTEGER, intent(in) :: NUM ! NUMBER OF STATIONS ON BURP FILE
    INTEGER, intent(in) :: IUSMIN ! UNIT NUMBER OF INPUT BURP FILE
    INTEGER, intent(in) :: IUSMOUT ! UNIT NUMBER OF OUTPUT BURP FILE
    INTEGER, intent(in) :: LNMX ! LENGTH OF BURPREC
    INTEGER, intent(in) :: IUREJ ! UNIT NUMBER OF REJECT FILE
    INTEGER, intent(in) :: BURPREC(LNMX) ! WORK ARRAY
    REAL   , intent(in) :: DELTAZ ! ALLOWED DIFFERENCE BETWEEN STATION ELEVATION AND TOPOGRAPHY
    REAL   , intent(in) :: ELEV(NUM) ! TOPOGRAPHY FIELD INTERPOLATED TO EACH STATION
    LOGICAL, intent(in) :: QDRIBU ! INCLUDE TEMPERATURES FROM ARCTIC OCEAN DRIFTERS WHEN .TRUE.

    INTEGER, parameter :: DESCTS = 12004
    INTEGER, parameter :: DESCMK = 212004

    ! Locals:
    REAL    DBELEV,DIFF,XMSDATA
    INTEGER NSTN,NSUP,IER,HANDLE,TEMPS,GFLGS,IDTYP,LATI,LONG,DX,DY
    INTEGER ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,XAUX,NXAUX,II,CURBLK
    INTEGER CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0,COUNT
    INTEGER DATYP,LNAT,LTYP,LSTYP,INDTS,I,UNREP
    INTEGER MBLKNO,IMKS
    INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
    INTEGER MARKER(MXELM*MXVAL*MXBLKS)
    REAL    BDATA(MXELM*MXVAL*MXBLKS)
    CHARACTER(len=9) :: STNID
    LOGICAL QWRITE

    ! Externals:
    integer, external :: EZQKDEF,GDLLSVAL,EZSETVAL,EZSETOPT
    integer, external :: MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFDEL,MRBLOC,MRBPRM,MRFCLS
    integer, external :: MRBXTR,MRBCVT,MRBDCL,MRBTYP,MRFPUT,MRBREP,MRBUPD,MRFOPN,MRFGOR

    !
    !_____OPEN THE OUTPUT DERIVATE FILE
    !
    IER = MRFOPN(IUSMOUT,'CREATE')
    !
    !_____OPEN THE REJECT FILE
    !
    IER = MRFOPN(IUREJ, 'CREATE')
    !
    COUNT = 0
    UNREP = 0
    NSTN = 0
    NSUP   = 0
    NXAUX  = 0
    IER = MRFOPC('MSGLVL','WARNING')
    HANDLE = 0
    XMSDATA = 0.
    IER     = MRFGOR('MISSING',XMSDATA)
10  HANDLE = MRFLOC(IUSMIN,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
    IF (HANDLE .GE. 0) THEN
      IER = MRFGET(HANDLE,BURPREC)
      IER = MRBHDR(BURPREC,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                      &
           DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                  &
           NXAUX)
      IF (STNID(1:2) .NE. '>>') THEN
        INDTS = -1
        DO II=1,NBLK
          CURBLK = II - 1
          CODDBLK = MRBLOC(BURPREC,-1,-1,-1,CURBLK)
          IER = MRBPRM(BURPREC,CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,                    &
               BTYP,NBIT,BIT0,DATYP)
          IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
          DO I = 1,MXELM
            LISTELE(I) = -1
          end DO
          !
          !_________EXTRACT OBSERVATIONAL DATA
          !
          IER = MRBXTR(BURPREC,CODDBLK,LSELM,TBVALD(1,1,1))
          IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
          IER = MRBDCL(LSELM,LISTELE,NELEM)
          DO I=1,NELEM
            IF (LISTELE(I) .EQ. DESCTS) THEN
              INDTS = I
              IMKS = INT(BDATA(INDTS))
            ENDIF
            IF (LISTELE(I) .EQ. DESCMK) MBLKNO = CODDBLK
          end DO
        end DO
        !
        NSTN = NSTN + 1
        !
        !_________SCREEN OUT MARITIME STATIONS AND STATIONS NOT REPORTING
        !         TEMPERATURE EXCEPT DRIFTERS ON ICE PACK OF ARCTIC OCEAN
        !
        ! Note from Andre Plante dec 2014
        ! int(xmsdata) produces a floating invalid on intel compiler which is ok
        ! since the missing value is 1.0e+30. One cannot take the int of this number.
        ! The intent of the programer here was to check if IMKS is not equals to XMSDATA
        ! To do this we float IMKS and test if the absolute difference with XMSDATA is
        ! grather the smallest value of the type of XMSDATA (function  epsilon(XMSDATA))
        ! Origibal code:
        ! IF ( INDTS .NE. -1 .AND. IMKS .NE. INT(XMSDATA) .AND.                       &
        !
        ! Encode mieux
        ! IMKS .NE. INT(XMSDATA) est toujours vrai car un entier de peut pas egale 1 e+30
        ! Donc
        ! IF ( INDTS .NE. -1 .AND. .true. .AND.                       &
        ! Plus simplement
        ! IF ( INDTS .NE. -1 .AND.                       &

        !           IF ( INDTS .NE. -1 .AND. ( abs(real(IMKS) - XMSDATA) > epsilon(XMSDATA) ) .AND.                       &
        IF ( INDTS .NE. -1 .AND.                      &
             IDTYP .NE. 13 .AND. IDTYP .NE. 147 .AND. &
             ELEV(NSTN) .GT. -99900.) THEN
          QWRITE = .FALSE.
          IF (IDTYP .EQ. 18) THEN
            IF (QDRIBU .AND. LATI .GT. 15000) QWRITE = .TRUE.
          ELSE
            QWRITE = .TRUE.
          ENDIF
          !          IF (.NOT. (INDTS .EQ. -1 .OR. IMKS .EQ. INT(XMSDATA) .OR.
          !     1       IDTYP .EQ. 13 .OR. IDTYP .EQ. 18 .OR. IDTYP .EQ. 147)) THEN
          !
          !     1       IDTYP .EQ. 13 .OR. IDTYP .EQ. 147 .OR.
          !     2      (IDTYP .EQ. 18 .AND. LATI .LT. 15000))) THEN
          IF (QWRITE) THEN
            COUNT = COUNT + 1
            DBELEV = real(ELEVATN - 400)
            DIFF = DBELEV - ELEV(NSTN)
            IF (ABS(DIFF) .GT. DELTAZ) THEN
              GFLGS = IBSET(GFLGS,7)
              GFLGS = IBSET(GFLGS,12)
              IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                    &
                   LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,RUNN,                &
                   SUP,NSUP,XAUX,NXAUX)
              IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
              MARKER(INDTS) = IBSET(MARKER(INDTS),8)
              IER = MRBREP(BURPREC,MBLKNO,MARKER)
              IER = MRFPUT(IUREJ,0,BURPREC)
              UNREP = UNREP + 1
            ELSE
              IER = MRFPUT(IUSMOUT,0,BURPREC)
            ENDIF
          ENDIF
        ENDIF
      ELSE
        IER = MRFPUT(IUSMOUT,0,BURPREC)
      ENDIF
      GO TO 10
    ENDIF
    WRITE(6,600)COUNT
600 FORMAT(I10,' STATIONS REPORTING TEMPERATURE WERE FOUND, OF WHICH')
    WRITE(6,660)UNREP
660 FORMAT(I4,' STATIONS WERE BLACKLISTED DUE TO UNREPRESENTATIVE ',                  &
         'STATION ELEVATION.')
    !
    !_____CLOSE REJECT FILE
    !
    IER = MRFCLS(IUREJ)
    IER = MRFCLS(IUSMOUT)
    IER = MRFCLS(IUSMIN)

  end SUBROUTINE QCTS

  !--------------------------------------------------------------------------
  ! sfcoa_snowage
  !--------------------------------------------------------------------------
  subroutine sfcoa_snowage(inputSnowAge, outputSnowAge, previousSnowAnalysis, currentSnowAnalysis, cetiket)
    !
    !AUTHOR   - B. BRASNETT -  FEB. 98
    !
    !REVISED:   B. BRASNETT -  JULY 1998 YEAR 2000 COMPATIBILITY
    !
    !:Purpose: - TO KEEP TRACK OF THE AGE OF THE SURFACE LAYER OF SNOW
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: inputSnowAge ! PREVIOUS AGE OF SURFACE LAYER OF SNOW
    character(len=*), intent(in) :: outputSnowAge ! UPDATED AGE OF SURFACE LAYER OF SNOW
    character(len=*), intent(in) :: previousSnowAnalysis ! PREVIOUS SNOW DEPTH ANALYSIS
    character(len=*), intent(in) :: currentSnowAnalysis ! CURRENT SNOW DEPTH ANALYSIS
    character(len=*), intent(in) :: cetiket ! Etiket used to write the field in the file 'deepSoilTemperature'

    ! Constants
    real(4), parameter :: MININC = 1.0
    integer, parameter :: NPACK = -16

    ! Locals:
    INTEGER IREC,NI,NJ,NK,IDATE,DEET,NPAS,NBITS,DATYP,IP1,IP2,IP3,IG1
    INTEGER IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3,DIM,I
    INTEGER IER,NHRS,PDATE,NIA,NJA,NKA,ADATE
    INTEGER IUIN,IUOUT,IUSNO6,IUSNO0
    INTEGER RDATANL,RDATAGE,RTIMANL,RTIMAGE
    CHARACTER(len=1)  :: CTYP,CGTP
    CHARACTER(len=4)  :: CNAME
    CHARACTER(len=12) :: CETIK
    REAL    DIFF
    REAL(8) :: XNHRS
    REAL(4), allocatable :: IN(:), OUT(:), SD0(:), SD6(:)

    IUIN = 0
    IER = FNOM(IUIN,inputSnowAge,'RND',0)
    IUOUT = 0
    IER = FNOM(IUOUT,outputSnowAge,'RND',0)
    IUSNO6 = 0
    IER = FNOM(IUSNO6,previousSnowAnalysis,'RND',0)
    IUSNO0 = 0
    IER = FNOM(IUSNO0,currentSnowAnalysis,'RND',0)
    !
    !
    !_____OPEN STANDARD FILES
    !
    IER = FSTOUV(IUIN,'RND')
    call msg('sfcoa_snowage', 'A TOTAL OF' // str(ier) // ' RECORDS HAVE BEEN FOUND ON FILE ' // trim(inputSnowAge))
    IER = FSTOUV(IUOUT,'RND')
    call msg('sfcoa_snowage', 'A TOTAL OF' // str(ier) // ' RECORDS HAVE BEEN FOUND ON FILE ' // trim(outputSnowAge))
    IER = FSTOUV(IUSNO6,'RND')
    call msg('sfcoa_snowage', 'A TOTAL OF' // str(ier) // ' RECORDS HAVE BEEN FOUND ON FILE ' // trim(previousSnowAnalysis))
    IER = FSTOUV(IUSNO0,'RND')
    call msg('sfcoa_snowage', 'A TOTAL OF' // str(ier) // ' RECORDS HAVE BEEN FOUND ON FILE ' // trim(currentSnowAnalysis))
    !
    !_____READ AGE FIELD
    !
    WRITE(6,600) MININC
600 FORMAT(' UPDATE AGE OF SURFACE SNOW.  AGE OF SURFACE SNOW IS',                    &
         ' SET TO ZERO IF SNOW DEPTH HAS INCREASED BY MORE THAN',                   &
         F6.2,' CM.')
    IREC = FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,'A','XA')
    IF (IREC .LT. 0) THEN
      IER = FSTFRM (IUIN)
      IER = FSTFRM (IUOUT)
      IER = FSTFRM (IUSNO6)
      IER = FSTFRM (IUSNO0)
      call rti_abort('sfcoa_snowage: SNOW AGE FIELD NOT FOUND IN ' // trim(inputSnowAge))
    ELSE
      IER = FSTPRM(IREC,ADATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1,IP2,                 &
           IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,IG3,IG4,SWA,LNG,                 &
           DLTF,UBC,EXT1,EXT2,EXT3)
      DIM = NI*NJ
      allocate(IN(DIM))
      allocate(OUT(DIM))
      IER = FSTLIR(IN,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,CTYP,CNAME)
      !
      !_______READ CURRENT SNOW ANALYSIS
      !
      IREC = FSTINF(IUSNO0,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','SD')
      IF (IREC .LT. 0) THEN
        call msg('sfcoa_snowage', 'SNOW ANAL NOT FOUND ON FILE ' // trim(currentSnowAnalysis) // ' FIELD XA WRITTEN UNCHANGED.')

        DO I=1,DIM
          OUT(I) = IN(I)
        end DO
        IER = FSTECR(OUT,IN,NPACK,IUOUT,IDATE,DEET,NPAS,                              &
             NI,NJ,NK,IP1,IP2,IP3,CTYP,CNAME,CETIKET,CGTP,IG1,                &
             IG2,IG3,IG4,DATYP,.TRUE.)
      ELSE
        IER = FSTPRM(IREC,IDATE,DEET,NPAS,NIA,NJA,NKA,NBITS,DATYP,IP1,                &
             IP2,IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,IG3,IG4,                   &
             SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IF (.NOT. (NIA .EQ. NI .AND. NJA .EQ. NJ)) THEN
          deallocate(IN)
          deallocate(OUT)
          IER = FSTFRM (IUIN)
          IER = FSTFRM (IUOUT)
          IER = FSTFRM (IUSNO6)
          IER = FSTFRM (IUSNO0)
          call rti_abort('sfcoa_snowage: DIMENSIONS OF SNOW ANAL IN FILE ' // trim(currentSnowAnalysis) // ' do not match input')
        ENDIF
        !
        !_________VERIFY THAT SNOW ANALYSIS IS MORE RECENT THAT SNOW AGE FIELD
        !
        CALL DIFDATR(IDATE,ADATE,XNHRS)
        NHRS = INT(XNHRS)
        IF (NHRS .LE. 0) THEN
          CALL NEWDATE(IDATE,RDATANL,RTIMANL,-3)
          CALL NEWDATE(ADATE,RDATAGE,RTIMAGE,-3)
          RDATANL = RDATANL*100 + RTIMANL/1000000
          RDATAGE = RDATAGE*100 + RTIMAGE/1000000
          WRITE(6,650)RDATANL,RDATAGE
650       FORMAT(' FIELD APPEARS TO HAVE BEEN ADDED ONCE ALREADY.',                   &
               /,' SNOW ANAL DATE=',I10,', SNOW AGE DATE=',I10)
          DO I=1,DIM
            OUT(I) = IN(I)
          end DO
          IER = FSTECR(OUT,IN,NPACK,IUOUT,ADATE,DEET,NPAS,NI,                         &
               NJ,NK,IP1,IP2,IP3,'A','XA',CETIKET,CGTP,IG1,                   &
               IG2,IG3,IG4,DATYP,.TRUE.)
        ELSE
          DIM = NIA*NJA
          allocate(SD0(DIM))
          IER = FSTLIR(SD0,IUSNO0,NIA,NJA,NKA,-1,' ',IP1,IP2,-1,CTYP,                 &
               CNAME)
          !
          !_________READ PREVIOUS SNOW ANALYSIS
          !
          IREC = FSTINF(IUSNO6,NIA,NJA,NKA,-1,' ',-1,-1,-1,'A','SD')
          IF (IREC .LT. 0) THEN
            call msg('sfcoa_snowage', 'SNOW ANAL NOT FOUND ON FILE ' // trim(previousSnowAnalysis) // ' FIELD XA WRITTEN UNCHANGED.')
            DO I=1,DIM
              OUT(I) = IN(I)
            end DO
            IER = FSTECR(OUT,IN,NPACK,IUOUT,ADATE,DEET,NPAS,NI,                       &
                 NJ,NK,IP1,IP2,IP3,'A','XA',CETIKET,CGTP,IG1,                 &
                 IG2,IG3,IG4,DATYP,.TRUE.)
          ELSE
            IER = FSTPRM(IREC,PDATE,DEET,NPAS,NIA,NJA,NKA,NBITS,DATYP,                &
                 IP1,IP2,IP3,CTYP,CNAME,CETIK,CGTP,IG1,IG2,                   &
                 IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
            IF (.NOT. (NIA .EQ. NI .AND. NJA .EQ. NJ)) THEN
              deallocate(IN)
              deallocate(OUT)
              deallocate(SD0)
              IER = FSTFRM (IUIN)
              IER = FSTFRM (IUOUT)
              IER = FSTFRM (IUSNO6)
              IER = FSTFRM (IUSNO0)
              call rti_abort('sfcoa_snowage: DIMENSIONS OF SNOW ANAL IN FILE ' // trim(previousSnowAnalysis) // ' do not match input')
            ENDIF
            DIM = NIA*NJA
            allocate(SD6(DIM))
            IER = FSTLIR(SD6,IUSNO6,NI,NJ,NK,-1,' ',IP1,IP2,-1,CTYP,                  &
                 CNAME)
            CALL DIFDATR(IDATE,PDATE,XNHRS)
            NHRS = INT(XNHRS)
            WRITE(6,660) NHRS
660         FORMAT(' THE DATE OF THE CURRENT SNOW ANALYSIS DIFFERS ',                 &
                 'FROM THE DATE OF THE PREVIOUS ONE BY',I4,                         &
                 ' HOURS.')
            !
            DO I=1,DIM
              IF (SD0(I) .LE. 0.) THEN
                OUT(I) = 0.0
              ELSE
                DIFF = SD0(I) - SD6(I)
                IF (DIFF .GT. MININC) THEN
                  OUT(I) = 0.0
                ELSE
                  OUT(I) = MIN(IN(I) + real(NHRS),2000.)
                ENDIF
              ENDIF
            end DO
            IER = FSTECR(OUT,IN,NPACK,IUOUT,IDATE,DEET,NPAS,                          &
                 NI,NJ,NK,IP1,IP2,IP3,'A','XA',CETIKET,CGTP,                  &
                 IG1,IG2,IG3,IG4,DATYP,.TRUE.)
          ENDIF
        ENDIF
      ENDIF
    ENDIF
    !
    !___CLOSE ALL STANDARD FILES
    !

    deallocate(IN)
    deallocate(OUT)
    deallocate(SD0)
    deallocate(SD6)
    IER = FSTFRM (IUIN)
    IER = FSTFRM (IUOUT)
    IER = FSTFRM (IUSNO6)
    IER = FSTFRM (IUSNO0)
630 FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',A80)

  end subroutine sfcoa_snowage

  !--------------------------------------------------------------------------
  ! sfcoa_snow1gs
  !--------------------------------------------------------------------------
  subroutine sfcoa_snow1gs(snowDepthAnal, tsAnal, derisfc, obsSfcOut, rejects, snowDepthTrial, snowDensity, &
                           climato, topography, precipitation, noObsAnalysis, noObsAnalysisUpdated,         &
                           cetikno, nhr, snowDepthLimit)
    !
    !AUTHOR   - B. BRASNETT -  JAN. 91
    !
    !REVISED - DECEMBER 93 - REGIONAL SNOW ANALYSIS
    !          OCTOBER  95 - ADD SOME SIMPLE QUALITY CONTROL OF OBSERVATIONS
    !          DECEMBER 97 - COMPLETE REMAKE OF THE TRIAL FIELD COMPUTATION
    !                        ADDITION OF NO-OBSERVATIONS ANALYSIS FOR Q.C.
    !          JULY 1998   - YEAR 2000 COMPATIBILITY
    !          NOV 1998    - REMOVAL OF MASKING OF SNOWFALL OVER WATER
    !          SEPT 2001   - ADD A BLACKLIST OF STATIONS TO BE REJECTED
    !                        BLACKLIST WILL BE CONTROLLED BY A&P
    !          FEB 2004    - BLACKLISTING DONE BEFORE DERIVATE BY PROGRAM WRITTEN
    !                        BY J. GARCIA
    !          NOV 2005    - ADD CAPABILITY TO SPECIFY THE ETTIQUETTE FOR THE
    !                        NO OBS SNOW DEPTH FIELD
    !          MAY 2010    - EXECUTION LINE CONTROL OF UPPER LIMIT OF SNOW
    !                        DEPTH
    !          MAY 2012    - CHANGE SD AND DN 'NO OBS' TO SDNO AND DNNO
    !                        (REQUESTED BY ERVIG LAPALME)
    !          NOV 2022    - READ A BLACKLIST OF QUALITY CONTROLLED STATIONS
    !                        (BERNARD BILODEAU)
    !
    !:Purpose: DOES QUALITY CONTROL ON SNOW OBSERVATIONS FROM INPUT DERIVATE
    !          REPLACES SOME GRID POINT VALUES OF A SNOW ANALYSIS
    !          WITH SMALLER VALUES TO SIMULATE SNOW MELTING, AND LARGER
    !          VALUES TO SIMULATE SNOW ACCUMLATION

    implicit none

    ! Arguments:
    character(len=*), intent(in) :: snowDepthAnal ! PREVIOUS SNOW ANALYSIS TO WHICH MELT ALGORITHM WILL BE APPLIED
    character(len=*), intent(in) :: tsAnal ! SURFACE TEMPERATURE FIELDS NEEDED BY ALGORITHM
    character(len=*), intent(in) :: derisfc ! INPUT DERIVATE FOR THE CURRENT TIME
    character(len=*), intent(in) :: obsSfcOut ! OUTPUT DERIVATE (ONLY OBSERVATIONS WHICH PASS THE QC)
    character(len=*), intent(in) :: rejects ! OUTPUT DERIVATE (ONLY OBSERVATIONS WHICH FAIL THE QC)
    character(len=*), intent(in) :: snowDepthTrial !TRIAL FIELD FOR CURRENT ANALYSIS (BASED ON PREVIOUS ANALYSIS, PRECIPITATION AND TEMPERATURE)
    character(len=*), intent(in) :: snowDensity ! MEAN DENSITY OF THE SNOW
    character(len=*), intent(in) :: climato ! TOPOGRAPHY AND VEGETATION ON A GLOBAL GAUSSIAN GRID
    character(len=*), intent(in) :: topography ! TOPOGRAPHY (ME) AT THE RESOLUTION OF THE TS ANALYSES NEEDED TO ADJUST TS FOR ELEVATION DIFFERENCES
    character(len=*), intent(in) :: precipitation ! 6HR PRECIPITATION ANALYSIS NEEDED BY ALGORITHM
    character(len=*), intent(in) :: noObsAnalysis ! ANALYSIS AND DENSITY WITH NO OBSERVATIONS
    character(len=*), intent(in) :: noObsAnalysisUpdated ! UPDATED ANALYSIS AND DENSITY WITH NO OBSERVATIONS
    character(len=*), intent(in) :: cetikno ! ETIKET FOR THE SNOW DEPTH FIELD COMPUTED WITH NO OBSERVATIONS
    integer,          intent(in) :: nhr ! NUMBER OF HOURS BETWEEN SUCCESSIVE UPDATES OF SNOW ANAL
    integer,          intent(in) :: snowDepthLimit ! UPPER LIMIT OF SNOW DEPTH

    ! Constants
    integer, parameter :: LNMX = 5000
    integer, parameter :: INTERVAL = 6
    integer, parameter :: NPACK = -32
    integer, parameter :: DATYPR = 1
    real(4), parameter :: LAPSE = 0.006 ! UNITS OF LAPSE RATE: K/M

    ! Externals:
    integer, external :: MRFPUT,MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFOPN,MRFCLS,NUMBLKS
    integer, external :: EZQKDEF,EZSETOPT,GDLLSVAL

    ! Locals:
    INTEGER BURPREC(LNMX),BUFOUT(LNMX)
    INTEGER IUOAS,IUFIXD,IUCD,IUTSFC,IUSM1,IUSMOUT,IUREJ,IUPCPN
    INTEGER IUMELO,IUCLIM,IUNOIN,IUNOUT,IER,NI,NJ,NK
    INTEGER ITIME,IVALID,NPAS,NIX,NJX,NKX
    INTEGER STAMP2
    INTEGER STAMP3,STAMP4,IG1,IG2,IG3,IG4,IP2,IP3,NIT,NJT,NKT
    INTEGER NBITS,I,TOTOUT
    INTEGER KSYM,TG1,TG2,TG3,TG4,L,ITOTA,SDOASTMP
    INTEGER IREC2,IREC3,IREC4,LEVEL,SVALID
    INTEGER STIME,DATYP,EXT1,EXT2,EXT3,SWA,UBC,LNG,DLTF,IREC
    INTEGER TEMPS,GFLGS,RUNN,NBLK,SUP,XAUX,NXAUX,NSUP,NSTNS,HANDLE
    INTEGER IDTYP,LATI,LONG,DX,DY,ELEVATN,DRCV,OARS,YMD,ITOTCD
    INTEGER MONTH,DATE,TIME,NUMBLAK,NUMQC
    INTEGER RDATTRL,RTIMTRL,RDATFLD,RTIMFLD,GDTAR
    REAL(8) :: XNHR
    CHARACTER(len=9)  :: STNID
    CHARACTER(len=12) :: CETIKTS,CETIKSD
    CHARACTER(len=8)  :: CSTATUS
    CHARACTER(len=4)  :: CNOMTS,CNOMX
    CHARACTER(len=1)  :: CTYPV,CGTP,CGRTYP
    REAL(4), allocatable :: LAST(:),WORK(:),TS1(:),TS2(:),TS3(:),TS4(:),PCPN(:),VEG(:)
    REAL(4), allocatable :: ELEV(:),CD(:),SOG(:)
    REAL(4), allocatable :: ST1(:),ST2(:),ST3(:),ST4(:),MEFLD(:),NEWP(:)
    REAL(4), allocatable :: OLDNO(:),NEWNO(:),NOST(:),SLAT(:),SLON(:),CDNO(:),NNOP(:)
    CHARACTER(len=9), allocatable :: BLAK(:), QCLIST(:)

    KSYM = 1
    !
    IUOAS = 0
    IER = FNOM(IUOAS,snowDepthAnal,'RND',0)
    IUFIXD = 0
    IER = FNOM(IUFIXD,snowDepthTrial,'RND',0)
    IUCD = 0
    IER = FNOM(IUCD,snowDensity,'RND',0)
    IUTSFC = 0
    IER = FNOM(IUTSFC,tsAnal,'RND',0)
    IUPCPN = 0
    IER = FNOM(IUPCPN,precipitation,'RND',0)
    IUSM1 = 0
    IER = FNOM(IUSM1,derisfc,'RND',0)
    IUSMOUT = 0
    IER = FNOM(IUSMOUT,obsSfcOut,'RND',0)
    IUREJ = 0
    IER = FNOM(IUREJ,rejects,'RND',0)
    IUCLIM = 0
    IER = FNOM(IUCLIM,climato,'RND+OLD+R/O',0)
    IUNOIN = 0
    IER = FNOM(IUNOIN,noObsAnalysis,'RND',0)
    IUNOUT = 0
    IER = FNOM(IUNOUT,noObsAnalysisUpdated,'RND',0)
    IUMELO = 0
    IER = FNOM(IUMELO,topography,'RND',0)

    WRITE(*,*) "datestamp: ", tim_getDatestamp()

    !
    call tim_dateStampToYYYYMMDDHH(tim_getDatestamp(), date, time)
    MONTH = (DATE - (DATE/10000)*10000)/100
    CSTATUS='OK'
    !
    !_____OUVERTURE DES FICHIERS
    !
    IER = FSTOUV(IUOAS,'RND')
    WRITE(6,630) IER,snowDepthAnal
    IER = FSTOUV(IUFIXD,'RND')
    WRITE(6,630) IER,snowDepthTrial
    IER = FSTOUV(IUCD,'RND')
    WRITE(6,630) IER,snowDensity
    IER = FSTOUV(IUTSFC,'RND')
    WRITE(6,630) IER,tsAnal
    IER = FSTOUV(IUPCPN,'RND')
    WRITE(6,630) IER,precipitation
    IER = FSTOUV(IUCLIM,'RND')
    WRITE(6,630) IER,climato
    IER = FSTOUV(IUNOIN,'RND')
    WRITE(6,630) IER,noObsAnalysis
    IER = FSTOUV(IUNOUT,'RND')
    WRITE(6,630) IER,noObsAnalysisUpdated
    IER = FSTOUV(IUMELO,'RND')
    WRITE(6,630) IER,topography

    !
    !_____OPEN THE INPUT DERIVATE
    !
    IER = NUMBLKS(IUSM1)
    IF (IER .EQ. 0 ) THEN
      WRITE(6,640)
640   FORMAT(' NO RECORDS FOUND ON DERIVATE FILE #1.')
      CSTATUS = 'NODATA'
      TOTOUT = 0
    ELSE
      !
      !_______OPEN THE DERIVATE IF IT HAS NON-ZERO LENGTH
      !       THEN ALLOCATE SPACE TO STORE A LIST OF IDENTIFIERS OF
      !       BLACKLISTED STATIONS DETERMINED FROM FLAGS ON THE DERIVATE
      !
      TOTOUT = MRFOPN(IUSM1, 'READ')
      WRITE(6,635)TOTOUT,derisfc
635   FORMAT(' THERE ARE',I5,', RECORDS ON ',A98)
      allocate(BLAK(3*TOTOUT))
      CALL RDBLAK(TOTOUT,BLAK,IUSM1,LNMX,BURPREC,NUMBLAK)
    ENDIF

    !       ALLOCATE SPACE TO STORE A LIST OF IDENTIFIERS OF
    !       QUALITY-CONTROLLED STATIONS DETERMINED FROM FLAGS ON THE DERIVATE
    !
    allocate(QCLIST(3*TOTOUT))
    CALL RDQC(QCLIST,TOTOUT,IUSM1,LNMX,BURPREC,NUMQC)
    !
    !_____NOW READ THE LATS AND LONGS OF ALL OBSERVATIONS IN THE DERIVATE FILE
    !
    IF (TOTOUT .NE. 0) THEN
      allocate(SLAT(TOTOUT))
      allocate(SLON(TOTOUT))
      allocate(SOG(TOTOUT))
      BURPREC(1) = LNMX
      NSUP   = 0
      IER = MRFOPC('MSGLVL','WARNING')
      HANDLE = 0
      NSTNS = 0
30    HANDLE = MRFLOC(IUSM1,HANDLE,'*********',-1,-1,-1,-1,-1,-1,                     &
           NSUP)
      IF (HANDLE .GE. 0) THEN
        IER = MRFGET(HANDLE,BURPREC(1))
        IER = MRBHDR(BURPREC(1),TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                 &
             DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                &
             NXAUX)
        IF (STNID(1:2) .NE. '>>') THEN
          NSTNS = NSTNS + 1
          SLAT(NSTNS) = 0.01*real(LATI - 9000)
          SLON(NSTNS) = 0.01*real(LONG)
        ENDIF
        GO TO 30
      ENDIF
      TOTOUT = NSTNS
    ENDIF
    !
    !_____LOOK FOR TRIAL FIELD (PREVIOUS ANALYSIS) WHICH WILL BE MODIFIED
    !     GRID MUST BE GAUSSIAN.  START WITH COMPUTATION OF DATE-TIME STAMP
    !
    XNHR = -1*NHR
    CALL INCDATR(SDOASTMP,tim_getDatestamp(),XNHR)
    !
    IREC = FSTINF(IUOAS,NI,NJ,NK,SDOASTMP,' ',-1,-1,-1,'A','SD')
    IF (IREC.LT.0) THEN
      !
      !_______RECORD NOT PRESENT. TERMINATING
      !
      IREC = FSTINF(IUOAS,NI,NJ,NK,-1,' ',-1,-1,-1,'A','SD')
      IF (IREC .LT. 0) THEN
        WRITE(6,605) snowDepthAnal
605     FORMAT('NO SD RECORD OF TYPE A FOUND ON ',A70)
      ELSE
        IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,                  &
             LEVEL,IP2,IP3,CTYPV,CNOMX,CETIKSD,CGRTYP,IG1,IG2,                &
             IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        CALL NEWDATE(STIME,RDATFLD,RTIMFLD,-3)
        CALL NEWDATE(SDOASTMP,RDATTRL,RTIMTRL,-3)
        RDATTRL = RDATTRL*100 + RTIMTRL/1000000
        RDATFLD = RDATFLD*100 + RTIMFLD/1000000
        WRITE (6,610) snowDepthAnal,RDATTRL,RDATFLD
      ENDIF
      CSTATUS = 'ABORT'
      GO TO 100
    ENDIF
    IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP,   &
                 LEVEL,IP2,IP3,CTYPV,CNOMX,CETIKSD,CGRTYP,IG1,IG2, &
                 IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    !
    !_____ALLOCATE MEMORY AND READ PREVIOUS ANALYSIS
    !
    ITOTA = NIX*NJX
    allocate(LAST(ITOTA))
    allocate(CD(ITOTA))
    allocate(OLDNO(ITOTA))
    allocate(CDNO(ITOTA))
    IER = MRFOPC('MSGLVL','INFORMATIF')
    IER = FSTLIR(LAST,IUOAS,NIX,NJX,NKX,SDOASTMP,' ',-1,-1,-1,'A','SD')
    IF (TOTOUT .GT. 0) THEN
      GDTAR = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUOAS)
      IER = EZSETOPT('INTERP_DEGREE','LINEAR')
      IER = GDLLSVAL(GDTAR,SOG,LAST,SLAT,SLON,TOTOUT)
    ENDIF
    !
    !_____LOOK FOR MEAN DENSITY OF THE SNOW
    !
    IREC = FSTINF(IUCD,NI,NJ,NK,SDOASTMP,' ',-1,-1,-1,'A','DN')
    IF (IREC.LT.0) THEN
      !
      !_____EMPTY FILE. GENERATE A NEW FIELD
      !
      CALL NEWDATE(SDOASTMP,DATE,TIME,-3)
      TIME = TIME/1000000
      WRITE (6,620) DATE,TIME,IUCD
620   FORMAT(' NO FIELD OF SNOW DENSITY WITH DATE',I9,I2.2,' FOUND ON UNIT',I3,'. GENERATING NEW FIELD')
      DO I=1, ITOTA
        CD(I) = -1.0
      end DO
    ELSE
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIT,NJT,NKT,NBITS,DATYP,  &
                   LEVEL,IP2,IP3,CTYPV,CNOMTS,CETIKTS,CGTP,TG1,TG2, &
                   TG3,TG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      ITOTCD = NIT*NJT
      IF (ITOTA .NE. ITOTCD) THEN
        WRITE(6,625) NIT,NJT,NIX,NJX
625     FORMAT(' PROBLEM WITH SNOW DENSITY FIELD. DIMENSIONS ARE', &
             I5,1X,I4,' AND EXPECTED DIMENSIONS ARE',I5,1X,I4)
        CSTATUS = 'ABORT'
        GO TO 100
      ELSE
        IER = FSTLIR(CD,IUCD,NIX,NJX,NKX,SDOASTMP,' ',-1,-1,-1,'A','DN')
      ENDIF
    ENDIF
    !
    !_____LOOK FOR ANALYSIS WITH NO OBSERVATIONS
    !
    IREC = FSTINF(IUNOIN,NI,NJ,NK,SDOASTMP,' ',-1,-1,-1,'A','SDNO')
    IF (IREC.LT.0) THEN
      !
      !_______EMPTY FILE OR RECORD NOT FOUND
      !
      WRITE(6,644) noObsAnalysis
644   FORMAT(///' ABORTING. NO RECORD WITH NAME SDNO ON FILE ',A80)
      CSTATUS = 'ABORT'
      GO TO 100
    ELSE
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIT,NJT,NKT,NBITS,DATYP,  &
                   LEVEL,IP2,IP3,CTYPV,CNOMTS,CETIKTS,CGTP,TG1,TG2, &
                   TG3,TG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      ITOTCD = NIT*NJT
      IF (ITOTA .NE. ITOTCD) THEN
        WRITE(6,665) NIT,NJT,NIX,NJX
665     FORMAT(' PROBLEM WITH ANALYSIS (NO OBS). DIMENSIONS ARE',   &
             I5,1X,I4,' AND EXPECTED DIMENSIONS ARE',I5,1X,I4)
        CSTATUS = 'ABORT'
        GO TO 100
      ELSE
        IER = FSTLIR(OLDNO,IUNOIN,NIX,NJX,NKX,SDOASTMP,CETIKNO,-1,-1,-1,'A','SDNO')
      ENDIF
    ENDIF
    !
    !_____LOOK FOR NO OBS VERSION OF THE MEAN DENSITY OF THE SNOW
    !
    IREC = FSTINF(IUNOIN,NI,NJ,NK,SDOASTMP,' ',-1,-1,-1,'A','DNNO')
    IF (IREC.LT.0) THEN
      !
      !_____EMPTY FILE. COPY FROM DENSITY FOR ANALYSIS WITH OBSERVATIONS
      !
      WRITE(6,645) noObsAnalysis
645   FORMAT(///' ABORTING. NO RECORD WITH NAME DNNO ON FILE ',A80)
      CSTATUS = 'ABORT'
      GO TO 100
    ELSE
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIT,NJT,NKT,NBITS,DATYP,                    &
           LEVEL,IP2,IP3,CTYPV,CNOMTS,CETIKTS,CGTP,TG1,TG2,                   &
           TG3,TG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      ITOTCD = NIT*NJT
      IF (ITOTA .NE. ITOTCD) THEN
        WRITE(6,625) NIT,NJT,NIX,NJX
        CSTATUS = 'ABORT'
        GO TO 100
      ELSE
        IER = FSTLIR(CDNO,IUNOIN,NIX,NJX,NKX,SDOASTMP,' ',-1,-1,                  &
             -1,'A','DNNO')
      ENDIF
    ENDIF
    !
    !_____LOOK FOR SURFACE TEMPERATURE FIELDS TO EMPLOY IN ALGORITHM
    !
    CALL INCDATR(STAMP2,tim_getDatestamp(),DBLE(-6))
    CALL INCDATR(STAMP3,tim_getDatestamp(),DBLE(-12))
    CALL INCDATR(STAMP4,tim_getDatestamp(),DBLE(-18))
    IREC2 = FSTINF(IUTSFC,NI,NJ,NK,STAMP2,' ',-1,-1,-1,'A','TS')
    IREC3 = FSTINF(IUTSFC,NI,NJ,NK,STAMP3,' ',-1,-1,-1,'A','TS')
    IREC4 = FSTINF(IUTSFC,NI,NJ,NK,STAMP4,' ',-1,-1,-1,'A','TS')
    IREC  = FSTINF(IUTSFC,NI,NJ,NK,tim_getDatestamp(),' ',-1,-1,-1,'A','TS')
    IF (IREC  .LT. 0 .AND. IREC2 .LT. 0 .AND. IREC3 .LT. 0 .AND.                      &
         IREC4 .LT. 0) THEN
      IREC2 = FSTINF(IUTSFC,NI,NJ,NK,STAMP2,' ',-1,-1,-1,' ','TT')
      IREC3 = FSTINF(IUTSFC,NI,NJ,NK,STAMP3,' ',-1,-1,-1,' ','TT')
      IREC4 = FSTINF(IUTSFC,NI,NJ,NK,STAMP4,' ',-1,-1,-1,' ','TT')
      IREC  = FSTINF(IUTSFC,NI,NJ,NK,tim_getDatestamp(),' ',-1,-1,-1,' ','TT')
    ENDIF
    IF (IREC  .LT. 0 .OR. IREC2 .LT. 0 .OR. IREC3 .LT. 0 .OR.                         &
         IREC4 .LT. 0) THEN
      !
      !_______TEMPERATURE FIELDS NOT ALL AVAILABLE
      !       COPY ANALYSIS TO TRIAL FIELD WITHOUT MODIFICATION
      !       COPY OLD DENSITY TO NEW DENSITY WITHOUT MODIFICATION
      !       COPY OLD NO-OBS ANAL TO NEW NO-OBS ANAL WITHOUT MODIFICATION
      !
      CALL NEWDATE(STAMP2,RDATFLD,RTIMFLD,-3)
      STAMP2 = RDATFLD*100 + RTIMFLD/1000000
      CALL NEWDATE(STAMP3,RDATFLD,RTIMFLD,-3)
      STAMP3 = RDATFLD*100 + RTIMFLD/1000000
      CALL NEWDATE(STAMP4,RDATFLD,RTIMFLD,-3)
      STAMP4 = RDATFLD*100 + RTIMFLD/1000000
      CALL NEWDATE(tim_getDatestamp(),RDATFLD,RTIMFLD,-3)
      RDATFLD = RDATFLD*100 + RTIMFLD/1000000
      WRITE (6,690) RDATFLD,STAMP2,STAMP3,STAMP4
      allocate(WORK(ITOTA))
      allocate(NEWNO(ITOTA))
      allocate(NEWP(ITOTA))
      allocate(NNOP(ITOTA))
      DO I=1,ITOTA
        WORK(I) = LAST(I)
        NEWP(I) = CD(I)
        NEWNO(I) = OLDNO(I)
        NNOP(I) = CDNO(I)
      end DO
      !
      !_______OPEN OUTPUT DERIVATE FILE TO WRITE OBSERVATIONS WITHOUT QC
      !
      IER = MRFOPC('MSGLVL','ERROR')
      IER = MRFOPN(IUSMOUT,'CREATE')
      HANDLE = 0
80    HANDLE = MRFLOC(IUSM1,HANDLE,'*********',-1,-1,-1,-1,-1,-1,                     &
           NSUP)
      IF (HANDLE .GE. 0) THEN
        IER = MRFGET(HANDLE,BURPREC)
        IER = MRFPUT(IUSMOUT,0,BURPREC)
        GO TO 80
      ENDIF
      IER = MRFCLS(IUSMOUT)
    ELSE
      allocate(MEFLD(ITOTA))
      allocate(PCPN(ITOTA))
      allocate(VEG(ITOTA))
      allocate(TS1(ITOTA))
      allocate(TS2(ITOTA))
      allocate(TS3(ITOTA))
      allocate(TS4(ITOTA))
      CALL RDINTRP(NIX,NJX,ITOTA,TS1,TS2,TS3,TS4,MEFLD,VEG,PCPN,     &
                   IUCLIM,IUMELO,IUPCPN,IUTSFC,CGRTYP,tim_getDatestamp(), &
                   CSTATUS)
      IF (CSTATUS .EQ. 'ABORT') GO TO 100
      !
      !_______INTERPOLATE THE ANALYSED TEMPERATURES AND TOPOGRAPHY TO THE
      !       STATIONS (IF ANY)
      !
      IF (TOTOUT .GT. 0) THEN
        allocate(ST1(TOTOUT))
        allocate(ST2(TOTOUT))
        allocate(ST3(TOTOUT))
        allocate(ST4(TOTOUT))
        allocate(ELEV(TOTOUT))
        GDTAR = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUOAS)
        IER = EZSETOPT('INTERP_DEGREE','LINEAR')
        IER = GDLLSVAL(GDTAR,ST1,TS1,SLAT,SLON,TOTOUT)
        IER = GDLLSVAL(GDTAR,ST2,TS2,SLAT,SLON,TOTOUT)
        IER = GDLLSVAL(GDTAR,ST3,TS3,SLAT,SLON,TOTOUT)
        IER = GDLLSVAL(GDTAR,ST4,TS4,SLAT,SLON,TOTOUT)
        IER = GDLLSVAL(GDTAR,ELEV,MEFLD,SLAT,SLON,TOTOUT)
        deallocate(TS3)
        deallocate(TS4)
        deallocate(MEFLD)
      ENDIF
      !
      !_______CALL THE SUBROUTINE MELT TO SIMULATE SLIGHT MELTING OF THE SNOW.
      !
      allocate(WORK(ITOTA))
      allocate(NEWP(ITOTA))
      CALL MELT(LAST,WORK,NIX,NJX,TS1,TS2,PCPN,NHR,CD,NEWP,VEG,SNOWDEPTHLIMIT)
      allocate(NEWNO(ITOTA))
      allocate(NNOP(ITOTA))
      CALL MELT(OLDNO,NEWNO,NIX,NJX,TS1,TS2,PCPN,NHR,CDNO,NNOP,VEG,SNOWDEPTHLIMIT)
      deallocate(TS1)
      deallocate(TS2)
      deallocate(PCPN)
      IF (TOTOUT .GT. 0) THEN
        allocate(NOST(TOTOUT))
        GDTAR = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUOAS)
        IER = EZSETOPT('INTERP_DEGREE','LINEAR')
        IER = GDLLSVAL(GDTAR,NOST,NEWNO,SLAT,SLON,TOTOUT)
      ENDIF
      IER = MRFOPC('MSGLVL','ERROR')
      CALL QCSNO(ST1,ST2,ST3,ST4,SOG,TOTOUT,IUSM1,IUSMOUT,BURPREC,    &
                 LNMX,BUFOUT,IUREJ,ELEV,NOST,BLAK,TOTOUT,QCLIST,NUMQC)
      IF (TOTOUT .GT. 0) THEN
        deallocate(ST1)
        deallocate(ST2)
        deallocate(ST3)
        deallocate(ST4)
        deallocate(SOG)
      ENDIF
    ENDIF
    !
    !_____ROUND VALUES LESS THAN .1 TO ZERO AND ELIMINATE NEGATIVE VALUES
    !
    DO L=1, ITOTA
      IF (ABS(WORK(L)) .LT. 0.1) WORK(L) = 0.0
      IF (ABS(NEWNO(L)) .LT. 0.1) NEWNO(L) = 0.0
    end DO
    NPAS = 0
    ier = fstopc('MSGLVL','INFORM',0)
    IER =  FSTECR(WORK,LAST,NPACK,IUFIXD,STIME,SVALID,              &
                  NPAS,NIX,NJX,NKX,0,0,0,'A',CNOMX,                &
                  CETIKSD,CGRTYP,IG1,IG2,IG3,IG4,DATYPR,.true.)
    IER =  FSTECR(NEWP,CD,NPACK,IUCD,tim_getDatestamp(),SVALID,NPAS,NIX,NJX,     &
                  NKX,0,0,0,'A','DN',CETIKSD,CGRTYP,IG1,IG2,IG3,IG4,DATYPR,.true.)
    IER =  FSTECR(NEWNO,OLDNO,NPACK,IUNOUT,tim_getDatestamp(),SVALID,            &
                  NPAS,NIX,NJX,NKX,0,0,0,'A','SDNO',CETIKNO,CGRTYP,IG1,IG2,IG3,IG4,DATYPR,.true.)
    IER =  FSTECR(NNOP,CDNO,NPACK,IUNOUT,tim_getDatestamp(),SVALID,NPAS,NIX,NJX, &
                  NKX,0,0,0,'A','DNNO',CETIKNO,CGRTYP,IG1,IG2,IG3,IG4,DATYPR,.true.)
100 CONTINUE
    !
    !___CLOSE ALL STANDARD FILES
    !
    IER = FSTFRM (IUOAS)
    IER = FSTFRM (IUFIXD)
    IER = FSTFRM (IUCD)
    IER = FSTFRM (IUTSFC)
    IER = FSTFRM (IUCLIM)
    IER = FSTFRM (IUPCPN)
    IER = FSTFRM (IUNOIN)
    IER = FSTFRM (IUNOUT)
    !
    IF (CSTATUS .NE. 'OK' .AND. CSTATUS .NE. 'NODATA') CALL ABORT
    STOP
610 FORMAT('DATE-TIME MISMATCH ON FILE ',A80,/,                                       &
         'SEARCHING FOR TIME STAMP ',I10,', FOUND TIME STAMP ',I10,                       &
         '.  PROGRAM ABORTING')
615 FORMAT(' NO VEGETATION FIELD VG FOUND ON CLIMATE FILE (UNIT',                     &
         ' NUMBER',I3,'.  PROGRAM ABORTING.')
613 FORMAT(' WARNING - GRID TYPE UNKNOWN.')
630 FORMAT(' A TOTAL OF',I4,' RECORDS HAVE BEEN FOUND ON FILE ',A48)
670 FORMAT(' RECORD ',A4,' NOT FOUND ON FILE NUMBER',I4)
680 FORMAT(' DIMENSION OF RECORD ',A4,' INCONSISTENT WITH DIMENSION',                 &
         ' OF SD FIELD.')
690 FORMAT(' NOT ALL TS ANALYSES AVAILABLE. SEARCHED FOR FOLLOWING',                  &
         ' DATE-TIME STAMPS:', 4(' ',I10,','),/,                                    &
         ' NEITHER MELT ALGORITHM NOR QUALITY CONTROL APPLIED.')


  end subroutine sfcoa_snow1gs

  !--------------------------------------------------------------------------
  ! rdblak (private)
  !--------------------------------------------------------------------------
  subroutine rdblak(ICOUNT,BLAK,IUSMIN,LNMX,BURPREC,NUMBLAK)
    !
    !:Purpose: CREATE A BLACKLIST FROM READING THE BLACKLIST FLAGS ON THE
    !          DERIVATE FILE.
    !
    ! AUTHOR: B. BRASNETT, SEPT. 2001
    !REVISED: B. BRASNETT, FEB.  2004 ADD CODE TO READ BLACKLISTED STATIONS
    !                                 FROM DERIVATE FILE

    implicit none

    ! Argumnets:
    INTEGER, intent(in) :: IUSMIN ! UNIT NUMBER OF BLACKLIST FILE
    INTEGER, intent(in) :: ICOUNT ! NUMBER OF STATIONS ON EITHER THE DERIVATE FILE
    CHARACTER(len=9), intent(out) :: BLAK(ICOUNT) ! ARRAY CONTAINING STATION IDS
    INTEGER, intent(in) :: LNMX ! DIMENSION OF BURPREC
    INTEGER, intent(out) :: BURPREC(LNMX) ! WORK ARRAY
    INTEGER, intent(out) :: NUMBLAK ! NUMBER OF STATIONS FOUND TO BE BLACKLISTED

    ! Constants:
    INTEGER, parameter :: MXELM = 32
    INTEGER, parameter :: MXVAL = 43
    INTEGER, parameter :: MXBLKS = 8
    INTEGER, parameter :: DESCMK = 213013

    ! Externals:
    integer, external :: MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFDEL,MRBLOC,MRBPRM,MRFCLS
    integer, external :: MRBXTR,MRBCVT,MRBDCL,MRBTYP,MRFPUT,MRBREP,MRBUPD,MRFOPN,MRFGOR

    ! Locals:
    REAL    XMSDATA
    INTEGER NSUP,IER,HANDLE,TEMPS,GFLGS,IDTYP,LATI,LONG,DX,DY
    INTEGER ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,XAUX,NXAUX,II,LL,CURBLK
    INTEGER CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0
    INTEGER DATYP,LNAT,LTYP,LSTYP,I
    INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
    REAL    BDATA(MXELM)
    CHARACTER(len=9) :: STNID

!
    BURPREC(1) = LNMX
    NSUP   = 0
    NXAUX  = 0
    LL = 0
    IER = MRFOPC('MSGLVL','ERROR')
    HANDLE = 0
    XMSDATA = 0.
    IER     = MRFGOR('MISSING',XMSDATA)
10  HANDLE = MRFLOC(IUSMIN,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
    IF (HANDLE .GE. 0) THEN
      IER = MRFGET(HANDLE,BURPREC)
      IER = MRBHDR(BURPREC,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                      &
                   DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                  &
                   NXAUX)
      IF (.NOT. (STNID(1:2) .EQ. '>>')) THEN
        DO II=1,NBLK
          CURBLK = II - 1
          CODDBLK = MRBLOC(BURPREC,-1,-1,-1,CURBLK)
          IER = MRBPRM(BURPREC,CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                       BTYP,NBIT,BIT0,DATYP)
          IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
          DO I = 1,MXELM
            LISTELE(I) = -1
          end DO
!
!_________EXTRACT FLAG FOR SNOW
!
          IER = MRBXTR(BURPREC,CODDBLK,LSELM,TBVALD(1,1,1))
          IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
          IER = MRBDCL(LSELM,LISTELE,NELEM)
          DO I=1,NELEM
            IF (LISTELE(I) .EQ. DESCMK) THEN
              IF (BTEST(TBVALD(I,1,1),8)) THEN
                LL = LL + 1
                BLAK(LL) = STNID
              ENDIF
            ENDIF
          end DO
        end DO
      ENDIF
      GO TO 10
    ENDIF

    NUMBLAK = LL

  end subroutine rdblak

  !--------------------------------------------------------------------------
  ! melt (private)
  !--------------------------------------------------------------------------
  subroutine MELT(OLD,NEW,NI,NJ,TSFC1,TSFC2,PCPN,INTERVAL,CD,NEWP,VEG,snowDepthLimit)
    !
    !AUTHOR  - B. BRASNETT  FEBRUARY 1997
    !
    !:Purpose: EMPIRICAL ALGORITHM TO MELT SNOW ACCORDING TO THE
    !          SURFACE TEMPERATURE AND INCREASE SNOW DEPTH ACCORDING
    !          TO THE PRECIPITATION THAT HAS FALLEN SINCE THE LAST
    !          ANALYSIS TIME
    !

    implicit none

    ! Arguments:
    integer, intent(in) :: NI, NJ ! DIMENSIONS OF THE SNOW DEPTH FIELDS
    real(4), intent(in) :: OLD(NI*NJ) ! ORIGINAL SNOW DEPTH FIELD
    real(4), intent(out) :: NEW(NI*NJ) ! MODIFIED SNOW DEPTH FIELD
    real(4), intent(in) :: TSFC1(NI*NJ) ! SURFACE TEMPERATURE FIELDS (NORMALLY THE TEMPERATURE FROM THE START OF THE 6HR INTERVAL)
    real(4), intent(in) :: TSFC2(NI*NJ) ! SURFACE TEMPERATURE FIELDS (NORMALLY THE TEMPERATURE FROM THE END OF THE 6HR INTERVAL)
    real(4), intent(in) :: PCPN(NI*NJ) ! PRECIPITATION ANALYSIS
    integer, intent(in) :: interval ! TIME DIFFERENCE IN HOURS BETWEEN CURRENT TIME AND TIME OF MOST RECENT ANALYSIS
    real(4), intent(in) :: CD(NI*NJ) ! INITIAL MEAN DENSITY OF SNOW PACK IN KG/M3
    real(4), intent(out) :: NEWP(NI*NJ) ! FINAL MEAN DENSITY OF SNOW PACK IN KG/M3
    real(4), intent(in) :: VEG(NI*NJ) ! VEGETATION TYPE (CODE FROM 0-22)
    integer, intent(in) :: snowDepthLimit !  LIMIT ON SNOW DEPTH (FROM EXECUTION LINE)

    ! Constants:
    !     UNITS: RHOMIN, RHOMAX, RHOMETA, RHOBOR: KG/M3
    real(4), parameter :: RHOMIN = 100.
    real(4), parameter :: RHOMETA = 300.
    real(4), parameter :: RHOMAX = 700.
    real(4), parameter :: RHOBOR = 210.
    !     UNITS: DGAIN KG/(M3-HR-K). GAMMA MM/(HR-K). TAU 1/H
    real(4), parameter :: DGAIN = 0.5
    real(4), parameter :: GAMMA = 0.15
    real(4), parameter :: TAU = 0.01

    ! Locals:
    INTEGER K,TIME,IVEG
    REAL    TS1,TS2
    REAL    H2O,DENSITY,NEWDENS,TS,FRESH
    real(4) :: SIXTH, INCREMENT
    integer :: ITOT

    SIXTH = 1./real(INTERVAL)
    INCREMENT = real(INTERVAL)/24.
    ITOT = NI*NJ

    !
    DO K=1,ITOT
      IF (.NOT. (OLD(K) .LE. 0. .AND. TSFC1(K) .GT. 0. .AND.                          &
           TSFC2(K) .GT. 0.)) THEN
        !
        !_______CONVERT SNOW VOLUME TO WATER EQUIVALENT (MM)
        !
        DENSITY = CD(K)
        DENSITY = MAX(RHOMIN,MIN(RHOMAX,DENSITY))
        H2O = OLD(K)*DENSITY*0.01
        !
        !_______FOR EACH TIMESTEP, APPLY MELTING ALGORITHM FIRST, THEN
        !       DENSIFICATION DUE TO MELTING, THEN ADD SNOWFALL ACCUMULATION
        !       ADJUST DENSITY FOR NEW SNOW AFTER THE FINAL TIMESTEP
        !
        TS1 = MAX(0.0,TSFC1(K))
        TS2 = MAX(0.0,TSFC2(K))
        NEW(K) = H2O
        NEW(K) = MAX(0.0,NEW(K) - 0.5*GAMMA*TS1)
        IF (NEW(K) .GT. 0.)                                                           &
             DENSITY = MIN(RHOMAX,DENSITY + 0.5*DGAIN*TS1)
        !
        !_______PRECIPITATION HAS UNITS OF METRES
        !       CONVERT METRES TO MILLIMETERS (I.E. KG/M2) BEFORE USING THE PCPN
        !
        IF (TSFC1(K) .LE. 0.0) THEN
          NEW(K) = NEW(K) + 0.5*SIXTH*1000.*MAX(0.0,PCPN(K))
        ENDIF
        DO TIME=1, INTERVAL-1
          TS = ((TSFC2(K)-TSFC1(K))*real(TIME)*SIXTH + TSFC1(K))
          IF (TS .GT. 0.0) NEW(K) = MAX(0.0, NEW(K) - GAMMA*TS)
          !
          !_________DENSIFICATION DUE TO MELT-FREEZE METAMORPHISM
          !
          IF (TS .GT. 0.0 .AND. NEW(K) .GT. 0.)                                       &
               DENSITY = MIN(RHOMAX,DENSITY+DGAIN*TS)
          IF (TS .LE. 0.0) THEN
            NEW(K) = NEW(K) + SIXTH*1000.*MAX(0.0,PCPN(K))
          ENDIF
        end DO
        NEW(K) = MAX(0.0,NEW(K) - 0.5*GAMMA*TS2)
        IF (NEW(K) .GT. 0.)                                                           &
             DENSITY = MIN(RHOMAX,DENSITY + 0.5*DGAIN*TS2)
        IF (TSFC2(K) .LE. 0.0) THEN
          NEW(K) = NEW(K) + 0.5*SIXTH*1000.*MAX(0.0,PCPN(K))
        ENDIF
        !
        !_______UPDATE THE DENSITY TO ACCOUNT FOR AGING OF THE SNOWPACK. APPLY
        !       ONLY FOR DENSITIES BELOW RHOMETA (THE MAXIMUM
        !       DENSITY POSSIBLE WITHOUT MELT-FREEZE METAMORPHISM)
        !
        IF (OLD(K) .GT. 0.) THEN
          IVEG = INT(VEG(K))
          IF (IVEG .EQ. 4 .OR. IVEG .EQ. 6) THEN
            IF ( DENSITY .LT. RHOBOR) THEN
              DENSITY = (DENSITY - RHOBOR)*                                           &
                   EXP(-1.*TAU*real(INTERVAL)) + RHOBOR
            ENDIF
          ELSE
            IF ( DENSITY .LT. RHOMETA) THEN
              DENSITY = (DENSITY - RHOMETA)*                                          &
                   EXP(-1.*TAU*real(INTERVAL)) + RHOMETA
            ENDIF
          ENDIF
        ENDIF
        !
        !_______WEIGHTED AVERAGE OF DENSITIES TO ACCOUNT FOR NEW SNOW
        !       IF THERE HAS BEEN BOTH SNOWFALL AND MELTING OVER THE PERIOD
        !       THE FRESH SNOW IS ASSUMED TO MELT BEFORE THE PREVIOUS SNOWPACK
        !
        FRESH = MAX(0.0,NEW(K) - H2O)
        IF (NEW(K) .GT. 0.) THEN
          NEWDENS = (RHOMIN*FRESH + DENSITY*(NEW(K) - FRESH))                         &
               /NEW(K)
        ELSE
          NEWDENS = DENSITY
        ENDIF
        NEWDENS = MAX(RHOMIN,MIN(RHOMAX,NEWDENS))
        !
        !_______CONVERT FROM WATER EQUIVALENT TO DEPTH
        !
        NEW(K) = 100.0*NEW(K)/NEWDENS
        NEWP(K) = NEWDENS
        !          IF (K .EQ. 450507 .OR. K .EQ. 583000 .OR. K .EQ. 546368)
        !     1       WRITE(6,790)K,OLD(K),K,NEW(K),TSFC1(K),TSFC2(K),PCPN(K),
        !     2                   DENSITY,NEWP(K)
790     FORMAT(' OLD(',I6,')=',F9.5,', NEW(',I6,')=',F9.5,', TS1=',                   &
             F9.5,', TS2=',F9.5,', PCPN=',F9.5,                                     &
             ', DENSITY=',F9.5,', NEWDEN=',F9.5)
      ELSE
        NEW(K) = 0.0
        NEWP(K) = RHOMIN
      ENDIF
      NEW(K) = MIN(NEW(K), real(SNOWDEPTHLIMIT))
    end DO

  END subroutine MELT

  !--------------------------------------------------------------------------
  ! reglalo (private)
  !--------------------------------------------------------------------------
  subroutine reglalo(X,Y,NX,NY,IG3,LAT,LONG)
    !
    !AUTHOR: B. BRASNETT  JULY 1992
    !
    !:Purpose: GIVEN THE VECTOR OF X COORDINATES AND THE
    !          VECTOR OF Y COORDINATES OF A POLAR-STEREOGRAPHIC
    !          GRID, IT CALCULATES THE LATITUDES AND LONGITUDES
    !          OF EVERY POINT ON THE GRID
    !

    implicit none

    ! Arguments:
    integer, intent(in) :: NX ! LENGTH OF VECTOR X
    integer, intent(in) :: NY ! LENGTH OF VECTOR Y
    integer, intent(in) :: IG3 ! THE STANDARD FILES IG3 KEY, WHICH, BY CONVENTION,
                               ! CONTAINS THE ANGLE BETWEEN THE GREENWICH MERIDIAN
                               ! AND THE X-AXIS
    real(4), intent(inout) :: X(NX) ! X COORDINATES OF P.S. GRID
    real(4), intent(inout) :: Y(NY) ! Y COORDINATES OF P.S. GRID
    real(4), intent(out) :: LAT(NX,NY) ! ARRAY OF LATITUDES
    real(4), intent(out) :: LONG(NX,NY) ! ARRAY OF LONGITUDES

    ! Externals:
    external :: LLFXY

    ! Locals:
    integer :: DGRW, i, j

    DGRW = IG3*0.01
    DO I=1,NX
      X(I) = X(I)*1000.0
    end DO
    DO J=1,NY
      Y(J) = Y(J)*1000.0
    end DO
!
!_____CALL ROUTINE TO CONVERT FROM X-Y TO LAT-LONG
!
    DO J=1,NY
      DO I=1,NX
        CALL LLFXY(LAT(I,J),LONG(I,J),X(I),Y(J),1.,DGRW,1)
      end DO
    end DO
!
!_____NORMALIZE THE LONGITUDES SO THAT THEY ARE BETWEEN 0 AND 360
!
    DO J=1,NY
      DO I=1,NX
        LONG(I,J) = MOD(LONG(I,J)+360.0,360.0)
      end DO
    end DO

  end subroutine reglalo

  !--------------------------------------------------------------------------
  ! qcsno (private)
  !--------------------------------------------------------------------------
  subroutine qcsno(ST1,ST2,ST3,ST4,SOG,NUM,IUSMIN,IUSMOUT,BURPREC,  &
                   LNMX,BUFOUT,IUREJ,ELEV,NOST,BLAK,NBLAK,QCLIST,NQC)
    !
    !AUTHOR: B. BRASNETT  OCT. 1995
    !
    !REVISION: D. CHARPENTIER OCT. 2022
    !          REJECT CANADIAN AUTOMATIC STATIONS (CODTYP=144)
    !          WHEN TRIAL FIELD (INSTEAD OF SDNO) IS LESS THAN 1 CM
    !          B. BILODEAU NOV. 2022
    !          REJECT STATIONS FROM QUALITY CONTROLLED LIST
    !
    !:Purpose: CHECKS CONSISTENCY OF SNOW REPORTS WHEN THERE WAS
    !          NO SNOW PRESENT PREVIOUSLY.  REPORTS WHICH ARE FOUND
    !          TO BE INCONSISTENT WITH OTHER INFORMATION ARE REMOVED
    !          FROM THE FILE.  ALSO REMOVES OBSERVATIONS WHICH ARE NOT
    !          WITHIN SOME THRESHOLD OF THE MEAN TOPOGRAPHY
    !

    ! Arguments:
    integer, intent(in) :: NUM ! NUMBER OF STATIONS ON BURP FILE
    real(4), intent(in) :: ST1(NUM) ! ANALYZED SURFACE TEMPERATURES 6 hours ago INTERPOLATED TO THE STATIONS
    real(4), intent(in) :: ST2(NUM) ! ANALYZED SURFACE TEMPERATURES 12 hours ago INTERPOLATED TO THE STATIONS
    real(4), intent(in) :: ST3(NUM) ! ANALYZED SURFACE TEMPERATURES 18 hours ago INTERPOLATED TO THE STATIONS
    real(4), intent(in) :: ST4(NUM) ! ANALYZED SURFACE TEMPERATURES 24 hours ago INTERPOLATED TO THE STATIONS
    real(4), intent(in) :: SOG(NUM) ! SNOW ON THE GROUND FROM THE MOST RECENT SNOW ANALYSIS (12H OLD) INTERPOLATED TO STATIONS
    integer, intent(in) :: IUSMIN ! UNIT NUMBER OF INPUT BURP FILE
    integer, intent(in) :: IUSMOUT ! UNIT NUMBER OF OUTPUT BURP FILE
    integer, intent(in) :: LNMX ! LENGTH OF BURPREC
    integer, intent(in) :: BURPREC(LNMX) ! WORK ARRAY
    integer, intent(out) :: BUFOUT(LNMX) ! WORK ARRAY
    integer, intent(in) :: IUREJ ! UNIT NUMBER OF REJECT FILE
    real(4), intent(in) :: ELEV(NUM) ! TOPOGRAPHY FIELD INTERPOLATED TO EACH STATION
    real(4), intent(in) :: NOST(NUM) ! ANALYSIS WITH NO STATION DATA USED (VALID AT THE TIME OF THE CURRENT OBSERVATIONS)
    integer, intent(in) :: NBLAK ! LENGTH OF BLAK
    character(len=9), intent(in) :: BLAK(NBLAK)  ! blacklisted stations
    integer, intent(in) :: NQC ! LENGTH OF QCLIST
    character(len=9), intent(in) :: QCLIST(NQC)  ! stations rejected by QC

    ! Constants:
    integer, parameter :: MXELM = 32
    integer, parameter :: MXVAL = 43
    integer, parameter :: MXBLKS = 8
    integer, parameter :: DESCSNO = 13013
    integer, parameter :: DESCP12 = 13022
    integer, parameter :: DESCP24 = 13023
    integer, parameter :: DESCMK = 213013
    integer, parameter :: BTYPDVU = 128
    integer, parameter :: BTYPMVU = 6272
    real(4), parameter :: TSLIM = 3.0
    real(4), parameter :: DELTAZ = 400.0
    real(4), parameter :: LWRLIM = -40.0

    ! Externals:
    integer, external :: MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFDEL,MRBLOC,MRBPRM,MRFCLS
    integer, external :: MRBXTR,MRBCVT,MRBDCL,MRBTYP,MRFPUT,MRBREP,MRBUPD,MRFOPN
    integer, external :: MRFGOR,MRBINI,MRBADD

    ! Locals:
    REAL    SNOW,DBELEV,DIFF,XMSDATA,SNODIF
    INTEGER NSTN,NSUP,IER,HANDLE,TEMPS,GFLGS,IDTYP,LATI,LONG,DX,DY
    INTEGER ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,XAUX,NXAUX,II,CURBLK
    INTEGER CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0,COUNT
    INTEGER DATYP,LNAT,LTYP,LSTYP,INDSNO,I,IOB,UNREP,NREJ
    INTEGER INDP12,INDP24,P24,MBLKNO,IMKS
    INTEGER NSMALL,DBLKNO,NUMMODEL,NUMLAST,NUMBLAK,NUMQUALCTRL,BKNOUT
    INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
    INTEGER MARKER(MXELM)
    REAL    BDATA(MXELM)
    LOGICAL QNOPCPN,QBLACK,QQC
    CHARACTER(len=9) :: STNID

    !
    !_____OPEN THE OUTPUT DERIVATE FILE
    !
    IER = MRFOPN(IUSMOUT,'CREATE')
    !
    !_____OPEN THE REJECT FILE
    !
    IER = MRFOPN(IUREJ, 'CREATE')
    !
    BUFOUT(1) = LNMX
    COUNT = 0
    UNREP = 0
    NREJ = 0
    NSMALL = 0
    NUMMODEL = 0
    NUMLAST = 0
    NUMBLAK = 0
    NUMQUALCTRL = 0
    NSTN = 0
    NSUP   = 0
    NXAUX  = 0
    IER = MRFOPC('MSGLVL','WARNING')
    HANDLE = 0
    XMSDATA = 0.
    IER     = MRFGOR('MISSING',XMSDATA)
10  HANDLE = MRFLOC(IUSMIN,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
    QBLACK = .FALSE.
    QQC    = .FALSE.
    IF (HANDLE .GE. 0) THEN
      IER = MRFGET(HANDLE,BURPREC)
      IER = MRBHDR(BURPREC,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                      &
           DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                  &
           NXAUX)
      DO II=1, NBLAK
        IF (STNID .EQ. BLAK(II)) QBLACK = .TRUE.
      end DO
      DO II=1, NQC
        IF (STNID .EQ. QCLIST(II)) QQC = .TRUE.
      end DO
      IF (.NOT. (STNID(1:2) .EQ. '>>')) THEN
        INDP12 = -1
        INDP24 = -1
        INDSNO = -1
        DO II=1,NBLK
          CURBLK = II - 1
          CODDBLK = MRBLOC(BURPREC,-1,-1,-1,CURBLK)
          IER = MRBPRM(BURPREC,CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,                    &
               BTYP,NBIT,BIT0,DATYP)
          IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
          DO I = 1,MXELM
            LISTELE(I) = -1
          end DO
          !
          !_________EXTRACT OBSERVATIONAL DATA
          !
          IER = MRBXTR(BURPREC,CODDBLK,LSELM,TBVALD(1,1,1))
          IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
          IER = MRBDCL(LSELM,LISTELE,NELEM)
          DO I=1,NELEM
            IF (LISTELE(I) .EQ. DESCSNO) THEN
              INDSNO = I
              IOB = INT(BDATA(INDSNO)*100.)
              IMKS = INT(BDATA(INDSNO))
              DBLKNO = CODDBLK
            ENDIF
            IF (LISTELE(I) .EQ. DESCP24) THEN
              INDP24 = I
              P24 = INT(BDATA(INDP24))
            ENDIF
            IF (LISTELE(I) .EQ. DESCMK) MBLKNO = CODDBLK
          end DO
        end DO
        !
        NSTN = NSTN + 1
        !
        !_________CHECK TO SEE IF A SNOW REPORT HAS BEEN FOUND
        !
        ! Note from Andre Plante dec 2014
        ! int(xmsdata) produces a floating invalid on intel compiler which is ok
        ! since the missing value is 1.0e+30. One cannot take the int of this number.
        ! The intent of the programer here was to check if IMKS equals XMSDATA
        ! To do this we float IMKS and test if the absolute difference with XMSDATA is
        ! less or equal the smallest value of the type of XMSDATA (function  epsilon(XMSDATA))
        ! Original code:
        ! IF (.NOT. (INDSNO .EQ. -1 .OR. IMKS .EQ. INT(XMSDATA))) THEN
        !
        ! Mieux encore, IMKS .EQ. INT(XMSDATA) est toujours false car un entier ne peut jamais etre egale a 1.E+30
        ! Donc la condition devient
        ! IF (.NOT. (INDSNO .EQ. -1) ) THEN
        ! Ou plus simplement
        ! IF (INDSNO .NE. -1) THEN

        !IF (.NOT. (INDSNO .EQ. -1 .OR. ( abs(real(IMKS)-XMSDATA) <= epsilon(XMSDATA) ) ) ) THEN
        IF (INDSNO .NE. -1) THEN
          COUNT = COUNT + 1
          SNOW = MAX(SOG(NSTN),0.0)
          !           IF (QBLACK .OR. (NOST(NSTN) .LT. 1.                                         &
          !                     .AND. (IDTYP .EQ. 146 .OR. IDTYP .EQ. 144))) THEN
          IF (QBLACK                                       .OR.                       &
               (QQC.AND.IDTYP.EQ.144)                        .OR.                       &
               (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146))   .OR.                       &
               (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)))        THEN

            !
            !_____________WRITE THE RECORD TO THE REJECTS FILE
            !
            !             HEADER MARKERS
            IF (QQC.AND.IDTYP.NE.144) THEN
              !                CLEAR HEADER FLAG FOR QUALITY-CONTROLLED STATIONS OUTSIDE OF CANADA,
              !                WHICH ARE NOT REJECTED
              GFLGS = IBCLR(GFLGS,4)
            ENDIF
            IF (QBLACK) THEN
              GFLGS = IBSET(GFLGS,7)
            ELSE IF (QQC.AND.IDTYP.EQ.144) THEN
              GFLGS = IBSET(GFLGS,4)
            ELSE IF (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146)) THEN
              GFLGS = IBSET(GFLGS,6)
            ELSE IF (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)) THEN
              GFLGS = IBSET(GFLGS,6)
            ENDIF
            GFLGS = IBSET(GFLGS,12)
            IER = MRBINI(IUREJ,BUFOUT,TEMPS,GFLGS,STNID,IDTYP,                        &
                 LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                       &
                 RUNN,SUP,NSUP,XAUX,NXAUX)
            IER = MRBPRM(BURPREC,DBLKNO,NELEM,NVALX,NTX,BFAM,BDESC,                   &
                 BTYP,NBIT,BIT0,DATYP)
            IER = MRBXTR(BURPREC,DBLKNO,LSELM,TBVALD(1,1,1))
            IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,                          &
                 BDESC,BTYPDVU,NBIT,BIT0,DATYP,LSELM,TBVALD)
            IER = MRBPRM(BURPREC,MBLKNO,NELEM,NVALX,NTX,BFAM,BDESC,                   &
                 BTYP,NBIT,BIT0,DATYP)
            IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)

            !             RECORD MARKERS
            IF (QBLACK) THEN
              MARKER(INDSNO) = IBSET(MARKER(INDSNO),8)
            ELSE IF (QQC.AND.IDTYP.EQ.144) THEN
              MARKER(INDSNO) = IBSET(MARKER(INDSNO),21)
            ELSE IF (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146)) THEN
              MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
            ELSE IF (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)) THEN
              MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
            ENDIF

            NBIT = 13
            IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,BDESC,                    &
                 BTYPMVU,NBIT,BIT0,DATYP,LSELM,MARKER)
            IER = MRFPUT(IUREJ,0,BUFOUT)
            !             WRITE(6,620)STNID
            !620          FORMAT('REJECT STATION ',A9,'BECAUSE IT IS ON BLACKLIST')
            IF (QBLACK) THEN
              WRITE(6,620)STNID(1:5)
620           FORMAT('REJECT ',A5,' BECAUSE IT IS ON BLACKLIST')
              NUMBLAK = NUMBLAK + 1
            ELSE IF (QQC.AND.IDTYP.EQ.144) THEN
              WRITE(6,624)STNID(1:5)
624           FORMAT('REJECT ',A5,' BECAUSE IT IS ON QUALITY CONTROL LIST')
              NUMQUALCTRL = NUMQUALCTRL + 1
            ELSE IF (NOST(NSTN) .LT. 1. .AND. (IDTYP .EQ. 146)) THEN
              WRITE(6,621)STNID(1:5),IOB,NOST(NSTN)
621           FORMAT('REJECT ',A5,                                                     &
                   ', SDNO < 1cm, OBS=',I4,'CM',', MODEL=',F6.1,'CM')
              NUMMODEL = NUMMODEL + 1
            ELSE IF (SNOW .LT. 1. .AND. (IDTYP .EQ. 144)) THEN
              WRITE(6,622)STNID(1:5),IOB,SNOW
622           FORMAT('REJECT ',A5,                                                     &
                   ', SNO < 1cm, OBS=',I4,'CM',', LAST=',F6.1,'CM')
              NUMLAST = NUMLAST + 1
            ENDIF

          ELSE
            SNOW = MAX(SOG(NSTN),0.0)
            SNODIF = real(IOB) - NOST(NSTN)
            DBELEV = real(ELEVATN - 400)
            DIFF = DBELEV - ELEV(NSTN)
            IF (IDTYP .NE. 150 .AND. IDTYP .NE. 152) THEN
              IF (ABS(DIFF) .GT. DELTAZ) THEN
                GFLGS = IBSET(GFLGS,7)
                GFLGS = IBSET(GFLGS,12)
                IF (QQC.AND.IDTYP.NE.144) THEN
                  GFLGS = IBCLR(GFLGS,4)
                ENDIF
                IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                  &
                     LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                   &
                     RUNN,SUP,NSUP,XAUX,NXAUX)
                IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                MARKER(INDSNO) = IBSET(MARKER(INDSNO),8)
                IER = MRBREP(BURPREC,MBLKNO,MARKER)
                IER = MRFPUT(IUREJ,0,BURPREC)
                UNREP = UNREP + 1
              ELSEIF (SNOW .LT. 0.01 .AND. IOB .GE. 1) THEN
                QNOPCPN = .FALSE.
                IF (.NOT.(INDP24 .EQ. -1 .OR. IDTYP .EQ. 144 .OR.                     &
                     IDTYP .EQ. 146)) THEN
                  IF (P24 .EQ. 0)QNOPCPN = .TRUE.
                ENDIF
                IF (ST1(NSTN) .GT. TSLIM .AND.                                        &
                     ST2(NSTN) .GT. TSLIM .AND.                                        &
                     ST3(NSTN) .GT. TSLIM .AND.                                        &
                     ST4(NSTN) .GT. TSLIM) THEN
                  IF (INDP24 .EQ. -1) THEN
                    WRITE(6,610)STNID(1:5),SNOW,IOB,                                  &
                         ST1(NSTN),ST2(NSTN),ST3(NSTN),ST4(NSTN)
610                 FORMAT('REJECT ',A5,', LAST=',                                    &
                         F6.1,'CM',', OBS=',I4,'CM',',  6H TEMPERATURES:',          &
                         4(F6.1,'C'))
                  ELSE
                    WRITE(6,630)STNID(1:5),SNOW,IOB,                                  &
                         ST1(NSTN),ST2(NSTN),ST3(NSTN),ST4(NSTN),P24
630                 FORMAT('REJECT ',A5,', LAST=',                                    &
                         F6.1,'CM',', OBS=',I4,'CM',',  6H TEMPERATURES:',          &
                         4(F6.1,'C'),', 24H PCPN:',I4)
                  ENDIF
                  !
                  !___________________TEMPERATURE CHECK FAILED: WRITE THE RECORD TO THE
                  !                   REJECTS FILE
                  !
                  GFLGS = IBSET(GFLGS,6)
                  GFLGS = IBSET(GFLGS,12)
                  IF (QQC.AND.IDTYP.NE.144) THEN
                    GFLGS = IBCLR(GFLGS,4)
                  ENDIF
                  IER = MRBINI(IUREJ,BUFOUT,TEMPS,GFLGS,STNID,IDTYP,                  &
                       LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                 &
                       RUNN,SUP,NSUP,XAUX,NXAUX)
                  IER = MRBPRM(BURPREC,DBLKNO,NELEM,NVALX,NTX,BFAM,                   &
                       BDESC,BTYP,NBIT,BIT0,DATYP)
                  IER = MRBXTR(BURPREC,DBLKNO,LSELM,TBVALD(1,1,1))
                  IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,                    &
                       BDESC,BTYPDVU,NBIT,BIT0,DATYP,LSELM,                   &
                       TBVALD)
                  IER = MRBPRM(BURPREC,MBLKNO,NELEM,NVALX,NTX,BFAM,                   &
                       BDESC,BTYP,NBIT,BIT0,DATYP)
                  IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                  MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
                  NBIT = 13
                  IER = MRBADD(BUFOUT,BKNOUT,NELEM,NVALX,NTX,BFAM,                    &
                       BDESC,BTYPMVU,NBIT,BIT0,DATYP,LSELM,                   &
                       MARKER)
                  IER = MRFPUT(IUREJ,0,BUFOUT)
                  NREJ = NREJ + 1
                ELSEIF (QNOPCPN) THEN
                  WRITE(6,650)STNID(1:5),SNOW,IOB,P24,                                &
                       ST1(NSTN),ST2(NSTN),ST3(NSTN),ST4(NSTN)
650               FORMAT('REJECT ',A5,', LAST=',F6.1,'CM',                            &
                       ', OBS=',I4,'CM',',  24H PRECIPITATION:',                    &
                       I2,', 6H TEMPS:',4(F6.1,'C'))
                  !
                  !___________________WRITE THE RECORD TO THE REJECTS FILE
                  !
                  GFLGS = IBSET(GFLGS,6)
                  GFLGS = IBSET(GFLGS,12)
                  IF (QQC.AND.IDTYP.NE.144) THEN
                    GFLGS = IBCLR(GFLGS,4)
                  ENDIF
                  IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                &
                       LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                 &
                       RUNN,SUP,NSUP,XAUX,NXAUX)
                  IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                  MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
                  IER = MRBREP(BURPREC,MBLKNO,MARKER)
                  IER = MRFPUT(IUREJ,0,BURPREC)
                  NREJ = NREJ + 1
                ELSE
                  IER = MRFPUT(IUSMOUT,0,BURPREC)
                ENDIF
              ELSEIF (SNODIF .LT. LWRLIM) THEN
                WRITE(6,670)STNID(1:5),SNODIF,SNOW,IOB,NOST(NSTN)
670             FORMAT('REJECT ',A5,', SNODIF=',F6.1,', LAST=',F6.1,                  &
                     'CM',', OBS=',I4,'CM',', MODEL=',                              &
                     F6.1,'CM')
                !
                !_________________WRITE THE RECORD TO THE REJECTS FILE
                !
                GFLGS = IBSET(GFLGS,6)
                GFLGS = IBSET(GFLGS,12)
                IF (QQC.AND.IDTYP.NE.144) THEN
                  GFLGS = IBCLR(GFLGS,4)
                ENDIF
                IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                  &
                     LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,                   &
                     RUNN,SUP,NSUP,XAUX,NXAUX)
                IER = MRBXTR(BURPREC,MBLKNO,LSELM,MARKER)
                MARKER(INDSNO) = IBSET(MARKER(INDSNO),9)
                IER = MRBREP(BURPREC,MBLKNO,MARKER)
                IER = MRFPUT(IUREJ,0,BURPREC)
                NSMALL = NSMALL + 1
              ELSE
                IER = MRFPUT(IUSMOUT,0,BURPREC)
              ENDIF
            ELSE
              !
              !_______________WRITE BOGUS TO OUTPUT FILE WITH ZERO ELEVATION DIFFERENCE
              !
              ELEVATN = 400 + INT(ELEV(NSTN))
              IER = MRBUPD(IUSMIN,BURPREC,TEMPS,GFLGS,STNID,IDTYP,                    &
                   LATI,LONG,DX,DY,ELEVATN,DRCV,YMD,OARS,RUNN,                &
                   SUP,NSUP,XAUX,NXAUX)
              IER = MRFPUT(IUSMOUT,0,BURPREC)
            ENDIF
          ENDIF
        ENDIF
      ELSE
        IER = MRFPUT(IUSMOUT,0,BURPREC)
      ENDIF
      GO TO 10
    ENDIF
    WRITE(6,600)COUNT
600 FORMAT(I4,' STATIONS REPORTING SNOW WERE FOUND, OF WHICH')
    WRITE(6,660)NUMMODEL,NUMLAST,NUMBLAK,NUMQUALCTRL,NREJ,UNREP,NSMALL
660 FORMAT(I4,' STATIONS WERE REJECTED WHERE SNOMODEL INF 1 CM, '/                   &
         I4,' STATIONS WERE REJECTED WHERE SNOLAST INF 1 CM, '/                    &
         I4,' STATIONS WERE FOUND ON THE BLACKLIST, '/                              &
         I4,' STATIONS WERE FOUND ON THE QUALITY CONTROL LIST, '/                   &
         I4,' STATIONS WERE REJECTED WHERE NO SNOW',                                &
         ' WAS PRESENT IN PREVIOUS ANALYSIS WITH TEMPERATURE CHECK,'/            &
         I4,' STATIONS WERE REJECTED DUE TO UNREPRESENTATIVE ',                     &
         ' STATION ELEVATION AND'/                                               &
         I4,' STATIONS WERE REJECTED',                                              &
         ' BECAUSE OF REPORTED SNOW AMOUNTS BIASED LOW : OBS-MODEL.')
    !
    !_____CLOSE REJECT FILE
    !
    IER = MRFCLS(IUREJ)
    IER = MRFCLS(IUSMOUT)
    IER = MRFCLS(IUSMIN)

  END subroutine qcsno

  !--------------------------------------------------------------------------
  ! rdintrp (private)
  !--------------------------------------------------------------------------
  subroutine rdintrp(NIX,NJX,ITOT,TS1,TS2,TS3,TS4,MEFLD,VEG,PCPN, &
                     IUCLIM,IUMELO,IUPCPN,IUTSFC,CGRTYP,ISTAMP,   &
                     CSTATUS)
    !
    !AUTHOR   - B. BRASNETT -  DECEMBER 1997
    !
    !REVISED: B. BRASNETT - NOVEMBER 1998
    !         REMOVAL OF MASKING OF SNOWFALL OVER WATER
    !
    !:Purpose: READS SEVERAL FIELDS NEEDED FOR THE SNOWMELT AND SNOW
    !          ACCUMULATION ALGORITHMS, AND INTERPOLATES THEM TO THE
    !          TARGET GRID.  ADJUSTS TEMPERATURE ANALYSES FOR DIFFERENCES
    !          IN ELEVATION BETWEEN THE TOPOGRAPHY FOR THE TS ANALYSES
    !          AND THE TOPOGRAPHY FOR THE SNOW ANALYSIS
    !

    ! Arguments:
    integer, intent(in) :: NIX ! DIMENSIONS OF THE ANALYSIS GRID in the x-dimention (TARGET GRID)
    integer, intent(in) :: NJX ! DIMENSIONS OF THE ANALYSIS GRID in the y-dimention (TARGET GRID)
    integer, intent(in) :: ITOT ! TOTAL POINTS IN ANALYSIS GRID (NIX*NJX)
    integer, intent(in) :: IUCLIM ! UNIT NUMBER FOR TOPOGRAPHY (MEFLD) AND VEGETATION
    integer, intent(in) :: IUMELO ! UNIT NUMBER FOR TOPOGRAPHY FIELD ON THE TS ANALYSIS GRID (NEEDED FOR ADJUSTMENT FOR ELEVATION DIFFERENCE)
    integer, intent(in) :: IUPCPN ! UNIT NUMBER FOR PRECIPITATION FORECAST
    integer, intent(in) :: IUTSFC ! UNIT NUMBER OF TS ANALYSES
    integer, intent(in) :: ISTAMP ! CURRENT DATE-TIME STAMP
    real(4), intent(out) :: TS1(ITOT) ! SURFACE TEMPERATURE ANALYSES  6 HOURS AGO TO BE READ AND ADJUSTED FOR ELEVATION DIFFERENCES
    real(4), intent(out) :: TS2(ITOT) ! SURFACE TEMPERATURE ANALYSES 12 HOURS AGO TO BE READ AND ADJUSTED FOR ELEVATION DIFFERENCES
    real(4), intent(out) :: TS3(ITOT) ! SURFACE TEMPERATURE ANALYSES 18 HOURS AGO TO BE READ AND ADJUSTED FOR ELEVATION DIFFERENCES
    real(4), intent(out) :: TS4(ITOT) ! SURFACE TEMPERATURE ANALYSES 24 HOURS AGO TO BE READ AND ADJUSTED FOR ELEVATION DIFFERENCES
    real(4), intent(out) :: MEFLD(ITOT) ! TOPOGRAPHY (METERS) ON THE ANALYSIS GRID
    real(4), intent(out) :: VEG(ITOT) ! VEGETATION (CODED) ON THE ANALYSIS GRID
    real(4), intent(out) :: PCPN(ITOT) ! 6 HOUR PRECIPITATION FORECASTS ON THE ANALYSIS GRID
    CHARACTER(len=1), intent(in)  :: CGRTYP ! GRID TYPE OF THE ANALYSIS GRID
    CHARACTER(len=1), intent(out) ::  CSTATUS ! CURRENT DATE-TIME STAMP

    ! Constants:
    !         UNITS OF LAPSE RATE: K/M
    real(4), parameter :: LAPSE = 0.006

    ! Externals:
    integer, external :: EZQKDEF,EZDEFSET,EZSINT,EZSETOPT

    ! Locals:
    INTEGER IREC,IER
    INTEGER ITIME,IVALID,NPAS
    INTEGER CVALID,CTIME,G1CL,G2CL,G3CL,G4CL,STAMP2,STAMP3
    INTEGER STAMP4,IP2,IP3,NIT,NJT,NKT,NIC,NJC,NKC,NBITS,I
    INTEGER TG1,TG2,TG3,TG4,L,NIL,NJL,NI,NJ,NK,TSPTS
    INTEGER LEVEL,NKL,GDLO,GDHI,GDTS,GDPR
    INTEGER DATYP,EXT1,EXT2,EXT3,SWA,UBC,LNG,DLTF
    INTEGER G1LO,G2LO,G3LO,G4LO,IFACTR,M,ITOTL,RDATPCP,RTIMPCP
    REAL    DT
    CHARACTER(len=12) :: CETIKTS,CETIKCL,CETIKLO
    CHARACTER(len=4) :: CNOMTS,CNOMC
    CHARACTER(len=1) :: CTYPV,CGTP,CTYPCL,CGTPCL,CGTPLO
    REAL, allocatable :: FLD(:),OTH(:),MELO(:),HI(:)

    !
    !_____LOOK FOR TOPOGRAPHY FIELD AND VERIFY THAT GRID IS ACCEPTABLE
    !
    IREC = FSTINF(IUCLIM,NI,NJ,NK,-1,' ',-1,-1,-1,' ','ME')
    IF (IREC .LT. 0) THEN
      WRITE(6,610) IUCLIM
      CSTATUS = 'ABORT'
      RETURN
    ENDIF
    IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIC,NJC,NKC,NBITS,DATYP,                      &
         LEVEL,IP2,IP3,CTYPCL,CNOMC,CETIKCL,CGTPCL,G1CL,                      &
         G2CL,G3CL,G4CL,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IF (CGTPCL .NE. CGRTYP) THEN
      WRITE(6,650) CNOMC,CTYPCL,CGTPCL,CETIKCL
      CSTATUS = 'ABORT'
      RETURN
    ELSE IF (NIC .NE. NIX .OR. NJC .NE. NJX) THEN
      WRITE(6,660) CNOMC,CTYPCL,CETIKCL,NIC,NIX
      CSTATUS = 'ABORT'
      RETURN
    ENDIF
    !
    !_____ALLOCATE MEMORY, READ FIELD AND CHANGE ORIENTATION TO BE
    !     CONSISTENT WITH ANALYSIS (SOUTH TO NORTH) IF REQUIRED
    !
    allocate(OTH(NIX*NJX))
    IER = FSTLIR(OTH,IUCLIM,NIC,NJC,NKC,-1,' ',-1,-1,-1,CTYPCL,'ME')
    IFACTR = 0
    DO I=1,ITOT
      IF (CGTPCL .EQ. 'G')IFACTR = ITOT - (2*((I-1)/NIX) + 1)*NIX
      M = I + G2CL*IFACTR
      MEFLD(I) = OTH(M)
    end DO
    !
    !_____UPDATE G2CL TO REFLECT SOUTH TO NORTH ORIENTATION
    !
    IF (CGTPCL .EQ. 'G') G2CL = 0
    deallocate(OTH)
    !
    !_____LOOK FOR TOPOGRAPHY FIELD THAT GOES WITH THE TS ANALYSES
    !
    IREC = FSTINF(IUMELO,NI,NJ,NK,-1,' ',-1,-1,-1,' ','ME')
    IF (IREC .LT. 0) THEN
      WRITE(6,610) IUMELO
      CSTATUS = 'ABORT'
      RETURN
    ENDIF
    IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIL,NJL,NKL,NBITS,DATYP,                      &
         LEVEL,IP2,IP3,CTYPCL,CNOMC,CETIKLO,CGTPLO,G1LO,                      &
         G2LO,G3LO,G4LO,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IF (CGTPCL .NE. CGRTYP) THEN
      WRITE(6,650) CNOMC,CTYPCL,CGTPLO,CETIKCL
      CSTATUS = 'ABORT'
      RETURN
    ENDIF
    !
    !_____ALLOCATE MEMORY AND READ FIELD
    !
    ITOTL = NIL*NJL
    allocate(MELO(ITOTL))
    IER = FSTLIR(MELO,IUMELO,NIL,NJL,NKL,-1,' ',-1,-1,-1,CTYPCL,'ME')
    !
    !_____INTERPOLATE TOPO ON THE TS ANALYSIS GRID TO SNOW ANALYSIS GRID
    !
    allocate(HI(ITOT))
    GDHI = EZQKDEF(NIC,NJC,CGTPCL,G1CL,G2CL,G3CL,G4CL,IUCLIM)
    GDLO = EZQKDEF(NIL,NJL,CGTPLO,G1LO,G2LO,G3LO,G4LO,IUMELO)
    IER = EZDEFSET(GDHI,GDLO)
    IER = EZSETOPT('INTERP_DEGREE','LINEAR')
    IER = EZSINT(HI,MELO)
    deallocate(MELO)
    !
    !_____READ AND INTERPOLATE (IF NECESSARY) THE SURFACE TEMPERATURES
    !
    IREC  = FSTINF(IUTSFC,NI,NJ,NK,ISTAMP,' ',-1,-1,-1,'A','TS')
    IF (IREC  .LT. 0 ) THEN
      IREC  = FSTINF(IUTSFC,NI,NJ,NK,ISTAMP,' ',-1,-1,-1,' ','TT')
    ENDIF
    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIT,NJT,NKT,NBITS,DATYP,                      &
         LEVEL,IP2,IP3,CTYPV,CNOMTS,CETIKTS,CGTP,TG1,TG2,                     &
         TG3,TG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    TSPTS = NIT*NJT
    allocate(FLD(TSPTS))
    !
    !_____READ TS ANALYSES FOR THE 18 HOUR PERIOD PRECEDING THIS ANALYSIS
    !
    IER =FSTLIR(FLD,IUTSFC,NIT,NJT,NKT,ISTAMP,' ',-1,-1,-1,CTYPV,                     &
         CNOMTS)
    IF (NIT .EQ. NIX .AND. NJT .EQ. NJX) THEN
      DO I=1, ITOT
        TS1(I) = FLD(I)
      end DO
    ELSE
      WRITE(6,600)NIX,NJX
600   FORMAT('INTERPOLATING THE TS FIELD TO',I5,' x',I5,' GRID.')
      GDTS = EZQKDEF(NIT,NJT,CGTP,TG1,TG2,TG3,TG4,IUTSFC)
      IER = EZDEFSET(GDHI,GDTS)
      IER = EZSINT(TS1,FLD)
    ENDIF
    CALL INCDATR(STAMP2,ISTAMP,DBLE(-6))
    CALL INCDATR(STAMP3,ISTAMP,DBLE(-12))
    CALL INCDATR(STAMP4,ISTAMP,DBLE(-18))
    IER =FSTLIR(FLD,IUTSFC,NIT,NJT,NKT,STAMP2,' ',-1,-1,-1,CTYPV,                     &
         CNOMTS)
    IF (NIT .EQ. NIX .AND. NJT .EQ. NJX) THEN
      DO I=1, ITOT
        TS2(I) = FLD(I)
      end DO
    ELSE
      GDTS = EZQKDEF(NIT,NJT,CGTP,TG1,TG2,TG3,TG4,IUTSFC)
      IER = EZDEFSET(GDHI,GDTS)
      IER = EZSINT(TS2,FLD)
    ENDIF
    IER =FSTLIR(FLD,IUTSFC,NIT,NJT,NKT,STAMP3,' ',-1,-1,-1,CTYPV,                     &
         CNOMTS)
    IF (NIT .EQ. NIX .AND. NJT .EQ. NJX) THEN
      DO I=1, ITOT
        TS3(I) = FLD(I)
      end DO
    ELSE
      GDTS = EZQKDEF(NIT,NJT,CGTP,TG1,TG2,TG3,TG4,IUTSFC)
      IER = EZDEFSET(GDHI,GDTS)
      IER = EZSINT(TS3,FLD)
    ENDIF
    IER =FSTLIR(FLD,IUTSFC,NIT,NJT,NKT,STAMP4,' ',-1,-1,-1,CTYPV,                     &
         CNOMTS)
    IF (NIT .EQ. NIX .AND. NJT .EQ. NJX) THEN
      DO I=1, ITOT
        TS4(I) = FLD(I)
      end DO
    ELSE
      GDTS = EZQKDEF(NIT,NJT,CGTP,TG1,TG2,TG3,TG4,IUTSFC)
      IER = EZDEFSET(GDHI,GDTS)
      IER = EZSINT(TS4,FLD)
    ENDIF
    deallocate(FLD)
    DO I=1,ITOT
      !
      !_______MEFLD contains the topography on the SNOW ANALYSIS grid, and hi contains
      !       the topography on the TS analysis grid interpolated to the snow
      !       analysis grid
      !
      DT = (MEFLD(I) - HI(I))*LAPSE
      TS1(I) = TS1(I) - DT
      TS2(I) = TS2(I) - DT
      TS3(I) = TS3(I) - DT
      TS4(I) = TS4(I) - DT
    end DO
    deallocate(HI)
    !
    !_____LOOK FOR VEGETATION FIELD
    !
    IREC = FSTINF(IUCLIM,NI,NJ,NK,-1,' ',-1,-1,-1,'C','VG')
    IF (IREC .LT. 0) THEN
      WRITE(6,615) IUCLIM
      CSTATUS = 'ABORT'
      RETURN
    ENDIF
    IER = FSTPRM(IREC,CTIME,CVALID,NPAS,NIC,NJC,NKC,NBITS,DATYP,                      &
         LEVEL,IP2,IP3,CTYPCL,CNOMC,CETIKCL,CGTPCL,G1CL,                      &
         G2CL,G3CL,G4CL,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IF (CGTPCL .NE. CGRTYP) THEN
      WRITE(6,650) CNOMC,CTYPCL,CGTPCL,CETIKCL
      CSTATUS = 'ABORT'
      RETURN
    ELSE IF (NIC .NE. NIX .OR. NJC .NE. NJX) THEN
      WRITE(6,660) CNOMC,CTYPCL,CETIKCL,NIC,NIX
      CSTATUS = 'ABORT'
      RETURN
    ENDIF
    !
    !_____ALLOCATE MEMORY, READ FIELD AND CHANGE ORIENTATION IF REQUIRED
    !
    allocate(FLD(ITOT))
    IER = FSTLIR(FLD,IUCLIM,NIC,NJC,NKC,-1,' ',-1,-1,-1,'C','VG')
    IFACTR = 0
    DO I=1,ITOT
      IF (CGTPCL .EQ. 'G')IFACTR = ITOT - (2*((I-1)/NIX) + 1)*NIX
      M = I + G2CL*IFACTR
      VEG(I) = FLD(M)
    end DO
    deallocate(FLD)
    !
    !_____READ 6HR PRECIPITATION ANALYSIS
    !
    IREC  = FSTINF(IUPCPN,NI,NJ,NK,ISTAMP,' ',-1,-1,-1,' ','PR')
    IF (IREC.LT.0) THEN
      IER = FSTVOI(IUPCPN,'RND')
      !
      !_______FILE EMPTY...SET 6HR PRECIPITATION TO ZERO
      !
      CALL NEWDATE(ISTAMP,RDATPCP,RTIMPCP,-3)
      RDATPCP = RDATPCP*100 + RTIMPCP/1000000
      WRITE (6,645) RDATPCP,IUPCPN
645   FORMAT(' NO PCPN FIELD VALID AT ',I10,                                          &
           ' AND WITH CORRECT DIMENSIONS FOUND ON UNIT',I3)
      DO L=1, ITOT
        PCPN(L) = 0.
      end DO
    ELSE
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIT,NJT,NKT,NBITS,DATYP,                    &
           LEVEL,IP2,IP3,CTYPV,CNOMTS,CETIKTS,CGTP,TG1,                       &
           TG2,TG3,TG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      allocate(FLD(NIT*NJT))
      IER = FSTLIR(FLD,IUPCPN,NI,NJ,NK,ISTAMP,' ',-1,-1,-1,' ',                       &
           'PR')
      IF (.NOT. (NIT .EQ. NIX .AND. NJT .EQ. NJX)) THEN
        GDPR= EZQKDEF(NIT,NJT,CGTP,TG1,TG2,TG3,TG4,IUPCPN)
        IER = EZDEFSET(GDHI,GDPR)
        IER = EZSETOPT('INTERP_DEGREE','LINEAR')
        IER = EZSINT(PCPN,FLD)
      ELSE
        DO L=1, ITOT
          PCPN(L) = FLD(L)
        end DO
      ENDIF
      deallocate(FLD)
    ENDIF

610 FORMAT(' NO FIELDS FOUND OF CORRECT TYPE AND/OR VALID ',                          &
         'TIME ON UNIT NUMBER ',I2,'.  PROGRAM ABORTING.')
615 FORMAT(' NO VEGETATION FIELD VG FOUND ON CLIMATE FILE (UNIT',                     &
         ' NUMBER',I3,'.  PROGRAM ABORTING.')
650 FORMAT(' GRID TYPE NOT CORRECT FOR FIELD ',A4,', TYPE=',A1,                       &
         ', GRID TYPE=',A1,' AND ETIQUETTE=',A12)
660 FORMAT(' DIMENSION OF GRID FOR FIELD ',A4,', TYPE=',A1,                           &
         ', AND ETIQUETTE=',A12,' NOT CONSISTENT.',/,' NI IS',I6,                   &
         ' AND SHOULD BE',I6)

  end subroutine rdintrp

  !--------------------------------------------------------------------------
  ! rdqc (private)
  !--------------------------------------------------------------------------
  subroutine rdqc(QCLIST,ICOUNT,IUSMIN,LNMX,BURPREC,NUMQC)
    !
    !:Purpose: CREATE A QUALITY-CONTROL LIST FROM READING THE FLAGS ON THE
    !          DERIVATE FILE.
    !
    ! AUTHOR: B. BILODEAU, NOV. 2022 - FROM RDBLAK
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: ICOUNT ! NUMBER OF STATIONS ON THE DERIVATE FILE
    character(len=9), intent(out) :: QCLIST(ICOUNT) ! ARRAY CONTAINING STATION IDS
    integer, intent(in) :: IUSMIN ! DERIVATE FILE UNIT NUMBER
    integer, intent(in) :: LNMX ! LENGTH OF BURPREC
    integer, intent(out) :: BURPREC(LNMX) ! WORK ARRAY
    integer, intent(out) :: NUMQC ! NUMBER OF STATIONS FOUND TO BE QUALITY-CONTROLLED

    ! Constants:
    integer, parameter :: MXELM = 32
    integer, parameter :: MXVAL = 43
    integer, parameter :: MXBLKS = 8
    integer, parameter :: DESCMK = 213013

    ! Externals:
    integer, external :: MRFOPC,MRFLOC,MRFGET,MRBHDR,MRFDEL,MRBLOC,MRBPRM
    integer, external :: MRBXTR,MRBCVT,MRBDCL,MRBTYP,MRFPUT,MRBREP,MRFOPN,MRFGOR

    ! Locals:
    CHARACTER(len=9)  :: STNID
    INTEGER NSUP,IER,HANDLE,TEMPS,GFLGS,IDTYP,LATI,LONG,DX,DY
    INTEGER ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,XAUX,NXAUX,II,CURBLK
    INTEGER CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,BTYP,NBIT,BIT0
    INTEGER DATYP,LNAT,LTYP,LSTYP,I,LL
    INTEGER TBVALD(MXELM,MXVAL,MXBLKS),LSELM(MXELM),LISTELE(MXELM)
    REAL    XMSDATA,BDATA(MXELM)

    BURPREC(1) = LNMX
    NSUP   = 0
    NXAUX  = 0
    LL = 0
    IER = MRFOPC('MSGLVL','ERROR')
    HANDLE = 0
    XMSDATA = 0.
    IER     = MRFGOR('MISSING',XMSDATA)
10  HANDLE = MRFLOC(IUSMIN,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
    IF (HANDLE .GE. 0) THEN
      IER = MRFGET(HANDLE,BURPREC)
      IER = MRBHDR(BURPREC,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,DX,                      &
           DY,ELEVATN,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX,                  &
           NXAUX)
      IF (.NOT. (STNID(1:2) .EQ. '>>')) THEN
        DO II=1,NBLK
          CURBLK = II - 1
          CODDBLK = MRBLOC(BURPREC,-1,-1,-1,CURBLK)
          IER = MRBPRM(BURPREC,CODDBLK,NELEM,NVALX,NTX,BFAM,BDESC,                    &
               BTYP,NBIT,BIT0,DATYP)
          IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
          DO I = 1,MXELM
            LISTELE(I) = -1
          end DO
          !
          !_________EXTRACT FLAG FOR SNOW
          !
          IER = MRBXTR(BURPREC,CODDBLK,LSELM,TBVALD(1,1,1))
          IER = MRBCVT(LSELM,TBVALD,BDATA,NELEM,NVALX,NTX,0)
          IER = MRBDCL(LSELM,LISTELE,NELEM)
          DO I=1,NELEM
            IF (LISTELE(I) .EQ. DESCMK) THEN
              IF (BTEST(TBVALD(I,1,1),21)) THEN
                LL = LL + 1
                QCLIST(LL) = STNID
              ENDIF
            ENDIF
          end DO
        end DO
      ENDIF
      GO TO 10
    ENDIF
    !
    NUMQC = LL

  end subroutine rdqc

  !--------------------------------------------------------------------------
  ! sfcoa_oapszz
  !--------------------------------------------------------------------------
  subroutine sfcoa_oapszz(resisfc, resisfcOut, trial, anal, analysisError, &
                          analysisErrorOutput, analvars, qajus, qfilt, cetkanl)
    !
    !:Purpose: POST PROCESSEUR DES RESIDUS DE L'ANALYSE REGIONALE.
    !
    !AUTEUR   - C. THIBEAULT  C. CHOUINARD  AVR 89
    !
    !REVISION 001 - C. THIBEAULT  JUIN 91
    !               CONVERSION AUX FICHIERS STANDARDS 89
    !
    !REVISION 002 - N. WAGNEUR    MAI 92
    !               AJOUT D'UN SOUS PROGRAMME D'ADDITION DES
    !               RESIDUS AUX CHAMPS D'ESSAI
    !
    !REVISION 003 - J. HALLE  JUIN 92
    !               CONVERSION AU NEC.
    !
    !REVISION 004 - B. BRASNETT OCT 93
    !               MODIFICATIONS POUR ANALYSES REGIONALES DE SURFACE
    !
    !REVISION 005 - B. BRASNETT NOV 93
    !               IP3 KEY SET TO ZERO FOR SURFACE ANALYSES
    !
    !REVISION 006 - B. Brasnett Mar 04
    !               Add capability to write analysis error in std file format
    !
    implicit none

    !Arguments:
    character(len=*), intent(in) :: resisfc             ! FICHIER DE RESIDUS (ENTREE)
    character(len=*), intent(in) :: resisfcOut          ! FICHIER DE RESIDUS (SORTIE)
    character(len=*), intent(in) :: trial               ! FICHIER DU CHAMP D'ESSAI
    character(len=*), intent(in) :: anal                ! FICHIER DE L'ANALYSE
    character(len=*), intent(in) :: analysisError       ! FICHIER D'ERREUR D'ANALYSE (DE OAHOR)
    character(len=*), intent(in) :: analysisErrorOutput ! FICHIER D'ERREUR D'ANALYSE (SORTIE)
    character(len=*), intent(in) :: analvars(sfcoa_ITEMS) ! Liste des variables qui sont analysees
    logical,          intent(in) :: qajus   ! AJUSTEMENT RADIAL DES RESIDUS
    logical,          intent(in) :: qfilt   ! FILTRAGE
    character(len=*), intent(in) :: cetkanl ! ETIQUETTE POUR LE FICHIER DE SORTIE

    !
    !CARTES/CONTROLE
    !           1. READ(5,*) NITF,(CITFIL(I),I=1,NITF)
    !         - NITF  - NOMBRE D'ITEMS A FILTRER
    !         - CITFIL - LISTE DES ITEMS A FILTRER
    !           EX: 3 "UU" "GZ" "TT"
    !
    !           2. READ(5,*) NLVF,(LVFIL(I),I=1,NLVF)
    !         - NLVF  - NOMBRE DE NIVEAUX A FILTRER
    !         - LVFIL - LISTE DES NIVEAUX A FILTRER
    !           EX: 5 1000 700 500 250
    !
    !           3. READ(5,*) I0,J0,LL,MM)
    !         - I0 - COORDONNEE DU POINT INFERIEUR GAUCHE DE LA FENETRE
    !         - J0 - COORDONNEE DU POINT INFERIEUR DROIT DE LA FENETRE
    !         - LL - NOMBRE DE POINTS SUR L'AXE X
    !         - MM - NOMBRE DE POINTS SUR L'AXE Y
    !           EX: 3 3 12 14
    !
    !           4. READ(5,*) LATE,LATO
    !         - LATE - LATITUDES FRONTIERES
    !         - LATO   DE L'AJUSTEMENT RADIAL
    !
    !           5. READ(5,*,END=70,ERR=400) CF
    !         - CF - LISTE DES COEFFICIENTS DE FILTRAGE
    !           EX: 0.4 -0.4 0.25 -0.25
    !*
    !-----------------------------------------------------------------------

    ! Constants:
    integer, parameter :: NPACTIC = -32
    integer, parameter :: NPACFLD = -16
    integer, parameter :: LVANL(1) = (/ 1000 /)
    integer, parameter :: LVRES(1) = (/ 1000 /)

    !Locals:
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    INTEGER I,IER,IT,K,N,NITF,NITMS,NLV,NLVF,NUM
    INTEGER DATE,DEET,IG1,IG2,IG3,IG4,IP1,IP2,IP3
    INTEGER IREC,NC,NI,NII,NJ,NJJ,NK,NKK,NPAS
    INTEGER IRESI,IRESO,ITRLI,IANLO,I0,J0,LL,MM
    INTEGER ISTAT,DIM,IERRI,IERRO
    INTEGER LVFIL(MAXLEV)
    REAL    CF(50), LATE, LAT0
    REAL, allocatable :: FLD(:),WK(:),LAT(:),TRL(:),ERIN(:)
    LOGICAL ITFLG(sfcoa_ITEMS)
    LOGICAL LVFLG(MAXLEV)
    LOGICAL QTICTAC
    CHARACTER(len=12) :: CETIK
    CHARACTER(len=4)  :: CNOMV, CITFIL(sfcoa_ITEMS)
    CHARACTER(len=4)  :: CITANL(sfcoa_ITEMS), CITRES(sfcoa_ITEMS)
    CHARACTER(len=8)  :: CSTATUS
    CHARACTER :: CGRTYP,CTYPV,CTYPVAR
    integer   :: ISTAMP

    CF(:) = 999.
    ITFLG(:) = .false.
    LVFLG(:) = .false.

    CITANL(:) = analvars(:)
    CITRES(:) = analvars(:)

    CSTATUS = 'OK'
    CTYPVAR = 'R'

    IRESI = 69
    OPEN(UNIT=IRESI,FILE=resisfc,ACCESS='SEQUENTIAL',  &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    IERRI = 73
    OPEN(UNIT=IERRI,FILE=analysisError,ACCESS='SEQUENTIAL', &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    IRESO = 0
    IER = FNOM(IRESO,resisfcOut,'RND',0)
    ITRLI = 0
    IER = FNOM(ITRLI,trial,'RND',0)
    IANLO = 0
    IER = FNOM(IANLO,anal,'RND',0)
    IERRO = 0
    IER = FNOM(IERRO,analysisErrorOutput,'RND',0)
    !
    !_____OUVERTURE DES FICHIERS
    !
    IER = FSTOUV (IRESO,'RND')
    IER = FSTOUV (ITRLI,'RND')
    IER = FSTOUV (IANLO,'RND')
    IER = FSTOUV (IERRO,'RND')

    ISTAMP = tim_getDatestamp()

    !
    !_____LIRE LA LISTE DES ITEMS A FILTRER
    !
    IF (QFILT .OR. QAJUS) THEN
      READ(5,*) NITF,(CITFIL(I),I=1,NITF)
      IF (NITF .GT. sfcoa_ITEMS) THEN
        IER = FSTFRM (IRESO)
        IER = FSTFRM (ITRLI)
        IER = FSTFRM (IANLO)
        IER = FSTFRM (IERRO)
        close(IRESI)
        close(IERRI)
        call rti_abort('sfcoa_oaoszz: ON DEMANDE ' // str(NITF) // ' NIVEAUX ALORS QUE LE MAXIMUM DISPONIBLE EST ' // str(sfcoa_ITEMS))
      ENDIF
      IF (QFILT) WRITE(6,606) (CITFIL(I),I=1,NITF)
      NITMS = 0
      DO N=1,NITF
        DO K=1,sfcoa_ITEMS
          IF(CITFIL(N) .EQ. CITANL(K)) THEN
            ITFLG(K) = .TRUE.
            NITMS = NITMS + 1
            cycle
          ENDIF
        end DO
        WRITE(6,600) CITFIL(N)
      end DO
      !
      !_____LIRE LA LISTE DES NIVEAUX A FILTRER
      !
      READ(5,*) NLVF,(LVFIL(I),I=1,NLVF)
      IF (QFILT) WRITE(6,607) (LVFIL(I),I=1,NLVF)
      IF (NLVF .GT. NLANL) THEN
        IER = FSTFRM (IRESO)
        IER = FSTFRM (ITRLI)
        IER = FSTFRM (IANLO)
        IER = FSTFRM (IERRO)
        close(IRESI)
        close(IERRI)
        call rti_abort('sfcoa_oaoszz: ON DEMANDE ' // str(NLVF) // ' NIVEAUX ALORS QUE LE MAXIMUM DISPONIBLE EST ' // str(NLANL))
      ENDIF
      NLV = 0
      DO N=1,NLVF
        DO K=1,NLANL
          IF(LVFIL(N) .EQ. LVANL(K)) THEN
            LVFLG(K) = .TRUE.
            NLV = NLV + 1
            cycle
          ENDIF
        end DO
        WRITE(6,601) LVFIL(N)
      end DO
      !
      !_____LIRE LA LISTE DES COORDONNEES DE LA FENETRE A FILTRER
      !
      READ(5,*) I0,J0,LL,MM
      IF (QFILT) WRITE(6,605) I0,J0,LL,MM
      !
      !_____LIRE LES LATITUDES FRONTIERE DE L'AJUSTEMENT RADIAL
      !
      READ(5,*) LATE,LAT0
      IF (QAJUS) WRITE(6,609) LATE,LAT0
      !
      !_____LIRE LES COEFFICIENTS DE FILTRAGE
      !
      READ(5,*,END=70,ERR=400) CF
70    NC = 0
      DO I=1,50
        IF (CF(I) .EQ. 999.) GO TO 90
        NC = NC + 1
      end DO
90    CONTINUE
      IF (QFILT) WRITE(6,608) (CF(I),I=1,NC)
    ENDIF
    !
    !_____IT IS ASSUMED THAT THE RESIDUALS ARE ALREADY ON THE TARGET GRID
    !     (OTHERWISE, ONE WOULD HAVE TO INTERPOLATE THEM TO THE TARGET GRID
    !     AT THIS POINT)
    !
    qtictac = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^^') .ge. 0 .and. &
              FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>') .ge. 0
    IF (qtictac) THEN
      IREC = FSTINF(ITRLI,N1MIN,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>')
      DIM = N1MIN*N2MIN
      allocate(FLD(DIM))
      allocate(ERIN(DIM))
      allocate(WK(DIM))

      IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^^')
      IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,       &
                   IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,  &
                   IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,    &
           ' ','^^')
      IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,               &
                   NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,      &
                   CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,               &
                   NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,      &
                   CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>')
      IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,       &
                   IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,  &
                   IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,    &
           ' ','>>')
      IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,               &
                   NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,      &
                   CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,               &
                   NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,      &
                   CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)

      deallocate(FLD)
      deallocate(ERIN)
      deallocate(WK)
    ELSE
      IREC = FSTINF(ITRLI,N1MIN,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^>')
      DIM = N1MIN*N2MIN
      IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^>')
      if (irec .ge. 0) then
        allocate(FLD(DIM))
        allocate(ERIN(DIM))
        allocate(WK(DIM))

        IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,      &
                     IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2, &
                     IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,' ','^>')
        IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,              &
                     NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,     &
                     CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,              &
                     NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,     &
                     CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)

        deallocate(FLD)
        deallocate(ERIN)
        deallocate(WK)
      ELSE
        IER = FSTFRM (IRESO)
        IER = FSTFRM (ITRLI)
        IER = FSTFRM (IANLO)
        IER = FSTFRM (IERRO)
        close(IRESI)
        close(IERRI)
        call rti_abort('sfcoa_oaoszz: found neither ^^ and >> fields nor ^> field')
      ENDIF
    ENDIF

    IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','LA')
    IF (IREC .LT.0) THEN
      IER = FSTFRM (IRESO)
      IER = FSTFRM (ITRLI)
      IER = FSTFRM (IANLO)
      IER = FSTFRM (IERRO)
      close(IRESI)
      close(IERRI)
      call rti_abort('sfcoa_oaoszz: PAS TROUVE L''ITEM ' // trim(CITFIL(1)) // ' SUR LE FICHIER D ENTREE')
    ENDIF

    IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,      &
                 IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2, &
                 IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IF (QFILT) WRITE (6,620) DATE,NI,NJ,IP2,CTYPVAR,CETIK

    allocate(LAT(NI*NJ))
    NUM = FSTLIR(LAT,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,' ','LA')
    IF (NUM.LT.0 .AND. QAJUS) THEN
      IER = FSTFRM (IRESO)
      IER = FSTFRM (ITRLI)
      IER = FSTFRM (IANLO)
      IER = FSTFRM (IERRO)
      close(IRESI)
      close(IERRI)
      call rti_abort('sfcoa_oaoszz: PAS TROUVE LE CHAMP DE LATITUDES')
    ENDIF

    allocate(FLD(NII*NJJ))
    allocate(ERIN(NII*NJJ))
    allocate(WK(NII*NJJ))

    REWIND IRESI
    READ(IRESI,IOSTAT=IREC)CNOMV,IP1
    REWIND IRESI
    DO N=1,NLANL
      DO IT=1,sfcoa_ITEMS
        IF (CITANL(IT) .NE. 'YY') THEN
          READ(IRESI,IOSTAT=IREC) CNOMV,IP1
          READ(IRESI,IOSTAT=ISTAT) FLD
          IF (ISTAT .NE. 0) THEN
            ISTAT = 0
            WRITE(6,*) ' OAPSZZ-CHAMP DESIRE NON DISPONIBLE'
            GO TO 400
          ENDIF
          !
          IF (QAJUS) CALL AJUSRAD (FLD,LAT,NII,NJJ,LATE,LAT0)
          IF (QFILT .AND. LVFLG(N) .AND. ITFLG(IT)) THEN
            CALL FILTRES(FLD,NII,NJJ,NKK,I0,J0,LL,MM,CF,NC,WK)
          ENDIF

          IER = FSTECR(FLD,WK,NPACFLD,IRESO,ISTAMP,0,                &
                       0,NII,NJJ,1,0,0,0,CTYPVAR,CITANL(IT),CETKANL, &
                       CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        ENDIF
      end DO
    end DO
    deallocate(LAT)

    ! ADDITION DES RESIDUS AUX CHAMPS D'ESSAI
    !
    allocate(TRL(NI*NJ))
    ISTAT=1
    CALL SFANZZ(TRL,FLD,NI,NJ,ITRLI,IRESO,IANLO, &
                CETKANL,CITANL,NLANL,LVANL,ISTAT)
    IF(ISTAT.EQ.0 ) THEN
      CALL SENDMSG('OA','OAPSZZ-PROBLEME CHAMP DE RESIDUS',1)
      IER = FSTFRM (IRESO)
      IER = FSTFRM (ITRLI)
      IER = FSTFRM (IANLO)
      IER = FSTFRM (IERRO)
      close(IRESI)
      close(IERRI)
      call rti_abort('sfcoa_oaoszz: CHAMP DE RESIDUS NON DISPONIBLE')
    ENDIF
    !
    !_____NOW READ AND WRITE ANALYSIS ERROR
    !
    REWIND IERRI
    READ(IERRI,IOSTAT=IREC)CNOMV,IP1
    REWIND IERRI
    DO N=1,NLANL
      DO IT=1,sfcoa_ITEMS
        IF (CITANL(IT) .NE. 'YY') THEN
          READ(IERRI,IOSTAT=IREC)CNOMV,IP1
          READ(IERRI,IOSTAT=ISTAT) ERIN
          IF (ISTAT .NE. 0) THEN
            ISTAT = 0
            WRITE(6,*) ' OAPSZZ-CHAMP DESIRE NON DISPONIBLE'
            GO TO 400
          ENDIF
          !
          CTYPVAR = 'E'

          IER = FSTECR(ERIN,WK,NPACFLD,IERRO,ISTAMP,0,               &
                       0,NII,NJJ,1,0,0,0,CTYPVAR,CITANL(IT),CETKANL, &
                       CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        ENDIF
      end DO
    end DO
    !
    !___FIN DU TRAVAIL, FERMETURE DES FICHIERS
    !
400 CONTINUE

    deallocate(TRL)
    deallocate(FLD)
    deallocate(ERIN)
    deallocate(WK)

    IER = FSTFRM (IRESO)
    IER = FSTFRM (ITRLI)
    IER = FSTFRM (IANLO)
    IER = FSTFRM (IERRO)
    close(IRESI)
    close(IERRI)

    !
    !
600 FORMAT(//1X,'OAPSZZ -',A4,' N EST PAS UN ITEM DISPONIBLE')
601 FORMAT(//1X,'OAPSZZ -',A4,' N EST PAS UN NIVEAU DISPONIBLE')
605 FORMAT(//' LES COORDONNEES DE LA FENETRE A FILTRER SONT ',4I4)
606 FORMAT(//' LES ITEMS A FILTRER SONT ',5(A4,1x))
607 FORMAT(//' LES NIVEAUX A FILTRER SONT ',18I5)
608 FORMAT(//' LES COEFFICIENTS DE FILTRAGE SONT ',10F6.2)
609 FORMAT(//' LES FRONTIERES DE L AJUSTEMENT SONT ',2F6.2)
620 FORMAT(' FILTER FILE FOR DATE  ',I12,' DIMENSIONS ',2I5,       &
           ' FORECAST LENGTH ',I4,' FILE TYPE ',3X,A1,3X,A10)

  end subroutine sfcoa_oapszz


  !--------------------------------------------------------------------------
  ! ajusrad (private)
  !--------------------------------------------------------------------------
  subroutine ajusrad(F, LAT, NI, NJ, LATE, LAT0)
    !
    !:Purpose: AJUSTEMENT A SYMETRIE RADIALE
    !
    !AUTEUR   - C.CHOUINARD-  RPN  -  AVRIL 1990
    !
    !REVISION 001 - C. THIBEAULT  AOU 91
    !               CONVERSION UNIX
    !
    !NOTES
    !
    !     L'AJUSTEMENT A UNE SYMETRIE RADIALE P/R AU POLE NORD (X,Y)=0,0
    !     ET UTILISE UNE FONCTION CUBIQUE ENTRE LES LATITUDES
    !     ET  LAT0 ET  LATE (DEGRES).
    !
    !     LA FONCTION CUBIQUE EST:   P(R)=3R**2 - 2R**3
    !     OU  R = ( LAT- LATE)/( LAT0- LATE)
    !     DONC   P(0)=0 ,P'(0)=0,    A   LAT =  LATE
    !     DONC   P(1)=1, P'(1)=0,    A   LAT =  LAT0
    !     IF (R.LT.0) ON PREND P(R) = P(0)
    !     IF (R.GT.1) ON PREND P(R) = P(1)
    !*
    !-----------------------------------------------------------------------

    implicit none

    !Arguments:
    INTEGER, intent(in)  :: NI ! DIMENSION DE LAT ET F
    INTEGER, intent(in)  :: NJ ! DIMENSION DE LAT ET F
    REAL(4), intent(in)  :: LATE ! LATITUDE FRONTIERE SUD DE L'AJUSTEMENT
    REAL(4), intent(in)  :: LAT0 ! LATITUDE FRONTIERE NORD DE L'AJUSTEMENT
    REAL(4), intent(out) :: F(NI,NJ) ! CHAMP FILTRE
    REAL(4), intent(in)  :: LAT(NI,NJ) ! CHAMP DES LATITUDES DES POINTS I, J

    !Locals:
    INTEGER I, J
    REAL    BOUND, W, DELI
!
    BOUND = 0.
    DELI = 1.0/( LAT0 - LATE )
    !
    !_____ON FAIT L'AJUSTEMENT
    !
    DO J=1,NJ
      DO I=1,NI
        ! LATITUDES EN DEGRES
        W = LAT(I,J)
        W = MAX(0.,MIN(DELI*(W- LATE),1.))
        W = W*W*(3.-2.*W)
        F(I,J) = W*(F(I,J)-BOUND) + BOUND
      end DO
    end DO

  end subroutine ajusrad

  !--------------------------------------------------------------------------
  ! filtres (private)
  !--------------------------------------------------------------------------
  subroutine filtres(F, NI, NJ, NK, I0, J0, LL, MM, CF, NC, W)
    !
    !:Purpose: FILTRES APPLIQUE LE FILTRE DE L'USAGER AVANT LA SORTIE
    !
    !
    !AUTEUR   - YVON R BOURASSA AUG 83
    !
    !REVISION 001 - C. THIBEAULT  C. CHOUINARD - AVR 89
    !
    !REVISION 002 - C. THIBEAULT  JUIN 91
    !               DOCUMENTATION
    !
    !LANGAGE  -  FTN 77
    !
    !OBJET(FILTRES)
    !             FILTRE LE VECTEUR F OU UN SOUS-ENSEMBLE DE F

    implicit none

    INTEGER, intent(in) :: NI ! DIMENSIONS DE F
    INTEGER, intent(in) :: NJ ! DIMENSIONS DE F
    INTEGER, intent(in) :: NK ! DIMENSIONS DE F
    REAL(4), intent(inout) :: F(NI,NJ,NK) ! VECTEUR A FILTRER
    INTEGER, intent(in) :: I0 ! COORDONNEE DU POINT INFERIEUR GAUCHE DE LA FENETRE
    INTEGER, intent(in) :: J0 ! COORDONNEE DU POINT INFERIEUR DROIT DE LA FENETRE
    INTEGER, intent(in) :: LL ! NOMBRE DE POINTS SUR L'AXE X DE LA FENETRE
    INTEGER, intent(in) :: MM ! NOMBRE DE POINTS SUR L'AXE Y DE LA FENETRE
    INTEGER, intent(in) :: NC ! DIMENSION DE CF
    REAL(4), intent(in) :: CF(NC) ! COEFFICIENTS A UTILISER
    REAL(4), intent(out) :: W(:) ! ESPACE DE TRAVAIL (W(MAX(NI,NJ)))

    !Locals:
    INTEGER :: I, J, K, L, ID, IG, JB, JH
    !
    !_____VERIFIER SI LES COORDONNEES DE LA FENETRE SONT A L'INTERIEUR
    !     DES LIMITES
    !
    IF (I0.GT.1.AND.I0.LT.(NI-1).AND.J0.GT.1.AND.J0.LT.(NJ-1)) THEN
      IG = I0
      JB = J0
    ELSE
      IG = 2
      JB = 2
    ENDIF
    !
    IF ((I0+LL).GT.1 .AND. (I0+LL).LE.(NI-1) .AND.   &
         (J0+MM).GT.1 .AND. (J0+MM).LE.(NJ-1))   THEN
      ID = I0+LL
      JH = J0+MM
    ELSE
      ID = NI-1
      JH = NJ-1
    ENDIF
    !
    !_____BOUCLE DES PASSES DE LISSAGE
    !
    DO L=1,NC
      !
      !_______OPERATOR TO F ALONG THE X-AXIS
      !
      DO K=1,NK
        DO J=1,NJ
          DO I=IG,ID
            W(I) = F(I-1,J,K) -2.0*F(I,J,K) + F(I+1,J,K)
          end DO
          DO I=IG,ID
            F(I,J,K) = F(I,J,K) + CF(L)*W(I)
          end DO
        end DO
      end DO
      !
      !________OPERATOR TO F ALONG THE Y-AXIS
      !
      DO K=1,NK
        DO I=1,NI
          DO J=JB,JH
            W(J) = F(I,J-1,K) -2.0*F(I,J,K) + F(I,J+1,K)
          end DO
          DO J=JB,JH
            F(I,J,K) = F(I,J,K) + CF(L)*W(J)
          end DO
        end DO
      end DO
    end DO

  end subroutine filtres

  !--------------------------------------------------------------------------
  ! sfanzz (private)
  !--------------------------------------------------------------------------
  subroutine sfanzz(FLD1,FLD2,NI,NJ,ITRLI,IRESO,IANLO,CETKANL, &
                    CITANL,NLANL,LVANL,ISTAT)
    !
    !:Purpose: ANALYSES SUR GRILLE REGIONALE.
    !
    !
    !AUTHOR       - B. BRASNETT SEPT 93
    !
    !REVISION 001 - B. BRASNETT NOV 93
    !               OUTPUT FIELDS PACKED INTO 16 BITS AND IP3=0 FOR SFC
    !
    !PURPOSE  - READ TRIAL FIELDS FOR SURFACE ANALYSES ON REGIONAL
    !           GRID AND ADD RESIDUALS
    !
    !

    implicit none

    !Arguments:
    INTEGER,  intent(in) :: NLANL ! NOMBRE DE NIVEAUX D'ANALYSES
    INTEGER,  intent(in) :: LVANL(NLANL) ! LIST OF IP1 values for the analysis
    INTEGER,  intent(in) :: IRESO ! NUMERO DE L'UNITE LOGIQUE FORTRAN CONTENANT LES RESIDUS
    INTEGER,  intent(in) :: ITRLI ! NUMERO DE L'UNITE LOGIQUE FORTRAN CONTENANT LE CHAMP D'ESSAI
    INTEGER,  intent(in) :: IANLO ! NUMERO DE L'UNITE LOGIQUE FORTRAN CONTENANT L'ANALYSE
    INTEGER,  intent(in) :: NI ! DIMENSIONS DE LA GRILLE SUR LAQUELLE SE TROUVENT LES CHAMPS
    INTEGER,  intent(in) :: NJ ! DIMENSIONS DE LA GRILLE SUR LAQUELLE SE TROUVENT LES CHAMPS
    CHARACTER(len=*), intent(in) :: CITANL(sfcoa_ITEMS) ! Liste des variables a analyses
    INTEGER,  intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    REAL(4),  intent(out) :: FLD1(NI,NJ) ! TABLEAU POUR LA GRILLE "TRIAL"
    REAL(4),  intent(out) :: FLD2(NI,NJ) ! TABLEAU POUR LA GRILLE "RESIDUS"
    CHARACTER(len=*), intent(in) :: CETKANL ! etiket to use to write the analysis

    !Locals:
    INTEGER IP1,IP2,IP3
    INTEGER IERR,NPACK
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    INTEGER IGX1,IGX2,IGX3,IGX4,ITIME
    INTEGER I,J,IER,IREC2,IREC1,IT,IVALID
    INTEGER NIR,NJR,NKR,NPAS,K,NIT,NJT,NKT
    CHARACTER(len=12) :: CETIKET
    CHARACTER(len=4)  :: CNOMX
    CHARACTER(len=1)  :: CGRTYP,CTYPVAR

    NPACK = -16

    DO K=1,NLANL
      DO IT=1,sfcoa_ITEMS
        IF (CITANL(IT) .NE. 'YY') THEN
          IREC1 = FSTINF(ITRLI,NIT,NJT,NKT,-1,' ',LVANL(K),-1,-1,' ',CITANL(IT))

          IREC2 = FSTINF(IRESO,NIR,NJR,NKR,-1,' ',-1,-1,-1,' ',CITANL(IT))

          IF (IREC2 .LT. 0  .OR.  IREC1 .LT. 0) THEN
            ISTAT=0
            CALL SENDMSG('OA','SFANZZ-CHAMP DESIRE NON DISPONIBLE',1)
            ISTAT=0
            RETURN
          ENDIF
          !
          IF (NIT .NE. NIR .OR. NJT .NE. NJR) THEN
            ISTAT = 0
            WRITE(6,600)NIT,NIR,NJT,NJR
600         FORMAT(' ANALYSIS GRID NOT THE SAME AS TRIAL FIELD GRID.', &
                   ' NITRIAL=',I3,', NIANAL=',I3,', NJTRIAL=',I3,      &
                   ', NJANAL=',I3)
            RETURN
          ENDIF
          !
          !___________READ TRIAL FIELDS
          !
          IER = FSTPRM(IREC1,ITIME,IVALID,NPAS,NIT,NJT,NKT,NBITS,DTYP, &
                       IP1,IP2,IP3,CTYPVAR,CNOMX,CETIKET,CGRTYP,IGX1,    &
                       IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          !
          IERR = FSTLIR(FLD1(1,1),ITRLI,NIT,NJT,NKT,-1,' ',IP1,-1,-1,' ',CITANL(IT))
          !
          !___________READ RESIDUALS
          !
          IER = FSTPRM(IREC2,ITIME,IVALID,NPAS,NIR,NJR,NKR,NBITS,     &
                       DTYP,IP1,IP2,IP3,CTYPVAR,CNOMX,CETIKET,CGRTYP, &
                       IGX1,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,     &
                       EXT2,EXT3)
          !
          IERR = FSTLIR(FLD2(1,1),IRESO,NIR,NJR,NKR,-1,' ',IP1,-1,-1,' ',CITANL(IT))
          !
          !_________ADDITION DES RESIDUS AUX CHAMPS D'ESSAIS
          !
          DO I=1,NI
            DO J=1,NJ
              FLD1(I,J) = FLD1(I,J) + FLD2(I,J)
            end DO
          end DO
          !
          !_________ENSURE THAT THERE ARE NO NEGATIVE DEWPOINT DEPRESSIONS
          !         OR SNOW DEPTHS
          !
          IF (CITANL(IT) .EQ. 'ES') THEN
            DO I=1,NI
              DO J=1,NJ
                FLD1(I,J) = MAX(FLD1(I,J),0.0)
              end DO
            end DO
          ENDIF
          IF (CITANL(IT) .EQ. 'SD') THEN
            DO I=1,NI
              DO J=1,NJ
                FLD1(I,J) = MAX(FLD1(I,J),0.0)
              end DO
            end DO
            NPACK = -32
          ENDIF
          !
          !___________ENSURE THAT THERE ARE NO SUPERSATURATED RELATIVE HUMIDITIES
          !
          IF (CITANL(IT) .EQ. 'HR') THEN
            DO I=1,NI
              DO J=1,NJ
                FLD1(I,J) = MIN(FLD1(I,J),1.0)
              end DO
            end DO
          ENDIF
          !
          !_________ECRITURE DES ANALYSES
          !
          IER = FSTECR(FLD1(1,1),FLD2(1,1),NPACK,IANLO,ITIME,0,0, &
                       NIR,NJR,1,0,0,0,'A',CITANL(IT),CETKANL,    &
                       CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
        ENDIF
      end DO
    end DO

  end subroutine sfanzz

  !--------------------------------------------------------------------------
  ! sendmsg (private)
  !--------------------------------------------------------------------------
  subroutine sendmsg(NOM,ERRMSG,N)
    !
    !:Purpose: ECRIRE LES MESSAGES SUR L'UNITE NO. 6 , SUR LE
    !          'DAYFILE' ET SUR LE 'LOG' DES PASSES OPERATIONNELLES
    !
    !
    !AUTEUR   C CHARETTE RPN  OCT 84
    !
    !REVISION 001 - C. THIBEAULT  AOUT 91
    !               CONVERSION UNIX
    !

    implicit none

    !Arguments:
    INTEGER,          intent(in) :: N ! STATUS DE L'ERREUR(=1,FATALE)
    CHARACTER(len=*), intent(in) :: NOM ! NOM DU PROGRAMME
    CHARACTER(len=*), intent(in) :: ERRMSG ! MESSAGE A TRANSMETTRE

    !Locals:
    CHARACTER(len=8)  :: MODE
    CHARACTER(len=80) :: LABEL
    CHARACTER(len=1)  :: LOGMSG(80)
    !
    !_____ECRIT MESSAGE SUR L'UNITE 6
    !
    WRITE(6,*) ' SENDMSG   ',ERRMSG
!
!_____ENVOIE MESSAGE AU DAYFILE
!
      CALL DFLERMS(NOM,ERRMSG)
      MODE='CONTINUE'
      IF(N.EQ.1) MODE='ABORT'
      CALL DFLERMS(NOM,MODE)
      !
      !_____SEND MESSAGE TO LOG OF RUN
      !
      WRITE(LABEL,600)ERRMSG,MODE
      READ(LABEL,'(80A1)') LOGMSG
      !      IF(CLOGKEY.NE. 'NON')
      !     1    CALL LOGIT(LOGMSG,80,CLOGKEY)
      !
600   FORMAT(' ALERT-OA-',A,'-',A)

  end subroutine sendmsg

  !--------------------------------------------------------------------------
  ! dflerms (private)
  !--------------------------------------------------------------------------
  subroutine dflerms(NOM,MSG)
    !
    !:Purpose: ECRIRE LES MESSAGES SUR L'UNITE NO. 6
    !
    implicit none

    !Arguments:
    CHARACTER(len=*), intent(in) :: NOM ! NOM DU PROGRAMME
    CHARACTER(len=*), intent(in) :: MSG ! MESSAGE A TRANSMETTRE

    WRITE(6,*)' ***************************************************'
    WRITE(6,*)' *                                                 *'
    WRITE(6,*)' *                                                 *'
    WRITE(6,*)' *',' ',NOM,'-',MSG,'*'
    WRITE(6,*)' *                                                 *'
    WRITE(6,*)' *                                                 *'
    WRITE(6,*)' ***************************************************'

  end subroutine dflerms

  !--------------------------------------------------------------------------
  ! sfcoa_oaprgg
  !--------------------------------------------------------------------------
  subroutine sfcoa_oaprgg(trial, filteredTrial, screenCovariance, wrkgridef, &
                          targetGrid, analvar, nhr, latlonTargetGrid, qfilter, clip)
    !
    !:Purpose: CE PROGRAMME EST LE PRE-PROCESSEUR NECESSAIRE POUR FAIRE
    !           UNE ANALYSE OBJECTIVE A PARTIR D'UN CHAMP D'ESSAI
    !           DEFINIT SUR UNE GRILLE GAUSSIENNE.
    !
    !           LE PROGRAMME PREPARE D'ABORD TROIS ENSEMBLE DE CHAMPS
    !           DE LAT, LONG.
    !           A) LA,LO  "TRIAL" QUI CONTIENT LES LA, LO DE LA GRILLE
    !              GLOBALE DES CHAMPS D'ESSAI (SI LES CHAMPS D'ESSAI SONT
    !              SUR UNE GRILLE HEMISPHERIQUE A L'ENTREE, ILS SONT
    !              TRANSFORMES EN CHAMPS GLOBAUX SELON LES PROPRIETES DE
    !              SYMMETRIE ET D'ANTI-SYMMETRIE).
    !           B) LA,LO  "CLIP" QUI CONTIENT LES LA, LO DE LA GRILLE
    !              D'ANALYSE (GRILLE SUR LAQUELLE L'ANALYSE SERA PRODUITE).
    !           C) LA,LO  "TARGET" QUI CONTIENT LES LA, LO DE LA GRILLE
    !              GAUSSIENNE DE SORTIE (NORMALEMENT EGAL A LA GRILLE
    !              D'ENTREE DES CHAMPS D'ESSAI).
    !           LE PROGRAMME PREPARE AUSSI UN CHAMP "NI", "CLIP" QUI
    !           CONTIENT LE NOMBRE DE POINT A ANALYSER SUR CHAQUE CERCLE
    !           DE LATITUDE DE LA GRILLE D'ANALYSE DEFINIE PAR "LA",
    !           "LO", "CLIP".
    !           EN PLUS, LE PROGRAMME PERMET DE FAIRE UN FILTRE SPECTRAL
    !           SI ON LE DESIRE POUR CHAQUE CHAMP D'ENTREE HEMISPHERIQUE
    !           SEULEMENT. LA TRUNCATURE SPECTRAL EST OPTIONNELLE.
    !                     TRUNC = T ---> TRUNCATURE TRIANGULAIRE
    !                                    (DETERMINEE PAR LES DIMENSIONS
    !                                    DE LA GRILLE).
    !                     TRUNC = R ---> TRUNCATURE RHOMBOIDALE
    !                                    (POUR L'INSTANT FIXEE A IR = 31
    !                                    ET S'APPLIQUE A UNE GRILLE 96 X 32)
    !         - CETTE PARTIE DU PROGRAMME EST BASEE SUR LE PROGRAMME SPECFIL
    !           ECRIT PAR D. SHANTZ.
    !         - LES NIVEAUX FILTRES SONT LES NIVEAUX "LV" DU FICHIER DE
    !           STATISTIQUES.
    !           LES FACTEURS DE FILTRE SONT AUSSI LUS DU FICHIER DE
    !           STATISTIQUES.
    !         - REV. 1.5
    !           A) LA-LO DE LA GRILLE DES CHAMPS D'ESSAI "Z", "U" OU "N" (TRIAL)
    !           B) LA-LO DE LA GRILLE DE TRAVAIL (CLIP) DOIT ETRE LA MEME
    !              QUE CELLE DU TRIAL
    !           C) LA-LO DE LA GRILLE DE SORTIE (TARGET) DOIT ETRE LA MEME
    !              QUE LES GRILLES ENTREE ET TRAVAIL.
    !         - REVISED BY B. BRASNETT MAR. 96
    !           WRITE LIST OF WORKING GRID LATS AND LONGS TO A FORTRAN
    !           UNFORMATTED SEQUENTIAL FILE INSTEAD OF AMTRIL. THIS ALLOWS
    !           GLOBAL GRIDS OF MORE THAN 65536 POINTS

    implicit none

    !Arguments:
    character(len=*), intent(in) :: trial            ! FICHIER DU CHAMP D'ESSAI
    character(len=*), intent(in) :: filteredTrial    ! FICHIER DU CCHAMP D'ESSAI FILTRE
    character(len=*), intent(in) :: screenCovariance ! input statistics file
    character(len=*), intent(in) :: wrkgridef
    character(len=*), intent(in) :: targetGrid       ! GRILLE DE SORTIE
    character(len=4), intent(in) :: analvar ! Liste des variables qui sont analysees
    integer,          intent(in) :: nhr ! NUMBER OF HOURS BETWEEN SUCCESSIVE UPDATES OF SNOW ANAL
    integer,          intent(in) :: latlonTargetGrid ! LAT-LON OF THE TARGET GRID - LATTAR
    logical,          intent(in) :: qfilter ! FILTRE SPECTRAL
    logical,          intent(in) :: clip ! GRILLE DE TRAVAIL REDUITE

    ! Constants:
    integer, parameter :: NPACK = -32
    integer, parameter :: NTRUNC = 2
    integer, parameter :: NPACFLD = -16
    integer, parameter :: NKNIV = 1
    logical, parameter :: qhum = .true.

    !Locals:
    !INTEGER, allocatable :: ISIE(:),ISFA(:),IFLD(:),ICLIP(:),WRK(:)
    !INTEGER, allocatable :: FSTWRK(:),ILA(:),ILO(:),IREGWK(:),IREG2(:),IXX(:),IYY(:)
    !REAL,    allocatable :: WFLD(:),IFLD2(:)
    INTEGER, allocatable :: ISIE(:),ICLIP(:),IWRK(:)
    REAL,    allocatable :: ILA(:),ILO(:),WFLD(:),IFLD2(:),FSTWRK(:),WRK(:),ISFA(:),IFLD(:)
    REAL,    allocatable :: IREGWK(:),IREG2(:),IXX(:),IYY(:)
    INTEGER NLATG
    INTEGER ILG,KHEM,ILATH,NONDES
    INTEGER LEVMB(MAXLEV)
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,NBITS,LNG,NLEV,SWA,UBC
    INTEGER IER,IG1X,IGX2,IGX3,IGX4,IHOUR,NIX,IREC,ISTAT,IT
    INTEGER ITIME,IUTRL,IUCOV,IUTARG,IVALID,IXX2,LEVX
    INTEGER DATE,DEET,IG1,IG2,IG3,IG4,IP1,IP2,IP3,IUGRID
    INTEGER NI,NJ,NK,NKX,NJX,NOUT,NX,NY,DIM
    INTEGER NPAS,EXPONT,INDXFA,LONTAR,ILTARH
    INTEGER INX,LATTAR
    REAL    DLA0,DLO0
    LOGICAL QFILT,QGG,QHEM,QPN,QREG,QUA,QTM,QSD,QUV,QPR,QTS,QDM
    LOGICAL CASNZ,CASU,QHR,QTD,QBIAS,QTT2M,QSSS
    CHARACTER(len=12) :: CETIK,CETIKV
    CHARACTER(len=1)  :: CGRTYP,CGTYP,CTYPV,CTYPVTR,CTYPBAK
    CHARACTER(len=4)  :: CNOMV
    CHARACTER(len=4)  :: CNOMVAR(sfcoa_ITEMS)

    CNOMVAR = (/ 'UU', 'VV', 'GZ', 'TT', 'ES' /)
    CTYPV   = 'A'
    CGRTYP  = 'G'
    CTYPVTR = 'P'
    LATTAR = latlonTargetGrid
    QFILT = qfilter

    !___GATHER PARAMETERS AND OPEN FILES
    iutrl = 0
    IER = FNOM(IUTRL,trial,'RND+R/O',0)
    iutarg = 0
    IER = FNOM(IUTARG,filteredTrial,'RND+APPEND',0)
    iucov = 0
    IER = FNOM(IUCOV,screenCovariance,'RND+R/O',0)

    IER = FSTOUV (IUTRL,'RND')
    IER = FSTOUV (IUTARG,'RND')
    IER = FSTOUV (IUCOV,'RND')
    iugrid = 73
    OPEN(UNIT=IUGRID,FILE=wrkgridef,ACCESS='SEQUENTIAL', &
         STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)

    QTM = .FALSE.
    QUA = .FALSE.
    QPN = .FALSE.
    QSD = .FALSE.
    QUV = .FALSE.
    QPR = .FALSE.
    QTS = .FALSE.
    QDM = .FALSE.
    QHR = .FALSE.
    QTD = .FALSE.
    QTT2M = .FALSE.
    QSSS = .FALSE.
    QBIAS = .FALSE.
    IF (analvar .EQ. 'UA') THEN
      QUA = .TRUE.
    ELSE
      IF (analvar .EQ. 'PN') THEN
        QPN = .TRUE.
      ELSE
        IF (analvar .EQ. 'TM') THEN
          QTM = .TRUE.
          CNOMVAR(4) = 'TM'
        ELSE
          IF (analvar .EQ. 'SD') THEN
            QSD = .TRUE.
            CNOMVAR(ITEMH) = 'SD'
          ELSE
            IF (analvar .EQ. 'UV') THEN
              QUV = .TRUE.
              CNOMVAR(ITEMH) = 'UV'
            ELSE
              IF (analvar .EQ. 'PR') THEN
                QPR = .TRUE.
                CNOMVAR(ITEMH) = 'PR'
              ELSE
                IF (analvar .EQ. 'TS') THEN
                  QTS = .TRUE.
                  CNOMVAR(4) = 'TT'
                ELSE
                  IF (analvar .EQ. 'DM') THEN
                    QDM = .TRUE.
                    CNOMVAR(ITEMH) = 'DM'
                  ELSE
                    IF (analvar .EQ. 'HR') THEN
                      QHR = .TRUE.
                      CNOMVAR(ITEMH) = 'HR'
                    ELSE
                      IF (analvar .EQ. 'BIAS') THEN
                        QBIAS = .TRUE.
                        CNOMVAR(4) = 'BIAS'
                      ELSE
                        IF (analvar .EQ. 'TD') THEN
                          QTD = .TRUE.
                          CNOMVAR(ITEMH) = 'TD'
                        ELSE
                          IF (analvar .EQ. 'TT2M') THEN
                            QTT2M = .TRUE.
                            CNOMVAR(ITEMT) = 'TT'
                            CNOMVAR(ITEMH) = 'TD'
                          ELSE
                            IF (analvar .EQ. 'SSSA') THEN
                              QSSS = .TRUE.
                              CNOMVAR(ITEMT) = 'SSSA'
                            ELSE
                              CALL SENDMSG('OA','APPLICATION NON VALIDE',1)
                              IER = FSTFRM (IUTRL)
                              IER = FSTFRM (IUTARG)
                              CLOSE(IUGRID)
                              call rti_abort('sfcoa_oaprgg: analvar ' // trim(analvar) // ' MUST BE UA,PN,TM,PR,DM,SD,TS,HR,TD,TT2M,SSSA OR BIAS')
                            ENDIF
                          ENDIF
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDIF

10  CONTINUE

    !_____REGARDE SI CE SONT DES ANALYSES
    DO IT = 1,sfcoa_ITEMS
      IREC = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,0,-1,CTYPV,CNOMVAR(IT))
      IF (IREC.GE.0) GO TO 40
    end DO

    !_____REGARDE SI CE SONT DES PREVISIONS
    DO IT = 1,sfcoa_ITEMS
      IREC = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,NHR,-1,CTYPVTR,CNOMVAR(IT))
      IF (IREC.GE.0) GO TO 40
    end DO

    !_____FICHIER VIDE, ON TERMINE
    IER = FSTFRM (IUTRL)
    IER = FSTFRM (IUTARG)
    CLOSE(IUGRID)
    call rti_abort('sfcoa_oaprgg: WARNING, NO FIELDS FOUND OF CORRECT TYPE AND VALID TIME, PROGRAM ABORTS.')

40  CONTINUE

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NIX,NJX,NKX,NBITS,DTYP, &
                 LEVX,IHOUR,IXX2,CTYPV,CNOMV,CETIK,CGRTYP,IG1X, &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)

    !_____VA CHERCHER LA LISTE DE NIVEAUX EN SE SERVANT DE ETIK, 'K', 'LV'
    IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','LV')
    IF (IREC .LT. 0) THEN
      CALL SENDMSG('OA','OAPRGG-CHAMP DESIRE NON DISPONIBLE',1)
      IER = FSTFRM (IUTRL)
      IER = FSTFRM (IUTARG)
      CLOSE(IUGRID)
      call rti_abort('sfcoa_oaprgg: ETIK-K-LV')
    ENDIF

    IREC = FSTLIR(LEVMB,IUCOV,NLEV,NJ,NK,-1,' ',-1,-1,-1,'K','LV')
    !IF(NKNIV.EQ.0) NKNIV=NLEV

    !_____EMBRANCHEMENT REGIONAL OU HEMISPHERIQUE
    IF (CGRTYP .EQ. 'G' .OR. CGRTYP .EQ. 'B') THEN
      QHEM = .TRUE.
      QREG = .FALSE.
    ELSE IF(CGRTYP.EQ.'N' .OR. CGRTYP.EQ.'Z' .OR. CGRTYP .EQ. 'U') THEN
      QHEM = .FALSE.
      QREG = .TRUE.
    ELSE
      IER = FSTFRM (IUTRL)
      IER = FSTFRM (IUTARG)
      CLOSE(IUGRID)
      call rti_abort('sfcoa_oaprgg: ATTENTION - LONGITUDE MANQUANTE SUR LE tape 4')
    ENDIF

    IF (QHEM) THEN     !  CAS HEMISPHERIQUE OU GLOBAL A L'ENTREE
      KHEM = IG1X
      IF (KHEM.EQ.0) THEN
        NLATG = NJX
        ILATH = NJX/2
        DLA0 = 180./real(NJX-1)
        DLO0 = 360./real(NIX-1)
      ELSE
        NLATG = NJX*2
        ILATH = NJX
      ENDIF

      !_______TROUVE LA SORTE DE GRILLE DESIREE
      QGG = FSTINF(IUTARG,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA').LT.0 .OR. &
            FSTINF(IUTARG,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LO').LT.0

      !_______DEFINE GAUSSIAN GRIDS
      allocate(IFLD(NIX*NJX*2*NKNIV))
      IF (QPN) allocate(IFLD2(NIX*NLATG*3))
      IF (QTM .OR. QSD .OR. QUV .OR. QPR .OR. QTS .OR. QBIAS .OR. QSSS) then
        allocate(IFLD2(NIX*NLATG*2))
      end IF
      allocate(FSTWRK(NIX*NLATG+200))
      allocate(WRK(3*NLATG))

      !_______COMPUTE LATITUDES AND LONGITUDES (GLOBAL)
      IF (CGRTYP .EQ. 'G') THEN
        CALL GRGG(IFLD2,IFLD2(1+NIX*NLATG),NIX,NLATG,WRK,0)
      ELSE
        CALL GRLL(IFLD2,IFLD2(1+NIX*NLATG),NIX,NLATG,-90.,0.,DLA0,DLO0)
      ENDIF

      IER = FSTECR(IFLD2,FSTWRK,NPACK,IUTARG,0,0,0,NIX,           &
                   NLATG,1,0,0,0,'C','LA','TRIAL',CGRTYP,0,0,0,0, &
                   1,.TRUE.)
      IER = FSTECR(IFLD2(1+NIX*NLATG),FSTWRK,NPACK,                 &
                   IUTARG,0,0,0,NIX,NLATG,1,0,0,0,'C','LO','TRIAL', &
                   CGRTYP,0,0,0,0,1,.TRUE.)

      IF (QGG) THEN
        IF (CGRTYP .EQ. 'B') THEN
          IF(LATTAR .EQ. 0) LATTAR = NLATG
          LONTAR= 2*(LATTAR-1) + 1
          ILTARH = LATTAR/2
          allocate(WFLD(2*(NIX/2 + 1)*(NIX/2 + 1)))
          allocate(ICLIP(NLATG))
          CALL BLALO(IUTARG,LATTAR,LONTAR,KHEM,ISTAT,       &
                     ICLIP,CLIP,TARGETGRID,IFLD2,WFLD,IWRK, &
                     FSTWRK,NPACK,DLA0,DLO0,IUGRID)
          deallocate(WFLD)
          deallocate(ICLIP)
          IF (ISTAT .EQ. 0) THEN
            IER = FSTFRM (IUTRL)
            IER = FSTFRM (IUTARG)
            CLOSE(IUGRID)
            call rti_abort('sfcoa_oaprgg: ABORT')
          ENDIF
        ENDIF

        IF (CGRTYP .EQ. 'G') THEN

          !___________ON APPELLE GGLALO AVEC LES PARAMETRES DE LA GRILLE TARGET
          !                        (LONTAR ET LATTAR)
          !           SI LATTAR .EQ. ZERO, LATTAR EST EGAL AU NOMBRE DE LATITUDE GLOBAL
          !           DE LA GRILLE DU CHAMP D'ESSAI

          IF(LATTAR .EQ. 0) LATTAR = NLATG

          LONTAR= 2*LATTAR
          ILTARH = LATTAR/2
          allocate(WFLD(2*(NIX/2 + 1)*(NIX/2 + 1)))
          allocate(ICLIP(NLATG))
          allocate(IWRK(LONTAR))
          CALL GGLALO(IUTARG,LATTAR,ILTARH,LONTAR,KHEM,ISTAT,    &
                      ICLIP,CLIP,TARGETGRID,WRK,IFLD2,WFLD,IWRK, &
                      FSTWRK,NPACK,IUGRID)
          deallocate(WFLD)
          deallocate(ICLIP)
          IF (ISTAT .EQ. 0) THEN
            IER = FSTFRM (IUTRL)
            IER = FSTFRM (IUTARG)
            CLOSE(IUGRID)
            call rti_abort('sfcoa_oaprgg: ABORT')
          ENDIF
        ENDIF
      ELSE           ! ENTREE GAUSSIENNE, TRAVAIL ET SORTIE REGIONALE
        CALL RRLALO(IUTARG,IFLD2,NIX,NLATG,ISTAT,FSTWRK)
        IF(ISTAT .EQ. 0) THEN
          IER = FSTFRM (IUTRL)
          IER = FSTFRM (IUTARG)
          CLOSE(IUGRID)
          call rti_abort('sfcoa_oaprgg: ABORT')
        ENDIF
      ENDIF

      !_______LIRE LES FACTEURS DU FICHIER DE STATISTIQUES
      IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','FA')
      allocate(ISFA(NI*NJ*NK))
      IREC = FSTINF(IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','IE')
      allocate(ISIE(NI*NJ*NK))
      IF (QFILT) THEN
        IREC = FSTLIR(ISFA,IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','FA')
        IREC = FSTLIR(ISIE,IUCOV,NI,NJ,NK,-1,' ',-1,-1,-1,'K','IE')
        ILG = NIX
        NONDES = -1
        WRITE (6,620) ITIME,NIX,NJX,IHOUR,CTYPV,CETIK
      ENDIF

      !_______IF (QFILT) FILTER TRIAL FIELDS.  ALSO IF TRIAL FIELDS ARE
      !       HEMISPHERIC, EXPAND TO GLOBAL USING SYMMETRIE AND
      !       ANTISYMMETRIE PROPERTIES.

      IF (QPN) CALL PREPNGG(IFLD,ISFA,ISIE,IUTRL,                    &
                            IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK, &
                            NHR,NPACK,CNOMVAR,CTYPV,LEVMB,QFILT,     &
                            FSTWRK,NONDES,NTRUNC)

      IF (QTM) THEN
        INDXFA = 1 + (2*NLEV)
        EXPONT = ISIE(1 + 2*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,              &
                     IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR, &
                     NPACK,CTYPV,LEVMB,QFILT,'TM  ','TM  ',       &
                     FSTWRK,NONDES,NTRUNC,0)
      ENDIF
      IF (QSSS) THEN
        INDXFA = 1 + (2*NLEV)
        EXPONT = ISIE(1 + 2*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,              &
             IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR, &
             NPACK,CTYPV,LEVMB,QFILT,'SSSA','SSSA',       &
             FSTWRK,NONDES,NTRUNC,0)
      ENDIF
      IF (QBIAS) THEN
        INDXFA = 1 + (2*NLEV)
        EXPONT = ISIE(1 + 2*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,              &
             IUTARG,NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR, &
             NPACK,CTYPV,LEVMB,QFILT,'BIAS','BIAS',       &
             FSTWRK,NONDES,NTRUNC,0)
      ENDIF
      IF (QSD) THEN
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'SD  ','SD  ',FSTWRK,NONDES, &
             NTRUNC,0)
      ENDIF
      IF (QDM) THEN
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'DM  ','DM  ',FSTWRK,NONDES, &
             NTRUNC,0)
      ENDIF
      IF (QHR) THEN
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        IP1 = 12000
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'HR  ','HR  ',FSTWRK,NONDES, &
             NTRUNC,IP1)
      ENDIF
      IF (QTD) THEN
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        IP1 = 12000
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'TD  ','TD  ',FSTWRK,NONDES, &
             NTRUNC,IP1)
      ENDIF
      IF (QTT2M) THEN
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        IP1 = 12000
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'TD  ','TD  ',FSTWRK,NONDES, &
             NTRUNC,IP1)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'TT  ','TT2M',FSTWRK,NONDES, &
             NTRUNC,IP1)
      ENDIF
      IF (QUV) THEN
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'UV  ','UV  ',FSTWRK,NONDES, &
             NTRUNC,0)
        INDXFA = 1 + (ITEMZ - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMZ - 2)*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'OP  ','OP  ',FSTWRK,NONDES, &
             NTRUNC,0)
      ENDIF
      IF (QPR) THEN
        QFILT = .FALSE.
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'PR  ','PR  ',FSTWRK,NONDES, &
             NTRUNC,0)
      ENDIF
      IF (QTS) THEN
        QFILT = .FALSE.
        INDXFA = 1 + (ITEMH - 2)*NLEV
        EXPONT = ISIE(1 + (ITEMH - 2)*NLEV)
        IP1 = 12000
        CALL PREUNGG(IFLD,ISFA(INDXFA),EXPONT,IUTRL,IUTARG,         &
             NIX,NLATG,NLEV,ISTAT,ILATH,CETIK,NHR,NPACK,    &
             CTYPV,LEVMB,QFILT,'TT  ','TS  ',FSTWRK,NONDES, &
             NTRUNC,IP1)
      ENDIF
      IF (ISTAT .EQ. 0) THEN
        IER = FSTFRM (IUTRL)
        IER = FSTFRM (IUTARG)
        CLOSE(IUGRID)
        call rti_abort('sfcoa_oaprgg: ABORT')
      ENDIF
      IF(QFILT) THEN
        deallocate(ISFA)
        deallocate(ISIE)
      ENDIF
      deallocate(IFLD2)
      deallocate(WRK)
      deallocate(IFLD)
      deallocate(FSTWRK)
    ELSE     ! CAS REGIONAL BRANCHE ENTREE / TRAVAIL SORTIE REGIONALE
      CASNZ=      FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^^').GE.0  &
           .OR. FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','>>').GE.0
      IREC = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','LA')
      CASU = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^>') .GE.0
      IF(CASNZ) THEN
        IREC = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','>>')
        IREC = FSTINF(IUTRL,INX,NY,NK,-1,' ',-1,-1,-1,' ','^^')
        CTYPBAK = CTYPV
        DIM = NX*NY*NK
        allocate(ILA(DIM))
        allocate(ILO(DIM))
        allocate(IREGWK(DIM+200))
        allocate(IREG2(DIM+200))
        allocate(IXX(NX))
        allocate(IYY(NY))
        IF (QPR) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                              NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                              LEVMB,IREGWK,'PR  ')
        IF (QTD) THEN
          CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                       NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                       LEVMB,IREGWK,'TD  ')
          CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                       NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                       LEVMB,IREGWK,'TT2M')
        ENDIF
        IF (QTT2M) THEN
          CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                       NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                       LEVMB,IREGWK,'TD  ')
          CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                       NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                       LEVMB,IREGWK,'TT2M')
        ENDIF
        IF (QTM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                              NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                              LEVMB,IREGWK,'TM  ')
        IF (QTS) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                              NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                              LEVMB,IREGWK,'TS  ')
        IF (QSD) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                              NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                              LEVMB,IREGWK,'SD  ')
        IF (QDM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                              NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                              LEVMB,IREGWK,'DM  ')
        IF (QHR) CALL PREHRRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NX,NY, &
                              NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                              LEVMB,IREGWK)
        !
        IF (QPN) CALL PREPNRG(ILA,IUTRL,IUTARG,NX,NY,NLEV,ISTAT,       &
                              CETIK,NHR,NPACK,CTYPBAK,LEVMB,IREGWK)
        IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^^')
        IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
                      IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
                      IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        PRINT*,' NBITS ',NBITS
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRIAL',   &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL', &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TARGET',  &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,                           &
             ' ',-1,-1,-1,' ','>>')
        IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
             IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
             IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        PRINT*,' NBITS ',NBITS
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRIAL',   &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL', &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TARGET',  &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      ELSEIF (CASU) THEN
        IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA')
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('OAPRGG','FIELD LA NOT AVAILABLE',1)
          IER = FSTFRM (IUTRL)
          IER = FSTFRM (IUTARG)
          CLOSE(IUGRID)
          call rti_abort('sfcoa_oaprgg: NO LA FIELD FOUND. ABORTING.')
        ELSE
          DIM = NI*NJ*NK
          allocate(ILA(DIM))
          allocate(ILO(DIM))
          IREC = FSTINF(IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^>')
          DIM = NX*NY*NK
          CTYPBAK = CTYPV
          allocate(IREGWK(DIM+200))
          allocate(IREG2(DIM+200))
          allocate(IXX(DIM))
          allocate(IYY(DIM))
          IF (QPR) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ, &
               NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
               LEVMB,IREGWK,'PR  ')
          IF (QTD) THEN
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,        &
                 NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                 LEVMB,IREGWK,'TD  ')
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,        &
                 NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                 LEVMB,IREGWK,'TT2M')
          ENDIF
          IF (QTT2M) THEN
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,        &
                 NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                 LEVMB,IREGWK,'TD  ')
            CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ,        &
                 NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
                 LEVMB,IREGWK,'TT2M')
          ENDIF
          IF (QTM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ, &
               NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
               LEVMB,IREGWK,'TM  ')
          IF (QTS) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ, &
               NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
               LEVMB,IREGWK,'TS  ')
          IF (QSD) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ, &
               NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
               LEVMB,IREGWK,'SD  ')
          IF (QDM) CALL PREUNRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ, &
               NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
               LEVMB,IREGWK,'DM  ')
          IF (QHR) CALL PREHRRG(ILA,IREG2,IXX,IYY,IUTRL,IUTARG,NI,NJ, &
               NLEV,ISTAT,CETIK,NHR,NPACK,CTYPBAK,   &
               LEVMB,IREGWK)
          !
          IF (QPN) CALL PREPNRG(ILA,IUTRL,IUTARG,NI,NJ,NLEV,ISTAT,       &
               CETIK,NHR,NPACK,CTYPBAK,LEVMB,IREGWK)
          IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','^>')
          IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
               IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
               IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          PRINT*,' NBITS ',NBITS
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
               NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRIAL',   &
               CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
               NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL', &
               CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
               NPAS,NX,NY,NK,IP1,IP2,IP3,CTYPV,CNOMV,'TARGET',  &
               CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        ENDIF
      ELSE
        IER = FSTFRM (IUTRL)
        IER = FSTFRM (IUTARG)
        CLOSE(IUGRID)
        call rti_abort('sfcoa_oaprgg: ABORT: LES RECORDS >> ET ^^ OU ^> MANQUENT ')
      ENDIF
      IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','LA')
      IF (IREC.GE.0) THEN
        IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
             IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
             IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        PRINT*,' NBITS ',NBITS
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRIAL',     &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',   &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TARGET',    &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      ELSE
        IER = FSTFRM (IUTRL)
        IER = FSTFRM (IUTARG)
        CLOSE(IUGRID)
        call rti_abort('sfcoa_oaprgg: ABORT: LES RECORDS LA ET/OU LP SONT MANQUANTs ')
      ENDIF
      IREC = FSTLIR(ILO,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','LO')
      IF (IREC.GE.0) THEN
        IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
             IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
             IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        PRINT*,' NBITS ',NBITS
        IER = FSTECR (ILO,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRIAL',     &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILO,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',   &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR (ILO,IREGWK,-NBITS,IUTARG,DATE,DEET,              &
             NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TARGET',    &
             CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      ELSE
        IER = FSTFRM (IUTRL)
        IER = FSTFRM (IUTARG)
        CLOSE(IUGRID)
        call rti_abort('sfcoa_oaprgg: ABORT: LES RECORDS LA ET/OU LP SONT MANQUANTs ')
      ENDIF
      allocate(ICLIP(NX))
      CALL WRTLALO(ILA,ILO,NX,NY,ICLIP,IUGRID,CGTYP)

      !        IREC = FSTLIR(ILA,IUTRL,NX,NY,NK,-1,' ',-1,-1,-1,' ','2G')
      !        IF (IREC.GE.0) THEN
      !          IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,
      !     1                  IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,
      !     2                  IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      !	  PRINT*,' NBITS ',NBITS
      !          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,
      !     1                  NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRIAL',
      !     2                  CGTYP,IG1,IG2,IG3,IG4,DTYP,.TRUE.)
      !          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,
      !     1                  NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',
      !     2                  CGTYP,IG1,IG2,IG3,IG4,DTYP,.TRUE.)
      !          IER = FSTECR (ILA,IREGWK,-NBITS,IUTARG,DATE,DEET,
      !     1                  NPAS,NX,NY,NK,IP1,IP2,IP3,'C',CNOMV,'TARGET',
      !     2                  CGTYP,IG1,IG2,IG3,IG4,DTYP,.TRUE.)
      !        ELSE
      !          WRITE(6,*)'LE RECORD 2G EST MANQUANT'
      !          CSTATUS = 'ABORT'
      !          GO TO 500
      !        ENDIF

      deallocate(IREGWK)
      deallocate(ICLIP)
      deallocate(ILA)
      deallocate(ILO)
    ENDIF

500 CONTINUE
    IER = FSTFRM (IUTRL)
    IER = FSTFRM (IUTARG)
    CLOSE(IUGRID)

    NOUT = FSTNBR (IUTARG)
    WRITE (6,650) NOUT

610 FORMAT (' WARNING, NO FIELDS FOUND OF CORRECT TYPE AND VALID TIME, PROGRAM ABORTS.')
611 FORMAT(' ATTENTION - LATITUDE MANQUANTE SUR LE tape4 ')
612 FORMAT(' ATTENTION - LONGITUDE MANQUANTE SUR LE tape 4 ')
613 FORMAT(' ATTENTION - TYPE DE GRILLE INCONNU ')
620 FORMAT (' FILTER FILE FOR DATE  ',I10.9,' DIMENSIONS ',2I5, &
         ' FORECAST LENGTH ',I4,' FILE TYPE ',3X,A1,3X,A10)
650 FORMAT (' THERE ARE ',I4,' RECORDS ON THE OUTPUT FILE.')

  end subroutine sfcoa_oaprgg

  !--------------------------------------------------------------------------
  ! gglalo (private)
  !--------------------------------------------------------------------------
  subroutine gglalo(IUOUT,NLATG,ILATH,ILG,IG1,ISTAT, &
                    NITRAV,CLIP,TARGETGRID,DDUM1,FLD,BUFR,BUFI, &
                    FSTWRK,NPACK,IUGRID)
    !
    !:Purpose: DEFINIT DEUX CHAMPS DE LAT ET LON QUI CORRESPONDENT A LA
    !           LOCATION GEOGRAPHIQUE DE POINTS DE :
    !             1. "TRAVAIL"   - GRILLE DE TRAVAIL
    !             2. "TARGET" - GRILLE GAUSSIENNE DE SORTIE POUR L'ANALYSE
    !                           FINALE
    !           STORE DANS NITRAV LE NOMBRE DE POINTS PAR CERCLE DE LATITUDE
    !           DE LA GRILLE "TRAVAIL"
    !

    implicit none

    !Arguments:
    integer, intent(in) :: IG1 ! TYPE DE GRILLE (IG1=1-H.N., IG1=2-H.S., IG1=0-GLOBALE)
    integer, intent(in) :: ILG ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    integer, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    integer, intent(in) :: IUOUT ! NO. DU FICHIER DE SORTIE
    integer, intent(in) :: NLATG ! NOMBRE DE LATITUDE GLOBALE
    integer, intent(in) :: ILATH ! NOMBRE DE LATITUDE HEMISPHERIQUE
    integer, intent(in) :: NPACK ! FACTEUR DE COMPRESSION
    integer, intent(in) :: IUGRID
    integer, intent(out) :: NITRAV(NLATG) ! VECTEUR CONTENANT LE NOMBRE DE POINTS SUR CHAQUE CERCLE DE LATITUDE DE LA GRILLE D'ANALYSE
    integer, intent(out) :: BUFI(ILG)
    REAL,    intent(out) :: FLD(ILG,NLATG,2) ! VECTEUR DE TRAVAIL POUR LAT, LONG
    REAL,    intent(out) :: DDUM1(NLATG) ! VECTEUR DE TRAVAIL POUR S.S. GRGG
    REAL,    intent(out) :: BUFR((ILG/2 +1)*(ILG/2 +1))
    REAL,    intent(out) :: FSTWRK(ILG,NLATG)
    logical, intent(in) :: CLIP ! CLE POUR DEFINIR LAT LON DE LA GRILLE D'ANALYSE DE TRAVAIL
    CHARACTER(len=8), intent(in) :: TARGETGRID ! CLE POUR DEFINIR LAT-LON DE LA GRILLE D'ANALYSE FINALE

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

    !Constants:
    real, parameter :: tol = 0.0002

    !Locals:
    INTEGER IER,I,J,INDEX,NIMIN,NITRL,NJMIN,NJTRL,RDCDIM
    INTEGER IG1TAR,IG2TAR,IG3TAR,IG4TAR,DIM
    CHARACTER(len=1) :: CGRTTAR
    LOGICAL QTABLE

    !_____COMPUTES LIMITS OF TRIAL AND TARGET
    NITRL = ILG
    NJTRL = NLATG
    CGRTTAR = 'G'

    IF (IG1.EQ.0 .AND. TARGETGRID.EQ.'GLOBAL') THEN
      NIMIN = ILG
      NJMIN = NLATG
      IG1TAR = 0
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
    ELSE IF (IG1.EQ.0 .AND. TARGETGRID.EQ.'NORD') THEN
      NIMIN = ILG
      NJMIN = ILATH
      IG1TAR = 1
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
    ELSE IF (IG1.EQ.1 .AND. TARGETGRID.EQ. 'NORD')THEN
      NIMIN=ILG
      NJMIN=ILATH
      IG1TAR = 1
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
    ELSE IF (IG1.EQ.0 .AND. TARGETGRID.EQ.'SUD') THEN
      NIMIN = ILG
      NJMIN = ILATH
      IG1TAR = 2
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
    ELSE IF (IG1.EQ.2 .AND. TARGETGRID.EQ.'SUD') THEN
      NIMIN = ILG
      NJMIN = ILATH
      IG1TAR = 2
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
    ELSE
      WRITE(6,*) ' GGLALO- IG1 OU CLE *TARGET* NON VALIDE',IG1,TARGETGRID
      ISTAT = 0
      CALL SENDMSG('OA','GGLALO- IG1-OU CLE *TARGET* NON VALIDE',1)
      RETURN
    ENDIF
!
    CALL GRGG(FLD(:,:,1),FLD(:,:,2),NIMIN,NJMIN,DDUM1,IG1TAR)
    IER =FSTECR(FLD(:,:,1),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN, &
                1,0,0,0,'C','LA','TARGET',CGRTTAR,IG1TAR,IG2TAR, &
                IG3TAR,IG4TAR,1,.TRUE.)
    IER =FSTECR(FLD(:,:,2),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN, &
                1,0,0,0,'C','LO','TARGET',CGRTTAR,IG1TAR,IG2TAR, &
                IG3TAR,IG4TAR,1,.TRUE.)
!
    IF (CLIP) THEN
      QTABLE = .TRUE.
      CALL RDCDGG(FLD(:,:,1),FLD(:,:,2),NIMIN,NJMIN,QTABLE,DDUM1, &
                  NITRAV,IG1TAR,TOL,RDCDIM,BUFR,BUFI)
      IF ((RDCDIM/2)*2 .NE. RDCDIM) THEN
        WRITE(6,*)' GGLALO. RDCDIM IMPAIR ',RDCDIM
        ISTAT = 0
        CALL SENDMSG('OA',' GGLALO- RDCDIM NON VALIDE',1)
        RETURN
      ELSE
        WRITE(IUGRID) CGRTTAR
        WRITE(IUGRID) NJMIN
        WRITE(IUGRID) NITRAV
        WRITE(IUGRID) RDCDIM
        DO INDEX=1,RDCDIM
          I = mod(INDEX-1,ILG) + 1
          J = (INDEX-1)/ILG + 1
          FSTWRK(I,J) = FLD(I,J,1)
        end DO
        WRITE(IUGRID) FSTWRK
        DO INDEX=1,RDCDIM
          I = mod(INDEX-1,ILG) + 1
          J = (INDEX-1)/ILG + 1
          FSTWRK(I,J) = FLD(I,J,2)
        end DO
        WRITE(IUGRID) FSTWRK
      ENDIF
    else
      WRITE(IUGRID) CGRTTAR
      WRITE(IUGRID) NJMIN
!
      DO J=1,NJMIN
        NITRAV(J) = NIMIN
      end DO
      WRITE(IUGRID) NITRAV
      DIM = NIMIN*NJMIN
      WRITE(IUGRID) DIM
      FSTWRK(1:NIMIN,1:NJMIN) = FLD(1:NIMIN,1:NJMIN,1)
      WRITE(IUGRID) FSTWRK
      FSTWRK(1:NIMIN,1:NJMIN) = FLD(1:NIMIN,1:NJMIN,2)
      WRITE(IUGRID) FSTWRK
    ENDIF

  end subroutine gglalo

  !--------------------------------------------------------------------------
  ! blalo (private)
  !--------------------------------------------------------------------------
  subroutine blalo(IUOUT,NLATG,ILG,IG1,ISTAT,            &
                   NITRAV,CLIP,TARGETGRID,FLD,BUFR,BUFI, &
                   FSTWRK,NPACK,DLA0,DLO0,IUGRID)
    !
    !:Purpose: TO DEFINE 2 SETS OF LONGITUDES AND LATITUDES THAT CORRESPOND
    !           TO THE LOCATIONS OF THE POINTS OF 2 GRIDS:
    !             1. "TRAVAIL"  - WORKING GRID (MAY BE REDUCED NEAR POLES)
    !             2. "TARGET"   - FINAL GRID ON WHICH THE ANALYSIS WILL BE
    !                             WRITTEN
    !           FOR REDUCED LAT-LONG GRID, NITRAV WILL CONTAIN THE NUMBER OF
    !           POINTS ON EACH LATITUDE CIRCLE OF THE WORKING GRID
    !
    !
    !AUTHOR B. BRASNETT, FEBRUARY 2009
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: IG1 ! TYPE DE GRILLE (IG1=1-H.N., IG1=2-H.S., IG1=0-GLOBALE)
    INTEGER, intent(in) :: ILG ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    INTEGER, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    INTEGER, intent(in) :: IUOUT ! NO. DU FICHIER DE SORTIE
    INTEGER, intent(in) :: NLATG ! NOMBRE DE LATITUDE GLOBALE
    INTEGER, intent(in) :: NPACK ! PACKING RATIO
    INTEGER, intent(in) :: IUGRID ! UNIT NUMBER OF THE GRID DEFINITION FILE
    INTEGER, intent(out) :: NITRAV(NLATG) ! VECTEUR CONTENANT LE NOMBRE DE POINTS SUR CHAQUE CERCLE DE LATITUDE DE LA GRILLE D'ANALYSE
    INTEGER, intent(out) :: BUFI(ILG) ! WORK ARRAY
    REAL,    intent(out) :: FLD(ILG-1,NLATG,2) ! WORK ARRAY
    REAL,    intent(out) :: FSTWRK(ILG,NLATG) ! WORK ARRAY
    REAL,    intent(in) :: DLA0 ! GRID SPACING IN NORTH-SOUTH DIRECTION
    REAL,    intent(in) :: DLO0 ! GRID SPACING IN EAST-WEST DIRECTION
    logical, intent(in)  :: CLIP ! CLE POUR DEFINIR LAT LON DE LA GRILLE D'ANALYSE FINALE
    CHARACTER(len=8), intent(in)  :: TARGETGRID ! CLE POUR DEFINIR LAT-LON DE LA GRILLE D'ANALYSE FINALE
    REAL,    intent(out) :: BUFR((ILG/2 +1)*(ILG/2 +1)) ! WORK ARRAY

    !Constants:
    real, parameter :: TOL = 0.0002
    !Locals:
    INTEGER IER,J,NIMIN,NITRL,NJMIN,NJTRL,RDCDIM
    INTEGER IG1TAR,IG2TAR,IG3TAR,IG4TAR,I,DIM,VECDEX,IN1,IN2
    REAL    LLLAT,LLLON
    LOGICAL QTABLE
    CHARACTER(len=1) :: CGRTTAR

    !_____COMPUTES LIMITS OF TRIAL AND TARGET

    NITRL = ILG
    NJTRL = NLATG
    CGRTTAR = 'B'

    IF (IG1.EQ.0 .AND. TARGETGRID.EQ.'GLOBAL') THEN
      NIMIN = ILG - 1
      NJMIN = NLATG
      IG1TAR = 0
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
      lllat = -90.
      lllon = 0.
    ELSE IF (IG1.EQ.0 .AND. TARGETGRID.EQ.'NORD') THEN
      NIMIN = ILG - 1
      NJMIN = (nlatg-1)/2 + 1
      IG1TAR = 1
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
      lllat = 0.
      lllon = 0.
    ELSE IF (IG1.EQ.1 .AND. TARGETGRID.EQ. 'NORD')THEN
      NIMIN=ILG - 1
      NJMIN= (nlatg-1)/2 + 1
      IG1TAR = 1
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
      lllat = 0.
      lllon = 0.
    ELSE IF (IG1.EQ.0 .AND. TARGETGRID.EQ.'SUD') THEN
      NIMIN = ILG - 1
      NJMIN = (nlatg-1)/2 + 1
      IG1TAR = 2
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
      lllat = -90.
      lllon = 0.
    ELSE IF (IG1.EQ.2 .AND. TARGETGRID.EQ.'SUD') THEN
      NIMIN = ILG - 1
      NJMIN = (nlatg-1)/2 + 1
      IG1TAR = 2
      IG2TAR = 0
      IG3TAR = 0
      IG4TAR = 0
      lllat = -90.
      lllon = 0.
    ELSE
      WRITE(6,600)IG1,TARGETGRID
600   FORMAT(' BLALO - IG1=',I3,', MUST BE 0, 1, OR 2 AND',/         &
           ' PARAMETER *TARGET*=',A8,', MUST BE GLOBAL, NORD OR SUD')
      ISTAT = 0
      CALL SENDMSG('OA','BLALO- IG1 OR PARAMETER *TARGET* NOT VALID',1)
      RETURN
    ENDIF

    CALL GRLL(FLD(1,1,1),FLD(1,1,2),NIMIN,NJMIN,LLLAT,LLLON,DLA0,DLO0)

    IER =FSTECR(FLD(1,1,1),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN, &
                1,0,0,0,'C','LA','TARGET',CGRTTAR,IG1TAR,IG2TAR, &
                IG3TAR,IG4TAR,1,.TRUE.)
    IER =FSTECR(FLD(1,1,2),FSTWRK,NPACK,IUOUT,0,0,0,NIMIN,NJMIN, &
                1,0,0,0,'C','LO','TARGET',CGRTTAR,IG1TAR,IG2TAR, &
                IG3TAR,IG4TAR,1,.TRUE.)

    IF (CLIP) THEN
      QTABLE = .TRUE.
      CALL RDCDB(FLD(1,1,1),FLD(1,1,2),NIMIN,NJMIN,LLLAT,QTABLE, &
                 NITRAV,IG1TAR,TOL,RDCDIM,BUFR,BUFI)
      WRITE(IUGRID)CGRTTAR
      WRITE(IUGRID)NJMIN
      WRITE(IUGRID) NITRAV
      WRITE(IUGRID) RDCDIM
      DO J=1,RDCDIM
        FSTWRK(J,1) = FLD(J,1,1)
      end DO
      WRITE(IUGRID)FSTWRK
      DO J=1,RDCDIM
        FSTWRK(J,1) = FLD(J,1,2)
      end DO
      WRITE(IUGRID)FSTWRK
    ELSE
      WRITE(IUGRID)CGRTTAR
      WRITE(IUGRID)NJMIN

      DO J=1,NJMIN
        NITRAV(J) = NIMIN
      end DO
      WRITE(IUGRID) NITRAV
      DIM = NIMIN*NJMIN
      WRITE(IUGRID) DIM

      !_______NOW WRITE THE LATITUDES AND LONGITUDES OF THE WORKING GRID

      DO J=1,NJMIN
        DO I=1,NIMIN
          VECDEX = (J-1)*NIMIN + I
          IN2 =  1 + (VECDEX - 1)/ILG
          IN1 = VECDEX - (IN2 -1)*ILG
          FSTWRK(IN1,IN2) = FLD(I,J,1)
        end DO
      end DO

      WRITE(IUGRID)FSTWRK

      DO J=1,NJMIN
        DO I=1,NIMIN
          VECDEX = (J-1)*NIMIN + I
          IN2 =  1 + (VECDEX - 1)/ILG
          IN1 = VECDEX - (IN2 -1)*ILG
          FSTWRK(IN1,IN2) = FLD(I,J,2)
        end DO
      end DO
      WRITE(IUGRID)FSTWRK
    ENDIF

  end subroutine blalo

  !--------------------------------------------------------------------------
  ! rdcdb (private)
  !--------------------------------------------------------------------------
  subroutine rdcdb(XLAT,XLON,NI,NJ,LLLAT,QTABLE,NITRAV,KHEM,TOLRNC,GRAND,BUFR,BUFI)
    !
    !:Purpose: STORE THE LATITUDE - LONGITUDE PAIRS OF POINTS OF A
    !          REDUCED B GRID IN ARRAYS. ALSO STORE THE NUMBER
    !          OF POINTS PER LATITUDE CIRCLE IN AN ARRAY. ELIMINATE
    !          THE GRID POINTS AT THE NORTH AND/OR SOUTH POLES
    !
    !AUTHOR    - B. BRASNETT  March 2009
    !
    implicit none

    INTEGER, intent(out) :: GRAND ! TOTAL POINTS ON THE REDUCED B GRID
    INTEGER, intent(in) :: NI ! NUMBER OF POINTS ON THE FULL B GRID LATITUDE CIRCLES MINUS 1
    INTEGER, intent(in) :: NJ ! NUMBER OF LATITUDE CIRCLES FOR THE REDUCED B GRID DESIRED (NO POINTS AT POLES)
    INTEGER, intent(in) :: KHEM ! GRID TYPE (1 IS N.H., 2 IS S.H., 0 IS GLOBAL)
    INTEGER, intent(out) :: NITRAV(NJ) ! ARRAY CONTAINING THE NUMBER OF POINTS PER LATITUDE CIRCLE ON THE REDUCED B GRID
    INTEGER, intent(out) :: BUFI(NI) ! WORK ARRAY (INTEGER) OF LENGTH NI
    REAL,    intent(in) :: TOLRNC ! TOLERANCE. WAVE AMPLITUDES GREATER THAN TOLRNC ARE RETAINED.
    REAL,    intent(in) :: LLLAT ! starting latitude of the target grid
    REAL,    intent(out) :: XLAT(NI*NJ) ! ONE DIMENSIONAL ARRAYS TO CONTAIN THE LATITUDES OF POINTS ON THE "TRAVAIL" GRID
    REAL,    intent(out) :: XLON(NI*NJ) ! ONE DIMENSIONAL ARRAYS TO CONTAIN THE LONGITUDES OF POINTS ON THE "TRAVAIL" GRID
    REAL,    intent(out) :: BUFR((NI/2 + 1)*(NI/2 +1)) ! WORK ARRAY (DOUBLE PRECISION) OF LENGTH (NI/2 + 1)*(NI/2 +1)
    LOGICAL, intent(in) :: QTABLE ! PRINTS OUT A TABLE DESCRIBING THE COMPUTATION OF THE REDUCED B GRID

    !Constants:
    real,    parameter :: PIE = ACOS(-1.0)
    real(8), parameter :: deg360 = 360.d0
    integer, parameter :: zero = 0
    real(4), parameter :: STARTLT = 60.0

    !Locals:
    INTEGER K, NMMP1
    INTEGER IR, LM, LA, IALP, L, I, M, LL
    INTEGER PTSKEPT, COUNTP
    INTEGER SUM,FULGRID, INDEX
    LOGICAL QFOUND
    REAL    RAD, SINLAT
    REAL    RATIO, LENGTH, BETWEEN
    REAL (KIND=8) :: dlon, lat

    IF (QTABLE) THEN
      WRITE(6,600) TOLRNC
600   FORMAT('1   TOLERANCE(EPSILON):',E16.4///)
      WRITE(6,610)
610   FORMAT(5X,'LATITUDE    LENGTH OF A',6X,'NUMBER OF WAVES ',5X,   &
            'NUMBER OF GRIDPOINTS ',5X,'NUMBER TO BE ',4X,'TOTAL',4X, &
            ' SEPARATION')
      WRITE(6,620)
620   FORMAT(15X,'LATITUDE CIRCLE',7X,'RETAINED',17X, 'NEEDED',17X, 'ADDED')
    ENDIF

    GRAND = 0

    IR = (NI - 1)/2
    LM = IR + 1
    IALP = (LM/2) * (LM + 2) + 1
    CALL DIMCAL(BUFI, BUFI(LM + 1), LM, LA, IR, 0, 2)

    CALL EPSIL2(BUFR, BUFI, LM, 0)
    INDEX = 0

    !_____LOOP OVER LATITUDE CIRCLES
    DO L=1, NJ
      !_______compute latitudes in double precision to minimize differences
      !       between hemispheric and global modes
      LAT = lllat + (L-1)*(deg360/NI)
      RAD = PIE*(90. - LAT)/180.
      SINLAT = SIN(PIE/2. - RAD)
      LENGTH = 40000.*COS(PIE/2. - RAD)
      IF(ABS(LAT) .GE. STARTLT) THEN
        !CALL ASLPNM2(BUFR(IALP), BUFI, LM, SINLAT, BUFR(1), zero)
        CALL ASLPNM2(BUFR, BUFI, LM, SINLAT, BUFR, zero)
        QFOUND = .FALSE.
        DO I=1, IR
          IF (.NOT. QFOUND) THEN
            M = IR - I + 1
            NMMP1 = I
            K = 0
            DO LL=1,M
              K = K + BUFI(LL)
            end DO
            K = K + NMMP1
            !            if (lat .gt. 76. .and. lat .lt. 77.)
            !     1          write(6,774)k,bufr(ialp+k-1),l
            ! 774            format('bufr(',i6,')=',e13.6,', l=',i6)
            IF (ABS(BUFR(IALP + K - 1)) .GT. TOLRNC) QFOUND = .TRUE.
          ENDIF
        end DO
      ELSE
        M = IR
      ENDIF

      PTSKEPT = 2*M + 1
      COUNTP = 0
15    IF (.NOT. PQRINT(PTSKEPT + COUNTP)) THEN
        COUNTP = COUNTP + 1
        GO TO 15
      ENDIF
      IF (ABS(LAT) .GT. 89.99) THEN
        COUNTP = 0
        PTSKEPT = 1
      ENDIF
      SUM = PTSKEPT + COUNTP
      GRAND = GRAND + SUM
      IF (QTABLE) THEN
        BETWEEN = LENGTH/SUM
        WRITE(6,640) LAT, LENGTH, M, PTSKEPT, COUNTP, SUM, BETWEEN
640     FORMAT( 6X, F6.2, 7X, F6.0, 14X, I3, 21X, I4, 20X, I2, 10X, I4, 9X, F5.1)
      ENDIF
      !
      NITRAV(L) = PTSKEPT + COUNTP
      DLON = deg360/NITRAV(L)
      DO I=1, NITRAV(L)
        XLAT(INDEX + I) = LAT
        XLON(INDEX + I) = (I - 1)*DLON
      end DO
      INDEX = INDEX + NITRAV(L)
    end DO

    IF (QTABLE) THEN
      WRITE(6,650)
650   FORMAT(98X,'====')
      FULGRID = LM*2*NJ
      IF (KHEM .NE. 0) THEN
        WRITE(6,660) GRAND
660     FORMAT(66X,'TOTAL OVER ENTIRE HEMISPHERE:',I7)
        WRITE(6,670) FULGRID
670     FORMAT(///' NUMBER OF POINTS ON STANDARD HEMISPHERIC ','B GRID:', I7)
      ELSE
        WRITE(6,680) GRAND
680     FORMAT(71X,'TOTAL OVER ENTIRE GLOBE:',I7)
        WRITE(6,690) FULGRID
690     FORMAT(///' NUMBER OF POINTS ON A STANDARD GLOBAL B GRID:',I7)
      ENDIF

      RATIO = (1. - real(GRAND)/real(FULGRID))*100.
      WRITE(6,700) RATIO
700   FORMAT(/1X,'SAVINGS(PERCENT)',F5.2)
    ENDIF

  end subroutine rdcdb


  !--------------------------------------------------------------------------
  ! aslpnm2 (private)
  !--------------------------------------------------------------------------
  subroutine aslpnm2(ALP,LALP,LM,SINLAT,EPSI,KHEM)
    !
    !:Purpose: PUTS LEGENDRE POLYNOMIALS IN ALP FOR ONE LATITUDE.
    !          SINLAT IS THE SINE OF THE REQUIRED LATITUDE.
    !          EPSI IS A FIELD OF CONSTANTS THE SAME SIZE AS ALP.
    !
    !     * THE SYMMETRIC AND ANTISYMMETRIC VALUES IN ALP ARE INTERLEAVED
    !     * IN EACH ROW.   E.G. ROW 1 = ( 0,1,2,3....LALP ).
    !
    !     *****   OCT 1975  -  JOHN D. HENDERSON  ****
    !
    !     MODIFIED MAR. 95  B. BRASNETT
    !            - SOME VARIABLES DOUBLE PRECISION TO GIVE SAME RESULT
    !              IN 32 BIT MODE (TO ABOUT 3 SIG. FIGURES)
    !            - IMPLICIT NONE ADDED
    implicit none

    !Arguments:
    REAL,    intent(out) :: ALP(:)
    INTEGER, intent(in)  :: LM
    INTEGER, intent(in)  :: LALP(LM)
    REAL,    intent(in)  :: SINLAT
    REAL,    intent(in)  :: EPSI(:)
    INTEGER, intent(in)  :: KHEM

    !Locals:
    INTEGER MULT,MR,MN,M,LR,N
    REAL(KIND=8) :: ALPILM,PROD,A,B,COS2

    MULT = 1
    IF(KHEM.NE.0) MULT = 2
    COS2=1.-SINLAT**2
    PROD=1.
    A=1.
    B=0.

    !_____LOOP 30 COVERS LONGITUDINAL WAVE NUMBERS 0 TO LM-1.
    MR = 0
    DO M=1,LM
      !_______COMPUTE THE FIRST TWO ELEMEMTS OF THE ROW.
      MN=MR+1
      ALP(MN) = SQRT(.5*PROD)

      !_______NOW COMPUTE ELEMENTS 2 TO LR
      LR = LALP(M)*MULT
      IF(LR.EQ.1) cycle
      ALPILM=0.
      DO N=2,LR
        MN = MR+N
        ALP(MN)=(SINLAT*ALP(MN-1)-EPSI(MN-1)*ALPILM)/EPSI(MN)
        !          write(6,777)m,n,mn-1,alp(mn-1),sinlat,mn-1,epsi(mn-1),alpilm
        ! 777      format('m=',i4,', n=',i4,', alp(',i9,')=',e9.2,', sinlat=',
        !     1           f7.4,'epsi(',i5,')=',e9.2,', alpilm=',e9.2)
        ALPILM=ALP(MN-1)
      end DO

      A=A+2.
      B=B+2.
      PROD=PROD*COS2*A/B

      MR = MR + LR
    end DO

  end subroutine aslpnm2

  !--------------------------------------------------------------------------
  ! rdcdgg (private)
  !--------------------------------------------------------------------------
  subroutine rdcdgg(XLAT,XLON,NI,NJ,QTABLE,ROOTS,NITRAV,KHEM,TOLRNC,GRAND,BUFR,BUFI)
    !
    !:Purpose: STORE THE LATITUDE - LONGITUDE PAIRS OF POINTS OF A
    !          REDUCED GAUSSIAN GRID IN ARRAYS. ALSO STORE THE NUMBER
    !          OF POINTS PER LATITUDE CIRCLE IN AN ARRAY.
    !
    !AUTHOR    - B. BRASNETT  DEC 86
    !
    !REVISION 001 C. THIBEAULT  AVR 91
    !             CONVERTIR AUX FICHIERS STANDARDS 1989
    !
    implicit none

    !Arguments:
    INTEGER, intent(in)  :: NI ! NUMBER OF POINTS ON THE FULL GAUSSIAN GRID LATITUDE CIRCLES
    INTEGER, intent(in)  :: NJ ! NUMBER OF LATITUDE CIRCLES FOR THE REDUCED GAUSSIAN GRID DESIRED
    REAL,    intent(out) :: XLAT(NI*NJ) ! ONE DIMENSIONAL ARRAYS TO CONTAIN THE LATITUDES OF POINTS ON THE "TRAVAIL" GRID
    REAL,    intent(out) :: XLON(NI*NJ) ! ONE DIMENSIONAL ARRAYS TO CONTAIN THE LONGITUDES OF POINTS ON THE "TRAVAIL" GRID
    LOGICAL, intent(in)  :: QTABLE ! LOGICAL KEY. PRINTS OUT A TABLE DESCRIBING THE COMPUTATION OF THE REDUCED GAUSSIAN GRID
    REAL,    intent(in)  :: ROOTS(NJ) ! WORK ARRAY OF LENGTH NJ
    INTEGER, intent(out) :: NITRAV(NJ) ! ARRAY CONTAINING THE NUMBER OF POINTS PER LATITUDE CIRCLE ON THE REDUCED GAUSSIAN GRID
    INTEGER, intent(in)  :: KHEM ! GRID TYPE (1 IS N.H., 2 IS S.H., 0 IS GLOBAL)
    REAL,    intent(in)  :: TOLRNC ! TOLERANCE. WAVE AMPLITUDES GREATER THAN TOLRNC ARE RETAINED.
    INTEGER, intent(out) :: GRAND ! TOTAL POINTS ON THE REDUCED GAUSSIAN GRID
    real,    intent(out) :: BUFR(:) ! WORK ARRAY (REAL) OF LENGTH (NI/2 + 1)*(NI/2 +1)
    INTEGER, intent(out) :: BUFI(NI) ! WORK ARRAY (INTEGER) OF LENGTH NI

    !Constants:
    real, parameter :: STARTLT = 60.00
    real, parameter :: PIE = ACOS(-1.0)

    !Locals
    INTEGER K, NMMP1,  NPOLY
    INTEGER IR, LM, LA, IALP, L, I, M, LL
    INTEGER PTSKEPT, COUNTP
    INTEGER SUM,FULGRID, INDEX
    LOGICAL QFOUND
    REAL    RAD, LAT, SINLAT, DLON
    REAL    RATIO, LENGTH, BETWEEN

    IF (QTABLE) THEN
      WRITE(6,600) TOLRNC
600   FORMAT('1   TOLERANCE(EPSILON):',E16.4///)
      WRITE(6,610)
610   FORMAT(5X,'LATITUDE    LENGTH OF A',6X,'NUMBER OF WAVES ',5X,    &
             'NUMBER OF GRIDPOINTS ',5X,'NUMBER TO BE ',4X,'TOTAL',4X, &
             ' SEPARATION')
      WRITE(6,620)
620   FORMAT(15X,'LATITUDE CIRCLE',7X,'RETAINED',17X, 'NEEDED',        &
             17X, 'ADDED')
    ENDIF

    GRAND = 0

    IR = (NI - 1)/2
    LM = IR + 1
    IALP = (LM/2) * (LM + 2) + 1
    CALL DIMCAL(BUFI, BUFI(LM + 1), LM, LA, IR, KHEM, 2)

    CALL EPSIL2(BUFR, BUFI, LM, KHEM)
    NPOLY = NJ
    INDEX = 0
    IF (KHEM .NE. 0) NPOLY=NJ*2
    CALL DGAUSS(NPOLY, ROOTS, KHEM)

    !_____LOOP OVER LATITUDE CIRCLES

    DO L=1, NJ
      RAD = ACOS(ROOTS(NJ+1 - L))
      LAT = 90. - RAD*180./PIE
      SINLAT = SIN(PIE/2. - RAD)
      LENGTH = 40000.*COS(PIE/2. - RAD)
      IF(ABS(LAT) .GE. STARTLT) THEN
        CALL ALPNM2(BUFR(IALP:(NI/2 + 1)*(NI/2 +1)), BUFI, LM, SINLAT, BUFR, KHEM)
        QFOUND = .FALSE.
        DO I=1, IR
          IF (.NOT. QFOUND) THEN
            M = IR - I + 1
            NMMP1 = I
            K = 0
            DO LL=1,M
              K = K + BUFI(LL)
            end DO
            IF (KHEM .EQ. 0) K = K + NMMP1
            IF (KHEM .NE. 0) K = K*2 + NMMP1
            IF (ABS(BUFR(IALP + K - 1)) .GT. TOLRNC) QFOUND = .TRUE.
          ENDIF
        end DO
      ELSE
        M = IR
      ENDIF
      PTSKEPT = 2*M + 1
      COUNTP = 0
15    IF (.NOT. PQRINT(PTSKEPT + COUNTP)) THEN
        COUNTP = COUNTP + 1
        GO TO 15
      ENDIF
      SUM = PTSKEPT + COUNTP
      GRAND = GRAND + SUM
      IF (QTABLE) THEN
        BETWEEN = LENGTH/SUM
        WRITE(6,640) LAT, LENGTH, M, PTSKEPT, COUNTP, SUM, BETWEEN
640     FORMAT( 6X, F6.2, 7X, F6.0, 14X, I3, 21X, I4, 20X, I2, 10X, I4, 9X, F5.1)
      ENDIF

      NITRAV(L) = PTSKEPT + COUNTP
      DLON = 360./NITRAV(L)
      DO I=1, NITRAV(L)
        XLAT(INDEX + I) = LAT
        XLON(INDEX + I) = (I - 1)*DLON
      end DO
      INDEX = INDEX + NITRAV(L)
    end DO

    IF (QTABLE) THEN
      WRITE(6,650)
650   FORMAT(98X,'====')
      FULGRID = LM*2*NJ
      IF (KHEM .NE. 0) THEN
        WRITE(6,660) GRAND
660     FORMAT(66X,'TOTAL OVER ENTIRE HEMISPHERE:',I7)
        WRITE(6,670) FULGRID
670     FORMAT(///' NUMBER OF POINTS ON STANDARD HEMISPHERIC ','GAUSSIAN GRID:', I7)
      ELSE
        WRITE(6,680) GRAND
680     FORMAT(71X,'TOTAL OVER ENTIRE GLOBE:',I7)
        WRITE(6,690) FULGRID
690     FORMAT(///' NUMBER OF POINTS ON A STANDARD GLOBAL GAUSSIAN ','GRID:', I7)
      ENDIF
      RATIO = (1. - REAL(GRAND)/REAL(FULGRID))*100.
      WRITE(6,700) RATIO
700   FORMAT(/1X,'SAVINGS(PERCENT)',F5.2)
    ENDIF

  end subroutine rdcdgg

  !--------------------------------------------------------------------------
  ! alpnm2 (private) (this routine is also in 'rmnlib')
  !--------------------------------------------------------------------------
  subroutine alpnm2(ALP,LALP,LM,SINLAT,EPSI,KHEM)
    !
    !:Purpose: !     * PUTS LEGENDRE POLYNOMIALS IN ALP FOR ONE LATITUDE.
    !     * SINLAT IS THE SINE OF THE REQUIRED LATITUDE.
    !     * EPSI IS A FIELD OF CONSTANTS THE SAME SIZE AS ALP.
    !
    !     * THE SYMMETRIC AND ANTISYMMETRIC VALUES IN ALP ARE INTERLEAVED
    !     *  IN EACH ROW.   E.G. ROW 1 = ( 0,1,2,3....LALP ).
    !
    !     *****   OCT 1975  -  JOHN D. HENDERSON  ****
    !
    !     MODIFIED MAR. 95  B. BRASNETT
    !            - SOME VARIABLES DOUBLE PRECISION TO GIVE SAME RESULT
    !              IN 32 BIT MODE (TO ABOUT 3 SIG. FIGURES)
    !            - IMPLICIT NONE ADDED
    implicit none

    !Arguments:
    REAL,    intent(out) :: ALP(:)
    INTEGER, intent(in)  :: LM
    INTEGER, intent(in)  :: LALP(LM)
    REAL,    intent(in)  :: SINLAT
    REAL,    intent(in)  :: EPSI(:)
    INTEGER, intent(in)  :: KHEM

    !Locals:
    INTEGER      :: MULT,MR,MN,M,LR,N
    REAL(KIND=8) :: ALPILM,PROD,A,B,COS2

    MULT = 1
    IF(KHEM.NE.0) MULT = 2
    COS2=1.-SINLAT**2
    PROD=1.
    A=1.
    B=0.

    !_____LOOP 30 COVERS LONGITUDINAL WAVE NUMBERS 0 TO LM-1.
    MR = 0
    DO M=1,LM
      !_______COMPUTE THE FIRST TWO ELEMEMTS OF THE ROW.
      MN=MR+1
      ALP(MN) = SQRT(.5*PROD)

      !_______NOW COMPUTE ELEMENTS 2 TO LR
      LR = LALP(M)*MULT
      IF(LR.EQ.1) cycle

      ALPILM=0.
      DO N=2,LR
        MN = MR+N
        ALP(MN)=(SINLAT*ALP(MN-1)-EPSI(MN-1)*ALPILM)/EPSI(MN)
        ALPILM=ALP(MN-1)
      end DO

      A=A+2.
      B=B+2.
      PROD=PROD*COS2*A/B

      MR = MR + LR
    end DO

  end subroutine alpnm2

  !--------------------------------------------------------------------------
  ! pqrint (private)
  !--------------------------------------------------------------------------
  function pqrint(n)
    !
    !:Purpose: THIS FUNCTION RETURNS TRUE IF THE ARGUMENT IS OF THE FORM
    !              P    Q    R
    !             2  * 3  * 5    WHERE P IS GREATER THAN OR EQUAL TO 1.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: n
    !Result:
    logical :: pqrint

    !Locals:
    INTEGER :: TEMP

    PQRINT = .TRUE.
    TEMP = N

    IF ((TEMP/2)*2 .NE. TEMP) GO TO 80
10  IF ((TEMP - (TEMP/2)*2) .NE. 0) GO TO 40
    TEMP = TEMP/2
    GO TO 10
40  CONTINUE
50  IF((TEMP - (TEMP/3)*3) .NE. 0) GO TO 60
    TEMP = TEMP/3
    GO TO 50
60  CONTINUE
70  IF ((TEMP - (TEMP/5)*5) .NE. 0) GO TO 80
    TEMP = TEMP/5
    GO TO 70
80  CONTINUE
    IF (TEMP .NE. 1) PQRINT = .FALSE.

  end function pqrint

  !--------------------------------------------------------------------------
  ! rrlalo (private)
  !--------------------------------------------------------------------------
  subroutine rrlalo(IUOUT,FLD,NI,NJ,ISTAT,FSTWRK)
    !
    !:Purpose: DEFINIT DEUX CHAMPS DE LAT ET LON QUI CORRESPONDENT A LA
    !           LOCATION GEOGRAPHIQUE DE POINTS DE :
    !             1. "TRAVAIL"   - GRILLE DE TRAVAIL
    !             2. "TARGET"    - GRILLE DE SORTIE POUR L'ANALYSE FINALE
    !
    !
    !AUTEUR   - C. THIBEAULT  JUI 86
    !
    !REVISION 001 - C. CHOUINARD  SEP 87
    !
    !REVISION 002 - C. THIBEAULT  AVR 91
    !               CONVERSION AUX FICHIERS STANDARDS 89
    !
    !REVISION 003 - C. THIBEAULT  NOV 91
    !               AJOUTER LE PARAMETRE DE COMPRESSION DANS LES FSTECR

    implicit none

    !Arguments:
    integer, intent(in) :: IUOUT ! NO. DU FICHIER DE SORTIE
    integer, intent(in) :: NI    ! NOMBRE DE POINTS EN X
    integer, intent(in) :: NJ    ! NOMBRE DE POINTS EN Y
    integer, intent(out) :: ISTAT ! SWITCH LOGIQUE: ISTAT=1(OK), ISTAT=0(PROBLEME)
    real,    intent(in) :: FLD(NI,NJ,2) ! VECTEUR DE TRAVAIL POUR LAT, LON
    real,    intent(in) :: FSTWRK(:) ! VECTEUR DE TRAVAIL POUR LAT, LON

    !Locals:
    INTEGER DTYP,DLTF,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    INTEGER IER,IREC,NX,NY,NK,DATE,DEET,NPAS
    INTEGER IP1,IP2,IP3
    INTEGER IG1,IG2,IG3,IG4
    LOGICAL CASYZ
    CHARACTER(len=12) :: CETIKV
    CHARACTER(len=1)  :: CGTYP,CTYPV
    CHARACTER(len=4)  :: CNOMV

    CASYZ= FSTINF(IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','^^').GE.0 .OR. &
           FSTINF(IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','>>').GE.0

    IF(CASYZ) THEN
      IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','^^')
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK, &
                    IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL',               &
                    CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','>>')
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK, &
                    IP1,IP2,IP3,CTYPV,CNOMV,'TRAVAIL',CGTYP,         &
                    IG1,IG2,IG3,IG4,1,.TRUE.)
    ELSE
      WRITE(6,*)' RRLALO-LES RECORDS >> ET ^^ MANQUENT- CAS UNIFORME'
    ENDIF

    IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','LA')
    IF (IREC.GE.0) THEN
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK, &
                    IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',                 &
                    CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK, &
                    IP1,IP2,IP3,'C',CNOMV,'TARGET',                  &
                    CGTYP,IG1,IG2,IG3,IG4,1,.TRUE.)

    ELSE
      WRITE(6,*)' RRLALO-LES RECORDS LA ET LO SONT MANQUANTS'
      ISTAT = 0
    ENDIF

    IREC = FSTLIR(FLD,IUOUT,NX,NY,NK,-1,' ',-1,-1,-1,' ','LO')
    IF (IREC.GE.0) THEN
      IER = FSTPRM (IREC,DATE,DEET,NPAS,NX,NY,NK,NBITS,DTYP,         &
                    IP1,IP2,IP3,CTYPV,CNOMV,CETIKV,CGTYP,            &
                    IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK, &
                    IP1,IP2,IP3,'C',CNOMV,'TRAVAIL',CGTYP,           &
                    IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR (FLD,FSTWRK,-NBITS,IUOUT,DATE,DEET,NPAS,NX,NY,NK, &
                    IP1,IP2,IP3,'C',CNOMV,'TARGET',CGTYP,            &
                    IG1,IG2,IG3,IG4,1,.TRUE.)
    ELSE
      WRITE(6,*)' RRLALO-LES RECORDS LA ET LO SONT MANQUANTS'
      ISTAT = 0
      ENDIF

  end subroutine rrlalo

  !--------------------------------------------------------------------------
  ! prepngg (private)
  !--------------------------------------------------------------------------
  subroutine prepngg(FLD,FACTLV,IEXLV,IUANL,IUOUT,               &
                     ILG,NLATG,NLEV,ISTAT,NLATH,CETIK,NHR,NPACK, &
                     CNOMVAR,CTYPV,LEVMB,QFILT,WRK,NONDES,NTRUNC)
    !
    !:Purpose: THIS SUBROUTINE PREPARES A TRIAL MSL PRESSURE FIELD USING
    !          THE HEIGHT FIELDS OF THE LOWEST 3 PRESSURE LEVELS
    !          AVAILABLE. THIS SUBROUTINE ALSO PRODUCES THE U AND V WINDS
    !          FROM THE 1000MB LEVEL AS TRIAL WINDS TO BE USED IN THE MSL
    !          PRESSURE ANALYSIS. TRIAL FIELDS ON A HEMISPHERIC OR GLOBAL
    !          DOMAIN MAY BE SPECIFIED. THE LOGICAL VARIABLE QFILT DETER-
    !          MINES WHETHER OR NOT A SPECTRAL FILTER WILL BE APPLIED TO
    !          THE FIELDS.
    !
    !AUTEUR -      B. BRASNETT, MAY 1986
    !
    !REVISION 001  C. THIBEAULT  AVR 91
    !              CONVERTIR AUX FICHIERS STANDARDS 1989
    implicit none

    !Arguments:
    INTEGER, intent(in)  :: ILG ! NUMBER OF POINTS ON A LATITUDE CIRCLE
    INTEGER, intent(out) :: ISTAT ! ERROR INDICATOR
    INTEGER, intent(in)  :: IUANL ! UNIT NUMBER OF THE INPUT FILE
    INTEGER, intent(in)  :: IUOUT ! UNIT NUMBER OF THE OUTPUT FILE
    INTEGER, intent(in)  :: NHR
    INTEGER, intent(in)  :: NLATG
    INTEGER, intent(in)  :: NLATH
    INTEGER, intent(in)  :: NLEV
    INTEGER, intent(in)  :: NPACK
    INTEGER, intent(in)  :: NONDES
    INTEGER, intent(in)  :: NTRUNC
    INTEGER, intent(in)  :: IEXLV(NLEV,ITEMS4) ! FIELD OF EXPONENTS FOR THE FILTER
    INTEGER, intent(in)  :: LEVMB(NLEV) ! ARRAY OF PRESSURES CORRESPONDING TO LEVELS
    REAL,    intent(in)  :: FACTLV(NLEV,ITEMS4) ! FIELD OF FACTORS FOR THE FILTER
    REAL,    intent(out) :: FLD(ILG,NLATG,3) ! WORK ARRAY
    REAL,    intent(out) :: WRK(:) ! WORK ARRAY
    CHARACTER(len=12), intent(in) :: CETIK
    CHARACTER(len=1),  intent(in) :: CTYPV ! TYPE OF FIELD (A=ANALYSE, P=PREVISION)
    CHARACTER(len=4),  intent(in) :: CNOMVAR(sfcoa_ITEMS) ! VARIABLE NAME
    LOGICAL, intent(in) :: QFILT ! SET TO TRUE IF FILTER DESIRED

    ! Locals
    INTEGER I,J,IHOUR,ITIME,KHEM,ILG1
    INTEGER IEX,IGX2,IGX3,IGX4,IP1
    INTEGER IER,IREC,IRR,IRV,IT,IVALID,IXX2,KSYM,LEV
    INTEGER LEVX,NKX,NLAT,NPAS
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    REAL    FACT
    CHARACTER(len=12) :: CETIKET
    CHARACTER(len=1)  :: CGRTYP,CTYPVAR
    CHARACTER(len=4)  :: CNOMX

    WRITE(6,*) 'IUANL - ILG - LEVMB - IHO', IUANL,ILG,LEVMB,IHOUR
    KSYM = 1

    !_____DO U AND V FIELDS FOR ETA=1
    !     FILTER WIND COMPONENTS SEPARATELY, ITEMS 1 AND 2
    ip1 = 12000
    IREC = FSTINF(IUANL, ILG1, NLAT, NKX, -1,' ',IP1, NHR,-1,CTYPV, CNOMVAR(ITEMU))
    IF (IREC .LT. 0) THEN
      IP1 = IP1_ALL(1.0, 5)
      IREC = FSTINF(IUANL, ILG1, NLAT, NKX, -1,' ',IP1, NHR,-1,CTYPV,CNOMVAR(ITEMU))
      IF (IREC .LT. 0) THEN
        ISTAT=0
        CALL SENDMSG('OA', 'PREPNGG-CHAMP DESIRE NON DISPONIBLE',1)
        WRITE(6,600) IP1,NHR,CTYPV,CNOMVAR(ITEMU)
600     FORMAT(' SEARCHED FOR IP1=12000 AND IP1=',I9,', NHR=',I5,', TYPE=',A1,', NAME=',A4)
        RETURN
      ENDIF
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG1,NLAT,NKX,NBITS,DTYP,      &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,         &
                 KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)

    IRR = FSTLIR(FLD(:,:,1),IUANL,ILG1,NLAT,NKX,-1,CETIKET,            &
                 LEVX,IHOUR,-1,CTYPVAR,CNOMVAR(ITEMU))
    IRV = FSTLIR(FLD(:,:,2),IUANL,ILG1,NLAT,NKX,-1,CETIKET,            &
                 LEVX,IHOUR,-1,CTYPVAR,CNOMVAR(ITEMV))

    IF(QFILT) THEN
      FACT= FACTLV(1,ITEMU)
      IEX = IEXLV(1,ITEMU)
      IF (KHEM.EQ.0) KSYM = 0
      CALL GGFILN(FLD(:,:,1), FLD(:,:,2), FACT, IEX, ILG1,             &
                  NLATH,NLAT,KHEM,KSYM,ITEMU,QFILT,NONDES,NTRUNC)
    ENDIF

    !_____FINISHED WITH THE PROCESSING OF THE WINDS.  NEXT TRANSFORM WINDS
    !     TO A GLOBAL FIELD AND OUTPUT TO THE FILE.
    DO IT=1,2
      IF(KHEM .EQ. 1) THEN
        CALL HAGG(FLD(:,:,IT), FLD(:,:,IT), ILG1, NLAT, NLATG,KHEM)
        CALL GGSYM(FLD(:,:,IT), ILG1, NLAT, NLATG,0.0,KHEM,1)
      ENDIF
      IER = FSTECR(FLD(:,:,IT),WRK,NPACK,IUOUT,              &
                   ITIME,IVALID,NPAS,ILG1,NLATG,1,LEVMB(1),   &
                   IHOUR,0,CTYPVAR,CNOMVAR(IT),CETIK,CGRTYP, &
                   0,0,0,0,1,.TRUE.)
    end DO

    !_____NOW TEST TO DETERMINE IF THERE IS A PN FIELD AVAILABLE. IF THERE
    !     IS, USE IT. IF NOT, ESTIMATE THE PN FIELD USING HEIGHT FIELDS.
    IREC = FSTINF(IUANL,ILG1,NLAT,NKX,-1,' ',0,NHR,-1,CTYPV,'PN')
    IF (IREC .LT. 0) THEN
      DO LEV=1,3
        IREC = FSTINF(IUANL,ILG1,NLAT,NKX,-1,' ',LEVMB(LEV),NHR,-1,CTYPV,CNOMVAR(ITEMZ))
        IF (IREC .LT. 0) THEN
          ISTAT = 0
          CALL SENDMSG('OA', 'PREPNGG-CHAMP DESIRE NON-DISPONIBLE',1)
          WRITE(6,*) 'NOT FOUND-CTYPV-CNOM',CTYPV,CNOMVAR(ITEMZ)
          RETURN
        ENDIF
        IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG1,NLAT,NKX,NBITS,DTYP, &
                     LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,   &
                     KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,           &
                     EXT1,EXT2,EXT3)
        IRR = FSTLIR(FLD(1,1,LEV),IUANL,ILG1,NLAT,NKX,-1,CETIKET,     &
                     LEVMB(LEV),IHOUR,-1,CTYPVAR,CNOMVAR(ITEMZ))
      end DO

      !_______SUBROUTINE HAPNM DOES THE CONVERSION FROM THE HEIGHT FIELDS
      !       AT THE 3 LOWEST LEVELS TO THE M. S. L. PRESSURE FIELDS.
      CALL HAPNM(FLD, ILG1, NLATG, LEVMB, NLEV)
    ELSE
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG1,NLAT,NKX,NBITS,DTYP,                    &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,                 &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IRR = FSTLIR(FLD(1,1,1),IUANL,ILG1,NLAT,NKX,-1,CETIKET,0,IHOUR,-1,CTYPVAR,'PN')
    ENDIF

!_____NOW APPLY A FILTER, TRANSFORM TO A GLOBAL FIELD, AND OUTPUT
!     TO THE OUTPUT FILE.
    IF (QFILT) THEN
      FACT = FACTLV(1,2)
      IEX  = IEXLV(1,2)
      IF (KHEM .EQ. 0) KSYM=0
      CALL GGFILN(FLD(:,:,1),FLD(:,:,2),FACT,IEX,ILG1,NLATH,NLAT,KHEM, &
                  KSYM,ITEMZ,QFILT,NONDES,NTRUNC)
      ENDIF

      IF(KHEM .EQ. 1) THEN
        CALL HAGG(FLD(:,:,1), FLD(:,:,1), ILG1, NLAT, NLATG, KHEM)
        CALL GGSYM(FLD(:,:,1), ILG1, NLAT, NLATG, 0.0, KHEM, 1)
      ENDIF

      IER = FSTECR(FLD(:,:,1),WRK,NPACK,IUOUT,ITIME,          &
                   IVALID,NPAS,ILG1,NLATG,1,LEVMB(1),IHOUR,0,  &
                   CTYPVAR,'PN',CETIK,CGRTYP,0,0,0,0,1,.TRUE.)

      !_____DO SURFACE TEMPERATURE FIELD
      IP1 = 12000
      IREC = FSTINF(IUANL,ILG1,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV,'TT')
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0,5)
        IREC = FSTINF(IUANL,ILG1,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV,'TT')
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('PREPNGG','CHAMP TT NON DISPONIBLE',1)
          WRITE(6,600) IP1,NHR,CTYPV,CNOMVAR(ITEMT)
          RETURN
        ENDIF
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG1,NLAT,NKX,NBITS,DTYP,      &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IRR = FSTLIR(FLD(1,1,1),IUANL,ILG1,NLAT,NKX,-1,CETIKET,LEVX,IHOUR, &
                   -1,CTYPVAR,'TT')
      IF (QFILT) THEN
        FACT = FACTLV(1,3)
        IEX  = IEXLV(1,3)
        IF (KHEM .EQ. 0) KSYM=0
        CALL GGFILN(FLD(:,:,1),FLD(:,:,2),FACT,IEX,ILG1,NLATH,NLAT,      &
                    KHEM,KSYM,ITEMT,QFILT,NONDES,NTRUNC)
      ENDIF

      IF(KHEM .EQ. 1) THEN
        CALL HAGG(FLD(:,:,1),FLD(:,:,1),ILG1,NLAT,NLATG,KHEM)
        CALL GGSYM(FLD(:,:,1), ILG1, NLAT, NLATG, 0.0, KHEM, 1)
      ENDIF

      IER = FSTECR(FLD(:,:,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,    &
                   ILG1,NLATG,1,LEVMB(1),IHOUR,0,CTYPVAR,'TS',CETIK, &
                   CGRTYP,0,0,0,0,1,.TRUE.)

      !_____DO SURFACE HUMIDITY FIELD
      IP1 = 12000
      IREC = FSTINF(IUANL,ILG1,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV,   &
                    CNOMVAR(ITEMH))
      IF (IREC .LT. 0) THEN
        IP1 = IP1_ALL(1.0,5)
        IREC = FSTINF(IUANL,ILG1,NLAT,NKX,-1,' ',IP1,NHR,-1,CTYPV, &
                      CNOMVAR(ITEMH))
        IF (IREC .LT. 0) THEN
          ISTAT=0
          CALL SENDMSG('PREPNGG','CHAMP ES NON DISPONIBLE',1)
          WRITE(6,600) IP1,NHR,CTYPV,CNOMVAR(ITEMH)
          RETURN
        ENDIF
      ENDIF
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG1,NLAT,NKX,NBITS,DTYP,      &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,   &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IRR = FSTLIR(FLD(1,1,1),IUANL,ILG1,NLAT,NKX,-1,CETIKET,LEVX,IHOUR, &
                   -1,CTYPVAR,'ES')
      DO I=1,ILG1
        DO J=1,NLAT
          FLD(I,J,1) = MAX(0.0, FLD(I,J,1))
          FLD(I,J,1) = MIN(30.0, FLD(I,J,1))
        end DO
      end DO
      IF (QFILT) THEN
        FACT = 1.0E-8
        IEX  = 2
        IF (KHEM .EQ. 0) KSYM=0
        CALL GGFILN(FLD(:,:,1),FLD(:,:,2),FACT,IEX,ILG1,NLATH,NLAT,      &
                    KHEM,KSYM,ITEMH,QFILT,NONDES,NTRUNC)
        IF(KHEM .EQ. 1) THEN
          CALL HAGG(FLD(:,:,1),FLD(:,:,1),ILG1,NLAT,NLATG,KHEM)
          CALL GGSYM(FLD(:,:,1), ILG1, NLAT, NLATG, 0.0, KHEM, 1)
        ENDIF
      ENDIF
      IER = FSTECR(FLD(:,:,1),FLD(:,:,1),NPACK,IUOUT,ITIME,IVALID,NPAS, &
                   ILG1,NLATG,1,LEVMB(1),IHOUR,0,CTYPVAR,'ES',CETIK,     &
                   CGRTYP,0,0,0,0,1,.TRUE.)

  end subroutine prepngg

  !--------------------------------------------------------------------------
  ! preunrg (private)
  !--------------------------------------------------------------------------
  subroutine preunrg(FLD,FLD2,XX,YY,IUIN,IUOUT,IX,IY,NLEV,ISTAT, &
                     CETIK,NHR,NPACK,CTYPV,LEVMB,WRK,CNOMVAR)
    !
    !:Purpose: PREPROCESSOR FOR TWO-DIMENSIONAL ANALYSES OF A SCALAR
    !          QUANTITY ON THE REGIONAL GRID USING A UNIVARIATE APPROACH
    !          (IE. THE ANALYSIS REQUIRES ONLY ONE TRIAL FIELD)
    !
    !AUTHOR   -    B. BRASNETT, NOV. 1993
    !
    !OBJECT - THIS SUBROUTINE PREPARES TRIAL FIELD FOR A SURFACE ANALYSIS.
    !         THE TRIAL FIELD IS WRITTEN TO THE I/O UNIT SPECIFIED BY IUOUT
    !

    implicit none

    !Arguments:
    INTEGER, intent(in)  :: IUIN ! UNIT NUMBER OF THE INPUT FILE
    INTEGER, intent(in)  :: IUOUT ! UNIT NUMBER OF THE OUTPUT FILE
    INTEGER, intent(in)  :: IX ! NUMBER OF POINTS ON A LATITUDE CIRCLE
    INTEGER, intent(in)  :: IY ! NUMBER OF PARALLELS OF LATITUDE FOR THE GLOBE
    INTEGER, intent(in)  :: NLEV ! NUMBER OF LEVELS
    INTEGER, intent(out) :: ISTAT ! ERROR INDICATOR
    INTEGER, intent(in)  :: NPACK ! COMPACTION FACTOR
    INTEGER, intent(in)  :: NHR ! TIME DIFFERENCE IN HOURS BETWEEN SUCCESSIVE ANALYSES
    INTEGER, intent(in)  :: LEVMB(NLEV) ! ARRAY OF PRESSURES CORRESPONDING TO LEVELS
    REAL,    intent(in)  :: FLD(IX,IY)  ! WORK ARRAY
    REAL,    intent(out) :: FLD2(IX,IY) ! WORK ARRAY
    REAL,    intent(out) :: XX(IX)
    REAL,    intent(out) :: YY(IY)
    REAL,    intent(in)  :: WRK(IX,IY)
    CHARACTER(len=12), intent(in) :: CETIK
    CHARACTER(len=4),  intent(in) :: CNOMVAR
    CHARACTER(len=1),  intent(in) :: CTYPV

    !Locals:
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,NBITS,LNG,SWA,UBC
    INTEGER IER,IHOUR,IGX1,IGX2,IGX3,IGX4,IREC,IXX2,LEVX,NPAS,IVALID
    INTEGER ITIME,IRR,IG1,IG2,IG3,IG4,NI,NJ,NK,I,J
    REAL    DGRW
    CHARACTER(len=12) :: CETIKET
    CHARACTER(len=1)  :: CGRTYP,CTYPVAR
    CHARACTER(len=4)  :: CNOMX

    !_____SEARCH FOR TRIAL FIELD
    IREC = FSTINF(IUIN,NI,NJ,NK,-1,CETIK,-1,-1,-1,CTYPV,CNOMVAR)
    IF (CNOMVAR .EQ. 'TS  ' .OR. CNOMVAR .EQ. 'TT2M' .AND. IREC .LT. 0) THEN
      IREC = FSTINF(IUIN,NI,NJ,NK,-1,CETIK,-1,-1,-1,CTYPV,'TT')
    ENDIF

    IF (IREC .LT. 0) THEN
      ISTAT=0
      CALL SENDMSG('PREUNRG','CHAMP NON DISPONIBLE',1)
      WRITE(6,630)CNOMVAR,CTYPV,CETIK
630   FORMAT(' NO ',A4,' FIELD FOUND WITH TYPE ',A1,' AND ETIK=',A12)
      RETURN
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,        &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IGX1, &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IRR = FSTLIR(FLD,IUIN,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,        &
                 CTYPVAR,CNOMX)

    !_____always write trial fields with a 600 second time step
    !     recompute the time step number for consistency

    IVALID = 600
    NPAS = (NHR*3600)/IVALID
    IER = FSTECR(FLD,FLD2,NPACK,IUOUT,ITIME,IVALID,NPAS,         &
                 IX,IY,1,LEVMB(1),NHR,0,CTYPVAR,CNOMVAR,CETIKET, &
                 CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
    !_____LOOK FOR LA AND LO RECORDS ON THE INPUT FILE. IF THEY ARE NOT
    !     THERE, GENERATE THEM
    IREC = FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA')
    IF (IREC .LT. 0) THEN
      IER = FSTLIR(XX,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','>>')
      IREC= FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^^')
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,LEVX, &
                   IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IG1,IG2, &
                   IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTLIR(YY,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^^')
      DGRW = IG3*0.01
      DO I=1, IX
        XX(I) = XX(I)*1000.0
      end DO

      DO J=1,IY
        YY(J) = YY(J)*1000.0
      end DO

      DO J=1,IY
        DO  I=1,IX
          CALL LLFXY(FLD(I,J),FLD2(I,J),XX(I), YY(J),1.0,DGRW,1)
        end DO
      end DO

      DO J=1,IY
        DO  I=1,IX
          FLD2(I,J) = MOD(FLD2(I,J) + 360.0,360.0)
        end DO
      end DO

      IER = FSTECR(FLD,WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,IX,IY,NK,0,0, &
                   0,'S','LA','REGIONAL','Z',IGX1,IGX2,IGX3,IGX4,1,    &
                   .TRUE.)
      IER = FSTECR(FLD2,WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,IX,IY,NK,0,  &
                   0,0,'S','LO','REGIONAL','Z',IGX1,IGX2,IGX3,IGX4,1,  &
                   .TRUE.)
    end IF

  end subroutine preunrg

  !--------------------------------------------------------------------------
  ! ggfiln (private)
  !--------------------------------------------------------------------------
  subroutine ggfiln(FLD1,FLD2,FACT,IEX,ILG,ILATH,NLAT,KHEM,KSYM,IT, &
                    QFILT,NONDES,NTRUNC)
    !
    !:Purpose: TRANSFORME LES CHAMPS A FILTRER DANS LE DOMAINE SPECTRAL.
    !          APPLIQUE LE FILTRE SPECTRAL ET RETRANSFORME LE CHAMP SUR
    !          LA GRILLE ORIGINALE.
    !
    !AUTEUR   - C. THIBEAULT  C. CHARETTE  JAN 86
    !
    !REVISION 001 - P. SARRAZIN  M. VALIN   JUIN 86
    !               CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
    !               NIVEAUX ET ITEMS.
    !
    !REVISION 002 - C CHARETTE  FEV 88
    !               OPTION DE FILTRER (QFILT= .T. ) OU DE FAIRE
    !               LA PROJECTION SPECTRALE SEULEMENT (QFILT= .F. )
    !
    !REVISION 003 - C. THIBEAULT  MAI 91
    !               DOCUMENTATION
    !
    !NOTES    - DANS LE CAS DE U, V LA TRANSFORMATION SE FAIT D'ABORD
    !           A Q, D. CE SONT Q ET D QUI SONT FILTRES SPECTRALEMENT.
    !
    implicit none

    integer, intent(in) :: ILG ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    integer, intent(in) :: IT ! ITEM
    integer, intent(in) :: KHEM ! HEMISPHERE, 1=N, 2=S, 0=G
    integer, intent(in) :: KSYM ! SYMETRIE, +1=SYMETRIQUE, -1=ANTISYMETRIQUE
    integer, intent(in) :: ILATH ! NOMBRE DE LATITUDES DANS UNE HEMISPHERE
    integer, intent(in) :: NLAT ! NOMBRE DE LATITUDES LU DU FICHIER
    integer, intent(in) :: IEX  ! EXPOSANT
    real,    intent(in) :: FACT ! FACTEUR POUR FILTRE
    logical, intent(in) :: QFILT ! INDICATEUR POUR FILTRE
    integer, intent(in) :: NONDES !
    integer, intent(in) :: NTRUNC !
    real,    intent(inout) :: FLD1(ILG*NLAT) ! CHAMPS D'ESSAI
    real,    intent(inout) :: FLD2(ILG*NLAT) ! CHAMPS D'ESSAI

    !Constants:
    real, parameter :: RADIUS = 6.37122E6 ! RAYON DE LA TERRE EN METRES
    real, parameter :: WCONV = 0.514791! FACTEUR DE CONVERSION M/S A NOEUDS

    !Locals:
    REAL, allocatable :: COA(:),W(:),SIA(:),RAD(:),WOCS(:)
    REAL, allocatable :: DUM1(:),DUM2(:),DUM3(:)
    REAL, allocatable :: EPSI(:),COEF1(:),COEF2(:),ALP(:),DALP(:),WRK1(:),WRK2(:)
    REAL, allocatable :: WRKA(:),WRKB(:),WRKC(:)
    INTEGER, allocatable :: LRS(:),LRA(:)
    INTEGER IR,LM,LA,LENALP
    INTEGER NLATG
    INTEGER KSYM1,KSYM2
    REAL    FACMID

    allocate(COA(ILATH))
    allocate(W(ILATH))
    allocate(SIA(ILATH))
    allocate(RAD(ILATH))
    allocate(WOCS(ILATH))
    allocate(DUM1(ILATH))
    allocate(DUM2(ILATH))
    allocate(DUM3(ILATH))

    CALL GAUSS(ILATH,COA,W,SIA,RAD,WOCS,DUM1,DUM2,DUM3)

    NLATG = ILATH*2

    IF (NTRUNC.EQ.2 .AND. NONDES.EQ.-1) THEN
      IR = MIN((NLATG*2-1)/2,(ILG-1)/2)
    ELSE
      IR = NONDES
    ENDIF
    LM = IR + 1
    allocate(LRS(LM))
    allocate(LRA(LM))
    CALL DIMCAL(LRS,LRA,LM,LA,IR,KHEM,NTRUNC)
    WRITE (6,625) IR,NTRUNC,LA
    LENALP = LA*2

    allocate(EPSI(LENALP))
    CALL EPSIL2(EPSI,LRS,LM,KHEM)
    allocate(COEF1(2*LA))
    allocate(COEF2(2*LA))
    allocate(ALP(LENALP))
    allocate(DALP(LENALP))
    allocate(WRK1(ILG+2))
    allocate(WRK2(2*LA))
    allocate(WRKA(ILG+2))
    allocate(WRKB(ILG+2))
    allocate(WRKC(ILG+2))

625 FORMAT (' FILTER CUTOFF AT IR',I4,' NTRUNC',I4,' LA',I9)

    IF (IT .EQ. ITEMU) THEN

      !_______FILTER WIND COMPONENTS
      !
      !       WRITE(6,*) ' GGFILN-FACT-IEX-F1 ',FACT,IEX,
      !     1              (FLD1(I,1),I=1,ILG)
      !       WRITE(6,*) ' GGFILN-FACT-IEX-F2 ',FACT,IEX,
      !     1              (FLD2(I,1),I=1,ILG)
      !     1              WOCS)
      CALL GWAQDN(COEF1,COEF2,LRA,LRS,         &
                  LM,FLD1,FLD2,ILG,ILATH,      &
                  COA,SIA,WOCS,KHEM,           &
                  ALP,DALP,EPSI,LRS,           &
                  LA,WRK1,WRK2,WRKA,WRKB,WRKC, &
                  1.0,NLAT,1)

      IF(QFILT) THEN
        IF(KHEM.EQ.1 .OR. KHEM.EQ.2 ) THEN
          KSYM1 = -1
          KSYM2 =  1
        ELSEIF(KHEM.EQ.0)             THEN
          KSYM1 = 0
          KSYM2 = 0
        ENDIF

        CALL SMTH2(COEF1,LRS,LRA,LM,KHEM,KSYM1,IEX,FACT,FACMID)
        WRITE(6,*) ' GGFILN-IT-IEX-FACT-FACMID ',IT,IEX,FACT,FACMID
        CALL SMTH2(COEF2,LRS,LRA,LM,KHEM,KSYM2,IEX,FACT,FACMID)

      ENDIF

      CALL QDAGWN(FLD1,FLD2,ILG,ILATH,COEF1,COEF2, &
                  LRA,LRS,LM,COA,SIA,KHEM,         &
                  ALP,DALP,EPSI,LRS,               &
                  LA,WRK1,WRK2,WRKA,WRKB,WRKC,     &
                  1.0,NLAT,1)
      !        WRITE(6,*) ' GGFILN-FACT-IEX-F1 ',FACT,IEX,
      !     1               (FLD1(I,1),I=1,ILG)
      !        WRITE(6,*) ' GGFILN-FACT-IEX-F2 ',FACT,IEX,
      !     1               (FLD2(I,1),I=1,ILG)
      !
      !        WRITE(6,*) ' GGFILN-FACT-IEX-F1 ',FACT,IEX,
      !     1               (FLD1(I,1),I=1,ILG)
      !        WRITE(6,*) ' GGFILN-FACT-IEX-F2 ',FACT,IEX,
      !     1               (FLD2(I,1),I=1,ILG)
      !
      !
    ELSE
      CALL GGASPN(COEF1,LRS,LM,KSYM,FLD1,ILG,ILATH, &
                  COA,W,KHEM,ALP,EPSI,              &
                  LRS,LA,WRK1,WRK2,WRKA,NLAT,1)

      IF(QFILT)  THEN
        CALL SMTH2(COEF1,LRS,LRA,LM,KHEM,KSYM,IEX,FACT,FACMID)
        WRITE(6,*) ' GGFILN--IT-IEX-FACT-FACMID ',IT,IEX,FACT,FACMID
      ENDIF
      CALL SPAGGN(FLD1,ILG,ILATH,COA,KHEM,COEF1,   &
                  LRS,LM,KSYM,ALP,EPSI,            &
                  LRS,LA,WRK1,WRK2,WRKA,NLAT,1)
    ENDIF

    deallocate(COA)
    deallocate(W)
    deallocate(SIA)
    deallocate(RAD)
    deallocate(WOCS)
    deallocate(DUM1)
    deallocate(DUM2)
    deallocate(DUM3)
    deallocate(LRS)
    deallocate(LRA)
    deallocate(EPSI)
    deallocate(COEF1)
    deallocate(COEF2)
    deallocate(ALP)
    deallocate(DALP)
    deallocate(WRK1)
    deallocate(WRK2)
    deallocate(WRKA)
    deallocate(WRKB)
    deallocate(WRKC)

  end subroutine ggfiln

  !--------------------------------------------------------------------------
  ! epsil2 (private) (this routine is also in 'rmnlib')
  !--------------------------------------------------------------------------
  subroutine epsil2(EPSI,LALP,LM,KHEM)
    !
    !:Purpose: CALCULATES EPSILON(N,M) = SQRT((N**2-M**2)/(4*N**2 - 1))
    !           * FOR N FROM 0 TO LALP(M)-1, AND M FROM 0 TO LM-1.
    !           * EPSILON IS A FIELD OF CONSTANTS USED IN THE SPECTRAL MODELS.
    !
    !     *****   OCT 1975  -  JOHN D. HENDERSON  ****
    !
    implicit none

    !Arguments:
    real,    intent(out) :: epsi(:)
    integer, intent(in)  :: lalp(:)
    integer, intent(in)  :: LM ! dimension of vectors
    integer, intent(in)  :: KHEM ! HEMISPHERE, 1=N, 2=S, 0=G

    !Locals:
    integer :: M, MN, MR, MS, MULT
    integer :: N, NS, N1
    integer :: LR
    real    :: FNUM, FDEN

    MULT = 1
    IF(KHEM.NE.0) MULT=2

    MR = 0
    DO M=1,LM
      MS=M-1
      N1=1
      IF(MS.EQ.0) N1=2
      LR = LALP(M)*MULT
      DO N=N1,LR
        MN = MR+N
        NS=MS+N-1
        FNUM=real(NS**2 - MS**2)
        FDEN=real(4*NS**2 - 1)
        EPSI(MN) = SQRT(FNUM/FDEN)
      end DO
      MR = MR+LR
    end DO

    EPSI(1) = 0.

  end subroutine epsil2

  !--------------------------------------------------------------------------
  ! gwaqdn (private)
  !--------------------------------------------------------------------------
  subroutine gwaqdn(Q,D,LRQ,LRD,LM,UGG,VGG,ILG,ILATH,COA,SIA,  &
                    WOCS,KHEM,ALP,DALP,EPSI,LALP,LA,WRKS,WRKL, &
                    WRKA,WRKB,WRKC,CONV,NLAT,NKNIV)
    !
    !:Purpose: * CONVERTS GAUSSIAN GRIDS OF U,V IN UGG,VGG(ILG,NLAT).
    !          * TO SPECTRAL COEFFICIENTS OF VORTICITY Q(LRQ,LM)
    !          *  AND DIVERGENCE D(LRD,LM).
    !          * IF GLOBAL, NLAT=2*ILATH.  IF HEMISPHERIC, NLAT=ILATH.
    !
    !     *****   OCT 1975  -  JOHN D. HENDERSON  ****
    !
    !
    !     * REVISION 1 : C.BEAUDOIN NOV. 85
    !     *            : UTILISATION DE FFT91A AU LIEU DE FFGFW2
    !     * REVISION 2 : C.CHARETTE RPN MAR 86
    !     *            : DIMENSIONS DES CHAMPS,REMPLACER LES APPELS A SCOF2
    !     * REVISION 3   P. SARRAZIN  M. VALIN   JUIN 86
    !                    CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
    !                    NIVEAUX ET ITEMS.
    !
    !     EX : SI ON VEUT Q ET D EN (1/SEC)
    !          CONV= 1./RAYON DE LA TERRE
    !                SI LES VENTS A L'ENTREE SONT EN (M/S)
    !          CONV= FACTEUR DE CONVERSION DE NOEUDS A (M/S)/RAYON DE LA TER
    !                SI LES VENTS A L'ENTREE SONT EN (NOEUDS)
    !
    !     * FAST FOURIER TRANSFORM REQUIRES THAT ILG>8 BE FACTORIZABLE
    !     *                                   P    Q     R
    !     * IN THE FORM :          ILG   =  2  * 3   * 5
    implicit none

    !Arguments:
    real, intent(in) :: conv ! FACTEUR DE CONVERSION
    integer, intent(in) :: NLAT  ! NOMBRE DE LATITUDE DU FICHIER
    integer, intent(in) :: NKNIV ! NOMBRE DE NIVEAU DE L'USAGER
    integer, intent(in) :: KHEM  ! 0 = GLOBAL,  1 = N HEM ONLY,  2 = S HEM ONLY.
    integer, intent(in) :: LM
    integer, intent(in) :: ILG
    integer, intent(in) :: ILATH
    integer, intent(in) :: LA
    real, intent(out) :: Q(LA,NKNIV)
    real, intent(out) :: D(LA,NKNIV)
    real, intent(in) :: WRKL(:)
    real, intent(in) :: WRKA(:)
    real, intent(in) :: WRKB(:)
    real, intent(in) :: WRKC(:)
    real, intent(inout) :: UGG(ILG,NLAT,NKNIV)
    real, intent(inout) :: VGG(ILG,NLAT,NKNIV)
    real, intent(out) :: ALP(:) ! WORK FIELD FOR LEGENDRE POLYNOMIALS
    real, intent(in) :: DALP(:) ! FOR THE N-S DERIVATIVES OF ALP
    real, intent(in) :: EPSI(:) ! FIELD OF CONSTANTS THE SAME SIZE AS ALP.
    real, intent(in) :: COA(ILATH) ! THE COSINES OF THE COLATITUDE (N TO S).
    real, intent(in) :: WOCS(ILATH) ! (GAUSSIAN WEIGHTS)/COS(COLAT) (N TO S).
    real, intent(in) :: WRKS(:) ! CHAMP DE TRAVAIL DONT LA DIMENSION DOIT ETRE: MAX(LA,ILG+2) MOTS COMPLEXES
    real, intent(in) :: SIA(ILATH)
    integer, intent(in) :: LALP(LM)
    integer, intent(in) :: LRQ(LM)
    integer, intent(in) :: LRD(LM)

    !Locals:
    integer :: I, K, IH, ILP, ILGH, IHGG, NH
    real    :: CON, WEIGHT, SINLAT

    !     * INITIAL CONSTANTS. SET Q,D TO ZERO.
    ILGH=ILG/2
    ILP=1
    IF(KHEM.NE.0) ILP=LA+1

    DO K=1,NKNIV
      DO I = 1,LA
        Q(I,K) = (0.0,0.0)
        D(I,K) = (0.0,0.0)
      end DO
    end DO

    !     * THE NORTHERN HEMISPHERE IS DONE FIRST, FOLLOWED BY THE
    !     * SOUTHERN HEMISPHERE. EITHER CAN BE OMITTED IF NOT NEEDED.
    !     * NH=1 FOR NORTHERN HEMISPHERE, NH=2 FOR SOUTHERN HEMISPHERE.
    DO NH=1,2
      IF(NH.EQ.1.AND.KHEM.EQ.2) cycle
      IF(NH.EQ.2.AND.KHEM.EQ.1) cycle
      !     * LATITUDE LOOP IN ONE HEMISPHERE.
      !     *  IH  COUNTS FROM THE POLE TO THE EQUATOR.
      DO IH=1,ILATH
        !     *  IHGG  COUNTS FROM BOTTOM TO TOP OF GAUSSIAN GRID.
        IHGG=IH
        IF(NH.EQ.1.AND.KHEM.EQ.1)  IHGG=ILATH+1-IH
        IF(NH.EQ.1.AND.KHEM.EQ.0)  IHGG=ILATH+1-IH+ILATH

        IF(NH.EQ.1)  SINLAT= COA(IH)
        IF(NH.EQ.2)  SINLAT=-COA(IH)

        WEIGHT=WOCS(IH)
        !     * IF GRIDS ARE HEMISPHERIC, DOUBLE ALL COEFF IN Q AND D.
        IF(KHEM .NE. 0 ) WEIGHT = 2.0  * WEIGHT

        CON=SIA(IH)*CONV

        !     * COMPUTE ALP,DALP AND REORDER ROWS IF GRIDS ARE HEMISPHERIC.
        CALL ALPNM2(ALP,LALP,LM,SINLAT,EPSI,KHEM)
        CALL ALPDR2(DALP,ALP,LALP,LM,SINLAT,EPSI,KHEM)
        IF(KHEM.NE.0)  CALL ALPAS2( ALP,LA,LRD,LRQ,LM,WRKL)
        IF(KHEM.NE.0)  CALL ALPAS2(DALP,LA,LRD,LRQ,LM,WRKL)

        !     * TERMS DEPENDING ON U.
        DO K=1,NKNIV
          DO I=1,ILG
            UGG(I,IHGG,K)=UGG(I,IHGG,K)*CON
          end DO

          CALL MOVLEV (UGG(1,IHGG,K),WRKC,ILG)
          CALL FFT91A (WRKC,WRKS,1,ILG,-1)
          CALL FASP2(Q(1,K),LRQ,LM,WRKC,DALP(ILP),LALP, WEIGHT)
          CALL EWFDR2(WRKA,WRKB     ,WRKC,ILGH,1,LM,1., 0)
          CALL FASP2(D(1,K),LRD,LM,WRKA,ALP,LALP, WEIGHT)
          !     * TERMS DEPENDING ON V.
          DO I=1,ILG
            VGG(I,IHGG,K)=VGG(I,IHGG,K)*CON
          end DO

          CALL MOVLEV (VGG(1,IHGG,K),WRKC,ILG)
          CALL FFT91A (WRKC,WRKS,1,ILG,-1)
          CALL FASP2(D(1,K),LRD,LM,WRKC,DALP,LALP,-WEIGHT)
          CALL EWFDR2(WRKA,WRKB     ,WRKC,ILGH,1,LM,1., 0)
          CALL FASP2(Q(1,K),LRQ,LM,WRKA,ALP(ILP),LALP, WEIGHT)
        end DO
      end DO
    end DO

  end subroutine gwaqdn

  !--------------------------------------------------------------------------
  ! smth2 (private)
  !--------------------------------------------------------------------------
  subroutine smth2(SC,LRS,LRA,LM,KHEM,KSYM,IEX,FACT,FACMID)
    !
    !:Purpose: APPLIES SPECTRAL SMOOTHER TO SPECTRAL COEFFICIENTS
    !          FILTER IS OF THE FORM
    !          SC(I) = SC(I)*EXP(-(CONST*(L*(L+1))**IEX))
    !          WHERE CONST IS CALCULATED SUCH THAT THE HIGHEST WAVENUMBER
    !          RETAINED IN THE TRUNCATION IS REDUCED TO THE RATIO FACT
    !          OF ITS ORIGINAL VALUE.
    !

    implicit none

    !Arguments:
    real,    intent(out) :: SC(:)
    integer, intent(in)  :: LRS(:)
    integer, intent(in)  :: LRA(:)
    integer, intent(in)  :: LM
    integer, intent(in)  :: KHEM
    integer, intent(in)  :: KSYM
    integer, intent(in)  :: IEX
    real,    intent(in)  :: FACT
    real,    intent(out) :: FACMID

    !Locals:
    integer :: NSMAX, MRA, LMA, JRA,JRS, MRS, MN, N, NS, M
    real :: FNSMAX, EXPMAX, CONST, NSMID, FNSMID, EXPMID, FNS1

    IF (FACT.GE.1.0.OR.FACT.LE.1.0E-30) WRITE (6,600) FACT
600 FORMAT (' FILTER RATIO OUT OF RANGE 0.0000001 TO 1.0, NO FILTERING DONE ',E15.5)

    IF (FACT.GE.1.0.OR.FACT.LE.1.0E-30) RETURN

    !   CALCULATE VALUE OF CONST
    NSMAX = (LM-1) + (LRS(LM)-1)
    IF (KHEM.NE.0) NSMAX = NSMAX + LRS(LM)
    FNSMAX = REAL(NSMAX*(NSMAX+1))
    EXPMAX = FNSMAX**IEX
    CONST = ABS(LOG(FACT)/EXPMAX)
    NSMID = NSMAX/2
    FNSMID = REAL(NSMID*(NSMID+1))
    EXPMID = FNSMID**IEX
    FACMID = EXP(-CONST*EXPMID)

    IF (KSYM.lt.0) then
      !   ANTISYMMETRIC CASE
      MRA = 0
      LMA = LM
      IF (LRA(LM).EQ.0) LMA = LM - 1
      DO M=1,LMA
        JRA = LRA(M)
        DO N=1,JRA
          MN = N + MRA
          NS = (M-1) + (N-1)
          IF (KHEM.NE.0) NS = NS + N
          FNS1 = REAL(NS*(NS+1))
          SC(MN) = SC(MN)*EXP(-CONST*FNS1**IEX)
        end DO
        MRA = MRA + JRA
      end DO
    else
      !   SYMMETRIC CASE
      MRS = 0
      DO M=1,LM
        JRS = LRS(M)
        DO N=1,JRS
          MN = N + MRS
          NS = (M-1) + (N-1)
          IF (KHEM.NE.0) NS = NS + N-1
          FNS1 = REAL(NS*(NS+1))
          SC(MN) = SC(MN)*EXP(-CONST*FNS1**IEX)
        end DO
        MRS = MRS + JRS
      end DO
    end IF

  end subroutine smth2

  !--------------------------------------------------------------------------
  ! qdagwn (private)
  !--------------------------------------------------------------------------
  subroutine qdagwn(UGG,VGG,ILG,ILATH,Q,D,LRQ,LRD,LM,COA,SIA,KHEM, &
                    ALP,DALP,EPSI,LALP,LA,WRKS,WRKL,               &
                    WRKA,WRKB,WRKC,CONV,NLAT,NKNIV)
    !
    !:Purpose: CONVERTS SPECTRAL COEFFICIENTS OF VORTICITY  Q(LRQ,LM)
    !          AND DIVERGENCE D(LRD,LM)
    !          TO GAUSSIAN GRIDS OF U,V IN UGG,VGG(ILG,NLAT)
    !
    !     * EX.  SI Q, D SONT EN (1/SEC) ALORS
    !     *      CONV = RAYON DE LA TERRE POUR OBTENIR U, V EN (M/S)
    !     *      CONV = RAYON DE LA TERRE * FACTEUR DE CONV DE (M/S) A
    !     *             NOEUDS POUR OBTENIR U, V EN NOEUDS
    !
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
    implicit none

    !Arguments:
    real,    intent(in)  :: conv ! FACTEUR DE CONVERSION
    integer, intent(in)  :: NLAT  ! NOMBRE DE LATITUDE DU FICHIER
    integer, intent(in)  :: NKNIV ! NOMBRE DE NIVEAU DE L'USAGER
    integer, intent(in)  :: KHEM  ! 0 = GLOBAL,  1 = N HEM ONLY,  2 = S HEM ONLY.
    integer, intent(in)  :: LM
    integer, intent(in)  :: ILG
    integer, intent(in)  :: ILATH
    integer, intent(in)  :: LA
    real,    intent(in)  :: Q(LA,NKNIV)
    real,    intent(in)  :: D(LA,NKNIV)
    real,    intent(in)  :: WRKS(:) ! CHAMP DE TRAVAIL DONT LA DIMENSION DOIT ETRE: MAX(LA,ILG+2) MOTS COMPLEXES
    real,    intent(in)  :: WRKL(:) ! UN CHAMP DE TRAVAIL DONT LA DIMENSION DOIT ETRE: MAX(LA,ILG+2) MOTS COMPLEXES
    real,    intent(out) :: WRKA(:)
    real,    intent(in)  :: WRKB(:)
    real,    intent(in)  :: WRKC(:)
    real,    intent(inout) :: UGG(ILG,NLAT,NKNIV)
    real,    intent(inout) :: VGG(ILG,NLAT,NKNIV)
    real,    intent(out) :: ALP(:)  ! WORK FIELD FOR LEGENDRE POLYNOMIALS
    real,    intent(out) :: DALP(:) ! FOR THE N-S DERIVATIVES OF ALP
    real,    intent(in)  :: EPSI(:) ! FIELD OF CONSTANTS THE SAME SIZE AS ALP.
    real,    intent(in)  :: COA(ILATH) ! THE COSINES OF THE COLATITUDE (N TO S).
    !real,    intent(in)  :: WOCS(ILATH) ! (GAUSSIAN WEIGHTS)/COS(COLAT) (N TO S).
    real,    intent(in)  :: SIA(ILATH) ! SINUS DES COLATITUDES (N VERS S)
    integer, intent(in)  :: LALP(LM)
    integer, intent(in)  :: LRQ(LM)
    integer, intent(in)  :: LRD(LM)

    !Locals:
    integer :: M, MN, MR, MULT
    integer :: N, NH, NR, NS
    integer :: I, K, L, ILGH, ILP, KM1, IH, IHGG
    real    :: SINLAT, FNS1

    !     * INITIAL CONSTANTS
    ILGH=ILG/2
    ILP=1
    IF(KHEM.NE.0) ILP=LA+1
    MULT=1
    IF(KHEM.NE.0)  MULT=2
    KM1 = ILGH + 2

    !     * THE NORTHERN HEMISPHERE IS DONE FIRST, FOLLOWED BY THE
    !     * SOUTHERN HEMISPHERE. EITHER CAN BE OMITTED IF NOT NEEDED.
    !     * NH=1 FOR NORTHERN HEMISPHERE, NH=2 FOR SOUTHERN HEMISPHERE.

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

        IF(NH.EQ.1)  SINLAT= COA(IH)
        IF(NH.EQ.2)  SINLAT=-COA(IH)

        !     * COMPUTE ALP,DALP AND REORDER ROWS IF GRIDS ARE HEMISPHERIC.
        CALL ALPNM2(ALP,LALP,LM,SINLAT,EPSI,KHEM)
        CALL ALPDR2(DALP,ALP,LALP,LM,SINLAT,EPSI,KHEM)

        FNS1=0.
        MR=0
        DO M=1,LM
          NR=LALP(M)*MULT
          DO N=1,NR
            MN=MR+N
            NS=M+N-2
            IF(NS.NE.0)  FNS1= 1./REAL(NS*(NS+1))
            ALP(MN)=-FNS1*ALP(MN)
            DALP(MN)=-FNS1*DALP(MN)
          end DO
          MR=MR+NR
        end DO

        IF(KHEM.NE.0)  CALL ALPAS2( ALP,LA,LRD,LRQ,LM,WRKL)
        IF(KHEM.NE.0)  CALL ALPAS2(DALP,LA,LRD,LRQ,LM,WRKL)

        !     * THE  U  COMPONENT
        DO K=1,NKNIV
          CALL SPAF2(WRKB,Q(1,K),LRQ,LM,DALP(ILP),LALP)
          CALL SPAF2(WRKC,D(1,K),LRD,LM, ALP     ,LALP)
          CALL EWFDR2(WRKA,WRKB,WRKC,ILGH,1,LM,1.,-1)

          DO L=LM+1,KM1-1
            WRKA(L) = (0.0,0.0)
          end DO

          CALL FFT91A (WRKA,WRKS,1,ILG,+1)
          CALL MOVLEV (WRKA,UGG(1,IHGG,K),ILG)

          DO I=1,ILG
            UGG(I,IHGG,K) = UGG(I,IHGG,K)*CONV/SIA(IH)
          end DO

          !     * THE  V  COMPONENT
          CALL SPAF2(WRKB,D(1,K),LRD,LM,DALP     ,LALP)
          CALL SPAF2(WRKC,Q(1,K),LRQ,LM, ALP(ILP),LALP)
          CALL EWFDR2(WRKA,WRKB,WRKC,ILGH,1,LM,1.,+1)

          DO L=LM+1,KM1-1
            WRKA(L) = (0.0,0.0)
          end DO

          CALL FFT91A(WRKA,WRKS,1,ILG,+1)
          CALL MOVLEV(WRKA,VGG(1,IHGG,K),ILG)

          DO I=1,ILG
            VGG(I,IHGG,K) = VGG(I,IHGG,K)*CONV/SIA(IH)
          end DO
        end DO
      end DO
    end DO

  end subroutine qdagwn

  !--------------------------------------------------------------------------
  ! ggaspn (private)
  !--------------------------------------------------------------------------
  subroutine ggaspn(P,LR,LM,KSM,GG,ILG,ILATH,COA,W,KHEM,        &
                    ALP,EPSI,LALP,LA,WRKS,WRKL,WRKA,NLAT,NKNIV)
    !
    !:Purpose: * SPECTRAL ANALYSIS OF GAUSSIAN GRID GG.
    !          * PUTS SPECTRAL COEFFICIENTS INTO P(LR,LM) AS FOLLOWS
    !          *   THERE IS LM EAST-WEST WAVES FROM M=0 TO LM-1
    !          *   FOR EACH M THERE IS LR(M) COMPLEX COEFFICIENTS.
    !          * IF GLOBAL GG=(ILG,ILATH*2), OTHERWISE GG=(ILG,ILATH).
    !          * LONGITUDE IS ZERO AT LEFT OF GG AND INCREASES EASTWARD
    !          * LATITUDE IS SOUTHERN MOST AT BOTTOM OF GG AND INCREASES NORTHWAR
    !
    !     *****   OCT 1975  -  JOHN D. HENDERSON  ****
    !
    !     * FAST FOURIER TRANSFORM REQUIRES THAT ILG BE FACTORIZABLE
    !     *                                   P    Q     R
    !     * IN THE FORM :          ILG   =  2  * 3   * 5
    !     * ILG MUST BE > 8
    !
    !     * WARNING - KHEM AND KSM MUST BE BOTH ZERO OR BOTH NON-ZERO.
    !     *         - ANTISYMMETRIC FIELDS ANALYSED FROM A HEMISPHERE
    !     *           WILL ALWAYS HAVE A MEAN OF ZERO.
    !
    !     * REVISION 1 : C.BEAUDOIN NOV. 85
    !     *            : UTILISATION DE FFT91A AU LIEU DE FFWFG2
    !       REVISION 2:
    !                   P. SARRAZIN  M. VALIN   JUIN 86
    !                   CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
    !                   NIVEAUX ET ITEMS.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: LA
    integer, intent(in) :: NKNIV ! NOMBRE DE NIVEAU DE L'USAGER
    real,    intent(out) :: P(LA,NKNIV)
    integer, intent(in) :: LM
    integer, intent(in) :: LR(LM)
    integer, intent(in) :: KSM ! +1=SYMMETRIC,  0=GLOBAL,  -1=ANTISYMMETRIC
    integer, intent(in) :: ILG
    integer, intent(in) :: NLAT  ! NOMBRE DE LATITUDE DU FICHIER
    real,    intent(in) :: GG(ILG,NLAT,NKNIV)
    integer, intent(in) :: ILATH
    real,    intent(in) :: COA(ILATH) ! COSINES OF THE COLATITUDE (N TO S).
    real,    intent(in) :: W(ILATH) ! GAUSSIAN WEIGHTS (N HEM, N TO S).
    integer, intent(in) :: KHEM ! 0 = GLOBAL,  1 = N HEM ONLY,  2 = S HEM ONLY.
    real,    intent(out) :: ALP(:) ! WORK FIELD FOR LEGENDRE POLYNOMIALS.
    real,    intent(in) :: EPSI(:) ! FIELD OF CONSTANTS THE SAME SIZE AS ALP.
    integer, intent(in) :: LALP(LM)
    real,    intent(in) :: WRKS(:) ! DOIT AVOIR UNE DIMENSION D'AU MOINS (ILG+1)
    real,    intent(in) :: WRKL(:) ! WORK ARRAY OF LENGTH  LA  COMPLEX WORDS (ON DOIT S'ASSURER QUE WRKL A UNE DIMENSION D'AU MOINS (ILG+2))
    real,    intent(in) :: WRKA(:)

    !Locals:
    integer :: I, K, ILGH, MAXF, ILP, IH, NH, IHGG
    real    :: W2, SINLAT

    !     * CALCULATE CONSTANTS AND SET P TO ZERO.
    ILGH=ILG/2
    MAXF=LM-1
    ILP=1
    IF(KSM.LT.0)  ILP=LA+1

    DO K=1,NKNIV
      DO I=1,LA
        P(I,K)=(0.0,0.0)
      end DO
    end DO

    IF(KHEM.EQ.0) THEN
      W2=1.0
    ELSE
      W2=2.0
    ENDIF

    !     * THE NORTHERN HEMISPHERE IS DONE FIRST, FOLLOWED BY THE
    !     * SOUTHERN HEMISPHERE. EITHER CAN BE OMITTED IF NOT NEEDED.
    !     * NH=1 FOR NORTHERN HEMISPHERE, NH=2 FOR SOUTHERN HEMISPHERE.

    DO NH=1,2
      IF(NH.EQ.1.AND.KHEM.EQ.2) cycle
      IF(NH.EQ.2.AND.KHEM.EQ.1) cycle

      !     * LATITUDE LOOP IN ONE HEMISPHERE.
      !     *  IH  COUNTS FROM THE POLE TO THE EQUATOR.
      DO IH=1,ILATH
        !     *  IHGG  COUNTS FROM BOTTOM TO TOP OF GAUSSIAN GRID.
        IHGG=IH
        IF(NH.EQ.1.AND.KHEM.EQ.1) IHGG=ILATH+1-IH
        IF(NH.EQ.1.AND.KHEM.EQ.0) IHGG=ILATH+1-IH+ILATH

        IF(NH.EQ.1) SINLAT= COA(IH)
        IF(NH.EQ.2) SINLAT=-COA(IH)

        CALL ALPNM2(ALP,LALP,LM,SINLAT,EPSI,KSM)
        IF(KHEM.NE.0) CALL ALPAS2( ALP, LA, LALP, LR, LM, WRKL )

        DO K=1,NKNIV
          CALL MOVLEV(GG(1,IHGG,K),WRKA,ILG)
          CALL FFT91A(WRKA,WRKS,1,ILG,-1)
          CALL FASP2(P(1,K),LR,LM,WRKA,ALP(ILP),LALP,W2*W(IH))
        end DO
      end DO
    end DO

  end subroutine ggaspn

  !--------------------------------------------------------------------------
  ! spaggn (private)
  !--------------------------------------------------------------------------
  subroutine spaggn(GG,ILG,ILATH,COA,KHEM,P,LR,LM,KSM,         &
                    ALP,EPSI,LALP,LA,WRKS,WRKL,WRKA,NLAT,NKNIV)
    !
    !:Purpose: PRODUCES GAUSSIAN GRID FROM SPECTRAL COEFF IN P(LR,LM).
    !            THERE IS LM EAST-WEST WAVES FROM M=0 TO LM-1
    !            FOR EACH M THERE IS LR(M) COMPLEX COEFFICIENTS.
    !          IF GLOBAL GG=(ILG,ILATH*2), OTHERWISE GG=(ILG,ILATH).
    !          LONGITUDE IS ZERO AT LEFT OF GG AND INCREASES EASTWARD
    !          LATITUDE IS SOUTHERN MOST AT BOTTOM OF GG AND INCREASES NORTHWAR
    !          LEFT COLUMN IS COPIED INTO THE RIGHT COLUMN.
    !
    !     *****   OCT 1975  -  JOHN D. HENDERSON  ****
    !
    !     * REVISION 1 : C.BEAUDOIN NOV. 85
    !     *            : UTILISATION DE FFT91A AU LIEU DE FFGFW2
    !     * REVISION 2 -  P. SARRAZIN  M. VALIN   JUIN 86
    !                  CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
    !                  NIVEAUX ET ITEMS.
    !
    !     * FAST FOURIER TRANSFORM REQUIRES THAT ILG BE FACTORIZABLE
    !     *                                   P    Q     R
    !     * IN THE FORM :          ILG   =  2  * 3   * 5
    !     * ILG MUST BE > 8
    !
    implicit none

    !Arguments:
    integer, intent(in)  :: ILG
    integer, intent(in)  :: NLAT  ! NOMBRE DE LATITUDE DU FICHIER
    integer, intent(in)  :: NKNIV ! NOMBRE DE NIVEAU DE L'USAGER
    real,    intent(in)  :: GG(ILG,NLAT,NKNIV)
    integer, intent(in)  :: ILATH
    real,    intent(in)  :: COA(ILATH) ! COSINES OF THE COLATITUDE (N TO S).
    integer, intent(in)  :: KHEM ! 0 = GLOBAL,  1 = N HEM ONLY,  2 = S HEM ONLY.
    integer, intent(in)  :: LA
    real,    intent(out) :: P(LA,NKNIV)
    integer, intent(in)  :: LM
    integer, intent(in)  :: LR(LM)
    integer, intent(in)  :: KSM ! +1=SYMMETRIC,  0=GLOBAL,  -1=ANTISYMMETRIC
    real,    intent(out) :: ALP(:) ! WORK FIELD FOR LEGENDRE POLYNOMIALS.
    real,    intent(in)  :: EPSI(:) ! FIELD OF CONSTANTS THE SAME SIZE AS ALP.
    integer, intent(in)  :: LALP(LM)
    real,    intent(in)  :: WRKS(:) ! DOIT AVOIR UNE DIMENSION D'AU MOINS (ILG+1)
    real,    intent(in)  :: WRKL(:) ! WORK ARRAY OF LENGTH  LA  COMPLEX WORDS (ON DOIT S'ASSURER QUE WRKL A UNE DIMENSION D'AU MOINS (ILG+2))
    real,    intent(out) :: WRKA(:)

    !Locals:
    integer :: K, L, ILGH, MAXF, ILP, NH, IH, IHGG
    real :: SINLAT

    !     * CALCULATE CONSTANTS.
    ILGH=ILG/2
    MAXF=LM-1
    ILP=1
    IF(KSM.LT.0) ILP=LA+1

    !     * THE NORTHERN HEMISPHERE IS DONE FIRST, FOLLOWED BY THE
    !     * SOUTHERN HEMISPHERE. EITHER CAN BE OMITTED IF NOT NEEDED.
    !     * NH=1 FOR NORTHERN HEMISPHERE, NH=2 FOR SOUTHERN HEMISPHERE.
    DO NH=1,2
      IF(NH.EQ.1.AND.KHEM.EQ.2) cycle
      IF(NH.EQ.2.AND.KHEM.EQ.1) cycle

      !     * LATITUDE LOOP IN ONE HEMISPHERE.
      !     *  IH  COUNTS FROM THE POLE TO THE EQUATOR.
      DO IH=1,ILATH

        !     *  IHGG  COUNTS FROM BOTTOM TO TOP OF GAUSSIAN GRID.
        IHGG=IH
        IF(NH.EQ.1.AND.KHEM.EQ.1)  IHGG=ILATH+1-IH
        IF(NH.EQ.1.AND.KHEM.EQ.0)  IHGG=ILATH+1-IH+ILATH

        IF(NH.EQ.1)  SINLAT= COA(IH)
        IF(NH.EQ.2)  SINLAT=-COA(IH)

        CALL ALPNM2(ALP,LALP,LM,SINLAT,EPSI,KSM)
        IF(KHEM.NE.0) CALL ALPAS2( ALP, LA, LALP, LR, LM, WRKL )

        DO K=1,NKNIV

          !     ON REMPLIT WRKL AVEC DES ZEROS EN PREVISION DU "CALL FFT91A"
          DO L=2*LM+1,ILG+2
            WRKA(L) = 0.0
          end DO

          CALL SPAF2(WRKA,P(1,K),LR,LM,ALP(ILP),LALP)
          !     CALL FFGFW2(GG(1,IHGG,K),ILG,WRKA,ILGH,MAXF,ILG,WRKS,1)
          CALL FFT91A (WRKA,WRKS,1,ILG,+1)
          CALL MOVLEV (WRKA,GG(1,IHGG,K),ILG)
        end DO
      end DO
    end DO

  end subroutine spaggn

  !--------------------------------------------------------------------------
  ! hagg (private)
  !--------------------------------------------------------------------------
  subroutine hagg(gG,GGH,NLONG,ILATH,NLATG,NHEM)
    !
    !:Purpose: TRANSFERS ONE HEMISPHERIC GAUSSIAN GRID GG(NLONG,ILATH)
    !          TO THE CORRESPONDING HEMISPHERE OF THE FULL GAUSSIAN GRID
    !          GG(NLONG,ILATH*2).
    !
    !
    !****   NOV 1975  -  JOHN D. HENDERSON  ****
    !
    ! INPUT GRID IS N HEM IF NHEM=1, S HEM IF NHEM=2.
    ! IF NHEM=0 THE INPUT GRID IS TAKEN TO BE GLOBAL, AND BOTH
    !  HEMISPHERES ARE TRANSFERRED TO GG.
    !
    implicit none

    !Arguments:
    integer, intent(in)  :: ILATH
    integer, intent(in)  :: NLONG
    integer, intent(in)  :: NLATG
    real,    intent(out) :: GG(NLONG,NLATG)
    real,    intent(in)  :: GGH(NLONG,ILATH)
    integer, intent(in)  :: NHEM ! 0 = GLOBAL,  1 = N HEM ONLY,  2 = S HEM ONLY.

    !Locals:
    integer :: J, N, JT, JMAX

    JMAX=ILATH
    IF(NHEM.EQ.0) JMAX=ILATH*2

    DO J=1,JMAX
      JT=J
      IF(NHEM.EQ.1) JT=ILATH+J

      DO N=1,NLONG
        GG(N,JT)=GGH(N,J)
      end DO
    end DO

  end subroutine hagg

  !--------------------------------------------------------------------------
  ! ggsym (private)
  !--------------------------------------------------------------------------
  subroutine ggsym(GLL,NLONG,ILATH,NLATG,EQVAL,NHEM,KSM)
    !
    !:Purpose: GIVEN VALUES IN ONE HALF OF A LAT-LONG GRID GLL(NLONG,ILATH*2)
    ! THIS SUBR FILLS THE OTHER HEMISPHERE ACCORDING TO THE SYMMETRY
    ! ASKED FOR (KSM=+1 SYMMETRICAL, KSM=-1  ANTISYMMETRICAL).
    ! IF KSM=0, OR NHEM=0  THE OTHER HEMISPHERE IS OMITTED.
    !
    ! ANTI-SYMMETRY IS COMPUTED ABOUT THE EQUATORIAL VALUE EQVAL.
    ! (EQVAL IS NOT USED IN THE SYMMETRICAL CASE)
    !
    ! INPUT NHEM...1 = NORTHERN HEM,  2 = SOUTHERN HEM.
    !
    !****   NOV 1975  -  JOHN D. HENDERSON  ****
    !
    implicit none

     !Arguments:
    integer, intent(in) :: NLONG
    integer, intent(in) :: NLATG
    real,   intent(out) :: GLL(NLONG,NLATG)
    integer, intent(in) :: ILATH
    real,    intent(in) :: eqval
    integer, intent(in) :: NHEM ! 0 = GLOBAL,  1 = N HEM ONLY,  2 = S HEM ONLY.
    integer, intent(in) :: KSM ! +1=SYMMETRIC,  0=GLOBAL,  -1=ANTISYMMETRIC

    !Locals:
    integer :: I, J, JT, JF

    IF(NHEM.EQ.0) RETURN
    IF(KSM.EQ.0) RETURN

    DO J=1,ILATH
      JT=J
      JF=NLATG+1-J
      IF(NHEM.EQ.2) JT=JF
      IF(NHEM.EQ.2) JF=J

      ! OTHER HEMISPHERE SYMMETRIC.
      IF(KSM.eq.+1) then
        DO I=1,NLONG
          GLL(I,JT)=GLL(I,JF)
        end DO

      ! OTHER HEMISPHERE ANTISYMMETRIC.
      else IF(KSM.NE.-1) then
        cycle
      else
        DO I=1,NLONG
          GLL(I,JT)=EQVAL-(GLL(I,JF)-EQVAL)
        end DO
      end IF
    end DO

  end subroutine ggsym

  !--------------------------------------------------------------------------
  ! hapnm (private)
  !--------------------------------------------------------------------------
  subroutine hapnm(fLD, ILG, NLATG, LEVMB, NLEV)
    !
    !Purpose: SUBROUTINE HAPNM CONVERTS THE THREE HEIGHT FIELDS IT
    !         FINDS IN THE ARRAY FLD INTO A MEAN SEA LEVEL PRESSURE
    !         FIELD AND STORES THAT PRESSURE IN THE FIRST OF THE 3
    !         FIELDS IN THE ARRAY FLD. THIS CODE HAS BEEN ADAPTED
    !         FROM THE PROGRAM TRIALF.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: ILG
    integer, intent(in) :: NLATG
    integer, intent(in) :: NLEV
    real,    intent(inout) :: FLD(ILG, NLATG, 3)
    integer, intent(in) :: LEVMB(NLEV)

    !Locals:
    integer :: I, J
    REAL :: P1, P2, P3, Z1, Z2, Z3, ZX

    P1 = LOG(real(LEVMB(2)))
    P2 = LOG(real(LEVMB(1)))
    P3 = LOG(real(LEVMB(3)))
    ZX = 0
    DO J=1, NLATG
      DO I=1, ILG
        Z1 = FLD(I, J, 2)
        Z2 = FLD(I, J, 1)
        Z3 = FLD(I, J, 3)
        FLD(I, J, 1) = EXP(PCALC(ZX, Z1, Z2, Z3, P1, P2, P3))
      end DO
    end DO

  end subroutine hapnm

  !--------------------------------------------------------------------------
  ! pcalc (private)
  !--------------------------------------------------------------------------
  function pcalc(zx,Z1,Z2,Z3,P1,P2,P3) result(calculation)
    !
    !:Purpose: THIS RETURNS AN ALOG(PRESSURE) AT A KNOWN HEIGHT (ZX) GIVEN TWO
    !          LOG(PRESSURE) LEVELS (Z1,P1) AND (Z3,P3) WITH A THIRD GIVEN
    !          INTERNAL/EXTERNAL POINT (Z2,P2) CLOSE TO THE UNKNOWN POINT.
    !          ZX SHOULD BE INTERNAL TO P1,P2,P3 FOR BEST RESULTS.
    !          *NOTE* ZX MUST NOT EQUAL Z1 OR Z3.
    !
    !     R.S.HONE JUNE 1979.
    !
    implicit none

    !Arguments:
    real, intent(in) :: zx
    real, intent(in) :: Z1
    real, intent(in) :: Z2
    real, intent(in) :: Z3
    real, intent(in) :: P1
    real, intent(in) :: P2
    real, intent(in) :: P3
    ! Result:
    real :: calculation

    !Locals:
    REAL :: A,B,C

    A = (Z2-Z1)/(P1-P2) - (Z3-Z2)/(P2-P3)
    B = A*(P1+P3) + Z1 - Z3
    C = A*P1*P3 - P3*(ZX-Z1) - P1*(Z3-ZX)

    calculation = (B + SQRT(ABS(B*B - 4.*A*C))) * .5 / A
    IF ((B*B-4.*A*C).LT.0.0) then
      calculation = LOG(999999.)
    end IF

  end function pcalc

  !--------------------------------------------------------------------------
  ! preungg (private)
  !--------------------------------------------------------------------------
  subroutine preungg(FLD,FACT,IEX,IUANL,IUOUT,ILG,NLATG,NLEV,       &
                     ISTAT,NLATH,CETIK,NHR,NPACK,CTYPV,LEVMB,QFILT, &
                     CNOMIN,CNOMOUT,WRK,NONDES,NTRUNC,IP1IN)
    !
    !:Purpose: THIS SUBROUTINE PREPARES TRIAL FIELD FOR A SURFACE ANALYSIS.
    !           AN HEMISPHERIC OR GLOBAL DOMAIN MAY BE CHOSEN. THE
    !           LOGICAL VARIABLE QFILT DETERMINES WHETHER OR NOT A SPECTRAL
    !           FILTER WILL BE APPLIED TO THE FIELD. THE TRIAL FIELD IS
    !           WRITTEN TO THE I/O UNIT SPECIFIED BY IUOUT (STDTRIL)
    !
    !AUTEUR   -    B. BRASNETT, DEC 1990
    !
    !REVISION 1.1  C. THIBEAULT  AVR 91
    !              CONVERTIR AUX FICHIERS STANDARDS 1989
    implicit none

    !Arguments:
    INTEGER, intent(in) :: IUANL ! UNIT NUMBER OF THE INPUT FILE
    INTEGER, intent(in) :: IUOUT ! UNIT NUMBER OF THE OUTPUT FILE
    INTEGER, intent(in) :: ILG !  NUMBER OF POINTS ON A LATITUDE CIRCLE
    INTEGER, intent(in) :: NLATG ! NUMBER OF PARALLELS OF LATITUDE FOR THE GLOBE
    INTEGER, intent(in) :: NLEV  ! NUMBER OF LEVELS
    INTEGER, intent(out) :: ISTAT ! ERROR INDICATOR
    INTEGER, intent(in) :: NLATH ! NUMBER OF PARALLELS OF LATITUDE OF A HEMISPHERE
    INTEGER, intent(in) :: IP1IN ! STANDARD FILE IP1 TO BE USED WHEN READING RECORD
    INTEGER, intent(in) :: NPACK ! COMPACTION FACTOR
    INTEGER, intent(in) :: IEX ! EXPONENT FOR THE FILTER
    INTEGER, intent(in) :: NHR ! FOR THIS APPLICATION, NHR REPRESENTS THE TIME DIFFERENCE IN HOURS BETWEEN SUCCESSIVE ANALYSES
    INTEGER, intent(in) :: LEVMB(NLEV)
    INTEGER, intent(in) :: NONDES
    INTEGER, intent(in) :: NTRUNC
    REAL,    intent(in) :: FACT ! FACTOR FOR THE FILTER
    REAL,    intent(out) :: FLD(ILG,NLATG,2) ! WORK ARRAY
    REAL,    intent(in) :: WRK(:)
    CHARACTER(len=12), intent(in) :: CETIK ! ETIKET
    CHARACTER(len=4),  intent(in) :: CNOMIN
    CHARACTER(len=4),  intent(in) :: CNOMOUT
    CHARACTER(len=1),  intent(in) :: CTYPV ! TYPE OF FIELD (A=ANALYSE, P=PREVISION)
    LOGICAL, intent(in) :: QFILT ! LOGICAL KEY: SET TO TRUE IF FILTER DESIRED

    !Locals:
    INTEGER ILGX, DLTF,DTYP,EXT1,EXT2,EXT3,NBITS,LNG,SWA,UBC
    INTEGER NLAT,IER,IHOUR,KHEM,IGX2,IGX3,IGX4,IREC
    INTEGER IXX2,LEVX,NPAS,IVALID,ITIME,KSYM,IRR,NKX
    CHARACTER(len=12) :: CETIKET
    CHARACTER(len=1)  :: CGRTYP,CTYPVAR
    CHARACTER(len=4)  :: CNOMX

    KSYM = 1
    ILGX = ILG
    IREC = FSTINF(IUANL,ILGX,NLAT,NKX,-1,CETIK,IP1IN,-1,-1,CTYPV,CNOMIN)
    IF (IREC .LT. 0 .AND. IP1IN .EQ. 12000) THEN
      IREC = FSTINF(IUANL,ILGX,NLAT,NKX,-1,CETIK,IP1_ALL(1.0,5),-1,-1,CTYPV,CNOMIN)
    ENDIF

    IF (IREC .LT. 0) THEN
      ISTAT = 0
      CALL SENDMSG('PREUNGG','CHAMP NON DISPONIBLE',1)
      WRITE(6,600) IP1IN,CETIK,CTYPV,CNOMIN
600   FORMAT(' ABORTING IN PREUNGG. IP1=',I9,' CETIK=',A12,', CTYPV=',A1,', CNOMVAR=',A4)
      RETURN
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILGX,NLAT,NKX,NBITS,DTYP,       &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM,     &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IRR = FSTLIR(FLD(:,:,1),IUANL,ILGX,NLAT,NKX,-1,CETIKET,LEVX,IHOUR,  &
                 -1,CTYPVAR,CNOMIN)
    IF (QFILT) THEN
      IF (KHEM .EQ. 0) KSYM = 0
      CALL GGFILN(FLD(:,:,1),FLD(:,:,2),FACT,IEX,ILGX,NLATH,NLAT,       &
                  KHEM,KSYM,ITEMT,QFILT,NONDES,NTRUNC)
    ENDIF

    !_____USE SYMMETRY TO MAKE HEMISPHERIC TRIAL FIELDS GLOBAL
    IF(KHEM .EQ. 1) THEN
      CALL HAGG(FLD(:,:,1),FLD(:,:,1),ILGX,NLAT,NLATG,KHEM)
      CALL GGSYM(FLD(:,:,1), ILGX, NLAT, NLATG, 0.0, KHEM, 1)
    ENDIF

    IVALID = 600
    NPAS = (NHR*3600)/IVALID
    IER = FSTECR(FLD(:,:,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,          &
                 ILGX,NLATG,1,LEVMB(1),NHR,0,CTYPVAR,CNOMOUT,CETIKET,   &
                 CGRTYP,0,0,0,0,1,.TRUE.)

  end subroutine preungg

  !--------------------------------------------------------------------------
  ! prepnrg (private)
  !--------------------------------------------------------------------------
  subroutine prepnrg(FLD,IUANL,IUOUT,IX,IY,NLEV,ISTAT,   &
                     CETIK,NHR,NPACK,CTYPV,LEVMB,WRK)
    !
    !:Purpose: THIS SUBROUTINE PREPARES TRIAL FIELDS FOR THE MSL ANALYSIS.
    !          THERE IS NO SPECIFIC GRID ASSUMED BY THE CODE, HOWEVER THE
    !          ROUTINE IS WRITTEN TO PROVIDE TRIAL FIELDS TO THE REGIONAL
    !          ANALYSIS OF PN, TS AND ES AT THE SURFACE
    !
    !AUTHOR - B. BRASNETT, SEPTEMBER 1993
    !
    implicit none

    !Arguments:
    INTEGER, intent(in)  :: IX ! FIRST DIMENSION OF ARRAY FLD
    INTEGER, intent(out) :: ISTAT ! ERROR INDICATOR
    INTEGER, intent(in)  :: IUANL ! UNIT NUMBER OF THE INPUT FILE
    INTEGER, intent(in)  :: IUOUT ! UNIT NUMBER OF THE OUTPUT FILE
    INTEGER, intent(in)  :: NHR ! HOUR (IP2 KEY OF RECORDS TO BE SEARCHED FOR)
    INTEGER, intent(in)  :: IY ! SECOND DIMENSION OF ARRAY FLD
    INTEGER, intent(in)  :: NLEV ! NUMBER OF LEVELS
    INTEGER, intent(in)  :: NPACK ! COMPRESSION FACTOR
    INTEGER, intent(in)  :: LEVMB(NLEV) ! ARRAY OF PRESSURES CORRESPONDING TO LEVELS
    REAL,    intent(out) :: FLD(IX,IY) ! WORK ARRAY FOR HOLDING FIELDS
    REAL,    intent(out) :: WRK(:) ! WRK ARRAY FOR FSTECR
    CHARACTER(len=12), intent(in) :: CETIK
    CHARACTER(len=1),  intent(in) :: CTYPV ! TYPE OF FIELD (A=ANALYSE, P=PREVISION)

    !Locals:
    INTEGER IHOUR,ITIME,KHEM,IGX2,IGX3,IGX4,NI,NJ,NK,IP1
    INTEGER IER,IREC,IVALID,IXX2,LEVX,NPAS
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    CHARACTER(len=12) :: CETIKET
    CHARACTER(len=1)  :: CGRTYP,CTYPVAR
    CHARACTER(len=4)  :: CNOMX

    !_____DO U AND V FIELDS FOR SIGMA=1
    !      IP1 = IP1_ALL(1.0,1)
    IP1 = 12000
    IREC = FSTINF(IUANL, NI,NJ,NK,-1,' ',IP1,NHR, -1,CTYPV,'UU')
    IF (IREC .LT. 0) THEN
      IP1 = IP1_ALL(1.0,5)
      IREC = FSTINF(IUANL, NI,NJ,NK,-1,' ',IP1,NHR, -1,CTYPV,'UU')
      IF (IREC .LT. 0) THEN
        ISTAT=0
        CALL SENDMSG('OA', 'PREPNRG-CHAMP DESIRE NON DISPONIBLE',1)
        WRITE(6,*) ' IT=UU,IP1-NHR-CTYPV ',IP1,NHR,CTYPV
        RETURN
      ENDIF
    ENDIF

    IF (NI .NE. IX .OR. NJ .NE. IY) THEN
      ISTAT=0
      WRITE(6,600)
600   FORMAT(' DIMENSIONS OF TRIAL FIELDS DO NOT MATCH THE', &
                ' DIMENSIONS OF THE LAT-LONG RECORDS.')
      RETURN
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,          &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,        &
                 KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)

    IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1, CTYPVAR,'UU')
    IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,NI,NJ, &
                 NK,LEVMB(1),IHOUR,0,CTYPVAR,'UU',CETIK,           &
                 CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)
    IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,              &
                  LEVX,IHOUR,-1,CTYPVAR,'VV')
    IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,NI,NJ, &
                 NK,LEVMB(1),IHOUR,0,CTYPVAR,'VV',CETIK,           &
                 CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)

    !_____NOW DETERMINE IF THERE IS A PN FIELD AVAILABLE
    IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',0,NHR,-1,CTYPV,'PN')
    IF (IREC .LT. 0) THEN
      ISTAT = 0
      CALL SENDMSG('OA', 'PREPNRG-CHAMP DESIRE NON-DISPONIBLE',1)
      WRITE(6,*) 'PN NOT FOUND-CTYPV-NHR  ',CTYPV,NHR
      RETURN
    ENDIF
    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,        &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM, &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,0,IHOUR,-1,CTYPVAR,'PN')

    IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,         &
                 IVALID,NPAS,NI,NJ,NK,LEVMB(1),IHOUR,0,  &
                 CTYPVAR,'PN',CETIK,CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)

    !_____DO SURFACE TEMPERATURE FIELD

    !      IP1 = IP1_ALL(1.0,1)
    IP1 = 12000
    IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'TT')
    IF (IREC .LT. 0) THEN
      IP1 = IP1_ALL(1.0,5)
      IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'TT')
      IF (IREC .LT. 0) THEN
        ISTAT=0
        CALL SENDMSG('PREPNRG','CHAMP TT NON DISPONIBLE',1)
        WRITE(6,*) 'NO TT FIELD FOUND:IP1-NHR-CTYPV',IP1,NHR,CTYPV
        RETURN
      ENDIF
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,        &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM, &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,CTYPVAR,'TT')

    IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,   &
                 NI,NJ,NK,LEVMB(1),IHOUR,0,CTYPVAR,'TS',CETIK, &
                 CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)

    !_____DO SURFACE HUMIDITY FIELD

    !      IP1 = IP1_ALL(1.0,1)
    IP1 = 12000
    IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'ES')
    IF (IREC .LT. 0) THEN
      IP1 = IP1_ALL(1.0,5)
      IREC = FSTINF(IUANL,NI,NJ,NK,-1,' ',IP1,NHR,-1,CTYPV,'ES')
      IF (IREC .LT. 0) THEN
        ISTAT=0
        CALL SENDMSG('PREPNRG','CHAMP ES NON DISPONIBLE',1)
        WRITE(6,*) ' NO ES FIELD FOUND:IP1-NHR-CTYPV',IP1,NHR,CTYPV
        RETURN
      ENDIF
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,        &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,KHEM, &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IREC = FSTLIR(FLD(1,1),IUANL,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,CTYPVAR,'ES')

    IER = FSTECR(FLD(1,1),WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,   &
                 NI,NJ,NK,LEVMB(1),IHOUR,0,CTYPVAR,'ES',CETIK, &
                 CGRTYP,KHEM,IGX2,IGX3,IGX4,1,.TRUE.)

  end subroutine prepnrg

  !--------------------------------------------------------------------------
  ! prehrrg (private)
  !--------------------------------------------------------------------------
  subroutine prehrrg(FLD,FLD2,XX,YY,IUIN,IUOUT,IX,IY,NLEV,ISTAT, &
                     CETIK,NHR,NPACK,CTYPV,LEVMB,WRK)
    !
    !:Purpose: PREPROCESSOR FOR ANALYSES OF RELATIVE HUMIDITY AND
    !          SURFACE TEMPERATURE ON THE Z GRID
    !
    !AUTHOR   -    B. BRASNETT, April 2005
    !
    !OBJECT - THIS SUBROUTINE PREPARES TRIAL FIELD FOR A SURFACE ANALYSIS.
    !         THE TRIAL FIELD IS WRITTEN TO THE I/O UNIT SPECIFIED BY IUOUT
    !
    !
    implicit none

    !Arguments:
    INTEGER, intent(in)  :: IUIN ! NIT NUMBER OF THE INPUT FILE
    INTEGER, intent(in)  :: IUOUT ! UNIT NUMBER OF THE OUTPUT FILE
    INTEGER, intent(in)  :: IX ! NUMBER OF POINTS ON A LATITUDE CIRCLE
    INTEGER, intent(in)  :: IY ! NUMBER OF PARALLELS OF LATITUDE FOR THE GLOBE
    INTEGER, intent(in)  :: NLEV ! NUMBER OF LEVELS
    INTEGER, intent(out) :: ISTAT ! ERROR INDICATOR
    INTEGER, intent(in)  :: NPACK  ! COMPRESSION FACTOR
    INTEGER, intent(in)  :: NHR ! THE TIME  DIFFERENCE IN HOURS BETWEEN SUCCESSIVE ANALYSES
    INTEGER, intent(in)  :: LEVMB(NLEV) ! ARRAY OF PRESSURES CORRESPONDING TO LEVELS
    REAL,    intent(out) :: FLD(IX,IY) ! WORK ARRAY FOR HOLDING FIELDS
    REAL,    intent(out) :: FLD2(IX,IY) ! WORK ARRAY FOR HOLDING FIELDS
    REAL,    intent(out) :: XX(IX) ! WORK ARRAY FOR HOLDING FIELDS
    REAL,    intent(out) :: YY(IY) ! WORK ARRAY FOR HOLDING FIELDS
    REAL,    intent(out) :: WRK(IX,IY) ! WORK ARRAY FOR HOLDING FIELDS
    CHARACTER(len=12), intent(in) :: CETIK
    CHARACTER(len=1),  intent(in) :: CTYPV ! TYPE OF FIELD (A=ANALYSE, P=PREVISION)

    !Locals:
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,NBITS,LNG,SWA,UBC
    INTEGER IER,IHOUR,IGX1,IGX2,IGX3,IGX4,IREC,IXX2,LEVX,NPAS,IVALID
    INTEGER ITIME,IRR,IG1,IG2,IG3,IG4,NI,NJ,NK,I,J
    REAL    DGRW
    CHARACTER(len=12) :: CETIKET
    CHARACTER(len=1)  :: CGRTYP,CTYPVAR
    CHARACTER(len=4)  :: CNOMX

    !_____SEARCH FOR TRIAL FIELD
    IREC = FSTINF(IUIN,NI,NJ,NK,-1,CETIK,-1,-1,-1,CTYPV,'HR')
    IF (IREC .LT. 0) THEN
      ISTAT=0
      CALL SENDMSG('PREHRRG','CHAMP HR NON DISPONIBLE',1)
      WRITE(6,630)CTYPV,CETIK
630   FORMAT(' NO HR FIELD FOUND WITH TYPE ',A1,' AND ETIK=',A12)
      RETURN
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,        &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IGX1, &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IRR = FSTLIR(FLD,IUIN,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,CTYPVAR,'HR')

    !_____always write trial fields with a 600 second time step
    !     recompute the time step number for consistency
    IVALID = 600
    NPAS = (NHR*3600)/IVALID
    IER = FSTECR(FLD,FLD2,NPACK,IUOUT,ITIME,IVALID,NPAS,      &
                 IX,IY,1,LEVMB(1),NHR,0,CTYPVAR,'HR',CETIKET, &
                 CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)

    !_____SEARCH FOR TS TRIAL FIELD
    IREC = FSTINF(IUIN,NI,NJ,NK,-1,CETIK,-1,-1,-1,CTYPV,'TT')
    IF (IREC .LT. 0) THEN
      ISTAT=0
      CALL SENDMSG('PREHRRG','CHAMP TT NON DISPONIBLE',1)
      WRITE(6,635)CTYPV,CETIK
635   FORMAT(' NO TT FIELD FOUND WITH TYPE ',A1,' AND ETIK=',A12)
      RETURN
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,        &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IGX1, &
                 IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IRR = FSTLIR(FLD,IUIN,NI,NJ,NK,-1,CETIKET,LEVX,IHOUR,-1,CTYPVAR,'TT')

    !_____always write trial fields with a 600 second time step
    !     recompute the time step number for consistency

    IVALID = 600
    NPAS = (NHR*3600)/IVALID
    IER = FSTECR(FLD,FLD2,NPACK,IUOUT,ITIME,IVALID,NPAS,     &
                IX,IY,1,LEVMB(1),NHR,0,CTYPVAR,'TS',CETIKET, &
                CGRTYP,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)

    !_____LOOK FOR LA AND LO RECORDS ON THE INPUT FILE. IF THEY ARE NOT
    !     THERE, GENERATE THEM
    IREC = FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','LA')
    IF (IREC .LT. 0) THEN
      IER = FSTLIR(XX,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','>>')
      IREC= FSTINF(IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^^')
      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,NI,NJ,NK,NBITS,DTYP,LEVX, &
                   IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,IG1,IG2, &
                   IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      IER = FSTLIR(YY,IUIN,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^^')

      DGRW = IG3*0.01

      DO I=1, IX
        XX(I) = XX(I)*1000.0
      end DO

      DO J=1,IY
        YY(J) = YY(J)*1000.0
      end DO

      DO J=1,IY
        DO I=1,IX
          CALL LLFXY(FLD(I,J),FLD2(I,J),XX(I), YY(J),1.0,DGRW,1)
        end DO
      end DO

      DO J=1,IY
        DO I=1,IX
          FLD2(I,J) = MOD(FLD2(I,J) + 360.0,360.0)
        end DO
      end DO

      IER = FSTECR(FLD,WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,IX,IY,NK,0,0, &
                   0,'S','LA','REGIONAL','Z',IGX1,IGX2,IGX3,IGX4,1,    &
                   .TRUE.)
      IER = FSTECR(FLD2,WRK,NPACK,IUOUT,ITIME,IVALID,NPAS,IX,IY,NK,0,  &
                   0,0,'S','LO','REGIONAL','Z',IGX1,IGX2,IGX3,IGX4,1,  &
                   .TRUE.)
    ENDIF

  end subroutine prehrrg

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  subroutine
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!  !Arguments:
!
!  !Locals:
!
!  end subroutine

  !--------------------------------------------------------------------------
  ! wrtlalo (private)
  !--------------------------------------------------------------------------
  subroutine wrtlalo(LA,LO,NIMIN,NJMIN,NITRAV,IUGRID,CGRTTAR)
    !
    !:Purpose: WRITES THE FILE CONTAINING THE DEFINITION OF THE WORKING
    !          GRID FOR THE NON-GAUSSIAN GRID ANALYSES
    !
    !AUTHOR   - B. BRASNETT  OCTOBER 1996
    !

    implicit none

    !Arguments:
    INTEGER, intent(in) :: NIMIN
    INTEGER, intent(in) :: NJMIN
    INTEGER, intent(in) :: IUGRID ! NO. DU FICHIER DE SORTIE
    CHARACTER(len=1), intent(in) :: CGRTTAR
    INTEGER, intent(out) :: NITRAV(NIMIN) ! VECTEUR CONTENANT LE NOMBRE DE POINTS SUR CHAQUE CERCLE DE LATITUDE DE LA GRILLE D'ANALYSE
    REAL,    intent(in) :: LA(NIMIN,NJMIN)
    REAL,    intent(in) :: LO(NIMIN,NJMIN)

    !Locals:
    integer :: J, DIM

    WRITE(IUGRID)CGRTTAR
    WRITE(IUGRID)NJMIN

    DO J=1,NIMIN
      NITRAV(J) = NJMIN
    end DO

    WRITE(IUGRID) NITRAV
    DIM = NIMIN*NJMIN
    WRITE(IUGRID) DIM
    WRITE(IUGRID) LA
    WRITE(IUGRID) LO

  end subroutine wrtlalo

  !--------------------------------------------------------------------------
  ! sfcoa_oafyl
  !--------------------------------------------------------------------------
  subroutine sfcoa_oafyl(derisfc, derisfcOutput, directives, filteredTrial,       &
                         screenCovariance, covarianceStatistics, wrkgridef, obrs, &
                         etiket, LFCST, numrep, maxplac, QPRNT)
    !
    !:Purpose: DATA PROCESSING IN PREPARATION FOR O. A.
    !          SCREEN DATA FOR UPPER AIR ANALYSIS AND CALCULATE RESIDUALS.
    !          ANALYSE 5 ITEMS U, V, Z, T AND D FOR MANDATORY LEVELS.
    !          EXTRACT INFORMATION FROM DERIVED DATA FILE, PREPARE
    !          COVARIANCE, ADJUST TRIAL FIELDS NEAR BOUNDARY, CALCULATE
    !          RESIDUALS AND SAVE ON A FILE
    !
    !REVISION 001 - C. THIBEAULT, C.CHARETTE  OCT. 86
    !               NOUVEAU FORMAT DU FICHIER DERIVATE
    !               REMPLACER MAXREP PAR NUMREP
    !               AJOUTER UN FICHIER DE SORTIE (tape14)
    !REVISION 002 - C CHARETTE AVR 87
    !               PASSER CHAMPS D'ESSAI DE TT, GZ A 'ALTEXT' POUR ETRE
    !               UTILISES DANS L'EXTRAPOLATION DES DONNEES DE SURFACE
    !               LIMITER LES OBSERVATIONS DE 'ES' A 0-30
    !
    !REVISION 003 - C CHARETTE  FEV 88
    !               MODIFICATIONS POUR LA VERSION GLOBALE.
    !               UTILISATION DE LA BIT 7 DANS BCOORD(2,*
    !               ET BCOORD(3,*) COMME INDICATEUR(VOIR 'ALTEXT')
    !               CALCUL DES RESIDUS PAR HEMISPHERE.
    !
    !REVISION 004 - C.CHARETTE DEC 88
    !               APPEL A NXTCOV ET NRDCOV POUR LIRE LE NOUVEAU
    !               FORMAT DU FICHIER DE STATISTIQUES
    !
    !REVISION 005 - C. THIBEAULT  AVR 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    !REVISION 006 - C. CHARETTE JUL 91
    !               CONVERSION A FICHIER FORMAT BURP
    !REVISION 007 - C. CHARETTE MARS 92
    !               CONVERSION A LA NEC
    !
    !REVISION 008 - J. HALLE JANVIER 93
    !               DONNEES HUMSAT.
    !REVISION 009 - J. HALLE C. CHARETTE FEVRIER 93
    !               (JH)POINTEUR DU FICHIER PIVOT.
    !               (CC) LECTURE DU CHAMP D'ESSAI GZ TT A 1000 MB
    !                    LECTURE DU CHAMP FACTEUR APPLIFICATION
    !                    (CALL MEMOIR)
    !REVISION 010 - B. BRASNETT  JUNE 1998
    !               YEAR 2000 COMPATIBILITY
    !
    !            ALTEXT- GET DATA FROM DERIVED DATA FILE, PROCESS AND
    !                     SAVE ON SCRATCH FILE
    !            RDCOV  - READ COVARIANCE TABLES
    !            RESIDE - ADJUST TRIAL FIELDS NEAR BOUNDARY, CALCULATE
    !                     RESIDUALS AND WRITE TO FILE
    !
    ! NOTES      PROGRAM USES METHOD OF OPTIMUM INTERPOLATION OF OBSERVED
    !            MINUS FORECAST RESIDUALS. FOR REFERENCE SEE,
    !            RUTHERFORD I. D., 1976; AN OPERATIONAL THREE-DIMENSIONAL
    !            MULTIVARIATE STATISTICAL OBJECTIVE ANALYSIS SCHEME;
    !            NOTES SCIENTIFIQUES ET TECHNIQUES, NO 1,
    !            DIVISION DE RECHERCHE EN PREVISION NUMERIQUE, MONTREAL
    !
    !            VALIDITY CHECKING IS DONE ON DATE-TIME AND ON SOME DATA.
    !            MESSAGES ARE -
    !
    !            DATE TIME GROUPS DO NOT MATCH
    !            BETWEEN DERIVATE AND DATE FILE
    !
    !            DERIVED DATA IS BAD, RERUN ADE
    !            NOTIFY METEOROLOGIST
    !
    !            NO REPORTS FOUND BY O. A.
    !            NOTIFY METEOROLOGIST
    !
    !            CMCOPOACOVS IS BAD, REPORT AND CONTINUE
    !
    !            DATE TIME GROUPS DO NOT MATCH
    !            BETWEEN TRIAL FIELDS AND DERIVATE
    !
    !            TRIAL FIELDS MISSING, DROP JOB
    !
    !***********************************************************************
    !
    ! DESCRIPTION OF INTERNAL O.A. FLAG SYSTEM
    !
    !***********************************************************************
    !
    ! INTEGER VARIABLE   -    IDTYP
    !
    ! VALUE         MEANING
    !
    ! 0             NOTHING
    ! 1             LAND RAWINSONDE
    ! 2             SHIP RAWINSONDE
    ! 3             LAND PIBAL
    ! 4             SHIP PIBAL
    ! 5             LAND SURFACE
    ! 6             SHIP SURFACE
    ! 7             SATELLITE VTPR
    ! 8             SATELLITE WIND
    ! 9             AIREP
    ! 10            ANALYSIS BOGUS
    ! 11            REPAIR BOGUS
    ! 12            BUOY
    ! 13            DRIFTING BUOY
    ! 14            DROP SONDE
    ! 15            SUPER AIREPS
    ! 16            SUPER LAND SURFACE
    ! 17            AMSR-E SST
    ! 18            BATHY
    ! 19            AMDARS/ACARS
    ! 20            CONSTANT LEVEL BALLOONS
    ! 21            ATSR - DAY
    ! 22            ATSR - NIGHT
    ! 23            MCSST - DAY
    ! 24            MCSST - NIGHT
    ! 25            TESAC
    ! 26-63         FOR FUTURE USE
    ! 63            BAD FLAG
    !
    !***********************************************************************
    !
    !*******************************************************************
    !
    ! BITS LAYOUT OF (NOEMAJ(1,1,N),N=1,3)
    ! BIT 0 IS ON THE RIGHT OF THE WORD
    !
    ! NOEMAJ(1,1,1)   00-15     0
    !                 16-39     LONGITUDE * 10000.
    !                 40-63     (LATITUDE+90.) * 10000.
    !
    ! NOEMAJ(1,1,2)   00-15     LNKN2
    !                 16-31     LNKN1
    !                    32     FLAG
    !                    33     FLAG
    !                 34-43     0
    !                 44-63     X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3)   00-15     LNKS2
    !                 16-31     LNKS1
    !                    32     FLAG
    !                    33     FLAG
    !                 34-43     0
    !                 44-63     Y COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,3)   LNKN2
    ! NOEMAJ(1,1,4)   LNKN1
    ! NOEMAJ(1,1,5)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,6)   LNKS2
    ! NOEMAJ(1,1,7)   LNKS1
    ! NOEMAJ(1,1,8)   Y COORD * 10. + 500000.
    ! NOEMAJ(1,1,9)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    !
    ! NOEMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    ! NOEMAJ(1,1,2,1)   LNKN2
    ! NOEMAJ(1,1,2,2)   LNKN1
    ! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3,1)   LNKS2
    ! NOEMAJ(1,1,3,2)   LNKS1
    ! NOEMAJ(1,1,3,3)   Y COORD * 10. + 500000.
    !
    !  IN NEW WORD NOEMAJ(1,1,1,3), BIT PATTERN IS
    !
    !                 N. HEM.
    !   BIT 0 <-  NOEMAJ(1,1,2) BIT 32
    !   BIT 1 <-  NOEMAJ(1,1,2) BIT 33
    !                 S. HEM.
    !   BIT 2 <-  NOEMAJ(1,1,3) BIT 32
    !   BIT 3 <-  NOEMAJ(1,1,3) BIT 33
    !
    ! BITS LAYOUT OF (NOEMIN(N,1),N=1,3)
    ! BIT 0 IS ON THE RIGHT OF THE WORD
    !
    ! NOEMIN(1,1)     00-15     NODE NUMBER
    !                 16-39     LONGITUDE * 10000.
    !                 40-63     (LATITUDE+90.) * 10000.
    !
    ! NOEMIN(2,1)     00-07     0
    !                 08-23     LNKN2
    !                 24-43     YN COORD * 10. + 500000.
    !                 44-63     XN COORD * 10. + 500000.
    !
    ! NOEMIN(3,1)     00-07     0
    !                 08-23     LNKS2
    !                 24-43     YS COORD * 10. + 500000.
    !                 44-63     XS COORD * 10. + 500000.
    !
    ! NOEMIN(1,1)     NODE NUMBER
    ! NOEMIN(2,1)     (LATITUDE+90.) * 10000.
    ! NOEMIN(3,1)     LONGITUDE * 10000.
    !
    ! NOEMIN(4,1)     LNKN2
    ! NOEMIN(5,1)     YN COORD * 10. + 500000.
    ! NOEMIN(6,1)     XN COORD * 10. + 500000.
    !
    ! NOEMIN(7,1)     LNKS2
    ! NOEMIN(8,1)     YS COORD * 10. + 500000.
    ! NOEMIN(9,1)     XS COORD * 10. + 500000.
    !
    !
    ! NOEMIN(1,1,1)   NODE NUMBER
    ! NOEMIN(1,2,1)   (LATITUDE+90.) * 10000.
    ! NOEMIN(1,3,1)   LONGITUDE * 10000.
    !
    ! NOEMIN(2,1,1)   LNKN2
    ! NOEMIN(2,2,1)   YN COORD * 10. + 500000.
    ! NOEMIN(2,3,1)   XN COORD * 10. + 500000.
    !
    ! NOEMIN(3,1,1)   LNKS2
    ! NOEMIN(3,2,1)   YS COORD * 10. + 500000.
    ! NOEMIN(3,3,1)   XS COORD * 10. + 500000.
    !
    ! BITS LAYOUT OF (BCOORD(4,N),N=1,NREP) (STATIONS)
    ! BIT 0 IS ON THE RIGHT OF THE WORD
    !
    ! BCOORD(1,1)     00-15     POSITION NUMBER
    !                 16-37     LONGITUDE * 10000.
    !                 38-58     (LATITUDE + 90.) * 10000.
    !                 59-63     HOUR OF OBSERVATION
    !
    ! BCOORD(2,1)     00-06     STARTING LEVEL
    !                 07-07     -20<= LAT < 0
    !                 08-23     LNKN1
    !                 24-43     YN COORD * 10. + 500000.
    !                 44-63     XN COORD * 10. + 500000.
    !
    ! BCOORD(3,1)     00-06     ENDING LEVEL
    !                 07-07      0<= LAT =< 20
    !                 08-23     LNKS1
    !                 24-43     YS COORD * 10. + 500000.
    !                 44-63     XS COORD * 10. + 500000.
    !
    !MODIFIED:
    !
    ! BITS LAYOUT OF (BCOORD(3,5,N),N=1,NREP) (STATIONS)
    !
    ! BCOORD(1,1,1)   POSITION NUMBER
    ! BCOORD(1,2,1)   (LATITUDE + 90.) * 10000.
    ! BCOORD(1,3,1)   LONGITUDE * 10000.
    ! BCOORD(1,4,1)   HOUR OF OBSERVATION
    ! BCOORD(1,5,1)   ELEVATION
    !
    ! BCOORD(2,1,1)   STARTING LEVEL
    ! BCOORD(2,2,1)   -20<= LAT < 0
    ! BCOORD(2,3,1)   LNKN1
    ! BCOORD(2,4,1)   YN COORD * 10. + 500000.
    ! BCOORD(2,5,1)   XN COORD * 10. + 500000.
    !
    ! BCOORD(3,1,1)   ENDING LEVEL
    ! BCOORD(3,2,1)   0<= LAT =< 20
    ! BCOORD(3,3,1)   LNKS1
    ! BCOORD(3,4,1)   YS COORD * 10. + 500000.
    ! BCOORD(3,5,1)   XS COORD * 10. + 500000.
    !
    !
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
    !           9        ASYMMETRIC TEST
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
    use burpElements_mod

    implicit none

    !Arguments:
    character(len=*), intent(in) :: derisfc          ! INPUT DERIVATE FOR THE CURRENT TIME
    character(len=*), intent(in) :: derisfcOutput    ! MODIFIED DERIVED DATA FILE
    character(len=*), intent(in) :: directives       ! USER DIRECTIVES
    character(len=*), intent(in) :: filteredTrial    ! FICHIER DU CCHAMP D'ESSAI FILTRE
    character(len=*), intent(in) :: screenCovariance ! input statistics file
    character(len=*), intent(in) :: covarianceStatistics ! output statistics file
    character(len=*), intent(in) :: wrkgridef        ! DEFINITION OF WORKING GRID
    character(len=*), intent(in) :: obrs             ! OBSERVED AND RESIDUAL
    character(len=*), intent(in) :: etiket           ! ETIQUETTE POUR LE FICHIER DE SORTIE
    integer,          intent(in) :: LFCST            ! NUMBER OF HOURS BETWEEN SUCCESSIVE UPDATES OF SNOW ANAL
    integer,          intent(in) :: numrep           ! NOMBRE MAXIMUM DE RAPPORTS A UTILISER
    integer,          intent(in) :: maxplac          ! ESPACE MEMOIRE (NUMREP*NOMBRE DE NIVEAUX)
    logical,          intent(in) :: QPRNT            ! IMPRIME LES TABLEAUX DE STATISTIQUES

    !Externals:
    integer, external :: NUMBLKS, MRFOPN, MRFOPC, MRFLOC, MRBHDR
    integer, external :: MRFPUT, MRFCLS, MRFGET, MRFPRM
    integer, external :: IDATMG

    !Constants
    integer, parameter :: LNMX = 50000
    integer, parameter :: NPACK = -32
    logical, parameter :: QT=.TRUE.
    logical, parameter :: QF=.FALSE.
    logical, parameter :: QBIAS = .FALSE.
    logical, parameter :: QBND = .FALSE.
    logical, parameter :: QTDSFC = .FALSE.
    character(len=9), parameter :: CDERALT = '>>DERIALT'
    character(len=9), parameter :: CDERSFC = '>>DERISFC'
    character(len=9), parameter :: CPOIALT = '>>POSTALT'
    character(len=9), parameter :: CPOISFC = '>>POSTSFC'
    character(len=4), parameter :: CNMEMOD(2) = (/'FD' , 'FH'/)
    character(len=4), parameter :: CITCHK(sfcoa_ITEMS+13) = (/'UU  ', 'VV  ', 'GZ  ', 'TT  ', 'ES  ', 'PN  ', 'TS  ', &
                                                              'TM  ', 'SD  ', 'UV  ', 'DM  ', 'PR  ', 'HR  ', 'BIAS', &
                                                              'TD  ', 'TT2M', 'SSSA', 'YY  ' /)

    !Locals:
    INTEGER I,IER,IERREUR,IR1,IR2,IREC,IUOR,IKOD,IHMPS
    INTEGER ICOVM,INDERV,IOUTDER,IUTRL,JSTAMP
    INTEGER N,NK,NHRS,IPOSIT,IHOURS,MINS
    INTEGER ISTAT,ISTMPS,ISTAMP,ICUTOFF
    INTEGER NI,NJ,NLEVHU,NREPTOT
    INTEGER NLBAND,NSYMTX,NUM,NWBOBS
    INTEGER ITDAT,IDATRL,IDEET,NPAS,NLSTA,INJ,INK,IT,LV
    INTEGER IP1,IP2,IP3,IG1,IG2,IG3,IG4,NSTNS,III
    INTEGER NIX,NJX,NKX,IDATX,IDEETX,NPASX,IP1X,RTIMOBS
    INTEGER IP2X,IP3X,IG1X,IG2X,IG3X,IG4X,RDATTRL,RDATOBS,RTIMTRL
    REAL    DGRW,XFAC,ROOTS(MAXROOT)
    REAL(8) :: XNHRS
    INTEGER, allocatable :: IDA(:),IDB(:),NOEMAJ(:),NOEMIN(:)
    INTEGER, allocatable :: IWA(:),IWC(:),IST(:),BCOORD(:),IM15(:),IDLL(:)
    INTEGER, allocatable :: IOBS(:),IRES(:)
    REAL,    allocatable :: XLAT(:),XLON(:),ROER(:),SOER(:),AP(:),CP(:),FACP(:),IBIAS(:),CF(:)
    REAL,    allocatable :: TTRL(:),ZTRL(:),FL(:),EMOD(:),EXTFLG(:),obsla(:),obslo(:)
    INTEGER DTYP,DLTF,EXT1,EXT2,EXT3,LNG,NBITX,SWA,UBC
    INTEGER KEND,KERR,NWCOO,NWMAJ,NWMIN
    INTEGER IG1TRL,IG2TRL,IG3TRL,IG4TRL,IP1TRL
    INTEGER IP2TRL,IP3TRL,ITRDAT,ITRDEET,ITRNPAS,NITRL,NJTRL
    INTEGER ICOVS,IDANL,IDRES,IDUM,NCONH,NKTRL
    INTEGER IG1Z,IG2Z,IG3Z,IG4Z,N1Z,N2Z
    INTEGER INITOT,NSCOO,ISOBS,IG4MIN,NSRES,ISRES,NSOBS,ISVER
    INTEGER NSCHK,ISCHK,ISEMOD,NSEMOD,NSVER,ISMAJ,NSMAJ,ISMIN
    INTEGER LSTTYP(MAXIDTP), LSTREP(MAXIDTP,sfcoa_ITEMS,MAXLEV)
    INTEGER IDATE(14),J,NBENR
    INTEGER LVSTA(MAXLEV),ITANL(sfcoa_ITEMS),ITRES(sfcoa_ITEMS)
    INTEGER DATE,DX,DY,FLGS,HANDLE,IDTYP,LATI,LNGR,NSUP,SUP,TEMPS,DIM
    INTEGER ELEV,DRCV,LONG,NBLK,OARS,RUNN,RUNNO,XAUX,NXAUX,IUGRID
    INTEGER ITEMP,NFHRS,NLRES,NLANL,IG1MIN,IG2MIN,IG3MIN,NSMIN,ISCOO
    INTEGER NITANL,NITRES,LVANL(MAXLEV),LVRES(MAXLEV)
    REAL    XLIM(4)
    CHARACTER(len=12) :: CETITRL,CETIKX,CETIKET
    CHARACTER(len=1)  :: CGRTYP,CGRTZ,CGRTYPX,CGRTMIN
    CHARACTER(len=1)  :: CTYPTRL,CTYPVAR,CTPVARX
    CHARACTER(len=4)  :: CNOMTRL,CNOMVAR,CNOMX,CITREAD
    CHARACTER(len=4)  :: CITANL(sfcoa_ITEMS), CITRES(sfcoa_ITEMS)
    CHARACTER(len=8)  :: CSTATUS
    CHARACTER(len=9)  :: STNID
    character(len=9), allocatable :: CMOT3(:),CSPUSD(:)
    LOGICAL QNOTRL,QPRESEN
    LOGICAL QOAALT,QOASFC, QOBGLB, QOBRGN
    LOGICAL BTEST
    !From 'valxc2.cdk'
    real :: X(NX),Y(NY)
    integer :: XIG1, XIG2, XIG3, XIG4
    character(len=1) :: CGTPTRL, CGTYPX
    !! maxres.cdk90
    REAL ADATA(MAXLEV,sfcoa_ITEMS)
    REAL OBSERR(MAXLEV,sfcoa_ITEMS)
    INTEGER BFLAGS(2,MAXLEV)

    QOBGLB = .FALSE.
    QOBRGN = .FALSE.

    ISMAJ  = 0
    NSMAJ  = 0
    ISMIN  = 0
    NSCOO = 0
    ISOBS = 0
    NSOBS = 0
    ISRES = 0
    NSRES = 0
    ISCHK = 0
    NSCHK = 0
    ISVER = 0
    NSVER = 0
    ISEMOD = 0
    NSEMOD = 0
    NFHRS = 0
    NREPTOT=0

    LVANL(:) = 0
    LVRES(:) = 0

    IG1MIN = 0
    IG2MIN = 0
    IG3MIN = 0
    IG4MIN = 0

    CITANL(1) = 'UU'
    CITANL(2) = 'VV'
    CITANL(3) = 'GZ'
    CITANL(4) = 'TT'
    CITANL(5) = 'ES'
    CITRES(1) = 'UU'
    CITRES(2) = 'VV'
    CITRES(3) = 'GZ'
    CITRES(4) = 'TT'
    CITRES(5) = 'ES'
    NLANL  = 0
    NLRES = 0
    XLIM(:) = 0.0
    LSTTYP(:) = 0

    ISTAMP = tim_getDatestamp()

    !_____OPEN FILES
    IER = FNOM(5,directives,'SEQ',0)
    ICOVM = 0
    IER = FNOM(ICOVM,screenCovariance,'RND',0)
    ICOVS = 3
    OPEN(UNIT=ICOVS,FILE=covarianceStatistics,ACCESS='SEQUENTIAL', &
         STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)
    INDERV = 0
    IER = FNOM(INDERV,derisfc,'RND',0)
    IOUTDER = 0
    IER = FNOM(IOUTDER,derisfcOutput,'RND',0)
    IUOR = 0
    IER = FNOM(IUOR,obrs,'RND',0)

    IUTRL = 0
    IER = FNOM(IUTRL,filteredTrial,'RND',0)
    IUGRID = 71
    OPEN(UNIT=IUGRID,FILE=wrkgridef,ACCESS='SEQUENTIAL', &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    ITEMP = 0
    IER = FNOM(ITEMP,'xyzxyz','RND',0)

    DO IT=1,sfcoa_ITEMS
      READ(CITANL(IT),'(A2)') ITANL(IT)
      READ(CITRES(IT),'(A2)') ITRES(IT)
    end DO

    !_____LIRE LES DIRECTIVES POUR READLX
    CALL QLXINS(ITRES,'ITRES',IDRES,sfcoa_ITEMS,1)
    CALL QLXINS(ITANL,'ITANL',IDANL,sfcoa_ITEMS,1)
    CALL QLXINS(LVRES,'LVRES',NLRES,MAXLEV,1)
    CALL QLXINS(LVANL,'LVANL',NLANL,MAXLEV,1)
    CALL QLXINS(XLIM, 'XLIM' ,IDUM,4,1)

    !_____EXECUTER LES DIRECTIVES
    CALL READLX(5,KEND,KERR)
    IF (KERR .NE. 0) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: MAUVAISES DIRECTIVES')
    ENDIF

    !_____VERIFIER SI LES ITEMS LUS PAR READLX SONT VALIDES
    NITANL = sfcoa_ITEMS
    NITRES = sfcoa_ITEMS
    IF (IDRES .NE. 0) THEN
      NITRES = IDRES
      resLoop: DO I=1,IDRES
        WRITE(CITRES(I),'(A4)') ITRES(I)
        DO IT=1,sfcoa_ITEMS+13
          IF (CITRES(I) .EQ. CITCHK(IT)) cycle resLoop
        end DO
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: MAUVAIS ITEMS (ITRES) LUS PAR READLX')
      end DO resLoop
    ENDIF

    IF (IDANL .NE. 0) THEN
      NITANL = IDANL
      anlLoop: DO I=1,IDANL
        WRITE(CITANL(I),'(A4)') ITANL(I)
        DO IT=1,sfcoa_ITEMS+13
          IF (CITANL(I) .EQ. CITCHK(IT)) cycle anlLoop
        end DO
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: MAUVAIS ITEMS (ITANL) LUS PAR READLX')
      end DO anlLoop
    ENDIF

    CSTATUS = 'OK'

    !_____OUVERTURE DES FICHIERS
    CALL OPENDA(IUOR)
    IER = FSTOUV(IUTRL,'RND')
    IER = FSTOUV(ICOVM,'RND')

    !_____READ DATE FROM DERIVED DATA FILE
    IER = NUMBLKS(INDERV)
    IF (IER .EQ. 0 ) GO TO 60

    NBENR = MRFOPN(INDERV, 'READ')
    IF (NBENR .EQ. 0 ) GO TO 60

    WRITE(6,*)' OAFYL-LE NOMBRE D ENREG SUR LE FICHIER ',NBENR

    IER = MRFOPN(IOUTDER, 'CREATE')
    IER = MRFOPN(ITEMP, 'CREATE')

    !_____OPTION REGULIERE POUR DIAGNOSTIQUES DES ROUTINES BURP
    IER = MRFOPC('MSGLVL','FATAL')

    !_____LIRE L'ENREGISTREMENT RESUME
    SUP    = 0
    NSUP   = 0
    XAUX   = 0
    NXAUX  = 0
    HANDLE = MRFLOC(INDERV,0,'>>*******',-1,-1,-1,-1,-1,SUP,NSUP)
    IER    = MRFPRM(HANDLE,STNID,IDTYP,LATI,ICUTOFF,DX,DY, &
                    DATE,TEMPS,FLGS,SUP,NSUP,LNGR)

    WRITE(6,*) ' OAFYL-DBUG-HANDLE-STNID-IDTYP-LATI-ICUTOFF-DX-DY-', &
               'DATE-TEMPS-FLGS-SUP-NSUP-LNGR ',HANDLE,STNID,IDTYP,  &
               LATI,ICUTOFF,DX,DY,DATE,TEMPS,FLGS,SUP,NSUP,LNGR

    !_____VERIFIER LE TYPE DE FICHIER (ALTITUDE OU SURFACE)
    QOAALT = .FALSE.
    QOASFC = .FALSE.
    IF(STNID .EQ. CDERALT) THEN
      QOAALT = .TRUE.
    ELSEIF(STNID .EQ. CDERSFC) THEN
      QOASFC = .TRUE.
    ELSEIF(STNID(3:6) .EQ. 'AMSR' .OR. STNID(3:4) .EQ. 'NO'   .OR. &
           STNID(3:6) .EQ. 'METO' .OR. STNID(3:6) .EQ. 'PD__' .OR. &
           STNID(3:6) .EQ. 'ENVI' .OR. STNID(3:6) .EQ. 'ATSR' .OR. &
           STNID(3:6) .EQ. 'TRMM' .OR. STNID(3:6) .EQ. 'WSAT' .OR. &
           STNID(3:6) .EQ. 'MODI') THEN
      QOASFC = .TRUE.
    ELSE
      WRITE(6,*)' OAFYL- ***ATTN*** - MAUVAIS FICHIER DERIVATE-ABORT '
      WRITE(6,*)'                     AUCUN ENREGISTREMENT RESUME    '
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: FICHIER DERIV-AUCUN ENR. RESUME')
    ENDIF

    !_____RESERVER LA MEMOIRE POUR LES TABLEAUX DES FICHIERS DERIVATE
    allocate(IDA(LNMX))
    allocate(IDB(LNMX))
    IDA(1) = LNMX
    IDB(1) = LNMX

    IER = MRFGET(HANDLE,IDA)
    IER = MRBHDR(IDA,TEMPS,FLGS,STNID,IDTYP,LATI,LONG,DX,DY,       &
                 ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
    IF(.NOT.BTEST(RUNN,BITRUN)) QOBGLB = .TRUE.
    IF(BTEST(RUNN,BITRUN))  QOBRGN = .TRUE.

    WRITE(6,*)' OAFYL- ENR RESUME-QOAALT-QOASFC-QOBGLB-QOBRGN-STNID ', &
         QOAALT,QOASFC,QOBGLB,QOBRGN,STNID

    !_____DECOMPOSER LA DATE
    IDATE(1) = 0
    IDATE(4) = DATE/10000
    IDATE(2) = (DATE-IDATE(4)*10000)/100
    IDATE(3) = DATE-(10000*IDATE(4) + 100*IDATE(2))
    IDATE(5) = TEMPS/100
    RUNNO    = IBITS(RUNN,3,3)
    IDATE(6) = RUNNO
    JSTAMP   = IDATMG(IDATE)
    GO TO 70
60  NREPTOT=0

    !_____DERIVATE EMPTY (NO DATA)
    CALL SENDMSG ('OA','NO REPORTS ON DERIVATE FILE',2)
    CSTATUS = 'NODATA'

    GO TO 80

    !_____CHECK DATE TIME
70  IF ( ISTAMP /= 0 ) THEN
      CALL DIFDATR(ISTAMP,JSTAMP,XNHRS)
      NHRS = NINT(XNHRS)
      IF (NHRS.NE.0 ) THEN
        CALL NEWDATE(ISTAMP,RDATTRL,RTIMTRL,-3)
        CALL NEWDATE(JSTAMP,RDATOBS,RTIMOBS,-3)
        RDATTRL = RDATTRL*100 + RTIMTRL/1000000
        RDATOBS = RDATOBS*100 + RTIMOBS/1000000
        WRITE(6,601) RDATOBS,RDATTRL
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: RUN DATE STAMP .NE. DERIVATE DATE STAMP')
      ENDIF
    ENDIF
    ISTAMP=JSTAMP

    !_____CALCULATE CUTOFF TIME W.R.T. DATE TIME OF RUN
    IHOURS    = ICUTOFF/60
    MINS      = ICUTOFF- 60 * IHOURS
    IDATE(14) = ISTAMP
    CALL DATMGP(IDATE)
    WRITE(6,610) (IDATE(I),I=7,11), IHOURS, MINS
    IF(NBENR .EQ. 1 ) THEN
      CSTATUS = 'NODATA'
      IER = MRFPUT(IOUTDER,0,IDA)
      IER = MRFCLS(IOUTDER)
      CALL SENDMSG ('OA','NO REPORTS ON DERIVATE FILE',2)
    ENDIF

80  CONTINUE

    !_____VA CHERCHER LE DGRW DE LA GRILLE DE TRAVAIL
    REWIND IUGRID
    READ(IUGRID,IOSTAT=IREC)CGRTMIN
    IF (IREC .NE. 0) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: FLDS LA,LO .NOT. IN GRID DEF FILE')
    ELSE
      IF (CGRTMIN.EQ.'G'.OR.CGRTMIN.EQ.'Y' .OR. CGRTMIN .EQ. 'B') THEN
        DGRW = -10.0
      ELSE IF(CGRTMIN.EQ.'N'.OR.CGRTMIN.EQ.'S') THEN
        DGRW = IG3MIN/100.
      ELSE IF(CGRTMIN.EQ.'Z') THEN
        IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','>>')
        IF (IREC .LT. 0) THEN
          call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
          call rti_abort('sfcoa_oafyl: ABORT: FLDS >>.NOT.IN TRL FILE')
        ELSE
          IER = FSTPRM(IREC,ITDAT,IDEET,NPAS,N1Z,N2Z,INK,NBITX,DTYP, &
                       IP1,IP2,IP3,CTYPVAR,CNOMVAR,CETIKET,          &
                       CGRTZ,IG1Z,IG2Z,IG3Z,IG4Z,                    &
                       SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          CETIKET = ' '
        ENDIF
        IF(CGRTZ.EQ.'N'.OR.CGRTZ.EQ.'S') THEN
          DGRW = IG3Z/100.
        ELSE
          IF (CGRTZ.EQ.'E') THEN
            !_____________global grid of type Z - follow same approach as for GG grid
            DGRW = -10.0
          ENDIF
          !            WRITE(6,*)'CAS NON PREVU DE GRILLE Z'
          !            CSTATUS = 'ABORT'
          !            GO TO 500
        ENDIF
      ELSE IF(CGRTMIN.EQ.'U') THEN
        IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','^>')
        IF (IREC .LT. 0) THEN
          call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
          call rti_abort('sfcoa_oafyl: ABORT: FLDS ^>.NOT.IN TRL FILE')
        ELSE
          IER = FSTPRM(IREC,ITDAT,IDEET,NPAS,N1Z,N2Z,INK,NBITX,DTYP, &
                       IP1,IP2,IP3,CTYPVAR,CNOMVAR,CETIKET,          &
                       CGRTZ,IG1Z,IG2Z,IG3Z,IG4Z,                    &
                       SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          CETIKET = ' '
        ENDIF
        IF(CGRTZ.EQ.'N'.OR.CGRTZ.EQ.'S') THEN
          DGRW = IG3Z/100.
        ELSE
          IF (CGRTZ.EQ.'E' .OR. CGRTZ .EQ. 'F') THEN
            !_____________global grid of type Z - follow same approach as for GG grid
            DGRW = -10.0
          ENDIF
        ENDIF
      ELSE
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: CAS NON PREVU DE GRILLE DE TRAVAIL')
      ENDIF
      READ(IUGRID,IOSTAT=IREC)DIM
      allocate(XLAT(DIM))
      read(IUGRID,IOSTAT=IREC) XLAT
      !_______READ THE DIMENSION OF THE WORK GRID
      READ(IUGRID,IOSTAT=IREC)N1MIN
      deallocate(XLAT)
    ENDIF

    !_____VA CHERCHER LES DIMENSIONS DE LA GRILLE TRIAL
    IREC = FSTINF(IUTRL,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,'C','LA')
    WRITE(6,*)' 2E FSTINF-NITRL-NJTRL ',NITRL,NJTRL
    IF (IREC .LT. 0) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: FLDS LA,LO .NOT. IN TRL FLD FILE')
    ENDIF

    !_____VA CHERCHER LES PARAMETRES DE LA GRILLE TRIAL
    IER = FSTPRM(IREC,ITRDAT,ITRDEET,ITRNPAS,NITRL,NJTRL,NKTRL,NBITX, &
                 DTYP,IP1TRL,IP2TRL,IP3TRL,CTYPTRL,CNOMTRL,CETITRL,   &
                 CGTPTRL,IG1TRL,IG2TRL,IG3TRL,IG4TRL,                 &
                 SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)

    NWMAJ = ((NMAJ*NMAJ*3*3+NWSECT-1) / NWSECT) * NWSECT
    NWMIN = ((N1MIN*N2MIN*3*3+NWSECT-1) / NWSECT) * NWSECT
    NSMIN  = (N1MIN*N2MIN*3*3 + NWSECT -1)/NWSECT
    ISCOO  = ISMIN + NSMIN
    allocate(NOEMAJ(NWMAJ))
    allocate(NOEMIN(NWMIN))
    allocate(XLAT(MAX(N1MIN*N2MIN,NITRL*NJTRL)))
    allocate(XLON(MAX(N1MIN*N2MIN,NITRL*NJTRL)))

    !_____GRILLE MINEURE - GAUSSIAN OR TYPE B
    !     VA LIRE LES RECORDS LA/LO DE LA GRILLE DE TRAVAIL
    read(IUGRID,IOSTAT=IR1) XLAT(1:N1MIN)
    read(IUGRID,IOSTAT=IR2) XLON(1:N1MIN)
    IF (IR1 .NE. 0 .OR. IR2 .NE. 0 ) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: FLDS LA,LO .NOT. IN TRL FLD FILE')
    ENDIF

    CALL OAGRID(NOEMAJ,NOEMIN,XLAT,XLON,N1MIN*N2MIN,NMAJ,D60,D60KM,DGRW,PI,PJ)

    !_____WRITE LABEL
    CETIKET = ' '
    CALL WRITLBL(IUOR,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES,  &
                 DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,       &
                 ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD, &
                 LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

    !******************************************************************
    !
    !_____PREPARE COVARIANCES
    !     GET CETIKET FROM TRIAL FIELD FILE
    NUM = 0
    DO IT=1,sfcoa_ITEMS
      IF(CITRES(IT) .NE. 'YY') THEN
        NUM = FSTINF(IUTRL,NITRL,NJTRL,NK,-1,' ',-1,LFCST,-1,' ',CITRES(IT))
        WRITE(6,*)' OAFYL-IT-LFCST-NUM ',IT,LFCST,NUM
      ENDIF
    end DO

    IF(NUM.LT.0) THEN
      WRITE(6,*)' OAFYL-ITEM NOT FOUND IN TRIAL FIELD FILE'
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: ITEM NOT FOUND IN TRIAL FIELD FILE')
    ENDIF

    IER = FSTPRM(NUM,ITDAT,IDEET,NPAS,NLSTA,INJ,INK,NBITX,DTYP,   &
                 IP1,IP2,IP3,CTYPVAR,CNOMVAR,CETIKET,CGRTYP,      &
                 IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    CETIKET = etiket

    !_____VERIFIER SI ON A LU DES CARTES POUR SPECIFIER LES NIVEAUX
    !     D'ANALYSES ET DE RESIDUS. SI OUI, VERIFIER SI VALIDE.
    CGRTYPX=' '
    CETIKX=' '
    DATE=-1
    CALL OAPREN(LVSTA,ICOVM,QPRESEN,NLSTA,INJ,INK,DATE,IDEET,NPAS, &
                CETIKX,-1,-1,-1, 'K','LV  ',CGRTYPX,IG1,IG2,IG3,IG4)
    IF(.NOT.QPRESEN)THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: NIVEAUX DE STATISTIQUES MANQUENT')
    ENDIF
    IF (NLANL .EQ. 0) THEN
      DO I=1,NLSTA
        LVANL(I) = LVSTA(I)
      end DO
      NLANL = NLSTA
    ELSE
      lvLoopAnl: DO LV=1,NLANL
        DO I=1,NLSTA
          IF (LVANL(LV) .EQ. LVSTA(I)) cycle lvLoopAnl
        end DO
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: MAUVAIS NIVEAUX (LVANL) LUS PAR READLX')
      end DO lvLoopAnl
    ENDIF

    IF (NLRES .EQ. 0) THEN
      DO I=1,NLSTA
        LVRES(I) = LVSTA(I)
      end DO
      NLRES = NLSTA
    ELSE
      lvLoopRes: DO LV=1,NLRES
        DO I=1,NLSTA
          IF (LVRES(LV) .EQ. LVSTA(I)) cycle lvLoopRes
        end DO
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: MAUVAIS NIVEAUX (LVRES) LUS PAR READLX')
      end DO lvLoopRes
    ENDIF

    IF( NLANL .GT. MAXLEV )THEN
      WRITE(6,*)' OAFYL -NLANL PLUS GRAND QUE MAXLEV ',NLANL,MAXLEV
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: PROBLEME NIVEAUX ANALYSES')
    ENDIF

    IF( NLRES .GT. MAXLEV )THEN
      WRITE(6,*)' OAFYL -NLRES PLUS GRAND QUE MAXLEV ',NLRES,MAXLEV
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: PROBLEME NIVEAUX RESIDUS')
    ENDIF

    !_____STOP IF NO DATA IN THE DERIVATE FILE
    IF(CSTATUS.EQ.'NODATA')THEN
      !
      XNHRS = IP2
      CALL INCDATR(ISTAMP,ITDAT,XNHRS)
      NFHRS = IP2

      !_______WRITE MAJOR GRID (P.S.)
      ISMAJ = 2
      NSMAJ = (NMAJ*NMAJ*3*3+NWSECT-1)/NWSECT
      CALL WRITDA(IUOR,NOEMAJ,NSMAJ,ISMAJ)
      CALL CHECDA(IUOR)

      !_______WRITE MINOR GRID (GAUSSIAN)
      ISMIN = 2 + NSMAJ
      NSMIN = (N1MIN*N2MIN*3*3 + NWSECT -1)/NWSECT
      CALL WRITDA(IUOR,NOEMIN,NSMIN,ISMIN)
      CALL CHECDA(IUOR)

      !_______CREER LE FICHIER DE STAT DE TRAVAIL (TMPCOV)
      CALL NXTCOV(LVRES,NLRES,CETIKET,ICOVS,ICOVM,ISTAT,QBIAS)

      !_______WRITE LABEL
      CALL WRITLBL(IUOR,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES,  &
                   DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,       &
                   ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD, &
                   LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      return
    ENDIF

    !_____FIND OUT IF TRIAL FLD IS VALID
    XNHRS = IP2
    CALL INCDATR(IDATRL,ITDAT,XNHRS)
    CALL DIFDATR(IDATRL,ISTAMP,XNHRS)
    NFHRS = NINT(XNHRS)
    IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
      IF (NFHRS .NE. 0) THEN
        NFHRS = ABS(NFHRS)
        WRITE(6,685) NFHRS,STNID(3:9)
685     FORMAT('TRIAL FIELD IS OUT OF DATE BY',I7,' HOURS FOR ',A7)
        NFHRS = 0
      ENDIF
    ENDIF
    !
    IF(NFHRS.NE.0 .AND. LFCST.NE.-1)THEN
      CALL NEWDATE(IDATRL,RDATTRL,RTIMTRL,-3)
      CALL NEWDATE(ISTAMP,RDATOBS,RTIMOBS,-3)
      RDATTRL = RDATTRL*100 + RTIMTRL/1000000
      RDATOBS = RDATOBS*100 + RTIMOBS/1000000
      WRITE(6,*)' OAFYL-*ABORT*-VLD TIME OF TRL.NE.TIME OF DATA'
      WRITE(6,*)' TRL VLD TIME= ',RDATTRL,' DATA TIME= ',RDATOBS
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: VALID TIME OF TRL FLD NOT CORRECT')
    ENDIF
    !
    !_____CALCULATE HOW OLD THE TRIAL FIELD IS
    !
    CALL DIFDATR(ITDAT,ISTAMP,XNHRS)
    NFHRS = NINT(XNHRS)
    NFHRS = ABS(NFHRS)
    IF(NFHRS .NE. 6 .AND. .NOT. (     CITRES(3) .EQ. 'PN'                            &
                                 .OR. CITRES(4) .EQ. 'TM'   .OR. CITRES(4) .EQ. 'TS' &
                                 .OR. CITRES(5) .EQ. 'SD'   .OR. CITRES(5) .EQ. 'PR' &
                                 .OR. CITRES(5) .EQ. 'DM'   .OR. CITRES(5) .EQ. 'HR' &
                                 .OR. CITRES(4) .EQ. 'BIAS' .OR. CITRES(5) .EQ. 'TD' &
                                 .OR. CITRES(4) .EQ. 'TT2M' .OR. CITRES(4) .EQ. 'SSSA')) THEN
      WRITE(6,*)' OAFYL-*WARNING*-AGE OF TRL FLD.NE. 6 HOURS'
      WRITE(6,*)' OAFYL-TRIAL FIELD IS ',NFHRS,' HOURS OLD '
      CALL SENDMSG('OA','WARNING-TRL FLD .NE. 6 HRS -UPR AIR',2)
    ENDIF

    CALL NXTCOV(LVRES,NLRES,CETIKET,ICOVS,ICOVM,ISTAT,QBIAS)

    IF(ISTAT.EQ.0) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT')
    ENDIF
    REWIND ICOVS
    READ(ICOVS,IOSTAT=IER) NLRES,NLBAND,ISTMPS,NCONH
    IF(IER.NE.0) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: AUCUNE STATS')
   ENDIF

    !_____RESERVE L'ESPACE POUR LES TABLEAUX DES STATISTIQUES
    NSYMTX=NLRES*(NLRES+1)/2
    allocate(IBIAS(NLRES*NLBAND*sfcoa_ITEMS))
    allocate(ROER(NSYMTX*NLBAND*ITEMS4))
    allocate(SOER(NSYMTX*NLBAND*ITEMS4))
    allocate(IWA(NSYMTX*NLBAND*ITEMS4))
    allocate(IWC(NLRES*NLRES*NLBAND*ITEMS2))
    allocate(CF(NLRES*NLBAND*NCONH*sfcoa_ITEMS))
    allocate(AP(NSYMTX*NLBAND*ITEMS4))
    allocate(CP(NLRES*NLRES*NLBAND*ITEMS2))

    CALL NRDCOV(IWA, IWC, QT, CF, QT, &
                IBIAS, QT, AP, QT,    &
                CP, QT, ROER, QT,     &
                SOER, QT, LVRES,      &
                NLRES,NLBAND,NCONH,QPRNT,ICOVS,ISTAT)

    deallocate(IWA)
    deallocate(IWC)
    deallocate(CF)
    deallocate(AP)
    deallocate(CP)
    IF(ISTAT.EQ.0) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT')
    ENDIF

    !*******************************************************************
    !
    !_____EXTRACTION OF OBSERVED TO STATIONS
    NWCOO  = ((NUMREP*3*5+NWSECT-1)  / NWSECT) * NWSECT
    NWBOBS = ((MAXPLAC*12+NWSECT-1) / NWSECT) * NWSECT
    allocate(IST(NLRES*sfcoa_ITEMS*NWSECT))
    allocate(BCOORD(NWCOO))
    allocate(IM15(NUMREP))
    allocate(IDLL(4*NUMREP))
    allocate(IOBS(NWBOBS))
    allocate(TTRL(NITRL*NJTRL))
    allocate(ZTRL(NITRL*NJTRL))
    allocate(CMOT3(3*NUMREP))
    allocate(CSPUSD(3*NUMREP))
    allocate(OBSLA(NUMREP))
    allocate(OBSLO(NUMREP))
    allocate(EXTFLG(NUMREP))

    IOBS(:) = 0

    !
    IF (.NOT. QOASFC) THEN
      NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',CITRES(ITEMT))
      IER = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',CITRES(ITEMZ))
      IF(NUM .GE. 0 .AND. IER .GE. 0 ) THEN
        IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,  &
                     IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,    &
                     IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                     EXT3)

        NUM = FSTLIR(ZTRL,IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',CITRES(ITEMZ))
        NUM = FSTLIR(TTRL,IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',CITRES(ITEMT))

        CALL INTHOR1(TTRL,NITRL,NJTRL,IUTRL,IG1X,IG2X,  &
                     IG3X,IG4X,.TRUE.,IKOD,IHMPS,ISTAT,X,Y, &
                     XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)
        IF (ISTAT .EQ. 0) THEN
          call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
          call rti_abort('sfcoa_oafyl: ABORT')
        ENDIF
        CALL INTHOR1(ZTRL,NITRL,NJTRL,IUTRL,IG1X,IG2X,  &
                     IG3X,IG4X,.TRUE.,IKOD,IHMPS,ISTAT,X,Y, &
                     XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)
        IF (ISTAT .EQ. 0) THEN
          call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
          call rti_abort('sfcoa_oafyl: ABORT')
        ENDIF
      ELSE
        WRITE(6,*) ' OAFYL - CHAMPS D ESSAI DE GZ ET TT - PAS TROUVER'
        WRITE(6,*) '       - AUCUNE EXTRAPOLATION DE PNM OU PSFC     '
        WRITE(6,*) '       - QUAND TSFC MANQUE                       '
        TTRL(:) = 999999.
        ZTRL(:) = 999999.
      ENDIF
    ELSE
      NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',' ')
      IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,  &
                   IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,    &
                   IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                   EXT3)
      IF (CGRTYPX .EQ. 'Z' .OR. CGRTYPX .EQ. 'U') THEN
        IG1MIN = IG1X
        IG2MIN = IG2X
        IG3MIN = IG3X
        IG4MIN = IG4X
        IF (CGRTYPX .EQ. 'Z') THEN
          NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','^^')
        ELSE
          NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','^>')
        ENDIF
        IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,  &
                     IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGTYPX,     &
                     IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                     EXT3)
        DO III=1, sfcoa_ITEMS
          IF (CITRES(III) .NE. 'YY') CITREAD = CITRES(III)
        ENDDO
        NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',CITREAD)
        IER = FSTPRM(NUM,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP,  &
                     IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,    &
                     IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                     EXT3)
        IER = FSTOPI('MSGLVL',2,0)
        NUM = FSTLIR(TTRL,IUTRL,NIX,NJX,NKX,-1,' ',LVRES(1),LFCST,-1,' ',CNOMX)
        CALL IDEXTRAP(INDERV,TTRL,NIX,NJX,IDA,LNMX,OBSLA,OBSLO,    &
                      EXTFLG,NUMREP,NSTNS,IUTRL,CGRTYPX,IG1X,IG2X, &
                      IG3X,IG4X)
        QOBRGN = .TRUE.
      ELSE
        TTRL(:) = 999999.
        ZTRL(:) = 999999.
        EXTFLG(:) = 0.
      ENDIF
    ENDIF

    !_____CALCULER LE NIVEAU SUPERIEUR DE L HUMIDITE
    DO LV = 1,NLRES
      IF(LVRES(LV).GE.LIMLVHU) NLEVHU = LV
    end DO

    WRITE(6,*)' **********************************************'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' *       DEBUT DE LA PARTIE DECODAGE          *'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' **********************************************'

    IF(QOASFC) THEN
      CALL SFCEXT(IOBS,BCOORD,IM15,CMOT3,DGRW,LSTTYP,LSTREP,  &
                  IDA,IDB,LNMX,IPOSIT,INDERV,ITEMP,           &
                  NREPTOT,NUMREP,MAXPLAC,NLRES,LVRES,         &
                  NITRL,NJTRL,CITRES,                         &
                  IG1TRL,IG2TRL,IG3TRL,IG4TRL,CGRTMIN,IG1MIN, &
                  IDLL,XLIM,CPOISFC,EXTFLG,ISTAT,             &
                  ADATA,OBSERR,BFLAGS,X,Y,CGTPTRL,CGTYPX)
      IF (ISTAT .EQ. 0) THEN
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: SFCEXT ERREUR')
      ENDIF
    ENDIF

    IF (NREPTOT .EQ. 0) THEN
      WRITE(6,*)' OAFYL-*****PROBLEME DECODAGE DES DONNEES '
      WRITE(6,*)'       AUCUN RAPPORT NE PEUT ETRE DECODE  '
      IF (CITRES(ITEMH) .NE. 'SD') THEN
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: PROBLEME DECODAGE DES DONNEES')
      ENDIF
    ENDIF

    allocate(IRES(NWBOBS))
    DO I=1, NWBOBS
      IRES(I) = IOBS(I)
    end DO

    WRITE(6,*)' **********************************************'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' *       FIN   DE LA PARTIE DECODAGE          *'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' **********************************************'

    !*****************************************************************
    !_____COMPUTE RESIDUALS
    WRITE(6,*)' **********************************************'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' *       DEBUT DE LA PARTIE CALCUL RESIDUS    *'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' **********************************************'

    IERREUR = 0
    IF ( CITRES(ITEMT) .EQ. 'TM' .OR. CITRES(ITEMH) .EQ. 'SD'   .OR. &
         CITRES(ITEMH) .EQ. 'UV' .OR. CITRES(ITEMH) .EQ. 'PR'   .OR. &
         CITRES(ITEMH) .EQ. 'DM' .OR. CITRES(ITEMT) .EQ. 'BIAS' .OR. &
         CITRES(ITEMT) .EQ. 'SSSA') THEN
      allocate(FL(NITRL*NJTRL*2))
    ELSE
      allocate(FL(NITRL*NJTRL*5))
    ENDIF

    IR1 = FSTLIR(XLAT,IUTRL,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,'C','LA')
    IR2 = FSTLIR(XLON,IUTRL,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,'C','LO')

    IF (QOASFC .AND. QOBRGN) THEN
      CALL RSFCRES(IRES,BCOORD,IUTRL,NUMREP,NREPTOT,QNOTRL, &
                   ADATA,BFLAGS,OBSERR,DGRW,CITRES)
    ELSE
      CALL RESIDE(IRES,IOBS,IBIAS,BCOORD,LVRES,XLAT,XLON,FL,DGRW,ROER, &
                  SOER,IUTRL,NPACK,NLRES,NITRL,NJTRL,NUMREP,NREPTOT,   &
                  ADATA,BFLAGS,OBSERR,NLBAND,QNOTRL,LFCST,QBND,CITRES, &
                  IKOD,IHMPS,X,Y,XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS,ISTAT)
    ENDIF
    IF (ISTAT .EQ. 0) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT')
    ENDIF
    IF(QNOTRL) THEN
      call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
      call rti_abort('sfcoa_oafyl: ABORT: TRIAL FLD IS MISSING')
    ENDIF

    WRITE(6,*)' **********************************************'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' *         FIN DE LA PARTIE CALCUL RESIDUS    *'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' **********************************************'

    INITOT = NREPTOT

    WRITE(6,*)' **********************************************'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' *       DEBUT DE LA PARTIE SUPEROBS          *'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' **********************************************'

    ISTAT = -1
    IF(QOAALT) THEN
      CALL DOSUP(ITEMP,ISTAMP,IM15,CMOT3,IDLL,                &
                 CSPUSD,IOBS,IRES,BCOORD,                     &
                 LSTTYP,LSTREP,NUMREP,NREPTOT,IPOSIT,MAXPLAC, &
                 NLRES,INITOT,9,19,IDA,IDB,LNMX,LVRES,        &
                 QOAALT,QOASFC,CPOIALT,CITRES,QOBGLB,QOBRGN,ISTAT,DGRW)
      IF(ISTAT.EQ.0) THEN
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: PROBLEM WITH DOSUP')
      ENDIF

      CALL DOSUP(ITEMP,ISTAMP,IM15,CMOT3,IDLL,                &
                 CSPUSD,IOBS,IRES,BCOORD,                     &
                 LSTTYP,LSTREP,NUMREP,NREPTOT,IPOSIT,MAXPLAC, &
                 NLRES,INITOT,5,6,IDA,IDB,LNMX,LVRES,         &
                 QOAALT,QOASFC,CPOIALT,CITRES,QOBGLB,QOBRGN,ISTAT,DGRW)
      IF(ISTAT.EQ.0) THEN
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: PROBLEM WITH DOSUP')
      ENDIF
    ENDIF

    IF (CITRES(ITEMT) .EQ. 'TM') THEN
      CALL DOSUP(ITEMP,ISTAMP,IM15,CMOT3,IDLL,                &
                 CSPUSD,IOBS,IRES,BCOORD,                     &
                 LSTTYP,LSTREP,NUMREP,NREPTOT,IPOSIT,MAXPLAC, &
                 NLRES,INITOT,12,13,IDA,IDB,LNMX,LVRES,       &
                 QOAALT,QOASFC,CPOISFC,CITRES,QOBGLB,QOBRGN,ISTAT,DGRW)
      IF (ISTAT .EQ. 0) THEN
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: PROBLEM WITH DOSUP')
      ENDIF
      CALL DOSUP(ITEMP,ISTAMP,IM15,CMOT3,IDLL,                &
                 CSPUSD,IOBS,IRES,BCOORD,                     &
                 LSTTYP,LSTREP,NUMREP,NREPTOT,IPOSIT,MAXPLAC, &
                 NLRES,INITOT,5,6,IDA,IDB,LNMX,LVRES,         &
                 QOAALT,QOASFC,CPOISFC,CITRES,QOBGLB,QOBRGN,ISTAT,DGRW)
      IF (ISTAT .EQ. 0) THEN
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: PROBLEM WITH DOSUP')
      ENDIF
      CALL DOSUP(ITEMP,ISTAMP,IM15,CMOT3,IDLL,                &
                 CSPUSD,IOBS,IRES,BCOORD,                     &
                 LSTTYP,LSTREP,NUMREP,NREPTOT,IPOSIT,MAXPLAC, &
                 NLRES,INITOT,8,19,IDA,IDB,LNMX,LVRES,        &
                 QOAALT,QOASFC,CPOISFC,CITRES,QOBGLB,QOBRGN,ISTAT,DGRW)
      IF (ISTAT .EQ. 0) THEN
        call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
        call rti_abort('sfcoa_oafyl: ABORT: PROBLEM WITH DOSUP')
      ENDIF
    ENDIF

    WRITE(6,*)' **********************************************'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' *         FIN DE LA PARTIE SUPEROBS          *'
    WRITE(6,*)' *                                            *'
    WRITE(6,*)' **********************************************'

    CALL LINKOB(IOBS,IRES,IM15,BCOORD,                   &
                NOEMAJ,LSTREP,LSTTYP,LVRES,NLRES,WIDTKM, &
                CMOT3,NUMREP,IDLL,DGRW,D60KM,PI,PJ,NREPTOT)

    !_____FAIRE LE LIEN ENTRE LE FICHIER PIVOT ET LE FICHIER DE SORTIE
    CALL LINKBRP(IDA,LNMX,CMOT3,IDLL,NREPTOT,ITEMP,IOUTDER,ISTAT)
    IF(ISTAT.EQ.0) THEN
      CALL SENDMSG('OA','PROBLEME DANS LINKBRP ',2)
      WRITE(6,*)' OAFYL - VA AFFECTER LE PROGRAMME OAREJ. '
      WRITE(6,*)'         LES MARQUEURS DE REJET NE SERONT PAS '
      WRITE(6,*)'         TOUS PRESENTS SUR LE FICHIER DE SORTIE '
    ENDIF

    !_____WRITE MAJOR GRID (P.S.)
    ISMAJ = 2
    NSMAJ = (NMAJ*NMAJ*3*3+NWSECT-1)/NWSECT
    CALL WRITDA(IUOR,NOEMAJ,NSMAJ,ISMAJ)
    CALL CHECDA(IUOR)

    !_____WRITE MINOR GRID (GAUSSIAN)
    ISMIN = 2 + NSMAJ
    NSMIN = (N1MIN*N2MIN*3*3 + NWSECT -1)/NWSECT
    CALL WRITDA(IUOR,NOEMIN,NSMIN,ISMIN)
    CALL CHECDA(IUOR)

    !_____WRITE STATION COORDINATES
    ISCOO = ISMIN + NSMIN
    NSCOO = MAX(1, (NREPTOT*3*5 + NWSECT - 1)/NWSECT )
    CALL WRITDA(IUOR,BCOORD,NSCOO,ISCOO)
    CALL CHECDA(IUOR)

    !_____WRITE OBSERVATIONS
    ISOBS = ISCOO + NSCOO
    NWBOBS = (IPOSIT - 1) * 12
    NSOBS = (NWBOBS + NWSECT - 1)/NWSECT

    !_____WRITE OBSERVATIONS
    CALL WRITDA(IUOR,IOBS,NSOBS,ISOBS)
    CALL CHECDA(IUOR)

    !_____WRITE RESIDUALS
    ISRES = ISOBS + NSOBS
    NSRES = NSOBS
    CALL WRITDA(IUOR,IRES,NSRES,ISRES)
    CALL CHECDA(IUOR)

    !_____INITIALIZE IOBS TO ZERO
    DO I=1,NWBOBS
      IOBS(I) = 0
    end DO

    !_____RESERVE SECTORS FOR OACHK
    ISCHK = ISRES + NSRES
    NSCHK = NSOBS

    CALL WRITDA(IUOR,IOBS,NSCHK,ISCHK)
    CALL CHECDA(IUOR)

    !_____RESERVE SECTORS FOR OAVER
    ISVER = ISCHK + NSCHK
    NSVER = NSOBS

    CALL WRITDA(IUOR,IOBS,NSVER,ISVER)
    CALL CHECDA(IUOR)

    !_____INTERPOLER LES FACTEURS D AMPLIFICATION DES ERREURS DE
    !     PREVISION AUX STATIONS
    NSEMOD = MAX(1, (NREPTOT*2 + NWSECT -1)/NWSECT )
    ISEMOD = ISVER + NSVER

    allocate(EMOD(NSEMOD*NWSECT))

    !_____INITIALISER LES FACTEURS A 1
    EMOD(:) = 1.0

    NOEMIN(1)  = 99999
    NOEMIN(2)  = 99999
    NOEMIN(3)  = 99999

    !_____BOUCLE SUR LE NOMBRE DE FACTEURS (2)
    factorLoop: DO N=1,2
      J = 1 + (N-1) * NREPTOT
      IF (QOASFC .AND. QOBRGN) THEN
        CALL FACREG(EMOD(J),BCOORD,NREPTOT,CNMEMOD(N),IUTRL)
      ELSE
        IREC = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ',CNMEMOD(N))
        IF (IREC .LT. 0) THEN     ! FACTEUR ABSENT
          WRITE(6,630) CNMEMOD(N)
          WRITE(6,640) CNMEMOD(N)
          cycle factorLoop
        ENDIF

        IER = FSTPRM(IREC,IDATX,IDEETX,NPASX,NIX,NJX,NKX,NBITX,DTYP, &
                     IP1X,IP2X,IP3X,CTPVARX,CNOMX,CETIKX,CGRTYPX,    &
                     IG1X,IG2X,IG3X,IG4X,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                     EXT3)
        IF ( CGRTMIN.NE.CGRTYPX .OR. IG1MIN.NE.IG1X .OR. IG2MIN.NE.IG2X .OR. &
              IG3MIN.NE.IG3X    .OR. IG4MIN.NE.IG4X ) THEN
          WRITE(6,650) CGRTYPX,CNMEMOD(N),CGRTMIN,IG1X,IG1MIN
          WRITE(6,640) CNMEMOD(N)
          cycle factorLoop
        ELSE     ! COMPATIBLE
          WRITE(6,660) CNMEMOD(N)
          allocate(FACP(NIX*NJX*NKX))
          IREC = FSTLIR(FACP,IUTRL,NIX,NJX,NKX,IDATX,CETIKX, &
                        IP1X,IP2X,IP3X,CTPVARX,CNOMX)
          CALL INTEMOD(EMOD(J),NREPTOT,FACP,NIX,NJX,NOEMIN,BCOORD, &
                       CGRTYPX,IG1X,IG2X,IG3X,IG4X,IUTRL)
          IF (ISTAT .EQ. 0) THEN
            CSTATUS = 'ABORT'
            cycle factorLoop
          ENDIF
          deallocate(FACP)
        ENDIF
      ENDIF
    end DO factorLoop

    !_____ECRIRE LE FACTEUR D AMPLIFICATION SUR LE FICHIER
    CALL WRITDA(IUOR,EMOD,NSEMOD,ISEMOD)
    CALL CHECDA(IUOR)

    !_____RE-WRITE LABEL
400 CALL WRITLBL(IUOR,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES,  &
                 DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,       &
                 ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD, &
                 LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

    !******************************************************************
    !_____END OF JOB, CLOSE ALL FILES
    call oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)

601 FORMAT(1X,'DERIVATE DATE STAMP = ',I10,5X,'RUN STAMP = ',I10)
610 FORMAT('1BEGIN OBJECTIVE ANALYSIS USING DATA VALID AT ',5A4,   &
           ' WITH DATA CUTOFF TIME OF +',I5,3X,'HOURS',            &
           I5,3X,'MINUTES')
630 FORMAT('0','FACTEUR D AMPLIFICATION ',A4,' N EST PAS SUR LE ','FICHIER')
640 FORMAT(' FACTEUR ',A4,' = 1')
650 FORMAT('GRID TYPE ',A1,' OF FAC ',A4,' IS NOT THE SAME',       &
           ' AS TYPE ',A1,' EXPECTED. IG1=',I6,' INSTEAD OF ',I6)
660 FORMAT(' FACTEUR D AMPLIFICATION ',A4,' LU DU FICHIER')

  contains

    subroutine oafyl_closeAllFiles(IUTRL, ICOVM, INDERV, IOUTDER, ITEMP, IUOR, ICOVS)
    !
    !:Purpose: Close all files opened by 'sfcoa_oafyl'
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IUTRL
    integer, intent(in) :: ICOVM
    integer, intent(in) :: INDERV
    integer, intent(in) :: IOUTDER
    integer, intent(in) :: ITEMP
    integer, intent(in) :: IUOR
    integer, intent(in) :: ICOVS

    !Locals:
    integer :: ier

    IER = FSTFRM(IUTRL)
    IER = FSTFRM(ICOVM)

    IER = MRFCLS(INDERV)
    IER = MRFCLS(IOUTDER)
    IER = MRFCLS(ITEMP)

    CALL CLOSDA(IUOR)

    CLOSE(ICOVS)

    end subroutine oafyl_closeAllFiles

  end subroutine sfcoa_oafyl


  !--------------------------------------------------------------------------
  ! writlbl (private)
  !--------------------------------------------------------------------------
  subroutine writlbl(IUOR,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES,  &
                     DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,ISOBS,NSOBS, &
                     ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD, &
                     LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)
    !
    !:Purpose: Group all this information passed as argument into a
    !          single blob to write to a file.
    !
    !AUTEUR   - C. THIBEAULT  AVR 91
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IUOR ! NO. D'UNITE FICHIER OBS/RES
    character(len=12), intent(in) :: CETIKET
    character(len=1), intent(in) :: CGRTMIN
    character(len=4), intent(in) :: CITANL(sfcoa_ITEMS)
    character(len=4), intent(in) :: CITRES(sfcoa_ITEMS)
    integer, intent(out) :: ITANL(sfcoa_ITEMS)
    integer, intent(out) :: ITRES(sfcoa_ITEMS)
    integer, intent(in) :: NITANL
    integer, intent(in) :: NITRES
    real,    intent(in) :: DGRW
    integer, intent(in) :: ICUTOFF
    integer, intent(in) :: ISTAMP
    integer, intent(in) :: ISMAJ
    integer, intent(in) :: NSMAJ
    integer, intent(in) :: ISMIN
    integer, intent(in) :: NSMIN
    integer, intent(in) :: ISCOO
    integer, intent(in) :: NSCOO
    integer, intent(in) :: ISOBS
    integer, intent(in) :: NSOBS
    integer, intent(in) :: ISRES
    integer, intent(in) :: NSRES
    integer, intent(in) :: ISCHK
    integer, intent(in) :: NSCHK
    integer, intent(in) :: ISVER
    integer, intent(in) :: NSVER
    integer, intent(in) :: ISEMOD
    integer, intent(in) :: NSEMOD
    integer, intent(in) :: LVANL(MAXLEV)
    integer, intent(in) :: NFHRS
    integer, intent(in) :: NREPTOT
    integer, intent(in) :: LVRES(MAXLEV)
    integer, intent(in) :: NLRES
    integer, intent(in) :: IG1MIN
    integer, intent(in) :: IG2MIN
    integer, intent(in) :: IG3MIN
    integer, intent(in) :: IG4MIN

    !Locals:
    type(OALABEL_struct) :: oalabel
    integer :: IT, ETIKET(3), GRTMIN, label(labelSize)

    !_____ECRIRE LE LABEL

    READ(CETIKET,'(A4,A4,A4)') ETIKET(1),ETIKET(2),ETIKET(3)
    READ(CGRTMIN,'(A1)') GRTMIN

    DO IT=1,NITANL
      READ(CITANL(IT),'(A4)') ITANL(IT)
    end DO

    DO IT=1,NITRES
      READ(CITRES(IT),'(A4)') ITRES(IT)
    end DO

    oaLabel%CMKM      = CMKM
    oaLabel%DGRW      = DGRW
    oaLabel%D60       = D60
    oaLabel%D60KM     = D60KM
    oaLabel%ICUTOFF   = ICUTOFF
    oaLabel%ISTAMP    = ISTAMP
    oaLabel%PI        = PI
    oaLabel%PJ        = PJ
    oaLabel%RE2KM     = RE2KM

    oaLabel%ISMAJ     = ISMAJ
    oaLabel%NSMAJ     = NSMAJ
    oaLabel%ISMIN     = ISMIN
    oaLabel%NSMIN     = NSMIN
    oaLabel%ISCOO     = ISCOO
    oaLabel%NSCOO     = NSCOO
    oaLabel%ISOBS     = ISOBS
    oaLabel%NSOBS     = NSOBS
    oaLabel%ISRES     = ISRES
    oaLabel%NSRES     = NSRES
    oaLabel%ISCHK     = ISCHK
    oaLabel%NSCHK     = NSCHK
    oaLabel%ISVER     = ISVER
    oaLabel%NSVER     = NSVER
    oaLabel%ISEMOD    = ISEMOD
    oaLabel%NSEMOD    = NSEMOD

    oaLabel%LIMLVHU   = LIMLVHU
    oaLabel%LVANL(:)  = LVANL(:)
    oaLabel%NLANL     = NLANL
    oaLabel%NFHRS     = NFHRS

    oaLabel%NREPTOT   = NREPTOT
    oaLabel%ETIKET(:) = ETIKET(:)

    oaLabel%LVRES(:)  = LVRES(:)
    oaLabel%NLRES     = NLRES

    oaLabel%ITRES(:)  = ITRES(:)
    oaLabel%NITRES    = NITRES

    oaLabel%ITANL(:)  = ITANL(:)
    oaLabel%NITANL    = NITANL

    oaLabel%N1MIN     = N1MIN
    oaLabel%N2MIN     = N2MIN
    oaLabel%GRTMIN    = GRTMIN
    oaLabel%IG1MIN    = IG1MIN
    oaLabel%IG2MIN    = IG2MIN
    oaLabel%IG3MIN    = IG3MIN
    oaLabel%IG4MIN    = IG4MIN

    label(:) = 0
    label = TRANSFER(oaLabel, label)

    CALL WRITDA(IUOR,LABEL,1,1)
    CALL CHECDA(IUOR)

    WRITE(6,600) CETIKET,CGRTMIN
    WRITE(6,601) (CITANL(IT),IT=1,NITANL)
    WRITE(6,602) (CITRES(IT),IT=1,NITRES)

600 FORMAT(1X,'CETIKET ',A12,2X,'CGRTMIN ',A1)
601 FORMAT(1X,'CITANL ',5(A4,1X))
602 FORMAT(1X,'CITRES ',5(A4,1X))

  end subroutine writlbl

  !--------------------------------------------------------------------------
  ! oagrid (private)
  !--------------------------------------------------------------------------
  subroutine oagrid(NOEMAJ,NOEMIN,XLAT,XLON,NA,NMAJ,D60,D60KM,DGRW,PI,PJ)
    !
    !:Purpose:
    !
    !AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    implicit none

    !Arguments:
    INTEGER, intent(in)  :: NA ! DIMENSION DE LA GRILLE MINEURE
    INTEGER, intent(in)  :: NMAJ ! DIMENSION DE LA GRILLE MAJEURE
    INTEGER, intent(out) :: NOEMAJ(NMAJ,NMAJ,3,3) ! GRILLE MAJEURE (P.S. NORD)
    INTEGER, intent(out) :: NOEMIN(3,3,NA) ! GRILLE MINEURE
    REAL,    intent(in)  :: D60 ! DISTANCE EN METRES ENTRE LES POINTS DE LA GRILLE MAJEURE A 60 DEGRES DE LATITUDE
    REAL,    intent(in)  :: D60KM ! DISTANCE EN KILOMETRES ENTRE LES POINTS DE LA GRILLE A 60 DEGRES DE LATITUDE
    REAL,    intent(in)  :: DGRW ! ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
    REAL,    intent(in)  :: PI ! COORDONNEES DU POLE DANS LA GRILLE MAJEURE
    REAL,    intent(in)  :: PJ ! COORDONNEES DU POLE DANS LA GRILLE MAJEURE
    REAL,    intent(in)  :: XLAT(NA) ! LATITUDES DE LA GRILLE MINEURE
    REAL,    intent(in)  :: XLON(NA) ! LONGITUDES DE LA GRILLE MINEURE

    !--------------------------------------------------------------------
    ! BITS LAYOUT OF (NOEMAJ(1,1,N),N=1,3)
    ! BIT 0 IS ON THE RIGHT OF THE WORD
    !
    ! NOEMAJ(1,1,1)   00-15     0
    !                 16-39     LONGITUDE * 10000.
    !                 40-63     (LATITUDE+90.) * 10000.
    !
    ! NOEMAJ(1,1,2)   00-15     LNKN2
    !                 16-31     LNKN1
    !                    32     FLAG
    !                    33     FLAG
    !                 34-43     0
    !                 44-63     X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3)   00-15     LNKS2
    !                 16-31     LNKS1
    !                    32     FLAG
    !                    33     FLAG
    !                 34-43     0
    !                 44-63     Y COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,3)   LNKN2
    ! NOEMAJ(1,1,4)   LNKN1
    ! NOEMAJ(1,1,5)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,6)   LNKS2
    ! NOEMAJ(1,1,7)   LNKS1
    ! NOEMAJ(1,1,8)   Y COORD * 10. + 500000.
    ! NOEMAJ(1,1,9)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    !
    ! NOEMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    ! NOEMAJ(1,1,2,1)   LNKN2  (link to minor node, northern hem.)
    ! NOEMAJ(1,1,2,2)   LNKN1  (link to observation, nrn. hem.)
    ! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3,1)   LNKS2  (link to minor node, southern hem.)
    ! NOEMAJ(1,1,3,2)   LNKS1  (link to observation, srn. hem.)
    ! NOEMAJ(1,1,3,3)   Y COORD * 10. + 500000.
    !
    !  IN NEW WORD NOEMAJ(1,1,1,3), BIT PATTERN IS
    !
    !                 N. HEM.
    !   BIT 0 <-  NOEMAJ(1,1,2) BIT 32
    !   BIT 1 <-  NOEMAJ(1,1,2) BIT 33
    !                 S. HEM.
    !   BIT 2 <-  NOEMAJ(1,1,3) BIT 32
    !   BIT 3 <-  NOEMAJ(1,1,3) BIT 33
    !

    !Locals:
    INTEGER I,J,K0,K1
    REAL    DLAT,DLON,X,Y

    IF (NMAJ .GT. 99) WRITE(6,*)' OAGRID-NMAJ > 99 ',NMAJ

    DO J=1,NMAJ
      DO I=1,NMAJ
        NOEMAJ(I,J,1,3) = 0
        NOEMAJ(I,J,2,1) = 0
        NOEMAJ(I,J,2,2) = 0
        NOEMAJ(I,J,3,1) = 0
        NOEMAJ(I,J,3,2) = 0
      end DO
    end DO

    DO J=1,NMAJ
      Y = real(J) - PJ + .5
      DO I=1,NMAJ
        X = real(I) - PI + .5
        CALL LLFXY(DLAT,DLON,X,Y,D60,DGRW,1)
        IF(DLON.LT.0.) DLON = DLON + 360.
        K0 = NINT(10000.*(90. + DLAT))
        K1 = NINT(10000.*DLON)
        NOEMAJ(I,J,1,1) = K0
        NOEMAJ(I,J,1,2) = K1
        K0 = NINT(X * D60KM * 10. + 500000.)
        K1 = NINT(Y * D60KM * 10. + 500000.)
        NOEMAJ(I,J,2,3) = K0
        NOEMAJ(I,J,3,3) = K1
      end DO
    end DO

    CALL GRILMIN(NOEMAJ,NOEMIN,XLAT,XLON,NA,NMAJ,DGRW,D60KM,PI,PJ)

  end subroutine oagrid

  !--------------------------------------------------------------------------
  ! grilmin (private)
  !--------------------------------------------------------------------------
  subroutine grilmin(NOEMAJ,NOEMIN,XLAT,XLON,NA,NMAJ,DGRW,D60KM,PI,PJ)
    !
    !:Purpose:
    !
    !AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
    !
    !REVISION 001 - C CHARETTE  FEV 88
    !               CHANGER APPEL A XYFLL POUR L'HEMISPHERE SUD
    !
    !REVISION 002 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    implicit none

    !Arguments:
    INTEGER, intent(in)  :: NA ! DIMENSION DE LA GRILLE MINEURE
    INTEGER, intent(in)  :: NMAJ ! DIMENSION DE LA GRILLE MAJEURE
    INTEGER, intent(inout) :: NOEMAJ(NMAJ,NMAJ,3,3) ! GRILLE MAJEURE (P.S. NORD)
    INTEGER, intent(out) :: NOEMIN(3,3,NA) ! GRILLE MINEURE
    REAL,    intent(in)  :: D60KM ! DISTANCE EN KILOMETRES ENTRE LES POINTS DE LA GRILLE A 60 DEGRES DE LATITUDE
    REAL,    intent(in)  :: DGRW ! ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
    REAL,    intent(in)  :: PI ! COORDONNEES DU POLE DANS LA GRILLE MAJEURE
    REAL,    intent(in)  :: PJ ! COORDONNEES DU POLE DANS LA GRILLE MAJEURE
    REAL,    intent(in)  :: XLAT(NA) ! LATITUDES DE LA GRILLE MINEURE
    REAL,    intent(in)  :: XLON(NA) ! LONGITUDES DE LA GRILLE MINEURE
    !
    ! BITS LAYOUT OF (NOEMAJ(1,1,N),N=1,3)
    ! BIT 0 IS ON THE RIGHT OF THE WORD
    !
    ! NOEMAJ(1,1,1)   00-15     0
    !                 16-39     LONGITUDE * 10000.
    !                 40-63     (LATITUDE+90.) * 10000.
    !
    ! NOEMAJ(1,1,2)   00-15     LNKN2
    !                 16-31     LNKN1
    !                    32     FLAG
    !                    33     FLAG
    !                 34-43     0
    !                 44-63     X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3)   00-15     LNKS2
    !                 16-31     LNKS1
    !                    32     FLAG
    !                    33     FLAG
    !                 34-43     0
    !                 44-63     Y COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,3)   LNKN2
    ! NOEMAJ(1,1,4)   LNKN1
    ! NOEMAJ(1,1,5)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,6)   LNKS2
    ! NOEMAJ(1,1,7)   LNKS1
    ! NOEMAJ(1,1,8)   Y COORD * 10. + 500000.
    ! NOEMAJ(1,1,9)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    !
    ! NOEMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    ! NOEMAJ(1,1,2,1)   LNKN2
    ! NOEMAJ(1,1,2,2)   LNKN1
    ! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3,1)   LNKS2
    ! NOEMAJ(1,1,3,2)   LNKS1
    ! NOEMAJ(1,1,3,3)   Y COORD * 10. + 500000.
    !
    !  IN NEW WORD NOEMAJ(1,1,1,3), BIT PATTERN IS
    !
    !                 N. HEM.
    !   BIT 0 <-  NOEMAJ(1,1,2) BIT 32
    !   BIT 1 <-  NOEMAJ(1,1,2) BIT 33
    !                 S. HEM.
    !   BIT 2 <-  NOEMAJ(1,1,3) BIT 32
    !   BIT 3 <-  NOEMAJ(1,1,3) BIT 33
    !
    ! BITS LAYOUT OF (NOEMIN(N,1),N=1,3)
    ! BIT 0 IS ON THE RIGHT OF THE WORD
    !
    ! NOEMIN(1,1)     00-15     NODE NUMBER
    !                 16-39     LONGITUDE * 10000.
    !                 40-63     (LATITUDE+90.) * 10000.
    !
    ! NOEMIN(2,1)     00-07     0
    !                 08-23     LNKN2
    !                 24-43     YN COORD * 10. + 500000.
    !                 44-63     XN COORD * 10. + 500000.
    !
    ! NOEMIN(3,1)     00-07     0
    !                 08-23     LNKS2
    !                 24-43     YS COORD * 10. + 500000.
    !                 44-63     XS COORD * 10. + 500000.
    !
    !
    ! NOEMIN(1,1,1)   NODE NUMBER
    ! NOEMIN(1,2,1)   (LATITUDE+90.) * 10000.
    ! NOEMIN(1,3,1)   LONGITUDE * 10000.
    !
    ! NOEMIN(2,1,1)   LNKN2
    ! NOEMIN(2,2,1)   YN COORD * 10. + 500000.
    ! NOEMIN(2,3,1)   XN COORD * 10. + 500000.
    !
    ! NOEMIN(3,1,1)   LNKS2
    ! NOEMIN(3,2,1)   YS COORD * 10. + 500000.
    ! NOEMIN(3,3,1)   XS COORD * 10. + 500000.
    !

    !Locals:
    INTEGER K0,K1,K3,NODE
    REAL    XN,XS,YN,YS,YLON

    DO NODE=1,NA
      !_______NORD
      K0 = NINT(10000.*(XLAT(NODE) + 90.))
      K1 = NINT(10000.*XLON(NODE))
      NOEMIN(1,1,NODE) = NODE
      NOEMIN(1,2,NODE) = K0
      NOEMIN(1,3,NODE) = K1

      YLON = XLON(NODE)
      IF (YLON .GT. 180.) YLON = YLON-360.
      IF (XLAT(NODE) .GE. 0.) THEN
        CALL XYFLL(XN,YN,XLAT(NODE),YLON,1000.,DGRW,1)
        K0 = int( XN / D60KM + PI )
        K1 = int( YN / D60KM + PJ )
        K3 = NOEMAJ(K0,K1,2,1)
        NOEMAJ(K0,K1,2,1) = NODE
        NOEMAJ(K0,K1,1,3) = IOR(1,NOEMAJ(K0,K1,1,3))

        K0 = NINT(XN * 10. + 500000.)
        K1 = NINT(YN * 10. + 500000.)
        NOEMIN(2,1,NODE) = K3
        NOEMIN(2,2,NODE) = K1
        NOEMIN(2,3,NODE) = K0
      ELSE
        !_________SUD
        CALL XYFLL(XS,YS,XLAT(NODE),YLON,1000.,-DGRW,2)
        K0 = int( XS / D60KM + PI )
        K1 = int( YS / D60KM + PJ )
        K3 = NOEMAJ(K0,K1,3,1)
        NOEMAJ(K0,K1,3,1) = NODE
        NOEMAJ(K0,K1,1,3) = IOR(4,NOEMAJ(K0,K1,1,3))
        K0 = NINT(XS * 10. + 500000.)
        K1 = NINT(YS * 10. + 500000.)
        NOEMIN(3,1,NODE) = K3
        NOEMIN(3,2,NODE) = K1
        NOEMIN(3,3,NODE) = K0
      ENDIF
    end DO

  end subroutine grilmin

  !--------------------------------------------------------------------------
  ! oapren (private)
  !--------------------------------------------------------------------------
  subroutine oapren(IFIELD,IUN,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                    CETIKET,IP1,IP2,IP3,CTYPVAR,CNOMVAR,CGRTYP, &
                    IG1,IG2,IG3,IG4)
    !
    !:Purpose: COMBINER EN UN SEUL APPEL LA S/R LIRE ET LA S/R PARAMS
    !          CE QUI ALLEGE UN PEU LA PROGRAMMATION DE SS-PROGRAMME OU DOIT
    !          LIRE DES CHAMPS AVEC DIFFERENTES GRILLES ET DONT LA PRESENCE N'EST
    !          PAS ASSUREE AU DEPART
    !          (VERSION MODIFIEE DU SOUS-PROGRAMME PRENDRE DU MODELE SDF)
    !
    !AUTEUR   - C. THIBEAULT - C. CHARETTE - SEP 86
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    implicit none

    !Arguments:
    INTEGER, intent(in)    :: IUN ! NUMERO D'UNITE FORTRAN
    integer, intent(out)   :: NI ! 1-ERE DIMENSION DU CHAMP
    integer, intent(out)   :: NJ ! 2-IEME DIMENSION DU CHAMP
    integer, intent(out)   :: NK ! TROISIEME DIMENSION
    integer, intent(out)   :: IFIELD(:) ! CHAMP LU, SI ABSENT LES VALEURS ORIGINALES RESTENT INTACTES
    logical, intent(out)   :: QPRESEN ! INDICATEUR LOGIQUE INDIQUANT SI LA LECTURE EST FAITE
    integer, intent(inout) :: DATE ! DATE DE VALIDATION
    integer, intent(out)   :: DEET ! INTERVALLE DU PAS DE TEMPS
    integer, intent(out)   :: NPAS ! NOMBRE DE PAS DE TEMPS
    integer, intent(in)    :: IP1 ! DESCRIPTEUR 1 ( NORMALEMENT LE NIVEAU)
    integer, intent(in)    :: IP2 ! DESCRIPTEUR 2 ( NORMALEMENT L'HEURE)
    integer, intent(in)    :: IP3 ! DESCRIPTEUR 3 ( LIBRE )
    integer, intent(out)   :: IG1 ! CARACTERISTIQUE 1 DE LA GRILLE
    integer, intent(out)   :: IG2 ! CARACTERISTIQUE 2 DE LA GRILLE
    integer, intent(out)   :: IG3 ! CARACTERISTIQUE 3 DE LA GRILLE
    integer, intent(out)   :: IG4 ! CARACTERISTIQUE 4 DE LA GRILLE
    character(len=12), intent(inout) :: CETIKET ! ETIQUETTE
    character(len=1),  intent(out)   :: CGRTYP ! TYPE DE GRILLE
    character(len=1),  intent(in)    :: CTYPVAR ! TYPE DE VARIABLE
    character(len=4),  intent(in)    :: CNOMVAR ! LE NOM DE LA VARIABLE

    !Locals:
    INTEGER :: IELA,IER,NBITS
    INTEGER :: IPD1,IPD2,IPD3
    INTEGER :: DTYP,DUM1,DUM2,DUM3,DUM4,DUM5,DUM6,DUM7
    CHARACTER(len=4) :: CNVAR
    CHARACTER(len=1) :: CTVAR

    IELA = FSTLIR(IFIELD,IUN,NI,NJ,NK,DATE,CETIKET,IP1,IP2,IP3,CTYPVAR,CNOMVAR)

    QPRESEN = IELA .GE. 0

    IF( ( QPRESEN )) THEN
      IER = FSTPRM(IELA,DATE,DEET,NPAS,NI,NJ,NK,NBITS,DTYP,   &
                   IPD1,IPD2,IPD3,CTVAR,CNVAR,CETIKET,CGRTYP, &
                   IG1,IG2,IG3,IG4,                           &
                   DUM1,DUM2,DUM3,DUM4,DUM5,DUM6,DUM7)
    ENDIF

  end subroutine oapren

  !--------------------------------------------------------------------------
  ! oapren_real (private)
  !--------------------------------------------------------------------------
  subroutine oapren_real(FIELD,IUN,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,      &
                         CETIKET,IP1,IP2,IP3,CTYPVAR,CNOMVAR,CGRTYP, &
                         IG1,IG2,IG3,IG4)
    !
    !:Purpose: COMBINER EN UN SEUL APPEL LA S/R LIRE ET LA S/R PARAMS
    !          CE QUI ALLEGE UN PEU LA PROGRAMMATION DE SS-PROGRAMME OU DOIT
    !          LIRE DES CHAMPS AVEC DIFFERENTES GRILLES ET DONT LA PRESENCE N'EST
    !          PAS ASSUREE AU DEPART
    !          (VERSION MODIFIEE DU SOUS-PROGRAMME PRENDRE DU MODELE SDF)
    !
    !AUTEUR   - C. THIBEAULT - C. CHARETTE - SEP 86
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    implicit none

    !Arguments:
    INTEGER, intent(in)    :: IUN ! NUMERO D'UNITE FORTRAN
    integer, intent(out)   :: NI ! 1-ERE DIMENSION DU CHAMP
    integer, intent(out)   :: NJ ! 2-IEME DIMENSION DU CHAMP
    integer, intent(out)   :: NK ! TROISIEME DIMENSION
    real,    intent(out)   :: FIELD(:) ! CHAMP LU, SI ABSENT LES VALEURS ORIGINALES RESTENT INTACTES
    logical, intent(out)   :: QPRESEN ! INDICATEUR LOGIQUE INDIQUANT SI LA LECTURE EST FAITE
    integer, intent(inout) :: DATE ! DATE DE VALIDATION
    integer, intent(out)   :: DEET ! INTERVALLE DU PAS DE TEMPS
    integer, intent(out)   :: NPAS ! NOMBRE DE PAS DE TEMPS
    integer, intent(in)    :: IP1 ! DESCRIPTEUR 1 ( NORMALEMENT LE NIVEAU)
    integer, intent(in)    :: IP2 ! DESCRIPTEUR 2 ( NORMALEMENT L'HEURE)
    integer, intent(in)    :: IP3 ! DESCRIPTEUR 3 ( LIBRE )
    integer, intent(out)   :: IG1 ! CARACTERISTIQUE 1 DE LA GRILLE
    integer, intent(out)   :: IG2 ! CARACTERISTIQUE 2 DE LA GRILLE
    integer, intent(out)   :: IG3 ! CARACTERISTIQUE 3 DE LA GRILLE
    integer, intent(out)   :: IG4 ! CARACTERISTIQUE 4 DE LA GRILLE
    character(len=12), intent(inout) :: CETIKET ! ETIQUETTE
    character(len=1),  intent(out)   :: CGRTYP ! TYPE DE GRILLE
    character(len=1),  intent(in)    :: CTYPVAR ! TYPE DE VARIABLE
    character(len=4),  intent(in)    :: CNOMVAR ! LE NOM DE LA VARIABLE

    !Locals:
    INTEGER :: IELA,IER,NBITS
    INTEGER :: IPD1,IPD2,IPD3
    INTEGER :: DTYP,DUM1,DUM2,DUM3,DUM4,DUM5,DUM6,DUM7
    CHARACTER(len=4) :: CNVAR
    CHARACTER(len=1) :: CTVAR

    IELA = FSTLIR(FIELD,IUN,NI,NJ,NK,DATE,CETIKET,IP1,IP2,IP3,CTYPVAR,CNOMVAR)

    QPRESEN = IELA .GE. 0

    IF( ( QPRESEN )) THEN
      IER = FSTPRM(IELA,DATE,DEET,NPAS,NI,NJ,NK,NBITS,DTYP,   &
                   IPD1,IPD2,IPD3,CTVAR,CNVAR,CETIKET,CGRTYP, &
                   IG1,IG2,IG3,IG4,                           &
                   DUM1,DUM2,DUM3,DUM4,DUM5,DUM6,DUM7)
    ENDIF

  end subroutine oapren_real

  !--------------------------------------------------------------------------
  ! nxtcov (private)
  !--------------------------------------------------------------------------
  subroutine nxtcov(LISTNR,NLEVR,CETIKET,ICOVS,ICOVM,ISTAT,QBIAS)
    !
    !:Purpose: - EXTRAIT LES STATISTIQUES ET LES COEFFICIENTS
    !            ASSOCIES AU MODELE DEFINI DANS 'CETIKET'.
    !          - EN CAS DE PROBLEME UTILISE LES STATISTIQUES DE SOUTIEN.
    !          - IMPRIME DIVERS MESSAGES D'ERREUR.
    !
    !AUTEUR   - C CHARETTE  RPN  DEC 88
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    !NOTE     - SI NLEVR=0, NLEVR EST MIS EGAL A NOMBRE DE NIVEAUX
    !           DE STATISTIQUES LU DU FICHIER ICOVM. EN PLUS LA LISTE
    !           DES NIVEAUX LUS EST COPIEE DANS LISTNR.
    !
    implicit none

    !Arguments:
    INTEGER, intent(inout) :: LISTNR(:) ! LISTE DE NIVEAUX DE RESIDUS OU DE STATISTIQUES SELON LE CAS
    INTEGER, intent(in)    :: ICOVS ! UNITE DU FICHIER SEQ A ECRIRE
    integer, intent(in)    :: ICOVM ! UNITE DU FICHIER STD A LIRE
    integer, intent(out)   :: ISTAT ! INDICATEUR D'ERREUR FATALE (0 = ERREUR)
    integer, intent(inout) :: NLEVR ! NOMBRE DE NIVEAUX DE RESIDUS OU DE STATISTIQUES SELON LE CAS
    LOGICAL, intent(in)    :: QBIAS ! CLE LOGIQUE

    !Constants:
    INTEGER, parameter :: IDTYP(MAXIDTP) = (/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19, &
                                             20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35, &
                                             36,37,38,39,40,41,42,43,44,45,46,47 /)
    CHARACTER(len=4),  parameter :: CIT4(ITEMS4) = (/ 'UU' , 'GZ' , 'TT' , 'ES' /)
    CHARACTER(len=4),  parameter :: CIT5(sfcoa_ITEMS)  = (/ 'UU' , 'VV' , 'GZ' , 'TT' , 'ES' /)
    CHARACTER(len=4),  parameter :: CZTTH(2) = (/ 'ZT' , 'TH' /)
    CHARACTER(len=40), parameter :: MSG1 = 'STATISTICS MISSING - NO BACKUP'
    CHARACTER(len=40), parameter :: MSG2 = 'STATISTICS BAD OR MISSING - BCKUP USED'

    !Locals:
    INTEGER :: NCONH, NLEV,  NLBAND, NSYMTX
    INTEGER :: INDTP,MEM,NSYMTR,NLVRSQR
    INTEGER :: IREC,DATE,DEET,NPAS,NI,NJ,NK
    INTEGER :: IG1,IG2,IG3,IG4
    INTEGER :: ISTMPS
    INTEGER :: I, J, K, MNS, MMR, IT
    INTEGER :: LIST(MAXLEV)
    INTEGER :: NHRS,DIMEN,LLL
    real(8) :: xnhrs
    REAL, allocatable :: INDB1(:), INDB2(:)
    integer :: LISTNS(MAXLEV)
    LOGICAL :: QPRESEN
    CHARACTER(len=1)  :: CGRTYP
    CHARACTER(len=12) :: CETIKET ! ETIKET DU MODELE DONT LES STATISTIQUES SONT DESIREES.

    ISTAT =-1

    !_____INITIALISE LIST
    !
    DO I=1,MAXLEV
      LIST(I)=-1
    end DO

    !****************************************************************
    !_____OBTENIR NLEV, NLBAND DU CHAMP 'GZ','H'
    IREC = FSTINF(ICOVM,NI,NJ,NK,-1,CETIKET,-1,-1,IDTYP(1),'H','GZ')

    IF(IREC.LT.0)  THEN
      ISTAT=0
      WRITE(6,*)'DE NXTCOV - CHAMP  GZ, H -MANQUE  '
      CALL SENDMSG('OA','NXTCOV-PROBLEME FICHIER DE STATISTIQUES',1)
      RETURN
    ENDIF

    NLEV  =NI
    NLBAND=NJ
    NCONH =NK
    NSYMTX=NLEV*(NLEV+1)/2
    MEM = MAX(NSYMTX*NLBAND*ITEMS4,NLEV*NLEV*NLBAND*ITEMS2)

    allocate(INDB1(MEM))
    allocate(INDB2(MEM))
    !****************************************************************
    !_____OBTENIR LA LISTE DE NIVEAU DE STATS
    DATE=-1
    CALL OAPREN(LISTNS,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                CETIKET,-1,-1,IDTYP(1),'K','LV  ',CGRTYP,     &
                IG1,IG2,IG3,IG4)
    IF(.NOT.QPRESEN)THEN
      ISTAT=0
      WRITE(6,*)'DE NXTCOV - LISTE DE NIVEAUX DE STATS MANQUE-AVORTER'
      RETURN
    ENDIF

    NHRS = (DEET*NPAS)/3600
    XNHRS = NHRS
    CALL INCDATR(ISTMPS,DATE,XNHRS)

    WRITE(6,640)
    WRITE(6,641) CETIKET,ISTMPS
    WRITE(6,642) NLEV,NLBAND

    !_____PROCESSING DES NIVEAUX
    IF(NLEVR.EQ.0)THEN
      !__________NIVEAUX DE RESIDUS = NIVEAUX DE STATISTIQUES
      DO I=1,NLEV
        LISTNR(I) = LISTNS(I)
        LIST(I)   = LISTNS(I)
      end DO
      NLEVR=NLEV
    ELSE
      !__________NIVEAUX DE RESIDUS = SOUS-ENS DES NIEAUX DE STATS
      iLoop: DO I=1,NLEVR
        DO J=1,NLEV
          IF(LISTNR(I).EQ.LISTNS(J))THEN
            LIST(J) = LISTNS(J)
            cycle iLoop
          ENDIF
        end DO

        !____________ERREUR DANS LES NIVEAUX DE RESIDUS
        WRITE(6,600)
        WRITE(6,630)
        WRITE(6,610)(LISTNR(K),K=1,NLEVR)
        WRITE(6,620)(LISTNS(K),K=1,NLEV)
        ISTAT=0
        RETURN
      end DO iLoop
    ENDIF

    WRITE(6,630)
    WRITE(6,610)(LISTNR(K),K=1,NLEVR)
    WRITE(6,620)(LISTNS(K),K=1,NLEV)

    !_____ECRIRE NLEVR,NLBAND,ISTMPS, NCONH SUR ICOVS
    WRITE(ICOVS) NLEVR,NLBAND,ISTMPS,NCONH

    NSYMTR=NLEVR*(NLEVR+1)/2
    NLVRSQR=NLEVR*NLEVR
    !****************************************************************
    !_____LIRE NOMBRE DE STATIONS UTILISEES/BANDE/ITEM OU PAIRES D'ITEMS
    !
    !     AUTO COVARIANCES
    INDTP = 1
    MNS=NSYMTR*NLBAND*ITEMS4
    DO IT=1,ITEMS4  ! LOOP SUR (UU-GZ-TT-ES)
      DATE=ISTMPS
      CALL OAPREN_real(INDB1(INDTP:INDTP+MNS-1),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                       CETIKET,-1,-1,IDTYP(1),'N',CIT4(IT),CGRTYP,IG1,IG2,IG3,IG4)

      IF(.NOT.QPRESEN)THEN
        WRITE(6,*)'DE NXTCOV - NOMBRE DE STATIONS MANQUE-MIS A ZERO'
        CALL SENDMSG('OA',MSG2,2)
        DO I=1,MNS
          INDB1(INDTP+I-1)=0.0
        end DO
        NJ = NLBAND
        exit
      ENDIF
      INDTP = INDTP + NI*NJ*NK
    end DO

    !_____ECRIRE LE NOMBRE MOYEN DE STATIONS POUR STATISTIQUES (UU,GZ,TT,ES)
    CALL COMPRS(INDB1,NI,INDB1,NSYMTR,NJ,ITEMS4,LIST,NLEV,ICOVS,1)

    !_____AUTO COVARIANCES
    INDTP = 1
    DO IT=1,ITEMS2    ! LOOP SUR (ZT-TH)
      DATE=ISTMPS
      !        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,
      !     1              CETIKET,-1,-1,IDTYP(1),'N',CZTTH(IT),CGRTYP,
      !     2              IG1,IG2,IG3,IG4)
      !        IF(.NOT.QPRESEN)THEN
      MNS=NLVRSQR*NLBAND*ITEMS2
      !          WRITE(6,*)'DE NXTCOV - NOMBRE DE STATIONS MANQUE-MIS A ZERO'
      !          CALL SENDMSG('OA',MSG2,2)
      DO I=1,MNS
        INDB1(INDTP+I-1)=0.0
      end DO
      NJ = NLBAND
      exit
      !        ENDIF
      !        INDTP = INDTP + NI*NJ*NK
    end DO

    !_____ECRIRE LE NOMBRE MOYEN DE STATIONS POUR STATISTIQUES (ZT,TH)
    CALL COMPRS(INDB1,NI,INDB1,NLVRSQR,NJ,ITEMS2,LIST,NLEV,ICOVS,2)

    !****************************************************************
    !_____LIRE LES COEFFICIENTS HORIZONTAUX
    DATE = ISTMPS
    CALL OAPREN_real(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                     CETIKET,-1,-1,IDTYP(1),'H',CIT4(1),CGRTYP,   &
                     IG1,IG2,IG3,IG4)
    IF(.NOT.QPRESEN) THEN
      ISTAT=0
      WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
      CALL SENDMSG('OA',MSG1,1)
      RETURN
    ENDIF

    CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,LIST,NLEV,ICOVS,0)

    DATE = ISTMPS
    CALL OAPREN_real(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                     CETIKET,-1,-1,IDTYP(1),'H',CIT4(2),CGRTYP,   &
                     IG1,IG2,IG3,IG4)
    IF(.NOT.QPRESEN) THEN
      ISTAT=0
      WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
      CALL SENDMSG('OA',MSG1,1)
      RETURN
    ENDIF

    CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,LIST,NLEV,ICOVS,0)

    DATE = ISTMPS
    CALL OAPREN_real(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                     CETIKET,-1,-1,IDTYP(1),'H',CIT4(3),CGRTYP,   &
                     IG1,IG2,IG3,IG4)
    IF(.NOT.QPRESEN) THEN
      ISTAT=0
      WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
      CALL SENDMSG('OA',MSG1,1)
      RETURN
    ENDIF

    CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,LIST,NLEV,ICOVS,0)
    DATE = ISTMPS
    CALL OAPREN_real(INDB1,ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,         &
                     NPAS,CETIKET,-1,-1,IDTYP(1),'H',CIT4(4),CGRTYP, &
                     IG1,IG2,IG3,IG4)
    IF(.NOT.QPRESEN) THEN
      ISTAT=0
      WRITE(6,*)'DE NXTCOV- COEFF FONCTIONS HORIZONTALES MANQUENT'
      CALL SENDMSG('OA',MSG1,1)
      RETURN
    ENDIF

    CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,NK,LIST,NLEV,ICOVS,0)

    !****************************************************************
    !_____LIRE LES ERREURS DE PREVISION MOYENNES (BIAS)
    INDTP = 1
    MMR=NI*NJ*NK
    DO IT=1,sfcoa_ITEMS   ! LOOP SUR (UU-VV-GZ-TT-ES)
      IF (QBIAS) THEN
        DATE = -1
        CALL OAPREN_real(INDB1(INDTP:INDTP+MMR-1),ICOVM,QPRESEN,NI,NJ,NK, &
                         DATE,DEET,NPAS,CETIKET,-1,-1,IDTYP(1),'M',       &
                         CIT5(IT),CGRTYP,IG1,IG2,IG3,IG4)
        IF (.NOT. QPRESEN) CALL SENDMSG('OA',MSG2,2)
      ELSE
        QPRESEN = .FALSE.
      ENDIF

      IF(.NOT. QPRESEN) THEN
        WRITE(6,*)'AUCUNE CORRECTION DES CHAMPS D ESSAI PAR L ERREUR SYSTEMATIQUE (BIAS)'
        NI=NLEV
        NJ=NLBAND
        NK=1
        DO I=1,MMR
          INDB1(INDTP+I-1)=0.0
        end DO
      ENDIF
      INDTP = INDTP + NI*NJ*NK
    end DO

    CALL COMPRS(INDB1,NI,INDB1,NLEVR,NJ,sfcoa_ITEMS,LIST,NLEV,ICOVS,0)

    !****************************************************************
    !
    !_____LIRE L'AUTOCOV DES ERREURS DE PREVISION
    INDTP = 1
    DO IT=1,ITEMS4   ! LOOP SUR (UU-GZ-TT-ES)
      DATE=ISTMPS
      CALL OAPREN_real(INDB1(INDTP:INDTP+MMR-1),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                       CETIKET,-1,-1,IDTYP(1),'P',CIT4(IT),CGRTYP,                     &
                       IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN) THEN
        WRITE(6,*) 'NXTCOV - ERREUR DE PREVISION MANQUE - AVORTER'
        ISTAT = 0
        CALL SENDMSG('OA',MSG1,1)
        RETURN
      ENDIF
      INDTP = INDTP + NI*NJ*NK
    end DO

    !****************************************************************
    !_____LIRE LES ERREURS DE'OBSERVATIONS DES RADIO-SONDES
    INDTP = 1
    DO IT=1,ITEMS4   ! LOOP SUR (UU-GZ-TT-ES)
      DATE=ISTMPS
      CALL OAPREN_real(INDB2(INDTP:INDTP+MMR-1),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS, &
                       CETIKET,-1,-1,IDTYP(1),'O',CIT4(IT),CGRTYP,IG1,IG2,IG3,IG4)
      IF(.NOT.QPRESEN) THEN
        WRITE(6,*) 'NXTCOV - ERREUR D OBSERVATION MANQUE - AVORTER'
        ISTAT = 0
        CALL SENDMSG('OA',MSG1,1)
        RETURN
      ENDIF
      INDTP = INDTP + NI*NJ*NK
    end DO

    DATE =-1

    CALL COMPRS(INDB1,NI,INDB1,NSYMTR,NJ,ITEMS4,LIST,NLEV,ICOVS,1)

    CALL COMPRS(INDB2,NI,INDB2,NSYMTR,NJ,ITEMS4,LIST,NLEV,ICOVS,1)

    !****************************************************************
    !
    !_____LIRE LES COV-CROISEES DES ERREURS DE PREVISION

    INDTP = 1
    DO IT=1,ITEMS2   ! LOOP SUR (ZT-TH)
      DATE=ISTMPS
      !
      !_______turn off satem temperatures (B. Brasnett July 2000)
      !
      !        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,
      !     1              CETIKET,-1,-1,IDTYP(1),'P',CZTTH(IT),CGRTYP,
      !     2              IG1,IG2,IG3,IG4)
      !        IF(.NOT. QPRESEN) THEN
      !          WRITE(6,*) 'NXTCOV - COVARIANCE CROISEE MANQUE - AVORTER'
      !          ISTAT = 0
      !          CALL SENDMSG('OA',MSG1,1)
      !          RETURN
      !        ENDIF
      DIMEN=NLBAND*NLEVR*NLEVR
      DO LLL=1,DIMEN
        INDB1(INDTP + LLL - 1) = 0.0
      end DO
      INDTP = INDTP + NI*NJ*NK
    end DO

    CALL COMPRS(INDB1,NI,INDB1,NLVRSQR,NJ,ITEMS2,LIST,NLEV,ICOVS,2)

    !****************************************************************
    !
    !_____LIRE LES ERREURS D"OBSERVATION DES SATELLITES
    INDTP = 1
    DO IT=1,ITEMS4   ! LOOP SUR (UU-GZ-TT-ES)
      DATE=-1
      !        CALL OAPREN(INDB1(INDTP),ICOVM,QPRESEN,NI,NJ,NK,DATE,DEET,NPAS,
      !     1              CETIKET,-1,-1,IDTYP(7),'O',CIT4(IT),CGRTYP,
      !     2              IG1,IG2,IG3,IG4)
      !        IF(.NOT.QPRESEN) THEN
      !            ISTAT=0
      !            WRITE(6,*)'DE NXTCOV-OBSERR DE SATELLITE MANQUE'
      !            CALL SENDMSG('OA',MSG1,1)
      !            RETURN
      !        ENDIF
      !
      !________SATEMS NO LONGER TREATED
      !
      DIMEN=NLBAND*NLEVR*(NLEVR+1)/2
      DO LLL=1,DIMEN
        INDB1(INDTP + LLL - 1) = 999.0
      end DO
      INDTP = INDTP + NI*NJ*NK
    end DO
    CALL COMPRS(INDB1,NI,INDB1,NSYMTR,NLBAND,4,LIST,NLEV,ICOVS,1)

    deallocate(INDB1)
    deallocate(INDB2)
!
  600 FORMAT(1X,'*****AVORTEMENT******'/5X,'ERREUR NIVEAUX DE RESIDUS')
  601 FORMAT(1X,'NXTCOV-LES STATISTIQUES SONT VIEILLES DE ',I10,3X,'HEURES')
  610 FORMAT(5X,'RESIDUS',21I5)
  620 FORMAT(5X,'STATS  ',21I5)
  630 FORMAT(1X,'LISTE DES NIVEAUX')
  640 FORMAT(1X,//' ****SOMMAIRE STATISTIQUES********************')
  641 FORMAT(1X,/' LES STATISTIQUES DU MODELE ',2X,A12,2X,'DE LA ',   &
             'PERIODE TERMINANT LE ',2X,I10,2X,'SONT UTILISEES')
  642 FORMAT(1X,' NOMBRE DE NIVEAUX',I10,/1X,' NOMBRE DE BANDES',I10)
  650 FORMAT(//////////' COVARIANCE TABLES FROM DISK FILE, ',I10,     &
             ' RECORDS HAVE BEEN READ')
  660 FORMAT ('0ERROR READING COVARIANCES, EOF ON RECORD ',I10)
  680 FORMAT (/////' WARNING, THE AVERAGE NO. OF STATIONS IN ONE OR', &
              ' MORE LATITUDE BANDS IS LOW',                          &
              /,' STATISTICS MAY BE UNRELIABLE')

  end subroutine nxtcov

  !--------------------------------------------------------------------------
  ! comprs (private)
  !--------------------------------------------------------------------------
  subroutine comprs(A,NA1,B,NB1,N2,N3,LIST,NLEV,ICOVS,MTYPE)
    !
    !:Purpose:  FAIT LA COMPRESSION DES TABLEAUX DE COVARIANCE
    !           SELON LES NIVEAUX CONTENUS DANS LE VECTEUR 'LIST'.
    !           ECRIT LE TABLEAU REDUIT SUR LE FICHIER SEQ 'ICOVS'.
    !
    !AUTEUR   - C CHARETTE  RPN  OCT 1984
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    implicit none

    !Arguments:
    integer, intent(in)  :: NA1 ! PREMIERE DIMENSION DU TABLEAU 'A'
    integer, intent(in)  :: NB1 ! PREMIERE DIMENSION DU TABLEAU 'B'
    integer, intent(in)  :: N2  ! DEUXIEME DIMENSION  DES TABLEAUX 'A' ET 'B'
    integer, intent(in)  :: N3  ! TROISIEME DIMENSION DES TABLEAUX 'A' ET 'B'
    integer, intent(in)  :: NLEV ! NOMBRE DE NIVEAUX ORIGINAUX CONTENUS DANS  'A'
    integer, intent(in)  :: ICOVS ! UNITE DU FICHIER DE SORTIE
    integer, intent(in)  :: MTYPE ! GENRE DE TABLEAUX IMPLIQUES
    integer, intent(in)  :: LIST(:) ! LISTE DES NIVEAUX(-1 INDIQUE NIV A ENLEVER)
    real,    intent(in)  :: A(NA1,N2,N3) ! TABLEAU A COMPRESSER
    real,    intent(out) :: B(NB1,N2,N3) ! TABLEAU REDUIT

    !Locals:
    INTEGER I1, I2, I1J1, I3,  IIJJ, J1
    INTEGER I,J,K

    IF (NA1.EQ.NB1) THEN
      DO I=1,N3
        DO J=1,N2
          DO K=1,NA1
            B(K,J,I)=A(K,J,I)
          end DO
        end DO
      end DO
      WRITE(ICOVS) B
      return
    ENDIF

    DO I3=1,N3
      DO I2=1,N2
        IIJJ=0
        !_________LINEAIRE
        IF(MTYPE.EQ.0)THEN
          DO I1=1,NLEV
            IF(LIST(I1).NE.-1)THEN
              IIJJ=IIJJ+1
              B(IIJJ,I2,I3)=A(I1,I2,I3)
            ENDIF
          end DO
        ENDIF

        !_________TRIANGULAIRE
        IF(MTYPE.EQ.1)THEN
          DO I1=1,NLEV
            IF(LIST(I1).NE.-1)THEN
              DO J1=1,I1
                IF(LIST(J1).NE.-1)THEN
                  IIJJ=IIJJ+1
                  I1J1=J1+I1*(I1-1)/2
                  B(IIJJ,I2,I3)=A(I1J1,I2,I3)
                ENDIF
              end DO
            ENDIF
          end DO
        ENDIF

        !_________CARRE
        IF(MTYPE.EQ.2)THEN
          DO I1=1,NLEV
            IF(LIST(I1).NE.-1)THEN
              DO J1=1,NLEV
                IF(LIST(J1).NE.-1)THEN
                  IIJJ=IIJJ+1
                  I1J1=NLEV*(I1-1)+J1
                  B(IIJJ,I2,I3)=A(I1J1,I2,I3)
                ENDIF
              end DO
            end IF
          end DO
        ENDIF
      end DO
    end DO

    WRITE(ICOVS) B

  end subroutine comprs

  !--------------------------------------------------------------------------
  ! nrdcov (private)
  !--------------------------------------------------------------------------
  subroutine nrdcov(WGTA,WGTC,QNS,CFLVL,QCF,AVG,QMR,ACOV,QAP, &
                    CCOV,QCP,RAOBER,QRE,SATOBER,QSA,LISTNR,   &
                    NLEVR,NLBAND,NCONH,QPRNT,ICOVS,ISTAT)
    !
    !:Purpose: - LIT LES CHAMPS DONT LES CLES SONT .T.
    !          - CORRIGE LES COVARIANCES DES ERREURS DE PREVISION
    !            SELON DES FACTEURS DETERMINES
    !          - IMPRIME LES STATISTIQUES SI QPRNT = .T. ET
    !            TOUTES LES CLES SONT AUSSI EGALES A .T.
    !
    !AUTEUR    - C CHARETTE RPN  DEC 88
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    implicit none

    !Arguments:
    integer, intent(in) :: NLEVR ! NOMBRE DE NIVEAUX DE RESIDUS
    integer, intent(in) :: NLBAND ! NOMBRE DE BANDES
    integer, intent(in) :: NCONH ! NOMBRE DE CONSTANTES POUR LES FONCTIONS HORIZONTALES
    integer, intent(in) :: ICOVS ! UNITE DU FICHIER SEQ A LIRE
    integer, intent(in) :: LISTNR(NLEVR) ! LISTE DES NIVEAUX DE RESIDUS
    integer, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    integer, intent(out) :: WGTA(NLEVR*(NLEVR+1)/2,NLBAND,ITEMS4) ! NOMBRE MOYEN DE RAPPORTS POUR LES STATISTIQUES AUTO-VARIANCES
    integer, intent(out) :: WGTC(NLEVR*NLEVR,NLBAND,ITEMS2) ! NOMBRE MOYEN DE RAPPORTS POUR LES COVARIANCES CROISEES
    real,    intent(out) :: CFLVL(NLEVR,NLBAND,NCONH,sfcoa_ITEMS) ! COEFFICIENTS DES FONCTIONS HORIZ/NIV/ITEM/BANDE
    real,    intent(out) :: AVG(NLEVR,NLBAND,sfcoa_ITEMS) ! MOYENNES ARITHMETIQUES DES ERREURS DE PREVISION /NIVEAU/BANDE/ITEM OU PAIRE D'ITEMS
    real,    intent(out) :: ACOV((NLEVR*(NLEVR+1)/2),NLBAND,ITEMS4) ! TABLEAU DES AUTOCOV DES ERREURS DE PREVISION
    real,    intent(out) :: CCOV(NLEVR*NLEVR,NLBAND,ITEMS2) ! COVARIANCES - CROISEES DES ERREURS DE PREVISION
    real,    intent(out) :: RAOBER((NLEVR*(NLEVR+1)/2),NLBAND,ITEMS4) ! ERREURS D'OBSERVATION DES RADIO - SONDES
    real,    intent(out) :: SATOBER((NLEVR*(NLEVR+1)/2),NLBAND,ITEMS4) ! ERREURS D'OBSERVATION DES SATELLITES
    logical, intent(in) :: QNS ! CLE POUR LECTURE DU CHAMP WEIGHT
    logical, intent(in) :: QCF ! CLE POUR LECTURE DU CHAMP CFLVL
    logical, intent(in) :: QMR ! CLE POUR LECTURE DU CHAMP AVG
    logical, intent(in) :: QAP ! CLE POUR LECTURE DU CHAMP ACOV
    logical, intent(in) :: QCP ! CLE POUR LECTURE DU CHAMP CCOV
    logical, intent(in) :: QRE ! CLE POUR LECTURE DU CHAMP RAOBER
    logical, intent(in) :: QSA ! CLE POUR LECTURE DU CHAMP SATOBER
    logical, intent(in) :: QPRNT ! CLES POUR ECRIRE LES STATS SUR UNITE 66

    !Constants:
    CHARACTER(len=8), parameter :: CNAME(ITEMS6) = (/ '  W-W  ','  Z-Z  ','  T-T  ', '  D-D  ','  Z-T  ','  T-D  ' /)

    !Locals:
    INTEGER IDLAT, I, II, IT, ITT, J, JJ, K, LL
    INTEGER LAT, LAT1, LAT2, LEV, LEV1, N
    REAL    ROBSPR(MAXLEV),SOBSPR(MAXLEV)
    REAL    WK(MAXLEV)
    LOGICAL QPRNTIT

    ISTAT=-1
    REWIND ICOVS

    !_____SAUTER L'ENR NO.1
    READ(ICOVS)

    IF(QNS) THEN
      READ(ICOVS,END=500) WGTA
      READ(ICOVS,END=500) WGTC
    ELSE
      READ(ICOVS)
      READ(ICOVS)
    ENDIF

    !_____CONSTANTES DES FONCTIONS HORIZONTALES POUR UU-GZ-TT-ES
    IF (QCF) THEN
      READ(ICOVS,END=500) (((CFLVL(I,J,K,1),I=1,NLEVR),J=1,NLBAND),K=1,NCONH)

      !_____COPIER LES VALEURS POUR LA COMPOSANTE 'VV'
      DO I=1,NLEVR
        DO J=1,NLBAND
          DO K=1,NCONH
            CFLVL(I,J,K,2) = CFLVL(I,J,K,1)
          end DO
        end DO
      end DO

      READ(ICOVS,END=500) (((CFLVL(I,J,K,3),I=1,NLEVR),J=1,NLBAND),K=1,NCONH)

      READ(ICOVS,END=500) (((CFLVL(I,J,K,4),I=1,NLEVR),J=1,NLBAND),K=1,NCONH)

      READ(ICOVS,END=500) (((CFLVL(I,J,K,5),I=1,NLEVR),J=1,NLBAND),K=1,NCONH)

    ELSE
      READ(ICOVS)
      READ(ICOVS)
      READ(ICOVS)
      READ(ICOVS)
    ENDIF

    IF(QMR) READ(ICOVS,END=500) AVG
    IF(.NOT.QMR) READ(ICOVS)

    IF(QAP) READ(ICOVS,END=500) ACOV
    IF(.NOT.QAP) READ(ICOVS)

    IF(QRE) READ(ICOVS,END=500) RAOBER
    IF(.NOT.QRE) READ(ICOVS)

    IF(QCP) READ(ICOVS,END=500) CCOV
    IF(.NOT.QCP) READ(ICOVS)

    IF(QSA) READ(ICOVS,END=500) SATOBER
    IF(.NOT.QSA) READ(ICOVS)

    QPRNTIT=QPRNT.AND.QNS.AND.QCF.AND.QMR.AND.QAP.AND.QRE.AND.QCP.AND.QSA
    IF (QPRNTIT)  THEN
      IDLAT=180/NLBAND
      DO IT = 1,ITEMS4      ! ITEMS
        WRITE (66,620) CNAME(IT)
        DO LAT=1,NLBAND    ! BANDES
          LAT1=(LAT-1)*IDLAT
          LAT2= LAT*IDLAT
          WRITE (66,600) LAT1,LAT2
          WRITE(66,640)(LISTNR(I),I=1,NLEVR)
          I = 1
          !___________NOMBRE DE STATIONS PAR ITEMS OU PAIRES D'ITEMS
          WRITE(66,*)' NUMBER OF STATIONS '
          DO LEV = 1,NLEVR
            I = I + LEV - 1
            J = I + LEV - 1
            WRITE (66,615) LISTNR(LEV),(WGTA(II,LAT,IT),II=I,J)
          end DO
          I = 1

          !___________AUTOCOV DES ERREURS DE PREVISION
          WRITE(66,*)' FCST ERROR AUTO COVARIANCES '
          DO LEV = 1,NLEVR
            I = I + LEV - 1
            J = I + LEV - 1
            ROBSPR(LEV) = RAOBER(J,LAT,IT)
            SOBSPR(LEV)=SATOBER(J,LAT,IT)
            WRITE (66,610) LISTNR(LEV),(ACOV(II,LAT,IT),II=I,J)
          end DO

          I = 1
          WRITE(66,*) 'RAOB OBS ERROR VARIANCES'
          DO LEV = 1,NLEVR
            I = I + LEV - 1
            J = I + LEV - 1
            WRITE (66,610) LISTNR(LEV),(RAOBER(II,LAT,IT),II=I,J)
          end DO
          !           WRITE (66,630) (ROBSPR(LL),LL=1,NLEVR)
          WRITE (66,631) (SOBSPR(LL),LL=1,NLEVR)
          IF (IT.EQ.1)THEN
            WRITE (66,634) (AVG(LEV,LAT,IT),LEV=1,NLEVR)
            WRITE (66,633) (AVG(LEV,LAT,IT+1),LEV=1,NLEVR)
          ELSE
            WRITE (66,635) (AVG(LEV,LAT,IT+1),LEV=1,NLEVR)
          ENDIF

          IF (IT .EQ. 1) THEN
            ITT = IT         ! UU
          ELSE
            ITT = IT+1       ! GZ-TT-ES
          ENDIF
          DO N=1,NCONH
            DO LL=1,NLEVR
              WK(LL) = CFLVL(LL,LAT,N,ITT) * 100000
            end DO
            WRITE(66,660) (WK(LL),LL=1,NLEVR)
          end DO
        end DO
      end DO

      IT = ITEMS4 + 1
      WRITE (66,620) CNAME(IT)

      DO LAT = 1,NLBAND
        LAT1=(LAT-1)*IDLAT
        LAT2= LAT*IDLAT
        WRITE (66,600) LAT1,LAT2
        WRITE(66,640)(LISTNR(I),I=1,NLEVR)

        !_________COV-CROISEES  Z-T
        WRITE(66,*)' NUMBER OF STATIONS '

        DO LEV1 = 1,NLEVR
          II=(LEV1-1)*NLEVR+1
          JJ=II+NLEVR-1
          WRITE (66,615) LISTNR(LEV1),(WGTC(LEV,LAT,ITEMS2-1),LEV=II,JJ)
        end DO

        WRITE(66,*) ' FCST ERROR CROSS-COVARIANCES '

        DO LEV1 = 1,NLEVR
          II=(LEV1-1)*NLEVR+1
          JJ=II+NLEVR-1
          WRITE (66,610) LISTNR(LEV1),(CCOV(LEV,LAT,ITEMS2-1),LEV=II,JJ)
        end DO
      end DO

      IT = IT + 1
      WRITE (66,620) CNAME(IT)

      DO LAT=1,NLBAND
        LAT1=(LAT-1)*IDLAT
        LAT2= LAT*IDLAT
        WRITE (66,600) LAT1,LAT2
        WRITE(66,640)(LISTNR(I),I=1,NLEVR)
        !_________COV-CROISEES  T-D
        WRITE(66,*) ' NUMBER OF STATIONS '

        DO LEV1 = 1,NLEVR
          II=(LEV1-1)*NLEVR+1
          JJ=II+NLEVR-1
          WRITE (66,615) LISTNR(LEV1),(WGTC(LEV,LAT,ITEMS2),LEV=II,JJ)
        end DO

        WRITE(66,*) ' FCST ERROR CROSS COVARIANCES '

        DO LEV1 = 1,NLEVR
          II=(LEV1-1)*NLEVR+1
          JJ=II+NLEVR-1
          WRITE (66,610) LISTNR(LEV1),(CCOV(LEV,LAT,ITEMS2),LEV=II,JJ)
        end DO
      end DO
    ENDIF

  600 FORMAT('0COLATITUDE BAND',5X,I3,' - ',I3,5X,'DEGREES')
  610 FORMAT(' ',I7, 2X,21F6.1)
  615 FORMAT(' ',I7, 2X,21I6)
  620 FORMAT('1',A8,'STATISTICS AND COEFFICIENTS')
  630 FORMAT(' ','RAOB OBS ERROR VARIANCES'/5X,21F6.1)
  631 FORMAT(' ','SATEL OBS ERROR VARIANCES'/5X,21F6.1)
  634 FORMAT(' ','FORECAST BIAS ERROR'/04X,'U',5X,21F6.1)
  633 FORMAT(' ','FORECAST BIAS ERROR'/04X,'V',5X,21F6.1)
  635 FORMAT(' ','FORECAST BIAS ERROR'/5X,21F6.1)
  640 FORMAT('0  LEVEL',2X,21I6)
  650 FORMAT(//////////' COVARIANCE TABLES FROM DISK FILE',I10,' RECORDS HAVE BEEN READ')
  660 FORMAT(' ','COEFFICIENT FUNCT ATOCOV HORIONTAL * 100000'/5X,21(1X,F5.0))
      RETURN

  500 ISTAT=0

  end subroutine nrdcov

  !--------------------------------------------------------------------------
  ! inthor1 (private)
  !--------------------------------------------------------------------------
  subroutine inthor1(ZI,NI,NJ,IUTRL,IG1,IG2,IG3,IG4,SYM,IKOD,IHMPS,ISTAT, &
                     X,Y,XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)
    !
    !:Purpose: PREPARATION POUR L'INTERPOLATION HORIZONTALE
    !
    !AUTEUR   - C. CHOUINARD  C. THIBEAULT   MARS 88
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    !NOTES    -
    !         - XX      - VECTEUR DES POSITIONS X DE LA GRILLE
    !         - YY      - VECTEUR DES POSITIONS Y DE LA GRILLE
    !         - CGTPTRL - TYPE DE GRILLE
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IG1 ! DESCRIPTEUR DE GRILLE
    integer, intent(in) :: IG2 ! DESCRIPTEUR DE GRILLE
    integer, intent(in) :: IG3 ! DESCRIPTEUR DE GRILLE
    integer, intent(in) :: IG4 ! DESCRIPTEUR DE GRILLE
    integer, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    integer, intent(in) :: IUTRL ! NO. D'UNITE
    integer, intent(in) :: NI ! NOMBRE DE POINTS DANS LA DIRECTION X
    integer, intent(in) :: NJ ! NOMBRE DE POINTS DANS LA DIRECTION Y
    real   , intent(in) :: ZI(NI,NJ) ! CHAMP SOURCE
    logical, intent(in) :: SYM ! INDICATEUR DE SYMETRIE, TRUE  = VARIABLE SYMETRIQUE, FALSE = PAS DE SYMETRIE
    integer, intent(out) :: IKOD !
    integer, intent(out) :: IHMPS !
    ! from 'valxy2.cdk'
    real,    intent(out) :: X(NX)
    real,    intent(out) :: Y(NY)
    integer, intent(out) :: XIG1
    integer, intent(out) :: XIG2
    integer, intent(out) :: XIG3
    integer, intent(out) :: XIG4
    character(len=1), intent(in) :: CGTPTRL
    character(len=1), intent(out) :: CGTYPX
    real,    intent(out) :: XFAC !
    real,    intent(out) :: ROOTS(MAXROOT)

    !Locals:
    INTEGER DATE,GDEET,GNPAS,XNBITS,XDTYP,XIP1,XIP2,XIP3,NIX,NJX,NKX
    INTEGER XSWA,XLNG,XDLTF,XUBC,XEXT1,XEXT2,XEXT3,NUM,IER
    CHARACTER(len=1)  :: CTYPVX
    CHARACTER(len=4)  :: CNOMVX
    CHARACTER(len=12) :: CETIKVX

    !_____EMBRANCHEMENT REGIONAL OU HEMISPHERIQUE

    WRITE(6,600)IUTRL ,CGTPTRL
600 FORMAT(' INTHOR1-IUTRL',I5,', CGTPTRL=',A1)
    IF (CGTPTRL .EQ. 'G') THEN
      WRITE(6,*)' INTHOR1- BRANCHE G '
      CALL SCINT1(ZI,NI,NJ,CGTPTRL,IG1,IG2,IG3,IG4,IKOD,IHMPS,XFAC,ROOTS,SYM)
    ELSEIF (CGTPTRL .EQ. 'B') THEN
      WRITE(6,*)' INTHOR1- BRANCHE B '
      CALL SCINT1(ZI,NI,NJ,CGTPTRL,IG1,IG2,IG3,IG4,IKOD,IHMPS,XFAC,ROOTS,SYM)
    ELSE IF (CGTPTRL.EQ.'N' .OR. CGTPTRL.EQ.'Z') THEN
      NUM = FSTINF(IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','^^')
      IF (NUM .LT. 0) THEN
        WRITE(6,*)' CHAMP ^^ INEXISTANT'
        ISTAT = 0
      ELSE
        IER = FSTPRM(NUM,DATE,GDEET,GNPAS,NIX,NJX,NKX,XNBITS,XDTYP,  &
                     XIP1,XIP2,XIP3,CTYPVX,CNOMVX,CETIKVX,CGTYPX,    &
                     XIG1,XIG2,XIG3,XIG4,XSWA,XLNG,XDLTF,XUBC,XEXT1, &
                     XEXT2,XEXT3)

        NUM = FSTLIR(Y,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','^^')

        NUM = FSTLIR(X,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ','>>')
        !          CALL RGOPTC('INTERP','LINEAIR',.TRUE.)
        IF (NUM .LT. 0) THEN
          WRITE(6,*)' CHAMP >> INEXISTANT'
          ISTAT = 0
        ENDIF
      ENDIF
      !        WRITE(6,*)' INTHOR1- BRANCHE N '
      !        CALL SCINT1Z(X,Y,NI,NJ,IUTRL,ISTAT)
    ELSE
      WRITE(6,*)' INTHOR1-TYPE DE GRILLE INCONNU'
      ISTAT = 0
    ENDIF

  end subroutine inthor1

  !--------------------------------------------------------------------------
  ! scint1 (private)
  !--------------------------------------------------------------------------
  subroutine scint1(ZI,NI,NJ,CGTYP,IG1,IG2,IG3,IG4,IKOD,IHMPS,XFAC,ROOTS,SYM)
    !
    !:Purpose: INTERPOLATION D'UNE GRILLE A UNE AUTRE HORIZONTALEMENT
    !          VERIFIER LA SORTE DE GRILLE, RENVERSER LE CHAMP AU BESOIN.
    !
    !
    !AUTEUR   - M. VALIN  -  AOU 84
    !
    !
    !NOTES    - LE CHAMP D'ENTREE ZI PEUT ETRE DETRUIT AU COURS
    !           DE L'INTERPOLATION
    implicit none

    !Arguments:

    !Locals:
    integer, intent(in) :: NI ! NOMBRE DE POINTS DANS DIRECTION EST - OUEST
    integer, intent(in) :: NJ ! NOMBRE DE POINTS DANS DIRECTION NORD - SUD
    REAL,    intent(in) :: ZI(NI,NJ) ! CHAMP D'ENTREE (NI,NJ)
    CHARACTER(len=1), intent(in) :: CGTYP ! TYPE DE GRILLE(ZI)
    integer, intent(in) :: IG1 ! VOIR OUVRIR DESCRIPTEUR DE GRILLE (GRILLE D'ENTREE)
    integer, intent(in) :: IG2 ! VOIR OUVRIR DESCRIPTEUR DE GRILLE (GRILLE D'ENTREE)
    integer, intent(in) :: IG3 ! VOIR OUVRIR DESCRIPTEUR DE GRILLE (GRILLE D'ENTREE)
    integer, intent(in) :: IG4 ! VOIR OUVRIR DESCRIPTEUR DE GRILLE (GRILLE D'ENTREE)
    LOGICAL, intent(in) :: SYM ! INDICATEUR DE SYMETRIE (VRAI SI VARIABLE EST SYMETRIE)
    integer, intent(out) :: IKOD !
    integer, intent(out) :: IHMPS !
    real,    intent(out) :: XFAC
    real,    intent(out) :: ROOTS(MAXROOT)

    !Externals:
    logical, external :: valide

    !Constants:
    !COMMON /XYZROOT/ ROOTS(MAXROOT)

    !COMMON /SCT12/  IKOD,IHMPS,DGRW,DLAT,DLON,D60,PI,PJ,XFAC,XLA0,LO0
    !EQUIVALENCE (PHI1,XLA0),(PHI2,XLO0),(DS,D60),(DGRW,LAMDA0)

    !Locals:
    logical :: OK
    real :: DLAT,DLON,XLA0,XLO0,DGRW

    OK = .TRUE.
    XFAC = -1.0
    IF(CGTYP.EQ.'N'.OR.CGTYP.EQ.'S'.OR.CGTYP.EQ.'F')THEN
      IKOD = 7
      CALL CIGAXG(CGTYP,PI,PJ,D60,DGRW,IG1,IG2,IG3,IG4)
      IF(CGTYP.NE.'S')THEN
        IHMPS=1
      ELSE
        IHMPS=2
      ENDIF
    ELSE
      IF(CGTYP.EQ.'A')THEN
        OK = OK .AND. VALIDE('IG1',IG1,0,2)
        OK = OK .AND. VALIDE('IG2',IG2,0,1)
        IF((IG1.EQ.SOUTH))THEN
          XFAC=1.0
          IF((IG2.EQ.1))THEN
            CALL PERMUT(ZI,NI,NJ)
          ENDIF
        ELSE
          IF((IG2.EQ.0))THEN
            CALL PERMUT(ZI,NI,NJ)
          ENDIF
        ENDIF
        IF((IG1.EQ.GLOBAL))THEN
          IKOD=1
        ELSE
          IF((SYM))THEN
            IKOD=2
          ELSE
            IKOD=3
          ENDIF
        ENDIF
      ELSE
        IF(CGTYP.EQ.'H')THEN
          !IKOD = 10
          !CALL CIGAXG(CGTYP,XG1,PHI0,DS,LAMDA0,IG1,IG2,IG3,IG4)
          !PHI2= .5*MOD(IG3,200)
          !PHI1 = .5*(IG3/200)
          !CALL XYFLCC(PI,PJ,PHI0,LAMDA0,PHI2,PHI2,LAMDA0,DS,1)
          !PI = .5*(NI+1) - PI
          !PJ = .5*(NJ+1) - PJ
          call rti_abort('scint1 - CGTYP = ''H'' is no longer supported')
        ELSE
          IF(CGTYP.EQ.'G')THEN
            OK=OK.AND.VALIDE('IG1',IG1,0,2)
            OK=OK.AND.VALIDE('IG2',IG2,0,1)
            IF((IG1.EQ.SOUTH))THEN
              XFAC=1.0
              IF((IG2.EQ.1))THEN
                CALL PERMUT(ZI,NI,NJ)
              ENDIF
            ELSE
              IF((IG2.EQ.0))THEN
                CALL PERMUT(ZI,NI,NJ)
              ENDIF
            ENDIF
            IF((IG1.EQ.GLOBAL))THEN
              IKOD=4
            ELSE
              IF((SYM))THEN
                IKOD=5
              ELSE
                IKOD=6
              ENDIF
            ENDIF
          ELSE
            IF(CGTYP.EQ.'L'.OR.CGTYP.EQ.'C') THEN
              IKOD = 9
              CALL CIGAXG(CGTYP,XLA0,XLO0,DLAT,DLON,IG1,IG2,IG3,IG4)
            ELSE
              IF(CGTYP.EQ.'B')THEN
                IKOD = 9
                DLON = 360./real(NI-1)
                XLO0 = 0.0
                IF( (IG1.EQ.GLOBAL))THEN
                  DLAT = 180./REAL(NJ-1)
                  XLA0 = -90.
                ELSE
                  IF( (IG1.EQ.NORD))THEN
                    DLAT = 90.0/REAL(NJ-1)
                    XLA0 = 0.0
                  ELSE
                    IF( (IG1.EQ.SUD))THEN
                      DLAT = 90.0/REAL(NJ-1)
                      XLA0 = -90.0
                    ENDIF
                  ENDIF
                ENDIF
                IF( (IG2.EQ.1))THEN
                  CALL PERMUT(ZI,NI,NJ)
                ENDIF
                WRITE(6,605)CGTYP
605             FORMAT(' INTERPOLATING FROM CGTYP=',A1)
              ELSE
                WRITE(6,600)
600             FORMAT(' LA GRILLE SOURCE N EST PAS POLAIRE STEREOGRAPHIQUE,')
                WRITE(6,601)
601             FORMAT(' GAUSSIENNE OU LATLON STANDARD (SCINT)')
                IKOD=8
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDIF

    IF((.NOT.OK))THEN
      IKOD=8
    ENDIF

    ROOTS(1) = 100.0
    IF(CGTYP.EQ.'G'.AND. NJ.GT.MAXROOT)THEN
      IKOD=8
      WRITE(6,602)
602   FORMAT(' TROP DE LATITUDES DANS LA GRILLE GAUSSIENNE')
      WRITE(6,603) NJ
603   FORMAT(' SOURCE  NLATS=',I10,' (SCINT)')
    ENDIF

  end subroutine scint1

  !--------------------------------------------------------------------------
  ! idextrap (private)
  !--------------------------------------------------------------------------
  subroutine idextrap(IUIN,TTRL,NIX,NJX,IDA,LNMX,LAT,LON,EXTFLG, &
                      NUMREP,NSTNS,IUTRL,CGRTYP,IG1,IG2,IG3,IG4)
    !
    !:Purpose: TO READ ALL OBSERVATIONS ON IUIN AND INTERPOLATE THE
    !          TRIAL FIELD TO THE OBSERVATION LOCATIONS, SPECIFYING -99999
    !          AS THE INTERPOLATED VALUE IF THE OBSERVATION LIES OUTSIDE
    !          THE DOMAIN
    !
    !AUTHOR:  B. BRASNETT  NOVEMBER 2005
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IUIN ! UNIT NUMBER FOR INPUT FILE
    integer, intent(in) :: NUMREP ! LENGTH OF ARRAYS LAT AND LON IN THEIR ORIGINAL DEFINITIONS
    integer, intent(out) :: NSTNS !
    integer, intent(in) :: LNMX ! LENGTH OF IDA
    integer, intent(in) :: NIX !
    integer, intent(in) :: NJX !
    integer, intent(in) :: IUTRL ! LOGICAL UNIT NUMBER OF TRIAL FIELD
    integer, intent(in) :: IG1 !
    integer, intent(in) :: IG2 !
    integer, intent(in) :: IG3 !
    integer, intent(in) :: IG4
    real,    intent(in) :: TTRL(NIX,NJX)
    real,    intent(in) :: EXTFLG(NUMREP) ! BACKGROUND INTERPOLATED (EXTRAPOLATED) TO OBSERVATION LOCATIONS
    real,    intent(out) :: LAT(NUMREP) ! SPACE TO SAVE A LIST OF REPORT LONGITUDES
    real,    intent(out) :: LON(NUMREP) ! SPACE TO SAVE A LIST OF REPORT LONGITUDES
    integer, intent(in) :: IDA(LNMX) ! WORK ARRAY TO HOLD BURP RECORDS
    character(len=1), intent(in) :: CGRTYP

    !Externals:
    integer, external :: MRFOPC, MRFLOC, MRFGET, MRBHDR
    integer, external :: EZQKDEF, EZSETOPT, EZSETVAL
    integer, external :: EZGDEF, EZDEFSET, EZSINT

    !Constants:
    INTEGER, PARAMETER :: MXELM=32
    INTEGER, PARAMETER :: MXVAL=43
    INTEGER, PARAMETER :: MXBLKS=8

    !Locals:
    CHARACTER(len=9) :: STNID
    INTEGER IER,TEMPS,ELEV,DRCV,OARS,RUNN,NBLK
    INTEGER SUP,NSUP,XAUX,NXAUX,HANDLE,GFLGS,IDTYP,LATI,LONG,DX,DY
    INTEGER YMD,GDGEM
    INTEGER IG1LA,IG2LA,IG3LA,IG4LA,GDOUT

    !_____NORMAL OPTION FOR BURP DIAGNOSTIC MESSAGES
    IER = MRFOPC('MSGLVL','WARNING')
    SUP  = 0
    XAUX = 0
    NSUP   = 0
    NXAUX  = 0
    NSTNS  = 0
    HANDLE = 0
5   HANDLE = MRFLOC(IUIN,HANDLE,'*********',-1,-1,-1,-1,-1,-1,NSUP)
    IF (HANDLE .GE. 0) THEN
      IER = MRFGET(HANDLE,IDA)
      IER = MRBHDR(IDA,TEMPS,GFLGS,STNID,IDTYP,LATI,LONG,            &
                   DX,DY,ELEV,DRCV,YMD,OARS,RUNN,NBLK,SUP,NSUP,XAUX, &
                   NXAUX)
      IF (STNID(1:2) .NE. '>>') THEN
        NSTNS = NSTNS + 1
        LAT(NSTNS) = 0.01*REAL(LATI - 9000)
        LON(NSTNS) = 0.01*REAL(LONG)
      ENDIF
      GO TO 5
    ENDIF
    WRITE(6,600) NSTNS,NUMREP

600 FORMAT(/'NSTNS=',I9,', NUMREP (SPECIFIED ON EXECUTION LINE)=',I9/)

    !_________DEFINE INPUT GRID
    GDGEM = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUTRL)
    IER = EZSETOPT('INTERP_DEGREE','LINEAR')
    IER = EZSETVAL('EXTRAP_VALUE',-99999.)
    IER = EZSETOPT ('EXTRAP_DEGREE','VALUE')
    IF (NSTNS .GT. 0) THEN
      CALL CXGAIG('L',IG1LA,IG2LA,IG3LA,IG4LA,0.,0.,1.0,1.0)
      GDOUT = EZGDEF(NSTNS,1,'Y','L',IG1LA,IG2LA,IG3LA,IG4LA,LON,LAT)
      IER = EZDEFSET(GDOUT, GDGEM)
      IER = EZSINT(EXTFLG,TTRL)
    ENDIF

    IER = FSTOPI('MSGLVL',6,0)

  end subroutine idextrap

  !--------------------------------------------------------------------------
  ! sfcext (private)
  !--------------------------------------------------------------------------
  subroutine sfcext(BOBS,BCOORD,MOT15,CMOT3,DGRW,LSTTYP,LSTREP, &
                    BUFIN,BUFOUT,LNMX,IPOSIT,INDERV,IOUTDER,    &
                    NREPTOT,NUMREP,MAXPLAC,NLRES,LVRES,         &
                    NITRL,NJTRL,CITRES,IG1TRL,IG2TRL,IG3TRL,    &
                    IG4TRL,CGTPMIN,IG1MIN,IDLTLO,XLIM,          &
                    CPOISFC,EXTFLG,ISTAT,ADATA,OBSERR,BFLAGS,   &
                    X,Y,CGTPTRL,CGTYPX)
    !
    !:Purpose: DECODE LES RAPPORTS DU FICHIER DES DONNEES DERIVATE
    !          EN SURFACE. DETERMINE LES RAPPORTS ACCEPTABLES SELON
    !          LE TYPE DE L ANALYSE. PREPARE LE FICHIER DE POINTAGE.
    !          COMPACTE LES DONNEES DECODEES POUR LE FICHIER PIVOT.
    !          IMPRIME DIVERS TABLEAUX D INFORMATION SUR LES
    !          RAPPORTS ET LES DONNEES ACCEPTEES.
    !
    !AUTHOR   - B. BRASNETT AND C. CHARETTE  JAN. 92
    !
    !REVISION 001 - ADD DECODING OF DEWPOINT TEMPERATURE AND ENCODING
    !               OF DEWPOINT DEPRESSION ON OUTPUT DERIVATE
    !
    use bitFlags_mod
    use burpElements_mod

    implicit none

    !Arguments:
    real,    intent(in)  :: DGRW ! ORIENTATION DE LA GRILLE MAJEURE
    integer, intent(out) :: IPOSIT ! POINTEUR D UN RAPPORT DANS LA LISTE DES DONNEES COMPACTEES(VOIR DOC DANS OAFYL ET PACDATA)
    integer, intent(in)  :: INDERV ! NUMERO D UNITE FICHIER DERIVATE ENTREE
    integer, intent(in)  :: IOUTDER ! NUMERO D UNITE FICHIER DERIVATE SORTIE
    integer, intent(out) :: NREPTOT ! NOMBRE DE RAPPORTS ACCEPTES
    integer, intent(in)  :: NUMREP ! NOMBRE MAXIMUM DE RAPPORTS A ACCEPTER
    integer, intent(in)  :: MAXPLAC ! ESPACE MAXIMALE MEMOIRE (NUMREP*NOMBRE DE NIVEAUX)
    integer, intent(in)  :: NLRES ! NOMBRE DE NIVEAUX DE RESIDUS A CONSIDERER
    integer, intent(in)  :: IG1MIN ! DESCRIPTEUR DE LA GRILLE DE TRAVAIL
    integer, intent(in)  :: IG1TRL ! DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
    integer, intent(in)  :: IG2TRL ! DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
    integer, intent(in)  :: IG3TRL ! DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
    integer, intent(in)  :: IG4TRL ! DESCRIPTEUR DE LA GRILLE DU CHAMP D ESSAI
    integer, intent(in)  :: LNMX ! LONGUEUR MAXIMALE D UN ENREGISTREMENT DE DERIVATE
    integer, intent(out) :: ISTAT ! INDICATEUR D ERREUR D EXECUTION
    integer, intent(in)  :: NITRL ! DIMENSION-X DU CHAMP D ESSAI
    integer, intent(in)  :: NJTRL ! DIMENSION-Y DU CHAMP D ESSAI
    integer, intent(out) :: BOBS(12,NUMREP) ! DONNEES COMPACTEES (VOIR PACDATA POUR DESCRIPTION)
    integer, intent(out) :: BCOORD(3,5,NUMREP) ! COORDONNEES SUR CHAQUE STATION
    integer, intent(out) :: IDLTLO(4,NUMREP) !
    integer, intent(out) :: MOT15(NUMREP) ! INFO POUR SUPEROBBING DES RAPPORTS (=0 POUR RAPPORT A NE PAS CONSIDERER POUR SUPOBS)
    integer, intent(out) :: LSTTYP(MAXIDTP) ! TABLEAU DES DONNEES ACCEPTEES PAR ITEM, PAR NIVEAU
    integer, intent(out) :: LSTREP(MAXIDTP,sfcoa_ITEMS,MAXLEV) ! TABLEAU DES DONNEES ACCEPTEES PAR ITEM, PAR NIVEAU
    integer, intent(in)  :: BUFIN(LNMX) ! TABLEAU POUR STORER UN ENREGISTREMENT LU DE DERIVATE ENTREE
    integer, intent(in)  :: BUFOUT(LNMX) ! TABLEAU POUR STORE UN ENREGISTREMENT A ECRIRE SUR DERIVATE SORTIE
    real,    intent(out) :: ADATA(MAXLEV,sfcoa_ITEMS)
    real,    intent(out) :: OBSERR(MAXLEV,sfcoa_ITEMS)
    integer, intent(out) :: BFLAGS(2,MAXLEV)
    integer, intent(in)  :: LVRES(NLRES) ! LISTE DES NIVEAUX DE RESIDUS EN MB
    real,    intent(in)  :: XLIM(:) ! QUATRE PARAMETRES DEFINISSANT DES LARGEURS DE BANDES OU  AUCUNE EXTRACTION DE DONNEES NE SERA FAITE (ANALYSE REGIONALE)
    real,    intent(in)  :: EXTFLG(NUMREP)
    character(len=1), intent(in)  :: CGTPMIN ! TYPE DE LA GRILLE DE TRAVAIL (GRILLE MINEURE)
    character(len=9), intent(in)  :: CPOISFC ! ETIQUETTE DU FICHIER DERIVATE SORTIE
    character(len=4), intent(in)  :: CITRES(sfcoa_ITEMS) ! NOM DES ITEMS A CONSIDER (CAR *2)
    character(len=9), intent(out) :: CMOT3(NUMREP) ! STNID DE CHAQUE STATION SELECTIONNEE
    ! from 'valxy2.cdk'
    real,    intent(in) :: X(NX)
    real,    intent(in) :: Y(NY)
    character(len=1), intent(in) :: CGTPTRL
    character(len=1), intent(in) :: CGTYPX

    !Externals:
    integer, external :: MRBPRM, MRBINI, MRBCOL, MRBADD, MRBXTR, MRBDCL
    integer, external :: MRBCVT, MRBUPD, MRBLOC, MRBTYP, MRBHDR
    integer, external :: MRFPUT, MRFOPC, MRFGOR, MRFLOC, MRFGET, MRFPRM

    !***********************************************************************
    !
    ! DESCRIPTION OF INTERNAL O.A. FLAG SYSTEM
    !
    !***********************************************************************
    !
    ! INTEGER VARIABLE   -    IDTYP
    !
    ! VALUE         MEANING
    !
    ! 0             NOTHING
    ! 1             LAND RAWINSONDE
    ! 2             SHIP RAWINSONDE
    ! 3             LAND PIBAL
    ! 4             SHIP PIBAL
    ! 5             LAND SURFACE
    ! 6             SHIP SURFACE
    ! 7             SATELLITE VTPR
    ! 8             SATELLITE WIND
    ! 9             AIREP
    ! 10            ANALYSIS BOGUS
    ! 11            REPAIR BOGUS
    ! 12            BUOY
    ! 13            DRIFTING BUOY
    ! 14            DROP SONDE
    ! 15            SUPER AIREPS
    ! 16            SUPER LAND SURFACE
    ! 17            AMSR-E SST
    ! 18            BATHY
    ! 19            AMDARS/ACARS
    ! 20            CONSTANT LEVEL BALLOONS
    ! 21            ATSR - DAY
    ! 22            ATSR - NIGHT
    ! 23            MCSST - DAY
    ! 24            MCSST - NIGHT
    ! 25            TESAC
    ! 26-63         FOR FUTURE USE
    ! 63            BAD FLAG
    !
    !***********************************************************************

    !Constants:
    integer, parameter :: LATTROP = 20
    integer, parameter :: MINONE = -1
    integer, parameter :: INDIDT = -1
    integer, parameter :: INDLAT = -1
    integer, parameter :: INDLON = -1
    integer, parameter :: NATDATA = 0
    integer, parameter :: NATMARK = 3
    integer, parameter :: TYPGLOB = 4
    integer, parameter :: TYPRGNL = 5
    integer, parameter :: NATMDAT = 4
    integer, parameter :: NATMMAR = 7
    integer, parameter :: TYPSATG = 68
    integer, parameter :: TYPSATR = 69
    integer, parameter :: NATDA3D = 6
    integer, parameter :: BITEXT = 5
    integer, parameter :: BITEVA = 8
    integer, parameter :: BITVUOA = 12
    integer, parameter :: BITLAND = 0

    ! include "brpparm.cdk90"
    integer, parameter :: MXELM=64
    integer, parameter :: MXVAL=43
    integer, parameter :: LNATD=00
    integer, parameter :: LNATM=03
    integer, parameter :: LTYPDER=08
    integer, parameter :: LTYPOA=09
    integer, parameter :: LSTYPS=00
    integer, parameter :: LSTYPA=01

    ! INTEGER, PARAMETER :: MXQLIM = MAX(MAXREP,MXNT)
    !
    ! TEMPORAIRE POUR CONTOURNER LE PROBLEME
    INTEGER, PARAMETER :: MXQLIM = MXNT

    !Locals:
    INTEGER LSELM(MXELM),ELDOUT(MXELM),ELMOUT(MXELM)
    INTEGER MARKER(MXELM*MXVAL*MXNT)
    INTEGER ELDALT(MXELM),ELMALT(MXELM),DATAELM(MXELM),ELMARK(MXELM)
    INTEGER HRSTN,LATSTN,LONSTN,NSCAN,HOLDCLN
    INTEGER MARIALT(MXELM*MXVAL*MXNT),TBVALD(MXELM*MXVAL*MXNT)
    INTEGER I,IDTYP,IER,IT,HR,LEV,L,YEAR,MONTH,DAY,JULI,JUL50
    INTEGER NP,NPOP,NRJLALO,ICLGRP,ICLNO,NR,NRAPP,NTOT,ICOUNT
    INTEGER HANDCL,LATCL(MAXREP),LONCL(MAXREP)
    INTEGER DATE,DX,DY,HANDLE,IDBURP,LATI,LONG,LNGR,NSUP,SUP
    INTEGER DRCV,ELEV,GFLGS,GFLENR,NBLK,NXAUX,OARS,RUNN,TEMPS,XAUX
    INTEGER BDESC,BFAM,BIT0,BKNO,BKNOUT,BLK0,BTYP,BTYPDS,DATYP
    INTEGER BTYPMS,NBITD,NBITM,BTYPD,BTYPM
    INTEGER DATYPD,CSTAT,NELDA,NELDS,NELMA,NTDA,NTDS,NVALDS
    INTEGER LNAT,LSTYP,LTYP,NELMX,NTX,NVALX
    INTEGER DATEX,DXX,DYX,TEMPSX,GFLGSX,NELDO,NVALDO
    INTEGER DBLKNO,MBLKNO,TYPVUOA
    REAL    DONIALT(MXELM*MXVAL*MXNT)
    REAL    BDATA(MXELM),DUMMY(1,1,1)
    REAL    DLO,DLT,DGRWTRL,D60TRL,XMSDATA,PITRL,PJTRL
    REAL    XLIM1,XLIM2,YLIM1,YLIM2
    LOGICAL QCLUST,QDCLUS,QGROUP,QLIM(MXQLIM)
    LOGICAL QRJENR,QPROB,QPROFIL,QDATA,QDELETE,QGLOBAL,QLAND
    LOGICAL BTEST,QSUDONE,QSET
    CHARACTER(len=9) :: CIDENT,STNID

    !----------------------------------------------------------------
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

    DO L=1,MAXLEV
      DO I=1, MAXIDTP
        DO IT =1,sfcoa_ITEMS
          LSTREP(I,IT,L) = 0
        end DO
      end DO
    end DO

    !_____LEV IS THE LEVEL INDEX.  FOR THIS APPLICATION (SURFACE
    !     ANALYSIS) ALL DATA IS SINGLE LEVEL, AND THE ANALYSIS TREATS
    !     THE DATA LIKE 1000MB DATA
    LEV = 0
    DO L=1,NLRES
      IF (LVRES(L) .EQ. 1000) LEV = L
    end DO
    IF (LEV .NE. 1) THEN
      CALL SENDMSG('OA','SFCEXT - LVRES MUST BE 1000 FOR SFC OA',1)
      ISTAT = 0
      RETURN
    ENDIF

    IPOSIT = 1
    NTOT = 0
    NREPTOT = 0
    QGLOBAL = .FALSE.
    IF (CGTPMIN .EQ. 'G' .OR. CGTPMIN .EQ. 'B') QGLOBAL = .TRUE.
    !_____GRILLE IMPOSSIBLE
    IF ( CGTPTRL.NE.'G' .AND. CGTPTRL.NE.'N' .AND.                 &
         CGTPTRL.NE.'Z' .AND. CGTPTRL.NE.'B' .AND. CGTPTRL .NE. 'U') THEN
      CALL SENDMSG('OA','SFCEXT-TYPE DE GRILLE TRIAL IMPOSSIBLE',1)
      ISTAT = 0
      RETURN
    ENDIF

    !_____GRILLE TRIAL GLOBALE
    IF (CGTPTRL .EQ. 'G' .OR. CGTPTRL .EQ. 'B') THEN
      XLIM1 = 0.
      XLIM2 = 360.
      IF ((CGTPMIN.EQ.'G' .OR. CGTPMIN .EQ. 'B') .AND. IG1MIN.EQ.0) THEN
        YLIM1 = -90.
        YLIM2 =  90.
      ELSE IF((CGTPMIN.EQ.'G' .OR. CGTPMIN .EQ. 'B') .AND. IG1MIN.EQ.1) THEN
        YLIM1 = -REAL(LATTROP)
        YLIM2 =  90.
      ELSE IF((CGTPMIN.EQ.'G' .OR. CGTPMIN .EQ. 'B') .AND. IG1MIN.EQ.2) THEN
        YLIM1 = -90.
        YLIM2 =  REAL(LATTROP)
      ELSE IF(CGTPMIN.EQ.'N' .OR. CGTPMIN.EQ.'Z' .OR. CGTPMIN.EQ.'Y')    THEN
        YLIM1 = -REAL(LATTROP)
        YLIM2 = 90.
      ELSE
        CALL SENDMSG('OA','SFCEXT-TYPE DE GRILLE TRAVAIL IMPOSSIBLE',1)
        ISTAT = 0
        RETURN
      ENDIF
    ENDIF

    !_____GRILLE TRIAL HEMISPHERIQUE NORD
    IF (CGTPTRL .EQ. 'N') THEN
      XLIM1 = 1.0
      XLIM2 = NITRL
      YLIM1 = 1.0
      YLIM2 = NJTRL

      PJTRL   = IG1TRL/10.
      PITRL   = IG2TRL/10.
      D60TRL  = IG4TRL*100.
      DGRWTRL = IG3TRL/100.
    ELSE IF(CGTPTRL .EQ. 'Z' .OR. CGTPTRL .EQ. 'U') THEN
      !_______CGTYPX IS A DESCRIPTOR OF THE REFERENCE GRID FOR THE TRIAL
      !       GRID (E.G. EFR GRID USES A REFERENCE GRID WHICH IS POLAR
      !       STEREOGRAPHIC)
      IF (CGTYPX .EQ. 'E' .OR. CGTYPX .EQ. 'F') THEN
        XLIM1 = 0.
        XLIM2 = 360.
        YLIM1 = -90.
        YLIM2 =  90.
      ELSEIF (CGTYPX .EQ. 'N') THEN
        !_______ON AJUSTE LA REGION D'EXTRACTION PAR RAPPORT AU CADRE
        !       DE LA GRILLE 'Z' AVEC QUATRE LARGEURS DE BANDE PASSER PAR
        !       LE PROGRAMME OAFYL XLIM(1)..(4) SONT RESPECTIVEMENT
        !       LES LARGEURS DES COTES OUEST, EST, SUD, NORD.
        XLIM1 = X(1) + XLIM(1)
        XLIM2 = X(NITRL) - XLIM(2)
        YLIM1 = Y(1) + XLIM(3)
        YLIM2 = Y(NJTRL) - XLIM(4)
        DGRWTRL = DGRW
        WRITE(6,*)'DGRWTRL,XLIM1,XLIM2,YLIM1,YLIM2',DGRWTRL,XLIM1,XLIM2,YLIM1,YLIM2
      ELSE
        WRITE(6,605)CGTPTRL,CGTYPX
      ENDIF
    ENDIF

    !_____LOOP OVER INPUT DATA FILE
    !     TOP OF LOOP
    NRJLALO = 0
    HANDLE  = 0
    ICOUNT  = 0
    XMSDATA = 0.
    IER     = MRFGOR('MISSING',XMSDATA)
20  HANDLE = MRFLOC(INDERV,HANDLE,'*********',-1,-1,-1,-1,-1,SUP,NSUP)
    IF(HANDLE .LT. 0 ) GO TO 400
    QCLUST  = .FALSE.
    QDCLUS  = .FALSE.
    QGROUP = .FALSE.

    IER = MRFGET(HANDLE,BUFIN)
    IER = MRBHDR(BUFIN,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,    &
                 ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
    IF (STNID(1:2) .NE. '>>') ICOUNT = ICOUNT + 1

    !_____SUMMARY RECORD
    IF(STNID(1:2) .EQ. '>>') THEN
      WRITE(6,665) DATE,TEMPS,STNID
      IER = MRBUPD(IOUTDER,BUFIN,-1,-1,CPOISFC,-1,-1,-1,-1,-1,-1,   &
                   -1,-1,-1,-1,SUP,NSUP,XAUX,NXAUX)
      IF (.NOT. QSUDONE) THEN
        IER = MRFPUT(IOUTDER,0,BUFIN)
        QSUDONE = .TRUE.
        WRITE(6,670) DATE,TEMPS,CPOISFC
      ENDIF
      GO TO 20
    ENDIF

    NRAPP     = 1
    LATCL(1) = LATI
    LONCL(1) = LONG

    !_____VERIFIER SI ON A UN ENR. DE RAPPORTS GROUPES
    IF(STNID(1:1) .EQ. '^') QGROUP = .TRUE.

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
      !_______EXTRAIRE LAT, LON DES MEMBRES DU 'CLUSTER'
      !       ASSUME QUE LES RAPPORTS SE SUIVENT SUR LE FICHIER
      HANDCL   = HANDLE
      DO NR = 2,NRAPP
        HANDCL = MRFLOC(INDERV,HANDCL,'*********',-1,-1,-1,-1,-1,SUP,NSUP)
        IF(HANDCL .LT. 0 ) GO TO 400
        IER  = MRFPRM(HANDCL,STNID,IDBURP,LATCL(NR),LONCL(NR), &
                      DXX,DYX,DATEX,TEMPSX,GFLGSX,SUP,NSUP,LNGR)
      end DO
    ENDIF

    !_____VERIFIER SI LE RAPPORT SIMPLE EST A L INTERIEUR DU DOMAINE.
    !     VERIFIER SI LES MEMBRES DU 'CLUSTER' SONT A L INTERIEUR DU
    !     DOMAINE.
    IF(.NOT.QGROUP) THEN
      IF (EXTFLG(ICOUNT) .LT. -99998.) THEN
        NRJLALO = NRJLALO + 1
        QLIM(1) = .TRUE.
      ELSE
        CALL LIMITE(DUMMY,1,1,1,0,NRAPP,NRJLALO,INDLAT,INDLON,LATCL, &
                    LONCL,QLIM,QGROUP,QCLUST,QDCLUS,LATTROP,CGTPTRL, &
                    CGTYPX,D60TRL,DGRWTRL,PITRL,PJTRL,XLIM1,XLIM2,   &
                    YLIM1,YLIM2)
      ENDIF
    ENDIF

    NR_LOOP: DO NR = 1,NRAPP
      IF(NR.GT.1) THEN
        HANDLE = MRFLOC(INDERV,HANDLE,'*********',-1,-1,-1,-1,-1,SUP,NSUP)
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

      DO I = 1,MXELM
        ELDALT(I) = -1
        ELMALT(I) = -1
        ELDOUT(I) = -1
        ELMOUT(I) = -1
        DATAELM(I) = -1
        ELMARK(I) = -1
        BDATA(I) = XMSDATA
        MARKER (I) = 0
      end DO

      IER  = MRFPRM(HANDLE,STNID,IDBURP,LATI,LONG,DX,DY,DATE,TEMPS,GFLGS,SUP,NSUP,LNGR)

      GFLENR = GFLGS

      !_______DECODER L'IDTYP ET VERIFIER S'IL EST VALIDE
      IDTYP = IDTYPOA(IDBURP)
      IF(IDTYP .EQ. 63 ) THEN
        WRITE(6,*)' SFCEXT-**ATTN**-INVALID BURP IDTYP-STN-ID-LAT-LON ', STNID,IDBURP,LATI,LONG
        IER  = MRFPUT(IOUTDER,0,BUFIN)
        cycle NR_LOOP
      ENDIF

      IF(BTEST(GFLGS,BITEVA)) THEN ! STATION A EVALUER
        WRITE(6,*)' SFCEXT-**ATTN**-STATION A EVALUER-STN-ID-LAT-LON ', STNID,IDBURP,LATI,LONG
        IER    = MRFPUT(IOUTDER,0,BUFIN)
        cycle NR_LOOP
      ENDIF

      !_______USE TYPES 7 AND 8 (SATEMS AND SATOBS) ONLY IF OVER WATER AND
      !       ONLY IN THE SST ANALYSIS
      QLAND = BTEST(GFLGS,BITLAND)
      IF (IDTYP .EQ. 7 .OR. IDTYP .EQ. 8) THEN
        IF (CITRES(4) .EQ. 'TS' .OR. CITRES(4) .EQ. 'TT2M') cycle
        IF (QLAND .AND. CITRES(4) .EQ. 'TM') cycle
      ENDIF

      IER = MRBHDR(BUFIN,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,   &
                   ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)

      !_______VALIDITY TEST FOR THE NATURE, TYPE AND SUB-TYPE OF THE BLOCK.
      !       FOR SURFACE APPLICATIONS, THE NATURE MUST BE (IN BINARY)
      !       0000 FOR DATA, OR 0011 FOR MARKERS.  THE TYPE MUST BE:
      !       0000100 SURFACE GLOBAL, OR 0000101 SURFACE REGIONAL, EXCEPT
      !       FOR SATEMS AND SATOBS FOR WHICH THE TYPE IS 1000100 (GLOBAL)
      !       AND 1000101 (REGIONAL)

      QPROFIL = .FALSE.
      QPROB   = .FALSE.
      QDATA   = .FALSE.
      DBLKNO  = 0
      MBLKNO  = 0
      DO I = 1,NBLK
        BLK0 = I-1
        BKNO = MRBLOC(BUFIN,-1,-1,-1,BLK0)
        IER  = MRBPRM(BUFIN,BKNO,NELMX,NVALX,NTX,BFAM,BDESC,BTYP,NBITD,BIT0,DATYP)
        IER  = MRBTYP(LNAT,LTYP,LSTYP,BTYP)

        !_________BLOCKS CODED AS MULTI-LEVEL (LNAT GE 4) CONTAIN PRESENT WX,
        !         OR CLOUD, ETC. SINCE THESE ELEMENTS ARE NOT NEEDED BY THE
        !         ANALYSIS, THEY WILL BE IGNORED FOR NOW, AND WRITTEN TO THE
        !         OUTPUT FILE LATER.  THE EXCEPTION IS FOR SATEMS, WHICH ARE
        !         MULTI-LEVEL IN NATURE AND MUST BE HANDLED AS A SPECIAL CASE.
        !         INFO BLOCKS (LNAT=1) CONTAIN NO ESSENTIAL INFORMATION FOR THE
        !         SURFACE OA AND ARE BYPASSED
        IF (LNAT .NE. 1) THEN
          IF (LNAT .LT. 4) THEN
            IF (NVALX .NE. 1) QPROFIL = .TRUE.
            IF((LTYP .EQ. TYPGLOB .OR. LTYP .EQ. TYPSATG .OR.    &
                 LTYP .EQ. TYPRGNL .OR. LTYP .EQ. TYPSATR) .AND. &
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
              IF((LTYP .EQ. TYPSATG .OR. LTYP .EQ. TYPSATR) .AND. LSTYP.EQ.0) THEN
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
      end DO

      IF (QDATA .AND. (.NOT. QPROB) .AND. (.NOT. QPROFIL)) THEN
        !_________EXTRACT MARKER
        IF(MBLKNO .GT. 0 ) THEN
          IER  = MRBPRM(BUFIN,MBLKNO,NELMA,NVALDS,NTDS,BFAM, &
                        BDESC,BTYPMS,NBITM,BIT0,DATYP)
          IER  = MRBXTR(BUFIN,MBLKNO,LSELM,MARKER)
          IER  = MRBDCL(LSELM,ELMARK,NELMA)
        ELSE
          WRITE(6,*)' SFCEXT-NO MARKER BLOCK FOR STATION-', STNID,IDTYP,LATI,LONG
        ENDIF

        !_________EXTRACT DATA
        IER  = MRBPRM(BUFIN,DBLKNO,NELDS,NVALDS,NTDS,BFAM,BDESC, &
                      BTYPDS,NBITD,BIT0,DATYP)
        IER  = MRBXTR(BUFIN,DBLKNO,LSELM,TBVALD)
        IER  = MRBCVT(LSELM,TBVALD,BDATA,NELDS,NVALDS,NTDS,0)
        IER  = MRBDCL(LSELM,DATAELM,NELDS)
        NVALDO = NVALDS
        IF (BFAM .NE. 0) THEN
          WRITE(6,660)STNID,BFAM,NBLK
        ENDIF

        !_______VERIFIER SI TOUT L ENREGISTREMENT EST A L EXTERIEUR DES LIMITES
        QRJENR = .TRUE.
        DO NP = 1,NPOP
          IF(.NOT.QLIM(NP)) QRJENR = .FALSE.
        end DO

        IF(QRJENR) THEN

          !_________IF THE REPORT IS OUTSIDE THE DOMAIN, SET FLAG
          GFLGS = IBSET(GFLGS,BITEXT)
          IER = MRBUPD(IOUTDER,BUFIN,-1,GFLGS,'*********',-1, &
                       -1,-1,-1,-1,-1,-1,-1,-1,-1,            &
                       SUP,NSUP,XAUX,NXAUX)
          IER = MRFPUT(IOUTDER,0,BUFIN)
          cycle
        ENDIF
        YEAR = DATE/10000
        MONTH = (DATE - YEAR*10000)/100
        DAY = DATE - YEAR*10000 - MONTH*100
        CALL JDATEC(JULI,YEAR,MONTH,DAY)
        CALL JDATEC(JUL50,1950,1,1)
        HR = (JULI - JUL50)*2400 + TEMPS

        !_______DECODE THE GROUPED REPORTS FIRST
        NP_LOOP: DO NP=1,NPOP
          IF(QGROUP) THEN
            GFLGS = GFLENR
            CALL ALTXGRP(TBVALD,DONIALT,MARIALT,ELDALT,ELMALT,     &
                         NELDA,NELMA,NTDA,BDATA,MARKER,            &
                         DATAELM,ELMARK,NP,CIDENT,DLT,DLO,HR,NELDS)
            NELDO = NELDS
            NELMA = NELDS - 1
            NVALDO = 1
            DO I = 1,MXELM
              ELDOUT(I) = DATAELM(I)
              ELMOUT(I) = ELMARK(I)
            end DO
          ELSE
            CIDENT = STNID
            DLT = REAL(LATI)/100.0-90.
            DLO = REAL(LONG)/100.0
          ENDIF

          GFLGS = IBSET(GFLGS,BITVUOA)
          ! IF (.NOT. QGLOBAL) RUNN = IBSET(RUNN,7)
          IF (.NOT. QGLOBAL) RUNN = IBSET(RUNN,6)
          DATYPD = 2
          BTYPD = MRBTYP(NATDATA,TYPVUOA,LSTYP,MINONE)
          BTYPM = MRBTYP(NATMARK,TYPVUOA,LSTYP,MINONE)
          IF (.NOT.QLIM(NP))  THEN
            !___________DECODE MSL PRESSURE
            !           DECODE WIND DIRECTION AND SPEED (DDDSP) CONVERT TO U,V VECTOR
            !           DECODE TEMPERATURE AND DEW-POINT DEPRESSION (TPDPD)
            !           DECODE SST OR SNOW DEPENDING ON APPLICATION
            CALL SFCDECO(TBVALD,NELDS,NVALDS,NTDS,DATAELM,         &
                         BDATA,MARKER,ELMARK,NELMA,DLT,DLO,CIDENT, &
                         IDTYP,LSTREP,CITRES,DGRW,                 &
                         GFLGS,XMSDATA,ADATA,OBSERR,BFLAGS,QDELETE,QLAND,ELEV)
            IF (.NOT. QDELETE) THEN
              NREPTOT=NREPTOT+1
              IF(NREPTOT.GT.NUMREP) THEN
                WRITE(6,*)' SFCEXT-LIMITE DE NUMREP ATTEINTE '
                CALL SENDMSG('SFCEXT','LIMITE DE NUMREP ATTEINTE',1)
                ISTAT = 0
                RETURN
              ENDIF

              !___________LIMITE DE MAXPLAC ATTEINTE
              IF((IPOSIT+1).GT.MAXPLAC ) THEN
                WRITE(6,*) ' SFCEXT- LIMITE DE MAXPLAC ATTEINTE.',      &
                           ' DOIT ETRE > OU = NOMBRE TOTAL DE NIVEAUX ', &
                           ' DANS LES NUMREP RAPPORTS A CONSIDERER. '
                CALL SENDMSG('SFCEXT','LIMITE DE MAXPLAC ATTEINTE',1)
                ISTAT = 0
                RETURN
              ENDIF

              !___________SET COUNTERS FOR EACH TYPE OF REPORT
              IF (IDTYP .GE. 1 .AND. IDTYP .LT. MAXIDTP) THEN
                LSTTYP(IDTYP) = LSTTYP(IDTYP) + 1
                NTOT = NTOT+1
              ELSE
                WRITE(6,649)IDTYP,STNID,NELMA,MXELM
                LSTTYP(MAXIDTP) = LSTTYP(MAXIDTP) + 1
              ENDIF

              !___________COMPACTER LES DONNEES POUR LE FICHIER PIVOT
              IF (LONG .GE. 36000) THEN
                DLO = REAL(LONG - 36000)/100.0
                LONG = NINT(DLO * 100.)
              ENDIF
              CALL PACSTN(BOBS,BCOORD,ADATA,BFLAGS,OBSERR,IPOSIT,NREPTOT,DLT,DLO, &
                          HR,LEV,LEV,LATTROP,ELEV,NUMREP)
              IPOSIT = IPOSIT+1
              IF(QGROUP) THEN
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

              !___________DEFINITION DU MOT15(NREPTOT)
              !
              !           LE MOT15 DE CHAQUE MEMBRE D UN 'CLUSTER' CONTIENT DE L INFO
              !           QUI PERMET DE FAIRE LE LIEN AVEC LES AUTRES MEMBRES.
              !           8/IDTYP,12/ICLNO/,8/CLPOP,3/ICLGRP,1/FLAG
              !           0-7    ,8-19     ,20-27  ,28-30   ,31
              IF (ICLNO .EQ. HOLDCLN .AND. QCLUST) QDCLUS = .TRUE.
              IF(.NOT.QCLUST .OR. QDCLUS) THEN
                MOT15(NREPTOT) = 0
              ELSEIF(QCLUST .AND. .NOT.QDCLUS) THEN
                MOT15(NREPTOT) = IOR(IOR(IOR(ISHFT(ICLGRP,28),  &
                                             ISHFT(NRAPP ,20)), &
                                         ISHFT(ICLNO,08)),IDTYP)
              ENDIF
              CMOT3(NREPTOT) = CIDENT
              IDLTLO(1,NREPTOT) = IDBURP
              IDLTLO(2,NREPTOT) = LATSTN
              IDLTLO(3,NREPTOT) = LONSTN
              IDLTLO(4,NREPTOT) = HR

              !_____________WRITE ACCEPTED OBSERVATIONS TO THE OUTPUT DERIVATE FILE
              !             STARTING WITH THE SINGLE LEVEL DATA AND MARKER BLOCKS
              !             AND THEN ADDING ALL MULTI-LEVEL BLOCKS
              IER = MRBINI(IOUTDER,BUFOUT,HRSTN,GFLGS,CIDENT,IDBURP,   &
                           LATSTN,LONSTN,DX,DY,ELEV,DRCV,DATE,OARS,    &
                           RUNN,SUP,NSUP,XAUX,NXAUX)
              IER = MRBCOL(DATAELM,LSELM,NELDS)
              IER = MRBCVT(LSELM,TBVALD,BDATA,NELDS,NVALDS,NTDS,1)
              IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM,       &
                           BDESC,BTYPD,NBITD,BIT0,DATYPD,LSELM,TBVALD)
              NBITM = 13
              IER = MRBCOL(ELMARK,LSELM,NELMA)
              IER = MRBADD(BUFOUT,BKNOUT,NELMA,NVALDS,NTDS,BFAM,BDESC, &
                           BTYPM,NBITM,BIT0,DATYPD,LSELM,MARKER)
              IF (NBLK .GT. 2) THEN
                DO I=1, NBLK
                  IF (I .NE. DBLKNO .AND. I .NE. MBLKNO) THEN
                    IER = MRBPRM(BUFIN,I,NELDS,NVALDS,NTDS,BFAM,BDESC, &
                                 BTYP,NBITD,BIT0,DATYP)
                    IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
                    BTYP = MRBTYP(LNAT,TYPVUOA,LSTYP,MINONE)
                    IER = MRBXTR(BUFIN,I,LSELM,TBVALD)
                    IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM, &
                                 BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,    &
                                 TBVALD)
                  ENDIF
                end DO
              ENDIF
              IF(IER .LT. 0) THEN
                WRITE(6,*)' SFCEXT- ERROR IN CODING BURP RECORD ',CIDENT,IDBURP,IER
                ISTAT = 0
                RETURN
              ENDIF

              IER = MRFPUT(IOUTDER,0,BUFOUT)
            ELSE
              IF (QCLUST) THEN
                NSCAN = NREPTOT
150             CONTINUE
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

            !___________NOW OUTPUT STATIONS NOT RETAINED BECAUSE THEY ARE OUTSIDE
            !           THE DOMAIN
            IF(QGROUP) THEN
              ! OARS = 2**16 - 1
              DX   = 0
              DY   = 0
              DRCV = 0
              LATSTN  = NINT((DLT + 90.) * 100.)
              LONSTN  = NINT(DLO * 100.)
              HRSTN   = HR * 100
            ELSE
              ! OARS = 2**16 - 1
              DX   = 0
              DY   = 0
              DRCV = 0
              LATSTN = LATI
              LONSTN = LONG
              HRSTN  = TEMPS
            ENDIF
            GFLGS = IBSET(GFLGS,BITEXT)
            IER = MRBINI(IOUTDER,BUFOUT,HRSTN,GFLGS,CIDENT,IDBURP,   &
                         LATSTN,LONSTN,DX,DY,ELEV,DRCV,DATE,OARS,    &
                         RUNN,SUP,NSUP,XAUX,NXAUX)
            IER = MRBCOL(DATAELM,LSELM,NELDS)
            IER = MRBCVT(LSELM,TBVALD,BDATA,NELDS,NVALDS,NTDS,1)
            IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM,       &
                         BDESC,BTYPD,NBITD,BIT0,DATYPD,LSELM,TBVALD)
            NBITM = 13
            IER = MRBCOL(ELMARK,LSELM,NELMA)
            IER = MRBADD(BUFOUT,BKNOUT,NELMA,NVALDS,NTDS,BFAM,BDESC, &
                         BTYPM,NBITM,BIT0,DATYPD,LSELM,MARKER)
            IF (NBLK .GT. 2) THEN
              DO I=1, NBLK
                IF (I .NE. DBLKNO .AND. I .NE. MBLKNO) THEN
                  IER = MRBPRM(BUFIN,I,NELDS,NVALDS,NTDS,BFAM,BDESC, &
                               BTYP,NBITD,BIT0,DATYP)
                  IER = MRBTYP(LNAT,LTYP,LSTYP,BTYP)
                  BTYP = MRBTYP(LNAT,TYPVUOA,LSTYP,MINONE)
                  IER = MRBXTR(BUFIN,I,LSELM,TBVALD)
                  IER = MRBADD(BUFOUT,BKNOUT,NELDS,NVALDS,NTDS,BFAM, &
                               BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,    &
                               TBVALD)
                ENDIF
              end DO
            ENDIF
            IF(IER .LT. 0) THEN
              WRITE(6,*)' SFCEXT- ERROR IN CODING BURP RECORD ',CIDENT,IDBURP,IER
              ISTAT = 0
              RETURN
            ENDIF
            IER = MRFPUT(IOUTDER,0,BUFOUT)
          ENDIF
          !                      LINE 200 ENDS LOOP NP=1, NPOP
        end DO NP_LOOP
      ELSE
        IF (QPROB) THEN
          WRITE(6,610)STNID,IDBURP,LNAT,LTYP,LSTYP
        ELSEIF (QPROFIL) THEN
          WRITE(6,620)NVALX,STNID,IDTYP
        ELSEIF (.NOT. QDATA) THEN
          WRITE(6,630) STNID,IDTYP,LATI,LONG,NBLK,LNAT,LTYP
        ENDIF
      ENDIF
    end DO NR_LOOP

    !_____BOTTOM OF LOOP OVER RECORDS. RETURN TO READ THE NEXT RECORD
    GO TO 20

    !  400 IF (NREPTOT .EQ. 0 .AND. CITRES(ITEMH) .NE. 'SD') THEN
400 IF (NREPTOT .EQ. 0 .AND. NRJLALO .EQ. 0) THEN
      CALL SENDMSG('SFCEXT','NO REPORTS, INVESTIGATE',0)
    ENDIF
    IF (NREPTOT .EQ. 0 .AND. NRJLALO .GT. 0) THEN
      CALL SENDMSG('SFCEXT','ALL OBSERVATIONS OUTSIDE DOMAIN',0)
    ENDIF

    !_____ECRIRE LES STATS SUR LES RAPPORTS REJETES ET ACCEPTES
    WRITE(6,682) NRJLALO

    CALL TABLE(LSTREP,LSTTYP,LVRES,NTOT,NLRES)

600 FORMAT(//' BAD FLAG DATA NOT USED IN SBRT SFCEXT')
605 FORMAT(' TRIAL GRID TYPE ',A1,' AND REFERENCE TYPE ',A1,          &
         ' NOT PERMITTED.')
610 FORMAT(' QUESTIONABLE RECORD. BTYP NOT VALID',                    &
         '. STNID=',A9,', IDBURP=',I9,', LNAT=',I2,', LTYP=',I2,    &
         ', LSTYP=',I4)
620 FORMAT(' NVAL HAS VALUE:',I7,'. NVAL MUST BE 1 FOR SFC ',         &
         'APPLICATIONS. STNID=',A9,', IDTYP=',I2)
630 FORMAT(' STATION ',A9,' HAS NO DATA BLOCK. IDTYP=',I2,', LAT=',   &
         I6,', LONG=',I6,', NBLKS=',I2,', NATURE=',I2,', TYPE=',I2)
649 FORMAT(' ***IDTYP OUT OF RANGE. IDTYP=',I2,', STNID=',A9,/,       &
         ' NUMBER OF ELEMENTS=',I3,', MAXIMUM NO. OF ELEMNTS=',I3)
650 FORMAT (//' WARNING, NO REPORTS FOUND BY SUBROUTINE SFCEXT')
660 FORMAT (' REPORT WITH BFAM .NE. 0. STATION=',A9,', BFAM=',I2,     &
         ', NUMBER OF BLOCKS=',I2)
665 FORMAT (' SUMMARY RECORD BEING READ.    DATE=',I8,', TIME=',I6,   &
         ', LABEL=',A9)
670 FORMAT (' SUMMARY RECORD BEING WRITTEN. DATE=',I8,', TIME=',I6,   &
         ', LABEL=',A9)
682 FORMAT(//' A TOTAL OF',I10,' REPORTS WERE OUTSIDE THE DOMAIN'//)

  end subroutine sfcext

  !--------------------------------------------------------------------------
  ! limite (private)
  !--------------------------------------------------------------------------
  subroutine limite(DONIALT,NELE,NVAL,NT,NPOP,NRAPP,             &
                    NRJLALO,INDLAT,INDLON,LAT,LON,QLIM,QGROUP,   &
                    QCLUST,QDCLUS,LATTROP,CGTPTRL,CGRREF,D60TRL, &
                    DGRWTRL,PITRL,PJTRL,XLIM1,XLIM2,YLIM1,YLIM2)
    !
    !:Purpose: ON TESTE POUR S'ASSURER QUE LA DONNEE EST A L'INTERIEUR
    !          DU DOMAINE SINON ON INDIQUE...QLIM=.TRUE.,
    !          QDCLUS=.TRUE.
    !
    !AUTEUR   - C. CHARETTE RPN JUL 91
    !
    implicit none

    !Arguments:
    integer, intent(in) :: INDLAT ! INDEX DE LA LATITUDE (DONNEES REGROUPEES)
    integer, intent(in) :: INDLON ! INDEX DE LA LONGITUDE (DONNEES REGROUPEES)
    integer, intent(in) :: NELE ! NOMBRE DES ELEMENTS DE DONNEES A CONSIDERER (1 IERE DIMENSION DE DONOALT)
    integer, intent(in) :: NPOP ! NOMBRE DE RAPPORTS REGROUPES
    integer, intent(in) :: NRAPP ! NOMBRE DE RAPPORTS NON REGROUPES
    integer, intent(inout) :: NRJLALO ! COMPTEUR DES RAPPORTS A L EXTERIEUR DU DOMAINE
    integer, intent(in) :: NT ! 3 IEME DIMENSION DE DONOALT
    integer, intent(in) :: NVAL ! 2 IEME DIMENSION DE DONOALT
    integer, intent(in) :: LATTROP ! LATITUDE QUI DETERMINE LA FRONTIERE DU DOMAINE D EXTRACTION DES RAPPORTS POUR CERTAINES ANALYSES
    integer, intent(in) :: LAT(:) ! LISTES DES LATITUDES (RAPPORT NON REGROUPE)
    integer, intent(in) :: LON(:) ! LISTE DES LONGITUDES (RAPPORT NON REGROUPE)
    real, intent(in) :: DGRWTRL ! ORIENTATION DE LA GRILLE DU CHAMP D'ESSAI (ANALYSE REGIONALE)
    real, intent(in) :: D60TRL ! LONGUEUR DE GRILLE DU CHAMP D'ESSAI (ANALYSE REGIONALE)
    real, intent(in) :: DONIALT(NELE,NVAL,NT) ! TABLEAU DES DONNEES (REGROUPEES OU NON)
    real, intent(in) :: PITRL ! COORDONNEE DU POLE
    real, intent(in) :: PJTRL ! COORDONNEE DU POLE
    real, intent(in) :: XLIM1 ! LIMITE INFERIEURE GAUCHE DU DOMAINE
    real, intent(in) :: XLIM2 ! LIMITE SUPERIEURE DROITE DU DOMAINE
    real, intent(in) :: YLIM1 ! LIMITE INFERIEURE BAS    DU DOMAINE
    real, intent(in) :: YLIM2 ! LIMITE INFERIEURE HAUT   DU DOMAINE
    character(len=1), intent(in) :: CGTPTRL
    character(len=1), intent(in) :: CGRREF
    logical, intent(in) :: QCLUST
    logical, intent(out) :: QDCLUS
    logical, intent(in) :: QGROUP ! CLE LOGIQUE = .TRUE.--DONNEES REGROUPEES
    logical, intent(out) :: QLIM(:)

    !Locals:
    INTEGER MXSTN,NP
    REAL    DLT,DLO,TMPDLO,XSTN,YSTN

    MXSTN = NRAPP
    IF(QGROUP) MXSTN = NPOP
    DO NP=1,MXSTN
      QLIM(NP) = .FALSE.
      IF(QGROUP) THEN
        DLT = DONIALT(INDLAT,1,NP) - 90.0
        DLO = DONIALT(INDLON,1,NP)
      ELSE
        DLT = REAL(LAT(NP))/100.0-90.
        DLO = REAL(LON(NP))/100.0
      ENDIF

      !_______V E R I F I E R *** LATITUDE LONGITUDE
      IF(ABS(DLT).GT.90.0 .OR. DLO.LT.0.0 .OR. DLO.GT.360.0) THEN
        write(6,777) np
777     format('qlim(',i3,')=.true.')
        QLIM(NP) = .TRUE.
        NRJLALO  = NRJLALO + 1
        IF(QCLUST) QDCLUS = .TRUE.
        cycle
      ENDIF

      XSTN = 9999999.
      YSTN = 9999999.

      !___A T T E N T I O N*** AU 'CLUSTERS' PRES DES LIMITES DE LA GRILLE
      !                        QUAND CGTPTRL = 'N'.
      IF (CGTPTRL .EQ. 'N' .AND. DLT .GT. -REAL(LATTROP)) THEN
        TMPDLO = DLO
        IF (DLO .GT. 180.) TMPDLO = DLO-360.
        CALL XYFLL(XSTN,YSTN,DLT,TMPDLO,D60TRL,DGRWTRL,1)
        XSTN = XSTN + PITRL
        YSTN = YSTN + PJTRL
      ELSE IF (CGTPTRL .EQ. 'G') THEN
        XSTN = DLO
        YSTN = DLT
      ELSE IF (CGTPTRL .EQ. 'B') THEN
        XSTN = DLO
        YSTN = DLT
      ELSE IF (CGTPTRL .EQ. 'Z' .OR. CGTPTRL .EQ. 'U') THEN
        IF (CGRREF .EQ. 'E' .OR. CGRREF .EQ. 'F') THEN
          XSTN = DLO
          YSTN = DLT
        ELSEIF (CGRREF .EQ. 'N') THEN
          !___________SPECIFY WINDOW OF ACCEPTABLE OBSERVATIONS FOR
          !           REGIONAL PCPN ANALYSIS ON PS GRID
          IF (DLT .GT. 25. .AND. (DLO .GT. 190. .AND. DLO .LT. 340)) THEN
            XSTN = 0.
            YSTN = 0.
          ENDIF
        ELSEIF (DLT .GT. -REAL(LATTROP)) THEN
          TMPDLO = DLO
          IF (DLO .GT. 180.) TMPDLO = DLO-360.
          CALL XYFLL(XSTN,YSTN,DLT,TMPDLO,1000.,DGRWTRL,1)
        ENDIF
      ENDIF
      !        write(6,*)' limite-xst-yst-xl1-xl2-yl1-yl2 ',xstn,ystn,
      !                    xlim1,xlim2,ylim1,ylim2
      IF ( NINT(XSTN*100.).LT.NINT(XLIM1*100.) .OR. &
           NINT(XSTN*100.).GT.NINT(XLIM2*100.) .OR. &
           NINT(YSTN*100.).LT.NINT(YLIM1*100.) .OR. &
           NINT(YSTN*100.).GT.NINT(YLIM2*100.)) THEN
        QLIM(NP) = .TRUE.
        NRJLALO  = NRJLALO + 1
        IF(QCLUST) QDCLUS   = .TRUE.
      ENDIF
    end DO

  end subroutine limite

  !--------------------------------------------------------------------------
  ! altxgrp (private)
  !--------------------------------------------------------------------------
  subroutine altxgrp(TBVALD,DONIALT,MARIALT,ELDALT,ELMALT, &
                     NELDA,NELMA,NT,DATAONE,MARONE,        &
                     ELDONE,ELMONE,NP,CIDENT,DLT,DLO,TEMPS,NELDO)
    !
    !:Purpose:
    !
    !AUTEUR   - C. CHARETTE   OCT 91
    !
    use burpElements_mod

    implicit none

    !Arguments:
    INTEGER NELDA !
    integer, intent(out) :: NELDO ! NOMBRE D'ELEMENTS DES DONNEES DU RAPPORT
    integer, intent(in) :: NELMA ! NOMBRE D'ELEMENTS DES MARQUEURS
    integer, intent(in) :: NP ! INDEX DU RAPPORT A EXTRAIRE
    integer, intent(in) :: NT ! NOMBRE TOTAL DE RAPPORTS REGROUPES
    integer, intent(out) :: TEMPS ! HEURE D'OBSERVATION DU RAPPORT(HHMM)
    integer, intent(in) :: ELDALT(NELDA) ! LISTE DES ELEMENTS DES DONNEES
    integer, intent(out) :: ELDONE(NELDA) !
    integer, intent(in) :: TBVALD(NELDA,NT) ! TABLEAU DES DONNEES COMPACTEES DES RAPPORTS REGROUPES
    integer, intent(in) :: ELMALT(NELMA) ! LISTE DES ELEMENTS DES MARQUEURS
    integer, intent(out) :: ELMONE(NELMA) !
    integer, intent(in) :: MARIALT(NELMA,NT) ! TABLEAU DES MARQUEURS DES RAPPORTS REGROUPES
    integer, intent(out) :: MARONE(NELDA) ! TABLEAU DES MARQUEURS DU RAPPORT
    real, intent(out) :: DLT ! LATITUDE DU RAPPORT
    real, intent(out) :: DLO ! LONGITUDE DU RAPPORT
    real, intent(in) :: DONIALT(NELDA,NT) ! TABLEAU DES DONNEES DECOMPACTEES DES RAPPORTS REGROUPES
    real, intent(out) :: DATAONE(NELDA) ! ABLEAU DES DONNEES DU RAPPORT EXTRAIT
    CHARACTER(len=9), intent(out) :: CIDENT !

    !Locals:
    INTEGER I,INDHRE,INDIDT,INDLAT,INDLON,INDSTN(3),N
    INTEGER IDADR,IDAES,IDAGZ,IDAPA,IDAPP,IDATT,IDAVT
    INTEGER IMADR,IMAES,IMAGZ,IMAPP,IMATT,IMAVT
    CHARACTER(len=3) :: STID(3)
    LOGICAL QDR,QES,QGZ,QHRE,QLAT,QLON,QPA,QPP,QSTN,QTT,QVT

    IDADR  = -1
    IDAES  = -1
    IDAGZ  = -1
    IDAPP  = -1
    IDAPA  = -1
    IDATT  = -1
    IDAVT  = -1
    IMADR  = -1
    IMAES  = -1
    IMAGZ  = -1
    IMAPP  = -1
    IMATT  = -1
    IMAVT  = -1
    INDIDT = -1
    INDLAT = -1
    INDLON = -1
    INDHRE = -1
    INDSTN(1) = -1
    INDSTN(2) = -1
    INDSTN(3) = -1
    QPA   = .FALSE.
    QPP   = .FALSE.
    QGZ   = .FALSE.
    QTT   = .FALSE.
    QES   = .FALSE.
    QDR   = .FALSE.
    QVT   = .FALSE.
    QHRE  = .FALSE.
    QLAT  = .FALSE.
    QLON  = .FALSE.
    QSTN  = .FALSE.

    !_____TROUVER LES INDEX DES ELEMENTS
    DO N = 1,NELDA
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMPA )) IDAPA     = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMPP )) IDAPP     = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMGZ )) IDAGZ     = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMTT )) IDATT     = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMES )) IDAES     = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMDR )) IDADR     = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMVT )) IDAVT     = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMID )) INDIDT    = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMLT )) INDLAT    = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMLO )) INDLON    = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMHH )) INDHRE    = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMST1)) INDSTN(1) = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMST2)) INDSTN(2) = N
      IF(ELDALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMST3)) INDSTN(3) = N
    end DO
    DO N = 1,NELMA
      IF(ELMALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMGZ) + burpElements_MARCON ) IMAGZ = N
      IF(ELMALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMPP) + burpElements_MARCON ) IMAPP = N
      IF(ELMALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMTT) + burpElements_MARCON ) IMATT = N
      IF(ELMALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMES) + burpElements_MARCON ) IMAES = N
      IF(ELMALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMDR) + burpElements_MARCON ) IMADR = N
      IF(ELMALT(N) .EQ. burpElements_ELEMENT(burpElements_ELMVT) + burpElements_MARCON ) IMAVT = N
    end DO
    IF(IDAPA.NE.-1     ) QPA   = .TRUE.
    IF(IDAPP.NE.-1     ) QPP   = .TRUE.
    IF(IDAGZ.NE.-1     ) QGZ   = .TRUE.
    IF(IDATT.NE.-1     ) QTT   = .TRUE.
    IF(IDAES.NE.-1     ) QES   = .TRUE.
    IF(IDADR.NE.-1     ) QDR   = .TRUE.
    IF(IDAVT.NE.-1     ) QVT   = .TRUE.
    IF(INDLAT.NE.-1    ) QLAT  = .TRUE.
    IF(INDLON.NE.-1    ) QLON  = .TRUE.
    IF(INDHRE.NE.-1    ) QHRE  = .TRUE.
    IF(INDSTN(1).NE.-1 ) QSTN  = .TRUE.

    !_____EXTRAIRE LA LATITUDE, LA LONGITUDE ET L HEURE DU RAPPORT
    TEMPS = -1
    DLT   = -1
    DLO   = -1
    IF(QLAT .AND. QLON) THEN
      DLT = DONIALT(INDLAT,NP) - 90.
      DLO = DONIALT(INDLON,NP)
    ENDIF
    IF(QHRE) THEN
      TEMPS  = TBVALD(INDHRE,NP)
    ENDIF

    !_______MAUVAIS RAPPORT
    IF(.NOT.QPP) THEN
      WRITE(6,*)' ALTXGRP-***PRESSION MANQUE*** '
      RETURN
    ENDIF

    !_______COPIER LES ELEMENTS ET LES DONNEES
    !       POUR ECRIRE UN ENREGISTREMENT DE CE RAPPORT
    N = 0
    NELDO = 0
    IF (QPP) THEN
      N = N + 1
      ELDONE(N) = burpElements_ELEMENT(burpElements_ELMPP)
      ELMONE(N) = burpElements_ELEMENT(burpElements_ELMPP) + burpElements_MARCON
      DATAONE(N) = DONIALT(IDAPP,NP)
      MARONE (N) = MARIALT(IMAPP,NP)
    ENDIF

    IF (QPA) THEN
      N = N + 1
      ELDONE(N) = burpElements_ELEMENT(burpElements_ELMPA)
      DATAONE(N) = DONIALT(IDAPA,NP)
    ENDIF

    IF(QGZ ) THEN
      N = N + 1
      ELDONE(N) = burpElements_ELEMENT(burpElements_ELMGZ)
      ELMONE(N) = burpElements_ELEMENT(burpElements_ELMGZ) + burpElements_MARCON
      DATAONE(N) = DONIALT(IDAGZ,NP)
      MARONE(N)  = MARIALT(IMAGZ,NP)
    ENDIF

    IF(QTT ) THEN
      N = N + 1
      ELDONE(N) = burpElements_ELEMENT(burpElements_ELMTT)
      ELMONE(N) = burpElements_ELEMENT(burpElements_ELMTT) + burpElements_MARCON
      DATAONE(N) = DONIALT(IDATT,NP)
      MARONE(N)  = MARIALT(IMATT,NP)
    ENDIF

    IF(QES ) THEN
      N = N + 1
      ELDONE(N) = burpElements_ELEMENT(burpElements_ELMES)
      ELMONE(N) = burpElements_ELEMENT(burpElements_ELMES) + burpElements_MARCON
      DATAONE(N) = DONIALT(IDAES,NP)
      MARONE(N)  = MARIALT(IMAES,NP)
    ENDIF

    IF(QDR ) THEN
      N = N + 1
      ELDONE(N) = burpElements_ELEMENT(burpElements_ELMDR)
      ELMONE(N) = burpElements_ELEMENT(burpElements_ELMDR) + burpElements_MARCON
      DATAONE(N) = DONIALT(IDADR,NP)
      MARONE(N)  = MARIALT(IMADR,NP)
    ENDIF

    IF(QVT ) THEN
      N = N + 1
      ELDONE(N) = burpElements_ELEMENT(burpElements_ELMVT)
      ELMONE(N) = burpElements_ELEMENT(burpElements_ELMVT) + burpElements_MARCON
      DATAONE(N) = DONIALT(IDAVT,NP)
      MARONE(N)  = MARIALT(IMAVT,NP)
    ENDIF

    NELDO = N

    !_______DECODER LE STNID
    IF(QSTN)    THEN
      DO I=1,3
        STID(I) = '   '
        CALL ITOC40(STID(I),TBVALD(INDSTN(I),NP),3)
      end DO
      CIDENT = STID(1)//STID(2)//STID(3)
    ELSE
      CIDENT = '*INCONNU*'
    ENDIF

  end subroutine altxgrp

  !--------------------------------------------------------------------------
  ! itoc40 (private)
  !--------------------------------------------------------------------------
  subroutine itoc40(STR,N,NC)
    !
    !:Purpose:
    !
    ! ...  AUTEUR: TOVIESSI, JOSEPH PIERRE
    !              CMCOF - 421 4686
    !
    ! ...  DATE: AOUT 1991
    !
    ! ... REMARQUE: ON RETOURNE DES BLANCS DANS STR SI NC EST 0 OU NEGATIF
    !
    implicit none

    !Arguments:
    integer, intent(in) :: N ! NOMBRE ENTIER EN BASE 40
    integer, intent(in) :: NC ! LONGUEUR DE LA CHAINE STR
    CHARACTER(len=*), intent(out) :: STR ! CHAINE DE CARACTERES DE LONGUEUR NC (5 CARACTERES AU MAXIMUM)

    !Constants
    CHARACTER(len=30), parameter :: REF1 = ' -*/ABCDEFGHIJKLMNOPQRSTUVWXYZ'
    CHARACTER(len=10), parameter :: REF2 = '0123456789'
    CHARACTER(len=26), parameter :: REF3 = 'abcdefghijklmnopqrstuvwxyz'
    CHARACTER(len=66), parameter :: REF = REF1 // REF2 // REF3
    CHARACTER(len=5),  parameter :: BLANC = '    '
    INTEGER, parameter :: IREF(66) = (/  1,  2,  3,  4,                         &
                                         5,  6,  7,  8,  9, 10, 11, 12,         &
                                        13, 14, 15, 16, 17, 18, 19, 20, 21,     &
                                        22, 23, 24, 25, 26, 27, 28, 29, 30,     &
                                        31, 32, 33, 34, 35, 36, 37, 38, 39, 40, &
                                         5,  6,  7,  8,  9, 10, 11, 12,         &
                                        13, 14, 15, 16, 17, 18, 19, 20, 21,     &
                                        22, 23, 24, 25, 26, 27, 28, 29, 30/)

    !Locals:
    CHARACTER(len=5)  :: CI
    INTEGER :: I,I1,J,K,NN,NCI

    K = NC
    IF (K .GT.5) THEN
      J = 6
      WRITE(6,110)
    ELSE IF (K .GT. 0) THEN
      J = K
    ELSE
      WRITE(6, 100)
      STR = BLANC
      RETURN
    ENDIF
100 FORMAT(5X,' ******ITOC40: CHAINE DE LONGUEUR NULLE OU NEGATIVE')
110 FORMAT(5X,' ******ITOC40: CHAINE TRONQUEE A 5 CARACTERES')
120 FORMAT(5X,' ******ITOC40: VALEUR B40 NEGATIVE POUR LA CHAINE')
    NN = N
    IF (NN.LT.0) THEN
      WRITE(6, 120)
      STR = BLANC
      RETURN
    ENDIF
    DO I = 1,5
      I1 = 1 + MOD(NN,40)
      K = IREF(I1)
      CI(I:I) = REF(K:K)
      NN = NN / 40
      IF (NN.LE.0) THEN
        NCI = I
        GO TO 20
      ENDIF
    end DO
20  CONTINUE
    J = MIN(J,NCI)
    DO I = 1,J
      STR(I:I) = CI((NCI-I+1):(NCI-I+1))
    end DO

  end subroutine itoc40

  !--------------------------------------------------------------------------
  ! sfcdeco (private)
  !--------------------------------------------------------------------------
  subroutine sfcdeco(TBVALD,NELDS,NVALDS,NTDS,DATAELM,         &
                     BDATA,MARKER,ELMARK,NELMA,DLT,DLO,CIDENT, &
                     IDTYP,LSTREP,CITRES,DGRW,GFLGS,           &
                     XMSDATA,ADATA,OBSERR,BFLAGS,QDELETE,QLAND,ELEV)
    !
    !:Purpose: DECODE UN RAPPORT DU DERIVATE EN SURFACE
    !
    !AUTHOR   - B. BRASNETT JAN 92 (ADAPTED FROM ALTDECO)
    !
    !REVISION 001 - ADD DECODING OF DEWPOINT TEMPERATURE AND ENCODING
    !               OF DEWPOINT DEPRESSION ON OUTPUT DERIVATE
    !
    use burpElements_mod
    use bitFlags_mod

    implicit none

    !Arguments:
    integer, intent(inout) :: IDTYP ! TYPE DE RAPPORT (CONVENTION AO)
    integer, intent(inout) :: NELDS ! ACTUAL NUMBER OF ELEMENTS IN CURRENT REPORT
    integer, intent(in) :: NVALDS ! NUMBER OF LEVELS IN DATA BLOCK (NORMALLY 1 FOR DATA BLOCKS HANDLED HERE)
    integer, intent(in) :: NTDS ! NUMBER OF TIME SERIES (NORMALLY 1)
    integer, intent(inout) :: NELMA ! NUMBER OF MARKER ELEMENTS
    integer, intent(in) :: ELEV ! ELEVATION OF STATION FROM REPORT HEADER
    integer, intent(inout) :: LSTREP(MAXIDTP,sfcoa_ITEMS,MAXLEV) ! TABLEAU D INFO SUR LES RAPPORTS ACCEPTES
    integer, intent(inout) :: DATAELM(MXELM) ! LIST OF ELEMENT DESCRIPTORS FOR DATA
    real,    intent(inout) :: BDATA(MXELM) ! OBSERVATIONS IN FLOATING POINT FORM (MKS UNITS)
    integer, intent(inout) :: ELMARK(MXELM) ! LIST OF ELEMENT DESCRIPTORS FOR MARKERS
    integer, intent(inout) :: MARKER(MXELM) ! TABLE OF MARKERS FOR EACH ELEMENT ON INPUT,TABLE OF MODIFIED MARKERS ON OUPUT
    integer, intent(inout) :: TBVALD(MXELM,NVALDS,NTDS) ! OBSERVATIONS CODED IN UNSIGNED INTEGER FORM
    integer, intent(inout) :: GFLGS ! INDICATEURS GLOBAUX DE L ENTETE DU RAPPORT
    real,    intent(in) :: DLT ! LATITUDE DU RAPPORT A CONSIDERER
    real,    intent(in) :: DLO ! LONGITUDE DU RAPPORT A CONSIDERER
    real,    intent(in) :: XMSDATA ! INDIQUE UNE DONNEE NON RAPPORTEE DANS LE TABLEAU DE DONNEES
    real,    intent(out) :: ADATA(MAXLEV,sfcoa_ITEMS)
    real,    intent(out) :: OBSERR(MAXLEV,sfcoa_ITEMS)
    integer, intent(out) :: BFLAGS(2,MAXLEV)
    real,    intent(in) :: DGRW ! ORIENTATION DE LA GRILLE MAJEURE PS
    logical, intent(out) :: QDELETE ! FLAG INDICATING THE CURRENT REPORT CONTAINS NO INFORMATION FOR THE CURRENT ANALYSIS
    logical, intent(in) :: QLAND ! REPORT IS OVER LAND
    CHARACTER(len=9), intent(in) :: CIDENT ! STNID DU RAPPORT A CONSIDERER
    CHARACTER(len=4), intent(in) :: CITRES(sfcoa_ITEMS) ! NOM DES ITEMS A CONSIDER (CAR *2)

    !Constants:
    real, parameter :: ZTHRESH = 90.0

    !INTEGER MXELM,MARCON
    !PARAMETER(MXELM=32,MARCON=200000)
    integer, parameter :: DESCTM = 022042
    integer, parameter :: DESCSD = 013013
    integer, parameter :: DESCANO = 022192
    integer, parameter :: DESCPR6 = 013021
    integer, parameter :: DESCPRT = 013014
    integer, parameter :: BITBLAK = 7
    integer, parameter :: MARKBL = 8
    integer, parameter :: MARKGEN = 10
    integer, parameter :: DESMKTM = 222042
    integer, parameter :: DESMKSD = 213013
    integer, parameter :: DESMKVT = 211012
    integer, parameter :: DESMKDR = 211011
    integer, parameter :: DESMKTT = 212001
    integer, parameter :: DSIGNIF = 8003
    integer, parameter :: DESMKAN = 222192
    integer, parameter :: DEMKPR6 = 213021
    integer, parameter :: DEMKPRT = 213014
    integer, parameter :: DESCP12 = 13022
    integer, parameter :: DESZEN = 7025
    integer, parameter :: descps = 10004
    integer, parameter :: deschr = 13215
    integer, parameter :: descsssa = 22064
    integer, parameter :: desmsss = 222064
    real,    parameter :: LPROFFS = 1.0
    real,    parameter :: SALOFF = 40.0

    !Locals:
    INTEGER I,IDXPN,IDXDR,IDXTD,IDXVT,IDXTS,IDXTM,IDXSD,IDXTT,IDXZEN
    INTEGER IDXANO,XFLAG,IT,BFLAGS2,IITYP
    INTEGER IMXANO,IMXTM,IMXVT,IMXDR,IDXSI,IDXP12
    INTEGER IDXPS,COUNTR,LLL
    INTEGER IDXPR,IDXPRT
    logical QSTD, QPN, QSVT, QUSEUV
    REAL    DDD,DGTORD,SPEED,THETA,TMTD,ESOBS,PRDATA
    REAL    SPECIFIC,LNPS,HR
    LOGICAL QSDR,QOMITED,QBLACKL,QH2OANDICE,QPASSTT

    IDXSI = -1
    IDXPN = -1
    IDXDR = -1
    IDXVT = -1
    QPN   = .FALSE.
    QSTD  = .FALSE.
    QSDR  = .FALSE.
    QSVT  = .FALSE.
    QDELETE = .TRUE.

    QOMITED = .FALSE.
    DGTORD = ACOS(-1.)/180.

    !_____FILL ARRAY ADATA WITH MISSING INDICATOR
    !     FILL ARRAY OBSERR WITH ZERO
    DO IT=1,sfcoa_ITEMS
      ADATA(1,IT) = -1000000.
      OBSERR(1,IT) = 0.
    end DO

    !_____CONSISTENCY CHECK.  SHIPS MUST BE IN WATER.
    !
    IF (IDTYP .EQ. 6 .AND. QLAND) THEN
      GFLGS = IBSET(GFLGS,BITBLAK)
      WRITE(6,630) CIDENT,DLT,DLO
    ELSE
      IF (CITRES(ITEMZ) .EQ. 'PN') THEN
        !_____FIND THE INDICES OF THE DATA PERTINENT TO THE MSL ANALYSIS
        DO I = 1,NELDS
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMPN )) IDXPN  = I
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMSDR)) IDXDR  = I
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMSVT)) IDXVT  = I
        end DO
        IF(IDXPN .NE. -1) QPN   = .TRUE.
        IF(IDXDR .NE. -1) QSDR  = .TRUE.
        IF(IDXVT .NE. -1) QSVT  = .TRUE.
        DO I=1,NELMA
          IF (ELMARK(I) .EQ. DESMKVT) IMXVT = I
          IF (ELMARK(I) .EQ. DESMKDR) IMXDR = I
        end DO

        !_______DECODER LES VENTS.
        !       CHANGER DIRECTION VITESSE EN M/S A
        !       COMPOSANTES U,V (NOEUDS) PAR RAPPORT A PS (DGRW)
        QUSEUV = .TRUE.
        IF (IDTYP .EQ. 5 .AND. .NOT. BTEST(GFLGS,1)) QUSEUV = .FALSE.
        IF (CITRES(ITEMU).NE.'YY' .AND. QUSEUV) THEN
          IF(QSDR .AND. QSVT) THEN
            QDELETE = .FALSE.
            DDD   = real(TBVALD(IDXDR,1,1))
            SPEED = TBVALD(IDXVT,1,1)*0.1*CONVV

            !___________REJETE UN VENT AVEC UNE DIRECTION DE 000 ET UNE
            !           VITESSE NON NULLE
            !___________REJETE UN VENT AVEC UNE DIRECTION NEGATIVE OU PLUS GRANDE QUE 360.
            !           SI LA VITESSE EGALE ZERO, ON ASSUME QUE LE VENT EST CALME.
            IF (SPEED.EQ.0.0) THEN
              DDD = 0.
            ENDIF

            IF ((DDD.GT.360. .OR. DDD.LT.0.) .OR. (DDD.EQ.0. .AND. SPEED.GT.0.)) THEN
              IF (DDD .GT. 998. .AND. SPEED .LT. 5.0) THEN
                SPEED = 0.0
              ELSE
                WRITE(6,*) ' SFCDECO-VENT REJETE-STN-LT-LO-DIR-VIT ', CIDENT,DLT,DLO,DDD,SPEED
                DDD   = XMSDATA
                SPEED = XMSDATA
                MARKER(IMXVT) = IBSET(MARKER(IMXVT),MARKBL)
                MARKER(IMXDR) = IBSET(MARKER(IMXDR),MARKBL)
                GFLGS = IBSET(GFLGS,BITBLAK)
              ENDIF
            ENDIF

            IF(DDD .NE. XMSDATA .AND.  &
                 .NOT.(DDD .EQ. 0. .AND. SPEED .NE. 0.) .AND. &
                 .NOT.(DDD .NE. 0. .AND. SPEED .EQ. 0.)) THEN
              IF (DLT .GE. -0.0001) THEN
                THETA=(DGRW + DLO -DDD)*DGTORD
              ELSE
                THETA=(-DGRW+180. - DLO -DDD)*DGTORD
              ENDIF
              ADATA(1,ITEMU)=SPEED*COS(THETA)
              ADATA(1,ITEMV)=SPEED*SIN(THETA)
            ENDIF
          ENDIF
        ENDIF

        !_______DECODE MEAN SEA LEVEL PRESSURE
        IF (QPN) THEN
          ADATA(1,ITEMZ) = TBVALD(IDXPN,1,1) * 0.1
          QDELETE = .FALSE.
        ENDIF
      ENDIF

      !_______DECODE THE SURFACE TEMPERATURE AND CONVERT TO CELCIUS
      IF (CITRES(ITEMT) .EQ. 'TS') THEN
        IDXTS = -1
        IDXTT = -1
        DO I=1, NELDS
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTS )) IDXTS  = I
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTT))  IDXTT  = I
          IF(DATAELM(I).EQ.DSIGNIF)         IDXSI  = I
        end DO
        IF (IDXSI .NE. -1) THEN
          IF (TBVALD(IDXSI,1,1) .EQ.0) IDXTS = IDXTT
        ENDIF
        IF (IDXTS .NE. -1) THEN
          QDELETE = .FALSE.
          ADATA(1,ITEMT) = TBVALD(IDXTS,1,1)*0.1 - CONTT
        ENDIF
        IF (IDXTT .NE. -1 .AND. CITRES(ITEMH) .EQ. 'HR') THEN
          QDELETE = .FALSE.
          ADATA(1,ITEMT) = TBVALD(IDXTT,1,1)*0.1 - CONTT
        ENDIF
      ENDIF

      !_______DECODE T-TD
      IF (CITRES(ITEMH) .EQ. 'ES') THEN
        IDXTS = -1
        IDXTD = -1
        DO I=1, NELDS
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTD )) IDXTD  = I
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTS )) IDXTS  = I
        end DO

        IF (IDXTD .NE. -1 .AND. IDXTS .NE. -1) THEN
          QDELETE = .FALSE.
          TMTD  = BDATA(IDXTS) - BDATA(IDXTD)
          ESOBS = TMTD
          ESOBS = MIN (30.0, ESOBS)
          ESOBS = MAX (00.0, ESOBS)
          ADATA(1,ITEMH) = ESOBS
          NELDS = NELDS + 1
          BDATA(NELDS) = ESOBS
          NELMA = NELMA + 1
          MARKER(NELMA) = IBSET(0,MARKGEN)
          DATAELM(NELDS) = burpElements_ELEMENT(burpElements_ELMES)
          ELMARK(NELMA) = burpElements_MARCON + burpElements_ELEMENT(burpElements_ELMES)
        ENDIF
      ENDIF

      !_______DECODE TD
      IF (CITRES(ITEMH) .EQ. 'TD') THEN
        IDXTD = -1
        DO I=1, NELDS
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTD )) IDXTD  = I
        end DO
        IF (IDXTD .NE. -1) THEN
          QDELETE = .FALSE.
          ADATA(1,ITEMH) = BDATA(IDXTD) - CONTT
        ENDIF
      ENDIF

      !_______DECODE TT2M
      IF (CITRES(ITEMT) .EQ. 'TT2M') THEN
        IDXTS = -1
        IDXTT = -1
        DO I=1, NELDS
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTS )) IDXTS  = I
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTT))  IDXTT  = I
          IF(DATAELM(I).EQ.DSIGNIF)         IDXSI  = I
        end DO
        IF (IDXSI .NE. -1) THEN
          IF (TBVALD(IDXSI,1,1) .EQ.0) IDXTS = IDXTT
        ENDIF
        IF (IDXTS .NE. -1) THEN
          QDELETE = .FALSE.
          ADATA(1,ITEMT) = TBVALD(IDXTS,1,1)*0.1 - CONTT
        ENDIF
        IF (IDXTT .NE. -1 .AND. CITRES(ITEMH) .EQ. 'HR') THEN
          QDELETE = .FALSE.
          ADATA(1,ITEMT) = TBVALD(IDXTT,1,1)*0.1 - CONTT
        ENDIF
      ENDIF

      !_____DECODE SEA-SURFACE TEMPERATURE
      IF (CITRES(ITEMT) .EQ. 'TM') THEN
        IDXTM = -1
        IDXANO = -1
        IDXTT = -1
        IDXSI = -1
        IDXZEN = -1
        IMXANO = -1
        IMXTM = -1
        DO I=1,NELDS
          IF(DATAELM(I).EQ. DESCTM)        IDXTM  = I
          IF(DATAELM(I).EQ. DESCANO)       IDXANO = I
          IF(DATAELM(I).EQ. burpElements_ELEMENT(burpElements_ELMTT)) IDXTT = I
          IF(DATAELM(I).EQ. DSIGNIF)       IDXSI  = I
          IF(DATAELM(I).EQ. DESZEN)        IDXZEN = I
        end DO
        IF (IDXSI .NE. -1) THEN
          IF ((IDTYP .EQ. 7 .OR. IDTYP .EQ. 8) .AND. TBVALD(IDXSI,1,1) .EQ. 0) IDXTM = IDXTT
        ENDIF
        IF(IDXTM .NE. -1) THEN
          QBLACKL = BTEST(GFLGS,BITBLAK)
          IF (.NOT. QBLACKL) THEN
            DO I = 1,NELMA
              IF(ELMARK(I).EQ. DESMKAN) IMXANO = I
              IF(ELMARK(I).EQ. DESMKTM) IMXTM = I
            end DO
            IF (IDXANO .NE. -1) THEN
              QDELETE = .FALSE.
              ADATA(1,ITEMT) = BDATA(IDXANO)
              IF (IDXZEN .NE. -1 .AND. ( CIDENT(1:4) .EQ. 'ATSR'    .OR. &
                                         CIDENT(1:7) .EQ. 'ENVISAT' .OR. &
                     (IDTYP .EQ. 8 .AND. CIDENT(1:2) .EQ. 'PD'))) THEN
                IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
                  !                   TYPE 21  ATSR - DAY
                  IDTYP = 21
                ELSE
                  !                   TYPE 22  ATSR - NIGHT
                  IDTYP = 22
                ENDIF
              ENDIF
              IF (IDXZEN .NE. -1 .AND. (CIDENT(1:4) .EQ. 'NOAA' .OR. &
                                        CIDENT(1:3) .EQ. 'MET')) THEN
                IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
                  !                   TYPE 23  MCSST - DAY
                  IDTYP = 23
                ELSE
                  !                   TYPE 24  MCSST - NIGHT
                  IDTYP = 24
                ENDIF
              ENDIF
              IF (CIDENT(1:4) .EQ. 'AMSR') THEN
                !                 TYPE 17  AMSR SST
                IDTYP = 17
              ENDIF
              IF (CIDENT(1:4) .EQ. 'TRMM') THEN
                !                 TYPE 20  TRMM SST
                IDTYP = 20
              ENDIF
              IF (CIDENT(1:4) .EQ. 'WSAT') THEN
                !                 TYPE 15  WSAT SST
                IDTYP = 15
              ENDIF
              IF (CIDENT(1:4) .EQ. 'MODI') THEN
                !                 TYPE 26  MODIS 4u
                IDTYP = 26
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF

      !_____DECODE SEA-SURFACE TEMPERATURE BIAS
      IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
        IDXANO = -1
        IDXTM = -1
        IMXANO = -1
        IMXTM = -1
        IDXZEN = -1
        DO I=1,NELDS
          IF(DATAELM(I).EQ. DESCTM)        IDXTM  = I
          IF(DATAELM(I).EQ. DESCANO)       IDXANO = I
          IF(DATAELM(I).EQ. burpElements_ELEMENT(burpElements_ELMTT)) IDXTT = I
          IF(DATAELM(I).EQ. DSIGNIF)       IDXSI  = I
          IF(DATAELM(I).EQ. DESZEN)        IDXZEN = I
        end DO
        IF ((IDTYP .EQ. 7 .OR. IDTYP .EQ. 8) .AND. TBVALD(IDXSI,1,1) .EQ. 0) IDXTM = IDXTT
        IF(IDXTM .NE. -1) THEN
          QBLACKL = BTEST(GFLGS,BITBLAK)
          IF (.NOT. QBLACKL) THEN
            DO I = 1,NELMA
              IF(ELMARK(I).EQ. DESMKAN) IMXANO = I
              IF(ELMARK(I).EQ. DESMKTM) IMXTM = I
            end DO
            IF (IDXANO .NE. -1) THEN
              QDELETE = .FALSE.
              ADATA(1,ITEMT) = BDATA(IDXANO)
              IF (IDXZEN .NE. -1 .AND. (CIDENT(1:4) .EQ. 'ATSR' .OR. (IDTYP .EQ. 8 .AND. CIDENT(1:2) .EQ. 'PD'))) THEN
                IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
                  !                   TYPE 21  ATSR - DAY
                  IDTYP = 21
                ELSE
                  !                   TYPE 22  ATSR - NIGHT
                  IDTYP = 22
                ENDIF
              ENDIF
              IF (IDXZEN .NE. -1 .AND. (CIDENT(1:4) .EQ. 'NOAA' .OR. CIDENT(1:3) .EQ. 'MET')) THEN
                IF (BDATA(IDXZEN) .LT. ZTHRESH) THEN
                  !                   TYPE 23  MCSST - DAY
                  IDTYP = 23
                ELSE
                  !                   TYPE 24  MCSST - NIGHT
                  IDTYP = 24
                ENDIF
              ENDIF
              IF (CIDENT(1:4) .EQ. 'AMSR') THEN
                !                 TYPE 17  AMSR SST
                IDTYP = 17
              ENDIF
              IF (CIDENT(1:4) .EQ. 'TRMM') THEN
                !                 TYPE 20  TRMM SST
                IDTYP = 20
              ENDIF
              IF (CIDENT(1:4) .EQ. 'WSAT') THEN
                !                 TYPE 15  WSAT SST
                IDTYP = 15
              ENDIF
              IF (CIDENT(1:4) .EQ. 'MODI') THEN
                !                 TYPE 26  MODIS 4u
                IDTYP = 26
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF

      !_____DECODE SEA-SURFACE SALINITY
      IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
        IDXANO = -1
        IMXANO = -1
        DO I=1,NELMA
          IF (ELMARK(I).EQ. DESMSSS) IDXANO = I
        end DO
        IF ( .not. BTEST(MARKER(IDXANO),8)) THEN
          DO I=1,NELDS
            IF(DATAELM(I).EQ. DESCSSSA) IDXANO = I
          end DO
          IF (IDXANO .NE. -1) THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMT) = BDATA(IDXANO) - SALOFF
          ENDIF
        ENDIF
      ENDIF

      !_____DECODE THE SNOW DEPTH
      IF (CITRES(ITEMH) .EQ. 'SD') THEN
        IDXSD = -1
        DO I=1, NELDS
          IF (DATAELM(I) .EQ. DESCSD) IDXSD = I
        end DO
        IF (IDXSD .NE. -1) THEN
          QDELETE = .FALSE.
          !___________DECODE PATCHY SNOW (DEPTH -0.02 METRES) AND
          !           A TRACE OF SNOW (DEPTH -0.01 METRES) AS 1CM OF SNOW
          IF (BDATA(IDXSD) .LT. -0.005)BDATA(IDXSD) = 0.01
          ADATA(1,ITEMH) = BDATA(IDXSD)*100.0
        ENDIF
      ENDIF

      !_____DECODE THE PRECIPITATION
      IF (CITRES(ITEMH) .EQ. 'PR') THEN
        IDXPR = -1
        IDXP12 = -1
        IDXPRT = -1
        DO I=1, NELDS
          IF (DATAELM(I) .EQ. DESCPR6) IDXPR = I
          IF (DATAELM(I) .EQ. DESCP12) IDXP12 = I
          IF (DATAELM(I) .EQ. DESCPRT) IDXPRT = I
        end DO
        IF (IDXPR .NE. -1) THEN
          QDELETE = .FALSE.
          ADATA(1,ITEMH) = BDATA(IDXPR)
        ELSE IF (IDXPRT .NE. -1) THEN
          !         CONVERT FROM PRECIP RATE (MM/S) TO 6 HOUR ACCUMULATION (MM)
          ADATA(1,ITEMH) = 6.*60.*60.*BDATA(IDXPRT)
          IF (IDXP12 .NE. -1) THEN
            IF (ADATA(1,ITEMH) .GT. BDATA(IDXP12))THEN
              WRITE(6,625)ADATA(1,ITEMH),BDATA(IDXP12)
625           FORMAT('6H PCPN COMPUTED FROM RAIN RATE > REPORTED 12H', &
                     ' PCPN. USING 12H PCPN. 6HPCPN=',F8.2,            &
                     ', 12HPCPN=',F8.2)
              QDELETE = .FALSE.
              ADATA(1,ITEMH) = BDATA(IDXP12)
            ENDIF
          ENDIF
        ENDIF
        IF (.NOT.(IDXPR .EQ. -1 .AND. IDXPRT .EQ. -1)) THEN
          !___________THE PRECIP DATA FROM BURP IS NOW IN UNITS OF MM.
          !           PRECISION OF SYNOPTIC PRECIPITATION MEASUREMENTS IS 0.1MM.
          !           TRACE PRECIP IS CODED AS -0.1MM.
          !           FOR TAKING LOGARITHMS OF PRECIP FIELD, ASSUME AN OFFSET IS
          !           APPLIED WITH A VALUE OF LPROFFS.
          !           A TRANSFORM IS THEREFORE APPLIED TO PRECIPITATION WITH THE
          !           FORM ALOG(PRECIP + OFFSET).
          !           AFTER ANALYSIS OF PRECIP. THE INVERSE TRANSFORM MUST BE
          !           APPLIED.
          !
          !           DO LOG TRANSFORM, ADDING OFFSET LPROFFS
          PRDATA = MAX(ADATA(1,ITEMH),0.0) + LPROFFS
          ADATA(1,ITEMH) = LOG(PRDATA)
        ENDIF
      ENDIF

      !_____DECODE STATION ELEVATION
      IF (CITRES(ITEMH) .EQ. 'DM') THEN
        ADATA(1,ITEMH) = 10.*LOG(REAL(ELEV))
        QDELETE = .FALSE.
        NELDS = NELDS + 1
        DATAELM(NELDS) = 7001
        BDATA(NELDS) = REAL(ELEV - 400)
        NELMA = NELMA + 1
        ELMARK(NELMA) = 207001
        MARKER(NELMA) = IBSET(0,MARKGEN)
      ENDIF

      !_____DECODE WIND SPEED AND MSL FOR SHIPS, BUOYS AND DRIFTERS
      IF (CITRES(ITEMH) .EQ. 'UV') THEN
        IF (IDTYP .NE. 5 .AND. IDTYP .NE. 7 .AND. IDTYP .NE. 8) THEN
          DO I=1, NELDS
            IF (DATAELM(I) .EQ. burpElements_ELEMENT(burpElements_ELMSVT)) IDXVT = I
            IF (DATAELM(I) .EQ. burpElements_ELEMENT(burpElements_ELMPN))  IDXPN = I
          end DO
          IF (IDXVT .NE. -1) THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMH) = TBVALD(IDXVT,1,1) * 0.1
          ENDIF
          IF (IDXPN .NE. -1) THEN
            QDELETE = .FALSE.
            ADATA(1,ITEMZ) = TBVALD(IDXPN,1,1) * 0.1
          ENDIF
        ENDIF
      ENDIF

      !_____DECODE TEMPERATURE, PRESSURE AND DEWPOINT TO COMPUTE
      !     RELATIVE HUMIDITY
      IF (CITRES(ITEMH) .EQ. 'HR') THEN
        QH2OANDICE = .FALSE.
        QPASSTT = .TRUE.
        IDXPS = -1
        IDXTS = -1
        IDXTD = -1
        DO I=1, NELDS
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTD )) IDXTD  = I
          IF(DATAELM(I).EQ.burpElements_ELEMENT(burpElements_ELMTS )) IDXTS  = I
          IF(DATAELM(I).EQ.DESCPS         ) IDXPS  = I
        end DO
        IF (IDXTD .NE. -1 .AND. IDXTS .NE. -1 .AND. IDXPS .NE. -1) THEN
          QDELETE = .FALSE.
          TMTD  = BDATA(IDXTS) - BDATA(IDXTD)
          ESOBS = TMTD
          ESOBS = MIN (30.0, ESOBS)
          ESOBS = MAX (00.0, ESOBS)
          lnps = 0.
          SPECIFIC = SESAHU(ESOBS,BDATA(IDXTS),BDATA(IDXPS),LNPS,0,QPASSTT,QH2OANDICE)
          HR = SHUAHR(SPECIFIC,BDATA(IDXTS),BDATA(IDXPS),LNPS,0,QPASSTT,QH2OANDICE)
          ADATA(1,ITEMH) = HR
          NELDS = NELDS + 1
          !___________burp unit for relative humidity is percent
          BDATA(NELDS) = HR*100.
          NELMA = NELMA + 1
          MARKER(NELMA) = IBSET(0,MARKGEN)
          DATAELM(NELDS) = DESCHR
          ELMARK(NELMA) = burpElements_MARCON + DESCHR
        ENDIF
      ENDIF
    ENDIF

    IITYP = IDTYP
    IF (IITYP.LT.1 .OR. IITYP.GT.MAXIDTP) IITYP = MAXIDTP

    !___SET INTERNAL O. A. FLAGS
    BFLAGS(1,1) = IITYP

    BFLAGS2 = 0
    DO IT = 1,sfcoa_ITEMS
      !_______SET INTERNAL OA FLAGS
      !       CHECK FOR OBJECTIVE BOGUS
      !       CHECK FOR MISSING DATA
      QOMITED = .FALSE.
      IF (ADATA(1,IT).LT.-999999.) THEN
        QOMITED = .TRUE.
        IF (CITRES(IT).NE.'YY') THEN
          COUNTR = 0
          DO LLL = 1,sfcoa_ITEMS
            IF (CITRES(LLL) .NE. 'YY') COUNTR = COUNTR + 1
          ENDDO
          IF (COUNTR .EQ. 1) THEN
            QDELETE = .TRUE.
            !              WRITE(6,600)CIDENT,CITRES(IT),ADATA(1,IT)
600         FORMAT('REJECTING REPORT FROM ',A9,' FOR ITEM:',A4,' DUE TO DATA=',F9.0)
          ENDIF
        ENDIF
      ENDIF
      IF (.NOT. QOMITED) THEN
        LSTREP(IITYP,IT,1) = LSTREP(IITYP,IT,1) + 1
      ELSE
        XFLAG = 0
        CALL MVBITS(BOMITED,0,7,XFLAG,7*MAX(0,(IT-2)))
        BFLAGS2 = IOR(XFLAG,BFLAGS2)
      ENDIF
    end DO
    BFLAGS(2,1) = BFLAGS2

605 FORMAT (' FLAG WORD ',10X,O20)
610 FORMAT(8X,5F10.2)
630 FORMAT(' SHIP REPORT ',A9,', WITH LAT=',F7.1,', AND LONG=',F7.1,' IS OVER LAND. NOT USED.')

  end subroutine sfcdeco

  !--------------------------------------------------------------------------
  ! sesahu (private)
  !--------------------------------------------------------------------------
  function sesahu(ES,TX,PX,LNPS,MODP,SWTT,SWPH) result(HUS)
    !
    !:Purpose: PASSAGE DE ES A HU
    !
    !Author
    !          N. Brunet  (Jan91)
    !
    !Revision 01 - N. Brunet (May 1994) - Improved iteration for tx=tv
    !
    !Object
    !          to calculate specific humidity from dew point
    !          depression, temperature and pressure.
    implicit none

    !Arguments:
    real, intent(in) :: ES ! dew point depression in degrees Celsius
    real, intent(in) :: TX ! temperature or virtual temperature in Kelvins
    real, intent(in) :: PX ! see MODP
    real, intent(in) :: LNPS ! see MODP
    INTEGER, intent(in) :: MODP ! pressure mode(SI units only):
                                !     =0; pressure level in PX
                                !     =1; sigma level in PX and PS(surface pressure) in LNPS
                                !     =2; sigma level in PX and logarithm of sigma level in LNPS
                                !     =3; all points of pressure in LNPS(NI,*) in Pascals
                                !     =4; sigma level in PX and logarithm of sigma level in
                                !         LNPS (in millibars unless using SI units)
                                !     =5; logarithm of pressure level in PX(in millibars unless using SI units)
    LOGICAL, intent(in) :: SWTT ! .TRUE. to pass TT for argument, .FALSE. to pass TV for argument
    LOGICAL, intent(in) :: SWPH ! .TRUE. to consider water and ice phase, .FALSE. to consider water phase only

    !Result:
    real :: HUS

    !Locals:
    REAL E, TD, TP, PN
    REAL TG, EPSIL
    INTEGER ITER, NITER

    !#include "modpr1.cdk90"
    IF(MODP.EQ.0)THEN
      PN = PX
    ELSE IF(MODP.EQ.1)THEN
      PN = PX * LNPS
    ELSE IF(MODP.EQ.2)THEN
      PN = EXP(PX + LNPS)
    ELSE IF(MODP.EQ.3)THEN
      PN = LNPS
    ELSE IF(MODP.EQ.4)THEN
      PN = EXP(PX + LNPS) * 100.
    ELSE IF(MODP.EQ.5)THEN
      PN = EXP(PX) * 100.
    ELSE
      call rti_abort('SESAHU: ***** MAUVAISE SPECIFICATION DE MODP ****  MODP = ' //str(MODP))
    END IF

    TP = TX
    TD = TP - ES
    IF(SWPH)THEN
      E = FOEW(TD)
    ELSE
      E = FOEWA(TD)
    END IF
    HUS = FOQFE(E,PN)
    TP = FOTTV(TX,HUS)

    IF(SWTT)THEN
      RETURN
    END IF

    NITER = 25
    EPSIL = 0.001
    TG = 0.5 * (TX + TP)

    DO ITER=1,NITER
      TD = TG - ES
      IF(SWPH)THEN
        E = FOEW(TD)
      ELSE
        E = FOEWA(TD)
      END IF
      HUS = FOQFE(E,PN)
      TP = FOTTV(TX,HUS)

      IF(ABS(TP-TG) .LT. EPSIL)THEN
        RETURN
      END IF
      ! TG = 0.5*(TP + TG)
    end DO

  end function sesahu

  !--------------------------------------------------------------------------
  ! shuahr (private)
  !--------------------------------------------------------------------------
  function shuahr(HU,TX,PX,LNPS,MODP,SWTT,SWPH) result(HR)
    !
    !:Purpose: to return relative humidity(fraction) calculated from
    !          specific humidity, temperature and pressure
    !
    implicit none

    !Arguments:
    real, intent(in) :: HU   ! specific humidity in kg/kg
    real, intent(in) :: TX   ! temperature or virtual temperature in Kelvins
    real, intent(in) :: PX   ! see MODP
    real, intent(in) :: LNPS ! see MODP
    integer, intent(in) :: MODP ! pressure mode(SI units only):
                                !     =0; pressure level in PX
                                !     =1; sigma level in PX and PS(surface pressure) in LNPS
                                !     =2; sigma level in PX and logarithm of sigma level in LNPS
                                !     =3; all points of pressure in LNPS(NI,*) in Pascals
                                !     =4; sigma level in PX and logarithm of sigma level in
                                !         LNPS (in millibars unless using SI units)
                                !     =5; logarithm of pressure level in PX(in millibars unless using SI units)
    logical, intent(in) :: SWTT ! .TRUE. to pass TT for argument, .FALSE. to pass TV for argument
    logical, intent(in) :: SWPH ! .TRUE. to consider water and ice phase, .FALSE. to consider water phase only

    !Results
    real :: HR

    !Locals:
    real :: PN, TP

    IF(MODP.EQ.0)THEN
      PN = PX
    ELSE IF(MODP.EQ.1)THEN
      PN = PX * LNPS
    ELSE IF(MODP.EQ.2)THEN
      PN = EXP(PX + LNPS)
    ELSE IF(MODP.EQ.3)THEN
      PN = LNPS
    ELSE IF(MODP.EQ.4)THEN
      PN = EXP(PX + LNPS) * 100.
    ELSE IF(MODP.EQ.5)THEN
      PN = EXP(PX) * 100.
    ELSE
      call rti_abort('SHUAHR: ***** MAUVAISE SPECIFICATION DE MODP ****  MODP = ' //str(MODP))
    END IF

    IF(SWTT)THEN
      TP = TX
    ELSE
      TP = FOTTV(TX,HU)
    END IF
    IF(SWPH)THEN
      HR = FOHR(HU,TP,PN)
    ELSE
      HR = FOHRA(HU,TP,PN)
    END IF

  end function shuahr

  !--------------------------------------------------------------------------
  ! FOEW (private)
  !--------------------------------------------------------------------------
  function FOEW(TTT)
    !
    !:Purpose: FONCTION DE TENSION DE VAPEUR SATURANTE (TETENS) - EW OU EI SELON TT
    !
    !   DEFINITION DES FONCTIONS THERMODYNAMIQUES DE BASE
    !   POUR LES CONSTANTES, UTILISER LE COMMON /CTESDYN/
    !     NOTE: TOUTES LES FONCTIONS TRAVAILLENT AVEC LES UNITES S.I.
    !           I.E. TTT EN DEG K, PRS EN PA, QQQ EN KG/KG
    !          *** N. BRUNET - MAI 90 ***
    !
    implicit none

    !Arguments:
    real, intent(in) :: TTT

    !Results
    real :: FOEW

    FOEW = 610.78*EXP( MIN(SIGN(17.269,TTT-TRPL),SIGN              &
           (21.875,TTT-TRPL))*ABS(TTT-TRPL)/(TTT-35.86+MAX(0.,SIGN &
           (28.2,TRPL-TTT))))

  end function FOEW

  !--------------------------------------------------------------------------
  ! FOQFE (private)
  !--------------------------------------------------------------------------
  function FOQFE(EEE,PRS)
    !
    !:Purpose: FONCTION CALCULANT HUM SP (QQQ) DE TENS. VAP (EEE) ET PRES (PRS)
    !
    !   DEFINITION DES FONCTIONS THERMODYNAMIQUES DE BASE
    !   POUR LES CONSTANTES, UTILISER LE COMMON /CTESDYN/
    !     NOTE: TOUTES LES FONCTIONS TRAVAILLENT AVEC LES UNITES S.I.
    !           I.E. TTT EN DEG K, PRS EN PA, QQQ EN KG/KG
    !          *** N. BRUNET - MAI 90 ***
    !
    implicit none

    !Arguments:
    real, intent(in) :: EEE
    real, intent(in) :: PRS

    !Results
    real :: FOQFE

    FOQFE = EPS1*EEE / (PRS-EPS2*EEE)

  end function FOQFE

  !--------------------------------------------------------------------------
  ! FOTTV (private)
  !--------------------------------------------------------------------------
  function FOTTV(TVI,QQQ)
    !
    !:Purpose: FONCTION CALCULANT TTT DE TEMP VIRT. (TVI) ET HUM SP (QQQ)
    !
    !   DEFINITION DES FONCTIONS THERMODYNAMIQUES DE BASE
    !   POUR LES CONSTANTES, UTILISER LE COMMON /CTESDYN/
    !     NOTE: TOUTES LES FONCTIONS TRAVAILLENT AVEC LES UNITES S.I.
    !           I.E. TTT EN DEG K, PRS EN PA, QQQ EN KG/KG
    !          *** N. BRUNET - MAI 90 ***
    !
    implicit none

    !Arguments:
    real, intent(in) :: TVI
    real, intent(in) :: QQQ

    !Results
    real :: FOTTV

    FOTTV = TVI / (1.0 + DELTA*QQQ)

  end function FOTTV

  !--------------------------------------------------------------------------
  ! FOEWA (private)
  !--------------------------------------------------------------------------
  function FOEWA(TTT)
    !
    !:Purpose: LES 5 FONCTIONS SUIVANTES SONT VALIDES DANS LE CONTEXTE OU ON
    !          NE DESIRE PAS TENIR COMPTE DE LA PHASE GLACE DANS LES CALCULS
    !          DE SATURATION.
    !          FONCTION DE VAPEUR SATURANTE (TETENS)
    !
    !   DEFINITION DES FONCTIONS THERMODYNAMIQUES DE BASE
    !   POUR LES CONSTANTES, UTILISER LE COMMON /CTESDYN/
    !     NOTE: TOUTES LES FONCTIONS TRAVAILLENT AVEC LES UNITES S.I.
    !           I.E. TTT EN DEG K, PRS EN PA, QQQ EN KG/KG
    !          *** N. BRUNET - MAI 90 ***
    !
    implicit none

    !Arguments:
    real, intent(in) :: TTT

    !Results
    real :: FOEWA

    FOEWA = 610.78*EXP(17.269*(TTT-TRPL)/(TTT-35.86))

  end function FOEWA

  !--------------------------------------------------------------------------
  ! FOHR (private)
  !--------------------------------------------------------------------------
  function FOHR(QQQ,TTT,PRS)
    !
    !:Purpose: FONCTION CALCULANT HUM REL DE HUM SP (QQQ), TEMP (TTT) ET PRES (PRS)
    !           HR = E/ESAT
    !
    !   DEFINITION DES FONCTIONS THERMODYNAMIQUES DE BASE
    !   POUR LES CONSTANTES, UTILISER LE COMMON /CTESDYN/
    !     NOTE: TOUTES LES FONCTIONS TRAVAILLENT AVEC LES UNITES S.I.
    !           I.E. TTT EN DEG K, PRS EN PA, QQQ EN KG/KG
    !          *** N. BRUNET - MAI 90 ***
    !
    implicit none

    !Arguments:
    real, intent(in) :: QQQ
    real, intent(in) :: TTT
    real, intent(in) :: PRS

    !Results
    real :: FOHR

    FOHR = FOEFQ(QQQ,PRS) / FOEW(TTT)

  end function FOHR

  !--------------------------------------------------------------------------
  ! FOHRA (private)
  !--------------------------------------------------------------------------
  function FOHRA(QQQ,TTT,PRS)
    !
    !:Purpose: FONCTION CALCULANT L'HUMIDITE RELATIVE
    !
    !   DEFINITION DES FONCTIONS THERMODYNAMIQUES DE BASE
    !   POUR LES CONSTANTES, UTILISER LE COMMON /CTESDYN/
    !     NOTE: TOUTES LES FONCTIONS TRAVAILLENT AVEC LES UNITES S.I.
    !           I.E. TTT EN DEG K, PRS EN PA, QQQ EN KG/KG
    !          *** N. BRUNET - MAI 90 ***
    !
    implicit none

    !Arguments:
    real, intent(in) :: QQQ
    real, intent(in) :: TTT
    real, intent(in) :: PRS

    !Results
    real :: FOHRA

    FOHRA = FOEFQ(QQQ,PRS)/FOEWA(TTT)

  end function FOHRA

  !--------------------------------------------------------------------------
  ! FOEFQ (private)
  !--------------------------------------------------------------------------
  function FOEFQ(QQQ,PRS)
    !
    !:Purpose: FONCTION CALCULANT TENSION VAP (EEE) FN DE HUM SP (QQQ) ET PRS
    !
    implicit none

    !Arguments:
    real, intent(in) :: QQQ
    real, intent(in) :: PRS

    !Results
    real :: FOEFQ

    FOEFQ = (QQQ*PRS) / (EPS1 + EPS2*QQQ)

  end function FOEFQ

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Results
!
!  end function

  !--------------------------------------------------------------------------
  ! pacstn (private)
  !--------------------------------------------------------------------------
  subroutine pacstn(BOBS,BCOORD,ADATA,BFLAGS,OBSERR,IPOSIT,NREPTOT,DLT,DLO, &
                    HR,LEV1,LEV2,LATTROP,ELEV,NUMREP)
    !
    !:Purpose:
    !
    !AUTEUR   - C. CHARETTE  RPN NOV 91
    !
    !REVISED: B. BRASNETT MAY 1997
    !         STORE STATION ELEVATION IN BCOORD(1,5)
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: HR ! HEURE D OBSERVATION DU RAPPORT
    integer, intent(in) :: IPOSIT ! INDEX DU RAPPORT A COMPACTER
    integer, intent(in) :: LATTROP ! SERT POUR DETERMINER LES MARQUEURS ASSOCIES AUX STATIONS DANS LA REGION TROPICALE.
    integer, intent(in) :: LEV1 ! NUMERO DU NIVEAU INFERIEUR
    integer, intent(in) :: LEV2 ! NUMERO DU NIVEAU SUPERIEUR
    integer, intent(in) :: NREPTOT ! NUMRERO DU RAPPORT A COMPACTER
    integer, intent(in) :: NUMREP ! MAXIMUM NUMBER OF REPORTS PERMISSIBLE
    integer, intent(in) :: ELEV !
    INTEGER, intent(out) :: BCOORD(3,5,NREPTOT) ! TABLEAU CONTENANT LES COORDONNEES COMPACTEES
    integer, intent(out) :: BOBS(12,NUMREP) !TABLEAU CONTENANT LES DONNEES COMPACTEES
    integer, intent(in) :: BFLAGS(2,MAXLEV) ! CHAMP D'INDICATEURS
    REAL,    intent(in) :: ADATA(MAXLEV,sfcoa_ITEMS)
    REAL,    intent(in) :: OBSERR(MAXLEV,sfcoa_ITEMS)
    real,    intent(in) :: DLO ! LONGITUDE DU RAPPORT
    real,    intent(in) :: DLT ! LATITUDE DU RAPPORT

    !Locals:
    INTEGER K0,K1
    real :: longitude

    BCOORD(1,1,NREPTOT) = IPOSIT

    !_____COMPUTE  X,Y COORDINATE FROM LAT LON
    !     CHECK VALUE OF LAT LON
    IF (DLO .LT. 0.) then
      longitude = DLO+360.
    else
      longitude = DLO
    end IF

    K0 = NINT(10000. * (DLT+90.))
    K1 = NINT(10000. * longitude)

    BCOORD(1,2,NREPTOT) = K0
    BCOORD(1,3,NREPTOT) = K1
    BCOORD(1,4,NREPTOT) = HR
    BCOORD(1,5,NREPTOT) = ELEV - 400
    BCOORD(2,1,NREPTOT) = LEV1
    BCOORD(3,1,NREPTOT) = LEV2

    !_____METTRE L'INDICATEUR APPROPRIE POUR LES STATIONS
    !     DANS LES TROPIQUES CET INDICATEUR VA SERVIR POUR TRANSFORMER
    !     LES COMPOSANTES DANS STNGTHR.
    !
    !     METTRE UN INDICATEUR DANS BCOORD POUR LES STATIONS
    !     SITUEE DANS LA ZONE TROPICALE. IL VA SERVIR DANS
    !     'STNGTHR' POUR FAIRE LA ROTATION DES COMPOSANTES
    !     DU VENT LORSQU'UNE STATION SERT DE VOISIN POUR
    !     L'ANALYSE A UN POINT DANS L'HEM OPPOSEE.
    !
    BCOORD(2,2,NREPTOT) = 0
    BCOORD(3,2,NREPTOT) = 0
    IF(DLT.GE.-REAL(LATTROP) .AND. DLT.LT.-0.0001) THEN
      BCOORD(2,2,NREPTOT) = 1
    ELSEIF(DLT.GE.-0.0001 .AND. DLT.LE.REAL(LATTROP)) THEN
      BCOORD(3,2,NREPTOT) = 1
    ENDIF

    CALL PACDATA(BOBS(1,IPOSIT),ADATA,BFLAGS,OBSERR,sfcoa_ITEMS,LEV1,LEV2,MAXLEV,NUMREP)

  end subroutine pacstn

  !--------------------------------------------------------------------------
  ! pacdata (private)
  !--------------------------------------------------------------------------
  subroutine pacdata(BOBS,ADATA,BFLAGS,OBSERR,ITEMS,LEV1,LEV2,MAXLEV,NUMREP)
    !
    !:Purpose:
    !
    !AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
    !
    !REVISION 001 - C. THIBEAULT OCT. 86
    !               CORRECTION D'UNE ERREUR DE TRONCATURE
    !               LORS DE LA COMPACTION
    !

    implicit none

    !Arguments:
    integer, intent(in) :: ITEMS ! NOMBRE D'ITEMS
    integer, intent(in) :: LEV1 ! PREMIER NIVEAU OBSERVE
    integer, intent(in) :: LEV2 ! DERNIER NIVEAU OBSERVE
    integer, intent(in) :: MAXLEV ! NOMBRE MAXIMUM DE NIVEAUX
    integer, intent(in) :: NUMREP ! MAXIMUM NUMBER OF REPORTS PERMISSIBLE
    integer, intent(in) :: BFLAGS(2,MAXLEV) ! CHAMP D'INDICATEURS
    integer, intent(out) :: BOBS(12,NUMREP) ! CHAMP A COMPACTER/DE-COMPACTER
    real,    intent(in) :: ADATA(MAXLEV,ITEMS) ! CHAMP DE DONNEES
    real,    intent(in) :: OBSERR(MAXLEV,ITEMS) ! CHAMP D'ERREURS D'OBSERVATION (DANS LE CAS OFFLEV, HAUTEUR D'OBSERVATION EN MB)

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

    !Constants:
    ! Correction par Andre Plante juillet 2015 pour floating invalid cause par NINT d'un reel trop grand
    !    Le plus grand entier a 32 bits est 2**31 - 1 = 2147483647
    !    On utilise donc 1.0E+09
    real, parameter :: maxval = 1.0E+09

    !Locals:
    INTEGER L,LV1,LV2,IW1,IW2,IW3

    !_____COMPACTER LES DONNEES

    LV1 = LEV1
    LV2 = LEV2
    IF (LV1 .EQ. 0) LV1 = LEV2
    IF (LV2 .EQ. 0) LV2 = LEV1
    IF ((LEV2+LEV1) .EQ. 0) THEN
      WRITE(6,*)'PACDATA - LEV1, LEV2 = 0.... IMPOSSIBLE '
      RETURN
    ENDIF
    !
    DO L=LV1,LV2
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
    end DO

  end subroutine pacdata

  !--------------------------------------------------------------------------
  ! intemod (private)
  !--------------------------------------------------------------------------
  subroutine intemod(EMOD,N,FLD,NI,NJ,BMIN,BCOORD,  &
                     CGRTP,IG1,IG2,IG3,IG4,IUFAC)
    !
    !:Purpose:
    !
    !AUTEUR   - C. CHARETTE  C. THIBEAULT  FEV 90
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !               CORRECTIONS DES BUG SUR BSLICE ET DE LA DECLARATION DE B
    !REVISION 002 - R. HOGUE  MAI 92
    !               CORRECTIONS CAS REGIONAL:
    !                  - MODIF. DU TEST QUI VERIFIE SI INTERPOLATION EST
    !                    NECESSAIRE
    !                  - LA VARIABLE FLD EST DEFINIE REAL AU LIEU D'INTEGER
    !                  - DANS LE CAS SANS INTERP. EMOD = FLD * FLD
    use bitFlags_mod
    implicit none

    !Arguments:
    INTEGER, intent(in) :: IG1 ! DESCRIPTEUR DE LA GRILLE DU CHAMP A INTERPOLER
    integer, intent(in) :: IG2 ! DESCRIPTEUR DE LA GRILLE DU CHAMP A INTERPOLER
    integer, intent(in) :: IG3 ! DESCRIPTEUR DE LA GRILLE DU CHAMP A INTERPOLER
    integer, intent(in) :: IG4 ! DESCRIPTEUR DE LA GRILLE DU CHAMP A INTERPOLER
    integer, intent(in) :: IUFAC ! FICHIER QUI SERT A L INTERPOLATION
    integer, intent(in) :: N ! NOMBRE DE POINTS CIBLES
    integer, intent(in) :: NI ! DIMENSION DE LA GRILLE
    integer, intent(in) :: NJ ! DIMENSION DE LA GRILLE
    INTEGER, intent(in) :: BCOORD(3,5,*) ! DESCRIPTEURS DES STATIONS (UTILISE QUAND L'APPEL PROVIENT DE OAFYL)
    INTEGER, intent(in) :: BMIN(3,3,*) ! DESCRIPTEUR DE LA GRILLE MINEURE (UTILISE QUAND L'APPEL PROVIENT DE OAHOR) AUTREMENT BMIN(1,1) = 99999
    REAL,    intent(in) :: FLD(NI,NJ) ! FACTEUR D'AMPLIFICATION DE L'ERREUR DE PREVISION SUR LA GRILLE
    REAL,    intent(out) :: EMOD(N) ! FACTEUR D'AMPLIFICATION DE L'ERREUR DE PREVISION INTERPOLE AUX POINTS CIBLES
    CHARACTER(len=1), intent(in) :: CGRTP ! DESCRIPTEUR DE LA GRILLE DU CHAMP A INTERPOLER

    !
    ! NOEMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    ! NOEMAJ(1,1,2,1)   LNKN2
    ! NOEMAJ(1,1,2,2)   LNKN1
    ! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3,1)   LNKS2
    ! NOEMAJ(1,1,3,2)   LNKS1
    ! NOEMAJ(1,1,3,3)   Y COORD * 10. + 500000.
    !
    !  IN NEW WORD NOEMAJ(1,1,1,3), BIT PATTERN IS
    !
    !                 N. HEM.
    !   BIT 0 <-  NOEMAJ(1,1,2) BIT 32
    !   BIT 1 <-  NOEMAJ(1,1,2) BIT 33
    !                 S. HEM.
    !   BIT 2 <-  NOEMAJ(1,1,3) BIT 32
    !   BIT 3 <-  NOEMAJ(1,1,3) BIT 33
    !
    !
    ! NEW LAYOUT OF (BCOORD(3,5,N),N=1,NREP) (STATIONS)
    !
    ! BCOORD(1,1,1)   POSITION NUMBER
    ! BCOORD(1,2,1)   (LATITUDE + 90.) * 10000.
    ! BCOORD(1,3,1)   LONGITUDE * 10000.
    ! BCOORD(1,4,1)   HOUR OF OBSERVATION
    ! BCOORD(1,5,1)   ELEVATION (M)
    !
    ! BCOORD(2,1,1)   STARTING LEVEL
    ! BCOORD(2,2,1)   -20<= LAT < 0
    ! BCOORD(2,3,1)   LNKN1
    ! BCOORD(2,4,1)   YN COORD * 10. + 500000.
    ! BCOORD(2,5,1)   XN COORD * 10. + 500000.
    !
    ! BCOORD(3,1,1)   ENDING LEVEL
    ! BCOORD(3,2,1)   0<= LAT =< 20
    ! BCOORD(3,3,1)   LNKS1
    ! BCOORD(3,4,1)   YS COORD * 10. + 500000.
    ! BCOORD(3,5,1)   XS COORD * 10. + 500000.
    !
    !
    !
    ! NOEMIN(1,1,1)   NODE NUMBER
    ! NOEMIN(1,2,1)   (LATITUDE+90.) * 10000.
    ! NOEMIN(1,3,1)   LONGITUDE * 10000.
    !
    ! NOEMIN(2,1,1)   LNKN2
    ! NOEMIN(2,2,1)   YN COORD * 10. + 500000.
    ! NOEMIN(2,3,1)   XN COORD * 10. + 500000.
    !
    ! NOEMIN(3,1,1)   LNKS2
    ! NOEMIN(3,2,1)   YS COORD * 10. + 500000.
    ! NOEMIN(3,3,1)   XS COORD * 10. + 500000.
    !

    !Externals:
    integer, external :: EZQKDEF,EZSETOPT,GDLLSVAL

    !Locals:
    INTEGER I,J,LAT,LON,IER,GDGEM,RDCDDIM
    REAL, allocatable :: XLAT(:),XLON(:),TAR(:)
    LOGICAL QMIN,QSTN

    !_____ON DOIT GARDER L EQUIVALENT ENTIER DU TYPE DE GRILLE POUR
    !     LES ROUTINES SCINT1 ET SCINT2 DANS RMNLIB. CES DEUX ROUTINES
    !     NE SERONT PAS DISPONIBLES SUR UNIX.

    QMIN = .FALSE.
    QSTN = .FALSE.
    IF (BMIN(1,1,1)   .NE. 99999) QMIN = .TRUE.
    IF (BCOORD(1,1,1) .NE. 99999) QSTN = .TRUE.

    IF (QMIN) THEN
      IF (NI*NJ .EQ. N) THEN
        WRITE(6,*)'INTERPOLATION DU FACTEUR FD EST NON REQUISE'
        DO J=1,NJ
          DO I=1,NI
            EMOD(I+(J-1)*NI) = FLD(I,J)*FLD(I,J)
          end DO
        end DO
      ELSE
        RDCDDIM = (NI-1)*NJ
        IF (CGRTP .EQ. 'B' .AND. RDCDDIM .EQ. N) THEN
          DO J=1,NJ
            DO I=1,NI-1
              EMOD(I+(J-1)*(NI-1)) = FLD(I,J)*FLD(I,J)
            end DO
          end DO
        ELSE
          IF (N .GT. 0) THEN
            allocate(XLAT(N))
            allocate(XLON(N))
            allocate(TAR(N))
          ENDIF
          DO I=1, N
            LAT   = BMIN(1,2,I)
            LON   = BMIN(1,3,I)
            XLAT(I)  = 0.0001 * LAT - 90.
            XLON(I)  = LON * 0.0001
          end DO

          !_________DEFINE INPUT GRID
          GDGEM = EZQKDEF(NI,NJ,CGRTP,IG1,IG2,IG3,IG4,IUFAC)
          IER = EZSETOPT('INTERP_DEGREE','LINEAR')
          IF (N .GT. 0) THEN
            IER = GDLLSVAL(GDGEM,TAR,FLD,XLAT,XLON,N)
            DO I=1, N
              EMOD(I) = TAR(I)*TAR(I)
            end DO
          ENDIF
          IF (N .GT. 0) THEN
            deallocate(XLAT)
            deallocate(XLON)
            deallocate(TAR)
          ENDIF
        ENDIF
      ENDIF
    ENDIF

    IF (QSTN) THEN
      IF (N .GT. 0) THEN
        allocate(XLAT(N))
        allocate(XLON(N))
        allocate(TAR(N))
      ENDIF
      DO I=1, N
        XLAT(I) = 0.01*real(BCOORD(1,2,I)/100 - 9000)
        XLON(I) = 0.01*real(BCOORD(1,3,I)/100)
      end DO

      !_________DEFINE INPUT GRID
      GDGEM = EZQKDEF(NI,NJ,CGRTP,IG1,IG2,IG3,IG4,IUFAC)
      IER = EZSETOPT('INTERP_DEGREE','LINEAR')
      IF (N .GT. 0) THEN
        IER = GDLLSVAL(GDGEM,TAR,FLD,XLAT,XLON,N)
        DO I=1, N
          EMOD(I) = TAR(I)*TAR(I)
        end DO
      ENDIF
      IF (N .GT. 0) THEN
        deallocate(XLAT)
        deallocate(XLON)
        deallocate(TAR)
      ENDIF
    ENDIF

  end subroutine intemod

  !--------------------------------------------------------------------------
  ! rsfcres (private)
  !--------------------------------------------------------------------------
  subroutine rsfcres(BRES,BCOORD,IUTRL,NUMREP,NREPTOT,QNOTRL, &
                     ADATA,BFLAGS,OBSERR,DGRW,CITRES)
    !
    !:Purpose: FOR A SURFACE ANALYSIS (REGIONAL CASE)
    !          COMPUTES RESIDUALS FOR ALL STATIONS AND ITEMS
    !
    !AUTHOR   - B. Brasnett  Oct. 2001 (Based on routine reside)
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: IUTRL ! FILE UNIT NO. FOR THE TRIAL FIELD
    integer, intent(in) :: NUMREP ! MAXIMUM NUMBER OF REPORTS PERMISSIBLE
    integer, intent(in) :: NREPTOT !
    INTEGER, intent(in) :: BCOORD(3,5,NREPTOT) ! VARIOUS INFO. ON STATIONS (LAT-LON-X-Y-LINK)
    integer, intent(out) :: BRES(12,NUMREP) ! PACKED OBSERVATIONS (SEE PACDATA FOR DESCRIPTION)
    real,    intent(out) :: ADATA(MAXLEV,sfcoa_ITEMS)
    real,    intent(out) :: OBSERR(MAXLEV,sfcoa_ITEMS)
    integer, intent(out) :: BFLAGS(2,MAXLEV)
    LOGICAL, intent(out) :: QNOTRL !
    real,    intent(in) :: DGRW ! ORIENTATION DE LA GRILLE MAJEURE PS
    CHARACTER(len=4), intent(in) :: CITRES(sfcoa_ITEMS) ! NOM DES ITEMS A CONSIDER (CAR *2)

    !Externals:
    integer, external :: FSTINF,FSTPRM,FSTLIR,FSTOPI
    integer, external :: EZQKDEF,EZSETOPT,GDLLSVAL,GDLLWDVAL

    !***********************************************************************
    !
    ! DESCRIPTION OF INTERNAL O.A. FLAG SYSTEM
    !
    !***********************************************************************
    !
    ! INTEGER VARIABLE   -    IDTYP
    !
    ! VALUE         MEANING
    !
    ! 0             NOTHING
    ! 1             LAND RAWINSONDE
    ! 2             SHIP RAWINSONDE
    ! 3             LAND PIBAL
    ! 4             SHIP PIBAL
    ! 5             LAND SURFACE
    ! 6             SHIP SURFACE
    ! 7             SATELLITE VTPR
    ! 8             SATELLITE WIND
    ! 9             AIREP
    ! 10            ANALYSIS BOGUS
    ! 11            REPAIR BOGUS
    ! 12            BUOY
    ! 13            DRIFTING BUOY
    ! 14            DROP SONDE
    ! 15            SUPER AIREPS
    ! 16            SUPER LAND SURFACE
    ! 17            AMSR-E SST
    ! 18            BATHY
    ! 19            AMDARS/ACARS
    ! 20            CONSTANT LEVEL BALLOONS
    ! 21            ATSR - DAY
    ! 22            ATSR - NIGHT
    ! 23            MCSST - DAY
    ! 24            MCSST - NIGHT
    ! 25            TESAC
    ! 26-63         FOR FUTURE USE
    ! 63            BAD FLAG
    !
    !***********************************************************************

    !Constants:
    real, parameter :: XMISS = -1000000.
    real, parameter :: XMISST = -4999.

    !Locals:
    INTEGER IDTYP,INITPT
    INTEGER IT,LEV,L1,LL1,L2,LL2
    REAL    DGTORD,THETA,UUTRL,VVTRL
    INTEGER IER,IREC,IP2,IP3,LEVEL,DATYP,NBITS,NIX,NJX,NKX,IREC2
    INTEGER IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3
    INTEGER STIME,SVALID,NPAS,DIM,NI,NJ,NK,ISTN,GDGEM
    CHARACTER(len=1) :: CGRTYP,CTYP
    CHARACTER(len=4) :: CNOM
    CHARACTER(len=12) :: CETIK
    REAL, allocatable :: XLATT(:),XLONT(:),TAR(:),ZGEM(:),TAR2(:),ZGEM2(:)

    IER = FSTOPI('MSGLVL',2,0)

    IF (NREPTOT .GT. 0) THEN
      allocate(XLATT(NREPTOT))
      allocate(XLONT(NREPTOT))
      allocate(TAR(NREPTOT))
      allocate(TAR2(NREPTOT))
    ENDIF

    !_____STORE COORDINATES OF TARGET POINTS IN VECTORS XLATT, XLONT
    DO ISTN = 1,NREPTOT
      XLATT(ISTN) = 0.01*real(BCOORD(1,2,ISTN)/100 - 9000)
      XLONT(ISTN) = 0.01*real(BCOORD(1,3,ISTN)/100)
    end DO

    LEV = 1

    !_____LOOP OVER ALL ITEMS  (PRESENTLY U,V,Z,T,HU)
    !     PROCESS U AND V TOGETHER
    QNOTRL = .FALSE.
    DO IT=3,sfcoa_ITEMS
      IF (CITRES(IT) .NE. 'YY') THEN
        IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CITRES(IT))
        IF (IREC .LT. 0) THEN

          !_______FILE EMPTY, ABORT
          !
          WRITE (6,610)CITRES(IT),IUTRL
610       FORMAT('FIELD ',A4,' NOT FOUND ON UNIT NUMBER',I6)
          QNOTRL = .TRUE.
        ELSE
          IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP, &
                       LEVEL,IP2,IP3,CTYP,CNOM,CETIK,CGRTYP,IG1,IG2,   &
                       IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
          DIM = NIX*NJX
          allocate(ZGEM(DIM))
          IER = FSTLIR(ZGEM,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,CNOM)

          !_________DEFINE INPUT GRID
          GDGEM = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUTRL)
          IER = EZSETOPT('INTERP_DEGREE','LINEAR')
          IF (NREPTOT .GT. 0) THEN
            IER = GDLLSVAL(GDGEM,TAR,ZGEM,XLATT,XLONT,NREPTOT)
          ENDIF
          DO ISTN = 1,NREPTOT
            L1 = BCOORD(2,1,ISTN)
            L2 = BCOORD(3,1,ISTN)
            INITPT = BCOORD(1,1,ISTN)

            LL1 = L1
            LL2 = L2

            !           1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
            !              ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
            !
            !           2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
            !              ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
            !
            IF (LL1 .EQ. 0) THEN
              LL1 = L2-1
              LL2 = LL1
            ENDIF
            IF (LL2 .EQ. 0) THEN
              LL2 = LL1
            ENDIF

            IF (LEV .GE. LL1 .AND. LEV .LE. LL2) THEN

              !_____________UNPACK OBSERVATION
              CALL UNPDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR, &
                           sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)

              IDTYP = IBITS(BFLAGS(1,LEV),0,6)
              IF ( IDTYP.LT.1 .OR. IDTYP.GT.MAXIDTP.OR.ADATA(LEV,IT).LT.XMISST) THEN
                ADATA(LEV,IT)  = XMISS
                OBSERR(LEV,IT) = 0.0
              ELSE
                ADATA(LEV,IT) = ADATA(LEV,IT) - TAR(ISTN)

                !_______________FOR SST ANALYSIS, SET OBSERVATIONAL ERROR
                IF (CITRES(ITEMT) .EQ. 'TM') THEN
                  IF (IDTYP .EQ. 6) OBSERR(LEV,IT) = 0.64
                  IF (IDTYP .EQ. 7) OBSERR(LEV,IT) = 6.0
                  IF (IDTYP .EQ. 8) OBSERR(LEV,IT) = 0.8
                  IF (IDTYP .EQ. 10) OBSERR(LEV,IT) = 1.0
                  IF (IDTYP .EQ. 11) OBSERR(LEV,IT) = 1.0
                  !                   TYPE 12 - BUOY
                  IF (IDTYP .EQ. 12) OBSERR(LEV,IT) = 0.49
                  !                   TYPE 13 - DRIFTER
                  IF (IDTYP .EQ. 13) OBSERR(LEV,IT) = 0.36
                  !                   TYPE 15 - WSAT
                  IF (IDTYP .EQ. 15) OBSERR(LEV,IT) = 0.8
                  !                   TYPE 17 - AMSR
                  IF (IDTYP .EQ. 17) OBSERR(LEV,IT) = 0.8
                  !                   TYPE 18 - BATHY
                  IF (IDTYP .EQ. 18) OBSERR(LEV,IT) = 0.09
                  !                   TYPE 20 - TRMM
                  IF (IDTYP .EQ. 20) OBSERR(LEV,IT) = 1.21
                  !                   TYPE 21 - ATSR - DAY
                  IF (IDTYP .EQ. 21) OBSERR(LEV,IT) = 0.8
                  !                   TYPE 22 - ATSR - NIGHT
                  IF (IDTYP .EQ. 22) OBSERR(LEV,IT) = 0.16
                  !                   TYPE 23 - MCSST - DAY
                  IF (IDTYP .EQ. 23) OBSERR(LEV,IT) = 1.0
                  !                   TYPE 24 - MCSST - NIGHT
                  IF (IDTYP .EQ. 24) OBSERR(LEV,IT) = 0.64
                ENDIF

                !_______________FOR PRECIPITATION ANALYSIS, SET OBSERVATIONAL ERROR
                IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'PR') THEN
                  !___________________SPECIFY THE OBSERVATIONAL ERROR VARIANCE
                  OBSERR(LEV,IT) = 0.02
                  !jfm
                  !                    OBSERR(LEV,IT) = 0.60*0.60
                  !jfm
                ENDIF
                IF (CITRES(IT) .EQ. 'PN') THEN
                  IF(TAR(ISTN) .LT. 1000.                           &
                       .AND. ADATA(LEV,ITEMZ) .LT. 0.0              &
                       .AND. (IDTYP .EQ.  5 .OR. IDTYP .EQ.  6 .OR. &
                       IDTYP .EQ. 12 .OR. IDTYP .EQ. 13))     &
                       BFLAGS(1,LEV) = IBSET(BFLAGS(1,LEV),9)
                ENDIF
                IF (CITRES(ITEMZ) .EQ. 'PN' .OR. CITRES(ITEMT) .EQ. 'TS' .OR. &
                     CITRES(ITEMT) .EQ. 'TT2M') THEN
                  IF (IT .EQ. ITEMH) THEN
                    IF (CITRES(ITEMH) .EQ. 'TD') THEN
                      OBSERR(LEV,IT) = 4.0
                    ELSE
                      OBSERR(LEV,IT) = 4.50
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF

              !_____________PACK RESIDUALS AND ASSOCIATED OBSERVATION ERRORS
              !             AND FLAGS
              IF (CITRES(IT) .EQ. 'PN')   OBSERR(LEV,IT) = 0.5
              IF (CITRES(IT) .EQ. 'UV')   OBSERR(LEV,IT) = 2.75
              IF (CITRES(IT) .EQ. 'SD')   OBSERR(LEV,IT) = 6.0
              IF (CITRES(IT) .EQ. 'DM')   OBSERR(LEV,IT) = 1.0
              IF (CITRES(IT) .EQ. 'TS')   OBSERR(LEV,IT) = 2.25
              IF (CITRES(IT) .EQ. 'TT2M') OBSERR(LEV,IT) = 2.25
              IF (CITRES(IT) .EQ. 'HR')   OBSERR(LEV,IT) = 0.01

              CALL PACDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)
            ENDIF
          end DO
          deallocate(ZGEM)
        ENDIF
      ENDIF

      !_______NEXT ITEM
    end DO

    !_____now do winds if required
    IF (CITRES(1) .EQ. 'UU') THEN
      IREC = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','UU')
      IREC2 = FSTINF(IUTRL,NI,NJ,NK,-1,' ',-1,-1,-1,' ','VV')
      IF (IREC .LT. 0 .OR. IREC2 .LT. 0) THEN
        !_______FILE EMPTY, ABORT
        WRITE (6,620)IUTRL
620     FORMAT('UU AND VV FIELDS NOT FOUND ON UNIT NUMBER',I6)
        QNOTRL = .TRUE.
      ELSE
        DGTORD = ACOS(-1.)/180.
        IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP, &
                     LEVEL,IP2,IP3,CTYP,CNOM,CETIK,CGRTYP,IG1,IG2,   &
                     IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        DIM = NIX*NJX
        allocate(ZGEM(DIM))
        allocate(ZGEM2(DIM))
        IER = FSTLIR(ZGEM2,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,'VV')
        IER = FSTLIR(ZGEM,IUTRL,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,'UU')
        GDGEM = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUTRL)
        IER = EZSETOPT('INTERP_DEGREE','LINEAR')

        !_________interpolate u and v components as a vector and convert
        !         to meteorological speed and direction
        ier = gdllwdval(gdgem,tar,tar2,zgem,zgem2,xlatt,xlont,nreptot)
        DO ISTN = 1,NREPTOT
          L1 = BCOORD(2,1,ISTN)
          L2 = BCOORD(3,1,ISTN)
          INITPT = BCOORD(1,1,ISTN)

          LL1 = L1
          LL2 = L2

          !           1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
          !              ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
          !
          !           2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
          !              ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
          IF (LL1 .EQ. 0) THEN
            LL1 = L2-1
            LL2 = LL1
          ENDIF
          IF (LL2 .EQ. 0) THEN
            LL2 = LL1
          ENDIF

          IF (LEV .GE. LL1 .AND. LEV .LE. LL2) THEN
            !_______________UNPACK OBSERVATION
            CALL UNPDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)

            IDTYP = IBITS(BFLAGS(1,LEV),0,6)
            IF ( IDTYP.LT.1 .OR. IDTYP.GT.MAXIDTP.OR.ADATA(LEV,2).LT.XMISST) THEN
              ADATA(LEV,2)  = XMISS
              OBSERR(LEV,2) = 0.0
              ADATA(LEV,1)  = XMISS
              OBSERR(LEV,1) = 0.0
            ELSE
              IF (XLATT(ISTN) .GE. -0.0001) THEN
                THETA=(DGRW + XLONT(ISTN) - TAR2(ISTN))*DGTORD
              ELSE
                THETA=(-DGRW+180. - XLONT(ISTN) - TAR2(ISTN))*DGTORD
              ENDIF
              UUTRL = TAR(ISTN)*COS(THETA)
              VVTRL = TAR(ISTN)*SIN(THETA)
              ADATA(LEV,2) = ADATA(LEV,2) - VVTRL
              ADATA(LEV,1) = ADATA(LEV,1) - UUTRL
              OBSERR(LEV,ITEMU) = 32.0
              OBSERR(LEV,ITEMV) = 32.0
              IF (IDTYP .EQ. 5) THEN
                OBSERR(LEV,ITEMU) = 25.0
                OBSERR(LEV,ITEMV) = 25.0
              ENDIF
            ENDIF

            !_____________PACK RESIDUALS AND ASSOCIATED OBSERVATION ERRORS
            !             AND FLAGS
            CALL PACDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR,sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)
          ENDIF
        end DO
        deallocate(ZGEM)
        deallocate(ZGEM2)
      ENDIF
    ENDIF

    IF (NREPTOT .GT. 0) THEN
      deallocate(XLATT)
      deallocate(XLONT)
      deallocate(TAR)
      deallocate(TAR2)
    ENDIF

    IER = FSTOPI('MSGLVL',6,0)

  end subroutine rsfcres

  !--------------------------------------------------------------------------
  ! dosup (private)
  !--------------------------------------------------------------------------
  subroutine dosup(IOUTDER,ISTAMP,MOT15,CMOT3,IDLTLO,CSPUSD,BOBS,        &
                   BRES,BCOORD,LSTTYP,LSTREP,NUMREP,NREPTOT,IPOSIT,      &
                   MAXPLAC,NLRES,OLDTOT,IDTYP1,IDTYP2,BUFIN,BUFOUT,LNMX, &
                   LVRES,QOAALT,QOASFC,CDERTYP,CITRES,QOBGLB,QOBRGN,ISTAT,DGRW)
    !
    !:Purpose:
    !
    use bitFlags_mod

    implicit none

    !Arguments:
    INTEGER, intent(in) :: IDTYP1 ! TYPE OF OBSERVATION DOSUP WILL TREAT
    integer, intent(in) :: IDTYP2 ! SECONDARY IDTYP TO BE SUPEROBBED. PERMITS SUPEROBBING OF NORMAL AIREPS WITH ASDAR REPORTS IE TYPE 9 WITH TYPE 18
    integer, intent(out) :: IPOSIT ! POSITION IN WORKING LISTS BOBS/BRES WHERE NEXT OBSERVATION WILL BE ADDED
    integer, intent(in) :: LNMX ! MAXIMUM LENGTH OF WORK ARRAY BUFIN, BUFOUT
    integer, intent(in) :: MAXPLAC ! MAXIMUM SPACE ALLOCATED FOR WORKING FILES
    integer, intent(in) :: NLRES ! NOMBRE DE NIVEAUX DE RESIDUS A CONSIDERER
    integer, intent(in) :: NUMREP ! MAXIMUM NUMBER OF REPORTS PERMISSIBLE
    integer, intent(inout) :: NREPTOT ! NOMBRE DE RAPPORTS
    integer, intent(in) :: OLDTOT ! TOTAL OBSERVATIONS AT END OF EXTRACT
    INTEGER, intent(in) :: BUFIN(LNMX) ! WORK ARRAY TO STORE ONE RECORD OF BURP DATA
    integer, intent(out) :: IDLTLO(4,NUMREP) ! TABLE CONTAINING ID,LAT,LON OF EACH STATION IN BCOORD BOBS AND BRES
    integer, intent(in) :: IOUTDER ! OUTPUT DERIVATE FILE PRODUCED BY OA
    integer, intent(inout) :: MOT15(NUMREP) ! VECTOR CONTAINING INFO FOR EACH STATION WHICH ARE PART OF A CLUSTER FROM WHICH SUPEROBS WILL BE FORMED
    INTEGER, intent(inout) :: BCOORD(3,5,NUMREP) ! VARIOUS INFO ON REPORTS (LAT-LON-X-Y-LINK)
    integer, intent(inout) :: BOBS(12,NUMREP) ! PACKED OBSERVATIONS
    integer, intent(inout) :: BRES(12,NUMREP) ! PACKED RESIDUALS
    integer, intent(in)  :: ISTAMP ! CMC timestamp value
    integer, intent(out) :: ISTAT ! INDICATION DU STATUT DE L EXECUTION
    integer, intent(out) :: BUFOUT(LNMX) ! WORK ARRAY TO STORE ONE RECORD OF BURP DATA
    INTEGER, intent(out) :: LSTTYP(MAXIDTP) ! ARRAY OF TOTALS OF OBSERVATIONS BY ID TYPE
    integer, intent(out) :: LSTREP(MAXIDTP,sfcoa_ITEMS,MAXLEV) ! ARRAY OF TOTALS OF DATA BY ID TYPE, LEVEL AND ITEM
    integer, intent(in)  :: LVRES(NLRES) ! LISTE DES NIVEAUX DE RESIDUS EN MB
    CHARACTER(len=4), intent(in) :: CITRES(sfcoa_ITEMS) ! NOM DES ITEMS A CONSIDER (CAR *2)
    CHARACTER(len=9), intent(in) :: CDERTYP ! STNID FROM RESUME RECORD OF FILE IOUTDER
    CHARACTER(len=9), intent(out) :: CMOT3(NUMREP) ! VECTOR CONTAINING NAME OF EACH STATION IN BCOORD BOBS AND BRES
    CHARACTER(len=9), intent(out) :: CSPUSD(NUMREP) ! VECTOR CONTAINING THE NAME OF THE SUPEROB TO WHICH EACH OF THE USED REPORT BELONGS
    logical, intent(in) :: QOAALT ! LOGICAL KEY (.TRUE. UPPER AIR OA)
    logical, intent(in) :: QOASFC ! LOGICAL KEY (.TRUE. SURFACE   OA)
    logical, intent(in) :: QOBGLB ! LOGICAL KEY (.TRUE. OBS GLOBAL)
    logical, intent(in) :: QOBRGN ! LOGICAL KEY (.TRUE. OBS REGIONAL)
    REAL,    intent(in) :: DGRW ! ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH

    !Externals:
    integer, external :: MRBHDR,MRBLOCX,MRBPRM,MRFGET,MRFLOC,MRFPRM
    integer, external :: MRFGOR,MRBTYP

    !Constants:
    integer, parameter :: SUIDBP(24) = (/1, 2, 3, 4, 16, 16, 7, 8, 15,10,11, 12,13,14, &
                                         15, 16, 17, 18, 19, 20, 21, 22, 23, 24/)
    integer, parameter :: SUIDOA(24) = (/00, 00, 00, 00, 131, 131, 00, 88, 132 ,00, 00, 147, 18, 00, &
                                         132, 00, 00, 00, 00, 00, 00, 00, 00, 00/)
    integer, parameter :: BKTPGSAT = 72
    integer, parameter :: BKTPRSAT = 74

    !include "brpparm.cdk90"

    !Locals:
    INTEGER ISTN, I, J, NCLS, ID, CLUSNO, NSUP
    INTEGER IT, LEV, LV1, LV2, ANTIME, DATE, RUNN,RUNNO
    INTEGER LEV1(MAXREP), LEV2(MAXREP), BFLAGS(2,MAXLEV,MAXREP)
    INTEGER INITPT
    INTEGER ICOORD(3,MAXREP),SUPCOO(3,MAXREP),SUPFLG(2,MAXLEV,MAXREP)
    INTEGER GNCL,GALLOBS,GCLUSR,GALLSUP,GALUSED
    INTEGER AGRMNTS(MAXREP), SUPLEV1(MAXREP), SUPLEV2(MAXREP)
    INTEGER DX,DY,HANDLE,IDBURP,LATI,LONG
    INTEGER DATEX,GFLGS,IER,LNGR,NSUPX,SUP,TEMPS
    INTEGER DRCV,ELEV,NBLK,OARS,XAUX,NXAUX
    INTEGER BDESC,BFAM,BKNO,BLK0,BTYPD,BTYPM,NELMX,NTX,NVALX
    INTEGER BIT0,DATYP,NBITD,NBITM
    INTEGER BFAMX,BDESCX,BTYPX,ICLNO,NCLX
    INTEGER BKTYP,BKSTP,NATD,NATM,NPAIR
    REAL    CLUS(MAXLEV,2*sfcoa_ITEMS+2,MAXREP),OBSERR(MAXLEV,sfcoa_ITEMS,MAXREP)
    REAL    SUPOBS(MAXLEV,2*sfcoa_ITEMS+2,MAXREP)
    REAL    SUPERR(MAXLEV,sfcoa_ITEMS,MAXREP)
    REAL    RDTODG, TEMPREP, XMSDATA
    LOGICAL QEND
    LOGICAL QLIST(MAXREP),QCOPY(MAXREP),COMPAT(MAXREP,MAXREP)
    LOGICAL QBDER,QBOA
    LOGICAL BTEST
    CHARACTER(len=8) :: CLOGKEY
    CHARACTER(len=9) :: CIDENT,CSUP(MAXREP),STNID

    !***********************************************************************
    ! INITIALIZE GLOBAL STATISTICS (SUMS) TO ZERO.
    QBDER   = .FALSE.
    QBOA    = .FALSE.
    GNCL    = 0
    GALLOBS = 0
    GCLUSR  = 0
    GALLSUP = 0
    GALUSED = 0
    CLOGKEY = 'NON'
    RDTODG = 180./ACOS(-1.)
    CALL NEWDATE(ISTAMP,DATE,ANTIME,-3)
    ANTIME = ANTIME/100
    WRITE(66,810) NREPTOT,ANTIME
810 FORMAT('1START OF DOSUP. NREPTOT:',I6,', ANALYSIS TIME:',I3,'Z.')

    SUP    = 0
    NSUPX  = 0
    XAUX   = 0
    NXAUX  = 0
    HANDLE = 0

    !_____ENREGISTREMENT RESUME
    HANDLE = MRFLOC(IOUTDER,HANDLE,CDERTYP,-1,-1,-1,-1,-1,SUP,NSUPX)

    IER = MRFGET(HANDLE,BUFIN)
    IER = MRBHDR(BUFIN,TEMPS,GFLGS,CIDENT,IDBURP,LATI,LONG,DX,DY,  &
                ELEV,DRCV,DATE,OARS,RUNNO,NBLK,SUP,NSUPX,XAUX,NXAUX)

    WRITE(6,*)' DOSUP- ENREGISTREMENT RESUME-ENTREE ',CIDENT

    !_____DETERMINER LA NATURE DES BLOCS DES SUPEROBS
    NATD = NATDUNI
    NATM = NATMUNI

    !_____DETERMINER LE BKTYP DES BLOCS DE SUPEROBS
    IF(QOAALT .AND. .NOT. BTEST(RUNNO,BITRUN)) THEN
      !_______AO ALTITUDE GLOBAL
      BKTYP = KGALTOA
      BKTYP = IBSET(BKTYP,BITTYP)
    ELSEIF(QOAALT .AND. BTEST(RUNNO,BITRUN)) THEN
      !_______AO ALTITUDE REGIONAL
      BKTYP = KRALTOA
      BKTYP = IBSET(BKTYP,BITTYP)
    ENDIF

    IF(QOASFC .AND. .NOT. BTEST(RUNNO,BITRUN)) THEN
      !_______AO SURFACE GLOBAL
      BKTYP = KGSFCOA
      IF ((IDTYP1 .EQ. 7 .OR. IDTYP1 .EQ. 8) .OR.  &
          (IDTYP2 .EQ. 7 .OR. IDTYP2 .EQ. 8)) THEN
        BKTYP = BKTPGSAT
      ENDIF
    ELSEIF(QOASFC .AND. BTEST(RUNNO,BITRUN)) THEN
      !_______AO SURFACE  REGIONAL
      BKTYP = KRSFCOA
      IF (IDTYP1 .EQ. 8 .OR. IDTYP2 .EQ. 8) BKTYP = BKTPRSAT
    ENDIF

    !_____DETERMINER LE BKSTP DES BLOCS DE SUPEROBS
    BKSTP = 0

    !_____DETERMINER LE BTYPD ET LE BTYPM DES BLOCS DE SUPEROBS
    BTYPD = MRBTYP(NATD,BKTYP,BKSTP,-1)
    BTYPM = MRBTYP(NATM,BKTYP,BKSTP,-1)

    HANDLE = 0
    XMSDATA = 0.
    IER     = MRFGOR('MISSING',XMSDATA)

170 HANDLE = MRFLOC(IOUTDER,HANDLE,'*********',-1,-1,-1,-1,-1,SUP,NSUPX)
    IER    = MRFPRM(HANDLE,STNID,IDBURP,LATI,LONG,DX,DY, &
                    DATEX,TEMPS,GFLGS,SUP,NSUPX,LNGR)

    !_____ENREGISTREMENT RESUME ?
    IF(STNID .EQ. CDERTYP) GO TO 170

    IER = MRFGET(HANDLE,BUFIN)
    IER = MRBHDR(BUFIN,TEMPS,GFLGS,CIDENT,IDBURP,LATI,LONG,DX,DY,   &
                 ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUPX,XAUX,NXAUX)

    BLK0 = 0
    BKNO = MRBLOCX(BUFIN,-1,-1,NATDUNI,-1,-1,BLK0)
    IF(BKNO.LE.0) THEN
      BKNO = MRBLOCX(BUFIN,-1,-1,NATDMUL,-1,-1,BLK0)
    ENDIF

    IER  = MRBPRM(BUFIN,BKNO,NELMX,NVALX,NTX,BFAMX,BDESCX,BTYPX,NBITD,BIT0,DATYP)

    BLK0 = 0
    BKNO = MRBLOCX(BUFIN,-1,-1,NATMUNI,-1,-1,BLK0)
    IF(BKNO.LE.0) THEN
      BKNO = MRBLOCX(BUFIN,-1,-1,NATMMUL,-1,-1,BLK0)
    ENDIF
    IER  = MRBPRM(BUFIN,BKNO,NELMX,NVALX,NTX,BFAMX,BDESCX,BTYPX,NBITM,BIT0,DATYP)

    BFAM  = BFAMX
    BDESC = BDESCX

    QEND = .FALSE.
    ISTN = 1

10  CONTINUE

    !____ DEFINITION OF MOT15
    !
    !     8/IDTYP,12/ICLNO/,8/CLPOP,3/ICLGRP,1/FLAG
    !     0-7    ,8-19     ,20-27  ,28-30   ,31

    CLUSNO = IBITS(MOT15(ISTN),8,12)
    ID = IBITS(MOT15(ISTN),0,8)

    IF (CLUSNO .NE. 0 .AND. (ID .EQ. IDTYP1 .OR. ID .EQ.IDTYP2)) THEN
      NCLS = IBITS(MOT15(ISTN),20,8)
      !_______COMPTER LES RAPPORTS QUI FONT PARTIE DU MEME CLUSTER
      !       IL SE PEUT QUE LA ROUTINE D EXTRACTION EN AIE ENLEVE
      !       PARCE QU ELLE N A PAS PU LES DECODER.
      NCLX  = 0
      ICLNO = 0
      DO I = 1,NCLS
        ICLNO = IBITS(MOT15(ISTN+I-1),8,12)
        IF(ICLNO .EQ. CLUSNO) NCLX =NCLX + 1
      end DO

      IF(NCLX .EQ. 1)THEN
        ISTN = ISTN + 1
        GO TO 10
      ELSE
        NCLS = NCLX
      ENDIF

      DO I = 1,  NCLS
        INITPT = BCOORD(1,1,ISTN+I-1)
        ICOORD(1,I) = BCOORD(1,2,ISTN+I-1)/100
        ICOORD(2,I) = BCOORD(1,3,ISTN+I-1)/100
        ICOORD(3,I) = BCOORD(1,4,ISTN+I-1)
        LEV1(I) = BCOORD(2,1,ISTN+I-1)
        LEV2(I) = BCOORD(3,1,ISTN+I-1)
        CALL UNPDATA(BOBS(1,INITPT),CLUS(1,2,I),BFLAGS(1,1,I),   &
                     OBSERR(1,1,I),sfcoa_ITEMS,LEV1(I),LEV2(I),MAXLEV, &
                     NUMREP)
        IF (LEV1(I) .NE. 0 .AND. LEV2(I) .NE. 0) THEN
          DO J=LEV1(I), LEV2(I)
            CLUS(J,1,I)  = real(LVRES(J))
            CLUS(J,12,I) = CLUS(J,1,I)
          end DO
        ELSE
          IF (LEV1(I) .EQ. 0) LEV1(I)= LEV2(I)
          IF (LEV2(I) .EQ. 0) LEV2(I) = LEV1(I)
          CLUS(LEV1(I),1,I) = OBSERR(LEV1(I),1,I)
          CLUS(LEV1(I),12,I) = real(LVRES(LEV1(I)))
        ENDIF
        CALL UNPDATA(BRES(1,INITPT),CLUS(1,7,I),BFLAGS(1,1,I),         &
                     OBSERR(1,1,I),sfcoa_ITEMS,LEV1(I),LEV2(I),MAXLEV, &
                     NUMREP)
      end DO

      CALL DOCLUS(CLUSNO,NCLS,ID,CLUS,ICOORD,CMOT3(ISTN),BFLAGS,      &
                  LEV1,LEV2,sfcoa_ITEMS,IOUTDER,QLIST,OBSERR,COMPAT,  &
                  AGRMNTS,QCOPY,SUPOBS,SUPERR,SUPLEV1,SUPLEV2,SUPCOO, &
                  SUPFLG,CSPUSD,NUMREP,SUIDOA(ID),SUIDBP(ID),RDTODG,  &
                  DGRW,NSUP,GALLSUP,GALUSED,GCLUSR,DATE,RUNNO,        &
                  BUFOUT,LNMX,BFAM,BDESC,BTYPD,BTYPM,NBITD,NBITM,     &
                  XMSDATA,CSUP,CITRES)

      DO I=1, NCLS
        IF (QLIST(I)) THEN
          MOT15(ISTN+I-1) = IBSET(MOT15(ISTN+I-1),31)
          ID = IBITS(MOT15(ISTN+I-1),0,8)
          LSTTYP(ID) = LSTTYP(ID) - 1
          DO LEV = LEV1(I), LEV2(I)
            DO IT = 1,sfcoa_ITEMS
              IF (CLUS(LEV,IT+1,I) .GT. -4999.) then
                LSTREP(ID,IT,LEV) = LSTREP(ID,IT,LEV) - 1
              end IF
            end DO
          end DO
        ENDIF
      end DO

      DO I=1,NSUP
        IF (NREPTOT .GT. (NUMREP-MAXREP)) THEN
          IF (.NOT. QEND) THEN
            QEND = .TRUE.
            IT = NUMREP-MAXREP
            WRITE(6,600) IT
600         FORMAT('0DOSUP. MAXIMUM NUMBER OF REPORTS ',I5,' REACHED')
            CALL SENDMSG('DOSUP','MAXIMUM REPORTS REACHED.',2)
          ENDIF
        ENDIF

        NREPTOT = NREPTOT + 1

        !_________INSERER LES COORDONNEES DU SUPEROB DANS MOT15, CMOT3, IDLTLO
        MOT15(NREPTOT)    = 0
        CMOT3(NREPTOT)    = CSUP(I)
        IDLTLO(1,NREPTOT) = SUIDBP(ID)
        IDLTLO(2,NREPTOT) = SUPCOO(1,I)
        IDLTLO(3,NREPTOT) = SUPCOO(2,I)
        IDLTLO(4,NREPTOT) = SUPCOO(3,I)

        !_________INSERER LE SUPEROBS DANS LES TABLEAUX DU FICHIER PIVOT
        BCOORD(1,1,NREPTOT) = IPOSIT
        BCOORD(1,2,NREPTOT) = SUPCOO(1,I)*100
        BCOORD(1,3,NREPTOT) = SUPCOO(2,I)*100
        BCOORD(1,4,NREPTOT) = SUPCOO(3,I)
        BCOORD(2,1,NREPTOT) = SUPLEV1(I)
        BCOORD(3,1,NREPTOT) = SUPLEV2(I)
        LV1 = SUPLEV1(I)
        LV2 = SUPLEV2(I)
        IF (LV1 .EQ. 0) LV1=LV2
        IF (LV2 .EQ. 0) LV2=LV1
        IF (IPOSIT + (LV2-LV1+1)*MAXREP .GT. MAXPLAC) THEN
          IF (.NOT. QEND) THEN
            QEND = .TRUE.
            WRITE(6,610)MAXPLAC
610         FORMAT('0DOSUP. WORK FILE LIMIT',I6,' HAS BEEN REACHED.')
            CALL SENDMSG('DOSUP','WORK FILE LIMIT REACHED.',2)
          ENDIF
        ENDIF

        DO LEV = LV1,LV2
          DO IT =1,sfcoa_ITEMS
            IF (SUPOBS(LEV,IT+1,I) .GT. -4999.) then
              LSTREP(SUIDOA(ID),IT,LEV) = LSTREP(SUIDOA(ID),IT,LEV)+1
            end IF
          end DO
        end DO
        LSTTYP(SUIDOA(ID)) = LSTTYP(SUIDOA(ID)) + 1
        CALL PACDATA(BRES(1,IPOSIT),SUPOBS(1,7,I),SUPFLG(1,1,I),             &
                     SUPERR(1,1,I),sfcoa_ITEMS,SUPLEV1(I),SUPLEV2(I),MAXLEV, &
                     NUMREP)
        DO LEV = LV1,LV2
          DO IT = 1,sfcoa_ITEMS
            SUPERR(LEV,IT,I) = 0.0
          end DO
        end DO

        IF ((IDTYP1 .EQ. 8 .OR. IDTYP1 .EQ. 9) .AND. &
             NINT(SUPOBS(LV1,1,I)) .NE. LVRES(LV1)) THEN
          DO IT=1,sfcoa_ITEMS
            SUPERR(LV1,IT,I) = SUPOBS(LV1,1,I)
          end DO
        ENDIF
        CALL PACDATA(BOBS(1,IPOSIT),SUPOBS(1,2,I),SUPFLG(1,1,I),             &
                     SUPERR(1,1,I),sfcoa_ITEMS,SUPLEV1(I),SUPLEV2(I),MAXLEV, &
                     NUMREP)
        IPOSIT = IPOSIT + LV2 - LV1 + 1
      end DO
      ISTN = ISTN + NCLS
      GNCL = GNCL + 1
      GALLOBS = GALLOBS + NCLS
      IF (QEND) GO TO 100
    ELSE
      ISTN = ISTN + 1
    ENDIF

    IF (ISTN .LE. OLDTOT) GO TO 10
100 CONTINUE

!_____DELETE REPORTS THAT WERE USED TO FORM SUPEROBS FROM POST FILE
    IF(GALUSED.GT.0) THEN
      NPAIR = 1
      IF(QOAALT) THEN
        QBDER = .TRUE.
        QBOA  = .FALSE.
      ELSE
        QBDER = .FALSE.
        QBOA  = .TRUE.
      ENDIF
      CALL BRPUSED(MOT15,CMOT3,IDLTLO,OLDTOT,GALUSED,IOUTDER, &
                   IDTYP1,IDTYP2,QOBGLB,QOBRGN,QOAALT,QOASFC, &
                   QBDER,QBOA,NPAIR,ISTAT)
    ENDIF

    ! END OF JOB, PRINT OUT STATISTICS
    WRITE(6,630)
630 FORMAT('1', 13X, 'SUMMARY STATISTICS')
    WRITE(6,640)
640 FORMAT(14X,'======= ==========')
    WRITE(6,645)IDTYP1,IDTYP2
645 FORMAT('-SUPEROBBING OF IDTYP',I2,' AND IDTYP ',I2)
    WRITE(6,650) GNCL
650 FORMAT(' NUMBER OF CLUSTERS PROCESSED-', 12X, I4)
    IF (GNCL .NE. 0) THEN

      WRITE(6,655) GALLOBS
655   FORMAT(' NUMBER OF OBSERVATIONS IN THE CLUSTERS-', 1X, I5)
      WRITE(6,660) GCLUSR
660   FORMAT(' NUMBER OF CLUSTERS GIVING RISE TO'/22X,'SUPEROBSERVATIONS-', 2X, I4)
      WRITE(6,670) GALLSUP
670   FORMAT(' TOTAL NUMBER OF SUPEROBSERVATIONS FORMED-', I4)
      WRITE(6,675) GALUSED
 675  FORMAT(' TOTAL NUMBER OF OBSERVATIONS USED IN '/,11X,'FORMING THE SUPEROBSERVATIONS-', I5)
      TEMPREP = (real(GALUSED)/GALLOBS)*100.
      WRITE(6,680) TEMPREP
 680  FORMAT(' PERCENTAGE OF TOTAL CLUSTERED OBSERVAT-'/,1X, 'IONS INVOLVED IN THE SUPEROBSERVATIONS-', 1X, F5.1)
      TEMPREP = 0.
      IF (GALLSUP .NE. 0) TEMPREP = real(GALUSED)/real(GALLSUP)
      WRITE(6,685) TEMPREP
 685  FORMAT(' AVERAGE NUMBER OF OBSERVATIONS USED PER'/32X,'SUPEROB-', 1X, F5.2)
      TEMPREP = ((GALUSED - GALLSUP)/real(GALLOBS))*100.
      WRITE(6,690) TEMPREP
 690  FORMAT(' PERCENTAGE REDUCTION IN ORIGINAL NUMBER'/1X, 'OF CLUSTERED OBSERVATIONS (EFFICIENCY)-',1X,F5.1//)
    ENDIF

  end subroutine dosup

  !--------------------------------------------------------------------------
  ! doclus (private)
  !--------------------------------------------------------------------------
  subroutine doclus(CLUSNO,NCLS,IDTYP,CLUS,ICOORD,CMOT3,BFLAGS,  &
                    LEV1,LEV2,ITEMS,IOUTDER,QLIST,  &
                    OBSERR,COMPAT,AGRMNTS,QCOPY,SUPOBS,SUPERR,   &
                    SUPLEV1,SUPLEV2,SUPCOO,SUPFLG,CSPUSD,NUMREP, &
                    IDSUOA,IDSUBP,RDTODG,DGRW,NSUP,GSUP,GUSED,   &
                    GCLUSR,DATE,RUNN,BUFOUT,LNMX,BFAM,    &
                    BDESC,BTYPD,BTYPM,NBITD,NBITM,XMSDATA,CSUP,  &
                    CITRES)
    !
    !:Purpose:
    !
    !
    !AUTHOR   - B. BRASNETT MAY 87
    !
    use sfcoa_maxParm_mod
    use burpElements_mod

    implicit none

    !Arguments:
    integer, intent(in) :: CLUSNO ! CLUSTER NUMBER
    integer, intent(in) :: IDSUOA ! IDTYP OF SUPEROBSERVATION (OA)
    integer, intent(in) :: IDSUBP ! IDTYP OF SUPEROBSERVATION (BURP)
    integer, intent(in) :: IDTYP ! TYPE OF THE OBSERVATIONS IN THE CLUSTER
    integer, intent(in) :: ITEMS ! NUMBER OF ITEMS
    integer, intent(in) :: NCLS ! NUMBER OF REPORTS IN THE CLUSTER
    integer, intent(out) :: NSUP ! NUMBER OF SUPEROBSERVATIONS IN ONE CLUSTER
    integer, intent(out) :: DATE ! DATE STAMP READ FROM IOUTDER
    integer, intent(inout) :: GSUP ! GLOBAL COUNTER OF SUPEROBSERVATIONS
    integer, intent(inout) :: GUSED ! GLOBAL COUNTER OF USED OBSERVATIONS
    integer, intent(inout) :: GCLUSR ! GLOBAL COUNTER OF NUMBER OF CLUSTERS GIVING RISE TO SUPEROBSERVATIONS
    integer, intent(in) :: LEV1(NCLS) ! FIRST LEVEL OF THE CLUSTERED REPORT
    integer, intent(in) :: LEV2(NCLS) ! LAST LEVEL OF THE CLUSTERED REPORTS
    integer, intent(in) :: LNMX ! MAXIMUM LENGTH OF ARRAY BUFOUT
    integer, intent(in) :: RUNN ! RUN NUMBER
    integer, intent(in) :: BFAM ! FAMILY OF BLOCS READ FROM IOUTDER
    integer, intent(in) :: BDESC ! DESCRIPTION OF BLOCS READ FROM IOUTDER
    integer, intent(in) :: BTYPD ! BTYPE DES BLOCS DE DONNEES DES SUPEROBS
    integer, intent(in) :: BTYPM ! BTYPE DES BLOCS DE MARQUEURS DES SUPEROBS
    integer, intent(in) :: NBITD ! NUMBER OF BITS FOR EACH ELEMENT IN DATA BLOCS
    integer, intent(in) :: NBITM ! NUMBER OF BITS FOR EACH ELEMENT IN INDICATOR BLOCS
    integer, intent(in) :: NUMREP ! MAXIMUM NUMBER OF REPORTS PERMISSIBLE
    integer, intent(inout) :: AGRMNTS(NCLS) ! WORK ARRAY (TYPE INTEGER)
    integer, intent(inout) :: BUFOUT(LNMX) ! WORKING ARRAY
    integer, intent(in) :: ICOORD(3,NCLS) ! LATITUDES LONGITUDES AND HRS OF CLUSTERED REPORTS
    integer, intent(in) :: BFLAGS(2,MAXLEV,NCLS) ! INFORMATION FOR EACH OF THE CLUSTERED REPORTS
    integer, intent(in) :: IOUTDER ! UNIT NUMBER OF DERIVATE FILE FOR SUPEROBS
    integer, intent(out) :: SUPFLG(2,MAXLEV,NCLS) ! THE BFLAGS FOR EACH OF THE SUPEROBSERVATIONS
    integer, intent(out) :: SUPCOO(3,NCLS) ! ARRAY TO CONTAIN THE COORDINATES OF THE SUPEROBS
    integer, intent(out) :: SUPLEV1(NCLS) ! ARRAY TO CONTAIN THE LEV1 VALUES FOR THE SUPEROBS
    integer, intent(out) :: SUPLEV2(NCLS) ! ARRAY TO CONTAIN THE LEV2 VALUES FOR THE SUPEROBS
    real,    intent(in) :: CLUS(MAXLEV,2*ITEMS+2,NCLS) !
    real,    intent(out) :: SUPOBS(MAXLEV,2*ITEMS+2,NCLS) ! ARRAY TO CONTAIN THE DATA FOR THE SUPEROBSERVATIONS
    real,    intent(out) :: SUPERR(MAXLEV,ITEMS,NCLS) ! ARRAY TO CONTAIN THE OBSERVATIONAL ERRORS FOR THE SUPEROBSERVATIONS
    real,    intent(in) :: OBSERR(MAXLEV,ITEMS,NCLS) ! OBSERVATION ERROR
    real,    intent(in) :: DGRW ! ANGLE BETWEEN THE X AXIS AND GREENWICH
    real,    intent(in) :: RDTODG ! CONSTANT (=180./PI)
    real,    intent(in) :: XMSDATA ! INDIQUE UNE DONNEE NON RAPPORTEE DANS LE TABLEAU DE DONNEES
    logical, intent(out) :: QLIST(NCLS) ! FLAGS FOR EACH ELEMENT OF THE CLUSTER. TRUE: REPORT WAS USED TO FORM A SUPEROB.
    logical, intent(out) :: QCOPY(NCLS) ! WORK ARRAY (TYPE LOGICAL)
    logical, intent(out) :: COMPAT(NCLS,NCLS) ! WORK FIELD (TYPE LOGICAL)
    character(len=9), intent(in) :: CMOT3(NCLS) ! VECTOR CONTAINING NAME OF EACH STATION IN THE CLUSTER
    character(len=9), intent(out) :: CSPUSD(NUMREP) ! VECTOR CONTAINING THE NAME OF THE SUPEROB TO WHICH EACH OF THE USED REPORT BELONGS
    character(len=9), intent(out) :: CSUP(NCLS) ! LIST OF THE NAMES OF THE SUPEROBS FORMED
    character(len=4), intent(in) :: CITRES(ITEMS) ! NOM DES ITEMS A CONSIDER (CAR *2)

    !Externals:
    integer, external :: MRBADD,MRBCOL,MRBCVT,MRBDCL,MRBINI,MRFPUT

    !Constants:
    real, parameter :: XMISS = -4999.
    character(len=3), parameter :: CSUTYP(24) = (/'SRA','SRA','SPI','SPI','SSF','SSH','SAT','SSW',       &
                                                  'SAR','SBO','SRB','SBY','SDB','SDS','OOP','OOP','SNB', &
                                                  'SNB','SAS','SCB','GOE','MET','JAP','STM'/)

    !Locals:
    INTEGER ELDALT(MXELM),ELMALT(MXELM),LSELM(MXELM)
    INTEGER MARIALT(MXELM*MXVAL*MXNT),TBVALD(MXELM*MXVAL*MXNT)
    INTEGER IER,LV1,LV2,IDUM2,JULI,JUL50,YEAR,MONTH,DAY
    INTEGER LSTUSED,NUMUSED,NCLS2,ITEMP1,ITEMP2
    INTEGER LEV,I,KK,N,NNN,NUSED,IDUM,IHRE,J
    INTEGER DRCV,DX,DY,ELEV,GFLGS,LATI,LONG,OARS,TEMPS
    INTEGER NNSUP,NXAUX,SUP,XAUX
    INTEGER BKNO,BIT0,DATYP,NELDA,NELMA,NVALDA
    REAL    CUTOFF(5),DONIALT(MXELM*MXVAL*MXNT)
    LOGICAL QPRESEN(5)
    CHARACTER(len=3) :: CNUM
    CHARACTER(len=9) :: CIDENT

    NNN     = GUSED
    DRCV    = 0
    DX      = 0
    DY      = 0
    OARS    = NBIT16
    SUP     = 0
    NNSUP   = 0
    XAUX    = 0
    NXAUX   = 0

    !_____SET UP A TABLE TO LIST THE CLUSTER DATA.
    WRITE(66,604)
604 FORMAT(//)
    WRITE(66,605)
605 FORMAT(1X, 109('*'))
    DO I=1,5
      CUTOFF(I) = OBSERR(LEV1(1),I,1)*2.
    end DO
    WRITE(66,610) CLUSNO,(CUTOFF(KK),KK=1,5),IDTYP
610 FORMAT(' *  #',I4,'.',17X,5(F10.1,2X),2X,'OBSERVATION TYPE',I2,'. *')
    WRITE(66,605)
    DO I=1,NCLS
      DO LEV=LEV1(I),LEV2(I)
        ITEMP1 = ICOORD(1,I) - 9000
        ITEMP2 = (ICOORD(3,I) - (ICOORD(3,I)/2400)*2400)/100
        WRITE(66,615) I,CMOT3(I),CLUS(LEV,1,I),CLUS(LEV,12,I), &
                      (CLUS(LEV,KK,I),KK=7,11),ITEMP2,ITEMP1,  &
                      ICOORD(2,I)
615     FORMAT(' * ',I2,2X,A9,7(F8.1, 2X),I4,2X,I6,2X,I6,3X,'*')
      end DO
    end DO
    WRITE(66,605)

    NSUP = 0
    LSTUSED = 0
    NUMUSED = 0

    DO I=1, NCLS
      QLIST(I) = .FALSE.
    end DO

    !  TRAITER LES CLUSTERS ET FAIRE UNE 'SUPER OB'
100 CALL GENSUP(ICOORD,CLUS,MAXLEV,QLIST,SUPOBS(1,1,NSUP+1),         &
                TEMPS,SUPERR(1,1,NSUP+1),SUPCOO(1,NSUP+1),           &
                LEV1,LEV2,NCLS,NUMUSED,COMPAT,AGRMNTS,QCOPY,OBSERR,  &
                ITEMS,CMOT3)

    !  TEST TO SEE IF GENSUP FORMED A SUPEROBSERVATION
    IF (NUMUSED .GT. LSTUSED) THEN
      NUSED = NUMUSED-LSTUSED
      NSUP = NSUP + 1
      GSUP = GSUP + 1

      WRITE(CNUM,'(I3.3)') GSUP
      CIDENT = CSUTYP(IDTYP)//CNUM//'   '
      IF (CITRES(ITEMT) .EQ. 'TM' .AND. (IDTYP .EQ. 12 .OR. &
           IDTYP .EQ. 13 .OR. IDTYP .EQ. 8)) CIDENT = CMOT3(NCLS)

      DO I = 1,NUSED
        NNN = NNN + 1
        CSPUSD(NNN) = CIDENT
      end DO
      CSUP(NSUP) = CIDENT

      ! HANDLE OFF LEVEL SUPEROBSERVATIONS
      !     FLAG OFF LEVEL REPORT (LEV1 OR LEV2 = 0) AND LOCATE
      !     LVFL WITH RESPECT TO THE NEAREST ANALYSIS LEVEL
      !     LEV1=0 INDICATES LVFL IS BELOW ASSIGNED ANALYSIS LEVEL
      !            STORED IN LEV2
      !     LEV2=0 INDICATES LVFL IS ABOVE ASSIGNED ANALYSIS LEVEL
      !            STORED IN LEV1 IN THIS CASE

      LV1 = LEV1(AGRMNTS(1))
      LV2 = LEV2(AGRMNTS(1))
      SUPLEV1(NSUP) = LV1
      SUPLEV2(NSUP) = LV2
      !        IF (IDTYP .EQ. 8 .OR. IDTYP .EQ. 9 .OR. IDTYP .EQ. 19) THEN
      !          LVFL = SUPOBS(SUPLEV1(NSUP),1,NSUP) + .5
      !          IF (LVRES(SUPLEV1(NSUP)) .GT. LVFL) SUPLEV2(NSUP) = 0
      !          IF (LVRES(SUPLEV1(NSUP)) .LT. LVFL) SUPLEV1(NSUP) = 0
      !        ENDIF
      DO LEV=LV1, LV2
        SUPFLG(1,LEV,NSUP) = BFLAGS(1,LEV,AGRMNTS(1))
        SUPFLG(2,LEV,NSUP) = BFLAGS(2,LEV,AGRMNTS(1))
        CALL MVBITS(IDSUOA,0,6,SUPFLG(1,LEV,NSUP),0)
      end DO

      ELEV   = 0
      GFLGS  = 0
      GFLGS = IBSET(GFLGS,12)

      !_______WRITE OUT THE SUPER OBSERVATION
      DO LEV=LV1,LV2
        IDUM = LATI - 9000
        IDUM2 = (TEMPS - ((TEMPS/100)/24)*2400)/100
        WRITE(66,640) CIDENT,SUPOBS(LEV,1,NSUP),SUPOBS(LEV,12,NSUP), &
                      (SUPOBS(LEV,KK,NSUP),KK=7,11),                 &
                      IDUM2,LATI,LONG,(AGRMNTS(J),J=1,NUSED)
640     FORMAT(7X,A9, 7(F8.1, 2X), I4, 2X, I6, 2X, I6,2X,I2,12(1X,I2))
      end DO

      IDUM2 = (TEMPS/100)/24
      CALL JDATEC(JUL50,1950,1,1)
      JULI = JUL50 + IDUM2
      CALL DATEC(JULI,YEAR,MONTH,DAY)
      DATE = YEAR*10000 + MONTH*100 + DAY
      IHRE = TEMPS - IDUM2*2400
      IER = MRBINI(IOUTDER,BUFOUT,IHRE,GFLGS,CIDENT,IDSUBP,LATI,LONG, &
                   DX,DY,ELEV,DRCV,DATE,OARS,RUNN,SUP,NNSUP,XAUX,     &
                   NXAUX)

      DO I = 1,ITEMS
        QPRESEN(I) = .FALSE.
      end DO

      DO LEV= LV1,LV2
        DO I  = 2,ITEMS+1
          IF(SUPOBS(LEV,I,NSUP).GT.XMISS) THEN
            QPRESEN(I-1) = .TRUE.
          ENDIF
        end DO
      end DO

      DO I = 1,MXELM
        ELDALT(I) = -1
        ELMALT(I) = -1
      end DO
      DO I = 1,MXELM*MXVAL*MXNT
        DONIALT(I) = XMSDATA
        MARIALT(I) = 0
      end DO

      IF (CITRES(ITEMT) .EQ. 'TM' .OR. CITRES(ITEMT) .EQ. 'TS') THEN
        CALL SFBSUP(ELDALT,ELMALT,DONIALT,MARIALT,NELDA,       &
                    SUPOBS(1,1,NSUP),MAXLEV,ITEMS,DGRW,RDTODG, &
                    LONG,CITRES)
        NELMA = NELDA
        NVALDA = 1
      ELSE
        N = 1
        ELDALT(N) = burpElements_ELEMENT(burpElements_ELMPP)
        ELMALT(N) = burpElements_ELEMENT(burpElements_ELMPP) + burpElements_MARCON
        DO I = 1,ITEMS
          IF(QPRESEN(I)) THEN
            IF(I.EQ.1) THEN
              N = N + 1
              ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMDR)
              ELMALT(N) = burpElements_ELEMENT(burpElements_ELMDR) + burpElements_MARCON
            ENDIF
            IF(I.EQ.2) THEN
              N = N + 1
              ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMVT)
              ELMALT(N) = burpElements_ELEMENT(burpElements_ELMVT) + burpElements_MARCON
            ENDIF
            IF(I.EQ.3) THEN
              N = N + 1
              ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMGZ)
              ELMALT(N) = burpElements_ELEMENT(burpElements_ELMGZ) + burpElements_MARCON
            ENDIF
            IF(I.EQ.4) THEN
              N = N + 1
              ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMTT)
              ELMALT(N) = burpElements_ELEMENT(burpElements_ELMTT) + burpElements_MARCON
            ENDIF
            IF(I.EQ.5) THEN
              N = N + 1
              ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMES)
              ELMALT(N) = burpElements_ELEMENT(burpElements_ELMES) + burpElements_MARCON
            ENDIF
          ENDIF
        end DO
        NELDA  = N
        NELMA  = NELDA
        NVALDA = LV2-LV1 + 1

        CALL BRPSUP(ELDALT,ELMALT,DONIALT,MARIALT,NELDA,NELMA,NVALDA, &
                    SUPOBS(1,1,NSUP),LV1,LV2,MAXLEV,ITEMS,DGRW,       &
                    RDTODG,LONG)
      ENDIF

      IER  = MRBCOL(ELDALT,LSELM,NELDA)
      IER  = MRBCVT(LSELM,TBVALD,DONIALT,NELDA,NVALDA,1,1)
      DATYP = 2
      IER  = MRBADD(BUFOUT,BKNO,NELDA,NVALDA,1,BFAM,BDESC,BTYPD,NBITD,BIT0,DATYP,LSELM,TBVALD)

      IER  = MRBCOL(ELMALT,LSELM,NELMA)
      DATYP = 2
      IER  = MRBADD(BUFOUT,BKNO,NELMA,NVALDA,1,BFAM,BDESC,BTYPM,NBITM,BIT0,DATYP,LSELM,MARIALT)

      IER = MRFPUT(IOUTDER,0,BUFOUT)
      LSTUSED = NUMUSED
      NCLS2 = NCLS - NUMUSED
      IF (NCLS2 .GT. 1) GO TO 100
    ENDIF

    !  THIS CLUSTER EXHAUSTED. INCREMENT COUNTERS AND RETURN.
    GUSED = GUSED + NUMUSED
    IF (NUMUSED .GT. 0) GCLUSR = GCLUSR + 1

  end subroutine doclus

  !--------------------------------------------------------------------------
  ! gensup (private)
  !--------------------------------------------------------------------------
  subroutine gensup(ICOORD,CLUS,MAXLEV,QLIST,SUPOBS,TEMPS,       &
                    SUPERR,SUPCOO,LEV1,LEV2,NCLS,NUMUSED,COMPAT, &
                    AGRMNTS,QCOPY,OBSERR,ITEMS,CMOT3)
    !
    !:Purpose:
    !
    !AUTHOR    - B. BRASNETT  MAY 87
    !
    !REVISION 001  - B. BRASNETT  SEPT. 88 TEST ALL OBSERVATION ERRORS
    !                TO INSURE THAT THE ERRORS USED ARE ALL NON-ZERO
    !
    !REVISION 002 - B.BRASNETT DEC 88
    !               LIMITER L'ERREUR D'OBSERVATION D'UN SUPEROB
    !               A OBSERR/MIN(N,3)
    !
    implicit none

    !Arguments:
    integer, intent(in) :: ITEMS ! NOMBRE MAXIMAL D'ITEMS
    integer, intent(in) :: MAXLEV ! NOMBRE MAXIMUM DE NIVEAUX DANS UN CLUSTER
    integer, intent(in) :: NCLS ! NOMBRE DE RAPPORTS DANS UN CLUSTER
    integer, intent(inout) :: NUMUSED ! NOMBRE DE RAPPORTS FAISANT PARTIE D'UNE SUPEROB
    integer, intent(out) :: TEMPS ! TIME OF SUPEROB (HHHHHHMM - A SIX DIGIT NUMBER OF HOURS SINCE JAN 1, 1950 FOLLOWED BY A TWO DIGIT NUMBER OF MINUTES)
    INTEGER, intent(in) :: ICOORD(3,NCLS) ! CHAMP QUI CONTIENT LA LATITUDE*100, LA LONGITUDE*100 ET L'HEURE DES OBSERVATION FAISANT PARTIE DU CLUSTER
    integer, intent(out) :: SUPCOO(3) ! CHAMP QUI CONTIENDRA LA LATITUDE*10000, LA LONGITUDE*10000 ET L'HEURE DE LA SUPEROBSERVATION
    integer, intent(in) :: LEV1(NCLS) ! NIVEAU DE DEPART DE CHAQUE RAPPORT
    integer, intent(in) :: LEV2(NCLS) ! NIVEAU D'ARRIVEE DE CHAQUE RAPPORT
    integer, intent(out) :: AGRMNTS(NCLS) ! CHAMP TRAVAIL A L'ENTREE, LES INDICES DES OBSERVATIONS UTILISEE A LA SORTIE
    LOGICAL, intent(inout) :: QLIST(NCLS) ! CHAMP LOGIQUE CORRESPONDANT A CHAQUE RAPPORT DU CLUSTER:TRUE, RAPPORT A ETE UTILISE DANS LA SUPEROB
    logical, intent(out) :: COMPAT(NCLS,NCLS) ! CHAMP LOGIQUE (TRAVAIL)
    logical, intent(out) :: QCOPY(NCLS) ! CHAMP LOGIQUE (TRAVAIL)
    REAL,    intent(in) :: CLUS(MAXLEV,2*ITEMS+2,NCLS) ! RAPPORTS DECODES FAISANT PARTIE DU MEME CLUSTER
    REAL,    intent(out) :: SUPOBS(MAXLEV,2*ITEMS+2) ! OBSERVATIONS AND RESIDUES GENEREES A PARTIR DES RAPPORTS DU CLUSTER
    real,    intent(out) :: SUPERR(MAXLEV,ITEMS) ! ERREUR D'OBSERVATION POUR LA SUPEROBSERVATION
    real,    intent(in) :: OBSERR(MAXLEV,5,NCLS) ! ERREUR D'OBSERVATION
    CHARACTER(len=9), intent(in) ::CMOT3(NCLS) !

    !Constants:
    real, parameter :: TOL = 2.2
    real, parameter :: BUDTOL = 1.0

    !Locals:
    INTEGER LEV, I, J, MOST, SLAT, SLONG, ISAV, DECIMAL, HOURS,MINUTES
    INTEGER IT, UNIQUE, LATI, LONG
    LOGICAL QGO
    REAL    CUTOFF(5)
    INTEGER TIME, FIRST

    !  THE ITEMS TO BE COMBINED ARE:
    !     (1) U WIND COMPONENT
    !     (2) V WIND COMPONENT
    !     (3) HEIGHT
    !     (4) TEMPERATURE
    !     (5) DEW POINT DEPRESSION

    !  INITIALIZE QLIST.
    DO I=1,NCLS
      QCOPY(I) = QLIST(I)
      QLIST(I) = .FALSE.
    end DO

    !  INITIALIZE COMPAT. START WITH THE ASSUMPTION THAT
    !  EVERY OBSERVATION IS CONSISTENT WITH EVERY OTHER OBSERVATION.
    DO I=1, NCLS
      DO J=1, NCLS
        COMPAT(I,J) = .TRUE.
        IF (QCOPY(I) .OR. QCOPY(J)) COMPAT(I,J) = .FALSE.
      end DO
    end DO

    !  IF TWO OBSERVATIONS DO NOT AGREE, SET COMPAT TO FALSE
    DO I=1, NCLS
      DO J=1, NCLS
        DO LEV=LEV1(I), LEV2(I)
          IF (ABS(CLUS(LEV1(I),1,I)-CLUS(LEV1(J),1,J)) .GT. TOL .OR. LEV1(I) .NE. LEV1(J)) THEN
            COMPAT(I,J) = .FALSE.
          ELSE
            DO IT=1,ITEMS
              CUTOFF(IT) =(OBSERR(LEV,IT,I)+OBSERR(LEV,IT,J))*BUDTOL
            end DO
            DO IT=1,ITEMS
              IF ((CLUS(LEV,IT+6,I) - CLUS(LEV,IT+6,J))**2 .GT. CUTOFF(IT))  COMPAT(I,J) = .FALSE.
            end DO
          ENDIF
        end DO
      end DO
    end DO

    DO I=1,NCLS
      AGRMNTS(I) = 0
    end DO

    !  FOR EACH REPORT BEING CONSIDERED, COUNT THE
    !  NUMBER OF REPORTS WITH WHICH IT IS IN AGREEMENT.
    DO I=1, NCLS
      DO J=1, NCLS
        IF (COMPAT(I,J)) AGRMNTS(I) = AGRMNTS(I) + 1
      end DO
    end DO

    !  FIND THE REPORT WHICH AGREES WITH THE MOST OTHER REPORTS
    MOST = 1
    DO I=1, NCLS
      IF (AGRMNTS(I) .GT. MOST) THEN
        MOST = AGRMNTS(I)
        ISAV = I
      ENDIF
    end DO

    !  QLIST MUST CONTAIN .TRUE. FOR THOSE OBSERVATIONS
    !  USED IN THIS SUPEROBSERVATION
    IF (MOST .GT. 1) THEN
      NUMUSED = NUMUSED +MOST
      DO I=1, NCLS
        IF (COMPAT(I, ISAV)) THEN
          QLIST(I) = .TRUE.
        ENDIF
      end DO
    ENDIF

    !  PROCEED TO THE AVERAGING STEP IF THERE ARE COMPATIBLE OBSERVATIONS.
    IF (MOST .GT. 1) THEN
      J = 1
      DO I=1,NCLS
        IF (QLIST(I)) THEN
          AGRMNTS(J) = I
          J = J + 1
        ENDIF
      end DO

      !  CHECK FOR DUPLICATE IDENTIFIERS IN THE CLUSTER. DUPLICATES ARE
      !  NOT INDEPENDENT INFORMATION.  COUNT THE NUMBER OF INDEPENDENT
      !  DATA WITH THE VARIABLE UNIQUE
      UNIQUE = MOST
      DO J=1,MOST-1
        DO I=J+1,MOST
          IF (CMOT3(AGRMNTS(J)) .EQ. CMOT3(AGRMNTS(I))) THEN
            UNIQUE = UNIQUE - 1
          ENDIF
        end DO
      end DO
      DO LEV=LEV1(AGRMNTS(1)), LEV2(AGRMNTS(1))
        SUPOBS(LEV,1) = CLUS(LEV,1,AGRMNTS(1))
        SUPOBS(LEV,12)= CLUS(LEV,12,AGRMNTS(1))
        DO IT=1,ITEMS
          SUPOBS(LEV,IT+1) = 0.
          SUPOBS(LEV,IT+6) = 0.
          SUPERR(LEV,IT) = 0.
          QGO = .TRUE.
          DO J=1, MOST
            IF (OBSERR(LEV,IT,AGRMNTS(J)) .LT. 1.E-9) QGO = .FALSE.
          end DO
          IF (QGO) THEN
            DO J=1, MOST
              SUPERR(LEV,IT) = SUPERR(LEV,IT) + 1./OBSERR(LEV,IT,AGRMNTS(J))
              SUPOBS(LEV,IT+1) = SUPOBS(LEV,IT+1) + CLUS(LEV,IT+1,AGRMNTS(J))/OBSERR(LEV,IT,AGRMNTS(J))
              SUPOBS(LEV,IT+6)=SUPOBS(LEV,IT+6) + CLUS(LEV,IT+6,AGRMNTS(J))/OBSERR(LEV,IT,AGRMNTS(J))
            end DO
            SUPERR(LEV,IT) = 1./SUPERR(LEV,IT)
            SUPOBS(LEV,IT+1) = SUPOBS(LEV,IT+1)*SUPERR(LEV,IT)
            SUPOBS(LEV,IT+6) = SUPOBS(LEV,IT+6)*SUPERR(LEV,IT)

            !  IN ORDER TO AVOID REDUCING THE OBS ERROR DISPORPORTIONATELY
            !  TO THE ACCURACY OF DATA TYPE, LIMIT OBS ERROR REDUCTION TO
            !  A FACTOR OF 3.
            IF (UNIQUE .GT. 3) THEN
              SUPERR(LEV,IT) = 0.
              DO J=1,MOST
                SUPERR(LEV,IT) = SUPERR(LEV,IT) +          &
                                 OBSERR(LEV,IT,AGRMNTS(J))
              end DO
              SUPERR(LEV,IT) = SUPERR(LEV,IT)/(3.*MOST)
            ENDIF
            IF (UNIQUE .LT. 1) UNIQUE = 1
            IF (UNIQUE .LE. 2 .AND. UNIQUE .NE. MOST) THEN
              SUPERR(LEV,IT) = 0.
              DO J=1,MOST
                SUPERR(LEV,IT) = SUPERR(LEV,IT) +          &
                                 OBSERR(LEV,IT,AGRMNTS(J))
              end DO
              SUPERR(LEV,IT) = SUPERR(LEV,IT)/             &
                               real(MOST*UNIQUE)
            ENDIF
          ELSE
            SUPOBS(LEV,IT+1) = -5000.0
            SUPOBS(LEV,IT+6) = -5000.0
          ENDIF
        end DO
      end DO

      !  NEXT STEP: COMPUTE THE LAT, LONG AND TIME OF THE SUPER OBSERVATION
      FIRST = ICOORD(2,AGRMNTS(1))
      SLAT = 0
      SLONG = 0
      TIME = 0
      DO I=1,NCLS
        IF (QLIST(I)) THEN
          SLAT = SLAT + ICOORD(1,I)
          SLONG = SLONG + ICOORD(2,I)
          IF (ICOORD(2,I) .GT. FIRST+3000) SLONG = SLONG - 36000
          IF (ICOORD(2,I) .LT. FIRST-3000) SLONG = SLONG + 36000
          HOURS = (ICOORD(3,I)/100)*100
          DECIMAL = NINT(100.*(real(ICOORD(3,I) - HOURS)/60.))
          TIME = TIME + HOURS + DECIMAL
        ENDIF
      end DO

      LATI = NINT( real(SLAT)/real(MOST) + 0.05 )
      LONG = NINT( real(SLONG)/real(MOST) + 0.05 )
      IF (LONG .LT. 0) LONG = LONG + 36000
      IF (LONG .GE. 36000) LONG = LONG - 36000
      TEMPS = TIME/MOST

      SUPCOO(1) = LATI
      SUPCOO(2) = LONG
      HOURS = (TEMPS/100)*100
      MINUTES = NINT(60.*(0.01*(real(TEMPS - HOURS))))
      SUPCOO(3) = HOURS + MINUTES
      TEMPS = SUPCOO(3)
    ENDIF

    DO I=1,NCLS
      IF (QCOPY(I)) QLIST(I) = .TRUE.
    end DO

  end subroutine gensup

  !--------------------------------------------------------------------------
  ! brpused (private)
  !--------------------------------------------------------------------------
  subroutine brpused(MOT15,CMOT3,IDLTLO,OLDTOT,GALUSED, &
                     IOUTDER,IDTYP1,IDTYP2, &
                     QOBGLB,QOBRGN,QOAALT,QOASFC,QBDER,QBOA,   &
                     NPAIR,ISTAT)
    !
    !:Purpose:
    !
    !AUTEUR   - C. CHARETTE RPN JAN 92
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IDTYP1 ! IDTYP DES RAPPORTS A CONSIDERER
    integer, intent(in) :: IDTYP2 ! IDTYP DES RAPPORTS A CONSIDERER
    INTEGER, intent(in) :: GALUSED ! NOMBRE TOTAL DE STATIONS QUI ONT SERVI AU SUPOBS
    integer, intent(in) :: IOUTDER ! NUMERO D UNITE DU FICHIER DE DONNEES
    integer, intent(out) :: ISTAT ! CLE POUR STATUT DE L EXECUTION
    integer, intent(in) :: NPAIR ! NOMBRE DE PAIRES DE BLOC(DONNEE MARQ) A CONSIDERER
    integer, intent(in) :: OLDTOT ! NOMBRE TOTAL DE STATIONS AVANT LES SUPEROBS
    integer, intent(in) :: IDLTLO(4,OLDTOT) ! TABLEAU CONTENANT L ID, LAT, LON DE CHAQUE STATION CONTENUE DANS CMOT3
    integer, intent(in) :: MOT15(OLDTOT) ! VECTEUR CONTENANT DE L INFO SUR CHAQUE STATION QUI FAIT PARTIE D UN CLUSTER.
    logical, intent(in) :: QBDER ! CLE LOGIQUE(.T.-- BLOCS PREPARES PAR LE PGM DERIVA
    logical, intent(in) :: QBOA ! CLE LOGIQUE(.T.-- BLOCS PREPARES PAR L AO)
    logical, intent(in) :: QOAALT ! CLE LOGIQUE(.T.-- ANALYSE OBJECTIVE GLOBALE)
    logical, intent(in) :: QOASFC !
    logical, intent(in) :: QOBGLB ! CLE LOGIQUE(.T.-- OBS.PROVENANT D UNE PASSE GLOBALE)
    logical, intent(in) :: QOBRGN ! CLE LOGIQUE(.T.-- OBS.PROVENANT D UNE PASSE REGIONALE)
    character(len=9), intent(in) :: CMOT3(OLDTOT)   ! VECTEUR CONTENANT LE NOM DE CHAQUE STATION QUI FAIT PARTIE D UN CLUSTER.

    !Externals:
    integer, external :: MRFDEL,MRFLOC

    !Constants:
    integer, parameter :: MXELMM = MXELM
    integer, parameter :: MXVALL = 1
    integer, parameter :: MXNTT = 10000

    !Locals:
    INTEGER DX,DY,HANDLE,LATI,LONG,NSUP,SUP
    INTEGER DRCV,I,IER,ISTN,NXAUX,OARS,XAUX
    INTEGER OBSTIME
    INTEGER BKSTP,BKTYPA,BKTYPS
    INTEGER NP,NT
    INTEGER ID,LNAT,LTYP,LSTYP
    LOGICAL BTEST

    !include "bitdecl.cdk90"
    !
    !*      IF(GALUSED.GT.MXNTT) THEN
    !        WRITE(6,*)' BRPUSED-NOMBRE DE RAPPORTS A REGROUPER ',
    !     1            'TROP GRAND -GALUSED-MXNTT ',GALUSED,MXNTT
    !        ISTAT  = 0
    !        RETURN
    !      ENDIF

    !_____DETERMINER LES TYPES DE BLOC DE DONNEE A CONSIDERER
    IF(QBDER) THEN
      !_______BLOC ECRIT PAR DERIVATE
      IF(QOBGLB .AND. QOAALT) THEN
        BKTYPA = IBSET(KGALTIN,BITTYP)
        BKTYPS = KGALTIN
      ELSEIF(QOBRGN .AND. QOAALT) THEN
        BKTYPA = IBSET(KRALTIN,BITTYP)
        BKTYPS = KRALTIN
      ELSEIF(QOBGLB .AND. QOASFC) THEN
        BKTYPA = IBSET(KGSFCIN,BITTYP)
        BKTYPS = KGSFCIN
      ELSEIF(QOBRGN .AND. QOASFC) THEN
        BKTYPA = IBSET(KRSFCIN,BITTYP)
        BKTYPS = KRSFCIN
      ELSE
        WRITE(6,*) ' BRPUSED-***BKTYP NON DEFINI***-QOBGLB-',         &
                   'QOBRGN-QOAALT-QOASFC-QBDER-QBOA ', QOBGLB,QOBRGN, &
                   QOAALT,QOASFC,QBDER,QBOA
      ENDIF
    ENDIF

    IF(QBOA) THEN
      !_______BLOC ECRIT PAR DERIVATE
      IF(QOBGLB .AND. QOAALT) THEN
        BKTYPA = IBSET(KGALTOA,BITTYP)
        BKTYPS = KGALTOA
      ELSEIF(QOBRGN .AND. QOAALT) THEN
        BKTYPA = IBSET(KRALTOA,BITTYP)
        BKTYPS = KRALTOA
      ELSEIF(QOBGLB .AND. QOASFC) THEN
        BKTYPA = IBSET(KGSFCOA,BITTYP)
        BKTYPS = KGSFCOA
      ELSEIF(QOBRGN .AND. QOASFC) THEN
        BKTYPA = IBSET(KRSFCOA,BITTYP)
        BKTYPS = KRSFCOA
      ELSE
        WRITE(6,*) ' BRPUSED-***BKTYP NON DEFINI***-QOBGLB-',         &
                   'QOBRGN-QOAALT-QOASFC-QBDER-QBOA ', QOBGLB,QOBRGN, &
                   QOAALT,QOASFC,QBDER,QBOA
      ENDIF
    ENDIF

    BKSTP  = 0
    LTYP   = 0
    LNAT   = 0
    LSTYP  = 0
    LATI   = 0
    LONG   = 0
    DX     = 3600
    DY     = 1800
    HANDLE = 0
    SUP    = 0
    XAUX   = 0
    NSUP   = 0
    NXAUX  = 0
    NSUP   = 0
    HANDLE = 0
    DRCV   = GALUSED
    OARS   = 2**16 -1
    !      GFLGS  = 0
    !      GFLGS  = IBSET(GFLGS,MGEVAL)
    !      GFLGS  = IBSET(GFLGS,MGDER)
    !      ELEV   = 0
    !      CPREFIX = '^^A'
    !      CIDENT  = CSPUSD(1)
    !      CSUP    = CIDENT(1:3)
    !      CIDENT  = CPREFIX//CSUP//'000'
    !*
    !      IER = MRBINI(IOUTDER,BUFOUT,TEMPS,GFLGS,CIDENT,IDSUBP,LATI,LONG,
    !     1             DX,DY,ELEV,DRCV,DATE,OARS,RUNN,SUP,NSUP,XAUX,
    !     2             NXAUX)
    DO NP = 1,NPAIR
      !*
      !*_______INITIALISER LES ELEMENTS DE GROUPE
      !*
      !        DO 50 I = 1,MXELMM
      !          LSELM(I)   = -1
      !          GELDALT(I) = -1
      !          GELMALT(I) = -1
      !          QDIN(I)    = .FALSE.
      !          QMIN(I)    = .FALSE.
      !   50   CONTINUE
      !*
      !*_______INITIALISER LES TABLEAUX DE GROUPE
      !*
      !        DO 55 I = 1,MXELMM*MXVALL*MXNTT
      !          TBVAL(I)   = 2**NBITD - 1
      !          TBWRK(I)   = 2**NBITD - 1
      !          GDONALT(I) = XMSDATA
      !          GMARALT(I) = 0
      !   55   CONTINUE
      !
      NT     = 0
      HANDLE = 0
      !
      DO ISTN = 1,OLDTOT
        IF(.NOT.(BTEST(MOT15(ISTN),31))) cycle
        ID = IBITS(MOT15(ISTN),0,8)
        IF(ID.NE.IDTYP1 .AND. ID.NE.IDTYP2) cycle
        OBSTIME = IDLTLO(4,ISTN) - ((IDLTLO(4,ISTN)/100)/24)*2400
        HANDLE = MRFLOC(IOUTDER,HANDLE,CMOT3(ISTN),IDLTLO(1,ISTN), &
                        IDLTLO(2,ISTN),IDLTLO(3,ISTN),-1,          &
                        OBSTIME,SUP,NSUP)
        IF(HANDLE .LT. 0 ) THEN
          WRITE(6,*) ' BRPUSED-PROBLEME-RAPPORT PAS DISPONIBLE SUR LE', &
                     ' FICHIER DE DONNEES-ISTN-STN-LT-LO-temps-HANDLE ' &
                     ,ISTN,CMOT3(ISTN),(IDLTLO(I,ISTN),I=1,4),HANDLE
          ISTAT = 0
          RETURN
        ENDIF
        !*
        !*_________INITIALISER LES ELEMENTS D UN RAPPORT
        !*
        !          DO 195 I = 1,MXELMM
        !            ELDALT(I) = -1
        !            ELMALT(I) = -1
        !  195     CONTINUE
        !
        !*_________INITIALISER LES TABLEAUX D UN RAPPORT
        !*
        !          DO 190 I = 1,MXELMM*MXVALL
        !            DONALT(I) = XMSDATA
        !            MARALT(I) = 0
        !  190     CONTINUE
        !*
        !          IER = MRFGET(HANDLE,BUFIN)
        !          IER = MRBHDR(BUFIN,TEMPS,GFLGS,CIDENT,IDBURP,LATI,LONG,DX,DY,
        !     1               ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
        !*
        !*_________BLOC DE DONNEE
        !*
        !*          blk0 = 0
        !*          bkno = mrbloc(bufin,-1,-1,-1,blk0)
        !*          ier  = mrbprm(bufin,bkno,nelda,nvalda,ntda,bfam,bdesc,btypda,
        !*     1                  nbitd,bit0,datyp)
        !          NT   = NT + 1
        !          BLK0 = 0
        !          BKNO = MRBLOCX(BUFIN,BFAM,BDESC,NATDUNI,BKTYPA,BKSTP,BLK0)
        !          IF(BKNO.LE.0) THEN
        !            BKNO = MRBLOCX(BUFIN,-1,BDESC,NATDUNI,BKTYPS,BKSTP,BLK0)
        !            IF(BKNO.LE.0) THEN
        !              WRITE(6,*)'BRPUSED-PAS TROUVE BLOC:CIDENT-IDBURP-bfam-',
        !     1            'BKTYPA-BKTYPS-NATDUNI-BKSTP-QBDER-QBOA ',CIDENT,
        !     2                IDBURP,bfam,BKTYPA,BKTYPS,NATDUNI,BKSTP,QBDER,QBOA
        !              GO TO 200
        !            ENDIF
        !          ENDIF
        !*
        !          IER  = MRBPRM(BUFIN,BKNO,NELDA,NVALDA,NTDA,BFAM,BDESC,
        !     1                  BTYPDA,NBITD,BIT0,DATYP)
        !          IER  = MRBXTR(BUFIN,BKNO,LSELM,TBWRK)
        !        IER  = MRBDCL(LSELM,ELDALT,NELDA)
        !        IER  = MRBCVT(LSELM,TBWRK,DONALT,NELDA,NVALDA,NTDA,0)
        !*
        !*_________BLOC MARQUEUR
        !*
        !          BLK0 = 0
        !          BKNO = MRBLOCX(BUFIN,BFAM,BDESC,NATMUNI,BKTYPA,BKSTP,BLK0)
        !          IF(BKNO.LE.0) THEN
        !            BKNO = MRBLOCX(BUFIN,BFAM,BDESC,NATMUNI,BKTYPS,BKSTP,BLK0)
        !            IF(BKNO.LE.0) THEN
        !              WRITE(6,*)' BRPUSED -PAS TROUVE BLOC:BKTYPA-BKTYPS-',
        !     1                  'NATMUNI-BKSTP-QBDER-QBOA ',BKTYPA,BKTYPS,
        !     2                  NATMUNI,BKSTP,QBDER,QBOA
        !              GO TO 200
        !            ENDIF
        !          ENDIF
        !*
        !          IER  = MRBPRM(BUFIN,BKNO,NELMA,NVALDA,NTDA,BFAM,BDESC,
        !     1                  BTYPMA,NBITM,BIT0,DATYP)
        !          IER  = MRBXTR(BUFIN,BKNO,LSELM,MARALT)
        !          IER  = MRBDCL(LSELM,ELMALT,NELMA)
        !          CALL GRPUSED(ELDALT,ELMALT,DONALT,MARALT,NELDA,NELMA,NVALDA,
        !     1                 GDONALT,GMARALT,
        !     2                 TBVAL,MXELMM,MXVALL,MXNTT,LATI,LONG,TEMPS,
        !     3                 CIDENT,IDBURP,CSPUSD(NT),NT,XMSDATA,QDIN,QMIN)
        !*
        !*_________FIN D UN RAPPORT. EFFACER DU FICHIER SI NP = NPAIR
        !*
        IF(NP .EQ. NPAIR) IER = MRFDEL(HANDLE)

      end DO
      !
      !_______INITIALISER LES TABLEAUX DE GROUPE
      !
      !        DO 255 I = 1,MXELMM*MXVALL*MXNTT
      !          TBWRK(I)   = -1
      !  255   CONTINUE
      !
      !_______CALCULER LE NOMBRE D ELEMENTS RAPPORTES
      !
      !        NELDA = 0
      !        NELMA = 0
      !        DO 260 I = 1,MXELMM
      !          IF(QDIN(I)) NELDA = NELDA + 1
      !          IF(QMIN(I)) NELMA = NELMA + 1
      !  260   CONTINUE
      !
      !_______ENLEVER LES ELEMENTS NON RAPPORTES
      !
      !        BKNO = 0
      !        IER  = MRBCOL(GELDALT,LSELM,NELDA)
      !        IER  = MRBCVT(LSELM,TBWRK,WRK,NELDA,MXVALL,GALUSED,1)
      !        DATYP = 2
      !        IER  = MRBADD(BUFOUT,BKNO,NELDA,MXVALL,GALUSED,BFAM,BDESC,
      !     1                BTYPDA,NBITD,BIT0,DATYP,LSELM,TBWRK)
      !
      !        IER  = MRBCOL(GELMALT,LSELM,NELMA)
      !        DATYP = 2
      !        IER  = MRBADD(BUFOUT,BKNO,NELMA,MXVALL,GALUSED,BFAM,BDESC,
      !     1                BTYPMA,NBITM,BIT0,DATYP,LSELM,IWRK)
      !        DATYP = 0
      !        IER  = MRBADD(BUFOUT,BKNO,NELMA,MXVALL,GALUSED,BFAM,BDESC,
      !     1                BTYPMA,NBITM,BIT0,DATYP,LSELM,TBWRK)
      !
    end DO

    !      IER = MRFPUT(IOUTDER,0,BUFOUT)

  end subroutine brpused

  !--------------------------------------------------------------------------
  ! unpdata (private)
  !--------------------------------------------------------------------------
  subroutine unpdata(BOBS,ADATA,BFLAGS,OBSERR,ITEMS,LEV1,LEV2,MAXLEV,NUMREP)
    !
    !:Purpose:
    !
    !AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
    !
    !REVISION 001 - C. THIBEAULT OCT. 86
    !               CORRECTION D'UNE ERREUR DE TRONCATURE
    !               LORS DE LA COMPACTION
    !
    implicit none

    !Arguments:
    integer, intent(in)  :: ITEMS ! NOMBRE D'ITEMS
    integer, intent(in)  :: LEV1 ! PREMIER NIVEAU OBSERVE
    integer, intent(in)  :: LEV2 ! DERNIER NIVEAU OBSERVE
    integer, intent(in)  :: MAXLEV ! NOMBRE MAXIMUM DE NIVEAUX
    integer, intent(in)  :: NUMREP
    integer, intent(in)  :: BOBS(12,NUMREP) ! CHAMP A COMPACTER/DE-COMPACTER
    integer, intent(out) :: BFLAGS(2,MAXLEV) ! CHAMP D'INDICATEURS
    real,    intent(out) :: ADATA(MAXLEV,ITEMS) ! CHAMP DE DONNEES
    real,    intent(out) :: OBSERR(MAXLEV,ITEMS) ! CHAMP D'ERREURS D'OBSERVATION (DANS LE CAS OFFLEV, HAUTEUR D'OBSERVATION EN MB)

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

    !Locals:
    INTEGER L,LV1,LV2,IW1

    !_____DE-COMPACTER LES DONNEES
    LV1 = LEV1
    LV2 = LEV2
    IF (LV1 .EQ. 0) LV1 = LEV2
    IF (LV2 .EQ. 0) LV2 = LEV1

    IF ((LEV2+LEV1) .EQ. 0) THEN
      WRITE(6,*)'UNPDATA - LEV1, LEV2 = 0.... IMPOSSIBLE '
      RETURN
    ENDIF

    DO L=LV1,LV2
      IW1 = BOBS(1,L-LV1+1)
      ADATA(L,ITEMZ) = (IW1 - 500000.) * 0.01
      IW1 = BOBS(2,L-LV1+1)
      OBSERR(L,ITEMU) = IW1 * 0.01
      IW1 = BOBS(3,L-LV1+1)
      ADATA(L,ITEMU) = (IW1 - 500000.) * 0.01

      IW1 = BOBS(4,L-LV1+1)
      OBSERR(L,ITEMZ) = IW1 * 0.01
      IW1 = BOBS(5,L-LV1+1)
      OBSERR(L,ITEMV) = IW1 * 0.01
      IW1 = BOBS(6,L-LV1+1)
      ADATA(L,ITEMV) = (IW1 - 500000.) * 0.01

      IW1 = BOBS(7,L-LV1+1)
      OBSERR(L,ITEMH) = IW1 * 0.01
      IW1 = BOBS(8,L-LV1+1)
      OBSERR(L,ITEMT) = IW1 * 0.01
      IW1 = BOBS(9,L-LV1+1)
      ADATA(L,ITEMT) = (IW1 - 500000.) * 0.01

      IW1 = BOBS(10,L-LV1+1)
      BFLAGS(1,L) = IW1
      IW1 = BOBS(11,L-LV1+1)
      BFLAGS(2,L) = IW1
      IW1 = BOBS(12,L-LV1+1)
      ADATA(L,ITEMH) = (IW1 - 500000.) * 0.01
    end DO

  end subroutine unpdata

  !--------------------------------------------------------------------------
  ! sfbsup (private)
  !--------------------------------------------------------------------------
  subroutine sfbsup(ELDALT,ELMALT,BDATA,MARKER,NELDA,       &
                    SUPOBS,MAXLEV,ITEMS,DGRW,RDTODG,LONG,CITRES)
    !
    !:Purpose: TO PREPARE THE DATA ARRAY AND THE MARKER ARRAY OF A
    !          SUPEROB FOR OUTPUT TO A BURP RECORD
    !
    !AUTHOR   - B. BRASNETT  JAN. 1994
    !
    use burpElements_mod

    implicit none

    !Arguments:
    integer, intent(in)  :: ITEMS ! NOMBRE D'ITEMS
    integer, intent(in)  :: LONG ! LONGITUDE DE SUPEROB
    integer, intent(in)  :: MAXLEV ! NOMBRE MAXIMUM DE NIVEAUX
    integer, intent(out) :: NELDA ! NUMBER OF DATA ELEMENTS IN SUPEROB (BURP FORMAT)
    real,    intent(in)  :: DGRW ! ORIENTATION DE LA PROJECTION P.S.
    real,    intent(in)  :: RDTODG ! FACTEUR DE CONVERSION DEGRE-RADIAN
    character(len=4), intent(in) :: CITRES(ITEMS) ! LIST OF ITEMS TO USE IN THE ANALYSIS
    integer, intent(out) :: ELDALT(MXELM) ! LIST OF DATA ELEMENT DESCRIPTORS
    integer, intent(out) :: ELMALT(MXELM) ! LIST OF MARKER ELEMENT DESCRIPTORS
    integer, intent(out) :: MARKER(MXELM) ! MARKER ARRAY
    real,    intent(in)  :: SUPOBS(MAXLEV,2*ITEMS+2) ! DATA FOR SUPEROB
    real,    intent(out) :: BDATA(MXELM) ! DATA ARRAY

    !Constants:
    real,    parameter :: XMISS = -4999.
    integer, parameter :: DESCANO = 22192

    !Locals:
    INTEGER IWK,LEV,N
    REAL    DIR,DLON,U,V,VIT

    LEV = 1
    N = 0

    IF (SUPOBS(LEV,ITEMU+1).GT.XMISS .AND. SUPOBS(LEV,ITEMV+1) .GT. XMISS) THEN
      N = N + 1
      ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMSDR)
      ELMALT(N) = burpElements_ELEMENT(burpElements_ELMSDR) + burpElements_MARCON
      DLON = real(LONG) / 100.
      U = SUPOBS(LEV,ITEMU+1) / CONVV
      V = SUPOBS(LEV,ITEMV+1) / CONVV
      IF (U.EQ.0.0 .AND. V.EQ.0.0) THEN
        VIT = 0.0
        DIR = 0.0
      ELSE
        VIT = SQRT(U*U + V*V)
        IWK = NINT(VIT)
        VIT = real(IWK)
        DIR = DGRW - RDTODG*ATAN2(V,U) + DLON
        IF(DIR.LE.0.0) DIR = DIR + 360.
        IF(DIR.GT.360.)DIR = DIR - 360.
      ENDIF
      IWK = NINT(DIR)
      DIR = real(IWK)
      BDATA(N) = DIR
      MARKER(N) = IBSET(MARKER(N),MEOGEN)

      N = N + 1
      ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMSVT)
      ELMALT(N) = burpElements_ELEMENT(burpElements_ELMSVT) + burpElements_MARCON
      BDATA(N) = VIT
      MARKER(N) = IBSET(MARKER(N),MEOGEN)
    ENDIF
    IF (SUPOBS(LEV,ITEMZ+1).GT.XMISS) THEN
      N = N + 1
      ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMPN)
      ELMALT(N) = burpElements_ELEMENT(burpElements_ELMPN) + burpElements_MARCON
      BDATA(N) = SUPOBS(LEV,ITEMZ+1) / CONPP
      MARKER(N) = IBSET(MARKER(N),MEOGEN)
    ENDIF
    IF (SUPOBS(LEV,ITEMT+1).GT.XMISS) THEN
      N = N + 1
      IF (CITRES(ITEMT) .EQ. 'TS') THEN
        ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMTS)
        ELMALT(N) = burpElements_ELEMENT(burpElements_ELMTS) + burpElements_MARCON
        BDATA(N) = SUPOBS(LEV,ITEMT+1) + CONTT
      ELSEIF (CITRES(ITEMT) .EQ. 'TM') THEN
        ELDALT(N) = DESCANO
        ELMALT(N) = DESCANO + burpElements_MARCON
        BDATA(N) = SUPOBS(LEV,ITEMT+1)
      ENDIF
      MARKER(N) = IBSET(MARKER(N),MEOGEN)
    ENDIF
    IF (SUPOBS(LEV,ITEMH+1).GT.XMISS) THEN
      N = N + 1
      ELDALT(N)  = burpElements_ELEMENT(burpElements_ELMES)
      ELMALT(N) = burpElements_ELEMENT(burpElements_ELMES) + burpElements_MARCON
      BDATA(N) = SUPOBS(LEV,ITEMH+1)
      MARKER(N) = IBSET(MARKER(N),MEOGEN)
    ENDIF

    NELDA  = N

  end subroutine sfbsup

  !--------------------------------------------------------------------------
  ! brpsup (private)
  !--------------------------------------------------------------------------
  subroutine brpsup(ELDALT,ELMALT,DONIALT,MARIALT,NELDA,NELMA, &
                    NVALDA,SUPOBS,LV1,LV2,                     &
                    MAXLEV,ITEMS,DGRW,RDTODG,LONG)
    !
    !:Purpose:
    !
    !AUTEUR   - C. CHARETTE RPN JAN 92
    !
    use burpElements_mod

    implicit none

    !Arguments:
    integer, intent(in) :: ITEMS ! NOMBRE D ITEMS A CONSIDER
    integer, intent(in) :: LONG ! LONGITUDE DE SUPEROB
    integer, intent(in) :: LV1 ! NIVEAU INFERIEUR DU SUPEROB
    integer, intent(in) :: LV2 ! NIVEAU SUPERIEUR DU SUPEROB
    integer, intent(in) :: MAXLEV ! NOMBRE MAXIMUM DE NIVEAUX
    integer, intent(in) :: NELDA ! NOMBRE D ELEMENTS DE DONNEES
    integer, intent(in) :: NELMA ! NOMBRE D ELEMENTS DE MARQUEURS
    integer, intent(in) :: NVALDA ! NOMBRE DE NIVEAUX A CONSIDER
    integer, intent(in) :: ELDALT(NELDA) ! LISTE DES ELEMENTS DE DONNEES
    integer, intent(in) :: ELMALT(NELMA) ! LISTE DES ELEMENTS DE MARQUEURS
    integer, intent(out) :: MARIALT(NELMA,NVALDA) ! TABLEAU DES MARQUEURS
    real,    intent(in)  :: SUPOBS(MAXLEV,2*ITEMS+2) ! OBSERVATIONS DU SUPEROB
    real,    intent(out) :: DONIALT(NELDA,NVALDA) ! TABLEAU DES DONNEES
    real,    intent(in) :: DGRW ! ORIENTATION DE LA PROJECTION P.S.
    real,    intent(in) :: RDTODG !FACTEUR DE CONVERSION DEGRE-RADIAN

    !Constants:
    real, parameter :: XMISS = -4999

    !Locals:
    INTEGER IDADR,IDAES,IDAGZ,IDAPP,IDATT,IDAVT
    INTEGER IMADR,IMAES,IMAGZ,IMAPP,IMATT,IMAVT,IT
    INTEGER IWK,LEV,NIV
    REAL    DIR,DLON,U,V,VIT
    LOGICAL QDIR,QES,QGZ,QPP,QTT,QVIT

    IDAES  = -1
    IDADR  = -1
    IDAVT  = -1
    IDAPP  = -1
    IDATT  = -1
    IDAGZ  = -1
    IMAES  = -1
    IMADR  = -1
    IMAVT  = -1
    IMAPP  = -1
    IMATT  = -1
    IMAGZ  = -1
    QES    = .FALSE.
    QDIR   = .FALSE.
    QVIT   = .FALSE.
    QPP    = .FALSE.
    QTT    = .FALSE.
    QGZ    = .FALSE.

    !_____TROUVER LES INDEX DES ELEMENTS DU BLOC EN ALTITUDE
    DO IT = 1,NELDA
      IF(ELDALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMPP)) IDAPP = IT
      IF(ELDALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMGZ)) IDAGZ = IT
      IF(ELDALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMTT)) IDATT = IT
      IF(ELDALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMES)) IDAES = IT
      IF(ELDALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMDR)) IDADR = IT
      IF(ELDALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMVT)) IDAVT = IT
    end DO

    DO IT = 1,NELMA
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMGZ)+burpElements_MARCON) IMAGZ = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMPP)+burpElements_MARCON) IMAPP = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMTT)+burpElements_MARCON) IMATT = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMES)+burpElements_MARCON) IMAES = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMDR)+burpElements_MARCON) IMADR = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMVT)+burpElements_MARCON) IMAVT = IT
    end DO

    IF(IDAPP.NE.-1  ) QPP   = .TRUE.
    IF(IDAGZ.NE.-1  ) QGZ   = .TRUE.
    IF(IDATT.NE.-1  ) QTT   = .TRUE.
    IF(IDAES.NE.-1  ) QES   = .TRUE.
    IF(IDADR.NE.-1 ) QDIR  = .TRUE.
    IF(IDAVT.NE.-1 ) QVIT  = .TRUE.

    DLON = real(LONG) / 100.
    NIV = 0
    DO LEV = LV1,LV2
      NIV = NIV + 1
      DONIALT(IDAPP,NIV) = SUPOBS(LEV,12) / CONPP
      MARIALT(IMAPP,NIV) = IBSET(MARIALT(IMAPP,NIV),MEOGEN)

      IF(QDIR .AND. SUPOBS(LEV,ITEMU+1).GT.XMISS) THEN
        U = SUPOBS(LEV,ITEMU+1) / CONVV
        V = SUPOBS(LEV,ITEMV+1) / CONVV
        IF(U.EQ.0.0 .AND. V.EQ.0.0) THEN
          VIT = 0.0
          DIR = 0.0
        ELSE
          VIT = SQRT(U*U + V*V)
          IWK = NINT(VIT)
          VIT = real(IWK)
          DIR = DGRW - RDTODG*ATAN2(V,U) + DLON
          IF(DIR.LE.0.0) DIR = DIR + 360.
          IF(DIR.GT.360.)DIR = DIR - 360.
        ENDIF
        IWK = NINT(DIR)
        DIR = real(IWK)
        DONIALT(IDADR,NIV) = DIR
        MARIALT(IMADR,NIV) = IBSET(MARIALT(IMADR,NIV),MEOGEN)
        DONIALT(IDAVT,NIV) = VIT
        MARIALT(IMAVT,NIV) = IBSET(MARIALT(IMAVT,NIV),MEOGEN)
      ENDIF

      IF(QGZ .AND. SUPOBS(LEV,ITEMZ+1).GT.XMISS) THEN
        DONIALT(IDAGZ,NIV) = SUPOBS(LEV,ITEMZ+1) / CONGZ
        MARIALT(IMAGZ,NIV) = IBSET(MARIALT(IMAGZ,NIV),MEOGEN)
      ENDIF

      IF(QTT .AND. SUPOBS(LEV,ITEMT+1).GT.XMISS) THEN
        DONIALT(IDATT,NIV) = SUPOBS(LEV,ITEMT+1) + CONTT
        MARIALT(IMATT,NIV) = IBSET(MARIALT(IMATT,NIV),MEOGEN)
      ENDIF

      IF(QES .AND. SUPOBS(LEV,ITEMH+1).GT.XMISS) THEN
        DONIALT(IDAES,NIV) = SUPOBS(LEV,ITEMH+1)
        MARIALT(IMAES,NIV) = IBSET(MARIALT(IMAES,NIV),MEOGEN)
      ENDIF

    end DO

  end subroutine brpsup

  !--------------------------------------------------------------------------
  ! table (private)
  !--------------------------------------------------------------------------
  subroutine table(lSTREP,LSTTYP,LVRES,NTOT,NLEV)
    !
    !:Purpose: PRINTS A TABLE SHOWING THE NUMBER OF PIECES OF DATA
    !          SEEN BY THE ANALYSIS. THIS DATA IS CATAGORIZED ACCORDING
    !          TO ID TYPE, LEVEL AND ITEM.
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
    implicit none

    !Arguments:
    INTEGER, intent(in) :: NLEV ! NUMBER OF ANALYSIS LEVELS
    integer, intent(in) :: NTOT ! TOTAL NUMBER OF OBSERVATIONS (SUM OF ELEMENTS OF LSTTYP)
    INTEGER, intent(in) :: LSTTYP(MAXIDTP) ! ARRAY CONTAINING THE TOTALS (OF DATA) BY ID TYPE
    integer, intent(in) :: LSTREP(MAXIDTP,sfcoa_ITEMS,MAXLEV) ! ARRAY CONTAINING THE TOTALS (OF DATA) BY ID TYPE, LEVEL AND ITEM.
    INTEGER, intent(in) :: LVRES(NLEV) ! ARRAY CONTAINING THE ANALYSIS LEVELS

    !Constants:
    character(len=2), parameter :: CLSTITM(sfcoa_ITEMS) = (/ 'UU', 'WW', 'PN', 'TT', 'ES' /)

    !Locals:
    INTEGER IT,LEV,I,ITOT(sfcoa_ITEMS)

    WRITE(6,630) (LSTTYP(I),I=1,18)
    WRITE(6,632) (LSTTYP(I),I=19,36)
    WRITE(6,633) (LSTTYP(I),I=37,MAXIDTP),NTOT

    DO LEV=1,NLEV
      WRITE(6,691)
      WRITE(6,692)

      DO IT=2,sfcoa_ITEMS
        ITOT(IT) = 0
        DO I=1,24
          ITOT(IT) = ITOT(IT) + LSTREP(I,IT,LEV)
        end DO
        WRITE(6,693) LVRES(LEV),CLSTITM(IT),(LSTREP(I,IT,LEV),I=1,24)
      end DO

      WRITE(6,694)
      DO IT=2,sfcoa_ITEMS
        DO I=25,MAXIDTP
          ITOT(IT) = ITOT(IT) + LSTREP(I,IT,LEV)
        end DO
        WRITE(6,693) LVRES(LEV),CLSTITM(IT),(LSTREP(I,IT,LEV),I=25,MAXIDTP),ITOT(IT)
      end DO
    end DO

630 FORMAT('1NUMBER OF REPORTS ACTUALLY FOUND BY O. A., BY TYPE',/ &
           '0     TYPE  1 (LAND RAWINSONDE  )',I6,                 &
            /T7, 'TYPE  2 (SHIP RAWINSONDE  )',I6,                 &
            /T7, 'TYPE  3 (LAND PIBAL       )',I6,                 &
            /T7, 'TYPE  4 (SHIP PIBAL       )',I6,                 &
            /T7, 'TYPE  5 (LAND SURFACE     )',I6,                 &
            /T7, 'TYPE  6 (SHIP SURFACE     )',I6,                 &
            /T7, 'TYPE  7 (SATEM            )',I6,                 &
            /T7, 'TYPE  8 (SATOB            )',I6,                 &
            /T7, 'TYPE  9 (AIRCRAFT         )',I6,                 &
            /T7, 'TYPE 10 (ANAL BOGUS       )',I6,                 &
            /T7, 'TYPE 11 (REPAIR BOGUS     )',I6,                 &
            /T7, 'TYPE 12 (BUOYS            )',I6,                 &
            /T7, 'TYPE 13 (DRIFTING BUOYS   )',I6,                 &
            /T7, 'TYPE 14 (DROP SONDES      )',I6,                 &
            /T7, 'TYPE 15 (WSAT SST         )',I6,                 &
            /T7, 'TYPE 16 (SUPER SURFACE    )',I6,                 &
            /T7, 'TYPE 17 (AMSR SST         )',I6,                 &
            /T7, 'TYPE 18 (BATHY            )',I6)
 632  FORMAT('      TYPE 19 (AMDARS ACARS     )',I6, &
              /T7, 'TYPE 20 (TRMM SST         )',I6, &
              /T7, 'TYPE 21 (ATSR DAY         )',I6, &
              /T7, 'TYPE 22 (ATSR NIGHT       )',I6, &
              /T7, 'TYPE 23 (MCSST DAY        )',I6, &
              /T7, 'TYPE 24 (MCSST NIGHT      )',I6, &
              /T7, 'TYPE 25 (TESAC            )',I6, &
              /T7, 'TYPE 26 (MODIS 4u NIGHT   )',I6, &
              /T7, 'TYPE 27 (UNUSED           )',I6, &
              /T7, 'TYPE 28 (UNUSED           )',I6, &
              /T7, 'TYPE 29 (UNUSED           )',I6, &
              /T7, 'TYPE 30 (UNUSED           )',I6, &
              /T7, 'TYPE 31 (UNUSED           )',I6, &
              /T7, 'TYPE 32 (UNUSED           )',I6, &
              /T7, 'TYPE 33 (UNUSED           )',I6, &
              /T7, 'TYPE 34 (UNUSED           )',I6, &
              /T7, 'TYPE 35 (UNUSED           )',I6, &
              /T7, 'TYPE 36 (UNUSED           )',I6)
 633  FORMAT('      TYPE 37 (UNUSED           )',I6, &
              /T7, 'TYPE 38 (UNUSED           )',I6, &
              /T7, 'TYPE 39 (UNUSED           )',I6, &
              /T7, 'TYPE 40 (UNUSED           )',I6, &
              /T7, 'TYPE 41 (UNUSED           )',I6, &
              /T7, 'TYPE 42 (UNUSED           )',I6, &
              /T7, 'TYPE 43 (UNUSED           )',I6, &
              /T7, 'TYPE 44 (UNUSED           )',I6, &
              /T7, 'TYPE 45 (UNUSED           )',I6, &
              /T7, 'TYPE 46 (UNUSED           )',I6, &
              /T7, 'TYPE 47 (NONE OF THE ABOVE)',I6, &
              /T7, 'TYPE 48 (TOTAL            )',I6)

 693  FORMAT(1X,I5,1X,A2,24I5)
 691  FORMAT('-TYPE        1    2    3    4    5    6    7    8', &
                      '    9   10   11   12   13   14   15   16', &
                      '   17   18   19   20   21   22   23   24')
 692  FORMAT(1X)
 694  FORMAT('0TYPE       25   26   27   28   29   30   31   32', &
                      '   33   34   35   36   37   38   39   40', &
                      '   41   42   43   44   45   46   47   48')

  end subroutine table

  !--------------------------------------------------------------------------
  ! idtypoa (private)
  !--------------------------------------------------------------------------
  function idtypoa(IWRD) result(idtypout)
    !
    !:Purpose: CHANGE L IDTYP D'UN RAPPORT SELON BURP
    !          A CELUI SELON L OA
    !
    !AUTEUR   - C. CHARETTE  JUIN 91
    !
    !REVISION 001 - J. HALLE JANVIER 93
    !               DONNEES HUMSAT.
    !
    !REVISION 002 - J. HALLE JANVIER 94
    !               DONNEES AMDARS/ACARS.
    !
    !NOTES    - VOIR DOCUMENT "BURPCLE3.DOC" (BANCO)
    !           DE ROBERT MAILHOT (CMC)
    !           POUR DESCRIPTION DE IDTYP DE BURP
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: IWRD ! IDTYP DE BURP

    !Results:
    integer :: idtypout

    !Constants:
    INTEGER, parameter :: MXIDBRP = 46
    INTEGER, parameter :: IDBURP(MXIDBRP) = (/  12,  13,  14,  15,  16,  18,  32,  33,  34,  35,      &
                                                36,  37,  38,  42,  63,  64,  86,  88, 128, 131, 132, &
                                               135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, &
                                               146, 147, 149, 150, 151, 152, 153, 157, 158, 159,      &
                                               160, 161, 162, 176 /)
    INTEGER, parameter :: IDOA(MXIDBRP) = (/ 5,   6,  13,   5,   5,  13,   3,   4,   2,   1,      &
                                             2,  14,   4,  19,  18,  25,   7,   8,   9,  16,  15, &
                                             1,   1,   3,   1,   2,   2,   4,   2,   5,   5,  18, &
                                             5,  12,   5,  10,  10,  11,  11,  19,  18,   2,      &
                                             2,   4,   2,   5 /)

    !Locals:
    INTEGER I, IDTYP, INDEX

    IDTYP = 0
    INDEX = -1

    DO I = 1,MXIDBRP
      IF(IWRD .EQ. IDBURP(I)) THEN
        INDEX = I
        GO TO 20
      ENDIF
    end DO

   20 IDTYP = IDOA(INDEX)

    !_____BAD FLAG
    IF (IWRD.EQ.0 .OR. IDTYP.LE.0 .OR. INDEX.EQ.-1) IDTYP = 63

    IDTYPOUT = IDTYP

  end function idtypoa

  !--------------------------------------------------------------------------
  ! facreg (private)
  !--------------------------------------------------------------------------
  subroutine facreg(EMOD,BCOORD,NREPTOT,CNOMVAR,IUFLD)
    !
    !:Purpose: FOR INPUT ON REGIONAL GRID, INTERPOLATE THE BACKGROUND ERROR TO
    !          THE OBSERVATION LOCATIONS AND STORE IN ARRAY EMOD
    !
    !AUTHOR   - B. BRASNETT  October 2001
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: NREPTOT ! NUMBER OF OBSERVATIONS
    integer, intent(in) :: IUFLD ! UNIT NUMBER OF FIELD TO BE READ
    INTEGER, intent(in) :: BCOORD(3,5,*) ! ARRAY OF STATION COORDINATES
    REAL,    intent(out) :: EMOD(NREPTOT) ! AMPLIFICATION FACTOR FOR THE BACKGROUND ERROR INTERPOLATED TO STATIONS
    CHARACTER(len=4), intent(in) :: CNOMVAR !NAME OF FIELD TO BE READ

    !Externals:
    integer, external :: FSTINF,FSTPRM,FSTLIR,EZQKDEF,EZSETOPT,GDLLSVAL

    !Locals:
    INTEGER IER,IREC,IP2,IP3,LEVEL,DATYP,NBITS,NIX,NJX,NKX
    INTEGER IG1,IG2,IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3
    INTEGER STIME,SVALID,NPAS,DIM,NI,NJ,NK,ISTN,GDGEM
    CHARACTER(len=1)  :: CGRTYP,CTYP
    CHARACTER(len=4)  :: CNOM
    CHARACTER(len=12) :: CETIK
    REAL, allocatable :: XLAT(:),XLON(:),TAR(:),ZGEM(:)

    IF (NREPTOT .GT. 0) THEN
      allocate(XLAT(NREPTOT))
      allocate(XLON(NREPTOT))
      allocate(TAR(NREPTOT))
    ENDIF

    !_____STORE COORDINATES OF TARGET POINTS IN VECTORS XLAT, XLON
    DO ISTN = 1,NREPTOT
      XLAT(ISTN) = 0.01*real(BCOORD(1,2,ISTN)/100 - 9000)
      XLON(ISTN) = 0.01*real(BCOORD(1,3,ISTN)/100)
    end DO

    IREC = FSTINF(IUFLD,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CNOMVAR)
    IF (IREC .LT. 0) THEN

      !_____FILE EMPTY, ABORT
      WRITE (6,610)CNOMVAR,IUFLD
610   FORMAT('FIELD ',A4,' NOT FOUND ON UNIT NUMBER',I6)
    ELSE
      IER = FSTPRM(IREC,STIME,SVALID,NPAS,NIX,NJX,NKX,NBITS,DATYP, &
                   LEVEL,IP2,IP3,CTYP,CNOM,CETIK,CGRTYP,IG1,IG2,   &
                   IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      DIM = NIX*NJX
      allocate(ZGEM(DIM))
      IER = FSTLIR(ZGEM,IUFLD,NIX,NJX,NKX,-1,' ',-1,-1,-1,CTYP,CNOM)

      !_______DEFINE INPUT GRID
      GDGEM = EZQKDEF(NIX,NJX,CGRTYP,IG1,IG2,IG3,IG4,IUFLD)
      IER = EZSETOPT('INTERP_DEGREE','LINEAR')
      IF (NREPTOT .GT. 0) THEN
        IER = GDLLSVAL(GDGEM,TAR,ZGEM,XLAT,XLON,NREPTOT)
      ENDIF
      DO ISTN = 1,NREPTOT
        EMOD(ISTN) = TAR(ISTN)*TAR(ISTN)
      end DO
      deallocate(ZGEM)
    ENDIF

    IF (NREPTOT .GT. 0) THEN
      deallocate(XLAT)
      deallocate(XLON)
      deallocate(TAR)
    ENDIF

  end subroutine facreg

  !--------------------------------------------------------------------------
  !  (private)
  !--------------------------------------------------------------------------
  subroutine linkob(BOBS,BRES,MOT15,BCOORD,NOEMAJ,LSTREP,LSTTYP, &
                    LVRES,NLEV,WIDTKM,CMOT3,NUMREP,IDLTLO,       &
                    DGRW,D60KM,PI,PJ,NREPTOT)
    !
    !:Purpose:
    !
    !AUTHOR   - B. BRASNETT JUN 87
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: NLEV ! NUMBER OF ANALYSIS LEVELS
    integer, intent(inout) :: NREPTOT ! TOTAL NUMBER OF REPORTS IN BOBS AND BRES
    integer, intent(in) :: NUMREP ! DIMENSION SPECIFIED AS AN EXECUTION-TIME PARAMETER FOR ARRAYS OF OBSERVATIONS
    INTEGER, intent(inout) :: BCOORD(3,5,NREPTOT) ! VARIOUS INFO FOR REPORTS (LAT-LON-X-Y-LINK)
    integer, intent(inout) :: NOEMAJ(NMAJ*NMAJ,3,3) ! COORDINATE AND OTHER INFORMATION FOR MAJOR NODES
    INTEGER, intent(inout) :: BOBS(12,*) ! PACKED OBSERVATIONS(SEE PACDATA FOR DESCRIPTION)
    integer, intent(inout) :: BRES(12,*) ! PACKED RESIDUALS
    INTEGER, intent(in) :: LSTREP(MAXIDTP,sfcoa_ITEMS,MAXLEV) ! ARRAY CONTAINING TOTALS OF DATA BY ID TYPE, LEVEL, AND ITEM
    integer, intent(in) :: LSTTYP(MAXIDTP) ! ARRAY CONTAINING TOTALS OF OBSERVATIONS BY ID TYPE
    INTEGER, intent(in) :: LVRES(MAXLEV) ! ANALYSIS LEVELS
    INTEGER, intent(inout) :: IDLTLO(4,NREPTOT) ! TABLE CONTAINING ID,LAT,LON OF EACH STATION IN BCOORD BOBS AND BRES
    INTEGER, intent(in) :: MOT15(NREPTOT) ! ELEMENTS OF ARRAY MOT15 HAVE A 1 TO 1 CORRESPONDANCE WITH THE ELEMENTS IN ARRAY BCOORD. MOT15 CONTAINS THE FLAG INDICATING WHETHER AN OBSERVATION WILL BE RETAINED.
    real,    intent(in) :: DGRW ! ANGLE BETWEEN X-AXIS AND GREENWICH
    real,    intent(in) :: D60KM ! GRIDLENGTH IN KM AT 60N
    real,    intent(in) :: PI ! X COORDINATE OF NORTH POLE
    real,    intent(in) :: PJ ! Y COORDINATE OF NORTH POLE
    real,    intent(in) :: WIDTKM ! IS HALF THE SIZE OF THE MAJOR GRID (KM)
    CHARACTER(len=9), intent(inout) :: CMOT3(NUMREP) !STNID DE CHAQUE STATION SELECTIONNEE

    !Locals:
    INTEGER I,J,IBOB,ICOO,IPOSIT,ISTN,LEV1,LEV2
    INTEGER K0,K1,K2,K3
    REAL    DLT,DLO
    REAL    XS,YS,XN,YN

    ICOO = 0
    IBOB = 1

    DO ISTN = 1,NREPTOT
      IF (.NOT.BTEST(MOT15(ISTN),31)) THEN
        ICOO = ICOO + 1
        CMOT3(ICOO)    = CMOT3(ISTN)
        IDLTLO(1,ICOO) = IDLTLO(1,ISTN)
        IDLTLO(2,ICOO) = IDLTLO(2,ISTN)
        IDLTLO(3,ICOO) = IDLTLO(3,ISTN)
        IDLTLO(4,ICOO) = IDLTLO(4,ISTN)

        CALL GETCOO(BCOORD,NREPTOT,ISTN,LEV1,LEV2,DLT,DLO,IPOSIT)
        DO I=1, LEV2-LEV1+1
          BOBS(1,IBOB+I-1) = BOBS(1,IPOSIT+I-1)
          BOBS(2,IBOB+I-1) = BOBS(2,IPOSIT+I-1)
          BOBS(3,IBOB+I-1) = BOBS(3,IPOSIT+I-1)
          BOBS(4,IBOB+I-1) = BOBS(4,IPOSIT+I-1)
          BOBS(5,IBOB+I-1) = BOBS(5,IPOSIT+I-1)
          BOBS(6,IBOB+I-1) = BOBS(6,IPOSIT+I-1)
          BOBS(7,IBOB+I-1) = BOBS(7,IPOSIT+I-1)
          BOBS(8,IBOB+I-1) = BOBS(8,IPOSIT+I-1)
          BOBS(9,IBOB+I-1) = BOBS(9,IPOSIT+I-1)
          BOBS(10,IBOB+I-1) = BOBS(10,IPOSIT+I-1)
          BOBS(11,IBOB+I-1) = BOBS(11,IPOSIT+I-1)
          BOBS(12,IBOB+I-1) = BOBS(12,IPOSIT+I-1)
          BRES(1,IBOB+I-1) = BRES(1,IPOSIT+I-1)
          BRES(2,IBOB+I-1) = BRES(2,IPOSIT+I-1)
          BRES(3,IBOB+I-1) = BRES(3,IPOSIT+I-1)
          BRES(4,IBOB+I-1) = BRES(4,IPOSIT+I-1)
          BRES(5,IBOB+I-1) = BRES(5,IPOSIT+I-1)
          BRES(6,IBOB+I-1) = BRES(6,IPOSIT+I-1)
          BRES(7,IBOB+I-1) = BRES(7,IPOSIT+I-1)
          BRES(8,IBOB+I-1) = BRES(8,IPOSIT+I-1)
          BRES(9,IBOB+I-1) = BRES(9,IPOSIT+I-1)
          BRES(10,IBOB+I-1) = BRES(10,IPOSIT+I-1)
          BRES(11,IBOB+I-1) = BRES(11,IPOSIT+I-1)
          BRES(12,IBOB+I-1) = BRES(12,IPOSIT+I-1)
        end DO

        !_________COPY BCOORD THEN REPLACE THE INDEX IN BCOORD WITH
        !         THE NEW VALUE
        DO I=1,3
          DO J=1,5
            BCOORD(I,J,ICOO) = BCOORD(I,J,ISTN)
          end DO
        end DO
        BCOORD(1,1,ICOO) = IBOB
        IBOB = IBOB + LEV2 - LEV1 + 1
        IF (DLO .GT. 180.) DLO= DLO -360.

        !_________COMPUTE  X,Y COORDINATE FROM LAT LON
        CALL XYFLL( XN, YN, MAX(-89.,DLT), DLO, 1000., DGRW,1)
        CALL XYFLL( XS, YS, MIN(89.,DLT), DLO, 1000., -DGRW,2)

        !_________LINK OBSERVATIONS TO A MAJOR NODE
        !
        IF (ABS(XN) .LT. WIDTKM .AND. ABS(YN) .LT. WIDTKM) THEN
          K0 = int( XN / D60KM + PI )
          K1 = int( YN / D60KM + PJ )
          K2 = K0+NMAJ*(K1-1)
          K3 = NOEMAJ(K2,2,2)
          NOEMAJ(K2,2,2)= ICOO
          NOEMAJ(K2,1,3)= IOR(2,NOEMAJ(K2,1,3))
          K0 = NINT(XN * 10. + 500000.)
          K1 = NINT(YN * 10. + 500000.)
          BCOORD(2,3,ICOO) = K3
          BCOORD(2,4,ICOO) = K1
          BCOORD(2,5,ICOO) = K0
        ENDIF

        IF (ABS(XS) .LT. WIDTKM .AND. ABS(YS) .LT. WIDTKM) THEN
          K0 = int( XS / D60KM + PI )
          K1 = int( YS / D60KM + PJ )
          K2 = K0+NMAJ*(K1-1)
          K3 = NOEMAJ(K2,3,2)
          NOEMAJ(K2,3,2)= ICOO
          NOEMAJ(K2,1,3)= IOR(8,NOEMAJ(K2,1,3))
          K0 = NINT(XS * 10. + 500000.)
          K1 = NINT(YS * 10. + 500000.)
          BCOORD(3,3,ICOO) = K3
          BCOORD(3,4,ICOO) = K1
          BCOORD(3,5,ICOO) = K0
        ENDIF
      ENDIF
    end DO

    WRITE(6,600)NREPTOT, ICOO
    NREPTOT = ICOO

    CALL TABLE(LSTREP,LSTTYP,LVRES,NREPTOT,NLEV)

600 FORMAT(' END OF LINKOB. NREPTOT CHANGED FROM:',I7,' TO',I7)

  end subroutine linkob

  !--------------------------------------------------------------------------
  ! linkbrp (private)
  !--------------------------------------------------------------------------
  subroutine linkbrp(BUFIN,LNMX,CMOT3,IDLTLO,NREPTOT,ITEMP,IOUTDER,ISTAT)
    !
    !:Purpose:
    !
    !AUTEUR   - C. CHARETTE  RPN NOV 91
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: ITEMP ! UNIT NUMBER OF SCRATCH FILE HOLDING BURP RECORDS
    integer, intent(in) :: IOUTDER ! NUMERO D UNITE DU FICHIER DERIVATE DE SORTIE
    integer, intent(out) :: ISTAT ! INDICATEUR D ERREUR D EXECUTION
    integer, intent(in) :: LNMX ! LONGUEUR DE BUFIN
    integer, intent(in) :: NREPTOT ! NOMBRE DE STATIONS DANS LE FICHIER PIVOT
    INTEGER, intent(out) :: BUFIN(LNMX) ! TABLEAU CONTENANT UN ENREGISTREMENT DE BURP
    integer, intent(in) :: IDLTLO(4,NREPTOT) ! STNID,LAT,LON DES STATIONS SUR LE FICHIER PIVOT
    CHARACTER(len=9), intent(in) :: CMOT3(NREPTOT) ! LISTE DES STNID DES STATIONS SUR LE FICHIER PIVOT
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
    !Externals:
    integer, external :: MRFGET,MRFLOC,MRFPUT

    !Locals:
    INTEGER HANDLE,NSUP,SUP,DUM1
    INTEGER I,IER,ISTN,NXAUX,XAUX

    HANDLE = 0
    SUP    = 0
    XAUX   = 0
    NSUP   = 0
    NXAUX  = 0
    NSUP   = 0
    HANDLE = 0

    DO ISTN = 1,NREPTOT
      DUM1 = IDLTLO(4,ISTN) - ((IDLTLO(4,ISTN)/100)/24)*2400
      HANDLE = MRFLOC(ITEMP,HANDLE,CMOT3(ISTN),IDLTLO(1,ISTN), &
                      IDLTLO(2,ISTN),IDLTLO(3,ISTN),-1,        &
                      DUM1,SUP,NSUP)

      !_______ESSAYER LA RECHERCHE A PARTIR DU DEBUT DU FICHIER
      IF(HANDLE .LT. 0 ) THEN
        DUM1 = IDLTLO(4,ISTN) - ((IDLTLO(4,ISTN)/100)/24)*2400
        HANDLE = MRFLOC(ITEMP,0,CMOT3(ISTN),IDLTLO(1,ISTN), &
                        IDLTLO(2,ISTN),IDLTLO(3,ISTN),-1,   &
                        DUM1,SUP,NSUP)
      ENDIF

      IF(HANDLE .LT. 0 ) THEN
        WRITE(6,600) ISTN,CMOT3(ISTN),(IDLTLO(I,ISTN),I=1,3),DUM1
600     FORMAT('LINKBRP-REPORT NOT AVAILABLE ON BURP FILE. ',   &
               'ISTN=',I9,', ID=',A9,', IDTYP=',I3,', LAT=',I6, &
               ', LONG=',I6,', TIME=',I5.4)
        ISTAT = 0
        RETURN
      ENDIF

      IER = MRFGET(HANDLE,BUFIN)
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
    end DO

    !_____NOW COPY THE RESUME RECORD
    !
    HANDLE = MRFLOC(ITEMP,0,'>>*******',-1,-1,-1,-1,-1,SUP,NSUP)
    IER    = MRFGET(HANDLE,BUFIN)
    IER = MRFPUT(IOUTDER,0,BUFIN)

  end subroutine linkbrp

  !--------------------------------------------------------------------------
  ! getcoo (private)
  !--------------------------------------------------------------------------
  subroutine getcoo(BCOORD,NREPTOT,ISTN,LL1,LL2,DLAT,DLON,INITPT)
    !
    !:Purpose: DECODES AND UNPACKS OSERVATIONS OR RESIDUALS,
    !          OBSERVATIONAL ERRORS, FLAGS, AND RELEVANT INFORMATION
    !          FOR STATION  ISTN  .
    !
    !AUTEUR   -  C CHARETTE RPN DEC 84
    !
    !REVISION 001 - C. THIBEAULT  MAI 91
    !               DOCUMENTATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: ISTN ! STATION NUMBER
    integer, intent(in) :: NREPTOT ! TOTAL NUMBER OF REPORTS
    integer, intent(out) :: LL1 ! LOWEST LEVEL OF THE SOUNDING
    integer, intent(out) :: LL2 ! HIGHEST LEVEL OF THE SOUNDING
    integer, intent(out) :: INITPT ! ADDRESS OF THE START OF THE DATA FOR THIS STATION IN THE PACKED ARRAY
    integer, intent(in) :: BCOORD(3,5,NREPTOT) ! PACKED RELEVANT INFORMATION ON EACH STATION
    real,    intent(out) :: DLAT ! LATITUDE IN DEGREES (+VE N.H.)
    real,    intent(out) :: DLON ! LONGITUDE IN DEGREES(0-360 EASTWARD)

    !Locals:
    INTEGER LAT,LON,L1,L2

    !_____UNPACK DATA AT STATION
    LAT = BCOORD(1,2,ISTN)
    LON = BCOORD(1,3,ISTN)
    L1  = BCOORD(2,1,ISTN)
    L2  = BCOORD(3,1,ISTN)

    DLAT  = .0001*LAT - 90.
    DLON  = .0001*LON
    INITPT= BCOORD(1,1,ISTN)

    LL1   = L1
    LL2   = L2

    !_____LET LL1 AND LL2 BE ASSIGNED LEVEL FOR OFF LEVEL REPORTS
    !     REPORTS
    !     OBSERVATION LEVEL IS BELOW ASSIGNED LEVEL (L2)WHEN L1=0
    !     OBSERVATION LEVEL IS ABOVE ASSIGNED LEVEL (L1)WHEN L2=0
    IF (LL1 .EQ. 0) LL1 = LL2
    IF (LL2 .EQ. 0) LL2 = LL1

  end subroutine getcoo

  !--------------------------------------------------------------------------
  ! reside (private)
  !--------------------------------------------------------------------------
  subroutine reside(BRES,BOBS,AVG,BCOORD,LVRES,XLAT,XLON,FLD,DGRW,         &
                    RAOBER,SATOBER,IUTRL,NPACK,NLRES,NI,NJ,NUMREP,NREPTOT, &
                    ADATA,BFLAGS,OBSERR,NLBAND,QNOTRL,LFCST,QBND,CITRES,   &
                    IKOD,IHMPS,X,Y,XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS,ISTAT)
    !
    !:Purpose: COMPUTES RESIDUALS FOR ALL STATIONS, LEVELS AND ITEMS
    !
    !AUTHOR   - P.SARRAZIN  JAN 77
    !
    !REVISION 001 - D. W. SHANTZ  JUN 77 (GAUSSIAN GRID O. A. )
    !         002 - H. MITCHELL AND C. THIBEAULT  MAR 83  FTN5
    !         003 - H. MITCHELL AND C. THIBEAULT  AUG 83  INTRODUCE
    !               VARIABLE DIMENSIONS AND GENERAL CLEAN-UP.
    !         004 - M. VALIN AND C. THIBEAULT  OCT 84
    !               RESTRUCTURE AND OPTIMIZE O.A.
    !
    !REVISION 005 - CHARETTE  FEV 88
    !               BOUCLE EXTERNE SUR LES HEMISPHERES POUR
    !               CALCULER LES RESIDUS DE VENT SELON LA P.S.
    !               APPROPRIEE.
    !REVISION 006 - B.BRASNETT DEC 88
    !               ERREUR D'OBSERVATION DES PNM
    !
    !REVISION 007 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !REVISION 008 - C. CHARETTE MAI 92
    !               ENLEVER LE PARAMETRE ICUT DANS APPEL A TRIAL
    !REVISION 009 - J. HALLE FEVRIER 93
    !               POINTEUR FICHIER PIVOT
    !REVISION 010 - B.BRASNETT APR 93
    !               OBSERVATION ERROR FOR ES (SURFACE ANAL)
    !
    use bitFlags_mod
    implicit none

    !Arguments:
    integer, intent(in)  :: IUTRL ! FILE UNIT NO. FOR THE TRIAL FIELD
    integer, intent(in)  :: NI ! DIMENSIONS OF THE TRIAL FIELD
    integer, intent(in)  :: NJ ! DIMENSIONS OF THE TRIAL FIELD
    integer, intent(in)  :: NPACK ! PACKING RATIO
    integer, intent(in)  :: NUMREP !  NOMBRE MAXIMUM DE RAPPORTS A ACCEPTER
    integer, intent(in)  :: NREPTOT ! NOMBRE DE RAPPORTS ACCEPTES
    integer, intent(in)  :: NLRES ! NOMBRE DE NIVEAUX DE RESIDUS A CONSIDERER
    integer, intent(in)  :: NLBAND ! NO. OF LATITUDE BANDS
    integer, intent(in)  :: LFCST ! HOUR
    integer, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    integer, intent(in)  :: BCOORD(3,5,NREPTOT) ! VARIOUS INFO. ON STATIONS (LAT-LON-X-Y-LINK)
    integer, intent(in)  :: LVRES(NLRES) ! LISTE DES NIVEAUX DE RESIDUS EN MB
    integer, intent(out) :: BOBS(12,NUMREP) ! PACKED OBSERVATIONS (SEE PACDATA FOR DESCRIPTION)
    integer, intent(out) :: BRES(12,NUMREP) ! PACKED RESIDUALS (SEE PACDATA FOR DESCRIPTION)
    real,    intent(out) :: ADATA(MAXLEV,sfcoa_ITEMS)
    real,    intent(out) :: OBSERR(MAXLEV,sfcoa_ITEMS)
    integer, intent(out) :: BFLAGS(2,MAXLEV)
    real,    intent(in)  :: AVG(NLRES,NLBAND,sfcoa_ITEMS) ! BIAS OF RESIDUALS
    real,    intent(out)  :: FLD(NI,NJ,5) ! WORK FIELD FOR TRIAL
    real,    intent(in)  :: DGRW ! ORIENTATION DE LA GRILLE MAJEURE
    real,    intent(in)  :: RAOBER((NLRES*(NLRES+1))/2,NLBAND,ITEMS4) ! OBSERVATIONAL ERRORS FOR RAWINSONDES
    real,    intent(in)  :: SATOBER((NLRES*(NLRES+1))/2,NLBAND,ITEMS4) ! OBSERVATIONAL ERRORS FOR SATELLITES
    real,    intent(in)  :: XLAT(NI,NJ) ! LATITUDES
    real,    intent(in)  :: XLON(NI,NJ) !LONGITUDES
    logical, intent(in)  :: QBND ! LOGICAL KEY, TRUE  = BOUNDARY ADJUSTMENT, FALSE = NO ADJUSTMENT
    logical, intent(out) :: QNOTRL ! NO TRIAL FLD KEY
    integer, intent(out) :: IKOD !
    integer, intent(out) :: IHMPS !
    real,    intent(out) :: X(NX)
    real,    intent(out) :: Y(NY)
    integer, intent(out) :: XIG1
    integer, intent(out) :: XIG2
    integer, intent(out) :: XIG3
    integer, intent(out) :: XIG4
    real,    intent(inout) :: XFAC
    real,    intent(inout) :: ROOTS(MAXROOT)
    character(len=1), intent(in) :: CGTPTRL
    character(len=1), intent(out) :: CGTYPX
    character(len=4), intent(in) :: CITRES(sfcoa_ITEMS) ! LIST OF ITEMS TO USE IN THE ANALYSIS

    !Constants:
    real,    parameter :: XMISS  = -1000000.
    real,    parameter :: XMISST = -4999.
    logical, parameter :: QLSTSYM(5) = (/.TRUE. , .TRUE. , .TRUE. , .TRUE. , .TRUE. /)

    !Locals:
    INTEGER IDTYP,IFL0,IFL1,IFL2,INITPT
    INTEGER ISTN,IT,JFL0,JFL1,JFL2
    INTEGER I,IHEM, NLEVHU, NLV
    INTEGER K0,LEV,L1,LL1,L2,LL2
    INTEGER BFLAGS2,XFLAG
    REAL    DLAT,DLON,TRFLD
    REAL    OBSOFF(MAXLEV,sfcoa_ITEMS),OFFNIV(MAXLEV,sfcoa_ITEMS)
    LOGICAL QOFFLEV

    !_____CALCULER LE NOMBRE DE NIVEAUX DE LA VARIABLE DE L'HUMIDITE
    NLEVHU = 0
    DO I=1,NLRES
      IF(LVRES(I) .GE. LIMLVHU) NLEVHU = NLEVHU + 1
    end DO

    DO IT  = 1,sfcoa_ITEMS
      DO LEV = 1,MAXLEV
        OBSOFF(LEV,IT) = XMISS
        OFFNIV(LEV,IT) = 0.
      end DO
    end DO

    !*        IF (IHEM.EQ.2 .AND. XLAT.LT.0.0 .OR.
    !*     1      IHEM.EQ.3 .AND. XLAT.GE.0.0    ) GO TO 50
    !*        X0   = (IX0 - 500000) * .1
    !*        Y0   = (IY0 - 500000) * .1
    !**
    !*        CALL UNPDATA(BRES(1,INX0),ADATA,BFLAGS,OBSERR,ITEMS,
    !*     1               LL1,LL2,MAXLEV,NREP)
    !
    !_____LOOP OVER ALL ITEMS  (PRESENTLY U,V,Z,T,HU)
    !     PROCESS U AND V TOGETHER
    DO IHEM = 1,2
      QNOTRL = .FALSE.
      DO IT=2,sfcoa_ITEMS
        IF (CITRES(IT) .EQ. 'YY') cycle
        IFL1 = 1
        IFL2 = 2
        JFL1 = 3
        JFL2 = 4

        CALL TRIAL(AVG,XLAT,XLON,FLD(:,:,IFL1),FLD(:,:,JFL1),LVRES,       &
                   IT,CITRES,IUTRL,1,NI,NJ,NPACK,DGRW,QNOTRL,QLSTSYM(IT), &
                   NLRES,NLBAND,LFCST,QBND,IHEM,ISTAT,FLD(:,:,5),         &
                   IKOD,IHMPS,X,Y,XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)

        IF(ISTAT.EQ.0) THEN
          WRITE(6,*) 'APPEL A TRIAL DANS RESIDE'
          RETURN
        ENDIF
        IF(QNOTRL) RETURN

        !_________START PROCESSING LEVELS
        NLV = NLRES
        IF(IT .EQ. ITEMH) NLV = NLEVHU

        BFLAGS2 = 0
        DO LEV = 1,NLV
          IF(LEV .NE. NLV) then
            CALL TRIAL(AVG,XLAT,XLON,FLD(:,:,IFL2),FLD(:,:,JFL2),       &
                       LVRES,IT,CITRES,IUTRL,LEV+1,NI,NJ,NPACK,DGRW,    &
                       QNOTRL,QLSTSYM(IT),NLRES,NLBAND,LFCST,QBND,IHEM, &
                       ISTAT,FLD(:,:,5),IKOD,IHMPS,X,Y,                 &
                       XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)
          end IF

          IF(ISTAT.EQ.0) THEN
            WRITE(6,*) 'APPEL A TRIAL DANS RESIDE'
            RETURN
          ENDIF

          IF(QNOTRL) RETURN

          !___________START PROCESSING STATIONS
          DO ISTN=1,NREPTOT
            QOFFLEV = .FALSE.
            L1 = BCOORD(2,1,ISTN)
            L2 = BCOORD(3,1,ISTN)
            INITPT = BCOORD(1,1,ISTN)

            LL1 = L1
            LL2 = L2

            !_____________FOR OFF-LEVEL REPORTS WE WANT TO SET LL1 AND LL2 TO
            !             BE ABLE TO DO THE VERTICAL INTERPOLATION.
            !
            !             1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
            !                ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
            !
            !             2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
            !                ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
            IF (LL1 .EQ. 0) THEN
              LL1 = L2-1
              LL2 = LL1
            ENDIF

            IF (LL2 .EQ. 0) THEN
              LL2 = LL1
            ENDIF

            IF (LEV .GE. LL1 .AND. LEV .LE. LL2) THEN

              IF(L1.EQ.0 .OR. L2.EQ.0) QOFFLEV = .TRUE.

              !_______________GET LAT - LONG COORDINATES OF STATION
              K0 = BCOORD(1,2,ISTN)
              DLAT = 0.0001*K0 - 90.0
              IF(DLAT.LT.-0.0001 .AND. IHEM.EQ. 1) cycle
              IF(DLAT.GE.-0.0001 .AND. IHEM.EQ. 2) cycle
              K0 = BCOORD(1,3,ISTN)
              DLON = 0.0001*K0
              !_______________UNPACK OBSERVATION
              CALL UNPDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR, &
                           sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)

              IF(QOFFLEV) THEN
                CALL UNPDATA(BOBS(1,INITPT+LEV-LL1),OBSOFF,BFLAGS,OFFNIV,sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)
                !                  write(6,*)' reside-istn-lev-lv(lev)-nivo-obs orig ',
                !     a                      'l1,l2,ll1,ll2,it ',
                !     1                      istn,lev,lvres(lev),OFFNIV(lev,1),
                !     2                      (obsoff(lev,i),i=1,items),l1,l2,ll1,ll2,it
                IF(OBSOFF(LEV,IT).LT.XMISST) THEN
                  XFLAG = 0
                  CALL MVBITS (BOBBOG,0,7,XFLAG,7*MAX(0,(IT-2)))
                  BFLAGS(2,LEV) = IOR(BFLAGS(2,LEV),XFLAG)
                ENDIF
              ENDIF

              IDTYP = IBITS(BFLAGS(1,LEV),0,6)
              IF ( IDTYP.LT.1 .OR. IDTYP.GT.MAXIDTP.OR.ADATA(LEV,IT).LT.XMISST) THEN
                ADATA(LEV,IT)  = XMISS
                OBSERR(LEV,IT) = 0.0
                OBSOFF(LEV,IT) = XMISS
                IF (IT .EQ. 2) THEN
                  ADATA(LEV,1)  = XMISS
                  OBSERR(LEV,1) = 0.0
                  OBSOFF(LEV,1) = XMISS
                ENDIF
              ELSE
                CALL DORES(FLD(1,1,IFL1),FLD(1,1,IFL2),RAOBER,SATOBER,  &
                           DLAT,DLON,IDTYP,IT,LEV,NLRES,LVRES,NLBAND,   &
                           L1,L2,NI,NJ,TRFLD,OBSOFF,CITRES,sfcoa_ITEMS, &
                           ADATA,BFLAGS,OBSERR,CGTPTRL,DGRW,IKOD,IHMPS,XFAC,ROOTS,ISTAT)
                IF (ISTAT .EQ. 0) THEN
                  WRITE(6,*) 'APPEL A DORES DANS RESIDE'
                  RETURN
                ENDIF
                IF (IT.EQ.2) THEN
                  CALL DORES(FLD(1,1,JFL1),FLD(1,1,JFL2),RAOBER,       &
                             SATOBER,DLAT,DLON,IDTYP,1,LEV,NLRES,      &
                             LVRES,NLBAND,L1,L2,NI,NJ,TRFLD,OBSOFF,    &
                             CITRES,sfcoa_ITEMS,ADATA,BFLAGS,OBSERR,CGTPTRL,DGRW,IKOD,IHMPS,XFAC,ROOTS,ISTAT)
                  IF (ISTAT .EQ. 0) THEN
                    WRITE(6,*) 'APPEL A DORES DANS RESIDE'
                    RETURN
                  ENDIF
                ENDIF

                IF (CITRES(IT) .EQ. 'PN') THEN
                  IF(TRFLD .LT. 1000. .AND. ADATA(LEV,ITEMZ) .LT. 0.0 &
                       .AND. (IDTYP .EQ.  5 .OR. IDTYP .EQ.  6 .OR.   &
                              IDTYP .EQ. 12 .OR. IDTYP .EQ. 13))      &
                              BFLAGS(1,LEV) = IBSET(BFLAGS(1,LEV),9)
                ENDIF
                IF (CITRES(ITEMZ) .EQ. 'PN') THEN
                  IF (IT .EQ. ITEMV) THEN
                    IF ((IDTYP .EQ. 6 .OR. IDTYP .EQ. 12) .AND. OBSERR(LEV,IT) .NE. 0.0) THEN
                      OBSERR(LEV,ITEMU) = 32.0
                      OBSERR(LEV,ITEMV) = 32.0
                    ENDIF
                  ENDIF

                  IF (IT .EQ. ITEMH) THEN
                    OBSERR(LEV,IT) = 4.50
                  ENDIF
                ENDIF

                !_________________CONDITIONS POUR TEST ASYMMETRIQUE A 1000MB POUR
                !                 BATEAUX ET BOUEES
                IF ((IDTYP.EQ.2 .OR. IDTYP.EQ.6 .OR. IDTYP.EQ.12 .OR. IDTYP.EQ.13) .AND.   &
                     (CITRES(IT).EQ.'GZ') .AND. (LVRES(LEV).EQ.1000) .AND. (TRFLD .LT. 0.) &
                     .AND. (ADATA(LEV,ITEMZ) .LT. 0.)) then
                  BFLAGS(1,LEV) = IBSET(BFLAGS(1,LEV),9)
                end IF
              ENDIF
              !_______________PACK RESIDUALS AND ASSOCIATED OBSERVATION ERRORS
              !               AND FLAGS
              IF (CITRES(IT) .EQ. 'PN') OBSERR(LEV,IT) = 0.5
              IF (CITRES(IT) .EQ. 'UV') OBSERR(LEV,IT) = 2.75
              IF (CITRES(IT) .EQ. 'SD') OBSERR(LEV,IT) = 6.0
              IF (CITRES(IT) .EQ. 'DM') OBSERR(LEV,IT) = 1.0

              CALL PACDATA(BRES(1,INITPT+LEV-LL1),ADATA,BFLAGS,OBSERR, &
                           sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)

              !_______________ECRIRE LES OBSERVATIONS EXTRAPOLEES DANS BOBS
              IF(QOFFLEV) THEN
                !                  write(6,*)' reside-istn-lev-lv(lev)-nivo-obs xtrp ',
                !     a                      'l1,l2,ll1,ll2,it ',
                !     1                      istn,lev,lvres(lev),offniv(lev,1),
                !     2                      (obsoff(lev,i),i=1,items),l1,l2,ll1,ll2,it
                CALL PACDATA(BOBS(1,INITPT+LEV-LL1),OBSOFF,BFLAGS, &
                             OFFNIV,sfcoa_ITEMS,LEV,LEV,MAXLEV,NUMREP)
              ENDIF
            ENDIF

            !_____________NEXT  STATION
          end DO

          IFL0 = IFL1
          IFL1 = IFL2
          IFL2 = IFL0
          JFL0 = JFL1
          JFL1 = JFL2
          JFL2 = JFL0

          !___________NEXT LEVEL
        end DO

        !_________NEXT ITEM
      end DO

      !_______NEXT HEMISPHERE
    end DO

  620 FORMAT (//' WARNING, DEFAULT OBS ERRORS HAVE BEEN USED, VALUES ON DISK MAY BE BAD OR FILE IS MISSING'//)
  630 FORMAT ('0',A10,'OBS ERROR VARIANCES')
  640 FORMAT ('0  LEVEL',6X,11I7,//,16X,11F7.2)
  650 FORMAT ('0     ERROR     OFF LEVELS NOT PROCESSED PROPERLY',2I10)
  665 FORMAT(' APPLYING ASYMMETRIC TEST TO OBSERVATION AT LAT=',F5.2,', LONG=',F6.2,', OBSERVED RESIDUAL=',F5.2)

  end subroutine reside

  !--------------------------------------------------------------------------
  ! trial (private)
  !--------------------------------------------------------------------------
  subroutine trial(AVG,XLAT,XLON,FLD,FLD2,LVRES,IT,CITRES,      &
                   IUTRL,LEV,NNI,NNJ,NPACK,DGRW,QNOTRL,QLSTSYM, &
                   NLRES,NLBAND,LFCST,QBND,IHEM,ISTAT,WKFLD,    &
                   IKOD,IHMPS,X,Y,XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)
    !
    !:Purpose:
    !
    !AUTHOR   - P.SARRAZIN  JAN 77
    !
    !REVISION 001 - D. W. SHANTZ  JUN 77 (GAUSSIAN GRID O. A.)
    !
    !         002 - H. MITCHELL AND C. THIBEAULT  NOV 83
    !               INTRODUCE VARIABLES DIMENSION AND GENERAL CLEAN-UP
    !
    !         003 - M. VALIN AND C. THIBEAULT  OCT 84
    !               RESTRUCTURE AND OPTIMIZE O.A.
    !
    !REVISION 004 - C CHARETTE  FEV 88
    !               APPELS A GGWROT SELON IHEM
    !               ECRITURE DES CHAMPS D'ESSAI QUAND IHEM = 1
    !               (APRES BNDADJ ET BIAS )DANS LES COORDONNEES
    !               LAT LON POUR U,V. AU LIEU DE P.S. COMME AVANT.
    !
    !REVISION 005 - C. THIBEAULT  AVR 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    !REVISION 006 - C. CHARETTE MAI 92
    !               ENLEVER LE PARAMETRE ICUT DANS APPEL A FSTECR
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IHEM ! HEMISPHERE, 1=NORTH  2=SOUTH
    integer, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    integer, intent(in) :: IT ! ITEM NUMBER
    integer, intent(in) :: IUTRL ! FILE UNIT NO. FOR THE TRIAL FIELD
    integer, intent(in) :: LEV ! LEVEL NUMBER
    integer, intent(in) :: LFCST ! LENGTH OF FORECAST
    integer, intent(in) :: NNI ! DIMENSIONS OF THE TRIAL FIELDS
    integer, intent(in) :: NNJ ! DIMENSIONS OF THE TRIAL FIELDS
    integer, intent(in) :: NPACK ! PACKING RATIO
    integer, intent(in) :: NLRES ! NUMBER OF LEVELS OF RESIDUAL
    integer, intent(in) :: NLBAND ! NUMBER OF LATITUDE BANDS
    integer, intent(in) :: LVRES(:) ! LIST OF LEVELS
    real,    intent(in) :: DGRW ! ANGLE BETWEEN THE X-AXIS AND GREENWICH
    real,    intent(in) :: AVG(NLRES,NLBAND,sfcoa_ITEMS) ! BIAS OF RESIDUALS
    real,    intent(out) :: FLD(:,:) ! TRIAL FIELD USED FOR V,GZ,T,TD
    real,    intent(out) :: FLD2(:,:) ! TRIAL FIELD USED FOR U
    real,    intent(in) :: WKFLD(:,:) ! CHAMP DE TRAVAIL
    real,    intent(in) :: XLAT(NNI,NNJ) ! LATITUDES
    real,    intent(in) :: XLON(NNI,NNJ) ! LONGITUDES
    logical, intent(in) :: QBND ! LOGICAL SWITCH, TRUE  = BOUNDARY ADJUSTMENT, FALSE = NO ADJUSTMENT
    logical, intent(in) :: QLSTSYM ! LOGICAL SWITCH, .TRUE.  = SYMMETRICAL, .FALSE. = ANTI=SYMMETRICAL
    logical, intent(inout) :: QNOTRL ! LOGICAL SWITCH, .TRUE.  = TRIAL MISSING
    integer, intent(out) :: IKOD !
    integer, intent(out) :: IHMPS !
    real,    intent(out) :: XFAC
    real,    intent(out) :: ROOTS(MAXROOT)
    real,    intent(out) :: X(NX)
    real,    intent(out) :: Y(NY)
    integer, intent(out) :: XIG1
    integer, intent(out) :: XIG2
    integer, intent(out) :: XIG3
    integer, intent(out) :: XIG4
    character(len=1), intent(in)  :: CGTPTRL
    character(len=1), intent(out) :: CGTYPX
    CHARACTER(len=4), intent(in)  :: CITRES(sfcoa_ITEMS) ! NOM DES ITEMS A CONSIDER (CAR *2)

    !Locals:
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBIT,SWA,UBC
    INTEGER iIndex,jIndex,IER,IGX1,IGX2,IGX3,IGX4,IPX3,IR,IREC
    INTEGER LAT1,LAT2,LEVX,LFCSIN
    INTEGER NI,NJ,NKX,NXX
    INTEGER IGX12,IGX22,IGX32,IGX42,IPX32,IREC2,LEVX2
    INTEGER LFCSIN2,NI2,NJ2,NKX2,NXX2
    INTEGER DATIN,DATIN2,DXX,DXX2
    REAL    AV,DLAT,FACT
    CHARACTER(len=12) :: CETIKIN,CETIK2
    CHARACTER(len=4)  :: CNOMX,CNOMX2
    CHARACTER(len=1)  :: CIGRTYX,CIGTYX2,CTYPIN,CTYPIN2

    !_____READ TRIAL FIELD (5) U,V,Z,T,HU
    !     DO WINDS SEPARATELY (V-COMP. IN FLD(I,J,1), U-COMP. IN FLD(I,J,2))
    !     CONVERT WINDS TO POLAR STEREOGRAPHIC COMPONENTS
    !
    !     CHECK FOR MISSING TRIAL FIELDS AND DATE AND LABEL NOT MATCHING
    !     IF IREC IS LESS THAN ZERO FIELD IS MISSING
    !     CALL FSTPRM IF LABEL OR DATE DOES NOT MATCH
    IREC = FSTINF(IUTRL,NI,NJ,NKX,-1,' ',LVRES(LEV),LFCST,-1,' ',CITRES(IT))
    IF (IREC.GE.0 .AND. NI.EQ.NNI .AND. NJ.EQ.NNJ) THEN
      IER = FSTPRM(IREC,DATIN,DXX,NXX,NI,NJ,NKX,NBIT,DTYP,LEVX,   &
                   LFCSIN,IPX3,CTYPIN,CNOMX,CETIKIN,CIGRTYX,IGX1, &
                   IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    ELSE
      QNOTRL = .TRUE.
      RETURN
    ENDIF

    IR = FSTLIR(FLD,IUTRL,NI,NJ,NKX,-1,CETIKIN,LEVX,LFCSIN,-1,CTYPIN,CNOMX)

    !_____READ U
    IF (IT .EQ. ITEMV) THEN
      IREC2 = FSTINF(IUTRL,NI2,NJ2,NKX2,-1,' ',LVRES(LEV),LFCST,-1,' ',CITRES(ITEMU))
      IF (IREC2.GE.0 .AND. NI2.EQ.NNI .AND. NJ2.EQ.NNJ) THEN
        IER = FSTPRM(IREC2,DATIN2,DXX2,NXX2,NI2,NJ2,NKX2,NBIT,DTYP, &
                     LEVX2,LFCSIN2,IPX32,CTYPIN2,CNOMX2,CETIK2,     &
                     CIGTYX2,IGX12,IGX22,IGX32,IGX42,SWA,LNG,DLTF,  &
                     UBC,EXT1,EXT2,EXT3)
      ELSE
        QNOTRL = .TRUE.
        RETURN
      ENDIF

      IR = FSTLIR(FLD2,IUTRL,NI2,NJ2,NKX2,-1,CETIK2,LEVX2,LFCSIN2,-1,CTYPIN2,CNOMX2)
    ENDIF

    !_____FAIRE LES OPERATION SUIVANTES SEULEMENT A LA PREMIERE PASSE
    !     DANS TRIAL (IE LORSQUE IHEM .EQ. 1)
    !     ET SEULEMENT POUR L'ANALYSE HEM/GLOBALE.
    IF( IHEM.EQ.1 .AND. CGTPTRL.NE.'Z') THEN   ! BIAS BNDABJ ECRIRE
      !_____ADD BIAS TO OTHER TRIAL FIELDS
      DO iIndex = 1,NI
        do jIndex = 1,NJ
          DLAT = XLAT(iIndex,jIndex)
          CALL LATID (FACT,LAT1,LAT2,DLAT,NLBAND)
          AV = (1.0-FACT)*AVG(LEV,LAT1,IT)+FACT*AVG(LEV,LAT2,IT)

          !_________BECAUSE ANTI SYMMETRY HAS BEEN ASSUMED ON ITEMV TRIAL FLDS
          !         WE ASSUME THE SAME THING FOR THE BIAS WHEN DLAT IS NEGATIVE
          IF (IT.EQ.ITEMV .AND. DLAT.LT.0.) AV = -AV
          FLD(iIndex,jIndex) = FLD(iIndex,jIndex) + AV

          IF (IT .EQ. ITEMV) THEN
            AV = (1.0-FACT)*AVG(LEV,LAT1,ITEMU)+FACT*AVG(LEV,LAT2,ITEMU)
            FLD2(iIndex,jIndex) = FLD2(iIndex,jIndex) + AV
          ENDIF
        end DO
      end DO

      IF (QBND) CALL BNDADJ(FLD,XLAT,NI*NJ,IT,LEV)
      !_______WARNING IF PACKING IS NEEDED, A WORK ARRAY MUST BE PROVIDED
      IER = FSTECR(FLD,WKFLD,NPACK,IUTRL,DATIN,DXX,NXX,     &
                   NI,NJ,1,LVRES(LEV),LFCST,0,CTYPIN,CNOMX, &
                   CETIKIN,CIGRTYX,IGX1,IGX2,IGX3,IGX4,1,.TRUE.)
      IF (IT.EQ.ITEMV.AND.QBND) CALL BNDADJ(FLD2,XLAT,NI*NJ,ITEMU,LEV)

      IF( IT.EQ.ITEMV) THEN
        IER = FSTECR(FLD2,WKFLD,NPACK,IUTRL,DATIN,DXX2,NXX2,      &
                     NI2,NJ2,1,LVRES(LEV),LFCST,0,CTYPIN2,CNOMX2, &
                     CETIK2,CIGTYX2,IGX12,IGX22,IGX32,IGX42,1,    &
                     .TRUE.)
      ENDIF    !  U
    ENDIF      ! BIAS BNDADJ ECRIRE

    !_____INTERPOLATE WIND COMPONENTS TO POLAR STEREOGRAPHIC GRID AND
    !     SETUP FIELDS FOR INTERPOLATION
    IF ((CIGRTYX.EQ.'L' .OR. CIGRTYX.EQ.'G' .OR. CIGRTYX.EQ.'A' .OR.              &
         CIGRTYX.EQ.'B' .OR. CGTYPX .EQ. 'E'.OR. CGTYPX .EQ.'F').AND. IT.EQ.ITEMV &
         .AND. .NOT.(CGTPTRL.EQ. 'Z' .AND. (CGTYPX .EQ. 'N' .OR. CGTYPX .EQ. 'S'))) THEN
      IF(IHEM .EQ. 1 ) THEN                ! VENT SUR PS NORD
        CALL GGWROT(FLD2,FLD,XLON,NNI,NNJ,DGRW,1)
      ELSEIF(IHEM .EQ. 2 ) THEN            ! VENT SUR PS SUD
        CALL GGWROT(FLD2,FLD,XLON,NNI,NNJ,-DGRW+180.,2)
      ENDIF
      IF(.NOT. QNOTRL) THEN
        CALL INTHOR1(FLD2,NNI,NNJ,IUTRL,IGX1,IGX2,IGX3,IGX4,QLSTSYM,IKOD,IHMPS,ISTAT, &
                     X,Y,XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)
        IF (ISTAT .EQ. 0) THEN
          WRITE(6,*) 'APPEL A INTHOR1 DANS TRIAL'
          RETURN
        ENDIF
      ENDIF
    ENDIF

    IF(.NOT. QNOTRL) THEN
      CALL INTHOR1(FLD,NNI,NNJ,IUTRL,IGX1,IGX2,IGX3,IGX4,QLSTSYM,IKOD,IHMPS,ISTAT, &
                   X,Y,XIG1,XIG2,XIG3,XIG4,CGTPTRL,CGTYPX,XFAC,ROOTS)
      IF (ISTAT .EQ. 0) THEN
        WRITE(6,*) 'APPEL A INTHOR1 DANS TRIAL'
        RETURN
      ENDIF
    ENDIF

  end subroutine trial

  !--------------------------------------------------------------------------
  ! ggwrot (private)
  !--------------------------------------------------------------------------
  subroutine ggwrot(UG,VG,XLON,NI,NJ,DGRW,IHEM)
    !
    !:Purpose:
    !
    !AUTHOR   - R. DALEY - NOV 75
    !
    !REVISION 001 - D.W. SHANTZ - MAR 76
    !
    !         002 - M. VALIN - OCT 84
    !
    !REVISION 003 - C CHARETTE  FEV 88
    !               PARAMETRE IHEM POUR CONTROLER LE SIGNE DE
    !               XLON (+VE - NORD  -VE - SUD)
    !
    !REVISION 004 - C. THIBEAULT  AOU 91
    !               CONVERSION UNIX
    !
    implicit none

    !Arguments:
    integer, intent(in) :: NI ! DIMENSIONS OF UG-VG
    integer, intent(in) :: NJ ! DIMENSIONS OF UG-VG
    integer, intent(in) :: IHEM ! HEMISPHERE (=1-NORD  =2-SUD)
    real,    intent(in) :: DGRW ! ANGLE BETWEEN X-AXIS AND GREENWICH
    real,    intent(inout) :: UG(NI,NJ) ! EAST-WEST WIND COMPONENTS
    real,    intent(inout) :: VG(NI,NJ) ! NORTH-SOUTH WIND COMPONENTS
    real,    intent(in) :: XLON(NI,NJ) ! LONGITUDES

    !Constants:
    real, parameter :: PIE = ACOS(-1.)
    real, parameter :: DGTORD = PIE / 180.

    !Locals:
    INTEGER I,J
    REAL    A2,COSLON,DLON,SINLON,UGT,VGT

    A2 = PIE/2. + DGRW*DGTORD

    DO I=1,NI
      DO J=1,NJ
        DLON = DGTORD*XLON(I,J)
        IF(IHEM.EQ.2) DLON = - DLON
        DLON = DLON + A2
        SINLON = SIN(DLON)
        COSLON = COS(DLON)
        UGT = UG(I,J) * COSLON - VG(I,J) * SINLON
        VGT = UG(I,J) * SINLON + VG(I,J) * COSLON
        UG(I,J) = UGT
        VG(I,J) = VGT
      end DO
    end DO

  end subroutine ggwrot

  !--------------------------------------------------------------------------
  ! latid (private)
  !--------------------------------------------------------------------------
  subroutine latid(FACTOR,LAT1,LAT2,DLAT,NLBAND)
    !
    !:Purpose: FACTEUR D'INTERPOLATION DES BANDES
    !           - CALCULE LE FACTEUR D'INTERPOLATION
    !           - DETERMINE LES BANDES INFERIEURE ET SUPERIEURE
    !
    !AUTEUR   - M. VALIN  RPN OCT 1984
    !
    !NOTE: LES BANDES SONT EN ORDRE DE COLATITUDE (N-S)
    implicit none

    !Arguments:
    integer, intent(out) :: LAT1 ! BANDE INFERIEURE
    integer, intent(out) :: LAT2 ! BANDE SUPERIEURE
    integer, intent(in) :: NLBAND ! NOMBRE DE BANDES SUR LE GLOBE
    real,    intent(out) :: FACTOR !  FACTEUR D'INTERPOLATION
    real,    intent(in) :: DLAT ! LATITUDE (+VE HN,-VE HS)


    !Locals:
    REAL   WIDE, COLAT, XMOD

    COLAT  = 90. - DLAT
    WIDE   = 180. / NLBAND
    LAT1   = MIN(int(COLAT/WIDE),NLBAND)
    XMOD   = COLAT - (LAT1)*WIDE
    FACTOR = XMOD/WIDE -.5

    IF(FACTOR.LT.0) THEN
      FACTOR = FACTOR + 1.0
    ELSE
      LAT1 = LAT1 + 1
    ENDIF

    LAT2 = MIN(NLBAND,LAT1 + 1)
    LAT1 = MAX(1,LAT1)

  end subroutine latid

  !--------------------------------------------------------------------------
  ! bndadj (private)
  !--------------------------------------------------------------------------
  subroutine bndadj(FLD,XLAT,NINJ,ITEM,LEVEL)
    !
    !:Purpose:
    !
    !AUTEUR   - P. SARRAZIN  JAN 77
    !
    !REVISION 001 - D. W. SHANTZ  JUN 77 (GAUSSIAN GRID O. A.)
    !
    !REVISION 002 - H. MITCHELL  C. CHARETTE  NOV 85
    !               CHANGED FROM COLATITUDE TO LATITUDE
    !
    !REVISION 003 - C. THIBEAULT  AVR 91
    !               NETTOYAGE ET DOCUMENTATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: ITEM ! NUMERO DE L'ITEM
    integer, intent(in) :: LEVEL ! NIVEAU
    integer, intent(in) :: NINJ ! DIMENSIONS DES CHAMPS
    real, intent(inout) :: FLD(NINJ) ! CHAMP NON AJUSTE (ENTREE), CHAMP AJUSTE     (SORTIE)
    real,    intent(in) :: XLAT(NINJ) ! LATITUDES DES RANGEES DE LA GRILLE

    !Constants:
    real, parameter :: ADJ(5) = (/0.01,0.01,0.01,0.01,0.2/)
    real, parameter :: CLAT   = 10.0
    real, parameter :: DGTORD = ACOS(-1.) / 180.
    real, parameter :: CNORM(5,11) = reshape( [ 0.0  ,    0.0  ,       10.  ,      25.4   ,    15.  , &
                                                0.0  ,    0.0  ,      150.  ,      17.6   ,    15.  , &
                                                0.0  ,    0.0  ,      313.  ,       9.6   ,    15.  , &
                                                0.0  ,    0.0  ,      584.  ,      -6.0   ,    15.  , &
                                                0.0  ,    0.0  ,      755.  ,     -16.6   ,    15.  , &
                                                0.0  ,    0.0  ,      964.  ,     -32.0   ,    16.  , &
                                                0.0  ,    0.0  ,     1089.  ,     -42.0   ,    20.  , &
                                                0.0  ,    0.0  ,     1237.  ,     -54.0   ,    25.  , &
                                                0.0  ,    0.0  ,     1417.  ,     -67.3   ,    30.  , &
                                                0.0  ,    0.0  ,     1655.  ,     -78.2   ,    30.  , &
                                                0.0  ,    0.0  ,     2051.  ,     -78.2   ,    30. ], (/5, 11/))

    !Locals:
    INTEGER I
    REAL    ALPH,B,DLAT

    B = CNORM(ITEM,LEVEL)

    DO I=1,NINJ
      DLAT = ABS(XLAT(I))
      ALPH = ADJ(ITEM)*0.5*(1.+TANH((CLAT-DLAT)*DGTORD*7.))

      FLD(I)= (1.0-ALPH)* FLD(I) + ALPH * B
    end DO

  end subroutine bndadj

  !--------------------------------------------------------------------------
  ! dores (private)
  !--------------------------------------------------------------------------
  subroutine dores(FLD1,FLD2,RAOBER,SATOBER,DLAT,DLON,IDTYP,      &
                   ITM,LEV,NLEV,LVRES,NLBAND,L1,L2,NI,NJ,RSTRP,   &
                   OBSOFF,CITRES,ITS,ADATA,BFLAGS,OBSERR,CGTPTRL, &
                   DGRW,IKOD,IHMPS,XFAC,ROOTS,ISTAT)
    !
    !:Purpose: CALCULER LE RESIDU ET L'ERREUR D'OBSERVATION
    !          POUR UN ITEM A UN CERTAIN NIVEAU
    !
    !AUTEUR   - M. VALIN ET C. THIBEAULT  OCT 84
    !
    !REVISION 001 - C CHARETTE AVR 87
    !               LIMITE DE CHAMP D'ESSAI DE 'ES' A 0-30
    !REVISION 002 - C.CHARETTE DEC 88
    !               INTRODUCTION DU TABLEAU ERRTBL. MODIFICATIONS DES
    !               ERREURS D'OBSERVATION POUR DONNESS DE SURFACE,
    !               SATWIND ET AIREPS.
    !
    !REVISION 003 - C. THIBEAULT  AVR 91
    !               NETTOYAGE DU CODE
    !
    !REVISION 004 - J. HALLE JANVIER 93
    !               DONNEES HUMSAT.
    !
    !REVISION 005 - J. HALLE MARS 93
    !               AUGMENTER OBSERR POUR LES (T-TD)=30.
    !
    !REVISION 006 - C.CHARETTE MAI 94
    !               REDUIRE OBSERR GZ DES RAPPORTS EN SURFACE
    !               (1.44 A 0.36)
    !               0.36 = VALEUR DE OBSERR DE GZ(1000) RAOB
    !
    !REVISION 007 - B. BRASNETT JULY 2000
    !               OBS ERRORS FOR ACARS/AMDARS SET TO RAOB ERRORS
    !
    use bitFlags_mod

    implicit none

    !Arguments:
    integer, intent(in) :: IDTYP ! TYPE DE RAPPORT
    integer, intent(out) :: ISTAT !INDICATEUR D'ERREUR
    integer, intent(in) :: ITM ! ITEM (U,V,Z,T,TD)
    integer, intent(in) :: LEV ! NIVEAU
    integer, intent(in) :: NLEV ! NOMBRE DE NIVEAUX
    integer, intent(in) :: NLBAND ! NOMBRE DE BANDES DE LATITUDE
    integer, intent(in) :: L1 ! PREMIER NIVEAU OBSERVE
    integer, intent(in) :: L2 ! DERNIER NIVEAU OBSERVE
    integer, intent(in) :: NI ! DIMENSIONS DES CHAMPS D'ESSAI
    integer, intent(in) :: NJ ! DIMENSIONS DES CHAMPS D'ESSAI
    integer, intent(in) :: ITS ! NOMBRE D'ITEMS
    integer, intent(in) :: LVRES(MAXLEV) ! LISTE DES NIVEAUX DE RESIDUS
    real,    intent(in) :: DLAT ! LAT DU POINT OU L'ON VEUT CALCULER LES RESIDUS
    real,    intent(in) :: DLON ! LON DU POINT OU L'ON VEUT CALCULER LES RESIDUS
    real,    intent(out) :: RSTRP ! VALEUR DU CHAMPS D'ESSAI
    real,    intent(out) :: OBSOFF(MAXLEV,sfcoa_ITEMS) ! OBSERVATIONS EXTRAPOLEES (QOFFLEV = .T.)
    real,    intent(in) :: FLD1(NI,NJ) !1ER CHAMP D'ESSAI (NIVEAU LEV)
    real,    intent(in) :: FLD2(NI,NJ) ! 2 IEME CHAMP D'ESSAI (NIVEAU LEV+1)
    real,    intent(in) :: RAOBER((NLEV*(NLEV+1))/2,NLBAND,ITEMS4) ! ERREURS D'OBSERVATION POUR LES RAWINSONDES
    real,    intent(in) :: SATOBER((NLEV*(NLEV+1))/2,NLBAND,ITEMS4) ! ERREURS D'OBSERVATION POUR LES SATELLITES
    real,    intent(out) :: ADATA(MAXLEV,sfcoa_ITEMS)
    real,    intent(out) :: OBSERR(MAXLEV,sfcoa_ITEMS)
    integer, intent(in) :: BFLAGS(2,MAXLEV)
    real,    intent(in) :: DGRW ! ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
    integer, intent(in) :: IKOD !
    integer, intent(in) :: IHMPS !
    real,    intent(in) :: XFAC !
    real,    intent(in) :: ROOTS(MAXROOT)
    character(len=1), intent(in) :: CGTPTRL
    CHARACTER(len=4), intent(in) :: CITRES(ITS) !

    !Constants:
    integer, parameter :: MES30  = 29

    !Locals:
    INTEGER IL,ILP1,IT,ITOER,LAT1,LAT2
    REAL    FACTOR,TRPOBS
    REAL    RESI,RESI2,RSTRP2,OBSAT,OBSAT2,OBSER,OBSER2
    REAL    OBSRA,OBSRA2,WT1
    REAL    FX1(MAXIDTP), FACOBJ(MAXIDTP)
    LOGICAL QOFFLEV
    REAL    ERRTBL(sfcoa_ITEMS,MAXIDTP)

    !
    !_____TABLEAUX DU CARRES DES ERREURS D'OBSERVATION PAR IDTYP
    !     UU,VV(NOEUDS**2)  GZ(DAM**2) TT,ES(DEG**2)
    !
    !     NOTE1 : -5000 INDIQUE UNE VALEUR A DETERMINER (PAS UTILISEE)
    !             -6000 INDIQUE UNE VALEUR EGALE AU RAOB (VOIR CODE)
    !             -7000 INDIQUE UNE VALEUR EGALE AU SATEM(VOIR CODE)
    !
    !     NOTE2 : LES OBSERR DE U,V,Z DES IDTYP (6,8,9) SONT
    !             BASEES SUR DES VALEURS TIREES DE L'ARTICLE DE
    !             DE SHAW DE ECMWF....
    !             (UU,VV,GZ DE IDTYP(5,12,13) SONT EGALES
    !              AUX DE IDTYP(6) (IE CE SONT TOUS DES DONNEES
    !              DE SURFACE))
    !
    !     NOTE3 : LES OBSERR DE TT ET ES  POUR LES IDTYP DE SURFACE
    !             (5,6,12,13) SONT EGALES A LA MOYENNE DES ERREURS
    !             DES RAOBS AU NIVEAU 1000MB.
    !
    !     NOTE4 : LES OBSERR DE TT DES AIREPS CORRESPONDENT A
    !             ENVIRON 4 * ERREURS DES RAOBS A 250MB
    !
    !                UU      VV      GZ      TT       ES
    ERRTBL(:,1:4) = -6000.

    ERRTBL(:,5) = (/ 49.0,   49.0,   0.36,   2.25,   9.00 /)
    ERRTBL(:,6) = (/ 49.0,   49.0,   0.36,   2.25,   9.00 /)
    ERRTBL(:,7) = -7000.

    !
    !_____UU=ERR DU VENT NIVEAUX  INFERIEUR OU EGALE A 500MB
    !     VV=ERR DU VENT NIVEAUX  SUPERIEUR  A 500MB
    !     VV=ERR DU VENT NIV  INFERIEUR OU EGALE A 500MB
    !
    ERRTBL(:, 8) = (/ 56.0,  225.0, -5000.,   4.50, -5000.  /)
    ERRTBL(:, 9) = (/ 56.0,  100.0, -5000.,   6.25, -5000. /)
    ERRTBL(:,10) = -6000.
    ERRTBL(:,11) = -6000.
    ERRTBL(:,12) = (/ 49.0,   49.0,   0.36,   2.25,   9.00 /)
    ERRTBL(:,13) = (/  49.0,   49.0,   0.36,   2.25,   9.00 /)
    ERRTBL(:,14:18) = -5000.
    !
    !_____ACARS/AMDARS - OBS ERRORS SAME AS RAOB
    !
    ERRTBL(:,19) = -5000.
    ERRTBL(:,20) = -5000.
    ERRTBL(:,21) = (/ 20.,    20.,    -5000.,   4.50, -5000. /)
    ERRTBL(:,22) = (/ -5000., -5000., -5000.,   4.50, -5000. /)
    ERRTBL(:,23) = (/ -5000., -5000., -5000.,   4.50, -5000. /)
    ERRTBL(:,24) = (/ -5000., -5000., -5000.,   4.50, -5000. /)

    ERRTBL(:,25:MAXIDTP) = -5000.

    FX1(:) = 1.0
    FX1(7) = 0.
    FX1(8) = 2.0
    FX1(9) = 2.0
    FX1(10) = 1.0
    FX1(11) = 1.0

    FACOBJ(:) = 4.0
    FACOBJ(8) = 2.0
    FACOBJ(9) = 2.0
    FACOBJ(19)= 1.0

    IL    = LEV + LEV*(LEV-1)/2
    ILP1  = (LEV+1) + (LEV+1)*LEV/2
    ITOER = ITM-1
    IF(ITM .EQ. 1 )ITOER=ITM
    CALL LATID(FACTOR,LAT1,LAT2,DLAT,NLBAND)
    IT = ITM
    QOFFLEV = .FALSE.
    IF(L1.EQ.0 .OR. L2 .EQ. 0) QOFFLEV = .TRUE.

    !_____INTERPOLATE TRIAL FIELDS AND OBSERVATION ERRORS
    RSTRP = INTHOR2(FLD1,NI,NJ,DLAT,DLON,CGTPTRL,DGRW,IKOD,IHMPS,XFAC,ROOTS,ISTAT)
    IF (ISTAT .EQ. 0) THEN
      RETURN
    ENDIF
    IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND. RSTRP.GT.30.) RSTRP = 30.
    IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND. RSTRP.LT.0.) RSTRP  = 0.

    RESI  =ADATA(LEV,IT) - RSTRP
    OBSRA = (1.0 - FACTOR) * RAOBER(IL,LAT1,ITOER)  + FACTOR * RAOBER(IL,LAT2,ITOER)
    OBSAT = (1.0 - FACTOR) * SATOBER(IL,LAT1,ITOER) + FACTOR * SATOBER(IL,LAT2,ITOER)

    !_____VERTICAL INTERPOLATION FOR OFF LEVEL REPORTS
    !     NOTE- OBSERR(LEV,IT) CONTAINS OBS LEVEL OF REPORT IN MB
    IF (QOFFLEV .AND. LEV.LT.NLEV) THEN
      RSTRP2 = INTHOR2(FLD2,NI,NJ,DLAT,DLON,CGTPTRL,DGRW,IKOD,IHMPS,XFAC,ROOTS,ISTAT)
      IF (ISTAT .EQ. 0) THEN
        RETURN
      ENDIF
      OBSRA2 = (1.0 - FACTOR) * RAOBER(ILP1,LAT1,ITOER)  + FACTOR * RAOBER(ILP1,LAT2,ITOER)
      OBSAT2 = (1.0 - FACTOR) * SATOBER(ILP1,LAT1,ITOER) + FACTOR * SATOBER(ILP1,LAT2,ITOER)
      WT1 = LOG(OBSERR(LEV,IT) / real(LVRES(LEV+1))) / LOG(real(LVRES(LEV)) / real(LVRES(LEV+1)))
    ELSE
      RSTRP2 = RSTRP
      OBSRA2 = OBSRA
      OBSAT2 = OBSAT
      WT1 = 1.0
    ENDIF

    IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND. RSTRP2.GT.30.) RSTRP2 = 30.
    IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'ES' .AND. RSTRP2.LT.0.) RSTRP2 = 0.
    RESI2 = ADATA(LEV,IT) - RSTRP2

    !_____INFLATE OBSERVATION ERRORS ACCORDING TO TYPE OF REPORTS
    !     AND TYPE OF DATA
    IF (IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BOBBOG)  .NE. 0) THEN
      FACTOR = FACOBJ(IDTYP)
    ELSE
      FACTOR = 1.0
    ENDIF

    IF (IDTYP .EQ. 7) THEN
      OBSER  = FACTOR * OBSAT
      OBSER2 = FACTOR * OBSAT2
    ELSE
      OBSER  = FX1(IDTYP) * OBSRA * FACTOR
      OBSER2 = FX1(IDTYP) * OBSRA2 * FACTOR
    ENDIF

    !_____OBSERVATIONS EXTRAPOLEES
    !     TRPOBS -  CHAMPS D ESSAI INTERPOLE AU NIVEAU DE L OBSERVATION
    !     L1 = 0 -  RAPPORT ASSIGNE AU NIVEAU L2
    !     L2 = 0 -  RAPPORT ASSIGNE AU NIVEAU L1
    !     OBS EXTRAPOLEE = OBS + (ESSAI(NIV ASSIGNE) - ESSAI(NIV OBSERVATION))
    IF(QOFFLEV) THEN
      TRPOBS = WT1*RSTRP + (1.-WT1)*RSTRP2
      IF(L1 .EQ. 0) THEN
        OBSOFF(LEV,IT) = ADATA(LEV,IT) + (RSTRP2 - TRPOBS)
      ELSE
        OBSOFF(LEV,IT) = ADATA(LEV,IT) + (RSTRP - TRPOBS)
      ENDIF
    ENDIF

    ADATA(LEV,IT) = WT1 * RESI + (1.-WT1) * RESI2
    OBSERR(LEV,IT) = OBSER

    IF(  IDTYP.EQ.5  .OR. IDTYP.EQ.6 .OR. IDTYP.EQ.12  .OR. &
         IDTYP.EQ.13 .OR. IDTYP.EQ.21.OR. IDTYP.EQ.22  .OR. &
         IDTYP.EQ.23 .OR. IDTYP.EQ.24                    ) THEN
      OBSERR(LEV,IT) = ERRTBL(IT,IDTYP)
    ELSEIF((IDTYP.EQ.8 .OR. IDTYP.EQ.9) .AND. LVRES(LEV).LT.500 .AND. IT.LE.ITEMV) THEN
      OBSERR(LEV,IT) = ERRTBL(ITEMV,IDTYP)
    ELSEIF((IDTYP.EQ.8 .OR. IDTYP.EQ.9) .AND. LVRES(LEV).GE.500 .AND. IT.LE.ITEMV) THEN
      OBSERR(LEV,IT) = ERRTBL(ITEMU,IDTYP)
    ELSEIF((IDTYP.EQ.8 .OR. IDTYP.EQ.9) .AND. IT.EQ.ITEMT) THEN
      OBSERR(LEV,IT) = ERRTBL(ITEMT,IDTYP)
    ENDIF

    !_____OBSERVATION (T-TD)=30. AUGMENTER SON ERREUR D'OBSERVATION.
    IF ( IT .EQ. ITEMH .AND. BTEST(BFLAGS(2,LEV),MES30)) THEN
      OBSERR(LEV,IT) = OBSERR(LEV,IT) * 4.0
    ENDIF

    !_____FOR SST ANALYSIS, SET OBSERVATIONAL ERROR
    IF (CITRES(ITEMT) .EQ. 'TM' .OR. CITRES(ITEMT) .EQ. 'BIAS') THEN
      IF (IDTYP .EQ. 6) OBSERR(LEV,IT) = 0.64
      IF (IDTYP .EQ. 7) OBSERR(LEV,IT) = 6.0
      IF (IDTYP .EQ. 8) OBSERR(LEV,IT) = 0.8
      IF (IDTYP .EQ. 10) OBSERR(LEV,IT) = 1.0
      IF (IDTYP .EQ. 11) OBSERR(LEV,IT) = 1.0
      !       TYPE 12 - BUOY
      IF (IDTYP .EQ. 12) THEN
        OBSERR(LEV,IT) = 0.49
      ENDIF
      !       TYPE 13 - DRIFTER
      IF (IDTYP .EQ. 13) OBSERR(LEV,IT) = 0.36
      !       TYPE 15 - WSAT
      !        IF (IDTYP .EQ. 15) OBSERR(LEV,IT) = 0.9
      IF (IDTYP .EQ. 15) OBSERR(LEV,IT) = 0.8
      !       TYPE 17 - AMSR
      IF (IDTYP .EQ. 17) OBSERR(LEV,IT) = 0.8
      !       TYPE 18 - BATHY
      IF (IDTYP .EQ. 18) OBSERR(LEV,IT) = 0.09
      !       TYPE 20 - TRMM
      !        IF (IDTYP .EQ. 20) OBSERR(LEV,IT) = 1.44
      IF (IDTYP .EQ. 20) OBSERR(LEV,IT) = 1.21
      !       TYPE 21 - ATSR - DAY
      IF (IDTYP .EQ. 21) OBSERR(LEV,IT) = 0.8
      !       TYPE 22 - ATSR - NIGHT
      IF (IDTYP .EQ. 22) OBSERR(LEV,IT) = 0.16
      !       TYPE 23 - MCSST - DAY
      IF (IDTYP .EQ. 23) OBSERR(LEV,IT) = 0.8
      !       TYPE 24 - MCSST - NIGHT
      IF (IDTYP .EQ. 24) OBSERR(LEV,IT) = 0.49
      !       TYPE 26 - MODIS 4u NIGHT
      IF (IDTYP .EQ. 26) OBSERR(LEV,IT) = 0.49
      !        IF (IDTYP .EQ. 26) OBSERR(LEV,IT) = 0.64
    ENDIF

    IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
      !       TYPE 13 - DRIFTER
      IF (IDTYP .EQ. 13) OBSERR(LEV,IT) = 0.36
      !       TYPE 25 - TESAC
      IF (IDTYP .EQ. 25) OBSERR(LEV,IT) = 0.36
    ENDIF

    !_____FOR PRECIPITATION ANALYSIS, SET OBSERVATIONAL ERROR
    IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'PR') THEN
      !
      !_______DRAW IN DATA MORE CLOSELY
      !       MODIFY OBS ERROR FROM MEASURED VALUE OF 0.035
      OBSERR(LEV,IT) = 0.02
    ENDIF

    !_____FOR DEWPOINT TEMPERATURE ANALYSIS, SET OBSERVATIONAL ERROR
    IF(IT.EQ.ITEMH .AND. CITRES(ITEMH).EQ.'TD') THEN
      OBSERR(LEV,IT) = 4.0
    ENDIF

  end subroutine dores

  !--------------------------------------------------------------------------
  ! inthor2 (private)
  !--------------------------------------------------------------------------
  function inthor2(ZI,NI,NJ,XLAT,XLON,CGTPTRL,DGRW,IKOD,IHMPS,XFAC,ROOTS,ISTAT)
    !
    !:Purpose: PREPARATION POUR L'INTERPOLATION HORIZONTALE
    !
    !AUTEUR   - C. CHOUINARD  C. THIBEAULT   MARS 88
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    implicit none

    !Arguments:
    integer, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    integer, intent(in) :: NI ! NOMBRE DE POINTS DANS LA DIRECTION X
    integer, intent(in) :: NJ ! NOMBRE DE POINTS DANS LA DIRECTION Y
    real,    intent(in) :: XLAT ! LATITUDE
    real,    intent(in) :: XLON ! LONGITUDE
    real,    intent(in) :: ZI(NI,NJ) ! CHAMP SOURCE
    real,    intent(in) :: DGRW ! ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
    character(len=1), intent(in) :: CGTPTRL
    integer, intent(in) :: IKOD !
    integer, intent(in) :: IHMPS !
    real,    intent(in) :: XFAC !
    real,    intent(in) :: ROOTS(MAXROOT)

    !Results:
    real :: inthor2

    !Locals:
    INTEGER DIM1, DIM2

    !_____EMBRANCHEMENT REGIONAL OU GLOBAL
    DIM1 = 1
    DIM2 = 1
    IF (CGTPTRL .EQ. 'G') THEN
      INTHOR2 = SCINT2(XLAT,XLON,ZI,NI,NJ,DGRW,IKOD,IHMPS,XFAC,ROOTS)
    ELSEIF (CGTPTRL .EQ. 'B') THEN
      INTHOR2 = SCINT2(XLAT,XLON,ZI,NI,NJ,DGRW,IKOD,IHMPS,XFAC,ROOTS)
      !      ELSE IF (CGTPTRL.EQ.'N' .OR. CGTPTRL.EQ.'Z') THEN
      !
      !_______IGSCINT NO LONGER AVAILABLE IN RMNLIB
      !       THIS INTERPOLATION COMMENTED OUT.  REGIONAL BRANCH TO BE DONE BY
      !       RSFCRES -  B. BRASNETT - MARCH 2002
      !
      !*        ZOUT(1,1) = SCINT2Z(XLAT,XLON,ZI,X,Y,NI,NJ)
      !        CALL IGSCINT(ZOUT(1,1),DIM1,DIM2,XLAT,XLON,ZI,NI,NJ,CGTPTRL,
      !     1               CGTYPX,XIG1,XIG2,XIG3,XIG4,.TRUE.,X,Y)
      !        INTHOR2 = ZOUT(1,1)
    ELSE
      WRITE(6,*)' TYPE DE GRILLE INCONNU'
      ISTAT = 0
      RETURN
    ENDIF

    !write(*,*) 'inthor2: CGTPTRL, INTHOR2 = ', CGTPTRL, INTHOR2

  end function inthor2

  !--------------------------------------------------------------------------
  ! scint2 (private)
  !--------------------------------------------------------------------------
  function scint2(XLAT,XLON,ZI,NI,NJ,DGRW,IKOD,IHMPS,XFAC,ROOTS)
    !
    !:Purpose: INTERPOLATION D'UNE GRILLE A UNE AUTRE HORIZONTALEMENT
    !
    !AUTEUR   - M. VALIN  -  AOU 84
    !
    !NOTES    - LE CHAMP D'ENTREE ZI PEUT ETRE DETRUIT AU COURS
    !           DE L'INTERPOLATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: NI ! NOMBRE DE POINTS DANS DIRECTION EST - OUEST
    integer, intent(in) :: NJ ! NOMBRE DE POINTS DANS DIRECTION NORD - SUD
    real,    intent(in) :: ZI(NI,NJ) ! CHAMP D'ENTREE (NI,NJ)
    real,    intent(in) :: XLAT ! LATITUDE SUR LA GRILLE DE SORTIE
    real,    intent(in) :: XLON ! LONGITUDE SUR LA GRILLE DE SORTIE
    real,    intent(in) :: DGRW ! ANGLE ENTRE L'AXE X ET LE MERIDIEN DE GREENWICH
    integer, intent(in) :: IKOD !
    integer, intent(in) :: IHMPS !
    real,    intent(in) :: XFAC !
    real,    intent(in) :: ROOTS(MAXROOT)

    !Results:
    real :: scint2

    !Externals:
    real, external :: SGLO, SSNH, SANH, SPS

    !Locals:
    integer :: I, J, LI
    real :: DLAT,DLON,XLA0,XLO0,YLON,CLAT

    !COMMON /XYZROOT/ ROOTS(MAXROOT)
    !COMMON /SCT12/  IKOD,IHMPS,DGRW,DLAT,DLON,D60,PI,PJ,XFAC,XLA0,XLO0
    !EQUIVALENCE (PHI1,XLA0),(PHI2,XLO0),(DS,D60),(DGRW,LAMDA0)

    YLON = XLON
    CLAT=90. + XLAT*XFAC

    select case (IKOD)
    case (1)
      SCINT2 = SGLO(YLON,CLAT, ZI, NI, NJ)
    case (2)
      SCINT2 = SSNH(YLON, CLAT, ZI, NI, NJ)
    case (3)
      SCINT2 = SANH(YLON, CLAT, ZI, NI, NJ)
    case (4)
      SCINT2 = SGLOGG(ZI, NI, NJ, ROOTS, YLON, CLAT)
    case (5)
      SCINT2 = SSNHGG(ZI, NI, NJ, ROOTS, YLON, CLAT)
    case (6)
      SCINT2 = SANHGG(ZI, NI, NJ, ROOTS, YLON, CLAT)
    case (7)
      SCINT2 = SPS(YLON, CLAT, ZI, NI, NJ, PI, PJ, D60, DGRW, IHMPS)
    case (8)
      SCINT2 = (J - 1)*LI + I
    case (9)
      SCINT2 = SLL(YLON,CLAT,ZI,NI,NJ,XLA0,XLO0,DLAT,DLON)
    case (10)
      call rti_abort('scint2: This mode IKOD = ' // str(IKOD) // ' is not supported')
    end select

  end function scint2

  !--------------------------------------------------------------------------
  ! sglogg (private)
  !--------------------------------------------------------------------------
  function sglogg(g,li,lj,roots,lambda,phi) result(val)
    implicit none

    !Arguments:
    integer, intent(in) :: LI ! PREMIERE DIMENSION DE G
    integer, intent(in) :: LJ ! DEUXIEME DIMENSION DE G
    real, intent(in) :: G(LI,LJ) ! CHAMP SOURCE
    real, intent(in) :: ROOTS(LJ) ! TABLE SERVANT A CALCULER LES RACINES DES POLYNOMES DE
                                  ! LEGENDRE SEVANT A DEFINIR LA GRILLE GAUSSIENNE. SI
                                  ! ROOTS CONTIENT DEJA CES RACINES (I.E. SI ROOTS(1) EST
                                  ! POSITIF ET INFERIEUR A 1.0) LES VALEURS DE ROOTS SERONT
                                  ! UTILISEES DIRECTEMENT.
    real, intent(in) :: LAMBDA ! LONGITUDE DU POINT DESIRE
    real, intent(in) :: PHI ! COLATITUDE (90.0-LATITUDE) DU POINT DESIRE

    !Results:
    real :: val

    !_____use bilinear interpolation for surface fields
    val = sglogg_core(g, li, lj, roots, lambda, phi, kase=GLOBAL, sign=1.0, npoly=lj)

  end function sglogg

  !--------------------------------------------------------------------------
  ! ssnhgg (private)
  !--------------------------------------------------------------------------
  function ssnhgg(g,li,lj,roots,lambda,phi) result(val)
    implicit none

    !Arguments:
    integer, intent(in) :: LI ! PREMIERE DIMENSION DE G
    integer, intent(in) :: LJ ! DEUXIEME DIMENSION DE G
    real, intent(in) :: G(LI,LJ) ! CHAMP SOURCE
    real, intent(in) :: ROOTS(LJ) ! TABLE SERVANT A CALCULER LES RACINES DES POLYNOMES DE
                                  ! LEGENDRE SEVANT A DEFINIR LA GRILLE GAUSSIENNE. SI
                                  ! ROOTS CONTIENT DEJA CES RACINES (I.E. SI ROOTS(1) EST
                                  ! POSITIF ET INFERIEUR A 1.0) LES VALEURS DE ROOTS SERONT
                                  ! UTILISEES DIRECTEMENT.
    real, intent(in) :: LAMBDA ! LONGITUDE DU POINT DESIRE
    real, intent(in) :: PHI ! COLATITUDE (90.0-LATITUDE) DU POINT DESIRE

    !Results:
    real :: val

    !     SCALAR SYMMETRIC NORTHERN HEMISPHERE
    val = sglogg_core(g, li, lj , roots, lambda, phi, kase=NORTH, sign=1.0, npoly=2*lj)

   end function ssnhgg

  !--------------------------------------------------------------------------
  ! sanhgg (private)
  !--------------------------------------------------------------------------
   function sanhgg(g,li,lj,roots,lambda,phi) result(val)
    implicit none

    !Arguments:
    integer, intent(in) :: LI ! PREMIERE DIMENSION DE G
    integer, intent(in) :: LJ ! DEUXIEME DIMENSION DE G
    real, intent(in) :: G(LI,LJ) ! CHAMP SOURCE
    real, intent(in) :: ROOTS(LJ) ! TABLE SERVANT A CALCULER LES RACINES DES POLYNOMES DE
                                  ! LEGENDRE SEVANT A DEFINIR LA GRILLE GAUSSIENNE. SI
                                  ! ROOTS CONTIENT DEJA CES RACINES (I.E. SI ROOTS(1) EST
                                  ! POSITIF ET INFERIEUR A 1.0) LES VALEURS DE ROOTS SERONT
                                  ! UTILISEES DIRECTEMENT.
    real, intent(in) :: LAMBDA ! LONGITUDE DU POINT DESIRE
    real, intent(in) :: PHI ! COLATITUDE (90.0-LATITUDE) DU POINT DESIRE

    !Results:
    real :: val

    !     SCALAR ANTISYMMETRIC NORTHERN HEMISPHERE
    val = sglogg_core(g, li, lj, roots, lambda ,phi, kase=NORTH, sign=-1.0, npoly=2*lj)

  end function sanhgg

  !--------------------------------------------------------------------------
  ! sglogg_core (private)
  !--------------------------------------------------------------------------
  function sglogg_core(G,LI,LJ,ROOTS,LAMBDA,PHI,KASE,SIGN,NPOLY)
    !
    !:Purpose: INTERPOLATION A PARTIR D'UNE GRILLE GAUSSIENNE
    !          TROUVER LA VALEUR D'UNE FONCTION EN UN POINT QUELCONQUE D'UNE
    !          GRILLE GAUSSIENNE
    !
    !AUTEUR   - D.ROBERTSON RPN 1981
    !
    !REVISION 001   M. VALIN  -  1981  SYMETRIES ET COMMENTAIRES
    !REVISION 002   C. THIBEAULT  -  MAR 83  CONVERSION AU CODE CRAY
    !
    implicit none

    !Arguments:
    integer, intent(in) :: LI ! PREMIERE DIMENSION DE G
    integer, intent(in) :: LJ ! DEUXIEME DIMENSION DE G
    real, intent(in) :: G(LI,LJ) ! CHAMP SOURCE
    real, intent(in) :: ROOTS(LJ) ! TABLE SERVANT A CALCULER LES RACINES DES POLYNOMES DE
                                  ! LEGENDRE SEVANT A DEFINIR LA GRILLE GAUSSIENNE. SI
                                  ! ROOTS CONTIENT DEJA CES RACINES (I.E. SI ROOTS(1) EST
                                  ! POSITIF ET INFERIEUR A 1.0) LES VALEURS DE ROOTS SERONT
                                  ! UTILISEES DIRECTEMENT.
    real, intent(in) :: LAMBDA ! LONGITUDE DU POINT DESIRE
    real, intent(in) :: PHI ! COLATITUDE (90.0-LATITUDE) DU POINT DESIRE
    integer, intent(in) :: kase
    real, intent(in) :: SIGN
    integer, intent(in) :: npoly

    !Results:
    real :: sglogg_core

    !Constants:
    real, parameter :: PIE = 3.1415926535898
    real, parameter :: RDTODG = 57.295779513082 ! 180/PIE
    real, parameter :: DGTORD  = 1.7453292519943E-2 ! PIE/180
    integer, parameter :: ORDINT = 1 ! CONTIENT LE DEGRE DES POLYNOMES D'INTERPOLATION

    !Locals:
    REAL :: A, B, C, D, DX, XX, RDLAM, FRAC, MU, SIGN2
    REAL :: T(4), P(4)
    INTEGER :: J, K, II, JJ, ICASE, IDX(4,4), JDX(4)

    ! START OF ACTUAL INTERPOLATION
    ! TAKE ABS(MU) IF HEMISPHERIC
    MU = COS(PHI*DGTORD)
    SIGN2 = 1.0
    IF(MU.LT.0) SIGN2 = -SIGN2
    IF (KASE.EQ.NORTH) MU = ABS(MU)

    ! DEFINE GAUSSIAN GRID IF NECESSARY
    IF(ROOTS(1).GT.1.0) then
      CALL DGAUSS(NPOLY,ROOTS,KASE)
    end IF

    ! THERE ARE 5 CASES TO CONSIDER DEPENDING ON MU
    ! 2 NEAR THE N POLE, 1 INTERIOUR, AND 2 NEAR THE S POLE.
    IF(MU.GT.ROOTS(1)) ICASE = 1
    IF(MU.LE.ROOTS(1) .AND. MU.GT.ROOTS(2)) ICASE=2
    IF(MU.LE.ROOTS(2).AND.MU.GT.ROOTS(NPOLY-1)) ICASE = 3
    IF(MU.LE.ROOTS(NPOLY-1).AND.MU.GT.ROOTS(NPOLY)) ICASE = 4
    IF(MU.LE.ROOTS(NPOLY)) ICASE = 5

    select case (ICASE)
    case(1)
      !     BETWEEN N POLE AND FIRST ROW
      JJ = 0
      A = 2.0 -ROOTS(2)
      B = 2.0 -ROOTS(1)
      C = ROOTS(1)
      D = ROOTS(2)
    case (2)
      !     BETWEEN TOP TWO ROWS
      JJ = 1
      A = 2.0 -ROOTS(1)
      B = ROOTS(1)
      C = ROOTS(2)
      D = ROOTS(3)
    case (3)
      !     FAR ENOUGH FROM POLES
      FRAC = 0.5*(1.0-MU)
      JJ = MIN(NPOLY-1,MAX(2,INT(FRAC*NPOLY)))

      ! ONE MUST LOCATE MU, I.E. ROOTS(JJ).GE.MU.GT.ROOTS(JJ+1)
      ! THE ABOVE IS A SUITABLE 1ST GUESS.
      ! WHILE ROOTS(JJ).LT.MU DO JJ=JJ-1
10    IF(ROOTS(JJ).GE.MU) GO TO 15
      JJ=JJ-1
      GO TO 10

      ! WHILE ROOTS(JJ+1).GE.MU DO JJ=JJ+1
15    IF(ROOTS(JJ+1).LT.MU) GO TO 17
      JJ=JJ+1
      GO TO 15
17    CONTINUE

      ! ROOTS(JJ).GE.MU.GT.ROOTS(JJ+1)
      A = ROOTS(JJ-1)
      B = ROOTS(JJ)
      C = ROOTS(JJ+1)
      D = ROOTS(JJ+2)
    case (4)
      !     BETWEEN LAST TWO ROWS
      JJ = NPOLY-1
      A = ROOTS(NPOLY-2)
      B = ROOTS(NPOLY-1)
      C = ROOTS(NPOLY)
      IF(KASE.EQ.GLOBAL) D = -2.0-ROOTS(NPOLY)
      IF(KASE.EQ.NORTH)  D = -ROOTS(NPOLY)
    case (5)
      !     BETWEEN LAST ROW AND S POLE
      JJ = NPOLY
      A = ROOTS(NPOLY-1)
      B = ROOTS(NPOLY)
      IF(KASE.EQ.GLOBAL) C = -2.0 - ROOTS(NPOLY)
      IF(KASE.EQ.NORTH)  C = -ROOTS(NPOLY)
      IF(KASE.EQ.GLOBAL) D = -2.0 - ROOTS(NPOLY-1)
      IF(KASE.EQ.NORTH)  D = -ROOTS(NPOLY-1)
    end select

    !     WE KNOW WHERE WE ARE, NOW DO THE WORK
    RDLAM = real(LI)/360.0
    XX = 1.0 + LAMBDA*RDLAM
    II = XX
    DX = XX-II
    CALL IDXES(IDX,JDX,II,JJ,LI,LJ,KASE)
    IF(ORDINT.EQ.0) THEN
      II = NINT(DX+2.0)
      JJ = NINT((MU-B)/(C-B)+2.0)
      SGLOGG_CORE = G(IDX(II,JJ),ABS(JDX(JJ)))
      IF(JDX(JJ).LT.0) SGLOGG_CORE = SGLOGG_CORE*SIGN
    ELSE IF(ORDINT.EQ.1) THEN
      DO JJ = 2 , 3
        DO II = 2 , 3
          P(II) = G(IDX(II,JJ),ABS(JDX(JJ)))
        end DO
        IF(JDX(JJ).LT.0) THEN
          T(JJ) = SIGN * ZLIN(P(2),P(3),DX)
        ELSE
          T(JJ) = ZLIN(P(2),P(3),DX)
        ENDIF
      end DO
      SGLOGG_CORE = ZLIN(T(2),T(3),(MU-B)/(C-B))
    ELSE

      !     FOUR INTERPOLATIONS WITH CONSTANT GRID LENGTH IN THE E-W
      !     DIRECTION, FOLLOWED BY ONE IN THE N-S DIRECTION
      DO J=1,4
        DO K = 1 , 4
          P(K) = G(IDX(K,J),ABS(JDX(J)))
          IF(JDX(J).LT.0) P(K) = SIGN*P(K)
        end DO
        T(J)=CUBIC(P(1),P(2),P(3),P(4),DX)
      end DO

      SGLOGG_CORE = POLY(T(1),T(2),T(3),T(4),MU,A,B,C,D)
    ENDIF

    !     APPLY SYMMETRIES IF NECESSARY
    IF(KASE.EQ.NORTH .AND. SIGN.LT.0) SGLOGG_CORE = SIGN2*SGLOGG_CORE

  end function sglogg_core

  !--------------------------------------------------------------------------
  ! triprd (private)
  !--------------------------------------------------------------------------
  function triprd(Y1,Y2,Y3,Y4)
    implicit none

    !Arguments:
    real :: Y1,Y2,Y3,Y4

    !Results:
    real :: triprd

    triprd = (Y1-Y2)*(Y1-Y3)*(Y1-Y4)

  end function triprd

  !--------------------------------------------------------------------------
  ! deltaCubic (private)
  !--------------------------------------------------------------------------
  function deltaCubic(Y,YA,YB,YC,YD)
    !
    ! TRIPRD IS FULLY SYMMETRIC IN Y2,Y3,Y4.
    ! AND HENCE DELTA IS SYMMETRIC IN YB,YC,YD.
    !
    ! DELTA IS A CUBIC IN Y WHICH ASUMES THE VALUE 1.0 AT Y=YA,
    ! AND THE VALUE 0.0 FOR Y=YB,YC,YD.
    ! CONSEQUENTLY A CUBIC WHICH TAKES THE VALUES V1,V2,V3,V4 AT
    ! Z=Z1,Z2,Z3,Z4, IS
    !
    implicit none

    !Arguments:
    real :: Y,YA,YB,YC,YD

    !Results:
    real :: deltaCubic

    deltaCubic = TRIPRD(Y,YB,YC,YD)/TRIPRD(YA,YB,YC,YD)

  end function deltaCubic

  !--------------------------------------------------------------------------
  ! poly (private)
  !--------------------------------------------------------------------------
  function poly(V1,V2,V3,V4,Z,Z1,Z2,Z3,Z4)
    !
    ! TRIPRD IS FULLY SYMMETRIC IN Y2,Y3,Y4.
    ! AND HENCE DELTA IS SYMMETRIC IN YB,YC,YD.
    !
    ! DELTA IS A CUBIC IN Y WHICH ASUMES THE VALUE 1.0 AT Y=YA,
    ! AND THE VALUE 0.0 FOR Y=YB,YC,YD.
    ! CONSEQUENTLY A CUBIC WHICH TAKES THE VALUES V1,V2,V3,V4 AT
    ! Z=Z1,Z2,Z3,Z4, IS THIS EXPRESSION.
    !
    implicit none

    !Arguments:
    real :: V1,V2,V3,V4,Z,Z1,Z2,Z3,Z4

    !Results:
    real :: poly

    poly =  V1*deltaCubic(Z,Z1,Z2,Z3,Z4) + &
            V2*deltaCubic(Z,Z2,Z1,Z3,Z4) + &
            V3*deltaCubic(Z,Z3,Z1,Z2,Z4) + &
            V4*deltaCubic(Z,Z4,Z1,Z2,Z3)

  end function poly

  !--------------------------------------------------------------------------
  ! cubic (private)
  !--------------------------------------------------------------------------
  function cubic(Z1,Z2,Z3,Z4,DX)
    !
    ! THIS IS A CUBIC FOR INTERPOLATION ON A UNIFORM MESH
    ! THE FUNCTION TAKES VALUES Z1,Z2,Z3,Z4 AT 4 POINTS UNIT
    ! DISTANCE APART, AND THE FUNCTION INTERPOLATES TO A POINT
    ! DX FROM THE 2ND POINT TOWARDS THE 3RD POINT, 0.LE.DX.LE.1.
    !
    implicit none

    !Arguments:
    real :: Z1,Z2,Z3,Z4,DX

    !Results:
    real :: cubic

    !Locals:
    real :: z41, z23, z4123, z13, z132, z3421

    z41 = Z4-Z1
    z23 = Z2-Z3
    z4123 = z41*0.1666666666666 + 0.5*z23
    z13 = Z1+Z3
    z132 = 0.5*(Z13)-Z2
    z3421 = Z3-0.1666666666666*Z4-0.5*Z2-0.3333333333333*Z1

    cubic = ( ( z4123*DX + Z132 )*DX + z3421)*DX + Z2

  end function cubic

  !--------------------------------------------------------------------------
  ! zlin (private)
  !--------------------------------------------------------------------------
  function zlin(AA,BB,DDX)
    implicit none

    !Arguments:
    real :: AA,BB,DDX

    !Results:
    real :: zlin

    zlin = AA + (BB - AA)*DDX

  end function zlin

  !--------------------------------------------------------------------------
  ! sll (private)
  !--------------------------------------------------------------------------
  function sll(LAMBDA,PHI,F,LI,LJ,XLA0,XLO0,DLAT,DLON)
    !
    !:Purpose: INTERPOLATION A PARTIR D'UNE GRILLE LAT-LON
    !          EXTRAIRE LA VALEUR DE LA FONCTION F AU POINT DE COORDONNEES
    !          LAMBDA(LONGITUDE) ET PHI(COLATITUDE) DANS UNE GRILLE
    !          LAT-LON.
    !
    !AUTEUR   - M. VALIN, DRPN
    !
    !REVISION 001  C. THIBEAULT  -  MAR 83  CONVERSION AU CODE CRAY
    !
    implicit none

    !Arguments:

    !Locals:
    integer, intent(in) :: LI ! PREMIERE DIMENSION DE LA GRILLE 'F' (PS)
    integer, intent(in) :: LJ ! DEUXIEME DIMENSION DE LA GRILLE 'F' (PS)
    real, intent(in) :: LAMBDA ! LONGITUDE DU POINT
    real, intent(in) :: PHI ! COLATITUDE (90.0-LATITUDE) DU POINT
    real, intent(in) :: F(LI,LJ) ! CHAMP SOURCE  (LI,LJ)
    real, intent(in) :: XLA0 ! LATITUDE DU COIN INFERIEUR GAUCHE (DEGRES)
    real, intent(in) :: XLO0 ! LONGITUDE DU COIN INFERIEUR GAUCHE (DEGRES)
    real, intent(in) :: DLAT ! ESPACEMENT EN LATITUDE (DEGRES).
    real, intent(in) :: DLON ! ESPACEMENT EN LONGITUDE (DEGRES).

    !Results:
    real :: SLL

    !Constants:
    integer, parameter :: ORDINT = 1 ! CONTIENT LE DEGRE DES POLYNOMES D'INTERPOLATION

    !Locals:
    integer :: I, J
    real :: X, Y, DX, DY, T(4)

    !
    !_____always do linear interpolations for surface fields
    !
    X = 1 + (LAMBDA-XLO0) / DLON
    Y = 1 + (90.-PHI-XLA0) / DLAT
    IF(ORDINT.EQ.0) THEN
      I = NINT(X)
      J = NINT(Y)
      SLL = F(MAX(1,MIN(I,LI)),MAX(1,MIN(J,LJ)))
      RETURN
    ELSE IF(ORDINT.EQ.1) THEN
      I = X
      I = MAX(1,MIN(I,LI-1))
      J = Y
      J = MAX(1,MIN(J,LJ-1))
      SLL = ZLIN( ZLIN(F(I,J),F(I+1,J),X-I),     &
                  ZLIN(F(I,J+1),F(I+1,J+1),X-I), &
                  Y-J)
      RETURN
    ENDIF

    I = X
    J = Y
    I = MIN(MAX(I,2),LI-2)
    J = MIN(MAX(J,2),LJ-2)
    DX = X - I
    DY = Y - J

    IF( X.LT.2.0 .OR. X.GT.LI-1) then
      IF( Y.LT.2.0 .OR. Y.GT.LJ-1 ) then
        ! PAS A L'INTERIEUR DE LA GRILLE DANS LA DIRECTION Y
        T(1)=POLY(F(I-1,J-1),F(I-1,J  ),F(I-1,J+1),F(I-1,J+2),Y, &
                  REAL(J-1),REAL(J),REAL(J+1),REAL(J+2))
        T(2)=POLY(F(I  ,J-1),F(I  ,J  ),F(I  ,J+1),F(I  ,J+2),Y, &
                  REAL(J-1),REAL(J),REAL(J+1),REAL(J+2))
        T(3)=POLY(F(I+1,J-1),F(I+1,J  ),F(I+1,J+1),F(I+1,J+2),Y, &
                  REAL(J-1),REAL(J),REAL(J+1),REAL(J+2))
        T(4)=POLY(F(I+2,J-1),F(I+2,J  ),F(I+2,J+1),F(I+2,J+2),Y, &
                  REAL(J-1),REAL(J),REAL(J+1),REAL(J+2))
      else
        ! PAS A L'INTERIEUR DE LA GRILLE DANS LA DIRECTION X
        ! A L'INTERIEUR DE LA GRILLE DANS LA DIRECTION Y
        T(1)=CUBIC(F(I-1,J-1),F(I-1,J  ),F(I-1,J+1),F(I-1,J+2),DY)
        T(2)=CUBIC(F(I  ,J-1),F(I  ,J  ),F(I  ,J+1),F(I  ,J+2),DY)
        T(3)=CUBIC(F(I+1,J-1),F(I+1,J  ),F(I+1,J+1),F(I+1,J+2),DY)
        T(4)=CUBIC(F(I+2,J-1),F(I+2,J  ),F(I+2,J+1),F(I+2,J+2),DY)
      end IF

      SLL=POLY(T(1),T(2),T(3),T(4),X,REAL(I-1),REAL(I),REAL(I+1),REAL(I+2))
    else
      ! A L'INTERIEUR DE LA GRILLE DANS LA DIRECTION X
      T(1)=CUBIC(F(I-1,J-1),F(I  ,J-1),F(I+1,J-1),F(I+2,J-1),DX)
      T(2)=CUBIC(F(I-1,J  ),F(I  ,J  ),F(I+1,J  ),F(I+2,J  ),DX)
      T(3)=CUBIC(F(I-1,J+1),F(I  ,J+1),F(I+1,J+1),F(I+2,J+1),DX)
      T(4)=CUBIC(F(I-1,J+2),F(I  ,J+2),F(I+1,J+2),F(I+2,J+2),DX)

      IF( Y.LT.2.0 .OR. Y.GT.LJ-1 ) then
        ! A L'EXTERIEUR DE LA GRILLE DANS LA DIRECTION Y.
        SLL=POLY(T(1),T(2),T(3),T(4),Y,REAL(J-1),REAL(J),REAL(J+1),REAL(J+2))
      else
        ! A L'INTERIEUR DE LA GRILLE DANS LA DIRECTION Y.
        SLL=CUBIC(T(1),T(2),T(3),T(4),DY)
      end IF
    end IF

  end function sll

  !--------------------------------------------------------------------------
  ! sfcoa_oachk
  !--------------------------------------------------------------------------
  subroutine sfcoa_oachk(covarianceStatistics, obrs, verticalCorrelations)
    !
    !:Purpose: OBJECTIVE ANALYSIS, DATA CHECKING PHASE
    !          CHECK OBSERVED MINUS FORECAST RESIDUALS FOR CONSISTENCY
    !          WITH EACH OTHER AND WITH TRIAL FIELDS. FLAG REJECTED DATA
    !          AND PUT COMPUTED RESIDUALS INFORMATION BACK INTO FILE.
    !
    !REVISION 001 - C CHARETTE  FEV 88
    !               MODIFICATIONS POUR ANALYSE GLOBALE
    !
    !REVISION 002 - C.CHARETTE DEC 88
    !               APPEL A NRDCOV ET A DOPASS
    !
    !REVISION 003 - M. VALIN  C. THIBEAULT  MAR 90
    !               AJOUTER LE CODE MULTITASKING
    !
    !REVISION 004 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !REVISION 005 - C. CHARETTE AVR 92
    !               CONVERSION A LA NEC
    !REVISION 006 - B. BRASNETT JUNE 2006
    !               ADD PARAMETER SUPCOL
    !
    !  TO PERFORM A HORIZONTAL ANALYSIS AT A GIVEN POINT THE NSTNEAR CLOSEST
    !  REPORTS TO THE POINT WILL INITIALLY BE SELECTED. OF THESE THE NSTUSED
    !  REPORTS THOUGHT TO BE MOST HIGHLY CORRELATED WITH THE UNKNOWN VALUE
    !  WILL ACTUALLY BE USED TO OBTAIN THE ESTIMATE.
    !
    !  NUMACC IS THE ARRAY FOR ACCEPTED ITEM
    !  NUMREJ IS THE ARRAY FOR REJECTED ITEM
    !  SSQACC IS THE ARRAY FOR   R M S  ACCEPTED  ITEM
    !
    implicit none

    !Arguments
    character(len=*), intent(in) :: covarianceStatistics ! input statistics file
    character(len=*), intent(in) :: obrs                 ! RESIDUAL FILE
    logical,          intent(in) :: verticalCorrelations !

    !Constants:
    integer, parameter :: NCPU = 1

    !Locals:
    INTEGER, allocatable :: ICOORD(:)
    real,    allocatable :: AP(:), CP(:), CF(:)
    real,    allocatable :: COVS(:), RDATA(:), RSCALE(:), OBSER(:), EMOD(:)
    logical, allocatable :: PASS1(:)
    INTEGER, allocatable :: INMAJR(:), IRESID(:), IACHK(:), IBFLGS(:)
    INTEGER IERR
    INTEGER I,IER,IPASS,NCONH,NREPTOT
    INTEGER ISTAMP2,ISTAT,IT,ITEM,IUCOV,LEV,NLRES,NLRES2
    INTEGER IHEM,IURESD,NLBAND,NSYMTX
    INTEGER NCP,NW1,NW2,NW3,NW4
    INTEGER NUMREJ(sfcoa_ITEMS,MAXLEV,0:MAXCPU)
    INTEGER NUMACC(sfcoa_ITEMS,MAXLEV,0:MAXCPU)
    INTEGER NUMREAC(sfcoa_ITEMS,MAXLEV,0:MAXCPU)
    INTEGER IWORD2,IWORD3,TSKAR(3,8)
    integer :: NSCOO,NSMAJ,NSRES,NSCHK,ISCHK,ISCOO,ISMAJ,ISRES,NSEMOD,ISEMOD
    integer :: NITANL,NITRES,LVANL(MAXLEV),LVRES(MAXLEV),ITANL(sfcoa_ITEMS),ITRES(sfcoa_ITEMS)
    integer :: ICUTOFF,ISTAMP,ISMIN,NSMIN,ISOBS,NSOBS,ISVER,NSVER,NFHRS
    integer :: IG1MIN,IG2MIN,IG3MIN,IG4MIN
    integer :: IDUMMY(1)
    real    :: RDUMMY(1)
    REAL    DGRW
    REAL    RMS(sfcoa_ITEMS,MAXLEV),BIAS(sfcoa_ITEMS,MAXLEV)
    !REAL    ARMS(sfcoa_ITEMS,MAXLEV),ABIAS(sfcoa_ITEMS,MAXLEV)
    REAL    SSQACC(sfcoa_ITEMS,MAXLEV,0:MAXCPU),SUMACC(sfcoa_ITEMS,MAXLEV,0:MAXCPU)
    REAL    ASSQACC(sfcoa_ITEMS,MAXLEV,0:MAXCPU),ASUMACC(sfcoa_ITEMS,MAXLEV,0:MAXCPU)
    LOGICAL QSUPCOL,IPRNT,QPRNT
    CHARACTER(len=4)  :: CITANL(sfcoa_ITEMS), CITRES(sfcoa_ITEMS)
    CHARACTER(len=1)  :: CGRTMIN
    CHARACTER(len=12) :: CETIKET

    ! locks.cdk90
    integer :: IJMAJ0

    IPRNT   = .FALSE.
    QPRNT  = .FALSE.

    !_____OPEN FILES
    IUCOV = 2
    OPEN(UNIT=IUCOV,FILE=covarianceStatistics,ACCESS='SEQUENTIAL', &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    IURESD = 0
    IER = FNOM(IURESD,obrs,'RND',0)

    !_____READ OALABEL
    CALL OPENDA(IURESD)
    CALL READLBL(IURESD,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES,  &
                 DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,         &
                 ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD,   &
                 LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

    IF (NREPTOT.EQ.0) THEN
      IER = FCLOS(IURESD)
      CLOSE(IUCOV)
      call rti_abort('sfcoa_oachk: NO REPORTS NO REJECTS')
    ENDIF

    !_____READ COVARIANCES
    REWIND IUCOV
    READ(IUCOV) NLRES2, NLBAND, ISTAMP2, NCONH

    NSYMTX = NLRES*(NLRES + 1)/2
    allocate(CF(NLRES*NLBAND*sfcoa_ITEMS))
    allocate(AP(NSYMTX*NLBAND*ITEMS4))
    allocate(CP(NLRES*NLRES*NLBAND*ITEMS2))

    !_____READ COVARIANCES TABLES
    CALL NRDCOV(IDUMMY, IDUMMY, .FALSE., CF,     .TRUE.,  &
                RDUMMY,         .FALSE., AP,     .TRUE.,  &
                CP,             .TRUE.,  RDUMMY, .FALSE., &
                RDUMMY,         .FALSE., LVRES,   NLRES,  &
                NLBAND, 1,      QPRNT,   IUCOV,   ISTAT)

    !_____INITIALIZE COUNTERS
    DO LEV = 1 , NLRES
      DO I= 1, sfcoa_ITEMS
        RMS(I,LEV) = 0.0
        BIAS(I,LEV) = 0.0
        DO NCP=0,MAXCPU
          NUMACC(I,LEV,NCP)  = 0
          NUMREJ(I,LEV,NCP)  = 0
          NUMREAC(I,LEV,NCP) = 0
          SSQACC(I,LEV,NCP)  = 0.0
          SUMACC(I,LEV,NCP)  = 0.0
          ASSQACC(I,LEV,NCP)  = 0.0
          ASUMACC(I,LEV,NCP)  = 0.0
        end DO
      end DO
    end DO

    !_____READ COORDINATE TABLES, RESIDUALS
    allocate(ICOORD(NSCOO*512))
    allocate(INMAJR(NSMAJ*512))
    allocate(IRESID(NSRES*512))
    allocate(IACHK(NSCHK*512))

    CALL READDA(IURESD,ICOORD,NSCOO,ISCOO)
    CALL CHECDA(IURESD)                    ! STATION COORDINATES

    CALL READDA(IURESD,INMAJR,NSMAJ,ISMAJ)
    CALL CHECDA(IURESD)                    ! MAJOR NODES

    CALL READDA(IURESD,IRESID,NSRES,ISRES)
    CALL CHECDA(IURESD)                    ! RESIDUALS

    CALL READDA(IURESD,IACHK,NSCHK,ISCHK)
    CALL CHECDA(IURESD)                    ! ANALYSED CHECK VALUES

    !_____TWO SCANS ARE MADE.  THE FIRST FLAGS DOUBTFUL STATIONS.
    !     THE SECOND CHECKS THE FLAGGED STNS AGAIN, USING ONLY UNFLAGGED
    !     NEIGHBORING STNS TO INTERPOLATE.
    NW1 = MAXNEIG*NLRES*3
    NW2 = MAXNEIG*NLRES*sfcoa_ITEMS
    NW3 = MAXNEIG*NLRES*2
    NW4 = MAXIDTP*(sfcoa_ITEMS-1)*NLRES
    allocate(COVS(NW1*NCPU))
    allocate(RDATA(NW2*NCPU))
    allocate(IBFLGS(NW3*NCPU))
    allocate(OBSER(NW2*NCPU))
    allocate(RSCALE(NW2*NCPU))
    allocate(PASS1(NREPTOT))
    allocate(EMOD(NSEMOD*NWSECT))

    CALL READDA(IURESD,EMOD,NSEMOD,ISEMOD)
    CALL CHECDA(IURESD)                  ! FACTEUR D AMPLIFICATION

    TSKAR(1,1) = 3
    TSKAR(1,2) = 3
    TSKAR(1,3) = 3
    TSKAR(1,4) = 3
    TSKAR(3,1) = 1
    TSKAR(3,2) = 2
    TSKAR(3,3) = 3
    TSKAR(3,4) = 4

    WRITE(*,600)
    DO IPASS = 1 , 2                ! TWO PASSES OVER DATA
      DO IHEM  = 2 , 3               ! NORTH AND SOUTH HEMISPHERE
        IJMAJ0 = 0
        DO NCP=2,NCPU
          PRINT *,' OACHK-IPASS-IHEM-NCP-IERR ',IPASS,IHEM,NCP,IERR
          iword3 = ncp
          tskar(2,ncp) = iword2
        end DO

        CALL DOPASS(ICOORD,INMAJR,IRESID,             &
                    IACHK,LVRES,NLRES,CITRES,LIMLVHU, &
                    NREPTOT,NLBAND, CF, CP, AP,       &
                    SSQACC(:,:,1),ASSQACC(:,:,1),     &
                    SUMACC(:,:,1),ASUMACC(:,:,1),     &
                    NUMREJ(:,:,1),NUMACC(:,:,1),      &
                    NUMREAC(:,:,1),IPASS,IHEM,COVS,   &
                    RDATA,IBFLGS,OBSER,RSCALE,DGRW,   &
                    PASS1,EMOD,verticalCorrelations,  &
                    CGRTMIN,QSUPCOL,IPRNT,IJMAJ0,NSRES,NSCHK)
      end DO

      !_______SUM ALL COUNTERS
      DO LEV=1,NLRES
        DO ITEM=1,sfcoa_ITEMS
          NUMACC(ITEM,LEV,0)  = NUMACC(ITEM,LEV,1)
          NUMREJ(ITEM,LEV,0)  = NUMREJ(ITEM,LEV,1)
          NUMREAC(ITEM,LEV,0) = NUMREAC(ITEM,LEV,1)
          SSQACC(ITEM,LEV,0)  = SSQACC(ITEM,LEV,1)
          ASSQACC(ITEM,LEV,0) = ASSQACC(ITEM,LEV,1)
          SUMACC(ITEM,LEV,0)  = SUMACC(ITEM,LEV,1)
          ASUMACC(ITEM,LEV,0) = ASUMACC(ITEM,LEV,1)
        end DO
      end DO

      DO NCP =2,NCPU
        DO LEV =1,NLRES
          DO ITEM=1,sfcoa_ITEMS
            NUMACC(ITEM,LEV,0)  = NUMACC(ITEM,LEV,0)+NUMACC(ITEM,LEV,NCP)
            NUMREJ(ITEM,LEV,0)  = NUMREJ(ITEM,LEV,0)+NUMREJ(ITEM,LEV,NCP)
            NUMREAC(ITEM,LEV,0) = NUMREAC(ITEM,LEV,0) + NUMREAC(ITEM,LEV,NCP)
            SSQACC(ITEM,LEV,0)  = SSQACC(ITEM,LEV,0)+SSQACC(ITEM,LEV,NCP)
            ASSQACC(ITEM,LEV,0) = ASSQACC(ITEM,LEV,0)+ASSQACC(ITEM,LEV,NCP)
            SUMACC(ITEM,LEV,0)  = SUMACC(ITEM,LEV,0)+SUMACC(ITEM,LEV,NCP)
            ASUMACC(ITEM,LEV,0) = ASUMACC(ITEM,LEV,0)+ASUMACC(ITEM,LEV,NCP)
          end DO
        end DO
      end DO

      !_______PRINT STATISTICS AT ALL LEVELS
      !
      !_______PRINT HEADING ON L.P.
      WRITE(6,606) IPASS
      WRITE(*,602)

      DO LEV=1,NLRES
        DO ITEM = 2,sfcoa_ITEMS
          IF(SSQACC(ITEM,LEV,0) .EQ. 0.0) cycle
          RMS(ITEM,LEV) = SQRT(SSQACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0))
          BIAS(ITEM,LEV) = SUMACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0)
        end DO

        WRITE(*,604) LVRES(LEV),(NUMREJ(IT,LEV,0),IT=2,sfcoa_ITEMS), &
                     (NUMACC(IT,LEV,0),IT=2,sfcoa_ITEMS),            &
                     (NUMREAC(IT,LEV,0),IT=2,sfcoa_ITEMS),           &
                     (RMS(IT,LEV),IT=2,sfcoa_ITEMS),                 &
                     (BIAS(IT,LEV),IT=3,sfcoa_ITEMS)
      end DO

      if (ipass .eq. 1) then
        WRITE(*,612)
        DO LEV=1,NLRES
          DO ITEM = 2,sfcoa_ITEMS
            IF(NUMACC(ITEM,LEV,0) .NE. 0) THEN
              RMS(ITEM,LEV) = SQRT(ASSQACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0))
              BIAS(ITEM,LEV) = ASUMACC(ITEM,LEV,0)/NUMACC(ITEM,LEV,0)
            ENDIF
          end DO

          WRITE(*,604) LVRES(LEV),(NUMREJ(IT,LEV,0),IT=2,sfcoa_ITEMS), &
                       (NUMACC(IT,LEV,0),IT=2,sfcoa_ITEMS),            &
                       (NUMREAC(IT,LEV,0),IT=2,sfcoa_ITEMS),           &
                       (RMS(IT,LEV),IT=2,sfcoa_ITEMS),                 &
                       (BIAS(IT,LEV),IT=3,sfcoa_ITEMS)
        end DO
      endif

    end DO ! IPASS

    WRITE(*,630)
    CALL WRITDA(IURESD,IRESID,NSRES,ISRES)
    CALL CHECDA(IURESD)               ! WRITE RESIDUALS BACK

    CALL WRITDA(IURESD,IACHK,NSCHK,ISCHK)
    CALL CHECDA(IURESD)               ! WRITE ANALYSED CHECK VALUES

    ! WRITE LABEL BACK
    CALL WRITLBL(IURESD,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES, &
                 DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,        &
                 ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD,  &
                 LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

    CALL CLOSDA(IURESD)

    IER = FCLOS(IURESD)
    CLOSE(IUCOV)

  600 FORMAT(/'STATISTICS FOR INNOVATIONS REJECTED AND ACCEPTED, ',                     &
              'BY LEVEL')
  602 format(' LEVEL      NUMBER REJECTED          NUMBER ACCEPTED',                    &
       '        NUMBER RE-ACCEPTED            O-B RMS ACCEPTED   ',                     &
             '       O-B BIAS ACCEPTED',/,                                              &
       '          V    PN     T     D      V    PN     T     D     ',                   &
       ' V    PN     T     D        V       PN       T      D',                         &
       '      PN      T       D')
  612 format(/' LEVEL      NUMBER REJECTED          NUMBER ACCEPTED',                   &
       '        NUMBER RE-ACCEPTED            O-A RMS WITHHELD   ',                     &
             '       O-A BIAS WITHHELD',/,                                              &
       '          V    PN     T     D      V    PN     T     D     ',                   &
       ' V    PN     T     D        V       PN       T      D',                         &
       '      PN      T       D')
  604 FORMAT(I4, 1X, 4I6,1X,4I6,1X, 4I6,2X, 3F8.2, F8.3,2X,2F7.2,F8.3)
  606 FORMAT(//51X,'****** P A S S E  ',I1,' ******'/)
  630 FORMAT (//)

  end subroutine sfcoa_oachk

  !--------------------------------------------------------------------------
  ! readlbl (private)
  !--------------------------------------------------------------------------
  subroutine readlbl(IUOR,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES,        &
                     DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,ISOBS,NSOBS, &
                     ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD,                   &
                     LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)
    !
    !:Purpose: Read all this information passed as argument from a
    !          single blob in a file.
    !
    !AUTEUR   - C. THIBEAULT  AVR 91
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IUOR ! NO. D'UNITE FICHIER OBS/RES
    character(len=12), intent(out) :: CETIKET
    character(len=1), intent(out) :: CGRTMIN
    character(len=4), intent(out) :: CITANL(sfcoa_ITEMS)
    character(len=4), intent(out) :: CITRES(sfcoa_ITEMS)
    integer, intent(out) :: ITANL(sfcoa_ITEMS)
    integer, intent(out) :: ITRES(sfcoa_ITEMS)
    integer, intent(out) :: NITANL
    integer, intent(out) :: NITRES
    real,    intent(out) :: DGRW
    integer, intent(out) :: ICUTOFF
    integer, intent(out) :: ISTAMP
    integer, intent(out) :: ISMAJ
    integer, intent(out) :: NSMAJ
    integer, intent(out) :: ISMIN
    integer, intent(out) :: NSMIN
    integer, intent(out) :: ISCOO
    integer, intent(out) :: NSCOO
    integer, intent(out) :: ISOBS
    integer, intent(out) :: NSOBS
    integer, intent(out) :: ISRES
    integer, intent(out) :: NSRES
    integer, intent(out) :: ISCHK
    integer, intent(out) :: NSCHK
    integer, intent(out) :: ISVER
    integer, intent(out) :: NSVER
    integer, intent(out) :: ISEMOD
    integer, intent(out) :: NSEMOD
    integer, intent(out) :: LVANL(MAXLEV)
    integer, intent(out) :: NFHRS
    integer, intent(out) :: NREPTOT
    integer, intent(out) :: LVRES(MAXLEV)
    integer, intent(out) :: NLRES
    integer, intent(out) :: IG1MIN
    integer, intent(out) :: IG2MIN
    integer, intent(out) :: IG3MIN
    integer, intent(out) :: IG4MIN

    !Locals:
    type(OALABEL_struct) :: oalabel
    integer :: IT, ETIKET(3), GRTMIN, label(labelSize)

    label(:) = 0

    CALL READDA(IUOR,LABEL,1,1)
    CALL CHECDA(IUOR)

    oaLabel = TRANSFER(label, oaLabel)

    DGRW      = oaLabel%DGRW
    ICUTOFF   = oaLabel%ICUTOFF
    ISTAMP    = oaLabel%ISTAMP

    ISMAJ     = oaLabel%ISMAJ
    NSMAJ     = oaLabel%NSMAJ
    ISMIN     = oaLabel%ISMIN
    NSMIN     = oaLabel%NSMIN
    ISCOO     = oaLabel%ISCOO
    NSCOO     = oaLabel%NSCOO
    ISOBS     = oaLabel%ISOBS
    NSOBS     = oaLabel%NSOBS
    ISRES     = oaLabel%ISRES
    NSRES     = oaLabel%NSRES
    ISCHK     = oaLabel%ISCHK
    NSCHK     = oaLabel%NSCHK
    ISVER     = oaLabel%ISVER
    NSVER     = oaLabel%NSVER
    ISEMOD    = oaLabel%ISEMOD
    NSEMOD    = oaLabel%NSEMOD

    LVANL(:)  = oaLabel%LVANL(:)
    NFHRS     = oaLabel%NFHRS

    NREPTOT   = oaLabel%NREPTOT
    ETIKET(:) = oaLabel%ETIKET(:)

    LVRES(:)  = oaLabel%LVRES(:)
    NLRES     = oaLabel%NLRES

    ITRES(:)  = oaLabel%ITRES(:)
    NITRES    = oaLabel%NITRES

    ITANL(:)  = oaLabel%ITANL(:)
    NITANL    = oaLabel%NITANL

    N1MIN     = oaLabel%N1MIN
    GRTMIN    = oaLabel%GRTMIN
    IG1MIN    = oaLabel%IG1MIN
    IG2MIN    = oaLabel%IG2MIN
    IG3MIN    = oaLabel%IG3MIN
    IG4MIN    = oaLabel%IG4MIN

    WRITE(CETIKET,'(A4,A4,A4)') ETIKET(1),ETIKET(2),ETIKET(3)
    WRITE(CGRTMIN,'(A1)') GRTMIN

    DO IT=1,NITANL
      WRITE(CITANL(IT),'(A4)') ITANL(IT)
    end DO

    DO IT=1,NITRES
      WRITE(CITRES(IT),'(A4)') ITRES(IT)
    end DO

    WRITE(6,600) CETIKET,CGRTMIN
    WRITE(6,601) (CITANL(IT),IT=1,NITANL)
    WRITE(6,602) (CITRES(IT),IT=1,NITRES)

  600 FORMAT(1X,'CETIKET ',A12,2X,'CGRTMIN ',A1)
  601 FORMAT(1X,'CITANL ',5(A4,1X))
  602 FORMAT(1X,'CITRES ',5(A4,1X))

  end subroutine readlbl

  !--------------------------------------------------------------------------
  ! dopass (private)
  !--------------------------------------------------------------------------
  subroutine dopass(BCORD,BMAJ,BRES,BCHK,LVRES,NLRES,CITRES,LIMLVHU,       &
                    NREP,NLBAND,B,ZTTD,TABL,SSQACC,ASSQACC,SUMACC,ASUMACC, &
                    NUMREJ,NUMACC,NUMREAC,IPASS,IHEM,COVS,RDATA,BFLGS,     &
                    RANVAR,RSCALE,DGRW,QRJPAS1,EMOD,QVCORR,CGRTMIN,        &
                    QSUPCOL,IPRNT,IJMAJ0,NSRES,NSCHK)
    !
    !:Purpose: VERIFICATION DE LA CONSISTENCE HORIZONTALE DES RESIDUS
    !          OBSERVES PAR LA METHODE D'INTERPOLATION OPTIMALE
    !
    !AUTEUR   - M. VALIN  DEC 84
    !
    !REVISION 001 - B. BRASNETT,C.CHARETTE OCT.86
    !               FONCTION VARIABLE POUR LE PNM
    !
    !REVISION 002 - B.BRASNETT, C.CHARETTE, H.MITCHELL OCT. 87. NOUVEAU
    !               STNSCH. CAN DISPLAY OBSERVATION COUNT FOR A GIVEN IDTYP
    !REVISION 003 - C.CHARTTE, H.MITCHELL OCT. 87
    !               DEUX APPELS A NSTNSCH - EXCLURE UN IDTYP (IDTYPX)
    !
    !REVISION 004 - C CHARETTE  FEV 88
    !               CHANGER APPEL A 'STNGTHR' ET A 'SETMVMX'
    !               INTRODUIT VECTEUR QRJPAS1 POUR REMPLACER
    !               L'UTILISATION DE BCOORD(3,*) POUR STORER
    !               L'INDICATEUR DES STNS REJETEES A LA PASSE 1.
    !
    !REVISION 005 - C.CHARETTE B.BRASNETT DEC 88
    !               CHANGEMENT DE NOM DES VARIABLES ASSOCIEES AUX
    !               STATISTIQUES. CHANGEMENT DE LA DEFINITION DE 'CONB'
    !               POUR LE PNM. CHANGEMENT DES CRITERES DE REJECTIONS.
    !
    !REVISION 006 - M. VALIN  C. THIBEAULT   MAR 90
    !               AJOUTER LE CODE MULTITASKING
    !
    !REVISION 007 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    !REVISION 008 - J. HALLE C. CHARETTE JANVIER 93
    !               (JH) DONNEES HUMSAT ET POINTEUR FICHIER PIVOT
    !               (CC) MULTITASKING.
    !
    !REVISION 009 - B. BRASNETT MAR 93
    !               CRITERES DE REJECTION DE TT A 850 MB
    !
    !REVISION 010 - B. Brasnett Nov. 06
    !               REVERT TO USAGE OF STNSCH INSTEAD OF NSTNSCH
    !
    use bitFlags_mod

    implicit none

    !Arguments:
    integer, intent(in) :: LIMLVHU ! DERNIER NIVEAU D'HUMIDITE
    integer, intent(in) :: NLRES ! NOMBRE DE NIVEAUX
    integer, intent(in) :: NSRES ! NOMBRE DE NIVEAUX
    integer, intent(in) :: NSCHK ! NOMBRE DE NIVEAUX
    integer, intent(in) :: NREP ! NOMBRE DE RAPPORTS
    integer, intent(in) :: NLBAND ! NOMBRE DE BANDES
    integer, intent(in) :: IPASS ! PASSE, 1= IDENTIFIE LES STATIONS DOUTEUSES
                                 !        2= VERIFIE LES STATIONS DOUTEUSES EN SE
                                 !           SERVANT DES STATIONS VOISINES ACCEPTEES
                                 !           POUR FAIRE L'INTERPOLATION
    integer, intent(in) :: IHEM ! HEMISPHERE, 2=NORD,3=SUD
    integer, intent(in) :: BCORD(3,5,NREP) ! TABLE DECRIVANT LES STATIONS
    integer, intent(in) :: LVRES(NLRES) ! NIVEAUX DES RESIDUS
    integer, intent(out) :: BFLGS(2,MAXNEIG*NLRES) ! CHAMP D'INDICATEUR
    integer, intent(in) :: BMAJ(NMAJ*NMAJ,3,3) ! GRILLE MAJEURE
    integer, intent(inout) :: BRES(12,NSRES*512/12) ! CHAMP COMPACTE
    integer, intent(inout) :: BCHK(12,NSCHK*512/12) ! RESIDUS ANALYSES A LA STATION
    integer, intent(inout) :: NUMREJ(sfcoa_ITEMS,MAXLEV) ! NOMBRE DE REJETS
    integer, intent(inout) :: NUMACC(sfcoa_ITEMS,MAXLEV) ! NOMBRE DE STATIONS ACCEPTEES
    integer, intent(inout) :: NUMREAC(sfcoa_ITEMS,MAXLEV) ! NOMBRE DE STATIONS RE-ACCEPTEES
    real,    intent(in) :: DGRW !
    real,    intent(in) :: B(NLRES,NLBAND,sfcoa_ITEMS) ! LARGEUR DES FONCTIONS
    real,    intent(out) :: COVS(MAXNEIG*NLRES*3) ! COVARIANCES
    real,    intent(in) :: EMOD(NREP,2) ! FACTEUR D AMPLIFICATION DES ERREURS DE PREVISION
    real,    intent(out) :: RDATA(MAXNEIG*NLRES*sfcoa_ITEMS) ! VOISINS DU POINT A ANALYSER
    real,    intent(out) :: RANVAR(MAXNEIG*NLRES*sfcoa_ITEMS) ! ERREURS D'OBSERVATIONS POUR RESIDUS OBSERVES (0 POUR RESIDUS INTERPOLES)
    real,    intent(out) :: RSCALE(MAXNEIG*NLRES*sfcoa_ITEMS) ! 1, POUR UN RESIDUS OBSERVE (QVTRP = .F.)
                                                              ! ERREUR D'ANALYSE, POUR UN RESIDUS INTERPOLE A
                                                              !                   L'Etape VERTICALE DE L'OA
                                                              !                   (OAVER, VRTFILL, QVTRP=.T.)
    real,    intent(inout) :: SSQACC(sfcoa_ITEMS,MAXLEV) ! SOMME DES CARRES DES RESIDUS ACCEPTES
    real,    intent(inout) :: SUMACC(sfcoa_ITEMS,MAXLEV) ! SOMME DES RESIDUS ACCEPTES
    real,    intent(inout) :: ASSQACC(sfcoa_ITEMS,MAXLEV) ! sum of squares of o-a for accepted observations
    real,    intent(inout) :: ASUMACC(sfcoa_ITEMS,MAXLEV) ! sum of all o-a for accepted observations
    real,    intent(in) :: TABL(NLRES*(NLRES+1)/2,NLBAND,4) ! TABLEAU D'AUTOCOVARIANCES (UU,ZZ,TT,HH)
    real,    intent(in) :: ZTTD(NLRES,NLRES,NLBAND,2) ! TABLEAU DE COVARIANCES CROISEES (Z-T, T-TD)
    CHARACTER(len=4), intent(in) :: CITRES(sfcoa_ITEMS) ! ITEMS A VERIFIER
    CHARACTER(len=1), intent(in) :: CGRTMIN !
    logical, intent(out) :: QRJPAS1(NREP)
    logical, intent(in) :: QVCORR
    logical, intent(in) :: QSUPCOL ! SUPRESSES THE USE OF CO-LOCATED DATA AS PREDICTORS
                                   ! IN THE COMPUTATION OF AN ANALYSED VALUE AT A
                                   ! STATION LOCATION
    logical, intent(out) :: IPRNT
    integer, intent(out) :: IJMAJ0

    !Constants:
    real,    parameter :: ALPHA = 0.2
    real,    parameter :: PFOIS = 1.0
    real,    parameter :: XMISST = -4999.0

    !Locals:
    INTEGER I,IDT,IDTYP,IFIN,INX0
    INTEGER ITEM,IX0,IY0,LAT,LAT1,LAT2,LEV,LL1,LL2,LV,NSTN
    INTEGER ITST,IBIT1,IBIT2,XFLAG
    INTEGER BFLAGS(2,MAXLEV)
    REAL    ALIMRJ,CONB,CONBHU,CRIT,FACTOR,ESQMIN1,ESQMIN2
    REAL    SCHRAD,TEST,XLAT,X0,Y0,ELEV0,XLON
    REAL    ADATA(MAXLEV,sfcoa_ITEMS), OBSERR(MAXLEV,sfcoa_ITEMS)
    REAL    C(sfcoa_ITEMS,sfcoa_ITEMS,MAXLEV)
    REAL    BT(sfcoa_ITEMS,MAXLEV)
    REAL    ESQ(MAXLEV,sfcoa_ITEMS), PRES(MAXLEV,sfcoa_ITEMS)
    REAL    HO_ESQ(MAXLEV,sfcoa_ITEMS), HO_PRES(MAXLEV,sfcoa_ITEMS)
    REAL    XIGNOR(sfcoa_ITEMS,MAXLEV), REJC(sfcoa_ITEMS,MAXLEV)
    LOGICAL QHREJCT, QHREACC
    LOGICAL QPASS1,QPASS2
    LOGICAL QASYM

    !     TASK COMMON, SHARED ONLY WITHIN ONE TASK INVOCATION,
    !     DIFFERENT TASKS DO NOT SHARE THIS BLOCK.
    !     CONTIENT LA LISTE DES VOISINS ET LES DISTANCES
    !
    !     * DX-DY  DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    !     * GMS    FACTEUR D'ECHELLE
    !     * LIST   LISTE DES VOISINS
    !     * NSTX   NOMBRE DE VOISINS
    !     * X-Y    POSITION D'UN VOISIN
    !
    integer :: LIST(MAXNEIG), NSTX
    real :: DX(MAXNEIG), DY(MAXNEIG), GMS(MAXNEIG)
    real :: X(MAXNEIG), Y(MAXNEIG), DELEV(MAXNEIG), ELEV(MAXNEIG)

    !_____SET DATA REJECTION CRITERIA SQUARED FOR WINDS AND HEIGHT
    REJC(1:2,:) = 16.0
    REJC(3,:) = 12.0

    ITST = -1
    IDT = 1

    !_____SET DATA REJECTION CRITERIA SQUARED FOR TEMPERATURE AND ES
    !     ADJUST REJECTION CRITIRIA FOR HEIGHT
    DO I=1,MAXLEV
      REJC(4,I) = 12.
      IF (LVRES(I) .EQ. 850) REJC(4,I) = 20.
      REJC(5,I) = 24.
      REJC(ITEMZ,I) = 25.
      !        IF (LVRES(I).EQ. 100) REJC(ITEMZ,I) = 20.
      !        IF (LVRES(I).EQ. 70) REJC(ITEMZ,I) = 16.
      !        IF (LVRES(I).EQ. 50) REJC(ITEMZ,I) = 16.
      !        IF (LVRES(I).EQ. 30) REJC(ITEMZ,I) = 12.
      !        IF (LVRES(I).EQ. 20) REJC(ITEMZ,I) = 9.
      !        IF (LVRES(I).LE. 10) REJC(ITEMZ,I) = 6.
      !
      IF (LVRES(I).EQ. 200) REJC(ITEMZ,I) = 18.
      IF (LVRES(I).EQ. 150) REJC(ITEMZ,I) = 18.
      IF (LVRES(I).EQ. 100) REJC(ITEMZ,I) = 18.
      IF (LVRES(I).EQ. 70) REJC(ITEMZ,I) = 16.
      IF (LVRES(I).EQ. 50) REJC(ITEMZ,I) = 16.
      IF (LVRES(I).EQ. 30) REJC(ITEMZ,I) = 6.
      IF (LVRES(I).EQ. 20) REJC(ITEMZ,I) = 5.
      IF (LVRES(I).LE. 10) REJC(ITEMZ,I) = 4.
    end DO

    QPASS1 = IPASS .EQ. 1             ! USE REJECTED ONLY DURING PASS 1
    QPASS2 = IPASS .EQ. 2

    !_____INITIALISER LES TABLEAUX 'PRES' ET 'ESQ' A ZERO
    DO ITEM = 1,sfcoa_ITEMS
      DO LV = 1,NLRES
        PRES(LV,ITEM) = 0.
        ESQ(LV,ITEM)  = 0.
      end DO
    end DO

    IFIN = MAXNEIG*NLRES*sfcoa_ITEMS
    DO I=1,IFIN
      RSCALE(I) = 1.
    end DO

50  CONTINUE

    IJMAJ0 = IJMAJ0 + 1
    NSTN   = IJMAJ0

    IF (NSTN .LE. NREP) THEN
      IPRNT = .FALSE.
      IF (NSTN .EQ. 1) IPRNT = .TRUE.

      !_______EXTRAIRE LAT, NIVEAUX, ETC..
      IF(QPASS2 .AND. .NOT. QRJPAS1(NSTN) ) GO TO 50
      LAT = BCORD(1,2,NSTN)
      IX0 = BCORD(IHEM,5,NSTN)
      IY0 = BCORD(IHEM,4,NSTN)
      IF(IX0.EQ.0 .OR. IY0.EQ.0) GO TO 50     ! WRONG HEMISPHERE
      LL1 = BCORD(2,1,NSTN)
      LL2 = BCORD(3,1,NSTN)
      INX0= BCORD(1,1,NSTN)
      if (qpass2) then
        !_________store the values of pres and esq calculated in pass 1
        CALL UNPDATA(BCHK(1,INX0),HO_PRES,BFLAGS,HO_ESQ,sfcoa_ITEMS,LL1,LL2,MAXLEV,NREP)
      endif

      !        XLAT = .0001*LAT - 90.
      XLAT = 0.01*real(BCORD(1,2,NSTN)/100 - 9000)
      XLON = 0.01*real(BCORD(1,3,NSTN)/100)
      IF (IHEM.EQ.2 .AND. XLAT.LT.0.0 .OR.                                            &
          IHEM.EQ.3 .AND. XLAT.GE.0.0    ) GO TO 50
      X0   = (IX0 - 500000) * .1
      Y0   = (IY0 - 500000) * .1

      CALL UNPDATA(BRES(1,INX0),ADATA,BFLAGS,OBSERR,sfcoa_ITEMS,LL1,LL2,MAXLEV,NREP)

      IF(LL1.EQ.0) LL1 = LL2
      IF(LL2.EQ.0) LL2 = LL1

      IDTYP = IBITS(BFLAGS(1,MAX(LL1,LL2)),0,6)
      IF (IDTYP.EQ.63) GO TO 50              ! BAD REPORT

      IF(QPASS1) QRJPAS1(NSTN) = .FALSE.

      LIST(1) = NSTN
      SCHRAD  = 1800.
      IF (QVCORR) THEN
        ELEV0 = real(BCORD(1,5,NSTN))
      ELSE
        ELEV0 = -1000.
      ENDIF
      IF (CITRES(ITEMT) .EQ. 'TM') THEN
        SCHRAD = 450.
      ENDIF
      IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
        SCHRAD = 1000.
      ENDIF
      IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
        SCHRAD = 3000.
      ENDIF
      IF (CITRES(ITEMH) .EQ. 'SD') THEN
        SCHRAD = 600.
      ENDIF
      IF (CITRES(ITEMH) .EQ. 'DM') THEN
        SCHRAD = 600.
      ENDIF
      IF (CITRES(ITEMH) .EQ. 'PR') THEN
        SCHRAD = 600.
      ENDIF

      CALL STNSCH(BMAJ,BCORD,NREP,SCHRAD,X0,Y0,IHEM,2,NSTN,ELEV0, &
                  NSTX,LIST,X,Y,DX,DY,GMS,DELEV,ELEV)
      CONB = 1.

      CONBHU = 1.0

      CALL LATID(FACTOR,LAT1,LAT2,XLAT,NLBAND)

      DO LV=1,NLRES
        DO ITEM=1,ITEMS4
          BT(ITEM,LV) = CONB*((1.0-FACTOR)*B(LV,LAT1,ITEM) + FACTOR*B(LV,LAT2,ITEM))
        end DO
        BT(sfcoa_ITEMS,LV) = CONBHU*((1.0-FACTOR)*B(LV,LAT1,sfcoa_ITEMS) + FACTOR*B(LV,LAT2,sfcoa_ITEMS))
      end DO

      CALL STNGTHR(RDATA,BFLGS,RANVAR,RSCALE,NLRES,sfcoa_ITEMS, &
                   NSTX,BCORD,BRES,NREP,NSRES,LIST,DGRW,IHEM)

      !_______SET C FOR THIS DATA POINT.
      CALL SETMVMX(C,TABL,ZTTD,FACTOR,LAT1,LAT2,sfcoa_ITEMS,   &
                   ITEMS4,NLBAND,NLRES,NLRES*(NLRES+1)/2,XLAT, &
                   EMOD(NSTN,1),EMOD(NSTN,2),CITRES)

      !_______IGNORE RESIDUALS LARGER THAN THESE IN DATA CHECKING
      DO LEV = LL1 , LL2
        XIGNOR(1,LEV) =  8.0*SQRT(C(1,1,LEV))
        XIGNOR(2,LEV) =  XIGNOR(1,LEV)
        IF (CITRES(ITEMZ) .EQ. 'PN' .OR. CITRES(ITEMT) .EQ. 'TS' .OR. CITRES(ITEMT) .EQ. 'TT2M') THEN
          XIGNOR(1,LEV) = 16.0*SQRT(C(1,1,LEV))
          XIGNOR(2,LEV) = XIGNOR(1,LEV)
          XIGNOR(3,LEV) = 10.0*SQRT(C(3,3,LEV))
          XIGNOR(4,LEV) = 12.0*SQRT(C(4,4,LEV))
        ELSE
          XIGNOR(3,LEV) = 9.0*SQRT(C(3,3,LEV))
          XIGNOR(4,LEV) = 9.0*SQRT(C(4,4,LEV))
        ENDIF
        IF (CITRES(ITEMT) .EQ. 'TM') THEN
          IF (CGRTMIN .EQ. 'Z') THEN
            XIGNOR(4,LEV)=4.*SQRT(C(4,4,LEV))
          ELSE
            XIGNOR(4,LEV)=5.*SQRT(C(4,4,LEV))
          ENDIF
          IF (XLAT .GE. 40.5 .AND. XLAT .LE. 42. .AND. XLON .GE. 298. .AND. XLON .LE. 301.) THEN
            XIGNOR(4,LEV)=10.*SQRT(C(4,4,LEV))
            WRITE(6,610)NSTN,XLAT,XLON,XIGNOR(4,LEV)
610         FORMAT('FOR STATION',I6,', LAT=',F9.2,', LONG=',F9.2,                     &
                   ', WITHHOLD OBS MORE THAN',F9.2,'C FROM BACKGROUND.')
          ENDIF
        ENDIF
        IF (CITRES(ITEMT) .EQ. 'BIAS') THEN
          XIGNOR(4,LEV)=5.*SQRT(C(4,4,LEV))
        ENDIF
        IF (CITRES(ITEMT) .EQ. 'SSSA') THEN
          XIGNOR(4,LEV)=5.*SQRT(C(4,4,LEV))
        ENDIF
        XIGNOR(5,LEV) = 12.0*SQRT(C(5,5,LEV))
        IF (CITRES(ITEMH) .EQ. 'SD') THEN
          XIGNOR(5,LEV)=25.*SQRT(C(5,5,LEV))
        ENDIF
        IF (CITRES(ITEMH) .EQ. 'DM') THEN
          XIGNOR(5,LEV)=25.*SQRT(C(5,5,LEV))
        ENDIF
        IF (CITRES(ITEMH) .EQ. 'PR') THEN

          !___________THIS LIMIT APPLIES TO REPORTS ABOUT 400MM/6HOURS GREATER
          !           THAN BACKGROUND
          XIGNOR(5,LEV)= 6.
        ENDIF
      end DO

      itemLoop: DO ITEM = 1, sfcoa_ITEMS   ! BOUCLE SUR LES ITEMS
        IF (CITRES(ITEM) .EQ. 'YY') cycle itemLoop

        !_________CALCULER LES COVARIANCES
        CALL COVARN(COVS,BT,C,DX,DY,NSTX,ITEM,NLRES,LL1,LL2,ALPHA,CITRES,DELEV,CGRTMIN)

        DO LEV = LL1 , LL2              ! BOUCLE SUR LES NIVEAUX
          PRES(LEV,ITEM) = 0.
          ESQ(LEV,ITEM) = 0.
          QASYM = .FALSE.

          !___________CHECK IF DATA PRESENT
          IBIT1 = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(ITEM-2)),7),BOMITED)
          IF (IBIT1 .EQ. BOMITED) cycle
          IF (LVRES(LEV).LT.LIMLVHU .AND. ITEM.EQ.ITEMH) cycle

          !___________CHECK GLOBAL BIT INDICATING ASYMMETRIC TEST TO BE APPLIED
          IF (BTEST(BFLAGS(1,LEV),9)) THEN
            QASYM = .TRUE.
          ENDIF

          IBIT2 = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(ITEM-2)),7),BREJITM)
          QHREJCT = IBIT2 .EQ. BREJITM
          QHREACC = .FALSE.

          !___________ACCEPT REPAIR BOGUS UNCONDITIONALLY
          IF (IDTYP.EQ.11) THEN
            PRES(LEV,ITEM) = ADATA(LEV,ITEM)
            ESQ(LEV,ITEM)  = 0.0
          ELSE IF (QPASS1 .OR. QHREJCT) THEN
            !___________CALCULATE A PREDICTED RESIDUAL USING SURROUNDING DATA
            !           CALCULATE RESIDUAL AND ERROR USING OPTIMUM INTERPOLATION
            CALL ANAL2D(PRES(LEV,ITEM),ESQ(LEV,ITEM),BT,C,COVS, &
                        RANVAR,RSCALE,RDATA,BFLGS,CITRES,       &
                        XIGNOR(1,LEV),IPASS,NSTX,ITEM,LEV,      &
                        NLRES,2,ALPHA,CGRTMIN,QSUPCOL,X,Y,DX,DY,GMS,ELEV)

            !___________DEFINIR LA LIMITE DE REJECTION
            ALIMRJ = REJC(ITEM,LEV)

            !___________AJUSTEMENT DES CRITERES SELON IDTYP
            IF (IDTYP .EQ. 10) ALIMRJ = 4.0 * ALIMRJ
            IF (IDTYP .EQ. 8)  ALIMRJ = ALIMRJ*0.666667
            IF (IDTYP .EQ. 7)  ALIMRJ = ALIMRJ*0.666667

            !___________AJUSTEMENT DES CRITERES  DE GZ(1000,925,850)
            !           POUR TENIR COMPTE DE LA REDUCTION DE L'ERREUR
            !           D'OBSERVATION DES DONNEES DE SURFACE
            IF (CITRES(ITEMZ) .EQ. 'GZ' .AND. ITEM .EQ. ITEMZ .AND. &
                LVRES(LEV).GE. 850)  ALIMRJ = 30.

            !___________AJUSTEMENT DU CRITERE POUR GZ 1000 MB < ZERO DAM
            !           (QASYM DEFINI DANS OAFYL QUAND OBS < TRIAL A 1000 MB)
            IF (CITRES(ITEMZ) .EQ. 'GZ' .AND. ITEM .EQ. ITEMZ .AND.                     &
                LVRES(LEV).EQ.1000 .AND. QASYM)  ALIMRJ = 2.0*ALIMRJ

            !___________REDUCE THE REJECTION TOLERANCE FOR WINDS FROM ACARS/AMDAR
            IF (ITEM.EQ.ITEMV .AND. IDTYP .EQ. 19) ALIMRJ = 8.

            !___________AUGMENTER LE FACTEUR DE REJECTION POUR PNM
            IF( CITRES(ITEM).EQ.'PN' ) ALIMRJ=20.

            !___________CHECK U, V COMPONENTS TOGETHER
            IF (ITEM .EQ. ITEMU) cycle
            IF (ITEM .EQ. ITEMV) THEN

              !___________NE PAS UTILISER UNE VALEUR DE ESQ PLUS GRANDE QUE PFOIS
              !           LA VALEUR DEL ERREUR DE PREVISION NON AMPLIFIEE
              !           DANS LE CALCUL DE CRIT,SAUF A 1000MB .
              IF(LVRES(LEV) .NE. 1000) THEN
                ESQMIN1 = MIN(ESQ(LEV,ITEMU),                   &
                          PFOIS*C(ITEMU,ITEMU,LEV)/ EMOD(NSTN,1))
                ESQMIN2 = MIN(ESQ(LEV,ITEMV),                   &
                          PFOIS*C(ITEMV,ITEMV,LEV)/ EMOD(NSTN,1))
              ELSE
                ESQMIN1 = ESQ(LEV,ITEMU)
                ESQMIN2 = ESQ(LEV,ITEMV)
                IF (CITRES(ITEMZ) .EQ. 'PN') ALIMRJ = 0.5*ALIMRJ

                !               SET CRITERION FOR REJECTING WIND FROM LAND SURFACE STN
                IF (IDTYP .EQ. 5) ALIMRJ = 4.0
              ENDIF
              CRIT = (ESQMIN1 + ESQMIN2 + 2.*OBSERR(LEV,ITEMV)) * ALIMRJ
              TEST = (PRES(LEV,ITEMU) - ADATA(LEV,ITEMU))**2 + &
                     (PRES(LEV,ITEMV) - ADATA(LEV,ITEMV))**2
            ELSE
              IF (ITEM .EQ. ITEMT) THEN
                IF ((CITRES(ITEMT) .EQ. 'TS') .AND. CITRES(ITEMH) .NE. 'HR') THEN
                  ALIMRJ = 1.5*ALIMRJ
                ENDIF
              ENDIF
              IF (CITRES(ITEMH) .EQ. 'TD' .AND. ITEM .EQ. ITEMH)   &
                  ALIMRJ = 16.0
              IF (CITRES(ITEMT) .EQ. 'TT2M' .AND. ITEM .EQ. ITEMT) &
                  ALIMRJ = 8.0
              IF (CITRES(ITEMH) .EQ. 'HR' .AND. ITEM .EQ. ITEMH)   &
                  ALIMRJ = 2.0
              IF (CITRES(ITEMH) .EQ. 'SD' .AND. ITEM .EQ. ITEMH)   &
                  ALIMRJ = 25.0
              IF (CITRES(ITEMH) .EQ. 'DM' .AND. ITEM .EQ. ITEMH)   &
                  ALIMRJ = 100.0
              IF (CITRES(ITEMH) .EQ. 'PR' .AND. ITEM .EQ. ITEMH)   &
                  ALIMRJ = (4. - MAX((ABS(XLAT)-30.)/60., 0.))*ALIMRJ

              IF ((CITRES(ITEMT) .EQ. 'TM' .OR.                    &
                   CITRES(ITEMT) .EQ. 'BIAS') .AND. ITEM .EQ. ITEMT)THEN
                IF (IDTYP .EQ. 12) ALIMRJ= 5.0
                IF (CGRTMIN .EQ. 'Z') THEN
                  IF (IDTYP .EQ. 13 .OR. IDTYP .EQ. 12) THEN
                    ALIMRJ = 4.0
                  ELSEIF (IDTYP .EQ. 8  .OR. IDTYP .EQ. 21 .OR. &
                          IDTYP .EQ. 22 .OR. IDTYP .EQ. 23 .OR. &
                          IDTYP .EQ. 24) THEN
                    ALIMRJ = 4.0
                  ELSE
                    ALIMRJ = 7.0
                  ENDIF
                ELSE
                  !       TYPE 13 - DRIFTER
                  !       TYPE 10 - ANALYSIS BOGUS
                  IF (IDTYP .EQ. 13 .OR. IDTYP .EQ. 10) THEN
                    ALIMRJ = 5.00
                    !       TYPE 17 - AMSR
                  ELSEIF (IDTYP .EQ. 17) THEN
                    alimrj = 4.
                    !       TYPE 20 - TRMM
                  ELSEIF (IDTYP .EQ. 20) THEN
                    alimrj = 2.0
                    !       TYPE 15 - WSAT
                  ELSEIF (IDTYP .EQ. 15) THEN
                    !                    alimrj = 3.6
                    alimrj = 4.0
                    !       TYPE  8 - SATOB
                  ELSEIF (IDTYP .EQ. 8) THEN
                    ALIMRJ = 4.8
                    !       TYPE 18 - BATHY (ARGO FLOAT)
                  ELSEIF (IDTYP .EQ. 18) THEN
                    ALIMRJ = 9.0
                    !       TYPE 26 - MODIS 4u
                  ELSEIF (IDTYP .EQ. 26) THEN
                    ALIMRJ = 7.2
                  ELSE
                    !       TYPE  6 - SHIP
                    !       TYPE 12 - MOORED BUOY
                    !       TYPE 21 - ATSR - DAY
                    !       TYPE 22 - ATSR - NIGHT
                    !       TYPE 23 - MCSST - DAY
                    !       TYPE 24 - MCSST - NIGHT
                    ALIMRJ = 7.2
                  ENDIF
                ENDIF
              ENDIF
              IF ((CITRES(ITEMT) .EQ. 'SSSA') .AND. ITEM .EQ. ITEMT) THEN
                !               TYPE 13 - DRIFTER
                IF (IDTYP .EQ. 13) THEN
                    ALIMRJ = 3.0
                ENDIF
                !               TYPE 25 - TESAC
                IF (IDTYP .EQ. 25) THEN
                    ALIMRJ = 5.0
                ENDIF
              ENDIF
              IF (CITRES(ITEMZ) .EQ. 'PN' .AND. ITEM .EQ. ITEMZ .AND. QASYM) &
                   ALIMRJ = 2.0*ALIMRJ
              IF (CITRES(ITEM) .EQ. 'UV') ALIMRJ = 0.3*ALIMRJ
              IF(LVRES(LEV) .NE. 1000) THEN
                IF(CITRES(ITEM) .NE. 'ES') THEN
                  ESQMIN1 = MIN(ESQ(LEV,ITEM),PFOIS*C(ITEM,ITEM,LEV)/ EMOD(NSTN,1))
                ELSE
                  ESQMIN1 = MIN(ESQ(LEV,ITEM),PFOIS*C(ITEM,ITEM,LEV)/ EMOD(NSTN,2))
                ENDIF
              ELSE
                ESQMIN1 = ESQ(LEV,ITEM)
              ENDIF

              CRIT = (ESQMIN1 + OBSERR(LEV,ITEM)) * ALIMRJ
              TEST = (PRES(LEV,ITEM) - ADATA(LEV,ITEM))**2
              IF (IDTYP .EQ. 10) CRIT = 4.0 * CRIT
              IF ((LVRES(LEV) .LE. 150 .AND. ITEM .NE. ITEMH) .OR. &
                  (CITRES(ITEMT) .NE. 'TM' .AND. IDTYP .EQ. 7)) THEN
                CRIT = CRIT*0.666667
              ENDIF
            ENDIF

            QHREJCT = TEST .GT. CRIT
            QHREACC  = QPASS2 .AND. .NOT. QHREJCT

          ELSE
            cycle
          ENDIF

          IF (ITEM .GT. 1) THEN
            IF (QHREJCT) THEN
              IF (QPASS1) THEN
                !_________________INCREMENT COUNTER FOR REJECTED DATA
                NUMREJ(ITEM,LEV) = NUMREJ(ITEM,LEV) + 1
                IF(.NOT.QRJPAS1(NSTN)) QRJPAS1(NSTN) = .TRUE.
                XFLAG = 0
                CALL MVBITS(BREJITM,0,7,XFLAG,7*MAX(0,(ITEM-2)))
                BFLAGS(2,LEV) = IOR(BFLAGS(2,LEV),XFLAG)
              ENDIF
            ELSE
              !_______________INCREMENT COUNTERS FOR ACCEPTED DATA
              NUMACC(ITEM,LEV) = NUMACC(ITEM,LEV) + 1
              SSQACC(ITEM,LEV) = SSQACC(ITEM,LEV) + ADATA(LEV,ITEM) * ADATA(LEV,ITEM)
              ASSQACC(ITEM,LEV) = ASSQACC(ITEM,LEV) +                             &
                   (ADATA(LEV,ITEM)-PRES(LEV,ITEM))*(ADATA(LEV,ITEM)-PRES(LEV,ITEM))
              SUMACC(ITEM,LEV) = SUMACC(ITEM,LEV) + ADATA(LEV,ITEM)
              ASUMACC(ITEM,LEV) = ASUMACC(ITEM,LEV) +  (ADATA(LEV,ITEM)-PRES(LEV,ITEM))
              IF (ITEM .EQ. 2) THEN
                SSQACC(ITEM,LEV) = SSQACC(ITEM,LEV) + ADATA(LEV,ITEMU) * ADATA(LEV,ITEMU)
                ASSQACC(ITEM,LEV) = ASSQACC(ITEM,LEV) +                    &
                                      (ADATA(LEV,ITEMU)-PRES(LEV,ITEMU)) * &
                                      (ADATA(LEV,ITEMU)-PRES(LEV,ITEMU))
              ENDIF
              IF (QPASS2 .AND. QHREACC) THEN
                NUMREJ(ITEM,LEV) = NUMREJ(ITEM,LEV) - 1
                NUMREAC(ITEM,LEV) = NUMREAC(ITEM,LEV) + 1
                XFLAG = 0
                CALL MVBITS(BHREACC,0,7,XFLAG,7*MAX(0,(ITEM-2)))
                BFLAGS(2,LEV) = IOR(BFLAGS(2,LEV),XFLAG)
                XFLAG = 0
                CALL MVBITS(BREJITM,0,7,XFLAG,7*MAX(0,(ITEM-2)))
                BFLAGS(2,LEV) = IAND(BFLAGS(2,LEV),NOT(XFLAG))
              ENDIF
            ENDIF
          ENDIF
        end DO ! LEV
      end DO itemLoop

      IF (QPASS2) THEN
        DO ITEM = 1,sfcoa_ITEMS
          DO LV = 1,NLRES
            IF (ESQ(LV,ITEM) .EQ. 0.) THEN
              PRES(LV,ITEM) = HO_PRES(LV,ITEM)
              ESQ(LV,ITEM)  = HO_ESQ(LV,ITEM)
            ENDIF
          end DO
        end DO
      ENDIF
      CALL PACDATA(BRES(1,INX0),ADATA,BFLAGS,OBSERR,sfcoa_ITEMS, &
                   LL1,LL2,MAXLEV,NREP)
      CALL PACDATA(BCHK(1,INX0),PRES,BFLAGS,ESQ,sfcoa_ITEMS,     &
                   LL1,LL2,MAXLEV,NREP)

      GO TO 50
    ENDIF

  end subroutine dopass

  !--------------------------------------------------------------------------
  ! stnsch (private)
  !--------------------------------------------------------------------------
  subroutine stnsch(BMAJ,BCORD,NREP,RANGE,X0,Y0,IHEM,NSTX0,NSTN, &
                    ELEV0,NSTX,LIST,X,Y,DX,DY,GMS,DELEV,ELEV)
    !
    !:Purpose: FIND NEAREST NEIGHBOURS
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
    !OBJET(STNSCH)
    !         TROUVER LES PLUS PROCHES VOISINS D'UN POINT DONNE POUR
    !         L'ANALYSE OBJECTIVE. STNSCH SERT AUSSI BIEN POUR TROUVER
    !         LES VOISINS D'UNE STATION QUE D'UN POINT DE LA GRILLE
    !         D'ANALYSE
    !
    ! BIT LAYOUT OF (BMAJ(1,1,N),N=1,3)
    ! BIT 0 IS ON THE RIGHT OF THE WORD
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
    use bitFlags_mod

    implicit none

    !Arguments:
    integer, intent(in) :: IHEM ! CODE INDIQUANT SI ON SE SERT DES LISTES DE L'HEMISPHERE, NORD (IHEM = 2) OU DE L'HEMISPHERE SUD (IHEM = 3).
    integer, intent(in) :: NREP !
    integer, intent(in) :: NSTN ! NO DE LA STATION
    integer, intent(in) :: NSTX0 ! POSITION DE DEPART DANS LA LISTE DE REMPLISSAGE
    integer, intent(in) :: BMAJ(NMAJ,NMAJ,3,3) ! TABLE DECRIVANT LES NOEUDS DE LA GRILLE MAJEURE
    integer, intent(in) :: BCORD(3,5,NREP) ! TABLE DECRIVANT LES STATIONS
    real,    intent(in) :: RANGE ! NOMBRE DE MAILLES DE LA GRILLE MAJEURE A FOUILLER AUTOUR DU POINT CENTRAL X0,Y0.
    real,    intent(in) :: X0 ! COORDONNEES EN POINTS DE GRILLE DU POINT POUR LEQUEL ON DESIRE OBTENIR LES PLUS PROCHES VOISINS.
    real,    intent(in) :: Y0 ! COORDONNEES EN POINTS DE GRILLE DU POINT POUR LEQUEL ON DESIRE OBTENIR LES PLUS PROCHES VOISINS.
    real,    intent(in) :: ELEV0 !
    integer, intent(out) :: NSTX ! NOMBRE DE VOISINS
    integer, intent(out) :: LIST(MAXNEIG) ! LISTE DES VOISINS
    real,    intent(out) :: X(MAXNEIG) ! POSITION D'UN VOISIN
    real,    intent(out) :: Y(MAXNEIG) ! POSITION D'UN VOISIN
    real,    intent(out) :: DX(MAXNEIG) ! DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    real,    intent(out) :: DY(MAXNEIG) ! DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    real,    intent(out) :: GMS(MAXNEIG) ! FACTEUR D'ECHELLE
    real,    intent(out) :: DELEV(MAXNEIG) !
    real,    intent(out) :: ELEV(MAXNEIG) !

    !Locals:
    REAL RSQ(MAXNEIG)
    INTEGER DSTLIST(MAXNEIG)
    INTEGER DISTMAX, I, J, JJ, IX, IX01, IY, IY01, LINK, DIST2
    INTEGER IX02, IY02
    REAL GMP0, GMPBAR, DLTX, DLTY, RANGEP, XXX, YYY
    INTEGER IBITNO
    LOGICAL BTEST

    NSTX = NSTX0 - 1
    DSTLIST(NSTX) = 0
    GMP0 = GMP(X0,Y0)

    RANGEP = RANGE * GMP0

    DISTMAX = NINT(RANGEP*RANGEP)
    IX01 = INT( (X0-RANGEP) / D60KM + PI )
    IX02 = INT( (X0+RANGEP) / D60KM+0.999999+PI )
    IY01 = INT( (Y0-RANGEP) / D60KM+PJ )
    IY02 = INT( (Y0+RANGEP) / D60KM+0.999999+PJ )

    DO I=MAX(1,IX01),MIN(NMAJ,IX02)
      DO J=MAX(1,IY01),MIN(NMAJ,IY02)
        IF(IHEM.EQ.2) IBITNO = 1
        IF(IHEM.EQ.3) IBITNO = 3
        IF(BTEST(BMAJ(I,J,1,3),IBITNO)) THEN
          LINK = BMAJ(I,J,IHEM,2)
10        IF(LINK.NE.NSTN .AND. LINK.NE.0)THEN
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
20            IF (DSTLIST(JJ-1).GT.DIST2 .AND. JJ.GT.NSTX0) THEN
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
      end DO
    end DO

    DO I=1 , NSTX
      LINK = LIST(I)
      IF (LINK .NE. 0) THEN
        IY = BCORD(IHEM,4,LINK)
        IX = BCORD(IHEM,5,LINK)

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
        ELEV(I) = real(BCORD(1,5,LINK))
        DELEV(I) = ELEV(I) - ELEV0
      ENDIF
    end DO

  contains

    function gmp(XX,YY) result(distance)
      implicit none

      !Arguments:
      real, intent(in) :: XX
      real, intent(in) :: YY

      !Results:
      real :: distance

      distance = (XX*XX + YY*YY + RE2KM) * CMKM

    end function gmp

  end subroutine stnsch

  !--------------------------------------------------------------------------
  ! stngthr (private)
  !--------------------------------------------------------------------------
  subroutine stngthr(RDATA,BFLAGS,RANVAR,RSCALE,NLEV,ITEMS,NSTX, &
                     BCORD,BRES,NSTNS,NSRES,LIST,DGRW,IHEM)
    !
    !:Purpose: DE-COMPACTE LES DONNEES ET TRAITE LES DONNEES
    !          A UN SEUL NIVEAU.
    !
    !AUTEUR   - M. VALIN  DEC 84
    !
    !REVISION 001 - C CHARETTE  FEV 88
    !               APPEL A UVTRAN POUR FAIRE ROTATION DE U,V
    !               DANS LA ZONE TROPICALE.
    !               (IE. QUAND UNE STN DE L'HEM SUD SERT DE VOISIN
    !                A UN POINT CIBLE DE L'HEM NORD)
    !
    !REVISION 002 - C. THIBEAULT  AVR 91
    !               DOCUMENTATION
    !REVISION 003 - C. CHARETTE AVR 92
    !               CONVERSION A LA NEC
    !
    !OBJET    - (1) DE-COMPACTE LES DONNEES DES NSTX VOISINS
    !         - (2) GENERE DES COLONNES POUR LES DONNEES A UN SEUL NIVEAU
    !         - (3) DEFINIT LES VARIABLES RANVAR ET SCALE DEPENDANT SI LA
    !               DONNEE EST OBSERVEE OU CALCULEE.
    !
    use bitFlags_mod

    implicit none

    !Arguments:
    integer, intent(in) :: IHEM ! HEMISPHERE DU POINT CIBLE (=2-NORD =3-SUD)
                                ! FALSE = PAS D'APPEL
    integer, intent(in) :: ITEMS ! NOMBRE D'ITEMS
    integer, intent(in) :: NLEV ! NOMBRE DE NIVEAUX
    integer, intent(in) :: NSRES ! NOMBRE DE NIVEAUX
    integer, intent(in) :: NSTNS ! NOMBRE TOTAL DE STATIONS
    integer, intent(in) :: NSTX ! NOMBRE DE VOISINS
    integer, intent(out) :: BFLAGS(2,NLEV,MAXNEIG) ! CHAMPS D'INDICATEUR
    integer, intent(in) :: BRES(12,NSRES*512/12) ! CHAMP DES DONNEES COMPACTEES
    integer, intent(in) :: BCORD(3,5,NSTNS) ! TABLE DECRIVANT LES STATIONS
    integer, intent(in) :: LIST(MAXNEIG) ! CHAMP DE VOISINS
    real,    intent(in) :: DGRW ! ORIENTATION DE LA GRILLE P.S. NORD
    real,    intent(out) :: RDATA(NLEV,ITEMS,MAXNEIG) ! CHAMPS DE RESIDUS
    real,    intent(out) :: RANVAR(NLEV,ITEMS,MAXNEIG) ! ERREURS D'OBSERVATION POUR LES DONNEES OBSERVEES
                                                       ! ET ERREURS D'INTERPOLATION POUR LES DONNEES
                                                       ! CALCULEES
    real,    intent(out) :: RSCALE(NLEV,ITEMS,MAXNEIG) ! IF (VTERP = .F.) = 1.0
                                                       ! IF (VTERP = .T.) 1. - (RELATIVE ERROR OF
                                                       !            INTEGRATION OF VERTICAL ANALYSIS STEP)

    !Locals:
    INTEGER INDX, ISTN, INX0, IT, LEV, L1, L2, LON
    INTEGER ITMFLG, LAT
    REAL    XLAT, XLON

    DO INDX = 1 , NSTX
      ISTN = LIST(INDX)
      IF (ISTN .EQ. 0) cycle
      INX0 = BCORD(1,1,ISTN)
      L1 = BCORD(2,1,ISTN)
      L2 = BCORD(3,1,ISTN)
      IF(L1.EQ.0)THEN
        L1 = L2
      ENDIF
      IF(L2.EQ.0)THEN
        L2 = L1
      ENDIF

      DO LEV=1,NLEV
        BFLAGS(1,LEV,INDX) = 0
        BFLAGS(2,LEV,INDX) = 0
      end DO

      !________(1) DE-COMPACTE LES DONNEES DES NSTX VOISINS
      CALL UNPDATA(BRES(1,INX0),RDATA(1,1,INDX),BFLAGS(1,1,INDX),RANVAR(1,1,INDX),ITEMS,L1,L2,NLEV,NSTNS)

      IF(BCORD(IHEM,2,ISTN) .EQ.1) THEN
        LON = BCORD(1,3,ISTN)
        LAT = BCORD(1,2,ISTN)
        XLON = LON * 0.0001
        XLAT = 0.0001*LAT - 90.
        CALL UVTRAN(RDATA(1,1,INDX),RDATA(1,2,INDX),NLEV,L1,L2,XLON,DGRW,IHEM,.FALSE.)
      ENDIF

!________(3) DEFINIT LES VARIABLES RANVAR ET RSCALE DEPENDANT SI LA
!        DONNEE EST OBSERVEE OU CALCULEE.
      DO IT=1,ITEMS
        DO LEV=L1,L2
          ITMFLG = IBITS(BFLAGS(2,LEV,INDX),7*MAX(0,(IT-2)),7)
          ITMFLG = IAND(ITMFLG,BVTERP)
          IF (ITMFLG.EQ.0) THEN
            RSCALE(LEV,IT,INDX) = 1.0
            RANVAR(LEV,IT,INDX) = RANVAR(LEV,IT,INDX)
          ELSE
            RSCALE(LEV,IT,INDX) = 1.0-0.01*RANVAR(LEV,IT,INDX)
            RANVAR(LEV,IT,INDX) = 0.0
          ENDIF
        END DO
      END DO

    END DO ! INDX

  end subroutine stngthr

  !--------------------------------------------------------------------------
  ! uvtran (private)
  !--------------------------------------------------------------------------
  subroutine uvtran(U,V,NLEV,L1,L2,XLON,DGRW,IHEM,QLALO)
    !
    !:Purpose: TRANSFORME LES COMPOSANTES U,V D'UNE GRILLE P.S. (DGRW)
    !          A UNE GRILLE P.S. (-DGRW+180.) OU VICE VERSA.
    !
    !          FAIT LA ROTATION DES COMPOSANTES DU VENT DE COORDONNEES
    !           POLAIRE STEREOGRAPHIQUE D'ORIENTATION 'DGRW' ('-DGRW+180')
    !           A COORDONNEES LAT-LON SI QLALO = .TRUE., OU BIEN A P.S.
    !           D'ORIENTATION '-DGRW+180' ('DGRW') SI QLALO = .FALSE..
    !           LA VALEUR DE IHEM DETERMINE L'ORIENTATION DE LA P.S.
    !           D'ENTREE (IE: IHEM=2 IMPLIQUE HSUD, DONC -DGRW+180)
    !
    !AUTEUR   - C. CHARETTE  JAN 88
    !
    !REVISION 001 - C. THIBEAULT  AVR 91
    !               DOCUMENTATION
    !
    !NOTE     - 1. CETTE SOUS-ROUTINE S'APPLIQUE A L'OA SEULEMENT ET
    !              CONCERNE LES DONNEES AUX STATIONS.
    !           2. P.S. AVEC ORIENTATION DGRW EST LA GRILLE DE TRAVAIL POUR
    !              L'HEMISPHERE NORD ET S'APPLIQUE POUR LES VENTS AUX
    !              STATIONS DE L'HEMISPHERE NORD (LAT .GE. -0.0001)
    !           3. P.S. AVEC ORIENTATION -DGRW+180 EST LA GRILLE DE TRAVAIL
    !              POUR L'HEMISPHERE SUD ET S'APPLIQUE POUR LES VENTS AUX
    !              STATIONS DE L'HEMISPHERE SUD.
    !           4. CETTE SOUS-ROUTINE EST UTILISEE DANS LES MODULES SUIVANTS
    !              A) STNGTHR (APPELLE PAR OACHK ET OAHOR) POUR CHANGER LES
    !                 COMPOSANTES U,V POUR LES STATIONS DANS LES TROPIQUES
    !              B) PSWROT (APPELLE DANS OARES, OAEVA, DISGRP POUR ALLER
    !                 DE P.S. A LAT-LON.
    !
    implicit none

    !Arguments:
    INTEGER, intent(in) :: L1 ! NIVEAU DE DEPART
    integer, intent(in) :: L2 ! NIVEAU DE FIN
    integer, intent(in) :: NLEV ! NOMBRE MAXIMUM DE NIVEAU
    integer, intent(in) :: IHEM ! HEMISPHERE, 1=NORD, 2=SUD
    real,    intent(in) :: DGRW ! ORIENTATION DE LA GRILLE POLAIRE STEREOGRAPHIQUE
                                ! NORD. (ORIENTATION DE P.S. SUD = -DGRW+180.)
    real,    intent(in) :: XLON ! LONGITUDE DE LA STATION
    real,    intent(inout) :: U(NLEV) ! COMPOSANTE U DU VENT (ENTREE PS, SORTIE LL OU PS)
    real,    intent(inout) :: V(NLEV) ! COMPOSANTE V DU VENT
    logical, intent(in) :: QLALO ! CLE LOGIQUE, TRUE = P.S. A LAT-LON
                                 ! FALSE= P.S. A LAT-LON A P.S.

    !Constants:
    real, parameter :: DGTORD = ACOS(-1.)/180.
    real, parameter :: PIE    = ACOS(-1.)
    real, parameter :: XMISS  = -4999.

    !Locals:
    INTEGER LEV
    REAL    A2,DGRN,DGRS,DLON,RLON,UL,VL,XLN,XLS

    DGRN = DGRW * DGTORD
    DGRS = (-DGRW + 180.) * DGTORD
    XLN  = XLON * DGTORD
    XLS  = -XLN

    IF(IHEM .EQ. 2) THEN               !HEM NORD

      !_______US,VS A UL,VL
      !       UL,VL A UN,VN
      RLON = XLS + DGRS
      A2   = PIE/2. + DGRN
      DLON = XLN + A2
    ELSE

      !_______UN,VN A UL,VL
      !       UL,VL A US,VS
      RLON = XLN + DGRN
      A2   = PIE/2. + DGRS
      DLON = XLS + A2
    ENDIF

    DO LEV = L1, L2
      IF(U(LEV) .GT. XMISS) THEN
        UL = -U(LEV)*SIN(RLON) + V(LEV)*COS(RLON)
        VL = -U(LEV)*COS(RLON) - V(LEV)*SIN(RLON)
        IF (QLALO) THEN   ! P.S. A LAT-LON
          U(LEV) = UL
          V(LEV) = VL
        ELSE              ! LAT-LON A P.S.
          U(LEV) =  UL*COS(DLON) - VL*SIN(DLON)
          V(LEV) =  UL*SIN(DLON) + VL*COS(DLON)
        ENDIF
      ENDIF
    end DO

  end subroutine uvtran

  !--------------------------------------------------------------------------
  ! setmvmx (private)
  !--------------------------------------------------------------------------
  subroutine setmvmx(COEFMX,TABLES,ZT,FACTOR,LAT1,LAT2,    &
                     ITEMS,ITEMS4,NLBAND,NLEV,NSYMTX,XLAT, &
                     FACD,FACH,CITRES)
    !
    !:Purpose: SET UP THE MATRIX WHICH CONTROLS THE MULTI-VARIATE
    !          ASPECT OF THE OA.
    !          IT IS ASSUMED THAT THE OA VARIABLES ARE STORED IN
    !          THE ORDER U,V,Z,T,HU.
    !
    !AUTHOR   - H. MITCHELL  -  C. THIBEAULT  AUG 83
    !
    !REVISION 001 - C. CHARETTE  FEV 88
    !               AJOUTE VARIABLE ISIGN POUR TENIR COMPTE DU SIGNE
    !               DU PARAMETRE DE CORIOLIS SELON LA LATITUDE XLAT
    !               DU POINT CIBLE.(POUR UZ,VZ,UT,VT)
    !
    !REVISION 002 - B.BRASNETT DEC 88
    !               CHANGEMENT DE NOM DES VARIABLES ASSOCIEES AUX STATS.
    !
    !REVISION 003 - C.CHARETTE FEV 90
    !               FACTEURS D'AMPLIFICATION. FACTEUR XMU
    !
    !REVISION 004 - C. THIBEAULT  AVR 91
    !               DOCUMENTATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: ITEMS ! NUMBER OF ITEMS ANALYSED (PRESENTLY U,V,Z,T AND HU).
    integer, intent(in) :: ITEMS4 ! ITEMS-1 (U,V COMBINED AS ONE)
    integer, intent(in) :: LAT1 !
    integer, intent(in) :: LAT2 !
    integer, intent(in) :: NLBAND ! NUMBER OF LATITUDE BAND
    integer, intent(in) :: NLEV !
    integer, intent(in) :: NSYMTX ! NUMBER OF ELEMENTS IN THE COMPRESSED SYMETRIC MATRIX
    real,    intent(in) :: FACD ! FACTEUR D'AMPLIFICATION VARIABLES DYNAMIQUES
    real,    intent(in) :: FACH ! FACTEUR D'AMPLIFICATION VARIABLE  HUMIDITE
    real,    intent(in) :: FACTOR !
    real,    intent(in) :: XLAT ! LATITUDE DU POINT CIBLE
    real,    intent(out) :: COEFMX(ITEMS,ITEMS,NLEV) ! VARIANCES AU POINT CIBLE
    real,    intent(in) :: TABLES(NSYMTX,NLBAND,ITEMS4) ! FORECAST ERROR VARIANCE
    real,    intent(in) :: ZT(NLEV,NLEV,NLBAND) ! HEIGHT, TEMP. CROSS VARIANCE, CROSS-CORRELATIONS BETWEEN DIFFERENT ITEMS.
    CHARACTER(len=4), intent(in) :: CITRES(ITEMS) !

    !Constants:
    real, parameter :: SEUILAT = 30.
    real, parameter :: PI = ACOS(-1.)

    !Locals:
    INTEGER LEV,LEVLEV
    REAL    XMU,VCOV11,VCOV13,VCOV14,VCOV33,VCOV34,VCOV44,VCOV55

    IF(ABS(XLAT) .LT. SEUILAT) THEN
      XMU = SIN( 0.5 * PI * XLAT / SEUILAT )
    ELSE
      XMU = SIGN(1.,XLAT)
    ENDIF

    DO LEV=1,NLEV
      LEVLEV = LEV*(LEV+1)/2
      VCOV11 = (1.0-FACTOR)*TABLES(LEVLEV,LAT1,1) +  &
                  FACTOR * TABLES(LEVLEV,LAT2,1)
      VCOV33 = (1.0-FACTOR)*TABLES(LEVLEV,LAT1,2) +  &
                  FACTOR * TABLES(LEVLEV,LAT2,2)
      VCOV34 = (1.0-FACTOR)*ZT(LEV,LEV,LAT1) +       &
                  FACTOR * ZT(LEV,LEV,LAT2)
      VCOV44 = (1.0-FACTOR)*TABLES(LEVLEV,LAT1,3) +  &
                  FACTOR * TABLES(LEVLEV,LAT2,3)
      VCOV55 = (1.0-FACTOR)*TABLES(LEVLEV,LAT1,4) +  &
                  FACTOR * TABLES(LEVLEV,LAT2,4)
      VCOV13 = XMU * SQRT (VCOV11*VCOV33)
      VCOV14 = (VCOV34/VCOV33)*VCOV13

      !_______AMPLIFIER LES VARIANCES ET LES COVARIANCES
      VCOV11 = VCOV11 * FACD
      VCOV33 = VCOV33 * FACD
      VCOV34 = VCOV34 * FACD
      VCOV44 = VCOV44 * FACD
      VCOV13 = VCOV13 * FACD
      VCOV14 = VCOV14 * FACD
      IF (CITRES(5) .NE. 'SD') THEN
        VCOV55 = VCOV55 * FACH
      ENDIF
      COEFMX(1,1,LEV) =  VCOV11
      COEFMX(2,2,LEV) =  VCOV11
      COEFMX(1,2,LEV) =  VCOV11
      COEFMX(2,1,LEV) =  COEFMX(1,2,LEV)
      COEFMX(1,3,LEV) =  VCOV13
      COEFMX(3,1,LEV) = -VCOV13
      COEFMX(1,4,LEV) =  VCOV14
      COEFMX(4,1,LEV) = -VCOV14
      COEFMX(2,3,LEV) = -VCOV13
      COEFMX(3,2,LEV) =  VCOV13
      COEFMX(2,4,LEV) = -VCOV14
      COEFMX(4,2,LEV) =  VCOV14
      COEFMX(3,3,LEV) =  VCOV33
      COEFMX(3,4,LEV) =  VCOV34
      COEFMX(4,3,LEV) =  VCOV34
      COEFMX(4,4,LEV) =  VCOV44
      COEFMX(5,5,LEV) =  VCOV55
    end DO

  end subroutine setmvmx

  !--------------------------------------------------------------------------
  ! covarn (private)
  !--------------------------------------------------------------------------
  subroutine covarn(CO,C,V,DX,DY,M,I1,N,N1,N2,ALPHA,CITANL,DELEV,CGRTMIN)
    !
    !:Purpose: COVARIANCES N NIVEAUX M POINTS
    !
    !AUTHOR   - B. BRASNETT  MAY 97 (ADAPTED FROM COVARN)
    !
    implicit none

    !Arguments:
    integer, intent(in) :: M ! NOMBRE DE POINTS
    integer, intent(in) :: I1 ! ITEM
    integer, intent(in) :: N ! NOMBRE DE NIVEAUX
    integer, intent(in) :: N1 ! NIVEAU DE DEPART
    integer, intent(in) :: N2 ! DERNIER NIVEAU
    real,    intent(in) :: ALPHA ! POIDS POUR DEUXIEME TERME DANS LES FONCTIONS DE CORRELATION
    real,    intent(in) :: DX(M) ! DISTANCES EN X ENTRE LE POINT CIBLE ET CHACUNE DES STATIONS.
    real,    intent(in) :: DY(M) ! DISTANCES EN Y ENTRE LE POINT CIBLE ET CHACUNE DES STATIONS.
    real,    intent(out) :: CO(M,N,3) ! COVARIANCES
    real,    intent(in) ::  DELEV(M) ! LIST OF ELEVATION DIFFERENCES
    real,    intent(in) :: C(sfcoa_ITEMS,MAXLEV) ! COEFFICIENTS DES FONCTIONS DE COVARIANCE HORIZONTALE
    real,    intent(in) :: V(sfcoa_ITEMS,sfcoa_ITEMS,MAXLEV) ! RELIE AUX FONCTIONS DE COVARIANCE (INITIALIZE PAR SETMVMX).
    character(len=4), intent(in) :: CITANL(sfcoa_ITEMS) ! LIST OF ITEMS TO ANALYSE
    character(len=1), intent(in) :: CGRTMIN !

    !Constants:
    real, parameter :: THIRD  = 1./3.

    !Locals:
    INTEGER I,K
    REAL    ECR,CR,ECR3,ALFN2,ALFN4
    REAL    RATIO1,RATIO2,RATIO3

    !_____COVARIANCE OF I1 AND I2 - SEE NOTES IAN RUTHERFORD JAN 1974
    ALFN2  = ALPHA / 9.
    ALFN4  = ALPHA / 81.
    RATIO1 = 1./(1. + ALPHA)
    RATIO2 = 1./(1. + ALFN2)
    RATIO3 = SQRT(RATIO1*RATIO2*THIRD)

    IF(I1.LT.1 .OR. I1.GT.5) THEN
      WRITE(*,*)' HVCOVAR - BAD VALUE OF ITEM1 ',I1
      RETURN
    ENDIF

    select case (I1)
    case(1)
      !_____UU UV UZ
      call convarn_UU_UV_UZ
    case(2)
      !_____VU VV VZ
      call convarn_VU_VV_VZ
    case(3)
      !_____ZU ZV ZZ
      call convarn_ZU_ZV_ZZ
    case(4)
      !_____TU TV TT
      call convarn_TU_TV_TT
    case(5)
      !_____DD
      call covarn_DD
    end select

    contains

      function distance(JJJ)

        !Arguments:
        integer, intent(in) :: JJJ

        !Result:
        real :: distance

        distance = SQRT(DX(JJJ)*DX(JJJ) + DY(JJJ)*DY(JJJ))

      end function distance

      subroutine convarn_UU_UV_UZ
        implicit none

        IF (M .GT. N) THEN
          DO K=N1,N2
            DO I=1,M
              CR   = C(1,K)*distance(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
              CO(I,K,1) = ECR + ALFN4 * ECR3
              CO(I,K,2) = V(1,2,K)*RATIO2*C(1,K)*C(1,K) &
                   *DX(I)*DY(I)*CO(I,K,1)                        ! UV
              CO(I,K,1) = V(1,1,K)*RATIO2*(CO(I,K,3)    &
                   - C(1,K)*C(1,K)*DY(I)*DY(I)*CO(I,K,1))        ! UU
              CO(I,K,3) = V(1,3,K)*RATIO3*C(1,K)*DY(I)*CO(I,K,3) ! UZ
            end DO
          end DO
        ELSE
          DO I=1,M
            DO K=N1,N2
              CR   = C(1,K)*distance(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
              CO(I,K,1) = ECR + ALFN4 * ECR3
              CO(I,K,2) = V(1,2,K)*RATIO2*C(1,K)*C(1,K) &
                   *DX(I)*DY(I)*CO(I,K,1)  ! UV
              CO(I,K,1) = V(1,1,K)*RATIO2*(CO(I,K,3)    &
                   - C(1,K)*C(1,K)*DY(I)*DY(I)*CO(I,K,1)) ! UU
              CO(I,K,3) = V(1,3,K)*RATIO3*C(1,K)*DY(I)*CO(I,K,3)        ! UZ
            end DO
          end DO
        ENDIF

      end subroutine convarn_UU_UV_UZ

      subroutine convarn_VU_VV_VZ
        implicit none

        IF (M .GT. N) THEN
          DO K=N1,N2
            DO I=1,M
              CR   = C(2,K)*distance(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
              CO(I,K,1) = ECR + ALFN4 * ECR3
              CO(I,K,2) = V(2,2,K)*RATIO2*(CO(I,K,3) -               &
                   C(2,K)*C(2,K)*DX(I)*DX(I)*CO(I,K,1))          ! VV
              CO(I,K,1) = V(2,1,K)*RATIO2*C(2,K)*C(2,K)*DX(I)*DY(I)* &
                   CO(I,K,1)                                     ! VU
              CO(I,K,3) = V(2,3,K)*RATIO3*C(2,K)*DX(I)*CO(I,K,3) ! VZ
            end DO
          end DO
        ELSE
          DO I=1,M
            DO K=N1,N2
              CR   = C(2,K)*distance(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,3) = (1.+CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
              CO(I,K,1) = ECR + ALFN4 * ECR3
              CO(I,K,2) = V(2,2,K)*RATIO2*(CO(I,K,3) -               &
                   C(2,K)*C(2,K)*DX(I)*DX(I)*CO(I,K,1))          ! VV
              CO(I,K,1) = V(2,1,K)*RATIO2*C(2,K)*C(2,K)*DX(I)*DY(I)* &
                   CO(I,K,1)                                     ! VU
              CO(I,K,3) = V(2,3,K)*RATIO3*C(2,K)*DX(I)*CO(I,K,3) ! VZ
            end DO
          end DO
        ENDIF

      end subroutine convarn_VU_VV_VZ

      subroutine convarn_ZU_ZV_ZZ
        implicit none

        IF (M .GT. N) THEN
          DO K=N1,N2
            DO I=1,M
              CR   = C(3,K)*distance(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,1) = (1. + CR)*ECR
              CO(I,K,3) = (1.+THIRD*CR)*ECR3
              CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
              CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
              CO(I,K,1) = V(3,1,K)*RATIO3*C(3,K)*DY(I)*CO(I,K,2)   ! ZU
              CO(I,K,2) = V(3,2,K)*RATIO3*C(3,K)*DX(I)*CO(I,K,2)   ! ZV
              CO(I,K,3) = V(3,3,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR  &
                   + ALFN2*ECR3)*THIRD)                            ! ZZ
            end DO
          end DO
        ELSE
          DO I=1,M
            DO K=N1,N2
              CR   = C(3,K)*distance(I)
              ECR3 = EXP(-CR/3.)
              ECR  = ECR3*ECR3*ECR3
              CO(I,K,1) = (1. + CR)*ECR
              CO(I,K,3) = (1.+THIRD*CR)*ECR3
              CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
              CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
              CO(I,K,1) = V(3,1,K)*RATIO3*C(3,K)*DY(I)*CO(I,K,2)   ! ZU
              CO(I,K,2) = V(3,2,K)*RATIO3*C(3,K)*DX(I)*CO(I,K,2)   ! ZV
              CO(I,K,3) = V(3,3,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR  &
                   + ALFN2*ECR3)*THIRD)                            ! ZZ
            end DO
          end DO
        ENDIF

      end subroutine convarn_ZU_ZV_ZZ

      subroutine convarn_TU_TV_TT
        implicit none

        IF ( .NOT. (CITANL(4) .EQ. 'TS' .or. CITANL(4) .EQ. 'TT2M')) THEN
          IF (M .GT. N) THEN
            DO K=N1,N2
              DO I=1,M
                CR   = C(4,K)*distance(I)
                ECR3 = EXP(-CR/3.)
                ECR  = ECR3*ECR3*ECR3
                CO(I,K,1) = (1. + CR)*ECR
                CO(I,K,3) = (1.+THIRD*CR)*ECR3
                CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
                CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
                CO(I,K,1) = V(4,1,K)*RATIO3*C(4,K)*DY(I)*CO(I,K,2) ! TU
                CO(I,K,2) = V(4,2,K)*RATIO3*C(4,K)*DX(I)*CO(I,K,2) ! TV
                CO(I,K,3) = V(4,4,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR + &
                     ALFN2*ECR3)*THIRD)                            ! TT
              end DO
            end DO
          ELSE
            DO I=1,M
              DO K=N1,N2
                CR   = C(4,K)*distance(I)
                ECR3 = EXP(-CR/3.)
                ECR  = ECR3*ECR3*ECR3
                CO(I,K,1) = (1. + CR)*ECR
                CO(I,K,3) = (1.+THIRD*CR)*ECR3
                CO(I,K,2) = CO(I,K,1) + ALFN2*CO(I,K,3)
                CO(I,K,3) = CO(I,K,1) + ALPHA*CO(I,K,3)
                CO(I,K,1) = V(4,1,K)*RATIO3*C(4,K)*DY(I)*CO(I,K,2) ! TU
                CO(I,K,2) = V(4,2,K)*RATIO3*C(4,K)*DX(I)*CO(I,K,2) ! TV
                CO(I,K,3) = V(4,4,K)*RATIO1*(CO(I,K,3) + CR*CR*(ECR + &
                     ALFN2*ECR3)*THIRD)                            ! TT
              end DO
            end DO
          ENDIF
        ELSE
          DO I=1,M
            CR   = C(4,1)*distance(I)
            ECR3 = EXP(-CR/3.)
            ECR  = ECR3*ECR3*ECR3
            CO(I,1,3) = (1. + CR)*ECR + ALPHA*(1. + THIRD*CR)*ECR3
            IF (CGRTMIN .EQ. 'Z' .OR. CGRTMIN .EQ. 'U') THEN
              CO(I,1,3) = V(4,4,1)*RATIO1*(CO(I,1,3) + CR*CR*(ECR + &
                   ALFN2*ECR3)*THIRD)*                              &
                   EXP(-1.*(DELEV(I)*0.00125)**2)               !TT
              !  change vertical e-folding distance from 400 m to 200 m for TS - jan. 2002
              !     2                  EXP(-1.*(DELEV(I)*0.0025)**2)               !TT
              !  change vertical e-folding distance from 800 m to 400 m for TS - nov. 2001
              !     2                  EXP(-1.*(DELEV(I)*0.00125)**2)              !TT
            ELSE
              CO(I,1,3) = V(4,4,1)*RATIO1*(CO(I,1,3) + CR*CR*(ECR +                &
                   ALFN2*ECR3)*THIRD)*                                             &
                   EXP(-1.*(DELEV(I)*0.00125)**2)              !TT
            ENDIF
          end DO
        ENDIF

      end subroutine convarn_TU_TV_TT

      subroutine covarn_DD
        implicit none

        IF ( .NOT. (CITANL(5) .EQ. 'SD' .or. CITANL(5) .EQ. 'TD')) THEN
          IF (M .GT. N) THEN
            DO K=N1,N2
              DO I=1,M
                CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*distance(I))*EXP(-C(5,K)*distance(I)) !DD
              end DO
            end DO
          ELSE
            DO I=1,M
              DO K=N1,N2
                CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*distance(I))*EXP(-C(5,K)*distance(I)) !DD
              end DO
            end DO
          ENDIF
        ELSE
          IF ( CITANL(5) .EQ. 'SD' ) THEN
            DO K=N1,N2
              DO I=1,M
                CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*distance(I))*EXP(-C(5,K)*distance(I)) &
                     *EXP(-1.*(DELEV(I)*0.00125)**2)
              end DO
            end DO
          ELSE
            DO K=N1,N2
              DO I=1,M
                CO(I,K,1) = V(5,5,K)*(1.0+C(5,K)*distance(I))*EXP(-C(5,K)*distance(I))   &
                     *EXP(-1.*(DELEV(I)*0.005)**2)
              end DO
            end DO
          ENDIF
        ENDIF

      end subroutine covarn_DD

    end subroutine covarn

  !--------------------------------------------------------------------------
  ! anal2d (private)
  !--------------------------------------------------------------------------
  subroutine anal2d(PRES,ESQ,C,V,COVS,RANVAR,RSCALE,ADATA,    &
                    BFLAGS,CITANL,REJC,IPASS,NNEAR,ITEM1,LEV, &
                    NLEV,I0,ALPHA,CGRTMIN,QSUPCOL,X,Y,DX,DY,GMS,ELEV)
    !
    !:Purpose: CALCULATE RESIDUAL AND ERROR USING OPTIMUM INTERPOLATION
    !
    !AUTHOR   - M. VALIN  NOV 89 (VARIANTE DE ANAL2D)
    !
    !REVISION 001 - C.CHARETTE OCT.86 (ANAL2D)
    !               NOMBRE VARIABLE DE PREDICTEURS
    !
    !REVISION 002 - B.BRASNETT DEC 88 (ANAL2D)
    !               CHANGEMENT DU NOM DES VARIABLES ASSOCIEES AUX STATS.
    !
    !REVISION 003 - C. THIBEAULT  AVR 91
    !               CONVERSION UNIX
    !
    use bitFlags_mod

    implicit none

    !Arguments:
    integer, intent(in) :: IPASS ! = 1, PASS 1 OACHK, = 2, PASS 2 OACHK, = 3, OAHOR
    integer, intent(in) :: ITEM1 ! ITEM BEING ANALYSED
    integer, intent(in) :: I0 !
    integer, intent(in) :: LEV !
    integer, intent(in) :: NLEV !
    integer, intent(in) :: NNEAR ! NUMBER OF NEIGHBOURS
    integer, intent(in) :: BFLAGS(2,NLEV,NNEAR) ! FLAGS
    real,    intent(in) :: ALPHA ! CONSTANT USED IN THE CORRELATION FUNCTIONS (USED IN COVAR1)
    real,    intent(out) :: ESQ ! INTERPOLATION ERROR SQUARED
    real,    intent(out) :: PRES ! RESIDUAL CALCULATED FROM SURROUNDING REPORTS
    real,    intent(in) :: ADATA(NLEV,sfcoa_ITEMS,NNEAR) ! RESIDUAL DATA
    real,    intent(in) :: C(sfcoa_ITEMS,MAXLEV) ! SCALE OF THE PREDICTION ERROR HORIZONTAL FUNCTIONS
    real,    intent(in) :: V(sfcoa_ITEMS,sfcoa_ITEMS,MAXLEV) ! VARIANCE OF THE PREDICTION ERROR /ITEM/LEVEL
    real,    intent(in) :: COVS(NNEAR,NLEV,3) ! PREDICTION ERROR COVARIANCES BETWEEN POINT BEING ANALYSED AND THE NEIGHBORS /ITEM/LEVEL
    real,    intent(in) :: RANVAR(NLEV,sfcoa_ITEMS,NNEAR) ! IF (VTERP = .F.) = OBSERVATION ERROR IF (VTERP = .T.) = 0.
    real,    intent(in) :: REJC(sfcoa_ITEMS) ! MAXIMUM VALUE ALLOWED FOR A RESIDUAL TO BE CONSIDERED AS A NEIGHBOR
    real,    intent(in) :: RSCALE(NLEV,sfcoa_ITEMS,NNEAR) ! IF (VTERP = .F.) = 1.0 IF (VTERP = .T.) 1. - (RELATIVE ERROR OF INTERPOLATION OF VERTICAL ANALYSIS STEP)
    logical, intent(in) :: QSUPCOL ! SUPRESSES THE USE OF CO-LOCATED DATA AS PREDICTORS IN THE COMPUTATION OF AN ANALYSED VALUE AT A STATION LOCATION
    character(len=4), intent(in) :: CITANL(sfcoa_ITEMS)! LIST OF THE ITEMS TO BE ANALYSED
    character(len=1), intent(in) :: CGRTMIN
    real,    intent(in) :: X(MAXNEIG) ! POSITION D'UN VOISIN
    real,    intent(in) :: Y(MAXNEIG) ! POSITION D'UN VOISIN
    real,    intent(in) :: DX(MAXNEIG) ! DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    real,    intent(in) :: DY(MAXNEIG) ! DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    real,    intent(in) :: GMS(MAXNEIG) ! FACTEUR D'ECHELLE
    real,    intent(in) :: ELEV(MAXNEIG) !

    !Constants:
    integer, parameter :: MAXPRED = 48
    integer, parameter :: MPDIM = MAXPRED*(MAXPRED-1)/2
    integer, parameter :: ITBL(3,sfcoa_ITEMS) = reshape( [ 1,  2,  3, &
                                                           1,  2,  3, &
                                                           1,  2,  3, &
                                                           1,  2,  4, &
                                                           5,  5,  5 ], (/3, sfcoa_ITEMS/))

    !Locals:
    INTEGER LS(MPDIM), L2(MPDIM), J0
    INTEGER ITM2(MAXPRED)
    REAL    A(MAXPRED,MAXPRED), BB(MAXPRED), BX(MAXPRED)
    REAL    CORLN(MAXPRED), COV(MAXPRED)
    REAL    DNOM2(MAXPRED), R(MAXPRED), SIG2(MAXPRED)
    REAL    XD(MPDIM), YD(MPDIM), COV0(MPDIM) , ED(MPDIM)
    LOGICAL QPASS1,QPASS2,REJCTD
    LOGICAL COND1,COND2,COND3,COND4,COND5
    INTEGER BFLG,BFLGI,I,IDTYP,IT,ITEM2,IWORST,J
    INTEGER NCNT,NITSCAN,NUMPRED
    INTEGER ISTN(MAXPRED)
    REAL    DENOM1, REI, GMPBAR,  RANVAR1, SCALE1, SIG, SIG1
    REAL    WORST, SCL, RNV
    REAL    XCOV(3,MAXNEIG), XDNOM2(3,MAXNEIG), XCORLN(3,MAXNEIG)

    !_____INITIALISATION
    ESQ     = V(ITEM1,ITEM1,LEV)
    PRES    = 0.0
    QPASS1  = IPASS .EQ. 1
    QPASS2  = IPASS .EQ. 2

    !_____IF MAXPRED IS LARGER THAN 16,
    !                   1. USE ONLY 16 PREDICTORS FOR ALL ITEMS IN OACHK
    !                   2. USE ONLY 16 PREDICTORS FOR ITEMH IN OAHOR
    !                   3. USE MAXPRED PREDICTORS FOR THE OTHER ITEMS
    !                      IN OAHOR
    !     IF MAXPRED IS LESS THAN 16, USE MAXPRED PREDICTORS EVERYWHERE
    IF (CITANL(ITEMT) .EQ. 'TM' .OR. CITANL(ITEMT) .EQ. 'BIAS') THEN
      NUMPRED = MIN(MAXPRED,48)
    ELSE
      NUMPRED = MIN(MAXPRED,24)
    ENDIF

    !_____PASS 3 IS HORIZONTAL ANALYSIS (OAHOR)
    IF (IPASS .NE. 3) THEN
      RANVAR1 = RANVAR(LEV,ITEM1,1)
      SCALE1  = RSCALE(LEV,ITEM1,1)
      IF (CITANL(ITEMT) .EQ. 'TM' .OR. CITANL(ITEMT) .EQ. 'BIAS') THEN
        IF (CITANL(ITEMT) .EQ. 'BIAS') THEN
          NUMPRED = MIN(MAXPRED,48)
        ELSE
          NUMPRED = MIN(MAXPRED,24)
        ENDIF
      ELSE
        NUMPRED = MIN(MAXPRED,16)
      ENDIF
    ELSE
      RANVAR1 = 0.
      SCALE1  = 1.
    ENDIF

    IF (ITEM1.EQ.ITEMH) THEN
      NITSCAN = 1
      NUMPRED = MIN(MAXPRED,16)
    ELSE
      NITSCAN = 3
    ENDIF

    DENOM1 = ESQ*SCALE1+RANVAR1
    SIG1   = SQRT(DENOM1)
    SIG    = 1. / SIG1

    IWORST = 1
    NCNT   = 1
    WORST  = 0.0

    ITLoop: DO IT=1,NITSCAN
      ITEM2 = ITBL(IT,ITEM1)
      DO I=I0,NNEAR
        XCOV(IT,I)  = 0.
        XDNOM2(IT,I)= 1.
        XCORLN(IT,I)= 0.
      end DO

      !________ENSURE ANALYSES OF TS, TM AND BIAS ARE UNIVARIATE
      IF ((CITANL(ITEMT) .EQ. 'TS' .OR. CITANL(ITEMT) .EQ. 'TM' .OR. &
           CITANL(ITEMT) .EQ. 'BIAS' .OR. CITANL(ITEMT) .EQ. 'TT2M') &
           .AND. ITEM1 .EQ. ITEMT .AND. ITEM2 .NE. ITEMT) cycle ITLoop
      DO I=I0,NNEAR
        BFLG  = BFLAGS(1,LEV,I)
        IDTYP = IBITS(BFLG,0,6)
        BFLGI =  IBITS(BFLAGS(2,LEV,I),7*MAX(0,(ITEM2-2)),7)
        COND1 = IDTYP.LT.1 .OR. IDTYP.GE.MAXIDTP

        COND2 = ABS(ADATA(LEV,ITEM2,I)) .GT. REJC(ITEM2) &
                    .AND. IDTYP .NE. 10                  &
                    .AND. IDTYP .NE. 11

        COND3 = IAND(BFLGI,BVTERP)  .EQ. 0 .AND. &
               (IAND(BFLGI,BOMITED) .NE. 0 .OR.  &
               (.NOT.QPASS1 .AND.                &
                     IAND(BFLGI,BREJITM+BVREJEC) .NE. 0))

        COND4 = QPASS2 .AND. IAND(BFLGI,BHREACC) .NE. 0

        IF (QSUPCOL) THEN
          COND5 = DX(I) .EQ. 0. .AND. DY(I) .EQ. 0.
        ELSE
          COND5 = .FALSE.
        ENDIF
        REJCTD = COND1 .OR. COND2 .OR. COND3 .OR. COND4 .OR. COND5
        IF(REJCTD) THEN
          SCL         = 0.0
          RNV         = 1.0
        ELSE
          SCL         = RSCALE(LEV,ITEM2,I)
          RNV         = RANVAR(LEV,ITEM2,I)
        ENDIF
        XCOV(IT,I)  = COVS(I,LEV,IT)*SCALE1*SCL
        XDNOM2(IT,I)= V(ITEM2,ITEM2,LEV)*SCL + RNV
        XCORLN(IT,I)= XCOV(IT,I)*XCOV(IT,I)/(DENOM1*XDNOM2(IT,I))
      end DO ! I
    end DO ITLoop

    DO I=I0,NNEAR
      DO IT=1,NITSCAN
        IF (WORST .LT. XCORLN(IT,I)) THEN
          COV(IWORST)   = XCOV(IT,I)
          DNOM2(IWORST) = XDNOM2(IT,I)
          ISTN(IWORST)  = I
          CORLN(IWORST) = XCORLN(IT,I)
          ITM2(IWORST)  = ITBL(IT,ITEM1)
          NCNT   = NCNT + 1
          IF (NCNT .LE. NUMPRED) THEN
            IWORST = IWORST+1
          ELSE
            IWORST = ISMIN(NUMPRED,CORLN,1)
            WORST  = CORLN(IWORST)
          ENDIF
        ENDIF
      end DO ! IT
    end DO ! I

    NCNT = MIN(NCNT-1,NUMPRED)

    DO I=1,NCNT
      SIG2(I) = 1.0 / SQRT(DNOM2(I))
      BB(I)   = COV(I)*SIG*SIG2(I)
      BX(I)   = BB(I)
      R(I)    = 0.0
    end DO

    IF (NCNT .GT. 1) THEN
      DO IT=1,NITSCAN
        J0    = 0
        ITEM2 = ITBL(IT,ITEM1)
        DO J=1,NCNT-1
          IF(ITEM2.EQ.ITM2(J)) THEN
            DO I=J+1,NCNT
              LS(J0+I-J) = I + (J-1)*MAXPRED
              L2(J0+I-J) = ITM2(I)
              GMPBAR     = 1. / ((GMS(ISTN(I))+GMS(ISTN(J)))*0.5)
              XD(J0+I-J) = (X(ISTN(J))-X(ISTN(I)))*GMPBAR
              YD(J0+I-J) = (Y(ISTN(J))-Y(ISTN(I)))*GMPBAR
              ED(J0+I-J) = ELEV(ISTN(J))-ELEV(ISTN(I))
            end DO ! I
            J0 = J0 + NCNT - J
          ENDIF
        end DO ! J
        IF(J0.GT.0) THEN
          CALL COVAR1(COV0,C,V,XD,YD,L2,J0,ITEM2,LEV,ITEM1,ALPHA,CITANL,ED,CGRTMIN)
          DO I=1,J0
            A(LS(I),1) = COV0(I)
          end DO
        ENDIF
      end DO
      DO J=1,NCNT-1
        DO I=J+1,NCNT
          A(I,J) = A(I,J)*RSCALE(LEV,ITM2(I),ISTN(I))*SIG2(I)*RSCALE(LEV,ITM2(J),ISTN(J))*SIG2(J)
          A(J,I) = A(I,J)
        end DO
      end DO
      DO I=1,NCNT
        A(I,I) = 1.0
      end DO

      !    Call STP to solve matrix problem (Eqn. 8 in Lorenc, MWR 1981)
      !
      !    A    - LHS Matrix
      !    BB   - RHS Vector
      !    BX   - First guess vector on input,
      !           vector of normalized weights on output
      !    NCNT - Order
      !    R    - Residual Vector
      !    MAXPRED - Dimension of Arrays
      !
      CALL STP(A,BB,BX,NCNT,R,MAXPRED)
    ENDIF

    !_____CALCULATE RESIDUAL AND ERROR
    !     MULTIPLY THE COMPUTED WEIGHTS BY THE STANDARD ERROR OF
    !     THE BACKGROUND AT THE GRIDPOINT AND DIVIDE BY THE STANDARD ERROR
    !     OF THE BACKGROUND AT THE OBSERVATION LOCATION (SIG1*SIG2)
    REI = 1.
    DO I=1,NCNT
      REI   = REI - BX(I) * (BB(I)+R(I))
      BX(I) = BX(I) * (SIG1*SIG2(I))
      PRES  = PRES + BX(I) * ADATA(LEV,ITM2(I),ISTN(I))
    end DO

    ESQ = ESQ * REI

  end subroutine anal2d

  !--------------------------------------------------------------------------
  ! ismin (private)
  !--------------------------------------------------------------------------
  function ismin(n,sx,incx)
    !
    !:Purpose: FINDS THE INDEX OF ELEMENT WITH MIN. VALUE.
    !          JACK DONGARRA, LINPACK, 3/11/78.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: n
    real,    intent(in) :: sx(:)
    integer, intent(in) :: incx

    !Results:
    integer :: ismin

    !Locals:
    integer i,ix
    real smin

    ismin = 0
    if (n .lt. 0) then
      call rti_abort('sfcoa_mod: isamax: The argument ''n'' cannot be less than 0.  It is ' // str(n))
    end if

    if (n .eq. 0) return

    ismin = 1
    if (n .eq. 1) return

    !        CODE FOR INCREMENT EQUAL TO 1
    if (incx .eq. 1) then
      smin = sx(1)
      do i = 2,n,1
        if (sx(i) .ge. smin) cycle
        ismin = i
        smin = sx(i)
      end do
    else
      !        CODE FOR INCREMENT NOT EQUAL TO 1
      ix = 1
      if (incx .le. 0) ix = (-n+1)*incx + 1
      smin = sx(ix)
      ix = ix + incx
      do i = 2,n,1
        if (sx(ix) .lt. smin) then
          ismin = i
          smin = sx(ix)
        end if
        ix = ix + incx
      end do
    end if

  end function ismin

  !--------------------------------------------------------------------------
  ! covar1 (private)
  !--------------------------------------------------------------------------
  subroutine covar1(COV,C,V,XD,YD,ITM2,M,ITM1,LEV,ITEM0,ALPHA, &
                    CITANL,ED,CGRTMIN)
    !
    !:Purpose: COVARIANCES, ONE LEVEL NON CONSTANT VARIABLE PAIRING
    !          CALCULE LA COVARIANCE ENTRE UN PREDICTEUR FIXE DE TYPE
    !          ITM1 ET UN ENSEMBLE D'AUTRES PREDICTEURS DE TYPE ITM2.
    !
    !AUTEUR   - M. VALIN  DEC 84
    !
    !REVISION 001 - B.BRASNETT DEC 88
    !               CHANGEMENT DES FONCTIONS DE CORRELATION
    !
    !REVISION 002 - C. THIBEAULT  AVR 91
    !               DOCUMENTATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: M ! NOMBRE DE PREDICTEURS DANS ITM2
    integer, intent(in) :: ITM1 ! TYPE DU PREDICTEUR FIXE
    integer, intent(in) :: LEV ! NIVEAU
    integer, intent(in) :: ITEM0 ! TYPE DE LA VARIABLE A ANALYSER
    integer, intent(in) :: ITM2(M) ! TYPE DE CHACUN DES AUTRES PREDICTEURS
    real,    intent(in) :: ALPHA ! POIDS POUR DEUXIEME TERME DANS LES FONCTIONS DE CORRELATION
    real,    intent(out) :: COV(M) ! COVARIANCES
    real,    intent(in) :: XD(M) ! DISTANCES EN X  ENTRE LE PREDICTEUR FIXE (ITM1) ET LES ITM2
    real,    intent(in) :: YD(M) ! DISTANCES EN Y  ENTRE LE PREDICTEUR FIXE (ITM1) ET LES ITM2
    real,    intent(in) :: ED(M) ! VERTICAL SEPARATION BETWEEN ALL PAIRS OF PREDICTORS (M)
    real,    intent(in) :: C(sfcoa_ITEMS,MAXLEV) ! COEFFICIENTS DES FONCTIONS DE COVARIANCE HORIZONTALE.
    real,    intent(in) :: V(sfcoa_ITEMS,sfcoa_ITEMS,MAXLEV) ! RELIE AUX FONCTIONS DE COVARIANCE (INITIALISE PAR SETMVMX).
    character(len=4), intent(in) :: CITANL(sfcoa_ITEMS) !
    character(len=1), intent(in) :: CGRTMIN !

    !Constants:
    real, parameter :: THIRD = 1./3.

    !Locals:
    INTEGER IUX, I
    REAL    ECR,ECR3,ALFN2,ALFN4,CR,COMFAC,SUM,CR23
    REAL    RATIO1,RATIO2,RATIO3

    RATIO1 = 1./(1. + ALPHA)
    ALFN2  = ALPHA / 9.
    RATIO2 = 1. /(1.+ALFN2)
    RATIO3 = SQRT(RATIO1*RATIO2/3.)
    ALFN4  = ALPHA / 81.
    IF(ITEM0.EQ.4) THEN
      IUX = 4
    ELSE
      IUX = 3
    ENDIF

    IF(ITM1.LT.1 .OR. ITM1.GT.5) THEN
      WRITE(*,*)' COVAR1 - BAD VALUE OF ITEM1 ',ITM1
      RETURN
    ENDIF

    select case(ITM1)
    case(1)
      call covar1_UU_UV_UZ
    case(2)
      call covar1_VU_VV_VZ
    case(3)
      call covar1_ZZ_ZU_ZV
    case(4)
      call covar1_TU_TV_TT
    case(5)
      call covar1_DD
    end select

    contains

      subroutine covar1_UU_UV_UZ
        implicit none

        DO I = 1 , M
          CR   = C(1,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
          ECR3 = EXP(-CR/3.)
          ECR  = ECR3*ECR3*ECR3
          COMFAC = (1. + CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
          SUM    = ECR + ALFN4 * ECR3
          IF(ITM2(I).EQ.1) THEN
            COV(I) = V(1,1,LEV)*RATIO2*(COMFAC - YD(I)*YD(I)*C(1,LEV)*C(1,LEV)*SUM) ! UU
          ELSE
            IF (ITM2(I).EQ.2) THEN
              COV(I) = V(1,2,LEV)*RATIO2*C(1,LEV)*C(1,LEV)*XD(I)*YD(I)*SUM          ! UV
            ELSE
              COV(I) = V(1,IUX,LEV)*RATIO3*C(1,LEV)*YD(I)*COMFAC ! UZ/UT
            ENDIF
          ENDIF
        end DO

      end subroutine covar1_UU_UV_UZ

      subroutine covar1_VU_VV_VZ
        implicit none

        DO I = 1 , M
          CR   = C(2,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
          ECR3 = EXP(-CR/3.)
          ECR  = ECR3*ECR3*ECR3
          COMFAC = (1. + CR)*ECR + ALFN2*(1.+THIRD*CR)*ECR3
          SUM    = ECR + ALFN4 * ECR3
          IF (ITM2(I).EQ.1) THEN
            COV(I) = V(2,1,LEV)*RATIO2*C(2,LEV)*C(2,LEV)*XD(I)*YD(I)*SUM ! VU
          ELSE
            IF (ITM2(I).EQ.2) THEN
              COV(I) = V(2,2,LEV)*RATIO2*(COMFAC -               &
                       XD(I)*XD(I)*C(2,LEV)*C(2,LEV)*SUM)        ! VV
            ELSE
              COV(I) = V(2,IUX,LEV)*RATIO3*C(2,LEV)*XD(I)*COMFAC ! VZ/VT
            ENDIF
          ENDIF
        end DO

      end subroutine covar1_VU_VV_VZ

      subroutine covar1_ZZ_ZU_ZV
        implicit none

        DO I = 1 , M
          CR   = C(3,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
          ECR3 = EXP(-CR/3.)
          ECR  = ECR3*ECR3*ECR3
          CR23 = CR*CR/3.
          IF(ITM2(I).EQ.3) THEN
            COV(I) = V(3,3,LEV)*RATIO1*((1.+CR+CR23)*ECR       &
                     + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)     ! ZZ
          ELSE
            IF (ITM2(I).EQ.1) THEN
              COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)* &
                         V(3,1,LEV)*RATIO3*C(3,LEV)*YD(I)      ! ZU
            ELSE
              COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)* &
                         V(3,2,LEV)*RATIO3*C(3,LEV)*XD(I)      ! ZV
            ENDIF
          ENDIF
        end DO

      end subroutine covar1_ZZ_ZU_ZV

      subroutine covar1_TU_TV_TT
        implicit none

        DO I = 1 , M
          CR   = C(4,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
          ECR3 = EXP(-CR/3.)
          ECR  = ECR3*ECR3*ECR3
          CR23 = CR*CR/3.
          IF(ITM2(I).EQ.4) THEN
            IF (.NOT. (CITANL(4) .EQ. 'TS' .or. CITANL(4) .EQ. 'TT2M')) THEN
              COV(I) = V(4,4,LEV)*RATIO1*((1.+CR+CR23)*ECR  &
                   + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)    ! TT
            ELSE
              IF (CGRTMIN .EQ. 'Z' .or. CGRTMIN .EQ. 'U') THEN
                COV(I) = V(4,4,LEV)*RATIO1*((1.+CR+CR23)*ECR &
                     + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)*  &
                     EXP(-1.*(ED(I)*0.00125)**2)             ! TT
                !  change vertical e-folding distance from 400 m to 200 m for TS - jan. 2002
                !     2                  EXP(-1.*(ED(I)*0.0025)**2)                   !TT
                !  change vertical e-folding distance from 800 m to 400 m for TS - nov. 2001
                !     2                  EXP(-1.*(ED(I)*0.00125)**2)                  !TT
              ELSE
                COV(I) = V(4,4,LEV)*RATIO1*((1.+CR+CR23)*ECR &
                     + ALPHA*(1.+ THIRD*CR+ CR23/9.)*ECR3)*  &
                     EXP(-1.*(ED(I)*0.00125)**2)             ! TT
              ENDIF
            ENDIF
          ELSE
            IF (ITM2(I).EQ.1) THEN
              COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)* &
                   V(4,1,LEV)*RATIO3*C(4,LEV)*YD(I)            ! TU
            ELSE
              COV(I) = ((1.+CR)*ECR+ALFN2*(1.+THIRD*CR)*ECR3)* &
                   V(4,2,LEV)*RATIO3*C(4,LEV)*XD(I)            ! TV
            ENDIF
          ENDIF
        end DO

      end subroutine covar1_TU_TV_TT

      subroutine covar1_DD
        implicit none

        IF (.NOT. (CITANL(5) .EQ. 'SD' .or. CITANL(5) .EQ. 'TD')) THEN
          DO I = 1 , M
            CR     = C(5,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
            COV(I) = V(5,5,LEV)*(1.0+CR)*EXP(-CR) ! DD
          end DO
        ELSE
          IF (CITANL(5) .EQ. 'SD') THEN
            DO I = 1 , M
              CR     = C(5,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
              COV(I) = V(5,5,LEV)*(1.0+CR)*EXP(-CR)*  &
                       EXP(-1.*(ED(I)*0.00125)**2)    ! DD
            end DO
          ELSE
            DO I = 1 , M
              CR     = C(5,LEV)*SQRT(XD(I)*XD(I)+YD(I)*YD(I))
              COV(I) = V(5,5,LEV)*(1.0+CR)*EXP(-CR)*  &
                       EXP(-1.*(ED(I)*0.005)**2)      ! DD
            end DO
          ENDIF
        ENDIF

      end subroutine covar1_DD

    end subroutine covar1

  !--------------------------------------------------------------------------
  ! stp (private)
  !--------------------------------------------------------------------------
  subroutine stp(A,B,X,N,R,M)
    !
    !:Purpose: SOLUTION OF LINEAR EQUATIONS BY STEEPEST DESCENT
    !          ALGORITHM USED IS THE GRADIENT METHOD WITH
    !          MINIMAL RESIDUALS. SEE P. 416,
    !          D. K. FADDEEV AND V. N. FADDEEVA,
    !          COMPUTATIONAL METHODS OF LINEAR ALGEBRA
    !          W. H. FREEMAN AND COMPANY(1963)
    !
    !          IN CASE OF AN ILL-CONDITIONED MATRIX, THE DEFLATED
    !          INVERSE RATHER THAN THE EXACT INVERSE WILL BE
    !          OBTAINED IF THE NUMBER OF ITERATIONS IS NOT EXCESSIVE.
    !
    !AUTHOR   - I.D.RUTHERFORD   6 JAN 70
    !
    !REVISION 001 - C.CHARETTE H.MITCHELL DEC 88
    !               LIMITER LE NOMBRE D'ITERATIONS A UN MAXIMUM DE 12.
    !REVISION 002 - C. THIBEAULT  AVR 91
    !               DOCUMENTATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: M ! DIMENSION OF ARRAYS
    integer, intent(in) :: N ! ORDER
    real,    intent(in) :: A(M,M) ! LHS MATRIX
    real,    intent(in) :: B(M) ! RHS VECTOR
    real,    intent(out) :: X(M) ! SOLUTION VECTOR, FIRST GUESS IN, FINAL OUT
    real,    intent(out) :: R(N) ! RESIDUAL VECTOR

    !Locals:
    INTEGER I,J,K
    REAL    ALPHA,SUM1,SUM2
    REAL    S(N)

    IF(N.EQ.1) RETURN

    DO I=1,N
      R(I) = B(I)
    end DO

    DO J=1,N
      DO I=1,N
        R(I) = R(I) - A(I,J) * X(J)
      end DO
    end DO

    DO K=1,MIN(MAX(N/2,4),12)
      IF (ABS(R(ISAMAX(N,R,1))) .LE. .01) RETURN
      DO I=1,N
        S(I) = A(I,1) * R(1)
      end DO

      DO J=2,N
        DO I=1,N
          S(I) = S(I) + A(I,J) * R(J)
        end DO
      end DO

      SUM1 = 0.
      SUM2 = 0.

      DO I=1,N
        SUM1 = SUM1 + R(I) * S(I)
        SUM2 = SUM2 + S(I) * S(I)
      end DO

      ALPHA = SUM1 / SUM2

      DO I=1,N
        X(I) = X(I) + ALPHA * R(I)
        R(I) = R(I) - ALPHA * S(I)
      end DO

    end DO ! K

  end subroutine stp

  !--------------------------------------------------------------------------
  ! isamax (private)
  !--------------------------------------------------------------------------
  function isamax(n,sx,incx)
    !
    !:Purpose: FINDS THE INDEX OF ELEMENT HAVING MAX. ABSOLUTE VALUE.
    !          JACK DONGARRA, LINPACK, 3/11/78.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: n
    real,    intent(in) :: sx(:)
    integer, intent(in) :: incx

    !Results:
    integer :: isamax

    !Locals:
    integer i,ix
    real smax

    isamax = 0
    if (n .lt. 0) then
      call rti_abort('sfcoa_mod: isamax: The argument ''n'' cannot be less than 0.  It is ' // str(n))
    end if

    if (n .eq. 0) return

    isamax = 1
    if (n .eq. 1) return

    !        CODE FOR INCREMENT EQUAL TO 1
    if (incx .eq. 1) then
      smax = abs(sx(1))
      do i = 2,n
        if (abs(sx(i)) .le. smax) cycle
        isamax = i
        smax = abs(sx(i))
      end do
    else
      !        CODE FOR INCREMENT NOT EQUAL TO 1
      ix = 1
      if (incx .le. 0) ix = (-n+1)*incx + 1
      smax = abs(sx(ix))
      ix = ix + incx
      do i = 2,n
        if (abs(sx(ix)) .gt. smax) then
          isamax = i
          smax = abs(sx(ix))
        end if
        ix = ix + incx
      end do
    end if

  end function isamax

  !--------------------------------------------------------------------------
  ! sfcoa_oarej
  !--------------------------------------------------------------------------
  subroutine sfcoa_oarej(derisfc, obrs, postsfc, qcobs)
    !
    !:Purpose: PRINT OUT REPORTS REJECTED BY ANALYSIS
    !          WRITES ON LINE PRINTER A LIST OF REJECTED REPORTS.
    !          REWRITES THE DERIVED DATA FILE WITH FLAGS FOR REJECTS SET
    !          FOR THE PLOTTING PROGRAM
    !
    !AUTEUR   - C. CHARETTE
    !
    !REVISION 001 - C.THIBEAULT C.CHARETTE OCT 86
    !               NOUVEAU FICHIER DERIVATE. SUPERAIREPS.
    !
    !REVISION 002 - C. THIBEAULT  MAI 91
    !               CONVERSION UNIX
    !REVISION 003 - C. CHARETTE DEC 91
    !               CONVERSION AU FICHIER FORMAT BURP
    !REVISION 004 - C. CHARETTE AVR 92
    !               CONVERSION A LA NEC
    !
    !REVISION 005 - J. HALLE JANVIER 93
    !               DONNEES HUMSAT.
    !REVISION 006 - J. HALLE DECEMBER 93
    !               DONNEES AMDARS/ACARS.
    !
    !use sfcoa_brpparameters
    use burpElements_mod

    implicit none

    !Arguments
    character(len=*), intent(in) :: derisfc ! Input derisfc file
    character(len=*), intent(in) :: obrs    ! RESIDUAL FILE
    character(len=*), intent(in) :: postsfc ! Output postsfc file
    logical,          intent(in) :: qcobs   ! WRITE EXTRA BLOCKS OF STATISTICS TO POST FILE FOR QUALITY CONTROL PURPOSES

    !Externals:
    integer, external :: MRFCLS,MRFOPC,MRFOPN,NUMBLKS,IDATMG
    integer, external :: MRFLOC,MRFMXL,MRFPRM,MRFGET,MRBHDR

    ! Constants:
    character(len=4), parameter :: LSTITM(sfcoa_ITEMS) = (/ 'UU' , 'WW' , 'PN' , 'TT' , 'ES' /)
    character(len=9), parameter :: CPOIALT = '>>POSTALT'
    character(len=9), parameter :: CPOISFC = '>>POSTSFC'

    !Locals:
    INTEGER IER, NHRS, IHOURS, MINS
    INTEGER I,IT,LEV,NBENR
    INTEGER IDER,IOER,ISTAT
    REAL(8) :: XNHRS

    INTEGER ITOT(sfcoa_ITEMS), IDATE(14)
    INTEGER, allocatable :: IDA(:),ICOO(:),IOBS(:),IRES(:),ICHK(:)

    INTEGER DATE,DX,DY,GFLGS,HANDLE,IDBURP,LATI,LONG,LNGR,NSUP,SUP
    INTEGER NXAUX,TEMPS,XAUX,RUNN,DRCV,ELEV,OARS,NBLK,IUOUT
    INTEGER LSTTYP(MAXIDTP,sfcoa_ITEMS,MAXLEV),JSTAMP,LNMX
    CHARACTER(len=8) :: CSTATUS
    CHARACTER(len=9) :: STNID
    LOGICAL QOAALT,QOASFC,QOAGLB,QOARGN

    REAL    :: DGRW
    integer :: NREPTOT,NLRES,NSCOO,NSMAJ,NSRES,NSCHK,ISCHK,ISCOO,ISMAJ,ISRES,NSEMOD,ISEMOD
    integer :: NITANL,NITRES,LVANL(MAXLEV),LVRES(MAXLEV),ITANL(sfcoa_ITEMS),ITRES(sfcoa_ITEMS)
    integer :: ICUTOFF,ISTAMP,ISMIN,NSMIN,ISOBS,NSOBS,ISVER,NSVER,NFHRS
    integer :: IG1MIN,IG2MIN,IG3MIN,IG4MIN
    CHARACTER(len=4)  :: CITANL(sfcoa_ITEMS), CITRES(sfcoa_ITEMS)
    CHARACTER(len=1)  :: CGRTMIN
    CHARACTER(len=12) :: CETIKET

    ! Open files
    IDER = 0
    IER = FNOM(IDER,derisfc,'RND',0)
    IUOUT = 0
    IER = FNOM(IUOUT,postsfc,'RND',0)
    IOER = 0
    IER = FNOM(IOER,obrs,'RND',0)

    CSTATUS='OK'

    !_____VERIFIER SI LE FICHIER DERIVAT EST VIDE
    IER = NUMBLKS(IDER)
    IF (IER .EQ. 0 ) GO TO 35

    !_____READ LABEL RECORD
    CALL OPENDA(IOER)
    CALL READLBL(IOER,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES,  &
                 DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,       &
                 ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD, &
                 LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

    NBENR = MRFOPN(IDER, 'APPEND')
    WRITE(6,*)' OAREJ-LE NOMBRE D ENREG SUR LE FICHIER ',NBENR

    IER = MRFOPN(IUOUT, 'CREATE')
    IF(NBENR .LE. 1 ) GO TO 35

    !_____OPTION REGULIERE POUR DIAGNOSTIQUES DES ROUTINES BURP
    IER = MRFOPC('MSGLVL','FATAL')

    !_____LIRE L'ENREGISTREMENT RESUME
    QOAALT = .FALSE.
    QOASFC = .FALSE.
    QOAGLB = .FALSE.
    QOARGN = .FALSE.
    HANDLE = 0
    SUP    = 0
    XAUX   = 0
    NSUP   = 0
    NXAUX  = 0
    NSUP   = 0
    HANDLE = 0
    LNMX = MRFMXL(IDER)
    LNMX = LNMX + 10
    HANDLE = MRFLOC(IDER,0,'>>*******',-1,-1,-1,-1,-1,SUP,NSUP)
    IER    = MRFPRM(HANDLE,STNID,IDBURP,LATI,ICUTOFF,DX,DY,    &
                    DATE,TEMPS,GFLGS,SUP,NSUP,LNGR)

    !_____VERIFIER LE TYPE DE FICHIER (ALTITUDE OU SURFACE)
    IF(STNID .EQ. CPOIALT) THEN
      QOAALT = .TRUE.
    ELSEIF(STNID .EQ. CPOISFC) THEN
      QOASFC = .TRUE.
    ELSE
      WRITE(6,*)' EXTBURP ***ATTN*** - MAUVAIS FICHIER-ABORT '
      CSTATUS = 'ABORT'
      GO TO 550
    ENDIF

    WRITE(6,*)' OAREJ- ENREGISTREMENT RESUME-STNID-QOAALT-QOASFC ', &
                STNID,QOAALT,QOASFC

    !_____VERIFIER LE TYPE DE AO (GLOBAL OU REGIONAL)
    allocate(IDA(LNMX))
    IDA(1) = LNMX
    IER = MRFGET(HANDLE,IDA)
    IER = MRBHDR(IDA,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,ELEV, &
                 DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)
    IF(.NOT.BTEST(RUNN,BITRUN)) THEN
      QOAGLB = .TRUE.
    ELSE
      QOARGN = .TRUE.
    ENDIF

    WRITE(6,*)' OAREJ- TYPE D ANALYSE-QOAGLB-QOARGN ', QOAGLB,QOARGN

    IDATE(1) = 0
    IDATE(4) = DATE/10000
    IDATE(2) = (DATE-IDATE(4)*10000)/100
    IDATE(3) = DATE-(10000*IDATE(4) + 100*IDATE(2))
    IDATE(5) = TEMPS/100
    IDATE(6) = TEMPS-(IDATE(5)*100)
    JSTAMP   = IDATMG(IDATE)

    LNMX = MRFMXL(IDER)
    LNMX = LNMX + 10

    !_____INITIALISER LSTTYP A ZERO
    DO I=1,MAXIDTP
      DO IT=1,sfcoa_ITEMS
        DO LEV=1,MAXLEV
          LSTTYP(I,IT,LEV) = 0
        end DO
      end DO
    end DO

    IF (NREPTOT.EQ.0) THEN
      CSTATUS = 'ANORMAL'
      WRITE(6,620)
      GO TO 550
    ENDIF

    GO TO 36

    !_____LE FICHIER DERIVATE EST VIDE (AUCUN RAPPORT N'EST PRESENT)
35  CONTINUE

    WRITE(6,*)' OAREJ-DERIVED DATA FILE EMPTY'
    CALL SENDMSG('OA','OAREJ CANNOT LIST REJECTED DATA',2)
    CSTATUS='ABNORMAL'
    GO TO 550

    !_____CHECK DATE TIME STAMPS
36  CONTINUE
    CALL DIFDATR(ISTAMP,JSTAMP,XNHRS)
    NHRS = INT(XNHRS)
    IF(NHRS.NE.0 ) THEN
      WRITE(6,*)' OAREJ- RESIDUAL STAMP .NE. DERIVATE STAMP'
      WRITE(6,601) ISTAMP,JSTAMP
      CALL SENDMSG('OA','OAREJ- CANNOT LIST REJECTED DATA',2)
      CSTATUS='ABNORMAL'
      GO TO 550
    ENDIF

    !_____CALCULATE CUTOFF TIME W.R.T. DATE TIME OF RUN
    IHOURS    = ICUTOFF/60
    MINS      = ICUTOFF- 60 * IHOURS
    IDATE(14) = ISTAMP
    CALL DATMGP(IDATE)
    WRITE(6,600) (IDATE(I),I=7,11), IHOURS, MINS
    WRITE(6,610)

    !_____RESERVE MEMORY
    allocate(ICOO(NSCOO*NWSECT))
    allocate(IOBS(NSOBS*NWSECT))
    allocate(IRES(NSRES*NWSECT))
    allocate(ICHK(NSCHK*NWSECT))

    CALL READDA(IOER,ICOO,NSCOO,ISCOO)
    CALL CHECDA(IOER)
    CALL READDA(IOER,IOBS,NSOBS,ISOBS)
    CALL CHECDA(IOER)
    CALL READDA(IOER,IRES,NSRES,ISRES)
    CALL CHECDA(IOER)
    CALL READDA(IOER,ICHK,NSCHK,ISCHK)
    CALL CHECDA(IOER)
    ! CALL READDA(IOER,IVER,NSVER,ISVER)
    ! CALL CHECDA(IOER)

    !_____PROCESS STATIONS
    ISTAT = -1
    CALL DOREJ(IOBS,IRES,ICHK,ICOO,                   &
               NREPTOT,IDA,LNMX,LSTTYP,LVRES,IDATE,   &
               IHOURS,MINS,IDER,QOAALT,QOASFC,QOAGLB, &
               QOARGN,CITRES,ISTAT,QCOBS,IUOUT,DGRW,NSOBS,NSRES,NSCHK)

    IF(ISTAT.EQ.0) THEN
      WRITE(6,*)' OAREJ-PROBLEME DANS DOREJ '
      CALL SENDMSG('OA','OAREJ CANNOT LIST >REJECTED DATA',2)
      CSTATUS = 'ABORT'
      GO TO 550
    ENDIF

    WRITE(6,630)
    WRITE(6,635)
    WRITE(6,633)
    WRITE(6,650)

    DO LEV=1,NLRES
      WRITE(6,660)
      DO IT =2,sfcoa_ITEMS
        ITOT(IT) = 0
        DO I=1,MAXIDTP
          ITOT(IT) = ITOT(IT) + LSTTYP(I,IT,LEV)
        end DO
        WRITE(6,640) LVRES(LEV),LSTITM(IT)(1:2),(LSTTYP(I,IT,LEV),I=1,24)
      end DO
      WRITE(6,670)
      DO IT=2,sfcoa_ITEMS
        WRITE(6,640)LVRES(LEV),LSTITM(IT)(1:2),(LSTTYP(I,IT,LEV),I=25,MAXIDTP),ITOT(IT)
      end DO
      end DO
550   CONTINUE

      CALL CLOSDA(IOER)

      IER = MRFCLS(IDER)
      IER = MRFCLS(IUOUT)

      IF(CSTATUS.EQ.'ABORT') CALL ABORT

  600 FORMAT ('1DATA REJECTED AND REACCEPTED BY OA FOR ',5A4,                           &
              ' WITH DATA CUTOFF TIME OF +',I5,3X,'HOURS',                              &
              I5,3X,'MINUTES')
  601 FORMAT(1X,'RESIDUAL DATE STAMP = ',I10,5X,                                        &
            'DERIVATE STAMP = ',I10)
  607 FORMAT(1X,'OARJD-RESFILE-IDTYP ',I5,' DERFILE-IDTYP ',I5)
  610 FORMAT('0 INDEX   IDENT      TYPE         LAT   LONG  LEVEL ITEM',                &
           '     OBSVD     FCST    CHECK  REJ HRA VRJ VRA VTP OMT')
  620 FORMAT (/////' NO REPORTS     NO REJECTS')
  630 FORMAT('1REJECTED REPORTS BY TYPE FOUND IN O. A.',/                               &
             '0        LAND RAWINSONDE  =  1',                                          &
              /T7, '   SHIP RAWINSONDE  =  2',                                          &
              /T7, '   LAND PIBAL       =  3',                                          &
              /T7, '   SHIP PIBAL       =  4',                                          &
              /T7, '   LAND SURFACE     =  5',                                          &
              /T7, '   SHIP SURFACE     =  6',                                          &
              /T7, '   SATEM            =  7',                                          &
              /T7, '   SATOB            =  8',                                          &
              /T7, '   AIRCRAFT         =  9',                                          &
              /T7, '   ANAL BOGUS       = 10',                                          &
              /T7, '   REPAIR BOGUS     = 11',                                          &
              /T7, '   BUOYS            = 12',                                          &
              /T7, '   DRIFTING BUOYS   = 13',                                          &
              /T7, '   DROP SONDES      = 14',                                          &
              /T7, '   WSAT SST         = 15',                                          &
              /T7, '   SUPER SURFACE    = 16',                                          &
              /T7, '   AMSR SST         = 17',                                          &
              /T7, '   BATHY            = 18')
  635 FORMAT('         AMDARS ACARS     = 19',                                          &
              /T7, '   TRMM SST         = 20',                                          &
              /T7, '   ATSR DAY         = 21',                                          &
              /T7, '   ATSR NIGHT       = 22',                                          &
              /T7, '   MCSST DAY        = 23',                                          &
              /T7, '   MCSST NIGHT      = 24',                                          &
              /T7, '   TESAC            = 25',                                          &
              /T7, '   MODIS 4u NIGHT   = 26',                                          &
              /T7, '   UNUSED           = 27',                                          &
              /T7, '   UNUSED           = 28',                                          &
              /T7, '   UNUSED           = 29',                                          &
              /T7, '   UNUSED           = 30',                                          &
              /T7, '   UNUSED           = 31',                                          &
              /T7, '   UNUSED           = 32',                                          &
              /T7, '   UNUSED           = 33',                                          &
              /T7, '   UNUSED           = 34',                                          &
              /T7, '   UNUSED           = 35',                                          &
              /T7, '   UNUSED           = 36')
  633 FORMAT('         UNUSED           = 37',                                          &
              /T7, '   UNUSED           = 38',                                          &
              /T7, '   UNUSED           = 39',                                          &
              /T7, '   UNUSED           = 40',                                          &
              /T7, '   UNUSED           = 41',                                          &
              /T7, '   UNUSED           = 42',                                          &
              /T7, '   UNUSED           = 43',                                          &
              /T7, '   UNUSED           = 44',                                          &
              /T7, '   UNUSED           = 45',                                          &
              /T7, '   UNUSED           = 46',                                          &
              /T7, '   NONE OF THE ABOVE= 47',                                          &
              /T7, '   TOTAL            = 48')
  640 FORMAT(1X,I5,1X,A2,24I5)
  650 FORMAT('-IDTYPE      1    2    3    4    5    6    7    8',                       &
                      '    9   10   11   12   13   14   15   16',                       &
                      '   17   18   19   20   21   22   23   24')
  660 FORMAT(1X)
  670 FORMAT('0TYPE       25   26   27   28   29   30   31   32',                       &
                      '   33   34   35   36   37   38   39   40',                       &
                      '   41   42   43   44   45   46   47   48')

  end subroutine sfcoa_oarej

  !--------------------------------------------------------------------------
  ! dorej (private)
  !--------------------------------------------------------------------------
  subroutine dorej(BOBS,BRES,BCHK,BCOORD,NREPTOT,BUFIN,LNMX,LSTTYP, &
                   LVRES,IDATE,IHOURS,MINS,IDER,QOAALT,QOASFC,      &
                   QOAGLB,QOARGN,CITRES,ISTAT,QCOBS,IUOUT,DGRW,NSOBS,NSRES,NSCHK)
    !
    !:Purpose: TRANSFERER LES MARQUEURS DE REJETS DU FICHIER PIVOT
    !          AU FICHIER DERIVATE DE SORTIE DE L AO.
    !
    !AUTEUR -  C CHARETTE RPN  JAN 92
    !
    !REVISION 001  -  J. HALLE C .CHARETTE FEVRIER 1993
    !                 (JH) POINTEUR FICHIER PIVOT.
    !                 (CC) APPEL A MSKTRF. ENONCE IF POUR MGDOM
    !
    use burpElements_mod

    implicit none

    !Arguments:
    integer, intent(in) :: IDATE(14) ! DATE TIME STAMP
    integer, intent(in) :: IDER ! NUMERO D UNITE DU FICHIER DERIVATE D'ENTREE
    integer, intent(in) :: IHOURS ! HEURE DE TOMBEE DES OBSERVATIONS
    integer, intent(in) :: MINS ! HEURE DE TOMBEE DES OBSERVATIONS
    integer, intent(out) :: ISTAT ! INDICATEUR DU STATUT DE L EXECUTION
    integer, intent(in) :: LNMX ! LONGUEUR MAXIMALE D UN ENR. BURP
    integer, intent(in) :: NREPTOT ! NOMBRE DE RAPPORTS SUR LE FICHIER PIVOT
    integer, intent(in) :: IUOUT !  UNIT NUMBER OF OUTPUT BURP FILE (POST FILE)
    integer, intent(in) :: NSOBS !
    integer, intent(in) :: NSRES !
    integer, intent(in) :: NSCHK !
    integer, intent(in) :: BCHK(12,NSCHK*NWSECT/12) ! TABLEAU DES RESIDUS ANALYSES DU FICHIER PIVOT (LORS DU CONTROLE DE QUALITE DANS OACHK)
    integer, intent(in) :: BCOORD(3,5,*) ! COORDONNEES DES STATIONS SUR LE FICHIER PIVOT
    integer, intent(in) :: BOBS(12,NSOBS*NWSECT/12) ! TABLEAU DES OBSERVATIONS LU DU FICHIER PIVOT
    integer, intent(in) :: BRES(12,NSRES*NWSECT/12) ! TABLEAU DES RESIDUS (OACHK) LU DU FICHIER PIVOT
    integer, intent(out) :: BUFIN(LNMX) ! TABLEAU DE TRAVAIL POUR STORER UN ENR. BURP
    integer, intent(inout) :: LSTTYP(MAXIDTP,sfcoa_ITEMS,MAXLEV) ! TABLEAU DU NOMBRE DE REJETS PAR IDTYP
    integer, intent(in) :: LVRES(MAXLEV)
    character(len=4), intent(in) :: CITRES(sfcoa_ITEMS)
    logical, intent(in) :: QOAALT ! CLE LOGIQUE (.TRUE.-->AO EN ALTITUDE)
    logical, intent(in) :: QOASFC ! CLE LOGIQUE (.TRUE.-->AO EN SURFACE)
    logical, intent(in) :: QOAGLB ! CLE LOGIQUE (.TRUE.-->AO GLOBAL)
    logical, intent(in) :: QOARGN ! CLE LOGIQUE (.TRUE.-->AO REGIONAL)
    logical, intent(in) :: QCOBS !  .TRUE. --> WRITE EXTRA BLOCKS IN BURP FILE, .FALSE. -> DO NOT WRITE EXTRA BLOCKS
    real(4), intent(in) :: DGRW

    !Externals:
    integer, external :: MRBCOL,MRBDCL,MRFGOR,MRBCVT,MRBTYP,MRBADD
    integer, external :: MRBHDR,MRBLOCX,MRBPRM,MRBREP,MRBUPD,MRBXTR
    integer, external :: MRFGET,MRFNBR,MRFLOC,MRFPRM,MRFPUT,MRBLOC,MRFOPC

    !Constants:
    !integer, parameter ::
    !integer, parameter ::

    !Locals:
    INTEGER ELMALT(MXELM),LSELM(MXELM),MARIALT(MXELM*MXVAL*MXNT)
    INTEGER ELDALT(MXELM),TBVALD(MXELM*MXVAL*MXNT)
    INTEGER ELMWK(MXELM),MARWK(MXELM),NELMW,NTW,NVALW,ICOUNT
    INTEGER DATE,DX,DY,GFLGS,HANDLE,IDBURP,LATI,LONG,NSUP,SUP
    INTEGER DRCV,ELEV,NBLK,NXAUX,OARS,RUNN,TEMPS,XAUX
    INTEGER BDESC,BFAM,BIT0,BKNO,BLK0,DATYP,NBIT,BTYP
    INTEGER BTYPMO,IDTYP,IDOBRS,NEXTRA,SBKNAT,SBKTYP,SBKSTP
    INTEGER BKSTP,BKTYP,BKTYPI,BKTPSAT,BKTPSAR,BKTPGEN
    INTEGER NELMA,NTDA,NVALDA,NELDA,BKNOD,NVALX,NTX,BTYPDO,NBITD
    INTEGER BDUM(2,MAXLEV),II,ISTN,IT,L1,L2,LL1,LL2,N,NREC
    INTEGER IER,INITPT,LEV,NBENR,NPAG,IDAPP
    INTEGER ELMEXTRA(sfcoa_ITEMS),BFLAGS(2,MAXLEV)
    REAL    CHK(MAXLEV,sfcoa_ITEMS),OBS(MAXLEV,sfcoa_ITEMS),RES(MAXLEV,sfcoa_ITEMS)
    REAL    DLAT,DLON,SLAT,SLON,XMSDATA
    REAL    DONIALT(MXELM*MXVAL*MXNT),DUMMY(MAXLEV,sfcoa_ITEMS)
    REAL    DATOMB(sfcoa_ITEMS),DATOMI(sfcoa_ITEMS),DSIGCHK(sfcoa_ITEMS),DSIGOBS(sfcoa_ITEMS)
    REAL    ESQ(MAXLEV,sfcoa_ITEMS),OBSERR(MAXLEV,sfcoa_ITEMS)
    CHARACTER(len=9) :: STNID

    BKTPSAT = 72
    BKTPSAR = 73

    NPAG   = 0
    HANDLE = 0
    SUP    = 0
    XAUX   = 0
    NSUP   = 0
    NXAUX  = 0
    NBENR = MRFNBR(IDER)

    IER = MRFGOR('MISSING',XMSDATA)
    IER = MRFOPC('MSGLVL','WARNING')

    BKSTP = 0
    IF(QOAGLB .AND. QOAALT) THEN
      BKTPGEN = IBSET(KGALTOA,BITTYP)
    ELSEIF(QOARGN .AND. QOAALT) THEN
      BKTPGEN = IBSET(KRALTOA,BITTYP)
    ELSEIF(QOAGLB .AND. QOASFC) THEN
      BKTPGEN =  KGSFCOA
    ELSEIF(QOARGN .AND. QOASFC) THEN
      IF (CITRES(4) .EQ. 'TM' .or. CITRES(4) .EQ. 'SSSA') THEN
        BKTPGEN = KRSFCOA
      ELSE
        BKTPGEN = KGSFCOA
      ENDIF
    ELSE
      WRITE(6,*) ' DOREJ-***BKTYP NON DEFINI***-QOAGLB-', &
                 'QOARGN-QOAALT-QOASFC ', QOAGLB,QOARGN,  &
                 QOAALT,QOASFC
    ENDIF

    !_______BOUCLE SUR LE FICHIER IDER
    ICOUNT = 0
    BUFIN(1) = LNMX
    recLoop: DO NREC = 1,NBENR
      HANDLE = MRFLOC(IDER,HANDLE,'*********',-1,-1,-1,-1,-1,SUP,NSUP)

      IER = MRFGET(HANDLE,BUFIN)
      IER = MRBHDR(BUFIN,TEMPS,GFLGS,STNID,IDBURP,LATI,LONG,DX,DY,   &
                   ELEV,DRCV,DATE,OARS,RUNN,NBLK,SUP,NSUP,XAUX,NXAUX)

      !_______NE PAS CONSIDERER LES ENREGISTREMENTS SPECIAUX
      !_______NE PAS CONSIDERER LES ENREGISTREMENTS A EVALUER
      !_______NE PAS CONSIDERER LES ENREGISTREMENTS HORS DU DOMAINE DE L'AO
      IF (STNID(1:2) .EQ.'^^' .or. stnid(1:2) .eq. '>>' .OR. &
           BTEST(GFLGS,MGDOM) .OR. BTEST(GFLGS,MGEVAL)) THEN
        IER = MRFPUT(IUOUT,0,BUFIN)
        cycle recLoop
      ENDIF

      !_______ASSUME OBSERVATIONS IN OBRS FILE CORRESPOND ONE-TO-ONE WITH BURP FILE
      ICOUNT = ICOUNT + 1
      ISTN = ICOUNT

      L1 = BCOORD(2,1,ISTN)
      L2 = BCOORD(3,1,ISTN)

      LL1 = L1
      LL2 = L2

      !_______FOR OFF-LEVEL REPORTS WE WANT TO SET LL1 AND LL2 TO
      !       BE ABLE TO DO THE VERTICAL INTERPOLATION.
      !
      !       1- L1=0 MEANS THAT OBSERVATION LEVEL IS BELOW
      !          ASSIGNED LEVEL 'L2'. IN THIS CASE 'LL1=LL2=L2-1'
      !
      !       2- L2=0 MEANS THAT OBSERVATION LEVEL IS ABOVE
      !          ASSIGNED LEVEL 'L1'. IN THIS CASE 'LL1=LL2=L1'
      IF (LL1 .EQ. 0) LL1 = LL2
      IF (LL2 .EQ. 0) LL2 = LL1

      NELMA  = 1
      NVALDA = 1
      NTDA   = 1

      !_________INITIALIZE ARRAYS TO ZERO
      DO N = 1,MXELM
        ELMALT(N) = -1
      end DO

      DO IT=1,sfcoa_ITEMS
        DO LEV = 1,MAXLEV
          OBS(LEV,IT) = 0.
          RES(LEV,IT)= 0.
          CHK(LEV,IT)=0.
        end DO
      end DO

      CALL GETCOO(BCOORD,NREPTOT,ISTN,LL1,LL2,DLAT,DLON,INITPT)

      !_________DECODER L'IDTYP DU RAPPORT SELON LA CONVENTION DE L AO
      IDTYP = IDTYPOA(IDBURP)
      IF (IDTYP .EQ. 8 .AND. QOASFC) THEN
        IF (STNID(1:4) .EQ. 'ATSR') IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (STNID(1:4) .EQ. 'ENVI') IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (STNID(1:2) .EQ. 'NO'  ) IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (STNID(1:3) .EQ. 'MET' ) IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (STNID(1:2) .EQ. 'PD'  ) IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (STNID(1:4) .EQ. 'AMSR') IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (STNID(1:4) .EQ. 'TRMM') IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (STNID(1:4) .EQ. 'WSAT') IDTYP=IBITS(BRES(10,INITPT),0,6)
        IF (QOAGLB) BKTYP = BKTPSAT
        IF (QOARGN) BKTYP = BKTPSAR
      ELSE
        BKTYP = BKTPGEN
      ENDIF

      IDOBRS   = IBITS(BRES(10,INITPT),0,6)
      IF( IDTYP .NE. IDOBRS ) cycle recLoop

      SLAT   = real(LATI)/100.0-90.
      SLON   = real(LONG)/100.0

      IF( (ABS(SLON-DLON) .GT. 0.1) .OR. (ABS(SLAT-DLAT) .GT. 0.1) ) THEN
        WRITE(6,*)' DOREJ- NO MATCH OF LOCATIONS '
        WRITE(6,606) IDOBRS,DLAT,DLON,STNID,IDTYP,SLAT,SLON
        ISTAT = 0
        RETURN
      ENDIF

      CALL UNPDATA(BOBS(1,INITPT),OBS,BDUM,DUMMY,sfcoa_ITEMS,LL1,LL2,MAXLEV,NREPTOT)

      CALL UNPDATA(BRES(1,INITPT),RES,BDUM,OBSERR,sfcoa_ITEMS,LL1,LL2,MAXLEV,NREPTOT)

      CALL UNPDATA(BCHK(1,INITPT),CHK,BFLAGS,ESQ,sfcoa_ITEMS,LL1,LL2,MAXLEV,NREPTOT)

      !_______BLOC MARQUEUR DES DONNEES VUES PAR L AO
      BFAM = 0
      BDESC= 0
      BLK0 = 0
      BLK0 = 0
      NELDA = -1
      IDAPP = -1
      BKNO = MRBLOCX(BUFIN,-1,-1,NATMUNI,-1,-1,BLK0)
      IF(BKNO.LE.0) THEN
        BKNO = MRBLOCX(BUFIN,-1,-1,NATMMUL,BKTYP,BKSTP,BLK0)
        IF(BKNO.LE.0) THEN
          WRITE(6,*) ' DOREJ -PAS TROUVE BLOC:BKTYP-NATMUNI-',     &
                     'NATMMUL-BKSTP-QOAALT-QOASFC-QOAGLB-QOARGN ', &
                     BKTYP,NATMUNI,NATMMUL,BKSTP,QOAALT,QOASFC,    &
                     QOAGLB,QOARGN
          BKNO = MRBLOC(BUFIN,-1,-1,-1,0)
          IER  = MRBPRM(BUFIN,BKNO,NELMA,NVALDA,NTDA,BFAM,BDESC,BTYPMO,NBIT,BIT0,DATYP)
          WRITE(6,799) STNID,BKNO,NELMA,NVALDA,BTYPMO
799       FORMAT(' FOR ',A9,', BLKNO=',I2,', NELEM=',I3,', NLEV=',I2,', BTYPMO=',I7)
          cycle
        ENDIF
      ENDIF

      IER  = MRBPRM(BUFIN,BKNO,NELMA,NVALDA,NTDA,BFAM,BDESC,BTYPMO,NBIT,BIT0,DATYP)

      !_______EXTRAIRE LES PARAMETRES DU BLOC DE DONNEES EN ALTITUDE
      IF(QOAALT) THEN
        BKNOD = MRBLOCX(BUFIN,-1,-1,NATDUNI,BKTYP,BKSTP,BLK0)
        IF(BKNOD.LE.0) THEN
          BKNOD = MRBLOCX(BUFIN,-1,-1,NATDMUL,BKTYP,BKSTP,BLK0)
        ENDIF
        IER  = MRBPRM(BUFIN,BKNOD,NELDA,NVALX,NTX,BFAM,BDESC,BTYPDO,NBITD,BIT0,DATYP)
      ENDIF

      NVALX = MAX(NELDA,NELMA)
      DO N = 1,NVALX*NVALDA*NTDA
        DONIALT(N) = XMSDATA
        MARIALT(N) = 0
      end DO

      IER  = MRBXTR(BUFIN,BKNO,LSELM,MARIALT)
      IER  = MRBDCL(LSELM,ELMALT,NELMA)

      !_______LIRE LE  BLOC DE DONNEES EN ALTITUDE
      IF(QOAALT) THEN
        IER  = MRBXTR(BUFIN,BKNOD,LSELM,TBVALD)
        IER  = MRBCVT(LSELM,TBVALD,DONIALT,NELDA,NVALDA,NTDA,0)
        IER  = MRBDCL(LSELM,ELDALT,NELDA)

        !_________CALCULER L'INDEX DE LA PRESSION
        IDAPP = -1
        DO N=1,NELDA
          IF(ELDALT(N).EQ.burpElements_ELEMENT(burpElements_ELMPP)) IDAPP = N
        end DO
      ENDIF

      CALL REJCOA(OBS,RES,CHK,BFLAGS,LVRES,LL1,LL2,ISTN,             &
                  DLAT,DLON,NPAG,ISTAT,LSTTYP,STNID,                 &
                  IDTYP,ELMALT,MARIALT,NELMA,NVALDA,GFLGS,           &
                  DONIALT,NELDA,IDAPP,DATOMB,DATOMI,DSIGCHK,DSIGOBS, &
                  OBSERR,ESQ,NEXTRA,ELMEXTRA,XMSDATA,DGRW,CITRES)

      IER = MRBCOL(ELMALT,LSELM,NELMA)
      IER = MRBUPD(IDER,BUFIN,-1,GFLGS,'*********', &
                   -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,   &
                   SUP,NSUP,XAUX,NXAUX)
      IER = MRBREP(BUFIN,BKNO,MARIALT)

      !_____TRAITEMENT SPECIAL DES 'OFF-LEVEL'
      !     ON COPIE LES MARQUEURS DES ELEMENTS PREPARES PAR L AO
      !     DANS LE BLOC DES DONNEES D ENTRE A L AO DE CES STATIONS.
      IF(QOAALT .AND. (IDTYP.EQ.8 .OR. IDTYP.EQ.9)) THEN
        BKTYPI = IBSET(KGALTIN,BITTYP)
        BLK0 = 0
        BLK0 = 0
        BKNO = MRBLOCX(BUFIN,BFAM,BDESC,NATMUNI,BKTYPI,BKSTP,BLK0)
        IF(BKNO.LE.0) THEN
          BKTYPI = IBSET(KRALTIN,BITTYP)
          BKNO = MRBLOCX(BUFIN,BFAM,BDESC,NATMUNI,BKTYPI,BKSTP,BLK0)
          IF(BKNO.LE.0) THEN
            WRITE(6,*) ' DOREJ -OFFLVL PAS DE BLOC MARQUEUR ', &
                       'ENTREE AO-IDTYP-LATI-LONG-STNID ',     &
                       IDTYP,LATI,LONG,STNID
            cycle
          ENDIF
        ENDIF

        IER  = MRBPRM(BUFIN,BKNO,NELMW,NVALW,NTW,BFAM,BDESC,BTYPMO,NBIT,BIT0,DATYP)
        IF(NVALW.EQ.1 .AND. NVALDA.EQ.1 .AND. NTW.EQ.1) THEN
          IER  = MRBXTR(BUFIN,BKNO,LSELM,MARWK)
          IER  = MRBDCL(LSELM,ELMWK,NELMW)
          CALL MSKTRF(ELMALT,MARIALT,NELMA,ELMWK,MARWK,NELMW,9,1)
          IER = MRBCOL(ELMALT,LSELM,NELMW)
          IER = MRBREP(BUFIN,BKNO,MARWK)
        ENDIF
      ENDIF

      if (QCOBS) THEN
        bdesc = 0
        nbitd = 1
        datyp = 4
        !_________O - B (BACKGROUND)
        IER = MRBCOL(elmextra,LSELM,nextra)
        IER = MRBCVT(LSELM,TBVALD,datomb,nextra,1,1,1)
        sbknat = 0
        sbktyp = 9
        sbkstp = 10
        bfam  = 14
        btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
        IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)

        !_________O - I (OI INTERPOLATED VALUE)
        IER = MRBCVT(LSELM,TBVALD,datomi,nextra,1,1,1)
        sbknat = 0
        sbktyp = 9
        sbkstp = 10
        bfam  = 21
        btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
        IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)

        !_________STANDARD DEVIATION OF OI INTERPOLATED VALUE
        IER = MRBCVT(LSELM,TBVALD,dsigchk,nextra,1,1,1)
        sbknat = 0
        sbktyp = 9
        sbkstp = 13
        bfam  = 10
        btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
        IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)

        !_________STANDARD DEVIATION OF OBSERVATIONAL ERROR
        IER = MRBCVT(LSELM,TBVALD,dsigobs,nextra,1,1,1)
        sbknat = 0
        sbktyp = 9
        sbkstp = 14
        bfam  = 10
        btyp = mrbtyp(sbknat,sbktyp,sbkstp,-1)
        IER = MRBADD(bufin,BKNO,nextra,1,1,BFAM,BDESC,BTYP,NBITD,BIT0,DATYP,LSELM,TBVALD)
      ENDIF
      IER = MRFPUT(IUOUT,0,BUFIN)

      IF(NPAG.GT.56) THEN
        WRITE(6,600) (IDATE(II),II=7,11), IHOURS, MINS
        WRITE(6,610)
        NPAG=0
      ENDIF

    end DO recLoop

600   FORMAT ('1DATA REJECTED AND REACCEPTED BY OA FOR ',5A4,            &
              ' WITH DATA CUTOFF TIME OF +',I5,3X,'HOURS',               &
              I5,3X,'MINUTES')
606   FORMAT(' DOREJ-RESFILE-ISTN-IDOBRS-LAT-LON ',I5,2X,2(F5.1,1X),     &
              ' DERFILE-STN-IDOA-LAT-LON ',A9,2X,I5,2X,2(F5.1,1x))
610   FORMAT('0 INDEX   IDENT      TYPE         LAT   LONG  LEVEL ITEM', &
             '     OBSVD     FCST    CHECK  REJ HRA VRJ VRA VTP OMT')

  end subroutine dorej

  !--------------------------------------------------------------------------
  ! msktrf (private)
  !--------------------------------------------------------------------------
  subroutine msktrf(ELMALT,MARIALT,NELMA,ELMWK,MARWK,NELMW,NSKIP,LEN)
    !
    !:Purpose: TRANSFERER LES MARQUEURS DE L AO DANS UN TABLEAU
    !          MARQUEUR A UN AUTRE POUR LES ELEMENTS EN COMMUN.
    !
    !AUTEUR -  C CHARETTE RPN  JAN 92
    !
    use burpElements_mod

    implicit none

    !Arguments:
    integer, intent(in) :: LEN ! NOMBRE DE BITS A COPIER
    integer, intent(in) :: NSKIP ! NOMBRE DE BITS A SAUTER
    integer, intent(in) :: NELMA ! NOMBRE D ELEMENTS MARQUEUR (ENTREE)
    integer, intent(in) :: NELMW ! NOMBRE D ELEMENTS MARQUEUR (SORTIE)
    integer, intent(in) :: ELMALT(NELMA) ! LISTE DES ELEMENTS MARQUEURS (ENTREE)
    integer, intent(in) :: ELMWK(NELMW) ! LISTE DES ELEMENTS MARQUEUR (SORTIE)
    integer, intent(in) :: MARIALT(NELMA) ! TABLEAU DES ELEMENTS MARQUEUR (ENTREE)
    integer, intent(out) :: MARWK(NELMW) ! TABLEAU DES ELEMENTS MARQEUR (SORTIE)

    !Locals:
    INTEGER IMADR,IMAES,IMAGZ,IMAPP,IMATT,IMAVT
    INTEGER IMWDR,IMWES,IMWGZ,IMWPP,IMWTT,IMWVT
    INTEGER IT
    LOGICAL QADR,QAES,QAGZ,QAPP,QATT,QAVT
    LOGICAL QWDR,QWES,QWGZ,QWPP,QWTT,QWVT

    IMAES  = -1
    IMADR  = -1
    IMAVT  = -1
    IMAPP  = -1
    IMATT  = -1
    IMAGZ  = -1
    IMWES  = -1
    IMWDR  = -1
    IMWVT  = -1
    IMWPP  = -1
    IMWTT  = -1
    IMWGZ  = -1
    QAES   = .FALSE.
    QADR   = .FALSE.
    QAVT   = .FALSE.
    QAPP   = .FALSE.
    QATT   = .FALSE.
    QAGZ   = .FALSE.
    QWES   = .FALSE.
    QWDR   = .FALSE.
    QWVT   = .FALSE.
    QWPP   = .FALSE.
    QWTT   = .FALSE.
    QWGZ   = .FALSE.

    !_____TROUVER LES INDEX DES ELEMENTS DU BLOC EN ALTITUDE
    DO IT = 1,NELMA
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMGZ)+burpElements_MARCON ) IMAGZ  = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMPP)+burpElements_MARCON ) IMAPP  = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMTT)+burpElements_MARCON ) IMATT  = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMES)+burpElements_MARCON ) IMAES  = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMDR)+burpElements_MARCON ) IMADR = IT
      IF(ELMALT(IT).EQ.burpElements_ELEMENT(burpElements_ELMVT)+burpElements_MARCON ) IMAVT = IT
    end DO
    IF(IMAPP.NE.-1  ) QAPP = .TRUE.
    IF(IMAGZ.NE.-1  ) QAGZ = .TRUE.
    IF(IMATT.NE.-1  ) QATT = .TRUE.
    IF(IMAES.NE.-1  ) QAES = .TRUE.
    IF(IMADR.NE.-1 )  QADR = .TRUE.
    IF(IMAVT.NE.-1 )  QAVT = .TRUE.

    DO IT = 1,NELMW
      IF(ELMWK(IT).EQ.burpElements_ELEMENT(burpElements_ELMGZ)+burpElements_MARCON ) IMWGZ  = IT
      IF(ELMWK(IT).EQ.burpElements_ELEMENT(burpElements_ELMPP)+burpElements_MARCON ) IMWPP  = IT
      IF(ELMWK(IT).EQ.burpElements_ELEMENT(burpElements_ELMTT)+burpElements_MARCON ) IMWTT  = IT
      IF(ELMWK(IT).EQ.burpElements_ELEMENT(burpElements_ELMES)+burpElements_MARCON ) IMWES  = IT
      IF(ELMWK(IT).EQ.burpElements_ELEMENT(burpElements_ELMDR)+burpElements_MARCON ) IMWDR = IT
      IF(ELMWK(IT).EQ.burpElements_ELEMENT(burpElements_ELMVT)+burpElements_MARCON ) IMWVT = IT
    end DO
    IF(IMWPP.NE.-1  ) QWPP = .TRUE.
    IF(IMWGZ.NE.-1  ) QWGZ = .TRUE.
    IF(IMWTT.NE.-1  ) QWTT = .TRUE.
    IF(IMWES.NE.-1  ) QWES = .TRUE.
    IF(IMWDR.NE.-1 )  QWDR = .TRUE.
    IF(IMWVT.NE.-1 )  QWVT = .TRUE.

    IF(QAPP .AND. QWPP) THEN
      CALL MVBITS(MARIALT(IMAPP),LEN,NSKIP,MARWK(IMWPP),NSKIP)
    ENDIF

    IF(QAGZ .AND. QWGZ) THEN
      CALL MVBITS(MARIALT(IMAGZ),LEN,NSKIP,MARWK(IMWGZ),NSKIP)
    ENDIF

    IF(QATT .AND. QWTT) THEN
      CALL MVBITS(MARIALT(IMATT),LEN,NSKIP,MARWK(IMWTT),NSKIP)
    ENDIF

    IF(QADR .AND. QWDR) THEN
      CALL MVBITS(MARIALT(IMADR),LEN,NSKIP,MARWK(IMWDR),NSKIP)
    ENDIF

    IF(QAVT .AND. QWVT) THEN
      CALL MVBITS(MARIALT(IMAVT),LEN,NSKIP,MARWK(IMWVT),NSKIP)
    ENDIF

    IF(QAES .AND. QWES) THEN
      CALL MVBITS(MARIALT(IMAES),LEN,NSKIP,MARWK(IMWES),NSKIP)
    ENDIF

  end subroutine msktrf

  !--------------------------------------------------------------------------
  ! rejcoa (private)
  !--------------------------------------------------------------------------
  subroutine rejcoa(OBS,RES,CHK,BFLAGS,LVRES,LL1,LL2,ISTN,             &
                    DLAT,DLON,NPAG,ISTAT,LSTTYP,STNID,                 &
                    IDTYP,ELMALT,MARIALT,NELMA,NVALDA,GFLGS,           &
                    DONIALT,NELDA,IDAPP,DATOMB,DATOMI,DSIGCHK,DSIGOBS, &
                    OBSERR,ESQ,NEXTRA,elmextra,xmsdata,DGRW,CITRES)
    !
    !:Purpose: LIST REJCOA ITEMS, SET REJECT FLAG
    !
    !AUTEUR -  C CHARETTE RPN  JAN 85
    !
    !REVISION 001 - C.CHARETTE, C.THIBEAULT OCT.86
    !               INDICATEURS DE REJETS DANS LE NOUVEAU DERIVATE
    !REVISION 002 - C CHARETTE  FEV 88
    !               APPEL A DSFUV SELON L'HEMISPHERE DE LA STATION
    !
    !REVISION 003 - C. THIBEAULT  MAI 91
    !               CONVERSION UNIX
    !
    !REVISION 004 - J. HALLE JANVIER 93
    !               DONNEES HUMSAT.
    !
    !REVISION 005 - J. HALLE DECEMBER 93
    !               DONNEES AMDARS/ACARS
    !
    !REVISION 006 - B. BRASNETT SEPT 06
    !               SAVE O-B, O-I (INTERPOLATED), SIGMA O AND SIGMA I
    !
    !OBJET  -
    !         FOR EACH ITEM REJECTED OR REACCEPTED COMPUTE FORCASTED VALUE
    !         FROM OBSERVATION AND RESIDUAL. PRINT LEVEL,STN ID, ITEM,
    !         LOCATION, OBSVD, FCST, ANALYSED VALUE FROM OACHK, AND
    !         ALL PERTINENT FLAGS.
    !         SET REJECT FLAG IN DATA FILE(tape4)
    !         PRINT ERROR MSG AND SET ERREUR FLAG IF LOCATIONS DO NOT
    !         MATCH DTW THE TWO FILES (tape2,tape3)
    use bitFlags_mod
    use burpElements_mod

    implicit none

    !Arguments:
    real(4), intent(inout) :: OBS(MAXLEV,sfcoa_ITEMS) ! OBSERVATIONS
    real(4), intent(in) :: RES(MAXLEV,sfcoa_ITEMS) ! RESIDUALS
    real(4), intent(in) :: CHK(MAXLEV,sfcoa_ITEMS) ! ANALYSED VALUE FROM OACHK
    integer, intent(in) :: BFLAGS(2,MAXLEV)  ! WORD CONTAINING FLAGS
    integer, intent(in) :: LVRES(MAXLEV)
    integer, intent(in) :: LL1 ! LOWEST LEVEL OF REPORT
    integer, intent(in) :: LL2 ! HIGHEST LEVEL OF REPORT
    integer, intent(in) :: ISTN
    real(4), intent(in) :: DLAT ! LATITUDE AS DECODED FROM RESIDUAL FILE
    real(4), intent(in) :: DLON ! LONGITUDE OF STATION
    integer, intent(inout) :: NPAG ! NUMBER OF LINES FOR PAGING OUTPUT (potentiellement intent(inout))
    integer, intent(out) :: ISTAT ! ERROR FLAG
    integer, intent(inout) :: LSTTYP(MAXIDTP,sfcoa_ITEMS,NLANL) ! TABLEAU DE NOMBRE DE REJETS PAR IDTYP
    character(len=9), intent(in) :: STNID ! NOM DE LA STATION
    integer, intent(inout) :: IDTYP ! IDTYP DE LA STATION (CONVENTION AO)
    integer, intent(in) :: NELMA ! NOMBRE D ELEMENTS MARQEURS
    integer, intent(in) :: NELDA
    integer, intent(in) :: NVALDA ! NOMBRE DE NIVEAUX (2 IEME DIMENSION DU TABLEAU)
    integer, intent(in) :: ELMALT(NELMA) ! LISTE DES ELEMENTS MARQUEURS
    integer, intent(inout) :: MARIALT(NELMA,NVALDA) ! TABLEAU DES MARQUEURS
    integer, intent(inout) :: GFLGS ! MARQUEURS GLOBAUX
    real,    intent(in) :: DONIALT(NELDA,NVALDA)
    integer, intent(in) :: IDAPP
    real(4), intent(out) :: DATOMB(sfcoa_ITEMS)
    real(4), intent(out) :: DATOMI(sfcoa_ITEMS)
    real(4), intent(out) :: DSIGCHK(sfcoa_ITEMS)
    real(4), intent(out) :: DSIGOBS(sfcoa_ITEMS)
    real(4), intent(in) :: OBSERR(MAXLEV,sfcoa_ITEMS) ! variance of observational error
    real(4), intent(in) :: ESQ(MAXLEV,sfcoa_ITEMS) ! variance of the analysis error at stations
    integer, intent(out) :: NEXTRA ! number of elements in extra data blocks
    integer, intent(out) :: elmextra(sfcoa_ITEMS) ! burp descriptors of elements in the extra data blocks
    real(4), intent(in) :: xmsdata
    real(4), intent(in) :: DGRW
    character(len=4), intent(in) :: CITRES(sfcoa_ITEMS)

    !Externals:
    external :: B40TOC

    !Constants:
    CHARACTER(len=3), parameter :: CITM(sfcoa_ITEMS) = (/ 'WND', 'WND', 'HGT', 'TMP', 'DPD' /)
    CHARACTER(len=8), parameter :: CIDTYP(MAXIDTP) = (/ 'LANDSND ', 'SHIPSND ', 'LANDPIB ', 'SHIPPIB ', 'LANDSFC ', &
                                                        'SHIPSFC ', 'SATTEMP ', 'SATWIND ', 'AIREP   ', 'ANLBOG  ', &
                                                        'REPBOG  ', 'FIXBUOY ', 'DRIBUOY ', 'DROPSND ', 'WSAT    ', &
                                                        'SUPRSFC ', 'AMSR    ', 'BATHY   ', 'AMD&ACR ', 'TRMM    ', &
                                                        'ATSR DAY', 'ATSRNITE', 'MCSSTDAY', 'MCSSTNIT', 'TESAC   ', &
                                                        'MODIS 4u', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', &
                                                        'UNUSED  ', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', &
                                                        'UNUSED  ', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', &
                                                        'UNUSED  ', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', 'UNUSED  ', &
                                                        'UNUSED  ', 'BAD FLAG'/)
    CHARACTER(len=4) :: CITCHK(sfcoa_ITEMS+13) = (/ 'UU  ', 'VV  ', 'GZ  ', 'TT  ', 'ES  ', 'PN  ', 'TS  ', &
                                                    'TM  ', 'SD  ', 'UV  ', 'DM  ', 'PR  ', 'HR  ', 'BIAS', &
                                                    'TD  ', 'TT2M', 'SSSA', 'YY  ' /)
    integer, parameter :: DESMKAN = 22192
    integer, parameter :: DESCPR  = 13021
    integer, parameter :: DESCDM  = 7001
    integer, parameter :: DESCHR  = 13215
    integer, parameter :: DESCSSS = 22064
    real,    parameter :: SCALEUV = 0.5148

    !Locals:
    INTEGER JTYP(sfcoa_ITEMS),LVBRP(MAXLEV)
    INTEGER IT, ITYP, LEV, LL, N
    INTEGER IDDO, ISPO, IDDF, ISPF, IDDC, ISPC
    INTEGER IMADR,IMAES,IMAGZ,IMATT,IMAVT
    INTEGER IMSDR,IMSDM,IMSPN,IMSSD,IMSTM,IMSTS,IMSTD,IMSUV,IMSVT
    INTEGER ITMUU, ITMVV, ITMGZ, ITMTT, ITMES, ITMPN, ITMTS
    INTEGER ITMTM, ITMSD, ITMUV, ITMDM, ITMHR, ITMBIAS, ITMTD, IMSSS
    INTEGER ITMTT2M, ITMSSSA
    INTEGER XFLAG, XFLAGV, XFLAGZ, XFLAGT, XFLAGH
    INTEGER ITMPR,IMSPR,IMANO,IMSHR
    REAL    SLON, UFCST, VFCST, UCHK, VCHK, FCSTIT, CHKIT
    real :: GRROT
    CHARACTER(len=3) :: CSHPUNC
    LOGICAL QREJITM,QHREACC,QOMITED,QVREJEC,QVREACC,QVTERP,QOBBOG
    LOGICAL QSHPUNC,QLEVMSG,BTEST
    LOGICAL QDIR,QES,QGZ,QTT,QVIT,QSTD,QSSSA
    LOGICAL QSDR,QSDM,QSPN,QSSD,QSTM,QSTS,QSUV,QSVT,QSPR,QANO,QSHR

    ITMUU = 1
    ITMVV = 2
    ITMGZ = 3
    ITMTT = 4
    ITMES = 5
    ITMPN = 6
    ITMTS = 7
    ITMTM = 8
    ITMSD = 9
    ITMUV = 10
    ITMDM = 11
    ITMPR = 12
    ITMHR = 13
    ITMBIAS = 14
    ITMTD = 15
    ITMTT2M = 16
    ITMSSSA = 17

    !_____JTYP(IT)INDEX TO FIND PROPER OBJ BOGUS FLAG BIT
    !
    !            U          V          Z          T          D
    JTYP(:) = (/ 14    ,    14    ,    11    ,    12    ,    13 /)

    ISTAT = 1
    IMADR = -1
    IMAES = -1
    IMAGZ = -1
    IMATT = -1
    IMAVT = -1
    IMSDR = -1
    IMSDM = -1
    IMSPN = -1
    IMSSD = -1
    IMSTM = -1
    IMSTS = -1
    IMSTD = -1
    IMSSS = -1
    IMSUV = -1
    IMSVT = -1
    IMSPR = -1
    IMANO = -1
    IMSHR = -1
    QGZ   = .FALSE.
    QTT   = .FALSE.
    QES   = .FALSE.
    QDIR  = .FALSE.
    QVIT  = .FALSE.
    QSDR  = .FALSE.
    QSDM  = .FALSE.
    QSPN  = .FALSE.
    QSSD  = .FALSE.
    QSTM  = .FALSE.
    QSTS  = .FALSE.
    QSTD  = .FALSE.
    QSSSA = .FALSE.
    QSUV  = .FALSE.
    QSVT  = .FALSE.
    QSPR  = .FALSE.
    QANO  = .FALSE.
    QSHR  = .FALSE.

    !_____FILL LVBRP WITH THE LEVELS PRESENT IN THE BURP RECORD
    IF (IDAPP .NE. -1) THEN
      DO N=1, NVALDA
        LVBRP(N) = NINT(DONIALT(IDAPP,N)*CONPP)
      end DO
    ENDIF

    DO N = 1,NELMA
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMGZ)  + burpElements_MARCON) IMAGZ = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMTT)  + burpElements_MARCON) IMATT = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMES)  + burpElements_MARCON) IMAES = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMDR)  + burpElements_MARCON) IMADR = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMVT)  + burpElements_MARCON) IMAVT = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMSDR) + burpElements_MARCON) IMSDR = N
      IF(ELMALT(N).EQ.descdm                                    + burpElements_MARCON) IMSDM = N
      IF(ELMALT(N).EQ.deschr                                    + burpElements_MARCON) IMSHR = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMPN)  + burpElements_MARCON) IMSPN = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMSD)  + burpElements_MARCON) IMSSD = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMTM)  + burpElements_MARCON) IMSTM = N
      IF(ELMALT(N).EQ.DESCPR                                    + burpElements_MARCON) IMSPR = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMTS)  + burpElements_MARCON) IMSTS = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMUV)  + burpElements_MARCON) IMSUV = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMSVT) + burpElements_MARCON) IMSVT = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMANO) + burpElements_MARCON) IMANO = N
      IF(ELMALT(N).EQ.burpElements_ELEMENT(burpElements_ELMTD)  + burpElements_MARCON) IMSTD = N
      IF(ELMALT(N).EQ.DESCSSS                                   + burpElements_MARCON) IMSSS = N
    end DO

    IF(IMAGZ.NE.-1 ) QGZ   = .TRUE.
    IF(IMATT.NE.-1 ) QTT   = .TRUE.
    IF(IMAES.NE.-1 ) QES   = .TRUE.
    IF(IMADR.NE.-1 ) QDIR  = .TRUE.
    IF(IMAVT.NE.-1 ) QVIT  = .TRUE.
    IF(IMSDR.NE.-1 ) QSDR  = .TRUE.
    IF(IMSDM.NE.-1 ) QSDM  = .TRUE.
    IF(IMSPN.NE.-1 ) QSPN  = .TRUE.
    IF(IMSSD.NE.-1 ) QSSD  = .TRUE.
    IF(IMSTM.NE.-1 ) QSTM  = .TRUE.
    IF(IMSTS.NE.-1 ) QSTS  = .TRUE.
    IF(IMSTD.NE.-1 ) QSTD  = .TRUE.
    IF(IMSSS.NE.-1 ) QSSSA = .TRUE.
    IF(IMSUV.NE.-1 ) QSUV  = .TRUE.
    IF(IMSVT.NE.-1 ) QSVT  = .TRUE.
    IF(IMSPR.NE.-1 ) QSPR  = .TRUE.
    IF(IMANO.NE.-1 ) QANO  = .TRUE.
    IF(IMSHR.NE.-1 ) QSHR  = .TRUE.

    CSHPUNC = '   '
    QSHPUNC = IAND(BFLAGS(1,LL1),BSHPUNC) .EQ. BSHPUNC
    IF(QSHPUNC .AND. (IDTYP.EQ.2 .OR. IDTYP.EQ.4                                      &
         .OR. IDTYP.EQ.6)) CSHPUNC='OFF'
    ITYP=IDTYP
    IF (ITYP .LT. 1 .OR. ITYP .GT. MAXIDTP-1) ITYP = MAXIDTP

    IF (DLAT .GE. -0.0001) THEN
      GRROT = DGRW
      SLON  = DLON
    ELSE
      GRROT = -DGRW + 180.
      SLON  = -DLON
    ENDIF

    LL = 0
    DO LEV=LL1,LL2
      QLEVMSG=.FALSE.
      IDTYP = IBITS(BFLAGS(1,LEV),0,6)
      XFLAGV=IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(ITEMV-2)),7),BOMITED)
      XFLAGZ=IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(ITEMZ-2)),7),BOMITED)
      XFLAGT=IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(ITEMT-2)),7),BOMITED)
      XFLAGH=IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(ITEMH-2)),7),BOMITED)
      QLEVMSG = BOMITED .EQ. XFLAGV .AND. &
           BOMITED .EQ. XFLAGZ .AND. &
           BOMITED .EQ. XFLAGT .AND. &
           BOMITED .EQ. XFLAGH

      IF(QLEVMSG) THEN
        !_________AUGMENTER L'INDEX DE BURP SI LE NIVEAU CORRESPOND
        !         A UN NIVEAU AVEC ELEMENT SUR LA LISTE NOIRE (OAALT)
        IF(IDAPP.NE.-1 .AND. LVRES(LEV).EQ.LVBRP(LL+1)) THEN
          IF( (QDIR .AND.BTEST(MARIALT(IMADR,LL+1),MEONOIR)) .OR. &
              (QVIT .AND.BTEST(MARIALT(IMAVT,LL+1),MEONOIR)) .OR. &
              (QGZ  .AND.BTEST(MARIALT(IMAGZ,LL+1),MEONOIR)) .OR. &
              (QTT  .AND.BTEST(MARIALT(IMATT,LL+1),MEONOIR)) .OR. &
              (QES  .AND.BTEST(MARIALT(IMAES,LL+1),MEONOIR)))   THEN
            LL = LL + 1
          ENDIF
        ENDIF
        cycle
      ELSE
        LL = LL + 1
      ENDIF

      DO IT=2,sfcoa_ITEMS
        XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BREJITM)
        QREJITM=BREJITM .EQ. XFLAG
        XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BVREACC)
        QVREACC=BVREACC .EQ. XFLAG
        XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BHREACC)
        QHREACC=BHREACC .EQ. XFLAG
        IF(QREJITM .OR. QHREACC .OR. QVREACC)THEN
          IF (QREJITM) LSTTYP(ITYP,IT,LEV) = LSTTYP(ITYP,IT,LEV) + 1
          NPAG = NPAG +1
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BVREJEC)
          QVREJEC=BVREJEC .EQ. XFLAG
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BVTERP)
          QVTERP=BVTERP .EQ. XFLAG
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BOMITED)
          QOMITED=BOMITED .EQ. XFLAG
          XFLAG = IAND(IBITS(BFLAGS(2,LEV),7*MAX(0,(IT-2)),7),BOBBOG)
          QOBBOG=BOBBOG .EQ. XFLAG

          !_________PRINT WINDS
          IF(CITRES(IT).EQ. CITCHK(ITMVV)) THEN

            !___________CALCULATE OBSVD WIND SPEED AND DIRECTION
            CALL DSFUV(IDDO,ISPO,OBS(LEV,ITEMU),OBS(LEV,ITEMV),SLON,GRROT)
            UFCST=OBS(LEV,ITEMU)-RES(LEV,ITEMU)
            VFCST=OBS(LEV,ITEMV)-RES(LEV,ITEMV)
            CALL DSFUV(IDDF,ISPF,UFCST,VFCST,SLON,GRROT)
            UCHK=CHK(LEV,ITEMU)+UFCST
            VCHK=CHK(LEV,ITEMV)+VFCST
            CALL DSFUV(IDDC,ISPC,UCHK,VCHK,SLON,GRROT)

            !___________PRINT WIND  REPORTS
            WRITE(6,603) ISTN,STNID,CIDTYP(ITYP),CSHPUNC,DLAT,DLON,            &
                 LVRES(LEV),CITM(IT),IDDO,ISPO,IDDF,ISPF,IDDC,ISPC,    &
                 QREJITM,QHREACC,QVREJEC,QVREACC,QVTERP,QOMITED,QOBBOG

            IF(QREJITM) THEN
              GFLGS =  IBSET(GFLGS,MGREJ)
              IF(QDIR .AND. QVIT ) THEN
                MARIALT(IMADR,LL) = IBSET(MARIALT(IMADR,LL),MEOREJ)
                MARIALT(IMAVT,LL) = IBSET(MARIALT(IMAVT,LL),MEOREJ)
              ENDIF
              IF(QSDR .AND. QSVT ) THEN
                MARIALT(IMSDR,LL) = IBSET(MARIALT(IMSDR,LL),MEOREJ)
                MARIALT(IMSVT,LL) = IBSET(MARIALT(IMSVT,LL),MEOREJ)
              ENDIF
            ENDIF
          ELSE
            !___________PRINT OTHER ITEMS
            FCSTIT=OBS(LEV,IT)-RES(LEV,IT)
            CHKIT=CHK(LEV,IT)+FCSTIT
            IF(CITRES(IT) .EQ. CITCHK(ITMPR)) THEN
              CHKIT= EXP(CHK(LEV,IT)+FCSTIT) - 1.0
              FCSTIT= EXP(OBS(LEV,IT)-RES(LEV,IT)) - 1.0
              OBS(LEV,IT) = EXP(OBS(LEV,IT)) - 1.0
            ENDIF

            IF(CITRES(IT) .EQ. CITCHK(ITMSSSA)) THEN
              WRITE(6,604) ISTN,STNID,CIDTYP(ITYP),CSHPUNC,DLAT,DLON,     &
                   LVRES(LEV),OBS(LEV,IT),FCSTIT,CHKIT,           &
                   QREJITM,QHREACC,QVREJEC,QVREACC,QVTERP,QOMITED
            ELSE
              WRITE(6,605) ISTN,STNID,CIDTYP(ITYP),CSHPUNC,DLAT,DLON,     &
                   LVRES(LEV),CITM(IT),OBS(LEV,IT),FCSTIT,CHKIT,  &
                   QREJITM,QHREACC,QVREJEC,QVREACC,QVTERP,QOMITED
            ENDIF

            IF(QREJITM) THEN
              GFLGS =  IBSET(GFLGS,MGREJ)
              IF(CITRES(IT) .EQ.CITCHK(ITMGZ)) THEN
                IF(QGZ ) THEN
                  MARIALT(IMAGZ,LL) = IBSET(MARIALT(IMAGZ,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ.CITCHK(ITMTT)) THEN
                IF(QTT ) THEN
                  MARIALT(IMATT,LL) = IBSET(MARIALT(IMATT,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMES)) THEN
                IF(QES ) THEN
                  MARIALT(IMAES,LL) = IBSET(MARIALT(IMAES,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMDM)) THEN
                IF(QSDM ) THEN
                  MARIALT(IMSDM,LL) = IBSET(MARIALT(IMSDM,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMPN)) THEN
                IF(QSPN ) THEN
                  MARIALT(IMSPN,LL) = IBSET(MARIALT(IMSPN,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMSD)) THEN
                IF(QSSD ) THEN
                  MARIALT(IMSSD,LL) = IBSET(MARIALT(IMSSD,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTM)) THEN
                IF(QSTM ) THEN
                  MARIALT(IMSTM,LL) = IBSET(MARIALT(IMSTM,LL),MEOREJ)
                ENDIF
                IF(QANO ) THEN
                  MARIALT(IMANO,LL) = IBSET(MARIALT(IMANO,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMBIAS)) THEN
                IF(QANO ) THEN
                  MARIALT(IMANO,LL) = IBSET(MARIALT(IMANO,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMSSSA)) THEN
                IF(QSSSA) THEN
                  MARIALT(IMSSS,LL) = IBSET(MARIALT(IMSSS,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTD)) THEN
                IF(QSTD ) THEN
                  MARIALT(IMSTD,LL) = IBSET(MARIALT(IMSTD,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMPR)) THEN
                IF(QSPR ) THEN
                  MARIALT(IMSPR,LL) = IBSET(MARIALT(IMSPR,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTS)) THEN
                IF(QSTS ) THEN
                  MARIALT(IMSTS,LL) = IBSET(MARIALT(IMSTS,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMTT2M)) THEN
                IF(QSTS ) THEN
                  MARIALT(IMSTS,LL) = IBSET(MARIALT(IMSTS,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMUV)) THEN
                IF(QSUV ) THEN
                  MARIALT(IMSUV,LL) = IBSET(MARIALT(IMSUV,LL),MEOREJ)
                ENDIF
              ENDIF
              IF(CITRES(IT) .EQ. CITCHK(ITMHR)) THEN
                IF(QSHR ) THEN
                  MARIALT(IMSHR,LL) = IBSET(MARIALT(IMSHR,LL),MEOREJ)
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      end DO
      NEXTRA = 0
      DO IT=1,sfcoa_ITEMS
        !_______convert knots (units of the oi) to m/s using scaleuv
        IF(CITRES(IT) .EQ. CITCHK(ITMUU)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 11215
          IF(QSDR .AND. QSVT ) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)*SCALEUV
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*SCALEUV
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*SCALEUV
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*SCALEUV
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          endif
        endif
        IF(CITRES(IT) .EQ. CITCHK(ITMVV)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 11216
          IF(QSDR .AND. QSVT ) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)*SCALEUV
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*SCALEUV
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*SCALEUV
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*SCALEUV
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          endif
        endif
        IF(CITRES(IT) .EQ. CITCHK(ITMPN)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 10051
          IF(QSPN ) THEN
            !___________convert millibars (units of the oi) to pascals (factor of 100)
            DATOMB(NEXTRA) = RES(LEV,IT)*100.
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*100.
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*100.
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*100.
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMTS)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12004
          IF (QSTS) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMB(NEXTRA) = XMSDATA
            DATOMI(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMTT2M)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12004
          IF (QSTS) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMB(NEXTRA) = XMSDATA
            DATOMI(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMES)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12192
          IF (QES) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMTD)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 12006
          IF (QSTD) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))
          ELSE
            DATOMB(NEXTRA) = XMSDATA
            DATOMI(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
        IF(CITRES(IT) .EQ. CITCHK(ITMPR)) THEN
          NEXTRA = NEXTRA + 1
          ELMEXTRA(NEXTRA) = 13021
          IF(QSPR ) THEN
            DATOMB(NEXTRA) = RES(LEV,IT)*10.
            DATOMI(NEXTRA) = (RES(LEV,IT) - CHK(LEV,IT))*10.
            DSIGCHK(NEXTRA) = SQRT(ESQ(LEV,IT))*10.
            DSIGOBS(NEXTRA) = SQRT(OBSERR(LEV,IT))*10.
          ELSE
            DATOMI(NEXTRA) = XMSDATA
            DATOMB(NEXTRA) = XMSDATA
            DSIGCHK(NEXTRA) = XMSDATA
            DSIGOBS(NEXTRA) = XMSDATA
          ENDIF
        ENDIF
      end DO
    end DO

603 FORMAT(I6,4X,A8,2X,A8,A3,F6.2,1X,F6.2,3X,I4,2X,A3,2X,I4,       &
         '/',I3,1X,I4,'/',I3,1X,I4,'/',I3,7(3X,L1))
604 FORMAT(I6,4X,A8,2X,A8,A3,F6.2,1X,F6.2,3X,I4,1X,'SSSA',2X,F8.2, &
         1X,F8.2,1X,F8.2,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1)
605 FORMAT(I6,4X,A8,2X,A8,A3,F6.2,1X,F6.2,3X,I4,2X,A3,2X,F8.2,     &
         1X,F8.2,1X,F8.2,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1,3X,L1)

  end subroutine rejcoa

  !--------------------------------------------------------------------------
  ! dsfuv (private)
  !--------------------------------------------------------------------------
  subroutine dsfuv(IDD,ISP,U,V,XLON,DGRW)
    !
    !:Purpose: WIND SPEED AND DIR FROM U,V
    !

    !Arguments:
    integer, intent(out) :: IDD ! OUTPUT OF DIRECTION FROM VECTOR U,V
    integer, intent(out) :: ISP !  OUTPUT OF SPEED FROM VECTOR U,V (KNOTS)
    real(4), intent(in) :: DGRW ! ORIENTATION-DE LA GRILLE P.S. (EAST OF GREENWHICH)
    real(4), intent(in) :: U    ! INPUT(VECTOR U)
    real(4), intent(in) :: V    ! INPUT(VECTOR V)
    real(4), intent(in) :: XLON ! LONGITUDE  -  WEST OF GREENWHICH

    !Constants:
    real(4), parameter :: TSX = 360.

    !Locals:
    REAL    DDD,DEG,RADIN,SPP

    !_____DIRECTION AND SPEED SET TO  999 AND 0  IF LESS THAN 3 KNOTS
    SPP=SQRT(U*U+V*V)
    IF(SPP.LT.3.) THEN
      IDD=999
      ISP=0
    ELSE
      RADIN = 180. / ACOS(-1.)
      DEG=RADIN*ATAN2(V,U)
      DDD = XLON +DGRW - DEG
      !_______CHECK IF DEG GREATER THAN 360 OR LESS THAN
      IF(DDD.GT.TSX) DDD=DDD-TSX
      IF(DDD.LE.0.0) DDD=DDD+TSX
      IDD=NINT(DDD)
      IF(IDD.EQ.0) IDD=360
      ISP=NINT(SPP)
    ENDIF

  end subroutine dsfuv

  !--------------------------------------------------------------------------
  ! sfcoa_oahor (private)
  !--------------------------------------------------------------------------
  subroutine sfcoa_oahor(covarianceStatistics, obrs, resisfc, analysisError, &
                         bgErrorStatistics, topography, schrad)
    !
    !:Purpose: OBJECTIVE ANALYSIS, HORIZONTAL O.I.
    !          TO PERFORM A HORIZONTAL ANALYSIS AT A GIVEN POINT THE NSTNEAR CLOSEST
    !          REPORTS TO THE POINT WILL INITIALLY BE SELECTED. OF THESE THE NSTUSED
    !          REPORTS THOUGHT TO BE MOST HIGHLY CORRELATED WITH THE UNKNOWN VALUE
    !          WILL ACTUALLY BE USED TO OBTAIN THE ESTIMATE.
    !
    !          TO PERFORM A HORIZONTAL ANALYSIS AT A GIVEN POINT THE NSTNEAR CLOSEST
    !          REPORTS TO THE POINT WILL INITIALLY BE SELECTED. OF THESE THE NSTUSED
    !          REPORTS THOUGHT TO BE MOST HIGHLY CORRELATED WITH THE UNKNOWN VALUE
    !          WILL ACTUALLY BE USED TO OBTAIN THE ESTIMATE.
    !
    !REVISION 001 - C.CHARETTE, H.MITCHELL, B.BRASNETT OCT 87
    !               INTRODUCTION DE NSTNSCH. POSSIBILITE DE COMPTER
    !               LES OBSERVATIONS D'UN TYPE DONNE EN SPECIFIANT
    !               DEF,COUNT, ET *C OAHOR,DOHOR,NSTNSCH
    !
    !REVISION 002 - C CHARETTE FEV 88
    !               MODIFICATIONS POUR ANALYSE GLOBALE
    !REVISION 003 - C.CHARETTE DEC 88
    !               APPEL A NRDCOV ET A DOHOR
    !
    !REVISION 004 - M. VALIN  C. THIBEAULT  MAR 90
    !               AJOUTER LE CODE MULTITASKING
    !
    !REVISION 005 - C. THIBEAULT  MAI 91
    !               CONVERTION AUX FICHIERS STANDARDS 1989
    !
    !REVISION 006 - J. HALLE  MAI 92
    !               CONVERSION AU NEC.
    !
    !REVISION 007 - C. CHARETTE M. VALIN FEV 93
    !               MULTITASKING SUR LA SX. REMPLACER LE FORMAT
    !               DES FICHIERS DE TRAVAIL DE SEQ FTN A TYPE WA
    !
    implicit none

    !Arguments:
    character(len=*), intent(in) :: resisfc              ! FICHIER DE RESIDUS (ENTREE)
    character(len=*), intent(in) :: covarianceStatistics ! COVARIANCE STATISTICS
    character(len=*), intent(in) :: obrs                 ! RESIDUAL FILE
    character(len=*), intent(in) :: analysisError        ! FICHIER D'ERREUR D'ANALYSE
    character(len=*), intent(in) :: bgErrorStatistics    ! BACKGROUND ERROR FACTOR
    character(len=*), intent(in) :: topography           ! TOPOGRAPHY FIELD (METRES)
    real,             intent(in) :: schrad               ! USER SPECIFIED SEARCH RADIUS

    !Constants:
    integer, parameter :: IUCOV  = 2 ! MIXED INTERFACE FILE  (DA)
    integer, parameter :: IURESF = 69 ! RESIDUAL FLDS
    integer, parameter :: IUESQF = 70
    integer, parameter :: NPACK  = -32
    integer, parameter :: OABUFSZ = 64*1024
    integer, parameter :: NCPU = 1
    character(len=4), parameter :: NMEMOD(2) = (/'FD' , 'FH'/)

    !External:
    integer, external :: fretour

    !Locals:
    INTEGER DATYP,DLTF,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC,DIM
    integer, allocatable :: MINPOS(:),ICOORD(:)
    real,    allocatable :: EMOD(:),WRK(:,:),AP(:),CF(:),CP(:),LV(:),TOPO(:)
    real,    allocatable :: RES(:),COVS(:),VCOVS(:),RDATA(:),OBSERR(:),RSCALE(:)
    integer, allocatable :: INMAJR(:),INMINR(:,:,:),IRESID(:,:)
    integer, allocatable :: IBFLGS(:)
    INTEGER DATE,DEET,IG1,IG2,IG3,IG4,IHEM
    INTEGER IP1,IP2,IP3,IREC,IURESD,J,LENGTH
    INTEGER N,NI,NJ,NK,NPAS,NREPTOT,NLRES
    INTEGER ISTAMP2,ISTAT,ITEM,NLANL2
    INTEGER NCP,NMIN,NW1,NW2,NW3,NW4,IUTOPO,IREC_MF,IREC_ME
    INTEGER NLBAND,NSYMTX,IER,IUFAC,NRECTOPO
    INTEGER IJMAJ0,IWORD2,IWORD3,TSKAR(3,8)
    INTEGER IUNITM(sfcoa_ITEMS),IUNESQ(sfcoa_ITEMS)
    integer :: NSCOO,NSMAJ,NSRES,NSCHK,ISCHK,ISCOO,ISMAJ,ISRES,NSEMOD,ISEMOD
    integer :: NITANL,NITRES,LVANL(MAXLEV),LVRES(MAXLEV),ITANL(sfcoa_ITEMS),ITRES(sfcoa_ITEMS)
    integer :: ICUTOFF,ISTAMP,ISMIN,NSMIN,ISOBS,NSOBS,ISVER,NSVER,NFHRS
    integer :: IG1MIN,IG2MIN,IG3MIN,IG4MIN
    integer :: IDUMMY(1)
    real    :: RDUMMY(1)
    REAL    DGRW
    LOGICAL QPRNT
    INTEGER IFPTR,IWPTR
    real BUFF(OABUFSZ,2,sfcoa_ITEMS)
    CHARACTER(len=12) :: CETIK,CETIKET
    CHARACTER(len=1)  :: CGRTP,CTYPV,CGRTMIN
    CHARACTER(len=4)  :: CNOMV,CITANL(sfcoa_ITEMS),CITRES(sfcoa_ITEMS)

    !     TASK COMMON, SHARED ONLY WITHIN ONE TASK INVOCATION,
    !     DIFFERENT TASKS DO NOT SHARE THIS BLOCK.
    !     CONTIENT LA LISTE DES VOISINS ET LES DISTANCES
    !
    !     * DX-DY  DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    !     * GMS    FACTEUR D'ECHELLE
    !     * LIST   LISTE DES VOISINS
    !     * NSTX   NOMBRE DE VOISINS
    !     * X-Y    POSITION D'UN VOISIN
    !
    integer :: LIST(MAXNEIG), NSTX
    real :: DX(MAXNEIG), DY(MAXNEIG), GMS(MAXNEIG)
    real :: X(MAXNEIG), Y(MAXNEIG), DELEV(MAXNEIG), ELEV(MAXNEIG)

    IUNITM(1)= 0
    IUNITM(2)= 0
    IUNITM(3)= 0
    IUNITM(4)= 0
    IUNITM(5)= 0
    IUNESQ(1)= 0
    IUNESQ(2)= 0
    IUNESQ(3)= 0
    IUNESQ(4)= 0
    IUNESQ(5)= 0

    IFPTR = 1
    IWPTR = 0

    OPEN(UNIT=IUCOV,FILE=covarianceStatistics,ACCESS='SEQUENTIAL', &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    OPEN(UNIT=IURESF,FILE=resisfc,ACCESS='SEQUENTIAL', &
         STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)
    OPEN(UNIT=IUESQF,FILE=analysisError,ACCESS='SEQUENTIAL', &
         STATUS='NEW',FORM='UNFORMATTED',IOSTAT=IER)

    IURESD = 0
    IER = FNOM(IURESD,obrs,'RND+R/O',0)
    if (trim(bgErrorStatistics) /= 'undefined' ) then
      IUFAC = 0
      IER = FNOM(IUFAC,bgErrorStatistics ,'RND'    ,0)
      IER = FSTOUV(IUFAC,'RND')
    else
      IUFAC = -1
    end if
    if (trim(topography) /= 'undefined' ) then
      IUTOPO = 0
      IER = FNOM(IUTOPO,topography,'RND',0)
      IER = FSTOUV(IUTOPO,'RND')
      NRECTOPO = IER
    else
      IUTOPO = -1
      NRECTOPO = -1
    end if

    IER = FNOM(IUNITM(1),'xxxx001','RND',0)
    IER = FNOM(IUNITM(2),'xxxx002','RND',0)
    IER = FNOM(IUNITM(3),'xxxx003','RND',0)
    IER = FNOM(IUNITM(4),'xxxx004','RND',0)
    IER = FNOM(IUNITM(5),'xxxx005','RND',0)
    IER = FNOM(IUNESQ(1),'xxxx011','RND',0)
    IER = FNOM(IUNESQ(2),'xxxx012','RND',0)
    IER = FNOM(IUNESQ(3),'xxxx013','RND',0)
    IER = FNOM(IUNESQ(4),'xxxx014','RND',0)
    IER = FNOM(IUNESQ(5),'xxxx015','RND',0)

    !_____OPEN FAC AND TOPOGRAPHICAL FILES

    !_____READ OALABEL
    CALL OPENDA(IURESD)
    CALL READLBL(IURESD,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES, &
                 DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,        &
                 ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD,  &
                 LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

    allocate(LV(N1MIN*N2MIN))
    allocate(MINPOS(N1MIN*N2MIN))

    !-----OUVRIR LES FICHIERS DE TRAVAIL
    DO ITEM = 1,sfcoa_ITEMS
      CALL WAOPEN(IUNITM(ITEM))
      CALL WAOPEN(IUNESQ(ITEM))
    end DO

    !_____READ COVARIANCES
    REWIND IUCOV
    READ(IUCOV)NLANL2,NLBAND,ISTAMP2
    WRITE(6,*)' OAHOR-NLANL2-NLBAND-ISTAMP2 ',NLANL2,NLBAND,ISTAMP2

    QPRNT  = .FALSE.
    NSYMTX = NLRES*(NLRES + 1)/2
    allocate(CF(NLRES*NLBAND*sfcoa_ITEMS))
    allocate(AP(NSYMTX*NLBAND*ITEMS4))
    allocate(CP(NLRES*NLRES*NLBAND*ITEMS2))

    !_____READ COVARIANCE TABLES
    CALL NRDCOV(IDUMMY, IDUMMY, .FALSE., CF,     .TRUE.,  &
                RDUMMY,         .FALSE., AP,     .TRUE.,  &
                CP,             .TRUE.,  RDUMMY, .FALSE., &
                RDUMMY,         .FALSE., LVRES,   NLRES,  &
                NLBAND, 1,      QPRNT,   IUCOV,   ISTAT)

    !_____READ COORDINATE TABLES, RESIDUALS
    IF(NREPTOT .NE. 0) THEN
      allocate(ICOORD(NSCOO*512))
      allocate(IRESID(12,NSRES*512/12))
    ENDIF

    allocate(INMAJR(NSMAJ*512))
    allocate(INMINR(3,3,NSMIN*512/9))

    CALL READDA(IURESD,INMAJR,NSMAJ,ISMAJ)
    CALL CHECDA(IURESD)                    ! MAJOR NODES

    CALL READDA(IURESD,INMINR,NSMIN,ISMIN)
    CALL CHECDA(IURESD)                    ! MINOR NODES

    IF (NREPTOT .NE. 0) THEN
      ICOORD(1) = 99999
    ENDIF

    LENGTH = N1MIN * N2MIN
    allocate(EMOD(LENGTH*2))
    allocate(TOPO(LENGTH))

    if (IUTOPO >= 0) then
      IREC_ME = FSTINF(IUTOPO,NI,NJ,NK,-1,' ',-1,-1,-1,' ','ME')
      IREC_MF = FSTINF(IUTOPO,NI,NJ,NK,-1,' ',-1,-1,-1,' ','MF')
      IF (irec_me .lt. 0 .and. irec_mf .lt. 0) THEN
        WRITE(6,670)
670     FORMAT(' FIELD MF ABSENT FROM IMTOPO FILE')
        TOPO(:) = -1000.0
      ELSE
        if (irec_mf .lt. 0) irec_mf = irec_me
        IER = FSTPRM(IREC_MF,DATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1, &
                     IP2,IP3,CTYPV,CNOMV,CETIK,CGRTP,IG1,IG2,IG3,IG4, &
                     SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        DIM = NI*NJ
        allocate(WRK(NI,NJ))
        !        now that ME comes from model, date of validity is computed from
        !        date of origin, deet and npas
        !        IREC = FSTLIR(WRK,IUTOPO,NI,NJ,NK,-1,CETIK,IP1,
        IREC = FSTLIR(WRK,IUTOPO,NI,NJ,NK,DATE,CETIK,IP1,IP2,IP3,CTYPV,CNOMV)
        CALL INTOPO(TOPO,LENGTH,WRK,NI,NJ,INMINR,CGRTP, &
                    IG1,IG2,IG3,IG4,IUTOPO,N1MIN,DIM)
        deallocate(WRK)
      end IF
      ier = fstfrm(IUTOPO)
      ier = fclos(IUTOPO)
    else
      WRITE(6,*) 'oahor: No topography field was provided'
      TOPO(:) = -1000.0
    end if

    !_____INITIALISER LES FACTEURS A 1
    EMOD(:) = 1.0

    !_____BOUCLE SUR LE NOMBRE DE FACTEURS (2)
    if (IUFAC >= 0) then
      DO N=1,2
        IREC = FSTINF(IUFAC,NI,NJ,NK,-1,' ',-1,-1,-1,' ',NMEMOD(N))
        IF (IREC .LT. 0) THEN     ! FACTEUR ABSENT
          WRITE(6,630) NMEMOD(N)
          WRITE(6,640) NMEMOD(N)
          cycle
        ENDIF

        IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,NBITS,DATYP,IP1,IP2,  &
                     IP3,CTYPV,CNOMV,CETIK,CGRTP,IG1,IG2,IG3,IG4,       &
                     SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        IF (CGRTMIN.NE.CGRTP .OR. IG1MIN.NE.IG1 .OR. IG2MIN.NE.IG2 .OR. &
             IG3MIN.NE.IG3.OR.IG4MIN.NE.IG4) THEN ! GRILLE NON COMPATIBLE
          WRITE(6,650) NMEMOD(N)
          WRITE(6,640) NMEMOD(N)
          cycle
        ELSE     ! COMPATIBLE
          WRITE(6,660) NMEMOD(N)
          DIM = NI*NJ
          allocate(WRK(NI,NJ))
          IREC = FSTLIR(WRK,IUFAC,NI,NJ,NK,-1,CETIK,IP1,IP2,IP3,CTYPV,CNOMV)
          J = 1 + (N-1) * LENGTH
          IF (NREPTOT .GT. 0) THEN
            CALL INTEMOD(EMOD(J),LENGTH,WRK,NI,NJ,INMAJR, &
                         ICOORD,CGRTP,IG1,IG2,IG3,IG4,IUFAC)
          ENDIF
          deallocate(WRK)
        ENDIF
      end DO
      IER = FSTFRM(IUFAC)
      IER = fclos(iufac)
    else
      DO N=1,2
        WRITE(6,630) NMEMOD(N)
        WRITE(6,640) NMEMOD(N)
      end DO
    end if


30  NMIN = 0
    IF (NREPTOT .EQ. 0) THEN
      allocate(RES(NLANL*N1MIN*N2MIN))
      CALL INIT0(LV,INMAJR,INMINR,AP,CP,MINPOS,IURESF,N1MIN, &
                 N2MIN,CITANL,LVANL,NLANL,NLRES,NLBAND,NMIN, &
                 EMOD,IUNESQ)

      RES(1:NLANL*N1MIN*N2MIN) = 0.
      CALL ECRRES(RES,LV,MINPOS,IUESQF,N1MIN,N2MIN,LVANL,NLANL, &
                  CITANL,ISTAMP,'E',IUNESQ,IFPTR,IWPTR,OABUFSZ,BUFF)
      WRITE(*,620)
      GO TO 80
    ENDIF

    CALL READDA(IURESD,ICOORD,NSCOO,ISCOO)
    CALL CHECDA(IURESD)                    ! STATION COORDINATES

    CALL READDA(IURESD,IRESID,NSRES,ISRES)
    CALL CHECDA(IURESD)                    ! RESIDUALS

    NW1 = NLRES*NLRES*8
    NW2 = MAXNEIG*NLRES*3
    NW3 = MAXNEIG*NLRES*sfcoa_ITEMS
    NW4 = MAXNEIG*NLRES*2
    allocate(VCOVS(NW1*NCPU))
    allocate(COVS(NW2*NCPU))
    allocate(RDATA(NW3*NCPU))
    allocate(IBFLGS(NW4*NCPU))
    allocate(OBSERR(NW3*NCPU))
    allocate(RSCALE(NW3*NCPU))

    TSKAR(1,1) = 3
    TSKAR(1,2) = 3
    TSKAR(1,3) = 3
    TSKAR(1,4) = 3
    TSKAR(3,1) = 1
    TSKAR(3,2) = 2
    TSKAR(3,3) = 3
    TSKAR(3,4) = 4

    !_____PERFORMS THE ANALYSIS AT ALL GRID-POINTS
    DO IHEM  = 2 , 3               ! NORTH AND SOUTH HEMISPHERE
      IJMAJ0 = 0
      DO NCP=2,NCPU
        IWORD3 = NCP
        TSKAR(2,NCP) = IWORD2
      end DO

      CALL DOHOR(ICOORD,INMAJR,INMINR,IRESID,NSRES,NLRES,               &
                 LVRES,LVANL,NLANL,CITANL,LIMLVHU,NREPTOT,NLBAND,       &
                 CF,CP,AP,IHEM,COVS,RDATA,IBFLGS,OBSERR,RSCALE,         &
                 MINPOS,NMIN,N1MIN,N2MIN,DGRW,EMOD,SCHRAD,TOPO,         &
                 CGRTMIN,IJMAJ0,IUNITM,IUNESQ,IFPTR,IWPTR,OABUFSZ,BUFF, &
                 NSTX,LIST,X,Y,DX,DY,GMS,DELEV,ELEV)
    end DO

    CALL CLOSDA(IURESD)
    deallocate(CF)
    deallocate(CP)
    deallocate(AP)
    allocate(RES(NLANL*N1MIN*N2MIN))

    CALL ECRRES(RES,LV,MINPOS,IURESF,N1MIN,N2MIN,LVANL, &
                NLANL,CITANL,ISTAMP,'R',IUNITM,         &
                IFPTR,IWPTR,OABUFSZ,BUFF)

    CALL ECRRES(RES,LV,MINPOS,IUESQF,N1MIN,N2MIN,LVANL, &
                NLANL,CITANL,ISTAMP,'E',IUNESQ,         &
                IFPTR,IWPTR,OABUFSZ,BUFF)
80  CONTINUE

    deallocate(RES)

    CLOSE(IUCOV)
    CLOSE(IURESF)
    CLOSE(IUESQF)

    DO ITEM=1,sfcoa_ITEMS
      CALL WACLOS(IUNITM(ITEM))
      CALL WACLOS(IUNESQ(ITEM))
    end DO

    IER = FRETOUR('xxxx001')
    IER = FRETOUR('xxxx002')
    IER = FRETOUR('xxxx003')
    IER = FRETOUR('xxxx004')
    IER = FRETOUR('xxxx005')
    IER = FRETOUR('xxxx011')
    IER = FRETOUR('xxxx012')
    IER = FRETOUR('xxxx013')
    IER = FRETOUR('xxxx014')
    IER = FRETOUR('xxxx015')

620 FORMAT (/////' NO REPORTS     NO REJECTS')
630 FORMAT('0','FACTEUR D AMPLIFICATION ',A4,' N EST PAS SUR LE ','FICHIER')
640 FORMAT(' FACTEUR ',A4,' = 1')
650 FORMAT(' LA GRILLE DU FACTEUR D AMPLIFICATION ',A4,' N EST ',                     &
           'PAS COMPATIBLE AVEC CELLE DU LABEL')
660 FORMAT(' FACTEUR D AMPLIFICATION ',A4,' LU DU FICHIER')

  end subroutine sfcoa_oahor

  !--------------------------------------------------------------------------
  ! intopo (private)
  !--------------------------------------------------------------------------
  subroutine intopo(ELEV,N,FLD,NI,NJ,BMIN,          &
                    CGRTP,IG1,IG2,IG3,IG4,IUTOPO,N1MIN, &
                    TOT)
    !
    !:Purpose: TO PUT THE GRIDDED TOPOGRAPHY HEIGHTS IN THE CORRECT ORDER
    !          TO BE USED IN DOHOR (AND INTERPOLATE THE TOPOGRAPHY FIELD
    !          IF NECESSARY)
    !
    !AUTHOR   - B. BRASNETT  MARCH 1997
    !
    !LAYOUT OF NOEMAJ
    !
    ! NOEMAJ(1,1,1,1)   (LATITUDE+90.) * 10000.
    ! NOEMAJ(1,1,1,2)   LONGITUDE * 10000.
    ! NOEMAJ(1,1,1,3)   FLAG FOR X AND Y (BITS 0,1,2,3)
    !
    ! NOEMAJ(1,1,2,1)   LNKN2
    ! NOEMAJ(1,1,2,2)   LNKN1
    ! NOEMAJ(1,1,2,3)   X COORD * 10. + 500000.
    !
    ! NOEMAJ(1,1,3,1)   LNKS2
    ! NOEMAJ(1,1,3,2)   LNKS1
    ! NOEMAJ(1,1,3,3)   Y COORD * 10. + 500000.
    !
    ! LAYOUT OF (NOEMIN(N,M,1),N=1,3, M=1,3)
    !
    ! NOEMIN(1,1,1)   NODE NUMBER
    ! NOEMIN(1,2,1)   (LATITUDE+90.) * 10000.
    ! NOEMIN(1,3,1)   LONGITUDE * 10000.
    !
    ! NOEMIN(2,1,1)   LNKN2
    ! NOEMIN(2,2,1)   YN COORD * 10. + 500000.
    ! NOEMIN(2,3,1)   XN COORD * 10. + 500000.
    !
    ! NOEMIN(3,1,1)   LNKS2
    ! NOEMIN(3,2,1)   YS COORD * 10. + 500000.
    ! NOEMIN(3,3,1)   XS COORD * 10. + 500000.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IG1 ! DESCRIPTORS FOR INPUT GRID
    integer, intent(in) :: IG2 ! DESCRIPTORS FOR INPUT GRID
    integer, intent(in) :: IG3 ! DESCRIPTORS FOR INPUT GRID
    integer, intent(in) :: IG4 ! DESCRIPTORS FOR INPUT GRID
    integer, intent(in) :: IUTOPO ! UNIT NUMBER OF INPUT FILE (TOPO)
    integer, intent(in) :: N ! NUMBER OF TARGET POINTS
    integer, intent(in) :: NI ! DIMENSION OF INPUT GRID
    integer, intent(in) :: NJ ! DIMENSION OF INPUT GRID
    integer, intent(in) :: TOT ! NI*NJ
    integer, intent(in) :: N1MIN ! FIRST DIMENSION OF MINOR GRID
    integer, intent(in) :: BMIN(:,:,:) ! DESCRIPTION OF MINOR GRID
    real,    intent(in) :: FLD(TOT) ! TOPOGRAPHICAL FIELD ON INPUT GRID
    real,    intent(out) :: ELEV(N) ! TOPOGRAPHICAL FIELD (CLIMATOLOGY) INTERPOLATED TO THE TARGET POINTS
    character(len=1), intent(in) :: CGRTP ! STANDARD FILES GRID TYPE FOR INPUT (TOPO) GRID

    !Externals:
    integer, external :: ezqkdef,ezsetopt,gdllsval

    !Locals:
    INTEGER I,LAT,LON,IFACTR,GDGEM,IER
    real, allocatable :: XLAT(:),XLON(:)

    IF (N1MIN.EQ.TOT) THEN
      WRITE(6,600)
600   FORMAT(' NO INTERPOLATION OF TOPOGRAPHY NECESSARY.')
      DO I=1,TOT
        IFACTR = 0
        IF (CGRTP .EQ. 'G') IFACTR = TOT - (2*((I-1)/NI) + 1)*NI
        ELEV(I) = FLD(I + IG2*IFACTR)
      end DO
      RETURN
    ENDIF

    IF (N .GT. 0) THEN
      allocate(XLAT(N))
      allocate(XLON(N))
    ENDIF

    DO I=1,N
      LAT = BMIN(1,2,I)
      LON = BMIN(1,3,I)
      XLAT(I) = 0.0001*LAT - 90.
      XLON(I) = 0.0001*LON
    end DO

    !_____DEFINE INPUT GRID
    GDGEM = EZQKDEF(NI,NJ,CGRTP,IG1,IG2,IG3,IG4,IUTOPO)
    IER = EZSETOPT('INTERP_DEGREE','LINEAR')
    IF (N .GT. 0) THEN
      IER = GDLLSVAL(GDGEM,ELEV,FLD,XLAT,XLON,N)
      deallocate(XLAT)
      deallocate(XLON)
    ENDIF

  end subroutine intopo

  !--------------------------------------------------------------------------
  ! init0 (private)
  !--------------------------------------------------------------------------
  subroutine init0(RESLV,BMAJ,BMIN,TABL,ZTTD,MINPOS,IURESF,        &
                   N1MIN,N2MIN,CITANL, &
                   LVANL,NLANL,NLRES,NLBAND,NMIN,   &
                   EMOD,IUNESQ)
    !
    !:Purpose: ECRIT DES CHAMPS DE RESIDUS DE ZERO
    !          MET LES RESIDUS DE CHAQUE VARIABLE A ANALYSER A ZERO
    !          ET LES ECRIT SUR LE FICHIER.
    !
    !AUTEUR   - C THIBEAULT  RPN OCT 84
    !
    !REVISION 001 - C. CHARETTE, C. CHOUINARD, H. MITCHELL JAN. 87
    !               AJOUTER QUELQUES PARAMETRES POUR RENDRE
    !               PLUS FLEXIBLE LA S/R.
    !
    !REVISION 002 - C. CHARETTE, C. THIBEAULT  JAN 90
    !
    !REVISION 003 - C. THIBEAULT  MAI 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    !
    !NOTE     - APPELEE PAR OAHOR LORSQU'IL N'Y A AUCUNE DE DONNEE
    !           A ANALYSER
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IURESF ! NO. D'UNITE
    integer, intent(in) :: N1MIN ! PREMIERE DIMENSION DE LA GRILLE MINEURE
    integer, intent(in) :: N2MIN ! DEUXIEME DIMENSION DE LA GRILLE MINEURE
    integer, intent(in) :: NLANL !
    integer, intent(in) :: NLRES ! NOMBRE DE NIVEAUX DE RESIDUS
    integer, intent(in) :: NLBAND ! NOMBRE DE BANDES
    integer, intent(inout) :: NMIN ! COMPTEUR
    integer, intent(in) :: BMAJ(NMAJ,NMAJ,3,3) ! GRILLE MAJEURE
    integer, intent(in) :: BMIN(:,:,:) ! GRILLE MINEURE
    integer, intent(in) :: LVANL(NLANL) ! LISTE DES NIVEAUX D'ANALYSE
    integer, intent(out) :: MINPOS(:) ! LISTE DES POINTS DE LA GRILLE MINEURE DANS L'ORDRE ANALYSE
    integer, intent(in) :: IUNESQ(sfcoa_ITEMS) !
    real,    intent(in) :: EMOD(N1MIN*N2MIN,2) ! FACTEUR D'AMPLIFICATION DE L'ERREUR DE PREVISION
    real,    intent(out) :: RESLV(N1MIN*N2MIN) ! TABLEAU DE RESIDUS
    real,    intent(in) :: TABL(NLRES*(NLRES+1)/2,NLBAND,4) ! TABLEAUX DE STATISTIQUES AUTO-COV
    real,    intent(in) :: ZTTD(NLRES,NLRES,NLBAND,2) ! COV-CROISEES
    character(len=4), intent(in) :: CITANL(sfcoa_ITEMS) ! LISTE DES ITEMS

    !Contants:
    integer, parameter :: NPACK = -32

    !Locals:
    INTEGER N,IHEM,IMAJ,IT,JMAJ,LAT,LAT1,LAT2,LINK0,LV
    REAL    FACTOR,XLAT,XLATT
    REAL    C(sfcoa_ITEMS,sfcoa_ITEMS,MAXLEV), ESQ(MAXLEV,sfcoa_ITEMS)

    DO IHEM=2,3
      XLATT = 99999.

      !_______ERREURS D'ANALYSE
      !       LOOP OVER MAJOR NODES
      DO IMAJ = 1,NMAJ
        DO JMAJ = 1,NMAJ
          !_________GET POINTER TO ASSOCIATED MINOR NODE.
          LINK0 = BMAJ(IMAJ,JMAJ,IHEM,1)

          !_________THE END OF THE LINKED LIST HAS BEEN REACHED WHEN LINK0=0.
40        IF(LINK0.EQ.0) cycle

          !_________EXTRAIRE LAT, NIVEAUX, ETC..
          LAT = BMIN(1,2,LINK0)
          XLAT = .0001*LAT - 90.

          !_________SET C FOR THIS DATA POINT.
          IF (XLAT .NE. XLATT) THEN
            CALL LATID (FACTOR,LAT1,LAT2,XLAT,NLBAND)
          ENDIF
          CALL SETMVMX(C,TABL,ZTTD,FACTOR,LAT1,LAT2,sfcoa_ITEMS,   &
                       ITEMS4,NLBAND,NLRES,NLRES*(NLRES+1)/2,XLAT, &
                       EMOD(LINK0,1),EMOD(LINK0,2),CITANL)
          XLATT = XLAT

          DO IT=1,sfcoa_ITEMS
            DO LV=1,NLANL
              ESQ(LV,IT) = C(IT,IT,LV)
            end DO

            WRITE(IUNESQ(IT)) (ESQ(LV,IT),LV=1,NLANL)
          end DO
          NMIN = NMIN + 1
          MINPOS(NMIN) = LINK0
          LINK0 = BMIN(IHEM,1,LINK0)
          GO TO 40
        end DO
      end DO
    end DO

    !_____WRITE OUT RESIDUALS
    DO N=1,N1MIN*N2MIN
      RESLV(N) = 0.
    end DO

    DO IT=1,sfcoa_ITEMS
      IF(CITANL(IT) .EQ. 'YY') cycle
      DO LV=1,NLANL   ! BOUCLE SUR LES NIVEAUX (NLANL)
        WRITE(IURESF) CITANL(IT),LVANL(LV)
        WRITE(IURESF) RESLV
      end DO
    end DO

  end subroutine init0

  !--------------------------------------------------------------------------
  ! dohor (private)
  !--------------------------------------------------------------------------
  subroutine dohor(BCORD,BMAJ,BMIN,BRES,NSRES,NLRES,LVRES,LVANL,NLANL,    &
                   CITANL,LIMLVHU,NREP,NLBAND,B,ZTTD,TABL,IHEM,           &
                   COVS,RDATA,BFLGS,RANVAR,RSCALE,MINPOS,                 &
                   NMIN,N1MIN,N2MIN,DGRW,EMOD,SCHRAD,TOPO,                &
                   CGRTMIN,IJMAJ0,IUNITM,IUNESQ,IFPTR,IWPTR,OABUFSZ,BUFF, &
                   NSTX,LIST,X,Y,DX,DY,GMS,DELEV,ELEV)
    !
    !:Purpose: ANALYSE HORIZONTALE DES RESIDUS SUR LA GRILLE DE TRAVAIL
    !
    !AUTEUR   - M. VALIN  DEC 84
    !
    !REVISION 001 - B. BRASNETT,C.CHARETTE OCT.86
    !               FONCTION VARIABLE POUR LE PNM
    !
    !REVISION 002 - B.BRASNETT, C.CHARETTE, H.MITCHELL OCT. 87. NOUVEAU
    !               STNSCH. CAN DISPLAY OBSERVATION COUNT FOR A GIVEN IDTYP
    !
    !REVISION 003 - C.CHARTTE, H.MITCHELL OCT. 87
    !               DEUX APPELS A NSTNSCH - EXCLURE UN IDTYP (IDTYPX)
    !
    !REVISION 004 - C CHARETTE  FEV 88
    !               CHANGER APPEL A 'STNGTHR' ET A 'SETMVMX'
    !
    !REVISION 005 - C.CHARETTE B.BRASNETT DEC 88
    !               CHANGEMENT DE NOM DES VARIABLES ASSOCIEES AUX
    !               STATISTIQUES. CHANGEMENT DE LA DEFINITION DE 'CONB'
    !               A CAUSE DES NOUVELLES FONCTIONS.(PNM)
    !
    !REVISION 006 - M. VALIN  C. THIBEAULT  MAR 90
    !               AJOUTER LE CODE MULTITASKING
    !
    !REVISION 007 - C CHARETTE  AVR 90
    !               FACTEUR D AMPLIFICATION DES ERREURS
    !
    !REVISION 008 - C. THIBEAULT  MAI 91
    !               CONVERSION UNIX
    !
    !REVISION 009 - J. HALLE C. CHARETTE JANVIER 93
    !               (JH) DONNEES HUMSAT ET POINTEUR FICHIER PIVOT
    !               (CC) MULTITASKING.
    !
    !REVISION 010 - B. BRASNETT APRIL 93
    !               REMOVAL OF VARIABLE FUNCTION WIDTHS FOR
    !               ANALYSIS OF PN, TS, AND ES
    !
    !REVISION 011 - B. BRASNETT NOV 06
    !               REVERT TO STNSCH INSTEAD OF NSTNSCH
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IHEM ! HEMISPHERE, 2=NORD, SUD=3
    integer, intent(in) :: LIMLVHU ! DERNIER NIVEAU D'HUMIDITE
    integer, intent(in) :: NLANL !
    integer, intent(in) :: NSRES !
    integer, intent(in) :: NLRES ! NOMBRE DE NIVEAUX
    integer, intent(inout) :: NMIN ! COMPTEUR
    integer, intent(in) :: NREP ! NOMBRE DE RAPPORTS
    integer, intent(in) :: NLBAND ! NOMBRE DE BANDES
    integer, intent(in) :: N1MIN ! DIMENSION DE LA GRILLE DE TRAVAIL
    integer, intent(in) :: N2MIN ! DIMENSION DE LA GRILLE DE TRAVAIL
    integer, intent(inout) :: IJMAJ0
    integer, intent(in) :: BCORD(3,5,NREP) ! TABLE DECRIVANT LES STATIONS
    integer, intent(in) :: LVANL(NLANL) ! NIVEAUX A ANALYSER
    integer, intent(out) :: BFLGS(2,MAXNEIG*NLRES) ! CHAMP D'INDICATEUR
    integer, intent(in) :: BMAJ(NMAJ,NMAJ,3,3) ! GRILLE MAJEURE
    integer, intent(in) :: BMIN(:,:,:) ! GRILLE MINEURE
    integer, intent(in) :: BRES(:,:) ! RESIDUS
    integer, intent(in) :: LVRES(NLRES) ! NIVEAUX DE RESIDUS
    integer, intent(out) :: MINPOS(:) ! LISTE DES POINTS DE LA GRILLE MINEURE DANS L'ORDRE ANALYSE
    integer, intent(in) :: IUNITM(sfcoa_ITEMS)
    integer, intent(in) :: IUNESQ(sfcoa_ITEMS)
    integer, intent(out) :: IFPTR
    integer, intent(out) :: IWPTR
    integer, intent(in) :: OABUFSZ
    real,    intent(out) :: BUFF(OABUFSZ,2,sfcoa_ITEMS)
    real,    intent(in) :: DGRW !  ORIENTATION DE LA GRILLE MAJEURE P.S.
    real,    intent(in) :: SCHRAD ! RADIUS OF SEARCH FOR PREDICTORS
    real,    intent(in) :: B(NLRES,NLBAND,sfcoa_ITEMS) ! LARGEUR DES FONCTIONS
    real,    intent(in) :: EMOD(N1MIN*N2MIN,2) ! FACTEUR D AMPLIFICATION DES ERR DE PREVISION
    real,    intent(in) :: TOPO(N1MIN*N2MIN) !
    real,    intent(out) :: COVS(MAXNEIG*NLRES*3) ! TABLEAUX DE STAT DES MAXNEIG VOISINS
    real,    intent(out) :: RDATA(MAXNEIG*NLRES*sfcoa_ITEMS) ! VOISINS DU POINT A ANALYSER
    real,    intent(out) :: RANVAR(MAXNEIG*NLRES*sfcoa_ITEMS) ! ERREURS D'OBSERVATIONS POUR RESIDUS OBSERVES, 0 POUR RESIDUS INTERPOLES
    real,    intent(out) :: RSCALE(MAXNEIG*NLRES*sfcoa_ITEMS) ! = 1, POUR UN RESIDUS OBSERVE (QVTRP = .F.), = ERREUR D'ANALYSE, POUR UN RESIDUS INTERPOLE A, L'Etape VERTICALE DE L'OA (OAVER, VRTFILL, QVTRP=.T.)
    real,    intent(in) :: TABL(NLRES*(NLRES+1)/2,NLBAND,4) ! TABLEAUX DE STAT AUTO - COV
    real,    intent(in) :: ZTTD(NLRES,NLRES,NLBAND,2) ! COV-CROISEES Z-T ET T-D
    integer, intent(out) :: NSTX ! NOMBRE DE VOISINS
    integer, intent(out) :: LIST(MAXNEIG) ! LISTE DES VOISINS
    real,    intent(out) :: X(MAXNEIG) ! POSITION D'UN VOISIN
    real,    intent(out) :: Y(MAXNEIG) ! POSITION D'UN VOISIN
    real,    intent(out) :: DX(MAXNEIG) ! DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    real,    intent(out) :: DY(MAXNEIG) ! DISTANCE ENTRE LE VOISIN ET LE RAPPORT ANALYSE
    real,    intent(out) :: GMS(MAXNEIG) ! FACTEUR D'ECHELLE
    real,    intent(out) :: DELEV(MAXNEIG) !
    real,    intent(out) :: ELEV(MAXNEIG) !
    character(len=4), intent(in) :: CITANL(sfcoa_ITEMS) ! TABLEAU D'ITEMS A ANALYSER
    character(len=1), intent(in) :: CGRTMIN !

    !Constants:
    real,    parameter :: ALPHA = 0.2

    !Locals:
    INTEGER ITEM,IX0,IY0,LAT,LAT1,LAT2,LEV,LEVR,LON,LV
    INTEGER I,IFIN,IJMAJ,IMAJ,JMAJ,LINK0
    INTEGER NLEV,NLVHUA,NLVHUR,ITST
    INTEGER NCOP,NCOP0
    REAL    CONB,CONBHU,FACTOR
    REAL    RADIUS,XLAT,XLATT,XLON,X0,Y0,TOPO0
    REAL    BT(sfcoa_ITEMS,MAXLEV)
    REAL    C(sfcoa_ITEMS,sfcoa_ITEMS,MAXLEV)
    REAL    ESQ(MAXLEV,sfcoa_ITEMS), PRES(MAXLEV,sfcoa_ITEMS)
    REAL    XIGNOR(sfcoa_ITEMS,MAXLEV)
    LOGICAL IPRNT,QSUPCOL
    LOGICAL QFILL

    !_____INITIALISER LES TABLEAUX 'PRES' ET 'ESQ' A ZERO
    ITST = -1

    DO I = 1,sfcoa_ITEMS
      DO LEV = 1,NLRES
        PRES(LEV,I) = 0.
        ESQ(LEV,I)  = 0.
      end DO
    end DO

    IFIN = MAXNEIG*NLRES*sfcoa_ITEMS
    DO I=1,IFIN
      RSCALE(I) = 1.
    end DO

    !_____DETERMINE LE NOMBRE DE NIVEAUX D'ANALYSE D'HUMIDITE
    NLVHUA = -1
    DO LEV=1,NLANL
      IF (LVANL(LEV) .GE. LIMLVHU) NLVHUA = LEV
    end DO

    !_____DETERMINE LE NOMBRE DE NIVEAUX DE RESIDUS D'HUMIDITE
    DO LEV=1,NLRES
      IF (LVRES(LEV) .GE. LIMLVHU) NLVHUR = LEV
    end DO

    !_____DO NOT IGNORE ANY RESIDUALS
60  DO LEV = 1,NLANL
      DO I   = 1,sfcoa_ITEMS
        XIGNOR(I,LEV) =  999999.
        PRES(LEV,I)   = 0.
        ESQ(LEV,I)    = 0.
      end DO
    end DO
    XLATT = 99999.

    !_____LOOP OVER MAJOR NODES

90  CONTINUE

    IJMAJ  = IJMAJ0
    IJMAJ0 = IJMAJ0 + 1

    IF (IJMAJ .LT. NMAJ*NMAJ) THEN
      IMAJ = 1 + IJMAJ / NMAJ
      JMAJ = 1 + MOD(IJMAJ,NMAJ)

      !_______GET POINTER TO ASSOCIATED MINOR NODE.
      LINK0 = BMAJ(IMAJ,JMAJ,IHEM,1)
      IPRNT = .FALSE.

      !_______THE END OF THE LINKED LIST HAS BEEN REACHED WHEN LINK0=0.
100   IF(LINK0 .NE. 0) THEN

        !_________EXTRAIRE LAT, NIVEAUX, ETC..
        LAT = BMIN(1,2,LINK0)
        IX0 = BMIN(IHEM,3,LINK0)
        IY0 = BMIN(IHEM,2,LINK0)
        TOPO0 = TOPO(LINK0)
        IF (IPRNT) THEN
          WRITE(6,*)' DOHOR-IX0-IY0 ',IX0,IY0
        ENDIF

        LON  = BMIN(1,3,LINK0)
        XLON = LON * 0.0001
        XLAT = .0001*LAT - 90.

        IF (IPRNT) THEN
          WRITE(6,*)' DOHOR-XLAT-XLON-IHEM ',XLAT,XLON,IHEM
        ENDIF
        X0   = .1*real(IX0 - 500000)
        Y0   = .1*real(IY0 - 500000)

        IF (IPRNT) THEN
          WRITE(6,*)' DOHOR-X0-Y0 ',X0,Y0
        ENDIF

        LIST(1) = 0
        X(1)    = X0
        Y(1)    = Y0
        RADIUS  = SCHRAD

        CALL STNSCH(BMAJ,BCORD,NREP,RADIUS,X0,Y0,IHEM,2,0,TOPO0, &
                    NSTX,LIST,X,Y,DX,DY,GMS,DELEV,ELEV)

        CONB = 1.0

        CONBHU = 1.

        IF(XLAT .NE. XLATT)CALL LATID (FACTOR,LAT1,LAT2,XLAT,NLBAND)

        DO LV=1,NLRES
          DO ITEM=1,ITEMS4
            BT(ITEM,LV) = CONB*((1.0-FACTOR)*B(LV,LAT1,ITEM)   + &
                          FACTOR*B(LV,LAT2,ITEM))
          end DO

          BT(sfcoa_ITEMS,LV) = CONBHU*((1.0-FACTOR)*B(LV,LAT1,sfcoa_ITEMS) + &
                         FACTOR*B(LV,LAT2,sfcoa_ITEMS))
        end DO

        !_________SET C FOR THIS DATA POINT.
        CALL SETMVMX(C,TABL,ZTTD,FACTOR,LAT1,LAT2,sfcoa_ITEMS,         &
                     ITEMS4,NLBAND,NLRES,NLRES*(NLRES+1)/2,XLAT, &
                     EMOD(LINK0,1),EMOD(LINK0,2),CITANL)

        QFILL = .FALSE.

        CALL STNGTHR(RDATA,BFLGS,RANVAR,RSCALE,               &
                     NLRES,sfcoa_ITEMS,NSTX,BCORD,BRES,NREP, &
                     NSRES,LIST,DGRW,IHEM)

        DO ITEM = 1,sfcoa_ITEMS   ! BOUCLE SUR LES ITEMS
          IF (CITANL(ITEM) .EQ. 'YY') cycle

          NLEV = NLANL
          IF (ITEM.EQ.ITEMH .AND. NLVHUA.EQ.-1) cycle ! NIVEAU D'HUMIDITE PAS VALIDE
          IF(ITEM .EQ. ITEMH) NLEV = NLVHUA

          !___________CALCULER LES COVARIANCES
          CALL COVARN(COVS,BT,C,DX,DY,NSTX,ITEM,NLRES,1,NLRES, &
                      ALPHA,CITANL,DELEV,CGRTMIN)

          DO LEV = 1,NLEV ! BOUCLE SUR LES NIVEAUX (NLEV)
            !_____________DETERMINE LE NIVEAU DE RESIDUS QUI CORRESPOND
            !             AU NIVEAU A ANALYSER
            LEVR = 0
            DO LV=1,NLRES
              IF (LVANL(LEV) .EQ. LVRES(LV)) LEVR = LV
            end DO

            QSUPCOL = .FALSE.
            CALL ANAL2D(PRES(LEV,ITEM),ESQ(LEV,ITEM),BT,C,COVS, &
                        RANVAR,RSCALE,RDATA,BFLGS,CITANL,       &
                        XIGNOR(1,LEV),3,NSTX,ITEM,LEVR,         &
                        NLRES,2,ALPHA,CGRTMIN,QSUPCOL,X,Y,DX,DY,GMS,ELEV)
            IF (IPRNT) THEN
              WRITE(6,*)' DOHOR-PRES-ESQ-NSTX-ITEM-LEV-NLANL-X0-Y0- ', &
                   PRES(LEV,ITEM),ESQ(LEV,ITEM),NSTX,ITEM,LEV,NLANL,X0,Y0
            ENDIF
          end DO
        end DO

        NMIN = NMIN+1
        MINPOS(NMIN) = LINK0
        NCOP  = MIN(NLANL,OABUFSZ-IWPTR)
        NCOP0 = 0
170     CONTINUE
!
        DO ITEM = 1,sfcoa_ITEMS
          DO I    = 1,NCOP
            BUFF(IWPTR+I,1,ITEM) = PRES(I+NCOP0,ITEM)
            BUFF(IWPTR+I,2,ITEM) =  ESQ(I+NCOP0,ITEM)
          end DO
        end DO

        NCOP0 = NCOP
        IWPTR = IWPTR + NCOP
        IF(IWPTR .EQ.OABUFSZ) THEN
          DO ITEM = 1,sfcoa_ITEMS
            CALL WAWRIT(IUNITM(ITEM),BUFF(1,1,ITEM),IFPTR,IWPTR)
            CALL WAWRIT(IUNESQ(ITEM),BUFF(1,2,ITEM),IFPTR,IWPTR)
          end DO

          IFPTR = IFPTR + IWPTR
          IWPTR = 0
          NCOP  = NLANL - NCOP
          GO TO 170
        ENDIF

        LINK0 = BMIN(IHEM,1,LINK0)
        XLATT = XLAT
        GO TO 100
      ENDIF

      GO TO 90
    ENDIF

  end subroutine dohor

  !--------------------------------------------------------------------------
  ! ecrres (private)
  !--------------------------------------------------------------------------
  subroutine ecrres(RESALL,RESLV,MINPOS,IURESF,N1MIN,N2MIN, &
                    LVANL,NLANL,CITANL,ISTAMP,CTYPV,IUNITM, &
                    IFPTR,IWPTR,OABUFSZ,BUFF)
    !
    !:Purpose: ECRIRE LES RESIDUES ANALYSES
    !
    !AUTEUR   - C THIBEAULT  RPN OCT 84
    !
    !REVISION 001 - C. CHARETTE, C. CHOUINARD, H. MITCHELL JAN. 87
    !               AJOUTER QUELQUES PARAMETRES POUR  RENDRE
    !               PLUS FLEXIBLE LA S/R.
    !
    !REVISION 002 - C. THIBEAULT  MAI 91
    !               CONVERSION AUX FICHIERS STANDARDS 91
    !
    !REVISION 003 - C. CHARETTE M. VALIN FEV 93
    !               COMDECK OABUFF. FICHIERS DE TYPE 'WA'
    !
    implicit none

    !Arguments:
    integer, intent(in) :: ISTAMP ! DATE DE L'ANALYSE
    integer, intent(in) :: IURESF ! UNITE DU FICHIER DE SORTIE
    integer, intent(in) :: NLANL ! NOMBRE DE NIVEAUX
    integer, intent(in) :: N1MIN ! DIMENSION DE LA GRILLE MINEURE
    integer, intent(in) :: N2MIN ! DIMENSION DE LA GRILLE MINEURE
    integer, intent(in) :: LVANL(NLANL) ! NIVEAUX A ANALYSER
    integer, intent(in) :: MINPOS(N1MIN*N2MIN) ! LISTE DES POINTS DE LA GRILLE MINEURE DANS L'ORDRE ANALYSE
    integer, intent(in) :: IUNITM(sfcoa_ITEMS) ! UNITE DES FICHIERS D'ENTREE PAR ITEM
    real,    intent(out) :: RESALL(NLANL*N1MIN*N2MIN) ! RESIDUS ANALYSES PAR COLONNES DE LA GRILLE MINEURE
    real,    intent(out) :: RESLV(N1MIN*N2MIN) ! RESIDUS ANALYSES POUR UN NIVEAU DE LA GRILLE MINEURE
    character(len=4),  intent(in) :: CITANL(sfcoa_ITEMS) ! ITEMS A ANALYSER
    character(len=1),  intent(in) :: CTYPV ! TYPE DE VARIABLE
    integer, intent(in) :: IFPTR
    integer, intent(in) :: IWPTR
    integer, intent(in) :: OABUFSZ
    real,    intent(in) :: BUFF(OABUFSZ,2,sfcoa_ITEMS)

    !Locals:
    INTEGER IER,INDX,IP3,ITEM,LEV,N,LEVX
    INTEGER IDAT(14)
    character(len=4) :: CNOM

    REWIND IURESF
    IP3=0
    IF(CITANL(3).EQ.'PN' .OR.CITANL(4) .EQ.'TS') THEN
      IDAT(14) = ISTAMP
      CALL DATMGP(IDAT)
      IP3 = IDAT(5)
    ENDIF

    INDX = 1
    IF(CTYPV .EQ. 'E') INDX = 2
    DO ITEM=1,sfcoa_ITEMS
      IF (CITANL(ITEM) .EQ. 'YY') cycle
      CALL WAREAD(IUNITM(ITEM),RESALL,1,IFPTR-1)
      DO N=1,IWPTR
        RESALL(IFPTR-1+N) = BUFF(N,INDX,ITEM)
      end DO

      DO LEV=1,NLANL   ! BOUCLE SUR LES NIVEAUX (NLANL)
        DO N=1,N1MIN*N2MIN
          IER = (N-1)*NLANL + LEV
          RESLV(MINPOS(N)) = RESALL(IER)
        end DO

        CNOM = CITANL(ITEM)
        LEVX = LVANL(LEV)
        WRITE(IURESF)CNOM,LEVX
        WRITE(IURESF)RESLV
      end DO

    end DO

  end subroutine ecrres

  !--------------------------------------------------------------------------
  ! sfcoa_oapsgg
  !--------------------------------------------------------------------------
  subroutine sfcoa_oapsgg(obrs, resisfc, resisfcOut, trial, anal, analysisError, &
                          analysisErrorOutput, wrkgridef, CETKANL)
    !
    !:Purpose: POST PROCESSEUR DES ANALYSES GAUSSIENNES.
    !          PRODUIT LES CHAMPS DE RESIDUS ANALYSES ET DE L'ANALYSE
    !          FINALE SOUR LA GRILLE GAUSIENNE 'TARGET'. FAIT L'EXPANSION
    !          A UNE GRILLE COMPLETE QUAND LA GRILLE DE TRAVAIL EST REDUITE.
    !          APPLIQUE LE FILTRE SPECTRAL SUR LES RESIDUS QUAND LA CLE
    !          FILTRE = OUI.
    !          FAIT UNE PROJECTION SPECTRALE DES RESIDUS QUAND PSPEC = OUI.
    !
    !AUTEUR - C.THIBEAULT C.CHARETTE FEV.88
    !
    !REVISION 001 - C CHARETTE  C THIBEAULT  FEV 88
    !               DEFINITION DES PARAMETRES DE LA GRILLE 'TRAVAIL'
    !               DOCUMENTATION SELON LES NORMES
    !
    !REVISION 002 - C. THIBEAULT  MAI 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    !
    !REVISION 003 - J. HALLE MARS 92
    !               RESERVER DES CHAMPS DE TRAVAIL ADDITIONNELS ET
    !               PASSER CEUX-CI DANS L'APPEL A PSANGG. NECESSAIRES A
    !               PSANGG POUR L'UTILISATION DES FONCTIONS
    !               THERMODYNAMIQUES DU MODELE.
    !
    !REVISION 004 - J. HALLE  MAI 92
    !               CONVERSION AU NEC.
    !
    !REVISION 005 - C. CHARETTE R. HOGUE FEV 93
    !               EXPANSION DES RESIDUS ANALYSES DE LA GRILLE
    !               TARGET A LA GRILLE TRIAL. PRODUIRE LES ANALYSES
    !               (PRESSION) SUR LA GRILLE TRIAL.
    !
    !REVISION 006 - J. HALLE  MARS 93
    !               TRAITEMENT D'HUMIDITE AU-DESSUS DE 300MB.
    !               AJOUTER DEUX CHAMPS DE TRAVAIL QUE PSANGG UTILISE.
    !
    implicit none

    !Arguments:
    character(len=*), intent(in) :: obrs                ! FICHIER DE TRAVAIL
    character(len=*), intent(in) :: resisfc             ! FICHIER DE RESIDUS (ENTREE)
    character(len=*), intent(in) :: resisfcOut          ! FICHIER DE RESIDUS (SORTIE)
    character(len=*), intent(in) :: trial               ! FICHIER DU CHAMP D'ESSAI
    character(len=*), intent(in) :: anal                ! FICHIER DE L'ANALYSE
    character(len=*), intent(in) :: analysisError       ! FICHIER D'ERREUR D'ANALYSE (ENTREE)
    character(len=*), intent(in) :: analysisErrorOutput ! FICHIER D'ERREUR D'ANALYSE (SORTIE)
    character(len=*), intent(in) :: wrkgridef           ! FILE CONTAINING A LIST OF WORKING GRID LATITUDES AND LONGITUDES
    character(len=*), intent(in) :: CETKANL              ! ETIQUETTE POUR LE FICHIER DE SORTIE

    !Constants:
    integer, parameter :: IUGRID = 74
    integer, parameter :: IUIFERAN = 72
    integer, parameter :: IUIFRES = 1 ! À changer pour 71
    integer, parameter :: NKNIV = 1
    logical, parameter :: QPSPC = .FALSE.

    !Locals:
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    INTEGER IREC,DATE,DEET,NPAS,NI,NJ,NK
    INTEGER IP1,IP2,IP3,INDTRL,ISTAT
    INTEGER IER,NITRL,NJMIN
    INTEGER KHEM,ILATH,NTRUNC,NPACK
    INTEGER IR,IT,NC
    INTEGER NJTRL2,NJTRL
    INTEGER NITRI,NJTRI,IG1TRI,IG2TRI,IG3TRI,IG4TRI
    INTEGER NITAR,NJTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR
    INTEGER LATE,LATS,LONE,LONS,MXLATH,MXLON,NLATHE,NLATHS
    INTEGER IUTRIAL,IUOMANAL,IUOBRS,IUOMARES,IUOMERRA
    real,    allocatable :: TAR(:),TRV(:),SFA(:),WRKL(:),WRKS(:),TRV2(:)
    real,    allocatable :: F1IN(:),F2IN(:),F3OU(:),F4OU(:),TRL(:)
    INTEGER, allocatable :: INTRV(:),ISIE(:)
    integer :: NREPTOT,NLRES,NSCOO,NSMAJ,NSRES,NSCHK,ISCHK,ISCOO,ISMAJ,ISRES,NSEMOD,ISEMOD
    integer :: NITANL,NITRES,LVANL(MAXLEV),LVRES(MAXLEV),ITANL(sfcoa_ITEMS),ITRES(sfcoa_ITEMS)
    integer :: ICUTOFF,ISTAMP,ISMIN,NSMIN,ISOBS,NSOBS,ISVER,NSVER,NFHRS
    integer :: IG1MIN,IG2MIN,IG3MIN,IG4MIN
    REAL    DGRW
    LOGICAL QFILT
    CHARACTER(len=8) :: CSTATUS
    CHARACTER(len=12) :: CETKTRI,CETKTAR,CETIKET
    CHARACTER(len=1) :: CGTPTAR,CGTPTRA,CGTPTRI,CTYPV,CGRTMIN
    CHARACTER(len=4) :: CNOMTRI,CNOMTAR,CITMPRE(sfcoa_ITEMS)
    CHARACTER(len=4) :: CITANL(sfcoa_ITEMS),CITRES(sfcoa_ITEMS)
    ! COMMON /RESPAC2/
    real,    allocatable :: ICOA(:),IW(:),ISIA(:),IRAD(:),IWOCS(:),IDUM1(:),IDUM2(:)
    real,    allocatable :: IDUM3(:),IEPSI(:),ICOEF1(:)
    real,    allocatable :: ICOEF2(:),IALP(:),IDALP(:),IWRK1(:),IWRK2(:)
    integer, allocatable :: ILRS(:),ILRA(:)
    integer :: LM, LA

    IUTRIAL = 0
    IER = FNOM(IUTRIAL,trial,'RND+R/O',0)
    IUOMANAL = 0
    IER = FNOM(IUOMANAL,anal,'RND',0)
    IUOBRS = 0
    IER = FNOM(IUOBRS,obrs,'RND+R/O',0)
    IUOMARES = 0
    IER = FNOM(IUOMARES,resisfcOut,'RND',0)
    IUOMERRA = 0
    IER = FNOM(IUOMERRA,analysisErrorOutput,'RND',0)

    OPEN(UNIT=IUIFRES,FILE=resisfc,ACCESS='SEQUENTIAL', &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    OPEN(UNIT=IUIFERAN,FILE=analysisError,ACCESS='SEQUENTIAL', &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    OPEN(UNIT=IUGRID,FILE=wrkgridef,ACCESS='SEQUENTIAL',       &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)

    CSTATUS='OK'

    ISTAT = 1
    QFILT = .FALSE.

    !_____OUVERTURE DES FICHIERS
    IER = FSTOUV(IUOMANAL,'RND')
    IER = FSTOUV(IUOMARES,'RND')
    IER = FSTOUV(IUTRIAL,'RND')
    IER = FSTOUV(IUOMERRA,'RND')

    !_____LECTURE DU LABEL
    CALL OPENDA(IUOBRS)
    CALL READLBL(IUOBRS,CETIKET,CGRTMIN,CITANL,ITANL,NITANL,CITRES,ITRES,NITRES, &
                 DGRW,ICUTOFF,ISTAMP,ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,        &
                 ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,ISVER,NSVER,ISEMOD,NSEMOD,  &
                 LVANL,NFHRS,NREPTOT,LVRES,NLRES,IG1MIN,IG2MIN,IG3MIN,IG4MIN)

    REWIND IUGRID
    READ(IUGRID,IOSTAT=IREC)CGTPTRA
    READ(IUGRID,IOSTAT=IREC)NJMIN
    IF (IREC .NE. 0) THEN
      CALL SENDMSG('OA','FLD NITRAV .NOT. IN GRID DEF FILE',1)
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF

    IREC = FSTINF(IUTRIAL,NITAR,NJTAR,NK,-1,'TARGET',-1,-1,-1,'C','LA')
    IF (IREC .LT. 0) THEN
      CALL SENDMSG('OA','FLDS LA,LO .NOT. IN TRL FLD FILE',1)
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF
    IER = FSTPRM(IREC,DATE,DEET,NPAS,NITAR,NJTAR,NK,NBITS,DTYP,IP1,   &
                 IP2,IP3,CTYPV,CNOMTAR,CETKTAR,CGTPTAR,IG1TAR,IG2TAR, &
                 IG3TAR,IG4TAR,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)

    IF (NJTAR .NE. NJMIN) THEN
      CALL SENDMSG ('OA','TARGET AND TRAVAIL NOT ON SAME LAT CIRCLES',1)
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF

    !_____ON PREND POUR ACQUIS QUE "TARGET" ET "TRAVAIL"
    !     SONT DEFINIS AUX MEMES CERCLES DE LATITUDES.
    IREC = FSTINF(IUTRIAL,NITRL,NJTRL,NK,-1,'TRIAL',-1,-1,-1,'C','LA')
    IF (IREC .LT. 0) THEN
      CALL SENDMSG('OA','FLDS LA,LO .NOT. IN TRL FLD FILE',1)
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF

    IER = FSTPRM(IREC,DATE,DEET,NPAS,NITRI,NJTRI,NK,NBITS,DTYP,IP1,   &
                 IP2,IP3,CTYPV,CNOMTRI,CETKTRI,CGTPTRI,IG1TRI,IG2TRI, &
                 IG3TRI,IG4TRI,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)

    IF (CGTPTAR .EQ. 'B' .AND. NITAR .EQ. (NITRI-1)) NITAR = NITRI
    KHEM = IG1TAR
    IF (KHEM.EQ.0) THEN
      ILATH = NJTAR/2
    ELSE
      ILATH = NJTAR
    ENDIF

    !_____RESERVE L'ESPACE NECESSAIRE POUR LES VARIABLES ET
    !     CHAMPS DE TRAVAIL
    allocate(TAR(NITAR*NJTAR*NKNIV*2))
    allocate(TRV(N1MIN*N2MIN))
    allocate(INTRV(NJTAR))
    allocate(WRKL(2*NITAR))
    allocate(WRKS(2*NITAR))

    !_____VERIFIER SI LA GRILLE TARGET ET LA GRILLE TRAVAIL SONT COMPATIBLES
    IF (CGTPTRA.NE.CGTPTAR) THEN
      CALL SENDMSG('OA','GRILLE TRAVAIL ET GRILLE TARGET PAS COMPATIBLE',1)
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF

    !_____VERIFIER SI LA GRILLE TARGET ET LA GRILLE TRIAL SONT COMPATIBLES
    IF (IG1TRI .EQ. 1) THEN   ! TRIAL NORD
      IF (IG1TAR.EQ.1) THEN   ! TARGET NORD
        INDTRL = 1
        LATS   = NJTRL
        LONS   = NITRL
      ELSE
        CALL SENDMSG('OA','GRILLE TRIAL ET GRILLE TARGET PAS COMPATIBLE',1)
        CSTATUS = 'ABORT'
        GO TO 500
      ENDIF
    ELSE IF(IG1TRI .EQ. 0) THEN   ! TRIAL GLOBAL
      NJTRL2 = NJTRL/2
      IF (IG1TAR .EQ. 0 ) THEN    ! TARGET GLOBAL
        INDTRL = 1
        LATS   = NJTRL
        LONS   = NITRL
      ELSE IF(IG1TAR.EQ.1) THEN ! TARGET NORD
        INDTRL = NJTRL/2 + 1
        LATS   = NJTRL/2
        IF (CGTPTRA .EQ. 'B') LATS = (NJTRL-1)/2 + 1
        LONS   = NITRL
      ELSE IF(IG1TAR.EQ.2)THEN  ! TARGET SUD
        INDTRL = 1
        LATS   = NJTRL/2
        IF (CGTPTRA .EQ. 'B') LATS = (NJTRL-1)/2 + 1
        LONS   = NITRL
      ENDIF
    ELSE     ! GRILLE INCOMPATIBLE
      CALL SENDMSG('OA','GRILLE TRIAL ET GRILLE TARGET PAS COMPATIBLE',1)
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF

    !_____LIRE LE VECTEUR NITRAV
    READ(IUGRID,IOSTAT=IREC) INTRV

    IF (QFILT) THEN
      IREC = FSTINF(IUTRIAL,NI,NJ,NK,-1,' ',-1,-1,-1,'K','FA')
      IF (IREC .LT. 0) THEN
        CALL SENDMSG('OA','PARAM. FILTRE PAS DISP. EXEC SANS FILTRE',2)
        QFILT = .FALSE.
        GO TO 10
      ENDIF
      allocate(SFA(NI*NJ*NK))
      IREC = FSTLIR(SFA,IUTRIAL,NI,NJ,NK,-1,' ',-1,-1,-1,'K','FA')
      IREC = FSTINF(IUTRIAL,NI,NJ,NK,-1,' ',-1,-1,-1,'K','IE')
      IF (IREC .LT. 0) THEN
        CALL SENDMSG('OA','PARAMETRES DU FILTRE PAS DISPONIBLE = EXEC SANS FILTRE',2)
        QFILT = .FALSE.
        GO TO 10
      ENDIF

      allocate(ISIE(NI*NJ*NK))
      IREC = FSTLIR(ISIE,IUTRIAL,NI,NJ,NK,-1,' ',-1,-1,-1,'K','IE')

    ENDIF

    IF(QFILT .OR. QPSPC) THEN
      allocate(ICOA(ILATH),IW(ILATH),ISIA(ILATH),IRAD(ILATH), &
               IWOCS(ILATH),IDUM1(ILATH),IDUM2(ILATH),IDUM3(ILATH))

      NTRUNC = 2   !TRONCATRURE TRIANGULAIRE
      CALL PREFIL(ILATH,NITAR,NTRUNC,KHEM,NKNIV,-1,           &
                  ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,  &
                  IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2, &
                  LM,LA,ILRS,ILRA)

      deallocate(ICOA,IW,ISIA,IRAD, &
                 IWOCS,IDUM1,IDUM2,IDUM3)
    ENDIF

10  CONTINUE
    CTYPV = 'R'
    NPACK = -32
    CALL PSRSGG(TAR,TRV,INTRV,WRKL,WRKS,SFA,ISIE,NITAR,NJTAR,     &
                N1MIN*N2MIN,NLANL,CITANL,LVANL,ILATH,QFILT,NKNIV, &
                DGRW,CETKANL,CGTPTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR, &
                LIMLVHU,ISTAMP,NPACK,ISTAT,QPSPC,1,IUOMARES,CTYPV)
    IF(ISTAT.EQ.0 ) THEN
      CALL SENDMSG('OA','OAPSGG-PROBLEME CHAMP DE RESIDUS',1)
      WRITE(6,*) ' **************************************** '
      WRITE(6,*) ' OAPSGG - CHAMP DE RESIDUS NON DISPONIBLE '
      WRITE(6,*) ' **************************************** '
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF

    !_____CHAMP D'ERREUR D' ANALYSE
    CTYPV = 'E'
    CALL PSRSGG(TAR,TRV,INTRV,WRKL,WRKS,SFA,ISIE,NITAR,NJTAR,       &
                N1MIN*N2MIN,NLANL,CITANL,LVANL,ILATH,.FALSE.,NKNIV, &
                DGRW,CETKANL,CGTPTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR,   &
                LIMLVHU,ISTAMP,NPACK,ISTAT,.FALSE.,IUIFERAN,IUOMERRA,CTYPV)
    deallocate(TRV)
    deallocate(INTRV)
    deallocate(WRKL)
    deallocate(WRKS)

    IF(ISTAT.EQ.0 ) THEN
      CALL SENDMSG('OA','OAPSGG-PROBLEME CHAMP D ERREUR ANAL',2)
      WRITE(6,*) ' ********************************************** '
      WRITE(6,*) ' OAPSGG - CHAMP D ERREUR ANALYSE NON DISPONIBLE '
      WRITE(6,*) ' ********************************************** '
      ISTAT = 1
    ENDIF

    !_____FAIRE UNE LISTE DES ITEMS PRESENTS DANS LE FICHIER D'ENTREE
    NC = 0
    DO IT=1,sfcoa_ITEMS
      IREC = FSTINF(IUOMARES,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CITANL(IT))
      IF (IREC .GE. 0) THEN
        NC = NC + 1
        CITMPRE(NC) = CITANL(IT)
      ENDIF
    end DO

    IF (NC .EQ. 0) THEN
      WRITE(6,601) CITANL
      CSTATUS = 'ABORT'
      CALL SENDMSG('OA','PROBLEMES AVEC FICHIER D ENTREE',1)
      GO TO 500
    ENDIF

    LATE = NJTAR
    LONE = NITAR
    KHEM = IG1TAR
    IF (KHEM .EQ. 0) THEN
      NLATHE = LATE/2
      NLATHS = LATS/2
    ELSE
      NLATHE = LATE
      NLATHS = LATS
    ENDIF

    IF(.NOT.(LATE.EQ.LATS .AND. LONE.EQ.LONS)) THEN
      allocate(F1IN(LATE*LONE*NKNIV))
      allocate(F2IN(LATE*LONE*NKNIV))
      allocate(F3OU(LATS*LONS*NKNIV))
      allocate(F4OU(LATS*LONS*NKNIV))

      IR = MIN((NLATHE*2*2-1)/2,(LONE-1)/2)

      MXLATH = MAX(NLATHE,NLATHS)
      MXLON  = MAX(LONE,LONS)

      allocate(ICOA(MXLATH),IW(MXLATH),ISIA(MXLATH),IRAD(MXLATH), &
               IWOCS(MXLATH),IDUM1(MXLATH),IDUM2(MXLATH),IDUM3(MXLATH))

      CALL PREFIL(MXLATH,MXLON,NTRUNC,KHEM,NKNIV,IR,          &
                  ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,  &
                  IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2, &
                  LM,LA,ILRS,ILRA)

      CALL DOGGGG(F1IN,F2IN,F3OU,F4OU,                          &
                  LONE,NLATHE,LATE,LONS,NLATHS,LATS,CITMPRE,NC, &
                  NKNIV,NPACK,IUOMARES,IUOMARES,                &
                  ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,    &
                  IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2,   &
                  LM,LA,ILRS,ILRA)

      deallocate(ICOA,IW,ISIA,IRAD, &
                 IWOCS,IDUM1,IDUM2,IDUM3)

      deallocate(F1IN)
      deallocate(F2IN)
      deallocate(F3OU)
      deallocate(F4OU)
    ENDIF

    deallocate(TAR)
    allocate(TAR(LATS*LONS))
    allocate(TRL(NITRL*NJTRL*4))
    allocate(TRV2(LONS*4))
    CALL PSANGG(TAR,TRL,LONS,LATS,NITRL,NJTRL,NLANL,        &
                CITANL,LVANL,INDTRL,CETKANL,CGTPTAR,IG1TAR, &
                IG2TAR,IG3TAR,IG4TAR,LIMLVHU,ISTAMP,NPACK,  &
                TRV2,ISTAT,IUTRIAL,IUOMANAL,IUOMARES)
    deallocate(TAR)
    deallocate(TRL)
    deallocate(TRV2)
    IF (ISTAT .EQ. 0) THEN
      CALL SENDMSG('OA','OAPSGG-PROBLEME CHAMP D ANALYSE',2)
      WRITE(6,*) ' *************************************** '
      WRITE(6,*) ' OAPSGG - CHAMP D ANALYSE NON DISPONIBLE '
      WRITE(6,*) ' *************************************** '
      CSTATUS = 'ABORT'
      GO TO 500
    ENDIF

!_____FERMETURE DES FICHIERS
500 CALL CLOSDA(IUOBRS)
    CLOSE(IUIFRES)
    CLOSE(IUIFERAN)
    CLOSE(IUGRID)
    IER = FSTFRM(IUOMANAL)
    IER = FSTFRM(IUTRIAL)
    IER = FSTFRM(IUOMARES)
    IER = FSTFRM(IUOMERRA)

    IF (CSTATUS .NE. 'OK') CALL ABORT
601 FORMAT('0 AUCUN DES ITEMS SUIVANTS N EST PRESENT SUR LE FICHIER D ENTREE ', 12A4)

  end subroutine sfcoa_oapsgg

  !--------------------------------------------------------------------------
  ! prefil (private)
  !--------------------------------------------------------------------------
  subroutine prefil(ILATH,ILG,NTRUNC,KHEM,NKNIV,NONDES,         &
                    ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,  &
                    IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2, &
                    LM,LA,ILRS,ILRA)
    !
    !:Purpose: CALCULE LES DIMENSIONS DES CHAMPS DE TRAVAIL AINSI
    !          QUE LES VARIABLES ET CONSTANTES QUI VONT SERVIR
    !          A L'APPLICATION DU FILTRE
    !
    !          CALCULE LES DIMENSIONS DE TOUT LES CHAMPS DE TRAVAIL
    !          NECESSAIRE A L'APPLICATION DU FILTRE SPECTRAL. CALCULE
    !          AUSSI LES VARIABLES, CONSTANTES QUI VONT SERVIR A
    !          L'APPLICATION DU FILTRE.
    !
    !AUTEUR   - C. THIBEAULT  JAN 86
    !
    !REVISION 001  P. SARRAZIN  M. VALIN   JUIN 86
    !              CALCUL DES COEFFICIENTS SPECTRAUX A L'EXTERIEUR DES
    !              NIVEAUX ET ITEMS.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: ILG ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    integer, intent(in) :: KHEM ! HEMISPHERE, 1=N, 2=S
    integer, intent(in) :: ILATH ! NOMBRE DE LATITUDE HEMISPHERIQUE
    integer, intent(in) :: NTRUNC ! TRUNCATURE, 1=RHOMBOIDALE, 2=TRIANGULAIRE
    integer, intent(in) :: NONDES ! NOMBRE D'ONDES POUR LA PROJECTION SPECTRALE (POUR NTRUNC=2 ON CALCULE IR SI NONDES = -1)
    ! COMMON /RESPAC2/
    real,    intent(out) :: ICOA(:) !
    real,    intent(out) :: IW(:) !
    real,    intent(out) :: ISIA(:) !
    real,    intent(out) :: IRAD(:) !
    real,    intent(out) :: IWOCS(:) !
    real,    intent(out) :: IDUM1(:) !
    real,    intent(out) :: IDUM2(:) !
    real,    intent(out) :: IDUM3(:) !
    real,    allocatable, intent(out) :: IEPSI(:) !
    real,    allocatable, intent(out) :: ICOEF1(:) !
    real,    allocatable, intent(out) :: ICOEF2(:) !
    real,    allocatable, intent(out) :: IALP(:) !
    real,    allocatable, intent(out) :: IDALP(:) !
    real,    allocatable, intent(out) :: IWRK1(:) !
    real,    allocatable, intent(out) :: IWRK2(:) !
    integer, intent(out) :: LM !
    integer, intent(out) :: LA !
    integer, allocatable, intent(out) :: ILRS(:) !
    integer, allocatable, intent(out) :: ILRA(:) !

    !Locals:
    INTEGER IR,NLATG,NKNIV
    !INTEGER FACT,ISFA,ISIE,IFLD,IFLD2,ICLIP,IWRK
    !COMMON /RESPAC/ IFLD,IFLD2,ICLIP,ISFA,ISIE,IWRK,FACT(1)
    INTEGER LENALP

    !COMMON /RESPAC2/ ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,  &
    !                 IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2, &
    !                 LM,LA,LENALP,ILRS,ILRA

    CALL GAUSS(ILATH,ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3)

    NLATG = ILATH*2

    IF (NTRUNC.EQ.2 .AND. NONDES.EQ.-1) THEN
      IR = MIN((NLATG*2-1)/2,(ILG-1)/2)
    ELSE
      IR = NONDES
    ENDIF

    LM = IR + 1
    allocate(ILRS(LM),ILRA(LM))

    CALL DIMCAL(ILRS,ILRA,LM,LA,IR,KHEM,NTRUNC)
    WRITE (6,625) IR,NTRUNC,LA
    LENALP = LA*2

    allocate(IEPSI(LENALP),ICOEF1(2*LA*NKNIV),ICOEF2(2*LA*NKNIV), &
             IALP(LENALP),IDALP(LENALP),IWRK1(ILG+1), &
             IWRK2(MAX(2*(ILG+2),2*LA)))

    CALL EPSIL2(IEPSI,ILRS,LM,KHEM)
625 FORMAT (' FILTER CUTOFF AT IR',I4,' NTRUNC',I4,' LA',I9)

  end subroutine prefil

  !--------------------------------------------------------------------------
  ! psrsgg (private)
  !--------------------------------------------------------------------------
  subroutine psrsgg(FLD,FLD2,NITRAV,WRKL,WRKS,FACTLV,IEXLV, &
                    NITAR,NJTAR,N1N2MIN,NLANL,CITANL,LVANL, &
                    ILATH,QFILT,NKNIV,DGRW,CETIK,CGTPTAR,   &
                    IG1TAR,IG2TAR,IG3TAR,IG4TAR,LIMLVHU,    &
                    ISTAMP,NPACK,ISTAT,QPSPC,IUNI,IUNO,CTYPVAR)
    !
    !:Purpose: RESIDUS ANALYSES SUR GRILLE GAUSSIENNE.
    !          LIT LES CHAMPS DE RESIDUS PRODUIT PAR OAHOR
    !          FAIT L'EXPANSION A UNE GRILLE GAUSSIENNE COMPLETE
    !          SI NECESSAIRE. FAIT LA PROJECTION SPECTRALE DES CHAMPS
    !          (QPSPEC = .T.). APPLIQUE UN FILTRE SPECTRAL (QFILT = .T.)
    !          TRANSFORME LES RESIDUS DE U,V DE P.S. A LAT-LON.
    !          ECRIT LES CHAMPS DE RESIDUS ANALYSES SUR LE FICHIER
    !          DE SORTIE
    !
    !AUTEUR   - C. THIBEAULT  C. CHARETTE  - FEV 88
    !
    !REVISION 001 - C. THIBEAULT  MAI 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    !REVISION 002 - B. BRASNETT APR 93
    !               ADD DEWPOINT DEPRESSION ANALYSIS (SURFACE)
    !         003 - B. BRASNETT MAR 09
    !               ADD OPTION TO PROCESS FIELDS ON B GRID
    implicit none

    !Arguments:
    integer, intent(in) :: IG1TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: IG2TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: IG3TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: IG4TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: ISTAMP ! DATE DE L'ANALYSE
    integer, intent(in) :: IUNI ! NUMERO D'UNITE DU FICHIER DE RESIDUS SUR LA GRILLE DE TRAVAIL
    integer, intent(in) :: IUNO ! NUMERO D'UNITE DU FICHIER DE RESIDUS SUR LA GRILLE "TARGET"
    integer, intent(in) :: ILATH ! NOMBRE DE CERCLE DE LATITUDES DANS UN HEMISPHERE DE LA GRILLE "TARGET"
    integer, intent(out) :: ISTAT !
    integer, intent(in) :: LIMLVHU !
    integer, intent(in) :: N1N2MIN !
    integer, intent(in) :: NITAR !
    integer, intent(in) :: NJTAR !
    integer, intent(in) :: NKNIV ! NOMBRE DE NIVEAUX A PROCESSER DANS UN BLOC
    integer, intent(in) :: NLANL ! NOMBRE DE NIVEAUX D'ANALYSE
    integer, intent(in) :: NPACK ! FACTEUR DE COMPACTION
    integer, intent(in) :: IEXLV(NLANL,ITEMS4) !
    integer, intent(in) :: LVANL(NLANL) ! NIVEAUX D'ANALYSE EN MBALE
    integer, intent(in) :: NITRAV(NJTAR) ! NOMBRE DE POINTS DE GRILLE PAR CERCLE DE LATITUDE DE LA GRILLE "TRAVAIL"
    real,    intent(in) :: DGRW ! ORIENTATION DE LA GRILLE PS (SERT A LA ROTATION DU VENT)
    real,    intent(out) :: FLD(NITAR*NJTAR,NKNIV,2) ! TABLEAU POUR LA GRILLE "TARGET"
    real,    intent(out) :: FLD2(N1N2MIN) ! TABLEAU POUR LA GRILLE "TRAVAIL"
    real,    intent(in)  :: FACTLV(NLANL,ITEMS4) !
    real,    intent(out) :: WRKL(2*NITAR) ! CHAMP DE TRAVAIL POUR LA GRILLE DE "TRAVAIL" REDUITE
    real,    intent(out) :: WRKS(2*NITAR) ! CHAMP DE TRAVAIL POUR LA GRILLE DE "TRAVAIL" REDUITE
    logical, intent(in) :: QFILT ! INDICATEUR POUR FILTRE SPECTRAL
    logical, intent(in) :: QPSPC ! INDICATEUR POUR PROJECTION SPECTRALE
    character(len=12) :: CETIK ! ETIQUETTE DES ANALYSES
    character(len=1)  :: CGTPTAR ! PARAMETRES DE LA GRILLE "TARGET"
    character(len=4)  :: CITANL(sfcoa_ITEMS) ! NOM DES VARIABLES D'ANALYSE

    !MODULES  -
    !EXTERNAL CMPLTAR,DATMGP,GGFILN,SENDMSG,WXYTL2

    !Locals:
    INTEGER IHOUR,I,IER,IREC,IT,ITT,IVALID,KSYM
    INTEGER LEVX,NPAS,K,K0,K2,KHEM,NLEVHU,NLEV
    INTEGER IDAT(14)
    character(len=4) :: CNOMX
    character(len=1) :: CTYPVAR

    KSYM = 1
    KHEM = 0

    IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS'   .OR. &
        CITANL(ITEMT).EQ.'TM' .OR. CITANL(ITEMH).EQ.'SD'   .OR. &
        CITANL(ITEMT).EQ.'UV' .OR. CITANL(ITEMT).EQ.'BIAS' .OR. &
        CITANL(ITEMH).EQ.'PR' .OR. CITANL(ITEMT).EQ.'SSSA')  THEN
      IDAT(14) = ISTAMP
      CALL DATMGP(IDAT)
    ENDIF

    !_____CALCULER LE NOMBRE DE NIVEAUX DE LA VARIABLE D'HUMIDITE
    NLEVHU = 0
    DO K=1,NLANL
      IF(LVANL(K).GE.LIMLVHU) NLEVHU = NLEVHU + 1
    end DO

    DO K0=1,NLANL,NKNIV
      !_____FILTER WIND COMPONENTS SEPARATELY , ITEMS 1 AND 2
      !     TRANSFORM GRID WINDS TO SPECTRAL VORTICITY AND DIVERGENCE FIELDS
      !     SUCH THAT SPECTRAL TRUNCATION IS APPLIED TO VORTICITY AND
      !     DIVERGENCE NOT DIRECTLY TO THE WIND COMPONENTS
      !     THEN TRANSFORM BACK TO GRID WIND COMPONENTS
      DO IT=1,ITEMS4
        ITT = IT
        IF (IT .GT. 1) ITT = ITT+1
        IF (CITANL(ITT) .EQ. 'YY') CYCLE
        IF (CITANL(ITT) .EQ. 'YY') CYCLE
        REWIND IUNI
25      CONTINUE
        READ(IUNI,IOSTAT=IREC,END=27)CNOMX,LEVX
        IF (.NOT.(LVANL(K0) .EQ. LEVX .AND. CITANL(ITT) .EQ. CNOMX)) THEN
          READ(IUNI,IOSTAT=IREC,END=27)FLD2
          GO TO 25
        ENDIF
27      CONTINUE
        IF (IREC .NE. 0) THEN
          ISTAT = 0
          WRITE(6,*) ' PSRSGG-CHAMP DESIRE NON DISPONIBLE'
          RETURN
        ENDIF

        !_________LECTURE DES RESIDUS SUR LA GRILLE TRAVAIL
        READ(IUNI,IOSTAT=IREC,END=27)FLD2
        NLEV = NLANL

        CALL CMPLTAR(FLD2,N1N2MIN,NITRAV,NJTAR,FLD(1,1,1),NITAR,WRKL,WRKS,CGTPTAR)

        IF (IT .EQ. 1) THEN
          CALL CMPLTAR(FLD2,N1N2MIN,NITRAV,NJTAR,FLD(1,1,2),NITAR,WRKL,WRKS,CGTPTAR)

          I = NITAR*NJTAR/2 + 1

          !_____________NE PAS FAIRE DE ROTATION QUAND ON TRAITE
          !             L'ERREUR D'ANALYSE
          IF (CTYPVAR .NE.'E' ) then
            IF (KHEM .EQ. 1) THEN       ! NORD
              CALL WXYTL2(FLD(1,1,1),FLD(1,1,2),NJTAR,NITAR,DGRW,                     &
                          360./REAL(NITAR))
            ELSE IF(KHEM .EQ. 2) THEN   ! SUD
              CALL WXYTL2(FLD(1,1,1),FLD(1,1,2),NJTAR,NITAR,                          &
                          -DGRW+180.,-360./REAL(NITAR))
            ELSE                        ! GLOBAL
              CALL WXYTL2(FLD(I,1,1),FLD(I,1,2),NJTAR/2,NITAR,DGRW,                   &
                          360./REAL(NITAR))
              CALL WXYTL2(FLD(1,1,1),FLD(1,1,2),NJTAR/2,NITAR,                        &
                          -DGRW+180.,-360./REAL(NITAR))
            ENDIF
          ENDIF
        end IF

        IF (QFILT .OR. QPSPC ) THEN
          IF(KHEM .EQ. 0 ) KSYM = 0
          CALL GGFILN(FLD(1,1,1),FLD(1,1,2),FACTLV(K0,IT),        &
                      IEXLV(K0,IT),NITAR,ILATH,NJTAR,IG1TAR,KSYM, &
                      ITT,QFILT,-1,2)
        ENDIF

        !_________ECRITURE DES RESIDUS SUR LA GRILLE TARGET
        DO K=K0,MIN(NLEV,K0+NKNIV-1)
          K2=K-K0+1
          IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS'   .OR. &
              CITANL(ITT)  .EQ.'TM' .OR. CITANL(ITT)  .EQ.'SD'   .OR. &
              CITANL(ITT)  .EQ.'UV' .OR. CITANL(ITT)  .EQ.'BIAS' .OR. &
              CITANL(ITT)  .EQ.'PR' .OR. CITANL(ITT)  .EQ.'SSSA')  THEN
            IER = FSTECR(FLD(1,K2,1),FLD(1,K2,1),NPACK,IUNO,ISTAMP,0, &
                         0,NITAR,NJTAR,1,0,0,IDAT(5),CTYPVAR,         &
                         CITANL(ITT),CETIK,CGTPTAR,IG1TAR,IG2TAR,     &
                         IG3TAR,IG4TAR,1,.TRUE.)
          ELSE
            IER = FSTECR(FLD(1,K2,1),FLD(1,K2,1),NPACK,IUNO,ISTAMP,  &
                         IVALID,NPAS,NITAR,NJTAR,1,LVANL(K),IHOUR,0, &
                         CTYPVAR,CITANL(ITT),CETIK,CGTPTAR,          &
                         IG1TAR,IG2TAR,IG3TAR,IG4TAR,1,.TRUE.)
          ENDIF

          IF (IT .EQ. 1) THEN
            IER = FSTECR(FLD(1,K2,2),FLD(1,K2,2),NPACK,IUNO,ISTAMP,  &
                         IVALID,NPAS,NITAR,NJTAR,1,LVANL(K),IHOUR,0, &
                         CTYPVAR,CITANL(ITEMV),CETIK,CGTPTAR,        &
                         IG1TAR,IG2TAR,IG3TAR,IG4TAR,1,.TRUE.)
          ENDIF

        end DO
      end DO
    end DO

625   FORMAT (' FILTER CUTOFF AT IR',I4,' NTRUNC',I4,' LA',I9)

  end subroutine psrsgg

  !--------------------------------------------------------------------------
  ! cmpltar (private)
  !--------------------------------------------------------------------------
  subroutine cmpltar(TRAV,DIMTRAV,NITRAV,NJTAR,FIELD,NITAR,WORKL,WORKS,CGRTP)
    !
    !:Purpose: TO FILL THE ARRAY FIELD WITH THE FIELD OF
    !          ANALYSED RESIDUALS. FOR THE CASE OF A REDUCED
    !          GAUSSIAN GRID, THIS SUBROUTINE USES FOURIER
    !          TRANSFORMS TO PRODUCE A COMPLETE THE 'FIELD'.
    !
    !AUTHOR   - B. BRASNETT
    !
    !REVISION 001 - C THIBEAULT FEV 88
    !               DOCUMENTATION SELON LES NORMES
    !               PARAMETRES DE CERTAINES BOUCLES
    !         002 - B. BRASNETT MAR 09
    !               ADD OPTION TO USE TYPE B GRID AS TARGET GRID
    !
    implicit none

    !Arguments:
    integer, intent(in) :: DIMTRAV ! DIMENSION OF VECTOR TRAV
    integer, intent(in) :: NITAR ! NUMBER OF GRID POINTS PER LATITUDE CIRCLE OF FIELD
    integer, intent(in) :: NJTAR! NUMBER OF GRID POINTS IN THE NORTH-SOUTH DIRECTION TRAV AND FIELD ARE ASSUMED TO HAVE THE SAME NUMBER OF NORTH-SOUTH GRID POINTS)
    integer, intent(in) :: NITRAV(NJTAR) ! NUMBER OF GRID POINTS PER LATUTUDE CIRCLE OF FIELD TRAV
    real,    intent(in) :: TRAV(DIMTRAV) ! VECTOR OF ANALYSED RESIDUALS TO BE PLACED INTO ARRAY FIELD
    real,    intent(inout) :: FIELD(NITAR,NJTAR) ! ARRAY TO RECEIVE COMPLETE FIELD OF ANALYSED RESIDUALS
    real,    intent(out) :: WORKL(2*NITAR) ! WORK ARRAY OF MINIMUM LENGTH NITAR+2
    real,    intent(out) :: WORKS(2*NITAR) ! WORK ARRAY OF MINIMUM LENGTH NITAR+1
    CHARACTER(len=1), intent(in) :: CGRTP !

    !EXTERNAL FFT91A, MOVLEV

    !Locals:
    INTEGER INDEX,I,J,LWRBND,LENSAV

    LENSAV = 2*NITAR
    INDEX = 0

    DO J=1,NJTAR
      IF (NITRAV(J) .EQ. NITAR) THEN
        DO I=1,NITAR
          FIELD(I,J) = TRAV(INDEX + I)
        end DO
      ELSEIF (NITRAV(J) .EQ. (NITAR-1) .AND. CGRTP .EQ. 'B') THEN
        DO I=1,NITAR-1
          FIELD(I,J) = TRAV(INDEX + I)
        end DO
        FIELD(NITAR,J) = FIELD(1,J)
      ELSEIF (NITRAV(J) .EQ. 1 .AND. CGRTP .EQ. 'B') THEN
        DO I=1,NITAR
          FIELD(I,J) = TRAV(INDEX + 1)
        end DO
      ELSE
        CALL MOVLEV(TRAV(INDEX + 1), WORKL, NITRAV(J))
        CALL sfcoa_FFT91A(WORKL, WORKS, 1, NITRAV(J), -1)
        LWRBND = NITRAV(J)  + 3
        DO I = LWRBND, NITAR+2
          WORKL(I) = 0.
        end DO
        IF (CGRTP .EQ. 'B') THEN
          WORKL(NITAR+1) = 0.
          CALL sfcoa_FFT91A(WORKL, WORKS, 1, NITAR-1, +1)
          CALL MOVLEV(WORKL, FIELD(1,J), NITAR-1)
          FIELD(NITAR,J) = FIELD(1,J)
        ELSE
          CALL sfcoa_FFT91A(WORKL, WORKS, 1, NITAR, +1)
          CALL MOVLEV(WORKL, FIELD(1,J), NITAR)
        ENDIF
      ENDIF
      INDEX = INDEX + NITRAV(J)
    end DO

  end subroutine cmpltar

  !--------------------------------------------------------------------------
  ! wxytl2 (private)
  !--------------------------------------------------------------------------
  subroutine wxytl2(U,V,NJ,NI,DGRW,DELTA)
    !
    !:Purpose: CONVERT WINDS FROM POLAR STEREOGRAPHIC GRID COMPONENTS
    !          TO NORTH-SOUTH, EAST-WEST COMPONENTS WHERE BOTH INPUT
    !          AND OUTPUT WINDS ARE ON A GAUSSIAN GRID.
    !
    !AUTHOR   - D.W. SHANTZ
    !
    !REVISION 001 - C. THIBEAULT  MAI 91
    !               DOCUMENTATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: NI ! DIMENSION DE U ET V
    integer, intent(in) :: NJ ! DIMENSION DE U ET V
    real,    intent(in) :: DELTA ! ORIENTATION DE LA GRILLE P.S.
    real,    intent(in) :: DGRW ! INTERVAL DES NI LONGITUDES (360 / NI)
    real,    intent(inout) :: U(NI,NJ) ! WINDS COMPONENTS -  IN,  POLAR STEREOGRAPHIC GRID OUT, GAUSSIAN GRID
    real,    intent(inout) :: V(NI,NJ) ! WINDS COMPONENTS -  IN,  POLAR STEREOGRAPHIC GRID OUT, GAUSSIAN GRID

    !Constants:
    real, parameter :: DGTORD = ACOS(-1.) / 180.

    !Locals:
    INTEGER I,J
    REAL    COSLON,DEL,DGR,RLONG,SINLON,UT,VT

    DGR    = DGRW*DGTORD
    DEL    = DELTA*DGTORD

    DO I=1,NI
      RLONG = DEL*real(I-1)+DGR
      COSLON = COS(RLONG)
      SINLON = SIN(RLONG)

      DO J=1,NJ
        UT = -U(I,J)*SINLON + V(I,J)*COSLON
        VT = -U(I,J)*COSLON - V(I,J)*SINLON
        U(I,J) = UT
        V(I,J) = VT
      end DO
    end DO

  end subroutine wxytl2

  !--------------------------------------------------------------------------
  ! dogggg (private)
  !--------------------------------------------------------------------------
  subroutine dogggg(FLD1,FLD2,FLD3,FLD4,LONE,NLATHE,LATE,       &
                    LONS,NLATHS,LATS,CITMPRE,NITEMS,NKNIV,      &
                    NPACK,IUNI,IUNO,                            &
                    ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,  &
                    IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2, &
                    LM,LA,ILRS,ILRA)
    !
    !:Purpose: LECTURE DES CHAMPS. PROJECTION SPECTRALE ET
    !          REECRITURE DES CHAMPS SUR LA GRILLE DE SORTIE
    !
    !AUTEUR   - C. THIBEAULT  C. CHARETTE  - JAN 91
    !
    !REVISION 001 - C. THIBEAULT  AOU 91
    !               CONVERSION AUX  FICHIERS STANDARDS 89
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IUNI ! NUMERO D'UNITE POUR FICHIER D'ENTREE
    integer, intent(in) :: IUNO ! NUMERO D'UNITE POUR FICHIER DE SORTIE
    integer, intent(in) :: LATE ! NOMBRE DE LATITUDES LU DU FICHIER
    integer, intent(in) :: LATS ! NOMBRE DE LATITUDES LU DU FICHIER
    integer, intent(in) :: LONE ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    integer, intent(in) :: LONS ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    integer, intent(in) :: NITEMS ! NOMBRE D'ITEMS
    integer, intent(in) :: NLATHE ! NOMBRE DE LATITUDES DANS UNE HEMISPHERE
    integer, intent(in) :: NLATHS ! NOMBRE DE LATITUDES DANS UNE HEMISPHERE
    integer, intent(in) :: NKNIV ! NOMBRE DE NIVEAUX
    integer, intent(in) :: NPACK ! FACTEUR DE COMPACTION
    real,    intent(out) :: FLD1(LONE*LATE,NKNIV) ! CHAMPS D'ENTREE
    real,    intent(out) :: FLD2(LONE*LATE,NKNIV) ! CHAMPS D'ENTREE
    real,    intent(out) :: FLD3(LONS*LATS,NKNIV) ! CHAMPS DE SORTIE
    real,    intent(out) :: FLD4(LONS*LATS,NKNIV) ! CHAMPS DE SORTIE
    character(len=4) :: CITMPRE(NITEMS) ! NOM DES ITEMS QUI PEUVENT ETRE TRAITES
    ! COMMON /RESPAC2/
    real,    intent(out) :: ICOA(:) !
    real,    intent(out) :: IW(:) !
    real,    intent(out) :: ISIA(:) !
    real,    intent(out) :: IRAD(:) !
    real,    intent(out) :: IWOCS(:) !
    real,    intent(out) :: IDUM1(:) !
    real,    intent(out) :: IDUM2(:) !
    real,    intent(out) :: IDUM3(:) !
    real,    intent(in) :: IEPSI(:) !
    real,    intent(out) :: ICOEF1(:) !
    real,    intent(out) :: ICOEF2(:) !
    real,    intent(out) :: IALP(:) !
    real,    intent(out) :: IDALP(:) !
    real,    intent(in) :: IWRK1(:) !
    real,    intent(in) :: IWRK2(:) !
    integer, intent(in) :: LM !
    integer, intent(in) :: LA !
    integer, intent(in) :: ILRS(:) !
    integer, intent(in) :: ILRA(:) !

    !EXTERNAL GGGGN

    !Locals:
    INTEGER DATE,DEET,NLANL
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    INTEGER IER,IG1,IG2,IG3,IG4,IP1,IP2,IP3
    INTEGER IREC,IRR,IT,KSYM
    INTEGER K,K0,K2,KHEM
    INTEGER N,NI,NJ,NK,NPAS
    INTEGER LVANL(MAXLEV)
    character(len=12) :: CETIK
    character(len=1) :: CGRTYP,CTYPV
    character(len=4) :: CNOMV

    KSYM = 1

    DO IT=1, NITEMS
      IF (CITMPRE(IT) .EQ. 'VV') cycle
      IREC = FSTINF(IUNI,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CITMPRE(IT))

      !_______TROUVE LA LISTE DE NIVEAUX POUR UN ITEM
      IER = FSTINL(IUNI,NI,NJ,NK,-1,' ',-1,-1,-1,' ',CITMPRE(IT), &
                   LVANL,NLANL,MAXLEV)
      DO N=1,NLANL
        IER = FSTPRM(LVANL(N),DATE,DEET,NPAS,NI,NJ,NK,NBITS,DTYP,IP1, &
                     IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,IG3,    &
                      IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        LVANL(N) = IP1
      end DO

      DO K0=1,NLANL,NKNIV

        !_________LECTURE DES CHAMPS
        DO K=K0,MIN(NLANL,K0+NKNIV-1)
          K2 = K-K0+1
          IRR = FSTLIR(FLD1(1,K2),IUNI,NI,NJ,NK,-1,CETIK,LVANL(K), &
                       IP2,-1,CTYPV,CITMPRE(IT))

          IF (CITMPRE(IT) .EQ. 'UU') THEN
            IRR = FSTLIR(FLD2(1,K2),IUNI,NI,NJ,NK,-1,CETIK, &
                         LVANL(K),IP2,-1,CTYPV,'VV')
          ENDIF
        end DO

        KHEM = IG1
        IF(KHEM .EQ. 0 ) KSYM = 0
        CALL GGGGN(FLD1,FLD2,FLD3,FLD4,LONE, &
                   NLATHE,LATE,LONS,NLATHS,LATS,KHEM,KSYM,IT,    &
                   MIN(NKNIV,NLANL+1-K0),citmpre,                &
                   ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,    &
                   IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2,   &
                   LM,LA,ILRS,ILRA)

        !_________ECRITURE DES CHAMPS
        DO K=K0,MIN(NLANL,K0+NKNIV-1)
          K2 = K-K0+1
          IER = FSTECR(FLD3(1,K2),FLD3(1,K2),NPACK,IUNO,DATE,  &
                       DEET,NPAS,LONS,LATS,1,LVANL(K),IP2,IP3, &
                       CTYPV,CITMPRE(IT),CETIK,CGRTYP,         &
                       IG1,IG2,IG3,IG4,1,.TRUE.)

          IF (CITMPRE(IT) .EQ. 'UU') THEN
            IER=FSTECR(FLD4(1,K2),FLD4(1,K2),NPACK,IUNO,DATE,  &
                       DEET,NPAS,LONS,LATS,1,LVANL(K),IP2,IP3, &
                       CTYPV,CITMPRE(IT+1),CETIK,CGRTYP,       &
                       IG1,IG2,IG3,IG4,1,.TRUE.)
          ENDIF
        end DO
      end DO
    end DO

  end subroutine dogggg

  !--------------------------------------------------------------------------
  ! ggggn (private)
  !--------------------------------------------------------------------------
  subroutine ggggn(FLD1,FLD2,FLD3,FLD4,LONE,NLATHE,LATE,        &
                   LONS,NLATHS,LATS,KHEM,KSYM,IT,NKNIV,CITMPRE, &
                   ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3,   &
                   IEPSI,ICOEF1,ICOEF2,IALP,IDALP,IWRK1,IWRK2,  &
                   LM,LA,ILRS,ILRA)
    !
    !:Purpose: ANALYSE SPECTRALE DES CHAMPS D'ENTREE
    !
    !AUTEUR   - C. THIBEAULT  C. CHARETTE  JAN 91
    !              FAIT A PARTIR DU CODE DE GGFILN
    !
    !REVISION 1.  B. BRASNETT MAY 1997
    !             TEST FOR U COMPONENT OF WIND EXPLICITLY RATHER THAN ITEM 1
    !
    !NOTES    - DANS LE CAS DE U, V LA TRANSFORMATION SE FAIT D'ABORD
    !           A Q, D. CE SONT Q ET D QUI SONT FILTRES SPECTRALEMENT.
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IT ! ITEM
    integer, intent(in) :: LATE ! NOMBRE DE LATITUDES LU DU FICHIER
    integer, intent(in) :: LATS ! NOMBRE DE LATITUDES LU DU FICHIER
    integer, intent(in) :: LONE ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    integer, intent(in) :: LONS ! NOMBRE DE POINTS SUR CERCLE DE LATITUDE
    integer, intent(in) :: NLATHE ! NOMBRE DE LATITUDES DANS UNE HEMISPHERE
    integer, intent(in) :: NLATHS ! NOMBRE DE LATITUDES DANS UNE HEMISPHERE
    integer, intent(in) :: KHEM ! HEMISPHERE, 1=N, 2=S, 0=G
    integer, intent(in) :: KSYM ! SYMETRIE, +1=SYMETRIQUE, -1=ANTISYMETRIQUE
    integer, intent(in) :: NKNIV ! NOMBRE DE NIVEAUX A PROCESSER
    real,    intent(inout) :: FLD1(LONE*LATE,NKNIV) ! CHAMPS D'ENTREE
    real,    intent(inout) :: FLD2(LONE*LATE,NKNIV) ! CHAMPS D'ENTREE
    real,    intent(inout) :: FLD3(LONS*LATS,NKNIV) ! CHAMPS DE SORTIE
    real,    intent(inout) :: FLD4(LONS*LATS,NKNIV) ! CHAMPS DE SORTIE
    character(len=4), intent(in) :: CITMPRE(IT) !
    ! COMMON /RESPAC2/
    real,    intent(out) :: ICOA(:) !
    real,    intent(out) :: IW(:) !
    real,    intent(out) :: ISIA(:) !
    real,    intent(out) :: IRAD(:) !
    real,    intent(out) :: IWOCS(:) !
    real,    intent(out) :: IDUM1(:) !
    real,    intent(out) :: IDUM2(:) !
    real,    intent(out) :: IDUM3(:) !
    real,    intent(in) :: IEPSI(:) !
    real,    intent(out) :: ICOEF1(:) !
    real,    intent(out) :: ICOEF2(:) !
    real,    intent(out) :: IALP(:) !
    real,    intent(out) :: IDALP(:) !
    real,    intent(in) :: IWRK1(:) !
    real,    intent(in) :: IWRK2(:) !
    integer, intent(in) :: LM !
    integer, intent(in) :: LA !
    integer, intent(in) :: ILRS(:) !
    integer, intent(in) :: ILRA(:) !

    !Locals:
    real, allocatable :: WRKA(:),WRKB(:),WRKC(:)

    allocate(WRKA(LONE+2))
    allocate(WRKB(LONE+2))
    allocate(WRKC(LONE+2))

    !_____COMPOSANTES DES VENTS
    IF (CITMPRE(IT) .EQ. 'UU') THEN
      CALL GAUSS(NLATHE,ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3)

      CALL GWAQDN(ICOEF1,ICOEF2,ILRA,ILRS,  &
                  LM,FLD1,FLD2,LONE,NLATHE, &
                  ICOA,ISIA,IWOCS,KHEM,     &
                  IALP,IDALP,IEPSI,ILRS,    &
                  LA,WRKA,WRKB,WRKC,IWRK1,IWRK2,1.0,LATE,NKNIV)

      CALL GAUSS(NLATHS,ICOA,IW,ISIA,IRAD, &
                 IWOCS,IDUM1,IDUM2,IDUM3)

      CALL QDAGWN(FLD3,FLD4,LONS,NLATHS,ICOEF1,ICOEF2, &
                  ILRA,ILRS,LM,ICOA,ISIA,KHEM,         &
                  IALP,IDALP,IEPSI,ILRS,               &
                  LA,IWRK1,IWRK2,WRKA,WRKB,WRKC,1.0,LATS,NKNIV)

    ELSE
      !_____SCALAIRES
      CALL GAUSS(NLATHE,ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3)

      CALL GGASPN(ICOEF1,ILRS,LM,KSYM,FLD1,LONE,NLATHE, &
                  ICOA,IW,KHEM,IALP,IEPSI,              &
                  ILRS,LA,IWRK1,IWRK2,WRKA,LATE,NKNIV)

      CALL GAUSS(NLATHS,ICOA,IW,ISIA,IRAD,IWOCS,IDUM1,IDUM2,IDUM3)

      CALL SPAGGN(FLD3,LONS,NLATHS,ICOA,KHEM,ICOEF1, &
                  ILRS,LM,KSYM,IALP,IEPSI,           &
                  ILRS,LA,IWRK1,IWRK2,WRKA,LATS,NKNIV)
    ENDIF

    deallocate(WRKA)
    deallocate(WRKB)
    deallocate(WRKC)

  end subroutine ggggn

  !--------------------------------------------------------------------------
  ! psangg (private)
  !--------------------------------------------------------------------------
  subroutine psangg(FLD,FLD2,NITAR,NJTAR,NITRL,NJTRL,    &
                    NLANL,CITANL,LVANL,INDTRL,CETKANL,   &
                    CGTPTAR,IG1TAR,IG2TAR,IG3TAR,IG4TAR, &
                    LIMLVHU,ISTAMP,NPACK,WRK,ISTAT,      &
                    IUTRIAL,IUOMANAL,IUOMARES)
    !
    !:Purpose: ANALYSES SUR GRILLE GAUSSIENNE.
    !          PRODUIRE LES ANALYSES SUR LA GRILLE GAUSSIENNE "TARGET".
    !          LIT LES CHAMPS D'ESSAI
    !          LIT LES RESIDUS ANALYSES ET LES ADDITIONNENT AU
    !          CHAMP D'ESSAI POUR PRODUIRE LES CHAMPS ANALYSES. DES
    !          LIMITES SONT IMPOSEES SUR LES VALEURS DES ANALYSES DE T-TD.
    !          (APPEL A BOUNDS)
    !
    !AUTEUR   - C. THIBEAULT  C. CHARETTE  - JAN 86
    !
    !REVISION 001 - C. THIBEAULT  MAI 91
    !               CONVERSION AUX FICHIERS STANDARDS 1989
    !
    !REVISION 002 - J. HALLE MARS 92
    !               CHAMPS DE TRAVAIL ADDITIONNELS PASSES EN ARGUMENTS.
    !               NECESSAIRES A PSANGG POUR L'UTILISATION DES FONCTIONS
    !               THERMODYNAMIQUES DU MODELE. ES ANALYSE AU-DESSUS DE
    !               LIMLVHU. RESIDUS DE ES AUSSI CALCULES
    !               AU-DESSUS DE LIMLVHU.
    !
    !REVISION 003 - J. HALLE JANVIER 93
    !               DONNEES HUMSAT.
    !
    !REVISION 004 - J. HALLE  MAR 93
    !               TRANSFORMATIONS DE LA VARIABLE D'HUMIDITE.
    !               SATURATION PAR RAPPORT A L'EAU AU LIEU DE LA GLACE
    !               QUAND LA TEMPERATURE EST SOUS ZERO DEGRES CELSIUS.
    !
    !REVISION 005 - J. HALLE  MAR 93
    !               MODIFIER LE TRAITEMENT DE L'HUMIDITE AU-DESSUS DE
    !               300MB, SELON UNE METHODE DEVELOPPEE PAR CLAUDE GIRARD.
    !
    !REVISION 006 - B. BRASNETT APR 93
    !               ADD A SURFACE DEWPOINT DEPRESSION ANALYSIS
    !
    implicit none

    !Arguments:
    integer, intent(in) :: IG1TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: IG2TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: IG3TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: IG4TAR ! PARAMETRES DE LA GRILLE "TARGET"
    integer, intent(in) :: INDTRL ! INDEX DANS LE CHAMP D'ESSAI QUI CORRESPOND A LA GRILLE "TARGET".
    integer, intent(in) :: ISTAMP ! DATE DES ANALYSES
    integer, intent(in) :: LIMLVHU ! NIVEAU SUPERIEUR POUR LES ANALYSES DE T-TD EN MB
    integer, intent(in) :: NITRL ! DIMENSIONS DE LA GRILLE "TRIAL"
    integer, intent(in) :: NJTRL ! DIMENSIONS DE LA GRILLE "TRIAL"
    integer, intent(in) :: NLANL !
    integer, intent(inout) :: NPACK !
    integer, intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    integer, intent(in) :: NITAR ! DIMENSIONS DE LA GRILLE "TARGET"
    integer, intent(in) :: NJTAR ! DIMENSIONS DE LA GRILLE "TARGET"
    integer, intent(in) :: LVANL(NLANL) ! NIVEAUX D'ANALYSE EN MB
    real,    intent(out) :: FLD(NITAR,NJTAR) ! TABLEAU POUR LA GRILLE "TARGET"
    real,    intent(out) :: FLD2(NITRL,NJTRL,4) ! TABLEAU POUR LA GRILLE "TRIAL"
    real,    intent(out) :: WRK(NITAR,4) ! TABLEAU DE TRAVAIL
    character(len=12), intent(in) :: CETKANL ! ETIQUETTE DES CHAMPS ANALYSES
    character(len=1),  intent(in) :: CGTPTAR ! PARAMETRES DE LA GRILLE "TARGET"
    character(len=4),  intent(in) :: CITANL(sfcoa_ITEMS) ! NOM DES VARIABLES ANALYSEES
    integer, intent(in) :: IUTRIAL
    integer, intent(in) :: IUOMANAL
    integer, intent(in) :: IUOMARES

    !EXTERNAL DATMGP,MFOEW

    !Locals:
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    INTEGER IGX2,IGX3,IGX4,IHOUR,ILG,ITIME
    INTEGER I,IER,IREC,IREC1,IRR,IRV,IT,ITT,IVALID,IXX2,J
    INTEGER LEVX,NIX,NJX,NK2,NKX,NLAT,NPAS,KHEM,KSYM,K0
    INTEGER IDAT(14)
    INTEGER  MODP
    real :: PRS1, PRS2
    LOGICAL  SWTT, SWPH
    character(len=12) :: CETIKET
    character(len=4) :: CNOMX
    character(len=1) :: CGRTYP,CTYPVAR

    KSYM = 1
    MODP = 0
    SWTT = .TRUE.
    SWPH = .FALSE.
    DO IT=1, 14
      IDAT(IT) = 0
    end DO

    IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS'   .OR. &
        CITANL(ITEMT).EQ.'TM' .OR.                              &
        CITANL(ITEMT).EQ.'UV' .OR. CITANL(ITEMT).EQ.'BIAS' .OR. &
        CITANL(ITEMH).EQ.'PR' .OR. CITANL(ITEMT).EQ.'SSSA') THEN
      IDAT(14) = ISTAMP
      CALL DATMGP(IDAT)
    ENDIF

    DO  K0=1,NLANL
      DO IT=1, ITEMS4
        ITT = IT
        IF (IT .GT. 1) ITT = ITT+1
        IF(CITANL(ITT) .EQ. 'YY' ) cycle

        !___BYPASS DES CALCULS D'HUMIDITE AU-DESSUS DE LIMLVHU
        IF (.NOT. (CITANL(ITEMZ) .EQ. 'PN'   .OR.              &
                   CITANL(ITEMT) .EQ. 'TS'   .OR.              &
                   CITANL(ITEMT) .EQ. 'TM'   .OR.              &
                   CITANL(ITEMT) .EQ. 'BIAS' .OR.              &
                   CITANL(ITEMT) .EQ. 'SSSA' .OR.              &
                   CITANL(ITEMH) .EQ. 'PR') .AND. ITT.EQ.ITEMH &
              .AND. LVANL(K0).LT.LIMLVHU) cycle

        IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS'   .OR. &
            CITANL(ITT)  .EQ.'TM' .OR. CITANL(ITT)  .EQ.'SD'   .OR. &
            CITANL(ITT)  .EQ.'UV' .OR. CITANL(ITT)  .EQ.'BIAS' .OR. &
            CITANL(ITT)  .EQ.'PR' .OR. CITANL(ITT)  .EQ.'SSSA') THEN
          IREC  = FSTINF(IUTRIAL,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ',CITANL(ITT))
          IREC1 = FSTINF(IUOMARES,NIX,NJX,NKX,-1,' ',-1,-1,-1,' ',CITANL(ITT))
        ELSE
          IREC  = FSTINF(IUTRIAL,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,' ',CITANL(ITT))
          IREC1 = FSTINF(IUOMARES,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,' ',CITANL(ITT))
        ENDIF

        IF (IREC .LT. 0  .OR.  IREC1 .LT. 0) THEN
          ISTAT = 0
          CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1)
          ISTAT = 0
          RETURN
        ENDIF

        IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP, &
                     LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,   &
                     KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                     EXT3)

        !_________LECTURE DES CHAMPS D'ESSAI (TRIAL)
        IRR = FSTLIR(FLD2(1,1,1),IUTRIAL,NIX,NJX,NKX,-1,CETIKET,LVANL(K0), &
                     IHOUR,-1,CTYPVAR,CITANL(ITT))

        IF (IT .EQ. 1) THEN
          IRV = FSTLIR(FLD2(1,1,2),IUTRIAL,NIX,NJX,NKX,-1,CETIKET, &
                       LVANL(K0),IHOUR,-1,CTYPVAR,CITANL(ITEMV))
        ENDIF
        WRITE(6,*)' PSANGG-IRR ',IRR

        !_________LECTURE DES CHAMPS TARGET
        IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS'   .OR. &
            CITANL(ITT)  .EQ.'TM' .OR. CITANL(ITT)  .EQ.'SD'   .OR. &
            CITANL(ITT)  .EQ.'UV' .OR. CITANL(ITT)  .EQ.'BIAS' .OR. &
            CITANL(ITT)  .EQ.'PR' .OR. CITANL(ITT)  .EQ.'SSSA') THEN
          IREC = FSTLIR(FLD(1,1),IUOMARES,NIX,NJX,NK2,-1,' ',-1, &
                        -1,-1,'R',CITANL(ITT))
        ELSE
          IREC = FSTLIR(FLD(1,1),IUOMARES,NIX,NJX,NK2,-1,' ',LVANL(K0), &
                        -1,-1,'R',CITANL(ITT))
        ENDIF

        DO I=1,NITAR
          DO J=1,NJTAR
            FLD(I,J) = FLD(I,J) + FLD2(I,J+INDTRL-1,1)
          end DO
        end DO

        !_________ECRITURE DES ANALYSES
        IF (CITANL(ITT).EQ.'ES' .AND. LVANL(K0).GE.LIMLVHU) then
          CALL BOUNDS(FLD(1,1),0.0,30.0,NITAR*NJTAR)
        end IF

        IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS'   .OR. &
            CITANL(ITT)  .EQ.'TM' .OR. CITANL(ITT)  .EQ.'SD'   .OR. &
            CITANL(ITT)  .EQ.'UV' .OR. CITANL(ITT)  .EQ.'BIAS' .OR. &
            CITANL(ITT)  .EQ.'PR' .OR. CITANL(ITT)  .EQ.'SSSA') THEN
          IF (CITANL(ITT) .EQ. 'SD') THEN
            DO I=1,NITAR
              DO J=1,NJTAR
                FLD(I,J) = MAX(0.0,FLD(I,J))
              end DO
            end DO
            NPACK = -1*NBITS
          ENDIF

          IER = FSTECR(FLD(1,1),FLD(1,1),NPACK,IUOMANAL,ISTAMP,0, &
                       0,NITAR,NJTAR,1,0,0,IDAT(5),'A',           &
                       CITANL(ITT),CETKANL,CGTPTAR,IG1TAR,IG2TAR, &
                       IG3TAR,IG4TAR,1,.TRUE.)
        ELSE
          IER = FSTECR(FLD(1,1),FLD(1,1),NPACK,IUOMANAL,ISTAMP,0, &
                       NPAS,NITAR,NJTAR,1,LVANL(K0),0,0,'A',      &
                       CITANL(ITT),CETKANL,CGTPTAR,IG1TAR,IG2TAR, &
                       IG3TAR,IG4TAR,1,.TRUE.)
        ENDIF

        IF (IT .EQ. 1) THEN
          IREC = FSTLIR(FLD(1,1),IUOMARES,NIX,NJX,NK2,-1,' ',LVANL(K0), &
                        -1,-1,'R',CITANL(ITEMV))
          DO I=1,NITAR
            DO J=1,NJTAR
              FLD(I,J) = FLD(I,J) + FLD2(I,J+INDTRL-1,2)
            end DO
          end DO

          IER = FSTECR(FLD(1,1),FLD(1,1),NPACK,IUOMANAL,ISTAMP,0,   &
                       NPAS,NITAR,NJTAR,1,LVANL(K0),0,0,'A',        &
                       CITANL(ITEMV),CETKANL,CGTPTAR,IG1TAR,IG2TAR, &
                       IG3TAR,IG4TAR,1,.TRUE.)
        ENDIF

      end DO
    end DO

    !____TRAITEMENT DE L'HUMIDITE AU-DESSUS DE 300MB,
    !    SELON UNE METHODE DEVELOPPEE PAR CLAUDE GIRARD,
    !    C'EST-A-DIRE:
    !          MODIFIER L'HUMIDITE SPECIFIQUE EN HAUT DE 300 MB.
    !          EN FAIT, RECALCULER CETTE HUMIDITE, EN EXTRAPOLANT
    !          A L'ORDRE ZERO, I.E. EN MAINTENANT CONSTANT:
    !            A) L'HUMIDITE RELATIVE LORSQUE LA TEMPERATURE DIMINUE
    !               AFIN DE SIMULER CE QUI SE PASSE SOUS LA TROPOPAUSE.
    !            B) L'HUMIDITE SPECIFIQUE LORSQUE LA TEMPERATURE AUGMENTE.
    !               AFIN DE SIMULER CE QUI SE PASSE AU-DESSUS DE LA TROPOPAUSE.
    IF (CITANL(ITEMH).NE.'ES') RETURN

    !_____RETURN FROM THIS POINT IF ONLY 1000 MB LEVEL IS BEING ANALYSED
    !     (SFC ANALYSES)
    IF (NLANL .EQ. 1 .AND. LVANL(1) .EQ. 1000)  RETURN

    !____D'ABORD CALCULER HU A LIMLVHU.
    !    AUSSI GARDER EN MEMOIRE HU (FLD2(1,1,3) ET
    !                            TT (FLD2(1,1,4)
    !
    !___LECTURE DE LA TEMPERATURE DE L'ANALYSE A LIMLVHU
    !
    IREC = FSTINF(IUOMANAL,NIX,NJX,NKX,-1,' ',LIMLVHU,-1,-1,' ','TT')
    IF (IREC .LT. 0 ) THEN
      ISTAT = 0
      CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1)
      ISTAT = 0
      RETURN
    ENDIF

    IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP, &
                 LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,   &
                 KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                 EXT3)

    IRR = FSTLIR(FLD2(1,1,3),IUOMANAL,NIX,NJX,NKX,-1,CETIKET,LIMLVHU, &
                 IHOUR,-1,CTYPVAR,'TT')
    WRITE(6,*)' PSANGG-IRR ',IRR

    !___LECTURE DE (T-TD) DE L'ANALYSE A LIMLVHU
    IRR = FSTLIR(FLD2(1,1,4),IUOMANAL,NIX,NJX,NKX,-1,CETIKET,LIMLVHU, &
                 IHOUR,-1,CTYPVAR,'ES')
    WRITE(6,*)' PSANGG-IRR ',IRR
    IF (IREC .LT. 0 ) THEN
      ISTAT = 0
      CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1)
      ISTAT = 0
      RETURN
    ENDIF

    !__CALCULER HU A LIMLVHU
    DO J=1,NJTAR
      DO I=1,NITAR
        WRK(I,1) =  FLD2(I,J,4)
        WRK(I,2) =  FLD2(I,J,3) + 273.16
        WRK(I,3) =  real(LIMLVHU) * 100.0
        WRK(I,4) =  0.0
      end DO
      CALL MESAHU(FLD2(1,J,4), WRK(1,1), WRK(1,2), WRK(1,3), &
                  WRK(1,4), MODP, SWTT, SWPH, NITAR, 1, NITAR)
    end DO

    !__CALCULS DE L'HUMIDITE AU DESSUS DE LIMLVHU.
    !  LES CHAMPS ES ANALYSES ET LEURS RESIDUS SONT ECRITS SUR DISQUE.
    DO K0=1,NLANL
      IF ( LVANL(K0).GE.LIMLVHU ) cycle

      !___LECTURE DE LA TEMPERATURE DE L'ANALYSE AU NIVEAU K0
      IREC = FSTINF(IUOMANAL,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,' ','TT')
      IF (IREC .LT. 0 ) THEN
        ISTAT = 0
        CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1)
        ISTAT = 0
        RETURN
      ENDIF

      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP, &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,   &
                   KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                   EXT3)

      IRR = FSTLIR(FLD2(1,1,1),IUOMANAL,NIX,NJX,NKX,-1,CETIKET,LVANL(K0), &
                   IHOUR,-1,CTYPVAR,'TT')
      WRITE(6,*)' PSANGG-IRR ',IRR

      !__CALCULER HU PUIS ES AU NIVEAU K0
      PRS1 =  real(LVANL(K0-1)) * 100.0
      PRS2 =  real(LVANL(K0  )) * 100.0
      DO J=1,NJTAR
        DO I=1,NITAR
          WRK(I,3) =  FLD2(I,J,1) + 273.16
          WRK(I,4) =  FLD2(I,J,3) + 273.16
        end DO

        CALL  MFOEW ( WRK(1,1), WRK(1,3), NITAR, 1, NITAR )
        CALL  MFOEW ( WRK(1,2), WRK(1,4), NITAR, 1, NITAR )

        DO I=1,NITAR
          FLD2(I,J,4) = MIN( (WRK(I,1)*PRS1)/ (WRK(I,2)*PRS2), 1.0 ) *FLD2(I,J,4)
          IF ( LVANL(K0) .LE. 100.0 ) THEN
            FLD2(I,J,4) = MIN( 2.5E-6, FLD2(I,J,4) )
          ENDIF
        end DO

        DO I=1,NITAR
          WRK(I,1) =  FLD2(I,J,4)
          WRK(I,2) =  FLD2(I,J,1) + 273.16
          WRK(I,3) =  PRS2
          WRK(I,4) =  0.0
        end DO
        CALL MHUAES(FLD2(1,J,2), WRK(1,1), WRK(1,2), WRK(1,3),  &
                    WRK(1,4), MODP, SWTT, SWPH, NITAR, 1, NITAR)
      end DO

      !___ECRITURE DES ANALYSES
      CALL BOUNDS(FLD2(1,1,2),0.0,300.0,NITAR*NJTAR)
      IER = FSTECR(FLD2(1,1,2),FLD(1,1),NPACK,IUOMANAL,ISTAMP,0, &
                   0,NITAR,NJTAR,1,LVANL(K0),0,0,'A',            &
                   CITANL(ITEMH),CETKANL,CGTPTAR,IG1TAR,IG2TAR,  &
                   IG3TAR,IG4TAR,1,.TRUE.)

      !**  GARDER EN MEMOIRE LA TEMPERATURE DE CE NIVEAU
      DO I=1,NITAR
        DO J=1,NJTAR
          FLD2(I,J,3) = FLD2(I,J,1)
        end DO
      end DO

      !___LECTURE DE L'HUMIDITE (ES) DU CHAMP D'ESSAI AU NIVEAU K0
      IREC = FSTINF(IUTRIAL,NIX,NJX,NKX,-1,' ',LVANL(K0),-1,-1,' ',CITANL(ITEMH))
      IF (IREC .LT. 0 ) THEN
        ISTAT = 0
        CALL SENDMSG('OA','PSANGG-CHAMP DESIRE NON DISPONIBLE',1)
        ISTAT = 0
        RETURN
      ENDIF

      IER = FSTPRM(IREC,ITIME,IVALID,NPAS,ILG,NLAT,NKX,NBITS,DTYP, &
                   LEVX,IHOUR,IXX2,CTYPVAR,CNOMX,CETIKET,CGRTYP,   &
                   KHEM,IGX2,IGX3,IGX4,SWA,LNG,DLTF,UBC,EXT1,EXT2, &
                   EXT3)
      IRR = FSTLIR(FLD2(1,1,1),IUTRIAL,NIX,NJX,NKX,-1,CETIKET,LVANL(K0), &
                   IHOUR,-1,CTYPVAR,CITANL(ITEMH))
      WRITE(6,*)' PSANGG-IRR ',IRR

      !**  CALCULER LES RESIDUS DE ES SUR PRESSION
      DO I=1,NITAR
        DO J=1,NJTAR
          FLD2(I,J,1) = FLD2(I,J,2) - FLD2(I,J+INDTRL-1,1)
        end DO
      end DO

      !___ECRITURE DES RESIDUS ES SUR PRESSION
      IER = FSTECR(FLD2(1,1,1),FLD(1,1),NPACK,IUOMARES,ISTAMP,0, &
                   0,NITAR,NJTAR,1,LVANL(K0),0,0,'R',            &
                   CITANL(ITEMH),CETKANL,CGTPTAR,IG1TAR,IG2TAR,  &
                   IG3TAR,IG4TAR,1,.TRUE.)

    end DO

  end subroutine psangg

  !--------------------------------------------------------------------------
  ! mesahu (private)
  !--------------------------------------------------------------------------
  subroutine mesahu(HU,ES,TX,PX,LNPS,MODP,SWTT,SWPH,NI,NK,N)
    !
    !:Purpose: PASSAGE DE ES A HU
    !          CALCULE L'HUMIDITE SPECIFIQUE A PARTIR DE L'ECART DU POINT
    !          DE ROSEE, DE LA TEMPERATURE ET DE LA PRESSION.
    !          LES 'SWITCHES' LOGIQUES 'SWTT' ET 'SWPH' INDIQUENT SI ON
    !          PASSE EN ARGUMENTS TT OU TV, ET SI ON VEUT TENIR COMPTE
    !          DE LA PHASE GLACE DANS LES CALCULS DE SATURATION.
    !          LA CLE 'MODP' INDIQUE LE MODE DE PASSAGE DE LA PRESSION.
    !
    !AUTEUR  N. BRUNET - JAN 91
    !
    !REVISION 001 B. BILODEAU - AOUT 1991 - ADAPTATION A UNIX
    !
    !
    implicit none

    !Arguments:
    !     MODP - MODE DE PASSAGE DE LA PRESSION
    !            (UNITES S.I. SEULEMENT)
    !       *MODP=0 SIGNIFIE QU'ON PASSE DES NIVEAUX DE PRESSION
    !               DANS 'PX'.
    !       *MODP=1 SIGNIFIE QU'ON PASSE LES NIVEAUX SIGMA DANS 'PX'
    !               ET LES PS DANS 'LNPS'. (PS=PRESSION EN SURFACE).
    !       *MODP=2 SIGNIFIE QU'ON PASSE LES LN NIVEAUX SIGMA DANS 'PX'
    !               ET LES LNPS DANS 'LNPS'.
    !       *MODP=3 SIGNIFIE QUE LA PRESSION, EN TOUS POINTS,
    !               EST PASSEE DANS 'LNPS(NI,*)'.(UNITE = PA).
    !       *MODP=4 COMME MODP=2,SAUF QUE LNPS EST EN MB.
    !               (EXCEPTION A L'EMPLOI DES UNITES S.I.).
    !       *MODP=5 SIGNIFIE QU'ON PASSE LES LN DES NIVEAUX DE
    !               PRESSION DANS 'PX' - EN MB.
    !               (AUTRE EXCEPTION AU SYSTEME S.I.)
    integer, intent(in) :: NI ! DIMENSION HORIZONTALE
    integer, intent(in) :: NK ! DIMENSION VERTICALE
    integer, intent(in) :: N ! NOMBRE DE POINTS TRAITES
    integer, intent(in) :: MODP !  VOIR 'MODP'
    real,    intent(out) :: HU(NI,NK) ! HUMIDITE SPECIFIQUE EN KG/KG
    real,    intent(in) :: ES(NI,NK) ! (T-TD) EN DEG C
    real,    intent(in) :: TX(NI,NK) ! TEMP. OU TEMP. VIRTUELLE EN DEG K
    real,    intent(in) :: PX(NK) ! VOIR 'MODP'
    real,    intent(in) :: LNPS(NI,4) ! VOIR 'MODP'
    logical, intent(in) :: SWTT ! SWTT - SI .TRUE., ON PASSE TT EN ARGUMENT, SI .FALSE., ON PASSE TV EN ARGUMENT,
    logical, intent(in) :: SWPH ! SI .TRUE., PHASE EAU ET GLACE CONSIDEREE, SI .FALSE., PHASE EAU SEULEMENT, POUR TOUTE TEMP.

    !Locals:
    REAL, allocatable :: PN(:), TP(:)
    REAL E, TD, TEMP1
    INTEGER K, I, ITER, NITER

    ! ALLOCATION DE L'ESPACE DE TRAVAIL
    allocate(PN((2*N)))
    allocate(TP(N))
    IF(SWTT)THEN
      NITER = 1
    ELSE
      NITER = 10
    END IF

    DO K=1,NK
      call modpr2(MODP,PN,PX,LNPS,K,N,NI,NK)

      DO I=1,N
        TP(I) = TX(I,K)
      end DO

      DO ITER=1,NITER
        DO I=1,N
          TD = TP(I) - ES(I,K)
          IF(SWPH)THEN
            E = FOEW(TD)
          ELSE
            E = FOEWA(TD)
          END IF
          TEMP1   = PN(I)
          HU(I,K) = FOQFE(E,TEMP1)
          TP(I) = FOTTV(TX(I,K),HU(I,K))
        end DO
      end DO
    end DO

    ! RELACHEMENT DE L'ESPACE DE TRAVAIL
    deallocate(PN)
    deallocate(TP)

  end subroutine mesahu

  !--------------------------------------------------------------------------
  ! mfoew (private)
  !--------------------------------------------------------------------------
  subroutine mfoew(EW,TT,NI,NK,N)
    !
    !:Purpose: TENSION DE VAPEUR SATURANTE
    !          CALCULE LA TENSION DE VAPEUR SATURANTE EW OU EI.
    !          PHASE EAU OU GLACE CONSIDEREE, SELON LA TEMPERATURE.
    !
    !AUTEUR  N. BRUNET - JAN 91
    !
    implicit none

    !Arguments:

    !Locals:
    integer, intent(in) :: NI ! DIMENSION HORIZONTALE
    integer, intent(in) :: NK ! DIMENSION VERTICALE
    integer, intent(in) :: N ! NOMBRE DE POINTS TRAITES
    real,    intent(out) :: EW(NI,NK) ! TENSION DE VAPEUR SATURANTE EN PA
    real,    intent(in) :: TT(NI,NK) ! TEMPERATURE EN DEG K

    !Locals:
    INTEGER K, I

    DO K=1,NK
      DO I=1,N
        EW(I,K) = FOEW(TT(I,K))
      end DO
    end DO

  end subroutine mfoew

  !--------------------------------------------------------------------------
  ! mhuaes (private)
  !--------------------------------------------------------------------------
  subroutine mhuaes(ES,HU,TX,PX,LNPS,MODP,SWTT,SWPH,NI,NK,N)
    !
    !:Purpose: PASSAGE DE HU A ES
    !          CALCULE L'ECART DU POINT DE ROSEE (T-TD=ES) A PARTIR DE
    !          L'HUMIDITE SPECIFIQUE, DE LA TEMPERATURE ET DE LA PRESSION.
    !          LES 'SWITCHES' LOGIQUES 'SWTT' ET 'SWPH' INDIQUENT SI ON
    !          PASSE EN ARGUMENTS TT OU TV, ET SI ON VEUT TENIR COMPTE
    !          DE LA PHASE GLACE DANS LES CALCULS DE SATURATION.
    !          LA CLE 'MODP' INDIQUE LE MODE DE PASSAGE DE LA PRESSION.
!
    !          SI HU EST .LE.0, ON NE CHANGE PAS LA VALEUR DE HU, MAIS
    !          ON OFFRE, COMME ARGUMENT AUX FONCTIONS INTERNES,
    !          MAX(HU,0.0000000001). CECI POUR EMPECHER L'OCCURENCE
    !          D'UN LOG D'UN NOMBRE NEGATIF.
    !
    !AUTEUR  N. BRUNET - JAN 91
    !
    !REVISION 001 B. BILODEAU - AOUT 1991 - ADAPTATION A UNIX
    !
    implicit none

    !Arguments:
    !     MODP - MODE DE PASSAGE DE LA PRESSION
    !            (UNITES S.I. SEULEMENT)
    !       *MODP=0 SIGNIFIE QU'ON PASSE DES NIVEAUX DE PRESSION
    !               DANS 'PX'.
    !       *MODP=1 SIGNIFIE QU'ON PASSE LES NIVEAUX SIGMA DANS 'PX'
    !               ET LES PS DANS 'LNPS'. (PS=PRESSION EN SURFACE).
    !       *MODP=2 SIGNIFIE QU'ON PASSE LES LN NIVEAUX SIGMA DANS 'PX'
    !               ET LES LNPS DANS 'LNPS'.
    !       *MODP=3 SIGNIFIE QUE LA PRESSION, EN TOUS POINTS,
    !               EST PASSEE DANS 'LNPS(NI,*)'.(UNITE = PA).
    !       *MODP=4 COMME MODP=2,SAUF QUE LNPS EST EN MB.
    !               (EXCEPTION A L'EMPLOI DES UNITES S.I.).
    !       *MODP=5 SIGNIFIE QU'ON PASSE LES LN DES NIVEAUX DE
    !               PRESSION DANS 'PX' - EN MB.
    !               (AUTRE EXCEPTION AU SYSTEME S.I.)
    integer, intent(in) :: NI ! DIMENSION HORIZONTALE
    integer, intent(in) :: NK ! DIMENSION VERTICALE
    integer, intent(in) :: N ! DIMENSION VERTICALE
    integer, intent(in) :: MODP !  VOIR 'MODP'
    real,    intent(out) :: ES(NI,NK) ! ECART DU POINT DE ROSEE EN DEG C
    real,    intent(in) :: HU(NI,NK) ! HUMIDITE SPECIFIQUE EN KG/KG
    real,    intent(in) :: TX(NI,NK) ! TEMP. OU TEMP. VIRTUELLE EN DEG K
    real,    intent(in) :: PX(NK) ! VOIR 'MODP'
    real,    intent(in) :: LNPS(NI,*) ! VOIR 'MODP'
    logical, intent(in) :: SWTT ! SI .TRUE., ON PASSE TT EN ARGUMENT, SI .FALSE., ON PASSE TV EN ARGUMENT
    logical, intent(in) :: SWPH ! SI .TRUE., PHASE EAU ET GLACE CONSIDEREE, SI .FALSE., PHASE EAU SEULEMENT, POUR TOUTE TEMP.

    !Constants:
    real, parameter :: PETIT = 0.0000000001

    !Locals:
    REAL, allocatable :: PN(:), TP(:)
    REAL E, CTE, TD, TEMP1
    INTEGER  K, I

    ! ALLOCATION DE L'ESPACE DE TRAVAIL
    allocate(PN(N))
    allocate(TP(N))

    DO K=1,NK
      call modpr2(MODP,PN,PX,LNPS,K,N,NI,NK)

      IF(SWTT)THEN
        DO I=1,N
          TP(I) = TX(I,K)
        end DO
      ELSE
        DO I=1,N
          TP(I) = FOTTV(TX(I,K), HU(I,K))
        end DO
      END IF

      DO I=1,N
        TEMP1 = PN(I)
        E = FOEFQ(MAX(PETIT,HU(I,K)), TEMP1)
        CTE = LOG(E/610.78)
        TD = (35.86*CTE - 17.269*TRPL)/(CTE - 17.269)

        IF(TD.LT.TRPL.AND.SWPH)THEN
          TD = (7.66*CTE - 21.875*TRPL)/(CTE - 21.875)
        END IF

        ES(I,K) = TP(I) - TD
      end DO
    end DO

    ! RELACHEMENT DE L'ESPACE DE TRAVAIL
    deallocate(PN)
    deallocate(TP)

  end subroutine mhuaes

  !--------------------------------------------------------------------------
  ! modpr2 (private)
  !--------------------------------------------------------------------------
  subroutine modpr2(MODP,PN,PX,LNPS,K,N,NI,NK)
    !
    !:Purpose:
    !

    implicit none

    !Arguments:
    integer, intent(in) :: MODP !
    integer, intent(in) :: K !
    integer, intent(in) :: N !
    integer, intent(in) :: NI !
    integer, intent(in) :: NK !
    real,    intent(out) :: PN(2*N) !
    real,    intent(in) :: PX(NK) !
    real,    intent(in) :: LNPS(NI,4) !

    !Locals:
    integer :: I

    IF(MODP.EQ.0)THEN
      DO I=1,N
        PN(I) = PX(K)
      end DO
    ELSE IF(MODP.EQ.1)THEN
      DO I=1,N
        PN(I) = PX(K) * LNPS(I,1)
      end DO
    ELSE IF(MODP.EQ.2)THEN
      DO I=1,N
        PN(I) = EXP(PX(K) + LNPS(I,1))
      end DO
    ELSE IF(MODP.EQ.3)THEN
      DO I=1,N
        PN(I) = LNPS(I,K)
      end DO
    ELSE IF(MODP.EQ.4)THEN
      DO I=1,N
        PN(I) = EXP(PX(K) + LNPS(I,1)) * 100.
      end DO
    ELSE IF(MODP.EQ.5)THEN
      DO I=1,N
        PN(I) = EXP(PX(K)) * 100.
      end DO
    ELSE
      call rti_abort('modpr2: **** MAUVAISE SPECIFICATION DE MODP *** (MODP=' // str(MODP) // ')')
    END IF

  end subroutine modpr2

  !--------------------------------------------------------------------------
  ! bounds (private)
  !--------------------------------------------------------------------------
  subroutine bounds(R,BNDL,BNDU,NA)
    !
    !:Purpose: SET LOWER AND UPPER LIMITS ON FIELD
    !          BOUNDS SETS A LOWER BOUND BNDL AND AN UPPER BOUND BNDU
    !          ON THE FIELD R. IT ALSO CALCULATES MIN, MAX AND THE NUMBER
    !          OF POINTS OUTSIDE THE LIMITS.
    !
    !AUTHOR   - H. MITCHELL RPN JAN 87
    !
    !REVISION 001 - C. THIBEAULT  MAI 91
    !               DOCUMENTATION
    !
    implicit none

    !Arguments:
    integer, intent(in) :: NA ! DIMENSION OF ARRAY R
    real,    intent(in) :: BNDL ! LOWER BOUNDARY
    real,    intent(in) :: BNDU ! UPPER BOUNDARY
    real,    intent(inout) :: R(NA) ! IN,  FIELD TO BE BOUNDED, OUT, FIELD BOUNDED BETWEEN BNDL AND BNDU

    !Locals:
    INTEGER I,NHI,NLO
    REAL    FMIN,FMAX

    FMIN = R(1)
    FMAX = R(1)

    NLO = 0
    NHI = 0

    DO I=1,NA
      FMIN = MIN(FMIN,R(I))
      FMAX = MAX(FMAX,R(I))

      IF (R(I).LT.BNDL) THEN
        R(I) = BNDL
        NLO  = NLO + 1
      ENDIF

      IF (R(I).GT.BNDU) THEN
        R(I) = BNDU
        NHI  = NHI + 1
      ENDIF

    end DO

    WRITE (6,*)' BOUNDS MIN-MAX-BNDL-BNDU-NLO-NHI ',FMIN,FMAX,BNDL,BNDU,NLO,NHI

  end subroutine bounds

  !--------------------------------------------------------------------------
  ! sfcoa_fft91a (private)
  !--------------------------------------------------------------------------
  subroutine sfcoa_fft91a(A,WORK,INC,N,ISIGN)
    !
    !:Purpose:
    !
    ! Note: TRIGS DOIT AVOIR UNE DIMENSION D'AU MOINS (1.5*N)
    !
    implicit none

    !Arguments:
    integer, intent(in) :: N
    real,    intent(out) :: A(N)
    real,    intent(out) :: WORK(N)
    integer, intent(in) :: INC
    integer, intent(in) :: ISIGN

    !Constants:
    integer, parameter :: MAXFOUR = 6000

    !Saved variables:
    logical, save :: initialized = .false.
    integer, save :: NOTDO, IFAX(20)
    real, save :: TRIGS(MAXFOUR)

    !Locals:
    integer :: I, J, K, IA, IB, JA, JB, LA
    integer :: IGO, NFAX, NPASSB, NH, INK
    real :: scale

    if (.not. initialized) then
      NOTDO = -1
      initialized = .true.
    end if

    IF(N.GE.MAXFOUR/3*2)THEN
      PRINT *,'**** TROP DE POINTS, FFT91A ****'
      PRINT *,'**** UTILISER FFT91         ****'
      call rti_abort('sfcoa_fft91a: Aborting')
    ELSEIF (N.LT.8) THEN
      PRINT *,'**** PAS ASSEZ DE POINTS (<8) ****'
      PRINT *,'**** FFT91 BLOQUE             ****'
      call rti_abort('sfcoa_fft91a: Aborting')
    ELSEIF (NOTDO.NE.N) THEN
      CALL FAX (IFAX,N,3)
      CALL FFTRIG (TRIGS,N,3)
      NOTDO=N
    ENDIF

    NFAX=IFAX(1)
    NPASSB=NFAX/2
    NH=N/2
    INK=INC+INC
    IF (ISIGN.EQ.+1) GO TO 20

    !     IF NECESSARY, TRANSFER DATA TO WORK AREA
    IGO=50
    IF (MOD(NFAX,2).EQ.1) GOTO 40

    I=1
    DO J=1,N
      WORK(J)=A(I)
      I=I+INC
    end DO

    IGO=60
    GO TO 40

    !     PREPROCESSING (ISIGN=+1)
    !     ------------------------
20  CONTINUE
    IGO=60
    !         A(0) + A(N/2)
    WORK(1)=A(1)+A(N*INC+1)
    WORK(2)=A(1)-A(N*INC+1)
    !         REMAINING WAVENUMBERS
    IA=2*INC+1
    IB=(N-2)*INC+1
    JA=3
    JB=N-1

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

!     COMPLEX TRANSFORM
!     -----------------
40  CONTINUE
    IA=1
    LA=1
    DO K=1,NFAX
      IF (IGO.EQ.60) GO TO 60
50    CONTINUE
      IF (K.LE.NPASSB) CALL VPASSB(A(IA),A(IA+INC),WORK(1),WORK(2),                     &
             TRIGS,INK,2,NH,IFAX(K+1),LA)
      IF (K.GT.NPASSB) CALL VPASSA(A(IA),A(IA+INC),WORK(1),WORK(2),                     &
             TRIGS,INK,2,NH,IFAX(K+1),LA)
      IGO=60
      GO TO 70
60    CONTINUE
      IF (K.LE.NPASSB) CALL VPASSB(WORK(1),WORK(2),A(IA),A(IA+INC),                     &
             TRIGS,2,INK,NH,IFAX(K+1),LA)
      IF (K.GT.NPASSB) CALL VPASSA(WORK(1),WORK(2),A(IA),A(IA+INC),                     &
             TRIGS,2,INK,NH,IFAX(K+1),LA)
      IGO=50
70    CONTINUE
      LA=LA*IFAX(K+1)
    end DO

    IF (ISIGN.EQ.-1) GO TO 120

    !     IF NECESSARY, TRANSFER DATA FROM WORK AREA
    IF (MOD(NFAX,2).EQ.1) GO TO 110

    J=1
    DO I=1,N
      A(J)=WORK(I)
      J=J+INC
    end DO

    !     FILL IN ZEROS AT END
110 CONTINUE
    IB=N*INC+1
    A(IB)=0.0
    A(IB+INC)=0.0
    GO TO 140

!     POSTPROCESSING (ISIGN=-1):
!     --------------------------
120 CONTINUE
    JA=1
    JB=N*INC+1
    !         A(0) & A(N/2)
    SCALE=1.0/real(N)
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

140 CONTINUE

  end subroutine sfcoa_fft91a

  !--------------------------------------------------------------------------
  ! fftrig (private)
  !--------------------------------------------------------------------------
  subroutine fftrig(TRIGS,N,MODE)
    !
    !:Purpose:
    !
    implicit none

    !Arguments:
    integer, intent(in) :: N
    real,    intent(out) :: TRIGS(N)
    integer, intent(in) :: MODE

    !Constants:
    real, parameter :: PI = 2.0*ASIN(1.0)

    !Locals:
    integer :: I, L, LA, IMODE, NN, NH
    real :: DEL, ANGLE

    IMODE=ABS(MODE)
    NN=N

    IF (IMODE.GT.1.AND.IMODE.LT.6) NN=N/2

    DEL=(PI+PI)/real(NN)
    L=NN+NN

    DO I=1,L,2
      ANGLE=0.5*real(I-1)*DEL
      TRIGS(I)=COS(ANGLE)
      TRIGS(I+1)=SIN(ANGLE)
    end DO

    IF (IMODE.EQ.1) RETURN
    IF (IMODE.EQ.8) RETURN

    DEL=0.5*DEL
    NH=(NN+1)/2
    L=NH+NH
    LA=NN+NN
    DO I=1,L,2
      ANGLE=0.5*real(I-1)*DEL
      TRIGS(LA+I)=COS(ANGLE)
      TRIGS(LA+I+1)=SIN(ANGLE)
    end DO

    IF (IMODE.LE.3) RETURN

    DEL=0.5*DEL
    LA=LA+NN
    IF (MODE.EQ.5) then
      DEL=0.5*DEL
      DO I=2,N
        ANGLE=real(I-1)*DEL
        TRIGS(LA+I)=SIN(ANGLE)
      end DO
    else
      DO I=2,NN
        ANGLE=real(I-1)*DEL
        TRIGS(LA+I)=2.0*SIN(ANGLE)
      end DO
    end IF

  end subroutine fftrig

  !--------------------------------------------------------------------------
  ! vpassa (private)
  !--------------------------------------------------------------------------
  subroutine vpassa(A,B,C,D,TRIGS,INC1,INC2,N,IFAC,LA)
    !
    !:Purpose: VECTORIZED VERSION OF "PASSA"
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
    implicit none

    !Arguments:
    integer, intent(in) :: N
    real, intent(in) :: A(N)
    real, intent(in) :: B(N)
    real, intent(out) :: C(N)
    real, intent(out) :: D(N)
    real, intent(in) :: TRIGS(N)
    integer, intent(in) :: INC1
    integer, intent(in) :: INC2
    integer, intent(in) :: IFAC
    integer, intent(in) :: LA

    !Constants:
    real, parameter :: SIN36 = 0.587785252292473
    real, parameter :: COS36 = 0.809016994374947
    real, parameter :: SIN72 = 0.951056516295154
    real, parameter :: COS72 = 0.309016994374947
    real, parameter :: SIN60 = 0.866025403784437

    !Locals:
    integer :: I, J, K, L, M, IGO, IINK, JINK, JUMP
    integer :: IA, IB, IC, ID, IE
    integer :: JA, JB, JC, JD, JE
    integer :: KB, KC, KD, KE, LA1
    real :: C1, C2, C3, C4, S1, S2, S3, S4

    M=N/IFAC
    IINK=M*INC1
    JINK=LA*INC2
    JUMP=(IFAC-1)*JINK
    I=0
    J=0
    IGO=IFAC-1

    select case (IGO)
      case(1)
        !     CODING FOR FACTOR 2
        IA=1
        JA=1
        IB=IA+IINK
        JB=JA+JINK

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
      case(2)
        !     CODING FOR FACTOR 3
        IA=1
        JA=1
        IB=IA+IINK
        JB=JA+JINK
        IC=IB+IINK
        JC=JB+JINK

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

          DO L=1,LA
            C(JA+J) = A(IA+I) + ( A(IB+I) + A(IC+I) )
            D(JA+J) = B(IA+I) + ( B(IB+I) + B(IC+I) )
            C(JB+J) = C1*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))) - S1*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
            D(JB+J) = S1*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))) + C1*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
            C(JC+J) = C2*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))) - S2*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
            D(JC+J) = S2*((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))) + C2*((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
            I=I+INC1
            J=J+INC2
          end DO
          J=J+JUMP
        end DO
      case(3)
        !     CODING FOR FACTOR 4
        IA=1
        JA=1
        IB=IA+IINK
        JB=JA+JINK
        IC=IB+IINK
        JC=JB+JINK
        ID=IC+IINK
        JD=JC+JINK

        DO L=1,LA
          C(JA+J) = (A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
          C(JC+J) = (A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I))
          D(JA+J) = (B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
          D(JC+J) = (B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I))
          C(JB+J) = (A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I))
          C(JD+J) = (A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I))
          D(JB+J) = (B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I))
          D(JD+J) = (B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I))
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

          DO L=1,LA
            C(JA+J) = (A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
            D(JA+J) = (B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
            C(JC+J) = C2*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))-S2*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
            D(JC+J) = S2*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))+C2*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
            C(JB+J) = C1*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))-S1*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
            D(JB+J) = S1*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))+C1*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
            C(JD+J) = C3*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))-S3*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
            D(JD+J) = S3*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))+C3*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
          I=I+INC1
          J=J+INC2
        end DO
        J=J+JUMP
      end DO
    case (4)
      !     CODING FOR FACTOR 5
      IA=1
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
        C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
        D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
        C(JB+J)=(A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
             -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))
        C(JE+J)=(A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
             +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I)))
        D(JB+J)=(B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
             +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I)))
        D(JE+J)=(B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
             -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I)))
        C(JC+J)=(A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
             -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))
        C(JD+J)=(A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
             +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I)))
        D(JC+J)=(B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
             +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I)))
        D(JD+J)=(B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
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

        DO L=1,LA
          C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
          D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
          C(JB+J)=                                                            &
               C1*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))  &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))            &
               -S1*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JB+J)=                                                            &
               S1*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))  &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))            &
               +C1*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JE+J)=                                                            &
               C4*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))  &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))            &
               -S4*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JE+J)=                                                            &
               S4*((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I)))  &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))            &
               +C4*((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JC+J)=                                                            &
               C2*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))  &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))            &
               -S2*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JC+J)=                                                            &
               S2*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))  &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))            &
               +C2*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          C(JD+J)=                                                            &
               C3*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))  &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))            &
               -S3*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
               -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JD+J)=                                                            &
               S3*((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I)))  &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))            &
               +C3*((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
               -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          I=I+INC1
          J=J+INC2
        end DO
        J=J+JUMP
      end DO
    end select

  end subroutine vpassa

  !--------------------------------------------------------------------------
  ! vpassb (private)
  !--------------------------------------------------------------------------
  subroutine vpassb(A,B,C,D,TRIGS,INC1,INC2,N,IFAC,LA)
    !
    !:Purpose: VECTORIZED VERSION OF 'PASSB'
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
    implicit none

    !Arguments:
    integer, intent(in) :: N
    real, intent(in) :: A(N)
    real, intent(in) :: B(N)
    real, intent(out) :: C(N)
    real, intent(out) :: D(N)
    real, intent(in) :: TRIGS(N)
    integer, intent(in) :: INC1
    integer, intent(in) :: INC2
    integer, intent(in) :: IFAC
    integer, intent(in) :: LA

    !Constants:
    real, parameter :: SIN36 = 0.587785252292473
    real, parameter :: COS36 = 0.809016994374947
    real, parameter :: SIN72 = 0.951056516295154
    real, parameter :: COS72 = 0.309016994374947
    real, parameter :: SIN60 = 0.866025403784437

    !Locals:
    integer :: I, II, J, JJ, K, KK, L, M, IGO
    integer :: IA, IB, IC, ID, IE
    integer :: JA, JB, JC, JD, JE
    integer :: KB, KC, KD, KE
    integer :: ISTEP, JSTEP, KSTOP
    integer :: IINK, JINK, INKB, INKC, INKD, INKE, INKK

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

    select case (IGO)
    case(1)
      !     CODING FOR FACTOR 2
      IA=1
      JA=1
      IB=IA+IINK
      JB=JA+JINK
      DO L=1,LA
        I=II
        J=JJ
        KK=0
        INKK=2*LA

        DO K=1,KSTOP
          C(JA+J) = A(IA+I)+A(IB+I)
          D(JA+J) = B(IA+I)+B(IB+I)
          C(JB+J) = TRIGS(KK+1)*(A(IA+I)-A(IB+I))-TRIGS(KK+2)*(B(IA+I)-B(IB+I))
          D(JB+J) = TRIGS(KK+2)*(A(IA+I)-A(IB+I))+TRIGS(KK+1)*(B(IA+I)-B(IB+I))
          I = I+ISTEP
          J = J+JSTEP
          KK = KK+INKK
        end DO

        II=II+INC1
        JJ=JJ+INC2
      end DO
    case(2)
      !     CODING FOR FACTOR 3
      IA=1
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

        DO K=1,KSTOP
          C(JA+J)=A(IA+I)+(A(IB+I)+A(IC+I))
          D(JA+J)=B(IA+I)+(B(IB+I)+B(IC+I))
          C(JB+J)=                                                         &
               TRIGS(KB+1)*                                                &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))) &
               -TRIGS(KB+2)*                                               &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
          D(JB+J)=                                                         &
               TRIGS(KB+2)*                                                &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))-(SIN60*(B(IB+I)-B(IC+I)))) &
               +TRIGS(KB+1)*                                               &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))+(SIN60*(A(IB+I)-A(IC+I))))
          C(JC+J)=                                                         &
               TRIGS(KC+1)*                                                &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))) &
               -TRIGS(KC+2)*                                               &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
          D(JC+J)=                                                         &
               TRIGS(KC+2)*                                                &
               ((A(IA+I)-0.5*(A(IB+I)+A(IC+I)))+(SIN60*(B(IB+I)-B(IC+I)))) &
               +TRIGS(KC+1)*                                               &
               ((B(IA+I)-0.5*(B(IB+I)+B(IC+I)))-(SIN60*(A(IB+I)-A(IC+I))))
          I=I+ISTEP
          J=J+JSTEP
          KB=KB+INKB
          KC=KC+INKC
        end DO
        II=II+INC1
        JJ=JJ+INC2
      end DO
    case(3)
      !     CODING FOR FACTOR 4
      IA=1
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

        DO K=1,KSTOP
          C(JA+J)=(A(IA+I)+A(IC+I))+(A(IB+I)+A(ID+I))
          D(JA+J)=(B(IA+I)+B(IC+I))+(B(IB+I)+B(ID+I))
          C(JC+J)=                                                &
               TRIGS(KC+1)*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))  &
               -TRIGS(KC+2)*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
          D(JC+J)=                                                &
               TRIGS(KC+2)*((A(IA+I)+A(IC+I))-(A(IB+I)+A(ID+I)))  &
               +TRIGS(KC+1)*((B(IA+I)+B(IC+I))-(B(IB+I)+B(ID+I)))
          C(JB+J)=                                                &
               TRIGS(KB+1)*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))  &
               -TRIGS(KB+2)*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
          D(JB+J)=                                                &
               TRIGS(KB+2)*((A(IA+I)-A(IC+I))-(B(IB+I)-B(ID+I)))  &
               +TRIGS(KB+1)*((B(IA+I)-B(IC+I))+(A(IB+I)-A(ID+I)))
          C(JD+J)=                                                &
               TRIGS(KD+1)*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))  &
               -TRIGS(KD+2)*((B(IA+I)-B(IC+I))-(A(IB+I)-A(ID+I)))
          D(JD+J)=                                                &
               TRIGS(KD+2)*((A(IA+I)-A(IC+I))+(B(IB+I)-B(ID+I)))  &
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
    case(4)
      !     CODING FOR FACTOR 5
      IA=1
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

        DO K=1,KSTOP
          C(JA+J)=A(IA+I)+(A(IB+I)+A(IE+I))+(A(IC+I)+A(ID+I))
          D(JA+J)=B(IA+I)+(B(IB+I)+B(IE+I))+(B(IC+I)+B(ID+I))
          C(JB+J)=                                                        &
               TRIGS(KB+1)*                                               &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))        &
               -TRIGS(KB+2)*                                              &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JB+J)=                                                        &
               TRIGS(KB+2)*                                               &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
               -(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))        &
               +TRIGS(KB+1)*                                              &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               +(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JE+J)=                                                        &
               TRIGS(KE+1)*                                               &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))        &
               -TRIGS(KE+2)*                                              &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          D(JE+J)=                                                        &
               TRIGS(KE+2)*                                               &
               ((A(IA+I)+COS72*(A(IB+I)+A(IE+I))-COS36*(A(IC+I)+A(ID+I))) &
               +(SIN72*(B(IB+I)-B(IE+I))+SIN36*(B(IC+I)-B(ID+I))))        &
               +TRIGS(KE+1)*                                              &
               ((B(IA+I)+COS72*(B(IB+I)+B(IE+I))-COS36*(B(IC+I)+B(ID+I))) &
               -(SIN72*(A(IB+I)-A(IE+I))+SIN36*(A(IC+I)-A(ID+I))))
          C(JC+J)=                                                        &
               TRIGS(KC+1)*                                               &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))        &
               -TRIGS(KC+2)*                                              &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JC+J)=                                                        &
               TRIGS(KC+2)*                                               &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
               -(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))        &
               +TRIGS(KC+1)*                                              &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
               +(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          C(JD+J)=                                                        &
               TRIGS(KD+1)*                                               &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))        &
               -TRIGS(KD+2)*                                              &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
               -(SIN36*(A(IB+I)-A(IE+I))-SIN72*(A(IC+I)-A(ID+I))))
          D(JD+J)=                                                        &
               TRIGS(KD+2)*                                               &
               ((A(IA+I)-COS36*(A(IB+I)+A(IE+I))+COS72*(A(IC+I)+A(ID+I))) &
               +(SIN36*(B(IB+I)-B(IE+I))-SIN72*(B(IC+I)-B(ID+I))))        &
               +TRIGS(KD+1)*                                              &
               ((B(IA+I)-COS36*(B(IB+I)+B(IE+I))+COS72*(B(IC+I)+B(ID+I))) &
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

    end select

  end subroutine vpassb

  !--------------------------------------------------------------------------
  ! fax (private)
  !--------------------------------------------------------------------------
  subroutine fax(IFAX,N,MODE)
    !
    !:Purpose:
    !
    implicit none

    !Arguments:
    integer, intent(in) :: N
    integer, intent(out) :: IFAX(10)
    integer, intent(in) :: MODE

    !Locals:
    integer :: I, II, K, L, NN
    integer :: INC, ISTOP, ITEM, NFAX

    NN=N
    IF (ABS(MODE).EQ.1) GO TO 10
    IF (ABS(MODE).EQ.8) GO TO 10

    NN=N/2
    IF ((NN+NN).EQ.N) GO TO 10

    IFAX(1)=-99
    RETURN

10  K=1
    !     TEST FOR FACTORS OF 4
20  IF (MOD(NN,4).NE.0) GO TO 30
    K=K+1
    IFAX(K)=4
    NN=NN/4
    IF (NN.EQ.1) GO TO 80
    GO TO 20

    !     TEST FOR EXTRA FACTOR OF 2
30  IF (MOD(NN,2).NE.0) GO TO 40
    K=K+1
    IFAX(K)=2
    NN=NN/2
    IF (NN.EQ.1) GO TO 80

    !     TEST FOR FACTORS OF 3
40  IF (MOD(NN,3).NE.0) GO TO 50
    K=K+1
    IFAX(K)=3
    NN=NN/3
    IF (NN.EQ.1) GO TO 80
    GO TO 40

    !     NOW FIND REMAINING FACTORS
50  L=5
    INC=2
    !     INC ALTERNATELY TAKES ON VALUES 2 AND 4
60  IF (MOD(NN,L).NE.0) GO TO 70
    K=K+1
    IFAX(K)=L
    NN=NN/L
    IF (NN.EQ.1) GO TO 80
    GO TO 60

70  L=L+INC
    INC=6-INC
    GO TO 60
80  IFAX(1)=K-1
    !     IFAX(1) CONTAINS NUMBER OF FACTORS
    !     IFAX(1) CONTAINS NUMBER OF FACTORS
    NFAX=IFAX(1)
    !     SORT FACTORS INTO ASCENDING ORDER
    IF (NFAX.EQ.1) GO TO 110
    DO II=2,NFAX
      ISTOP=NFAX+2-II
      DO I=2,ISTOP
        IF (IFAX(I+1).GE.IFAX(I)) cycle
        ITEM=IFAX(I)
        IFAX(I)=IFAX(I+1)
        IFAX(I+1)=ITEM
      end DO
    end DO
110 CONTINUE

  end subroutine fax

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  subroutine
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end subroutine

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  subroutine
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end subroutine

!--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

!  !--------------------------------------------------------------------------
!  !  (private)
!  !--------------------------------------------------------------------------
!  function
!    !
!    !:Purpose:
!    !
!
!    implicit none
!
!    !Arguments:
!
!    !Locals:
!
!  end function

end module sfcoa_mod
