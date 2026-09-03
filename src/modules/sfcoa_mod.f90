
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

  ! Constants for the whole module
  !
  ! from 'maxparm.cdk90'
  integer, PARAMETER :: ITEMS=5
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
  ! from 'itmdecl.cdk90'
  integer, PARAMETER :: ITEMU=1
  integer, PARAMETER :: ITEMV=2
  integer, PARAMETER :: ITEMZ=3
  integer, PARAMETER :: ITEMT=4
  integer, PARAMETER :: ITEMH=5

  !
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
  !

  real(4), parameter :: RE    = 1.866025*6.371E6/1000.
  real(4), parameter :: RE2KM = RE*RE
  real(4), parameter :: D60   = 900000.
  real(4), parameter :: D60KM = D60 * .001
  real(4), parameter :: CMKM  = 1.866025/(2.0*RE2KM)
  real(4), parameter :: WIDTH = NMAJ*0.5
  real(4), parameter :: WIDTKM= WIDTH * D60KM
  real(4), parameter :: PI    = WIDTH + 1.
  real(4), parameter :: PJ    = WIDTH + 1.
  integer, parameter :: N2MIN = 1
  integer, parameter :: ISMAJ = 2
  integer, parameter :: NSMAJ = (NMAJ*NMAJ*3*3+NWSECT-1)/NWSECT
  integer, parameter :: ISMIN = 2 + NSMAJ
  !integer, parameter :: NSMIN = (N1MIN*N2MIN*3*3 + NWSECT -1)/NWSECT
  !integer, parameter :: ISCOO = ISMIN + NSMIN
  integer, parameter :: LIMLVHU = 300
  character(len=4), parameter :: CITANL(ITEMS) = (/'YY', 'YY', 'YY', 'TS', 'YY'/)
  character(len=4), parameter :: CITRES(ITEMS) = (/'YY', 'YY', 'YY', 'TS', 'YY'/)
  integer, parameter :: NLANL = 1
  !integer, parameter :: NLRES = 1
  integer, parameter :: LVANL(1) = (/ 1000 /)
  !integer, parameter :: LVRES(1) = (/ 1000 /)

  integer :: N1MIN

  !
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
  !character(len=1)  :: CGRTMIN
  !character(len=4)  :: CITANL(ITEMS),CITRES(ITEMS)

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
    ISTAT   = 1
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
      SUBROUTINE GRGG(XLAT,XLON,NI,NJ,ROOTS,MODE)
!
!AUTEUR   - M. VALIN  -  JAN 82
!
!REVISION 001  C. THIBEAULT  -  MARS 83   CONVERSION AU CODE CRAY
!
!:Purpose: CALCULE LA LATITUDE ET LA LONGITUDE DE CHACUN
!          DES POINTS D'UNE GRILLE GAUSSIENNE.
!
!------------------------------------------------------------------------

    implicit none

    ! Arguments:
    integer, intent(in)  :: ni
    integer, intent(in)  :: nj
    REAL(4), intent(out) :: XLAT(NI,NJ)
    REAL(4), intent(out) :: XLON(NI,NJ)
    REAL(4), intent(out) :: ROOTS(NJ)
    integer, intent(in)  :: mode

    ! Constants
    INTEGER, parameter :: GLOBAL = 0
    INTEGER, parameter :: NORTH  = 1
    INTEGER, parameter :: NORD   = 1
    INTEGER, parameter :: SOUTH  = 2
    INTEGER, parameter :: SUD    = 2
!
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

    ! Constants
    INTEGER, parameter :: MXELM = 32
    INTEGER, parameter :: MXVAL = 43
    INTEGER, parameter :: MXBLKS = 8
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
  subroutine sfcoa_oapszz(resisfc,resisfcOut, obrs, trial, anal, analysisError, &
                          analysisErrorOutput, qajus, qfilt, cetkanl)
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
    character(len=*), intent(in) :: obrs                ! FICHIER CONTENANT LE LABEL
    character(len=*), intent(in) :: trial               ! FICHIER DU CHAMP D'ESSAI
    character(len=*), intent(in) :: anal                ! FICHIER DE L'ANALYSE
    character(len=*), intent(in) :: analysisError       ! FICHIER D'ERREUR D'ANALYSE (DE OAHOR)
    character(len=*), intent(in) :: analysisErrorOutput ! FICHIER D'ERREUR D'ANALYSE (SORTIE)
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

    !Externals:
    external :: OPENDA, DATMGP, CLOSDA

    !Locals:
    INTEGER DLTF,DTYP,EXT1,EXT2,EXT3,LNG,NBITS,SWA,UBC
    INTEGER I,IER,IT,K,N,NITF,NITMS,NLV,NLVF,NUM
    INTEGER DATE,DEET,IG1,IG2,IG3,IG4,IP1,IP2,IP3
    INTEGER IREC,NC,NI,NII,NJ,NJJ,NK,NKK,NPAS
    INTEGER ILABL,IRESI,IRESO,ITRLI,IANLO,I0,J0,LL,MM
    INTEGER ISTAT,DIM,IERRI,IERRO
    INTEGER LVFIL(MAXLEV),IDAT(14)
    REAL    CF(50), LATE, LAT0
    REAL, allocatable :: FLD(:),WK(:),LAT(:),TRL(:),ERIN(:)
    LOGICAL ITFLG(ITEMS)
    LOGICAL LVFLG(MAXLEV)
    LOGICAL QTICTAC
    CHARACTER(len=12) :: CETIK,CETIKET
    CHARACTER(len=4)  :: CNOMV,CITFIL(ITEMS)
    CHARACTER(len=8)  :: CSTATUS
    CHARACTER :: CGRTYP,CTYPV,CGRTMIN,CTYPVAR
    integer   :: ISTAMP, ETIKET(3), GRTMIN, NITANL, NITRES, ITANL(ITEMS), ITRES(ITEMS)

    CF(:) = 999.
    ITFLG(:) = .false.
    LVFLG(:) = .false.

    CSTATUS = 'OK'
    CTYPVAR = 'R'

    ! IER = FNOM(5,DEF2(2),'SEQ',0)
    IRESI = 69
    OPEN(UNIT=IRESI,FILE=resisfc,ACCESS='SEQUENTIAL',  &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    IERRI = 73
    OPEN(UNIT=IERRI,FILE=analysisError,ACCESS='SEQUENTIAL', &
         STATUS='OLD',FORM='UNFORMATTED',IOSTAT=IER)
    IRESO = 0
    IER = FNOM(IRESO,resisfcOut,'RND',0)
    ILABL = 0
    !IER = FNOM(ILABL,obrs,'D77+UNF',512)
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
    !
    !_____LECTURE DU LABEL
    !
    !CALL OPENDA(ILABL)
    !CALL READLBL(ILABL)
    ISTAMP = tim_getDatestamp()
    IDAT(14) = ISTAMP
    CALL DATMGP(IDAT)
    !
    !_____LIRE LA LISTE DES ITEMS A FILTRER
    !
    IF (QFILT .OR. QAJUS) THEN
      READ(5,*) NITF,(CITFIL(I),I=1,NITF)
      IF (NITF .GT. ITEMS) THEN
        WRITE(6,602) NITF,ITEMS
        CSTATUS = 'ABORT'
        GO TO 400
      ENDIF
      IF (QFILT) WRITE(6,606) (CITFIL(I),I=1,NITF)
      NITMS = 0
      DO N=1,NITF
        DO K=1,ITEMS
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
        WRITE(6,603) NLVF,NLANL
        CSTATUS = 'ABORT'
        GO TO 400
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
    qtictac = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^^') .ge. 0 .and.       &
         FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>') .ge. 0
    IF (qtictac) THEN
      IREC = FSTINF(ITRLI,N1MIN,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>')
      DIM = N1MIN*N2MIN
      allocate(FLD(DIM))
      allocate(ERIN(DIM))
      allocate(WK(DIM))

      IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','^^')
      IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                           &
           IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                      &
           IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,                        &
           ' ','^^')
      IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,                                   &
           NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
           CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,                                   &
           NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
           CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','>>')
      IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                           &
           IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                      &
           IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
      NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,                        &
           ' ','>>')
      IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,                                   &
           NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
           CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
      IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,                                   &
           NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                          &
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

        IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                         &
             IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                    &
             IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
        NUM = FSTLIR(FLD,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,                      &
             ' ','^>')
        IER = FSTECR(FLD,WK,NPACTIC,IRESO,ISTAMP,0,0,                                 &
             NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                        &
             CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
        IER = FSTECR(FLD,WK,NPACTIC,IERRO,ISTAMP,0,0,                                 &
             NI,NJ,NK,IP1,IP2,IP3,CTYPV,CNOMV,CETKANL,                        &
             CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)

        deallocate(FLD)
        deallocate(ERIN)
        deallocate(WK)
      ELSE
        write(6,615)
615     format('found neither ^^ and >> fields nor ^> field')
        CSTATUS = 'ABORT'
        go to 400
      ENDIF
    ENDIF
    IREC = FSTINF(ITRLI,NI,NJ,NK,-1,'TARGET',-1,-1,-1,' ','LA')
    IF (IREC .LT.0) THEN
      WRITE(6,621) CITFIL(1)
      CSTATUS = 'ABORT'
      GO TO 400
    ENDIF
    !
    IER = FSTPRM(IREC,DATE,DEET,NPAS,NI,NJ,NK,DTYP,NBITS,                             &
         IP1,IP2,IP3,CTYPV,CNOMV,CETIK,CGRTYP,IG1,IG2,                        &
         IG3,IG4,SWA,LNG,DLTF,UBC,EXT1,EXT2,EXT3)
    IF (QFILT) WRITE (6,620) DATE,NI,NJ,IP2,CTYPVAR,CETIK
    !
    !
    write(*,*) 'oapszz: Ervig: NI = ', NI
    write(*,*) 'oapszz: Ervig: NJ = ', NJ
    write(*,*) 'oapszz: Ervig: NI*NJ = ', NI*NJ
    allocate(LAT(NI*NJ))
    NUM = FSTLIR(LAT,ITRLI,NII,NJJ,NKK,-1,'TARGET',-1,-1,-1,' ','LA')
    IF (NUM.LT.0 .AND. QAJUS) THEN
      PRINT *,' PAS TROUVE LE CHAMP DE LATITUDES '
      CSTATUS = 'ABORT'
      GO TO 400
    ENDIF
    write(*,*) 'oapszz: Ervig: NII = ', NII
    write(*,*) 'oapszz: Ervig: NJJ = ', NJJ
    write(*,*) 'oapszz: Ervig: NII*NJJ = ', NII*NJJ
    allocate(FLD(NII*NJJ))
    allocate(ERIN(NII*NJJ))
    allocate(WK(NII*NJJ))
    FLD(:) = 0.0
    !
    REWIND IRESI
    READ(IRESI,IOSTAT=IREC)CNOMV,IP1
    REWIND IRESI
    DO N=1,NLANL
      DO IT=1,ITEMS
        IF (CITANL(IT) .NE. 'YY') THEN
          write(*,*) 'oapszz: Ervig: Reading var ', CITANL(IT)
          READ(IRESI,IOSTAT=IREC) CNOMV,IP1
          write(*,*) 'oapszz: Ervig: Reading CNOMV = ', CNOMV
          write(*,*) 'oapszz: Ervig: Reading IP1 = ', IP1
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
          IF (CITANL(ITEMZ).EQ.'PN'  .OR. CITANL(ITEMT).EQ.'TS' .OR. &
               CITANL(ITEMT).EQ.'TM' .OR. CITANL(ITEMH).EQ.'SD' .OR. &
               CITANL(ITEMH).EQ.'UV' .OR. CITANL(ITEMH).EQ.'ES' .OR. &
               CITANL(ITEMH).EQ.'HR' .OR. CITANL(ITEMH).EQ.'DM' .OR. &
               CITANL(ITEMT).EQ.'TT2M') THEN
            IER = FSTECR(FLD,WK,NPACFLD,IRESO,ISTAMP,0,               &
                         0,NII,NJJ,1,0,0,0,CTYPVAR,CITANL(IT),CETKANL,&
                         CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          ELSE
            IER = FSTECR(FLD,WK,NPACFLD,IRESO,DATE,DEET,NPAS,NII,NJJ, &
                         NKK,LVANL(N),IP2,IP3,CTYPVAR,CITANL(IT),     &
                         CETIK,CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          ENDIF
        ENDIF
      end DO
    end DO
    deallocate(LAT)

    ! ADDITION DES RESIDUS AUX CHAMPS D'ESSAI
    !
    allocate(TRL(NI*NJ))
    ISTAT=1
    CALL SFANZZ(TRL,FLD,NI,NJ,ITRLI,IRESO,IANLO, &
                CETKANL,NLANL,LVANL,ISTAT)
    IF(ISTAT.EQ.0 ) THEN
      CALL SENDMSG('OA','OAPSZZ-PROBLEME CHAMP DE RESIDUS',1)
      WRITE(6,*) ' **************************************** '
      WRITE(6,*) ' OAPSZZ - CHAMP DE RESIDUS NON DISPONIBLE '
      WRITE(6,*) ' **************************************** '
      CSTATUS = 'ABORT'
      GO TO 400
    ENDIF
    !
    !_____NOW READ AND WRITE ANALYSIS ERROR
    !
    REWIND IERRI
    READ(IERRI,IOSTAT=IREC)CNOMV,IP1
    REWIND IERRI
    DO N=1,NLANL
      DO IT=1,ITEMS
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
          IF (CITANL(ITEMZ).EQ.'PN' .OR. CITANL(ITEMT).EQ.'TS' .OR.                   &
               CITANL(ITEMT).EQ.'TM' .OR. CITANL(ITEMH).EQ.'SD' .OR.                   &
               CITANL(ITEMH).EQ.'UV' .OR. CITANL(ITEMZ).EQ.'ES' .OR.                   &
               CITANL(ITEMH).EQ.'HR' .OR. CITANL(ITEMH).EQ.'DM' .OR.                   &
               CITANL(ITEMT).EQ.'TT2M')  THEN
            IER = FSTECR(ERIN,WK,NPACFLD,IERRO,ISTAMP,0,                              &
                 0,NII,NJJ,1,0,0,0,CTYPVAR,CITANL(IT),CETKANL,                &
                 CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          ELSE
            IER = FSTECR(ERIN,WK,NPACFLD,IERRO,DATE,DEET,NPAS,NII,NJJ,                &
                 NKK,LVANL(N),IP2,IP3,CTYPVAR,CITANL(IT),                     &
                 CETIK,CGRTYP,IG1,IG2,IG3,IG4,1,.TRUE.)
          ENDIF
        ENDIF
      end DO
    end DO
    deallocate(TRL)
    deallocate(FLD)
    deallocate(ERIN)
    deallocate(WK)
    !
    !___FIN DU TRAVAIL, FERMETURE DES FICHIERS
    !
400 CONTINUE
    IER = FSTFRM (IRESO)
    IER = FSTFRM (ITRLI)
    IER = FSTFRM (IANLO)
    IER = FSTFRM (IERRO)
    !CALL CLOSDA(ILABL)

    IF (CSTATUS .NE. 'OK') CALL ABORT
    !
    !
600 FORMAT(//1X,'OAPSZZ -',A4,' N EST PAS UN ITEM DISPONIBLE')
601 FORMAT(//1X,'OAPSZZ -',A4,' N EST PAS UN NIVEAU DISPONIBLE')
602 FORMAT(//' ON DEMANDE ',I3,' ITEMS ALORS QUE LE MAXIMUM ',                        &
         'DISPONIBLE EST ',I3)
603 FORMAT(//' ON DEMANDE ',I3,' NIVEAUX ALORS QUE LE MAXIMUM ',                      &
         'DISPONIBLE EST ',I3)
605 FORMAT(//' LES COORDONNEES DE LA FENETRE A FILTRER SONT ',4I4)
606 FORMAT(//' LES ITEMS A FILTRER SONT ',5(A4,1x))
607 FORMAT(//' LES NIVEAUX A FILTRER SONT ',18I5)
608 FORMAT(//' LES COEFFICIENTS DE FILTRAGE SONT ',10F6.2)
609 FORMAT(//' LES FRONTIERES DE L AJUSTEMENT SONT ',2F6.2)
620 FORMAT(' FILTER FILE FOR DATE  ',I12,' DIMENSIONS ',2I5,                          &
         ' FORECAST LENGTH ',I4,' FILE TYPE ',3X,A1,3X,A10)
621 FORMAT(//' PAS TROUVE L ITEM ',A4,' SUR LE FICHIER D ENTREE')

  end subroutine sfcoa_oapszz

  !--------------------------------------------------------------------------
  ! readlbl (private)
  !--------------------------------------------------------------------------
  subroutine readlbl(IUOR)
    !
    !AUTEUR   - C. THIBEAULT  AVR 91
    !LANGAGE  - FORTRAN
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: IUOR

    !Externals:
    EXTERNAL :: CHECDA,READDA,WRITDA

    !Locals:
    INTEGER :: IT
    !integer :: LABEL(512)
    !EQUIVALENCE (LABEL(1),CMKM)

    !integer(8) :: LABEL
    !integer(8) :: labeltmp
    !integer(c_int), pointer :: labelptr => null()
    !type(c_ptr) :: c_address
    !type(c_ptr) :: LABEL, labeltmp

    !
    !_____LIRE LE LABEL
    !
    !pointer(LABEL,CMKM)
    !pointer(labeltmp,IG4MIN)
    !write(*,*) 'readlbl: labeltmp - LABEL = ', labeltmp - LABEL


    !label => CMKM
    !labeltmp => IG4MIN
    !write(*,*) 'readlbl: loc(labeltmp) - loc(LABEL) = ', loc(labeltmp) - loc(LABEL)

    !write(*,*) 'readlbl: c_loc(IG4MIN) - c_loc(CMKM) = ', c_loc(IG4MIN) - c_loc(CMKM)

    !CALL READDA(IUOR,LABEL,1,1)
    !CALL CHECDA(IUOR)
!    READ(IUOR) CMKM,DGRW,D60,D60KM,ICUTOFF,ISTAMP,PI,PJ,RE2KM, &
!               ISMAJ,NSMAJ,ISMIN,NSMIN,ISCOO,NSCOO,            &
!               ISOBS,NSOBS,ISRES,NSRES,ISCHK,NSCHK,            &
!               ISVER,NSVER,ISEMOD,NSEMOD,                      &
!               LIMLVHU,LVANL(MAXLEV),NLANL,NFHRS,              &
!               NREPTOT,ETIKET,LVRES(MAXLEV),NLRES,             &
!               ITRES(ITEMS),NITRES,ITANL(ITEMS),NITANL,        &
!               N1MIN,N2MIN,GRTMIN,IG1MIN,IG2MIN,IG3MIN,IG4MIN

    !WRITE(CETIKET,'(A4,A4,A4)') ETIKET(1),ETIKET(2),ETIKET(3)
    !WRITE(CGRTMIN,'(A1)') GRTMIN

    !DO IT=1,NITANL
    !  WRITE(CITANL(IT),'(A4)') ITANL(IT)
    !end DO

    !DO IT=1,NITRES
    !  WRITE(CITRES(IT),'(A4)') ITRES(IT)
    !end DO

    !if (CITRES(4) .NE. 'BIAS') WRITE(6,NML=LSTLAB)
    !WRITE(6,600) CETIKET,CGRTMIN
    !WRITE(6,601) (CITANL(IT),IT=1,NITANL)
    !WRITE(6,602) (CITRES(IT),IT=1,NITRES)
    !
600 FORMAT(1X,'CETIKET ',A12,2X,'CGRTMIN ',A1)
601 FORMAT(1X,'CITANL ',5(A4,1X))
602 FORMAT(1X,'CITRES ',5(A4,1X))

  end subroutine readlbl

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
                    NLANL,LVANL,ISTAT)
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
    INTEGER,  intent(out) :: ISTAT ! INDICATEUR D'ERREUR
    REAL(4),  intent(out) :: FLD1(NI,NJ) ! TABLEAU POUR LA GRILLE "TRIAL"
    REAL(4),  intent(out) :: FLD2(NI,NJ) ! TABLEAU POUR LA GRILLE "RESIDUS"
    CHARACTER(len=12), intent(in) :: CETKANL ! etiket to use to write the analysis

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
      DO IT=1,ITEMS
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
  !  (private)
  !--------------------------------------------------------------------------
!  subroutine
!
!  end subroutine

end module sfcoa_mod
