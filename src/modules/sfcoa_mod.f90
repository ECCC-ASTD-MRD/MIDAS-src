
module sfcoa_mod
  !
  ! MODULE sfcoa_mod (prefix='sfcoa' category='1. High-level functionality')
  !
  !:Purpose: Perform the IO surface analysis
  !
  use rmn_fst98
  use runtimeInfo_mod
  use message_mod

  implicit none

  save
  private

  ! Public routines
  public :: sfcoa_sfcsta
  public :: sfcoa_deepsoiltemperature
  public :: sfcoa_topographyFilter
  public :: sfcoa_snowage

contains

  !--------------------------------------------------------------------------
  ! sfcoa_sfcsta
  !--------------------------------------------------------------------------
  subroutine sfcoa_sfcsta(analysisCovariance, screenCovariance, nomvar)
    !
    !AUTHOR:  B. BRASNETT  JANUARY 1992
    !
    !PURPOSE:  VARIOUS FORECAST ERROR VARIANCES AND CORRELATION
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
    !PURPOSE  - COMPUTES THE DEEP SOIL TEMPERATURE USING THE
    !           FORMULA: NEW TP = 0.80*OLD TP + 0.20* CURRENT TS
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
            NHRS = NINT(XNHRS)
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
            NHRS = NINT(XNHRS)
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
            NHRS = NINT(XNHRS)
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
            NHRS = NINT(XNHRS)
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
!OBJET(GRGG)
!         - CALCULE LA LATITUDE ET LA LONGITUDE DE CHACUN
!           DES POINTS D'UNE GRILLE GAUSSIENNE.
!
!
!APPEL    - CALL GRGG(XLAT,XLON,NI,NJ,ROOTS,MODE)
!
!ARGUMENTS
!   OUT   - XLAT  - CHAMP DE LATITUDES (NI,NJ). (NIVEAU 1 OU 2)
!   OUT   - XLON  - CHAMP DE LONGITUDES (NI,NJ). (NIVEAU 1 OU 2)
!   IN    - NI    - NOMBRE DE POINTS PAR CERCLE DE LATITUDE.
!   IN    - NJ    - NOMBRE DE CERCLES DE LONGITUDE.
!   OUT   - ROOTS - TABLE SERVANT A CALCULER LES RACINES DES
!                   POLYNOMES DE LEGENDRE SERVANT A DEFINIR
!                   LA LATITUDE DES NOEUDS DE LA GRILLE GAUSSIENNE.
!   IN    - MODE  - SORTE DE GRILLE UTILISEE
!                   = 0, GLOBALE
!                   = 1, NORD
!                   = 2, SUD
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
    !PURPOSE - ELIMINATES TEMPERATURE REPORTS FROM STATIONS THAT ARE MORE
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
!PURPOSE:  CHECKS ELEVATION OF STATIONS REPORTING TEMPERATURE
!          AND REJECTS THOSE STATIONS MORE THAN 400M FROM THE
!          MEAN TOPOGRAPHY (ARRAY ELEV)
!
!ARGUMENTS:
!  I   NUM         - NUMBER OF STATIONS ON BURP FILE
!  I   IUSMIN      - UNIT NUMBER OF INPUT BURP FILE
!  I   IUSMOUT     - UNIT NUMBER OF OUTPUT BURP FILE
!  I   BURPREC     - WORK ARRAY
!  I   LNMX        - LENGTH OF BURPREC
!  I   IUREJ       - UNIT NUMBER OF REJECT FILE
!  I   ELEV        - TOPOGRAPHY FIELD INTERPOLATED TO EACH STATION
!  I   DELTAZ      - ALLOWED DIFFERENCE BETWEEN STATION ELEVATION AND
!                    TOPOGRAPHY
!  I   QDRIBU      - INCLUDE TEMPERATURES FROM ARCTIC OCEAN DRIFTERS
!                    WHEN .TRUE.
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
              IMKS = NINT(BDATA(INDTS))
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
        ! nint(xmsdata) produces a floating invalid on intel compiler which is ok
        ! since the missing value is 1.0e+30. One cannot take the nint of this number.
        ! The intent of the programer here was to check if IMKS is not equals to XMSDATA
        ! To do this we float IMKS and test if the absolute difference with XMSDATA is
        ! grather the smallest value of the type of XMSDATA (function  epsilon(XMSDATA))
        ! Origibal code:
        ! IF ( INDTS .NE. -1 .AND. IMKS .NE. NINT(XMSDATA) .AND.                       &
        !
        ! Encode mieux
        ! IMKS .NE. NINT(XMSDATA) est toujours vrai car un entier de peut pas egale 1 e+30
        ! Donc
        ! IF ( INDTS .NE. -1 .AND. .true. .AND.                       &
        ! Plus simplement
        ! IF ( INDTS .NE. -1 .AND.                       &

        !           IF ( INDTS .NE. -1 .AND. ( abs(float(IMKS) - XMSDATA) > epsilon(XMSDATA) ) .AND.                       &
        IF ( INDTS .NE. -1 .AND.                      &
             IDTYP .NE. 13 .AND. IDTYP .NE. 147 .AND.                                &
             ELEV(NSTN) .GT. -99900.) THEN
          QWRITE = .FALSE.
          IF (IDTYP .EQ. 18) THEN
            IF (QDRIBU .AND. LATI .GT. 15000) QWRITE = .TRUE.
          ELSE
            QWRITE = .TRUE.
          ENDIF
          !          IF (.NOT. (INDTS .EQ. -1 .OR. IMKS .EQ. NINT(XMSDATA) .OR.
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
    !PURPOSE - TO KEEP TRACK OF THE AGE OF THE SURFACE LAYER OF SNOW
    !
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
        NHRS = NINT(XNHRS)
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
            NHRS = NINT(XNHRS)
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

end module sfcoa_mod
