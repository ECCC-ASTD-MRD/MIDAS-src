
module obsErrors_mod
  ! MODULE obsErrors_mod (prefix='oer' category='2. B and R matrices')
  !
  !:Purpose: Subroutines to set up the observation-error standard deviations.
  !
  use midasMpi_mod
  use mathPhysConstants_mod
  use obsSpaceData_mod
  use obsSubSpaceData_mod
  use tovs_mod
  use codtyp_mod
  use bufr_mod
  use utilities_mod
  use runtimeInfo_mod
  use earthConstants_mod
  use physicsFunctions_mod
  use gps_mod
  use multiDual_mod
  use horizontalCoord_mod
  use verticalCoord_mod
  use columnData_mod
  use gridStateVector_mod
  use gridStateVectorFileIO_mod
  use rmatrix_mod
  use varNameList_mod
  use obsfiles_mod
  use burp_module
  use rttov_const, only: surftype_sea
  use statetocolumn_mod
  use satWind_mod
  use obsFlags_mod
  use codePrecision_mod
  use message_mod

  implicit none
  save
  private

  ! Private module parameter
  integer, parameter :: ncells = 21

  ! Public module variables
  ! tiepoint standard deviation for ASCAT backscatter anisotropy
  real, public, protected :: oer_ascatAnisOpenWater(ncells,12)
  real, public, protected :: oer_ascatAnisIce(ncells,12)
  ! Arrays for QC purpose
  real(8), public, protected :: oer_toverrst(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
  real(8), public, protected :: oer_cldPredThresh(tvs_maxChannelNumber,tvs_maxNumberOfSensors,2)
  integer, public, protected :: oer_tovutil(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
  real(8), public, protected :: oer_errThreshAllsky(tvs_maxChannelNumber,tvs_maxNumberOfSensors,2)
  logical, public, protected :: oer_useStateDepSigmaObs(tvs_maxChannelNumber,tvs_maxNumberOfSensors)

  ! Public procedures
  public :: oer_setObsErrors, oer_setObsErrorsFlowDependent
  public :: oer_SETERRGPSRO, oer_setErrBackScatAnisIce
  public :: oer_setInterchanCorr, oer_inflateErrAllsky, oer_chanIsAllsky
  public :: oer_getOceanDataParam_char, oer_getOceanDataParam_int, oer_getOceanDataParam_R8

  ! TOVS OBS ERRORS
  real(8) :: toverrst(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
  real(8) :: cldPredThresh(tvs_maxChannelNumber,tvs_maxNumberOfSensors,2)
  real(8) :: errThreshAllsky(tvs_maxChannelNumber,tvs_maxNumberOfSensors,2)
  integer :: tovutil(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
  logical :: useStateDepSigmaObs(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
  real(8) :: clearCldPredThresh(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
  real(8) :: inflateErrAllskyTtCoeff(tvs_maxNumberOfSensors)
  real(8) :: inflateErrAllskyHuCoeff(tvs_maxNumberOfSensors)
  integer :: instrumentIdsInflateErrAllskyTt(tvs_maxNumberOfSensors)
  integer :: instrumentIdsInflateErrAllskyHu(tvs_maxNumberOfSensors)
  integer :: numInstrumInflateErrAllskyTt, numInstrumInflateErrAllskyHu
  character(len=15) :: instrumentNamesInflateErrAllskyTt(tvs_maxNumberOfSensors)
  character(len=15) :: instrumentNamesInflateErrAllskyHu(tvs_maxNumberOfSensors)
  ! Ocean data
  type oceanDataParamsType
    character(len=20) :: dataType   = '' ! type of data: insitu, satellite, pseudo
    character(len=20) :: instrument = '' ! instrument: drifts, bouys, ships, AVHRR, VIIRS, AMSR2
    character(len=20) :: sensor     = '' ! sensor of satellite data: NOAA19, NOAA20,...
    character(len=20) :: sensorType = '' ! type of satellite data sensors: infrared, microwave,..
    integer           :: bufrCode = MPC_missingValue_INT ! bufr code for ocean variables (22042,...), varno in obs.files 
 
    integer           :: codeType   = MPC_missingValue_INT ! data codtype
    real(8)           :: dayError   = MPC_missingValue_R8  ! data error for daytime
    real(8)           :: nightError = MPC_missingValue_R8  ! data error for nighttime
  end type oceanDataParamsType
  integer, parameter :: maxNumberOceanDatasets = 30

  ! Ocean namelist variables
  integer :: numberOceanDatasets = MPC_missingValue_INT                ! MUST NOT BE INCLUDED IN NAMELIST!
  type(oceanDataParamsType) :: oceanDataParams(maxnumberOceanDatasets) ! list of oceanDataParamsType defining ocean obs errors

  ! CONVENTIONAL OBS ERRORS
  real(8) :: xstd_ua_ai_sw(20,11)
  real(8) :: xstd_sf(9,6)
  real(8) :: xstd_pr(2)
  real(8) :: xstd_sc(1)
  real(8) :: LVLVALUE(9), HGT_ERR(200,9)

  ! CONSTITUENT/CHEMISTRY OBS ERROR STD DEV
  ! Associated below to routines beginning with the prefix 'chm'
  type :: struct_chm_std
     !
     ! Structure containing information retrieved from auxiliary obs data file
     ! holding observation std dev information for constituent obs
     !
     !  Variable               Description
     !  --------               -----------
     !  n_stnid                Number of sub-families (identified via STNIDs)
     !  stnids                 Sub-families (STNIDs; * are wild cards)
     !  element                BUFR element in data block
     !  source                 0: Set entirely from the auxiliary file being read. No
     !                            initial values read from observation files
     !                         1: Initial values in observation files
     !                            (may be adjusted after input)
     !                         2: Initial values in observation files for variable number
     !                            of vertical levels (for error std deviations only)
     !  std_type               Index of setup approach (used in combination with source)
     !                         For source value 0 or 1,
     !                         0: std1 or observation file values (sigma)
     !                         1: max(std3,std2*ZVAL)  if source=0
     !                            max(std3,std2*sigma) otherwise
     !                         2: sqrt(std3**2+(std2*ZVAL)**2))  if source=0
     !                            sqrt(std3**2+(std2*sigma)**2)) otherwise
     !                         3: min(std3,max(std2,std1_chm*ZVAL)) if source=0
     !                            min(std3,max(std2,std1_chm*sigma))  otherwise
     !                         4: sqrt(std2**2+(std1*ZVAL)**2))  if source=0
     !                            sqrt(std2**2+(std1*sigma)**2)) otherwise
     !  ibegin                 Position index of start of data for given
     !                         sub-family in the arrays std1,levels,lat
     !  n_lvl                  Number of vertical levels (max number when source=2)
     !  levels                 Vertical levels (in coordinate of sub-family data)
     !  n_lat                  Number of latitudes
     !  lat                    Latitudes (degrees; ordered in increasing size)
     !  std1                   See std_type for usage (dependent on vertical level)
     !  std2                   See std_type for usage (independent of vertical level)
     !  std3                   See std_type for usage (independent of vertical level)

     integer ::  n_stnid
     character(len=12), allocatable :: stnids(:)
     integer, allocatable :: element(:),std_type(:),n_lat(:)
     integer, allocatable :: source(:),ibegin(:),n_lvl(:)
     real(8), allocatable :: std1(:),std2(:),std3(:)
     real(8), allocatable :: levels(:),lat(:)

     ! Array to hold std dev's read from auxiliary obs data/info file
     type(struct_oss_obsdata), allocatable :: obsStdDev(:)

  end type struct_chm_std

  type(struct_chm_std)  :: chm_std

  ! Sea Ice Concentration obs-error standard deviation
  real(8) :: xstd_sic(9)

  ! tiepoint standard deviation for ASCAT backscatter anisotropy
  real(8) :: ascatAnisSigmaOpenWater(ncells,12), ascatAnisSigmaIce(ncells,12)

  ! Hydrology
  real(8) :: xstd_hydro(1)

  integer :: n_sat_type, n_categorie
  integer :: tbl_m(200), tbl_h(200), tbl_t(200), tbl_g(200)
  integer :: surfaceObsTypeNumber

  character(len=9) :: SAT_AMV(200,10), SAT_LIST(200), MET_LIST(200)
  character(len=9) :: HTM_LIST(200), TMG_LIST(200), NSW_LIST(200)

  logical :: useTovsUtil
  character(len=48) :: obserrorMode

  ! Namelist variables:
  logical :: new_oer_sw                 ! use the 'new' method to compute errors for AMV observations
  logical :: obsfile_oer_sw             ! choose to read errors for AMV from the obs files
  logical :: visAndGustAdded            ! choose to read visibility and gust errors in addition to other conv variables
  logical :: mwAllskyTtInflateByOmp     ! choose to inflate all sky TT radiance errors by an amount related to O-P
  logical :: mwAllskyTtInflateByClwDiff ! choose to inflate all sky TT radiance errors by an amount related to cloud O-P
  logical :: mwAllskyHuInflateByOmp     ! choose to inflate all sky HU radiance errors by an amount related to O-P
  logical :: mwAllskyHuInflateBySiDiff  ! choose to inflate all sky HU radiance errors by an amount related to cloud O-P
  real(8) :: amsuaClearCldPredThresh(5) ! cloud threshold for considering obs as clear sky
  real(8) :: amsuaInflateErrAllskyCoeff ! state dependent obs error inflation factor
  real(8) :: minRetrievableClwValue     ! min threshould for 0.5 * (CLW_obs + CLW_FG) in all sky TT
  real(8) :: maxRetrievableClwValue     ! max threshould for 0.5 * (CLW_obs + CLW_FG) in all sky TT
  real(8) :: minRetrievableSiValue      ! min threshould for 0.5 * (SI_obs + SI_FG) in all sky HU
  real(8) :: maxRetrievableSiValue      ! max threshould for 0.5 * (SI_obs + SI_FG) in all sky HU
  logical :: readOldSymmetricObsErrFile ! choose to read 'old style' obs error file, when only AMSU-A was all sky
  character(len=12) :: dropSondeWindDynamic  ! dynamic approach to inflate dropsonde wind errors based on O-B, sigmaO and sigmaB
  character(len=12) :: dropSondePsurfDynamic ! dynamic approach to inflate dropsonde surface pressure errors based on O-B, sigmaO and sigmaB
  logical :: dropSondeWindSameUVerror   ! give the same inflated dropsonde error to both wind components (true) or not (false)
  real(8) :: dropSondeWindTransitionFactor  ! factor to the transition point in the dynamic approach to inflate the dropsonde wind errors
  real(8) :: dropSondePsurfTransitionFactor ! factor to the transition point in the dynamic approach to inflate the droopsonde surface pressure error
  real(8) :: dropSondeWindSlope         ! slope used in the dynamic approach to inflate the dropsonde wind errors
  real(8) :: dropSondePsurfSlope        ! slope used in the dynamic approach to inflate the droopsonde surface pressure errors
contains

  !--------------------------------------------------------------------------
  ! oer_setInterchanCorr
  !--------------------------------------------------------------------------
  subroutine oer_setInterchanCorr()
    !
    ! :Purpose: Setup of interchannel observation errors correlations
    !
    use rmatrix_mod
    IMPLICIT NONE

    ! Locals:
    INTEGER ::  ISENS

    if (tvs_nsensors == 0) then
      write(*,*) 'oer_setInterchanCorr: tvs_nsensors is zero, skipping setup'
      return
    end if

    ! Initialization of the correlation matrices
    call rmat_init(tvs_nsensors, tvs_headerEnd)
    if (rmat_lnondiagr) then
      do isens = 1, tvs_nsensors
        if (tvs_isReallyPresent(isens)) call rmat_readCMatrix(tvs_listSensors(:,isens), isens, tvs_ichan(1:tvs_nchan(isens),isens))
      end do
    end if

  END SUBROUTINE oer_setInterchanCorr

  !--------------------------------------------------------------------------
  ! oer_setObsErrors
  !--------------------------------------------------------------------------
  subroutine oer_setObsErrors(obsSpaceData, obserrorMode_in, useTovsUtil_opt)
    !
    ! :Purpose: read and set (static) observation errors
    !
    type(struct_obs)             :: obsSpaceData    ! observation-space data
    character(len=*), intent(in) :: obserrorMode_in ! MIDAS mode ('analysis', 'FSO', 'bgck', ...) selecting the errors to use
    logical, optional            :: useTovsUtil_opt ! use the radiance channel selection of the obs error file (default: .false.)

    namelist /namoer/ new_oer_sw, obsfile_oer_sw, visAndGustAdded
    namelist /namoer/ mwAllskyTtInflateByOmp, mwAllskyTtInflateByClwDiff
    namelist /namoer/ mwAllskyHuInflateByOmp, mwAllskyHuInflateBySiDiff
    namelist /namoer/ amsuaClearCldPredThresh, amsuaInflateErrAllskyCoeff
    namelist /namoer/ minRetrievableClwValue, maxRetrievableClwValue
    namelist /namoer/ minRetrievableSiValue, maxRetrievableSiValue
    namelist /namoer/ instrumentNamesInflateErrAllskyTt, instrumentNamesInflateErrAllskyHu
    namelist /namoer/ readOldSymmetricObsErrFile, dropSondeWindDynamic, dropSondePsurfDynamic
    namelist /namoer/ dropSondeWindSameUVerror, dropSondeWindTransitionFactor, dropSondePsurfTransitionFactor
    namelist /namoer/ dropSondeWindSlope, dropSondePsurfSlope
    integer :: ierr

    !
    !- 1.  Setup Mode
    !
    obserrorMode = obserrorMode_in

    ! Additional key to allow the use of 'util' column in stats_tovs file
    if (present(useTovsUtil_opt)) then
      useTovsUtil = useTovsUtil_opt
    else
      useTovsUtil = .false.
    end if

    ! read namelist namoer
    new_oer_sw = .false.
    obsfile_oer_sw  = .false.
    visAndGustAdded = .false.
    mwAllskyTtInflateByOmp = .false.
    mwAllskyTtInflateByClwDiff = .false.
    mwAllskyHuInflateByOmp = .false.
    mwAllskyHuInflateBySiDiff = .false.
    amsuaClearCldPredThresh(:) = 0.03D0
    amsuaClearCldPredThresh(1) = 0.05D0
    amsuaClearCldPredThresh(4) = 0.02D0
    amsuaInflateErrAllskyCoeff = 13.0D0
    minRetrievableClwValue = 0.0d0
    maxRetrievableClwValue = 3.0d0
    minRetrievableSiValue = -10.0d0
    maxRetrievableSiValue = 30.0d0
    instrumentNamesInflateErrAllskyTt(:) = '***UNDEFINED***'
    instrumentNamesInflateErrAllskyHu(:) = '***UNDEFINED***'
    readOldSymmetricObsErrFile = .true.
    dropSondeWindDynamic  = 'none'
    dropSondePsurfDynamic = 'none'
    dropSondeWindSameUVerror = .false.
    dropSondeWindTransitionFactor  = 1.0d0
    dropSondePsurfTransitionFactor = 1.0d0
    dropSondeWindSlope    = 1.0d0
    dropSondePsurfSlope   = 1.0d0

    if (utl_isNamelistPresent('namoer','./flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read (utl_flnml, nml = NAMOER, iostat = ierr)
      if (ierr /= 0) call rti_abort('oer_setObsErrors: Error reading namelist')
      if (mmpi_myid == 0) write(*,nml=namoer)
      call rti_tmg_stop(181)
    else
      write(*,*)
      write(*,*) 'oer_setObsErrorsStatic: namoer is missing in the namelist. The default value will be taken.'
    end if

    !
    !- 2.  Read in the observation std dev errors
    !

    !- 2.1 Radiance data
    if (obs_famexist(obsSpaceData,'TO')) then
      call oer_readObsErrorsTOVS
      call oer_setInstrumIdArrInflateErrAllsky
    else
      write(*,*) "oer_setObsErrors: No brightness temperature observations found."
    end if

    !- 2.2 Conventional data
    if (obs_famExist(obsSpaceData, 'UA') .or. obs_famExist(obsSpaceData, 'AI') .or. obs_famExist(obsSpaceData, 'SW') .or. &
        obs_famExist(obsSpaceData, 'SF') .or. obs_famExist(obsSpaceData, 'GP') .or. obs_famExist(obsSpaceData, 'SC') .or. &
        obs_famExist(obsSpaceData, 'PR')) then
      call oer_readObsErrorsCONV()
    else
      write(*,*) "oer_setObsErrors: No conventional weather observations found."
    end if

    !- 2.3 Constituent data
    if (obs_famexist(obsSpaceData,'CH')) then
      call chm_read_obs_err_stddev
    else
      write(*,*) "oer_setObsErrors: No CH observations found."
    end if

    !- 2.4 Sea ice concentration
    if (obs_famexist(obsSpaceData,'GL')) then
      call oer_readObsErrorsIce
    else
      write(*,*) "oer_setObsErrors: No GL observations found."
    end if

    !- 2.5 Ocean data
    if (obs_famexist(obsSpaceData,'OS') .or. &
        obs_famexist(obsSpaceData,'SH')) then
      call oer_readObsErrorsOcean
    else
      call msg('oer_setObsErrors', 'No ocean state observations found.')
    end if

    !- 2.6 Hydrology
    if (obs_famexist(obsSpaceData,'HY')) then
      call oer_readObsErrorsHydro
    else
      write(*,*) "oer_setObsErrors: No HY observations found."
    end if

    !
    !- 3.  Set obs error information in obsSpaceData object
    !
    call oer_fillObsErrors(obsSpaceData)

    !
    !- 4.  Deallocate temporary storage
    !
    if (obs_famExist(obsSpaceData,'CH')) call chm_dealloc_obs_err_stddev

  end subroutine oer_setObsErrors

  !--------------------------------------------------------------------------
  ! oer_readObsErrorsTOVS
  !--------------------------------------------------------------------------
  subroutine oer_readObsErrorsTOVS
    !
    ! :Purpose: Read the observation error statistics and
    !           utilization flag for TOVS processing. This information
    !           resides on an ASCII file and is read using a free format.
    !
    implicit none

    ! Locals:
    integer, parameter :: bgckColumnIndex = 1
    integer, parameter :: analysisColumnIndex = 2
    integer :: IER, ILUTOV, ILUTOV2, JI, obsErrorColumnIndex, JL, JM
    integer :: INUMSAT, INUMSAT2, ISAT, IPLF, sensorIndex
    integer :: IPLATFORM(tvs_maxNumberOfSensors), ISATID(tvs_maxNumberOfSensors)
    integer :: IINSTRUMENT(tvs_maxNumberOfSensors), NUMCHN(tvs_maxNumberOfSensors)
    integer :: NUMCHNIN(tvs_maxNumberOfSensors)
    integer :: IPLATFORM2, ISATID2, IINSTRUMENT2, NUMCHNIN2
    integer :: IUTILST(tvs_maxChannelNumber,tvs_maxNumberOfSensors), IUTILST_TMP
    integer :: ICHN(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
    integer :: ICHNIN(tvs_maxChannelNumber,tvs_maxNumberOfSensors), ICHNIN_TMP, ICHNIN2_TMP
    integer :: ICHNIN2(tvs_maxChannelNumber)
    real(8) :: TOVERRIN(tvs_maxChannelNumber,2,tvs_maxNumberOfSensors)
    real(8) :: TOVERRIN1_TMP, TOVERRIN2_TMP
    real(8) :: cldPredThreshInput(tvs_maxChannelNumber,tvs_maxNumberOfSensors,2)
    real(8) :: cldPredThreshInput1_TMP, cldPredThreshInput2_TMP
    real(8) :: errThreshAllskyInput(tvs_maxChannelNumber,tvs_maxNumberOfSensors,2)
    real(8) :: errThreshAllskyInput1_TMP, errThreshAllskyInput2_TMP
    real(8) :: tovsObsInflation(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
    real(8) :: tovsObsInflation_TMP
    real(8) :: clearCldPredThreshInput(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
    real(8) :: clearCldPredThreshInput_tmp
    real(8) :: inflateErrAllskyTtCoeffInput(tvs_maxNumberOfSensors)
    real(8) :: inflateErrAllskyHuCoeffInput(tvs_maxNumberOfSensors)
    integer :: useStateDepSigmaObsInput(tvs_maxChannelNumber,tvs_maxNumberOfSensors)
    integer :: useStateDepSigmaObsInput_TMP
    integer :: instrumId, wordCount, channelOffset
    character (len=132) :: CLDUM,CPLATF,CINSTR, CSATNAME(tvs_maxNumberOfSensors)
    character (len=256) :: lineRead

    write(*,*) 'oer_readObsErrorsTOVS: reading observation error statistics required for TOVS processing'

    !
    !    1. Initialize
    !       ----------
    !
    TOVERRST(:,:) = 0.0D0
    TOVERRIN(:,:,:) = 0.0D0
    cldPredThresh(:,:,:) = 0.0d0
    cldPredThreshInput(:,:,:) = 0.0d0
    errThreshAllsky(:,:,:) = 0.0d0
    errThreshAllskyInput(:,:,:) = 0.0d0
    tovsObsInflation(:,:) = 0.0d0
    IUTILST(:,:) = 0
    useStateDepSigmaObs(:,:) = .false.
    useStateDepSigmaObsInput(:,:) = 0
    clearCldPredThresh(:,:) = 0.0d0
    clearCldPredThreshInput(:,:) = 0.0d0
    inflateErrAllskyTtCoeff(:) = 0.0d0
    inflateErrAllskyTtCoeffInput(:) = 0.0d0
    inflateErrAllskyHuCoeff(:) = 0.0d0
    inflateErrAllskyHuCoeffInput(:) = 0.0d0

    IPLATFORM(:) = 0
    NUMCHN(:) = 0
    NUMCHNIN(:) = 0
    ICHN(:,:) = 0
    ICHNIN(:,:) = 0
    ICHNIN2(:) = 0

    if (tvs_headerEnd < 0) return

    !
    !     2. Open the file
    !        -------------
    !
    ilutov = 0
    IER =  FNOM(ILUTOV,'stats_tovs','SEQ+FMT',0)
    if (IER < 0) call rti_abort ('oer_readObsErrorsTOVS: Problem opening file stats_tovs')

    !
    !     3. Read number of satellites
    !        -------------------------
    !
    read(ILUTOV,*)
    read(ILUTOV,*) INUMSAT
    read(ILUTOV,*)

    if (inumsat > tvs_maxNumberOfSensors) then
      write(*,'(A)') ' Number of sensors in stats_tovs file is greater than maximum allowed (tvs_maxNumberOfSensors)'
      call rti_abort('oer_readObsErrorsTOVS')
    end if

    !
    !     4. Read the satellite identification, the number of channels,
    !        the observation errors and the utilization flags
    !        ----------------------------------------------------------
    !
    write(*,*) 'oer_readObsErrorsTOVS: Reading stats_tovs file.'

    DO JL = 1, INUMSAT

      read(ILUTOV,*)
      read(ILUTOV,'(A)') CLDUM
      write(*,'(A)') trim(CLDUM)
      CINSTR=CLDUM
      call split(CINSTR," ",CPLATF)
      write(*,*) "CINSTR: ", trim(CINSTR)
      write(*,*) "CPLATF: ", trim(CPLATF)
      read(ILUTOV,*)
      read(ILUTOV,*) ISATID(JL), NUMCHNIN(JL)

      do JI = 1, 3
        read(ILUTOV,*)
      end do

      if (CPLATF == 'FY-3C') THEN
         CPLATF = 'FY3-3'
         CINSTR = 'MWHS2'
      else if (CPLATF == 'FY-3D') THEN
         CPLATF = 'FY3-4'
         CINSTR = 'MWHS2'
      else if (CPLATF == 'FY-3E') THEN
         CPLATF = 'FY3-5'
         CINSTR = 'MWHS2'
      end if

      ! store complete satellite name (e.g. NOAA19, METOP-2)
      CSATNAME(JL) = CPLATF

      IPLATFORM(JL) =  tvs_getPlatformId(CPLATF)

      if (IPLATFORM(JL) == -1) call rti_abort ('oer_readObsErrorsTOVS: Unknown platform!')

      IINSTRUMENT(JL) = tvs_getInstrumentId(CINSTR)

      if (IINSTRUMENT(JL) == -1) call rti_abort ('oer_readObsErrorsTOVS: Unknown instrument!')

      sensorIndex = tvs_sensorIndexFromInstSatNames(  &
           trim(tvs_inst_name(IINSTRUMENT(JL))), trim(CSATNAME(JL)) )
      if (sensorIndex /= -1) then
        channelOffset = tvs_channelOffset(sensorIndex)
      else
        channelOffset = 0
      end if
      write(*,*) 'oer_readObsErrorsTOVS: sensorIndex, channelOffset, cinstr, iinstrument = ', &
                 sensorIndex, channelOffset, trim(cinstr), trim(cplatf), iinstrument(jl)

      do JI = 1, NUMCHNIN(JL)
        read(ILUTOV,*) ICHNIN_TMP, TOVERRIN1_TMP, TOVERRIN2_TMP, IUTILST_TMP, tovsObsInflation_TMP
        ICHNIN(JI,JL) = ICHNIN_TMP - channelOffset
        TOVERRIN(ICHNIN(JI,JL),1,JL) = TOVERRIN1_TMP
        TOVERRIN(ICHNIN(JI,JL),2,JL) = TOVERRIN2_TMP
        IUTILST(ICHNIN(JI,JL),JL) = IUTILST_TMP
        tovsObsInflation(ICHNIN(JI,JL),JL) = tovsObsInflation_TMP
      end do
      read(ILUTOV,*)

    end do

    ! read in the parameters to define the user-defined symmetric TOVS errors
    if (tvs_mwAllskyAssim) then
      ilutov2 = 10
      IER =  FNOM(ILUTOV2,'stats_tovs_symmetricObsErr','SEQ+FMT',0)
      if (IER < 0) call rti_abort ('oer_readObsErrorsTOVS: Problem opening symmetricObsErr file.')

      read(ILUTOV2,*)
      read(ILUTOV2,*) INUMSAT2
      read(ILUTOV2,*)

      write(*,*) 'oer_readObsErrorsTOVS: Reading symmetricObsErr file.'

      DO JL = 1, INUMSAT2

        sensorIndex = tvs_sensorIndexFromInstSatNames(  &
             trim(tvs_inst_name(IINSTRUMENT(JL))), trim(CSATNAME(JL)) )
        if (sensorIndex /= -1) then
          channelOffset = tvs_channelOffset(sensorIndex)
        else
          channelOffset = 0
        end if

        read(ILUTOV2,*)
        read(ILUTOV2,'(A)') CLDUM
        write(*,'(A)') CLDUM
        CINSTR = CLDUM
        call split(CINSTR," ",CPLATF)
        write(*,*) "CINSTR: ", trim(CINSTR)
        write(*,*) "CPLATF: ", trim(CPLATF)
        read(ILUTOV2,*)

        ! If reading the old style stats_tovs_symmetricObsErr, the the all-sky parameters are available only for AMSUA.
        if (readOldSymmetricObsErrFile) then
          read(ILUTOV2,*) ISATID2, NUMCHNIN2
          if (CINSTR == "AMSUA") inflateErrAllskyTtCoeffInput(JL) = amsuaInflateErrAllskyCoeff
        else
          read(ILUTOV2,'(a)') lineRead
          wordCount = countWordsInLine(lineRead)
          if (wordCount == 3) then
            instrumId = IINSTRUMENT(JL)
            if (tvs_isInstrumAllskyTtAssim(instrumId) .and. tvs_isInstrumAllskyHuAssim(instrumId)) then
              call rti_abort ('oer_readObsErrorsTOVS: provide new stats_tovs_symmetricObsErr file for all-sky TT/HU.')
            end if
            read(lineRead,*) ISATID2, NUMCHNIN2, inflateErrAllskyTtCoeffInput(JL)
          else if (wordCount == 4) then
            read(lineRead,*) ISATID2, NUMCHNIN2, inflateErrAllskyTtCoeffInput(JL), inflateErrAllskyHuCoeffInput(JL)
          else
            call rti_abort ('oer_readObsErrorsTOVS: incorrect number of words in stats_tovs_symmetricObsErr file.')
          end if
        end if

        if (ISATID2 /= ISATID(JL) .or. NUMCHNIN2 /= NUMCHNIN(JL)) then
          write(*,*) 'ISATID2=', ISATID2, ', NUMCHNIN2=', NUMCHNIN2
          call rti_abort ('oer_readObsErrorsTOVS: problem with ISATID2, NUMCHNIN2 in symmetricObsErr')
        end if

        do JI = 1, 3
          read(ILUTOV2,*)
        end do

        IPLATFORM2 = tvs_getPlatformId(CPLATF)
        IINSTRUMENT2 = tvs_getInstrumentId(CINSTR)
        if (IPLATFORM2 /= IPLATFORM(JL) .or. IINSTRUMENT2 /= IINSTRUMENT(JL)) &
          call rti_abort ('oer_readObsErrorsTOVS: problem with IPLATFORM2, IINSTRUMENT2 in symmetricObsErr')

        do JI = 1, NUMCHNIN2
          ! If reading the old style stats_tovs_symmetricObsErr, then the all-sky parameters are available only for AMSUA.
          if (readOldSymmetricObsErrFile) then
            read(ILUTOV2,*) ICHNIN2_TMP, cldPredThreshInput1_TMP, cldPredThreshInput2_TMP, &
                  errThreshAllskyInput1_TMP, errThreshAllskyInput2_TMP, &
                  useStateDepSigmaObsInput_TMP
            ICHNIN2(JI) = ICHNIN2_TMP - channelOffset
            cldPredThreshInput(ICHNIN2(JI),JL,1) = cldPredThreshInput1_tmp
            cldPredThreshInput(ICHNIN2(JI),JL,2) = cldPredThreshInput2_tmp
            errThreshAllskyInput(ICHNIN2(JI),JL,1) = errThreshAllskyInput1_tmp
            errThreshAllskyInput(ICHNIN2(JI),JL,2) = errThreshAllskyInput2_tmp
            useStateDepSigmaObsInput(ICHNIN2(JI),JL) = useStateDepSigmaObsInput_tmp
            if (CINSTR == "AMSUA") then
              if (ICHNIN2(JI) >= 1 .and. ICHNIN2(JI) <= 5) then
                clearCldPredThreshInput(ICHNIN2(JI),JL) = amsuaClearCldPredThresh(ICHNIN2(JI))
              end if
            end if
          else
            read(ILUTOV2,*) ICHNIN2_tmp, cldPredThreshInput1_tmp, cldPredThreshInput2_tmp, &
                  errThreshAllskyInput1_tmp, errThreshAllskyInput2_tmp, &
                  clearCldPredThreshInput_tmp, &
                  useStateDepSigmaObsInput_tmp
            ICHNIN2(JI) = ICHNIN2_TMP - channelOffset
            cldPredThreshInput(ICHNIN2(JI),JL,1) = cldPredThreshInput1_tmp
            cldPredThreshInput(ICHNIN2(JI),JL,2) = cldPredThreshInput2_tmp
            errThreshAllskyInput(ICHNIN2(JI),JL,1) = errThreshAllskyInput1_tmp
            errThreshAllskyInput(ICHNIN2(JI),JL,2) = errThreshAllskyInput2_tmp
            clearCldPredThreshInput(ICHNIN2(JI),JL) = clearCldPredThreshInput_tmp
            useStateDepSigmaObsInput(ICHNIN2(JI),JL) = useStateDepSigmaObsInput_tmp
          end if

          if (ICHNIN2(JI) /= ICHNIN(JI,JL)) &
            call rti_abort ('oer_readObsErrorsTOVS: problem with ICHNIN2 in symmetricObsErr')

        end do
        read(ILUTOV2,*)

      end do

      IER = FCLOS(ILUTOV2)
      if (IER /= 0) call rti_abort ('oer_readObsErrorsTOVS')

    end if

    !
    !   Select input error to use: if ANAL mode, use ERRANAL (obsErrorColumnIndex=2);
    !   otherwise use ERRBGCK (obsErrorColumnIndex=1)
    !
    if (trim(obserrorMode) == 'analysis' .or. trim(obserrorMode) == 'FSO') THEN
      obsErrorColumnIndex = analysisColumnIndex
    else
      obsErrorColumnIndex = bgckColumnIndex
    end if

    !
    !   Fill the observation error array TOVERRST
    !
    write(*,*) 'oer_readObsErrorsTOVS: Fill error array TOVERRST.'
    do JM = 1, INUMSAT
      do JL = 1, tvs_nsensors
        if (tvs_platforms (JL) == IPLATFORM(JM) .AND. tvs_satellites(JL) == ISATID(JM)) THEN
          if (tvs_instruments (JL) == IINSTRUMENT(JM)) THEN
            NUMCHN(JL)=NUMCHNIN(JM)
            do JI = 1, tvs_maxChannelNumber
              TOVERRST(JI,JL) = TOVERRIN(JI,obsErrorColumnIndex,JM)
              ICHN(JI,JL) = ICHNIN(JI,JM)

              if (tvs_mwAllskyAssim) then
                cldPredThresh(JI,JL,:) = cldPredThreshInput(JI,JM,:)
                errThreshAllsky(JI,JL,:) = errThreshAllskyInput(JI,JM,:)
                clearCldPredThresh(JI,JL) = clearCldPredThreshInput(JI,JM)
                useStateDepSigmaObs(JI,JL) = (useStateDepSigmaObsInput(JI,JM) == 1)

                if (JI == 1) then
                  inflateErrAllskyTtCoeff(JL) = inflateErrAllskyTtCoeffInput(JM)
                  inflateErrAllskyHuCoeff(JL) = inflateErrAllskyHuCoeffInput(JM)
                end if

                ! inflate the errThreshAllsky in analysis mode
                if (obsErrorColumnIndex == analysisColumnIndex) then
                  errThreshAllsky(JI,JL,1) = errThreshAllsky(JI,JL,1) * tovsObsInflation(JI,JM)
                  errThreshAllsky(JI,JL,2) = errThreshAllsky(JI,JL,2) * tovsObsInflation(JI,JM)
                end if
              end if

            end do
            if (trim(obserrorMode) == 'bgck' .or. useTovsUtil) THEN
              do JI = 1, tvs_maxChannelNumber
                ! channel Selection using array IUTILST(chan,sat):
                !   0 (blacklisted)
                !   1 (assmilate)
                !   2 (assimilate over open water only)
                tovutil(JI,JL) =  IUTILST(JI,JM)
              end do
            end if
          end if
        end if
      end do
    end do

    !
    !  Check that oberservation error statistics have been defined for
    !  all the satellites specified in the namelist.
    !
    do JL = 1, tvs_nsensors
      IPLF = utl_findloc(IPLATFORM(1:INUMSAT) , tvs_platforms(JL))
      ISAT =  utl_findloc(ISATID(1:INUMSAT), tvs_satellites(JL))
      if (IPLF == 0 .OR. ISAT == 0) THEN
        write(*,'(A,I3)') 'oer_readObsErrorsTOVS: Observation errors not defined for sensor #', JL
        call rti_abort ('oer_readObsErrorsTOVS')
      end if
      if (NUMCHN(JL) == 0) THEN
        write(*,'(A,I3)') 'oer_readObsErrorsTOVS: Problem setting errors for sensor #', JL
        call rti_abort ('oer_readObsErrorsTOVS')
      end if
    end do

    !
    !    5. Print out observation errors for each sensor
    !       --------------------------------------------
    !
    if (mmpi_myid == 0) THEN
      write(*,*) 'Radiance observation errors read from file'
      write(*,*) '------------------------------------------'
      do JL = 1, tvs_nsensors
        write(*,'(A,I2,4(A))') 'SENSOR #', JL, ', Platform: ', tvs_satelliteName(JL), &
                                ', Instrument: ',tvs_instrumentName(JL)
        if (tvs_mwAllskyAssim .and. any(useStateDepSigmaObs(ICHN(1:NUMCHN(JL),JL),JL))) then
          write(*,'(A,4(2X,A8),(1X,A9),(2X,A3))') 'Channel','cld1','cld2','sigmaO1','sigmaO2','anlErrInf','use'
          do JI = 1, NUMCHN(JL)
            write(*,'(I7,5(2X,F8.4),(2X,L3))') ICHN(JI,JL), &
              cldPredThresh(ICHN(JI,JL),JL,1), cldPredThresh(ICHN(JI,JL),JL,2), &
              errThreshAllsky(ICHN(JI,JL),JL,1), errThreshAllsky(ICHN(JI,JL),JL,2), &
              clearCldPredThresh(ICHN(JI,JL),JL), &
              useStateDepSigmaObs(ICHN(JI,JL),JL)
          end do
          write(*,'(A,(2X,F8.4),A,(2X,F8.4))') 'inflateErrAllskyTtCoeff=', inflateErrAllskyTtCoeff(JL), &
                                               'inflateErrAllskyHuCoeff=', inflateErrAllskyHuCoeff(JL)
        else
          write(*,'(A,2X,A8)') 'Channel','sigmaO'
          do JI = 1, NUMCHN(JL)
            write(*,'(I7,1(2X,F8.4))') ICHN(JI,JL),TOVERRST(ICHN(JI,JL),JL)
          end do
        end if
      end do
    end if

    !
    !    6. Close the file
    !       --------------
    !
    IER = FCLOS(ILUTOV)
    if (IER /= 0) call rti_abort ('oer_readObsErrorsTOVS')

    ! Check all-sky channel numbers in useStateDepSigmaObs and all-sky channel numbers from NAMTOV match
    call tvs_checkAllskyChanNum(useStateDepSigmaObs(:,:))

    !
    !    7. Fill the publics variables for QC purpose
    !       --------------
    oer_toverrst(:,:) = toverrst(:,:)
    oer_tovutil (:,:) = tovutil(:,:)
    oer_cldPredThresh(:,:,:) = cldPredThresh(:,:,:)
    oer_errThreshAllsky(:,:,:) = errThreshAllsky(:,:,:)
    oer_useStateDepSigmaObs(:,:) = useStateDepSigmaObs(:,:)

  contains

    !--------------------------------------------------------------------------
    ! compact
    !--------------------------------------------------------------------------
    subroutine compact(str)
      ! Code from Benthien's module: http://www.gbenthien.net/strings/index.html
      ! Converts multiple spaces and tabs to single spaces; deletes control characters;
      ! removes initial spaces.
      implicit none

      ! Arguments:
      character(len=*), intent(inout) :: str ! string to compact (modified in place)

      ! Locals:
      character(len=1):: ch
      character(len=len_trim(str)):: outstr
      integer isp,k,lenstr,i,ich

      str=adjustl(str)
      lenstr=len_trim(str)
      outstr=' '
      isp=0
      k=0

      do i=1,lenstr
        ch=str(i:i)
        ich=iachar(ch)

        select case(ich)
        case(9,32)    ! space or tab character
          if(isp==0) then
            k=k+1
            outstr(k:k)=' '
          end if
          isp=1
        case(33:)              ! not a space, quote, or control character
          k=k+1
          outstr(k:k)=ch
          isp=0
        end select

      end do

      str=adjustl(outstr)

    end subroutine compact

    !--------------------------------------------------------------------------
    ! split
    !--------------------------------------------------------------------------
    subroutine split(str, delims, before)
      !
      ! :Comment:
      !
      ! Code extracted from Benthien's module: http://www.gbenthien.net/strings/index.html
      ! Routine finds the first instance of a character from 'delims' in the
      ! the string 'str'. The characters before the found delimiter are
      ! output in 'before'. The characters after the found delimiter are
      ! output in 'str'.
      !
      implicit none

      ! Arguments:
      character(len=*), intent(inout) :: str    ! input string; on output, the characters after the delimiter
      character(len=*), intent(in)    :: delims ! list of delimiter characters
      character(len=*), intent(out)   :: before ! characters before the first delimiter found

      ! Locals:
      character :: ch,cha
      integer lenstr,i,k,ipos,iposa
      str=adjustl(str)
      call compact(str)
      lenstr=len_trim(str)

      if(lenstr == 0) return ! string str is empty
      k=0
      before=' '
      do i=1,lenstr
        ch=str(i:i)

        ipos=index(delims,ch)

        if(ipos == 0) then ! character is not a delimiter
          k=k+1
          before(k:k)=ch
          cycle
        end if
        if(ch /= ' ') then ! character is a delimiter that is not a space
          str=str(i+1:)
          exit
        end if

        cha=str(i+1:i+1)  ! character is a space delimiter
        iposa=index(delims,cha)
        if(iposa > 0) then   ! next character is a delimiter
          str=str(i+2:)
          exit
        else
          str=str(i+1:)
          exit
        end if
      end do
      if(i >= lenstr) str=''

      str=adjustl(str) ! remove initial spaces

    end subroutine split

    !--------------------------------------------------------------------------
    ! countWordsInLine
    !--------------------------------------------------------------------------
    function countWordsInLine(line) result(wordCount)
      !
      ! :Purpose: Count number of words in a line
      !
      implicit none

      ! Arguments:
      character(len=*), intent(in) :: line ! line of text
      ! Result:
      integer :: wordCount

      ! Locals:
      character(len=256) :: trimmedLine, word
      integer :: ierr

      wordCount = 0
      trimmedLine = line
      do
        trimmedLine = trim(adjustl(trimmedLine))
        read(trimmedLine,*,iostat=ierr) word

        if (ierr /= 0) exit

        wordCount = wordCount + 1
        trimmedLine = trimmedLine(len_trim(adjustl(word))+1:)
      end do
    end function countWordsInLine

  end subroutine oer_readObsErrorsTOVS

  !--------------------------------------------------------------------------
  ! oer_setInstrumIdArrInflateErrAllsky
  !--------------------------------------------------------------------------
  subroutine oer_setInstrumIdArrInflateErrAllsky
    !
    ! :Purpose: set arrays of instrument IDs for which the error inflation is requested in all-sky TT/HU.
    !
    implicit none

    ! Locals:
    integer :: sensorIndex

    instrumentIdsInflateErrAllskyTt(:) = -1
    do sensorIndex = 1, tvs_nsensors
      instrumentIdsInflateErrAllskyTt(sensorIndex) = tvs_getInstrumentId(instrumentNamesInflateErrAllskyTt(sensorIndex))
      if (instrumentNamesInflateErrAllskyTt(sensorIndex) /= '***UNDEFINED***') then
        if (instrumentIdsInflateErrAllskyTt(sensorIndex) == -1) then
          write(*,*) sensorIndex, instrumentNamesInflateErrAllskyTt(sensorIndex)
          call rti_abort('oer_setInstrumIdArrInflateErrAllsky: Unknown instrument name to inflate error for all-sky TT')
        end if
      else
        numInstrumInflateErrAllskyTt = sensorIndex - 1
        exit
      end if
    end do

    instrumentIdsInflateErrAllskyHu(:) = -1
    do sensorIndex = 1, tvs_nsensors
      instrumentIdsInflateErrAllskyHu(sensorIndex) = tvs_getInstrumentId(instrumentNamesInflateErrAllskyHu(sensorIndex))
      if (instrumentNamesInflateErrAllskyHu(sensorIndex) /= '***UNDEFINED***') then
        if (instrumentIdsInflateErrAllskyHu(sensorIndex) == -1) then
          write(*,*) sensorIndex, instrumentNamesInflateErrAllskyHu(sensorIndex)
          call rti_abort('oer_setInstrumIdArrInflateErrAllsky: Unknown instrument name to inflate error for all-sky Hu')
        end if
      else
        numInstrumInflateErrAllskyHu = sensorIndex - 1
        exit
      end if
    end do

    if (mmpi_myid == 0) then
      write(*,*) 'oer_setInstrumIdArrInflateErrAllsky: Instrument IDs to inflate error for all-sky TT: ', &
                  instrumentIdsInflateErrAllskyTt(1:numInstrumInflateErrAllskyTt)
      write(*,*) 'oer_setInstrumIdArrInflateErrAllsky: Instrument IDs to inflate error for all-sky HU: ', &
                  instrumentIdsInflateErrAllskyHu(1:numInstrumInflateErrAllskyHu)
    end if

  end subroutine oer_setInstrumIdArrInflateErrAllsky

  !--------------------------------------------------------------------------
  ! oer_readObsErrorsCONV
  !--------------------------------------------------------------------------
  subroutine oer_readObsErrorsCONV()
    !
    ! :Purpose: read observation errors (modification of former readcovo subroutine) of conventional data
    !
    implicit none

    ! Locals:
    integer :: ierr, jlev, jelm, jcat, icodtyp, nulstat
    logical             :: LnewExists
    character (len=128) :: ligne

    if (visAndGustAdded) then
      surfaceObsTypeNumber = 6
    else
      surfaceObsTypeNumber = 4
    end if

    ! CHECK THE EXISTENCE OF THE NEW FILE WITH STATISTICS
    inquire(file = 'obserr', exist = LnewExists)
    if (LnewExists) then
      write(*,*) '--------------------------------------------------------'
      write(*,*) 'oer_readObsErrorsCONV: reads observation errors in obserr'
      write(*,*) '--------------------------------------------------------'
    else
      call rti_abort('oer_readObsErrorsCONV: NO OBSERVATION STAT FILE FOUND!!')
    end if

    ! Read observation errors from file obserr for conventional data
    nulstat=0
    ierr=fnom(nulstat, 'obserr', 'SEQ', 0)
    if (ierr == 0) then
      write(*,*) 'oer_readObsErrorsCONV: File =  ./obserr'
      write(*,*) ' opened as unit file ',nulstat
      open(unit=nulstat, file='obserr', status='OLD')
    else
      call rti_abort('oer_readObsErrorsCONV: COULD NOT OPEN FILE obserr!!!')
    end if

    write(*, '(A)') ' '

    do jlev = 1,3
      read(nulstat, '(A)') ligne
      write(*, '(A)') trim(ligne)
    end do

    do jlev = 1, 19
      read(nulstat, *) (xstd_ua_ai_sw(jlev,jelm), jelm=1,11)
      write(*, '(f6.0,10f6.1)')  (xstd_ua_ai_sw(jlev,jelm), jelm=1,11)
    end do

    do jlev = 1,5
      read(nulstat, '(A)') ligne
      write(*, '(A)') trim(ligne)
    end do

    read(nulstat, *) xstd_pr(1),xstd_pr(2)
    write(*, '(2f6.1)')  xstd_pr(1),xstd_pr(2)

    do jlev = 1,5
      read(nulstat, '(A)') ligne
      write(*, '(A)') trim(ligne)
    end do

    read(nulstat, *) xstd_sc(1)
    write(*, '(f8.3)')  xstd_sc(1)

    read(nulstat, '(A)') ligne
    write(*, '(A)') trim(ligne)

    do icodtyp = 1,9
      do jlev = 1,4
        read(nulstat, '(A)') ligne
        write(*, '(A)') trim(ligne)
      end do
      read(nulstat, *) (xstd_sf(icodtyp,jelm), jelm=1,surfaceObsTypeNumber)
      write(*, '(f6.2,2f6.1,f8.3)')  (xstd_sf(icodtyp,jelm), jelm=1,surfaceObsTypeNumber)
    end do

    !
    !     Read height assignment errors
    !     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !

    if(new_oer_sw) then

      do jlev = 1,5
        read(nulstat, '(A)') ligne
        write(*, '(A)') trim(ligne)
      end do

      read(nulstat, *) (LVLVALUE(jelm), jelm=1,9)
      write(*, '(9f6.1)')  (LVLVALUE(jelm), jelm=1,9)

      do jlev = 1,2
        read(nulstat, '(A)') ligne
        write(*, '(A)') trim(ligne)
      end do

      read(nulstat, '(i10)') n_sat_type
      write(*,'(i10)') n_sat_type
      do jlev = 1,n_sat_type
        read(nulstat, '(10A10)') (SAT_AMV(jlev,jelm), jelm=1,10)
        write(*, '(10A10)') (SAT_AMV(jlev,jelm), jelm=1,10)
      end do

      read(nulstat, '(A)') ligne
      write(*, '(A)') trim(ligne)

      tbl_m(:) = 0
      tbl_h(:) = 0
      tbl_t(:) = 0
      tbl_g(:) = 0
      read(nulstat, '(i10)') n_categorie
      write(*,'(i10)') n_categorie
      do jcat = 1,n_categorie
        read(nulstat, *) SAT_LIST(jcat),MET_LIST(jcat),HTM_LIST(jcat),TMG_LIST(jcat),NSW_LIST(jcat),(HGT_ERR(jcat,jelm), jelm=1,9)
        write(*, '(5A10,9f6.1)') SAT_LIST(jcat),MET_LIST(jcat),HTM_LIST(jcat),TMG_LIST(jcat),NSW_LIST(jcat),(HGT_ERR(jcat,jelm), jelm=1,9)
        if(trim(MET_LIST(jcat)) == 'ir')   tbl_m(jcat) = 1
        if(trim(MET_LIST(jcat)) == 'vis')  tbl_m(jcat) = 2
        if(trim(MET_LIST(jcat)) == 'wv')   tbl_m(jcat) = 3
        if(trim(HTM_LIST(jcat)) == 'ebbt') tbl_h(jcat) = 1
        if(trim(HTM_LIST(jcat)) == 'co2')  tbl_h(jcat) = 4
        if(trim(TMG_LIST(jcat)) == 'sea')  tbl_t(jcat) = 1
        if(trim(TMG_LIST(jcat)) == 'land') tbl_t(jcat) = 2
        if(trim(TMG_LIST(jcat)) == 'ice')  tbl_t(jcat) = 3
        if(trim(NSW_LIST(jcat)) == 'NH')   tbl_g(jcat) = 1
        if(trim(NSW_LIST(jcat)) == 'SH')   tbl_g(jcat) = 2
      end do

    end if

    write(*, '(A)') ' '

    close(unit = nulstat)
    ierr = fclos(nulstat)

  end subroutine oer_readObsErrorsCONV

  !--------------------------------------------------------------------------
  ! oer_readObsErrorsIce
  !--------------------------------------------------------------------------
  subroutine oer_readObsErrorsIce
    !
    ! :Purpose: read observation errors for sea ice concentration analysis
    !
    implicit none

    ! Locals:
    integer :: ierr, jlev, jelm, nulstat
    logical :: fileExists
    character(len=128) :: ligne
    character(len=15), parameter :: fileName = 'sea_ice_obs-err'
    ! Variables for the ASCAT backscatter anisotropy
    integer :: jcell_no, icell_no, imonth
    real :: tiePoint12, tiePoint13, tiePoint23

    ! CHECK THE EXISTENCE OF THE FILE WITH STATISTICS
    inquire(file = fileName, exist = fileExists)
    if (fileExists) then
      write(*,*) '--------------------------------------------------------'
      write(*,*) 'oer_readObsErrorsICE: reads observation errors in ',fileName
      write(*,*) '--------------------------------------------------------'
    else
      call rti_abort('oer_readObsErrorsICE: NO OBSERVATION STAT FILE FOUND!!')
    end if

    ! Read observation errors from file
    nulstat=0
    ierr=fnom(nulstat, fileName, 'SEQ', 0)
    if (ierr == 0) then
      write(*,*) 'oer_readObsErrorsICE: File = ./',fileName
      write(*,*) ' opened as unit file ',nulstat
      open(unit=nulstat, file=fileName, status='OLD')
    else
      call rti_abort('oer_readObsErrorsICE: COULD NOT OPEN FILE '//fileName//'!!!')
    end if

    if (mmpi_myid == 0) write(*, '(A)') ' '

    do jelm = 1, 9

      do jlev = 1, 3
        read(nulstat, '(A)') ligne
        if (mmpi_myid == 0) write(*, '(A)') trim(ligne)
      end do

      read(nulstat, *) xstd_sic(jelm)
      if (mmpi_myid == 0) write(*,*) xstd_sic(jelm)

      do jlev = 1, 2
        read(nulstat, '(A)') ligne
        if (mmpi_myid == 0) write(*, '(A)') trim(ligne)
      end do

    end do

    ! Read coefficients for ASCAT backscatter anisotropy
    do jlev = 1, 5
      read(nulstat, '(A)') ligne
      if (mmpi_myid == 0) write(*, '(A)') trim(ligne)
    end do

    do imonth = 1, 12
      do jlev = 1, 3
        read(nulstat, '(A)') ligne
        if (mmpi_myid == 0) write(*, '(A)') trim(ligne)
      end do
      do jcell_no = 1, ncells
         read(nulstat, *) icell_no, tiePoint12, tiePoint13, tiePoint23, &
                           oer_ascatAnisIce(jcell_no,imonth), oer_ascatAnisOpenWater(jcell_no,imonth), &
                           ascatAnisSigmaIce(jcell_no,imonth), ascatAnisSigmaOpenWater(jcell_no,imonth)
         if (mmpi_myid == 0) write(*,*) icell_no, tiePoint12, tiePoint13, tiePoint23, &
                           oer_ascatAnisIce(jcell_no,imonth), oer_ascatAnisOpenWater(jcell_no,imonth), &
                           ascatAnisSigmaIce(jcell_no,imonth), ascatAnisSigmaOpenWater(jcell_no,imonth)
      end do
    end do

    if (mmpi_myid == 0) write(*, '(A)') ' '

    close(unit = nulstat)
    ierr = fclos(nulstat)

  end subroutine oer_readObsErrorsIce

  !--------------------------------------------------------------------------
  ! oer_readObsErrorsOcean
  !--------------------------------------------------------------------------
  subroutine oer_readObsErrorsOcean
    !
    ! :Purpose: read observation errors for ocean state data
    !
    implicit none

    ! Locals:
    integer :: ierr, indexDataset
    namelist /namOceanObsErrors/ numberOceanDatasets, oceanDataParams

    if (utl_isNamelistPresent('namOceanObsErrors','./flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read (utl_flnml, nml = namOceanObsErrors, iostat = ierr)
      if (ierr /= 0) call rti_abort('oer_readObsErrorsOcean: Error reading namelist: namOceanObsErrors')
      if (mmpi_myid == 0) write(*,nml = namOceanObsErrors)
      call rti_tmg_stop(181)
      if (.not.utl_isMissing(numberOceanDatasets)) then
        call rti_abort('oer_readObsErrorsOcean: check namOceanObsErrors '// &
                       'namelist section: numberOceanDatasets should be removed')
      end if
      numberOceanDatasets = 0
      do indexDataset = 1, maxnumberOceanDatasets
        if (trim(oceanDataParams(indexDataset)%dataType)   == "" .and. &
            trim(oceanDataParams(indexDataset)%instrument) == "" .and. &
            trim(oceanDataParams(indexDataset)%sensor)     == "" .and. &
            trim(oceanDataParams(indexDataset)%sensorType) == "" .and. &
                 oceanDataParams(indexDataset)%bufrCode  == &
                 MPC_missingValue_INT .and. &
                 oceanDataParams(indexDataset)%codeType  == &
                 MPC_missingValue_INT .and. &
                 utl_isEqual(oceanDataParams(indexDataset)%dayError  , &
                             MPC_missingValue_R8) .and. &
                 utl_isEqual(oceanDataParams(indexDataset)%nightError, &
                             MPC_missingValue_R8)) exit
        numberOceanDatasets = numberOceanDatasets + 1
      end do
    else
       call rti_abort('oer_readObsErrorsOcean: '// &
                      'namOceanObsErrors is missing in the namelist.')
    end if

  end subroutine oer_readObsErrorsOcean

  !--------------------------------------------------------------------------
  ! oer_readObsErrorsHydro
  !--------------------------------------------------------------------------
  subroutine oer_readObsErrorsHydro
    implicit none

    ! Locals:
    integer                      :: ierr, nulstat
    logical                      :: fileExists
    character(len=15), parameter :: fileName = 'obserr_hydro'
    character(len=*) , parameter :: myName   = 'oer_readObsErrorsHydro'

    inquire(file = fileName, exist = fileExists)
    if (fileExists) then
      write(*,*) '--------------------------------------------------------'
      write(*,*) myName//': reads observation errors in ', fileName
      write(*,*) '--------------------------------------------------------'
    else
      call rti_abort(myName//': NO OBSERVATION STAT FILE FOUND!!')
    end if

    nulstat=0
    ierr=fnom(nulstat, fileName, 'SEQ', 0)
    if (ierr == 0) then
      write(*,*) myName//': File = ./',fileName
      write(*,*) myName//' opened as unit file ',nulstat
      open(unit=nulstat, file=fileName, status='OLD')
    else
      call rti_abort(myName//': COULD NOT OPEN FILE '//fileName//'!!!')
    end if

    read(nulstat, *)    xstd_hydro(1)
    write(*, '(f8.3)')  xstd_hydro(1)

    close(unit = nulstat)
    ierr = fclos(nulstat)

  end subroutine oer_readObsErrorsHydro

  !--------------------------------------------------------------------------
  ! oer_fillObsErrors
  !--------------------------------------------------------------------------
  subroutine oer_fillObsErrors(obsSpaceData)
    !
    ! :Purpose: fill observation errors in obsSpaceData
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData

    ! Locals:
    integer :: jn, JI, bodyIndex, headerIndex, bufrCode, iass, idata, idatend, codeType
    integer :: sensorIndex
    integer :: isat, channelNumber, iplatf, instr, iplatform, instrum
    integer :: ilev, nlev, idate, itime
    integer :: ielem, icodtyp, header_prev, indexDataset, indexSensor
    real(8) :: zlat, zlon, zlev, zval, zwb, zwt, obs_err_stddev, solarZenith
    real(8) :: obsValue, obsStdDevError, obsPPP, obsOER
    real(8) :: cldPredThresh1, cldPredThresh2, cldPredUsed
    real(8) :: errThresh1, errThresh2, sigmaObsErrUsed
    logical :: ifirst, surfTypeIsWater, unsupportedCodeType, unsupportedSensor
    character(len=2) :: cfam
    character(len=obs_stnidLength) :: cstnid

    write(*,'(10X, "***********************************")')
    write(*,'(10X, "oer_fillObsErrors: starting", /)')
    write(*,'(10X, "***********************************")')

    header_prev=-1

    ! SET STANDARD DEVIATION ERRORS FOR EACH DATA FAMILY
    HEADER: do headerIndex = 1, obs_numheader(obsSpaceData)

      idata    = obs_headElem_i(obsSpaceData, OBS_RLN, headerIndex)
      idatend  = obs_headElem_i(obsSpaceData, OBS_NLV, headerIndex) + idata - 1
      cfam     = obs_getFamily (obsSpaceData, headerIndex_opt=headerIndex)
      zlat     = obs_headElem_r(obsSpaceData, OBS_LAT, headerIndex)
      zlon     = obs_headElem_r(obsSpaceData, OBS_LON, headerIndex)
      codeType = obs_headElem_i(obsSpaceData, OBS_ITY, headerIndex)
      iplatf   = obs_headElem_i(obsSpaceData, OBS_SAT, headerIndex)
      instr    = obs_headElem_i(obsSpaceData, OBS_INS, headerIndex)
      cstnid   = obs_elem_c    (obsSpaceData, 'STID' , headerIndex)
      idate    = obs_headElem_i(obsSpaceData, OBS_DAT, headerIndex)
      itime    = obs_headElem_i(obsSpaceData, OBS_ETM, headerIndex)

      surfTypeIsWater = (tvs_ChangedStypValue(obsSpaceData,headerIndex) == surftype_sea)

      nlev = idatend - idata + 1

      BODY: do bodyIndex  = idata, idatend

        bufrCode = obs_bodyElem_i(obsSpaceData, OBS_VNM, bodyIndex)
        iass     = obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex)
        zval     = obs_bodyElem_r(obsSpaceData, OBS_VAR, bodyIndex)

        if (iass == obs_assimilated) then

          !***********************************************************************
          !                           TOVS DATA
          !***********************************************************************
          if (cfam == 'TO') then

            if (bufrCode == BUFR_NBT1 .or. &
                bufrCode == BUFR_NBT2 .or. &
                bufrCode == BUFR_NBT3) then

              channelNumber = NINT(obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndex))
              call tvs_mapSat(iplatf, iplatform, isat)
              call tvs_mapInstrum(instr, instrum)

              do sensorIndex = 1, tvs_nsensors
                if (iplatform ==  tvs_platforms(sensorIndex)  .and. &
                    isat      ==  tvs_satellites(sensorIndex) .and. &
                    instrum   == tvs_instruments(sensorIndex)) then

                  ! decide whether or not use the state dependent sigmaObsErrUsed for OBS_OER
                  if (tvs_mwAllskyAssim .and. &
                      useStateDepSigmaObs(channelNumber,sensorIndex) .and. &
                      surfTypeIsWater) then

                    ! set dummy value for OBS_OER in bgck mode
                    if (trim(obserrorMode) == 'bgck') then
                      sigmaObsErrUsed = 1.0d0
                    else
                      cldPredThresh1 = cldPredThresh(channelNumber,sensorIndex,1)
                      cldPredThresh2 = cldPredThresh(channelNumber,sensorIndex,2)
                      errThresh1 = errThreshAllsky(channelNumber,sensorIndex,1)
                      errThresh2 = errThreshAllsky(channelNumber,sensorIndex,2)

                      ! Compute cloudPredictor to use based on channel
                      cldPredUsed = computeCloudPredictor(obsSpaceData, bodyIndex)

                      ! Use cloud predictor to compute state-dependent obs error
                      sigmaObsErrUsed = calcStateDepObsErr(cldPredThresh1, cldPredThresh2, &
                                                           errThresh1, errThresh2, cldPredUsed)
                    end if
                  else
                    sigmaObsErrUsed = TOVERRST(channelNumber, sensorIndex)
                  end if
                  call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, sigmaObsErrUsed)

                  !   Utilization flag for AIRS,IASI and CrIS channels (bgck mode only)
                  if (trim(obserrorMode) == 'bgck' .or. useTovsUtil) then
                    if  (tovutil(channelNumber, sensorIndex) == 0) &
                      call flg_setFlag(obsSpaceData, bodyIndex, flg_08rejBlackL)
                  end if
                end if
              end do

            end if

          !***********************************************************************
          !                      RADIOSONDE DATA
          !***********************************************************************
          else if (cfam == 'UA') then

            zlev = obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndex)

            if ((bufrCode == BUFR_NEUS) .or. (bufrCode == BUFR_NEVS)) then
              sigmaObsErrUsed = xstd_sf(1,4)

            else if (bufrCode == BUFR_NETS) then
              sigmaObsErrUsed = xstd_sf(1,2)

            else if (bufrCode == BUFR_NESS) then
              sigmaObsErrUsed = xstd_sf(1,3)

            else if (bufrCode == BUFR_NEPS) then
              sigmaObsErrUsed = xstd_sf(1,1)

            else if (bufrCode == BUFR_NEPN) then
              sigmaObsErrUsed = xstd_sf(1,1)

            else
              if ((bufrCode == BUFR_NEUU) .or. (bufrCode == BUFR_NEVV)) then
                ielem = 4
              else if (bufrCode == BUFR_NETT) then
                ielem = 2
              else if (bufrCode == BUFR_NEES) then
                ielem = 3
              else if (bufrCode == BUFR_NEGZ) then
                ielem = 5
              end if

              if ((zlev * MPC_MBAR_PER_PA_R8) >= xstd_ua_ai_sw(1,1)) then
                sigmaObsErrUsed = xstd_ua_ai_sw(1, ielem)
              else if ((zlev * MPC_MBAR_PER_PA_R8) <= xstd_ua_ai_sw(19, 1)) then
                sigmaObsErrUsed = xstd_ua_ai_sw(19, ielem)
              else
                do jn = 1, 18
                  if ((zlev * MPC_MBAR_PER_PA_R8) >= xstd_ua_ai_sw(jn + 1, 1)) exit
                end do
                zwb = log((zlev * MPC_MBAR_PER_PA_R8) / xstd_ua_ai_sw(jn, 1)) / log(xstd_ua_ai_sw(jn + 1, 1) / xstd_ua_ai_sw(jn, 1))
                zwt = 1.0D0 - zwb
                sigmaObsErrUsed = zwt * xstd_ua_ai_sw(jn, ielem) + zwb * xstd_ua_ai_sw(jn + 1, ielem)
              end if

            end if

            call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, sigmaObsErrUsed)

          !***********************************************************************
          !                          AMV, AIREP, AMDAR DATA
          !***********************************************************************
          else if (cfam == 'AI' .or. cfam == 'SW') then

            zlev=obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndex)

            if (codeType == codtyp_get_codtyp('windsbufr')) then ! AMV

              if ((bufrCode == BUFR_NEUU) .or. (bufrCode == BUFR_NEVV)) ielem = 11

            else if (codeType == codtyp_get_codtyp('airep')) then ! AIREP
              if ((bufrCode == BUFR_NEUU) .or. (bufrCode == BUFR_NEVV)) then
                ielem = 7
              else if (bufrCode == BUFR_NETT) then
                ielem = 6
              end if

            else if (codeType == codtyp_get_codtyp('amdar') .or. &
                     codeType == codtyp_get_codtyp('acars') .or. &
                     codeType == codtyp_get_codtyp('ads')) then
              if (bufrCode == BUFR_NEUU .or. bufrCode == BUFR_NEVV) then
                ielem = 10
              else if (bufrCode == BUFR_NETT) then
                ielem = 8
              else if (bufrCode == BUFR_NEES) then
                ielem = 9
              end if
            end if

            if ((zlev * MPC_MBAR_PER_PA_R8) >= xstd_ua_ai_sw(1, 1)) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_ua_ai_sw(1, ielem))
            else if ((zlev * MPC_MBAR_PER_PA_R8) <= xstd_ua_ai_sw(19, 1)) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_ua_ai_sw(19, ielem))
            else
              do jn = 1, 18
                if ((zlev * MPC_MBAR_PER_PA_R8) >= xstd_ua_ai_sw(jn + 1, 1)) exit
              end do

              zwb = log((zlev * MPC_MBAR_PER_PA_R8) / xstd_ua_ai_sw(jn, 1)) / log(xstd_ua_ai_sw(jn + 1, 1) / xstd_ua_ai_sw(jn, 1))
              zwt = 1.0D0 - zwb

              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex,  &
                                  zwt * xstd_ua_ai_sw(jn, ielem) +  &
                                  zwb * xstd_ua_ai_sw(jn + 1, ielem))

            end if

          !***********************************************************************
          !                         SURFACE DATA
          !***********************************************************************
          else if (cfam == 'SF') then
            icodtyp = 1   ! Default values
            if (codeType == codtyp_get_codtyp('synopnonauto')) icodtyp = 2 ! SYNOP
            if (codeType == codtyp_get_codtyp('shipnonauto'))  icodtyp = 3 ! SHIP NON-AUTOMATIQUE
            if (codeType == codtyp_get_codtyp('synopmobil'))   icodtyp = 4 ! DRIBU
            if (codeType == codtyp_get_codtyp('drifter'))      icodtyp = 5 ! DRifTER
            if (codeType == codtyp_get_codtyp('synoppatrol'))  icodtyp = 6 ! STATION AUTOMATIQUE
            if (codeType == codtyp_get_codtyp('asynopauto'))   icodtyp = 7 ! ASYNOP
            if (codeType == codtyp_get_codtyp('ashipauto'))    icodtyp = 8 ! ASHIP
            if (bufrCode == BUFR_NEUU .or. bufrCode == BUFR_NEVV .or. &
                bufrCode == BUFR_NEGZ .or. bufrCode == BUFR_NETT .or. &
                bufrCode == BUFR_NEES) icodtyp = 9  ! Others
            if (bufrCode == BUFR_NEUS .or. bufrCode == BUFR_NEVS) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 4))
            else if (bufrCode == BUFR_NETS) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 2))
            else if (bufrCode == BUFR_NESS) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 3))
            else if (bufrCode == BUFR_NEPS) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 1))
            else if (bufrCode == BUFR_NEPN) then
              if (icodtyp == 2  .or. icodtyp == 7) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(1, 1))
              else
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 1))
              end if
            else if ((bufrCode == BUFR_NEUU) .or. (bufrCode == BUFR_NEVV))then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 4))
            else if (bufrCode == BUFR_NEGZ) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 1))
            else if (bufrCode == BUFR_NETT) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 2))
            else if (bufrCode == BUFR_NEES) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 3))
            else if (bufrCode == bufr_vis .or. bufrCode == bufr_logVis) then
              if (surfaceObsTypeNumber >= 5) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 5))
              else
                call rti_abort('oer_fillObsErrors: observation error missing for visibility')
              end if
            else if (bufrCode == bufr_gust) then
              if (surfaceObsTypeNumber >= 6) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(icodtyp, 6))
              else
                call rti_abort('oer_fillObsErrors: observation error missing for wind gust')
              end if
            else if (bufrCode == BUFR_NEFS) then ! SAR wind speed
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 2.0d0)
            end if

          !***********************************************************************
          !                             GPS RO DATA
          !***********************************************************************
          else if (cfam == 'RO') then
            ! Process only refractivity data (codtyp 169)
            if (codeType == codtyp_get_codtyp('ro')) then
              if (bufrCode == BUFR_NEPS) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 50.D0)
              end if
              if (bufrCode == BUFR_NETT) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 10.D0)
              end if
              if (bufrCode == BUFR_NERF) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 500.D0)
              end if
              if (bufrCode == BUFR_NEBD) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 0.08D0)
              end if
            end if

          !***********************************************************************
          !                   GB-GPS SFC MET DATA
          !***********************************************************************
          ! ERRORS ARE SET TO SYNO SFC OBS ERRORS FROM S/R SUCOVO
          ! AND WEIGHTED BY FACTOR YSFERRWGT FOR 3D-VAR FGAT OR 4D-VAR ASSIM.
          ! OF TIME-SERIES (YSFERRWGT = 1.0 FOR 3D THINNING)
          !
          else if (cfam == 'GP') then

            if (bufrCode == BUFR_NEPS) then ! Psfc Error (Pa)
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(2, 1))
            end if
            if (bufrCode == BUFR_NETS) then ! Tsfc Error (K)
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(2, 2))
            end if
            if (bufrCode == BUFR_NESS) then ! T-Td Error (K)
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sf(2, 3))
            end if
                ! ZTD Error (m) (value is formal error, real error set later in s/r setObsErrorsFlowDependentGP)
                ! If error is missing, set to dummy value (1 m).
            if (bufrCode == BUFR_NEZD) then
              if (obs_bodyElem_r(obsSpaceData, OBS_OER, bodyIndex) <=  0.0D0) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 1.0D0)
              end if
            end if

          !***********************************************************************
          !        SCATTEROMETER, WIND PROFILER DATA
          !***********************************************************************
          else if (cfam == 'SC') then

            call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sc(1))

          else if (cfam == 'PR') then

            zlev= obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndex) - obs_headElem_r(obsSpaceData, OBS_ALT, headerIndex)

            if (zlev  >=  6000.) then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_pr(2))
            else
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_pr(1))
            end if

          !***********************************************************************
          !        ALADIN HORIZONTAL LINE-OF-SIGHT WIND DATA
          !***********************************************************************
          else if (cfam == 'AL') then

            ! TEMPORARILY, hard-code the observation error of AL winds to 2 m/s
            call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 2.0d0)

          !***********************************************************************
          !               CONSTITUENT DATA (OZONE AND OTHER CHEMICALS)
          !***********************************************************************
          else if (cfam == 'CH') then

                !        Process only retrieved constituent data
                !        Also, exclude BUFR_SCALE_EXPONENT element as a data value!

            if (codeType == codtyp_get_codtyp('CHEMREMOTE') .or. codeType == codtyp_get_codtyp('CHEMINSITU')) then

              ifirst = headerIndex /= header_prev
              if (ifirst) then

                header_prev = headerIndex

                ! Subtract the number of occurences of code BUFR_SCALE_EXPONENT from number of levels
                do ji = 0, nlev - 1
                  if (obs_bodyElem_i(obsSpaceData, OBS_VNM, idata + ji) == BUFR_SCALE_EXPONENT) nlev = nlev-1
                end do
              end if

              zlev   = obs_bodyElem_r(obsSpaceData,OBS_PPP,bodyIndex)

              ilev = 0
              do ji = idata, bodyIndex
                if (obs_bodyElem_i(obsSpaceData, OBS_VNM, ji) /= BUFR_SCALE_EXPONENT) ilev = ilev+1
              end do

              obs_err_stddev = chm_get_obs_err_stddev(cstnid, nlev, bufrCode, &
                                 zlat, zlon, idate, itime, zval, zlev, ilev, ifirst)
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, obs_err_stddev)

            end if

          !***********************************************************************
          !               Ocean State
          !***********************************************************************
          else if (cfam == 'OS' .or. cfam == 'SH') then

            !---------------------------------------------------------------------
            ! Only valid ocean variables handled here:
            !
            !   22041 = ocean temperature profile
            !   22042 = SST
            !   22043 = salinity profile
            !   22044 = SLA
            !   22045 = ADT
            !---------------------------------------------------------------------
            if (bufrCode /= bufr_tprof .and. &
                bufrCode /= bufr_sprof .and. &
                bufrCode /= bufr_sst   .and. &
                bufrCode /= bufr_sla   .and. &
                bufrCode /= bufr_adt) cycle BODY

            !*********************************************************************
            ! SLA / ADT ALTIMETRY
            !
            ! SLA : varno = 22044, codeType = 221
            ! ADT : varno = 22045, codeType = 221
            !
            ! SLA and ADT therefore share the same altimetry codeType,
            ! but are distinguished by their different bufr codes (VARNOs).
            ! The error is selected using:
            !
            !       codeType + bufrCode + sensor
            !
            !*********************************************************************
            if (codeType == codtyp_get_codtyp('altimetry')) then

              unsupportedSensor = .true.

              altimetry_loop: do indexDataset = 1, numberOceanDatasets

                if (codeType  == oceanDataParams(indexDataset)%codeType .and. &
                    bufrCode  == oceanDataParams(indexDataset)%bufrCode .and. &
                    trim(cstnid) == trim(oceanDataParams(indexDataset)%sensor)) then

                  unsupportedSensor = .false.

                  ! Check that the requested varno is consistent with the altimetry codeType.
                  if (codeType == codtyp_get_codtyp('altimetry_sla') .and. &
                      bufrCode /= bufr_sla) then
                    call msg('oer_fillObsErrors', &
                             'ERROR: SLA code type matched with wrong '// &
                             'bufrCode: '//str(codeType)//' /'//str(bufrCode))
                    call rti_abort('oer_fillObsErrors: '// &
                                   'inconsistent SLA codeType/bufrCode')
                  end if

                  if (codeType == codtyp_get_codtyp('altimetry_adt') .and. &
                      bufrCode /= bufr_adt) then
                    call msg('oer_fillObsErrors', &
                             'ERROR: ADT code type matched with wrong '// &
                             'bufrCode: '//str(codeType)//' / '//str(bufrCode))
                    call rti_abort('oer_fillObsErrors: '// &
                                   'inconsistent ADT codeType/bufrCode')
                  end if

                  if (oceanDataParams(indexDataset)%dayError < 0.0) then
                    call msg('oer_fillObsErrors', &
                    'ERROR: negative altimetry error for varno '// &
                    str(bufrCode)//', codeType '//str(codeType)// &
                    ', sensor '// trim(cstnid))
                    call rti_abort('oer_fillObsErrors: '// &
                                   'invalid altimetry observation error')
                  end if

                  ! Altimetry has no day/night distinction.
                  call obs_bodySet_r(obsSpaceData, obs_oer, bodyIndex, &
                                     oceanDataParams(indexDataset)%dayError)
                  exit altimetry_loop

                end if

              end do altimetry_loop

              if (unsupportedSensor) then
                call msg('oer_fillObsErrors', &
                         'ERROR: unsupported altimetry: bufrCode: '// &
                         str(bufrCode)//', codeType: '//str(codeType)// &
                         ', sensor = '// trim(cstnid))
                call rti_abort('oer_fillObsErrors: ' // &
                               'unsupported altimetry sensor/codeType/bufrCode')
              end if

            !*********************************************************************
            ! IN-SITU OCEAN OBSERVATIONS
            !
            ! IMPORTANT:
            !
            ! codeType = 220 is shared by temperature and salinity.
            ! Therefore we MUST use bufrCode:
            !
            !   22041 -> temperature profile
            !   22043 -> salinity profile
            !
            ! The sensor/instrument information is also used so that, for example,
            ! Argo and Drifter errors can be specified independently.
            !*********************************************************************
            else if (codeType == codtyp_get_codtyp('drifter')      .or. &
                     codeType == codtyp_get_codtyp('shipnonauto')  .or. &
                     codeType == codtyp_get_codtyp('ashipauto')    .or. &
                     codeType == codtyp_get_codtyp('pseudosfc')    .or. &
                     codeType == codtyp_get_codtyp('oceanprofile')) then

              unsupportedCodeType = .true.

              insitu_loop: do indexDataset = 1, numberOceanDatasets

                if (codeType == oceanDataParams(indexDataset)%codeType .and. &
                    bufrCode == oceanDataParams(indexDataset)%bufrCode) then

                  unsupportedCodeType = .false.

                  ! Day/night distinction is not applicable to in-situ data.
                  if (oceanDataParams(indexDataset)%dayError < 0.0) then
                    call msg('oer_fillObsErrors', &
                             'ERROR: negative in-situ error: '// &
                             'varno: '// str(bufrCode)// &
                             ', codeType: '// str(codeType)// &
                             ', sensor: ' // trim(cstnid))
                    call rti_abort('oer_fillObsErrors: ' // &
                                   'invalid in-situ observation error')
                  end if

                  call obs_bodySet_r(obsSpaceData, obs_oer, bodyIndex, &
                                     oceanDataParams(indexDataset)%dayError)
                  exit insitu_loop
     
                end if
 
              end do insitu_loop

              if (unsupportedCodeType) then
                call msg('oer_fillObsErrors', &
                'ERROR: unsupported in-situ observation: '// &
                'varno: ' // str(bufrCode) // &
                ', codeType: ' // str(codeType) // &
                ', sensor: ' // trim(cstnid))
                call rti_abort('oer_fillObsErrors: ' // &
                               'unsupported in-situ observation')
              end if

            !*********************************************************************
            ! SATELLITE SST
            !
            ! varno    = 22042
            ! codeType = 88
            !
            ! Both dayError and nightError MUST be valid (> 0).
            ! The appropriate one is selected using solar zenith.
            !*********************************************************************
            else if (codeType == codtyp_get_codtyp('satob')) then

              if (bufrCode /= bufr_sst) then
                call msg('oer_fillObsErrors', &
                'ERROR: satellite SST codeType: '// &
                str(codtyp_get_codtyp('satob')) // &
                ' but bufr code: ' // str(bufrCode))
                call rti_abort('oer_fillObsErrors: '// &
                               'inconsistent satellite SST bufr code')
              end if

              solarZenith = obs_headElem_r(obsSpaceData, obs_sun, headerIndex)

              if (utl_isEqual(solarZenith, MPC_missingValue_R8)) then
                call msg('oer_fillObsErrors', &
                'ERROR: Solar zenith missing for satellite SST: ' // &
                trim(cstnid)// ', headerIndex: '// str(headerIndex)// &
                ', bodyIndex: '// str(bodyIndex))
                call rti_abort('oer_fillObsErrors: '// &
                               'Solar zenith value is missing!')
              end if

              unsupportedSensor = .true.

              sensor_loop: do indexSensor = 1, numberOceanDatasets

                if (codeType == oceanDataParams(indexSensor)%codeType .and. &
                    bufrCode == oceanDataParams(indexSensor)%bufrCode .and. &
                    trim(cstnid) == trim(oceanDataParams(indexSensor)%sensor)) then

                  unsupportedSensor = .false.

                  !---------------------------------------------------------------
                  ! Both day and night errors MUST be valid for satellite SST.
                  !---------------------------------------------------------------
                  if (oceanDataParams(indexSensor)%dayError   <= 0.0 .or. &
                      oceanDataParams(indexSensor)%nightError <= 0.0) then
                    call msg('oer_fillObsErrors', &
                    'ERROR: invalid satellite SST errors:' // &
                    'sensor    : ' // trim(cstnid)  // &
                    'varno     : ' // str(bufrCode) // &
                    'codeType  : ' // str(codeType) // &
                    'dayError  : ' // &
                    str(oceanDataParams(indexSensor)%dayError) // &
                    'nightError: ' // &
                    str(oceanDataParams(indexSensor)%nightError))
                    call rti_abort('oer_fillObsErrors: ' // &
                                   'both dayError and nightError ' // &
                                   'must be valid for satellite SST')
                  end if

                  !---------------------------------------------------------------
                  ! Select day/night error.
                  !---------------------------------------------------------------
                  if (solarZenith <= 90.0) then
                    call obs_bodySet_r(obsSpaceData, obs_oer, bodyIndex, &
                                       oceanDataParams(indexSensor)%dayError)
                  else
                    call obs_bodySet_r(obsSpaceData, obs_oer, bodyIndex, &
                                       oceanDataParams(indexSensor)%nightError)
                  end if
                  exit sensor_loop

                end if

              end do sensor_loop

              if (unsupportedSensor) then
                call msg('oer_fillObsErrors', &
                         'ERROR: unsupported satellite SST: ' // &
                         'bufrCode: ' // str(bufrCode) // &
                         ', codeType: ' // str(codeType)// &
                         ', sensor: ' // trim(cstnid))
                call rti_abort('oer_fillObsErrors: '// &
                               'unsupported satellite SST sensor')
              end if

            end if

          !***********************************************************************
          !               Sea Ice Concentration and Thickness
          !***********************************************************************
          else if (cfam == 'GL') then

            if (index(cstnid,'DMSP') == 1) then
              read(cstnid(5:6),'(i2.2)') isat
              if (isat <= 15) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(1))
              else if (isat >= 16 .and. isat <= 20) then
                call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(2))
              else
                call rti_abort('oer_fillObsErrors: UNKNOWN station id: '//cstnid)
              end if
            else if (cstnid == 'GCOM-W1' .or. cstnid == 'SAT-0142' .or. cstnid == 'GOSAT-GW') then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(3))
            else if (cstnid(1:6) == 'METOP-') then
              if (bufrCode == BUFR_ICEP) then
                 call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(4))
              else if (bufrCode == BUFR_ICES) then
                 ! This is backscatter anisotropy, obs-error will be set in oer_setErrBackScatAnisIce
                 ! because the need of background ice concentration.
                 ! For now just put a large positive value
                 call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 1000.0)
              else
                 call rti_abort('oer_fillObsErrors: UNKNOWN varno: '// trim(utl_str(bufrCode)) // 'station id: '//cstnid)
              end if
            else if (cstnid == 'noaa-19') then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(5))
            else if (cstnid == 'CIS_DAILY') then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(6))
            else if (cstnid == 'RS1_IMG') then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(7))
            else if (codeType ==  178) then ! lake ice
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(8))
            else if (cstnid == 'CIS_REGIONAL') then
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, xstd_sic(9))
            else if (index(cstnid,'RCM') == 1) then
              ! For RCM, obs-error comes from SQLite file
            else if (index(cstnid,'SMOS') == 1) then
              ! For SMOS, obs-error comes from SQLite file
            else if (index(cstnid,'SMAP') == 1) then
              ! For SMAP, obs-error comes from SQLite file
            else if (index(cstnid,'CryoSat') == 1) then
              ! For CryoSat, obs-error comes from SQLite file
            else if (index(cstnid,'ICESAT') == 1) then
              ! For ICESAT, obs-error comes from SQLite file
            else
              call rti_abort('oer_fillObsErrors: UNKNOWN station id: '//cstnid)
            end if

          !***********************************************************************
          !               Hydrology
          !***********************************************************************
          else if (cfam == 'HY') then

            if (obs_bodyElem_i(obsSpaceData, OBS_VNM, bodyIndex) /= bufr_riverFlow) cycle BODY

            if (codeType == 12) then ! pseudo-SYNOP
              obsValue = obs_bodyElem_r(obsSpaceData, OBS_VAR, bodyIndex)
              obsStdDevError = obsValue * xstd_hydro(1)
              call msg('oer_fillObsError', 'Hydro observation std dev error: '//str(bodyIndex)//', '//str(obsValue)//', '//str(xstd_hydro(1))//', '//str(obsStdDevError))
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, obsStdDevError)
            else
              call msg('oer_fillObsErrors', 'unsupported codeType for hydro data found in the observations: '//str(codeType))
              call rti_abort('oer_fillObsErrors: unsupported codeType')
            end if

          else if (cfam == 'RA') then

            if (bufrCode == BUFR_radarPrecip .or. bufrCode == BUFR_logRadarPrecip) then
              ! Temporary hardcoded value for log-transformed radar precipitation
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 1.0D0)
            else if (bufrCode == bufr_radvel) then
              ! Temporary hardcoded value for radar Doppler velocity
              call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, 1.0D0)
            else
              call msg('oer_fillObsErrors', 'varnum = '//str(bufrCode))
              call rti_abort('oer_fillObsErrors: unknown varnum for RA family')
            end if

          else

            call msg('oer_fillObsErrors', 'UNKNOWN DATA FAMILY:'//str(cfam))

          end if

          !***********************************************************************
          !              Check for case where error should have been set but was
          !              not. 3dvar will abort in this case.
          !***********************************************************************

          obsOER = obs_bodyElem_r(obsSpaceData,OBS_OER,bodyIndex)
          if (obsOER  <=  0.0D0) then

            call msg('oer_fillObsError', &
                     'PROBLEM OBSERR VARIANCE FAM = '//cfam)

            call msg('oer_fillObsError', &
                     'STNID = '//str(cstnid)//&
                     ', codeType = '//str(codeType)// &
                     ', LAT = '//str(zlat*MPC_DEGREES_PER_RADIAN_R8)// &
                     ', LON = '//str(zlon*MPC_DEGREES_PER_RADIAN_R8))

            obsPPP = obs_bodyElem_r(obsSpaceData,OBS_PPP,bodyIndex)
            call msg('oer_fillObsError', &
                     'ELEMENT = '//str(bufrCode)//&
                     ', LEVEL = '//str(obsPPP)//&
                     ', OBSERR = '//str(obsOER))

            call rti_abort('oer_fillObsErrors: PROBLEM OBSERR VARIANCE.')

          end if

        else

          call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, MPC_missingValue_R8)

        end if ! end of iass == obs_assimilated

      end do BODY

    end do HEADER

    write(*,'(10X,"Fill_obs_errors: Done")')
    write(*,'(10X,"---------------",/)')

  contains

    !--------------------------------------------------------------------------
    ! calcStateDepObsErr
    !--------------------------------------------------------------------------
    function calcStateDepObsErr(cldPredThresh1, cldPredThresh2, &
                                errThresh1, errThresh2, cldPredUsed) result(sigmaObsErrUsed)
      !
      ! :Purpose: Calculate state-dependent observation error.
      !
      implicit none

      ! Arguments:
      real(8), intent(in) :: cldPredThresh1 ! first cloud predictor threshold
      real(8), intent(in) :: cldPredThresh2 ! second cloud predictor threshold
      real(8), intent(in) :: errThresh1     ! sigmaO corresponding to first cloud predictor threshold
      real(8), intent(in) :: errThresh2     ! sigmaO corresponding to second cloud predictor threshold
      real(8), intent(in) :: cldPredUsed    ! cloud predictor for the obs
      ! Result:
      real(8) :: sigmaObsErrUsed            ! estimated sigmaO for the obs

      if (cldPredUsed <= cldPredThresh1) then
        sigmaObsErrUsed = errThresh1
      else if (cldPredUsed >  cldPredThresh1 .and. &
               cldPredUsed <= cldPredThresh2) then
        sigmaObsErrUsed = errThresh1 + &
                          (errThresh2 - errThresh1) / &
                          (cldPredThresh2 - cldPredThresh1) * &
                          (cldPredUsed - cldPredThresh1)
      else
        sigmaObsErrUsed = errThresh2
      end if

    end function calcStateDepObsErr

    !--------------------------------------------------------------------------
    ! computeCloudPredictor
    !--------------------------------------------------------------------------
    function computeCloudPredictor(obsSpaceData, bodyIndex) result(cldPredUsed)
      !
      ! :Purpose: Compute cloud predictor to use for state-dependent observation error.
      !
      implicit none

      ! Arguments:
      type(struct_obs), intent(in)  :: obsSpaceData ! observation-space data
      integer,          intent(in)  :: bodyIndex    ! body index of the observation
      ! Result:
      real(8) :: cldPredUsed ! cloud predictor. CLW/SI for all-sky temperature/humidity

      ! Locals:
      integer :: platformId, satelliteId, instrumId
      integer :: sensorIndex, headerIndex
      integer :: channelNumber, channelIndex
      real(8) :: clwObs, clwFG
      real(8) :: siObs, siFG
      real(4) :: cldPredUsed_r4
      logical :: chanIsAllskyTt, chanIsAllskyHu

      headerIndex = obs_bodyElem_i(obsSpaceData, OBS_HIND, bodyIndex)
      sensorIndex = tvs_lsensor(headerIndex)
      platformId = tvs_platforms(sensorIndex)
      satelliteId = tvs_satellites(sensorIndex)
      instrumId = tvs_instruments(sensorIndex)

      call oer_chanIsAllsky(obsSpaceData, bodyIndex, chanIsAllskyTt, chanIsAllskyHu)

      if (.not. (chanIsAllskyTt .or. chanIsAllskyHu)) then
        call rti_abort('computeCloudPredictor: channel is not TT nor HU allSky assimilation.')
      end if

      if (chanIsAllskyTt) then
        clwObs = obs_headElem_r(obsSpaceData, OBS_CLWO, headerIndex)
        clwFG  = obs_headElem_r(obsSpaceData, OBS_CLWB, headerIndex)
        cldPredUsed = 0.5D0 * (clwObs + clwFG)
        cldPredUsed_r4 = real(cldPredUsed)

        ! check to ensure CLW is retrieved and properly set
        if (cldPredUsed_r4 < real(minRetrievableClwValue) .or. &
            cldPredUsed_r4 > real(maxRetrievableClwValue)) then

          call tvs_getChannelNumIndexFromPPP(obsSpaceData, headerIndex, bodyIndex, &
                                             channelNumber, channelIndex)

          write(*,*) 'This observation should have been rejected ', &
                     'for all-sky temperature in background check!'
          write(*,*) 'computeCloudPredictor: platformId=', platformId, &
                     ', satelliteId=', satelliteId, ', instrumId=', instrumId
          write(*,*) 'computeCloudPredictor: clwObs=', clwObs, &
                    ', clwFG=', clwFG, ', channelNumber=', channelNumber
          call rti_abort('computeCloudPredictor: not usable to define obs error with CLW')
        end if

      else if (chanIsAllskyHu) then
        siObs = obs_headElem_r(obsSpaceData, OBS_SIO, headerIndex)
        siFG  = obs_headElem_r(obsSpaceData, OBS_SIB, headerIndex)
        cldPredUsed = 0.5D0 * (siObs + siFG)
        cldPredUsed_r4 = real(cldPredUsed)

        ! check to ensure SI is retrieved and properly set
        if (cldPredUsed_r4 < real(minRetrievableSiValue) .or. &
            cldPredUsed_r4 > real(maxRetrievableSiValue)) then

          call tvs_getChannelNumIndexFromPPP(obsSpaceData, headerIndex, bodyIndex, &
                                             channelNumber, channelIndex)

          write(*,*) 'This observation should have been rejected ', &
                     'for all-sky humidity in background check!'
          write(*,*) 'computeCloudPredictor: platformId=', platformId, &
                     ', satelliteId=', satelliteId, ', instrumId=', instrumId
          write(*,*) 'computeCloudPredictor: siObs=', siObs, &
                    ', siFG=', siFG, ', channelNumber=', channelNumber
          call rti_abort('computeCloudPredictor: not usable to define obs error with SI')
        end if
      end if

    end function computeCloudPredictor

  end subroutine oer_fillObsErrors

  !--------------------------------------------------------------------------
  ! oer_inflateErrAllsky
  !--------------------------------------------------------------------------
  subroutine oer_inflateErrAllsky(obsSpaceData, bodyIndex, ompOmaObsColumn, beSilent_opt)
    !
    ! :Purpose: Update OBS_OER with inflated state dependant observation error for all-sky
    !           temperature/humidity assimilation.
    !
    implicit none

    ! Arguments:
    type(struct_obs),  intent(inout) :: obsSpaceData    ! observation-space data
    integer,           intent(in)    :: bodyIndex       ! body index of the observation
    integer,           intent(in)    :: ompOmaObsColumn ! obsSpaceData OBS_OMP or OBS_OMA column
    logical, optional, intent(in)    :: beSilent_opt    ! prints extra info to listing if .true.

    ! Locals:
    integer :: headerIndex
    integer :: channelNumber, channelIndex
    integer :: sensorIndex, instrumId
    logical :: surfTypeIsWater
    real(8) :: clwObs
    real(8) :: clwFG
    real(8) :: siObs
    real(8) :: siFG
    real(8) :: deltaE1
    real(8) :: deltaE2
    real(8) :: ompValue
    real(8) :: sigmaObsBeforeInflation
    real(8) :: sigmaObsAfterInflation
    logical :: chanIsAllskyTt, chanIsAllskyHu
    logical :: beSilent

    if (present(beSilent_opt)) then
      beSilent = beSilent_opt
    else
      beSilent = .true.
    end if

    headerIndex = obs_bodyElem_i(obsSpaceData, OBS_HIND, bodyIndex)
    sensorIndex = tvs_lsensor(headerIndex)
    instrumId = tvs_instruments(sensorIndex)

    call tvs_getChannelNumIndexFromPPP(obsSpaceData, headerIndex, bodyIndex, &
                                       channelNumber, channelIndex)

    surfTypeIsWater = (tvs_ChangedStypValue(obsSpaceData,headerIndex) == surftype_sea)

    call oer_chanIsAllsky(obsSpaceData, bodyIndex, chanIsAllskyTt, chanIsAllskyHu)

    if (chanIsAllskyTt) then
      if (.not. surfTypeIsWater .or. &
          (.not. mwAllskyTtInflateByOmp .and. .not. mwAllskyTtInflateByClwDiff) .or. &
          .not. ifInstrumInflationErrAllskyTt(instrumId)) then
        return
      end if

      clwObs = obs_headElem_r(obsSpaceData, OBS_CLWO, headerIndex)
      clwFG  = obs_headElem_r(obsSpaceData, OBS_CLWB, headerIndex)

      sigmaObsBeforeInflation = obs_bodyElem_r(obsSpaceData, OBS_OER, bodyIndex)
      ompValue                = obs_bodyElem_r(obsSpaceData, ompOmaObsColumn, bodyIndex)

      if (.not. beSilent) then
        write(*,*) 'oer_inflateErrAllsky: chanIsAllskyTt', &
                          ', headerIndex=', headerIndex, &
                          ', sensorIndex=', sensorIndex, &
                          ', instrumId=', instrumId, &
                          ', chan_no=', channelNumber
        write(*,*) 'oer_inflateErrAllsky: clwObs=', clwObs, &
                          ', clwFG=', clwFG, ', OMP=', ompValue
      end if

      ! error inflation for cloud placement
      deltaE1 = 0.0D0
      if (mwAllskyTtInflateByOmp .and. &
          ((clwObs - clearCldPredThresh(channelNumber,sensorIndex)) * &
           (clwFG  - clearCldPredThresh(channelNumber,sensorIndex)) < 0) .and. &
          abs(clwObs - clwFG) >= 0.005) then
        deltaE1 = abs(ompValue)
      end if

      ! error inflation due to cloud liquid water difference
      deltaE2 = 0.0D0
      if (mwAllskyTtInflateByClwDiff) then
        deltaE2 = inflateErrAllskyTtCoeff(sensorIndex) * abs(clwObs - clwFG) * &
                  sigmaObsBeforeInflation
      end if
      deltaE2 = min(deltaE2,3.5D0 * sigmaObsBeforeInflation)

    else if (chanIsAllskyHu) then
      if (.not. surfTypeIsWater .or. &
          (.not. mwAllskyHuInflateByOmp .and. .not. mwAllskyHuInflateBySiDiff) .or. &
          .not. ifInstrumInflationErrAllskyHu(instrumId)) then
        return
      end if

      siObs = obs_headElem_r(obsSpaceData, OBS_SIO, headerIndex)
      siFG  = obs_headElem_r(obsSpaceData, OBS_SIB, headerIndex)

      sigmaObsBeforeInflation = obs_bodyElem_r(obsSpaceData, OBS_OER, bodyIndex)
      ompValue                = obs_bodyElem_r(obsSpaceData, ompOmaObsColumn, bodyIndex)

      if (.not. beSilent) then
        write(*,*) 'oer_inflateErrAllsky: chanIsAllskyHu', &
                          ', headerIndex=', headerIndex, &
                          ', sensorIndex=', sensorIndex, &
                          ', instrumId=', instrumId, &
                          ', chan_no=', channelNumber
        write(*,*) 'oer_inflateErrAllsky: siObs=', siObs, &
                          ', siFG=', siFG, ', OMP=', ompValue
      end if

      ! error inflation for cloud placement
      deltaE1 = 0.0D0
      if (mwAllskyHuInflateByOmp .and. &
          ((siObs - clearCldPredThresh(channelNumber,sensorIndex)) * &
           (siFG  - clearCldPredThresh(channelNumber,sensorIndex)) < 0) .and. &
          abs(siObs - siFG) >= 1.0) then
        deltaE1 = abs(ompValue)
      end if

      ! error inflation due to scattering-index difference
      deltaE2 = 0.0D0
      if (mwAllskyHuInflateBySiDiff) then
        deltaE2 = inflateErrAllskyHuCoeff(sensorIndex) * abs(siObs - siFG) * &
                  sigmaObsBeforeInflation
      end if
      deltaE2 = min(deltaE2,3.5D0 * sigmaObsBeforeInflation)

    else
      return
    end if

    sigmaObsAfterInflation = sqrt(sigmaObsBeforeInflation ** 2 + &
                             (deltaE1 + deltaE2) ** 2)

    if (.not. beSilent) then
      write(*,*) 'oer_inflateErrAllsky: deltaE1=', deltaE1, ', deltaE2=', deltaE2, &
                 ', sigmaObs=', sigmaObsBeforeInflation, ', sigmaObsInflated=', sigmaObsAfterInflation
    end if

    call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, sigmaObsAfterInflation)

  end subroutine oer_inflateErrAllsky

  !--------------------------------------------------------------------------
  ! ifInstrumInflationErrAllskyTt
  !--------------------------------------------------------------------------
  function ifInstrumInflationErrAllskyTt(instrumId) result(inflateErrAllsky)
    !
    ! :Purpose: if for a given instrument ID inflate error for all-sky TT.
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: instrumId     ! Rttov instrument ID
    ! Result:
    logical             :: inflateErrAllsky

    ! Locals:
    integer :: instrumentIndex

    inflateErrAllsky = .false.
    do instrumentIndex = 1, numInstrumInflateErrAllskyTt
      if (instrumId == instrumentIdsInflateErrAllskyTt(instrumentIndex)) then
        inflateErrAllsky = .true.
        exit
      end if
    end do

  end function ifInstrumInflationErrAllskyTt

  !--------------------------------------------------------------------------
  ! ifInstrumInflationErrAllskyHu
  !--------------------------------------------------------------------------
  function ifInstrumInflationErrAllskyHu(instrumId) result(inflateErrAllsky)
    !
    ! :Purpose: if for a given instrument ID inflate error for all-sky HU.
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: instrumId     ! Rttov instrument ID
    ! Result:
    logical             :: inflateErrAllsky

    ! Locals:
    integer :: instrumentIndex

    inflateErrAllsky = .false.
    do instrumentIndex = 1, numInstrumInflateErrAllskyHu
      if (instrumId == instrumentIdsInflateErrAllskyHu(instrumentIndex)) then
        inflateErrAllsky = .true.
        exit
      end if
    end do

  end function ifInstrumInflationErrAllskyHu

  !--------------------------------------------------------------------------
  ! oer_chanIsAllsky
  !--------------------------------------------------------------------------
  subroutine oer_chanIsAllsky(obsSpaceData, bodyIndex, chanIsAllskyTt, chanIsAllskyHu)
    !
    !:Purpose: Determine if the tovs instrument/channel combination is all-sky
    !          temperature/humidity.
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(in)  :: obsSpaceData   ! observation-space data
    integer,          intent(in)  :: bodyIndex      ! body index of the observation
    logical,          intent(out) :: chanIsAllskyTt ! .true. if channel is all-sky temperature
    logical,          intent(out) :: chanIsAllskyHu ! .true. if channel is all-sky humidity

    ! Locals:
    integer :: headerIndex
    integer :: channelNumber, channelIndex, codtyp
    integer :: sensorIndex, instrumId
    character(len=codtyp_name_length) :: instrumName

    headerIndex = obs_bodyElem_i(obsSpaceData, OBS_HIND, bodyIndex)
    codtyp = obs_headElem_i(obsSpaceData, OBS_ITY, headerIndex)
    sensorIndex = tvs_lsensor(headerIndex)
    instrumId = tvs_instruments(sensorIndex)

    call tvs_getChannelNumIndexFromPPP(obsSpaceData, headerIndex, bodyIndex, &
                                       channelNumber, channelIndex)

    chanIsAllskyTt = .false.
    chanIsAllskyHu = .false.
    if (.not. tvs_mwAllskyAssim .or. &
        .not. oer_useStateDepSigmaObs(channelNumber,sensorIndex)) return

    instrumName = codtyp_get_name(codtyp)

    if (tvs_isInstrumAllskyTtAssim(instrumId)) then
      if (trim(instrumName) == 'atms') then
        chanIsAllskyTt = (channelNumber <= 16)
      else
        chanIsAllskyTt = .true.
      end if
    end if

    if (tvs_isInstrumAllskyHuAssim(instrumId)) then
      if (trim(instrumName) == 'atms') then
        chanIsAllskyHu = (channelNumber >= 17)
      else
        chanIsAllskyHu = .true.
      end if
    end if

    if (chanIsAllskyTt .and. chanIsAllskyHu) call rti_abort('oer_chanIsAllsky: channel can not be both all-sky TT and HU')

  end subroutine oer_chanIsAllsky

  !--------------------------------------------------------------------------
  ! oer_setObsErrorsFlowDependent
  !--------------------------------------------------------------------------
  subroutine oer_setObsErrorsFlowDependent(obsSpaceData, columnTrlOnTrlLev, &
                                           obsOMPcolumn, beSilent, &
                                           setErrSatWind, setErrSeaIce, &
                                           setErrGpsgb, analysisMode)
    !
    ! :Purpose: Set the flow-dependent (or situation-dependent) observation
    !           errors of all observation families. It must be called once
    !           the innovations have been computed in obsOMPcolumn, except
    !           for GB-GPS ZTD whose errors do not depend on the innovations
    !           and must be set before calling oop_gpsgb_nl.
    !
    implicit none

    ! Arguments:
    type(struct_obs)       , intent(inout) :: obsSpaceData      ! observation-space data
    type(struct_columnData), intent(in)    :: columnTrlOnTrlLev ! trial columns on trial levels
    integer                , intent(in)    :: obsOMPcolumn      ! column where innovations are stored
    logical                , intent(in)    :: beSilent          ! if .true., reduce the output in the listing
    logical                , intent(in)    :: setErrSatWind     ! set errors of satellite winds (AMVs)
    logical                , intent(in)    :: setErrSeaIce      ! set errors of ASCAT backscatter anisotropy
    logical                , intent(in)    :: setErrGpsgb       ! set errors of GB-GPS ZTD
    logical                , intent(in)    :: analysisMode      ! analysis (.true.) or background check (.false.)

    ! Satellite winds (AMVs)
    if (setErrSatWind) then
      call setObsErrorsFlowDependentSW(columnTrlOnTrlLev, obsSpaceData)
    else
      call msg('oer_setObsErrorsFlowDependent', 'skip SW', &
               verb_opt = 3, mpiAll_opt = .false.)
    end if

    ! Sea ice: ASCAT backscatter anisotropy
    if (setErrSeaIce) then
      call oer_setErrBackScatAnisIce(obsSpaceData, beSilent, &
                                     columnTrlOnTrlLev_opt = columnTrlOnTrlLev)
    else
      call msg('oer_setObsErrorsFlowDependent', 'skip GL', &
               verb_opt = 3, mpiAll_opt = .false.)
    end if

    ! GPS ground-based zenith delay
    if (obs_famExist(obsSpaceData, 'GP', localMPI_opt = .true.)) then
      if (setErrGpsgb) then
        call setObsErrorsFlowDependentGP(columnTrlOnTrlLev, obsSpaceData, &
                                         beSilent, analysisMode)
      else
        call msg('oer_setObsErrorsFlowDependent', 'skip GP', &
                 verb_opt = 3, mpiAll_opt = .false.)
      end if
    end if

    ! Radiosondes (dropsondes)
    if (analysisMode) then
      if (obs_famExist(obsSpaceData, 'UA') .and. &
          (dropSondeWindDynamic  /= 'none' .or. &
           dropSondePsurfDynamic /= 'none')) then
        call setObsErrorsFlowDependentUA(obsSpaceData, obsOMPcolumn)
      end if
    end if

  end subroutine oer_setObsErrorsFlowDependent

  !--------------------------------------------------------------------------
  ! setObsErrorsFlowDependentUA
  !--------------------------------------------------------------------------
  subroutine setObsErrorsFlowDependentUA(obsSpaceData, obsOMPcolumn)
    !
    ! :Purpose: set flow-dependent observation errors for conventional data
    !
    type(struct_obs), intent(inout) :: obsSpaceData ! observation-space data
    integer, intent(in)             :: obsOMPcolumn ! column where innovations are stored

    if (dropSondeWindDynamic /= 'none') then
      call readHBHTFromObsFileForUA(obsSpaceData, 'winds', 'ua')
      call readHBHTFromObsFileForUA(obsSpaceData, 'winds', 'sf')
      call setDynamicObsErrors(obsSpaceData, obsOMPcolumn, 'winds')
    end if
    if (dropSondePsurfDynamic /= 'none') then
      call readHBHTFromObsFileForUA(obsSpaceData, 'psurf', 'sf')
      call setDynamicObsErrors(obsSpaceData, obsOMPcolumn, 'psurf')
    end if

  end subroutine setObsErrorsFlowDependentUA

  !--------------------------------------------------------------------------
  ! readHBHTFromObsFileForUA
  !--------------------------------------------------------------------------
  subroutine readHBHTFromObsFileForUA(obsSpaceData, obsType, obsLevel)
    !
    ! :Purpose: Read HBHT from the UA obsFiles so as to use
    !           the values computed during background check
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData ! observation-space data
    character(len=*), intent(in) :: obsType         ! observation type: 'winds' or 'psurf'
    character(len=*), intent(in) :: obsLevel        ! report level: 'ua' (upper-air) or 'sf' (surface)

    ! Locals:
    character(len=1060) :: filename
    type(BURP_FILE)  :: fileIn
    type(BURP_BLOCK) :: blkobs
    type(BURP_RPT)   :: report
    character(len=9) :: stnid
    real(4), allocatable :: fge(:), fge2(:)
    real(4), allocatable :: obsVal(:), obsVal2(:)
    integer(kind=int_def) :: error, ref_rpt
    integer  :: numLevels, numReports, numReportsWithObs, obsCount, obsValidCount
    integer  :: levelIndex, reportIndex, obsFgeIndex, obsValIndex
    integer  :: varIndex, varIndex2, headerIndex, bodyIndex, blockIndex
    integer  :: btyp_fge, btyp_obsval, bfam_fge, bfam_obsval
    integer  :: bodyIndexBeg, bodyIndexEnd
    integer  :: varType, varType2
    logical  :: fileFound, doUpperAir, winds

    !
    !- Setup
    !
    select case (obsLevel)
    case('ua')
      doUpperAir= .true.
      btyp_fge    = 9327
      bfam_fge    =   10
      btyp_obsval = 9312
      bfam_obsval =    0
    case('sf')
      doUpperAir= .false.
      btyp_fge    =  111
      bfam_fge    =   10
      btyp_obsval =   98
      bfam_obsval =    0
    case default
      call rti_abort('readHBHTFromObsFileForUA: Invalid obsLevel '//obsLevel)
    end select

    select case (obsType)
    case('winds')
      winds=.true.
      if (doUpperAir) then
        varType  = bufr_neuu
        varType2 = bufr_nevv
      else
        varType  = bufr_neus
        varType2 = bufr_nevs
      end if
    case('psurf')
      winds=.false.
      varType = bufr_neps
    case default
      call rti_abort('readHBHTFromObsFileForUA: Invalid obsType '//obsType)
    end select

    filename = obsf_getFileName('UA',fileFound)
    if (fileFound) then
      write(*,*) 'readHBHTFromObsFileForUA: reading FGE (HBHT) from the file: ', trim(filename)
      write(*,*) '                          for '//trim(obsType)//' and '//trim(obsLevel)
    else
      write(*,*) 'readHBHTFromObsFileForUA: no obsfile with UA family, returning'
      return
    end if

    call burp_init(report)
    call burp_init(blkobs)
    call burp_init(fileIn)
    call burp_new(fileIn, FILENAME=filename, MODE=FILE_ACC_READ, IOSTAT=error)

    !
    !- Process UA file
    !
    call burp_get_property(fileIn, NRPTS=numReports, FILENAME=filename, IOSTAT=error)
    ref_rpt  = 0
    obsCount = 0

    !- Scan reports
    numReportsWithObs = 0
    do reportIndex = 1, numReports
      ref_rpt = burp_find_report(fileIn, REPORT=report, SEARCH_FROM=ref_rpt, IOSTAT=error)

      call burp_get_Property(report, STNID=stnid)
      if (stnid(1:2)==">>") cycle

      blockIndex = 0
      blockIndex = burp_find_block(report, block=blkobs, search_from=blockIndex, btyp=btyp_fge, bfam=bfam_fge, convert=.false., iostat=error)
      if (blockIndex == -1) cycle ! missing block

      call burp_get_property(blkobs, NVAL=numLevels, IOSTAT=error)
      obsCount = obsCount + numLevels
      numReportsWithObs = numReportsWithObs + 1
    end do

    write(*,*) 'readHBHTFromObsFileForUA: numReportsWithObs, obsCount  = ',numReportsWithObs, obsCount
    if (obsCount == 0) then
      write(*,*) 'readHBHTFromObsFileForUA: no obs found in file, returning'
      return
    end if

    !- Read obsValue from file
    allocate(obsVal(obsCount))
    if (winds) then
      allocate(obsVal2(obsCount))
    end if

    ref_rpt  = 0
    obsValIndex = 0

    obsval_records_in: do
      ref_rpt = burp_find_report(fileIn, REPORT=report, SEARCH_FROM=ref_rpt, IOSTAT=error)
      if (ref_rpt <0) exit

      call burp_get_property(report, STNID=stnid, IOSTAT=error)
      if (stnid(1:2) == ">>") cycle obsval_records_in

      blockIndex = 0
      blockIndex = burp_find_block(report, block=blkobs, search_from=blockIndex, btyp=btyp_obsval, bfam=bfam_obsval, convert=.true., iostat=error)
      if (blockIndex == -1) cycle ! missing block

      call BURP_Get_Property(blkobs, NVAL=numLevels, IOSTAT=error)

      varIndex = burp_find_element(blkobs, ELEMENT=varType, IOSTAT=error)
      if (varIndex == -1) then
        write(*,*) 'readHBHTFromObsFileForUA: Element not found, ABORT!', varIndex, varType
        call rti_abort('readHBHTFromObsFileForUA')
      end if
      if (winds) then
        varIndex2 = burp_find_element(blkobs, ELEMENT=varType2, IOSTAT=error)
        if (varIndex2 == -1) then
          write(*,*) 'readHBHTFromObsFileForUA: SECOND element not found, ABORT!', varIndex2, varType2
          call rti_abort('readHBHTFromObsFileForUA')
        end if
      end if

      do levelIndex = 1, numLevels
        obsValIndex = obsValIndex + 1
        if (obsValIndex > obsCount) call rti_abort('readHBHTFromObsFileForUA: Something went wrong when reading obs file')
        obsVal(obsValIndex) = BURP_Get_Rval(blkobs, NELE_IND=varIndex, NVAL_IND=levelIndex, NT_IND=1, IOSTAT=error)
        if (winds) then
          obsVal2(obsValIndex) = BURP_Get_Rval(blkobs, NELE_IND=varIndex2, NVAL_IND=levelIndex, NT_IND=1, IOSTAT=error)
        end if
      end do

    end do obsval_records_in
    if (obsValIndex /= obsCount) then
      write(*,*) 'Number of obs, FGE vs obsVal ', obsCount, obsValIndex
      call rti_abort('readHBHTFromObsFileForUA: number of obs value in file is not consistent with the number of fge values')
    end if

    !- Read HBHT from file
    allocate(fge(obsCount))
    fge(:) = MPC_missingValue_R4
    if (winds) then
      allocate(fge2(obsCount))
      fge2(:) = MPC_missingValue_R4
    end if

    ref_rpt  = 0
    obsFgeIndex = 0
    obsValIndex = 0

    records_in: do
      ref_rpt = burp_find_report(fileIn, REPORT=report, SEARCH_FROM=ref_rpt, IOSTAT=error)
      if (ref_rpt <0) exit

      call burp_get_property(report, STNID=stnid, IOSTAT=error)
      if (stnid(1:2) == ">>") cycle records_in

      blockIndex = 0
      blockIndex = burp_find_block(report, block=blkobs, search_from=blockIndex, btyp=btyp_fge, bfam=bfam_fge, convert=.true., iostat=error)
      if (blockIndex == -1) cycle ! missing block

      call BURP_Get_Property(blkobs, NVAL=numLevels, IOSTAT=error)

      varIndex = burp_find_element(blkobs, ELEMENT=varType, IOSTAT=error)
      if (varIndex == -1) then
        write(*,*) 'readHBHTFromObsFileForUA: Element not found, ABORT!', varIndex, varType
        call rti_abort('readHBHTFromObsFileForUA')
      end if
      if (winds) then
        varIndex2 = burp_find_element(blkobs, ELEMENT=varType2, IOSTAT=error)
        if (varIndex2 == -1) then
          write(*,*) 'readHBHTFromObsFileForUA: SECOND element not found, ABORT!', varIndex2, varType2
          call rti_abort('readHBHTFromObsFileForUA')
        end if
      end if

      do levelIndex = 1, numLevels
        obsValIndex = obsValIndex + 1
        if (utl_isMissing(obsVal(obsValIndex))) cycle ! skip missing values
        if (winds) then
          if (utl_isMissing(obsVal(obsValIndex))) cycle ! skip missing values
        end if
        obsFgeIndex = obsFgeIndex + 1
        if (obsFgeIndex > obsCount) call rti_abort('readHBHTFromObsFileForUA: Something went wrong when reading obs file')
        fge(obsFgeIndex) = BURP_Get_Rval(blkobs, NELE_IND=varIndex, NVAL_IND=levelIndex, NT_IND=1, IOSTAT=error)
        if (winds) then
          fge2(obsFgeIndex) = BURP_Get_Rval(blkobs, NELE_IND=varIndex2, NVAL_IND=levelIndex, NT_IND=1, IOSTAT=error)
        end if
      end do

    end do records_in
    obsValidCount = obsFgeIndex
    write(*,*) 'readHBHTFromObsFileForUA: number of valid obs', obsValidCount

    !
    !- Fill obsSpaceData with HBHT
    !
    obsFgeIndex = 0
    HEADER: do headerIndex = 1, obs_numheader(obsSpaceData)
      if (obs_getFamily(obsSpaceData,headerIndex_opt=headerIndex) /= 'UA') cycle HEADER
      bodyIndexBeg = obs_headElem_i(obsSpaceData,OBS_RLN,headerIndex)
      bodyIndexEnd = obs_headElem_i(obsSpaceData,OBS_NLV,headerIndex) + bodyIndexBeg - 1
      !write(*,*) 'OBS_HPHT-1 Header', headerIndex, obs_elem_c(obsSpaceData,'STID',headerIndex), obs_headElem_i(obsSpaceData,OBS_NLV,headerIndex)
      do bodyIndex = bodyIndexBeg, bodyIndexEnd
        !write(*,*) '          Body ', obs_bodyElem_i(obsSpaceData,OBS_VNM,bodyIndex)
        if (obs_bodyElem_i(obsSpaceData,OBS_VNM,bodyIndex) == varType) then
          obsFgeIndex = obsFgeIndex + 1
          if (obsFgeIndex > obsCount) call rti_abort('readHBHTFromObsFileForUA: Something went wrong when filling obsSpaceData')
          !write(*,*) '              u-wind Body', obsFgeIndex, headerIndex, bodyIndex, fge(obsFgeIndex)
          write(*,*) 'OBS_HPHT-1 ', obsFgeIndex, headerIndex, bodyIndex, fge(obsFgeIndex)
          call obs_bodySet_r(obsSpaceData,OBS_HPHT,bodyIndex,fge(obsFgeIndex))
        end if
      end do
    end do HEADER
    if (obsFgeIndex /= obsValidCount) then
      write(*,*) 'Nobs File vs ObsSpaceData ', obsValidCount, obsFgeIndex
      call rti_abort('readHBHTFromObsFileForUA: number of valid obs in file and obsSpacaData differs')
    end if
    deallocate (fge)

    if (winds) then
      obsFgeIndex = 0
      HEADER_2: do headerIndex = 1, obs_numheader(obsSpaceData)
        if (obs_getFamily(obsSpaceData,headerIndex_opt=headerIndex) /= 'UA') cycle HEADER_2
        bodyIndexBeg = obs_headElem_i(obsSpaceData,OBS_RLN,headerIndex)
        bodyIndexEnd = obs_headElem_i(obsSpaceData,OBS_NLV,headerIndex) + bodyIndexBeg - 1
        do bodyIndex = bodyIndexBeg, bodyIndexEnd
          if (obs_bodyElem_i(obsSpaceData,OBS_VNM,bodyIndex) == varType2) then
            obsFgeIndex = obsFgeIndex + 1
            if (obsFgeIndex > obsCount) call rti_abort('readHBHTFromObsFileForUA: (2) Something went wrong when filling obsSpaceData')
            write(*,*) 'OBS_HPHT-2 ', obsFgeIndex, headerIndex, bodyIndex, fge2(obsFgeIndex)
            call obs_bodySet_r(obsSpaceData,OBS_HPHT,bodyIndex,fge2(obsFgeIndex))
          end if
        end do
      end do HEADER_2
      if (obsFgeIndex /= obsValidCount) then
        write(*,*) '(2) Nobs File vs ObsSpaceData ', obsValidCount, obsFgeIndex
        call rti_abort('readHBHTFromObsFileForUA: (2) number of valid obs in file and obsSpacaData differs')
      end if
      deallocate (fge2)
    end if

    !
    !- Clean-up
    !
    call burp_free(report)
    call burp_free(blkobs)
    call burp_free(fileIn)

  end subroutine readHBHTFromObsFileForUA

  !--------------------------------------------------------------------------
  ! setDynamicObsErrors
  !--------------------------------------------------------------------------
  subroutine setDynamicObsErrors(obsSpaceData, obsOMPcolumn, obsType)
    !
    ! :Purpose: Set observation errors based on omp, sigmaO and sigmaP
    !
    type(struct_obs), intent(inout) :: obsSpaceData ! observation-space data
    integer, intent(in)             :: obsOMPcolumn ! column where innovations are stored
    character(len=*), intent(in)    :: obsType      ! observation type: 'winds' or 'psurf'

    ! Locals
    integer :: headerIndex, bodyIndex, bodyIndexStart, bodyIndexEnd
    integer :: bodyIndex1, bodyIndex2, bodyIndexUU, bodyIndexVV
    integer :: codeType, varType, assimFlag, nVar
    integer :: varType1, varType2
    integer, allocatable :: varTypeList(:)
    real(8) :: omp, fge, sigmaObsStatic, sigmaObsDynamic, slope, transitionFactor
    real(8) :: sigmaObsUU, sigmaObsVV, sigmaObsUV
    real(8) :: obsLevUU, obsLev2
    character(len=12) :: dynamicApproach

    !
    !- Settings
    !
    select case (obsType)
    case('winds')
      nVar=4
      allocate(varTypeList(nVar))
      varTypeList=(/bufr_neuu,bufr_nevv,bufr_neus,bufr_nevs/)
      dynamicApproach = dropSondeWindDynamic
      transitionFactor = dropSondeWindTransitionFactor
      slope = dropSondeWindSlope
    case('psurf')
      nVar=1
      allocate(varTypeList(nVar))
      varTypeList=(/bufr_neps/)
      dynamicApproach = dropSondePsurfDynamic
      transitionFactor = dropSondePsurfTransitionFactor
      slope = dropSondePsurfSlope
    case default
      call rti_abort('setDynamicObsErrors: Invalid obsType '//obsType)
    end select

    !
    !- Adjust observation errors if needed
    !
    HEADER: do headerIndex = 1, obs_numheader(obsSpaceData)

      codeType = obs_headElem_i(obsSpaceData, OBS_ITY, headerIndex)
      if (codeType /= 37) cycle

      bodyIndexStart = obs_headElem_i(obsSpaceData, OBS_RLN, headerIndex)
      bodyIndexEnd   = obs_headElem_i(obsSpaceData, OBS_NLV, headerIndex) + bodyIndexStart - 1

      BODY: do bodyIndex  = bodyIndexStart, bodyIndexEnd

        assimFlag = obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex)
        if (assimFlag /= obs_assimilated) cycle

        varType = obs_bodyElem_i(obsSpaceData, OBS_VNM, bodyIndex)
        if (any(varTypeList == varType)) then
          omp             = obs_bodyElem_r(obsSpaceData, obsOMPcolumn, bodyIndex)
          fge             = obs_bodyElem_r(obsSpaceData, OBS_HPHT, bodyIndex)
          sigmaObsStatic  = obs_bodyElem_r(obsSpaceData, OBS_OER , bodyIndex)
          sigmaObsDynamic = calcDynamicObsErr(omp, sigmaObsStatic, fge, dynamicApproach, transitionFactor, slope)
          if (sigmaObsDynamic /= sigmaObsStatic) then
            call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, sigmaObsDynamic)
          end if
        end if

      end do BODY
    end do HEADER

    !
    !- Enforce same errors for u and v components
    !
    if (trim(obsType) == 'winds' .and. dropSondeWindSameUVerror) then
      HEADER_UV: do headerIndex = 1, obs_numheader(obsSpaceData)

        codeType = obs_headElem_i(obsSpaceData, OBS_ITY, headerIndex)
        if (codeType /= 37) cycle

        bodyIndexStart = obs_headElem_i(obsSpaceData, OBS_RLN, headerIndex)
        bodyIndexEnd   = obs_headElem_i(obsSpaceData, OBS_NLV, headerIndex) + bodyIndexStart - 1

        BODY_1: do bodyIndex1  = bodyIndexStart, bodyIndexEnd
          assimFlag = obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex1)
          if (assimFlag /= obs_assimilated) cycle

          varType1 = obs_bodyElem_i(obsSpaceData, OBS_VNM, bodyIndex1)
          if (varType1 == bufr_neuu .or. varType1 == bufr_neus) then
            bodyIndexUU = bodyIndex1
            obsLevUU = obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndexUU)

            bodyIndexVV = -1
            BODY_2: do bodyIndex2  = bodyIndexStart, bodyIndexEnd
              varType2 = obs_bodyElem_i(obsSpaceData, OBS_VNM, bodyIndex2)
              obsLev2 = obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndex2)
              if ( (varType2 == bufr_nevv .or. varType2 == bufr_nevs) .and. &
                   obsLev2 == obsLevUU) then
                bodyIndexVV = bodyIndex2
                exit BODY_2
              end if
            end do BODY_2

            if (bodyIndexVV == -1) then
              write(*,*) headerIndex, bodyIndexUU, varType1, obsLevUU
              call rti_abort('setDynamicObsErrors: no v-wind found for u-wind')
            end if
            if (varType1 == bufr_neuu .and. varType2 == bufr_nevs ) then
              write(*,*) headerIndex, bodyIndexUU, varType1, obsLevUU, varType2, obsLev2
              call rti_abort('setDynamicObsErrors: VV-sf should not be associated with UU-ua')
            end if
            if (varType1 == bufr_neus .and. varType2 == bufr_nevv ) then
              write(*,*) headerIndex, bodyIndexUU, varType1, obsLevUU, varType2, obsLev2
              call rti_abort('setDynamicObsErrors: VV-ua should not be associated with UU-sf')
            end if

            sigmaObsUU = obs_bodyElem_r(obsSpaceData, OBS_OER, bodyIndexUU)
            sigmaObsVV = obs_bodyElem_r(obsSpaceData, OBS_OER, bodyIndexVV)
            sigmaObsUV = max(sigmaObsUU,sigmaObsVV)
            call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndexUU, sigmaObsUV)
            call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndexVV, sigmaObsUV)

          end if ! u-wind

        end do BODY_1
      end do HEADER_UV
    end if ! same errors for u and v components

  end subroutine setDynamicObsErrors

  !--------------------------------------------------------------------------
  ! calcDynamicObsErr
  !--------------------------------------------------------------------------
  function calcDynamicObsErr(omp, sigmaObsErrStatic, fge, formulation, &
                             transitionFactor, slope) result(sigmaObsErrDynamic)
    !
    ! :Purpose: Calculate observation error based on omp, sigmaO and sigmaP
    !           Inspired by Bonavita et al. (2017; ECMWF tech memo)
    !
    implicit none

    ! Arguments:
    real(8), intent(in) :: omp                  ! y - Hx
    real(8), intent(in) :: sigmaObsErrStatic    ! static/default observation error std dev
    real(8), intent(in) :: fge                  ! HBHT
    character(len=*), intent(in) :: formulation ! adjusted observation error formulation
    real(8), intent(in) :: transitionFactor     ! factor applied to the transition point
    real(8), intent(in) :: slope                ! slope controlling the error adjustment in the linear approach
    ! Result:
    real(8) ::  sigmaObsErrDynamic              ! adjusted observation error std dev

    ! Locals
    real(8)            :: transitionPoint
    real(pre_obsReal)  :: missingValue

    missingValue = real(MPC_missingValue_R8,pre_obsReal)

    if (sigmaObsErrStatic <= 0) then
      write(*,*) 'calcDynamicObsErr: sigmaObsErrStatic <= 0 ', sigmaObsErrStatic
      call rti_abort ('calcDynamicObsErr')
    end if
    if (fge <= 0) then
      write(*,*) 'calcDynamicObsErr: fge <= 0 ', fge
      call rti_abort ('calcDynamicObsErr')
    end if
    if (omp == missingValue) then
      write(*,*) 'calcDynamicObsErr: omp is missing ', omp
      call rti_abort ('calcDynamicObsErr')
    end if
    if (slope < 0) then
      write(*,*) 'calcDynamicObsErr: slope is negative ', slope
      call rti_abort ('calcDynamicObsErr')
    end if
    if (transitionFactor < 1.d0) then
      write(*,*) 'calcDynamicObsErr: transitionFactor is smaller than 1 ', transitionFactor
      call rti_abort ('calcDynamicObsErr')
    end if

    transitionPoint = transitionFactor * sqrt(sigmaObsErrStatic**2 + fge**2)

    if (abs(omp) <= transitionPoint) then
      sigmaObsErrDynamic = sigmaObsErrStatic ! don't modify the obs error
    else
      select case(trim(formulation))
      case('b17')
        ! Redefining the obs error such that the innovation
        ! is at exactly the transition point as in Bonavita et al. 2017
        sigmaObsErrDynamic = sqrt(omp**2/transitionFactor**2 - fge**2)
      case('linear')
        ! A new, more flexible approach
        sigmaObsErrDynamic = sigmaObsErrStatic + &
             slope*(abs(omp)/transitionFactor - sqrt(sigmaObsErrStatic**2 + fge**2))
      case('huber')
        ! Follow the Huber norm with a transition point (c) defined as above
        sigmaObsErrDynamic = sigmaObsErrStatic * sqrt(abs(omp)/(transitionPoint))
      case default
        call rti_abort('calcDynamicObsErr: unknown formulation ' //trim(formulation))
      end select
    end if

  end function calcDynamicObsErr

  !--------------------------------------------------------------------------
  ! readOerFromObsFileForSW
  !--------------------------------------------------------------------------
  subroutine readOerFromObsFileForSW(obsSpaceData)
    !
    ! :Purpose: Read observation errors for AMVs from the obsFiles so as to use
    !           the values computed by a previous MIDAS execution (e.g. GDPS).
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData ! observation-space data

    ! Locals:
    character(len=1060) :: filename
    type(BURP_FILE)  :: fileIn
    type(BURP_BLOCK) :: blkoer
    type(BURP_RPT)   :: report
    character(len=9)      :: stnid
    integer(kind=int_def) :: error, ref_rpt
    integer  :: numLevels, numValues, numReports, obsCount
    logical  :: fileFound
    integer  :: levelIndex, reportIndex, obsIndex
    integer  :: uuIndex, vvIndex, headerIndex, bodyIndex, blockIndex, g_btyp_oer
    integer  :: bodyIndexBeg, bodyIndexEnd
    real(8), allocatable :: uu_oer(:), vv_oer(:)

    filename = obsf_getFileName('SW',fileFound)
    if (fileFound) then
      write(*,*) 'oer_readOerFromObsFileForSW: reading OER from the file: ', trim(filename)
    else
      write(*,*) 'oer_readOerFromObsFileForSW: no obsfile with SW family, returning'
      return
    end if

    g_btyp_oer  = 1134

    call burp_init(report)
    call burp_init(blkoer)
    call burp_init(fileIn)
    call burp_new(fileIn, FILENAME=filename, MODE=FILE_ACC_READ, IOSTAT=error)

    !
    ! Scans reports
    !
    call burp_get_property(fileIn, NRPTS = numReports, FILENAME = filename, IOSTAT = error)
    ref_rpt  = 0
    obsCount = 0

    do reportIndex = 1, numReports
      ref_rpt = burp_find_report(fileIn, REPORT=report, SEARCH_FROM=ref_rpt, IOSTAT=error)
      call burp_get_property(report, ELEV=numLevels, IOSTAT=error)
      obsCount = obsCount + numLevels
    end do

    write(*,*) 'readOerFromObsFileForSW: numReports, obsCount  = ',numReports, obsCount

    allocate (uu_oer(obsCount))
    allocate (vv_oer(obsCount))

    !
    ! Read observation errors from file
    !
    ref_rpt  = 0
    obsIndex  = 0

    records_in: do

      ref_rpt = burp_find_report(fileIn, REPORT=report, SEARCH_FROM=ref_rpt, IOSTAT=error)
      if (ref_rpt <0) exit

      call burp_get_property(report, STNID=stnid,ELEV=numLevels, IOSTAT=error)

      if (stnid(1:2) == ">>") cycle records_in

      blockIndex = 0
      blockIndex = burp_find_block(report, block=blkoer, search_from=blockIndex, btyp=g_btyp_oer, bfam=10, convert=.false., iostat=error)

      call burp_get_property(blkoer, NVAL=numValues, IOSTAT=error)

      uuIndex  = burp_find_element(blkoer, ELEMENT=BUFR_NEUU, IOSTAT=error)
      vvIndex  = burp_find_element(blkoer, ELEMENT=BUFR_NEVV, IOSTAT=error)

      if (uuIndex == -1) then
        write(*,*) 'readOerFromObsFileForSW: WARNING: wind element not found, skipping report'
        cycle records_in
      end if

      do levelIndex = 1, numLevels

        obsIndex = obsIndex + 1
        if (obsIndex > obsCount) call rti_abort('readOerFromObsFileForSW: Something went wrong')
        uu_oer(obsIndex) = (burp_get_tblval(blkoer, NELE_IND=uuIndex, NVAL_IND=numValues, NT_IND=levelIndex, IOSTAT=error) - 4096)/10.0
        vv_oer(obsIndex) = (burp_get_tblval(blkoer, NELE_IND=vvIndex, NVAL_IND=numValues, NT_IND=levelIndex, IOSTAT=error) - 4096)/10.0

      end do

    end do records_in

    !
    ! Clean-up
    !
    call burp_free(report)
    call burp_free(blkoer)
    call burp_free(fileIn)

    !
    ! Fill obsSpaceData with observation errors from SW file
    !
    obsIndex = 0
    HEADER_UU: do headerIndex = 1, obs_numheader(obsSpaceData)
      if (obs_getFamily(obsSpaceData,headerIndex_opt=headerIndex) /= 'SW') cycle HEADER_UU
      bodyIndexBeg = obs_headElem_i(obsSpaceData,OBS_RLN,headerIndex)
      bodyIndexEnd = obs_headElem_i(obsSpaceData,OBS_NLV,headerIndex) + bodyIndexBeg - 1
      do bodyIndex = bodyIndexBeg, bodyIndexEnd
        if (obs_bodyElem_i(obsSpaceData,OBS_VNM,bodyIndex) == BUFR_NEUU) then
          obsIndex = obsIndex + 1
          if (obsIndex > obsCount) call rti_abort('readOerFromObsFileForSW: Something went wrong')
          call obs_bodySet_r(obsSpaceData,OBS_OER,bodyIndex,uu_oer(obsIndex))
        end if
      end do
    end do HEADER_UU
    if (obsIndex /= obsCount) then
      write(*,*) 'u-wind Nobs File vs ObsSpaceData ', obsIndex, obsCount
      call rti_abort('readHBHTFromObsFile: number of UU obs in file and obsSpacaData differs')
    end if

    obsIndex = 0
    HEADER_VV: do headerIndex = 1, obs_numheader(obsSpaceData)
      if (obs_getFamily(obsSpaceData,headerIndex_opt=headerIndex) /= 'SW') cycle HEADER_VV
      bodyIndexBeg = obs_headElem_i(obsSpaceData,OBS_RLN,headerIndex)
      bodyIndexEnd = obs_headElem_i(obsSpaceData,OBS_NLV,headerIndex) + bodyIndexBeg - 1
      do bodyIndex = bodyIndexBeg, bodyIndexEnd
        if (obs_bodyElem_i(obsSpaceData,OBS_VNM,bodyIndex) == BUFR_NEVV) then
          obsIndex = obsIndex + 1
          if (obsIndex > obsCount) call rti_abort('readOerFromObsFileForSW: Something went wrong')
          call obs_bodySet_r(obsSpaceData,OBS_OER,bodyIndex,vv_oer(obsIndex))
        end if
      end do
    end do HEADER_VV
    if (obsIndex /= obsCount) then
      write(*,*) 'v-wind Nobs File vs ObsSpaceData ', obsIndex, obsCount
      call rti_abort('readHBHTFromObsFile: number of VV obs in file and obsSpacaData differs')
    end if

    deallocate (uu_oer)
    deallocate (vv_oer)

  end subroutine readOerFromObsFileForSW

  !--------------------------------------------------------------------------
  ! setObsErrorsFlowDependentSW
  !--------------------------------------------------------------------------
  subroutine setObsErrorsFlowDependentSW(columnTrlOnTrlLev,obsSpaceData)
    !
    ! :Purpose: Calculate observation errors for AMVs according to the Met-Office
    !           situation dependant approach.
    !
    implicit none

    ! Arguments:
    type(struct_columnData), intent(in)    :: columnTrlOnTrlLev ! trial columns on trial levels
    type(struct_obs),        intent(inout) :: obsSpaceData      ! observation-space data

    ! Locals:
    integer :: headerIndex,bodyIndex,ilyr,jlev
    integer :: iass,ivco,ivnm,iqiv,iqiv1,iqiv2,imet,ilsv,igav,ihav,itrn,J_SAT
    integer :: nsats, isat
    real(8) :: zvar,zoer
    real(8) :: zwb,zwt,ZOTR,ZMOD
    real(8) :: zlat,zlon,zlev,zpt,zpb,zpc
    real(8) :: SP_WGH,TO_WGH,TO_DSP,E_VHGT,E_DRIFT,E_HEIGHT
    character(len=4) :: varName
    character(len=4) :: varLevel
    character(len=obs_stnidLength) :: cstnid
    character(len=20), allocatable  :: SWname(:), QIvalue(:)
    real(8), pointer :: col_ptr_uv(:)
    logical :: passe_once, valeurs_defaut, print_debug
    logical, save :: firstCall=.true.

    ! If requested, just read oer from the burp file (only 1st time)
    if(obsfile_oer_sw) then
      if (firstCall) then
        call readOerFromObsFileForSW(obsSpaceData)
        firstCall = .false.
      end if
      return
    end if

    if(.not. new_oer_sw) return

    valeurs_defaut = .false.
    passe_once     = .true.
    print_debug    = .false.

    if (firstCall) write(*,*) "Entering subroutine setObsErrorsFlowDependentSW"
    firstCall = .false.

    call swd_readSwqi(SWname,QIvalue)
    nsats = size(QIvalue)

    call obs_set_current_body_list(obsSpaceData, 'SW')
    BODY: do
      bodyIndex = obs_getBodyIndex(obsSpaceData)
      if (bodyIndex < 0) exit BODY

      ! Only process pressure level observations flagged to be assimilated
      iass=obs_bodyElem_i (obsSpaceData,OBS_ASS,bodyIndex)
      ivco=obs_bodyElem_i (obsSpaceData,OBS_VCO,bodyIndex)
      if(iass /= obs_assimilated .or. ivco /= obs_vcoPressure) cycle BODY

      ivnm = obs_bodyElem_i (obsSpaceData,OBS_VNM,bodyIndex)
      zvar = obs_bodyElem_r (obsSpaceData,OBS_VAR,bodyIndex)
      zlev = obs_bodyElem_r (obsSpaceData,OBS_PPP,bodyIndex)
      zoer = obs_bodyElem_r (obsSpaceData,OBS_OER,bodyIndex)
      headerIndex = obs_bodyElem_i (obsSpaceData,OBS_HIND,bodyIndex)

      iqiv1 = obs_headElem_i (obsSpaceData,OBS_SWQ1,headerIndex)
      iqiv2 = obs_headElem_i (obsSpaceData,OBS_SWQ2,headerIndex)
      imet =  obs_headElem_i (obsSpaceData,OBS_SWMT,headerIndex)
      ilsv =  obs_headElem_i (obsSpaceData,OBS_SWLS,headerIndex)
      igav =  obs_headElem_i (obsSpaceData,OBS_SWGA,headerIndex)
      ihav =  obs_headElem_i (obsSpaceData,OBS_SWHA,headerIndex)
      zlat =  obs_headElem_r (obsSpaceData,OBS_LAT,headerIndex)*MPC_DEGREES_PER_RADIAN_R8
      zlon =  obs_headElem_r (obsSpaceData,OBS_LON,headerIndex)*MPC_DEGREES_PER_RADIAN_R8
      cstnid = obs_elem_c (obsSpaceData,'STID' ,headerIndex)

      itrn = ilsv
      if(igav == 1) itrn = 2
      if(imet >  3) imet = 3
      if(ihav /= 4) ihav = 1

      ! select qi
      iqiv = -1
      LOOP_QI: do isat = 1, nsats
        if ( trim(SWname(isat)) == trim(cstnid(2:)) ) then
          select case (trim(QIvalue(isat)))
            case ('qi1')
              iqiv = iqiv1
            case ('qi2')
              ! consider the case where iqiv2 <= 0
              if (iqiv2 <= 0) then
                write(*,*) 'setObsErrorsFlowDependentSW: QI2 <= 0 thus QI1 will be used ', cstnId
                iqiv = iqiv1
              else
                iqiv = iqiv2
              end if
            case default
              iqiv = iqiv1
              write(*,*)  'setObsErrorsFlowDependentSW: QI defined in the namelist is wrong (should be either qi1 or qi2). Using default value QI1'
          end select
          exit LOOP_QI
        end if
        if (isat == nsats) then
          write(*,*) cstnid
          call rti_abort('setObsErrorsFlowDependentSW: not supported satname')
        end if
      end do LOOP_QI

      if(valeurs_defaut) then
        E_DRIFT  = 2.5
        E_HEIGHT = 8000.0
      else
        E_DRIFT = 7.5 - 0.05*iqiv
        call get_height_error(cstnid,imet,itrn,ihav,zlat,zlev,E_HEIGHT,J_SAT)
      end if

      varLevel = vnl_varLevelFromVarnum(ivnm)
      varName  = vnl_varnameFromVarnum(ivnm)

      col_ptr_uv=>col_getColumn(columnTrlOnTrlLev,headerIndex,varName)
      ilyr = obs_bodyElem_i (obsSpaceData,OBS_LYR,bodyIndex)
      ZPT  = col_getPressure(columnTrlOnTrlLev,ilyr  ,headerIndex,varLevel)
      ZPB  = col_getPressure(columnTrlOnTrlLev,ilyr+1,headerIndex,varLevel)
      ZWB  = LOG(zlev/ZPT)/LOG(ZPB/ZPT)
      ZWT  = 1. - ZWB

      ZMOD = ZWB*col_ptr_uv(ilyr+1) + ZWT*col_ptr_uv(ilyr)

      TO_WGH = 0.0D0
      TO_DSP = 0.0D0
      if(zlev > 20000. .and. zlev < 30000. .and. passe_once .and. print_debug) then
        write(*,'(3a10,2i10,4f12.3)') 'stlchka',cstnid,varName,iqiv,imet,zlev,ZMOD,ZVAR,E_DRIFT
      end if
      do jlev = 2, col_getNumLev(columnTrlOnTrlLev,'MM') - 1
        ZPT= col_getPressure(columnTrlOnTrlLev,jlev-1,headerIndex,varLevel)
        ZPC= col_getPressure(columnTrlOnTrlLev,jlev  ,headerIndex,varLevel)
        ZPB= col_getPressure(columnTrlOnTrlLev,jlev+1,headerIndex,varLevel)
        ZOTR = col_ptr_uv(jlev)
        SP_WGH = exp(-0.5*((ZPC - zlev)**2)/(E_HEIGHT**2))*((ZPB - ZPT)/2)
        TO_DSP = TO_DSP + SP_WGH*((ZOTR - ZMOD)**2)
        TO_WGH = TO_WGH + SP_WGH
        if(zlev > 20000. .and. zlev < 30000. .and. passe_once .and. print_debug) then
          write(*,'(a10,i10,4f12.3)') 'stlchk',jlev,ZPT,ZPC,ZPB,ZOTR
        end if

      end do

      E_VHGT = sqrt(TO_DSP/TO_WGH)
      zoer = sqrt(E_VHGT**2 + E_DRIFT**2)

      if(zlev > 20000. .and. zlev < 30000. .and. passe_once .and. print_debug) then
        write(*,'(a10,4f10.2)') 'stlchkb',zoer,E_VHGT,E_DRIFT,E_HEIGHT
        passe_once = .false.
      end if

      call obs_bodySet_r(obsSpaceData,OBS_OER,bodyIndex,zoer)

      if(print_debug) write(*,'(2a10,6f12.3,4i10)') 'hgterr',cstnid,zlat,zlon,zlev/100.,E_HEIGHT/100.0,E_DRIFT,zoer,imet,itrn,ihav,J_SAT

    end do BODY

    deallocate(QIvalue)
    deallocate(SWname)

  end subroutine setObsErrorsFlowDependentSW

  !--------------------------------------------------------------------------
  ! get_height_error
  !--------------------------------------------------------------------------
  subroutine get_height_error(stnid, methode, terrain, htasmet, zlat, zlev, E_HEIGHT, J_SAT)
    implicit none

    ! Arguments:
    character(len=9), intent(in)     :: stnid    ! station ID (satellite) of the AMV
    integer,          intent(in)     :: methode  ! wind computation method (BUFR 002023)
    integer,          intent(in)     :: terrain  ! land/sea qualifier (BUFR 008012), or 2 over ice/snow
    integer,          intent(in)     :: htasmet  ! height assignment method (BUFR 002163)
    integer,          intent(out)    :: J_SAT    ! index of the AMV category found (1 by default)
    real(8),          intent(in)     :: zlat     ! latitude (degrees)
    real(8),          intent(in)     :: zlev     ! observation pressure level (Pa)
    real(8),          intent(out)    :: E_HEIGHT ! height assignment error (Pa)

    ! Locals:
    integer, parameter :: NLVLVALUE=9
    integer :: I_HGT, jelm, jlev, jcat, i_typ, hemisphere
    real(8) :: zlev_hpa, ZWB, ZWT
    logical :: interpole

    if(zlat >= 0) hemisphere = 1
    if(zlat <  0) hemisphere = 2


    J_SAT = 1 ! default value

    i_typ = 0
    list1: do jlev = 1,n_sat_type
      do jelm = 2, 10
        if(trim(stnid(2:9)) == trim(SAT_AMV(jlev,jelm))) then
          i_typ = jlev
          exit list1
        end if
      end do
    end do list1

    if (i_typ /= 0) then
      list2:   do jcat = 1,n_categorie
        if(trim(SAT_AMV(i_typ,1)) == trim(SAT_LIST(jcat))) then
          if(tbl_m(jcat) == 0 .or. tbl_m(jcat) == methode) then
            if(tbl_h(jcat) == 0 .or. tbl_h(jcat) == htasmet) then
              if(tbl_t(jcat) == 0 .or. tbl_t(jcat) == terrain+1) then
                if(tbl_g(jcat) == 0 .or. tbl_g(jcat) == hemisphere) then
                  J_SAT = jcat
                  exit list2
                end if
              end if
            end if
          end if
        end if
      end do list2
    end if

    zlev_hpa  = zlev/100.
    interpole = .true.
    do I_HGT=1,NLVLVALUE
      if(zlev_hpa >= LVLVALUE(I_HGT)) exit
    end do
    if(I_HGT == 1)            interpole = .false.
    if(I_HGT == NLVLVALUE + 1) interpole = .false.
    if(I_HGT == NLVLVALUE + 1) I_HGT     = NLVLVALUE

    if(interpole) then

      ZWB      = LOG(zlev_hpa/LVLVALUE(I_HGT-1))/LOG(LVLVALUE(I_HGT)/LVLVALUE(I_HGT-1))
      ZWT      = 1. - ZWB
      E_HEIGHT = ZWT*HGT_ERR(J_SAT,I_HGT-1) + ZWB*HGT_ERR(J_SAT,I_HGT)

    else

      E_HEIGHT = HGT_ERR(J_SAT,I_HGT)

    end if

!
!   Retourne l'erreur en (Pa)
!
    E_HEIGHT = E_HEIGHT*100.0

  end subroutine get_height_error

  !--------------------------------------------------------------------------
  ! oer_SETERRGPSRO
  !--------------------------------------------------------------------------
  SUBROUTINE oer_SETERRGPSRO(headerIndex, rstv, prf, columnTrlOnTrlLev, obsSpaceData)
    !
    ! :Purpose: Compute estimated errors for GPSRO observations
    !
    IMPLICIT NONE

    ! Arguments:
    integer,                 intent(in)    :: headerIndex       ! header index of the GPSRO profile
    type(struct_mdl),        intent(in)    :: rstv(:)           ! observation equivalent H(x) of the profile data
    type(gps_profile),       intent(in)    :: prf               ! GPSRO background profile
    type(struct_columnData), intent(in)    :: columnTrlOnTrlLev ! trial columns on trial levels
    type(struct_obs),        intent(inout) :: obsSpaceData      ! observation-space data

    ! Locals:
    integer codeType, bodyIndex, iProfile, varNum
    real(8) :: DH, DDH, Rad
    real(8) :: HNH1, HJH, SUM0, SUM1, ZMIN, WFGPS, H1, F2, F3, F4, dstSurf, astSurf
    integer :: isat, JH, NGPSLEV
    logical :: L1, L2, L3
    integer :: NH, NH1
    real(8) :: H(gps_RO_MAXPRFSIZE), ZOBS(gps_RO_MAXPRFSIZE),ZREF(gps_RO_MAXPRFSIZE)
    real(8) :: ZOFF(gps_RO_MAXPRFSIZE),ZERR(gps_RO_MAXPRFSIZE), ZMHX(gps_RO_MAXPRFSIZE)

    NGPSLEV=col_getNumLev(columnTrlOnTrlLev,'TH')

    ! Process only refractivity data (codtyp 169)
    codeType = obs_headElem_i(obsSpaceData,OBS_ITY,headerIndex)
    IF (codeType /= codtyp_get_codtyp('ro')) return

    ! Scan for requested data values of the profile, and count them
    NH = 0
    call obs_set_current_body_list(obsSpaceData, headerIndex)
    BODY: do
      bodyIndex = obs_getBodyIndex(obsSpaceData)
      if (bodyIndex < 0) exit BODY
      IF (obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex) == obs_assimilated) then
        NH = NH + 1
      end if
    end do BODY
    IF (NH == 0) return

    iProfile=gps_iprofile_from_index(headerIndex)
    varNum = gps_vRO_IndexPrf(iProfile, 2)
    isat = obs_headElem_i(obsSpaceData,OBS_SAT,headerIndex)
    Rad  = obs_headElem_r(obsSpaceData,OBS_TRAD,headerIndex)

    NH1 = 0
    call obs_set_current_body_list(obsSpaceData, headerIndex)
    BODY_2: do
      bodyIndex = obs_getBodyIndex(obsSpaceData)
      if (bodyIndex < 0) exit BODY_2
      IF (obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex) == obs_assimilated) then
        NH1      = NH1 + 1
        H(NH1)   = obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndex)
        ZOBS(NH1)= obs_bodyElem_r(obsSpaceData, OBS_VAR, bodyIndex)
        !     *              Reference value:
        IF (varNum == bufr_nebd) then
          ZREF(NH1) = 0.025d0*exp(-(H(NH1)-Rad)/6500.d0)
        ELSE
          ZREF(NH1) = 300.d0*exp(-H(NH1)/6500.d0)
        end if
      end if
    end do BODY_2

    !
    !     *        Perform the (H(x)-Y)/R operation:
    !
    DO NH1 = 1, NH
      ZMHX(NH1) = RSTV(NH1)%VAR
      !
      !     *           Normalized offset:
      !
      IF (.NOT.gps_roBNorm) then
        ZOFF(NH1) = (ZOBS(NH1) - ZMHX(NH1)) / ZREF(NH1)
      ELSE
        ZOFF(NH1) = (ZOBS(NH1) - ZMHX(NH1)) / ZMHX(NH1)
      end if
    end do
    !
    !     *        The procedure below is well tested to collectively
    !     *        create error profiles from the data profile, and
    !     *        intended to be used for these data.
    !
    DH = 5000.d0
    if (varNum == bufr_nebd) then
      ZMIN=0.01D0
    else
      ZMIN=0.002D0
    end if

    if (varNum == bufr_nerf) then
      if (trim(gps_roError) == 'DYNAMIC') then
        do NH1 = 1, NH
          SUM0=1.d-30
          SUM1=0.d0
          do JH = 1, NH
            if (H(JH) <= gps_HtpMaxEr) then
              DDH=H(JH)-H(NH1)
              SUM0=SUM0+EXP(-(DDH/DH)**2)
              SUM1=SUM1+EXP(-(DDH/DH)**2)*ZOFF(JH)**2
            end if
          end do
          ZERR(NH1)=(SUM1/SUM0)**0.5D0
          if (ZERR(NH1) < ZMIN) ZERR(NH1) = ZMIN
        end do
      else if (trim(gps_roError) == 'STATIC_2018') then
        ! this was introduced by Maziar in late 2018 on advice by Josep
        do NH1 = 1, NH
          HNH1 = H(NH1)
          ZERR(NH1) = 0.05d0
          L1=(HNH1 <= 10000.d0)
          L2=(HNH1 > 10000.d0 .and. HNH1 < 30000.d0)
          L3=(HNH1 > 30000.d0)
          IF (L1) ZERR(NH1)=0.005d0+0.020d0*(10000.d0-HNH1)/10000.d0
          IF (L2) ZERR(NH1)=0.005d0
          IF (L3) ZERR(NH1)=0.005d0+0.030d0*(HNH1-30000.d0)/30000.d0
          if (ZERR(NH1) < ZMIN) ZERR(NH1) = ZMIN
        end do
      else if (trim(gps_roError) == 'STATIC_2014') then
        ! recipe used in EnKF from Josep by email on February 25 2014
        do NH1 = 1, NH
          HNH1 = H(NH1)
          select case (nint(hnh1))
          case(:10000)
            ZERR(NH1) = 0.005 + 0.015 * ((10000.0-hnh1)/10000.0)
          case (10001:30000)
            ZERR(NH1) = 0.005
          case (30001:)
            ZERR(NH1) = 0.005 + 0.010 * ((hnh1-30000.0)/10000.0)
          end select
        end do
      else
        call rti_abort('oer_setErrGPSro: Invalid value for gps_roError')
      endif
    else
      if (trim(gps_roError) == 'DYNAMIC') then
        ZMIN = 0.01D0
        do NH1 = 1, NH
          HNH1=H(NH1)-Rad
          SUM0=1.d-30
          SUM1=0.d0
          DH = 1000.d0 + 0.1d0 * HNH1
          do JH = 1, NH
            HJH=H(JH)-Rad
            if (HJH <= gps_HtpMaxEr) then
              DDH=HJH-HNH1
              SUM0=SUM0+EXP(-(DDH/DH)**2+(DDH/DH))
              SUM1=SUM1+EXP(-(DDH/DH)**2+(DDH/DH))*ZOFF(JH)**2
            end if
          end do
          ZERR(NH1)=(SUM1/SUM0)**0.5D0
          if (ZERR(NH1) < ZMIN) ZERR(NH1) = ZMIN
          dstSurf = prf%Rad+prf%geoid+prf%gst(ngpslev)%Var
          astSurf = dstSurf * (1.d0+1.d-6*prf%rst(ngpslev)%Var)
          if (h(nh1) < astSurf) ZERR(nh1) = 0.08
        end do
      else if (trim(gps_roError) == 'STATIC_2018') then
        do NH1 = 1, NH
          ZERR(NH1)=0.05d0
          HNH1=H(NH1)-Rad
          L1=(HNH1 <= 10000.d0)
          L2=(HNH1 > 10000.d0 .and. HNH1 < 30000.d0)
          L3=(HNH1 > 30000.d0)
          IF (L1) ZERR(NH1)=0.02d0+0.08d0*(10000.d0-HNH1)/10000.d0
          IF (L2) ZERR(NH1)=0.02d0
          IF (L3) ZERR(NH1)=0.02d0+0.13d0*(HNH1-30000.d0)/30000.d0
          IF (isat==3 .or. isat==4 .or. isat==5) ZERR(NH1) = 2*ZERR(NH1)
          IF (ZERR(NH1) < ZMIN) ZERR(NH1) = ZMIN
        end do
      end if
    end if

    NH1 = 0
    !
    !     *        Loop over all body indices for this index_header:
    !     *        (start at the beginning of the list)
    !
    call obs_set_current_body_list(obsSpaceData, headerIndex)
    BODY_3: do
      bodyIndex = obs_getBodyIndex(obsSpaceData)
      if (bodyIndex < 0) exit BODY_3
      IF (obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex) == obs_assimilated) then
        NH1 = NH1 + 1
        H1 = H(NH1)
        if (varNum == bufr_nebd) then
          H1 = H1 - Rad
          F2 = 0.5d0*(erf((H1-22000.d0)/5000.d0)+1.d0)
        else
          F2 = exp(0.5d0*H1/6500.d0)
        endif
        F3 = exp(-((H1- 6500.d0)/6500.d0)**2)
        F4 = exp(-((H1-14500.d0)/6500.d0)**2)
        WFGPS = gps_WGPS(ISAT,1) + gps_WGPS(ISAT,2) * F2 + gps_WGPS(ISAT,3) * F3 + gps_WGPS(ISAT,4) * F4
        IF (WFGPS < 1.D0) WFGPS = 1.D0
        WFGPS = sqrt(WFGPS)

        ! Set the observation error
        if (.not.gps_roBNorm) then
          call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, ZERR(NH1)*ZREF(NH1)*WFGPS)
        else
          call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, ZERR(NH1)*ZMHX(NH1)*WFGPS)
        end if
      end if
    end do BODY_3

  END SUBROUTINE OER_SETERRGPSRO

  !--------------------------------------------------------------------------
  ! setObsErrorsFlowDependentGP
  !--------------------------------------------------------------------------
  SUBROUTINE setObsErrorsFlowDependentGP(columnTrlOnTrlLev, obsSpaceData, beSilent, analysisMode)
    !
    ! :Purpose:
    !
    !             - Set the observation errors [OBS_OER] and Std(O-P) [OBS_HPHT] for GB-GPS ZTD data.
    !               (GPS surface met obs errors are set before in observation_erreurs_mod.ftn90.
    !               The ZTD error is also initialized to the "formal error" or to 1.0 if missing.)
    !             - Sets the gps_mod variable gps_gb_numZTD = 0 if there are
    !               no GPS ZTD data to assimilate.
    !
    IMPLICIT NONE
    !!
    !! NOTE: gps_gb_YZDERRWGT IN modgpsztd_mod (FROM NML FILE) IS USED FOR ERROR WEIGHTING
    !!       OF TIME SERIES (FGAT) GPS ZTD OBSERVATIONS TO ACCOUNT FOR TEMPORAL ERROR
    !!       CORRELATIONS.
    !!

    ! Arguments:
    type(struct_columnData), intent(in)    :: columnTrlOnTrlLev ! trial columns on trial levels
    type(struct_obs)       , intent(inout) :: obsSpaceData      ! observation-space data
    logical                , intent(in)    :: beSilent          ! if .true., reduce the output in the listing
    logical                , intent(in)    :: analysisMode      ! analysis (.true.) or background check (.false.)

    ! Locals:
    logical :: ldata
    integer bodyIndex, headerIndex, ityp, iass, IZTDJ, NBRPDATE, ICOUNT, ICOUNT2
    integer nlev_T
    LOGICAL LLCZTDE, LLFER, LLFZTDE, LLZTD, LLRZTDE, ASSIM, ERRSET, DEBUG, LESTP
    LOGICAL LLZWD
    character(len=12) :: cstnid
    REAL(8)  ZTDERR, ZZTD, ZMINZDE, ZPSFC, ZHD, ZWD, ZTDOER, zlev, zval, ZZWD
    REAL(8)  ZBTSFC, ZBPSFC, ZBZSFC, ZDZ, ZSTDOMP
    !
    !     ZZDERMIN = MIN ZTD OER VALUE (M)
    !     ZZDERMAX = MAX ZTD OER VALUE (M)
    !     ZTDERFAC = MULTIPLICATION FACTOR FOR FORMAL ZTD MEASUREMENT ERROR
    !     ZOPEFAC  = FRACTION OF REGRESSION EQUATION SD(O-P) TO USE AS ZTD OBSERVATION ERROR
    !     ----------------------------------------------------------------------------------
    !
    REAL(8) ZZDERMIN, ZZDERMAX, ZTDERFAC, ZOPEFAC
    DATA ZZDERMIN /0.004D0/
    DATA ZZDERMAX /0.030D0/
    DATA ZTDERFAC /3.0D0/
    DATA ZOPEFAC  /1.0D0/
    !
    !     FOR ESTIMATION OF PSFC (IF MISSING)
    !       ZGAMMA = (NEG. OF) TEMPERATURE LAPSE RATE (K/M)
    !
    REAL(8) ZGAMMA
    DATA ZGAMMA /0.0065D0/

    !     ----------------------------------------------------------------------------------
    !     LINEAR REGRESSION EQUATION CONSTANTS AND COEFFS FOR ZTD ERROR AND STD(O-P):

    !     ZRCONST, ZRCOEFF:
    !       - From linear regression of Desroziers error estimates binned by observed ZWD.
    !       - Gives ZTDerror (mm) as function of ZWD (m):
    !            ZTDerror(mm) = ZRCONST + ZRCOEFF*ZWD(m)
    !     ZRCONST2, ZRCOEFF2:
    !       - From linear regression of Std(O-P) binned by observed ZWD.
    !       - Gives Std(O-P) (mm) as function of ZWD (m):
    !            Std(O-P)(mm) = ZRCONST2 + ZRCOEFF2*ZWD(m)
    !     ----------------------------------------------------------------------------------
    REAL(8) ZRCONST, ZRCOEFF, ZRCONST2, ZRCOEFF2
    DATA  ZRCONST  /5.12D0/
    DATA  ZRCOEFF  /26.4D0/
    DATA  ZRCONST2 /6.67D0/
    DATA  ZRCOEFF2 /42.6D0/

    if (.not.beSilent) write(*,*) 'ENTER setObsErrorsFlowDependentGP'
    !
    DEBUG = .FALSE.

    LLCZTDE = .FALSE.
    LLRZTDE = .FALSE.
    LLFZTDE = .FALSE.
    IF (gps_gb_YZTDERR  <  0.0D0) then
      LLFZTDE = .TRUE.
    else if (gps_gb_YZTDERR  >  0.0D0) then
      LLCZTDE = .TRUE.
    ELSE
      LLRZTDE = .TRUE.
    end if

    nlev_T = col_getNumLev(columnTrlOnTrlLev,'TH')

    ldata = .false.
    ICOUNT  = 0
    ICOUNT2 = 0
    !
    !     Loop over all header indices of the 'GP' family:
    !
    call obs_set_current_header_list(obsSpaceData,'GP')
    HEADER: do
      headerIndex = obs_getHeaderIndex(obsSpaceData)
      if (headerIndex < 0) exit HEADER
      NBRPDATE  = obs_headElem_i(obsSpaceData, OBS_DAT, headerIndex)
      LLZTD     = .FALSE.
      LLFER     = .FALSE.
      LLZWD     = .FALSE.
      ASSIM     = .FALSE.
      ERRSET    = .FALSE.
      ZZTD      = -1.0D0
      ZZWD      = -1.0D0
      ZPSFC     = -1.0D0
      LESTP     = .FALSE.
      ZSTDOMP   = 15.0D0*0.001D0

       !   Get Psfc (Pa), Tsfc (K) and model surface height (m) from background profile

      ZBPSFC = col_getElem(columnTrlOnTrlLev, 1, headerIndex, 'P0')
      ZBTSFC = col_getElem(columnTrlOnTrlLev, nlev_T, headerIndex, 'TT')
      ZBZSFC = col_getHeight(columnTrlOnTrlLev, nlev_T, headerIndex, 'TH')
       !
       !    Loop over all body indices of current report; Set the ZTD error if
       !    constant value specified (LLCZTDE=true). Get GPS height and Psfc obs (if any).
       !    Get ZTD obs, ZTD formal error and ZWD observation.
       !
      call obs_set_current_body_list(obsSpaceData, headerIndex)
      BODY: do
        bodyIndex = obs_getBodyIndex(obsSpaceData)
        if (bodyIndex < 0) exit BODY
        ityp   = obs_bodyElem_i(obsSpaceData, OBS_VNM, bodyIndex)
        iass   = obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex)
        zval   = obs_bodyElem_r(obsSpaceData, OBS_VAR, bodyIndex)
          !         Store Psfc
        IF (ityp == BUFR_NEPS) then
          IF (zval  >  0.0D0) ZPSFC = zval
        end if
          !         Set ZTDOER to constant value (if LLCZTDE); get value of ZTD,
          !         ZTD formal error (OBS_OER) and antenna height (OBS_PPP).
        IF (ityp == BUFR_NEZD) then
          IF (LLCZTDE) then
            ZTDOER = gps_gb_YZTDERR
            ERRSET = .TRUE.
          end if
          zlev   = obs_bodyElem_r(obsSpaceData, OBS_PPP, bodyIndex)
          ZTDERR = obs_bodyElem_r(obsSpaceData, OBS_OER, bodyIndex)
          IF (.not. utl_isEqual(ZTDERR, 1.0D0)) LLFER = .TRUE.
          IZTDJ = bodyIndex
          IF (zval  >  0.0D0) then
            ZZTD = zval
            LLZTD = .TRUE.
          end if
          IF (iass == obs_assimilated) ASSIM = .TRUE.
        end if
        IF (ityp == BUFR_NEZW) then
          IF (zval  >  0.0D0) then
            ZZWD = zval
            LLZWD = .TRUE.
          end if
        end if
      end do BODY

       !      Initialize Std(O-P) to 15 mm  for ZTD observation (for bgck mode)
      IF (LLZTD .and. .NOT.analysisMode) &
           call obs_bodySet_r(obsSpaceData,OBS_HPHT,IZTDJ,ZSTDOMP)

       !      Replace formal ZTD error with real error for all ZTD to be assimilated.
       !      Set Std(O-P) as function of ZWD for ZTD observation and store in OBS_HPHT.

      if (ASSIM) then
        if (LLZTD) then
          ldata = .true.
          ICOUNT = ICOUNT + 1
          if (LLZWD) then
            ZWD = ZZWD
          else
                !               If Psfc obs is missing, estimate the pressure from background state
            if (ZPSFC  <  0.0D0) then
              LESTP = .TRUE.
              ZDZ = zlev - ZBZSFC
              ZPSFC  = ZBPSFC * &
                   (1.0D0-(ZGAMMA/ZBTSFC)*ZDZ)**(ec_rg/(MPC_RGAS_DRY_AIR_R8*ZGAMMA))
              ICOUNT2 = ICOUNT2 + 1
            end if
                !                Compute the hydrostatic delay ZHD (m) from Psfc (Pa)
            ZHD = 2.2766D-05 * ZPSFC
                !               Compute the wet delay (m) from ZTD and ZHD. Avoid negative ZWD.
            if (ZHD  >  ZZTD) then
              ZWD = 0.0D0
            else
              ZWD = ZZTD - ZHD
            end if
          end if
             !              Std(O-P) for background check. Limit to 30 mm in case ZTD obs is bad (too high).
          ZSTDOMP = (ZRCONST2 + ZRCOEFF2*ZWD)*0.001D0
          ZSTDOMP = MIN(ZZDERMAX, ZSTDOMP)
             !             Compute ZTD error as a function of ZWD using regression coeff (SD(O-P) vs ZWD).
             !             Take fraction ZOPEFAC of computed error and convert from mm to m.
             !             Ensure error is > ZZDERMIN and < ZZDERMAX
          IF (.NOT. ERRSET) then
            ZMINZDE = ZRCONST + ZRCOEFF*ZWD
            ZMINZDE = ZMINZDE * ZOPEFAC * 0.001D0
            IF (LLRZTDE) then
              ZTDOER = MAX(ZZDERMIN, ZMINZDE)
              ZTDOER = MIN(ZZDERMAX, ZTDOER)
            ELSE
              IF (LLFER) then
                ZTDOER = MAX(ZZDERMIN, ZTDERR*ZTDERFAC)
              ELSE
                ZTDOER = MAX(ZZDERMIN, ZMINZDE)
                ZTDOER = MIN(ZZDERMAX, ZTDOER)
              end if
            end if
                !  Ensure that error is not less than formal error ZTDERR
            IF (LLFER) then
              IF (DEBUG .and. ICOUNT  <=  50) then
                write(*,*) cstnid, &
                     ' FORMAL ERR, OBS ERROR (mm) = ', &
                     ZTDERR*1000.D0, ZTDOER*1000.D0
              end if
              ZTDOER = MAX(ZTDOER, ZTDERR)
            end if
          end if
             !  *** APPLY TIME-SERIES WEIGHTING FACTOR TO OBSERVATION ERROR (gps_gb_YZDERRWGT=1 FOR 3D THINNING)
          call obs_bodySet_r(obsSpaceData,OBS_OER,IZTDJ, ZTDOER*gps_gb_YZDERRWGT)
          IF (.NOT.analysisMode) call obs_bodySet_r(obsSpaceData,OBS_HPHT,IZTDJ, ZSTDOMP)
          IF (DEBUG .and. (ICOUNT2  <=  50) .and. LESTP) then
            write(*,*) 'TAG    SITE    ZTD    ERROR    ELEV    PSFC    ZWD     STDOMP'
            write(*,*) 'ERRDEBUG ', cstnid, &
                 ZZTD*1000.D0, ZTDOER*1000.D0, zlev, ZPSFC/100.D0, ZWD*1000.D0, ZSTDOMP*1000.D0
          end if
        ELSE
          call rti_abort('setObsErrorsFlowDependentGP: ERROR:NEGATIVE ZTD VALUE!')
        end if
      end if

       !
    end do  HEADER

    !      IF (DEBUG) call rti_abort('******DEBUG STOP*******')

    IF (.not.ldata) call gps_setNumZTD(0)

    IF (ldata .and. .not.beSilent) write(*,*) ' gps_gb_numZTD = ', ICOUNT

    if (.not.beSilent) write(*,*) 'EXIT setObsErrorsFlowDependentGP'

  END SUBROUTINE setObsErrorsFlowDependentGP

  !--------------------------------------------------------------------------
  ! oer_setErrBackScatAnisIce
  !--------------------------------------------------------------------------
  subroutine oer_setErrBackScatAnisIce(obsSpaceData, beSilent, columnTrlOnTrlLev_opt)
    !
    ! :Purpose: Compute estimated errors for ASCAT backscatter anisotropy observations
    !
    implicit none

    ! Arguments:
    type(struct_obs),                  intent(inout) :: obsSpaceData          ! observation-space data
    logical,                           intent(in)    :: beSilent              ! if .true., reduce the output in the listing
    type(struct_columnData), optional, intent(in)    :: columnTrlOnTrlLev_opt ! trial columns; if absent, read the background ice concentration

    ! Locals:
    type(struct_columnData)   :: columnTrlOnTrlLev
    type(struct_hco), pointer :: hco_trl
    type(struct_vco), pointer :: vco_trl
    type(struct_gsv) :: stateVector
    integer :: headerIndex, bodyIndex
    integer :: idate, imonth, varno
    integer :: trackCellNum
    real(8) :: conc, obsErrStdDev
    character(len=*), parameter :: myName = 'oer_setErrBackScatAnisIce'
    character(len=8)            :: ccyymmdd

    if (.not. beSilent) write(*,*) 'ENTER '//myName

    nullify(vco_trl)
    nullify(hco_trl)

    if (.not.present(columnTrlOnTrlLev_opt)) then
      ! Need background ice concentration
      call hco_SetupFromFile( hco_trl, './bgSeaIceConc', '', varName_opt='GL' )
      call vco_SetupFromFile( vco_trl, './bgSeaIceConc')
      call gsv_allocate( stateVector, 1, hco_trl, vco_trl, dateStamp_opt=-1, &
                         mpi_local_opt=.true., mpi_distribution_opt='Tiles', &
                         dataKind_opt=4, hInterpolateDegree_opt='LINEAR', &
                         varNames_opt=(/'GL'/) )
      call gsv_zero( stateVector )
      call gio_readFromFile( stateVector, './bgSeaIceConc', '', 'P@', &
                             unitConversion_opt = .false. )
      call col_setVco(columnTrlOnTrlLev, vco_trl)
      call col_allocate(columnTrlOnTrlLev, obs_numHeader(obsSpaceData))
      call s2c_nl( stateVector, obsSpaceData, columnTrlOnTrlLev, hco_trl, &
                   timeInterpType='NEAREST' )
      call gsv_deallocate( stateVector )
    end if

    !
    !     Loop over all header indices of the 'GL' family:
    !
    call obs_set_current_header_list(obsSpaceData,'GL')
    HEADER: do
      headerIndex = obs_getHeaderIndex(obsSpaceData)
      if (headerIndex < 0) exit HEADER
      call obs_set_current_body_list(obsSpaceData, headerIndex)
      BODY: do
        bodyIndex = obs_getBodyIndex(obsSpaceData)
        if (bodyIndex < 0) exit BODY
        !
        !     *  Process only ASCAT backscatter anisotropy observations
        !
        varno = obs_bodyElem_i(obsSpaceData, OBS_VNM , bodyIndex)
        if (varno == BUFR_ICES) then

          if (present(columnTrlOnTrlLev_opt)) then
            conc = col_getElem(columnTrlOnTrlLev_opt,1,headerIndex,'GL')
          else
            conc = col_getElem(columnTrlOnTrlLev,1,headerIndex,'GL')
          end if
          trackCellNum = obs_headElem_i(obsSpaceData, OBS_FOV, headerIndex)
          idate = obs_headElem_i(obsSpaceData, OBS_DAT, headerIndex)
          write(ccyymmdd, FMT='(i8.8)') idate
          read(ccyymmdd(5:6), FMT='(i2)') imonth
          obsErrStdDev = SQRT(((1.0-conc)*ascatAnisSigmaOpenWater(trackCellNum,imonth))**2 + &
                                          (conc*ascatAnisSigmaIce(trackCellNum,imonth))**2)

          call obs_bodySet_r(obsSpaceData, OBS_OER, bodyIndex, obsErrStdDev)

        end if
      end do BODY
    end do HEADER

    if (.not.present(columnTrlOnTrlLev_opt)) then
      call col_deallocate(columnTrlOnTrlLev)
    end if

    if (.not. beSilent) write(*,*) myName//': done'

  end subroutine oer_setErrBackScatAnisIce

  !--------------------------------------------------------------------------
  ! chm_read_obs_err_stddev
  !--------------------------------------------------------------------------
  subroutine chm_read_obs_err_stddev
    !
    !:Purpose: To read observation errors from auxiliary file or observation
    !          file.
    !
    implicit none

    ! Locals:
    integer, parameter :: ndim=1
    integer :: istnid

    ! read the error std. dev. information from the auxiliary file
    call chm_read_obs_err_stddev_file

    ! set size of observation sub-space std array
    allocate(chm_std%obsStdDev(chm_std%n_stnid))

    ! read from the observation file if requested
    do istnid=1,chm_std%n_stnid
      if (chm_std%source(istnid).ge.1) then

        ! retrieve data from stats blocks (with bkstp=14 and block_type='DATA')
        chm_std%obsStdDev(istnid) = obsf_obsSubRead('CH',chm_std%stnids(istnid),chm_std%element(istnid), &
                                    chm_std%n_lvl(istnid),ndim,bkstp_opt=14,block_opt='DATA', &
                                    match_nlev_opt=chm_std%source(istnid).eq.1)

      end if
    end do

  end subroutine chm_read_obs_err_stddev

  !--------------------------------------------------------------------------
  ! chm_read_obs_err_stddev_file
  !--------------------------------------------------------------------------
  subroutine chm_read_obs_err_stddev_file
    !
    !:Purpose:  To read and store observation error std. dev. as needed for CH
    !           family obs.
    !
    implicit none

    ! Locals:
    integer :: IERR, JLEV, JELM, nulstat, ios, isize, icount
    logical :: LnewExists
    character(len=11) :: chemAuxObsDataFile = 'obsinfo_chm'
    character (len=128) :: ligne

    ! Initialization

    chm_std%n_stnid=0

    ! CHECK THE EXISTENCE OF THE NEW FILE WITH STATISTICS

    INQUIRE(FILE=trim(chemAuxObsDataFile),EXIST=LnewExists)
    IF (.not.LnewExists) then
      WRITE(*,*) '---------------------------------------------------------------'
      WRITE(*,*) 'WARNING! chm_read_obs_err_stddev: auxiliary file ' // trim(chemAuxObsDataFile)
      WRITE(*,*) 'WARNING! not available. Default CH family stddev to be applied if needed.'
      WRITE(*,*) '---------------------------------------------------------------'
      return
    ENDIF

    ! Read observation error std dev. from auxiliary file for constituent data

    NULSTAT=0
    IERR=FNOM(NULSTAT,trim(chemAuxObsDataFile),'SEQ',0)
    IF (IERR .EQ. 0) THEN
      open(unit=nulstat, file=trim(chemAuxObsDataFile), status='OLD')
    ELSE
      CALL rti_abort('chm_read_obs_err_stddev_file: COULD NOT OPEN AUXILIARY FILE ' // trim(chemAuxObsDataFile))
    ENDIF

    ! Read error standard deviations for constituents if available.
    ! (CH family; ozone and others)

    ios=0
    read(nulstat,'(A)',iostat=ios,err=10,end=10) ligne
    do while (trim(adjustl(ligne(1:12))).ne.'SECTION I:')
      read(nulstat,'(A)',iostat=ios,err=10,end=10) ligne
    end do

    ! Read number of observation set sub-families (STNIDs and ...) and allocate space

    read(nulstat,*,iostat=ios,err=10,end=10) chm_std%n_stnid
    read(nulstat,*,iostat=ios,err=10,end=10) isize

    allocate(chm_std%stnids(chm_std%n_stnid))
    allocate(chm_std%std_type(chm_std%n_stnid),chm_std%n_lat(chm_std%n_stnid))
    allocate(chm_std%source(chm_std%n_stnid),chm_std%ibegin(chm_std%n_stnid))
    allocate(chm_std%element(chm_std%n_stnid),chm_std%n_lvl(chm_std%n_stnid))
    allocate(chm_std%std1(isize),chm_std%std2(chm_std%n_stnid),chm_std%std3(chm_std%n_stnid))
    allocate(chm_std%levels(isize),chm_std%lat(isize))

    chm_std%element(:)=0
    chm_std%source(:)=0
    chm_std%std_type(:)=0
    chm_std%n_lvl(:)=1
    chm_std%n_lat(:)=1

    ! Begin reading for each sub-family
    ! Important: Combination of STNID, BUFR element and number of vertical levels
    !            to determine association to the observations.

    icount=0
    STNIDLOOP: do jelm=1,chm_std%n_stnid
      chm_std%ibegin(jelm)=icount+1

      ! disregard line of dashes
      read(nulstat,'(A)',iostat=ios,err=10,end=10) ligne

      ! Read STNID (* as wildcard)
      read(nulstat,'(2X,A9)',iostat=ios,err=10,end=10) chm_std%stnids(jelm)

      !   Read (1) BUFR element,
      !        (2) Flag indication if EOR provided from this auxiliary file or
      !            to be read from the observation file,
      !        (3) Index specifying OER setup method,
      !        (4) Number of vertical levels
      !        (5) Number of latitudes
      !
      !   Important: Combination of STNID, BUFR element and number of vertical levels
      !              to determine association to the observations.

      read(nulstat,*,iostat=ios,err=10,end=10) chm_std%element(jelm),chm_std%source(jelm),  &
           chm_std%std_type(jelm), chm_std%n_lvl(jelm), chm_std%n_lat(jelm),  &
           chm_std%std2(jelm), chm_std%std3(jelm)

      if (chm_std%n_lvl(jelm).lt.1) chm_std%n_lvl(jelm)=1
      if (chm_std%n_lat(jelm).lt.1) chm_std%n_lat(jelm)=1

      if (icount+chm_std%n_lvl(jelm)*chm_std%n_lat(jelm).gt.isize) then
        write(*,'(10X,"Max array size exceeded: ",I6)') isize
        CALL rti_abort('chm_read_obs_err_stddev_file: PROBLEM READING OBSERR STD DEV.')
      end if

      ! disregard line of dashes
      read(nulstat,'(A)',iostat=ios,err=10,end=10) ligne

      ! disregard data section if not needed
      if (chm_std%std_type(jelm).eq.1.or.chm_std%std_type(jelm).eq.2.or.(chm_std%source(jelm).ge.1.and.chm_std%std_type(jelm).eq.0)) &
           cycle STNIDLOOP

      if (chm_std%n_lvl(jelm).eq.1.and.chm_std%n_lat(jelm).eq.1) then

        ! Read one value only (independent of level and latitude)

        icount=icount+1
        read(nulstat,*,iostat=ios,err=10,end=10) chm_std%std1(icount)

      else if (chm_std%n_lvl(jelm).eq.1.and.chm_std%n_lat(jelm).gt.1) then

        !      Value dependent on latitude only

        ! Read reference latitudes (must be in order of increasing size)

        read(nulstat,*,iostat=ios,err=10,end=10)                      &
             chm_std%lat(icount+1:icount+chm_std%n_lat(jelm))

        ! Read OER-related values

        read(nulstat,*,iostat=ios,err=10,end=10)                 &
             chm_std%std1(icount+1:icount+chm_std%n_lat(jelm))

        icount=icount+chm_std%n_lat(jelm)

      else if (chm_std%n_lvl(jelm).gt.1.and.chm_std%n_lat(jelm).eq.1) then

        ! Value dependent on vertical level only

        do jlev=1,chm_std%n_lvl(jelm)
          icount=icount+1

          ! Read vertical level and OER-related value.

          read(nulstat,*,iostat=ios,err=10,end=10)                 &
               chm_std%levels(icount),chm_std%std1(icount)

        end do

      else if (chm_std%n_lvl(jelm).gt.1.and.chm_std%n_lat(jelm).gt.1) then

        ! Value dependent on vertical level and latitude

        ! Read reference latitudes (must be in order of increasing size)
        read(nulstat,*,iostat=ios,err=10,end=10)                      &
             chm_std%lat(icount+1:icount+chm_std%n_lat(jelm))
        ! write(*, '(10X,20F9.3)') chm_std%lat(icount+1:icount+chm_std%n_lat(jelm))

        do jlev=1,chm_std%n_lvl(jelm)

          ! Read vertical level and OER-related lat-dependent values.

          read(nulstat,*,iostat=ios,err=10,end=10)                   &
               chm_std%levels(icount+jlev),                           &
               chm_std%std1(icount+(jlev-1)*chm_std%n_lat(jelm)+1:icount+jlev*chm_std%n_lat(jelm))

        end do
        icount=icount+chm_std%n_lat(jelm)*chm_std%n_lvl(jelm)
      end if
    end do STNIDLOOP

10  if (ios.gt.0) then
      WRITE(*,*) 'File read error message number: ',ios
      CALL rti_abort('chm_read_obs_err_stddev_file: PROBLEM READING OBSERR STD DEV.')
    end if

    CLOSE(UNIT=NULSTAT)
    IERR=FCLOS(NULSTAT)

  end subroutine chm_read_obs_err_stddev_file

  !--------------------------------------------------------------------------
  ! chm_obs_err_stddev_index
  !--------------------------------------------------------------------------
  subroutine chm_obs_err_stddev_index(CSTNID,NLEV,VARNO,ZLAT,ISTNID,JINT)
    !
    !:Purpose: To return the station ID and latitude indices corresponding to a
    !          measurement.
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in)  :: CSTNID ! station ID
    integer,          intent(in)  :: NLEV   ! number of levels
    integer,          intent(in)  :: VARNO  ! BUFR element number
    real(8),          intent(in)  :: ZLAT   ! latitude (radians)
    integer,          intent(out) :: ISTNID ! index of the sub-family (stnid) in chm_std
    integer,          intent(out) :: JINT   ! latitude index used for the interpolation

    ! Locals:
    integer                       :: JN,ibegin
    real(8)                       :: lat

    !  Important: Combination of STNID, BUFR element and number of vertical levels
    !             to determine association to the observations.

    !             Find stnid with same number of vertical levels and same BUFR element.
    !             Note: * in chm_std%stnids stands for a wildcard

    ISTNID=0
    DO JN=1,chm_std%n_stnid

       ! First compare STNID values allowing for * and blanks in
       ! chm_std%stnids(JN) as wildcards

       IF (utl_stnid_equal(chm_std%stnids(JN),CSTNID)) THEN
          IF ((NLEV.EQ.chm_std%n_lvl(JN) .OR. chm_std%source(JN).eq.2) .AND. VARNO.EQ.chm_std%element(JN)) THEN
             ISTNID=JN
             exit
          END IF
       END IF

    END DO

    IF (ISTNID.EQ.0) THEN
       write(*,*) 'chm_obs_err_stddev_index: Error std. dev. is unavailable for STNID ' // trim(CSTNID) // &
                  ' and NLEV = ' // trim(utl_str(NLEV)) // ' and VARNO = ' // trim(utl_str(VARNO))
       write(*,*)
       write(*,*) ' Contents of chm_std (n_stnid = ' // trim(utl_str(chm_std%n_stnid)) // '):'
       if (chm_std%n_stnid.gt.0) then
          write(*,'(A)') '  STNID                 BUFR     NLEVELS'
          do jn=1,chm_std%n_stnid
             write(*,'(2X,A,2X,I12,2X,I10)') chm_std%stnids(jn),chm_std%element(jn),chm_std%n_lvl(jn)
          end do
       end if
       write(*,*)
       call rti_abort('chm_obs_err_stddev_index: Check section I of the auxiliary file.')
    ELSE

       IF (chm_std%n_lat(ISTNID) .GT. 1) THEN

          ! Find latitude index for interpolation.
          ! Assuming increasing latitudes in chm_std%lat

          lat = zlat / MPC_RADIANS_PER_DEGREE_R8  ! radians to degrees

          ibegin=chm_std%ibegin(ISTNID)-1
          IF (lat .GE. chm_std%lat(ibegin+chm_std%n_lat(ISTNID))) THEN
             JINT=chm_std%n_lat(ISTNID)+1
          ELSE
             DO JINT=1,chm_std%n_lat(ISTNID)
                IF (lat .LE. chm_std%lat(ibegin+JINT)) exit
             END DO
          END IF

       END IF
    END IF

  end subroutine chm_obs_err_stddev_index

  !--------------------------------------------------------------------------
  ! chm_get_obs_err_stddev
  !--------------------------------------------------------------------------
  function chm_get_obs_err_stddev(cstnid,nlev,varno,zlat,zlon,idate,itime,zval,&
                                  zlev,ilev,ifirst) result(obs_err_stddev)
    !
    !:Purpose: To return the observational error std dev for a CH family
    !          measurement
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: CSTNID ! station ID
    integer,          intent(in) :: NLEV   ! number of levels
    integer,          intent(in) :: VARNO  ! BUFR number
    real(8),          intent(in) :: ZLAT   ! latitude (radians)
    real(8),          intent(in) :: ZLON   ! longitude (radians)
    integer,          intent(in) :: IDATE  ! date in YYYYMMDD format
    integer,          intent(in) :: ITIME  ! time in HHMM format
    real(8),          intent(in) :: ZVAL   ! observation values
    real(8),          intent(in) :: ZLEV   ! vertical coordinate value
    integer,          intent(in) :: ILEV   ! observation number in the profile
    logical,          intent(in) :: IFIRST ! true:  first call for a profile
    ! Result:
    real(8)  :: obs_err_stddev

    ! Locals:
    real(8) :: wgt,zwb,sigma
    integer :: ibegin,JLEV,JN,stat
    integer, save :: ISTNID,JINT

    ! If this call is for the first level for this measurement, get
    ! the station ID and latitude indices corresponding to this measurement
    if (ifirst) call chm_obs_err_stddev_index(CSTNID,NLEV,VARNO,ZLAT,ISTNID,JINT)

    ! Get weighting of error std. dev. if required

    if (chm_std%std_type(ISTNID).gt.2 .or. &
       (chm_std%source(ISTNID).eq.0 .and. chm_std%std_type(ISTNID).eq.0)) then

       IF (chm_std%n_lvl(ISTNID) .GT. 1) THEN

          ! Find nearest vertical level (no interpolation)

          zwb=1.E10
          ibegin=chm_std%ibegin(ISTNID)-1
          DO JN=1,chm_std%n_lvl(ISTNID)
             IF (zwb .GT. abs(ZLEV-chm_std%levels(ibegin+JN))) THEN
                JLEV=JN
                zwb=abs(ZLEV-chm_std%levels(ibegin+JN))
             END IF
          END DO
          JLEV=ibegin+(JLEV-1)*chm_std%n_lat(ISTNID)+1
       ELSE
          JLEV=chm_std%ibegin(ISTNID)
       END IF

       IF (chm_std%n_lat(ISTNID) .GT. 1) THEN

          ! Apply interpolation

          JLEV=JLEV+JINT-1
          ibegin=chm_std%ibegin(ISTNID)-1
          IF (JINT.EQ.1.OR.JINT.GT.chm_std%n_lat(ISTNID)) THEN
             wgt=chm_std%std1(JLEV)
          ELSE
             wgt=(chm_std%std1(JLEV-1)*(chm_std%lat(ibegin+JINT)-ZLAT)+ &
                  chm_std%std1(JLEV)*(ZLAT-chm_std%lat(ibegin+JINT-1)))/ &
                  (chm_std%lat(ibegin+JINT)-chm_std%lat(ibegin+JINT-1))
          END IF
       ELSE
          wgt=chm_std%std1(JLEV)
       END IF

    end if

    ! Set the error std. dev.

    IF (chm_std%source(ISTNID).EQ.0) THEN

       ! Set error standard deviations from scratch using content of
       ! previously read content of the auxiliary file.

       select case(chm_std%std_type(ISTNID))
       case(0)
          obs_err_stddev = wgt
       case(1)
          obs_err_stddev = max(chm_std%std3(ISTNID),chm_std%std2(ISTNID)*ZVAL)
       case(2)
          obs_err_stddev = sqrt(chm_std%std3(ISTNID)**2+(chm_std%std2(ISTNID)*ZVAL)**2)
       case(3)
          obs_err_stddev = min(chm_std%std3(ISTNID),max(chm_std%std2(ISTNID),wgt*ZVAL))
       case(4)
          obs_err_stddev = sqrt(chm_std%std2(ISTNID)**2+(wgt*ZVAL)**2)
       case default
          call rti_abort('chm_get_obs_err_stddev: std_type = ' // trim(utl_str(chm_std%std_type(ISTNID))) // &
               ' for STNID = ' // trim(CSTNID) // ' is not recognized.')
       end select

    ELSE

       ! Adjust error standard deviations read from observation file if requested.

       sigma = oss_obsdata_get_element(chm_std%obsStdDev(istnid), oss_obsdata_get_header_code(zlon,zlat,idate,itime,cstnid), ilev, stat_opt=stat)

       select case(stat)
       case(1)
          call rti_abort("chm_get_obs_err_stddev: No reports available for STNID = " // trim(cstnid) // &
                       ", nlev = " // trim(utl_str(nlev)) // ", varno = " // trim(utl_str(varno)))
       case(2)
          call rti_abort("chm_get_obs_err_stddev: Report not found for STNID = " // trim(cstnid) // &
                       ", nlev = " // trim(utl_str(nlev)) // ", varno = " // trim(utl_str(varno)))
       end select

       select case(chm_std%std_type(ISTNID))
       case(0)
          obs_err_stddev = sigma
       case(1)
          obs_err_stddev = max(chm_std%std3(ISTNID),chm_std%std2(ISTNID)*sigma)
       case(2)
          obs_err_stddev = sqrt(chm_std%std3(ISTNID)**2+(chm_std%std2(ISTNID)*sigma)**2)
       case(3)
          obs_err_stddev = min(chm_std%std3(ISTNID),max(chm_std%std2(ISTNID),wgt*sigma))
       case(4)
          obs_err_stddev = sqrt(chm_std%std2(ISTNID)**2+(wgt*sigma)**2)
       case default
          call rti_abort('chm_get_obs_err_stddev: std_type = ' // trim(utl_str(chm_std%std_type(ISTNID))) // &
               ' for STNID = ' // trim(CSTNID) // ' is not recognized.')
       end select

    END IF

  end function chm_get_obs_err_stddev

  !--------------------------------------------------------------------------
  ! chm_dealloc_obs_err_stddev
  !--------------------------------------------------------------------------
  subroutine chm_dealloc_obs_err_stddev
    !
    !:Purpose: To deallocate temporary storage space used for observation errors
    !          for the CH family.
    !
    implicit none

    ! Locals:
    integer :: istnid

    if (chm_std%n_stnid.eq.0) return

    if (allocated(chm_std%obsStdDev)) then
       do istnid=1,chm_std%n_stnid
          if (chm_std%source(istnid).ge.1) call oss_obsdata_dealloc(chm_std%obsStdDev(istnid))
       end do
       deallocate(chm_std%obsStdDev)
    end if

    if (allocated(chm_std%stnids))   deallocate(chm_std%stnids)
    if (allocated(chm_std%n_lvl))    deallocate(chm_std%n_lvl)
    if (allocated(chm_std%std_type)) deallocate(chm_std%std_type)
    if (allocated(chm_std%ibegin))   deallocate(chm_std%ibegin)
    if (allocated(chm_std%element))  deallocate(chm_std%element)
    if (allocated(chm_std%source))   deallocate(chm_std%source)
    if (allocated(chm_std%n_lat))    deallocate(chm_std%n_lat)
    if (allocated(chm_std%std1))     deallocate(chm_std%std1)
    if (allocated(chm_std%std2))     deallocate(chm_std%std2)
    if (allocated(chm_std%std3))     deallocate(chm_std%std3)
    if (allocated(chm_std%levels))   deallocate(chm_std%levels)
    if (allocated(chm_std%lat))      deallocate(chm_std%lat)

  end subroutine chm_dealloc_obs_err_stddev

  !--------------------------------------------------------------------------
  ! oer_getOceanDataParam_char
  !--------------------------------------------------------------------------
  function oer_getOceanDataParam_char(item, itemIndex) result(value)
    !
    !:Purpose: get character item value from oceanDataParams derived type
    !
    implicit none


    ! Arguments:
    character(len=*), intent(in) :: item      ! name of the parameter to get
    integer         , intent(in) :: itemIndex ! index of the ocean dataset
    ! Result:
    character(len=20) :: value

    select case(trim(item))
      case('dataType')
        value = oceanDataParams(itemIndex)%dataType
      case('instrument')
        value = oceanDataParams(itemIndex)%instrument
      case('sensor')
        value = oceanDataParams(itemIndex)%sensor
      case('sensorType')
        value = oceanDataParams(itemIndex)%sensorType
      case default
        call rti_abort('oer_getOceanDataParam_char: invalid item '//(trim(item)))
    end select

  end function oer_getOceanDataParam_char

  !--------------------------------------------------------------------------
  ! oer_getOceanDataParam_int
  !--------------------------------------------------------------------------
  function oer_getOceanDataParam_int(item, itemIndex_opt) result(value)
    !
    !:Purpose: get integer item value from oceanDataParams derived type
    !
    implicit none

    ! Arguments:
    character(len=*),  intent(in) :: item          ! name of the parameter to get
    integer, optional, intent(in) :: itemIndex_opt ! index of the ocean dataset (not needed for dataset counts)
    ! Result:
    integer :: value

    if (present(itemIndex_opt)) then
      select case(trim(item))
        case('codeType')
          value = oceanDataParams(itemIndex_opt)%codeType
        case('bufrCode')
          value = oceanDataParams(itemIndex_opt)%bufrCode
        case default
          call rti_abort('oer_getOceanDataParam_int: invalid item '//(trim(item)))
      end select
    else
      select case(trim(item))
        case('maxNumberOceanDatasets')
          value = maxNumberOceanDatasets
        case('numberOceanDatasets')
          value = numberOceanDatasets
        case default
          call rti_abort('oer_getOceanDataParam_int: invalid item '//(trim(item)))
      end select

    end if

  end function oer_getOceanDataParam_int

  !--------------------------------------------------------------------------
  ! oer_getOceanDataParam_R8
  !--------------------------------------------------------------------------
  function oer_getOceanDataParam_R8(item, itemIndex) result(value)
    !
    !:Purpose: get real(8) item value from oceanDataParams derived type
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: item      ! name of the parameter to get
    integer         , intent(in) :: itemIndex ! index of the ocean dataset
    ! Result:
    real(8) :: value

    select case(trim(item))
      case('dayError')
        value = oceanDataParams(itemIndex)%dayError
      case('nightError')
        value = oceanDataParams(itemIndex)%nightError
      case default
        call rti_abort('oer_getOceanDataParam_R8: invalid item '//(trim(item)))
    end select

  end function oer_getOceanDataParam_R8

end module obsErrors_mod
