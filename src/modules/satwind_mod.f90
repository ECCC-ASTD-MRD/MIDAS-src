
module satWind_mod
  ! MODULE satWind_mod (prefix='swd' category'=8. Low-level utilities and constants')
  !
  !:Purpose: utilities related to SW (AMV) data
  !
  use midasMpi_mod
  use mathPhysConstants_mod
  use obsSpaceData_mod
  use bufr_mod
  use timeCoord_mod
  use utilities_mod
  use runtimeInfo_mod
  use columnData_mod
  use varNameList_mod
  use message_mod

  implicit none
  save
  private

  ! public types
  public :: swd_obsBody, swd_structObsBody

  ! Public procedures
  public :: swd_init
  public :: swd_readSwqi
  public :: swd_detectModelCloud
  public :: swd_setHeightWithModelCloud
  public :: swd_allocate_obsBody
  public :: swd_deallocate_obsBody
  public :: swd_writeInfo

  ! Local variables
  logical :: swd_isInitialized = .false.
  integer, parameter :: maxSat = 99

  ! Namelist variables
  character(len=20) :: SWQI(maxSat)     ! the name of satellites to which QI will be applied
  character(len=20) :: SWAddThn(maxSat) ! the name of satellites to which additional thinning will be applied

  logical :: mdl_cld_sw                 ! use reassign AMV height adjustment scheme with model cloud information
  logical :: adjustWithOMP              ! determine whether to use the adjusted height by comparing new omp with the original omp
  real(8) :: pressure_upper_limit       ! upper limit to consider adjustment of AMV height
  real(8) :: pressure_lower_limit       ! lower limit to consider adjustment of AMV height
  real(8) :: cloud_water_limit          ! criteria to detect model cloud
  real(8) :: cloud_fraction_limit       ! criteria to detect model cloud
  real(8) :: height_adjust_ratio        ! the ratio to adjust the AMV height (e.g. 0: top, 0.5: middle, 1.0: bottom)
  character(len=20) :: satsw(maxSat)    ! the configuration for swd_detectModelCloud
  namelist /NAMCLDSW/ mdl_cld_sw, adjustWithOMP
  namelist /NAMCLDSW/ satsw, pressure_upper_limit, pressure_lower_limit, cloud_water_limit, cloud_fraction_limit, height_adjust_ratio

  type swd_structObsBody

    logical :: allocated = .false.

    logical, allocatable :: obsFLG(:)          ! indicate whether to use re-assigned height scheme
    logical, allocatable :: obsUseNewHeight(:) ! indicate whether to use the adjusted height
    real(8), allocatable :: obsPPP(:,:)        ! 1:re-assigned height, 2:model cloud top, 3:model cloud bottom
    integer, allocatable :: obsLYR(:,:)        ! Index of analysis/model level above re-assigned height of observation
    real(8), allocatable :: obsOMP(:,:)        ! OmP at the 1) re-assigned height, 2) model cloud top, 3) model cloud bottom

  end type swd_structObsBody

  ! public module variables
  type(swd_structObsBody) :: swd_obsBody
 
contains

  !--------------------------------------------------------------------------
  ! swd_init
  !--------------------------------------------------------------------------  
  subroutine swd_init()
    !
    !:Purpose: This subroutine reads the namelist section NAMCLDSW for this module.
    !

    ! Locals:
    integer :: ierr

    if (swd_isInitialized) then
      call msg('swd_init','already initialized', verb_opt=1, mpiAll_opt=.false.)
      return
    end if

    write(*,*) 'swd_init: starting'

    ! Set default values for namelist NAMCLDSW parameters
    mdl_cld_sw           = .false.
    adjustWithOMP        = .false.     ! determine whether to use the adjusted height by comparing the new omp and the original omp
    pressure_upper_limit = 70000.0     ! Upper limit for AMVs to be reassigned (Pa)
    pressure_lower_limit = 90000.0     ! Lower limit for AMVs to be reassigned (Pa)
    cloud_water_limit    = 1.0D-06     ! Criteria for model cloud detection using LWCR or IWCR (kg kg-1)
    cloud_fraction_limit = 0.01        ! Criteria for model cloud detection using CLDR (fraction)
    height_adjust_ratio  = 0.5         ! the rate to adjust the height
                                       ! (e.g., 0:top, 0.5:middle, 1.0:bottom)
    ! the name of satellite and the mode (DIAG or ADJUST)
    SATSW(:)  = ''
    SATSW(1)  ='METSAT8:DIAG'
    SATSW(2)  ='METSAT9:DIAG'
    SATSW(3)  ='METSAT10:DIAG'
    SATSW(4)  ='METSAT11:DIAG'
    SATSW(5)  ='HMWARI-8:DIAG'
    SATSW(6)  ='HMWARI-9:DIAG'
    SATSW(7)  ='GOES13:DIAG'
    SATSW(8)  ='GOES16:DIAG'
    SATSW(9)  ='GOES17:DIAG'
    SATSW(10) ='GOES18:DIAG'

    ! Read the namelist for SatWinds observations
    if (utl_isNamelistPresent('NAMCLDSW','./flnml')) then
      call utl_tmg_start(181,'low-level--readNML')
      read (utl_flnml, nml=NAMCLDSW, iostat=ierr)
      if (ierr /= 0) call utl_abort('swd_init: Error reading namelist')
      if (mmpi_myid == 0) write(*,nml=NAMCLDSW)
      call utl_tmg_stop(181)
    else
      write(*,*)
      write(*,*) 'swd_init: NAMCLDSW is missing in the namelist. The default value will be taken.'
      write(*,nml=NAMCLDSW)
    end if

    if (.not. mdl_cld_sw) then
      Write (*,*) 'swd_init: MDL_CLD_SW set FALSE. Exiting'
      return
    end if

    swd_isInitialized = .true.
    write(*,*) 'swd_init: Done'

  end subroutine swd_init

  !--------------------------------------------------------------------------
  ! swd_readSwqi
  !--------------------------------------------------------------------------
  subroutine swd_readSwqi(SWname,QIvalue,SWAddThn_opt)
    !
    !:Purpose: read NAMSW block in the namelist
    !
    implicit none

    ! Arguments:
    character(len=*), allocatable,           intent(out) :: SWname(:)       ! the name of satellite
    character(len=*), allocatable,           intent(out) :: QIvalue(:)      ! Quality Indicator (QI) for AMV
    character(len=*), allocatable, optional, intent(out) :: SWAddThn_opt(:) ! the name of satellites for additional thinning

    ! Locals:
    integer :: ierr
    integer :: nsats, isat
    character(len=20), allocatable :: SWQIArray(:)

    namelist /NAMSW/ SWQI, SWAddThn

    ! Defeault values for namelist variables
    SWQI(:)  = ''
    SWQI(1)  = 'METSAT7:qi1'
    SWQI(2)  = 'METSAT8:qi1'
    SWQI(3)  = 'METSAT9:qi1'
    SWQI(4)  = 'METSAT10:qi1'
    SWQI(5)  = 'METSAT11:qi1'
    SWQI(6)  = 'HMWARI-8:qi1'
    SWQI(7)  = 'HMWARI-9:qi1'
    SWQI(8)  = 'GOES13:qi1'
    SWQI(9)  = 'GOES15:qi1'
    SWQI(10) = 'GOES16:qi2'
    SWQI(11) = 'GOES17:qi2'
    SWQI(12) = 'GOES18:qi2'
    SWQI(13) = 'NOAA15:qi1'
    SWQI(14) = 'NOAA16:qi1'
    SWQI(15) = 'NOAA18:qi1'
    SWQI(16) = 'NOAA19:qi1'
    SWQI(17) = 'NOAA20:qi1'
    SWQI(18) = 'NOAA21:qi1'
    SWQI(19) = 'NPP:qi1'
    SWQI(20) = 'AQUA:qi1'
    SWQI(21) = 'TERRA:qi1'
    SWQI(22) = 'METOP-1:qi1'
    SWQI(23) = 'METOP-2:qi1'
    SWQI(24) = 'METOP-3:qi1'
    SWQI(25) = 'METOP1-3:qi1'
    SWQI(26) = 'GEO-POL:qi1'

    SWAddThn(:) = ''

    ! Read the namelist for SatWinds observations
    if (utl_isNamelistPresent('NAMSW','./flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml=NAMSW, iostat=ierr)
      if (ierr /= 0) call rti_abort('swd_readSwqi: Error reading NAMSW namelist')
      call rti_tmg_stop(181)
    else
      write(*,*)
      write(*,*) 'swd_readSwqi: Namelist block NAMSW is missing in the namelist.'
      write(*,*) '              The default value will be taken.'
    end if
    if (mmpi_myid == 0) write(*,nml=NAMSW)

    nsats = getNumSats(maxSat,SWQI)
    allocate(SWname(nsats))
    allocate(QIvalue(nsats))
    do isat = 1, nsats
      call utl_splitString(SWQI(isat),':',SWQIArray)
      SWname(isat) = SWQIArray(1)
      QIvalue(isat) = SWQIArray(2)
      deallocate(SWQIArray)
    end do

    if (present(SWAddThn_opt)) then
      nsats = getNumSats(maxSat,SWAddThn)
      if ( nsats /= 0 ) then
        if (allocated(SWAddThn_opt)) deallocate(SWAddThn_opt)
        allocate(SWAddThn_opt(nsats))
        do isat = 1, nsats
          SWAddThn_opt(isat) = SWAddThn(isat)
        end do
      end if
    end if

  end subroutine swd_readSwqi

  !--------------------------------------------------------------------------
  ! swd_setHeightWithModelCloud
  !--------------------------------------------------------------------------
  subroutine swd_detectModelCloud(columnhr,obsSpaceData)
    !
    !:Purpose: Detect model clouds using model cloud information
    !
    implicit none

    !:Arguments
    type(struct_columnData), intent(in)    :: columnhr
    type(struct_obs),        intent(inout) :: obsSpaceData

    !:Locals
    integer :: headerIndex
    integer :: bodyIndex, bodyIndex_u, bodyIndex_v
    integer :: imet, ter_mer
    integer :: n_amv, count, count_total, count_u, count_v, num_groups
    integer :: obsAss, obsVco, obsVnm
    integer :: ilowlvl_M, ilowlvl_T, nlv_M, nlv_T
    integer :: levIndex, JDATA, nlev, layerIndex1, layerIndex2, layerIndex3, bufrCode
    integer :: satIndex, satTotal, satnameIndex
    integer :: levIndexTop(9), levIndexBottom(9), group_lengths(9)

    real(8)          :: zlat, zlon, obsPress, newObsPress, pressure, modPressBottom, modPressTop, modPressAdjust
    real(8)          :: ZPT
    real(8), pointer :: clw(:)           ! pointer to get LWCR
    real(8), pointer :: ciw(:)           ! pointer to get IWCR
    real(8), pointer :: cloudFraction(:) ! pointer to get CLDR
    real(8), pointer :: ctt(:)           ! pointer to get TT
    real(8), pointer :: ctd(:)           ! pointer to get TD
    real(8), pointer :: ces(:)           ! pointer to get ES

    character(len=200)             :: strdummy
    character(len=9)               :: stnId
    character(len=4)               :: varLevel
    character(len=20)              :: reassign_method
    character(len=20), allocatable :: satmethod(:)  ! method to be used for swd_setHeightWithModelCloud (diag or adjust)
    character(len=20), allocatable :: satname(:)    ! the list of satellite for swd_setHeightWithModelCloud
    character(len=20), allocatable :: satswArray(:)


    logical, allocatable :: model_cloud(:)
    logical :: found_u, found_v, print_debug, add_vars

    print_debug  = .false.
    add_vars     = .false.

    n_amv        = 0

    if (.not. mdl_cld_sw) then
      Write (*,*) 'swd_detectModelCloud: MDL_CLD_SW set FALSE. Exiting'
      return
    else
      Write (*,*) "Entering subroutine swd_detectModelCloud"
    end if

    ! initialization
    call swd_allocate_obsBody(obsSpaceData)

    call obs_set_current_body_list( obsSpaceData, 'SW' )

    ! get satellite for reassignment
    satTotal = getNumSats(maxSat,SATSW)
    allocate(satname(satTotal))
    allocate(satmethod(satTotal))
    do satIndex = 1, satTotal
      call utl_splitString(satsw(satIndex),':',satswArray)
      satname(satIndex)   = satswArray(1)
      satmethod(satIndex) = satswArray(2)
      deallocate(satswArray)
    end do

    ! get model level information
    nlv_M = col_getNumLev(columnhr,'MM')
    nlv_T = col_getNumLev(columnhr,'TH')

    if (  col_getPressure(columnhr,1,1,'TH') < col_getPressure(columnhr,nlv_T,1,'TH') ) then
      ilowlvl_M = nlv_M
      ilowlvl_T = nlv_T
    else
      ilowlvl_M = 1
      ilowlvl_T = 1
    end if

    allocate(clw(nlv_T))
    allocate(ciw(nlv_T))
    allocate(cloudFraction(nlv_T))
    allocate(model_cloud(nlv_T))
    if (add_vars) then
      allocate(ctt(nlv_T))
      allocate(ctd(nlv_T))
      allocate(ces(nlv_T))
    end if

    count_total = 0
    count_u     = 0
    count_v     = 0
    count       = 0

    BODYUV : do

      bodyIndex = obs_getBodyIndex(obsSpaceData)
      if ( bodyIndex < 0 ) exit BODYUV

      count_total = count_total + 1
      newObsPress = MPC_missingValue_R4

      ! Only process pressure level observations flagged to be assimilated
      obsAss = obs_bodyElem_i ( obsSpaceData, OBS_ASS, bodyIndex )
      obsVco = obs_bodyElem_i ( obsSpaceData, OBS_VCO, bodyIndex )

      if( obsAss /= obs_assimilated .or. obsVco /= 2 ) cycle BODYUV

      headerIndex = obs_bodyElem_i( obsSpaceData, OBS_HIND, bodyIndex )

      obsVnm   = obs_bodyElem_i( obsSpaceData, OBS_VNM, bodyIndex )
      obsPress = obs_bodyElem_r( obsSpaceData, OBS_PPP, bodyIndex )

      zlat    = obs_headElem_r(obsSpaceData,OBS_LAT,headerIndex)*MPC_DEGREES_PER_RADIAN_R8
      zlon    = obs_headElem_r(obsSpaceData,OBS_LON,headerIndex)*MPC_DEGREES_PER_RADIAN_R8
      imet    = obs_headElem_i(obsSpaceData,OBS_SWMT,headerIndex) ! 1:'IR', 2:'VIS', 3:'WV'              BURP 2023  METH. CALCUL DES VENTS DERIVES SATELLITE
      ter_mer = obs_headElem_i(obsSpaceData,OBS_STYP,headerIndex)
      stnId   = obs_elem_c (obsSpaceData,'STID' ,headerIndex) ! Satellite ID

      if (imet  > 3) imet = 3

      found_u = .false.
      found_v = .false.

      ! apply criteria
      satnameIndex = utl_findloc(satname,stnId(2:))
      if ( satnameIndex == 0 ) cycle BODYUV
      if ( obsPress < pressure_upper_limit) cycle BODYUV ! above the upper limit pressure
      if ( obsPress > pressure_lower_limit) cycle BODYUV ! below the lower limit pressure
      if ( imet == 3 )    cycle BODYUV
      if ( ter_mer == 1 ) cycle BODYUV ! only over ocean

      ! define the method to use for a satellite
      reassign_method = satmethod(satnameIndex)

      if ( obsVnm == BUFR_NEUU ) then
        bodyIndex_u = bodyIndex
        found_u = .true.
        count_u = count_u + 1
      else ! obsVnm == BUFR_NEVV
        bodyIndex_v = bodyIndex
        found_v = .true.
        count_v = count_v + 1
      end if

      clw           => col_getColumn(columnhr, headerIndex, 'LWCR')
      ciw           => col_getColumn(columnhr, headerIndex, 'IWCR')
      cloudFraction => col_getColumn(columnhr, headerIndex, 'CLDR')
      if (add_vars) then
        ctt => col_getColumn(columnhr, headerIndex, 'TT')
        ctd => col_getColumn(columnhr, headerIndex, 'TD')
        ces => col_getColumn(columnhr, headerIndex, 'ES')
      end if

      model_cloud(:) = .false.
      ! loop to find out layers of model cloud
      LOOP_col: do levIndex = nlv_T, 1, -1 ! from bottom to top

        pressure = col_getPressure(columnhr, levIndex, headerIndex, 'TH')

        if (pressure > pressure_upper_limit ) then
          if ( ( clw(levIndex) > cloud_water_limit .or. ciw(levIndex) > cloud_water_limit ) .and. &
               ( cloudFraction(levIndex) > cloud_fraction_limit ) ) then
            model_cloud(levIndex) = .true.
          end if
        else
          exit LOOP_col
        end if

      end do LOOP_col

      ! cehck how many clouds
      call consecutive_true_lengths(model_cloud, levIndexBottom, levIndexTop, group_lengths, num_groups)

      ! find out model cloud top and bottom, and adjusted height when there is only one cloud layer whose thickness is more than 3 model levels
      if (num_groups == 1 .and. (group_lengths(1)) > 2 ) then

<<<<<<< HEAD
            if ( ( clw(levIndex) > cloud_water_limit .or. ciw(levIndex) > cloud_water_limit ) .and. &
                 ( cloudFraction(levIndex) > cloud_fraction_limit ) ) then
              model_cloud(levIndex) = .true.
            end if

          else

            exit LOOP_col

          end if

        end do LOOP_col

        ! check how many clouds
        call consecutive_true_lengths(model_cloud, levIndexBottom, levIndexTop, group_lengths, num_groups)

        ! find out model cloud top and bottom, and adjusted height when there is only one cloud layer whose thickness is more than 3 model levels
        if (num_groups == 1 .and. (group_lengths(1)) > 2 ) then

          modPressBottom = col_getPressure(columnhr, levIndexBottom(1), headerIndex, 'TH')
          modPressTop    = col_getPressure(columnhr, levIndexTop(1), headerIndex, 'TH')
          modPressAdjust = (1.0-height_adjust_ratio) * modPressTop + &
=======
        modPressBottom = col_getPressure(columnhr, levIndexBottom(1), headerIndex, 'TH')
        modPressTop    = col_getPressure(columnhr, levIndexTop(1), headerIndex, 'TH')
        modPressAdjust = (1.0-height_adjust_ratio) * modPressTop + &
>>>>>>> 69e491c58 (Issue #1047: reflecting suggestions from code review (2))
                                height_adjust_ratio  * modPressBottom

        ! if AMV height is higher than model cloud top (i.e. pressure is lower)
        if ( obsPress < modPressTop ) then

          count = count + 1

          select case (trim(reassign_method))
          case ('ADJUST')
            newObsPress = modPressAdjust
          case ('DIAG')
            ! diagnostic model to get model cloud informaiton without height adjustment
            newObsPress = obsPress
          case default
            call utl_abort('swd_setHeightWithModelCloud: Unsupported reassign method ' // trim(reassign_method) // 'select DIAG or ADJUST')
          end select

          if (add_vars) then
            write(*,'(A10,A10,2x,I8,243(F9.2,2x))') 'Profiles', stnId, headerIndex, ctt, ctd, ces
          end if

          if (found_u) then
            swd_ObsBody%obsFLG(bodyIndex_u)   = .true.
            swd_ObsBody%obsPPP(1,bodyIndex_u) = newObsPress
            swd_ObsBody%obsPPP(2,bodyIndex_u) = modPressTop
            swd_ObsBody%obsPPP(3,bodyIndex_u) = modPressBottom
          end if
          if (found_v) then
            swd_ObsBody%obsFLG(bodyIndex_v)   = .true.
            swd_ObsBody%obsPPP(1,bodyIndex_v) = newObsPress
            swd_ObsBody%obsPPP(2,bodyIndex_v) = modPressTop
            swd_ObsBody%obsPPP(3,bodyIndex_v) = modPressBottom
          end if

          ! find layer, obsLYR2, for vertical interpolation using obsPPP2
          if (found_u) JDATA = bodyIndex_u
          if (found_v) JDATA = bodyIndex_v
          bufrCode = obs_bodyElem_i(obsSpaceData,OBS_VNM ,JDATA)
          varLevel = vnl_varLevelFromVarnum(bufrCode)
          layerIndex1 = 1
          layerIndex2 = 1
          layerIndex3 = 1
          nlev=COL_GETNUMLEV(columnhr,varLevel)
          do levIndex = 2,NLEV - 1
            ZPT = col_getPressure(columnhr,levIndex,headerIndex,varLevel)
            if ( newObsPress    > ZPT ) layerIndex1 = levIndex
            if ( modPressTop    > ZPT ) layerIndex2 = levIndex
            if ( modPressBottom > ZPT ) layerIndex3 = levIndex
          end do
          swd_ObsBody%obsLYR(1,bodyIndex) = layerIndex1
          swd_ObsBody%obsLYR(2,bodyIndex) = layerIndex2
          swd_ObsBody%obsLYR(3,bodyIndex) = layerIndex3

          if (print_debug) then
            if (found_u) then
              write(strDummy,'(A10,A10,2(I8,2x),4(F9.2,2x))') 'mdlcld0U', stnId, headerIndex, bodyIndex_u, zlat, zlon, obsPress/100., newObsPress/100., modPressBottom, modPressTop
              call msg('swd_detectModelCloud', strDummy, verb_opt=3)
            end if
            if (found_v) then
              write(strDummy,'(A10,A10,2(I8,2x),4(F9.2,2x))') 'mdlcld0V', stnId, headerIndex, bodyIndex_v, zlat, zlon, obsPress/100., newObsPress/100., modPressBottom, modPressTop
              call msg('swd_detectModelCloud', strDummy, verb_opt=3)
            end if
          end if

        end if

      end if

      nullify(cloudFraction)
      nullify(ciw)
      nullify(clw)

    end do BODYUV

    write(*,*) 'The number of AMVs reassigned ', count, ' of ', count_total, ' ', count_u, ' ', count_v
    call msg('swd_detectModelCloud', strDummy, verb_opt=3)

    deallocate(satname)
    deallocate(satmethod)

  contains

    subroutine consecutive_true_lengths(arr, starts, ends, lengths, count)
      !
      !:Purpose: calculate the lengths, starting indices, and ending indices of consecutive true values in a logical array.
      !
      implicit none

      ! Arguments:
      logical, intent(in)  :: arr(:)     ! Input array
      integer, intent(out) :: lengths(:) ! Array storing the length of each true segment
      integer, intent(out) :: starts(:)  ! Array storing the upper index of each true segment
      integer, intent(out) :: ends(:)    ! Array storing the lower index of each true segment
      integer, intent(out) :: count      ! Total number of true segments found

      ! Locals:
      integer :: i, start_idx, end_idx
      integer :: arrSize, dimSize

      arrSize = size(arr)
      dimSize = size(lengths)

      count      = 0
      start_idx  = -1
      end_idx    = -1
      starts(:)  = -1
      ends(:)    = -1
      lengths(:) = -1

      do i = arrSize, 1, -1

        if (arr(i)) then
          if (start_idx == -1) then
            start_idx = i
          end if
          end_idx = i
        else
          if (start_idx /= -1) then
            count          = count + 1
            if (count > dimSize) then
              call utl_abort('consecutive_true_lengths: there are too many true segments')
            end if
            starts(count)  = start_idx
            ends(count)    = end_idx
            lengths(count) = start_idx - end_idx + 1
            start_idx      = -1
            end_idx        = -1
          end if
        end if
      end do

      if (start_idx /= -1) then
        count          = count + 1
        if (count > dimSize) then
          call utl_abort('consecutive_true_lengths: there are too many true segments')
        end if
        starts(count)  = start_idx
        ends(count)    = end_idx
        lengths(count) = start_idx - end_idx + 1
      end if

    end subroutine consecutive_true_lengths

  end subroutine swd_detectModelCloud

  !--------------------------------------------------------------------------
  ! swd_setHeightWithModelCloud
  !--------------------------------------------------------------------------
  subroutine swd_setHeightWithModelCloud(obsSpaceData,destObsColumn_opt)
    !
    !:Purpose: Reassign the height of AMVs using model cloud information
    !
    implicit none

    !:Arguments
    type(struct_obs),  intent(inout) :: obsSpaceData
    integer, optional, intent(in)    :: destObsColumn_opt ! column where result stored, default is OBS_OMP

    !:Locals
    integer :: bodyIndex, headerIndex
    integer :: destObsColumn

    if (mdl_cld_sw) then
      Write (*,*) "Entering subroutine swd_setHeightWithModelCloud"
    else
      Write (*,*) 'swd_setHeightWithModelCloud: MDL_CLD_SW set FALSE. Exiting'
      return
    end if

    if (.not. swd_ObsBody%allocated) then
      write (*,*) 'swd_setHeightWithModelCloud: swd_ObsBody is not allocated. Exiting'
      return
    end if

    if (present(destObsColumn_opt)) then
      destObsColumn = destObsColumn_opt
    else
      destObsColumn = OBS_OMP
    end if

    ! Seelct SW
    call obs_set_current_body_list( obsSpaceData, 'SW' )

    BODYUV : do

      bodyIndex   = obs_getBodyIndex(obsSpaceData)
      if ( bodyIndex < 0 ) exit BODYUV

      headerIndex = obs_bodyElem_i( obsSpaceData, OBS_HIND, bodyIndex )

      if (swd_obsBody%obsFLG(bodyIndex)) then
        if (.not. adjustWithOMP) then
          ! use new height without considering OMP
          swd_obsBody%obsUseNewHeight(bodyIndex) = .true.
          call obs_bodySet_r(obsSpaceData,destObsColumn,bodyIndex,swd_obsBody%obsOMP(1,bodyIndex))
        else
          ! use the adjusted height only if the new OMP is smaller than the original OMP
          if (abs(swd_obsBody%obsOMP(1,bodyIndex)) < abs(obs_bodyElem_r(obsSpaceData,destObsColumn,bodyIndex))) then
            swd_obsBody%obsUseNewHeight(bodyIndex) = .true.
            call obs_bodySet_r(obsSpaceData,destObsColumn,bodyIndex,swd_obsBody%obsOMP(1,bodyIndex))
          end if
        end if
      end if

      ! print out auxiliary information for AMV height reassignement routine
      if (swd_ObsBody%obsFLG(bodyIndex)) then
          call swd_writeInfo(obsSpaceData,headerIndex,bodyIndex,destObsColumn)
      end if

    end do BODYUV

  end subroutine swd_setHeightWithModelCloud

  !--------------------------------------------------------------------------
  ! swd_allocate_obsBody
  !--------------------------------------------------------------------------
  subroutine swd_allocate_obsBody(obsSpaceData)
    !
    !:Purpose: initialize variablese used in swd_setHeightWithModelCloud
    !

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData

    ! Locals:
    integer :: bodyIndexFirstSW, bodyIndexLastSW
    integer :: bodyIndex

    bodyIndexFirstSW = -1
    call obs_set_current_body_list(obsSpaceData, 'SW')

    BODY: do

      bodyIndex = obs_getBodyIndex(obsSpaceData)
      if (bodyIndex < 0) exit BODY

      if (bodyIndexFirstSW == -1) bodyIndexFirstSW = bodyIndex
      bodyIndexLastSW = bodyIndex

    end do BODY

    write(*,*) 'swd_allocate_obsBody', bodyIndexFirstSW, bodyIndexLastSW

    if (bodyIndexFirstSW == -1) then
      write(*,*) 'swd_allocate_obsBody: No SW data exiting...'
      return
    end if

    allocate(swd_ObsBody%obsFLG(bodyIndexFirstSW:bodyIndexLastSW))
    allocate(swd_ObsBody%obsUseNewHeight(bodyIndexFirstSW:bodyIndexLastSW))
    allocate(swd_ObsBody%obsPPP(3,bodyIndexFirstSW:bodyIndexLastSW))
    allocate(swd_ObsBody%obsLYR(3,bodyIndexFirstSW:bodyIndexLastSW))
    allocate(swd_ObsBody%obsOMP(3,bodyIndexFirstSW:bodyIndexLastSW))

    swd_ObsBody%allocated = .true.

    ! initialization
    swd_ObsBody%obsFLG(:)          = .false.
    swd_obsBody%obsUseNewHeight(:) = .false.

    swd_ObsBody%obsPPP(:,:) = MPC_missingValue_R8
    swd_ObsBody%obsLYR(:,:) = MPC_missingValue_INT
    swd_ObsBody%obsOMP(:,:) = MPC_missingValue_R8

  end subroutine swd_allocate_obsBody

  !--------------------------------------------------------------------------
  ! swd_deallocate_obsBody
  !--------------------------------------------------------------------------
  subroutine swd_deallocate_obsBody()

    implicit none

    deallocate(swd_ObsBody%obsFLG)
    deallocate(swd_ObsBody%obsUseNewHeight)
    deallocate(swd_ObsBody%obsPPP)
    deallocate(swd_ObsBody%obsLYR)
    deallocate(swd_ObsBody%obsOMP)

    swd_ObsBody%allocated = .false.

  end subroutine swd_deallocate_obsBody

  !--------------------------------------------------------------------------
  ! swd_writeInfo
  !--------------------------------------------------------------------------
  subroutine swd_writeInfo(obsSpaceData,headerIndex,bodyIndex,destObsColumn)
  
    implicit none

    ! Arguments
    type(struct_obs), intent(in) :: obsSpaceData
    integer,          intent(in) :: headerIndex
    integer,          intent(in) :: bodyIndex
    integer,          intent(in) :: destObsColumn

    ! Locals:
    character(len=200) :: strDummy
    integer            :: obsdate, obsTime, obsStepIndex
    real(8)            :: obsStepIndex_r8

    ! find time difference
    obsDate = obs_headElem_i(obsSpaceData, OBS_DAT, headerIndex)
    obsTime = obs_headElem_i(obsSpaceData, OBS_ETM, headerIndex)
    call tim_getStepObsIndex(obsStepIndex_r8, tim_getDatestamp(), &
                                obsDate, obsTime, tim_nstepobs)
    obsStepIndex = nint(obsStepIndex_r8)
    write(strDummy, '(A12,1x,A9,1x,2(I8,1x),I2,1x,7(F7.2,1x),4(G0.15,1x),2L2,1x,I4)') 'model_cloud:', &
                                    obs_elem_c(obsSpaceData,'STID',headerIndex), &
                                    headerIndex, bodyIndex, obsStepIndex, &
                                    obs_headElem_r(obsSpaceData,OBS_LAT,headerIndex)*MPC_DEGREES_PER_RADIAN_R8, &
                                    obs_headElem_r(obsSpaceData,OBS_LON,headerIndex)*MPC_DEGREES_PER_RADIAN_R8, &
                                    obs_bodyElem_r(obsSpaceData,OBS_VAR,bodyIndex), &
                                    obs_bodyElem_r(obsSpaceData,OBS_PPP,bodyIndex)/100., &
                                    swd_ObsBody%obsPPP(1,bodyIndex)/100., swd_ObsBody%obsPPP(2,bodyIndex)/100., swd_ObsBody%obsPPP(3,bodyIndex)/100., &
                                    obs_bodyElem_r(obsSpaceData,OBS_OMP,bodyIndex), &
                                    swd_ObsBody%obsOMP(1,bodyIndex), swd_Obsbody%obsOMP(2,bodyIndex), swd_ObsBody%obsOMP(3,bodyIndex), &
                                    swd_ObsBody%obsFLG(bodyIndex), swd_ObsBody%obsUseNewHeight(bodyIndex), &
                                    destObsColumn
    call msg('swd_writeInfo', strDummy, verb_opt=msg_ALWAYS)

  end subroutine

  !--------------------------------------------------------------------------
  ! getNumSats
  !--------------------------------------------------------------------------
  integer function getNumSats(maxSat,vars)
    !
    !:Purpose: count the number of satellites, i.e. count the number of non ''
    !
    implicit none

    ! Arguments:
    integer,          intent(in) :: maxSat       ! the maximum number of satellite
    character(len=*), intent(in) :: vars(maxSat) ! array of character strings to be counted

    ! Locals:
    integer                       :: satIndex

    getNumSats = 0

    satLoop: do satIndex = 1, maxSat
      if (trim(vars(satIndex)) == '') then
        exit satLoop
      else
        getNumSats = getNumSats + 1
      end if
    end do satLoop

  end function getNumSats

end module satWind_mod
