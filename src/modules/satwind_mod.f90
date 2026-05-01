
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

  implicit none
  save
  private

  ! public types
  public :: struct_swdObsBody

  ! Public procedures
  public :: swd_readSwqi
  public :: swd_reassignHeightUsingModelCloud_sw
  public :: swd_allocate_obsBody
  public :: swd_deallocate_obsBody
  public :: swd_writeInfo
  public :: getNumSats

  ! Constants (private)
  integer, parameter :: maxSat = 99

  ! Namelist variables
  character(len=20) :: SWQI(maxSat)     ! the name of satellites to which QI will be applied
  character(len=20) :: SWAddThn(maxSat) ! the name of satellites to which additional thinning will be applied

  logical :: mdl_cld_sw                 ! use reassign AMV height adjustment scheme with model cloud information
  real(8) :: pressure_upper_limit       ! upper limit to consider adjustment of AMV height
  real(8) :: pressure_lower_limit       ! lower limit to consider adjustment of AMV height
  real(8) :: cloud_water_limit          ! criteria to detect model cloud
  real(8) :: cloud_fraction_limit       ! criteria to detect model cloud
  real(8) :: height_adjust_ratio        ! the ratio to adjust the AMV height (e.g. 0: top, 0.5: middle, 1.0: bottom)
  character(len=20) :: satsw(maxSat)    ! the configuration for swd_reassignHeightUsingModelCloud_sw

  type struct_swdObsBody

      logical :: allocated = .false.

      logical, dimension(:), allocatable :: obsFLG  ! indicate whether to use re-assigned height

      real(8), dimension(:), allocatable :: obsPPP2 ! re-assigned height
      real(8), dimension(:), allocatable :: obsPPP3 ! model cloud top height
      real(8), dimension(:), allocatable :: obsPPP4 ! model cloud bottom height

      integer, dimension(:), allocatable :: obsLYR2 ! Index of analysis/model level above re-assigned
                                                     ! height of observ'n
      !integer, dimension(:), allocatable :: obsLYR3
      !integer, dimension(:), allocatable :: obsLYR4

      real(8), dimension(:), allocatable :: obsOMP2   ! OmP at the re-assigned height
      !real(8), dimension(:), allocatable :: obsOMP3   ! Omp at model cloud top height
      !real(8), dimension(:), allocatable :: obsOMP4   ! Omp at model cloud bottom height

  end type struct_swdObsBody

contains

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
  ! swd_reassignHeightUsingModelCloud_sw
  !--------------------------------------------------------------------------
  subroutine swd_reassignHeightUsingModelCloud_sw(columnhr,obsSpaceData, swdObsBody)
    !
    ! reassign the height of AMVs that satisfied conditions below:
    !  - over ocean
    !  - AMV height lower than specified height (default: 700 hPa)
    !  - AMVs placed above the model cloud top
    !  - the model cloud is defined by considering three variables: IWCR, LWCR, CLDR
    !  - criteria:
    !     LWCR or IWCR > 10-6 kg kg-1
    !     CLDR         >    1 %
    !     cloud should exist three consecutive model levels
    !     model cloud top below specified height (default: 700 hPa)
    !     consider only one cloud wihtin a column (default: suface - 700 hPa)
    !
    ! Adjusted height:
    !  - the height of model top, middle and bottom (contoled by the namelist)

    implicit none

    type(struct_columnData), intent(in)    :: columnhr
    type(struct_obs),        intent(inout) :: obsSpaceData
    type(struct_swdObsBody), intent(inout) :: swdObsBody

    integer, parameter :: NLVLVALUE=5
    integer, parameter :: maxNumLevels=200

    integer :: headerIndex
    integer :: bodyIndex, bodyIndex_u, bodyIndex_v
    integer :: i_lev
    integer :: itrn, imet, ilsv, igav, ihav, ter_mer
    integer :: n_amv, clyr, count, count_total, count_u, count_v, num_groups
    integer :: i_ass, i_vco, i_vnm
    integer :: ierr, ilowlvl_M, ilowlvl_T, nlv_M, nlv_T
    integer :: start_indices(9), end_indices(9), group_lengths(9)
    integer :: levIndex, JDATA, nlev, IOBS, layerIndex, bufrCode
    integer :: i_sat, n_sat, i_satname

    real(8) :: zlat, zlon, zlev, new_zlev, pressure, mod_cld_bottom, mod_cld_top, mod_cld_adjust
    real(8) :: ZPT
    real(8), pointer :: clw(:), ciw(:), cloudFraction(:), ctt(:), ctd(:), ces(:)

    character(len=9)  :: stnId
    character(len=4)  :: varLevel
    character(len=20) :: reassign_method
    character(len=20), allocatable :: satmethod(:)  ! method to be used for swd_reassignHeightUsingModelCloud_sw (diag or adjust)
    character(len=20), allocatable :: satname(:)    ! the list of satellite for swd_reassignHeightUsingModelCloud_se
    character(len=20), allocatable :: satswArray(:)

    logical, allocatable :: model_cloud(:)
    logical :: found_u, found_v, print_debug, add_vars

    namelist /NAMCLDSW/ mdl_cld_sw
    namelist /NAMCLDSW/ satsw, pressure_upper_limit, pressure_lower_limit, cloud_water_limit, cloud_fraction_limit, height_adjust_ratio

    ! Set default values for namelist NAMCLDSW parameters
    mdl_cld_sw           = .false.
    pressure_upper_limit = 70000.0     ! Pa
    pressure_lower_limit = 90000.0     ! Pa
    cloud_water_limit    = 1.0D-06     ! 10-6 kg kg-1
    cloud_fraction_limit = 0.01        ! 1%
    height_adjust_ratio  = 0.5         ! how much the height to be lowered
                                       ! (e.g., 0:top, 0.5:middle, 1.0:bottom)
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

    print_debug  = .false.
    add_vars     = .false.

    n_amv        = 0

    Write (*,*) "Entering subroutine swd_reassignHeightUsingModelCloud_sw"

    ! Read the namelist for SatWinds observations
    if (utl_isNamelistPresent('NAMCLDSW','./flnml')) then
      call utl_tmg_start(181,'low-level--readNML')
      read (utl_flnml, nml=NAMCLDSW, iostat=ierr)
      if (ierr /= 0) call utl_abort('swd_reassignHeightUsingModelCloud_sw: Error reading namelist')
      if (mmpi_myid == 0) write(*,nml=NAMCLDSW)
      call utl_tmg_stop(181)
    else
      write(*,*)
      write(*,*) 'swd_reassignHeightUsingModelCloud_sw: NAMCLDSW is missing in the namelist. The default value will be taken.'
      write(*,nml=NAMCLDSW)
    end if

    if (.not. mdl_cld_sw) then
      Write (*,*) 'swd_reassignHeightUsingModelCloud_sw: MDL_CLD_SW set FALSE. Exiting'
      RETURN
    end if

    ! initialization
    call swd_allocate_obsBody(obsSpaceData,swdObsBody)

    call obs_set_current_body_list( obsSpaceData, 'SW' )

    ! get satellite for reassignment
    n_sat = getNumSats(maxSat,SATSW)
    allocate(satname(n_sat))
    allocate(satmethod(n_sat))
    do i_sat = 1, n_sat
      call utl_splitString(satsw(i_sat),':',satswArray)
      satname(i_sat)   = satswArray(1)
      satmethod(i_sat) = satswArray(2)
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
      new_zlev    = MPC_missingValue_R4

      ! Only process pressure level observations flagged to be assimilated
      i_ass = obs_bodyElem_i ( obsSpaceData, OBS_ASS, bodyIndex )
      i_vco = obs_bodyElem_i ( obsSpaceData, OBS_VCO, bodyIndex )

      if( i_ass /= obs_assimilated .or. i_vco /= 2 ) cycle BODYUV

      headerIndex    = obs_bodyElem_i( obsSpaceData, OBS_HIND, bodyIndex )

      i_vnm = obs_bodyElem_i( obsSpaceData, OBS_VNM, bodyIndex )
      zlev  = obs_bodyElem_r( obsSpaceData, OBS_PPP, bodyIndex )

      zlat  = obs_headElem_r(obsSpaceData,OBS_LAT,headerIndex)*MPC_DEGREES_PER_RADIAN_R8
      zlon  = obs_headElem_r(obsSpaceData,OBS_LON,headerIndex)*MPC_DEGREES_PER_RADIAN_R8
      !iqiv1 = obs_headelem_i(obsSpaceData,OBS_SWQ1,headerIndex) ! QI1
      !iqiv2 = obs_headelem_i(obsSpaceData,OBS_SWQ2,headerIndex) ! QI2
      imet  = obs_headElem_i(obsSpaceData,OBS_SWMT,headerIndex) ! 1:'IR', 2:'VIS', 3:'WV'
      ilsv  = obs_headElem_i(obsSpaceData,OBS_SWLS,headerIndex) ! land sea mask
      igav  = obs_headElem_i(obsSpaceData,OBS_SWGA,headerIndex) ! terrain type
      ihav  = obs_headElem_i(obsSpaceData,OBS_SWHA,headerIndex) ! hgt_mth
      ter_mer = obs_headElem_i(obsSpaceData,OBS_STYP,headerIndex)
      stnId = obs_elem_c (obsSpaceData,'STID' ,headerIndex) ! Satellite ID

      itrn = ilsv
      if (igav == 1) itrn = 2
      if (imet  > 3) imet = 3
      if (ihav /= 4) ihav = 1

      found_u = .false.
      found_v = .false.

      ! apply criteria
      i_satname = utl_findloc(satname,stnId(2:))
      if ( i_satname == 0 ) cycle BODYUV
      if ( zlev < pressure_upper_limit) cycle BODYUV ! above the upper limit pressure
      if ( zlev > pressure_lower_limit) cycle BODYUV ! below the lower limit pressure
      if ( imet == 3 )    cycle BODYUV
      if ( ter_mer == 1 ) cycle BODYUV ! only over ocean

      ! define the method to use for a satellite
      reassign_method = satmethod(i_satname)

      if ( i_vnm == BUFR_NEUU ) then

        bodyIndex_u = bodyIndex
        found_u = .true.
        count_u = count_u + 1

      else ! i_vnm == BUFR_NEVV

        bodyIndex_v = bodyIndex
        found_v = .true.
        count_v = count_v + 1

      end if

      if ( found_u .or. found_v ) then

        clw           => col_getColumn(columnhr, headerIndex, 'LWCR')
        ciw           => col_getColumn(columnhr, headerIndex, 'IWCR')
        cloudFraction => col_getColumn(columnhr, headerIndex, 'CLDR')
        if (add_vars) then
          ctt           => col_getColumn(columnhr, headerIndex, 'TT')
          ctd           => col_getColumn(columnhr, headerIndex, 'TD')
          ces           => col_getColumn(columnhr, headerIndex, 'ES')
        end if

        model_cloud(:) = .false.
        ! loop to find out layers of model cloud
        LOOP_col: do i_lev = nlv_T, 1, -1 ! from bottom to top

          clyr = i_lev ! nlv_T-i_lev+1
          pressure = col_getPressure(columnhr, clyr, headerIndex, 'TH')

          if (pressure > pressure_upper_limit ) then

            if ( ( clw(clyr) > cloud_water_limit .or. ciw(clyr) > cloud_water_limit ) .and. &
                 ( cloudFraction(clyr) > cloud_fraction_limit ) ) then
              model_cloud(i_lev) = .true.
            end if

          else

            exit LOOP_col

          end if

        end do LOOP_col

        ! cehck how many clouds
        call consecutive_true_lengths(model_cloud, size(start_indices), start_indices, end_indices, group_lengths, num_groups)

        ! find out model top, bottom, and adjusted height
        if (num_groups == 1 .and. (group_lengths(1)) > 2 ) then

          mod_cld_bottom = col_getPressure(columnhr, start_indices(1), headerIndex, 'TH')
          mod_cld_top    = col_getPressure(columnhr, end_indices(1),   headerIndex, 'TH')
          mod_cld_adjust = (1.0-height_adjust_ratio) * mod_cld_top + &
                                height_adjust_ratio  * mod_cld_bottom

          ! if AMV height is higher than nidel cloud top (i.e. pressure is lower)
          if ( zlev < mod_cld_top ) then

            count = count + 1

            select case (trim(reassign_method))
            case ('ADJUST')
              new_zlev = mod_cld_adjust
            case ('DIAG')
              ! do not adjust height but to get model cloud information
              new_zlev = zlev
            case default
              call utl_abort('swd_reassignHeightUsingModelCloud_sw: Unsupported reassign method ' // trim(reassign_method) // 'select DIAG or ADJUST')
            end select

            if (add_vars) then
              write(*,'(A10,A10,2x,I8,243(F9.2,2x))') 'Profiles', stnId, headerIndex, ctt, ctd, ces
            end if

            if (found_u) then
              swdObsBody%obsFLG(bodyIndex_u)  = .true.
              swdObsBody%obsPPP2(bodyIndex_u) = new_zlev
              swdObsBody%obsPPP3(bodyIndex_u) = mod_cld_top
              swdObsBody%obsPPP4(bodyIndex_u) = mod_cld_bottom
            end if
            if (found_v) then
              swdObsBody%obsFLG(bodyIndex_v)  = .true.
              swdObsBody%obsPPP2(bodyIndex_v) = new_zlev
              swdObsBody%obsPPP3(bodyIndex_v) = mod_cld_top
              swdObsBody%obsPPP4(bodyIndex_v) = mod_cld_bottom
            end if

            ! find layer, obsLYR2, for vertical interpolation using obsPPP2
            if (found_u) JDATA = bodyIndex_u
            if (found_v) JDATA = bodyIndex_v
            IOBS     = obs_bodyElem_i(obsSpaceData,OBS_HIND,JDATA)
            bufrCode = obs_bodyElem_i(obsSpaceData,OBS_VNM ,JDATA)
            varLevel = vnl_varLevelFromVarnum(bufrCode)
            layerIndex = 1
            nlev=COL_GETNUMLEV(columnhr,varLevel)
            do levIndex = 2,NLEV - 1
              ZPT = col_getPressure(columnhr,levIndex,IOBS,varLevel)
              if ( new_zlev > ZPT ) layerIndex = levIndex
            end do
            swdObsBody%obsLYR2(bodyIndex) = layerIndex

            if (print_debug) then
              if (found_u) write(*,'(A10,A10,2(I8,2x),4(F9.2,2x))') 'mdlcld0U', stnId, headerIndex, bodyIndex_u, zlat, zlon, zlev/100., new_zlev/100., mod_cld_bottom, mod_cld_top
              if (found_v) write(*,'(A10,A10,2(I8,2x),4(F9.2,2x))') 'mdlcld0V', stnId, headerIndex, bodyIndex_v, zlat, zlon, zlev/100., new_zlev/100., mod_cld_bottom, mod_cld_top
            end if

          end if

        end if

        nullify(cloudFraction)
        nullify(ciw)
        nullify(clw)

      end if

    end do BODYUV

    if (print_debug) print *, "The number of AMVs reassigned: ", count, " of ", count_total, ' ', count_u, ' ', count_v

    deallocate(satname)
    deallocate(satmethod)

  contains

    subroutine consecutive_true_lengths(arr, ndim, starts, ends, lengths, count)
      !
      !:Purpose: calculate the lengths, starting indices, and ending indices of consecutive true values in a logical array.
      !
      implicit none

      ! Arguments:
      logical, intent(in)  :: arr(:)
      integer, intent(in)  :: ndim
      integer, intent(out) :: lengths(ndim), starts(ndim), ends(ndim)
      integer, intent(out) :: count

      ! Locals:
      integer :: i, start_idx, end_idx

      count      = 0
      start_idx  = -1
      end_idx    = -1
      starts(:)  = -1
      ends(:)    = -1
      lengths(:) = -1

      do i = size(arr), 1, -1

        if (arr(i)) then
          if (start_idx == -1) then
            start_idx = i
          end if
          end_idx = i
        else
          if (start_idx /= -1) then
            count          = count + 1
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
        starts(count)  = start_idx
        ends(count)    = end_idx
        lengths(count) = start_idx - end_idx + 1
      end if

    end subroutine consecutive_true_lengths

  end subroutine swd_reassignHeightUsingModelCloud_sw

  !--------------------------------------------------------------------------
  ! swd_allocate_obsBody
  !--------------------------------------------------------------------------
  subroutine swd_allocate_obsBody(obsSpaceData,swdObsBody)
    !
    !:Purpose: initialize variablese used in swd_reassignHeightUsingModelCloud_sw
    !

    type(struct_obs),        intent(inout) :: obsSpaceData
    type(struct_swdObsBody), intent(out) :: swdObsBody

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

    allocate(swdObsBody%obsFLG(bodyIndexFirstSW:bodyIndexLastSW))

    allocate(swdObsBody%obsPPP2(bodyIndexFirstSW:bodyIndexLastSW))
    allocate(swdObsBody%obsPPP3(bodyIndexFirstSW:bodyIndexLastSW))
    allocate(swdObsBody%obsPPP4(bodyIndexFirstSW:bodyIndexLastSW))

    allocate(swdObsBody%obsLYR2(bodyIndexFirstSW:bodyIndexLastSW))
    !allocate(swdObsBody%obsLYR3(bodyIndexFirstSW:bodyIndexLastSW))
    !allocate(swdObsBody%obsLYR4(bodyIndexFirstSW:bodyIndexLastSW))

    allocate(swdObsBody%obsOMP2(bodyIndexFirstSW:bodyIndexLastSW))
    !allocate(swdObsBody%obsOMP3(bodyIndexFirstSW:bodyIndexLastSW))
    !allocate(swdObsBody%obsOMP4(bodyIndexFirstSW:bodyIndexLastSW))

    swdObsBody%allocated = .true.
    ! initialization
    swdObsBody%obsFLG(:) = .false.

    swdObsBody%obsPPP2(:) = MPC_missingValue_R4
    swdObsBody%obsPPP3(:) = MPC_missingValue_R4
    swdObsBody%obsPPP4(:) = MPC_missingValue_R4

    swdObsBody%obsLYR2(:) = -1
    !swdObsBody%obsLYR3(:) = -1
    !swdObsBody%obsLYR4(:) = -1

    swdObsBody%obsOMP2(:) = MPC_missingValue_R4
    !swdObsBody%obsOMP3(:) = MPC_missingValue_R4
    !swdObsBody%obsOMP4(:) = MPC_missingValue_R4
   
  end subroutine swd_allocate_obsBody

  !--------------------------------------------------------------------------
  ! swd_deallocate_obsBody
  !--------------------------------------------------------------------------
  subroutine swd_deallocate_obsBody(swdObsBody)

    implicit none

    type(struct_swdObsBody), intent(inout) :: swdObsBody

    deallocate(swdObsBody%obsFLG)
    deallocate(swdObsBody%obsPPP2)
    deallocate(swdObsBody%obsPPP3)
    deallocate(swdObsBody%obsPPP4)
    deallocate(swdObsBody%obsLYR2)
    !deallocate(swdObsBody%obsLYR3)
    !deallocate(swdObsBody%obsLYR4)
    deallocate(swdObsBody%obsOMP2)
    !deallocate(swdObsBody%obsOMP3)
    !deallocate(swdObsBody%obsOMP4)

    swdObsBody%allocated = .false.

  end subroutine swd_deallocate_obsBody

  !--------------------------------------------------------------------------
  ! swd_writeInfo
  !--------------------------------------------------------------------------
  subroutine swd_writeInfo(obsSpaceData,swdObsBody,headerIndex,bodyIndex)
  
    implicit none

    ! Arguments
    type(struct_obs),         intent(in) :: obsSpaceData
    type(struct_swdObsBody),  intent(in) :: swdObsBody
    integer,                  intent(in) :: headerIndex
    integer,                  intent(in) :: bodyIndex

    ! Locals:
    integer :: obsdate, obsTime, obsStepIndex
    real(8) :: obsStepIndex_r8

    ! find time difference
    obsDate = obs_headElem_i(obsSpaceData, OBS_DAT, headerIndex)
    obsTime = obs_headElem_i(obsSpaceData, OBS_ETM, headerIndex)
    call tim_getStepObsIndex(obsStepIndex_r8, tim_getDatestamp(), &
                                obsDate, obsTime, tim_nstepobs)
    obsStepIndex = nint(obsStepIndex_r8)
    write(*, '(A12,2x,A9,2x,3(I8,2x),7(F7.2,2x),F9.4)') 'model_cloud:', &
                                    obs_elem_c(obsSpaceData,'STID',headerIndex), &
                                    headerIndex, bodyIndex, obsStepIndex, &
                                    obs_headElem_r(obsSpaceData,OBS_LAT,headerIndex)*MPC_DEGREES_PER_RADIAN_R8, &
                                    obs_headElem_r(obsSpaceData,OBS_LON,headerIndex)*MPC_DEGREES_PER_RADIAN_R8, &
                                    obs_bodyElem_r(obsSpaceData,OBS_VAR,bodyIndex), &
                                    obs_bodyElem_r(obsSpaceData,OBS_PPP,bodyIndex)/100., &
                                    swdObsBody%obsPPP2(bodyIndex), &
                                    swdObsBody%obsPPP3(bodyIndex), &
                                    swdObsBody%obsPPP4(bodyIndex), &
                                    swdObsBody%obsOMP2(bodyIndex)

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
