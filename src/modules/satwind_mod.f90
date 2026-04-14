
module satWind_mod
  ! MODULE satWind_mod (prefix='swd' category'=8. Low-level utilities and constants')
  !
  !:Purpose: utilities related to SW (AMV) data
  !
  use midasMpi_mod
  use utilities_mod
  use runtimeInfo_mod

  implicit none
  save
  private
  
  ! Public procedures
  public :: swd_readSwqi
  public :: getNumSats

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
    integer, parameter             :: maxSat = 99
    character(len=20), allocatable :: SWQIArray(:)

    ! Namelist variables
    character(len=20) :: SWQI(maxSat)     ! the name of satellites to which QI will be applied
    character(len=20) :: SWAddThn(maxSat) ! the name of satellites to which additional thinning will be applied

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
