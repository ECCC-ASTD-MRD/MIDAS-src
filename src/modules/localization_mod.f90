
module localization_mod
  ! MODULE localization_mod (prefix='loc' category='2. B and R matrices')
  !
  !:Purpose:  Master module for the computation of localized 3D gridpoint
  !           amplitude fields for each ensemble member from a given (1D)
  !           control vector
  !
  use midasMpi_mod
  use utilities_mod
  use runtimeInfo_mod
  use localizationSpectral_mod
  use horizontalCoord_mod
  use verticalCoord_mod
  use ensembleStatevector_mod
  use message_mod

  implicit none
  save
  private

  ! Public derived type
  public :: struct_loc

  ! Public procedures
  public :: loc_setup, loc_Lsqrt, loc_LsqrtAd, loc_finalize
  public :: loc_reducetompilocal, loc_reducetompilocal_r4
  public :: loc_expandtompiglobal, loc_expandtompiglobal_r4

  type :: struct_loc
     logical             :: initialized = .false.
     type(struct_lsp), pointer :: lsp => null()
     integer             :: nEns
     integer             :: nEnsOverDimension
     integer             :: cvDim
     character(len=64)   :: hLocModel
     type(struct_vco), pointer :: vco => null()
     type(struct_hco), pointer :: hco => null()
  end type struct_loc

CONTAINS

  !--------------------------------------------------------------------------
  ! loc_setup
  !--------------------------------------------------------------------------
  subroutine loc_setup(loc, cvDim_out, hco_loc, vco_loc, nEns, vertLocation, ntrunc, &
                       hLocModel, hLocMode, horizLengthScale, horizLengthScaleTop,   &
                       vLocMode, vertLengthScale, vertLengthScaleTop)
    !
    ! :Purpose: Setup horizontal and vertical localization
    !
    implicit none

    ! Arguments:
    type(struct_loc),          intent(inout) :: loc                  ! localization parameters
    integer,                   intent(out)   :: cvDim_out            ! control vector dimension on local mpi process
    type(struct_hco), pointer, intent(in)    :: hco_loc              ! horizontal grid parameters
    type(struct_vco), pointer, intent(in)    :: vco_loc              ! vertical grid parameters
    integer,                   intent(in)    :: nEns                 ! number of ensemble members
    integer,                   intent(in)    :: nTrunc               ! spectral truncation for the horizontal localization
    real(8),                   intent(in)    :: vertLocation(:)      ! vertical coordinate values (usually in ln(p))
    real(8),                   intent(in)    :: horizLengthScale     ! horizontal lengthscale for all levels or at the bottom of the model
    real(8),                   intent(in)    :: horizLengthScaleTop  ! horizontal lengthscale at the model top
    real(8),                   intent(in)    :: vertLengthScale      ! vertical lengthscale for all levels or at the bottom of the model
    real(8),                   intent(in)    :: vertLengthScaleTop   ! vertical lengthscale at the model top
    character(len=*),          intent(in)    :: hLocModel            ! horizontal localization model
    character(len=*),          intent(in)    :: hLocMode             ! horizontal localization mode
    character(len=*),          intent(in)    :: vLocMode             ! vertical localization mode

    ! Locals:
    integer :: nEnsOverDimension, nLev

    call msg_section('loc_Setup', 'Entering', verb_opt=2)

    !
    !- 2.  Setup
    !
    loc%hLocModel = trim(hLocModel)
    loc%hco => hco_loc
    loc%vco => vco_loc

    if (loc%vco%Vcode == 5002 .or. loc%vco%Vcode == 5005 .or. loc%vco%Vcode == 21001 .or. loc%vco%Vcode == 2001) then
      if (loc%vco%nLev_M > 0) then
        nLev = loc%vco%nLev_M
      else
        nLev = loc%vco%nLev_T
      end if
    else if (loc%vco%nLev_depth > 0) then
      nLev = loc%vco%nLev_depth
    else if (loc%vco%Vcode == 0) then
      nLev = 1
    else
      write(*,*)
      write(*,*) 'Vcode = ', loc%vco%Vcode
      call rti_abort('loc_setup: unknown Vcode')
    end if

    select case (trim(loc%hLocModel))
    case('spectral')
       call msg('loc_setup', 'LocType = '//trim(hLocModel), mpiAll_opt=.false.)
       call lsp_setup(hco_loc, nEns, nLev, vertLocation, ntrunc, hLocMode,     & ! IN
                      horizLengthScale, horizLengthScaleTop, vLocMode,         & ! IN
                      vertLengthScale, vertLengthScaleTop, cvDim_out, loc%lsp, & ! IN
                      nEnsOverDimension)                                         ! OUT
    case default
       call rti_abort('loc_setup: unknown hLocModel = ' // trim(hLocModel))
    end select

    loc%cvDim = cvDim_out
    loc%nEnsOverDimension = nEnsOverDimension

    !
    !- 3.  Ending
    !
    loc%initialized = .true.

  end subroutine loc_setup

  !--------------------------------------------------------------------------
  ! loc_Lsqrt
  !--------------------------------------------------------------------------
  subroutine loc_Lsqrt(loc, controlVector, ensAmplitude, stepIndex)
    implicit none

    ! Arguments:
    type(struct_loc), intent(inout) :: loc
    integer,          intent(in)    :: stepIndex
    real(8),          intent(in)    :: controlVector(:)
    type(struct_ens), intent(inout) :: ensAmplitude

    call msg_section('loc_Lsqrt', 'Entering', verb_opt=2)

    select case (trim(loc%hLocModel))
    case('spectral')
      call lsp_Lsqrt(loc%lsp, controlVector, & ! IN
                     ensAmplitude,           & ! OUT
                     stepIndex)                ! IN
    case default
       call rti_abort('loc_Lsqrt: unknown hLocModel = ' // trim(loc%hLocModel))
    end select

  end subroutine loc_Lsqrt

  !--------------------------------------------------------------------------
  ! loc_LsqrtAd
  !--------------------------------------------------------------------------
  subroutine loc_LsqrtAd(loc, ensAmplitude, controlVector, stepIndex)
    implicit none

    ! Arguments:
    type(struct_loc), intent(inout) :: loc
    integer,          intent(in)    :: stepIndex
    real(8),          intent(out)   :: controlVector(:)
    type(struct_ens), intent(inout) :: ensAmplitude

    call msg_section('loc_LsqrtAd', 'Entering', verb_opt=2)

    select case (trim(loc%hLocModel))
    case('spectral')
       call lsp_LsqrtAd(loc%lsp,       & ! IN
                        ensAmplitude,  & ! INOUT
                        controlVector, & ! OUT
                        stepIndex )      ! IN
    case default
       call rti_abort('loc_LsqrtAd: unknown hLocModel = ' // trim(loc%hLocModel))
    end select

  end subroutine loc_LsqrtAd

  !--------------------------------------------------------------------------
  ! loc_finalize
  !--------------------------------------------------------------------------
  subroutine loc_finalize(loc)
    implicit none

    ! Arguments:
    type(struct_loc), intent(inout) :: loc

    call msg_section('loc_finalize', 'Entering', verb_opt=2)

    select case (trim(loc%hLocModel))
    case('spectral')
      call lsp_finalize(loc%lsp)
    case default
      call rti_abort('loc_finalize: unknown hLocModel = ' // trim(loc%hLocModel))
    end select

  end subroutine loc_finalize

  !--------------------------------------------------------------------------
  ! loc_reduceToMPILocal
  !--------------------------------------------------------------------------
  subroutine loc_reduceToMPILocal(loc,cv_mpilocal,cv_mpiglobal)
    implicit none

    ! Arguments:
    type(struct_loc), intent(inout) :: loc
    real(8),          intent(out)   :: cv_mpilocal(:)
    real(8),          intent(in)    :: cv_mpiglobal(:)

    call msg_section('loc_reduceToMPILocal', 'Entering', verb_opt=2)

    select case (trim(loc%hLocModel))
    case('spectral')
      call lsp_reduceToMPILocal(loc%lsp,      & ! IN
                                cv_mpilocal, & ! OUT
                                cv_mpiglobal)  ! IN
    case default
      call rti_abort('loc_reduceToMPILocal: unknown hLocModel = ' // trim(loc%hLocModel))
    end select

  end subroutine loc_reduceToMPILocal

  !--------------------------------------------------------------------------
  ! loc_reduceToMPILocal_r4
  !--------------------------------------------------------------------------
  subroutine loc_reduceToMPILocal_r4(loc,cv_mpilocal,cv_mpiglobal)
    implicit none

    ! Arguments:
    type(struct_loc), intent(inout) :: loc
    real(4),          intent(out)   :: cv_mpilocal(:)
    real(4),          intent(in)    :: cv_mpiglobal(:)

    call msg_section('loc_reduceToMPILocal_r4', 'Entering', verb_opt=2)

    select case (trim(loc%hLocModel))
    case('spectral')
      call lsp_reduceToMPILocal_r4(loc%lsp,       & ! IN
                                   cv_mpilocal,  & ! OUT
                                   cv_mpiglobal)   ! IN
    case default
      call rti_abort('loc_reduceToMPILocal_r4: unknown hLocModel = ' // trim(loc%hLocModel))
    end select

  end subroutine loc_reduceToMPILocal_r4

  !--------------------------------------------------------------------------
  ! loc_expandToMPIGlobal
  !--------------------------------------------------------------------------
  subroutine loc_expandToMPIGlobal(loc,cv_mpilocal,cv_mpiglobal)
    implicit none

    ! Arguments:
    type(struct_loc), intent(inout) :: loc
    real(8),          intent(in)    :: cv_mpilocal(:)
    real(8),          intent(out)   :: cv_mpiglobal(:)

    call msg_section('loc_expandToMPIGlobal', 'Entering', verb_opt=2)

    select case (trim(loc%hLocModel))
    case('spectral')
      call lsp_expandToMPIGlobal(loc%lsp, cv_mpilocal,  & ! IN
                                 cv_mpiglobal)           ! OUT
    case default
      call rti_abort('loc_expandToMPIGlobal: unknown hLocModel = ' // trim(loc%hLocModel))
    end select

  end subroutine loc_expandToMPIGlobal

  !--------------------------------------------------------------------------
  ! loc_expandToMPIGlobal_r4
  !--------------------------------------------------------------------------
  subroutine loc_expandToMPIGlobal_r4(loc,cv_mpilocal,cv_mpiglobal)
    implicit none

    ! Arguments:
    type(struct_loc), intent(inout) :: loc
    real(4),          intent(in)    :: cv_mpilocal(:)
    real(4),          intent(out)   :: cv_mpiglobal(:)

    call msg_section('loc_expandToMPIGlobal_r4', 'Entering', verb_opt=2)
    select case (trim(loc%hLocModel))
    case('spectral')
      call lsp_expandToMPIGlobal_r4(loc%lsp, cv_mpilocal, & ! IN
                                    cv_mpiglobal)          ! OUT
    case default
      call rti_abort('loc_expandToMPIGlobal_r4: unknown hLocModel = ' // trim(loc%hLocModel))
    end select

  end subroutine  loc_expandToMPIGlobal_r4

end module localization_mod
