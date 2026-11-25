
module gridVariableTransforms_mod
  ! MODULE gridVariableTransforms_mod (prefix='gvt' category='4. Data Object transformations')
  !
  !:Purpose:  To store various functions for variable transforms using inputs
  !           from gridStateVector(s). Outputs are also placed in a
  !           gridStateVector.
  !
  use rmn_fst98
  use midasMpi_mod
  use codePrecision_mod
  use mathPhysConstants_mod
  use earthConstants_mod
  use runtimeInfo_mod
  use utilities_mod
  use timeCoord_mod
  use gridStateVector_mod
  use gridStateVectorFileIO_mod
  use interpolation_mod
  use ensembleStateVector_mod
  use lamSpectralTransform_mod
  use globalSpectralTransform_mod
  use lamAnalysisGridTransforms_mod
  use horizontalCoord_mod
  use verticalCoord_mod
  use varNameList_mod
  use calcHeightAndPressure_mod
  use humiditylimits_mod
  use getGridPosition_mod
  use message_mod

  implicit none
  save
  private

  ! Public structure definition
  public :: struct_gvt_energyNorm

  ! Public procedures
  public :: gvt_setup, gvt_transform, gvt_getStateVectorTrial
  public :: gvt_setupRefFromTrialFiles, gvt_setupRefFromStateVector
  public :: gvt_energyNorm

  logical :: varKindCHTrialsInitialized(vnl_numVarMax)  = .false.

  type(struct_hco), pointer :: hco_anl => null()
  type(struct_vco), pointer :: vco_anl => null()
  type(struct_hco), pointer :: hco_trl => null()
  type(struct_vco), pointer :: vco_trl => null()

  type(struct_gsv), target :: stateVectorRefHU
  type(struct_gsv), target :: stateVectorTrialvarKindCH(vnl_numVarMax)
  type(struct_gsv), target :: stateVectorRefHeight

  ! module interfaces
  interface gvt_transform
    module procedure gvt_transform_gsv
    module procedure gvt_transform_ens
  end interface gvt_transform

  type struct_gvt_energyNorm
    ! This is the derived type to store the energy norm components
    real(8) :: total = 0.0d0
    real(8) :: uu = 0.0d0
    real(8) :: vv = 0.0d0
    real(8) :: tt = 0.0d0
    real(8) :: p0 = 0.0d0
    real(8) :: hu = 0.0d0
  end type struct_gvt_energyNorm

CONTAINS

  !--------------------------------------------------------------------------
  ! gvt_setup
  !--------------------------------------------------------------------------
  subroutine gvt_setup(hco_in,hco_core,vco_in)
    !
    ! :Purpose: To set up a variable transformation object
    !
    implicit none

    ! Arguments:
    type(struct_hco), pointer, intent(inout) :: hco_in
    type(struct_hco), pointer, intent(inout) :: hco_core
    type(struct_vco), pointer, intent(inout) :: vco_in

    if ( gsv_containsNonZeroValues(stateVectorRefHU) ) return
    if ( gsv_containsNonZeroValues(stateVectorRefHeight) ) return
    if ( any(varKindCHTrialsInitialized(:)) ) return

    write(*,*) 'gvt_setup: starting'

    hco_anl => hco_in
    vco_anl => vco_in

    call lgt_setupFromHco(hco_anl,hco_core)

    write(*,*) 'gvt_setup: done'

  end subroutine gvt_setup

  !--------------------------------------------------------------------------
  ! gvt_setupRefFromTrialFiles
  !--------------------------------------------------------------------------
  subroutine gvt_setupRefFromTrialFiles(varName, varKind_opt)
    !
    ! :Purpose: Initialise reference statevector from file
    !
    ! :Arguments:
    !   :varKind_opt: optional variable "kind" argument presently used to
    !                 initialise the reference state in a chemical assimilation
    !                 context.
    !
    implicit none

    ! Arguments:
    character(len=*),           intent(in) :: varName ! reference variable/type used
    character(len=*), optional, intent(in) :: varKind_opt ! additional variable/type information mandatory for some initialization

    ! Locals:
    type(struct_gsv) :: statevector_noZnoP
    integer :: varIndex

    select case ( trim(varName) )
    case ('HU')
      ! initialize stateVectorRefHU on analysis grid
      call gsv_allocate(stateVectorRefHU, tim_nstepobsinc, hco_anl, vco_anl,   &
                        dateStamp_opt=tim_getDateStamp(), &
                        mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                        hInterpolateDegree_opt='LINEAR', &
                        varNames_opt=(/'HU','P0'/) )

      ! read trial files using default horizontal interpolation degree
      call gio_readTrials( stateVectorRefHU )  ! IN/OUT

    case ('height')
      if ( .not. gsv_isAllocated(stateVectorRefHeight) ) then
        ! initialize stateVectorRefHeight on analysis grid
        call gsv_allocate(stateVectorRefHeight, tim_nstepobsinc, hco_anl, &
                          vco_anl, dateStamp_opt=tim_getDateStamp(), &
                          mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                          hInterpolateDegree_opt='LINEAR', &
                          varNames_opt=&
                              (/'Z_T','Z_M','P_T','P_M','TT ','HU ','P0 '/) )
        call gsv_zero(stateVectorRefHeight)
      end if

      ! initialize statevector_noZnoP on analysis grid
      call gsv_allocate(statevector_noZnoP, tim_nstepobsinc, hco_anl, vco_anl, &
                        dateStamp_opt=tim_getDateStamp(), &
                        mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                        hInterpolateDegree_opt='LINEAR', &
                        varNames_opt=(/'TT','HU','P0'/))
      write(*,*) 'gvt_setupRefFromTrialFiles: statevector_noZnoP allocated'

      ! read trial files using default horizontal interpolation degree
      call gio_readTrials( statevector_noZnoP )  ! IN/OUT

      ! copy the statevectors
      call gsv_copy(statevector_noZnoP, stateVectorRefHeight, &
                    allowVarMismatch_opt=.true. )

      call gsv_deallocate(statevector_noZnoP)

      ! do height/P calculation of the grid
      call czp_calcZandP_nl( stateVectorRefHeight )

    case default
      if ( present(varKind_opt) ) then
        if (varKind_opt == 'CH' .and. &
            vnl_varKindFromVarname(varName) == varKind_opt ) then

          varIndex = vnl_varListIndex(varName)

          ! initialize stateVectorTrialvarKindCH(varIndex) on analysis grid

          call gsv_allocate(stateVectorTrialvarKindCH(varIndex), &
                            tim_nstepobsinc, hco_anl, vco_anl,   &
                            dateStamp_opt=tim_getDateStamp(), &
                            mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                            hInterpolateDegree_opt='LINEAR', &
                            varNames_opt=(/trim(varName),'P0'/) )

          ! read trial files using default horizontal interpolation degree
          call gio_readTrials( stateVectorTrialvarKindCH(varIndex) )  ! IN/OUT

          varKindCHTrialsInitialized(varIndex) = .true.

        else
          call rti_abort('gvt_setupRefFromTrialFiles: unknown variable ='//trim(varName))
        end if
      else
        call rti_abort('gvt_setupRefFromTrialFiles: unknown variable ='//trim(varName))
      end if
    end select

  end subroutine gvt_setupRefFromTrialFiles

  !--------------------------------------------------------------------------
  ! gvt_transform_gsv
  !--------------------------------------------------------------------------
  subroutine gvt_transform_gsv(statevector, transform, statevectorOut_opt,  &
                               stateVectorRef_opt, varName_opt, &
                               allowOverWrite_opt, maxBoxSize_opt, subgrid_opt, &
                               spreadIceIncOverLakes_opt)
    !
    ! :Purpose: Top-level switch routine for transformations on the grid.
    !
    implicit none

    ! Arguments:
    type(struct_gsv),           intent(inout) :: statevector ! statevector operand of the transformation
    character(len=*),           intent(in)    :: transform ! string identifying the requested transformation
    type(struct_gsv), optional, intent(inout) :: statevectorOut_opt
    type(struct_gsv), optional, intent(in)    :: statevectorRef_opt ! reference statevector necessary for some transformation
    logical,          optional, intent(in)    :: allowOverWrite_opt
    character(len=*), optional, intent(in)    :: varName_opt    ! additional variable/type info mandatory for some transformation
    integer,          optional, intent(in)    :: maxBoxSize_opt ! additional info required by SSTSpread
    character(len=*), optional, intent(in)    :: subgrid_opt    ! additional info required by SSTSpread to spread SST values
    logical,          optional, intent(in)    :: spreadIceIncOverLakes_opt ! spread ice increment over lakes when outside [0,1]

    ! check stateVector and statevectorOut_opt are on the same grid
    if ( present(stateVectorRef_opt) ) then
      if ( .not. hco_equal(stateVectorRef_opt%hco, stateVector%hco) .or. &
           .not. vco_equal(stateVectorRef_opt%vco, stateVector%vco) ) then
        call rti_abort('gvt_transform: stateVectorRef_opt not on same grid as stateVector')
      end if
    end if

    select case(trim(transform))

    case ('AllTransformedToModel') ! Do all transformed variables: LPRtoPR, LVIStoVIS
      if ( gsv_varExist(statevector,'LPR') ) then
        write(*,*) 'gvt_transform: calling LPRtoPR stateVector transformation'
        call LPRtoPR_gsv(statevector, statevectorOut_opt=statevectorOut_opt,  &
                         allowOverWrite_opt=allowOverWrite_opt)
      end if
      if ( gsv_varExist(statevector,'LVIS') ) then
        write(*,*) 'gvt_transform: calling LVIStoVIS stateVector transformation'
        call LVIStoVIS(statevector, statevectorOut_opt=statevectorOut_opt,  &
                       allowOverWrite_opt=allowOverWrite_opt)
      end if

    case ('UVtoVortDiv')
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for UVtoVortDiv, the option statevectorOut_opt is not yet available')
      end if
      call UVtoVortDiv_gsv(statevector)

    case ('VortDivToPsiChi')
      if (.not. gsv_varExist(statevector,'QR') .or. &
          .not. gsv_varExist(statevector,'DD') ) then
        call rti_abort('gvt_transform: for VortDivToPsiChi, variables QR and DD must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for VortDivToPsiChi, the option statevectorOut_opt is not yet available')
      end if
      call VortDivToPsiChi_gsv(statevector)

    case ('UVtoPsiChi')
      if (.not. gsv_varExist(statevector,'PP') .or. &
          .not. gsv_varExist(statevector,'CC') ) then
        call rti_abort('gvt_transform: for UVToPsiChi, variables PP and CC must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for UVToPsiChi, the option statevectorOut_opt is not yet available')
      end if
      call UVtoPsiChi_gsv(statevector)

    case ('LQtoHU')
      if ( .not. gsv_varExist(statevector,'HU') ) then
        call rti_abort('gvt_transform: for LQtoHU, variable HU must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for LQtoHU, the option statevectorOut_opt is not yet available')
      end if
      call LQtoHU(statevector)

    case ('HUtoLQ')
      if ( .not. gsv_varExist(statevector,'HU') ) then
        call rti_abort('gvt_transform: for HUtoLQ, variable HU must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for HUtoLQ, the option statevectorOut_opt is not yet available')
      end if
      call HUtoLQ_gsv(statevector)

    case ('LQtoHU_tlm')
      if ( .not. gsv_varExist(statevector,'HU') .and. &
           .not. gsv_varExist(statevector,'LQ') ) then
        call rti_abort('gvt_transform: for LQtoHU_tlm, variable HU or LQ must be allocated in gridstatevector')
      end if
      if ( gsv_varExist(statevector,'HU') .and. &
           gsv_varExist(statevector,'LQ') ) then
        call rti_abort('gvt_transform: for LQtoHU_tlm, only one of HU and LQ must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for LQtoHU_tlm, the option statevectorOut_opt is not yet available')
      end if
      call LQtoHU_tlm(statevector, stateVectorRef_opt)

    case ('HUtoLQ_tlm')
      if ( .not. gsv_varExist(statevector,'HU') ) then
        call rti_abort('gvt_transform: for HUtoLQ_tlm, variable HU must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for HUtoLQ_tlm, the option statevectorOut_opt is not yet available')
      end if
      call HUtoLQ_tlm(statevector, stateVectorRef_opt)

    case ('LQtoHU_ad')
      if ( .not. gsv_varExist(statevector,'HU') ) then
        call rti_abort('gvt_transform: for LQtoHU_ad, variable HU must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for LQtoHU_ad, the option statevectorOut_opt is not yet available')
      end if
      call LQtoHU_tlm(statevector, stateVectorRef_opt) ! self-adjoint

    case ('HUtoLQ_ad')
      if ( .not. gsv_varExist(statevector,'HU') ) then
        call rti_abort('gvt_transform: for HUtoLQ_ad, variable HU must be allocated in gridstatevector')
      end if
      if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for HUtoLQ_ad, the option statevectorOut_opt is not yet available')
      end if
      call HUtoLQ_tlm(statevector, stateVectorRef_opt) ! self-adjoint

    case ('LPRoPR')
      if ( .not. gsv_varExist(statevector,'PR') ) then
        call rti_abort('gvt_transform: for LPRtoPR, variable PR must be allocated in gridstatevector')
      end if
      call LPRtoPR_gsv(statevector, statevectorOut_opt,  &
                       allowOverWrite_opt=allowOverWrite_opt)

    case ('PRtoLPR')
      if ( .not. gsv_varExist(statevector,'PR') ) then
        call rti_abort('gvt_transform: for PRtoLPR, variable PR must be allocated in gridstatevector')
      end if
      call PRtoLPR_gsv(statevector, statevectorOut_opt)

    case ('LVIStoVIS')
      if (present(statevectorOut_opt)) then
        if ( .not. gsv_varExist(statevector,'LVIS')) then
          call rti_abort('gvt_transform: for LVIStoVIS, variable LVIS must be allocated in gridstatevector IN')
        end if
        if ( .not. gsv_varExist(statevectorOut_opt,'VIS')) then
          call rti_abort('gvt_transform: for LVIStoVIS, variable VIS must be allocated in gridstatevector OUT')
        end if
        call LVIStoVIS(statevector, statevectorOut_opt=statevectorOut_opt)
      else
        if (.not. gsv_varExist(statevector,'VIS') .or. &
            .not. gsv_varExist(statevector,'LVIS') ) then
          call rti_abort('gvt_transform: for LVIStoVIS, variables LVIS and VIS must be allocated in gridstatevector')
        end if
        call LVIStoVIS(statevector)
      end if

    case ('ZandP_nl')
      if ( present(statevectorOut_opt) ) then
        call rti_abort('gvt_transform: for ZandP_nl, the option statevectorOut_opt is not yet available')
      end if
      call czp_calcZandP_nl(stateVector)

    case ('ZandP_tl')
      if ( present(statevectorOut_opt) ) then
        call rti_abort('gvt_transform: for ZandP_tl, the option statevectorOut_opt is not yet available')
      end if
      call ZandP_tl(stateVector)

    case ('ZandP_ad')
      if ( present(statevectorOut_opt) ) then
        call rti_abort('gvt_transform: for ZandP_ad, the option statevectorOut_opt is not yet available')
      end if
      call ZandP_ad(stateVector)

    case ('expCH_tlm')
      if ( .not. gsv_varKindExist('CH')  ) then
        call rti_abort('gvt_transform: for expCH_tlm, variables of CH kind must be allocated in gridstatevector')
      else if ( .not.present(varName_opt) ) then
        call rti_abort('gvt_transform: for expCH_tlm, missing variable name')
      else  if ( .not. gsv_varExist(statevector,trim(varName_opt)) ) then
        call rti_abort('gvt_transform: for expCH_tlm, variable '//trim(varName_opt)//' must be allocated in gridstatevector')
      else if ( vnl_varKindFromVarname(trim(varName_opt)) /= 'CH' ) then
        call rti_abort('gvt_transform: Invalid kind of varName for expCH_tlm')
      else if ( .not. present(statevectorRef_opt)) then
        call rti_abort('gvt_transform: for expCH_tlm, the option statevectorRef_opt must be present')
      else if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for expCH_tlm, the option statevectorOut_opt is not yet available')
      end if
      call expCH_tlm(statevector, varName_opt, stateVectorRef_opt)

   case ('expCH_ad')
      if ( .not. gsv_varKindExist('CH')  ) then
        call rti_abort('gvt_transform: for expCH_ad, variables of CH kind must be allocated in gridstatevector')
      else if ( .not.present(varName_opt) ) then
        call rti_abort('gvt_transform: for expCH_ad missing variable name')
      else  if ( .not. gsv_varExist(statevector,trim(varName_opt)) ) then
        call rti_abort('gvt_transform: for expCH_ad, variable '//trim(varName_opt)//' must be allocated in gridstatevector')
      else if ( vnl_varKindFromVarname(trim(varName_opt)) /= 'CH' ) then
        call rti_abort('gvt_transform: Invalid kind of varName for expCH_ad')
      else if ( .not. present(statevectorRef_opt)) then
        call rti_abort('gvt_transform: for expCH_ad, the option statevectorRef_opt must be present')
      else if (present(statevectorOut_opt)) then
        call rti_abort('gvt_transform: for expCH_ad, the option statevectorOut_opt is not yet available')
      end if
      call expCH_tlm(statevector, varName_opt, stateVectorRef_opt) ! self-adjoint

    case ('CH_bounds')
      if ( .not. gsv_varKindExist('CH')  ) then
        call rti_abort('gvt_transform: for CH_bounds, variables of CH kind must be allocated in gridstatevector')
      end if
      call CH_bounds(statevector)

    case ('oceanIceContinuous')
      if (.not. present(statevectorRef_opt)) then
        call rti_abort('gvt_transform: for gvt_oceanIceContinuous, the option statevectorRef_opt must be present')
      end if
      if (.not.present(varName_opt)) then
        call rti_abort('gvt_transform: for gvt_oceanIceContinuous, missing variable name')
      end if
      call gvt_oceanIceContinuous(statevector, stateVectorRef_opt, varName_opt)

    case ('SSTSpread')
      if (.not.present(varName_opt)) then
        call rti_abort('gvt_transform: for gvt_SSTSpread, missing variable name')
      end if
      if (.not.present(maxBoxSize_opt)) then
        call rti_abort('gvt_transform: for gvt_SSTSpread, missing max box size')
      end if
      if (.not.present(subgrid_opt)) then
        call rti_abort('gvt_transform: for gvt_SSTSpread, missing subgrid')
      end if
      call gvt_SSTSpread(statevector, varName_opt, maxBoxSize_opt, subgrid_opt)

    case ('iceLimits')
      if (.not.present(varName_opt)) then
        call rti_abort('gvt_transform: for gvt_iceLimits, missing variable name')
      end if
      if (.not.present(spreadIceIncOverLakes_opt)) then
        call rti_abort('gvt_transform: for gvt_iceLimits, missing spreadIceIncOverLakes')
      end if
      call gvt_iceLimits(statevector, varName_opt, spreadIceIncOverLakes_opt)

    case default
      write(*,*)
      write(*,*) 'Unsupported function : ', trim(transform)
      call rti_abort('gvt_transform')
    end select

  end subroutine gvt_transform_gsv

  !--------------------------------------------------------------------------
  ! gvt_transform_ens
  !--------------------------------------------------------------------------
    subroutine gvt_transform_ens( ens,transform, allowOverWrite_opt, &
                                  varName_opt, huMinValue_opt)
    !
    ! :Purpose: Top-level switch routine for ensemble transformations on the
    !           grid
    !
    implicit none

    ! Arguments:
    type(struct_ens),           intent(inout) :: ens ! operand (ensemble of statevector)
    character(len=*),           intent(in)    :: transform ! string identifying the requested transformation
    logical,          optional, intent(in)    :: allowOverWrite_opt
    character(len=*), optional, intent(in)    :: varName_opt ! additional variable/type information mandatory for some transformation
    real(8),          optional, intent(in)    :: huMinValue_opt ! HU min value for 'HUtoLQ' transformation

    select case(trim(transform))
    case ('AllTransformedToModel') ! Do all transformed variables: LPRtoPR
      if ( ens_varExist(ens,'LPR') ) then
        write(*,*) 'gvt_transform: calling LPRtoPR ensemble transformation'
        call LPRtoPR_ens(ens, allowOverWrite_opt=allowOverWrite_opt)
      end if
    case ('HUtoLQ')
      call HUtoLQ_ens(ens, huMinValue_opt=huMinValue_opt)
    case ('LPRtoPR')
      call LPRtoPR_ens(ens, allowOverWrite_opt=allowOverWrite_opt)
    case ('UVtoPsiChi')
      call UVtoPsiChi_ens(ens)
    case ('UVtoVortDiv')
      call UVtoVortDiv_ens(ens)
    case ('ZandP_nl')
      call calcZandP_nl_ens(ens)
    case ('logCH')
      if ( .not.present(varName_opt) ) then
        call rti_abort('gvt_transform: for logCH missing variable name')
      else if ( vnl_varKindFromVarname(trim(varName_opt)) /= 'CH' ) then
        call rti_abort('gvt_transform: Invalid kind of varName for logCH')
      end if
      call logCH_ens(ens,varName_opt)
    case default
      call rti_abort('gvt_transform_ens: Unsupported function '//trim(transform))
    end select

  end subroutine gvt_transform_ens

  !--------------------------------------------------------------------------
  ! gvt_getStateVectorTrial
  !--------------------------------------------------------------------------
  function gvt_getStateVectorTrial(varName) result(statevector_ptr)
    !
    ! :Purpose: Returns a pointer to requested reference statevector
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: varName ! reference variable/type requested
    ! Result:
    type(struct_gsv), pointer  :: statevector_ptr

    select case ( trim(varName) )
    case ('HU')
      if ( .not. gsv_containsNonZeroValues(stateVectorRefHU) ) then
        call rti_abort('gvt_getStateVectorTrial: do trials to stateVectorRefHU transform at higher level')
      end if
      statevector_ptr => stateVectorRefHU

    case ('height')
      if ( .not. gsv_containsNonZeroValues(stateVectorRefHeight) ) then
        call rti_abort('gvt_getStateVectorTrial: do trials to stateVectorRefHeight transform at higher level')
      end if
      statevector_ptr => stateVectorRefHeight

    case default
      call rti_abort('gvt_getStateVectorTrial: unknown variable ='//trim(varName))
    end select

  end function gvt_getStateVectorTrial

  !--------------------------------------------------------------------------
  ! gvt_setupRefFromStateVector
  !--------------------------------------------------------------------------
  subroutine gvt_setupRefFromStateVector( stateVectorOnTrlGrid, varName, &
                                          applyLimitOnHU_opt )
    !
    !:Purpose: computing the reference stateVector on the analysis grid at each
    !          outer-loop iteration. The calculation is skipped if stateVectorRef* is
    !          initialized (gsv_containsNonZeroValue(stateVectorRef*)=.true.).
    !          The input stateVector is the high spatial/temporal resolution
    !          statevector used for reading the trials and should contain
    !          TT/HU/P0 if stateVectorRefHeight is asked for.
    !
    implicit none

    ! Arguments:
    type(struct_gsv),  intent(in) :: stateVectorOnTrlGrid ! high spatial/temporal resolution statevector
    character(len=*),  intent(in) :: varName ! reference variable/type used
    logical, optional, intent(in) :: applyLimitOnHU_opt

    ! Locals:
    type(struct_gsv)         :: stateVectorLowResTime
    type(struct_gsv)         :: stateVectorLowResTimeSpace
    type(struct_gsv), target :: stateVectorRefHUTT
    logical :: allocHeightSfc
    character(len=4), pointer :: varNames(:)
    character(len=4), allocatable :: varNamesRefHeight(:)

    if ( mmpi_myid == 0 ) write(*,*) 'gvt_setupRefFromStateVector: START ', trim(varName)

    if ( .not. associated(hco_trl) ) hco_trl => gsv_getHco(stateVectorOnTrlGrid)
    if ( .not. associated(vco_trl) ) vco_trl => gsv_getVco(stateVectorOnTrlGrid)

    select case ( trim(varName) )
    case ('HU')
      if ( .not. present(applyLimitOnHU_opt) ) then
        call rti_abort('gvt_setupRefFromStateVector: applyLimitOnHU_opt for RefHU missing')
      end if

      if ( .not. gsv_isAllocated(stateVectorRefHU) ) then
        call gsv_allocate(stateVectorRefHU, tim_nstepobsinc, hco_anl, vco_anl,&
                          dateStamp_opt=tim_getDateStamp(), &
                          mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                          hInterpolateDegree_opt='LINEAR', &
                          varNames_opt=(/'HU','P0'/) )
      else
        call gsv_zero( stateVectorRefHU )
      end if

      allocHeightSfc = ( vco_trl%Vcode /= 0 )

      call gsv_allocate(stateVectorRefHUTT, tim_nstepobsinc, hco_anl, vco_anl,&
                        dateStamp_opt=tim_getDateStamp(),&
                        mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                        hInterpolateDegree_opt='LINEAR', &
                        varNames_opt=(/'HU','TT','P0'/) )

      ! First, degrade the time steps
      call gsv_allocate(stateVectorLowResTime, tim_nstepobsinc, hco_trl, &
                        vco_trl, dataKind_opt=pre_incrReal, &
                        dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true.,&
                        allocHeightSfc_opt=allocHeightSfc, &
                        hInterpolateDegree_opt='LINEAR', &
                        allocHeight_opt=.false., allocPressure_opt=.false. )
      call gsv_copy( stateVectorOnTrlGrid, stateVectorLowResTime, &
                     allowTimeMismatch_opt=.true., allowVarMismatch_opt=.true. )

      ! Second, interpolate to the low-resolution spatial grid.
      nullify(varNames)
      call gsv_varNamesList(varNames, stateVectorLowResTime)
      call gsv_allocate(stateVectorLowResTimeSpace, tim_nstepobsinc, hco_anl, &
                        vco_anl, dataKind_opt=pre_incrReal, &
                        dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true.,&
                        allocHeightSfc_opt=.true., &
                        hInterpolateDegree_opt='LINEAR', varNames_opt=varNames)
      call int_interp_gsv(stateVectorLowResTime, stateVectorLowResTimeSpace)

      ! Now copy only P0, HU, and TT to create reference stateVector.
      call gsv_copy(stateVectorLowResTimeSpace, stateVectorRefHUTT, &
                    allowTimeMismatch_opt=.false., allowVarMismatch_opt=.true.)
      call gsv_deallocate(stateVectorLowResTimeSpace)
      call gsv_deallocate(stateVectorLowResTime)

      ! Impose humidity limits on stateVectorRefHUTT
      if ( applyLimitOnHU_opt ) then
        write(*,*) 'var: impose limits on stateVectorRefHUTT'
        call qlim_saturationLimit(stateVectorRefHUTT)
        call qlim_rttovLimit(stateVectorRefHUTT)
      end if

      call gsv_copy(stateVectorRefHUTT, stateVectorRefHU, &
                    allowTimeMismatch_opt=.false., allowVarMismatch_opt=.true.)
      call gsv_deallocate(stateVectorRefHUTT)

    case ('height')
      if ( .not. gsv_isAllocated(stateVectorRefHeight) ) then

        allocate(varNamesRefHeight(7))
        varNamesRefHeight(1:7) = (/'Z_T ','Z_M ','P_T ','P_M ','TT  ','HU  ','P0  '/)

        call gsv_allocate( stateVectorRefHeight, tim_nstepobsinc, hco_anl, &
                           vco_anl, dateStamp_opt=tim_getDateStamp(), &
                           mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                           hInterpolateDegree_opt='LINEAR', &
                           varNames_opt=varNamesRefHeight(:))

        deallocate(varNamesRefHeight)
      else
        call gsv_zero( stateVectorRefHeight )
      end if

      ! First, degrade the time steps
      nullify(varNames)
      call gsv_varNamesList(varNames, stateVectorRefHeight)
      call gsv_allocate(stateVectorLowResTime, tim_nstepobsinc, hco_trl, &
                        vco_trl, dateStamp_opt=tim_getDateStamp(), &
                        mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                        hInterpolateDegree_opt='LINEAR', &
                        varNames_opt=varNames )
      call gsv_copy(stateVectorOnTrlGrid, stateVectorLowResTime, &
                    allowTimeMismatch_opt=.true., allowVarMismatch_opt=.true.)

      ! Second, interpolate to the low-resolution spatial grid.
      nullify(varNames)
      call gsv_varNamesList(varNames, stateVectorLowResTime)
      call gsv_allocate(stateVectorLowResTimeSpace, tim_nstepobsinc, hco_anl,&
                        vco_anl, dateStamp_opt=tim_getDateStamp(), &
                        mpi_local_opt=.true., allocHeightSfc_opt=.true., &
                        hInterpolateDegree_opt='LINEAR', varNames_opt=varNames)
      call int_interp_gsv(stateVectorLowResTime, stateVectorLowResTimeSpace)

      ! Now copy to create final stateVector height.
      call gsv_copy(stateVectorLowResTimeSpace, stateVectorRefHeight, &
                    allowTimeMismatch_opt=.false., allowVarMismatch_opt=.true.)
      call gsv_deallocate(stateVectorLowResTimeSpace)
      call gsv_deallocate(stateVectorLowResTime)

      ! do height/P calculation of the grid
      call czp_calcZandP_nl(stateVectorRefHeight)

    end select

    if ( mmpi_myid == 0 ) write(*,*) 'gvt_setupRefFromStateVector: END'

  end subroutine gvt_setupRefFromStateVector

  !--------------------------------------------------------------------------
  ! LQtoHU
  !--------------------------------------------------------------------------
  subroutine LQtoHU(statevector)
    !
    ! :Purpose: Specific humidity logarithm exponentiation.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector

    ! Locals:
    integer :: lonIndex,latIndex,levIndex,stepIndex
    real(8), pointer :: hu_ptr(:,:,:,:), lq_ptr(:,:,:,:)

    call gsv_getField(statevector,hu_ptr,'HU')
    call gsv_getField(statevector,lq_ptr,'HU')

    do stepIndex = 1, statevector%numStep
      !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
      do levIndex = 1, gsv_getNumLev(statevector,vnl_varLevelFromVarname('HU'))
        do latIndex = statevector%myLatBeg, statevector%myLatEnd
          do lonIndex = statevector%myLonBeg, statevector%myLonEnd
            hu_ptr(lonIndex,latIndex,levIndex,stepIndex) = &
                exp(lq_ptr(lonIndex,latIndex,levIndex,stepIndex))
          end do
        end do
      end do
      !$OMP END PARALLEL DO
    end do

  end subroutine LQtoHU

  !--------------------------------------------------------------------------
  ! HUtoLQ_gsv
  !--------------------------------------------------------------------------
  subroutine HUtoLQ_gsv(statevector)
    !
    ! :Purpose: Logarithmic transformation of specific humidity
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector

    ! Locals:
    integer :: lonIndex,latIndex,levIndex,stepIndex
    real(4), pointer :: hu_ptr_r4(:,:,:,:), lq_ptr_r4(:,:,:,:)
    real(8), pointer :: hu_ptr_r8(:,:,:,:), lq_ptr_r8(:,:,:,:)

    if ( gsv_getDataKind(statevector) == 8 ) then

      call gsv_getField(statevector,hu_ptr_r8,'HU')
      call gsv_getField(statevector,lq_ptr_r8,'HU')

      do stepIndex = 1, statevector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev(statevector,vnl_varLevelFromVarname('HU'))
          do latIndex = statevector%myLatBeg, statevector%myLatEnd
            do lonIndex = statevector%myLonBeg, statevector%myLonEnd
              lq_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) = &
                  log(max(hu_ptr_r8(lonIndex,latIndex,levIndex,stepIndex),&
                          gsv_rhumin) )
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    else

      call gsv_getField(statevector,hu_ptr_r4,'HU')
      call gsv_getField(statevector,lq_ptr_r4,'HU')

      do stepIndex = 1, statevector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev(statevector,vnl_varLevelFromVarname('HU'))
          do latIndex = statevector%myLatBeg, statevector%myLatEnd
            do lonIndex = statevector%myLonBeg, statevector%myLonEnd
              lq_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) = &
                  log(max(hu_ptr_r4(lonIndex,latIndex,levIndex,stepIndex),&
                          real(gsv_rhumin,4)) )
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    end if

  end subroutine HUtoLQ_gsv

  !--------------------------------------------------------------------------
  ! HUtoLQ_ens
  !--------------------------------------------------------------------------
  subroutine HUtoLQ_ens(ens, huMinValue_opt)
    !
    ! :Purpose: Specific humidity logarithm exponentiation (ensemble processing)
    !
    implicit none

    ! Arguments:
    type(struct_ens),  intent(inout) :: ens
    real(8), optional, intent(in)    :: huMinValue_opt

    ! Locals:
    integer :: lonIndex, latIndex, levIndex, stepIndex, memberIndex
    integer :: myLatBeg, myLatEnd, myLonBeg, myLonEnd
    character(len=4) :: varName
    real(4), pointer :: ptr4d_r4(:,:,:,:)
    real(4)          :: huMinValue

    if (present(huMinValue_opt)) then
      huMinValue = real(huMinValue_opt,4)
    else
      huMinValue = MPC_MINIMUM_HU_R4
    end if

    call ens_getLatLonBounds(ens, myLonBeg, myLonEnd, myLatBeg, myLatEnd)

    do levIndex = 1, ens_getNumVarLev(ens)

      varName = ens_getVarNameFromVarLev(ens,levIndex)
      if (varName /= 'HU') cycle

      ptr4d_r4 => ens_getOneLev_r4(ens,levIndex)

      do latIndex = myLatBeg, myLatEnd
        do lonIndex = myLonBeg, myLonEnd
          do stepIndex = 1, ens_getNumStep(ens)
            do memberIndex = 1, ens_getNumMembers(ens)
              ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = &
                   log(max( ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex),&
                            huMinValue) )
            end do
          end do
        end do
      end do

    end do

  end subroutine HUtoLQ_ens

  !--------------------------------------------------------------------------
  ! LQtoHU_tlm
  !--------------------------------------------------------------------------
  subroutine LQtoHU_tlm(statevector, stateVectorRef_opt)
    !
    ! :Purpose: Tangent linear of exponentiation transformation of specific
    !           humidity in logarithmic representation
    !
    implicit none

    ! Arguments:
    type(struct_gsv),           intent(inout) :: statevector
    type(struct_gsv), optional, intent(in)    :: statevectorRef_opt

    ! Locals:
    integer :: lonIndex,latIndex,levIndex,stepIndex
    real(8), pointer :: hu_ptr_r8(:,:,:,:), lq_ptr_r8(:,:,:,:)
    real(8), pointer :: hu_trial(:,:,:,:)
    real(4), pointer :: hu_ptr_r4(:,:,:,:), lq_ptr_r4(:,:,:,:)
    character(len=4) :: varName

    if ( gsv_varExist(statevector,'HU') ) then
      varName = 'HU'
    else if ( gsv_varExist(statevector,'LQ') ) then
      varName = 'LQ'
    else
      call rti_abort('LQtoHU_tlm: either HU or LQ must be part of stateVector')
    end if

    if ( present(statevectorRef_opt) ) then
      call gsv_getField(stateVectorRef_opt,hu_trial,'HU')
    else
      if ( .not. gsv_containsNonZeroValues(stateVectorRefHU) ) then
        call rti_abort('LQtoHU_tlm: do trials to stateVectorRefHU transform at higher level')
      end if
      call gsv_getField(stateVectorRefHU,hu_trial,'HU')
    end if

    if ( gsv_getDataKind(statevector) == 4 ) then
      call gsv_getField(statevector,hu_ptr_r4,varName)
      call gsv_getField(statevector,lq_ptr_r4,varName)

      do stepIndex = 1, statevector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev(statevector,vnl_varLevelFromVarname('HU'))
          do latIndex = statevector%myLatBeg, statevector%myLatEnd
            do lonIndex = statevector%myLonBeg, statevector%myLonEnd
              ! TODO: simplify the floating point precision conversions
              !     hu_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) =                &
              !                    lq_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) * &
              !          max( real(hu_trial(lonIndex,latIndex,levIndex,stepIndex),4),MPC_MINIMUM_HU_R4)

              hu_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) =  &
                   real( real(lq_ptr_r4(lonIndex,latIndex,levIndex,stepIndex),8) *  &
                           max(hu_trial(lonIndex,latIndex,levIndex,stepIndex),MPC_MINIMUM_HU_R8), 4)
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do
    else
      call gsv_getField(statevector,hu_ptr_r8,varName)
      call gsv_getField(statevector,lq_ptr_r8,varName)

      do stepIndex = 1, statevector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev(statevector,vnl_varLevelFromVarname('HU'))
          do latIndex = statevector%myLatBeg, statevector%myLatEnd
            do lonIndex = statevector%myLonBeg, statevector%myLonEnd
              hu_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) =  &
                   lq_ptr_r8(lonIndex,latIndex,levIndex,stepIndex)*  &
                   max( hu_trial(lonIndex,latIndex,levIndex,stepIndex),&
                        MPC_MINIMUM_HU_R8)
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do
    end if

  end subroutine LQtoHU_tlm

  !--------------------------------------------------------------------------
  ! HUtoLQ_tlm
  !--------------------------------------------------------------------------
  subroutine HUtoLQ_tlm(statevector, stateVectorRef_opt)
    !
    ! :Purpose: Tangent linear of logarithmic transformation of specific
    !           humidity
    !
    implicit none

    ! Arguments:
    type(struct_gsv),           intent(inout) :: statevector
    type(struct_gsv), optional, intent(in)    :: statevectorRef_opt

    ! Locals:
    integer           :: lonIndex,latIndex,levIndex,stepIndex
    real(8), pointer  :: hu_ptr_r8(:,:,:,:), lq_ptr_r8(:,:,:,:)
    real(8), pointer  :: hu_trial(:,:,:,:)
    real(4), pointer  :: hu_ptr_r4(:,:,:,:), lq_ptr_r4(:,:,:,:)

    if ( present(statevectorRef_opt) ) then
      call gsv_getField(stateVectorRef_opt,hu_trial,'HU')
    else
      if ( .not. gsv_containsNonZeroValues(stateVectorRefHU) ) then
        call rti_abort('HUtoLQ_tlm: do trials to stateVectorRefHU transform at higher level')
      end if
      call gsv_getField(stateVectorRefHU,hu_trial,'HU')
    end if

    if ( gsv_getDataKind(statevector) == 4 ) then
      call gsv_getField(statevector,hu_ptr_r4,'HU')
      call gsv_getField(statevector,lq_ptr_r4,'HU')

      do stepIndex = 1, statevector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1,gsv_getNumLev(statevector,vnl_varLevelFromVarname('HU'))
          do latIndex = statevector%myLatBeg, statevector%myLatEnd
            do lonIndex = statevector%myLonBeg, statevector%myLonEnd
              ! TODO: simplify the floating point precision conversions
              !     lq_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) =               &
              !                   hu_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) / &
              !          max(real(hu_trial(lonIndex,latIndex,levIndex,stepIndex,4)),MPC_MINIMUM_HU_R4)
              lq_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) =                   &
                   real(real(hu_ptr_r4(lonIndex,latIndex,levIndex,stepIndex),8) / &
                          max(hu_trial(lonIndex,latIndex,levIndex,stepIndex),MPC_MINIMUM_HU_R8), 4)
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do
    else
      call gsv_getField(statevector,hu_ptr_r8,'HU')
      call gsv_getField(statevector,lq_ptr_r8,'HU')

      do stepIndex = 1, statevector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1,gsv_getNumLev(statevector,vnl_varLevelFromVarname('HU'))
          do latIndex = statevector%myLatBeg, statevector%myLatEnd
            do lonIndex = statevector%myLonBeg, statevector%myLonEnd
              lq_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) =  &
                   hu_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) / &
                   max( hu_trial(lonIndex,latIndex,levIndex,stepIndex),&
                        MPC_MINIMUM_HU_R8)
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do
    end if

  end subroutine HUtoLQ_tlm

  !--------------------------------------------------------------------------
  ! LPRtoPR_gsv
  !--------------------------------------------------------------------------
  subroutine LPRtoPR_gsv(stateVector, statevectorOut_opt, allowOverWrite_opt)
    !
    ! :Purpose: Quantity of precipitation logarithm exponentiation
    !
    implicit none

    ! Arguments:
    type(struct_gsv),           intent(inout) :: stateVector
    type(struct_gsv), optional, intent(inout) :: statevectorOut_opt
    logical,          optional, intent(in)    :: allowOverWrite_opt

    ! Locals:
    integer :: lonIndex,latIndex,levIndex,stepIndex
    logical :: overWriteNeeded
    real(4), pointer :: pr_ptr_r4(:,:,:,:), lpr_ptr_r4(:,:,:,:)
    real(8), pointer :: pr_ptr_r8(:,:,:,:), lpr_ptr_r8(:,:,:,:)

    ! Check if overWrite of PR is needed, but not allowed
    overWriteNeeded = .false.
    if (present(statevectorOut_opt)) then
      if (.not. gsv_varExist(stateVectorOut_opt,'PR')) then
        overWriteNeeded = .true.
      end if
    else
      if (.not. gsv_varExist(stateVector,'PR')) then
        overWriteNeeded = .true.
      end if
    end if
    if (overWriteNeeded) then
      if(present(allowOverWrite_opt)) then
        if (.not.allowOverWrite_opt) then
          call rti_abort('LPRtoPR_gsv: allowOverWrite_opt is false, but PR not present in stateVector')
        end if
      else
        call rti_abort('LPRtoPR_gsv: allowOverWrite_opt not specified, but PR not present in stateVector')
      end if
    end if

    if ( gsv_getDataKind(stateVector) == 8 ) then

      if (present(statevectorOut_opt)) then
        if (gsv_varExist(stateVectorOut_opt,'PR')) then
          call gsv_getField(statevectorOut_opt,pr_ptr_r8,'PR')
        else
          call gsv_getField(statevectorOut_opt,pr_ptr_r8,'LPR')
        end if
      else
        if (gsv_varExist(stateVector,'PR')) then
          call gsv_getField(stateVector,pr_ptr_r8,'PR')
        else
          call gsv_getField(stateVector,pr_ptr_r8,'LPR')
        end if
      end if
      call gsv_getField(stateVector,lpr_ptr_r8,'LPR')

      do stepIndex = 1, stateVector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev(stateVector,vnl_varLevelFromVarname('LPR'))
          do latIndex = stateVector%myLatBeg, stateVector%myLatEnd
            do lonIndex = stateVector%myLonBeg, stateVector%myLonEnd
              if (lpr_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) > &
                  0.99D0*MPC_missingValue_R8) then

                pr_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) =   &
                     max( 0.0D0, exp( lpr_ptr_r8(lonIndex,latIndex,levIndex,&
                                      stepIndex)) - &
                          MPC_MINIMUM_PR_R8)
              else
                pr_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) = &
                    MPC_missingValue_R8
              end if
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    else

      if (present(statevectorOut_opt)) then
        if (gsv_varExist(stateVectorOut_opt,'PR')) then
          call gsv_getField(statevectorOut_opt,pr_ptr_r4,'PR')
        else
          call gsv_getField(statevectorOut_opt,pr_ptr_r4,'LPR')
        end if
      else
        if (gsv_varExist(stateVector,'PR')) then
          call gsv_getField(stateVector,pr_ptr_r4,'PR')
        else
          call gsv_getField(stateVector,pr_ptr_r4,'LPR')
        end if
      end if
      call gsv_getField(stateVector,lpr_ptr_r4,'LPR')

      do stepIndex = 1, stateVector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1,gsv_getNumLev(stateVector,vnl_varLevelFromVarname('LPR'))
          do latIndex = stateVector%myLatBeg, stateVector%myLatEnd
            do lonIndex = stateVector%myLonBeg, stateVector%myLonEnd
              if (lpr_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) > &
                  0.99*MPC_missingValue_R4) then

                pr_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) =   &
                     max( 0.0, exp( lpr_ptr_r4(lonIndex,latIndex,levIndex,&
                                    stepIndex)) - &
                          MPC_MINIMUM_PR_R4)
              else
                pr_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) = &
                    MPC_missingValue_R4
              end if
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    end if

    ! Change the variable name from LPR to PR if PR does not exist
    if (present(statevectorOut_opt)) then
      if (.not. gsv_varExist(stateVectorOut_opt,'PR')) then
        call gsv_modifyVarName(stateVectorOut_opt,'LPR','PR')
      end if
    else
      if (.not. gsv_varExist(stateVector,'PR')) then
        call gsv_modifyVarName(stateVector,'LPR','PR')
      end if
    end if

  end subroutine LPRtoPR_gsv

  !--------------------------------------------------------------------------
  ! LPRtoPR_ens
  !--------------------------------------------------------------------------
  subroutine LPRtoPR_ens(ens, allowOverWrite_opt)
    !
    ! :Purpose: Quantity of precipitation logarithm exponentiation
    !           (ensemble processing)
    !
    implicit none

    ! Arguments:
    type(struct_ens),  intent(inout) :: ens
    logical, optional, intent(in)    :: allowOverWrite_opt

    ! Locals:
    integer :: lonIndex, latIndex, levIndex, stepIndex, memberIndex
    integer :: myLatBeg, myLatEnd, myLonBeg, myLonEnd, varLevIndexLPR, varLevIndexPR
    logical :: overWriteNeeded
    real(4), pointer :: PR_ptr_r4(:,:,:,:), LPR_ptr_r4(:,:,:,:)

    ! Check if overWrite of PR is needed, but not allowed
    overWriteNeeded = .false.
    if (.not. ens_varExist(ens,'PR')) then
      overWriteNeeded = .true.
    end if
    if (overWriteNeeded) then
      if(present(allowOverWrite_opt)) then
        if (.not.allowOverWrite_opt) then
          call rti_abort('LPRtoPR_ens: allowOverWrite_opt is false, but PR not present in ensemble')
        end if
      else
        call rti_abort('LPRtoPR_ens: allowOverWrite_opt not specified, but PR not present in ensemble')
      end if
    end if

    call ens_getLatLonBounds(ens, myLonBeg, myLonEnd, myLatBeg, myLatEnd)

    levIndex = 1
    varLevIndexLPR = ens_getKFromLevVarName(ens, levIndex, 'LPR')
    if (ens_varExist(ens,'PR')) then
      varLevIndexPR = ens_getKFromLevVarName(ens, levIndex, 'PR')
    else
      varLevIndexPR = ens_getKFromLevVarName(ens, levIndex, 'LPR')
    end if

    LPR_ptr_r4 => ens_getOneLev_r4(ens,varLevIndexLPR)
    PR_ptr_r4  => ens_getOneLev_r4(ens,varLevIndexPR)

    do latIndex = myLatBeg, myLatEnd
      do lonIndex = myLonBeg, myLonEnd
        do stepIndex = 1, ens_getNumStep(ens)
          do memberIndex = 1, ens_getNumMembers(ens)
              PR_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =   &
                   max( 0.0, exp( LPR_ptr_r4(memberIndex,stepIndex,lonIndex,&
                                  latIndex)) - &
                        MPC_MINIMUM_PR_R4)
              ! maybe also impose minimum value of LPR
              !LPR_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =   &
              !     max(log(MPC_MINIMUM_PR_R4), LPR_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex))
          end do
        end do
      end do
    end do

    ! Change the variable name from LPR to PR if PR does not exist
    if (.not. ens_varExist(ens,'PR')) then
      call ens_modifyVarName(ens,'LPR','PR')
    end if

  end subroutine LPRtoPR_ens

  !--------------------------------------------------------------------------
  ! PRtoLPR_gsv
  !--------------------------------------------------------------------------
  subroutine PRtoLPR_gsv(stateVector, statevectorOut_opt)
    !
    ! :Purpose: Logarithmic transformation of quantity of precipitation
    !
    implicit none

    ! Arguments:
    type(struct_gsv),           intent(inout) :: stateVector
    type(struct_gsv), optional, intent(inout) :: statevectorOut_opt

    ! Locals:
    integer :: lonIndex,latIndex,levIndex,stepIndex
    real(4), pointer :: pr_ptr_r4(:,:,:,:), lpr_ptr_r4(:,:,:,:)
    real(8), pointer :: pr_ptr_r8(:,:,:,:), lpr_ptr_r8(:,:,:,:)

    if ( gsv_getDataKind(stateVector) == 8 ) then

      if (present(statevectorOut_opt)) then
        call gsv_getField(statevectorOut_opt,lpr_ptr_r8,'LPR')
      else
        call gsv_getField(stateVector,lpr_ptr_r8,'LPR')
      end if
      call gsv_getField(stateVector,pr_ptr_r8,'PR')

      do stepIndex = 1, stateVector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev(stateVector,vnl_varLevelFromVarname('PR'))
          do latIndex = stateVector%myLatBeg, stateVector%myLatEnd
            do lonIndex = stateVector%myLonBeg, stateVector%myLonEnd
              if (pr_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) > -1.0D0) then
                lpr_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) =  &
                     log( MPC_MINIMUM_PR_R8 + &
                          max(0.0d0,pr_ptr_r8(lonIndex,latIndex,levIndex,&
                                              stepIndex)))
              else
                lpr_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) = &
                    MPC_missingValue_R8
              end if
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    else

      if (present(statevectorOut_opt)) then
        call gsv_getField(statevectorOut_opt,lpr_ptr_r4,'LPR')
      else
        call gsv_getField(stateVector,lpr_ptr_r4,'LPR')
      end if
      call gsv_getField(stateVector,pr_ptr_r4,'PR')

      do stepIndex = 1, stateVector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1,gsv_getNumLev(stateVector,vnl_varLevelFromVarname('PR'))
          do latIndex = stateVector%myLatBeg, stateVector%myLatEnd
            do lonIndex = stateVector%myLonBeg, stateVector%myLonEnd
              if (pr_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) > -1.0) then
                lpr_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) =  &
                     log( MPC_MINIMUM_PR_R4 + &
                          max(0.0,pr_ptr_r4(lonIndex,latIndex,levIndex,&
                                            stepIndex)))
              else
                lpr_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) = &
                    MPC_missingValue_R4
              end if
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    end if

  end subroutine PRtoLPR_gsv

  !--------------------------------------------------------------------------
  ! LVIStoVIS
  !--------------------------------------------------------------------------
  subroutine LVIStoVIS(stateVector, statevectorOut_opt, allowOverWrite_opt)
    !
    ! :Purpose: Visibility logarithm exponentiation
    !
    implicit none

    ! Arguments:
    type(struct_gsv),           intent(inout) :: stateVector
    type(struct_gsv), optional, intent(inout) :: statevectorOut_opt
    logical,          optional, intent(in)    :: allowOverWrite_opt

    ! Locals:
    integer :: lonIndex,latIndex,levIndex,stepIndex
    logical :: overWriteNeeded
    real(4), pointer :: vis_ptr_r4(:,:,:,:), lvis_ptr_r4(:,:,:,:)
    real(8), pointer :: vis_ptr_r8(:,:,:,:), lvis_ptr_r8(:,:,:,:)

    ! Check if overWrite of PR is needed, but not allowed
    overWriteNeeded = .false.
    if (present(statevectorOut_opt)) then
      if (.not. gsv_varExist(stateVectorOut_opt,'PR')) then
        overWriteNeeded = .true.
      end if
    else
      if (.not. gsv_varExist(stateVector,'PR')) then
        overWriteNeeded = .true.
      end if
    end if
    if (overWriteNeeded) then
      if(present(allowOverWrite_opt)) then
        if (.not.allowOverWrite_opt) then
          call rti_abort('LVIStoVIS_gsv: allowOverWrite_opt is false, but PR not present in stateVector')
        end if
      else
        call rti_abort('LVIStoVIS_gsv: allowOverWrite_opt not specified, but PR not present in stateVector')
      end if
    end if

    if ( gsv_getDataKind(stateVector) == 8 ) then

      if (present(statevectorOut_opt)) then
        if (gsv_varExist(stateVectorOut_opt,'VIS')) then
          call gsv_getField(statevectorOut_opt,vis_ptr_r8,'VIS')
        else
          call gsv_getField(statevectorOut_opt,vis_ptr_r8,'LVIS')
        end if
      else
        if (gsv_varExist(stateVector,'VIS')) then
          call gsv_getField(stateVector,vis_ptr_r8,'VIS')
        else
          call gsv_getField(stateVector,vis_ptr_r8,'LVIS')
        end if
      end if
      call gsv_getField(stateVector,lvis_ptr_r8,'LVIS')

      do stepIndex = 1, stateVector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev( stateVector,&
                                        vnl_varLevelFromVarname('LVIS'))
          do latIndex = stateVector%myLatBeg, stateVector%myLatEnd
            do lonIndex = stateVector%myLonBeg, stateVector%myLonEnd
              vis_ptr_r8(lonIndex,latIndex,levIndex,stepIndex) = &
                  exp(lvis_ptr_r8(lonIndex,latIndex,levIndex,stepIndex))
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    else

      if (present(statevectorOut_opt)) then
        if (gsv_varExist(stateVectorOut_opt,'VIS')) then
          call gsv_getField(statevectorOut_opt,vis_ptr_r4,'VIS')
        else
          call gsv_getField(statevectorOut_opt,vis_ptr_r4,'LVIS')
        end if
      else
        if (gsv_varExist(stateVector,'VIS')) then
          call gsv_getField(stateVector,vis_ptr_r4,'VIS')
        else
          call gsv_getField(stateVector,vis_ptr_r4,'LVIS')
        end if
      end if
      call gsv_getField(stateVector,lvis_ptr_r4,'LVIS')

      do stepIndex = 1, stateVector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev( stateVector,&
                                        vnl_varLevelFromVarname('LVIS'))
          do latIndex = stateVector%myLatBeg, stateVector%myLatEnd
            do lonIndex = stateVector%myLonBeg, stateVector%myLonEnd
              vis_ptr_r4(lonIndex,latIndex,levIndex,stepIndex) = &
                  exp(lvis_ptr_r4(lonIndex,latIndex,levIndex,stepIndex))
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    end if

    ! Change the variable name from LVIS to VIS if VIS does not exist
    if (present(statevectorOut_opt)) then
      if (.not. gsv_varExist(stateVectorOut_opt,'VIS')) then
        call gsv_modifyVarName(stateVectorOut_opt,'LVIS','VIS')
      end if
    else
      if (.not. gsv_varExist(stateVector,'VIS')) then
        call gsv_modifyVarName(stateVector,'LVIS','VIS')
      end if
    end if

  end subroutine LVIStoVIS


  !--------------------------------------------------------------------------
  ! ZandP_tl
  !--------------------------------------------------------------------------
  subroutine ZandP_tl(stateVector)
    !
    ! :Purpose: Tangeant linear of height and pressure computation.
    !           The computation order depends on the native model
    !           representation (height or pressure based).
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: stateVector

    call czp_calcZandP_tl(statevector, stateVectorRefHeight)

  end subroutine ZandP_tl

  !--------------------------------------------------------------------------
  ! ZandP_ad
  !--------------------------------------------------------------------------
  subroutine ZandP_ad(stateVector)
    !
    ! :Purpose: Adjoint of the tangeant linear computation of both height and
    !           pressure. The computation order depends on the native model
    !           representation (height or pressure based).
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: stateVector

    call czp_calcZandP_ad(statevector, stateVectorRefHeight)

  end subroutine ZandP_ad

  !--------------------------------------------------------------------------
  ! UVtoVortDiv_gsv
  !--------------------------------------------------------------------------
  subroutine UVtoVortDiv_gsv(statevector)
    !
    ! :Purpose: Wind components to relative vorticity and divergence transformation.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector

    ! Locals:
    real(8), pointer  :: uu_ptr(:,:,:,:), vv_ptr(:,:,:,:)
    real(8), pointer  :: qr_ptr(:,:,:,:), dd_ptr(:,:,:,:)
    integer           :: stepIndex
    integer           :: nlev_M

    call gsv_getField(statevector,uu_ptr,'UU')
    call gsv_getField(statevector,vv_ptr,'VV')
    if (gsv_varExist(statevector,'QR') .and. &
        gsv_varExist(statevector,'DD')) then
      call gsv_getField(statevector,qr_ptr,'QR')
      call gsv_getField(statevector,dd_ptr,'DD')
    else
      call gsv_getField(statevector,qr_ptr,'UU')
      call gsv_getField(statevector,dd_ptr,'VV')
    end if

    nlev_M =  gsv_getNumLev  (statevector,'MM')

    if (  statevector%hco%global ) then
      call rti_abort('UVtoVortDiv_gsv: global mode not available')
    else
      do stepIndex = 1, statevector%numStep
        call lgt_UVToVortDiv(qr_ptr(:,:,:,stepIndex), dd_ptr(:,:,:,stepIndex), & ! OUT
                             uu_ptr(:,:,:,stepIndex), vv_ptr(:,:,:,stepIndex), & ! IN
                             nlev_M )                                            ! IN
      end do
    end if

  end subroutine UVtoVortDiv_gsv

  !--------------------------------------------------------------------------
  ! vortDivtoPsiChi_gsv
  !--------------------------------------------------------------------------
  subroutine vortDivToPsiChi_gsv(statevector)
    !
    ! :Purpose: Relative vorticity and divergence to stream function and
    !           velocity potential transformation.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector

    ! Locals:
    integer           :: stepIndex
    logical, save     :: firstTime = .true.
    real(8), pointer  :: qr_ptr(:,:,:,:), dd_ptr(:,:,:,:)
    real(8), pointer  :: pp_ptr(:,:,:,:), cc_ptr(:,:,:,:)
    type(struct_lst), save :: lst_lapl   ! Spectral transform Parameters for Vort/Div -> Psi/Chi
    integer :: nlev_M
    integer :: nTrunc

    nTrunc = max(statevector%hco%ni,statevector%hco%nj)/4 + 1

    if (gsv_varExist(statevector,'QR') .and. &
        gsv_varExist(statevector,'DD')) then
      call gsv_getField(statevector,qr_ptr,'QR')
      call gsv_getField(statevector,dd_ptr,'DD')
    else
      call gsv_getField(statevector,qr_ptr,'UU')
      call gsv_getField(statevector,dd_ptr,'VV')
    end if

    if (gsv_varExist(statevector,'PP') .and. &
        gsv_varExist(statevector,'CC')) then
      call gsv_getField(statevector,pp_ptr,'PP')
      call gsv_getField(statevector,cc_ptr,'CC')
    else
      call gsv_getField(statevector,pp_ptr,'UU')
      call gsv_getField(statevector,cc_ptr,'VV')
    end if

    nlev_M =  gsv_getNumLev  (statevector,'MM')

    if ( statevector%hco%global ) then
      call rti_abort('vortDivToPsiChi_gsv: global mode not available')
    else
      if (firstTime) then
        call lst_Setup(lst_lapl,                                & ! OUT
                       statevector%hco%ni, statevector%hco%nj,  & ! IN
                       statevector%hco%dlon, nTrunc,            & ! IN
                       'LatLonMN', nlev_M )                       ! IN
        firstTime = .false.
      end if

      do stepIndex = 1, statevector%numStep

        pp_ptr(:,:,:,stepIndex) = qr_ptr(:,:,:,stepIndex)
        cc_ptr(:,:,:,stepIndex) = dd_ptr(:,:,:,stepIndex)

        ! Vort -> Psi
        call lst_Laplacian(lst_lapl,                & ! IN
                           pp_ptr(:,:,:,stepIndex), & ! INOUT
                           'Inverse', nlev_M )        ! IN

        ! Div -> Chi
        call lst_Laplacian(lst_lapl,                & ! IN
                           cc_ptr(:,:,:,stepIndex), & ! INOUT
                           'Inverse', nlev_M )        ! IN

      end do

    end if

  end subroutine VortDivToPsiChi_gsv

  !--------------------------------------------------------------------------
  ! UVtoPsiChi_gsv
  !--------------------------------------------------------------------------
  subroutine UVtoPsiChi_gsv(statevector)
    !
    ! :Purpose: Wind components to stream function and velocity potential
    !           transformation.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector

    ! Locals:
    integer               :: stepIndex
    real(8), pointer      :: uu_ptr(:,:,:,:), vv_ptr(:,:,:,:)
    real(8), pointer      :: psi_ptr(:,:,:,:), chi_ptr(:,:,:,:)
    real(8), allocatable  :: gridState(:,:,:), spectralState(:,:,:)
    real(8)               :: dla2
    integer               :: nlev_M, levIndex
    integer               :: ila_mpiglobal, ila_mpilocal
    ! spectral transform configuration (saved)
    type(struct_gst), save :: gst
    integer, save :: nla_mpilocal, maxMyNla, ntrunc
    integer, save :: mymBeg,mymEnd,mymSkip,mymCount
    integer, save :: mynBeg,mynEnd,mynSkip,mynCount
    integer, save, pointer :: ilaList_mpiglobal(:), ilaList_mpilocal(:)

    write(*,*) 'UVtoPsiChi_gsv: starting'

    if ( .not. statevector%hco%global ) then

      call UVtoVortDiv_gsv    (statevector)
      call vortDivToPsiChi_gsv(statevector)

    else

      call gsv_getField(statevector,uu_ptr,'UU')
      call gsv_getField(statevector,vv_ptr,'VV')
      if (gsv_varExist(statevector,'PP') .and. &
          gsv_varExist(statevector,'CC')) then
        call gsv_getField(statevector,psi_ptr,'PP')
        call gsv_getField(statevector,chi_ptr,'CC')
      else
        call gsv_getField(statevector,psi_ptr,'UU')
        call gsv_getField(statevector,chi_ptr,'VV')
      end if
      nlev_M = gsv_getNumLev(statevector,'MM')

      if ( .not. gst%allocated ) then
        !ntrunc = statevector%nj
        ntrunc = 180
        call gst_setup(gst,statevector%ni,statevector%nj,ntrunc,2*nlev_M)
        call mmpi_setup_m(ntrunc,mymBeg,mymEnd,mymSkip,mymCount)
        call mmpi_setup_n(ntrunc,mynBeg,mynEnd,mynSkip,mynCount)
        call gst_ilaList_mpiglobal( gst,ilaList_mpiglobal,nla_mpilocal,maxMyNla,&
                                    mymBeg,mymEnd,mymSkip,mynBeg,mynEnd,&
                                    mynSkip)
        call gst_ilaList_mpilocal(gst,ilaList_mpilocal,mymBeg,mymEnd,mymSkip,&
                                  mynBeg,mynEnd,mynSkip)
      end if

      dla2   = ec_ra * ec_ra
      allocate(gridState(statevector%lonPerPE,statevector%latPerPE,2*nlev_M))
      allocate(spectralState(nla_mpilocal,2,2*nlev_M))

      do stepIndex = 1, statevector%numStep

        gridState(:,:,1:nlev_M)            = uu_ptr(:,:,:,stepIndex)
        gridState(:,:,(nlev_M+1):2*nlev_M) = vv_ptr(:,:,:,stepIndex)

        call gst_gdsp(gst,spectralState,gridState,nlev_M)

        do levIndex = 1, 2*nlev_M
          do ila_mpilocal = 1, nla_mpilocal
            ila_mpiglobal = ilaList_mpiglobal(ila_mpilocal)
            spectralState(ila_mpilocal,:,levIndex) =   &
                             spectralState(ila_mpilocal,:,levIndex) *   &
                             dla2*gst_getR1snp1(gst,ila_mpiglobal)
          enddo
        enddo

        call gst_speree(gst,spectralState,gridState)

        psi_ptr(:,:,:,stepIndex) = gridState(:,:,1:nlev_M)
        chi_ptr(:,:,:,stepIndex) = gridState(:,:,(nlev_M+1):2*nlev_M)

      end do

      write(*,*) 'deallocate'
      deallocate(gridState)
      deallocate(spectralState)

    end if

    write(*,*) 'UVtoPsiChi_gsv: finished'

  end subroutine UVtoPsiChi_gsv

  !--------------------------------------------------------------------------
  ! UVtoPsiChi_ens
  !--------------------------------------------------------------------------
  subroutine UVtoPsiChi_ens(ens)
    !
    ! :Purpose: Wind components to stream function and velocity potential
    !           transformation (ensemble processing).
    !
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ens

    ! Locals:
    type(struct_hco), pointer :: hco_ens
    type(struct_gsv)          :: gridStateVector_oneMember
    integer                   :: memberIndex

    write(*,*)
    write(*,*) 'gvt_UVtoPsiChi_ens: starting'

    hco_ens => ens_getHco(ens)

    !
    !- 1.  Create a working stateVector
    !
    call gsv_allocate(gridStateVector_oneMember, 1, hco_ens, ens_getVco(ens), &
                      varNames_opt=(/'UU','VV'/), &
                      datestamp_opt=tim_getDatestamp(), &
                      mpi_local_opt=.true., dataKind_opt=8)

    !
    !- 2.  Loop on members
    !
    do memberIndex = 1, ens_getNumMembers(ens)

      !- 2.1 Copy to a stateVector
      call ens_copyMember(ens, gridStateVector_oneMember, memberIndex)

      !- 2.2 Do the transform
      call UVtoPsiChi_gsv(gridStateVector_oneMember)

      !- 2.3 Put the result back in the input ensembleStateVector
      call ens_insertMember(ens, gridStateVector_oneMember, memberIndex)
    end do

    !
    !- 3. Cleaning
    !
    call gsv_deallocate(gridStateVector_oneMember)

    write(*,*) 'gvt_UVtoPsiChi_ens: finished'

  end subroutine UVtoPsiChi_ens

  !--------------------------------------------------------------------------
  ! UVtoVorDiv_ens
  !--------------------------------------------------------------------------
  subroutine UVtoVortDiv_ens(ens)
    !
    ! :Purpose: Wind components to relative vorticity and divergence transformation
    !           (ensemble processing)
    !
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ens

    ! Locals:
    type(struct_hco), pointer :: hco_ens
    type(struct_gsv)          :: gridStateVector_oneMember
    integer                   :: memberIndex

    write(*,*)
    write(*,*) 'gvt_UVtoVortDiv_ens: starting'

    hco_ens => ens_getHco(ens)

    if (hco_ens%global ) then
      call rti_abort('gvt_UVtoVortDiv_ens: global mode not yet available')
    end if

    !
    !- 1.  Create a working stateVector
    !
    call gsv_allocate(gridStateVector_oneMember, 1, hco_ens, ens_getVco(ens), &
                      varNames_opt=(/'UU','VV'/), &
                      datestamp_opt=tim_getDatestamp(), &
                      mpi_local_opt=.true., dataKind_opt=8)

    !
    !- 2.  Loop on members
    !
    do memberIndex = 1, ens_getNumMembers(ens)

      !- 2.1 Copy to a stateVector
      call ens_copyMember(ens, gridStateVector_oneMember, memberIndex)

      !- 2.2 Do the transform
      call UVtoVortDiv_gsv(gridStateVector_oneMember)

      !- 2.3 Put the result back in the input ensembleStateVector
      call ens_insertMember(ens, gridStateVector_oneMember, memberIndex)
    end do

    !
    !- 3. Cleaning
    !
    call gsv_deallocate(gridStateVector_oneMember)

    write(*,*) 'gvt_UVtoVortDiv_ens: finished'

  end subroutine UVtoVortDiv_ens

  !--------------------------------------------------------------------------
  ! calcZandP_nl_ens
  !--------------------------------------------------------------------------
  subroutine calcZandP_nl_ens(ens)
    !
    ! :Purpose: Compute 3D pressure (ensemble processing)
    !
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ens

    ! Locals:
    type(struct_hco), pointer :: hco_ens
    type(struct_gsv)          :: gridStateVector_oneMember
    integer                   :: memberIndex

    write(*,*)
    write(*,*) 'calcZandP_nl_ens: starting'

    hco_ens => ens_getHco(ens)

    !
    !- 1.  Create a working stateVector
    !
    call gsv_allocate(gridStateVector_oneMember, ens_getNumStep(ens), hco_ens, ens_getVco(ens), &
                      varNames_opt=(/'TT ','HU ','P0 ','Z_T','Z_M','P_T','P_M'/),                  &
                      datestamp_opt=tim_getDatestamp(), allocHeightSfc_opt=.true.,              &
                      mpi_local_opt=.true., dataKind_opt=8)

    ! Add HeighSfc and, if existing, HeightSfcLs
    call ens_copyHeightSfcToGsv(ens, gridStateVector_oneMember)

    !
    !- 2.  Loop on members
    !
    do memberIndex = 1, ens_getNumMembers(ens)

      !- 2.1 Copy to a stateVector
      call ens_copyMember(ens, gridStateVector_oneMember, memberIndex)

      !- 2.2 Do the transform
      call czp_calcZandP_nl(gridStateVector_oneMember)

      !- 2.3 Put the result back in the input ensembleStateVector
      call ens_insertMember(ens, gridStateVector_oneMember, memberIndex)
    end do

    !
    !- 3. Cleaning
    !
    call gsv_deallocate(gridStateVector_oneMember)

    write(*,*) 'calcZandP_nl_ens: finished'

  end subroutine calcZandP_nl_ens

  !--------------------------------------------------------------------------
  ! logCH_ens
  !--------------------------------------------------------------------------
  subroutine logCH_ens(ens,varName)
    !
    ! :Purpose: Logarithmic transformation of a chemical species concentration
    !           (ensemble processing)
    !
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ens
    character(len=4), intent(in)    :: varName

    ! Locals:
    integer           :: lonIndex, latIndex, levIndex, stepIndex, memberIndex
    integer           :: myLatBeg, myLatEnd, myLonBeg, myLonEnd
    character(len=4)  :: varName_ens
    real(4)           :: minVal
    real(4), pointer  :: ptr4d_r4(:,:,:,:)

    call ens_getLatLonBounds(ens, myLonBeg, myLonEnd, myLatBeg, myLatEnd)

    do levIndex = 1, ens_getNumVarLev(ens)

      varName_ens = ens_getVarNameFromVarLev(ens,levIndex)
      if ( trim(varName_ens) /= trim(varName) ) cycle

      ptr4d_r4 => ens_getOneLev_r4(ens,levIndex)
      minVal=real(gsv_minValVarKindCH(vnl_varListIndex(varName)),4)

      do latIndex = myLatBeg, myLatEnd
        do lonIndex = myLonBeg, myLonEnd
          do stepIndex = 1, ens_getNumStep(ens)
            do memberIndex = 1, ens_getNumMembers(ens)
              ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = &
                  log(max(ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex),&
                          minVal))
            end do
          end do
        end do
      end do

    end do

  end subroutine logCH_ens

  !--------------------------------------------------------------------------
  ! expCH_tlm
  !--------------------------------------------------------------------------
  subroutine expCH_tlm(statevector, varName, stateVectorRef_opt)
    !
    ! :Purpose: Tangent linear of exponentiation of chemical species
    !           concentration.
    !           Transform d[log(x)] to dx where x = 'stateVectorRef_opt',
    !           the input 'statevector' component is d[log(x)] and
    !           the output 'statevector' component is dx.
    !
    implicit none

    ! Arguments:
    type(struct_gsv),           intent(inout) :: statevector
    character(len=*),           intent(in)    :: varName
    type(struct_gsv), optional, intent(in)    :: statevectorRef_opt

    ! Locals:
    integer           :: lonIndex,latIndex,levIndex,stepIndex,varIndex
    real(8), pointer  :: var_ptr(:,:,:,:), logVar_ptr(:,:,:,:)
    real(8), pointer  :: var_trial(:,:,:,:)
    real(8)           :: minVal

    if ( present(statevectorRef_opt) ) then
       call gsv_getField(stateVectorRef_opt,var_trial,trim(varName))
    else
      varIndex = vnl_varListIndex(varName)
      if ( .not. varKindCHTrialsInitialized(varIndex) ) then
        call rti_abort('expCH_tlm: do trials to stateVectorRefChem transform at higher level')
      end if
      call gsv_getField(stateVectorTrialvarKindCH(varIndex),var_trial,&
                        trim(varName))
    end if

    call gsv_getField(statevector,var_ptr,trim(varName))
    call gsv_getField(statevector,logVar_ptr,trim(varName))

    minVal=gsv_minValVarKindCH(vnl_varListIndex(varName))

    do stepIndex = 1, statevector%numStep
      !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
      do levIndex = 1, gsv_getNumLev( statevector,&
                                      vnl_varLevelFromVarname(trim(varName)))
        do latIndex = statevector%myLatBeg, statevector%myLatEnd
          do lonIndex = statevector%myLonBeg, statevector%myLonEnd
            var_ptr(lonIndex,latIndex,levIndex,stepIndex) =  &
                logVar_ptr(lonIndex,latIndex,levIndex,stepIndex) &
                * max(var_trial(lonIndex,latIndex,levIndex,stepIndex),minVal)
          end do
        end do
      end do
      !$OMP END PARALLEL DO
    end do

  end subroutine expCH_tlm

  !--------------------------------------------------------------------------
  ! CH_bounds
  !--------------------------------------------------------------------------
  subroutine CH_bounds(statevector)
    !
    ! :Purpose: Impose boundary values to variables of CH kind.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector

    ! Locals:
    integer           :: varIndex,lonIndex,latIndex,levIndex,stepIndex
    real(8), pointer  :: var_ptr(:,:,:,:)
    real(8)           :: minVal
    character(len=4)  :: varName

    do varIndex = 1, vnl_numvarmax
      varName = vnl_varNameList(varIndex)
      if ( .not.gsv_varExist(varName=trim(varName)) ) cycle
      if ( vnl_varKindFromVarname(trim(varName)) /= 'CH' ) cycle

      call gsv_getField(statevector,var_ptr,trim(varName))

      minVal=gsv_minValVarKindCH(vnl_varListIndex(varName))

      do stepIndex = 1, statevector%numStep
        !$OMP PARALLEL DO PRIVATE(lonIndex,latIndex,levIndex)
        do levIndex = 1, gsv_getNumLev( statevector,&
                                        vnl_varLevelFromVarname(trim(varName)))
          do latIndex = statevector%myLatBeg, statevector%myLatEnd
            do lonIndex = statevector%myLonBeg, statevector%myLonEnd
              var_ptr(lonIndex,latIndex,levIndex,stepIndex) = &
                  max(var_ptr(lonIndex,latIndex,levIndex,stepIndex),minVal)
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do

    end do

  end subroutine CH_bounds

  !--------------------------------------------------------------------------
  ! gvt_oceanIceContinuous
  !--------------------------------------------------------------------------
  subroutine gvt_oceanIceContinuous(stateVector, stateVectorRef, outputVarName)
    !
    ! :Purpose: Solve laplaces equation at a subset of gridpoints
    !           subject to the boundary conditions imposed by the
    !           surrounding points.  Uses the method of sequential
    !           relaxation or Liebmann relaxation, which converges
    !           more rapidly than the simultaneous relaxation (see
    !           numerical weather analysis and prediction by P. D.
    !           Thompson, 1961, pp92-98). NOTE: this subroutine
    !           currently uses the oceanMask only for the first level.
    !           Therefore, if it is applied to 3D masked fields that
    !           have level-dependent masks, the code will abort so
    !           that the user can make the necessary adjustments to
    !           ensure the correct behaviour.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector
    type(struct_gsv), intent(in)    :: stateVectorRef
    character(len=*), intent(in)    :: outputVarName

    ! Locals:
    type(struct_gsv) :: statevector_analysis_1step_r8
    type(struct_gsv) :: statevector_trial_1step_r8
    real(8), pointer :: analysis_ptr(:,:,:,:), trial_ptr(:,:,:,:)
    real(8), pointer :: input_ptr(:,:,:,:)
    real(8)          :: alpha, factor, correc, rms, maxAbsCorr, basic
    integer :: lonIndex, latIndex, levIndex, stepIndex
    integer :: ipass, numPass, numCorrect
    logical :: orca12
    character(len=2) :: inputVarName

    ! abort if 3D mask is present, since we may not handle this situation correctly
    if (stateVector%oceanMask%nLev > 1) then
      call rti_abort('gvt_oceanIceContinuous: 3D mask present - this case not properly handled')
    end if

    ! allocate statevector for single time steps
    if (mmpi_myid < stateVector%numStep) then
      if (outputVarName == 'LG') then
        call gsv_allocate(stateVector_analysis_1step_r8, 1, stateVector%hco, &
                          stateVector%vco, mpi_local_opt = .false., &
                          dataKind_opt = 8, varNames_opt = (/'GL','LG'/))
        call gsv_allocate(stateVector_trial_1step_r8, 1, stateVectorRef%hco, &
                          stateVectorRef%vco, mpi_local_opt=.false., &
                          dataKind_opt=8, varNames_opt = (/'GL','LG'/))
      else if(outputVarName == 'TM') then
        call gsv_allocate(stateVector_analysis_1step_r8, 1, stateVector%hco, &
                          stateVector%vco, mpi_local_opt = .false., &
                          dataKind_opt = 8, varNames_opt = (/outputVarName/))
        call gsv_allocate(stateVector_trial_1step_r8, 1, stateVectorRef%hco, &
                          stateVectorRef%vco, mpi_local_opt = .false., &
                          dataKind_opt = 8, varNames_opt = (/outputVarName/))
      else
        call rti_abort('gvt_oceanIceContinuous: unrecognized variable name: '//trim(outputVarName))
      end if
    end if

    call gsv_transposeTilesToStep(stateVector_analysis_1step_r8, stateVector, 1)
    call gsv_transposeTilesToStep(stateVector_trial_1step_r8, stateVectorRef, 1)

    if (gsv_isAllocated(stateVector_analysis_1step_r8)) then

      if (outputVarName == 'LG') then
        inputVarName = 'GL'
      else
        inputVarName = outputVarName
      end if
      call gsv_getField(stateVector_analysis_1step_r8, input_ptr, inputVarName)
      call gsv_getField(stateVector_analysis_1step_r8, analysis_ptr, outputVarName)
      call gsv_getField(stateVector_trial_1step_r8, trial_ptr, outputVarName)

      alpha = 1.975d0
      if( gpos_gridIsOrca(stateVector%ni, stateVector%nj, real(stateVector%hco%lat2d_4,8), real(stateVector%hco%lon2d_4,8)) ) then
        orca12 = .true.
        numPass = 1000
        factor = alpha*0.88d0
      else
        orca12 = .false.
        numPass = 500
        factor = alpha
      end if

      write(*,*) 'gvt_oceanIceContinuous: Liebmann relaxation'
      write(*,*) 'gvt_oceanIceContinuous: Number of free points: ',  count(.not. stateVector%oceanMask%mask)
      write(*,*) 'gvt_oceanIceContinuous: Number of fixed points: ', count(      stateVector%oceanMask%mask)
      write(*,*) 'gvt_oceanIceContinuous: Total number of grid points: ', stateVector%ni*stateVector%nj
      write(*,*) 'gvt_oceanIceContinuous: Total number of iterations: ', numPass

      do stepIndex = 1, statevector%numStep
        write(*,*) 'gvt_oceanIceContinuous: stepIndex = ', stepIndex
        do levIndex = 1, gsv_getNumLev(statevector,vnl_varLevelFromVarname(outputVarName))

          write(*,*) 'gvt_oceanIceContinuous: levIndex = ',levIndex

          ! Initialisation
          do latIndex = 1, stateVector%nj
            do lonIndex = 1, stateVector%ni
              if (stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
                analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = input_ptr(lonIndex, latIndex, levIndex, stepIndex)
              else
                analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = trial_ptr(lonIndex, latIndex, levIndex, stepIndex)
              end if
            end do
          end do

          do ipass = 1, numPass

            rms = 0.0d0
            numCorrect = 0
            maxAbsCorr = 0.0d0

            if(stateVector%hco%grtyp == 'U') then

              do latIndex = 2, stateVector%nj/2-1
                do lonIndex = 2, stateVector%ni-1
                  if (.not. stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
                    basic = (analysis_ptr(lonIndex + 1, latIndex    , levIndex, stepIndex) + &
                             analysis_ptr(lonIndex - 1, latIndex    , levIndex, stepIndex) + &
                             analysis_ptr(lonIndex    , latIndex + 1, levIndex, stepIndex) + &
                             analysis_ptr(lonIndex    , latIndex - 1, levIndex, stepIndex)) / 4.0d0
                    correc = factor * (basic - analysis_ptr(lonIndex, latIndex, levIndex, stepIndex))
                    analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) + correc
                    rms = rms + correc * correc
                    numCorrect = numCorrect + 1
                    if(abs(correc) > maxAbsCorr) maxAbsCorr = abs(correc)
                  end if
                end do
              end do

              do latIndex = stateVector%nj/2 + 2, stateVector%nj-1
                do lonIndex = 2, stateVector%ni-1
                  if (.not. stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
                    basic = (analysis_ptr(lonIndex + 1, latIndex    , levIndex, stepIndex) + &
                             analysis_ptr(lonIndex - 1, latIndex    , levIndex, stepIndex) + &
                             analysis_ptr(lonIndex    , latIndex + 1, levIndex, stepIndex) + &
                             analysis_ptr(lonIndex    , latIndex - 1, levIndex, stepIndex)) / 4.0d0
                    correc = factor * (basic - analysis_ptr(lonIndex, latIndex, levIndex, stepIndex))
                    analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) + correc
                    rms = rms + correc * correc
                    numCorrect = numCorrect + 1
                    if(abs(correc) > maxAbsCorr) maxAbsCorr = abs(correc)
                  end if
                end do
              end do

            else

              do latIndex = 2, stateVector%nj-1
                do lonIndex = 2, stateVector%ni-1
                  if (.not. stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
                    basic = (analysis_ptr(lonIndex + 1, latIndex    , levIndex, stepIndex) + &
                             analysis_ptr(lonIndex - 1, latIndex    , levIndex, stepIndex) + &
                             analysis_ptr(lonIndex    , latIndex + 1, levIndex, stepIndex) + &
                             analysis_ptr(lonIndex    , latIndex - 1, levIndex, stepIndex)) / 4.0d0
                    correc = factor * (basic - analysis_ptr(lonIndex, latIndex, levIndex, stepIndex))
                    analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) + correc
                    rms = rms + correc * correc
                    numCorrect = numCorrect + 1
                    if(abs(correc) > maxAbsCorr) maxAbsCorr = abs(correc)
                  end if
                end do
              end do

            end if

            if( orca12 ) then
              ! Periodicity in the X direction
              lonIndex = 1
              do latIndex = 2, stateVector%nj-1
                if (.not. stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
                  basic = (analysis_ptr(lonIndex + 1, latIndex, levIndex, stepIndex) + &
                           analysis_ptr(stateVector%ni-2, latIndex, levIndex, stepIndex) + &
                           analysis_ptr(lonIndex, latIndex + 1, levIndex, stepIndex) + &
                           analysis_ptr(lonIndex, latIndex - 1, levIndex, stepIndex)) / 4.0d0
                  correc = factor * (basic - analysis_ptr(lonIndex, latIndex, levIndex, stepIndex))
                  analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) + correc
                  rms = rms + correc * correc
                  numCorrect = numCorrect + 1
                  if(abs(correc) > maxAbsCorr ) maxAbsCorr = abs(correc)
                end if
              end do
              lonIndex = stateVector%ni
              do latIndex = 2, stateVector%nj-1
                if (.not. stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
                  basic = (analysis_ptr(3, latIndex,  levIndex, stepIndex) + &
                           analysis_ptr(lonIndex - 1, latIndex, levIndex, stepIndex) + &
                           analysis_ptr(lonIndex, latIndex + 1, levIndex, stepIndex) + &
                           analysis_ptr(lonIndex, latIndex - 1, levIndex, stepIndex)) / 4.0d0
                  correc = factor * (basic - analysis_ptr(lonIndex, latIndex, levIndex, stepIndex))
                  analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) + correc
                  rms = rms + correc * correc
                  numCorrect = numCorrect + 1
                  if( abs(correc) > maxAbsCorr ) maxAbsCorr = abs(correc)
                end if
              end do
              ! North fold
              latIndex = stateVector%nj
              do lonIndex = 2, stateVector%ni-1
                if (.not. stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
                  basic = (analysis_ptr(lonIndex + 1, latIndex, levIndex, stepIndex)+&
                           analysis_ptr(lonIndex - 1, latIndex, levIndex, stepIndex)+&
                           analysis_ptr(stateVector%ni + 2 - lonIndex, latIndex - 2, levIndex, stepIndex) + &
                           analysis_ptr(stateVector%ni + 2 - lonIndex, latIndex - 1, levIndex, stepIndex) ) / 4.0d0
                  correc = factor*(basic - analysis_ptr(lonIndex, latIndex, levIndex, stepIndex))
                  analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) = analysis_ptr(lonIndex, latIndex, levIndex, stepIndex) + correc
                  rms = rms + correc * correc
                  numCorrect = numCorrect + 1
                  if(abs(correc) > maxAbsCorr) maxAbsCorr = abs(correc)
                end if
              end do
            end if

          end do

          if(numCorrect > 0) rms = sqrt(rms / real(numCorrect))

          write(*,*) 'gvt_oceanIceContinuous: number of points corrected = ', numCorrect
          write(*,*) 'gvt_oceanIceContinuous: RMS correction during last iteration: ', rms
          write(*,*) 'gvt_oceanIceContinuous: MAX absolute correction during last iteration: ', maxAbsCorr
          write(*,*) 'gvt_oceanIceContinuous: Field min value = ', minval(analysis_ptr(:,:,levIndex,stepIndex))
          write(*,*) 'gvt_oceanIceContinuous: Field max value = ', maxval(analysis_ptr(:,:,levIndex,stepIndex))

          if(maxAbsCorr > 1.0) then
            call rti_abort('gvt_oceanIceContinuous: Unstable algorithm !')
          end if

        end do
      end do

      if (outputVarName == 'LG') then
        !- Impose limits [0,1] on sea ice concentration analysis
        analysis_ptr(:,:,:,:) = min(analysis_ptr(:,:,:,:), 1.0d0)
        analysis_ptr(:,:,:,:) = max(analysis_ptr(:,:,:,:), 0.0d0)
      end if

    end if

    call gsv_transposeStepToTiles(stateVector_analysis_1step_r8, stateVector, 1)

    if (mmpi_myid < stateVector%numStep) then
      call gsv_deallocate(stateVector_analysis_1step_r8)
      call gsv_deallocate(stateVector_trial_1step_r8)
    end if

  end subroutine gvt_oceanIceContinuous

  !--------------------------------------------------------------------------
  ! gvt_SSTSpread
  !--------------------------------------------------------------------------
  subroutine gvt_SSTSpread(stateVector, variableName, maxBoxSize, subgrid)
    !
    ! :Purpose: Spread SST values on neigbouring land surface points
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: stateVector  ! state vector of SST analysis
    character(len=*), intent(in)    :: variableName ! variable name
    integer         , intent(in)    :: maxBoxSize   ! maximum box size of SST values spreading
    character(len=*), intent(in)    :: subgrid      ! spread SST values on neighbouring land points of "Yin" or "Yan" subgrid

    ! Locals:
    logical, allocatable :: isWaterValue(:,:)              ! .True. for water points, .False. for land points
    logical, allocatable :: updatedIsWaterValue(:,:)       ! If the current value is already updated, set it to .True.
    real(4), allocatable :: updatedField(:,:)              ! updated surface temperature on land
    real(4)              :: updatedValueSum
    integer              :: top, bottom, left, right, np
    integer              :: boxSize, k, l, m
    integer              :: in(100), jn(100), ngp
    integer              :: lonIndex, latIndex
    integer              :: latIndexBeg, latIndexEnd
    type(struct_gsv)     :: stateVector_1step
    real(8), pointer     :: field_ptr(:,:,:,:)

    write(*,'(a,i2,a)') 'gvt_SSTSpread: spread SST values on ', maxBoxSize,' neighbouring land points on '//trim(subgrid)//' subgrid...'
    if (trim(subgrid) == 'Yin') then
      latIndexBeg = 1
      latIndexEnd = stateVector%hco%nj / 2
    else if(trim(subgrid) == 'Yan') then
      latIndexBeg = stateVector%hco%nj / 2 + 1
      latIndexEnd = stateVector%hco%nj
    else
      call rti_abort('gvt_SSTSpread: unknown subgrid: '//trim(subgrid))
    end if

    ! abort if 3D mask is present, since we may not handle this situation correctly
    if (stateVector%oceanMask%nLev > 1) then
      call rti_abort('gvt_SSTSpread: 3D mask present - this case not properly handled')
    end if

    ! abort if 3D variable is present
    if( gsv_getNumLev(stateVector, vnl_varLevelFromVarname(variableName)) > 1) then
      call rti_abort('gvt_SSTSpread: 3D variable present - this case not properly handled')
    end if

    ! allocate statevector
    if (mmpi_myid < stateVector%numStep) then
      if(variableName == 'TM') then
        call gsv_allocate(stateVector_1step, 1, stateVector%hco, &
                          stateVector%vco, mpi_local_opt = .false., &
                          dataKind_opt = 8, varNames_opt = (/variableName/))
      else
        call rti_abort('gvt_SSTSpread: unrecognized variable name: '//trim(variableName))
      end if
    end if

    allocate(isWaterValue(1:stateVector%hco%ni, latIndexBeg:latIndexEnd))
    allocate(updatedIsWaterValue(1:stateVector%hco%ni, latIndexBeg:latIndexEnd))
    allocate(updatedField(1:stateVector%hco%ni, latIndexBeg:latIndexEnd))

    call gsv_transposeTilesToStep(stateVector_1step, stateVector, 1)

    if (gsv_isAllocated(stateVector_1step)) then

      call gsv_getField(stateVector_1step, field_ptr, variableName)

      ! Initialisation
      do latIndex = latIndexBeg, latIndexEnd
        do lonIndex = 1, stateVector%hco%ni
          if (stateVector%oceanMask%mask(lonIndex, latIndex, 1)) then
            isWaterValue(lonIndex, latIndex) = .True.
          else
            isWaterValue(lonIndex, latIndex) = .False.
          end if
          updatedField(lonIndex,latIndex) = real(field_ptr(lonIndex,latIndex,1,1), 4)
        end do
      end do
      updatedIsWaterValue(:,:) = isWaterValue(:,:)

      boxSizeLoop: do boxSize = 1, maxBoxSize

        do latIndex = latIndexBeg, latIndexEnd
          do lonIndex = 1, stateVector%hco%ni

            if (isWaterValue(lonIndex,latIndex)) cycle

            top    = latIndex + boxSize
            bottom = latIndex - boxSize
            left   = lonIndex - boxSize
            right  = lonIndex + boxSize

            np = 0
            l = bottom
            do k = left, right
              np = np + 1
              in(np) = k
              jn(np) = l
            end do
            k = right
            do l = bottom + 1, top
              np = np + 1
              in(np) = k
              jn(np) = l
            end do
            l = top
            do k = right - 1, left, -1
              np = np + 1
              in(np) = k
              jn(np) = l
            end do
            k = left
            do l = top - 1, bottom + 1, -1
              np = np + 1
              in(np) = k
              jn(np) = l
            end do

            ngp = 0
            updatedValueSum = 0.0
            do m = 1, np
              if (in(m) >= 1 .and. in(m) <= stateVector%hco%ni .and. &
                  jn(m) >= latIndexBeg .and. jn(m) <= latIndexEnd    ) then
                if (isWaterValue(in(m), jn(m))) then
                  ! TODO: simplify the floating point precision conversions
                  ! updatedValueSum = updatedValueSum + real(field_ptr(in(m), jn(m),1,1),4)
                  updatedValueSum = real( real(updatedValueSum,8) + field_ptr(in(m),jn(m),1,1), 4)
                  ngp = ngp + 1
                end if
              end if
            end do

            ! mark the grid point as being filled by interpolation on the grid
            if (ngp /= 0) then
              updatedIsWaterValue(lonIndex, latIndex) = .True.
              updatedField(lonIndex, latIndex) = updatedValueSum / real(ngp)
            end if

          end do
        end do

        isWaterValue(:,:) = updatedIsWaterValue(:,:)
        field_ptr(:, latIndexBeg:latIndexEnd, 1, 1) = updatedField(:,:)

      end do boxSizeLoop

      write(*,*) 'gvt_SSTSpread: Field min value = ', minval(field_ptr(:, latIndexBeg:latIndexEnd, 1, 1))
      write(*,*) 'gvt_SSTSpread: Field max value = ', maxval(field_ptr(:, latIndexBeg:latIndexEnd, 1, 1))

    end if

    call gsv_transposeStepToTiles(stateVector_1step, stateVector, 1)

    ! deallocate local arrays
    if (mmpi_myid < stateVector%numStep) then
      call gsv_deallocate(stateVector_1step)
    end if
    deallocate(isWaterValue)
    deallocate(updatedIsWaterValue)
    deallocate(updatedField)

  end subroutine gvt_SSTSpread

  !--------------------------------------------------------------------------
  ! gvt_iceLimits
  !--------------------------------------------------------------------------
  subroutine gvt_iceLimits(stateVector, variableName, spreadIceIncOverLakes)
    !
    ! :Purpose: Impose limits [0,1] on sea ice concentration analysis.
    !           Impose non negative value on sea ice thickness analysis.
    !           For lakes, the negative values are redistributed over
    !           points that have positive value, such that the average
    !           ice concentration over the lake is preserved.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: stateVector           ! state vector of sea ice concentration analysis
    character(len=*), intent(in)    :: variableName          ! variable name
    logical,          intent(in)    :: spreadIceIncOverLakes ! spread ice increment over lakes when outside [0,1]

    ! Locals:
    integer              :: gridptCount, lakeCount, iter
    integer              :: numPointsAccept
    integer              :: lonIndex, latIndex, xIndex, yIndex, lakeIndex
    integer              :: lonIndexVec(stateVector%ni*stateVector%nj), latIndexVec(stateVector%ni*stateVector%nj)
    logical              :: aWaterPoint(stateVector%ni,stateVector%nj)
    type(struct_gsv)     :: stateVector_1step
    real(8), pointer     :: seaIce_ptr(:,:,:,:)
    real(8)              :: excess
    real(8), parameter   :: maxLakeArea = 32000.0d0    ! (km^2)
    real(8)              :: lakeArea
    real(4)              :: area(stateVector%ni,stateVector%nj)
    integer              :: aLakePoint(stateVector%ni,stateVector%nj)

    ! Variables and functions required to write to RPN Standard files.
    integer  :: nmax
    integer  :: std_unit, ierr, ikey
    integer  :: nii, njj, nkk
    integer  :: dateo
    integer  :: ip1, ip2, ip3
    character(len=1) :: grtyp
    character(len=12) :: etiket

    if (variableName == 'GL') then
      call msg('gvt_iceLimits', 'Impose limits [0,1] on sea ice concentration...')
    else if (variableName == 'GE') then
      call msg('gvt_iceLimits', 'Impose non negative value on sea ice thickness...')
      call gsv_getField(stateVector, seaIce_ptr, variableName)
      seaIce_ptr(:,:,:,:) = max(seaIce_ptr(:,:,:,:), 0.0d0)
      return
    else
      call rti_abort('gvt_iceLimits: unrecognized variable name: '//trim(variableName))
    end if

    if (.not. spreadIceIncOverLakes) then
      call gsv_getField(stateVector, seaIce_ptr, variableName)
      seaIce_ptr(:,:,:,:) = min(seaIce_ptr(:,:,:,:), 1.0d0)
      seaIce_ptr(:,:,:,:) = max(seaIce_ptr(:,:,:,:), 0.0d0)
      return
    end if

    ! abort if 3D mask is present, since we may not handle this situation correctly
    if (stateVector%oceanMask%nLev > 1) then
      call rti_abort('gvt_iceLimits: 3D mask present - this case not properly handled')
    end if

    ! abort if 3D variable is present
    if( gsv_getNumLev(stateVector, vnl_varLevelFromVarname(variableName)) > 1) then
      call rti_abort('gvt_iceLimits: 3D variable present - this case not properly handled')
    end if

    ! allocate statevector
    if (mmpi_myid < stateVector%numStep) then
      if (stateVector%numStep > mmpi_nprocs) then
        call rti_abort('gvt_iceLimits: number of time steps ('//trim(utl_str(stateVector%numStep))// &
                       ') is larger than mpi tasks ('//trim(utl_str(mmpi_nprocs))//')')
      end if
      call gsv_allocate(stateVector_1step, 1, stateVector%hco, &
                        stateVector%vco, mpi_local_opt = .false., &
                        dataKind_opt = 8, varNames_opt = (/variableName/))
    end if

    call gsv_transposeTilesToStep(stateVector_1step, stateVector, 1)

    PROCEED: if (gsv_isAllocated(stateVector_1step)) then

      call gsv_getField(stateVector_1step, seaIce_ptr, variableName)

      ! The file "modelgrid" contains the grid cell area field "AREA".
      std_unit = 0
      ierr = fnom(std_unit, './modelgrid', 'RND+R/O', 0)
      nmax = fstouv(std_unit, 'RND')

      ! FST record parameters.
      dateo = -1
      etiket = ''
      ip1 = -1
      ip2 = -1
      ip3 = -1
      grtyp = ' '
      ikey = utl_fstlir_r4( area, std_unit, nii, njj, nkk, dateo, etiket, ip1, ip2, ip3, grtyp, 'AREA')
      if (ikey <= 0) then
        call rti_abort('gvt_iceLimits: field AREA not found in file RPN file modelgrid')
      end if

      ierr = fstfrm(std_unit)
      ierr = fclos(std_unit)

      ! Flag: undefined(-1), not a lake point(0), a lake point (1)
      aLakePoint(:,:) = -1

      ! Scan the grid for ice concentration values outside [0,1]
      LATINDEXLOOP: do latIndex = 1, stateVector%hco%nj
        LONINDEXLOOP: do lonIndex = 1, stateVector%hco%ni

          if (seaIce_ptr(lonIndex, latIndex, 1, 1) >= 0.0d0 .and. &
              seaIce_ptr(lonIndex, latIndex, 1, 1) <= 1.0d0 ) cycle LONINDEXLOOP

          ! This is for land points
          if (.not. stateVector%oceanMask%mask(lonIndex,latIndex,1)) then
            if (seaIce_ptr(lonIndex, latIndex, 1, 1) < 0.0d0) then
                seaIce_ptr(lonIndex, latIndex, 1, 1) = 0.0d0
            else
              seaIce_ptr(lonIndex, latIndex, 1, 1) = 1.0d0
            end if
            cycle LONINDEXLOOP
          end if

          if (aLakePoint(lonIndex,latIndex) == 0) then

            if (seaIce_ptr(lonIndex, latIndex, 1, 1) < 0.0d0) then
              seaIce_ptr(lonIndex, latIndex, 1, 1) = 0.0d0
            else
              seaIce_ptr(lonIndex, latIndex, 1, 1) = 1.0d0
            end if
            cycle LONINDEXLOOP

          end if

          ! Check if this is a lake, as a small enclosed body of water

          aWaterPoint(:,:) = .false.
          aWaterPoint(lonIndex,latIndex) = .true.
          gridptCount = 1
          lonIndexVec(gridptCount) = lonIndex
          latIndexVec(gridptCount) = latIndex

          lakeCount = 0
          lakeArea = area(lonIndex, latIndex)

          COUNT: do while(lakeCount /= gridptCount .and. lakeArea < maxLakeArea)

            LAKEINDEXLOOP: do lakeIndex = lakeCount+1, gridptCount

              if (lakeIndex == lakeCount+1) lakeCount = gridptCount

              do yIndex = max(1,latIndexVec(lakeIndex)-1), min(latIndexVec(lakeIndex)+1,statevector%nj)
                do xIndex = max(1,lonIndexVec(lakeIndex)-1), min(lonIndexVec(lakeIndex)+1,statevector%ni)
                  if (stateVector%oceanMask%mask(xIndex,yIndex,1) .and. .not. aWaterPoint(xIndex,yIndex)) then
                    aWaterPoint(xIndex,yIndex) = .true.
                    gridptCount = gridptCount + 1
                    lakeArea = lakeArea + area(xIndex, yIndex)
                    lonIndexVec(gridptCount) = xIndex
                    latIndexVec(gridptCount) = yIndex
                  end if
                end do
              end do

            end do LAKEINDEXLOOP

          end do COUNT

          do lakeIndex = 1, lakeCount

            xIndex = lonIndexVec(lakeIndex)
            yIndex = latIndexVec(lakeIndex)

            if (lakeArea < maxLakeArea) then ! Assuming it is a lake
              aLakePoint(xIndex,yIndex) = 1
            else
              aLakePoint(xIndex,yIndex) = 0
            end if

          end do

          INLAKE: if (lakeArea < maxLakeArea) then ! Assuming it is a lake

            excess = -1.0d0
            iter = 0
            ! The excess is the amount of ice outside the range [0,1]
            ! Iterations are done until all that excess is redistributed
            ! over the lake.
            EXCESSLOOP: do while (.not. utl_isEqual(excess, 0.0d0))

              excess = 0.0d0
              do lakeIndex = 1, gridptCount
                xIndex = lonIndexVec(lakeIndex)
                yIndex = latIndexVec(lakeIndex)
                if (seaIce_ptr(xIndex, yIndex, 1, 1) < 0.0d0) then
                  excess = excess + seaIce_ptr(xIndex, yIndex, 1, 1)
                  seaIce_ptr(xIndex, yIndex, 1, 1) = 0.0d0
                end if
                if (seaIce_ptr(xIndex, yIndex, 1, 1) > 1.0d0) then
                  excess = excess + (seaIce_ptr(xIndex, yIndex, 1, 1) - 1.0d0)
                  seaIce_ptr(xIndex, yIndex, 1, 1) = 1.0d0
                end if
              end do

              SIGN: if (excess < 0.0d0) then

                ! Count number of points where the excess can be distributed
                numPointsAccept = 0
                do lakeIndex = 1, gridptCount
                  xIndex = lonIndexVec(lakeIndex)
                  yIndex = latIndexVec(lakeIndex)
                  if (seaIce_ptr(xIndex, yIndex, 1, 1) > 0.0d0) numPointsAccept = numPointsAccept + 1
                end do

                ! Distribute equally amongst accepting points in the footprint
                do lakeIndex=1, gridptCount
                  xIndex = lonIndexVec(lakeIndex)
                  yIndex = latIndexVec(lakeIndex)
                  if (seaIce_ptr(xIndex, yIndex, 1, 1) > 0.0d0) then
                    seaIce_ptr(xIndex, yIndex, 1, 1) = seaIce_ptr(xIndex, yIndex, 1, 1) + excess/real(numPointsAccept,8)
                  end if
                end do

              else

                ! Count number of points where the excess can be distributed
                numPointsAccept = 0
                do lakeIndex = 1, gridptCount
                  xIndex = lonIndexVec(lakeIndex)
                  yIndex = latIndexVec(lakeIndex)
                  if (seaIce_ptr(xIndex, yIndex, 1, 1) < 1.0d0) numPointsAccept = numPointsAccept + 1
                end do

                ! Distribute equally amongst accepting points in the footprint
                do lakeIndex=1, gridptCount
                  xIndex = lonIndexVec(lakeIndex)
                  yIndex = latIndexVec(lakeIndex)
                  if (seaIce_ptr(xIndex, yIndex, 1, 1) < 1.0d0) then
                    seaIce_ptr(xIndex, yIndex, 1, 1) = seaIce_ptr(xIndex, yIndex, 1, 1) + excess/real(numPointsAccept,8)
                  end if
                end do

              end if SIGN

              iter = iter + 1
              if (iter > 100) then
                call rti_abort('gvt_iceLimits: Too many iterations.')
              end if

            end do EXCESSLOOP

          else

            if (seaIce_ptr(lonIndex, latIndex, 1, 1) < 0.0d0) then
              seaIce_ptr(lonIndex, latIndex, 1, 1) = 0.0d0
            else
              seaIce_ptr(lonIndex, latIndex, 1, 1) = 1.0d0
            end if

          end if INLAKE

        end do LONINDEXLOOP
      end do LATINDEXLOOP

    end if PROCEED

    call gsv_transposeStepToTiles(stateVector_1step, stateVector, 1)

    ! deallocate local arrays
    if (mmpi_myid < stateVector%numStep) then
      call gsv_deallocate(stateVector_1step)
    end if

  end subroutine gvt_iceLimits

  !--------------------------------------------------------------------------
  ! gvt_energyNorm
  !--------------------------------------------------------------------------
  function gvt_energyNorm(statevector_inout, statevector_ref,     &
                          latMin, latMax, lonMin, lonMax,         &
                          uvNorm, ttNorm, p0Norm, huNorm, tgNorm, &
                          straNorm) result(energyNorm)
    !
    ! :Purpose: Computes energy norms
    !           For some positive definite symmetric matrix defining the energy,
    !             total energy = x^T * C * x
    !             statevector_inout = C * statevector_inout
    !           (Buehner, Du and Bedard, 2018)
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector_inout ! This state vector should represent a state difference
    type(struct_gsv), intent(in)    :: statevector_ref   ! This should be a full state
    real(8),          intent(in)    :: latMin ! minimum latitude of the domain to compute the energy norm
    real(8),          intent(in)    :: latMax ! maximum latitude of the domain to compute the energy norm
    real(8),          intent(in)    :: lonMin ! minimum longitude of the domain to compute the energy norm
    real(8),          intent(in)    :: lonMax ! maximum longitude of the domain to compute the energy norm
    logical,          intent(in)    :: uvNorm ! should the winds be included in the energy norm computation
    logical,          intent(in)    :: ttNorm ! should the temperature be included in the energy norm computation
    logical,          intent(in)    :: p0Norm ! should the surface pressure be included in the energy norm computation
    logical,          intent(in)    :: huNorm ! should the humidity be included in the energy norm computation
    logical,          intent(in)    :: tgNorm ! should the surface temperature be included in the energy norm computation
    logical,          intent(in)    :: straNorm ! should the energy norm be computed in the stratosphere (if not, then only consider levels below 100 hPa)

    ! Result:
    type(struct_gvt_energyNorm) :: energyNorm ! This structure contains all the components of the energy norm

    ! Constants:
    real(8), parameter :: T_r = 280.0D0 ! Kelvin
    real(8), parameter :: Psfc_r = 100000.0D0 ! unit Pa
    real(8), parameter :: PstratoTop = 100.0D0 ! unit Pa
    real(8), parameter :: PstratoBottom = 10000.0D0 ! unit Pa
    real(8), parameter :: sigma = 0.3 ! weight factor for humidity

    ! Locals:
    type(struct_gsv)     :: statevector_pressure
    integer              :: stepIndex, lonIndex, levIndex, latIndex, lonIndex2, latIndex2, nLev_M, nLev_T
    real(8)              :: scaleFactor, scaleFactorConst, scaleFactorLat, scaleFactorLon, scaleFactorLev
    real(8)              :: pfac, tfac, qfac
    real(8)              :: sumScale , sumeu, sumev, sumep, sumet, sumeq
    real(8), pointer     :: field_UU(:,:,:,:), field_VV(:,:,:,:), field_T(:,:,:,:), field_LQ(:,:,:,:)
    real(8), pointer     :: field_Psfc(:,:,:,:), field_TG(:,:,:,:),Psfc_ptr(:,:,:)
    real(8), pointer     :: Press_T(:,:,:), Press_M(:,:,:)
    real(8), allocatable :: Psfc_ref(:,:)

    if (mmpi_myid == 0) write(*,*) 'gvt_energyNorm: START'
    nullify(Press_T,Press_M)

    ! the factors for TT, HU and Ps (for wind is 1)
    tfac = mpc_cp_dry_air_r8/T_r                                 ! temperature factor (c_p/T_r)
    qfac = sigma*mpc_heat_condens_water_r8**2/(mpc_cp_dry_air_r8*T_r)  ! humidity factor ( (l_p*l_p)/(c_p*T_r) )
    pfac = mpc_rgas_dry_air_r8*T_r/(Psfc_r**2)                   ! surface pressure factor (R*T_r/Psfc_r^2)

    if (.not. gsv_isAllocated(statevector_inout)) then
      call rti_abort('gvt_energyNorm: gridStateVector_inout not yet allocated')
    end if

    nLev_M = gsv_getNumLev(statevector_inout,'MM')
    nLev_T = gsv_getNumLev(statevector_inout,'TH')

    ! compute 3D pressure fields
    if (statevector_ref%vco%vCode == 21001) then
      call gsv_allocate(statevector_pressure, 1, statevector_ref%hco, statevector_ref%vco, &
                        mpi_local_opt=.true., allocHeight_opt=.true., allocPressure_opt=.true., &
                        allocHeightSfc_opt=.true.)
      call gsv_copy(statevector_ref, statevector_pressure, allowVarMismatch_opt=.true.)
      call czp_calcPressure_nl(statevector_pressure)
      call gsv_getField(statevector_pressure,Press_M,'P_M')
      call gsv_getField(statevector_pressure,Press_T,'P_T')
    else
      call gsv_getField(statevector_ref,Psfc_ptr,'P0')
      allocate(Psfc_ref(statevector_inout%lonPerPE,statevector_inout%latPerPE))
      Psfc_ref(:,:) = Psfc_ptr(statevector_inout%myLonBeg:statevector_inout%myLonEnd,  &
                      statevector_inout%myLatBeg:statevector_inout%myLatEnd, 1)
      call czp_fetch3DLevels(statevector_inout%vco, Psfc_ref, &
                             fldM_opt=Press_M, fldT_opt=Press_T)
    end if
    
    ! dlat * dlon
    scaleFactorConst = statevector_inout%hco%dlat*statevector_inout%hco%dlon

    ! for wind components if to include in Norm calculation
    call gsv_getField(statevector_inout,field_UU,'UU')
    call gsv_getField(statevector_inout,field_VV,'VV')

    sumeu = 0.0D0
    sumev = 0.0D0
    sumScale = 0.0D0
    if (uvNorm) then
      do levIndex = 1, nLev_M
        do stepIndex = 1, statevector_inout%numStep
          do latIndex = statevector_inout%myLatBeg, statevector_inout%myLatEnd
            latIndex2 = latIndex - statevector_inout%myLatBeg + 1
            scaleFactorLat = findScaleFactorLat(statevector_inout%hco%lat(latIndex), latMin, latMax)
            do lonIndex = statevector_inout%myLonBeg, statevector_inout%myLonEnd
              scaleFactorLon = findScaleFactorLon(statevector_inout%hco%lon(lonIndex), lonMin, lonMax)

              lonIndex2 = lonIndex - statevector_inout%myLonBeg + 1
              scaleFactorLev = findScaleFactorLev_M(levIndex, Press_T(lonIndex2,latIndex2,:), &
                                                    Press_M(lonIndex2,latIndex2,nLev_M), nLev_M, nLev_T, &
                                                    straNorm, PstratoTop, PstratoBottom)

              scaleFactor = scaleFactorConst * scaleFactorLat * scaleFactorLon * scaleFactorLev
              sumScale = sumScale + scaleFactor

              sumeu = sumeu + &
                      0.5 * field_UU(lonIndex,latIndex,levIndex,stepIndex) * field_UU(lonIndex,latIndex,levIndex,stepIndex) * scaleFactor
              sumev = sumev + &
                      0.5 * field_VV(lonIndex,latIndex,levIndex,stepIndex) * field_VV(lonIndex,latIndex,levIndex,stepIndex) * scaleFactor

              field_UU(lonIndex,latIndex,levIndex,stepIndex) = &
                   field_UU(lonIndex,latIndex,levIndex,stepIndex) * 0.5 * scaleFactor
              field_VV(lonIndex,latIndex,levIndex,stepIndex) = &
                   field_VV(lonIndex,latIndex,levIndex,stepIndex) * 0.5 * scaleFactor
            end do !lonIndex
          end do !latIndex
        end do ! stepIndex
      end do ! levIndex
      call mmpi_allreduce_sumreal8scalar(sumeu)
      call mmpi_allreduce_sumreal8scalar(sumev)
      call mmpi_allreduce_sumreal8scalar(sumScale)
      sumeu = sumeu/sumScale
      sumev = sumev/sumScale

      field_UU(:,:,:,:) = field_UU(:,:,:,:)/sumScale
      field_VV(:,:,:,:) = field_VV(:,:,:,:)/sumScale
    else
      field_UU(:,:,:,:) = field_UU(:,:,:,:)*0.0D0
      field_VV(:,:,:,:) = field_VV(:,:,:,:)*0.0D0
    end if ! if uvNorm

    if (mmpi_myid == 0)  write(*,*) 'gvt_energyNorm: energy for UU=', sumeu
    if (mmpi_myid == 0)  write(*,*) 'gvt_energyNorm: energy for VV=', sumev
    energyNorm%uu = sumeu
    energyNorm%vv = sumev

    ! for Temperature
    call gsv_getField(statevector_inout,field_T,'TT')
    sumScale = 0.0D0
    sumet = 0.0D0
    if (ttNorm) then
      do levIndex = 1, nLev_T
        do stepIndex = 1, statevector_inout%numStep
          do latIndex = statevector_inout%myLatBeg, statevector_inout%myLatEnd
            latIndex2 = latIndex - statevector_inout%myLatBeg + 1
            scaleFactorLat = findScaleFactorLat(statevector_inout%hco%lat(latIndex), latMin, latMax)
            do lonIndex = statevector_inout%myLonBeg, statevector_inout%myLonEnd
              scaleFactorLon = findScaleFactorLon(statevector_inout%hco%lon(lonIndex), lonMin, lonMax)

              lonIndex2 = lonIndex - statevector_inout%myLonBeg + 1
              scaleFactorLev = findScaleFactorLev_T(levIndex, Press_T(lonIndex2,latIndex2,:), &
                                                    Press_M(lonIndex2,latIndex2,:),           &
                                                    nLev_T, straNorm, PstratoTop, PstratoBottom)

              scaleFactor = scaleFactorConst * scaleFactorLat * scaleFactorLon * scaleFactorLev
              sumet = sumet + &
                   0.5 * tfac * field_T(lonIndex,latIndex,levIndex,stepIndex) * field_T(lonIndex,latIndex,levIndex,stepIndex) * scaleFactor
              sumScale = sumScale + scaleFactor
              field_T(lonIndex,latIndex,levIndex,stepIndex) = &
                           field_T(lonIndex,latIndex,levIndex,stepIndex) * 0.5 * tfac * scaleFactor
            end do
          end do
        end do ! stepIndex
      end do ! levIndex
      call mmpi_allreduce_sumreal8scalar(sumet)
      call mmpi_allreduce_sumreal8scalar(sumScale)
      sumet = sumet/sumScale
      field_T(:,:,:,:) = field_T(:,:,:,:)/sumScale
    else
      field_T(:,:,:,:) = field_T(:,:,:,:)*0.0D0
    end if ! if ttNorm

    if (mmpi_myid == 0)  write(*,*) 'gvt_energyNorm: energy for TT=', sumet
    energyNorm%tt = sumet

    ! humidity (set to zero, for now)
    call gsv_getField(statevector_inout,field_LQ,'HU')
    sumScale = 0.0D0
    sumeq = 0.0D0
    if (huNorm) then
      do levIndex = 1, nLev_T
        do stepIndex = 1, statevector_inout%numStep
          do latIndex = statevector_inout%myLatBeg, statevector_inout%myLatEnd
            latIndex2 = latIndex - statevector_inout%myLatBeg + 1
            scaleFactorLat = findScaleFactorLat(statevector_inout%hco%lat(latIndex), latMin, latMax)

            do lonIndex = statevector_inout%myLonBeg, statevector_inout%myLonEnd
              scaleFactorLon = findScaleFactorLon(statevector_inout%hco%lon(lonIndex), lonMin, lonMax)
              lonIndex2 = lonIndex - statevector_inout%myLonBeg + 1
              scaleFactorLev = findScaleFactorLev_T(levIndex, Press_T(lonIndex2,latIndex2,:), &
                                                    Press_M(lonIndex2,latIndex2,:),           &
                                                    nLev_T, straNorm, PstratoTop, PstratoBottom)

              scaleFactor = scaleFactorConst * scaleFactorLat * scaleFactorLon * scaleFactorLev
              sumScale = sumScale + scaleFactor

              sumeq = sumeq + 0.5 * qfac * &
                    field_LQ(lonIndex,latIndex,levIndex,stepIndex) * field_LQ(lonIndex,latIndex,levIndex,stepIndex) * scaleFactor

              field_LQ(lonIndex,latIndex,levIndex,stepIndex) = &
                       field_LQ(lonIndex,latIndex,levIndex,stepIndex) * 0.5 * scaleFactor * qfac

            end do
          end do
        end do ! stepIndex
      end do ! latIndex
      call mmpi_allreduce_sumreal8scalar(sumScale)
      call mmpi_allreduce_sumreal8scalar(sumeq)
      sumeq = sumeq/sumScale
      field_LQ(:,:,:,:) = field_LQ(:,:,:,:)/sumScale
    else
      field_LQ(:,:,:,:) = field_LQ(:,:,:,:)*0.0D0
    end if ! if huNorm

    if (mmpi_myid == 0)  write(*,*) 'gvt_energyNorm: energy for HU=', sumeq
    energyNorm%hu = sumeq

    ! surface pressure
    call gsv_getField(statevector_inout,field_Psfc,'P0')
    sumScale = 0.0D0
    sumep = 0.0
    if (p0Norm .and. .not.straNorm) then
      do stepIndex = 1, statevector_inout%numStep
        do latIndex = statevector_inout%myLatBeg, statevector_inout%myLatEnd
          scaleFactorLat = findScaleFactorLat(statevector_inout%hco%lat(latIndex), latMin, latMax)
          do lonIndex = statevector_inout%myLonBeg, statevector_inout%myLonEnd
            scaleFactorLon = findScaleFactorLon(statevector_inout%hco%lon(lonIndex), lonMin, lonMax)
            scaleFactor = scaleFactorConst * scaleFactorLat * scaleFactorLon
            sumScale = sumScale + scaleFactor
            sumep = sumep + 0.5 * pfac * &
                 field_Psfc(lonIndex,latIndex,1,stepIndex) * field_Psfc(lonIndex,latIndex,1,stepIndex) * scaleFactor
            field_Psfc(lonIndex,latIndex,1,stepIndex) = &
                 field_Psfc(lonIndex,latIndex,1,stepIndex) * 0.5 * scaleFactor * pfac
          end do
        end do ! latIndex
      end do ! stepIndex

      call mmpi_allreduce_sumreal8scalar(sumep)
      call mmpi_allreduce_sumreal8scalar(sumScale)
      sumep = sumep/sumScale
      field_Psfc(:,:,:,:) =  field_Psfc(:,:,:,:)/sumScale
    else
      field_Psfc(:,:,:,:) =  field_Psfc(:,:,:,:)*0.0D0
    end if ! if p0Norm

    if (mmpi_myid == 0)  write(*,*) 'gvt_energyNorm: energy for Ps=', sumep
    energyNorm%p0 = sumep

    ! skin temperature (set to zero for now)
    call gsv_getField(statevector_inout,field_TG,'TG')
    sumScale = 0.0D0
    if (tgNorm .and. .not.straNorm) then
      do stepIndex = 1, statevector_inout%numStep
        do latIndex = statevector_inout%myLatBeg, statevector_inout%myLatEnd
          scaleFactorLat = findScaleFactorLat(statevector_inout%hco%lat(latIndex), latMin, latMax)
          do lonIndex = statevector_inout%myLonBeg, statevector_inout%myLonEnd
            scaleFactorLon = findScaleFactorLon(statevector_inout%hco%lon(lonIndex), lonMin, lonMax)
            scaleFactor = scaleFactorConst * scaleFactorLat * scaleFactorLon
            sumScale = sumScale + scaleFactor
            field_TG(lonIndex,latIndex,1,stepIndex) = &
                 field_TG(lonIndex,latIndex,1,stepIndex) * 0.5 * scaleFactor * 0.0
          end do
        end do ! latIndex
      end do ! stepIndex
      call mmpi_allreduce_sumreal8scalar(sumScale)
      field_TG(:,:,:,:) = field_TG(:,:,:,:)/sumScale
    else
      field_TG(:,:,:,:) = field_TG(:,:,:,:)*0.0D0
    end if ! if tgNorm

    energyNorm%total = sumeu + sumev + sumet + sumep + sumeq
    if (mmpi_myid == 0) write(*,*) 'gvt_energyNorm: energy for total=', energyNorm%total
    if (statevector_ref%vco%vCode /= 21001) then
      deallocate(Press_T,Press_M)
      deallocate(Psfc_ref)
    end if

    if (mmpi_myid == 0) write(*,*) 'gvt_energyNorm: END'

  end function gvt_energyNorm

  !--------------------------------------------------------------------------
  ! findScaleFactorLat
  !--------------------------------------------------------------------------
  function findScaleFactorLat(latitude, latMin, latMax) result(scaleFactorLat)
    !
    ! :Purpose: Computes the scale factor accounting for latitude
    !
    implicit none

    ! Arguments:
    real(8), intent(in) :: latitude ! latitude of the point for which we need the scaling factor
    real(8), intent(in) :: latMin   ! minimum latitude of the domain to compute the energy norm
    real(8), intent(in) :: latMax   ! maximum latitude of the domain to compute the energy norm

    ! Result:
    real(8) :: scaleFactorLat ! scaling factor along latitude for that latitude

    ! If latitude is out of the domain where we want to compute the energy norm, we put scaleFactorLat = 0.
    if (latitude >= latMin .and. latitude <= latMax) then
      scaleFactorLat = cos(latitude)
    else
      scaleFactorLat = 0.0D0
    end if

  end function findScaleFactorLat

  !--------------------------------------------------------------------------
  ! findScaleFactorLon
  !--------------------------------------------------------------------------
  function findScaleFactorLon(longitude, lonMin, lonMax) result(scaleFactorLon)
    !
    ! :Purpose: Computes the scale factor accounting for longitude
    !
    implicit none

    ! Arguments:
    real(8), intent(in) :: longitude ! longitude of the point for which we need the scaling factor
    real(8), intent(in) :: lonMin    ! minimum longitude of the domain to compute the energy norm
    real(8), intent(in) :: lonMax    ! maximum longitude of the domain to compute the energy norm

    ! Result:
    real(8) :: scaleFactorLon ! scaling factor along longitude for that longitude

    ! If longitude is out of the domain where we want to compute the energy norm, we put scaleFactorLon = 0.
    if (longitude >= lonMin .and. longitude <= lonMax) then
      scaleFactorLon = 1.0D0
    else
      scaleFactorLon = 0.0D0
    end if

  end function findScaleFactorLon

  !--------------------------------------------------------------------------
  ! findScaleFactorLev_M
  !--------------------------------------------------------------------------
  function findScaleFactorLev_M(levIndex, columnPressT, surfacePressM, nLev_M, nLev_T, &
                                straNorm, PstratoTop, PstratoBottom) &
                                     result(scaleFactorLev)
    !
    ! :Purpose: Computes the scale factor accounting for momentum vertical levels
    !
    implicit none

    ! Arguments:
    integer,          intent(in) :: levIndex ! index in the vertical axis in the vectors 'columPressT' and 'columnPressM'
    real(8), pointer, intent(in) :: columnPressT(:) ! the pressure for each 'thermodynamic level' (indexed by 'levIndex')
    real(8),          intent(in) :: surfacePressM   ! pressure of the lowest momentum level
    integer,          intent(in) :: nLev_M ! number of momentum levels
    integer,          intent(in) :: nLev_T ! number of thermodynamic levels
    logical,          intent(in) :: straNorm ! decides if whether or not we should compute the energy norm in the statostphere
    real(8),          intent(in) :: PstratoTop ! defines the top level, in hPa, of the statosphere
    real(8),          intent(in) :: PstratoBottom ! defines the top level, in hPa, of the statosphere

    ! Result:
    real(8) :: scaleFactorLev ! scaling factor to apply to the energy norm computation at that level at this point

    ! do all thermo levels for which there is a momentum level above and below
    if ( straNorm ) then ! for strato Norm
      if ( levIndex == nLev_M .or. levIndex == 1 .or. &
           columnPressT(levIndex) < PstratoTop .or. &
           columnPressT(levIndex) > PstratoBottom ) then
        scaleFactorLev = 0.0D0
      else
        scaleFactorLev = columnPressT(levIndex+1) - columnPressT(levIndex)
      end if
    else
      if ( levIndex == nLev_M ) then ! surface
        scaleFactorLev = surfacePressM-columnPressT(nLev_T-1)
        ! Here we are mixing diagnostic level and first
        ! prognostic levels and there is not guarantee that
        ! it will ever be a monotonic progression.  So, if
        ! happends to be negative, set it to 0 instead.
        if ( scaleFactorLev < 0.0D0 ) then
          scaleFactorLev = 0.0D0
        end if
      else if ( columnPressT(levIndex) < PstratoBottom ) then
        scaleFactorLev = 0.0D0
      else
        scaleFactorLev = columnPressT(levIndex+1) - columnPressT(levIndex)
      end if
    end if

  end function findScaleFactorLev_M

  !--------------------------------------------------------------------------
  ! findScaleFactorLev_T
  !--------------------------------------------------------------------------
  function findScaleFactorLev_T(levIndex, columnPressT, columnPressM, nLev_T, &
                                straNorm, PstratoTop, PstratoBottom)  &
                                     result(scaleFactorLev)
    !
    ! :Purpose: Computes the scale factor accounting for thermodynamic vertical levels
    !
    implicit none

    ! Arguments:
    integer,          intent(in) :: levIndex ! index in the vertical axis in the arrays 'Press_T' and 'Press_M'
    real(8), pointer, intent(in) :: columnPressT(:) ! the pressure for each 'thermodynamic level' (indexed by 'levIndex')
    real(8), pointer, intent(in) :: columnPressM(:) ! array containing the pressure for each lat-lon-'momentum level'
    integer,          intent(in) :: nLev_T ! number of thermodynamic levels
    logical,          intent(in) :: straNorm ! decides if whether or not we should compute the energy norm in the statostphere
    real(8),          intent(in) :: PstratoTop ! defines the top level, in hPa, of the statosphere
    real(8),          intent(in) :: PstratoBottom ! defines the top level, in hPa, of the statosphere

    ! Result:
    real(8) :: scaleFactorLev ! scaling factor to apply to the energy norm computation at that level at this point

    ! do all thermodynamic levels for which there is a momentum level above and below
    if ( straNorm ) then ! for strato norm
      if ( levIndex == nLev_T .or. levIndex == 1 ) then
        scaleFactorLev = 0.0D0
      else if ( columnPressM(levIndex-1) < PstratoTop .or. &
                columnPressM(levIndex-1) > PstratoBottom ) then
        scaleFactorLev = 0.0D0
      else
        scaleFactorLev = columnPressM(levIndex) - columnPressM(levIndex-1)
      end if
    else
      if ( levIndex == nLev_T ) then ! surface
        scaleFactorLev =  columnPressT(nLev_T)-columnPressT(nLev_T-1)
        ! Here we are mixing diagnostic level and first
        ! prognostic levels and there is not guarantee that
        ! it will ever be a monotonic progression.  So, if
        ! happends to be negative, set it to 0 instead.
        if ( scaleFactorLev < 0.0D0 ) then
          scaleFactorLev = 0.0D0
        end if
      else if ( levIndex == 1 ) then ! top
        scaleFactorLev = 0.0D0
      else if ( columnPressM(levIndex-1) < PstratoBottom ) then
        scaleFactorLev = 0.0D0
      else
        scaleFactorLev = columnPressM(levIndex) - columnPressM(levIndex-1)
      end if
    end if

  end function findScaleFactorLev_T

end module gridVariableTransforms_mod
