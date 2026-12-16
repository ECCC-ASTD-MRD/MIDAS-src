
module innovation_mod
  ! MODULE innovation_mod (prefix='inn' category='1. High-level functionality')
  !
  !:Purpose:  Several high-level subroutines used to compute the innovations:
  !           that is, the observation-minus-background values. This includes
  !           the subroutine that reads in the gridded high-res background state
  !           from standard files.
  !
  use rmn_fnom
  use midasMpi_mod
  use obsSpaceData_mod
  use columnData_mod
  use timeCoord_mod
  use obsTimeInterp_mod
  use obsOperators_mod
  use mathPhysConstants_mod
  use horizontalCoord_mod
  use varNameList_mod
  use verticalCoord_mod
  use gridStateVector_mod
  use utilities_mod
  use runtimeInfo_mod
  use message_mod
  use obsFilter_mod
  use gps_mod
  use tovs_mod
  use multiIRbgck_mod
  use obsFiles_mod
  use randomNumber_mod
  use obsErrors_mod
  use bufr_mod
  use statetocolumn_mod
  use biascorrectionSat_mod
  use rmatrix_mod
  use costFunction_mod
  use varqc_mod
  use humidityLimits_mod
  use interpolation_mod
  use satWind_mod
  use gridStateVectorFileIO_mod
  use oceanObservations_mod

  implicit none
  save
  private

  ! Public procedures
  public :: inn_setupObs, inn_computeInnovation
  public :: inn_perturbObs, inn_setupColumnsOnTrlLev, inn_setupColumnsOnAnlIncLev
  public :: inn_getHcoVcoFromTrlmFile

  character(len=48) :: innovationMode

contains

  !--------------------------------------------------------------------------
  ! inn_setupObs
  !--------------------------------------------------------------------------
  subroutine inn_setupobs(obsSpaceData, hco_anl, obsColumnMode, obsMpiStrategy, &
                          innovationMode_in, obsClean_opt)
    !
    !:Purpose: To initialize the observation parameters and constants
    !
    implicit none

    ! Arguments:
    type(struct_obs),           intent(out) :: obsSpaceData
    type(struct_hco), pointer,  intent(in)  :: hco_anl
    character(len=*),           intent(in)  :: obsMpiStrategy
    character(len=*),           intent(in)  :: obsColumnMode
    character(len=*),           intent(in)  :: innovationMode_in
    logical,          optional, intent(in)  :: obsClean_opt

    ! Locals:
    character(len=20) :: nameDimFile
    integer :: ierr, unitDimFile, mxstn, mxobs
    logical :: obsDimFileExists

    write(*,FMT=9000)
9000 FORMAT(/,1x,' INN_SETUPOBS - Initialisation of observations',/,1x,3('- -----------'))

    call rti_tmg_start(10,'--Observations')

    !
    !- Setup de the mode
    !
    innovationMode = innovationMode_in

    !
    !- Specify the active observation-array columns
    !
    call obs_class_initialize(obsColumnMode)
    call msg_memUsage('inn_setupobs')
    !
    !- Allocate memory for observation arrays
    !
    nameDimFile = './obs/cmadim'
    inquire( file=trim(nameDimFile), exist=obsDimFileExists )
    if ( obsDimFileExists ) then
      unitDimFile = 0
      ierr = fnom( unitDimFile, trim(nameDimFile), 'FTN+SEQ+R/O', 0 )
      read(unitDimFile,*) mxstn
      read(unitDimFile,*) mxobs
      ierr=fclos(unitDimFile)
      call obs_initialize(obsSpaceData, numHeader_max_opt=mxstn, numBody_max_opt=mxobs, &
                          mpi_local_opt=obsf_filesSplit())
    else
      call obs_initialize(obsSpaceData, mpi_local_opt=obsf_filesSplit())
    end if
    call msg_memUsage('inn_setupobs')

    !
    !- Set up the list of elements to be assimilated and flags for rejection
    !
    call filt_setup(innovationMode) ! IN

    !
    !- Initialize TOVS processing
    !
    call tvs_setup

    !
    !- Read the observations from files
    !
    call rti_tmg_start(11,'----ReadObsFiles')
    call obsf_readFiles(obsSpaceData)
    call rti_tmg_stop(11)

    !
    !- Initialize GPS processing
    !
    if (obs_famExist(obsSpaceData,'RO')) call gps_setupro
    if (obs_famExist(obsSpaceData,'GP')) call gps_setupgb

    !
    !- Filter out data from the obs data base
    !
    call filt_suprep(obsSpaceData)

    if (obs_famExist(obsSpaceData,'TO')) then
      ! Setup the array tvs_lsensor(headerIndex)
      call tvs_setupSensorIndex(obsSpaceData)
      ! Remove channel offset for radiance observations
      call tvs_removeOrAddChanOffset(obsSpaceData,addOffset=.false.)
    end if

    ! Additional filtering for bias correction if requested
    if (trim(innovationMode) /= 'thinning') then
      call bcs_setup()
      call bcs_filterObs(obsSpaceData)
    end if

    if ( present(obsClean_opt) ) then
      if ( obsClean_opt ) then
        write(*,*) ''
        write(*,*) 'inn_setupObs: !!WARNING!! Performing a cleanup of obsSpaceData'
        write(*,*) '              This may make it impossible to update burp files'
        write(*,*) ''
        call obs_clean2(obsSpaceData)
      end if
    end if

    !
    !- Set (OBS_IPC and OBS_IPT) or OBS_IP columns according to the chosen strategy
    !
    if (associated(hco_anl)) then
      write(*,*)
      write(*,*) 'inn_setupObs - Using obsMpiStrategy = ', trim(obsMpiStrategy)
      call setObsMpiStrategy(obsSpaceData,hco_anl,obsMpiStrategy)
    end if

    !
    !- Check if burp files already split
    !
    if ( obsf_filesSplit() ) then
      ! local observations files, so just do reallocation to reduce memory used
      call obs_squeeze(obsSpaceData)
      if ( obs_columnActive_IH(obsSpaceData,OBS_IPC) .and. trim(innovationMode) /= 'thinning' ) then
        call obs_MpiRedistribute(obsSpaceData,OBS_IPC)
      end if
      call msg_memUsage('inn_setupobs')
    else
      ! complete set of obs on each MPI process, only keep subset according to OBS_IP
      call obs_reduceToMpiLocal(obsSpaceData)
    end if

    !
    !- Initialization and memory allocation for TOVS processing
    !
    if (obs_famExist(obsSpaceData,'TO') .and. (trim(innovationMode) /= 'thinning')) then
      call tvs_setupAlloc(obsSpaceData)
      if (trim(innovationMode) == 'bgck' ) call irbg_setup()
      ! Initialize non diagonal observation error matrices
      if ( trim(innovationMode) == 'analysis' .or. trim(innovationMode) == 'FSO') call oer_setInterchanCorr()
    end if

    call rti_tmg_stop(10)

  end subroutine inn_setupobs

  !--------------------------------------------------------------------------
  ! inn_setupColumnsOnTrlLev
  !--------------------------------------------------------------------------
  subroutine inn_setupColumnsOnTrlLev( columnTrlOnTrlLev, obsSpaceData, hco_core, &
                                       stateVectorUpdateHighRes, &
                                       deallocInterpInfoNL_opt )
    !
    !:Purpose: To compute vertical (and potentially slanted) columns of trial data interpolated to obs location
    !
    implicit none

    ! Arguments:
    type(struct_columnData),   intent(out)   :: columnTrlOnTrlLev
    type(struct_obs),          intent(inout) :: obsSpaceData
    type(struct_hco), pointer, intent(in)    :: hco_core
    type(struct_gsv),          intent(inout) :: stateVectorUpdateHighRes
    logical        , optional, intent(in)    :: deallocInterpInfoNL_opt

    ! Locals:
    type(struct_vco), pointer :: vco_trl
    integer                   :: ierr, headerIndex
    logical                   :: deallocInterpInfoNL
    real(8), pointer          :: onecolumn(:)
    real(8)           :: obsLat
    character(len=20) :: timeInterpType_nl  ! 'NEAREST' or 'LINEAR'
    integer           :: numObsBatches      ! number of batches for calling interp setup
    logical           :: updateModelSfcElev ! Update model surface elevation in OBS_ELEV obsSpaceData

    NAMELIST /NAMINN/timeInterpType_nl, numObsBatches, updateModelSfcElev

    write(*,*)
    write(*,*) 'inn_setupColumnsOnTrlLev: START'

    timeInterpType_nl = 'NEAREST'
    numObsBatches     = 20
    updateModelSfcElev = .false.

    if (utl_isNamelistPresent('naminn','./flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml=naminn, iostat=ierr)
      if (ierr /= 0) call rti_abort('inn_setupColumnsOnTrlLev: Error reading namelist')
      if (mmpi_myid == 0) write(*,nml=naminn)
      call rti_tmg_stop(181)
    else
      write(*,*)
      write(*,*) 'inn_setupColumnsOnTrlLev: Namelist block NAMINN is missing in the namelist.'
      write(*,*) '                            The default values will be taken.'
      if (mmpi_myid == 0) write(*,nml=naminn)
    end if

    if ( present(deallocInterpInfoNL_opt) ) then
      deallocInterpInfoNL = deallocInterpInfoNL_opt
    else
      deallocInterpInfoNL = .true.
    end if

    nullify(vco_trl)
    vco_trl => gsv_getVco(stateVectorUpdateHighRes)

    call col_setVco(columnTrlOnTrlLev,vco_trl)
    call col_allocate(columnTrlOnTrlLev,obs_numHeader(obsSpaceData))

    ! copy latitude from obsSpaceData
    do headerIndex = 1, obs_numHeader(obsSpaceData)
      obsLat = obs_headElem_r(obsSpaceData, OBS_LAT, headerIndex)
      call col_setLat(columnTrlOnTrlLev, headerIndex, obsLat)
    end do

    call s2c_nl( stateVectorUpdateHighRes, obsSpaceData, columnTrlOnTrlLev, hco_core, &
                 timeInterpType=timeInterpType_nl, &
                 moveObsAtPole_opt=.true., numObsBatches_opt=numObsBatches, &
                 dealloc_opt=deallocInterpInfoNL )

    if ( col_getNumCol(columnTrlOnTrlLev) > 0 .and. col_varExist(columnTrlOnTrlLev,'Z_T ') ) then
      write(*,*) 'inn_setupBackgroundColumns, statevector->Column 1:'
      write(*,*) 'Z_T:'
      onecolumn => col_getColumn(columnTrlOnTrlLev,1,'Z_T ')
      write(*,*) onecolumn(:)
      write(*,*) 'Z_M:'
      onecolumn => col_getColumn(columnTrlOnTrlLev,1,'Z_M ')
      write(*,*) onecolumn(:)

      nullify(onecolumn)
    end if
    if ( col_getNumCol(columnTrlOnTrlLev) > 0 .and. col_varExist(columnTrlOnTrlLev,'P_T ') ) then
      write(*,*) 'inn_setupBackgroundColumns, statevector->Column 1:'
      write(*,*) 'P_T:'
      onecolumn => col_getColumn(columnTrlOnTrlLev,1,'P_T ')
      write(*,*) onecolumn(:)
      write(*,*) 'P_M:'
      onecolumn => col_getColumn(columnTrlOnTrlLev,1,'P_M ')
      write(*,*) onecolumn(:)

      nullify(onecolumn)
    end if

    ! Extract model surface eleveation from columnTrlOnTrlLev into ObsSpaceData
    if (updateModelSfcElev) then
      call inn_updateModelSfcElev(columnTrlOnTrlLev, obsSpaceData)
    end if

    write(*,*) 'inn_setupColumnsOnTrlLev: END'

  end subroutine inn_setupColumnsOnTrlLev

  !--------------------------------------------------------------------------
  ! inn_setupColumnsOnAnlIncLev
  !--------------------------------------------------------------------------
  subroutine inn_setupColumnsOnAnlIncLev(columnTrlOnTrlLev,columnTrlOnAnlIncLev)
    !
    !:Purpose: To create trial data columns on analysis increment levels
    !
    implicit none

    ! Arguments:
    type(struct_columnData), intent(inout) :: columnTrlOnAnlIncLev
    type(struct_columnData), intent(in)    :: columnTrlOnTrlLev

    ! Locals:
    integer :: jvar, jlev, columnIndex
    real(8), pointer :: columnTrlOnAnlIncLev_ptr(:), columnTrlOnTrlLev_ptr(:)

    if (col_getNumCol(columnTrlOnAnlIncLev) == 0) return

    call msg('inn_setupColumnsOnAnlIncLev','START',verb_opt=2)

    !
    !- Data copying from columnTrlOnTrlLev to columnTrlOnAnlIncLev
    !

    ! copy latitude and surface height
    call col_copyLat(columnTrlOnTrlLev, columnTrlOnAnlIncLev)
    call col_copyHeightSfc(columnTrlOnTrlLev, columnTrlOnAnlIncLev)

    ! copy 2D surface variables
    do jvar = 1, vnl_numvarmax2D
      if ( .not. col_varExist(columnTrlOnAnlIncLev,vnl_varNameList2D(jvar)) .or. &
           .not. col_varExist(columnTrlOnTrlLev,vnl_varNameList2D(jvar))) cycle
      do columnIndex = 1, col_getNumCol(columnTrlOnAnlIncLev)
        columnTrlOnAnlIncLev_ptr  => col_getColumn(columnTrlOnAnlIncLev , columnIndex, vnl_varNameList2D(jvar))
        columnTrlOnTrlLev_ptr => col_getColumn(columnTrlOnTrlLev, columnIndex, vnl_varNameList2D(jvar))
        columnTrlOnAnlIncLev_ptr(:) = columnTrlOnTrlLev_ptr(:)
      end do
    end do

    ! copy other surface variables
    do jvar = 1, vnl_numvarmaxOther
      if (.not. col_varExist(columnTrlOnAnlIncLev, vnl_varNameListOther(jvar))) cycle
      if (col_getNumCol(columnTrlOnAnlIncLev) <= 0) cycle

      do columnIndex = 1, col_getNumCol(columnTrlOnAnlIncLev)
        columnTrlOnAnlIncLev_ptr  => col_getColumn(columnTrlOnAnlIncLev , columnIndex, vnl_varNameListOther(jvar))
        columnTrlOnTrlLev_ptr => col_getColumn(columnTrlOnTrlLev, columnIndex, vnl_varNameListOther(jvar))
        columnTrlOnAnlIncLev_ptr(:) = columnTrlOnTrlLev_ptr(:)
        end do
    end do

    !
    !- Vertical interpolation of 3D variables from trials levels to analysis increment levels
    !
    do jvar = 1, vnl_numvarmax3D

      if ( .not. col_varExist(columnTrlOnAnlIncLev,vnl_varNameList3D(jvar)) ) cycle

      call int_vInterp_col( columnTrlOnTrlLev, columnTrlOnAnlIncLev, &
                            vnl_varNameList3D(jvar))

      if ( vnl_varNameList3D(jvar) == 'HU  ') then
        ! Imposing a minimum value for HU
        do columnIndex = 1, col_getNumCol(columnTrlOnAnlIncLev)
          columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,columnIndex,'HU')
          do jlev = 1, col_getNumLev(columnTrlOnAnlIncLev,'TH')
            columnTrlOnAnlIncLev_ptr(jlev) = max(columnTrlOnAnlIncLev_ptr(jlev),col_rhumin)
          end do
        end do

      ! Imposing minimum/maximum value for ALL cloud variables at all levels
      else if (vnl_isCloudVar(vnl_varNameList3D(jvar))) then
        do columnIndex = 1, col_getNumCol(columnTrlOnAnlIncLev)
          columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,columnIndex,vnl_varNameList3D(jvar))
          do jlev = 1, col_getNumLev(columnTrlOnAnlIncLev,'TH')
            columnTrlOnAnlIncLev_ptr(jlev) = max(columnTrlOnAnlIncLev_ptr(jlev), &
                                                 qlim_getMinValueCloud(vnl_varNameList3D(jvar)))
            columnTrlOnAnlIncLev_ptr(jlev) = min(columnTrlOnAnlIncLev_ptr(jlev), &
                                                 qlim_getMaxValueCloud(vnl_varNameList3D(jvar)))
          end do
        end do

      else if (trim(vnl_varKindFromVarname(vnl_varNameList3D(jvar))) == 'CH') then
        ! Imposing boundary values for CH kind variables. This is to prevent
        ! undesired values usually from vertical extrapolation.
        do columnIndex = 1, col_getNumCol(columnTrlOnAnlIncLev)
          columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,columnIndex,trim(vnl_varNameList3D(jvar)))
          if ( col_minValVarKindCH(vnl_varListIndex(vnl_varNameList3D(jvar))) > 1.01*MPC_missingValue_R8 ) then
            do jlev=1,col_getNumLev(columnTrlOnAnlIncLev,'TH')
              columnTrlOnAnlIncLev_ptr(jlev) = max(columnTrlOnAnlIncLev_ptr(jlev),col_minValVarKindCH(vnl_varListIndex(vnl_varNameList3D(jvar))))
            end do
          end if
        end do
      end if

    end do

    ! Print pressure on thermo levels for the first column
    if (col_varExist(columnTrlOnAnlIncLev,'P_T')) then
      columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,1,'P_T')
      call msg('inn_setupColumnsOnAnlIncLev', ' after vintprof:'&
           //new_line('')//'P_T (columnTrlOnAnlIncLev(1)) = '//str(columnTrlOnAnlIncLev_ptr(:)), mpiAll_opt=.false.)
    end if

    !
    !- Height adjustments
    !

    ! Remove the height offset for the diagnostic levels for backward compatibility only
    if ( col_varExist(columnTrlOnAnlIncLev,'Z_T') .and. .not.col_addHeightSfcOffset(columnTrlOnAnlIncLev) ) then
      do columnIndex = 1, col_getNumCol(columnTrlOnAnlIncLev)
        columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,columnIndex,'Z_T')
        columnTrlOnAnlIncLev_ptr(col_getNumLev(columnTrlOnAnlIncLev,'TH')) = col_getHeight(columnTrlOnAnlIncLev,1,columnIndex,'SF')
      end do
    end if
    if ( col_varExist(columnTrlOnAnlIncLev,'Z_M') .and. .not.col_addHeightSfcOffset(columnTrlOnAnlIncLev) ) then
      do columnIndex = 1, col_getNumCol(columnTrlOnAnlIncLev)
        columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,columnIndex,'Z_M')
        columnTrlOnAnlIncLev_ptr(col_getNumLev(columnTrlOnAnlIncLev,'MM')) = col_getHeight(columnTrlOnAnlIncLev,1,columnIndex,'SF')
      end do
    end if

    ! Print height info of the first original and interpolated columns
    if ( col_getNumLev(columnTrlOnAnlIncLev,'TH') > 0 .and. col_varExist(columnTrlOnAnlIncLev,'Z_T') ) then
      columnTrlOnTrlLev_ptr => col_getColumn(columnTrlOnTrlLev,1,'Z_T')
      columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,1,'Z_T')
      call msg('inn_setupColumnsOnAnlIncLev','vIntProf output:' &
            //new_line('')//'Z_T (columnTrlOnTrlLev) = '//str(columnTrlOnTrlLev_ptr(:)) &
            //new_line('')//'Z_T (columnTrlOnAnlIncLev) = '//str(columnTrlOnAnlIncLev_ptr(:)))
    end if

    if ( col_getNumLev(columnTrlOnAnlIncLev,'MM') > 0 .and. col_varExist(columnTrlOnAnlIncLev,'Z_M') ) then
      columnTrlOnTrlLev_ptr => col_getColumn(columnTrlOnTrlLev,1,'Z_M')
      columnTrlOnAnlIncLev_ptr => col_getColumn(columnTrlOnAnlIncLev,1,'Z_M')
      call msg('inn_setupColumnsOnAnlIncLev','vIntProf output:'&
            //new_line('')//'Z_M (columnTrlOnTrlLev) = '//str(columnTrlOnTrlLev_ptr(:)) &
            //new_line('')//'Z_M (columnTrlOnAnlIncLev) = '//str(columnTrlOnAnlIncLev_ptr(:)))
    end if

    call msg('inn_setupColumnsOnAnlIncLev','HeightSfc:'//str(col_getHeight(columnTrlOnAnlIncLev,1,1,'SF')))

    call msg('inn_setupColumnsOnAnlIncLev','END',verb_opt=2)

  end subroutine inn_setupColumnsOnAnlIncLev

  !--------------------------------------------------------------------------
  ! inn_computeInnovation
  !--------------------------------------------------------------------------
  subroutine inn_computeInnovation(columnTrlOnTrlLev, obsSpaceData, filterObsAndInitOer_opt, &
                                   applyVarqcOnNlJo_opt, destObsColumn_opt, &
                                   beSilent_opt, callFiltTopo_opt, callSetErrGpsgb_opt, &
                                   analysisMode_opt)
    !
    !:Purpose: To initialize observation innovations using the nonlinear H
    !
    implicit none

    ! Arguments:
    type(struct_columnData)          , intent(in)    :: columnTrlOnTrlLev
    type(struct_obs)                 , intent(inout) :: obsSpaceData
    logical                , optional, intent(in)    :: filterObsAndInitOer_opt
    logical                , optional, intent(in)    :: applyVarqcOnNlJo_opt
    integer                , optional, intent(in)    :: destObsColumn_opt ! column where result stored, default is OBS_OMP
    logical                , optional, intent(in)    :: beSilent_opt
    logical                , optional, intent(in)    :: callFiltTopo_opt ! whether to make call to FiltTopo
    logical                , optional, intent(in)    :: callSetErrGpsgb_opt ! whether to set the GB-GPS ZTD obs errors
    logical                , optional, intent(in)    :: analysisMode_opt ! analysisMode argument for oer_setObsErrorsFlowDependent and oop_gpsgb_nl

    ! Locals:
    real(8) :: Jo
    integer :: destObsColumn
    logical :: applyVarqcOnNlJo, filterObsAndInitOer, beSilent, callFiltTopo, callSetErrGpsgb, analysisMode
    type(struct_columnData) :: columnMDT ! columns for Mean Dynamic Topography (MDT)

    call rti_tmg_start(10,'--Observations')

    if (present(beSilent_opt)) then
      beSilent = beSilent_opt
    else
      beSilent = .false.
    end if

    if (.not. beSilent) then
      write(*,*)
      write(*,*) '--Starting subroutine inn_computeInnovation--'
      call msg_memUsage('inn_computeInnovation')
    end if

    if (present(filterObsAndInitOer_opt)) then
      filterObsAndInitOer = filterObsAndInitOer_opt
    else
      filterObsAndInitOer = .true.
    end if

    if (present(applyVarqcOnNlJo_opt)) then
      applyVarqcOnNlJo = applyVarqcOnNlJo_opt
    else
      applyVarqcOnNlJo = .false.
    end if

    if (present(destObsColumn_opt)) then
      destObsColumn = destObsColumn_opt
    else
      destObsColumn = obs_omp
    end if

    if (present(callFiltTopo_opt)) then
      callFiltTopo = callFiltTopo_opt
    else
      callFiltTopo = .true.
    end if

    if (present(callSetErrGpsgb_opt)) then
      callSetErrGpsgb = callSetErrGpsgb_opt
    else
      callSetErrGpsgb = .true.
    end if

    if (present(analysisMode_opt)) then
      analysisMode = analysisMode_opt
    else
      analysisMode = .true.
    end if

    if ( .not.beSilent ) &
      call msg('oti_timeBinning', 'Before filtering done in '// &
                                  'inn_computeInnovation')
    if ( .not.beSilent ) call oti_timeBinning(obsSpaceData,tim_nstepobs)

    ! Reject observed elements too far below the surface. Pressure values
    ! for elements slightly below the surface are replaced by the surface
    ! pressure values of the trial field.
    !
    ! GB-GPS (met and ZTD) observations are processed in s/r filt_topoSFC (in obsFilter_mod.ftn90)
    !
    if ( filterObsAndInitOer .and. callFiltTopo ) then
      call filt_topo(columnTrlOnTrlLev,obsSpaceData,beSilent)
    else
      if ( mmpi_myid == 0 .and. .not. beSilent ) &
        call msg('inn_computeInnovation', 'skip filt_topo')
    end if

    ! Remove surface station wind observations
    if (trim(innovationMode) == 'analysis' .or. &
        trim(innovationMode) == 'FSO') then
      if (filterObsAndInitOer) then
        call filt_surfaceWind(obsSpaceData, beSilent)
      else
        if (mmpi_myid == 0 .and. .not. beSilent) &
          call msg('inn_computeInnovation', 'skip filt_surfaceWind')
      end if
    end if

    ! Find interpolation layer in model profiles
    if (col_getNumLev(columnTrlOnTrlLev, 'MM') > 1 .or. &
        col_getNumLev(columnTrlOnTrlLev, 'DP') > 1) then
      call oop_vobslyrs(columnTrlOnTrlLev, obsSpaceData, .false.)
    end if

    !
    !- Calculate the innovations [Y - H(Xb)] and place the result in obsSpaceData in destObsColumn column
    !
    call rti_tmg_start(17,'----ObsOper_NL')

    ! Radiosondes
    call oop_ppp_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'UA', destObsColumn)

    ! Aircrafts
    call oop_ppp_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'AI', destObsColumn)

    ! SatWinds
    if ( filterObsAndInitOer ) then
      call swd_init()
      call swd_detectModelCloud(columnTrlOnTrlLev,obsSpaceData)
    else
      if ( mmpi_myid == 0 .and. .not. beSilent ) &
        call msg('inn_computeInnovation', 'skip swd_detectModelCloud')
    end if

    call oop_ppp_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'SW', destObsColumn)

    if (filterObsAndInitOer) then
      call swd_setHeightWithModelCloud(obsSpaceData,destObsColumn)
    end if

    ! Surface (SF, UA, SC, GP and RA families)
    call oop_sfc_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'SF', destObsColumn)
    call oop_sfc_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'UA', destObsColumn)
    call oop_sfc_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'SC', destObsColumn)
    call oop_sfc_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'GP', destObsColumn)
    call oop_sfc_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'RA', destObsColumn)

    ! RADAR Doppler velocity
    if (filterObsAndInitOer) then
     ! Filter Radar for Doppler velocity
      call filt_radvel(columnTrlOnTrlLev, obsSpaceData, beSilent)
    else
      if ( mmpi_myid == 0 .and. .not. beSilent ) &
        call msg('inn_computeInnovation', 'skip filt_radvel')
    end if

    call oop_raDvel_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                       'RA', destObsColumn)

    !---------------------------------------------------
    ! Ocean State (temperature, salinity and altimetry)
    !---------------------------------------------------    

    ! Mean Dynamic Topography is only required for
    ! Sea Level Anomaly altimetry observations.
    if (obs_famExist(obsSpaceData, 'SH')) then
      call msg('inn_computeInnovation', &
               'Reading Mean Dynamic Topography field '// &
               'for Sea Level Anomaly (SLA) altimetry obs.', verb_opt = 3)
      call oobs_setupAuxFieldColumns(columnTrlOnTrlLev, columnMDT, &
                                     obsSpaceData, './mdt', 'MDT', &
                                     './mdt_fst', etiket_opt = 'ANALYSIS')
      call oop_oceanState_nl(columnTrlOnTrlLev, obsSpaceData, &
                             beSilent, destObsColumn, columnMDT)
      call col_deallocate(columnMDT)
    else
      call oop_oceanState_nl(columnTrlOnTrlLev, obsSpaceData, &
                             beSilent, destObsColumn)
    end if

    ! Sea ice concentration
    if ( filterObsAndInitOer ) then
      call filt_iceConcentration(obsSpaceData, beSilent)
      call filt_backScatAnisIce(obsSpaceData, beSilent)
    else
      call msg('inn_computeInnovation', 'skip filt_iceConcentration '// &
               'and filt_backScatAnisIce', &
               verb_opt = 3, mpiAll_opt = .false.) 
    end if

    call oop_ice_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'GL', destObsColumn)

    ! Hydrology
    call oop_hydro_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                      'HY', destObsColumn)

    ! TOVS / Radiances
    if (trim(innovationMode) == 'bgck') then
      call oop_tovs_nl(columnTrlOnTrlLev, obsSpaceData, tim_getDatestamp(), &
                       beSilent, bgckMode_opt=.true., destObs_opt=destObsColumn)
    else
      call oop_tovs_nl(columnTrlOnTrlLev, obsSpaceData, tim_getDatestamp(), &
                       beSilent, bgckMode_opt=.false., &
                       destObs_opt=destObsColumn)
    end if

    ! Profilers
    call oop_zzz_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'PR', destObsColumn)

    ! Aladin winds
    call oop_zzz_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                    'AL', destObsColumn)

    ! GPS radio occultation (oer initialized in obs operator)
    if (obs_famExist(obsSpaceData,'RO', localMPI_opt = .true. )) then
      if ( filterObsAndInitOer ) then
        call filt_gpsro(columnTrlOnTrlLev, obsSpaceData, beSilent)
      else
        if ( mmpi_myid == 0 .and. .not. beSilent ) &
          call msg('inn_computeInnovation', &
                   'skip filt_gpsro, and oer_SETERRGPSRO')
      end if
      call oop_gpsro_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                        destObsColumn, filterObsAndInitOer)
    end if

    ! Chemical constituents
    call oop_chm_nl(columnTrlOnTrlLev, obsSpaceData, destObsColumn)

    ! Set flow-dependent obs errors for all observation families.
    !  This must be done before the GB-GPS operator: in analysis mode,
    !  oop_gpsgb_nl rejects some ZTD observations and the ZTD errors
    !  are only computed for observations flagged to be assimilated.
    !  Calling it afterward would leave the formal error in
    !  OBS_OER for these rejected ZTD, which is written in the obs files.
    call oer_setObsErrorsFlowDependent(obsSpaceData, columnTrlOnTrlLev, &
                                       destObsColumn, beSilent, &
                                       setErrSatWind = filterObsAndInitOer, &
                                       setErrSeaIce = filterObsAndInitOer, &
                                       setErrGpsgb = callSetErrGpsgb, &
                                       analysisMode = analysisMode)

    ! GPS ground-based zenith delay
    if (obs_famExist(obsSpaceData,'GP', localMPI_opt = .true. )) then
      if (gpsZtdToAssimilateExist(obsSpaceData)) then
        call oop_gpsgb_nl(columnTrlOnTrlLev, obsSpaceData, beSilent, &
                          destObsColumn, analysisMode_opt=analysisMode)
      else
        call gps_setNumZTD(0)
        if ( mmpi_myid == 0 .and. .not. beSilent ) &
          call msg('inn_computeInnovation', &
                   'skip oop_gpsgb_nl: no GPS ZTD data to assimilate')
      end if
    end if

    call rti_tmg_stop(17)

    ! Save as OBS_WORK : R**-1/2 (d)
    call rmat_RsqrtInverseAllObs(obsSpaceData,OBS_WORK,destObsColumn)

    ! Store J-obs in OBS_JOBS : 1/2 * R**-1 (d)**2
    call cfn_calcJo(obsSpaceData)

    ! applying varqc, if asked for
    if ( applyVarqcOnNlJo ) call vqc_NlTl(obsSpaceData)

    ! Compute Jo components and print
    call cfn_sumJo(obsSpaceData, Jo, beSilent_opt = beSilent)
    if (mmpi_myid == 0 .and. .not. beSilent) then
      write(*,'(a15,e25.15e3)') 'Total Jo = ', Jo
    end if

    if (.not.beSilent) call msg('oti_timeBinning', &
                                'After filtering done in inn_computeInnovation')
    if (.not.beSilent) call oti_timeBinning(obsSpaceData,tim_nstepobs)

    if (.not. beSilent) then
      call msg_memUsage('inn_computeInnovation')
      call msg('inn_computeInnovation', 'Completed')
    end if

    call rti_tmg_stop(10)

  end subroutine inn_computeInnovation

  !--------------------------------------------------------------------------
  ! setObsMpiStrategy
  !--------------------------------------------------------------------------
  subroutine setObsMpiStrategy(obsSpaceData, hco_anl, mpiStrategy)
    !
    !:Purpose: To distribute header indices following the chosen strategy,
    !          current options: "LIKESPLITFILES", "ROUNDROBIN", "LATLONTILES".
    !
    implicit none

    ! Arguments:
    type(struct_obs),          intent(inout) :: obsSpaceData
    type(struct_hco), pointer, intent(in)    :: hco_anl
    character(len=*),          intent(in)    :: mpiStrategy

    ! Locals:
    real(8) :: lat_r8, lon_r8
    real    :: lat_r4, lon_r4
    real    :: xpos_r4, ypos_r4
    integer :: numHeaderFile, headerIndex, latIndex, lonIndex, ierr
    integer :: IP, IP_x, IP_y
    ! external definitions
    integer, external :: gdxyfll

    !
    !- Determine obs_ipc (column) and obs_ipt (tile) according to distribution strategy
    !
    write(*,*)
    numHeaderFile = obs_numheader(obsSpaceData)
    write(*,*) 'setObsMpiStrategy: numHeader after reading files = ',numHeaderFile
    write(*,*) 'setObsMpiStrategy: strategy = ',trim(mpiStrategy)

    ! make sure old PE index is not used (set to -1)
    do headerIndex = 1, numHeaderFile
       call obs_headSet_i(obsSpaceData,OBS_IP,headerIndex,-1)
    end do

    ! set PE index for the file (where reading and updating was/will be done)
    if ( obs_columnActive_IH(obsSpaceData,OBS_IPF) ) then
      do headerIndex = 1, numHeaderFile
        call obs_headSet_i(obsSpaceData,OBS_IPF,headerIndex,mmpi_myid)
      end do
    end if

    select case (trim(mpiStrategy))
    case ('LIKESPLITFILES')
       !- Keep distribution exactly as it is in the split files:
       do headerIndex = 1, numHeaderFile
          if ( obs_columnActive_IH(obsSpaceData,OBS_IPC) ) &
            call obs_headSet_i(obsSpaceData,OBS_IPC,headerIndex, mmpi_myid)
          if ( obs_columnActive_IH(obsSpaceData,OBS_IPT) ) &
            call obs_headSet_i(obsSpaceData,OBS_IPT,headerIndex, mmpi_myid)
          if ( obs_columnActive_IH(obsSpaceData,OBS_IP) ) &
            call obs_headSet_i(obsSpaceData,OBS_IP,headerIndex, mmpi_myid)
       end do
    case ('ROUNDROBIN')
       !- Distribute by a round-robin strategy for both obs_ipc and obs_ipt:
       !  (Only use if files already not split by round robin)
       do headerIndex = 1, numHeaderFile
          IP = mod((headerIndex-1),mmpi_nprocs)
          if ( obs_columnActive_IH(obsSpaceData,OBS_IPC) ) &
            call obs_headSet_i(obsSpaceData,OBS_IPC,headerIndex, IP)
          if ( obs_columnActive_IH(obsSpaceData,OBS_IPT) ) &
            call obs_headSet_i(obsSpaceData,OBS_IPT,headerIndex, IP)
          if ( obs_columnActive_IH(obsSpaceData,OBS_IP) ) &
            call obs_headSet_i(obsSpaceData,OBS_IP ,headerIndex, IP)
       end do
    case ('LATLONTILES')
       !- Distribute by latitude/longitude tiles for both obs_ipc and obs_ipt:
       do headerIndex = 1, numHeaderFile
          ! compute grid index for each observation header
          lat_r8 = obs_headElem_r(obsSpaceData,OBS_LAT,headerIndex)
          lon_r8 = obs_headElem_r(obsSpaceData,OBS_LON,headerIndex)
          lat_r4 = real(lat_r8) * MPC_DEGREES_PER_RADIAN_R4
          lon_r4 = real(lon_r8) * MPC_DEGREES_PER_RADIAN_R4
          ierr = gdxyfll( hco_anl%EZscintID,   & ! IN
               xpos_r4, ypos_r4,    & ! OUT
               lat_r4, lon_r4, 1 )    ! IN

          ! compute correponding mpi task id for each observation
          latIndex = floor(ypos_r4)
          lonIndex = floor(xpos_r4)
          IP_y = mmpi_myidYfromLat(latIndex, hco_anl%nj)
          IP_x = mmpi_myidXfromLon(lonIndex, hco_anl%ni)
          IP = IP_x + IP_y*mmpi_npex

          call obs_headSet_i(obsSpaceData,OBS_IPC,headerIndex, IP)
          call obs_headSet_i(obsSpaceData,OBS_IPT,headerIndex, IP)
       end do
    case ('LATLONTILESBALANCED')
       !- Distribute by latitude/longitude tiles, but with simple & cheap balancing for obs_ipc (1 send or recv):
       call rti_abort('setObsMpiStrategy: Sorry, LATLONTILESBALANCED no longer available')
    case default
       write(*,*)
       write(*,*) 'ERROR unknown mpiStrategy: ', trim(mpiStrategy)
       call rti_abort('setObsMpiStrategy')
    end select

  end subroutine setObsMpiStrategy

  !--------------------------------------------------------------------------
  ! inn_perturbObs
  !--------------------------------------------------------------------------
  subroutine inn_perturbObs(obsSpaceData,numAnalyses,indexAnalysis, &
                            indexBatch,obs_column_index_src,obs_column_index_dest)
    !
    !:Purpose: To perturb the innovation vector to simulate effect of
    !          observation uncertainty
    !
    !.. WARNING:: perturbations are not the same when MPI topology changes!!!
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData
    integer,          intent(in)    :: numAnalyses
    integer,          intent(in)    :: indexAnalysis
    integer,          intent(in)    :: indexBatch
    integer,          intent(in)    :: obs_column_index_src
    integer,          intent(in)    :: obs_column_index_dest

    ! Locals:
    integer :: numPerturbations
    integer :: nrandseed,iseed,indexAnalysis2,indexBody,indexFamily
    integer, parameter :: numFamily=10
    real(8)  :: zmean,originalOmp
    real(8)  :: scaleFactor(numFamily)
    character(len=2) :: familyList(numFamily)
    real(8), save, pointer :: obsPerturbations(:,:) => NULL()
    logical, save :: firstTime = .true.

    familyList(1)='UA' ; scaleFactor(1)=1.00d0
    familyList(2)='AI' ; scaleFactor(2)=1.00d0
    familyList(3)='SF' ; scaleFactor(3)=1.00d0
    familyList(4)='TO' ; scaleFactor(4)=1.00d0
    familyList(5)='SW' ; scaleFactor(5)=1.00d0
    familyList(6)='SC' ; scaleFactor(6)=1.00d0
    familyList(7)='PR' ; scaleFactor(7)=1.00d0
    familyList(8)='RO' ; scaleFactor(8)=1.00d0
    familyList(9)='GP' ; scaleFactor(9)=1.00d0
    familyList(10)='RA'; scaleFactor(10)=1.00d0

    numPerturbations = numAnalyses

    if (firstTime) then

       if (.not.associated(obsPerturbations)) then
          write(*,*) 'perturbObs: allocating space for all perturbations'
          allocate(obsPerturbations(obs_numBody(obsSpaceData),numPerturbations))
       end if

       write(*,*) 'perturbObs: computing random numbers'

       ! compute random perturbations
       do indexAnalysis2 = 1,numPerturbations
          nrandseed   = indexAnalysis2 + (indexBatch-1)*numAnalyses
          iseed     = ABS(nrandseed)
          write(*,*) 'perturbobs: indexAnalysis, iseed=',indexAnalysis2, iseed
          call rng_setup(iseed) ! JFC: should be called only once, no???
          do indexBody = 1,obs_numBody(obsSpaceData)
             obsPerturbations(indexBody,indexAnalysis2)=rng_gaussian()*obs_bodyElem_r(obsSpaceData,OBS_OER,indexBody)
          end do
       end do

       ! apply scale factor
       do indexFamily = 1,numFamily
          do indexBody = 1,obs_numBody(obsSpaceData)
             if (obs_getFamily(obsSpaceData,bodyIndex_opt=indexBody).eq.familyList(indexFamily)) then
                do indexAnalysis2 = 1,numPerturbations
                   obsPerturbations(indexBody,indexAnalysis2)=obsPerturbations(indexBody,indexAnalysis2)*scaleFactor(indexFamily)
                end do
             end if
          end do
       end do

       ! remove ensemble mean
       do indexBody = 1,obs_numBody(obsSpaceData)
          zmean=0.0d0
          do indexAnalysis2 = 1,numPerturbations
             zmean=zmean+obsPerturbations(indexBody,indexAnalysis2)
          end do
          zmean=zmean/numPerturbations
          do indexAnalysis2 = 1,numPerturbations
             obsPerturbations(indexBody,indexAnalysis2)=obsPerturbations(indexBody,indexAnalysis2)-zmean
          end do
       end do

       firstTime=.false.

    end if

    ! apply perturbation for current analysis
    write(*,*) 'perturbObs: applying perturbation for analysis number: ',indexAnalysis
    do indexBody = 1,obs_numBody(obsSpaceData)
       if (obs_bodyElem_i(obsSpaceData,OBS_ASS,indexBody) == obs_assimilated) then
          originalOmp = obs_bodyElem_r(obsSpaceData,obs_column_index_src,indexBody)
          call obs_bodySet_r(obsSpaceData,obs_column_index_dest,indexBody,originalOmp+obsPerturbations(indexBody,indexAnalysis))
       end if
    end do

  end subroutine inn_perturbObs

  !--------------------------------------------------------------------------
  ! inn_getHcoVcoFromTrlmFile
  !--------------------------------------------------------------------------
  subroutine inn_getHcoVcoFromTrlmFile(hco_trl, vco_trl, trialFileName)
    !
    !:Purpose: Get hco/vco of the trials
    !
    implicit none

    ! Arguments:
    type(struct_hco), pointer, intent(inout) :: hco_trl
    type(struct_vco), pointer, intent(inout) :: vco_trl
    character(len=*)         , intent(in)    :: trialFileName ! trial fields file name

    ! Locals:
    character(len=4), pointer :: anlVar(:)

    write(*,*) 'inn_getHcoVcoFromTrlmFile: START'
    nullify(hco_trl,vco_trl)

    ! check if gsv is initialized.
    if ( .not. gsv_isInitialized() ) then
      write(*,*)
      write(*,*) 'inn_getHcoVcoFromTrlmFile: gsv_setup must be called first. Call it now'
      call gsv_setup
    end if

    nullify(anlVar)
    call gsv_varNamesList(anlVar)

    call hco_SetupFromFile(hco_trl, trim(trialFileName), ' ', 'Trial', varName_opt = anlVar(1))
    call vco_SetupFromFile(vco_trl, trim(trialFileName))

    write(*,*) 'inn_getHcoVcoFromTrlmFile: END'

  end subroutine inn_getHcoVcoFromTrlmFile

  !--------------------------------------------------------------------------
  ! inn_updateModelSfcElev
  !--------------------------------------------------------------------------
  subroutine inn_updateModelSfcElev(column, obsSpaceData)
    !
    !:Purpose: Extract model surface elevation from column into ObsSpaceData
    !
    implicit none

    ! Arguments:
    type(struct_columnData), intent(in)    :: column        ! Column state
    type(struct_obs),        intent(inout) :: obsSpaceData  ! ObsSpacedata object

    ! Locals:
    real(8) :: elevation
    integer :: headerIndex

    if (.not. obs_columnActive_RH(obsSpaceData, OBS_ELEV)) return

    do headerIndex = 1, obs_numHeader(obsSpaceData)
      elevation = col_getHeight(column, MPC_missingValue_INT, headerIndex, 'SF')
      call obs_headSet_r(obsSpaceData, OBS_ELEV, headerIndex, elevation)
    end do

  end subroutine inn_updateModelSfcElev

  !--------------------------------------------------------------------------
  ! gpsZtdToAssimilateExist
  !--------------------------------------------------------------------------
  function gpsZtdToAssimilateExist(obsSpaceData) result(ztdToAssimilate)
    !
    !:Purpose: Return .true. if at least one GB-GPS ZTD observation is
    !          flagged to be assimilated
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData
    ! Result:
    logical :: ztdToAssimilate

    ! Locals:
    integer :: bodyIndex

    ztdToAssimilate = .false.

    call obs_set_current_body_list(obsSpaceData, 'GP')
    BODY: do
      bodyIndex = obs_getBodyIndex(obsSpaceData)
      if (bodyIndex < 0) exit BODY

      if (obs_bodyElem_i(obsSpaceData, OBS_VNM, bodyIndex) == bufr_nezd .and. &
          obs_bodyElem_i(obsSpaceData, OBS_ASS, bodyIndex) == obs_assimilated) then
        ztdToAssimilate = .true.
        exit BODY
      end if
    end do BODY

  end function gpsZtdToAssimilateExist

end module innovation_mod
