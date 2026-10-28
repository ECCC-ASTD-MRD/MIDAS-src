
module ensPostProcess_mod
  ! MODULE ensPostProcess_mod (prefix='epp' category='1. High-level functionality')
  !
  !:Purpose:  Various routines that are used to modify or process
  !           ensembles, usually produced by the LETKF.
  !
  use rmn_fnom
  use midasMpi_mod
  use utilities_mod
  use runtimeInfo_mod
  use mathPhysConstants_mod
  use timeCoord_mod
  use verticalCoord_mod
  use horizontalCoord_mod
  use ensembleStateVector_mod
  use gridStateVector_mod
  use gridStateVectorFileIO_mod
  use interpolation_mod
  use randomNumber_mod
  use controlVector_mod
  use gridVariableTransforms_mod
  use bMatrix_mod
  use humidityLimits_mod
  use varNameList_mod
  use fileNames_mod
  use clibInterfaces_mod
  use calcHeightAndPressure_mod

  implicit none
  save
  private

  ! public procedures
  public :: epp_postProcess, epp_addRandomPert

contains

  !----------------------------------------------------------------------
  ! epp_postProcess
  !----------------------------------------------------------------------
  subroutine epp_postProcess(ensembleTrl, ensembleAnl,                   &
                             stateVectorHeightSfc, stateVectorCtrlTrl4D, &
                             writeTrlEnsemble, outputOnlyEnsMean_opt,    &
                             writeHeightSfc_opt)
    !
    !:Purpose:  Perform numerous post-processing steps to the ensemble
    !           produced by the LETKF algorithm.
    !
    implicit none

    ! Arguments:
    type(struct_ens),  intent(inout) :: ensembleTrl
    type(struct_ens),  intent(inout) :: ensembleAnl
    type(struct_gsv),  intent(in)    :: stateVectorHeightSfc
    type(struct_gsv),  intent(inout) :: stateVectorCtrlTrl4D
    logical,           intent(in)    :: writeTrlEnsemble
    logical, optional, intent(in)    :: outputOnlyEnsMean_opt
    logical, optional, intent(in)    :: writeHeightSfc_opt

    ! Locals:
    integer                   :: ierr, nEns, dateStamp, datePrint, timePrint, randomSeedRandomPert
    integer                   :: stepIndex, middleStepIndex
    integer, allocatable      :: dateStampListInc(:)
    type(struct_hco), pointer :: hco_ens
    type(struct_vco), pointer :: vco_ens
    type(struct_gsv)          :: stateVectorMeanAnl, stateVectorMeanAnl4D, stateVectorMeanAnlRaw, stateVectorMeanTrl
    type(struct_gsv)          :: stateVectorCtrlTrl
    type(struct_gsv)          :: stateVectorMeanInc, stateVectorMeanInc4D
    type(struct_gsv)          :: stateVectorAnalIncMask
    type(struct_gsv)          :: stateVectorStdDevAnl, stateVectorStdDevAnlRaw, stateVectorStdDevAnlPert, stateVectorStdDevTrl
    type(struct_gsv)          :: stateVectorMeanAnlSfcPres
    type(struct_gsv)          :: stateVectorMeanAnlSfcPres4D
    type(struct_gsv)          :: stateVectorMeanAnlSfcPresMpiGlb
    type(struct_ens)          :: ensembleTrlSubSample
    type(struct_ens)          :: ensembleAnlSubSample
    type(struct_ens)          :: ensembleAnlSubSampleUnPert
    character(len=12)         :: etiket
    type(struct_ens)          :: ensembleAnlInc
    type(struct_ens)          :: ensembleAnlIncSubSample
    character(len=256)        :: outFileName
    character(len=4), pointer :: varNames(:)
    character(len=12)         :: hInterpolationDegree = 'LINEAR'
    logical                   :: outputOnlyEnsMean
    logical                   :: writeHeightSfc

    ! Namelist variables
    integer  :: randomSeed           ! seed used for random perturbation additive inflation
    integer  :: numMembersToRecenter   ! number of members that get recentered on supplied analysis
    integer  :: numBits   ! number of bits when writing ensemble mean and spread
    integer  :: numBits2D ! number of bits when writing ensemble mean and spread for 2D surface variables
    real(8)  :: alphaRTPS            ! RTPS coefficient (between 0 and 1; 0 means no relaxation)
    real(8)  :: alphaRTPP            ! RTPP coefficient (between 0 and 1; 0 means no relaxation)
    real(8)  :: alphaRandomPert      ! Random perturbation additive inflation coeff (0->1)
    real(8)  :: alphaRandomPertSubSample ! Random pert. additive inflation coeff for medium-range fcsts
    real(8)  :: weightRecenter(vco_maxNumLevels)  ! weight applied to recentering increment (between 0 and 1; 0 means no recentering)
    real(8)  :: weightRecenterLand     ! weight applied to recentering increment for land variables
    real(8)  :: horizSmoothMeanInc ! Length scale (in meters) for smoothing the control member increment
    character(len=8)  :: etiket_anl ! etiket for ensemble output files (member number will be appended)
    character(len=8)  :: etiket_inc ! etiket for ensemble output files (member number will be appended)
    character(len=8)  :: etiket_trl ! etiket for ensemble output files (member number will be appended)
    character(len=12) :: etiket_anlmean ! etiket for mean of analyses and mean of increments files
    character(len=12) :: etiket_anlstddev ! etiket for standard deviation of analyses files
    character(len=12) :: etiket_anlmean_raw ! etiket for mean of raw analyses
    character(len=12) :: etiket_anlstddev_raw ! etiket for standard deviation of raw analyses
    character(len=12) :: etiket_anlmeanpert ! etiket for mean of perturbed analyses
    character(len=12) :: etiket_anlstddevpert ! etiket for standard deviation of perturbed analyses
    character(len=12) :: etiket_trlmean     ! etiket for mean of trials
    character(len=12) :: etiket_trlstddev   ! etiket for standard deviation of trials
    character(len=10) :: horizSmoothMeanIncShape ! Shape of smoothing function ('tophat' or 'gaussian')
    logical  :: includeYearInSeed    ! switch for choosing to include year in default random seed
    logical  :: writeSubSample       ! write sub-sample members for initializing medium-range fcsts
    logical  :: writeSubSampleUnPert ! write unperturbed sub-sample members for medium-range fcsts
    logical  :: recenterSubSample    ! recenter sub-sample members for initializing medium-range fcsts
    logical  :: recenterSubSampleUnPert ! recenter unperturbed sub-sample members for initializing medium-range fcsts
    logical  :: huLimitsBeforeRecenter   ! Choose to apply humidity limits before recentering
    logical  :: qcLimitsBeforeRecenter   ! Choose to apply limits on QC before recentering
    logical  :: imposeSaturationLimit  ! switch for choosing to impose saturation limit of humidity
    logical  :: imposeRttovHuLimits    ! switch for choosing to impose the RTTOV limits on humidity
    logical  :: imposeQcLimits         ! switch for choosing to impose limits QC
    logical  :: useOptionTableRecenter ! use values in the optiontable file
    logical  :: useAnalIncMask        ! mask out the increment on the pilot zone
    logical  :: writeRawAnalStats     ! write mean and standard deviation of the raw analysis ensemble
    logical  :: writeAsciiStdDevStats ! write the global statistics in an ASCII file
    logical  :: useMemberAsHuRefState ! use each member as reference state for variable transforms
    logical  :: use4Drecentering3Densemble ! Choose to use 4D recentering analysis with 3D ensemble
    logical  :: writeNetCDFInc             ! to write LETKF increments into a netCDF file
    logical  :: writeNetCDFensAnalysis     ! to write LETKF ensemble analysis into a netCDF file
    logical  :: writeFSTDensAnalysis ! to activate LETKF ensemble analysis writing into RPN standard file format
    logical  :: writeFSTDInc         ! to activate LETKF increment writing into RPN standard file format

    NAMELIST /namEnsPostProcModule/randomSeed, includeYearInSeed, writeSubSample, writeSubSampleUnPert, &
                                   recenterSubSample, recenterSubSampleUnPert, alphaRTPS, alphaRTPP,    &
                                   alphaRandomPert, alphaRandomPertSubSample, huLimitsBeforeRecenter,   &
                                   imposeSaturationLimit, imposeRttovHuLimits, weightRecenter,          &
                                   weightRecenterLand, numMembersToRecenter, useOptionTableRecenter,    &
                                   etiket_anl, etiket_inc, etiket_trl, etiket_anlmean, etiket_anlstddev, &
                                   etiket_anlmeanpert, etiket_anlstddevpert, etiket_anlmean_raw,        &
                                   etiket_anlstddev_raw, etiket_trlmean, etiket_trlstddev, numBits,     &
                                   numBits2D, useAnalIncMask, writeRawAnalStats, useMemberAsHuRefState, &
                                   use4Drecentering3Densemble, writeNetCDFInc, imposeQcLimits,          &
                                   qcLimitsBeforeRecenter, writeNetCDFensAnalysis,                      &
                                   horizSmoothMeanInc, horizSmoothMeanIncShape, writeAsciiStdDevStats,  &
                                   writeFSTDensAnalysis, writeFSTDInc

    ! Check if the two numSteps are as expected
    if (tim_nstepobs == tim_nstepobsinc .or. &
        tim_nstepobs == 1 .or. &
        tim_nstepobsinc == 1) then
      write(*,*) 'epp_postProcess: nstepobs, nstepobsinc = ', tim_nstepobs, tim_nstepobsinc
    else
      write(*,*) 'epp_postProcess: Unexpected combination of values for nstepobs, nstepobsinc = ', &
                 tim_nstepobs, tim_nstepobsinc
      call rti_abort('epp_postProcess')
    end if

    ! Optional argument settings
    if (present(outputOnlyEnsMean_opt)) then
      outputOnlyEnsMean = outputOnlyEnsMean_opt
    else
      outputOnlyEnsMean = .false.
    end if

    if (present(writeHeightSfc_opt)) then
      writeHeightSfc = writeHeightSfc_opt
    else
      writeHeightSfc = .false.
    end if

    !- Extract the grid definitions and ensemble size
    if (ens_isAllocated(ensembleTrl)) then
      hco_ens => ens_getHco(ensembleTrl)
      vco_ens => ens_getVco(ensembleTrl)
      nEns = ens_getNumMembers(ensembleTrl)
    else
      hco_ens => ens_getHco(ensembleAnl)
      vco_ens => ens_getVco(ensembleAnl)
      nEns = ens_getNumMembers(ensembleAnl)
    end if

    !- Setting default namelist variable values
    randomSeed               =  MPC_missingValue_INT
    includeYearInSeed        = .false.
    writeSubSample           = .false.
    writeSubSampleUnPert     = .false.
    recenterSubSample        = .true.
    recenterSubSampleUnPert  = .true.
    alphaRTPS                =  0.0D0
    alphaRTPP                =  0.0D0
    alphaRandomPert          =  0.0D0
    alphaRandomPertSubSample =  -1.0D0
    huLimitsBeforeRecenter   = .true.
    qcLimitsBeforeRecenter   = .true.
    imposeSaturationLimit    = .false.
    imposeRttovHuLimits      = .false.
    imposeQcLimits           = .false.
    weightRecenter(:)        = -1.0D0 ! means no specified values
    weightRecenterLand       = -1.0D0 ! means same recentering for land as other variables
    numMembersToRecenter     = -1     ! means all members recentered by default
    useOptionTableRecenter   = .false.
    writeNetCDFInc           = .false.
    writeNetCDFensAnalysis   = .false.
    writeFSTDensAnalysis     = .true.
    writeFSTDInc             = .true.

    ! For the next 3 variables, the member number will be appended to this string
    ! for files '${trialdate}_006_${member}'
    etiket_trl = 'E27_0_0P'
    ! for files '${analdate}_000_${member}', 'subspace/${analdate}_000_${member}' and 'subspace_unpert/${analdate}_000_${member}'
    ! the member=0000 will contain the mean analysis
    etiket_anl = 'E27_0_0P'
    ! for files '${analdate}_000_inc_${member}' and 'subspace/${analdate}_000_inc_${member}'
    ! the member=0000 will contain the mean increment
    etiket_inc = 'E27_0_0P'
    !
    etiket_anlmean = 'E27_0_0PAVG' ! for file '${analdate}_000_analmean'
    etiket_anlstddev = 'E27_0_0PSTD' ! for file '${analdate}_000_anal_stddev'
    etiket_anlmeanpert = 'E27_0_0PAVGP'  ! for file '${analdate}_000_analpertmean'
    etiket_anlstddevpert = 'E27_0_0PSTDP' ! for file '${analdate}_000_analpert_stddev'
    etiket_anlmean_raw = 'E27_0_0PAVGR'  ! for file '${analdate}_000_analmean_raw'
    etiket_anlstddev_raw = 'E27_0_0PSTDR' ! for file '${analdate}_000_anal_stddev_raw'
    etiket_trlmean = 'E27_0_0PAVG' ! for file '${trialdate}_006_trialmean'
    etiket_trlstddev = 'E27_0_0PSTD' ! for file '${trialdate}_006_trial_stddev'
    !
    numBits = 16
    numBits2D = MPC_missingValue_INT
    useAnalIncMask = .false.
    writeRawAnalStats = .false.
    writeAsciiStdDevStats = .true.
    useMemberAsHuRefState = .false.
    use4Drecentering3Densemble = .false.
    horizSmoothMeanInc = MPC_missingValue_R8 ! A large negative value
    horizSmoothMeanIncShape = 'tophat'

    !- Read the namelist
    call rti_tmg_start(181,'low-level--readNML')
    read(utl_flnml, nml = namEnsPostProcModule, iostat = ierr)
    if (ierr /= 0) call rti_abort('epp_postProc: Error reading namelist')
    if (mmpi_myid == 0) write(*,nml = namEnsPostProcModule)
    call rti_tmg_stop(181)

    !- Set numBits2D if it does not appear in the namelist
    if (numBits2D == MPC_missingValue_INT) then
      numBits2D = numBits
    end if

    if (use4Drecentering3Densemble) then
      if (tim_nstepobsinc > 1) then
        call rti_abort('epp_postProc: Not able to use 4D recentering analysis when ensemble is also 4D')
      end if
      if (tim_nstepobs == 1) then
        call rti_abort('epp_postProc: Not able to use 4D recentering analysis when tim_nstepobs equal 1')
      end if
    end if

    if (alphaRTPS < 0.0D0) alphaRTPS = 0.0D0
    if (alphaRTPP < 0.0D0) alphaRTPP = 0.0D0
    if (alphaRandomPert < 0.0D0) alphaRandomPert = 0.0D0
    if (alphaRandomPertSubSample < 0.0D0) alphaRandomPertSubSample = 0.0D0
    if (numMembersToRecenter == -1) numMembersToRecenter = nEns ! default behaviour

    if (writeSubSample) then
      if (.not.(ens_isAllocated(ensembleTrl).and.ens_isAllocated(ensembleAnl))) then
        call rti_abort('epp_postProc: subSample can only be produced if both Anl and Trl ensembles available')
      end if
    end if

    if (writeSubSampleUnPert) then
      if (.not.ens_isAllocated(ensembleAnl)) then
        call rti_abort('epp_postProc: subSampleUnPert can only be produced if Anl ensemble available')
      end if
    end if

    if (writeRawAnalStats) then
      if (.not.ens_isAllocated(ensembleAnl)) then
        call rti_abort('epp_postProc: RawAnalStats can only be produced if Anl ensemble available')
      end if
    end if

    if (ens_isAllocated(ensembleTrl)) then
      !- Allocate and compute ensemble mean Trl
      call gsv_allocate(stateVectorMeanTrl, tim_nstepobsinc, hco_ens, vco_ens, &
                        dateStamp_opt = tim_getDateStamp(),  &
                        mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                        dataKind_opt = 4, allocHeightSfc_opt = .true., &
                        hInterpolateDegree_opt = hInterpolationDegree, &
                        allocHeight_opt = .false., allocPressure_opt = .false.)
      call gsv_zero(stateVectorMeanTrl)
      call ens_computeMean(ensembleTrl)
      call ens_copyEnsMean(ensembleTrl, stateVectorMeanTrl)
      !- Allocate and compute ensemble spread stddev Trl
      call gsv_allocate(stateVectorStdDevTrl, tim_nstepobsinc, hco_ens, vco_ens, &
                        dateStamp_opt = tim_getDateStamp(),  &
                        mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                        hInterpolateDegree_opt = hInterpolationDegree, &
                        dataKind_opt = 4, allocHeight_opt = .false., allocPressure_opt = .false.)
      call gsv_zero(stateVectorStdDevTrl)
      call ens_computeStdDev(ensembleTrl)
      call ens_copyEnsStdDev(ensembleTrl, stateVectorStdDevTrl)
    end if

    if (ens_isAllocated(ensembleAnl)) then
      !- Allocate and compute ensemble mean Anl
      call gsv_allocate(stateVectorMeanAnl, tim_nstepobsinc, hco_ens, vco_ens, &
                        dateStamp_opt = tim_getDateStamp(),  &
                        mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                        dataKind_opt = 4, allocHeightSfc_opt = .true., &
                        hInterpolateDegree_opt = hInterpolationDegree, &
                        allocHeight_opt = .false., allocPressure_opt = .false.)
      call gsv_zero(stateVectorMeanAnl)
      call ens_computeMean(ensembleAnl)
      call ens_copyEnsMean(ensembleAnl, stateVectorMeanAnl)

      !- Allocate and compute ensemble spread stddev Anl
      call gsv_allocate(stateVectorStdDevAnl, tim_nstepobsinc, hco_ens, vco_ens, &
                        dateStamp_opt = tim_getDateStamp(),  &
                        mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                        hInterpolateDegree_opt = hInterpolationDegree, &
                        dataKind_opt = 4, allocHeight_opt = .false., allocPressure_opt = .false.)
      call gsv_zero(stateVectorStdDevAnl)
      call ens_computeStdDev(ensembleAnl)
      call ens_copyEnsStdDev(ensembleAnl, stateVectorStdDevAnl)

      !- Keep the mean and standard deviation of the raw analysis for outputs, if requested
      if (writeRawAnalStats) then
        call gsv_allocate(stateVectorMeanAnlRaw, tim_nstepobsinc, hco_ens, vco_ens, &
                          dateStamp_opt = tim_getDateStamp(),  &
                          mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                          dataKind_opt = 4, allocHeightSfc_opt = .true., &
                          hInterpolateDegree_opt = hInterpolationDegree, &
                          allocHeight_opt = .false., allocPressure_opt=.false.)
        call gsv_allocate(stateVectorStdDevAnlRaw, tim_nstepobsinc, hco_ens, vco_ens, &
                          dateStamp_opt = tim_getDateStamp(),  &
                          mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                          hInterpolateDegree_opt = hInterpolationDegree, &
                          dataKind_opt = 4, allocHeight_opt = .false., allocPressure_opt = .false.)
        call gsv_copy(stateVectorMeanAnl, stateVectorMeanAnlRaw)
        call gsv_copy(stateVectorStdDevAnl, stateVectorStdDevAnlRaw)
      end if

      if (ens_isAllocated(ensembleTrl)) then
        !- Apply RTPP, if requested
        if (alphaRTPP > 0.0D0) then
          call epp_RTPP(ensembleAnl, ensembleTrl, stateVectorMeanAnl, &
                        stateVectorMeanTrl, alphaRTPP)
          ! recompute the analysis spread stddev
          call ens_computeStdDev(ensembleAnl)
          call ens_copyEnsStdDev(ensembleAnl, stateVectorStdDevAnl)
        end if

        !- Apply RTPS, if requested
        if (alphaRTPS > 0.0D0) then
          call epp_RTPS(ensembleAnl, stateVectorStdDevAnl, stateVectorStdDevTrl, &
                        stateVectorMeanAnl, alphaRTPS)
          ! recompute the analysis spread stddev
          call ens_computeStdDev(ensembleAnl)
          call ens_copyEnsStdDev(ensembleAnl, stateVectorStdDevAnl)
        end if
      end if

      !- Impose limits on humidity *before* recentering, if requested
      if (huLimitsBeforeRecenter) then
        if (imposeSaturationLimit .or. imposeRttovHuLimits) then
          if (mmpi_myid == 0) write(*,*) ''
          if (mmpi_myid == 0) write(*,*) 'epp_postProcess: limits will be imposed on the humidity of analysis ensemble'
          if (mmpi_myid == 0 .and. imposeSaturationLimit) write(*,*) '              -> Saturation Limit'
          if (mmpi_myid == 0 .and. imposeRttovHuLimits  ) write(*,*) '              -> Rttov Limit'
          if (imposeSaturationLimit) call qlim_saturationLimit(ensembleAnl)
          if (imposeRttovHuLimits  ) call qlim_rttovLimit     (ensembleAnl)
          ! And recompute analysis mean
          call ens_computeMean(ensembleAnl)
          call ens_copyEnsMean(ensembleAnl, stateVectorMeanAnl)
        end if
      end if

      !- Impose limits on QC *before* recentering, if requested
      if (qcLimitsBeforeRecenter .and. imposeQcLimits) then
        if (mmpi_myid == 0) write(*,*) ''
        if (mmpi_myid == 0) write(*,*) 'epp_postProcess: limits will be imposed on the QC of analysis ensemble'
        call qlim_applyQcLimit(ensembleAnl)
      end if

      !- Recenter analysis ensemble on supplied analysis
      if (any(weightRecenter(:) >= 0.0d0) .or. useOptionTableRecenter) then
        write(*,*) 'epp_postProcess: Recenter analyses on supplied analysis'
        if (use4Drecentering3Densemble) then
          call gsv_allocate(stateVectorMeanAnl4D, tim_nstepobs, hco_ens, vco_ens, &
                            dateStamp_opt = tim_getDateStamp(),  &
                            mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                            dataKind_opt = 4, allocHeightSfc_opt = .true., &
                            hInterpolateDegree_opt = hInterpolationDegree, &
                            allocHeight_opt = .false., allocPressure_opt = .false.)
          call gsv_zero(stateVectorMeanAnl4D)
        end if
        call epp_hybridRecentering(ensembleAnl, stateVectorMeanAnl4D, &
                                   weightRecenter, weightRecenterLand, &
                                   useOptionTableRecenter, numMembersToRecenter)
        ! And recompute analysis mean
        call ens_computeMean(ensembleAnl)
        call ens_copyEnsMean(ensembleAnl, stateVectorMeanAnl)
        ! And recompute the analysis spread stddev
        call ens_computeStdDev(ensembleAnl)
        call ens_copyEnsStdDev(ensembleAnl, stateVectorStdDevAnl)
      end if

      !- Impose limits on humidity *after* recentering, if requested
      if (.not. huLimitsBeforeRecenter) then
        if (imposeSaturationLimit .or. imposeRttovHuLimits) then
          if (mmpi_myid == 0) write(*,*) ''
          if (mmpi_myid == 0) write(*,*) 'epp_postProcess: limits will be imposed on the humidity of analysis ensemble'
          if (mmpi_myid == 0 .and. imposeSaturationLimit) write(*,*) '              -> Saturation Limit'
          if (mmpi_myid == 0 .and. imposeRttovHuLimits  ) write(*,*) '              -> Rttov Limit'
          if (imposeSaturationLimit) call qlim_saturationLimit(ensembleAnl)
          if (imposeRttovHuLimits  ) call qlim_rttovLimit     (ensembleAnl)
          ! And recompute analysis mean
          call ens_computeMean(ensembleAnl)
          call ens_copyEnsMean(ensembleAnl, stateVectorMeanAnl)
          if (gsv_isAllocated(stateVectorMeanAnl4D)) then
            if (imposeSaturationLimit) call qlim_saturationLimit(stateVectorMeanAnl4D)
            if (imposeRttovHuLimits  ) call qlim_rttovLimit     (stateVectorMeanAnl4D)
          end if
        end if
      end if

      if (.not. qcLimitsBeforeRecenter .and. imposeQcLimits) then
        if (mmpi_myid == 0) write(*,*) ''
        if (mmpi_myid == 0) write(*,*) 'epp_postProcess: limits will be imposed on the QC of analysis ensemble'
        call qlim_applyQcLimit(ensembleAnl)
        if (gsv_isAllocated(stateVectorMeanAnl4D)) then
          call qlim_applyQcLimit(stateVectorMeanAnl4D)
        end if
      end if

      !- If SubSample requested, copy sub-sample of analysis and trial members
      if (writeSubSample) then
        ! Copy sub-sampled analysis and trial ensemble members
        call epp_selectSubSample(ensembleAnl, ensembleAnlSubSample,  &
                                 ensembleTrl, ensembleTrlSubSample)

        ! Create subdirectory for outputting sub sample increments
        ierr = clib_mkdir_r('subspace')
      end if

      !- If unperturbed SubSample requested, copy sub-sample of analysis members
      if (writeSubSampleUnPert) then
        ! Copy sub-sampled analysis ensemble members
        call epp_selectSubSample(ensembleAnl, ensembleAnlSubSampleUnPert)

        ! Create subdirectory for outputting sub sample members without perturbations
        ierr = clib_mkdir_r('subspace_unpert')

      end if

      !- Apply random additive inflation, if requested
      if (alphaRandomPert > 0.0D0) then
        ! If namelist value is MPC_missingValue_INT, set random seed using the date (as in standard EnKF)
        if (randomSeed == MPC_missingValue_INT) then
          dateStamp = tim_getDateStamp()
          call tim_dateStampToYYYYMMDDHH(dateStamp, datePrint, timePrint)
          timePrint = timePrint/1000000
          datePrint = datePrint*100 + timePrint
          if (includeYearInSeed) then
            ! Remove the century, keeping 2 digits of the year
            randomSeedRandomPert = datePrint - 100000000*(datePrint/100000000)
          else
            ! Remove the year and add 9
            randomSeedRandomPert = 9 + datePrint - 1000000*(datePrint/1000000)
          end if
        else
          randomSeedRandomPert = randomSeed
        end if
        write(*,*) 'epp_postProcess: randomSeed for additive inflation set to ', &
             randomSeedRandomPert
        if (ens_isAllocated(ensembleTrl)) then
          call epp_addRandomPert(ensembleAnl, stateVectorMeanTrl, alphaRandomPert, &
               randomSeedRandomPert, useMemberAsHuRefState)
        else
          call epp_addRandomPert(ensembleAnl, stateVectorMeanAnl, alphaRandomPert, &
               randomSeedRandomPert, useMemberAsHuRefState)
        end if
      end if

      !- Recompute the analysis spread stddev after inflation and humidity limits
      call gsv_allocate(stateVectorStdDevAnlPert, tim_nstepobsinc, hco_ens, vco_ens, &
                        dateStamp_opt = tim_getDateStamp(),  &
                        mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                        hInterpolateDegree_opt = hInterpolationDegree, &
                        dataKind_opt = 4, allocHeight_opt = .false., &
                        allocPressure_opt = .false. )
      call ens_computeStdDev(ensembleAnl)
      call ens_copyEnsStdDev(ensembleAnl, stateVectorStdDevAnlPert)

      !- If SubSample requested, do remaining processing and output of sub-sampled members
      if (writeSubSample) then

        ! Apply random additive inflation to sub-sampled ensemble, if requested
        if (alphaRandomPertSubSample > 0.0D0) then
          ! If namelist value is MPC_missingValue_INT, set random seed using the date (as in standard EnKF)
          if (randomSeed == MPC_missingValue_INT) then
            dateStamp = tim_getDateStamp()
            call tim_dateStampToYYYYMMDDHH(dateStamp, datePrint, timePrint)
            timePrint = timePrint/1000000
            datePrint =  datePrint*100 + timePrint
            if (includeYearInSeed) then
              ! Remove the century, keeping 2 digits of the year
              randomSeedRandomPert = datePrint - 100000000*(datePrint/100000000)
            else
              ! Remove the year and add 9
              randomSeedRandomPert = 9 + datePrint - 1000000*(datePrint/1000000)
            end if
          else
            randomSeedRandomPert = randomSeed
          end if
          write(*,*) 'epp_postProcess: randomSeed for additive inflation set to ', &
               randomSeedRandomPert
          call epp_addRandomPert(ensembleAnlSubSample, stateVectorMeanTrl,  &
                                 alphaRandomPertSubSample, randomSeedRandomPert, &
                                 useMemberAsHuRefState)
        end if

        if (recenterSubSample) then
          ! Compute analysis mean of sub-sampled members and
          ! shift members to have same mean as full ensemble
          call ens_computeMean(ensembleAnlSubSample)
          call ens_recenter(ensembleAnlSubSample, stateVectorMeanAnl,  &
                            recenteringCoeffScalar_opt = 1.0D0)
        end if

      end if ! writeSubsample

      !- If SubSample requested, do remaining processing and output of sub-sampled members
      if ((writeSubSampleUnPert) .and. (recenterSubSampleUnPert)) then
        ! Compute analysis mean of sub-sampled members and
        ! shift members to have same mean as full ensemble
        call ens_computeMean(ensembleAnlSubSampleUnPert)
        call ens_recenter(ensembleAnlSubSampleUnPert, stateVectorMeanAnl,  &
                          recenteringCoeffScalar_opt=1.0D0)
      end if

    end if ! ens_isAllocated(ensembleAnl)

    !
    !- Transform data before computing the increments and writing to files.
    !
    if (ens_isAllocated(ensembleAnl)) then
      call gvt_transform(ensembleAnl,'AllTransformedToModel',allowOverWrite_opt=.true.)
      if (gsv_isAllocated(stateVectorMeanAnl4D)) then
        call gvt_transform(stateVectorMeanAnl4D,'AllTransformedToModel',allowOverWrite_opt=.true.)
      end if
      call gvt_transform(stateVectorMeanAnl  ,'AllTransformedToModel',allowOverWrite_opt=.true.)
      if (writeSubSample) then
        call gvt_transform(ensembleAnlSubSample,'AllTransformedToModel',allowOverWrite_opt=.true.)
      end if
      if (writeSubSampleUnPert) then
        call gvt_transform(ensembleAnlSubSampleUnPert,'AllTransformedToModel',allowOverWrite_opt=.true.)
      end if
    end if

    ! When we read ensemble trials we always need to transform them either for incremnets or for writing
    if (ens_isAllocated(ensembleTrl)) then
      call gvt_transform(ensembleTrl,'AllTransformedToModel',allowOverWrite_opt=.true.)
      call gvt_transform(stateVectorCtrlTrl4D,'AllTransformedToModel',allowOverWrite_opt=.true.)
      call gvt_transform(stateVectorMeanTrl,'AllTransformedToModel',allowOverWrite_opt=.true.)
      if (writeSubSample) then
        call gvt_transform(ensembleTrlSubSample,'AllTransformedToModel',allowOverWrite_opt=.true.)
      end if
    end if

    !
    !- Compute increments
    !
    if (ens_isAllocated(ensembleAnl).and.ens_isAllocated(ensembleTrl)) then

      !- Read the analysis mask (in LAM mode only) - N.B. different from land/sea mask!!!
      if (.not. hco_ens%global .and. useAnalIncMask) then
        call gio_getMaskLAM(stateVectorAnalIncMask, hco_ens, vco_ens, hInterpolationDegree)
      end if

      ! initialize the vector for the ensemble increment
      allocate(dateStampListInc(tim_nstepobsinc))
      call tim_getstamplist(dateStampListInc,tim_nstepobsinc,tim_getDatestamp())
      nullify(varNames)
      call ens_varNamesList(varNames,ensembleTrl)
      call ens_allocate(ensembleAnlInc, nEns, tim_nstepobsinc, hco_ens, vco_ens, &
                        dateStampListInc, varNames_opt=varNames)
      call ens_copy(ensembleTrl,ensembleAnlInc)
      deallocate(varNames)

      ! Compute the ensemble increments
      call ens_add(ensembleAnl, ensembleAnlInc, scaleFactorInOut_opt=-1.0D0)

      !- Mask the ensemble increments for LAM grid and recompute ensemble analysis
      if (.not. hco_ens%global .and. useAnalIncMask) then
        call ens_applyMaskLAM(ensembleAnlInc, stateVectorAnalIncMask)
        call ens_copy(ensembleAnlInc,ensembleAnl)
        call ens_add(ensembleTrl,ensembleAnl)
      end if

      ! Compute mean increment for converted model variables (e.g. VIS and PR)
      nullify(varNames)
      if (gsv_isAllocated(stateVectorMeanAnl4D)) then
        call gsv_varNamesList(varNames, stateVectorMeanAnl4D)
        call gsv_allocate(stateVectorMeanInc4D, tim_nstepobs, hco_ens, vco_ens, &
                          dateStamp_opt = tim_getDateStamp(),  &
                          mpi_local_opt = .true., mpi_distribution_opt='Tiles',  &
                          hInterpolateDegree_opt = hInterpolationDegree, &
                          dataKind_opt = 4, allocHeightSfc_opt = .true., varNames_opt = varNames)
        deallocate(varNames)

        call gsv_copy(stateVectorMeanAnl4D, stateVectorMeanInc4D)
        call gsv_add(stateVectorCtrlTrl4D, stateVectorMeanInc4D, scaleFactor_opt=-1.0D0)

        !- Mask the mean increment for LAM grid and recompute the mean analysis
        if (.not. hco_ens%global .and. useAnalIncMask) then
          call gsv_applyMaskLAM(stateVectorMeanInc4D, stateVectorAnalIncMask)
          call gsv_copy(stateVectorMeanInc4D, stateVectorMeanAnl4D)
          call gsv_add(stateVectorCtrlTrl4D, stateVectorMeanAnl4D)
        end if

        !- Horizontally smooth the mean increment if requested
        if (horizSmoothMeanInc > 0.0d0) then
          call gsv_smoothHorizontal(stateVectorMeanInc4D, horizSmoothMeanInc, &
                                    horizSmoothShape_opt = horizSmoothMeanIncShape)
        end if
      else
        call gsv_varNamesList(varNames, stateVectorMeanAnl)
        call gsv_allocate(stateVectorMeanInc, tim_nstepobsinc, hco_ens, vco_ens, &
                          dateStamp_opt = tim_getDateStamp(),  &
                          mpi_local_opt = .true., mpi_distribution_opt = 'Tiles',  &
                          hInterpolateDegree_opt = hInterpolationDegree, &
                          dataKind_opt = 4, allocHeightSfc_opt=.true., varNames_opt = varNames)
        deallocate(varNames)

        call gsv_varNamesList(varNames, stateVectorCtrlTrl4D)
        call gsv_allocate(stateVectorCtrlTrl, tim_nstepobsinc, hco_ens, vco_ens, &
                          dateStamp_opt = tim_getDateStamp(),  &
                          mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                          dataKind_opt = 4, allocHeightSfc_opt = .true., &
                          hInterpolateDegree_opt = hInterpolationDegree, &
                          varNames_opt = varNames)
        deallocate(varNames)
        call gsv_copy(stateVectorCtrlTrl4D, stateVectorCtrlTrl, allowTimeMismatch_opt=.true.)

        call gsv_copy(stateVectorMeanAnl, stateVectorMeanInc)
        call gsv_add(stateVectorCtrlTrl, stateVectorMeanInc, scaleFactor_opt=-1.0D0)

        !- Mask the mean increment for LAM grid and recompute the mean analysis
        if (.not. hco_ens%global .and. useAnalIncMask) then
          call gsv_applyMaskLAM(stateVectorMeanInc, stateVectorAnalIncMask)
          call gsv_copy(stateVectorMeanInc, stateVectorMeanAnl)
          call gsv_add(stateVectorCtrlTrl, stateVectorMeanAnl)
        end if

        !- Horizontally smooth the mean increment if requested
        if (horizSmoothMeanInc > 0.0d0) then
          call gsv_smoothHorizontal(stateVectorMeanInc, horizSmoothMeanInc, &
                                    horizSmoothShape_opt = horizSmoothMeanIncShape)
        end if
      end if

      ! If subsample reqested compute the subsample increments
      if (writeSubSample) then
        ! Compute ensemble increments for subsample
        nullify(varNames)
        call ens_varNamesList(varNames,ensembleAnlSubSample)
        call ens_allocate(ensembleAnlIncSubSample, ens_getNumMembers(ensembleAnlSubSample), &
                          tim_nstepobsinc, hco_ens, vco_ens, dateStampListInc, varNames_opt = varNames)
        call ens_copy(ensembleTrlSubSample, ensembleAnlIncSubSample)
        deallocate(varNames)

        call ens_add(ensembleAnlSubSample, ensembleAnlIncSubSample, scaleFactorInOut_opt = -1.0D0)

        !- Mask the ensemble increment for LAM grid and recompute the mean analysis
        if (.not. hco_ens%global .and. useAnalIncMask) then
          call ens_applyMaskLAM(ensembleAnlIncSubSample, stateVectorAnalIncMask)
          call ens_copy(ensembleAnlIncSubSample, ensembleAnlSubSample)
          call ens_add(ensembleTrlSubSample, ensembleAnlSubSample)
        end if
      end if

    end if !- end of increment computation

    !
    !- Output everything
    !

    !- Output ens stddev and mean in trial_stddev, anal_stddev and analpert_stddev files

    ! determine middle timestep for output of these files
    middleStepIndex = (tim_nstepobsinc + 1) / 2

    if (ens_isAllocated(ensembleTrl)) then
      ! output trialmean, trial_stddev
      call rti_tmg_start(5,'--WriteEnsMeanStdDev')
      call fln_ensTrlFileName(outFileName, '.', tim_getDateStamp())
      outFileName = trim(outFileName) // '_trialmean'
      call ens_copyMaskToGsv(ensembleTrl, stateVectorMeanTrl)
      do stepIndex = 1, tim_nstepobsinc
        call gio_writeToFile(stateVectorMeanTrl, outFileName, etiket_trlmean, &
                             typvar_opt = 'P', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                             numBits2D_opt = numBits2D, stepIndex_opt = stepIndex, &
                             containsFullField_opt = .true.)
      end do
      call fln_ensTrlFileName(outFileName, '.', tim_getDateStamp())
      outFileName = trim(outFileName) // '_trial_stddev'
      call ens_copyMaskToGsv(ensembleTrl, stateVectorStdDevTrl)
      call gio_writeToFile(stateVectorStdDevTrl, outFileName, etiket_trlstddev, &
                           typvar_opt = 'P', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                           numBits2D_opt = numBits2D, stepIndex_opt = middleStepIndex, &
                           containsFullField_opt = .false.)
      outFileName = trim(outFileName) // '_ascii'
      if (writeAsciiStdDevStats) call epp_printStdDevStats(stateVectorStdDevTrl, outFileName, ftype = 'F', nEns = nEns)
      call rti_tmg_stop(5)

      ! output the trial ensemble if requested (because it was interpolated)
      if (writeTrlEnsemble .and. .not. outputOnlyEnsMean) then
        call rti_tmg_start(3,'--WriteEnsemble')
        if (writeHeightSfc) then
          call ens_copyHeightSfc(ensembleTrl,stateVectorHeightSfc)
        end if
        call ens_writeEnsemble(ensembleTrl, '.', '', etiket_trl, 'P',  &
                               numBits_opt = 16, etiketAppendMemberNumber_opt = .true.,  &
                               containsFullField_opt = .true., writeHeightSfc_opt = writeHeightSfc)
        call rti_tmg_stop(3)
      end if
    end if

    ! all outputs related to analysis ensemble
    if (ens_isAllocated(ensembleAnl)) then

      !- Prepare stateVector with only MeanAnl surface pressure and surface height
      if (gsv_isAllocated(stateVectorHeightSfc)) then
        call gsv_allocate(stateVectorMeanAnlSfcPres, tim_nstepobsinc, hco_ens, vco_ens,   &
                          dateStamp_opt = tim_getDateStamp(),  &
                          mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                          hInterpolateDegree_opt = hInterpolationDegree, &
                          dataKind_opt = 4, allocHeightSfc_opt = .true., varNames_opt = (/'P0'/))
        call gsv_zero(stateVectorMeanAnlSfcPres)
        call gsv_allocate(stateVectorMeanAnlSfcPres4D, tim_nstepobs, hco_ens, vco_ens,   &
                          dateStamp_opt = tim_getDateStamp(),  &
                          mpi_local_opt = .true., mpi_distribution_opt = 'Tiles', &
                          hInterpolateDegree_opt = hInterpolationDegree, &
                          dataKind_opt = 4, allocHeightSfc_opt = .true., varNames_opt = (/'P0'/))
        call gsv_zero(stateVectorMeanAnlSfcPres4D)
        if (mmpi_myid <= (nEns-1)) then
          call gsv_allocate(stateVectorMeanAnlSfcPresMpiGlb, tim_nstepobsinc, hco_ens, vco_ens,   &
                            dateStamp_opt = tim_getDateStamp(),  &
                            mpi_local_opt = .false., &
                            hInterpolateDegree_opt = hInterpolationDegree, &
                            dataKind_opt = 4, allocHeightSfc_opt = .true., varNames_opt=(/'P0'/))
          call gsv_zero(stateVectorMeanAnlSfcPresMpiGlb)
        end if
        if (gsv_isAllocated(stateVectorMeanAnl4D)) then
          call gsv_copy(stateVectorMeanAnl4D, stateVectorMeanAnlSfcPres4D, allowVarMismatch_opt = .true.)
          call gsv_copyHeightSfc(stateVectorHeightSfc, stateVectorMeanAnlSfcPres4D)
        end if
        call gsv_copy(stateVectorMeanAnl, stateVectorMeanAnlSfcPres, allowVarMismatch_opt = .true.)
        call gsv_copyHeightSfc(stateVectorHeightSfc, stateVectorMeanAnlSfcPres)
        call gsv_transposeTilesToMpiGlobal(stateVectorMeanAnlSfcPresMpiGlb, stateVectorMeanAnlSfcPres)
      end if

      ! output analmean, anal_stddev
      call rti_tmg_start(5,'--WriteEnsMeanStdDev')
      call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp())
      outFileName = trim(outFileName) // '_analmean'
      call ens_copyMaskToGsv(ensembleAnl, stateVectorMeanAnl)
      do stepIndex = 1, tim_nstepobsinc
        call gio_writeToFile(stateVectorMeanAnl, outFileName, etiket_anlmean,  &
                             typvar_opt = 'A', writeHeightSfc_opt = writeHeightSfc, numBits_opt = numBits, &
                             numBits2D_opt = numBits2D, stepIndex_opt = stepIndex,  &
                             containsFullField_opt = .true.)
      end do
      call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp())
      outFileName = trim(outFileName) // '_anal_stddev'
      call ens_copyMaskToGsv(ensembleAnl, stateVectorStdDevAnl)
      call gio_writeToFile(stateVectorStdDevAnl, outFileName, etiket_anlstddev,  &
                           typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                           numBits2D_opt = numBits2D, stepIndex_opt = middleStepIndex,  &
                           containsFullField_opt = .false.)
      outFileName = trim(outFileName) // '_ascii'
      if (writeAsciiStdDevStats) call epp_printStdDevStats(stateVectorStdDevAnl, outFileName, ftype = 'A', nEns = nEns)

      ! output analmean_raw and anal_stddev_raw, if requested
      if (writeRawAnalStats) then
        call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp())
        outFileName = trim(outFileName) // '_analmean_raw'
        call ens_copyMaskToGsv(ensembleAnl, stateVectorMeanAnlRaw)
        do stepIndex = 1, tim_nstepobsinc
          call gio_writeToFile(stateVectorMeanAnlRaw, outFileName, etiket_anlmean_raw, &
                               typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                               numBits2D_opt = numBits2D, stepIndex_opt = stepIndex, &
                               containsFullField_opt = .true.)
        end do
        call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp())
        outFileName = trim(outFileName) // '_anal_stddev_raw'
        call ens_copyMaskToGsv(ensembleAnl, stateVectorStdDevAnl)
        call gio_writeToFile(stateVectorStdDevAnlRaw, outFileName, etiket_anlstddev_raw, &
                             typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                             numBits2D_opt = numBits2D, stepIndex_opt = middleStepIndex, &
                             containsFullField_opt=.false.)
        outFileName = trim(outFileName) // '_ascii'
        if (writeAsciiStdDevStats) call epp_printStdDevStats(stateVectorStdDevAnlRaw, outFileName, ftype = 'A', nEns = nEns)
      end if  ! writeRawAnalStats

      if (alphaRandomPert > 0.0D0) then
        ! output analpertmean, analpert_stddev
        call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp())
        outFileName = trim(outFileName) // '_analpertmean'
        call ens_copyMaskToGsv(ensembleAnl, stateVectorMeanAnl)
        do stepIndex = 1, tim_nstepobsinc
          call gio_writeToFile(stateVectorMeanAnl, outFileName, etiket_anlmeanpert, &
                               typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                               numBits2D_opt = numBits2D, stepIndex_opt = stepIndex,  &
                               containsFullField_opt = .true.)
        end do
        call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp())
        outFileName = trim(outFileName) // '_analpert_stddev'
        call ens_copyMaskToGsv(ensembleAnl, stateVectorStdDevAnlPert)
        call gio_writeToFile(stateVectorStdDevAnlPert, outFileName, etiket_anlstddevpert, &
                             typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                             numBits2D_opt=numBits2D, stepIndex_opt=middleStepIndex,  &
                             containsFullField_opt = .false.)
        outFileName = trim(outFileName) // '_ascii'
        if (writeAsciiStdDevStats) call epp_printStdDevStats(stateVectorStdDevAnlPert, outFileName, ftype = 'P', nEns = nEns)
      end if
      call rti_tmg_stop(5)

      !- Output the ensemble mean increment (include MeanAnl Psfc) and ensemble increments
      if (ens_isAllocated(ensembleTrl)) then
        call rti_tmg_start(5,'--WriteEnsMeanStdDev')
        ! output ensemble mean increment
        call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp(), 0, ensFileNameSuffix_opt = 'inc')
        ! here we assume 4 digits for the ensemble member!!!!
        etiket = trim(etiket_inc) // '0000'

        if (gsv_isAllocated(stateVectorMeanAnl4D)) then
          call ens_copyMaskToGsv(ensembleAnl, stateVectorMeanInc4D)
          do stepIndex = 1, tim_nstepobs

            if (writeFSTDInc) then
              call gio_writeToFile(stateVectorMeanInc4D, outFileName, etiket, &
                                   typvar_opt = 'R', writeHeightSfc_opt = .false., &
                                   numBits_opt = numBits, stepIndex_opt = stepIndex, &
                                   containsFullField_opt = .false.)
            end if

            if (gsv_isAllocated(stateVectorMeanAnlSfcPres4D)) then
              call gio_writeToFile(stateVectorMeanAnlSfcPres4D, outFileName, etiket,  &
                                   typvar_opt = 'A', writeHeightSfc_opt = .true., &
                                   stepIndex_opt = stepIndex, containsFullField_opt = .true.)
            end if

            if (writeNetCDFInc) then
              call gio_writeToFileNetCDF(stateVectorMeanInc4D, outFileName, &
                                         dateStampListInc(stateVectorMeanInc4D%anltime), &
                                         'R', stepIndex_opt = stepIndex, &
                                         containsFullField_opt = .false.)
            end if
          end do
          if (writeNetCDFInc) then
            call rti_abort('epp_postProcess: output netCDF file requested but not required.')
          end if
        else
          call ens_copyMaskToGsv(ensembleAnl, stateVectorMeanInc)
          do stepIndex = 1, tim_nstepobsinc

            if (writeFSTDInc) then
              call gio_writeToFile(stateVectorMeanInc, outFileName, etiket,  &
                                   typvar_opt = 'R', writeHeightSfc_opt = .false., &
                                   numBits_opt = numBits, stepIndex_opt = stepIndex,&
                                   containsFullField_opt = .false.)
            end if

            if (gsv_isAllocated(stateVectorMeanAnlSfcPres)) then
              call gio_writeToFile(stateVectorMeanAnlSfcPres, outFileName, etiket,  &
                                   typvar_opt = 'A', writeHeightSfc_opt = .true., &
                                   stepIndex_opt = stepIndex, containsFullField_opt = .true.)
            end if

            if (writeNetCDFInc) then
              call gio_writeToFileNetCDF(stateVectorMeanInc, outFileName, &
                                         dateStampListInc(stateVectorMeanInc%anltime), &
                                         'R', stepIndex_opt = stepIndex, &
                                         containsFullField_opt = .false.)
            end if
          end do
        end if

        call rti_tmg_stop(5)

        !- Output all ensemble member increments
        call rti_tmg_start(3,'--WriteEnsemble')
        if (.not. outputOnlyEnsMean) then

          if (writeFSTDInc .or. writeNetCDFInc) then
            call ens_writeEnsemble(ensembleAnlInc, '.', '', etiket_inc, 'R',  &
                                   numBits_opt = 16, etiketAppendMemberNumber_opt = .true., &
                                   containsFullField_opt = .false., &
                                   resetTimeParams_opt = .true., &
                                   writeNetCDF_opt = writeNetCDFInc, &
                                   writeFSTD_opt = writeFSTDInc)
          end if
        
          if (gsv_isAllocated(stateVectorMeanAnlSfcPresMpiGlb)) then
            ! Also write the reference (analysis) surface pressure to increment files
            call epp_writeToAllMembers(stateVectorMeanAnlSfcPresMpiGlb, nEns, &
                                       etiket = 'ENS_INC', typvar = 'A', &
                                       fileNameSuffix = 'inc', ensPath='.')
          end if
        end if
        call rti_tmg_stop(3)

      end if ! allocated(ensembleTrl)

      ! output ensemble mean analysis state
      call rti_tmg_start(5,'--WriteEnsMeanStdDev')
      call fln_ensAnlFileName(outFileName, '.', tim_getDateStamp(), 0)
      ! here we assume 4 digits for the ensemble member!!!!
      etiket = trim(etiket_anl) // '0000'
      if (gsv_isAllocated(stateVectorMeanAnl4D)) then
        call ens_copyMaskToGsv(ensembleAnl, stateVectorMeanAnl4D)
        do stepIndex = 1, tim_nstepobs
          call gio_writeToFile(stateVectorMeanAnl4D, outFileName, etiket,  &
                               typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                               stepIndex_opt = stepIndex, containsFullField_opt = .true.)
        end do

        if (writeNetCDFensAnalysis) then
          call rti_abort('epp_postProcess: output netCDF file requested but not required.')
        end if

      else
        call ens_copyMaskToGsv(ensembleAnl, stateVectorMeanAnl)
        if (writeFSTDensAnalysis) then
          do stepIndex = 1, tim_nstepobsinc
            call gio_writeToFile(stateVectorMeanAnl, outFileName, etiket,  &
                                 typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                                 stepIndex_opt = stepIndex, containsFullField_opt = .true.)
          end do
        end if

        if (writeNetCDFensAnalysis) then
          call gio_writeToFileNetCDF(stateVectorMeanAnl, outFileName, &
                                     stateVectorMeanAnl%dateStampList(1), &
                                     'A', timeCounter_opt = 1, &
                                     containsFullField_opt = .false.)
        end if
      end if
      call rti_tmg_stop(5)

      !- Output all ensemble member analyses
      ! convert transformed to model variables for analysis and trial ensembles
      call rti_tmg_start(3,'--WriteEnsemble')
      if (.not. outputOnlyEnsMean .and. &
          (writeFSTDensAnalysis .or. writeNetCDFensAnalysis)) then
        call ens_writeEnsemble(ensembleAnl, '.', '', etiket_anl, 'A',  &
                               numBits_opt = 16, etiketAppendMemberNumber_opt = .true.,  &
                               containsFullField_opt = .true., &
                               writeNetCDF_opt = writeNetCDFensAnalysis, &
                               writeFSTD_opt = writeFSTDensAnalysis)
      end if
      call rti_tmg_stop(3)

      !- Output the sub-sampled ensemble analyses and increments
      if (writeSubSample) then
        call rti_tmg_start(5,'--WriteEnsMeanStdDev')
        ! Output the ensemble mean increment (include MeanAnl Psfc)
        call fln_ensAnlFileName( outFileName, 'subspace', tim_getDateStamp(), 0, ensFileNameSuffix_opt='inc' )
        ! here we assume 4 digits for the ensemble member!!!!
        etiket = trim(etiket_inc) // '0000'
        if (gsv_isAllocated(stateVectorMeanAnl4D)) then
          do stepIndex = 1, tim_nstepobs
            call gio_writeToFile(stateVectorMeanInc4D, outFileName, etiket,  &
                                 typvar_opt='R', writeHeightSfc_opt=.false., numBits_opt=numBits, &
                                 stepIndex_opt=stepIndex, containsFullField_opt=.false.)
            if (gsv_isAllocated(stateVectorMeanAnlSfcPres4D)) then
              call gio_writeToFile(stateVectorMeanAnlSfcPres4D, outFileName, etiket,  &
                                   typvar_opt='A', writeHeightSfc_opt=.true., &
                                   stepIndex_opt=stepIndex, containsFullField_opt=.true.)
            end if
          end do
        else
          do stepIndex = 1, tim_nstepobsinc
            call gio_writeToFile(stateVectorMeanInc, outFileName, etiket,  &
                                 typvar_opt = 'R', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                                 stepIndex_opt = stepIndex, containsFullField_opt=.false.)
            if (gsv_isAllocated(stateVectorMeanAnlSfcPres)) then
              call gio_writeToFile(stateVectorMeanAnlSfcPres, outFileName, etiket,  &
                                   typvar_opt = 'A', writeHeightSfc_opt = .true., &
                                   stepIndex_opt = stepIndex, containsFullField_opt = .true.)
            end if
          end do
        end if

        ! Output the ensemble mean analysis state
        call fln_ensAnlFileName( outFileName, 'subspace', tim_getDateStamp(), 0 )
        ! here we assume 4 digits for the ensemble member!!!!
        etiket = trim(etiket_anl) // '0000'
        if (gsv_isAllocated(stateVectorMeanAnl4D)) then
          do stepIndex = 1, tim_nstepobs
            call gio_writeToFile(stateVectorMeanAnl4D, outFileName, etiket,  &
                                 typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                                 stepIndex_opt = stepIndex, containsFullField_opt = .true.)
          end do
        else
          do stepIndex = 1, tim_nstepobsinc
            call gio_writeToFile(stateVectorMeanAnl, outFileName, etiket,  &
                                 typvar_opt = 'A', writeHeightSfc_opt = .false., numBits_opt = numBits, &
                                 stepIndex_opt = stepIndex, containsFullField_opt = .true.)
          end do
        end if
        call rti_tmg_stop(5)

        ! Output the sub-sampled analysis ensemble members
        call rti_tmg_start(3,'--WriteEnsemble')
        if (.not. outputOnlyEnsMean) then
          call ens_writeEnsemble(ensembleAnlSubSample, 'subspace', '', etiket_anl, 'A',  &
                                 numBits_opt = 16, etiketAppendMemberNumber_opt = .true.,  &
                                 containsFullField_opt = .true.)
        end if
        call rti_tmg_stop(3)

        ! Output the sub-sampled ensemble increments (include MeanAnl Psfc)
        call rti_tmg_start(3,'--WriteEnsemble')
        if (.not. outputOnlyEnsMean) then
          call ens_writeEnsemble(ensembleAnlIncSubSample, 'subspace', '', etiket_inc, 'R',  &
                                 numBits_opt = 16, etiketAppendMemberNumber_opt = .true.,  &
                                 containsFullField_opt = .false., resetTimeParams_opt = .true.)
          ! Also write the reference (analysis) surface pressure to increment files
          if (gsv_isAllocated(stateVectorMeanAnlSfcPresMpiGlb)) then
            call epp_writeToAllMembers(stateVectorMeanAnlSfcPresMpiGlb,  &
                                       ens_getNumMembers(ensembleAnlSubSample),  &
                                       etiket = etiket_inc, typvar = 'A', fileNameSuffix = 'inc',  &
                                       ensPath = 'subspace')
          end if
        end if
        call rti_tmg_stop(3)

      end if ! writeSubSample

      !- Output the unperturbed sub-sampled ensemble analyses
      if (writeSubSampleUnPert) then

        ! Output the sub-sampled analysis ensemble members
        call rti_tmg_start(3,'--WriteEnsemble')
        if (.not. outputOnlyEnsMean) then
          call ens_writeEnsemble(ensembleAnlSubSampleUnPert, 'subspace_unpert', '', etiket_anl, 'A',  &
                                 numBits_opt = 16, etiketAppendMemberNumber_opt = .true.,  &
                                 containsFullField_opt = .true.)
        end if
        call rti_tmg_stop(3)

      end if

    end if ! ens_isAllocated(ensembleAnl)

  end subroutine epp_postProcess

  !----------------------------------------------------------------------
  ! epp_writeToAllMembers (private subroutine)
  !----------------------------------------------------------------------
  subroutine epp_writeToAllMembers(stateVector, nEns, etiket, typvar,  &
                                   fileNameSuffix, ensPath)
    !
    !:Purpose:   Write the contents of the supplied stateVector to all
    !            ensemble member files in an efficient parallel way.
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(in) :: stateVector
    integer         , intent(in) :: nEns
    character(len=*), intent(in) :: etiket
    character(len=*), intent(in) :: typvar
    character(len=*), intent(in) :: fileNameSuffix
    character(len=*), intent(in) :: ensPath

    ! Locals:
    integer            :: memberIndex, stepIndex, writeFilePE(nEns)
    character(len=4)   :: memberIndexStr
    character(len=256) :: outFileName

    do memberIndex = 1, nEns
      writeFilePE(memberIndex) = mod(memberIndex-1, mmpi_nprocs)
    end do

    do memberIndex = 1, nEns

      if (mmpi_myid == writeFilePE(memberIndex)) then

        call fln_ensAnlFileName( outFileName, ensPath, tim_getDateStamp(),  &
                                 memberIndex, ensFileNameSuffix_opt=fileNameSuffix )
        write(memberIndexStr,'(I4.4)') memberIndex

        do stepIndex = 1, tim_nstepobsinc
          call gio_writeToFile(stateVector, outFileName,  &
                               trim(etiket) // memberIndexStr,  &
                               typvar_opt=trim(typvar), writeHeightSfc_opt=.true., &
                               stepIndex_opt=stepIndex, containsFullField_opt=.true., &
                               numBits_opt=16)
        end do

      end if

    end do

  end subroutine epp_writeToAllMembers

  !--------------------------------------------------------------------------
  ! epp_RTPS
  !--------------------------------------------------------------------------
  subroutine epp_RTPS(ensembleAnl, stateVectorStdDevAnl, stateVectorStdDevTrl, &
                      stateVectorMeanAnl, alphaRTPS)
    ! :Purpose: Apply Relaxation To Prior Spread ensemble inflation according
    !           to the factor alphaRTPS (usually between 0 and 1).
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ensembleAnl
    type(struct_gsv), intent(in)    :: stateVectorStdDevAnl
    type(struct_gsv), intent(in)    :: stateVectorStdDevTrl
    type(struct_gsv), intent(in)    :: stateVectorMeanAnl
    real(8)         , intent(in)    :: alphaRTPS

    ! Locals:
    integer :: varLevIndex, latIndex, lonIndex, stepIndex, memberIndex
    integer :: nEns, numVarLev, myLonBeg, myLonEnd, myLatBeg, myLatEnd
    real(8) :: factorRTPS
    real(4), pointer     :: stdDevTrl_ptr_r4(:,:,:,:), stdDevAnl_ptr_r4(:,:,:,:)
    real(4), pointer     :: meanAnl_ptr_r4(:,:,:,:), memberAnl_ptr_r4(:,:,:,:)

    write(*,*) 'epp_RTPS: Starting'

    call gsv_getField(stateVectorStdDevTrl,stdDevTrl_ptr_r4)
    call gsv_getField(stateVectorStdDevAnl,stdDevAnl_ptr_r4)
    call gsv_getField(stateVectorMeanAnl,meanAnl_ptr_r4)

    nEns = ens_getNumMembers(ensembleAnl)
    numVarLev = ens_getNumVarLev(ensembleAnl)
    call ens_getLatLonBounds(ensembleAnl, myLonBeg, myLonEnd, myLatBeg, myLatEnd)
    do varLevIndex = 1, numVarLev
      memberAnl_ptr_r4 => ens_getOneLev_r4(ensembleAnl,varLevIndex)
      do latIndex = myLatBeg, myLatEnd
        do lonIndex = myLonBeg, myLonEnd
          do stepIndex = 1, tim_nstepobsinc
            ! compute the inflation factor for RTPS
            if ( stdDevAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex) > 0.0 ) then
              factorRTPS = 1.0D0 + alphaRTPS *  &
                           ( stdDevTrl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex) -  &
                             stdDevAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex) ) /  &
                           stdDevAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex)
            else
              factorRTPS = 0.0D0
            end if
            ! apply the inflation factor to all Anl members (in place)
            if (factorRTPS > 0.0D0) then
              do memberIndex = 1, nEns
                ! TODO: We should simplify the floating point precision conversions by using
                !      memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =  &
                !           factorRTPS *  &
                !           ( memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) -  &
                !             meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex) ) +  &
                !           meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex)
                memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =  &
                     real( factorRTPS *  &
                           real(memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) -  &
                                meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex),8) +  &
                           real(meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex),8), 4)
              end do ! memberIndex
            end if ! factorRTPS > 0
          end do ! stepIndex
        end do ! lonIndex
      end do ! latIndex
    end do ! varLevIndex

    write(*,*) 'epp_RTPS: Finished'

  end subroutine epp_RTPS

  !--------------------------------------------------------------------------
  ! epp_RTPP
  !--------------------------------------------------------------------------
  subroutine epp_RTPP(ensembleAnl, ensembleTrl, stateVectorMeanAnl, &
                      stateVectorMeanTrl, alphaRTPP)
    ! :Purpose: Apply Relaxation To Prior Perturbation ensemble inflation according
    !           to the factor alphaRTPP (usually between 0 and 1).
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ensembleAnl
    type(struct_ens), intent(inout) :: ensembleTrl
    type(struct_gsv), intent(in)    :: stateVectorMeanAnl
    type(struct_gsv), intent(in)    :: stateVectorMeanTrl
    real(8)         , intent(in)    :: alphaRTPP

    ! Locals:
    integer :: varLevIndex, latIndex, lonIndex, stepIndex, memberIndex
    integer :: nEns, numVarLev, myLonBeg, myLonEnd, myLatBeg, myLatEnd
    real(4), pointer     :: meanAnl_ptr_r4(:,:,:,:), meanTrl_ptr_r4(:,:,:,:)
    real(4), pointer     :: memberAnl_ptr_r4(:,:,:,:), memberTrl_ptr_r4(:,:,:,:)

    write(*,*) 'epp_RTPP: Starting'

    call gsv_getField(stateVectorMeanAnl, meanAnl_ptr_r4)
    call gsv_getField(stateVectorMeanTrl, meanTrl_ptr_r4)

    nEns = ens_getNumMembers(ensembleAnl)
    numVarLev = ens_getNumVarLev(ensembleAnl)
    call ens_getLatLonBounds(ensembleAnl, myLonBeg, myLonEnd, myLatBeg, myLatEnd)

    do varLevIndex = 1, numVarLev
      memberAnl_ptr_r4 => ens_getOneLev_r4(ensembleAnl,varLevIndex)
      memberTrl_ptr_r4 => ens_getOneLev_r4(ensembleTrl,varLevIndex)
      do latIndex = myLatBeg, myLatEnd
        do lonIndex = myLonBeg, myLonEnd
          do stepIndex = 1, tim_nstepobsinc
            ! apply RTPP to all Anl members (in place)
            ! member_anl = mean_anl + (1-a)*(member_anl-mean_anl) + a*(member_trl-mean_trl)
            do memberIndex = 1, nEns
              ! TODO: We should simplify the floating point precision conversions by using
              !         memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =  &
              !              meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex) + &
              !              (1.00 - real(alphaRTPP,4)) * &
              !              ( memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) -  &
              !                meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex) ) +  &
              !              real(alphaRTPP,4) * &
              !              ( memberTrl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) -  &
              !                meanTrl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex) )
              ! or declaring 'alphaRTPP' as a 'real(4)'
              memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =                       &
                   real( real(meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex),8) +      &
                         (1.0D0 - alphaRTPP) *                                                  &
                         real(memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) -  &
                              meanAnl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex)  ,8) +  &
                         alphaRTPP *                                                            &
                         real(memberTrl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) -  &
                              meanTrl_ptr_r4(lonIndex,latIndex,varLevIndex,stepIndex)  ,8), 4)
            end do ! memberIndex
          end do ! stepIndex
        end do ! lonIndex
      end do ! latIndex
    end do ! varLevIndex

    write(*,*) 'epp_RTPP: Finished'

  end subroutine epp_RTPP

  !--------------------------------------------------------------------------
  ! epp_addRandomPert
  !--------------------------------------------------------------------------
  subroutine epp_addRandomPert(ensemble, stateVectorRefState, alphaRandomPert, &
                               randomSeed, useMemberAsHuRefState)
    ! :Purpose: Apply additive inflation using random perturbations from sampling
    !           the B matrix as defined by the regular namelist block NAMBHI, NAMBEN, etc.
    !           The scale factor alphaRandomPert (usually between 0 and 1) is used
    !           to simply multiply the resulting perturbations before adding to the original
    !           members. The perturbations have zero ensemble mean.
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ensemble
    type(struct_gsv), intent(in)    :: stateVectorRefState
    real(8)         , intent(in)    :: alphaRandomPert
    integer         , intent(in)    :: randomSeed
    logical         , intent(in)    :: useMemberAsHuRefState

    ! Locals:
    type(struct_gsv)         :: stateVectorPerturbation
    type(struct_gsv)         :: stateVectorPerturbationInterp
    type(struct_gsv)         :: stateVectorHuRefState
    type(struct_gsv)         :: stateVectorHuRefStateInterpHV
    type(struct_gsv)         :: stateVectorHuRefStateInterpV
    type(struct_gsv)         :: stateVectorP0Ref
    type(struct_vco), pointer :: vco_randomPert, vco_ens
    type(struct_hco), pointer :: hco_randomPert, hco_ens, hco_core
    character(len=12)  :: etiket
    real(8), allocatable :: controlVector_mpiglobal(:), controlVector(:)
    real(8), allocatable :: perturbationMean(:,:,:)
    real(8), pointer     :: PsfcRef(:,:,:,:)
    real(8), pointer     :: perturbation_ptr(:,:,:)
    real(4), pointer     :: memberAnl_ptr_r4(:,:,:,:)
    integer :: cvIndex, memberIndex, varLevIndex, lonIndex, latIndex, stepIndex, numStep
    integer :: nEns, numVarLev, myLonBeg, myLonEnd, myLatBeg, myLatEnd, varIndex
    integer :: middleStepIndex
    logical, save :: firstCall = .true.
    character(len=4), pointer :: varNamesWithLQ(:)
    character(len=4) :: varName

    call rti_tmg_start(4,'--AddEnsRandomPert')

    ! Get ensemble dimensions
    nEns = ens_getNumMembers(ensemble)
    numVarLev = ens_getNumVarLev(ensemble)
    numStep = ens_getNumStep(ensemble)
    call ens_getLatLonBounds(ensemble, myLonBeg, myLonEnd, myLatBeg, myLatEnd)
    vco_ens => ens_getVco(ensemble)
    hco_ens => ens_getHco(ensemble)

    ! Determine middle timestep of ensemble (in case it is 4D)
    middleStepIndex = (numStep + 1) / 2

    ! Define the horiz/vertical coordinate for perturbation calculation
    nullify(vco_randomPert)
    nullify(hco_randomPert)
    call hco_setupFromFile(hco_randomPert, './analysisgrid', 'ANALYSIS', 'Analysis' ) ! IN
    if ( hco_randomPert % global ) then
      etiket = 'BGCK_STDDEV'
    else
      etiket = 'STDDEV'
    end if
    call vco_setupFromFile(vco_randomPert, './bgcov', etiket)

    ! Special modification to vco_randomPert if a soil variables is present
    if ( vco_getNumLev(vco_ens,'OT','I0') > 0 .or. &
         vco_getNumLev(vco_ens,'OT','I1') > 0 ) then
      write(*,*)
      write(*,*) 'epp_addRandomPert: copying number of levels for land surface variables!'
      write(*,*)
      vco_randomPert%nlev_Other(:) = vco_ens%nlev_Other(:)
    end if

    ! Get list of variable names in the ensemble and modify if necessary
    nullify(varNamesWithLQ)
    call ens_varNamesList(varNamesWithLQ,ensemble)
    if (useMemberAsHuRefState .and. ens_varExist(ensemble,'HU')) then
      ! Replace HU with LQ so we can apply the transform directly in this routine
      do varIndex = 1, size(varNamesWithLQ)
        if (varNamesWithLQ(varIndex) == 'HU') varNamesWithLQ(varIndex) = 'LQ'
      end do
      if (mmpi_myid == 0) write(*,*) 'epp_addRandomPert: varNamesWithLQ = ', varNamesWithLQ(:)
    end if

    hco_core => hco_randomPert
    if (firstCall) then
      call rti_tmg_stop(4) ! stop counter, since Bmat has it's own counters
      call bmat_setup(hco_randomPert, hco_core, vco_randomPert)
      firstCall = .false.
      call rti_tmg_start(4,'--AddEnsRandomPert')
    end if
    call gvt_setup(hco_randomPert, hco_core, vco_randomPert)

    call rng_setup(abs(randomSeed))

    allocate(controlVector(cvm_nvadim))
    allocate(controlVector_mpiglobal(cvm_nvadim_mpiglobal))
    allocate(perturbationMean(myLonBeg:myLonEnd,myLatBeg:myLatEnd,numVarLev))
    perturbationMean(:,:,:) = 0.0d0

    ! NOTE: The following stateVectors will include LQ instead of HU when
    !       useMemberAsHuRefState=true. This results in the perturbations
    !       being provided by bmat_sqrtB in terms of LQ, allowing the conversion
    !       from LQ to HU to be done within this subroutine using the HU field
    !       of each ensemble member.
    call gsv_allocate(stateVectorPerturbation, 1, hco_randomPert, vco_randomPert, &
                      dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true., &
                      hInterpolateDegree_opt='LINEAR', &
                      varNames_opt=varNamesWithLQ)
    call gsv_allocate(stateVectorPerturbationInterp, 1, hco_ens, vco_ens, &
                      dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true., &
                      hInterpolateDegree_opt='LINEAR', &
                      varNames_opt=varNamesWithLQ)
    call gsv_getField(stateVectorPerturbationInterp,perturbation_ptr)

    ! allocate a minimal reference P0
    call gsv_allocate(statevectorP0Ref, 1, hco_ens, vco_randomPert, &
                      dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true., &
                      hInterpolateDegree_opt='LINEAR', &
                      varNames_opt=(/'P0'/))
    call gsv_getField(statevectorP0Ref, PsfcRef, 'P0')
    PsfcRef(:,:,:,:) = 100000.0D0

    ! prepare the reference state HU field for transforming LQ to HU perturbations
    if (ens_varExist(ensemble,'HU')) then
      call gsv_allocate(stateVectorHuRefState, 1, hco_ens, vco_ens,   &
                        dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true., &
                        allocHeightSfc_opt=.true., hInterpolateDegree_opt='LINEAR', &
                        hExtrapolateDegree_opt='MINIMUM', &
                        varNames_opt=(/'HU','TT','P0'/) )

      if (.not. useMemberAsHuRefState) then
        ! use the single provided state as the reference state and interpolate to perturbation grid
        call gsv_copy(stateVectorRefState, stateVectorHuRefState, allowVarMismatch_opt=.true.)
        call gsv_allocate(stateVectorHuRefStateInterpHV, 1, hco_randomPert, vco_randomPert,   &
                          dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true., &
                          allocHeightSfc_opt=.true., hInterpolateDegree_opt='LINEAR', &
                          hExtrapolateDegree_opt='MINIMUM', &
                          varNames_opt=(/'HU','TT','P0'/) )
        call int_interp_gsv(stateVectorHuRefState, stateVectorHuRefStateInterpHV)
        if (vco_ens%vcode == 21001 .and. vco_randomPert%vcode /= 21001) then
          call gsv_allocate(stateVectorHuRefStateInterpV, 1, hco_ens, vco_randomPert,   &
                            dateStamp_opt=tim_getDateStamp(), mpi_local_opt=.true., &
                            allocHeightSfc_opt=.true., hInterpolateDegree_opt='LINEAR', &
                            hExtrapolateDegree_opt='MINIMUM', &
                            varNames_opt=(/'HU','TT','P0'/) )
          call int_interp_gsv(stateVectorHuRefState, stateVectorHuRefStateInterpV)
        end if
        call gsv_deallocate(stateVectorHuRefState)
      end if

    end if

    do memberIndex = 1, nEns

      if( mmpi_myid == 0 ) then
        write(*,*)
        write(*,*) 'Computing random perturbation number= ', memberIndex
      end if

      ! global vector random control vector (independent of mpi topology)
      do cvIndex = 1, cvm_nvadim_mpiglobal
        controlVector_mpiglobal(cvIndex) = rng_gaussian()
      end do
      call bmat_reduceToMPILocal( controlVector, controlVector_mpiglobal )

      call rti_tmg_stop(4) ! stop counter, since Bmat has it's own counters
      if (ens_varExist(ensemble,'HU') .and. .not.useMemberAsHuRefState) then
        ! Use supplied reference state for LQ to HU conversion
        call bmat_sqrtB(controlVector, cvm_nvadim, &       ! IN
                        stateVectorPerturbation,   &       ! OUT
                        stateVectorRef_opt=stateVectorHuRefStateInterpHV) ! IN
      else
        ! No conversion from LQ to HU done in bmat_sqrtB
        call bmat_sqrtB(controlVector, cvm_nvadim, &   ! IN
                        stateVectorPerturbation)       ! OUT
      end if
      call rti_tmg_start(4,'--AddEnsRandomPert')

      if (vco_ens%vcode == 21001 .and. vco_randomPert%vcode /= 21001) then
        call int_interp_gsv(stateVectorPerturbation, stateVectorPerturbationInterp, &
                            statevectorRef_opt=stateVectorHuRefStateInterpV)
      else
        call int_interp_gsv(stateVectorPerturbation, stateVectorPerturbationInterp, &
                            statevectorRef_opt=stateVectorP0Ref)
      end if

      ! If desired, use member itself as reference state for LQ to HU conversion
      if (ens_varExist(ensemble,'HU') .and. useMemberAsHuRefState) then
        call ens_copyMember(ensemble, stateVectorHuRefState, memberIndex,  &
                            stepIndexEns_opt = middleStepIndex)
        call gvt_transform( stateVectorPerturbationInterp,  &          ! INOUT
                            'LQtoHU_tlm', &                            ! IN
                            stateVectorRef_opt=stateVectorHuRefState ) ! IN
      end if

      ! scale the perturbation by the specified factor
      call gsv_scale(stateVectorPerturbationInterp, alphaRandomPert)

      write(*,*) 'epp_addRandomPert: member ', memberIndex, ', perturbation min/maxval = ',  &
                 minval(perturbation_ptr), maxval(perturbation_ptr)

      do varLevIndex = 1, numVarLev
        varName = ens_getVarNameFromVarLev(ensemble,varLevIndex)
        memberAnl_ptr_r4 => ens_getOneLev_r4(ensemble,varLevIndex)
        do latIndex = myLatBeg, myLatEnd
          do lonIndex = myLonBeg, myLonEnd

            perturbationMean(lonIndex, latIndex, varLevIndex) =   &
                 perturbationMean(lonIndex, latIndex, varLevIndex) +  &
                 perturbation_ptr(lonIndex, latIndex, varLevIndex) / real(nEns, 8)

            ! Add perturbation to member
            do stepIndex = 1, numStep
              ! TODO: simplify the floating point precision conversions
              !      memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =  &
              !           memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) +  &
              !           real(perturbation_ptr(lonIndex, latIndex, varLevIndex),4)
              memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =  &
                   real( real(memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex),8) +  &
                              perturbation_ptr(lonIndex, latIndex, varLevIndex), 4)
            end do ! stepIndex

          end do ! lonIndex
        end do ! latIndex
      end do ! varLevIndex

    end do ! memberIndex

    ! remove the ensemble mean of the perturbations
    do varLevIndex = 1, numVarLev
      memberAnl_ptr_r4 => ens_getOneLev_r4(ensemble,varLevIndex)
      do latIndex = myLatBeg, myLatEnd
        do lonIndex = myLonBeg, myLonEnd
          do stepIndex = 1, numStep
            do memberIndex = 1, nEns
              ! TODO: simplify the floating point precision conversions
              !      memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =  &
              !           memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) -  &
              !           real(perturbationMean(lonIndex, latIndex, varLevIndex),4)
              memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex) =  &
                   real( real(memberAnl_ptr_r4(memberIndex,stepIndex,lonIndex,latIndex),8) -  &
                              perturbationMean(lonIndex, latIndex, varLevIndex), 4)
            end do ! memberIndex
          end do ! stepIndex
        end do ! lonIndex
      end do ! latIndex
    end do ! varLevIndex

    deallocate(controlVector)
    deallocate(controlVector_mpiglobal)
    deallocate(perturbationMean)
    call gsv_deallocate(stateVectorPerturbation)
    call gsv_deallocate(stateVectorPerturbationInterp)
    call gsv_deallocate(stateVectorP0Ref)
    if (gsv_isAllocated(stateVectorHuRefStateInterpHV)) then
      call gsv_deallocate(stateVectorHuRefStateInterpHV)
    end if
    if (gsv_isAllocated(stateVectorHuRefStateInterpV)) then
      call gsv_deallocate(stateVectorHuRefStateInterpV)
    end if

    call rti_tmg_stop(4)

  end subroutine epp_addRandomPert

  !-----------------------------------------------------------------
  ! epp_selectSubSample
  !-----------------------------------------------------------------
  subroutine epp_selectSubSample(ensembleAnl, ensembleAnlSubSample,  &
                                  ensembleTrl_opt, ensembleTrlSubSample_opt)
    ! :Purpose: Create sub-sampled ensembles of analyses and trials based on
    !           the contents of the ascii files 'sampletable' which lists
    !           the member indices for the subsample.
    implicit none

    ! Arguments:
    type(struct_ens)          , intent(in)  :: ensembleAnl
    type(struct_ens)          , intent(out) :: ensembleAnlSubSample
    type(struct_ens), optional, intent(in)  :: ensembleTrl_opt
    type(struct_ens), optional, intent(out) :: ensembleTrlSubSample_opt

    ! Locals:
    type(struct_gsv) :: stateVectorMember
    integer :: nulFile, ierr, status, numSubSample
    integer :: memberIndex, memberIndexSubSample, memberIndexFull
    integer :: memberIndexesSubSample(1000), memberIndexesFull(1000)
    integer, allocatable :: dateStampListInc(:)

    numSubSample = 0

    nulFile = 0
    ierr = fnom(nulFile, './sampletable', 'FTN+SEQ+R/O', 0)
    do
      read(nulFile,*, IOSTAT=status) memberIndexSubSample, memberIndexFull
      if (status < 0) exit

      numSubSample = numSubSample + 1
      write(*,*) 'epp_selectSubSample: ', memberIndexSubSample, memberIndexFull
      memberIndexesSubSample(numSubSample) = memberIndexSubSample
      memberIndexesFull(numSubSample) = memberIndexFull
    end do
    ierr = fclos(nulFile)

    write(*,*) 'epp_selectSubSample: number of subSample members = ', numSubSample

    allocate(dateStampListInc(tim_nstepobsinc))
    call tim_getstamplist(dateStampListInc,tim_nstepobsinc,tim_getDatestamp())

    call ens_allocate(ensembleAnlSubSample, numSubSample, tim_nstepobsinc,  &
                      ens_getHco(ensembleAnl), ens_getVco(ensembleAnl), dateStampListInc)
    if (present(ensembleTrlSubSample_opt)) then
      call ens_allocate(ensembleTrlSubSample_opt, numSubSample, tim_nstepobsinc,  &
                        ens_getHco(ensembleAnl), ens_getVco(ensembleAnl), dateStampListInc)
    end if

    call gsv_allocate(stateVectorMember, tim_nstepobsinc,  &
                      ens_getHco(ensembleAnl), ens_getVco(ensembleAnl),  &
                      dateStamp_opt=tim_getDateStamp(),  &
                      mpi_local_opt=.true., mpi_distribution_opt='Tiles', &
                      dataKind_opt=4, allocHeightSfc_opt=.false., &
                      allocHeight_opt=.false., allocPressure_opt=.false. )

    do memberIndex = 1, numSubSample
      ! copy analysis ensemble member
      call ens_copyMember(ensembleAnl, stateVectorMember,  &
                          memberIndexesFull(memberIndex))
      call ens_insertMember(ensembleAnlSubSample, stateVectorMember,  &
                            memberIndexesSubSample(memberIndex))

      if (present(ensembleTrl_opt) .and. present(ensembleTrlSubSample_opt)) then
        ! copy trial ensemble member
        call ens_copyMember(ensembleTrl_opt, stateVectorMember,  &
                            memberIndexesFull(memberIndex))
        call ens_insertMember(ensembleTrlSubSample_opt, stateVectorMember,  &
                              memberIndexesSubSample(memberIndex))
      end if
    end do

    call gsv_deallocate(stateVectorMember)
    deallocate(dateStampListInc)

  end subroutine epp_selectSubSample

  !-----------------------------------------------------------------
  ! epp_hybridRecentering
  !-----------------------------------------------------------------
  subroutine epp_hybridRecentering(ensembleAnl, stateVectorMeanAnl4D, &
                                   weightRecenter, weightRecenterLand, &
                                   useOptionTableRecenter, numMembersToRecenter)
    ! :Purpose: Modify an ensemble by recentering the members on a state provided
    !           in the file "recentering_analysis".
    !           The "weightRecenter" and "numMembersToRecenter" are used in the calculation
    !           to determine the amount of recentering and how many members it is
    !           applied to. Alternatively the information in the "optiontable" file
    !           can be used to perform a different amount of recentering on each
    !           member.
    implicit none

    ! Arguments:
    type(struct_ens), intent(inout) :: ensembleAnl
    type(struct_gsv), intent(inout) :: stateVectorMeanAnl4D
    real(8)         , intent(in)    :: weightRecenter(:)
    real(8)         , intent(in)    :: weightRecenterLand
    logical         , intent(in)    :: useOptionTableRecenter
    integer         , intent(in)    :: numMembersToRecenter

    ! Locals:
    type(struct_gsv) :: stateVectorRecenterAnl, stateVectorRecenterAnl4D
    type(struct_gsv) :: stateVectorEnsMean, stateVectorEnsMean4D
    type(struct_hco), pointer :: hco_ens
    type(struct_vco), pointer :: vco_ens
    character(len=30)    :: recenterAnlFileName = 'recentering_analysis'
    character(len=20)    :: stringArray(100)
    character(len=1000)  :: textLine
    integer              :: stepIndex, memberIndex, columnIndex
    integer              :: numMembers, numColumns, nulFile, status
    logical              :: recenterAnlFileExists
    real(8), allocatable :: weightArray(:,:), weightArrayEnsMean1(:), weightArrayEnsMean2(:)
    real(8), allocatable :: weightArrayLand(:)
    real(8)              :: weightFound
    integer              :: localDateStamp

    write(*,*) 'epp_hybridRecentering: RecenterAnlFileName = ', recenterAnlFileName

    ! check if recentering analysis file exists
    inquire(file = recenterAnlFileName, exist = recenterAnlFileExists)
    if (.not. recenterAnlFileExists) then
      call rti_abort('epp_hybridRecentering: The recentering analysis file does not exist')
    end if

    hco_ens => ens_getHco(ensembleAnl)
    vco_ens => ens_getVco(ensembleAnl)
    numMembers = ens_getNumMembers(ensembleAnl)

    allocate(weightArray(vco_maxNumLevels,0:numMembers))
    allocate(weightArrayLand(0:numMembers))
    allocate(weightArrayEnsMean1(vco_maxNumLevels))
    allocate(weightArrayEnsMean2(vco_maxNumLevels))

    ! read the optiontable file, if requested
    if (useOptionTableRecenter) then
      write(*,*) 'epp_hybridRecentering: using optiontable file to specify recentering weights.'
      nulFile = 0
      status = fnom(nulFile, './optiontable', 'FMT+SEQ+R/O', 0)
      read(nulFile,'(a)', IOSTAT = status) textLine
      if (status /= 0) then
        call rti_abort('epp_hybridRecentering: unable to read optiontable file')
      end if
      call utl_parseColumns(textLine, numColumns)
      if (mmpi_myid == 0) write(*,*) 'epp_hybridRecentering: optiontable file has ', numColumns, ' columns.'
      rewind(nulFile)
      do memberIndex = 0, numMembers
        read(nulFile,'(a)') textLine
        call utl_parseColumns(textLine, numColumns, stringArray_opt = stringArray)
        if (mmpi_myid == 0) write(*,*) memberIndex, (stringArray(columnIndex), columnIndex = 1, numColumns)
        read(stringArray(numColumns),'(f6.3)') weightFound
        weightArray(:, memberIndex) = weightFound
        if (mmpi_myid == 0) write(*,*) 'weightArray = ', weightArray(1, memberIndex)
      end do
      status = fclos(nulFile)
    else
      if (any( utl_isEqual(weightRecenter(1:vco_getNumLev(vco_ens, 'MM')),-1.d0) ) ) then
        write(*,*) ''
        write(*,*) 'Number of weightRecenter coefficients needed = ', vco_getNumLev(vco_ens, 'MM')
        write(*,*) 'Provided values : '
        write(*,*) weightRecenter(1:vco_getNumLev(vco_ens, 'MM'))
        call rti_abort('epp_hybridRecentering: A valid weightRecenter coefficient was not provided for all the vertical levels')
      end if
      do memberIndex = 0, numMembers
        weightArray(:, memberIndex) = weightRecenter(:)
      end do
    end if

    weightArrayEnsMean1(:) = sum(weightArray(:,:),2) / numMembers
    weightArrayEnsMean2(:) = 1.0d0 - weightArrayEnsMean1(:)

    do memberIndex = 0, numMembers
      weightArrayLand(memberIndex) = weightRecenterLand
    end do

    if (trim(utl_fileType(recenterAnlFileName)) == 'NetCDF') then
      localDateStamp = -1
    else if (trim(utl_fileType(recenterAnlFileName)) == 'FST') then
      localDateStamp = tim_getDateStamp()
    else
      call rti_abort('epp_hybridRecentering: unknown filetype of file: '//recenterAnlFileName)
    end if

    call gsv_allocate(stateVectorRecenterAnl, tim_nstepobsinc, hco_ens, vco_ens, &
                      dateStamp_opt = localDateStamp, mpi_local_opt = .true., &
                      mpi_distribution_opt = 'Tiles', dataKind_opt = 4, &
                      allocHeightSfc_opt = .false., hInterpolateDegree_opt = 'LINEAR', &
                      allocHeight_opt = .false., allocPressure_opt = .false.)

    call gsv_zero(stateVectorRecenterAnl)

    ! read in recentering analysis state (possibly 4D)
    if (gsv_isAllocated(stateVectorMeanAnl4D)) then

      ! This is for 4D ensemble mean case (where ensemble is only 3D)
      call gsv_allocate(stateVectorRecenterAnl4D, tim_nstepobs, hco_ens, vco_ens, &
                        dateStamp_opt = localDateStamp, mpi_local_opt = .true., &
                        mpi_distribution_opt = 'Tiles', dataKind_opt = 4, &
                        allocHeightSfc_opt = .false., hInterpolateDegree_opt = 'LINEAR', &
                        allocHeight_opt = .false., allocPressure_opt = .false.)

      call gsv_zero(stateVectorRecenterAnl4D)

      do stepIndex = 1, tim_nstepobs
        call gio_readFromFile(stateVectorRecenterAnl4D, recenterAnlFileName, ' ', ' ',  &
                              stepIndex_opt = stepIndex, containsFullField_opt = .true., &
                              readHeightSfc_opt = .false.)
      end do
      call gsv_copy(stateVectorRecenterAnl4D, stateVectorRecenterAnl, allowTimemismatch_opt = .true.)

      ! Compute ensemble mean (before recentering) and make it 4D
      call gsv_allocate(stateVectorEnsMean, tim_nstepobsinc, hco_ens, vco_ens,  &
                        dateStamp_opt = localDateStamp, mpi_local_opt = .true., &
                        mpi_distribution_opt = 'Tiles', dataKind_opt = 4, &
                        allocHeightSfc_opt = .false., hInterpolateDegree_opt = 'LINEAR', &
                        allocHeight_opt = .false., allocPressure_opt = .false.)

      call gsv_zero(stateVectorEnsMean)
      call ens_computeMean(ensembleAnl)
      call ens_copyEnsMean(ensembleAnl, stateVectorEnsMean)

      call gsv_allocate(stateVectorEnsMean4D, tim_nstepobs, hco_ens, vco_ens,   &
                        dateStamp_opt = localDateStamp, mpi_local_opt = .true., &
                        mpi_distribution_opt = 'Tiles', dataKind_opt = 4, &
                        allocHeightSfc_opt = .false., hInterpolateDegree_opt = 'LINEAR', &
                        allocHeight_opt = .false., allocPressure_opt = .false.)

      call gsv_zero(stateVectorEnsMean4D)
      call gsv_3Dto4D(stateVectorEnsMean4D, stateVectorEnsMean)
      call gsv_deallocate(stateVectorEnsMean)

    else

      do stepIndex = 1, tim_nstepobsinc
        call gio_readFromFile(stateVectorRecenterAnl, recenterAnlFileName, ' ', ' ',  &
                              stepIndex_opt = stepIndex, containsFullField_opt = .true., &
                              readHeightSfc_opt = .false.)
      end do

    end if

    ! apply recentering
    call ens_recenter(ensembleAnl, stateVectorRecenterAnl, &
                      recenteringCoeff_opt = weightArray(:,1:numMembers),  &
                      numMembersToRecenter_opt = numMembersToRecenter, &
                      recenteringCoeffLand_opt = weightArrayLand)

    ! now apply recentering separately to 4D ensemble mean
    if (gsv_isAllocated(stateVectorMeanAnl4D)) then

      ! stateVectorMeanAnl4D = weight1*stateVectorRecenterAnl4D + weight2*stateVectorEnsMean4D
      call gsv_scaleVertical(statevectorRecenterAnl4D, weightArrayEnsMean1)
      call gsv_scaleVertical(statevectorEnsMean4D    , weightArrayEnsMean2)
      call gsv_copy(statevectorRecenterAnl4D, stateVectorMeanAnl4D)
      call gsv_add(statevectorEnsMean4D, stateVectorMeanAnl4D)

      call gsv_deallocate(stateVectorRecenterAnl4D)
      call gsv_deallocate(stateVectorEnsMean4D)
    end if

    call gsv_deallocate(stateVectorRecenterAnl)
    if (allocated(weightArray)) deallocate(weightArray)
    if (allocated(weightArrayEnsMean1)) deallocate(weightArrayEnsMean1)
    if (allocated(weightArrayEnsMean2)) deallocate(weightArrayEnsMean2)

  end subroutine epp_hybridRecentering

  !-----------------------------------------------------------------
  ! epp_printStdDevStats
  !-----------------------------------------------------------------
  subroutine epp_printStdDevStats(stateVectorStdDev, fileName, ftype, nEns)
    !
    ! :Purpose: Print statistics of a field to an ASCII output file
    !
    implicit none

    ! Arguments:
    type(struct_gsv),  intent(in) :: stateVectorStdDev  ! State vector containing the precomputed standard deviation
    character(len=*),  intent(in) :: fileName           ! File name containing the output
    character(len=1),  intent(in) :: ftype              ! Type of fields ('A' for analysis, 'F' for forecast and 'P' for perturbed)
    integer,           intent(in) :: nEns               ! Size of the ensemble

    ! Locals:
    real(8), allocatable          :: stdDevValue(:)
    type(struct_vco), pointer     :: vco
    type(struct_hco), pointer     :: hco
    character(len=4), allocatable :: nomvar_v(:)
    character(len=4)              :: varLevel
    real(8), allocatable          :: scaleFactor(:)
    real(4), allocatable          :: pressureOrHeightOrDepth(:)
    integer                       :: ierr, latIndex, lonIndex, nulFile
    integer                       :: varLevIndex, varLevIndexCount, numVarLev
    integer                       :: varLevIndexUU, varLevIndexVV
    integer                       :: levIndex, nLev_M
    real(4), pointer              :: stdDev_ptr_r4(:,:,:)
    real(8)                       :: pzSfc(1,1)
    real(8), pointer              :: pressureOrHeight_T(:,:,:), pressureOrHeight_M(:,:,:)
    real(8), save, allocatable    :: weight(:,:)
    logical, save                 :: firstCall = .true.
    real(8), parameter            :: elapsed = 0.0d0

    vco => gsv_getVco(stateVectorStdDev)
    nLev_M = vco_getNumLev(vco,'MM')

    numVarLev = gsv_getNumVarLev(stateVectorStdDev)
    allocate(nomvar_v(numVarLev))
    allocate(pressureOrHeightOrDepth(numVarLev))
    allocate(stdDevValue(numVarLev))
    allocate(scaleFactor(numVarLev))

    ! compute a 2D weight field used for horizontal averaging
    hco => gsv_getHco(stateVectorStdDev)
    if (firstCall) then
      ! weights are reduced in the overlap region in case of a Yin-Yang grid
      allocate(weight(stateVectorStdDev%ni,stateVectorStdDev%nj))
      weight(:,:) = 0.0d0
      call hco_weight(hco, weight)
      firstCall = .false.
    end if
    ! compute global mean variance accounting for weights
    call gsv_getField(stateVectorStdDev,stdDev_ptr_r4)
    stdDevValue(:) = 0.0D0
    do varLevIndex = 1, numVarLev
      do latIndex = stateVectorStdDev%myLatBeg, stateVectorStdDev%myLatEnd
        do lonIndex = stateVectorStdDev%myLonBeg, stateVectorStdDev%myLonEnd
          stdDevValue(varLevIndex) = stdDevValue(varLevIndex) +  &
               (stdDev_ptr_r4(lonIndex,latIndex,varLevIndex)**2) *  &
               weight(lonIndex,latIndex)
        end do
      end do
      call mmpi_allreduce_sumreal8scalar(stdDevValue(varLevIndex))
      stdDevValue(varLevIndex) = stdDevValue(varLevIndex)**0.5
    end do

    if (vco%vgridPresent) then

      if (vco%vcode == 5002 .or. vco%vcode == 5005) then
        ! compute pressure for a column where Psfc=1000hPa
        pzSfc(1,1) = 1000.0D2 !1000 hPa
        ! pressure levels
        call czp_fetch3DLevels(vco, pzSfc, fldM_opt=pressureOrHeight_M, fldT_opt=pressureOrHeight_T)
      else if (vco%vcode == 21001) then
        ! compute height for a column where HeightSfc=0m
        pzSfc(1,1) = 0.0D0
        ! height levels
        call czp_fetch3DLevels(vco, sfcFld=pzSfc, sfcFldLS_opt=pzSfc, &
                               fldM_opt=pressureOrHeight_M, fldT_opt=pressureOrHeight_T)
      else
        write(*,*) 'vCode = ', vco%vcode
        call rti_abort('epp_printStdDevStats: Unknown vCode')
      end if

      ! set the variable name and pressure for each element of column
      do varLevIndex = 1, numVarLev
        levIndex = gsv_getLevFromVarLev(stateVectorStdDev, varLevIndex)
        nomvar_v(varLevIndex) = gsv_getVarNameFromVarLev(stateVectorStdDev,varLevIndex)
        varLevel = vnl_varLevelFromVarname(nomvar_v(varLevIndex))
        if (varLevel == 'MM') then
          pressureOrHeightOrDepth(varLevIndex) = real(pressureOrHeight_M(1,1,levIndex) / &
                                                       max(pzSfc(1,1),maxval(pressureOrHeight_M)),4)
        else if (varLevel == 'TH') then
          pressureOrHeightOrDepth(varLevIndex) = real(pressureOrHeight_T(1,1,levIndex) / &
                                                      max(pzSfc(1,1),maxval(pressureOrHeight_T)),4)
        else
          if (vco%vcode == 5002 .or. vco%vcode == 5005) then
            pressureOrHeightOrDepth(varLevIndex) = 1.0
          else
            pressureOrHeightOrDepth(varLevIndex) = 0.0
          end if
        end if
      end do
      deallocate(pressureOrHeight_M)
      deallocate(pressureOrHeight_T)

    else if (vco%nLev_depth > 0) then

      ! set the variable name and depth for each element of column
      do varLevIndex = 1, numVarLev
        nomvar_v(varLevIndex) = gsv_getVarNameFromVarLev(stateVectorStdDev,varLevIndex)
        if (vnl_varLevelFromVarName(nomvar_v(varLevIndex)) == 'SS') then
          pressureOrHeightOrDepth(varLevIndex) = 0.0
        else
          levIndex = gsv_getLevFromVarLev(stateVectorStdDev, varLevIndex)
          pressureOrHeightOrDepth(varLevIndex) = real(vco%depths(levIndex),4)
        end if
      end do

    else

      call rti_abort('epp_printStdDevStats: Unknown type of levels')

    end if

    ! set the scaleFactor and stdDevValue for each element of column
    do varLevIndex = 1, numVarLev
      if ( (nomvar_v(varLevIndex) == 'UU') .or. (nomvar_v(varLevIndex) == 'VV') ) then
        scaleFactor(varLevIndex) = MPC_KNOTS_PER_M_PER_S_R8
      else if (nomvar_v(varLevIndex) == 'P0') then
        scaleFactor(varLevIndex) = MPC_MBAR_PER_PA_R8
      else
        scaleFactor(varLevIndex) = 1.0d0
      end if
      stdDevValue(varLevIndex) = scaleFactor(varLevIndex) * stdDevValue(varLevIndex)
    end do

    ! write to file
    if (mmpi_myid == 0) then
      write(*,*) 'epp_printStdDevStats: Opening ascii output file: ', trim(fileName)
      nulFile = 0
      ierr = fnom (nulFile, fileName, 'SEQ+R/W', 0)
      if (ierr /= 0) then
        call rti_abort('epp_printStdDevStats: Cannot open ascii output file')
      end if

      varLevIndexCount = 0
      if ( (nomvar_v(1) == 'UU') .and. (nomvar_v(1+nLev_M) == 'VV') ) then
        do levIndex = 1, nLev_M
          varLevIndexCount = varLevIndexCount + 2
          varLevIndexUU = levIndex
          varLevIndexVV = levIndex + nLev_M
          write(nulFile,100) elapsed, ftype, nEns, nomvar_v(varLevIndexUU), &
                             pressureOrHeightOrDepth(varLevIndexUU), stdDevValue(varLevIndexUU)
          write(nulFile,100) elapsed, ftype, nEns, nomvar_v(varLevIndexVV), &
                             pressureOrHeightOrDepth(varLevIndexVV), stdDevValue(varLevIndexVV)
        end do
      end if
      do varLevIndex = varLevIndexCount+1, numVarLev
        write(nulFile,100) elapsed, ftype, nEns, nomvar_v(varLevIndex), &
                           pressureOrHeightOrDepth(varLevIndex), stdDevValue(varLevIndex)
      end do
      ierr = fclos(nulFile)
    end if

100 format(f7.2,1x,A1,1x,I5,1x,A4,1x,f12.7,1x,(2E12.5))

    deallocate(nomvar_v)
    deallocate(pressureOrHeightOrDepth)
    deallocate(scaleFactor)
    deallocate(stdDevValue)

  end subroutine epp_printStdDevStats

end module ensPostProcess_mod
