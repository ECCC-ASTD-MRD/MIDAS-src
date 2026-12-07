
module scaleDecomposition_mod
  ! MODULE scaleDecomposition_mod (prefix='scd' category='4. Data Object transformations')
  !
  ! :Purpose: To perform horizontal and vertical scale decomposition of an ensemble
  !           state vector
  !
  use utilities_mod
  use runtimeInfo_mod
  use horizontalCoord_mod
  use verticalCoord_mod
  use ensembleStatevector_mod
  use gridStateVector_mod
  use midasMpi_mod
  use globalSpectralTransform_mod
  use lamSpectralTransform_mod
  use verticalModes_mod
  use varNameList_mod
  use timeCoord_mod
  use earthConstants_mod
  use mathPhysConstants_mod

  implicit none
  save
  private

  ! Public subroutines
  public :: scd_horizontal, scd_vertical

contains

  !--------------------------------------------------------------------------
  ! scd_horizontal
  !--------------------------------------------------------------------------
  subroutine scd_horizontal(ensembleStateVector, nEnsOverDimension, nHorizWaveBand, horizWaveBandPeaks, &
                            decompositionMode, filterResponseFunctionMode, &
                            horizWaveBandIndexSelected_opt, writeResponseFunction_opt)
    !
    ! :Purpose: Perform a horizontal scale decomposition of an ensemble state vector
    !
    !           Mode Split (e.g. for SDL in bMatrixEnsemble_mod)
    !
    !             - --- Ensemble Data at the Start  ---
    !
    !               - ensembleStateVector(1               ) contains the full data
    !               - ensembleStateVector(2:nHorizWaveBand) already allocated but empty
    !
    !             - --- Ensemble Data at the End    ---
    !
    !               - ensembleStateVector(nHorizWaveBand  ) contains the largest scales
    !               - ...
    !               - ensembleStateVector(1               ) contains the smallest scales
    !
    !           Mode Select (e.g. for SDLwSL in bMatrixEnsemble_mod)
    !
    !             - --- Ensemble Data at the Start  ---
    !
    !               - ensembleStateVector(1) contains the full data
    !
    !             - --- Ensemble Data at the End    ---
    !
    !               - ensembleStateVector(1) contains the selected scales
    !
    implicit none

    ! Arguments:
    type(struct_ens),  intent(inout) :: ensembleStateVector(:) ! Full perturbations in input, one or more horiz wavebands in output
    integer,           intent(in)    :: nEnsOverDimension ! Ensemble size used for the spectral transform
    integer,           intent(in)    :: nHorizWaveBand ! Number of horizontal wavebands
    integer,           intent(in)    :: horizWaveBandPeaks(:) ! Total wavenumbers corresponding to peaks of each waveband
    character(len=*),  intent(in)    :: decompositionMode ! 'Split' or 'Select'
    character(len=*),  intent(in)    :: filterResponseFunctionMode ! 'SumToOne' or 'SquareSumToOne'
    integer, optional, intent(in)    :: horizWaveBandIndexSelected_opt ! Selected waveband when 'decompositionMode' = 'select'
    logical, optional, intent(in)    :: writeResponseFunction_opt ! Option to write filter response functions

    ! Locals:
    type(struct_hco), pointer :: hco
    type(struct_vco), pointer :: vco
    type(struct_gst) :: gstFilter
    integer :: nEns, nTrunc, horizWaveBandIndexSelected
    integer :: horizWaveBandIndex, memberindex, stepIndex, levIndex, latIndex, lonIndex
    integer :: ila_filter, p, nla_filter, nphase_filter
    real(8), allocatable :: ResponseFunction(:,:)
    real(8), allocatable :: bandSum(:,:)
    real(8) :: totwvnb_r8, temp_r8, waveLength
    real(8), allocatable :: ensPertSP(:,:,:)
    real(8), allocatable :: ensPertSPfiltered(:,:,:)
    real(8), allocatable :: ensPertGD(:,:,:)
    real(4), pointer     :: ptr4d_r4(:,:,:,:), ptr4d2_r4(:,:,:,:)
    integer, allocatable :: nIndex_vec(:)
    integer :: totwvnb, totwvnbMax
    integer :: myLonBeg, myLonEnd, myLatBeg, myLatEnd
    integer :: lonPerPE, latPerPE, lonPerPEmax, latPerPEmax
    integer :: mIndex, nIndex, mymBeg, mymEnd, mynBeg, mynEnd, mymSkip, mynSkip
    integer :: mymCount, mynCount
    integer :: horizWaveBandIndexStart, horizWaveBandIndexEnd
    integer :: horizWaveBandIndexLoopStart, horizWaveBandIndexLoopEnd, horizWaveBandIndexLoopDirection
    type(struct_lst)   :: lst_ben_filter ! Spectral transform Parameters for filtering
    character(len=128) :: outfilename
    character(len=2)   :: wbnum
    character(len=19)  :: kind
    logical :: writeResponseFunction

    call rti_tmg_start(189,'scd_horizontal')
    
    if ( mmpi_myid == 0 ) then
      write(*,*)
      write(*,*) 'Horizontal scale decomposition of ensemble'
      write(*,*) '   number of WaveBands for filtering = ', nHorizWaveBand
      write(*,*) '   WaveBand Peaks (total wavenumber)...'
      do horizWaveBandIndex = 1, nHorizWaveBand
        write(*,*) horizWaveBandIndex, horizWaveBandPeaks(horizWaveBandIndex)
      end do
    end if

    if (present(writeResponseFunction_opt)) then
      writeResponseFunction = writeResponseFunction_opt
    else
      writeResponseFunction = .false.
    end if

    nEns = ens_getNumMembers(ensembleStateVector(1))

    hco => ens_getHco(ensembleStateVector(1))
    vco => ens_getVco(ensembleStateVector(1))

    call mmpi_setup_latbands(hco%nj, latPerPE, latPerPEmax, myLatBeg, myLatEnd)
    call mmpi_setup_lonbands(hco%ni, lonPerPE, lonPerPEmax, myLonBeg, myLonEnd)

    if (present(horizWaveBandIndexSelected_opt)) then
      horizWaveBandIndexSelected=horizWaveBandIndexSelected_opt
    else
      horizWaveBandIndexSelected=-1
    end if

    !
    !- Setup a spectral transform for filtering (nk = nEnsOverDimension)
    !
    if (trim(decompositionMode) == 'Split') then
      nTrunc = horizWaveBandPeaks(1)
    else if (trim(decompositionMode) == 'Select') then
      if (horizWaveBandIndexSelected == 1) then
        nTrunc = -1 ! no truncation needed to extract the smallest scales
      else if (horizWaveBandIndexSelected == -1) then
        call rti_abort('scd_horizontal: horizWaveBandIndexSelected_opt must be provided in Select mode')
      else
        nTrunc = horizWaveBandPeaks(horizWaveBandIndexSelected-1)
      end if
    else
      write(*,*)
      write(*,*) 'decomposition mode = ', trim(decompositionMode)
      call rti_abort('scd_horizontal: unknown decomposition mode')
    end if

    if (trim(filterResponseFunctionMode) /= 'SumToOne'      .and. &
        trim(filterResponseFunctionMode) /= 'SquareSumToOne') then
      write(*,*)
      write(*,*) 'filter response function mode = ', trim(filterResponseFunctionMode)
      call rti_abort('scd_horizontal: unknown filter response function mode')
    end if

    if (hco%global) then
      ! Global mode
      call gst_setup(gstFilter,hco%ni,hco%nj,nTrunc,nEnsOverDimension)

      nla_filter = gst_getNla(gstFilter)
      nphase_filter = 2

      allocate(nIndex_vec(nla_filter))
      call mmpi_setup_m(gst_getNtrunc(gstFilter),mymBeg,mymEnd,mymSkip,mymCount)
      call mmpi_setup_n(gst_getNtrunc(gstFilter),mynBeg,mynEnd,mynSkip,mynCount)
      ila_filter = 0
      do mIndex = mymBeg, mymEnd, mymSkip
        do nIndex = mynBeg, mynEnd, mynSkip
          if (mIndex.le.nIndex) then
            ila_filter = ila_filter + 1
            nIndex_vec(ila_filter) = nIndex
          end if
        end do
      end do

    else
      ! LAM mode
      call lst_Setup(lst_ben_filter,                                                      & ! OUT
                     hco%ni, hco%nj, hco%dlon, nTrunc,                                    & ! IN
                     'LatLonMN', maxlevels_opt=nEnsOverDimension, gridDataOrder_opt='kij')  ! IN

      nla_filter    = lst_ben_filter%nla
      nphase_filter = lst_ben_filter%nphase
    end if

    !
    !- 1.  Scale decomposition for every waveband except for waveband #1
    !
    if (trim(decompositionMode) == 'Split') then
      horizWaveBandIndexStart     = 2 ! Skip the smallest scales
      horizWaveBandIndexEnd       = nHorizWaveBand
      horizWaveBandIndexLoopStart = horizWaveBandIndexEnd ! Start with the largest scales
      horizWaveBandIndexLoopEnd   = horizWaveBandIndexStart
      horizWaveBandIndexLoopDirection = -1
    else ! Select
      horizWaveBandIndexStart     = horizWaveBandIndexSelected
      horizWaveBandIndexEnd       = horizWaveBandIndexSelected
      horizWaveBandIndexLoopStart = horizWaveBandIndexStart
      horizWaveBandIndexLoopEnd   = horizWaveBandIndexEnd
      horizWaveBandIndexLoopDirection = 1
    end if

    allocate(ResponseFunction(nla_filter,horizWaveBandIndexStart:horizWaveBandIndexEnd))
    allocate(ensPertSP(nla_filter,nphase_filter,nEnsOverDimension))
    allocate(ensPertSPfiltered(nla_filter,nphase_filter,nEnsOverDimension))
    allocate(ensPertGD(nEnsOverDimension,myLonBeg:myLonEnd,myLatBeg:myLatEnd))

    ensPertSP        (:,:,:) = 0.0d0
    ensPertSPfiltered(:,:,:) = 0.0d0

    !- 1.1 Pre-compute the response function
    do horizWaveBandIndex = horizWaveBandIndexLoopStart, horizWaveBandIndexLoopEnd, horizWaveBandIndexLoopDirection

      totwvnbMax=-1
      do ila_filter = 1, nla_filter
        if (hco%global) then
          totwvnb_r8 = real(nIndex_vec(ila_filter),8)
        else
          totwvnb_r8 = lst_ben_filter%k_r8(ila_filter)
        end if
        totwvnbMax=max(totwvnbMax,nint(totwvnb_r8))

        responseFunction(ila_filter,horizWaveBandIndex) = &
             scd_filterResponseFunction(totwvnb_r8,horizWaveBandIndex, horizWaveBandPeaks, &
                                        nHorizWaveBand)
        if (trim(filterResponseFunctionMode) == 'SquareSumToOne') then
          responseFunction(ila_filter,horizWaveBandIndex) = sqrt(responseFunction(ila_filter,horizWaveBandIndex))
        end if

        write(*,*) totwvnb_r8, ResponseFunction(ila_filter,horizWaveBandIndex)
      end do

      ! For visualization only: Compute and output the response function for each integer total wave number
      if (writeResponseFunction .and. mmpi_myid == 0) then

        write(wbnum,'(I2.2)') horizWaveBandIndex
        outfilename = "./ResponseFunction_"//wbnum//".txt"
        open (unit=99,file=outfilename,action="write",status="new")

        do totwvnb = 0, totwvnbMax
          temp_r8 = scd_filterResponseFunction(real(totwvnb,8),horizWaveBandIndex, horizWaveBandPeaks, nHorizWaveBand)
          if (trim(filterResponseFunctionMode) == 'SquareSumToOne') then
            temp_r8 = sqrt(temp_r8)
          end if
          if (hco%global) then
            if (totwvnb /= 0) then
              waveLength=2.d0*MPC_PI_R8*ec_ra/real(totwvnb,8)
            else
              waveLength=0.d0
            end if
            write(99,'(I4,2X,F7.1,2X,F5.3)') totwvnb, waveLength/1000.d0, temp_r8
          else
            write(99,'(I4,2X,F5.3)') totwvnb, temp_r8
          end if
        end do

        close(unit=99)
      end if

    end do ! horizWaveBandIndex

    if (hco%global) deallocate(nIndex_vec)

    do stepIndex = 1, ens_getNumStep(ensembleStateVector(1)) ! Loop on ensemble time bin
      do levIndex = 1, ens_getNumVarLev(ensembleStateVector(1)) ! Loop on variables and vertical levels

        ptr4d_r4 => ens_getOneLev_r4(ensembleStateVector(1),levIndex)

        !- 1.2 GridPoint space -> Spectral Space
        !$OMP PARALLEL DO PRIVATE (latIndex)
        do latIndex = myLatBeg, myLatEnd
          ensPertGD(:,:,latIndex) = 0.0d0
        end do
        !$OMP END PARALLEL DO
        !$OMP PARALLEL DO PRIVATE (memberIndex,latIndex,lonIndex)
        do latIndex = myLatBeg, myLatEnd
          do lonIndex = myLonBeg, myLonEnd
            do memberIndex = 1, nEns
              ensPertGD(memberIndex,lonIndex,latIndex) = dble(ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex))
            end do
          end do
        end do
        !$OMP END PARALLEL DO
        if (hco%global) then
          ! Global Mode
          call gst_reespe_kij(gstFilter, & ! IN
                              ensPertSP, & ! OUT
                              ensPertGD)   ! IN
        else
          ! LAM mode
          kind = 'GridPointToSpectral'
          call lst_VarTransform(lst_ben_filter,         & ! IN
                                ensPertSP,              & ! OUT
                                ensPertGD,              & ! IN
                                kind, nEnsOverDimension ) ! IN
        end if

        !- 1.3 Filtering and transformation back to grid point space
        do horizWaveBandIndex = horizWaveBandIndexLoopStart, horizWaveBandIndexLoopEnd, horizWaveBandIndexLoopDirection

          ! Filtering
          !$OMP PARALLEL DO PRIVATE (memberIndex,p,ila_filter)
          do memberIndex = 1, nEns
            do p = 1, nphase_filter
              do ila_filter = 1, nla_filter
                ensPertSPfiltered(ila_filter,p,memberIndex) = &
                     ensPertSP(ila_filter,p,memberIndex) * responseFunction(ila_filter,horizWaveBandIndex)
              end do
            end do
          end do
          !$OMP END PARALLEL DO

          ! Spectral Space -> GridPoint space
          if (hco%global) then
            ! Global Mode
            call gst_speree_kij(gstFilter,         & ! IN
                                ensPertSPfiltered, & ! IN
                                ensPertGD)           ! OUT
          else
            ! LAM mode
            kind = 'SpectralToGridPoint'
            call lst_VarTransform(lst_ben_filter,         & ! IN
                                  ensPertSPfiltered,      & ! IN
                                  ensPertGD,              & ! OUT
                                  kind, nEnsOverDimension)  ! IN
          end if

          if (trim(decompositionMode) == 'Split') then
            ptr4d_r4 => ens_getOneLev_r4(ensembleStateVector(horizWaveBandIndex),levIndex)
          else
            ptr4d_r4 => ens_getOneLev_r4(ensembleStateVector(1),levIndex)
          end if
          !$OMP PARALLEL DO PRIVATE (memberIndex,latIndex,lonIndex)
          do latIndex = myLatBeg, myLatEnd
            do lonIndex = myLonBeg, myLonEnd
              do memberIndex = 1, nEns
                ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = real(ensPertGD(memberIndex,lonIndex,latIndex),4)
              end do
            end do
          end do
          !$OMP END PARALLEL DO

        end do ! horizWaveBandIndex
      end do ! time bins
    end do ! variables&levels

    deallocate(ensPertGD)
    deallocate(responseFunction)
    deallocate(ensPertSP)
    deallocate(ensPertSPfiltered)

    !
    !- 2.  In split mode, isolate the smallest scales in horizWaveBandIndex = 1 by difference in grid point space
    !
    if (trim(decompositionMode) == 'Split') then

      allocate(bandSum(nEns,ens_getNumStep(ensembleStateVector(1))))
      do levIndex = 1, ens_getNumVarLev(ensembleStateVector(1))
        ptr4d_r4  => ens_getOneLev_r4(ensembleStateVector(1),levIndex) ! full scale
        !$OMP PARALLEL DO PRIVATE (memberIndex,stepIndex,lonIndex,latIndex,horizWaveBandIndex,bandSum,ptr4d2_r4)
        do latIndex = myLatBeg, myLatEnd
          do lonIndex = myLonBeg, myLonEnd
            bandSum(:,:) = 0.d0
            do horizWaveBandIndex = 2, nHorizWaveBand
              ptr4d2_r4 => ens_getOneLev_r4(ensembleStateVector(horizWaveBandIndex),levIndex) ! other scale
              do stepIndex = 1, ens_getNumStep(ensembleStateVector(1))
                do memberIndex = 1, nEns
                  bandSum(memberIndex,stepIndex) = bandSum(memberIndex,stepIndex) + real(ptr4d2_r4(memberIndex,stepIndex,lonIndex,latIndex),8)
                end do
              end do
            end do
            do stepIndex = 1, ens_getNumStep(ensembleStateVector(1))
              do memberIndex = 1, nEns
                ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = real(real(ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex),8) - bandSum(memberIndex,stepIndex),4)
              end do
            end do
          end do
        end do
        !$OMP END PARALLEL DO
      end do
      deallocate(bandSum)

    end if

    call rti_tmg_stop(189)
    
  end subroutine scd_horizontal

  !--------------------------------------------------------------------------
  ! scd_vertical
  !--------------------------------------------------------------------------
  subroutine scd_vertical(ensembleStateVector,                               &
                          ensembleStateVectorForMean, nVertWaveBand,         &
                          vertWaveBandPeaks, vertmodesLengthScale,           &
                          decompositionMode, decompositionType,              &
                          vertWaveBandIndexSelected_opt,                     &
                          writeResponseFunction_opt, writeTransformInfo_opt, &
                          TGhandling_opt, decompose3dPressure_opt)
    !
    ! :Purpose: Perform a vertical scale decomposition of an ensemble state vector
    !
    !           Mode Split (e.g. for SDL in bMatrixEnsemble_mod)
    !
    !             - --- Ensemble Data at the Start  ---
    !
    !               - ensembleStateVector(1               ) contains all the vertical scales
    !               - ensembleStateVector(2:nVertWaveBand) already allocated but empty
    !
    !             - --- Ensemble Data at the End    ---
    !
    !               - ensembleStateVector(nVertWaveBand  ) contains the deepest scales
    !               - ...
    !               - ensembleStateVector(1               ) contains the shallowest scales
    !
    !           Mode Select (e.g. for calcStatsGlb_mod)
    !
    !             - --- Ensemble Data at the Start  ---
    !
    !               - ensembleStateVector(1) contains all the vertical scales
    !
    !             - --- Ensemble Data at the End    ---
    !
    !               - ensembleStateVector(1) contains the selected scales
    !
    implicit none

    ! Arguments:
    type(struct_ens),           intent(inout) :: ensembleStateVector(:) ! Array of ensemble perturbations. Contains the full vertical perturbations in input and one or more vertical wavebands in output
    type(struct_ens),           intent(in)    :: ensembleStateVectorForMean ! Ensemble perturbations containing the desired ensemble mean for scaling (if needed)
    integer,                    intent(in)    :: nVertWaveBand ! Number of vertical wavebands
    integer,                    intent(in)    :: vertWaveBandPeaks(:) ! Eigenvectors corresponding to the peaks of each waveband
    real(8),                    intent(in)    :: vertModesLengthScale(2) ! Correlation lenghtscales used to compute the vertical correlation matrix for the eigendecomposition
    character(len=*),           intent(in)    :: decompositionMode ! 'Split' or 'Select'
    character(len=*),           intent(in)    :: decompositionType ! 'Covariances' or 'Correlations'
    integer, optional,          intent(in)    :: vertWaveBandIndexSelected_opt ! Use the select the approprate waveband when 'decompositionMode' = 'select'
    logical, optional,          intent(in)    :: writeResponseFunction_opt ! Option to write the filter response functions to text files
    logical, optional,          intent(in)    :: writeTransformInfo_opt ! Option to write the eigenvectors to text files
    character(len=*), optional, intent(in)    :: TGhandling_opt ! Option related to the handling of the 2D field TG
    logical, optional,          intent(in)    :: decompose3Dpressure_opt ! Decompose P_T/M if present
    
    ! Locals:
    type(struct_gsv), allocatable :: gridStateVector_oneMember(:)
    type(struct_gsv) :: gridStateVector_ensScaling
    type(struct_hco), pointer :: hco
    real(8), allocatable :: vertModesState4d(:,:,:,:)
    real(8), allocatable :: vertModesState4dFiltered(:,:,:,:)
    real(8), allocatable, target :: gridState4d(:,:,:,:)
    real(8), pointer     :: ptr4d_r8(:,:,:,:)
    real(8), allocatable :: responseFunction(:,:)
    real(8), allocatable :: bandSum(:,:)
    real(4), pointer     :: ptr4d_r4(:,:,:,:), ptr4d2_r4(:,:,:,:)
    character(len=4), pointer :: varNamesList(:)
    character(len=128) :: outfilename
    character(len=2)   :: wbnum
    character(len=4)   :: varNameForTransform
    character(len=64)  :: TGhandling
    integer :: vertWaveBandIndexSelected
    integer :: nMode, nModeMax, modeIndex, modeBeg, modeEnd, mTrunc
    integer :: myLonBeg, myLonEnd, myLatBeg, myLatEnd
    integer :: lonPerPE, latPerPE, lonPerPEmax, latPerPEmax
    integer :: numVar, varIndex, memberIndex
    integer :: numStep, stepIndex
    integer :: nLev, nLev_M, nLev_T
    integer :: levIndex,latIndex,lonIndex
    integer :: vertWaveBandIndex, vertWaveBandIndexStart, vertWaveBandIndexEnd
    integer :: vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection
    logical :: writeResponseFunction
    logical :: writeTransformInfo
    logical :: expanded2dfield
    logical :: decompose3dPressure
    type(struct_vms), save :: vModes
    logical,          save :: firstTime = .true.

    if ( mmpi_myid == 0 ) then
      write(*,*)
      write(*,*) 'Vertical scale decomposition of ensemble'
      write(*,*) '   number of WaveBands for filtering = ', nVertWaveBand
      write(*,*) '   WaveBand Peaks (total wavenumber)...'
      do vertWaveBandIndex = 1, nVertWaveBand
        write(*,*) vertWaveBandIndex, vertWaveBandPeaks(vertWaveBandIndex)
      end do
    end if

    call rti_tmg_start(190,'scd_vertical')
    
    !
    !- 1.  Setup some variables
    !
    call rti_tmg_start(191,'scd_vertical-setup')
    
    if (present(vertWaveBandIndexSelected_opt)) then
      vertWaveBandIndexSelected = vertWaveBandIndexSelected_opt
    else
      vertWaveBandIndexSelected = -1
    end if

    if (present(TGhandling_opt)) then
      TGhandling=TGhandling_opt
    else
      TGhandling='fullPertsInMediumScales'
    end if

    if (present(decompose3Dpressure_opt)) then
      decompose3Dpressure=decompose3Dpressure_opt
    else
      decompose3Dpressure=.false.
    end if
     
    if (trim(decompositionMode) == 'Split') then
      mTrunc = vertWaveBandPeaks(1)
      vertWaveBandIndexStart     = 2 ! Skip the shallowest scales
      vertWaveBandIndexEnd       = nVertWaveBand
      vertWaveBandIndexLoopStart = vertWaveBandIndexEnd ! Start with the deepest scales
      vertWaveBandIndexLoopEnd   = vertWaveBandIndexStart
      vertWaveBandIndexLoopDirection = -1
    else if (trim(decompositionMode) == 'Select') then
      if (vertWaveBandIndexSelected == -1) then
        call rti_abort('scd_vertical: vertWaveBandIndexSelected_opt must be provided in Select mode')
      else if (vertWaveBandIndexSelected == 1) then
        mTrunc = -1 ! no truncation needed to extract the shallowest scales
      else
        mTrunc = vertWaveBandPeaks(vertWaveBandIndexSelected-1)
      end if

      vertWaveBandIndexStart     = vertWaveBandIndexSelected
      vertWaveBandIndexEnd       = vertWaveBandIndexSelected
      vertWaveBandIndexLoopStart = vertWaveBandIndexStart
      vertWaveBandIndexLoopEnd   = vertWaveBandIndexEnd
      vertWaveBandIndexLoopDirection = 1
    else
      write(*,*)
      write(*,*) 'decomposition mode = ', trim(decompositionMode)
      call rti_abort('scd_vertical: unknown decomposition mode')
    end if

    if (trim(decompositionType) /= 'Covariances' .and. trim(decompositionType) /= 'Correlations') then
      write(*,*)
      write(*,*) 'decomposition type = ', trim(decompositionType)
      call rti_abort('scd_vertical: unknown decomposition type')
    end if

    nLev_M = ens_getNumLev(ensembleStateVector(1),'MM')
    nLev_T = ens_getNumLev(ensembleStateVector(1),'TH')
    nModeMax=max(nLev_M,nLev_T)

    numStep = ens_getNumStep(ensembleStateVector(1))

    hco => ens_getHco(ensembleStateVector(1))
    call mmpi_setup_latbands(hco%nj, latPerPE, latPerPEmax, myLatBeg, myLatEnd)
    call mmpi_setup_lonbands(hco%ni, lonPerPE, lonPerPEmax, myLonBeg, myLonEnd)

    !- Pre-compute the response function
    if (present(writeResponseFunction_opt)) then
      writeResponseFunction = writeResponseFunction_opt
    else
      writeResponseFunction = .false.
    end if
    if (present(writeTransformInfo_opt)) then
      writeTransformInfo = writeTransformInfo_opt
    else
      writeTransformInfo = .false.
    end if

    allocate(responseFunction(nModeMax,vertWaveBandIndexStart:vertWaveBandIndexEnd))

    do vertWaveBandIndex = vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection

      if (writeResponseFunction .and. mmpi_myid == 0) then
        write(wbnum,'(I2.2)') vertWaveBandIndex
        outfilename = "./vertResponseFunction_"//wbnum//".txt"
        open (unit=99,file=outfilename,action="write",status="new")
      end if

      do modeIndex = 1, nModeMax
        responseFunction(modeIndex,vertWaveBandIndex) = &
             scd_filterResponseFunction(dble(modeIndex), vertWaveBandIndex, &
                                        vertWaveBandPeaks, nVertWaveBand)
        if (mmpi_myid == 0) then
          write(* ,'(I4,2X,F5.3)') modeIndex, responseFunction(modeIndex,vertWaveBandIndex)
          if (writeResponseFunction) then
            write(99,'(I4,2X,F5.3)') modeIndex, responseFunction(modeIndex,vertWaveBandIndex)
          end if
        end if
      end do

      if (writeResponseFunction .and. mmpi_myid == 0) then
        close(unit=99)
      end if

    end do

    !
    !- 2. Setup transform
    !
    if (firstTime) then
      call vms_computeModesFromFunction(ens_getVco(ensembleStateVector(1)),               & ! IN
                                        vertModesLengthScale(1), vertModesLengthScale(2), & ! IN
                                        vModes)                                             ! OUT
      if (writeTransformInfo) then
        call vms_writeModes(vModes)
      end if
      firstTime = .false.
    end if
    
    !
    !- 3.  Vertical scale decomposition
    !
    nullify(varNamesList)
    call ens_varNamesList(varNamesList,ensembleStateVector(1))
    numVar = size(varNamesList)

    if (trim(decompositionMode) == 'Split') then
      allocate(gridStateVector_oneMember(nVertWaveBand))
      do vertWaveBandIndex = 1, nVertWaveBand
        call gsv_allocate(gridStateVector_oneMember(vertWaveBandIndex), numStep,                  &
                          ens_getHco(ensembleStateVector(1)), ens_getVco(ensembleStateVector(1)), &
                          varNames_opt=varNamesList, datestamp_opt=tim_getDatestamp(),            &
                          mpi_local_opt=.true., mpi_distribution_opt='Tiles', dataKind_opt=8)
      end do
    else ! Select
      allocate(gridStateVector_oneMember(1))
      call gsv_allocate(gridStateVector_oneMember(1), numStep,                                  &
                        ens_getHco(ensembleStateVector(1)), ens_getVco(ensembleStateVector(1)), &
                        varNames_opt=varNamesList, datestamp_opt=tim_getDatestamp(),            &
                        mpi_local_opt=.true., mpi_distribution_opt='Tiles', dataKind_opt=8)
    end if

    if ( (trim(decompositionType) == 'Covariances' .and. (ens_varExist(ensembleStateVector(1),'P_M') .or. ens_varExist(ensembleStateVector(1),'P_T'))) .or. &
          trim(decompositionType) == 'Correlations') then
      call gsv_allocate(gridStateVector_ensScaling, numStep,                                    &
                        ens_getHco(ensembleStateVector(1)), ens_getVco(ensembleStateVector(1)), &
                        varNames_opt=varNamesList, datestamp_opt=tim_getDatestamp(),            &
                        mpi_local_opt=.true., mpi_distribution_opt='Tiles', dataKind_opt=8)
      if (trim(decompositionType) == 'Covariances') then
        call ens_copyEnsMean(ensembleStateVectorForMean, & ! IN
                             gridStateVector_ensScaling)   ! OUT
      else
        call ens_computeStdDev(ensembleStateVector(1), containsScaledPerts_opt=.true.)
        call ens_copyEnsStdDev(ensembleStateVector(1),    & ! IN
                               gridStateVector_ensScaling)  ! OUT
      end if
    end if

    call rti_tmg_stop(191) !  scd_vertical-setup
    
    call rti_tmg_start(192,'scd_vertical-scaleDecompLoop')
    
    do memberIndex = 1, ens_getNumMembers(ensembleStateVector(1))

      call rti_tmg_start(193,'scd_vertical-scaleDecompLoop-copyMember')
      call ens_copyMember(ensembleStateVector(1), gridStateVector_oneMember(1), memberIndex) ! extract all the vertical scales
      call rti_tmg_stop(193)
      
      do varIndex = 1, numVar
       
        varNameForTransform = varNamesList(varIndex)

        if ( (varNameForTransform == 'P_T' .or. varNameForTransform == 'P_M') .and. &
             .not. decompose3dPressure) then
          cycle
        end if
        
        if (memberIndex == 1) write(*,*) 'JFC varname for transform', 1, varNameForTransform
        
        expanded2dfield = .false.
        nullify(ptr4d_r8)
        if (vnl_varLevelFromVarName(trim(varNamesList(varIndex))).eq.'MM' .or. &
            vnl_varLevelFromVarName(trim(varNamesList(varIndex))).eq.'TH') then
          if (vnl_varLevelFromVarName(trim(varNamesList(varIndex))).eq.'MM') then
            nLev  = nLev_M
          else
            nLev  = nLev_T
          end if
          call rti_tmg_start(194,'scd_vertical-scaleDecompLoop-extract3d')
          call extract3d(gridStateVector_oneMember(1), gridState4d, nLev, &
                         trim(varNamesList(varIndex)))
          call rti_tmg_stop(194)
          ptr4d_r8 => gridState4d
          if (isScalingNeeded(decompositionType,varNameForTransform)) then
            call rti_tmg_start(195,'scd_vertical-scaleDecompLoop-scaling')
            call ensPertScaling(ptr4d_r8, gridStateVector_ensScaling, varNameForTransform, 'scale')
            call rti_tmg_stop(195)
          end if
        else
          if (trim(varNamesList(varIndex)) == 'TG') then
            if (trim(TGhandling) == 'expandWithTT') then
              if (allocated(gridState4d)) deallocate(gridState4d)
              varNameForTransform = 'TT'
              if (.not. ens_varExist(ensembleStateVector(1),varNameForTransform)) then
                call rti_abort('scd_vertical: TT not available to expand TG')
              end if
            else
              cycle ! varIndex
            end if
          else if (trim(varNamesList(varIndex)) == 'P0') then
            if (allocated(gridState4d)) deallocate(gridState4d)
            varNameForTransform = 'P_T'
            if (.not. ens_varExist(ensembleStateVector(1),varNameForTransform)) then
              call rti_abort('scd_vertical: P_T not available to expand P0')
            end if
          else
            write(*,*)
            write(*,*) 'varname  = ', trim(varNamesList(varIndex))
            write(*,*) 'varlevel = ', vnl_varLevelFromVarName(trim(varNamesList(varIndex)))
            call rti_abort('scd_vertical: variable not handle yet')
          end if
          call rti_tmg_start(196,'scd_vertical-scaleDecompLoop-expand2dto3d')
          if (memberIndex == 1) write(*,*) 'JFC before expand2dto3d', varNameForTransform
          call expand2dto3d(gridStateVector_oneMember(1), gridState4d, nLev, &
                            varNamesList(varIndex), varNameForTransform,     &
                            gridStateVector_ensScaling, decompositionType)
          call rti_tmg_stop(196)
          expanded2dfield = .true.
          ptr4d_r8 => gridState4d
        end if
        nMode = nLev

        if (allocated(vertModesState4d)) deallocate(vertModesState4d)
        allocate(vertModesState4d(myLonBeg:myLonEnd,myLatBeg:myLatEnd,nMode,numStep))

        !- GridPoint space -> Vertical modes space
        call rti_tmg_start(197,'scd_vertical-scaleDecompLoop-GridPointToVertModes')
        do stepIndex = 1, numStep ! Loop on ensemble time bin
          call vms_transform(vModes, vertModesState4d(:,:,:,stepIndex),         &
                             ptr4d_r8(:,:,:,stepIndex), 'GridPointToVertModes', &
                             myLonBeg, myLonEnd, myLatBeg, myLatEnd, nLev,      &
                             varNameForTransform, modeEnd_opt=mTrunc)
        end do
        call rti_tmg_stop(197)

        !- Filtering
        if (allocated(vertModesState4dFiltered)) deallocate(vertModesState4dFiltered)
        allocate(vertModesState4dFiltered(myLonBeg:myLonEnd,myLatBeg:myLatEnd,nMode,numStep))

        do vertWaveBandIndex = vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection

          if (trim(decompositionMode) == 'Split' .and. .not. expanded2dfield) then
            ! For expanded 2d fields, no need to reset ptr4d_r8 since the insertion of the scale decomposition
            ! in gridStateVector_oneMember will be made later in the call of extract2dFrom3d
            nullify(ptr4d_r8)
            call gsv_getField(gridStateVector_oneMember(vertWaveBandIndex),ptr4d_r8,varName_opt=varNamesList(varIndex))
          end if

          ! Select only the modes needed to make the transform faster
          if (vertWaveBandIndex == nVertWaveBand ) then
            modeBeg = 1
            modeEnd = vertWaveBandPeaks(vertWaveBandIndex-1)
          else if ( vertWaveBandIndex /= 1 ) then
            modeBeg = vertWaveBandPeaks(vertWaveBandIndex+1)
            modeEnd = vertWaveBandPeaks(vertWaveBandIndex-1)
          else
            modeBeg = vertWaveBandPeaks(vertWaveBandIndex+1)
            modeEnd = nMode
          end if

          do stepIndex = 1, numStep ! Loop on ensemble time bin

            call rti_tmg_start(198,'scd_vertical-scaleDecompLoop-filtering')
            !$OMP PARALLEL DO PRIVATE (modeIndex,latIndex,lonIndex)
            do modeIndex = modeBeg, modeEnd
              do latIndex = myLatBeg, myLatEnd
                do lonIndex = myLonBeg, myLonEnd
                  vertModesState4dFiltered(lonIndex,latIndex,modeIndex,stepIndex) =   &
                       responseFunction(modeIndex,vertWaveBandIndex) *        &
                       vertModesState4d(lonIndex,latIndex,modeIndex,stepIndex)
                end do
              end do
            end do
            !$OMP END PARALLEL DO
            call rti_tmg_stop(198)
            
            !- Vertical modes space -> GridPoint space
            call rti_tmg_start(199,'scd_vertical-scaleDecompLoop-VertModesToGridPoint')
            call vms_transform(vModes, vertModesState4dFiltered(:,:,:,stepIndex), &
                               ptr4d_r8(:,:,:,stepIndex), 'VertModesToGridPoint', &
                               myLonBeg, myLonEnd, myLatBeg, myLatEnd, nLev,      &
                               varNameForTransform, modeBeg_opt=modeBeg,          &
                               modeEnd_opt=modeEnd)
            call rti_tmg_stop(199)
            
          end do ! stepIndex

          if (expanded2dfield) then
            call rti_tmg_start(196,'scd_vertical-scaleDecompLoop-expand2dto3d')
            if (memberIndex == 1) write(*,*) 'JFC before extract2dFrom3d', varNameForTransform
            if (trim(decompositionMode) == 'Split') then
              call extract2dFrom3d(gridStateVector_oneMember(vertWaveBandIndex), ptr4d_r8, nLev, &
                                   varNamesList(varIndex), gridStateVector_ensScaling, decompositionType)
            else
              call extract2dFrom3d(gridStateVector_oneMember(1), ptr4d_r8, nLev, &
                                   varNamesList(varIndex), gridStateVector_ensScaling, decompositionType)
            end if
            call rti_tmg_stop(196)
          else if (isScalingNeeded(decompositionType,varNameForTransform)) then
            call rti_tmg_start(195,'scd_vertical-scaleDecompLoop-scaling')
            call ensPertScaling(ptr4d_r8, gridStateVector_ensScaling, varNameForTransform, 'unscale')
            call rti_tmg_stop(195)
          end if

        end do ! vertWaveBandIndex
      end do ! variables

      if (ens_varExist(ensembleStateVector(1),'TG') .and. trim(TGhandling) /= 'expandWithTT') then
        call adhocTGdecomposition(gridStateVector_oneMember, decompositionMode, TGhandling, &
                                  vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, &
                                  vertWaveBandIndexLoopDirection, nVertWaveBand)
      end if

      call rti_tmg_start(193,'scd_vertical-scaleDecompLoop-copyMember')
      if (trim(decompositionMode) == 'Split') then
        do vertWaveBandIndex = vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection
          call ens_insertMember(ensembleStateVector(vertWaveBandIndex),                  &
                                gridStateVector_oneMember(vertWaveBandIndex), memberIndex)
        end do
      else ! Select
        call ens_insertMember(ensembleStateVector(1), gridStateVector_oneMember(1), memberIndex)
      end if
      call rti_tmg_stop(193)

    end do ! memberIndex

    call rti_tmg_stop(192) ! scd_vertical-scaleDecompLoop
    
    deallocate(vertModesState4dFiltered)
    deallocate(vertModesState4d)
    if (trim(decompositionMode) == 'Split') then
      do vertWaveBandIndex = 1, nVertWaveBand
        call gsv_deallocate(gridStateVector_oneMember(vertWaveBandIndex))
      end do
    else
      call gsv_deallocate(gridStateVector_oneMember(1))
    end if
    if (ens_varExist(ensembleStateVector(1),'P_M') .or. ens_varExist(ensembleStateVector(1),'P_T')) then
      call gsv_deallocate(gridStateVector_ensScaling)
    end if
    deallocate(responseFunction)

    !
    !- 3.  In split mode, isolate the shallowest scales in vertWaveBandIndex = 1 by difference in grid point space
    !
    
    if (trim(decompositionMode) == 'Split') then
      
      call rti_tmg_start(200,'scd_vertical-smallScaleIsolation')

      if (nVertWaveBand == 2) then

        do levIndex = 1, ens_getNumVarLev(ensembleStateVector(1))
          ptr4d_r4  => ens_getOneLev_r4(ensembleStateVector(1),levIndex) ! full scale
          ptr4d2_r4 => ens_getOneLev_r4(ensembleStateVector(2),levIndex) ! deep scale
          !$OMP PARALLEL DO PRIVATE (memberIndex,stepIndex,lonIndex,latIndex)
          do latIndex = myLatBeg, myLatEnd
            do lonIndex = myLonBeg, myLonEnd
              do stepIndex = 1, ens_getNumStep(ensembleStateVector(1))                
                do memberIndex = 1, ens_getNumMembers(ensembleStateVector(1))
                  ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) - ptr4d2_r4(memberIndex,stepIndex,lonIndex,latIndex)
                end do
              end do
            end do
          end do
          !$OMP END PARALLEL DO
        end do
        
      else

        allocate(bandSum(ens_getNumMembers(ensembleStateVector(1)),ens_getNumStep(ensembleStateVector(1))))
        do levIndex = 1, ens_getNumVarLev(ensembleStateVector(1))
          ptr4d_r4  => ens_getOneLev_r4(ensembleStateVector(1),levIndex) ! full scale
          !$OMP PARALLEL DO PRIVATE (memberIndex,stepIndex,lonIndex,latIndex,vertWaveBandIndex,bandSum,ptr4d2_r4)
          do latIndex = myLatBeg, myLatEnd
            do lonIndex = myLonBeg, myLonEnd
              bandSum(:,:) = 0.d0
              do vertWaveBandIndex = 2, nVertWaveBand
                ptr4d2_r4 => ens_getOneLev_r4(ensembleStateVector(vertWaveBandIndex),levIndex) ! other scale
                do stepIndex = 1, ens_getNumStep(ensembleStateVector(1))
                  do memberIndex = 1, ens_getNumMembers(ensembleStateVector(1))
                    bandSum(memberIndex,stepIndex) = bandSum(memberIndex,stepIndex) + real(ptr4d2_r4(memberIndex,stepIndex,lonIndex,latIndex),8)
                  end do
                end do
              end do
              do stepIndex = 1, ens_getNumStep(ensembleStateVector(1))
                do memberIndex = 1, ens_getNumMembers(ensembleStateVector(1))
                  ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = real(real(ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex),8) - bandSum(memberIndex,stepIndex),4)
                end do
              end do
            end do
          end do
          !$OMP END PARALLEL DO
        end do
        deallocate(bandSum)

      end if
        
      call rti_tmg_stop(200)
      
    end if

    call rti_tmg_stop(190) ! scd_vertical
    
  end subroutine scd_vertical

  !--------------------------------------------------------------------------
  ! scd_filterResponseFunction
  !--------------------------------------------------------------------------
  function scd_filterResponseFunction(totalWaveNumber, waveBandIndex, waveBandPeaks, &
                                      nWaveBand) result(ResponseFunction)
    !
    ! :Purpose: Compute the filter response function for a given total wavenumber
    !           and a given waveband
    !
    implicit none

    ! Arguments:
    real(8), intent(in) :: totalWaveNumber ! Total wavenumber
    integer, intent(in) :: waveBandIndex ! Waveband wanted
    integer, intent(in) :: nWaveBand ! Number of horizontal wavebands
    integer, intent(in) :: waveBandPeaks(:) ! Total wavenumbers corresponding to peaks of each waveband
    ! Result:
    real(8) :: ResponseFunction ! Response function value

    ! Locals:
    real(8) :: linearResponse, lowerLimit, center, upperLimit
    real(8), parameter :: pi = 2.d0*asin(1.d0)

    if (waveBandIndex == nWaveBand ) then
       ! This waveband contains the largest scales.
       !
       ! The response function is 1 total wave number <= waveBandPeaks(nWaveBand)
       ! and decreases to 0 at waveBandPeaks(nWaveBand-1)
       !
       !                    response=1 |---
       !                               |   \
       !                               |    \
       !                    response=0 |------------
       !       waveBandPeaks(nWaveBand) <-|  |-> waveBandPeaks(nWaveBand-1)
       !
       lowerlimit = real(waveBandPeaks(waveBandIndex  ),8)
       upperlimit = real(waveBandPeaks(waveBandIndex-1),8)

       if ( totalWaveNumber < lowerlimit ) then
          ResponseFunction = 1.d0
       else if ( totalWaveNumber <= upperlimit ) then
          linearResponse = (upperlimit-totalWaveNumber) / (upperlimit-lowerlimit)
          ResponseFunction = sin( (pi/2.d0) * linearResponse)**2
       else
          ResponseFunction = 0.d0
       end if

    else if ( waveBandIndex /= 1 ) then
       ! This waveband contains intermediate scales (i.e., not the largest or the smallest).
       !
       ! The response function is 1 (only) for the total wave number = waveBandPeaks(waveBandIndex)
       ! and decreases to 0 at both waveBandPeaks(waveBandIndex+1) and waveBandPeaks(waveBandIndex-1)
       !
       !                    response=1 |      -
       !                               |     / \
       !                               |    /   \
       !                    response=0 |------------
       !  waveBandPeaks(waveBandIndex+1) <-|     |-> waveBandPeaks(waveBandIndex-1)
       !                                      |-> waveBandPeaks(waveBandIndex)
       !
       center     = real(waveBandPeaks(waveBandIndex  ),8)
       upperlimit = real(waveBandPeaks(waveBandIndex-1),8)
       lowerlimit = real(waveBandPeaks(waveBandIndex+1),8)

       if (      totalWaveNumber >  lowerlimit .and. &
                 totalWaveNumber <= center     ) then
          linearResponse = (totalWaveNumber-lowerlimit) / (center-lowerlimit)
          ResponseFunction = sin( (pi/2.d0) * linearResponse)**2
       else if ( totalWaveNumber >  center      .and. &
                 totalWaveNumber <  upperlimit  ) then
          linearResponse = (upperlimit-totalWaveNumber) / (upperlimit-center)
          ResponseFunction = sin( (pi/2.d0) * linearResponse)**2
       else
          ResponseFunction = 0.d0
       end if

    else
       !
       ! This waveband contains the smallest scales.
       !
       ! The response function is 1 total wave number >= waveBandPeaks(nWaveBand)
       ! and decreases to 0 at waveBandPeaks(nWaveBand-1)
       !
       !                    response=1 |    ---
       !                               |   /
       !                               |  /
       !                    response=0 |------------
       !waveBandPeaks(waveBandIndex+1) <-|  |-> waveBandPeaks(1)
       !
       upperlimit = real(waveBandPeaks(waveBandIndex  ),8)
       lowerlimit = real(waveBandPeaks(waveBandIndex+1),8)

       if      ( totalWaveNumber > upperlimit ) then
          ResponseFunction = 1.d0
       else if ( totalWaveNumber > lowerlimit ) then
          linearResponse = (totalWaveNumber-lowerlimit) / (upperlimit-lowerlimit)
          ResponseFunction = sin( (pi/2.d0) * linearResponse)**2
       else
          ResponseFunction = 0.d0
       end if

    end if

  end function scd_filterResponseFunction

  !--------------------------------------------------------------------------
  ! isScalingNeeded
  !--------------------------------------------------------------------------
  function isScalingNeeded(decompositionType, varName) result(scalingNeeded)
    !
    ! :Purpose: Determine if scaling is needed based
    !           on the decomposition type and the variable name
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in)  :: decompositionType ! Covariances or Correlations
    character(len=*), intent(in)  :: varName           ! Variable name

    ! Result:
    logical :: scalingNeeded ! Needed or not

    if ( (trim(decompositionType) == 'Covariances' .and. &
         (trim(varName) == 'P_M' .or. trim(varName) == 'P_T' .or. trim(varName) == 'P0')) .or. &
         trim(decompositionType) == 'Correlations') then
      scalingNeeded = .true.
    else
      scalingNeeded = .false.
    end if

  end function isScalingNeeded

  !--------------------------------------------------------------------------
  ! ensPertScaling
  !--------------------------------------------------------------------------
  subroutine ensPertScaling(pert_ptr4d_r8,statevector_ensScaling, varName, mode)
    !
    ! :Purpose: scale or unscale perturbations using the ensemble mean or StdDev values
    !
    implicit none

    ! Arguments:
    real(8), pointer, intent(inout) :: pert_ptr4d_r8(:,:,:,:) ! ensemble perturbations
    type(struct_gsv), intent(in)    :: statevector_ensScaling ! statevector with ensemble mean or StdDev
    character(len=*), intent(in)    :: varName                ! variable name
    character(len=*), intent(in)    :: mode                   ! scale or unscale

    ! Locals:
    real(8), pointer :: norm_ptr4d_r8(:,:,:,:)
    real(8) :: factor
    integer :: stepIndex, levIndex, lonIndex, latIndex, nLev

    if (mode /= 'scale' .and. mode /= 'unscale') then
      write(*,*)
      write(*,*) 'ensPertScaling: mode selected = ', mode
      call rti_abort('ensPertScaling: mode can on be "scale" or "unscale"')
    end if

    call gsv_getField(statevector_ensScaling,norm_ptr4d_r8,varName_opt=varName)

    nLev = gsv_getNumLevFromVarName(statevector_ensScaling, varName)

    !$OMP PARALLEL DO PRIVATE (stepIndex,levIndex,latIndex,lonIndex,factor)
    do stepIndex = 1, statevector_ensScaling%numStep
      do levIndex = 1, nLev
        do latIndex = statevector_ensScaling%myLatBeg, stateVector_ensScaling%myLatEnd
          do lonIndex = statevector_ensScaling%myLonBeg, statevector_ensScaling%myLonEnd

            if (mode == 'scale') then
              if (norm_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex) > 0.0d0) then
                factor = 1.d0 / norm_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex)
              else
                factor = 0.d0
              end if
            else
              factor = norm_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex)
            end if

            pert_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex) = pert_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex) * &
                                                                  factor

          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine ensPertScaling

  !--------------------------------------------------------------------------
  ! extract3d
  !--------------------------------------------------------------------------
  subroutine extract3d(statevector, gridState4d, nLev, varName3d)
    !
    ! :Purpose: ExtractvarName3d and insert the results in gridState4d
    !
    implicit none

    ! Arguments:
    type(struct_gsv)    , intent(in)  :: statevector ! Gridded state containing full state of member
    real(8), allocatable, intent(out) :: gridState4d(:,:,:,:) ! Combined varName2d+varName3d gridded state
    integer             , intent(out) :: nLev ! Number of vertical levels for the 3D field
    character(len=*)    , intent(in)  :: varName3d ! Variable name of the 3d field

    ! Locals:
    real(8), pointer     :: var3d_ptr4d_r8(:,:,:,:)
    integer :: stepIndex, levIndex, lonIndex, latIndex

    call gsv_getField(stateVector,var3d_ptr4d_r8,varName_opt=varName3d)

    nLev = gsv_getNumLevFromVarName(stateVector,varName3d)

    if (allocated(gridState4d)) deallocate(gridState4d)

    allocate(gridState4d(statevector%myLonBeg:statevector%myLonEnd,statevector%myLatBeg:statevector%myLatEnd,nLev,statevector%numStep))

    !$OMP PARALLEL DO PRIVATE (stepIndex,levIndex,latIndex,lonIndex)
    do stepIndex = 1, statevector%numStep
      do levIndex = 1, nLev
        do latIndex = statevector%myLatBeg, statevector%myLatEnd
          do lonIndex = statevector%myLonBeg, statevector%myLonEnd
            gridState4d(lonIndex,latIndex,levIndex,stepIndex) = var3d_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine extract3d

  !--------------------------------------------------------------------------
  ! expand2dTo3d
  !--------------------------------------------------------------------------
  subroutine expand2dTo3d(statevector, gridState4d, nLev, varName2d, varName3d, &
                          statevector_ensScaling, decompositionType)
    !
    ! :Purpose: Combine varName2d and varName3d to create a new 3D field with varName2d
    !           at the lower boundary
    !
    implicit none

    ! Arguments:
    type(struct_gsv)    , intent(in)    :: statevector ! Gridded state: full state of an ensemble member
    real(8), allocatable, intent(inout) :: gridState4d(:,:,:,:) ! Combined varName2d and varName3d state
    integer             , intent(out)   :: nLev ! Number of vertical levels for the 3D field
    character(len=*)    , intent(in)    :: varName2d ! Variable name of the 2d field
    character(len=*)    , intent(in)    :: varName3d ! Variable name of the 3d field
    type(struct_gsv)    , intent(in)    :: statevector_ensScaling ! State vector containing data for scaling/normalization
    character(len=*)    , intent(in)    :: decompositionType ! Covariances or Correlations

    ! Locals:
    real(8), pointer :: var2d_ptr4d_r8(:,:,:,:)
    real(8), pointer :: var3d_ptr4d_r8(:,:,:,:)
    real(8), pointer :: norm_var2d_ptr4d_r8(:,:,:,:)
    real(8), pointer :: norm_var3d_ptr4d_r8(:,:,:,:)
    real(8) :: factor
    integer :: stepIndex, levIndex, lonIndex, latIndex
    logical :: scalingNeeded

    scalingNeeded = isScalingNeeded(decompositionType,varName3d)

    call gsv_getField(stateVector,var2d_ptr4d_r8,varName_opt=varName2d)
    call gsv_getField(stateVector,var3d_ptr4d_r8,varName_opt=varName3d)

    if (scalingNeeded) then
      call gsv_getField(stateVector_ensScaling,norm_var2d_ptr4d_r8,varName_opt=varName2d)
      call gsv_getField(stateVector_ensScaling,norm_var3d_ptr4d_r8,varName_opt=varName3d)
    end if

    nLev = gsv_getNumLevFromVarName(stateVector,varName3d)

    if (allocated(gridState4d)) deallocate(gridState4d)
    allocate(gridState4d(statevector%myLonBeg:statevector%myLonEnd,statevector%myLatBeg:statevector%myLatEnd,nLev,statevector%numStep))

    !$OMP PARALLEL DO PRIVATE (stepIndex,levIndex,latIndex,lonIndex,factor)
    do stepIndex = 1, statevector%numStep
      do levIndex = 1, nLev
        do latIndex = statevector%myLatBeg, statevector%myLatEnd
          do lonIndex = statevector%myLonBeg, statevector%myLonEnd
            if (levIndex == nLev) then
              if (scalingNeeded) then
                if (norm_var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex) > 0.0d0) then
                  factor = 1.d0 / norm_var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex)
                else
                  factor = 0.d0
                end if
              else
                factor = 1.d0
              end if
              gridState4d(lonIndex,latIndex,levIndex,stepIndex) = var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex) * factor
            else
              if (scalingNeeded) then
                if (norm_var3d_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex) > 0.0d0) then
                  factor = 1.d0 / norm_var3d_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex)
                else
                  factor = 0.d0
                end if
              else
                factor = 1.d0
              end if
              gridState4d(lonIndex,latIndex,levIndex,stepIndex) = var3d_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex) * factor
            end if
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine expand2dTo3d

  !--------------------------------------------------------------------------
  ! extract2dFrom3d
  !--------------------------------------------------------------------------
  subroutine extract2dFrom3d(statevector, gridState4d, nLev, varName2d, &
                             statevector_ensScaling, decompositionType)
    !
    ! :Purpose: Copy the first level field from gridState4d into the input stateVector
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector ! Gridded state vector contaning a vertical scale decomposed ensemble member
    integer,          intent(in)    :: nLev ! Number of vertical levels for the 3D temperature field
    real(8),          intent(in)    :: gridState4d(statevector%myLonBeg:statevector%myLonEnd,statevector%myLatBeg:statevector%myLatEnd,nLev,statevector%numStep) ! Combined 2d+3d state after vertical scale decomposition
    character(len=*), intent(in)    :: varName2d ! Variable name of the 2d field
    type(struct_gsv), intent(in)    :: statevector_ensScaling ! Gridded state vector contaning data for scaling/normalization
    character(len=*), intent(in)    :: decompositionType      ! Covariances or Correlations

    ! Locals:
    real(8), pointer :: var2d_ptr4d_r8(:,:,:,:)
    real(8), pointer :: norm_var2d_ptr4d_r8(:,:,:,:)
    real(8) :: factor
    integer :: stepIndex, lonIndex, latIndex
    logical :: scalingNeeded

    scalingNeeded = isScalingNeeded(decompositionType,varName2d)

    call gsv_getField(stateVector,var2d_ptr4d_r8,varName_opt=varName2d)

    if (scalingNeeded) then
      call gsv_getField(stateVector_ensScaling,norm_var2d_ptr4d_r8,varName_opt=varName2d)
    end if

    !$OMP PARALLEL DO PRIVATE (stepIndex,latIndex,lonIndex,factor)
    do stepIndex = 1, stateVector%numStep
      do latIndex = stateVector%myLatBeg, stateVector%myLatEnd
        do lonIndex = stateVector%myLonBeg, stateVector%myLonEnd
          if (scalingNeeded) then
            if (norm_var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex) > 0.0d0) then
              factor = norm_var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex)
            else
              factor = 0.d0
            end if
          else
            factor = 1.d0
          end if
          var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex) = gridState4d(lonIndex,latIndex,nLev,stepIndex) * factor
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine extract2dFrom3d

  !--------------------------------------------------------------------------
  ! adhocTGdecomposition
  !--------------------------------------------------------------------------
  subroutine adhocTGdecomposition(statevector, decompositionMode, TGhandling, &
                                  vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, &
                                  vertWaveBandIndexLoopDirection, nVertWaveBand)
    !
    ! :Purpose: Decompose TG with an ad hoc (i.e. crude) procedure
    !
    implicit none

    ! Arguments:
    type(struct_gsv), intent(inout) :: statevector(:) ! Gridded state: full member in input, scale decomposed in output
    character(len=*), intent(in)    :: decompositionMode ! 'Split' or 'Select'
    character(len=*), intent(in)    :: TGhandling ! Chosen approach to decompose the 2D field TG
    integer,          intent(in)    :: vertWaveBandIndexLoopStart ! First vertical waveband to treat
    integer,          intent(in)    :: vertWaveBandIndexLoopEnd ! Last vertical waveband to treat
    integer,          intent(in)    :: vertWaveBandIndexLoopDirection ! Vertical wavebands treatment order
    integer,          intent(in)    :: nVertWaveBand ! Number of vertical wavebands

    ! Locals:
    real(8), pointer :: TGfullPtr4d_r8(:,:,:,:)
    real(8), pointer :: TGdecompPtr4d_r8(:,:,:,:)
    real(8) :: factor
    integer :: vertWaveBandIndex, fullPertsInThisWaveBandIndex

    nullify(TGfullPtr4d_r8)
    call gsv_getField(stateVector(1),TGfullPtr4d_r8,varName_opt='TG')

    select case (trim(TGhandling))
    case ('fullPertsInShallowScales')
      fullPertsInThisWaveBandIndex = 1
    case ('fullPertsInMediumScales')
      fullPertsInThisWaveBandIndex = nint(real(nVertWaveBand,8) / 2.d0)
    case ('splitEvenly')
      factor = 1.d0 / real(nVertWaveBand,8)
    case default
      write(*,*)
      write(*,*) 'Error:  Unknown TGhandling ', trim(TGhandling)
      call rti_abort('scaleDecomposition : adhocTGdecomposition')
    end select

    if (trim(decompositionMode) == 'Split') then
      do vertWaveBandIndex = vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection
        nullify(TGdecompPtr4d_r8)
        call gsv_getField(stateVector(vertWaveBandIndex),TGdecompPtr4d_r8,varName_opt='TG')
        if (trim(TGhandling) == 'splitEvenly') then
          TGdecompPtr4d_r8(:,:,:,:) = TGfullPtr4d_r8(:,:,:,:) * factor
        else
          if (vertWaveBandIndex == fullPertsInThisWaveBandIndex) then
            TGdecompPtr4d_r8(:,:,:,:) = TGfullPtr4d_r8(:,:,:,:)
          else
            TGdecompPtr4d_r8(:,:,:,:) = 0.d0
          end if
        end if
      end do
    else ! select
      if (trim(TGhandling) == 'splitEvenly') then
          TGfullPtr4d_r8(:,:,:,:) = TGfullPtr4d_r8(:,:,:,:) / factor
        else
          if (vertWaveBandIndexLoopStart == fullPertsInThisWaveBandIndex) then
            TGfullPtr4d_r8(:,:,:,:) = TGfullPtr4d_r8(:,:,:,:)
          else
            TGfullPtr4d_r8(:,:,:,:) = 0.d0
          end if
        end if
    end if

  end subroutine adhocTGdecomposition

end module scaleDecomposition_mod
