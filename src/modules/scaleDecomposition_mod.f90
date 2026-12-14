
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
    !           Implementation: the ensemble is treated one latitude at a time (instead
    !           of one member at a time). In ensembleStateVector, each level is stored
    !           as (member, step, lon, lat): one latitude is a contiguous block of data,
    !           while one member is scattered. For one latitude, the members play the
    !           role of the first horizontal dimension and the longitudes the role of
    !           the second one in vms_transform.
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
    logical, optional,          intent(in)    :: decompose3dPressure_opt ! Decompose P_T/M if present

    ! Locals:
    type(struct_gsv) :: gridStateVector_ensScaling
    type(struct_hco), pointer :: hco
    real(4), allocatable :: ensOneLat(:,:,:,:)                 ! (member,step,lon,varLev): all the variables for one latitude
    real(8), allocatable :: gridState4d(:,:,:,:)               ! (member,lon,lev,step): one variable for one latitude
    real(8), allocatable :: vertModesState4d(:,:,:,:)          ! (member,lon,mode,step)
    real(8), allocatable :: vertModesState4dFiltered(:,:,:,:)  ! (member,lon,mode,step)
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
    integer :: numVar, varIndex, memberIndex, nEns, numVarLev, varLevIndex
    integer :: numStep, stepIndex
    integer :: nLev, nLev_M, nLev_T
    integer :: levIndex, latIndex, lonIndex
    integer :: offset, offset3d, ensOutIndex
    integer :: vertWaveBandIndex, vertWaveBandIndexStart, vertWaveBandIndexEnd
    integer :: vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection
    logical :: writeResponseFunction
    logical :: writeTransformInfo
    logical :: expanded2dfield
    logical :: decompose3dPressure
    logical :: scalingAllocated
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

    if (ens_getDataKind(ensembleStateVector(1)) /= 4) then
      call rti_abort('scd_vertical: only implemented for real(4) ensembles')
    end if

    nLev_M = ens_getNumLev(ensembleStateVector(1),'MM')
    nLev_T = ens_getNumLev(ensembleStateVector(1),'TH')
    nModeMax=max(nLev_M,nLev_T)

    numStep   = ens_getNumStep(ensembleStateVector(1))
    nEns      = ens_getNumMembers(ensembleStateVector(1))
    numVarLev = ens_getNumVarLev(ensembleStateVector(1))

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

    ! Work arrays for one latitude. The level dimension is allocated with nModeMax
    ! and only the first nLev levels of the current variable are used.
    allocate(ensOneLat(nEns,numStep,myLonBeg:myLonEnd,numVarLev))
    allocate(gridState4d(nEns,myLonBeg:myLonEnd,nModeMax,numStep))
    allocate(vertModesState4d(nEns,myLonBeg:myLonEnd,nModeMax,numStep))
    allocate(vertModesState4dFiltered(nEns,myLonBeg:myLonEnd,nModeMax,numStep))

    scalingAllocated = .false.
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
      scalingAllocated = .true.
    end if

    do latIndex = myLatBeg, myLatEnd

      ! Extract all the vertical scales of all the members for this latitude. The
      ! decomposition reads only ensOneLat and writes only in ensembleStateVector:
      ! the order of the variables does not matter, even in Select mode.
      call copyOneLat(ensembleStateVector(1), ensOneLat, myLonBeg, latIndex)

      do varIndex = 1, numVar

        varNameForTransform = varNamesList(varIndex)
        offset = ens_getOffsetFromVarName(ensembleStateVector(1),varNamesList(varIndex))

        if ( (varNameForTransform == 'P_T' .or. varNameForTransform == 'P_M') .and. &
             .not. decompose3dPressure) then
          ! Not decomposed: all the perturbations stay in the shallowest scales
          if (trim(decompositionMode) == 'Split') then
            do vertWaveBandIndex = vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection
              do levIndex = 1, ens_getNumLev(ensembleStateVector(1),trim(vnl_varLevelFromVarName(varNameForTransform)))
                ptr4d_r4 => ens_getOneLev_r4(ensembleStateVector(vertWaveBandIndex),offset+levIndex)
                ptr4d_r4(:,:,:,latIndex) = 0.0
              end do
            end do
          end if
          cycle ! varIndex
        end if

        expanded2dfield = .false.
        if (vnl_varLevelFromVarName(trim(varNamesList(varIndex))).eq.'MM' .or. &
            vnl_varLevelFromVarName(trim(varNamesList(varIndex))).eq.'TH') then
          if (vnl_varLevelFromVarName(trim(varNamesList(varIndex))).eq.'MM') then
            nLev  = nLev_M
          else
            nLev  = nLev_T
          end if
          call extract3d(ensOneLat, gridState4d, myLonBeg, nLev, offset)
          if (isScalingNeeded(decompositionType,varNameForTransform)) then
            call ensPertScaling(gridState4d, gridStateVector_ensScaling, myLonBeg, latIndex, nLev, &
                                varNameForTransform, 'scale')
          end if
        else
          if (trim(varNamesList(varIndex)) == 'TG') then
            if (trim(TGhandling) == 'expandWithTT') then
              varNameForTransform = 'TT'
              if (.not. ens_varExist(ensembleStateVector(1),varNameForTransform)) then
                call rti_abort('scd_vertical: TT not available to expand TG')
              end if
            else
              cycle ! varIndex
            end if
          else if (trim(varNamesList(varIndex)) == 'P0') then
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
          nLev     = ens_getNumLev(ensembleStateVector(1),trim(vnl_varLevelFromVarName(varNameForTransform)))
          offset3d = ens_getOffsetFromVarName(ensembleStateVector(1),varNameForTransform)
          call expand2dto3d(ensOneLat, gridState4d, myLonBeg, latIndex, nLev, &
                            offset, offset3d, varNamesList(varIndex), varNameForTransform, &
                            gridStateVector_ensScaling, decompositionType)
          expanded2dfield = .true.
        end if
        nMode = nLev

        !- GridPoint space -> Vertical modes space
        !  (members in the first horizontal dimension, longitudes in the second one)
        do stepIndex = 1, numStep ! Loop on ensemble time bin
          call vms_transform(vModes, vertModesState4d(:,:,:,stepIndex),              &
                             gridState4d(:,:,:,stepIndex), 'GridPointToVertModes',   &
                             1, nEns, myLonBeg, myLonEnd, nLev,                      &
                             varNameForTransform, modeEnd_opt=mTrunc)
        end do

        !- Filtering
        do vertWaveBandIndex = vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection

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

            !$OMP PARALLEL DO PRIVATE (modeIndex,lonIndex,memberIndex)
            do modeIndex = modeBeg, modeEnd
              do lonIndex = myLonBeg, myLonEnd
                do memberIndex = 1, nEns
                  vertModesState4dFiltered(memberIndex,lonIndex,modeIndex,stepIndex) = &
                       responseFunction(modeIndex,vertWaveBandIndex) *                 &
                       vertModesState4d(memberIndex,lonIndex,modeIndex,stepIndex)
                end do
              end do
            end do
            !$OMP END PARALLEL DO

            !- Vertical modes space -> GridPoint space
            call vms_transform(vModes, vertModesState4dFiltered(:,:,:,stepIndex), &
                               gridState4d(:,:,:,stepIndex), 'VertModesToGridPoint', &
                               1, nEns, myLonBeg, myLonEnd, nLev,                 &
                               varNameForTransform, modeBeg_opt=modeBeg,          &
                               modeEnd_opt=modeEnd)

          end do ! stepIndex

          !- Insert the result in the ensemble of the waveband
          if (trim(decompositionMode) == 'Split') then
            ensOutIndex = vertWaveBandIndex
          else
            ensOutIndex = 1
          end if
          if (expanded2dfield) then
            call extract2dFrom3d(ensembleStateVector(ensOutIndex), gridState4d, myLonBeg, latIndex, nLev, &
                                 offset, varNamesList(varIndex), gridStateVector_ensScaling, decompositionType)
          else
            if (isScalingNeeded(decompositionType,varNameForTransform)) then
              call ensPertScaling(gridState4d, gridStateVector_ensScaling, myLonBeg, latIndex, nLev, &
                                  varNameForTransform, 'unscale')
            end if
            call insert3d(ensembleStateVector(ensOutIndex), gridState4d, myLonBeg, latIndex, nLev, offset)
          end if

        end do ! vertWaveBandIndex
      end do ! variables

      if (ens_varExist(ensembleStateVector(1),'TG') .and. trim(TGhandling) /= 'expandWithTT') then
        call adhocTGdecomposition(ensembleStateVector, ensOneLat, myLonBeg, latIndex,           &
                                  ens_getOffsetFromVarName(ensembleStateVector(1),'TG'),        &
                                  decompositionMode, TGhandling,                                &
                                  vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd,         &
                                  vertWaveBandIndexLoopDirection, nVertWaveBand)
      end if

    end do ! latIndex

    deallocate(vertModesState4dFiltered)
    deallocate(vertModesState4d)
    deallocate(gridState4d)
    deallocate(ensOneLat)
    if (scalingAllocated) call gsv_deallocate(gridStateVector_ensScaling)
    deallocate(responseFunction)
    deallocate(varNamesList)

    !
    !- 4.  In split mode, isolate the shallowest scales in vertWaveBandIndex = 1 by difference in grid point space
    !
    if (trim(decompositionMode) == 'Split') then

      if (nVertWaveBand == 2) then

        do varLevIndex = 1, numVarLev
          ptr4d_r4  => ens_getOneLev_r4(ensembleStateVector(1),varLevIndex) ! full scale
          ptr4d2_r4 => ens_getOneLev_r4(ensembleStateVector(2),varLevIndex) ! deep scale
          !$OMP PARALLEL DO PRIVATE (memberIndex,stepIndex,lonIndex,latIndex)
          do latIndex = myLatBeg, myLatEnd
            do lonIndex = myLonBeg, myLonEnd
              do stepIndex = 1, numStep
                do memberIndex = 1, nEns
                  ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) - &
                                                                      ptr4d2_r4(memberIndex,stepIndex,lonIndex,latIndex)
                end do
              end do
            end do
          end do
          !$OMP END PARALLEL DO
        end do

      else

        allocate(bandSum(nEns,numStep))
        do varLevIndex = 1, numVarLev
          ptr4d_r4  => ens_getOneLev_r4(ensembleStateVector(1),varLevIndex) ! full scale
          !$OMP PARALLEL DO PRIVATE (memberIndex,stepIndex,lonIndex,latIndex,vertWaveBandIndex,bandSum,ptr4d2_r4)
          do latIndex = myLatBeg, myLatEnd
            do lonIndex = myLonBeg, myLonEnd
              bandSum(:,:) = 0.d0
              do vertWaveBandIndex = 2, nVertWaveBand
                ptr4d2_r4 => ens_getOneLev_r4(ensembleStateVector(vertWaveBandIndex),varLevIndex) ! other scale
                do stepIndex = 1, numStep
                  do memberIndex = 1, nEns
                    bandSum(memberIndex,stepIndex) = bandSum(memberIndex,stepIndex) + &
                                                     real(ptr4d2_r4(memberIndex,stepIndex,lonIndex,latIndex),8)
                  end do
                end do
              end do
              do stepIndex = 1, numStep
                do memberIndex = 1, nEns
                  ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex) = &
                       real(real(ptr4d_r4(memberIndex,stepIndex,lonIndex,latIndex),8) - bandSum(memberIndex,stepIndex),4)
                end do
              end do
            end do
          end do
          !$OMP END PARALLEL DO
        end do
        deallocate(bandSum)

      end if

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
  ! copyOneLat
  !--------------------------------------------------------------------------
  subroutine copyOneLat(ens, ensOneLat, lonBeg, latIndex)
    !
    ! :Purpose: Copy all the members, time steps, longitudes and levels of one
    !           latitude of the ensemble. Since the ensemble is stored as
    !           (member, step, lon, lat) for each level, the data copied for each
    !           level is contiguous.
    !
    implicit none

    ! Arguments:
    integer,          intent(in)    :: lonBeg   ! First local longitude
    integer,          intent(in)    :: latIndex ! Latitude to copy
    type(struct_ens), intent(inout) :: ens      ! Ensemble
    real(4),          intent(out)   :: ensOneLat(:,:,lonBeg:,:) ! (member,step,lon,varLev)

    ! Locals:
    real(4), pointer :: ptr4d_r4(:,:,:,:)
    integer :: varLevIndex

    !$OMP PARALLEL DO PRIVATE (varLevIndex,ptr4d_r4)
    do varLevIndex = 1, size(ensOneLat,4)
      ptr4d_r4 => ens_getOneLev_r4(ens,varLevIndex)
      ensOneLat(:,:,:,varLevIndex) = ptr4d_r4(:,:,:,latIndex)
    end do
    !$OMP END PARALLEL DO

  end subroutine copyOneLat

  !--------------------------------------------------------------------------
  ! insert3d
  !--------------------------------------------------------------------------
  subroutine insert3d(ens, gridState4d, lonBeg, latIndex, nLev, offset)
    !
    ! :Purpose: Insert the nLev levels of gridState4d in a 3D variable of the
    !           ensemble, for one latitude
    !
    implicit none

    ! Arguments:
    integer,          intent(in)    :: lonBeg   ! First local longitude
    integer,          intent(in)    :: latIndex ! Latitude treated
    integer,          intent(in)    :: nLev     ! Number of levels of the variable
    integer,          intent(in)    :: offset   ! Offset of the variable in the ensemble levels
    type(struct_ens), intent(inout) :: ens      ! Ensemble
    real(8),          intent(in)    :: gridState4d(:,lonBeg:,:,:) ! (member,lon,lev,step)

    ! Locals:
    real(4), pointer :: ptr4d_r4(:,:,:,:)
    integer :: levIndex, stepIndex, lonIndex

    !$OMP PARALLEL DO PRIVATE (levIndex,stepIndex,lonIndex,ptr4d_r4)
    do levIndex = 1, nLev
      ptr4d_r4 => ens_getOneLev_r4(ens,offset+levIndex)
      do lonIndex = lbound(gridState4d,2), ubound(gridState4d,2)
        do stepIndex = 1, size(gridState4d,4)
          ptr4d_r4(:,stepIndex,lonIndex,latIndex) = real(gridState4d(:,lonIndex,levIndex,stepIndex),4)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine insert3d

  !--------------------------------------------------------------------------
  ! ensPertScaling
  !--------------------------------------------------------------------------
  subroutine ensPertScaling(gridState4d, statevector_ensScaling, lonBeg, latIndex, nLev, varName, mode)
    !
    ! :Purpose: scale or unscale perturbations using the ensemble mean or StdDev values
    !
    implicit none

    ! Arguments:
    integer,          intent(in)    :: lonBeg                 ! First local longitude
    integer,          intent(in)    :: latIndex               ! Latitude treated
    integer,          intent(in)    :: nLev                   ! Number of levels of the variable
    real(8),          intent(inout) :: gridState4d(:,lonBeg:,:,:) ! ensemble perturbations (member,lon,lev,step)
    type(struct_gsv), intent(in)    :: statevector_ensScaling ! statevector with ensemble mean or StdDev
    character(len=*), intent(in)    :: varName                ! variable name
    character(len=*), intent(in)    :: mode                   ! scale or unscale

    ! Locals:
    real(8), pointer :: norm_ptr4d_r8(:,:,:,:)
    real(8) :: factor
    integer :: stepIndex, levIndex, lonIndex

    if (mode /= 'scale' .and. mode /= 'unscale') then
      write(*,*)
      write(*,*) 'ensPertScaling: mode selected = ', mode
      call rti_abort('ensPertScaling: mode can on be "scale" or "unscale"')
    end if

    call gsv_getField(statevector_ensScaling,norm_ptr4d_r8,varName_opt=varName)

    !$OMP PARALLEL DO PRIVATE (stepIndex,levIndex,lonIndex,factor)
    do levIndex = 1, nLev
      do stepIndex = 1, size(gridState4d,4)
        do lonIndex = lbound(gridState4d,2), ubound(gridState4d,2)

          if (mode == 'scale') then
            if (norm_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex) > 0.0d0) then
              factor = 1.d0 / norm_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex)
            else
              factor = 0.d0
            end if
          else
            factor = norm_ptr4d_r8(lonIndex,latIndex,levIndex,stepIndex)
          end if

          gridState4d(:,lonIndex,levIndex,stepIndex) = gridState4d(:,lonIndex,levIndex,stepIndex) * factor

        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine ensPertScaling

  !--------------------------------------------------------------------------
  ! extract3d
  !--------------------------------------------------------------------------
  subroutine extract3d(ensOneLat, gridState4d, lonBeg, nLev, offset)
    !
    ! :Purpose: Extract a 3D variable from ensOneLat and insert the results in gridState4d
    !
    implicit none

    ! Arguments:
    integer, intent(in)  :: lonBeg ! First local longitude
    integer, intent(in)  :: nLev   ! Number of vertical levels for the 3D field
    integer, intent(in)  :: offset ! Offset of the variable in the ensemble levels
    real(4), intent(in)  :: ensOneLat(:,:,lonBeg:,:)   ! All variables for one latitude (member,step,lon,varLev)
    real(8), intent(out) :: gridState4d(:,lonBeg:,:,:) ! 3D field for one latitude (member,lon,lev,step)

    ! Locals:
    integer :: stepIndex, levIndex, lonIndex

    !$OMP PARALLEL DO PRIVATE (stepIndex,levIndex,lonIndex)
    do levIndex = 1, nLev
      do stepIndex = 1, size(gridState4d,4)
        do lonIndex = lbound(gridState4d,2), ubound(gridState4d,2)
          gridState4d(:,lonIndex,levIndex,stepIndex) = real(ensOneLat(:,stepIndex,lonIndex,offset+levIndex),8)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine extract3d

  !--------------------------------------------------------------------------
  ! expand2dTo3d
  !--------------------------------------------------------------------------
  subroutine expand2dTo3d(ensOneLat, gridState4d, lonBeg, latIndex, nLev, &
                          offset2d, offset3d, varName2d, varName3d,       &
                          statevector_ensScaling, decompositionType)
    !
    ! :Purpose: Combine varName2d and varName3d to create a new 3D field with varName2d
    !           at the lower boundary
    !
    implicit none

    ! Arguments:
    integer         , intent(in)  :: lonBeg   ! First local longitude
    integer         , intent(in)  :: latIndex ! Latitude treated
    integer         , intent(in)  :: nLev     ! Number of vertical levels for the 3D field
    integer         , intent(in)  :: offset2d ! Offset of the 2d field in the ensemble levels
    integer         , intent(in)  :: offset3d ! Offset of the 3d field in the ensemble levels
    real(4)         , intent(in)  :: ensOneLat(:,:,lonBeg:,:)   ! All variables for one latitude (member,step,lon,varLev)
    real(8)         , intent(out) :: gridState4d(:,lonBeg:,:,:) ! Combined varName2d and varName3d state (member,lon,lev,step)
    character(len=*), intent(in)  :: varName2d ! Variable name of the 2d field
    character(len=*), intent(in)  :: varName3d ! Variable name of the 3d field
    type(struct_gsv), intent(in)  :: statevector_ensScaling ! State vector containing data for scaling/normalization
    character(len=*), intent(in)  :: decompositionType ! Covariances or Correlations

    ! Locals:
    real(8), pointer :: norm_var2d_ptr4d_r8(:,:,:,:)
    real(8), pointer :: norm_var3d_ptr4d_r8(:,:,:,:)
    real(8) :: factor
    integer :: stepIndex, levIndex, lonIndex
    logical :: scalingNeeded

    scalingNeeded = isScalingNeeded(decompositionType,varName3d)

    if (scalingNeeded) then
      call gsv_getField(stateVector_ensScaling,norm_var2d_ptr4d_r8,varName_opt=varName2d)
      call gsv_getField(stateVector_ensScaling,norm_var3d_ptr4d_r8,varName_opt=varName3d)
    end if

    !$OMP PARALLEL DO PRIVATE (stepIndex,levIndex,lonIndex,factor)
    do levIndex = 1, nLev
      do stepIndex = 1, size(gridState4d,4)
        do lonIndex = lbound(gridState4d,2), ubound(gridState4d,2)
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
            gridState4d(:,lonIndex,levIndex,stepIndex) = real(ensOneLat(:,stepIndex,lonIndex,offset2d+1),8) * factor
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
            gridState4d(:,lonIndex,levIndex,stepIndex) = real(ensOneLat(:,stepIndex,lonIndex,offset3d+levIndex),8) * factor
          end if
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine expand2dTo3d

  !--------------------------------------------------------------------------
  ! extract2dFrom3d
  !--------------------------------------------------------------------------
  subroutine extract2dFrom3d(ens, gridState4d, lonBeg, latIndex, nLev, offset2d, varName2d, &
                             statevector_ensScaling, decompositionType)
    !
    ! :Purpose: Copy the lowest level of gridState4d in the 2D variable of the
    !           ensemble, for one latitude
    !
    implicit none

    ! Arguments:
    integer,          intent(in)    :: lonBeg   ! First local longitude
    integer,          intent(in)    :: latIndex ! Latitude treated
    integer,          intent(in)    :: nLev     ! Number of vertical levels for the 3D field
    integer,          intent(in)    :: offset2d ! Offset of the 2d field in the ensemble levels
    type(struct_ens), intent(inout) :: ens      ! Ensemble contaning a vertical scale decomposed ensemble
    real(8),          intent(in)    :: gridState4d(:,lonBeg:,:,:) ! Combined 2d+3d state after vertical scale decomposition (member,lon,lev,step)
    character(len=*), intent(in)    :: varName2d ! Variable name of the 2d field
    type(struct_gsv), intent(in)    :: statevector_ensScaling ! Gridded state vector contaning data for scaling/normalization
    character(len=*), intent(in)    :: decompositionType      ! Covariances or Correlations

    ! Locals:
    real(4), pointer :: ptr4d_r4(:,:,:,:)
    real(8), pointer :: norm_var2d_ptr4d_r8(:,:,:,:)
    real(8) :: factor
    integer :: stepIndex, lonIndex
    logical :: scalingNeeded

    scalingNeeded = isScalingNeeded(decompositionType,varName2d)

    ptr4d_r4 => ens_getOneLev_r4(ens,offset2d+1)

    if (scalingNeeded) then
      call gsv_getField(stateVector_ensScaling,norm_var2d_ptr4d_r8,varName_opt=varName2d)
    end if

    !$OMP PARALLEL DO PRIVATE (stepIndex,lonIndex,factor)
    do lonIndex = lbound(gridState4d,2), ubound(gridState4d,2)
      do stepIndex = 1, size(gridState4d,4)
        if (scalingNeeded) then
          if (norm_var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex) > 0.0d0) then
            factor = norm_var2d_ptr4d_r8(lonIndex,latIndex,1,stepIndex)
          else
            factor = 0.d0
          end if
        else
          factor = 1.d0
        end if
        ptr4d_r4(:,stepIndex,lonIndex,latIndex) = real(gridState4d(:,lonIndex,nLev,stepIndex) * factor,4)
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine extract2dFrom3d

  !--------------------------------------------------------------------------
  ! adhocTGdecomposition
  !--------------------------------------------------------------------------
  subroutine adhocTGdecomposition(ensembleStateVector, ensOneLat, lonBeg, latIndex, offsetTG, &
                                  decompositionMode, TGhandling,                             &
                                  vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd,      &
                                  vertWaveBandIndexLoopDirection, nVertWaveBand)
    !
    ! :Purpose: Decompose TG with an ad hoc (i.e. crude) procedure, for one latitude
    !
    implicit none

    ! Arguments:
    integer,          intent(in)    :: lonBeg   ! First local longitude
    integer,          intent(in)    :: latIndex ! Latitude treated
    integer,          intent(in)    :: offsetTG ! Offset of TG in the ensemble levels
    type(struct_ens), intent(inout) :: ensembleStateVector(:) ! Ensembles: full perturbations in input, scale decomposed in output
    real(4),          intent(in)    :: ensOneLat(:,:,lonBeg:,:) ! Full perturbations for one latitude (member,step,lon,varLev)
    character(len=*), intent(in)    :: decompositionMode ! 'Split' or 'Select'
    character(len=*), intent(in)    :: TGhandling ! Chosen approach to decompose the 2D field TG
    integer,          intent(in)    :: vertWaveBandIndexLoopStart ! First vertical waveband to treat
    integer,          intent(in)    :: vertWaveBandIndexLoopEnd ! Last vertical waveband to treat
    integer,          intent(in)    :: vertWaveBandIndexLoopDirection ! Vertical wavebands treatment order
    integer,          intent(in)    :: nVertWaveBand ! Number of vertical wavebands

    ! Locals:
    real(4), pointer :: TGdecompPtr4d_r4(:,:,:,:)
    real(8) :: factor
    integer :: vertWaveBandIndex, fullPertsInThisWaveBandIndex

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
      ! ensembleStateVector(1) keeps the full TG: the shallowest scales are obtained
      ! by difference at the end of scd_vertical, as for the other variables
      do vertWaveBandIndex = vertWaveBandIndexLoopStart, vertWaveBandIndexLoopEnd, vertWaveBandIndexLoopDirection
        TGdecompPtr4d_r4 => ens_getOneLev_r4(ensembleStateVector(vertWaveBandIndex),offsetTG+1)
        if (trim(TGhandling) == 'splitEvenly') then
          TGdecompPtr4d_r4(:,:,:,latIndex) = real(real(ensOneLat(:,:,:,offsetTG+1),8) * factor,4)
        else
          if (vertWaveBandIndex == fullPertsInThisWaveBandIndex) then
            TGdecompPtr4d_r4(:,:,:,latIndex) = ensOneLat(:,:,:,offsetTG+1)
          else
            TGdecompPtr4d_r4(:,:,:,latIndex) = 0.0
          end if
        end if
      end do
    else ! select
      TGdecompPtr4d_r4 => ens_getOneLev_r4(ensembleStateVector(1),offsetTG+1)
      if (trim(TGhandling) == 'splitEvenly') then
        TGdecompPtr4d_r4(:,:,:,latIndex) = real(real(ensOneLat(:,:,:,offsetTG+1),8) * factor,4)
      else
        if (vertWaveBandIndexLoopStart == fullPertsInThisWaveBandIndex) then
          TGdecompPtr4d_r4(:,:,:,latIndex) = ensOneLat(:,:,:,offsetTG+1)
        else
          TGdecompPtr4d_r4(:,:,:,latIndex) = 0.0
        end if
      end if
    end if

  end subroutine adhocTGdecomposition

end module scaleDecomposition_mod
