program midas_isbaPseudo
  !
  !:Purpose: Main program for computing the ISBA pseudo-analysis procedure
  !
  !          ---
  !
  !:Algorithm:
  !
  !           --
  !
  !:File I/O: The required input files and produced output files are listed as follows.
  !
  !           --
  !
  !============================================== ====================================================================
  ! Input and Output Files                         Description of file
  !============================================== ====================================================================
  ! ``flnml``                                      In  - Main namelist file with parameters user may modify
  !============================================== ====================================================================
  !
  !
  !           --
  !
  !:Input file format: Here is a description of the input file format ``inputFiles``
  !
  !                    Each line is a path to an input atmospheric
  !                    state.
  !
  !                    The first file specified is considered as the
  !                    reference state
  !
  !                    The energy norm of each other files will be
  !                    computed using that reference state.
  !
  !                    A line starting with '#' or '!' will be ignored
  !                    and considered as a comment.
  !
  !:Output file format: Here is a description of the output file format ``energyNorm_ascii``
  !
  !                     The first line is the path to the reference
  !                     state.
  !
  !                     The second line is the multiplicative factor
  !                     applied to the energy norms.
  !
  !                     The third line is an empty line.
  !
  !                     The fourth line is the legend of the following
  !                     lines.
  !
  !                     Each other line starts with the file name and
  !                     the energy norm total and followed with the
  !                     energy of each component.
  !
  !           --
  !
  !:Synopsis: Below is a summary of the ``energyNorm`` program calling sequence:
  !
  !           - **Initial setups:**
  !
  !             - Parse ``inputFiles`` to get the reference state and
  !                  the other states to compute the energy norm using
  !                  the reference state.
  !
  !             - Setup horizontal and vertical grid objects the reference state.
  !
  !             - Allocate the ``stateVector`` objects on the input grid
  !
  !             - Read all the input files with ``gio_readFromFile``
  !
  !           - **Computation:**
  !
  !             - For each atmospheric state:
  !
  !                - Compute the difference between the atmospheric state and the reference state with ``gsv_add``
  !
  !                - Call ``gvt_energyNorm``: Compute the energy norm for that atmospheric state
  !
  !                - Write the energy norm in the file ``energyNorm_ascii``
  !
  !           - **Final steps:**
  !
  !             - Deallocate the arrays and state vectors
  !
  !           --
  !
  !:Options: `List of namelist blocks <../namelists_in_each_program.html#isbaPseudo>`_
  !          that can affect the ``isbaPseudo`` program.
  !
  !          * The namelist blocks used to configure the program are listed in the following table:
  !
  !
  !========================= ====================== =============================================================
  ! Module                   Namelist               Description of what is controlled
  !========================= ====================== =============================================================
  ! ``midas_energy``         ``NAMENERGYNORM``      The variable ``fullStates`` if input states are full or not.
  !                                                 You can apply a scaling to energy norm values with ``multiplicativeFactor``.
  ! ``timeCoord_mod``        ``NAMTIME``            assimilation time window length, temporal resolution of
  !                                                 the background state and increment
  ! ``gridStateVector_mod``  ``NAMSTATE``           set the variables to read
  !========================= ====================== =============================================================
  !
  !
  use rmn_fst98
  use version_mod
  use midasMpi_mod
  use runtimeInfo_mod
  use utilities_mod
  use message_mod
  use isbaPseudo_mod

  implicit none

  integer :: iunin ! Input file
  integer :: iunincr ! File containing fields to increment
  integer :: iunhist ! History file
  integer :: iunout ! Output file for incremented fields
  integer :: grid(3) ! Grid definition

  integer, parameter :: fileNameLength = 256

  ! Namelist variables
  character(len=fileNameLength) :: inputPseudoAnal
  character(len=fileNameLength) :: inputIncrements
  character(len=fileNameLength) :: outputPseudoAnal
  character(len=fileNameLength) :: outputHistory
  integer :: ierr, hourmod, level, ni, nj
  real ::  wsrej, wfrej, prrej, uvrej, virej, hourgmt
  character(len=12) :: etiket
  logical :: rejectio
  namelist /namIsbaPseudo/ inputPseudoAnal, inputIncrements, outputPseudoAnal, outputHistory, etiket, &
                           hourmod, level, wsrej, wfrej, prrej, uvrej, virej, hourgmt, &
                           rejectio

  call ver_printNameAndVersion('isbaPseudo','Compute the ISBA pseudo-analysis procedure')

  ! MPI initialization
  call mmpi_initialize

  if (mmpi_nprocs /= 1) then
    call rti_abort('midas-isbaPseudo: Can only be run with 1 MPI task.  Here we got ' // str(mmpi_nprocs) // 'tasks.')
  end if

  call tmg_init(mmpi_myid, 'TMG_INFO')

  call rti_tmg_start(0,'Main')
  call rti_printTime()

  ! Read the namelists
  call utl_readNml()

  !- Read the namelist for isbaPseudo program (if it exists)
  ! set default values for the namelist variables
  inputPseudoAnal = 'in_pseudo_anal'
  inputIncrements = 'i0i1_06'
  outputPseudoAnal = 'out_pseudo_anal'
  outputHistory = 'hist'
  etiket = 'ETIKET'
  hourmod = 6
  level = 93423264
  wsrej = 0.5
  wfrej = 0.5
  prrej = 0.1
  uvrej = 7.5
  virej = 750.0
  hourgmt = 0
  rejectio = .true.
  if (utl_isNamelistPresent('namIsbaPseudo', './flnml')) then
    call rti_tmg_start(181,'low-level--readNML')
    read(utl_flnml, nml = namIsbaPseudo, iostat = ierr)
    if (ierr /= 0) call rti_abort('midas-isbaPseudo: Error reading namelist namIsbaPseudo')
    if (mmpi_myid == 0) write(*,nml = namIsbaPseudo)
    call rti_tmg_stop(181)
  else
    write(*,*)
    write(*,*) 'midas-isbaPseudo: Namelist block namIsbaPseudo is missing in the namelist.'
    write(*,*) '                    The default value will be taken.'
    if (mmpi_myid == 0) write(*, nml = namIsbaPseudo)
  end if

  ! open input files
  call openFile(inputPseudoAnal, iunin, readonly = .true.)
  call openFile(inputIncrements, iunincr, readonly = .true.)
  ! open output files
  call openFile(outputPseudoAnal, iunout, readonly = .false.)
  call openFile(outputHistory, iunhist, readonly = .false.)

  ! Copy the input tictic-tactac into each output file
  call copyGridInformation(iunin, inputPseudoAnal, iunout, outputPseudoAnal, etiket, grid)
  call copyGridInformation(iunin, inputPseudoAnal, iunhist, outputHistory, etiket)

  call isba_reject(ni, nj, grid,                           &
                   wsrej, wfrej, prrej, uvrej, virej,      &
                   level, hourmod, iunin, inputPseudoAnal, &
                   iunhist, outputHistory, etiket)

  call isba_anal(ni, nj, grid, level, hourmod, hourgmt, rejectio,  &
                 iunin, inputPseudoAnal, iunincr, inputIncrements, &
                 iunhist, outputHistory, etiket)

  call isba_increm(ni, nj, grid, iunincr, inputIncrements,           &
                   iunout, outputPseudoAnal, iunhist, outputHistory, &
                   etiket)

  ! close all opened files
  call closeFile(inputPseudoAnal, iunin)
  call closeFile(inputIncrements, iunincr)
  call closeFile(outputPseudoAnal, iunhist)
  call closeFile(outputHistory, iunout)

  call rti_printTime()
  call rti_tmg_stop(0)

  call tmg_terminate(mmpi_myid, 'TMG_INFO')

  call mmpi_finalize

contains

  subroutine openFile(fileName, iun, readonly)
    !
    ! :Purpose: Helper to open a file and associate the IO unit
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: fileName ! name of the file to open
    integer, intent(out) :: iun ! IO unit associated to the opened file
    logical, intent(in) :: readonly ! Should the file be opened in read-only or read-write mode

    ! Locals:
    integer :: ier
    character(len=20) :: mode

    if (readonly) then
      mode = 'STD+RND+OLD+R/O'
    else
      mode = 'STD+RND'
    end if

    iun = 0
    ier = fnom(iun, fileName, trim(mode), 0)
    if (ier < 0) call rti_abort('midas-isbaPseudo: The file ''' // trim(fileName) // ''' cannot be opened (error ' // str(ier) // 'by fnom')
    ier = fstouv(iun, 'RND')
    if (ier < 0) call rti_abort('midas-isbaPseudo: The file ''' // trim(fileName) // ''' cannot be opened (error ' // str(ier) // 'by fstouv')

  end subroutine openFile

  subroutine closeFile(fileName, iun)
    !
    ! :Purpose: Helper to close a file associated the IO unit
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: fileName ! name of the file to close
    integer, intent(in) :: iun ! IO unit associated to the opened file

    ! Locals:
    integer :: ier

    ier = fstfrm(iun)
    if (ier < 0) call rti_abort('midas-isbaPseudo: The file ''' // trim(fileName) // ''' cannot be closed (error ' // str(ier) // 'by fstfrm')
    ier = fclos(iun)
    if (ier < 0) call rti_abort('midas-isbaPseudo: The file ''' // trim(fileName) // ''' cannot be closed (error ' // str(ier) // 'by fclose')

  end subroutine closeFile

  subroutine copyGridInformation(iunin, inputFileName, iunout, outputFileName, &
                                 etiket, grid_opt)
    !
    ! :Purpose: Copy the input grid in the output files
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: iunin  ! IO unit associated to the input file
    character(len=*), intent(in) :: inputFileName ! name of the input file
    integer, intent(in) :: iunout ! IO unit associated to the output file
    character(len=*), intent(in) :: outputFileName ! name of the output file
    character(len=*), intent(in) :: etiket ! etiket to use when writing fields
    integer, intent(out), optional :: grid_opt(3) ! Information about the grid

    ! Locals:
    integer :: grid(3)
    integer :: ier, key
    integer :: date,deet,nii,njj,nkk
    integer :: npas,nbits,datyp,ip1,ip2,ip3
    integer :: ig1,ig2,ig3,ig4,swa,lng,dltf,ubc
    integer :: ig1a,ig2a,ig3a
    integer :: extra1,extra2,extra3
    character(len=2)  :: typvar
    character(len=1)  :: grtyp, grtypfld
    character(len=12) :: inputEtiket
    character(len=4) :: nomvar
    character(len=4), parameter :: nomvarInput = 'I2'
    real :: work
    real, allocatable :: gridfld(:,:)

    key = FSTINF(iunin,ni,nj,nkk,-1,' ',-1,-1,-1,' ',nomvarInput)
    if (key < 0) call rti_abort('midas-isbaPseudo: Cannot find ''' // trim(nomvarInput) // ''' in the file ''' // trim(inputFileName) // '''')

    ier = FSTPRM(key,date,deet,npas,ni,nj,nkk,nbits,datyp,ip1,          &
                 ip2,ip3,typvar,nomvar,inputEtiket,grtypfld,ig1a,ig2a,ig3a,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)
    if (ier < 0) call rti_abort('midas-isbaPseudo: Error ' // str(ier) // ' when calling ''fstprm'' for ''' // trim(nomvar) // ''' in the file ''' // trim(inputFileName) // '''')

    grid(1) = ig1a
    grid(2) = ig2a
    grid(3) = ig3a

    allocate( gridfld(ni,nj) )

    if ( grtypfld.eq.'Z' ) then

!    ------------------------------------------------------------
!     Select and transfer '>>' and '^^' fields
!    ------------------------------------------------------------

      key = FSTINF(iunin,nii,njj,nkk,-1,' ',ig1a,ig2a,ig3a,' ','>>')
      if (key < 0) call rti_abort('midas-isbaPseudo: Cannot find ''>>'' in the file ''' // trim(inputFileName) // '''')

      ier = FSTPRM(key,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,          &
                   ip2,ip3,typvar,nomvar,inputEtiket,grtyp,ig1,ig2,ig3,ig4, &
                   swa,lng,dltf,ubc,extra1,extra2,extra3)
      if (ier < 0) call rti_abort('midas-isbaPseudo: Error ' // str(ier) // ' when calling ''fstprm'' for ''>>'' in the file ''' // trim(inputFileName) // '''')

      key = FSTLUK(gridfld,key,nii,njj,nkk)
      if (key < 0) call rti_abort('midas-isbaPseudo: Error ' // str(key) // ' when calling ''fstluk'' for ''>>'' in the file ''' // trim(inputFileName) // '''')

      ier = FSTECR(gridfld,work,-nbits,iunout,date,0,0, &
                   ni,1,1,ip1,ip2,ip3,typvar,nomvar,etiket, &
                   grtyp,ig1,ig2,ig3,ig4,1,.true.)
      if (ier < 0) call rti_abort('midas-isbaPseudo: Error ' // str(ier) // ' when calling ''fstecr'' for ''>>'' in the file ''' // trim(outputFileName) // '''')


      key = FSTINF(iunin,nii,njj,nkk,-1,' ',ig1a,ig2a,ig3a,' ','^^')
      if (key < 0) call rti_abort('midas-isbaPseudo: Cannot find ''^^'' in the file ''' // trim(inputFileName) // '''')

      ier = FSTPRM(key,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,     &
                   ip2,ip3,typvar,nomvar,inputEtiket,grtyp,ig1,ig2,ig3,ig4, &
                   swa,lng,dltf,ubc,extra1,extra2,extra3)
      if (ier < 0) call rti_abort('midas-isbaPseudo: Error ' // str(ier) // ' when calling ''fstprm'' for ''^^'' in the file ''' // trim(inputFileName) // '''')

      key = FSTLUK(gridfld,key,nii,njj,nkk)
      if (key < 0) call rti_abort('midas-isbaPseudo: Error ' // str(key) // ' when calling ''fstluk'' for ''^^'' in the file ''' // trim(inputFileName) // '''')

      ier = FSTECR(gridfld,work,-nbits,iunout,date,0,0,1, &
                   nj,1,ip1,ip2,ip3,typvar,nomvar,etiket, &
                   grtyp,ig1,ig2,ig3,ig4,1,.true.)
      if (ier < 0) call rti_abort('midas-isbaPseudo: Error ' // str(ier) // ' when calling ''fstecr'' for ''^^'' in the file ''' // trim(outputFileName) // '''')

    else if ( grtypfld.eq.'U' ) then

      !    ------------------------------------------------------------
      !     Select and transfer '^>' field
      !    ------------------------------------------------------------

      key = FSTINF(iunin,nii,njj,nkk,-1,' ',ig1a,ig2a,ig3a,' ','^>')
      if (key < 0) call rti_abort('midas-isbaPseudo: Cannot find ''^>'' in the file ''' // trim(inputFileName) // '''')

      ier = FSTPRM(key,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,     &
                   ip2,ip3,typvar,nomvar,inputEtiket,grtyp,ig1,ig2,ig3,ig4, &
                   swa,lng,dltf,ubc,extra1,extra2,extra3)
      if (ier < 0) call rti_abort('midas-isbaPseudo: Error ' // str(ier) // ' when calling ''fstprm'' for ''^>'' in the file ''' // trim(inputFileName) // '''')

      key = FSTLUK(gridfld,key,nii,njj,nkk)
      if (key < 0) call rti_abort('midas-isbaPseudo: Error ' // str(key) // ' when calling ''fstluk'' for ''^>'' in the file ''' // trim(inputFileName) // '''')


      ier = FSTECR(gridfld,work,-nbits,iunout,date,0,0,      &
                   nii,njj,1,ip1,ip2,ip3,typvar,nomvar,etiket, &
                   grtyp,ig1,ig2,ig3,ig4,1,.true.)
      if (ier < 0) call rti_abort('midas-isbaPseudo: Error ' // str(ier) // ' when calling ''fstecr'' for ''^>'' in the file ''' // trim(outputFileName) // '''')

    else

      call rti_abort('midas-isbaPseudo: The grid type ''' // trim(grtypfld) // ''' in the file ''' // trim(outputFileName) // ''' is not supported.  Only ''Z'' and ''U'' are.')

    endif

    ! ==================================================================
    !     Deallocate memory
    ! ==================================================================

    deallocate ( gridfld )

    if (present(grid_opt)) then
      grid_opt(1) = grid(1)
      grid_opt(2) = grid(2)
      grid_opt(3) = grid(3)
    end if

  end subroutine copyGridInformation

end program midas_isbaPseudo
