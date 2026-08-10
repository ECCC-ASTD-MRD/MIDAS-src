program midas_sfcoa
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
  !:Synopsis: Below is a summary of the ``sfcoa`` program calling sequence:
  !
  !           - **Initial setups:**
  !
  !             - Read namelist
  !
  !             - Open the input files specified by the namelist variables
  !
  !                - ``inputPseudoAnal``
  !
  !                - ``inputIncrements``
  !
  !             - Open the output files specified by the namelist variables
  !
  !                - ``outputPseudoAnal``
  !
  !                - ``outputHistory``
  !
  !           - **Computation:**
  !
  !             - Calculate the rejection factor for all points on the grid (routine ``isba_reject``)
  !
  !                - Store the result in history file.
  !
  !             - Calculate the increments to apply to the surface temperature and soil water
  !               content fields for the sequential analysis (routine ``isba_anal``)
  !
  !                - Rejection factor field is read from history file.
  !
  !                - Model error fields and increments are written to history file.
  !
  !             - Apply increments to surface fields (routine ``isba_increments``)
  !
  !                - Store the result in the output peusdo-analysis file
  !
  !           - **Final steps:**
  !
  !             - Close the files that have been opened
  !
  !           --
  !
  !:Options: `List of namelist blocks <../namelists_in_each_program.html#sfcoa>`_
  !          that can affect the ``sfcoa`` program.
  !
  !          * The namelist blocks used to configure the program are listed in the following table:
  !
  !
  !========================= ====================== =============================================================
  ! Module                   Namelist               Description of what is controlled
  !========================= ====================== =============================================================
  ! ``sfcoa``           ``namSFCsta``      Input and output file names
  !                                                 Some parameters for the pseudo-analysis procedure.
  !                                                 The defaults are the values used in assimilation systems
  !                                                 since ages.
  !========================= ====================== =============================================================
  !
  !
  use version_mod
  use midasMpi_mod
  use runtimeInfo_mod
  use utilities_mod
  use message_mod
  use sfcoa_mod

  implicit none

  integer, parameter :: fileNameLength = 256

  integer :: ierr ! variable to store the output status when reading the namelist

  ! Namelist variables
  character(len=fileNameLength) :: analysisCovariance ! name of the input file (default: 'in_pseudo_anal')
  character(len=fileNameLength) :: screenCovariance ! name of the previous increments (default: 'i0i1_06')
  character(len=4) :: nomvar ! name of the output file containing the new I0 and I1 fields (default: 'out_pseudo_anal')
  namelist /namSFCsta/ analysisCovariance, screenCovariance, nomvar

  call ver_printNameAndVersion('sfcoa','Surface objective analysis using the OI method')

  ! MPI initialization
  call mmpi_initialize

  if (mmpi_nprocs /= 1) then
    call rti_abort('midas-sfcoa: Can only be run with 1 MPI task.  Here we got ' // str(mmpi_nprocs) // 'tasks.')
  end if

  call tmg_init(mmpi_myid, 'TMG_INFO')

  call rti_tmg_start(0,'Main')
  call rti_printTime()

  ! Read the namelists
  call utl_readNml()

  !- Read the namelist for sfcoa program (if it exists)
  ! set default values for the namelist variables
  analysisCovariance = 'acovanl'
  screenCovariance = 'scrcov'
  nomvar = 'PN'
  if (utl_isNamelistPresent('namSFCsta', './flnml')) then
    call rti_tmg_start(181,'low-level--readNML')
    read(utl_flnml, nml = namSFCsta, iostat = ierr)
    if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCsta')
    if (mmpi_myid == 0) write(*,nml = namSFCsta)
    call rti_tmg_stop(181)
  else
    write(*,*)
    write(*,*) 'midas-sfcoa: Namelist block namSFCsta is missing in the namelist.'
    write(*,*) '                    The default value will be taken.'
    if (mmpi_myid == 0) write(*, nml = namSFCsta)
  end if

  call sfcoa_sfcsta(analysisCovariance, screenCovariance, nomvar)

  call rti_printTime()
  call rti_tmg_stop(0)

  call tmg_terminate(mmpi_myid, 'TMG_INFO')

  call mmpi_finalize

end program midas_sfcoa
