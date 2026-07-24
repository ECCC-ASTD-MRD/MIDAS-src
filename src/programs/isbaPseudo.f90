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
  !:Synopsis: Below is a summary of the ``isbaPseudo`` program calling sequence:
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
  !             - Apply increments to surface fields (routine ``isba_increm``)
  !
  !                - Store the result in the output peusdo-analysis file
  !
  !           - **Final steps:**
  !
  !             - Close the files that have been opened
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
  ! ``isbaPseudo``           ``NAMISBAPSEUDO``      Input and output file names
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
  use isbaPseudo_mod

  implicit none

  integer, parameter :: fileNameLength = 256

  integer :: ierr ! variable to store the output status when reading the namelist

  ! Namelist variables
  character(len=fileNameLength) :: inputPseudoAnal ! name of the input file (default: 'in_pseudo_anal')
  character(len=fileNameLength) :: inputIncrements ! name of the previous increments (default: 'i0i1_06')
  character(len=fileNameLength) :: outputPseudoAnal ! name of the output file containing the new I0 and I1 fields (default: 'out_pseudo_anal')
  character(len=fileNameLength) :: outputHistory ! name of the output history file containing the increments (default: 'hist')
  integer :: leadTimeInHours ! lead time of the forecast in hours (value of 'ip2' for input fields) (default: 6)
  integer :: level   ! ip1 value of the surface fields (default: 93423264 (hyb=1.0))
  real    :: snowIceThreshold       ! threshold for snow or ice presence (default: 0.5)
  real    :: frozenSoilThreshold    ! threshold for frozen soil (default: 0.5)
  real    :: precipitationTreshold  ! threshold for precipitation preceding or following the analysis time (default: 0.1)
  real    :: lowLevelWindsThreshold ! threshold for low-level winds (default: 7.5)
  real    :: daylightTheshold       ! threshold for daylight corrections (default: 750)
  real    :: validHour ! Hour of the day of the valid analysis date (default: 0)
  character(len=12) :: etiket ! etiket of the output files (default: 'ETIKET')
  logical :: rejection ! When '.false.', apply only the first rejection criteria (default: .true.)
  namelist /namIsbaPseudo/ inputPseudoAnal, inputIncrements, outputPseudoAnal, outputHistory,            &
                           leadTimeInHours, level, snowIceThreshold, frozenSoilThreshold, precipitationTreshold, &
                           lowLevelWindsThreshold, daylightTheshold, validHour,                          &
                           etiket, rejection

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
  level = 93423264
  leadTimeInHours = 6
  snowIceThreshold = 0.5
  frozenSoilThreshold = 0.5
  precipitationTreshold = 0.1
  lowLevelWindsThreshold = 7.5
  daylightTheshold = 750.0
  validHour = 0
  rejection = .true.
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

  call isba_processing(inputPseudoAnal, inputIncrements,outputPseudoAnal, outputHistory, &
                       snowIceThreshold, frozenSoilThreshold, precipitationTreshold,     &
                       lowLevelWindsThreshold, daylightTheshold,                         &
                       level, leadTimeInHours, validHour, rejection, etiket)

  call rti_printTime()
  call rti_tmg_stop(0)

  call tmg_terminate(mmpi_myid, 'TMG_INFO')

  call mmpi_finalize

contains

end program midas_isbaPseudo
