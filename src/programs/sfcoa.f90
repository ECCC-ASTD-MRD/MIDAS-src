program midas_sfcoa
  !
  !:Purpose: Main program for computing the surface analysis using the OI procedure
  !
  !          ---
  !
  !:Algorithm: Optimal interpolation method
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
  !:Synopsis: The ``midas-sfcoa`` MIDAS program is replicating the
  !           legacy OI software used operationally in GDPS and GEPS
  !           for updating the surface conditions.  The legacy
  !           software was a sequence of many individual programs.
  !           Instead of using the same architecture in MIDAS, we have
  !           a single program which call the routine using a namelist
  !           which is a one-to-one mapping to the legacy programs.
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
  ! ``sfcoa``                ``namSFCsta``          This ensemble of namelists is used to configure the execution
  !                          ``namSFCtdeep``        of ``midas-sfcoa``.
  !                          ``namSFCtopoFilter``
  !                          ``namSFCsnowage``
  !                          ``namSFCsnow1gs``
  !                          ``namSFCoapszz``
  !                          ``namSFCoaprgg``
  !                          ``namSFCoafyl``
  !                          ``namSFCoachk``
  !                          ``namSFCoarej``
  !                          ``namSFCoahor``
  !                          ``namSFCoapsgg``
  !========================= ====================== =============================================================

  use version_mod
  use midasMpi_mod
  use runtimeInfo_mod
  use utilities_mod
  use message_mod
  use timeCoord_mod
  use sfcoa_mod
  use sfcoa_maxParm_mod

  implicit none

  integer, parameter :: fileNameLength = 256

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

  if (utl_isNamelistPresent('namSFCsta', './flnml')) then
    call sfcsta
  else if (utl_isNamelistPresent('namSFCtdeep', './flnml')) then
    call tdeep
  else if (utl_isNamelistPresent('namSFCtopoFilter', './flnml')) then
    call topographyFilter
  else if (utl_isNamelistPresent('namSFCsnowage', './flnml')) then
    call snowage
  else if (utl_isNamelistPresent('namSFCsnow1gs', './flnml')) then
    call snow1gs
  else if (utl_isNamelistPresent('namSFCoapszz', './flnml')) then
    call oapszz
  else if (utl_isNamelistPresent('namSFCoaprgg', './flnml')) then
    call oaprgg
  else if (utl_isNamelistPresent('namSFCoafyl', './flnml')) then
    call oafyl
  else if (utl_isNamelistPresent('namSFCoachk', './flnml')) then
    call oachk
  else if (utl_isNamelistPresent('namSFCoarej', './flnml')) then
    call oarej
  else if (utl_isNamelistPresent('namSFCoahor', './flnml')) then
    call oahor
  else if (utl_isNamelistPresent('namSFCoapsgg', './flnml')) then
    call oapsgg
  else
    call rti_abort('midas-sfcoa: Did not find any known namelist in flnml')
  end if

  call rti_printTime()
  call rti_tmg_stop(0)

  call tmg_terminate(mmpi_myid, 'TMG_INFO')

  call mmpi_finalize

contains

  subroutine sfcsta
    !
    !:Purpose: COMPUTES VARIOUS FORECAST ERROR VARIANCES AND
    !          CORRELATION FUNCTION
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: analysisCovariance ! input statistics file
    character(len=fileNameLength) :: screenCovariance ! output statistics file
    character(len=4) :: nomvar ! variable to process ('PN', 'TM', 'SD' or 'HR')
    namelist /namSFCsta/ analysisCovariance, screenCovariance, nomvar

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
      call rti_abort('midas-sfcoa: Namelist namSFCsta not present in file ''flnml''')
    end if

    call sfcoa_sfcsta(analysisCovariance, screenCovariance, nomvar)

  end subroutine sfcsta

  subroutine tdeep
    !
    !:Purpose: COMPUTES THE DEEP SOIL TEMPERATURE
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: tsAnal ! file containing the latest TS analysis
    character(len=fileNameLength) :: deepSoilTemperature ! file containing the deep soil temperature analyses (will be updated)
    character(len=12) :: etiket ! Etiket used to write the field in the file 'deepSoilTemperature'
    namelist /namSFCtdeep/ tsAnal, deepSoilTemperature, etiket

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    tsAnal = 'anlsfc'
    deepSoilTemperature = 'asfcoas'
    etiket = 'XXXXXX'
    if (utl_isNamelistPresent('namSFCtdeep', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCtdeep, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCtdeep')
      if (mmpi_myid == 0) write(*,nml = namSFCtdeep)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCtdeep not present in file ''flnml''')
    end if

    call sfcoa_deepSoilTemperature(tsAnal, deepSoilTemperature, etiket)

  end subroutine tdeep

  subroutine topographyFilter
    !
    !:Purpose: ELIMINATES TEMPERATURE REPORTS FROM STATIONS THAT ARE MORE
    !          THAN 400M FROM THE GRIDDED TOPOGRAPHY
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: derisfc ! input observations
    character(len=fileNameLength) :: filteredObs ! observations accepted by the topography filter
    character(len=fileNameLength) :: rejects ! observations rejected by the topography filter
    character(len=fileNameLength) :: climato ! topography and land-sea mask on a global gaussian grid
    real(4) :: deltaZ ! allowed diffrence in elevation between the station and the topography in meters
    logical :: qdribu ! include drifters in the arctic ocean
    namelist /namSFCtopoFilter/ derisfc, filteredObs, rejects, climato, deltaZ, qdribu

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    derisfc = 'derisfc'
    filteredObs = 'screened'
    rejects = 'rejects'
    climato = 'climato'
    deltaZ = 400
    qdribu = .false.
    if (utl_isNamelistPresent('namSFCtopoFilter', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCtopoFilter, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCtopoFilter')
      if (mmpi_myid == 0) write(*,nml = namSFCtopoFilter)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCtopoFilter not present in file ''flnml''')
    end if

    call sfcoa_topographyFilter(derisfc, filteredObs, rejects, climato, deltaZ, qdribu)

  end subroutine topographyFilter

  subroutine snowage
    !
    !:Purpose: KEEP TRACK OF THE AGE OF THE SURFACE LAYER OF SNOW
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: inputSnowAge ! PREVIOUS AGE OF SURFACE LAYER OF SNOW
    character(len=fileNameLength) :: outputSnowAge ! UPDATED AGE OF SURFACE LAYER OF SNOW
    character(len=fileNameLength) :: previousSnowAnalysis ! PREVIOUS SNOW DEPTH ANALYSIS
    character(len=fileNameLength) :: currentSnowAnalysis ! CURRENT SNOW DEPTH ANALYSIS
    character(len=12) :: etiket ! Etiket used to write the field in the file 'outputSnowAge'
    namelist /namSFCsnowage/ inputSnowAge, outputSnowAge, previousSnowAnalysis, currentSnowAnalysis, etiket

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    inputSnowAge = 'field_xa'
    outputSnowAge = 'age_updated'
    previousSnowAnalysis = 'snow_depth'
    currentSnowAnalysis = 'anal'
    etiket = 'XXXXXX'
    if (utl_isNamelistPresent('namSFCsnowage', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCsnowage, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCsnowage')
      if (mmpi_myid == 0) write(*,nml = namSFCsnowage)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCsnowage not present in file ''flnml''')
    end if

    call sfcoa_snowage(inputSnowAge, outputSnowAge, previousSnowAnalysis, currentSnowAnalysis, etiket)

  end subroutine snowage

  subroutine snow1gs
    !
    !:Purpose: QUALITY CONTROL ON SNOW OBSERVATIONS FROM INPUT DERIVATE
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: snowDepthAnal ! PREVIOUS SNOW ANALYSIS TO WHICH MELT ALGORITHM WILL BE APPLIED
    character(len=fileNameLength) :: tsAnal ! SURFACE TEMPERATURE FIELDS NEEDED BY ALGORITHM
    character(len=fileNameLength) :: derisfc ! INPUT DERIVATE FOR THE CURRENT TIME
    character(len=fileNameLength) :: obsSfcOut ! OUTPUT DERIVATE (ONLY OBSERVATIONS WHICH PASS THE QC)
    character(len=fileNameLength) :: rejects ! OUTPUT DERIVATE (ONLY OBSERVATIONS WHICH FAIL THE QC)
    character(len=fileNameLength) :: snowDepthTrial !TRIAL FIELD FOR CURRENT ANALYSIS (BASED ON PREVIOUS ANALYSIS, PRECIPITATION AND TEMPERATURE)
    character(len=fileNameLength) :: snowDensity ! MEAN DENSITY OF THE SNOW
    character(len=fileNameLength) :: climato ! TOPOGRAPHY AND VEGETATION ON A GLOBAL GAUSSIAN GRID
    character(len=fileNameLength) :: topography ! TOPOGRAPHY (ME) AT THE RESOLUTION OF THE TS ANALYSES NEEDED TO ADJUST TS FOR ELEVATION DIFFERENCES
    character(len=fileNameLength) :: precipitation ! 6HR PRECIPITATION ANALYSIS NEEDED BY ALGORITHM
    character(len=fileNameLength) :: noObsAnalysis ! ANALYSIS AND DENSITY WITH NO OBSERVATIONS
    character(len=fileNameLength) :: noObsAnalysisUpdated ! UPDATED ANALYSIS AND DENSITY WITH NO OBSERVATIONS
    character(len=12) :: noObsEtiket ! ETIKET FOR THE SNOW DEPTH FIELD COMPUTED WITH NO OBSERVATIONS
    integer :: trialLeadTime ! NUMBER OF HOURS BETWEEN SUCCESSIVE UPDATES OF SNOW ANAL
    integer :: snowDepthLimit ! UPPER LIMIT OF SNOW DEPTH
    namelist /namSFCsnow1gs/ snowDepthAnal, tsAnal, derisfc, obsSfcOut, rejects, snowDepthTrial, snowDensity, &
                             climato, topography, precipitation, noObsAnalysis, noObsAnalysisUpdated,         &
                             noObsEtiket, trialLeadTime, snowDepthLimit

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    snowDepthAnal = 'snow_depth'
    tsAnal = 'sfcts_on_model_grid'
    derisfc = 'derisfc'
    obsSfcOut = 'tmpderi'
    rejects = 'rejects'
    snowDepthTrial = 'lat_lon_sd'
    snowDensity = 'density_of_snow'
    climato = 'climato'
    topography = 'climato_me'
    precipitation = 'just_pr'
    noObsAnalysis = 'no_obs_anal'
    noObsAnalysisUpdated = 'no_obs_update'
    noObsEtiket = 'XXXXXX'
    trialLeadTime = 6
    snowDepthLimit = 1200

    if (utl_isNamelistPresent('namSFCsnow1gs', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCsnow1gs, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCsnow1gs')
      if (mmpi_myid == 0) write(*,nml = namSFCsnow1gs)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCsnow1gs not present in file ''flnml''')
    end if

    ! Set dateStamp from environment variable
    call tim_setup()

    call sfcoa_snow1gs(snowDepthAnal, tsAnal, derisfc, obsSfcOut, rejects, snowDepthTrial, snowDensity,     &
                       climato,topography, precipitation, noObsAnalysis, noObsAnalysisUpdated, noObsEtiket, &
                       trialLeadTime, snowDepthLimit)

  end subroutine snow1gs

  subroutine oapszz
    !
    !:Purpose: POST PROCESSEUR DES RESIDUS DE L'ANALYSE REGIONALE.
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: resisfc             ! FICHIER DE RESIDUS (ENTREE)
    character(len=fileNameLength) :: resisfcOut          ! FICHIER DE RESIDUS (SORTIE)
    character(len=fileNameLength) :: trial               ! FICHIER DU CHAMP D'ESSAI
    character(len=fileNameLength) :: anal                ! FICHIER DE L'ANALYSE
    character(len=fileNameLength) :: analysisError       ! FICHIER D'ERREUR D'ANALYSE (DE OAHOR)
    character(len=fileNameLength) :: analysisErrorOutput ! FICHIER D'ERREUR D'ANALYSE (SORTIE)
    character(len=4) :: analvars(sfcoa_ITEMS)            ! Liste des variables qui sont analysees
    logical :: ajurad ! AJUSTEMENT RADIAL DES RESIDUS
    logical :: filtre ! FILTRAGE
    character(len=12) :: etiket ! ETIQUETTE POUR LE FICHIER DE SORTIE
    namelist /namSFCoapszz/ resisfc, resisfcOut, trial, anal, analysisError, &
                            analysisErrorOutput, analvars, ajurad, filtre, etiket

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    resisfc = 'tmp5' ! -IFRESI
    resisfcOut = 'humresi' ! -OMRESI
    trial = 'stdtril' ! -IMTRIL
    anal = 'humanal' ! -OMANAL
    analysisError = 'xyxyxy' ! -IFERAN
    analysisErrorOutput = 'analerr' ! -OMERRA
    analvars(:) = 'YY'
    ajurad = .false. ! -AJURAD
    filtre = .false. ! -FILTRE
    etiket = 'XXXXXX' ! -CETKANL

    if (utl_isNamelistPresent('namSFCoapszz', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCoapszz, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCoapszz')
      if (mmpi_myid == 0) write(*,nml = namSFCoapszz)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCoapszz not present in file ''flnml''')
    end if

    ! Set dateStamp from environment variable
    call tim_setup()

    call sfcoa_oapszz(resisfc, resisfcOut, trial, anal, analysisError, &
                      analysisErrorOutput, analvars, ajurad, filtre, etiket)

  end subroutine oapszz

  subroutine oaprgg
    !
    !:Purpose: PRE-PROCESSEUR NECESSAIRE POUR FAIRE UNE ANALYSE
    !          OBJECTIVE A PARTIR D'UN CHAMP D'ESSAI DEFINIT SUR UNE
    !          GRILLE GAUSSIENNE.
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: trial            ! FICHIER DU CHAMP D'ESSAI
    character(len=fileNameLength) :: filteredTrial    ! FICHIER DU CCHAMP D'ESSAI FILTRE
    character(len=fileNameLength) :: screenCovariance ! input statistics file
    character(len=fileNameLength) :: wrkgridef        ! DEFINITION OF WORKING GRID (output)
    character(len=fileNameLength) :: targetGrid       ! GRILLE DE SORTIE
    character(len=4) :: analvar ! Variable analysee
    integer :: trialLeadTime    ! NUMBER OF HOURS BETWEEN SUCCESSIVE UPDATES OF SNOW ANAL
    integer :: lattar           ! LAT-LON OF THE TARGET GRID - LATTAR
    logical :: filtre           ! FILTRE SPECTRAL
    logical :: clip             ! GRILLE DE TRAVAIL REDUITE
    namelist /namSFCoaprgg/ trial, filteredTrial, screenCovariance, wrkgridef, &
                            targetGrid, analvar, trialLeadTime, lattar, filtre, clip

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    trial = 'forecast' ! -IMTRIL
    filteredTrial = 'stdtril' ! -AMTRIL
    screenCovariance = 'scrcov'  ! -IMCOV
    wrkgridef = 'wrkgridef' ! -OFGRID
    targetGrid = 'NORD' ! -TARGET
    analvar = 'YY' ! -QAPPLIC
    trialLeadTime = 6 ! -NHR
    lattar = 0 ! LATTAR
    filtre = .false. ! -FILTRE
    clip = .false. ! -CLIP

    if (utl_isNamelistPresent('namSFCoaprgg', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCoaprgg, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCoaprgg')
      if (mmpi_myid == 0) write(*,nml = namSFCoaprgg)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCoaprgg not present in file ''flnml''')
    end if

    call sfcoa_oaprgg(trial, filteredTrial, screenCovariance, wrkgridef, &
                      targetGrid, analvar, trialLeadTime, lattar, filtre, clip)

  end subroutine oaprgg

  subroutine oafyl
    !
    !:Purpose: DATA PROCESSING IN PREPARATION FOR OBJECTIVE ANALYSIS
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: derisfc ! INPUT DERIVATE FOR THE CURRENT TIME
    character(len=fileNameLength) :: derisfcOutput    ! MODIFIED DERIVED DATA FILE
    character(len=fileNameLength) :: filteredTrial    ! FICHIER DU CHAMP D'ESSAI FILTRE
    character(len=fileNameLength) :: screenCovariance ! input statistics file
    character(len=fileNameLength) :: covarianceStatistics ! output statistics file
    character(len=fileNameLength) :: wrkgridef        ! DEFINITION OF WORKING GRID
    character(len=fileNameLength) :: obrs  ! OBSERVED AND RESIDUAL
    character(len=12) :: etiket ! ETIQUETTE POUR LE FICHIER DE SORTIE
    character(len=4)  :: nomvarsANL(sfcoa_ITEMS) ! nomvar of variables to compute analysis
    character(len=4)  :: nomvarsRES(sfcoa_ITEMS) ! nomvar of variables to compute the residus
    integer :: levels(21) ! IP1 of vertical levels to process
    integer :: trialLeadTime    ! NUMBER OF HOURS BETWEEN SUCCESSIVE UPDATES OF SNOW ANAL
    integer :: numrep           ! NOMBRE MAXIMUM DE RAPPORTS A UTILISER
    integer :: maxplac          ! ESPACE MEMOIRE (NUMREP*NOMBRE DE NIVEAUX)
    logical :: printCovariances ! IMPRIME LES TABLEAUX DE STATISTIQUES
    namelist /namSFCoafyl/ derisfc, derisfcOutput, filteredTrial, screenCovariance, &
                           covarianceStatistics, wrkgridef, obrs, etiket, levels,   &
                           trialLeadTime, numrep, maxplac, nomvarsANL, nomvarsRES,  &
                           printCovariances

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    derisfc = 'derisfc' ! -ISDER
    derisfcOutput = 'fylder' ! -OSDER
    filteredTrial = 'stdtril' ! -AMTRIL
    screenCovariance = 'scrcov'  ! -IMCOV
    covarianceStatistics = 'tmpcov' ! -OSCOV
    wrkgridef = 'wrkgridef' ! -IFGRID
    obrs = 'obrs' ! -OWOBRS
    trialLeadTime = 6 ! -LFCST
    numrep = 18000 ! -NUMREP
    maxplac = 20000 ! -MAXPLAC
    etiket = 'XXXXXX' ! -ETIKST
    printCovariances = .false. ! -PRCOV
    levels(:) = 0
    levels(1) = 1000
    nomvarsANL(1) = 'YY'
    nomvarsANL(2) = 'YY'
    nomvarsANL(3) = 'YY'
    nomvarsANL(4) = 'YY'
    nomvarsANL(5) = 'YY'
    nomvarsRES(1) = 'YY'
    nomvarsRES(2) = 'YY'
    nomvarsRES(3) = 'YY'
    nomvarsRES(4) = 'YY'
    nomvarsRES(5) = 'YY'

    if (utl_isNamelistPresent('namSFCoafyl', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCoafyl, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCoafyl')
      if (mmpi_myid == 0) write(*,nml = namSFCoafyl)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCoafyl not present in file ''flnml''')
    end if

    ! Set dateStamp from environment variable
    call tim_setup()

    call sfcoa_oafyl(derisfc, derisfcOutput, filteredTrial, screenCovariance, &
                     covarianceStatistics, wrkgridef, obrs, etiket, levels,   &
                     trialLeadTime, numrep, maxplac, nomvarsANL, nomvarsRES,  &
                     printCovariances)

  end subroutine oafyl

  subroutine oachk
    !
    !:Purpose: DATA CHECKING PHASE FOR OBJECTIVE ANALYSIS
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: covarianceStatistics ! input statistics file
    character(len=fileNameLength) :: obrs  ! RESIDUAL FILE
    logical :: verticalCorrelations
    namelist /namSFCoachk/ covarianceStatistics, obrs, verticalCorrelations

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    covarianceStatistics = 'tmpcov' ! -ISCOV
    obrs = 'obrs' ! -AWRES
    verticalCorrelations = .true. ! -VCORR

    if (utl_isNamelistPresent('namSFCoachk', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCoachk, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCoachk')
      if (mmpi_myid == 0) write(*,nml = namSFCoachk)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCoachk not present in file ''flnml''')
    end if

    call sfcoa_oachk(covarianceStatistics, obrs, verticalCorrelations)

  end subroutine oachk

  subroutine oarej
    !
    !:Purpose: PRINT OUT REPORTS REJECTED BY ANALYSIS
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: derisfc ! Input derisfc file
    character(len=fileNameLength) :: obrs    ! RESIDUAL FILE
    character(len=fileNameLength) :: postsfc ! Output postsfc file
    logical :: qcobs ! WRITE EXTRA BLOCKS OF STATISTICS TO POST FILE FOR QUALITY CONTROL PURPOSES

    namelist /namSFCoarej/ derisfc, obrs, postsfc, qcobs

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    derisfc = 'derfyl' ! -ISDER
    obrs = 'obrs' ! -IWOBRS
    postsfc = 'postsfc' ! -OSDER
    qcobs = .false.

    if (utl_isNamelistPresent('namSFCoarej', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCoarej, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCoarej')
      if (mmpi_myid == 0) write(*,nml = namSFCoarej)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCoarej not present in file ''flnml''')
    end if

    call sfcoa_oarej(derisfc, obrs, postsfc, qcobs)

  end subroutine oarej

  subroutine oahor
    !
    !:Purpose: HORIZONTAL OPTIMAL INTERPOLATION
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: resisfc ! FICHIER DE RESIDUS (ENTREE)
    character(len=fileNameLength) :: covarianceStatistics ! COVARIANCE STATISTICS
    character(len=fileNameLength) :: obrs    ! RESIDUAL FILE
    character(len=fileNameLength) :: analysisError       ! FICHIER D'ERREUR D'ANALYSE
    character(len=fileNameLength) :: bgErrorStatistics ! BACKGROUND ERROR FACTOR
    character(len=fileNameLength) :: topography ! TOPOGRAPHY FIELD (METRES)
    real                          :: schrad ! USER SPECIFIED SEARCH RADIUS

    namelist /namSFCoahor/ covarianceStatistics, obrs, resisfc, analysisError, &
                           bgErrorStatistics, topography, schrad

    !- Read the namelist for sfcoa program (if it exists)
    ! set default values for the namelist variables
    covarianceStatistics = 'tmpcov' ! -ISCOV
    obrs = 'obrs' ! -IWRES
    resisfc = 'tmp5' ! -OFRESI
    analysisError = 'xyxyxy' ! -AFERAN
    bgErrorStatistics = 'undefined' ! -IMFAC
    topography = 'undefined' ! -IMTOPO
    schrad = 500 ! -SCHRAD

    if (utl_isNamelistPresent('namSFCoahor', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCoahor, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCoahor')
      if (mmpi_myid == 0) write(*,nml = namSFCoahor)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCoahor not present in file ''flnml''')
    end if

    call sfcoa_oahor(covarianceStatistics, obrs, resisfc, analysisError, &
                     bgErrorStatistics, topography, schrad)

  end subroutine oahor

  subroutine oapsgg
    !
    !:Purpose: POST PROCESSEUR DES ANALYSES GAUSSIENNES
    !
    implicit none

    !Locals:
    integer :: ierr ! variable to store the output status when reading the namelist

    ! Namelist variables
    character(len=fileNameLength) :: obrs                ! FICHIER DE TRAVAIL
    character(len=fileNameLength) :: resisfc             ! FICHIER DE RESIDUS (ENTREE)
    character(len=fileNameLength) :: resisfcOut          ! FICHIER DE RESIDUS (SORTIE)
    character(len=fileNameLength) :: trial               ! FICHIER DU CHAMP D'ESSAI
    character(len=fileNameLength) :: anal                ! FICHIER DE L'ANALYSE
    character(len=fileNameLength) :: analysisError       ! FICHIER D'ERREUR D'ANALYSE (ENTREE)
    character(len=fileNameLength) :: analysisErrorOutput ! FICHIER D'ERREUR D'ANALYSE (SORTIE)
    character(len=fileNameLength) :: wrkgridef           ! FILE CONTAINING A LIST OF WORKING GRID LATITUDES AND LONGITUDES
    character(len=12) :: etiket ! ETIQUETTE POUR LE FICHIER DE SORTIE
    namelist /namSFCoapsgg/ obrs, resisfc, resisfcOut, trial, anal, analysisError, &
                            analysisErrorOutput, wrkgridef, etiket

    ! set default values for the namelist variables
    obrs = 'obrs' ! -IWOBRS
    resisfc = 'tmp5' ! -IFRES
    resisfcOut = 'humresi' ! -OMARES
    trial = 'stdtril' ! -IMTRIL
    anal = 'humanal' ! -OMANAL
    analysisError = 'xyxyxy' ! -IFERAN
    analysisErrorOutput = 'undefined' ! -OMERRA
    wrkgridef = 'wrkgridef' ! -IFGRID
    etiket = 'XXXXXX' ! -CETKANL

    !- Read the namelist for sfcoa program (if it exists)
    if (utl_isNamelistPresent('namSFCoapsgg', './flnml')) then
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml = namSFCoapsgg, iostat = ierr)
      if (ierr /= 0) call rti_abort('midas-sfcoa: Error reading namelist namSFCoapsgg')
      if (mmpi_myid == 0) write(*,nml = namSFCoapsgg)
      call rti_tmg_stop(181)
    else
      call rti_abort('midas-sfcoa: Namelist namSFCoapsgg not present in file ''flnml''')
    end if

    call sfcoa_oapsgg(obrs, resisfc, resisfcOut, trial, anal, analysisError, &
                      analysisErrorOutput, wrkgridef, etiket)

  end subroutine oapsgg

end program midas_sfcoa
