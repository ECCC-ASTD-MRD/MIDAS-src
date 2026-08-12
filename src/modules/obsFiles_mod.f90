
module obsFiles_mod
  ! MODULE obsFiles_mod (prefix='obsf' category='3. Observation input/output')
  !
  !:Purpose:  High-level module to handle reading/writing of observations that
  !           can be stored in one of several different formats. Currently, the
  !           only supported formats are:
  !
  !              1. BURP
  !              2. SQLITE (burp2rdb format)
  !              3. SQLITE (obsDB format)
  !
  use rmn_fnom
  use midasMpi_mod
  use ramDisk_mod
  use utilities_mod
  use runtimeInfo_mod
  use obsSpaceData_mod
  use burpFiles_mod
  use sqliteFiles_mod
  use sqliteUtilities_mod
  use obsdbFiles_mod
  use obsDiagFiles_mod
  use bufr_mod
  use obsSubSpaceData_mod
  use obsUtil_mod
  use obsVariableTransforms_mod
  use burpRead_mod
  use biasCorrectionConv_mod
  use clibInterfaces_mod
  use tovs_mod
  use ensembleObservations_mod

  implicit none
  save
  private

  ! Private module parameters
  integer, parameter :: maxNumObsfiles = 140
  integer, parameter :: maxLengthFilename = 1060
  integer, parameter :: fileTypeLen = 20
  integer, parameter :: familyTypeLen = 2

  ! Public module variables
  integer, public, protected :: obsf_nfiles, obsf_numMpiUniqueList
  character(len=maxLengthFilename), public, protected :: obsf_fileName(maxNumObsfiles)

  ! Public module procedures
  public :: obsf_setup, obsf_filesSplit, obsf_determineFileType, obsf_determineSplitFileType
  public :: obsf_readFiles, obsf_writeFiles, obsf_obsSubRead, obsf_obsSubUpdate
  public :: obsf_addCloudParametersAndEmissivity, obsf_getFileName, obsf_copyObsDirectory
  public :: obsf_updateMissingObsFlags, obsf_cleanObsFiles

  ! Private module variables
  logical           :: initialized = .false.
  logical           :: obsFilesSplit
  character(len=9)  :: obsf_myIdExt
  character(len=48) :: obsFileMode
  character(len=familyTypeLen)     :: obsf_familyType(maxNumObsfiles)
  character(len=maxLengthFilename) :: obsf_baseFileNameMpiUniqueList(maxNumObsfiles)
  character(len=familyTypeLen)     :: obsf_familyTypeMpiUniqueList(maxNumObsfiles)
  character(len=fileTypeLen)       :: obsf_fileTypeMpiUniqueList(maxNumObsfiles)

contains

  !--------------------------------------------------------------------------
  ! obsf_setup
  !--------------------------------------------------------------------------
  subroutine obsf_setup(dateStamp_out, obsFileMode_in)

    implicit none

    ! Arguments:
    integer         , intent(out)           :: dateStamp_out
    character(len=*), intent(in)            :: obsFileMode_in

    ! Locals:
    character(len=fileTypeLen)              :: obsFileType

    obsFileMode = trim(obsFileMode_in)

    !
    ! Initialize file names and the file type
    !
    call obsf_setupFileNames()
    call obsf_determineFileType(obsFileType)

    !
    ! Determine if obsFiles are split
    !
    if ( obsFileType == 'OBSDB' .or. obsFileType == 'BURP' .or.  &
         obsFileType == 'SQLITE') then
      obsFilesSplit = .true.
    else
      call rti_abort('obsf_setup: invalid observation file type: ' // trim(obsFileType))
    end if

    !
    ! Do some setup of observation files
    !
    if ( obsFileType == 'BURP' ) then
      call brpf_getDateStamp( dateStamp_out, obsf_fileName(1) )
    else if ( obsFileType == 'OBSDB' ) then
      call odbf_getDateStamp( dateStamp_out, obsf_fileName(1) )
    else if ( obsFileType == 'SQLITE' ) then
      call sqlf_getDateStamp( dateStamp_out, obsf_fileName(1) )
    else
      dateStamp_out = -1
    end if

    initialized = .true.

  end subroutine obsf_setup

  !--------------------------------------------------------------------------
  ! obsf_filesSplit
  !--------------------------------------------------------------------------
  function obsf_filesSplit() result(obsFilesSplit_out)
    implicit none

    ! Result:
    logical :: obsFilesSplit_out

    if ( .not.initialized ) call rti_abort('obsf_filesSplit: obsFiles_mod not initialized!')

    obsFilesSplit_out = obsFilesSplit

  end function obsf_filesSplit

  !--------------------------------------------------------------------------
  ! obsf_readFiles
  !--------------------------------------------------------------------------
  subroutine obsf_readFiles(obsSpaceData)
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData

    ! Locals:
    integer :: fileIndex, fileIndexMpiLocal, numHeaders, numBodies
    integer :: numHeaderBefore, numBodyBefore, numHeaderRead, numBodyRead
    character(len=fileTypeLen)        :: obsFileType
    character(len=maxLengthFilename)  :: fileName
    character(len=ram_fullPathLength) :: fileNamefull
    character(len=familyTypeLen)      :: obsFamilyType
    logical :: fileExists

    if ( .not.initialized ) call rti_abort('obsf_readFiles: obsFiles_mod not initialized!')

    ! for every splitted file, the file type is defined separately
    do fileIndex = 1, obsf_numMpiUniqueList

      fileName = trim(obsf_baseFileNameMpiUniqueList(fileIndex)) // '_' // trim(obsf_myIdExt)
      obsFamilyType = obsf_familyTypeMpiUniqueList(fileIndex)
      obsFileType = obsf_fileTypeMpiUniqueList(fileIndex)
      fileNameFull = ram_fullWorkingPath(fileName,noAbort_opt=.true.)
      inquire(file=trim(fileNameFull),exist=fileExists)

      if (fileExists) then
        ! get fileIndex on mpi local
        do fileIndexMpiLocal = 1, obsf_nfiles
          if (trim(obsf_fileName(fileIndexMpiLocal)) == fileNamefull .and. &
              trim(obsf_familyType(fileIndexMpiLocal)) == obsFamilyType) then
            exit
          end if
        end do

        if ( obsFileType == 'BURP' )   then
          ! Add extra bias correction elements to conventional and TO files
          ! Bias correction elements for AI are added at the derivate file stage
          if ( obsFamilyType == 'TO' ) then
            call brpr_addElementsToBurp(fileNameFull, obsFamilyType, beSilent_opt=.false.)
          else
            if ( bcc_biasActive(obsFamilyType) ) then
              call brpr_addElementsToBurp(fileNameFull, obsFamilyType, beSilent_opt=.false.)
            end if
          end if

          numHeaderBefore = obs_numHeader(obsSpaceData)
          numBodyBefore = obs_numBody(obsSpaceData)
          call brpf_readFile( obsSpaceData, fileNameFull, obsFamilyType, fileIndexMpiLocal )
          numHeaders = obs_numHeader(obsSpaceData)
          numBodies = obs_numBody(obsSpaceData)
          numHeaderRead = numHeaders - numHeaderBefore
          numBodyRead = numBodies - numBodyBefore
        end if
        if ( obsFileType == 'SQLITE' ) then
          call sqlf_readFile(obsSpaceData, fileNameFull, obsFamilyType, fileIndexMpiLocal)
        end if
        if ( obsFileType == 'OBSDB' ) then
          call odbf_readFile(obsSpaceData, fileNameFull, obsFamilyType, fileIndexMpiLocal)
        end if
      else
        numHeaderRead = 0
        numBodyRead = 0
      end if ! if (fileExists)

      if (obsFileType == 'BURP') then
        call setHeadBodyPrimaryKeyColumns(obsSpaceData, numHeaderRead, numBodyRead)
      end if

    end do

    ! abort if NAMTOV does not exist but there are radiance observation files
    if ( .not. utl_isNamelistPresent('NAMTOV','./flnml') .and. &
        any(obsf_familyType(:) == 'TO') ) then
      call rti_abort('obsf_readFiles: Namelist block NAMTOV is missing but there are radiance observation files')
    end if

    ! initialize OBS_HIND for each observation
    call obs_sethind(obsSpaceData)

  end subroutine obsf_readFiles

  !--------------------------------------------------------------------------
  ! obsf_writeFiles
  !--------------------------------------------------------------------------
  subroutine obsf_writeFiles( obsSpaceData, HXens_mpiglobal_opt, asciDumpObs_opt, writeDiagFiles_opt, ensObs_opt)
    implicit none

    ! Arguments:
    type(struct_obs),           intent(inout) :: obsSpaceData
    real(8),          optional, intent(in)    :: HXens_mpiglobal_opt(:,:)
    logical,          optional, intent(in)    :: asciDumpObs_opt
    logical,          optional, intent(in)    :: writeDiagFiles_opt
    type(struct_eob), optional, intent(in)    :: ensObs_opt

    ! Locals:
    integer           :: fileIndex, ierr, baseNameIndexBeg
    character(len=maxLengthFilename) :: baseNameNoPrefix, baseName, fullName, fullNameWithPath, fileNameDir
    character(len=256):: obsDirectory
    character(len=fileTypeLen) :: obsFileType
    character(len=10) :: sfFileName

    ! Namelist variables:
    logical :: lwritediagsql ! choose to write 'diag' sqlite observation files
    logical :: onlyAssimObs  ! choose to not include unassimilated obs in 'diag' sqlite files
    logical :: addFSOdiag    ! choose to include FSO column in body table
    logical :: addFSRdiag    ! choose to include FSR column in body table
    logical :: writeObsDb    ! write obDB file from scratch

    namelist /namwritediag/ lwritediagsql, onlyAssimObs, addFSOdiag, addFSRdiag, writeObsDb

    call rti_tmg_start(10,'--Observations')

    if ( .not.initialized ) call rti_abort('obsf_writeFiles: obsFiles_mod not initialized!')

    call obsf_determineFileType(obsFileType)

    lwritediagsql = .false.
    onlyAssimObs = .false.
    addFSOdiag = .false.
    addFSRdiag = .false.
    writeObsDb = .false.

    if ( .not. utl_isNamelistPresent('namwritediag','./flnml') ) then
      if (mmpi_myid == 0) then
        write(*,*) 'namwritediag is missing in the namelist. The default values will be taken'
      end if
    else
      ! read in the namelist namwritediag
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml,nml=namwritediag,iostat=ierr)
      if (ierr /= 0) call rti_abort('obsf_writeFiles: Error reading namelist')
      call rti_tmg_stop(181)
    end if

    if (addFSOdiag .and. addFSRdiag) then
      call rti_abort('obsf_writeFiles: both addFSOdiag and addFSRdiag are set to .true., which is not supported.')
    end if

    if (mmpi_myid == 0) write(*,nml = namwritediag)
    if (present(writeDiagFiles_opt)) then
      lwritediagsql = lwritediagsql .and. writeDiagFiles_opt
    end if

    if ( obsFileType == 'BURP' .or. obsFileType == 'OBSDB' .or. &
         obsFileType == 'SQLITE' ) then

      if (trim(obsFileMode) == 'analysis') call ovt_transformResiduals(obsSpaceData, obs_oma)
      if (trim(obsFileMode) /= 'prepcma' .and. trim(obsFileMode) /= 'thinning') then
        call ovt_transformResiduals(obsSpaceData, obs_omp)
      end if
      if (trim(obsFileMode) == 'analysis' .or. trim(obsFileMode) == 'FSO') call obsu_setassflg(obsSpaceData)
      if (trim(obsFileMode) /= 'prepcma' .and. trim(obsFileMode) /= 'thinning') then
        call obsu_updateSourceVariablesFlag(obsSpaceData)
      end if
      if (trim(obsFileMode) /= 'prepcma') call ovt_transformResiduals(obsSpaceData, obs_omp)
      if (trim(obsFileMode) /= 'prepcma') call obsu_updateSourceVariablesFlag(obsSpaceData)

      do fileIndex = 1, obsf_nfiles
        call obsf_determineSplitFileType( obsFileType, obsf_fileName(fileIndex) )

        if ( obsFileType == 'BURP'   ) then
          call brpf_updateFile( obsSpaceData, obsf_fileName(fileIndex), obsf_familyType(fileIndex), &
                                fileIndex )
        else if ( obsFileType == 'OBSDB' ) then
          call odbf_updateFile( obsSpaceData, obsf_fileName(fileIndex), &
                                obsf_familyType(fileIndex), fileIndex )
        else if ( obsFileType == 'SQLITE' ) then
          call sqlf_updateFile( obsSpaceData, obsf_fileName(fileIndex), &
                                obsf_familyType(fileIndex), fileIndex )
        end if
      end do

      if ( present(HXens_mpiglobal_opt) .and. mmpi_myid == 0 ) then
        call obsf_writeHX(obsSpaceData, HXens_mpiglobal_opt)
      end if

      ! write obsDB files in the same directory with odb prefix
      if (writeObsDb) then
        fileNameDir = trim(ram_getRamDiskDir())
        if (fileNameDir == ' ') then
          write(*,*) 'obsf_writeFiles: WARNING! Writing obsDB to current working path ' // &
                     'instead of ramdisk'
        end if

        if (obsf_filesSplit()) call mmpi_barrier

        ! update obsDB files
        do fileIndex = 1, obsf_nfiles
          fullName = trim(obsf_fileName(fileIndex))
          baseNameIndexBeg = index(fullName,'/',back=.true.)

          obsDirectory = 'obs'

          ! change the prefix to odb
          baseNameNoPrefix = fullName(baseNameIndexBeg+1+3:)
          baseName = 'odb' // trim(baseNameNoPrefix)

          fullNameWithPath = trim(fileNameDir) // trim(obsDirectory) // '/'//trim(baseName)

          call odbf_updateFile(obsSpaceData, fullNameWithPath, &
                               obsf_familyType(fileIndex), fileIndex)
        end do
      end if

    end if

    if ( index(obsf_getFileName('SF'), 'sfc') > 0 ) then
      sfFileName = 'sfc'
    else
      sfFileName = 'sf'
    end if

    call rti_tmg_start(15,'----WriteDiagFiles')
    if (lwritediagsql) then
      call diaf_writeAllSqlDiagFiles(obsSpaceData, sfFileName, onlyAssimObs, &
                                     addFSOdiag, addFSRdiag, ensObs_opt=ensObs_opt)
    end if
    call rti_tmg_stop(15)

    if ( present(asciDumpObs_opt) ) then
      if ( asciDumpObs_opt ) then
        if ( obsFileType == 'BURP' .or. obsFileType == 'OBSDB' .or.  &
             obsFileType == 'SQLITE' .or. mmpi_myid == 0   ) then
          ! all processors write to files only for BURP, OBSDB and SQLITE
          call obsf_writeAsciDump(obsSpaceData)
        end if
      end if
    end if

    call rti_tmg_stop(10)

  end subroutine obsf_writeFiles

  !--------------------------------------------------------------------------
  ! obsf_cleanObsFiles
  !--------------------------------------------------------------------------
  subroutine obsf_cleanObsFiles()
    implicit none

    ! Locals:
    integer                    :: fileIndex
    character(len=fileTypeLen) :: obsFileType

    if ( .not.initialized ) call rti_abort('obsf_cleanObsFiles: obsFiles_mod not initialized!')

    call obsf_determineFileType(obsFileType)

    if ( obsFileType /= 'BURP' .and. obsFileType /= 'OBSDB' .and.  &
         obsFileType /= 'SQLITE' ) then
      write(*,*) 'obsf_cleanObsFiles: obsFileType=', obsFileType, &
                ' is not BURP, OBSDB nor SQLITE. Return.'
      return
    end if

    call rti_tmg_start(23, '----ObsFileClean')

    do fileIndex = 1, obsf_nfiles
      call obsf_determineSplitFileType( obsFileType, obsf_fileName(fileIndex) )

      if ( obsFileType == 'BURP' ) then
        call brpr_burpClean( obsf_fileName(fileIndex), obsf_familyType(fileIndex) )
      else if ( obsFileType == 'OBSDB' ) then
        call odbf_clean( obsf_fileName(fileIndex), obsf_familyType(fileIndex) )
      else if ( obsFileType == 'SQLITE' ) then
        call sqlf_cleanFile( obsf_fileName(fileIndex), obsf_familyType(fileIndex) )
      end if
    end do

    call rti_tmg_stop(23)

  end subroutine obsf_cleanObsFiles

  !--------------------------------------------------------------------------
  ! obsf_writeHX
  !--------------------------------------------------------------------------
  subroutine obsf_writeHX(obsSpaceData, HXens_mpiglobal)
    implicit none

    ! Arguments:
    type(struct_obs), intent(in) :: obsSpaceData
    real(8),          intent(in) :: HXens_mpiglobal(:,:)

    ! Locals:
    integer :: unitHX, ierr, headerIndex
    character(len=10) :: fileNameHX

    write(*,*) 'obsf_writeHX: Starting'

    fileNameHX     = 'cmahxout'
    unitHX = 0
    ierr = fnom(unitHX, fileNameHX, 'FTN+SEQ+UNF+R/W', 0)

    do headerIndex = 1, obs_numHeader(obsSpaceData)

      call obs_write_hx(obsSpaceData, HXens_mpiglobal, headerIndex, unitHX)

    enddo

    ierr = fclos(unitHX)

  end subroutine obsf_writeHX

  !--------------------------------------------------------------------------
  ! obsf_writeAsciDump
  !--------------------------------------------------------------------------
  subroutine obsf_writeAsciDump(obsSpaceData)
    implicit none

    ! Arguments:
    type(struct_obs), intent(in) :: obsSpaceData

    ! Locals:
    character(len=25) :: fileNameAsciDump
    integer :: unitAsciDump, ierr
    character(len=4)    :: myIdxStr, myIdyStr
    character(len=9)    :: myIdStr

    write(*,*) 'obsf_writeAsciDump: Starting'

    ! determine the file name depending on if obs data is mpi local or global
    if ( obs_mpiLocal(obsSpaceData) ) then
      ! separate file per mpi task
      write(myIdyStr,'(I4.4)') (mmpi_myidy + 1)
      write(myIdxStr,'(I4.4)') (mmpi_myidx + 1)
      myIdStr  = trim(myIdxStr) // '_' // trim(myIdyStr)
      fileNameAsciDump = 'obsout_asci_' // trim(myIdStr)
    else
      ! only task 0 write the global data
      if ( mmpi_myid > 0 ) return
      fileNameAsciDump = 'obsout_asci'
    end if

    write(*,*) 'obsf_writeAsciDump: writing to file : ', fileNameAsciDump
    unitAsciDump = 0
    ierr = fnom(unitAsciDump, fileNameAsciDump, 'FTN+SEQ+FMT+R/W', 0)
    call obs_print(obsSpaceData,unitAsciDump)
    ierr = fclos(unitAsciDump)

  end subroutine obsf_writeAsciDump

  !--------------------------------------------------------------------------
  ! obsf_setupFileNames
  !--------------------------------------------------------------------------
  subroutine obsf_setupFileNames()
    implicit none

    ! Locals:
    character(len=20) :: namePrefix(maxNumObsfiles)
    character(len=2) :: familyName(maxNumObsfiles)
    character(len=4) :: myIdxStr, myIdyStr
    character(len=256):: obsDirectory
    character(len=maxLengthFilename)  :: fileName, baseFileName  ! the length should be more than
                                                                 ! len(obsDirectory)+1+len(namePrefix)+1+len(obsf_myIdExt)
    character(len=maxLengthFilename)  :: baseFileNameList(maxNumObsfiles)
    character(len=fileTypeLen)        :: fileTypeList(maxNumObsfiles)
    character(len=fileTypeLen)        :: obsFileType
    character(len=ram_fullPathLength) :: fileNamefull
    logical :: fileExists
    integer :: fileIndex, ierr
    namelist /namObsNameFamily/ namePrefix, familyName

    write(myIdyStr,'(I4.4)') (mmpi_myidy + 1)
    write(myIdxStr,'(I4.4)') (mmpi_myidx + 1)
    obsf_myIdExt  = trim(myIdxStr) // '_' // trim(myIdyStr)

    namePrefix(:)=''
    ! Default values
    ! file names only for burp
    namePrefix( 1)  = 'brptov'
    namePrefix( 2)  = 'obstov'
    namePrefix( 3)  = 'brpssmis'
    namePrefix( 4)  = 'obsssmis'
    namePrefix( 5)  = 'brpairs'
    namePrefix( 6)  = 'obsairs'
    namePrefix( 7)  = 'brpto_amsua'
    namePrefix( 8)  = 'obsto_amsua'
    namePrefix( 9)  = 'brpto_amsua_allsky'
    namePrefix(10)  = 'obsto_amsua_allsky'
    namePrefix(11)  = 'brpto_amsub'
    namePrefix(12)  = 'obsto_amsub'
    namePrefix(13)  = 'brpto_amsub_allsky'
    namePrefix(14)  = 'obsto_amsub_allsky'
    namePrefix(15)  = 'brpcsr'
    namePrefix(16)  = 'obscsr'
    namePrefix(17)  = 'brpiasi'
    namePrefix(18)  = 'obsiasi'
    namePrefix(19)  = 'brpatms'
    namePrefix(20)  = 'obsatms'
    namePrefix(21)  = 'brpatms_allsky'
    namePrefix(22)  = 'obsatms_allsky'
    namePrefix(23)  = 'brpcris'
    namePrefix(24)  = 'obscris'
    namePrefix(25)  = 'brpcrisfsr'
    namePrefix(26)  = 'obscrisfsr'
    namePrefix(27)  = 'brpcrisfsr1'
    namePrefix(28)  = 'obscrisfsr1'
    namePrefix(29)  = 'brpcrisfsr2'
    namePrefix(30)  = 'obscrisfsr2'
    namePrefix(31)  = 'brpcrisfsr3'
    namePrefix(32)  = 'obscrisfsr3'
    namePrefix(33)  = 'brpcrisfsr4'
    namePrefix(34)  = 'obscrisfsr4'
    namePrefix(35)  = 'obsmwhs2'
    namePrefix(36)  = 'brpmwhs2'
    namePrefix(37)  = 'brpuan'
    namePrefix(38)  = 'brpuas'
    namePrefix(39)  = 'brpai'
    namePrefix(40)  = 'brpain'
    namePrefix(41)  = 'brpais'
    namePrefix(42)  = 'brpaie'
    namePrefix(43)  = 'brpaiw'
    namePrefix(44)  = 'brpsfc'
    namePrefix(45)  = 'brpsf'
    namePrefix(46)  = 'brpsw'
    namePrefix(47)  = 'brpswgoes9'
    namePrefix(48)  = 'brpswgoese'
    namePrefix(49)  = 'brpswgoesw'
    namePrefix(50)  = 'brpswmodis'
    namePrefix(51)  = 'brpswmtsate'
    namePrefix(52)  = 'brpswmtsatw'
    namePrefix(53)  = 'brpgo'
    namePrefix(54)  = 'brpsc'
    namePrefix(55)  = 'brppr'
    namePrefix(56)  = 'brpro'
    namePrefix(57)  = 'brphum'
    namePrefix(58)  = 'brpsat'
    namePrefix(59)  = 'brpssm'
    namePrefix(60)  = 'brpgp'
    namePrefix(61)  = 'brpch'
    namePrefix(62)  = 'brpua'
    ! new general file names for burp and sqlite
    namePrefix(63)  = 'obsua'
    namePrefix(64)  = 'obsuan'
    namePrefix(65)  = 'obsuas'
    namePrefix(66)  = 'obsai'
    namePrefix(67)  = 'obsain'
    namePrefix(68)  = 'obsais'
    namePrefix(69)  = 'obsaie'
    namePrefix(70)  = 'obsaiw'
    namePrefix(71)  = 'obssfc'
    namePrefix(72)  = 'obssf'
    namePrefix(73)  = 'obssw'
    namePrefix(74)  = 'obsswgoes9'
    namePrefix(75)  = 'obsswgoese'
    namePrefix(76)  = 'obsswgoesw'
    namePrefix(77)  = 'obsswmodis'
    namePrefix(78)  = 'obsswmtsate'
    namePrefix(79)  = 'obsswmtsatw'
    namePrefix(80)  = 'obsgo'
    namePrefix(81)  = 'obssc'
    namePrefix(82)  = 'obspr'
    namePrefix(83)  = 'obsro'
    namePrefix(84)  = 'obshum'
    namePrefix(85)  = 'obssat'
    namePrefix(86)  = 'obsssm'
    namePrefix(87)  = 'obsgp'
    namePrefix(88)  = 'obsch'
    namePrefix(89)  = 'obsgl_ssmi'
    namePrefix(90)  = 'obsgl_ssmis'
    namePrefix(91)  = 'obsgl_amsr2'
    namePrefix(92)  = 'obsgl_ascat'
    namePrefix(93)  = 'obsgl_avhrr'
    namePrefix(94)  = 'obsgl_cisA'
    namePrefix(95)  = 'obsgl_cisI'
    namePrefix(96)  = 'obsgl_cisL'
    namePrefix(97)  = 'obsgl_cisR'
    namePrefix(98)  = 'cmaheader' ! file name for CMA format used by EnKF
    namePrefix(99)  = 'obsal'
    namePrefix(100) = 'obsradar'
    namePrefix(101) = 'obshydro'
    namePrefix(102) = 'obssarwinds'
    namePrefix(103) = 'obsgl_rcm'
    namePrefix(104) = 'obsos_insitu'   ! All In-situ SST for G6
    namePrefix(105) = 'obsos_avhrr'    ! AVHRR SST
    namePrefix(106) = 'obsos_amsr2'    ! AMSR2 SST
    namePrefix(107) = 'obsos_amsr3'    ! AMSR3 SST
    namePrefix(108) = 'obsos_viirs'    ! VIIRS SST
    namePrefix(109) = 'obsos_pseudo'   ! Pseudo foundation SST
    namePrefix(110) = 'obsos_slstr'    ! Sea and Land Surface Temperature Radiometer (SLSTR) SST
    namePrefix(111) = 'obsos_CO_PR_CT' ! Copernicus CORA 'PR': vertical profile, 'CT': CTD
    namePrefix(112) = 'obsos_CO_PR_GL' ! Copernicus CORA 'PR': vertical profile, 'GL': Gliders
    namePrefix(113) = 'obsos_CO_PR_ML' ! Copernicus CORA 'PR': vertical profile, 'ML': Mini loggers for fishery observations
    namePrefix(114) = 'obsos_CO_PR_PF' ! Copernicus CORA 'PR': vertical profile, 'PF': Argo profiles
    namePrefix(115) = 'obsos_CO_PR_SM' ! Copernicus CORA 'PR': vertical profile, 'SM': Sea mammals
    namePrefix(116) = 'obsos_CO_PR_TX' ! Copernicus CORA 'PR': vertical profile, 'TX': Thermistor chain data
    namePrefix(117) = 'obsos_CO_PR_XB' ! Copernicus CORA 'PR': vertical profile, 'XB': XBT, XCTD or MBT profiles
    namePrefix(118) = 'obsos_CO_TS_DB' ! Copernicus CORA 'TS': time series     , 'DB': Drifter buoys
    namePrefix(119) = 'obsos_CO_TS_FB' ! Copernicus CORA 'TS': time series     , 'FB': Ferry boxes
    namePrefix(120) = 'obsos_CO_TS_MO' ! Copernicus CORA 'TS': time series     , 'MO': Moorings
    namePrefix(121) = 'obsos_CO_TS_TG' ! Copernicus CORA 'TS': time series     , 'TG': Tide gauges
    namePrefix(122) = 'obsos_CO_TS_TS' ! Copernicus CORA 'TS': time series     , 'TS': Ship underway data, thermosalinograph
    namePrefix(123) = 'obssh_al_l3'    ! Altimetry Saral/AltiKa
    namePrefix(124) = 'obssh_c2n_l3'   ! Altimetry Criosat-2
    namePrefix(125) = 'obssh_j3_l3'    ! Altimetry Jason-3
    namePrefix(126) = 'obssh_s3a_l3'   ! Altimetry Sentinel-3A
    namePrefix(127) = 'obssh_s3b_l3'   ! Altimetry Sentinel-3B
    namePrefix(128) = 'obsgl_smos'     ! Sea ice thickness
    namePrefix(129) = 'obsgl_smap'     ! Sea ice thickness
    namePrefix(130) = 'obsgl_cryosat'  ! Sea ice thickness
    namePrefix(131) = 'obsgl_icesat'   ! Sea ice thickness
    namePrefix(132) = 'obsgl_amsr3'    ! Sea ice thickness

    familyName(:)   = ''
    familyName( 1)  = 'TO'
    familyName( 2)  = 'TO'
    familyName( 3)  = 'TO'
    familyName( 4)  = 'TO'
    familyName( 5)  = 'TO'
    familyName( 6)  = 'TO'
    familyName( 7)  = 'TO'
    familyName( 8)  = 'TO'
    familyName( 9)  = 'TO'
    familyName(10)  = 'TO'
    familyName(11)  = 'TO'
    familyName(12)  = 'TO'
    familyName(13)  = 'TO'
    familyName(14)  = 'TO'
    familyName(15)  = 'TO'
    familyName(16)  = 'TO'
    familyName(17)  = 'TO'
    familyName(18)  = 'TO'
    familyName(19)  = 'TO'
    familyName(20)  = 'TO'
    familyName(21)  = 'TO'
    familyName(22)  = 'TO'
    familyName(23)  = 'TO'
    familyName(24)  = 'TO'
    familyName(25)  = 'TO'
    familyName(26)  = 'TO'
    familyName(27)  = 'TO'
    familyName(28)  = 'TO'
    familyName(29)  = 'TO'
    familyName(30)  = 'TO'
    familyName(31)  = 'TO'
    familyName(32)  = 'TO'
    familyName(33)  = 'TO'
    familyName(34)  = 'TO'
    familyName(35)  = 'TO'
    familyName(36)  = 'TO'
    familyName(37)  = 'UA'
    familyName(38)  = 'UA'
    familyName(39)  = 'AI'
    familyName(40)  = 'AI'
    familyName(41)  = 'AI'
    familyName(42)  = 'AI'
    familyName(43)  = 'AI'
    familyName(44)  = 'SF'
    familyName(45)  = 'SF'
    familyName(46)  = 'SW'
    familyName(47)  = 'SW'
    familyName(48)  = 'SW'
    familyName(49)  = 'SW'
    familyName(50)  = 'SW'
    familyName(51)  = 'SW'
    familyName(52)  = 'SW'
    familyName(53)  = 'GO'
    familyName(54)  = 'SC'
    familyName(55)  = 'PR'
    familyName(56)  = 'RO'
    familyName(57)  = 'HU'
    familyName(58)  = 'ST'
    familyName(59)  = 'MI'
    familyName(60)  = 'GP'
    familyName(61)  = 'CH'
    familyName(62)  = 'UA'
    familyName(63)  = 'UA'
    familyName(64)  = 'UA'
    familyName(65)  = 'UA'
    familyName(66)  = 'AI'
    familyName(67)  = 'AI'
    familyName(68)  = 'AI'
    familyName(69)  = 'AI'
    familyName(70)  = 'AI'
    familyName(71)  = 'SF'
    familyName(72)  = 'SF'
    familyName(73)  = 'SW'
    familyName(74)  = 'SW'
    familyName(75)  = 'SW'
    familyName(76)  = 'SW'
    familyName(77)  = 'SW'
    familyName(78)  = 'SW'
    familyName(79)  = 'SW'
    familyName(80)  = 'GO'
    familyName(81)  = 'SC'
    familyName(82)  = 'PR'
    familyName(83)  = 'RO'
    familyName(84)  = 'HU'
    familyName(85)  = 'ST'
    familyName(86)  = 'MI'
    familyName(87)  = 'GP'
    familyName(88)  = 'CH'
    familyName(89)  = 'GL'
    familyName(90)  = 'GL'
    familyName(91)  = 'GL'
    familyName(92)  = 'GL'
    familyName(93)  = 'GL'
    familyName(94)  = 'GL'
    familyName(95)  = 'GL'
    familyName(96)  = 'GL'
    familyName(97)  = 'GL'
    familyName(98)  = 'XX' ! dummy family type for CMA, since it contains all families
    familyName(99)  = 'AL'
    familyName(100) = 'RA'
    familyName(101) = 'HY'
    familyName(102) = 'SF'
    familyName(103) = 'GL'
    familyName(104) = 'OS'
    familyName(105) = 'OS'
    familyName(106) = 'OS'
    familyName(107) = 'OS'
    familyName(108) = 'OS'
    familyName(109) = 'OS'
    familyName(110) = 'OS'
    familyName(111) = 'OS'
    familyName(112) = 'OS'
    familyName(113) = 'OS'
    familyName(114) = 'OS'
    familyName(115) = 'OS'
    familyName(116) = 'OS'
    familyName(117) = 'OS'
    familyName(118) = 'OS'
    familyName(119) = 'OS'
    familyName(120) = 'OS'
    familyName(121) = 'OS'
    familyName(122) = 'OS'
    familyName(123) = 'SH'
    familyName(124) = 'SH'
    familyName(125) = 'SH'
    familyName(126) = 'SH'
    familyName(127) = 'SH'
    familyName(128) = 'GL'
    familyName(129) = 'GL'
    familyName(130) = 'GL'
    familyName(131) = 'GL'
    familyName(132) = 'GL'

    call rti_tmg_start(181,'low-level--readNML')
    read(utl_flnml, nml=namObsNameFamily, iostat=ierr)
    if (ierr /= 0 .and. mmpi_myid == 0) then
      write(*,*) 'obsf_setupFileNames: Namelist block namObsNameFamily is missing in the namelist.'
      write(*,*) '                     The default values will be taken.'
    end if
    call rti_tmg_stop(181)
    if (mmpi_myid == 0) write(*, nml = namObsNameFamily)

    obsDirectory = 'obs'

    obsf_nfiles = 0
    obsf_fileName(1) = 'DUMMY_FILE_NAME'
    baseFileNameList(:) = ''
    fileTypeList(:) = ''

    do fileIndex = 1, maxNumObsfiles

      if(namePrefix(fileIndex) == '') exit

      baseFileName = trim(obsDirectory) // '/' // trim(namePrefix(fileIndex))
      fileName = trim(baseFileName) // '_' // trim(obsf_myIdExt)
      fileNameFull = ram_fullWorkingPath(fileName,noAbort_opt=.true.)
      inquire(file=trim(fileNameFull),exist=fileExists)

      if (.not. fileExists ) then
        fileName=trim(baseFileName)
        fileNameFull = ram_fullWorkingPath(fileName, noAbort_opt=.true.)
        inquire(file=trim(fileNameFull), exist=fileExists)
      end if

      if ( fileExists ) then
        obsf_nfiles=obsf_nfiles + 1
        baseFileNameList(obsf_nfiles) = trim(baseFileName)
        obsf_fileName(obsf_nfiles) = fileNameFull
        obsf_familyType(obsf_nfiles) = familyName(fileIndex)

        call obsf_determineSplitFileType(obsFileType,fileNameFull)
        fileTypeList(obsf_nfiles) = obsFileType
      end if

    end do

    call setObsFilesMpiUniqueList(baseFileNameList,fileTypeList)

    write(*,*) ' '
    write(*,*)'obsf_setupFileNames: Number of observation files is :', obsf_nfiles
    write(*,*)'Type  Name '
    write(*,*)'----  ---- '
    do fileIndex = 1, obsf_nfiles
      write(*,'(1X,A2,1X,A120)') obsf_familyType(fileIndex), trim(obsf_fileName(fileIndex))
    end do

  end subroutine obsf_setupFileNames

  !--------------------------------------------------------------------------
  ! setObsFilesMpiUniqueList
  !--------------------------------------------------------------------------
  subroutine setObsFilesMpiUniqueList(baseFileNameList,fileTypeList)
    !
    ! :Purpose: Create a unique list of obs filenames/familyTypes across all mpi tasks.
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: baseFileNameList(:)
    character(len=*), intent(in) :: fileTypeList(:)

    ! Locals:
    integer :: fileIndex, fileIndex2, procIndex
    character(len=maxLengthFilename), allocatable :: baseFileNameListAllMpi(:,:)
    character(len=familyTypeLen), allocatable :: familyTypeListAllMpi(:,:)
    character(len=fileTypeLen), allocatable :: fileTypeListAllMpi(:,:)

    ! Communicate filenames across all mpi tasks
    allocate(baseFileNameListAllMpi(maxNumObsfiles,mmpi_nprocs))
    baseFileNameListAllMpi(:,:) = ''
    call mmpi_allGather(baseFileNamelist, baseFileNameListAllMpi, &
                        maxNumObsfiles)

    ! Communicate familyTypes across all mpi tasks
    allocate(familyTypeListAllMpi(maxNumObsfiles,mmpi_nprocs))
    familyTypeListAllMpi(:,:) = ''
    call mmpi_allGather(obsf_familyType, familyTypeListAllMpi, &
                        maxNumObsfiles)

    ! Communicate fileTypes across all mpi tasks
    allocate(fileTypeListAllMpi(maxNumObsfiles,mmpi_nprocs))
    fileTypeListAllMpi(:,:) = ''
    call mmpi_allGather(fileTypeList, fileTypeListAllMpi, &
                        maxNumObsfiles)

    ! Create a unique list of obs filenames/familytype across all mpi tasks without duplicates
    obsf_baseFileNameMpiUniqueList(:) = ''
    obsf_familyTypeMpiUniqueList(:) = ''
    obsf_fileTypeMpiUniqueList(:) = ''
    obsf_numMpiUniqueList = 1
    obsf_baseFileNameMpiUniqueList(obsf_numMpiUniqueList) = baseFileNameListAllMpi(1,1)
    obsf_familyTypeMpiUniqueList(obsf_numMpiUniqueList) = familyTypeListAllMpi(1,1)
    obsf_fileTypeMpiUniqueList(obsf_numMpiUniqueList) = fileTypeListAllMpi(1,1)
    do procIndex = 1, mmpi_nprocs
      loopFilename: do fileIndex = 1, maxNumObsfiles
        if (trim((baseFileNameListAllMpi(fileIndex,procIndex))) == '') cycle loopFilename

        ! cycle if filename already exists in the unique list
        do fileIndex2 = 1, obsf_numMpiUniqueList
          if (trim(obsf_baseFileNameMpiUniqueList(fileIndex2)) == &
              trim(baseFileNameListAllMpi(fileIndex,procIndex))) then
            cycle loopFilename
          end if
        end do

        ! add the filename to the unique list
        obsf_numMpiUniqueList = obsf_numMpiUniqueList + 1
        obsf_baseFileNameMpiUniqueList(obsf_numMpiUniqueList) = baseFileNameListAllMpi(fileIndex,procIndex)
        obsf_familyTypeMpiUniqueList(obsf_numMpiUniqueList) = familyTypeListAllMpi(fileIndex,procIndex)
        obsf_fileTypeMpiUniqueList(obsf_numMpiUniqueList) = fileTypeListAllMpi(fileIndex,procIndex)

      end do loopFilename
    end do

    write(*,*) 'setObsFilesMpiUniqueList: obsf_numMpiUniqueList=', obsf_numMpiUniqueList
    write(*,*) 'setObsFilesMpiUniqueList: familyType/fileType/filename in unique list:'
    write(*,'(1X,A10,1X,A10,1X,A60)') 'familyType', 'fileType', 'fileName'
    write(*,'(1X,A10,1X,A10,1X,A60)') '----------', '--------', '--------'
    do fileIndex = 1, obsf_numMpiUniqueList
      write(*,'(1X,A10,1X,A10,1X,A60)' ) trim(obsf_familyTypeMpiUniqueList(fileIndex)), &
                                        trim(obsf_fileTypeMpiUniqueList(fileIndex)), &
                                        trim(obsf_baseFileNameMpiUniqueList(fileIndex))
    end do

  end subroutine setObsFilesMpiUniqueList

  !--------------------------------------------------------------------------
  ! obsf_determineFileType
  !--------------------------------------------------------------------------
  subroutine obsf_determineFileType( obsFileType )
    implicit none

    ! Arguments:
    character(len=*), intent(out) :: obsFileType

    ! Locals:
    integer :: procID, all_nfiles(0:(mmpi_nprocs-1))
    logical :: fileExists

    call mmpi_allGather(obsf_nfiles, all_nfiles)
    fileExists = .false.
    procid_loop: do procID = 0, (mmpi_nprocs-1)
      if ( all_nfiles(procID) > 0 ) then
        fileExists = .true.
        exit procid_loop
      end if
    end do procid_loop

    if ( .not.fileExists ) then
      call rti_abort('obsf_determineFileType: No observation files found')
    end if

    write(*,*) 'obsf_determineFileType: read obs file that exists on mpi task id: ', procID

    if ( mmpi_myid == procID ) call obsf_determineSplitFileType( obsFileType, obsf_fileName(1) )

    call mmpi_bcast(obsFileType, procID_opt=procID)
    write(*,*) 'obsf_determineFileType: obsFileType = ', obsFileType

  end subroutine obsf_determineFileType

  !--------------------------------------------------------------------------
  ! obsf_determineSplitFileType
  !--------------------------------------------------------------------------
  subroutine obsf_determineSplitFileType( obsFileType, fileName )
    implicit none

    ! Arguments:
    character(len=*), intent(out) :: obsFileType
    character(len=*), intent(in)  :: fileName

    ! Locals:
    character(len=*), parameter :: obsDbTableName = 'Report'

    write(*,*) 'obsf_determineSplitFileType: read obs file: ', trim(fileName)

    obsFileType = trim(utl_fileType(fileName))
    if (.not. (trim(obsFileType) == 'BURP' .or. trim(obsFileType) == 'sqliteOrObsdb')) then
      write(*,*) 'obsf_determineSplitFileType: obsFileType=', obsFileType
      call rti_abort('obsf_determineSplitFileType: unknown obs file type')
    end if

    if (trim(obsFileType) == 'sqliteOrObsdb') then
      if (sqlu_sqlTableExists(fileName, obsDbTableName)) then
        obsFileType = 'OBSDB'
      else
        obsFileType = 'SQLITE'
      end if
    end if

    write(*,*) 'obsf_determineSplitFileType: obsFileType = ', obsFileType

  end subroutine obsf_determineSplitFileType

  !--------------------------------------------------------------------------
  ! obsf_getFileName
  !--------------------------------------------------------------------------
  function obsf_getFileName(obsfam,fileFound_opt) result(filename)
    !
    ! :Purpose: Returns the observations file name assigned to the calling processor.
    !           If the input family has more than one file, the first file found will
    !           be returned.
    !
    ! :Arguments:
    !           :obsfam: observation family name
    !           :found_opt: logical indicating if a file could be found for the family (optional)
    !
    implicit none

    ! Arguments:
    character(len=2),  intent(in)  :: obsfam
    logical, optional, intent(out) :: fileFound_opt
    ! Result:
    character(len=maxLengthFilename) :: filename ! file name of associated observations file

    ! Locals:
    integer :: numFound, ifile

    filename = ""
    numFound = 0

    do ifile=1,obsf_nfiles
       if (obsfam == obsf_familyType(ifile)) then
          filename = obsf_fileName(ifile)
          numFound = numFound + 1
          exit
       end if
    end do

    if (numFound == 0) then
      write(*,*) "obsf_getFileName: WARNING: File not found for obs family '" // trim(obsfam) // "'"
    end if
    if (numFound > 1) then
      write(*,*) "obsf_getFileName: WARNING: Multiple files found for obs family '" // trim(obsfam) // "'"
    end if

    if (present(fileFound_opt)) fileFound_opt = (numFound > 0)

  end function obsf_getFileName

  !--------------------------------------------------------------------------
  ! obsf_obsSubRead
  !--------------------------------------------------------------------------
  function obsf_obsSubRead( obsfam, stnid, varno, nlev, ndim, numColumns_opt, &
                            bkstp_opt, block_opt, match_nlev_opt, codtyp_opt ) result(obsdata)
    !
    ! :Purpose: Retrieves information for observations from observation files and returns the data
    !           in a struct_oss_obsdata object. Data will be retrieved for all nodes that have valid
    !           filenames for the specied observational family and combined into one struct_oss_obsdata
    !           if the observational files are split.
    !
    implicit none

    ! Arguments:
    character(len=*)          , intent(in) :: obsfam  ! observation family name
    character(len=*)          , intent(in) :: stnid   ! station ID of observation
    integer                   , intent(in) :: varno   ! BUFR code (if <=0, to search through all codes to obtain first between 10000 and 16000)
    integer                   , intent(in) :: nlev    ! number of levels in the observation
    integer                   , intent(in) :: ndim    ! number of dimensions for the retrieved data in each report
    integer,          optional, intent(in) :: numColumns_opt ! Number of columns (if different from nlev and for ndim=2; optional)
    integer,          optional, intent(in) :: bkstp_opt      ! bkstp number of requested block if BURP file type (optional)
    integer,          optional, intent(in) :: codtyp_opt(:)  ! Block type of requested block if BURP file type (optional)
                                                             ! Valid values are 'DATA', 'INFO', '3-D', and 'MRQR', indicated
                                                             ! by the two rightmost bits of bknat.
    logical,          optional, intent(in) :: match_nlev_opt ! Determines if the report matching criteria includes checking
                                                             ! if the report number of levels is the same as the input argument nlev (optional)
    character(len=4), optional, intent(in) :: block_opt      ! CODTYP list for search (optional)
    !Result
    type(struct_oss_obsdata)               :: obsdata ! struct_oss_obsdata object

    ! Locals:
    character(len=maxLengthFilename) :: filename
    logical                          :: fileFound
    character(len=fileTypeLen)       :: obsFileType

    filename = obsf_getFileName(obsfam,fileFound)

    if (fileFound) then
      call obsf_determineSplitFileType( obsFileType, filename )
      if (obsFileType=='BURP') then
        if (.not.present(block_opt)) &
          call rti_abort("obsf_obsSubRead: optional variable 'block_opt' is required for BURP observational files.")
        if (.not.present(numColumns_opt)) then
          obsdata = brpf_obsSubRead(filename,stnid,varno,nlev,ndim,block_opt,bkstp_opt=bkstp_opt, &
                    match_nlev_opt=match_nlev_opt,codtyp_opt=codtyp_opt)
        else
          obsdata = brpf_obsSubRead(filename,stnid,varno,nlev,ndim,block_opt,bkstp_opt=bkstp_opt, &
                    match_nlev_opt=match_nlev_opt,codtyp_opt=codtyp_opt,numColumns_opt=numColumns_opt)
        end if
      else
        call rti_abort("obsf_obsSubRead: Only BURP observational files currently supported.")
      end if

    else

      write(*,*) "obsf_obsSubRead: No observational files found for family '" // trim(obsfam) // "' for this node."

      if (obsf_filesSplit()) then
        ! Must allocate obsdata so that it is available from ALL processors when
        ! requiring of 'mmpi_allgather' via 'oss_obsdata_MPIallgather'.
        if (ndim == 1) then
          call oss_obsdata_alloc(obsdata,1,dim1=nlev)
        else
          call oss_obsdata_alloc(obsdata,1,dim1=nlev,dim2_opt=nlev)
        end if
        obsdata%nrep=0
        write(*,*) "obsf_obsSubRead: Setting empty struct_oss_obsdata object for this node."
      else
        call rti_abort("obsf_obsSubRead: Abort since files are not split.")
      end if
    end if

    if (obsf_filesSplit()) call oss_obsdata_MPIallgather(obsdata)

  end function obsf_obsSubRead

  !--------------------------------------------------------------------------
  ! obsf_obsSubUpdate
  !--------------------------------------------------------------------------
  function obsf_obsSubUpdate( obsdata, obsfam, varno, bkstp_opt, block_opt, multi_opt ) &
                           result(nrep_modified)
    ! :Purpose: Add or modify data in observational files from data stored
    !           in a struct_oss_obsdata object.
    !
    ! :Arguments:
    !           :obsdata: Input struct_oss_obsdata object for varno.
    !           :obsfam:  observation family name
    !           :varno:   BUFR descriptors. Number of elements must be
    !                     max(1,obsdata%dim2)
    !           :bkstp_opt: bkstp number of requested block if BURP file type (optional)
    !           :block_opt: block type of requested block if BURP file type (optional)
    !                       Valid values are 'DATA', 'INFO', '3-D', and 'MRQR', indicated
    !                       by the two rightmost bits of bknat.
    !           :multi_opt: Indicates if intended report are for 'UNI' or 'MULTI' level data (optional)
    !
    implicit none

    ! Arguments:
    type(struct_oss_obsdata),   intent(inout) :: obsdata   ! struct_oss_obsdata object
    character(len=*),           intent(in)    :: obsfam    ! Observation family name
    integer,                    intent(in)    :: varno(:)  ! BUFR code
    integer         , optional, intent(in)    :: bkstp_opt ! bkstp number of requested block if BURP file type (optional)
    character(len=4), optional, intent(in)    :: block_opt ! CODTYP list for search (optional)
    character(len=*), optional, intent(in)    :: multi_opt ! Indicates if report is 'UNI' or 'MULTI' (optional)
    ! Result:
    integer :: nrep_modified    ! Number of modified reports

    ! Locals:
    integer :: nrep_modified_global
    character(len=maxLengthFilename) :: filename
    logical                          :: fileFound
    character(len=fileTypeLen)       :: obsFileType

    filename = obsf_getFileName(obsfam,fileFound)

    if (fileFound) then
       if (obsf_filesSplit() .or. mmpi_myid == 0) then
          call obsf_determineSplitFileType( obsFileType, filename )
          if (obsFileType=='BURP') then
             if (.not.present(block_opt)) &
                  call rti_abort("obsf_obsSubUpdate: optional varaible 'block_opt' is required for BURP observational files.")
             nrep_modified = brpf_obsSubUpdate(obsdata,filename,varno,block_opt,bkstp_opt=bkstp_opt,multi_opt=multi_opt)
          else
             call rti_abort("obsf_obsSubUpdate: Only BURP observational files currently supported.")
          end if
       end if
    else
       write(*,*) "obsf_obsSubUpdate: No observational files found for family '" // trim(obsfam) // "' for this node."
    end if

    if (obsf_filesSplit()) then
       call mmpi_allReduce(nrep_modified, nrep_modified_global, mmpi_sum)
       nrep_modified = nrep_modified_global
    end if

  end function obsf_obsSubUpdate

  !--------------------------------------------------------------------------
  ! obsf_addCloudParametersAndEmissivity
  !--------------------------------------------------------------------------
  subroutine obsf_addCloudParametersAndEmissivity(obsSpaceData)
    !
    ! :Purpose: Loop on observation files to add cloud parameters and emissivity
    !
    implicit none

    ! Arguments:
    type(struct_obs),  intent(inout)  :: obsSpaceData

    ! Locals:
    integer                    :: fileIndex
    character(len=fileTypeLen) :: obsFileType

    ! If obs files not split and I am not task 0, then return
    if ( .not.obsf_filesSplit() .and. mmpi_myid /= 0 ) return

    do fileIndex = 1, obsf_nfiles

      call obsf_determineSplitFileType( obsFileType, obsf_fileName(fileIndex) )
      if ( trim(obsFileType) == 'SQLITE' )  then
        call sqlf_addCloudParametersandEmissivity(obsSpaceData, fileIndex, obsf_fileName(fileIndex))
      else if ( trim(obsFileType) == 'BURP' ) then
        call brpr_addCloudParametersandEmissivity(obsSpaceData, fileIndex, trim( obsf_fileName(fileIndex) ) )
      else if ( trim(obsFileType) == 'OBSDB' ) then
        ! The variables updated here for other file types are added/updated in ObsDb files using a
        ! seperate subroutine called odbf_updateMidasHeaderTable which is called when writing everything else.
        write(*,*) 'obsf_addCloudParametersAndEmissivity: obsDB files handled separately'
      else
        write(*,*) ' UNKNOWN FileType=',obsFileType
        call rti_abort("obsf_addCloudParametersAndEmissivity: Only BURP, OBSDB and SQLITE observational files supported.")
      end if
    end do

  end subroutine obsf_addCloudParametersAndEmissivity

  !--------------------------------------------------------------------------
  ! obsf_updateMissingObsFlags
  !--------------------------------------------------------------------------
  subroutine obsf_updateMissingObsFlags(obsSpaceData)
    !
    ! :Purpose: Loop on observation files to set missing observation flags to 2048
    !           For now, this is done for only ATMS and AMSUA
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsSpaceData

    ! Locals:
    integer                    :: fileIndex
    character(len=fileTypeLen) :: obsFileType
    logical                    :: toDataPresent
    integer                    :: headerIndex
    integer                    :: codtyp

    toDataPresent = .false.
    call obs_set_current_header_list(obsSpaceData,'TO')
    HEADER: do
      headerIndex = obs_getHeaderIndex(obsSpaceData)
    if (headerIndex < 0) exit HEADER
      codtyp = obs_headElem_i(obsSpaceData, OBS_ITY, headerIndex)
      if ( (tvs_isIdBurpInst(codtyp,'atms' )) .or. &
           (tvs_isIdBurpInst(codtyp,'amsua')) .or. &
           (tvs_isIdBurpInst(codtyp,'amsub')) .or. &
           (tvs_isIdBurpInst(codtyp,'mhs'  )) .or. &
           (tvs_isIdBurpInst(codtyp,'radianceclear'  )) ) then
        toDataPresent = .true.
      end if
    end do HEADER

    if ( .not. toDataPresent ) then
      write(*,*) 'WARNING: WILL NOT RUN obsf_updateMissingObsFlags since no ATMS or AMSUA, CSR, AMSUB, MHS'
      return
    end if

    ! If obs files not split and I am not task 0, then return
    if ( .not.obsf_filesSplit() .and. mmpi_myid /= 0 ) return

    FILELOOP: do fileIndex = 1, obsf_nfiles
      if ( obsf_familyType(fileIndex) /= 'TO' ) cycle FILELOOP
      write(*,*) 'INPUT FILE TO  obsf_updateMissingObsFlags = ', trim( obsf_fileName(fileIndex) )
      call obsf_determineSplitFileType( obsFileType, obsf_fileName(fileIndex) )
      if ( trim(obsFileType) /= 'BURP' ) then
        write(*,*) 'obsFileType = ',obsFileType
        write(*,*) 'obsf_updateMissingObsFlags: WARNING this s/r is currently only compatible with BURP files'
      else
        call brpr_updateMissingObsFlags( trim( obsf_fileName(fileIndex) ) )
      end if
    end do FILELOOP

  end subroutine obsf_updateMissingObsFlags

  !--------------------------------------------------------------------------
  ! obsf_copyObsDirectory
  !--------------------------------------------------------------------------
  subroutine obsf_copyObsDirectory(directoryInOut, direction)
    !
    ! :Purpose: Loop on observation files and copy each to and from
    !           the specified directory
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: directoryInOut
    character(len=*), intent(in) :: direction

    ! Locals:
    integer            :: status, fileIndex, baseNameIndexBeg
    character(len=200) :: baseName, fullName

    if (trim(direction) == 'TO') then
      ! Copy files TO the specified directory

      ! Create destination directory
      if (mmpi_myid == 0) status = clib_mkdir_r(trim(directoryInOut))
      if (obsf_filesSplit()) call mmpi_barrier

      ! If obs files not split and I am not task 0, then return
      if ( .not.obsf_filesSplit() .and. mmpi_myid /= 0 ) return

      do fileIndex = 1, obsf_nfiles
        fullName = trim( obsf_fileName(fileIndex) )
        baseNameIndexBeg = index(fullName,'/',back=.true.)
        baseName = fullName(baseNameIndexBeg+1:)
        write(*,*) 'obsf_copyObsDirectory: Copying file ', trim(baseName)
        status = utl_copyFile(fullName,trim(directoryInOut)//'/'//trim(baseName))
      end do

    else if (trim(direction) == 'FROM') then
      ! Copy files FROM the specified directory

      ! If obs files not split and I am not task 0, then return
      if ( .not.obsf_filesSplit() .and. mmpi_myid /= 0 ) return

      do fileIndex = 1, obsf_nfiles
        fullName = trim( obsf_fileName(fileIndex) )
        baseNameIndexBeg = index(fullName,'/',back=.true.)
        baseName = fullName(baseNameIndexBeg+1:)
        write(*,*) 'obsf_copyObsDirectory: Copying file ', trim(baseName)
        status = utl_copyFile(trim(directoryInOut)//'/'//trim(baseName),fullName)
        status = clib_remove(trim(directoryInOut)//'/'//trim(baseName))
      end do

      ! Remove the directory
      if (obsf_filesSplit()) call mmpi_barrier
      if (mmpi_myid == 0) status = clib_remove(trim(directoryInOut))

    else

      call rti_abort('obsf_copyObsDirectory: invalid value for direction')

    end if

  end subroutine obsf_copyObsDirectory

  !--------------------------------------------------------------------------
  ! setHeadBodyPrimaryKeyColumns
  !--------------------------------------------------------------------------
  subroutine setHeadBodyPrimaryKeyColumns(obsDat, numHeaderRead, numBodyRead)
    !
    ! :Purpose: Set header/body primary keys in obsSpaceData that
    !           will ensure unique values over all mpi tasks.
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsDat
    integer,          intent(in)    :: numHeaderRead
    integer,          intent(in)    :: numBodyRead

    ! Locals:
    integer    :: initialHeaderindex, initialBodyindex
    integer    :: numHeaders, numBodies
    integer    :: headerIndex, bodyIndex
    integer    :: headerIndexBegin, headerIndexEnd, bodyIndexBegin, bodyIndexEnd
    integer(8) :: headerPrimaryKey, bodyPrimaryKey
    integer, allocatable :: allNumHeaderRead(:), allNumBodyRead(:)

    write(*,*) 'setHeadBodyPrimaryKeyColumns: start'
    numHeaders = obs_numHeader(obsDat)
    numBodies = obs_numBody(obsDat)

    write(*,*) 'setHeadBodyPrimaryKeyColumns: numHeaders=', numHeaders, ', numBodies=', numBodies
    write(*,*) 'setHeadBodyPrimaryKeyColumns: numHeaderRead=', numHeaderRead, &
                ', numBodyRead=', numBodyRead

    allocate(allNumHeaderRead(mmpi_nprocs))
    allocate(allNumBodyRead(mmpi_nprocs))
    call mmpi_allGather(numHeaderRead, allNumHeaderRead)
    call mmpi_allGather(numBodyRead, allNumBodyRead)
    if (mmpi_myid > 0) then
      initialHeaderindex = sum(allNumHeaderRead(1:mmpi_myid))
      initialBodyindex = sum(allNumBodyRead(1:mmpi_myid))
    else
      initialHeaderindex = 0
      initialBodyindex = 0
    end if
    deallocate(allNumHeaderRead)
    deallocate(allNumBodyRead)

    write(*,*) 'setHeadBodyPrimaryKeyColumns: initialHeaderIndex=', initialHeaderindex , &
                ', initialBodyindex=', initialBodyindex

    headerIndexBegin = numHeaders - numHeaderRead + 1
    headerIndexEnd = numHeaders
    headerPrimaryKey = initialHeaderindex
    do headerIndex = headerIndexBegin, headerIndexEnd
      headerPrimaryKey = headerPrimaryKey + 1
      call obs_setHeadPrimaryKey(obsdat, headerIndex, headerPrimaryKey)
    end do

    bodyIndexBegin = numBodies - numBodyRead + 1
    bodyIndexEnd = numBodies
    bodyPrimaryKey = initialBodyindex
    do bodyIndex = bodyIndexBegin, bodyIndexEnd
      bodyPrimaryKey = bodyPrimaryKey + 1
      call obs_setBodyPrimaryKey(obsdat, bodyIndex, bodyPrimaryKey)
    end do

    write(*,*) 'setHeadBodyPrimaryKeyColumns: end'

  end subroutine setHeadBodyPrimaryKeyColumns

end module obsFiles_mod
