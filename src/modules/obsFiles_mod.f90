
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
  use message_mod

  implicit none
  save
  private

  ! Private module parameters
  integer, parameter :: maxNumObsfiles = 150
  integer, parameter :: maxNumAppendObsfiles = 15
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

  type struct_obsFilenameFamily
    character(len=20) :: basename
    character(len=2)  :: family
  end type struct_obsFilenameFamily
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
  subroutine obsf_writeFiles(obsSpaceData, HXens_mpiglobal_opt, asciDumpObs_opt, writeDiagFiles_opt, ensObs_opt)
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
    logical            :: writeObsDb    ! write obDB file from scratch

    namelist /namObsWrite/ writeObsDb

    call rti_tmg_start(10,'--Observations')

    if ( .not.initialized ) call rti_abort('obsf_writeFiles: obsFiles_mod not initialized!')

    call obsf_determineFileType(obsFileType)

    writeObsDb = .false.

    if ( .not. utl_isNamelistPresent('namObsWrite','./flnml') ) then
      if (mmpi_myid == 0) then
        write(*,*) 'namObsWrite is missing in the namelist. The default values will be taken'
      end if
    else
      ! read in the namelist namObsWrite
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml,nml=namObsWrite,iostat=ierr)
      if (ierr /= 0) call rti_abort('obsf_writeFiles: Error reading namelist')
      call rti_tmg_stop(181)
    end if

    if (mmpi_myid == 0) write(*,nml = namObsWrite)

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

      ! Add channel offset again to radiance observations to allow file update
      call tvs_removeOrAddChanOffset(obsSpaceData, addOffset=.true.)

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
    call diaf_writeAllSqlDiagFiles(obsSpaceData, sfFileName, &
                                   ensObs_opt=ensObs_opt, writeDiagFiles_opt=writeDiagFiles_opt)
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

    ! Remove channel offset again to radiance observations for any subsequent processing
    call tvs_removeOrAddChanOffset(obsSpaceData, addOffset=.false.)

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
    !
    ! :Purpose: Associate observation base filename containing type and platform
    !           to a its observation family.
    !
    !           Prefixes and families can be added through the namelist
    !           section `namObsFiles` following this format::
    !
    !             &namObsFiles
    !             !#                       basename             family
    !             appendFilenameFamily(1) = 'newobs1',            'TO'
    !             appendFilenameFamily(2) = 'newobs2',            'UA'
    !             appendFilenameFamily(3) = 'newobs3',            'SW'
    !             /
    !
    implicit none

    ! Locals:
    type(struct_obsFilenameFamily)    :: arrayFilenameFamily(maxNumObsfiles)
    type(struct_obsFilenameFamily)    :: appendFilenameFamily(maxNumAppendObsfiles)
    character(len=4)                  :: myIdxStr, myIdyStr
    character(len=256)                :: obsDirectory
    character(len=maxLengthFilename)  :: fileName, baseFileName  ! the length should be more than
                                                                 ! len(obsDirectory)+1+len(namePrefix)+1+len(obsf_myIdExt)
    character(len=maxLengthFilename)  :: baseFileNameList(maxNumObsfiles)
    character(len=fileTypeLen)        :: fileTypeList(maxNumObsfiles)
    character(len=fileTypeLen)        :: obsFileType
    character(len=ram_fullPathLength) :: fileNamefull
    logical :: fileExists
    integer :: fileIndex, ierr, numEntries, numToAppend
    namelist /namObsFiles/ appendFilenameFamily

    write(myIdyStr,'(I4.4)') (mmpi_myidy + 1)
    write(myIdxStr,'(I4.4)') (mmpi_myidx + 1)
    obsf_myIdExt  = trim(myIdxStr) // '_' // trim(myIdyStr)

    ! Default values
    arrayFilenameFamily(:)  = struct_obsFilenameFamily(basename=''                  ,family='')
    numEntries = 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='brptov'            ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='obstov'            ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='brpssmis'          ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='obsssmis'          ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='brpairs'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='obsairs'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='brpto_amsua'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='obsto_amsua'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)  = struct_obsFilenameFamily(basename='brpto_amsua_allsky',family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsto_amsua_allsky',family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpto_amsub'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsto_amsub'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpto_amsub_allsky',family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsto_amsub_allsky',family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpcsr'            ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obscsr'            ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpiasi'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsiasi'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpatms'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsatms'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpatms_allsky'    ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsatms_allsky'    ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpcris'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obscris'           ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpcrisfsr'        ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obscrisfsr'        ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpcrisfsr1'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obscrisfsr1'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpcrisfsr2'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obscrisfsr2'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpcrisfsr3'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obscrisfsr3'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpcrisfsr4'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obscrisfsr4'       ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsmwhs2'          ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpmwhs2'          ,family='TO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpuan'            ,family='UA')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpuas'            ,family='UA')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpai'             ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpain'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpais'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpaie'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpaiw'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpsfc'            ,family='SF')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpsf'             ,family='SF')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpsw'             ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpswgoes9'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpswgoese'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpswgoesw'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpswmodis'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpswmtsate'       ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpswmtsatw'       ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpgo'             ,family='GO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpsc'             ,family='SC')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brppr'             ,family='PR')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpro'             ,family='RO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brphum'            ,family='HU')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpsat'            ,family='ST')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpssm'            ,family='MI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpgp'             ,family='GP')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpch'             ,family='CH')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='brpua'             ,family='UA')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsua'             ,family='UA')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsuan'            ,family='UA')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsuas'            ,family='UA')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsai'             ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsain'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsais'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsaie'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsaiw'            ,family='AI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obssfc'            ,family='SF')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obssf'             ,family='SF')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obssw'             ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsswgoes9'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsswgoese'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsswgoesw'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsswmodis'        ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsswmtsate'       ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsswmtsatw'       ,family='SW')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgo'             ,family='GO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obssc'             ,family='SC')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obspr'             ,family='PR')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsro'             ,family='RO')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obshum'            ,family='HU')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obssat'            ,family='ST')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsssm'            ,family='MI')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgp'             ,family='GP')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsch'             ,family='CH')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_ssmi'        ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_ssmis'       ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_amsr2'       ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_ascat'       ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_avhrr'       ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_cisA'        ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_cisI'        ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_cisL'        ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsgl_cisR'        ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='cmaheader'         ,family='XX')  ! dummy family type for CMA, since it contains all families
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries) = struct_obsFilenameFamily(basename='obsal'             ,family='AL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsradar'          ,family='RA')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obshydro'          ,family='HY')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssarwinds'       ,family='SF')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsgl_rcm'         ,family='GL')
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_insitu'      ,family='OS') ! All In-situ SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_avhrr'       ,family='OS') ! AVHRR SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_amsr2'       ,family='OS') ! AMSR2 SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_amsr3'       ,family='OS') ! AMSR3 SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_viirs'       ,family='OS') ! VIIRS SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_pseudo'      ,family='OS') ! Pseudo foundation SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_slstr'       ,family='OS') ! Sea and Land Surface Temperature Radiometer (SLSTR) SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_PR_CT'    ,family='OS') ! Copernicus CORA 'PR': vertical profile, 'CT': CTD
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_PR_GL'    ,family='OS') ! Copernicus CORA 'PR': vertical profile, 'GL': Gliders
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_PR_ML'    ,family='OS') ! Copernicus CORA 'PR': vertical profile, 'ML': Mini loggers for fishery observations
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_PR_PF'    ,family='OS') ! Copernicus CORA 'PR': vertical profile, 'PF': Argo profiles
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_PR_SM'    ,family='OS') ! Copernicus CORA 'PR': vertical profile, 'SM': Sea mammals
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_PR_TX'    ,family='OS') ! Copernicus CORA 'PR': vertical profile, 'TX': Thermistor chain data
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_PR_XB'    ,family='OS') ! Copernicus CORA 'PR': vertical profile, 'XB': XBT, XCTD or MBT profiles
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_TS_DB'    ,family='OS') ! Copernicus CORA 'TS': time series     , 'DB': Drifter buoys
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_TS_FB'    ,family='OS') ! Copernicus CORA 'TS': time series     , 'FB': Ferry boxes
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_TS_MO'    ,family='OS') ! Copernicus CORA 'TS': time series     , 'MO': Moorings
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_TS_TG'    ,family='OS') ! Copernicus CORA 'TS': time series     , 'TG': Tide gauges
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsos_CO_TS_TS'    ,family='OS') ! Copernicus CORA 'TS': time series     , 'TS': Ship underway data, thermosalinograph
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssh_al_l3'       ,family='SH') ! Altimetry Saral/AltiKa
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssh_c2n_l3'      ,family='SH') ! Altimetry Criosat-2
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssh_j3_l3'       ,family='SH') ! Altimetry Jason-3
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssh_s3a_l3'      ,family='SH') ! Altimetry Sentinel-3A
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssh_s3b_l3'      ,family='SH') ! Altimetry Sentinel-3B
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsgl_smos'        ,family='GL') ! Sea ice thickness
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsgl_smap'        ,family='GL') ! Sea ice thickness
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsgl_cryosat'     ,family='GL') ! Sea ice thickness
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsgl_icesat'      ,family='GL') ! Sea ice thickness
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obsgl_amsr3'       ,family='GL') ! Sea ice thickness
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssst_insitu'     ,family='OS') ! G6 All In-situ SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssst_avhrr'      ,family='OS') ! G6 AVHRR SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssst_amsr2'      ,family='OS') ! G6 AMSR2 SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssst_amsr3'      ,family='OS') ! G6 AMSR3 SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssst_viirs'      ,family='OS') ! G6 VIIRS SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssst_pseudo'     ,family='OS') ! G6 Pseudo foundation SST
    numEntries = numEntries + 1
    arrayFilenameFamily(numEntries)= struct_obsFilenameFamily(basename='obssst_slstr'      ,family='OS') ! G6 SLSTR SST

    appendFilenameFamily(:)  = struct_obsFilenameFamily(basename='',family='')
    numToAppend = 0
    call rti_tmg_start(181,'low-level--readNML')
    read(utl_flnml, nml=namObsFiles, iostat=ierr)
    if (ierr /= 0) then
      call msg('obsf_setupFileNames', 'Namelist block namObsFiles is not present in the namelist.', &
               mpiAll_opt=.false.)
    else
      ! count the number of elements
      do fileIndex = 1, maxNumAppendObsfiles
        if (appendFilenameFamily(fileIndex)%basename /= '') then
          numToAppend = numToAppend + 1
        else
          exit
        end if
      end do
      if (numToAppend + numEntries > maxNumObsfiles) then
        call rti_abort('obsf_setupFileNames: too much entries to append!')
      end if
      ! 2nd pass to append entries
      do fileIndex = 1, numToAppend
        arrayFilenameFamily(numEntries + fileIndex) = appendFilenameFamily(fileIndex)
      end do
    end if
    call rti_tmg_stop(181)
    call msg('obsf_setupFileNames', 'Observation files basenames and families:', mpiAll_opt=.false.)
    if (mmpi_myid == 0) then
      do fileIndex = 1, numEntries + numToAppend
        write(*,'(4X,A20,I3,A4,A20,2X,A2)') 'arrayFilenameFamily(',fileIndex, ') = ', &
          arrayFilenameFamily(fileIndex)%basename, arrayFilenameFamily(fileIndex)%family
      end do
    end if

    obsDirectory = 'obs'

    obsf_nfiles = 0
    obsf_fileName(1) = 'DUMMY_FILE_NAME'
    baseFileNameList(:) = ''
    fileTypeList(:) = ''

    do fileIndex = 1, maxNumObsfiles

      if(arrayFilenameFamily(fileIndex)%basename == '') exit

      baseFileName = trim(obsDirectory) // '/' // trim(arrayFilenameFamily(fileIndex)%basename)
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
        obsf_familyType(obsf_nfiles) = arrayFilenameFamily(fileIndex)%family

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
    character(len=*), contiguous, intent(in) :: baseFileNameList(:)
    character(len=*), contiguous, intent(in) :: fileTypeList(:)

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
