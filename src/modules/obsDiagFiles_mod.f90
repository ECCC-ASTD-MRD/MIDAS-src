
module obsDiagFiles_mod
  ! MODULE obsDiagFiles_mod (prefix='diaf' category='3. Observation input/output')
  !
  !:Purpose:  To write the "diag" format SQLITE observation files. Data is stored in
  !           obsSpaceData object.
  !
  use midasMpi_mod
  use fSQLite
  use codePrecision_mod
  use mathPhysConstants_mod
  use obsSpaceData_mod
  use utilities_mod
  use runtimeInfo_mod
  use ramDisk_mod
  use tovs_mod
  use rttov_const, only : ninst
  use codtyp_mod
  use sqliteUtilities_mod
  use ensembleObservations_mod

  implicit none
  save
  private

  ! Public procedures
  public :: diaf_writeAllSqlDiagFiles

  ! Locals:
  integer, parameter     :: maxNumberUpdate = 15

  ! Namelist variables:
  logical            :: lwritediagsql ! choose to write 'diag' sqlite observation files
  logical            :: onlyAssimObs  ! choose to not include unassimilated obs in 'diag' sqlite files
  character(len = 4) :: itemUpdateDiagHeaderList(maxNumberUpdate)  ! List of header columns to be updated in diag file
  character(len = 4) :: itemUpdateDiagBodyList(maxNumberUpdate)    ! List of body columns to be updated in diag file 

  contains

  !--------------------------------------------------------------------------
  ! diaf_readNML
  !--------------------------------------------------------------------------
  subroutine diaf_readNML()
    !
    !:Purpose: Read the namelist NAMWRITEDIAG
    !
    implicit none

    ! Locals:
    integer       :: ierr
    logical, save :: firstCall = .true.

    namelist /namwritediag/ lwritediagsql, onlyAssimObs, &
                            itemUpdateDiagHeaderList, itemUpdateDiagBodyList

    if (.not. firstCall) return

    lwritediagsql = .false.
    onlyAssimObs = .false.
    itemUpdateDiagHeaderList(:) = ''
    itemUpdateDiagBodyList(:) = ''

    if ( .not. utl_isNamelistPresent('namwritediag','./flnml') ) then
      if (mmpi_myid == 0) then
        write(*,*) 'namwritediag is missing in the namelist. The default values will be taken'
      end if
    else
      ! read in the namelist namwritediag
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml,nml=namwritediag,iostat=ierr)
      if (ierr /= 0) then
        write(*,*) 'Note: the use "AddFSR" and "AddFSOI" namelist variables are no longer support'
        write(*,*) 'Please use add "FSR" and "FSO" into "itemUpdateDiagBodyList" namelist variable'
        call rti_abort('diaf_readNML: Error reading namelist')
      end if
      call rti_tmg_stop(181)
    end if

    if (mmpi_myid == 0) write(*,nml = namwritediag)

    firstCall = .false.

  end subroutine diaf_readNML

  !--------------------------------------------------------------------------
  ! diaf_writeAllSqlDiagFiles
  !--------------------------------------------------------------------------
  subroutine diaf_writeAllSqlDiagFiles(obsdat, sfFileName, &
                                        ensObs_opt, writeDiagFiles_opt)
    !
    ! :Purpose: To prepare the writing of obsSpaceData content into SQLite format files
    !
    implicit none

    ! Arguments:
    type(struct_obs),           intent(inout) :: obsdat                       ! obsSpaceData object
    character(len=*),           intent(in)    :: sfFileName                   ! fileName acronym used for surface obs file
    type(struct_eob), optional, intent(in)    :: ensObs_opt                   ! ensObs object
    logical,          optional, intent(in)    :: writeDiagFiles_opt           ! Option to write diag files


    ! Locals:
    integer                :: familyIndex, codeTypeIndex, fileIndex
    character(len=2)       :: obsFamilyList(50)
    integer                :: obsFamilyListSize
    integer                :: tovsAllCodeTypeListSize, tovsAllCodeTypeList(ninst)
    integer                :: tovsCodeTypeListSize, tovsCodeTypeList(10)
    integer                :: tovsFileNameListSize
    character(len=codtyp_name_length) :: tovsFileNameList(30)
    character(len=codtyp_name_length) :: fileName
    integer, parameter     :: maxNumberUpdate = 15
     
    ! Initial setup
    call diaf_readNML()

    if (present(writeDiagFiles_opt)) then
      lwritediagsql = lwritediagsql .and. writeDiagFiles_opt
    end if

    if (.not. lwritediagsql) return

    ! ensure all mpi tasks have same list of common obs family names
    call diaf_getObsFamilyListMpiGlobal(obsdat, obsFamilyListSize, obsFamilyList)

    ! get list of all possible tovs codetype values and unique list of corresponding filenames
    call tvs_getAllIdBurpTovs(tovsAllCodeTypeListSize, tovsAllCodeTypeList)
    write(*,*) 'tovsAllCodeTypeListSize = ', tovsAllCodeTypeListSize
    write(*,*) 'tovsAllCodeTypeList = ', tovsAllCodeTypeList(1:tovsAllCodeTypeListSize)

    tovsFileNameListSize = 0
    tovsFileNameList(:) = 'XXXXX'
    do codeTypeIndex = 1, tovsAllCodeTypeListSize
      fileName = diaf_getObsFileName('TO', codeType_opt=tovsAllCodeTypeList(codeTypeIndex))
      if (all(tovsFileNameList(:) /= fileName)) then
        tovsFileNameListSize = tovsFileNameListSize + 1
        tovsFileNameList(tovsFileNameListSize) = fileName
      end if
    end do
    write(*,*) 'tovsFileNameListSize = ', tovsFileNameListSize
    write(*,*) 'tovsFileNameList = ', tovsFileNameList(1:tovsFileNameListSize)

    do familyIndex = 1, obsFamilyListSize

      write(*,*) 'diaf_writeAllSqlDiagFiles: Family = ', familyIndex, obsFamilyList(familyIndex)

      if (obsFamilyList(familyIndex) == 'TO') then

        do fileIndex = 1, tovsFileNameListSize
          fileName = tovsFileNameList(fileIndex)
          write(*,*) 'tovs filename = ', fileName

          ! get list of codetypes associated with this filename
          tovsCodeTypeListSize = 0
          tovsCodeTypeList(:) = MPC_missingValue_INT
          do codeTypeIndex = 1, tovsAllCodeTypeListSize
            if (fileName == diaf_getObsFileName('TO', codeType_opt=tovsAllCodeTypeList(codeTypeIndex))) then
              tovsCodeTypeListSize = tovsCodeTypeListSize + 1
              tovsCodeTypeList(tovsCodeTypeListSize) = tovsAllCodeTypeList(codeTypeIndex)
            end if
          end do

          write(*,*) 'tovsCodeTypeListSize = ', tovsCodeTypeListSize
          write(*,*) 'tovsCodeTypeList = ', tovsCodeTypeList(1:tovsCodeTypeListSize)

          call diaf_writeSqlDiagFile(obsdat, 'TO', onlyAssimObs, &
                                     tovsFileNameList(fileIndex), &
                                     itemUpdateDiagHeaderList, itemUpdateDiagBodyList, &
                                     tovsCodeTypeList(1:tovsCodeTypeListSize), &
                                     ensObs_opt=ensObs_opt )
        end do

      else

        fileName = diaf_getObsFileName(obsFamilyList(familyIndex), sfFileName_opt=sfFileName)

        call diaf_writeSqlDiagFile(obsdat, obsFamilyList(familyIndex), &
                                   onlyAssimObs, fileName, &
                                   itemUpdateDiagHeaderList, itemUpdateDiagBodyList, &
                                   ensObs_opt=ensObs_opt )
      end if

    end do

  end subroutine diaf_writeAllSqlDiagFiles

  !--------------------------------------------------------------------------
  ! diaf_writeSqlDiagFile
  !--------------------------------------------------------------------------
  subroutine diaf_writeSqlDiagFile(obsdat, obsFamily, onlyAssimObs, &
                                      instrumentFileName, itemUpdateDiagHeaderList, itemUpdateDiagBodyList, &
                                      codeTypeList_opt, ensObs_opt)
    !
    ! :Purpose: To write the obsSpaceData content into Diag SQLite files
    !
    implicit none

    ! Arguments:
    type(struct_obs)           , intent(inout) :: obsdat                         ! ObsSpaceData object
    character(len=*)           , intent(in)    :: obsFamily                      ! Observation family name
    logical                    , intent(in)    :: onlyAssimObs                   ! Option to only include assimilated obs in sqlite files
    character(len=*)           , intent(in)    :: instrumentFileName             ! Instrument file name
    integer          , optional, intent(in)    :: codeTypeList_opt(:)            ! list of codetypes
    character(len = 4)         , intent(in)    :: itemUpdateDiagHeaderList(:)    ! List of header columns to be updated in diag file 
    character(len = 4)         , intent(in)    :: itemUpdateDiagBodyList(:)      ! List of body columns to be updated in diag file
    type(struct_eob) , optional, intent(in)    :: ensObs_opt                     ! Option to write ensemble related information into SQLIte

    ! Constants:
    integer, parameter   :: columnNameLen = 21                        ! Character length of longest column name '
    integer, parameter   :: maxNumberUpdate = 15                      ! Max number of columns to be written in each SQlite table
    integer, parameter   :: numberBodyDefault = 7                     ! Default number of columns to be written in body table
    integer, parameter   :: numberHeaderDefault = 6                   ! Default number of columns to be written in header table

    ! Locals:
    type(fSQL_DATABASE)            :: db
    type(fSQL_STATUS)              :: stat
    type(fSQL_statement)           :: stmt
    integer                        :: codeType
    integer                        :: idObs, idData, obsNlv, obsRln, idObsInitial, idDataInitial
    integer                        :: headerIndex, bodyIndex, itemIndex, memberIndex
    real                           :: obsValue, altitude, ENSOBSTRL, ENSOBSANL
    integer                        :: numHeaders
    integer                        :: numberUpdateBodyItems, numberUpdateHeaderItems
    integer                        :: numberNonDuplicateBody, numberNonDuplicateHeader
    integer                        :: updateBodyList(maxNumberUpdate+numberBodyDefault)
    integer                        :: updateHeaderList(maxNumberUpdate+numberHeaderDefault)
    integer                        :: dbDataInt, dbHeaderInt, scaleFactorInt
    real(4)                        :: dbDataReal, dbHeaderReal, scaleFactorReal
    character(len=512)             :: createHeaderQuery, createBodyQuery, queryCreateEnsObs
    character(len=30)              :: fileNameExtention
    character(len=256)             :: fileName, fileNameDir
    character(len=4)               :: cmyidx, cmyidy, item
    character(len=10)              :: dataType
    character(len=4)               :: defaultBodyList(numberBodyDefault), defaultHeaderList(numberHeaderDefault) 
    character(len=4)               :: allDiagBodyList(maxNumberUpdate+numberHeaderDefault), allDiagHeaderList(maxNumberUpdate+numberHeaderDefault)
    character(len=columnNameLen)   :: columnName
    character(len=512)             :: insertDataQuery, insertHeaderQuery, insertEnsQuery
    character(len=obs_stnidLength) :: idStation

    write(*,*) 'diaf_writeSqlDiagFile: Starting ===================  '

    ! determine initial idData, idObs to ensure unique values across mpi tasks
    call sqlu_getInitialIdObsData(obsDat, obsFamily, idObsInitial, idDataInitial, codeTypeList_opt)

    ! return if this mpi task does not have any observations of this family
    if (trim(instrumentFileName) == 'XXXXX') return

    ! check if any obs exist for this file, if not return
    numHeaders = 0
    call obs_set_current_header_list(obsdat, obsFamily)
    HEADERCOUNT: do
      headerIndex = obs_getHeaderIndex(obsdat)
      if (headerIndex < 0) exit HEADERCOUNT
      if (present(codeTypeList_opt)) then
        codeType  = obs_headElem_i(obsdat, OBS_ITY, headerIndex)
        if (all(codeTypeList_opt(:) /= codeType)) cycle HEADERCOUNT
      end if
      numHeaders = numHeaders + 1
    end do HEADERCOUNT
    if (numHeaders == 0) return

    ! Open db file
    fileNameDir = trim(ram_getRamDiskDir())
    if (fileNameDir == ' ') then
      write(*,*) 'diaf_writeSqlDiagFile: WARNING! The program may be slow creating many sqlite files in the same directory.'
      write(*,*) 'diaf_writeSqlDiagFile: WARNING! Please, use the ram disk option prior to MIDAS run!'
    end if
    if (obs_mpiLocal(obsdat)) then
      write(cmyidy,'(I4.4)') (mmpi_myidy + 1)
      write(cmyidx,'(I4.4)') (mmpi_myidx + 1)
      fileNameExtention  = trim(cmyidx) // '_' // trim(cmyidy)
    else
      if (mmpi_myid > 0) return
      fileNameExtention = ' '
    end if
    fileName = trim(fileNameDir) // 'obs/dia' // trim(instrumentFileName) // '_' // trim(fileNameExtention)
    write(*,*) 'diaf_writeSqlDiagFile: Creating file: ', trim(fileName)
    
    call fSQL_open(db, fileName, stat)
    if (fSQL_error(stat) /= FSQL_OK) write(*,*) 'diaf_writeSqlDiagFile: fSQL_open: ', fSQL_errmsg(stat),' filename: '//trim(fileName)

    ! Get number of additional column that will be included in db file
    numberUpdateBodyItems = 0
    do itemIndex = 1, maxNumberUpdate
      if (trim(itemUpdateDiagBodyList(itemIndex)) == '') exit
      numberUpdateBodyItems = numberUpdateBodyItems + 1
    end do

    numberUpdateHeaderItems = 0
    do itemIndex = 1, maxNumberUpdate
      if (trim(itemUpdateDiagHeaderList(itemIndex)) == '') exit
      numberUpdateHeaderItems = numberUpdateHeaderItems + 1
    end do

    write(*,*) 'diaf_writeSqlDiagFile: family type   = ', trim(obsFamily)
    write(*,*) 'diaf_writeSqlDiagFile: number of Body items to update: ', numberUpdateBodyItems
    write(*,*) 'diaf_writeSqlDiagFile: number of Header items to update: ', numberUpdateHeaderItems
    write(*,*) 'diaf_writeSqlDiagFile: file name     = ', trim(fileName)
    write(*,*) 'diaf_writeSqlDiagFile: missing value = ', MPC_missingValue_R8

    ! initialize queries to generate header table
    insertHeaderQuery = 'insert into header (id_obs, id_stn'
    createHeaderQuery = 'create table header (id_obs integer primary key, id_stn varchar(50)'
    defaultHeaderList = ['LAT', 'LON', 'DAT', 'ETM', 'ITY', 'ALT']
  
    ! add header columns that aren't already in list of default columns
    allDiagHeaderList(1:numberHeaderDefault) = defaultHeaderList(:)
    numberNonDuplicateHeader = numberHeaderDefault
    do itemIndex = 1, numberUpdateHeaderItems
      if (.not. any(defaultHeaderList(:) == itemUpdateDiagHeaderList(itemIndex))) then
        numberNonDuplicateHeader = numberNonDuplicateHeader + 1
        allDiagHeaderList(numberNonDuplicateHeader) =  itemUpdateDiagHeaderList(itemIndex)
      end if
    end do
    
    ! Generate query to create header table
    do itemIndex = 1, numberNonDuplicateHeader

      item = trim(allDiagHeaderList(itemIndex))
      if (.not. obs_isColumnNameValid(trim(item))) then
        call rti_abort('diaf_writeSqlDiagFile: column is invalid: '// item)
      end if

      select case(item)
      case('LAT')
        columnName = 'lat'
      case('LON')
        columnName = 'lon'
      case('ITY')
        columnName = 'codtyp'
      case('DAT')
        columnName = 'date'
      case('ETM')
        columnName = 'time'
      case('ALT')
        columnName = 'observed_altitude'
      case('ELEV')
        columnName = 'model_sfc_elev'
      case('STYP')
        columnName = 'land_sea'
      case('TTYP')
        columnName = 'terrain_type'
      case('FOV')
        columnName = 'FOV'
      case DEFAULT
        call rti_abort('diaf_writeSqlDiagFile: item ' // item // ' is not included, please update subroutine')
      end select

      updateHeaderList(itemIndex) = obs_columnIndexFromName(item)
      dataType = obs_columnDataType(updateHeaderList(itemIndex))
  
      insertHeaderQuery = trim(insertHeaderQuery) // ',' // trim(columnName)
      createHeaderQuery = trim(createHeaderQuery) // ', ' // trim(columnName) // ' ' // dataType
    end do
    createHeaderQuery = trim(createHeaderQuery) // ')'

    ! Create the query to insert into header table
    do itemIndex = 1, numberNonDuplicateHeader + 2 ! 2 additional columns: id_obs, id_stn
      if (itemIndex == 1) then
        insertHeaderQuery = trim(insertHeaderQuery) // ') values('
      else if (itemIndex > 1) then
        insertHeaderQuery = trim(insertHeaderQuery) // ','
      end if
      insertHeaderQuery = trim(insertHeaderQuery) // '?'
    end do
    insertHeaderQuery = trim(insertHeaderQuery) // ');'

    ! initialize queries to generate data table
    insertDataQuery = 'insert into data (id_data, id_obs'
    createBodyQuery = 'create table data (id_data integer primary key, id_obs integer'
    defaultBodyList = ['VNM', 'PPP', 'VCO', 'VAR', 'FLG', 'OMA', 'OMP']

    ! add body columns that aren't already in list of default columns
    allDiagBodyList(1:numberBodyDefault) = defaultBodyList(:)
    numberNonDuplicateBody = numberBodyDefault
    do itemIndex = 1, numberUpdateBodyItems
      if (.not. any(defaultBodyList(:) == itemUpdateDiagBodyList(itemIndex))) then
        numberNonDuplicateBody = numberNonDuplicateBody + 1
        allDiagBodyList(numberNonDuplicateBody) =  itemUpdateDiagBodyList(itemIndex)
      end if
    end do
    
    ! Generate query to create body table
    do itemIndex = 1, numberNonDuplicateBody

      item = trim(allDiagBodyList(itemIndex))
      if (.not. obs_isColumnNameValid(trim(item))) then
        call rti_abort('diaf_writeSqlDiagFile: updating column is invalid')
      end if

      select case(item)
      case('VNM')
        columnName = 'varno'
      case('VCO')
        columnName = 'vcoord_type'
      case('FLG')
        columnName = 'flag'
      case('OMA')
        columnName = 'oma'
      case('OMA0')
        columnName = 'oma0'
      case('OMP')
        columnName = 'omp'
      case('VAR')
        columnName = 'obsvalue'
      case('OER')
        columnName = 'obs_error'
      case('HPHT')
        columnName = 'fg_error'
      case('SIGI')
        columnName = 'sigi'
      case('SIGO')
        columnName = 'sigo'
      case('ZHA')
        columnName = 'zhad'
      case('LATD')
        columnName = 'latd'
      case('LOND')
        columnName = 'lond'
      case('FSR')
        columnName = 'fsr'
      case('FSO')
        columnName = 'fso'
      case('SEM')
        columnName = 'surf_emiss'
      case('BCOR')
        columnName = 'bias_corr'
      case('PPP')
        columnName = 'vcoord'
      case('TRUO')
        columnName = 'truth'
      case('OERI')
        columnName = 'obs_error_initial'
      case('TSEM')
        columnName = 'true_surf_emiss'
      case('EMER')
        columnName = 'surf_emiss_error'
      case('TRAN')
        columnName = 'transmissivity'
      case('ETRU')
        columnName = 'truth_based_sim_emiss'
      case DEFAULT
        call rti_abort('diaf_writeSqlDiagFile: item ' // item // ' is not included, please update subroutine')
      end select

      updateBodyList(itemIndex) = obs_columnIndexFromName(item)
      dataType = obs_columnDataType(updateBodyList(itemIndex))
  
      insertDataQuery = trim(insertDataQuery) // ',' // trim(columnName)
      createBodyQuery = trim(createBodyQuery) // ', ' // trim(columnName) // ' ' // dataType
    end do
    createBodyQuery = trim(createBodyQuery) // ')'

      ! Create the query to insert into data table
    do itemIndex = 1, numberNonDuplicateBody + 2
      if (itemIndex == 1) then
        insertDataQuery = trim(insertDataQuery) // ') values('
      else if (itemIndex > 1) then
        insertDataQuery = trim(insertDataQuery) // ','
      end if
      insertDataQuery = trim(insertDataQuery) // '?'
    end do
    insertDataQuery = trim(insertDataQuery) // ');'

    ! Create Header table in db file
    if (mmpi_myid == 0) write(*,*) 'diaf_writeSqlDiagFile: create header query --->  ', insertHeaderQuery
    call fSQL_do_many(db, createHeaderQuery, stat)
    call sqlu_handleError(stat, 'diaf_writeSqlDiagFile: fSQL_do_many with query: '//trim(createHeaderQuery))

    ! Create body table in db file
    if (mmpi_myid == 0) write(*,*) 'diaf_writeSqlDiagFile: create body query --->  ', createBodyQuery
    call fSQL_do_many(db, createBodyQuery, stat)
    call sqlu_handleError(stat, 'diaf_writeSqlDiagFile: fSQL_do_many with query: '//trim(createBodyQuery))

    ! If the analysis members in obs space are allocated, make table queries for trial members and analysis members
    if ( present(ensObs_opt) ) then
      ! Create
      queryCreateEnsObs = 'create table ensobs (id_data integer, id_obs integer, id_member integer, obstrl real, obsanl real);'
      if (mmpi_myid == 0) write(*,*) 'diaf_writeSqlDiagFile: create ensobs query --->  ', queryCreateEnsObs
      call fSQL_do_many(db, queryCreateEnsObs, stat)
      call sqlu_handleError(stat, 'diaf_writeSqlDiagFile: fSQL_do_many with query: '//trim(queryCreateEnsObs))
    end if

    ! Insert into header table
    if (mmpi_myid == 0) write(*,*) 'diaf_writeSqlDiagFile: insert header query --->  ', insertHeaderQuery
    call fSQL_do_many(db, 'PRAGMA  synchronous = OFF; PRAGMA journal_mode = OFF;')
    call fSQL_prepare(db, insertHeaderQuery , stmt, stat)
    call sqlu_handleError(stat, 'fSQL_prepare : ')
    call fSQL_begin(db)

    idObs = idObsInitial
    call obs_set_current_header_list(obsdat, obsFamily)
    HEADER1: do

      headerIndex = obs_getHeaderIndex(obsdat)
      if (headerIndex < 0) exit HEADER1

      codeType  = obs_headElem_i(obsdat, OBS_ITY, headerIndex)
      if (present(codeTypeList_opt)) then
        if (all(codeTypeList_opt(:) /= codeType)) cycle HEADER1
      end if

      obsRln = obs_headElem_i(obsdat, OBS_RLN, headerIndex)
      obsNlv = obs_headElem_i(obsdat, OBS_NLV, headerIndex)

      ! check if at least one observation will be written, if not skip this header
      if (.not. diaf_isHeaderWritten(obsdat, obsRln, obsNlv, onlyAssimObs)) cycle HEADER1

      idObs = idObs + 1
      do itemIndex = 1, numberNonDuplicateHeader

        ! Apply scale factor for certain columns
        scaleFactorReal = 1.0
        scaleFactorInt = 1
        if (updateHeaderList(itemIndex) == OBS_ELEV) then
          scaleFactorReal = 0.001
        else if (updateHeaderList(itemIndex) == OBS_ETM) then
          scaleFactorInt = 100
        else if (updateHeaderList(itemIndex) == OBS_LAT .or. updateHeaderList(itemIndex) == OBS_LON) then
          scaleFactorReal = MPC_DEGREES_PER_RADIAN_R8
        end if

        dataType = obs_columnDataType(updateHeaderList(itemIndex))

        if (trim(dataType) == 'real') then
          ! Read ObsSpaceData column if active
          if (obs_columnActive_RH(obsdat, updateHeaderList(itemIndex))) then
            dbHeaderReal = real(obs_headElem_r(obsdat, updateHeaderList(itemIndex), headerIndex), 4)
          else
            dbHeaderReal = obs_missingValue_R
          end if

          ! Manipulate values for certain columns
          if (updateHeaderList(itemIndex) == OBS_LON) then
            if (dbHeaderReal > MPC_PI_R8) dbHeaderReal = dbHeaderReal - 2*MPC_PI_R8 ! Calculation in radians
          end if

          ! Write value into db file if not missing
          if (utl_isEqual(real(dbHeaderReal, pre_obsReal), obs_missingValue_R)) then
            call fSQL_bind_param(stmt, param_index = itemIndex + 2)
          else
            call fSQL_bind_param(stmt, param_index = itemIndex + 2, real_var = dbHeaderReal*scaleFactorReal)
          end if

        else if (trim(dataType) == 'integer') then
          ! Read ObsSpaceData column if active
          if (obs_columnActive_IH(obsdat, updateHeaderList(itemIndex))) then
            dbHeaderInt = obs_headElem_i(obsdat, updateHeaderList(itemIndex), headerIndex)
          else
            dbHeaderInt = MPC_missingValue_INT
          end if

          ! Write value into db file if not missing
          if (dbHeaderInt == MPC_missingValue_INT) then
            call fSQL_bind_param(stmt, param_index = itemIndex + 2)
          else
            call fSQL_bind_param(stmt, param_index = itemIndex + 2, int_var = dbHeaderInt*scaleFactorInt)
          end if
        end if
      end do

      ! Write the first 2 columns into db file
      idStation = obs_elem_c(obsdat, 'STID' , headerIndex)
      call fSQL_bind_param(stmt, param_index = 1, int_var = idObs)
      call fSQL_bind_param(stmt, param_index = 2, char_var = idStation)

      call fSQL_exec_stmt(stmt)
    end do HEADER1

    call fSQL_finalize(stmt)
    call fSQL_commit(db)

    ! Insert into data table
    if (mmpi_myid == 0) write(*,*) 'diaf_writeSqlDiagFile: insert data query --->  ', insertDataQuery
    call fSQL_do_many(db, 'PRAGMA  synchronous = OFF; PRAGMA journal_mode = OFF;')
    call fSQL_prepare(db, insertDataQuery , stmt, stat)
    call sqlu_handleError(stat, 'fSQL_prepare : ')
    call fSQL_begin(db)

    idObs = idObsInitial 
    idData = idDataInitial
    call obs_set_current_header_list(obsdat, obsFamily)
    HEADER2: do

      headerIndex = obs_getHeaderIndex(obsdat)
      if (headerIndex < 0) exit HEADER2

      codeType  = obs_headElem_i(obsdat, OBS_ITY, headerIndex)
      if (present(codeTypeList_opt)) then
        if (all(codeTypeList_opt(:) /= codeType)) cycle HEADER2
      end if

      obsRln = obs_headElem_i(obsdat, OBS_RLN, headerIndex)
      obsNlv = obs_headElem_i(obsdat, OBS_NLV, headerIndex)

      ! check if at least one observation will be written, if not skip this header
      if (.not. diaf_isHeaderWritten(obsdat, obsRln, obsNlv, onlyAssimObs)) cycle HEADER2

      idObs = idObs + 1
      BODY1: do bodyIndex = obsRln, obsNlv + obsRln - 1
        
        ! skip obs if it was not assimilated
        if (.not. diaf_isBodyWritten(obsdat, bodyIndex, onlyAssimObs)) cycle BODY1

        idData = idData + 1

        obsValue = real(obs_bodyElem_r(obsdat, OBS_VAR, bodyIndex), 4)
        do itemIndex = 1, numberNonDuplicateBody

          if (.not. utl_isEqual(real(obsValue, pre_obsReal), obs_missingValue_R)) then

            ! Apply scale factor for certain columns
            scaleFactorReal = 1.0
            scaleFactorInt = 1
            if (updateBodyList(itemIndex) == OBS_SEM .or. updateBodyList(itemIndex) == OBS_TSEM) then
              scaleFactorReal = 100.0
            else if (updateBodyList(itemIndex) == OBS_LATD .or. updateBodyList(itemIndex) == OBS_LOND) then
              scaleFactorReal = MPC_DEGREES_PER_RADIAN_R8
            end if

            dataType = obs_columnDataType(updateBodyList(itemIndex))
            
            if (trim(dataType) == 'real') then
              ! Read ObsSpaceData column if active
              if (obs_columnActive_RB(obsdat, updateBodyList(itemIndex))) then
                dbDataReal = real(obs_bodyElem_r(obsdat, updateBodyList(itemIndex), bodyIndex), 4)
              else
                dbDataReal = obs_missingValue_R
              end if

              ! Manipulate values for certain columns
              if (updateBodyList(itemIndex) == OBS_PPP .and. trim(obsFamily) == 'PR') then
                altitude  = real(obs_headElem_r(obsdat, OBS_ALT, headerIndex), 4)
                dbDataReal = dbDataReal - altitude
              end if

              ! Write value into db file if not missing
              if (utl_isEqual(real(dbDataReal, pre_obsReal), obs_missingValue_R)) then
                call fSQL_bind_param(stmt, param_index = itemIndex + 2) ! sql null values
              else
                call fSQL_bind_param(stmt, param_index = itemIndex + 2, real_var = dbDataReal*scaleFactorReal)
              end if
              
            else if (trim(dataType) == 'integer') then
              ! Read ObsSpaceData column if active
              if (obs_columnActive_IB(obsdat, updateBodyList(itemIndex))) then
                dbDataInt = obs_bodyElem_i(obsdat, updateBodyList(itemIndex), bodyIndex)
              else
                dbDataInt = MPC_missingValue_INT
              end if

              ! Manipulate values for certain columns 
              if (updateBodyList(itemIndex) == OBS_VCO) then
                select case(obsFamily)
                case ('UA', 'AI', 'SW')
                  if (dbDataInt == obs_vcoPressure) dbDataInt = 7004
                case ('RO')
                  dbDataInt = 7007
                case ('RA')
                  dbDataInt = 7007
                case ('PR')
                  dbDataInt = 7006
                case ('TO')
                  dbDataInt = 5042
                  if(codeType == codtyp_get_codtyp('amsua') .or. &
                     codeType == codtyp_get_codtyp('amsub') .or. &
                     codeType == codtyp_get_codtyp('mhs')) dbDataInt = 2150
                case ('SF', 'SC', 'GP')
                  dbDataInt = MPC_missingValue_INT
                end select
              end if

              ! Write value into db file if not missing
              if (dbDataInt == MPC_missingValue_INT) then
                call fSQL_bind_param(stmt, param_index = itemIndex + 2)
              else
                call fSQL_bind_param(stmt, param_index = itemIndex + 2, int_var = dbDataInt*scaleFactorInt)
              end if
            end if
          else
            call fSQL_bind_param(stmt, param_index = itemIndex + 2) 
          end if
        end do

        ! Write the first 2 columns into db file
        call fSQL_bind_param(stmt, param_index = 1, int_var = idData)
        call fSQL_bind_param(stmt, param_index = 2, int_var = idObs)

        call fSQL_exec_stmt(stmt)

      end do BODY1
      
    end do HEADER2

    call fSQL_finalize(stmt)
    call fSQL_commit(db)

    ! Insert into ensobs table if ensObs_opt object is present
    if (present(ensObs_opt)) then

      if (.not. associated(ensObs_opt%Yb_r4)) then
        call rti_abort('diaf_writeSqlDiagFile: ensObs%Yb_r4 must be allocated and it is not')
      end if

      insertEnsQuery = 'insert into ensobs (id_data, id_obs, id_member, obstrl, obsanl) values(?,?,?,?,?);'
      if (mmpi_myid == 0)  write(*,*) 'diaf_writeSqlDiagFile: Insert query EnsObs   = ', trim(insertEnsQuery)
      call fSQL_do_many(db, 'PRAGMA  synchronous = OFF; PRAGMA journal_mode = OFF;')
      call fSQL_prepare(db, insertEnsQuery , stmt, stat)
      call sqlu_handleError(stat, 'fSQL_prepare : ')
      call fSQL_begin(db)

      idObs = idObsInitial
      idData = idDataInitial
      call obs_set_current_header_list(obsdat, obsFamily)
      HEADER3: do

        headerIndex = obs_getHeaderIndex(obsdat)
        if (headerIndex < 0) exit HEADER3

        codeType  = obs_headElem_i(obsdat, OBS_ITY, headerIndex)
        if (present(codeTypeList_opt)) then
          if (all(codeTypeList_opt(:) /= codeType)) cycle HEADER3
        end if

        obsRln = obs_headElem_i(obsdat, OBS_RLN, headerIndex)
        obsNlv = obs_headElem_i(obsdat, OBS_NLV, headerIndex)

        ! check if at least one observation will be written, if not skip this header
        if (.not. diaf_isHeaderWritten(obsdat, obsRln, obsNlv, onlyAssimObs)) cycle HEADER3

        idObs = idObs + 1
        BODY2: do bodyIndex = obsRln, obsNlv + obsRln -1

          ! skip obs if it was not assimilated
          if (.not. diaf_isBodyWritten(obsdat, bodyIndex, onlyAssimObs)) cycle BODY2

          idData = idData + 1
          ! Loop over members. insert order: id_data, id_obs, id_member, obstrl, obsanl
          do memberIndex = ensObs_opt%firstMember, ensObs_opt%numMembers
            ENSOBSTRL = ensObs_opt%Yb_r4(memberIndex,bodyIndex)
            if (ensObs_opt%meanRemoved) then
              ! TODO: simplify the floating point precision conversions
              !    ENSOBSTRL = ENSOBSTRL + real(ensObs_opt%meanYb(bodyIndex),4) ! Yb_r4 has mean removed, so add back
              ENSOBSTRL = real( real(ENSOBSTRL,8) + ensObs_opt%meanYb(bodyIndex), 4) ! Yb_r4 has mean removed, so add back
            end if
            call fSQL_bind_param(stmt, param_index = 1, int_var  = idData)
            call fSQL_bind_param(stmt, param_index = 2, int_var  = idObs)
            call fSQL_bind_param(stmt, param_index = 3, int_var  = memberIndex)
            call fSQL_bind_param(stmt, param_index = 4, real_var = ENSOBSTRL)
            if ( associated(ensObs_opt%Ya_r4) ) then
              ENSOBSANL = ensObs_opt%Ya_r4(memberIndex,bodyIndex)
              call fSQL_bind_param(stmt, param_index = 5, real_var = ENSOBSANL)
            else
              call fSQL_bind_param(stmt, param_index = 5)
            end if
            call fSQL_exec_stmt (stmt)
          end do
        end do BODY2
      end do HEADER3
      call fSQL_finalize(stmt)
    end if

    call fSQL_commit(db)
    call fSQL_close(db, stat)

  end subroutine diaf_writeSqlDiagFile

  !--------------------------------------------------------------------------
  ! diaf_getObsFileName
  !--------------------------------------------------------------------------
  function diaf_getObsFileName(obsFamily, sfFileName_opt, codetype_opt) result(fileName)
    !
    ! :Purpose: Return the part of the observation file name associated
    !           with the type of observation it contains.
    !
    implicit none

    ! Arguments:
    character(len=*)          , intent(in) :: obsFamily
    character(len=*), optional, intent(in) :: sfFileName_opt ! fileName acronym used for surface obs file
    integer,          optional, intent(in) :: codetype_opt
    ! Result:
    character(len=codtyp_name_length)      :: fileName

    if (obsFamily == 'TO') then
      if (.not. present(codetype_opt)) then
        call rti_abort('diaf_getObsFileName: codetype_opt must be specified for TO family')
      end if

      if (codtyp_get_name(codeType_opt) == 'radianceclear') then
        fileName  = 'csr'
      else if (codtyp_get_name(codeType_opt) == 'mhs' .or. codtyp_get_name(codeType_opt) == 'amsub') then
        if (tvs_isInstrumAllskyHuAssim(tvs_getInstrumentId(codtyp_get_name(codeType_opt)))) then
          fileName = 'to_amsub_allsky'
        else
          fileName = 'to_amsub'
        end if
      else if (codtyp_get_name(codeType_opt) == 'amsua') then
        if (tvs_isInstrumAllskyTtAssim(tvs_getInstrumentId(codtyp_get_name(codeType_opt)))) then
          fileName = 'to_amsua_allsky'
        else
          fileName = 'to_amsua'
        end if
      else if (codtyp_get_name(codeType_opt) == 'ssmi') then
        fileName = 'ssmis'
      else if (codtyp_get_name(codeType_opt) == 'crisfsr') then
        fileName = 'cris'
      else if (codtyp_get_name(codeType_opt) == 'atms') then
        if (tvs_isInstrumAllskyTtAssim(tvs_getInstrumentId(codtyp_get_name(codeType_opt))) .or. &
            tvs_isInstrumAllskyHuAssim(tvs_getInstrumentId(codtyp_get_name(codeType_opt)))) then
          fileName = 'atms_allsky'
        else
          fileName = 'atms'
        end if
      else
        fileName = codtyp_get_name(codeType_opt)
      end if
    else
      if (.not. present(sfFileName_opt)) then
        call rti_abort('diaf_getObsFileName: sfFileName_opt must be specified')
      end if
      call up2low(obsFamily, fileName)
      if (fileName == 'ra') fileName = 'radar'
      if (fileName == 'sf') then
        ! use either 'sf' or 'sfc' for filename with surface obs
        fileName = sfFileName_opt
      end if
    end if

  end function diaf_getObsFileName

  !--------------------------------------------------------------------------
  ! diaf_getObsFamilyListMpiGlobal
  !--------------------------------------------------------------------------
  subroutine diaf_getObsFamilyListMpiGlobal(obsdat, obsFamilyListSizeCommon,  &
                                            obsFamilyListCommon)
    !
    ! :Purpose: Obtain a common set of obs family names over all mpi tasks
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(inout) :: obsdat
    integer         , intent(out)   :: obsFamilyListSizeCommon
    character(len=*), intent(out)   :: obsFamilyListCommon(:)

    ! Locals:
    integer                       :: headerIndex, familyIndex, charIndex, procIndex
    integer                       :: obsFamilyListSizeMpiLocal, obsFamilyListSizeMaxMpiLocal, obsFamilyListSizeMax
    character(len=2), allocatable :: obsFamilyListMpiLocal(:)
    character(len=2), allocatable :: obsFamilyListMpiGlobal(:,:)
    character(len=2)              :: currentObsFamily
    integer, allocatable          :: intObsFamilyListMpiLocal(:,:)
    integer, allocatable          :: intObsFamilyListMpiGlobal(:,:,:)
    integer, allocatable          :: allObsFamilyListSizeMpiLocal(:)

    obsFamilyListSizeMax = size(obsFamilyListCommon)
    write(*,*) 'obsFamilyListSizeMax =', obsFamilyListSizeMax

    ! get family list for this mpi task
    obsFamilyListSizeMpiLocal = 0
    allocate(obsFamilyListMpiLocal(obsFamilyListSizeMax))
    obsFamilyListMpiLocal(:) = 'XX'
    HEADER: do headerIndex = 1, obs_numHeader(obsdat)
      currentObsFamily = obs_getFamily(obsdat, headerIndex_opt=headerIndex)
      if (any(obsFamilyListMpiLocal(:) == currentObsFamily)) cycle HEADER
      obsFamilyListSizeMpiLocal = obsFamilyListSizeMpiLocal + 1
      obsFamilyListMpiLocal(obsFamilyListSizeMpiLocal) = currentObsFamily
      write(*,*) 'add the family: ', currentObsFamily
    end do HEADER
    write(*,*) 'obsFamilyListSizeMpiLocal =', obsFamilyListSizeMpiLocal
    write(*,*) 'obsFamilyListMpiLocal = ', obsFamilyListMpiLocal(1:obsFamilyListSizeMpiLocal)

    allocate(allObsFamilyListSizeMpiLocal(mmpi_nprocs))
    call mmpi_allGather(obsFamilyListSizeMpiLocal, allObsFamilyListSizeMpiLocal)
    call mmpi_allReduce(obsFamilyListSizeMpiLocal, obsFamilyListSizeMaxMpiLocal, mmpi_max)

    ! convert local family list from characters to integers
    allocate(intObsFamilyListMpiLocal(len(currentObsFamily),obsFamilyListSizeMaxMpiLocal))
    intObsFamilyListMpiLocal(:,:)=0
    do familyIndex = 1, obsFamilyListSizeMpiLocal
      do charIndex = 1, len(currentObsFamily)
        intObsFamilyListMpiLocal(charIndex,familyIndex) =  &
             iachar(obsFamilyListMpiLocal(familyIndex)(charIndex:charIndex))
      end do
    end do

    ! communicate obs family list to all mpi tasks as integers
    allocate(intObsFamilyListMpiGlobal(len(currentObsFamily),obsFamilyListSizeMaxMpiLocal,mmpi_nprocs))
    call mmpi_allGather(intObsFamilyListMpiLocal, intObsFamilyListMpiGlobal)

    ! convert global family lists from integers to characters
    allocate(obsFamilyListMpiGlobal(obsFamilyListSizeMaxMpiLocal,mmpi_nprocs))
    obsFamilyListMpiGlobal(:,:) = 'XX'
    do procIndex = 1, mmpi_nprocs
      do familyIndex = 1, allObsFamilyListSizeMpiLocal(procIndex)
        do charIndex=1,len(currentObsFamily)
          obsFamilyListMpiGlobal(familyIndex,procIndex)(charIndex:charIndex) =  &
               achar(intObsFamilyListMpiGlobal(charIndex,familyIndex,procIndex))
        end do
      end do
      write(*,*) 'obsFamilyListMpiGlobal = ', procIndex,  &
           obsFamilyListMpiGlobal(1:allObsFamilyListSizeMpiLocal(procIndex),procIndex)
    end do

    ! construct single common list of families to be used for all mpi tasks
    obsFamilyListCommon(:) = 'YY'
    obsFamilyListSizeCommon = 0
    do procIndex = 1, mmpi_nprocs
      FAMILY: do familyIndex = 1, obsFamilyListSizeMaxMpiLocal
        if (obsFamilyListMpiGlobal(familyIndex,procIndex) == 'XX') cycle FAMILY
        if (any(obsFamilyListCommon(:) == obsFamilyListMpiGlobal(familyIndex,procIndex))) cycle FAMILY
        obsFamilyListSizeCommon = obsFamilyListSizeCommon + 1
        obsFamilyListCommon(obsFamilyListSizeCommon) = obsFamilyListMpiGlobal(familyIndex,procIndex)
      end do FAMILY
    end do
    write(*,*) 'obsFamilyListSizeCommon = ', obsFamilyListSizeCommon
    write(*,*) 'obsFamilyListCommon = ', obsFamilyListCommon(1:obsFamilyListSizeCommon)

    deallocate(allObsFamilyListSizeMpiLocal)
    deallocate(obsFamilyListMpiGlobal)
    deallocate(intObsFamilyListMpiGlobal)
    deallocate(intObsFamilyListMpiLocal)
    deallocate(obsFamilyListMpiLocal)

  end subroutine diaf_getObsFamilyListMpiGlobal

  !--------------------------------------------------------------------------
  ! diaf_isBodyWritten
  !--------------------------------------------------------------------------
  function diaf_isBodyWritten(obsdat, bodyIndex, onlyAssimObs) result(isWritten)
    !
    ! :Purpose: Single definition of which body rows go into the diag file.
    !           Used by the data table and the ensobs table so ids stay in sync.
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(in) :: obsdat
    integer         , intent(in) :: bodyIndex
    logical         , intent(in) :: onlyAssimObs
    logical                      :: isWritten

    ! Locals:
    real(4) :: omp, fge
    integer :: ass

    isWritten = .true.
    if (.not. onlyAssimObs) return

    omp = real(obs_bodyElem_r(obsdat, OBS_OMP , bodyIndex), 4)
    fge = real(obs_bodyElem_r(obsdat, OBS_HPHT, bodyIndex), 4)
    ass = obs_bodyElem_i(obsdat, OBS_ASS , bodyIndex)

    isWritten = (ass == obs_assimilated) .and.                                  &
                (.not. utl_isEqual(real(omp, pre_obsReal), obs_missingValue_R)) .and. &
                (.not. utl_isEqual(real(fge, pre_obsReal), obs_missingValue_R))

  end function diaf_isBodyWritten

  !--------------------------------------------------------------------------
  ! diaf_isHeaderWritten
  !--------------------------------------------------------------------------
  function diaf_isHeaderWritten(obsdat, obsRln, obsNlv, onlyAssimObs) result(isWritten)
    !
    ! :Purpose: A header is written if at least one of its body rows is written.
    !
    implicit none

    ! Arguments:
    type(struct_obs), intent(in) :: obsdat
    integer         , intent(in) :: obsRln, obsNlv
    logical         , intent(in) :: onlyAssimObs
    logical                      :: isWritten

    ! Locals:
    integer :: bodyIndex

    isWritten = .true.
    if (.not. onlyAssimObs) return

    isWritten = .false.
    do bodyIndex = obsRln, obsRln + obsNlv - 1
      if (diaf_isBodyWritten(obsdat, bodyIndex, onlyAssimObs)) then
        isWritten = .true.
        return
      end if
    end do

  end function diaf_isHeaderWritten

end module obsDiagFiles_mod
