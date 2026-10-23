module message_mod
  ! MODULE message_mod (prefix='msg' category='8. Low-level utilities and constants')
  !
  !:Purpose:  Output message interface with configurable verbosity.
  !           Also provides string representation for some intrinsic types.
  !
  use midasMpi_mod
  use clibInterfaces_mod
  use utilities_mod
  use runtimeInfo_mod
  use ramDisk_mod

  implicit none
  save
  private

  ! Public variables (parameters)
  integer, public, parameter :: msg_ALWAYS   = -99 ! verbosity level indicating a message is always printed irrespectively of set threshold
  integer, public, parameter :: msg_NEVER    =  99 ! verbosity level indicating a message is never printed irrespectively of set threshold
  integer, public, parameter :: msg_DEFAULT  =   1 ! default verbosity level

  ! Public variables
  integer, public, protected :: msg_NML      = msg_DEFAULT ! verbosity level fixed from namelist

  ! Public procedures
  public :: msg, msg_memUsage, msg_section, msg_setVerbThreshold, msg_getVerbThreshold


  ! intrinsic type string representations
  public :: str
  interface str
    module procedure msg_str2str
    module procedure msg_log2str
    module procedure msg_int2str
    module procedure msg_int82str
    module procedure msg_real42str
    module procedure msg_real82str
    module procedure msg_charArray2str
    module procedure msg_logArray2str
    module procedure msg_intArray2str
    module procedure msg_int8Array2str
    module procedure msg_real4Array2str
    module procedure msg_real8Array2str
  end interface

  interface msg
    module procedure msg_verbInt
    module procedure msg_verbLogical
  end interface msg

  ! private module variables
  integer, parameter    :: msg_lineLen = 100
  integer, parameter    :: msg_num2strBufferLen = 200
  integer, parameter    :: msg_indent = 4

  integer :: verbosityThreshold
  logical :: msg_arrayVertical

  contains

  !--------------------------------------------------------------------------
  ! msg_verbLogical
  !--------------------------------------------------------------------------
  subroutine msg_verbLogical(origin, message, verb_opt, mpiAll_opt, separator_opt)
    !
    ! :Purpose: Output message if logical argument verb_opt is true, otherwise do not.
    !
    implicit none

    ! Arguments:
    character(len=*),           intent(in) :: origin        ! originating subroutine, function or program
    character(len=*),           intent(in) :: message       ! message to be printed
    logical,                    intent(in) :: verb_opt      ! logical verbosity switch (not actually optional in this version)
    logical,          optional, intent(in) :: mpiAll_opt    ! choose to prints to all MPI tasks (default), otherwise only task 0
    character(len=*), optional, intent(in) :: separator_opt ! separator string between origin and message

    ! Locals:
    integer :: verbosityLevel

    if (verb_opt) then
      verbosityLevel = msg_ALWAYS
    else
      verbosityLevel = msg_NEVER
    end if

    call msg_verbInt(origin, message, verbosityLevel, mpiAll_opt, separator_opt)

  end subroutine msg_verbLogical

  !--------------------------------------------------------------------------
  ! msg_verbInt
  !--------------------------------------------------------------------------
  subroutine msg_verbInt(origin, message, verb_opt, mpiAll_opt, separator_opt)
    !
    ! :Purpose: Output message if its verbosity level is less than or equal to
    !           the user provided verbosity threshold (see `msg_readNml()`).
    !           The verbosity levels are:
    !
    !                             * msg_ALWAYS : always printed, irrespectively of the threshold
    !                             * 0          : critical, should always printed
    !                             * 1          : default priority; printed in operational context
    !                             * 2          : detailed output, provides extra information
    !                             * 3          : intended for developers, printed for debugging or specific diagnostcs
    !                             * msg_NEVER  : never printed, irrespectively of the threshold
    !
    implicit none

    ! Arguments:
    character(len=*),           intent(in) :: origin        ! originating subroutine, function or program
    character(len=*),           intent(in) :: message       ! message to be printed
    integer,          optional, intent(in) :: verb_opt      ! maximum verbosity level of messages to be printed, defaults to 1
    logical,          optional, intent(in) :: mpiAll_opt    ! choose to prints to all MPI tasks (default), otherwise only task 0
    character(len=*), optional, intent(in) :: separator_opt ! separator string between origin and message

    ! Locals:
    logical :: mpiAll
    integer :: verbLevel

    if (present(verb_opt)) then
      verbLevel = verb_opt
    else
      verbLevel = msg_DEFAULT
    end if

    if (present(mpiAll_opt)) then
      mpiAll = mpiAll_opt
    else
      mpiAll = .true.
    end if

    if (verbLevel == msg_ALWAYS) then
      if (mpiAll) then
        call msg_write(origin, message, separator_opt=separator_opt)
      else
        if (mmpi_myid == 0) call msg_write(origin, message, separator_opt=separator_opt)
      end if

    else if (verbLevel == msg_NEVER) then
      return

    else ! else du if (verbLevel == msg_ALWAYS)
      call msg_readNml()
      if (verbLevel <= verbosityThreshold) then
        if (mpiAll) then
          call msg_write(origin, message, separator_opt=separator_opt)
        else
          if (mmpi_myid == 0) call msg_write(origin, message, separator_opt=separator_opt)
        end if
      end if
    end if ! fin du if (verbLevel == msg_ALWAYS)

  end subroutine msg_verbInt

  !--------------------------------------------------------------------------
  ! msg_memUsage
  !--------------------------------------------------------------------------
  subroutine msg_memUsage(origin, verb_opt, mpiAll_opt)
    !
    ! :Purpose: Report memory usage
    !
    implicit none

    ! Arguments:
    character(len=*),  intent(in) :: origin     ! originating subroutine, function or program
    integer, optional, intent(in) :: verb_opt   ! verbosity level of the message
    logical, optional, intent(in) :: mpiAll_opt ! choose to prints to all MPI tasks (default), otherwise only task 0

    ! Locals:
    integer    :: pgmUsageMb
    integer(8) :: fasttmpUsageMb
    ! external definitions
    integer, external  :: get_max_rss

    pgmUsageMb = get_max_rss()/1024
    fasttmpUsageMb = 0

    if (ram_getRamDiskDir() /= ' ') then
      fasttmpUsageMb = fasttmpUsageMb + sizeOfFiles(trim(ram_getRamDiskDir()) // '/*')
      fasttmpUsageMb = fasttmpUsageMb + sizeOfFiles(trim(ram_getRamDiskDir()) // '/*/*')
      fasttmpUsageMb = fasttmpUsageMb + sizeOfFiles(trim(ram_getRamDiskDir()) // '/*/*/*')
    end if

    if (fasttmpUsageMb == 0) then
      call msg(origin, 'Memory Used: '//str(pgmUsageMb)//' Mb', verb_opt, mpiAll_opt)
    else
      call msg(origin, 'Memory Used: '//str(pgmUsageMb + fasttmpUsageMb)//' Mb ' // &
               '(including '//str(fasttmpUsageMb)//' Mb from fasttmp)', &
               verb_opt, mpiAll_opt)
    end if

  contains

    function sizeOfFiles(path) result(usageMb)
      implicit none

      ! Arguments:
      character(len=*), intent(in) :: path
      ! Result:
      integer(8)                   :: usageMb

      ! Locals
      integer            :: returnCode, fileIndex, numFiles
      integer(8)         :: fileSize
      integer, parameter :: maxNumFiles = 100
      character(len=256) :: fileList(maxNumFiles)
      logical, parameter :: verbose = .false.

      usageMb = 0
      returnCode = clib_glob(fileList,numFiles,trim(path),maxNumFiles)
      if (returnCode == clib_ok) then
        do fileIndex = 1, numFiles
          if (clib_isFile(trim(fileList(fileIndex))) == clib_ok) then
            fileSize = clib_size(fileList(fileIndex))/1024/1024
            usageMb = usageMb + fileSize
            if(verbose) write(*,*) 'msg_memUsage: ', trim(fileList(fileIndex)), usageMb
          end if
        end do
      else if(verbose) then
        write(*,*) 'msg_memUsage: WARNING: Error returned by clib_glob!'
      end if

    end function sizeOfFiles

  end subroutine msg_memUsage

  !--------------------------------------------------------------------------
  ! msg_section
  !--------------------------------------------------------------------------
  subroutine msg_section(origin, section, description_opt, verb_opt, mpiAll_opt)
    !
    ! :Purpose: Document, both in source and runtime listings, sections of a program.
    !
    implicit none

    ! Arguments:
    character(len=*),           intent(in) :: origin          ! originating subroutine, function or program
    character(len=*),           intent(in) :: section         ! section number
    character(len=*), optional, intent(in) :: description_opt ! optional description message to be printed
    integer,          optional, intent(in) :: verb_opt        ! verbosity level of the message
    logical,          optional, intent(in) :: mpiAll_opt      ! choose to prints to all MPI tasks (default), otherwise only task 0

    ! Locals:
    character(len=:), allocatable :: message

    message = 'SECTION '//str(section, quote_opt=.false.)
    if (present(description_opt)) then
      message = message//' - '//description_opt
    end if
    write(*,*)
    write(*,*) repeat('_',msg_lineLen)
    call msg(origin, message, verb_opt, mpiAll_opt, separator_opt=' >>> ')

  end subroutine msg_section

  !--------------------------------------------------------------------------
  ! msg_setVerbThreshold
  !--------------------------------------------------------------------------
  subroutine msg_setVerbThreshold(threshold, beSilent_opt)
    !
    ! :Purpose: Sets the maximum verbosity level of messages to be printed.
    !
    implicit none

    ! Arguments:
    integer,           intent(in) :: threshold    ! maximum verbosity level of messages to be printed to listing
    logical, optional, intent(in) :: beSilent_opt ! choose to not print warning message (default .false.)

    ! Locals:
    logical :: beSilent

    if (present(beSilent_opt)) then
      beSilent = beSilent_opt
    else
      beSilent = .false.
    end if

    verbosityThreshold = threshold
    if (.not. beSilent) then
      call msg( 'msg_setVerbThreshold', 'WARNING: Setting verbosity threshold to '&
                //str(verbosityThreshold)//'.', verb_opt=msg_ALWAYS)
    end if

  end subroutine msg_setVerbThreshold

  !--------------------------------------------------------------------------
  ! msg_getVerbThreshold
  !--------------------------------------------------------------------------
  integer function msg_getVerbThreshold()
    !
    ! :Purpose: Access function for the private module variable `verbosityThreshold`
    !
    call msg_readNML()
    msg_getVerbThreshold = verbosityThreshold
  end function msg_getVerbThreshold

  !--------------------------------------------------------------------------
  ! msg_readNml (private)
  !--------------------------------------------------------------------------
  subroutine msg_readNml()
    !
    ! :Purpose: Reads the module configuration namelist
    !
    ! :Namelist parameters:
    !       :verbosity:   Each call to `msg()` specifies a verbosity level;
    !                     this threshold configures until which level
    !                     messages will be outputed.
    !
    implicit none

    ! Locals:
    logical, save     :: alreadyRead = .false.
    integer           :: ierr, status, verbStrLength
    character(len=1)  :: verbosityStr

    ! Namelist variables
    logical :: arrayVertical  ! choose to use array vertical representation by default
    integer :: verbosity      ! maximum verbosity level of messages to be printed in the listing
    namelist /NAMMSG/verbosity, arrayVertical

    if (alreadyRead) then
      return
    else
      alreadyRead = .true.
    end if

    ! default namelist value
    status = 0
    call get_environment_variable('MIDAS_VERBOSITY_THRESHOLD', &
                                  verbosityStr, verbStrLength, status, .true.)
    if (status == 1) then
      ! MIDAS_VERBOSITY_THRESHOLD is not in the environment
      verbosity = msg_DEFAULT
    else if (status == 0) then
      ! MIDAS_VERBOSITY_THRESHOLD is defined
      read(verbosityStr, *) verbosity
    else if (status > 1) then
      call rti_abort('msg_readNml: Problem when getting the environment variable MIDAS_VERBOSITY_THRESHOLD')
    end if
    if (verbStrLength > 1) then
      call rti_abort('msg_readNml: MIDAS_VERBOSITY_THRESHOLD is only one positive digit')
    end if

    arrayVertical = .false.

    ! making sure namelist preprocessing completed
    if (.not. allocated(utl_flnml)) then
      call utl_readNml(fileMandatory_opt=.false.)
    end if

    if ( .not. utl_isNamelistPresent('NAMMSG','./flnml',failMode_opt='WARNING') ) then
      call msg( 'msg_readNml', 'NAMMSG is missing in the namelist. The default values will be taken.', &
                mpiAll_opt=.false., verb_opt=msg_ALWAYS)
    else
      call rti_tmg_start(181,'low-level--readNML')
      read(utl_flnml, nml=nammsg, iostat=ierr)
      if (ierr /= 0) call rti_abort('msg_readNml: Error reading namelist NAMMSG')
      if (mmpi_myid == 0) write(*,nml=nammsg)
      call rti_tmg_stop(181)
    end if
    msg_NML = verbosity
    call msg_setVerbThreshold(msg_NML, beSilent_opt=.true.)
    msg_arrayVertical = arrayVertical

  end subroutine msg_readNml

  !--------------------------------------------------------------------------
  ! msg_write (private)
  !--------------------------------------------------------------------------
  subroutine msg_write(origin, message, separator_opt)
    !
    ! :Purpose: Format and write message to default output
    !
    implicit none

    ! Arguments:
    character(len=*),           intent(in) :: origin        ! originating subroutine/function
    character(len=*),           intent(in) :: message       ! message to be printed
    character(len=*), optional, intent(in) :: separator_opt ! separator string between origin and message

    ! Locals:
    integer :: originLen, oneLineMsgLen, posIdx
    character(len=15) :: firstLineFormat, otherLineFormat
    character(len=msg_lineLen)  :: msgLine
    character(len=msg_lineLen)  :: readLine
    character(len=:), allocatable :: originTrunc, adjustedLine, separator

    if (present(separator_opt)) then
      separator = separator_opt
    else
      separator = ': '
    end if

    if (len(origin) > msg_lineLen) then
      originTrunc = origin(1:msg_lineLen)
    else
      originTrunc = origin
    end if
    originLen = len(originTrunc)

    oneLineMsgLen = msg_lineLen - originLen - len(separator)

    if (len(message) > oneLineMsgLen) then
      ! Multiple lines message
      ! format: "origin: message on the first line..........."
      !         "        second line........................."
      !         "        last line"
      posIdx = 0
      readLine = message(1:oneLineMsgLen+1)
      msgLine = msg_breakOnSpace(readLine)
      posIdx = posIdx + len(trim(msgLine)) +1

      if ( len(trim(msgLine)) > 0 ) then
        write(firstLineFormat,'(A,I2,A,I2,A,I2,A)') '(A',originLen,',A',len(separator),&
                                                    ',A', len(trim(msgLine)),')'

        write(*,firstLineFormat) originTrunc, separator, message(1:oneLineMsgLen)
        oneLineMsgLen = msg_lineLen - msg_indent - len(separator)
        do
          if ( posIdx >= len(message) ) then
            ! message printed
            return
          else if ( posIdx + oneLineMsgLen > len(trim(message)) ) then
            ! last line
            msgLine = message(posIdx+1:len(message))
          else
            ! neither first nor last
            readLine = message(posIdx+1:min(posIdx+oneLineMsgLen+1,len(message)))
            msgLine = msg_breakOnSpace(readLine)
          end if
          adjustedLine = adjustl(trim(msgLine))
          posIdx = posIdx + len(adjustedLine) +1
          write(otherLineFormat,'(A,I2,A,I2,A)') '(A',msg_indent,',A', &
                                                  len(adjustedLine),')'
          write(*,otherLineFormat) repeat(' ',msg_indent),adjustedLine
        end do
      else
        ! write an empty line
        write(*,*)
      end if
    else
      ! Single lines message
      ! format: "origin: short message"
    write(firstLineFormat,'(A,I2,A,I2,A, I2, A)') '(A',originLen,',A',len(separator), &
                                                  ',A',len(message),')'
      write(*,firstLineFormat) originTrunc, separator, message
    end if
    contains
      !----------------------------------------------------------------------
      ! msg_breakOnSpace (private)
      !----------------------------------------------------------------------
      function msg_breakOnSpace(line) result(shorterLine)
        !
        ! :Purpose: Breaks line on last full word
        !
        implicit none

        ! Arguments:
        character(len=*), intent(inout) :: line        ! line of text to be processed
        ! Result:
        character(len=msg_lineLen)      :: shorterLine ! resulting processed line of text

        ! Locals:
        integer :: idx, idxNewLine

        idxNewLine = scan(line, new_line(''))
        if ( idxNewLine == 0) then ! no new line
          idx = scan(trim(line),' ',back=.true.)
          if (idx == 0 .or. idx == len(trim(line)) ) then
            shorterLine = trim(line)
          else
            shorterLine = line(1:idx-1)
          end if
        else ! presence of a new line
          shorterLine = trim(line(1:idxNewLine-1))
        end if

      end function msg_breakOnSpace
  end subroutine msg_write

  !--------------------------------------------------------------------------
  ! msg_str2str (private)
  !--------------------------------------------------------------------------
  function msg_str2str(stringIn, trim_opt, quote_opt) result(string)
    !
    ! :Purpose: Trivial overloading (for uniformity of concatenation)
    !
    implicit none

    ! Arguments:
    character(len=*),  intent(in)  :: stringIn  ! input string to be processed
    logical, optional, intent(in)  :: trim_opt  ! choose to trim the string (possibly inside quotes)
    logical, optional, intent(in)  :: quote_opt ! choose to write preceding and following single quote "'" to insist it is a string
    ! Result:
    character(len=:), allocatable :: string    ! resulting string that was processed

    ! Locals:
    logical :: doTrim, showQuotes
    character(len=1)  :: quote

    if ( present(trim_opt) ) then
      doTrim = trim_opt
    else
      doTrim = .true.
    end if
    if ( present(quote_opt) ) then
      showQuotes = quote_opt
    else
      showQuotes = .true.
    end if
    if (showQuotes) then
      quote = "'"
    else
      quote = ''
    end if

    if (doTrim) then
      string = quote//trim(stringIn)//quote
    else
      string = quote//stringIn//quote
    end if

  end function msg_str2str

  !--------------------------------------------------------------------------
  ! msg_log2str (private)
  !--------------------------------------------------------------------------
  function msg_log2str(num) result(string)
    !
    ! :Purpose: Returns string representation of `logical` variable value
    !
    implicit none

    ! Arguments:
    logical,                      intent(in)  :: num    ! input logical variable to be interpreted
    ! Result:
    character(len=:), allocatable             :: string ! resulting string with logical value

    ! Locals:
    character(len=msg_num2strBufferLen) :: buffer

    write(buffer,*) num
    string = trim(adjustl(buffer))

  end function msg_log2str

  !--------------------------------------------------------------------------
  ! msg_int2str (private)
  !--------------------------------------------------------------------------
  function msg_int2str(num) result(string)
    !
    ! :Purpose: Returns string representation of `integer`
    !
    implicit none

    ! Arguments:
    integer,                      intent(in)  :: num    ! input integer variable to be interpreted
    ! Result:
    character(len=:), allocatable             :: string ! resulting string with integer value

    ! Locals:
    character(len=msg_num2strBufferLen) :: buffer

    write(buffer,*) num
    string = trim(adjustl(buffer))

  end function msg_int2str

  !--------------------------------------------------------------------------
  ! msg_int82str (private)
  !--------------------------------------------------------------------------
  function msg_int82str(num) result(string)
    !
    ! :Purpose: Returns string representation of `integer(8)`
    !
    implicit none

    ! Arguments:
    integer(8),                   intent(in)  :: num    ! input integer(8) variable to be interpreted
    ! Result:
    character(len=:), allocatable             :: string ! resulting string with integer value

    ! Locals:
    character(len=msg_num2strBufferLen) :: buffer

    write(buffer,*) num
    string = trim(adjustl(buffer))

  end function msg_int82str

  !--------------------------------------------------------------------------
  ! msg_real42str (private)
  !--------------------------------------------------------------------------
  function msg_real42str(num, digits_opt) result(string)
    !
    ! :Purpose: Returns string representation of `real(4)`
    !
    implicit none

    ! Arguments:
    real(4),                      intent(in) :: num        ! input real(4) variable to be interpreted
    integer, optional,            intent(in) :: digits_opt ! number of digits to include in output
    ! Result:
    character(len=:), allocatable            :: string     ! resulting string with variable's value

    ! Locals:
    character(len=20)                   :: readFmt, digitBuffer
    character(len=msg_num2strBufferLen) :: buffer

    if (present(digits_opt)) then
      write(digitBuffer, *) digits_opt
      write(readFmt,*) '(G20.'//trim(adjustl(digitBuffer))//')'
      write(buffer, readFmt) num
    else
      write(buffer,*) num
    end if
    string = trim(adjustl(buffer))

  end function msg_real42str

  !--------------------------------------------------------------------------
  ! msg_real82str (private)
  !--------------------------------------------------------------------------
  function msg_real82str(num, digits_opt) result(string)
    !
    ! :Purpose: Returns string representation of `real(8)`
    !
    implicit none

    ! Arguments:
    real(8),                      intent(in) :: num        ! input real(8) variable to be interpreted
    integer, optional,            intent(in) :: digits_opt ! number of digits to include in output
    ! Result:
    character(len=:), allocatable            :: string     ! resulting string with variable's value

    ! Locals:
    character(len=20)                   :: readFmt, digitBuffer
    character(len=msg_num2strBufferLen) :: buffer

    if (present(digits_opt)) then
      write(digitBuffer, *) digits_opt
      write(readFmt,*) '(G20.'//trim(adjustl(digitBuffer))//')'
      write(buffer, readFmt) num
    else
      write(buffer,*) num
    end if
    string = trim(adjustl(buffer))

  end function msg_real82str

  !--------------------------------------------------------------------------
  ! msg_charArray2str (private)
  !--------------------------------------------------------------------------
  function msg_charArray2str(array, vertical_opt) result(string)
    !
    ! :Purpose: Returns string representation of `character(len=*), dimension(:)`
    !
    implicit none

    ! Arguments:
    character(len=*),             intent(in) :: array(:)     ! input character string array
    logical, optional,            intent(in) :: vertical_opt ! choose to represent array vertically (default .false.)
    ! Result:
    character(len=:), allocatable            :: string       ! resulting string

    ! Locals:
    integer           :: arrIndex
    logical           :: vertical
    character(len=:), allocatable  :: sep

    if (present(vertical_opt)) then
      vertical = vertical_opt
    else
      vertical = msg_arrayVertical
    end if

    ! 'sep' and 'string' being allocatable, the code is allocating the
    ! memory automatically according to
    !     https://fortranwiki.org/fortran/files/character_handling_in_Fortran.html
    if (vertical) then
      sep = new_line('')//repeat(' ', msg_indent)
      string = '(/'//sep
    else
      sep = ', '
      string = '(/ '
    end if

    do arrIndex = 1, size(array)
      string = string//trim(array(arrIndex))
      if (arrIndex /= size(array)) string = string//sep
    end do
    string = string//' /)'

  end function msg_charArray2str

  !--------------------------------------------------------------------------
  ! msg_logArray2str (private)
  !--------------------------------------------------------------------------
  function msg_logArray2str(array, vertical_opt) result(string)
    !
    ! :Purpose: Returns string representation of `logical, dimension(:)`
    !
    implicit none

    ! Arguments:
    logical,           intent(in) :: array(:)     ! input array of logical variables
    logical, optional, intent(in) :: vertical_opt ! choose to represent the array vertically (default .false.)
    ! Result:
    character(len=:), allocatable :: string       ! resulting string

    ! Locals:
    integer           :: arrIndex
    logical           :: vertical
    character(len=:), allocatable  :: sep

    if (present(vertical_opt)) then
      vertical = vertical_opt
    else
      vertical = msg_arrayVertical
    end if

    if (vertical) then
      sep = new_line('')//repeat(' ', msg_indent)
      string = '(/'//sep
    else
      sep = ', '
      string = '(/ '
    end if

    do arrIndex = 1, size(array)
      string = string//msg_log2str(array(arrIndex))
      if (arrIndex /= size(array)) string = string//sep
    end do
    string = string//' /)'

  end function msg_logArray2str

  !--------------------------------------------------------------------------
  ! msg_intArray2str (private)
  !--------------------------------------------------------------------------
  function msg_intArray2str(array, vertical_opt) result(string)
    !
    ! :Purpose: Returns string representation of `integer, dimension(:)`
    !
    implicit none

    ! Arguments:
    integer,           intent(in) :: array(:)     ! input array of integer variables
    logical, optional, intent(in) :: vertical_opt ! choose to represent the array vertically (defaults .false.)
    ! Result:
    character(len=:), allocatable :: string       ! resulting string

    ! Locals:
    integer           :: arrIndex
    logical           :: vertical
    character(len=:), allocatable  :: sep

    if (present(vertical_opt)) then
      vertical = vertical_opt
    else
      vertical = msg_arrayVertical
    end if

    if (vertical) then
      sep = new_line('')//repeat(' ', msg_indent)
      string = '(/'//sep
    else
      sep = ', '
      string = '(/ '
    end if

    do arrIndex = 1, size(array)
      string = string//msg_int2str(array(arrIndex))
      if (arrIndex /= size(array)) string = string//sep
    end do
    string = string//' /)'

  end function msg_intArray2str

  !--------------------------------------------------------------------------
  ! msg_int8Array2str (private)
  !--------------------------------------------------------------------------
  function msg_int8Array2str(array, vertical_opt) result(string)
    !
    ! :Purpose: Returns string representation of `integer, dimension(:)`
    !
    implicit none

    ! Arguments:
    integer(8),        intent(in) :: array(:)     ! input array of integer variables
    logical, optional, intent(in) :: vertical_opt ! choose to represent the array vertically (defaults .false.)
    ! Result:
    character(len=:), allocatable :: string       ! resulting string

    ! Locals:
    integer           :: arrIndex
    logical           :: vertical
    character(len=:), allocatable  :: sep

    if (present(vertical_opt)) then
      vertical = vertical_opt
    else
      vertical = msg_arrayVertical
    end if

    if (vertical) then
      sep = new_line('')//repeat(' ', msg_indent)
      string = '(/'//sep
    else
      sep = ', '
      string = '(/ '
    end if

    do arrIndex = 1, size(array)
      string = string//msg_int82str(array(arrIndex))
      if (arrIndex /= size(array)) string = string//sep
    end do
    string = string//' /)'

  end function msg_int8Array2str

  !--------------------------------------------------------------------------
  ! msg_real4Array2str (private)
  !--------------------------------------------------------------------------
  function msg_real4Array2str(array, digits_opt, vertical_opt) result(string)
    !
    ! :Purpose: Returns string representation of `real(4), dimension(:)`
    !
    implicit none

    ! Arguments:
    real(4),           intent(in) :: array(:)     ! input array of real(4) variables
    integer, optional, intent(in) :: digits_opt   ! number of digits to include in output
    logical, optional, intent(in) :: vertical_opt ! choose to represent array vertically (default .false.)
    ! Result:
    character(len=:), allocatable :: string       ! resulting string

    ! Locals:
    integer           :: arrIndex
    logical           :: vertical
    character(len=:), allocatable  :: sep

    if (present(vertical_opt)) then
      vertical = vertical_opt
    else
      vertical = msg_arrayVertical
    end if

    if (vertical) then
      sep = new_line('')//repeat(' ', msg_indent)
      string = '(/'//sep
    else
      sep = ', '
      string = '(/ '
    end if

    do arrIndex = 1, size(array)
      string = string//msg_real42str(array(arrIndex), digits_opt=digits_opt)
      if (arrIndex /= size(array)) string = string//sep
    end do
    string = string//' /)'

  end function msg_real4Array2str

  !--------------------------------------------------------------------------
  ! msg_real8Array2str (private)
  !--------------------------------------------------------------------------
  function msg_real8Array2str(array, digits_opt, vertical_opt) result(string)
    !
    ! :Purpose: Returns string representation of `real(8), dimension(:)`
    !
    implicit none

    ! Arguments:
    real(8),           intent(in) :: array(:)     ! input array of real(4) variables
    integer, optional, intent(in) :: digits_opt   ! number of digits to include in output
    logical, optional, intent(in) :: vertical_opt ! choose to represent array vertically (default .false.)
    ! Result:
    character(len=:), allocatable :: string       ! resulting string

    ! Locals:
    integer           :: arrIndex
    logical           :: vertical
    character(len=:), allocatable  :: sep

    if (present(vertical_opt)) then
      vertical = vertical_opt
    else
      vertical = msg_arrayVertical
    end if

    if (vertical) then
      sep = new_line('')//repeat(' ', msg_indent)
      string = '(/'//sep
    else
      sep = ', '
      string = '(/ '
    end if

    do arrIndex = 1, size(array)
      string = string//msg_real82str(array(arrIndex), digits_opt=digits_opt)
      if (arrIndex /= size(array)) string = string//sep
    end do
    string = string//' /)'

  end function msg_real8Array2str

end module message_mod
