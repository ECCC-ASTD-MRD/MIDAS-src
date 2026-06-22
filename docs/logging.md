# Data output, logging and execution monitoring in MIDAS

MIDAS has some dedicated functionalities to output information to the user (accessible
generally through the listings).  Those should be used for almost all types of
informations: execution tracking, technical information or scientific data.
[Namelists outputs](#namelists) and `utilities_mod` outputs are exceptions to this.


## Why we use `message_mod`

The idea is to standardize outputs from MIDAS, to allow for efficient reading and
searching through the listing and easier maintenance and debugging for others and
your future-self!  If every developer uses built-in `write(*,format)` statements
in their code, we'll end up with very diverse rendering in the listing making these
tasks more arduous.  By using [`message_mod`](/src/modules/message_mod.f90) the
outputs are cleary identifiable with standard formating and labeling, and can be
triggered for specific run contexts such as debugging or operations.

Another very important motivation is to abstract `write()` statements inside a
module which allows to modify its behavior such that all the code inherit the modifications.


## Basic usage

To use `message_mod`, first import it in your modules and programs:
```fortran
use message_mod
```

Then, to output a string, simply call `msg()` by specifying a label (generally
the __origin__ of the message, a program or subroutine name) and the string:
```fortran
call msg('thisSubroutine', 'Everything is running smoothly - enjoy!')
```
```fortran
character(len=100)  :: messageForTheUser
messageForTheUser = 'Hello MIDAS user!'
call msg('thisProgram', trim(messageForTheUser))
```
That's (almost) it! :wink:

Note that MIDAS being a constantly evolving library, not all modules or programs
already use `message_mod` functionalities; a lot of code was preexisting its introduction.
As it is with the rest of the [coding standards](./codingStandards.md), you are
expected to
* use it when introducing new code;
* improve sections you work with, by replacing naked `write()` statements with
  the `message_mod` subroutines.

It is also a good practice to preprocess the namelist reading in programs using
`utl_readNml()` __before__ calling any `message_mod` subroutine.

### Verbosity and context threshold

`message_mod` defines message __verbosity levels__ to address different run contexts.
The lower the level, the more contexts in which the message will be output.  The
message verbosity level reflects both importance and generality.  Here is the reference
scale we use:
* `msg_ALWAYS` : always printed, irrespectively of threshold
* 0 : critical, should always be printed
* 1 : default priority, printed in operational context
* 2 : detailed output, provides extra information (default for system tests)
* 3 : intended for developers, provide even more detailed information for debugging
      or specific diagnostics
* `msg_NEVER` : never printed, irrespectively of threshold

To specify the verbosity level of a message, you need to pass the `integer, optional`
argument `verb_opt` to `msg()`:
```fortran
character(len=100)  :: criticalMessage
character(len=100)  :: runtimeImportantMessage
character(len=100)  :: debuggingMessage
! ... some code that initialize these strings
call msg('thisProgram', trim(criticaMessage), verb_opt=0)
! ...
call msg('thisProgram', trim(runtimeImportantMessage)) ! `verb_opt=1` is the default
! ...
call msg('thisProgram', trim(debuggingMessage), verb_opt=3)
```

Correspondingly, the runtime context has a __verbosity threshold__.
At any given time, a program using `message_mod` has a defined threshold; any message
with a verbosity level lower or equal to the threshold will be output.  The default
threshold is `msg_DEFAULT = 1` (defined in `message_mod`).

You can modify the threshold in three different ways:
1. locally in the code with the subroutine `msg_setVerbThreshold()`
2. for a given program configuration or test through the namelist variable `&NAMMSG VERBOSITY`
3. globally through the environment variable `MIDAS_VERBOSITY_THRESHOLD`

In most cases, the program namelist configuration will be enough as the runtime context will be
clear (development and debugging, system tests or operational).  But in some situations
you might want to define a scope with a different threshold.  Remember however
that runtime verbosity threshold acts on global scope (it is a private module variable),
so you'll probably want to reset it to it's previous value when the target scope exists:
```fortran
integer :: globalVerbThreshold
globalVerbThreshold = msg_getVerbThreshold()
call msg_setVerbThreshold(msg_ALWAYS)
call delicateProcess()
call msg_setVerbThreshold(globalVerbThreshold)
```

The third option using a `maestro` optional argument is intended mostly for debugging
purposes.  You can define a global verbosity threshold default by passing the environment
variable `MIDAS_VERBOSITY_THRESHOLD` when calling `maestro`.  This default value
will however be overridden if the namelist of a given program explicitely define
a threshold value.  You can set this default by passing the argument like this:
```bash
maestro -n /Tests -s submit -o '-args MIDAS_VERBOSITY_THRESHOLD=3'
```


### Debugging

It is customary while debugging to add some `write()` statements like this
```fortran
logical :: iAmDebugging
if (iAmDebugging) then
  write(*,*) 'the program reaches this point'
end if
```
and that's fine while developing.

But __it's not when you submit the merge request!__

Yet, don't necessarily delete those outputs; they might be very useful
for future debugging or even as an implicit documentation on some more critical
part of the code!  When you submit the merge request, you might replace those
lines with
```fortran
call msg('yourModule', 'the program reaches this point', verb_opt=3)
```
or simply remove the debugging `if-write()` block if you think it is no more relevant
even for future debugging - in doubt: keep it!


### MPI

By default, `msg()` output to every MPI process calling it, but it is not always
necessary and can clutters listings.  To restrain the output to the headnode, pass
the `logical, optional` argument `mpiAll_opt=.false.`:
```fortran
call msg('thisSubroutine', 'This will be printed only once', mpiAll_opt=.false.)
```


## Execution Flow Monitoring

To facilitate reading and searching in listings, it is important to leave traces
of the process in the call stack.  We thus add printouts in the source code indicating
the passage of the process at that point.  We are also interested in the memory
usage at different points in the execution.  For the same aformentioned reasons,
we want those informations to be standardized.  Two subroutines answer those needs:
`msg_section()` and `msg_memUsage()`.


### `msg_section()`
This subroutine is a preformatted wrapper around `msg()` to monitor code execution:
such as entering a subroutine or a section of the program.  It takes the same two
options we discussed in the previous sections: `verb_opt` and `mpiAll_opt` as well
as a third one: `description_opt`, a `character(len=*), optional`, which allows
for more detailed informations.  Here is an example of it's usage:
```fortran
program myMidasProgram

  implicit none
  use message_mod

  call msg_section('myMidasProgram', 'Section 1.')
  call thisSubroutine()
  call msg_section('myMidasProgram', 'Section 2.',  'terminating the program')

contains
  subroutine thisSubroutine()
    call msg_section('thisSubroutine', 'Entering the subroutine')
  end subroutine thisSubroutine

end program myMidasProgram
```
It would output
```
 ____________________________________________________________________________________________________
myMidasProgram >>> Section 1.
 ____________________________________________________________________________________________________
thisSubroutine >>> Entering the subroutine
 ____________________________________________________________________________________________________
myMidasProgram >>> Section 2. - terminating the program
```


## `msg_memUsage()`
This subroutine is meant to report memory usage at call time, it also allows
for `verb_opt` and `mpiAll_opt`.  Following, is a snippet from [`var.f90`](/src/programs/var.f90#L427)
that illustrates its usage:
```fortran
call col_setVco(columnTrlOnAnlIncLev,vco_anl)
call msg_memUsage('var')

! Setup and read observations
call inn_setupObs(obsSpaceData, hco_anl, 'VAR', obsMpiStrategy, varMode) ! IN
call msg_memUsage('var')

! Basic setup of columnData module
call col_setup
call msg_memUsage('var')
```


## Namelists
Every time a MIDAS program or subroutine reads a namelist, it will also print it
out to the listing.  The code dealing with looking for, reading and printing a
namelist looks like this (from `var.f90`):
```fortran
  if ( .not. utl_isNamelistPresent('NAMVAR','./flnml') ) then
    call msg('midas-var','namvar is missing in the namelist. ' // &
             'The default values will be taken.', mpiAll_opt=.false.)

  else
    ! read in the namelist NAMVAR
    call rti_tmg_start(181,'low-level--readNML')
    read(utl_flnml, nml=namvar, iostat=ierr)
    if( ierr /= 0) call rti_abort('midas-var: Error reading namelist')
    call rti_tmg_stop(181)
  end if
  if ( mmpi_myid == 0 ) write(*,nml=namvar)
```
The namelist output at the end,  __is not managed__ by `message_mod` - you should
follow the above model to read and output namelist content.


## Multi-types formating

Obviously, we are often led to output numerical or otherwise formatted data.  These
outputs should also be done, whenever possible, using `message_mod`.  Most cases
can be handled using the conversion interface function `str()` and built-in string
concatenation (`//`).  `str()` returns a string representation and handles different
types of arguments:
* `character(len=*)`
* `logical`
* `integer`
* `integer(8)`
* `real(4)`
* `real(8)`
* one dimensional arrays of these types

It's output can then be concatenated into more complex strings.  For instance,
you can combine different types like this:
```fortran
integer               :: intVal
real(8)               :: real8Val
logical               :: logVal
real(4)               :: realArray(10)

intVal = 3
real8Val = 1D0/7D0
logVal = .true.
realArray = (/1.1, &
              2.22, &
              3.333, &
              4.4444, &
              5.55555, &
              6.666666, &
              7.7777777, &
              8.88888888, &
              9.9e9, &
              2.71828182845904523e9/)

call msg('testing string representation', &
         "First, let's print an integer, such as " // str(intVal) // ".  " // &
         "A double, 1/7, but with only 6 digits : " // str(real8Val, digits_opt=6) // &
         ".  Booleans: " // str(logVal) // " or " // str(.false.) // &
         ".  Ok, but what about arrays?  " // &
         "Sure.  There are two ways to do so: horizontally (the default): " // &
         str(realArray, digits_opt=3) // new_line('') // &
         "Or vertically (here with full precision): " // &
         str(realArray, vertical_opt=.true.) // new_line('') // &
         "Long string can also be passed, and they will neatly respect the" // &
         " indentation and line width: " // &
         "Lorem ipsum dolor sit amet, consectetur adipiscing elit, sed do " // &
         "eiusmod tempor incididunt ut labore et dolore magna aliqua. Ut enim " // &
         "ad minim veniam, quis nostrud exercitation ullamco laboris nisi ut " // &
         "aliquip ex ea commodo consequat. Duis aute irure dolor in reprehenderit " // &
         "in voluptate velit esse cillum dolore eu fugiat nulla pariatur. Excepteur " // &
         "sint occaecat cupidatat non proident, sunt in culpa qui officia deserunt " // &
         "mollit anim id est laborum.")
```
This will output:
```
testing string representation: First, let's print an integer, such as 3.  A double, 1/7, but with
    only 6 digits : 0.142857.  Booleans: T or F.  Ok, but what about arrays?  Sure.  There are
    two ways to do so: horizontally (the default): (/ 1.10, 2.22, 3.33, 4.44, 5.56, 6.67, 7.78,
    8.89, 0.990E+10, 0.272E+10 /)
    Or vertically (here with full precision): (/
    1.100000
    2.220000
    3.333000
    4.444400
    5.555550
    6.666666
    7.777778
    8.888889
    9.9000003E+09
    2.7182817E+09 /)
    Long strings can also be passed, and they will neatly respect the indentation and line width:
    Lorem ipsum dolor sit amet, consectetur adipiscing elit, sed do eiusmod tempor incididunt ut
    labore et dolore magna aliqua. Ut enim ad minim veniam, quis nostrud exercitation ullamco
    laboris nisi ut aliquip ex ea commodo consequat. Duis aute irure dolor in reprehenderit in
    voluptate velit esse cillum dolore eu fugiat nulla pariatur. Excepteur sint occaecat
    cupidatat non proident, sunt in culpa qui officia deserunt mollit anim id est laborum.
testing tailored output: '  3.1416  1.4142'
```
The different implementations of the generic interface `str()` can take different
optional arguments depending on the mandatory argument type (such as illustrated
above).  You can consult [`message_mod`](/src/modules/message_mod.f90#L31) for details
on those.  Note that passing a `character(len=*)` to `str()` will implicitely trim
the output.

### Edge cases

It is possible that you'd still want tailored formating.  We ask that, whenever
possible, you still use `message_mod`; you can format using `write()` and pass
it to `str()` like this:
```fortran
character(len=100) :: formattedString
character(len=100) :: someFormat
! ...
someFormat = '(A10,A10,2(I8,2x),4(F9.2,2x))'
write(formattedString, trim(someFormat)) 'mdlcld0U', stnId, headerIndex, bodyIndex_u, zlat, zlon,&
  obsPress/100., newObsPress/100., modPressBottom, modPressTop
call msg('testing tailored output', str(formattedString))
```
