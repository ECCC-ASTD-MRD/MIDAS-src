# Logging and program flow monitoring in MIDAS

MIDAS has some dedicated functionalitiesto output information the the user.  Those informations can be of different types
* program flow monitoring
* technical information
* scientific information (with the exclusion output data, still a summary of such data would be considered scientific information
In most use cases, the user will access these information through the output listings.

With very few exceptions (see **TODO**), these information are passed through the use of the module [`message`](src/modules/message_mod.f90).


## Why we use `message_mod`

The idea is to standardize outputs from MIDAS.  If every developper uses the built-in `write(*,*)` statement in their code, we'll end up with very diverse formating in the listing and it will make them less easy to understand for other developpers (ans often future self!) and make maintenance and debugging more difficult.  By using `message_mod` the outputs are cleary identifiable with standard formating and taging and can be triggered only for specific run context such as debugging or operations.
Another very important motivation to abstract the core output functionality inside a module is to allow to modify its behavior such that all the code inherit the modification without the developper having to `grep` for all `write()` and re-apply it at all those places.
 
## Basic usage

To use `message_mod` it needs to be imported in your modules and programs:
```fortran
use message_mod
```

Then to output a string, simply call `msg()` by specifying the __origin__ of the message (generally a program or subroutine name) and the string:
```fortran
call msg('thisSubroutine', 'Everything is running smoothly - enjoy!')
```
```fortran
character(len=100)  :: messageForTheUser
messageForTheUser = 'Hello MIDAS user!'
call msg('thisProgram', trim(messageForTheUser))
```
That's (almost) it! :wink:

Note that MIDAS being a constantly evolving library, not all modules or programs already use `message_mod` functionalities; a lot of code was preexisting its introduction.
As it is with the rest of the coding standards, you are expected to
* use it when introducing new code;
* improve sections you work with, by replacing naked `write` statements with the `message_mod` subroutines.

Thank you!!

### Verbosity

As mentioned, not all messages are relevant to all context.  This is why you will probably do this when developping:
```fortran
logical :: iAmDebugging
if iAmDebugging then
  write(*,*) 'the program reaches this point'
end if
```
and that's fine while devedlopping.

But __it's not ok when you submit a merge request!__.  Yet, don't necessarily delete those outputs; they might be very useful for future debugging!
When you'll submit the merge request, you might replace those lines with
```fortran
call msg('yourModule', 'the program reaches this point', verb_opt=3)
```

`message_mod` defines message __verbosity levels__ to address different run contexts.  The lower the level, the more contexts in which the message will be outputed.  The message verbodity level reflecta both its importance as well as generality.  Here is the reference scale we use:

* `msg_ALWAYS` : always printed, irrespectively of threshold
* 0 : critical, should always be printed
* 1 : default priority, printed in operational context
* 2 : detailed output, provides extra information (default for system tests)
* 3 : intended for developers, printed for debugging or specific diagnostcs
* `msg_NEVER` : never printed, irrespectively of threshold

To specify the verbosity level of a message, you need to pass an `optional` argument to `msg()`:
```fortran
character(len=100)  :: criticalMessage
character(len=100)  :: runtimeImportantMessage
character(len=100)  :: deggingMessage
! ... some code that initialize those strings
call msg('thisProgram', trim(criticaMessage), verb_opt=0)
! ...
call msg('thisProgram', trim(runtimeImportantMessage), verb_opt=1)
! ...
call msg('thisProgram', trim(debuggingMessage), verb_opt=3)
```

Correspondingly, the runtime context have a __verbosity threshold__.
At any given time, a program using `message_mod` has a defined threshold; any message with a verbosity level lower or equal to the threshold will be outputed.
The default threshold is `msg_DEFAULT = 1` (defined in `message_mod`).

You can modify the threshold in two different ways:
1. globally through the namelist variable `&NAMMSG VERBOSITY`
2. locally in the code with the subroutine `msg_setVerbThreshold()`

In most cases, the global definition will be enough as the runtime context will be clear (development and debugging, system tests or operational).  But in some situation you might want to define a scope with a different threshold.  Remember however that runtime verbosity threshold act as a global variable (it is a private module variable), so you'll probably want to reset it to it's previous value:
```fortran
integer :: globalVerbThreshold
globalVerbThreshold = msg_getVerbThreshold()
call msg_setVerbThreshold(msg_ALWAYS)
call delicateProcess()
call msg_setVerbThreshold(globalVerbThreshold)
```

### MPI

It is sometime not necessary to print information from every MPI process, which is the default.
To restrain the output to the headnode, pass the `optional` argument `mpiAll_opt=.false.`:
```fortran
call msg('thisSubroutine', 'This will be printed only once', mpiAll_opt=.false.)
```


## Monitoring the process

To facilitate reading and searching in listings, it is important to leave traces of the process in the execution stack.
We thus add printouts in the source code indicating the passage of the process at that point in the program.
We are also interested in the memory usage at different point in the execution.
For the same aformentioned reasons, we want those informations to be standardized.
Two subroutines answer those needs:

### `msg_section()`
This subroutine is a preformatted wrapper around `msg()` to document the process evolution: entering a subroutine or a section of the program.
It takes the same two options we discussed in the previous sections: `verb_opt` and `mpiAll_opt` as well as a third one: `description_opt`.  Here is an example of it's usage:
```fortran
program myMidasProgram

  implicit none
  use message_mod

  call msg_section('myMidasProgram', 'Section 1.')
  call thisSubroutine()
  call msg_section('myMidasProgram', 'Section 2.',  'terminating the program')
  ! using optional third argument to add a precision
  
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

The other important subroutine is `msg_memUsage()`.  Again it is a `msg()` wrapper meant to report memory usage at time of call.
Following is a snippet from [`var.f90`](src/programs/var.f90) to illustrate its usage:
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


## Formatted outputs and edge cases

### Namelists

### Multi-types formating
```fortran
call msg('int_tInterp_gsv', 'numStepIn='//str(numStepIn)&
         //',numStepOut='//str(numStepOut), mpiAll_opt=.false.)
```
```fortran
write(strDummy,'(A10,A10,2(I8,2x),4(F9.2,2x))') 'mdlcld0U', stnId, headerIndex, bodyIndex_u, zlat, zlon, obsPress/100., newObsPress/100., modPressBottom, modPressTop
call msg('swd_detectModelCloud', strDummy, verb_opt=3)
```

### Arrays

### Abort messages



## Namelists
