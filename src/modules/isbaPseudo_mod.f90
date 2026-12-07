
module isbaPseudo_mod
  !
  ! MODULE isbaPseudo_mod (prefix='isba' category='1. High-level functionality')
  !
  !:Purpose: Apply the pseudo analysis procedure on ISBA fields
  !
  use rmn_fst98
  use rmn_date
  use tdpack
  use runtimeInfo_mod
  use message_mod
  use utilities_mod

  implicit none

  save
  private

  ! Public routines
  public :: isba_processing

  ! private interface
  interface readfld
    module procedure readfld_ipScalar
    module procedure readfld_ipVector
  end interface readfld

contains

  !--------------------------------------------------------------------------
  ! isba_processing
  !--------------------------------------------------------------------------
  subroutine isba_processing(inputPseudoAnal, inputIncrements, outputPseudoAnal, outputHistory,   &
                             snowIceThreshold, frozenSoilThreshold, precipitationTreshold,        &
                             lowLevelWindsThreshold, daylightTheshold, level, leadTimeInHours, validHour, &
                             rejection, etiket)
    !
    !  :Purpose: Calculate the rejection factor for all points on the
    !            grid. Store the result in history file.
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: inputPseudoAnal  ! filename of the input file
    character(len=*), intent(in) :: inputIncrements  ! filename of the previous increments
    character(len=*), intent(in) :: outputPseudoAnal ! filename for the new I0 and I1 fields
    character(len=*), intent(in) :: outputHistory    ! filename of the history file
    real,             intent(in) :: snowIceThreshold       ! threshold for snow or ice presence
    real,             intent(in) :: frozenSoilThreshold    ! threshold for frozen soil
    real,             intent(in) :: precipitationTreshold  ! threshold for precipitation preceding or following the analysis time
    real,             intent(in) :: lowLevelWindsThreshold ! threshold for low-level winds
    real,             intent(in) :: daylightTheshold       ! threshold for daylight corrections
    integer,          intent(in) :: level ! ip1 value of the surface fields
    integer,          intent(in) :: leadTimeInHours ! value of 'ip2' for input fields
    real,             intent(in) :: validHour       ! Hour of the day of the valid analysis date (default: 0)
    logical,          intent(in) :: rejection ! When '.false.', apply only the first rejection criteria (default: .true.)
    character(len=*), intent(in) :: etiket ! etiket of the output field

    ! Locals:
    integer :: ni, nj  ! dimensions of the input and output grids
    integer :: iunin   ! Input file
    integer :: iunincr ! File containing fields to increment
    integer :: iunhist ! History file
    integer :: iunout  ! Output file for incremented fields
    integer :: grid(3) ! Grid definition

    ! open input files
    call openFile(inputPseudoAnal, iunin,   readonly = .true.)
    call openFile(inputIncrements, iunincr, readonly = .true.)
    ! open output files
    call openFile(outputPseudoAnal, iunout,  readonly = .false.)
    call openFile(outputHistory,    iunhist, readonly = .false.)

    ! Copy the input tictic-tactac into each output file
    call copyGridInformation(iunin, inputPseudoAnal, iunout, outputPseudoAnal, etiket, ni, nj, grid)
    call copyGridInformation(iunin, inputPseudoAnal, iunhist, outputHistory, etiket)

    call isba_reject(ni, nj, grid,                                                     &
                     snowIceThreshold, frozenSoilThreshold, precipitationTreshold,     &
                     lowLevelWindsThreshold, daylightTheshold, level, leadTimeInHours, &
                     iunin, inputPseudoAnal, iunhist, outputHistory, etiket)

    call isba_anal(ni, nj, grid, level, leadTimeInHours, validHour, rejection, &
                   iunin, inputPseudoAnal, iunincr, inputIncrements,           &
                   iunhist, outputHistory, etiket)

    call isba_increments(ni, nj, grid, iunincr, inputIncrements,           &
                         iunout, outputPseudoAnal, iunhist, outputHistory, &
                         etiket)

    ! close all opened files
    call closeFile(inputPseudoAnal, iunin)
    call closeFile(inputIncrements, iunincr)
    call closeFile(outputPseudoAnal, iunhist)
    call closeFile(outputHistory, iunout)

  end subroutine isba_processing

  !--------------------------------------------------------------------------
  ! isba_reject
  !--------------------------------------------------------------------------
  subroutine isba_reject(ni, nj, grid,                                                     &
                         snowIceThreshold, frozenSoilThreshold, precipitationTreshold,     &
                         lowLevelWindsThreshold, daylightTheshold,                         &
                         level, leadTimeInHours, iunin, inputFileName, iuninout, fileName, &
                         etiketOutput)
    !
    !  :Purpose: Calculate the rejection factor for all points on the
    !            grid. Store the result in history file.
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: ni ! dimension of the input grid in the i-direction
    integer, intent(in) :: nj ! dimension of the input grid in the j-direction
    integer, intent(in) :: grid(3) ! grid ids of the fields
    real,    intent(in) :: snowIceThreshold       ! threshold for snow or ice presence
    real,    intent(in) :: frozenSoilThreshold    ! threshold for frozen soil
    real,    intent(in) :: precipitationTreshold  ! threshold for precipitation preceding or following the analysis time
    real,    intent(in) :: lowLevelWindsThreshold ! threshold for low-level winds
    real,    intent(in) :: daylightTheshold       ! threshold for daylight corrections
    integer, intent(in) :: level ! ip1 value of the surface fields
    integer, intent(in) :: leadTimeInHours ! value of 'ip2' for input fields
    integer,          intent(in) :: iunin         ! IO unit for the input file
    character(len=*), intent(in) :: inputFileName ! filename of the input file
    integer,          intent(in) :: iuninout      ! IO unit for the history file
    character(len=*), intent(in) :: fileName      ! filename of the history file
    character(len=*), intent(in) :: etiketOutput  ! etiket of the output field

    ! Locals:
    logical :: pr18ok, pr06ok

    integer :: i, j
    integer :: lip1(2),lip2(2),lip3(2)
    integer :: nii,njj,nkk
    integer :: ier,key
    integer :: date,deet
    integer :: npas,nbits,datyp,ip1,ip2,ip3
    integer :: ig1,ig2,ig3,ig4,swa,lng,dltf,ubc
    integer :: extra1,extra2,extra3

    real :: frozen
    real :: precip1, precip2, precipavg
    real :: wind
    real :: coeff1, coeff2

    character(len=4)  :: nomvar
    character(len=2)  :: typvar
    character(len=1)  :: grtyp
    character(len=12) :: etiket

    ! Define variable-size arrays to be allocated later %%
    real, allocatable, dimension(:,:) :: mg
    real, allocatable, dimension(:,:) :: ga
    real, allocatable, dimension(:,:) :: ws
    real, allocatable, dimension(:,:) :: w2
    real, allocatable, dimension(:,:) :: wf
    real, allocatable, dimension(:,:) :: pr6
    real, allocatable, dimension(:,:) :: prm6
    real, allocatable, dimension(:,:) :: prp6
    real, allocatable, dimension(:,:) :: uu
    real, allocatable, dimension(:,:) :: vv
    real, allocatable, dimension(:,:) :: fsgrnd
    real, allocatable, dimension(:,:) :: fstop
    real, allocatable, dimension(:,:) :: rej
    real, allocatable, dimension(:,:) :: rej1
    real, allocatable, dimension(:,:) :: rej2
    real, allocatable, dimension(:,:) :: rej3
    real, allocatable, dimension(:,:) :: rej4
    real, allocatable, dimension(:,:) :: rej5
    real, allocatable, dimension(:,:) :: rej6
    real, allocatable, dimension(:,:) :: rej7
    real, allocatable, dimension(:,:) :: solm

    pr18ok = .true.
    pr06ok = .true.

    ! ------------------------------------------------------------------
    !     Allocate memory
    ! ------------------------------------------------------------------

    allocate( mg(ni,nj) );        allocate( ga(ni,nj) )
    allocate( ws(ni,nj) );        allocate( w2(ni,nj) )
    allocate( wf(ni,nj) );        allocate( pr6(ni,nj) )
    allocate( prm6(ni,nj) );      allocate( prp6(ni,nj) )
    allocate( uu(ni,nj) );        allocate( vv(ni,nj) )
    allocate( fsgrnd(ni,nj) );    allocate( fstop(ni,nj) )

    allocate( rej(ni,nj) ) ;      allocate( rej1(ni,nj) )
    allocate( rej2(ni,nj) );      allocate( rej3(ni,nj) )
    allocate( rej4(ni,nj) );      allocate( rej5(ni,nj) )
    allocate( rej6(ni,nj) );      allocate( rej7(ni,nj) )

    allocate( solm(ni,nj) )

    ! ------------------------------------------------------------------
    !     Read all necessary variables
    ! ------------------------------------------------------------------

    !    ------------------------------------------------------------
    !     Precip fields:
    !
    !     Module can function if some fields are missing by ajusting
    !     weights. If both accumulation are missing, module aborts.
    !    ------------------------------------------------------------
    nomvar = 'PR'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, leadTimeInHours+6, 0, &
                 .false., prp6, key, 2, 0.0, 0.0, inputFileName)
    if ( key .lt. 0 ) then
      pr18ok = .false.
    else
      call READFLD(nomvar, iunin, ni, nj, grid, 0, leadTimeInHours-6, 0, &
                   .false., prm6, key, 2, 0.0, 0.0, inputFileName)
      if ( key .lt. 0 ) pr18ok = .false.
    end if

    call READFLD(nomvar, iunin, ni, nj, grid, 0, 6, 0, &
                 .false., pr6, key, 2, 0.0, 0.0, inputFileName)
    if ( key .lt. 0 ) pr06ok = .false.

    if ( pr18ok .and. pr06ok ) then
      coeff1 = 0.67
      coeff2 = 0.33
    else if ( pr18ok ) then
      coeff1 = 0.5
      coeff2 = 0.0
    else if ( pr06ok ) then
      coeff1 = 0.0
      coeff2 = 1.0
    else
      call rti_abort('isba_reject: Could not find the ''PR'' field in the file ''' // trim(inputFileName) // '''')
    end if

    !    ------------------------------------------------------------
    !     Land/Sea mask:
    !
    !     Can come from either R100 or R212
    !    ------------------------------------------------------------

    nomvar = 'MG'
    call READFLD(nomvar, iunin, ni, nj, grid, -1, -1, -1, &
                 .false., mg, key, 1, 0.0, 1.0, inputFileName)

    nomvar = '2F'
    call READFLD(nomvar, iunin, ni, nj, grid, -1, -1, -1, &
                 .false., ga, key, 1, 0.0, 1.0, inputFileName)

    !    ------------------------------------------------------------
    !     Winds
    !
    !     Preferentially taken from 6 hour forecast. Try getting
    !     leadTimeInHours-hour forecast if unsuccessful.
    !    ------------------------------------------------------------

    lip1(1) = level
    lip1(2) = level
    lip2(1) = 6
    lip2(2) = leadTimeInHours
    lip3(1) = 0
    lip3(2) = 0
    nomvar = 'UU'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., uu, key, 0, 0.0, 0.0, inputFileName)
    nomvar = 'VV'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., vv, key, 0, 0.0, 0.0, inputFileName)

    !    ------------------------------------------------------------
    !     Various fields
    !
    !     Preferentially taken from leadTimeInHours-hour forecast. Try getting
    !     6-hour forecast if unsuccessful.
    !    ------------------------------------------------------------

    lip1(1) = 0
    lip1(2) = 0
    lip2(1) = leadTimeInHours
    lip2(2) = 6
    lip3(1) = 2
    lip3(2) = 2
    nomvar = 'I1'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .true., w2, key, 1, 0.0, 2.0, inputFileName)

    lip1(1) = 0
    lip1(2) = 0
    lip2(1) = leadTimeInHours
    lip2(2) = 6
    lip3(1) = 0
    lip3(2) = 0
    nomvar = 'I5'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., ws, key, 2, 0.0, 0.0, inputFileName)
    nomvar = 'I2'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., wf, key, 1, 0.0, 2.0, inputFileName)
    nomvar = 'FB'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., fsgrnd, key, 1, 0.0, 2000.0, inputFileName)
    nomvar = 'IV'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., fstop, key, 1, 0.0, 2000.0, inputFileName)

    ! ------------------------------------------------------------------
    !     Calculate the rejection mask
    ! ------------------------------------------------------------------

    !    ------------------------------------------------------------
    !     First rejection factor: NO LAND ... ONLY WATER
    !
    !     reject6 = 0.0 over WATER; remains 1.0 over LAND
    !    ------------------------------------------------------------

    solm=mg*(1.-ga)
    rej1 = MAX( MIN( ( ( solm - 0.1 ) / 0.8 ), 1. ) , 0. )

    !    ------------------------------------------------------------
    !     Second rejection factor: SURFACE IS COVERED BY SNOW OR ICE
    !
    !     reject2 = MAX( 1.0-ws/snowIceThreshold, 0.0 )
    !    ------------------------------------------------------------

    rej2(:,:) = MAX( 1.0-ws(:,:)/snowIceThreshold, 0.0 )

    !    ------------------------------------------------------------
    !     Third rejection factor: SOIL IS PARTIALLY FROZEN
    !
    !     reject3 = MAX( 1.0-frozen/frozenSoilThreshold, 0.0 )
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        frozen = wf(i,j) / max(1.0e-6, w2(i,j)+wf(i,j) )
        !frozen = wf(i,j) / ( w2(i,j)+wf(i,j) )
        rej3(i,j) = MAX( 1.0-frozen/frozenSoilThreshold, 0.0 )
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Fourth rejection factor: THERE IS PRECIPITATION IN THE
    !                              6 HOURS PRECEDING OR FOLLOWING
    !                              THE TIME OF THE PSEUDO-ANALYSIS
    !
    !                              FOR THIS WE USE THE LAST TWO
    !                              PRECIPITATION FORECASTS, i.e. THE
    !                              6h trial (pr6), THE
    !                              12h forecast (prp6) AND THE
    !                              24h forecast (prp6)
    !
    !     Note: We must watch out for filtering effects on the
    !           precip fields which can lead to negative
    !           accumulations and cause rejection factors > 1.
    !
    !           Ideal solution is to always use unfiltered precip
    !           for this calculation. Cap is implemented to prevent
    !           reject > 1 in all cases.
    !
    !     reject4 = MAX( 1.0-precipavg/precipitationTreshold, 0.0 )
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        if ( coeff1 > 0 ) then
          precip1   = 1000.*( MAX(0.0, prp6(i,j) - prm6(i,j)) )
        end if
        if ( coeff2 > 0 ) then
          precip2   = 1000.* pr6(i,j)
        end if

        if ( coeff1 > 0 .and. coeff2 > 0 ) then
          precipavg = coeff2 * precip2 + coeff1 * precip1
        elseif ( coeff2 > 0 ) then
          precipavg = coeff2 * precip2
        elseif ( coeff1 > 0 ) then
          precipavg = coeff1 * precip1
        end if

        rej4(i,j) = MAX( 1.0-precipavg/precipitationTreshold, 0.0 )
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Fifth rejection factor: LOW-LEVEL WIND IS TOO STRONG
    !
    !     reject5 = MAX( 2.0-wind/lowLevelWindsThreshold, 0.0 )
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        wind = uu(i,j)*uu(i,j) + vv(i,j)*vv(i,j)
        wind = SQRT( wind )
        rej5(i,j) = MIN( MAX( 2.0-wind/lowLevelWindsThreshold, 0.0 ), 1.0 )
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Sixth rejection factor: SKY IS NOT CLEAR ENOUGH
    !
    !     reject6 = MIN( fsgrnd/(0.5*fstop), 1.0 )
    !
    !     NOTE: fstop is not permitted to
    !    ------------------------------------------------------------

    rej6(:,:) = 0.0
    where ( fstop .GT. 0.0 ) &
         rej6(:,:) = MIN( 2.0*fsgrnd(:,:)/fstop(:,:), 1.0 )

    !    ------------------------------------------------------------
    !     Seventh rejection factor: APPLY CORRECTIONS ONLY
    !                               UNDER DAYLIGHT
    !
    !     reject7 = MIN( fstop/daylightTheshold, 1.0 )
    !    ------------------------------------------------------------

    rej7(:,:) = MIN( fstop(:,:)/daylightTheshold, 1.0 )

    !    ------------------------------------------------------------
    !     Combine rejection masks to produce final mask
    !
    !     reject = reject1 * reject2 * reject3 * reject4 * reject5 *
    !              reject6 * reject7
    !    ------------------------------------------------------------

    rej(:,:) = rej1(:,:) * rej2(:,:) * rej3(:,:) * rej4(:,:) * &
               rej5(:,:) * rej6(:,:) * rej7(:,:)

    DO i=1,ni
      DO j=1,nj
        if (rej(i,j) .gt. 1.0 ) then
          print*,'WARNING: rej(',i,',',j,') = ',rej(i,j),' > 1.0 ', &
               ':: changed to 1.0'
          rej(i,j) = 1.0
        end if
      END DO
    END DO


    ! ------------------------------------------------------------------
    !     Write the reject field to history file
    !     It will be read there by the anal subroutine for now.
    ! ------------------------------------------------------------------

    ier = FSTPRM(key,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,     &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    call INCDAT ( date, date, npas*deet/3600 )

    ip1 = 0
    ip2 = 0
    ip3 = 0

    nomvar = 'RJ'
    call WRITFLD(iuninout, nomvar, rej,           &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YA'
    call WRITFLD(iuninout, nomvar, rej1,          &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YB'
    call WRITFLD(iuninout, nomvar, rej2,          &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YC'
    call WRITFLD(iuninout, nomvar, rej3,          &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YD'
    call WRITFLD(iuninout, nomvar, rej4,          &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YE'
    call WRITFLD(iuninout, nomvar, rej5,          &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YF'
    call WRITFLD(iuninout, nomvar, rej6,          &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YG'
    call WRITFLD(iuninout, nomvar, rej7,          &
                 date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    ! ------------------------------------------------------------------
    !     Deallocate memory
    ! ------------------------------------------------------------------

    deallocate ( mg, ga, ws, w2, wf )
    deallocate ( pr6, prp6, prm6, uu, vv )
    deallocate ( fsgrnd, fstop, rej)
    deallocate ( rej1, rej2, rej3, rej4, rej5, rej6, rej7)

  end subroutine isba_reject


  !--------------------------------------------------------------------------
  ! isba_anal
  !--------------------------------------------------------------------------
  subroutine isba_anal(NI, NJ, grid, level, leadTimeInHours, validHour, rejection, &
                       iunin, inputFileName, iunincr, inputIncrements,             &
                       iuninout, fileName, etiketOutput)

    !  :Purpose: Calculate the increments to apply to the surface
    !             temperature and soil water content fields for the
    !             sequential analysis. Rejection factor field is read
    !             from history file. Model error fields and increments
    !             are written to history file.
    !
    !             modified to read the first rejection criteria and to
    !             apply it to soil temperature as the only rejection
    !             criteria when the option no-reject-on-i0 is
    !             selected i.e. when 'rejection = .false.'.
    !
    !             Conversion a fortran90 pour avoir compatibilite avec
    !             les fonctions thermo qu_on prend maintenant dans
    !             modelutil
    !
    !             Dans les sections:
    !                Calculate the alpha and beta coefficients
    !                increments for soil water content (I1 field)
    !             On introduit respectivement les lignes:
    !                if(utl_isZero(rsmin(i,j))) rsmin(i,j)=1.0e-6
    !                if(utl_isZero(d2(i,j))) d2(i,j)=1.0e-6
    !             Pour eviter de generer des Nan pour beta1 (w2new)
    !             lorsque rsmin (d2) = 0.0.
    !             Avec l'ancien compilateur ca fonctionnait quand meme
    !             et on se retrouvait miraculeusement avec des valeurs
    !             de w2new = 0.0.
    !             Cette modification n'induit aucun changement dans
    !             les resultats parce que pour tous les points ou on a
    !             rsmin (d2) = 0.0, le numerateur est aussi = 0.0.

    implicit none

    ! Arguments:
    integer, intent(in) :: ni ! dimension of the input grid in the i-direction
    integer, intent(in) :: nj ! dimension of the input grid in the j-direction
    integer, intent(in) :: grid(3) ! grid ids of the fields
    integer, intent(in) :: level   ! ip1 value of the surface fields
    integer, intent(in) :: leadTimeInHours ! value of 'ip2' for input fields
    real,    intent(in) :: validHour       ! Hour of the day of the valid analysis date
    logical, intent(in) :: rejection ! When '.false.', apply only the first rejection criteria
    integer, intent(in) :: iunin   ! IO unit for the input file
    character(len=*), intent(in) :: inputFileName   ! filename of the input file
    integer,          intent(in) :: iunincr         ! IO unit for the input increment file
    character(len=*), intent(in) :: inputIncrements ! filename of the input increment file
    integer,          intent(in) :: iuninout        ! IO unit for the history file
    character(len=*), intent(in) :: fileName        ! filename of the history file
    character(len=*), intent(in) :: etiketOutput    ! etiket of the output field

    ! Locals:
    integer i,j
    integer deet2, date2
    integer lip1(2),lip2(2),lip3(2)
    integer hint
    integer ier,key
    integer date,deet, key1, key2
    integer npas,nbits,datyp,ip1,ip2,ip3
    integer ig1,ig2,ig3,ig4,swa,lng,dltf,ubc
    integer extra1,extra2,extra3
    integer nii,njj,nkk

    real julian, a, eot, dh
    real hfract
    real wwiltref, wfcref, dw, dwref
    real JJULIEN

    !     %% Standard file library variables %%
    character(len=4)  :: nomvar
    character(len=2)  :: typvar
    character(len=1)  :: grtyp
    character(len=12) :: etiket

    !     %% Define variable-size arrays to be allocated later %%
    real, allocatable, dimension(:,:) :: reject
    real, allocatable, dimension(:,:) :: reject1
    real, allocatable, dimension(:,:) :: hrmod
    real, allocatable, dimension(:,:) :: ttmod
    real, allocatable, dimension(:,:) :: ttanal
    real, allocatable, dimension(:,:) :: esanal
    real, allocatable, dimension(:,:) :: deltt
    real, allocatable, dimension(:,:) :: p0anal
    real, allocatable, dimension(:,:) :: hranal
    real, allocatable, dimension(:,:) :: delhr
    real, allocatable, dimension(:,:) :: long
    real, allocatable, dimension(:,:) :: solart

    real, allocatable, dimension(:,:) :: a0tint
    real, allocatable, dimension(:,:) :: a1tint
    real, allocatable, dimension(:,:) :: a2tint
    real, allocatable, dimension(:,:) :: b0tint
    real, allocatable, dimension(:,:) :: b1tint
    real, allocatable, dimension(:,:) :: b2tint
    real, allocatable, dimension(:,:) :: c0tint
    real, allocatable, dimension(:,:) :: c1tint

    real, allocatable, dimension(:,:) :: a0hint
    real, allocatable, dimension(:,:) :: a1hint
    real, allocatable, dimension(:,:) :: a2hint
    real, allocatable, dimension(:,:) :: b0hint
    real, allocatable, dimension(:,:) :: b1hint
    real, allocatable, dimension(:,:) :: b2hint
    real, allocatable, dimension(:,:) :: c0hint
    real, allocatable, dimension(:,:) :: c1hint

    real, allocatable, dimension(:,:) :: clay
    real, allocatable, dimension(:,:) :: veg
    real, allocatable, dimension(:,:) :: lai
    real, allocatable, dimension(:,:) :: rsmin
    real, allocatable, dimension(:,:) :: mg
    real, allocatable, dimension(:,:) :: d2

    real, allocatable, dimension(:,:) :: wwilt
    real, allocatable, dimension(:,:) :: wfc
    real, allocatable, dimension(:,:) :: ftx

    real, allocatable, dimension(:,:) :: alpha1
    real, allocatable, dimension(:,:) :: alpha2
    real, allocatable, dimension(:,:) :: beta1
    real, allocatable, dimension(:,:) :: beta2

    real, allocatable, dimension(:,:) :: dts
    real, allocatable, dimension(:,:) :: dtp
    real, allocatable, dimension(:,:) :: wg
    real, allocatable, dimension(:,:) :: w2
    real, allocatable, dimension(:,:) :: wgnew
    real, allocatable, dimension(:,:) :: w2new
    real, allocatable, dimension(:,:) :: dwg
    real, allocatable, dimension(:,:) :: dw2

    !     %% Data initialization %%

    real, parameter :: d1 = 0.01

    !     TABLES OF COEFFICIENTS FOR THE SOIL WATER PSEUDO ANALYSIS

    real, parameter :: a0t(0:24) =  (/    2.2252 ,                    &
         2.2453 ,  1.8274 ,  0.9998 , -0.1810 , -1.6346 , -3.2619,  &
         -4.9520 , -6.5897 , -8.0634 , -9.2728 , -10.135 , -10.592, &
         -10.612 , -10.194 , -9.3668 , -8.1859 , -6.7324 , -5.1051, &
         -3.4150 , -1.7773 , -0.3035 ,  0.9058 ,  1.7683 ,  2.2252  /)
    real, parameter :: a1t(0:24) = (/    5.2155 ,                     &
         4.9425 ,  4.1537 ,  2.9030 ,  1.2755 , -0.6178 , -2.6480,  &
         -4.6766 , -6.5654 , -8.1857 , -9.4271 , -10.205 , -10.466, &
         -10.193 , -9.4045 , -8.1537 , -6.5262 , -4.6329 , -2.6028, &
         -0.5742 ,  1.3147 ,  2.9350 ,  4.1763 ,  4.9542 ,  5.2155  /)
    real, parameter :: a2t(0:24) = (/    20.816 ,                     &
         20.362 ,  18.034 ,  13.989 ,  8.5025 ,  1.9491 , -5.2249,  &
         -12.531 , -19.470 , -25.570 , -30.416 , -33.676 , -35.129, &
         -34.676 , -32.348 , -28.302 , -22.816 , -16.263 , -9.0887, &
         -1.7831 ,  5.1563 ,  11.256 ,  16.102 ,  19.363 ,  20.816  /)
    real, parameter :: b0t(0:24) = (/   -0.9178 ,                     &
         -1.1563 , -1.7212 , -2.5739 , -3.6565 , -4.8950 , -6.2051, &
         -7.4975 , -8.6841 , -9.6841 , -10.429 , -10.869 , -10.973, &
         -10.734 , -10.170 , -9.3168 , -8.2343 , -6.9957 , -5.6857, &
         -4.3933 , -3.2066 , -2.2067 , -1.4615 , -1.0218 , -0.9178  /)
    real, parameter :: b1t(0:24) = (/   -36.166 ,                     &
         -34.871 , -32.379 , -28.859 , -24.552 , -19.750 , -14.782, &
         -9.9850 , -5.6868 , -2.1801 ,  0.2962 ,  1.5732 ,  1.5640, &
         0.2691 , -2.2231 , -5.7428 , -10.050 , -14.852 , -19.820,  &
         -24.617 , -28.915 , -32.422 , -34.898 , -36.175 , -36.166  /)
    real, parameter :: b2t(0:24) = (/    14.85  ,                     &
         11.331 ,  6.7689 ,  1.4729 , -4.1964 , -9.8525 , -15.110,  &
         -19.611 , -23.048 , -25.187 , -25.883 , -25.088 , -22.856, &
         -19.339 , -14.777 , -9.4809 , -3.8117 ,  1.8445 ,  7.1021, &
         11.603 ,  15.040 ,  17.179 ,  17.875 ,  17.080 ,  14.85   /)
    real, parameter :: c0t(0:24) = (/    263.42 ,                     &
         349.42 ,  412.41 ,  448.11 ,  454.08 ,  429.92 ,  377.27,  &
         299.72 ,  202.55 ,  92.393 , -23.251 , -136.50 , -239.64,  &
         -325.63 , -388.62 , -424.32 , -430.29 , -406.13 , -353.47, &
         -275.92 , -178.76 , -68.601 ,  47.043 ,  160.29 ,  263.42  /)
    real, parameter :: c1t(0:24) = (/   -382.86 ,                     &
         -502.96 , -608.86 , -693.36 , -750.69 , -776.95 , -770.34, &
         -731.32 , -662.55 , -568.72 , -456.21 , -332.70 , -206.70, &
         -86.506 ,  19.398 ,  103.89 ,  161.22 ,  187.48 ,  180.88, &
         141.86 ,  73.091 , -20.745 , -133.25 , -256.76 , -382.86  /)
    real, parameter :: a0h(0:24) = (/    0.7839 ,                    &
         0.9415 ,  1.1171 ,  1.2986 ,  1.4737 ,  1.6305 ,  1.7582, &
         1.8482 ,  1.8944 ,  1.8935 ,  1.8456 ,  1.7541 ,  1.6251, &
         1.4674 ,  1.2918 ,  1.1103 ,  0.9352 ,  0.7784 ,  0.6507, &
         0.5607 ,  0.5146 ,  0.5155 ,  0.5633 ,  0.6549 ,  0.7839  /)
    real, parameter :: a1h(0:24) = (/   -1.0428 ,                     &
         -0.6367 , -0.1640 ,  0.3432 ,  0.8503 ,  1.3227 ,  1.7282, &
         2.0393 ,  2.2346 ,  2.3010 ,  2.2338 ,  2.0377 ,  1.7259,  &
         1.3199 ,  0.8472 ,  0.3400 , -0.1671 , -0.6395 , -1.0451,  &
         -1.3561 , -1.5515 , -1.6178 , -1.5506 , -1.3545 , -1.0428  /)
    real, parameter :: a2h(0:24) = (/    4.8045 ,                     &
         3.5823 ,  2.4018 ,  1.3435 ,  0.4796 , -0.1312 , -0.4471,  &
         -0.4468 , -0.1301 ,  0.4814 ,  1.3459 ,  2.4045 ,  3.5852, &
         4.8074 ,  5.9878 ,  7.0461 ,  7.9100 ,  8.5208 ,  8.8368,  &
         8.8364 ,  8.5197 ,  7.9082 ,  7.0437 ,  5.9851 ,  4.8045  /)
    real, parameter :: b0h(0:24) = (/    0.1317 ,                     &
         0.1469 ,  0.1462 ,  0.1298 ,  0.0987 ,  0.0551 ,  0.0019,  &
         -0.0572 , -0.1182 , -0.1770 , -0.2295 , -0.2722 , -0.3021, &
         -0.3173 , -0.3166 , -0.3002 , -0.2691 , -0.2255 , -0.1723, &
         -0.1132 , -0.0522 ,  0.0066 ,  0.0591 ,  0.1018 ,  0.1317  /)
    real, parameter :: b1h(0:24) = (/    1.0135 ,                     &
         1.0835 ,  1.0707 ,  0.9760 ,  0.8057 ,  0.5715 ,  0.2894,  &
         -0.0215 , -0.3398 , -0.6441 , -0.9134 , -1.1295 , -1.2776, &
         -1.3476 , -1.3349 , -1.2401 , -1.0698 , -0.8356 , -0.5535, &
         -0.2427 ,  0.0757 ,  0.3799 ,  0.6493 ,  0.8654 ,  1.0135  /)
    real, parameter :: b2h(0:24) = (/   -1.2030 ,                     &
         -1.3016 , -1.2129 , -0.9430 , -0.5104 ,  0.0556 ,  0.7163, &
         1.4267 ,  2.1384 ,  2.8029 ,  3.3749 ,  3.8154 ,  4.0944,  &
         4.1930 ,  4.1043 ,  3.8344 ,  3.4018 ,  2.8358 ,  2.1751,  &
         1.4647 ,  0.7530 ,  0.0885 , -0.4835 , -0.9240 , -1.2030  /)
    real, parameter :: c0h(0:24) = (/   -21.064 ,                     &
         -24.499 , -26.028 , -25.553 , -23.103 , -18.847 , -13.074, &
         -6.1778 ,  1.3714 ,  9.0594 ,  16.362 ,  22.782 ,  27.882, &
         31.313 ,  32.843 ,  32.367 ,  29.917 ,  25.661 ,  19.888,  &
         12.992 ,  5.4428 , -2.2452 , -9.5479 , -15.968 , -21.064  /)
    real, parameter :: c1h(0:24) = (/    52.055 ,                    &
         58.369 ,  62.965 ,  65.530 ,  65.889 ,  64.018 ,  60.044, &
         54.238 ,  46.995 ,  38.810 ,  30.239 ,  21.868 ,  14.266, &
         7.9517 ,  3.3554 ,  0.7903 ,  0.4312 ,  2.3024 ,  6.2766, &
         12.083 ,  19.326 ,  27.511 ,  36.082 ,  44.453 ,  52.055  /)

    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------
    !     Begin subprogram processing
    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------

    write(*,333) level, leadTimeInHours, validHour

    ! ------------------------------------------------------------------
    !     Allocate memory
    ! ------------------------------------------------------------------

    allocate( reject (ni,nj) )
    allocate( reject1 (ni,nj) )
    allocate( hrmod (ni,nj) )
    allocate( ttmod (ni,nj) )
    allocate( ttanal (ni,nj) )
    allocate( esanal (ni,nj) )
    allocate( deltt (ni,nj) )
    allocate( p0anal (ni,nj) )
    allocate( delhr (ni,nj) )
    allocate( long (ni,nj) )
    allocate( solart (ni,nj) )
    allocate( hranal (ni,nj) )

    allocate( a0tint (ni,nj) )
    allocate( a1tint (ni,nj) )
    allocate( a2tint (ni,nj) )
    allocate( b0tint (ni,nj) )
    allocate( b1tint (ni,nj) )
    allocate( b2tint (ni,nj) )
    allocate( c0tint (ni,nj) )
    allocate( c1tint (ni,nj) )

    allocate( a0hint (ni,nj) )
    allocate( a1hint (ni,nj) )
    allocate( a2hint (ni,nj) )
    allocate( b0hint (ni,nj) )
    allocate( b1hint (ni,nj) )
    allocate( b2hint (ni,nj) )
    allocate( c0hint (ni,nj) )
    allocate( c1hint (ni,nj) )

    allocate( clay (ni,nj) )
    allocate( veg (ni,nj) )
    allocate( lai (ni,nj) )
    allocate( rsmin (ni,nj) )
    allocate( mg (ni,nj) )
    allocate( d2 (ni,nj) )

    allocate( wwilt (ni,nj) )
    allocate( wfc (ni,nj) )
    allocate( ftx (ni,nj) )

    allocate( alpha1 (ni,nj) )
    allocate( alpha2 (ni,nj) )
    allocate( beta1 (ni,nj) )
    allocate( beta2 (ni,nj) )

    allocate( dts (ni,nj) )
    allocate( dtp (ni,nj) )
    allocate( wg (ni,nj) )
    allocate( w2 (ni,nj) )
    allocate( wgnew (ni,nj) )
    allocate( w2new (ni,nj) )
    allocate( dwg (ni,nj) )
    allocate( dw2 (ni,nj) )

    ! ------------------------------------------------------------------
    !     Read all necessary variables
    ! ------------------------------------------------------------------

    !    ------------------------------------------------------------
    !     Read reject field in history file
    !    ------------------------------------------------------------

    nomvar = 'RJ'
    call READFLD(nomvar, iuninout, ni, nj, grid, 0, 0, 0, &
                 .false., reject, key2, 1, 0.0, 1.0, fileName)

    nomvar = 'YA'
    call READFLD(nomvar, iuninout, ni, nj, grid, 0, 0, 0, &
                 .false., reject1, key2, 1, 0.0, 1.0, fileName)

    !    ------------------------------------------------------------
    !     Read other fields in input file
    !
    !                         surface analysis: TS, ES, P0
    !
    !                           model forecast: TT, HR
    !
    !      necessary to calculate coefficients  LO, J2, J4, K1,
    !          alpha1, alpha2, beta1 and beta2: RS, MG, D2
    !
    !                               soil water: I1
    !    ------------------------------------------------------------

    nomvar = 'TS'
    call READFLD(nomvar, iunin, ni, nj, grid, -1, -1, -1, &
                 .false., ttanal, key, 1, -140.0, 100.0, inputFileName)

    nomvar = 'ES'
    call READFLD(nomvar, iunin, ni, nj, grid, -1, -1, -1, &
                 .false., esanal, key, 1, 0.0, 80.0, inputFileName)

    lip1(1) = 0
    lip1(2) = 0
    lip2(1) = 6
    lip2(2) = leadTimeInHours
    lip3(1) = 0
    lip3(2) = 0
    nomvar = 'P0'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., p0anal, key, 1, 000.0, 1500.0, inputFileName)

    lip1(1) = level
    lip1(2) = level
    lip2(1) = leadTimeInHours
    lip2(2) = 6
    lip3(1) = 0
    lip3(2) = 0
    nomvar = 'TT'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., ttmod, key, 1, -140.0, 100.0, inputFileName)
    nomvar = 'HR'
    call READFLD(nomvar, iunin, ni, nj, grid, 2, lip1, lip2, lip3, &
                 .false., hrmod, key1, 1, 0.0, 1.5, inputFileName)

    lip1(1) = -1
    lip2(1) = -1
    lip3(1) = 1
    nomvar = 'I1'
    call READFLD(nomvar, iunincr, ni, nj, grid, 1, lip1, lip2, lip3, &
                 .true., wg, key, 1, 0.0, 1.0, inputIncrements)

    lip1(1) = -1
    lip2(1) = -1
    lip3(1) = 2
    nomvar = 'I1'
    call READFLD(nomvar, iunincr, ni, nj, grid, 1, lip1, lip2, lip3, &
                 .true., w2, key, 1, 0.0, 1.0, inputIncrements)

    !    ------------------------------------------------------------
    !     Various fields
    !
    !     0-hour progs can be taken from either the R100 or R212 run
    !    ------------------------------------------------------------

    !     Modifs faite par Andre Plante, juin 2002, pour compatibilite avec
    !     GEMDM 3.0.1
    nomvar = 'LO'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, 0, 0, &
                 .false., long, key, 1, -180.0, 360.0, inputFileName)
    do i=1,ni
      do j=1,nj
        if(long(i,j).gt.180.)long(i,j)=long(i,j)-360.
      enddo
    enddo
    !     Fin des Modifs

    nomvar = 'J4'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, 0, 0, &
                 .false., lai, key, 1, 0.0, 20.0, inputFileName)
    nomvar = 'RS'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, 0, 0, &
                 .false., rsmin, key, 0, 0.0, 0.0, inputFileName)
    nomvar = 'MG'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, 0, 0, &
                 .false., mg, key, 0, 0.0, 0.0, inputFileName)

    nomvar = 'J2'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, 0, 1, &
                 .true., clay, key, 1, 0.0, 101.0, inputFileName)
    nomvar = 'K1'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, 0, 1, &
                 .true., veg, key, 1, 0.0, 1.0, inputFileName)
    nomvar = 'D2'
    call READFLD(nomvar, iunin, ni, nj, grid, 0, 0, 0, &
                 .false., d2, key, 2, 0.0, 0.0, inputFileName)

    ! ------------------------------------------------------------------
    !     Determine the differences between model and analysis
    ! ------------------------------------------------------------------

    !    ------------------------------------------------------------
    !     Change units for P0 and calculate the relative humidity
    !     in the analysis
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        p0anal(i,j) = 100. * p0anal(i,j)
        ttanal(i,j) = ttanal(i,j) + TRPL
        hranal(i,j) = SESAHR3( esanal(i,j), ttanal(i,j), p0anal(i,j), .true.)
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Convert temperature to Kelvin
    !     Convert relative humidity to percentages
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        ttmod(i,j)  = ttmod(i,j) + TRPL
        hrmod(i,j)  = 100. * hrmod(i,j)
        hranal(i,j) = 100. * hranal(i,j)
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Calculate the differences between model and analysis
    !     for temperature and relative humidity
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        deltt(i,j) = ttanal(i,j) - ttmod(i,j)
        delhr(i,j) = hranal(i,j) - hrmod(i,j)
        if ( delhr(i,j) .gt. 1e5 ) then
          write(*,*) 'delhr',i,j,delhr(i,j),esanal(i,j), ttanal(i,j),p0anal(i,j),hranal(i,j),hrmod(i,j)
          call rti_abort('isba_anal: Too large differences between model and analysis relative humidities.')
        end if
      END DO
    END DO

    ! ------------------------------------------------------------------
    !     Determine the alpha and beta coefficients
    ! ------------------------------------------------------------------

    !    ------------------------------------------------------------
    !     Get the date and time
    !    ------------------------------------------------------------

    ier = FSTPRM(key1,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,    &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    date2 = date
    deet2 = deet

    !    ------------------------------------------------------------
    !     Evaluate the local solar time from longitude and GMT
    !
    !     ( based on formulas in subroutine "suncos" of the physics
    !       package )
    !    ------------------------------------------------------------

    julian = JJULIEN( deet2, 0, date2)

    a = julian/365. * 2. * PI
    eot = 0.002733 - 7.343*SIN(a) + 0.5519*COS(a) - 9.47*SIN(2.*a) &
          - 3.02*COS(2.*a) - 0.3289*SIN(3.*a) - 0.07581*COS(3.*a)  &
          - 0.1935*SIN(4.*a) - 0.1245*COS(4.*a)
    eot = eot/60.
    eot = eot*15.*PI/180

    DO i=1,ni
      DO j=1,nj
        long(i,j) = long(i,j) / 180. * PI
        IF (long(i,j).GT.PI) long(i,j) = long(i,j) - 2.*PI

        !       ********************************************
        !       CORRECTION AU CALCUL DE L'HEURE SOLAIRE
        !       FRANCOIS LEMAY, FEVRIER 2003
        !       Anciennes lignes de calcul:
        !       dh = validHour * PI/12. + long(i,j) - PI + eot
        !       solart(i,j) = 12. + dh*12./PI
        !       Nouvelles lignes de calcul:
        dh = validHour * PI/12. + long(i,j) + eot
        solart(i,j) = dh*12./PI
        IF (solart(i,j).lt.0.)  solart(i,j)=solart(i,j)+24.
        IF (solart(i,j).ge.24.) solart(i,j)=solart(i,j)-24.
        !       ********************************************

      END DO
    END DO

    !    ------------------------------------------------------------
    !     Temporal interpolation of the analysis coefficient
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        hint   = INT( solart(i,j) )
        hfract = solart(i,j) - real(hint)

        a0tint(i,j) = a0t(hint) + hfract*( a0t(hint+1)-a0t(hint) )
        a1tint(i,j) = a1t(hint) + hfract*( a1t(hint+1)-a1t(hint) )
        a2tint(i,j) = a2t(hint) + hfract*( a2t(hint+1)-a2t(hint) )
        b0tint(i,j) = b0t(hint) + hfract*( b0t(hint+1)-b0t(hint) )
        b1tint(i,j) = b1t(hint) + hfract*( b1t(hint+1)-b1t(hint) )
        b2tint(i,j) = b2t(hint) + hfract*( b2t(hint+1)-b2t(hint) )
        c0tint(i,j) = c0t(hint) + hfract*( c0t(hint+1)-c0t(hint) )
        c1tint(i,j) = c1t(hint) + hfract*( c1t(hint+1)-c1t(hint) )

        a0hint(i,j) = a0h(hint) + hfract*( a0h(hint+1)-a0h(hint) )
        a1hint(i,j) = a1h(hint) + hfract*( a1h(hint+1)-a1h(hint) )
        a2hint(i,j) = a2h(hint) + hfract*( a2h(hint+1)-a2h(hint) )
        b0hint(i,j) = b0h(hint) + hfract*( b0h(hint+1)-b0h(hint) )
        b1hint(i,j) = b1h(hint) + hfract*( b1h(hint+1)-b1h(hint) )
        b2hint(i,j) = b2h(hint) + hfract*( b2h(hint+1)-b2h(hint) )
        c0hint(i,j) = c0h(hint) + hfract*( c0h(hint+1)-c0h(hint) )
        c1hint(i,j) = c1h(hint) + hfract*( c1h(hint+1)-c1h(hint) )
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Evaluation of the volumetric water content at the wilting
    !     point and field capacity
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        wwilt(i,j) = 37.1342E-3 * clay(i,j)**0.5
        wfc(i,j)   = 89.0467E-3 * clay(i,j)**0.3496
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Calculate the texture function
    !    ------------------------------------------------------------

    wwiltref = 0.162
    wfcref   = 0.249

    DO i=1,ni
      DO j=1,nj
        dw         = wfc(i,j) - wwilt(i,j)
        dwref      = wfcref   - wwiltref
        ftx(i,j)   = dw / dwref
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Calculate the alpha and beta coefficients
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        alpha1(i,j) = ftx(i,j) * (1-veg(i,j))              &
                       * (a0tint(i,j)+a1tint(i,j)*veg(i,j) &
                       + a2tint(i,j)*veg(i,j)**2)
        alpha2(i,j) = ftx(i,j) * (1-veg(i,j))              &
                       * (a0hint(i,j)+a1hint(i,j)*veg(i,j) &
                       + a2hint(i,j)*veg(i,j)**2)

        if(utl_isZero(rsmin(i,j))) rsmin(i,j)=1.0e-6

        beta1(i,j)  = (1.-veg(i,j))                        &
                       * (b0tint(i,j)+b1tint(i,j)*veg(i,j) &
                       + b2tint(i,j)*veg(i,j)**2)          &
                       + veg(i,j)*lai(i,j)/rsmin(i,j)      &
                       * (c0tint(i,j)+c1tint(i,j)*veg(i,j))
        beta1(i,j)  = ftx(i,j) * beta1(i,j)
        beta2(i,j)  = (1.-veg(i,j))                        &
                       * (b0hint(i,j)+b1hint(i,j)*veg(i,j) &
                       + b2hint(i,j)*veg(i,j)**2)          &
                       + veg(i,j)*lai(i,j)/rsmin(i,j)      &
                       * (c0hint(i,j)+c1hint(i,j)*veg(i,j))
        beta2(i,j)  = ftx(i,j) * beta2(i,j)
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Scaling of the alpha and beta coefficients
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        alpha1(i,j) = 1.E-5 * alpha1(i,j)
        alpha2(i,j) = 1.E-5 * alpha2(i,j)
        beta1(i,j)  = 1.E-3 * beta1(i,j)
        beta2(i,j)  = 1.E-3 * beta2(i,j)
      END DO
    END DO


    ! ------------------------------------------------------------------
    !     Calculate increments to apply
    ! ------------------------------------------------------------------

    !    ------------------------------------------------------------
    !     Increments for surface temperatures (I0 field)
    !    ------------------------------------------------------------

    if ( rejection ) then

      dts(:,:) = reject(:,:) * deltt(:,:)
      dtp(:,:) = reject(:,:) * deltt(:,:) / (2.*PI)

    else

      dts(:,:) = reject1(:,:) * deltt(:,:)
      dtp(:,:) = reject1(:,:) * deltt(:,:) / (2.*PI)

    end if

    !    ------------------------------------------------------------
    !     Increments for soil water content (I1 field)
    !
    !     Limits are imposed on the size of the increments to
    !     prevent values > 1.0 or < 0.0 for the incremented I1
    !     fields.
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        wgnew(i,j) =  wg(i,j)                            &
                     + ( alpha1(i,j) * deltt(i,j)        &
                     +   alpha2(i,j) * delhr(i,j) ) / d1

        if(utl_isZero(d2(i,j))) d2(i,j)=1.0e-6

        w2new(i,j) =  w2(i,j)                                &
                     + ( beta1(i,j) * deltt(i,j)             &
                     +   beta2(i,j) * delhr(i,j) )  / d2(i,j)

        wgnew(i,j) = MAX( 0.1*wwilt(i,j) , wgnew(i,j)      )
        wgnew(i,j) = MIN( wfc(i,j)       , wgnew(i,j)      )

        w2new(i,j) = MAX( veg(i,j)*wwilt(i,j) , w2new(i,j) )
        w2new(i,j) = MAX(      0.1*wwilt(i,j) , w2new(i,j) )
        w2new(i,j) = MIN( wfc(i,j)            , w2new(i,j) )

        dwg(i,j) = ( wgnew(i,j) - wg(i,j) ) * reject(i,j)
        dw2(i,j) = ( w2new(i,j) - w2(i,j) ) * reject(i,j)

        if (dwg(i,j).lt.0.0.and.dwg(i,j).gt.-1.0e-5) dwg(i,j)=0.0
        if (dw2(i,j).lt.0.0.and.dw2(i,j).gt.-1.0e-5) dw2(i,j)=0.0

      END DO
    END DO


    ! ------------------------------------------------------------------
    !     Write outputs to file
    ! ------------------------------------------------------------------

    !    ------------------------------------------------------------
    !     Get the date and time from RJ field
    !    ------------------------------------------------------------

    ier = FSTPRM(key2,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,    &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    !    ------------------------------------------------------------
    !     Fields written to history file i.e. YT, YH, Y1, Y2, Y3, Y4
    !    ------------------------------------------------------------

    ip1 = 0
    ip2 = 0
    ip3 = 0

    nomvar = 'YT'
    call WRITFLD(iuninout, nomvar, deltt, date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'YH'
    call WRITFLD(iuninout, nomvar, delhr, date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'Y1'
    call WRITFLD(iuninout, nomvar, dts, date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'Y2'
    call WRITFLD(iuninout, nomvar, dtp, date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'Y3'
    call WRITFLD(iuninout, nomvar, dwg, date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    nomvar = 'Y4'
    call WRITFLD(iuninout, nomvar, dw2, date, ni, nj, ip1, ip3, .false., &
                 grtyp, grid, etiketOutput, fileName)

    ! ------------------------------------------------------------------
    !     Deallocate memory
    ! ------------------------------------------------------------------

    deallocate(reject, reject1, hrmod, ttmod, ttanal, hranal, esanal)
    deallocate(deltt, p0anal, delhr, long, solart)
    deallocate(a0tint, a1tint, a2tint)
    deallocate(b0tint, b1tint, b2tint)
    deallocate(c0tint, c1tint)
    deallocate(a0hint, a1hint, a2hint)
    deallocate(b0hint, b1hint, b2hint)
    deallocate(c0hint, c1hint)
    deallocate(clay, veg, lai, rsmin, mg, d2)
    deallocate(wwilt, wfc, ftx)
    deallocate(alpha1, alpha2, beta1, beta2)
    deallocate(dts, dtp, wg, w2, wgnew, w2new, dwg, dw2)

    ! ------------------------------------------------------------------
    !     Formats
    ! ------------------------------------------------------------------
333 format(/,                                                     &
        3x,'-------------------------------------------------',/, &
        3x,'Values selected for command line arguments:',/,/,     &
        3x,'   level           [',i8,']',/,                       &
        3x,' leadTimeInHours   [',i8,']',/,                       &
        3x,' validHour         [',e15.8,']',/,/,                  &
        3x,'-------------------------------------------------',/,/)

  end subroutine isba_anal

  !--------------------------------------------------------------------------
  ! isba_increments
  !--------------------------------------------------------------------------
  subroutine isba_increments(ni, nj, grid,                    &
                             iunincr, inputIncrements,        &
                             iunout, outputPseudoAnal,        &
                             iuninout, fileName, etiketOutput)
    !
    !  :Purpose: Apply increments to surface fields.
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: ni ! dimension of the input grid in the i-direction
    integer, intent(in) :: nj ! dimension of the input grid in the j-direction
    integer, intent(in) :: grid(3) ! grid ids of the fields
    integer, intent(in) :: iunincr ! IO unit for the input increment file
    character(len=*), intent(in) :: inputIncrements  ! filename of the input increment file
    integer,          intent(in) :: iunout           ! IO unit for the output file
    character(len=*), intent(in) :: outputPseudoAnal ! filename of the output file
    integer,          intent(in) :: iuninout         ! IO unit for the history file
    character(len=*), intent(in) :: fileName         ! filename of the history file
    character(len=*), intent(in) :: etiketOutput ! etiket of the output field

    ! Locals:
    integer :: i, j
    integer :: nii,njj,nkk
    integer :: key, key1, key2, key3, key4
    integer :: ier
    integer :: date,deet
    integer :: npas,nbits,datyp,ip1,ip2,ip3
    integer :: ig1,ig2,ig3,ig4,swa,lng,dltf,ubc
    integer :: extra1,extra2,extra3

    ! Standard file library variables %%
    character(len=4)  :: nomvar
    character(len=2)  :: typvar
    character(len=1)  :: grtyp
    character(len=12) :: etiket

    !     %% Define variable-size arrays to be allocated later %%
    real, allocatable, dimension(:,:) :: i0s
    real, allocatable, dimension(:,:) :: i0d
    real, allocatable, dimension(:,:) :: i1s
    real, allocatable, dimension(:,:) :: i1d
    real, allocatable, dimension(:,:) :: t1
    real, allocatable, dimension(:,:) :: t2
    real, allocatable, dimension(:,:) :: w1
    real, allocatable, dimension(:,:) :: w2

    integer, parameter :: hourinc = -1

    ! ------------------------------------------------------------------
    !     Allocate memory
    ! ------------------------------------------------------------------

    allocate( i0s(ni,nj) )
    allocate( i0d(ni,nj) )
    allocate( i1s(ni,nj) )
    allocate( i1d(ni,nj) )
    allocate( t1(ni,nj) )
    allocate( t2(ni,nj) )
    allocate( w1(ni,nj) )
    allocate( w2(ni,nj) )

    ! ------------------------------------------------------------------
    !     Read all necessary variables from input file
    ! ------------------------------------------------------------------

    nomvar = 'I0'
    call READFLD(nomvar, iunincr, ni, nj, grid, -1, hourinc, 1, &
                 .true., i0s, key1, 0, 0.0, 0.0, inputIncrements)

    nomvar = 'I0'
    call READFLD(nomvar, iunincr, ni, nj, grid, -1, hourinc, 2, &
                 .true., i0d, key2, 0, 0.0, 0.0, inputIncrements)

    nomvar = 'I1'
    call READFLD(nomvar, iunincr, ni, nj, grid, -1, hourinc, 1, &
                 .true., i1s, key3, 1, 0.0, 1.0, inputIncrements)

    nomvar = 'I1'
    call READFLD(nomvar, iunincr, ni, nj, grid, -1, hourinc, 2, &
                 .true., i1d, key4, 1, 0.0, 1.0, inputIncrements)

    ! ------------------------------------------------------------------
    !     Read all necessary variables from history file
    ! ------------------------------------------------------------------

    nomvar = 'Y1'
    call READFLD(nomvar, iuninout, ni, nj, grid, -1, -1, -1, &
                 .false., t1, key, 0, 0.0, 0.0, fileName)

    nomvar = 'Y2'
    call READFLD(nomvar, iuninout, ni, nj, grid, -1, -1, -1, &
                 .false., t2, key, 0, 0.0, 0.0, fileName)

    nomvar = 'Y3'
    call READFLD(nomvar, iuninout, ni, nj, grid, -1, -1, -1, &
                 .false., w1, key, 1, -1.0, 1.0, fileName)

    nomvar = 'Y4'
    call READFLD(nomvar, iuninout, ni, nj, grid, -1, -1, -1, &
                 .false., w2, key, 1, -1.0, 1.0, fileName)


    ! ------------------------------------------------------------------
    !     Increment fields
    ! ------------------------------------------------------------------

    !     ------------------------------------------------------------
    !      Increment surface temperature
    !     ------------------------------------------------------------

    i0s(:,:) = i0s(:,:) + t1(:,:)

    !     ------------------------------------------------------------
    !      Increment deep temperature
    !     ------------------------------------------------------------

    i0d(:,:) = i0d(:,:) + t2(:,:)

    !     ------------------------------------------------------------
    !      Increment surface soil water content
    !     ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        i1s(i,j) = i1s(i,j) + w1(i,j)
        if (i1s(i,j).gt.1.0) then
          write(*,*) 'surface', i, j, i1s(i,j), w1(i,j)
          call rti_abort('isba_increments: Incremented surface soil water content has a value greater than 100%.')
        end if
        if (i1s(i,j).lt.-1.0e5) then
          write(*,*) 'surface', i, j, i1s(i,j), w1(i,j)
          call rti_abort('isba_increments: Incremented surface soil water content is below than 0%.')
        end if
      END DO
    END DO

    !    ------------------------------------------------------------
    !     Increment deep soil water content
    !    ------------------------------------------------------------

    DO i=1,ni
      DO j=1,nj
        i1d(i,j) = i1d(i,j) + w2(i,j)
        if (i1d(i,j).gt.1.0) then
          write(*,*) 'deep', i, j, i1d(i,j), w2(i,j)
          call rti_abort('isba_increments: Incremented surface soil water content has a value greater than 100%.')
        end if
        if (i1d(i,j).lt.-1.0e5) then
          write(*,*) 'deep', i, j, i1d(i,j), w2(i,j)
          call rti_abort('isba_increments: Incremented surface soil water content is below than 0%.')
        end if
      END DO
    END DO

    ! ------------------------------------------------------------------
    !     Write the incremented fields to output file
    !
    !     Modify the date of each field so that it reflects the date
    !     of validity instead of the date of origin.
    ! ------------------------------------------------------------------

    ier = FSTPRM(key1,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,    &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    call INCDAT(date, date, npas*deet/3600 )

    nomvar = 'I0'
    call WRITFLD(iunout, nomvar, i0s, date, ni, nj, 1, 1, .true., &
                 grtyp, grid, etiketOutput, outputPseudoAnal)

    ier = FSTPRM(key2,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,    &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    call INCDAT(date, date, npas*deet/3600)

    nomvar = 'I0'
    call WRITFLD(iunout, nomvar, i0d, date, ni, nj, 1, 2, .true., &
                 grtyp, grid, etiketOutput, outputPseudoAnal)

    ier = FSTPRM(key3,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,    &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    call INCDAT(date, date, npas*deet/3600)

    nomvar = 'I1'
    call WRITFLD(iunout, nomvar, i1s, date, ni, nj, 1, 1, .true., &
                 grtyp, grid, etiketOutput, outputPseudoAnal)

    ier = FSTPRM(key4,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,    &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    call INCDAT(date, date, npas*deet/3600)

    nomvar = 'I1'
    call WRITFLD(iunout, nomvar, i1d, date, ni, nj, 1, 2, .true., &
                 grtyp, grid, etiketOutput, outputPseudoAnal)

    ! ------------------------------------------------------------------
    !     Deallocate memory
    ! ------------------------------------------------------------------

    deallocate ( i0s, i0d, i1s, i1d )
    deallocate ( t1, t2, w1, w2 )

  end subroutine isba_increments

  !--------------------------------------------------------------------------
  ! openFile (private)
  !--------------------------------------------------------------------------
  subroutine openFile(fileName, iun, readonly)
    !
    ! :Purpose: Helper to open a file and associate the IO unit
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in)  :: fileName ! name of the file to open
    integer,          intent(out) :: iun ! IO unit associated to the opened file
    logical,          intent(in)  :: readonly ! Should the file be opened in read-only or read-write mode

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

  !--------------------------------------------------------------------------
  ! closeFile (private)
  !--------------------------------------------------------------------------
  subroutine closeFile(fileName, iun)
    !
    ! :Purpose: Helper to close a file associated the IO unit
    !
    implicit none

    ! Arguments:
    character(len=*), intent(in) :: fileName ! name of the file to close
    integer,          intent(in) :: iun ! IO unit associated to the opened file

    ! Locals:
    integer :: ier

    ier = fstfrm(iun)
    if (ier < 0) call rti_abort('midas-isbaPseudo: The file ''' // trim(fileName) // ''' cannot be closed (error ' // str(ier) // 'by fstfrm')
    ier = fclos(iun)
    if (ier < 0) call rti_abort('midas-isbaPseudo: The file ''' // trim(fileName) // ''' cannot be closed (error ' // str(ier) // 'by fclose')

  end subroutine closeFile

  !--------------------------------------------------------------------------
  ! copyGridInformation (private)
  !--------------------------------------------------------------------------
  subroutine copyGridInformation(iunin, inputFileName, iunout, outputFileName, &
                                 etiket, ni_opt, nj_opt, grid_opt)
    !
    ! :Purpose: Copy the input grid in the output files
    !
    implicit none

    ! Arguments:
    integer,          intent(in) :: iunin  ! IO unit associated to the input file
    character(len=*), intent(in) :: inputFileName ! name of the input file
    integer,          intent(in) :: iunout ! IO unit associated to the output file
    character(len=*), intent(in) :: outputFileName ! name of the output file
    character(len=*), intent(in) :: etiket ! etiket to use when writing fields
    integer,          intent(out), optional :: ni_opt ! dimension of the input grid in the i-direction
    integer,          intent(out), optional :: nj_opt ! dimension of the input grid in the j-direction
    integer,          intent(out), optional :: grid_opt(3) ! Information about the grid

    ! Locals:
    integer :: grid(3)
    integer :: ier, key
    integer :: date,deet,ni,nj,nii,njj,nkk
    integer :: npas,nbits,datyp,ip1,ip2,ip3
    integer :: ig1,ig2,ig3,ig4,swa,lng,dltf,ubc
    integer :: ig1a,ig2a,ig3a
    integer :: extra1,extra2,extra3
    character(len=2)  :: typvar
    character(len=1)  :: grtyp, grtypfld
    character(len=12) :: inputEtiket
    character(len=4)  :: nomvar
    real :: work
    real, allocatable :: gridfld(:,:)
    character(len=4), parameter :: nomvarInput = 'I2'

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

    ! ------------------------------------------------------------------
    !     Deallocate memory
    ! ------------------------------------------------------------------

    deallocate ( gridfld )

    if (present(grid_opt)) then
      grid_opt(1) = grid(1)
      grid_opt(2) = grid(2)
      grid_opt(3) = grid(3)
    end if

    if (present(ni_opt)) then
      ni_opt = ni
    end if
    if (present(nj_opt)) then
      nj_opt = nj
    end if

  end subroutine copyGridInformation

  !--------------------------------------------------------------------------
  ! readfl_ipScalar (private)
  !--------------------------------------------------------------------------
  subroutine readfld_ipScalar(nomvar, iun, ni, nj, grid, ip1, ip2, ip3, &
                              docvip, field, key, bndtyp, A, B, fileName)

    !
    !:Purpose: read the field identified by the input parameters and store it in 'field'
    !
    implicit none

    ! Arguments:
    character(len=4), intent(in)  :: nomvar ! Name of field to read
    integer,          intent(in)  :: iun ! Unit on which to read field
    integer,          intent(in)  :: ni ! dimension of the input grid in the i-direction
    integer,          intent(in)  :: nj ! dimension of the input grid in the j-direction
    integer,          intent(in)  :: grid(3) ! Array of grid identifiers
    integer,          intent(in)  :: ip1 ! ip1 value
    integer,          intent(in)  :: ip2 ! ip2 value
    integer,          intent(in)  :: ip3 ! ip3 value
    logical,          intent(in)  :: docvip ! convert ip3 or not
    real,             intent(out) :: field (ni, nj) ! Array of values to read
    integer,          intent(out) :: key ! key indentifying read field in STD file
    integer,          intent(in)  :: bndtyp ! type of bound testing required
    real,             intent(in)  :: A ! lower bound to check
    real,             intent(in)  :: B ! upper bound to check
    character(len=*), intent(in)  :: fileName ! name of the output file

    ! Locals:
    integer :: ip1Vector(1), ip2Vector(1), ip3Vector(1)

    ip1Vector(1) = ip1
    ip2Vector(1) = ip2
    ip3Vector(1) = ip3

    call readfld_ipVector(nomvar, iun, ni, nj, grid, 1, ip1Vector, ip2Vector, ip3Vector, &
                          docvip, field, key, bndtyp, A, B, fileName)

  end subroutine readfld_ipScalar

  !--------------------------------------------------------------------------
  ! readfld_ipVector (private)
  !--------------------------------------------------------------------------
  subroutine readfld_ipVector(nomvar, iun, ni, nj, grid, ipN, ip1, ip2, ip3, &
                              docvip, field, key, bndtyp, A, B, fileName)

    !
    !:Purpose: read the field identified by the input parameters and store it in 'field'
    !          This version supports a list of 'ipN' possibilities of 'ip1,ip2,ip3'
    !
    implicit none

    ! Arguments:
    character(len=4), intent(in)  :: nomvar ! Name of field to read
    integer,          intent(in)  :: iun ! Unit on which to read field
    integer,          intent(in)  :: ni ! dimension of the input grid in the i-direction
    integer,          intent(in)  :: nj ! dimension of the input grid in the j-direction
    integer,          intent(in)  :: grid(3) ! Array of grid identifiers
    integer,          intent(in)  :: ipN ! Number of ip[123] sets to check
    integer,          intent(in)  :: ip1(ipN) ! ip1 values
    integer,          intent(in)  :: ip2(ipN) ! ip2 values
    integer,          intent(in)  :: ip3(ipN) ! ip3 values
    logical,          intent(in)  :: docvip ! convert ip3 or not
    real,             intent(out) :: field (ni, nj) ! Array of values to read
    integer,          intent(out) :: key ! key indentifying read field in STD file
    integer,          intent(in)  :: bndtyp ! type of bound testing required
    real,             intent(in)  :: A ! lower bound to check
    real,             intent(in)  :: B ! upper bound to check
    character(len=*), intent(in)  :: fileName ! name of the output file

    ! Locals:
    integer :: key2, i
    integer :: ip1t, ip2t, ip3t
    integer :: ier
    integer :: nii,njj,nkk

    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------
    !     Begin subprogram processing
    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------

    ! ------------------------------------------------------------------
    !     Read field. Try alternative ip[123] sets if available and
    !     necessary. Abort upon failure.
    ! ------------------------------------------------------------------

    write(*,555) nomvar

    key2=0
    i=1

22  if (i.le.ipN) then

      ip1t=ip1(i)
      ip2t=ip2(i)
      ip3t=ip3(i)

      if ( docvip ) then
        write(*,560)
        write(*,562) ip1t,ip2t,ip3t
        ip1t=ip3t
        ip3t = -1
        write(*,557) ip1t,ip2t,ip3t
        key2 = FSTLIR(field,iun,nii,njj,nkk,-1,' ', &
                      ip1_all(real(ip1t),3),ip2t,ip3t,' ',nomvar)
      else
        write(*,561)
        write(*,557) ip1t,ip2t,ip3t
        key2 = FSTLIR(field,iun,nii,njj,nkk,-1,' ', &
                      ip1t,ip2t,ip3t,' ',nomvar)
      end if

      if (key2.lt.0) then
        write(*,558)
        i=i+1
        go to 22
      end if

      !    ------------------------------------------------------------
      !     Verify that this field's grid is compatible with that of the
      !     other fields read. Abort if the grid differs.
      !    ------------------------------------------------------------

      ier = CHKGRD(key2, grid, iun)
      if ( ier .lt. 0 ) call rti_abort('isbaPseudo_mod: readfld: check grid failed for ''' // trim(nomvar) // ''' in the file ''' // trim(fileName) // '''')

      !    ------------------------------------------------------------
      !     Check bounds (if required)
      !    ------------------------------------------------------------

      ier = CHKBND(field, ni, nj, bndtyp, A, B,.0005)
      if ( ier .lt. 0 ) call rti_abort('isbaPseudo_mod: readfld: check bounds failed for ''' // trim(nomvar) // ''' in the file ''' // trim(fileName) // '''')

    else if ( i > ipN .and. nomvar == 'PR' ) then

      write(*,565) nomvar

    else if ( i.gt.ipN ) then

      call rti_abort('isbaPseudo_mod: readfld: No more ip[123] combinations available!')
    end if


    ! ------------------------------------------------------------------
    !     Assign key and print message
    ! ------------------------------------------------------------------

    key=key2

    write(*,556) nomvar

    ! ------------------------------------------------------------------
    !     Formats
    ! ------------------------------------------------------------------

555 format(' Reading field ',a,'...')
556 format(' Field ',a,' read',/)
557 format('Looking for (ip1, ip2, ip3) -> (',i10,',',i10,',',i10,')')
558 format('  ip[123] combination  not found. Trying next one')
560 format('  IP conversion requested for this field')
561 format('  No IP conversion requested for this field')
562 format('  Original (ip1, ip2, ip3) -> (',i10,',',i10,',',i10,')')
565 format(' Field ',a,' not found. Will continue without it.')

  end subroutine readfld_ipVector

  !--------------------------------------------------------------------------
  ! writfld (private)
  !--------------------------------------------------------------------------
  subroutine writfld(iun, nomvar, field, date, ni, nj, ip1, ip3, &
                     docvip, grtyp, grid, etiket, fileName)
    !
    !:Purpose: write the field in 'field' with the parameter to 'iun'
    !
    implicit none

    ! Arguments:
    integer,          intent(in) :: iun ! Unit on which to write field
    character(len=*), intent(in) :: nomvar ! Name of field to write
    real,             intent(in) :: field (:,:) ! Array of values to write
    integer,          intent(in) :: date ! date of validity of the field
    integer,          intent(in) :: ni ! dimension of the input grid in the i-direction
    integer,          intent(in) :: nj ! dimension of the input grid in the j-direction
    integer,          intent(in) :: ip1 ! ip1 value
    integer,          intent(in) :: ip3 ! ip3 value
    logical,          intent(in) :: docvip ! convert ip3 or not
    character(len=*), intent(in) :: grtyp ! identifier for grid type
    integer,          intent(in) :: grid(3) ! Array of grid identifiers
    character(len=*), intent(in) :: etiket ! etiket for the output field
    character(len=*), intent(in) :: fileName ! name of the output file

    ! Locals:
    integer :: ier
    integer :: ip1t, ip2t, ip3t
    integer :: ig1,ig2,ig3
    integer :: convip_mode
    real :: worktmp

    integer, parameter :: npak = -16
    integer, parameter :: ig4 = 0
    integer, parameter :: nk = 1
    integer, parameter :: npas = 0
    integer, parameter :: deet = 0
    character(len=1), parameter :: typvar = 'A'

    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------
    !     Begin subprogram processing
    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------

    ig1 = grid(1)
    ig2 = grid(2)
    ig3 = grid(3)

    ! ------------------------------------------------------------------
    !     Write field to specified unit
    !
    !     All outputs have same
    !          - etiket  -->  _ETIKET  (see defs.cdk)
    !          - typvar  -->  'A'
    !          - npas    -->  0
    !          - deet    -->  0
    !          - ip2     -->  0
    !          - npak, ig4, nk  -->  -16, 0, 1
    ! ------------------------------------------------------------------

    write(*,*) ' Writing field ' // trim(nomvar) // ' to unit ' // str(iun)

    ip1t=ip1
    ip2t=0
    ip3t=ip3

    if ( docvip ) then
      write(*,557)
      ! Hard-code to use 'ip1 new style
      convip_mode = 2
      call convip(ip1t, real(ip3t), 3, convip_mode, '    ', .false.)
      ip3t = 0
    else
      write(*,558)
    end if

    ier = FSTECR(field,worktmp,npak,iun,date,deet,npas,        &
                 ni,nj,nk,ip1t,ip2t,ip3t,typvar,nomvar,etiket, &
                 grtyp,ig1,ig2,ig3,ig4,1,.true.)
    if (ier < 0) call rti_abort('isbaPseudo_mod: writfld: Error ' // str(ier) // ' when calling ''fstecr'' for '''// trim(nomvar) //''' in the file ''' // trim(fileName) // '''')

    write(*,556) nomvar

    ! ------------------------------------------------------------------
    !     Formats
    ! ------------------------------------------------------------------

556 format(' Field ',a,' written',/)
557 format('  IP conversion requested for this field')
558 format('  No IP conversion requested for this field')

  end subroutine writfld

  !--------------------------------------------------------------------------
  ! chkgrd (private)
  !--------------------------------------------------------------------------
  integer function chkgrd(key, grid, iun)
    !
    !:Purpose: Test grid compatibility
    !          This function returns 1 if all the grid parameters of
    !          the field identified by 'key' are as the 'grid' input
    !          and -1 otherwise.
    !
    implicit none

    ! Arguments:
    integer, intent(in) :: key ! key identifying the field in the file
    integer, intent(in) :: grid(3) ! Array of grid identifiers
    integer, intent(in) :: iun ! Unit on which to read field

    ! Locals:
    integer :: i
    integer :: ier
    integer :: nii,njj,nkk
    integer :: fstprm
    integer :: date,deet
    integer :: npas,nbits,datyp,ip1,ip2,ip3
    integer :: ig1,ig2,ig3,ig4,swa,lng,dltf,ubc
    integer :: extra1,extra2,extra3
    character(len=4)  :: nomvar
    character(len=2)  :: typvar
    character(len=1)  :: grtyp
    character(len=12) :: etiket

! ------------------------------------------------------------------
!     Retrieve field and determine grid compatibility
! ------------------------------------------------------------------

    CHKGRD = 1

    write(*,561)

    ier = FSTPRM(KEY,date,deet,npas,nii,njj,nkk,nbits,datyp,ip1,     &
                 ip2,ip3,typvar,nomvar,etiket,grtyp,ig1,ig2,ig3,ig4, &
                 swa,lng,dltf,ubc,extra1,extra2,extra3)

    if ( ig1.ne.grid(1) .or. ig2.ne.grid(2) .or. ig3.ne.grid(3) ) then
      write(*,599) (grid(i),i=1,3), ig1, ig2, ig3, nomvar, iun
      CHKGRD = -1
    else
      write(*,566)
    end if

! ------------------------------------------------------------------
!     Formats
! ------------------------------------------------------------------
 561  format('  Checking grid compatibility...')
 566  format(' ok!')
 599  format(/,/,'  ERROR -- INCOMPATIBLE GRID SIZES',        &
             /,/,'  EXPECTING ig1:',i6,' ig2:',i6,' ig3:',i6, &
               /,'        GOT ig1:',i6,' ig2:',i6,' ig3:',i6, &
               /,'  FOR VARIABLE [',a,'] IN FILE UNIT [',I2,']',/)

  end function chkgrd

  !--------------------------------------------------------------------------
  ! chkbnd (private)
  !--------------------------------------------------------------------------
  integer function chkbnd(FIELD, NI, NJ, bndtyp, A, B, epsilon)
    !
    !:Purpose: Test bounds of array values.
    !          This function returns 1 if all the values of the field
    !          are within the specified tolerance and -1 otherwise.
    !
    implicit none

    ! Arguments:
    integer, intent(in)    :: ni ! dimension of the input grid in the i-direction
    integer, intent(in)    :: nj ! dimension of the input grid in the j-direction
    real,    intent(inout) :: FIELD(NI, NJ) ! input array (values will be updated in-place)
    integer, intent(in)    :: bndtyp ! type of bound checking
    real,    intent(in)    :: A ! lower threshold
    real,    intent(in)    :: B ! upper threshold
    real,    intent(in)    :: epsilon ! tolerance

    ! Locals:
    integer :: i, j
    real    :: valmax

    ! ------------------------------------------------------------------
    !     Determine bound check type and proceed
    ! ------------------------------------------------------------------

    CHKBND = 1

    if ( bndtyp .eq. 1 ) then

      !    ------------------------------------------------------------
      !     Type 1: Both upper and lower bounds are checked
      !    ------------------------------------------------------------

      write(*,561) A, B

      valmax = 0.

      DO i=1,ni
        DO j=1,nj

          if (FIELD(i,j) .gt. B .and. FIELD(i,j) .le. B+epsilon ) then
            write(*,578) i,j,FIELD(i,j)
            if ( FIELD(i,j) - B .gt. valmax ) valmax = FIELD(i,j) - B
            FIELD(i,J) = B
          endif

          if (FIELD(i,j) .lt. A .and. FIELD(i,j) .ge. A-epsilon ) then
            if ( A - FIELD(i,j) .gt. valmax ) valmax = A - FIELD(i,j)
            FIELD(i,J) = A
          endif

          if ( FIELD(i,j) .lt. A .or. FIELD(i,j) .gt. B ) then
            write(*,565)
            write(*,577) i,j,FIELD(i,j)
            CHKBND = -1
            return
          end if

        END DO
      END DO

      if ( valmax .gt. 0. ) write(*,579) valmax
      write(*,566)

    else if ( bndtyp .eq. 2 ) then

      !    ------------------------------------------------------------
      !     Type 2: Only lower bound is checked
      !    ------------------------------------------------------------

      write(*,562) A

      DO i=1,ni
        DO j=1,nj
          if ( FIELD(i,j) .lt. A ) then
            write(*,565)
            write(*,577) i,j,FIELD(i,j)
            CHKBND = -1
            return
          end if
        END DO
      END DO

      write(*,566)

    else if ( bndtyp .eq. 3 ) then

      !    ------------------------------------------------------------
      !     Type 3: Only upper bound is checked
      !    ------------------------------------------------------------

      write(*,563) B

      DO i=1,ni
        DO j=1,nj
          if ( FIELD(i,j) .gt. B ) then
            write(*,565)
            write(*,577) i, j, FIELD(i,j)
            CHKBND = -1
            return
          end if
        END DO
      END DO

      write(*,566)

    else

      !    ------------------------------------------------------------
      !     Type 0: No checking is performed
      !    ------------------------------------------------------------

      write(*,564)

    end if

    ! ------------------------------------------------------------------
    !     Formats
    ! ------------------------------------------------------------------
561 format('  Checking that field is between ',e15.8,' and ',e15.8,' ... ')
562 format('  Checking that field is greater than ',e15.8,' ... ')
563 format('  Checking that field is less than ',e15.8,' ... ')
564 format('  No bound checking performed for this field')
565 format(' nope!')
566 format(' ok!')
577 format('  Value at point i=',i5,' j=',i5,' is ',e15.8)
578 format('  Correcting value at point i=',i5,' j=',i5,' is ',e15.8)
579 format('  Maximum correction was ',e15.8)

  end function chkbnd
end module isbaPseudo_mod
