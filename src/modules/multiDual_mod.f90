
module multiDual_mod
  ! MODULE multiDual_mod (prefix='mdl' category='8. Low-level utilities and constants')
  !
  ! :Purpose: Code related to multiDual derived type and associated operator overrides.
  !           Originally this code was in gps_mod.
  !
  use mathPhysConstants_mod
  use runtimeInfo_mod
  use message_mod

  implicit none
  private

  ! Public derived types
  public :: struct_mdl          ! Multidual real numbers (they keep track of the derivatives)

  ! Public variables (parameters)
  public :: mdl_maxlev, mdl_maxdim

  ! Public operators
  public :: assignment(=), operator(+), operator(-), operator(*), operator(/), operator(**)
  public :: sqrt, exp, log, cos, tan, acos, atan, erf

  ! Maximum number of levels, originally specified for gps module
  integer, parameter :: mdl_maxlev  = 100

  ! Associated maximum number of control variables use to dimension multiDual
  integer, parameter :: mdl_maxdim = 4*mdl_maxlev

  ! Multiduals of real numbers, with mdl_maxdim dual units
  type struct_mdl
    real(8) :: Var
    real(8) :: DVar(mdl_maxdim)
  end type struct_mdl

  ! Overloaded multidual operations =, +, -, *, /, **, sqrt, exp, log, cos, tan, acos, atan, erf

  ! Assignment onto a multidual (of a double, and of a multiDual)
  interface assignment(=)
    module procedure mdl_asfd, mdl_asff
  end interface assignment(=)

  ! Addition involving multiduals (mdl+double, double+mdl, mdl+int, int+mdl, mdl+mdl)
  interface operator(+)
    module procedure mdl_smfd, mdl_smdf, mdl_smfi, mdl_smif, mdl_smff
  end interface operator(+)

  ! Subtraction involving multiduals (mdl-double, double-mdl, mdl-int, int-mdl, mdl-mdl)
  interface operator(-)
    module procedure mdl_sbfd, mdl_sbdf, mdl_sbfi, mdl_sbif, mdl_sbff
  end interface operator(-)

  ! Multiplication involving multiduals (mdl*double, double*mdl, mdl*int, int*mdl, mdl*mdl)
  interface operator(*)
    module procedure mdl_mlfd, mdl_mldf, mdl_mlfi, mdl_mlif, mdl_mlff
  end interface operator(*)

  ! Division involving multiduals (mdl/double, double/mdl, mdl/int, int/mdl, mdl/mdl)
  interface operator(/)
    module procedure mdl_dvfd, mdl_dvdf, mdl_dvfi, mdl_dvif, mdl_dvff
  end interface operator(/)

  ! Power involving multiduals (mdl^double, double^mdl, mdl^int, int^mdl, mdl^mdl)
  interface operator(**)
    module procedure mdl_pwfd, mdl_pwdf, mdl_pwfi, mdl_pwif, mdl_pwff
  end interface operator(**)

  ! Square root of a multidual
  interface sqrt
    module procedure mdl_sqr
  end interface sqrt

  ! Exp of a multidual
  interface exp
    module procedure mdl_exp
  end interface exp

  ! Logarithm of a multidual
  interface log
    module procedure mdl_log
  end interface log

  ! Cosine of a multidual
  interface cos
    module procedure mdl_cos
  end interface cos

  ! Tangent of a multidual
  interface tan
    module procedure mdl_tan
  end interface tan

  ! Arc Cosine of a multidual
  interface acos
    module procedure mdl_acos
  end interface acos

  ! Arc Tangent of a multidual
  interface atan
    module procedure mdl_atan
  end interface atan

  ! Error function of a multidual
  interface erf
    module procedure mdl_erf
  end interface erf

contains

  !--------------------------------------------------------------------------
  ! mdl_asfd
  !--------------------------------------------------------------------------
  pure subroutine mdl_asfd(gd1, d2)
    !
    ! :Purpose: Overloaded =
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(out)    :: gd1
    real(8)         , intent(in)     :: d2

    gd1%Var     = d2
    gd1%DVar(:) = 0.0d0
  end subroutine mdl_asfd

  !--------------------------------------------------------------------------
  ! mdl_asff
  !--------------------------------------------------------------------------
  pure subroutine mdl_asff(gd1, gd2)
    !
    ! :Purpose: Overloaded =
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(out)    :: gd1
    type(struct_mdl), intent(in)     :: gd2

    gd1%Var     = gd2%Var
    gd1%DVar(:) = gd2%DVar(:)
  end subroutine mdl_asff

  !--------------------------------------------------------------------------
  ! mdl_smfd
  !--------------------------------------------------------------------------
  pure function mdl_smfd(gd1, d2)
    !
    ! :Purpose: Overloaded +
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    real(8)         , intent(in)     :: d2
    ! Result:
    type(struct_mdl)                 :: mdl_smfd

    mdl_smfd%Var     = gd1%Var  + d2
    mdl_smfd%DVar(:) = gd1%DVar(:)
  end function mdl_smfd

  !--------------------------------------------------------------------------
  ! mdl_smdd
  !--------------------------------------------------------------------------
  pure function mdl_smdf(d1, gd2)
    !
    ! :Purpose: Overloaded +
    !
    implicit none

    ! Arguments:
    real(8)         , intent(in)     :: d1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_smdf

    mdl_smdf%Var     = d1 + gd2%Var
    mdl_smdf%DVar(:) =      gd2%DVar(:)
  end function mdl_smdf

  !--------------------------------------------------------------------------
  ! mdl_smfi
  !--------------------------------------------------------------------------
  pure function mdl_smfi(gd1, i2)
    !
    ! :Purpose: Overloaded +
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    integer         , intent(in)     :: i2
    ! Result:
    type(struct_mdl)                 :: mdl_smfi

    mdl_smfi%Var     = gd1%Var  + i2
    mdl_smfi%DVar(:) = gd1%DVar(:)
  end function mdl_smfi

  !--------------------------------------------------------------------------
  ! mdl_smif
  !--------------------------------------------------------------------------
  pure function mdl_smif(i1, gd2)
    !
    ! :Purpose: Overloaded +
    !
    implicit none

    ! Arguments:
    integer         , intent(in)     :: i1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_smif

    mdl_smif%Var     = i1 + gd2%Var
    mdl_smif%DVar(:) =      gd2%DVar(:)
  end function mdl_smif

  !--------------------------------------------------------------------------
  ! mdl_smff
  !--------------------------------------------------------------------------
  pure function mdl_smff(gd1, gd2)
    !
    ! :Purpose: Overloaded +
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_smff

    mdl_smff%Var     = gd1%Var     + gd2%Var
    mdl_smff%DVar(:) = gd1%DVar(:) + gd2%DVar(:)
  end function mdl_smff

  !--------------------------------------------------------------------------
  ! mdl_sbfd
  !--------------------------------------------------------------------------
  pure function mdl_sbfd(gd1, d2)
    !
    ! :Purpose: Overloaded -
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    real(8)         , intent(in)     :: d2
    ! Result:
    type(struct_mdl)                 :: mdl_sbfd

    mdl_sbfd%Var     = gd1%Var  - d2
    mdl_sbfd%DVar(:) = gd1%DVar(:)
  end function mdl_sbfd

  !--------------------------------------------------------------------------
  ! mdl_sbdf
  !--------------------------------------------------------------------------
  pure function mdl_sbdf(d1, gd2)
    !
    ! :Purpose: Overloaded -
    !
    implicit none

    ! Arguments:
    real(8)         , intent(in)     :: d1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_sbdf

    mdl_sbdf%Var     = d1 - gd2%Var
    mdl_sbdf%DVar(:) =    - gd2%DVar(:)
  end function mdl_sbdf

  !--------------------------------------------------------------------------
  ! mdl_sbfi
  !--------------------------------------------------------------------------
  pure function mdl_sbfi(gd1, i2)
    !
    ! :Purpose: Overloaded -
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    integer         , intent(in)     :: i2
    ! Result:
    type(struct_mdl)                 :: mdl_sbfi

    mdl_sbfi%Var     = gd1%Var  - i2
    mdl_sbfi%DVar(:) = gd1%DVar(:)
  end function mdl_sbfi

  !--------------------------------------------------------------------------
  ! mdl_sbif
  !--------------------------------------------------------------------------
  pure function mdl_sbif(i1, gd2)
    !
    ! :Purpose: Overloaded -
    !
    implicit none

    ! Arguments:
    integer         , intent(in)     :: i1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_sbif

    mdl_sbif%Var     = i1 - gd2%Var
    mdl_sbif%DVar(:) =    - gd2%DVar(:)
  end function mdl_sbif

  !--------------------------------------------------------------------------
  ! mdl_sbff
  !--------------------------------------------------------------------------
  pure function mdl_sbff(gd1, gd2)
    !
    ! :Purpose: Overloaded -
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_sbff

    mdl_sbff%Var     = gd1%Var     - gd2%Var
    mdl_sbff%DVar(:) = gd1%DVar(:) - gd2%DVar(:)
  end function mdl_sbff

  !--------------------------------------------------------------------------
  ! mdl_mlfd
  !--------------------------------------------------------------------------
  pure function mdl_mlfd(gd1, d2)
    !
    ! :Purpose: Overloaded *
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    real(8)         , intent(in)     :: d2
    ! Result:
    type(struct_mdl)                 :: mdl_mlfd

    mdl_mlfd%Var     = d2 * gd1%Var
    mdl_mlfd%DVar(:) = d2 * gd1%DVar(:)
  end function mdl_mlfd

  !--------------------------------------------------------------------------
  ! mdl_mldf
  !--------------------------------------------------------------------------
  pure function mdl_mldf(d1, gd2)
    !
    ! :Purpose: Overloaded *
    !
    implicit none

    ! Arguments:
    real(8)         , intent(in)     :: d1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_mldf

    mdl_mldf%Var  = d1 * gd2%Var
    mdl_mldf%DVar = d1 * gd2%DVar
  end function mdl_mldf

  !--------------------------------------------------------------------------
  ! mdl_mlfi
  !--------------------------------------------------------------------------
  pure function mdl_mlfi(gd1, i2)
    !
    ! :Purpose: Overloaded *
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    integer         , intent(in)     :: i2
    ! Result:
    type(struct_mdl)                 :: mdl_mlfi

    mdl_mlfi%Var     = i2 * gd1%Var
    mdl_mlfi%DVar(:) = i2 * gd1%DVar(:)
  end function mdl_mlfi

  !--------------------------------------------------------------------------
  ! mdl_mlif
  !--------------------------------------------------------------------------
  pure function mdl_mlif(i1, gd2)
    !
    ! :Purpose: Overloaded *
    !
    implicit none

    ! Arguments:
    integer         , intent(in)     :: i1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_mlif

    mdl_mlif%Var  = i1 * gd2%Var
    mdl_mlif%DVar = i1 * gd2%DVar
  end function mdl_mlif

  !--------------------------------------------------------------------------
  ! mdl_mlff
  !--------------------------------------------------------------------------
  pure function mdl_mlff(gd1, gd2)
    !
    ! :Purpose: Overloaded *
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_mlff

    mdl_mlff%Var     =  gd1%Var * gd2%Var
    mdl_mlff%DVar(:) = (gd2%Var * gd1%DVar(:)) + (gd1%Var * gd2%DVar(:))
  end function mdl_mlff

  !--------------------------------------------------------------------------
  ! mdl_dvfd
  !--------------------------------------------------------------------------
  pure function mdl_dvfd(gd1, d2)
    !
    ! :Purpose: Overloaded /
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    real(8)         , intent(in)     :: d2
    ! Result:
    type(struct_mdl)                 :: mdl_dvfd

    mdl_dvfd%Var     = gd1%Var     / d2
    mdl_dvfd%DVar(:) = gd1%DVar(:) / d2
  end function mdl_dvfd

  !--------------------------------------------------------------------------
  ! mdl_dvdf
  !--------------------------------------------------------------------------
  pure function mdl_dvdf(d1, gd2)
    !
    ! :Purpose: Overloaded /
    !
    implicit none

    ! Arguments:
    real(8)         , intent(in)     :: d1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_dvdf

    mdl_dvdf%Var     =   d1 / gd2%Var
    mdl_dvdf%DVar(:) = (-d1 / gd2%Var**2) * gd2%DVar(:)
  end function mdl_dvdf

  !--------------------------------------------------------------------------
  ! mdl_dvfi
  !--------------------------------------------------------------------------
  pure function mdl_dvfi(gd1, i2)
    !
    ! :Purpose: Overloaded /
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    integer         , intent(in)     :: i2
    ! Result:
    type(struct_mdl)                 :: mdl_dvfi

    mdl_dvfi%Var     = gd1%Var     / i2
    mdl_dvfi%DVar(:) = gd1%DVar(:) / i2
  end function mdl_dvfi

  !--------------------------------------------------------------------------
  ! mdl_dvif
  !--------------------------------------------------------------------------
  pure function mdl_dvif(i1, gd2)
    !
    ! :Purpose: Overloaded /
    !
    implicit none

    ! Arguments:
    integer         , intent(in)     :: i1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_dvif

    mdl_dvif%Var     =   i1 / gd2%Var
    mdl_dvif%DVar(:) = (-i1 / gd2%Var**2) * gd2%DVar(:)
  end function mdl_dvif

  !--------------------------------------------------------------------------
  ! mdl_dvff
  !--------------------------------------------------------------------------
  pure function mdl_dvff(gd1, gd2)
    !
    ! :Purpose: Overloaded /
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_dvff

    ! Locals:
    real(8)                          :: onegd2

    onegd2 = 1._8 / gd2%Var
    mdl_dvff%Var     = gd1%Var * onegd2
    mdl_dvff%DVar(:) = onegd2 * gd1%DVar(:) - (gd1%Var*onegd2*onegd2) * gd2%DVar(:)
  end function mdl_dvff

  !--------------------------------------------------------------------------
  ! mdl_pwfd
  !--------------------------------------------------------------------------
  pure function mdl_pwfd(gd1, d2)
    !
    ! :Purpose: Overloaded **
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    real(8)         , intent(in)     :: d2
    ! Result:
    type(struct_mdl)                 :: mdl_pwfd

    mdl_pwfd%Var     =      gd1%Var** d2
    mdl_pwfd%DVar(:) = (d2*(gd1%Var**(d2-1.0d0))) * gd1%DVar(:)
  end function mdl_pwfd

  !--------------------------------------------------------------------------
  ! mdl_pwdf
  !--------------------------------------------------------------------------
  pure function mdl_pwdf(d1, gd2)
    !
    ! :Purpose: Overloaded **
    !
    implicit none

    ! Arguments:
    real(8)         , intent(in)     :: d1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_pwdf

    mdl_pwdf%Var     =          d1**gd2%Var
    mdl_pwdf%DVar(:) = (log(d1)*d1**gd2%Var) * gd2%DVar(:)
  end function mdl_pwdf

  !--------------------------------------------------------------------------
  ! mdl_pwfi
  !--------------------------------------------------------------------------
  pure function mdl_pwfi(gd1, i2)
    !
    ! :Purpose: Overloaded **
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    integer         , intent(in)     :: i2
    ! Result:
    type(struct_mdl)                 :: mdl_pwfi

    mdl_pwfi%Var     =      gd1%Var** i2
    mdl_pwfi%DVar(:) = (i2*(gd1%Var**(i2-1))) * gd1%DVar(:)
  end function mdl_pwfi

  !--------------------------------------------------------------------------
  ! mdl_pwif
  !--------------------------------------------------------------------------
  pure function mdl_pwif(i1, gd2)
    !
    ! :Purpose: Overloaded **
    !
    implicit none

    ! Arguments:
    integer         , intent(in)     :: i1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_pwif

    mdl_pwif%Var     =                i1**gd2%Var
    mdl_pwif%DVar(:) = (log(1.0d0*i1)*i1**gd2%Var) * gd2%DVar(:)
  end function mdl_pwif

  !--------------------------------------------------------------------------
  ! mdl_pwff
  !--------------------------------------------------------------------------
  pure function mdl_pwff(gd1, gd2)
    !
    ! :Purpose: Overloaded **
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    type(struct_mdl), intent(in)     :: gd2
    ! Result:
    type(struct_mdl)                 :: mdl_pwff

    mdl_pwff%Var     =               gd1%Var** gd2%Var
    mdl_pwff%DVar(:) = ( gd2%Var * ( gd1%Var**(gd2%Var-1) ) ) * gd1%DVar(:) + &
         (log(gd1%Var)*(gd1%Var**gd2%Var))*gd2%DVar(:)
  end function mdl_pwff

  !--------------------------------------------------------------------------
  ! mdl_sqr
  !--------------------------------------------------------------------------
  pure function mdl_sqr(gd1)
    !
    ! :Purpose: Overloaded sqrt
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_sqr

    mdl_sqr%Var     =           sqrt( gd1%Var )
    mdl_sqr%DVar(:) = (0.50d0 / sqrt( gd1%Var )) * gd1%DVar(:)
  end function mdl_sqr

  !--------------------------------------------------------------------------
  ! mdl_exp
  !--------------------------------------------------------------------------
  pure function mdl_exp(gd1)
    !
    ! :Purpose: Overloaded exp
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_exp

    mdl_exp%Var     = exp(gd1%Var)
    mdl_exp%DVar(:) = exp(gd1%Var) * gd1%DVar(:)
  end function mdl_exp

  !--------------------------------------------------------------------------
  ! mdl_log
  !--------------------------------------------------------------------------
  pure function mdl_log(gd1)
    !
    ! :Purpose: Overloaded log
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_log

    mdl_log%Var     =    log(gd1%Var)
    mdl_log%DVar(:) = (1.0d0/gd1%Var) * gd1%DVar(:)
  end function mdl_log

  !--------------------------------------------------------------------------
  ! mdl_cos
  !--------------------------------------------------------------------------
  pure function mdl_cos(gd1)
    !
    ! :Purpose: Overloaded cos
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_cos

    mdl_cos%Var     =         cos(gd1%Var)
    mdl_cos%DVar(:) = (-1.0d0*sin(gd1%Var)) * gd1%DVar(:)
  end function mdl_cos

  !--------------------------------------------------------------------------
  ! mdl_tan
  !--------------------------------------------------------------------------
  pure function mdl_tan(gd1)
    !
    ! :Purpose: Overloaded tan
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_tan

    mdl_tan%Var     =        tan(gd1%Var)
    mdl_tan%DVar(:) = (1.0d0/cos(gd1%Var)**2) * gd1%DVar(:)
  end function mdl_tan

  !--------------------------------------------------------------------------
  ! mdl_acos
  !--------------------------------------------------------------------------
  pure function mdl_acos(gd1)
    !
    ! :Purpose: Overloaded acos
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_acos

    mdl_acos%Var     = acos(gd1%Var)
    mdl_acos%DVar(:) = (-1.0d0/(1.0d0-gd1%Var*gd1%Var)) * gd1%DVar(:)
  end function mdl_acos

  !--------------------------------------------------------------------------
  ! mdl_atan
  !--------------------------------------------------------------------------
  pure function mdl_atan(gd1)
    !
    ! :Purpose: Overloaded atan
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_atan

    mdl_atan%Var     = atan(gd1%Var)
    mdl_atan%DVar(:) = (1.0d0/(1.0d0+gd1%Var**2)) * gd1%DVar(:)
  end function mdl_atan

  !--------------------------------------------------------------------------
  ! mdl_erf
  !--------------------------------------------------------------------------
  pure function mdl_erf(gd1)
    !
    ! :Purpose: Overloaded erf
    !
    implicit none

    ! Arguments:
    type(struct_mdl), intent(in)     :: gd1
    ! Result:
    type(struct_mdl)                 :: mdl_erf

    ! Locals:
    real(8)         , parameter      :: pi = MPC_PI_R8

    mdl_erf%Var     =                     erf( gd1%Var   )
    mdl_erf%DVar(:) = ((2.0d0/sqrt(pi)) * exp(-gd1%Var**2)) * gd1%DVar(:)
  end function mdl_erf

end module multiDual_mod
