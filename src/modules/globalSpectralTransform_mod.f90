
module globalSpectralTransform_mod
  ! MODULE globalSpectralTransform_mod (prefix='gst' category='4. Data Object transformations')
  !
  !:Purpose:  To perform global spectral transform (spherical harmonic transform
  !           with grid-point field on a standard global Gaussian grid).
  !
  use mpi_f08 ! this is the Fortran 2008 MPI library module
  use midasMpi_mod
  use codePrecision_mod
  use MathPhysConstants_mod
  use earthConstants_mod
  use utilities_mod
  use runtimeInfo_mod

  implicit none
  save
  private

  ! Public derived type
  public :: struct_gst

  ! Public subroutines
  public :: gst_setup
  public :: gst_speree, gst_speree_ad, gst_speree_kij, gst_speree_kij_ad, gst_reespe, gst_reespe_kij
  public :: gst_spgd, gst_spgda, gst_gdsp, gst_zleginv, gst_zlegdir
  public :: gst_ilaList_mpilocal, gst_ilaList_mpiglobal

  ! Public functions
  public :: gst_getRmu, gst_getRwt, gst_getnind, gst_getrlati
  public :: gst_getrnnp1, gst_getr1snp1, gst_getzleg, gst_getNla, gst_getNtrunc


  type  :: struct_gst
    logical               :: allocated = .false.
    real(8),allocatable   :: rmu(:)
    real(8),allocatable   :: rwt(:)
    real(8),allocatable   :: rsqm2(:)
    real(8),allocatable   :: r1qm2(:)
    real(8),allocatable   :: rlati(:)
    integer,allocatable   :: nind(:)
    integer,allocatable   :: nindrh(:)
    real(8),allocatable   :: dalp(:,:)
    real(8),allocatable   :: dealp(:,:)
    real(8),allocatable   :: rwocs(:)
    real(8),allocatable   :: r1mu2(:)
    real(8),allocatable   :: rcolat(:)
    real(8),allocatable   :: r1mui(:)
    real(8),allocatable   :: r1mua(:)
    integer,allocatable   :: nclm(:)
    real(8),allocatable   :: r1snp1(:)
    real(8),allocatable   :: rnnp1(:)
    real(8),allocatable   :: zleg(:,:)
    integer               :: ntrunc
    integer               :: nla
    integer               :: nlarh
    integer               :: njlath
    integer               :: ni
    integer               :: nj
    integer               :: nk
    integer               :: myLatBeg, myLatEnd, latPerPE, latPerPEmax
    integer,allocatable   :: allLatBeg(:), allLatEnd(:), allLatPerPE(:)
    integer               :: myLonBeg, myLonEnd, lonPerPE, lonPerPEmax
    integer,allocatable   :: allLonBeg(:), allLonEnd(:), allLonPerPE(:)
    integer               :: myLatHalfBeg, myLatHalfEnd
    integer               :: mymBeg, mymEnd, mymSkip, mymCount, maxmCount
    integer               :: mynBeg, mynEnd, mynSkip, mynCount
    integer               :: myNla, maxMyNla
    integer,allocatable   :: allNla(:)
    integer,allocatable   :: mymIndex(:)
    integer,pointer       :: ilaList(:), allIlaList(:,:)
    integer,allocatable   :: allmBeg(:), allmEnd(:), allmSkip(:)
    integer,allocatable   :: allnBeg(:), allnEnd(:), allnSkip(:)
    integer               :: myLevBeg, myLevEnd, myLevCount, maxMyLevCount
    integer,allocatable   :: allLevBeg(:), allLevEnd(:)
  end type struct_gst

  integer :: nlatbd = 8

contains

  integer function GST_getNla(gst)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in) :: gst  ! gst data structure

    gst_getNla = gst%myNla

  end function GST_getNla

  integer function GST_getNtrunc(gst)
    !
    ! :Purpose: To know the internal nTrunc use when nTrunc_in was set to -1 (no truncation) in gst_setup
    !
    implicit none

    ! Arguments:
    type(struct_gst), intent(in) :: gst  ! gst data structure

    gst_getNtrunc = gst%nTrunc

  end function GST_getNtrunc

  real(8) function GST_getRmu(gst,latIndex)
    implicit none

    ! Arguments:
    type(struct_gst),  intent(in) :: gst      ! gst data structure
    integer,           intent(in) :: latIndex ! latitude index

    ! Locals:
    integer :: latIndex2

    ! use a flipped latitude (south to north)
    latIndex2 = gst%nj - latIndex + 1
    gst_getRmu = gst%rmu(latIndex2)

  end function GST_getRmu


  real(8) function GST_getRnnp1(gst,ilaIndex)
    implicit none

    ! Arguments:
    type(struct_gst),  intent(in) :: gst      ! gst data structure
    integer,           intent(in) :: ilaIndex ! spectral coefficient index

    gst_getRnnp1 = gst%rnnp1(ilaIndex)

  end function GST_getRnnp1


  real(8) function GST_getR1snp1(gst,ilaIndex)
    implicit none

    ! Arguments:
    type(struct_gst),  intent(in) :: gst      ! gst data structure
    integer,           intent(in) :: ilaIndex ! spectral coefficient index

    gst_getR1snp1 = gst%r1snp1(ilaIndex)

  end function GST_getR1snp1


  real(8) function GST_getRwt(gst,latIndex)
    implicit none

    ! Arguments:
    type(struct_gst),  intent(in) :: gst      ! gst data structure
    integer,           intent(in) :: latIndex ! latitude index

    ! Locals:
    integer :: latIndex2

    ! use a flipped latitude (south to north)
    latIndex2 = gst%nj - latIndex + 1
    gst_getRwt = gst%rwt(latIndex2)

  end function GST_getRwt


  integer function GST_getNind(gst,mIndex)
    implicit none

    ! Arguments:
    type(struct_gst),  intent(in) :: gst    ! gst data structure
    integer,           intent(in) :: mIndex ! zonal spectral coefficient index

    gst_getNind = gst%nind(mIndex)

  end function GST_getNind


  real(8) function GST_getRlati(gst,latIndex)
    implicit none

    ! Arguments:
    type(struct_gst),  intent(in) :: gst      ! gst data structure
    integer,           intent(in) :: latIndex ! latitude index

    ! Locals:
    integer :: latIndex2

    ! use a flipped latitude (south to north)
    latIndex2 = gst%nj - latIndex + 1
    gst_getRlati = gst%rlati(latIndex2)

  end function GST_getRlati


  real(8) function GST_getzleg(gst,legendreIndex,latIndex)
    !
    !:Purpose: To pass on Legendre polynomial element
    !
    implicit none

    ! Arguments:
    type(struct_gst), intent(in) :: gst           ! gst data structure
    integer,          intent(in) :: legendreIndex ! spectral coefficient index
    integer,          intent(in) :: latIndex      ! latitude index

    gst_getzleg=gst%zleg(legendreIndex,latIndex)

  end function GST_getzleg


  subroutine GST_ilaList_mpiglobal(gst,ilaList,myNla,maxMyNla,mymBeg,&
                                   mymEnd,mymSkip,mynBeg,mynEnd,mynSkip)
    !
    !:Purpose: To produce an array to convert an mpilocal "ila" into an
    !          mpiglobal "ila"
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst        ! gst data structure
    integer, pointer, intent(out) :: ilaList(:) ! list of spectral coefficients
    integer,          intent(out) :: myNla      ! local number of spectral coeff
    integer,          intent(out) :: maxMyNla   ! max of local number of spectral coeff
    integer,          intent(in)  :: mymBeg     ! local first zonal spectral coeff index
    integer,          intent(in)  :: mymEnd     ! local last zonal spectral coeff index
    integer,          intent(in)  :: mymSkip    ! local skip between zonal spectral coeff index
    integer,          intent(in)  :: mynBeg     ! local first total wavenumber index
    integer,          intent(in)  :: mynEnd     ! local last total wavenumber index
    integer,          intent(in)  :: mynSkip    ! local skip between total wavenumeber index

    ! Locals:
    integer          :: jm, jn

    ! compute mpilocal value of nla
    myNla = 0
    do jm = mymBeg, mymEnd, mymSkip
      do jn = mynBeg, mynEnd, mynSkip
        if(jm.le.jn) then
          myNla = myNla + 1
        end if
      end do
    end do

    ! determine maximum value of myNla over all processors (used for dimensioning)
    call mmpi_allReduce(myNla, maxMyNla, mmpi_max)

    allocate(ilaList(maxMyNla))
    ilaList(:) = 0

    myNla = 0
    do jm = mymBeg, mymEnd, mymSkip
      do jn = mynBeg, mynEnd, mynSkip
        if(jm.le.jn) then
          myNla = myNla + 1
          ilaList(myNla) = gst_getNind(gst,jm) + jn - jm
        end if
      end do
    end do

  end subroutine GST_ilaList_mpiglobal


  subroutine GST_ilaList_mpilocal(gst,ilaList,mymBeg,mymEnd,mymSkip,&
                                  mynBeg,mynEnd,mynSkip)
    !
    !:Purpose: To produce an array to convert an mpiglobal "ila" into an
    !          mpilocal "ila"
    !
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst        ! gst data structure
    integer, pointer, intent(out) :: ilaList(:) ! list of spectral coefficients
    integer,          intent(in)  :: mymBeg     ! local first zonal spectral coeff index
    integer,          intent(in)  :: mymEnd     ! local last zonal spectral coeff index
    integer,          intent(in)  :: mymSkip    ! local skip between zonal spectral coeff index
    integer,          intent(in)  :: mynBeg     ! local first total wavenumber index
    integer,          intent(in)  :: mynEnd     ! local last total wavenumber index
    integer,          intent(in)  :: mynSkip    ! local skip between total wavenumeber index

    ! Locals:
    integer          :: jm, jn, myNla

    ! assume mpiglobal value of nla already set in gst structure
    allocate(ilaList(gst%nla))
    ilaList(:) = 0

    myNla = 0
    do jm = mymBeg, mymEnd, mymSkip
      do jn = mynBeg, mynEnd, mynSkip
        if(jm.le.jn) then
          myNla = myNla + 1
          ilaList(gst_getNind(gst,jm) + jn - jm) = myNla
        end if
      end do
    end do

  end subroutine GST_ilaList_mpilocal


  subroutine gst_setup(gst,ni_in,nj_in,ntrunc_in,maxlevels_in)
    implicit none

    ! Arguments:
    type(struct_gst), intent(inout) :: gst          ! gst data structure
    integer,          intent(in)    :: ni_in        ! number longitude grid points
    integer,          intent(in)    :: nj_in        ! number latitude grid points
    integer,          intent(in)    :: ntrunc_in    ! spectral truncation
    integer,          intent(in)    :: maxlevels_in ! maximum number of vertical levels

    ! Locals:
    integer  :: jn, jm, ila
    integer  :: latPerPE, latPerPEmax, myLatBeg, myLatEnd, myLatHalfBeg, myLatHalfEnd
    integer  :: lonPerPE, lonPerPEmax, myLonBeg, myLonEnd
    integer  :: myLevBeg, myLevEnd, myLevCount
    integer  :: mymBeg, mymEnd, mymSkip, mymCount
    integer  :: mynBeg, mynEnd, mynSkip, mynCount
    real(8)  :: znnp1, z1snp1

    if (mmpi_myid.eq.0) write(*,*) 'gst_setup: Now setting up spectral transform'
    if (mmpi_myid.eq.0) write(*,*) 'gst_setup: following *kind* used for internal reals : ', pre_specTransReal

    gst%allocated = .true.
    gst%ni = ni_in
    gst%nj = nj_in
    gst%njlath = (gst%nj + 1)/2

    if (ntrunc_in == -1) then ! no truncation case
      gst%ntrunc = gst%ni / 2
    else
      gst%ntrunc = ntrunc_in
    end if
    gst%nla = (gst%ntrunc + 1) * (gst%ntrunc +2)/2
    gst%nlarh = (gst%ntrunc+1) * (gst%ntrunc+1)
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: ntrunc=', gst%ntrunc

    call mmpi_setup_latbands(gst%nj,  &
         latPerPE, latPerPEmax, myLatBeg, myLatEnd, myLatHalfBeg, myLatHalfEnd)
    call mmpi_setup_lonbands(gst%ni,  &
         lonPerPE, lonPerPEmax, myLonBeg, myLonEnd)

    gst%nk = maxlevels_in
    ! 2D MPI decomposition: split levels across npex
    call mmpi_setup_levels(maxlevels_in, myLevBeg, myLevEnd, myLevCount)
    write(*,*) 'gst_setup: myLevBeg,End,Count=', myLevBeg, myLevEnd, myLevCount

    !!! Distribution of lon/lat tiles (gridpoint space) and n/m (spectral space)
    ! range of lons handled by this processor
    gst%myLonBeg = myLonBeg
    gst%myLonEnd = myLonEnd
    gst%lonPerPE = lonPerPE
    gst%lonPerPEmax = lonPerPEmax
    ! range of lats handled by this processor
    gst%myLatBeg = myLatBeg
    gst%myLatEnd = myLatEnd
    gst%myLatHalfBeg = myLatHalfBeg
    gst%myLatHalfEnd = myLatHalfEnd
    gst%latPerPE = latPerPE
    gst%latPerPEmax = latPerPEmax
    ! range of n handled by this processor
    call mmpi_setup_n(gst%ntrunc,mynBeg,mynEnd,mynSkip,mynCount)
    gst%mynBeg = mynBeg
    gst%mynEnd = mynEnd
    gst%mynSkip = mynSkip
    gst%mynCount = mynCount
    ! range of m handled by this processor
    call mmpi_setup_m(gst%ntrunc,mymBeg,mymEnd,mymSkip,mymCount)
    gst%mymBeg = mymBeg
    gst%mymEnd = mymEnd
    gst%mymSkip = mymSkip
    gst%mymCount = mymCount
    call mmpi_allReduce(gst%mymCount, gst%maxmCount, mmpi_max)
    ! range of levels handled by this processor when in spectral space
    gst%myLevBeg = myLevBeg
    gst%myLevEnd = myLevEnd
    gst%myLevCount = myLevCount
    call mmpi_allReduce(gst%myLevCount, gst%maxMyLevCount, mmpi_max)

    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allocating comleg...'
    call allocate_comleg(gst)
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: calling suleg...'
    call suleg(gst,.false.)
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: calling sualp...'
    call sualp(gst)

    ! compute the list of spectral coefficient indices when distributed by n and m
    call gst_ilaList_mpiglobal(gst,gst%ilaList,gst%myNla,gst%maxMyNla,  &
                               gst%mymBeg,gst%mymEnd,gst%mymSkip,  &
                               gst%mynBeg,gst%mynEnd,gst%mynSkip)

    allocate(gst%allNla(mmpi_npex))
    allocate(gst%allIlaList(gst%maxMyNla,mmpi_npex))
    call mmpi_allGather(gst%myNla,   gst%allNla, communicator_opt = mmpi_comm_EW)
    call mmpi_allGather(gst%ilaList, gst%allIlaList, gst%maxMyNla, &
                        communicator_opt = mmpi_comm_EW)

    allocate(gst%allLonBeg(mmpi_npex))
    allocate(gst%allLonEnd(mmpi_npex))
    allocate(gst%allLonPerPE(mmpi_npex))
    call mmpi_allGather(gst%myLonBeg, gst%allLonBeg,   communicator_opt = mmpi_comm_EW)
    call mmpi_allGather(gst%myLonEnd, gst%allLonEnd,   communicator_opt = mmpi_comm_EW)
    call mmpi_allGather(gst%lonPerPE, gst%allLonPerPE, communicator_opt = mmpi_comm_EW)

    allocate(gst%allLatBeg(mmpi_npey))
    allocate(gst%allLatEnd(mmpi_npey))
    allocate(gst%allLatPerPE(mmpi_npey))
    call mmpi_allGather(gst%myLatBeg, gst%allLatBeg,   communicator_opt = mmpi_comm_NS)
    call mmpi_allGather(gst%myLatEnd, gst%allLatEnd,   communicator_opt = mmpi_comm_NS)
    call mmpi_allGather(gst%latPerPE, gst%allLatPerPE, communicator_opt = mmpi_comm_NS)

    allocate(gst%mymIndex(gst%mymBeg:gst%mymEnd))
    gst%mymIndex(:) = 0
    do jm = gst%mymBeg,gst%mymEnd,gst%mymSkip
      if(jm.eq.gst%mymBeg) then
        gst%mymIndex(jm) = 1
      else
        gst%mymIndex(jm) = gst%mymIndex(jm-gst%mymSkip) + 1
      end if
      write(*,*) 'gst_setup: mymIndex(',jm,')=',gst%mymIndex(jm)
    end do

    allocate(gst%allnBeg(mmpi_npex))
    allocate(gst%allnEnd(mmpi_npex))
    allocate(gst%allnSkip(mmpi_npex))
    call mmpi_allGather(gst%mynBeg,  gst%allnBeg,  communicator_opt = mmpi_comm_EW)
    call mmpi_allGather(gst%mynEnd,  gst%allnEnd,  communicator_opt = mmpi_comm_EW)
    call mmpi_allGather(gst%mynSkip, gst%allnSkip, communicator_opt = mmpi_comm_EW)

    allocate(gst%allmBeg(mmpi_npey))
    allocate(gst%allmEnd(mmpi_npey))
    allocate(gst%allmSkip(mmpi_npey))
    call mmpi_allGather(gst%mymBeg, gst%allmBeg,   communicator_opt = mmpi_comm_NS)
    call mmpi_allGather(gst%mymEnd, gst%allmEnd,   communicator_opt = mmpi_comm_NS)
    call mmpi_allGather(gst%mymSkip, gst%allmSkip, communicator_opt = mmpi_comm_NS)

    allocate(gst%allLevBeg(mmpi_npex))
    allocate(gst%allLevEnd(mmpi_npex))
    call mmpi_allGather(gst%myLevBeg, gst%allLevBeg, communicator_opt = mmpi_comm_EW)
    call mmpi_allGather(gst%myLevEnd, gst%allLevEnd, communicator_opt = mmpi_comm_EW)

    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allLonBeg=',gst%allLonBeg
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allLonEnd=',gst%allLonEnd
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allLatBeg=',gst%allLatBeg
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allLatEnd=',gst%allLatEnd
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allnBeg=',gst%allnBeg
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allnEnd=',gst%allnEnd
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allnSkip=',gst%allnSkip
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allmBeg=',gst%allmBeg
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allmEnd=',gst%allmEnd
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allmSkip=',gst%allmSkip
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allLevBeg=',gst%allLevBeg
    if(mmpi_myid.eq.0) write(*,*) 'gst_setup: allLevEnd=',gst%allLevEnd
    write(*,*) 'gst_setup: mymCount=',gst%mymCount
    write(*,*) 'gst_setup: maxmCount=',gst%maxmCount
    write(*,*) 'gst_setup: myNla=',gst%myNla
    write(*,*) 'gst_setup: maxMyNla=',gst%maxMyNla

    allocate(gst%r1snp1(gst%nla))
    allocate(gst%rnnp1(gst%nla))
    gst%r1snp1(1) = 0.d0
    gst%rnnp1(1) = 0.d0
    do jn = 1, gst%ntrunc
       znnp1  = -real(jn,8)*real(jn+1,8)
       z1snp1 =  1.d0/znnp1
       do jm = 0, jn
          ila = gst%nind(jm) + jn - jm
          gst%r1snp1(ila) = z1snp1
          gst%rnnp1(ila) = znnp1
       end do
    end do

    call gst_zlegpol(gst)

  end subroutine gst_setup

!-------------------------------------------------------------------------------
! Data transposes with respect to 1 of 2 dimensions (i.e. NS or EW)
!-------------------------------------------------------------------------------

  subroutine transpose2d_NtoLev(gst,psp_in,psp_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                          ! gst data structure
    real(8),          intent(in)  :: psp_in (gst%myNla,2,gst%nk)  ! spectal state in
    real(8),          intent(out) :: psp_out(gst%nla,2, &         ! spectral state out
                                             gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    real(pre_specTransReal) :: sp_send(gst%maxMyNla, 2, &
                                       gst%maxMyLevCount, mmpi_npex)
    real(pre_specTransReal) :: sp_recv(gst%maxMyNla, 2, &
                                       gst%maxMyLevCount, mmpi_npex)
    integer :: yourid,ila,icount,jlev,jlev2

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_EW,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(153,'low-level--gst_transpose_NtoLEV')

    !$OMP PARALLEL DO PRIVATE(yourid,jlev,jlev2,icount)
    do yourid = 0, (mmpi_npex-1)
      do jlev = gst%allLevBeg(yourid+1), gst%allLevEnd(yourid+1)
        jlev2 = jlev - gst%allLevBeg(yourid+1) + 1
        do icount = 1, gst%myNla
          sp_send(icount,1,jlev2,yourid+1) = psp_in(icount,1,jlev)
          sp_send(icount,2,jlev2,yourid+1) = psp_in(icount,2,jlev)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npex.gt.1) then
      call mmpi_alltoall(sp_send, sp_recv, communicator_opt = mmpi_comm_EW)
    else
      sp_recv(:,:,:,1) = sp_send(:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(yourid,jlev,jlev2,icount,ila)
    do yourid = 0, (mmpi_npex-1)
      do jlev = gst%myLevBeg, gst%myLevEnd
        jlev2 = jlev - gst%myLevBeg + 1
        do icount = 1, gst%allNla(yourid+1)
          ila = gst%allIlaList(icount,yourid+1)
          psp_out(ila,1,jlev) = sp_recv(icount,1,jlev2,yourid+1)
          psp_out(ila,2,jlev) = sp_recv(icount,2,jlev2,yourid+1)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(153)

  end subroutine transpose2d_NtoLev


  subroutine transpose2d_LevtoN(gst,psp_in,psp_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                           ! gst data structure
    real(8),          intent(in)  :: psp_in (gst%nla, 2, &         ! spectral state in
                                             gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(out) :: psp_out(gst%myNla, 2, gst%nk) ! spectral state out

    ! Locals:
    real(pre_specTransReal) :: sp_send(gst%maxMyNla, 2, &
                                       gst%maxMyLevCount, mmpi_npex)
    real(pre_specTransReal) :: sp_recv(gst%maxMyNla, 2, &
                                       gst%maxMyLevCount, mmpi_npex)
    integer :: yourid,ila,icount,jlev,jlev2

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_EW,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(153,'low-level--gst_transpose_NtoLEV')

    !$OMP PARALLEL DO PRIVATE(yourid,jlev,jlev2,icount,ila)
    do yourid = 0, (mmpi_npex-1)
      do jlev = gst%myLevBeg, gst%myLevEnd
        jlev2 = jlev - gst%myLevBeg + 1
        sp_send(:,:,jlev2,yourid+1) = 0.0d0
        do icount = 1, gst%allNla(yourid+1)
          ila = gst%allIlaList(icount,yourid+1)
          sp_send(icount,1,jlev2,yourid+1) = psp_in(ila,1,jlev)
          sp_send(icount,2,jlev2,yourid+1) = psp_in(ila,2,jlev)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npex.gt.1) then
      call mmpi_alltoall(sp_send, sp_recv, communicator_opt = mmpi_comm_EW)
    else
      sp_recv(:,:,:,1) = sp_send(:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(yourid,jlev,jlev2,icount)
    do yourid = 0, (mmpi_npex-1)
      do jlev = gst%allLevBeg(yourid+1), gst%allLevEnd(yourid+1)
        jlev2 = jlev - gst%allLevBeg(yourid+1) + 1
        do icount = 1, gst%myNla
          psp_out(icount,1,jlev) = sp_recv(icount,1,jlev2,yourid+1)
          psp_out(icount,2,jlev) = sp_recv(icount,2,jlev2,yourid+1)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(153)

  end subroutine transpose2d_LevtoN


  subroutine transpose2d_MtoLat(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                          ! gst data structure
    real(8),          intent(in)  :: pgd_in(2*gst%maxmCount, gst%nj, &            ! grid state in
                                            gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(out) :: pgd_out(gst%ni, gst%myLatBeg:gst%myLatEnd, & ! grid state out
                                             gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    real(pre_specTransReal) :: gd_send(gst%maxmCount, 2, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npey)
    real(pre_specTransReal) :: gd_recv(gst%maxmCount, 2, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npey)
    integer :: yourid,jm,jm2,icount,jlev,jlev2,jlat,jlat2

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_NS,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(154,'low-level--gst_transpose_MtoLAT')

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,jlev2,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      do jlev = gst%myLevBeg, gst%myLevEnd
        jlev2 = jlev - gst%myLevBeg + 1
        gd_send(:, :, :, jlev2, yourid+1) = 0.0d0
        do jlat = gst%allLatBeg(yourid+1), gst%allLatEnd(yourid+1)
          jlat2 = jlat - gst%allLatBeg(yourid+1) + 1
          icount = 0
          do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip
            jm2 = 2*gst%mymIndex(jm)
            icount = icount + 1
            gd_send(icount, 1, jlat2, jlev2, yourid+1) = pgd_in(jm2-1, jlat, jlev)
            gd_send(icount, 2, jlat2, jlev2, yourid+1) = pgd_in(jm2  , jlat, jlev)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npey.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_NS)
    else
      gd_recv(:,:,:,:,1) = gd_send(:,:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,jlev2,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      do jlev = gst%myLevBeg, gst%myLevEnd
        jlev2 = jlev - gst%myLevBeg + 1
        do jlat = gst%myLatBeg, gst%myLatEnd
          jlat2 = jlat - gst%myLatBeg + 1
          icount = 0
          do jm = gst%allmBeg(yourid+1), gst%allmEnd(yourid+1), gst%allmSkip(yourid+1)
            jm2 = 2*jm+1
            icount = icount + 1
            pgd_out(jm2  , jlat, jlev) = gd_recv(icount, 1, jlat2, jlev2, yourid+1)
            pgd_out(jm2+1, jlat, jlev) = gd_recv(icount, 2, jlat2, jlev2, yourid+1)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(154)

  end subroutine transpose2d_MtoLat


  subroutine transpose2d_MtoLat_kij(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                  ! gst data structure
    real(8),          intent(in)  :: pgd_in(gst%maxMyLevCount, &          ! grid state in
                                            2*gst%maxmCount, gst%nj)
    real(8),          intent(out) :: pgd_out(gst%maxMyLevCount, gst%ni, & ! grid state out
                                             gst%myLatBeg:gst%myLatEnd)

    ! Locals:
    real(pre_specTransReal), allocatable, save :: gd_send(:,:,:,:,:)
    real(pre_specTransReal), allocatable, save :: gd_recv(:,:,:,:,:)
    integer :: yourid,jm,jm2,icount,jlev,jlat,jlat2

    call utl_reAllocate(gd_send, gst%maxMyLevCount, gst%maxmCount, 2, gst%latPerPEmax, mmpi_npey)
    call utl_reAllocate(gd_recv, gst%maxMyLevCount, gst%maxmCount, 2, gst%latPerPEmax, mmpi_npey)

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_NS,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(154,'low-level--gst_transpose_MtoLAT')

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      gd_send(:, :, :, :, yourid+1) = 0.0d0
      do jlat = gst%allLatBeg(yourid+1), gst%allLatEnd(yourid+1)
        jlat2 = jlat - gst%allLatBeg(yourid+1) + 1
        icount = 0
        do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip
          jm2 = 2*gst%mymIndex(jm)
          icount = icount + 1
          do jlev = 1, gst%maxMyLevCount
            gd_send(jlev, icount, 1, jlat2, yourid+1) = pgd_in(jlev, jm2-1, jlat)
            gd_send(jlev, icount, 2, jlat2, yourid+1) = pgd_in(jlev, jm2  , jlat)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_NS,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(156,'low-level--gst_transpose_MtoLAT-mpi')

    if(mmpi_npey.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_NS)
    else
      gd_recv(:,:,:,:,1) = gd_send(:,:,:,:,1)
    end if

    call rti_tmg_stop(156)

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      do jlat = gst%myLatBeg, gst%myLatEnd
        jlat2 = jlat - gst%myLatBeg + 1
        icount = 0
        do jm = gst%allmBeg(yourid+1), gst%allmEnd(yourid+1), gst%allmSkip(yourid+1)
          jm2 = 2*jm+1
          icount = icount + 1
          do jlev = 1, gst%maxMyLevCount
            pgd_out(jlev, jm2  , jlat) = gd_recv(jlev, icount, 1, jlat2, yourid+1)
            pgd_out(jlev, jm2+1, jlat) = gd_recv(jlev, icount, 2, jlat2, yourid+1)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(154)

  end subroutine transpose2d_MtoLat_kij


  subroutine transpose2d_LattoM(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                         ! gst data structure
    real(8),          intent(in)  :: pgd_in(gst%ni, gst%myLatBeg:gst%myLatEnd, & ! grid state in
                                            gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(out) :: pgd_out(2*gst%maxmCount, gst%nj,  &         ! grid state out
                                             gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    real(pre_specTransReal) :: gd_send(gst%maxmCount, 2, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npey)
    real(pre_specTransReal) :: gd_recv(gst%maxmCount, 2, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npey)
    integer :: yourid,jm,jm2,icount,jlev,jlev2,jlat,jlat2

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_NS,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(154,'low-level--gst_transpose_MtoLAT')

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,jlev2,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      do jlev = gst%myLevBeg, gst%myLevEnd
        jlev2 = jlev - gst%myLevBeg + 1
        gd_send(:, :, :, jlev2, yourid+1) = 0.0d0
        do jlat = gst%myLatBeg, gst%myLatEnd
          jlat2 = jlat - gst%myLatBeg + 1
          icount = 0
          do jm = gst%allmBeg(yourid+1), gst%allmEnd(yourid+1), gst%allmSkip(yourid+1)
            jm2 = 2*jm+1
            icount = icount + 1
            gd_send(icount, 1, jlat2, jlev2, yourid+1) = pgd_in(jm2  , jlat, jlev)
            gd_send(icount, 2, jlat2, jlev2, yourid+1) = pgd_in(jm2+1, jlat, jlev)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npey.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_NS)
    else
      gd_recv(:,:,:,:,1) = gd_send(:,:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,jlev2,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      do jlev = gst%myLevBeg, gst%myLevEnd
        jlev2 = jlev - gst%myLevBeg + 1
        do jlat = gst%allLatBeg(yourid+1), gst%allLatEnd(yourid+1)
          jlat2 = jlat - gst%allLatBeg(yourid+1) + 1
          icount = 0
          do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip
            jm2 = 2*gst%mymIndex(jm)
            icount = icount + 1
            pgd_out(jm2-1,jlat,jlev) = gd_recv(icount,1,jlat2,jlev2,yourid+1)
            pgd_out(jm2  ,jlat,jlev) = gd_recv(icount,2,jlat2,jlev2,yourid+1)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(154)

  end subroutine transpose2d_LattoM


  subroutine transpose2d_LattoM_kij(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                 ! gst data structure
    real(8),          intent(in)  :: pgd_in(gst%maxMyLevCount, gst%ni, & ! grid state in
                                            gst%myLatBeg:gst%myLatEnd)
    real(8),          intent(out) :: pgd_out(gst%maxMyLevCount, &        ! grid state out
                                             2*gst%maxmCount, gst%nj)

    ! Locals:
    real(pre_specTransReal), allocatable, save :: gd_send(:,:,:,:,:)
    real(pre_specTransReal), allocatable, save :: gd_recv(:,:,:,:,:)
    integer :: yourid,jm,jm2,icount,jlev,jlat,jlat2

    call utl_reAllocate(gd_send, gst%maxMyLevCount, gst%maxmCount, 2, gst%latPerPEmax, mmpi_npey)
    call utl_reAllocate(gd_recv, gst%maxMyLevCount, gst%maxmCount, 2, gst%latPerPEmax, mmpi_npey)

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_NS,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(154,'low-level--gst_transpose_MtoLAT')

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      gd_send(:, :, :, :, yourid+1) = 0.0d0
      do jlat = gst%myLatBeg, gst%myLatEnd
        jlat2 = jlat - gst%myLatBeg + 1
        icount = 0
        do jm = gst%allmBeg(yourid+1), gst%allmEnd(yourid+1), gst%allmSkip(yourid+1)
          jm2 = 2*jm+1
          icount = icount + 1
          do jlev = 1, gst%maxMyLevCount
            gd_send(jlev, icount, 1, jlat2, yourid+1) = pgd_in(jlev, jm2  , jlat)
            gd_send(jlev, icount, 2, jlat2, yourid+1) = pgd_in(jlev, jm2+1, jlat)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_NS,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(156,'low-level--gst_transpose_MtoLAT-mpi')

    if(mmpi_npey.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_NS)
    else
      gd_recv(:,:,:,:,1) = gd_send(:,:,:,:,1)
    end if

    call rti_tmg_stop(156)

    !$OMP PARALLEL DO PRIVATE(yourid,jlat,jlat2,jlev,icount,jm,jm2)
    do yourid = 0, (mmpi_npey-1)
      do jlat = gst%allLatBeg(yourid+1), gst%allLatEnd(yourid+1)
        jlat2 = jlat - gst%allLatBeg(yourid+1) + 1
        icount = 0
        do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip
          jm2 = 2*gst%mymIndex(jm)
          icount = icount + 1
          do jlev = 1, gst%maxMyLevCount
            pgd_out(jlev, jm2-1, jlat) = gd_recv(jlev, icount, 1, jlat2, yourid+1)
            pgd_out(jlev, jm2  , jlat) = gd_recv(jlev, icount, 2, jlat2, yourid+1)
          end do
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(154)

  end subroutine transpose2d_LattoM_kij


  subroutine transpose2d_LevtoLon(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                         ! gst data structure
    real(8),          intent(in)  :: pgd_in(gst%ni, gst%myLatBeg:gst%myLatEnd, & ! grid state in
                                            gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(out) :: pgd_out(gst%myLonBeg:gst%myLonEnd, &        ! grid state out
                                             gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    real(pre_specTransReal) :: gd_send(gst%lonPerPEmax, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npex)
    real(pre_specTransReal) :: gd_recv(gst%lonPerPEmax, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npex)
    integer :: youridP1, jlev, jlev2

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_EW,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(155,'low-level--gst_transpose_LEVtoLON')

    !$OMP PARALLEL DO PRIVATE(youridP1,jlev,jlev2)
    do jlev = gst%myLevBeg, gst%myLevEnd
      jlev2 = jlev - gst%myLevBeg + 1
      do youridP1 = 1, mmpi_npex
        gd_send(:, :, jlev2, youridP1) =  0.0d0
        gd_send(1:gst%allLonPerPE(youridP1), 1:gst%latPerPE, jlev2, youridP1) =  &
          pgd_in(gst%allLonBeg(youridP1):gst%allLonEnd(youridP1), :, jlev)
      end do
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npex.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_EW)
    else
      gd_recv(:,:,:,1) = gd_send(:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(youridP1,jlev,jlev2)
    do youridP1 = 1, mmpi_npex
      do jlev=gst%allLevBeg(youridP1),gst%allLevEnd(youridP1)
        jlev2=jlev-gst%allLevBeg(youridP1)+1
        pgd_out(:, :, jlev) = gd_recv(1:gst%lonPerPE, 1:gst%latPerPE, jlev2, youridP1)
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(155)

  end subroutine transpose2d_LevtoLon

  subroutine transpose2d_LevtoLon_kij(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                          ! gst data structure
    real(8),          intent(in)  :: pgd_in(gst%maxMyLevCount, gst%ni, &          ! grid state in
                                            gst%myLatBeg:gst%myLatEnd)
    real(8),          intent(out) :: pgd_out(gst%nk, gst%myLonBeg:gst%myLonEnd, & ! grid state out
                                             gst%myLatBeg:gst%myLatEnd)

    ! Locals:
    real(pre_specTransReal) :: gd_send(gst%maxMyLevCount, gst%lonPerPEmax,&
                                       gst%latPerPEmax, mmpi_npex)
    real(pre_specTransReal) :: gd_recv(gst%maxMyLevCount, gst%lonPerPEmax,&
                                       gst%latPerPEmax, mmpi_npex)
    integer :: youridP1, yourNumLev

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_EW,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(155,'low-level--gst_transpose_LEVtoLON')

    !$OMP PARALLEL DO PRIVATE(youridP1)
    do youridP1 = 1, mmpi_npex
      gd_send(:, :, :, youridP1) = 0.0d0
      gd_send(:, 1:gst%allLonPerPE(youridP1), 1:gst%latPerPE, youridP1) =  &
        pgd_in(:, gst%allLonBeg(youridP1):gst%allLonEnd(youridP1), :)
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npex.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_EW)
    else
      gd_recv(:,:,:,1) = gd_send(:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(youridP1,yourNumLev)
    do youridP1 = 1, mmpi_npex
      yourNumLev = gst%allLevEnd(youridP1) - gst%allLevBeg(youridP1) + 1
      pgd_out(gst%allLevBeg(youridP1):gst%allLevEnd(youridP1), :, :) =  &
           gd_recv(1:yourNumLev, 1:gst%lonPerPE, 1:gst%latPerPE, youridP1)
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(155)

  end subroutine transpose2d_LevtoLon_kij


  subroutine transpose2d_LontoLev(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                          ! gst data structure
    real(8),          intent(in)  :: pgd_in(gst%myLonBeg:gst%myLonEnd, &          ! grid state in
                                            gst%myLatBeg:gst%myLatEnd, gst%nk)
    real(8),          intent(out) :: pgd_out(gst%ni, gst%myLatBeg:gst%myLatEnd, & ! grid state out
                                             gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    real(pre_specTransReal) :: gd_send(gst%lonPerPEmax, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npex)
    real(pre_specTransReal) :: gd_recv(gst%lonPerPEmax, gst%latPerPEmax, &
                                       gst%maxMyLevCount, mmpi_npex)
    integer :: youridP1, jlev, jlev2

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_EW,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(155,'low-level--gst_transpose_LEVtoLON')

    !$OMP PARALLEL DO PRIVATE(youridP1,jlev,jlev2)
    do youridP1 = 1, mmpi_npex
      do jlev=gst%allLevBeg(youridP1),gst%allLevEnd(youridP1)
        jlev2=jlev-gst%allLevBeg(youridP1)+1
        gd_send(:, :, jlev2, youridP1) = 0.0d0
        gd_send(1:gst%lonPerPE, 1:gst%latPerPE, jlev2, youridP1) =  &
             pgd_in(:,:,jlev)
      end do
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npex.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_EW)
    else
      gd_recv(:,:,:,1) = gd_send(:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(youridP1,jlev,jlev2)
    do jlev = gst%myLevBeg, gst%myLevEnd
      jlev2 = jlev - gst%myLevBeg + 1
      do youridP1 = 1, mmpi_npex
        pgd_out(gst%allLonBeg(youridP1):gst%allLonEnd(youridP1), :, jlev) =  &
          gd_recv(1:gst%allLonPerPE(youridP1),1:gst%latPerPE,jlev2,youridP1)
      end do
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(155)

  end subroutine transpose2d_LontoLev

  subroutine transpose2d_LontoLev_kij(gst,pgd_in,pgd_out)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                         ! gst data structure
    real(8),          intent(in)  :: pgd_in(gst%nk, gst%myLonBeg:gst%myLonEnd, & ! grid state in
                                            gst%myLatBeg:gst%myLatEnd)
    real(8),          intent(out) :: pgd_out(gst%maxMyLevCount, gst%ni, &        ! grid state out
                                             gst%myLatBeg:gst%myLatEnd)

    ! Locals:
    real(pre_specTransReal) :: gd_send(gst%maxMyLevCount, gst%lonPerPEmax,&
                                       gst%latPerPEmax, mmpi_npex)
    real(pre_specTransReal) :: gd_recv(gst%maxMyLevCount, gst%lonPerPEmax,&
                                       gst%latPerPEmax, mmpi_npex)
    integer :: youridP1, yourNumLev

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(mmpi_comm_EW,doAlways_opt=.false.)
    call rti_tmg_stop(152)

    call rti_tmg_start(155,'low-level--gst_transpose_LEVtoLON')

    !$OMP PARALLEL DO PRIVATE(youridP1,yourNumLev)
    do youridP1 = 1, mmpi_npex
      yourNumLev = gst%allLevEnd(youridP1) - gst%allLevBeg(youridP1) + 1
      gd_send(:, :, :, youridP1) = 0.0d0
      gd_send(1:yourNumLev, 1:gst%lonPerPE, 1:gst%latPerPE, youridP1) =  &
           pgd_in(gst%allLevBeg(youridP1):gst%allLevEnd(youridP1),:,:)
    end do
    !$OMP END PARALLEL DO

    if(mmpi_npex.gt.1) then
      call mmpi_alltoall(gd_send, gd_recv, communicator_opt = mmpi_comm_EW)
    else
      gd_recv(:,:,:,1) = gd_send(:,:,:,1)
    end if

    !$OMP PARALLEL DO PRIVATE(youridP1)
    do youridP1 = 1, mmpi_npex
      pgd_out(:, gst%allLonBeg(youridP1):gst%allLonEnd(youridP1), :) =  &
        gd_recv(:, 1:gst%allLonPerPE(youridP1), 1:gst%latPerPE, youridP1)
    end do
    !$OMP END PARALLEL DO

    call rti_tmg_stop(155)

  end subroutine transpose2d_LontoLev_kij

!-------------------------------------------------------------------------------
! Subroutines to re-order the u and v wind components for mpi version of spgd
! and spgda
!-------------------------------------------------------------------------------

  subroutine interleaveWinds_sp(gst,psp,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                     ! gst data structure
    integer,          intent(in)    :: nflev                   ! number of levels per 3D variable
    real(8),          intent(inout) :: psp(gst%myNla,2,gst%nk) ! spectral state

    ! Locals:
    real(8) :: tempvalues(2,nflev*2)
    integer :: jk, ila

    !$OMP PARALLEL DO PRIVATE (ILA,JK,TEMPVALUES)
    do ila = 1, gst%myNla
       do jk = 1, nflev
          ! place u in new position in temporary array
          tempvalues(:,(jk*2)-1) = psp(ila,:,jk)
          ! place v in new position in temporary array
          tempvalues(:,jk*2)     = psp(ila,:,jk+nflev)
       end do
       ! move contents of temporary array back to original array
       psp(ila,:,1:2*nflev) = tempvalues(:,1:2*nflev)
    end do
    !$OMP END PARALLEL DO

  end subroutine interleaveWinds_sp


  subroutine unInterleaveWinds_sp(gst,psp,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                     ! gst data structure
    integer,          intent(in)    :: nflev                   ! number of levels per 3D variable
    real(8),          intent(inout) :: psp(gst%myNla,2,gst%nk) ! spectral state

    ! Locals:
    real(8) :: tempvalues(2,nflev*2)
    integer :: jk, ila

    !$OMP PARALLEL DO PRIVATE (ILA,JK,TEMPVALUES)
    do ila = 1, gst%myNla
       do jk = 1, nflev
          ! place u in original position in temporary array
          tempvalues(:,jk)       = psp(ila,:,(jk*2)-1)
          ! place v in original position in temporary array
          tempvalues(:,jk+nflev) = psp(ila,:,jk*2)
       end do
       ! move contents of temporary array back to original array
       psp(ila,:,1:2*nflev) = tempvalues(:,1:2*nflev)
    end do
    !$OMP END PARALLEL DO

  end subroutine unInterleaveWinds_sp


  subroutine interleaveWinds_gd(gst,pgd,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                              ! gst data structure
    integer,          intent(in)    :: nflev                            ! number of levels per 3D variable
    real(8),          intent(inout) :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                           gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    real(8) :: tempvalues(nflev*2)
    integer :: jlat, jk, jlon

    !$OMP PARALLEL DO PRIVATE (JLAT,JLON,JK,TEMPVALUES)
    do jlat = gst%myLatBeg, gst%myLatEnd
       do jlon = gst%myLonBeg, gst%myLonEnd
          do jk = 1, nflev
             ! place u in original position in temporary array
             tempvalues((jk*2)-1) = pgd(jlon,jlat,jk)
             ! place v in original position in temporary array
             tempvalues(jk*2)     = pgd(jlon,jlat,jk+nflev)
          end do
          ! move contents of temporary array back to original array
          pgd(jlon,jlat,1:2*nflev) = tempvalues(1:2*nflev)
       end do
    end do
    !$OMP END PARALLEL DO

  end subroutine interleaveWinds_gd


  subroutine unInterleaveWinds_gd(gst,pgd,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                              ! gst data structure
    integer,          intent(in)    :: nflev                            ! number of levels per 3D variable
    real(8),          intent(inout) :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                           gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    real(8) :: tempvalues(nflev*2)
    integer :: jlat, jk, jlon

    !$OMP PARALLEL DO PRIVATE (JLAT,JLON,JK,TEMPVALUES)
    do jlat = gst%myLatBeg, gst%myLatEnd
       do jlon = gst%myLonBeg, gst%myLonEnd
          do jk = 1, nflev
             ! place u in original position in temporary array
             tempvalues(jk)       = pgd(jlon,jlat,(jk*2)-1)
             ! place v in original position in temporary array
             tempvalues(jk+nflev) = pgd(jlon,jlat,jk*2)
          end do
          ! move contents of temporary array back to original array
          pgd(jlon,jlat,1:2*nflev) = tempvalues(1:2*nflev)
       end do
    end do
    !$OMP END PARALLEL DO

  end subroutine unInterleaveWinds_gd

!-------------------------------------------------------------------------------
! Main spectral transform subroutines
!-------------------------------------------------------------------------------

  subroutine gst_spgd(gst,psp,pgd,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                              ! gst data structure
    integer,          intent(in)    :: nflev                            ! number of levels per 3D variable
    real(8),          intent(inout) :: psp(gst%myNla,2,gst%nk)          ! spectral state
    real(8),          intent(out)   :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                           gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    real(8), allocatable :: psp2(:,:,:),pgd2(:,:,:),pgd3(:,:,:)
    integer :: jlat, jk, jlon

    ! check if this mpi task will deal with winds during Legendre transform
    if(gst%myLevBeg.le.2*nflev) then
      ! ensure that the number of levels on this mpi task is even to allow interleaving of u and v
      ! only necessary when number of levels on an mpi task is less than all wind levels (2nd condition)
      if( (mod(gst%myLevCount,2).ne.0) .and. (gst%myLevCount < 2*nflev) ) then
        write(*,*) 'GST_SPGD: myLevCount = ',gst%myLevCount
        call rti_abort('GST_SPGD: Number of levels on this mpi task must be even!')
      end if
    end if

    allocate(psp2(gst%nla, 2, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd2(2*gst%maxmcount, gst%nj,  gst%myLevBeg:gst%myLevEnd))
    allocate(pgd3(gst%ni, gst%myLatBeg:gst%myLatEnd, gst%myLevBeg:gst%myLevEnd))

    ! 1.0 First reorder wind components to have u and v for same level on same mpi task
    call interleaveWinds_sp(gst,psp,nflev)

    ! 1.1 Transpose data along npex from N to Levels
    call transpose2d_NtoLev(gst,psp,psp2)

    ! 1.2 Inverse Legendre transform
    call rti_tmg_start(150,'low-level--gst_lt')
    call spgdpar(gst,psp2,pgd2,nflev)
    call rti_tmg_stop(150)
    deallocate(psp2)

    ! 1.3 Transpose data along npey from M to Latitudes
    call transpose2d_MtoLat(gst,pgd2,pgd3)
    deallocate(pgd2)

    !$OMP PARALLEL DO PRIVATE (JLAT,JLON,JK)
    ! 2.1 Reset to zero the modes that are not part of the truncation
    do jk = gst%myLevBeg, gst%myLevEnd
      do jlat = gst%myLatBeg, gst%myLatEnd
        do jlon = 2*(gst%ntrunc+1)+1, gst%ni
          pgd3(jlon,jlat,jk) = 0.d0
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    ! 2.2 Apply the FFT
    call rti_tmg_start(151,'low-level--gst_fft')
    call fft3dvar(pgd3,+1)
    call rti_tmg_stop(151)

    ! 2.3 Transpose data along npex from Levels to Longitudes
    call transpose2d_LevtoLon(gst,pgd3,pgd)
    deallocate(pgd3)

    ! 2.4 Now undo reordering of wind components
    call unInterleaveWinds_gd(gst,pgd,nflev)

  end subroutine gst_spgd


  subroutine gst_gdsp(gst,psp,pgd,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                              ! gst data structure
    integer,          intent(in)    :: nflev                            ! number of levels per 3D variable
    real(8),          intent(out)   :: psp(gst%myNla,2,gst%nk)          ! spectral state
    real(8),          intent(inout) :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                           gst%myLatBeg:gst%myLatEnd,gst%nk)

    ! Locals:
    real(8), allocatable :: psp2(:,:,:),pgd2(:,:,:),pgd3(:,:,:)

    ! check if this mpi task will deal with winds during Legendre transform
    if(gst%myLevBeg.le.2*nflev) then
      ! ensure that the number of levels on this mpi task is even to allow interleaving of u and v
      ! only necessary when number of levels on an mpi task is less than all wind levels (2nd condition)
      if( (mod(gst%myLevCount,2).ne.0) .and. (gst%myLevCount < 2*nflev) ) then
        write(*,*) 'GST_GDSP: myLevCount = ',gst%myLevCount
        call rti_abort('GST_GDSP: Number of levels on this mpi task must be even!')
      end if
    end if

    allocate(psp2(gst%nla, 2, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd2(2*gst%maxmcount, gst%nj, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd3(gst%ni, gst%myLatBeg:gst%myLatEnd, gst%myLevBeg:gst%myLevEnd))

    ! 1.0 First reorder wind components to have u and v for same level on same mpi task
    call interleaveWinds_gd(gst,pgd,nflev)

    ! Transpose data along npex from Longitudes to Levels
    call transpose2d_LontoLev(gst,pgd,pgd3)

    ! 1. Fourier transform all fields for all latitudes
    call rti_tmg_start(151,'low-level--gst_fft')
    call fft3dvar(pgd3,-1)
    call rti_tmg_stop(151)

    ! Transpose data along npey from Latitudes to M
    call transpose2d_LattoM(gst,pgd3,pgd2)
    deallocate(pgd3)

    ! 2. Direct Legendre transform including wind transformations
    call rti_tmg_start(150,'low-level--gst_lt')
    call gdsppar(gst,psp2,pgd2,nflev)
    call rti_tmg_stop(150)
    deallocate(pgd2)

    ! Transpose data along npex from Levels to N
    call transpose2d_LevtoN(gst,psp2,psp)
    deallocate(psp2)

    ! 2.4 Now undo reordering of wind components
    call unInterleaveWinds_sp(gst,psp,nflev)

  end subroutine gst_gdsp


  subroutine spgdpar(gst,psp,pgd2,nflev)
    !
    !:Purpose: Inverse spectral transform(PARALLEL LOOP)
    !
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                      ! gst data structure
    integer,          intent(in)  :: nflev                                    ! number of levels per 3D variable
    real(8),          intent(in)  :: psp(gst%nla,2,gst%myLevBeg:gst%myLevEnd) ! spectral state
    real(8),          intent(out) :: pgd2(2*gst%maxmcount,gst%nj, &           ! grid state
                                          gst%myLevBeg:gst%myLevEnd)

    ! Locals
    integer :: jj, jj2, jm, jn, ilonr, iloni, jk, jk2, ila, inm
    real(8) :: zjm, factor
    real(8) :: dlalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dldalp(0:gst%ntrunc,gst%njlath)
    real(8) :: zfms(gst%njlath+1,2,gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfma(gst%njlath+1,2,gst%myLevBeg:gst%myLevEnd)
    real(8) :: dlsp(0:gst%ntrunc,2,gst%myLevBeg:gst%myLevEnd)

    ! Inverse Legendre transform

    !$OMP PARALLEL DO PRIVATE(DLALP,DLDALP,DLSP,ZFMS,ZFMA, &
    !$OMP INM,ILA,JM,JN,JK,JK2,JJ,JJ2,ZJM,ILONR,ILONI,FACTOR)
    do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip

       ilonr = 2*gst%mymIndex(jm)-1
       iloni = 2*gst%mymIndex(jm)
       zjm = real(jm,8)

       ! 2.1 Copy global spectral state into local spectral state
       do jk = gst%myLevBeg, gst%myLevEnd
          do jn = jm, gst%ntrunc
             ila = gst%nind(jm) + jn - jm
             inm = jn - jm
             if(jk > 2*nflev) then
                ! Scalar fields
                dlsp(inm,1,jk) = psp(ila,1,jk)
                dlsp(inm,2,jk) = psp(ila,2,jk)
             else
                ! Vector fields
                dlsp(inm,1,jk) = psp(ila,1,jk)*gst%r1snp1(ila)
                dlsp(inm,2,jk) = psp(ila,2,jk)*gst%r1snp1(ila)
             end if
          end do
       end do

       ! 2.2  Get Legendre polynomial (and its derivative) for all latitudes
       !      but for the chosen value of "m" from the global array
       call getalp (gst,dlalp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc,jm)

       ! 2.3  Perform the inverse Legendre transform for all fields
       call leginv2d(gst,jm,zfms,zfma,dlsp,dlalp,gst%njlath,gst%ntrunc,gst%ntrunc)

       ! 2.4 Passage to Fourier space

       ! Scalar fields
       do jk = gst%myLevBeg, gst%myLevEnd
          if(jk > 2*nflev) then
             do jj = 1, gst%nj
                jj2 = gst%nj - jj + 1
                if(jj.le.gst%njlath) then
                   pgd2(ilonr,jj2,jk) = zfms(jj,1,jk) + zfma(jj,1,jk)
                   pgd2(iloni,jj2,jk) = zfms(jj,2,jk) + zfma(jj,2,jk)
                else
                   pgd2(ilonr,jj2,jk) = zfms(jj2,1,jk) - zfma(jj2,1,jk)
                   pgd2(iloni,jj2,jk) = zfms(jj2,2,jk) - zfma(jj2,2,jk)
                end if
             end do
          end if
       end do

       ! Vector fields: Note that u and v are interleaved in mode 5!
       do jk = gst%myLevBeg, gst%myLevEnd, 2
          if(jk <= 2*nflev) then
             jk2 = jk + 1  ! jk is u, jk2 is v
             do jj = 1, gst%nj
                jj2 = gst%nj - jj + 1
                if(jj.le.gst%njlath) then
                   pgd2(ilonr,jj2,jk ) = -zjm*(zfms(jj,2,jk2) + zfma(jj,2,jk2))
                   pgd2(iloni,jj2,jk ) =  zjm*(zfms(jj,1,jk2) + zfma(jj,1,jk2))
                   pgd2(ilonr,jj2,jk2) = -zjm*(zfms(jj,2,jk)  + zfma(jj,2,jk))
                   pgd2(iloni,jj2,jk2) =  zjm*(zfms(jj,1,jk)  + zfma(jj,1,jk))
                else
                   pgd2(ilonr,jj2,jk)  = -zjm*(zfms(jj2,2,jk2) - zfma(jj2,2,jk2))
                   pgd2(iloni,jj2,jk)  =  zjm*(zfms(jj2,1,jk2) - zfma(jj2,1,jk2))
                   pgd2(ilonr,jj2,jk2) = -zjm*(zfms(jj2,2,jk)  - zfma(jj2,2,jk))
                   pgd2(iloni,jj2,jk2) =  zjm*(zfms(jj2,1,jk)  - zfma(jj2,1,jk))
                end if
             end do
          end if
       end do

       ! 2.5 Completion of the computation of the winds in Fourier space
       call leginv2d(gst,jm,zfma,zfms,dlsp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc)

       do jk = gst%myLevBeg, gst%myLevEnd, 2
          if(jk <= 2*nflev) then ! only for winds
             jk2 = jk + 1
             do jj = 1, gst%nj
                jj2 = gst%nj - jj + 1
                factor = ec_ra / cos(gst%rlati(jj))
                if(jj.ne.jj2) then
                   ! For latitudes not exactly at equator
                   if(jj.le.gst%njlath) then
                      ! northern latitudes
                      ! u component
                      pgd2(ilonr,jj2,jk)  = factor * ( pgd2(ilonr,jj2,jk)  - (zfms(jj,1,jk)  + zfma(jj,1,jk)) )
                      pgd2(iloni,jj2,jk)  = factor * ( pgd2(iloni,jj2,jk)  - (zfms(jj,2,jk)  + zfma(jj,2,jk)) )
                      ! v component
                      pgd2(ilonr,jj2,jk2) = factor * ( pgd2(ilonr,jj2,jk2) + (zfms(jj,1,jk2) + zfma(jj,1,jk2)) )
                      pgd2(iloni,jj2,jk2) = factor * ( pgd2(iloni,jj2,jk2) + (zfms(jj,2,jk2) + zfma(jj,2,jk2)) )
                   else
                      ! southern latitudes
                      ! u component
                      pgd2(ilonr,jj2,jk ) = factor * ( pgd2(ilonr,jj2,jk ) -(zfms(jj2,1,jk ) - zfma(jj2,1,jk )) )
                      pgd2(iloni,jj2,jk ) = factor * ( pgd2(iloni,jj2,jk ) -(zfms(jj2,2,jk ) - zfma(jj2,2,jk )) )
                      ! v component
                      pgd2(ilonr,jj2,jk2) = factor * ( pgd2(ilonr,jj2,jk2) +(zfms(jj2,1,jk2) - zfma(jj2,1,jk2)) )
                      pgd2(iloni,jj2,jk2) = factor * ( pgd2(iloni,jj2,jk2) +(zfms(jj2,2,jk2) - zfma(jj2,2,jk2)) )
                   end if
                else
                   ! Special case for the equator (jj.eq.jj2)
                   write(*,*) 'SPGDPAR: special case of jj.eq.jj2!!!'
                   ! u component
                   pgd2(ilonr,jj2,jk ) = factor * ( pgd2(ilonr,jj2,jk ) -(zfms(jj,1,jk ) + zfma(jj,1,jk )) )
                   pgd2(iloni,jj2,jk ) = factor * ( pgd2(iloni,jj2,jk ) -(zfms(jj,2,jk ) + zfma(jj,2,jk )) )
                   ! v component
                   pgd2(ilonr,jj2,jk2) = factor * ( pgd2(ilonr,jj2,jk2) +(zfms(jj,1,jk2) + zfma(jj,1,jk2)) )
                   pgd2(iloni,jj2,jk2) = factor * ( pgd2(iloni,jj2,jk2) +(zfms(jj,2,jk2) + zfma(jj,2,jk2)) )
                end if
             end do ! jj
          end if
       end do ! jk
    end do  ! end loop on m
    !$OMP END PARALLEL DO

  end subroutine spgdpar


  subroutine gdsppar(gst,psp,pgd2,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                      ! gst data structure
    integer,          intent(in)  :: nflev                                    ! number of levels per 3D variable
    real(8),          intent(out) :: psp(gst%nla,2,gst%myLevBeg:gst%myLevEnd) ! spectral state
    real(8),          intent(in)  :: pgd2(2*gst%maxmcount,gst%nj, &           ! grid state
                                          gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    integer :: jj, jj2, jk, jk2, ilonr, iloni, jm ,ila, inm, jn
    real(8) :: zjm, dlrwt(gst%nj), dlrwocs(gst%nj)
    real(8) :: dlalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dldalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dlsp(0:gst%ntrunc,2, &
                    gst%myLevBeg:gst%myLevEnd)
    real(8) :: dlsp2(0:gst%ntrunc,2, &
                     gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfms(gst%njlath+1,2, &
                    gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfma(gst%njlath+1,2, &
                    gst%myLevBeg:gst%myLevEnd)

    ! 1. Adjustment needed when an odd number of latitudes is considered
    dlrwt(:)   = gst%rwt(:)
    !dlrwocs(:) = gst%rwocs(:)
    do jj = 1, gst%nj
      dlrwocs(jj) = gst%rwt(jj)/(ec_ra*cos(gst%rlati(jj)))
    end do
    if (mod(gst%nj,2).ne.0) then
       dlrwt(gst%njlath)   = dlrwt(gst%njlath)/2.d0
       dlrwocs(gst%njlath) = dlrwocs(gst%njlath)/2.d0
    end if

    !$OMP PARALLEL DO PRIVATE(DLALP,DLDALP,DLSP,DLSP2,ZFMS,ZFMA, &
    !$OMP INM,ILA,JM,JN,JK,JK2,JJ,JJ2,ZJM,ILONR,ILONI)
    do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip

       ilonr = 2*gst%mymIndex(jm)-1
       iloni = 2*gst%mymIndex(jm)
       zjm   = real(jm,8)

       ! 2.1 Fetch the Legendre functions and their derivatives for this choice of "m"
       call getalp(gst,dlalp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc,jm)

       do jk = gst%myLevBeg, gst%myLevEnd
          do jj = 1, gst%njlath
             zfms(jj,1,jk) = 0.0d0
             zfms(jj,2,jk) = 0.0d0
             zfma(jj,1,jk) = 0.0d0
             zfma(jj,2,jk) = 0.0d0
          end do
       end do

       ! 2.2  Build the symmetric and anti-symmetric Fourier coefficients including
       !      the appropriate quadrature weights (see scientific notes)
       do jj = 1, gst%njlath
          jj2 = gst%nj - jj + 1

          ! 2.2.1  Coefficients for scalar fields
          do jk = gst%myLevBeg, gst%myLevEnd
             if(jk .gt. 2*nflev) then
                ! symmetric coefficients
                zfms(jj,1,jk) = dlrwt(jj)*(pgd2(ilonr,jj2,jk) + pgd2(ilonr,jj,jk))
                zfms(jj,2,jk) = dlrwt(jj)*(pgd2(iloni,jj2,jk) + pgd2(iloni,jj,jk))
                ! antisymmetric coefficients
                zfma(jj,1,jk) = dlrwt(jj)*(pgd2(ilonr,jj2,jk) - pgd2(ilonr,jj,jk))
                zfma(jj,2,jk) = dlrwt(jj)*(pgd2(iloni,jj2,jk) - pgd2(iloni,jj,jk))
             end if
          end do

          ! 2.2.2 Coefficients associated with the wind fields
          do jk = gst%myLevBeg, gst%myLevEnd, 2
             if(jk .le. 2*nflev) then
                jk2 = jk + 1  ! jk is u, jk2 is v
                ! vorticity: symmetric coefficients
                zfms(jj,1,jk) = -zjm*dlrwocs(jj)*(pgd2(iloni,jj2,jk2) + pgd2(iloni,jj,jk2))
                zfms(jj,2,jk) =  zjm*dlrwocs(jj)*(pgd2(ilonr,jj2,jk2) + pgd2(ilonr,jj,jk2))
                ! vorticity: antisymmetric coefficients
                zfma(jj,1,jk) = -zjm*dlrwocs(jj)*(pgd2(iloni,jj2,jk2) - pgd2(iloni,jj,jk2))
                zfma(jj,2,jk) =  zjm*dlrwocs(jj)*(pgd2(ilonr,jj2,jk2) - pgd2(ilonr,jj,jk2))
                ! divergence: symmetric coefficients
                zfms(jj,1,jk2) = -zjm*dlrwocs(jj)*(pgd2(iloni,jj2,jk) + pgd2(iloni,jj,jk))
                zfms(jj,2,jk2) =  zjm*dlrwocs(jj)*(pgd2(ilonr,jj2,jk) + pgd2(ilonr,jj,jk))
                ! divergence: antisymmetric coefficients
                zfma(jj,1,jk2) = -zjm*dlrwocs(jj)*(pgd2(iloni,jj2,jk) - pgd2(iloni,jj,jk))
                zfma(jj,2,jk2) =  zjm*dlrwocs(jj)*(pgd2(ilonr,jj2,jk) - pgd2(ilonr,jj,jk))
             end if
          end do
       end do

       ! 2.3 First one with ALP for all scalar fields and for half the terms
       !     required to define the divergence and vorticity
       call legdir2d(gst,jm,zfms,zfma,dlsp,dlalp,gst%njlath,gst%ntrunc,gst%ntrunc)

       ! 2.4  Second transform with DALP to complete the construction of the
       !      vorticity and divergence fields
       do jj = 1, gst%njlath
          jj2 = gst%nj - jj + 1
          do jk = gst%myLevBeg, gst%myLevEnd, 2
             if(jk <= 2*nflev) then ! only for winds
                jk2 = jk + 1

                ! symmetric coefficients for zonal wind
                zfms(jj,1,jk) = dlrwocs(jj)*(pgd2(ilonr,jj2,jk) + pgd2(ilonr,jj,jk))
                zfms(jj,2,jk) = dlrwocs(jj)*(pgd2(iloni,jj2,jk) + pgd2(iloni,jj,jk))
                ! antisymmetric coefficients for zonal wind
                zfma(jj,1,jk) = dlrwocs(jj)*(pgd2(ilonr,jj2,jk) - pgd2(ilonr,jj,jk))
                zfma(jj,2,jk) = dlrwocs(jj)*(pgd2(iloni,jj2,jk) - pgd2(iloni,jj,jk))

                ! symmetric coefficients for zonal wind
                zfms(jj,1,jk2) = -dlrwocs(jj)*(pgd2(ilonr,jj2,jk2) + pgd2(ilonr,jj,jk2))
                zfms(jj,2,jk2) = -dlrwocs(jj)*(pgd2(iloni,jj2,jk2) + pgd2(iloni,jj,jk2))
                ! antisymmetric coefficients for zonal wind
                zfma(jj,1,jk2) = -dlrwocs(jj)*(pgd2(ilonr,jj2,jk2) - pgd2(ilonr,jj,jk2))
                zfma(jj,2,jk2) = -dlrwocs(jj)*(pgd2(iloni,jj2,jk2) - pgd2(iloni,jj,jk2))

             end if
          end do
       end do

       call legdir2d(gst,jm,zfma,zfms,dlsp2,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc)

       ! 2.5  Transfer the result in the global state
       do jn = jm, gst%ntrunc
          ila = gst%nind(jm) + jn - jm
          inm = jn - jm
          do jk = gst%myLevBeg, gst%myLevEnd
             if(jk <= 2*nflev) then ! for winds
                psp(ila,1,jk) = dlsp(inm,1,jk) + dlsp2(inm,1,jk)
                psp(ila,2,jk) = dlsp(inm,2,jk) + dlsp2(inm,2,jk)
             else ! for scalar fields
                psp(ila,1,jk) = dlsp(inm,1,jk)
                psp(ila,2,jk) = dlsp(inm,2,jk)
             end if
          end do
       end do

    end do ! jm
    !$OMP END PARALLEL DO
  end subroutine gdsppar


  subroutine gst_spgda(gst,psp,pgd,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                              ! gst data structure
    integer,          intent(in)    :: nflev                            ! number of levels per 3D variable
    real(8),          intent(inout) :: psp(gst%myNla,2,gst%nk)          ! spectral state
    real(8),          intent(inout) :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                           gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    real(8), allocatable :: psp2(:,:,:),pgd2(:,:,:),pgd3(:,:,:)

    ! check if this mpi task will deal with winds during Legendre transform
    if(gst%myLevBeg.le.2*nflev) then
      ! ensure that the number of levels on this mpi task is even to allow interleaving of u and v
      ! only necessary when number of levels on an mpi task is less than all wind levels (2nd condition)
      if( (mod(gst%myLevCount,2).ne.0) .and. (gst%myLevCount < 2*nflev) ) then
        write(*,*) 'GST_SPGDA: myLevCount = ',gst%myLevCount
        call rti_abort('GST_SPGDA: Number of levels on this mpi task must be even!')
      end if
    end if

    allocate(psp2(gst%nla, 2, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd2(2*gst%maxmcount, gst%nj,  gst%myLevBeg:gst%myLevEnd))
    allocate(pgd3(gst%ni, gst%myLatBeg:gst%myLatEnd, gst%myLevBeg:gst%myLevEnd))

    call adjnorm(gst,pgd)

    ! First reorder wind components to have u and v for same level on same mpi task
    call interleaveWinds_gd(gst,pgd,nflev)

    ! Transpose data along npex from Longitudes to Levels
    call transpose2d_LontoLev(gst,pgd,pgd3)

    ! Fourier transform all fields for all latitudes
    call rti_tmg_start(151,'low-level--gst_fft')
    call fft3dvar(pgd3,-1)
    call rti_tmg_stop(151)

    ! Transpose data along npey from Latitudes to M
    call transpose2d_LattoM(gst,pgd3,pgd2)
    deallocate(pgd3)

    ! Direct Legendre transform including wind transformations
    call rti_tmg_start(150,'low-level--gst_lt')
    call spgdapar(gst,psp2,pgd2,nflev)
    call rti_tmg_stop(150)
    deallocate(pgd2)

    ! Transpose data along npex from Levels to N
    call transpose2d_LevtoN(gst,psp2,psp)
    deallocate(psp2)

    ! Now undo reordering of wind components
    call unInterleaveWinds_sp(gst,psp,nflev)

  end subroutine gst_spgda


  subroutine spgdapar(gst,psp,pgd2,nflev)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                      ! gst data structure
    integer,          intent(in)  :: nflev                                    ! number levels per 3D variable
    real(8),          intent(out) :: psp(gst%nla,2,gst%myLevBeg:gst%myLevEnd) ! spectral state
    real(8),          intent(in)  :: pgd2(2*gst%maxmCount,gst%nj, &           ! grid state
                                          gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    integer :: jj, jj2, jk, jk2, ilonr, iloni, jm ,ila, inm, jn
    real(8) :: zjm,factor,dlrwt(gst%nj)
    real(8) :: dlalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dldalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dlsp(0:gst%ntrunc,2, &
                    gst%myLevBeg:gst%myLevEnd)
    real(8) :: dlsp2(0:gst%ntrunc,2, &
                     gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfms(gst%njlath+1,2, &
                    gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfma(gst%njlath+1,2, &
                    gst%myLevBeg:gst%myLevEnd)

    !    1. Set up according to the desired grid
    !       ---------------------
    dlrwt(:) = gst%rwt(:)
    if (mod(gst%nj,2).ne.0) then
       dlrwt(gst%njlath) = dlrwt(gst%njlath)/2.d0
    end if

    ! 2. Fourier transform all fields for all latitudes
    !$OMP PARALLEL DO PRIVATE(DLALP,DLDALP,DLSP,DLSP2,ZFMS,ZFMA, &
    !$OMP INM,ILA,JM,JN,JK,JK2,JJ,JJ2,ZJM,ILONR,ILONI,FACTOR)
    do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip

          ilonr = 2*gst%mymIndex(jm)-1
          iloni = 2*gst%mymIndex(jm)
          zjm   = real(jm,8)

          ! 2.1 Fetch the Legendre functions and their derivatives for this choice of "m"
          call getalp(gst,dlalp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc,jm)

          ! 2.2  Build the symmetric and anti-symmetric Fourier coefficients including
          !      the appropriate quadrature weights (see scientific notes)
          do jk = gst%myLevBeg, gst%myLevEnd
             do jj = 1, gst%njlath
                zfms(jj,1,jk) = 0.0d0
                zfms(jj,2,jk) = 0.0d0
                zfma(jj,1,jk) = 0.0d0
                zfma(jj,2,jk) = 0.0d0
             end do
          end do

          ! 2.2.1 Coefficients associated with the scalar fields
          do jk = gst%myLevBeg, gst%myLevEnd
             if(jk .gt. 2*nflev) then
                do jj = 1, gst%nj
                   jj2 = gst%nj-jj+1
                   if(jj.le.gst%njlath) then
                      ! Northern hemisphere
                      zfms(jj,1,jk) = pgd2(ilonr,jj2,jk)
                      zfms(jj,2,jk) = pgd2(iloni,jj2,jk)
                      zfma(jj,1,jk) = pgd2(ilonr,jj2,jk)
                      zfma(jj,2,jk) = pgd2(iloni,jj2,jk)
                   else
                      ! Southern hemisphere
                      zfms(jj2,1,jk) = zfms(jj2,1,jk) + pgd2(ilonr,jj2,jk)
                      zfms(jj2,2,jk) = zfms(jj2,2,jk) + pgd2(iloni,jj2,jk)
                      zfma(jj2,1,jk) = zfma(jj2,1,jk) - pgd2(ilonr,jj2,jk)
                      zfma(jj2,2,jk) = zfma(jj2,2,jk) - pgd2(iloni,jj2,jk)
                   end if
                end do
             end if
          end do

          ! 2.2.2 Coefficients associated with the wind fields
          do jk = gst%myLevBeg, gst%myLevEnd, 2
             if(jk .le. 2*nflev) then
                jk2 = jk + 1
                do jj = 1, gst%nj
                   jj2 = gst%nj-jj+1
                   if(jj.le.gst%njlath) then
                      ! Northern hemisphere
                      ! vorticity: symmetric coefficients
                      zfms(jj,1,jk ) = -pgd2(iloni,jj2,jk2)
                      zfms(jj,2,jk ) =  pgd2(ilonr,jj2,jk2)
                      ! vorticity: antisymmetric coefficients
                      zfma(jj,1,jk ) = -pgd2(iloni,jj2,jk2)
                      zfma(jj,2,jk ) =  pgd2(ilonr,jj2,jk2)
                      ! divergence: symmetric coefficients
                      zfms(jj,1,jk2) = -pgd2(iloni,jj2,jk )
                      zfms(jj,2,jk2) =  pgd2(ilonr,jj2,jk )
                      ! divergence: antisymmetric coefficients
                      zfma(jj,1,jk2) = -pgd2(iloni,jj2,jk )
                      zfma(jj,2,jk2) =  pgd2(ilonr,jj2,jk )
                   else
                      ! Southern hemisphere
                      ! vorticity: symmetric coefficients
                      zfms(jj2,1,jk ) = zfms(jj2,1,jk ) - pgd2(iloni,jj2,jk2)
                      zfms(jj2,2,jk ) = zfms(jj2,2,jk ) + pgd2(ilonr,jj2,jk2)
                      ! vorticity: antisymmetric coefficients
                      zfma(jj2,1,jk ) = zfma(jj2,1,jk ) + pgd2(iloni,jj2,jk2)
                      zfma(jj2,2,jk ) = zfma(jj2,2,jk ) - pgd2(ilonr,jj2,jk2)
                      ! divergence: symmetric coefficients
                      zfms(jj2,1,jk2) = zfms(jj2,1,jk2) - pgd2(iloni,jj2,jk )
                      zfms(jj2,2,jk2) = zfms(jj2,2,jk2) + pgd2(ilonr,jj2,jk )
                      ! divergence: antisymmetric coefficients
                      zfma(jj2,1,jk2) = zfma(jj2,1,jk2) + pgd2(iloni,jj2,jk )
                      zfma(jj2,2,jk2) = zfma(jj2,2,jk2) - pgd2(ilonr,jj2,jk )
                   end if
                end do ! jj
             end if
          end do ! jk

          do jk = gst%myLevBeg, gst%myLevEnd
             do jj = 1, gst%njlath
                zfms(jj,1,jk) = dlrwt(jj)*zfms(jj,1,jk)
                zfms(jj,2,jk) = dlrwt(jj)*zfms(jj,2,jk)
                zfma(jj,1,jk) = dlrwt(jj)*zfma(jj,1,jk)
                zfma(jj,2,jk) = dlrwt(jj)*zfma(jj,2,jk)
             end do
             if(jk .le. 2*nflev) then
                do jj = 1, gst%njlath
                   factor = ec_ra / cos(gst%rlati(jj))
                   zfms(jj,1,jk) = factor*zjm*zfms(jj,1,jk)
                   zfms(jj,2,jk) = factor*zjm*zfms(jj,2,jk)
                   zfma(jj,1,jk) = factor*zjm*zfma(jj,1,jk)
                   zfma(jj,2,jk) = factor*zjm*zfma(jj,2,jk)
                end do
             end if
          end do ! jk

          ! 2.3 First one with ALP for all scalar fields and for half the terms
          !     required to define the divergence and vorticity
          call legdir2d(gst,jm,zfms,zfma,dlsp,dlalp,gst%njlath,gst%ntrunc,gst%ntrunc)

          ! 2.4  Second transform with DALP to complete the construction of the
          !      vorticity and divergence fields
          do jk = gst%myLevBeg, gst%myLevEnd
             if(jk .le. 2*nflev) then
                do jj = 1, gst%njlath
                   zfms(jj,1,jk) = 0.0d0
                   zfms(jj,2,jk) = 0.0d0
                   zfma(jj,1,jk) = 0.0d0
                   zfma(jj,2,jk) = 0.0d0
                end do
             end if
          end do

          do jk = gst%myLevBeg, gst%myLevEnd, 2
             if(jk .le. 2*nflev) then
                jk2 = jk + 1
                do jj = 1, gst%nj
                   jj2 = gst%nj-jj+1
                   if(jj.le.gst%njlath) then
                      ! Northern hemisphere
                      ! symmetric coefficients for zonal wind
                      zfms(jj,1,jk ) =  pgd2(ilonr,jj2,jk )
                      zfms(jj,2,jk ) =  pgd2(iloni,jj2,jk )
                      ! antisymmetric coefficients for zonal wind
                      zfma(jj,1,jk ) =  pgd2(ilonr,jj2,jk )
                      zfma(jj,2,jk ) =  pgd2(iloni,jj2,jk )
                      ! symmetric coefficients for meridional wind
                      zfms(jj,1,jk2) = -pgd2(ilonr,jj2,jk2)
                      zfms(jj,2,jk2) = -pgd2(iloni,jj2,jk2)
                      ! antisymmetric coefficients for meridional wind
                      zfma(jj,1,jk2) = -pgd2(ilonr,jj2,jk2)
                      zfma(jj,2,jk2) = -pgd2(iloni,jj2,jk2)
                   else
                      ! Southern hemisphere
                      ! symmetric coefficients for zonal wind
                      zfms(jj2,1,jk ) = zfms(jj2,1,jk ) + pgd2(ilonr,jj2,jk )
                      zfms(jj2,2,jk ) = zfms(jj2,2,jk ) + pgd2(iloni,jj2,jk )
                      ! antisymmetric coefficients for zonal wind
                      zfma(jj2,1,jk ) = zfma(jj2,1,jk ) - pgd2(ilonr,jj2,jk )
                      zfma(jj2,2,jk ) = zfma(jj2,2,jk ) - pgd2(iloni,jj2,jk )
                      ! symmetric coefficients for meridional wind
                      zfms(jj2,1,jk2) = zfms(jj2,1,jk2) - pgd2(ilonr,jj2,jk2)
                      zfms(jj2,2,jk2) = zfms(jj2,2,jk2) - pgd2(iloni,jj2,jk2)
                      ! antisymmetric coefficients for meridional wind
                      zfma(jj2,1,jk2) = zfma(jj2,1,jk2) + pgd2(ilonr,jj2,jk2)
                      zfma(jj2,2,jk2) = zfma(jj2,2,jk2) + pgd2(iloni,jj2,jk2)
                   end if
                end do
             end if
          end do

          do jk = gst%myLevBeg, gst%myLevEnd
             if(jk .le. 2*nflev) then
                do jj = 1, gst%njlath
                   factor = ec_ra / cos(gst%rlati(jj))
                   zfms(jj,1,jk) = factor*dlrwt(jj)*zfms(jj,1,jk)
                   zfms(jj,2,jk) = factor*dlrwt(jj)*zfms(jj,2,jk)
                   zfma(jj,1,jk) = factor*dlrwt(jj)*zfma(jj,1,jk)
                   zfma(jj,2,jk) = factor*dlrwt(jj)*zfma(jj,2,jk)
                end do
             end if
          end do

          call legdir2d(gst,jm,zfma,zfms,dlsp2,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc)

          ! 2.5  Transfer the result in the global state
          do jk = gst%myLevBeg, gst%myLevEnd
             do jn = jm, gst%ntrunc
                ila = gst%nind(jm) + jn - jm
                inm = jn - jm
                if(jk .le. 2*nflev) then
                   psp(ila,1,jk) = -gst%r1snp1(ila)*(dlsp(inm,1,jk) + dlsp2(inm,1,jk))
                   psp(ila,2,jk) = -gst%r1snp1(ila)*(dlsp(inm,2,jk) + dlsp2(inm,2,jk))
                else
                   psp(ila,1,jk) = dlsp(inm,1,jk)
                   psp(ila,2,jk) = dlsp(inm,2,jk)
                end if
             end do
          end do

    ! End of loop on zonal wavenumbers
    end do
    !$OMP END PARALLEL DO

  end subroutine spgdapar


  subroutine gst_speree(gst,psp,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                              ! gst data structure
    real(8),          intent(in)  :: psp(gst%myNla, 2, gst%nk)        ! spectral state
    real(8),          intent(out) :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                         gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    real(8), allocatable :: psp2(:,:,:),pgd2(:,:,:),pgd3(:,:,:)
    integer :: jlat, jk, jlon

    allocate(psp2(gst%nla, 2, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd2(2*gst%maxmcount, gst%nj, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd3(gst%ni, gst%myLatBeg:gst%myLatEnd, gst%myLevBeg:gst%myLevEnd))

    ! 1.0 Transpose data along npex from N to Levels
    call transpose2d_NtoLev(gst,psp,psp2)

    ! 1.1 Inverse Legendre transform (lon -> m)
    call rti_tmg_start(150,'low-level--gst_lt')
    call spereepar(gst,psp2,pgd2)
    call rti_tmg_stop(150)
    deallocate(psp2)

    ! 1.2 Transpose data along npey from M to Latitudes
    call transpose2d_MtoLat(gst,pgd2,pgd3)
    deallocate(pgd2)

    ! 2.1 Reset to zero the modes that are not part of the truncation
    !$OMP PARALLEL DO PRIVATE (JLAT,JLON,JK)
    do jk = gst%myLevBeg, gst%myLevEnd
      do jlat = gst%myLatBeg, gst%myLatEnd
        do jlon = 2*(gst%ntrunc+1)+1, gst%ni
          pgd3(jlon,jlat,jk) = 0.d0
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    ! 2.2 Apply the inverse FFT
    call rti_tmg_start(151,'low-level--gst_fft')
    call fft3dvar(pgd3,+1)
    call rti_tmg_stop(151)

    ! 2.3 Transpose data along npex from Levels to Longitudes
    call transpose2d_LevtoLon(gst,pgd3,pgd)
    deallocate(pgd3)

  end subroutine gst_speree


  subroutine gst_speree_kij(gst,psp,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                      ! gst data structure
    real(8),          intent(in)  :: psp(gst%myNla, 2, gst%nk)                ! spectral state
    real(8),          intent(out) :: pgd(gst%nk, gst%myLonBeg:gst%myLonEnd, & ! grid state
                                         gst%myLatBeg:gst%myLatEnd)

    ! Locals:
    real(8), allocatable :: psp2(:,:,:),pgd2(:,:,:),pgd3(:,:,:)
    integer :: jlat, jk, jlon

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(doAlways_opt=.false.)
    call rti_tmg_stop(152)

    allocate(psp2(gst%nla, 2, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd2(gst%maxMyLevCount, 2*gst%maxmcount, gst%nj))
    allocate(pgd3(gst%maxMyLevCount, gst%ni, gst%myLatBeg:gst%myLatEnd))

    pgd2( (gst%myLevCount+1):gst%maxMyLevCount, :, :) = 0.0d0

    ! 1.0 Transpose data along npex from N to Levels
    call transpose2d_NtoLev(gst,psp,psp2)

    ! 1.1 Inverse Legendre transform (lon -> m)
    call rti_tmg_start(150,'low-level--gst_lt')
    call spereepar_kij(gst,psp2,pgd2)
    call rti_tmg_stop(150)
    deallocate(psp2)

    ! 1.2 Transpose data along npey from M to Latitudes
    call transpose2d_MtoLat_kij(gst,pgd2,pgd3)
    deallocate(pgd2)

    ! 2.1 Reset to zero the modes that are not part of the truncation
    !$OMP PARALLEL DO PRIVATE (JLAT,JLON,JK)
    do jlat = gst%myLatBeg, gst%myLatEnd
      do jlon = 2*(gst%ntrunc+1)+1, gst%ni
        do jk = 1, gst%maxMyLevCount
          pgd3(jk,jlon,jlat) = 0.d0
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    ! 2.2 Apply the inverse FFT
    call rti_tmg_start(151,'low-level--gst_fft')
    call fft3dvar_kij(pgd3,+1)
    call rti_tmg_stop(151)

    ! 2.3 Transpose data along npex from Levels to Longitudes
    call transpose2d_LevtoLon_kij(gst,pgd3,pgd)
    deallocate(pgd3)

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(doAlways_opt=.false.)
    call rti_tmg_stop(152)

  end subroutine gst_speree_kij

  subroutine gst_speree_ad(gst,psp,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                              ! gst data structure
    real(8),          intent(out)   :: psp(gst%myNla, 2, gst%nk)        ! spectral state
    real(8),          intent(inout) :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                           gst%myLatBeg:gst%myLatEnd, gst%nk)

    call adjnorm(gst,pgd)

    call gst_reespe(gst,psp,pgd)

  end subroutine gst_speree_ad


  subroutine gst_reespe(gst,psp,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                              ! gst data structure
    real(8),          intent(out) :: psp(gst%myNla, 2, gst%nk)        ! spectral state
    real(8),          intent(in)  :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                         gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    real(8), allocatable :: psp2(:,:,:),pgd2(:,:,:),pgd3(:,:,:)

    allocate(psp2(gst%nla, 2, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd2(2*gst%maxmcount, gst%nj, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd3(gst%ni, gst%myLatBeg:gst%myLatEnd, gst%myLevBeg:gst%myLevEnd))

    ! Transpose data along npex from Longitudes to Levels
    call transpose2d_LontoLev(gst,pgd,pgd3)

    ! 1. Apply the FFT
    call rti_tmg_start(151,'low-level--gst_fft')
    call fft3dvar(pgd3,-1)
    call rti_tmg_stop(151)

    ! Transpose data along npey from Latitudes to M
    call transpose2d_LattoM(gst,pgd3,pgd2)
    deallocate(pgd3)

    ! 2. Direct Legendre transform
    call rti_tmg_start(150,'low-level--gst_lt')
    call reespepar(gst,pgd2,psp2)
    call rti_tmg_stop(150)
    deallocate(pgd2)

    ! Transpose data along npex from Levels to N
    call transpose2d_LevtoN(gst,psp2,psp)
    deallocate(psp2)

  end subroutine gst_reespe


  subroutine gst_reespe_kij(gst,psp,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                       ! gst data structure
    real(8),          intent(out) :: psp(gst%myNla, 2, gst%nk) ! spectral state
    real(8),          intent(in)  :: pgd(gst%nk,  &            ! grid state
                                         gst%myLonBeg:gst%myLonEnd, &
                                         gst%myLatBeg:gst%myLatEnd)

    ! Locals:
    real(8), allocatable :: psp2(:,:,:),pgd2(:,:,:),pgd3(:,:,:)

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(doAlways_opt=.false.)
    call rti_tmg_stop(152)

    allocate(psp2(gst%nla, 2, gst%myLevBeg:gst%myLevEnd))
    allocate(pgd2(gst%maxMyLevCount, 2*gst%maxmcount, gst%nj))
    allocate(pgd3(gst%maxMyLevCount, gst%ni, gst%myLatBeg:gst%myLatEnd))

    ! Transpose data along npex from Longitudes to Levels
    call transpose2d_LontoLev_kij(gst,pgd,pgd3)

    ! 1. Apply the FFT
    call rti_tmg_start(151,'low-level--gst_fft')
    call fft3dvar_kij(pgd3,-1)
    call rti_tmg_stop(151)

    ! Transpose data along npey from Latitudes to M
    call transpose2d_LattoM_kij(gst,pgd3,pgd2)
    deallocate(pgd3)

    ! 2. Direct Legendre transform
    call rti_tmg_start(150,'low-level--gst_lt')
    call reespepar_kij(gst,pgd2,psp2)
    call rti_tmg_stop(150)
    deallocate(pgd2)

    ! Transpose data along npex from Levels to N
    call transpose2d_LevtoN(gst,psp2,psp)
    deallocate(psp2)

    call rti_tmg_start(152,'low-level--gst_barr')
    call mmpi_barrier(doAlways_opt=.false.)
    call rti_tmg_stop(152)

  end subroutine gst_reespe_kij

  subroutine gst_speree_kij_ad(gst,psp,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                       ! gst data structure
    real(8),          intent(out)   :: psp(gst%myNla, 2, gst%nk) ! spectral state
    real(8),          intent(inout) :: pgd(gst%nk, &             ! grid state
                                           gst%myLonBeg:gst%myLonEnd, &
                                           gst%myLatBeg:gst%myLatEnd)

    call adjnorm_kij(gst,pgd)

    call gst_reespe_kij(gst,psp,pgd)

  end subroutine gst_speree_kij_ad

  subroutine adjnorm(gst,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst                              ! gst data structure
    real(8),          intent(inout) :: pgd(gst%myLonBeg:gst%myLonEnd, & ! grid state
                                           gst%myLatBeg:gst%myLatEnd, gst%nk)

    ! Locals:
    integer :: jk, jlon, jlat
    integer :: lat1, lat2, lon1, lon2
    real(8) :: rwtinv(gst%myLatBeg:gst%myLatEnd)

    lat1 = gst%myLatBeg
    lat2 = gst%myLatEnd
    lon1 = gst%myLonBeg
    lon2 = gst%myLonEnd

    do jlat = lat1, lat2
      rwtinv(jlat) = real(gst%ni,8) / gst_getRWT(gst,jlat)
    end do

    !$OMP PARALLEL DO PRIVATE (jk,jlat,jlon)
    do jk = 1, gst%nk
      do jlat = lat1, lat2
        do jlon = lon1, lon2
          pgd(jlon,jlat,jk) = rwtinv(jlat) * pgd(jlon,jlat,jk)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine adjnorm

  subroutine adjnorm_kij(gst,pgd)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)    :: gst            ! gst data structure
    real(8),          intent(inout) :: pgd(gst%nk, &  ! grid state
                                           gst%myLonBeg:gst%myLonEnd, &
                                           gst%myLatBeg:gst%myLatEnd)

    ! Locals:
    integer :: jk, jlon, jlat
    integer :: lat1, lat2, lon1, lon2
    real(8) :: rwtinv(gst%myLatBeg:gst%myLatEnd)

    lat1 = gst%myLatBeg
    lat2 = gst%myLatEnd
    lon1 = gst%myLonBeg
    lon2 = gst%myLonEnd

    do jlat = lat1, lat2
      rwtinv(jlat) = real(gst%ni,8) / gst_getRWT(gst,jlat)
    end do

    !$OMP PARALLEL DO PRIVATE (jlat,jlon,jk)
    do jlat = lat1, lat2
      do jlon = lon1, lon2
        do jk = 1, gst%nk
          pgd(jk,jlon,jlat) = rwtinv(jlat) * pgd(jk,jlon,jlat)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine adjnorm_kij

  subroutine spereepar(gst,psp,pgd2)
    !
    !:Purpose: Inverse spectral transform(MPI PARALLEL LOOP)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                            ! gst data structure
    real(8),          intent(in)  :: psp(gst%nla,2, &               ! spectral state
                                         gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(out) :: pgd2(2*gst%maxmcount,gst%nj, & ! grid state
                                          gst%myLevBeg:gst%myLevEnd)

    ! Locals
    integer :: jj, jj2, jm, jn, ilonr, iloni, jk, ila, inm
    real(8) :: dlalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dldalp(0:gst%ntrunc,gst%njlath)
    real(8) :: zfms(gst%njlath+1,2, &
                        gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfma(gst%njlath+1,2, &
                        gst%myLevBeg:gst%myLevEnd)
    real(8) :: dlsp(0:gst%ntrunc,2, &
                      gst%myLevBeg:gst%myLevEnd)

    ! Inverse Legendre transform

    !$OMP PARALLEL DO PRIVATE(DLALP,DLDALP,DLSP,ZFMS,ZFMA, &
    !$OMP INM,ILA,JM,JN,JK,JJ,JJ2,ILONR,ILONI)
    do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip

      ilonr = 2*gst%mymIndex(jm)-1
      iloni = 2*gst%mymIndex(jm)

      ! 2.1 Copy global spectral state into local spectral state
      do jk = gst%myLevBeg, gst%myLevEnd
        do jn = jm, gst%ntrunc
          ila = gst%nind(jm) + jn - jm
          inm = jn - jm
          dlsp(inm,1,jk) = psp(ila,1,jk)
          dlsp(inm,2,jk) = psp(ila,2,jk)
        end do
      end do

      ! 2.2  Get Legendre polynomial (and its derivative) for all latitudes
      !      but for the chosen value of "m" from the global array
      call getalp(gst,dlalp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc,jm)

      ! 2.3  Perform the inverse Legendre transform for all fields
      call leginv2d(gst,jm,zfms,zfma,dlsp,dlalp,gst%njlath,gst%ntrunc,gst%ntrunc)

      ! 2.4 Passage to Fourier space

      do jk = gst%myLevBeg, gst%myLevEnd
        do jj = 1, gst%nj
          jj2 = gst%nj - jj + 1
          if(jj.le.gst%njlath) then
            pgd2(ilonr,jj2,jk) = zfms(jj,1,jk) + zfma(jj,1,jk)
            pgd2(iloni,jj2,jk) = zfms(jj,2,jk) + zfma(jj,2,jk)
          else
            pgd2(ilonr,jj2,jk) = zfms(jj2,1,jk) - zfma(jj2,1,jk)
            pgd2(iloni,jj2,jk) = zfms(jj2,2,jk) - zfma(jj2,2,jk)
          end if
        end do
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine spereepar


  subroutine spereepar_kij(gst,psp,pgd2)
    !
    !:Purpose:  Inverse spectral transform(MPI PARALLEL LOOP)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                           ! gst data structure
    real(8),          intent(in)  :: psp(gst%nla,2,gst%myLevCount) ! spectral state
    real(8),          intent(out) :: pgd2(gst%maxMyLevCount, &     ! grid state
                                          2*gst%maxmcount, gst%nj)

    ! Locals
    integer :: jj, jj2, jm, jn, ilonr, iloni, jk, ila, inm
    real(8) :: dlalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dldalp(0:gst%ntrunc,gst%njlath)
    real(8) :: zfms(gst%myLevCount,gst%njlath+1,2)
    real(8) :: zfma(gst%myLevCount,gst%njlath+1,2)
    real(8) :: dlsp(gst%myLevCount,0:gst%ntrunc,2)

    ! Inverse Legendre transform

    !$OMP PARALLEL DO PRIVATE(DLALP,DLDALP,DLSP,ZFMS,ZFMA, &
    !$OMP INM,ILA,JM,JN,JK,JJ,JJ2,ILONR,ILONI)
    do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip

      ilonr = 2*gst%mymIndex(jm)-1
      iloni = 2*gst%mymIndex(jm)

      ! 2.1 Copy global spectral state into local spectral state
      do jn = jm, gst%ntrunc
        ila = gst%nind(jm) + jn - jm
        inm = jn - jm
        do jk = 1, gst%myLevCount
          dlsp(jk,inm,1) = psp(ila,1,jk)
          dlsp(jk,inm,2) = psp(ila,2,jk)
        end do
      end do

      ! 2.2  Get Legendre polynomial (and its derivative) for all latitudes
      !      but for the chosen value of "m" from the global array
      call getalp(gst,dlalp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc,jm)

      ! 2.3  Perform the inverse Legendre transform for all fields
      call leginv2d_kij(gst,jm,zfms,zfma,dlsp,dlalp,gst%njlath,gst%ntrunc,gst%ntrunc)

      ! 2.4 Passage to Fourier space

      do jj = 1, gst%nj
        jj2 = gst%nj - jj + 1
        if(jj.le.gst%njlath) then
          do jk = 1, gst%myLevCount
            pgd2(jk,ilonr,jj2) = zfms(jk,jj,1) + zfma(jk,jj,1)
            pgd2(jk,iloni,jj2) = zfms(jk,jj,2) + zfma(jk,jj,2)
          end do
        else
          do jk = 1, gst%myLevCount
            pgd2(jk,ilonr,jj2) = zfms(jk,jj2,1) - zfma(jk,jj2,1)
            pgd2(jk,iloni,jj2) = zfms(jk,jj2,2) - zfma(jk,jj2,2)
          end do
        end if
      end do

    end do
    !$OMP END PARALLEL DO

  end subroutine spereepar_kij


  subroutine reespepar(gst,pgd2,psp)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                            ! gst data structure
    real(8),          intent(out) :: psp(gst%nla,2, &               ! spectral state
                                         gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(in)  :: pgd2(2*gst%maxmcount,gst%nj, & ! grid state
                                          gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    integer :: jj,jj2,jk,ilonr, iloni
    integer :: jm, ila, inm, jn
    real(8) :: dlalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dldalp(0:gst%ntrunc, gst%njlath)
    real(8) :: dlsp(0:gst%ntrunc,2, &
                    gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfms(gst%njlath+1,2, &
                    gst%myLevBeg:gst%myLevEnd)
    real(8) :: zfma(gst%njlath+1,2, &
                    gst%myLevBeg:gst%myLevEnd)
    real(8) :: dlrwt(gst%nj)

    ! 1. Adjustment needed when an odd number of latitudes is considered
    dlrwt(:) = gst%rwt(:)
    if (mod(gst%nj,2).ne.0) then
      dlrwt(gst%njlath) = dlrwt(gst%njlath)/2.d0
    end if

    !$OMP PARALLEL DO PRIVATE(DLALP,DLDALP,DLSP,ZFMS,ZFMA, &
    !$OMP INM,ILA,JM,JN,JK,JJ,JJ2,ILONR,ILONI)
    do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip

      ilonr = 2*gst%mymIndex(jm)-1
      iloni = 2*gst%mymIndex(jm)

      ! 2.1 Fetch the Legendre functions and their derivatives for this choice of "m"
      call getalp(gst,dlalp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc,jm)

      do jk = gst%myLevBeg, gst%myLevEnd
        ! 2.2  Build the symmetric and anti-symmetric Fourier coefficients including
        !      the appropriate quadrature weights (see scientific notes)
        do jj = 1, gst%njlath
          zfms(jj,1,jk) = 0.0d0
          zfms(jj,2,jk) = 0.0d0
          zfma(jj,1,jk) = 0.0d0
          zfma(jj,2,jk) = 0.0d0
        end do

        do jj = 1, gst%nj
          jj2 = gst%nj-jj+1
          if(jj.le.gst%njlath) then
            ! Northern hemisphere
            zfms(jj,1,jk) = pgd2(ilonr,jj2,jk)
            zfms(jj,2,jk) = pgd2(iloni,jj2,jk)
            zfma(jj,1,jk) = pgd2(ilonr,jj2,jk)
            zfma(jj,2,jk) = pgd2(iloni,jj2,jk)
          else
            ! Southern hemisphere
            zfms(jj2,1,jk) = zfms(jj2,1,jk) + pgd2(ilonr,jj2,jk)
            zfms(jj2,2,jk) = zfms(jj2,2,jk) + pgd2(iloni,jj2,jk)
            zfma(jj2,1,jk) = zfma(jj2,1,jk) - pgd2(ilonr,jj2,jk)
            zfma(jj2,2,jk) = zfma(jj2,2,jk) - pgd2(iloni,jj2,jk)
          end if
        end do

        do jj = 1,gst%njlath
          zfms(jj,1,jk) = dlrwt(jj)*zfms(jj,1,jk)
          zfms(jj,2,jk) = dlrwt(jj)*zfms(jj,2,jk)
          zfma(jj,1,jk) = dlrwt(jj)*zfma(jj,1,jk)
          zfma(jj,2,jk) = dlrwt(jj)*zfma(jj,2,jk)
        end do

      end do ! jk

      ! 2.3 First one with ALP for all scalar fields and for half the terms
      !     required to define the divergence and vorticity
      call legdir2d(gst,jm,zfms,zfma,dlsp,dlalp,gst%njlath,gst%ntrunc,gst%ntrunc)

      ! 2.4 Transfer the result in the global state
      do jk = gst%myLevBeg, gst%myLevEnd
        do jn = jm, gst%ntrunc
          ila = gst%nind(jm) + jn - jm
          inm = jn - jm
          psp(ila,1,jk) = dlsp(inm,1,jk)
          psp(ila,2,jk) = dlsp(inm,2,jk)
        end do
      end do ! jk

    ! End of loop on zonal wavenumbers
    end do
    !$OMP END PARALLEL DO

  end subroutine reespepar


  subroutine reespepar_kij(gst,pgd2,psp)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                           ! gst data structure
    real(8),          intent(out) :: psp(gst%nla,2,gst%myLevCount) ! spectral state
    real(8),          intent(in)  :: pgd2(gst%maxMyLevCount, &     ! grid state
                                          2*gst%maxmcount, gst%nj)

    ! Locals:
    integer :: jj,jj2,jk,ilonr, iloni
    integer :: jm, ila, inm, jn
    real(8) :: dlalp(0:gst%ntrunc,gst%njlath)
    real(8) :: dldalp(0:gst%ntrunc, gst%njlath)
    real(8) :: dlsp(gst%myLevCount,0:gst%ntrunc,2)
    real(8) :: zfms(gst%myLevCount,gst%njlath+1,2)
    real(8) :: zfma(gst%myLevCount,gst%njlath+1,2)
    real(8) :: dlrwt(gst%nj)

    ! 1. Adjustment needed when an odd number of latitudes is considered
    dlrwt(:) = gst%rwt(:)
    if (mod(gst%nj,2).ne.0) then
      dlrwt(gst%njlath) = dlrwt(gst%njlath)/2.d0
    end if

    !$OMP PARALLEL DO PRIVATE(DLALP,DLDALP,DLSP,ZFMS,ZFMA, &
    !$OMP INM,ILA,JM,JN,JK,JJ,JJ2,ILONR,ILONI)
    do jm = gst%mymBeg, gst%mymEnd, gst%mymSkip

      ilonr = 2*gst%mymIndex(jm)-1
      iloni = 2*gst%mymIndex(jm)

      ! 2.1 Fetch the Legendre functions and their derivatives for this choice of "m"
      call getalp(gst,dlalp,dldalp,gst%njlath,gst%ntrunc,gst%ntrunc,jm)

      ! 2.2  Build the symmetric and anti-symmetric Fourier coefficients including
      !      the appropriate quadrature weights (see scientific notes)
      do jj = 1, gst%njlath
        do jk = 1, gst%myLevCount
          zfms(jk,jj,1) = 0.0d0
          zfms(jk,jj,2) = 0.0d0
          zfma(jk,jj,1) = 0.0d0
          zfma(jk,jj,2) = 0.0d0
        end do
      end do

      do jj = 1, gst%nj
        jj2 = gst%nj-jj+1
        if(jj.le.gst%njlath) then
          ! Northern hemisphere
          do jk = 1, gst%myLevCount
            zfms(jk,jj,1) = pgd2(jk,ilonr,jj2)
            zfms(jk,jj,2) = pgd2(jk,iloni,jj2)
            zfma(jk,jj,1) = pgd2(jk,ilonr,jj2)
            zfma(jk,jj,2) = pgd2(jk,iloni,jj2)
          end do
        else
          do jk = 1, gst%myLevCount
            ! Southern hemisphere
            zfms(jk,jj2,1) = zfms(jk,jj2,1) + pgd2(jk,ilonr,jj2)
            zfms(jk,jj2,2) = zfms(jk,jj2,2) + pgd2(jk,iloni,jj2)
            zfma(jk,jj2,1) = zfma(jk,jj2,1) - pgd2(jk,ilonr,jj2)
            zfma(jk,jj2,2) = zfma(jk,jj2,2) - pgd2(jk,iloni,jj2)
          end do
        end if
      end do

      do jj = 1,gst%njlath
        do jk = 1, gst%myLevCount
          zfms(jk,jj,1) = dlrwt(jj)*zfms(jk,jj,1)
          zfms(jk,jj,2) = dlrwt(jj)*zfms(jk,jj,2)
          zfma(jk,jj,1) = dlrwt(jj)*zfma(jk,jj,1)
          zfma(jk,jj,2) = dlrwt(jj)*zfma(jk,jj,2)
        end do
      end do


      ! 2.3 First one with ALP for all scalar fields and for half the terms
      !     required to define the divergence and vorticity
      call legdir2d_kij(gst,jm,zfms,zfma,dlsp,dlalp,gst%njlath,gst%ntrunc,gst%ntrunc)

      ! 2.4 Transfer the result in the global state
      do jn = jm, gst%ntrunc
        ila = gst%nind(jm) + jn - jm
        inm = jn - jm
        do jk = 1, gst%myLevCount
          psp(ila,1,jk) = dlsp(jk,inm,1)
          psp(ila,2,jk) = dlsp(jk,inm,2)
        end do
      end do

    ! End of loop on zonal wavenumbers
    end do
    !$OMP END PARALLEL DO

  end subroutine reespepar_kij


  subroutine legdir2d(gst,km,pfms,pfma,ddsp,ddalp,klath,ktrunc,ktruncdim)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                      ! gst data structure
    integer,          intent(in)  :: km                       ! zonal coeff index
    integer,          intent(in)  :: ktrunc                   ! spectral truncation
    integer,          intent(in)  :: ktruncdim                ! truncation for dimensioning
    integer,          intent(in)  :: klath                    ! half number of latitudes
    real(8),          intent(in)  :: pfms(gst%njlath+1,2, &   ! symmetric coefficients
                                          gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(in)  :: pfma(gst%njlath+1,2, &   ! anti-symmetric coefficients
                                          gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(in)  :: ddalp(0:ktruncdim,klath) ! transform values
    real(8),          intent(out) :: ddsp(0:ktruncdim,2, &    ! spectral state
                                          gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    integer :: jk, jlat, jn, inm, itrunc, inmp1

    itrunc = ktrunc
    if(mod(ktrunc-km+1,2).eq.1) itrunc = ktrunc-1

    if(km.ne.ktrunc)then
      ddsp(0:ktrunc,:,:) = 0.d0
      do jk = gst%myLevBeg, gst%myLevEnd
        do jlat = 1, klath
          do jn = km, itrunc, 2
            inm = jn - km
            inmp1 = inm + 1
            ddsp(inm,  1,jk) = ddsp(inm,  1,jk) + ddalp(inm,  jlat)*pfms(jlat,1,jk)
            ddsp(inmp1,1,jk) = ddsp(inmp1,1,jk) + ddalp(inmp1,jlat)*pfma(jlat,1,jk)
            ddsp(inm,  2,jk) = ddsp(inm,  2,jk) + ddalp(inm,  jlat)*pfms(jlat,2,jk)
            ddsp(inmp1,2,jk) = ddsp(inmp1,2,jk) + ddalp(inmp1,jlat)*pfma(jlat,2,jk)
          end do
        end do
      end do
    end if

    if(mod(ktrunc-km+1,2).eq.1) then
      jn = ktrunc
      inm = jn - km
      ddsp(inm,:,:) = 0.d0
      do jk = gst%myLevBeg, gst%myLevEnd
        do jlat = 1, klath
          ddsp(inm,1,jk) = ddsp(inm,1,jk) + ddalp(inm,jlat)*pfms(jlat,1,jk )
          ddsp(inm,2,jk) = ddsp(inm,2,jk) + ddalp(inm,jlat)*pfms(jlat,2,jk )
        end do
      end do
    end if

  end subroutine legdir2d


  subroutine legdir2d_kij(gst,km,pfms,pfma,ddsp,ddalp,klath,ktrunc,ktruncdim)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                 ! gst data structure
    integer,          intent(in)  :: km                                  ! zonal coeff index
    integer,          intent(in)  :: ktrunc                              ! spectral truncation
    integer,          intent(in)  :: ktruncdim                           ! truncation for dimensioning
    integer,          intent(in)  :: klath                               ! half number of latitudes
    real(8),          intent(in)  :: pfms(gst%myLevCount,gst%njlath+1,2) ! symmetric coefficients
    real(8),          intent(in)  :: pfma(gst%myLevCount,gst%njlath+1,2) ! anti-symmetric coefficients
    real(8),          intent(in)  :: ddalp(0:ktruncdim,klath)            ! transform values
    real(8),          intent(out) :: ddsp(gst%myLevCount,0:ktruncdim,2)  ! spectral state

    ! Locals:
    integer :: jk, jlat, jn, inm, itrunc, inmp1

    itrunc = ktrunc
    if(mod(ktrunc-km+1,2).eq.1) itrunc = ktrunc-1

    if(km.ne.ktrunc)then
      ddsp(:,0:ktrunc,:) = 0.d0
      do jlat = 1, klath
        do jn = km, itrunc, 2
          inm = jn - km
          inmp1 = inm + 1
          do jk = 1, gst%myLevCount
            ddsp(jk,inm,  1) = ddsp(jk,inm,  1) + ddalp(inm,  jlat)*pfms(jk,jlat,1)
            ddsp(jk,inmp1,1) = ddsp(jk,inmp1,1) + ddalp(inmp1,jlat)*pfma(jk,jlat,1)
            ddsp(jk,inm,  2) = ddsp(jk,inm,  2) + ddalp(inm,  jlat)*pfms(jk,jlat,2)
            ddsp(jk,inmp1,2) = ddsp(jk,inmp1,2) + ddalp(inmp1,jlat)*pfma(jk,jlat,2)
          end do
        end do
      end do
    end if

    if(mod(ktrunc-km+1,2).eq.1) then
      jn = ktrunc
      inm = jn - km
      ddsp(:,inm,:) = 0.d0
      do jlat = 1, klath
        do jk = 1, gst%myLevCount
          ddsp(jk,inm,1) = ddsp(jk,inm,1) + ddalp(inm,jlat)*pfms(jk,jlat,1 )
          ddsp(jk,inm,2) = ddsp(jk,inm,2) + ddalp(inm,jlat)*pfms(jk,jlat,2 )
        end do
      end do
    end if

  end subroutine legdir2d_kij


  subroutine leginv2d(gst,km,pfms,pfma,ddsp,ddalp,klath,ktrunc,ktruncdim)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                      ! gst data structure
    integer,          intent(in)  :: km                       ! zonal coeff index
    integer,          intent(in)  :: ktrunc                   ! spectral truncation
    integer,          intent(in)  :: ktruncdim                ! truncation for dimensioning
    integer,          intent(in)  :: klath                    ! half number of latitudes
    real(8),          intent(out) :: pfms(gst%njlath+1,2, &   ! symmetric coefficients
                                          gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(out) :: pfma(gst%njlath+1,2, &   ! anti-symmetric coefficients
                                          gst%myLevBeg:gst%myLevEnd)
    real(8),          intent(in)  :: ddalp(0:ktruncdim,klath) ! transform values
    real(8),          intent(in)  :: ddsp(0:ktruncdim,2, &    ! spectral state
                                          gst%myLevBeg:gst%myLevEnd)

    ! Locals:
    integer :: jk, jlat, jn, inm, itrunc, inmp1

    itrunc = ktrunc
    if(mod(ktrunc-km+1,2).eq.1) itrunc = ktrunc-1

    if(km .ne. ktrunc)then
      do jk = gst%myLevBeg,gst%myLevEnd
        pfms(:,:,jk) = 0.d0
        pfma(:,:,jk) = 0.d0
        do jn = km, itrunc, 2
          inm = jn - km
          inmp1  = inm + 1
          do jlat = 1, klath
            pfms(jlat,1,jk) = pfms(jlat,1,jk) + ddalp(inm,  jlat) * ddsp(inm,  1,jk)
            pfma(jlat,1,jk) = pfma(jlat,1,jk) + ddalp(inmp1,jlat) * ddsp(inmp1,1,jk)
            pfms(jlat,2,jk) = pfms(jlat,2,jk) + ddalp(inm,  jlat) * ddsp(inm,  2,jk)
            pfma(jlat,2,jk) = pfma(jlat,2,jk) + ddalp(inmp1,jlat) * ddsp(inmp1,2,jk)
          end do
        end do
      end do
    end if

    if(mod(ktrunc-km+1,2).eq.1) then
      jn = ktrunc
      if (km .ne. ktrunc) then
        inm = jn - km
        do jk = gst%myLevBeg,gst%myLevEnd
          do jlat = 1, klath
            pfms(jlat,1,jk) = pfms(jlat,1,jk) + ddalp(inm,jlat) * ddsp(inm,1,jk)
            pfms(jlat,2,jk) = pfms(jlat,2,jk) + ddalp(inm,jlat) * ddsp(inm,2,jk)
          end do
        end do
      else
        inm = jn - km
        do jk = gst%myLevBeg,gst%myLevEnd
          pfms(:,:,jk) = 0.d0
          pfma(:,:,jk) = 0.d0
          do jlat = 1, klath
            pfms(jlat,1,jk) = ddalp(inm,jlat) * ddsp(inm,1,jk)
            pfms(jlat,2,jk) = ddalp(inm,jlat) * ddsp(inm,2,jk)
          end do
        end do
      end if
    end if

  end subroutine leginv2d


  subroutine leginv2d_kij(gst,km,pfms,pfma,ddsp,ddalp,klath,ktrunc,ktruncdim)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                                 ! gst data structure
    integer,          intent(in)  :: km                                  ! zonal coeff index
    integer,          intent(in)  :: ktrunc                              ! spectral truncation
    integer,          intent(in)  :: ktruncdim                           ! truncation for dimensioning
    integer,          intent(in)  :: klath                               ! half number of latitudes
    real(8),          intent(out) :: pfms(gst%myLevCount,gst%njlath+1,2) ! symmetric coefficients
    real(8),          intent(out) :: pfma(gst%myLevCount,gst%njlath+1,2) ! anti-symmetric coefficients
    real(8),          intent(in)  :: ddalp(0:ktruncdim,klath)            ! transform values
    real(8),          intent(in)  :: ddsp(gst%myLevCount,0:ktruncdim,2)  ! spectral state

    ! Locals:
    integer :: jk, jlat, jn, inm, itrunc, inmp1

    itrunc = ktrunc
    if(mod(ktrunc-km+1,2).eq.1) itrunc = ktrunc-1

    if(km .ne. ktrunc)then
      pfms(:,:,:) = 0.d0
      pfma(:,:,:) = 0.d0
      do jn = km, itrunc, 2
        inm = jn - km
        inmp1  = inm + 1
        do jlat = 1, klath
          do jk = 1, gst%myLevCount
            pfms(jk,jlat,1) = pfms(jk,jlat,1) + ddalp(inm,  jlat) * ddsp(jk,inm,  1)
            pfma(jk,jlat,1) = pfma(jk,jlat,1) + ddalp(inmp1,jlat) * ddsp(jk,inmp1,1)
            pfms(jk,jlat,2) = pfms(jk,jlat,2) + ddalp(inm,  jlat) * ddsp(jk,inm,  2)
            pfma(jk,jlat,2) = pfma(jk,jlat,2) + ddalp(inmp1,jlat) * ddsp(jk,inmp1,2)
          end do
        end do
      end do
    end if

    if(mod(ktrunc-km+1,2).eq.1) then
      jn = ktrunc
      if (km .ne. ktrunc) then
        inm = jn - km
        do jlat = 1, klath
          do jk = 1, gst%myLevCount
            pfms(jk,jlat,1) = pfms(jk,jlat,1) + ddalp(inm,jlat) * ddsp(jk,inm,1)
            pfms(jk,jlat,2) = pfms(jk,jlat,2) + ddalp(inm,jlat) * ddsp(jk,inm,2)
          end do
        end do
      else
        inm = jn - km
        pfms(:,:,:) = 0.d0
        pfma(:,:,:) = 0.d0
        do jlat = 1, klath
          do jk = 1, gst%myLevCount
            pfms(jk,jlat,1) = ddalp(inm,jlat) * ddsp(jk,inm,1)
            pfms(jk,jlat,2) = ddalp(inm,jlat) * ddsp(jk,inm,2)
          end do
        end do
      end if
    end if

  end subroutine leginv2d_kij


  subroutine allocate_comleg(gst)
    !
    !:Purpose: Subroutine for initializing the Legendre transform
    implicit none

    ! Arguments:
    type(struct_gst), intent(inout)  :: gst  ! gst data structure

    allocate(gst%rmu(gst%nj))
    allocate(gst%rwt(gst%nj))
    allocate(gst%rwocs(gst%nj))
    allocate(gst%r1mu2(gst%nj))
    allocate(gst%rsqm2(gst%nj))
    allocate(gst%rcolat(gst%nj))
    allocate(gst%r1qm2(gst%nj))
    allocate(gst%r1mui(gst%nj))
    allocate(gst%r1mua(gst%nj))
    allocate(gst%rlati((-1):(gst%nj+2)))
    allocate(gst%nind(0:gst%ntrunc))
    allocate(gst%nindrh(0:gst%ntrunc))
    allocate(gst%nclm(0:gst%ntrunc))

  end subroutine allocate_comleg


  subroutine suleg(gst,lverbose_opt)
    !
    !:Purpose: To initializethe Gaussian latitudes, weights and related
    !          quantities
    implicit none

    ! Arguments:
    type(struct_gst),  intent(inout) :: gst          ! gst data structure
    logical, optional, intent(in)    :: lverbose_opt ! give verbose output

    ! Locals:
    logical :: lverbose
    integer :: jlat, jm
    real(8) :: zpisu2

    ! Some explanation:
    ! rmu = sin(latitude)
    ! colat = pi/2 - latitude
    ! rwt = gauss weight (complicated)
    ! rwocs = rwt / cos(latitude)^2

    if(present(lverbose_opt)) then
      lverbose = lverbose_opt
    else
      lverbose = .false.
    end if

    if(mmpi_myid.eq.0) then
      write(*,fmt='(//,6(" ***********"))')
      write(*,*)'     SULEG: initialisation of Gaussian latitudes, weights, etc...'
      write(*,fmt='(6(" ***********"))')
    end if

    !     1. GAUSSIAN LATITUDES AND WEIGHTS OVER AN HEMISPHERE
    !     -------------------------------------------------

    call gauss8(gst%njlath,gst%rmu(1),gst%rwt(1), &
                gst%rsqm2(1),gst%rcolat(1),gst%rwocs(1), &
                gst%r1qm2(1),gst%r1mui(1),gst%r1mu2(1))

    do jlat = 1, gst%njlath
      gst%rlati(jlat) = asin(gst%rmu(jlat))
      gst%r1mua(jlat) = ec_r1sa*gst%r1mui(jlat)
    end do

    !     2. COMPLETION FOR THE SOUTHERN HEMISPHERE
    !     --------------------------------------

    do jlat = gst%njlath +1, gst%nj
      gst%rmu(jlat)   =  -gst%rmu(2*gst%njlath +1 - jlat)
      gst%rwocs(jlat) =   gst%rwocs(2*gst%njlath +1 - jlat)
      gst%r1mu2(jlat) =   gst%r1mu2(2*gst%njlath +1 - jlat)
      gst%rsqm2(jlat) =   gst%rsqm2(2*gst%njlath +1 - jlat)
      gst%r1qm2(jlat) =   gst%r1qm2(2*gst%njlath +1 - jlat)
      gst%r1mui(jlat) =   gst%r1mui(2*gst%njlath +1 - jlat)
      gst%r1mua(jlat) =   gst%r1mua(2*gst%njlath +1 - jlat)
      gst%rwt(jlat)   =   gst%rwt(2*gst%njlath +1 - jlat)
      gst%rlati(jlat) = - gst%rlati (2*gst%njlath +1 - jlat)
    end do

    zpisu2 = MPC_PI_R8/2.d0
    do jlat = 1, gst%nj
      gst%rcolat(jlat) = zpisu2 - gst%rlati(jlat)
    end do

    !*    3. Overdimensioning for interpolation

    gst%rlati(-1) = MPC_PI_R8-gst%rlati(1)
    gst%rlati(0) = MPC_PI_R8*.5d0
    gst%rlati(gst%nj+1) = -MPC_PI_R8*.5d0
    gst%rlati(gst%nj+2) = -MPC_PI_R8-gst%rlati(gst%nj)

    !*    4. Print the content of GAUS

    if(lverbose.and.mmpi_myid.eq.0) then
      write(*,fmt='(" JLAT:",4X," RLATI",8X,"RCOLAT",8X,"RMU",10X ,"RWT",12X,"RW0CS")')

      do jlat = 1, gst%nj
        write(*,fmt='(2X,I4,5(2X,G23.16))')  &
             jlat,gst%rlati(jlat),gst%rcolat(jlat), gst%rmu(jlat),  &
             gst%rwt(jlat),gst%rwocs(jlat)
      end do

      write(*,fmt='(//," JLAT:",4X,"R1MU2",8X,"RSQM2",9X,"R1QM2",10X,"R1MUI",10X,"R1MUA")')

      do jlat = 1, gst%nj
        write(*,fmt='(2X,I4,5(2X,G23.16))') jlat,gst%r1mu2(jlat),gst%rsqm2(jlat),gst%r1qm2(jlat),  &
             gst%r1mui(jlat),gst%r1mua(jlat)
      end do
    end if

    !*    5.  Positioning within spectral arrays

    do jm = 0, gst%ntrunc
      gst%nind(jm)   = jm*(gst%ntrunc+1) - (jm*(jm-1))/2 + 1
      gst%nindrh(jm) = jm*(gst%ntrunc+1) + 1
      gst%nclm(jm)   = gst%ntrunc - jm + 1
    end do

    if(lverbose.and.mmpi_myid.eq.0) then
      write(*,fmt='(/," NIND(0:NTRUNC):",/,10(2X,I8))')  &
         (gst%nind(jm),jm=0,gst%ntrunc)
      write(*,fmt='(" NINDRH(0:NTRUNC):",/,10(2X,I8))')  &
         (gst%nindrh(jm),jm=0,gst%ntrunc)
      write(*,fmt='("   NCLM(0:NTRUNC):",/,10(2X,I8))')  &
         (gst%nclm(jm),jm=0,gst%ntrunc)
    end if

  end subroutine suleg


  subroutine gauss8(nracp,racp,pg,sia,rad,pgssin2,sinm1,sinm2,sin2)
    implicit none

    ! Arguments:
    integer, intent(in)  :: nracp
    real(8), intent(out) :: racp(*)
    real(8), intent(out) :: pg(*)
    real(8), intent(out) :: sia(*)
    real(8), intent(out) :: rad(*)
    real(8), intent(out) :: pgssin2(*)
    real(8), intent(out) :: sinm1(*)
    real(8), intent(out) :: sinm2(*)
    real(8), intent(out) :: sin2(*)

    ! Locals:
    real(8) :: xlim,pi,fi,fi1,fn,dot,dn,dn1,a,b,c,g,gm,gp,gt,ractemp,gtemp
    integer :: i,ir,irm,irp

    xlim = 1.d-13
    pi = 4.d0*atan(1.d0)
    ir = 2*nracp
    fi = dble(ir)
    fi1 = fi+1.d0
    fn = dble(nracp)

    do i = 1,nracp
      dot = dble(i-1)
      racp(i) = -pi*.5d0*(dot+.5d0)/fn + pi*.5d0
      racp(i) =  sin(racp(i))
    end do

    dn = fi/sqrt(4.d0*fi*fi-1.d0)
    dn1 = fi1/sqrt(4.d0*fi1*fi1-1.d0)
    a = dn1*fi
    b = dn*fi1
    irp = ir + 1
    irm = ir -1

    do i = 1,nracp
42    call ordleg8(g,racp(i),ir)
      call ordleg8(gm,racp(i),irm)
      call ordleg8(gp,racp(i),irp)
      gt = (a*gp-b*gm)/(racp(i)*racp(i)-1.d0)
      ractemp = racp(i) - g/gt
      gtemp = racp(i) - ractemp
      racp(i) = ractemp
      if( abs(gtemp).gt.xlim) go to 42
    end do

    do i = 1,nracp
      a = 2.d0*(1.d0-racp(i)**2)
      call ordleg8(b,racp(i),irm)
      b = b*b*fi*fi
      pg(i) = a*(fi-.5d0)/b
      rad(i) =   acos(racp(i))
      sia(i) =  sin(rad(i))
      c = (sia(i))**2
      sinm1(i) = 1.d0/sia(i)
      sinm2(i) = 1.d0/c
      pgssin2(i) = pg(i)/c
      sin2(i) = c
    end do

  end subroutine gauss8


  subroutine ordleg8(sx,coa,ir)
    implicit none

    ! Arguments:
    real(8), intent(out) :: sx
    real(8), intent(in)  :: coa
    integer, intent(in)  :: ir

    ! Locals:
    integer :: n,kk,k,n1,irpp,irppm
    real(8) :: pi,sqr2,delta,sia,theta,c1,c4,s1,ang,fk,fn,fn2,fn2sq,a,b

    pi    = 4.d0*atan(1.d0)
    sqr2  = sqrt(2.d0)
    irpp  = ir   + 1
    irppm = irpp - 1
    delta = acos(coa)
    sia   = sin(delta)

    theta = delta
    c1    = sqr2

    do n = 1,irppm
       fn2   = dble(2*n)
       fn2sq = fn2*fn2
       c1    =  c1*sqrt(1.d0 - 1.d0/fn2sq)
    end do

    n   = irppm
    fn  = dble(n)
    ang = fn*theta
    s1  = 0.d0
    c4  = 1.d0
    a   =-1.d0
    b   = 0.d0
    n1  = n+1

    do kk = 1,n1,2
       k   = kk-1
       if (k.eq.n) c4 = 0.5d0*c4
       s1  = s1+c4* cos(ang)
       a   =  a+2.d0
       b   =  b+1.d0
       fk  = dble(k)
       ang = theta*(fn-fk-2.d0)
       c4  = ( a * (fn-b+1.d0) / (b*(fn2-a)) )*c4
    end do

    sx = s1*c1

  end subroutine ordleg8


  subroutine sualp(gst)
    implicit none

    ! Arguments:
    type(struct_gst), intent(inout)  :: gst  ! gst data structure

    ! Locals:
    integer :: jj,jlat,jm,jn,ilat
    integer :: ilarh,ila,ilatbd
    real(8) :: dlalp(gst%nlarh,nlatbd)
    real(8) :: dldalp(gst%nlarh,nlatbd)
    !
    !     Memory allocation for Legendre polynomials
    !
    if(mmpi_myid.eq.0) write(*,*) 'allocating dalp:',gst%nla,gst%njlath,gst%nla*gst%njlath
    allocate( gst%dalp(gst%nla,gst%njlath) )
    allocate( gst%dealp(gst%nla,gst%njlath))
    if(mmpi_myid.eq.0) write(*,*) 'succeeded'

    latitudes: do jlat = 1, gst%njlath, nlatbd
      ilatbd = min(nlatbd,gst%njlath - jlat + 1)

      if(ilatbd.eq.8) then
        call allp(dlalp,dldalp,gst%rmu(jlat),gst%nclm(0),gst%ntrunc,ilatbd)
      else
        call allp2(dlalp,dldalp,gst%rmu(jlat),gst%ntrunc,ilatbd)
      end if

      do jm = 0,gst%ntrunc
        do jn = jm,gst%ntrunc
          ila = gst%nind(jm) + jn -jm
          ilarh = gst%nindrh(jm) + jn-jm
          do jj = 1,ilatbd
            ilat = jlat+jj-1
            gst%dalp (ila,jlat+jj-1) = dlalp (ilarh,jj)
            gst%dealp(ila,jlat+jj-1) = dldalp(ilarh,jj)
          end do
        end do
      end do
    end do latitudes

  end subroutine sualp


  subroutine getalp(gst,ddalp,dddalp,klath,ktrunc,ktruncdim,km)
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                       ! gst data structure
    integer,          intent(in)  :: ktruncdim                 ! truncation for dimensioning
    integer,          intent(in)  :: klath                     ! half number of latitudes
    real(8),          intent(out) :: ddalp(0:ktruncdim,klath)  ! transform values
    real(8),          intent(out) :: dddalp(0:ktruncdim,klath) ! transform values
    integer,          intent(in)  :: ktrunc                    ! spectral truncation
    integer,          intent(in)  :: km                        ! zonal coeff index

    ! Locals:
    integer :: ila,ind
    integer :: jlat,jn, jlen

    do jlat = 1,klath
      do jlen = 0, ktrunc
        ddalp(jlen,jlat) = 0.d0
        dddalp(jlen,jlat)= 0.d0
      end do
    end do

    do jlat = 1, klath
      do jn = km, ktrunc
        ila = gst%nind(km) + jn-km
        ind = jn-km
        ddalp(ind,jlat) =  gst%dalp(ila,jlat)
        dddalp(ind,jlat) = gst%dealp(ila,jlat)
      end do
    end do

  end subroutine getalp


  subroutine allp(p, g, x, lr, r, nlatp)

    implicit none

    ! Arguments:
    integer, intent(in)  :: r
    integer, intent(in)  :: nlatp
    real(8), intent(out) :: p(0:r,0:r,nlatp)
    real(8), intent(out) :: g(0:r,0:r,nlatp)
    real(8), intent(in)  :: x(nlatp)
    integer, intent(in)  :: lr(0:r)

    ! Locals:
    real(8) :: onehalf
    real(8) :: xp , xp2,  p0, enm, fnm
    integer :: ilat , m , l , n

    data onehalf /0.5d0/

    do ilat = 1,nlatp
      xp2 = sqrt( 1.0d0 - x(ilat) ** 2 )
      p(0,0,ilat) = sqrt(onehalf)
      do m = 1,r
        xp = real(m,8)
        p(0,m,ilat) = sqrt( (2.0d0*xp+1.0d0)/(2.0d0*xp) ) * xp2 * p(0,m-1,ilat)
      end do
    end do

    do ilat = 1,nlatp
      do m = 0,r
        xp = real(m,8)
        g(0,m,ilat) = - x(ilat)*xp * p(0,m,ilat)
      end do
    end do
    do n = 1,r
      do m = 0,lr(n)-1
        l =  1
        p0 = real(m+n,8)
        xp = real(m,8)
        enm = sqrt( ((p0*p0-xp*xp)*(2.0d0*p0+1.0d0))/(2.0d0*p0-1.0d0) )
        fnm = sqrt( (2.0d0*p0+1.0d0)/((p0*p0-xp*xp)*(2.0d0*p0-1.0d0)) )

        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
        p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) -  g(n-1,m,l) ) * fnm
        g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        l = l + 1
      end do
    end do

  end subroutine allp


  subroutine allp2(p, g, x, r, nlatp)

    implicit none

    ! Arguments:
    integer, intent(in)  :: r
    integer, intent(in)  :: nlatp
    real(8), intent(out) :: p(0:r,0:r,nlatp)
    real(8), intent(out) :: g(0:r,0:r,nlatp)
    real(8), intent(in)  :: x(nlatp)

    ! Locals:
    real(8) :: onehalf
    real(8) :: xp , xp2,  p0, enm, fnm
    integer :: ilat , m , l , n, jlat

    data onehalf /0.5d0/

    do ilat = 1,nlatp
      xp2 = sqrt( 1.0d0 - x(ilat) ** 2 )
      p(0,0,ilat) = sqrt(onehalf)
      do m = 1,r
        xp = real(m,8)
        p(0,m,ilat) = sqrt( (2.0d0*xp+1.0d0)/(2.0d0*xp) ) * xp2 * p(0,m-1,ilat)
      end do
    end do

    do ilat = 1,nlatp
      do m = 0,r
        xp = real(m,8)
        g(0,m,ilat) = - x(ilat)*xp * p(0,m,ilat)
      end do
    end do

    do n = 1,r
      do m = 0, r
        p0 = real(m+n,8)
        xp = real(m,8)
        enm = sqrt( ((p0*p0-xp*xp)*(2.0d0*p0+1.0d0))/(2.0d0*p0-1.0d0) )
        fnm = sqrt( (2.0d0*p0+1.0d0)/((p0*p0-xp*xp)*(2.0d0*p0-1.0d0)) )

        do jlat = 1, nlatp
          l = jlat
          p(n,m,l) = ( x(l) * p0 * p(n-1,m,l) - g(n-1,m,l) ) * fnm
          g(n,m,l) = enm * p(n-1,m,l) - x(l) * p0 * p(n,m,l)
        end do
      end do
    end do

  end subroutine allp2


  subroutine gst_zlegpol(gst)
    !
    !:Purpose: To evaluate Legendre polynomials restricted to (n,m) = (n,0)
    !
    implicit none

    ! Arguments:
    type(struct_gst), intent(inout)  :: gst  ! gst data structure

    ! Locals:
    integer :: jn, jlat
    real(8) :: dlfact1, dlfact2, dln
    real(8) :: dlnorm(0:gst%ntrunc)

    allocate(gst%zleg(0:gst%ntrunc,gst%nj))

    do jlat = 1, gst%nj
      gst%zleg(0,gst%nj-jlat+1) = sqrt(0.5d0)
      gst%zleg(1,gst%nj-jlat+1) = sqrt(1.5d0)*gst%rmu(jlat)
    end do

    do jn = 0, gst%ntrunc
      dln = 1.d0*real(jn,8)
      dlnorm(jn) = sqrt((2.d0*dln + 1.d0)/2.d0)
    end do

    do jn = 1, gst%ntrunc-1
      dln = real(jn,8)
      dlfact1 = ((2.d0*dln+1.d0)/(dln+1.d0))*(dlnorm(jn+1)/dlnorm(jn))
      dlfact2 = (dln/(dln+1.d0))*(dlnorm(jn+1)/dlnorm(jn-1))
      do jlat = 1,gst%nj
        gst%zleg(jn+1,gst%nj-jlat+1) =   &
                  dlfact1*gst%rmu(jlat)*dble(gst%zleg(jn,gst%nj-jlat+1))   &
                - dlfact2*dble(gst%zleg(jn-1,gst%nj-jlat+1))
      end do
    end do

  end subroutine gst_zlegpol


  subroutine gst_zlegdir(gst,pf,pn,klev)
    !
    !:Purpose: Direct Legendre transform restricted to
    !
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                   ! gst data structure
    integer,          intent(in)  :: klev                  ! number of fields to transform
    real(8),          intent(in)  :: pf(gst%nj,klev)       ! field in physical space
    real(8),          intent(out) :: pn(0:gst%ntrunc,klev) ! spectral state

    ! Locals:
    integer :: jlat, jn
    real(8), allocatable :: zwork(:,:)

    allocate(zwork(0:gst%ntrunc,gst%nj))

    do jlat = 1, gst%nj
      do jn = 0, gst%ntrunc
        zwork(jn,jlat) = gst%zleg(jn,jlat)*gst_getRWT(gst,jlat)
      end do
    end do

    call dgemm('N','N',gst%ntrunc+1, klev, gst%nj, 1.0d0, zwork(0,1),  &
                       gst%ntrunc+1, pf(1,1),  &
                       gst%nj, 0.0d0, pn(0,1), gst%ntrunc+1)

    deallocate(zwork)

  end subroutine gst_zlegdir


  subroutine gst_zleginv(gst,pf,pn,klev)
    !
    !:Purpose: Direct Legendre transform restricted to fields that vary with
    !          latitude only
    !
    implicit none

    ! Arguments:
    type(struct_gst), intent(in)  :: gst                   ! gst data structure
    integer,          intent(in)  :: klev                  ! number of fields to transform
    real(8),          intent(out) :: pf(gst%nj,klev)       ! field in physical space
    real(8),          intent(in)  :: pn(0:gst%ntrunc,klev) ! spectral state

    ! Locals:
    integer :: jlat, jn
    real(8), allocatable :: zwork(:,:)

    allocate(zwork(0:gst%ntrunc,gst%nj))

    do jlat = 1, gst%nj
      do jn = 0, gst%ntrunc
        zwork(jn,jlat) = gst%zleg(jn,jlat)
      end do
    end do

    call dgemm('T','N',gst%nj, klev, gst%ntrunc+1, 1.0d0, zwork(0,1),  &
                       gst%ntrunc+1, pn(0,1),   &
                       gst%ntrunc+1, 0.0d0, pf(1,1), gst%nj)

    deallocate(zwork)

  end subroutine gst_zleginv


! ---------------------------------------------
! FFT subroutines
! ---------------------------------------------

  subroutine fft3dvar(pgd,kdir)
    implicit none

    ! Arguments:
    real(8), intent(inout) :: pgd(:,:,:)
    integer, intent(in)    :: kdir

    ! Locals:
    integer :: kfield,ni,nj
    real(8), allocatable :: pgd2(:,:)
    integer :: ji,jj,jk,ijump,i

    ni = size(pgd,1)
    nj = size(pgd,2)
    kfield = size(pgd,3)
    ijump = ni + 2

    i = ni
    call ngfft( i )
    if ( i.ne.ni ) then
       write(*,*) 'fft3dvar: NI = ',ni,' I = ',i
       call rti_abort('fft3dvar: vector length is not compatible with FFT')
    end if
    call setfft8(ni)

    allocate(pgd2(ni+2,nj))

    ! Copy over input data into over-dimensioned array
    !$OMP PARALLEL DO PRIVATE (jj,jk,ji,pgd2)
    do jk=1,kfield
      do jj=1, nj
        do ji=1,ni
          pgd2(ji,jj)=pgd(ji,jj,jk)
        end do
        do ji=ni+1,ni+2
          pgd2(ji,jj)=0.0d0
        end do
      end do

      call ffft8(pgd2(1,1),1,ijump,nj,kdir)
      !*     subroutine ffft8( a, inc, jump, lot, isign )
      !*     a      is the array containing input & output data
      !*     inc    is the increment within each data 'vector'
      !*            (e.g. inc=1 for consecutively stored data)
      !*     jump   is the increment between the start of each data vector
      !*     lot    is the number of data vectors
      !*     isign  = +1 for transform from spectral to gridpoint
      !*            = -1 for transform from gridpoint to spectral

      do jj=1,nj
        do ji=1,ni
          pgd(ji,jj,jk)=pgd2(ji,jj)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    deallocate(pgd2)

  end subroutine fft3dvar

  subroutine fft3dvar_kij(pgd,kdir)
    implicit none

    ! Arguments:
    real(8), intent(inout) :: pgd(:,:,:)
    integer, intent(in)    :: kdir

    ! Locals:
    integer :: kfield,ni,nj
    real(8), allocatable :: pgd2(:,:)
    integer :: ji,jj,jk,inc,ijump,i

    kfield = size(pgd,1)
    ni = size(pgd,2)
    nj = size(pgd,3)

    i = ni
    call ngfft( i )
    if ( i.ne.ni ) then
       write(*,*) 'fft3dvar: NI = ',ni,' I = ',i
       call rti_abort('fft3dvar: vector length is not compatible with FFT')
    end if
    call setfft8(ni)

    inc = kfield
    ijump = 1
    allocate(pgd2(kfield,ni+2))

    ! Copy over input data into over-dimensioned array
    !$OMP PARALLEL DO PRIVATE (jj,jk,ji,pgd2)
    do jj=1, nj
      do ji=1,ni
        do jk=1,kfield
          pgd2(jk,ji)=pgd(jk,ji,jj)
        end do
      end do
      do ji=ni+1,ni+2
        do jk=1,kfield
          pgd2(jk,ji)=0.0d0
        end do
      end do

      call ffft8(pgd2(1,1),inc,ijump,kfield,kdir)
      !*     subroutine ffft8( a, inc, jump, lot, isign )
      !*     a      is the array containing input & output data
      !*     inc    is the increment within each data 'vector'
      !*            (e.g. inc=1 for consecutively stored data)
      !*     jump   is the increment between the start of each data vector
      !*     lot    is the number of data vectors
      !*     isign  = +1 for transform from spectral to gridpoint
      !*            = -1 for transform from gridpoint to spectral

      do ji=1,ni
        do jk=1,kfield
          pgd(jk,ji,jj)=pgd2(jk,ji)
        end do
      end do
    end do
    !$OMP END PARALLEL DO

    deallocate(pgd2)

  end subroutine fft3dvar_kij

  subroutine ngfft( n )
    implicit none

    ! Arguments:
    integer, intent(inout) :: n

    ! Locals:
    integer, parameter :: l = 3
    integer, parameter :: m = 8
    integer, parameter :: k(l) = (/2, 3, 5/)
    integer :: i, j

    if ( n.le.m ) n = m + 1

    n = n - 1
    outer: do
      n = n + 1
      i = n

      middle: do

        inner: do j = 1, l

          if( mod(i,k(j)) == 0 ) then
            i = i/k(j)

            if ( i /= 1 ) then
              cycle middle
            else
              exit outer
            end if
          end if

        end do inner

        cycle outer
      end do middle

    end do outer
  end subroutine ngfft

end module globalSpectralTransform_mod
