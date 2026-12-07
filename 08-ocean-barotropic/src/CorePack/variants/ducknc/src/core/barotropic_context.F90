module barotropic_context
  use barotropic_kinds, only : rk,ik
  implicit none
  private
  type, public :: barotropic_bounds_type
    integer(ik) :: lbi=0,ubi=-1,lbj=0,ubj=-1
    integer(ik) :: imin_s=0,imax_s=-1,jmin_s=0,jmax_s=-1
    integer(ik) :: istr=0,iend=-1,jstr=0,jend=-1
    integer(ik) :: istr_b=0,iend_b=-1,jstr_b=0,jend_b=-1
    integer(ik) :: istr_p=0,iend_p=-1,jstr_p=0,jend_p=-1
    integer(ik) :: istr_r=0,iend_r=-1,jstr_r=0,jend_r=-1
    integer(ik) :: istr_t=0,iend_t=-1,jstr_t=0,jend_t=-1
    integer(ik) :: istr_u=0,jstr_v=0
    integer(ik) :: istr_m3=0,istr_m2=0,istr_m1=0
    integer(ik) :: istr_u_m2=0,istr_u_m1=0
    integer(ik) :: iend_p1=0,iend_p2=0,iend_p2i=0,iend_p3=0
    integer(ik) :: jstr_m3=0,jstr_m2=0,jstr_m1=0
    integer(ik) :: jstr_v_m2=0,jstr_v_m1=0
    integer(ik) :: jend_p1=0,jend_p2=0,jend_p2i=0,jend_p3=0
  contains
    procedure :: valid => bounds_valid
  end type
  type, public :: barotropic_topology_type
    logical :: western_edge=.false.,eastern_edge=.false.
    logical :: southern_edge=.false.,northern_edge=.false.
    logical :: composite_west=.false.,composite_east=.false.
    logical :: composite_south=.false.,composite_north=.false.
  end type
  type, public :: barotropic_diag_index_type
    integer(ik) :: m2pgrd=0,m2fcor=0,m2xadv=0,m2yadv=0,m2hadv=0
    integer(ik)::m2hjvf=0
    integer(ik)::m2kvrf=0
    integer(ik)::m2wbrk=0
    integer(ik)::m2wrol=0
    integer(ik)::m2zbeh=0
    integer(ik)::m2zeta=0
    integer(ik)::m2zetw=0
    integer(ik)::m2zqsp=0
    integer(ik) :: m2xvis=0,m2yvis=0,m2hvis=0,m2sstr=0,m2bstr=0
  end type
  type, public :: barotropic_context_type
    integer(ik)::nlev=0
    real(rk)::dcrit=0.0_rk
    type(barotropic_bounds_type) :: bounds
    type(barotropic_topology_type) :: topology
    type(barotropic_diag_index_type) :: diag
    integer(ik) :: grid_id=0,tile_id=0
    integer(ik) :: krhs=1,kstp=1,knew=1,nstp=1,nnew=1
    integer(ik) :: iif=1,nfast=1,iic=1,ntfirst=1
    integer(ik) :: ndm2d=1,nghost=1
    real(rk) :: dtfast=0.0_rk,gravity=9.81_rk,rho0=1025.0_rk
    logical :: predictor_2d_step=.true.
    logical :: ew_periodic=.false.,ns_periodic=.false.
    logical :: volume_conservation=.false.
    logical :: enable_vertical_sources=.false.
    logical :: enable_momentum_sources=.false.
    logical :: enable_m2_nudging=.false.
    real(rk), allocatable :: weight(:,:)
  contains
    procedure :: valid => context_valid
  end type
contains
  logical function bounds_valid(this)
    class(barotropic_bounds_type),intent(in)::this
    bounds_valid=this%ubi>=this%lbi .and. this%ubj>=this%lbj .and. &
      this%iend>=this%istr .and. this%jend>=this%jstr .and. &
      this%imax_s>=this%imin_s .and. this%jmax_s>=this%jmin_s
  end function
  logical function context_valid(this)
    class(barotropic_context_type),intent(in)::this
    context_valid=this%bounds%valid().and.this%dtfast>0.0_rk.and. &
      this%nfast>0.and.this%ndm2d>1.and.allocated(this%weight)
  end function
end module barotropic_context
