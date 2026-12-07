module baroclinic_context
  use baroclinic_kinds, only : rk, ik
  implicit none
  private
  type, public :: baroclinic_bounds_type
    integer(ik) :: lbi=0, ubi=-1, lbj=0, ubj=-1
    integer(ik) :: istr=0, iend=-1, jstr=0, jend=-1
    integer(ik) :: istr_b=0, iend_b=-1, jstr_b=0, jend_b=-1
    integer(ik) :: istr_p=0, iend_p=-1, jstr_p=0, jend_p=-1
    integer(ik) :: istr_r=0, iend_r=-1, jstr_r=0, jend_r=-1
    integer(ik) :: istr_t=0, iend_t=-1, jstr_t=0, jend_t=-1
    integer(ik) :: istr_u=0, jstr_v=0
    integer(ik) :: istr_m3=0, istr_m2=0, istr_m1=0
    integer(ik) :: istr_u_m2=0, istr_u_m1=0
    integer(ik) :: iend_p1=0, iend_p2=0, iend_p2i=0, iend_p3=0
    integer(ik) :: jstr_m3=0, jstr_m2=0, jstr_m1=0
    integer(ik) :: jstr_v_m2=0, jstr_v_m1=0
    integer(ik) :: jend_p1=0, jend_p2=0, jend_p2i=0, jend_p3=0
    integer(ik) :: imin_s=0, imax_s=-1, jmin_s=0, jmax_s=-1
    integer(ik) :: nghost=0
  contains
    procedure :: valid => bounds_valid
  end type baroclinic_bounds_type

  type, public :: baroclinic_config_type
    integer(ik)::ndm3d=0,lm=0
    real(rk)::cc1=0,cc2=0,cc3=0
    integer(ik) :: nlev=0
    integer(ik) :: ntracer=0
    integer(ik) :: nactive_tracer=0
    integer(ik) :: ndm2d=0
    integer(ik) :: ndt=0
    integer(ik) :: mm=0
    real(rk) :: dt=0.0_rk
    real(rk) :: gravity=9.81_rk
    real(rk) :: rho0=1025.0_rk
    real(rk) :: gamma=0.25_rk
    real(rk) :: lambda=0.0_rk
    logical :: ew_periodic=.false.
    logical :: ns_periodic=.false.
    logical :: composite_grid=.false.
    logical :: enable_sources=.false.
    logical :: enable_diagnostics=.false.
    logical :: enable_mpdata=.false.
    logical :: enable_hsimt=.false.
    logical :: enable_m3_nudging=.false.
    logical :: enable_vertical_sources=.false.
  end type baroclinic_config_type

  type, public :: baroclinic_advection_scheme_type
    logical :: centered2=.false., centered4=.false., akima4=.false.
    logical :: upstream3=.false., split_u3=.false., splines=.false.
    logical :: hsimt=.false., mpdata=.false.
  end type baroclinic_advection_scheme_type

  type, public :: baroclinic_topology_type
    logical :: western_edge=.false., eastern_edge=.false.
    logical :: southern_edge=.false., northern_edge=.false.
    logical :: composite_west=.false., composite_east=.false.
    logical :: composite_south=.false., composite_north=.false.
  end type baroclinic_topology_type

  type, public :: baroclinic_diag_index_type
    integer(ik) :: m3pgrd=0, m3fcor=0, m3xadv=0, m3yadv=0
    integer(ik) :: m3hadv=0, m3vadv=0
    integer(ik) :: m3xvis=0, m3yvis=0, m3hvis=0, m3vvis=0, m3rate=0
    integer(ik) :: m2pgrd=0, m2fcor=0, m2xadv=0, m2yadv=0
    integer(ik) :: m2hadv=0, m2xvis=0, m2yvis=0, m2hvis=0
    integer(ik) :: m2sstr=0, m2bstr=0
    integer(ik) :: m2rate=0
    integer(ik) :: itxadv=0, ityadv=0, ithadv=0
    integer(ik) :: itvadv=0, itvdif=0, itrate=0
    integer(ik)::m2hjvf=0
    integer(ik)::m2kvrf=0
    integer(ik)::m2wbrk=0
    integer(ik)::m2wrol=0
    integer(ik)::m3hjvf=0
    integer(ik)::m3kvrf=0
    integer(ik)::m3vjvf=0
    integer(ik)::m3wbrk=0
    integer(ik)::m3wrol=0
  end type baroclinic_diag_index_type

  type, public :: baroclinic_context_type
    type(baroclinic_bounds_type) :: bounds
    type(baroclinic_config_type) :: config
    type(baroclinic_topology_type) :: topology
    type(baroclinic_diag_index_type) :: diag
    type(baroclinic_advection_scheme_type), allocatable :: hadvection(:)
    type(baroclinic_advection_scheme_type), allocatable :: vadvection(:)
    logical, allocatable :: tracer_source(:), tracer_climatology(:), tracer_nudging(:)
    integer(ik) :: step=0
    integer(ik) :: first_step=0
    integer(ik) :: nrhs=1
    integer(ik) :: nstp=1
    integer(ik) :: nnew=1
    integer(ik) :: predictor_corrector=0
    integer(ik) :: grid_id=0
    integer(ik) :: tile_id=0
  contains
    procedure :: valid => context_valid
  end type baroclinic_context_type
contains
  logical function bounds_valid(this)
    class(baroclinic_bounds_type), intent(in) :: this
    bounds_valid = this%ubi >= this%lbi .and. this%ubj >= this%lbj .and. &
                   this%iend >= this%istr .and. this%jend >= this%jstr
  end function bounds_valid
  logical function context_valid(this)
    class(baroclinic_context_type), intent(in) :: this
    context_valid = this%bounds%valid() .and. this%config%nlev > 0 .and. &
                    this%config%ntracer > 0 .and. this%config%dt > 0.0_rk
  end function context_valid
end module baroclinic_context
