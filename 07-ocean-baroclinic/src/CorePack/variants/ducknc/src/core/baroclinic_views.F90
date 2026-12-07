module baroclinic_views
  use baroclinic_kinds, only : rk
  implicit none
  private
  type, public :: baroclinic_grid_view_type
    real(rk), pointer, contiguous :: pm(:,:) => null(), pn(:,:) => null()
    real(rk), pointer, contiguous :: omn(:,:) => null(), fomn(:,:) => null()
    real(rk), pointer, contiguous :: om_u(:,:) => null(), om_v(:,:) => null()
    real(rk), pointer, contiguous :: on_u(:,:) => null(), on_v(:,:) => null()
    real(rk), pointer, contiguous :: om_p(:,:) => null(), om_r(:,:) => null()
    real(rk), pointer, contiguous :: on_p(:,:) => null(), on_r(:,:) => null()
    real(rk), pointer, contiguous :: pmon_p(:,:) => null(), pmon_r(:,:) => null()
    real(rk), pointer, contiguous :: pnom_p(:,:) => null(), pnom_r(:,:) => null()
    real(rk), pointer, contiguous :: h(:,:) => null()
    real(rk), pointer, contiguous :: rmask(:,:) => null()
    real(rk), pointer, contiguous :: umask(:,:) => null(), vmask(:,:) => null()
    real(rk), pointer, contiguous :: hz(:,:,:) => null()
    real(rk), pointer, contiguous :: z_r(:,:,:) => null(), z_w(:,:,:) => null()
    real(rk),pointer,contiguous::umask_wet(:,:)=>null()
    real(rk),pointer,contiguous::vmask_wet(:,:)=>null()
    real(rk),pointer,contiguous::pmask(:,:)=>null()
    real(rk),pointer,contiguous::pmask_wet(:,:)=>null()
    real(rk),pointer,contiguous::rmask_wet(:,:)=>null()
  contains
    procedure :: valid => grid_valid
  end type baroclinic_grid_view_type

  type, public :: baroclinic_state_view_type
    real(rk), pointer, contiguous :: zeta(:,:,:) => null()
    real(rk), pointer, contiguous :: ubar(:,:,:) => null(), vbar(:,:,:) => null()
    real(rk), pointer, contiguous :: u(:,:,:,:) => null(), v(:,:,:,:) => null()
    real(rk), pointer, contiguous :: tracer(:,:,:,:,:) => null()
    real(rk), pointer, contiguous :: rho(:,:,:) => null()
    real(rk), pointer, contiguous :: w(:,:,:) => null()
    real(rk), pointer, contiguous :: huon(:,:,:) => null(), hvom(:,:,:) => null()
    real(rk),pointer,contiguous::w_stokes(:,:,:)=>null()
    real(rk),pointer,contiguous::zetat(:,:)=>null()
    real(rk),pointer,contiguous::u_stokes(:,:,:)=>null()
    real(rk),pointer,contiguous::v_stokes(:,:,:)=>null()
    real(rk),pointer,contiguous::ubar_stokes(:,:)=>null()
    real(rk),pointer,contiguous::vbar_stokes(:,:)=>null()
  contains
    procedure :: valid => state_valid
  end type baroclinic_state_view_type

  type, public :: baroclinic_forcing_view_type
    real(rk), pointer, contiguous :: bustr(:,:) => null(), bvstr(:,:) => null()
    real(rk), pointer, contiguous :: sustr(:,:) => null(), svstr(:,:) => null()
    real(rk), pointer, contiguous :: btflx(:,:,:) => null(), stflx(:,:,:) => null()
    real(rk),pointer,contiguous::rustr3d(:,:,:)=>null()
    real(rk),pointer,contiguous::rvstr3d(:,:,:)=>null()
  contains
    procedure :: valid => forcing_valid
  end type baroclinic_forcing_view_type

  type, public :: baroclinic_mixing_view_type
    real(rk), pointer, contiguous :: akt(:,:,:,:) => null()
    real(rk), pointer, contiguous :: akv(:,:,:) => null()
    real(rk), pointer, contiguous :: dakt_dz(:,:,:) => null()
    real(rk), pointer, contiguous :: visc2_p(:,:) => null(), visc2_r(:,:) => null()
  contains
    procedure :: valid => mixing_valid
  end type baroclinic_mixing_view_type

  type, public :: baroclinic_tendency_view_type
    real(rk), pointer, contiguous :: ru(:,:,:,:) => null(), rv(:,:,:,:) => null()
    real(rk), pointer, contiguous :: rufrc(:,:) => null(), rvfrc(:,:) => null()
  contains
    procedure :: valid => tendency_valid
  end type baroclinic_tendency_view_type

  type, public :: baroclinic_climatology_view_type
    real(rk), pointer, contiguous :: m3nudgcof(:,:,:) => null()
    real(rk), pointer, contiguous :: uclm(:,:,:) => null()
    real(rk), pointer, contiguous :: vclm(:,:,:) => null()
    real(rk), pointer, contiguous :: tnudgcof(:,:,:,:) => null()
    real(rk), pointer, contiguous :: tclm(:,:,:,:) => null()
  contains
    procedure :: valid => climatology_valid
  end type baroclinic_climatology_view_type

  type, public :: baroclinic_diagnostics_view_type
    real(rk), pointer, contiguous :: ru_force(:,:,:,:) => null()
    real(rk), pointer, contiguous :: rv_force(:,:,:,:) => null()
    real(rk), pointer, contiguous :: ru(:,:,:,:,:) => null()
    real(rk), pointer, contiguous :: rv(:,:,:,:,:) => null()
    real(rk), pointer, contiguous :: u2_work(:,:,:) => null()
    real(rk), pointer, contiguous :: v2_work(:,:,:) => null()
    real(rk), pointer, contiguous :: u2_integral(:,:,:) => null()
    real(rk), pointer, contiguous :: v2_integral(:,:,:) => null()
    real(rk), pointer, contiguous :: u3_work(:,:,:,:) => null()
    real(rk), pointer, contiguous :: v3_work(:,:,:,:) => null()
    real(rk), pointer, contiguous :: tracer_work(:,:,:,:,:) => null()
  contains
    procedure :: valid => diagnostics_valid
  end type baroclinic_diagnostics_view_type

  type, public :: baroclinic_transport_view_type
    real(rk), pointer, contiguous :: du_avg1(:,:) => null(), dv_avg1(:,:) => null()
    real(rk), pointer, contiguous :: du_avg2(:,:) => null(), dv_avg2(:,:) => null()
  contains
    procedure :: valid => transport_valid
  end type baroclinic_transport_view_type

  type, public :: baroclinic_source_view_type
    integer, pointer, contiguous :: isrc(:) => null(), jsrc(:) => null()
    real(rk), pointer, contiguous :: direction(:) => null(), transport(:,:) => null()
    real(rk), pointer, contiguous :: tracer_value(:,:,:) => null()
  contains
    procedure :: valid => source_valid
    procedure :: count => source_count
  end type baroclinic_source_view_type
contains
  logical function grid_valid(this)
    class(baroclinic_grid_view_type), intent(in) :: this
    grid_valid=associated(this%pm).and.associated(this%pn).and. &
               associated(this%hz).and.associated(this%z_r).and.associated(this%z_w)
  end function grid_valid
  logical function state_valid(this)
    class(baroclinic_state_view_type), intent(in) :: this
    state_valid=associated(this%u).and.associated(this%v).and. &
                associated(this%tracer).and.associated(this%w).and. &
                associated(this%huon).and.associated(this%hvom)
  end function state_valid
  logical function forcing_valid(this)
    class(baroclinic_forcing_view_type), intent(in) :: this
    forcing_valid=associated(this%bustr).and.associated(this%bvstr).and. &
                  associated(this%sustr).and.associated(this%svstr).and. &
                  associated(this%btflx).and.associated(this%stflx)
  end function forcing_valid
  logical function mixing_valid(this)
    class(baroclinic_mixing_view_type), intent(in) :: this
    mixing_valid=associated(this%akt).and.associated(this%akv)
  end function mixing_valid
  logical function tendency_valid(this)
    class(baroclinic_tendency_view_type), intent(in) :: this
    tendency_valid=associated(this%ru).and.associated(this%rv).and. &
                   associated(this%rufrc).and.associated(this%rvfrc)
  end function tendency_valid
  logical function climatology_valid(this)
    class(baroclinic_climatology_view_type), intent(in) :: this
    climatology_valid=associated(this%m3nudgcof).and.associated(this%uclm).and. &
                      associated(this%vclm)
  end function climatology_valid
  logical function diagnostics_valid(this)
    class(baroclinic_diagnostics_view_type), intent(in) :: this
    diagnostics_valid=associated(this%ru_force).and.associated(this%rv_force).and. &
                      associated(this%ru).and.associated(this%rv)
  end function diagnostics_valid
  logical function transport_valid(this)
    class(baroclinic_transport_view_type), intent(in) :: this
    transport_valid=associated(this%du_avg1).and.associated(this%dv_avg1).and. &
                    associated(this%du_avg2).and.associated(this%dv_avg2)
  end function transport_valid
  logical function source_valid(this)
    class(baroclinic_source_view_type), intent(in) :: this
    source_valid=associated(this%isrc).and.associated(this%jsrc).and. &
                 associated(this%direction).and.associated(this%transport)
  end function source_valid
  integer function source_count(this)
    class(baroclinic_source_view_type), intent(in) :: this
    if(associated(this%isrc))then; source_count=size(this%isrc); else; source_count=0; end if
  end function source_count
end module baroclinic_views
