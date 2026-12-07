module barotropic_views
  use barotropic_kinds,only:rk
  implicit none
  private
  type,public::barotropic_grid_view_type
    real(rk),pointer,contiguous::fomn(:,:)=>null(),h(:,:)=>null()
    real(rk),pointer,contiguous::om_u(:,:)=>null(),om_v(:,:)=>null()
    real(rk),pointer,contiguous::on_u(:,:)=>null(),on_v(:,:)=>null()
    real(rk),pointer,contiguous::omn(:,:)=>null(),pm(:,:)=>null(),pn(:,:)=>null()
    real(rk),pointer,contiguous::pmon_r(:,:)=>null(),pnom_r(:,:)=>null()
    real(rk),pointer,contiguous::pmon_p(:,:)=>null(),pnom_p(:,:)=>null()
    real(rk),pointer,contiguous::om_r(:,:)=>null(),on_r(:,:)=>null()
    real(rk),pointer,contiguous::om_p(:,:)=>null(),on_p(:,:)=>null()
    real(rk),pointer,contiguous::pmask(:,:)=>null()
    real(rk),pointer,contiguous::rmask(:,:)=>null()
    real(rk),pointer,contiguous::umask(:,:)=>null()
    real(rk),pointer,contiguous::vmask(:,:)=>null()
    real(rk),pointer,contiguous::pmask_full(:,:)=>null()
    real(rk),pointer,contiguous::rmask_full(:,:)=>null()
    real(rk),pointer,contiguous::umask_full(:,:)=>null()
    real(rk),pointer,contiguous::vmask_full(:,:)=>null()
    real(rk),pointer,contiguous::pmask_wet(:,:)=>null()
    real(rk),pointer,contiguous::rmask_wet(:,:)=>null()
    real(rk),pointer,contiguous::umask_wet(:,:)=>null()
    real(rk),pointer,contiguous::vmask_wet(:,:)=>null()
    real(rk),pointer,contiguous::rmask_wet_avg(:,:)=>null()
  contains
    procedure::valid=>grid_valid
  end type
  type,public::barotropic_state_view_type
    real(rk),pointer,contiguous::ubar(:,:,:)=>null(),vbar(:,:,:)=>null(),zeta(:,:,:)=>null()
    real(rk),pointer,contiguous::rubar(:,:,:)=>null(),rvbar(:,:,:)=>null(),rzeta(:,:,:)=>null()
    real(rk),pointer,contiguous::bh(:,:)=>null()
    real(rk),pointer,contiguous::qsp(:,:)=>null()
    real(rk),pointer,contiguous::zetaw(:,:)=>null()
    real(rk),pointer,contiguous::ubar_stokes(:,:)=>null()
    real(rk),pointer,contiguous::vbar_stokes(:,:)=>null()
  contains
    procedure::valid=>state_valid
  end type
  type,public::barotropic_coupling_view_type
    real(rk),pointer,contiguous::rho_a(:,:)=>null(),rho_s(:,:)=>null()
    real(rk),pointer,contiguous::du_avg1(:,:)=>null(),du_avg2(:,:)=>null()
    real(rk),pointer,contiguous::dv_avg1(:,:)=>null(),dv_avg2(:,:)=>null()
    real(rk),pointer,contiguous::zt_avg1(:,:)=>null()
    real(rk),pointer,contiguous::rufrc(:,:)=>null(),rvfrc(:,:)=>null()
  contains
    procedure::valid=>coupling_valid
  end type
  type,public::barotropic_mixing_view_type
    real(rk),pointer,contiguous::visc2_p(:,:)=>null(),visc2_r(:,:)=>null()
    real(rk),pointer,contiguous::rurol2d(:,:)=>null()
    real(rk),pointer,contiguous::rvrol2d(:,:)=>null()
    real(rk),pointer,contiguous::rubrk2d(:,:)=>null()
    real(rk),pointer,contiguous::rvbrk2d(:,:)=>null()
    real(rk),pointer,contiguous::rukvf2d(:,:)=>null()
    real(rk),pointer,contiguous::rvkvf2d(:,:)=>null()
  contains
    procedure::valid=>mixing_valid
  end type
  type,public::barotropic_tendency_view_type
    real(rk),pointer,contiguous::ru(:,:,:,:)=>null(),rv(:,:,:,:)=>null()
  contains
    procedure::valid=>tendency_valid
  end type
  type,public::barotropic_climatology_view_type
    real(rk),pointer,contiguous::m2nudgcof(:,:)=>null()
    real(rk),pointer,contiguous::ubarclm(:,:)=>null(),vbarclm(:,:)=>null()
  end type
  type,public::barotropic_diagnostics_view_type
    real(rk),pointer,contiguous::u2wrk(:,:,:)=>null(),v2wrk(:,:,:)=>null()
    real(rk),pointer,contiguous::rubar(:,:,:,:)=>null(),rvbar(:,:,:,:)=>null()
    real(rk),pointer,contiguous::u2int(:,:,:)=>null(),v2int(:,:,:)=>null()
    real(rk),pointer,contiguous::rufrc(:,:,:,:)=>null(),rvfrc(:,:,:,:)=>null()
  contains
    procedure::valid=>diagnostics_valid
  end type
  type,public::barotropic_source_view_type
    integer,pointer,contiguous::isrc(:)=>null(),jsrc(:)=>null()
    real(rk),pointer,contiguous::direction(:)=>null(),qbar(:)=>null()
  contains
    procedure::count=>source_count
  end type
contains
  logical function grid_valid(this)
    class(barotropic_grid_view_type),intent(in)::this
    grid_valid=associated(this%h).and.associated(this%pm).and.associated(this%pn).and. &
      associated(this%fomn).and.associated(this%om_u).and.associated(this%om_v).and. &
      associated(this%on_u).and.associated(this%on_v).and.associated(this%omn)
  end function
  logical function state_valid(this)
    class(barotropic_state_view_type),intent(in)::this
    state_valid=associated(this%ubar).and.associated(this%vbar).and.associated(this%zeta).and. &
      associated(this%rubar).and.associated(this%rvbar).and.associated(this%rzeta)
  end function
  logical function coupling_valid(this)
    class(barotropic_coupling_view_type),intent(in)::this
    coupling_valid=associated(this%rho_a).and.associated(this%rho_s).and. &
      associated(this%du_avg1).and.associated(this%du_avg2).and. &
      associated(this%dv_avg1).and.associated(this%dv_avg2).and. &
      associated(this%zt_avg1).and.associated(this%rufrc).and.associated(this%rvfrc)
  end function
  logical function mixing_valid(this)
    class(barotropic_mixing_view_type),intent(in)::this
    mixing_valid=associated(this%visc2_p).and.associated(this%visc2_r)
  end function
  logical function tendency_valid(this)
    class(barotropic_tendency_view_type),intent(in)::this
    tendency_valid=associated(this%ru).and.associated(this%rv)
  end function
  logical function diagnostics_valid(this)
    class(barotropic_diagnostics_view_type),intent(in)::this
    diagnostics_valid=associated(this%u2wrk).and.associated(this%v2wrk).and. &
      associated(this%rubar).and.associated(this%rvbar).and. &
      associated(this%u2int).and.associated(this%v2int).and. &
      associated(this%rufrc).and.associated(this%rvfrc)
  end function
  integer function source_count(this)
    class(barotropic_source_view_type),intent(in)::this
    if(associated(this%isrc))then;source_count=size(this%isrc);else;source_count=0;end if
  end function
end module barotropic_views
