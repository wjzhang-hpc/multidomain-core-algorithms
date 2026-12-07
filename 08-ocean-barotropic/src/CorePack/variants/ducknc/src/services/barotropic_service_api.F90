module barotropic_service_api
  use barotropic_kinds,only:rk,ik
  use barotropic_context,only:barotropic_context_type
  use barotropic_views,only:barotropic_grid_view_type,barotropic_state_view_type,barotropic_coupling_view_type
  use barotropic_status,only:barotropic_status_type
  implicit none
  private
  integer(ik),parameter,public::BARO_RHO_POINT=1_ik,BARO_U_POINT=2_ik,BARO_V_POINT=3_ik
  abstract interface
    subroutine wetdry_if(ctx,grid,state,coupling,status)
      import::barotropic_context_type,barotropic_grid_view_type,barotropic_state_view_type,barotropic_coupling_view_type,barotropic_status_type
      type(barotropic_context_type),intent(in)::ctx
      type(barotropic_grid_view_type),intent(in)::grid
      type(barotropic_state_view_type),intent(inout)::state
      type(barotropic_coupling_view_type),intent(inout)::coupling
      type(barotropic_status_type),intent(inout)::status
    end subroutine

    subroutine exchange_2d_if(ctx,lbi,ubi,lbj,ubj,field,location,status)
      import::rk,ik,barotropic_context_type,barotropic_status_type
      type(barotropic_context_type),intent(in)::ctx
      integer(ik),intent(in)::lbi,ubi,lbj,ubj
      real(rk),intent(inout),contiguous::field(:,:)
      integer(ik),intent(in)::location
      type(barotropic_status_type),intent(inout)::status
    end subroutine
    subroutine mp_exchange_2d_if(ctx,lbi,ubi,lbj,ubj,field1,field2,field3,status)
      import::rk,ik,barotropic_context_type,barotropic_status_type
      type(barotropic_context_type),intent(in)::ctx
      integer(ik),intent(in)::lbi,ubi,lbj,ubj
      real(rk),intent(inout),contiguous::field1(:,:)
      real(rk),intent(inout),contiguous,optional::field2(:,:),field3(:,:)
      type(barotropic_status_type),intent(inout)::status
    end subroutine
    subroutine zeta_boundary_if(ctx,zeta,status)
      import::rk,barotropic_context_type,barotropic_status_type
      type(barotropic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::zeta(:,:,:)
      type(barotropic_status_type),intent(inout)::status
    end subroutine
    subroutine velocity_boundary_if(ctx,ubar,vbar,zeta,status)
      import::rk,barotropic_context_type,barotropic_status_type
      type(barotropic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::ubar(:,:,:),vbar(:,:,:),zeta(:,:,:)
      type(barotropic_status_type),intent(inout)::status
    end subroutine
    subroutine set_duv_bc_if(ctx,grid,state,drhs,duon,dvom,status)
      import::rk,barotropic_context_type,barotropic_grid_view_type,barotropic_state_view_type,barotropic_status_type
      type(barotropic_context_type),intent(in)::ctx
      type(barotropic_grid_view_type),intent(in)::grid
      type(barotropic_state_view_type),intent(in)::state
      real(rk),intent(in),contiguous::drhs(:,:)
      real(rk),intent(inout),contiguous::duon(:,:),dvom(:,:)
      type(barotropic_status_type),intent(inout)::status
    end subroutine
    subroutine obc_flux_if(ctx,grid,state,status)
      import::barotropic_context_type,barotropic_grid_view_type,barotropic_state_view_type,barotropic_status_type
      type(barotropic_context_type),intent(in)::ctx
      type(barotropic_grid_view_type),intent(in)::grid
      type(barotropic_state_view_type),intent(inout)::state
      type(barotropic_status_type),intent(inout)::status
    end subroutine
  end interface
  type,public::barotropic_services_type
    procedure(wetdry_if),pointer,nopass::update_wetdry=>null()
    procedure(exchange_2d_if),pointer,nopass::exchange_2d=>null()
    procedure(mp_exchange_2d_if),pointer,nopass::mp_exchange_2d=>null()
    procedure(zeta_boundary_if),pointer,nopass::apply_zeta_boundary=>null()
    procedure(velocity_boundary_if),pointer,nopass::apply_u_boundary=>null()
    procedure(velocity_boundary_if),pointer,nopass::apply_v_boundary=>null()
    procedure(set_duv_bc_if),pointer,nopass::set_duv_boundary_flux=>null()
    procedure(obc_flux_if),pointer,nopass::apply_obc_volume_flux=>null()
  contains
    procedure::valid=>services_valid
  end type
contains
  logical function services_valid(this)
    class(barotropic_services_type),intent(in)::this
    services_valid=associated(this%update_wetdry).and.associated(this%exchange_2d).and.associated(this%mp_exchange_2d).and. &
      associated(this%apply_zeta_boundary).and.associated(this%apply_u_boundary).and. &
      associated(this%apply_v_boundary).and.associated(this%set_duv_boundary_flux).and. &
      associated(this%apply_obc_volume_flux)
  end function
end module barotropic_service_api
