module barotropic_serial_services
  use barotropic_kinds,only:rk,ik
  use barotropic_context,only:barotropic_context_type
  use barotropic_views,only:barotropic_grid_view_type,barotropic_state_view_type
  use barotropic_status,only:barotropic_status_type
  use barotropic_service_api,only:barotropic_services_type
  implicit none
  private
  public::barotropic_services_use_serial
contains
  subroutine barotropic_services_use_serial(services)
    type(barotropic_services_type),intent(out)::services
    services%exchange_2d=>serial_exchange_2d
    services%mp_exchange_2d=>serial_mp_exchange_2d
    services%apply_zeta_boundary=>serial_zeta_boundary
    services%apply_u_boundary=>serial_velocity_boundary
    services%apply_v_boundary=>serial_velocity_boundary
    services%set_duv_boundary_flux=>serial_set_duv
    services%apply_obc_volume_flux=>serial_obc_flux
  end subroutine
  subroutine serial_exchange_2d(ctx,lbi,ubi,lbj,ubj,field,location,status)
    type(barotropic_context_type),intent(in)::ctx
    integer(ik),intent(in)::lbi,ubi,lbj,ubj
    real(rk),intent(inout),contiguous::field(:,:)
    integer(ik),intent(in)::location
    type(barotropic_status_type),intent(inout)::status
  end subroutine
  subroutine serial_mp_exchange_2d(ctx,lbi,ubi,lbj,ubj,field1,field2,field3,status)
    type(barotropic_context_type),intent(in)::ctx
    integer(ik),intent(in)::lbi,ubi,lbj,ubj
    real(rk),intent(inout),contiguous::field1(:,:)
    real(rk),intent(inout),contiguous,optional::field2(:,:),field3(:,:)
    type(barotropic_status_type),intent(inout)::status
  end subroutine
  subroutine serial_zeta_boundary(ctx,zeta,status)
    type(barotropic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::zeta(:,:,:)
    type(barotropic_status_type),intent(inout)::status
  end subroutine
  subroutine serial_velocity_boundary(ctx,ubar,vbar,zeta,status)
    type(barotropic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::ubar(:,:,:),vbar(:,:,:),zeta(:,:,:)
    type(barotropic_status_type),intent(inout)::status
  end subroutine
  subroutine serial_set_duv(ctx,grid,state,drhs,duon,dvom,status)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(in)::state
    real(rk),intent(in),contiguous::drhs(:,:)
    real(rk),intent(inout),contiguous::duon(:,:),dvom(:,:)
    type(barotropic_status_type),intent(inout)::status
  end subroutine
  subroutine serial_obc_flux(ctx,grid,state,status)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state
    type(barotropic_status_type),intent(inout)::status
  end subroutine
end module barotropic_serial_services
