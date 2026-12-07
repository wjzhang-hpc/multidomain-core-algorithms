module baroclinic_serial_services
  use baroclinic_kinds,only:rk,ik
  use baroclinic_context,only:baroclinic_context_type
  use baroclinic_status,only:baroclinic_status_type
  use baroclinic_service_api,only:baroclinic_services_type
  implicit none
  private
  public::baroclinic_services_use_serial
contains
  subroutine baroclinic_services_use_serial(services)
    type(baroclinic_services_type),intent(out)::services
    services%exchange_2d=>serial_exchange_2d;services%exchange_3d=>serial_exchange_3d
    services%exchange_4d=>serial_exchange_4d;services%apply_boundary_3d=>serial_boundary_3d
    services%apply_momentum_boundaries=>serial_momentum_boundaries
    services%apply_tracer_boundary=>serial_tracer_boundary
    services%exchange_momentum=>serial_exchange_momentum
    services%exchange_tracers=>serial_exchange_tracers
  end subroutine
  subroutine serial_exchange_2d(ctx,field,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:)
    type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
  subroutine serial_exchange_3d(ctx,field,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:,:)
    type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
  subroutine serial_exchange_4d(ctx,field,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:,:,:)
    type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
  subroutine serial_boundary_3d(ctx,field,location,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:,:)
    integer(ik),intent(in)::location;type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
  subroutine serial_momentum_boundaries(ctx,u,v,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::u(:,:,:,:),v(:,:,:,:)
    type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
  subroutine serial_tracer_boundary(ctx,field,tracer_index,time_index,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:,:,:,:)
    integer(ik),intent(in)::tracer_index,time_index
    type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
  subroutine serial_exchange_momentum(ctx,u,v,huon,hvom,ubar,vbar,status)
    type(baroclinic_context_type),intent(in)::ctx
    real(rk),intent(inout),contiguous::u(:,:,:),v(:,:,:),huon(:,:,:),hvom(:,:,:)
    real(rk),intent(inout),contiguous::ubar(:,:,:),vbar(:,:,:)
    type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
  subroutine serial_exchange_tracers(ctx,field,time_index,status)
    type(baroclinic_context_type),intent(in)::ctx;real(rk),intent(inout),contiguous::field(:,:,:,:,:)
    integer(ik),intent(in)::time_index;type(baroclinic_status_type),intent(inout)::status;call status%clear()
  end subroutine
end module baroclinic_serial_services
