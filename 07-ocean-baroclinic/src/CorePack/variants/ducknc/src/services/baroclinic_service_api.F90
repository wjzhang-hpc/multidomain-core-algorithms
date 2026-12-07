module baroclinic_service_api
  use baroclinic_kinds,only:rk,ik
  use baroclinic_context,only:baroclinic_context_type
  use baroclinic_status,only:baroclinic_status_type
  implicit none
  private
  abstract interface
    subroutine exchange_2d_interface(ctx,field,status)
      import::rk,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::field(:,:)
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
    subroutine exchange_3d_interface(ctx,field,status)
      import::rk,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::field(:,:,:)
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
    subroutine exchange_4d_interface(ctx,field,status)
      import::rk,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::field(:,:,:,:)
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
    subroutine boundary_3d_interface(ctx,field,location,status)
      import::rk,ik,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::field(:,:,:)
      integer(ik),intent(in)::location
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
    subroutine momentum_boundaries_interface(ctx,u,v,status)
      import::rk,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::u(:,:,:,:),v(:,:,:,:)
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
    subroutine tracer_boundary_interface(ctx,field,tracer_index,time_index,status)
      import::rk,ik,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::field(:,:,:,:,:)
      integer(ik),intent(in)::tracer_index,time_index
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
    subroutine exchange_momentum_interface(ctx,u,v,huon,hvom,ubar,vbar,status)
      import::rk,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::u(:,:,:),v(:,:,:),huon(:,:,:),hvom(:,:,:)
      real(rk),intent(inout),contiguous::ubar(:,:,:),vbar(:,:,:)
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
    subroutine exchange_tracers_interface(ctx,field,time_index,status)
      import::rk,ik,baroclinic_context_type,baroclinic_status_type
      type(baroclinic_context_type),intent(in)::ctx
      real(rk),intent(inout),contiguous::field(:,:,:,:,:)
      integer(ik),intent(in)::time_index
      type(baroclinic_status_type),intent(inout)::status
    end subroutine
  end interface
  type,public::baroclinic_services_type
    procedure(exchange_3d_interface),pointer,nopass::periodic_3d=>null()
    procedure(exchange_2d_interface),pointer,nopass::exchange_2d=>null()
    procedure(exchange_3d_interface),pointer,nopass::exchange_3d=>null()
    procedure(exchange_4d_interface),pointer,nopass::exchange_4d=>null()
    procedure(boundary_3d_interface),pointer,nopass::apply_boundary_3d=>null()
    procedure(momentum_boundaries_interface),pointer,nopass::apply_momentum_boundaries=>null()
    procedure(tracer_boundary_interface),pointer,nopass::apply_tracer_boundary=>null()
    procedure(exchange_momentum_interface),pointer,nopass::exchange_momentum=>null()
    procedure(exchange_tracers_interface),pointer,nopass::exchange_tracers=>null()
  contains
    procedure::valid=>services_valid
  end type
contains
  logical function services_valid(this)
    class(baroclinic_services_type),intent(in)::this
    services_valid=associated(this%exchange_2d).and.associated(this%exchange_3d).and. &
      associated(this%exchange_4d).and.associated(this%apply_boundary_3d).and. &
      associated(this%apply_momentum_boundaries).and.associated(this%apply_tracer_boundary).and. &
      associated(this%exchange_momentum).and.associated(this%exchange_tracers)
  end function
end module baroclinic_service_api
