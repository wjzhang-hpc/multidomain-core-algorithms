module barotropic_core_api
  use barotropic_context,only:barotropic_context_type
  use barotropic_views
  use barotropic_workspace,only:barotropic_workspace_type
  use barotropic_service_api,only:barotropic_services_type
  use barotropic_status,only:barotropic_status_type,BARO_INVALID_ARGUMENT,BARO_INVALID_VIEW,BARO_WORKSPACE_ERROR,BARO_SERVICE_ERROR
  use barotropic_transport_kernel,only:barotropic_prepare_transport
  use barotropic_surface_kernel,only:barotropic_advance_surface
  use barotropic_momentum_kernel,only:barotropic_advance_momentum
  implicit none
  private
  public::barotropic_run_fast_step
  public::barotropic_run_prepare_transport,barotropic_run_surface,barotropic_run_momentum
contains
  subroutine validate(ctx,grid,state,coupling,mixing,tendency,diagnostics,workspace,services,status)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(in)::state
    type(barotropic_coupling_view_type),intent(in)::coupling
    type(barotropic_mixing_view_type),intent(in)::mixing
    type(barotropic_tendency_view_type),intent(in)::tendency
    type(barotropic_diagnostics_view_type),intent(in)::diagnostics
    type(barotropic_workspace_type),intent(in)::workspace
    type(barotropic_services_type),intent(in)::services
    type(barotropic_status_type),intent(inout)::status
    call status%clear()
    if(.not.ctx%valid())then;call status%set(BARO_INVALID_ARGUMENT,'invalid barotropic context');return;end if
    if(.not.grid%valid().or..not.state%valid().or..not.coupling%valid().or. &
       .not.mixing%valid().or..not.tendency%valid().or..not.diagnostics%valid())then
      call status%set(BARO_INVALID_VIEW,'invalid barotropic data view');return
    end if
    if(.not.workspace%valid())then;call status%set(BARO_WORKSPACE_ERROR,'invalid barotropic workspace');return;end if
    if(.not.services%valid())then;call status%set(BARO_SERVICE_ERROR,'incomplete barotropic services');return;end if
  end subroutine
  subroutine barotropic_run_fast_step(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
    type(barotropic_context_type),intent(in)::ctx
    type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state
    type(barotropic_coupling_view_type),intent(inout)::coupling
    type(barotropic_mixing_view_type),intent(in)::mixing
    type(barotropic_tendency_view_type),intent(inout)::tendency
    type(barotropic_climatology_view_type),intent(in)::climatology
    type(barotropic_diagnostics_view_type),intent(inout)::diagnostics
    type(barotropic_source_view_type),intent(in)::sources
    type(barotropic_workspace_type),intent(inout),target::workspace
    type(barotropic_services_type),intent(in)::services
    type(barotropic_status_type),intent(inout)::status
    logical::active
    call validate(ctx,grid,state,coupling,mixing,tendency,diagnostics,workspace,services,status);if(.not.status%ok())return
    call barotropic_prepare_transport(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status,active)
    if(.not.status%ok().or..not.active)return
    call barotropic_advance_surface(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
    if(.not.status%ok())return
    call barotropic_advance_momentum(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
  end subroutine
  subroutine barotropic_run_prepare_transport(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,active,status)
    type(barotropic_context_type),intent(in)::ctx;type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state;type(barotropic_coupling_view_type),intent(inout)::coupling
    type(barotropic_mixing_view_type),intent(in)::mixing;type(barotropic_tendency_view_type),intent(inout)::tendency
    type(barotropic_climatology_view_type),intent(in)::climatology;type(barotropic_diagnostics_view_type),intent(inout)::diagnostics
    type(barotropic_source_view_type),intent(in)::sources;type(barotropic_workspace_type),intent(inout),target::workspace
    type(barotropic_services_type),intent(in)::services;logical,intent(out)::active
    type(barotropic_status_type),intent(inout)::status
    call barotropic_prepare_transport(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status,active)
  end subroutine
  subroutine barotropic_run_surface(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
    type(barotropic_context_type),intent(in)::ctx;type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state;type(barotropic_coupling_view_type),intent(inout)::coupling
    type(barotropic_mixing_view_type),intent(in)::mixing;type(barotropic_tendency_view_type),intent(inout)::tendency
    type(barotropic_climatology_view_type),intent(in)::climatology;type(barotropic_diagnostics_view_type),intent(inout)::diagnostics
    type(barotropic_source_view_type),intent(in)::sources;type(barotropic_workspace_type),intent(inout),target::workspace
    type(barotropic_services_type),intent(in)::services;type(barotropic_status_type),intent(inout)::status
    call barotropic_advance_surface(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
  end subroutine
  subroutine barotropic_run_momentum(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
    type(barotropic_context_type),intent(in)::ctx;type(barotropic_grid_view_type),intent(in)::grid
    type(barotropic_state_view_type),intent(inout)::state;type(barotropic_coupling_view_type),intent(inout)::coupling
    type(barotropic_mixing_view_type),intent(in)::mixing;type(barotropic_tendency_view_type),intent(inout)::tendency
    type(barotropic_climatology_view_type),intent(in)::climatology;type(barotropic_diagnostics_view_type),intent(inout)::diagnostics
    type(barotropic_source_view_type),intent(in)::sources;type(barotropic_workspace_type),intent(inout),target::workspace
    type(barotropic_services_type),intent(in)::services;type(barotropic_status_type),intent(inout)::status
    call barotropic_advance_momentum(ctx,grid,state,coupling,mixing,tendency,climatology,diagnostics,sources,workspace,services,status)
  end subroutine
end module barotropic_core_api
