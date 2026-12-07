module baroclinic_core_api
  use baroclinic_context, only : baroclinic_context_type
  use baroclinic_views
  use baroclinic_workspace, only : baroclinic_workspace_type
  use baroclinic_service_api, only : baroclinic_services_type
  use baroclinic_status, only : baroclinic_status_type
  use baroclinic_rhs_momentum_kernel, only : baroclinic_rhs_momentum
  use baroclinic_pre_step_kernel, only : baroclinic_pre_step
  use baroclinic_pressure_gradient_kernel, only : baroclinic_pressure_gradient
  use baroclinic_uv_mixing_kernel, only : baroclinic_uv_mixing
  use baroclinic_step_uv_kernel, only : baroclinic_step_uv
  use baroclinic_step_t_kernel, only : baroclinic_step_t
  implicit none
  private
  public :: baroclinic_run_pressure_gradient, baroclinic_run_rhs_momentum
  public :: baroclinic_run_pre_step
  public :: baroclinic_run_prepare
  public :: baroclinic_run_uv_mixing
  public :: baroclinic_run_step_uv, baroclinic_run_step_t
contains
  subroutine baroclinic_run_prepare(ctx,grid,state,forcing,mixing,tendency,climatology, &
                                    diagnostics,sources,workspace,services,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_forcing_view_type),intent(in)::forcing
    type(baroclinic_mixing_view_type),intent(in)::mixing
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_climatology_view_type),intent(in)::climatology
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_source_view_type),intent(in)::sources
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_services_type),intent(in)::services
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_pre_step(ctx,grid,state,forcing,mixing,tendency,diagnostics, &
                             sources,workspace,services,status)
    if(.not.status%ok())return
    call baroclinic_pressure_gradient(ctx,grid,state,tendency,diagnostics,workspace,status)
    if(.not.status%ok())return
    call baroclinic_rhs_momentum(ctx,grid,state,forcing,tendency,climatology, &
                                 diagnostics,workspace,status)
    if(.not.status%ok())return
    call baroclinic_uv_mixing(ctx,grid,state,mixing,tendency,diagnostics,workspace,status)
  end subroutine baroclinic_run_prepare

  subroutine baroclinic_run_pre_step(ctx,grid,state,forcing,mixing,tendency,diagnostics,sources,workspace,services,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_forcing_view_type),intent(in)::forcing
    type(baroclinic_mixing_view_type),intent(in)::mixing
    type(baroclinic_tendency_view_type),intent(in)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_source_view_type),intent(in)::sources
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_services_type),intent(in)::services
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_pre_step(ctx,grid,state,forcing,mixing,tendency,diagnostics,sources,workspace,services,status)
  end subroutine baroclinic_run_pre_step

  subroutine baroclinic_run_uv_mixing(ctx,grid,state,mixing,tendency,diagnostics,workspace,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_mixing_view_type),intent(in)::mixing
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_uv_mixing(ctx,grid,state,mixing,tendency,diagnostics,workspace,status)
  end subroutine baroclinic_run_uv_mixing

  subroutine baroclinic_run_pressure_gradient(ctx,grid,state,tendency,diagnostics,workspace,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(in)::state
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_pressure_gradient(ctx,grid,state,tendency,diagnostics,workspace,status)
  end subroutine baroclinic_run_pressure_gradient

  subroutine baroclinic_run_rhs_momentum(ctx,grid,state,forcing,tendency, &
                                         climatology,diagnostics,workspace,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(in)::state
    type(baroclinic_forcing_view_type),intent(in)::forcing
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_climatology_view_type),intent(in)::climatology
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_rhs_momentum(ctx,grid,state,forcing,tendency,climatology, &
                                 diagnostics,workspace,status)
  end subroutine baroclinic_run_rhs_momentum

  subroutine baroclinic_run_step_uv(ctx,grid,state,mixing,tendency,diagnostics, &
                                    transport,sources,workspace,services,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_mixing_view_type),intent(in)::mixing
    type(baroclinic_tendency_view_type),intent(inout)::tendency
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_transport_view_type),intent(in)::transport
    type(baroclinic_source_view_type),intent(in)::sources
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_services_type),intent(in)::services
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_step_uv(ctx,grid,state,mixing,tendency,diagnostics,transport, &
                            sources,workspace,services,status)
  end subroutine baroclinic_run_step_uv
  subroutine baroclinic_run_step_t(ctx,grid,state,mixing,diagnostics,climatology, &
                                   sources,workspace,services,status)
    type(baroclinic_context_type),intent(in)::ctx
    type(baroclinic_grid_view_type),intent(in)::grid
    type(baroclinic_state_view_type),intent(inout)::state
    type(baroclinic_mixing_view_type),intent(inout)::mixing
    type(baroclinic_diagnostics_view_type),intent(inout)::diagnostics
    type(baroclinic_climatology_view_type),intent(in)::climatology
    type(baroclinic_source_view_type),intent(in)::sources
    type(baroclinic_workspace_type),intent(inout),target::workspace
    type(baroclinic_services_type),intent(in)::services
    type(baroclinic_status_type),intent(inout)::status
    call baroclinic_step_t(ctx,grid,state,mixing,diagnostics,climatology,sources, &
                           workspace,services,status)
  end subroutine baroclinic_run_step_t
end module baroclinic_core_api
