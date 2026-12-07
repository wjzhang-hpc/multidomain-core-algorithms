module wrf_core_api
  use module_domain, only : domain
  use module_configure, only : grid_config_rec_type
  use wrf_core_context, only : wrf_core_context_type
  use wrf_core_workspace, only : wrf_core_workspace_type, &
                                 wrf_core_workspace_bind, &
                                 wrf_core_rhs_workspace_bind, &
                                 wrf_core_workspace_clear, &
                                 wrf_core_workspace_validate
  use wrf_core_acoustic_workspace, only : &
       wrf_core_acoustic_workspace_type, &
       wrf_core_acoustic_workspace_bind, &
       wrf_core_acoustic_workspace_clear
  use wrf_core_scalar_views, only : &
       wrf_core_current_scalar_view_type, &
       WRF_CORE_SCALAR_MOIST, WRF_CORE_SCALAR_GENERIC, &
       WRF_CORE_SCALAR_CHEM, WRF_CORE_SCALAR_TRACER, &
       WRF_CORE_SCALAR_TKE, &
       wrf_core_current_scalar_view_bind, &
       wrf_core_current_scalar_view_clear
  use wrf_core_scalar_workspace, only : &
       wrf_core_scalar_workspace_type, &
       wrf_core_scalar_workspace_bind, &
       wrf_core_scalar_workspace_clear
  use wrf_core_views, only : wrf_core_views_type, &
                             wrf_core_scalar_view_type, &
                             wrf_core_rhs_domain_view_type
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_ERR_INVALID_ARGUMENT, &
                              wrf_core_status_set
  use wrf_core_adapter, only : wrf_core_adapter_bind, &
                               wrf_core_adapter_unbind
  use wrf_rhs_kernel, only : wrf_core_rhs_kernel
  use wrf_acoustic_kernel, only : wrf_core_acoustic_calc_p_rho, &
                                  wrf_core_acoustic_advance_uv, &
                                  wrf_core_acoustic_advance_mu_t, &
                                  wrf_core_acoustic_advance_w
  use wrf_scalar_kernel, only : wrf_core_scalar_kernel, &
                                wrf_core_scalar_pd_preupdate, &
                                wrf_core_scalar_tendency, &
                                wrf_core_scalar_update
  implicit none
  private

  public :: wrf_core_context_type
  public :: wrf_core_views_type
  public :: wrf_core_scalar_view_type
  public :: wrf_core_rhs_domain_view_type
  public :: wrf_core_status_type
  public :: wrf_core_workspace_type
  public :: wrf_core_workspace_bind
  public :: wrf_core_workspace_clear
  public :: wrf_core_workspace_validate
  public :: wrf_core_acoustic_workspace_type
  public :: wrf_core_acoustic_workspace_bind
  public :: wrf_core_acoustic_workspace_clear
  public :: wrf_core_current_scalar_view_type
  public :: wrf_core_scalar_workspace_type
  public :: WRF_CORE_SCALAR_MOIST
  public :: WRF_CORE_SCALAR_GENERIC
  public :: WRF_CORE_SCALAR_CHEM
  public :: WRF_CORE_SCALAR_TRACER
  public :: WRF_CORE_SCALAR_TKE
  public :: wrf_core_initialize
  public :: wrf_core_finalize
  public :: wrf_core_run_rhs
  public :: wrf_core_run_rhs_borrowed
  public :: wrf_core_acoustic_calc_p_rho
  public :: wrf_core_run_acoustic_calc_p_rho_borrowed
  public :: wrf_core_acoustic_advance_uv
  public :: wrf_core_run_acoustic_advance_uv_borrowed
  public :: wrf_core_acoustic_advance_mu_t
  public :: wrf_core_run_acoustic_advance_mu_t_borrowed
  public :: wrf_core_acoustic_advance_w
  public :: wrf_core_run_acoustic_advance_w_borrowed
  public :: wrf_core_scalar_pd_preupdate
  public :: wrf_core_scalar_tendency
  public :: wrf_core_scalar_update
  public :: wrf_core_run_scalar_pd_preupdate_borrowed
  public :: wrf_core_run_scalar_tendency_borrowed
  public :: wrf_core_run_scalar_update_borrowed
  public :: wrf_core_run_scalar

contains

  subroutine wrf_core_initialize(grid, config_flags, rk_step, dt_rk, &
                                 dts_rk, ctx, views, status)
    type(domain), intent(inout) :: grid
    type(grid_config_rec_type), intent(in) :: config_flags
    integer, intent(in) :: rk_step
    real, intent(in) :: dt_rk
    real, intent(in) :: dts_rk
    type(wrf_core_context_type), intent(out) :: ctx
    type(wrf_core_views_type), intent(out) :: views
    type(wrf_core_status_type), intent(out) :: status

    call wrf_core_adapter_bind(grid, config_flags, rk_step, dt_rk, &
                               dts_rk, ctx, views, status)
  end subroutine wrf_core_initialize

  subroutine wrf_core_finalize(ctx, views, status)
    type(wrf_core_context_type), intent(out) :: ctx
    type(wrf_core_views_type), intent(out) :: views
    type(wrf_core_status_type), intent(out) :: status

    call wrf_core_adapter_unbind(ctx, views, status)
  end subroutine wrf_core_finalize

  subroutine wrf_core_run_rhs(ctx, views, workspace, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_workspace_type), intent(inout) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    call wrf_core_rhs_kernel(ctx, views, workspace, status)
  end subroutine wrf_core_run_rhs

  subroutine wrf_core_run_rhs_borrowed(ctx, views, tile, &
                                       rw_tend, ph_tend, t_tend, &
                                       ru_tendf, rv_tendf, rw_tendf, &
                                       ph_tendf, t_tendf, mu_tend, &
                                       w_save, ph_save, mu_save, &
                                       wwe, wwi, cqu, cqv, cqw, &
                                       max_vert_cfl_tmp, &
                                       max_horiz_cfl_tmp, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile
    real, target, intent(inout) :: rw_tend(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: ph_tend(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: t_tend(ctx%ims:ctx%ime, &
                                          ctx%kms:ctx%kme, &
                                          ctx%jms:ctx%jme)
    real, target, intent(inout) :: ru_tendf(ctx%ims:ctx%ime, &
                                            ctx%kms:ctx%kme, &
                                            ctx%jms:ctx%jme)
    real, target, intent(inout) :: rv_tendf(ctx%ims:ctx%ime, &
                                            ctx%kms:ctx%kme, &
                                            ctx%jms:ctx%jme)
    real, target, intent(inout) :: rw_tendf(ctx%ims:ctx%ime, &
                                            ctx%kms:ctx%kme, &
                                            ctx%jms:ctx%jme)
    real, target, intent(inout) :: ph_tendf(ctx%ims:ctx%ime, &
                                            ctx%kms:ctx%kme, &
                                            ctx%jms:ctx%jme)
    real, target, intent(inout) :: t_tendf(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: mu_tend(ctx%ims:ctx%ime, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: w_save(ctx%ims:ctx%ime, &
                                          ctx%kms:ctx%kme, &
                                          ctx%jms:ctx%jme)
    real, target, intent(inout) :: ph_save(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: mu_save(ctx%ims:ctx%ime, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwe(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwi(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqu(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqv(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqw(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: max_vert_cfl_tmp(1:ctx%num_tiles)
    real, target, intent(inout) :: max_horiz_cfl_tmp(1:ctx%num_tiles)
    type(wrf_core_status_type), intent(out) :: status

    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_workspace_type) :: workspace

    if (tile < 1 .or. tile > ctx%num_tiles) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid borrowed RHS tile index')
      return
    end if

    tile_ctx = ctx
    tile_ctx%active_tile = tile
    tile_ctx%its = ctx%tile_i_start(tile)
    tile_ctx%ite = ctx%tile_i_end(tile)
    tile_ctx%jts = ctx%tile_j_start(tile)
    tile_ctx%jte = ctx%tile_j_end(tile)
    tile_ctx%kts = ctx%kps
    tile_ctx%kte = ctx%kpe

    call wrf_core_rhs_workspace_bind(workspace, &
         ctx%ims, ctx%ime, ctx%kms, ctx%kme, ctx%jms, ctx%jme, &
         ctx%num_tiles, rw_tend, ph_tend, t_tend, &
         ru_tendf, rv_tendf, rw_tendf, ph_tendf, t_tendf, mu_tend, &
         w_save, ph_save, mu_save, wwe, wwi, cqu, cqv, cqw, &
         max_vert_cfl_tmp, max_horiz_cfl_tmp, status)
    if (status%code /= 0) return

    workspace%ru_tend => views%tendency%ru_tend
    workspace%rv_tend => views%tendency%rv_tend
    call wrf_core_rhs_kernel(tile_ctx, views, workspace, status)
    call wrf_core_workspace_clear(workspace)
  end subroutine wrf_core_run_rhs_borrowed

  subroutine wrf_core_run_acoustic_calc_p_rho_borrowed( &
       ctx, views, tile, acoustic_iteration, &
       ww1, t_2save, muave, a, alpha, gamma, c2a, pm1, &
       cqu, cqv, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile
    integer, intent(in) :: acoustic_iteration
    real, target, intent(inout) :: ww1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: t_2save(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: muave(ctx%ims:ctx%ime, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: a(ctx%ims:ctx%ime, &
                                     ctx%kms:ctx%kme, &
                                     ctx%jms:ctx%jme)
    real, target, intent(inout) :: alpha(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: gamma(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: c2a(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: pm1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqu(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqv(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    type(wrf_core_status_type), intent(out) :: status

    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_acoustic_workspace_type) :: workspace

    if (tile < 1 .or. tile > ctx%num_tiles) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid borrowed acoustic tile index')
      return
    end if

    tile_ctx = ctx
    tile_ctx%active_tile = tile
    tile_ctx%acoustic_iteration = acoustic_iteration
    tile_ctx%its = ctx%tile_i_start(tile)
    tile_ctx%ite = ctx%tile_i_end(tile)
    tile_ctx%jts = ctx%tile_j_start(tile)
    tile_ctx%jte = ctx%tile_j_end(tile)
    tile_ctx%kts = ctx%kps
    tile_ctx%kte = ctx%kpe

    call wrf_core_acoustic_workspace_bind( &
         workspace, ctx%ims, ctx%ime, ctx%kms, ctx%kme, &
         ctx%jms, ctx%jme, ww1, t_2save, muave, &
         a, alpha, gamma, c2a, pm1, cqu, cqv, status)
    if (status%code /= 0) return

    call wrf_core_acoustic_calc_p_rho(tile_ctx, views, workspace, status)
    call wrf_core_acoustic_workspace_clear(workspace)
  end subroutine wrf_core_run_acoustic_calc_p_rho_borrowed

  subroutine wrf_core_run_acoustic_advance_uv_borrowed( &
       ctx, views, tile, ww1, t_2save, muave, &
       a, alpha, gamma, c2a, pm1, cqu, cqv, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile
    real, target, intent(inout) :: ww1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: t_2save(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: muave(ctx%ims:ctx%ime, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: a(ctx%ims:ctx%ime, &
                                     ctx%kms:ctx%kme, &
                                     ctx%jms:ctx%jme)
    real, target, intent(inout) :: alpha(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: gamma(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: c2a(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: pm1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqu(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqv(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    type(wrf_core_status_type), intent(out) :: status

    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_acoustic_workspace_type) :: workspace

    if (tile < 1 .or. tile > ctx%num_tiles) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid borrowed advance_uv tile index')
      return
    end if

    tile_ctx = ctx
    tile_ctx%active_tile = tile
    tile_ctx%its = ctx%tile_i_start(tile)
    tile_ctx%ite = ctx%tile_i_end(tile)
    tile_ctx%jts = ctx%tile_j_start(tile)
    tile_ctx%jte = ctx%tile_j_end(tile)
    tile_ctx%kts = ctx%kps
    tile_ctx%kte = ctx%kpe

    call wrf_core_acoustic_workspace_bind( &
         workspace, ctx%ims, ctx%ime, ctx%kms, ctx%kme, &
         ctx%jms, ctx%jme, ww1, t_2save, muave, &
         a, alpha, gamma, c2a, pm1, cqu, cqv, status)
    if (status%code /= 0) return

    call wrf_core_acoustic_advance_uv(tile_ctx, views, workspace, status)
    call wrf_core_acoustic_workspace_clear(workspace)
  end subroutine wrf_core_run_acoustic_advance_uv_borrowed

  subroutine wrf_core_run_acoustic_advance_mu_t_borrowed( &
       ctx, views, tile, acoustic_iteration, &
       ww1, t_2save, muave, a, alpha, gamma, c2a, pm1, &
       cqu, cqv, t_tend, mu_tend, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile
    integer, intent(in) :: acoustic_iteration
    real, target, intent(inout) :: ww1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: t_2save(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: muave(ctx%ims:ctx%ime, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: a(ctx%ims:ctx%ime, &
                                     ctx%kms:ctx%kme, &
                                     ctx%jms:ctx%jme)
    real, target, intent(inout) :: alpha(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: gamma(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: c2a(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: pm1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqu(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqv(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: t_tend(ctx%ims:ctx%ime, &
                                          ctx%kms:ctx%kme, &
                                          ctx%jms:ctx%jme)
    real, target, intent(inout) :: mu_tend(ctx%ims:ctx%ime, &
                                           ctx%jms:ctx%jme)
    type(wrf_core_status_type), intent(out) :: status

    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_acoustic_workspace_type) :: workspace

    if (tile < 1 .or. tile > ctx%num_tiles) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid borrowed advance_mu_t tile index')
      return
    end if

    tile_ctx = ctx
    tile_ctx%active_tile = tile
    tile_ctx%acoustic_iteration = acoustic_iteration
    tile_ctx%its = ctx%tile_i_start(tile)
    tile_ctx%ite = ctx%tile_i_end(tile)
    tile_ctx%jts = ctx%tile_j_start(tile)
    tile_ctx%jte = ctx%tile_j_end(tile)
    tile_ctx%kts = ctx%kps
    tile_ctx%kte = ctx%kpe

    call wrf_core_acoustic_workspace_bind( &
         workspace, ctx%ims, ctx%ime, ctx%kms, ctx%kme, &
         ctx%jms, ctx%jme, ww1, t_2save, muave, &
         a, alpha, gamma, c2a, pm1, cqu, cqv, status, &
         t_tend=t_tend, mu_tend=mu_tend)
    if (status%code /= 0) return

    call wrf_core_acoustic_advance_mu_t(tile_ctx, views, workspace, status)
    call wrf_core_acoustic_workspace_clear(workspace)
  end subroutine wrf_core_run_acoustic_advance_mu_t_borrowed

  subroutine wrf_core_run_acoustic_advance_w_borrowed( &
       ctx, views, tile, ww1, t_2save, muave, &
       a, alpha, gamma, c2a, pm1, cqu, cqv, &
       rw_tend, w_save, ph_save, ph_tend, cqw, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile
    real, target, intent(inout) :: ww1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: t_2save(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: muave(ctx%ims:ctx%ime, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: a(ctx%ims:ctx%ime, &
                                     ctx%kms:ctx%kme, &
                                     ctx%jms:ctx%jme)
    real, target, intent(inout) :: alpha(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: gamma(ctx%ims:ctx%ime, &
                                         ctx%kms:ctx%kme, &
                                         ctx%jms:ctx%jme)
    real, target, intent(inout) :: c2a(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: pm1(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqu(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqv(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    real, target, intent(inout) :: rw_tend(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: w_save(ctx%ims:ctx%ime, &
                                          ctx%kms:ctx%kme, &
                                          ctx%jms:ctx%jme)
    real, target, intent(inout) :: ph_save(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: ph_tend(ctx%ims:ctx%ime, &
                                           ctx%kms:ctx%kme, &
                                           ctx%jms:ctx%jme)
    real, target, intent(inout) :: cqw(ctx%ims:ctx%ime, &
                                       ctx%kms:ctx%kme, &
                                       ctx%jms:ctx%jme)
    type(wrf_core_status_type), intent(out) :: status

    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_acoustic_workspace_type) :: workspace

    if (tile < 1 .or. tile > ctx%num_tiles) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid borrowed advance_w tile index')
      return
    end if

    tile_ctx = ctx
    tile_ctx%active_tile = tile
    tile_ctx%its = ctx%tile_i_start(tile)
    tile_ctx%ite = ctx%tile_i_end(tile)
    tile_ctx%jts = ctx%tile_j_start(tile)
    tile_ctx%jte = ctx%tile_j_end(tile)
    tile_ctx%kts = ctx%kps
    tile_ctx%kte = ctx%kpe

    call wrf_core_acoustic_workspace_bind( &
         workspace, ctx%ims, ctx%ime, ctx%kms, ctx%kme, &
         ctx%jms, ctx%jme, ww1, t_2save, muave, &
         a, alpha, gamma, c2a, pm1, cqu, cqv, status, &
         rw_tend=rw_tend, w_save=w_save, ph_save=ph_save, &
         ph_tend=ph_tend, cqw=cqw)
    if (status%code /= 0) return

    call wrf_core_acoustic_advance_w(tile_ctx, views, workspace, status)
    call wrf_core_acoustic_workspace_clear(workspace)
  end subroutine wrf_core_run_acoustic_advance_w_borrowed

  subroutine wrf_core_run_scalar_pd_preupdate_borrowed( &
       ctx, views, tile, family, species_index, moist_step, &
       field, scalar_old, scalar_tend, advect_tend, &
       h_tendency, z_tendency, rqvften, wwe, wwi, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile, family, species_index
    logical, intent(in) :: moist_step
    real, target, intent(inout) :: field(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: scalar_old(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: scalar_tend(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: advect_tend(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: h_tendency(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: z_tendency(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: rqvften(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwe(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwi(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    type(wrf_core_status_type), intent(out) :: status
    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_current_scalar_view_type) :: current
    type(wrf_core_scalar_workspace_type) :: workspace

    call prepare_scalar_tile(ctx, tile, tile_ctx, status)
    if (status%code /= 0) return
    call wrf_core_current_scalar_view_bind( &
         current, ctx%ims, ctx%ime, ctx%kms, ctx%kme, ctx%jms, ctx%jme, &
         field, family, species_index, moist_step, status)
    if (status%code /= 0) return
    call wrf_core_scalar_workspace_bind( &
         workspace, ctx%ims, ctx%ime, ctx%kms, ctx%kme, ctx%jms, ctx%jme, &
         scalar_old, scalar_tend, advect_tend, h_tendency, z_tendency, &
         rqvften, wwe, wwi, status)
    if (status%code == 0) then
      call wrf_core_scalar_pd_preupdate(tile_ctx, views, current, workspace, status)
    end if
    call wrf_core_scalar_workspace_clear(workspace)
    call wrf_core_current_scalar_view_clear(current)
  end subroutine wrf_core_run_scalar_pd_preupdate_borrowed

  subroutine wrf_core_run_scalar_tendency_borrowed( &
       ctx, views, tile, family, species_index, moist_step, &
       adv_opt, tenddec, mix2_off, mix6_off, &
       field, scalar_old, scalar_tend, advect_tend, &
       h_tendency, z_tendency, rqvften, wwe, wwi, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile, family, species_index, adv_opt
    logical, intent(in) :: moist_step, tenddec, mix2_off, mix6_off
    real, target, intent(inout) :: field(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: scalar_old(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: scalar_tend(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: advect_tend(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: h_tendency(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: z_tendency(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: rqvften(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwe(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwi(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    type(wrf_core_status_type), intent(out) :: status
    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_current_scalar_view_type) :: current
    type(wrf_core_scalar_workspace_type) :: workspace

    call prepare_scalar_tile(ctx, tile, tile_ctx, status)
    if (status%code /= 0) return
    call wrf_core_current_scalar_view_bind( &
         current, ctx%ims, ctx%ime, ctx%kms, ctx%kme, ctx%jms, ctx%jme, &
         field, family, species_index, moist_step, status)
    if (status%code /= 0) return
    call wrf_core_scalar_workspace_bind( &
         workspace, ctx%ims, ctx%ime, ctx%kms, ctx%kme, ctx%jms, ctx%jme, &
         scalar_old, scalar_tend, advect_tend, h_tendency, z_tendency, &
         rqvften, wwe, wwi, status)
    if (status%code == 0) then
      call wrf_core_scalar_tendency(tile_ctx, views, current, workspace, &
                                    adv_opt, tenddec, mix2_off, mix6_off, status)
    end if
    call wrf_core_scalar_workspace_clear(workspace)
    call wrf_core_current_scalar_view_clear(current)
  end subroutine wrf_core_run_scalar_tendency_borrowed

  subroutine wrf_core_run_scalar_update_borrowed( &
       ctx, views, tile, family, species_index, moist_step, tenddec, &
       field, scalar_old, scalar_tend, advect_tend, &
       h_tendency, z_tendency, rqvften, wwe, wwi, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    integer, intent(in) :: tile, family, species_index
    logical, intent(in) :: moist_step, tenddec
    real, target, intent(inout) :: field(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: scalar_old(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: scalar_tend(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: advect_tend(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: h_tendency(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: z_tendency(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: rqvften(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwe(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    real, target, intent(inout) :: wwi(ctx%ims:ctx%ime,ctx%kms:ctx%kme,ctx%jms:ctx%jme)
    type(wrf_core_status_type), intent(out) :: status
    type(wrf_core_context_type) :: tile_ctx
    type(wrf_core_current_scalar_view_type) :: current
    type(wrf_core_scalar_workspace_type) :: workspace

    call prepare_scalar_tile(ctx, tile, tile_ctx, status)
    if (status%code /= 0) return
    call wrf_core_current_scalar_view_bind( &
         current, ctx%ims, ctx%ime, ctx%kms, ctx%kme, ctx%jms, ctx%jme, &
         field, family, species_index, moist_step, status)
    if (status%code /= 0) return
    call wrf_core_scalar_workspace_bind( &
         workspace, ctx%ims, ctx%ime, ctx%kms, ctx%kme, ctx%jms, ctx%jme, &
         scalar_old, scalar_tend, advect_tend, h_tendency, z_tendency, &
         rqvften, wwe, wwi, status)
    if (status%code == 0) then
      call wrf_core_scalar_update(tile_ctx, views, current, workspace, tenddec, status)
    end if
    call wrf_core_scalar_workspace_clear(workspace)
    call wrf_core_current_scalar_view_clear(current)
  end subroutine wrf_core_run_scalar_update_borrowed

  subroutine prepare_scalar_tile(ctx, tile, tile_ctx, status)
    type(wrf_core_context_type), intent(in) :: ctx
    integer, intent(in) :: tile
    type(wrf_core_context_type), intent(out) :: tile_ctx
    type(wrf_core_status_type), intent(out) :: status

    if (tile < 1 .or. tile > ctx%num_tiles) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid borrowed scalar tile index')
      return
    end if
    tile_ctx = ctx
    tile_ctx%active_tile = tile
    tile_ctx%its = ctx%tile_i_start(tile)
    tile_ctx%ite = ctx%tile_i_end(tile)
    tile_ctx%jts = ctx%tile_j_start(tile)
    tile_ctx%jte = ctx%tile_j_end(tile)
    tile_ctx%kts = ctx%kps
    tile_ctx%kte = ctx%kpe
    call wrf_core_status_set(status, 0, '')
  end subroutine prepare_scalar_tile

  subroutine wrf_core_run_scalar(ctx, views, scalars, moist_step, &
                                 adv_opt, status)
    type(wrf_core_context_type), intent(inout) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_scalar_view_type), intent(inout) :: scalars
    logical, intent(in) :: moist_step
    integer, intent(in) :: adv_opt
    type(wrf_core_status_type), intent(out) :: status

    call wrf_core_scalar_kernel(ctx, views, scalars, moist_step, &
                                adv_opt, status)
  end subroutine wrf_core_run_scalar

end module wrf_core_api
