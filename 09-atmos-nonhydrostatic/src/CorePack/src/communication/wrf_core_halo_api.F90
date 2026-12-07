module wrf_core_halo_api
  use wrf_core_context, only : wrf_core_context_type
  use wrf_core_views, only : wrf_core_views_type, &
                             wrf_core_scalar_view_type
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_ERR_NOT_IMPLEMENTED, &
                              wrf_core_status_set
  implicit none
  private

  public :: wrf_core_halo_rhs_prepare
  public :: wrf_core_halo_rhs_finish
  public :: wrf_core_halo_acoustic_uv
  public :: wrf_core_halo_acoustic_prho
  public :: wrf_core_halo_scalar_prepare
  public :: wrf_core_halo_scalar_finish

contains

  subroutine wrf_core_halo_rhs_prepare(ctx, views, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_status_type), intent(out) :: status
    call wrf_core_status_set(status, WRF_CORE_ERR_NOT_IMPLEMENTED, &
         'RHS preparation must run in the original solve_em sequence')
  end subroutine wrf_core_halo_rhs_prepare

  subroutine wrf_core_halo_rhs_finish(ctx, views, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_status_type), intent(out) :: status
    call wrf_core_status_set(status, WRF_CORE_ERR_NOT_IMPLEMENTED, &
         'No direct post-rk_tendency RHS halo exists in solve_em')
  end subroutine wrf_core_halo_rhs_finish

  subroutine wrf_core_halo_acoustic_uv(ctx, views, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_status_type), intent(out) :: status
    call halo_not_implemented(status)
  end subroutine wrf_core_halo_acoustic_uv

  subroutine wrf_core_halo_acoustic_prho(ctx, views, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_status_type), intent(out) :: status
    call halo_not_implemented(status)
  end subroutine wrf_core_halo_acoustic_prho

  subroutine wrf_core_halo_scalar_prepare(ctx, scalars, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_scalar_view_type), intent(inout) :: scalars
    type(wrf_core_status_type), intent(out) :: status
    call halo_not_implemented(status)
  end subroutine wrf_core_halo_scalar_prepare

  subroutine wrf_core_halo_scalar_finish(ctx, scalars, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_scalar_view_type), intent(inout) :: scalars
    type(wrf_core_status_type), intent(out) :: status
    call halo_not_implemented(status)
  end subroutine wrf_core_halo_scalar_finish

  subroutine halo_not_implemented(status)
    type(wrf_core_status_type), intent(out) :: status
    call wrf_core_status_set(status, WRF_CORE_ERR_NOT_IMPLEMENTED, &
                             'WRF Halo adapter is not implemented')
  end subroutine halo_not_implemented

end module wrf_core_halo_api
