module wrf_core_boundary
  use wrf_core_context, only : wrf_core_context_type
  use wrf_core_views, only : wrf_core_views_type, &
                             wrf_core_scalar_view_type
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_ERR_NOT_IMPLEMENTED, &
                              wrf_core_status_set
  implicit none
  private

  public :: wrf_core_apply_rhs_boundary
  public :: wrf_core_apply_acoustic_boundary
  public :: wrf_core_apply_scalar_boundary

contains

  subroutine wrf_core_apply_rhs_boundary(ctx, views, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_status_type), intent(out) :: status
    call boundary_not_implemented(status)
  end subroutine wrf_core_apply_rhs_boundary

  subroutine wrf_core_apply_acoustic_boundary(ctx, views, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_views_type), intent(inout) :: views
    type(wrf_core_status_type), intent(out) :: status
    call boundary_not_implemented(status)
  end subroutine wrf_core_apply_acoustic_boundary

  subroutine wrf_core_apply_scalar_boundary(ctx, scalars, status)
    type(wrf_core_context_type), intent(in) :: ctx
    type(wrf_core_scalar_view_type), intent(inout) :: scalars
    type(wrf_core_status_type), intent(out) :: status
    call boundary_not_implemented(status)
  end subroutine wrf_core_apply_scalar_boundary

  subroutine boundary_not_implemented(status)
    type(wrf_core_status_type), intent(out) :: status
    call wrf_core_status_set(status, WRF_CORE_ERR_NOT_IMPLEMENTED, &
                             'WRF boundary adapter is not implemented')
  end subroutine boundary_not_implemented

end module wrf_core_boundary
