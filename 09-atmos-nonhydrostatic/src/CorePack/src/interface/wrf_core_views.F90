module wrf_core_views
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_NOT_INITIALIZED, &
                              wrf_core_status_set
  implicit none
  private

  type, public :: wrf_core_state_view_type
    real, pointer :: u_1(:,:,:) => null()
    real, pointer :: u_2(:,:,:) => null()
    real, pointer :: v_1(:,:,:) => null()
    real, pointer :: v_2(:,:,:) => null()
    real, pointer :: w_1(:,:,:) => null()
    real, pointer :: w_2(:,:,:) => null()
    real, pointer :: t_1(:,:,:) => null()
    real, pointer :: t_2(:,:,:) => null()
    real, pointer :: ph_1(:,:,:) => null()
    real, pointer :: ph_2(:,:,:) => null()
    real, pointer :: mu_1(:,:) => null()
    real, pointer :: mu_2(:,:) => null()
  end type wrf_core_state_view_type

  type, public :: wrf_core_flux_view_type
    real, pointer :: ru(:,:,:) => null()
    real, pointer :: rv(:,:,:) => null()
    real, pointer :: rw(:,:,:) => null()
    real, pointer :: ww(:,:,:) => null()
    real, pointer :: ru_m(:,:,:) => null()
    real, pointer :: rv_m(:,:,:) => null()
    real, pointer :: ww_m(:,:,:) => null()
    real, pointer :: muu(:,:) => null()
    real, pointer :: muv(:,:) => null()
    real, pointer :: mut(:,:) => null()
    real, pointer :: muts(:,:) => null()
    real, pointer :: mudf(:,:) => null()
  end type wrf_core_flux_view_type

  type, public :: wrf_core_diagnostic_view_type
    real, pointer :: p(:,:,:) => null()
    real, pointer :: pb(:,:,:) => null()
    real, pointer :: al(:,:,:) => null()
    real, pointer :: alb(:,:,:) => null()
    real, pointer :: alt(:,:,:) => null()
    real, pointer :: phb(:,:,:) => null()
    real, pointer :: php(:,:,:) => null()
    real, pointer :: cqu(:,:,:) => null()
    real, pointer :: cqv(:,:,:) => null()
    real, pointer :: cqw(:,:,:) => null()
  end type wrf_core_diagnostic_view_type

  type, public :: wrf_core_tendency_view_type
    real, pointer :: ru_tend(:,:,:) => null()
    real, pointer :: rv_tend(:,:,:) => null()
    real, pointer :: rw_tend(:,:,:) => null()
    real, pointer :: t_tend(:,:,:) => null()
    real, pointer :: ph_tend(:,:,:) => null()
    real, pointer :: mu_tend(:,:) => null()
    real, pointer :: u_save(:,:,:) => null()
    real, pointer :: v_save(:,:,:) => null()
    real, pointer :: w_save(:,:,:) => null()
    real, pointer :: t_save(:,:,:) => null()
    real, pointer :: ph_save(:,:,:) => null()
    real, pointer :: mu_save(:,:) => null()
  end type wrf_core_tendency_view_type

  type, public :: wrf_core_scalar_view_type
    real, pointer :: scalar(:,:,:,:) => null()
    real, pointer :: scalar_old(:,:,:,:) => null()
    real, pointer :: scalar_tend(:,:,:,:) => null()
    real, pointer :: advect_tend(:,:,:) => null()
    real, pointer :: h_tendency(:,:,:) => null()
    real, pointer :: z_tendency(:,:,:) => null()
    integer :: first_index = 0
    integer :: last_index = -1
  end type wrf_core_scalar_view_type

  type, public :: wrf_core_metric_view_type
    real, pointer :: c1h(:) => null()
    real, pointer :: c2h(:) => null()
    real, pointer :: c1f(:) => null()
    real, pointer :: c2f(:) => null()
    real, pointer :: c3h(:) => null()
    real, pointer :: c4h(:) => null()
    real, pointer :: c3f(:) => null()
    real, pointer :: c4f(:) => null()
    real, pointer :: fnm(:) => null()
    real, pointer :: fnp(:) => null()
    real, pointer :: dnw(:) => null()
    real, pointer :: rdnw(:) => null()
    real, pointer :: rdn(:) => null()
    real, pointer :: znu(:) => null()
    real, pointer :: msfux(:,:) => null()
    real, pointer :: msfuy(:,:) => null()
    real, pointer :: msfvx(:,:) => null()
    real, pointer :: msfvx_inv(:,:) => null()
    real, pointer :: msfvy(:,:) => null()
    real, pointer :: msftx(:,:) => null()
    real, pointer :: msfty(:,:) => null()
    real :: rdx = 0.0
    real :: rdy = 0.0
  end type wrf_core_metric_view_type

  type, public :: wrf_core_rhs_domain_view_type
    real, pointer :: rthften(:,:,:) => null()
    real, pointer :: h_diabatic(:,:,:) => null()
    real, pointer :: t_init(:,:,:) => null()
    real, pointer :: xkmh(:,:,:) => null()
    real, pointer :: xkhh(:,:,:) => null()
    real, pointer :: mub(:,:) => null()
    real, pointer :: ht(:,:) => null()
    real, pointer :: clat(:,:) => null()
    real, pointer :: f(:,:) => null()
    real, pointer :: e(:,:) => null()
    real, pointer :: sina(:,:) => null()
    real, pointer :: cosa(:,:) => null()
    real, pointer :: u_base(:) => null()
    real, pointer :: v_base(:) => null()
    real, pointer :: t_base(:) => null()
    real, pointer :: qv_base(:) => null()
    real, pointer :: z_base(:) => null()
  end type wrf_core_rhs_domain_view_type

  type, public :: wrf_core_views_type
    type(wrf_core_state_view_type) :: state
    type(wrf_core_flux_view_type) :: flux
    type(wrf_core_diagnostic_view_type) :: diagnostic
    type(wrf_core_tendency_view_type) :: tendency
    type(wrf_core_scalar_view_type) :: moist
    type(wrf_core_scalar_view_type) :: scalar
    type(wrf_core_metric_view_type) :: metric
    type(wrf_core_rhs_domain_view_type) :: rhs
    logical :: bound = .false.
  end type wrf_core_views_type

  public :: wrf_core_views_clear
  public :: wrf_core_views_validate

contains

  subroutine wrf_core_views_clear(views)
    type(wrf_core_views_type), intent(out) :: views

    views = wrf_core_views_type()
  end subroutine wrf_core_views_clear

  subroutine wrf_core_views_validate(views, status)
    type(wrf_core_views_type), intent(in) :: views
    type(wrf_core_status_type), intent(out) :: status

    if (.not. views%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'WRF core data views are not bound')
    else
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine wrf_core_views_validate

end module wrf_core_views
