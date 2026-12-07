module wrf_core_scalar_views
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_INVALID_ARGUMENT, &
                              WRF_CORE_ERR_NOT_INITIALIZED, &
                              wrf_core_status_set
  implicit none
  private

  integer, parameter, public :: WRF_CORE_SCALAR_MOIST = 1
  integer, parameter, public :: WRF_CORE_SCALAR_GENERIC = 2
  integer, parameter, public :: WRF_CORE_SCALAR_CHEM = 3
  integer, parameter, public :: WRF_CORE_SCALAR_TRACER = 4
  integer, parameter, public :: WRF_CORE_SCALAR_TKE = 5

  type, public :: wrf_core_current_scalar_view_type
    real, pointer :: field(:,:,:) => null()
    integer :: family = 0
    integer :: species_index = 0
    logical :: moist_step = .false.
    logical :: bound = .false.
  end type wrf_core_current_scalar_view_type

  public :: wrf_core_current_scalar_view_bind
  public :: wrf_core_current_scalar_view_clear
  public :: wrf_core_current_scalar_view_validate

contains

  subroutine wrf_core_current_scalar_view_bind( &
       current, ims, ime, kms, kme, jms, jme, field, &
       family, species_index, moist_step, status)
    type(wrf_core_current_scalar_view_type), intent(out) :: current
    integer, intent(in) :: ims, ime, kms, kme, jms, jme
    integer, intent(in) :: family, species_index
    logical, intent(in) :: moist_step
    real, target, intent(inout) :: field(ims:ime,kms:kme,jms:jme)
    type(wrf_core_status_type), intent(out) :: status

    if (family < WRF_CORE_SCALAR_MOIST .or. &
        family > WRF_CORE_SCALAR_TKE .or. species_index < 1) then
      call wrf_core_status_set(status, WRF_CORE_ERR_INVALID_ARGUMENT, &
                               'Invalid current scalar family or index')
      return
    end if

    current%field => field
    current%family = family
    current%species_index = species_index
    current%moist_step = moist_step
    current%bound = .true.
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_current_scalar_view_bind

  subroutine wrf_core_current_scalar_view_clear(current)
    type(wrf_core_current_scalar_view_type), intent(out) :: current

    current = wrf_core_current_scalar_view_type()
  end subroutine wrf_core_current_scalar_view_clear

  subroutine wrf_core_current_scalar_view_validate(current, status)
    type(wrf_core_current_scalar_view_type), intent(in) :: current
    type(wrf_core_status_type), intent(out) :: status

    if (.not. current%bound .or. .not. associated(current%field)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Current scalar borrowed view is not bound')
    else
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine wrf_core_current_scalar_view_validate

end module wrf_core_scalar_views
