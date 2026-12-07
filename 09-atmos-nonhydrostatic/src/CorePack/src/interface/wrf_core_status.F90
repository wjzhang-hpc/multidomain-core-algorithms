module wrf_core_status
  implicit none
  private

  integer, parameter, public :: WRF_CORE_SUCCESS = 0
  integer, parameter, public :: WRF_CORE_ERR_NOT_INITIALIZED = 1
  integer, parameter, public :: WRF_CORE_ERR_INVALID_ARGUMENT = 2
  integer, parameter, public :: WRF_CORE_ERR_NOT_IMPLEMENTED = 3

  type, public :: wrf_core_status_type
    integer :: code = WRF_CORE_SUCCESS
    character(len=256) :: message = ''
  end type wrf_core_status_type

  public :: wrf_core_status_clear
  public :: wrf_core_status_set
  public :: wrf_core_status_ok

contains

  subroutine wrf_core_status_clear(status)
    type(wrf_core_status_type), intent(out) :: status

    status%code = WRF_CORE_SUCCESS
    status%message = ''
  end subroutine wrf_core_status_clear

  subroutine wrf_core_status_set(status, code, message)
    type(wrf_core_status_type), intent(out) :: status
    integer, intent(in) :: code
    character(len=*), intent(in) :: message

    status%code = code
    status%message = message
  end subroutine wrf_core_status_set

  logical function wrf_core_status_ok(status)
    type(wrf_core_status_type), intent(in) :: status

    wrf_core_status_ok = status%code == WRF_CORE_SUCCESS
  end function wrf_core_status_ok

end module wrf_core_status
