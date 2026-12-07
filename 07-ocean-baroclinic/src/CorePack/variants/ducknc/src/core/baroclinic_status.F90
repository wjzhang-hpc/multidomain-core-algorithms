module baroclinic_status
  use baroclinic_kinds, only : ik
  implicit none
  private
  integer(ik), parameter, public :: BCL_SUCCESS = 0_ik
  integer(ik), parameter, public :: BCL_INVALID_ARGUMENT = 1_ik
  integer(ik), parameter, public :: BCL_UNBOUND_VIEW = 2_ik
  integer(ik), parameter, public :: BCL_WORKSPACE_ERROR = 3_ik
  integer(ik), parameter, public :: BCL_SERVICE_ERROR = 4_ik
  integer(ik), parameter, public :: BCL_IO_ERROR = 5_ik
  integer(ik), parameter, public :: BCL_UNSUPPORTED_CONFIG = 6_ik

  type, public :: baroclinic_status_type
    integer(ik) :: code = BCL_SUCCESS
    character(len=256) :: message = ''
  contains
    procedure :: ok => status_ok
    procedure :: clear => status_clear
    procedure :: set => status_set
  end type baroclinic_status_type
contains
  logical function status_ok(this)
    class(baroclinic_status_type), intent(in) :: this
    status_ok = this%code == BCL_SUCCESS
  end function status_ok
  subroutine status_clear(this)
    class(baroclinic_status_type), intent(inout) :: this
    this%code = BCL_SUCCESS
    this%message = ''
  end subroutine status_clear
  subroutine status_set(this, code, message)
    class(baroclinic_status_type), intent(inout) :: this
    integer(ik), intent(in) :: code
    character(len=*), intent(in) :: message
    this%code = code
    this%message = message
  end subroutine status_set
end module baroclinic_status
