module barotropic_status
  use barotropic_kinds, only : ik
  implicit none
  private
  integer(ik), parameter, public :: BARO_SUCCESS=0_ik
  integer(ik), parameter, public :: BARO_INVALID_ARGUMENT=1_ik
  integer(ik), parameter, public :: BARO_INVALID_VIEW=2_ik
  integer(ik), parameter, public :: BARO_WORKSPACE_ERROR=3_ik
  integer(ik), parameter, public :: BARO_SERVICE_ERROR=4_ik
  type, public :: barotropic_status_type
    integer(ik) :: code=BARO_SUCCESS
    character(len=256) :: message=''
  contains
    procedure :: clear => status_clear
    procedure :: set => status_set
    procedure :: ok => status_ok
  end type
contains
  subroutine status_clear(this)
    class(barotropic_status_type), intent(inout) :: this
    this%code=BARO_SUCCESS; this%message=''
  end subroutine
  subroutine status_set(this,code,message)
    class(barotropic_status_type), intent(inout) :: this
    integer(ik), intent(in) :: code
    character(len=*), intent(in) :: message
    this%code=code; this%message=message
  end subroutine
  logical function status_ok(this)
    class(barotropic_status_type), intent(in) :: this
    status_ok=this%code==BARO_SUCCESS
  end function
end module barotropic_status
