module baroclinic_workspace
  use baroclinic_kinds, only : rk
  use baroclinic_context, only : baroclinic_context_type
  use baroclinic_status, only : baroclinic_status_type, BCL_WORKSPACE_ERROR
  implicit none
  private
  type, public :: baroclinic_workspace_type
    real(rk), allocatable :: line_0n(:,:,:), line_n(:,:,:)
    real(rk), allocatable :: plane(:,:,:), plane_aux(:,:,:)
    real(rk), allocatable :: volume(:,:,:,:)
    real(rk), allocatable :: diag_line(:,:)
    real(rk), allocatable :: line_i(:,:), line_j(:,:), vertical_line(:,:)
    real(rk), allocatable :: volume_0n(:,:,:,:)
    logical :: owned=.false.
  contains
    procedure :: allocate_for => workspace_allocate
    procedure :: clear => workspace_clear
    procedure :: valid => workspace_valid
  end type baroclinic_workspace_type
contains
  subroutine workspace_allocate(this, ctx, nplane, nvolume, status)
    class(baroclinic_workspace_type), intent(inout) :: this
    type(baroclinic_context_type), intent(in) :: ctx
    integer, intent(in), optional :: nplane, nvolume
    type(baroclinic_status_type), intent(inout) :: status
    integer :: np, nv, stat
    call status%clear(); call this%clear()
    if (.not.ctx%valid()) then
      call status%set(BCL_WORKSPACE_ERROR,'invalid context for workspace allocation'); return
    end if
    np=16; if (present(nplane)) np=nplane
    nv=8;  if (present(nvolume)) nv=nvolume
    allocate(this%line_0n(ctx%bounds%imin_s:ctx%bounds%imax_s, &
                          0:ctx%config%nlev,8),stat=stat)
    if(stat/=0)goto 900
    allocate(this%diag_line(ctx%bounds%imin_s:ctx%bounds%imax_s, &
                            1:max(1,ctx%config%ndm2d-1)),stat=stat)
    if(stat/=0)goto 900
    allocate(this%line_i(ctx%bounds%imin_s:ctx%bounds%imax_s,3),stat=stat)
    if(stat/=0)goto 900
    allocate(this%line_j(ctx%bounds%jmin_s:ctx%bounds%jmax_s,3),stat=stat)
    if(stat/=0)goto 900
    allocate(this%vertical_line(0:ctx%config%nlev,3),stat=stat)
    if(stat/=0)goto 900
    allocate(this%line_n(ctx%bounds%imin_s:ctx%bounds%imax_s, &
                         1:ctx%config%nlev,3),stat=stat)
    if(stat/=0)goto 900
    allocate(this%plane(ctx%bounds%imin_s:ctx%bounds%imax_s, &
                        ctx%bounds%jmin_s:ctx%bounds%jmax_s,np),stat=stat)
    if(stat/=0)goto 900
    allocate(this%plane_aux(ctx%bounds%imin_s:ctx%bounds%imax_s, &
                            ctx%bounds%jmin_s:ctx%bounds%jmax_s,np),stat=stat)
    if(stat/=0)goto 900
    nv=max(nv,2*ctx%config%ntracer+3)
    allocate(this%volume(ctx%bounds%imin_s:ctx%bounds%imax_s, &
                         ctx%bounds%jmin_s:ctx%bounds%jmax_s, &
                         ctx%config%nlev,nv),stat=stat)
    if(stat/=0)goto 900
    allocate(this%volume_0n(ctx%bounds%imin_s:ctx%bounds%imax_s, &
                            ctx%bounds%jmin_s:ctx%bounds%jmax_s, &
                            0:ctx%config%nlev,1),stat=stat)
    if(stat/=0)goto 900
    this%line_0n=0.0_rk; this%line_n=0.0_rk; this%diag_line=0.0_rk
    this%line_i=0.0_rk; this%line_j=0.0_rk; this%vertical_line=0.0_rk
    this%plane=0.0_rk
    this%plane_aux=0.0_rk; this%volume=0.0_rk; this%volume_0n=0.0_rk
    this%owned=.true.; return
900 continue
    call this%clear(); call status%set(BCL_WORKSPACE_ERROR,'workspace allocation failed')
  end subroutine workspace_allocate
  subroutine workspace_clear(this)
    class(baroclinic_workspace_type), intent(inout) :: this
    if(allocated(this%line_0n))deallocate(this%line_0n)
    if(allocated(this%line_n))deallocate(this%line_n)
    if(allocated(this%plane))deallocate(this%plane)
    if(allocated(this%plane_aux))deallocate(this%plane_aux)
    if(allocated(this%volume))deallocate(this%volume)
    if(allocated(this%diag_line))deallocate(this%diag_line)
    if(allocated(this%line_i))deallocate(this%line_i)
    if(allocated(this%line_j))deallocate(this%line_j)
    if(allocated(this%vertical_line))deallocate(this%vertical_line)
    if(allocated(this%volume_0n))deallocate(this%volume_0n)
    this%owned=.false.
  end subroutine workspace_clear
  logical function workspace_valid(this)
    class(baroclinic_workspace_type), intent(in) :: this
    workspace_valid=allocated(this%line_0n).and.allocated(this%line_n).and. &
                    allocated(this%diag_line).and.allocated(this%line_i).and. &
                    allocated(this%line_j).and.allocated(this%vertical_line).and. &
                    allocated(this%volume_0n).and.allocated(this%plane).and. &
                    allocated(this%plane_aux).and.allocated(this%volume)
  end function workspace_valid
end module baroclinic_workspace
