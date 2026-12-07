module wrf_core_scalar_workspace
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_NOT_INITIALIZED, &
                              wrf_core_status_set
  implicit none
  private

  type, public :: wrf_core_scalar_workspace_type
    real, pointer :: scalar_old(:,:,:) => null()
    real, pointer :: scalar_tend(:,:,:) => null()
    real, pointer :: advect_tend(:,:,:) => null()
    real, pointer :: h_tendency(:,:,:) => null()
    real, pointer :: z_tendency(:,:,:) => null()
    real, pointer :: rqvften(:,:,:) => null()
    real, pointer :: wwe(:,:,:) => null()
    real, pointer :: wwi(:,:,:) => null()
    logical :: bound = .false.
  end type wrf_core_scalar_workspace_type

  public :: wrf_core_scalar_workspace_bind
  public :: wrf_core_scalar_workspace_clear
  public :: wrf_core_scalar_workspace_validate

contains

  subroutine wrf_core_scalar_workspace_bind( &
       workspace, ims, ime, kms, kme, jms, jme, &
       scalar_old, scalar_tend, advect_tend, &
       h_tendency, z_tendency, rqvften, wwe, wwi, status)
    type(wrf_core_scalar_workspace_type), intent(out) :: workspace
    integer, intent(in) :: ims, ime, kms, kme, jms, jme
    real, target, intent(inout) :: scalar_old(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: scalar_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: advect_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: h_tendency(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: z_tendency(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: rqvften(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: wwe(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: wwi(ims:ime,kms:kme,jms:jme)
    type(wrf_core_status_type), intent(out) :: status

    workspace%scalar_old => scalar_old
    workspace%scalar_tend => scalar_tend
    workspace%advect_tend => advect_tend
    workspace%h_tendency => h_tendency
    workspace%z_tendency => z_tendency
    workspace%rqvften => rqvften
    workspace%wwe => wwe
    workspace%wwi => wwi
    workspace%bound = .true.
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_scalar_workspace_bind

  subroutine wrf_core_scalar_workspace_clear(workspace)
    type(wrf_core_scalar_workspace_type), intent(out) :: workspace

    workspace = wrf_core_scalar_workspace_type()
  end subroutine wrf_core_scalar_workspace_clear

  subroutine wrf_core_scalar_workspace_validate(workspace, status)
    type(wrf_core_scalar_workspace_type), intent(in) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. workspace%bound .or. &
        .not. associated(workspace%scalar_old) .or. &
        .not. associated(workspace%scalar_tend) .or. &
        .not. associated(workspace%advect_tend) .or. &
        .not. associated(workspace%h_tendency) .or. &
        .not. associated(workspace%z_tendency) .or. &
        .not. associated(workspace%rqvften) .or. &
        .not. associated(workspace%wwe) .or. &
        .not. associated(workspace%wwi)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Scalar workspace is not fully bound')
    else
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine wrf_core_scalar_workspace_validate

end module wrf_core_scalar_workspace
