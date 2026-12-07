module wrf_core_workspace
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              WRF_CORE_ERR_NOT_INITIALIZED, &
                              wrf_core_status_set
  implicit none
  private

  type, public :: wrf_core_workspace_type
    real, pointer :: ru_tend(:,:,:) => null()
    real, pointer :: rv_tend(:,:,:) => null()
    real, pointer :: rw_tend(:,:,:) => null()
    real, pointer :: t_tend(:,:,:) => null()
    real, pointer :: ph_tend(:,:,:) => null()
    real, pointer :: mu_tend(:,:) => null()
    real, pointer :: ru_tendf(:,:,:) => null()
    real, pointer :: rv_tendf(:,:,:) => null()
    real, pointer :: rw_tendf(:,:,:) => null()
    real, pointer :: ph_tendf(:,:,:) => null()
    real, pointer :: t_tendf(:,:,:) => null()

    real, pointer :: wwe(:,:,:) => null()
    real, pointer :: wwi(:,:,:) => null()

    real, pointer :: w_save(:,:,:) => null()
    real, pointer :: ph_save(:,:,:) => null()
    real, pointer :: mu_save(:,:) => null()

    real, pointer :: cqu(:,:,:) => null()
    real, pointer :: cqv(:,:,:) => null()
    real, pointer :: cqw(:,:,:) => null()

    real, pointer :: scalar_old(:,:,:,:) => null()
    real, pointer :: scalar_tend(:,:,:,:) => null()
    real, pointer :: advect_tend(:,:,:) => null()
    real, pointer :: h_tendency(:,:,:) => null()
    real, pointer :: z_tendency(:,:,:) => null()

    real, pointer :: max_vert_cfl_tmp(:) => null()
    real, pointer :: max_horiz_cfl_tmp(:) => null()

    logical :: bound = .false.
  end type wrf_core_workspace_type

  public :: wrf_core_workspace_bind
  public :: wrf_core_rhs_workspace_bind
  public :: wrf_core_workspace_clear
  public :: wrf_core_workspace_validate

contains

  subroutine wrf_core_rhs_workspace_bind(workspace, &
                                         ims, ime, kms, kme, jms, jme, &
                                         num_tiles, &
                                         rw_tend, ph_tend, t_tend, &
                                         ru_tendf, rv_tendf, rw_tendf, &
                                         ph_tendf, t_tendf, mu_tend, &
                                         w_save, ph_save, mu_save, &
                                         wwe, wwi, cqu, cqv, cqw, &
                                         max_vert_cfl_tmp, &
                                         max_horiz_cfl_tmp, status)
    type(wrf_core_workspace_type), intent(out) :: workspace
    integer, intent(in) :: ims, ime, kms, kme, jms, jme, num_tiles
    real, target, intent(inout) :: rw_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: ph_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: t_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: ru_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: rv_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: rw_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: ph_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: t_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: mu_tend(ims:ime,jms:jme)
    real, target, intent(inout) :: w_save(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: ph_save(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: mu_save(ims:ime,jms:jme)
    real, target, intent(inout) :: wwe(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: wwi(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: cqu(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: cqv(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: cqw(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: max_vert_cfl_tmp(1:num_tiles)
    real, target, intent(inout) :: max_horiz_cfl_tmp(1:num_tiles)
    type(wrf_core_status_type), intent(out) :: status

    workspace%rw_tend => rw_tend
    workspace%ph_tend => ph_tend
    workspace%t_tend => t_tend
    workspace%ru_tendf => ru_tendf
    workspace%rv_tendf => rv_tendf
    workspace%rw_tendf => rw_tendf
    workspace%ph_tendf => ph_tendf
    workspace%t_tendf => t_tendf
    workspace%mu_tend => mu_tend
    workspace%w_save => w_save
    workspace%ph_save => ph_save
    workspace%mu_save => mu_save
    workspace%wwe => wwe
    workspace%wwi => wwi
    workspace%cqu => cqu
    workspace%cqv => cqv
    workspace%cqw => cqw
    workspace%max_vert_cfl_tmp => max_vert_cfl_tmp
    workspace%max_horiz_cfl_tmp => max_horiz_cfl_tmp
    workspace%bound = .true.
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_rhs_workspace_bind

  subroutine wrf_core_workspace_bind(workspace, &
                                     ims, ime, kms, kme, jms, jme, &
                                     scalar_count, &
                                     ru_tend, rv_tend, rw_tend, &
                                     t_tend, ph_tend, mu_tend, &
                                     ru_tendf, rv_tendf, rw_tendf, &
                                     ph_tendf, t_tendf, wwe, wwi, &
                                     w_save, ph_save, mu_save, &
                                     cqu, cqv, cqw, &
                                     scalar_old, scalar_tend, &
                                     advect_tend, h_tendency, z_tendency, &
                                     max_vert_cfl_tmp, max_horiz_cfl_tmp, &
                                     status)
    type(wrf_core_workspace_type), intent(out) :: workspace
    integer, intent(in) :: ims, ime, kms, kme, jms, jme
    integer, intent(in) :: scalar_count

    ! The actual arrays must remain alive and must be valid pointer targets.
    ! For non-TARGET solve_em locals, call this only from a borrowed wrapper
    ! whose TARGET dummies remain active until the kernel call completes.
    real, target, intent(inout) :: ru_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: rv_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: rw_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: t_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: ph_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: mu_tend(ims:ime,jms:jme)
    real, target, intent(inout) :: ru_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: rv_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: rw_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: ph_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: t_tendf(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: wwe(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: wwi(ims:ime,kms:kme,jms:jme)

    real, target, intent(inout) :: w_save(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: ph_save(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: mu_save(ims:ime,jms:jme)

    real, target, intent(inout) :: cqu(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: cqv(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: cqw(ims:ime,kms:kme,jms:jme)

    real, target, intent(inout) :: scalar_old(ims:ime,kms:kme,jms:jme, &
                                               1:scalar_count)
    real, target, intent(inout) :: scalar_tend(ims:ime,kms:kme,jms:jme, &
                                                1:scalar_count)
    real, target, intent(inout) :: advect_tend(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: h_tendency(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: z_tendency(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: max_vert_cfl_tmp(:)
    real, target, intent(inout) :: max_horiz_cfl_tmp(:)
    type(wrf_core_status_type), intent(out) :: status

    workspace%ru_tend => ru_tend
    workspace%rv_tend => rv_tend
    workspace%rw_tend => rw_tend
    workspace%t_tend => t_tend
    workspace%ph_tend => ph_tend
    workspace%mu_tend => mu_tend
    workspace%ru_tendf => ru_tendf
    workspace%rv_tendf => rv_tendf
    workspace%rw_tendf => rw_tendf
    workspace%ph_tendf => ph_tendf
    workspace%t_tendf => t_tendf
    workspace%wwe => wwe
    workspace%wwi => wwi

    workspace%w_save => w_save
    workspace%ph_save => ph_save
    workspace%mu_save => mu_save

    workspace%cqu => cqu
    workspace%cqv => cqv
    workspace%cqw => cqw

    workspace%scalar_old => scalar_old
    workspace%scalar_tend => scalar_tend
    workspace%advect_tend => advect_tend
    workspace%h_tendency => h_tendency
    workspace%z_tendency => z_tendency
    workspace%max_vert_cfl_tmp => max_vert_cfl_tmp
    workspace%max_horiz_cfl_tmp => max_horiz_cfl_tmp

    workspace%bound = .true.
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_workspace_bind

  subroutine wrf_core_workspace_clear(workspace)
    type(wrf_core_workspace_type), intent(out) :: workspace

    workspace = wrf_core_workspace_type()
  end subroutine wrf_core_workspace_clear

  subroutine wrf_core_workspace_validate(workspace, status)
    type(wrf_core_workspace_type), intent(in) :: workspace
    type(wrf_core_status_type), intent(out) :: status

    if (.not. workspace%bound) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'WRF core workspace is not bound')
    else if (.not. associated(workspace%ru_tend) .or. &
             .not. associated(workspace%rv_tend) .or. &
             .not. associated(workspace%rw_tend) .or. &
             .not. associated(workspace%t_tend) .or. &
             .not. associated(workspace%ph_tend) .or. &
             .not. associated(workspace%mu_tend)) then
      call wrf_core_status_set(status, WRF_CORE_ERR_NOT_INITIALIZED, &
                               'Required WRF core workspace arrays are absent')
    else
      call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
    end if
  end subroutine wrf_core_workspace_validate

end module wrf_core_workspace
