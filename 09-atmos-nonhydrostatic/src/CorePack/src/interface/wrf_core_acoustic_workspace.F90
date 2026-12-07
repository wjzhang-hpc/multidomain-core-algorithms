module wrf_core_acoustic_workspace
  use wrf_core_status, only : wrf_core_status_type, &
                              WRF_CORE_SUCCESS, &
                              wrf_core_status_set
  implicit none
  private

  type, public :: wrf_core_acoustic_workspace_type
    real, pointer :: ww1(:,:,:) => null()
    real, pointer :: t_2save(:,:,:) => null()
    real, pointer :: muave(:,:) => null()
    real, pointer :: a(:,:,:) => null()
    real, pointer :: alpha(:,:,:) => null()
    real, pointer :: gamma(:,:,:) => null()
    real, pointer :: c2a(:,:,:) => null()
    real, pointer :: pm1(:,:,:) => null()
    real, pointer :: cqu(:,:,:) => null()
    real, pointer :: cqv(:,:,:) => null()
    real, pointer :: t_tend(:,:,:) => null()
    real, pointer :: mu_tend(:,:) => null()
    real, pointer :: rw_tend(:,:,:) => null()
    real, pointer :: w_save(:,:,:) => null()
    real, pointer :: ph_save(:,:,:) => null()
    real, pointer :: ph_tend(:,:,:) => null()
    real, pointer :: cqw(:,:,:) => null()
    logical :: bound = .false.
  end type wrf_core_acoustic_workspace_type

  public :: wrf_core_acoustic_workspace_bind
  public :: wrf_core_acoustic_workspace_clear

contains

  subroutine wrf_core_acoustic_workspace_bind(workspace, &
                                               ims, ime, kms, kme, jms, jme, &
                                               ww1, t_2save, muave, &
                                               a, alpha, gamma, c2a, pm1, &
                                               cqu, cqv, &
                                               status, t_tend, mu_tend, &
                                               rw_tend, w_save, ph_save, &
                                               ph_tend, cqw)
    type(wrf_core_acoustic_workspace_type), intent(out) :: workspace
    integer, intent(in) :: ims, ime, kms, kme, jms, jme

    ! Keep these associations only inside a borrowed wrapper.  Its TARGET
    ! dummy arguments must remain active until the acoustic stage returns.
    real, target, intent(inout) :: ww1(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: t_2save(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: muave(ims:ime,jms:jme)
    real, target, intent(inout) :: a(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: alpha(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: gamma(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: c2a(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: pm1(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: cqu(ims:ime,kms:kme,jms:jme)
    real, target, intent(inout) :: cqv(ims:ime,kms:kme,jms:jme)
    type(wrf_core_status_type), intent(out) :: status
    real, target, optional, intent(inout) :: &
         t_tend(ims:ime,kms:kme,jms:jme)
    real, target, optional, intent(inout) :: mu_tend(ims:ime,jms:jme)
    real, target, optional, intent(inout) :: &
         rw_tend(ims:ime,kms:kme,jms:jme)
    real, target, optional, intent(inout) :: &
         w_save(ims:ime,kms:kme,jms:jme)
    real, target, optional, intent(inout) :: &
         ph_save(ims:ime,kms:kme,jms:jme)
    real, target, optional, intent(inout) :: &
         ph_tend(ims:ime,kms:kme,jms:jme)
    real, target, optional, intent(inout) :: &
         cqw(ims:ime,kms:kme,jms:jme)

    workspace%ww1 => ww1
    workspace%t_2save => t_2save
    workspace%muave => muave
    workspace%a => a
    workspace%alpha => alpha
    workspace%gamma => gamma
    workspace%c2a => c2a
    workspace%pm1 => pm1
    workspace%cqu => cqu
    workspace%cqv => cqv
    if (present(t_tend)) workspace%t_tend => t_tend
    if (present(mu_tend)) workspace%mu_tend => mu_tend
    if (present(rw_tend)) workspace%rw_tend => rw_tend
    if (present(w_save)) workspace%w_save => w_save
    if (present(ph_save)) workspace%ph_save => ph_save
    if (present(ph_tend)) workspace%ph_tend => ph_tend
    if (present(cqw)) workspace%cqw => cqw
    workspace%bound = .true.
    call wrf_core_status_set(status, WRF_CORE_SUCCESS, '')
  end subroutine wrf_core_acoustic_workspace_bind

  subroutine wrf_core_acoustic_workspace_clear(workspace)
    type(wrf_core_acoustic_workspace_type), intent(out) :: workspace

    workspace = wrf_core_acoustic_workspace_type()
  end subroutine wrf_core_acoustic_workspace_clear

end module wrf_core_acoustic_workspace
