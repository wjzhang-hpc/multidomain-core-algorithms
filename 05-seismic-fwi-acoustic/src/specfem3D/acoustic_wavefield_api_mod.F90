module acoustic_wavefield_api_mod

  implicit none
  private

  public :: acoustic_wavefield_primary_stage
  public :: acoustic_wavefield_reconstructed_stage

contains

  ! Forward or adjoint acoustic wavefield stage
  subroutine acoustic_wavefield_primary_stage()

    implicit none
    external :: compute_forces_acoustic_forward_calling

    call compute_forces_acoustic_forward_calling()

  end subroutine acoustic_wavefield_primary_stage


  ! Reconstructed forward wavefield stage
  subroutine acoustic_wavefield_reconstructed_stage()

    implicit none
    external :: compute_forces_acoustic_backward_calling

    call compute_forces_acoustic_backward_calling()

  end subroutine acoustic_wavefield_reconstructed_stage

end module acoustic_wavefield_api_mod
