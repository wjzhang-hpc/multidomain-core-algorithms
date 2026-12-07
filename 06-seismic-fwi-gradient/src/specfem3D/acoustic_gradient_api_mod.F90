module acoustic_gradient_api_mod

  implicit none
  private

  public :: acoustic_gradient_stage

contains

  ! Acoustic model-gradient and kernel construction stage
  subroutine acoustic_gradient_stage()

    implicit none
    external :: compute_kernels

    call compute_kernels()

  end subroutine acoustic_gradient_stage

end module acoustic_gradient_api_mod
