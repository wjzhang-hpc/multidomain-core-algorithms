module barotropic_api
  use roms_barotropic_adapter,only:barotropic_step_roms
  implicit none
  private
  public::barotropic_solver
contains
  subroutine barotropic_solver(ng,tile)
    integer,intent(in)::ng,tile
    call barotropic_step_roms(ng,tile)
  end subroutine
end module barotropic_api
