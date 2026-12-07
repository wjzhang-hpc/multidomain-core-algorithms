module baroclinic_kinds
  use, intrinsic :: iso_fortran_env, only : real64, int32
  implicit none
  private
  public :: rk, ik
  integer, parameter :: rk = real64
  integer, parameter :: ik = int32
end module baroclinic_kinds
