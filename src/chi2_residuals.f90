module chi2_residuals
  use iso_c_binding, only: c_double, c_ptr, c_loc, c_null_ptr
  implicit none
  private
  public :: residuals, resize_residuals, xfitter_chi2_residuals

  real(c_double), allocatable, target :: residuals(:)

contains

  subroutine resize_residuals(count)
    integer, intent(in) :: count

    if (allocated(residuals)) then
      if (size(residuals) == count) return
      deallocate(residuals)
    end if
    allocate(residuals(count), source=0.0_c_double)
  end subroutine resize_residuals

  function xfitter_chi2_residuals() result(address) bind(C, name='xfitter_chi2_residuals')
    type(c_ptr) :: address

    address = c_null_ptr
    if (allocated(residuals)) then
      if (size(residuals) > 0) address = c_loc(residuals(1))
    end if
  end function xfitter_chi2_residuals

end module chi2_residuals
