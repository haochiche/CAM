! One pass down an MG2 column. Diagnostics only, no feedback to microphysics.
module slf_diagnostics
  use iso_fortran_env, only: r8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  integer, parameter, public :: slf_area=1, slf_mass=2, slf_weight=3
  integer, parameter, public :: slf_all=1, slf_screen=2, slf_top=3, slf_stop=4
  type, public :: slf_column
     logical :: visible=.true., searching=.true., searching_stop=.true.
  end type slf_column
  public :: liquid_surface_density, slf_layer

contains

  pure real(r8) function liquid_surface_density(nc, mu, lambda, rho)
    ! Full spherical area pi*D^2 integrated over the MG2 gamma size distribution.
    ! E[D^2] = (mu+1)*(mu+2)/lambda^2. Nc is per kg, lambda in m^-1.
    real(r8), intent(in) :: nc, mu, lambda, rho
    real(r8), parameter :: pi = acos(-1._r8)
    liquid_surface_density = 0._r8
    if (lambda > 0._r8) then
       ! rho converts to m^2/m^3 and 1.e-2 converts to cm^2/cm^3.
       liquid_surface_density = pi * nc * (mu+1._r8) * (mu+2._r8) * rho * 1.e-2_r8 / lambda**2
    end if
  end function liquid_surface_density

  pure subroutine slf_layer(column, cloud, in_cloud, tau, temp, al, ai, ql, qi, &
                            tbounds, sbounds, sample, tbin, sbin)
    type(slf_column), intent(inout) :: column
    real(r8), intent(in) :: cloud, in_cloud, tau, temp, al, ai, ql, qi
    real(r8), intent(in) :: tbounds(:,:), sbounds(:,:)
    real(r8), intent(out) :: sample(3,4)
    integer, intent(out) :: tbin, sbin
    logical :: take(4), candidate
    real(r8) :: fraction(3)
    integer :: j

    sample = 0._r8
    tbin = 0
    sbin = 0
    ! Preserve the original comparison literals and eligibility test.
    if (.not. (cloud > 0.01 .and. in_cloud > 1.e-7_r8)) return

    ! Choose tops BEFORE temperature binning. An opaque layer is included
    ! by the screened-layer diagnostic and blocks lower layers only for tau>3.
    candidate = tau > 0.3 .and. tau < 3._r8
    take(slf_all) = .true.
    take(slf_screen) = column%visible
    take(slf_top) = column%searching .and. candidate
    take(slf_stop) = column%searching_stop .and. candidate
    if (tau > 3._r8) column%visible = .false.
    if (candidate) column%searching = .false.
    if (candidate .or. tau >= 3._r8) column%searching_stop = .false.

    ! Use the same support for both ratios. Never divide by missing condensate.
    if (.not. all(ieee_is_finite([al,ai,ql,qi]))) return
    if (min(al,ai,ql,qi) < 0._r8) return
    if (min(al+ai,ql+qi) <= 0._r8) return
    fraction(slf_area) = al/(al+ai)
    fraction(slf_mass) = ql/(ql+qi)
    fraction(slf_weight) = 1._r8
    do j=1,4
       if (take(j)) sample(:,j) = fraction * cloud
    end do

    ! Disjoint [lo,hi) bins. 1-1e-30 rounds to 1 in real64, so the
    ! final bin includes its upper endpoint and catches pure liquid once.
    do j=1,size(sbounds,2)
       if (fraction(slf_area) >= sbounds(1,j) .and. &
           (fraction(slf_area) < sbounds(2,j) .or. j == size(sbounds,2))) then
          sbin = j
          exit
       end if
    end do
    do j=1,size(tbounds,2)
       if (temp > tbounds(1,j) .and. temp <= tbounds(2,j)) then
          tbin = j
          exit
       end if
    end do
  end subroutine slf_layer
end module slf_diagnostics
