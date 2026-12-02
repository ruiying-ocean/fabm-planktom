#include "fabm_driver.h"

! Daylight for hosts whose shortwave is a 24-h mean, such as the TMM. As NEMO 5.0.2
! sbcdcy (ln_dm2dc), light over the day follows the cosine of the solar zenith angle,
! a + b*cos(hour angle), scaled so that its daily mean is the daily-mean flux; days
! shorter than 0.001 d get none. Per column it provides the day fraction and the light
! at the diurnal quadrature nodes (uea_shared) relative to the daily mean. Phytoplankton
! link to these automatically and then average growth over the day. Leave this model
! out where the host resolves the diurnal cycle (hourly shortwave, NEMO with ln_dm2dc),
! or the day would be counted twice. Structured as fabm-pisces' daylength model.

module uea_daylight

   use fabm_types
   use uea_shared, only: ndiurnal, diurnal_y, daylight_fraction, daylight_relative_light

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_daylight
      type (type_horizontal_dependency_id)       :: id_lat
      type (type_global_dependency_id)           :: id_yday
      type (type_surface_diagnostic_variable_id) :: id_dayfrac, id_light(ndiurnal)
      real(rk) :: year_days
   contains
      procedure :: initialize
      procedure :: do_surface
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_daylight), intent(inout), target :: self
      integer,                   intent(in)            :: configunit

      integer           :: i
      character(len=2)  :: node

      call self%register_implemented_routines((/source_do_surface/))
      call self%get_parameter(self%year_days, 'year_days', 'd', &
         'length of the model year, for the solar declination', default=365.0_rk, minimum=1.0_rk)
      call self%register_dependency(self%id_lat, standard_variables%latitude)
      call self%register_dependency(self%id_yday, standard_variables%number_of_days_since_start_of_the_year)
      call self%register_diagnostic_variable(self%id_dayfrac, 'day_fraction', '1', &
         'fraction of the day with the sun up', standard_variable=daylight_fraction, source=source_do_surface)
      do i = 1, ndiurnal
         write (node, '(i2.2)') i
         call self%register_diagnostic_variable(self%id_light(i), 'light_' // node, '1', &
            'light relative to the daily mean at diurnal quadrature node ' // node, &
            standard_variable=daylight_relative_light(i), source=source_do_surface)
      end do
   end subroutine initialize

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_daylight), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: lat, yday, dayfrac, s(ndiurnal)
      integer  :: i

      _GET_GLOBAL_(self%id_yday, yday)
      _SURFACE_LOOP_BEGIN_
         _GET_HORIZONTAL_(self%id_lat, lat)
         call diurnal_shape(lat, yday, self%year_days, dayfrac, s)
         _SET_SURFACE_DIAGNOSTIC_(self%id_dayfrac, dayfrac)
         do i = 1, ndiurnal
            _SET_SURFACE_DIAGNOSTIC_(self%id_light(i), s(i))
         end do
      _SURFACE_LOOP_END_
   end subroutine do_surface

   pure subroutine diurnal_shape(lat, yday, year_days, dayfrac, s)
      ! Day fraction (sunset hour angle / pi) and the light at the quadrature nodes,
      ! h = H*diurnal_y, relative to the daily mean.
      real(rk), intent(in)  :: lat, yday, year_days
      real(rk), intent(out) :: dayfrac, s(ndiurnal)

      real(rk), parameter :: pi = 3.141592653589793_rk, rad = pi / 180.0_rk
      real(rk) :: dec, a, b, h, cosz_mean

      ! declination as NEMO: -23.5 deg * cos(2 pi (11 + nday_year) / year length), with
      ! nday_year 1 on 1 January; yday counts days from 0 at the start of the year
      dec = -23.5_rk * rad * cos(2.0_rk * pi * (aint(yday) + 12.0_rk) / year_days)
      a = sin(lat * rad) * sin(dec)
      b = cos(lat * rad) * cos(dec)
      if (a >= b) then
         h = pi                ! the sun never sets
      else if (a <= -b) then
         h = 0.0_rk            ! it never rises
      else
         h = acos(-a / b)      ! sunset hour angle
      end if
      dayfrac = h / pi
      cosz_mean = (a * h + b * sin(h)) / pi    ! daily mean of max(cos zenith, 0)
      s = 0.0_rk
      if (dayfrac < 0.001_rk .or. cosz_mean <= 0.0_rk) then
         dayfrac = 0.0_rk
         return
      end if
      s = (a + b * cos(h * diurnal_y)) / cosz_mean
   end subroutine diurnal_shape

end module uea_daylight
