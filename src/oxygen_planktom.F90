#include "fabm_driver.h"

! PlankTOM-baseline O2 air-sea exchange as a standalone FABM submodel.
!
! Reuses the O2 solubility and Wanninkhof piston-velocity kernels from
! uea_carbonate (gas_transfer_velocity returns kgco2 alongside kgo2; the
! kgco2 result is discarded here). Mirrors fabm-plus/extern/pisces/src/oxygen.F90,
! where O2 air-sea exchange lives in its own model rather than inside
! carbonate chemistry.

module uea_oxygen_planktom

   use fabm_types
   use uea_shared,    only: rtrn, temzer
   use uea_carbonate, only: o2_solubility, gas_transfer_velocity

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_oxygen_planktom
      type (type_state_variable_id)        :: id_oxy
      type (type_dependency_id)            :: id_temp, id_salt
      type (type_horizontal_dependency_id) :: id_wind, id_ice, id_patm

      type (type_surface_diagnostic_variable_id) :: id_surf_o2_flux, id_surf_kgo2

      real(rk) :: default_temperature, default_salinity
      real(rk) :: default_wind_speed, default_ice_fraction, default_atm_pressure
      real(rk) :: atmospheric_o2_fraction
   contains
      procedure :: initialize
      procedure :: do_surface
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_oxygen_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do_surface/))

      call self%register_state_dependency(self%id_oxy, 'oxy', 'mol O2 L-1', 'dissolved oxygen')
      ! Default coupling to the standard PlankTOM instance; fabm.yaml can override it.
      call self%request_coupling(self%id_oxy, 'oxy/oxy')

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_salt, standard_variables%practical_salinity, required=.false.)
      call self%register_horizontal_dependency(self%id_wind, standard_variables%wind_speed, required=.false.)
      call self%register_horizontal_dependency(self%id_ice, standard_variables%ice_area_fraction, required=.false.)
      call self%register_horizontal_dependency(self%id_patm, standard_variables%surface_air_pressure, required=.false.)

      call self%register_diagnostic_variable(self%id_surf_o2_flux, 'o2_flux', 'mol O2 m-2 s-1', &
         'O2 air-sea flux, positive into the water')
      call self%register_diagnostic_variable(self%id_surf_kgo2, 'kgo2', 'm s-1', 'O2 gas transfer velocity')

      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
      call self%get_parameter(self%default_salinity, 'default_salinity', '1e-3', &
         'practical salinity used when the host does not provide one', default=35.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_wind_speed, 'default_wind_speed', 'm s-1', &
         'wind speed used by air-sea exchange when the host does not provide one', &
         default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_ice_fraction, 'default_ice_fraction', '1', &
         'sea-ice area fraction used by air-sea exchange when the host does not provide one', &
         default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%atmospheric_o2_fraction, 'atmospheric_o2_fraction', '1', &
         'dry atmospheric O2 mole fraction', default=0.20946_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_atm_pressure, 'default_atm_pressure', 'Pa', &
         'surface air pressure used when no surface forcing is coupled', &
         default=101325.0_rk, minimum=0.0_rk)
   end subroutine initialize

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_oxygen_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: oxy, temp, sal, wind, ice, patm
      real(rk) :: ztkel, vapor, chemc_o2, kgco2, kgo2, o2_flux

      _SURFACE_LOOP_BEGIN_
         _GET_(self%id_oxy, oxy)
         if (_AVAILABLE_(self%id_temp)) then
            _GET_(self%id_temp, temp)
         else
            temp = self%default_temperature
         end if
         if (_AVAILABLE_(self%id_salt)) then
            _GET_(self%id_salt, sal)
         else
            sal = self%default_salinity
         end if
         if (_AVAILABLE_HORIZONTAL_(self%id_wind)) then
            _GET_SURFACE_(self%id_wind, wind)
         else
            wind = self%default_wind_speed
         end if
         if (_AVAILABLE_HORIZONTAL_(self%id_ice)) then
            _GET_SURFACE_(self%id_ice, ice)
         else
            ice = self%default_ice_fraction
         end if
         if (_AVAILABLE_HORIZONTAL_(self%id_patm)) then
            _GET_SURFACE_(self%id_patm, patm)
         else
            patm = self%default_atm_pressure
         end if
         patm = max(patm, 0.0_rk) / 101325.0_rk    ! Pa -> atm

         ztkel = max(temp + temzer, 250.0_rk)
         vapor = min(max(exp(20.1050_rk - 0.0097982_rk * ztkel - 6163.10_rk / ztkel), 0.0_rk), 0.99_rk)
         chemc_o2 = o2_solubility(temp, max(sal, 0.0_rk))
         call gas_transfer_velocity(temp, max(wind, 0.0_rk), min(max(ice, 0.0_rk), 1.0_rk), kgco2, kgo2)

         o2_flux = kgo2 * (self%atmospheric_o2_fraction * chemc_o2 * (patm - vapor) - oxy)

         _ADD_SURFACE_FLUX_(self%id_oxy, o2_flux)

         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_o2_flux, o2_flux * 1000.0_rk)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_kgo2, kgo2)
      _SURFACE_LOOP_END_
   end subroutine do_surface

end module uea_oxygen_planktom
