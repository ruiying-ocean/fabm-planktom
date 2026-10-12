#include "fabm_driver.h"

! PlankTOM-baseline carbonate chemistry as a standalone FABM submodel.
!
! Speciation in do() publishes pH, [H+], [CO3], [HCO3] and the calcite /
! aragonite saturation states. Air-sea CO2 exchange in do_surface() drives
! the surface flux on the coupled DIC state variable. O2 air-sea exchange
! lives in the separate uea_oxygen_planktom model.
!
! Mirrors fabm-plus/extern/pisces/src/carbonate_chemistry.F90 layout, but
! uses PlankTOM's existing speciation/solubility/gas-transfer kernels from
! uea_carbonate so the science is identical to the former in-line code.

module uea_carbonate_planktom

   use fabm_types
   use uea_shared,    only: rtrn, temzer
   use uea_carbonate, only: carbonate_speciation, co2_solubility, gas_transfer_velocity

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_carbonate_planktom
      type (type_state_variable_id) :: id_dic, id_tal

      type (type_dependency_id)            :: id_temp, id_salt, id_pres, id_dens
      type (type_horizontal_dependency_id) :: id_wind, id_ice, id_atm_pco2, id_patm

      type (type_diagnostic_variable_id) :: id_ph, id_hi, id_co3, id_hco3
      type (type_diagnostic_variable_id) :: id_omega_cal, id_omega_ara

      type (type_surface_diagnostic_variable_id) :: id_surf_pco2, id_surf_dpco2
      type (type_surface_diagnostic_variable_id) :: id_surf_co2_flux, id_surf_kgco2

      real(rk) :: default_temperature, default_salinity, default_pressure, default_density
      real(rk) :: default_wind_speed, default_ice_fraction, default_atm_pressure
      real(rk) :: atmospheric_pco2
   contains
      procedure :: initialize
      procedure :: do
      procedure :: do_surface
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_carbonate_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do, source_do_surface/))

      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1', 'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_dic, 'dic/c')
      call self%request_coupling(self%id_tal, 'tal/tal')

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_salt, standard_variables%practical_salinity, required=.false.)
      call self%register_dependency(self%id_pres, standard_variables%pressure, required=.false.)
      call self%register_dependency(self%id_dens, standard_variables%density, required=.false.)
      call self%register_horizontal_dependency(self%id_wind, standard_variables%wind_speed, required=.false.)
      call self%register_horizontal_dependency(self%id_ice, standard_variables%ice_area_fraction, required=.false.)
      call self%register_horizontal_dependency(self%id_atm_pco2, &
         standard_variables%mole_fraction_of_carbon_dioxide_in_air, required=.false.)
      call self%register_horizontal_dependency(self%id_patm, &
         standard_variables%surface_air_pressure, required=.false.)

      call self%register_diagnostic_variable(self%id_ph, 'pH', '1', 'pH', &
         standard_variable=standard_variables%ph_reported_on_total_scale)
      call self%register_diagnostic_variable(self%id_hi, 'hi', 'mol L-1', 'hydrogen ion concentration')
      call self%register_diagnostic_variable(self%id_co3, 'co3', 'mol L-1', 'carbonate ion concentration')
      call self%register_diagnostic_variable(self%id_hco3, 'hco3', 'mol L-1', 'bicarbonate ion concentration')
      call self%register_diagnostic_variable(self%id_omega_cal, 'omega_cal', '1', 'calcite saturation state')
      call self%register_diagnostic_variable(self%id_omega_ara, 'omega_ara', '1', 'aragonite saturation state')

      call self%register_diagnostic_variable(self%id_surf_pco2, 'pco2', '1e-6', 'surface ocean pCO2')
      call self%register_diagnostic_variable(self%id_surf_dpco2, 'dpco2', '1e-6', &
         'surface ocean minus atmospheric pCO2')
      call self%register_diagnostic_variable(self%id_surf_co2_flux, 'co2_flux', 'mol C m-2 s-1', &
         'CO2 air-sea flux, positive into the water')
      call self%register_diagnostic_variable(self%id_surf_kgco2, 'kgco2', 'm s-1', 'CO2 gas transfer velocity')

      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
      call self%get_parameter(self%default_salinity, 'default_salinity', '1e-3', &
         'practical salinity used when the host does not provide one', default=35.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_pressure, 'default_pressure', 'dbar', &
         'pressure used when the host does not provide one', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_density, 'default_density', 'kg m-3', &
         'seawater density used when the host does not provide one', default=1025.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_wind_speed, 'default_wind_speed', 'm s-1', &
         'wind speed used by air-sea exchange when the host does not provide one', &
         default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_ice_fraction, 'default_ice_fraction', '1', &
         'sea-ice area fraction used by air-sea exchange when the host does not provide one', &
         default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%atmospheric_pco2, 'atmospheric_pco2', '1e-6', &
         'dry atmospheric CO2 mole fraction for air-sea exchange when no surface forcing is coupled', &
         default=278.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_atm_pressure, 'default_atm_pressure', 'Pa', &
         'surface air pressure used when no surface forcing is coupled', &
         default=101325.0_rk, minimum=0.0_rk)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_carbonate_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: tal, dic, temp, sal, pres, dens
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk) :: ak13, ak23, akb3, akw3, aksp, aksara, borat

      _LOOP_BEGIN_
         _GET_(self%id_tal, tal)
         _GET_(self%id_dic, dic)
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
         if (_AVAILABLE_(self%id_pres)) then
            _GET_(self%id_pres, pres)
         else
            pres = self%default_pressure
         end if
         if (_AVAILABLE_(self%id_dens)) then
            _GET_(self%id_dens, dens)
         else
            dens = self%default_density
         end if

         call carbonate_speciation(tal, dic, temp, sal, pres, dens, &
            hi, ph, co3, hco3, omega_cal, omega_ara, ak13, ak23, akb3, akw3, aksp, aksara, borat)

         _SET_DIAGNOSTIC_(self%id_ph, ph)
         _SET_DIAGNOSTIC_(self%id_hi, hi)
         _SET_DIAGNOSTIC_(self%id_co3, co3)
         _SET_DIAGNOSTIC_(self%id_hco3, hco3)
         _SET_DIAGNOSTIC_(self%id_omega_cal, omega_cal)
         _SET_DIAGNOSTIC_(self%id_omega_ara, omega_ara)
      _LOOP_END_
   end subroutine do

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_carbonate_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: tal, dic, temp, sal, pres, dens, wind, ice, atm_pco2, patm
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk) :: ak13, ak23, akb3, akw3, aksp, aksara, borat
      real(rk) :: carbonate_alkalinity, h2co3, ztkel, vapor
      real(rk) :: kgco2, kgo2, pco2_air, pco2_water, dpco2
      real(rk) :: co2_flux, chemc_co2

      _SURFACE_LOOP_BEGIN_
         _GET_(self%id_tal, tal)
         _GET_(self%id_dic, dic)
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
         if (_AVAILABLE_(self%id_pres)) then
            _GET_(self%id_pres, pres)
         else
            pres = self%default_pressure
         end if
         if (_AVAILABLE_(self%id_dens)) then
            _GET_(self%id_dens, dens)
         else
            dens = self%default_density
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
         if (_AVAILABLE_HORIZONTAL_(self%id_atm_pco2)) then
            _GET_SURFACE_(self%id_atm_pco2, atm_pco2)
         else
            atm_pco2 = self%atmospheric_pco2
         end if
         if (_AVAILABLE_HORIZONTAL_(self%id_patm)) then
            _GET_SURFACE_(self%id_patm, patm)
         else
            patm = self%default_atm_pressure
         end if
         patm = max(patm, 0.0_rk) / 101325.0_rk    ! Pa -> atm

         call carbonate_speciation(max(tal, 0.0_rk), max(dic, 0.0_rk), temp, max(sal, 0.0_rk), &
            max(pres, 0.0_rk), max(dens, rtrn), hi, ph, co3, hco3, omega_cal, omega_ara, &
            ak13, ak23, akb3, akw3, aksp, aksara, borat)
         carbonate_alkalinity = tal - (akw3 / max(hi, rtrn) - hi + borat / (1.0_rk + hi / max(akb3, rtrn)))
         h2co3 = max((2.0_rk * dic - carbonate_alkalinity) / (2.0_rk + ak13 / max(hi, rtrn)), 0.0_rk)

         ztkel = max(temp + temzer, 250.0_rk)
         vapor = min(max(exp(20.1050_rk - 0.0097982_rk * ztkel - 6163.10_rk / ztkel), 0.0_rk), 0.99_rk)
         pco2_air = max(atm_pco2, 0.0_rk) * (patm - vapor)
         chemc_co2 = co2_solubility(temp, max(sal, 0.0_rk))
         call gas_transfer_velocity(temp, max(wind, 0.0_rk), min(max(ice, 0.0_rk), 1.0_rk), kgco2, kgo2)

         co2_flux = kgco2 * (pco2_air * chemc_co2 - h2co3)
         pco2_water = h2co3 / max(chemc_co2, rtrn)
         dpco2 = min(pco2_water - pco2_air, 4000.0_rk)

         _ADD_SURFACE_FLUX_(self%id_dic, co2_flux)

         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_pco2, pco2_water)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_dpco2, dpco2)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_co2_flux, co2_flux * 1000.0_rk)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_kgco2, kgco2)
      _SURFACE_LOOP_END_
   end subroutine do_surface

end module uea_carbonate_planktom
