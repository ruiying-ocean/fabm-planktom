#include "fabm_driver.h"

! Carbonate chemistry from mocsy 2.4.1 (Orr and Epitalon 2015, GMD 8, 485-499).
!
! Publishes the same variables as uea_carbonate_planktom, which it replaces:
! pH, [H+], [CO3], [HCO3] and the calcite and aragonite saturation states in
! do(), and the air-sea CO2 flux on DIC with pCO2 diagnostics in do_surface().
!
! Departs from NEMO PlankTOM, whose OCMIP-style chemistry (ported in
! uea_carbonate) iterates [H+] ten times, treats host temperature as in situ
! and leaves silicate and phosphate out of alkalinity. mocsy solves pH with
! Munhoven's (2013) bracketed SolveSAPHE, converts potential or conservative
! temperature to in situ, counts Si and P alkalinity, and is used here with
! constants valid down to 0 degC: Millero (2010) K1 and K2, Dickson and Riley
! (1979) Kf and Lee et al. (2010) total boron. mocsy's vars.f90 is compiled with
! its Revelle factor removed (extern/patches/mocsy-vars-skip-revelle.patch), which
! saves two pH solves per call; vars and flxco2 return it as 1e20.

module uea_carbonate_mocsy

   use fabm_types
   use uea_shared, only: rtrn
   use mvars,      only: vars
   use gasx,       only: flxco2, pistonvel

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_carbonate_mocsy
      type (type_state_variable_id) :: id_dic, id_tal, id_sil, id_po4

      type (type_dependency_id)            :: id_temp, id_salt, id_pres
      type (type_horizontal_dependency_id) :: id_wind, id_ice, id_atm_pco2, id_patm

      type (type_diagnostic_variable_id) :: id_ph, id_hi, id_co3, id_hco3
      type (type_diagnostic_variable_id) :: id_omega_cal, id_omega_ara

      type (type_surface_diagnostic_variable_id) :: id_surf_pco2, id_surf_dpco2, id_surf_co2_flux

      real(rk) :: default_temperature, default_salinity, default_pressure
      real(rk) :: default_wind_speed, default_ice_fraction, default_atm_pressure
      real(rk) :: atmospheric_pco2
      character(len=7) :: temperature_type    ! mocsy declares optT as character(7)
   contains
      procedure :: initialize
      procedure :: do
      procedure :: do_surface
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_carbonate_mocsy), intent(inout), target :: self
      integer, intent(in) :: configunit

      character(len=64) :: temperature_type

      call self%register_implemented_routines((/source_do, source_do_surface/))

      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1', 'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'dissolved silicate')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1', 'phosphate')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_dic, 'dic/c')
      call self%request_coupling(self%id_tal, 'tal/tal')
      call self%request_coupling(self%id_sil, 'sil/si')
      call self%request_coupling(self%id_po4, 'po4/p')

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_salt, standard_variables%practical_salinity, required=.false.)
      call self%register_dependency(self%id_pres, standard_variables%pressure, required=.false.)
      call self%register_horizontal_dependency(self%id_wind, standard_variables%wind_speed, required=.false.)
      call self%register_horizontal_dependency(self%id_ice, standard_variables%ice_area_fraction, required=.false.)
      call self%register_horizontal_dependency(self%id_atm_pco2, &
         standard_variables%mole_fraction_of_carbon_dioxide_in_air, required=.false.)
      call self%register_horizontal_dependency(self%id_patm, &
         standard_variables%surface_air_pressure, required=.false.)

      call self%register_diagnostic_variable(self%id_ph, 'pH', '1', 'pH on the total scale', &
         standard_variable=standard_variables%ph_reported_on_total_scale)
      call self%register_diagnostic_variable(self%id_hi, 'hi', 'mol kg-1', 'hydrogen ion concentration')
      call self%register_diagnostic_variable(self%id_co3, 'co3', 'mol L-1', 'carbonate ion concentration')
      call self%register_diagnostic_variable(self%id_hco3, 'hco3', 'mol L-1', 'bicarbonate ion concentration')
      call self%register_diagnostic_variable(self%id_omega_cal, 'omega_cal', '1', 'calcite saturation state')
      call self%register_diagnostic_variable(self%id_omega_ara, 'omega_ara', '1', 'aragonite saturation state')

      call self%register_diagnostic_variable(self%id_surf_pco2, 'pco2', '1e-6', 'surface ocean pCO2')
      call self%register_diagnostic_variable(self%id_surf_dpco2, 'dpco2', '1e-6', &
         'surface ocean minus atmospheric pCO2')
      call self%register_diagnostic_variable(self%id_surf_co2_flux, 'co2_flux', 'mol C m-2 s-1', &
         'CO2 air-sea flux, positive into the water')

      call self%get_parameter(temperature_type, 'temperature_type', '', &
         'host temperature: Tpot (potential), Tinsitu (in situ) or Tcsv (conservative)', default='Tpot')
      select case (temperature_type)
      case ('Tpot', 'Tinsitu', 'Tcsv')
         self%temperature_type = temperature_type
      case default
         call self%fatal_error('initialize', 'temperature_type must be Tpot, Tinsitu or Tcsv, not ' &
            // trim(temperature_type))
      end select
      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
      call self%get_parameter(self%default_salinity, 'default_salinity', '1e-3', &
         'practical salinity used when the host does not provide one', default=35.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_pressure, 'default_pressure', 'dbar', &
         'pressure used when the host does not provide one', default=0.0_rk, minimum=0.0_rk)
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
      class (type_uea_carbonate_mocsy), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: tal, dic, sil, po4, temp, sal, pres
      real(rk), dimension(1) :: ph, pco2, fco2, co2, hco3, co3, omega_ara, omega_cal
      real(rk), dimension(1) :: revelle, rho, pres_db, temp_insitu

      _LOOP_BEGIN_
         _GET_(self%id_tal, tal)
         _GET_(self%id_dic, dic)
         _GET_(self%id_sil, sil)
         _GET_(self%id_po4, po4)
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

         ! mol L-1 goes in as mol m-3. DIC stays above zero because mocsy returns 1e20 for
         ! DIC <= 0; the zero clamps stop mocsy printing a warning per negative value.
         ! Patm only enters pCO2, which do() does not publish; lat is unused with dbar.
         call vars(ph, pco2, fco2, co2, hco3, co3, omega_ara, omega_cal, revelle, rho, pres_db, temp_insitu, &
            (/temp/), (/max(sal, 0.0_rk)/), (/max(1000.0_rk * tal, 0.0_rk)/), (/max(1000.0_rk * dic, rtrn)/), &
            (/max(1000.0_rk * sil, 0.0_rk)/), (/max(1000.0_rk * po4, 0.0_rk)/), &
            (/1.0_rk/), (/max(pres, 0.0_rk)/), (/0.0_rk/), 1, &
            optCON='mol/m3', optT=self%temperature_type, optP='db', &
            optB='l10', optK1K2='m10', optKf='dg', optGAS='Pinsitu', optS='Sprc')

         _SET_DIAGNOSTIC_(self%id_ph, ph(1))
         _SET_DIAGNOSTIC_(self%id_hi, 10.0_rk ** (-ph(1)))
         _SET_DIAGNOSTIC_(self%id_co3, 1.0e-3_rk * co3(1))
         _SET_DIAGNOSTIC_(self%id_hco3, 1.0e-3_rk * hco3(1))
         _SET_DIAGNOSTIC_(self%id_omega_cal, omega_cal(1))
         _SET_DIAGNOSTIC_(self%id_omega_ara, omega_ara(1))
      _LOOP_END_
   end subroutine do

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_carbonate_mocsy), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: tal, dic, sil, po4, temp, sal, wind, ice, atm_pco2, patm
      real(rk), dimension(1) :: kw660, co2_flux, co2_ex, dpco2, ph, pco2, fco2, co2, hco3, co3
      real(rk), dimension(1) :: omega_ara, omega_cal, revelle, rho, pres_db, temp_insitu

      _SURFACE_LOOP_BEGIN_
         _GET_(self%id_tal, tal)
         _GET_(self%id_dic, dic)
         _GET_(self%id_sil, sil)
         _GET_(self%id_po4, po4)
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

         call pistonvel((/max(wind, 0.0_rk)/), (/min(max(ice, 0.0_rk), 1.0_rk)/), 1, kw660)
         ! The 1 m layer thickness only scales mocsy's co2ex tendency, which is not used.
         call flxco2(co2_flux, co2_ex, dpco2, ph, pco2, fco2, co2, hco3, co3, omega_ara, omega_cal, &
            revelle, rho, pres_db, temp_insitu, (/temp/), (/max(sal, 0.0_rk)/), &
            (/max(1000.0_rk * tal, 0.0_rk)/), (/max(1000.0_rk * dic, rtrn)/), &
            (/max(1000.0_rk * sil, 0.0_rk)/), (/max(1000.0_rk * po4, 0.0_rk)/), &
            kw660, (/max(atm_pco2, 0.0_rk)/), (/patm/), 1.0_rk, 1, &
            optCON='mol/m3', optT=self%temperature_type, optP='db', &
            optB='l10', optK1K2='m10', optKf='dg', optGAS='Pinsitu', optS='Sprc')

         ! mocsy's flux is in mol m-2 s-1; FABM wants the DIC unit (mol L-1) times m s-1.
         _ADD_SURFACE_FLUX_(self%id_dic, 1.0e-3_rk * co2_flux(1))
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_pco2, pco2(1))
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_dpco2, dpco2(1))
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_co2_flux, co2_flux(1))
      _SURFACE_LOOP_END_
   end subroutine do_surface

end module uea_carbonate_mocsy
