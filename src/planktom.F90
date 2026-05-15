#include "fabm_driver.h"

module uea_planktom

   use fabm_types
   use uea_shared, only: total_chlorophyll, ntracer, nzoo, nphy, npft, nfood, &
      jptal, jpoxy, jpdic, jpdin, jpsil, jppo4, jpfer, jpdoc, jpdsi, jpcal, jpara, jpgon, &
      jpsfe, jpbfe, jpufe, jppoc, jpgoc, jphoc, jpbac, jppro, jppte, jpmes, jpgel, jpcru, &
      jpdia, jpmix, jpcoc, jppic, jppha, jpfix, jpdfe, jpnfe, jpcfe, jppfe, jphfe, jpffe, &
      jpdch, jpnch, jpcch, jppch, jphch, jpfch, jpbsi, &
      rday, rtrn, deg_kelvin, redfield_nc, redfield_pc, rato2c, alknut, temzer
   use uea_bacteria, only: bacterial_remineralisation
   use uea_carbonate, only: carbonate_speciation, co2_solubility, o2_solubility, gas_transfer_velocity
   use uea_growth, only: phytoplankton_growth
   use uea_grazing, only: zooplankton_grazing, update_grazing_fluxes
   use uea_particles, only: particle_aggregation
   use uea_iron,      only: iron_demand, iron_particle_dy
   use uea_pisces_iron, only: iron_pisces_chemistry
   use uea_sediment, only: sediment_remineralisation, limit_sediment_remineralisation, &
      sediment_water_fluxes

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom
      type (type_state_variable_id) :: id(ntracer)
      type (type_bottom_state_variable_id) :: id_sed(ntracer)
      ! State dependencies for particles owned by uea_pom (pom_small: poc, sfe;
      ! pom_large: goc, gon, bfe, cal, ara, dsi; pom_huge: hoc, ufe). The big
      ! BGC do-loop reads and writes these via state dependencies; FABM
      ! aggregates _ADD_SOURCE_ calls to a state_dependency into the
      ! underlying state variable.
      type (type_state_variable_id) :: id_poc, id_sfe
      type (type_state_variable_id) :: id_goc, id_gon, id_bfe
      type (type_state_variable_id) :: id_hoc, id_ufe
      type (type_state_variable_id) :: id_cal, id_ara, id_dsi

      type (type_dependency_id) :: id_temp, id_par, id_etot, id_salt, id_pres, id_dens, id_cell_thickness, id_depth
      type (type_dependency_id) :: id_xdiss, id_zdust, id_etot_ndcy
      type (type_horizontal_dependency_id) :: id_lat
      type (type_surface_dependency_id) :: id_wind, id_ice, id_atm_pco2, id_patm, id_fr_i
      type (type_surface_dependency_id) :: id_iron_deposition
      type (type_global_dependency_id) :: id_max_dt
      type (type_diagnostic_variable_id) :: id_total_phyto, id_total_zoo, id_total_chl
      type (type_diagnostic_variable_id) :: id_npp, id_diag_par, id_diag_temp
      type (type_diagnostic_variable_id) :: id_poc_export
      type (type_diagnostic_variable_id) :: id_denitr
      type (type_diagnostic_variable_id) :: id_ph, id_hi, id_co3, id_hco3
      type (type_diagnostic_variable_id) :: id_omega_cal, id_omega_ara, id_caco3_diss
      type (type_diagnostic_variable_id) :: id_fe3, id_fel1, id_scav, id_coll, id_precip
      type (type_surface_diagnostic_variable_id) :: id_surf_pco2, id_surf_dpco2
      type (type_surface_diagnostic_variable_id) :: id_surf_co2_flux, id_surf_o2_flux
      type (type_surface_diagnostic_variable_id) :: id_surf_kgco2, id_surf_kgo2

      logical :: active_biology, active_carbonate_chemistry
      logical :: active_air_sea_exchange, active_sediment
      real(rk) :: default_temperature, default_par, iron_source
      real(rk) :: default_salinity, default_pressure, default_density
      real(rk) :: default_wind_speed, default_ice_fraction, default_bottom_cell_thickness
      real(rk) :: atmospheric_pco2, atmospheric_o2_fraction, default_maximum_time_step
      real(rk) :: default_atm_pressure
      real(rk) :: ferat3

      integer  :: nn_morsqu, nn_sizzoo(nzoo)
      real(rk) :: rn_bmsdet(4), rn_bmspft(nfood), rn_prfzoo(nfood, nzoo)
      real(rk) :: rn_ggezoo(nzoo), rn_sigzoo(nzoo), rn_unazoo(nzoo)
      real(rk) :: rn_grazoo(nzoo), rn_grkzoo(nzoo)
      real(rk) :: rn_reszoo(nzoo), rn_retzoo(nzoo)
      real(rk) :: rn_morgel, rn_morcru, rn_motgel, rn_motcru
      real(rk) :: rn_grabac, rn_ggebac, rn_ggtbac, rn_kmobac, rn_kmfbac
      real(rk) :: rn_resbac, rn_retbac, rn_rembac
      real(rk) :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon
      real(rk) :: rn_denno3
      real(rk) :: rn_gramin, rn_holexp

      real(rk) :: rn_mutpft(npft), rn_mudpft(npft)
      real(rk) :: rn_mumpft(nphy), rn_resphy(nphy), rn_docphy(nphy), rn_domphy(nphy)
      real(rk) :: rn_kmnphy(nphy), rn_kmpphy(nphy), rn_kmfphy(nphy)
      real(rk) :: rn_qmaphy(nphy), rn_qmiphy(nphy), rn_qopphy(nphy), rn_rhfphy(nphy)
      real(rk) :: rn_alpphy(nphy), rn_thmphy(nphy)
      real(rk) :: rn_bsidia, rn_sildia, rn_munfix, rn_ferbsi, rn_silbsi, rn_kmsbsi
      real(rk) :: rn_remdsi, rn_retdsi, rn_readsi
      real(rk) :: rn_coccal, rn_discal, rn_pteara, rn_disara
      real(rk) :: rn_lyscal, rn_lysara, rn_lyoco3
      real(rk) :: rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc
      real(rk) :: rn_ag5doc, rn_ag6doc, rn_ag7doc, rn_turbf
      real(rk) :: rn_scofer, rn_scmfer
      real(rk) :: rn_ligfrn, rn_ligfrs, rn_ligdpn, rn_ligdps, rn_liglat
      real(rk) :: rn_snkpoc, rn_snkgoc, rn_snkhoc
      ! ----- PISCES iron chemistry mode -----
      logical  :: pisces_iron_chemistry
      real(rk) :: rn_pisces_ligand, rn_pisces_xlam1, rn_pisces_xlamdust
      real(rk) :: rn_pisces_kfep, rn_pisces_light
   contains
      procedure :: initialize
      procedure :: do
      procedure :: do_surface
      procedure :: do_bottom
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom), intent(inout), target :: self
      integer,                 intent(in)              :: configunit

      integer :: i

      character(len=8), parameter :: names(ntracer) = [character(len=8) :: &
         'tal', 'oxy', 'dic', 'din', 'sil', 'po4', 'fer', &
         'doc', 'dsi', 'cal', 'ara', 'gon', 'sfe', 'bfe', 'ufe', 'poc', 'goc', 'hoc', &
         'bac', 'pro', 'pte', 'mes', 'gel', 'cru', &
         'dia', 'mix', 'coc', 'pic', 'pha', 'fix', &
         'dfe', 'nfe', 'cfe', 'pfe', 'hfe', 'ffe', &
         'dch', 'nch', 'cch', 'pch', 'hch', 'fch', 'bsi']

      character(len=16), parameter :: units(ntracer) = [character(len=16) :: &
         'mol eq L-1', 'mol O2 L-1', 'mol C L-1', 'mol N L-1', 'mol Si L-1', 'mol P L-1', 'mol Fe L-1', &
         'mol C L-1', 'mol Si L-1', 'mol C L-1', 'mol C L-1', 'mol N L-1', 'mol Fe L-1', 'mol Fe L-1', &
         'mol Fe L-1', 'mol C L-1', 'mol C L-1', 'mol C L-1', &
         'mol C L-1', 'mol C L-1', 'mol C L-1', 'mol C L-1', 'mol C L-1', 'mol C L-1', &
         'mol C L-1', 'mol C L-1', 'mol C L-1', 'mol C L-1', 'mol C L-1', 'mol C L-1', &
         'mol Fe L-1', 'mol Fe L-1', 'mol Fe L-1', 'mol Fe L-1', 'mol Fe L-1', 'mol Fe L-1', &
         'g Chl L-1', 'g Chl L-1', 'g Chl L-1', 'g Chl L-1', 'g Chl L-1', 'g Chl L-1', 'mol Si L-1']

      character(len=16), parameter :: bottom_units(ntracer) = [character(len=16) :: &
         '', '', '', '', '', '', '', '', 'mol Si m-2', 'mol C m-2', 'mol C m-2', 'mol N m-2', &
         'mol Fe m-2', 'mol Fe m-2', 'mol Fe m-2', 'mol C m-2', 'mol C m-2', 'mol C m-2', &
         '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '', '']

      character(len=72), parameter :: long_names(ntracer) = [character(len=72) :: &
         'total alkalinity', 'oxygen', 'dissolved inorganic carbon', &
         'dissolved inorganic nitrogen', 'silicate', 'phosphate', 'dissolved iron', &
         'dissolved organic carbon', 'detrital silicate', 'calcite', 'aragonite', &
         'nitrogen in large particulate organic matter', &
         'iron in small particulate organic matter', 'iron in large particulate organic matter', &
         'iron in huge particulate organic matter', &
         'small particulate organic carbon', 'large particulate organic carbon', &
         'huge particulate organic carbon', &
         'bacteria carbon', 'protozooplankton carbon', 'pteropod carbon', &
         'mesozooplankton carbon', 'gelatinous zooplankton carbon', 'crustacean carbon', &
         'diatom carbon', 'mixed phytoplankton carbon', 'coccolithophore carbon', &
         'picophytoplankton carbon', 'phaeocystis carbon', 'diazotroph carbon', &
         'diatom iron', 'mixed phytoplankton iron', 'coccolithophore iron', &
         'picophytoplankton iron', 'phaeocystis iron', 'diazotroph iron', &
         'diatom chlorophyll', 'mixed phytoplankton chlorophyll', &
         'coccolithophore chlorophyll', 'picophytoplankton chlorophyll', &
         'phaeocystis chlorophyll', 'diazotroph chlorophyll', 'diatom biogenic silica']

      call self%get_parameter(self%active_biology, 'active_biology', '', &
         'activate the ported PlankTOM biological source-minus-sink core', default=.true.)
      call self%get_parameter(self%active_carbonate_chemistry, 'active_carbonate_chemistry', '', &
         'activate carbonate speciation and CaCO3 dissolution', default=.true.)
      call self%get_parameter(self%active_air_sea_exchange, 'active_air_sea_exchange', '', &
         'activate PlankTOM bgcflx CO2 and O2 air-sea exchange at the surface', default=.false.)
      call self%get_parameter(self%active_sediment, 'active_sediment', '', &
         'activate PlankTOM bottom sediment pools and remineralisation', default=.true.)

      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
      call self%get_parameter(self%default_par, 'default_par', 'W m-2', &
         'photosynthetically active radiation used when the host does not provide one', default=35.0_rk)
      call self%get_parameter(self%default_salinity, 'default_salinity', '1e-3', &
         'practical salinity used when the host does not provide one', default=35.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_pressure, 'default_pressure', 'dbar', &
         'pressure used when the host does not provide one', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_density, 'default_density', 'kg m-3', &
         'seawater density used when the host does not provide one', default=1025.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_wind_speed, 'default_wind_speed', 'm s-1', &
         'wind speed used by air-sea exchange when the host does not provide one', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_ice_fraction, 'default_ice_fraction', '1', &
         'sea-ice area fraction used by air-sea exchange when the host does not provide one', &
         default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%default_bottom_cell_thickness, 'default_bottom_cell_thickness', 'm', &
         'bottom-cell thickness used to convert sediment area pools when the host does not provide cell thickness', &
         default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%atmospheric_pco2, 'atmospheric_pco2', '1e-6', &
         'dry atmospheric CO2 mole fraction for air-sea exchange when no surface forcing is coupled', &
         default=278.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%atmospheric_o2_fraction, 'atmospheric_o2_fraction', '1', &
         'dry atmospheric O2 mole fraction for air-sea exchange', default=0.20946_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_atm_pressure, 'default_atm_pressure', 'Pa', &
         'surface air pressure used when no surface forcing is coupled', default=101325.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_maximum_time_step, 'default_maximum_time_step', 's', &
         'fallback time scale used when the host does not supply standard_variables%maximum_time_step', &
         default=86400.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%iron_source, 'iron_source', 'mol Fe m-2 d-1', &
         'prescribed dissolved iron deposition flux at the surface (e.g. atmospheric dust)', default=0.0_rk)

      call load_parameters(self)
      call rescale_preferences(self)

      do i = 1, ntracer
         select case (i)
         case (jppoc, jpsfe, jpgoc, jpgon, jpbfe, jphoc, jpufe, jpcal, jpara, jpdsi)
            ! Owned by uea_pom (pom_small / pom_large / pom_huge) — registered as state dependencies below.
            cycle
         case (jptal)
            call self%register_state_variable(self%id(i), trim(names(i)), trim(units(i)), trim(long_names(i)), &
               initial_value=initial_value(self, i), vertical_movement=vertical_velocity(i), minimum=0.0_rk, &
               standard_variable=standard_variables%alkalinity_expressed_as_mole_equivalent)
         case (jpdic)
            call self%register_state_variable(self%id(i), trim(names(i)), trim(units(i)), trim(long_names(i)), &
               initial_value=initial_value(self, i), vertical_movement=vertical_velocity(i), minimum=0.0_rk, &
               standard_variable=standard_variables%mole_concentration_of_dissolved_inorganic_carbon)
         case default
            call self%register_state_variable(self%id(i), trim(names(i)), trim(units(i)), trim(long_names(i)), &
               initial_value=initial_value(self, i), vertical_movement=vertical_velocity(i), minimum=0.0_rk)
         end select
      end do

      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_sfe, 'sfe', 'mol Fe L-1', 'iron in small particulate organic matter')
      call self%register_state_dependency(self%id_goc, 'goc', 'mol C L-1',  'large particulate organic carbon')
      call self%register_state_dependency(self%id_gon, 'gon', 'mol N L-1',  'nitrogen in large particulate organic matter')
      call self%register_state_dependency(self%id_bfe, 'bfe', 'mol Fe L-1', 'iron in large particulate organic matter')
      call self%register_state_dependency(self%id_hoc, 'hoc', 'mol C L-1',  'huge particulate organic carbon')
      call self%register_state_dependency(self%id_ufe, 'ufe', 'mol Fe L-1', 'iron in huge particulate organic matter')
      call self%register_state_dependency(self%id_cal, 'cal', 'mol C L-1',  'calcite')
      call self%register_state_dependency(self%id_ara, 'ara', 'mol C L-1',  'aragonite')
      call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'detrital silicate')

      if (self%active_sediment) then
         do i = jpdsi, jphoc
            call self%register_state_variable(self%id_sed(i), 'sed_' // trim(names(i)), trim(bottom_units(i)), &
               'sediment pool of ' // trim(long_names(i)), initial_value=0.0_rk, minimum=0.0_rk)
         end do
      end if

      call register_aggregate_contributions(self)

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_par, standard_variables%downwelling_photosynthetic_radiative_flux, required=.false.)
      call self%register_dependency(self%id_depth, standard_variables%depth)
      call self%register_horizontal_dependency(self%id_lat, standard_variables%latitude)
      call self%register_dependency(self%id_etot, 'etot', 'W m-2', &
         'photosynthetically active radiation computed by PlankTOM optics', required=.false.)
      call self%register_dependency(self%id_salt, standard_variables%practical_salinity, required=.false.)
      call self%register_dependency(self%id_pres, standard_variables%pressure, required=.false.)
      call self%register_dependency(self%id_dens, standard_variables%density, required=.false.)
      call self%register_dependency(self%id_cell_thickness, standard_variables%cell_thickness, required=.false.)
      call self%register_dependency(self%id_max_dt, standard_variables%maximum_time_step, required=.false.)
      call self%register_dependency(self%id_wind, standard_variables%wind_speed, required=.false.)
      call self%register_dependency(self%id_ice, standard_variables%ice_area_fraction, required=.false.)
      call self%register_dependency(self%id_atm_pco2, standard_variables%mole_fraction_of_carbon_dioxide_in_air, &
         required=.false.)
      call self%register_dependency(self%id_patm, standard_variables%surface_air_pressure, required=.false.)
      call self%register_dependency(self%id_iron_deposition, 'iron_deposition_flux', 'mol Fe m-2 s-1', &
         'dissolved iron deposition flux from atmospheric dust', required=.false.)

      if (self%pisces_iron_chemistry) then
         call self%register_dependency(self%id_xdiss, 'xdiss', 's-1', &
            'shear rate for PISCES colloidal pumping', required=.false.)
         call self%register_dependency(self%id_zdust, 'zdust', 'g m-3', &
            'dust concentration for PISCES dust scavenging', required=.false.)
         call self%register_dependency(self%id_etot_ndcy, 'etot_ndcy', 'W m-2', &
            'daily-mean PAR for PISCES photolysis', required=.false.)
         call self%register_dependency(self%id_fr_i, standard_variables%ice_area_fraction, required=.false.)
         call self%register_diagnostic_variable(self%id_fe3, 'Fe3', 'mol Fe L-1', 'free inorganic iron (Fe'')')
         call self%register_diagnostic_variable(self%id_fel1, 'FeL1', 'mol Fe L-1', 'ligand-complexed iron')
         call self%register_diagnostic_variable(self%id_scav, 'pisces_scav', 'mol Fe L-1 d-1', 'PISCES iron scavenging rate')
         call self%register_diagnostic_variable(self%id_coll, 'pisces_coll', 'mol Fe L-1 d-1', 'PISCES colloidal pumping rate')
         call self%register_diagnostic_variable(self%id_precip, 'pisces_precip', 'mol Fe L-1 d-1', 'PISCES Fe3+ nanoparticle precipitation rate')
      end if

      call self%register_diagnostic_variable(self%id_total_phyto, 'total_phyto', 'mol C L-1', 'total phytoplankton carbon')
      call self%register_diagnostic_variable(self%id_total_zoo, 'total_zoo', 'mol C L-1', 'total zooplankton carbon')
      call self%register_diagnostic_variable(self%id_total_chl, 'total_chl', 'g Chl L-1', 'total chlorophyll')
      call self%register_diagnostic_variable(self%id_npp, 'npp', 'mol C L-1 d-1', 'net primary production')
      call self%register_diagnostic_variable(self%id_denitr, 'denitr', 'mol N L-1 d-1', &
         'denitrification rate')
      call self%register_diagnostic_variable(self%id_poc_export, 'poc_export', 'mol C m-2 s-1', &
         'downward POC + GOC sinking flux')
      call self%register_diagnostic_variable(self%id_diag_par, 'par', 'W m-2', 'photosynthetically active radiation')
      call self%register_diagnostic_variable(self%id_diag_temp, 'temp', 'degree_Celsius', 'temperature')
      call self%register_diagnostic_variable(self%id_ph, 'pH', '1', 'pH', &
         standard_variable=standard_variables%ph_reported_on_total_scale)
      call self%register_diagnostic_variable(self%id_hi, 'hi', 'mol L-1', 'hydrogen ion concentration')
      call self%register_diagnostic_variable(self%id_co3, 'co3', 'mol L-1', 'carbonate ion concentration')
      call self%register_diagnostic_variable(self%id_hco3, 'hco3', 'mol L-1', 'bicarbonate ion concentration')
      call self%register_diagnostic_variable(self%id_omega_cal, 'omega_cal', '1', 'calcite saturation state')
      call self%register_diagnostic_variable(self%id_omega_ara, 'omega_ara', '1', 'aragonite saturation state')
      call self%register_diagnostic_variable(self%id_caco3_diss, 'caco3_diss', 'mol C L-1 d-1', 'CaCO3 dissolution')
      call self%register_diagnostic_variable(self%id_surf_pco2, 'pco2', '1e-6', 'surface ocean pCO2')
      call self%register_diagnostic_variable(self%id_surf_dpco2, 'dpco2', '1e-6', 'surface ocean minus atmospheric pCO2')
      call self%register_diagnostic_variable(self%id_surf_co2_flux, 'co2_flux', 'mol C m-2 s-1', &
         'CO2 air-sea flux, positive into the water')
      call self%register_diagnostic_variable(self%id_surf_o2_flux, 'o2_flux', 'mol O2 m-2 s-1', &
         'O2 air-sea flux, positive into the water')
      call self%register_diagnostic_variable(self%id_surf_kgco2, 'kgco2', 'm s-1', 'CO2 gas transfer velocity')
      call self%register_diagnostic_variable(self%id_surf_kgo2, 'kgo2', 'm s-1', 'O2 gas transfer velocity')
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer :: i, iz
      real(rk) :: tr(ntracer), dy(ntracer)
      real(rk) :: zoo(nzoo), phy(nphy), phy_fe(nphy), phy_chl(nphy)
      real(rk) :: temp, par, sal, pres, dens, total_phyto, total_zoo, total_chl, npp
      real(rk) :: ws_poc, ws_goc, ws_hoc, poc_export
      real(rk) :: tgf(npft), xlim6(nphy), quota_chl(nphy)
      real(rk) :: growth_c(nphy), growth_fe(nphy), growth_chl(nphy), docphy(nphy), phy_prod(nphy)
      real(rk) :: resphy_c(nphy), resphy_fe(nphy), resphy_chl(nphy)
      real(rk) :: graze(nfood, nzoo), grazoc(nzoo), grazof(nzoo), grazon(nzoo)
      real(rk) :: reszoo_c(nzoo), mgezoo(nzoo), grapoc(nzoo), grarem(nzoo), grafer(nzoo)
      real(rk) :: torgel, torcru
      real(rk) :: remdoc, rempoc, remgoc, remhoc, remsfe, rembfe, remufe, remgon
      real(rk) :: bactge, resbac, ubafer, rbafer
      real(rk) :: consum_total, organic_respiration, consump, bac_growth, si_uptake, si_remin, dsi_remin_rate
      real(rk) :: nitrfac, delo2, denitr
      real(rk) :: zsi_eq, zsi_sat, xagg, xaggfe, xaggdoc, xaggdoc2
      real(rk) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk) :: fer_extra_loss, fer_photolysis_gain, dy_sfe_coll, dy_bfe_coll, dy_ufe_coll
      real(rk) :: xdiss_val, zdust_val, etot_ndcy_val, fr_i_val
      real(rk) :: pisces_fe3, pisces_fel1, pisces_scav_d, pisces_coll_d, pisces_precip_d
      real(rk) :: cell_lat, cell_depth, ligfer, maxlig, ligz
      real(rk) :: din_uptake, din_regen, po4_uptake, po4_regen
      real(rk) :: limiter_dt_days, nutrient_demand, nutrient_available, limiter_scale, max_dt
      real(rk) :: fe_uptake, fe_regen, grarem_doc, phy_grazed, fe_grazed, chl_grazed
      real(rk) :: poc_grazed, goc_grazed, hoc_grazed
      real(rk) :: grapoc_to_poc, grapoc_to_goc, grapoc_to_hoc
      real(rk) :: sfe_in, bfe_in, ufe_in, gon_in, z_grazed, dinlim_fix, fix_from_din
      real(rk) :: bsi, bsi_loss, caco3_prod, caco3_diss, loscal, losara, prcaca, proara
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara, carbonate_diss
      real(rk) :: remcal, remara, ak13, ak23, akb3, akw3, aksp, aksara, borat
      real(rk) :: dy_zoo(nzoo), dy_phy(nphy), dy_phy_fe(nphy), dy_phy_chl(nphy)

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, rtrn)
      else
         max_dt = max(self%default_maximum_time_step, rtrn)
      end if

      _LOOP_BEGIN_

         tr = 0.0_rk
         do i = 1, ntracer
            select case (i)
            case (jppoc, jpsfe, jpgoc, jpgon, jpbfe, jphoc, jpufe, jpcal, jpara, jpdsi)
               cycle
            end select
            _GET_(self%id(i), tr(i))
         end do
         _GET_(self%id_poc, tr(jppoc))
         _GET_(self%id_sfe, tr(jpsfe))
         _GET_(self%id_goc, tr(jpgoc))
         _GET_(self%id_gon, tr(jpgon))
         _GET_(self%id_bfe, tr(jpbfe))
         _GET_(self%id_hoc, tr(jphoc))
         _GET_(self%id_ufe, tr(jpufe))
         _GET_(self%id_cal, tr(jpcal))
         _GET_(self%id_ara, tr(jpara))
         _GET_(self%id_dsi, tr(jpdsi))
         do i = 1, ntracer
            tr(i) = max(tr(i), 0.0_rk)
         end do
         do iz = 1, nzoo
            zoo(iz) = tr(jppro + iz - 1)
         end do
         do i = 1, nphy
            phy(i) = tr(jpdia + i - 1)
            phy_fe(i) = tr(jpdfe + i - 1)
            phy_chl(i) = tr(jpdch + i - 1)
         end do

         if (_AVAILABLE_(self%id_temp)) then
            _GET_(self%id_temp, temp)
         else
            temp = self%default_temperature
         end if
         if (_AVAILABLE_(self%id_etot)) then
            _GET_(self%id_etot, par)
         else if (_AVAILABLE_(self%id_par)) then
            _GET_(self%id_par, par)
         else
            par = self%default_par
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
         sal = max(sal, 0.0_rk)
         pres = max(pres, 0.0_rk)
         dens = max(dens, rtrn)

         dy = 0.0_rk
         npp = 0.0_rk
         denitr = 0.0_rk
         ph = 0.0_rk
         hi = 0.0_rk
         co3 = 0.0_rk
         hco3 = 0.0_rk
         omega_cal = 0.0_rk
         omega_ara = 0.0_rk
         carbonate_diss = 0.0_rk

         if (self%active_biology) then
            call phytoplankton_growth(tr, phy, phy_fe, phy_chl, temp, par, self%rn_mutpft, self%rn_mudpft, &
               self%rn_kmpphy, self%rn_kmnphy, self%rn_sildia, self%rn_munfix, self%rn_qmiphy, &
               self%rn_qmaphy, self%rn_qopphy, self%rn_rhfphy, self%rn_kmfphy, self%rn_mumpft, &
               self%rn_resphy, self%rn_alpphy, self%rn_thmphy, self%rn_docphy, self%rn_domphy, &
               self%rn_ferbsi, self%rn_silbsi, self%rn_kmsbsi, self%rn_bsidia, tgf, xlim6, quota_chl, &
               growth_c, growth_fe, growth_chl, docphy, resphy_c, resphy_fe, resphy_chl, si_uptake)

            call zooplankton_grazing(tr(jppoc), tr(jpgoc), tr(jphoc), tr(jpbac), tr(jpsfe), tr(jpbfe), &
               tr(jpufe), tr(jpgon), zoo, phy, phy_fe, temp, tgf, self%ferat3, self%nn_morsqu, &
               self%rn_prfzoo, self%rn_ggezoo, self%rn_unazoo, self%rn_grazoo, self%rn_grkzoo, &
               self%rn_reszoo, self%rn_retzoo, self%rn_morgel, self%rn_morcru, self%rn_motgel, &
               self%rn_motcru, self%rn_gramin, self%rn_holexp, graze, grazoc, grazof, reszoo_c, &
               mgezoo, grapoc, grarem, grafer, torgel, torcru, grazon=grazon)

            call bacterial_remineralisation(tr(jpdoc), tr(jppoc), tr(jpgoc), tr(jphoc), tr(jpsfe), tr(jpbfe), &
               tr(jpufe), tr(jpgon), tr(jpfer), tr(jpoxy), tr(jpbac), temp, tgf(1), self%ferat3, &
               self%rn_grabac, self%rn_rembac, self%rn_kmobac, self%rn_gbadoc, self%rn_gbapoc, &
               self%rn_gbagoc, self%rn_gbahoc, self%rn_gbagon, self%rn_ggebac, self%rn_ggtbac, &
               self%rn_kmfbac, self%rn_resbac, self%rn_retbac, remdoc, rempoc, remgoc, remhoc, &
               remsfe, rembfe, remufe, bactge, resbac, ubafer, rbafer, consum_total, remgon=remgon)
            bac_growth = bactge * (remdoc + rempoc + remgoc + remhoc)
            organic_respiration = consum_total + sum(resphy_c) + sum(reszoo_c) + sum(grarem * self%rn_sigzoo)
            ! `consump` carries the variable-N:C correction for GOC remineralisation:
            ! GOC bulk-C contribution is swapped for the GON-derived flux (remgon*ratc2n =
            ! remgon/redfield_nc). It is used ONLY for DIN regeneration so that the
            ! preferential-N-remineralisation pathway is preserved on the nitrogen side.
            ! PO4 regeneration deliberately uses `organic_respiration` (fixed Redfield) so
            ! that the bacterial GOC -> PO4 release matches what the static aggregate
            ! `total_phosphorus` measures (see pom.F90 / register_aggregate_contributions).
            ! This keeps total phosphorus conservative; the cost is dropping the variable-
            ! N:C signal on the P side, which is the weaker science use of GON.
            consump = organic_respiration - remgoc + remgon / redfield_nc

            phy_prod = growth_c + docphy
            dinlim_fix = tr(jpdin) / (tr(jpdin) + self%rn_kmnphy(6) + rtrn)
            fix_from_din = dinlim_fix / (xlim6(6) + rtrn)

            ! PlankTOM bgcnul.F90 protects nutrient pools before source terms are applied.
            ! FABM source terms are per day, so compare one biology-step demand with inventory.
            limiter_dt_days = max(max_dt / rday, rtrn)
            nutrient_demand = sum(phy_prod) * redfield_pc
            nutrient_available = max(0.0_rk, (tr(jppo4) - 1.0e-10_rk * redfield_pc) / limiter_dt_days &
                                      + organic_respiration * redfield_pc)
            if (nutrient_demand > nutrient_available) then
               limiter_scale = max(0.0_rk, min(1.0_rk, nutrient_available / (nutrient_demand + rtrn)))
               growth_c = growth_c * limiter_scale
               growth_fe = growth_fe * limiter_scale
               growth_chl = growth_chl * limiter_scale
               docphy = docphy * limiter_scale
               si_uptake = si_uptake * limiter_scale
               phy_prod = growth_c + docphy
            end if

            nutrient_demand = sum(phy_prod(1:5)) * redfield_nc + phy_prod(6) * redfield_nc * fix_from_din
            nutrient_available = max(0.0_rk, (tr(jpdin) - 1.0e-10_rk) / limiter_dt_days + consump * redfield_nc)
            if (nutrient_demand > nutrient_available) then
               limiter_scale = max(0.0_rk, min(1.0_rk, nutrient_available / (nutrient_demand + rtrn)))
               growth_c = growth_c * limiter_scale
               growth_fe = growth_fe * limiter_scale
               growth_chl = growth_chl * limiter_scale
               docphy = docphy * limiter_scale
               si_uptake = si_uptake * limiter_scale
               phy_prod = growth_c + docphy
            end if

            call limit_phyto_bacteria_losses(limiter_dt_days, phy, phy_fe, phy_chl, tr(jpbac), &
               growth_c, growth_fe, growth_chl, resphy_c, resphy_fe, resphy_chl, bac_growth, resbac, graze)
            call limit_goc_grazing(limiter_dt_days, tr(jpgon), graze)
            call update_grazing_fluxes(tr(jppoc), tr(jpgoc), tr(jphoc), tr(jpsfe), tr(jpbfe), tr(jpufe), &
               tr(jpgon), phy, phy_fe, self%ferat3, self%rn_ggezoo, self%rn_unazoo, reszoo_c, graze, &
               grazoc, grazof, mgezoo, grapoc, grarem, grafer, grazon=grazon)
            call limit_zoo_losses(limiter_dt_days, self%rn_gramin, zoo, reszoo_c, mgezoo, grazoc, &
               graze, torgel, torcru)

            consum_total = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
            organic_respiration = consum_total + sum(resphy_c) + sum(reszoo_c) + sum(grarem * self%rn_sigzoo)
            consump = organic_respiration - remgoc + remgon / redfield_nc

            ! Denitrification (NEMO bgcnul.F90:69-76, bgcbio.F90:216-219).
            ! Smooth O2-limited switch: nitrfac -> 0 at high O2, -> 1 at suboxia.
            ! 0.8 HNO3 + (CH2O)x -> 0.4 N2 + O2 + ...  =>  denitr = 0.8 * (rato2c*resp - delo2).
            nitrfac = max(-0.5_rk, (self%rn_denno3 - tr(jpoxy)) &
               / (2.0_rk * self%rn_denno3 + tr(jpoxy)))
            nitrfac = (sin(nitrfac * 3.141592653589793_rk) + 1.0_rk) / 2.0_rk
            delo2  = rato2c * organic_respiration * (1.0_rk - nitrfac)
            denitr = 0.8_rk * rato2c * organic_respiration * nitrfac

            din_uptake = sum(phy_prod) * redfield_nc
            din_uptake = din_uptake - phy_prod(6) * redfield_nc * (1.0_rk - fix_from_din)
            din_regen = consump * redfield_nc
            dy(jpdin) = dy(jpdin) - din_uptake + din_regen - denitr

            po4_uptake = sum(phy_prod) * redfield_pc
            po4_regen = organic_respiration * redfield_pc
            dy(jppo4) = dy(jppo4) - po4_uptake + po4_regen

            ! PISCES-v2 BSi dissolution (bgcsnk.F90:218-228), R.Y. Jul 2025.
            ! zsi_eq is in umol/L; tr(jpsil) is in mol/L, hence the 1e6 conversion.
            zsi_eq = 10.0_rk ** (6.44_rk - 968.0_rk / (temp + deg_kelvin))
            zsi_sat = max(0.0_rk, (zsi_eq - tr(jpsil) * 1.0e6_rk) / zsi_eq)
            dsi_remin_rate = self%rn_remdsi * ( &
               0.225_rk * (1.0_rk + temp / 15.0_rk) * zsi_sat &
               + 0.775_rk * ((1.0_rk + temp / 400.0_rk) ** 4 * zsi_sat) ** 9)
            si_remin = dsi_remin_rate * tr(jpdsi)
            bsi = tr(jpbsi)
            bsi_loss = (resphy_c(1) + sum(graze(10, :))) * bsi / (phy(1) + rtrn)
            dy(jpsil) = dy(jpsil) - si_uptake + si_remin
            dy(jpbsi) = dy(jpbsi) + si_uptake - bsi_loss
            dy(jpdsi) = dy(jpdsi) + bsi_loss - si_remin

            call particle_aggregation(tr, self%rn_turbf, self%rn_ag1poc, self%rn_ag2poc, self%rn_ag3poc, &
               self%rn_ag4poc, self%rn_ag5doc, self%rn_ag6doc, self%rn_ag7doc, xagg, xaggfe, xaggdoc, xaggdoc2)

            ! Lat x depth ligand field (matches NEMO PlankTOM trcini_planktom.F90:732-743).
            ! North of rn_liglat: maxlig = rn_ligfrn at the surface ligand "transition" depth rn_ligdpn.
            ! South of rn_liglat: maxlig ramps to rn_ligfrs over a 10-degree band; ligz ramps to rn_ligdps.
            ! Ligand is 0 above ligz, ramps to maxlig between ligz and 2*ligz.
            _GET_HORIZONTAL_(self%id_lat, cell_lat)
            _GET_(self%id_depth, cell_depth)
            maxlig = self%rn_ligfrs + min(max(cell_lat + self%rn_liglat, 0.0_rk), 10.0_rk) / 10.0_rk &
                     * (self%rn_ligfrn - self%rn_ligfrs)
            ligz = self%rn_ligdpn + min(max(-cell_lat - self%rn_liglat, 0.0_rk), 10.0_rk) / 10.0_rk &
                   * (self%rn_ligdps - self%rn_ligdpn)
            ligfer = max(min(cell_depth - ligz, ligz), 0.0_rk) / ligz * maxlig

            ! rbafer already nets bacterial uptake against the remsfe/rembfe/remufe particulate-Fe release;
            ! adding the raw particulate flux as well would double-count remineralised iron.
            fe_regen = sum(grafer) + sum(resphy_fe) + sum(reszoo_c) * self%ferat3 + rbafer
            fe_uptake = sum(growth_fe)

            fer_extra_loss      = 0.0_rk
            fer_photolysis_gain = 0.0_rk
            dy_sfe_coll         = 0.0_rk
            dy_bfe_coll         = 0.0_rk
            dy_ufe_coll         = 0.0_rk
            pisces_fe3          = 0.0_rk
            pisces_fel1         = 0.0_rk
            pisces_scav_d       = 0.0_rk
            pisces_coll_d       = 0.0_rk
            pisces_precip_d     = 0.0_rk

            if (self%pisces_iron_chemistry) then
               ! Optional PISCES-mode forcings: xdiss (shear), zdust (dust column conc),
               ! etot_ndcy (daily-mean PAR), fr_i (ice fraction). All fall back to safe
               ! defaults (shear=0.01 1/s like PISCES below-MLD; zdust=0; etot_ndcy=etot;
               ! fr_i=0) so the toggle works even without external dust/MLD coupling.
               if (_AVAILABLE_(self%id_xdiss)) then
                  _GET_(self%id_xdiss, xdiss_val)
               else
                  xdiss_val = 0.01_rk
               end if
               if (_AVAILABLE_(self%id_zdust)) then
                  _GET_(self%id_zdust, zdust_val)
               else
                  zdust_val = 0.0_rk
               end if
               if (_AVAILABLE_(self%id_etot_ndcy)) then
                  _GET_(self%id_etot_ndcy, etot_ndcy_val)
               else
                  etot_ndcy_val = par
               end if
               if (_AVAILABLE_HORIZONTAL_(self%id_fr_i)) then
                  _GET_SURFACE_(self%id_fr_i, fr_i_val)
               else
                  fr_i_val = 0.0_rk
               end if

               call iron_pisces_chemistry(tr, tr(jpfer), tr(jpdoc), hi, temp, sal, &
                  etot_ndcy_val, fr_i_val, cell_lat, cell_depth, xdiss_val, zdust_val, &
                  self%rn_pisces_ligand, self%rn_pisces_xlam1, self%rn_pisces_xlamdust, &
                  self%rn_pisces_kfep, self%rn_pisces_light, &
                  xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, &
                  fer_extra_loss, fer_photolysis_gain, &
                  dy_sfe_coll, dy_bfe_coll, dy_ufe_coll, &
                  pisces_fe3, pisces_fel1, pisces_scav_d, pisces_coll_d, pisces_precip_d)

               ! Inline Fe-availability limiter: bound the explicit fer drains by what
               ! fer can supply per day. Photolysis offsets demand.
               nutrient_demand    = fe_uptake + ubafer + xscave + fer_extra_loss
               nutrient_available = max(0.0_rk, (tr(jpfer) - 1.0e-13_rk) / max(limiter_dt_days, rtrn) &
                                                + fe_regen + fer_photolysis_gain)
               if (nutrient_demand > nutrient_available) then
                  limiter_scale  = max(0.0_rk, min(1.0_rk, nutrient_available / (nutrient_demand + rtrn)))
                  xscave         = xscave         * limiter_scale
                  xscave_to_sfe  = xscave_to_sfe  * limiter_scale
                  xscave_to_bfe  = xscave_to_bfe  * limiter_scale
                  xscave_to_ufe  = xscave_to_ufe  * limiter_scale
                  fer_extra_loss = fer_extra_loss * limiter_scale
                  ubafer         = ubafer         * limiter_scale
               else
                  limiter_scale = 1.0_rk
               end if
            else
               call iron_demand(tr, temp, ligfer, self%rn_scmfer, self%rn_scofer, limiter_dt_days, &
                  fe_uptake, ubafer, fe_regen, xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, limiter_scale)
            end if

            if (limiter_scale < 1.0_rk) then
               growth_c   = growth_c   * limiter_scale
               growth_fe  = growth_fe  * limiter_scale
               growth_chl = growth_chl * limiter_scale
               si_uptake  = si_uptake  * limiter_scale
               phy_prod   = growth_c + docphy
               fe_uptake  = sum(growth_fe)
            end if
            dy(jpfer) = dy(jpfer) - fe_uptake + fe_regen - ubafer - xscave &
                                  - fer_extra_loss + fer_photolysis_gain

            grarem_doc = sum(grarem * (1.0_rk - self%rn_sigzoo))
            dy(jpdoc) = dy(jpdoc) + sum(docphy) + grarem_doc + resbac / 3.0_rk - remdoc &
                      - xaggdoc - xaggdoc2

            grapoc_to_poc = 0.0_rk
            grapoc_to_goc = 0.0_rk
            grapoc_to_hoc = 0.0_rk
            sfe_in = 0.0_rk
            bfe_in = 0.0_rk
            ufe_in = 0.0_rk
            gon_in = 0.0_rk
            do iz = 1, nzoo
               select case (self%nn_sizzoo(iz))
               case (0)
                  grapoc_to_poc = grapoc_to_poc + grapoc(iz)
                  sfe_in = sfe_in + grapoc(iz) * grazof(iz) / (grazoc(iz) + rtrn)
               case (1)
                  grapoc_to_goc = grapoc_to_goc + grapoc(iz)
                  bfe_in = bfe_in + grapoc(iz) * grazof(iz) / (grazoc(iz) + rtrn)
                  gon_in = gon_in + grapoc(iz) * grazon(iz) / (grazoc(iz) + rtrn)
               case default
                  grapoc_to_hoc = grapoc_to_hoc + grapoc(iz)
                  ufe_in = ufe_in + grapoc(iz) * grazof(iz) / (grazoc(iz) + rtrn)
               end select
            end do

            poc_grazed = sum(graze(1, :))
            goc_grazed = sum(graze(2, :))
            hoc_grazed = sum(graze(3, :))
            ! gel/cru mortality (torgel/torcru) feeds HOC; iron equivalent goes to UFE.
            ! HOC carries implicit Redfield N, so its remin contributes to DIN via
            ! bacterial consum_total -> din_regen pathway (no GON term needed here).
            ! resbac splits 3 ways in NEMO bgcbio.F90: 1/3 -> DOC (line 408), 1/3 -> POC
            ! (line 455), 1/3 -> consum (line 201) which feeds DIC/PO4. Without the POC
            ! third, 1/3 of bacterial respiration carbon (and its Redfield P) is destroyed
            ! each step.
            dy(jppoc) = dy(jppoc) + grapoc_to_poc - rempoc - poc_grazed - xagg + xaggdoc + resbac / 3.0_rk
            dy(jpgoc) = dy(jpgoc) + grapoc_to_goc - remgoc - goc_grazed + xagg + xaggdoc2
            dy(jphoc) = dy(jphoc) + grapoc_to_hoc + torgel + torcru - remhoc - hoc_grazed
            dy(jpgon) = dy(jpgon) + gon_in - remgon - goc_grazed * redfield_nc &
                      + (xagg + xaggdoc2) * redfield_nc

            call iron_particle_dy(tr, self%ferat3, sfe_in, bfe_in, ufe_in, &
               remsfe, rembfe, remufe, xaggfe, torgel, torcru, poc_grazed, goc_grazed, hoc_grazed, &
               xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, dy(jpsfe), dy(jpbfe), dy(jpufe))

            ! Colloidal pumping of FeL to particles (PISCES eq 61a/b). Zero in baseline mode.
            dy(jpsfe) = dy(jpsfe) + dy_sfe_coll
            dy(jpbfe) = dy(jpbfe) + dy_bfe_coll
            dy(jpufe) = dy(jpufe) + dy_ufe_coll

            dy(jpbac) = dy(jpbac) + bac_growth - resbac - sum(graze(4, :))

            dy_zoo = 0.0_rk
            do iz = 1, nzoo
               z_grazed = sum(graze(4 + iz, :))
               dy_zoo(iz) = dy_zoo(iz) + mgezoo(iz) * grazoc(iz) - reszoo_c(iz) - z_grazed
            end do
            dy_zoo(4) = dy_zoo(4) - torgel
            dy_zoo(5) = dy_zoo(5) - torcru
            do iz = 1, nzoo
               dy(jppro + iz - 1) = dy(jppro + iz - 1) + dy_zoo(iz)
            end do

            dy_phy = 0.0_rk
            dy_phy_fe = 0.0_rk
            dy_phy_chl = 0.0_rk
            do i = 1, nphy
               phy_grazed = sum(graze(9 + i, :))
               dy_phy(i) = dy_phy(i) + growth_c(i) - resphy_c(i) - phy_grazed
               fe_grazed = phy_grazed * phy_fe(i) / (phy(i) + rtrn)
               chl_grazed = phy_grazed * phy_chl(i) / (phy(i) + rtrn)
               dy_phy_fe(i) = dy_phy_fe(i) + growth_fe(i) - resphy_fe(i) - fe_grazed
               dy_phy_chl(i) = dy_phy_chl(i) + growth_chl(i) - resphy_chl(i) - chl_grazed
            end do
            do i = 1, nphy
               dy(jpdia + i - 1) = dy(jpdia + i - 1) + dy_phy(i)
               dy(jpdfe + i - 1) = dy(jpdfe + i - 1) + dy_phy_fe(i)
               dy(jpdch + i - 1) = dy(jpdch + i - 1) + dy_phy_chl(i)
            end do

            prcaca = self%rn_coccal * growth_c(3)
            loscal = self%rn_coccal * (resphy_c(3) + sum(graze(12, :)))
            proara = self%rn_pteara * mgezoo(2) * grazoc(2)
            losara = self%rn_pteara * (reszoo_c(2) + sum(graze(6, 3:nzoo)))
            caco3_prod = prcaca + proara
            caco3_diss = self%rn_discal * loscal + self%rn_disara * losara
            dy(jpcal) = dy(jpcal) + (1.0_rk - self%rn_discal) * loscal
            dy(jpara) = dy(jpara) + (1.0_rk - self%rn_disara) * losara
            dy(jpdic) = dy(jpdic) - sum(phy_prod) + organic_respiration - caco3_prod + caco3_diss
            dy(jptal) = dy(jptal) + alknut * (sum(phy_prod) - organic_respiration) &
               - 2.0_rk * caco3_prod + 2.0_rk * caco3_diss + denitr
            dy(jpoxy) = dy(jpoxy) + rato2c * sum(phy_prod) - delo2 &
               - phy_prod(6) * redfield_nc * (1.0_rk - fix_from_din) * 1.25_rk

            npp = sum(phy_prod) - sum(resphy_c)
         end if

         if (self%active_carbonate_chemistry) then
            call carbonate_speciation(tr(jptal), tr(jpdic), temp, sal, pres, dens, &
               hi, ph, co3, hco3, omega_cal, omega_ara, ak13, ak23, akb3, akw3, aksp, aksara, borat)
            ! NEMO bgclys.F90:171 puts /rjjss INSIDE the exponentiation, so the
            ! per-second rate scales as rjjss**(-rn_lyoco3). Our convention is per-day in dy
            ! (one /rday at _ADD_SOURCE_), so multiply the result by rday once to compensate.
            ! For the typical rn_lyoco3 = 2, this corrects an 86400x rate overshoot.
            remcal = (max(tr(jpcal) * self%rn_lyscal / rday * max(1.0_rk - omega_cal, 0.0_rk), 0.0_rk) &
                     ** self%rn_lyoco3) * rday
            remara = (max(tr(jpara) * self%rn_lysara / rday * max(1.0_rk - omega_ara, 0.0_rk), 0.0_rk) &
                     ** self%rn_lyoco3) * rday
            remcal = min(remcal, tr(jpcal))
            remara = min(remara, tr(jpara))
            carbonate_diss = remcal + remara
            dy(jpcal) = dy(jpcal) - remcal
            dy(jpara) = dy(jpara) - remara
            dy(jptal) = dy(jptal) + 2.0_rk * carbonate_diss
            dy(jpdic) = dy(jpdic) + carbonate_diss
         end if

         ! Posthoc positivity guards for dissolved tracers — keep dy from
         ! draining a cell below its floor in one BGC step. The upstream
         ! limiters at the start of the do-loop don't see every sink (e.g.
         ! denitrification on din, aerobic respiration on oxy when nitrfac
         ! is mid-transition); these guards close that gap so the BGC source
         ! is positivity-preserving on its own. Required to keep the iron
         ! runaway feedback (fer-leak → biology → particles → sediment → fer)
         ! from bootstrapping under FABMOS check_state(repair=True).
         dy(jpdin) = max(dy(jpdin), -(tr(jpdin) - 1.0e-10_rk) / max(limiter_dt_days, rtrn))
         dy(jpoxy) = max(dy(jpoxy), -(tr(jpoxy) - 1.0e-10_rk) / max(limiter_dt_days, rtrn))
         dy(jppo4) = max(dy(jppo4), -(tr(jppo4) - 1.0e-10_rk * redfield_pc) / max(limiter_dt_days, rtrn))
         dy(jpsil) = max(dy(jpsil), -(tr(jpsil) - 1.0e-10_rk) / max(limiter_dt_days, rtrn))
         dy(jpfer) = max(dy(jpfer), -(tr(jpfer) - 1.0e-13_rk) / max(limiter_dt_days, rtrn))

         do i = 1, ntracer
            select case (i)
            case (jppoc, jpsfe, jpgoc, jpgon, jpbfe, jphoc, jpufe, jpcal, jpara, jpdsi)
               cycle
            end select
            _ADD_SOURCE_(self%id(i), dy(i) / rday)
         end do
         _ADD_SOURCE_(self%id_poc, dy(jppoc) / rday)
         _ADD_SOURCE_(self%id_sfe, dy(jpsfe) / rday)
         _ADD_SOURCE_(self%id_goc, dy(jpgoc) / rday)
         _ADD_SOURCE_(self%id_gon, dy(jpgon) / rday)
         _ADD_SOURCE_(self%id_bfe, dy(jpbfe) / rday)
         _ADD_SOURCE_(self%id_hoc, dy(jphoc) / rday)
         _ADD_SOURCE_(self%id_ufe, dy(jpufe) / rday)
         _ADD_SOURCE_(self%id_cal, dy(jpcal) / rday)
         _ADD_SOURCE_(self%id_ara, dy(jpara) / rday)
         _ADD_SOURCE_(self%id_dsi, dy(jpdsi) / rday)

         total_phyto = sum(phy)
         total_zoo = sum(zoo)
         total_chl = sum(phy_chl)
         ws_poc = self%rn_snkpoc / rday
         ws_goc = self%rn_snkgoc / rday
         ws_hoc = self%rn_snkhoc / rday
         poc_export = (tr(jppoc) * ws_poc + tr(jpgoc) * ws_goc + tr(jphoc) * ws_hoc) * 1000.0_rk

         _SET_DIAGNOSTIC_(self%id_total_phyto, total_phyto)
         _SET_DIAGNOSTIC_(self%id_total_zoo, total_zoo)
         _SET_DIAGNOSTIC_(self%id_total_chl, total_chl)
         _SET_DIAGNOSTIC_(self%id_npp, npp)
         _SET_DIAGNOSTIC_(self%id_denitr, denitr)
         _SET_DIAGNOSTIC_(self%id_poc_export, poc_export)
         _SET_DIAGNOSTIC_(self%id_diag_par, par)
         _SET_DIAGNOSTIC_(self%id_diag_temp, temp)
         _SET_DIAGNOSTIC_(self%id_ph, ph)
         _SET_DIAGNOSTIC_(self%id_hi, hi)
         _SET_DIAGNOSTIC_(self%id_co3, co3)
         _SET_DIAGNOSTIC_(self%id_hco3, hco3)
         _SET_DIAGNOSTIC_(self%id_omega_cal, omega_cal)
         _SET_DIAGNOSTIC_(self%id_omega_ara, omega_ara)
         _SET_DIAGNOSTIC_(self%id_caco3_diss, carbonate_diss)
         if (self%pisces_iron_chemistry) then
            _SET_DIAGNOSTIC_(self%id_fe3, pisces_fe3)
            _SET_DIAGNOSTIC_(self%id_fel1, pisces_fel1)
            _SET_DIAGNOSTIC_(self%id_scav, pisces_scav_d)
            _SET_DIAGNOSTIC_(self%id_coll, pisces_coll_d)
            _SET_DIAGNOSTIC_(self%id_precip, pisces_precip_d)
         end if

      _LOOP_END_
   end subroutine do

   subroutine limit_goc_grazing(dt_days, gon, graze)
      ! Cap zoo grazing on GOC so the Redfield-N demand on the GON pool stays
      ! within available inventory. Zoo eats GOC food at Redfield N:C (see
      ! grazing.F90 n_food); if gon < goc_grazed * redfield_nc * dt the GON
      ! pool would go negative, which the floor clamp would then patch up
      ! non-conservatively. Scaling graze(2,:) keeps everything balanced and
      ! gives zoo a Liebig-style ceiling on N-poor detritus.
      real(rk), intent(in)    :: dt_days, gon
      real(rk), intent(inout) :: graze(nfood, nzoo)

      real(rk) :: goc_grazed_total, n_demand, available, scale
      real(rk), parameter :: gon_floor = 1.0e-12_rk

      goc_grazed_total = sum(graze(2, :))
      if (goc_grazed_total <= 0.0_rk) return
      n_demand = goc_grazed_total * redfield_nc * dt_days
      available = max(gon - gon_floor, 0.0_rk)
      if (n_demand > available) then
         scale = max(0.0_rk, min(1.0_rk, available / (n_demand + rtrn)))
         graze(2, :) = graze(2, :) * scale
      end if
   end subroutine limit_goc_grazing

   subroutine limit_phyto_bacteria_losses(dt_days, phy, phy_fe, phy_chl, bac, growth_c, growth_fe, growth_chl, &
      resphy_c, resphy_fe, resphy_chl, bac_growth, resbac, graze)
      real(rk), intent(in)    :: dt_days, phy(nphy), phy_fe(nphy), phy_chl(nphy), bac
      real(rk), intent(in)    :: growth_c(nphy), growth_fe(nphy), growth_chl(nphy), bac_growth
      real(rk), intent(inout) :: resphy_c(nphy), resphy_fe(nphy), resphy_chl(nphy), resbac
      real(rk), intent(inout) :: graze(nfood, nzoo)

      integer :: i
      real(rk) :: candidate, loss, available, scale

      do i = 1, nphy
         loss = resphy_c(i) + sum(graze(9 + i, :))
         candidate = phy(i) + (growth_c(i) - loss) * dt_days
         if (candidate < 0.0_rk) then
            resphy_c(i) = 0.0_rk
            graze(9 + i, :) = 0.0_rk
         end if

         loss = resphy_fe(i) + sum(graze(9 + i, :)) * phy_fe(i) / (phy(i) + rtrn)
         candidate = phy_fe(i) + (growth_fe(i) - loss) * dt_days
         if (candidate < 0.0_rk) then
            resphy_fe(i) = 0.0_rk
            graze(9 + i, :) = 0.0_rk
         end if

         loss = resphy_chl(i) + sum(graze(9 + i, :)) * phy_chl(i) / (phy(i) + rtrn)
         candidate = phy_chl(i) + (growth_chl(i) - loss) * dt_days
         if (candidate < 0.0_rk) then
            resphy_chl(i) = 0.0_rk
            graze(9 + i, :) = 0.0_rk
         end if
      end do

      loss = resbac + sum(graze(4, :))
      available = bac + bac_growth * dt_days - 1.0e-10_rk
      if (loss * dt_days > available) then
         scale = max(0.0_rk, min(1.0_rk, available / (loss * dt_days + rtrn)))
         resbac = resbac * scale
         graze(4, :) = graze(4, :) * scale
      end if
   end subroutine limit_phyto_bacteria_losses

   subroutine limit_zoo_losses(dt_days, biomass_floor, zoo, reszoo_c, mgezoo, grazoc, graze, torgel, torcru)
      real(rk), intent(in)    :: dt_days, biomass_floor, zoo(nzoo), mgezoo(nzoo), grazoc(nzoo)
      real(rk), intent(inout) :: reszoo_c(nzoo), graze(nfood, nzoo), torgel, torcru

      integer :: iz
      real(rk) :: gain, loss, available, scale, floor_conc

      floor_conc = max(biomass_floor, 0.0_rk)
      do iz = 1, nzoo
         gain = mgezoo(iz) * grazoc(iz)
         loss = reszoo_c(iz) + sum(graze(4 + iz, :))
         if (iz == 4) loss = loss + torgel
         if (iz == 5) loss = loss + torcru

         available = zoo(iz) + gain * dt_days - floor_conc
         if (loss * dt_days > available) then
            scale = max(0.0_rk, min(1.0_rk, available / (loss * dt_days + rtrn)))
            reszoo_c(iz) = reszoo_c(iz) * scale
            graze(4 + iz, :) = graze(4 + iz, :) * scale
            if (iz == 4) torgel = torgel * scale
            if (iz == 5) torcru = torcru * scale
         end if
      end do
   end subroutine limit_zoo_losses

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      ! FABM surface fluxes use [state-unit * m s-1]; PlankTOM tracers are mol L-1,
      ! so mol m-2 s-1 fluxes are multiplied by 1e-3 m3 L-1.
      real(rk), parameter :: surface_flux_conv = 1.0e-3_rk

      real(rk) :: tal, dic, oxy, temp, sal, pres, dens, wind, ice, atm_pco2, patm
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk) :: ak13, ak23, akb3, akw3, aksp, aksara, borat
      real(rk) :: carbonate_alkalinity, h2co3, ztkel, vapor
      real(rk) :: kgco2, kgo2, pco2_air, pco2_water, dpco2
      real(rk) :: co2_flux, o2_flux, chemc_co2, chemc_o2
      real(rk) :: iron_dep_flux, fe_deposition_flux

      _SURFACE_LOOP_BEGIN_
         ! iron_source is a constant prescribed Fe deposition (e.g. atmospheric
         ! background), independent of dust. Dust-derived Fe and Si are handled
         ! by the uea/planktom_dust module.
         fe_deposition_flux = self%iron_source / rday
         if (_AVAILABLE_HORIZONTAL_(self%id_iron_deposition)) then
            _GET_SURFACE_(self%id_iron_deposition, iron_dep_flux)
            fe_deposition_flux = fe_deposition_flux + max(iron_dep_flux, 0.0_rk)
         end if
         _ADD_SURFACE_FLUX_(self%id(jpfer), fe_deposition_flux * surface_flux_conv)

         pco2_water = 0.0_rk
         dpco2 = 0.0_rk
         co2_flux = 0.0_rk
         o2_flux = 0.0_rk
         kgco2 = 0.0_rk
         kgo2 = 0.0_rk

         if (self%active_air_sea_exchange) then
            _GET_(self%id(jptal), tal)
            _GET_(self%id(jpdic), dic)
            _GET_(self%id(jpoxy), oxy)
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
            chemc_o2 = o2_solubility(temp, max(sal, 0.0_rk))
            call gas_transfer_velocity(temp, max(wind, 0.0_rk), min(max(ice, 0.0_rk), 1.0_rk), kgco2, kgo2)

            co2_flux = kgco2 * (pco2_air * chemc_co2 - h2co3)
            o2_flux = kgo2 * (self%atmospheric_o2_fraction * chemc_o2 * (patm - vapor) - oxy)
            pco2_water = h2co3 / max(chemc_co2, rtrn)
            dpco2 = min(pco2_water - pco2_air, 4000.0_rk)

            _ADD_SURFACE_FLUX_(self%id(jpdic), co2_flux)
            _ADD_SURFACE_FLUX_(self%id(jpoxy), o2_flux)
         end if

         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_pco2, pco2_water)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_dpco2, dpco2)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_co2_flux, co2_flux * 1000.0_rk)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_o2_flux, o2_flux * 1000.0_rk)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_kgco2, kgco2)
         _SET_SURFACE_DIAGNOSTIC_(self%id_surf_kgo2, kgo2)
      _SURFACE_LOOP_END_
   end subroutine do_surface

   subroutine do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class (type_uea_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_

      integer :: i
      real(rk) :: tr(ntracer), sed(ntracer), sed_conc(ntracer), rem(ntracer)
      real(rk) :: dep_area(ntracer), sediment_source(ntracer)
      real(rk) :: temp, sal, pres, dens, h, max_dt
      real(rk) :: ws_poc_eff, ws_goc_eff, ws_hoc_eff
      real(rk) :: sil_flux, po4_flux, oxy_flux, din_flux, fer_flux, dic_flux, tal_flux

      if (.not. self%active_sediment) return

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, rtrn)
      else
         max_dt = max(self%default_maximum_time_step, rtrn)
      end if

      _BOTTOM_LOOP_BEGIN_

         tr = 0.0_rk
         do i = 1, ntracer
            select case (i)
            case (jppoc, jpsfe, jpgoc, jpgon, jpbfe, jphoc, jpufe, jpcal, jpara, jpdsi)
               cycle
            end select
            _GET_(self%id(i), tr(i))
         end do
         _GET_(self%id_poc, tr(jppoc))
         _GET_(self%id_sfe, tr(jpsfe))
         _GET_(self%id_goc, tr(jpgoc))
         _GET_(self%id_gon, tr(jpgon))
         _GET_(self%id_bfe, tr(jpbfe))
         _GET_(self%id_hoc, tr(jphoc))
         _GET_(self%id_ufe, tr(jpufe))
         _GET_(self%id_cal, tr(jpcal))
         _GET_(self%id_ara, tr(jpara))
         _GET_(self%id_dsi, tr(jpdsi))
         do i = 1, ntracer
            tr(i) = max(tr(i), 0.0_rk)
         end do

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
         if (_AVAILABLE_(self%id_cell_thickness)) then
            _GET_(self%id_cell_thickness, h)
         else
            h = self%default_bottom_cell_thickness
         end if
         h = max(h, rtrn)

         sed = 0.0_rk
         sed_conc = 0.0_rk
         do i = jpdsi, jphoc
            _GET_BOTTOM_(self%id_sed(i), sed(i))
            sed(i) = max(sed(i), 0.0_rk)
            sed_conc(i) = sed(i) / (1000.0_rk * h)
         end do

         ! Sediment deposition fluxes are issued by uea_pom%do_bottom on the
         ! pom_small / pom_large / pom_huge instances. Here we only need
         ! dep_area (the mol m-2 s-1 deposition rate) as input to the
         ! remineralisation limiter, mirroring the same constant-ws CFL cap
         ! pom uses.
         ws_poc_eff = min(0.99_rk * h / max_dt, self%rn_snkpoc / rday)
         ws_goc_eff = min(0.99_rk * h / max_dt, self%rn_snkgoc / rday)
         ws_hoc_eff = min(0.99_rk * h / max_dt, self%rn_snkhoc / rday)
         dep_area = 0.0_rk
         dep_area(jppoc) = ws_poc_eff * tr(jppoc) * 1000.0_rk
         dep_area(jpsfe) = ws_poc_eff * tr(jpsfe) * 1000.0_rk
         dep_area(jpgoc) = ws_goc_eff * tr(jpgoc) * 1000.0_rk
         dep_area(jpgon) = ws_goc_eff * tr(jpgon) * 1000.0_rk
         dep_area(jpbfe) = ws_goc_eff * tr(jpbfe) * 1000.0_rk
         dep_area(jphoc) = ws_hoc_eff * tr(jphoc) * 1000.0_rk
         dep_area(jpufe) = ws_hoc_eff * tr(jpufe) * 1000.0_rk
         dep_area(jpcal) = ws_goc_eff * tr(jpcal) * 1000.0_rk
         dep_area(jpara) = ws_goc_eff * tr(jpara) * 1000.0_rk
         dep_area(jpdsi) = ws_goc_eff * tr(jpdsi) * 1000.0_rk

         call sediment_remineralisation(tr, sed_conc, temp, sal, pres, dens, self%rn_mutpft(1), self%rn_mudpft(1), &
            self%rn_grabac, self%rn_rembac, self%rn_kmobac, self%rn_gbapoc, self%rn_gbagoc, self%rn_gbahoc, &
            self%rn_gbagon, self%rn_remdsi, self%rn_lyscal, self%rn_lysara, self%rn_lyoco3, rem)

         call limit_sediment_remineralisation(sed, dep_area, h, max_dt, self%rn_gramin, rem, sediment_source)
         do i = jpdsi, jphoc
            _ADD_BOTTOM_SOURCE_(self%id_sed(i), sediment_source(i))
         end do

         call sediment_water_fluxes(tr, max_dt, rem, sil_flux, po4_flux, &
            oxy_flux, din_flux, fer_flux, dic_flux, tal_flux)

         _ADD_BOTTOM_FLUX_(self%id(jpsil), sil_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jppo4), po4_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpoxy), oxy_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpdin), din_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpfer), fer_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpdic), dic_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jptal), tal_flux * h / rday)

      _BOTTOM_LOOP_END_
   end subroutine do_bottom

   real(rk) function initial_value(self, index)
      class (type_uea_planktom), intent(in) :: self
      integer, intent(in) :: index

      real(rk), parameter :: initial_chl(nphy) = [0.60_rk, 0.45_rk, 0.35_rk, 0.20_rk, 0.60_rk, 0.20_rk]

      select case (index)
      case (jptal)
         initial_value = 2.4e-3_rk
      case (jpoxy)
         initial_value = 200.0e-6_rk
      case (jpdic)
         initial_value = 2.3e-3_rk
      case (jpdin, jpsil)
         initial_value = 5.0e-6_rk
      case (jppo4)
         initial_value = 0.4e-6_rk
      case (jpfer)
         initial_value = 0.5e-9_rk
      case (jpdoc)
         initial_value = 50.0e-6_rk
      case (jpbac)
         initial_value = 0.5e-6_rk
      ! poc, sfe, goc, gon, bfe, hoc, ufe, cal, ara, dsi initial values are set by uea_pom.
      case (jppro:jpfix)
         initial_value = 0.05e-6_rk
      case (jpdfe:jpffe)
         initial_value = 0.05e-6_rk * self%rn_qopphy(index - jpdfe + 1)
      case (jpdch:jpfch)
         initial_value = 0.05e-6_rk * initial_chl(index - jpdch + 1)
      case (jpbsi)
         initial_value = 0.05e-6_rk * self%rn_bsidia
      case default
         initial_value = 0.0_rk
      end select
   end function initial_value

   elemental real(rk) function vertical_velocity(index)
      integer, intent(in) :: index

      ! Tracers that uea_planktom owns are non-sinking (dissolved, biota, chl,
      ! biota-Fe, internal Si). Sinking particles are owned by uea_pom which
      ! registers a constant vertical_movement = -ws/rday on its state vars.
      vertical_velocity = 0.0_rk
   end function vertical_velocity

   subroutine register_aggregate_contributions(self)
      class (type_uea_planktom), intent(inout) :: self

      integer :: i

      call add_c(self, jpdic, 1.0_rk)
      call add_c(self, jpdoc, 1.0_rk)
      ! poc, goc, hoc, cal, ara contribute via uea_pom.
      do i = jpbac, jpfix
         ! Coccolithophores and pteropods carry implicit CaCO3 attached to their organic
         ! biomass: caco3_prod pulls C from DIC at growth time (planktom.F90:705) and
         ! loscal/losara releases it to CAL/ARA + DIC at death/grazing time. Between
         ! those events the carbonate C rides on the plankton at fixed ratio
         ! (rn_coccal, rn_pteara), so the aggregate scale must be 1 + that ratio for
         ! these two PFTs or the inventory drifts as biomass changes. NOTE: FABM's
         ! add_to_aggregate_variable REPLACES the scale_factor on duplicate ids, so
         ! the implicit-CaCO3 share has to be folded into the single registration
         ! here rather than added separately.
         if (i == jpcoc) then
            call add_c(self, i, 1.0_rk + self%rn_coccal)
         else if (i == jppte) then
            call add_c(self, i, 1.0_rk + self%rn_pteara)
         else
            call add_c(self, i, 1.0_rk)
         end if
      end do

      call add_n(self, jpdin, 1.0_rk)
      call add_n(self, jpdoc, redfield_nc)
      ! gon (1.0), poc (redfield_nc), hoc (redfield_nc) contribute via uea_pom.
      do i = jpbac, jpfix
         call add_n(self, i, redfield_nc)
      end do

      call add_p(self, jppo4, 1.0_rk)
      call add_p(self, jpdoc, redfield_pc)
      ! poc, goc, hoc Redfield-P contributions are registered by uea_pom.
      do i = jpbac, jpfix
         call add_p(self, i, redfield_pc)
      end do

      call add_si(self, jpsil, 1.0_rk)
      call add_si(self, jpbsi, 1.0_rk)
      ! dsi contributes via uea_pom.

      call add_fe(self, jpfer)
      ! sfe, bfe, ufe contribute via uea_pom.
      do i = jpdfe, jpffe
         call add_fe(self, i)
      end do

      do i = jpdch, jpfch
         call self%add_to_aggregate_variable(total_chlorophyll, self%id(i), scale_factor=1.0e6_rk)
      end do

      if (self%active_sediment) then
         call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id_sed(jpdsi), scale_factor=1000.0_rk)

         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed(jpcal), scale_factor=1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed(jpara), scale_factor=1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed(jppoc), scale_factor=1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed(jpgoc), scale_factor=1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed(jphoc), scale_factor=1000.0_rk)

         call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_sed(jpgon), scale_factor=1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_sed(jppoc), &
            scale_factor=redfield_nc * 1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_sed(jphoc), &
            scale_factor=redfield_nc * 1000.0_rk)

         call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_sed(jppoc), &
            scale_factor=redfield_pc * 1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_sed(jpgoc), &
            scale_factor=redfield_pc * 1000.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_sed(jphoc), &
            scale_factor=redfield_pc * 1000.0_rk)

         do i = jpsfe, jpufe
            call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_sed(i), scale_factor=1.0e6_rk)
         end do
      end if
   end subroutine register_aggregate_contributions

   subroutine add_c(self, index, factor)
      class (type_uea_planktom), intent(inout) :: self
      integer, intent(in) :: index
      real(rk), intent(in) :: factor

      call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id(index), scale_factor=factor * 1.0e6_rk)
   end subroutine add_c

   subroutine add_n(self, index, factor)
      class (type_uea_planktom), intent(inout) :: self
      integer, intent(in) :: index
      real(rk), intent(in) :: factor

      call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id(index), scale_factor=factor * 1.0e6_rk)
   end subroutine add_n

   subroutine add_p(self, index, factor)
      class (type_uea_planktom), intent(inout) :: self
      integer, intent(in) :: index
      real(rk), intent(in) :: factor

      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id(index), scale_factor=factor * 1.0e6_rk)
   end subroutine add_p

   subroutine add_si(self, index, factor)
      class (type_uea_planktom), intent(inout) :: self
      integer, intent(in) :: index
      real(rk), intent(in) :: factor

      call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id(index), scale_factor=factor * 1.0e6_rk)
   end subroutine add_si

   subroutine add_fe(self, index)
      class (type_uea_planktom), intent(inout) :: self
      integer, intent(in) :: index

      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id(index), scale_factor=1.0e9_rk)
   end subroutine add_fe

   ! Reads every PlankTOM parameter from fabm.yaml. Defaults match the JT03 regime;
   ! see testcases/fabm_jt02.yaml for the JT02 preset.
   subroutine load_parameters(self)
      class (type_uea_planktom), intent(inout) :: self

      character(len=3), parameter :: phy_codes(nphy) = [character(len=3) :: &
         'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
      character(len=3), parameter :: zoo_codes(nzoo) = [character(len=3) :: &
         'pro', 'pte', 'mes', 'gel', 'cru']
      character(len=3), parameter :: pft_codes(npft) = [character(len=3) :: &
         'bac', 'pro', 'pte', 'mes', 'gel', 'cru', 'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
      character(len=3), parameter :: food_codes(nfood) = [character(len=3) :: &
         'poc', 'goc', 'hoc', 'bac', 'pro', 'pte', 'mes', 'gel', 'cru', &
         'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
      character(len=3), parameter :: det_codes(4) = [character(len=3) :: &
         'doc', 'poc', 'goc', 'hoc']

      integer,  parameter :: def_sizzoo(nzoo) = [0, 1, 1, 2, 2]
      real(rk), parameter :: def_ggezoo(nzoo) = [0.35_rk, 0.20_rk, 0.25_rk, 0.35_rk, 0.30_rk]
      real(rk), parameter :: def_sigzoo(nzoo) = [0.66_rk, 0.68_rk, 0.68_rk, 0.70_rk, 0.70_rk]
      real(rk), parameter :: def_unazoo(nzoo) = [0.20_rk, 0.30_rk, 0.30_rk, 0.30_rk, 0.30_rk]
      real(rk), parameter :: def_grazoo(nzoo) = [3.86_rk, 1.20_rk, 2.84_rk, 1.20_rk, 0.53_rk]
      real(rk), parameter :: def_grkzoo(nzoo) = [8.9e-6_rk, 10.0e-6_rk, 18.0e-6_rk, 16.5e-6_rk, 20.0e-6_rk]
      real(rk), parameter :: def_reszoo(nzoo) = [0.008_rk, 0.015_rk, 0.008_rk, 0.0293_rk, 0.0121_rk]
      real(rk), parameter :: def_retzoo(nzoo) = [1.0897_rk, 1.0748_rk, 1.0887_rk, 1.0654_rk, 1.0942_rk]
      real(rk), parameter :: def_bmsdet(4) = [5.1_rk, 0.2_rk, 0.2_rk, 0.2_rk]
      real(rk), parameter :: def_bmspft(nfood) = [1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
                                                  1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
                                                  1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
      ! Defaults for zoo grazing on 15 food classes
      ! (poc/goc/hoc/bac/pro/pte/mes/gel/cru/dia/mix/coc/pic/pha/fix).
      real(rk), parameter :: def_prfzoo(nfood, nzoo) = transpose(reshape([ &
         0.15_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.15_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.15_rk, 0.1_rk, 0.1_rk, 0.0_rk, 0.1_rk, &
         1.0_rk,  0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.0_rk,  0.5_rk, 0.5_rk, 0.5_rk, 0.5_rk, &
         0.0_rk,  0.0_rk, 0.0_rk, 0.7_rk, 0.5_rk, &
         0.0_rk,  0.2_rk, 0.0_rk, 1.0_rk, 0.4_rk, &
         0.0_rk,  0.0_rk, 0.0_rk, 0.0_rk, 0.1_rk, &
         0.0_rk,  0.0_rk, 0.0_rk, 0.1_rk, 0.0_rk, &
         0.1_rk,  0.6_rk, 1.0_rk, 0.2_rk, 1.0_rk, &
         0.1_rk,  0.7_rk, 0.5_rk, 0.2_rk, 1.0_rk, &
         0.5_rk,  0.7_rk, 0.1_rk, 0.2_rk, 0.3_rk, &
         0.3_rk,  0.5_rk, 0.0_rk, 0.1_rk, 0.1_rk, &
         0.1_rk,  1.0_rk, 1.0_rk, 0.2_rk, 1.0_rk, &
         1.0_rk,  0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk], [nzoo, nfood]))

      real(rk), parameter :: def_kmnphy(nphy) = [0.5e-6_rk, 0.4e-6_rk, 0.3e-6_rk, 0.1e-6_rk, 0.5e-6_rk, 1.0e-6_rk]
      ! mol P/L (= original PlankTOM C-equivalent default / 122). Source: namelist.trc.sms.JT03.
      real(rk), parameter :: def_kmpphy(nphy) = &
         [4.9180e-10_rk, 4.9180e-10_rk, 2.8689e-10_rk, 8.1967e-11_rk, 4.9180e-10_rk, 1.6393e-10_rk]
      real(rk), parameter :: def_resphy(nphy) = [0.12_rk, 0.15_rk, 0.15_rk, 0.15_rk, 0.15_rk, 0.15_rk]
      real(rk), parameter :: def_docphy(nphy) = [0.05_rk, 0.05_rk, 0.05_rk, 0.05_rk, 0.05_rk, 0.05_rk]
      real(rk), parameter :: def_domphy(nphy) = [0.45_rk, 0.45_rk, 0.45_rk, 0.45_rk, 0.45_rk, 0.45_rk]
      real(rk), parameter :: def_mumpft(nphy) = [1.67_rk, 1.27_rk, 1.27_rk, 1.43_rk, 1.81_rk, 0.26_rk]
      real(rk), parameter :: def_kmfphy(nphy) = [10.0e-9_rk, 10.0e-9_rk, 5.0e-9_rk, 5.0e-9_rk, 15.0e-9_rk, 15.0e-9_rk]
      real(rk), parameter :: def_rhfphy(nphy) = [29.0_rk, 29.0_rk, 29.0_rk, 29.0_rk, 29.0_rk, 29.0_rk]
      real(rk), parameter :: def_qmaphy(nphy) = [20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk]
      real(rk), parameter :: def_qmiphy(nphy) = [4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk]
      real(rk), parameter :: def_qopphy(nphy) = [8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk]
      real(rk), parameter :: def_alpphy(nphy) = [1.2e-6_rk, 1.0e-6_rk, 1.0e-6_rk, 1.0e-6_rk, 1.2e-6_rk, 1.0e-6_rk]
      real(rk), parameter :: def_thmphy(nphy) = [0.60_rk, 0.45_rk, 0.35_rk, 0.20_rk, 0.60_rk, 0.20_rk]
      real(rk), parameter :: def_mutpft(npft) = [15.20_rk, 16.70_rk, 25.00_rk, 28.40_rk, 26.60_rk, 16.90_rk, &
                                                 24.60_rk, 24.20_rk, 20.30_rk, 27.70_rk, 15.00_rk, 27.80_rk]
      real(rk), parameter :: def_mudpft(npft) = [30.5_rk, 14.1_rk, 15.05_rk, 22.7_rk, 20.0_rk, 15.8_rk, &
                                                 26.1_rk, 16.9_rk, 10.7_rk, 23.2_rk, 20.0_rk, 8.0_rk]

      integer :: i, iz, ifood
      real(rk) :: totbio, biowprf

      call self%get_parameter(self%ferat3, 'ferat3', 'mol Fe mol C-1', &
         'iron-to-carbon ratio for zooplankton, bacteria, and detrital reference', &
         default=2.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%nn_morsqu, 'nn_morsqu', '', &
         'closure switch for gelatinous and crustacean zooplankton mortality (0=linear, 1=quadratic)', &
         default=1, minimum=0, maximum=1)
      call self%get_parameter(self%rn_holexp, 'rn_holexp', '', &
         'Holling exponent for zooplankton grazing', default=2.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gramin, 'rn_gramin', 'mol C L-1', &
         'minimum food concentration for grazing', default=1.0e-10_rk, minimum=0.0_rk)

      do iz = 1, nzoo
         call self%get_parameter(self%nn_sizzoo(iz), 'nn_sizzoo_' // trim(zoo_codes(iz)), '', &
            'fecal pellet size class for ' // trim(zoo_codes(iz)) // ' (0=POC, 1=GOC, 2=HOC)', &
            default=def_sizzoo(iz), minimum=0, maximum=2)
         call self%get_parameter(self%rn_ggezoo(iz), 'rn_ggezoo_' // trim(zoo_codes(iz)), '', &
            'gross growth efficiency for ' // trim(zoo_codes(iz)), &
            default=def_ggezoo(iz), minimum=0.0_rk, maximum=1.0_rk)
         call self%get_parameter(self%rn_sigzoo(iz), 'rn_sigzoo_' // trim(zoo_codes(iz)), '', &
            'fraction of unassimilated grazing returned to inorganic pools by ' // trim(zoo_codes(iz)), &
            default=def_sigzoo(iz), minimum=0.0_rk, maximum=1.0_rk)
         call self%get_parameter(self%rn_unazoo(iz), 'rn_unazoo_' // trim(zoo_codes(iz)), '', &
            'unassimilated grazing fraction for ' // trim(zoo_codes(iz)), &
            default=def_unazoo(iz), minimum=0.0_rk, maximum=1.0_rk)
         call self%get_parameter(self%rn_grazoo(iz), 'rn_grazoo_' // trim(zoo_codes(iz)), 'd-1', &
            'maximum specific grazing rate for ' // trim(zoo_codes(iz)), &
            default=def_grazoo(iz), minimum=0.0_rk)
         call self%get_parameter(self%rn_grkzoo(iz), 'rn_grkzoo_' // trim(zoo_codes(iz)), 'mol C L-1', &
            'half-saturation for grazing by ' // trim(zoo_codes(iz)), &
            default=def_grkzoo(iz), minimum=0.0_rk)
         call self%get_parameter(self%rn_reszoo(iz), 'rn_reszoo_' // trim(zoo_codes(iz)), 'd-1', &
            'specific basal respiration for ' // trim(zoo_codes(iz)), &
            default=def_reszoo(iz), minimum=0.0_rk)
         call self%get_parameter(self%rn_retzoo(iz), 'rn_retzoo_' // trim(zoo_codes(iz)), '', &
            'temperature factor for ' // trim(zoo_codes(iz)) // ' respiration', &
            default=def_retzoo(iz), minimum=0.0_rk)
      end do

      call self%get_parameter(self%rn_morgel, 'rn_morgel', 'd-1 (mol C L-1)^(nn_morsqu-1)', &
         'gelatinous zooplankton mortality rate constant', default=0.01_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_morcru, 'rn_morcru', 'd-1 (mol C L-1)^(nn_morsqu-1)', &
         'crustacean zooplankton mortality rate constant', default=0.01_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_motgel, 'rn_motgel', '', &
         'gelatinous zooplankton mortality temperature factor', default=1.0184_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_motcru, 'rn_motcru', '', &
         'crustacean zooplankton mortality temperature factor', default=1.1161_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_grabac, 'rn_grabac', 'd-1', &
         'maximum specific bacterial uptake rate', default=4.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ggebac, 'rn_ggebac', '', &
         'bacterial gross growth efficiency at 0 degC', default=0.21_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_ggtbac, 'rn_ggtbac', 'degree_Celsius-1', &
         'bacterial gross growth efficiency temperature dependence', default=0.0_rk)
      call self%get_parameter(self%rn_kmobac, 'rn_kmobac', 'mol O2 L-1', &
         'bacterial half-saturation for oxygen', default=75.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_denno3, 'rn_denno3', 'mol O2 L-1', &
         'oxygen dependence of denitrification', default=10.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmfbac, 'rn_kmfbac', 'mol Fe L-1', &
         'bacterial half-saturation for iron', default=2.5e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_resbac, 'rn_resbac', 'd-1', &
         'bacterial specific basal respiration', default=0.01_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_retbac, 'rn_retbac', '', &
         'bacterial respiration temperature factor', default=1.1_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rembac, 'rn_rembac', 'mol C L-1', &
         'half-saturation of bacterial substrate uptake', default=0.1e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbadoc, 'rn_gbadoc', '', &
         'bacterial uptake preference for DOC (rescaled by rn_bmsdet)', default=0.088_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbapoc, 'rn_gbapoc', '', &
         'bacterial uptake preference for POC (rescaled by rn_bmsdet)', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbagoc, 'rn_gbagoc', '', &
         'bacterial uptake preference for GOC (rescaled by rn_bmsdet)', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbahoc, 'rn_gbahoc', '', &
         'bacterial uptake preference for HOC (rescaled by rn_bmsdet)', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbagon, 'rn_gbagon', '', &
         'bacterial uptake preference for GON (rescaled by rn_bmsdet)', default=11.42_rk, minimum=0.0_rk)
      do i = 1, 4
         call self%get_parameter(self%rn_bmsdet(i), 'rn_bmsdet_' // trim(det_codes(i)), '', &
            'biomass weight applied to ' // trim(det_codes(i)) // ' bacterial uptake preference', &
            default=def_bmsdet(i), minimum=0.0_rk)
      end do
      ! rescale_bacterial_preferences (called from rescale_preferences below) handles
      ! the bmsdet-weighted normalisation of doc/poc/goc/hoc/gon together.

      do ifood = 1, nfood
         call self%get_parameter(self%rn_bmspft(ifood), 'rn_bmspft_' // trim(food_codes(ifood)), '', &
            'biomass weight for ' // trim(food_codes(ifood)) // ' prey rescaling', &
            default=def_bmspft(ifood), minimum=0.0_rk)
      end do

      do iz = 1, nzoo
         do ifood = 1, nfood
            call self%get_parameter(self%rn_prfzoo(ifood, iz), &
               'rn_prfzoo_' // trim(zoo_codes(iz)) // '_' // trim(food_codes(ifood)), '', &
               trim(zoo_codes(iz)) // ' grazing preference for ' // trim(food_codes(ifood)), &
               default=def_prfzoo(ifood, iz), minimum=0.0_rk)
         end do
         totbio = 0.0_rk
         biowprf = 0.0_rk
         do ifood = 1, nfood
            if (self%rn_prfzoo(ifood, iz) > rtrn) then
               totbio = totbio + self%rn_bmspft(ifood)
               biowprf = biowprf + self%rn_bmspft(ifood) * self%rn_prfzoo(ifood, iz)
            end if
         end do
         if (biowprf > rtrn) self%rn_prfzoo(:, iz) = self%rn_prfzoo(:, iz) * totbio / biowprf
      end do

      do i = 1, nphy
         call self%get_parameter(self%rn_kmnphy(i), 'rn_kmnphy_' // trim(phy_codes(i)), 'mol N L-1', &
            'half-saturation for DIN uptake (' // trim(phy_codes(i)) // ')', &
            default=def_kmnphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_kmpphy(i), 'rn_kmpphy_' // trim(phy_codes(i)), 'mol P L-1', &
            'half-saturation for phosphate uptake (' // trim(phy_codes(i)) // ')', &
            default=def_kmpphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_resphy(i), 'rn_resphy_' // trim(phy_codes(i)), '', &
            'respiration fraction for ' // trim(phy_codes(i)), &
            default=def_resphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_docphy(i), 'rn_docphy_' // trim(phy_codes(i)), '', &
            'baseline DOC exudation fraction for ' // trim(phy_codes(i)), &
            default=def_docphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_domphy(i), 'rn_domphy_' // trim(phy_codes(i)), '', &
            'limitation-driven DOC exudation fraction for ' // trim(phy_codes(i)), &
            default=def_domphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_mumpft(i), 'rn_mumpft_' // trim(phy_codes(i)), 'd-1', &
            'maximum specific growth rate for ' // trim(phy_codes(i)), &
            default=def_mumpft(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_kmfphy(i), 'rn_kmfphy_' // trim(phy_codes(i)), 'mol Fe L-1', &
            'half-saturation for iron uptake (' // trim(phy_codes(i)) // ')', &
            default=def_kmfphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_rhfphy(i), 'rn_rhfphy_' // trim(phy_codes(i)), '', &
            'iron luxury uptake factor for ' // trim(phy_codes(i)), &
            default=def_rhfphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_qmaphy(i), 'rn_qmaphy_' // trim(phy_codes(i)), 'mol Fe mol C-1', &
            'maximum Fe quota for ' // trim(phy_codes(i)), &
            default=def_qmaphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_qmiphy(i), 'rn_qmiphy_' // trim(phy_codes(i)), 'mol Fe mol C-1', &
            'minimum Fe quota for ' // trim(phy_codes(i)), &
            default=def_qmiphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_qopphy(i), 'rn_qopphy_' // trim(phy_codes(i)), 'mol Fe mol C-1', &
            'optimal Fe quota for ' // trim(phy_codes(i)), &
            default=def_qopphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_alpphy(i), 'rn_alpphy_' // trim(phy_codes(i)), &
            '(W m-2)-1 (g Chl g C-1)-1 d-1', &
            'photosynthetic efficiency at low light for ' // trim(phy_codes(i)), &
            default=def_alpphy(i), minimum=0.0_rk)
         call self%get_parameter(self%rn_thmphy(i), 'rn_thmphy_' // trim(phy_codes(i)), 'g Chl g C-1', &
            'maximum chlorophyll-to-carbon ratio for ' // trim(phy_codes(i)), &
            default=def_thmphy(i), minimum=0.0_rk)
      end do

      do i = 1, npft
         call self%get_parameter(self%rn_mutpft(i), 'rn_mutpft_' // trim(pft_codes(i)), 'degree_Celsius', &
            'optimum growth temperature for ' // trim(pft_codes(i)), &
            default=def_mutpft(i))
         call self%get_parameter(self%rn_mudpft(i), 'rn_mudpft_' // trim(pft_codes(i)), 'degree_Celsius', &
            'temperature growth window width for ' // trim(pft_codes(i)), &
            default=def_mudpft(i), minimum=0.0_rk)
      end do

      call self%get_parameter(self%rn_bsidia, 'rn_bsidia', 'mol Si mol C-1', &
         'reference Si:C ratio for diatom biogenic silica', default=0.13_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_sildia, 'rn_sildia', 'mol Si L-1', &
         'half-saturation for diatom silicate uptake', default=2.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_munfix, 'rn_munfix', '', &
         'diazotroph nitrogen fixation efficiency', default=0.56_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ferbsi, 'rn_ferbsi', '', &
         'iron-stress factor in diatom Si:C', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_silbsi, 'rn_silbsi', '', &
         'silicate-availability factor in diatom Si:C', default=4.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmsbsi, 'rn_kmsbsi', 'mol Si L-1', &
         'half-saturation for diatom Si:C silicate response', default=100.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_remdsi, 'rn_remdsi', 'd-1', &
         'reference biogenic silica dissolution rate', default=0.03_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_retdsi, 'rn_retdsi', 'K', &
         'biogenic silica dissolution temperature exponent', default=-11200.0_rk)
      call self%get_parameter(self%rn_readsi, 'rn_readsi', '', &
         'biogenic silica dissolution rate floor', default=0.1_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_ag1poc, 'rn_ag1poc', 'L mol C-1 d-1', &
         'POC-POC aggregation kernel coefficient', default=1.2e4_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag2poc, 'rn_ag2poc', 'L mol C-1 d-1', &
         'POC-GOC aggregation kernel coefficient', default=1.0e4_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag3poc, 'rn_ag3poc', 'L mol C-1 d-1', &
         'POC shear-driven aggregation coefficient', default=140.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag4poc, 'rn_ag4poc', 'L mol C-1 d-1', &
         'GOC shear-driven aggregation coefficient', default=150.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag5doc, 'rn_ag5doc', 'L mol C-1 d-1', &
         'DOC-POC aggregation coefficient', default=180.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag6doc, 'rn_ag6doc', 'L mol C-1 d-1', &
         'DOC-DOC aggregation coefficient', default=3.9e3_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag7doc, 'rn_ag7doc', 'L mol C-1 d-1', &
         'DOC-GOC aggregation coefficient', default=1.0e3_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_turbf, 'rn_turbf', 's-1', &
         'aggregation turbulent shear scaling', default=1.0_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_snkpoc, 'rn_snkpoc', 'm d-1', &
         'small-particle sinking speed (used here only for the poc_export diagnostic; ' // &
         'the actual sinking is done by the uea/pom pom_small instance)', default=10.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkgoc, 'rn_snkgoc', 'm d-1', &
         'large-particle sinking speed (used here only for the poc_export diagnostic; ' // &
         'the actual sinking is done by the uea/pom pom_large instance)', default=50.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkhoc, 'rn_snkhoc', 'm d-1', &
         'huge-particle sinking speed (used here only for the poc_export diagnostic; ' // &
         'the actual sinking is done by the uea/pom pom_huge instance, and is CFL-capped ' // &
         'at rn_cfl_safety * dz / dt; on coarse-dt hosts the cap will silently slow HOC ' // &
         'toward GOC speed)', default=150.0_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_scofer, 'rn_scofer', 'd-1', &
         'iron scavenging rate constant on organic particles', default=3.0e-3_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_scmfer, 'rn_scmfer', 'd-1', &
         'iron scavenging rate constant on minerals', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ligfrn, 'rn_ligfrn', 'mol L-1', &
         'subsurface iron-binding ligand concentration north of rn_liglat', default=0.8e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ligfrs, 'rn_ligfrs', 'mol L-1', &
         'subsurface iron-binding ligand concentration in the Southern Ocean', default=0.5e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ligdpn, 'rn_ligdpn', 'm', &
         'depth at which ligand concentration starts ramping up north of rn_liglat', default=100.0_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_ligdps, 'rn_ligdps', 'm', &
         'depth at which ligand concentration starts ramping up in the Southern Ocean', default=300.0_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_liglat, 'rn_liglat', 'degree', &
         'northern boundary of Southern Ocean ligand regime (degrees south, positive)', default=40.0_rk)

      call self%get_parameter(self%pisces_iron_chemistry, 'pisces_iron_chemistry', '', &
         'enable PISCES-style iron chemistry (scavenging, colloidal pumping, Fe3+ precipitation, ' // &
         'coastal scavenging, photolysis, dust scavenging). When false, uses NEMO PlankTOM iron baseline.', &
         default=.false.)
      call self%get_parameter(self%rn_pisces_ligand, 'rn_pisces_ligand', 'mol L-1', &
         'PISCES total ligand concentration (only when pisces_iron_chemistry=true)', &
         default=0.7e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_xlam1, 'rn_pisces_xlam1', 'd-1 umol-1 L', &
         'PISCES organic-particle scavenging rate constant', default=0.005_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_xlamdust, 'rn_pisces_xlamdust', 'd-1 mg-1 L', &
         'PISCES dust scavenging rate constant', default=150.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_kfep, 'rn_pisces_kfep', 'd-1', &
         'PISCES Fe3+ nanoparticle precipitation rate constant', default=0.01_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_light, 'rn_pisces_light', 'W m-2', &
         'PISCES photolysis light scale parameter', default=50.0_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_coccal, 'rn_coccal', 'mol CaCO3 mol C-1', &
         'calcification to photosynthesis ratio for coccolithophores', default=0.6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_discal, 'rn_discal', '', &
         'fraction of calcite dissolved during coccolithophore losses', &
         default=0.75_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_pteara, 'rn_pteara', 'mol CaCO3 mol C-1', &
         'aragonite production to pteropod organic carbon ratio', default=0.52_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_disara, 'rn_disara', '', &
         'fraction of aragonite dissolved during pteropod losses', &
         default=0.75_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_lyoco3, 'rn_lyoco3', '', &
         'exponent for carbonate dissolution rate', default=2.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_lyscal, 'rn_lyscal', 'd-1 (mol L-1)^(1-rn_lyoco3)', &
         'subsaturated calcite dissolution rate', default=0.253_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_lysara, 'rn_lysara', 'd-1 (mol L-1)^(1-rn_lyoco3)', &
         'subsaturated aragonite dissolution rate', default=0.253_rk, minimum=0.0_rk)
   end subroutine load_parameters

   subroutine rescale_preferences(self)
      class (type_uea_planktom), intent(inout) :: self

      call rescale_prfzoo(self)
      call rescale_bacterial_preferences(self)
   end subroutine rescale_preferences

   ! PlankTOM trcini_planktom.F90:497-520.
   subroutine rescale_prfzoo(self)
      class (type_uea_planktom), intent(inout) :: self
      integer  :: iz, ifood
      real(rk) :: totbio, biowprf

      do iz = 1, nzoo
         totbio  = 0.0_rk
         biowprf = 0.0_rk
         do ifood = 1, nfood
            if (self%rn_prfzoo(ifood, iz) > rtrn) then
               totbio  = totbio  + self%rn_bmspft(ifood)
               biowprf = biowprf + self%rn_bmspft(ifood) * self%rn_prfzoo(ifood, iz)
            end if
         end do
         if (biowprf > rtrn) then
            do ifood = 1, nfood
               self%rn_prfzoo(ifood, iz) = totbio / biowprf * self%rn_prfzoo(ifood, iz)
            end do
         end if
      end do
   end subroutine rescale_prfzoo

   ! PlankTOM trcini_planktom.F90:522-534.
   subroutine rescale_bacterial_preferences(self)
      class (type_uea_planktom), intent(inout) :: self
      real(rk) :: totbio, biowprf

      totbio = sum(self%rn_bmsdet)
      biowprf = self%rn_bmsdet(1) * self%rn_gbadoc &
              + self%rn_bmsdet(2) * self%rn_gbapoc &
              + self%rn_bmsdet(3) * self%rn_gbagoc &
              + self%rn_bmsdet(4) * self%rn_gbahoc
      if (biowprf > rtrn) then
         self%rn_gbadoc = totbio / biowprf * self%rn_gbadoc
         self%rn_gbapoc = totbio / biowprf * self%rn_gbapoc
         self%rn_gbagoc = totbio / biowprf * self%rn_gbagoc
         self%rn_gbahoc = totbio / biowprf * self%rn_gbahoc
         self%rn_gbagon = totbio / biowprf * self%rn_gbagon
      end if
   end subroutine rescale_bacterial_preferences

end module uea_planktom
