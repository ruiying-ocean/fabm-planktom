#include "fabm_driver.h"

module uea_planktom

   use fabm_types
   use uea_planktom_shared, only: total_chlorophyll

   implicit none

   private

   integer, parameter :: ntracer = 43
   integer, parameter :: nzoo = 5, nphy = 6, npft = 12, nfood = 15

   integer, parameter :: jptal = 1, jpoxy = 2, jpdic = 3
   integer, parameter :: jpdin = 4, jpsil = 5, jppo4 = 6, jpfer = 7
   integer, parameter :: jpdoc = 8, jpdsi = 9, jpcal = 10, jpara = 11, jpgon = 12
   integer, parameter :: jpsfe = 13, jpbfe = 14, jpufe = 15
   integer, parameter :: jppoc = 16, jpgoc = 17, jphoc = 18
   integer, parameter :: jpbac = 19
   integer, parameter :: jppro = 20, jppte = 21, jpmes = 22, jpgel = 23, jpcru = 24
   integer, parameter :: jpdia = 25, jpmix = 26, jpcoc = 27, jppic = 28, jppha = 29, jpfix = 30
   integer, parameter :: jpdfe = 31, jpnfe = 32, jpcfe = 33, jppfe = 34, jphfe = 35, jpffe = 36
   integer, parameter :: jpdch = 37, jpnch = 38, jpcch = 39, jppch = 40, jphch = 41, jpfch = 42
   integer, parameter :: jpbsi = 43

   real(rk), parameter :: rday = 86400.0_rk
   real(rk), parameter :: rtrn = 1.0e-15_rk
   real(rk), parameter :: minfer = 1.0e-15_rk
   real(rk), parameter :: deg_kelvin = 273.15_rk
   real(rk), parameter :: redfield_nc = 16.0_rk / 122.0_rk
   real(rk), parameter :: redfield_pc = 1.0_rk / 122.0_rk
   real(rk), parameter :: rato2c = 172.0_rk / 122.0_rk
   real(rk), parameter :: alknut = 23.0_rk / 122.0_rk
   real(rk), parameter :: temzer = 273.16_rk
   real(rk), parameter :: third = 1.0_rk / 3.0_rk
   real(rk), parameter :: salchl = 1.0_rk / 1.80655_rk
   real(rk), parameter :: calcon = 1.03e-2_rk
   real(rk), parameter :: rgas = 83.143_rk
   real(rk), parameter :: co2_solubility_scale = 1.0e-6_rk
   real(rk), parameter :: o2_solubility_scale = 1.0_rk / 22.4144_rk

   real(rk), parameter :: c00 = -58.0931_rk, c01 = 90.5069_rk
   real(rk), parameter :: c02 = 22.2940_rk, c03 = 0.027766_rk
   real(rk), parameter :: c04 = -0.025888_rk, c05 = 0.0050578_rk
   real(rk), parameter :: akcc1 = -34.452_rk, akcc2 = -39.866_rk
   real(rk), parameter :: akcc3 = 110.21_rk, akcc4 = -7.5752e-6_rk
   real(rk), parameter :: devk1 = 24.2_rk, devk2 = 16.4_rk, devkb = 27.5_rk
   real(rk), parameter :: devk1t = 0.085_rk, devk2t = 0.04_rk, devkbt = 0.095_rk
   real(rk), parameter :: devks = 35.4_rk, devkst = 0.23_rk
   real(rk), parameter :: bor1 = 0.00023_rk, bor2 = 1.0_rk / 10.82_rk

   real(rk), parameter :: c10 = -2307.1266_rk, c11 = 2.83655_rk
   real(rk), parameter :: c12 = -1.5529413_rk, c13 = -4.0484_rk
   real(rk), parameter :: c14 = -0.20760841_rk, c15 = 0.08468345_rk
   real(rk), parameter :: c16 = -0.00654208_rk, c17 = -0.001005_rk
   real(rk), parameter :: c20 = -3351.6106_rk, c21 = -9.226508_rk
   real(rk), parameter :: c22 = -0.2005743_rk, c23 = -23.9722_rk
   real(rk), parameter :: c24 = -0.106901773_rk, c25 = 0.1130822_rk
   real(rk), parameter :: c26 = -0.00846934_rk, c27 = -0.001005_rk

   real(rk), parameter :: cb0 = -8966.90_rk, cb1 = -2890.53_rk
   real(rk), parameter :: cb2 = -77.942_rk, cb3 = 1.728_rk
   real(rk), parameter :: cb4 = -0.0996_rk, cb5 = 148.0248_rk
   real(rk), parameter :: cb6 = 137.1942_rk, cb7 = 1.62142_rk
   real(rk), parameter :: cb8 = -24.4344_rk, cb9 = -25.085_rk
   real(rk), parameter :: cb10 = -0.2474_rk, cb11 = 0.053105_rk
   real(rk), parameter :: cw0 = -13847.26_rk, cw1 = 148.9652_rk
   real(rk), parameter :: cw2 = -23.6521_rk, cw3 = 118.67_rk
   real(rk), parameter :: cw4 = -5.977_rk, cw5 = 1.0495_rk, cw6 = -0.01615_rk
   real(rk), parameter :: ox0 = -58.3877_rk, ox1 = 85.8079_rk
   real(rk), parameter :: ox2 = 23.8439_rk, ox3 = -0.034892_rk
   real(rk), parameter :: ox4 = 0.015568_rk, ox5 = -0.0019387_rk

   real(rk), parameter :: moworg = 240.0_rk, mowco3 = 100.0_rk, mwsio2 = 60.1_rk
   real(rk), parameter :: rhoorg = 1.08_rk, rhoco3 = 1.335_rk, rhsio2 = 1.2_rk

   type, extends(type_base_model), public :: type_uea_planktom
      character(len=16) :: regime

      type (type_state_variable_id) :: id(ntracer)
      type (type_bottom_state_variable_id) :: id_sed(ntracer)

      type (type_dependency_id) :: id_temp, id_par, id_etot, id_salt, id_pres, id_dens, id_cell_thickness
      type (type_surface_dependency_id) :: id_wind, id_ice, id_atm_pco2
      type (type_diagnostic_variable_id) :: id_total_phyto, id_total_zoo, id_total_chl
      type (type_diagnostic_variable_id) :: id_gpp, id_diag_par, id_diag_temp
      type (type_diagnostic_variable_id) :: id_ph, id_hi, id_co3, id_hco3
      type (type_diagnostic_variable_id) :: id_omega_cal, id_omega_ara, id_caco3_diss
      type (type_surface_diagnostic_variable_id) :: id_surf_pco2, id_surf_dpco2
      type (type_surface_diagnostic_variable_id) :: id_surf_co2_flux, id_surf_o2_flux
      type (type_surface_diagnostic_variable_id) :: id_surf_kgco2, id_surf_kgo2

      logical :: active_biology, active_carbonate_chemistry
      logical :: active_air_sea_exchange, active_sediment
      real(rk) :: default_temperature, default_par, immigration, iron_source
      real(rk) :: default_salinity, default_pressure, default_density
      real(rk) :: default_wind_speed, default_ice_fraction, default_bottom_cell_thickness
      real(rk) :: atmospheric_pco2, atmospheric_o2_fraction, default_maximum_time_step
      real(rk) :: ferat3

      integer  :: nn_morsqu, nn_sizzoo(nzoo)
      real(rk) :: rn_prfzoo(nfood, nzoo)
      real(rk) :: rn_ggezoo(nzoo), rn_sigzoo(nzoo), rn_unazoo(nzoo)
      real(rk) :: rn_grazoo(nzoo), rn_grkzoo(nzoo)
      real(rk) :: rn_reszoo(nzoo), rn_retzoo(nzoo)
      real(rk) :: rn_morgel, rn_morcru, rn_motgel, rn_motcru
      real(rk) :: rn_grabac, rn_ggebac, rn_ggtbac, rn_kmobac, rn_kmfbac
      real(rk) :: rn_resbac, rn_retbac, rn_rembac
      real(rk) :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon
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
      real(rk) :: rn_scofer, rn_scmfer, rn_ligfer
      real(rk) :: rn_snkpoc, rn_snkhoc, rn_sisgoc, rn_siegoc, rn_snkmax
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
         'iron in huge particulate organic matter', 'small particulate organic carbon', &
         'large particulate organic carbon', 'huge particulate organic carbon', &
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
         'activate PlankTOM bgcflx CO2 and O2 air-sea exchange at the surface', default=.true.)
      call self%get_parameter(self%active_sediment, 'active_sediment', '', &
         'activate PlankTOM bottom sediment pools and remineralisation', default=.true.)
      call self%get_parameter(self%regime, 'regime', '', 'PlankTOM parameter preset: JT02 or JT03', default='JT03')

      select case (trim(self%regime))
      case ('JT02', 'jt02', 'Jt02')
         call set_jt02(self)
      case ('JT03', 'jt03', 'Jt03')
         call set_jt03(self)
      case default
         call self%fatal_error('initialize', 'Parameter regime must be JT02 or JT03.')
      end select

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
      call self%get_parameter(self%default_maximum_time_step, 'default_maximum_time_step', 's', &
         'time scale used to cap sediment remineralisation when FABM does not provide maximum_time_step', &
         default=86400.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%immigration, 'immigration', 'mol C L-1 d-1', &
         'small biological source that prevents permanent numerical extinction', default=1.0e-13_rk, minimum=0.0_rk)
      call self%get_parameter(self%iron_source, 'iron_source', 'mol Fe m-2 d-1', &
         'prescribed dissolved iron deposition flux at the surface (e.g. atmospheric dust)', default=0.0_rk)
      call self%get_parameter(self%rn_holexp, 'rn_holexp', '', &
         'Holling exponent for zooplankton grazing', default=self%rn_holexp, minimum=0.0_rk)
      call self%get_parameter(self%nn_morsqu, 'nn_morsqu', '', &
         'closure switch for gelatinous and crustacean zooplankton mortality', default=self%nn_morsqu, minimum=0, maximum=1)
      call self%get_parameter(self%rn_coccal, 'rn_coccal', 'mol CaCO3 mol C-1', &
         'calcification to photosynthesis ratio for coccolithophores', default=self%rn_coccal, minimum=0.0_rk)
      call self%get_parameter(self%rn_discal, 'rn_discal', '', &
         'fraction of calcite dissolved during coccolithophore losses', default=self%rn_discal, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_pteara, 'rn_pteara', 'mol CaCO3 mol C-1', &
         'aragonite production to pteropod organic carbon ratio', default=self%rn_pteara, minimum=0.0_rk)
      call self%get_parameter(self%rn_disara, 'rn_disara', '', &
         'fraction of aragonite dissolved during pteropod losses', default=self%rn_disara, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_lyscal, 'rn_lyscal', 'd-1 (mol L-1)^(1-rn_lyoco3)', &
         'subsaturated calcite dissolution rate', default=self%rn_lyscal, minimum=0.0_rk)
      call self%get_parameter(self%rn_lysara, 'rn_lysara', 'd-1 (mol L-1)^(1-rn_lyoco3)', &
         'subsaturated aragonite dissolution rate', default=self%rn_lysara, minimum=0.0_rk)
      call self%get_parameter(self%rn_lyoco3, 'rn_lyoco3', '', &
         'exponent for carbonate dissolution rate', default=self%rn_lyoco3, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkpoc, 'rn_snkpoc', 'm d-1', &
         'small particle sinking speed used by the sediment module', default=self%rn_snkpoc, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkhoc, 'rn_snkhoc', 'm d-1', &
         'huge particle sinking speed used by the sediment module', default=self%rn_snkhoc, minimum=0.0_rk)
      call self%get_parameter(self%rn_sisgoc, 'rn_sisgoc', 'm2 kg-1 d-1', &
         'ballasted large-particle sinking slope used by the sediment module', default=self%rn_sisgoc, minimum=0.0_rk)
      call self%get_parameter(self%rn_siegoc, 'rn_siegoc', '1', &
         'ballasted large-particle sinking exponent used by the sediment module', default=self%rn_siegoc, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkmax, 'rn_snkmax', 'm d-1', &
         'maximum large-particle sinking speed used by the sediment module', default=self%rn_snkmax, minimum=0.0_rk)

      do i = 1, ntracer
         select case (i)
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

      if (self%active_sediment) then
         do i = jpdsi, jphoc
            call self%register_state_variable(self%id_sed(i), 'sed_' // trim(names(i)), trim(bottom_units(i)), &
               'sediment pool of ' // trim(long_names(i)), initial_value=0.0_rk, minimum=0.0_rk)
         end do
      end if

      call register_aggregate_contributions(self)

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_par, standard_variables%downwelling_photosynthetic_radiative_flux, required=.false.)
      call self%register_dependency(self%id_etot, 'etot', 'W m-2', &
         'photosynthetically active radiation computed by PlankTOM optics', required=.false.)
      call self%register_dependency(self%id_salt, standard_variables%practical_salinity, required=.false.)
      call self%register_dependency(self%id_pres, standard_variables%pressure, required=.false.)
      call self%register_dependency(self%id_dens, standard_variables%density, required=.false.)
      call self%register_dependency(self%id_cell_thickness, standard_variables%cell_thickness, required=.false.)
      call self%register_dependency(self%id_wind, standard_variables%wind_speed, required=.false.)
      call self%register_dependency(self%id_ice, standard_variables%ice_area_fraction, required=.false.)
      call self%register_dependency(self%id_atm_pco2, standard_variables%mole_fraction_of_carbon_dioxide_in_air, &
         required=.false.)

      call self%register_diagnostic_variable(self%id_total_phyto, 'total_phyto', 'mol C L-1', 'total phytoplankton carbon')
      call self%register_diagnostic_variable(self%id_total_zoo, 'total_zoo', 'mol C L-1', 'total zooplankton carbon')
      call self%register_diagnostic_variable(self%id_total_chl, 'total_chl', 'g Chl L-1', 'total chlorophyll')
      call self%register_diagnostic_variable(self%id_gpp, 'gpp', 'mol C L-1 d-1', 'gross primary production')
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

      integer :: i, iz, ifood
      real(rk) :: tr(ntracer), dy(ntracer)
      real(rk) :: zoo(nzoo), phy(nphy), phy_fe(nphy), phy_chl(nphy)
      real(rk) :: temp, par, sal, pres, dens, total_phyto, total_zoo, total_chl, gpp
      real(rk) :: tgf(npft), xlim4(nphy), xlim5(nphy), xlim6(nphy), xlim3(nphy)
      real(rk) :: xlim2(nphy), xlim1(nphy), xlimpft(nphy), quota_fe(nphy), quota_chl(nphy)
      real(rk) :: pcmax(nphy), pctnut(nphy), pcphot(nphy), perfrm(nphy), xlim8(nphy), rhochl(nphy)
      real(rk) :: growth_c(nphy), growth_fe(nphy), growth_chl(nphy), docpro(nphy), docphy(nphy)
      real(rk) :: resphy_c(nphy), resphy_fe(nphy), resphy_chl(nphy)
      real(rk) :: food(nfood), cmp_food(nfood), graze(nfood, nzoo), fec_food(nfood), n_food(nfood)
      real(rk) :: denom, zprozoo, grazoc(nzoo), grazof(nzoo), grazon(nzoo)
      real(rk) :: reszoo_c(nzoo), mgezoo(nzoo), grapoc(nzoo), grarem(nzoo), grafer(nzoo)
      real(rk) :: compabio, cmp_gel, cmp_cru, torgel, torcru
      real(rk) :: o2fac, remik_doc, remik_part, denom_bac, remdoc, rempoc, remgoc, remhoc
      real(rk) :: remsfe, rembfe, remufe, remgon, bactge, demand_fe, avail_fe, resbac, ubafer, rbafer
      real(rk) :: consum_total, organic_respiration, consump, bac_growth, si_uptake, si_remin, dsi_remin_rate
      real(rk) :: zsi_eq, zsi_sat, xagg, xagg_turb, xaggfe, xaggdoc, xaggdoc2
      real(rk) :: xkeq, xfeequi, xlam1b, xscave, totprt, lig_b
      real(rk) :: silpot1, silpot2, ysopt, din_uptake, din_regen, po4_uptake, po4_regen
      real(rk) :: fe_uptake, fe_regen, grarem_doc, phy_grazed, fe_grazed, chl_grazed
      real(rk) :: poc_grazed, goc_grazed, hoc_grazed, sfe_grazed, bfe_grazed, ufe_grazed
      real(rk) :: grapoc_to_poc, grapoc_to_goc, grapoc_to_hoc
      real(rk) :: sfe_in, bfe_in, ufe_in, gon_in, z_grazed, dinlim_fix, fix_from_din
      real(rk) :: bsi, bsi_loss, caco3_prod, caco3_diss, loscal, losara, prcaca, proara
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara, carbonate_diss
      real(rk) :: remcal, remara, ak13, ak23, akb3, akw3, aksp, aksara, borat
      real(rk) :: dy_zoo(nzoo), dy_phy(nphy), dy_phy_fe(nphy), dy_phy_chl(nphy)

      _LOOP_BEGIN_

         do i = 1, ntracer
            _GET_(self%id(i), tr(i))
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
         gpp = 0.0_rk
         ph = 0.0_rk
         hi = 0.0_rk
         co3 = 0.0_rk
         hco3 = 0.0_rk
         omega_cal = 0.0_rk
         omega_ara = 0.0_rk
         carbonate_diss = 0.0_rk

         if (self%active_biology) then
            do i = 1, npft
               tgf(i) = exp(-((temp - self%rn_mutpft(i)) ** 2) / max(self%rn_mudpft(i) ** 2, rtrn))
            end do

            do i = 1, nphy
               xlim4(i) = tr(jppo4) / (tr(jppo4) + self%rn_kmpphy(i) + rtrn)
               xlim6(i) = tr(jpdin) / (tr(jpdin) + self%rn_kmnphy(i) + rtrn)
               xlim5(i) = 1.0_rk
            end do
            xlim6(6) = xlim6(6) + self%rn_munfix * (1.0_rk - xlim6(6))
            xlim5(1) = tr(jpsil) / (tr(jpsil) + self%rn_sildia + rtrn)

            do i = 1, nphy
               quota_fe(i) = min(max(phy_fe(i) / (phy(i) + rtrn), self%rn_qmiphy(i)), self%rn_qmaphy(i))
               quota_chl(i) = max(phy_chl(i) / (phy(i) + rtrn), rtrn)
               xlim3(i) = min((quota_fe(i) - self%rn_qmiphy(i)) / (self%rn_qopphy(i) - self%rn_qmiphy(i) + rtrn), 1.0_rk)
               xlim1(i) = ((self%rn_rhfphy(i) * self%rn_qmaphy(i) - self%rn_qmaphy(i)) &
                  * (self%rn_qmaphy(i) - quota_fe(i)) / (self%rn_qmaphy(i) - self%rn_qmiphy(i) + rtrn) + self%rn_qmaphy(i))
               xlim2(i) = tr(jpfer) / (tr(jpfer) + self%rn_kmfphy(i) + rtrn)
               xlimpft(i) = min(min(xlim4(i), xlim5(i)), min(xlim6(i), xlim3(i)))
               pcmax(i) = self%rn_mumpft(i) * (1.0_rk + self%rn_resphy(i))
               pctnut(i) = pcmax(i) * xlimpft(i) * tgf(6 + i)
               perfrm(i) = self%rn_alpphy(i) * quota_chl(i) * 4.6_rk * par * rday
               xlim8(i) = 1.0_rk - exp(-perfrm(i) / (pctnut(i) + rtrn))
               pcphot(i) = pctnut(i) * xlim8(i)
               rhochl(i) = self%rn_thmphy(i) * pcphot(i) / (perfrm(i) + rtrn)
               growth_c(i) = pcphot(i) * phy(i)
               growth_fe(i) = self%rn_mumpft(i) * (1.0_rk + self%rn_resphy(i)) * xlim1(i) &
                  * min(min(xlim4(i), xlim5(i)), min(xlim6(i), xlim2(i))) * xlim8(i) * tgf(6 + i) * phy(i)
               growth_chl(i) = rhochl(i) * growth_c(i)
               docpro(i) = self%rn_docphy(i) + (1.0_rk - xlimpft(i)) * self%rn_domphy(i)
               docphy(i) = growth_c(i) * docpro(i)
               resphy_c(i) = self%rn_resphy(i) * self%rn_mumpft(i) * tgf(6 + i) * phy(i)
               resphy_fe(i) = resphy_c(i) * phy_fe(i) / (phy(i) + rtrn)
               resphy_chl(i) = resphy_c(i) * phy_chl(i) / (phy(i) + rtrn)
            end do

            silpot1 = self%rn_ferbsi * min(1.0_rk, tr(jpsil) / (self%rn_sildia + rtrn)) &
               * (1.0_rk - min(tr(jpfer) / (self%rn_kmfphy(1) + rtrn), 1.0_rk))
            silpot2 = self%rn_silbsi * tr(jpsil) / (tr(jpsil) + self%rn_kmsbsi + rtrn)
            ysopt = min(self%rn_bsidia * max(silpot1, silpot2), 0.5_rk)
            si_uptake = growth_c(1) * ysopt

            food = 0.0_rk
            food(1) = tr(jppoc)
            food(2) = tr(jpgoc)
            food(3) = tr(jphoc)
            food(4) = tr(jpbac)
            do iz = 1, nzoo
               food(4 + iz) = zoo(iz)
            end do
            do i = 1, nphy
               food(9 + i) = phy(i)
            end do
            cmp_food = max(food - self%rn_gramin, 0.0_rk)

            graze = 0.0_rk
            do iz = 1, nzoo
               if (self%rn_holexp == 0.0_rk) then
                  denom = 1.0_rk
               else
                  denom = self%rn_grkzoo(iz) ** self%rn_holexp
                  do ifood = 1, nfood
                     denom = denom + (self%rn_prfzoo(ifood, iz) * food(ifood)) ** self%rn_holexp
                  end do
               end if
               zprozoo = self%rn_grazoo(iz) * tgf(1 + iz) * zoo(iz) / (denom + rtrn)
               do ifood = 1, nfood
                  if (ifood /= 9) then
                     if (self%rn_holexp > 1.0_rk) then
                        graze(ifood, iz) = zprozoo * (self%rn_prfzoo(ifood, iz) * cmp_food(ifood)) ** self%rn_holexp
                     else
                        graze(ifood, iz) = zprozoo * self%rn_prfzoo(ifood, iz) * cmp_food(ifood)
                     end if
                  end if
               end do
            end do

            fec_food = 0.0_rk
            fec_food(1) = tr(jpsfe) / (tr(jppoc) + rtrn)
            fec_food(2) = tr(jpbfe) / (tr(jpgoc) + rtrn)
            fec_food(3) = tr(jpufe) / (tr(jphoc) + rtrn)
            fec_food(4:9) = self%ferat3
            do i = 1, nphy
               fec_food(9 + i) = phy_fe(i) / (phy(i) + rtrn)
            end do

            n_food = redfield_nc
            n_food(2) = tr(jpgon) / (tr(jpgoc) + rtrn)

            do iz = 1, nzoo
               grazoc(iz) = sum(graze(:, iz))
               grazof(iz) = sum(graze(:, iz) * fec_food(:))
               grazon(iz) = sum(graze(:, iz) * n_food(:))
               reszoo_c(iz) = self%rn_reszoo(iz) * (self%rn_retzoo(iz) ** temp) * max(zoo(iz) - self%rn_gramin, 0.0_rk)
               mgezoo(iz) = min(1.0_rk - self%rn_unazoo(iz), self%rn_ggezoo(iz) + reszoo_c(iz) / (grazoc(iz) + rtrn))
               mgezoo(iz) = min(mgezoo(iz), grazof(iz) * (1.0_rk - self%rn_unazoo(iz)) / max(grazoc(iz) * self%ferat3, minfer))
               mgezoo(iz) = max(mgezoo(iz), 0.0_rk)
               grapoc(iz) = grazoc(iz) * self%rn_unazoo(iz)
               grarem(iz) = grazoc(iz) * (1.0_rk - mgezoo(iz) - self%rn_unazoo(iz))
               grafer(iz) = grazof(iz) * (1.0_rk - self%rn_unazoo(iz)) - self%ferat3 * mgezoo(iz) * grazoc(iz)
            end do

            compabio = sum(phy) + sum(zoo)
            cmp_gel = max(zoo(4) - self%rn_gramin, 0.0_rk)
            cmp_cru = max(zoo(5) - self%rn_gramin, 0.0_rk)
            if (self%nn_morsqu == 1) then
               torgel = self%rn_morgel * (self%rn_motgel ** temp) * cmp_gel ** 2
               torcru = self%rn_morcru * (self%rn_motcru ** temp) * cmp_cru ** 2
            else
               torgel = self%rn_morgel * (self%rn_motgel ** temp) * cmp_gel / (20.0e-6_rk + cmp_gel + rtrn) * compabio
               torcru = self%rn_morcru * (self%rn_motcru ** temp) * cmp_cru / (20.0e-6_rk + cmp_cru + rtrn) * compabio
            end if

            o2fac = (tr(jpoxy) + 3.0e-6_rk) / (10.0e-6_rk + tr(jpoxy) + rtrn)
            remik_doc = self%rn_grabac * tgf(1) * o2fac * tr(jpbac)
            remik_part = self%rn_grabac * tgf(1) * o2fac * max(tr(jpbac), self%rn_rembac)
            denom_bac = self%rn_kmobac + self%rn_gbadoc * tr(jpdoc) + self%rn_gbapoc * tr(jppoc) &
               + self%rn_gbagoc * tr(jpgoc) + self%rn_gbahoc * tr(jphoc)
            remdoc = remik_doc * self%rn_gbadoc * tr(jpdoc) / (denom_bac + rtrn)
            rempoc = remik_part * self%rn_gbapoc * tr(jppoc) / (denom_bac + rtrn)
            remgoc = remik_part * self%rn_gbagoc * tr(jpgoc) / (denom_bac + rtrn)
            remhoc = remik_part * self%rn_gbahoc * tr(jphoc) / (denom_bac + rtrn)
            remsfe = remik_part * self%rn_gbapoc * tr(jpsfe) / (denom_bac + rtrn)
            rembfe = remik_part * self%rn_gbagoc * tr(jpbfe) / (denom_bac + rtrn)
            remufe = remik_part * self%rn_gbahoc * tr(jpufe) / (denom_bac + rtrn)
            remgon = remik_part * self%rn_gbagon * tr(jpgon) / (denom_bac + rtrn)
            bactge = max(0.0_rk, self%rn_ggebac - self%rn_ggtbac * temp)
            demand_fe = bactge * self%ferat3 * (remdoc + rempoc + remgoc + remhoc)
            avail_fe = remsfe + rembfe + remufe + tr(jpfer) / (tr(jpfer) + self%rn_kmfbac + rtrn) * demand_fe
            if (demand_fe > minfer) bactge = min(bactge, avail_fe / max(demand_fe, minfer))
            bactge = max(bactge, 0.0_rk)
            resbac = self%rn_resbac * (self%rn_retbac ** temp) * max(tr(jpbac) - 1.0e-10_rk, 0.0_rk)
            ubafer = max(demand_fe - (remsfe + rembfe + remufe), 0.0_rk) * tr(jpfer) / (tr(jpfer) + self%rn_kmfbac + rtrn)
            rbafer = max(-(demand_fe - (remsfe + rembfe + remufe)), 0.0_rk)
            consum_total = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
            organic_respiration = consum_total + sum(resphy_c) + sum(reszoo_c) + sum(grarem * self%rn_sigzoo)
            ! consump matches bgcbio.F90:212: PFT respiration + DOC/POC/HOC bacterial uptake,
            ! with the bulk GOC carbon contribution replaced by the variable-N:C remgon flux
            ! (remgon/redfield_nc = remgon*ratc2n) minus bacterial GOC assimilation.
            consump = organic_respiration - remgoc + remgon / redfield_nc

            din_uptake = sum(growth_c) * redfield_nc
            dinlim_fix = tr(jpdin) / (tr(jpdin) + self%rn_kmnphy(6) + rtrn)
            fix_from_din = dinlim_fix / (xlim6(6) + rtrn)
            din_uptake = din_uptake - growth_c(6) * redfield_nc * (1.0_rk - fix_from_din)
            din_regen = consump * redfield_nc
            dy(jpdin) = dy(jpdin) - din_uptake + din_regen

            po4_uptake = sum(growth_c) * redfield_pc
            po4_regen = consump * redfield_pc
            dy(jppo4) = dy(jppo4) - po4_uptake + po4_regen

            ! PISCES-v2 BSi dissolution (bgcsnk.F90:218-228), R.Y. Jul 2025.
            ! zsi_eq is in umol/L; tr(jpdsi) is in mol/L, hence the 1e6 conversion.
            zsi_eq = 10.0_rk ** (6.44_rk - 968.0_rk / (temp + deg_kelvin))
            zsi_sat = max(0.0_rk, (zsi_eq - tr(jpdsi) * 1.0e6_rk) / zsi_eq)
            dsi_remin_rate = self%rn_remdsi * ( &
               0.225_rk * (1.0_rk + temp / 15.0_rk) * zsi_sat &
               + 0.775_rk * ((1.0_rk + temp / 400.0_rk) ** 4 * zsi_sat) ** 9)
            si_remin = dsi_remin_rate * tr(jpdsi)
            bsi = tr(jpbsi)
            bsi_loss = (resphy_c(1) + sum(graze(10, :))) * bsi / (phy(1) + rtrn)
            dy(jpsil) = dy(jpsil) - si_uptake + si_remin
            dy(jpbsi) = dy(jpbsi) + si_uptake - bsi_loss
            dy(jpdsi) = dy(jpdsi) + bsi_loss - si_remin

            ! Particle aggregation / disaggregation (bgcsnk.F90:118-153).
            ! rn_turbf approximates min(avt/5e-4, 1) — host-supplied avt is not
            ! available in the FABM port, so we expose a constant factor (default 1).
            xagg_turb = self%rn_turbf
            xagg = (self%rn_ag1poc * xagg_turb + self%rn_ag4poc) * tr(jppoc) ** 2 &
                 + (self%rn_ag2poc * xagg_turb + self%rn_ag3poc) * tr(jppoc) * tr(jpgoc)
            xaggfe = xagg * tr(jpsfe) / (tr(jppoc) + rtrn)
            xaggdoc = (self%rn_ag5doc * tr(jpdoc) + self%rn_ag7doc * tr(jppoc)) &
                    * xagg_turb * tr(jpdoc)
            xaggdoc2 = self%rn_ag6doc * tr(jpgoc) * xagg_turb * tr(jpdoc)

            ! Iron scavenging (Parekh 2005 / Aumont-Bopp 2006, bgcsnk.F90:246-256).
            ! Constant ligand: rn_ligfer (3-D ligfer(j,k) field not available).
            xkeq = 10.0_rk ** (17.27_rk - 1565.7_rk / (temp + deg_kelvin))
            lig_b = 1.0_rk + self%rn_ligfer * xkeq - xkeq * tr(jpfer)
            xfeequi = (-lig_b + sqrt(lig_b ** 2 + 4.0_rk * tr(jpfer) * xkeq)) &
                    / (2.0_rk * xkeq)
            totprt = tr(jppoc) + tr(jpgoc) + tr(jphoc) + tr(jpcal) + tr(jpdsi)
            xlam1b = self%rn_scmfer + self%rn_scofer * totprt * 1.0e6_rk
            xscave = xfeequi * xlam1b

            fe_uptake = sum(growth_fe)
            fe_regen = remsfe + rembfe + remufe + sum(grafer) + sum(resphy_fe) + sum(reszoo_c) * self%ferat3 + rbafer
            dy(jpfer) = dy(jpfer) - fe_uptake + fe_regen - ubafer - xscave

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
            dy(jppoc) = dy(jppoc) + grapoc_to_poc - rempoc - poc_grazed - xagg + xaggdoc
            dy(jpgoc) = dy(jpgoc) + grapoc_to_goc - remgoc - goc_grazed + xagg + xaggdoc2
            dy(jphoc) = dy(jphoc) + grapoc_to_hoc + torgel + torcru - remhoc - hoc_grazed
            dy(jpgon) = dy(jpgon) + gon_in - remgon - goc_grazed * tr(jpgon) / (tr(jpgoc) + rtrn) &
                      + (xagg + xaggdoc2) * redfield_nc

            sfe_grazed = poc_grazed * tr(jpsfe) / (tr(jppoc) + rtrn)
            bfe_grazed = goc_grazed * tr(jpbfe) / (tr(jpgoc) + rtrn)
            ufe_grazed = hoc_grazed * tr(jpufe) / (tr(jphoc) + rtrn)
            dy(jpsfe) = dy(jpsfe) + sfe_in - remsfe - sfe_grazed - xaggfe
            dy(jpbfe) = dy(jpbfe) + bfe_in - rembfe - bfe_grazed + xaggfe
            dy(jpufe) = dy(jpufe) + ufe_in + (torgel + torcru) * self%ferat3 - remufe - ufe_grazed

            bac_growth = bactge * (remdoc + rempoc + remgoc + remhoc)
            dy(jpbac) = dy(jpbac) + bac_growth - resbac - sum(graze(4, :)) + self%immigration

            dy_zoo = 0.0_rk
            do iz = 1, nzoo
               z_grazed = sum(graze(4 + iz, :))
               dy_zoo(iz) = dy_zoo(iz) + mgezoo(iz) * grazoc(iz) - reszoo_c(iz) - z_grazed + self%immigration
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
               dy_phy(i) = dy_phy(i) + growth_c(i) - resphy_c(i) - docphy(i) - phy_grazed + self%immigration
               fe_grazed = phy_grazed * phy_fe(i) / (phy(i) + rtrn)
               chl_grazed = phy_grazed * phy_chl(i) / (phy(i) + rtrn)
               dy_phy_fe(i) = dy_phy_fe(i) + growth_fe(i) - resphy_fe(i) - fe_grazed + self%immigration * self%rn_qopphy(i)
               dy_phy_chl(i) = dy_phy_chl(i) + growth_chl(i) - resphy_chl(i) - chl_grazed &
                  + self%immigration * max(quota_chl(i), rtrn)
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
            dy(jpdic) = dy(jpdic) - sum(growth_c + docphy) + organic_respiration - caco3_prod + caco3_diss
            dy(jptal) = dy(jptal) + alknut * (sum(growth_c + docphy) - organic_respiration) &
               - 2.0_rk * caco3_prod + 2.0_rk * caco3_diss
            dy(jpoxy) = dy(jpoxy) + rato2c * (sum(growth_c + docphy) - organic_respiration) &
               - (growth_c(6) + docphy(6)) * redfield_nc * (1.0_rk - fix_from_din) * 1.25_rk

            gpp = sum(growth_c)
         end if

         if (self%active_carbonate_chemistry) then
            call carbonate_speciation(tr(jptal), tr(jpdic), temp, sal, pres, dens, &
               hi, ph, co3, hco3, omega_cal, omega_ara, ak13, ak23, akb3, akw3, aksp, aksara, borat)
            remcal = max(tr(jpcal) * self%rn_lyscal * max(1.0_rk - omega_cal, 0.0_rk), 0.0_rk) ** self%rn_lyoco3
            remara = max(tr(jpara) * self%rn_lysara * max(1.0_rk - omega_ara, 0.0_rk), 0.0_rk) ** self%rn_lyoco3
            remcal = min(remcal, tr(jpcal))
            remara = min(remara, tr(jpara))
            carbonate_diss = remcal + remara
            dy(jpcal) = dy(jpcal) - remcal
            dy(jpara) = dy(jpara) - remara
            dy(jptal) = dy(jptal) + 2.0_rk * carbonate_diss
            dy(jpdic) = dy(jpdic) + carbonate_diss
         end if

         do i = 1, ntracer
            _ADD_SOURCE_(self%id(i), dy(i) / rday)
         end do

         total_phyto = sum(phy)
         total_zoo = sum(zoo)
         total_chl = sum(phy_chl)
         _SET_DIAGNOSTIC_(self%id_total_phyto, total_phyto)
         _SET_DIAGNOSTIC_(self%id_total_zoo, total_zoo)
         _SET_DIAGNOSTIC_(self%id_total_chl, total_chl)
         _SET_DIAGNOSTIC_(self%id_gpp, gpp)
         _SET_DIAGNOSTIC_(self%id_diag_par, par)
         _SET_DIAGNOSTIC_(self%id_diag_temp, temp)
         _SET_DIAGNOSTIC_(self%id_ph, ph)
         _SET_DIAGNOSTIC_(self%id_hi, hi)
         _SET_DIAGNOSTIC_(self%id_co3, co3)
         _SET_DIAGNOSTIC_(self%id_hco3, hco3)
         _SET_DIAGNOSTIC_(self%id_omega_cal, omega_cal)
         _SET_DIAGNOSTIC_(self%id_omega_ara, omega_ara)
         _SET_DIAGNOSTIC_(self%id_caco3_diss, carbonate_diss)

      _LOOP_END_
   end subroutine do

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      ! Surface deposition flux (e.g. atmospheric dust) for dissolved iron.
      ! Parameter is mol Fe m-2 d-1; FABM expects [conc · m / s] for _ADD_SURFACE_FLUX_.
      ! id_fer is in mol Fe L-1, so convert: (mol/m2/d) -> (mol/L · m/s) = * 1e-3 / 86400.
      real(rk), parameter :: flux_conv = 1.0e-3_rk / 86400.0_rk

      real(rk) :: tal, dic, oxy, temp, sal, pres, dens, wind, ice, atm_pco2
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk) :: ak13, ak23, akb3, akw3, aksp, aksara, borat
      real(rk) :: carbonate_alkalinity, h2co3, ztkel, vapor
      real(rk) :: kgco2, kgo2, pco2_air, pco2_water, dpco2
      real(rk) :: co2_flux, o2_flux, chemc_co2, chemc_o2

      _SURFACE_LOOP_BEGIN_
         _ADD_SURFACE_FLUX_(self%id(jpfer), self%iron_source * flux_conv)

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

            call carbonate_speciation(max(tal, 0.0_rk), max(dic, 0.0_rk), temp, max(sal, 0.0_rk), &
               max(pres, 0.0_rk), max(dens, rtrn), hi, ph, co3, hco3, omega_cal, omega_ara, &
               ak13, ak23, akb3, akw3, aksp, aksara, borat)
            carbonate_alkalinity = tal - (akw3 / max(hi, rtrn) - hi + borat / (1.0_rk + hi / max(akb3, rtrn)))
            h2co3 = max((2.0_rk * dic - carbonate_alkalinity) / (2.0_rk + ak13 / max(hi, rtrn)), 0.0_rk)

            ztkel = max(temp + temzer, 250.0_rk)
            vapor = min(max(exp(20.1050_rk - 0.0097982_rk * ztkel - 6163.10_rk / ztkel), 0.0_rk), 0.99_rk)
            pco2_air = max(atm_pco2, 0.0_rk) * (1.0_rk - vapor)
            chemc_co2 = co2_solubility(temp, max(sal, 0.0_rk))
            chemc_o2 = o2_solubility(temp, max(sal, 0.0_rk))
            call gas_transfer_velocity(temp, max(wind, 0.0_rk), min(max(ice, 0.0_rk), 1.0_rk), kgco2, kgo2)

            co2_flux = kgco2 * (pco2_air * chemc_co2 - h2co3)
            o2_flux = kgo2 * (self%atmospheric_o2_fraction * chemc_o2 * (1.0_rk - vapor) - oxy)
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
      real(rk) :: sink_speed(ntracer), dep_area(ntracer)
      real(rk) :: temp, sal, pres, dens, h, max_dt, tgf_bac, o2fac, remik, zdenom
      real(rk) :: zsi_eq, zsi_sat, si_remin_rate, xdens_num, xdens_den, xdens, dnsmin, xvsink
      real(rk) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk) :: ak13, ak23, akb3, akw3, aksp, aksara, borat
      real(rk) :: rem_area, max_rem_area, sediment_floor
      real(rk) :: rem_c, rem_caco3, o2_sink, max_o2_sink, po4_flux, din_flux

      if (.not. self%active_sediment) return

      _BOTTOM_LOOP_BEGIN_

         do i = 1, ntracer
            _GET_(self%id(i), tr(i))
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
         max_dt = max(self%default_maximum_time_step, rtrn)

         sed = 0.0_rk
         sed_conc = 0.0_rk
         do i = jpdsi, jphoc
            _GET_BOTTOM_(self%id_sed(i), sed(i))
            sed(i) = max(sed(i), 0.0_rk)
            sed_conc(i) = sed(i) / (1000.0_rk * h)
         end do

         sink_speed = 0.0_rk
         dep_area = 0.0_rk
         xdens_num = (tr(jpgoc) * moworg + tr(jpcal) * mowco3 + tr(jpara) * mowco3 + tr(jpdsi) * mwsio2) * 1.0e6_rk
         xdens_den = tr(jpgoc) * moworg / rhoorg + tr(jpcal) * mowco3 / rhoco3 &
                   + tr(jpara) * mowco3 / rhoco3 + tr(jpdsi) * mwsio2 / rhsio2
         if (xdens_den > rtrn) then
            xdens = xdens_num / xdens_den - max(dens, rtrn)
         else
            xdens = 0.0_rk
         end if
         dnsmin = (self%rn_snkpoc / max(self%rn_sisgoc, rtrn)) ** (1.0_rk / max(self%rn_siegoc, rtrn))
         xvsink = min(self%rn_sisgoc * max(xdens, dnsmin) ** self%rn_siegoc, self%rn_snkmax)
         sink_speed(jpdsi:jphoc) = xvsink / rday
         sink_speed(jppoc) = self%rn_snkpoc / rday
         sink_speed(jpsfe) = self%rn_snkpoc / rday
         sink_speed(jphoc) = self%rn_snkhoc / rday
         sink_speed(jpufe) = self%rn_snkhoc / rday

         do i = jpdsi, jphoc
            dep_area(i) = sink_speed(i) * tr(i) * 1000.0_rk
            _ADD_BOTTOM_FLUX_(self%id(i), -sink_speed(i) * tr(i))
         end do

         rem = 0.0_rk
         tgf_bac = exp(-((temp - self%rn_mutpft(1)) ** 2) / max(self%rn_mudpft(1) ** 2, rtrn))
         o2fac = (tr(jpoxy) + 3.0e-6_rk) / (10.0e-6_rk + tr(jpoxy) + rtrn)
         remik = self%rn_grabac * tgf_bac * o2fac * max(tr(jpbac), self%rn_rembac)
         zdenom = self%rn_kmobac + self%rn_gbapoc * sed_conc(jppoc) + self%rn_gbagoc * sed_conc(jpgoc) &
                + self%rn_gbahoc * sed_conc(jphoc) + rtrn
         rem(jppoc) = remik * self%rn_gbapoc * sed_conc(jppoc) / zdenom
         rem(jpgoc) = remik * self%rn_gbagoc * sed_conc(jpgoc) / zdenom
         rem(jpgon) = remik * self%rn_gbagon * sed_conc(jpgon) / zdenom
         rem(jphoc) = remik * self%rn_gbahoc * sed_conc(jphoc) / zdenom
         rem(jpsfe) = remik * self%rn_gbapoc * sed_conc(jpsfe) / zdenom
         rem(jpbfe) = remik * self%rn_gbagoc * sed_conc(jpbfe) / zdenom
         rem(jpufe) = remik * self%rn_gbahoc * sed_conc(jpufe) / zdenom

         zsi_eq = 10.0_rk ** (6.44_rk - 968.0_rk / (temp + deg_kelvin))
         zsi_sat = max(0.0_rk, (zsi_eq - tr(jpsil) * 1.0e6_rk) / zsi_eq)
         si_remin_rate = self%rn_remdsi * ( &
            0.225_rk * (1.0_rk + temp / 15.0_rk) * zsi_sat &
            + 0.775_rk * ((1.0_rk + temp / 400.0_rk) ** 4 * zsi_sat) ** 9)
         rem(jpdsi) = si_remin_rate * sed_conc(jpdsi)

         call carbonate_speciation(tr(jptal), tr(jpdic), temp, max(sal, 0.0_rk), max(pres, 0.0_rk), &
            max(dens, rtrn), hi, ph, co3, hco3, omega_cal, omega_ara, ak13, ak23, akb3, akw3, aksp, aksara, borat)
         rem(jpcal) = max(sed_conc(jpcal) * self%rn_lyscal * max(1.0_rk - omega_cal, 0.0_rk), 0.0_rk) ** self%rn_lyoco3
         rem(jpara) = max(sed_conc(jpara) * self%rn_lysara * max(1.0_rk - omega_ara, 0.0_rk), 0.0_rk) ** self%rn_lyoco3

         sediment_floor = self%rn_gramin * 1000.0_rk * h
         do i = jpdsi, jphoc
            rem_area = rem(i) / rday * 1000.0_rk * h
            max_rem_area = max(sed(i) - sediment_floor, 0.0_rk) / max_dt + dep_area(i)
            rem_area = min(max(rem_area, 0.0_rk), max_rem_area)
            rem(i) = rem_area * rday / (1000.0_rk * h)
            _ADD_BOTTOM_SOURCE_(self%id_sed(i), dep_area(i) - rem_area)
         end do

         rem_c = rem(jppoc) + rem(jpgoc) + rem(jphoc)
         rem_caco3 = rem(jpcal) + rem(jpara)
         max_o2_sink = tr(jpoxy) * rday / max_dt
         o2_sink = min(rem_c * rato2c, max_o2_sink)
         po4_flux = (rem(jppoc) + rem(jphoc)) * redfield_pc + rem(jpgon) * (redfield_pc / redfield_nc)
         din_flux = 0.8_rk * (o2_sink - rem_c * rato2c) + (rem(jppoc) + rem(jphoc)) * redfield_nc + rem(jpgon)

         _ADD_BOTTOM_FLUX_(self%id(jpsil), rem(jpdsi) * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jppo4), po4_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpoxy), -o2_sink * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpdin), din_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpfer), (rem(jpsfe) + rem(jpbfe) + rem(jpufe)) * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jpdic), (rem_c + rem_caco3) * h / rday)
         _ADD_BOTTOM_FLUX_(self%id(jptal), (-alknut * rem_c + 2.0_rk * rem_caco3) * h / rday)

      _BOTTOM_LOOP_END_
   end subroutine do_bottom

   subroutine carbonate_speciation(tal, dic, temp, sal, pres, dens, hi, ph, co3, hco3, &
      omega_cal, omega_ara, ak13, ak23, akb3, akw3, aksp, aksara, borat)
      real(rk), intent(in) :: tal, dic, temp, sal, pres, dens
      real(rk), intent(out) :: hi, ph, co3, hco3, omega_cal, omega_ara
      real(rk), intent(out) :: ak13, ak23, akb3, akw3, aksp, aksara, borat

      integer :: iter
      real(rk) :: salt, tkel, zsqrt, sal15, zlogt, ztr, cl, tc, pres_bar
      real(rk) :: ckb, ck1, ck2, ckw, ak1, ak2, akb, aksp0, cpexp
      real(rk) :: h, carbonate_alkalinity, discriminant, h_next

      salt = max(sal, 1.0e-6_rk)
      tkel = max(temp + temzer, 250.0_rk)
      zsqrt = sqrt(salt)
      sal15 = salt ** 1.5_rk
      zlogt = log(tkel)
      ztr = 1.0_rk / tkel
      cl = salt * salchl
      tc = temp
      pres_bar = max(pres, 0.0_rk) / 10.0_rk

      ckb = (cb0 + cb1 * zsqrt + cb2 * salt + cb3 * sal15 + cb4 * salt ** 2) * ztr &
         + (cb5 + cb6 * zsqrt + cb7 * salt) &
         + (cb8 + cb9 * zsqrt + cb10 * salt) * zlogt + cb11 * zsqrt * tkel
      ck1 = c10 * ztr + c11 + c12 * zlogt + (c13 * ztr + c14) * zsqrt &
         + c15 * salt + c16 * sal15 + log(max(1.0_rk + c17 * salt, rtrn))
      ck2 = c20 * ztr + c21 + c22 * zlogt + (c23 * ztr + c24) * zsqrt &
         + c25 * salt + c26 * sal15 + log(max(1.0_rk + c27 * salt, rtrn))
      ckw = cw0 * ztr + cw1 + cw2 * zlogt + (cw3 * ztr + cw4 + cw5 * zlogt) * zsqrt + cw6 * salt

      ak1 = exp(ck1)
      ak2 = exp(ck2)
      akb = exp(ckb)
      akw3 = exp(ckw)

      aksp0 = 1.0e-7_rk * (akcc1 + akcc2 * salt ** third + akcc3 * log10(salt) + akcc4 * tkel ** 2)
      cpexp = pres_bar / (rgas * tkel)
      akb3 = akb * exp(cpexp * (devkb - devkbt * tc))
      ak13 = ak1 * exp(cpexp * (devk1 - devk1t * tc))
      ak23 = ak2 * exp(cpexp * (devk2 - devk2t * tc))
      aksp = aksp0 * exp(cpexp * (devks - devkst * tc))
      aksara = 1.45_rk * aksp0 * exp(cpexp * (32.8_rk - devkst * tc))
      borat = bor1 * max(dens, rtrn) * 1.0e-3_rk * cl * bor2

      h = 1.0e-8_rk
      do iter = 1, 10
         carbonate_alkalinity = tal - (akw3 / h - h + borat / (1.0_rk + h / akb3))
         carbonate_alkalinity = max(carbonate_alkalinity, rtrn)
         discriminant = (dic - carbonate_alkalinity) ** 2 &
            + 4.0_rk * (carbonate_alkalinity * ak23 / ak13) * (2.0_rk * dic - carbonate_alkalinity)
         discriminant = max(discriminant, 0.0_rk)
         h_next = 0.5_rk * ak13 / carbonate_alkalinity * ((dic - carbonate_alkalinity) + sqrt(discriminant))
         if (h_next > 0.0_rk) h = min(max(h_next, 1.0e-12_rk), 1.0e-3_rk)
      end do

      hi = h
      carbonate_alkalinity = tal - (akw3 / hi - hi + borat / (1.0_rk + hi / akb3))
      carbonate_alkalinity = max(carbonate_alkalinity, 0.0_rk)
      co3 = max(carbonate_alkalinity / (2.0_rk + hi / ak23), 0.0_rk)
      hco3 = max(carbonate_alkalinity / (1.0_rk + 2.0_rk * ak23 / hi), 0.0_rk)
      omega_cal = co3 * calcon / max(aksp, rtrn)
      omega_ara = co3 * calcon / max(aksara, rtrn)
      ph = -log10(max(hi, rtrn))
   end subroutine carbonate_speciation

   elemental real(rk) function co2_solubility(temp, sal)
      real(rk), intent(in) :: temp, sal

      real(rk) :: tkel, qtt, qtt2

      tkel = max(temp + temzer, 250.0_rk)
      qtt = 0.01_rk * tkel
      qtt2 = qtt ** 2
      co2_solubility = exp(c00 + c01 / qtt + c02 * log(qtt) &
         + max(sal, 0.0_rk) * (c03 + c04 * qtt + c05 * qtt2)) * co2_solubility_scale
   end function co2_solubility

   elemental real(rk) function o2_solubility(temp, sal)
      real(rk), intent(in) :: temp, sal

      real(rk) :: tkel, qtt, qtt2

      tkel = max(temp + temzer, 250.0_rk)
      qtt = 0.01_rk * tkel
      qtt2 = qtt ** 2
      o2_solubility = exp(ox0 + ox1 / qtt + ox2 * log(qtt) &
         + max(sal, 0.0_rk) * (ox3 + ox4 * qtt + ox5 * qtt2)) * o2_solubility_scale
   end function o2_solubility

   elemental subroutine gas_transfer_velocity(temp, wind, ice, kgco2, kgo2)
      real(rk), intent(in)  :: temp, wind, ice
      real(rk), intent(out) :: kgco2, kgo2

      real(rk) :: ttc, ttc2, ttc3, ttc4, kgwan, schmico2, schmio2

      ttc = min(39.0_rk, temp)
      ttc2 = ttc ** 2
      ttc3 = ttc ** 3
      ttc4 = ttc ** 4
      kgwan = 0.251_rk * wind * wind / 100.0_rk / 3600.0_rk * (1.0_rk - ice)
      schmico2 = 2116.8_rk - 136.25_rk * ttc + 4.7353_rk * ttc2 - 0.092307_rk * ttc3 + 0.0007555_rk * ttc4
      schmio2 = 1920.4_rk - 135.6_rk * ttc + 5.2122_rk * ttc2 - 0.10939_rk * ttc3 + 0.00093777_rk * ttc4
      kgco2 = kgwan * sqrt(660.0_rk / max(schmico2, rtrn))
      kgo2 = kgwan * sqrt(660.0_rk / max(schmio2, rtrn))
   end subroutine gas_transfer_velocity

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
      case (jpdsi, jppoc, jpbac)
         initial_value = 0.5e-6_rk
      case (jpgoc)
         initial_value = 0.1e-6_rk
      case (jphoc)
         initial_value = 0.05e-6_rk
      case (jpsfe)
         initial_value = 0.5e-6_rk * self%ferat3
      case (jpbfe)
         initial_value = 0.1e-6_rk * self%ferat3
      case (jpufe)
         initial_value = 0.05e-6_rk * self%ferat3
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

      select case (index)
      case (jppoc, jpsfe)
         vertical_velocity = -10.0_rk / rday
      case (jpgoc, jpgon, jpbfe, jpcal, jpara, jpdsi, jpbsi)
         vertical_velocity = -10.0_rk / rday
      case (jphoc, jpufe)
         vertical_velocity = -150.0_rk / rday
      case default
         vertical_velocity = 0.0_rk
      end select
   end function vertical_velocity

   subroutine register_aggregate_contributions(self)
      class (type_uea_planktom), intent(inout) :: self

      integer :: i

      call add_c(self, jpdic, 1.0_rk)
      call add_c(self, jpdoc, 1.0_rk)
      call add_c(self, jpcal, 1.0_rk)
      call add_c(self, jpara, 1.0_rk)
      do i = jppoc, jpfix
         call add_c(self, i, 1.0_rk)
      end do

      call add_n(self, jpdin, 1.0_rk)
      call add_n(self, jpgon, 1.0_rk)
      call add_n(self, jpdoc, redfield_nc)
      call add_n(self, jppoc, redfield_nc)
      call add_n(self, jphoc, redfield_nc)
      do i = jpbac, jpfix
         call add_n(self, i, redfield_nc)
      end do

      call add_p(self, jppo4, 1.0_rk)
      call add_p(self, jpdoc, redfield_pc)
      do i = jppoc, jpfix
         call add_p(self, i, redfield_pc)
      end do

      call add_si(self, jpsil, 1.0_rk)
      call add_si(self, jpdsi, 1.0_rk)
      call add_si(self, jpbsi, 1.0_rk)

      call add_fe(self, jpfer)
      do i = jpsfe, jpufe
         call add_fe(self, i)
      end do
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

   subroutine set_jt02(self)
      class (type_uea_planktom), intent(inout) :: self

      self%ferat3 = 5.0e-6_rk
      self%nn_morsqu = 0
      self%nn_sizzoo = [0, 1, 1, 2, 2]
      self%rn_ggezoo = [0.29_rk, 0.25_rk, 0.25_rk, 0.30_rk, 0.30_rk]
      self%rn_sigzoo = [0.66_rk, 0.68_rk, 0.68_rk, 0.70_rk, 0.70_rk]
      self%rn_unazoo = [0.50_rk, 0.50_rk, 0.50_rk, 0.50_rk, 0.50_rk]
      self%rn_grazoo = [3.86_rk, 1.20_rk, 2.84_rk, 1.20_rk, 0.53_rk]
      self%rn_grkzoo = [8.0e-6_rk, 8.0e-6_rk, 18.0e-6_rk, 15.0e-6_rk, 15.0e-6_rk]
      self%rn_reszoo = [0.008_rk, 0.015_rk, 0.008_rk, 0.0293_rk, 0.0121_rk]
      self%rn_retzoo = [1.0897_rk, 1.0748_rk, 1.0887_rk, 1.0654_rk, 1.0942_rk]
      self%rn_morgel = 0.03_rk
      self%rn_morcru = 0.015_rk
      self%rn_motgel = 1.0184_rk
      self%rn_motcru = 1.1161_rk
      self%rn_grabac = 4.76_rk
      self%rn_ggebac = 0.21_rk
      self%rn_ggtbac = 0.0_rk
      self%rn_kmobac = 75.0e-6_rk
      self%rn_kmfbac = 2.5e-9_rk
      self%rn_resbac = 0.008_rk
      self%rn_retbac = 1.1_rk
      self%rn_rembac = 0.65e-6_rk
      self%rn_gbadoc = 0.088_rk
      self%rn_gbapoc = 8.76_rk
      self%rn_gbagoc = 8.76_rk
      self%rn_gbahoc = 8.76_rk
      self%rn_gbagon = 11.42_rk
      self%rn_gramin = 1.0e-10_rk
      self%rn_holexp = 1.0_rk

      self%rn_prfzoo = transpose(reshape([ &
         0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         3.0_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 0.2_rk, &
         0.0_rk, 0.0_rk, 0.0_rk, 1.0_rk, 0.2_rk, &
         0.0_rk, 0.1_rk, 0.0_rk, 3.0_rk, 0.2_rk, &
         0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
         0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, &
         1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
         0.7_rk, 0.7_rk, 0.7_rk, 0.7_rk, 0.7_rk, &
         2.5_rk, 0.3_rk, 0.3_rk, 0.1_rk, 0.1_rk, &
         3.0_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
         1.0_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk], [nzoo, nfood]))

      self%rn_kmnphy = [0.2e-6_rk, 0.2e-6_rk, 0.2e-6_rk, 0.15e-6_rk, 0.2e-6_rk, 1.3e-6_rk]
      self%rn_kmpphy = [6.0e-8_rk, 12.0e-8_rk, 9.0e-8_rk, 6.0e-8_rk, 40.0e-8_rk, 25.0e-8_rk]
      call set_shared_phyto(self)
      self%rn_mutpft = [15.20_rk, 16.70_rk, 25.00_rk, 28.40_rk, 26.60_rk, 16.90_rk, &
                        24.60_rk, 24.20_rk, 20.30_rk, 27.70_rk, 15.00_rk, 27.80_rk]
      self%rn_mudpft = [30.5_rk, 14.1_rk, 15.05_rk, 22.7_rk, 20.0_rk, 15.8_rk, &
                        26.1_rk, 16.9_rk, 15.0_rk, 23.2_rk, 20.0_rk, 8.0_rk]
      call rescale_prfzoo(self)
   end subroutine set_jt02

   subroutine set_jt03(self)
      class (type_uea_planktom), intent(inout) :: self

      self%ferat3 = 5.0e-6_rk
      self%nn_morsqu = 1
      self%nn_sizzoo = [0, 1, 1, 2, 2]
      self%rn_ggezoo = [0.35_rk, 0.20_rk, 0.25_rk, 0.35_rk, 0.30_rk]
      self%rn_sigzoo = [0.66_rk, 0.68_rk, 0.68_rk, 0.70_rk, 0.70_rk]
      self%rn_unazoo = [0.20_rk, 0.30_rk, 0.30_rk, 0.30_rk, 0.30_rk]
      self%rn_grazoo = [3.86_rk, 1.20_rk, 2.84_rk, 1.20_rk, 0.53_rk]
      self%rn_grkzoo = [8.9e-6_rk, 10.0e-6_rk, 18.0e-6_rk, 16.5e-6_rk, 20.0e-6_rk]
      self%rn_reszoo = [0.008_rk, 0.015_rk, 0.008_rk, 0.0293_rk, 0.0121_rk]
      self%rn_retzoo = [1.0897_rk, 1.0748_rk, 1.0887_rk, 1.0654_rk, 1.0942_rk]
      self%rn_morgel = 0.01_rk
      self%rn_morcru = 0.01_rk
      self%rn_motgel = 1.0184_rk
      self%rn_motcru = 1.1161_rk
      self%rn_grabac = 4.76_rk
      self%rn_ggebac = 0.21_rk
      self%rn_ggtbac = 0.0_rk
      self%rn_kmobac = 75.0e-6_rk
      self%rn_kmfbac = 2.5e-9_rk
      self%rn_resbac = 0.01_rk
      self%rn_retbac = 1.1_rk
      self%rn_rembac = 0.1e-6_rk
      self%rn_gbadoc = 0.088_rk
      self%rn_gbapoc = 8.76_rk
      self%rn_gbagoc = 8.76_rk
      self%rn_gbahoc = 8.76_rk
      self%rn_gbagon = 11.42_rk
      self%rn_gramin = 1.0e-10_rk
      self%rn_holexp = 2.0_rk

      self%rn_prfzoo = transpose(reshape([ &
         0.15_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.15_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.15_rk, 0.1_rk, 0.1_rk, 0.0_rk, 0.1_rk, &
         1.0_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk, &
         0.0_rk, 0.5_rk, 0.5_rk, 0.5_rk, 0.5_rk, &
         0.0_rk, 0.0_rk, 0.0_rk, 0.7_rk, 0.5_rk, &
         0.0_rk, 0.2_rk, 0.0_rk, 1.0_rk, 0.4_rk, &
         0.0_rk, 0.0_rk, 0.0_rk, 0.0_rk, 0.1_rk, &
         0.0_rk, 0.0_rk, 0.0_rk, 0.1_rk, 0.0_rk, &
         0.1_rk, 0.6_rk, 1.0_rk, 0.2_rk, 1.0_rk, &
         0.1_rk, 0.7_rk, 0.5_rk, 0.2_rk, 1.0_rk, &
         0.5_rk, 0.7_rk, 0.1_rk, 0.2_rk, 0.3_rk, &
         0.3_rk, 0.5_rk, 0.0_rk, 0.1_rk, 0.1_rk, &
         0.1_rk, 1.0_rk, 1.0_rk, 0.2_rk, 1.0_rk, &
         1.0_rk, 0.1_rk, 0.1_rk, 0.1_rk, 0.1_rk], [nzoo, nfood]))

      self%rn_kmnphy = [0.5e-6_rk, 0.4e-6_rk, 0.3e-6_rk, 0.1e-6_rk, 0.5e-6_rk, 1.0e-6_rk]
      self%rn_kmpphy = [6.0e-8_rk, 6.0e-8_rk, 3.5e-8_rk, 1.0e-8_rk, 6.0e-8_rk, 2.0e-8_rk]
      call set_shared_phyto(self)
      self%rn_alpphy = [1.2e-6_rk, 1.0e-6_rk, 1.0e-6_rk, 1.0e-6_rk, 1.2e-6_rk, 1.0e-6_rk]
      self%rn_mutpft = [15.20_rk, 16.70_rk, 25.00_rk, 28.40_rk, 26.60_rk, 16.90_rk, &
                        24.60_rk, 24.20_rk, 20.30_rk, 27.70_rk, 15.00_rk, 27.80_rk]
      self%rn_mudpft = [30.5_rk, 14.1_rk, 15.05_rk, 22.7_rk, 20.0_rk, 15.8_rk, &
                        26.1_rk, 16.9_rk, 10.7_rk, 23.2_rk, 20.0_rk, 8.0_rk]
      call rescale_prfzoo(self)
   end subroutine set_jt03

   ! PlankTOM trcini_planktom.F90:497-520: rescale rn_prfzoo by totbio/biowprf so
   ! that the predator's effective grazing distributes across its prey set with
   ! biomass-weighted preferences. Without this step the raw namelist values
   ! under-state grazing by ~2-3x and zoo with narrow diets (pte/mes/gel/cru)
   ! cannot clear basal respiration. Uniform rn_bmspft = 1 matches the JT03
   ! namelist; non-uniform weights would need an explicit rn_bmspft array.
   subroutine rescale_prfzoo(self)
      class (type_uea_planktom), intent(inout) :: self
      integer  :: iz, ifood
      real(rk) :: totbio, biowprf

      do iz = 1, nzoo
         totbio  = 0.0_rk
         biowprf = 0.0_rk
         do ifood = 1, nfood
            if (self%rn_prfzoo(ifood, iz) > rtrn) then
               totbio  = totbio  + 1.0_rk
               biowprf = biowprf + self%rn_prfzoo(ifood, iz)
            end if
         end do
         if (biowprf > rtrn) then
            do ifood = 1, nfood
               self%rn_prfzoo(ifood, iz) = totbio / biowprf * self%rn_prfzoo(ifood, iz)
            end do
         end if
      end do
   end subroutine rescale_prfzoo

   subroutine set_shared_phyto(self)
      class (type_uea_planktom), intent(inout) :: self

      self%rn_bsidia = 0.13_rk
      self%rn_sildia = 2.0e-6_rk
      self%rn_munfix = 0.56_rk
      self%rn_ferbsi = 1.0_rk
      self%rn_silbsi = 4.0_rk
      self%rn_kmsbsi = 100.0e-6_rk
      self%rn_remdsi = 0.03_rk
      self%rn_retdsi = -11200.0_rk
      self%rn_readsi = 0.1_rk

      ! Aggregation (namelist.trc.sms; identical in JT02/JT03).
      self%rn_ag1poc = 1.2e4_rk
      self%rn_ag2poc = 1.0e4_rk
      self%rn_ag3poc = 140.0_rk
      self%rn_ag4poc = 150.0_rk
      self%rn_ag5doc = 180.0_rk
      self%rn_ag6doc = 3.9e3_rk
      self%rn_ag7doc = 1.0e3_rk
      self%rn_turbf = 1.0_rk
      self%rn_snkpoc = 10.0_rk
      self%rn_snkhoc = 150.0_rk
      self%rn_sisgoc = 0.0303_rk
      self%rn_siegoc = 0.6923_rk
      self%rn_snkmax = 150.0_rk

      ! Iron scavenging (constant ligand approximating ligfer).
      self%rn_scofer = 3.0e-3_rk
      self%rn_scmfer = 0.0_rk
      self%rn_ligfer = 0.8e-9_rk
      self%rn_coccal = 0.6_rk
      self%rn_discal = 0.75_rk
      self%rn_pteara = 0.52_rk
      self%rn_disara = 0.75_rk
      self%rn_lyoco3 = 2.0_rk
      self%rn_lyscal = 0.253_rk
      self%rn_lysara = 0.253_rk

      self%rn_resphy = [0.12_rk, 0.15_rk, 0.15_rk, 0.15_rk, 0.15_rk, 0.15_rk]
      self%rn_docphy = [0.05_rk, 0.05_rk, 0.05_rk, 0.05_rk, 0.05_rk, 0.05_rk]
      self%rn_domphy = [0.45_rk, 0.45_rk, 0.45_rk, 0.45_rk, 0.45_rk, 0.45_rk]
      self%rn_mumpft = [1.67_rk, 1.27_rk, 1.27_rk, 1.43_rk, 1.81_rk, 0.26_rk]
      self%rn_kmfphy = [10.0e-9_rk, 10.0e-9_rk, 5.0e-9_rk, 5.0e-9_rk, 15.0e-9_rk, 15.0e-9_rk]
      self%rn_rhfphy = [29.0_rk, 29.0_rk, 29.0_rk, 29.0_rk, 29.0_rk, 29.0_rk]
      self%rn_qmaphy = [20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk, 20.0e-6_rk]
      self%rn_qmiphy = [4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk, 4.0e-6_rk]
      self%rn_qopphy = [8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk, 8.6e-6_rk]
      self%rn_alpphy = [1.2e-6_rk, 1.0e-6_rk, 1.0e-6_rk, 1.0e-6_rk, 1.0e-6_rk, 1.0e-6_rk]
      self%rn_thmphy = [0.60_rk, 0.45_rk, 0.35_rk, 0.20_rk, 0.60_rk, 0.20_rk]
   end subroutine set_shared_phyto

end module uea_planktom
