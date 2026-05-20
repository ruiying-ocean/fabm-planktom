#include "fabm_driver.h"

module uea_planktom

   use fabm_types
   use uea_shared, only: total_chlorophyll, ntracer, nzoo, nphy, npft, nfood, &
      jptal, jpoxy, jpdic, jpdin, jpsil, jppo4, jpfer, jpdoc, jpdsi, jpcal, jpara, jpgon, &
      jpsfe, jpbfe, jpufe, jppoc, jpgoc, jphoc, jpbac, jppro, jppte, jpmes, jpgel, jpcru, &
      jpdia, jpmix, jpcoc, jppic, jppha, jpfix, jpdfe, jpnfe, jpcfe, jppfe, jphfe, jpffe, &
      jpdch, jpnch, jpcch, jppch, jphch, jpfch, jpbsi, &
      rday, rtrn, deg_kelvin, redfield_nc, redfield_pc, rato2c, alknut, temzer
   use uea_grazing, only: zooplankton_grazing, update_grazing_fluxes
   use uea_iron,    only: iron_particle_dy

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom
      ! State variables we still own: bac + 5 zoo. Phyto (jpdia..jpfix, jpdfe..jpffe,
      ! jpdch..jpfch, jpbsi) are now owned by uea/phytoplankton instances (Phase 1b);
      ! dissolved (jptal..jpdoc) by uea/tracer (Phase 1a); POM particles by uea/pom.
      type (type_state_variable_id) :: id(ntracer)

      ! State dependencies for tracers we read but don't own.
      type (type_state_variable_id) :: id_poc, id_sfe
      type (type_state_variable_id) :: id_goc, id_gon, id_bfe
      type (type_state_variable_id) :: id_hoc, id_ufe
      type (type_state_variable_id) :: id_cal, id_ara, id_dsi

      ! Phyto state dependencies (Phase 1b). Each id_phy_c/fe/ch(i) is wired by
      ! the YAML coupling block to the matching uea/phytoplankton instance's c,
      ! fe, ch state variable. id_dia_si is only wired (and read) when the
      ! diatom instance carries an si state.
      type (type_state_variable_id) :: id_phy_c(nphy), id_phy_fe(nphy), id_phy_ch(nphy)
      type (type_state_variable_id) :: id_dia_si

      type (type_dependency_id) :: id_temp, id_par, id_etot, id_salt, id_depth
      type (type_horizontal_dependency_id) :: id_lat
      type (type_surface_dependency_id) :: id_iron_deposition

      type (type_dependency_id) :: id_iron_xscave
      type (type_dependency_id) :: id_iron_xscave_to_sfe, id_iron_xscave_to_bfe, id_iron_xscave_to_ufe
      type (type_dependency_id) :: id_iron_extra_loss, id_iron_photolysis_gain
      type (type_dependency_id) :: id_iron_dy_sfe_coll, id_iron_dy_bfe_coll, id_iron_dy_ufe_coll
      type (type_dependency_id) :: id_iron_fe3, id_iron_fel1

      type (type_dependency_id) :: id_bac_remdoc, id_bac_rempoc, id_bac_remgoc, id_bac_remhoc, id_bac_remgon
      type (type_dependency_id) :: id_bac_remsfe, id_bac_rembfe, id_bac_remufe
      type (type_dependency_id) :: id_bac_bactge, id_bac_resbac, id_bac_ubafer, id_bac_rbafer
      type (type_dependency_id) :: id_bac_growth

      type (type_dependency_id) :: id_agg_xagg, id_agg_xaggfe, id_agg_xaggdoc, id_agg_xaggdoc2

      type (type_global_dependency_id) :: id_max_dt
      type (type_diagnostic_variable_id) :: id_total_phyto, id_total_zoo, id_total_chl
      type (type_diagnostic_variable_id) :: id_diag_par, id_diag_temp
      type (type_diagnostic_variable_id) :: id_poc_export
      type (type_diagnostic_variable_id) :: id_denitr
      type (type_diagnostic_variable_id) :: id_fe3, id_fel1, id_scav, id_coll, id_precip

      logical  :: active_biology
      real(rk) :: default_temperature, default_par, iron_source
      real(rk) :: default_salinity, default_maximum_time_step
      real(rk) :: ferat3

      integer  :: nn_morsqu, nn_sizzoo(nzoo)
      real(rk) :: rn_bmspft(nfood), rn_prfzoo(nfood, nzoo)
      real(rk) :: rn_ggezoo(nzoo), rn_sigzoo(nzoo), rn_unazoo(nzoo)
      real(rk) :: rn_grazoo(nzoo), rn_grkzoo(nzoo)
      real(rk) :: rn_reszoo(nzoo), rn_retzoo(nzoo)
      real(rk) :: rn_morgel, rn_morcru, rn_motgel, rn_motcru
      real(rk) :: rn_denno3
      real(rk) :: rn_gramin, rn_holexp

      ! Per-PFT temperature growth window. After Phase 1b only the zoo
      ! indices (2..6 = pro/pte/mes/gel/cru) are referenced — phyto tgf is
      ! per-instance in uea/phytoplankton and bac tgf in uea/bacteria_planktom.
      ! Kept as a npft array so the zooplankton_grazing interface (which takes
      ! tgf(npft)) does not need a change for Phase 1b.
      real(rk) :: rn_mutpft(npft), rn_mudpft(npft)

      real(rk) :: rn_remdsi, rn_retdsi, rn_readsi
      ! Calcite (cocco) and aragonite (pte) parameters. After Phase 1b cocco's
      ! growth-time prcaca and respiration-time loscal are applied in the cocco
      ! phytoplankton instance; this coordinator still applies the grazing-driven
      ! cocco loscal (zoo grazing rates are computed here until Phase 2). The
      ! cocco YAML instance must set rn_coccal / rn_discal to the same values.
      real(rk) :: rn_coccal, rn_discal, rn_pteara, rn_disara
      real(rk) :: rn_snkpoc, rn_snkgoc, rn_snkhoc
   contains
      procedure :: initialize
      procedure :: do
      procedure :: do_surface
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

      character(len=3), parameter :: phy_codes(nphy) = [character(len=3) :: &
         'dia', 'mix', 'coc', 'pic', 'pha', 'fix']

      call self%get_parameter(self%active_biology, 'active_biology', '', &
         'activate the ported PlankTOM biological source-minus-sink core', default=.true.)

      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
      call self%get_parameter(self%default_par, 'default_par', 'W m-2', &
         'photosynthetically active radiation used when the host does not provide one', default=35.0_rk)
      call self%get_parameter(self%default_salinity, 'default_salinity', '1e-3', &
         'practical salinity used when the host does not provide one', default=35.0_rk, minimum=0.0_rk)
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
            ! Owned by uea_pom (pom_small / pom_large / pom_huge) — state dependencies below.
            cycle
         case (jptal, jpoxy, jpdic, jpdin, jpsil, jppo4, jpfer, jpdoc)
            ! Owned by uea_tracer instances (Phase 1a) — state dependencies below.
            cycle
         case (jpdia:jpfix, jpdfe:jpffe, jpdch:jpfch, jpbsi)
            ! Owned by uea/phytoplankton instances (Phase 1b) — state dependencies below.
            cycle
         case default
            call self%register_state_variable(self%id(i), trim(names(i)), trim(units(i)), trim(long_names(i)), &
               initial_value=initial_value(self, i), vertical_movement=vertical_velocity(i), minimum=0.0_rk)
         end select
      end do

      call self%register_state_dependency(self%id(jptal), 'tal', 'mol eq L-1', 'total alkalinity')
      call self%register_state_dependency(self%id(jpoxy), 'oxy', 'mol O2 L-1', 'oxygen')
      call self%register_state_dependency(self%id(jpdic), 'dic', 'mol C L-1',  'dissolved inorganic carbon')
      call self%register_state_dependency(self%id(jpdin), 'din', 'mol N L-1',  'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id(jpsil), 'sil', 'mol Si L-1', 'silicate')
      call self%register_state_dependency(self%id(jppo4), 'po4', 'mol P L-1',  'phosphate')
      call self%register_state_dependency(self%id(jpfer), 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id(jpdoc), 'doc', 'mol C L-1',  'dissolved organic carbon')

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

      ! Phyto state dependencies (one set of c/fe/ch per PFT). The YAML coupling
      ! block resolves these to the uea/phytoplankton instances.
      do i = 1, nphy
         call self%register_state_dependency(self%id_phy_c(i),  trim(phy_codes(i)) // '_c', &
            'mol C L-1', trim(long_names(jpdia + i - 1)))
         call self%register_state_dependency(self%id_phy_fe(i), trim(phy_codes(i)) // '_fe', &
            'mol Fe L-1', trim(long_names(jpdfe + i - 1)))
         call self%register_state_dependency(self%id_phy_ch(i), trim(phy_codes(i)) // '_ch', &
            'g Chl L-1', trim(long_names(jpdch + i - 1)))
      end do
      call self%register_state_dependency(self%id_dia_si, 'dia_si', 'mol Si L-1', 'diatom biogenic silica')

      call register_aggregate_contributions(self)

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_par, standard_variables%downwelling_photosynthetic_radiative_flux, required=.false.)
      call self%register_dependency(self%id_depth, standard_variables%depth)
      call self%register_horizontal_dependency(self%id_lat, standard_variables%latitude)
      call self%register_dependency(self%id_etot, 'etot', 'W m-2', &
         'photosynthetically active radiation computed by PlankTOM optics', required=.false.)
      call self%register_dependency(self%id_salt, standard_variables%practical_salinity, required=.false.)
      call self%register_dependency(self%id_max_dt, standard_variables%maximum_time_step, required=.false.)
      call self%register_dependency(self%id_iron_deposition, 'iron_deposition_flux', 'mol Fe m-2 s-1', &
         'dissolved iron deposition flux from atmospheric dust', required=.false.)

      ! Iron chemistry diagnostics from a coupled iron submodel
      ! (uea/iron_planktom or uea/iron_pisces).
      call self%register_dependency(self%id_iron_xscave, 'xscave', 'mol Fe L-1 d-1', &
         'total Fe scavenging loss from dissolved pool')
      call self%register_dependency(self%id_iron_xscave_to_sfe, 'xscave_to_sfe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to SFE')
      call self%register_dependency(self%id_iron_xscave_to_bfe, 'xscave_to_bfe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to BFE')
      call self%register_dependency(self%id_iron_xscave_to_ufe, 'xscave_to_ufe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to UFE')
      call self%register_dependency(self%id_iron_extra_loss, 'fer_extra_loss', 'mol Fe L-1 d-1', &
         'irreversible Fe loss (precipitation + coastal scavenging; PISCES only)')
      call self%register_dependency(self%id_iron_photolysis_gain, 'fer_photolysis_gain', 'mol Fe L-1 d-1', &
         'photolytic Fe return to dissolved pool (PISCES only)')
      call self%register_dependency(self%id_iron_dy_sfe_coll, 'dy_sfe_coll', 'mol Fe L-1 d-1', &
         'colloidal pumping to SFE (PISCES only)')
      call self%register_dependency(self%id_iron_dy_bfe_coll, 'dy_bfe_coll', 'mol Fe L-1 d-1', &
         'colloidal pumping to BFE (PISCES only)')
      call self%register_dependency(self%id_iron_dy_ufe_coll, 'dy_ufe_coll', 'mol Fe L-1 d-1', &
         'colloidal pumping to UFE (PISCES only)')
      call self%register_dependency(self%id_iron_fe3, 'iron_fe3', 'mol Fe L-1', &
         'free Fe3+ (PISCES only; zero for baseline)')
      call self%register_dependency(self%id_iron_fel1, 'iron_fel1', 'mol Fe L-1', &
         'ligand-bound Fe (PISCES only; zero for baseline)')

      call self%register_dependency(self%id_bac_remdoc, 'bac_remdoc', 'mol C L-1 d-1', 'bacterial DOC uptake')
      call self%register_dependency(self%id_bac_rempoc, 'bac_rempoc', 'mol C L-1 d-1', 'bacterial POC uptake')
      call self%register_dependency(self%id_bac_remgoc, 'bac_remgoc', 'mol C L-1 d-1', 'bacterial GOC uptake')
      call self%register_dependency(self%id_bac_remhoc, 'bac_remhoc', 'mol C L-1 d-1', 'bacterial HOC uptake')
      call self%register_dependency(self%id_bac_remgon, 'bac_remgon', 'mol N L-1 d-1', 'bacterial GON uptake')
      call self%register_dependency(self%id_bac_remsfe, 'bac_remsfe', 'mol Fe L-1 d-1', 'bacterial SFE release')
      call self%register_dependency(self%id_bac_rembfe, 'bac_rembfe', 'mol Fe L-1 d-1', 'bacterial BFE release')
      call self%register_dependency(self%id_bac_remufe, 'bac_remufe', 'mol Fe L-1 d-1', 'bacterial UFE release')
      call self%register_dependency(self%id_bac_bactge, 'bac_bactge', '1', 'bacterial growth efficiency')
      call self%register_dependency(self%id_bac_resbac, 'bac_resbac', 'mol C L-1 d-1', 'bacterial respiration')
      call self%register_dependency(self%id_bac_ubafer, 'bac_ubafer', 'mol Fe L-1 d-1', 'bacterial Fe uptake')
      call self%register_dependency(self%id_bac_rbafer, 'bac_rbafer', 'mol Fe L-1 d-1', 'bacterial Fe respiration')
      call self%register_dependency(self%id_bac_growth, 'bac_growth', 'mol C L-1 d-1', &
         'bacterial carbon assimilation = bactge * sum(rem*)')

      call self%register_dependency(self%id_agg_xagg, 'agg_xagg', 'mol C L-1 d-1', 'POC->GOC aggregation')
      call self%register_dependency(self%id_agg_xaggfe, 'agg_xaggfe', 'mol Fe L-1 d-1', 'SFE->BFE aggregation')
      call self%register_dependency(self%id_agg_xaggdoc, 'agg_xaggdoc', 'mol C L-1 d-1', 'DOC->POC aggregation')
      call self%register_dependency(self%id_agg_xaggdoc2, 'agg_xaggdoc2', 'mol C L-1 d-1', 'DOC->GOC aggregation')

      call self%register_diagnostic_variable(self%id_fe3, 'Fe3', 'mol Fe L-1', 'free inorganic iron (Fe'')')
      call self%register_diagnostic_variable(self%id_fel1, 'FeL1', 'mol Fe L-1', 'ligand-complexed iron')
      call self%register_diagnostic_variable(self%id_scav, 'iron_scav', 'mol Fe L-1 d-1', 'iron scavenging rate')
      call self%register_diagnostic_variable(self%id_coll, 'iron_coll', 'mol Fe L-1 d-1', 'colloidal pumping rate')
      call self%register_diagnostic_variable(self%id_precip, 'iron_precip', 'mol Fe L-1 d-1', 'Fe3+ precipitation rate')

      call self%register_diagnostic_variable(self%id_total_phyto, 'total_phyto', 'mol C L-1', 'total phytoplankton carbon')
      call self%register_diagnostic_variable(self%id_total_zoo, 'total_zoo', 'mol C L-1', 'total zooplankton carbon')
      call self%register_diagnostic_variable(self%id_total_chl, 'total_chl', 'g Chl L-1', 'total chlorophyll')
      call self%register_diagnostic_variable(self%id_denitr, 'denitr', 'mol N L-1 d-1', &
         'denitrification rate (bac+zoo respiration; phyto-resp denitrification is per-phyto)')
      call self%register_diagnostic_variable(self%id_poc_export, 'poc_export', 'mol C m-2 s-1', &
         'downward POC + GOC sinking flux')
      call self%register_diagnostic_variable(self%id_diag_par, 'par', 'W m-2', 'photosynthetically active radiation')
      call self%register_diagnostic_variable(self%id_diag_temp, 'temp', 'degree_Celsius', 'temperature')
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer :: i, iz
      real(rk) :: tr(ntracer), dy(ntracer)
      real(rk) :: zoo(nzoo), phy(nphy), phy_fe(nphy), phy_chl(nphy)
      real(rk) :: dia_si
      real(rk) :: temp, par, sal, total_phyto, total_zoo, total_chl
      real(rk) :: ws_poc, ws_goc, ws_hoc, poc_export
      real(rk) :: tgf(npft)
      real(rk) :: graze(nfood, nzoo), grazoc(nzoo), grazof(nzoo), grazon(nzoo)
      real(rk) :: reszoo_c(nzoo), mgezoo(nzoo), grapoc(nzoo), grarem(nzoo), grafer(nzoo)
      real(rk) :: torgel, torcru
      real(rk) :: remdoc, rempoc, remgoc, remhoc, remsfe, rembfe, remufe, remgon
      real(rk) :: bactge, resbac, ubafer, rbafer
      real(rk) :: consum_total, organic_respiration, consump, bac_growth
      real(rk) :: si_remin, dsi_remin_rate
      real(rk) :: nitrfac, delo2, denitr
      real(rk) :: zsi_eq, zsi_sat, xagg, xaggfe, xaggdoc, xaggdoc2
      real(rk) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk) :: fer_extra_loss, fer_photolysis_gain, dy_sfe_coll, dy_bfe_coll, dy_ufe_coll
      real(rk) :: pisces_fe3, pisces_fel1, pisces_scav_d, pisces_coll_d, pisces_precip_d
      real(rk) :: din_regen, po4_regen
      real(rk) :: limiter_dt_days, nutrient_demand, nutrient_available, limiter_scale, max_dt
      real(rk) :: fe_regen
      real(rk) :: grarem_doc, phy_grazed, fe_grazed, chl_grazed
      real(rk) :: poc_grazed, goc_grazed, hoc_grazed
      real(rk) :: grapoc_to_poc, grapoc_to_goc, grapoc_to_hoc
      real(rk) :: sfe_in, bfe_in, ufe_in, gon_in, z_grazed
      real(rk) :: bsi_graze_loss, caco3_prod, caco3_diss, loscal_graze
      real(rk) :: losara, proara
      real(rk) :: dy_zoo(nzoo)
      real(rk) :: dy_phy_c(nphy), dy_phy_fe(nphy), dy_phy_chl(nphy)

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
            case (jpdia:jpfix, jpdfe:jpffe, jpdch:jpfch, jpbsi)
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

         do i = 1, nphy
            _GET_(self%id_phy_c(i),  tr(jpdia + i - 1))
            _GET_(self%id_phy_fe(i), tr(jpdfe + i - 1))
            _GET_(self%id_phy_ch(i), tr(jpdch + i - 1))
         end do
         _GET_(self%id_dia_si, tr(jpbsi))

         do i = 1, ntracer
            tr(i) = max(tr(i), 0.0_rk)
         end do
         do iz = 1, nzoo
            zoo(iz) = tr(jppro + iz - 1)
         end do
         do i = 1, nphy
            phy(i)     = tr(jpdia + i - 1)
            phy_fe(i)  = tr(jpdfe + i - 1)
            phy_chl(i) = tr(jpdch + i - 1)
         end do
         dia_si = tr(jpbsi)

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
         sal = max(sal, 0.0_rk)

         dy        = 0.0_rk
         denitr    = 0.0_rk
         dy_phy_c  = 0.0_rk
         dy_phy_fe = 0.0_rk
         dy_phy_chl= 0.0_rk
         bsi_graze_loss = 0.0_rk
         limiter_dt_days = max(max_dt / rday, rtrn)

         if (self%active_biology) then
            ! Per-PFT T factor for the grazing kernel (zoo indices 2..6 = pro/pte/mes/gel/cru).
            ! Bac (index 1) and phyto (7..12) are computed in their own submodels.
            tgf = 0.0_rk
            do i = 2, nzoo + 1
               tgf(i) = exp(-((temp - self%rn_mutpft(i)) ** 2) / max(self%rn_mudpft(i) ** 2, rtrn))
            end do

            call zooplankton_grazing(tr(jppoc), tr(jpgoc), tr(jphoc), tr(jpbac), tr(jpsfe), tr(jpbfe), &
               tr(jpufe), tr(jpgon), zoo, phy, phy_fe, temp, tgf, self%ferat3, self%nn_morsqu, &
               self%rn_prfzoo, self%rn_ggezoo, self%rn_unazoo, self%rn_grazoo, self%rn_grkzoo, &
               self%rn_reszoo, self%rn_retzoo, self%rn_morgel, self%rn_morcru, self%rn_motgel, &
               self%rn_motcru, self%rn_gramin, self%rn_holexp, graze, grazoc, grazof, reszoo_c, &
               mgezoo, grapoc, grarem, grafer, torgel, torcru, grazon=grazon)

            _GET_(self%id_bac_remdoc, remdoc)
            _GET_(self%id_bac_rempoc, rempoc)
            _GET_(self%id_bac_remgoc, remgoc)
            _GET_(self%id_bac_remhoc, remhoc)
            _GET_(self%id_bac_remgon, remgon)
            _GET_(self%id_bac_remsfe, remsfe)
            _GET_(self%id_bac_rembfe, rembfe)
            _GET_(self%id_bac_remufe, remufe)
            _GET_(self%id_bac_bactge, bactge)
            _GET_(self%id_bac_resbac, resbac)
            _GET_(self%id_bac_ubafer, ubafer)
            _GET_(self%id_bac_rbafer, rbafer)
            _GET_(self%id_bac_growth, bac_growth)

            ! organic_respiration covers bac + zoo only after Phase 1b. Each phyto
            ! instance applies its own resphy_c contribution to DIC/OXY/TAL/DIN
            ! (including the denitrification split) locally, so this aggregate
            ! intentionally does NOT include sum(resphy_c).
            consum_total = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
            organic_respiration = consum_total + sum(reszoo_c) + sum(grarem * self%rn_sigzoo)
            consump = organic_respiration - remgoc + remgon / redfield_nc

            call limit_goc_grazing(limiter_dt_days, tr(jpgon), graze)
            call limit_phyto_grazing(limiter_dt_days, phy, graze)
            call limit_bacteria_losses(limiter_dt_days, tr(jpbac), bac_growth, resbac, graze)
            call update_grazing_fluxes(tr(jppoc), tr(jpgoc), tr(jphoc), tr(jpsfe), tr(jpbfe), tr(jpufe), &
               tr(jpgon), phy, phy_fe, self%ferat3, self%rn_ggezoo, self%rn_unazoo, reszoo_c, graze, &
               grazoc, grazof, mgezoo, grapoc, grarem, grafer, grazon=grazon)
            call limit_zoo_losses(limiter_dt_days, self%rn_gramin, zoo, reszoo_c, mgezoo, grazoc, &
               graze, torgel, torcru)

            consum_total = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
            organic_respiration = consum_total + sum(reszoo_c) + sum(grarem * self%rn_sigzoo)
            consump = organic_respiration - remgoc + remgon / redfield_nc

            ! Denitrification (NEMO bgcnul.F90:69-76, bgcbio.F90:216-219) — covers
            ! bac+zoo respiration only. Each phyto applies its own denitrification
            ! split using the same rn_denno3 formula, so the total denitr signal
            ! equals organic_respiration_total * 0.8 * rato2c * nitrfac.
            nitrfac = max(-0.5_rk, (self%rn_denno3 - tr(jpoxy)) &
               / (2.0_rk * self%rn_denno3 + tr(jpoxy)))
            nitrfac = (sin(nitrfac * 3.141592653589793_rk) + 1.0_rk) / 2.0_rk
            delo2  = rato2c * organic_respiration * (1.0_rk - nitrfac)
            denitr = 0.8_rk * rato2c * organic_respiration * nitrfac

            din_regen = consump * redfield_nc
            dy(jpdin) = dy(jpdin) + din_regen - denitr

            po4_regen = organic_respiration * redfield_pc
            dy(jppo4) = dy(jppo4) + po4_regen

            ! DSi remineralisation (PISCES-v2 bgcsnk.F90:218-228). BSi uptake and
            ! resp-driven BSi loss are applied by the diatom phytoplankton instance;
            ! this coordinator handles only the standing-pool DSi -> Sil conversion
            ! and the graze-driven BSi loss.
            zsi_eq = 10.0_rk ** (6.44_rk - 968.0_rk / (temp + deg_kelvin))
            zsi_sat = max(0.0_rk, (zsi_eq - tr(jpsil) * 1.0e6_rk) / zsi_eq)
            dsi_remin_rate = self%rn_remdsi * ( &
               0.225_rk * (1.0_rk + temp / 15.0_rk) * zsi_sat &
               + 0.775_rk * ((1.0_rk + temp / 400.0_rk) ** 4 * zsi_sat) ** 9)
            si_remin = dsi_remin_rate * tr(jpdsi)
            dy(jpsil) = dy(jpsil) + si_remin
            dy(jpdsi) = dy(jpdsi) - si_remin

            bsi_graze_loss = sum(graze(10, :)) * dia_si / (phy(1) + rtrn)
            dy(jpdsi) = dy(jpdsi) + bsi_graze_loss

            _GET_(self%id_agg_xagg,     xagg)
            _GET_(self%id_agg_xaggfe,   xaggfe)
            _GET_(self%id_agg_xaggdoc,  xaggdoc)
            _GET_(self%id_agg_xaggdoc2, xaggdoc2)

            ! Iron regen / sinks for the coordinator path only — phyto growth_fe
            ! is per-instance now. rbafer already nets bacterial uptake against
            ! the remsfe/rembfe/remufe particulate-Fe release.
            fe_regen = sum(grafer) + sum(reszoo_c) * self%ferat3 + rbafer

            _GET_(self%id_iron_xscave,         xscave)
            _GET_(self%id_iron_xscave_to_sfe,  xscave_to_sfe)
            _GET_(self%id_iron_xscave_to_bfe,  xscave_to_bfe)
            _GET_(self%id_iron_xscave_to_ufe,  xscave_to_ufe)
            _GET_(self%id_iron_extra_loss,      fer_extra_loss)
            _GET_(self%id_iron_photolysis_gain, fer_photolysis_gain)
            _GET_(self%id_iron_dy_sfe_coll, dy_sfe_coll)
            _GET_(self%id_iron_dy_bfe_coll, dy_bfe_coll)
            _GET_(self%id_iron_dy_ufe_coll, dy_ufe_coll)
            _GET_(self%id_iron_fe3,  pisces_fe3)
            _GET_(self%id_iron_fel1, pisces_fel1)
            pisces_scav_d   = xscave
            pisces_coll_d   = dy_sfe_coll + dy_bfe_coll + dy_ufe_coll
            pisces_precip_d = fer_extra_loss

            ! Coordinator-side Fe-availability limiter. After Phase 1b the
            ! per-phyto growth_fe drain is applied by each phytoplankton instance
            ! and is not in this cap; the cap protects the bac (ubafer) and
            ! iron-chemistry (xscave, fer_extra_loss) drains against fer supply.
            nutrient_demand    = ubafer + xscave + fer_extra_loss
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
            end if
            dy(jpfer) = dy(jpfer) + fe_regen - ubafer - xscave &
                                  - fer_extra_loss + fer_photolysis_gain

            ! DOC: phyto docphy is applied by each phyto instance.
            grarem_doc = sum(grarem * (1.0_rk - self%rn_sigzoo))
            dy(jpdoc) = dy(jpdoc) + grarem_doc + resbac / 3.0_rk - remdoc &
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
            dy(jppoc) = dy(jppoc) + grapoc_to_poc - rempoc - poc_grazed - xagg + xaggdoc + resbac / 3.0_rk
            dy(jpgoc) = dy(jpgoc) + grapoc_to_goc - remgoc - goc_grazed + xagg + xaggdoc2
            dy(jphoc) = dy(jphoc) + grapoc_to_hoc + torgel + torcru - remhoc - hoc_grazed
            dy(jpgon) = dy(jpgon) + gon_in - remgon - goc_grazed * redfield_nc &
                      + (xagg + xaggdoc2) * redfield_nc

            call iron_particle_dy(tr, self%ferat3, sfe_in, bfe_in, ufe_in, &
               remsfe, rembfe, remufe, xaggfe, torgel, torcru, poc_grazed, goc_grazed, hoc_grazed, &
               xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, dy(jpsfe), dy(jpbfe), dy(jpufe))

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

            ! Zoo-grazing loss applied to phyto state via state_dependency. Each
            ! phyto handles its own growth and respiration internally; the only
            ! source from the coordinator is the negative grazing flux.
            do i = 1, nphy
               phy_grazed = sum(graze(9 + i, :))
               dy_phy_c(i) = -phy_grazed
               fe_grazed   = phy_grazed * phy_fe(i)  / (phy(i) + rtrn)
               chl_grazed  = phy_grazed * phy_chl(i) / (phy(i) + rtrn)
               dy_phy_fe(i)  = -fe_grazed
               dy_phy_chl(i) = -chl_grazed
            end do

            ! Pteropod aragonite (still in this coordinator until Phase 2 extracts zoo)
            ! plus coccolithophore grazing-driven calcite dissolution. The cocco's
            ! growth-time prcaca and resp-time loscal are applied in the cocco
            ! phytoplankton instance.
            proara       = self%rn_pteara * mgezoo(2) * grazoc(2)
            losara       = self%rn_pteara * (reszoo_c(2) + sum(graze(6, 3:nzoo)))
            loscal_graze = self%rn_coccal * sum(graze(12, :))

            caco3_prod = proara
            caco3_diss = self%rn_discal * loscal_graze + self%rn_disara * losara
            dy(jpcal) = dy(jpcal) + (1.0_rk - self%rn_discal) * loscal_graze
            dy(jpara) = dy(jpara) + (1.0_rk - self%rn_disara) * losara
            dy(jpdic) = dy(jpdic) + organic_respiration - caco3_prod + caco3_diss
            dy(jptal) = dy(jptal) - alknut * organic_respiration &
               - 2.0_rk * caco3_prod + 2.0_rk * caco3_diss + denitr
            dy(jpoxy) = dy(jpoxy) - delo2
         end if

         ! Coordinator-side positivity guards (cap our own contribution; phyto
         ! drains are bounded by FABM minimum=0 on each phyto state variable).
         dy(jpdin) = max(dy(jpdin), -(tr(jpdin) - 1.0e-10_rk) / max(limiter_dt_days, rtrn))
         dy(jpoxy) = max(dy(jpoxy), -(tr(jpoxy) - 1.0e-10_rk) / max(limiter_dt_days, rtrn))
         dy(jppo4) = max(dy(jppo4), -(tr(jppo4) - 1.0e-10_rk * redfield_pc) / max(limiter_dt_days, rtrn))
         dy(jpsil) = max(dy(jpsil), -(tr(jpsil) - 1.0e-10_rk) / max(limiter_dt_days, rtrn))
         dy(jpfer) = max(dy(jpfer), -(tr(jpfer) - 1.0e-13_rk) / max(limiter_dt_days, rtrn))

         do i = 1, ntracer
            select case (i)
            case (jppoc, jpsfe, jpgoc, jpgon, jpbfe, jphoc, jpufe, jpcal, jpara, jpdsi)
               cycle
            case (jpdia:jpfix, jpdfe:jpffe, jpdch:jpfch, jpbsi)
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

         do i = 1, nphy
            _ADD_SOURCE_(self%id_phy_c(i),  dy_phy_c(i)   / rday)
            _ADD_SOURCE_(self%id_phy_fe(i), dy_phy_fe(i)  / rday)
            _ADD_SOURCE_(self%id_phy_ch(i), dy_phy_chl(i) / rday)
         end do
         _ADD_SOURCE_(self%id_dia_si, -bsi_graze_loss / rday)

         total_phyto = sum(phy)
         total_zoo   = sum(zoo)
         total_chl   = sum(phy_chl)
         ws_poc = self%rn_snkpoc / rday
         ws_goc = self%rn_snkgoc / rday
         ws_hoc = self%rn_snkhoc / rday
         poc_export = (tr(jppoc) * ws_poc + tr(jpgoc) * ws_goc + tr(jphoc) * ws_hoc) * 1000.0_rk

         _SET_DIAGNOSTIC_(self%id_total_phyto, total_phyto)
         _SET_DIAGNOSTIC_(self%id_total_zoo, total_zoo)
         _SET_DIAGNOSTIC_(self%id_total_chl, total_chl)
         _SET_DIAGNOSTIC_(self%id_denitr, denitr)
         _SET_DIAGNOSTIC_(self%id_poc_export, poc_export)
         _SET_DIAGNOSTIC_(self%id_diag_par, par)
         _SET_DIAGNOSTIC_(self%id_diag_temp, temp)
         _SET_DIAGNOSTIC_(self%id_fe3, pisces_fe3)
         _SET_DIAGNOSTIC_(self%id_fel1, pisces_fel1)
         _SET_DIAGNOSTIC_(self%id_scav, pisces_scav_d)
         _SET_DIAGNOSTIC_(self%id_coll, pisces_coll_d)
         _SET_DIAGNOSTIC_(self%id_precip, pisces_precip_d)

      _LOOP_END_
   end subroutine do

   subroutine limit_goc_grazing(dt_days, gon, graze)
      ! Cap zoo grazing on GOC so the Redfield-N demand on GON stays within
      ! the available inventory. Identical to the pre-Phase-1b limiter.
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

   subroutine limit_phyto_grazing(dt_days, phy, graze)
      ! Soft cap on zoo grazing per phyto. After Phase 1b each phyto applies
      ! its own growth/respiration internally, so the cap is on grazing only:
      ! if the per-step graze would draw a phyto biomass below 1e-12 mol/L,
      ! scale graze on that PFT proportionally. Prevents FABM's minimum=0
      ! clamp (which is non-conservative) from being triggered by grazing
      ! alone; phyto growth is allowed to add back independently.
      real(rk), intent(in)    :: dt_days, phy(nphy)
      real(rk), intent(inout) :: graze(nfood, nzoo)

      integer :: i
      real(rk) :: loss, available, scale
      real(rk), parameter :: phy_floor = 1.0e-12_rk

      do i = 1, nphy
         loss = sum(graze(9 + i, :))
         if (loss <= 0.0_rk) cycle
         available = max(phy(i) - phy_floor, 0.0_rk)
         if (loss * dt_days > available) then
            scale = max(0.0_rk, min(1.0_rk, available / (loss * dt_days + rtrn)))
            graze(9 + i, :) = graze(9 + i, :) * scale
         end if
      end do
   end subroutine limit_phyto_grazing

   subroutine limit_bacteria_losses(dt_days, bac, bac_growth, resbac, graze)
      ! Cap bacterial respiration + zoo grazing on bac against bac inventory
      ! and bac_growth supply. Pre-Phase-1b version also capped per-phyto
      ! resp/graze (that logic now lives inside each uea/phytoplankton
      ! instance and a soft graze cap in limit_phyto_grazing).
      real(rk), intent(in)    :: dt_days, bac, bac_growth
      real(rk), intent(inout) :: resbac
      real(rk), intent(inout) :: graze(nfood, nzoo)

      real(rk) :: loss, available, scale

      loss = resbac + sum(graze(4, :))
      available = bac + bac_growth * dt_days - 1.0e-10_rk
      if (loss * dt_days > available) then
         scale = max(0.0_rk, min(1.0_rk, available / (loss * dt_days + rtrn)))
         resbac = resbac * scale
         graze(4, :) = graze(4, :) * scale
      end if
   end subroutine limit_bacteria_losses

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

      real(rk), parameter :: surface_flux_conv = 1.0e-3_rk

      real(rk) :: iron_dep_flux, fe_deposition_flux

      _SURFACE_LOOP_BEGIN_
         fe_deposition_flux = self%iron_source / rday
         if (_AVAILABLE_HORIZONTAL_(self%id_iron_deposition)) then
            _GET_SURFACE_(self%id_iron_deposition, iron_dep_flux)
            fe_deposition_flux = fe_deposition_flux + max(iron_dep_flux, 0.0_rk)
         end if
         _ADD_SURFACE_FLUX_(self%id(jpfer), fe_deposition_flux * surface_flux_conv)
      _SURFACE_LOOP_END_
   end subroutine do_surface

   real(rk) function initial_value(self, index)
      class (type_uea_planktom), intent(in) :: self
      integer, intent(in) :: index

      select case (index)
      case (jpbac)
         initial_value = 0.5e-6_rk
      ! Dissolved inorganic state initial values set by uea/tracer instances.
      ! POM particle initial values set by uea_pom.
      ! Phytoplankton state initial values set by uea/phytoplankton instances.
      case (jppro:jpcru)
         initial_value = 0.05e-6_rk
      case default
         initial_value = 0.0_rk
      end select
   end function initial_value

   elemental real(rk) function vertical_velocity(index)
      integer, intent(in) :: index

      ! Coordinator-owned tracers (bac + zoo) are non-sinking. Phyto (now owned
      ! by uea/phytoplankton) and sinking particles (owned by uea_pom) define
      ! their own vertical movement on their respective instances.
      vertical_velocity = 0.0_rk
   end function vertical_velocity

   subroutine register_aggregate_contributions(self)
      class (type_uea_planktom), intent(inout) :: self

      integer :: i

      ! Dic, doc, din, po4, sil, fer contribute via uea/tracer instances.
      ! Phyto C/N/P/Fe/Chl/Si contribute via uea/phytoplankton instances.
      ! POM particles (poc, goc, hoc, sfe, bfe, ufe, gon, dsi, cal, ara)
      ! contribute via uea_pom. Only the coordinator-owned bac + 5 zoo
      ! states still need to register here.
      !
      ! Pteropod carries implicit CaCO3 (aragonite) on its biomass at fixed
      ! ratio rn_pteara: proara pulls C from DIC at grazing time and losara
      ! releases it to ARA + DIC at mortality/grazing. Between those events
      ! the carbonate C rides on the pte biomass, so total_carbon scale is
      ! 1 + rn_pteara for pte (matches pre-Phase-1b behaviour).
      !
      ! Bac and zoo carry iron implicitly at fixed ratio ferat3 but the
      ! pre-Phase-1b aggregate (and so the conservation baseline) did not
      ! include this implicit Fe in total_iron. We preserve that convention
      ! here so the 30-d closed-cell conservation report stays comparable.

      do i = jpbac, jpcru
         if (i == jppte) then
            call add_c(self, i, 1.0_rk + self%rn_pteara)
         else
            call add_c(self, i, 1.0_rk)
         end if
         call add_n(self, i, redfield_nc)
         call add_p(self, i, redfield_pc)
      end do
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

   ! Reads every PlankTOM parameter from fabm.yaml that the coordinator still
   ! owns after Phase 1b (zoo + bac-context tgf indices + global carbonate +
   ! particle sinking + denitrification + DSi remineralisation).
   subroutine load_parameters(self)
      class (type_uea_planktom), intent(inout) :: self

      character(len=3), parameter :: zoo_codes(nzoo) = [character(len=3) :: &
         'pro', 'pte', 'mes', 'gel', 'cru']
      character(len=3), parameter :: pft_codes(npft) = [character(len=3) :: &
         'bac', 'pro', 'pte', 'mes', 'gel', 'cru', 'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
      character(len=3), parameter :: food_codes(nfood) = [character(len=3) :: &
         'poc', 'goc', 'hoc', 'bac', 'pro', 'pte', 'mes', 'gel', 'cru', &
         'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
      integer,  parameter :: def_sizzoo(nzoo) = [0, 1, 1, 2, 2]
      real(rk), parameter :: def_ggezoo(nzoo) = [0.35_rk, 0.20_rk, 0.25_rk, 0.35_rk, 0.30_rk]
      real(rk), parameter :: def_sigzoo(nzoo) = [0.66_rk, 0.68_rk, 0.68_rk, 0.70_rk, 0.70_rk]
      real(rk), parameter :: def_unazoo(nzoo) = [0.20_rk, 0.30_rk, 0.30_rk, 0.30_rk, 0.30_rk]
      real(rk), parameter :: def_grazoo(nzoo) = [3.86_rk, 1.20_rk, 2.84_rk, 1.20_rk, 0.53_rk]
      real(rk), parameter :: def_grkzoo(nzoo) = [8.9e-6_rk, 10.0e-6_rk, 18.0e-6_rk, 16.5e-6_rk, 20.0e-6_rk]
      real(rk), parameter :: def_reszoo(nzoo) = [0.008_rk, 0.015_rk, 0.008_rk, 0.0293_rk, 0.0121_rk]
      real(rk), parameter :: def_retzoo(nzoo) = [1.0897_rk, 1.0748_rk, 1.0887_rk, 1.0654_rk, 1.0942_rk]
      real(rk), parameter :: def_bmspft(nfood) = [1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
                                                  1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, &
                                                  1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk, 1.0_rk]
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

      call self%get_parameter(self%rn_denno3, 'rn_denno3', 'mol O2 L-1', &
         'oxygen dependence of denitrification (set the same on each uea/phytoplankton instance)', &
         default=10.0e-6_rk, minimum=0.0_rk)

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

      ! rn_mutpft/rn_mudpft entries 2..6 are the zoo growth temperature window
      ! used by zooplankton_grazing. Bac (1) and phyto (7..12) entries are
      ! unused by this coordinator after Phase 1b (bac uses its own
      ! rn_mutbac/rn_mudbac inside uea/bacteria_planktom; phyto uses
      ! per-instance rn_mutpft/rn_mudpft).
      do i = 1, npft
         call self%get_parameter(self%rn_mutpft(i), 'rn_mutpft_' // trim(pft_codes(i)), 'degree_Celsius', &
            'optimum growth temperature for ' // trim(pft_codes(i)) // &
            ' (phyto/bac entries are unused after Phase 1b; their submodels carry their own)', &
            default=def_mutpft(i))
         call self%get_parameter(self%rn_mudpft(i), 'rn_mudpft_' // trim(pft_codes(i)), 'degree_Celsius', &
            'temperature growth window width for ' // trim(pft_codes(i)), &
            default=def_mudpft(i), minimum=0.0_rk)
      end do

      call self%get_parameter(self%rn_remdsi, 'rn_remdsi', 'd-1', &
         'reference biogenic silica dissolution rate', default=0.03_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_retdsi, 'rn_retdsi', 'K', &
         'biogenic silica dissolution temperature exponent', default=-11200.0_rk)
      call self%get_parameter(self%rn_readsi, 'rn_readsi', '', &
         'biogenic silica dissolution rate floor', default=0.1_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_snkpoc, 'rn_snkpoc', 'm d-1', &
         'small-particle sinking speed (used here only for the poc_export diagnostic; ' // &
         'the actual sinking is done by the uea/pom pom_small instance)', default=10.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkgoc, 'rn_snkgoc', 'm d-1', &
         'large-particle sinking speed (used here only for the poc_export diagnostic; ' // &
         'the actual sinking is done by the uea/pom pom_large instance)', default=50.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkhoc, 'rn_snkhoc', 'm d-1', &
         'huge-particle sinking speed (used here only for the poc_export diagnostic)', &
         default=150.0_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_coccal, 'rn_coccal', 'mol CaCO3 mol C-1', &
         'calcification to photosynthesis ratio for coccolithophores ' // &
         '(must match the value on the cocco uea/phytoplankton instance; this ' // &
         'coordinator uses it for the grazing-driven cocco CaCO3 loss path)', &
         default=0.6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_discal, 'rn_discal', '', &
         'fraction of calcite dissolved during coccolithophore losses (must match the cocco instance)', &
         default=0.75_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_pteara, 'rn_pteara', 'mol CaCO3 mol C-1', &
         'aragonite production to pteropod organic carbon ratio', default=0.52_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_disara, 'rn_disara', '', &
         'fraction of aragonite dissolved during pteropod losses', &
         default=0.75_rk, minimum=0.0_rk, maximum=1.0_rk)
   end subroutine load_parameters

   subroutine rescale_preferences(self)
      class (type_uea_planktom), intent(inout) :: self

      call rescale_prfzoo(self)
   end subroutine rescale_preferences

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

end module uea_planktom
