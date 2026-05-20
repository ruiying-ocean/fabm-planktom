#include "fabm_driver.h"

module uea_planktom

   use fabm_types
   use uea_shared, only: rday, rtrn, deg_kelvin, redfield_nc, redfield_pc, rato2c, alknut, &
                         total_zoo_fe_regen

   implicit none

   private

   ! Post-Phase-2 coordinator. Owns bacteria state only. All zoo (Phase 2),
   ! phyto (Phase 1b), inorganic (Phase 1a), and POM (Phase 0) state is now
   ! owned by their respective pluggable submodels. The coordinator integrates:
   !   * bacterial rate channels (12 rates published by uea/bacteria_planktom)
   !     into bac state + dissolved + POM particle sources
   !   * iron-chemistry rate channels (published by uea/iron_planktom or
   !     uea/iron_pisces) into fer + sfe/bfe/ufe sources, applying the
   !     coordinator-side fer-availability limiter (caps ubafer + xscave +
   !     fer_extra_loss against fer)
   !   * aggregation rate channels into doc / poc / goc / sfe / bfe / gon
   !   * DSi → Sil remineralisation (PISCES-v2 bgcsnk.F90:218-228)
   !   * bac respiration denitrification split (zoo/phyto applied per-instance)
   !   * positivity guards on the dissolved inorganic pools and bac
   ! Plus a few diagnostic aggregations (total_phyto, total_zoo, poc_export).

   type, extends(type_base_model), public :: type_uea_planktom
      ! Own state: just bac.
      type (type_state_variable_id) :: id_bac

      ! Read inorganic state (uea/tracer instances).
      type (type_state_variable_id) :: id_tal, id_oxy, id_dic, id_din, id_sil, id_po4, id_fer, id_doc

      ! Read POM particle state and apply non-graze sources (bacterial release,
      ! aggregation, iron scavenging, DSi remin). Grazing-driven sources are
      ! applied per-zoo (uea/zooplankton) now.
      type (type_state_variable_id) :: id_poc, id_sfe
      type (type_state_variable_id) :: id_goc, id_gon, id_bfe
      type (type_state_variable_id) :: id_hoc, id_ufe
      type (type_state_variable_id) :: id_dsi

      ! Read phyto C/Chl for diagnostics (total_phyto, total_chl).
      type (type_state_variable_id) :: id_phy_c(6), id_phy_ch(6)
      ! Read zoo C for diagnostics (total_zoo).
      type (type_state_variable_id) :: id_zoo_c(5)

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
      type (type_dependency_id) :: id_zoo_fe_regen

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
      real(rk) :: rn_denno3
      real(rk) :: rn_remdsi, rn_retdsi, rn_readsi
      real(rk) :: rn_snkpoc, rn_snkgoc, rn_snkhoc
   contains
      procedure :: initialize
      procedure :: do
      procedure :: do_surface
   end type

   character(len=3), parameter :: phy_codes(6) = [character(len=3) :: &
      'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
   character(len=3), parameter :: zoo_codes(5) = [character(len=3) :: &
      'pro', 'pte', 'mes', 'gel', 'cru']

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom), intent(inout), target :: self
      integer,                 intent(in)              :: configunit

      integer :: i

      call self%register_implemented_routines((/source_do, source_do_surface/))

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

      call self%get_parameter(self%ferat3, 'ferat3', 'mol Fe mol C-1', &
         'iron-to-carbon ratio carried implicitly on bacterial biomass ' // &
         '(must match the uea/zooplankton and uea/bacteria_planktom instances)', &
         default=2.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_denno3, 'rn_denno3', 'mol O2 L-1', &
         'oxygen dependence of denitrification (must match uea/zooplankton + uea/phytoplankton instances)', &
         default=10.0e-6_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_remdsi, 'rn_remdsi', 'd-1', &
         'reference biogenic silica dissolution rate', default=0.03_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_retdsi, 'rn_retdsi', 'K', &
         'biogenic silica dissolution temperature exponent', default=-11200.0_rk)
      call self%get_parameter(self%rn_readsi, 'rn_readsi', '', &
         'biogenic silica dissolution rate floor', default=0.1_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_snkpoc, 'rn_snkpoc', 'm d-1', &
         'small-particle sinking speed (used here only for the poc_export diagnostic; ' // &
         'the actual sinking is done by uea/pom pom_small)', default=10.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkgoc, 'rn_snkgoc', 'm d-1', &
         'large-particle sinking speed (used here only for the poc_export diagnostic)', &
         default=50.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkhoc, 'rn_snkhoc', 'm d-1', &
         'huge-particle sinking speed (used here only for the poc_export diagnostic)', &
         default=150.0_rk, minimum=0.0_rk)

      ! Own state: bac only. Aggregate (Redfield C/N/P at 1 + ferat3 Fe NOT
      ! registered — preserves Phase 1b convention for the conservation baseline).
      call self%register_state_variable(self%id_bac, 'bac', 'mol C L-1', 'bacteria carbon', &
         initial_value=0.5e-6_rk, minimum=0.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_carbon,     self%id_bac, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen,   self%id_bac, scale_factor=redfield_nc * 1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_bac, scale_factor=redfield_pc * 1.0e6_rk)
      ! Implicit Fe carried at ferat3 on bac (PISCES convention). Closes the
      ! total_iron budget through bacterial ubafer/rbafer/bac_growth/resbac
      ! transfers between fer and bac. Phase 1a/1b deliberately omitted this
      ! to preserve baseline comparability; Phase 2 restores it.
      call self%add_to_aggregate_variable(standard_variables%total_iron,       self%id_bac, scale_factor=self%ferat3 * 1.0e9_rk)

      ! Inorganic state dependencies (uea/tracer instances).
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity')
      call self%register_state_dependency(self%id_oxy, 'oxy', 'mol O2 L-1', 'oxygen')
      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1',  'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_din, 'din', 'mol N L-1',  'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'silicate')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1',  'phosphate')
      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1',  'dissolved organic carbon')

      ! POM particle state dependencies (uea/pom instances).
      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_sfe, 'sfe', 'mol Fe L-1', 'iron in small particulate organic matter')
      call self%register_state_dependency(self%id_goc, 'goc', 'mol C L-1',  'large particulate organic carbon')
      call self%register_state_dependency(self%id_gon, 'gon', 'mol N L-1',  'nitrogen in large particulate organic matter')
      call self%register_state_dependency(self%id_bfe, 'bfe', 'mol Fe L-1', 'iron in large particulate organic matter')
      call self%register_state_dependency(self%id_hoc, 'hoc', 'mol C L-1',  'huge particulate organic carbon')
      call self%register_state_dependency(self%id_ufe, 'ufe', 'mol Fe L-1', 'iron in huge particulate organic matter')
      call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'detrital silicate')

      ! Phyto + zoo diagnostics-only state dependencies (no source/sink applied;
      ! each instance handles its own state).
      do i = 1, 6
         call self%register_state_dependency(self%id_phy_c(i), trim(phy_codes(i)) // '_c', &
            'mol C L-1', trim(phy_codes(i)) // ' carbon')
         call self%register_state_dependency(self%id_phy_ch(i), trim(phy_codes(i)) // '_ch', &
            'g Chl L-1', trim(phy_codes(i)) // ' chlorophyll')
      end do
      do i = 1, 5
         call self%register_state_dependency(self%id_zoo_c(i), trim(zoo_codes(i)) // '_c', &
            'mol C L-1', trim(zoo_codes(i)) // ' carbon')
      end do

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

      ! Iron chemistry diagnostics from a coupled iron submodel.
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
      ! Aggregated zoo Fe regen (sum of grafer + reszoo*ferat3 across all
      ! uea/zooplankton instances). Used by the iron-availability limiter so
      ! the bac (ubafer) + iron-chemistry drains see the full Fe supply.
      call self%register_dependency(self%id_zoo_fe_regen, total_zoo_fe_regen)

      call self%register_diagnostic_variable(self%id_fe3, 'Fe3', 'mol Fe L-1', 'free inorganic iron (Fe'')')
      call self%register_diagnostic_variable(self%id_fel1, 'FeL1', 'mol Fe L-1', 'ligand-complexed iron')
      call self%register_diagnostic_variable(self%id_scav, 'iron_scav', 'mol Fe L-1 d-1', 'iron scavenging rate')
      call self%register_diagnostic_variable(self%id_coll, 'iron_coll', 'mol Fe L-1 d-1', 'colloidal pumping rate')
      call self%register_diagnostic_variable(self%id_precip, 'iron_precip', 'mol Fe L-1 d-1', 'Fe3+ precipitation rate')

      call self%register_diagnostic_variable(self%id_total_phyto, 'total_phyto', 'mol C L-1', 'total phytoplankton carbon')
      call self%register_diagnostic_variable(self%id_total_zoo, 'total_zoo', 'mol C L-1', 'total zooplankton carbon')
      call self%register_diagnostic_variable(self%id_total_chl, 'total_chl', 'g Chl L-1', 'total chlorophyll')
      call self%register_diagnostic_variable(self%id_denitr, 'denitr', 'mol N L-1 d-1', &
         'denitrification rate (bac respiration only; phyto/zoo applied per-instance)')
      call self%register_diagnostic_variable(self%id_poc_export, 'poc_export', 'mol C m-2 s-1', &
         'downward POC + GOC + HOC sinking flux')
      call self%register_diagnostic_variable(self%id_diag_par, 'par', 'W m-2', 'photosynthetically active radiation')
      call self%register_diagnostic_variable(self%id_diag_temp, 'temp', 'degree_Celsius', 'temperature')
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer :: i
      real(rk) :: bac
      real(rk) :: tal, oxy, dic, din, sil, po4, fer, doc
      real(rk) :: poc, sfe, goc, gon, bfe, hoc, ufe, dsi
      real(rk) :: phy_c(6), phy_ch(6), zoo_c(5)
      real(rk) :: temp, par, sal
      real(rk) :: remdoc, rempoc, remgoc, remhoc, remsfe, rembfe, remufe, remgon
      real(rk) :: bactge, resbac, ubafer, rbafer, bac_growth
      real(rk) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk) :: fer_extra_loss, fer_photolysis_gain, dy_sfe_coll, dy_bfe_coll, dy_ufe_coll
      real(rk) :: pisces_fe3, pisces_fel1, pisces_scav_d, pisces_coll_d, pisces_precip_d
      real(rk) :: xagg, xaggfe, xaggdoc, xaggdoc2
      real(rk) :: consum_total_bac, organic_respiration_bac, consump_bac
      real(rk) :: nitrfac, aerobic_frac, denitr_rate, denitr_bac
      real(rk) :: din_regen_bac, po4_regen_bac, fe_regen_bac, delo2_bac, zoo_fe_regen
      real(rk) :: zsi_eq, zsi_sat, dsi_remin_rate, si_remin
      real(rk) :: max_dt, limiter_dt_days
      real(rk) :: nutrient_demand, nutrient_available, limiter_scale
      real(rk) :: dy_bac, dy_din, dy_oxy, dy_po4, dy_sil, dy_fer, dy_dic, dy_tal, dy_doc, dy_dsi
      real(rk) :: dy_poc, dy_goc, dy_hoc, dy_gon, dy_sfe, dy_bfe, dy_ufe
      real(rk) :: poc_export, ws_poc, ws_goc, ws_hoc
      real(rk) :: total_phyto, total_zoo, total_chl

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, rtrn)
      else
         max_dt = max(self%default_maximum_time_step, rtrn)
      end if

      _LOOP_BEGIN_
         _GET_(self%id_bac, bac)
         bac = max(bac, 0.0_rk)

         _GET_(self%id_tal, tal); tal = max(tal, 0.0_rk)
         _GET_(self%id_oxy, oxy); oxy = max(oxy, 0.0_rk)
         _GET_(self%id_dic, dic); dic = max(dic, 0.0_rk)
         _GET_(self%id_din, din); din = max(din, 0.0_rk)
         _GET_(self%id_sil, sil); sil = max(sil, 0.0_rk)
         _GET_(self%id_po4, po4); po4 = max(po4, 0.0_rk)
         _GET_(self%id_fer, fer); fer = max(fer, 0.0_rk)
         _GET_(self%id_doc, doc); doc = max(doc, 0.0_rk)

         _GET_(self%id_poc, poc); poc = max(poc, 0.0_rk)
         _GET_(self%id_sfe, sfe); sfe = max(sfe, 0.0_rk)
         _GET_(self%id_goc, goc); goc = max(goc, 0.0_rk)
         _GET_(self%id_gon, gon); gon = max(gon, 0.0_rk)
         _GET_(self%id_bfe, bfe); bfe = max(bfe, 0.0_rk)
         _GET_(self%id_hoc, hoc); hoc = max(hoc, 0.0_rk)
         _GET_(self%id_ufe, ufe); ufe = max(ufe, 0.0_rk)
         _GET_(self%id_dsi, dsi); dsi = max(dsi, 0.0_rk)

         do i = 1, 6
            _GET_(self%id_phy_c(i),  phy_c(i));  phy_c(i)  = max(phy_c(i),  0.0_rk)
            _GET_(self%id_phy_ch(i), phy_ch(i)); phy_ch(i) = max(phy_ch(i), 0.0_rk)
         end do
         do i = 1, 5
            _GET_(self%id_zoo_c(i), zoo_c(i)); zoo_c(i) = max(zoo_c(i), 0.0_rk)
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
         sal = max(sal, 0.0_rk)

         dy_bac = 0.0_rk
         dy_din = 0.0_rk; dy_oxy = 0.0_rk; dy_po4 = 0.0_rk; dy_sil = 0.0_rk
         dy_fer = 0.0_rk; dy_dic = 0.0_rk; dy_tal = 0.0_rk; dy_doc = 0.0_rk
         dy_dsi = 0.0_rk
         dy_poc = 0.0_rk; dy_goc = 0.0_rk; dy_hoc = 0.0_rk; dy_gon = 0.0_rk
         dy_sfe = 0.0_rk; dy_bfe = 0.0_rk; dy_ufe = 0.0_rk
         denitr_bac = 0.0_rk
         limiter_dt_days = max(max_dt / rday, rtrn)

         if (self%active_biology) then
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

            ! Bac respiration cap: keep resbac from draining bac below the
            ! 1e-10 mol/L floor in one step. Zoo grazing on bac is per-zoo
            ! and is bounded by FABM minimum=0 on bac.
            call limit_bacteria_respiration(limiter_dt_days, bac, bac_growth, resbac)

            ! Bac dissolved-pool regen (organic_respiration without zoo or phyto).
            consum_total_bac        = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
            organic_respiration_bac = consum_total_bac
            consump_bac             = organic_respiration_bac - remgoc + remgon / redfield_nc

            ! Denitrification split (matches uea/zooplankton + uea/phytoplankton).
            nitrfac = max(-0.5_rk, (self%rn_denno3 - oxy) / (2.0_rk * self%rn_denno3 + oxy))
            nitrfac = (sin(nitrfac * 3.141592653589793_rk) + 1.0_rk) / 2.0_rk
            aerobic_frac = 1.0_rk - nitrfac
            denitr_rate  = 0.8_rk * rato2c * nitrfac
            denitr_bac   = denitr_rate * organic_respiration_bac
            delo2_bac    = rato2c * aerobic_frac * organic_respiration_bac

            din_regen_bac = consump_bac * redfield_nc
            po4_regen_bac = organic_respiration_bac * redfield_pc

            ! Iron chemistry rates.
            _GET_(self%id_agg_xagg,     xagg)
            _GET_(self%id_agg_xaggfe,   xaggfe)
            _GET_(self%id_agg_xaggdoc,  xaggdoc)
            _GET_(self%id_agg_xaggdoc2, xaggdoc2)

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

            ! Coordinator iron limiter: cap bac (ubafer) + iron-chemistry
            ! (xscave + fer_extra_loss) drains against fer supply. Includes
            ! aggregated zoo Fe regen so the limiter doesn't over-scale.
            _GET_(self%id_zoo_fe_regen, zoo_fe_regen)
            fe_regen_bac        = rbafer
            nutrient_demand     = ubafer + xscave + fer_extra_loss
            nutrient_available  = max(0.0_rk, (fer - 1.0e-13_rk) / max(limiter_dt_days, rtrn) &
                                              + fe_regen_bac + fer_photolysis_gain + zoo_fe_regen)
            if (nutrient_demand > nutrient_available) then
               limiter_scale  = max(0.0_rk, min(1.0_rk, nutrient_available / (nutrient_demand + rtrn)))
               xscave         = xscave         * limiter_scale
               xscave_to_sfe  = xscave_to_sfe  * limiter_scale
               xscave_to_bfe  = xscave_to_bfe  * limiter_scale
               xscave_to_ufe  = xscave_to_ufe  * limiter_scale
               fer_extra_loss = fer_extra_loss * limiter_scale
               ubafer         = ubafer         * limiter_scale
            end if

            ! DSi remineralisation (PISCES-v2 bgcsnk.F90:218-228).
            zsi_eq = 10.0_rk ** (6.44_rk - 968.0_rk / (temp + deg_kelvin))
            zsi_sat = max(0.0_rk, (zsi_eq - sil * 1.0e6_rk) / zsi_eq)
            dsi_remin_rate = self%rn_remdsi * ( &
               0.225_rk * (1.0_rk + temp / 15.0_rk) * zsi_sat &
               + 0.775_rk * ((1.0_rk + temp / 400.0_rk) ** 4 * zsi_sat) ** 9)
            si_remin = dsi_remin_rate * dsi

            ! Assemble coordinator dy contributions.
            dy_bac = bac_growth - resbac
            dy_din = din_regen_bac - denitr_bac
            dy_po4 = po4_regen_bac
            dy_oxy = -delo2_bac
            dy_fer = fe_regen_bac + fer_photolysis_gain - ubafer - xscave - fer_extra_loss
            dy_dic = organic_respiration_bac
            dy_tal = -alknut * organic_respiration_bac + denitr_bac
            dy_doc = -remdoc - xaggdoc - xaggdoc2 + resbac / 3.0_rk

            dy_poc = -rempoc - xagg + xaggdoc + resbac / 3.0_rk
            dy_goc = -remgoc + xagg + xaggdoc2
            dy_hoc = -remhoc
            dy_gon = -remgon + (xagg + xaggdoc2) * redfield_nc

            dy_sfe = -remsfe - xaggfe + xscave_to_sfe + dy_sfe_coll
            dy_bfe = -rembfe + xaggfe + xscave_to_bfe + dy_bfe_coll
            dy_ufe = -remufe + xscave_to_ufe + dy_ufe_coll

            dy_sil = si_remin
            dy_dsi = -si_remin
         end if

         ! Coordinator-side positivity guards on dissolved inorganic pools.
         dy_din = max(dy_din, -(din - 1.0e-10_rk)              / max(limiter_dt_days, rtrn))
         dy_oxy = max(dy_oxy, -(oxy - 1.0e-10_rk)              / max(limiter_dt_days, rtrn))
         dy_po4 = max(dy_po4, -(po4 - 1.0e-10_rk * redfield_pc) / max(limiter_dt_days, rtrn))
         dy_sil = max(dy_sil, -(sil - 1.0e-10_rk)              / max(limiter_dt_days, rtrn))
         dy_fer = max(dy_fer, -(fer - 1.0e-13_rk)              / max(limiter_dt_days, rtrn))

         _ADD_SOURCE_(self%id_bac, dy_bac / rday)
         _ADD_SOURCE_(self%id_din, dy_din / rday)
         _ADD_SOURCE_(self%id_oxy, dy_oxy / rday)
         _ADD_SOURCE_(self%id_po4, dy_po4 / rday)
         _ADD_SOURCE_(self%id_sil, dy_sil / rday)
         _ADD_SOURCE_(self%id_fer, dy_fer / rday)
         _ADD_SOURCE_(self%id_dic, dy_dic / rday)
         _ADD_SOURCE_(self%id_tal, dy_tal / rday)
         _ADD_SOURCE_(self%id_doc, dy_doc / rday)
         _ADD_SOURCE_(self%id_poc, dy_poc / rday)
         _ADD_SOURCE_(self%id_goc, dy_goc / rday)
         _ADD_SOURCE_(self%id_hoc, dy_hoc / rday)
         _ADD_SOURCE_(self%id_gon, dy_gon / rday)
         _ADD_SOURCE_(self%id_sfe, dy_sfe / rday)
         _ADD_SOURCE_(self%id_bfe, dy_bfe / rday)
         _ADD_SOURCE_(self%id_ufe, dy_ufe / rday)
         _ADD_SOURCE_(self%id_dsi, dy_dsi / rday)

         total_phyto = sum(phy_c)
         total_zoo   = sum(zoo_c)
         total_chl   = sum(phy_ch)
         ws_poc = self%rn_snkpoc / rday
         ws_goc = self%rn_snkgoc / rday
         ws_hoc = self%rn_snkhoc / rday
         poc_export = (poc * ws_poc + goc * ws_goc + hoc * ws_hoc) * 1000.0_rk

         _SET_DIAGNOSTIC_(self%id_total_phyto, total_phyto)
         _SET_DIAGNOSTIC_(self%id_total_zoo,   total_zoo)
         _SET_DIAGNOSTIC_(self%id_total_chl,   total_chl)
         _SET_DIAGNOSTIC_(self%id_denitr,      denitr_bac)
         _SET_DIAGNOSTIC_(self%id_poc_export,  poc_export)
         _SET_DIAGNOSTIC_(self%id_diag_par,    par)
         _SET_DIAGNOSTIC_(self%id_diag_temp,   temp)
         _SET_DIAGNOSTIC_(self%id_fe3,         pisces_fe3)
         _SET_DIAGNOSTIC_(self%id_fel1,        pisces_fel1)
         _SET_DIAGNOSTIC_(self%id_scav,        pisces_scav_d)
         _SET_DIAGNOSTIC_(self%id_coll,        pisces_coll_d)
         _SET_DIAGNOSTIC_(self%id_precip,      pisces_precip_d)
      _LOOP_END_
   end subroutine do

   subroutine limit_bacteria_respiration(dt_days, bac, bac_growth, resbac)
      ! Cap bacterial respiration against bac inventory and bac_growth supply.
      ! Zoo grazing on bac is now applied per-zoo via state_dependency and is
      ! bounded by FABM minimum=0 on bac.
      real(rk), intent(in)    :: dt_days, bac, bac_growth
      real(rk), intent(inout) :: resbac

      real(rk) :: available, scale

      available = bac + bac_growth * dt_days - 1.0e-10_rk
      if (resbac * dt_days > available) then
         scale = max(0.0_rk, min(1.0_rk, available / (resbac * dt_days + rtrn)))
         resbac = resbac * scale
      end if
   end subroutine limit_bacteria_respiration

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
         _ADD_SURFACE_FLUX_(self%id_fer, fe_deposition_flux * surface_flux_conv)
      _SURFACE_LOOP_END_
   end subroutine do_surface

end module uea_planktom
