#include "fabm_driver.h"

! PlankTOM bacterial remineralisation as a self-contained FABM submodel.
! Owns bacterial carbon and applies the associated carbon, nutrient,
! oxygen, alkalinity, and particulate-matter transfers. The raw dissolved
! Fe uptake/release diagnostics remain public because the selected iron
! backend applies the joint Fe-availability limiter.

module uea_bacteria_planktom

   use fabm_types
   use uea_shared,   only: rday, rtrn, redfield_nc, redfield_pc, rato2c, alknut, &
                           total_po4_nonproduction_tendency, total_din_nonproduction_tendency
   use uea_bacteria, only: bacterial_remineralisation

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_bacteria_planktom
      type (type_state_variable_id) :: id_bac
      type (type_state_variable_id) :: id_doc, id_poc, id_goc, id_hoc
      type (type_state_variable_id) :: id_sfe, id_bfe, id_ufe, id_gon
      type (type_state_variable_id) :: id_fer, id_oxy
      type (type_state_variable_id) :: id_din, id_po4, id_dic, id_tal

      type (type_dependency_id) :: id_temp

      type (type_diagnostic_variable_id) :: id_remdoc, id_rempoc, id_remgoc, id_remhoc, id_remgon
      type (type_diagnostic_variable_id) :: id_remsfe, id_rembfe, id_remufe
      type (type_diagnostic_variable_id) :: id_bactge, id_resbac, id_ubafer, id_rbafer
      type (type_diagnostic_variable_id) :: id_bac_growth
      type (type_diagnostic_variable_id) :: id_denitr
      type (type_diagnostic_variable_id) :: id_ferat3
      type (type_diagnostic_variable_id) :: id_po4_nonproduction, id_din_nonproduction

      real(rk) :: rn_mutbac, rn_mudbac
      logical  :: eppley_t_scale
      real(rk) :: eppley_bp
      real(rk) :: rn_grabac, rn_rembac, rn_kmobac
      real(rk) :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon
      real(rk) :: rn_ggebac, rn_ggtbac, rn_kmfbac
      real(rk) :: rn_resbac, rn_retbac
      real(rk) :: rn_q10rembac, rn_trefbac, rn_rematt
      real(rk) :: rn_bmsdet_doc, rn_bmsdet_poc, rn_bmsdet_goc, rn_bmsdet_hoc
      real(rk) :: ferat3, rn_denno3
      real(rk) :: default_temperature
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_bacteria_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      real(rk) :: totbio, biowprf

      call self%register_implemented_routines((/source_do/))

      call self%register_state_variable(self%id_bac, 'bac', 'mol C L-1', 'bacteria carbon', &
         initial_value=0.5e-6_rk, minimum=0.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_carbon,     self%id_bac, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen,   self%id_bac, &
         scale_factor=redfield_nc * 1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_bac, &
         scale_factor=redfield_pc * 1.0e6_rk)

      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_goc, 'goc', 'mol C L-1',  'large particulate organic carbon')
      call self%register_state_dependency(self%id_hoc, 'hoc', 'mol C L-1',  'huge particulate organic carbon')
      call self%register_state_dependency(self%id_sfe, 'sfe', 'mol Fe L-1', 'iron in small particulate organic matter')
      call self%register_state_dependency(self%id_bfe, 'bfe', 'mol Fe L-1', 'iron in large particulate organic matter')
      call self%register_state_dependency(self%id_ufe, 'ufe', 'mol Fe L-1', 'iron in huge particulate organic matter')
      call self%register_state_dependency(self%id_gon, 'gon', 'mol N L-1',  'nitrogen in large particulate organic matter')
      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_oxy, 'oxy', 'mol O2 L-1', 'dissolved oxygen')
      call self%register_state_dependency(self%id_din, 'din', 'mol N L-1',  'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1',  'phosphate')
      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1',  'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_doc, 'doc/c')
      call self%request_coupling(self%id_poc, 'pom_small/c')
      call self%request_coupling(self%id_goc, 'pom_large/c')
      call self%request_coupling(self%id_hoc, 'pom_huge/c')
      call self%request_coupling(self%id_sfe, 'pom_small/fe')
      call self%request_coupling(self%id_bfe, 'pom_large/fe')
      call self%request_coupling(self%id_ufe, 'pom_huge/fe')
      call self%request_coupling(self%id_gon, 'pom_large/n')
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_oxy, 'oxy/oxy')
      call self%request_coupling(self%id_din, 'din/n')
      call self%request_coupling(self%id_po4, 'po4/p')
      call self%request_coupling(self%id_dic, 'dic/c')
      call self%request_coupling(self%id_tal, 'tal/tal')

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)

      call self%register_diagnostic_variable(self%id_remdoc, 'remdoc', 'mol C L-1 d-1', 'bacterial DOC uptake')
      call self%register_diagnostic_variable(self%id_rempoc, 'rempoc', 'mol C L-1 d-1', 'bacterial POC uptake')
      call self%register_diagnostic_variable(self%id_remgoc, 'remgoc', 'mol C L-1 d-1', 'bacterial GOC uptake')
      call self%register_diagnostic_variable(self%id_remhoc, 'remhoc', 'mol C L-1 d-1', 'bacterial HOC uptake')
      call self%register_diagnostic_variable(self%id_remgon, 'remgon', 'mol N L-1 d-1', 'bacterial GON uptake')
      call self%register_diagnostic_variable(self%id_remsfe, 'remsfe', 'mol Fe L-1 d-1', 'bacterial SFE release')
      call self%register_diagnostic_variable(self%id_rembfe, 'rembfe', 'mol Fe L-1 d-1', 'bacterial BFE release')
      call self%register_diagnostic_variable(self%id_remufe, 'remufe', 'mol Fe L-1 d-1', 'bacterial UFE release')
      call self%register_diagnostic_variable(self%id_bactge, 'bactge', '1', 'bacterial growth efficiency')
      call self%register_diagnostic_variable(self%id_resbac, 'resbac', 'mol C L-1 d-1', &
         'bacterial respiration (pre-limiter rate)')
      call self%register_diagnostic_variable(self%id_ubafer, 'ubafer', 'mol Fe L-1 d-1', &
         'bacterial Fe uptake from dissolved pool')
      call self%register_diagnostic_variable(self%id_rbafer, 'rbafer', 'mol Fe L-1 d-1', &
         'bacterial Fe respiration to dissolved pool')
      call self%register_diagnostic_variable(self%id_bac_growth, 'bac_growth', 'mol C L-1 d-1', &
         'bacterial carbon assimilation = bactge * sum(rem*)')
      call self%register_diagnostic_variable(self%id_denitr, 'denitr', 'mol N L-1 d-1', &
         'bacterial denitrification rate')
      call self%register_diagnostic_variable(self%id_ferat3, 'ferat3', 'mol Fe mol C-1', &
         'configured bacterial Fe:C ratio')
      call self%register_diagnostic_variable(self%id_po4_nonproduction, 'po4_nonproduction', &
         'mol P L-1 d-1', 'phosphate tendency excluding phytoplankton production uptake')
      call self%register_diagnostic_variable(self%id_din_nonproduction, 'din_nonproduction', &
         'mol N L-1 d-1', 'DIN tendency excluding phytoplankton production uptake')
      call self%add_to_aggregate_variable(total_po4_nonproduction_tendency, self%id_po4_nonproduction)
      call self%add_to_aggregate_variable(total_din_nonproduction_tendency, self%id_din_nonproduction)

      call self%get_parameter(self%rn_mutbac, 'rn_mutbac', 'degree_Celsius', &
         'optimum temperature for bacterial growth (Gaussian peak; also Eppley anchor where tgf=1)', &
         default=15.20_rk)
      call self%get_parameter(self%rn_mudbac, 'rn_mudbac', 'degree_Celsius', &
         'temperature window width for bacterial growth (Gaussian only)', default=30.5_rk)
      call self%get_parameter(self%eppley_t_scale, 'eppley_t_scale', '', &
         'use Eppley T-scaling tgf = bp^(T-rn_mutbac) instead of the PlankTOM Gaussian; with ' // &
         'rn_mutbac 0 and bp = Q10^0.1 it is NEMO PlankTOM6 nn_tgfunc 1 (rn_grabac is then mu0)', &
         default=.false.)
      call self%get_parameter(self%eppley_bp, 'eppley_bp', '', &
         'Eppley temperature-sensitivity base (1.066 ~ Q10 of 2)', default=1.066_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_grabac, 'rn_grabac', 'd-1', &
         'maximum bacterial grazing rate', default=4.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rembac, 'rn_rembac', 'mol C L-1', &
         'bacteria floor for the particulate remineralisation rate', default=0.65e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmobac, 'rn_kmobac', 'mol O2 L-1', &
         'half-saturation constant of bacterial substrate uptake', default=45.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmfbac, 'rn_kmfbac', 'mol Fe L-1', &
         'half-saturation constant for bacterial Fe uptake', default=2.5e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ggebac, 'rn_ggebac', '', &
         'bacterial growth efficiency at 0 degC', default=0.21_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_ggtbac, 'rn_ggtbac', 'degree_Celsius-1', &
         'bacterial growth efficiency temperature dependence', default=0.0_rk)
      call self%get_parameter(self%rn_resbac, 'rn_resbac', 'd-1', &
         'bacterial respiration rate at 0 degC', default=0.008_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_retbac, 'rn_retbac', '', &
         'bacterial respiration temperature dependence (Q10-like base)', default=1.1_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_q10rembac, 'rn_q10rembac', '', &
         'Q10 of the rn_rembac floor (1 = constant floor as in NEMO PlankTOM)', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_trefbac, 'rn_trefbac', 'degree_Celsius', &
         'temperature at which the floor equals rn_rembac', default=10.0_rk)
      call self%get_parameter(self%rn_rematt, 'rn_rematt', 'd-1', &
         'first-order remineralisation of particles by attached bacteria at the temperature optimum and full &
         &oxygen; above 0 it replaces the rn_rembac floor (0 = NEMO PlankTOM floor)', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbadoc, 'rn_gbadoc', '', &
         'bacterial uptake preference for DOC (rescaled by rn_bmsdet_*)', default=0.088_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbapoc, 'rn_gbapoc', '', &
         'bacterial uptake preference for POC (rescaled by rn_bmsdet_*)', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbagoc, 'rn_gbagoc', '', &
         'bacterial uptake preference for GOC (rescaled by rn_bmsdet_*)', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbahoc, 'rn_gbahoc', '', &
         'bacterial uptake preference for HOC (rescaled by rn_bmsdet_*)', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbagon, 'rn_gbagon', '', &
         'bacterial uptake preference for GON (rescaled by rn_bmsdet_*)', default=11.42_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_bmsdet_doc, 'rn_bmsdet_doc', '', &
         'DOC biomass weight for bacterial preference rescaling', default=5.1_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_bmsdet_poc, 'rn_bmsdet_poc', '', &
         'POC biomass weight for bacterial preference rescaling', default=0.2_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_bmsdet_goc, 'rn_bmsdet_goc', '', &
         'GOC biomass weight for bacterial preference rescaling', default=0.2_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_bmsdet_hoc, 'rn_bmsdet_hoc', '', &
         'HOC biomass weight for bacterial preference rescaling', default=0.2_rk, minimum=0.0_rk)
      call self%get_parameter(self%ferat3, 'ferat3', 'mol Fe mol C-1', &
         'Fe:C ratio for bacteria', default=2.0e-6_rk, minimum=0.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_bac, &
         scale_factor=self%ferat3 * 1.0e9_rk)
      call self%get_parameter(self%rn_denno3, 'rn_denno3', 'mol O2 L-1', &
         'oxygen dependence of denitrification', default=10.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)

      ! Apply the bmsdet rescaling once at init (PlankTOM trcini_planktom.F90:522-534).
      totbio = self%rn_bmsdet_doc + self%rn_bmsdet_poc + self%rn_bmsdet_goc + self%rn_bmsdet_hoc
      biowprf = self%rn_bmsdet_doc * self%rn_gbadoc + self%rn_bmsdet_poc * self%rn_gbapoc &
              + self%rn_bmsdet_goc * self%rn_gbagoc + self%rn_bmsdet_hoc * self%rn_gbahoc
      if (biowprf > rtrn) then
         self%rn_gbadoc = totbio / biowprf * self%rn_gbadoc
         self%rn_gbapoc = totbio / biowprf * self%rn_gbapoc
         self%rn_gbagoc = totbio / biowprf * self%rn_gbagoc
         self%rn_gbahoc = totbio / biowprf * self%rn_gbahoc
         self%rn_gbagon = totbio / biowprf * self%rn_gbagon
      end if
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_bacteria_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: doc, poc, goc, hoc, sfe, bfe, ufe, gon, fer, oxy, bac, temp
      real(rk) :: tgf_bac
      real(rk) :: remdoc, rempoc, remgoc, remhoc, remgon
      real(rk) :: remsfe, rembfe, remufe
      real(rk) :: bactge, resbac, ubafer, rbafer, consum_total
      real(rk) :: bac_growth, organic_respiration, consump
      real(rk) :: nitrfac, aerobic_frac, denitr_rate, denitr
      real(rk) :: dy_din, dy_po4, dy_oxy

      _LOOP_BEGIN_
         _GET_(self%id_doc, doc)
         _GET_(self%id_poc, poc)
         _GET_(self%id_goc, goc)
         _GET_(self%id_hoc, hoc)
         _GET_(self%id_sfe, sfe)
         _GET_(self%id_bfe, bfe)
         _GET_(self%id_ufe, ufe)
         _GET_(self%id_gon, gon)
         _GET_(self%id_fer, fer)
         _GET_(self%id_oxy, oxy)
         _GET_(self%id_bac, bac)
         if (_AVAILABLE_(self%id_temp)) then
            _GET_(self%id_temp, temp)
         else
            temp = self%default_temperature
         end if

         doc = max(doc, 0.0_rk)
         poc = max(poc, 0.0_rk)
         goc = max(goc, 0.0_rk)
         hoc = max(hoc, 0.0_rk)
         sfe = max(sfe, 0.0_rk)
         bfe = max(bfe, 0.0_rk)
         ufe = max(ufe, 0.0_rk)
         gon = max(gon, 0.0_rk)
         fer = max(fer, 0.0_rk)
         oxy = max(oxy, 0.0_rk)
         bac = max(bac, 0.0_rk)

         if (self%eppley_t_scale) then
            tgf_bac = self%eppley_bp ** (temp - self%rn_mutbac)
         else
            tgf_bac = exp(-((temp - self%rn_mutbac) ** 2) / max(self%rn_mudbac ** 2, rtrn))
         end if

         call bacterial_remineralisation(doc, poc, goc, hoc, sfe, bfe, ufe, gon, fer, oxy, bac, &
            temp, tgf_bac, self%ferat3, self%rn_grabac, self%rn_rembac, self%rn_kmobac, &
            self%rn_gbadoc, self%rn_gbapoc, self%rn_gbagoc, self%rn_gbahoc, self%rn_gbagon, &
            self%rn_ggebac, self%rn_ggtbac, self%rn_kmfbac, self%rn_resbac, self%rn_retbac, &
            self%rn_q10rembac, self%rn_trefbac, self%rn_rematt, &
            remdoc, rempoc, remgoc, remhoc, remsfe, rembfe, remufe, &
            bactge, resbac, ubafer, rbafer, consum_total, remgon=remgon)

         bac_growth = bactge * (remdoc + rempoc + remgoc + remhoc)

         organic_respiration = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
         consump = organic_respiration - remgoc + remgon / redfield_nc

         nitrfac = max(-0.5_rk, (self%rn_denno3 - oxy) / (2.0_rk * self%rn_denno3 + oxy))
         ! (sin(-pi/2) + 1)/2 is exactly 0, so oxic water skips the sin
         if (nitrfac > -0.5_rk) then
            nitrfac = (sin(nitrfac * 3.141592653589793_rk) + 1.0_rk) / 2.0_rk
         else
            nitrfac = 0.0_rk
         end if
         aerobic_frac = 1.0_rk - nitrfac
         denitr_rate = 0.8_rk * rato2c * nitrfac
         denitr = denitr_rate * organic_respiration

         dy_din = consump * redfield_nc - denitr
         dy_po4 = organic_respiration * redfield_pc
         dy_oxy = -rato2c * aerobic_frac * organic_respiration

         _ADD_SOURCE_(self%id_bac, (bac_growth - resbac) / rday)
         _ADD_SOURCE_(self%id_din, dy_din / rday)
         _ADD_SOURCE_(self%id_po4, dy_po4 / rday)
         _ADD_SOURCE_(self%id_oxy, dy_oxy / rday)
         _ADD_SOURCE_(self%id_dic, organic_respiration / rday)
         _ADD_SOURCE_(self%id_tal, (-alknut * organic_respiration + denitr) / rday)
         _ADD_SOURCE_(self%id_doc, (-remdoc + resbac / 3.0_rk) / rday)
         _ADD_SOURCE_(self%id_poc, (-rempoc + resbac / 3.0_rk) / rday)
         _ADD_SOURCE_(self%id_goc, -remgoc / rday)
         _ADD_SOURCE_(self%id_hoc, -remhoc / rday)
         _ADD_SOURCE_(self%id_gon, -remgon / rday)
         _ADD_SOURCE_(self%id_sfe, -remsfe / rday)
         _ADD_SOURCE_(self%id_bfe, -rembfe / rday)
         _ADD_SOURCE_(self%id_ufe, -remufe / rday)

         _SET_DIAGNOSTIC_(self%id_remdoc, remdoc)
         _SET_DIAGNOSTIC_(self%id_rempoc, rempoc)
         _SET_DIAGNOSTIC_(self%id_remgoc, remgoc)
         _SET_DIAGNOSTIC_(self%id_remhoc, remhoc)
         _SET_DIAGNOSTIC_(self%id_remgon, remgon)
         _SET_DIAGNOSTIC_(self%id_remsfe, remsfe)
         _SET_DIAGNOSTIC_(self%id_rembfe, rembfe)
         _SET_DIAGNOSTIC_(self%id_remufe, remufe)
         _SET_DIAGNOSTIC_(self%id_bactge, bactge)
         _SET_DIAGNOSTIC_(self%id_resbac, resbac)
         _SET_DIAGNOSTIC_(self%id_ubafer, ubafer)
         _SET_DIAGNOSTIC_(self%id_rbafer, rbafer)
         _SET_DIAGNOSTIC_(self%id_bac_growth, bac_growth)
         _SET_DIAGNOSTIC_(self%id_denitr, denitr)
         _SET_DIAGNOSTIC_(self%id_ferat3, self%ferat3)
         _SET_DIAGNOSTIC_(self%id_po4_nonproduction, dy_po4)
         _SET_DIAGNOSTIC_(self%id_din_nonproduction, dy_din)
      _LOOP_END_
   end subroutine do

end module uea_bacteria_planktom
