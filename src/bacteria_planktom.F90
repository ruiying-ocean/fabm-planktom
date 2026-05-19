#include "fabm_driver.h"

! PlankTOM-baseline bacterial remineralisation chemistry as a standalone
! FABM submodel.
!
! Wraps uea_bacteria::bacterial_remineralisation as a pluggable rate
! provider for uea_planktom. The biology integration loop in planktom.F90
! reads this submodel's diagnostics (remdoc/poc/goc/hoc/gon/sfe/bfe/ufe,
! bactge, resbac, ubafer, rbafer, bac_growth) via yaml coupling and
! applies them inside its own positivity limiters — chemistry computes
! raw rates, biology integrates.
!
! Mirrors the iron_planktom pattern: chemistry-only model, no state
! ownership. BAC stays a planktom state variable; the joint
! limit_phyto_bacteria_losses limiter stays in planktom because it
! needs the zooplankton grazing-on-bac flux that lives there.

module uea_bacteria_planktom

   use fabm_types
   use uea_shared,   only: rtrn
   use uea_bacteria, only: bacterial_remineralisation

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_bacteria_planktom
      type (type_state_variable_id) :: id_doc, id_poc, id_goc, id_hoc
      type (type_state_variable_id) :: id_sfe, id_bfe, id_ufe, id_gon
      type (type_state_variable_id) :: id_fer, id_oxy, id_bac

      type (type_dependency_id) :: id_temp

      type (type_diagnostic_variable_id) :: id_remdoc, id_rempoc, id_remgoc, id_remhoc, id_remgon
      type (type_diagnostic_variable_id) :: id_remsfe, id_rembfe, id_remufe
      type (type_diagnostic_variable_id) :: id_bactge, id_resbac, id_ubafer, id_rbafer
      type (type_diagnostic_variable_id) :: id_bac_growth

      real(rk) :: rn_mutbac, rn_mudbac
      real(rk) :: rn_grabac, rn_rembac, rn_kmobac
      real(rk) :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon
      real(rk) :: rn_ggebac, rn_ggtbac, rn_kmfbac
      real(rk) :: rn_resbac, rn_retbac
      real(rk) :: rn_bmsdet_doc, rn_bmsdet_poc, rn_bmsdet_goc, rn_bmsdet_hoc
      real(rk) :: ferat3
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
      call self%register_state_dependency(self%id_bac, 'bac', 'mol C L-1',  'bacteria carbon')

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

      call self%get_parameter(self%rn_mutbac, 'rn_mutbac', 'degree_Celsius', &
         'optimum temperature for bacterial growth', default=15.20_rk)
      call self%get_parameter(self%rn_mudbac, 'rn_mudbac', 'degree_Celsius', &
         'temperature window width for bacterial growth', default=30.5_rk)
      call self%get_parameter(self%rn_grabac, 'rn_grabac', 'd-1', &
         'maximum bacterial grazing rate', default=4.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rembac, 'rn_rembac', 'mol C L-1', &
         'bacteria floor for the particulate remineralisation rate', default=0.65e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmobac, 'rn_kmobac', 'mol O2 L-1', &
         'half-saturation constant of bacterial substrate uptake', default=75.0e-6_rk, minimum=0.0_rk)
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
      real(rk) :: bac_growth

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
         _GET_(self%id_temp, temp)

         tgf_bac = exp(-((temp - self%rn_mutbac) ** 2) / max(self%rn_mudbac ** 2, rtrn))

         call bacterial_remineralisation(doc, poc, goc, hoc, sfe, bfe, ufe, gon, fer, oxy, bac, &
            temp, tgf_bac, self%ferat3, self%rn_grabac, self%rn_rembac, self%rn_kmobac, &
            self%rn_gbadoc, self%rn_gbapoc, self%rn_gbagoc, self%rn_gbahoc, self%rn_gbagon, &
            self%rn_ggebac, self%rn_ggtbac, self%rn_kmfbac, self%rn_resbac, self%rn_retbac, &
            remdoc, rempoc, remgoc, remhoc, remsfe, rembfe, remufe, &
            bactge, resbac, ubafer, rbafer, consum_total, remgon=remgon)

         bac_growth = bactge * (remdoc + rempoc + remgoc + remhoc)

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
      _LOOP_END_
   end subroutine do

end module uea_bacteria_planktom
