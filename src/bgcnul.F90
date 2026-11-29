#include "fabm_driver.h"

! PlankTOM shared nullity limiter.
!
! Process models publish raw rates and apply their raw tendencies. This model
! runs last and adds limited-minus-raw corrections. Phase A protects PO4, DIN
! and dissolved Fe against production. Phase B protects phytoplankton
! C/Fe/Chl, dissolved and biogenic Si, zooplankton, DOC and bacteria. Phase C
! protects every sinking particle element and publishes finalized local
! tendencies for the column sinking limiter. Phase D caps denitrification at
! the DIN left. Replaying complete process routes keeps every correction
! paired.

module uea_bgcnul

   use fabm_types

   use uea_shared, only: rday, rtrn, minfer, redfield_nc, redfield_pc, rato2c, alknut, &
                         total_po4_nonproduction_tendency, total_din_nonproduction_tendency, &
                         total_iron_nonproduction_tendency

   implicit none

   private

   integer, parameter :: npft = 6, nzoo = 5, nfood = 15, npom = 3
   integer, parameter :: jfix = 6, jcoc_phy = 3
   integer, parameter :: jpoc = 1, jgoc = 2, jhoc = 3, jbac = 4
   integer, parameter :: jpro = 5, jpte = 6, jmes = 7, jgel = 8, jcru = 9
   integer, parameter :: jdia = 10, jmix = 11, jcoc = 12, jpic = 13, jpha = 14, jfix_food = 15
   integer, parameter :: jpte_zoo = 2

   character(len=3), parameter :: pft_tags(npft) = &
      [character(len=3) :: 'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
   character(len=3), parameter :: zoo_tags(nzoo) = &
      [character(len=3) :: 'pro', 'pte', 'mes', 'gel', 'cru']
   character(len=3), parameter :: food_tags(nfood) = [character(len=3) :: &
      'poc', 'goc', 'hoc', 'bac', 'pro', 'pte', 'mes', 'gel', 'cru', &
      'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
   character(len=3), parameter :: pom_tags(npom) = &
      [character(len=3) :: 'poc', 'goc', 'hoc']
   character(len=3), parameter :: pom_fe_tags(npom) = &
      [character(len=3) :: 'sfe', 'bfe', 'ufe']
   ! Instances that the particle dependencies couple to by default. Every
   ! default coupling below can be overridden in fabm.yaml.
   character(len=9), parameter :: pom_instances(npom) = &
      [character(len=9) :: 'pom_small', 'pom_large', 'pom_huge']
   integer, parameter :: fecal_class(nzoo) = [1, 2, 2, 3, 3]

   type, extends(type_base_model), public :: type_uea_bgcnul
      type (type_state_variable_id) :: id_phy_c(npft), id_phy_fe(npft), id_phy_ch(npft)
      type (type_state_variable_id) :: id_zoo_c(nzoo), id_bac
      type (type_state_variable_id) :: id_pom_c(npom), id_pom_fe(npom), id_gon
      type (type_state_variable_id) :: id_dia_si, id_sil, id_dsi, id_cal, id_ara
      type (type_state_variable_id) :: id_din, id_po4, id_fer, id_doc
      type (type_state_variable_id) :: id_dic, id_tal, id_oxy

      type (type_dependency_id) :: id_growth_c(npft), id_growth_fe(npft)
      type (type_dependency_id) :: id_growth_chl(npft), id_docphy(npft)
      type (type_dependency_id) :: id_resp_c(npft), id_phy_din_nonproduction(npft)
      type (type_dependency_id) :: id_fix_from_din, id_coc_prcaca
      type (type_dependency_id) :: id_dia_si_uptake, id_dia_bsi_resp_loss
      type (type_dependency_id) :: id_coc_loscal_resp, id_coc_discal

      type (type_dependency_id) :: id_zoo_graze(nfood, nzoo)
      type (type_dependency_id) :: id_zoo_grazoc(nzoo), id_zoo_grazof(nzoo)
      type (type_dependency_id) :: id_zoo_mgezoo(nzoo), id_zoo_reszoo(nzoo), id_zoo_tor(nzoo)
      type (type_dependency_id) :: id_zoo_ggezoo(nzoo), id_zoo_sigzoo(nzoo), id_zoo_unazoo(nzoo)
      type (type_dependency_id) :: id_zoo_ferat3(nzoo)
      type (type_dependency_id) :: id_zoo_pteara(nzoo), id_zoo_disara(nzoo)
      type (type_dependency_id) :: id_zoo_coccal(nzoo), id_zoo_discal(nzoo)
      type (type_dependency_id) :: id_zoo_din_nonproduction(nzoo)

      type (type_dependency_id) :: id_bac_remdoc, id_bac_rempoc, id_bac_remgoc
      type (type_dependency_id) :: id_bac_remhoc, id_bac_remgon
      type (type_dependency_id) :: id_bac_remsfe, id_bac_rembfe, id_bac_remufe
      type (type_dependency_id) :: id_bac_bactge, id_bac_resbac, id_bac_denitr, id_bac_ferat3
      type (type_dependency_id) :: id_xagg, id_xaggfe, id_xaggdoc, id_xaggdoc2, id_si_remin
      type (type_dependency_id) :: id_cal_diss, id_ara_diss
      type (type_dependency_id) :: id_iron_scavenge(npom)

      type (type_dependency_id) :: id_po4_nonproduction, id_din_nonproduction
      type (type_dependency_id) :: id_iron_nonproduction
      type (type_global_dependency_id) :: id_max_dt

      type (type_diagnostic_variable_id) :: id_scale_po4, id_scale_din, id_scale_fe, id_scale_denit
      type (type_diagnostic_variable_id) :: id_scale_sil, id_scale_bsi
      type (type_diagnostic_variable_id) :: id_scale_phy(npft), id_scale_zoo(nzoo)
      type (type_diagnostic_variable_id) :: id_scale_doc, id_scale_bac
      type (type_diagnostic_variable_id) :: id_scale_pom_c(npom), id_local_pom_c(npom)
      type (type_diagnostic_variable_id) :: id_scale_gon, id_scale_pom_fe(npom)
      type (type_diagnostic_variable_id) :: id_scale_dsi, id_scale_cal, id_scale_ara
      type (type_diagnostic_variable_id) :: id_local_gon, id_local_pom_fe(npom)
      type (type_diagnostic_variable_id) :: id_local_dsi, id_local_cal, id_local_ara

      real(rk) :: default_maximum_time_step
      logical  :: ln_fecap_ratio, ln_resadd
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_bgcnul), intent(inout), target :: self
      integer,                 intent(in)            :: configunit

      integer :: i, j

      call self%register_implemented_routines((/source_do/))

      do i = 1, npft
         call self%register_state_dependency(self%id_phy_c(i), trim(pft_tags(i)) // '_c', &
            'mol C L-1', trim(pft_tags(i)) // ' carbon')
         call self%register_state_dependency(self%id_phy_fe(i), trim(pft_tags(i)) // '_fe', &
            'mol Fe L-1', trim(pft_tags(i)) // ' iron')
         call self%register_state_dependency(self%id_phy_ch(i), trim(pft_tags(i)) // '_ch', &
            'g Chl L-1', trim(pft_tags(i)) // ' chlorophyll')

         call self%register_dependency(self%id_growth_c(i), trim(pft_tags(i)) // '_growth_c', &
            'mol C L-1 d-1', trim(pft_tags(i)) // ' raw gross carbon fixation')
         call self%register_dependency(self%id_growth_fe(i), trim(pft_tags(i)) // '_growth_fe', &
            'mol Fe L-1 d-1', trim(pft_tags(i)) // ' raw gross iron uptake')
         call self%register_dependency(self%id_growth_chl(i), trim(pft_tags(i)) // '_growth_chl', &
            'g Chl L-1 d-1', trim(pft_tags(i)) // ' raw gross chlorophyll synthesis')
         call self%register_dependency(self%id_docphy(i), trim(pft_tags(i)) // '_docphy', &
            'mol C L-1 d-1', trim(pft_tags(i)) // ' raw DOC exudation')
         call self%register_dependency(self%id_resp_c(i), trim(pft_tags(i)) // '_resp_c', &
            'mol C L-1 d-1', trim(pft_tags(i)) // ' raw respiration')
         call self%register_dependency(self%id_phy_din_nonproduction(i), &
            trim(pft_tags(i)) // '_din_nonproduction', 'mol N L-1 d-1', &
            trim(pft_tags(i)) // ' raw respiration-driven DIN tendency')
         call self%request_coupling(self%id_phy_c(i), trim(pft_tags(i)) // '/c')
         call self%request_coupling(self%id_phy_fe(i), trim(pft_tags(i)) // '/fe')
         call self%request_coupling(self%id_phy_ch(i), trim(pft_tags(i)) // '/ch')
         call self%request_coupling(self%id_growth_c(i), trim(pft_tags(i)) // '/growth_c')
         call self%request_coupling(self%id_growth_fe(i), trim(pft_tags(i)) // '/growth_fe')
         call self%request_coupling(self%id_growth_chl(i), trim(pft_tags(i)) // '/growth_chl')
         call self%request_coupling(self%id_docphy(i), trim(pft_tags(i)) // '/docphy')
         call self%request_coupling(self%id_resp_c(i), trim(pft_tags(i)) // '/resp_c')
         call self%request_coupling(self%id_phy_din_nonproduction(i), &
            trim(pft_tags(i)) // '/din_nonproduction')

         call self%register_diagnostic_variable(self%id_scale_phy(i), &
            'scale_phy_' // trim(pft_tags(i)), '1', &
            trim(pft_tags(i)) // ' grazing survival mask after C, Fe and chlorophyll checks')
      end do

      do j = 1, nzoo
         call self%register_state_dependency(self%id_zoo_c(j), trim(zoo_tags(j)) // '_c', &
            'mol C L-1', trim(zoo_tags(j)) // ' carbon')
         do i = 1, nfood
            call self%register_dependency(self%id_zoo_graze(i, j), &
               trim(zoo_tags(j)) // '_graze_' // trim(food_tags(i)), &
               'mol C L-1 d-1', trim(zoo_tags(j)) // ' raw grazing on ' // trim(food_tags(i)))
            call self%request_coupling(self%id_zoo_graze(i, j), &
               trim(zoo_tags(j)) // '/graze_' // trim(food_tags(i)))
         end do
         call self%register_dependency(self%id_zoo_grazoc(j), trim(zoo_tags(j)) // '_grazoc', &
            'mol C L-1 d-1', trim(zoo_tags(j)) // ' raw total carbon ingestion')
         call self%register_dependency(self%id_zoo_grazof(j), trim(zoo_tags(j)) // '_grazof', &
            'mol Fe L-1 d-1', trim(zoo_tags(j)) // ' raw total iron ingestion')
         call self%register_dependency(self%id_zoo_mgezoo(j), trim(zoo_tags(j)) // '_mgezoo', &
            '1', trim(zoo_tags(j)) // ' raw gross growth efficiency')
         call self%register_dependency(self%id_zoo_reszoo(j), trim(zoo_tags(j)) // '_reszoo', &
            'mol C L-1 d-1', trim(zoo_tags(j)) // ' raw respiration')
         call self%register_dependency(self%id_zoo_tor(j), trim(zoo_tags(j)) // '_tor', &
            'mol C L-1 d-1', trim(zoo_tags(j)) // ' raw mortality')
         call self%register_dependency(self%id_zoo_ggezoo(j), trim(zoo_tags(j)) // '_ggezoo', &
            '1', trim(zoo_tags(j)) // ' baseline growth efficiency')
         call self%register_dependency(self%id_zoo_sigzoo(j), trim(zoo_tags(j)) // '_sigzoo', &
            '1', trim(zoo_tags(j)) // ' inorganic remineralisation fraction')
         call self%register_dependency(self%id_zoo_unazoo(j), trim(zoo_tags(j)) // '_unazoo', &
            '1', trim(zoo_tags(j)) // ' unassimilated grazing fraction')
         call self%register_dependency(self%id_zoo_ferat3(j), trim(zoo_tags(j)) // '_ferat3', &
            'mol Fe mol C-1', trim(zoo_tags(j)) // ' implicit Fe:C ratio')
         call self%register_dependency(self%id_zoo_pteara(j), trim(zoo_tags(j)) // '_pteara', &
            'mol CaCO3 mol C-1', trim(zoo_tags(j)) // ' pteropod aragonite:C ratio')
         call self%register_dependency(self%id_zoo_disara(j), trim(zoo_tags(j)) // '_disara', &
            '1', trim(zoo_tags(j)) // ' aragonite dissolution fraction')
         call self%register_dependency(self%id_zoo_coccal(j), trim(zoo_tags(j)) // '_coccal', &
            'mol CaCO3 mol C-1', trim(zoo_tags(j)) // ' coccolithophore calcite:C ratio')
         call self%register_dependency(self%id_zoo_discal(j), trim(zoo_tags(j)) // '_discal', &
            '1', trim(zoo_tags(j)) // ' calcite dissolution fraction')
         call self%register_dependency(self%id_zoo_din_nonproduction(j), &
            trim(zoo_tags(j)) // '_din_nonproduction', 'mol N L-1 d-1', &
            trim(zoo_tags(j)) // ' raw regeneration-driven DIN tendency')
         call self%request_coupling(self%id_zoo_c(j), trim(zoo_tags(j)) // '/c')
         call self%request_coupling(self%id_zoo_grazoc(j), trim(zoo_tags(j)) // '/grazoc')
         call self%request_coupling(self%id_zoo_grazof(j), trim(zoo_tags(j)) // '/grazof')
         call self%request_coupling(self%id_zoo_mgezoo(j), trim(zoo_tags(j)) // '/mgezoo')
         call self%request_coupling(self%id_zoo_reszoo(j), trim(zoo_tags(j)) // '/reszoo')
         call self%request_coupling(self%id_zoo_tor(j), trim(zoo_tags(j)) // '/tor')
         call self%request_coupling(self%id_zoo_ggezoo(j), trim(zoo_tags(j)) // '/ggezoo')
         call self%request_coupling(self%id_zoo_sigzoo(j), trim(zoo_tags(j)) // '/sigzoo')
         call self%request_coupling(self%id_zoo_unazoo(j), trim(zoo_tags(j)) // '/unazoo')
         call self%request_coupling(self%id_zoo_ferat3(j), trim(zoo_tags(j)) // '/ferat3')
         call self%request_coupling(self%id_zoo_pteara(j), trim(zoo_tags(j)) // '/pteara')
         call self%request_coupling(self%id_zoo_disara(j), trim(zoo_tags(j)) // '/disara')
         call self%request_coupling(self%id_zoo_coccal(j), trim(zoo_tags(j)) // '/coccal')
         call self%request_coupling(self%id_zoo_discal(j), trim(zoo_tags(j)) // '/discal')
         call self%request_coupling(self%id_zoo_din_nonproduction(j), &
            trim(zoo_tags(j)) // '/din_nonproduction')

         call self%register_diagnostic_variable(self%id_scale_zoo(j), &
            'scale_zoo_' // trim(zoo_tags(j)), '1', trim(zoo_tags(j)) // ' joint loss scale')
      end do

      do i = 1, npom
         call self%register_state_dependency(self%id_pom_c(i), trim(pom_tags(i)) // '_c', &
            'mol C L-1', trim(pom_tags(i)) // ' carbon')
         call self%register_state_dependency(self%id_pom_fe(i), trim(pom_tags(i)) // '_fe', &
            'mol Fe L-1', trim(pom_tags(i)) // ' iron')
         call self%request_coupling(self%id_pom_c(i), trim(pom_instances(i)) // '/c')
         call self%request_coupling(self%id_pom_fe(i), trim(pom_instances(i)) // '/fe')
         call self%register_diagnostic_variable(self%id_scale_pom_c(i), &
            'scale_' // trim(pom_tags(i)), '1', &
            trim(pom_tags(i)) // ' local biological-loss scale')
         call self%register_diagnostic_variable(self%id_local_pom_c(i), &
            trim(pom_tags(i)) // '_local_tendency', 'mol C L-1 d-1', &
            trim(pom_tags(i)) // ' finalized non-transport tendency')
         call self%register_diagnostic_variable(self%id_scale_pom_fe(i), &
            'scale_' // trim(pom_fe_tags(i)), '1', &
            trim(pom_fe_tags(i)) // ' local biological-loss scale')
         call self%register_diagnostic_variable(self%id_local_pom_fe(i), &
            trim(pom_fe_tags(i)) // '_local_tendency', 'mol Fe L-1 d-1', &
            trim(pom_fe_tags(i)) // ' finalized non-transport tendency')
      end do
      call self%register_state_dependency(self%id_gon, 'gon', 'mol N L-1', 'large-particle nitrogen')
      call self%register_diagnostic_variable(self%id_scale_gon, 'scale_gon', '1', &
         'large-particle nitrogen local-loss scale')
      call self%register_diagnostic_variable(self%id_local_gon, 'gon_local_tendency', &
         'mol N L-1 d-1', 'large-particle nitrogen finalized non-transport tendency')
      call self%register_state_dependency(self%id_bac, 'bac_c', 'mol C L-1', 'bacterial carbon')
      call self%register_state_dependency(self%id_dia_si, 'dia_si', 'mol Si L-1', 'diatom biogenic silica')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'dissolved silicate')
      call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'detrital silicate')
      call self%register_state_dependency(self%id_cal, 'cal', 'mol C L-1', 'calcite')
      call self%register_state_dependency(self%id_ara, 'ara', 'mol C L-1', 'aragonite')
      call self%register_diagnostic_variable(self%id_scale_dsi, 'scale_dsi', '1', &
         'detrital-silica dissolution scale')
      call self%register_diagnostic_variable(self%id_scale_cal, 'scale_cal', '1', &
         'calcite dissolution scale')
      call self%register_diagnostic_variable(self%id_scale_ara, 'scale_ara', '1', &
         'aragonite dissolution scale')
      call self%register_diagnostic_variable(self%id_local_dsi, 'dsi_local_tendency', &
         'mol Si L-1 d-1', 'detrital-silica finalized non-transport tendency')
      call self%register_diagnostic_variable(self%id_local_cal, 'cal_local_tendency', &
         'mol C L-1 d-1', 'calcite finalized non-transport tendency')
      call self%register_diagnostic_variable(self%id_local_ara, 'ara_local_tendency', &
         'mol C L-1 d-1', 'aragonite finalized non-transport tendency')

      call self%register_state_dependency(self%id_din, 'din', 'mol N L-1', &
         'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1', 'phosphate')
      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1', 'dissolved organic carbon')
      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1', 'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity')
      call self%register_state_dependency(self%id_oxy, 'oxy', 'mol O2 L-1', 'oxygen')
      call self%request_coupling(self%id_gon, 'pom_large/n')
      call self%request_coupling(self%id_bac, 'bacteria/bac')
      call self%request_coupling(self%id_dia_si, 'dia/si')
      call self%request_coupling(self%id_sil, 'sil/si')
      call self%request_coupling(self%id_dsi, 'pom_large/si')
      call self%request_coupling(self%id_cal, 'pom_large/cal')
      call self%request_coupling(self%id_ara, 'pom_large/ara')
      call self%request_coupling(self%id_din, 'din/n')
      call self%request_coupling(self%id_po4, 'po4/p')
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_doc, 'doc/c')
      call self%request_coupling(self%id_dic, 'dic/c')
      call self%request_coupling(self%id_tal, 'tal/tal')
      call self%request_coupling(self%id_oxy, 'oxy/oxy')

      call self%register_dependency(self%id_fix_from_din, 'fix_from_din', '1', &
         'fraction of diazotroph nitrogen demand supplied by DIN')
      call self%register_dependency(self%id_coc_prcaca, 'coc_prcaca', 'mol C L-1 d-1', &
         'raw coccolithophore calcite production')
      call self%register_dependency(self%id_dia_si_uptake, 'dia_si_uptake', 'mol Si L-1 d-1', &
         'raw diatom silicate uptake')
      call self%register_dependency(self%id_dia_bsi_resp_loss, 'dia_bsi_resp_loss', &
         'mol Si L-1 d-1', 'raw respiration-driven biogenic silica loss')
      call self%register_dependency(self%id_coc_loscal_resp, 'coc_loscal_resp', &
         'mol C L-1 d-1', 'raw respiration-driven calcite loss')
      call self%register_dependency(self%id_coc_discal, 'coc_discal', '1', &
         'coccolithophore calcite dissolution fraction')

      call self%register_dependency(self%id_bac_remdoc, 'bac_remdoc', 'mol C L-1 d-1', &
         'raw bacterial DOC uptake')
      call self%register_dependency(self%id_bac_rempoc, 'bac_rempoc', 'mol C L-1 d-1', &
         'raw bacterial POC uptake')
      call self%register_dependency(self%id_bac_remgoc, 'bac_remgoc', 'mol C L-1 d-1', &
         'raw bacterial GOC uptake')
      call self%register_dependency(self%id_bac_remhoc, 'bac_remhoc', 'mol C L-1 d-1', &
         'raw bacterial HOC uptake')
      call self%register_dependency(self%id_bac_remgon, 'bac_remgon', 'mol N L-1 d-1', &
         'raw bacterial GON uptake')
      call self%register_dependency(self%id_bac_remsfe, 'bac_remsfe', 'mol Fe L-1 d-1', &
         'raw bacterial SFE release')
      call self%register_dependency(self%id_bac_rembfe, 'bac_rembfe', 'mol Fe L-1 d-1', &
         'raw bacterial BFE release')
      call self%register_dependency(self%id_bac_remufe, 'bac_remufe', 'mol Fe L-1 d-1', &
         'raw bacterial UFE release')
      call self%register_dependency(self%id_bac_bactge, 'bac_bactge', '1', &
         'raw bacterial growth efficiency')
      call self%register_dependency(self%id_bac_resbac, 'bac_resbac', 'mol C L-1 d-1', &
         'raw bacterial respiration')
      call self%register_dependency(self%id_bac_denitr, 'bac_denitr', 'mol N L-1 d-1', &
         'raw bacterial denitrification')
      call self%register_dependency(self%id_bac_ferat3, 'bac_ferat3', 'mol Fe mol C-1', &
         'implicit bacterial Fe:C ratio')
      call self%register_dependency(self%id_xagg, 'xagg', 'mol C L-1 d-1', &
         'raw small-to-large particle aggregation')
      call self%register_dependency(self%id_xaggfe, 'xaggfe', 'mol Fe L-1 d-1', &
         'raw small-to-large particle iron aggregation')
      call self%register_dependency(self%id_xaggdoc, 'xaggdoc', 'mol C L-1 d-1', &
         'raw DOC to small-particle aggregation')
      call self%register_dependency(self%id_xaggdoc2, 'xaggdoc2', 'mol C L-1 d-1', &
         'raw DOC to large-particle aggregation')
      call self%register_dependency(self%id_si_remin, 'si_remin', 'mol Si L-1 d-1', &
         'detrital silica dissolution')
      call self%register_dependency(self%id_cal_diss, 'cal_diss', 'mol C L-1 d-1', &
         'raw calcite dissolution')
      call self%register_dependency(self%id_ara_diss, 'ara_diss', 'mol C L-1 d-1', &
         'raw aragonite dissolution')
      do i = 1, npom
         call self%register_dependency(self%id_iron_scavenge(i), &
            'iron_scavenge_' // trim(pom_fe_tags(i)), 'mol Fe L-1 d-1', &
            trim(pom_fe_tags(i)) // ' source from iron scavenging')
         call self%request_coupling(self%id_iron_scavenge(i), &
            'iron/xscave_to_' // trim(pom_fe_tags(i)))
      end do
      call self%request_coupling(self%id_fix_from_din, 'fix/fix_from_din')
      call self%request_coupling(self%id_coc_prcaca, 'coc/prcaca')
      call self%request_coupling(self%id_dia_si_uptake, 'dia/si_uptake')
      call self%request_coupling(self%id_dia_bsi_resp_loss, 'dia/bsi_resp_loss')
      call self%request_coupling(self%id_coc_loscal_resp, 'coc/loscal_resp')
      call self%request_coupling(self%id_coc_discal, 'coc/discal')
      call self%request_coupling(self%id_bac_remdoc, 'bacteria/remdoc')
      call self%request_coupling(self%id_bac_rempoc, 'bacteria/rempoc')
      call self%request_coupling(self%id_bac_remgoc, 'bacteria/remgoc')
      call self%request_coupling(self%id_bac_remhoc, 'bacteria/remhoc')
      call self%request_coupling(self%id_bac_remgon, 'bacteria/remgon')
      call self%request_coupling(self%id_bac_remsfe, 'bacteria/remsfe')
      call self%request_coupling(self%id_bac_rembfe, 'bacteria/rembfe')
      call self%request_coupling(self%id_bac_remufe, 'bacteria/remufe')
      call self%request_coupling(self%id_bac_bactge, 'bacteria/bactge')
      call self%request_coupling(self%id_bac_resbac, 'bacteria/resbac')
      call self%request_coupling(self%id_bac_denitr, 'bacteria/denitr')
      call self%request_coupling(self%id_bac_ferat3, 'bacteria/ferat3')
      call self%request_coupling(self%id_xagg, 'aggregation/xagg')
      call self%request_coupling(self%id_xaggfe, 'aggregation/xaggfe')
      call self%request_coupling(self%id_xaggdoc, 'aggregation/xaggdoc')
      call self%request_coupling(self%id_xaggdoc2, 'aggregation/xaggdoc2')
      call self%request_coupling(self%id_si_remin, 'silica_dissolution/si_remin')
      call self%request_coupling(self%id_cal_diss, 'caco3_dissolution/cal_diss')
      call self%request_coupling(self%id_ara_diss, 'caco3_dissolution/ara_diss')

      call self%register_dependency(self%id_po4_nonproduction, total_po4_nonproduction_tendency)
      call self%register_dependency(self%id_din_nonproduction, total_din_nonproduction_tendency)
      call self%register_dependency(self%id_iron_nonproduction, total_iron_nonproduction_tendency)
      call self%register_dependency(self%id_max_dt, standard_variables%maximum_time_step, required=.false.)

      call self%register_diagnostic_variable(self%id_scale_po4, 'scale_po4', '1', &
         'shared phosphate availability scale')
      call self%register_diagnostic_variable(self%id_scale_din, 'scale_din', '1', &
         'shared DIN availability scale after phosphate limitation')
      call self%register_diagnostic_variable(self%id_scale_denit, 'scale_denit', '1', &
         'share of water-column denitrification the DIN can supply')
      call self%register_diagnostic_variable(self%id_scale_fe, 'scale_fe', '1', &
         'shared iron availability scale after phosphate and DIN limitation')
      call self%register_diagnostic_variable(self%id_scale_sil, 'scale_sil', '1', &
         'shared dissolved-silicate availability scale')
      call self%register_diagnostic_variable(self%id_scale_bsi, 'scale_bsi', '1', &
         'binary diatom biogenic-silica loss scale')
      call self%register_diagnostic_variable(self%id_scale_doc, 'scale_doc', '1', &
         'joint DOC loss scale')
      call self%register_diagnostic_variable(self%id_scale_bac, 'scale_bac', '1', &
         'joint bacterial respiration and grazing-loss scale')

      call self%get_parameter(self%default_maximum_time_step, 'default_maximum_time_step', 's', &
         'fallback time scale when the host does not provide maximum_time_step', &
         default=7200.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%ln_resadd, 'ln_resadd', '', &
         'always subtract zooplankton respiration from growth (must match ln_resadd of the zooplankton)', &
         default=.false.)
      call self%get_parameter(self%ln_fecap_ratio, 'ln_fecap_ratio', '', &
         'replay the zooplankton Fe cap on assimilation as food Fe:C against ferat3 ' // &
         '(must match ln_fecap_ratio of the zooplankton)', default=.false.)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_bgcnul), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer :: i, j, k, iteration, ifec
      real(rk) :: max_dt, dt_days
      real(rk) :: din, po4, fer, doc, oxy, sil, dia_si, dsi, cal, ara, gon, bac
      real(rk) :: phy_c(npft), phy_fe(npft), phy_ch(npft), zoo_c(nzoo)
      real(rk) :: pom_c(npom), pom_fe(npom)
      real(rk) :: growth_c(npft), growth_fe(npft), growth_chl(npft), docphy(npft)
      real(rk) :: resp_c(npft), resp_fe(npft), resp_chl(npft), phy_din_nonprod(npft)
      real(rk) :: fix_fraction(npft), coc_prcaca, dia_si_uptake, dia_bsi_resp_loss
      real(rk) :: coc_loscal_resp, coc_discal, si_remin
      real(rk) :: po4_nonproduction, din_nonproduction, iron_nonproduction
      real(rk) :: demand, available, candidate
      real(rk) :: scale_po4, scale_din, scale_fe, scale_carbon, scale_phy_doc
      real(rk) :: scale_sil, scale_bsi, scale_doc, scale_bac, scale_pom_c(npom)
      real(rk) :: scale_gon, scale_pom_fe(npom), scale_dsi, scale_cal, scale_ara
      real(rk) :: phy_mask(npft), resp_scale_c(npft), resp_scale_fe(npft), resp_scale_chl(npft)
      real(rk) :: zoo_scale(nzoo), zoo_loss(nzoo), zoo_growth(nzoo)
      real(rk) :: delta_c(npft), delta_fe(npft), delta_chl(npft), delta_doc(npft)
      real(rk) :: delta_prod(npft), delta_prcaca, delta_fix_o2

      real(rk) :: graze_raw(nfood, nzoo), graze_phy(nfood, nzoo)
      real(rk) :: graze_zoo(nfood, nzoo), graze_final(nfood, nzoo)
      real(rk) :: food_fe_ratio(nfood, nzoo)
      real(rk) :: zoo_grazoc_raw(nzoo), zoo_grazof_raw(nzoo), zoo_mgezoo_raw(nzoo)
      real(rk) :: zoo_res_raw(nzoo), zoo_tor_raw(nzoo)
      real(rk) :: zoo_ggezoo(nzoo), zoo_sigzoo(nzoo), zoo_unazoo(nzoo)
      real(rk) :: zoo_ferat3(nzoo), zoo_pteara(nzoo), zoo_disara(nzoo)
      real(rk) :: zoo_coccal(nzoo), zoo_discal(nzoo), zoo_din_nonprod(nzoo)
      real(rk) :: zoo_res_final(nzoo), zoo_tor_final(nzoo)
      real(rk) :: grazoc_raw, grazof_raw, growth_raw, grapoc_raw, grarem_raw, grafer_raw
      real(rk) :: grazoc_final(nzoo), grazof_final(nzoo), mgezoo_final, growth_final(nzoo)
      real(rk) :: grapoc_final(nzoo), grarem_final(nzoo), grafer_final(nzoo)
      real(rk) :: fec_fe_raw, fec_fe_final
      real(rk) :: dgraze, dgrowth, dres, dtor, dgrapoc, dgrarem, dgrafer
      real(rk) :: raw_regen, final_regen, dregen, denitr_rate, aerobic_frac
      real(rk) :: din_correction, denitr_final, denitr_cut
      real(rk) :: dcalc, darag, dproara, dlosara

      real(rk) :: remdoc, rempoc, remgoc, remhoc, remgon, remsfe, rembfe, remufe
      real(rk) :: bactge, resbac, bac_denitr, bac_ferat3
      real(rk) :: remdoc_final, rempoc_final, remgoc_final, remhoc_final
      real(rk) :: remgon_final, remsfe_final, rembfe_final, remufe_final
      real(rk) :: resbac_final, bac_growth_final, bac_loss
      real(rk) :: xagg, xagg_final, xaggfe, xaggfe_final
      real(rk) :: xaggdoc, xaggdoc2, xaggdoc_final, xaggdoc2_final
      real(rk) :: zoo_doc_source, phy_doc_source, doc_demand
      real(rk) :: pom_fecal(npom), pom_source(npom), pom_loss(npom), local_pom_c(npom)
      real(rk) :: pom_fecal_fe(npom), pom_fe_source(npom), pom_fe_loss(npom)
      real(rk) :: pom_mort(npom), pom_mort_fe(npom)
      real(rk) :: local_gon, local_pom_fe(npom), iron_external(npom)
      real(rk) :: gon_source, gon_loss
      real(rk) :: organic_raw, organic_final
      real(rk) :: bac_growth_raw, dbac_growth, dorganic, dconsump, dbac
      real(rk) :: delta_remdoc, delta_rempoc, delta_remgoc, delta_remhoc, delta_resbac
      real(rk) :: delta_remgon, delta_remsfe, delta_rembfe, delta_remufe
      real(rk) :: delta_xagg, delta_xaggfe

      real(rk) :: si_uptake_final, bsi_loss_raw, bsi_loss_unchecked, bsi_loss_final
      real(rk) :: si_remin_final, delta_si_uptake, delta_bsi_loss, delta_si_remin
      real(rk) :: cal_diss, ara_diss, cal_diss_final, ara_diss_final
      real(rk) :: cal_source, ara_source, local_dsi, local_cal, local_ara
      real(rk) :: delta_cal_diss, delta_ara_diss
      real(rk) :: dresp_c, dresp_fe, dresp_chl, dloscal
      real(rk) :: old_scales(nzoo), old_doc, old_bac, old_pom_c(npom)
      real(rk) :: old_gon, old_pom_fe(npom), old_sil, old_bsi, old_dsi

      real(rk), parameter :: din_floor = 1.0e-10_rk
      real(rk), parameter :: po4_floor = 1.0e-10_rk * redfield_pc
      real(rk), parameter :: fer_floor = 1.0e-13_rk
      real(rk), parameter :: sil_floor = 1.0e-10_rk
      real(rk), parameter :: zoo_floor = 1.0e-10_rk
      real(rk), parameter :: doc_floor = 1.0e-10_rk
      real(rk), parameter :: bac_floor = 1.0e-10_rk
      real(rk), parameter :: pom_floor(npom) = [0.0_rk, 0.0_rk, 1.0e-10_rk]
      real(rk), parameter :: pom_fe_floor(npom) = [0.0_rk, 0.0_rk, rtrn]
      real(rk), parameter :: dsi_floor = 1.0e-10_rk

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, rtrn)
      else
         max_dt = max(self%default_maximum_time_step, rtrn)
      end if
      dt_days = max(max_dt / rday, rtrn)

      _LOOP_BEGIN_
         _GET_(self%id_din, din)
         _GET_(self%id_po4, po4)
         _GET_(self%id_fer, fer)
         _GET_(self%id_doc, doc)
         _GET_(self%id_oxy, oxy)
         _GET_(self%id_sil, sil)
         _GET_(self%id_dia_si, dia_si)
         _GET_(self%id_dsi, dsi)
         _GET_(self%id_cal, cal)
         _GET_(self%id_ara, ara)
         _GET_(self%id_gon, gon)
         _GET_(self%id_bac, bac)
         din = max(din, 0.0_rk)
         po4 = max(po4, 0.0_rk)
         fer = max(fer, 0.0_rk)
         doc = max(doc, 0.0_rk)
         oxy = max(oxy, 0.0_rk)
         sil = max(sil, 0.0_rk)
         dia_si = max(dia_si, 0.0_rk)
         dsi = max(dsi, 0.0_rk)
         cal = max(cal, 0.0_rk)
         ara = max(ara, 0.0_rk)
         gon = max(gon, 0.0_rk)
         bac = max(bac, 0.0_rk)

         do i = 1, npft
            _GET_(self%id_phy_c(i), phy_c(i))
            _GET_(self%id_phy_fe(i), phy_fe(i))
            _GET_(self%id_phy_ch(i), phy_ch(i))
            _GET_(self%id_growth_c(i), growth_c(i))
            _GET_(self%id_growth_fe(i), growth_fe(i))
            _GET_(self%id_growth_chl(i), growth_chl(i))
            _GET_(self%id_docphy(i), docphy(i))
            _GET_(self%id_resp_c(i), resp_c(i))
            _GET_(self%id_phy_din_nonproduction(i), phy_din_nonprod(i))
            phy_c(i) = max(phy_c(i), 0.0_rk)
            phy_fe(i) = max(phy_fe(i), 0.0_rk)
            phy_ch(i) = max(phy_ch(i), 0.0_rk)
            resp_fe(i) = resp_c(i) * phy_fe(i) / (phy_c(i) + rtrn)
            resp_chl(i) = resp_c(i) * phy_ch(i) / (phy_c(i) + rtrn)
         end do

         do j = 1, nzoo
            _GET_(self%id_zoo_c(j), zoo_c(j))
            zoo_c(j) = max(zoo_c(j), 0.0_rk)
            do i = 1, nfood
               _GET_(self%id_zoo_graze(i, j), graze_raw(i, j))
            end do
            _GET_(self%id_zoo_grazoc(j), zoo_grazoc_raw(j))
            _GET_(self%id_zoo_grazof(j), zoo_grazof_raw(j))
            _GET_(self%id_zoo_mgezoo(j), zoo_mgezoo_raw(j))
            _GET_(self%id_zoo_reszoo(j), zoo_res_raw(j))
            _GET_(self%id_zoo_tor(j), zoo_tor_raw(j))
            _GET_(self%id_zoo_ggezoo(j), zoo_ggezoo(j))
            _GET_(self%id_zoo_sigzoo(j), zoo_sigzoo(j))
            _GET_(self%id_zoo_unazoo(j), zoo_unazoo(j))
            _GET_(self%id_zoo_ferat3(j), zoo_ferat3(j))
            _GET_(self%id_zoo_pteara(j), zoo_pteara(j))
            _GET_(self%id_zoo_disara(j), zoo_disara(j))
            _GET_(self%id_zoo_coccal(j), zoo_coccal(j))
            _GET_(self%id_zoo_discal(j), zoo_discal(j))
            _GET_(self%id_zoo_din_nonproduction(j), zoo_din_nonprod(j))
         end do

         do i = 1, npom
            _GET_(self%id_pom_c(i), pom_c(i))
            _GET_(self%id_pom_fe(i), pom_fe(i))
            pom_c(i) = max(pom_c(i), 0.0_rk)
            pom_fe(i) = max(pom_fe(i), 0.0_rk)
            _GET_(self%id_iron_scavenge(i), iron_external(i))
         end do

         _GET_(self%id_coc_prcaca, coc_prcaca)
         _GET_(self%id_dia_si_uptake, dia_si_uptake)
         _GET_(self%id_dia_bsi_resp_loss, dia_bsi_resp_loss)
         _GET_(self%id_coc_loscal_resp, coc_loscal_resp)
         _GET_(self%id_coc_discal, coc_discal)
         _GET_(self%id_si_remin, si_remin)
         _GET_(self%id_cal_diss, cal_diss)
         _GET_(self%id_ara_diss, ara_diss)
         _GET_(self%id_po4_nonproduction, po4_nonproduction)
         _GET_(self%id_din_nonproduction, din_nonproduction)
         _GET_(self%id_iron_nonproduction, iron_nonproduction)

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
         _GET_(self%id_bac_denitr, bac_denitr)
         _GET_(self%id_bac_ferat3, bac_ferat3)
         _GET_(self%id_xagg, xagg)
         _GET_(self%id_xaggfe, xaggfe)
         _GET_(self%id_xaggdoc, xaggdoc)
         _GET_(self%id_xaggdoc2, xaggdoc2)

         fix_fraction = 1.0_rk
         _GET_(self%id_fix_from_din, fix_fraction(jfix))
         fix_fraction(jfix) = min(max(fix_fraction(jfix), 0.0_rk), 1.0_rk)

         ! Phase A: shared dissolved P, N and Fe availability.
         demand = sum(growth_c + docphy) * redfield_pc
         available = max(0.0_rk, (po4 - po4_floor) / dt_days + po4_nonproduction)
         scale_po4 = bounded_scale(demand, available)

         demand = sum((growth_c + docphy) * fix_fraction) * scale_po4 * redfield_nc
         available = max(0.0_rk, (din - din_floor) / dt_days + din_nonproduction)
         scale_din = bounded_scale(demand, available)

         demand = sum(growth_fe)
         available = max(0.0_rk, (fer - fer_floor) / dt_days + iron_nonproduction)
         scale_fe = bounded_scale(demand, available)

         scale_carbon = scale_po4 * scale_din * scale_fe
         scale_phy_doc = scale_po4 * scale_din

         ! Pre-compute the Fe:C ratios used by the raw zooplankton route.
         ! Explicit POM and phytoplankton pools use their own state ratios;
         ! implicit bacterial/zooplankton Fe follows each predator's configured
         ! ferat3, matching uea_zooplankton exactly.
         do j = 1, nzoo
            food_fe_ratio(jpoc, j) = pom_fe(1) / (pom_c(1) + rtrn)
            food_fe_ratio(jgoc, j) = pom_fe(2) / (pom_c(2) + rtrn)
            food_fe_ratio(jhoc, j) = pom_fe(3) / (pom_c(3) + rtrn)
            food_fe_ratio(jbac:jcru, j) = zoo_ferat3(j)
            do i = 1, npft
               food_fe_ratio(jdia + i - 1, j) = phy_fe(i) / (phy_c(i) + rtrn)
            end do
         end do

         ! Binary phyto donor checks, in original C -> Fe -> chlorophyll order.
         graze_phy = graze_raw
         phy_mask = 1.0_rk
         resp_scale_c = 1.0_rk
         resp_scale_fe = 1.0_rk
         resp_scale_chl = 1.0_rk
         do i = 1, npft
            candidate = phy_c(i) + dt_days * (growth_c(i) * scale_carbon - resp_c(i) &
                       - sum(graze_phy(jdia + i - 1, :)))
            if (candidate < 0.0_rk) then
               phy_mask(i) = 0.0_rk
               resp_scale_c(i) = 0.0_rk
               graze_phy(jdia + i - 1, :) = 0.0_rk
            end if

            candidate = phy_fe(i) + dt_days * (growth_fe(i) * scale_fe - resp_fe(i) &
                       - sum(graze_phy(jdia + i - 1, :)) * phy_fe(i) / (phy_c(i) + rtrn))
            if (candidate < 0.0_rk) then
               phy_mask(i) = 0.0_rk
               resp_scale_fe(i) = 0.0_rk
               graze_phy(jdia + i - 1, :) = 0.0_rk
            end if

            candidate = phy_ch(i) + dt_days * (growth_chl(i) * scale_fe - resp_chl(i) &
                       - sum(graze_phy(jdia + i - 1, :)) * phy_ch(i) / (phy_c(i) + rtrn))
            if (candidate < 0.0_rk) then
               phy_mask(i) = 0.0_rk
               resp_scale_chl(i) = 0.0_rk
               graze_phy(jdia + i - 1, :) = 0.0_rk
            end if
         end do

         ! Zoo, DOC, bacteria and particulate C/N/Fe form one coupled donor
         ! problem. Particle masks change predator growth and fecal/DOC
         ! production, while particulate remineralisation changes bacterial
         ! growth. Monotone iteration keeps every test on one final route set.
         do j = 1, nzoo
            zoo_loss(j) = zoo_res_raw(j) + zoo_tor_raw(j) &
                        + sum(graze_phy(jpro + j - 1, :))
         end do
         phy_doc_source = sum(docphy) * scale_phy_doc
         doc_demand = remdoc + xaggdoc + xaggdoc2
         bac_loss = resbac + sum(graze_phy(jbac, :))
         pom_loss(1) = rempoc + xagg + sum(graze_phy(jpoc, :))
         pom_loss(2) = remgoc + sum(graze_phy(jgoc, :))
         pom_loss(3) = remhoc + sum(graze_phy(jhoc, :))

         zoo_scale = 1.0_rk
         scale_doc = 1.0_rk
         scale_bac = 1.0_rk
         scale_pom_c = 1.0_rk
         scale_gon = 1.0_rk
         scale_pom_fe = 1.0_rk
         do iteration = 1, 256
            old_scales = zoo_scale
            old_doc = scale_doc
            old_bac = scale_bac
            old_pom_c = scale_pom_c
            old_gon = scale_gon
            old_pom_fe = scale_pom_fe

            graze_zoo = graze_phy
            do j = 1, nzoo
               graze_zoo(jpro + j - 1, :) = graze_phy(jpro + j - 1, :) * zoo_scale(j)
               zoo_res_final(j) = zoo_res_raw(j) * zoo_scale(j)
               zoo_tor_final(j) = zoo_tor_raw(j) * zoo_scale(j)
            end do

            graze_final = graze_zoo
            graze_final(jbac, :) = graze_zoo(jbac, :) * scale_bac
            do i = 1, npom
               graze_final(i, :) = graze_final(i, :) * scale_pom_c(i) * scale_pom_fe(i)
            end do
            graze_final(jgoc, :) = graze_final(jgoc, :) * scale_gon
            zoo_doc_source = 0.0_rk
            pom_fecal = 0.0_rk
            pom_fecal_fe = 0.0_rk
            pom_mort = 0.0_rk
            pom_mort_fe = 0.0_rk
            do j = 1, nzoo
               call derive_zoo_partition(graze_final(:, j), food_fe_ratio(:, j), zoo_res_final(j), &
                  zoo_ggezoo(j), zoo_unazoo(j), zoo_ferat3(j), self%ln_fecap_ratio, self%ln_resadd, &
                  grazoc_final(j), grazof_final(j), &
                  mgezoo_final, zoo_growth(j), grapoc_final(j), grarem_final(j), grafer_final(j))
               zoo_doc_source = zoo_doc_source + grarem_final(j) * (1.0_rk - zoo_sigzoo(j))
               pom_fecal(fecal_class(j)) = pom_fecal(fecal_class(j)) + grapoc_final(j)
               if (grazoc_final(j) > rtrn) then
                  fec_fe_final = grapoc_final(j) * grazof_final(j) / grazoc_final(j)
               else
                  fec_fe_final = grapoc_final(j) * zoo_ferat3(j)
               end if
               pom_fecal_fe(fecal_class(j)) = pom_fecal_fe(fecal_class(j)) + fec_fe_final
               pom_mort(fecal_class(j)) = pom_mort(fecal_class(j)) + zoo_tor_final(j)
               pom_mort_fe(fecal_class(j)) = pom_mort_fe(fecal_class(j)) + zoo_tor_final(j) * zoo_ferat3(j)
               available = max(0.0_rk, (zoo_c(j) - zoo_floor) / dt_days + zoo_growth(j))
               zoo_scale(j) = min(zoo_scale(j), bounded_scale(zoo_loss(j), available))
            end do

            remdoc_final = remdoc * scale_doc
            rempoc_final = rempoc * scale_pom_c(1)
            remgoc_final = remgoc * scale_pom_c(2)
            remhoc_final = remhoc * scale_pom_c(3)
            bac_growth_final = bactge * (remdoc_final + rempoc_final + remgoc_final + remhoc_final)
            available = max(0.0_rk, (bac - bac_floor) / dt_days + bac_growth_final)
            scale_bac = min(scale_bac, bounded_scale(bac_loss, available))

            resbac_final = resbac * scale_bac
            available = max(0.0_rk, (doc - doc_floor) / dt_days + phy_doc_source &
                       + zoo_doc_source + resbac_final / 3.0_rk)
            scale_doc = min(scale_doc, bounded_scale(doc_demand, available))
            xagg_final = xagg * scale_pom_c(1)
            xaggdoc_final = xaggdoc * scale_doc
            xaggdoc2_final = xaggdoc2 * scale_doc
            pom_source(1) = xaggdoc_final + resbac_final / 3.0_rk + pom_fecal(1) + pom_mort(1)
            pom_source(2) = xagg_final + xaggdoc2_final + pom_fecal(2) + pom_mort(2)
            pom_source(3) = pom_fecal(3) + pom_mort(3)

            ! Preserve the original binary small/large-carbon checks. Huge
            ! particles retain the original gradual 1e-10 donor floor.
            if (pom_c(1) + dt_days * (pom_source(1) - pom_loss(1)) < 0.0_rk) &
               scale_pom_c(1) = 0.0_rk
            if (pom_c(2) + dt_days * (pom_source(2) - pom_loss(2)) < 0.0_rk) &
               scale_pom_c(2) = 0.0_rk
            available = max(0.0_rk, (pom_c(3) - pom_floor(3)) / dt_days + pom_source(3))
            scale_pom_c(3) = min(scale_pom_c(3), bounded_scale(pom_loss(3), available))

            remgon_final = remgon * scale_pom_c(2) * scale_gon
            gon_source = (xagg_final + xaggdoc2_final + pom_fecal(2) + pom_mort(2)) * redfield_nc
            gon_loss = remgon_final + sum(graze_final(jgoc, :)) * redfield_nc
            if (gon + dt_days * (gon_source - gon_loss) < 0.0_rk) scale_gon = 0.0_rk

            remsfe_final = remsfe * scale_pom_fe(1)
            rembfe_final = rembfe * scale_pom_fe(2)
            remufe_final = remufe * scale_pom_fe(3)
            xaggfe_final = xaggfe * scale_pom_fe(1)
            pom_fe_source(1) = pom_fecal_fe(1) + pom_mort_fe(1)
            pom_fe_source(2) = xaggfe_final + pom_fecal_fe(2) + pom_mort_fe(2)
            pom_fe_source(3) = pom_fecal_fe(3) + pom_mort_fe(3)
            pom_fe_loss(1) = remsfe_final + xaggfe_final &
                           + sum(graze_final(jpoc, :) * food_fe_ratio(jpoc, :))
            pom_fe_loss(2) = rembfe_final &
                           + sum(graze_final(jgoc, :) * food_fe_ratio(jgoc, :))
            pom_fe_loss(3) = remufe_final &
                           + sum(graze_final(jhoc, :) * food_fe_ratio(jhoc, :))
            if (pom_fe(1) + dt_days * (iron_external(1) + pom_fe_source(1) &
               - pom_fe_loss(1)) < 0.0_rk) scale_pom_fe(1) = 0.0_rk
            if (pom_fe(2) + dt_days * (iron_external(2) + pom_fe_source(2) &
               - pom_fe_loss(2)) < 0.0_rk) scale_pom_fe(2) = 0.0_rk
            available = max(0.0_rk, (pom_fe(3) - pom_fe_floor(3)) / dt_days &
                      + iron_external(3) + pom_fe_source(3))
            scale_pom_fe(3) = min(scale_pom_fe(3), scale_pom_fe(3) &
                                * bounded_scale(pom_fe_loss(3), available))

            candidate = maxval(abs(zoo_scale - old_scales))
            candidate = max(candidate, maxval(abs(scale_pom_c - old_pom_c)))
            candidate = max(candidate, maxval(abs(scale_pom_fe - old_pom_fe)))
            candidate = max(candidate, abs(scale_gon - old_gon))
            candidate = max(candidate, abs(scale_doc - old_doc), abs(scale_bac - old_bac))
            if (candidate < 1.0e-13_rk) exit
         end do

         remdoc_final = remdoc * scale_doc
         rempoc_final = rempoc * scale_pom_c(1)
         remgoc_final = remgoc * scale_pom_c(2)
         remhoc_final = remhoc * scale_pom_c(3)
         remgon_final = remgon * scale_pom_c(2) * scale_gon
         remsfe_final = remsfe * scale_pom_fe(1)
         rembfe_final = rembfe * scale_pom_fe(2)
         remufe_final = remufe * scale_pom_fe(3)
         xagg_final = xagg * scale_pom_c(1)
         xaggfe_final = xaggfe * scale_pom_fe(1)
         xaggdoc_final = xaggdoc * scale_doc
         xaggdoc2_final = xaggdoc2 * scale_doc
         resbac_final = resbac * scale_bac
         graze_zoo = graze_phy
         do j = 1, nzoo
            graze_zoo(jpro + j - 1, :) = graze_phy(jpro + j - 1, :) * zoo_scale(j)
            zoo_res_final(j) = zoo_res_raw(j) * zoo_scale(j)
            zoo_tor_final(j) = zoo_tor_raw(j) * zoo_scale(j)
         end do
         graze_final = graze_zoo
         graze_final(jbac, :) = graze_zoo(jbac, :) * scale_bac
         do i = 1, npom
            graze_final(i, :) = graze_final(i, :) * scale_pom_c(i) * scale_pom_fe(i)
         end do
         graze_final(jgoc, :) = graze_final(jgoc, :) * scale_gon
         pom_fecal = 0.0_rk
         pom_fecal_fe = 0.0_rk
         pom_mort = 0.0_rk
         pom_mort_fe = 0.0_rk
         do j = 1, nzoo
            call derive_zoo_partition(graze_final(:, j), food_fe_ratio(:, j), zoo_res_final(j), &
               zoo_ggezoo(j), zoo_unazoo(j), zoo_ferat3(j), self%ln_fecap_ratio, self%ln_resadd, &
               grazoc_final(j), grazof_final(j), &
               mgezoo_final, growth_final(j), grapoc_final(j), grarem_final(j), grafer_final(j))
            pom_fecal(fecal_class(j)) = pom_fecal(fecal_class(j)) + grapoc_final(j)
            if (grazoc_final(j) > rtrn) then
               fec_fe_final = grapoc_final(j) * grazof_final(j) / grazoc_final(j)
            else
               fec_fe_final = grapoc_final(j) * zoo_ferat3(j)
            end if
            pom_fecal_fe(fecal_class(j)) = pom_fecal_fe(fecal_class(j)) + fec_fe_final
            pom_mort(fecal_class(j)) = pom_mort(fecal_class(j)) + zoo_tor_final(j)
            pom_mort_fe(fecal_class(j)) = pom_mort_fe(fecal_class(j)) + zoo_tor_final(j) * zoo_ferat3(j)
         end do
         local_pom_c(1) = xaggdoc_final + resbac_final / 3.0_rk + pom_fecal(1) + pom_mort(1) &
                        - rempoc_final - xagg_final - sum(graze_final(jpoc, :))
         local_pom_c(2) = xagg_final + xaggdoc2_final + pom_fecal(2) + pom_mort(2) &
                        - remgoc_final - sum(graze_final(jgoc, :))
         local_pom_c(3) = pom_fecal(3) + pom_mort(3) &
                        - remhoc_final - sum(graze_final(jhoc, :))
         local_gon = (xagg_final + xaggdoc2_final + pom_fecal(2) + pom_mort(2)) * redfield_nc &
                   - remgon_final - sum(graze_final(jgoc, :)) * redfield_nc
         local_pom_fe(1) = iron_external(1) + pom_fecal_fe(1) + pom_mort_fe(1) - remsfe_final &
                         - xaggfe_final &
                         - sum(graze_final(jpoc, :) * food_fe_ratio(jpoc, :))
         local_pom_fe(2) = iron_external(2) + xaggfe_final + pom_fecal_fe(2) + pom_mort_fe(2) &
                         - rembfe_final &
                         - sum(graze_final(jgoc, :) * food_fe_ratio(jgoc, :))
         local_pom_fe(3) = iron_external(3) + pom_fecal_fe(3) &
                         + pom_mort_fe(3) - remufe_final &
                         - sum(graze_final(jhoc, :) * food_fe_ratio(jhoc, :))

         ! Couple dissolved Si, diatom BSi and sinking DSi monotonically: DSi
         ! protection can reduce the dissolution source used by the SIL check.
         bsi_loss_raw = dia_bsi_resp_loss &
                      + sum(graze_raw(jdia, :)) * dia_si / (phy_c(1) + rtrn)
         scale_sil = 1.0_rk
         scale_bsi = 1.0_rk
         scale_dsi = 1.0_rk
         do iteration = 1, 256
            old_sil = scale_sil
            old_bsi = scale_bsi
            old_dsi = scale_dsi
            si_remin_final = si_remin * scale_dsi
            available = max(0.0_rk, (sil - sil_floor) / dt_days + si_remin_final)
            scale_sil = min(scale_sil, &
               bounded_scale(dia_si_uptake * scale_carbon, available))
            si_uptake_final = dia_si_uptake * scale_carbon * scale_sil
            bsi_loss_unchecked = dia_bsi_resp_loss * resp_scale_c(1) &
                               + sum(graze_final(jdia, :)) * dia_si / (phy_c(1) + rtrn)
            if (dia_si + dt_days * (si_uptake_final - bsi_loss_unchecked) < 0.0_rk) &
               scale_bsi = 0.0_rk
            bsi_loss_final = bsi_loss_unchecked * scale_bsi
            available = max(0.0_rk, (dsi - dsi_floor) / dt_days + bsi_loss_final)
            scale_dsi = min(scale_dsi, bounded_scale(si_remin, available))
            if (max(abs(scale_sil - old_sil), abs(scale_bsi - old_bsi), &
               abs(scale_dsi - old_dsi)) < 1.0e-13_rk) exit
         end do
         si_remin_final = si_remin * scale_dsi
         si_uptake_final = dia_si_uptake * scale_carbon * scale_sil
         bsi_loss_unchecked = dia_bsi_resp_loss * resp_scale_c(1) &
                            + sum(graze_final(jdia, :)) * dia_si / (phy_c(1) + rtrn)
         bsi_loss_final = bsi_loss_unchecked * scale_bsi
         local_dsi = bsi_loss_final - si_remin_final

         cal_source = (1.0_rk - coc_discal) * coc_loscal_resp * resp_scale_c(jcoc_phy)
         ara_source = 0.0_rk
         do j = 1, nzoo
            cal_source = cal_source + (1.0_rk - zoo_discal(j)) * zoo_coccal(j) &
                       * graze_final(jcoc, j)
            ara_source = ara_source + (1.0_rk - zoo_disara(j)) * zoo_pteara(j) &
                       * graze_final(jpte, j)
         end do
         ara_source = ara_source + (1.0_rk - zoo_disara(jpte_zoo)) &
                    * zoo_pteara(jpte_zoo) * (zoo_res_final(jpte_zoo) + zoo_tor_final(jpte_zoo))
         scale_cal = bounded_scale(cal_diss, max(0.0_rk, cal / dt_days + cal_source))
         scale_ara = bounded_scale(ara_diss, max(0.0_rk, ara / dt_days + ara_source))
         cal_diss_final = cal_diss * scale_cal
         ara_diss_final = ara_diss * scale_ara
         local_cal = cal_source - cal_diss_final
         local_ara = ara_source - ara_diss_final

         ! Phase A production corrections.
         delta_c = growth_c * (scale_carbon - 1.0_rk)
         delta_fe = growth_fe * (scale_fe - 1.0_rk)
         delta_chl = growth_chl * (scale_fe - 1.0_rk)
         delta_doc = docphy * (scale_phy_doc - 1.0_rk)
         delta_prod = delta_c + delta_doc
         delta_prcaca = coc_prcaca * (scale_carbon - 1.0_rk)
         delta_fix_o2 = delta_prod(jfix) * redfield_nc &
                      * (1.0_rk - fix_fraction(jfix)) * 1.25_rk

         ! running totals for Phase D
         din_correction = -sum(delta_prod * fix_fraction) * redfield_nc
         denitr_final = 0.0_rk
         if (scale_carbon < 1.0_rk .or. scale_fe < 1.0_rk) then
            do i = 1, npft
               _ADD_SOURCE_(self%id_phy_c(i), delta_c(i) / rday)
               _ADD_SOURCE_(self%id_phy_fe(i), delta_fe(i) / rday)
               _ADD_SOURCE_(self%id_phy_ch(i), delta_chl(i) / rday)
            end do
            _ADD_SOURCE_(self%id_din, din_correction / rday)
            _ADD_SOURCE_(self%id_po4, -sum(delta_prod) * redfield_pc / rday)
            _ADD_SOURCE_(self%id_fer, -sum(delta_fe) / rday)
            _ADD_SOURCE_(self%id_doc, sum(delta_doc) / rday)
            _ADD_SOURCE_(self%id_dic, (-sum(delta_prod) - delta_prcaca) / rday)
            _ADD_SOURCE_(self%id_oxy, (rato2c * sum(delta_prod) - delta_fix_o2) / rday)
            _ADD_SOURCE_(self%id_tal, (alknut * sum(delta_prod) - 2.0_rk * delta_prcaca) / rday)
         end if

         ! Phytoplankton respiration corrections, including calcite carried by coc.
         do i = 1, npft
            dresp_c = resp_c(i) * (resp_scale_c(i) - 1.0_rk)
            dresp_fe = resp_fe(i) * (resp_scale_fe(i) - 1.0_rk)
            dresp_chl = resp_chl(i) * (resp_scale_chl(i) - 1.0_rk)
            if (resp_c(i) > rtrn) then
               denitr_rate = max(0.0_rk, redfield_nc - phy_din_nonprod(i) / resp_c(i))
            else
               denitr_rate = 0.0_rk
            end if
            denitr_final = denitr_final + denitr_rate * (resp_c(i) + dresp_c)
            if (dresp_c == 0.0_rk .and. dresp_fe == 0.0_rk .and. dresp_chl == 0.0_rk) cycle
            aerobic_frac = 1.0_rk - min(max(denitr_rate / (0.8_rk * rato2c), 0.0_rk), 1.0_rk)

            _ADD_SOURCE_(self%id_phy_c(i), -dresp_c / rday)
            _ADD_SOURCE_(self%id_phy_fe(i), -dresp_fe / rday)
            _ADD_SOURCE_(self%id_phy_ch(i), -dresp_chl / rday)
            din_correction = din_correction + dresp_c * (redfield_nc - denitr_rate)
            _ADD_SOURCE_(self%id_din, dresp_c * (redfield_nc - denitr_rate) / rday)
            _ADD_SOURCE_(self%id_po4, dresp_c * redfield_pc / rday)
            _ADD_SOURCE_(self%id_fer, dresp_fe / rday)
            _ADD_SOURCE_(self%id_dic, dresp_c / rday)
            _ADD_SOURCE_(self%id_oxy, -rato2c * aerobic_frac * dresp_c / rday)
            _ADD_SOURCE_(self%id_tal, (-alknut + denitr_rate) * dresp_c / rday)
         end do

         dloscal = coc_loscal_resp * (resp_scale_c(jcoc_phy) - 1.0_rk)
         _ADD_SOURCE_(self%id_cal, (1.0_rk - coc_discal) * dloscal / rday)
         _ADD_SOURCE_(self%id_dic, coc_discal * dloscal / rday)
         _ADD_SOURCE_(self%id_tal, 2.0_rk * coc_discal * dloscal / rday)

         ! One paired Si correction covers uptake, BSi loss and DSi dissolution.
         delta_si_uptake = si_uptake_final - dia_si_uptake
         delta_bsi_loss = bsi_loss_final - bsi_loss_raw
         delta_si_remin = si_remin_final - si_remin
         _ADD_SOURCE_(self%id_dia_si, (delta_si_uptake - delta_bsi_loss) / rday)
         _ADD_SOURCE_(self%id_sil, (-delta_si_uptake + delta_si_remin) / rday)
         _ADD_SOURCE_(self%id_dsi, (delta_bsi_loss - delta_si_remin) / rday)

         delta_cal_diss = cal_diss_final - cal_diss
         delta_ara_diss = ara_diss_final - ara_diss
         _ADD_SOURCE_(self%id_cal, -delta_cal_diss / rday)
         _ADD_SOURCE_(self%id_ara, -delta_ara_diss / rday)
         _ADD_SOURCE_(self%id_dic, (delta_cal_diss + delta_ara_diss) / rday)
         _ADD_SOURCE_(self%id_tal, 2.0_rk * (delta_cal_diss + delta_ara_diss) / rday)

         ! Replay every zoo route with the final primitive grazing and loss rates.
         do j = 1, nzoo
            grazoc_raw = zoo_grazoc_raw(j)
            grazof_raw = zoo_grazof_raw(j)
            growth_raw = zoo_mgezoo_raw(j) * grazoc_raw
            grapoc_raw = grazoc_raw * zoo_unazoo(j)
            grarem_raw = grazoc_raw * (1.0_rk - zoo_mgezoo_raw(j) - zoo_unazoo(j))
            grafer_raw = grazof_raw * (1.0_rk - zoo_unazoo(j)) - zoo_ferat3(j) * growth_raw

            raw_regen = zoo_res_raw(j) + zoo_sigzoo(j) * grarem_raw
            final_regen = zoo_res_final(j) + zoo_sigzoo(j) * grarem_final(j)
            dregen = final_regen - raw_regen
            if (raw_regen > rtrn) then
               denitr_rate = max(0.0_rk, redfield_nc - zoo_din_nonprod(j) / raw_regen)
            else
               denitr_rate = 0.0_rk
            end if
            ! nothing this predator eats or loses was limited: only its share of Phase D is left
            if (zoo_scale(j) == 1.0_rk .and. all(graze_final(:, j) == graze_raw(:, j))) then
               denitr_final = denitr_final + denitr_rate * raw_regen
               cycle
            end if

            dgrowth = growth_final(j) - growth_raw
            dres = zoo_res_final(j) - zoo_res_raw(j)
            dtor = zoo_tor_final(j) - zoo_tor_raw(j)
            dgrapoc = grapoc_final(j) - grapoc_raw
            dgrarem = grarem_final(j) - grarem_raw
            dgrafer = grafer_final(j) - grafer_raw

            _ADD_SOURCE_(self%id_zoo_c(j), (dgrowth - dres - dtor) / rday)
            do i = 1, nfood
               dgraze = graze_final(i, j) - graze_raw(i, j)
               if (dgraze == 0.0_rk) cycle
               select case (i)
               case (jpoc:jhoc)
                  _ADD_SOURCE_(self%id_pom_c(i), -dgraze / rday)
                  _ADD_SOURCE_(self%id_pom_fe(i), -dgraze * food_fe_ratio(i, j) / rday)
               case (jbac)
                  _ADD_SOURCE_(self%id_bac, -dgraze / rday)
               case (jpro:jcru)
                  _ADD_SOURCE_(self%id_zoo_c(i - jpro + 1), -dgraze / rday)
               case (jdia:jfix_food)
                  k = i - jdia + 1
                  _ADD_SOURCE_(self%id_phy_c(k), -dgraze / rday)
                  _ADD_SOURCE_(self%id_phy_fe(k), -dgraze * food_fe_ratio(i, j) / rday)
                  candidate = -dgraze * phy_ch(k) / (phy_c(k) + rtrn)
                  _ADD_SOURCE_(self%id_phy_ch(k), candidate / rday)
               end select
            end do

            dgraze = graze_final(jgoc, j) - graze_raw(jgoc, j)
            _ADD_SOURCE_(self%id_gon, -dgraze * redfield_nc / rday)

            if (grazoc_raw > rtrn) then
               fec_fe_raw = grapoc_raw * grazof_raw / grazoc_raw
            else
               fec_fe_raw = grapoc_raw * zoo_ferat3(j)
            end if
            if (grazoc_final(j) > rtrn) then
               fec_fe_final = grapoc_final(j) * grazof_final(j) / grazoc_final(j)
            else
               fec_fe_final = grapoc_final(j) * zoo_ferat3(j)
            end if
            ifec = fecal_class(j)
            _ADD_SOURCE_(self%id_pom_c(ifec), dgrapoc / rday)
            _ADD_SOURCE_(self%id_pom_fe(ifec), (fec_fe_final - fec_fe_raw) / rday)
            if (ifec == 2) _ADD_SOURCE_(self%id_gon, (dgrapoc + dtor) * redfield_nc / rday)
            _ADD_SOURCE_(self%id_pom_c(ifec), dtor / rday)
            _ADD_SOURCE_(self%id_pom_fe(ifec), dtor * zoo_ferat3(j) / rday)

            aerobic_frac = 1.0_rk - min(max(denitr_rate / (0.8_rk * rato2c), 0.0_rk), 1.0_rk)

            _ADD_SOURCE_(self%id_dic, dregen / rday)
            _ADD_SOURCE_(self%id_doc, dgrarem * (1.0_rk - zoo_sigzoo(j)) / rday)
            din_correction = din_correction + dregen * (redfield_nc - denitr_rate)
            denitr_final = denitr_final + denitr_rate * final_regen
            _ADD_SOURCE_(self%id_din, dregen * (redfield_nc - denitr_rate) / rday)
            _ADD_SOURCE_(self%id_po4, dregen * redfield_pc / rday)
            _ADD_SOURCE_(self%id_oxy, -rato2c * aerobic_frac * dregen / rday)
            _ADD_SOURCE_(self%id_tal, (-alknut + denitr_rate) * dregen / rday)
            _ADD_SOURCE_(self%id_fer, (dgrafer + dres * zoo_ferat3(j)) / rday)

            dgraze = graze_final(jcoc, j) - graze_raw(jcoc, j)
            dcalc = zoo_coccal(j) * dgraze
            _ADD_SOURCE_(self%id_cal, (1.0_rk - zoo_discal(j)) * dcalc / rday)
            _ADD_SOURCE_(self%id_dic, zoo_discal(j) * dcalc / rday)
            _ADD_SOURCE_(self%id_tal, 2.0_rk * zoo_discal(j) * dcalc / rday)

            dgraze = graze_final(jpte, j) - graze_raw(jpte, j)
            darag = zoo_pteara(j) * dgraze
            _ADD_SOURCE_(self%id_ara, (1.0_rk - zoo_disara(j)) * darag / rday)
            _ADD_SOURCE_(self%id_dic, zoo_disara(j) * darag / rday)
            _ADD_SOURCE_(self%id_tal, 2.0_rk * zoo_disara(j) * darag / rday)

            if (j == jpte_zoo) then
               dproara = zoo_pteara(j) * dgrowth
               dlosara = zoo_pteara(j) * (dres + dtor)
               _ADD_SOURCE_(self%id_dic, (-dproara + zoo_disara(j) * dlosara) / rday)
               candidate = -2.0_rk * dproara + 2.0_rk * zoo_disara(j) * dlosara
               _ADD_SOURCE_(self%id_tal, candidate / rday)
               _ADD_SOURCE_(self%id_ara, (1.0_rk - zoo_disara(j)) * dlosara / rday)
            end if
         end do

         ! Aggregation corrections, replayed from raw to the ultimate DOC and
         ! small-particle donor scales.
         candidate = -(xaggdoc_final - xaggdoc) - (xaggdoc2_final - xaggdoc2)
         _ADD_SOURCE_(self%id_doc, candidate / rday)
         _ADD_SOURCE_(self%id_pom_c(1), (xaggdoc_final - xaggdoc) / rday)
         _ADD_SOURCE_(self%id_pom_c(2), (xaggdoc2_final - xaggdoc2) / rday)
         _ADD_SOURCE_(self%id_gon, (xaggdoc2_final - xaggdoc2) * redfield_nc / rday)
         delta_xagg = xagg_final - xagg
         _ADD_SOURCE_(self%id_pom_c(1), -delta_xagg / rday)
         _ADD_SOURCE_(self%id_pom_c(2), delta_xagg / rday)
         _ADD_SOURCE_(self%id_gon, delta_xagg * redfield_nc / rday)
         delta_xaggfe = xaggfe_final - xaggfe
         _ADD_SOURCE_(self%id_pom_fe(1), -delta_xaggfe / rday)
         _ADD_SOURCE_(self%id_pom_fe(2), delta_xaggfe / rday)

         ! Bacterial substrate uptake and respiration correction. Primitive
         ! rates stay paired; no dissolved or particulate pool is clipped
         ! independently here.
         bac_growth_raw = bactge * (remdoc + rempoc + remgoc + remhoc)
         bac_growth_final = bactge * (remdoc_final + rempoc_final + remgoc_final + remhoc_final)
         organic_raw = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk
         organic_final = (1.0_rk - bactge) * &
                       (remdoc_final + rempoc_final + remgoc_final + remhoc_final) &
                       + resbac_final / 3.0_rk
         if (organic_raw > rtrn) then
            denitr_rate = max(0.0_rk, bac_denitr / organic_raw)
         else
            denitr_rate = 0.0_rk
         end if
         aerobic_frac = 1.0_rk - min(max(denitr_rate / (0.8_rk * rato2c), 0.0_rk), 1.0_rk)

         delta_remdoc = remdoc_final - remdoc
         delta_rempoc = rempoc_final - rempoc
         delta_remgoc = remgoc_final - remgoc
         delta_remhoc = remhoc_final - remhoc
         delta_remgon = remgon_final - remgon
         delta_remsfe = remsfe_final - remsfe
         delta_rembfe = rembfe_final - rembfe
         delta_remufe = remufe_final - remufe
         delta_resbac = resbac_final - resbac
         dbac_growth = bac_growth_final - bac_growth_raw
         dorganic = organic_final - organic_raw
         dconsump = dorganic - delta_remgoc + delta_remgon / redfield_nc
         dbac = dbac_growth - delta_resbac

         _ADD_SOURCE_(self%id_bac, dbac / rday)
         _ADD_SOURCE_(self%id_doc, (-delta_remdoc + delta_resbac / 3.0_rk) / rday)
         _ADD_SOURCE_(self%id_pom_c(1), (-delta_rempoc + delta_resbac / 3.0_rk) / rday)
         _ADD_SOURCE_(self%id_pom_c(2), -delta_remgoc / rday)
         _ADD_SOURCE_(self%id_pom_c(3), -delta_remhoc / rday)
         _ADD_SOURCE_(self%id_gon, -delta_remgon / rday)
         _ADD_SOURCE_(self%id_pom_fe(1), -delta_remsfe / rday)
         _ADD_SOURCE_(self%id_pom_fe(2), -delta_rembfe / rday)
         _ADD_SOURCE_(self%id_pom_fe(3), -delta_remufe / rday)
         _ADD_SOURCE_(self%id_dic, dorganic / rday)
         candidate = dconsump * redfield_nc - denitr_rate * dorganic
         din_correction = din_correction + candidate
         denitr_final = denitr_final + denitr_rate * organic_final
         _ADD_SOURCE_(self%id_din, candidate / rday)
         _ADD_SOURCE_(self%id_po4, dorganic * redfield_pc / rday)
         _ADD_SOURCE_(self%id_oxy, -rato2c * aerobic_frac * dorganic / rday)
         _ADD_SOURCE_(self%id_tal, (-alknut + denitr_rate) * dorganic / rday)
         ! PlankTOM c8a5bfd: Fe remineralisation removed by the particle donor
         ! checks must also be removed from dissolved regeneration. Include
         ! the implicit Fe changes from bacterial growth and respiration.
         candidate = -dbac * bac_ferat3 + delta_remsfe + delta_rembfe + delta_remufe
         _ADD_SOURCE_(self%id_fer, candidate / rday)

         ! Phase D: denitrification may use only the DIN left after every other
         ! process. Without O2 or nitrate the rest of the respiration still runs,
         ! as if through an oxidant the model does not carry (sulfate), so the cut
         ! returns only the nitrate and its alkalinity credit. NEMO PlankTOM
         ! (bgcnul.F90:120-143) stops all respiration instead.
         candidate = -(din - din_floor) / dt_days - (din_nonproduction &
                     - sum((growth_c + docphy) * fix_fraction) * redfield_nc + din_correction)
         denitr_cut = min(denitr_final, max(candidate, 0.0_rk))
         _ADD_SOURCE_(self%id_din, denitr_cut / rday)
         _ADD_SOURCE_(self%id_tal, -denitr_cut / rday)

         _SET_DIAGNOSTIC_(self%id_scale_po4, scale_po4)
         _SET_DIAGNOSTIC_(self%id_scale_din, scale_din)
         _SET_DIAGNOSTIC_(self%id_scale_denit, 1.0_rk - denitr_cut / max(denitr_final, rtrn))
         _SET_DIAGNOSTIC_(self%id_scale_fe, scale_fe)
         _SET_DIAGNOSTIC_(self%id_scale_sil, scale_sil)
         _SET_DIAGNOSTIC_(self%id_scale_bsi, scale_bsi)
         do i = 1, npft
            _SET_DIAGNOSTIC_(self%id_scale_phy(i), phy_mask(i))
         end do
         do j = 1, nzoo
            _SET_DIAGNOSTIC_(self%id_scale_zoo(j), zoo_scale(j))
         end do
         do i = 1, npom
            _SET_DIAGNOSTIC_(self%id_scale_pom_c(i), scale_pom_c(i))
            _SET_DIAGNOSTIC_(self%id_local_pom_c(i), local_pom_c(i))
            _SET_DIAGNOSTIC_(self%id_scale_pom_fe(i), scale_pom_fe(i))
            _SET_DIAGNOSTIC_(self%id_local_pom_fe(i), local_pom_fe(i))
         end do
         _SET_DIAGNOSTIC_(self%id_scale_gon, scale_gon)
         _SET_DIAGNOSTIC_(self%id_scale_dsi, scale_dsi)
         _SET_DIAGNOSTIC_(self%id_scale_cal, scale_cal)
         _SET_DIAGNOSTIC_(self%id_scale_ara, scale_ara)
         _SET_DIAGNOSTIC_(self%id_local_gon, local_gon)
         _SET_DIAGNOSTIC_(self%id_local_dsi, local_dsi)
         _SET_DIAGNOSTIC_(self%id_local_cal, local_cal)
         _SET_DIAGNOSTIC_(self%id_local_ara, local_ara)
         _SET_DIAGNOSTIC_(self%id_scale_doc, scale_doc)
         _SET_DIAGNOSTIC_(self%id_scale_bac, scale_bac)
      _LOOP_END_
   end subroutine do

   pure subroutine derive_zoo_partition(graze, fec_ratio, reszoo, ggezoo, unazoo, ferat3, fecap_ratio, resadd, &
      grazoc, grazof, mgezoo, growth, grapoc, grarem, grafer)
      real(rk), intent(in)  :: graze(nfood), fec_ratio(nfood)
      real(rk), intent(in)  :: reszoo, ggezoo, unazoo, ferat3
      logical,  intent(in)  :: fecap_ratio, resadd
      real(rk), intent(out) :: grazoc, grazof, mgezoo, growth, grapoc, grarem, grafer

      grazoc = sum(graze)
      grazof = sum(graze * fec_ratio)
      if (resadd) then
         mgezoo = min(1.0_rk - unazoo, ggezoo)
      else
         mgezoo = min(1.0_rk - unazoo, ggezoo + reszoo / (grazoc + rtrn))
      end if
      if (fecap_ratio) then
         ! same form as the zooplankton with ln_fecap_ratio: food Fe:C against ferat3
         mgezoo = min(mgezoo, grazof * (1.0_rk - unazoo) / max(max(grazoc, rtrn) * ferat3, tiny(1.0_rk)))
      else
         mgezoo = min(mgezoo, &
            grazof * (1.0_rk - unazoo) / max(grazoc * ferat3, minfer))
      end if
      mgezoo = max(mgezoo, 0.0_rk)
      growth = mgezoo * grazoc
      grapoc = grazoc * unazoo
      grarem = grazoc * (1.0_rk - mgezoo - unazoo)
      grafer = grazof * (1.0_rk - unazoo) - ferat3 * growth
   end subroutine derive_zoo_partition

   pure real(rk) function bounded_scale(demand, available)
      real(rk), intent(in) :: demand, available

      bounded_scale = 1.0_rk
      if (demand > available .and. demand > 0.0_rk) &
         bounded_scale = min(max(available / demand, 0.0_rk), 1.0_rk)
   end function bounded_scale

end module uea_bgcnul
