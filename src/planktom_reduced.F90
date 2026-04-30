#include "fabm_driver.h"

module uea_planktom_reduced

   use fabm_types

   implicit none

   private

   integer,  parameter :: nzoo = 5, nphy = 6, npft = 12, nfood = 15
   real(rk), parameter :: rday = 86400.0_rk
   real(rk), parameter :: rtrn = 1.0e-15_rk
   real(rk), parameter :: minfer = 1.0e-15_rk
   real(rk), parameter :: deg_kelvin = 273.15_rk
   real(rk), parameter :: redfield_nc = 16.0_rk / 122.0_rk
   real(rk), parameter :: redfield_pc = 1.0_rk / 122.0_rk

   type, extends(type_base_model), public :: type_uea_planktom_reduced
      character(len=16) :: regime

      type (type_state_variable_id) :: id_din, id_po4, id_sil, id_fer
      type (type_state_variable_id) :: id_doc, id_poc, id_goc, id_hoc
      type (type_state_variable_id) :: id_sfe, id_bfe, id_ufe, id_dsi
      type (type_state_variable_id) :: id_bac
      type (type_state_variable_id) :: id_zoo(nzoo), id_phy(nphy), id_phy_fe(nphy)

      type (type_dependency_id) :: id_temp, id_par
      type (type_diagnostic_variable_id) :: id_gpp, id_diag_par, id_diag_temp
      type (type_diagnostic_variable_id) :: id_total_phy, id_total_zoo

      real(rk) :: default_temperature, default_par, immigration, iron_source
      real(rk) :: ferat3, oxygen

      integer  :: nn_morsqu, nn_sizzoo(nzoo)
      real(rk) :: rn_prfzoo(nfood, nzoo)
      real(rk) :: rn_ggezoo(nzoo), rn_sigzoo(nzoo), rn_unazoo(nzoo)
      real(rk) :: rn_grazoo(nzoo), rn_grkzoo(nzoo)
      real(rk) :: rn_reszoo(nzoo), rn_retzoo(nzoo)
      real(rk) :: rn_morgel, rn_morcru, rn_motgel, rn_motcru
      real(rk) :: rn_grabac, rn_ggebac, rn_ggtbac, rn_kmobac, rn_kmfbac
      real(rk) :: rn_resbac, rn_retbac, rn_rembac
      real(rk) :: rn_gbadoc, rn_gbapoc, rn_gbagoc, rn_gbahoc
      real(rk) :: rn_gramin, rn_holexp

      real(rk) :: rn_mutpft(npft), rn_mudpft(npft)
      real(rk) :: rn_mumpft(nphy), rn_resphy(nphy), rn_docphy(nphy), rn_domphy(nphy)
      real(rk) :: rn_kmnphy(nphy), rn_kmpphy(nphy), rn_kmfphy(nphy)
      real(rk) :: rn_qmaphy(nphy), rn_qmiphy(nphy), rn_qopphy(nphy), rn_rhfphy(nphy)
      real(rk) :: rn_alpphy(nphy), rn_thmphy(nphy)
      real(rk) :: rn_bsidia, rn_sildia, rn_munfix, rn_ferbsi, rn_silbsi, rn_kmsbsi
      real(rk) :: rn_remdsi, rn_retdsi, rn_readsi

   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom_reduced), intent(inout), target :: self
      integer,                    intent(in)            :: configunit

      integer :: i

      character(len=8), parameter :: zname(nzoo) = [character(len=8) :: 'pro', 'pte', 'mes', 'gel', 'cru']
      character(len=8), parameter :: pname(nphy) = [character(len=8) :: 'dia', 'mix', 'coc', 'pic', 'pha', 'fix']
      character(len=8), parameter :: pfename(nphy) = [character(len=8) :: 'fe_dia', 'fe_mix', 'fe_coc', 'fe_pic', 'fe_pha', 'fe_fix']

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
      call self%get_parameter(self%immigration, 'immigration', 'mol C L-1 d-1', &
         'small biological source that prevents permanent numerical extinction', default=1.0e-13_rk, minimum=0.0_rk)
      call self%get_parameter(self%iron_source, 'iron_source', 'mol Fe L-1 d-1', &
         'prescribed dissolved iron source, for example dust deposition in a box setup', default=0.0_rk)
      call self%get_parameter(self%oxygen, 'oxygen', 'mol O2 L-1', &
         'oxygen concentration used by bacterial remineralisation', default=200.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_holexp, 'rn_holexp', '', &
         'Holling exponent for zooplankton grazing', default=self%rn_holexp, minimum=0.0_rk)
      call self%get_parameter(self%nn_morsqu, 'nn_morsqu', '', &
         'closure switch for gelatinous and crustacean zooplankton mortality', default=self%nn_morsqu, minimum=0, maximum=1)

      call self%register_state_variable(self%id_din, 'din', 'mol N L-1', 'dissolved inorganic nitrogen', &
         initial_value=5.0e-6_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_po4, 'po4', 'mol P L-1', 'phosphate', &
         initial_value=0.4e-6_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sil, 'sil', 'mol Si L-1', 'silicate', &
         initial_value=5.0e-6_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron', &
         initial_value=0.5e-9_rk, minimum=0.0_rk)

      call self%register_state_variable(self%id_doc, 'doc', 'mol C L-1', 'dissolved organic carbon', &
         initial_value=50.0e-6_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_poc, 'poc', 'mol C L-1', 'small particulate organic carbon', &
         initial_value=0.5e-6_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_goc, 'goc', 'mol C L-1', 'large particulate organic carbon', &
         initial_value=0.1e-6_rk, vertical_movement=-10.0_rk / rday, minimum=0.0_rk)
      call self%register_state_variable(self%id_hoc, 'hoc', 'mol C L-1', 'huge particulate organic carbon', &
         initial_value=0.05e-6_rk, vertical_movement=-150.0_rk / rday, minimum=0.0_rk)
      call self%register_state_variable(self%id_sfe, 'sfe', 'mol Fe L-1', 'iron in small particulate organic matter', &
         initial_value=0.5e-6_rk * self%ferat3, minimum=0.0_rk)
      call self%register_state_variable(self%id_bfe, 'bfe', 'mol Fe L-1', 'iron in large particulate organic matter', &
         initial_value=0.1e-6_rk * self%ferat3, vertical_movement=-10.0_rk / rday, minimum=0.0_rk)
      call self%register_state_variable(self%id_ufe, 'ufe', 'mol Fe L-1', 'iron in huge particulate organic matter', &
         initial_value=0.05e-6_rk * self%ferat3, vertical_movement=-150.0_rk / rday, minimum=0.0_rk)
      call self%register_state_variable(self%id_dsi, 'dsi', 'mol Si L-1', 'detrital silicate', &
         initial_value=0.5e-6_rk, vertical_movement=-10.0_rk / rday, minimum=0.0_rk)

      call self%register_state_variable(self%id_bac, 'bac', 'mol C L-1', 'heterotrophic bacteria', &
         initial_value=0.5e-6_rk, minimum=0.0_rk)
      do i = 1, nzoo
         call self%register_state_variable(self%id_zoo(i), trim(zname(i)), 'mol C L-1', &
            trim(zname(i)) // ' zooplankton carbon', initial_value=0.05e-6_rk, minimum=0.0_rk)
      end do
      do i = 1, nphy
         call self%register_state_variable(self%id_phy(i), trim(pname(i)), 'mol C L-1', &
            trim(pname(i)) // ' phytoplankton carbon', initial_value=0.05e-6_rk, minimum=0.0_rk)
         call self%register_state_variable(self%id_phy_fe(i), trim(pfename(i)), 'mol Fe L-1', &
            'iron quota for ' // trim(pname(i)), initial_value=0.05e-6_rk * self%rn_qopphy(i), minimum=0.0_rk)
      end do

      call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_din, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_po4, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id_sil, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id_dsi, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_fer, scale_factor=1.0e9_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_sfe, scale_factor=1.0e9_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_bfe, scale_factor=1.0e9_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_ufe, scale_factor=1.0e9_rk)

      call add_carbon_pool(self, self%id_doc)
      call add_carbon_pool(self, self%id_poc)
      call add_carbon_pool(self, self%id_goc)
      call add_carbon_pool(self, self%id_hoc)
      call add_carbon_pool(self, self%id_bac)
      do i = 1, nzoo
         call add_carbon_pool(self, self%id_zoo(i))
      end do
      do i = 1, nphy
         call add_carbon_pool(self, self%id_phy(i))
         call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_phy_fe(i), scale_factor=1.0e9_rk)
      end do

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_par, standard_variables%downwelling_photosynthetic_radiative_flux, required=.false.)

      call self%register_diagnostic_variable(self%id_gpp, 'gpp', 'mol C L-1 d-1', 'gross primary production')
      call self%register_diagnostic_variable(self%id_diag_par, 'par', 'W m-2', 'photosynthetically active radiation')
      call self%register_diagnostic_variable(self%id_diag_temp, 'temp', 'degree_Celsius', 'temperature')
      call self%register_diagnostic_variable(self%id_total_phy, 'total_phyto', 'mol C L-1', 'total phytoplankton carbon')
      call self%register_diagnostic_variable(self%id_total_zoo, 'total_zoo', 'mol C L-1', 'total zooplankton carbon')
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_planktom_reduced), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer :: i, iz, ifood
      real(rk) :: din, po4, sil, fer, doc, poc, goc, hoc, sfe, bfe, ufe, dsi, bac
      real(rk) :: zoo(nzoo), phy(nphy), phy_fe(nphy)
      real(rk) :: temp, par
      real(rk) :: tgf(npft), xlim4(nphy), xlim5(nphy), xlim6(nphy), xlim3(nphy)
      real(rk) :: xlim2(nphy), xlim1(nphy), xlimpft(nphy), quota_fe(nphy)
      real(rk) :: pcmax(nphy), pctnut(nphy), perfrm(nphy), xlim8(nphy)
      real(rk) :: growth_c(nphy), growth_fe(nphy), docpro(nphy), docphy(nphy)
      real(rk) :: resphy_c(nphy), resphy_fe(nphy)
      real(rk) :: food(nfood), cmp_food(nfood), graze(nfood, nzoo)
      real(rk) :: denom, zprozoo, grazoc(nzoo), grazof(nzoo), fec_food(nfood)
      real(rk) :: reszoo_c(nzoo), mgezoo(nzoo), grapoc(nzoo), grarem(nzoo), grafer(nzoo)
      real(rk) :: compabio, cmp_gel, cmp_cru, torgel, torcru
      real(rk) :: o2fac, remik_doc, remik_part, denom_bac, remdoc, rempoc, remgoc, remhoc
      real(rk) :: remsfe, rembfe, remufe, bactge, demand_fe, avail_fe, resbac, ubafer, rbafer
      real(rk) :: consum_total, bac_growth, si_uptake, si_remin, dsi_remin_rate
      real(rk) :: silpot1, silpot2, ysopt, din_uptake, din_regen, po4_uptake, po4_regen
      real(rk) :: fe_uptake, fe_regen, grarem_doc, phy_grazed, fe_grazed
      real(rk) :: poc_grazed, goc_grazed, hoc_grazed, sfe_grazed, bfe_grazed, ufe_grazed
      real(rk) :: grapoc_to_poc, grapoc_to_goc, grapoc_to_hoc
      real(rk) :: sfe_in, bfe_in, ufe_in, z_grazed, dinlim_fix, fix_from_din
      real(rk) :: dy_din, dy_po4, dy_sil, dy_fer, dy_doc, dy_poc, dy_goc, dy_hoc
      real(rk) :: dy_sfe, dy_bfe, dy_ufe, dy_dsi, dy_bac
      real(rk) :: dy_zoo(nzoo), dy_phy(nphy), dy_phy_fe(nphy)

      _LOOP_BEGIN_

         _GET_(self%id_din, din)
         _GET_(self%id_po4, po4)
         _GET_(self%id_sil, sil)
         _GET_(self%id_fer, fer)
         _GET_(self%id_doc, doc)
         _GET_(self%id_poc, poc)
         _GET_(self%id_goc, goc)
         _GET_(self%id_hoc, hoc)
         _GET_(self%id_sfe, sfe)
         _GET_(self%id_bfe, bfe)
         _GET_(self%id_ufe, ufe)
         _GET_(self%id_dsi, dsi)
         _GET_(self%id_bac, bac)
         do iz = 1, nzoo
            _GET_(self%id_zoo(iz), zoo(iz))
         end do
         do i = 1, nphy
            _GET_(self%id_phy(i), phy(i))
            _GET_(self%id_phy_fe(i), phy_fe(i))
         end do

         if (_AVAILABLE_(self%id_temp)) then
            _GET_(self%id_temp, temp)
         else
            temp = self%default_temperature
         end if
         if (_AVAILABLE_(self%id_par)) then
            _GET_(self%id_par, par)
         else
            par = self%default_par
         end if

         din = max(din, 0.0_rk); po4 = max(po4, 0.0_rk); sil = max(sil, 0.0_rk); fer = max(fer, 0.0_rk)
         doc = max(doc, 0.0_rk); poc = max(poc, 0.0_rk); goc = max(goc, 0.0_rk); hoc = max(hoc, 0.0_rk)
         sfe = max(sfe, 0.0_rk); bfe = max(bfe, 0.0_rk); ufe = max(ufe, 0.0_rk); dsi = max(dsi, 0.0_rk)
         bac = max(bac, 0.0_rk)
         do iz = 1, nzoo
            zoo(iz) = max(zoo(iz), 0.0_rk)
         end do
         do i = 1, nphy
            phy(i) = max(phy(i), 0.0_rk)
            phy_fe(i) = max(phy_fe(i), 0.0_rk)
         end do

         do i = 1, npft
            tgf(i) = exp(-((temp - self%rn_mutpft(i)) ** 2) / max(self%rn_mudpft(i) ** 2, rtrn))
         end do

         do i = 1, nphy
            xlim4(i) = po4 / (po4 + self%rn_kmpphy(i) + rtrn)
            xlim6(i) = din / (din + self%rn_kmnphy(i) + rtrn)
            xlim5(i) = 1.0_rk
         end do
         xlim6(6) = xlim6(6) + self%rn_munfix * (1.0_rk - xlim6(6))
         xlim5(1) = sil / (sil + self%rn_sildia + rtrn)

         do i = 1, nphy
            quota_fe(i) = min(max(phy_fe(i) / (phy(i) + rtrn), self%rn_qmiphy(i)), self%rn_qmaphy(i))
            xlim3(i) = min((quota_fe(i) - self%rn_qmiphy(i)) / (self%rn_qopphy(i) - self%rn_qmiphy(i) + rtrn), 1.0_rk)
            xlim1(i) = ((self%rn_rhfphy(i) * self%rn_qmaphy(i) - self%rn_qmaphy(i)) &
               * (self%rn_qmaphy(i) - quota_fe(i)) / (self%rn_qmaphy(i) - self%rn_qmiphy(i) + rtrn) + self%rn_qmaphy(i))
            xlim2(i) = fer / (fer + self%rn_kmfphy(i) + rtrn)
            xlimpft(i) = min(min(xlim4(i), xlim5(i)), min(xlim6(i), xlim3(i)))
            pcmax(i) = self%rn_mumpft(i) * (1.0_rk + self%rn_resphy(i))
            pctnut(i) = pcmax(i) * xlimpft(i) * tgf(6 + i)
            perfrm(i) = self%rn_alpphy(i) * 0.5_rk * self%rn_thmphy(i) * 4.6_rk * par * rday
            xlim8(i) = 1.0_rk - exp(-perfrm(i) / (pctnut(i) + rtrn))
            growth_c(i) = pctnut(i) * xlim8(i) * phy(i)
            growth_fe(i) = self%rn_mumpft(i) * (1.0_rk + self%rn_resphy(i)) * xlim1(i) &
               * min(min(xlim4(i), xlim5(i)), min(xlim6(i), xlim2(i))) * xlim8(i) * tgf(6 + i) * phy(i)
            docpro(i) = self%rn_docphy(i) + (1.0_rk - xlimpft(i)) * self%rn_domphy(i)
            docphy(i) = growth_c(i) * docpro(i)
            resphy_c(i) = self%rn_resphy(i) * self%rn_mumpft(i) * tgf(6 + i) * phy(i)
            resphy_fe(i) = resphy_c(i) * phy_fe(i) / (phy(i) + rtrn)
         end do

         silpot1 = self%rn_ferbsi * min(1.0_rk, sil / (self%rn_sildia + rtrn)) &
            * (1.0_rk - min(fer / (self%rn_kmfphy(1) + rtrn), 1.0_rk))
         silpot2 = self%rn_silbsi * sil / (sil + self%rn_kmsbsi + rtrn)
         ysopt = min(self%rn_bsidia * max(silpot1, silpot2), 0.5_rk)
         si_uptake = growth_c(1) * ysopt

         food = 0.0_rk
         food(1) = poc
         food(2) = goc
         food(3) = hoc
         food(4) = bac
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
         fec_food(1) = sfe / (poc + rtrn)
         fec_food(2) = bfe / (goc + rtrn)
         fec_food(3) = ufe / (hoc + rtrn)
         fec_food(4:9) = self%ferat3
         do i = 1, nphy
            fec_food(9 + i) = phy_fe(i) / (phy(i) + rtrn)
         end do

         do iz = 1, nzoo
            grazoc(iz) = sum(graze(:, iz))
            grazof(iz) = sum(graze(:, iz) * fec_food(:))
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

         o2fac = (self%oxygen + 3.0e-6_rk) / (10.0e-6_rk + self%oxygen + rtrn)
         remik_doc = self%rn_grabac * tgf(1) * o2fac * bac
         remik_part = self%rn_grabac * tgf(1) * o2fac * max(bac, self%rn_rembac)
         denom_bac = self%rn_kmobac + self%rn_gbadoc * doc + self%rn_gbapoc * poc + self%rn_gbagoc * goc + self%rn_gbahoc * hoc
         remdoc = remik_doc * self%rn_gbadoc * doc / (denom_bac + rtrn)
         rempoc = remik_part * self%rn_gbapoc * poc / (denom_bac + rtrn)
         remgoc = remik_part * self%rn_gbagoc * goc / (denom_bac + rtrn)
         remhoc = remik_part * self%rn_gbahoc * hoc / (denom_bac + rtrn)
         remsfe = remik_part * self%rn_gbapoc * sfe / (denom_bac + rtrn)
         rembfe = remik_part * self%rn_gbagoc * bfe / (denom_bac + rtrn)
         remufe = remik_part * self%rn_gbahoc * ufe / (denom_bac + rtrn)
         bactge = max(0.0_rk, self%rn_ggebac - self%rn_ggtbac * temp)
         demand_fe = bactge * self%ferat3 * (remdoc + rempoc + remgoc + remhoc)
         avail_fe = remsfe + rembfe + remufe + fer / (fer + self%rn_kmfbac + rtrn) * demand_fe
         if (demand_fe > minfer) bactge = min(bactge, avail_fe / max(demand_fe, minfer))
         bactge = max(bactge, 0.0_rk)
         resbac = self%rn_resbac * (self%rn_retbac ** temp) * max(bac - 1.0e-10_rk, 0.0_rk)
         ubafer = max(demand_fe - (remsfe + rembfe + remufe), 0.0_rk) * fer / (fer + self%rn_kmfbac + rtrn)
         rbafer = max(-(demand_fe - (remsfe + rembfe + remufe)), 0.0_rk)
         consum_total = (1.0_rk - bactge) * (remdoc + rempoc + remgoc + remhoc) + resbac / 3.0_rk

         dy_din = 0.0_rk; dy_po4 = 0.0_rk; dy_sil = 0.0_rk; dy_fer = 0.0_rk
         dy_doc = 0.0_rk; dy_poc = 0.0_rk; dy_goc = 0.0_rk; dy_hoc = 0.0_rk
         dy_sfe = 0.0_rk; dy_bfe = 0.0_rk; dy_ufe = 0.0_rk; dy_dsi = 0.0_rk; dy_bac = 0.0_rk
         dy_zoo = 0.0_rk; dy_phy = 0.0_rk; dy_phy_fe = 0.0_rk

         din_uptake = sum(growth_c) * redfield_nc
         dinlim_fix = din / (din + self%rn_kmnphy(6) + rtrn)
         fix_from_din = dinlim_fix / (xlim6(6) + rtrn)
         din_uptake = din_uptake - growth_c(6) * redfield_nc * (1.0_rk - fix_from_din)
         din_regen = (consum_total + sum(grarem * self%rn_sigzoo)) * redfield_nc
         dy_din = dy_din - din_uptake + din_regen

         po4_uptake = sum(growth_c) * redfield_pc
         po4_regen = (consum_total + sum(grarem * self%rn_sigzoo)) * redfield_pc
         dy_po4 = dy_po4 - po4_uptake + po4_regen

         if (self%rn_retdsi < 0.0_rk) then
            dsi_remin_rate = self%rn_remdsi * exp(self%rn_retdsi / (deg_kelvin + temp))
         else
            dsi_remin_rate = self%rn_remdsi
         end if
         dsi_remin_rate = min(dsi_remin_rate, self%rn_readsi)
         si_remin = dsi_remin_rate * dsi
         dy_sil = dy_sil - si_uptake + si_remin
         dy_dsi = dy_dsi + si_uptake - si_remin

         fe_uptake = sum(growth_fe)
         fe_regen = remsfe + rembfe + remufe + sum(grafer) + sum(resphy_fe) + sum(reszoo_c) * self%ferat3 + rbafer
         dy_fer = dy_fer - fe_uptake + fe_regen - ubafer + self%iron_source

         grarem_doc = sum(grarem * (1.0_rk - self%rn_sigzoo))
         dy_doc = dy_doc + sum(docphy) + grarem_doc + resbac / 3.0_rk - remdoc

         grapoc_to_poc = 0.0_rk; grapoc_to_goc = 0.0_rk; grapoc_to_hoc = 0.0_rk
         sfe_in = 0.0_rk; bfe_in = 0.0_rk; ufe_in = 0.0_rk
         do iz = 1, nzoo
            select case (self%nn_sizzoo(iz))
            case (0)
               grapoc_to_poc = grapoc_to_poc + grapoc(iz)
               sfe_in = sfe_in + grapoc(iz) * grazof(iz) / (grazoc(iz) + rtrn)
            case (1)
               grapoc_to_goc = grapoc_to_goc + grapoc(iz)
               bfe_in = bfe_in + grapoc(iz) * grazof(iz) / (grazoc(iz) + rtrn)
            case default
               grapoc_to_hoc = grapoc_to_hoc + grapoc(iz)
               ufe_in = ufe_in + grapoc(iz) * grazof(iz) / (grazoc(iz) + rtrn)
            end select
         end do
         poc_grazed = sum(graze(1, :)); goc_grazed = sum(graze(2, :)); hoc_grazed = sum(graze(3, :))
         dy_poc = dy_poc + grapoc_to_poc - rempoc - poc_grazed
         dy_goc = dy_goc + grapoc_to_goc - remgoc - goc_grazed
         dy_hoc = dy_hoc + grapoc_to_hoc + torgel + torcru - remhoc - hoc_grazed

         sfe_grazed = poc_grazed * sfe / (poc + rtrn)
         bfe_grazed = goc_grazed * bfe / (goc + rtrn)
         ufe_grazed = hoc_grazed * ufe / (hoc + rtrn)
         dy_sfe = dy_sfe + sfe_in - remsfe - sfe_grazed
         dy_bfe = dy_bfe + bfe_in - rembfe - bfe_grazed
         dy_ufe = dy_ufe + ufe_in + (torgel + torcru) * self%ferat3 - remufe - ufe_grazed

         bac_growth = bactge * (remdoc + rempoc + remgoc + remhoc)
         dy_bac = dy_bac + bac_growth - resbac - sum(graze(4, :)) + self%immigration

         do iz = 1, nzoo
            z_grazed = sum(graze(4 + iz, :))
            dy_zoo(iz) = dy_zoo(iz) + mgezoo(iz) * grazoc(iz) - reszoo_c(iz) - z_grazed + self%immigration
         end do
         dy_zoo(4) = dy_zoo(4) - torgel
         dy_zoo(5) = dy_zoo(5) - torcru

         do i = 1, nphy
            phy_grazed = sum(graze(9 + i, :))
            dy_phy(i) = dy_phy(i) + growth_c(i) - resphy_c(i) - docphy(i) - phy_grazed + self%immigration
            fe_grazed = phy_grazed * phy_fe(i) / (phy(i) + rtrn)
            dy_phy_fe(i) = dy_phy_fe(i) + growth_fe(i) - resphy_fe(i) - fe_grazed + self%immigration * self%rn_qopphy(i)
         end do

         _ADD_SOURCE_(self%id_din, dy_din / rday)
         _ADD_SOURCE_(self%id_po4, dy_po4 / rday)
         _ADD_SOURCE_(self%id_sil, dy_sil / rday)
         _ADD_SOURCE_(self%id_fer, dy_fer / rday)
         _ADD_SOURCE_(self%id_doc, dy_doc / rday)
         _ADD_SOURCE_(self%id_poc, dy_poc / rday)
         _ADD_SOURCE_(self%id_goc, dy_goc / rday)
         _ADD_SOURCE_(self%id_hoc, dy_hoc / rday)
         _ADD_SOURCE_(self%id_sfe, dy_sfe / rday)
         _ADD_SOURCE_(self%id_bfe, dy_bfe / rday)
         _ADD_SOURCE_(self%id_ufe, dy_ufe / rday)
         _ADD_SOURCE_(self%id_dsi, dy_dsi / rday)
         _ADD_SOURCE_(self%id_bac, dy_bac / rday)
         do iz = 1, nzoo
            _ADD_SOURCE_(self%id_zoo(iz), dy_zoo(iz) / rday)
         end do
         do i = 1, nphy
            _ADD_SOURCE_(self%id_phy(i), dy_phy(i) / rday)
            _ADD_SOURCE_(self%id_phy_fe(i), dy_phy_fe(i) / rday)
         end do

         _SET_DIAGNOSTIC_(self%id_gpp, sum(growth_c))
         _SET_DIAGNOSTIC_(self%id_diag_par, par)
         _SET_DIAGNOSTIC_(self%id_diag_temp, temp)
         _SET_DIAGNOSTIC_(self%id_total_phy, sum(phy))
         _SET_DIAGNOSTIC_(self%id_total_zoo, sum(zoo))

      _LOOP_END_
   end subroutine do

   subroutine add_carbon_pool(self, id)
      class (type_uea_planktom_reduced), intent(inout) :: self
      type (type_state_variable_id), intent(inout) :: id

      call self%add_to_aggregate_variable(standard_variables%total_carbon, id, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen, id, scale_factor=redfield_nc * 1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, id, scale_factor=redfield_pc * 1.0e6_rk)
   end subroutine add_carbon_pool

   subroutine set_jt02(self)
      class (type_uea_planktom_reduced), intent(inout) :: self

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
   end subroutine set_jt02

   subroutine set_jt03(self)
      class (type_uea_planktom_reduced), intent(inout) :: self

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
   end subroutine set_jt03

   subroutine set_shared_phyto(self)
      class (type_uea_planktom_reduced), intent(inout) :: self

      self%rn_bsidia = 0.13_rk
      self%rn_sildia = 2.0e-6_rk
      self%rn_munfix = 0.56_rk
      self%rn_ferbsi = 1.0_rk
      self%rn_silbsi = 4.0_rk
      self%rn_kmsbsi = 100.0e-6_rk
      self%rn_remdsi = 0.03_rk
      self%rn_retdsi = -11200.0_rk
      self%rn_readsi = 0.1_rk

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

end module uea_planktom_reduced
