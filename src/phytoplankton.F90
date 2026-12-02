#include "fabm_driver.h"

! Generic FABM phytoplankton model for PlankTOM. One YAML instance per PFT.
! Mirrors fabm-pisces phytoplankton (src/phytoplankton.F90) and ports the
! per-PFT kernel previously folded into uea_growth.phytoplankton_growth and
! the per-phyto loop in uea_planktom.do().
!
! Feature flags (parameters):
!   diatom        register state `si` (biogenic silica); enable silicate
!                 uptake and DSi remineralisation routing.
!   calcify       handle implicit CaCO3 attached to organic biomass at ratio
!                 rn_coccal; write production-time and respiration-time
!                 calcite fluxes to CAL/DIC/TAL. Grazing-driven dissolution
!                 is handled by each zooplankton instance.
!   is_n2_fixer   relax DIN limitation by rn_munfix; subtract the corresponding
!                 fix_from_din-weighted O2 sink (PlankTOM bgcbio.F90:175).
!
! Per-instance state: c (mol C L-1), fe (mol Fe L-1), ch (g Chl L-1)
!                     + si (mol Si L-1) for diatom instances.
!
! Each instance applies (rates in mol/L/day; converted to per-second in do()):
!   own state:  growth_c - resp_c, growth_fe - resp_fe, growth_chl - resp_chl
!               +si_uptake - bsi_resp_loss (diatom only)
!   nutrients:  -phy_prod*redfield_nc on DIN (with N2-fixer correction),
!               -phy_prod*redfield_pc on PO4, -growth_fe on Fer,
!               -si_uptake on Sil (diatom only)
!   carbonate:  -phy_prod + resp_c on DIC, +alknut*(phy_prod - resp_c) on TAL,
!               +rato2c*phy_prod - rato2c*(1-nitrfac)*resp_c on Oxy,
!               -0.8*rato2c*nitrfac*resp_c on DIN (denitrification),
!               +0.8*rato2c*nitrfac*resp_c on TAL (denitr alkalinity bump)
!   exudation:  +docphy on DOC
!   calcify:    -prcaca on DIC, -2*prcaca on TAL,
!               +(1-rn_discal)*loscal_resp on CAL,
!               +rn_discal*loscal_resp on DIC, +2*rn_discal*loscal_resp on TAL
!   diatom:     +bsi_resp_loss on DSi
!   N2-fixer:   -phy_prod*redfield_nc*(1-fix_from_din)*1.25 on Oxy
!
! Grazing on phyto biomass (and grazing-driven BSi/CaCO3 dissolution) is
! computed and applied by zooplankton instances through state dependencies.
! nitrfac is computed locally from OXY using the same formula as the other
! biological submodels.
!
! Daily-mean light: when a uea/daylight instance is present (hosts whose
! shortwave is a 24-h mean), growth and chlorophyll synthesis are the daily means
! of their values at each moment of a day whose light follows the cosine of the
! solar zenith angle (NEMO sbcdcy, ln_dm2dc). Applying the saturating light
! response to the 24-h mean instead overstates growth wherever light saturates
! (up to 1/day fraction). Without uea/daylight, par is taken as it is.

module uea_phytoplankton

   use fabm_types

   use uea_shared, only: total_chlorophyll, total_phyto_carbon, &
                         total_po4_nonproduction_tendency, total_din_nonproduction_tendency, &
                         total_iron_nonproduction_tendency, &
                         redfield_nc, redfield_pc, rato2c, alknut, rday, rtrn, &
                         ndiurnal, diurnal_w, daylight_fraction, daylight_relative_light

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_phytoplankton
      type (type_state_variable_id) :: id_c, id_fe, id_ch, id_si
      type (type_state_variable_id) :: id_din, id_po4, id_sil, id_fer, id_doc, id_dic, id_tal, id_oxy
      type (type_state_variable_id) :: id_dsi, id_cal
      type (type_dependency_id)     :: id_temp, id_par
      type (type_surface_dependency_id) :: id_dayfrac, id_light(ndiurnal)
      type (type_diagnostic_variable_id) :: id_diag_growth_c, id_diag_resp_c, id_diag_xlim
      type (type_diagnostic_variable_id) :: id_diag_growth_fe, id_diag_growth_chl
      type (type_diagnostic_variable_id) :: id_diag_docphy, id_diag_fix_from_din
      type (type_diagnostic_variable_id) :: id_diag_si_uptake, id_diag_bsi_resp_loss
      type (type_diagnostic_variable_id) :: id_diag_prcaca, id_diag_loscal_resp, id_diag_discal
      type (type_diagnostic_variable_id) :: id_diag_po4_nonproduction, id_diag_din_nonproduction
      type (type_diagnostic_variable_id) :: id_diag_iron_nonproduction

      logical  :: diatom, calcify, is_n2_fixer
      logical  :: eppley_t_scale
      real(rk) :: default_temperature, default_par
      real(rk) :: rn_mutpft, rn_mudpft
      real(rk) :: eppley_bp
      real(rk) :: rn_kmnphy, rn_kmpphy, rn_kmfphy, rn_rhfphy
      real(rk) :: rn_qmaphy, rn_qmiphy, rn_qopphy
      real(rk) :: rn_mumpft, rn_resphy, rn_docphy, rn_domphy, rn_gramin
      real(rk) :: rn_alpphy, rn_thmphy
      real(rk) :: rn_denno3
      ! diatom-only
      real(rk) :: rn_bsidia, rn_sildia, rn_ferbsi, rn_silbsi, rn_kmsbsi
      ! calcify-only
      real(rk) :: rn_coccal, rn_discal
      ! n2-fixer only
      real(rk) :: rn_munfix
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_phytoplankton), intent(inout), target :: self
      integer,                        intent(in)            :: configunit

      integer :: i

      call self%register_implemented_routines((/source_do/))

      call self%get_parameter(self%diatom, 'diatom', '', &
         'enable diatom features (silicate uptake, biogenic silica state)', default=.false.)
      call self%get_parameter(self%calcify, 'calcify', '', &
         'enable implicit CaCO3 on biomass (coccolithophores)', default=.false.)
      call self%get_parameter(self%is_n2_fixer, 'is_n2_fixer', '', &
         'enable N2 fixation (diazotrophs)', default=.false.)

      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
      call self%get_parameter(self%default_par, 'default_par', 'W m-2', &
         'photosynthetically active radiation used when the host does not provide one', default=35.0_rk)

      call self%get_parameter(self%rn_mutpft, 'rn_mutpft', 'degree_Celsius', &
         'optimum growth temperature (PlankTOM Gaussian peak; also Eppley anchor where tgf=1)', &
         default=20.0_rk)
      call self%get_parameter(self%rn_mudpft, 'rn_mudpft', 'degree_Celsius', &
         'temperature growth window width (Gaussian only)', default=15.0_rk, minimum=rtrn)
      call self%get_parameter(self%eppley_t_scale, 'eppley_t_scale', '', &
         'use PISCES-style Eppley T-scaling tgf = bp^(T-rn_mutpft) instead of the ' // &
         'PlankTOM Gaussian; anchored at rn_mutpft so both schemes match at T=rn_mutpft', &
         default=.false.)
      call self%get_parameter(self%eppley_bp, 'eppley_bp', '', &
         'Eppley temperature-sensitivity base (PISCES default 1.066 ~ Q10 of 2)', &
         default=1.066_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_kmnphy, 'rn_kmnphy', 'mol N L-1', &
         'half-saturation for DIN uptake', default=0.2e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmpphy, 'rn_kmpphy', 'mol P L-1', &
         'half-saturation for phosphate uptake', default=4.9180e-10_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmfphy, 'rn_kmfphy', 'mol Fe L-1', &
         'half-saturation for iron uptake', default=10.0e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rhfphy, 'rn_rhfphy', '', &
         'iron luxury uptake factor', default=29.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_qmaphy, 'rn_qmaphy', 'mol Fe mol C-1', &
         'maximum Fe quota', default=20.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_qmiphy, 'rn_qmiphy', 'mol Fe mol C-1', &
         'minimum Fe quota', default=4.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_qopphy, 'rn_qopphy', 'mol Fe mol C-1', &
         'optimal Fe quota', default=8.6e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_mumpft, 'rn_mumpft', 'd-1', &
         'maximum specific growth rate', default=1.27_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_resphy, 'rn_resphy', '', &
         'respiration fraction', default=0.15_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gramin, 'rn_gramin', 'mol C L-1', &
         'biomass below which there is no respiration', default=1.0e-10_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_docphy, 'rn_docphy', '', &
         'baseline DOC exudation fraction', default=0.05_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_domphy, 'rn_domphy', '', &
         'limitation-driven DOC exudation fraction', default=0.45_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_alpphy, 'rn_alpphy', '(W m-2)-1 (g Chl g C-1)-1 d-1', &
         'photosynthetic efficiency at low light', default=1.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_thmphy, 'rn_thmphy', 'g Chl g C-1', &
         'maximum chlorophyll-to-carbon ratio', default=0.45_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_denno3, 'rn_denno3', 'mol O2 L-1', &
         'oxygen dependence of denitrification', &
         default=10.0e-6_rk, minimum=0.0_rk)

      if (self%diatom) then
         call self%get_parameter(self%rn_bsidia, 'rn_bsidia', 'mol Si mol C-1', &
            'reference Si:C ratio for biogenic silica', default=0.13_rk, minimum=0.0_rk)
         call self%get_parameter(self%rn_sildia, 'rn_sildia', 'mol Si L-1', &
            'half-saturation for silicate uptake', default=2.0e-6_rk, minimum=0.0_rk)
         call self%get_parameter(self%rn_ferbsi, 'rn_ferbsi', '', &
            'iron-stress factor in Si:C', default=1.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%rn_silbsi, 'rn_silbsi', '', &
            'silicate-availability factor in Si:C', default=4.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%rn_kmsbsi, 'rn_kmsbsi', 'mol Si L-1', &
            'half-saturation for Si:C silicate response', default=100.0e-6_rk, minimum=0.0_rk)
      end if

      if (self%calcify) then
         call self%get_parameter(self%rn_coccal, 'rn_coccal', 'mol CaCO3 mol C-1', &
            'calcification to photosynthesis ratio (must match zooplankton instances)', &
            default=1.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%rn_discal, 'rn_discal', '', &
            'fraction of calcite dissolved during losses (must match zooplankton instances)', &
            default=0.75_rk, minimum=0.0_rk, maximum=1.0_rk)
      end if

      if (self%is_n2_fixer) then
         call self%get_parameter(self%rn_munfix, 'rn_munfix', '', &
            'nitrogen fixation efficiency', default=0.56_rk, minimum=0.0_rk)
      end if

      ! Own state
      call self%register_state_variable(self%id_c,  'c',  'mol C L-1',  'carbon',       minimum=0.0_rk)
      call self%register_state_variable(self%id_fe, 'fe', 'mol Fe L-1', 'iron',         minimum=0.0_rk)
      call self%register_state_variable(self%id_ch, 'ch', 'g Chl L-1',  'chlorophyll',  minimum=0.0_rk)

      ! Aggregate contributions. Implicit CaCO3 is carried at fixed ratio
      ! rn_coccal on calcify-type biomass, matching the (1 + rn_coccal) total_carbon
      ! scale in the legacy uea_planktom register_aggregate_contributions.
      if (self%calcify) then
         call self%add_to_aggregate_variable(standard_variables%total_carbon,     self%id_c, &
            scale_factor=(1.0_rk + self%rn_coccal) * 1.0e6_rk)
      else
         call self%add_to_aggregate_variable(standard_variables%total_carbon,     self%id_c, &
            scale_factor=1.0e6_rk)
      end if
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen,   self%id_c, &
         scale_factor=redfield_nc * 1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_c, &
         scale_factor=redfield_pc * 1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron,       self%id_fe, &
         scale_factor=1.0e9_rk)
      call self%add_to_aggregate_variable(total_chlorophyll,                   self%id_ch, &
         scale_factor=1.0e6_rk)
      ! Contribute c to the total phytoplankton aggregate (read by macrozoo
      ! instances with nn_morsqu=0 for the linear closure-mortality compabio).
      call self%add_to_aggregate_variable(total_phyto_carbon,                  self%id_c, &
         scale_factor=1.0_rk)

      if (self%diatom) then
         call self%register_state_variable(self%id_si, 'si', 'mol Si L-1', 'biogenic silica', minimum=0.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id_si, &
            scale_factor=1.0e6_rk)
      end if

      ! Inorganic state dependencies. They couple to the standard PlankTOM
      ! instances by default; a coupling in fabm.yaml overrides that.
      call self%register_state_dependency(self%id_din, 'din', 'mol N L-1',  'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1',  'phosphate')
      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_dic, &
         standard_variable=standard_variables%mole_concentration_of_dissolved_inorganic_carbon)
      call self%register_state_dependency(self%id_tal, &
         standard_variable=standard_variables%alkalinity_expressed_as_mole_equivalent)
      call self%register_state_dependency(self%id_oxy, 'oxy', 'mol O2 L-1', 'oxygen')
      call self%request_coupling(self%id_din, 'din/n')
      call self%request_coupling(self%id_po4, 'po4/p')
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_doc, 'doc/c')
      call self%request_coupling(self%id_oxy, 'oxy/oxy')

      if (self%diatom) then
         call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'silicate')
         call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'detrital silicate')
         call self%request_coupling(self%id_sil, 'sil/si')
         call self%request_coupling(self%id_dsi, 'pom_large/si')
      end if
      if (self%calcify) then
         call self%register_state_dependency(self%id_cal, 'cal', 'mol C L-1', 'calcite')
         call self%request_coupling(self%id_cal, 'pom_large/cal')
      end if

      ! Environment
      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_par, 'par', 'W m-2', &
         'photosynthetically active radiation (typically uea/planktom_optics etot)', required=.false.)
      ! from uea/daylight, if the configuration has one
      call self%register_dependency(self%id_dayfrac, daylight_fraction, required=.false.)
      do i = 1, ndiurnal
         call self%register_dependency(self%id_light(i), daylight_relative_light(i), required=.false.)
      end do

      ! Diagnostics
      call self%register_diagnostic_variable(self%id_diag_growth_c,   'growth_c',   'mol C L-1 d-1',  'gross carbon fixation rate')
      call self%register_diagnostic_variable(self%id_diag_resp_c,     'resp_c',     'mol C L-1 d-1',  'respiration rate')
      call self%register_diagnostic_variable(self%id_diag_xlim,       'xlim',       '1',              'colimitation factor (min over N, P, Fe quota, Si if diatom)')
      call self%register_diagnostic_variable(self%id_diag_growth_fe,  'growth_fe',  'mol Fe L-1 d-1', 'gross iron uptake rate')
      call self%register_diagnostic_variable(self%id_diag_growth_chl, 'growth_chl', 'g Chl L-1 d-1',  'gross chlorophyll synthesis rate')
      call self%register_diagnostic_variable(self%id_diag_docphy, 'docphy', 'mol C L-1 d-1', &
         'DOC exudation rate')
      call self%register_diagnostic_variable(self%id_diag_fix_from_din, 'fix_from_din', '1', &
         'fraction of diazotroph nitrogen demand supplied by DIN')
      call self%register_diagnostic_variable(self%id_diag_si_uptake, 'si_uptake', 'mol Si L-1 d-1', &
         'silicate uptake rate (zero for non-diatoms)')
      call self%register_diagnostic_variable(self%id_diag_bsi_resp_loss, 'bsi_resp_loss', 'mol Si L-1 d-1', &
         'respiration-driven biogenic silica loss (zero for non-diatoms)')
      call self%register_diagnostic_variable(self%id_diag_prcaca, 'prcaca', 'mol C L-1 d-1', &
         'calcite production rate (zero for non-calcifiers)')
      call self%register_diagnostic_variable(self%id_diag_loscal_resp, 'loscal_resp', 'mol C L-1 d-1', &
         'respiration-driven calcite loss (zero for non-calcifiers)')
      call self%register_diagnostic_variable(self%id_diag_discal, 'discal', '1', &
         'configured calcite dissolution fraction (zero for non-calcifiers)')
      call self%register_diagnostic_variable(self%id_diag_po4_nonproduction, 'po4_nonproduction', &
         'mol P L-1 d-1', 'phosphate tendency excluding phytoplankton production uptake')
      call self%register_diagnostic_variable(self%id_diag_din_nonproduction, 'din_nonproduction', &
         'mol N L-1 d-1', 'DIN tendency excluding phytoplankton production uptake')
      call self%register_diagnostic_variable(self%id_diag_iron_nonproduction, 'iron_nonproduction', &
         'mol Fe L-1 d-1', 'dissolved iron tendency excluding phytoplankton production uptake')
      call self%add_to_aggregate_variable(total_po4_nonproduction_tendency, self%id_diag_po4_nonproduction)
      call self%add_to_aggregate_variable(total_din_nonproduction_tendency, self%id_diag_din_nonproduction)
      call self%add_to_aggregate_variable(total_iron_nonproduction_tendency, self%id_diag_iron_nonproduction)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_phytoplankton), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: c, fe, ch, si
      real(rk) :: din, po4, sil, fer, oxy
      real(rk) :: temp, par
      real(rk) :: tgf
      real(rk) :: xlim1, xlim2, xlim3, xlim4, xlim5, xlim6, xlim8, xlimpft
      real(rk) :: quota_fe, quota_chl
      real(rk) :: pcmax, pctnut, perfrm, pcphot, rhochl, docpro
      real(rk) :: growth_c, growth_fe, growth_chl, docphy, phy_prod
      real(rk) :: resphy_c, resphy_fe, resphy_chl
      real(rk) :: si_uptake, bsi_resp_loss, ysopt, silpot1, silpot2
      real(rk) :: fix_from_din
      real(rk) :: nitrfac, aerobic_frac, denitr_rate
      real(rk) :: prcaca, loscal_resp, discal
      real(rk) :: dy_din, dy_po4, dy_fer, dy_dic, dy_oxy, dy_tal
      real(rk) :: dayfrac, sday(ndiurnal), xnode, xsum, chlsum
      integer  :: i

      real(rk), parameter :: pi = 3.141592653589793_rk

      _LOOP_BEGIN_
         _GET_(self%id_c,  c)
         _GET_(self%id_fe, fe)
         _GET_(self%id_ch, ch)
         _GET_(self%id_din, din)
         _GET_(self%id_po4, po4)
         _GET_(self%id_fer, fer)
         _GET_(self%id_oxy, oxy)
         c   = max(c,   0.0_rk)
         fe  = max(fe,  0.0_rk)
         ch  = max(ch,  0.0_rk)
         din = max(din, 0.0_rk)
         po4 = max(po4, 0.0_rk)
         fer = max(fer, 0.0_rk)
         oxy = max(oxy, 0.0_rk)

         if (self%diatom) then
            _GET_(self%id_si,  si)
            _GET_(self%id_sil, sil)
            si  = max(si,  0.0_rk)
            sil = max(sil, 0.0_rk)
         else
            si  = 0.0_rk
            sil = 0.0_rk
         end if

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

         ! ---- T factor. Default: PlankTOM Gaussian (uea_growth.phytoplankton_growth,
         ! tgf(6+i) for phytos). Optional: PISCES Eppley bp^(T-rn_mutpft), anchored
         ! so both schemes give tgf=1 at T=rn_mutpft. ----
         if (self%eppley_t_scale) then
            tgf = self%eppley_bp ** (temp - self%rn_mutpft)
         else
            tgf = exp(-((temp - self%rn_mutpft) ** 2) / max(self%rn_mudpft ** 2, rtrn))
         end if

         ! ---- Nutrient limitations (MM, matching legacy growth.F90) ----
         xlim4 = po4 / (po4 + self%rn_kmpphy + rtrn)
         xlim6 = din / (din + self%rn_kmnphy + rtrn)
         if (self%is_n2_fixer) then
            fix_from_din = xlim6 / (xlim6 + self%rn_munfix * (1.0_rk - xlim6) + rtrn)
            xlim6 = xlim6 + self%rn_munfix * (1.0_rk - xlim6)
         else
            fix_from_din = 1.0_rk
         end if
         if (self%diatom) then
            xlim5 = sil / (sil + self%rn_sildia + rtrn)
         else
            xlim5 = 1.0_rk
         end if

         quota_fe  = min(max(fe / (c + rtrn), self%rn_qmiphy), self%rn_qmaphy)
         quota_chl = max(ch / (c + rtrn), rtrn)
         xlim3 = min((quota_fe - self%rn_qmiphy) / (self%rn_qopphy - self%rn_qmiphy + rtrn), 1.0_rk)
         xlim1 = ((self%rn_rhfphy * self%rn_qmaphy - self%rn_qmaphy) &
                * (self%rn_qmaphy - quota_fe) / (self%rn_qmaphy - self%rn_qmiphy + rtrn) + self%rn_qmaphy)
         xlim2 = fer / (fer + self%rn_kmfphy + rtrn)
         xlimpft = min(min(xlim4, xlim5), min(xlim6, xlim3))

         ! ---- Growth / respiration / exudation ----
         pcmax  = self%rn_mumpft * (1.0_rk + self%rn_resphy)
         pctnut = pcmax * xlimpft * tgf
         perfrm = self%rn_alpphy * quota_chl * 4.6_rk * par * rday
         if (_AVAILABLE_HORIZONTAL_(self%id_dayfrac)) then
            ! Daily means over the day's light, sday times par at each node: the light factor,
            ! and chlorophyll synthesis rhochl*pcphot = thmphy*pcphot**2/perfrm (Geider).
            _GET_SURFACE_(self%id_dayfrac, dayfrac)
            do i = 1, ndiurnal
               _GET_SURFACE_(self%id_light(i), sday(i))
            end do
            xsum   = 0.0_rk
            chlsum = 0.0_rk
            do i = 1, ndiurnal
               xnode  = 1.0_rk - exp(-perfrm * sday(i) / (pctnut + rtrn))
               xsum   = xsum + diurnal_w(i) * xnode
               chlsum = chlsum + diurnal_w(i) * xnode * xnode / (perfrm * sday(i) + rtrn)
            end do
            xlim8  = dayfrac * xsum
            pcphot = pctnut * xlim8
            rhochl = self%rn_thmphy * pctnut * chlsum / (xsum + rtrn)
         else
            xlim8  = 1.0_rk - exp(-perfrm / (pctnut + rtrn))
            pcphot = pctnut * xlim8
            rhochl = self%rn_thmphy * pcphot / (perfrm + rtrn)
         end if

         growth_c   = pcphot * c
         growth_fe  = self%rn_mumpft * (1.0_rk + self%rn_resphy) * xlim1 &
                      * min(min(xlim4, xlim5), min(xlim6, xlim2)) * xlim8 * tgf * c
         growth_chl = rhochl * growth_c
         docpro     = self%rn_docphy + (1.0_rk - xlimpft) * self%rn_domphy
         docphy     = growth_c * docpro
         ! NEMO bgclos.F90 respires only the biomass above rn_gramin, which protects rare PFTs from extinction
         resphy_c   = self%rn_resphy * self%rn_mumpft * tgf * max(c - self%rn_gramin, 0.0_rk)
         resphy_fe  = resphy_c * fe / (c + rtrn)
         resphy_chl = resphy_c * ch / (c + rtrn)

         phy_prod = growth_c + docphy
         si_uptake = 0.0_rk
         bsi_resp_loss = 0.0_rk
         prcaca = 0.0_rk
         loscal_resp = 0.0_rk
         discal = 0.0_rk

         ! ---- Denitrification split (PlankTOM bgcnul.F90:69-76, replicated locally
         ! so the phyto-resp contribution to anaerobic respiration is preserved
         ! after the split). ----
         nitrfac = max(-0.5_rk, (self%rn_denno3 - oxy) / (2.0_rk * self%rn_denno3 + oxy))
         ! (sin(-pi/2) + 1)/2 is exactly 0, so oxic water skips the sin
         if (nitrfac > -0.5_rk) then
            nitrfac = (sin(nitrfac * pi) + 1.0_rk) / 2.0_rk
         else
            nitrfac = 0.0_rk
         end if
         aerobic_frac = 1.0_rk - nitrfac
         denitr_rate  = 0.8_rk * rato2c * nitrfac

         ! ---- Apply own state changes (mol/L/d -> mol/L/s) ----
         _ADD_SOURCE_(self%id_c,  (growth_c   - resphy_c)   / rday)
         _ADD_SOURCE_(self%id_fe, (growth_fe  - resphy_fe)  / rday)
         _ADD_SOURCE_(self%id_ch, (growth_chl - resphy_chl) / rday)

         ! ---- Inorganic-nutrient sinks and respiration regen ----
         ! Uptake side: gross production phy_prod = growth_c + docphy pulls
         ! nutrients from the dissolved pools at fixed Redfield ratios.
         ! Regeneration side: respired carbon resphy_c returns its attached
         ! Redfield-N, -P, and per-cell Fe back to the dissolved pools.
         ! Monolith equivalence: organic_respiration -> consump -> din_regen /
         ! po4_regen / fe_regen pathways in the original monolith. Each
         ! biological submodel now closes its own loop.
         if (self%is_n2_fixer) then
            dy_din = -phy_prod * redfield_nc * fix_from_din
         else
            dy_din = -phy_prod * redfield_nc
         end if
         dy_po4 = -phy_prod * redfield_pc
         dy_fer = -growth_fe

         dy_din = dy_din + resphy_c  * redfield_nc
         dy_po4 = dy_po4 + resphy_c  * redfield_pc
         dy_fer = dy_fer + resphy_fe

         ! Denitrification: consumes DIN at 0.8 * rato2c * nitrfac per unit C respired
         dy_din = dy_din - denitr_rate * resphy_c

         _ADD_SOURCE_(self%id_din, dy_din / rday)
         _ADD_SOURCE_(self%id_po4, dy_po4 / rday)
         _ADD_SOURCE_(self%id_fer, dy_fer / rday)

         ! ---- Carbon / oxygen / alkalinity ----
         dy_dic = -phy_prod + resphy_c
         dy_oxy = rato2c * phy_prod - rato2c * aerobic_frac * resphy_c
         dy_tal = alknut * (phy_prod - resphy_c) + denitr_rate * resphy_c

         if (self%is_n2_fixer) then
            ! Extra O2 sink for the N2-fixed fraction (PlankTOM bgcbio.F90:175 - the
            ! 1.25 factor is rato2c-equivalent for the N reduction NH3 -> NO3).
            dy_oxy = dy_oxy - phy_prod * redfield_nc * (1.0_rk - fix_from_din) * 1.25_rk
         end if

         ! ---- Implicit CaCO3 (calcify only) ----
         if (self%calcify) then
            discal      = self%rn_discal
            prcaca      = self%rn_coccal * growth_c
            loscal_resp = self%rn_coccal * resphy_c

            dy_dic = dy_dic - prcaca + self%rn_discal * loscal_resp
            dy_tal = dy_tal - 2.0_rk * prcaca + 2.0_rk * self%rn_discal * loscal_resp

            _ADD_SOURCE_(self%id_cal, (1.0_rk - self%rn_discal) * loscal_resp / rday)
         end if

         _ADD_SOURCE_(self%id_dic, dy_dic / rday)
         _ADD_SOURCE_(self%id_oxy, dy_oxy / rday)
         _ADD_SOURCE_(self%id_tal, dy_tal / rday)
         _ADD_SOURCE_(self%id_doc, docphy / rday)

         ! ---- Diatom-specific: BSi uptake (Si moved from SIL to own si pool) and
         ! respiration-driven BSi loss to DSi (the grazing-driven part is applied
         ! by the zooplankton instances). ----
         if (self%diatom) then
            silpot1 = self%rn_ferbsi * min(1.0_rk, sil / (self%rn_sildia + rtrn)) &
                      * (1.0_rk - min(fer / (self%rn_kmfphy + rtrn), 1.0_rk))
            silpot2 = self%rn_silbsi * sil / (sil + self%rn_kmsbsi + rtrn)
            ysopt   = min(self%rn_bsidia * max(silpot1, silpot2), 0.5_rk)
            si_uptake = growth_c * ysopt

            bsi_resp_loss = si * resphy_c / (c + rtrn)

            _ADD_SOURCE_(self%id_si,  (si_uptake - bsi_resp_loss) / rday)
            _ADD_SOURCE_(self%id_sil, -si_uptake / rday)
            _ADD_SOURCE_(self%id_dsi,  bsi_resp_loss / rday)
         end if

         _SET_DIAGNOSTIC_(self%id_diag_growth_c,   growth_c)
         _SET_DIAGNOSTIC_(self%id_diag_resp_c,     resphy_c)
         _SET_DIAGNOSTIC_(self%id_diag_xlim,       xlimpft)
         _SET_DIAGNOSTIC_(self%id_diag_growth_fe,  growth_fe)
         _SET_DIAGNOSTIC_(self%id_diag_growth_chl, growth_chl)
         _SET_DIAGNOSTIC_(self%id_diag_docphy, docphy)
         _SET_DIAGNOSTIC_(self%id_diag_fix_from_din, fix_from_din)
         _SET_DIAGNOSTIC_(self%id_diag_si_uptake, si_uptake)
         _SET_DIAGNOSTIC_(self%id_diag_bsi_resp_loss, bsi_resp_loss)
         _SET_DIAGNOSTIC_(self%id_diag_prcaca, prcaca)
         _SET_DIAGNOSTIC_(self%id_diag_loscal_resp, loscal_resp)
         _SET_DIAGNOSTIC_(self%id_diag_discal, discal)
         _SET_DIAGNOSTIC_(self%id_diag_po4_nonproduction, resphy_c * redfield_pc)
         _SET_DIAGNOSTIC_(self%id_diag_din_nonproduction, resphy_c * (redfield_nc - denitr_rate))
         _SET_DIAGNOSTIC_(self%id_diag_iron_nonproduction, resphy_fe)
      _LOOP_END_
   end subroutine do

end module uea_phytoplankton
