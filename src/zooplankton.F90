#include "fabm_driver.h"

! Generic FABM zooplankton model for PlankTOM. One YAML instance per zoo PFT.
! Mirrors fabm-pisces zooplankton (src/zooplankton.F90) and ports the per-zoo
! kernel previously folded into uea_grazing.zooplankton_grazing /
! update_grazing_fluxes and the per-zoo loop in uea_planktom.do().
!
! Feature flags (parameters):
!   is_macrozoo         enable closure-style mortality (tor*) routed to
!                       pom_huge (gelatinous, crustacean).
!   produces_aragonite  pte: implicit aragonite on biomass at ratio rn_pteara,
!                       written to/from DIC/TAL/ara at growth/resp.
!   fecal_size_class    fecal-pellet target (0 = pom_small, 1 = pom_large,
!                       2 = pom_huge). It selects the particle instance that
!                       fec_c / fec_fe / fec_n couple to by default.
!
! Per-instance state: c (mol C L-1). Fe and N are implicit (carried on c at
! ferat3 and redfield_nc).
!
! Each instance applies (rates in mol/L/day; converted to per-second in do()):
!   own state    : mgezoo*grazoc - reszoo_c - tor
!   prey C/Fe/Ch : -graze on each prey C; -graze*(fe/c) on prey Fe; -graze*(ch/c)
!                  on prey Chl. Diatom BSi: -graze_dia*(si/c) on dia_si and
!                  +graze_dia*(si/c) on dsi (graze-driven BSi loss to detrital).
!                  GON: -graze_goc * redfield_nc (Redfield-N closure for GOC graze).
!   inorganic    : reszoo_c + grarem*sigma → DIC - alknut*TAL + redfield_nc DIN
!                  + redfield_pc PO4 + ferat3 Fe; (1-sigma)*grarem → DOC.
!                  rato2c*(1-nitrfac)*(reszoo+grarem*sigma) → -OXY (aerobic).
!                  0.8*rato2c*nitrfac*(reszoo+grarem*sigma) → -DIN (denitr) and
!                  +TAL (denitr alkalinity bump). grafer → +Fer (dissolved Fe
!                  regen from grazing). reszoo_c*ferat3 → +Fer (Fe from basal
!                  respiration on own biomass).
!   growth       : mgezoo = min(1-rn_unazoo, rn_ggezoo + reszoo_c/grazoc), so a fed
!                  animal pays respiration out of grarem (NEMO). With ln_resadd the
!                  reszoo_c/grazoc term is dropped: growth is rn_ggezoo*grazoc -
!                  reszoo_c and rn_ggezoo the maximum efficiency (grazoc >> reszoo_c).
!   fecal        : grapoc → pom_<target>/c; grapoc*(grazof/grazoc) → pom_<target>/fe;
!                  if target is pom_large: grapoc*redfield_nc → pom_large/n.
!   mortality    : tor = (rn_mlnzoo*c + rn_msqzoo*1e6*c**2)*rn_motorc**T, plus the closure
!                  if is_macrozoo (nn_morsqu 1: rn_mortor*1e6*rn_motorc**T*c**2; with
!                  the 1e6, squared rates are per umol C L-1; NEMO namelists from before
!                  its own 1e6, 2026-11-30, are per mol C L-1).
!                  tor and tor*ferat3 → pom_<target>/c and /fe
!                  (pom_huge if is_macrozoo); if target is pom_large, also
!                  tor*redfield_nc → pom_large/n.
!   CaCO3        : on grazing coc, (1-rn_discal)*rn_coccal*graze_coc → cal,
!                  rn_discal*rn_coccal*graze_coc → DIC + 2*TAL.
!   Aragonite    : if produces_aragonite (pte), rn_pteara*mgezoo*grazoc → -DIC,
!                  -2*TAL (growth-time production); rn_pteara*(reszoo_c + tor)
!                  splits into (1-rn_disara)*… → ara, rn_disara*… → DIC + 2*TAL.
!                  When grazing pte, (1-rn_disara)*rn_pteara*graze_pte → ara,
!                  rn_disara*rn_pteara*graze_pte → DIC + 2*TAL.
!
! No cross-zoo limiter pass: per-instance grazing and losses are independent.
! FABM minimum=0 on each prey state plus local dissolved-pool guards in each
! process are the only safety nets.
!
! nitrfac is computed locally from the local OXY reading and rn_denno3 so the
! denitrification split stays scientifically consistent with the monolith
! (zoo's contribution to the total denitr signal is preserved).

module uea_zooplankton

   use fabm_types
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

   use uea_shared, only: redfield_nc, redfield_pc, rato2c, alknut, rday, rtrn, minfer, &
                         total_phyto_carbon, total_zoo_carbon, total_zoo_fe_regen, &
                         total_po4_nonproduction_tendency, total_din_nonproduction_tendency, &
                         total_iron_nonproduction_tendency

   implicit none

   private

   integer, parameter :: nfood = 15
   integer, parameter :: jpoc = 1, jgoc = 2, jhoc = 3, jbac = 4
   integer, parameter :: jpro = 5, jpte = 6, jmes = 7, jgel = 8, jcru = 9
   integer, parameter :: jdia = 10, jmix = 11, jcoc = 12, jpic = 13, jpha = 14, jfix = 15

   type, extends(type_base_model), public :: type_uea_zooplankton
      type (type_state_variable_id) :: id_c
      ! Prey C state-deps (15)
      type (type_state_variable_id) :: id_prey_c(nfood)
      ! Prey Fe state-deps (for POM and phyto only; zoo/bac Fe is implicit at ferat3)
      type (type_state_variable_id) :: id_sfe, id_bfe, id_ufe
      type (type_state_variable_id) :: id_phy_fe(6)
      ! Prey Chl state-deps (for phyto only)
      type (type_state_variable_id) :: id_phy_ch(6)
      ! Diatom BSi
      type (type_state_variable_id) :: id_dia_si, id_dsi
      ! GON (variable-N on large POM)
      type (type_state_variable_id) :: id_gon
      ! CaCO3 / aragonite implicit on coc / pte
      type (type_state_variable_id) :: id_cal, id_ara
      ! Dissolved pools (regen targets)
      type (type_state_variable_id) :: id_din, id_po4, id_fer, id_oxy, id_doc, id_dic, id_tal
      ! Fecal-pellet target (only one of these wired per instance; the others
      ! are unused)
      type (type_state_variable_id) :: id_fec_c, id_fec_fe, id_fec_n
      ! Macrozoo mortality target (pom_huge)
      type (type_state_variable_id) :: id_mort_c, id_mort_fe
      ! The other macrozooplankton, which shares the implicit predator (nn_morsqu 2)
      type (type_state_variable_id) :: id_partner_c
      type (type_dependency_id)     :: id_temp
      type (type_dependency_id)     :: id_total_phy_c, id_total_zoo_c
      type (type_diagnostic_variable_id) :: id_diag_graze(nfood)
      type (type_diagnostic_variable_id) :: id_diag_grazoc, id_diag_grazof
      type (type_diagnostic_variable_id) :: id_diag_mgezoo, id_diag_reszoo, id_diag_tor
      type (type_diagnostic_variable_id) :: id_diag_ggezoo, id_diag_sigzoo, id_diag_unazoo
      type (type_diagnostic_variable_id) :: id_diag_ferat3
      type (type_diagnostic_variable_id) :: id_diag_pteara, id_diag_disara
      type (type_diagnostic_variable_id) :: id_diag_coccal, id_diag_discal
      type (type_diagnostic_variable_id) :: id_diag_fe_regen
      type (type_diagnostic_variable_id) :: id_diag_po4_nonproduction, id_diag_din_nonproduction

      logical  :: is_macrozoo, produces_aragonite
      logical  :: ln_fecap_ratio, ln_resadd
      integer  :: fecal_size_class
      integer  :: nn_morsqu
      real(rk) :: default_temperature
      real(rk) :: ferat3
      real(rk) :: rn_holexp, rn_gramin
      real(rk) :: grkzoo_hol   ! rn_grkzoo ** rn_holexp, fixed per instance
      logical  :: holexp_is_2  ! square instead of calling pow (see do)
      real(rk) :: rn_grazoo, rn_grkzoo, rn_ggezoo, rn_sigzoo, rn_unazoo
      real(rk) :: rn_reszoo, rn_retzoo
      real(rk) :: rn_mlnzoo, rn_msqzoo          ! linear and squared mortality
      real(rk) :: rn_mortor, rn_motorc          ! closure mortality rate (macrozoo only) + T factor
      real(rk) :: rn_mortor_partner, rn_motorc_partner   ! the partner's own values (nn_morsqu 2)
      real(rk) :: rn_mokzoo                     ! half-saturation of the implicit predator (nn_morsqu 0, 2)
      real(rk) :: rn_mutpft, rn_mudpft
      logical  :: eppley_t_scale
      real(rk) :: eppley_bp
      real(rk) :: rn_denno3
      ! Aragonite (produces_aragonite only)
      real(rk) :: rn_pteara, rn_disara
      ! Calcite (all zoo: applied when grazing coc)
      real(rk) :: rn_coccal, rn_discal
      ! Preferences and biomass weights per prey
      real(rk) :: xpref(nfood)
      real(rk) :: bms(nfood)
   contains
      procedure :: initialize
      procedure :: do
   end type

   character(len=3), parameter :: food_codes(nfood) = [character(len=3) :: &
      'poc', 'goc', 'hoc', 'bac', 'pro', 'pte', 'mes', 'gel', 'cru', &
      'dia', 'mix', 'coc', 'pic', 'pha', 'fix']

   character(len=3), parameter :: phy_codes(6) = [character(len=3) :: &
      'dia', 'mix', 'coc', 'pic', 'pha', 'fix']

   ! Default coupling targets: the carbon pool of each prey, and the particle
   ! instance for each fecal_size_class. A coupling in fabm.yaml overrides them.
   character(len=12), parameter :: food_targets(nfood) = [character(len=12) :: &
      'pom_small/c', 'pom_large/c', 'pom_huge/c', 'bacteria/bac', &
      'pro/c', 'pte/c', 'mes/c', 'gel/c', 'cru/c', &
      'dia/c', 'mix/c', 'coc/c', 'pic/c', 'pha/c', 'fix/c']
   character(len=9), parameter :: pom_instances(0:2) = [character(len=9) :: &
      'pom_small', 'pom_large', 'pom_huge']

   character(len=*), parameter :: zero_food_vector = &
      '0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0'
   character(len=*), parameter :: default_bms_vector = &
      '0.30,0.30,0.03,0.30,0.24,0.049,0.16,0.15,0.22,0.11,0.13,0.13,0.25,0.13,0.03'

contains

   subroutine get_food_vector(self, values, name, long_name, default)
      class (type_uea_zooplankton), intent(inout) :: self
      real(rk),                     intent(out)   :: values(nfood)
      character(len=*),             intent(in)    :: name, long_name, default

      character(len=512) :: raw
      integer :: i, ios, ncomma

      call self%get_parameter(raw, name, '', long_name, default=default)

      ncomma = 0
      do i = 1, len_trim(raw)
         if (raw(i:i) == ',') ncomma = ncomma + 1
      end do
      values = -1.0_rk
      read(raw, *, iostat=ios) values
      if (ios /= 0 .or. ncomma /= nfood - 1 .or. &
          any(.not. ieee_is_finite(values)) .or. any(values < 0.0_rk)) then
         call self%fatal_error('initialize', trim(name) // &
            ' must contain exactly 15 comma-separated non-negative values in this order: ' // &
            'poc, goc, hoc, bac, pro, pte, mes, gel, cru, dia, mix, coc, pic, pha, fix')
      end if
   end subroutine get_food_vector

   subroutine initialize(self, configunit)
      class (type_uea_zooplankton), intent(inout), target :: self
      integer,                      intent(in)            :: configunit

      integer  :: ifood, i
      real(rk) :: totbio, biowprf

      call self%register_implemented_routines((/source_do/))

      ! ----- Feature flags -----
      call self%get_parameter(self%is_macrozoo, 'is_macrozoo', '', &
         'enable closure mortality (tor) routed to pom_huge', default=.false.)
      call self%get_parameter(self%produces_aragonite, 'produces_aragonite', '', &
         'enable implicit aragonite on biomass (pteropod)', default=.false.)
      call self%get_parameter(self%fecal_size_class, 'fecal_size_class', '', &
         'fecal-pellet target (0 = pom_small, 1 = pom_large, 2 = pom_huge)', &
         default=1, minimum=0, maximum=2)
      call self%get_parameter(self%nn_morsqu, 'nn_morsqu', '', &
         'closure mortality switch (0=linear with compabio, 1=quadratic on own c, ' // &
         '2=compabio predator shared with partner_c, split by rn_mortor*rn_motorc**T*c**2)', &
         default=0, minimum=0, maximum=2)

      ! ----- Defaults / fall-back environment -----
      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)

      ! ----- Stoichiometry & global grazing kernel constants -----
      call self%get_parameter(self%ferat3, 'ferat3', 'mol Fe mol C-1', &
         'iron-to-carbon ratio for zoo + bacterial implicit Fe (must match other instances)', &
         default=2.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_holexp, 'rn_holexp', '', &
         'Holling exponent for grazing', default=2.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gramin, 'rn_gramin', 'mol C L-1', &
         'minimum food (and own-biomass) concentration for grazing/respiration/mortality', &
         default=1.0e-10_rk, minimum=0.0_rk)

      ! ----- Per-instance zoo parameters -----
      call self%get_parameter(self%rn_grazoo, 'rn_grazoo', 'd-1', &
         'maximum specific grazing rate', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_grkzoo, 'rn_grkzoo', 'mol C L-1', &
         'half-saturation for grazing', default=10.0e-6_rk, minimum=0.0_rk)
      self%grkzoo_hol = self%rn_grkzoo ** self%rn_holexp
      self%holexp_is_2 = self%rn_holexp == 2.0_rk
      call self%get_parameter(self%rn_ggezoo, 'rn_ggezoo', '', &
         'gross growth efficiency', default=0.30_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_sigzoo, 'rn_sigzoo', '', &
         'fraction of unassimilated grazing returned to inorganic pools', &
         default=0.68_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_unazoo, 'rn_unazoo', '', &
         'unassimilated grazing fraction', default=0.30_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_reszoo, 'rn_reszoo', 'd-1', &
         'specific basal respiration', default=0.01_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_retzoo, 'rn_retzoo', '', &
         'temperature factor for basal respiration', default=1.0887_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_mutpft, 'rn_mutpft', 'degree_Celsius', &
         'optimum temperature for grazing (Gaussian peak; also Eppley anchor where tgf=1)', default=24.0_rk)
      call self%get_parameter(self%rn_mudpft, 'rn_mudpft', 'degree_Celsius', &
         'temperature growth window width (Gaussian only)', default=20.0_rk, minimum=rtrn)
      call self%get_parameter(self%eppley_t_scale, 'eppley_t_scale', '', &
         'use Eppley T-scaling tgf = bp^(T-rn_mutpft) instead of the PlankTOM Gaussian; with ' // &
         'rn_mutpft 0 and bp = Q10^0.1 it is NEMO PlankTOM6 nn_tgfunc 1 (rn_grazoo is then mu0)', &
         default=.false.)
      call self%get_parameter(self%eppley_bp, 'eppley_bp', '', &
         'Eppley temperature-sensitivity base (1.066 ~ Q10 of 2)', default=1.066_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_denno3, 'rn_denno3', 'mol O2 L-1', &
         'oxygen dependence of denitrification', &
         default=10.0e-6_rk, minimum=0.0_rk)

      call self%get_parameter(self%rn_mlnzoo, 'rn_mlnzoo', 'd-1', &
         'linear mortality rate, added to any closure', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_msqzoo, 'rn_msqzoo', 'd-1 (umol C L-1)-1', &
         'squared mortality rate, added to any closure', default=0.0_rk, minimum=0.0_rk, maximum=100.0_rk)
      call self%get_parameter(self%rn_motorc, 'rn_motorc', '', &
         'mortality temperature factor', default=1.0184_rk, minimum=0.0_rk)
      if (self%is_macrozoo) then
         call self%get_parameter(self%rn_mortor, 'rn_mortor', &
            'd-1, or d-1 (umol C L-1)-1 with nn_morsqu 1', &
            'closure mortality rate constant', default=0.01_rk, minimum=0.0_rk, maximum=100.0_rk)
         call self%get_parameter(self%rn_mokzoo, 'rn_mokzoo', 'mol C L-1', &
            'half-saturation of the implicit predator feeding on this group (NEMO zmokcru, zmokgel)', &
            default=20.0e-6_rk, minimum=0.0_rk)
         if (self%nn_morsqu == 2) then
            call self%get_parameter(self%rn_mortor_partner, 'rn_mortor_partner', 'd-1', &
               'rn_mortor of the partner instance (must match it)', minimum=0.0_rk)
            call self%get_parameter(self%rn_motorc_partner, 'rn_motorc_partner', '', &
               'rn_motorc of the partner instance (must match it)', minimum=0.0_rk)
         end if
      end if
      call self%get_parameter(self%ln_resadd, 'ln_resadd', '', &
         'always subtract respiration from growth instead of NEMO''s refund to a fed animal, ' // &
         'making rn_ggezoo the maximum growth efficiency (must match bgcnul)', default=.false.)
      call self%get_parameter(self%ln_fecap_ratio, 'ln_fecap_ratio', '', &
         'cap assimilation by the Fe:C of the food relative to ferat3 instead of NEMO''s ' // &
         'absolute minfer floor, which stops a rare group from growing (must match bgcnul)', &
         default=.false.)

      ! Aragonite parameters: all zoo apply graze-driven dissolution when they
      ! ingest pte (carrying implicit aragonite at ratio rn_pteara). The pte
      ! instance itself (produces_aragonite=true) ALSO applies growth-time
      ! production and own-respiration dissolution. Defaults on every zoo must
      ! match the pte uea/zooplankton instance.
      call self%get_parameter(self%rn_pteara, 'rn_pteara', 'mol CaCO3 mol C-1', &
         'aragonite-to-organic-carbon ratio (implicit aragonite on pte biomass)', &
         default=0.52_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_disara, 'rn_disara', '', &
         'fraction of aragonite dissolved during loss events', &
         default=0.75_rk, minimum=0.0_rk, maximum=1.0_rk)

      ! Calcite parameters: all zoo apply graze-driven dissolution when they
      ! ingest coc. Defaults must match the cocco uea/phytoplankton instance.
      call self%get_parameter(self%rn_coccal, 'rn_coccal', 'mol CaCO3 mol C-1', &
         'calcification ratio carried implicitly on cocco biomass (graze-driven dissolution path)', &
         default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_discal, 'rn_discal', '', &
         'fraction of cocco calcite dissolved when grazed', &
         default=0.75_rk, minimum=0.0_rk, maximum=1.0_rk)

      ! ----- Per-prey preferences and biomass weights -----
      call get_food_vector(self, self%xpref, 'rn_prfzoo', &
         'grazing preferences in PlankTOM food order', zero_food_vector)
      call get_food_vector(self, self%bms, 'rn_bmspft', &
         'biomass weights in PlankTOM food order', default_bms_vector)

      ! Rescale preferences by biomass weights (matches the legacy rescale_prfzoo).
      totbio  = 0.0_rk
      biowprf = 0.0_rk
      do ifood = 1, nfood
         if (self%xpref(ifood) > rtrn) then
            totbio  = totbio  + self%bms(ifood)
            biowprf = biowprf + self%bms(ifood) * self%xpref(ifood)
         end if
      end do
      if (biowprf > rtrn) self%xpref = self%xpref * totbio / biowprf

      ! ----- Own state -----
      call self%register_state_variable(self%id_c, 'c', 'mol C L-1', 'carbon', minimum=0.0_rk)

      ! Aggregate contributions. Implicit aragonite is carried at fixed ratio
      ! rn_pteara on produces_aragonite biomass (preserves the (1 + rn_pteara)
      ! total_carbon scale used pre-Phase-2). Implicit Fe at ferat3 is NOT
      ! registered in total_iron (preserves the Phase 1b convention so the
      ! 30-d closed-cell conservation report stays comparable).
      if (self%produces_aragonite) then
         call self%add_to_aggregate_variable(standard_variables%total_carbon,     self%id_c, &
            scale_factor=(1.0_rk + self%rn_pteara) * 1.0e6_rk)
      else
         call self%add_to_aggregate_variable(standard_variables%total_carbon,     self%id_c, &
            scale_factor=1.0e6_rk)
      end if
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen,   self%id_c, &
         scale_factor=redfield_nc * 1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_c, &
         scale_factor=redfield_pc * 1.0e6_rk)
      ! Implicit Fe carried at ferat3 on c. Registering it (PISCES convention)
      ! closes the total_iron budget by construction: every graze event that
      ! transfers c between zoo, or between zoo and explicit Fe pools, is now
      ! tracked in the aggregate via the corresponding c changes. Phase 1b's
      ! choice to NOT register this caused the documented -7.6% Fe drift; the
      ! same gap (with opposite sign) is the +50% drift seen in early Phase 2.
      call self%add_to_aggregate_variable(standard_variables%total_iron,       self%id_c, &
         scale_factor=self%ferat3 * 1.0e9_rk)
      ! Contribute to the total zooplankton aggregate (read by macrozoo for the
      ! linear-mortality compabio sum).
      call self%add_to_aggregate_variable(total_zoo_carbon, self%id_c, scale_factor=1.0_rk)

      ! ----- Prey state-deps -----
      do ifood = 1, nfood
         call self%register_state_dependency(self%id_prey_c(ifood), &
            trim(food_codes(ifood)) // '_c', 'mol C L-1', &
            trim(food_codes(ifood)) // ' prey carbon')
         call self%request_coupling(self%id_prey_c(ifood), trim(food_targets(ifood)))
      end do

      call self%register_state_dependency(self%id_sfe, 'sfe', 'mol Fe L-1', 'iron in small POM (poc)')
      call self%register_state_dependency(self%id_bfe, 'bfe', 'mol Fe L-1', 'iron in large POM (goc)')
      call self%register_state_dependency(self%id_ufe, 'ufe', 'mol Fe L-1', 'iron in huge POM (hoc)')
      call self%request_coupling(self%id_sfe, 'pom_small/fe')
      call self%request_coupling(self%id_bfe, 'pom_large/fe')
      call self%request_coupling(self%id_ufe, 'pom_huge/fe')

      do i = 1, 6
         call self%register_state_dependency(self%id_phy_fe(i), trim(phy_codes(i)) // '_fe', &
            'mol Fe L-1', trim(phy_codes(i)) // ' iron')
         call self%register_state_dependency(self%id_phy_ch(i), trim(phy_codes(i)) // '_ch', &
            'g Chl L-1', trim(phy_codes(i)) // ' chlorophyll')
         call self%request_coupling(self%id_phy_fe(i), trim(phy_codes(i)) // '/fe')
         call self%request_coupling(self%id_phy_ch(i), trim(phy_codes(i)) // '/ch')
      end do

      call self%register_state_dependency(self%id_dia_si, 'dia_si', 'mol Si L-1', 'diatom biogenic silica')
      call self%register_state_dependency(self%id_dsi,    'dsi',    'mol Si L-1', 'detrital silicate')
      call self%register_state_dependency(self%id_gon,    'gon',    'mol N L-1',  'nitrogen in large POM')
      call self%register_state_dependency(self%id_cal,    'cal',    'mol C L-1',  'calcite')
      call self%register_state_dependency(self%id_ara,    'ara',    'mol C L-1',  'aragonite')
      call self%request_coupling(self%id_dia_si, 'dia/si')
      call self%request_coupling(self%id_dsi,    'pom_large/si')
      call self%request_coupling(self%id_gon,    'pom_large/n')
      call self%request_coupling(self%id_cal,    'pom_large/cal')
      call self%request_coupling(self%id_ara,    'pom_large/ara')

      ! ----- Dissolved-pool state-deps -----
      call self%register_state_dependency(self%id_din, 'din', 'mol N L-1',  'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1',  'phosphate')
      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_oxy, 'oxy', 'mol O2 L-1', 'oxygen')
      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_dic, &
         standard_variable=standard_variables%mole_concentration_of_dissolved_inorganic_carbon)
      call self%register_state_dependency(self%id_tal, &
         standard_variable=standard_variables%alkalinity_expressed_as_mole_equivalent)
      call self%request_coupling(self%id_din, 'din/n')
      call self%request_coupling(self%id_po4, 'po4/p')
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_oxy, 'oxy/oxy')
      call self%request_coupling(self%id_doc, 'doc/c')

      ! ----- Fecal-pellet target -----
      call self%register_state_dependency(self%id_fec_c, 'fec_c', 'mol C L-1', &
         'fecal-pellet carbon target')
      call self%register_state_dependency(self%id_fec_fe, 'fec_fe', 'mol Fe L-1', &
         'fecal-pellet iron target')
      call self%request_coupling(self%id_fec_c,  trim(pom_instances(self%fecal_size_class)) // '/c')
      call self%request_coupling(self%id_fec_fe, trim(pom_instances(self%fecal_size_class)) // '/fe')
      if (self%fecal_size_class == 1) then
         call self%register_state_dependency(self%id_fec_n, 'fec_n', 'mol N L-1', &
            'fecal-pellet nitrogen target (pom_large only)')
         call self%request_coupling(self%id_fec_n, 'pom_large/n')
      end if

      ! ----- Macrozoo mortality target (pom_huge) -----
      if (self%is_macrozoo) then
         call self%register_state_dependency(self%id_mort_c, 'mort_c', 'mol C L-1', &
            'closure-mortality carbon target (typically pom_huge)')
         call self%register_state_dependency(self%id_mort_fe, 'mort_fe', 'mol Fe L-1', &
            'closure-mortality iron target (typically pom_huge)')
         call self%request_coupling(self%id_mort_c,  'pom_huge/c')
         call self%request_coupling(self%id_mort_fe, 'pom_huge/fe')
         ! no default: the yaml names the partner (gel for cru, cru for gel)
         if (self%nn_morsqu == 2) call self%register_state_dependency(self%id_partner_c, &
            'partner_c', 'mol C L-1', 'carbon of the macrozooplankton sharing the predator')
      end if

      ! ----- Environment + cross-instance aggregates -----
      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_total_phy_c, total_phyto_carbon)
      call self%register_dependency(self%id_total_zoo_c, total_zoo_carbon)

      ! ----- Diagnostics -----
      do ifood = 1, nfood
         call self%register_diagnostic_variable(self%id_diag_graze(ifood), &
            'graze_' // trim(food_codes(ifood)), 'mol C L-1 d-1', &
            'raw grazing rate on ' // trim(food_codes(ifood)))
      end do
      call self%register_diagnostic_variable(self%id_diag_grazoc, 'grazoc', 'mol C L-1 d-1', &
         'total carbon ingestion rate')
      call self%register_diagnostic_variable(self%id_diag_grazof, 'grazof', 'mol Fe L-1 d-1', &
         'total iron ingestion rate')
      call self%register_diagnostic_variable(self%id_diag_mgezoo, 'mgezoo', '1', &
         'gross growth efficiency after carbon and iron constraints')
      call self%register_diagnostic_variable(self%id_diag_reszoo, 'reszoo', 'mol C L-1 d-1', &
         'basal respiration rate')
      call self%register_diagnostic_variable(self%id_diag_tor, 'tor', 'mol C L-1 d-1', &
         'mortality rate (linear, squared and closure)')
      call self%register_diagnostic_variable(self%id_diag_ggezoo, 'ggezoo', '1', &
         'configured baseline gross growth efficiency')
      call self%register_diagnostic_variable(self%id_diag_sigzoo, 'sigzoo', '1', &
         'configured inorganic fraction of grazing remineralisation')
      call self%register_diagnostic_variable(self%id_diag_unazoo, 'unazoo', '1', &
         'configured unassimilated grazing fraction')
      call self%register_diagnostic_variable(self%id_diag_ferat3, 'ferat3', 'mol Fe mol C-1', &
         'configured zooplankton Fe:C ratio')
      call self%register_diagnostic_variable(self%id_diag_pteara, 'pteara', 'mol CaCO3 mol C-1', &
         'configured pteropod aragonite:C ratio')
      call self%register_diagnostic_variable(self%id_diag_disara, 'disara', '1', &
         'configured fraction of grazed aragonite dissolved')
      call self%register_diagnostic_variable(self%id_diag_coccal, 'coccal', 'mol CaCO3 mol C-1', &
         'configured coccolithophore calcite:C ratio')
      call self%register_diagnostic_variable(self%id_diag_discal, 'discal', '1', &
         'configured fraction of grazed calcite dissolved')
      ! Published into the cross-instance total_zoo_fe_regen aggregate so the
      ! selected iron backend sees the full Fe-supply budget.
      call self%register_diagnostic_variable(self%id_diag_fe_regen, 'fe_regen', 'mol Fe L-1 d-1', &
         'dissolved Fe regeneration rate (grafer + reszoo_c * ferat3)')
      call self%add_to_aggregate_variable(total_zoo_fe_regen, self%id_diag_fe_regen)
      call self%add_to_aggregate_variable(total_iron_nonproduction_tendency, self%id_diag_fe_regen)
      call self%register_diagnostic_variable(self%id_diag_po4_nonproduction, 'po4_nonproduction', &
         'mol P L-1 d-1', 'phosphate tendency excluding phytoplankton production uptake')
      call self%register_diagnostic_variable(self%id_diag_din_nonproduction, 'din_nonproduction', &
         'mol N L-1 d-1', 'DIN tendency excluding phytoplankton production uptake')
      call self%add_to_aggregate_variable(total_po4_nonproduction_tendency, self%id_diag_po4_nonproduction)
      call self%add_to_aggregate_variable(total_din_nonproduction_tendency, self%id_diag_din_nonproduction)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_zooplankton), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      integer  :: ifood, i
      real(rk) :: c, temp, sfe, bfe, ufe, gon, dia_si
      real(rk) :: phy_fe(6), phy_ch(6)
      real(rk) :: food(nfood), cmp_food(nfood), graze(nfood), fec_food(nfood)
      real(rk) :: oxy, din, po4, fer
      real(rk) :: tgf, denom, zprozoo, t
      real(rk) :: reszoo_c, grazoc, grazof, grazon
      real(rk) :: mgezoo, grapoc, grarem, grafer
      real(rk) :: tor, compabio, cmp_self
      real(rk) :: partner_c, cmp_partner, tor_partner, w_self, w_partner, mor_self, mor_partner
      real(rk) :: regen, grarsig, fe_regen, denitr
      real(rk) :: nitrfac, aerobic_frac, denitr_rate
      real(rk) :: dy_dic, dy_tal, dy_din, dy_po4, dy_oxy, dy_doc, dy_fer
      real(rk) :: graze_coc, graze_pte
      real(rk) :: loscal_graze, losara_graze, proara_grow, losara_resp
      real(rk) :: fec_fe_ratio, fec_n_flux
      real(rk) :: total_phy_c, total_zoo_c

      real(rk), parameter :: pi = 3.141592653589793_rk

      _LOOP_BEGIN_
         _GET_(self%id_c, c)
         c = max(c, 0.0_rk)

         if (_AVAILABLE_(self%id_temp)) then
            _GET_(self%id_temp, temp)
         else
            temp = self%default_temperature
         end if

         ! ---- Read prey C ----
         do ifood = 1, nfood
            _GET_(self%id_prey_c(ifood), food(ifood))
            food(ifood) = max(food(ifood), 0.0_rk)
         end do

         ! ---- Read prey Fe ratios + ancillaries ----
         _GET_(self%id_sfe, sfe)
         _GET_(self%id_bfe, bfe)
         _GET_(self%id_ufe, ufe)
         _GET_(self%id_gon, gon)
         _GET_(self%id_dia_si, dia_si)
         do i = 1, 6
            _GET_(self%id_phy_fe(i), phy_fe(i))
            _GET_(self%id_phy_ch(i), phy_ch(i))
         end do
         sfe   = max(sfe,   0.0_rk)
         bfe   = max(bfe,   0.0_rk)
         ufe   = max(ufe,   0.0_rk)
         gon   = max(gon,   0.0_rk)
         dia_si = max(dia_si, 0.0_rk)
         do i = 1, 6
            phy_fe(i) = max(phy_fe(i), 0.0_rk)
            phy_ch(i) = max(phy_ch(i), 0.0_rk)
         end do

         _GET_(self%id_oxy, oxy)
         _GET_(self%id_din, din)
         _GET_(self%id_po4, po4)
         _GET_(self%id_fer, fer)
         oxy = max(oxy, 0.0_rk)
         din = max(din, 0.0_rk)
         po4 = max(po4, 0.0_rk)
         fer = max(fer, 0.0_rk)

         ! ---- T factor for grazing: PlankTOM Gaussian, or Eppley anchored at rn_mutpft ----
         if (self%eppley_t_scale) then
            tgf = self%eppley_bp ** (temp - self%rn_mutpft)
         else
            tgf = exp(-((temp - self%rn_mutpft) ** 2) / max(self%rn_mudpft ** 2, rtrn))
         end if

         ! ---- Grazing kernel ----
         cmp_food = max(food - self%rn_gramin, 0.0_rk)
         if (self%rn_holexp == 0.0_rk) then
            denom = 1.0_rk
         else
            ! The general real power (libm pow) was the model's largest cost; rn_holexp is 2 or 1 in practice.
            denom = self%grkzoo_hol
            do ifood = 1, nfood
               t = self%xpref(ifood) * food(ifood)
               if (self%holexp_is_2) then
                  denom = denom + t * t
               elseif (self%rn_holexp == 1.0_rk) then
                  denom = denom + t
               else
                  denom = denom + t ** self%rn_holexp
               end if
            end do
         end if
         zprozoo = self%rn_grazoo * tgf * c / (denom + rtrn)
         do ifood = 1, nfood
            if (self%holexp_is_2) then
               t = self%xpref(ifood) * cmp_food(ifood)
               graze(ifood) = zprozoo * (t * t)
            elseif (self%rn_holexp > 1.0_rk) then
               graze(ifood) = zprozoo * (self%xpref(ifood) * cmp_food(ifood)) ** self%rn_holexp
            else
               graze(ifood) = zprozoo * self%xpref(ifood) * cmp_food(ifood)
            end if
         end do

         ! ---- F:C ratio of each prey ----
         fec_food(jpoc) = sfe / (food(jpoc) + rtrn)
         fec_food(jgoc) = bfe / (food(jgoc) + rtrn)
         fec_food(jhoc) = ufe / (food(jhoc) + rtrn)
         fec_food(jbac:jcru) = self%ferat3
         do i = 1, 6
            fec_food(jdia + i - 1) = phy_fe(i) / (food(jdia + i - 1) + rtrn)
         end do

         ! ---- Aggregate ingestion ----
         grazoc = sum(graze)
         grazof = sum(graze * fec_food)
         grazon = grazoc * redfield_nc           ! n_food = redfield_nc constant

         ! ---- Basal respiration ----
         reszoo_c = self%rn_reszoo * (self%rn_retzoo ** temp) * max(c - self%rn_gramin, 0.0_rk)

         ! ---- Assimilation efficiency (matches update_grazing_fluxes) ----
         if (self%ln_resadd) then
            mgezoo = min(1.0_rk - self%rn_unazoo, self%rn_ggezoo)
         else
            mgezoo = min(1.0_rk - self%rn_unazoo, &
                         self%rn_ggezoo + reszoo_c / (grazoc + rtrn))
         end if
         if (self%ln_fecap_ratio) then
            ! food Fe:C against ferat3, whatever the amount grazed
            mgezoo = min(mgezoo, grazof * (1.0_rk - self%rn_unazoo) &
                         / max(max(grazoc, rtrn) * self%ferat3, tiny(1.0_rk)))
         else
            mgezoo = min(mgezoo, &
                         grazof * (1.0_rk - self%rn_unazoo) / max(grazoc * self%ferat3, minfer))
         end if
         mgezoo = max(mgezoo, 0.0_rk)
         grapoc = grazoc * self%rn_unazoo
         grarem = grazoc * (1.0_rk - mgezoo - self%rn_unazoo)
         grafer = grazof * (1.0_rk - self%rn_unazoo) - self%ferat3 * mgezoo * grazoc

         ! ---- Closure mortality (macrozoo only) ----
         tor = 0.0_rk
         cmp_self = max(c - self%rn_gramin, 0.0_rk)
         if (self%is_macrozoo) then
            if (self%nn_morsqu == 1) then
               tor = self%rn_mortor * 1.0e6_rk * (self%rn_motorc ** temp) * cmp_self ** 2
            else
               _GET_(self%id_total_phy_c, total_phy_c)
               _GET_(self%id_total_zoo_c, total_zoo_c)
               compabio = total_phy_c + total_zoo_c
               mor_self = self%rn_mortor * (self%rn_motorc ** temp)
               tor = mor_self * cmp_self / (self%rn_mokzoo + cmp_self + rtrn) * compabio
               if (self%nn_morsqu == 2) then
                  ! The partner's loss in the same form gives the predator's total intake,
                  ! shared by rn_mortor*rn_motorc**T*c**2: the common group is eaten more and
                  ! a rare one finds a refuge (kill-the-winner), which lets the two coexist.
                  _GET_(self%id_partner_c, partner_c)
                  cmp_partner = max(partner_c - self%rn_gramin, 0.0_rk)
                  mor_partner = self%rn_mortor_partner * (self%rn_motorc_partner ** temp)
                  tor_partner = mor_partner * cmp_partner / (self%rn_mokzoo + cmp_partner + rtrn) * compabio
                  w_self    = mor_self * cmp_self ** 2
                  w_partner = mor_partner * cmp_partner ** 2
                  if (w_self + w_partner > 0.0_rk) tor = (tor + tor_partner) * w_self / (w_self + w_partner)
               end if
            end if
         end if

         ! ---- Linear and squared mortality (the power is costly, so only when used) ----
         if (self%rn_mlnzoo + self%rn_msqzoo > 0.0_rk) &
            tor = tor + (self%rn_mlnzoo + self%rn_msqzoo * 1.0e6_rk * cmp_self) * cmp_self * self%rn_motorc ** temp

         ! ---- Denitrification split (matches phytoplankton.F90 formula) ----
         nitrfac = max(-0.5_rk, (self%rn_denno3 - oxy) / (2.0_rk * self%rn_denno3 + oxy))
         ! (sin(-pi/2) + 1)/2 is exactly 0, so oxic water skips the sin
         if (nitrfac > -0.5_rk) then
            nitrfac = (sin(nitrfac * pi) + 1.0_rk) / 2.0_rk
         else
            nitrfac = 0.0_rk
         end if
         aerobic_frac = 1.0_rk - nitrfac
         denitr_rate  = 0.8_rk * rato2c * nitrfac

         ! ---- Own state dy ----
         _ADD_SOURCE_(self%id_c, (mgezoo * grazoc - reszoo_c - tor) / rday)

         ! ---- Prey C losses ----
         do ifood = 1, nfood
            _ADD_SOURCE_(self%id_prey_c(ifood), -graze(ifood) / rday)
         end do

         ! ---- Prey Fe losses (POM uses variable F:C; phyto via own state) ----
         _ADD_SOURCE_(self%id_sfe, -graze(jpoc) * fec_food(jpoc) / rday)
         _ADD_SOURCE_(self%id_bfe, -graze(jgoc) * fec_food(jgoc) / rday)
         _ADD_SOURCE_(self%id_ufe, -graze(jhoc) * fec_food(jhoc) / rday)
         do i = 1, 6
            _ADD_SOURCE_(self%id_phy_fe(i), -graze(jdia + i - 1) * fec_food(jdia + i - 1) / rday)
            _ADD_SOURCE_(self%id_phy_ch(i), -graze(jdia + i - 1) * phy_ch(i) / (food(jdia + i - 1) + rtrn) / rday)
         end do

         ! ---- Diatom BSi: graze-driven loss to detrital silicate ----
         _ADD_SOURCE_(self%id_dia_si, -graze(jdia) * dia_si / (food(jdia) + rtrn) / rday)
         _ADD_SOURCE_(self%id_dsi,    +graze(jdia) * dia_si / (food(jdia) + rtrn) / rday)

         ! ---- GON Redfield-N closure for GOC grazing ----
         _ADD_SOURCE_(self%id_gon, -graze(jgoc) * redfield_nc / rday)

         ! ---- Fecal-pellet flux ----
         if (grazoc > rtrn) then
            fec_fe_ratio = grazof / grazoc
         else
            fec_fe_ratio = self%ferat3
         end if
         _ADD_SOURCE_(self%id_fec_c,  grapoc / rday)
         _ADD_SOURCE_(self%id_fec_fe, grapoc * fec_fe_ratio / rday)
         if (self%fecal_size_class == 1) then
            fec_n_flux = grapoc * redfield_nc
            _ADD_SOURCE_(self%id_fec_n, fec_n_flux / rday)
         end if

         ! ---- Mortality → pom_huge (macrozoo) or the fecal-pellet pool ----
         if (self%is_macrozoo) then
            _ADD_SOURCE_(self%id_mort_c,  tor / rday)
            _ADD_SOURCE_(self%id_mort_fe, tor * self%ferat3 / rday)
         else
            _ADD_SOURCE_(self%id_fec_c,  tor / rday)
            _ADD_SOURCE_(self%id_fec_fe, tor * self%ferat3 / rday)
            if (self%fecal_size_class == 1) then
               _ADD_SOURCE_(self%id_fec_n, tor * redfield_nc / rday)
            end if
         end if

         ! ---- Dissolved-pool regeneration ----
         ! "regen" = total dissolved + inorganic C/N/P/Fe released from
         ! respiration + unassimilated grazing waste (matches the
         ! organic_respiration zoo contribution `reszoo_c + grarem*sigma`).
         grarsig = grarem * self%rn_sigzoo
         regen   = reszoo_c + grarsig

         dy_dic = regen
         dy_doc = grarem - grarsig
         dy_din = regen * redfield_nc - denitr_rate * regen
         dy_po4 = regen * redfield_pc
         dy_oxy = -rato2c * regen * aerobic_frac
         dy_tal = -alknut * regen + denitr_rate * regen
         dy_fer = grafer + reszoo_c * self%ferat3

         ! ---- Calcite from grazing coc ----
         graze_coc = graze(jcoc)
         if (graze_coc > 0.0_rk) then
            loscal_graze = self%rn_coccal * graze_coc
            _ADD_SOURCE_(self%id_cal, (1.0_rk - self%rn_discal) * loscal_graze / rday)
            dy_dic = dy_dic + self%rn_discal * loscal_graze
            dy_tal = dy_tal + 2.0_rk * self%rn_discal * loscal_graze
         end if

         ! ---- Aragonite from grazing pte ----
         graze_pte = graze(jpte)
         if (graze_pte > 0.0_rk) then
            losara_graze = self%rn_pteara * graze_pte
            _ADD_SOURCE_(self%id_ara, (1.0_rk - self%rn_disara) * losara_graze / rday)
            dy_dic = dy_dic + self%rn_disara * losara_graze
            dy_tal = dy_tal + 2.0_rk * self%rn_disara * losara_graze
         end if

         ! ---- Aragonite production and release by own respiration and mortality (pte only) ----
         if (self%produces_aragonite) then
            proara_grow = self%rn_pteara * mgezoo * grazoc
            losara_resp = self%rn_pteara * (reszoo_c + tor)
            ! Growth-time aragonite production pulls C and TAL out of the dissolved
            ! pools and creates implicit aragonite carried on biomass.
            dy_dic = dy_dic - proara_grow + self%rn_disara * losara_resp
            dy_tal = dy_tal - 2.0_rk * proara_grow + 2.0_rk * self%rn_disara * losara_resp
            _ADD_SOURCE_(self%id_ara, (1.0_rk - self%rn_disara) * losara_resp / rday)
         end if

         _ADD_SOURCE_(self%id_dic, dy_dic / rday)
         _ADD_SOURCE_(self%id_doc, dy_doc / rday)
         _ADD_SOURCE_(self%id_din, dy_din / rday)
         _ADD_SOURCE_(self%id_po4, dy_po4 / rday)
         _ADD_SOURCE_(self%id_oxy, dy_oxy / rday)
         _ADD_SOURCE_(self%id_tal, dy_tal / rday)
         _ADD_SOURCE_(self%id_fer, dy_fer / rday)

         do ifood = 1, nfood
            _SET_DIAGNOSTIC_(self%id_diag_graze(ifood), graze(ifood))
         end do
         _SET_DIAGNOSTIC_(self%id_diag_grazoc,    grazoc)
         _SET_DIAGNOSTIC_(self%id_diag_grazof,    grazof)
         _SET_DIAGNOSTIC_(self%id_diag_mgezoo,    mgezoo)
         _SET_DIAGNOSTIC_(self%id_diag_reszoo,    reszoo_c)
         _SET_DIAGNOSTIC_(self%id_diag_tor,       tor)
         _SET_DIAGNOSTIC_(self%id_diag_ggezoo,    self%rn_ggezoo)
         _SET_DIAGNOSTIC_(self%id_diag_sigzoo,    self%rn_sigzoo)
         _SET_DIAGNOSTIC_(self%id_diag_unazoo,    self%rn_unazoo)
         _SET_DIAGNOSTIC_(self%id_diag_ferat3,    self%ferat3)
         _SET_DIAGNOSTIC_(self%id_diag_pteara,    self%rn_pteara)
         _SET_DIAGNOSTIC_(self%id_diag_disara,    self%rn_disara)
         _SET_DIAGNOSTIC_(self%id_diag_coccal,    self%rn_coccal)
         _SET_DIAGNOSTIC_(self%id_diag_discal,    self%rn_discal)
         _SET_DIAGNOSTIC_(self%id_diag_fe_regen,  grafer + reszoo_c * self%ferat3)
         _SET_DIAGNOSTIC_(self%id_diag_po4_nonproduction, dy_po4)
         _SET_DIAGNOSTIC_(self%id_diag_din_nonproduction, dy_din)
      _LOOP_END_
   end subroutine do

end module uea_zooplankton
