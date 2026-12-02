#include "fabm_driver.h"

! PlankTOM-baseline sediment pools and bottom remineralisation as a standalone
! FABM submodel.
!
! Owns 10 bottom state variables (sed_dsi, sed_cal, sed_ara, sed_gon, sed_sfe,
! sed_bfe, sed_ufe, sed_poc, sed_goc, sed_hoc). Receives sinking POM
! deposition via uea/pom's `bc/bfe/bn/bcal/bara/bsi` state-dependency
! couplings, which are now wired to this model instead of planktom.
!
! Mirrors fabm-plus/extern/pisces/src/sediment.F90 layout (bottom-only model
! with state dependencies on the dissolved tracers it returns fluxes to). The
! CaCO3 dissolution rate is driven by water-column omega_cal/omega_ara from
! the carbonate chemistry submodel rather than recomputing speciation locally.

module uea_sediment_planktom

   use fabm_types
   use uea_shared, only: ntracer, jpoxy, jpsil, jpbac, &
      jpdsi, jpcal, jpara, jpgon, jpsfe, jpbfe, jpufe, jppoc, jpgoc, jphoc, &
      rday, rtrn, redfield_nc, redfield_pc
   use uea_sediment, only: sediment_remineralisation, limit_sediment_remineralisation, &
      sediment_water_fluxes

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_sediment_planktom
      ! Sediment pools (bottom area densities, mol m-2)
      type (type_bottom_state_variable_id) :: id_sed_dsi, id_sed_cal, id_sed_ara
      type (type_bottom_state_variable_id) :: id_sed_gon, id_sed_sfe, id_sed_bfe, id_sed_ufe
      type (type_bottom_state_variable_id) :: id_sed_poc, id_sed_goc, id_sed_hoc

      ! Particle pelagic state deps — read at the bottom cell to drive the
      ! deposition limiter and (in sediment_remineralisation) to compute
      ! pore-water-equivalent concentrations.
      type (type_state_variable_id) :: id_poc, id_sfe, id_goc, id_gon, id_bfe, id_hoc, id_ufe
      type (type_state_variable_id) :: id_cal, id_ara, id_dsi

      ! Dissolved pelagic state deps — read for remineralisation forcings
      ! (oxy, bac, sil) and written for bottom return fluxes.
      type (type_state_variable_id) :: id_oxy, id_bac, id_sil
      type (type_state_variable_id) :: id_po4, id_din, id_fer, id_dic, id_tal

      type (type_dependency_id)        :: id_temp, id_omega_cal, id_omega_ara
      type (type_dependency_id)        :: id_cell_thickness
      type (type_horizontal_dependency_id) :: id_dep_poc, id_dep_goc, id_dep_hoc
      type (type_horizontal_dependency_id) :: id_dep_gon, id_dep_sfe, id_dep_bfe, id_dep_ufe
      type (type_horizontal_dependency_id) :: id_dep_dsi, id_dep_cal, id_dep_ara
      type (type_global_dependency_id) :: id_max_dt

      real(rk) :: rn_mutbac, rn_mudbac
      logical  :: eppley_t_scale
      real(rk) :: eppley_bp
      real(rk) :: rn_grabac, rn_rembac, rn_kmobac
      real(rk) :: rn_gbapoc, rn_gbagoc, rn_gbahoc, rn_gbagon
      real(rk) :: rn_remdsi
      real(rk) :: rn_lyscal, rn_lysara, rn_lyoco3
      real(rk) :: rn_snkpoc, rn_snkgoc, rn_snkhoc
      real(rk) :: rn_gramin

      real(rk) :: default_temperature
      real(rk) :: default_bottom_cell_thickness, default_maximum_time_step
   contains
      procedure :: initialize
      procedure :: do_bottom
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_sediment_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do_bottom/))

      call self%register_state_variable(self%id_sed_dsi, 'sed_dsi', 'mol Si m-2', 'sediment pool of detrital silicate', &
         initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_cal, 'sed_cal', 'mol C m-2', 'sediment pool of calcite', &
         initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_ara, 'sed_ara', 'mol C m-2', 'sediment pool of aragonite', &
         initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_gon, 'sed_gon', 'mol N m-2', &
         'sediment pool of nitrogen in large particulate organic matter', initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_sfe, 'sed_sfe', 'mol Fe m-2', &
         'sediment pool of iron in small particulate organic matter', initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_bfe, 'sed_bfe', 'mol Fe m-2', &
         'sediment pool of iron in large particulate organic matter', initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_ufe, 'sed_ufe', 'mol Fe m-2', &
         'sediment pool of iron in huge particulate organic matter', initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_poc, 'sed_poc', 'mol C m-2', &
         'sediment pool of small particulate organic carbon', initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_goc, 'sed_goc', 'mol C m-2', &
         'sediment pool of large particulate organic carbon', initial_value=0.0_rk, minimum=0.0_rk)
      call self%register_state_variable(self%id_sed_hoc, 'sed_hoc', 'mol C m-2', &
         'sediment pool of huge particulate organic carbon', initial_value=0.0_rk, minimum=0.0_rk)

      ! Particle pelagic state deps (typically coupled to pom_*/c, pom_*/fe, ...)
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

      ! Dissolved pelagic state deps
      call self%register_state_dependency(self%id_oxy, 'oxy', 'mol O2 L-1', 'dissolved oxygen')
      call self%register_state_dependency(self%id_bac, 'bac', 'mol C L-1',  'bacteria carbon')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'silicate')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1',  'phosphate')
      call self%register_state_dependency(self%id_din, 'din', 'mol N L-1',  'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1',  'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity')

      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)
      call self%register_dependency(self%id_omega_cal, 'omega_cal', '1', 'calcite saturation state')
      call self%register_dependency(self%id_omega_ara, 'omega_ara', '1', 'aragonite saturation state')
      call self%register_dependency(self%id_cell_thickness, standard_variables%cell_thickness, required=.false.)
      call self%register_dependency(self%id_max_dt, standard_variables%maximum_time_step, required=.false.)
      call self%register_dependency(self%id_dep_poc, 'dep_poc', 'mol C m-2 s-1', &
         'exact small-particle carbon deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_goc, 'dep_goc', 'mol C m-2 s-1', &
         'exact large-particle carbon deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_hoc, 'dep_hoc', 'mol C m-2 s-1', &
         'exact huge-particle carbon deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_gon, 'dep_gon', 'mol N m-2 s-1', &
         'exact large-particle nitrogen deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_sfe, 'dep_sfe', 'mol Fe m-2 s-1', &
         'exact small-particle iron deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_bfe, 'dep_bfe', 'mol Fe m-2 s-1', &
         'exact large-particle iron deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_ufe, 'dep_ufe', 'mol Fe m-2 s-1', &
         'exact huge-particle iron deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_dsi, 'dep_dsi', 'mol Si m-2 s-1', &
         'exact detrital-silica deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_cal, 'dep_cal', 'mol C m-2 s-1', &
         'exact calcite deposition flux', required=.false.)
      call self%register_dependency(self%id_dep_ara, 'dep_ara', 'mol C m-2 s-1', &
         'exact aragonite deposition flux', required=.false.)

      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_poc, 'pom_small/c')
      call self%request_coupling(self%id_sfe, 'pom_small/fe')
      call self%request_coupling(self%id_goc, 'pom_large/c')
      call self%request_coupling(self%id_gon, 'pom_large/n')
      call self%request_coupling(self%id_bfe, 'pom_large/fe')
      call self%request_coupling(self%id_hoc, 'pom_huge/c')
      call self%request_coupling(self%id_ufe, 'pom_huge/fe')
      call self%request_coupling(self%id_cal, 'pom_large/cal')
      call self%request_coupling(self%id_ara, 'pom_large/ara')
      call self%request_coupling(self%id_dsi, 'pom_large/si')
      call self%request_coupling(self%id_oxy, 'oxy/oxy')
      call self%request_coupling(self%id_bac, 'bacteria/bac')
      call self%request_coupling(self%id_sil, 'sil/si')
      call self%request_coupling(self%id_po4, 'po4/p')
      call self%request_coupling(self%id_din, 'din/n')
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_dic, 'dic/c')
      call self%request_coupling(self%id_tal, 'tal/tal')
      call self%request_coupling(self%id_omega_cal, 'carbonate/omega_cal')
      call self%request_coupling(self%id_omega_ara, 'carbonate/omega_ara')
      call self%request_coupling(self%id_dep_poc, 'pom_small/bottom_c_flux')
      call self%request_coupling(self%id_dep_goc, 'pom_large/bottom_c_flux')
      call self%request_coupling(self%id_dep_hoc, 'pom_huge/bottom_c_flux')
      call self%request_coupling(self%id_dep_gon, 'pom_large/bottom_n_flux')
      call self%request_coupling(self%id_dep_sfe, 'pom_small/bottom_fe_flux')
      call self%request_coupling(self%id_dep_bfe, 'pom_large/bottom_fe_flux')
      call self%request_coupling(self%id_dep_ufe, 'pom_huge/bottom_fe_flux')
      call self%request_coupling(self%id_dep_dsi, 'pom_large/bottom_si_flux')
      call self%request_coupling(self%id_dep_cal, 'pom_large/bottom_cal_flux')
      call self%request_coupling(self%id_dep_ara, 'pom_large/bottom_ara_flux')

      call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id_sed_dsi, scale_factor=1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed_cal, scale_factor=1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed_ara, scale_factor=1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed_poc, scale_factor=1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed_goc, scale_factor=1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_sed_hoc, scale_factor=1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_sed_gon, scale_factor=1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_sed_poc, &
         scale_factor=redfield_nc * 1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_sed_hoc, &
         scale_factor=redfield_nc * 1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_sed_poc, &
         scale_factor=redfield_pc * 1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_sed_goc, &
         scale_factor=redfield_pc * 1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_sed_hoc, &
         scale_factor=redfield_pc * 1000.0_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_sed_sfe, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_sed_bfe, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_sed_ufe, scale_factor=1.0e6_rk)

      call self%get_parameter(self%rn_mutbac, 'rn_mutbac', 'degree_Celsius', &
         'optimum temperature for sediment bacterial remineralisation', default=15.20_rk)
      call self%get_parameter(self%rn_mudbac, 'rn_mudbac', 'degree_Celsius', &
         'temperature window width for sediment bacterial remineralisation (Gaussian only)', default=30.5_rk)
      call self%get_parameter(self%eppley_t_scale, 'eppley_t_scale', '', &
         'use Eppley T-scaling tgf = bp^(T-rn_mutbac) instead of the PlankTOM Gaussian ' // &
         '(must match bacteria)', default=.false.)
      call self%get_parameter(self%eppley_bp, 'eppley_bp', '', &
         'Eppley temperature-sensitivity base (1.066 ~ Q10 of 2)', default=1.066_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_grabac, 'rn_grabac', 'd-1', &
         'maximum bacterial grazing rate', default=4.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rembac, 'rn_rembac', 'mol C L-1', &
         'bacteria floor for the sediment remineralisation rate', default=0.65e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_kmobac, 'rn_kmobac', 'mol O2 L-1', &
         'half-saturation constant of bacterial substrate uptake', default=45.0e-6_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbapoc, 'rn_gbapoc', '', &
         'POC bacterial uptake preference', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbagoc, 'rn_gbagoc', '', &
         'GOC bacterial uptake preference', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbahoc, 'rn_gbahoc', '', &
         'HOC bacterial uptake preference', default=8.76_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gbagon, 'rn_gbagon', '', &
         'GON bacterial uptake preference', default=11.42_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_remdsi, 'rn_remdsi', 'd-1', &
         'biogenic silica remineralisation rate constant', default=0.2_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_lyoco3, 'rn_lyoco3', '', &
         'CaCO3 dissolution rate exponent on (1 - omega)', default=2.0_rk)
      call self%get_parameter(self%rn_lyscal, 'rn_lyscal', 'd-1', &
         'sediment calcite dissolution rate constant', default=0.253_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_lysara, 'rn_lysara', 'd-1', &
         'sediment aragonite dissolution rate constant', default=0.253_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkpoc, 'rn_snkpoc', 'm d-1', &
         'small POM sinking speed used for deposition CFL cap', default=10.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkgoc, 'rn_snkgoc', 'm d-1', &
         'large POM sinking speed used for deposition CFL cap', default=50.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_snkhoc, 'rn_snkhoc', 'm d-1', &
         'huge POM sinking speed used for deposition CFL cap', default=150.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_gramin, 'rn_gramin', 'mol C L-1', &
         'pool floor concentration used by the sediment remineralisation limiter', &
         default=1.0e-10_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
      call self%get_parameter(self%default_bottom_cell_thickness, 'default_bottom_cell_thickness', 'm', &
         'bottom-cell thickness used to convert sediment area pools when the host does not provide cell thickness', &
         default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_maximum_time_step, 'default_maximum_time_step', 's', &
         'fallback time scale used when the host does not supply standard_variables%maximum_time_step', &
         default=86400.0_rk, minimum=0.0_rk)
   end subroutine initialize

   subroutine do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class (type_uea_sediment_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_

      real(rk) :: tr(ntracer), sed(ntracer), sed_conc(ntracer), rem(ntracer)
      real(rk) :: dep_area(ntracer), sediment_source(ntracer)
      real(rk) :: temp, h, max_dt, omega_cal, omega_ara, tgf_bac
      real(rk) :: ws_poc_eff, ws_goc_eff, ws_hoc_eff
      real(rk) :: sil_flux, po4_flux, oxy_flux, din_flux, fer_flux, dic_flux, tal_flux

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, rtrn)
      else
         max_dt = max(self%default_maximum_time_step, rtrn)
      end if

      _BOTTOM_LOOP_BEGIN_

         tr = 0.0_rk
         _GET_(self%id_oxy, tr(jpoxy))
         _GET_(self%id_bac, tr(jpbac))
         _GET_(self%id_sil, tr(jpsil))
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
         tr = max(tr, 0.0_rk)

         if (_AVAILABLE_(self%id_temp)) then
            _GET_(self%id_temp, temp)
         else
            temp = self%default_temperature
         end if
         if (_AVAILABLE_(self%id_cell_thickness)) then
            _GET_(self%id_cell_thickness, h)
         else
            h = self%default_bottom_cell_thickness
         end if
         h = max(h, rtrn)
         _GET_(self%id_omega_cal, omega_cal)
         _GET_(self%id_omega_ara, omega_ara)

         sed = 0.0_rk
         sed_conc = 0.0_rk
         _GET_BOTTOM_(self%id_sed_dsi, sed(jpdsi));   sed(jpdsi) = max(sed(jpdsi), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_cal, sed(jpcal));   sed(jpcal) = max(sed(jpcal), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_ara, sed(jpara));   sed(jpara) = max(sed(jpara), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_gon, sed(jpgon));   sed(jpgon) = max(sed(jpgon), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_sfe, sed(jpsfe));   sed(jpsfe) = max(sed(jpsfe), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_bfe, sed(jpbfe));   sed(jpbfe) = max(sed(jpbfe), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_ufe, sed(jpufe));   sed(jpufe) = max(sed(jpufe), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_poc, sed(jppoc));   sed(jppoc) = max(sed(jppoc), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_goc, sed(jpgoc));   sed(jpgoc) = max(sed(jpgoc), 0.0_rk)
         _GET_BOTTOM_(self%id_sed_hoc, sed(jphoc));   sed(jphoc) = max(sed(jphoc), 0.0_rk)
         sed_conc(jpdsi:jphoc) = sed(jpdsi:jphoc) / (1000.0_rk * h)

         ! Reconstruct deposition for the standalone fallback. When coupled,
         ! replace its entries with the exact element fluxes retained by the
         ! three POM column sweeps.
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
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_poc)) &
            _GET_HORIZONTAL_(self%id_dep_poc, dep_area(jppoc))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_goc)) &
            _GET_HORIZONTAL_(self%id_dep_goc, dep_area(jpgoc))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_hoc)) &
            _GET_HORIZONTAL_(self%id_dep_hoc, dep_area(jphoc))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_gon)) &
            _GET_HORIZONTAL_(self%id_dep_gon, dep_area(jpgon))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_sfe)) &
            _GET_HORIZONTAL_(self%id_dep_sfe, dep_area(jpsfe))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_bfe)) &
            _GET_HORIZONTAL_(self%id_dep_bfe, dep_area(jpbfe))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_ufe)) &
            _GET_HORIZONTAL_(self%id_dep_ufe, dep_area(jpufe))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_dsi)) &
            _GET_HORIZONTAL_(self%id_dep_dsi, dep_area(jpdsi))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_cal)) &
            _GET_HORIZONTAL_(self%id_dep_cal, dep_area(jpcal))
         if (_AVAILABLE_HORIZONTAL_(self%id_dep_ara)) &
            _GET_HORIZONTAL_(self%id_dep_ara, dep_area(jpara))

         if (self%eppley_t_scale) then
            tgf_bac = self%eppley_bp ** (temp - self%rn_mutbac)
         else
            tgf_bac = exp(-((temp - self%rn_mutbac) ** 2) / max(self%rn_mudbac ** 2, rtrn))
         end if
         call sediment_remineralisation(tr, sed_conc, temp, omega_cal, omega_ara, &
            tgf_bac, self%rn_grabac, self%rn_rembac, self%rn_kmobac, &
            self%rn_gbapoc, self%rn_gbagoc, self%rn_gbahoc, self%rn_gbagon, &
            self%rn_remdsi, self%rn_lyscal, self%rn_lysara, self%rn_lyoco3, rem)

         call limit_sediment_remineralisation(sed, dep_area, h, max_dt, self%rn_gramin, rem, sediment_source)

         _ADD_BOTTOM_SOURCE_(self%id_sed_dsi, sediment_source(jpdsi))
         _ADD_BOTTOM_SOURCE_(self%id_sed_cal, sediment_source(jpcal))
         _ADD_BOTTOM_SOURCE_(self%id_sed_ara, sediment_source(jpara))
         _ADD_BOTTOM_SOURCE_(self%id_sed_gon, sediment_source(jpgon))
         _ADD_BOTTOM_SOURCE_(self%id_sed_sfe, sediment_source(jpsfe))
         _ADD_BOTTOM_SOURCE_(self%id_sed_bfe, sediment_source(jpbfe))
         _ADD_BOTTOM_SOURCE_(self%id_sed_ufe, sediment_source(jpufe))
         _ADD_BOTTOM_SOURCE_(self%id_sed_poc, sediment_source(jppoc))
         _ADD_BOTTOM_SOURCE_(self%id_sed_goc, sediment_source(jpgoc))
         _ADD_BOTTOM_SOURCE_(self%id_sed_hoc, sediment_source(jphoc))

         call sediment_water_fluxes(tr, max_dt, rem, sil_flux, po4_flux, &
            oxy_flux, din_flux, fer_flux, dic_flux, tal_flux)

         _ADD_BOTTOM_FLUX_(self%id_sil, sil_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id_po4, po4_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id_oxy, oxy_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id_din, din_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id_fer, fer_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id_dic, dic_flux * h / rday)
         _ADD_BOTTOM_FLUX_(self%id_tal, tal_flux * h / rday)

      _BOTTOM_LOOP_END_
   end subroutine do_bottom

end module uea_sediment_planktom
