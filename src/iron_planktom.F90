#include "fabm_driver.h"

! PlankTOM-baseline iron chemistry as a standalone FABM submodel.
!
! Wraps uea_iron::iron_scavenging_redistribution and applies dissolved/
! particulate Fe transfers directly. It also owns the joint bacterial +
! chemistry Fe limiter, atmospheric dissolved-Fe surface input and the
! coastal release of iron from the sea floor.
!
! Ligand profile (lat x depth) is computed locally from rn_lig* parameters,
! mirroring NEMO PlankTOM trcini_planktom.F90:732-743. The pisces-only
! diagnostic channels (fer_extra_loss, fer_photolysis_gain, dy_*_coll, fe3,
! fel1) are registered and always zero, so the consumer side does not need
! a backend-aware switch.

module uea_iron_planktom

   use fabm_types
   use uea_shared, only: rday, rtrn, ntracer, total_zoo_fe_regen, &
                         total_iron_nonproduction_tendency, &
                         jpfer, jppoc, jpgoc, jphoc, jpcal, jpdsi
   use uea_iron,   only: iron_scavenging_redistribution, limit_iron_fluxes

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_iron_planktom
      type (type_state_variable_id) :: id_fer
      type (type_state_variable_id) :: id_poc, id_goc, id_hoc
      type (type_state_variable_id) :: id_dsi, id_cal
      type (type_state_variable_id) :: id_sfe, id_bfe, id_ufe

      type (type_dependency_id)            :: id_temp, id_depth
      type (type_dependency_id)            :: id_cell_thickness, id_coastal_fraction
      type (type_dependency_id)            :: id_bac_ubafer, id_bac_rbafer, id_zoo_fe_regen
      type (type_global_dependency_id)      :: id_max_dt
      type (type_horizontal_dependency_id) :: id_lat
      type (type_surface_dependency_id)    :: id_iron_deposition

      type (type_diagnostic_variable_id) :: id_xscave
      type (type_diagnostic_variable_id) :: id_xscave_to_sfe, id_xscave_to_bfe, id_xscave_to_ufe
      type (type_diagnostic_variable_id) :: id_fer_extra_loss, id_fer_photolysis_gain
      type (type_diagnostic_variable_id) :: id_dy_sfe_coll, id_dy_bfe_coll, id_dy_ufe_coll
      type (type_diagnostic_variable_id) :: id_fe3, id_fel1
      type (type_diagnostic_variable_id) :: id_ligfer
      type (type_diagnostic_variable_id) :: id_sedfer
      type (type_diagnostic_variable_id) :: id_fer_nonproduction

      real(rk) :: rn_sedfer, rn_scofer, rn_scmfer
      real(rk) :: rn_ligfrn, rn_ligfrs, rn_ligdpn, rn_ligdps, rn_liglat
      real(rk) :: iron_source, default_maximum_time_step
   contains
      procedure :: initialize
      procedure :: do
      procedure :: do_surface
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_iron_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do, source_do_surface/))

      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_goc, 'goc', 'mol C L-1',  'large particulate organic carbon')
      call self%register_state_dependency(self%id_hoc, 'hoc', 'mol C L-1',  'huge particulate organic carbon')
      call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'biogenic silica')
      call self%register_state_dependency(self%id_cal, 'cal', 'mol C L-1',  'calcite')
      call self%register_state_dependency(self%id_sfe, 'sfe', 'mol Fe L-1', 'iron in small particulate organic matter')
      call self%register_state_dependency(self%id_bfe, 'bfe', 'mol Fe L-1', 'iron in large particulate organic matter')
      call self%register_state_dependency(self%id_ufe, 'ufe', 'mol Fe L-1', 'iron in huge particulate organic matter')

      call self%register_dependency(self%id_temp,  standard_variables%temperature)
      call self%register_dependency(self%id_depth, standard_variables%depth)
      call self%register_horizontal_dependency(self%id_lat, standard_variables%latitude)
      call self%register_dependency(self%id_max_dt, standard_variables%maximum_time_step, required=.false.)
      call self%register_dependency(self%id_bac_ubafer, 'bac_ubafer', 'mol Fe L-1 d-1', &
         'bacterial Fe uptake from the dissolved pool')
      call self%register_dependency(self%id_bac_rbafer, 'bac_rbafer', 'mol Fe L-1 d-1', &
         'bacterial Fe regeneration to the dissolved pool')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_poc, 'pom_small/c')
      call self%request_coupling(self%id_goc, 'pom_large/c')
      call self%request_coupling(self%id_hoc, 'pom_huge/c')
      call self%request_coupling(self%id_dsi, 'pom_large/si')
      call self%request_coupling(self%id_cal, 'pom_large/cal')
      call self%request_coupling(self%id_sfe, 'pom_small/fe')
      call self%request_coupling(self%id_bfe, 'pom_large/fe')
      call self%request_coupling(self%id_ufe, 'pom_huge/fe')
      call self%request_coupling(self%id_bac_ubafer, 'bacteria/ubafer')
      call self%request_coupling(self%id_bac_rbafer, 'bacteria/rbafer')
      call self%register_dependency(self%id_zoo_fe_regen, total_zoo_fe_regen)
      call self%register_dependency(self%id_iron_deposition, 'iron_deposition_flux', 'mol Fe m-2 s-1', &
         'dissolved iron deposition flux from atmospheric dust', required=.false.)
      call self%register_dependency(self%id_cell_thickness, standard_variables%cell_thickness)
      call self%register_dependency(self%id_coastal_fraction, 'coastal_sediment_fraction', '1', &
         'sea-floor area in the cell as a fraction of cell area (bathy in NEMO bathy.orca.nc)', &
         required=.false.)

      call self%register_diagnostic_variable(self%id_xscave,        'xscave',        'mol Fe L-1 d-1', &
         'total Fe scavenging loss from dissolved pool')
      call self%register_diagnostic_variable(self%id_xscave_to_sfe, 'xscave_to_sfe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to SFE')
      call self%register_diagnostic_variable(self%id_xscave_to_bfe, 'xscave_to_bfe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to BFE')
      call self%register_diagnostic_variable(self%id_xscave_to_ufe, 'xscave_to_ufe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to UFE')
      call self%register_diagnostic_variable(self%id_fer_extra_loss,      'fer_extra_loss',      'mol Fe L-1 d-1', &
         'irreversible Fe loss (precipitation + coastal scavenging; zero in PlankTOM baseline)')
      call self%register_diagnostic_variable(self%id_fer_photolysis_gain, 'fer_photolysis_gain', 'mol Fe L-1 d-1', &
         'photolytic Fe return to dissolved pool (zero in PlankTOM baseline)')
      call self%register_diagnostic_variable(self%id_dy_sfe_coll, 'dy_sfe_coll', 'mol Fe L-1 d-1', &
         'colloidal pumping to SFE (zero in PlankTOM baseline)')
      call self%register_diagnostic_variable(self%id_dy_bfe_coll, 'dy_bfe_coll', 'mol Fe L-1 d-1', &
         'colloidal pumping to BFE (zero in PlankTOM baseline)')
      call self%register_diagnostic_variable(self%id_dy_ufe_coll, 'dy_ufe_coll', 'mol Fe L-1 d-1', &
         'colloidal pumping to UFE (zero in PlankTOM baseline)')
      call self%register_diagnostic_variable(self%id_fe3,    'fe3',    'mol Fe L-1', 'free Fe3+ (zero in PlankTOM baseline)')
      call self%register_diagnostic_variable(self%id_fel1,   'fel1',   'mol Fe L-1', 'ligand-bound Fe (zero in PlankTOM baseline)')
      call self%register_diagnostic_variable(self%id_ligfer, 'ligfer', 'mol Fe L-1', 'local iron-binding ligand concentration')
      call self%register_diagnostic_variable(self%id_sedfer, 'sedfer', 'mol Fe L-1 d-1', &
         'coastal release of iron from the sea floor')
      call self%register_diagnostic_variable(self%id_fer_nonproduction, 'fer_nonproduction', &
         'mol Fe L-1 d-1', 'dissolved iron tendency excluding phytoplankton production uptake')
      call self%add_to_aggregate_variable(total_iron_nonproduction_tendency, self%id_fer_nonproduction)

      call self%get_parameter(self%rn_sedfer, 'rn_sedfer', 'mol L-1 m d-1', &
         'coastal release of iron per unit sea-floor area', default=1.0e-11_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_scofer, 'rn_scofer', 'd-1 umol-1 L', &
         'organic-particle scavenging rate constant', default=3.0e-3_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_scmfer, 'rn_scmfer', 'd-1', &
         'constant minimum scavenging rate', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ligfrn, 'rn_ligfrn', 'mol L-1', &
         'subsurface iron-binding ligand concentration north of rn_liglat', &
         default=0.8e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ligfrs, 'rn_ligfrs', 'mol L-1', &
         'subsurface iron-binding ligand concentration in the Southern Ocean', &
         default=0.5e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ligdpn, 'rn_ligdpn', 'm', &
         'depth at which ligand concentration starts ramping up north of rn_liglat', &
         default=100.0_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_ligdps, 'rn_ligdps', 'm', &
         'depth at which ligand concentration starts ramping up in the Southern Ocean', &
         default=300.0_rk, minimum=1.0_rk)
      call self%get_parameter(self%rn_liglat, 'rn_liglat', 'degree', &
         'northern boundary of Southern Ocean ligand regime (degrees south, positive)', &
         default=40.0_rk)
      call self%get_parameter(self%iron_source, 'iron_source', 'mol Fe m-2 d-1', &
         'prescribed dissolved iron deposition flux at the surface', default=0.0_rk)
      call self%get_parameter(self%default_maximum_time_step, 'default_maximum_time_step', 's', &
         'fallback time scale when the host does not provide maximum_time_step', &
         default=86400.0_rk, minimum=0.0_rk)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_iron_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: fer, poc, goc, hoc, dsi, cal
      real(rk) :: temp, depth_val, lat_val
      real(rk) :: maxlig, ligz, ligfer
      real(rk) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk) :: ubafer, rbafer, zoo_fe_regen
      real(rk) :: fer_extra_loss, fer_photolysis_gain
      real(rk) :: max_dt, limiter_dt_days, dy_fer
      real(rk) :: coastal_fraction, cell_thickness, expide, denitide, sedfer
      real(rk) :: tr_local(ntracer)

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, rtrn)
      else
         max_dt = max(self%default_maximum_time_step, rtrn)
      end if
      limiter_dt_days = max(max_dt / rday, rtrn)

      _LOOP_BEGIN_
         _GET_(self%id_fer, fer)
         _GET_(self%id_poc, poc)
         _GET_(self%id_goc, goc)
         _GET_(self%id_hoc, hoc)
         _GET_(self%id_dsi, dsi)
         _GET_(self%id_cal, cal)
         _GET_(self%id_temp,  temp)
         _GET_(self%id_depth, depth_val)
         _GET_HORIZONTAL_(self%id_lat, lat_val)

         ! Lat x depth ligand field (NEMO PlankTOM trcini_planktom.F90:732-743).
         ! North of rn_liglat: maxlig = rn_ligfrn at depth rn_ligdpn.
         ! South of rn_liglat: maxlig ramps to rn_ligfrs over a 10-degree band;
         !                     ligz ramps to rn_ligdps.
         maxlig = self%rn_ligfrs + min(max(lat_val + self%rn_liglat, 0.0_rk), 10.0_rk) / 10.0_rk &
                  * (self%rn_ligfrn - self%rn_ligfrs)
         ligz   = self%rn_ligdpn + min(max(-lat_val - self%rn_liglat, 0.0_rk), 10.0_rk) / 10.0_rk &
                  * (self%rn_ligdps - self%rn_ligdpn)
         ligfer = max(min(depth_val - ligz, ligz), 0.0_rk) / ligz * maxlig

         ! Build a minimal tr() vector for the existing kernel. Only indices the
         ! kernel actually touches are populated; the rest stay zero.
         tr_local = 0.0_rk
         tr_local(jpfer) = fer
         tr_local(jppoc) = poc
         tr_local(jpgoc) = goc
         tr_local(jphoc) = hoc
         tr_local(jpcal) = cal
         tr_local(jpdsi) = dsi

         call iron_scavenging_redistribution(tr_local, temp, ligfer, self%rn_scmfer, self%rn_scofer, &
            xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe)

         _GET_(self%id_bac_ubafer, ubafer)
         _GET_(self%id_bac_rbafer, rbafer)
         _GET_(self%id_zoo_fe_regen, zoo_fe_regen)
         fer_extra_loss = 0.0_rk
         fer_photolysis_gain = 0.0_rk
         call limit_iron_fluxes(fer, limiter_dt_days, zoo_fe_regen, rbafer, ubafer, &
            xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, &
            fer_extra_loss, fer_photolysis_gain)

         dy_fer = rbafer - ubafer - xscave
         dy_fer = max(dy_fer, -(fer - 1.0e-13_rk) / limiter_dt_days)

         ! Coastal release of iron (NEMO PlankTOM trcini_planktom.F90:258-366):
         ! rn_sedfer per unit sea-floor area, at full strength down to 125 m and
         ! decreasing below. It enters the budget like depfer in NEMO's bgcnul.
         sedfer = 0.0_rk
         if (_AVAILABLE_(self%id_coastal_fraction)) then
            _GET_(self%id_coastal_fraction, coastal_fraction)
            _GET_(self%id_cell_thickness, cell_thickness)
            expide   = min(8.0_rk, (max(depth_val, rtrn) / 500.0_rk)**(-1.5_rk))
            denitide = -0.9543_rk + 0.7662_rk * log(expide) - 0.235_rk * log(expide)**2
            sedfer   = self%rn_sedfer * max(coastal_fraction, 0.0_rk) * exp(denitide) / 0.6858_rk &
                       / max(cell_thickness, rtrn)
         end if
         dy_fer = dy_fer + sedfer
         _ADD_SOURCE_(self%id_fer, dy_fer / rday)
         _ADD_SOURCE_(self%id_sfe, xscave_to_sfe / rday)
         _ADD_SOURCE_(self%id_bfe, xscave_to_bfe / rday)
         _ADD_SOURCE_(self%id_ufe, xscave_to_ufe / rday)

         _SET_DIAGNOSTIC_(self%id_xscave,        xscave)
         _SET_DIAGNOSTIC_(self%id_xscave_to_sfe, xscave_to_sfe)
         _SET_DIAGNOSTIC_(self%id_xscave_to_bfe, xscave_to_bfe)
         _SET_DIAGNOSTIC_(self%id_xscave_to_ufe, xscave_to_ufe)
         _SET_DIAGNOSTIC_(self%id_fer_extra_loss,      0.0_rk)
         _SET_DIAGNOSTIC_(self%id_fer_photolysis_gain, 0.0_rk)
         _SET_DIAGNOSTIC_(self%id_dy_sfe_coll, 0.0_rk)
         _SET_DIAGNOSTIC_(self%id_dy_bfe_coll, 0.0_rk)
         _SET_DIAGNOSTIC_(self%id_dy_ufe_coll, 0.0_rk)
         _SET_DIAGNOSTIC_(self%id_fe3,    0.0_rk)
         _SET_DIAGNOSTIC_(self%id_fel1,   0.0_rk)
         _SET_DIAGNOSTIC_(self%id_ligfer, ligfer)
         _SET_DIAGNOSTIC_(self%id_sedfer, sedfer)
         _SET_DIAGNOSTIC_(self%id_fer_nonproduction, dy_fer)
      _LOOP_END_
   end subroutine do

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_iron_planktom), intent(in) :: self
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

end module uea_iron_planktom
