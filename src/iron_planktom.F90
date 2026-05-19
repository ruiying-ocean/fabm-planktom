#include "fabm_driver.h"

! PlankTOM-baseline iron chemistry as a standalone FABM submodel.
!
! Wraps uea_iron::iron_scavenging_redistribution as a pluggable chemistry
! provider for uea_planktom. The biology integration loop in planktom.F90
! reads this submodel's diagnostics (xscave, xscave_to_*, the PISCES-only
! channels are zero here) and applies them inside its own Fe-availability
! limiter — chemistry computes raw rates, biology integrates.
!
! Ligand profile (lat x depth) is computed locally from rn_lig* parameters,
! mirroring NEMO PlankTOM trcini_planktom.F90:732-743. The pisces-only
! diagnostic channels (fer_extra_loss, fer_photolysis_gain, dy_*_coll, fe3,
! fel1) are registered and always zero, so the consumer side does not need
! a backend-aware switch.

module uea_iron_planktom

   use fabm_types
   use uea_shared, only: rtrn, ntracer, &
                         jpfer, jppoc, jpgoc, jphoc, jpcal, jpdsi
   use uea_iron,   only: iron_scavenging_redistribution

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_iron_planktom
      type (type_state_variable_id) :: id_fer
      type (type_state_variable_id) :: id_poc, id_goc, id_hoc
      type (type_state_variable_id) :: id_dsi, id_cal

      type (type_dependency_id)            :: id_temp, id_depth
      type (type_horizontal_dependency_id) :: id_lat

      type (type_diagnostic_variable_id) :: id_xscave
      type (type_diagnostic_variable_id) :: id_xscave_to_sfe, id_xscave_to_bfe, id_xscave_to_ufe
      type (type_diagnostic_variable_id) :: id_fer_extra_loss, id_fer_photolysis_gain
      type (type_diagnostic_variable_id) :: id_dy_sfe_coll, id_dy_bfe_coll, id_dy_ufe_coll
      type (type_diagnostic_variable_id) :: id_fe3, id_fel1
      type (type_diagnostic_variable_id) :: id_ligfer

      real(rk) :: rn_scofer, rn_scmfer
      real(rk) :: rn_ligfrn, rn_ligfrs, rn_ligdpn, rn_ligdps, rn_liglat
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_iron_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do/))

      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_goc, 'goc', 'mol C L-1',  'large particulate organic carbon')
      call self%register_state_dependency(self%id_hoc, 'hoc', 'mol C L-1',  'huge particulate organic carbon')
      call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'biogenic silica')
      call self%register_state_dependency(self%id_cal, 'cal', 'mol C L-1',  'calcite')

      call self%register_dependency(self%id_temp,  standard_variables%temperature)
      call self%register_dependency(self%id_depth, standard_variables%depth)
      call self%register_horizontal_dependency(self%id_lat, standard_variables%latitude)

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

      call self%get_parameter(self%rn_scofer, 'rn_scofer', 'd-1 umol-1 L', &
         'organic-particle scavenging rate constant', default=3.0e-5_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_scmfer, 'rn_scmfer', 'd-1', &
         'constant minimum scavenging rate', default=0.005_rk, minimum=0.0_rk)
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
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_iron_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: fer, poc, goc, hoc, dsi, cal
      real(rk) :: temp, depth_val, lat_val
      real(rk) :: maxlig, ligz, ligfer
      real(rk) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk) :: tr_local(ntracer)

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
      _LOOP_END_
   end subroutine do

end module uea_iron_planktom
