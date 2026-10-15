#include "fabm_driver.h"

! PlankTOM-baseline CaCO3 (calcite + aragonite) dissolution as a standalone
! FABM submodel.
!
! Reads omega_cal/omega_ara as dependencies (typically published by
! uea_carbonate_planktom or a swappable chemistry backend) and writes
! dissolution sources onto coupled cal, ara, dic, and tal state variables.
!
! Per-pool rate rem = rn_ly[s|a]al * C * max(1 - omega, 0) ** rn_lyoco3 (per
! day), capped at the pool size (implicit one-day positivity cap). NEMO
! PlankTOM bgclys.F90:171 raises the whole product C*k/rjjss*(1-omega) to
! rn_lyoco3, which leaves CaCO3 an e-folding time of ~1e10 years; its namelist
! calls rn_lyscal a maximum rate in 1/d, so the exponent belongs on (1 - omega).
! Splits cleanly along the same boundary as
! fabm-plus/extern/pisces/src/calcite_dissolution.F90.

module uea_caco3_dissolution_planktom

   use fabm_types
   use uea_shared, only: rday

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_caco3_dissolution_planktom
      type (type_state_variable_id)      :: id_cal, id_ara, id_dic, id_tal
      type (type_dependency_id)          :: id_omega_cal, id_omega_ara
      type (type_diagnostic_variable_id) :: id_caco3_diss, id_cal_diss, id_ara_diss

      real(rk) :: rn_lyscal, rn_lysara, rn_lyoco3
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_caco3_dissolution_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do/))

      call self%register_state_dependency(self%id_cal, 'cal', 'mol C L-1', 'calcite')
      call self%register_state_dependency(self%id_ara, 'ara', 'mol C L-1', 'aragonite')
      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1', 'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity')

      call self%register_dependency(self%id_omega_cal, 'omega_cal', '1', 'calcite saturation state')
      call self%register_dependency(self%id_omega_ara, 'omega_ara', '1', 'aragonite saturation state')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_cal, 'pom_large/cal')
      call self%request_coupling(self%id_ara, 'pom_large/ara')
      call self%request_coupling(self%id_dic, 'dic/c')
      call self%request_coupling(self%id_tal, 'tal/tal')
      call self%request_coupling(self%id_omega_cal, 'carbonate/omega_cal')
      call self%request_coupling(self%id_omega_ara, 'carbonate/omega_ara')

      call self%register_diagnostic_variable(self%id_caco3_diss, 'caco3_diss', 'mol C L-1 d-1', &
         'CaCO3 dissolution')
      call self%register_diagnostic_variable(self%id_cal_diss, 'cal_diss', 'mol C L-1 d-1', &
         'calcite dissolution')
      call self%register_diagnostic_variable(self%id_ara_diss, 'ara_diss', 'mol C L-1 d-1', &
         'aragonite dissolution')

      call self%get_parameter(self%rn_lyoco3, 'rn_lyoco3', '', &
         'CaCO3 dissolution rate exponent on (1 - omega)', default=2.0_rk)
      call self%get_parameter(self%rn_lyscal, 'rn_lyscal', 'd-1', &
         'calcite dissolution rate constant', default=0.253_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_lysara, 'rn_lysara', 'd-1', &
         'aragonite dissolution rate constant', default=0.253_rk, minimum=0.0_rk)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_caco3_dissolution_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: cal, ara, omega_cal, omega_ara
      real(rk) :: remcal, remara, carbonate_diss

      _LOOP_BEGIN_
         _GET_(self%id_cal, cal)
         _GET_(self%id_ara, ara)
         _GET_(self%id_omega_cal, omega_cal)
         _GET_(self%id_omega_ara, omega_ara)

         ! per day; divided by rday at _ADD_SOURCE_ time
         remcal = self%rn_lyscal * max(cal, 0.0_rk) * max(1.0_rk - omega_cal, 0.0_rk) ** self%rn_lyoco3
         remara = self%rn_lysara * max(ara, 0.0_rk) * max(1.0_rk - omega_ara, 0.0_rk) ** self%rn_lyoco3
         remcal = min(remcal, cal)
         remara = min(remara, ara)
         carbonate_diss = remcal + remara

         _ADD_SOURCE_(self%id_cal, -remcal / rday)
         _ADD_SOURCE_(self%id_ara, -remara / rday)
         _ADD_SOURCE_(self%id_dic,  carbonate_diss / rday)
         _ADD_SOURCE_(self%id_tal,  2.0_rk * carbonate_diss / rday)

         _SET_DIAGNOSTIC_(self%id_caco3_diss, carbonate_diss)
         _SET_DIAGNOSTIC_(self%id_cal_diss, remcal)
         _SET_DIAGNOSTIC_(self%id_ara_diss, remara)
      _LOOP_END_
   end subroutine do

end module uea_caco3_dissolution_planktom
