#include "fabm_driver.h"

! Water-column dissolution of detrital biogenic silica.

module uea_silica_dissolution_planktom

   use fabm_types
   use uea_shared, only: rday, deg_kelvin

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_silica_dissolution_planktom
      type (type_state_variable_id) :: id_dsi, id_sil
      type (type_dependency_id) :: id_temp
      type (type_diagnostic_variable_id) :: id_si_remin

      real(rk) :: rn_remdsi, default_temperature
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_silica_dissolution_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do/))

      call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'detrital biogenic silica')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'dissolved silicate')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_dsi, 'pom_large/si')
      call self%request_coupling(self%id_sil, 'sil/si')
      call self%register_dependency(self%id_temp, standard_variables%temperature, required=.false.)

      call self%register_diagnostic_variable(self%id_si_remin, 'si_remin', 'mol Si L-1 d-1', &
         'detrital silica dissolution rate')

      call self%get_parameter(self%rn_remdsi, 'rn_remdsi', 'd-1', &
         'reference biogenic silica dissolution rate', default=0.2_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_temperature, 'default_temperature', 'degree_Celsius', &
         'temperature used when the host does not provide one', default=14.0_rk)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_silica_dissolution_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: dsi, sil, temp
      real(rk) :: zsi_eq, zsi_sat, dsi_remin_rate, si_remin

      _LOOP_BEGIN_
         _GET_(self%id_dsi, dsi)
         _GET_(self%id_sil, sil)
         if (_AVAILABLE_(self%id_temp)) then
            _GET_(self%id_temp, temp)
         else
            temp = self%default_temperature
         end if

         dsi = max(dsi, 0.0_rk)
         sil = max(sil, 0.0_rk)
         zsi_eq = 10.0_rk ** (6.44_rk - 968.0_rk / (temp + deg_kelvin))
         zsi_sat = max(0.0_rk, (zsi_eq - sil * 1.0e6_rk) / zsi_eq)
         dsi_remin_rate = self%rn_remdsi * ( &
            0.225_rk * (1.0_rk + temp / 15.0_rk) * zsi_sat &
            + 0.775_rk * ((1.0_rk + temp / 400.0_rk) ** 4 * zsi_sat) ** 9)
         si_remin = dsi_remin_rate * dsi

         _ADD_SOURCE_(self%id_dsi, -si_remin / rday)
         _ADD_SOURCE_(self%id_sil, si_remin / rday)
         _SET_DIAGNOSTIC_(self%id_si_remin, si_remin)
      _LOOP_END_
   end subroutine do

end module uea_silica_dissolution_planktom
