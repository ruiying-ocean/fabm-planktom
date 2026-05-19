#include "fabm_driver.h"

! Based on NEMO's OCE/ZDF/zdfmxl.F90 and the FABM-PISCES turbocline module.

module uea_planktom_turbocline

   use fabm_types
   use uea_shared, only: mixed_layer_thickness_defined_by_vertical_tracer_diffusivity

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom_turbocline
      type (type_surface_diagnostic_variable_id) :: id_hmld
      type (type_dependency_id)                  :: id_gdept_n, id_temp
      type (type_bottom_dependency_id)           :: id_bdepth
      real(rk) :: dt_c, minh
   contains
      procedure :: initialize
      procedure :: do_column
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom_turbocline), intent(inout), target :: self
      integer,                                intent(in)            :: configunit

      call self%register_implemented_routines((/source_do_column/))

      ! Temperature-based MLD criterion (de Boyer Montegut et al. 2004 style):
      ! MLD is the shallowest depth where temperature differs from the surface
      ! by more than dt_c. Previously this module used vertical tracer
      ! diffusivity, but the GOTM-FABM interface updates the cell-centered
      ! diffusivity *after* the FABM column routines run, so the dependency
      ! always returns stale/zero values and the diagnostic collapsed to ~minh.
      call self%get_parameter(self%dt_c, 'dt_c', 'degC', 'temperature offset from surface defining MLD', default=0.2_rk)
      call self%get_parameter(self%minh, 'minh', 'm', 'minimum MLD thickness', default=10._rk)

      call self%register_diagnostic_variable(self%id_hmld, 'hmld', 'm', 'turbocline depth', &
         standard_variable=mixed_layer_thickness_defined_by_vertical_tracer_diffusivity, source=source_do_column)
      call self%register_dependency(self%id_gdept_n, standard_variables%depth)
      call self%register_dependency(self%id_bdepth, standard_variables%bottom_depth)
      call self%register_dependency(self%id_temp, standard_variables%temperature)
   end subroutine initialize

   subroutine do_column(self, _ARGUMENTS_DO_COLUMN_)
      class (type_uea_planktom_turbocline), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_COLUMN_

      real(rk) :: temp, gdept_n, h, t_surf
      logical  :: first, found

      ! Walk downward from surface; record T_surf on the first iteration, then
      ! find the first deeper cell with |T - T_surf| > dt_c (and depth > minh).
      ! If no such cell exists (column uniformly mixed), MLD = full bottom depth.
      _GET_BOTTOM_(self%id_bdepth, h)
      first = .true.
      found = .false.
      t_surf = 0.0_rk
      _DOWNWARD_LOOP_BEGIN_
         _GET_(self%id_temp, temp)
         _GET_(self%id_gdept_n, gdept_n)
         if (first) then
            t_surf = temp
            first  = .false.
         else if (.not. found) then
            if (abs(temp - t_surf) > self%dt_c .and. gdept_n > self%minh) then
               h     = gdept_n
               found = .true.
            end if
         end if
      _DOWNWARD_LOOP_END_
      _SET_SURFACE_DIAGNOSTIC_(self%id_hmld, h)
   end subroutine do_column

end module uea_planktom_turbocline
