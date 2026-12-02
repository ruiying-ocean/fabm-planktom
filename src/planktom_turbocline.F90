#include "fabm_driver.h"

! Turbocline depth from a temperature criterion: the depth where temperature first differs
! from the surface cell's by dt_c, interpolated linearly between cell centres, and no
! shallower than minh. uea/aggregation_planktom counts the part of each cell above it as
! turbulent, so a coarse cell that the turbocline crosses is partly turbulent, as the same
! layer is in NEMO's finer grid. With interpolate false the depth is the top face of the
! first cell past dt_c, as NEMO 5.0.2 OCE/ZDF/zdfmxl.F90 (zdf_mxl_turb) places it with its
! diffusivity criterion; cells are then wholly turbulent or not.

module uea_planktom_turbocline

   use fabm_types
   use uea_shared, only: mixed_layer_thickness_defined_by_vertical_tracer_diffusivity

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom_turbocline
      type (type_surface_diagnostic_variable_id) :: id_hmld
      type (type_dependency_id)                  :: id_gdept_n, id_e3t, id_temp
      type (type_bottom_dependency_id)           :: id_bdepth
      real(rk) :: dt_c, minh
      logical  :: interpolate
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
      call self%get_parameter(self%minh, 'minh', 'm', &
         'reference depth: the turbocline is no shallower than this (interpolate), or than the first cell ' // &
         'face below it (NEMO nlb10)', default=10._rk)
      call self%get_parameter(self%interpolate, 'interpolate', '', &
         'interpolate the dt_c crossing between cell centres; false puts the turbocline on the top face ' // &
         'of the first cell past dt_c, as NEMO 5.0.2 zdf_mxl_turb', default=.true.)

      call self%register_diagnostic_variable(self%id_hmld, 'hmld', 'm', 'turbocline depth', &
         standard_variable=mixed_layer_thickness_defined_by_vertical_tracer_diffusivity, source=source_do_column)
      call self%register_dependency(self%id_gdept_n, standard_variables%depth)
      call self%register_dependency(self%id_e3t, standard_variables%cell_thickness)
      call self%register_dependency(self%id_bdepth, standard_variables%bottom_depth)
      call self%register_dependency(self%id_temp, standard_variables%temperature)
   end subroutine initialize

   subroutine do_column(self, _ARGUMENTS_DO_COLUMN_)
      class (type_uea_planktom_turbocline), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_COLUMN_

      real(rk) :: temp, gdept_n, e3t, h, t_surf, top, dev, dev_prev, z_prev, w
      logical  :: first, found

      ! A cell is under the turbocline when its temperature differs from the surface cell's
      ! by more than dt_c. The bottom is the turbocline when no cell is.
      ! interpolate: the depth where the deviation reaches dt_c, linear between the centre of
      ! that cell and the one above, considering cells whose centre is below minh.
      ! NEMO: hmld on the top face of the shallowest level at or below the first face deeper
      ! than ~10 m (nlb10) whose diffusivity is under avt_c; the face tolerance is a tenth of
      ! the cell, where NEMO takes a tenth of the thinnest layer.
      _GET_BOTTOM_(self%id_bdepth, h)
      first = .true.
      found = .false.
      t_surf = 0.0_rk
      dev_prev = 0.0_rk
      z_prev = 0.0_rk
      _DOWNWARD_LOOP_BEGIN_
         _GET_(self%id_temp, temp)
         _GET_(self%id_gdept_n, gdept_n)
         _GET_(self%id_e3t, e3t)
         if (first) then
            t_surf = temp
            first  = .false.
         else if (.not. found) then
            dev = abs(temp - t_surf)
            if (self%interpolate) then
               if (gdept_n > self%minh .and. dev > self%dt_c) then
                  w = 0.0_rk
                  if (dev_prev < self%dt_c) w = (self%dt_c - dev_prev) / (dev - dev_prev)
                  h     = max(z_prev + w * (gdept_n - z_prev), self%minh)
                  found = .true.
               end if
            else
               top = gdept_n - 0.5_rk * e3t
               if (top > self%minh - 0.1_rk * e3t .and. dev > self%dt_c) then
                  h     = top
                  found = .true.
               end if
            end if
            dev_prev = dev
         end if
         z_prev = gdept_n
      _DOWNWARD_LOOP_END_
      _SET_SURFACE_DIAGNOSTIC_(self%id_hmld, h)
   end subroutine do_column

end module uea_planktom_turbocline
