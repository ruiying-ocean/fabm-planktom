#include "fabm_driver.h"

module uea_planktom_shared

   use fabm_types

   implicit none

   public

   real(rk), parameter :: rtrn = 1.0e-15_rk

   type (type_universal_standard_variable), parameter :: total_chlorophyll = &
      type_universal_standard_variable(name='total_chlorophyll', units='mg m-3', aggregate_variable=.true.)

   type (type_surface_standard_variable), parameter :: mixed_layer_thickness_defined_by_vertical_tracer_diffusivity = &
      type_surface_standard_variable(name='mixed_layer_thickness_defined_by_vertical_tracer_diffusivity', units='m')

end module uea_planktom_shared
