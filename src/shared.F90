#include "fabm_driver.h"

module uea_shared

   use fabm_types

   implicit none

   private

   public :: ntracer, nphy
   public :: jpoxy, jpsil, jpfer
   public :: jpdoc, jpdsi, jpcal, jpara, jpgon
   public :: jpsfe, jpbfe, jpufe
   public :: jppoc, jpgoc, jphoc, jpbac
   public :: rday, rtrn, minfer, deg_kelvin
   public :: redfield_nc, redfield_pc, rato2c, alknut, temzer
   public :: moworg, mowco3, mwsio2, rhoorg, rhoco3, rhsio2
   public :: total_chlorophyll, total_phyto_carbon, total_zoo_carbon, total_zoo_fe_regen, &
             total_po4_nonproduction_tendency, total_din_nonproduction_tendency, &
             total_iron_nonproduction_tendency, &
             mixed_layer_thickness_defined_by_vertical_tracer_diffusivity

   ! HOC (huge particulate organic carbon) sinks at 150 m/d. The original FABM
   ! port had to drop it because operator-split bio + upwind advection plus
   ! FABMOS check_state(repair=True) manufactured mass at high ws; with the
   ! uea/pom CFL cap (rn_cfl_safety * dz / dt) that failure mode is now
   ! prevented at source. On coarse-dt hosts (e.g. GENIE TMM nphys=36) the
   ! cap silently slows HOC toward GOC speed; reduce the host transport
   ! timestep if the HOC class needs to sink faster.
   ! Compact index layout used only by the legacy numerical kernels below the
   ! FABM submodels. State ownership and community size no longer depend on it.
   integer, parameter :: ntracer = 19
   integer, parameter :: nphy = 6

   integer, parameter :: jpoxy = 2, jpsil = 5, jpfer = 7
   integer, parameter :: jpdoc = 8, jpdsi = 9, jpcal = 10, jpara = 11, jpgon = 12
   integer, parameter :: jpsfe = 13, jpbfe = 14, jpufe = 15
   integer, parameter :: jppoc = 16, jpgoc = 17, jphoc = 18
   integer, parameter :: jpbac = 19

   real(rk), parameter :: rday = 86400.0_rk
   real(rk), parameter :: rtrn = 1.0e-15_rk
   real(rk), parameter :: minfer = 1.0e-15_rk
   real(rk), parameter :: deg_kelvin = 273.15_rk
   real(rk), parameter :: redfield_nc = 16.0_rk / 122.0_rk
   real(rk), parameter :: redfield_pc = 1.0_rk / 122.0_rk
   real(rk), parameter :: rato2c = 172.0_rk / 122.0_rk
   real(rk), parameter :: alknut = 23.0_rk / 122.0_rk
   real(rk), parameter :: temzer = 273.16_rk

   real(rk), parameter :: moworg = 240.0_rk, mowco3 = 100.0_rk, mwsio2 = 60.1_rk
   real(rk), parameter :: rhoorg = 1.08_rk, rhoco3 = 1.335_rk, rhsio2 = 1.2_rk

   type (type_universal_standard_variable), parameter :: total_chlorophyll = &
      type_universal_standard_variable(name='total_chlorophyll', units='mg m-3', aggregate_variable=.true.)

   ! Custom aggregates summed across uea/phytoplankton and uea/zooplankton
   ! instances respectively. Used by macrozoo (gel/cru) with nn_morsqu=0 for
   ! the linear closure-mortality term `compabio = sum(phy) + sum(zoo)`. Stored
   ! in the native mol C L-1 (scale_factor=1.0) so no unit conversion is
   ! needed at the consumer side.
   type (type_universal_standard_variable), parameter :: total_phyto_carbon = &
      type_universal_standard_variable(name='total_phytoplankton_carbon', units='mol C L-1', aggregate_variable=.true.)
   type (type_universal_standard_variable), parameter :: total_zoo_carbon = &
      type_universal_standard_variable(name='total_zooplankton_carbon', units='mol C L-1', aggregate_variable=.true.)

   ! Summed dissolved-Fe regen across uea/zooplankton instances. The selected
   ! iron backend reads this while limiting bacterial + chemistry Fe drains.
   type (type_universal_standard_variable), parameter :: total_zoo_fe_regen = &
      type_universal_standard_variable(name='total_zooplankton_fe_regen', units='mol Fe L-1 d-1', aggregate_variable=.true.)

   ! Dissolved-pool tendencies excluding phytoplankton production uptake.
   ! These aggregate diagnostics are consumed by the joint bgcnul limiter.
   type (type_universal_standard_variable), parameter :: total_po4_nonproduction_tendency = &
      type_universal_standard_variable(name='total_po4_nonproduction_tendency', &
         units='mol P L-1 d-1', aggregate_variable=.true.)
   type (type_universal_standard_variable), parameter :: total_din_nonproduction_tendency = &
      type_universal_standard_variable(name='total_din_nonproduction_tendency', &
         units='mol N L-1 d-1', aggregate_variable=.true.)
   type (type_universal_standard_variable), parameter :: total_iron_nonproduction_tendency = &
      type_universal_standard_variable(name='total_iron_nonproduction_tendency', &
         units='mol Fe L-1 d-1', aggregate_variable=.true.)

   type (type_surface_standard_variable), parameter :: mixed_layer_thickness_defined_by_vertical_tracer_diffusivity = &
      type_surface_standard_variable(name='mixed_layer_thickness_defined_by_vertical_tracer_diffusivity', units='m')

end module uea_shared
