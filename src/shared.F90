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
   public :: ndiurnal, diurnal_y, diurnal_w, daylight_fraction, daylight_relative_light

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

   ! Daily-mean light (uea/daylight -> phytoplankton). Gauss-Legendre in u on (0,1), 10 nodes,
   ! mapped to the half day (noon to sunset) as h/H = 1 - (1-u)**3, so the nodes gather at dawn
   ! and dusk where light-limited growth and chlorophyll synthesis change fastest. The weights sum
   ! to 1. Against a fine integral: light factor within 2e-4, chlorophyll synthesis within 1e-2.
   integer,  parameter :: ndiurnal = 10
   real(rk), parameter :: diurnal_y(ndiurnal) = (/ &
      3.86317760640314534e-2_rk, 1.89056142716069076e-1_rk, 4.07920693313997385e-1_rk, &
      6.31864222295284494e-1_rk, 8.10448336247225676e-1_rk, 9.22928987147361157e-1_rk, &
      9.77262101965381325e-1_rk, 9.95881285563802510e-1_rk, 9.99692885993470393e-1_rk, &
      9.99997779219692018e-1_rk /)
   real(rk), parameter :: diurnal_w(ndiurnal) = (/ &
      9.74145091565442184e-2_rk, 1.94947778806493277e-1_rk, 2.31718046755330698e-1_rk, &
      2.07465532948918313e-1_rk, 1.46274766281882712e-1_rk, 8.02808058706808714e-2_rk, &
      3.24170990370501177e-2_rk, 8.44399028955004384e-3_rk, 1.02044792787514245e-3_rk, &
      1.70229256741167286e-5_rk /)
   type (type_surface_standard_variable), parameter :: daylight_fraction = &
      type_surface_standard_variable(name='uea_daylight_day_fraction', units='1')
   type (type_surface_standard_variable), parameter :: daylight_relative_light(ndiurnal) = (/ &
      type_surface_standard_variable(name='uea_daylight_relative_light_01', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_02', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_03', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_04', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_05', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_06', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_07', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_08', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_09', units='1'),&
      type_surface_standard_variable(name='uea_daylight_relative_light_10', units='1') /)

end module uea_shared
