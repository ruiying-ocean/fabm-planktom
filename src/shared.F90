#include "fabm_driver.h"

module uea_shared

   use fabm_types

   implicit none

   private

   public :: ntracer, nzoo, nphy, npft, nfood
   public :: jptal, jpoxy, jpdic, jpdin, jpsil, jppo4, jpfer
   public :: jpdoc, jpdsi, jpcal, jpara, jpgon
   public :: jpsfe, jpbfe
   public :: jppoc, jpgoc, jpbac
   public :: jppro, jppte, jpmes, jpgel, jpcru
   public :: jpdia, jpmix, jpcoc, jppic, jppha, jpfix
   public :: jpdfe, jpnfe, jpcfe, jppfe, jphfe, jpffe
   public :: jpdch, jpnch, jpcch, jppch, jphch, jpfch, jpbsi
   public :: rday, rtrn, minfer, deg_kelvin
   public :: redfield_nc, redfield_pc, rato2c, alknut, temzer
   public :: moworg, mowco3, mwsio2, rhoorg, rhoco3, rhsio2
   public :: total_chlorophyll, mixed_layer_thickness_defined_by_vertical_tracer_diffusivity

   ! HOC (huge particulate organic carbon) and its companion iron pool UFE were
   ! removed in favour of folding fast-sinking faecal pellets and gel/cru
   ! mortality into GOC. NEMO PlankTOM treats HOC as a third class sinking at
   ! 150 m/d, but FABM's operator splitting plus pygetm's BGC-step time scale
   ! could not keep HOC tracers above zero without distorting the protection
   ! threshold beyond plausible biology. PISCES (the PlankTOM ancestor) uses
   ! POC+GOC only. ntracer drops 43->41, food index 3 (HOC) is removed and
   ! nfood drops 15->14.
   integer, parameter :: ntracer = 41
   integer, parameter :: nzoo = 5, nphy = 6, npft = 12, nfood = 14

   integer, parameter :: jptal = 1, jpoxy = 2, jpdic = 3
   integer, parameter :: jpdin = 4, jpsil = 5, jppo4 = 6, jpfer = 7
   integer, parameter :: jpdoc = 8, jpdsi = 9, jpcal = 10, jpara = 11, jpgon = 12
   integer, parameter :: jpsfe = 13, jpbfe = 14
   integer, parameter :: jppoc = 15, jpgoc = 16
   integer, parameter :: jpbac = 17
   integer, parameter :: jppro = 18, jppte = 19, jpmes = 20, jpgel = 21, jpcru = 22
   integer, parameter :: jpdia = 23, jpmix = 24, jpcoc = 25, jppic = 26, jppha = 27, jpfix = 28
   integer, parameter :: jpdfe = 29, jpnfe = 30, jpcfe = 31, jppfe = 32, jphfe = 33, jpffe = 34
   integer, parameter :: jpdch = 35, jpnch = 36, jpcch = 37, jppch = 38, jphch = 39, jpfch = 40
   integer, parameter :: jpbsi = 41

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

   type (type_surface_standard_variable), parameter :: mixed_layer_thickness_defined_by_vertical_tracer_diffusivity = &
      type_surface_standard_variable(name='mixed_layer_thickness_defined_by_vertical_tracer_diffusivity', units='m')

end module uea_shared
