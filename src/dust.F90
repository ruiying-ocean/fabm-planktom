#include "fabm_driver.h"

! Atmospheric dust deposition - surface-only delivery.
!
! Soluble Fe and Si from atmospheric dust are added at the surface as
! _ADD_SURFACE_FLUX_, mirroring NEMO PlankTOM bgcbio.F90 surface-cell mass
! balance and PISCES p4zsed.F90 lines 127-141. The earlier 3D depth profile
! redistribution (z/z_1)^(-0.858) was ported faithfully but produced an
! unphysical surface signal on coarse-surface grids (e.g. GENIE 80 m surface
! cell), so was reverted.
!
! Constants (PlankTOM bgcbio.F90:85-91):
!   dust composition: 0.035 g Fe/g and 0.308 g Si/g (= 8.8 g Si/g Fe x 0.035)
!   atomic masses:    55.85 g/mol Fe and 28.01 g/mol Si

module uea_planktom_dust

   use fabm_types

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom_dust
      type (type_state_variable_id)              :: id_fer, id_sil
      type (type_surface_dependency_id)          :: id_dust_deposition
      type (type_surface_diagnostic_variable_id) :: id_fe_dust_flux, id_si_dust_flux

      real(rk) :: rn_fersol, rn_silsol
   contains
      procedure :: initialize
      procedure :: do_surface
   end type

   ! PlankTOM bgcbio.F90:85-91
   real(rk), parameter :: dust_fe_fraction = 0.035_rk
   real(rk), parameter :: dust_si_fraction = 0.308_rk
   real(rk), parameter :: molar_mass_fe = 55.85_rk
   real(rk), parameter :: molar_mass_si = 28.01_rk
   real(rk), parameter :: kg_to_g = 1000.0_rk

   ! FABM surface flux: tracer (mol L-1) * m s-1; convert mol m-2 s-1 with 1e-3.
   real(rk), parameter :: surface_flux_conv = 1.0e-3_rk

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom_dust), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do_surface/))

      call self%get_parameter(self%rn_fersol, 'rn_fersol', '1', &
         'fraction of dust-borne Fe solubilised at the surface', &
         default=0.02_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_silsol, 'rn_silsol', '1', &
         'fraction of dust-borne Si solubilised at the surface', &
         default=0.075_rk, minimum=0.0_rk, maximum=1.0_rk)

      call self%register_dependency(self%id_dust_deposition, 'dust_deposition_flux', 'kg m-2 s-1', &
         'atmospheric dust deposition flux')

      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'silicate')

      call self%register_diagnostic_variable(self%id_fe_dust_flux, 'fe_dust_flux', 'mol Fe m-2 s-1', &
         'surface Fe flux from atmospheric dust', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_si_dust_flux, 'si_dust_flux', 'mol Si m-2 s-1', &
         'surface Si flux from atmospheric dust', source=source_do_surface)
   end subroutine initialize

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_planktom_dust), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: dust, fe_flux, si_flux

      _SURFACE_LOOP_BEGIN_
         _GET_SURFACE_(self%id_dust_deposition, dust)
         dust = max(dust, 0.0_rk)

         fe_flux = dust * kg_to_g * dust_fe_fraction * self%rn_fersol / molar_mass_fe
         si_flux = dust * kg_to_g * dust_si_fraction * self%rn_silsol / molar_mass_si

         _ADD_SURFACE_FLUX_(self%id_fer, fe_flux * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_sil, si_flux * surface_flux_conv)
         _SET_SURFACE_DIAGNOSTIC_(self%id_fe_dust_flux, fe_flux)
         _SET_SURFACE_DIAGNOSTIC_(self%id_si_dust_flux, si_flux)
      _SURFACE_LOOP_END_
   end subroutine do_surface

end module uea_planktom_dust
