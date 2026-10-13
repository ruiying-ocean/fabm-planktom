#include "fabm_driver.h"

! Atmospheric dust deposition with PISCES-style depth profile.
!
! Surface (do_surface): soluble Fe and Si fluxes from atmospheric dust,
! mirroring NEMO PlankTOM bgcbio.F90:96-101 surface delivery and the
! solubility-controlled flux in PISCES p4zsed.F90:127-132.
!
! Sub-surface (do): slow Fe dissolution as dust sinks, following PISCES
! p4zsed.F90:135-138. Dust concentration at depth follows the steady-state
! sinking profile zdust = dust / (wdust/rday) * exp(-z/540), and Fe is
! released over a 270-day residence at a solubility of rn_fersub (3% in
! PISCES). NEMO PlankTOM has no such release: rn_fersub = 0 switches it off,
! together with the P it releases. Si is intentionally
! kept surface-only to match PISCES (PlankTOM's legacy 3D Si profile
! (z/z_1)^(-0.858) was reverted because it produced unphysical surface
! signals on coarse-surface grids, e.g. GENIE 80 m surface cell).
!
! P (PISCES p4zsed.F90:132,141): surface releases dust-borne P at 10%
! solubility (P:Fe mass ratio 0.021 in dust, ~750 ppm P at default mfrac);
! sub-surface releases P at 0.023 mol P per mol Fe dissolved.
!
! Constants (PlankTOM bgcbio.F90:85-91, PISCES p4zsed.F90):
!   dust composition: 0.035 g Fe/g, 0.308 g Si/g (= 8.8 g Si/g Fe x 0.035),
!                     0.021 g P/g Fe (PISCES p4zsed.F90:132)
!   atomic masses:    55.85 g/mol Fe, 28.01 g/mol Si, 31.0 g/mol P
!   subsurface dissolution: rn_fersub of dust Fe over 270 days, e-folding scale 540 m
!   subsurface P:Fe molar release ratio: 0.023 (PISCES p4zsed.F90:141)

module uea_planktom_dust

   use fabm_types
   use uea_shared, only: rday

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom_dust
      type (type_state_variable_id)              :: id_fer, id_sil, id_po4
      type (type_surface_dependency_id)          :: id_dust_deposition
      type (type_dependency_id)                  :: id_depth
      type (type_surface_diagnostic_variable_id) :: id_fe_dust_flux, id_si_dust_flux, id_p_dust_flux
      type (type_diagnostic_variable_id)         :: id_zdust, id_fe_dissol, id_p_dissol

      real(rk) :: rn_fersol, rn_fersub, rn_silsol, rn_psol, rn_wdust
   contains
      procedure :: initialize
      procedure :: do_surface
      procedure :: do
   end type

   ! PlankTOM bgcbio.F90:85-91
   real(rk), parameter :: dust_fe_fraction = 0.035_rk
   real(rk), parameter :: dust_si_fraction = 0.308_rk
   real(rk), parameter :: dust_p_to_fe_ratio = 0.021_rk   ! kg P / kg Fe in dust (PISCES p4zsed.F90:132)
   real(rk), parameter :: molar_mass_fe = 55.85_rk
   real(rk), parameter :: molar_mass_si = 28.01_rk
   real(rk), parameter :: molar_mass_p  = 31.0_rk
   real(rk), parameter :: kg_to_g = 1000.0_rk

   ! FABM surface flux: tracer (mol L-1) * m s-1; convert mol m-2 s-1 with 1e-3.
   real(rk), parameter :: surface_flux_conv = 1.0e-3_rk

   ! PISCES p4zsed.F90:135-141 sub-surface dissolution
   real(rk), parameter :: dust_dissol_efold = 540.0_rk    ! e-folding depth (m)
   real(rk), parameter :: dust_dissol_days  = 270.0_rk    ! residence time (days)
   real(rk), parameter :: p_to_fe_dissol_molar = 0.023_rk ! mol P released per mol Fe (PISCES p4zsed.F90:141)

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom_dust), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do, source_do_surface/))

      call self%get_parameter(self%rn_fersol, 'rn_fersol', '1', &
         'fraction of dust-borne Fe solubilised at the surface', &
         default=0.01_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_fersub, 'rn_fersub', '1', &
         'fraction of dust-borne Fe dissolved below the surface while the dust sinks', &
         default=0.03_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_silsol, 'rn_silsol', '1', &
         'fraction of dust-borne Si solubilised at the surface', &
         default=0.075_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_psol, 'rn_psol', '1', &
         'fraction of dust-borne P solubilised at the surface', &
         default=0.1_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%rn_wdust, 'rn_wdust', 'm d-1', &
         'sinking speed of dust', default=2.0_rk, minimum=0.0_rk)

      call self%register_dependency(self%id_dust_deposition, 'dust_deposition_flux', 'kg m-2 s-1', &
         'atmospheric dust deposition flux')
      call self%register_dependency(self%id_depth, standard_variables%depth)

      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'silicate')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1', 'phosphate')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_sil, 'sil/si')
      call self%request_coupling(self%id_po4, 'po4/p')

      call self%register_diagnostic_variable(self%id_fe_dust_flux, 'fe_dust_flux', 'mol Fe m-2 s-1', &
         'surface Fe flux from atmospheric dust', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_si_dust_flux, 'si_dust_flux', 'mol Si m-2 s-1', &
         'surface Si flux from atmospheric dust', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_p_dust_flux, 'p_dust_flux', 'mol P m-2 s-1', &
         'surface P flux from atmospheric dust', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_zdust, 'zdust', 'kg m-3', &
         'dust concentration in water column', source=source_do)
      call self%register_diagnostic_variable(self%id_fe_dissol, 'fe_dissol', 'mol Fe L-1 s-1', &
         'sub-surface Fe release from sinking dust', source=source_do)
      call self%register_diagnostic_variable(self%id_p_dissol, 'p_dissol', 'mol P L-1 s-1', &
         'sub-surface P release from sinking dust', source=source_do)
   end subroutine initialize

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_planktom_dust), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: dust, fe_flux, si_flux, p_flux

      _SURFACE_LOOP_BEGIN_
         _GET_SURFACE_(self%id_dust_deposition, dust)
         dust = max(dust, 0.0_rk)

         fe_flux = dust * kg_to_g * dust_fe_fraction * self%rn_fersol / molar_mass_fe
         si_flux = dust * kg_to_g * dust_si_fraction * self%rn_silsol / molar_mass_si
         p_flux  = dust * kg_to_g * dust_fe_fraction * dust_p_to_fe_ratio &
                   * self%rn_psol / molar_mass_p

         _ADD_SURFACE_FLUX_(self%id_fer, fe_flux * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_sil, si_flux * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_po4, p_flux  * surface_flux_conv)
         _SET_SURFACE_DIAGNOSTIC_(self%id_fe_dust_flux, fe_flux)
         _SET_SURFACE_DIAGNOSTIC_(self%id_si_dust_flux, si_flux)
         _SET_SURFACE_DIAGNOSTIC_(self%id_p_dust_flux,  p_flux)
      _SURFACE_LOOP_END_
   end subroutine do_surface

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_planktom_dust), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: dust, depth, wdust_si, zdust, fe_dissol, p_dissol

      _LOOP_BEGIN_
         _GET_SURFACE_(self%id_dust_deposition, dust)
         _GET_(self%id_depth, depth)
         dust = max(dust, 0.0_rk)

         ! Steady-state dust concentration: surface flux / sinking velocity, with
         ! exponential decay over `dust_dissol_efold`. Units: kg dust m-3.
         wdust_si = self%rn_wdust / rday
         zdust = dust / max(wdust_si, tiny(wdust_si)) * exp(-depth / dust_dissol_efold)

         ! Fe release rate: zdust [kg/m3] * mfrac [kg Fe/kg dust] * dissol_frac
         ! / residence_time [s] / molar_mass_fe [g/mol]. The kg->g implicit via
         ! /55.85 (vs /0.05585 for kg/mol) yields kmol/m3/s = mol/L/s.
         fe_dissol = zdust * dust_fe_fraction * self%rn_fersub &
                     / (dust_dissol_days * rday) / molar_mass_fe
         p_dissol  = fe_dissol * p_to_fe_dissol_molar

         _ADD_SOURCE_(self%id_fer, fe_dissol)
         _ADD_SOURCE_(self%id_po4, p_dissol)
         _SET_DIAGNOSTIC_(self%id_zdust, zdust)
         _SET_DIAGNOSTIC_(self%id_fe_dissol, fe_dissol)
         _SET_DIAGNOSTIC_(self%id_p_dissol, p_dissol)
      _LOOP_END_
   end subroutine do

end module uea_planktom_dust
