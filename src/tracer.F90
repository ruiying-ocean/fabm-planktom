#include "fabm_driver.h"

! Generic inorganic-state tracer. One YAML instance per dissolved channel
! (DIN, PO4, Sil, Fer, Oxy, TAL, DIC, DOC, ...). Mirrors fabm-pisces
! pisces_tracer (src/tracer.F90) with the extra `has_oxygen` / `has_alkalinity`
! flags PlankTOM needs and a `is_dic` tag for the DIC standard variable.
!
! Flags map to state variables (one per element channel, named by element):
!
!   has_carbon                  c (mol C L-1)   -> total_carbon
!     + has_nitrogen                            -> total_nitrogen   @ redfield_nc
!     + has_phosphorus                          -> total_phosphorus @ redfield_pc
!   has_nitrogen (no carbon)    n (mol N L-1)   -> total_nitrogen   @ 1.0
!   has_phosphorus (no carbon)  p (mol P L-1)   -> total_phosphorus @ 1.0
!   has_silicon                 si (mol Si L-1) -> total_silicate
!   has_iron                    fe (mol Fe L-1) -> total_iron
!   has_oxygen                  oxy (mol O2 L-1)  (no aggregate)
!   has_alkalinity              tal (mol eq L-1)  (standard_variable=alkalinity_expressed_as_mole_equivalent)
!   is_dic                      tag c as mole_concentration_of_dissolved_inorganic_carbon
!
! Aggregate scale factors (1e6 for C/N/P/Si, 1e9 for Fe) match
! planktom.F90's add_c/add_n/add_p/add_si/add_fe helpers so the total_*
! aggregates remain in µmol/m3 (or nmol/m3 for Fe) after Phase 1a.

module uea_tracer

   use fabm_types

   use uea_shared, only: redfield_nc, redfield_pc

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_tracer
      type (type_state_variable_id) :: id_c, id_n, id_p, id_si, id_fe, id_oxy, id_tal
   contains
      procedure :: initialize
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_tracer), intent(inout), target :: self
      integer,                 intent(in)            :: configunit

      logical :: has_carbon, has_nitrogen, has_phosphorus
      logical :: has_silicon, has_iron, has_oxygen, has_alkalinity, is_dic

      call self%register_implemented_routines()

      call self%get_parameter(has_carbon,     'has_carbon',     '', &
         'register state variable c (mol C L-1); contributes to total_carbon', default=.false.)
      call self%get_parameter(has_nitrogen,   'has_nitrogen',   '', &
         'contribute to total_nitrogen (redfield_nc if has_carbon, else own n state @ 1.0)', default=.false.)
      call self%get_parameter(has_phosphorus, 'has_phosphorus', '', &
         'contribute to total_phosphorus (redfield_pc if has_carbon, else own p state @ 1.0)', default=.false.)
      call self%get_parameter(has_silicon,    'has_silicon',    '', &
         'register state variable si (mol Si L-1); contributes to total_silicate', default=.false.)
      call self%get_parameter(has_iron,       'has_iron',       '', &
         'register state variable fe (mol Fe L-1); contributes to total_iron', default=.false.)
      call self%get_parameter(has_oxygen,     'has_oxygen',     '', &
         'register state variable oxy (mol O2 L-1); no aggregate contribution', default=.false.)
      call self%get_parameter(has_alkalinity, 'has_alkalinity', '', &
         'register state variable tal (mol eq L-1) with standard_variable=alkalinity', default=.false.)
      call self%get_parameter(is_dic,         'is_dic',         '', &
         'tag c as mole_concentration_of_dissolved_inorganic_carbon (DIC instance)', default=.false.)

      if (has_carbon) then
         if (is_dic) then
            call self%register_state_variable(self%id_c, 'c', 'mol C L-1', 'carbon concentration', minimum=0.0_rk, &
               standard_variable=standard_variables%mole_concentration_of_dissolved_inorganic_carbon)
         else
            call self%register_state_variable(self%id_c, 'c', 'mol C L-1', 'carbon concentration', minimum=0.0_rk)
         end if
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_c, scale_factor=1.0e6_rk)
         if (has_nitrogen) &
            call self%add_to_aggregate_variable(standard_variables%total_nitrogen,   self%id_c, scale_factor=redfield_nc * 1.0e6_rk)
         if (has_phosphorus) &
            call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_c, scale_factor=redfield_pc * 1.0e6_rk)
      else
         if (has_nitrogen) then
            call self%register_state_variable(self%id_n, 'n', 'mol N L-1', 'nitrogen concentration', minimum=0.0_rk)
            call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_n, scale_factor=1.0e6_rk)
         end if
         if (has_phosphorus) then
            call self%register_state_variable(self%id_p, 'p', 'mol P L-1', 'phosphorus concentration', minimum=0.0_rk)
            call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_p, scale_factor=1.0e6_rk)
         end if
      end if

      if (has_silicon) then
         call self%register_state_variable(self%id_si, 'si', 'mol Si L-1', 'silicon concentration', minimum=0.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id_si, scale_factor=1.0e6_rk)
      end if

      if (has_iron) then
         call self%register_state_variable(self%id_fe, 'fe', 'mol Fe L-1', 'iron concentration', minimum=0.0_rk)
         call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_fe, scale_factor=1.0e9_rk)
      end if

      if (has_oxygen) then
         call self%register_state_variable(self%id_oxy, 'oxy', 'mol O2 L-1', 'oxygen concentration', minimum=0.0_rk)
      end if

      if (has_alkalinity) then
         call self%register_state_variable(self%id_tal, 'tal', 'mol eq L-1', 'total alkalinity', minimum=0.0_rk, &
            standard_variable=standard_variables%alkalinity_expressed_as_mole_equivalent)
      end if
   end subroutine initialize

end module uea_tracer
