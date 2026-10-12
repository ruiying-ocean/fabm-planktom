#include "fabm_driver.h"

! PlankTOM-baseline particle aggregation as a standalone FABM submodel.
!
! Wraps uea_particles::particle_aggregation and applies the resulting
! DOC/POC/GOC/GON and particle-Fe transfers directly.

module uea_aggregation_planktom

   use fabm_types
   use uea_shared,    only: ntracer, jpdoc, jpsfe, jppoc, jpgoc, rday, redfield_nc
   use uea_particles, only: particle_aggregation

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_aggregation_planktom
      type (type_state_variable_id) :: id_doc, id_poc, id_goc, id_gon, id_sfe, id_bfe

      type (type_diagnostic_variable_id) :: id_xagg, id_xaggfe, id_xaggdoc, id_xaggdoc2

      real(rk) :: rn_turbf
      real(rk) :: rn_ag1poc, rn_ag2poc, rn_ag3poc, rn_ag4poc
      real(rk) :: rn_ag5doc, rn_ag6doc, rn_ag7doc
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_aggregation_planktom), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do/))

      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_goc, 'goc', 'mol C L-1',  'large particulate organic carbon')
      call self%register_state_dependency(self%id_gon, 'gon', 'mol N L-1',  'nitrogen in large particulate organic matter')
      call self%register_state_dependency(self%id_sfe, 'sfe', 'mol Fe L-1', 'iron in small particulate organic matter')
      call self%register_state_dependency(self%id_bfe, 'bfe', 'mol Fe L-1', 'iron in large particulate organic matter')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_doc, 'doc/c')
      call self%request_coupling(self%id_poc, 'pom_small/c')
      call self%request_coupling(self%id_goc, 'pom_large/c')
      call self%request_coupling(self%id_gon, 'pom_large/n')
      call self%request_coupling(self%id_sfe, 'pom_small/fe')
      call self%request_coupling(self%id_bfe, 'pom_large/fe')

      call self%register_diagnostic_variable(self%id_xagg, 'xagg', 'mol C L-1 d-1', &
         'POC->GOC aggregation rate')
      call self%register_diagnostic_variable(self%id_xaggfe, 'xaggfe', 'mol Fe L-1 d-1', &
         'SFE->BFE aggregation rate (Fe equivalent of xagg)')
      call self%register_diagnostic_variable(self%id_xaggdoc, 'xaggdoc', 'mol C L-1 d-1', &
         'DOC->POC aggregation rate')
      call self%register_diagnostic_variable(self%id_xaggdoc2, 'xaggdoc2', 'mol C L-1 d-1', &
         'DOC->GOC aggregation rate')

      call self%get_parameter(self%rn_turbf, 'rn_turbf', 's-1', &
         'effective turbulence factor (proxy for min(avt/5e-4, 1))', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag1poc, 'rn_ag1poc', 'L mol C-1 d-1', &
         'turbulent POC self-aggregation rate constant', default=1.2e4_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag2poc, 'rn_ag2poc', 'L mol C-1 d-1', &
         'turbulent POC->GOC aggregation rate constant', default=1.0e4_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag3poc, 'rn_ag3poc', 'L mol C-1 d-1', &
         'differential settling POC->GOC aggregation rate constant', default=140.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag4poc, 'rn_ag4poc', 'L mol C-1 d-1', &
         'Brownian POC self-aggregation rate constant', default=150.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag5doc, 'rn_ag5doc', 'L mol C-1 d-1', &
         'turbulent DOC self-aggregation rate constant', default=180.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag6doc, 'rn_ag6doc', 'L mol C-1 d-1', &
         'turbulent DOC-GOC scavenging rate constant', default=3.9e3_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_ag7doc, 'rn_ag7doc', 'L mol C-1 d-1', &
         'turbulent DOC-POC scavenging rate constant', default=1.0e3_rk, minimum=0.0_rk)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_aggregation_planktom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: doc, poc, goc, sfe
      real(rk) :: tr_local(ntracer)
      real(rk) :: xagg, xaggfe, xaggdoc, xaggdoc2

      _LOOP_BEGIN_
         _GET_(self%id_doc, doc)
         _GET_(self%id_poc, poc)
         _GET_(self%id_goc, goc)
         _GET_(self%id_sfe, sfe)

         ! Build the minimal tr() the kernel reads; everything else stays zero.
         tr_local = 0.0_rk
         tr_local(jpdoc) = doc
         tr_local(jppoc) = poc
         tr_local(jpgoc) = goc
         tr_local(jpsfe) = sfe

         call particle_aggregation(tr_local, self%rn_turbf, &
            self%rn_ag1poc, self%rn_ag2poc, self%rn_ag3poc, self%rn_ag4poc, &
            self%rn_ag5doc, self%rn_ag6doc, self%rn_ag7doc, &
            xagg, xaggfe, xaggdoc, xaggdoc2)

         _ADD_SOURCE_(self%id_doc, -(xaggdoc + xaggdoc2) / rday)
         _ADD_SOURCE_(self%id_poc, (-xagg + xaggdoc) / rday)
         _ADD_SOURCE_(self%id_goc, (xagg + xaggdoc2) / rday)
         _ADD_SOURCE_(self%id_gon, (xagg + xaggdoc2) * redfield_nc / rday)
         _ADD_SOURCE_(self%id_sfe, -xaggfe / rday)
         _ADD_SOURCE_(self%id_bfe, xaggfe / rday)

         _SET_DIAGNOSTIC_(self%id_xagg,     xagg)
         _SET_DIAGNOSTIC_(self%id_xaggfe,   xaggfe)
         _SET_DIAGNOSTIC_(self%id_xaggdoc,  xaggdoc)
         _SET_DIAGNOSTIC_(self%id_xaggdoc2, xaggdoc2)
      _LOOP_END_
   end subroutine do

end module uea_aggregation_planktom
