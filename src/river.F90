#include "fabm_driver.h"

! River runoff input of nutrients and carbon, mirroring NEMO PlankTOM
! trcini_planktom.F90:274-317 (read + scaling) and bgcbio.F90:541-557 (DIC,
! TAL coupling) / bgcbio.F90:407-491 (DOC, POC, FER) / bgcbio.F90:362-365
! (DIN, PO4) / bgcbio.F90:523-525 (SIL).
!
! Inputs are seven horizontal flux fields in mol element m-2 s-1 (DIC, DOC,
! POC, DIN, PO4, SIL, Fe), supplied by the host. The host is responsible for
! converting the legacy PlankTOM river.nc (Tg element / cell / year) to
! per-area instantaneous fluxes: flux [mol m-2 s-1] = field [Tg cell-1 y-1]
! * 1e12 / (M_element [g mol-1] * raass [s y-1] * cell_area [m-2]).
!
! Scaling: each channel is multiplied by namelist scalar rn_riv* (default 1.0)
! matching PlankTOM's natriv block.
!
! Cross-couplings (faithful to PlankTOM):
!   * river DIC adds 1:1 to alkalinity (bicarbonate alkalinity).
!   * river DOC carries iron at ferat3 (mol Fe per mol DOC), in addition to
!     the direct river Fe channel.
!   * river POC carries iron at ferat3 into small particulate Fe
!     (bgcbio.F90:491, deppoc*ferat3 on SFE).

module uea_planktom_river

   use fabm_types

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom_river
      type (type_state_variable_id) :: id_dic, id_tal, id_doc, id_poc
      type (type_state_variable_id) :: id_din, id_po4, id_sil, id_fer, id_sfe
      type (type_horizontal_dependency_id) :: id_river_dic, id_river_doc, id_river_poc
      type (type_horizontal_dependency_id) :: id_river_din, id_river_po4, id_river_sil, id_river_fer
      type (type_surface_diagnostic_variable_id) :: id_dic_flux, id_doc_flux, id_poc_flux
      type (type_surface_diagnostic_variable_id) :: id_din_flux, id_po4_flux, id_sil_flux, id_fer_flux

      real(rk) :: rn_rivdic, rn_rivdoc, rn_rivpoc, rn_rivnit, rn_rivpo4, rn_rivsil, rn_rivfer
      real(rk) :: ferat3
   contains
      procedure :: initialize
      procedure :: do_surface
   end type

   ! FABM surface flux convention: tracer [mol L-1] * m s-1.
   ! Input fluxes are mol m-2 s-1 = mol m-3 m s-1 = 1e-3 * mol L-1 m s-1.
   real(rk), parameter :: surface_flux_conv = 1.0e-3_rk

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom_river), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do_surface/))

      call self%get_parameter(self%rn_rivdic, 'rn_rivdic', '1', &
         'river DIC scaling factor', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rivdoc, 'rn_rivdoc', '1', &
         'river DOC scaling factor', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rivpoc, 'rn_rivpoc', '1', &
         'river POC scaling factor (1 - estuarine retention)', default=0.55_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rivnit, 'rn_rivnit', '1', &
         'river DIN scaling factor', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rivpo4, 'rn_rivpo4', '1', &
         'river PO4 scaling factor', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rivsil, 'rn_rivsil', '1', &
         'river silicate scaling factor', default=1.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_rivfer, 'rn_rivfer', '1', &
         'river iron scaling factor (1 - estuarine retention)', default=0.25_rk, minimum=0.0_rk)
      call self%get_parameter(self%ferat3, 'ferat3', 'mol Fe mol C-1', &
         'Fe:C ratio carried with river DOC', default=2.0e-6_rk, minimum=0.0_rk)

      call self%register_dependency(self%id_river_dic, 'river_dic_flux', 'mol C m-2 s-1', &
         'river DIC input flux')
      call self%register_dependency(self%id_river_doc, 'river_doc_flux', 'mol C m-2 s-1', &
         'river DOC input flux')
      call self%register_dependency(self%id_river_poc, 'river_poc_flux', 'mol C m-2 s-1', &
         'river POC input flux')
      call self%register_dependency(self%id_river_din, 'river_din_flux', 'mol N m-2 s-1', &
         'river DIN input flux')
      call self%register_dependency(self%id_river_po4, 'river_po4_flux', 'mol P m-2 s-1', &
         'river PO4 input flux')
      call self%register_dependency(self%id_river_sil, 'river_sil_flux', 'mol Si m-2 s-1', &
         'river silicate input flux')
      call self%register_dependency(self%id_river_fer, 'river_fer_flux', 'mol Fe m-2 s-1', &
         'river iron input flux')

      call self%register_state_dependency(self%id_dic, 'dic', 'mol C L-1',  'dissolved inorganic carbon')
      call self%register_state_dependency(self%id_tal, 'tal', 'mol eq L-1', 'alkalinity')
      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_din, 'din', 'mol N L-1',  'dissolved inorganic nitrogen')
      call self%register_state_dependency(self%id_po4, 'po4', 'mol P L-1',  'phosphate')
      call self%register_state_dependency(self%id_sil, 'sil', 'mol Si L-1', 'silicate')
      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_sfe, 'sfe', 'mol Fe L-1', 'small particulate iron')
      ! Default couplings to the standard PlankTOM instances; fabm.yaml can override them.
      call self%request_coupling(self%id_dic, 'dic/c')
      call self%request_coupling(self%id_tal, 'tal/tal')
      call self%request_coupling(self%id_doc, 'doc/c')
      call self%request_coupling(self%id_poc, 'pom_small/c')
      call self%request_coupling(self%id_din, 'din/n')
      call self%request_coupling(self%id_po4, 'po4/p')
      call self%request_coupling(self%id_sil, 'sil/si')
      call self%request_coupling(self%id_fer, 'fer/fe')
      call self%request_coupling(self%id_sfe, 'pom_small/fe')

      call self%register_diagnostic_variable(self%id_dic_flux, 'dic_river_flux', 'mol C m-2 s-1',  &
         'scaled river DIC flux', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_doc_flux, 'doc_river_flux', 'mol C m-2 s-1',  &
         'scaled river DOC flux', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_poc_flux, 'poc_river_flux', 'mol C m-2 s-1',  &
         'scaled river POC flux', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_din_flux, 'din_river_flux', 'mol N m-2 s-1',  &
         'scaled river DIN flux', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_po4_flux, 'po4_river_flux', 'mol P m-2 s-1',  &
         'scaled river PO4 flux', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_sil_flux, 'sil_river_flux', 'mol Si m-2 s-1', &
         'scaled river silicate flux', source=source_do_surface)
      call self%register_diagnostic_variable(self%id_fer_flux, 'fer_river_flux', 'mol Fe m-2 s-1', &
         'scaled river Fe flux (direct + DOC-borne)', source=source_do_surface)
   end subroutine initialize

   subroutine do_surface(self, _ARGUMENTS_DO_SURFACE_)
      class (type_uea_planktom_river), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_SURFACE_

      real(rk) :: f_dic, f_doc, f_poc, f_din, f_po4, f_sil, f_fer
      real(rk) :: fe_total

      _SURFACE_LOOP_BEGIN_
         _GET_HORIZONTAL_(self%id_river_dic, f_dic)
         _GET_HORIZONTAL_(self%id_river_doc, f_doc)
         _GET_HORIZONTAL_(self%id_river_poc, f_poc)
         _GET_HORIZONTAL_(self%id_river_din, f_din)
         _GET_HORIZONTAL_(self%id_river_po4, f_po4)
         _GET_HORIZONTAL_(self%id_river_sil, f_sil)
         _GET_HORIZONTAL_(self%id_river_fer, f_fer)

         f_dic = self%rn_rivdic * max(f_dic, 0.0_rk)
         f_doc = self%rn_rivdoc * max(f_doc, 0.0_rk)
         f_poc = self%rn_rivpoc * max(f_poc, 0.0_rk)
         f_din = self%rn_rivnit * max(f_din, 0.0_rk)
         f_po4 = self%rn_rivpo4 * max(f_po4, 0.0_rk)
         f_sil = self%rn_rivsil * max(f_sil, 0.0_rk)
         f_fer = self%rn_rivfer * max(f_fer, 0.0_rk)

         ! DOC-borne iron, mirroring trcini_planktom.F90:312-315
         fe_total = f_fer + self%ferat3 * f_doc

         _ADD_SURFACE_FLUX_(self%id_dic, f_dic    * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_tal, f_dic    * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_doc, f_doc    * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_poc, f_poc    * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_din, f_din    * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_po4, f_po4    * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_sil, f_sil    * surface_flux_conv)
         _ADD_SURFACE_FLUX_(self%id_fer, fe_total * surface_flux_conv)
         ! POC-borne iron, mirroring bgcbio.F90:491
         _ADD_SURFACE_FLUX_(self%id_sfe, self%ferat3 * f_poc * surface_flux_conv)

         _SET_SURFACE_DIAGNOSTIC_(self%id_dic_flux, f_dic)
         _SET_SURFACE_DIAGNOSTIC_(self%id_doc_flux, f_doc)
         _SET_SURFACE_DIAGNOSTIC_(self%id_poc_flux, f_poc)
         _SET_SURFACE_DIAGNOSTIC_(self%id_din_flux, f_din)
         _SET_SURFACE_DIAGNOSTIC_(self%id_po4_flux, f_po4)
         _SET_SURFACE_DIAGNOSTIC_(self%id_sil_flux, f_sil)
         _SET_SURFACE_DIAGNOSTIC_(self%id_fer_flux, fe_total)
      _SURFACE_LOOP_END_
   end subroutine do_surface

end module uea_planktom_river
