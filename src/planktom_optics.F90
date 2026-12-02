#include "fabm_driver.h"

! Two-band (blue-green + red) optics following Manizza et al. 2005.
! Reproduces the etot calculation in the original NEMO3.6-TOM6
! OPA_SRC/TRA/traqsr.F90 #if defined key_planktom block.
! Per-PFT chlorophyll absorption preserves PlankTOM's PFT-specific
! self-shading (rn_kgrphy, rn_krdphy from natlit namelist).

module uea_planktom_optics

   use fabm_types
   use uea_shared, only: rtrn, nphy

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_planktom_optics
      type (type_dependency_id)          :: id_e3t_n
      type (type_dependency_id)          :: id_chl(nphy)
      type (type_surface_dependency_id)  :: id_qsr
      type (type_horizontal_dependency_id) :: id_ice
      type (type_diagnostic_variable_id) :: id_etot

      real(rk) :: parlux               ! per-band surface PAR fraction = (1 - rn_abs) / 2
      real(rk) :: ekw_grn, ekw_red     ! pure-water blue-green / red attenuation (m-1)
      real(rk) :: kgr(nphy), krd(nphy) ! per-PFT Chl absorption (m2 mg-Chl-1)
   contains
      procedure :: initialize
      procedure :: do_column
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_planktom_optics), intent(inout), target :: self
      integer, intent(in) :: configunit

      character(len=3), parameter :: tag(nphy) = ['dia', 'mix', 'coc', 'pic', 'pha', 'fix']
      character(len=24), parameter :: long(nphy) = [character(len=24) :: &
         'diatom', 'mixed phytoplankton', 'coccolithophore', &
         'picophytoplankton', 'phaeocystis', 'diazotroph']

      ! Reference defaults (namelist.trc.sms, &natlit)
      real(rk), parameter :: kgr_default(nphy) = [0.0118_rk, 0.0257_rk, 0.0257_rk, 0.0696_rk, 0.0257_rk, 0.0657_rk]
      real(rk), parameter :: krd_default(nphy) = [0.0056_rk, 0.0098_rk, 0.0098_rk, 0.0197_rk, 0.0098_rk, 0.0181_rk]

      real(rk) :: rn_abs
      integer  :: i

      call self%register_implemented_routines((/source_do_column/))

      call self%get_parameter(rn_abs, 'rn_abs', '1', &
         'shortwave fraction absorbed in the very near surface (NEMO namtra_qsr)', &
         default=0.58_rk, minimum=0.0_rk, maximum=1.0_rk)
      self%parlux = (1.0_rk - rn_abs) / 2.0_rk

      call self%get_parameter(self%ekw_grn, 'rn_ekwgrn', 'm-1', &
         'pure-water blue-green absorption', default=0.0232_rk, minimum=0.0_rk)
      call self%get_parameter(self%ekw_red, 'rn_ekwred', 'm-1', &
         'pure-water red absorption', default=0.225_rk, minimum=0.0_rk)

      do i = 1, nphy
         call self%get_parameter(self%kgr(i), 'rn_kgrphy_' // tag(i), 'm2 mg-1', &
            trim(long(i)) // ' blue-green absorption per chlorophyll', &
            default=kgr_default(i), minimum=0.0_rk)
         call self%get_parameter(self%krd(i), 'rn_krdphy_' // tag(i), 'm2 mg-1', &
            trim(long(i)) // ' red absorption per chlorophyll', &
            default=krd_default(i), minimum=0.0_rk)
         call self%register_dependency(self%id_chl(i), 'chl_' // tag(i), 'g Chl L-1', &
            trim(long(i)) // ' chlorophyll')
         ! Default coupling to the standard PlankTOM instance; fabm.yaml can override it.
         call self%request_coupling(self%id_chl(i), tag(i) // '/ch')
      end do

      call self%register_dependency(self%id_e3t_n, standard_variables%cell_thickness)
      call self%register_dependency(self%id_qsr, standard_variables%surface_downwelling_shortwave_flux)
      call self%register_horizontal_dependency(self%id_ice, standard_variables%ice_area_fraction, required=.false.)

      call self%register_diagnostic_variable(self%id_etot, 'etot', 'W m-2', &
         'PAR at mid-cell (Manizza 2-band)', source=source_do_column)
   end subroutine initialize

   subroutine do_column(self, _ARGUMENTS_DO_COLUMN_)
      class (type_uea_planktom_optics), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_COLUMN_

      integer  :: i
      real(rk) :: qsr, eliblu, elired, etot, e3t_n, ekg, ekr, chl, fice

      _GET_SURFACE_(self%id_qsr, qsr)
      ! Only the open water fraction is lit, as in NEMO, whose qsr reaching PlankTOM is already
      ! the ocean's share. A host whose shortwave already has the ice taken out must not provide
      ! ice_area_fraction here.
      if (_AVAILABLE_HORIZONTAL_(self%id_ice)) then
         _GET_HORIZONTAL_(self%id_ice, fice)
         qsr = qsr * (1.0_rk - fice)
      end if

      eliblu = self%parlux * qsr
      elired = self%parlux * qsr

      _DOWNWARD_LOOP_BEGIN_
         _GET_(self%id_e3t_n, e3t_n)

         ekg = self%ekw_grn
         ekr = self%ekw_red
         do i = 1, nphy
            _GET_(self%id_chl(i), chl)
            ! chl is in g Chl L-1; *1e6 converts to mg Chl m-3
            ekg = ekg + chl * self%kgr(i) * 1.0e6_rk
            ekr = ekr + chl * self%krd(i) * 1.0e6_rk
         end do

         etot = eliblu * exp(-0.5_rk * ekg * e3t_n) + elired * exp(-0.5_rk * ekr * e3t_n)
         _SET_DIAGNOSTIC_(self%id_etot, etot)

         eliblu = eliblu * exp(-ekg * e3t_n)
         elired = elired * exp(-ekr * e3t_n)
      _DOWNWARD_LOOP_END_
   end subroutine do_column

end module uea_planktom_optics
