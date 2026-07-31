#include "fabm_driver.h"

! Particulate organic matter module mirroring the PISCES pom layout
! (see ~/FABM-PISCES/src/pom.F90). Owns the particle state, registers
! a constant sinking velocity via vertical_movement, and deposits at the
! bed in do_bottom with a CFL-capped flux. Optional pools are toggled
! through has_n/has_fe/has_cal/has_ara/has_si so the same type can be
! instantiated as a "small" particle (c+fe) or as a "large" particle
! (c+n+fe+cal+ara+si). Source-minus-sink for these pools comes from the
! big uea_planktom model via state-dependency couplings; this module is
! intentionally pure-sinking, with no remineralisation in this phase.

module uea_pom

   use fabm_types
   use uea_shared, only: rday, redfield_nc, redfield_pc

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_pom
      type (type_state_variable_id) :: id_c, id_n, id_fe, id_cal, id_ara, id_si

      type (type_bottom_state_variable_id) :: id_bc, id_bn, id_bfe, id_bcal, id_bara, id_bsi

      type (type_dependency_id)        :: id_e3t_n
      type (type_global_dependency_id) :: id_max_dt

      logical  :: has_n, has_fe, has_cal, has_ara, has_si
      real(rk) :: ws
      real(rk) :: cfl_safety
      real(rk) :: default_max_dt
   contains
      procedure :: initialize
      procedure :: do_column
      procedure :: do_bottom
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_pom), intent(inout), target :: self
      integer,              intent(in)            :: configunit

      real(rk) :: ic_c, ic_n, ic_fe, ic_cal, ic_ara, ic_si

      call self%register_implemented_routines((/source_do_column, source_do_bottom/))

      call self%get_parameter(self%has_n,   'has_n',   '', 'include nitrogen pool',          default=.false.)
      call self%get_parameter(self%has_fe,  'has_fe',  '', 'include iron pool',              default=.true.)
      call self%get_parameter(self%has_cal, 'has_cal', '', 'include calcite pool',           default=.false.)
      call self%get_parameter(self%has_ara, 'has_ara', '', 'include aragonite pool',         default=.false.)
      call self%get_parameter(self%has_si,  'has_si',  '', 'include detrital silica pool',   default=.false.)

      call self%get_parameter(self%ws, 'ws', 'm d-1', 'sinking velocity', default=10.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%cfl_safety, 'cfl_safety', '1', &
         'CFL safety factor for the bottom-flux velocity cap', default=0.99_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%default_max_dt, 'default_max_dt', 's', &
         'fallback dt used when the host does not supply standard_variables%maximum_time_step', &
         default=86400.0_rk, minimum=0.0_rk)

      call self%get_parameter(ic_c,   'initial_c',   'mol C L-1',  'initial carbon concentration',     default=0.5e-6_rk, minimum=0.0_rk)
      call self%get_parameter(ic_n,   'initial_n',   'mol N L-1',  'initial nitrogen concentration',   default=0.0_rk,    minimum=0.0_rk)
      call self%get_parameter(ic_fe,  'initial_fe',  'mol Fe L-1', 'initial iron concentration',       default=1.0e-12_rk,minimum=0.0_rk)
      call self%get_parameter(ic_cal, 'initial_cal', 'mol C L-1',  'initial calcite concentration',    default=0.0_rk,    minimum=0.0_rk)
      call self%get_parameter(ic_ara, 'initial_ara', 'mol C L-1',  'initial aragonite concentration',  default=0.0_rk,    minimum=0.0_rk)
      call self%get_parameter(ic_si,  'initial_si',  'mol Si L-1', 'initial detrital silica concentration', default=0.0_rk, minimum=0.0_rk)

      ! Sinking is implemented in do_column via a top-down upwind sweep, so we
      ! deliberately do NOT register vertical_movement here. Routing the source
      ! to source_do_column gives us full control over the numerical scheme
      ! (PISCES POM does the same: it puts sinking + remin into do_column for
      ! its lability-class analytical decay; we only do sinking).

      call self%register_state_variable(self%id_c, 'c', 'mol C L-1', 'carbon concentration', &
         initial_value=ic_c, minimum=0.0_rk)
      self%id_c%sms%link%target%source = source_do_column
      call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_c, scale_factor=1.0e6_rk)
      call self%add_to_aggregate_variable(standard_variables%total_phosphorus, self%id_c, scale_factor=redfield_pc * 1.0e6_rk)
      if (.not. self%has_n) then
         call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_c, scale_factor=redfield_nc * 1.0e6_rk)
      end if

      if (self%has_n) then
         call self%register_state_variable(self%id_n, 'n', 'mol N L-1', 'nitrogen concentration', &
            initial_value=ic_n, minimum=0.0_rk)
         self%id_n%sms%link%target%source = source_do_column
         call self%add_to_aggregate_variable(standard_variables%total_nitrogen, self%id_n, scale_factor=1.0e6_rk)
      end if
      if (self%has_fe) then
         call self%register_state_variable(self%id_fe, 'fe', 'mol Fe L-1', 'iron concentration', &
            initial_value=ic_fe, minimum=0.0_rk)
         self%id_fe%sms%link%target%source = source_do_column
         call self%add_to_aggregate_variable(standard_variables%total_iron, self%id_fe, scale_factor=1.0e9_rk)
      end if
      if (self%has_cal) then
         call self%register_state_variable(self%id_cal, 'cal', 'mol C L-1', 'calcite concentration', &
            initial_value=ic_cal, minimum=0.0_rk)
         self%id_cal%sms%link%target%source = source_do_column
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_cal, scale_factor=1.0e6_rk)
      end if
      if (self%has_ara) then
         call self%register_state_variable(self%id_ara, 'ara', 'mol C L-1', 'aragonite concentration', &
            initial_value=ic_ara, minimum=0.0_rk)
         self%id_ara%sms%link%target%source = source_do_column
         call self%add_to_aggregate_variable(standard_variables%total_carbon, self%id_ara, scale_factor=1.0e6_rk)
      end if
      if (self%has_si) then
         call self%register_state_variable(self%id_si, 'si', 'mol Si L-1', 'detrital silica concentration', &
            initial_value=ic_si, minimum=0.0_rk)
         self%id_si%sms%link%target%source = source_do_column
         call self%add_to_aggregate_variable(standard_variables%total_silicate, self%id_si, scale_factor=1.0e6_rk)
      end if

      call self%register_state_dependency(self%id_bc, 'bc', 'mol C m-2', 'target sediment pool for carbon')
      if (self%has_n)   call self%register_state_dependency(self%id_bn,   'bn',   'mol N m-2',  'target sediment pool for nitrogen')
      if (self%has_fe)  call self%register_state_dependency(self%id_bfe,  'bfe',  'mol Fe m-2', 'target sediment pool for iron')
      if (self%has_cal) call self%register_state_dependency(self%id_bcal, 'bcal', 'mol C m-2',  'target sediment pool for calcite')
      if (self%has_ara) call self%register_state_dependency(self%id_bara, 'bara', 'mol C m-2',  'target sediment pool for aragonite')
      if (self%has_si)  call self%register_state_dependency(self%id_bsi,  'bsi',  'mol Si m-2', 'target sediment pool for detrital silica')

      call self%register_dependency(self%id_e3t_n, standard_variables%cell_thickness)
      call self%register_dependency(self%id_max_dt, standard_variables%maximum_time_step)
   end subroutine initialize

   subroutine do_column(self, _ARGUMENTS_DO_COLUMN_)
      ! Top-down upwind sinking. The full advection divergence (inflow from
      ! above minus outflow to below) is applied per cell as a source. The
      ! bottom cell's outflow is the sediment-deposition flux; it is added
      ! to the bgc/sed_* pools by do_bottom (which intentionally does NOT
      ! subtract from the water column — the subtraction is already in this
      ! divergence). Mass is conserved across the water column + sediment
      ! state via the symmetry: (mass leaving bottom water cell here)
      !  == (mass arriving at sed_* in do_bottom).
      class (type_uea_pom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_COLUMN_

      real(rk) :: e3t_n, max_dt, ws_eff
      real(rk) :: c, n, fe, cal, ara, si
      real(rk) :: flux_in_c, flux_in_n, flux_in_fe, flux_in_cal, flux_in_ara, flux_in_si
      real(rk) :: flux_out_c, flux_out_n, flux_out_fe, flux_out_cal, flux_out_ara, flux_out_si

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, 1.0_rk)
      else
         max_dt = max(self%default_max_dt, 1.0_rk)
      end if

      ! Surface boundary: no incoming particle flux from above.
      flux_in_c   = 0.0_rk
      flux_in_n   = 0.0_rk
      flux_in_fe  = 0.0_rk
      flux_in_cal = 0.0_rk
      flux_in_ara = 0.0_rk
      flux_in_si  = 0.0_rk

      _DOWNWARD_LOOP_BEGIN_
         _GET_(self%id_e3t_n, e3t_n)
         e3t_n = max(e3t_n, 1.0e-3_rk)
         ws_eff = min(self%cfl_safety * e3t_n / max_dt, self%ws / rday)

         _GET_(self%id_c, c)
         flux_out_c = ws_eff * c
         _ADD_SOURCE_(self%id_c, (flux_in_c - flux_out_c) / e3t_n)
         flux_in_c = flux_out_c

         if (self%has_n) then
            _GET_(self%id_n, n)
            flux_out_n = ws_eff * n
            _ADD_SOURCE_(self%id_n, (flux_in_n - flux_out_n) / e3t_n)
            flux_in_n = flux_out_n
         end if
         if (self%has_fe) then
            _GET_(self%id_fe, fe)
            flux_out_fe = ws_eff * fe
            _ADD_SOURCE_(self%id_fe, (flux_in_fe - flux_out_fe) / e3t_n)
            flux_in_fe = flux_out_fe
         end if
         if (self%has_cal) then
            _GET_(self%id_cal, cal)
            flux_out_cal = ws_eff * cal
            _ADD_SOURCE_(self%id_cal, (flux_in_cal - flux_out_cal) / e3t_n)
            flux_in_cal = flux_out_cal
         end if
         if (self%has_ara) then
            _GET_(self%id_ara, ara)
            flux_out_ara = ws_eff * ara
            _ADD_SOURCE_(self%id_ara, (flux_in_ara - flux_out_ara) / e3t_n)
            flux_in_ara = flux_out_ara
         end if
         if (self%has_si) then
            _GET_(self%id_si, si)
            flux_out_si = ws_eff * si
            _ADD_SOURCE_(self%id_si, (flux_in_si - flux_out_si) / e3t_n)
            flux_in_si = flux_out_si
         end if
      _DOWNWARD_LOOP_END_
   end subroutine do_column

   subroutine do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      ! Deposit the bottom-cell outflow into the sediment pools. The matching
      ! subtraction from the water-column tracer happens in do_column
      ! (the bottom cell's source already includes the -ws*c/h outflow term);
      ! adding _ADD_BOTTOM_FLUX_ here would double-count.
      class (type_uea_pom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_

      real(rk), parameter :: vol_to_area = 1000.0_rk  ! mol L-1 -> mol m-3
      real(rk) :: e3t_n, max_dt, ws_eff
      real(rk) :: c, n, fe, cal, ara, si

      if (self%id_max_dt%global_index /= -1) then
         _GET_GLOBAL_(self%id_max_dt, max_dt)
         max_dt = max(max_dt, 1.0_rk)
      else
         max_dt = max(self%default_max_dt, 1.0_rk)
      end if

      _BOTTOM_LOOP_BEGIN_
         _GET_(self%id_e3t_n, e3t_n)
         e3t_n = max(e3t_n, 1.0e-3_rk)
         ws_eff = min(self%cfl_safety * e3t_n / max_dt, self%ws / rday)

         _GET_(self%id_c, c)
         _ADD_BOTTOM_SOURCE_(self%id_bc, ws_eff * c * vol_to_area)

         if (self%has_n) then
            _GET_(self%id_n, n)
            _ADD_BOTTOM_SOURCE_(self%id_bn, ws_eff * n * vol_to_area)
         end if
         if (self%has_fe) then
            _GET_(self%id_fe, fe)
            _ADD_BOTTOM_SOURCE_(self%id_bfe, ws_eff * fe * vol_to_area)
         end if
         if (self%has_cal) then
            _GET_(self%id_cal, cal)
            _ADD_BOTTOM_SOURCE_(self%id_bcal, ws_eff * cal * vol_to_area)
         end if
         if (self%has_ara) then
            _GET_(self%id_ara, ara)
            _ADD_BOTTOM_SOURCE_(self%id_bara, ws_eff * ara * vol_to_area)
         end if
         if (self%has_si) then
            _GET_(self%id_si, si)
            _ADD_BOTTOM_SOURCE_(self%id_bsi, ws_eff * si * vol_to_area)
         end if
      _BOTTOM_LOOP_END_
   end subroutine do_bottom

end module uea_pom
