#include "fabm_driver.h"

! Particulate organic matter module mirroring the PISCES pom layout
! (see ~/FABM-PISCES/src/pom.F90). Owns the particle state, applies a
! top-down implicit upwind sinking sweep, and deposits at the bed from the exact
! same column flux. The speed is the constant ws, or NEMO PlankTOM's
! density-dependent speed (bgcsnk.F90) when rn_sisgoc is set. Departs from NEMO
! in being implicit, which needs no CFL limit on the speed. Optional pools are toggled
! through has_n/has_fe/has_cal/has_ara/has_si so the same type can be
! instantiated as a "small" particle (c+fe) or as a "large" particle
! (c+n+fe+cal+ara+si). Source-minus-sink for these pools comes from the
! modular process models via state-dependency couplings; this module owns
! transport only, with no remineralisation.

module uea_pom

   use fabm_types
   use uea_shared, only: rday, rtrn, redfield_nc, redfield_pc, &
      moworg, mowco3, mwsio2, rhoorg, rhoco3, rhsio2
   use mrho, only: rho

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_pom
      type (type_state_variable_id) :: id_c, id_n, id_fe, id_cal, id_ara, id_si

      type (type_bottom_state_variable_id) :: id_bc, id_bn, id_bfe, id_bcal, id_bara, id_bsi
      type (type_diagnostic_variable_id) :: id_c_flux
      type (type_horizontal_diagnostic_variable_id) :: id_bottom_c_flux, id_bottom_n_flux
      type (type_horizontal_diagnostic_variable_id) :: id_bottom_fe_flux, id_bottom_cal_flux
      type (type_horizontal_diagnostic_variable_id) :: id_bottom_ara_flux, id_bottom_si_flux

      type (type_dependency_id) :: id_tem, id_sal
      type (type_dependency_id) :: id_e3t_n, id_local_c_tendency, id_local_n_tendency
      type (type_dependency_id) :: id_local_fe_tendency, id_local_cal_tendency
      type (type_dependency_id) :: id_local_ara_tendency, id_local_si_tendency
      type (type_global_dependency_id) :: id_max_dt

      logical  :: has_n, has_fe, has_cal, has_ara, has_si
      real(rk) :: ws
      real(rk) :: rn_sisgoc, rn_siegoc, rn_snkmax
      real(rk) :: default_max_dt
      real(rk) :: c_floor, n_floor, fe_floor, cal_floor, ara_floor, si_floor
   contains
      procedure :: initialize
      procedure :: do_column
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_pom), intent(inout), target :: self
      integer,              intent(in)            :: configunit

      real(rk) :: ic_c, ic_n, ic_fe, ic_cal, ic_ara, ic_si

      call self%register_implemented_routines((/source_do_column/))

      call self%get_parameter(self%has_n,   'has_n',   '', 'include nitrogen pool',          default=.false.)
      call self%get_parameter(self%has_fe,  'has_fe',  '', 'include iron pool',              default=.true.)
      call self%get_parameter(self%has_cal, 'has_cal', '', 'include calcite pool',           default=.false.)
      call self%get_parameter(self%has_ara, 'has_ara', '', 'include aragonite pool',         default=.false.)
      call self%get_parameter(self%has_si,  'has_si',  '', 'include detrital silica pool',   default=.false.)

      call self%get_parameter(self%ws, 'ws', 'm d-1', &
         'sinking velocity (the minimum one if rn_sisgoc > 0)', default=10.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_sisgoc, 'rn_sisgoc', 'm d-1 (g m-3)^(-rn_siegoc)', &
         'scale of the density-dependent sinking velocity (0: constant velocity ws)', default=0.0_rk, minimum=0.0_rk)
      if (self%rn_sisgoc > 0.0_rk) then
         call self%get_parameter(self%rn_siegoc, 'rn_siegoc', '-', &
            'exponent of the density-dependent sinking velocity')
         call self%get_parameter(self%rn_snkmax, 'rn_snkmax', 'm d-1', &
            'maximum sinking velocity', minimum=0.0_rk)
      end if
      call self%get_parameter(self%default_max_dt, 'default_max_dt', 's', &
         'fallback dt used when the host does not supply standard_variables%maximum_time_step', &
         default=86400.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%c_floor, 'c_floor', 'mol C L-1', &
         'minimum carbon concentration retained after local processes and sinking', &
         default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%n_floor, 'n_floor', 'mol N L-1', &
         'minimum nitrogen concentration retained after local processes and sinking', &
         default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%fe_floor, 'fe_floor', 'mol Fe L-1', &
         'minimum iron concentration retained after local processes and sinking', &
         default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%cal_floor, 'cal_floor', 'mol C L-1', &
         'minimum calcite concentration retained after local processes and sinking', &
         default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%ara_floor, 'ara_floor', 'mol C L-1', &
         'minimum aragonite concentration retained after local processes and sinking', &
         default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%si_floor, 'si_floor', 'mol Si L-1', &
         'minimum detrital-silica concentration retained after local processes and sinking', &
         default=0.0_rk, minimum=0.0_rk)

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

      ! Deposit the exact lower-face flux retained by do_column. FABM supports
      ! bottom-state source terms from a column routine (see its built-in
      ! projected-rate distributor), so no second bottom-flux calculation is
      ! needed.
      self%id_bc%bottom_sms%link%target%source = source_do_column
      if (self%has_n)   self%id_bn%bottom_sms%link%target%source = source_do_column
      if (self%has_fe)  self%id_bfe%bottom_sms%link%target%source = source_do_column
      if (self%has_cal) self%id_bcal%bottom_sms%link%target%source = source_do_column
      if (self%has_ara) self%id_bara%bottom_sms%link%target%source = source_do_column
      if (self%has_si)  self%id_bsi%bottom_sms%link%target%source = source_do_column

      ! export at any depth: the sum over the particle classes at that cell face
      call self%register_diagnostic_variable(self%id_c_flux, 'c_flux', &
         'mol C m-2 s-1', 'sinking carbon flux through the lower face of the cell', &
         source=source_do_column)
      call self%register_diagnostic_variable(self%id_bottom_c_flux, 'bottom_c_flux', &
         'mol C m-2 s-1', 'final carbon flux through the bottom water-column interface', &
         source=source_do_column)
      if (self%has_n) call self%register_diagnostic_variable(self%id_bottom_n_flux, 'bottom_n_flux', &
         'mol N m-2 s-1', 'final nitrogen flux through the bottom water-column interface', &
         source=source_do_column)
      if (self%has_fe) call self%register_diagnostic_variable(self%id_bottom_fe_flux, 'bottom_fe_flux', &
         'mol Fe m-2 s-1', 'final iron flux through the bottom water-column interface', &
         source=source_do_column)
      if (self%has_cal) call self%register_diagnostic_variable(self%id_bottom_cal_flux, 'bottom_cal_flux', &
         'mol C m-2 s-1', 'final calcite flux through the bottom water-column interface', &
         source=source_do_column)
      if (self%has_ara) call self%register_diagnostic_variable(self%id_bottom_ara_flux, 'bottom_ara_flux', &
         'mol C m-2 s-1', 'final aragonite flux through the bottom water-column interface', &
         source=source_do_column)
      if (self%has_si) call self%register_diagnostic_variable(self%id_bottom_si_flux, 'bottom_si_flux', &
         'mol Si m-2 s-1', 'final detrital-silica flux through the bottom water-column interface', &
         source=source_do_column)

      call self%register_dependency(self%id_e3t_n, standard_variables%cell_thickness)
      call self%register_dependency(self%id_max_dt, standard_variables%maximum_time_step)
      if (self%rn_sisgoc > 0.0_rk) then
         call self%register_dependency(self%id_tem, standard_variables%temperature)
         call self%register_dependency(self%id_sal, standard_variables%practical_salinity)
      end if
      call self%register_dependency(self%id_local_c_tendency, 'local_c_tendency', &
         'mol C L-1 d-1', 'local carbon tendency excluding sinking', required=.false.)
      if (self%has_n) call self%register_dependency(self%id_local_n_tendency, 'local_n_tendency', &
         'mol N L-1 d-1', 'local nitrogen tendency excluding sinking', required=.false.)
      if (self%has_fe) call self%register_dependency(self%id_local_fe_tendency, 'local_fe_tendency', &
         'mol Fe L-1 d-1', 'local iron tendency excluding sinking', required=.false.)
      if (self%has_cal) call self%register_dependency(self%id_local_cal_tendency, 'local_cal_tendency', &
         'mol C L-1 d-1', 'local calcite tendency excluding sinking', required=.false.)
      if (self%has_ara) call self%register_dependency(self%id_local_ara_tendency, 'local_ara_tendency', &
         'mol C L-1 d-1', 'local aragonite tendency excluding sinking', required=.false.)
      if (self%has_si) call self%register_dependency(self%id_local_si_tendency, 'local_si_tendency', &
         'mol Si L-1 d-1', 'local detrital-silica tendency excluding sinking', required=.false.)
   end subroutine initialize

   subroutine do_column(self, _ARGUMENTS_DO_COLUMN_)
      ! Top-down upwind sinking, backward Euler over the host's time step. Each
      ! cell depends only on the one above, so one sweep solves it exactly. The
      ! full advection divergence (inflow from
      ! above minus outflow to below) is applied per cell as a source. The
      ! bottom cell's outflow is also added directly to the sediment pools
      ! after the sweep. This uses the exact same flux for water-column loss
      ! and sediment gain.
      class (type_uea_pom), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_COLUMN_

      real(rk), parameter :: vol_to_area = 1000.0_rk  ! mol L-1 -> mol m-3
      real(rk) :: e3t_n, max_dt, ws, tem, sal
      real(rk) :: local_c_tendency, local_n_tendency, local_fe_tendency
      real(rk) :: local_cal_tendency, local_ara_tendency, local_si_tendency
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

         _GET_(self%id_c, c)
         cal = 0.0_rk
         ara = 0.0_rk
         si = 0.0_rk
         if (self%has_cal) _GET_(self%id_cal, cal)
         if (self%has_ara) _GET_(self%id_ara, ara)
         if (self%has_si)  _GET_(self%id_si, si)
         ws = self%ws / rday
         if (self%rn_sisgoc > 0.0_rk) then
            _GET_(self%id_tem, tem)
            _GET_(self%id_sal, sal)
            ws = ballasted_velocity(self, c, cal, ara, si, rho(sal, tem, 0.0_rk)) / rday
         end if

         local_c_tendency = 0.0_rk
         if (_AVAILABLE_(self%id_local_c_tendency)) &
            _GET_(self%id_local_c_tendency, local_c_tendency)
         flux_out_c = implicit_outgoing_flux(c, self%c_floor, local_c_tendency, &
            flux_in_c, e3t_n, max_dt, ws)
         _ADD_SOURCE_(self%id_c, (flux_in_c - flux_out_c) / e3t_n)
         _SET_DIAGNOSTIC_(self%id_c_flux, flux_out_c * vol_to_area)
         flux_in_c = flux_out_c

         if (self%has_n) then
            _GET_(self%id_n, n)
            local_n_tendency = 0.0_rk
            if (_AVAILABLE_(self%id_local_n_tendency)) &
               _GET_(self%id_local_n_tendency, local_n_tendency)
            flux_out_n = implicit_outgoing_flux(n, self%n_floor, local_n_tendency, &
               flux_in_n, e3t_n, max_dt, ws)
            _ADD_SOURCE_(self%id_n, (flux_in_n - flux_out_n) / e3t_n)
            flux_in_n = flux_out_n
         end if
         if (self%has_fe) then
            _GET_(self%id_fe, fe)
            local_fe_tendency = 0.0_rk
            if (_AVAILABLE_(self%id_local_fe_tendency)) &
               _GET_(self%id_local_fe_tendency, local_fe_tendency)
            flux_out_fe = implicit_outgoing_flux(fe, self%fe_floor, local_fe_tendency, &
               flux_in_fe, e3t_n, max_dt, ws)
            _ADD_SOURCE_(self%id_fe, (flux_in_fe - flux_out_fe) / e3t_n)
            flux_in_fe = flux_out_fe
         end if
         if (self%has_cal) then
            local_cal_tendency = 0.0_rk
            if (_AVAILABLE_(self%id_local_cal_tendency)) &
               _GET_(self%id_local_cal_tendency, local_cal_tendency)
            flux_out_cal = implicit_outgoing_flux(cal, self%cal_floor, local_cal_tendency, &
               flux_in_cal, e3t_n, max_dt, ws)
            _ADD_SOURCE_(self%id_cal, (flux_in_cal - flux_out_cal) / e3t_n)
            flux_in_cal = flux_out_cal
         end if
         if (self%has_ara) then
            local_ara_tendency = 0.0_rk
            if (_AVAILABLE_(self%id_local_ara_tendency)) &
               _GET_(self%id_local_ara_tendency, local_ara_tendency)
            flux_out_ara = implicit_outgoing_flux(ara, self%ara_floor, local_ara_tendency, &
               flux_in_ara, e3t_n, max_dt, ws)
            _ADD_SOURCE_(self%id_ara, (flux_in_ara - flux_out_ara) / e3t_n)
            flux_in_ara = flux_out_ara
         end if
         if (self%has_si) then
            local_si_tendency = 0.0_rk
            if (_AVAILABLE_(self%id_local_si_tendency)) &
               _GET_(self%id_local_si_tendency, local_si_tendency)
            flux_out_si = implicit_outgoing_flux(si, self%si_floor, local_si_tendency, &
               flux_in_si, e3t_n, max_dt, ws)
            _ADD_SOURCE_(self%id_si, (flux_in_si - flux_out_si) / e3t_n)
            flux_in_si = flux_out_si
         end if
      _DOWNWARD_LOOP_END_

      _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bottom_c_flux, flux_in_c * vol_to_area)
      if (self%has_n)   _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bottom_n_flux, flux_in_n * vol_to_area)
      if (self%has_fe)  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bottom_fe_flux, flux_in_fe * vol_to_area)
      if (self%has_cal) _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bottom_cal_flux, flux_in_cal * vol_to_area)
      if (self%has_ara) _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bottom_ara_flux, flux_in_ara * vol_to_area)
      if (self%has_si)  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bottom_si_flux, flux_in_si * vol_to_area)
      _ADD_BOTTOM_SOURCE_(self%id_bc, flux_in_c * vol_to_area)
      if (self%has_n)   _ADD_BOTTOM_SOURCE_(self%id_bn,   flux_in_n * vol_to_area)
      if (self%has_fe)  _ADD_BOTTOM_SOURCE_(self%id_bfe,  flux_in_fe * vol_to_area)
      if (self%has_cal) _ADD_BOTTOM_SOURCE_(self%id_bcal, flux_in_cal * vol_to_area)
      if (self%has_ara) _ADD_BOTTOM_SOURCE_(self%id_bara, flux_in_ara * vol_to_area)
      if (self%has_si)  _ADD_BOTTOM_SOURCE_(self%id_bsi,  flux_in_si * vol_to_area)
   end subroutine do_column

   pure real(rk) function ballasted_velocity(self, goc, cal, ara, si, density)
      ! Sinking velocity (m d-1) from the excess density of the particle over
      ! seawater, NEMO PlankTOM bgcsnk.F90. The particle concentrations are in
      ! mol L-1, density in kg m-3 at the surface (NEMO's rhop).
      class (type_uea_pom), intent(in) :: self
      real(rk), intent(in) :: goc, cal, ara, si, density

      real(rk) :: excess

      excess = (goc * moworg + (cal + ara) * mowco3 + si * mwsio2) * 1.0e6_rk &
         / max(goc * moworg / rhoorg + (cal + ara) * mowco3 / rhoco3 + si * mwsio2 / rhsio2, rtrn) &
         - density * 1000.0_rk
      ballasted_velocity = min(max(self%rn_sisgoc * max(excess, 0.0_rk)**self%rn_siegoc, self%ws), self%rn_snkmax)
   end function ballasted_velocity

   pure real(rk) function implicit_outgoing_flux(concentration, floor, local_tendency, &
      incoming_flux, thickness, max_dt, velocity)
      real(rk), intent(in) :: concentration, floor, local_tendency
      real(rk), intent(in) :: incoming_flux, thickness, max_dt, velocity

      real(rk) :: available

      ! what the cell would hold at the end of the step if nothing left it
      available = max(concentration + max_dt * (local_tendency / rday + incoming_flux / thickness), 0.0_rk)
      implicit_outgoing_flux = min(velocity * available / (1.0_rk + velocity * max_dt / thickness), &
         max(0.0_rk, (available - floor) * thickness / max_dt))
   end function implicit_outgoing_flux

end module uea_pom
