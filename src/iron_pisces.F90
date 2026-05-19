#include "fabm_driver.h"

! PISCES iron chemistry as a standalone FABM submodel.
!
! Wraps uea_pisces_iron::iron_pisces_chemistry as a pluggable chemistry
! provider for uea_planktom, mirroring the iron_planktom submodel's
! interface contract (same 11 diagnostic outputs). The biology
! integration loop in planktom.F90 reads these diagnostics and applies
! them inside its own Fe-availability limiter.
!
! Optional environmental dependencies (xdiss, zdust, etot_ndcy, fr_i) are
! registered with required=.false. and fall back to safe defaults in do(),
! matching the inline fallback behaviour the legacy call site in
! planktom.F90 had.
!
! Bit-identity note: the legacy call site at planktom.F90:580 passes
! hi=0.0 into iron_pisces_chemistry (line 405 zeroes hi at the start of
! each cell; carbonate_speciation does not run until later). This means
! the Fe(III) precipitation term is effectively disabled (fe3sol explodes
! when hi -> 0, so precip = max(0, Fe3 - fe3sol) -> 0). For bit-identical
! regression this submodel preserves that behaviour by hardcoding hi=0.

module uea_iron_pisces

   use fabm_types
   use uea_shared,     only: rtrn, ntracer, &
                             jppoc, jpgoc, jphoc, jpcal, jpdsi
   use uea_pisces_iron, only: iron_pisces_chemistry

   implicit none

   private

   type, extends(type_base_model), public :: type_uea_iron_pisces
      type (type_state_variable_id) :: id_fer, id_doc
      type (type_state_variable_id) :: id_poc, id_goc, id_hoc
      type (type_state_variable_id) :: id_dsi, id_cal

      type (type_dependency_id)            :: id_temp, id_salt, id_depth, id_par
      type (type_dependency_id)            :: id_etot_ndcy, id_xdiss, id_zdust
      type (type_horizontal_dependency_id) :: id_lat
      type (type_surface_dependency_id)    :: id_fr_i

      type (type_diagnostic_variable_id) :: id_xscave
      type (type_diagnostic_variable_id) :: id_xscave_to_sfe, id_xscave_to_bfe, id_xscave_to_ufe
      type (type_diagnostic_variable_id) :: id_fer_extra_loss, id_fer_photolysis_gain
      type (type_diagnostic_variable_id) :: id_dy_sfe_coll, id_dy_bfe_coll, id_dy_ufe_coll
      type (type_diagnostic_variable_id) :: id_fe3, id_fel1

      real(rk) :: rn_pisces_ligand, rn_pisces_xlam1, rn_pisces_xlamdust
      real(rk) :: rn_pisces_kfep, rn_pisces_light
      real(rk) :: default_xdiss, default_zdust
   contains
      procedure :: initialize
      procedure :: do
   end type

contains

   subroutine initialize(self, configunit)
      class (type_uea_iron_pisces), intent(inout), target :: self
      integer, intent(in) :: configunit

      call self%register_implemented_routines((/source_do/))

      call self%register_state_dependency(self%id_fer, 'fer', 'mol Fe L-1', 'dissolved iron')
      call self%register_state_dependency(self%id_doc, 'doc', 'mol C L-1',  'dissolved organic carbon')
      call self%register_state_dependency(self%id_poc, 'poc', 'mol C L-1',  'small particulate organic carbon')
      call self%register_state_dependency(self%id_goc, 'goc', 'mol C L-1',  'large particulate organic carbon')
      call self%register_state_dependency(self%id_hoc, 'hoc', 'mol C L-1',  'huge particulate organic carbon')
      call self%register_state_dependency(self%id_dsi, 'dsi', 'mol Si L-1', 'biogenic silica')
      call self%register_state_dependency(self%id_cal, 'cal', 'mol C L-1',  'calcite')

      call self%register_dependency(self%id_temp,  standard_variables%temperature)
      call self%register_dependency(self%id_salt,  standard_variables%practical_salinity)
      call self%register_dependency(self%id_depth, standard_variables%depth)
      call self%register_dependency(self%id_par,   standard_variables%downwelling_photosynthetic_radiative_flux)
      call self%register_horizontal_dependency(self%id_lat, standard_variables%latitude)

      ! Optional forcings: shear (s-1), dust column conc (g m-3), daily PAR
      ! (W m-2), surface ice fraction (-). Each falls back to a safe default
      ! in do() if not coupled in yaml.
      call self%register_dependency(self%id_xdiss,     'xdiss',     's-1',   &
         'shear rate for PISCES colloidal pumping', required=.false.)
      call self%register_dependency(self%id_zdust,     'zdust',     'g m-3', &
         'dust concentration for PISCES dust scavenging', required=.false.)
      call self%register_dependency(self%id_etot_ndcy, 'etot_ndcy', 'W m-2', &
         'daily-mean PAR for PISCES photolysis', required=.false.)
      call self%register_dependency(self%id_fr_i, standard_variables%ice_area_fraction, required=.false.)

      call self%register_diagnostic_variable(self%id_xscave,        'xscave',        'mol Fe L-1 d-1', &
         'total Fe scavenging loss from dissolved pool')
      call self%register_diagnostic_variable(self%id_xscave_to_sfe, 'xscave_to_sfe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to SFE')
      call self%register_diagnostic_variable(self%id_xscave_to_bfe, 'xscave_to_bfe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to BFE')
      call self%register_diagnostic_variable(self%id_xscave_to_ufe, 'xscave_to_ufe', 'mol Fe L-1 d-1', &
         'Fe scavenging redistributed to UFE')
      call self%register_diagnostic_variable(self%id_fer_extra_loss,      'fer_extra_loss',      'mol Fe L-1 d-1', &
         'irreversible Fe loss (precipitation + coastal scavenging)')
      call self%register_diagnostic_variable(self%id_fer_photolysis_gain, 'fer_photolysis_gain', 'mol Fe L-1 d-1', &
         'photolytic Fe return to dissolved pool')
      call self%register_diagnostic_variable(self%id_dy_sfe_coll, 'dy_sfe_coll', 'mol Fe L-1 d-1', 'colloidal pumping to SFE')
      call self%register_diagnostic_variable(self%id_dy_bfe_coll, 'dy_bfe_coll', 'mol Fe L-1 d-1', 'colloidal pumping to BFE')
      call self%register_diagnostic_variable(self%id_dy_ufe_coll, 'dy_ufe_coll', 'mol Fe L-1 d-1', 'colloidal pumping to UFE')
      call self%register_diagnostic_variable(self%id_fe3,  'fe3',  'mol Fe L-1', 'free Fe3+')
      call self%register_diagnostic_variable(self%id_fel1, 'fel1', 'mol Fe L-1', 'ligand-bound Fe')

      call self%get_parameter(self%rn_pisces_ligand,   'rn_pisces_ligand',   'mol L-1', &
         'PISCES total ligand concentration', default=0.7e-9_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_xlam1,    'rn_pisces_xlam1',    'd-1 umol-1 L', &
         'PISCES organic-particle scavenging rate constant', default=0.005_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_xlamdust, 'rn_pisces_xlamdust', 'd-1 mg-1 L', &
         'PISCES dust scavenging rate constant', default=150.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_kfep,     'rn_pisces_kfep',     'd-1', &
         'PISCES Fe3+ nanoparticle precipitation rate constant', default=0.01_rk, minimum=0.0_rk)
      call self%get_parameter(self%rn_pisces_light,    'rn_pisces_light',    'W m-2', &
         'PISCES photolysis light scale parameter', default=50.0_rk, minimum=0.0_rk)

      call self%get_parameter(self%default_xdiss, 'default_xdiss', 's-1', &
         'fallback shear rate when xdiss dependency is not coupled', default=0.01_rk, minimum=0.0_rk)
      call self%get_parameter(self%default_zdust, 'default_zdust', 'g m-3', &
         'fallback dust concentration when zdust dependency is not coupled', default=0.0_rk, minimum=0.0_rk)
   end subroutine initialize

   subroutine do(self, _ARGUMENTS_DO_)
      class (type_uea_iron_pisces), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_

      real(rk) :: fer, doc, poc, goc, hoc, dsi, cal
      real(rk) :: temp, sal, depth_val, lat_val, par_val
      real(rk) :: xdiss_val, zdust_val, etot_ndcy_val, fr_i_val
      real(rk) :: xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe
      real(rk) :: fer_extra_loss, fer_photolysis_gain
      real(rk) :: dy_sfe_coll, dy_bfe_coll, dy_ufe_coll
      real(rk) :: diag_fe3, diag_fel1, diag_scav, diag_coll, diag_precip
      real(rk) :: tr_local(ntracer)
      real(rk), parameter :: hi_legacy = 0.0_rk  ! preserves planktom.F90:580 behaviour

      _LOOP_BEGIN_
         _GET_(self%id_fer, fer)
         _GET_(self%id_doc, doc)
         _GET_(self%id_poc, poc)
         _GET_(self%id_goc, goc)
         _GET_(self%id_hoc, hoc)
         _GET_(self%id_dsi, dsi)
         _GET_(self%id_cal, cal)
         _GET_(self%id_temp,  temp)
         _GET_(self%id_salt,  sal)
         _GET_(self%id_depth, depth_val)
         _GET_(self%id_par,   par_val)
         _GET_HORIZONTAL_(self%id_lat, lat_val)

         if (_AVAILABLE_(self%id_xdiss)) then
            _GET_(self%id_xdiss, xdiss_val)
         else
            xdiss_val = self%default_xdiss
         end if
         if (_AVAILABLE_(self%id_zdust)) then
            _GET_(self%id_zdust, zdust_val)
         else
            zdust_val = self%default_zdust
         end if
         ! When daily-mean PAR (etot_ndcy) is not explicitly coupled, fall back
         ! to the current instantaneous PAR. This matches the legacy planktom.F90
         ! behaviour (former line ~590) which used `par` as the etot_ndcy_val
         ! fallback. Without this, photolysis is permanently zero.
         if (_AVAILABLE_(self%id_etot_ndcy)) then
            _GET_(self%id_etot_ndcy, etot_ndcy_val)
         else
            etot_ndcy_val = par_val
         end if
         if (_AVAILABLE_HORIZONTAL_(self%id_fr_i)) then
            _GET_SURFACE_(self%id_fr_i, fr_i_val)
         else
            fr_i_val = 0.0_rk
         end if

         tr_local = 0.0_rk
         tr_local(jppoc) = poc
         tr_local(jpgoc) = goc
         tr_local(jphoc) = hoc
         tr_local(jpcal) = cal
         tr_local(jpdsi) = dsi

         call iron_pisces_chemistry(tr_local, fer, doc, hi_legacy, temp, sal, &
            etot_ndcy_val, fr_i_val, lat_val, depth_val, xdiss_val, zdust_val, &
            self%rn_pisces_ligand, self%rn_pisces_xlam1, self%rn_pisces_xlamdust, &
            self%rn_pisces_kfep, self%rn_pisces_light, &
            xscave, xscave_to_sfe, xscave_to_bfe, xscave_to_ufe, &
            fer_extra_loss, fer_photolysis_gain, &
            dy_sfe_coll, dy_bfe_coll, dy_ufe_coll, &
            diag_fe3, diag_fel1, diag_scav, diag_coll, diag_precip)

         _SET_DIAGNOSTIC_(self%id_xscave,        xscave)
         _SET_DIAGNOSTIC_(self%id_xscave_to_sfe, xscave_to_sfe)
         _SET_DIAGNOSTIC_(self%id_xscave_to_bfe, xscave_to_bfe)
         _SET_DIAGNOSTIC_(self%id_xscave_to_ufe, xscave_to_ufe)
         _SET_DIAGNOSTIC_(self%id_fer_extra_loss,      fer_extra_loss)
         _SET_DIAGNOSTIC_(self%id_fer_photolysis_gain, fer_photolysis_gain)
         _SET_DIAGNOSTIC_(self%id_dy_sfe_coll, dy_sfe_coll)
         _SET_DIAGNOSTIC_(self%id_dy_bfe_coll, dy_bfe_coll)
         _SET_DIAGNOSTIC_(self%id_dy_ufe_coll, dy_ufe_coll)
         _SET_DIAGNOSTIC_(self%id_fe3,  diag_fe3)
         _SET_DIAGNOSTIC_(self%id_fel1, diag_fel1)
      _LOOP_END_
   end subroutine do

end module uea_iron_pisces
