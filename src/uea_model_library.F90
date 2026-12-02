module uea_model_library

   use fabm_types, only: type_base_model_factory, type_base_model

   use uea_planktom_dust
   use uea_planktom_optics
   use uea_planktom_river
   use uea_planktom_turbocline
   use uea_daylight
   use uea_pom
   use uea_iron_planktom
   use uea_carbonate_planktom
   use uea_carbonate_mocsy
   use uea_caco3_dissolution_planktom
   use uea_oxygen_planktom
   use uea_silica_dissolution_planktom
   use uea_sediment_planktom
   use uea_bacteria_planktom
   use uea_aggregation_planktom
   use uea_tracer
   use uea_phytoplankton
   use uea_bgcnul
   use uea_zooplankton

   implicit none

   private

   type, extends(type_base_model_factory) :: type_factory
   contains
      procedure :: create
   end type

   type (type_factory), save, target, public :: uea_model_factory

contains

   subroutine create(self, name, model)
      class (type_factory), intent(in) :: self
      character(*),         intent(in) :: name
      class (type_base_model), pointer :: model

      select case (name)
         case ('planktom_dust', 'dust'); allocate(type_uea_planktom_dust::model)
         case ('planktom_optics', 'optics'); allocate(type_uea_planktom_optics::model)
         case ('planktom_river', 'river'); allocate(type_uea_planktom_river::model)
         case ('planktom_turbocline', 'turbocline'); allocate(type_uea_planktom_turbocline::model)
         case ('daylight'); allocate(type_uea_daylight::model)
         case ('pom'); allocate(type_uea_pom::model)
         case ('iron_planktom'); allocate(type_uea_iron_planktom::model)
         case ('carbonate_planktom');        allocate(type_uea_carbonate_planktom::model)
         case ('carbonate_mocsy');           allocate(type_uea_carbonate_mocsy::model)
         case ('caco3_dissolution_planktom'); allocate(type_uea_caco3_dissolution_planktom::model)
         case ('oxygen_planktom');            allocate(type_uea_oxygen_planktom::model)
         case ('silica_dissolution_planktom'); allocate(type_uea_silica_dissolution_planktom::model)
         case ('sediment_planktom');          allocate(type_uea_sediment_planktom::model)
         case ('bacteria_planktom');          allocate(type_uea_bacteria_planktom::model)
         case ('aggregation_planktom');       allocate(type_uea_aggregation_planktom::model)
         case ('tracer');                     allocate(type_uea_tracer::model)
         case ('phytoplankton');              allocate(type_uea_phytoplankton::model)
         case ('bgcnul');                     allocate(type_uea_bgcnul::model)
         case ('zooplankton');                allocate(type_uea_zooplankton::model)
         case default
            call self%type_base_model_factory%create(name, model)
      end select
   end subroutine create

end module uea_model_library
