add_library(fabm_models_uea OBJECT
            shared.F90
            tracer.F90
            phytoplankton.F90
            zooplankton.F90
            bacteria.F90
            carbonate.F90
            growth.F90
            grazing.F90
            particles.F90
            iron.F90
            pisces_iron.F90
            iron_planktom.F90
            iron_pisces.F90
            pom.F90
            sediment.F90
            planktom_turbocline.F90
            planktom_optics.F90
            dust.F90
            river.F90
            carbonate_planktom.F90
            caco3_dissolution_planktom.F90
            oxygen_planktom.F90
            sediment_planktom.F90
            bacteria_planktom.F90
            aggregation_planktom.F90
            uea_model_library.F90
            planktom.F90
           )

target_link_libraries(fabm_models_uea PRIVATE fabm_base)
