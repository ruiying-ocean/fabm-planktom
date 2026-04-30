add_library(fabm_models_uea OBJECT
            planktom_shared.F90
            planktom_turbocline.F90
            planktom_optics.F90
            uea_model_library.F90
            planktom.F90
            planktom_reduced.F90
           )

target_link_libraries(fabm_models_uea PRIVATE fabm_base)
