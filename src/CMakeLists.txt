add_library(fabm_models_uea OBJECT
            shared.F90
            tracer.F90
            phytoplankton.F90
            bgcnul.F90
            zooplankton.F90
            bacteria.F90
            carbonate.F90
            particles.F90
            iron.F90
            iron_planktom.F90
            pom.F90
            sediment.F90
            planktom_turbocline.F90
            daylight.F90
            planktom_optics.F90
            dust.F90
            river.F90
            carbonate_planktom.F90
            carbonate_mocsy.F90
            caco3_dissolution_planktom.F90
            oxygen_planktom.F90
            silica_dissolution_planktom.F90
            sediment_planktom.F90
            bacteria_planktom.F90
            aggregation_planktom.F90
            uea_model_library.F90
           )

target_link_libraries(fabm_models_uea PRIVATE fabm_base)

# mocsy (Orr and Epitalon 2015), a git submodule pinned at v2.4.1. Its sources
# compile into fabm_models_uea itself, because FABM installs that object library
# into an export set that a separate mocsy library could not join.
if(CMAKE_VERSION VERSION_LESS 3.19)
  message(FATAL_ERROR "the mocsy build needs CMake 3.19 or later, found ${CMAKE_VERSION}")
endif()
set(MOCSY_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../extern/mocsy/src)
if(NOT EXISTS ${MOCSY_DIR}/vars.f90)
  message(FATAL_ERROR "mocsy source not found in ${MOCSY_DIR}; run: git submodule update --init")
endif()
find_program(M4_EXECUTABLE m4 REQUIRED)
execute_process(COMMAND ${M4_EXECUTABLE} -DUSE_PRECISION=2 ${MOCSY_DIR}/singledouble.m4
                OUTPUT_FILE ${CMAKE_CURRENT_BINARY_DIR}/singledouble.f90
                COMMAND_ERROR_IS_FATAL ANY)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${MOCSY_DIR}/singledouble.m4)
# vars.f90 compiles from a patched copy that skips the unused Revelle factor and
# its two extra pH solves per call (see the patch header).
find_program(PATCH_EXECUTABLE patch REQUIRED)
set(MOCSY_VARS_PATCH ${CMAKE_CURRENT_SOURCE_DIR}/../extern/patches/mocsy-vars-skip-revelle.patch)
set(MOCSY_VARS_TMP ${CMAKE_CURRENT_BINARY_DIR}/mocsy_vars_patched.tmp)
file(REMOVE ${MOCSY_VARS_TMP})
configure_file(${MOCSY_DIR}/vars.f90 ${MOCSY_VARS_TMP} COPYONLY)
execute_process(COMMAND ${PATCH_EXECUTABLE} -s -t -i ${MOCSY_VARS_PATCH} ${MOCSY_VARS_TMP}
                RESULT_VARIABLE MOCSY_PATCH_RESULT)
if(NOT MOCSY_PATCH_RESULT EQUAL 0)
  message(FATAL_ERROR "${MOCSY_VARS_PATCH} does not apply to ${MOCSY_DIR}/vars.f90")
endif()
# rewritten only when the patched text changes, so a reconfigure does not force a rebuild
configure_file(${MOCSY_VARS_TMP} ${CMAKE_CURRENT_BINARY_DIR}/vars.f90 COPYONLY)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${MOCSY_VARS_PATCH})
set(MOCSY_SOURCES
    ${CMAKE_CURRENT_BINARY_DIR}/singledouble.f90
    ${MOCSY_DIR}/GSW/gsw_mod_kinds.f90
    ${MOCSY_DIR}/GSW/gsw_mod_teos10_constants.f90
    ${MOCSY_DIR}/GSW/gsw_mod_toolbox.f90
    ${MOCSY_DIR}/GSW/gsw_mod_error_functions.f90
    ${MOCSY_DIR}/GSW/gsw_mod_baltic_data.f90
    ${MOCSY_DIR}/GSW/gsw_mod_saar_data.f90
    ${MOCSY_DIR}/GSW/gsw_mod_specvol_coefficients.f90
    ${MOCSY_DIR}/GSW/gsw_t_from_ct.f90
    ${MOCSY_DIR}/GSW/gsw_ct_from_t.f90
    ${MOCSY_DIR}/GSW/gsw_ct_from_pt.f90
    ${MOCSY_DIR}/GSW/gsw_pt_from_ct.f90
    ${MOCSY_DIR}/GSW/gsw_pt_from_t.f90
    ${MOCSY_DIR}/GSW/gsw_pt0_from_t.f90
    ${MOCSY_DIR}/GSW/gsw_gibbs_pt0_pt0.f90
    ${MOCSY_DIR}/GSW/gsw_entropy_part.f90
    ${MOCSY_DIR}/GSW/gsw_entropy_part_zerop.f90
    ${MOCSY_DIR}/GSW/gsw_gibbs.f90
    ${MOCSY_DIR}/GSW/gsw_sp_from_sa.f90
    ${MOCSY_DIR}/GSW/gsw_sa_from_sp.f90
    ${MOCSY_DIR}/GSW/gsw_saar.f90
    ${MOCSY_DIR}/GSW/gsw_sp_from_sa_baltic.f90
    ${MOCSY_DIR}/GSW/gsw_sa_from_sp_baltic.f90
    ${MOCSY_DIR}/GSW/gsw_util_xinterp1.f90
    ${MOCSY_DIR}/GSW/gsw_util_indx.f90
    ${MOCSY_DIR}/GSW/gsw_add_barrier.f90
    ${MOCSY_DIR}/GSW/gsw_add_mean.f90
    ${MOCSY_DIR}/GSW/gsw_rho.f90
    ${MOCSY_DIR}/GSW/gsw_specvol.f90
    ${MOCSY_DIR}/DNAD.f90
    ${MOCSY_DIR}/eos.f90
    ${MOCSY_DIR}/sw_adtg.f90
    ${MOCSY_DIR}/sw_ptmp.f90
    ${MOCSY_DIR}/sw_temp.f90
    ${MOCSY_DIR}/tpot.f90
    ${MOCSY_DIR}/tis.f90
    ${MOCSY_DIR}/p80.f90
    ${MOCSY_DIR}/phsolvers.f90
    ${MOCSY_DIR}/rho.f90
    ${MOCSY_DIR}/rhoinsitu.f90
    ${MOCSY_DIR}/depth2press.f90
    ${MOCSY_DIR}/constants.f90
    ${MOCSY_DIR}/varsolver.f90
    ${CMAKE_CURRENT_BINARY_DIR}/vars.f90
    ${MOCSY_DIR}/derivauto.f90
    ${MOCSY_DIR}/derivnum.f90
    ${MOCSY_DIR}/errors.f90
    ${MOCSY_DIR}/buffesm.f90
    ${MOCSY_DIR}/p2fCO2.f90
    ${MOCSY_DIR}/f2pCO2.f90
    ${MOCSY_DIR}/gasx.f90
   )
target_sources(fabm_models_uea PRIVATE ${MOCSY_SOURCES})
set_source_files_properties(${MOCSY_SOURCES} PROPERTIES
                            Fortran_PREPROCESS ON
                            COMPILE_DEFINITIONS USE_PRECISION=2
                            INCLUDE_DIRECTORIES ${MOCSY_DIR})
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  # mocsy needs legacy mode (SAVE in PURE procedures); its warnings are upstream's
  set_source_files_properties(${MOCSY_SOURCES} PROPERTIES COMPILE_OPTIONS "-std=legacy;-w")
endif()
