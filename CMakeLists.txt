cmake_minimum_required(VERSION 3.22)
project(pcsaft_electrolytes LANGUAGES C CXX Fortran)

# Build the thermodynamic core once and use it for every diagnostic.
# Default to the versioned NLopt source; the system library is an explicit comparison mode.
option(PCSAFT_USE_SYSTEM_NLOPT "Use installed NLopt for controlled comparisons" OFF)
add_library(pcsaft_nlopt INTERFACE)
if(PCSAFT_USE_SYSTEM_NLOPT)
    find_path(NLOPT_INCLUDE_DIR NAMES nlopt.hpp REQUIRED)
    find_library(NLOPT_LIBRARY NAMES nlopt REQUIRED)
    target_include_directories(pcsaft_nlopt SYSTEM INTERFACE "${NLOPT_INCLUDE_DIR}")
    target_link_libraries(pcsaft_nlopt INTERFACE "${NLOPT_LIBRARY}")
else()
    # Keep the LGPL library replaceable and disable unused language bindings.
    set(BUILD_SHARED_LIBS ON CACHE BOOL "Build shared NLopt" FORCE)
    set(NLOPT_CXX ON CACHE BOOL "" FORCE)
    foreach(option IN ITEMS NLOPT_FORTRAN NLOPT_PYTHON NLOPT_OCTAVE NLOPT_MATLAB NLOPT_GUILE NLOPT_SWIG NLOPT_TESTS)
        set(${option} OFF CACHE BOOL "" FORCE)
    endforeach()
    add_subdirectory(third_party/nlopt EXCLUDE_FROM_ALL)
    target_link_libraries(pcsaft_nlopt INTERFACE nlopt)
    add_dependencies(pcsaft_nlopt generate-cpp)
endif()
find_package(Threads REQUIRED)
add_library(pcsaft STATIC
    PCSAFT/density.cpp
    PCSAFT/density_parameter_derivatives.cpp
    PCSAFT/fugacity_parameter_derivatives.cpp
    PCSAFT/math_algorithms.cpp
    PCSAFT/parameter_gradients.cpp
    PCSAFT/pcsaft_association.cpp
    PCSAFT/pressure_parameter_derivatives.cpp
    PCSAFT/thermo_properties.cpp
    databases/pcsaft/reading.cpp
)
target_compile_features(pcsaft PUBLIC cxx_std_20)
target_link_libraries(pcsaft PUBLIC pcsaft_nlopt Threads::Threads)

# Keep compiler warnings enabled for the library and its callers.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(pcsaft PUBLIC -Wall -Wextra -Wpedantic)
endif()

# Preserve the separately licensed DIRECT C implementation as an independent library.
add_library(direct STATIC
    Utilities/direct/src/DIRect.c
    Utilities/direct/src/DIRserial.c
    Utilities/direct/src/DIRsubrout.c
    Utilities/direct/src/direct_wrap.c
)
target_compile_features(direct PUBLIC c_std_99)
target_include_directories(direct PUBLIC "${PROJECT_SOURCE_DIR}/Utilities/direct/src")
if(NOT MSVC)
    target_link_libraries(direct PUBLIC m)
endif()
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(direct PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Build quadrature with the in-tree eigensolver and keep ODRPACK separate.
add_library(quadrature STATIC
    Utilities/ortho_poly_routines/autoquad.c
    Utilities/ortho_poly_routines/quad.c
    Utilities/ortho_poly_routines/Gauss-Christoffel.c
    Utilities/ortho_poly_routines/KDFs.c
    Utilities/ortho_poly_routines/golub_welsch.cpp
)
target_compile_features(quadrature PUBLIC c_std_99 PRIVATE cxx_std_11)
# Check the updated C and C++ quadrature units with the project warning flags.
set_source_files_properties(
    Utilities/ortho_poly_routines/Gauss-Christoffel.c
    Utilities/ortho_poly_routines/golub_welsch.cpp
    PROPERTIES COMPILE_OPTIONS
    "$<$<OR:$<COMPILE_LANG_AND_ID:C,GNU,Clang>,$<COMPILE_LANG_AND_ID:CXX,GNU,Clang>>:-Wall;-Wextra;-Wpedantic>"
)
target_include_directories(quadrature PUBLIC "${PROJECT_SOURCE_DIR}/Utilities/ortho_poly_routines")
add_library(odrpack STATIC
    Utilities/odrpack/d_lpkbls.f
    Utilities/odrpack/d_mprec.f
    Utilities/odrpack/d_odr.f
    Utilities/odrpack/odrfit.f
    Utilities/odrpack/odrpack.cpp
    Utilities/odrpack/odrpack_user_jacobian.cpp
)
target_link_libraries(odrpack PUBLIC pcsaft)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(odrpack PRIVATE $<$<COMPILE_LANGUAGE:Fortran>:-std=legacy>)
endif()
if(NOT MSVC)
    target_link_libraries(quadrature PUBLIC m)
endif()

# Compile the original equilibrium, reaction and standard-property implementation.
add_library(equilibrium STATIC
    Utilities/equilibrium/equilibrium.cpp
    Utilities/equilibrium/gibbs_polish.cpp
    Utilities/equilibrium/reactive_gibbs_polish.cpp
    Utilities/equilibrium/bubble_parameter_derivatives.cpp
    Utilities/equilibrium/flash_parameter_derivatives.cpp
    Utilities/equilibrium/reaction.cpp
    Utilities/standardProperties/standardProp.cpp
)
target_link_libraries(equilibrium PUBLIC pcsaft direct quadrature odrpack)

# Compile the remaining original utilities without changing their equations.
add_library(cce STATIC
    Utilities/cce/cce.cpp
    Utilities/cce/relative_volume_parameter_derivatives.cpp
)
target_link_libraries(cce PUBLIC equilibrium)

add_library(saturation STATIC Utilities/saturation/saturation.cpp)
target_link_libraries(saturation PUBLIC pcsaft direct odrpack)

add_library(statistical_analysis STATIC Utilities/statistical_analysis/statistical_analysis.cpp)
target_link_libraries(statistical_analysis PUBLIC pcsaft)

# Register the diagnostics with their original database lookup directories.
include(CTest)
if(BUILD_TESTING)
    find_package(Python3 3.9 REQUIRED COMPONENTS Interpreter)
    # Run legacy tests in fresh runtime trees rather than writing into source directories.
    set(staged_test "${PROJECT_SOURCE_DIR}/tools/run_staged_test.py")

    # Check quadrature against the analytic integral of x squared.
    add_executable(quadrature_smoke tests/quadrature_smoke.c)
    target_link_libraries(quadrature_smoke PRIVATE quadrature)
    add_test(NAME quadrature_smoke COMMAND quadrature_smoke)
    set_tests_properties(quadrature_smoke PROPERTIES TIMEOUT 120 LABELS "engineering;smoke")

    # Validate Gaussian rules and the C moment-inversion entry point.
    add_executable(golub_welsch_smoke tests/golub_welsch_smoke.c)
    target_link_libraries(golub_welsch_smoke PRIVATE quadrature)
    target_compile_options(golub_welsch_smoke PRIVATE
        "$<$<C_COMPILER_ID:GNU,Clang>:-Wall;-Wextra;-Wpedantic>")
    add_test(NAME golub_welsch_smoke COMMAND golub_welsch_smoke)
    set_tests_properties(golub_welsch_smoke PROPERTIES TIMEOUT 10 LABELS "engineering;smoke")

    # Check the imported optimizer on a known convex objective.
    add_executable(direct_smoke tests/direct_smoke.c)
    target_link_libraries(direct_smoke PRIVATE direct)
    add_test(NAME direct_smoke COMMAND direct_smoke)
    set_tests_properties(direct_smoke PROPERTIES TIMEOUT 120 LABELS "engineering;smoke")

    # Exercise the local C++/Fortran ODRPACK bridge with exact analytic Jacobians.
    add_executable(odrpack_smoke tests/odrpack_smoke.cpp)
    target_link_libraries(odrpack_smoke PRIVATE odrpack)
    add_test(NAME odrpack_smoke COMMAND odrpack_smoke)
    set_tests_properties(odrpack_smoke PROPERTIES
        TIMEOUT 120 LABELS "engineering;smoke"
        ENVIRONMENT "PAPER_ODR_JACOBIAN_MODE=analytic;PAPER_ODR_JOB=00000;PAPER_ODR_MAXIT=100;PAPER_ODR_DEBUG=0")

    # Run the original reactive water-CO2 case against its saved PC regression.
    add_executable(water_co2 "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2/main.cpp")
    target_link_libraries(water_co2 PRIVATE equilibrium)
    add_test(NAME water_co2 COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2/main.cpp" --
        "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_water_co2.py" "$<TARGET_FILE:water_co2>")
    set_tests_properties(water_co2 PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        TIMEOUT 3600 LABELS regression)

    # Reuse the reactive-equilibrium comparator for the published salt cases.
    foreach(salt IN ITEMS NaCl KCl)
        set(case_name "water_co2_${salt}")
        set(case_dir "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/${case_name}")
        add_executable(${case_name} "${case_dir}/main.cpp")
        target_link_libraries(${case_name} PRIVATE equilibrium)
        add_test(NAME ${case_name} COMMAND "${Python3_EXECUTABLE}"
            "${staged_test}" "${case_dir}/main.cpp" --
            "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_water_co2.py" --case "${case_name}" "$<TARGET_FILE:${case_name}>")
        set_tests_properties(${case_name} PROPERTIES
            WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
            TIMEOUT 1800 LABELS regression)
    endforeach()

    # Compare the full published bicarbonate series using the original analytical solver.
    add_executable(water_co2_NaHCO3 "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/main.cpp")
    target_link_libraries(water_co2_NaHCO3 PRIVATE equilibrium)
    add_test(NAME water_co2_NaHCO3 COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/main.cpp" --
        "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_water_co2.py" --case water_co2_NaHCO3 "$<TARGET_FILE:water_co2_NaHCO3>")
    set_tests_properties(water_co2_NaHCO3 PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        TIMEOUT 1800 LABELS investigation
        ENVIRONMENT "CASE_START=0;CASE_COUNT=29;USE_NUMERICAL_JACOBIAN=0;COMPARE_JACOBIANS=0;ENABLE_THERMO_DEBUG=0;MAX_OUTER_ITER=100;MAX_INNER_ITER=100;Z_CO2_OVERALL=0.1")


    # Deferred cases imported on 2026-12-05: the toluene/acetic-acid ternary and the bicarbonate series
    # that embeds its experimental measurements. Tests are registered below.
    add_executable(water_toluene_acetic_acid "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_toluene_acetic_acid/main.cpp")
    target_link_libraries(water_toluene_acetic_acid PRIVATE equilibrium)
    add_executable(water_co2_NaHCO3_expe_data "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_expe_data/main.cpp")
    target_link_libraries(water_co2_NaHCO3_expe_data PRIVATE equilibrium)

    add_test(NAME water_co2_NaHCO3_expe_data COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_expe_data/main.cpp" --
        "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_water_co2.py" --case water_co2_NaHCO3_expe_data "$<TARGET_FILE:water_co2_NaHCO3_expe_data>")
    set_tests_properties(water_co2_NaHCO3_expe_data PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        TIMEOUT 3600 LABELS investigation
        ENVIRONMENT "CASE_START=0;CASE_COUNT=84;USE_NUMERICAL_JACOBIAN=0;COMPARE_JACOBIANS=0;ENABLE_THERMO_DEBUG=0;MAX_OUTER_ITER=100;MAX_INNER_ITER=100;Z_CO2_OVERALL=0.1")

    add_test(NAME water_toluene_acetic_acid COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_toluene_acetic_acid/main.cpp" --
        "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_toluene.py" "$<TARGET_FILE:water_toluene_acetic_acid>")
    set_tests_properties(water_toluene_acetic_acid PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 3600 LABELS investigation)

    # Open CO2 reservoir: structural investigation, not a closed-system regression.
    add_executable(water_co2_NaHCO3_reservoir "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/mainCo2reservoir.cpp")
    target_link_libraries(water_co2_NaHCO3_reservoir PRIVATE equilibrium)
    add_test(NAME water_co2_NaHCO3_reservoir COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_co2_reservoir.py" "$<TARGET_FILE:water_co2_NaHCO3_reservoir>")
    set_tests_properties(water_co2_NaHCO3_reservoir PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 3600 LABELS investigation)

    # Compare the Gibbs-minimization variant against its own saved reference.
    add_executable(water_co2_minG "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_minG/main.cpp")
    target_link_libraries(water_co2_minG PRIVATE equilibrium)
    add_test(NAME water_co2_minG COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_minG/main.cpp" --
        "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_water_co2.py" --case water_co2_minG "$<TARGET_FILE:water_co2_minG>")
    set_tests_properties(water_co2_minG PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        TIMEOUT 1800 LABELS investigation)

    # Compare the reactive Gibbs Jacobian with centered differences on four carbonate states.
    add_test(NAME reactive_gibbs_polish_jacobian COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_minG/main.cpp" --
        "$<TARGET_FILE:water_co2_minG>" --check-polish-jacobian)
    set_tests_properties(reactive_gibbs_polish_jacobian PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 300 LABELS investigation)

    # Check quiet density failures in an isolated directory before density.log has been opened.
    add_executable(reactive_gibbs_polish_allocations tests/reactive_gibbs_polish_allocations.cpp)
    target_link_libraries(reactive_gibbs_polish_allocations PRIVATE equilibrium)
    add_test(NAME reactive_gibbs_polish_allocations COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_minG/main.cpp" --
        "$<TARGET_FILE:reactive_gibbs_polish_allocations>")
    set_tests_properties(reactive_gibbs_polish_allocations PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 30 LABELS investigation)

    # Preserve the salted Gibbs variant and its own strict local reference.
    add_executable(water_co2_NaHCO3_minG "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_minG/main.cpp")
    target_link_libraries(water_co2_NaHCO3_minG PRIVATE equilibrium)
    add_test(NAME water_co2_NaHCO3_minG COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_minG/main.cpp" --
        "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_water_co2.py" --case water_co2_NaHCO3_minG "$<TARGET_FILE:water_co2_NaHCO3_minG>")
    set_tests_properties(water_co2_NaHCO3_minG PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        TIMEOUT 3600 LABELS investigation
        ENVIRONMENT "CASE_START=0;CASE_COUNT=29;ENABLE_THERMO_DEBUG=0;Z_CO2_OVERALL=0.1")

    # Exercise both the zero-sodium and positive-sodium analytic coordinate maps.
    add_test(NAME water_co2_NaHCO3_minG_polish_jacobian COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3_minG/main.cpp" --
        "$<TARGET_FILE:water_co2_NaHCO3_minG>")
    set_tests_properties(water_co2_NaHCO3_minG_polish_jacobian PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        TIMEOUT 300 LABELS investigation
        ENVIRONMENT "CASE_START=0;CASE_COUNT=2;CHECK_POLISH_JACOBIAN=1;ENABLE_THERMO_DEBUG=0;Z_CO2_OVERALL=0.1")

    # Register all published salted Pabsch flash cases with isolated runtime trees.
    function(add_pabsch_case name directory)
        add_executable(${name} "examples/pcsaft/cpp/electrolytes_pabsch_et_al/${directory}/main.cpp")
        target_link_libraries(${name} PRIVATE equilibrium)
        add_test(NAME ${name} COMMAND "${Python3_EXECUTABLE}"
            "${PROJECT_SOURCE_DIR}/tests/check_pabsch_nacl.py" --case "${name}" "$<TARGET_FILE:${name}>")
        set_tests_properties(${name} PROPERTIES
            WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
            TIMEOUT 1800 LABELS investigation)
    endfunction()
    add_pabsch_case(pabsch_water_co2_na_cl "water_co2_na+_cl-")
    add_pabsch_case(pabsch_water_co2_k_cl "water_co2_k+_cl-")
    add_pabsch_case(pabsch_water_co2_mg_cl2 "water_co2_mg+2_cl-")
    add_pabsch_case(pabsch_water_co2_ca_cl2 "water_co2_ca+2_cl-")
    add_pabsch_case(pabsch_water_co2_na_no3 "water_co2_na+_no3-")
    add_pabsch_case(pabsch_water_co2_k_no3 "water_co2_k+_no3-")
    add_pabsch_case(pabsch_water_co2_mg_no3 "water_co2_mg+2_no3-")
    add_pabsch_case(pabsch_water_co2_na_hco3 "water_co2_na+_HCO3-")

    # The original pressure sweep reports its table on stdout, not output.dat.
    add_executable(pabsch_co2_solubility "examples/pcsaft/cpp/electrolytes_pabsch_et_al/CO2 solubility in function of molality/main.cpp")
    target_link_libraries(pabsch_co2_solubility PRIVATE equilibrium)
    add_test(NAME pabsch_co2_solubility COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_pabsch_solubility.py" "$<TARGET_FILE:pabsch_co2_solubility>")
    set_tests_properties(pabsch_co2_solubility PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 1800 LABELS investigation)

    # The binary flash has a partial historical worksheet, not a full regression.
    add_executable(pabsch_water_co2 "examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2/main.cpp")
    target_link_libraries(pabsch_water_co2 PRIVATE equilibrium)
    add_test(NAME pabsch_water_co2 COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_pabsch_binary.py" "$<TARGET_FILE:pabsch_water_co2>")
    set_tests_properties(pabsch_water_co2 PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 1800 LABELS investigation)

    # Generate the Gibbs feed with the actual KNO3 producer in a disposable tree.
    add_executable(gibbs_k_no3 "examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/6-KNO3_CO2_H2O_minimization/main.cpp")
    target_link_libraries(gibbs_k_no3 PRIVATE equilibrium)
    add_test(NAME gibbs_k_no3_integrated COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_gibbs_kno3.py"
        "$<TARGET_FILE:pabsch_water_co2_k_no3>" "$<TARGET_FILE:gibbs_k_no3>")
    set_tests_properties(gibbs_k_no3_integrated PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 3600 LABELS investigation)

    # Run the actual flash producer before each Gibbs consumer.
    function(add_gibbs_case salt directory timeout)
        set(name "gibbs_${salt}")
        add_executable(${name} "examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/${directory}/main.cpp")
        target_link_libraries(${name} PRIVATE equilibrium)
        add_test(NAME ${name}_integrated COMMAND "${Python3_EXECUTABLE}"
            "${PROJECT_SOURCE_DIR}/tests/check_gibbs_kno3.py" --case "${salt}"
            "$<TARGET_FILE:pabsch_water_co2_${salt}>" "$<TARGET_FILE:${name}>")
        set_tests_properties(${name}_integrated PROPERTIES
            WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT ${timeout} LABELS investigation)
    endfunction()
    add_gibbs_case(na_cl "1-NaCl_CO2_H2O_minimization" 4000)
    add_gibbs_case(k_cl "2-KCl_CO2_H2O_minimization" 3700)
    add_gibbs_case(mg_cl2 "3-MgCl2_CO2_H2O_minimization" 3500)
    add_gibbs_case(ca_cl2 "4-CaCl2_CO2_H2O_minimization" 3500)
    add_gibbs_case(na_no3 "5-NaNO3_CO2_H2O_minimization" 3500)
    add_gibbs_case(mg_no3 "7-Mg(NO3)2_CO2_H2O_minimization" 3500)
    add_gibbs_case(na_hco3 "8-NaHNO3_CO2_H2O_minimization" 6200)

    # Compare the MgCl2 Gibbs Jacobian with centered finite differences in two-phase states.
    add_test(NAME gibbs_polish_jacobian COMMAND gibbs_mg_cl2 --check-polish-jacobian
        "${PROJECT_SOURCE_DIR}/databases/pcsaft/pabsch_et_al.yml")
    set_tests_properties(gibbs_polish_jacobian PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 60 LABELS investigation)

    # Diagnostics without historical numeric baselines; structural checks only.
    add_executable(gibbs_total_derivatives "examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/test_derivatives_of_Gtotal/main.cpp")
    target_link_libraries(gibbs_total_derivatives PRIVATE equilibrium)
    add_test(NAME gibbs_total_derivatives COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_gibbs_derivatives.py" --case gibbs_total_derivatives "$<TARGET_FILE:gibbs_total_derivatives>")
    set_tests_properties(gibbs_total_derivatives PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 300 LABELS investigation)

    add_executable(chemical_potential_derivatives "examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/teste_derivatives_of_chemical_potencial/main.cpp")
    target_link_libraries(chemical_potential_derivatives PRIVATE equilibrium)
    add_test(NAME chemical_potential_derivatives COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_gibbs_derivatives.py" --case chemical_potential_derivatives "$<TARGET_FILE:chemical_potential_derivatives>")
    set_tests_properties(chemical_potential_derivatives PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 300 LABELS investigation)


    # Legacy CCE and reaction-constant diagnostics; no historical tolerance was saved.
    add_executable(cce_methanol_isobutane "examples/pcsaft/cpp/Implementation_tests/CCE/cce.cpp")
    target_link_libraries(cce_methanol_isobutane PRIVATE cce)
    add_test(NAME cce_methanol_isobutane COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_cce_logk.py" --case cce "$<TARGET_FILE:cce_methanol_isobutane>")
    set_tests_properties(cce_methanol_isobutane PROPERTIES WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 300 LABELS investigation)

    add_executable(chemical_potential_from_logk "examples/pcsaft/cpp/Chemical_potencial_from_logK/main.cpp")
    target_link_libraries(chemical_potential_from_logk PRIVATE equilibrium)
    add_test(NAME chemical_potential_from_logk COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tests/check_cce_logk.py" --case logk "$<TARGET_FILE:chemical_potential_from_logk>")
    set_tests_properties(chemical_potential_from_logk PROPERTIES WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 300 LABELS investigation)


    # Build both standard-property examples; skip their tests if external data is unavailable.
    add_executable(gibbs_standard_tp "examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/CO2_H2O_G_standard_at_T_and_P/main.cpp")
    target_link_libraries(gibbs_standard_tp PRIVATE equilibrium)
    add_executable(gibbs_binary "examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/CO2_H2O_minimization/main.cpp")
    target_link_libraries(gibbs_binary PRIVATE equilibrium)
    foreach(case IN ITEMS standard binary)
        if(case STREQUAL "standard")
            set(target gibbs_standard_tp)
        else()
            set(target gibbs_binary)
        endif()
        add_test(NAME ${target}_bundled COMMAND "${Python3_EXECUTABLE}"
            "${PROJECT_SOURCE_DIR}/tests/check_external_standard_props.py"
            --case "${case}" "$<TARGET_FILE:${target}>")
        set_tests_properties(${target}_bundled PROPERTIES
            SKIP_RETURN_CODE 77 WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 3600 LABELS investigation)
    endforeach()

    # Replay each consumer independently using the exact bundled historical feed.
    function(add_historical_replay salt timeout)
        add_test(NAME gibbs_${salt}_historical COMMAND "${Python3_EXECUTABLE}"
            "${PROJECT_SOURCE_DIR}/tests/replay_gibbs_historical.py"
            --case "${salt}" "$<TARGET_FILE:gibbs_${salt}>")
        set_tests_properties(gibbs_${salt}_historical PROPERTIES
            WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT ${timeout} LABELS investigation)
    endfunction()
    add_historical_replay(k_no3 1800)
    add_historical_replay(na_cl 2300)
    add_historical_replay(k_cl 2000)
    add_historical_replay(mg_cl2 1800)
    add_historical_replay(ca_cl2 1800)
    add_historical_replay(na_no3 1800)
    add_historical_replay(mg_no3 1800)
    add_historical_replay(na_hco3 4500)

    function(add_diagnostic name source)
        if(name STREQUAL "born_term")
            # Match the original Born Makefile and its regression reference.
            add_executable(${name} "${source}"
                databases/pcsaft/reading.cpp
                PCSAFT/math_algorithms.cpp
                PCSAFT/density.cpp
                PCSAFT/thermo_properties.cpp
                PCSAFT/pcsaft_association.cpp
            )
            set_target_properties(${name} PROPERTIES
                CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF
            )
            target_link_libraries(${name} PRIVATE pcsaft_nlopt m)
            target_compile_options(${name} PRIVATE -O2 -UNDEBUG -Wall -Wextra -Wpedantic)
        else()
            add_executable(${name} "${source}")
            target_link_libraries(${name} PRIVATE pcsaft)
        endif()
        get_filename_component(case_dir "${source}" DIRECTORY)
        add_test(NAME ${name}
            COMMAND "${Python3_EXECUTABLE}" "${staged_test}" "${source}" --
                    "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_diagnostic.py"
                    "${name}" "$<TARGET_FILE:${name}>"
        )
        set_tests_properties(${name} PROPERTIES
            WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
            TIMEOUT 120
        )
    endfunction()

    add_diagnostic(kij_temperature "examples/pcsaft/cpp/teste_kij_as_func_of_T/water_co2_na+_cl-/main.cpp")
    add_diagnostic(electrolyte_derivatives "examples/pcsaft/cpp/testes_derivadas_termo_eletrolitico/water_co2_na+_cl-/main.cpp")
    add_diagnostic(born_term "examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp")

    # A test belongs to exactly one CI category; known discrepancies remain strict.
    set_tests_properties(kij_temperature electrolyte_derivatives PROPERTIES LABELS regression)
    set_tests_properties(born_term PROPERTIES LABELS investigation)

    # The original sigma case only initializes inputs; keep it a smoke test, not a regression.
    add_executable(sigma_temperature "examples/pcsaft/cpp/teste_sigma_as_T_func/main.cpp")
    target_link_libraries(sigma_temperature PRIVATE pcsaft)
    add_test(NAME sigma_temperature_smoke COMMAND "${Python3_EXECUTABLE}"
        "${staged_test}" "examples/pcsaft/cpp/teste_sigma_as_T_func/main.cpp" --
        "$<TARGET_FILE:sigma_temperature>")
    set_tests_properties(sigma_temperature_smoke PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}"
        TIMEOUT 120 LABELS "engineering;smoke"
    )

    # Generate the complete runtime inventory from the actual CMake executable targets.
    get_property(example_targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
    set(example_runtime_manifest "")
    foreach(target IN LISTS example_targets)
        get_target_property(target_type ${target} TYPE)
        if(target_type STREQUAL "EXECUTABLE")
            get_target_property(target_sources ${target} SOURCES)
            list(GET target_sources 0 first_source)
            if(first_source MATCHES "^examples/")
                string(APPEND example_runtime_manifest "${target}\t${first_source}\t$<TARGET_FILE:${target}>\n")
            endif()
        endif()
    endforeach()
    file(GENERATE OUTPUT "${PROJECT_BINARY_DIR}/example-runtime-$<CONFIG>.tsv"
        CONTENT "${example_runtime_manifest}")
    set(nlopt_check_option "")
    if(PCSAFT_USE_SYSTEM_NLOPT)
        set(nlopt_check_option --system-nlopt)
    endif()
    add_test(NAME bundled_example_inputs COMMAND "${Python3_EXECUTABLE}"
        "${PROJECT_SOURCE_DIR}/tools/run_example.py" --build "${PROJECT_BINARY_DIR}"
        --config "$<CONFIG>" --check ${nlopt_check_option})
    set_tests_properties(bundled_example_inputs PROPERTIES
        WORKING_DIRECTORY "${PROJECT_BINARY_DIR}" TIMEOUT 120 LABELS "engineering;smoke")
endif()
