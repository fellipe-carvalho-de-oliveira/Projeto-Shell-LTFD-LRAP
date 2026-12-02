cmake_minimum_required(VERSION 3.22)
project(pcsaft_electrolytes LANGUAGES C CXX)

# Build the thermodynamic core once and use it for every diagnostic.
find_path(NLOPT_INCLUDE_DIR NAMES nlopt.hpp REQUIRED)
find_library(NLOPT_LIBRARY NAMES nlopt REQUIRED)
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
target_include_directories(pcsaft SYSTEM PUBLIC "${NLOPT_INCLUDE_DIR}")
target_link_libraries(pcsaft PUBLIC "${NLOPT_LIBRARY}" Threads::Threads)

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

# Register the diagnostics with their original database lookup directories.
include(CTest)
if(BUILD_TESTING)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)

    # Check the imported optimizer on a known convex objective.
    add_executable(direct_smoke tests/direct_smoke.c)
    target_link_libraries(direct_smoke PRIVATE direct)
    add_test(NAME direct_smoke COMMAND direct_smoke)
    set_tests_properties(direct_smoke PROPERTIES TIMEOUT 120 LABELS smoke)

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
            target_include_directories(${name} SYSTEM PRIVATE "${NLOPT_INCLUDE_DIR}")
            target_link_libraries(${name} PRIVATE m)
            target_compile_options(${name} PRIVATE -O2 -UNDEBUG -Wall -Wextra -Wpedantic)
        else()
            add_executable(${name} "${source}")
            target_link_libraries(${name} PRIVATE pcsaft)
        endif()
        get_filename_component(case_dir "${source}" DIRECTORY)
        add_test(NAME ${name}
            COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/check_diagnostic.py"
                    "${name}" "$<TARGET_FILE:${name}>"
        )
        set_tests_properties(${name} PROPERTIES
            WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/${case_dir}"
            TIMEOUT 120
        )
    endfunction()

    add_diagnostic(kij_temperature "examples/pcsaft/cpp/teste_kij_as_func_of_T/water_co2_na+_cl-/main.cpp")
    add_diagnostic(electrolyte_derivatives "examples/pcsaft/cpp/testes_derivadas_termo_eletrolitico/water_co2_na+_cl-/main.cpp")
    add_diagnostic(born_term "examples/pcsaft/cpp/verificacaoTermoBorn/main.cpp")

    # The original sigma case only initializes inputs; keep it a smoke test, not a regression.
    add_executable(sigma_temperature "examples/pcsaft/cpp/teste_sigma_as_T_func/main.cpp")
    target_link_libraries(sigma_temperature PRIVATE pcsaft)
    add_test(NAME sigma_temperature_smoke COMMAND $<TARGET_FILE:sigma_temperature>)
    set_tests_properties(sigma_temperature_smoke PROPERTIES
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}/examples/pcsaft/cpp/teste_sigma_as_T_func"
        TIMEOUT 120 LABELS smoke
    )
endif()
