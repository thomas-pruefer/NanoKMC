cmake_minimum_required(VERSION 3.16)
project(NanoKMC VERSION 1.0.0 LANGUAGES CXX)
set(NANOKMC_VERSION_SUFFIX "")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(NANOKMC_PAPER_BUILD
       "Use the compiler settings frozen for the accompanying manuscript benchmark"
       OFF)
option(NANOKMC_WARNINGS
       "Enable useful compiler warnings for NanoKMC sources"
       ON)

set(NANOKMC_SOURCES
    src/RunDirectory.cpp
    src/CalcClass.cpp
    src/SystemClass.cpp
    src/SystemClassEval.cpp
    src/SystemKMCHomogenous.cpp
    src/SystemKMCClassical.cpp
    src/SystemKMCActiveFilteredBase.cpp
    src/SystemKMCExactAttemptClock.cpp
    src/SystemKMCSessionEdits.cpp
    src/NanoKMCSession.cpp
    src/SystemKMCActiveFilteredGeneric.cpp
    src/SystemKMCActiveFilteredBinaryNN.cpp
    src/SystemKMCCoreModels.cpp
    src/SystemKMCPartialFilterOptimized.cpp
    src/SystemKMCExactClassOptimized.cpp
    src/SystemKMCRateCategoryOptimized.cpp
    src/internal/SystemKMCBinaryRateBase.cpp
    src/internal/SystemKMCPartialFilterCore.cpp
    src/internal/SystemKMCExactClassCore.cpp
)

option(NANOKMC_COMPONENT_PROFILE "Compile simulation-owned semantic profiling support" OFF)
# Scientific test probes link the exact solver objects used by the worker.
add_library(nanokmc_core OBJECT ${NANOKMC_SOURCES})
target_include_directories(nanokmc_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
add_executable(nanokmc src/main.cpp)
target_link_libraries(nanokmc PRIVATE nanokmc_core)
if(NANOKMC_COMPONENT_PROFILE)
    target_sources(nanokmc_core PRIVATE src/PhaseProfile.cpp)
    target_compile_definitions(nanokmc_core PUBLIC NANOKMC_COMPONENT_PROFILE=1)
    find_package(Threads REQUIRED)
    target_link_libraries(nanokmc_core PUBLIC Threads::Threads)
endif()

set(case_files nanokmc_case_input.py nanokmc_case_output.py nanokmc_case_run.py
               nanokmc_case_session.py nanokmc_profile_estimate.py nanokmc_session.py)
if(WIN32)
    list(APPEND case_files tools/archive_adapter.py tools/unzip.cmd tools/zip.cmd)
endif()
list(SORT case_files)
include(GNUInstallDirs)
set(bundle_manifest "")
foreach(relative IN LISTS case_files)
    get_filename_component(directory "${relative}" DIRECTORY)
    if(directory STREQUAL "tools")
        set(helper "${CMAKE_CURRENT_SOURCE_DIR}/../${relative}")
    else()
        set(helper "${CMAKE_CURRENT_SOURCE_DIR}/scripts/${relative}")
    endif()
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${helper}")
    file(SHA256 "${helper}" digest)
    string(APPEND bundle_manifest "${digest}  ${relative}\n")
    set(bundle_dir "$<TARGET_FILE_DIR:nanokmc>/nanokmc_io/${directory}")
    add_custom_command(TARGET nanokmc POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory "${bundle_dir}"
        COMMAND ${CMAKE_COMMAND} -E copy_if_different "${helper}" "${bundle_dir}/"
        VERBATIM)
    install(FILES "${helper}" DESTINATION "${CMAKE_INSTALL_BINDIR}/nanokmc_io/${directory}")
endforeach()
string(SHA256 bundle_hash "${bundle_manifest}")
target_compile_definitions(nanokmc PRIVATE
    NANOKMC_CASE_BUNDLE_SHA256="${bundle_hash}"
    NANOKMC_VERSION="${PROJECT_VERSION}${NANOKMC_VERSION_SUFFIX}"
    $<$<BOOL:${NANOKMC_PAPER_BUILD}>:NANOKMC_PAPER_BUILD_ENABLED=1>
)

foreach(target nanokmc nanokmc_core)
    if(NANOKMC_WARNINGS)
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
        elseif(MSVC)
            target_compile_options(${target} PRIVATE /W3)
        endif()
    endif()
    if(NANOKMC_PAPER_BUILD)
        if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(${target} PRIVATE -O1)
        elseif(MSVC)
            target_compile_options(${target} PRIVATE /O1)
        endif()
        target_compile_definitions(${target} PRIVATE NDEBUG)
    endif()
endforeach()

include(CTest)
if (BUILD_TESTING)
    add_executable(test_metropolis_threshold validation/test_metropolis_threshold.cpp)
    target_include_directories(test_metropolis_threshold PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
    add_test(NAME nanokmc_metropolis_threshold COMMAND test_metropolis_threshold)
    add_executable(test_legacy_parameters validation/test_legacy_parameters.cpp)
    target_link_libraries(test_legacy_parameters PRIVATE nanokmc_core)
    add_test(NAME nanokmc_legacy_parameters COMMAND test_legacy_parameters
             "${CMAKE_CURRENT_SOURCE_DIR}/validation")
    add_test(NAME nanokmc_help COMMAND nanokmc --help)
    add_test(NAME nanokmc_version COMMAND nanokmc --version)
    add_test(NAME nanokmc_list_solvers COMMAND nanokmc --list-solvers)

    add_executable(test_lifecycle validation/test_lifecycle.cpp)
    target_link_libraries(test_lifecycle PRIVATE nanokmc_core)
    add_test(NAME nanokmc_lifecycle COMMAND test_lifecycle
             --work-dir "${CMAKE_CURRENT_BINARY_DIR}/Testing/lifecycle")
    if(NANOKMC_COMPONENT_PROFILE)
        add_executable(test_profile_binding validation/test_profile_binding.cpp)
        target_link_libraries(test_profile_binding PRIVATE nanokmc_core)
        add_test(NAME nanokmc_profile_extension_binding COMMAND test_profile_binding)
    endif()

    find_package(Python3 COMPONENTS Interpreter QUIET)
    if (Python3_Interpreter_FOUND)
        message(STATUS "Registering the Python scientific tests with ${Python3_EXECUTABLE}")
        add_executable(core_policy_probe validation/core_policy_probe.cpp)
        target_link_libraries(core_policy_probe PRIVATE nanokmc_core)
        add_executable(test_fcc_count_exchange_table validation/test_fcc_count_exchange_table.cpp)
        target_include_directories(test_fcc_count_exchange_table PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
        add_test(NAME nanokmc_general_model_replay
            COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_registered_science.py
                    replay --exe $<TARGET_FILE:nanokmc> --probe $<TARGET_FILE:core_policy_probe>
                    --work-dir ${CMAKE_CURRENT_BINARY_DIR}/Testing/general_model)
        add_test(NAME nanokmc_fcc_count_table
            COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_registered_science.py
                    counts --exe $<TARGET_FILE:test_fcc_count_exchange_table>
                    --work-dir ${CMAKE_CURRENT_BINARY_DIR}/Testing/fcc_counts)
        add_test(NAME nanokmc_box_geometry
            COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_registered_science.py
                    geometry --exe $<TARGET_FILE:nanokmc> --work-dir ${CMAKE_CURRENT_BINARY_DIR}/Testing/box_geometry)
        add_test(NAME nanokmc_profile_estimator
            COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/validation/test_profile_estimator.py)
        add_test(NAME nanokmc_checkpoint_failures
                 COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_checkpoint_failures.py
                         --exe $<TARGET_FILE:nanokmc>
                         --work-dir ${CMAKE_CURRENT_BINARY_DIR}/Testing/checkpoint_failures)
        add_test(NAME nanokmc_case_interface
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_case_interface.py --exe $<TARGET_FILE:nanokmc>)
        add_test(NAME nanokmc_case_session
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_case_session.py --exe $<TARGET_FILE:nanokmc>)
        add_test(
            NAME nanokmc_site_energy_input
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_site_energy_input.py
                    --exe $<TARGET_FILE:nanokmc>)
        add_test(
            NAME nanokmc_repository_contract
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/check_repository.py)
        add_test(
            NAME nanokmc_solver_smoke
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_smoke.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir "${CMAKE_CURRENT_BINARY_DIR}/Testing")
        add_test(
            NAME nanokmc_output_smoke
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_output_smoke.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir "${CMAKE_CURRENT_BINARY_DIR}/Testing")
        add_test(
            NAME nanokmc_profile_axis_smoke
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_profile_axis_smoke.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir "${CMAKE_CURRENT_BINARY_DIR}/Testing")
        add_test(
            NAME nanokmc_rate_category_limits
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_rate_category_limits.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir "${CMAKE_CURRENT_BINARY_DIR}/Testing")
        add_test(
            NAME nanokmc_input_validation
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_input_validation.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir "${CMAKE_CURRENT_BINARY_DIR}/Testing")
        add_test(
            NAME nanokmc_pair_energy_oracle
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_pair_energy_oracle.py
                    --exe $<TARGET_FILE:nanokmc>)
        add_test(
            NAME nanokmc_regular_local_inputs
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_regular_local_inputs.py
                    --exe $<TARGET_FILE:nanokmc>)
        add_test(
            NAME nanokmc_regular_lattice_inputs
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_regular_lattice_inputs.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir ${CMAKE_CURRENT_BINARY_DIR}/Testing/regular_lattice)
        add_test(
            NAME nanokmc_sparse_attempt_clock
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/validation/run_sparse_clock.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir ${CMAKE_CURRENT_BINARY_DIR}/Testing/sparse_clock)
        add_test(
            NAME nanokmc_session_reservoir
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/examples/session_reservoir.py
                    --exe $<TARGET_FILE:nanokmc>
                    --work-dir ${CMAKE_CURRENT_BINARY_DIR}/Testing/session_reservoir)
        # Apply to child interpreters as well as the registered Python commands.
        get_property(registered_tests DIRECTORY PROPERTY TESTS)
        set_property(TEST ${registered_tests} APPEND PROPERTY ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
    else()
        message(WARNING
            "Reduced CTest registration: Python 3 was not found. Only native tests are "
            "registered. For scientific qualification, configure with a Python 3 interpreter "
            "and check the inventory in docs/validation.md.")
    endif()
endif()

install(TARGETS nanokmc RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
