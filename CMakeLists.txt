cmake_minimum_required(VERSION 3.16)
project(HelixForge LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(HELIXFORGE_ENABLE_SANITIZERS "Enable AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
set(HELIXFORGE_SANITIZERS "" CACHE STRING "Explicit sanitizer list (e.g. address,undefined or undefined)")
option(HELIXFORGE_BUILD_TESTS "Build HelixForge unit test suite" ON)
option(HELIXFORGE_BUILD_BENCHMARKS "Build HelixForge benchmark runner" ON)

if(HELIXFORGE_ENABLE_SANITIZERS AND NOT HELIXFORGE_SANITIZERS)
    set(HELIXFORGE_SANITIZERS "address,undefined")
endif()

add_library(helixforge_core STATIC
    src/Genome.cpp
    src/AlignmentEngine.cpp
    src/AlignmentWorkflow.cpp
)
target_include_directories(helixforge_core PUBLIC include)

function(helixforge_apply_flags target_name)
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /W4)
    else()
        target_compile_options(${target_name} PRIVATE -Wall -Wextra -Wpedantic)
        if(HELIXFORGE_SANITIZERS)
            target_compile_options(${target_name} PRIVATE -fsanitize=${HELIXFORGE_SANITIZERS} -fno-omit-frame-pointer)
            target_link_options(${target_name} PRIVATE -fsanitize=${HELIXFORGE_SANITIZERS})
        endif()
    endif()
endfunction()

helixforge_apply_flags(helixforge_core)

add_executable(HelixForge src/main.cpp)
target_link_libraries(HelixForge PRIVATE helixforge_core)
helixforge_apply_flags(HelixForge)

if(HELIXFORGE_BUILD_BENCHMARKS)
    add_executable(helixforge_bench benchmarks/benchmark_suite.cpp)
    target_link_libraries(helixforge_bench PRIVATE helixforge_core)
    helixforge_apply_flags(helixforge_bench)
endif()

if(HELIXFORGE_BUILD_TESTS)
    include(CTest)
    if(BUILD_TESTING)
        find_package(GTest QUIET)
        if(NOT GTest_FOUND)
            include(FetchContent)
            set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
            set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
            FetchContent_Declare(
                googletest
                URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.tar.gz
                DOWNLOAD_EXTRACT_TIMESTAMP TRUE
            )
            FetchContent_MakeAvailable(googletest)
        endif()

        add_executable(helixforge_tests
            tests/test_fm_index.cpp
            tests/test_serialization.cpp
            tests/test_gotoh_alignment.cpp
            tests/test_workflow_evalue.cpp
        )
        target_link_libraries(helixforge_tests PRIVATE helixforge_core GTest::gtest_main)
        helixforge_apply_flags(helixforge_tests)

        include(GoogleTest)
        gtest_discover_tests(helixforge_tests
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
            DISCOVERY_MODE PRE_TEST
            DISCOVERY_TIMEOUT 30
        )
    endif()
endif()
