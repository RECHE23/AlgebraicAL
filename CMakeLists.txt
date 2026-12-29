# Build system for AlgebraicAL. Single source of truth for compilation: the warning policy, the sanitizer and coverage
# variants, and the test, fuzz-driver and benchmark executables. The root Makefile is a thin orchestrator over it.
#
# AlgebraicAL is a header-only leaf library: it depends on nothing but the C++ standard library.
cmake_minimum_required(VERSION 3.16)

# The version has one source, pyproject.toml (which `make release` bumps and setup.py reads): a literal here would
# drift from the Python package, since the release bumps pyproject.toml and __init__.py alone.
file(READ "${CMAKE_CURRENT_LIST_DIR}/pyproject.toml" _algebraical_pyproject)
if(NOT _algebraical_pyproject MATCHES "[\r\n]version = \"([0-9]+\\.[0-9]+\\.[0-9]+)\"")
  message(FATAL_ERROR "AlgebraicAL: could not parse the project version from pyproject.toml")
endif()
project(algebraical VERSION "${CMAKE_MATCH_1}" LANGUAGES CXX)

# Fetches a header-only dependency's SOURCE, running none of its CMake. FetchContent_Populate(<name>), the source-only
# spelling, is deprecated from CMake 3.30 (CMP0169); MakeAvailable with a SOURCE_SUBDIR that holds no CMakeLists.txt
# fetches the same tree and adds nothing. The old spelling stays only for the 3.16/3.17 floor, which has no
# SOURCE_SUBDIR. A macro, so <name>_SOURCE_DIR lands in the caller.
include(FetchContent)
macro(algebraical_fetch_source name repo tag)
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.18)
        FetchContent_Declare(${name} GIT_REPOSITORY "${repo}" GIT_TAG "${tag}" SOURCE_SUBDIR no-cmake-here)
        FetchContent_MakeAvailable(${name})
    else()
        FetchContent_Declare(${name} GIT_REPOSITORY "${repo}" GIT_TAG "${tag}")
        FetchContent_GetProperties(${name})
        if(NOT ${name}_POPULATED)
            FetchContent_Populate(${name})
        endif()
    endif()
endmacro()

option(ALGEBRAICAL_BUILD_TESTS "Build the C++ test suite (needs SciForge's test harness)" ON)
option(ALGEBRAICAL_BUILD_FUZZ "Build the fuzz drivers (fuzz/*_driver.cpp)" OFF)
option(ALGEBRAICAL_BUILD_BENCHMARKS "Build the benchmarks (benchmarks/bench_*.cpp; needs SciForge's bench collector)" OFF)
option(ALGEBRAICAL_BUILD_COMPETE "Build the head-to-head runner (benchmarks/compete/integer_runner.cpp) against GMP, Boost and FLINT where found" OFF)
option(ALGEBRAICAL_SANITIZE "Build the tests with AddressSanitizer + UndefinedBehaviorSanitizer" OFF)
option(ALGEBRAICAL_COVERAGE "Build the tests with LLVM source-based coverage instrumentation" OFF)
# The test sources, as a glob under tests/: every test_*.cpp by default; a narrower one (test_core_*.cpp) builds one
# layer's tests alone, for its coverage.
set(ALGEBRAICAL_TEST_PATTERN "test_*.cpp" CACHE STRING "Glob, under tests/, of the test sources to build")

# Header-only library: consumers link algebraical::algebraical to get the include path and C++20.
add_library(algebraical INTERFACE)
add_library(algebraical::algebraical ALIAS algebraical)
include(GNUInstallDirs)
target_include_directories(algebraical INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(algebraical INTERFACE cxx_std_20)

# The install rules, on by default only for the top-level project: a project that adds AlgebraicAL as a subdirectory
# does not install it with its own files unless it asks to.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(_algebraical_top_level ON)
else()
    set(_algebraical_top_level OFF)
endif()
option(ALGEBRAICAL_INSTALL "Generate AlgebraicAL's install rules" ${_algebraical_top_level})
if(ALGEBRAICAL_INSTALL)
    install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

    # find_package(algebraical CONFIG) support: the interface target exported with a config package (under the data
    # directory: a header-only package is the same on every architecture), so a downstream CMake project consumes the
    # installed library as
    #   find_package(algebraical CONFIG REQUIRED)
    #   target_link_libraries(app PRIVATE algebraical::algebraical)
    install(TARGETS algebraical EXPORT algebraicalTargets)
    install(EXPORT algebraicalTargets
        NAMESPACE algebraical::
        DESTINATION ${CMAKE_INSTALL_DATADIR}/cmake/algebraical)
    include(CMakePackageConfigHelpers)
    configure_package_config_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/cmake/algebraicalConfig.cmake.in
        ${CMAKE_CURRENT_BINARY_DIR}/algebraicalConfig.cmake
        INSTALL_DESTINATION ${CMAKE_INSTALL_DATADIR}/cmake/algebraical)
    # Calendar versions: a breaking change waits for a month's first release (YYYY.M.0), so any version of the same
    # year and month is compatible with an earlier one; SameMinorVersion says exactly that.
    write_basic_package_version_file(
        ${CMAKE_CURRENT_BINARY_DIR}/algebraicalConfigVersion.cmake
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY SameMinorVersion
        ARCH_INDEPENDENT)
    install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/algebraicalConfig.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/algebraicalConfigVersion.cmake
        DESTINATION ${CMAKE_INSTALL_DATADIR}/cmake/algebraical)
endif()

# What follows builds this tree's own executables: nothing of it applies to a project that adds AlgebraicAL as a
# subdirectory (its cache, its compiler launcher, its compile database stay its own).
if(NOT _algebraical_top_level)
    return()
endif()

# ccache as the compiler launcher when found (a no-op otherwise): the coverage, sanitizer and two-compiler gates
# rebuild from scratch, and the compile-time solves in the tests make each object costly.
option(USE_CCACHE "Use ccache as the compiler launcher when found" ON)
if(USE_CCACHE)
    find_program(CCACHE_PROGRAM ccache)
    if(CCACHE_PROGRAM)
        set(CMAKE_CXX_COMPILER_LAUNCHER "${CCACHE_PROGRAM}")
    endif()
endif()

# compile_commands.json in the build tree, for clangd (.clangd) and clang-tidy.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)


# The warnings every executable of this tree is built with, as errors. -Wshadow, -Wconversion and -Wsign-conversion
# are MSVC /W4's C4456-C4459, C4244 and C4245/C4389, which a POSIX-only gate would otherwise first see in CI.
# MSVC's constant evaluator stops after 100 000 steps by default where GCC allows 2^25 operations: the compile-time
# computations in the tests are sized for GCC's and Clang's defaults over libstdc++, so MSVC is given GCC's. Clang's
# 2^20 steps are a tenth short over macOS's libc++, whose containers take more of them: Clang is given GCC's there.
function(algebraical_strict_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /WX /Zc:__cplusplus /EHsc /utf-8 /permissive- /bigobj
                                                 /constexpr:steps33554432)
    else()
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion -Werror)
        if(APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            target_compile_options(${target} PRIVATE -fconstexpr-steps=33554432)
        endif()
    endif()
    set_target_properties(${target} PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
endfunction()

# SciForge's headers: the test harness (<sciforge/test/framework.hpp>) and the bench collector
# (<sciforge/bench.hpp>), never carried as a local copy and never shipped. Two modes:
#  * local development: a sibling checkout, used live (../sciforge; -DSCIFORGE_INCLUDE_DIR=/path overrides it);
#  * CI and reproducible builds: -DALGEBRAICAL_FETCH_SCIFORGE=ON fetches SciForge at the pinned tag.
if(ALGEBRAICAL_BUILD_TESTS OR ALGEBRAICAL_BUILD_BENCHMARKS OR ALGEBRAICAL_BUILD_COMPETE)
    option(ALGEBRAICAL_FETCH_SCIFORGE "Fetch SciForge (test harness, bench collector) with FetchContent" OFF)
    set(SCIFORGE_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../sciforge/include"
        CACHE PATH "Path to SciForge's include directory (the sibling checkout by default)")
    set(SCIFORGE_REPO "https://github.com/RECHE23/sciforge"
        CACHE STRING "SciForge git repository (path or URL) when fetching")
    set(SCIFORGE_TAG "v2026.12.0" CACHE STRING "SciForge git tag when fetching")
    if(ALGEBRAICAL_FETCH_SCIFORGE)
        algebraical_fetch_source(sciforge "${SCIFORGE_REPO}" "${SCIFORGE_TAG}")
        set(SCIFORGE_INCLUDE_DIR "${sciforge_SOURCE_DIR}/include")
    endif()
    if(NOT EXISTS "${SCIFORGE_INCLUDE_DIR}/sciforge/test/framework.hpp")
        message(FATAL_ERROR
            "SciForge not found at SCIFORGE_INCLUDE_DIR='${SCIFORGE_INCLUDE_DIR}'. "
            "Use -DALGEBRAICAL_FETCH_SCIFORGE=ON, set -DSCIFORGE_INCLUDE_DIR=/path/to/sciforge/include, "
            "or configure with -DALGEBRAICAL_BUILD_TESTS=OFF.")
    endif()
endif()

if(ALGEBRAICAL_SANITIZE AND MSVC)
    message(FATAL_ERROR "ALGEBRAICAL_SANITIZE requires a GCC/Clang-family compiler")
endif()
if(ALGEBRAICAL_COVERAGE AND NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    message(FATAL_ERROR "ALGEBRAICAL_COVERAGE requires a Clang-family compiler")
endif()

# The instrumentation the sanitizer variant adds to an executable. -fno-sanitize-recover: undefined behaviour stops
# the run, where recovering prints a line and the test passes.
function(algebraical_instrument target)
    if(ALGEBRAICAL_SANITIZE)
        target_compile_options(${target} PRIVATE
            -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer -g -O1)
        target_link_options(${target} PRIVATE -fsanitize=address,undefined -fno-sanitize-recover=undefined)
    endif()
endfunction()

if(ALGEBRAICAL_BUILD_TESTS)
    enable_testing()
    # tests/main.cpp and the test_*.cpp files: other .cpp files under tests/ (a layer's scratch main) are not the
    # suite's.
    file(GLOB ALGEBRAICAL_TEST_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/${ALGEBRAICAL_TEST_PATTERN}")
    add_executable(algebraical_tests_bin tests/main.cpp ${ALGEBRAICAL_TEST_SOURCES})
    target_link_libraries(algebraical_tests_bin PRIVATE algebraical::algebraical)
    target_include_directories(algebraical_tests_bin PRIVATE "${SCIFORGE_INCLUDE_DIR}")
    algebraical_strict_warnings(algebraical_tests_bin)
    algebraical_instrument(algebraical_tests_bin)
    if(ALGEBRAICAL_COVERAGE)
        target_compile_options(algebraical_tests_bin PRIVATE -fprofile-instr-generate -fcoverage-mapping -O0 -g)
        target_link_options(algebraical_tests_bin PRIVATE -fprofile-instr-generate)
    endif()
    add_test(NAME run_tests COMMAND $<TARGET_FILE:algebraical_tests_bin>)
endif()

# One executable per fuzz/<layer>_driver.cpp, named <layer>_driver, under fuzz/ in the build tree: the campaigns
# (fuzz/<layer>.py --driver PATH) run them.
if(ALGEBRAICAL_BUILD_FUZZ)
    file(GLOB ALGEBRAICAL_FUZZ_DRIVERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/fuzz/*_driver.cpp")
    foreach(source IN LISTS ALGEBRAICAL_FUZZ_DRIVERS)
        get_filename_component(name "${source}" NAME_WE)
        add_executable(${name} "${source}")
        target_link_libraries(${name} PRIVATE algebraical::algebraical)
        algebraical_strict_warnings(${name})
        algebraical_instrument(${name})
        set_target_properties(${name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fuzz")
    endforeach()
endif()

# One executable per benchmarks/bench_<layer>.cpp, under benchmarks/ in the build tree, writing its run as
# sciforge.bench's JSON. Benchmarks inform; they never gate, and are never built instrumented.
if(ALGEBRAICAL_BUILD_BENCHMARKS)
    file(GLOB ALGEBRAICAL_BENCHMARKS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/bench_*.cpp")
    foreach(source IN LISTS ALGEBRAICAL_BENCHMARKS)
        get_filename_component(name "${source}" NAME_WE)
        add_executable(${name} "${source}")
        target_link_libraries(${name} PRIVATE algebraical::algebraical)
        target_include_directories(${name} PRIVATE "${SCIFORGE_INCLUDE_DIR}")
        algebraical_strict_warnings(${name})
        set_target_properties(${name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/benchmarks")
    endforeach()
endif()

# The head-to-head runner, under compete/ in the build tree: AlgebraicAL always, and each competitor whose headers and
# library are found (GMP's mpz, Boost.Multiprecision's cpp_int, FLINT's fmpz, which needs GMP). Informational.
if(ALGEBRAICAL_BUILD_COMPETE)
    add_executable(integer_runner "${CMAKE_CURRENT_SOURCE_DIR}/benchmarks/compete/integer_runner.cpp")
    target_link_libraries(integer_runner PRIVATE algebraical::algebraical)
    target_include_directories(integer_runner PRIVATE "${SCIFORGE_INCLUDE_DIR}")
    algebraical_strict_warnings(integer_runner)
    set_target_properties(integer_runner PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/compete")
    find_path(ALGEBRAICAL_GMP_INCLUDE gmp.h)
    find_library(ALGEBRAICAL_GMP_LIBRARY gmp)
    if(ALGEBRAICAL_GMP_INCLUDE AND ALGEBRAICAL_GMP_LIBRARY)
        target_compile_definitions(integer_runner PRIVATE ALGEBRAICAL_COMPETE_GMP)
        target_include_directories(integer_runner SYSTEM PRIVATE "${ALGEBRAICAL_GMP_INCLUDE}")
        target_link_libraries(integer_runner PRIVATE "${ALGEBRAICAL_GMP_LIBRARY}")
        message(STATUS "compete: with GMP (${ALGEBRAICAL_GMP_LIBRARY})")
    else()
        message(STATUS "compete: without GMP (gmp.h or libgmp not found; install libgmp-dev)")
    endif()
    find_path(ALGEBRAICAL_BOOST_INCLUDE boost/multiprecision/cpp_int.hpp)
    if(ALGEBRAICAL_BOOST_INCLUDE)
        target_compile_definitions(integer_runner PRIVATE ALGEBRAICAL_COMPETE_BOOST)
        target_include_directories(integer_runner SYSTEM PRIVATE "${ALGEBRAICAL_BOOST_INCLUDE}")
        message(STATUS "compete: with Boost.Multiprecision")
    else()
        message(STATUS "compete: without Boost.Multiprecision (install libboost-dev)")
    endif()
    find_path(ALGEBRAICAL_FLINT_INCLUDE flint/fmpz.h)
    find_library(ALGEBRAICAL_FLINT_LIBRARY flint)
    if(ALGEBRAICAL_FLINT_INCLUDE AND ALGEBRAICAL_FLINT_LIBRARY AND ALGEBRAICAL_GMP_LIBRARY)
        target_compile_definitions(integer_runner PRIVATE ALGEBRAICAL_COMPETE_FLINT)
        target_include_directories(integer_runner SYSTEM PRIVATE "${ALGEBRAICAL_FLINT_INCLUDE}")
        target_link_libraries(integer_runner PRIVATE "${ALGEBRAICAL_FLINT_LIBRARY}")
        message(STATUS "compete: with FLINT (${ALGEBRAICAL_FLINT_LIBRARY})")
    else()
        message(STATUS "compete: without FLINT (install libflint-dev)")
    endif()
endif()
