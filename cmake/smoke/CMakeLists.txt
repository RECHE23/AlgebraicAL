# A standalone downstream project that consumes AlgebraicAL purely through find_package: the proof that the installed
# config package works. CI configures it with -DCMAKE_PREFIX_PATH=<install prefix> after installing AlgebraicAL, builds
# it, and runs the executable through ctest.
cmake_minimum_required(VERSION 3.16)
project(algebraical_smoke LANGUAGES CXX)

find_package(algebraical CONFIG REQUIRED)

add_executable(smoke main.cpp)
target_link_libraries(smoke PRIVATE algebraical::algebraical)
set_target_properties(smoke PROPERTIES CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON)

enable_testing()
add_test(NAME smoke COMMAND smoke)
