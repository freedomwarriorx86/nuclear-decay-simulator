cmake_minimum_required(VERSION 3.20)

project(NuclearSimulator LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_compile_options(-Wall -Wextra -Wpedantic)

# The simulation itself. It has no user interface code, so the command line
# program and a future graphical one can share it.
add_library(decay_core STATIC
    src/core/decay_chain.cpp
    src/core/nuclide.cpp
    src/core/radiation.cpp
    src/core/simulation.cpp
    src/core/units.cpp
)
target_include_directories(decay_core PUBLIC src/core)

add_executable(decay src/cli/main.cpp)
target_link_libraries(decay PRIVATE decay_core)
target_compile_definitions(decay PRIVATE
    NUCLIDE_DATA_FILE="${PROJECT_SOURCE_DIR}/data/nuclides.csv")

# The first two simulations, with made-up isotopes.
add_executable(nuclear main.cpp)
add_executable(chain chain.cpp)

enable_testing()
add_executable(core_tests tests/core_tests.cpp)
target_link_libraries(core_tests PRIVATE decay_core)
target_compile_definitions(core_tests PRIVATE
    NUCLIDE_DATA_FILE="${PROJECT_SOURCE_DIR}/data/nuclides.csv")
add_test(NAME core_tests COMMAND core_tests)
