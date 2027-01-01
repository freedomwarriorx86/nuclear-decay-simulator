cmake_minimum_required(VERSION 3.20)

project(OpenDecay LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_compile_options(-Wall -Wextra -Wpedantic)

# The simulation itself. It has no user interface code, so the command line
# program and a future graphical one can share it.
add_library(opendecay_core STATIC
    src/core/decay_chain.cpp
    src/core/export.cpp
    src/core/nuclide.cpp
    src/core/radiation.cpp
    src/core/scenario.cpp
    src/core/simulation.cpp
    src/core/units.cpp
)
target_include_directories(opendecay_core PUBLIC src/core)

add_executable(decay src/cli/main.cpp)
target_link_libraries(decay PRIVATE opendecay_core)
target_compile_definitions(decay PRIVATE
    NUCLIDE_DATA_FILE="${PROJECT_SOURCE_DIR}/data/nuclides.csv")

# The graphical program. Skipped if Qt is not installed.
find_package(Qt6 6.2 QUIET COMPONENTS Widgets)
if(Qt6_FOUND)
    add_library(opendecay_parts STATIC
        src/gui/chain_view.cpp
        src/gui/chain_view.h
        src/gui/main_window.cpp
        src/gui/main_window.h
        src/gui/plot_view.cpp
        src/gui/plot_view.h
        src/gui/text.cpp
        src/gui/text.h
    )
    set_target_properties(opendecay_parts PROPERTIES AUTOMOC ON)
    target_include_directories(opendecay_parts PUBLIC src/gui)
    target_link_libraries(opendecay_parts PUBLIC opendecay_core Qt6::Widgets)

    add_executable(opendecay src/gui/main.cpp)
    target_link_libraries(opendecay PRIVATE opendecay_parts)
    # The nuclide table is built into the program.
    qt_add_resources(opendecay nuclide_data PREFIX / FILES data/nuclides.csv)
else()
    message(STATUS "Qt 6 not found: building without the graphical program")
endif()

# The first two simulations, with made-up isotopes.
add_executable(nuclear main.cpp)
add_executable(chain chain.cpp)

enable_testing()
add_executable(core_tests tests/core_tests.cpp)
target_link_libraries(core_tests PRIVATE opendecay_core)
target_compile_definitions(core_tests PRIVATE
    NUCLIDE_DATA_FILE="${PROJECT_SOURCE_DIR}/data/nuclides.csv")
add_test(NAME core_tests COMMAND core_tests)

if(Qt6_FOUND)
    add_executable(gui_tests tests/gui_tests.cpp)
    target_link_libraries(gui_tests PRIVATE opendecay_parts)
    target_compile_definitions(gui_tests PRIVATE
        NUCLIDE_DATA_FILE="${PROJECT_SOURCE_DIR}/data/nuclides.csv")
    add_test(NAME gui_tests COMMAND gui_tests)
    set_tests_properties(gui_tests PROPERTIES
        ENVIRONMENT "QT_QPA_PLATFORM=offscreen")
endif()
