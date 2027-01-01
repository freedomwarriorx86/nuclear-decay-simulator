cmake_minimum_required(VERSION 3.20)

project(OpenDecay LANGUAGES CXX)
if(WIN32)
    enable_language(RC)     # for the icon
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(MSVC)
    add_compile_options(/W3 /utf-8)
else()
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

option(OPENDECAY_DETECTOR "Build the detector extension" ON)

# The simulation itself. It has no user interface code, so the command line
# program and the graphical one share it.
add_library(opendecay_core STATIC
    src/core/dating.cpp
    src/core/decay_chain.cpp
    src/core/export.cpp
    src/core/gamma.cpp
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
    DATA_FOLDER="${PROJECT_SOURCE_DIR}/data")

# The graphical program. Skipped if Qt is not installed.
find_package(Qt6 6.2 QUIET COMPONENTS Widgets)
if(Qt6_FOUND)
    add_library(opendecay_parts STATIC
        src/extensions/extensions.cpp
        src/gui/chain_view.cpp
        src/gui/chain_view.h
        src/gui/dating_dialog.cpp
        src/gui/dating_dialog.h
        src/gui/extension.h
        src/gui/main_window.cpp
        src/gui/main_window.h
        src/gui/nuclide_chart.cpp
        src/gui/nuclide_chart.h
        src/gui/plot_view.cpp
        src/gui/plot_view.h
        src/gui/sample_form.cpp
        src/gui/sample_form.h
        src/gui/text.cpp
        src/gui/text.h
    )
    set_target_properties(opendecay_parts PROPERTIES AUTOMOC ON)
    target_include_directories(opendecay_parts PUBLIC src/gui)
    target_link_libraries(opendecay_parts PUBLIC opendecay_core Qt6::Widgets)

    # The data and the examples are built into the program.
    file(GLOB EXAMPLES RELATIVE ${PROJECT_SOURCE_DIR} CONFIGURE_DEPENDS
        examples/*.opendecay)
    set(PROGRAM_FILES
        data/attenuation.csv data/buildup.csv data/gammas.csv data/nuclides.csv ${EXAMPLES})

    if(OPENDECAY_DETECTOR)
        target_sources(opendecay_parts PRIVATE
            src/extensions/detector/detector.cpp
            src/extensions/detector/detector.h
            src/extensions/detector/detector_view.cpp
            src/extensions/detector/detector_view.h)
        target_include_directories(opendecay_parts PUBLIC src/extensions)
        target_compile_definitions(opendecay_parts PUBLIC OPENDECAY_DETECTOR)
        # Without Qt Multimedia, the counter is silent.
        find_package(Qt6 QUIET OPTIONAL_COMPONENTS Multimedia)
        if(Qt6Multimedia_FOUND)
            target_compile_definitions(opendecay_parts PRIVATE OPENDECAY_SOUND)
            target_link_libraries(opendecay_parts PRIVATE Qt6::Multimedia)
        else()
            message(STATUS "Qt Multimedia not found: no sound")
        endif()
    endif()

    add_executable(opendecay WIN32 src/gui/main.cpp)
    target_link_libraries(opendecay PRIVATE opendecay_parts)
    qt_add_resources(opendecay program_data PREFIX / FILES ${PROGRAM_FILES})
    if(OPENDECAY_DETECTOR)
        qt_add_resources(opendecay detector_data PREFIX /detector
            BASE src/extensions/detector
            FILES src/extensions/detector/click.wav)
    endif()
else()
    message(STATUS "Qt 6 not found: building without the graphical program")
endif()

# Everything a user needs, for the downloads.
include(GNUInstallDirs)
install(TARGETS decay RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY data examples DESTINATION ${CMAKE_INSTALL_DATADIR}/opendecay)
install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/opendecay)
if(Qt6_FOUND)
    install(TARGETS opendecay RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
    if(WIN32)
        target_sources(opendecay PRIVATE packaging/opendecay.rc)
    elseif(NOT APPLE)
        install(FILES packaging/opendecay.desktop
            DESTINATION ${CMAKE_INSTALL_DATADIR}/applications)
        install(FILES packaging/opendecay.svg
            DESTINATION ${CMAKE_INSTALL_DATADIR}/icons/hicolor/scalable/apps)
    endif()
endif()

# The first two simulations, with made-up isotopes.
add_executable(nuclear main.cpp)
add_executable(chain chain.cpp)

enable_testing()
add_executable(core_tests tests/core_tests.cpp)
target_link_libraries(core_tests PRIVATE opendecay_core)
target_compile_definitions(core_tests PRIVATE
    DATA_FOLDER="${PROJECT_SOURCE_DIR}/data")
add_test(NAME core_tests COMMAND core_tests)

if(Qt6_FOUND)
    add_executable(gui_tests tests/gui_tests.cpp)
    qt_add_resources(gui_tests program_data PREFIX / FILES ${PROGRAM_FILES})
    target_link_libraries(gui_tests PRIVATE opendecay_parts)
    target_compile_definitions(gui_tests PRIVATE
        DATA_FOLDER="${PROJECT_SOURCE_DIR}/data")
    add_test(NAME gui_tests COMMAND gui_tests)
    set_tests_properties(gui_tests PROPERTIES
        ENVIRONMENT "QT_QPA_PLATFORM=offscreen")
endif()
