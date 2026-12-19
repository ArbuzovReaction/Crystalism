cmake_minimum_required(VERSION 3.25)
project(Crystalithm VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Qt6 6.5 REQUIRED COMPONENTS Widgets)
qt_standard_project_setup()

include(FetchContent)
if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()
FetchContent_Declare(gemmi
    URL https://codeload.github.com/project-gemmi/gemmi/tar.gz/refs/tags/v0.7.5
    URL_HASH SHA256=9e2a8a51e62c69bf43f62aadf527ca4312860de8a36c12a8747d3e8ae556f0b3
    SOURCE_SUBDIR unused
)
FetchContent_MakeAvailable(gemmi)

set(SPGLIB_DEBUG OFF)
set(SPGLIB_INFO OFF)
FetchContent_Declare(spglib
    URL https://files.pythonhosted.org/packages/bf/34/1fe99124be59579ebd24316522e1da780979c856977b142c0dcd878b0a2d/spglib-2.6.0.tar.gz
    URL_HASH SHA256=d66eda2ba00a1e14fd96ec9c3b4dbf8ab0fb3f124643e35785c71ee455b408eb
)
FetchContent_MakeAvailable(spglib)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
    target_sources(Spglib_symspg PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/spglib_inline.c)
endif()

add_library(crystal_model STATIC src/crystalmodel.cpp src/crystalmodel.h
    src/cifimport.cpp src/cifimport.h src/spacegroupcheck.cpp ${gemmi_SOURCE_DIR}/src/symmetry.cpp)
target_link_libraries(crystal_model PRIVATE Spglib::symspg)
target_include_directories(crystal_model PUBLIC src)
target_include_directories(crystal_model SYSTEM PRIVATE ${gemmi_SOURCE_DIR}/include)

qt_add_executable(Crystalithm
    src/main.cpp
    src/mainwindow.cpp src/mainwindow.h
    src/crystalview.cpp src/crystalview.h
)
qt_add_resources(Crystalithm app_icon PREFIX "/" FILES icons/Crystalithm.png)
if(WIN32)
    target_sources(Crystalithm PRIVATE icons/Crystalithm.rc)
    set_source_files_properties(icons/Crystalithm.rc PROPERTIES
        OBJECT_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/icons/Crystalithm.ico")
endif()
set_target_properties(Crystalithm PROPERTIES WIN32_EXECUTABLE TRUE MACOSX_BUNDLE TRUE)
target_link_libraries(Crystalithm PRIVATE crystal_model Qt6::Widgets)

if(MSVC)
    target_compile_options(Crystalithm PRIVATE /utf-8)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(crystal_model_test tests/crystalmodel_test.cpp)
    target_link_libraries(crystal_model_test PRIVATE crystal_model)
    add_test(NAME crystal_model COMMAND crystal_model_test)
    add_executable(cif_import_test tests/cif_import_test.cpp)
    target_link_libraries(cif_import_test PRIVATE crystal_model)
    add_test(NAME cif_import COMMAND cif_import_test)
    add_executable(view_drag_test tests/view_drag_test.cpp src/crystalview.cpp src/crystalview.h)
    target_link_libraries(view_drag_test PRIVATE crystal_model Qt6::Widgets)
    add_test(NAME view_drag COMMAND view_drag_test -platform offscreen)
    add_executable(import_session_test tests/import_session_test.cpp src/mainwindow.cpp
        src/mainwindow.h src/crystalview.cpp src/crystalview.h)
    target_link_libraries(import_session_test PRIVATE crystal_model Qt6::Widgets)
    if(MSVC)
        target_compile_options(import_session_test PRIVATE /utf-8)
    endif()
    add_test(NAME import_session COMMAND import_session_test -platform offscreen)
    set_tests_properties(import_session PROPERTIES TIMEOUT 60)
endif()
