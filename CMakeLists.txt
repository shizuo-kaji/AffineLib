cmake_minimum_required(VERSION 3.20)
project(AffineLib VERSION 0.4.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(AFFINELIB_BUILD_TESTS "Build AffineLib C++ tests and example" OFF)
option(AFFINELIB_BUILD_PYTHON "Build nanobind Python extension (_cpp)" OFF)

# Locate Eigen3
find_package(Eigen3 QUIET NO_MODULE)
if(NOT Eigen3_FOUND)
    set(_EIGEN_HINTS
        "$ENV{EIGEN3_INCLUDE_DIR}"
        "$ENV{CONDA_PREFIX}/Library/include/eigen3"
        "$ENV{CONDA_PREFIX}/include/eigen3"
        "$ENV{USERPROFILE}/miniconda3/Library/include/eigen3"
        "$ENV{USERPROFILE}/anaconda3/Library/include/eigen3"
        "/opt/homebrew/include/eigen3"
        "/usr/local/include/eigen3"
        "/usr/include/eigen3"
    )
    find_path(EIGEN3_INCLUDE_DIR Eigen/Dense HINTS ${_EIGEN_HINTS})
    if(NOT EIGEN3_INCLUDE_DIR)
        include(FetchContent)
        FetchContent_Declare(
            eigen
            GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
            GIT_TAG 3.4.0
            GIT_SHALLOW TRUE
        )
        FetchContent_GetProperties(eigen)
        if(NOT eigen_POPULATED)
            FetchContent_Populate(eigen)
        endif()
        # Only Eigen headers are needed; avoid registering Eigen's 900+ CTest targets.
        set(EIGEN3_INCLUDE_DIR "${eigen_SOURCE_DIR}")
    endif()
endif()

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

add_library(AffineLib INTERFACE)
add_library(AffineLib::AffineLib ALIAS AffineLib)
target_compile_features(AffineLib INTERFACE cxx_std_17)
target_include_directories(AffineLib INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
if(TARGET Eigen3::Eigen)
    target_link_libraries(AffineLib INTERFACE Eigen3::Eigen)
elseif(EIGEN3_INCLUDE_DIR)
    target_include_directories(AffineLib INTERFACE
        $<BUILD_INTERFACE:${EIGEN3_INCLUDE_DIR}>
    )
endif()

install(TARGETS AffineLib EXPORT AffineLibTargets)
install(DIRECTORY include/AffineLib DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
install(EXPORT AffineLibTargets
    FILE AffineLibTargets.cmake
    NAMESPACE AffineLib::
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/AffineLib"
)
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/AffineLibConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/AffineLibConfig.cmake"
    INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/AffineLib"
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/AffineLibConfigVersion.cmake"
    VERSION "${PROJECT_VERSION}"
    COMPATIBILITY SameMajorVersion
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/AffineLibConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/AffineLibConfigVersion.cmake"
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/AffineLib"
)

if(AFFINELIB_BUILD_TESTS)
    enable_testing()
    add_executable(test_affinelib
        tests/cpp/test_affinelib.cpp
        tests/cpp/test_odr_second_tu.cpp
    )
    target_link_libraries(test_affinelib PRIVATE AffineLib::AffineLib)
    if(MSVC)
        target_compile_options(test_affinelib PRIVATE /W4 /utf-8)
    else()
        target_compile_options(test_affinelib PRIVATE -Wall -Wextra)
    endif()
    add_test(NAME test_affinelib COMMAND test_affinelib "${CMAKE_CURRENT_SOURCE_DIR}/tests/golden_vectors.json")

    add_executable(example_blend tests/cpp/example_blend.cpp)
    target_link_libraries(example_blend PRIVATE AffineLib::AffineLib)
    if(MSVC)
        target_compile_options(example_blend PRIVATE /W3 /O2 /utf-8)
    else()
        target_compile_options(example_blend PRIVATE -Wall -O2)
    endif()
    add_test(NAME example_blend COMMAND example_blend)
endif()

if(AFFINELIB_BUILD_PYTHON)
    cmake_minimum_required(VERSION 3.26)
    find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
    execute_process(
        COMMAND "${Python_EXECUTABLE}" -c "import nanobind, sys; sys.stdout.write(nanobind.cmake_dir())"
        OUTPUT_VARIABLE nanobind_DIR
        RESULT_VARIABLE _nb_rc
    )
    if(NOT _nb_rc EQUAL 0)
        message(FATAL_ERROR "nanobind not found via ${Python_EXECUTABLE}. Install with `pip install nanobind`.")
    endif()
    find_package(nanobind CONFIG REQUIRED)
    nanobind_add_module(_cpp python/bindings/affinelib_nb.cpp)
    target_link_libraries(_cpp PRIVATE AffineLib::AffineLib)
    target_compile_definitions(_cpp PRIVATE AFFINELIB_VERSION="${PROJECT_VERSION}")
    file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/_cpp-$<CONFIG>.path"
                  CONTENT "$<TARGET_FILE:_cpp>")
    install(TARGETS _cpp LIBRARY DESTINATION affinelib RUNTIME DESTINATION affinelib)
endif()
