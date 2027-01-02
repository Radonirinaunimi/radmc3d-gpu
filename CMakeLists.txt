# =============================================================================
#  RADMC-3D: CMake build
#
#  Builds the `radmc3d` executable. Defaults: Release (-O2), OpenMP on.
#
#  Quick start:
#     cmake -S . -B build                 # configure (Release, OpenMP on)
#     cmake --build build -j              # build -> build/radmc3d
#     cmake --install build --prefix ~    # optional: installs ~/bin/radmc3d
#                                         # and ~/bin/python/radmc3d_tools
#
#  Options (pass as -D<name>=<value>):
#     RADMC_OPENMP        ON   Build the OpenMP-parallel version (-fopenmp).
#     RADMC_BOUNDS_CHECK  OFF  Enable runtime array bounds checking.
#     RADMC_CUDA          OFF  Build the engine's CUDA backend (CUDA toolkit).
#     RADMC_MPI           OFF  Run on several MPI ranks (mpirun -n N radmc3d),
#                              one per GPU of a node. Keep a build without
#                              it for many separate runs: an MPI build pays
#                              MPI's start-up (up to ~2 s) at every start.
#     RADMC_FMA           ON   Fuse multiply-adds (faster). OFF by default
#                              with BUILD_TESTING: the engine (CPU and GPU)
#                              then matches the Fortran code bitwise. FMA
#                              rounds differently, GCC fuses differently in
#                              Fortran and C++, and it can change the face a
#                              ray crosses at a cell corner. OFF also keeps
#                              gfortran from vectorizing loops: GCC >= 15
#                              then calls glibc's vector exp/pow/sin/cos,
#                              which round differently from the scalar ones.
#     RADMC_USERDEF_FILE  src/userdef_module.f90
#                              userdef_module.f90 to compile in. Point it to a
#                              model directory's own file, e.g.
#                              -DRADMC_USERDEF_FILE=$PWD/userdef_module.f90
#     RADMC_USERDEF_DEVICE (none) A C++ header defining the device hook
#                              radmc_userdef_levelpop (lines_mode -2 with
#                              populations that depend on the position
#                              inside a cell; see radmc_engine.h)
#     BUILD_TESTING       OFF  Also build the C++ unit tests (downloads
#                              Catch2); run them with ctest --test-dir build
# =============================================================================
cmake_minimum_required(VERSION 3.24)

# -O2 in Release builds (the level RADMC-3D has always been built and validated
# with) instead of CMake's default -O3. Set before project() so it seeds the
# cache; a value given on the command line still takes precedence.
set(CMAKE_Fortran_FLAGS_RELEASE "-O2" CACHE STRING
    "Fortran compiler flags for Release builds")

# macOS: compile the C++ engine with the g++ of the GCC that gfortran comes
# from (Homebrew), not Apple Clang: mixing their C++ runtimes breaks C++
# exceptions in radmc3d, and Apple Clang has no OpenMP. Set CXX to override.
if(APPLE AND NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
  find_program(_radmc_gfortran gfortran)
  if(_radmc_gfortran)
    file(REAL_PATH "${_radmc_gfortran}" _radmc_gfortran)
    string(REGEX REPLACE "gfortran(-[0-9]+)?$" "g++\\1" _radmc_gxx
           "${_radmc_gfortran}")
    if(EXISTS "${_radmc_gxx}")
      set(CMAKE_CXX_COMPILER "${_radmc_gxx}")
    endif()
  endif()
endif()

project(RADMC3D
  VERSION 2.0
  DESCRIPTION "RADMC-3D: 3-D radiative transfer code"
  HOMEPAGE_URL "https://github.com/dullemond/radmc3d-2.0"
  LANGUAGES Fortran CXX)

# Default to Release (-O2), unless the user chose otherwise
# or uses a multi-config generator.
get_property(_radmc_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT _radmc_multi_config AND NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
               Debug Release RelWithDebInfo MinSizeRel)
endif()

# -----------------------------------------------------------------------------
#  Options
# -----------------------------------------------------------------------------
option(RADMC_OPENMP       "Build the OpenMP-parallel version of RADMC-3D" ON)
option(RADMC_BOUNDS_CHECK "Enable runtime array bounds checking"          OFF)
option(RADMC_CUDA         "Build the CUDA backend of the engine"          OFF)
option(RADMC_MPI          "Run on several MPI ranks, one per GPU"         OFF)
if(BUILD_TESTING)
  option(RADMC_FMA "Fuse multiply-adds" OFF)
else()
  option(RADMC_FMA "Fuse multiply-adds" ON)
endif()
if(NOT RADMC_FMA)
  add_compile_options(
    $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-ffp-contract=off>
    $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-fno-tree-loop-vectorize>
    $<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-ffp-contract=off>
    $<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>
    $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-ffp-contract=off>)
endif()
set(RADMC_USERDEF_FILE "${PROJECT_SOURCE_DIR}/src/userdef_module.f90" CACHE FILEPATH
    "userdef_module.f90 to compile into radmc3d (model-specific user hooks)")

get_filename_component(_radmc_userdef "${RADMC_USERDEF_FILE}" ABSOLUTE
                       BASE_DIR "${CMAKE_CURRENT_BINARY_DIR}")
if(NOT EXISTS "${_radmc_userdef}")
  message(FATAL_ERROR "RADMC_USERDEF_FILE does not exist: ${_radmc_userdef}")
endif()
set(RADMC_USERDEF_DEVICE "" CACHE FILEPATH
    "C++ header with the device hook radmc_userdef_levelpop (empty: none)")
if(RADMC_USERDEF_DEVICE)
  get_filename_component(_radmc_userdef_device "${RADMC_USERDEF_DEVICE}"
                         ABSOLUTE BASE_DIR "${CMAKE_CURRENT_BINARY_DIR}")
  if(NOT EXISTS "${_radmc_userdef_device}")
    message(FATAL_ERROR "RADMC_USERDEF_DEVICE does not exist: ${_radmc_userdef_device}")
  endif()
endif()

# -----------------------------------------------------------------------------
#  Sources: all of src/ except diffusion_module.f90 and lambdaoper_module.f90,
#  which have never been part of the radmc3d build. Module build order is
#  derived automatically by CMake's Fortran dependency scanning.
# -----------------------------------------------------------------------------
set(RADMC_FORTRAN_SOURCES
  src/rtglobal_module.f90
  src/montecarlo_module.f90
  src/dust_module.f90
  src/quantum_module.f90
  src/mathroutines_module.f90
  src/ioput_module.f90
  src/stars_module.f90
  src/amr_module.f90
  src/amrray_module.f90
  src/constants_module.f90
  src/camera_module.f90
  src/lines_module.f90
  src/namelist_module.f90
  src/gascontinuum_module.f90
  src/polarization_module.f90
  src/sources_module.f90
  src/bridge/engine_bridge.f90
  src/bridge/export_fields.f90
  src/bridge/export_dust.f90
  src/bridge/export_sources.f90
  src/bridge/export_emission.f90
  src/bridge/export_align.f90
  src/bridge/export_scat.f90
  src/bridge/export_rays.f90
  src/bridge/export_lines.f90
  src/bridge/engine_mono.f90
  src/bridge/engine_image.f90
  src/bridge/farm.f90
)

# The modules are compiled once into radmc_fortran, which radmc3d (main.f90)
# and the cross-check tests (tests/xcheck) link.
add_library(radmc_fortran OBJECT ${RADMC_FORTRAN_SOURCES} "${_radmc_userdef}")
add_executable(radmc3d src/main.f90)
target_link_libraries(radmc3d PRIVATE radmc_fortran)

# Fortran_PREPROCESS OFF: the sources use no C-preprocessor directives and
# have never been run through cpp; without this, the Ninja generator would
# pass every .f90 file through `-cpp`.
set_target_properties(radmc_fortran radmc3d PROPERTIES
  Fortran_PREPROCESS OFF
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran_modules"
  RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

if(RADMC_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS Fortran)
  target_link_libraries(radmc_fortran PUBLIC OpenMP::OpenMP_Fortran)
endif()

if(RADMC_BOUNDS_CHECK)
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(radmc_fortran PUBLIC -fbounds-check)
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^(Intel|IntelLLVM)$")
    target_compile_options(radmc_fortran PUBLIC -check bounds)
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^(NVHPC|PGI)$")
    target_compile_options(radmc_fortran PUBLIC -Mbounds)
  else()
    message(WARNING "RADMC_BOUNDS_CHECK: unknown flag for compiler "
                    "${CMAKE_Fortran_COMPILER_ID}; option ignored")
  endif()
endif()

# -----------------------------------------------------------------------------
#  C++ engine, linked into radmc3d, and its unit tests
# -----------------------------------------------------------------------------
add_library(radmc_engine STATIC engine/src/capi.cpp)
target_include_directories(radmc_engine PUBLIC engine/include)
target_compile_features(radmc_engine PUBLIC cxx_std_20)
if(RADMC_USERDEF_DEVICE)
  target_compile_definitions(radmc_engine PUBLIC
    "RADMC_USERDEF_DEVICE_HEADER=\"${_radmc_userdef_device}\"")
endif()
target_link_libraries(radmc_fortran PUBLIC radmc_engine)
if(RADMC_CUDA)
  # Ampere to Blackwell (A100, RTX 30xx/40xx, H100, B200, RTX 50xx)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES 80 86 89 90 100 120)
  endif()
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  # The engine's kernels: the same code as on the host, compiled by nvcc
  set_source_files_properties(engine/src/capi.cpp PROPERTIES LANGUAGE CUDA)
  set_target_properties(radmc_engine PROPERTIES
                        CUDA_ARCHITECTURES "${CMAKE_CUDA_ARCHITECTURES}")
  target_link_libraries(radmc_engine PUBLIC CUDA::cudart)
  target_compile_definitions(radmc_engine PUBLIC RADMC_CUDA)
  target_compile_features(radmc_engine PUBLIC cuda_std_20)
  target_compile_options(radmc_engine PUBLIC
    $<$<COMPILE_LANGUAGE:CUDA>:--extended-lambda>)
endif()
# MPI lives in the engine; the Fortran code reaches it through the bridge
if(RADMC_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
  target_link_libraries(radmc_engine PUBLIC MPI::MPI_CXX)
  target_compile_definitions(radmc_engine PUBLIC RADMC_MPI)
endif()
# OpenMP for the engine's host loops. Apple Clang has none: they run serially.
if(RADMC_OPENMP)
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(radmc_engine PUBLIC OpenMP::OpenMP_CXX)
    target_compile_options(radmc_engine PUBLIC
      $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=${OpenMP_CXX_FLAGS}>)
  endif()
endif()
if(NOT OpenMP_CXX_FOUND) # serial: the omp pragmas are ignored on purpose
  target_compile_options(radmc_engine PUBLIC
    $<$<COMPILE_LANGUAGE:CXX>:-Wno-unknown-pragmas>
    $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-Wno-unknown-pragmas>)
endif()

if(BUILD_TESTING)
  enable_testing()
  include(FetchContent)
  FetchContent_Declare(Catch2
    URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.16.1.tar.gz
    URL_HASH SHA256=d16bd1b8b2364918bd472cb216394acb93bde6784890df0d91bccfb3f28d777d)
  FetchContent_MakeAvailable(Catch2)
  add_executable(unit_tests tests/unit/test_core.cpp tests/unit/test_philox.cpp
                            tests/unit/test_buffer.cpp tests/unit/test_launch.cpp
                            tests/unit/test_grid.cpp tests/unit/test_field.cpp
                            tests/unit/test_sample.cpp
                            tests/unit/test_polarization.cpp
                            tests/unit/test_formal.cpp)
  if(RADMC_CUDA)
    set_source_files_properties(tests/unit/test_launch.cpp PROPERTIES
                                LANGUAGE CUDA)
  endif()
  target_link_libraries(unit_tests PRIVATE radmc_engine Catch2::Catch2WithMain)
  add_test(NAME unit_tests COMMAND unit_tests)
  # Run in a model directory by tests/regression/test_xcheck.py
  foreach(x grid fields dust sources emission align rays sphere sample emit mono thermal
          formal lines voigt)
    add_executable(xcheck_${x} tests/xcheck/xcheck_${x}.f90
                               tests/xcheck/xcheck.cpp)
    target_include_directories(xcheck_${x} PRIVATE engine/src)
    target_link_libraries(xcheck_${x} PRIVATE radmc_fortran)
    set_target_properties(xcheck_${x} PROPERTIES Fortran_PREPROCESS OFF
      Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fortran_modules")
  endforeach()
endif()

# -----------------------------------------------------------------------------
#  Install: radmc3d into <prefix>/bin, and the small Python tools into
#  <prefix>/bin/python/radmc3d_tools, so that with --prefix ~ the manual's
#  PYTHONPATH=$HOME/bin/python works.
# -----------------------------------------------------------------------------
include(GNUInstallDirs)
install(TARGETS radmc3d RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY python/radmc3d_tools
        DESTINATION ${CMAKE_INSTALL_BINDIR}/python
        PATTERN "__pycache__" EXCLUDE
        PATTERN "*.pyc" EXCLUDE)

# -----------------------------------------------------------------------------
#  Summary
# -----------------------------------------------------------------------------
message(STATUS "RADMC-3D configuration:")
message(STATUS "  Fortran compiler    : ${CMAKE_Fortran_COMPILER_ID} ${CMAKE_Fortran_COMPILER_VERSION}")
message(STATUS "  C++ compiler        : ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
message(STATUS "  Build type          : ${CMAKE_BUILD_TYPE}")
message(STATUS "  RADMC_OPENMP        : ${RADMC_OPENMP}")
message(STATUS "  RADMC_BOUNDS_CHECK  : ${RADMC_BOUNDS_CHECK}")
message(STATUS "  RADMC_CUDA          : ${RADMC_CUDA} ${CMAKE_CUDA_ARCHITECTURES}")
message(STATUS "  RADMC_FMA           : ${RADMC_FMA}")
message(STATUS "  RADMC_MPI           : ${RADMC_MPI} ${MPI_CXX_VERSION}")
message(STATUS "  Engine host OpenMP  : ${OpenMP_CXX_FOUND}")
message(STATUS "  RADMC_USERDEF_FILE  : ${_radmc_userdef}")
message(STATUS "  RADMC_USERDEF_DEVICE: ${RADMC_USERDEF_DEVICE}")
