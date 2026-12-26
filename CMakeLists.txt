cmake_minimum_required(VERSION 3.21)
project(REEF3D LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ── Dependency versions ───────────────────────────────────────────────────────
set(REEF3D_HYPRE_VERSION  "3.2.0")
set(REEF3D_EIGEN_VERSION  "5.0.0")

# Default build type mirrors Makefile's .DEFAULT_GOAL = release
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Release Debug Dev All)

# Non-standard build type flag sets (Dev / All)
set(CMAKE_CXX_FLAGS_DEV
  "-O3 -Wall -pedantic -Wpedantic -Wextra -Wshadow -Wcast-align -Wconversion -Wsign-conversion -Wnull-dereference -Wdouble-promotion -Wformat=2"
  CACHE STRING "Flags for Dev build" FORCE)
set(CMAKE_CXX_FLAGS_ALL "-O3 -w -g" CACHE STRING "Flags for All build" FORCE)
mark_as_advanced(CMAKE_CXX_FLAGS_DEV CMAKE_CXX_FLAGS_ALL)

# ── Git version ──────────────────────────────────────────────────────────────

find_package(Git QUIET)
if(Git_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
  execute_process(
    COMMAND ${GIT_EXECUTABLE} rev-parse --short=7 HEAD
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_COMMIT OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  execute_process(
    COMMAND ${GIT_EXECUTABLE} rev-parse --abbrev-ref HEAD
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_BRANCH OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  execute_process(
    COMMAND ${GIT_EXECUTABLE} diff --quiet --ignore-submodules HEAD --
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    RESULT_VARIABLE GIT_IS_DIRTY ERROR_QUIET)
  if(NOT GIT_IS_DIRTY EQUAL 0)
    set(GIT_VERSION "${GIT_COMMIT}-dirty")
  else()
    set(GIT_VERSION "${GIT_COMMIT}")
  endif()
else()
  set(GIT_COMMIT "unknown")
  set(GIT_BRANCH "unknown")
  set(GIT_VERSION "unknown")
endif()

# ── MPI ──────────────────────────────────────────────────────────────────────
# MPI is a system dependency; no FetchContent fallback.

find_package(MPI REQUIRED CXX)

# ── HYPRE ────────────────────────────────────────────────────────────────────
# hypre is opt-in, for benchmarking only: -DREEF3D_USE_HYPRE=ON builds the hypre solvers N 10 10-39.
# The default build has no hypre dependency; N 10 10-39 then fall back to REEFMG (N 10 1).

option(REEF3D_USE_HYPRE "Build with the hypre solvers N 10 10-39 (benchmarking only)" OFF)

if(REEF3D_USE_HYPRE)
set(HYPRE_DIR "/usr/local/hypre" CACHE PATH "HYPRE installation prefix")

find_library(_HYPRE_LIB NAMES HYPRE HINTS "${HYPRE_DIR}/lib" NO_DEFAULT_PATH)
if(_HYPRE_LIB)
  message(STATUS "Found HYPRE: ${_HYPRE_LIB}")
  add_library(HYPRE::HYPRE UNKNOWN IMPORTED)
  set_target_properties(HYPRE::HYPRE PROPERTIES
    IMPORTED_LOCATION             "${_HYPRE_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${HYPRE_DIR}/include")
else()
  message(STATUS "HYPRE not found at ${HYPRE_DIR} — downloading v${REEF3D_HYPRE_VERSION} via FetchContent")
  include(FetchContent)
  FetchContent_Declare(hypre_src
    GIT_REPOSITORY https://github.com/hypre-space/hypre.git
    GIT_TAG        v${REEF3D_HYPRE_VERSION}
    GIT_SHALLOW    ON
    SOURCE_SUBDIR  src)
  set(HYPRE_BUILD_SHARED_LIBS  OFF CACHE BOOL "" FORCE)
  set(HYPRE_ENABLE_SHARED      OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(hypre_src)
  # HYPRE's CMake exposes target "HYPRE"
  add_library(HYPRE::HYPRE ALIAS HYPRE)
endif()
else()
  message(STATUS "Building without HYPRE (default): Poisson solves with REEFMG (N 10 1); -DREEF3D_USE_HYPRE=ON to enable")
endif()

# ── Metal (REEFMG on the Apple Silicon GPU, N 16 1) ──────────────────────────
# src/reefmg_device_metal.cpp is part of every macOS build; Metal is loaded at run time, so nothing
# is linked and nothing needs to be switched on (-DREEF3D_NO_METAL leaves it out).

# ── Eigen ─────────────────────────────────────────────────────────────────────

set(EIGEN_LOCAL_DIR "${PROJECT_SOURCE_DIR}/ThirdParty/eigen-${REEF3D_EIGEN_VERSION}")

if(EXISTS "${EIGEN_LOCAL_DIR}/Eigen/Dense")
  message(STATUS "Found Eigen: ${EIGEN_LOCAL_DIR}")
  add_library(Eigen3::Eigen INTERFACE IMPORTED)
  set_target_properties(Eigen3::Eigen PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${EIGEN_LOCAL_DIR}")
else()
  find_package(Eigen3 ${REEF3D_EIGEN_VERSION} QUIET NO_MODULE)
  if(NOT TARGET Eigen3::Eigen)
    message(STATUS "Eigen not found locally — downloading ${REEF3D_EIGEN_VERSION} via FetchContent")
    include(FetchContent)
    FetchContent_Declare(Eigen3
      GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
      GIT_TAG        ${REEF3D_EIGEN_VERSION}
      GIT_SHALLOW    ON)
    set(EIGEN_BUILD_DOC   OFF CACHE BOOL "" FORCE)
    set(BUILD_TESTING     OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(Eigen3)
  endif()
endif()
# Enforce MPL2-only regardless of how Eigen was found
target_compile_definitions(Eigen3::Eigen INTERFACE EIGEN_MPL2_ONLY)

# ── Executable ───────────────────────────────────────────────────────────────

file(GLOB SOURCES CONFIGURE_DEPENDS src/*.cpp)
if(NOT REEF3D_USE_HYPRE)
  list(FILTER SOURCES EXCLUDE REGEX "/hypre_[^/]*\\.cpp$")
endif()
# REEF3D::CORAL (src/coral/<folder>/): every folder except app/ (the standalone CORAL executable)
file(GLOB_RECURSE CORAL_SOURCES CONFIGURE_DEPENDS src/coral/*.cpp)
list(FILTER CORAL_SOURCES EXCLUDE REGEX "/src/coral/app/")
list(APPEND SOURCES ${CORAL_SOURCES})
add_executable(REEF3D ${SOURCES})
# includes of CORAL start at src/ (#include"coral/core/coral_types.h")
target_include_directories(REEF3D PRIVATE ${PROJECT_SOURCE_DIR}/src)

# REEF3D::CORAL standalone executable (no fluid grid, no MPI): src/coral without reef3d/, with app/
file(GLOB_RECURSE CORAL_APP_SOURCES CONFIGURE_DEPENDS src/coral/*.cpp)
list(FILTER CORAL_APP_SOURCES EXCLUDE REGEX "/src/coral/reef3d/")
# the rocks of CORAL (src/coral/rock): the core of REEF3D::DEM, which knows no flow solver
list(APPEND CORAL_APP_SOURCES src/dem_core.cpp src/dem_core_detect.cpp src/dem_shape.cpp)
add_executable(CORAL EXCLUDE_FROM_ALL ${CORAL_APP_SOURCES})
set_target_properties(CORAL PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin")
target_include_directories(CORAL PRIVATE ${PROJECT_SOURCE_DIR}/src)
find_package(Threads REQUIRED)
target_link_libraries(CORAL PRIVATE Eigen3::Eigen Threads::Threads ${CMAKE_DL_LIBS})
target_compile_features(CORAL PRIVATE cxx_std_20)
# the library of the FMUs that CORAL <input> fmu <file> writes, beside the executable
set(CORAL_FMU_SOURCES ${CORAL_APP_SOURCES})
list(FILTER CORAL_FMU_SOURCES EXCLUDE REGEX "coral_main.cpp$")
add_library(coral_fmu SHARED EXCLUDE_FROM_ALL ${CORAL_FMU_SOURCES})
set_target_properties(coral_fmu PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin" CXX_VISIBILITY_PRESET hidden)
target_include_directories(coral_fmu PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(coral_fmu PRIVATE Eigen3::Eigen Threads::Threads ${CMAKE_DL_LIBS})
target_compile_features(coral_fmu PRIVATE cxx_std_20)

set_target_properties(REEF3D PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin")

# ── Compile definitions ───────────────────────────────────────────────────────

# The git version is printed only by driver.cpp and driver_log.cpp: defined for these two files
# alone, a new commit (re-configure) recompiles them instead of every source
set_source_files_properties(src/driver.cpp src/driver_log.cpp PROPERTIES
  COMPILE_DEFINITIONS "VERSION=\"${GIT_VERSION}\";BRANCH=\"${GIT_BRANCH}\"")

target_compile_definitions(REEF3D PRIVATE
  $<$<CONFIG:Release>:NDEBUG;EIGEN_NO_DEBUG;BUILD="release">
  $<$<CONFIG:Debug>:BUILD="debug">
  $<$<CONFIG:Dev>:BUILD="dev">
  $<$<CONFIG:All>:BUILD="all">
  $<$<BOOL:${REEF3D_USE_HYPRE}>:REEF3D_USE_HYPRE>)

# ── Compile flags ─────────────────────────────────────────────────────────────
# CMAKE_CXX_FLAGS_<CONFIG> already covers Dev/All (set above).
# Generator expressions handle Release and Debug overrides.

# Release LTO: clang uses ThinLTO (parallel, and incremental with the cache on macOS); full LTO
# (-flto with clang) runs single-threaded over all objects on every link. GCC: -flto=auto.
option(REEF3D_USE_LTO "Link-time optimisation in Release" ON)
set(_lto_clang "$<AND:$<CONFIG:Release>,$<BOOL:${REEF3D_USE_LTO}>,$<CXX_COMPILER_ID:Clang,AppleClang>>")
set(_lto_gnu   "$<AND:$<CONFIG:Release>,$<BOOL:${REEF3D_USE_LTO}>,$<NOT:$<CXX_COMPILER_ID:Clang,AppleClang>>>")

target_compile_options(REEF3D PRIVATE
  $<$<CONFIG:Release>:-O3;-march=native;-w>
  $<${_lto_clang}:-flto=thin>
  $<${_lto_gnu}:-flto=auto>
  $<$<CONFIG:Debug>:-O0;-g;-g3;-Wall>)

target_link_options(REEF3D PRIVATE
  $<${_lto_clang}:-flto=thin>
  $<${_lto_gnu}:-flto=auto>)
if(APPLE)
  target_link_options(REEF3D PRIVATE
    $<${_lto_clang}:-Wl,-cache_path_lto,${CMAKE_BINARY_DIR}/lto-cache>)
endif()

# ── Precompiled header ───────────────────────────────────────────────────────
# Standard library, MPI and Eigen (src/reef3d_pch.h): parsing them is ~80% of the compile time
# of a typical source without it.
option(REEF3D_USE_PCH "Precompiled header src/reef3d_pch.h" ON)
if(REEF3D_USE_PCH)
  target_precompile_headers(REEF3D PRIVATE ${PROJECT_SOURCE_DIR}/src/reef3d_pch.h)
  # own language flags (-fopenmp-simd, -fno-math-errno): these cannot use the shared PCH
  set_source_files_properties(src/wave_lib_irregular_1st.cpp src/wave_lib_irregular_2nd_a.cpp
    src/wave_lib_irregular_2nd_b.cpp PROPERTIES SKIP_PRECOMPILE_HEADERS ON)
endif()

# ── Link libraries ────────────────────────────────────────────────────────────

# zlib: the LAGOON store output (P 18) compresses its chunks with gzip, in a thread
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)

target_link_libraries(REEF3D PRIVATE
  MPI::MPI_CXX
  ZLIB::ZLIB
  Threads::Threads
  $<$<BOOL:${REEF3D_USE_HYPRE}>:HYPRE::HYPRE>
  Eigen3::Eigen
  ${CMAKE_DL_LIBS})   # dlopen of user PTO controllers (CORAL pto ... user <library>)

# ── OpenMP threads for the FEM solid (Z 30) ──────────────────────────────────
# On by default when the compiler supports OpenMP; without it the solid runs on one
# thread per MPI rank. Apple clang: brew install libomp (found with brew --prefix libomp).
option(REEF3D_USE_OPENMP "OpenMP threads for the FEM solid" ON)
if(REEF3D_USE_OPENMP)
  if(APPLE AND NOT OpenMP_ROOT AND NOT DEFINED ENV{OpenMP_ROOT})
    execute_process(COMMAND brew --prefix libomp
      OUTPUT_VARIABLE _libomp_prefix OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(_libomp_prefix AND EXISTS "${_libomp_prefix}")
      set(OpenMP_ROOT "${_libomp_prefix}")
    endif()
  endif()
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(REEF3D PRIVATE OpenMP::OpenMP_CXX)
    message(STATUS "OpenMP ${OpenMP_CXX_VERSION}: threads for the FEM solid")
  else()
    message(STATUS "OpenMP not found: the FEM solid runs on one thread per MPI rank")
  endif()
endif()

# ── Vectorised libm for irregular-wave generation (glibc libmvec) ──────────────
# wave_lib_irregular_1st sums sin/cos/cosh over all spectral components for every
# relaxation-zone cell each step; with libmvec this is ~4.5x faster.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  set_source_files_properties(src/wave_lib_irregular_1st.cpp PROPERTIES
    COMPILE_OPTIONS "-fopenmp-simd;-fno-math-errno"
    COMPILE_DEFINITIONS "REEF3D_SIMD_MATH")
  target_link_libraries(REEF3D PRIVATE mvec)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set_source_files_properties(src/wave_lib_irregular_1st.cpp PROPERTIES
    COMPILE_OPTIONS "-fopenmp-simd")
endif()

# SIMD reductions over the second-order irregular-wave terms (#pragma omp simd)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set_source_files_properties(src/wave_lib_irregular_2nd_a.cpp src/wave_lib_irregular_2nd_b.cpp PROPERTIES
    COMPILE_OPTIONS "-fopenmp-simd")
endif()
