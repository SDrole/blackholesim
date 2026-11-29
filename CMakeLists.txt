cmake_minimum_required(VERSION 3.18)
project(blackholesim LANGUAGES CXX)
include(CTest)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Release build by default; the optimisations are essential for rendering.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# --- Backend GPU (CUDA) ------------------------------------------------------
# Enabled automatically when a CUDA compiler (nvcc) is available. On a machine
# without CUDA, such as a Windows box with no toolkit, rendering stays pure CPU.
option(BHSIM_CUDA "Construire le moteur de rendu GPU (CUDA) si nvcc est présent" ON)
include(CheckLanguage)
set(BHSIM_USE_CUDA OFF)
if(BHSIM_CUDA)
  check_language(CUDA)
  if(CMAKE_CUDA_COMPILER)
    enable_language(CUDA)
    set(BHSIM_USE_CUDA ON)
    message(STATUS "CUDA activé : ${CMAKE_CUDA_COMPILER}")
  else()
    message(STATUS "CUDA demandé mais nvcc introuvable : rendu CPU uniquement.")
  endif()
endif()

set(BHSIM_SOURCES
  src/main.cpp
  src/Vec3.cpp
  src/Metric.cpp
  src/Geodesic.cpp
  src/Integrator.cpp
  src/Camera.cpp
  src/Renderer.cpp
  src/Image.cpp
)
if(BHSIM_USE_CUDA)
  list(APPEND BHSIM_SOURCES src/cuda/Renderer.cu)
endif()

add_executable(blackholesim ${BHSIM_SOURCES})
target_include_directories(blackholesim PRIVATE src)

if(BHSIM_USE_CUDA)
  target_compile_definitions(blackholesim PRIVATE BHSIM_CUDA)
  # A100 (PCIe or SXM, same GA100 die) = Ampere = sm_80. For another GPU:
  # RTX 3090->86, RTX 4090->89, H100->90.
  set_target_properties(blackholesim PROPERTIES
    CUDA_ARCHITECTURES "80"
    CUDA_STANDARD 17
    CUDA_STANDARD_REQUIRED ON)
  # Device lambdas allowed; NO -use_fast_math, since exact FP64 preserves Carter.
  target_compile_options(blackholesim PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr>)
endif()

# Warnings and fast maths: applied ONLY to C++, not to CUDA device code, which
# is kept in exact IEEE arithmetic. The optimisation level (/O2, -O3) comes from
# the build type (Release).
if(MSVC)
  target_compile_options(blackholesim PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/W4 /fp:fast /EHsc /arch:AVX2>)
else()
  target_compile_options(blackholesim PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -ffast-math -mavx2 -mfma>)
endif()

# --- GRMHD solver, a SEPARATE executable from the ray tracer -----------------
# Deliberately decoupled architecture:
#   grmhd_tests / solver  ->  snapshots  ->  blackholesim (ray tracer)
# The solver knows nothing of the rendering engine and vice versa, so each can
# be validated on its own. See docs/ROADMAP_5_AXES.md (axis 5).
add_executable(grmhd_tests
  grmhd/KerrSchild.cpp
  grmhd/tests_s1.cpp
)
target_include_directories(grmhd_tests PRIVATE grmhd)
set_target_properties(grmhd_tests PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON)
if(MSVC)
  # NO /fp:fast here: the validation tests measure deviations at machine
  # precision, and aggressive floating-point optimisations would corrupt the
  # verdict.
  target_compile_options(grmhd_tests PRIVATE /W4 /EHsc)
else()
  target_compile_options(grmhd_tests PRIVATE -Wall -Wextra)
endif()

# S2: primitives <-> conserved variables, pure relativistic hydrodynamics.
add_executable(grmhd_s2_tests
  grmhd/Fluid.cpp
  grmhd/tests_s2.cpp
)
target_include_directories(grmhd_s2_tests PRIVATE grmhd)
set_target_properties(grmhd_s2_tests PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON)
if(MSVC)
  target_compile_options(grmhd_s2_tests PRIVATE /W4 /EHsc)
else()
  target_compile_options(grmhd_s2_tests PRIVATE -Wall -Wextra)
endif()

# --- PORTABLE HDF5 detection -------------------------------------------------
# No hard-coded user path: the repository must configure on a local Windows box
# as well as on a Linux or A100 machine.
#   1. standard find_package, which covers Linux system installs (apt, yum),
#      HPC modules, and Windows when HDF5_ROOT is supplied;
#   2. failing that, hints derived from the ENVIRONMENT (CONDA_PREFIX, or the
#      directory of the python found on PATH) -- never from a user name.
#   3. an explicit override is always available: -DHDF5_ROOT=/path
# If HDF5 is still not found the target still builds, without the serialisation
# tests (BHSIM_HAVE_HDF5 left undefined): the whole project is not blocked on an
# optional dependency.
find_package(HDF5 QUIET COMPONENTS C)

if(NOT HDF5_FOUND)
  set(_bhsim_hdf5_hints "")
  if(DEFINED ENV{CONDA_PREFIX})
    list(APPEND _bhsim_hdf5_hints "$ENV{CONDA_PREFIX}" "$ENV{CONDA_PREFIX}/Library")
  endif()
  find_program(_bhsim_python NAMES python python3)
  if(_bhsim_python)
    get_filename_component(_bhsim_pydir "${_bhsim_python}" DIRECTORY)
    list(APPEND _bhsim_hdf5_hints "${_bhsim_pydir}" "${_bhsim_pydir}/Library")
    get_filename_component(_bhsim_pyroot "${_bhsim_pydir}" DIRECTORY)
    list(APPEND _bhsim_hdf5_hints "${_bhsim_pyroot}" "${_bhsim_pyroot}/Library")
  endif()

  find_path(BHSIM_HDF5_INCLUDE_DIR hdf5.h
            HINTS ${_bhsim_hdf5_hints} PATH_SUFFIXES include)
  find_library(BHSIM_HDF5_LIBRARY NAMES hdf5 libhdf5
               HINTS ${_bhsim_hdf5_hints} PATH_SUFFIXES lib)
  if(BHSIM_HDF5_INCLUDE_DIR AND BHSIM_HDF5_LIBRARY)
    set(HDF5_FOUND TRUE)
    set(HDF5_INCLUDE_DIRS "${BHSIM_HDF5_INCLUDE_DIR}")
    set(HDF5_C_LIBRARIES  "${BHSIM_HDF5_LIBRARY}")
    message(STATUS "HDF5 trouvé via l'environnement : ${BHSIM_HDF5_LIBRARY}")
  endif()
endif()

if(HDF5_FOUND)
  message(STATUS "HDF5 activé : tests de sérialisation S3 inclus.")
else()
  message(WARNING "HDF5 introuvable : les tests de sérialisation S3 seront ignorés. "
                  "Passer -DHDF5_ROOT=<prefix> pour l'activer.")
endif()

# S3: flat-space 1D SRHD solver, exact Riemann oracle, and HDF5.
add_executable(grmhd_s3_tests
  grmhd/Fluid.cpp
  grmhd/Flux.cpp
  grmhd/Riemann.cpp
  grmhd/Solver1D.cpp
  grmhd/ExactRiemannSRHD.cpp
  grmhd/Hdf5Writer.cpp
  grmhd/tests_s3.cpp
)
target_include_directories(grmhd_s3_tests PRIVATE grmhd)
if(HDF5_FOUND)
  target_include_directories(grmhd_s3_tests PRIVATE ${HDF5_INCLUDE_DIRS})
  target_link_libraries(grmhd_s3_tests PRIVATE ${HDF5_C_LIBRARIES})
  target_compile_definitions(grmhd_s3_tests PRIVATE BHSIM_HAVE_HDF5)
  # On Windows the packaged (conda) HDF5 is a DLL: without this define the
  # global variables (H5T_NATIVE_DOUBLE_g and friends) are not dllimport and
  # linking fails. Harmless elsewhere.
  if(WIN32)
    target_compile_definitions(grmhd_s3_tests PRIVATE H5_BUILT_AS_DYNAMIC_LIB)
  endif()
endif()
set_target_properties(grmhd_s3_tests PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON)
if(MSVC)
  target_compile_options(grmhd_s3_tests PRIVATE /W4 /EHsc /D_USE_MATH_DEFINES)
else()
  target_compile_options(grmhd_s3_tests PRIVATE -Wall -Wextra)
endif()

# S1 consolidation: check of the differentiation scheme (complex step) and
# cross-validation against the ray tracer's Boyer-Lindquist engine, used as an
# INDEPENDENT ORACLE, already validated in production by Carter conservation.
# Hence the link against src/Metric.cpp and src/Geodesic.cpp.
add_executable(grmhd_s1_consolidation
  grmhd/KerrSchild.cpp
  grmhd/tests_s1_consolidation.cpp
  src/Metric.cpp
  src/Geodesic.cpp
)
target_include_directories(grmhd_s1_consolidation PRIVATE grmhd src)
set_target_properties(grmhd_s1_consolidation PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON)
if(MSVC)
  target_compile_options(grmhd_s1_consolidation PRIVATE /W4 /EHsc)
else()
  target_compile_options(grmhd_s1_consolidation PRIVATE -Wall -Wextra)
endif()

# S4: spherical GRHD evolution and Bondi-Michel validation.
add_library(grmhd_radial STATIC
  grmhd/KerrSchild.cpp
  grmhd/Fluid.cpp
  grmhd/Flux.cpp
  grmhd/Riemann.cpp
  grmhd/RadialGRHD.cpp
)
target_include_directories(grmhd_radial PUBLIC grmhd)
add_executable(grmhd_s4_bondi grmhd/tests_s4_bondi.cpp)
target_link_libraries(grmhd_s4_bondi PRIVATE grmhd_radial)
add_library(grmhd_axis STATIC grmhd/AxisGRHD.cpp)
target_link_libraries(grmhd_axis PUBLIC grmhd_radial)
add_executable(grmhd_s4_torus grmhd/tests_s4_torus.cpp)
target_link_libraries(grmhd_s4_torus PRIVATE grmhd_axis)
add_library(grmhd_magnetic STATIC grmhd/MagneticFluid.cpp grmhd/FiniteVolumeMHD.cpp grmhd/KerrMHDPoint.cpp grmhd/MHDLimits.cpp)
target_link_libraries(grmhd_magnetic PUBLIC grmhd_radial)
add_executable(grmhd_s5_magnetic grmhd/tests_s5_magnetic.cpp)
target_link_libraries(grmhd_s5_magnetic PRIVATE grmhd_magnetic)
add_executable(grmhd_s5_evolution grmhd/tests_s5_evolution.cpp)
target_link_libraries(grmhd_s5_evolution PRIVATE grmhd_magnetic)
add_executable(grmhd_s5_fans grmhd/tests_s5_fans.cpp)
add_executable(grmhd_s5_kerr grmhd/tests_s5_kerr.cpp)
add_executable(grmhd_s6_limits grmhd/tests_s6.cpp)
add_executable(grmhd_s6_ring grmhd/tests_s6_ring.cpp)
target_link_libraries(grmhd_s6_ring PRIVATE grmhd_magnetic)
add_executable(grmhd_s7_loop grmhd/tests_s7_loop.cpp)
add_executable(grmhd_s7_mri_column grmhd/tests_s7_mri_column.cpp)
target_link_libraries(grmhd_s7_mri_column PRIVATE grmhd_magnetic)
add_executable(grmhd_s7_mri_torus grmhd/tests_s7_mri_torus.cpp)
target_link_libraries(grmhd_s7_mri_torus PRIVATE grmhd_magnetic)
target_link_libraries(grmhd_s7_loop PRIVATE grmhd_magnetic)
target_link_libraries(grmhd_s6_limits PRIVATE grmhd_magnetic)
target_link_libraries(grmhd_s5_kerr PRIVATE grmhd_magnetic)
target_link_libraries(grmhd_s5_fans PRIVATE grmhd_magnetic)
foreach(target grmhd_radial grmhd_s4_bondi grmhd_axis grmhd_s4_torus grmhd_magnetic grmhd_s5_magnetic
               grmhd_s5_evolution grmhd_s5_fans grmhd_s5_kerr grmhd_s6_limits grmhd_s6_ring grmhd_s7_loop
               grmhd_s7_mri_column grmhd_s7_mri_torus)
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4 /EHsc)
  else()
    target_compile_options(${target} PRIVATE -Wall -Wextra)
  endif()
endforeach()

if(BUILD_TESTING)
  foreach(target grmhd_tests grmhd_s1_consolidation grmhd_s2_tests grmhd_s3_tests grmhd_s4_bondi
                 grmhd_s4_torus grmhd_s5_magnetic grmhd_s5_evolution grmhd_s5_fans grmhd_s5_kerr
                 grmhd_s6_limits grmhd_s6_ring grmhd_s7_loop grmhd_s7_mri_column
                 grmhd_s7_mri_torus)
    target_sources(${target} PRIVATE grmhd/LiveOutput.cpp)
  endforeach()
  add_test(NAME grmhd_s1 COMMAND grmhd_tests)
  add_test(NAME grmhd_s1_consolidation COMMAND grmhd_s1_consolidation)
  add_test(NAME grmhd_s2 COMMAND grmhd_s2_tests)
  add_test(NAME grmhd_s3 COMMAND grmhd_s3_tests)
  add_test(NAME grmhd_s4_bondi COMMAND grmhd_s4_bondi)
  add_test(NAME grmhd_s4_bondi_counter_control COMMAND grmhd_s4_bondi --counter-control)
  add_test(NAME grmhd_s4_torus COMMAND grmhd_s4_torus)
  add_test(NAME grmhd_s4_torus_counter_control COMMAND grmhd_s4_torus --control)
  add_test(NAME grmhd_s5_magnetic COMMAND grmhd_s5_magnetic "${CMAKE_CURRENT_SOURCE_DIR}/grmhd/magnetic_reference.dat")
  add_test(NAME grmhd_s5_ct COMMAND grmhd_s5_evolution ct)
  add_test(NAME grmhd_s5_shocks COMMAND grmhd_s5_evolution shocks)
  add_test(NAME grmhd_s5_fans COMMAND grmhd_s5_fans)
  add_test(NAME grmhd_s5_kerr COMMAND grmhd_s5_kerr)
  add_test(NAME grmhd_s6_limits COMMAND grmhd_s6_limits)
  add_test(NAME grmhd_s6_ring COMMAND grmhd_s6_ring)
  add_test(NAME grmhd_s7_loop_smoke COMMAND grmhd_s7_loop 48 0.125 --compare)
  add_test(NAME grmhd_s7_repair_control COMMAND grmhd_s7_loop 48 0.125 --repair-control)
  add_test(NAME grmhd_s7_mri_column COMMAND grmhd_s7_mri_column)
  add_test(NAME grmhd_s7_mri_torus COMMAND grmhd_s7_mri_torus --time 90)
  add_test(NAME grmhd_s7_mri_cutoff COMMAND grmhd_s7_mri_torus --kappa 2.4 --time 90)
endif()

# CPU parallelisation (OpenMP), optional: the renderer and the GRMHD finite
# volume solver. The solver gives identical results with and without it, and at
# any thread count, so this stays a pure performance switch.
find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
  target_link_libraries(blackholesim PRIVATE OpenMP::OpenMP_CXX)
  target_link_libraries(grmhd_magnetic PUBLIC OpenMP::OpenMP_CXX)
  message(STATUS "OpenMP activé (rendu CPU multi-thread).")
else()
  message(STATUS "OpenMP non trouvé : rendu CPU mono-thread.")
endif()
