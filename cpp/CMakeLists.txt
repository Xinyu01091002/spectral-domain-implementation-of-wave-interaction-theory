cmake_minimum_required(VERSION 3.18)

project(mf12_cpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(MF12_ENABLE_FFTW "Enable the FFTW backend (disable explicitly to use the internal fallback)" ON)
option(MF12_ENABLE_FFTW_THREADS "Use FFTW's threaded planner when the linked library provides it" ON)
option(MF12_ENABLE_OPENMP "Enable OpenMP for hotspot parallelization when available" OFF)
set(MF12_FFTW_ROOT "C:/tools/fftw3-mingw-dll" CACHE PATH "Optional local FFTW installation root")

set(MF12_FFTW_TARGET "")
if(MF12_ENABLE_FFTW)
  # Prefer an exported package target, including vcpkg's MSVC-compatible
  # FFTW3::fftw3 target.  The manual-root path remains available for simple
  # MinGW or locally installed layouts that do not ship a package config.
  find_package(FFTW3 CONFIG QUIET)
  if(TARGET FFTW3::fftw3)
    set(MF12_FFTW_TARGET FFTW3::fftw3)
  else()
    find_path(
      MF12_FFTW_INCLUDE_DIR
      NAMES fftw3.h
      HINTS
        "${MF12_FFTW_ROOT}/include"
    )
    find_library(
      MF12_FFTW_LIBRARY
      NAMES fftw3 libfftw3 libfftw3-3
      HINTS
        "${MF12_FFTW_ROOT}/lib"
    )
    find_file(
      MF12_FFTW_DLL
      NAMES fftw3.dll libfftw3-3.dll fftw3-3.dll
      HINTS
        "${MF12_FFTW_ROOT}/bin"
    )
    if(MF12_FFTW_INCLUDE_DIR AND MF12_FFTW_LIBRARY)
      if(WIN32 AND MF12_FFTW_DLL)
        add_library(MF12::fftw3 SHARED IMPORTED)
        set_target_properties(
          MF12::fftw3
          PROPERTIES
            IMPORTED_IMPLIB "${MF12_FFTW_LIBRARY}"
            IMPORTED_LOCATION "${MF12_FFTW_DLL}"
            INTERFACE_INCLUDE_DIRECTORIES "${MF12_FFTW_INCLUDE_DIR}"
        )
      else()
        add_library(MF12::fftw3 UNKNOWN IMPORTED)
        set_target_properties(
          MF12::fftw3
          PROPERTIES
            IMPORTED_LOCATION "${MF12_FFTW_LIBRARY}"
            INTERFACE_INCLUDE_DIRECTORIES "${MF12_FFTW_INCLUDE_DIR}"
        )
      endif()
      set(MF12_FFTW_TARGET MF12::fftw3)
    endif()
  endif()

  if(NOT MF12_FFTW_TARGET)
    message(FATAL_ERROR
      "MF12_ENABLE_FFTW=ON, but no compatible FFTW3 library was found. "
      "Install FFTW3 (for MSVC, vcpkg install fftw3:x64-windows and pass "
      "the vcpkg toolchain), set MF12_FFTW_ROOT, or configure with "
      "-DMF12_ENABLE_FFTW=OFF to use the internal fallback."
    )
  endif()
endif()
if(MF12_ENABLE_OPENMP)
  find_package(OpenMP QUIET)
endif()

add_executable(
  mf12_cpp
  src/case_io.cpp
  src/compare.cpp
  src/main.cpp
  src/result_io.cpp
  src/spectral.cpp
)

target_include_directories(mf12_cpp PRIVATE include)

if(MF12_ENABLE_FFTW)
  target_link_libraries(mf12_cpp PRIVATE ${MF12_FFTW_TARGET})
  target_compile_definitions(mf12_cpp PRIVATE MF12_HAVE_FFTW=1)

  if(MF12_ENABLE_FFTW_THREADS)
    include(CheckCXXSourceCompiles)
    find_library(
      MF12_FFTW_THREADS_LIBRARY
      NAMES fftw3_threads fftw3_omp
      HINTS "${MF12_FFTW_ROOT}/lib"
    )
    set(CMAKE_REQUIRED_LIBRARIES ${MF12_FFTW_TARGET})
    if(MF12_FFTW_THREADS_LIBRARY)
      list(APPEND CMAKE_REQUIRED_LIBRARIES ${MF12_FFTW_THREADS_LIBRARY})
    endif()
    if(WIN32)
      set(CMAKE_REQUIRED_DEFINITIONS -DFFTW_DLL=1)
    endif()
    unset(MF12_FFTW_THREADS_AVAILABLE CACHE)
    check_cxx_source_compiles(
      "#include <fftw3.h>\nint main() { if (!fftw_init_threads()) return 1; fftw_plan_with_nthreads(2); return 0; }"
      MF12_FFTW_THREADS_AVAILABLE
    )
    unset(CMAKE_REQUIRED_LIBRARIES)
    unset(CMAKE_REQUIRED_DEFINITIONS)
    if(MF12_FFTW_THREADS_AVAILABLE)
      if(MF12_FFTW_THREADS_LIBRARY)
        target_link_libraries(mf12_cpp PRIVATE ${MF12_FFTW_THREADS_LIBRARY})
      endif()
      target_compile_definitions(mf12_cpp PRIVATE MF12_HAVE_FFTW_THREADS=1)
      message(STATUS "MF12 FFTW threading: enabled")
    else()
      message(STATUS "MF12 FFTW threading: unavailable in the linked FFTW library")
    endif()
  endif()

  get_target_property(MF12_FFTW_TARGET_TYPE ${MF12_FFTW_TARGET} TYPE)
  if(WIN32 AND MF12_FFTW_TARGET_TYPE STREQUAL "SHARED_LIBRARY")
    # fftw3.h needs FFTW_DLL for imported data symbols such as fftw_version,
    # not only for function calls through the Windows import library.
    target_compile_definitions(mf12_cpp PRIVATE FFTW_DLL=1)
  endif()

  if(WIN32)
    add_custom_command(
      TARGET mf12_cpp POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
      "$<TARGET_FILE:${MF12_FFTW_TARGET}>"
      "$<TARGET_FILE_DIR:mf12_cpp>"
    )
  endif()
  message(STATUS "MF12 FFT backend: FFTW (${MF12_FFTW_TARGET})")
else()
  message(STATUS "MF12 FFT backend: internal radix-2/direct-DFT fallback")
endif()

if(MF12_ENABLE_OPENMP AND OpenMP_CXX_FOUND)
  target_link_libraries(mf12_cpp PRIVATE OpenMP::OpenMP_CXX)
  target_compile_definitions(mf12_cpp PRIVATE MF12_HAVE_OPENMP=1)
endif()
