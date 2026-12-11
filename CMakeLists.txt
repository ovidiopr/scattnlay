cmake_minimum_required(VERSION 3.24) # Required for FetchContent FIND_PACKAGE_ARGS
project(scattnlay VERSION 2.5)

cmake_host_system_information(RESULT HOSTNAME QUERY HOSTNAME)

if(POLICY CMP0167)
  cmake_policy(SET CMP0167 OLD)
endif()

message("Build type is: ${CMAKE_BUILD_TYPE}")
message("Host OS System: ${CMAKE_HOST_SYSTEM}")
message("Hostname:  ${HOSTNAME}")
message("CMake version:  ${CMAKE_VERSION}")

# Select flags.
if(NOT MSVC)
    set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O3 -g ")
    set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
    set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g")
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)


# compiler details
message("  C++ Compiler: ${CMAKE_CXX_COMPILER_ID} "
        "${CMAKE_CXX_COMPILER_VERSION} "
        "${CMAKE_CXX_COMPILER_WRAPPER}")

# installation details
message("  Installation prefix: ${CMAKE_INSTALL_PREFIX}")

# Set options
option(BUILD_PYTHON_EXT "Build Python extensions" OFF)
option(BUILD_C_API "Build the C API shared library (scattnlay.dll / libscattnlay.so / libscattnlay.dylib)" OFF)
option(BUILD_TESTS "Build the C++ tests (needs GoogleTest)" ON)
option(STRICT_BUILD "Fail if Highway is missing" OFF)
option(BUILD_EXAMPLES "Build examples" OFF)
option(ENABLE_ASAN "Enable Address Sanitizer" OFF)

if(ENABLE_ASAN)
    add_compile_options(-fsanitize=address -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address)
endif()

# Highway (SIMD)
find_package(hwy QUIET)
if(hwy_FOUND)
    set(WITH_HWY ON)
else()
    if(STRICT_BUILD)
        message(FATAL_ERROR "STRICT_BUILD: Google Highway not found.")
    endif()
    # Do not force OFF if user requested it, so FetchContent can run
    if(NOT DEFINED WITH_HWY)
        set(WITH_HWY OFF)
    endif()
endif()

include(FetchContent)

# Enable modern find-or-fetch behavior
set(FETCHCONTENT_TRY_FIND_PACKAGE_MODE ALWAYS CACHE STRING "Try find_package before fetching")

if(POLICY CMP0169)
  cmake_policy(SET CMP0169 OLD)
endif()

# --- DEPENDENCY MANAGEMENT (Modern FetchContent with FIND_PACKAGE_ARGS) ---

# Google Test (for C++ tests)
if(NOT EMSCRIPTEN AND BUILD_TESTS)
    FetchContent_Declare(
        GTest
        GIT_REPOSITORY https://github.com/google/googletest.git
        GIT_TAG        v1.15.2
        FIND_PACKAGE_ARGS NAMES GTest
    )
    FetchContent_MakeAvailable(GTest)
endif()

# Nanobind (for Python bindings)
if(NOT EMSCRIPTEN AND BUILD_PYTHON_EXT)
    find_package(Python COMPONENTS Interpreter Development REQUIRED)
    find_package(nanobind CONFIG QUIET)
    if(NOT nanobind_FOUND)
        FetchContent_Declare(nanobind GIT_REPOSITORY https://github.com/wjakob/nanobind.git GIT_TAG v2.4.0)
        FetchContent_MakeAvailable(nanobind)
    endif()
endif()

# Google Highway (SIMD)
if(WITH_HWY)
    # Highway's own tests and examples are not needed (its bundled googletest fails with CMake >= 4)
    set(HWY_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
    set(HWY_ENABLE_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(HWY_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(
        hwy
        GIT_REPOSITORY https://github.com/google/highway.git
        GIT_TAG        1.2.0
        FIND_PACKAGE_ARGS NAMES hwy
    )
    FetchContent_MakeAvailable(hwy)
    # A fetched Highway defines hwy, an installed one hwy::hwy
    if(TARGET hwy AND NOT TARGET hwy::hwy)
        add_library(hwy::hwy ALIAS hwy)
    endif()
endif()

# OpenMP
option(ENABLE_OPENMP "Enable OpenMP parallelization" ON)
if(ENABLE_OPENMP)
    find_package(OpenMP)
    # macOS fallback for AppleClang
    if(NOT OpenMP_FOUND AND APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        find_program(BREW brew)
        if(BREW)
            execute_process(COMMAND ${BREW} --prefix libomp 
                            OUTPUT_VARIABLE HOMEBREW_LIBOMP_PREFIX 
                            OUTPUT_STRIP_TRAILING_WHITESPACE)
        endif()
        
        if(NOT HOMEBREW_LIBOMP_PREFIX)
            set(HOMEBREW_LIBOMP_PREFIX "/opt/homebrew/opt/libomp")
        endif()

        find_path(OpenMP_CXX_INCLUDE_DIR omp.h PATHS "${HOMEBREW_LIBOMP_PREFIX}/include")
        find_library(OpenMP_CXX_LIB_NAMES omp PATHS "${HOMEBREW_LIBOMP_PREFIX}/lib")

        if(OpenMP_CXX_INCLUDE_DIR AND OpenMP_CXX_LIB_NAMES)
            set(OpenMP_CXX_FLAGS "-Xpreprocessor" "-fopenmp" "-I${OpenMP_CXX_INCLUDE_DIR}")
            set(OpenMP_CXX_FOUND TRUE)
            set(OpenMP_FOUND TRUE)
            
            # Create the target manually if FindOpenMP didn't
            if(NOT TARGET OpenMP::OpenMP_CXX)
                add_library(OpenMP::OpenMP_CXX INTERFACE IMPORTED)
                set_property(TARGET OpenMP::OpenMP_CXX PROPERTY INTERFACE_COMPILE_OPTIONS ${OpenMP_CXX_FLAGS})
                set_property(TARGET OpenMP::OpenMP_CXX PROPERTY INTERFACE_LINK_LIBRARIES ${OpenMP_CXX_LIB_NAMES})
            endif()
            message(STATUS "Found OpenMP (macOS fallback): ${OpenMP_CXX_LIB_NAMES}")
        endif()
    endif()

    if(NOT OpenMP_FOUND)
        message(WARNING "OpenMP not found. Parallelization disabled.")
    endif()
endif()

# --- INTERFACE LIBRARIES FOR COMPILER FLAGS (Phase 3) ---
# Create interface libraries to avoid global pollution

# Warning and optimization flags (GCC/Clang options have no MSVC equivalent with the same meaning)
add_library(project_warnings INTERFACE)
add_library(project_optimization INTERFACE)
if(MSVC)
    target_compile_options(project_warnings INTERFACE /W3 /permissive- /utf-8)
    target_compile_definitions(project_warnings INTERFACE _USE_MATH_DEFINES NOMINMAX)
else()
    target_compile_options(project_warnings INTERFACE
        -W -Wall -pedantic -Werror
    )
    target_compile_options(project_optimization INTERFACE
        -funroll-loops -fstrict-aliasing
    )
endif()

# --- TARGET CONFIGURATION ---
add_subdirectory(src)

if(NOT BUILD_PYTHON_EXT OR BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

#
# Copy all python scripts to the build directory.
# TODO: Move this to scattnlay subdirectory for better organization (Phase 4)
#
set(Python_SCRIPTS scattnlay/__init__.py scattnlay/main.py)

foreach (_script ${Python_SCRIPTS})
    configure_file(
            ${PROJECT_SOURCE_DIR}/${_script}
            ${PROJECT_BINARY_DIR}/${_script}
            COPYONLY
    )
endforeach ()

# Install Python scripts
install(FILES scattnlay/__init__.py scattnlay/main.py DESTINATION scattnlay)

if(NOT EMSCRIPTEN AND BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
    
#    if (NOT DEFINED ENV{GITHUB_ENV})
#        add_test(NAME tox COMMAND tox)
#    endif()
endif()

# --- PHASE 5: PROFESSIONAL DISTRIBUTION ---
# Export targets for other CMake projects to use scattnlay

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# Install export set
install(EXPORT scattnlayTargets
    FILE scattnlayTargets.cmake
    NAMESPACE scattnlay::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/scattnlay
)

# Create version file
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/scattnlayConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)

# Create config file
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/scattnlayConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/scattnlayConfig.cmake"
    @ONLY
)

# Install config and version files
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/scattnlayConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/scattnlayConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/scattnlay
)
