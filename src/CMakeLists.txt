## Sources for python extension
# (Moved to end of file inside BUILD_PYTHON_EXT block)

# Sources for far field calculation
set(_scattnlay_farfield_sources
        ${CMAKE_CURRENT_LIST_DIR}/farfield.cc
        ${CMAKE_CURRENT_LIST_DIR}/nmie.hpp
        ${CMAKE_CURRENT_LIST_DIR}/nmie.cc)

# Sources for near field calculation
set(_scattnlay_nearfield_sources
        ${CMAKE_CURRENT_LIST_DIR}/nearfield.cc
        ${CMAKE_CURRENT_LIST_DIR}/nmie.hpp
        ${CMAKE_CURRENT_LIST_DIR}/nmie.cc)

# --- PHASE 2: OBJECT LIBRARIES ---
# Compile nmie.cc only once per precision level

# Double Precision Object Library
add_library(nmie_obj_dp OBJECT ${CMAKE_CURRENT_LIST_DIR}/nmie.cc)
target_include_directories(nmie_obj_dp PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_link_libraries(nmie_obj_dp PUBLIC project_warnings project_optimization)
if(OpenMP_FOUND)
    target_link_libraries(nmie_obj_dp PUBLIC OpenMP::OpenMP_CXX)
endif()
set_target_properties(nmie_obj_dp PROPERTIES 
    POSITION_INDEPENDENT_CODE ON
    INTERPROCEDURAL_OPTIMIZATION ON
)

# C API shared library: scattnlay.dll (Windows), libscattnlay.so (Linux), libscattnlay.dylib (macOS),
# loaded at run time by ScatterLab through bindings/pascal/scattnlay_api.pas.
# It uses only the header templates (scalar engine), so it needs neither Highway nor nmie_obj_dp.
if(BUILD_C_API)
    option(SCATTNLAY_STATIC_RUNTIME "Link the C++ and OpenMP runtimes into the C API library where possible" ON)
    set(SCATTERLAB_DIR "" CACHE PATH "Folder that receives a copy of the C API library after each build (empty = no copy)")

    add_library(scattnlay_capi SHARED ${CMAKE_CURRENT_LIST_DIR}/scattnlay_c.cc)
    target_link_libraries(scattnlay_capi PRIVATE project_warnings project_optimization)
    target_include_directories(scattnlay_capi PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}> $<INSTALL_INTERFACE:include/scattnlay>)
    target_compile_definitions(scattnlay_capi PRIVATE SCATTNLAY_CAPI_EXPORTS SCATTNLAY_VERSION="${PROJECT_VERSION}")
    set_target_properties(scattnlay_capi PROPERTIES
        OUTPUT_NAME scattnlay
        POSITION_INDEPENDENT_CODE ON
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
        RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}
        ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
    if(WIN32)
        # scattnlay.dll with every compiler (MinGW would name it libscattnlay.dll)
        set_target_properties(scattnlay_capi PROPERTIES PREFIX "" IMPORT_PREFIX "")
    endif()

    # OpenMP (parallel spectra and near fields)
    set(_capi_static_omp OFF)
    if(OpenMP_FOUND AND APPLE AND SCATTNLAY_STATIC_RUNTIME)
        # Homebrew's static libomp, so the dylib does not depend on libomp.dylib
        get_filename_component(_omp_dir "${OpenMP_CXX_LIB_NAMES}" DIRECTORY)
        find_library(SCATTNLAY_LIBOMP_STATIC NAMES libomp.a
            HINTS "${_omp_dir}" "${HOMEBREW_LIBOMP_PREFIX}/lib" /opt/homebrew/opt/libomp/lib /usr/local/opt/libomp/lib)
        if(SCATTNLAY_LIBOMP_STATIC)
            get_target_property(_omp_opts OpenMP::OpenMP_CXX INTERFACE_COMPILE_OPTIONS)
            get_target_property(_omp_incs OpenMP::OpenMP_CXX INTERFACE_INCLUDE_DIRECTORIES)
            if(_omp_opts)
                target_compile_options(scattnlay_capi PRIVATE ${_omp_opts})
            endif()
            if(_omp_incs)
                target_include_directories(scattnlay_capi PRIVATE ${_omp_incs})
            endif()
            target_link_libraries(scattnlay_capi PRIVATE "${SCATTNLAY_LIBOMP_STATIC}")
            set(_capi_static_omp ON)
        else()
            message(STATUS "C API: libomp.a not found, the dylib will need libomp.dylib at run time")
        endif()
    endif()
    if(OpenMP_FOUND AND NOT _capi_static_omp)
        target_link_libraries(scattnlay_capi PRIVATE OpenMP::OpenMP_CXX)
    endif()

    # Runtimes
    if(SCATTNLAY_STATIC_RUNTIME)
        if(MINGW)
            # No libstdc++, libgcc, libwinpthread or libgomp DLLs needed next to scattnlay.dll
            target_link_options(scattnlay_capi PRIVATE -static)
        elseif(MSVC)
            # Static CRT; OpenMP still needs vcomp140.dll (Visual C++ redistributable)
            set_property(TARGET scattnlay_capi PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
        elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
            # Linux: keep the static libstdc++ symbols out of the export table
            target_link_options(scattnlay_capi PRIVATE -static-libstdc++ -static-libgcc -Wl,--exclude-libs,ALL)
        endif()
    endif()

    if(SCATTERLAB_DIR)
        add_custom_command(TARGET scattnlay_capi POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E make_directory "${SCATTERLAB_DIR}"
            COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE:scattnlay_capi> "${SCATTERLAB_DIR}"
            COMMENT "Copying $<TARGET_FILE_NAME:scattnlay_capi> to ${SCATTERLAB_DIR}")
    endif()

    install(TARGETS scattnlay_capi
        RUNTIME DESTINATION bin
        LIBRARY DESTINATION lib
        ARCHIVE DESTINATION lib)
    install(FILES scattnlay_c.h DESTINATION include/scattnlay)
endif()

# Double Precision Targets
add_executable(scattnlay-dp ${CMAKE_CURRENT_LIST_DIR}/farfield.cc)
target_link_libraries(scattnlay-dp PRIVATE nmie_obj_dp project_warnings project_optimization)
set_target_properties(scattnlay-dp PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

if(WITH_HWY)
    if(TARGET hwy::hwy)
        target_link_libraries(nmie_obj_dp PUBLIC hwy::hwy)
    elseif(TARGET hwy)
        target_link_libraries(nmie_obj_dp PUBLIC hwy)
    else()
        message(FATAL_ERROR "WITH_HWY is ON, but neither hwy::hwy nor hwy targets are found.")
    endif()

    # 0x4000000 disables HWY_NEON_BF16 (bit 26) which causes namespace errors on Clang/macOS
    target_compile_definitions(nmie_obj_dp PUBLIC 
        WITH_HWY 
        "HWY_DISABLED_TARGETS=0x4000000"
    )
endif()

add_executable(fieldnlay-dp ${CMAKE_CURRENT_LIST_DIR}/nearfield.cc)
target_link_libraries(fieldnlay-dp PRIVATE nmie_obj_dp project_warnings project_optimization)
set_target_properties(fieldnlay-dp PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# WebAssembly Target
if(EMSCRIPTEN)
    # WASM-specific interface library for clean encapsulation
    add_library(wasm_options INTERFACE)
    target_compile_options(wasm_options INTERFACE -O3 -msimd128)
    target_link_options(wasm_options INTERFACE 
        --bind 
        -sMODULARIZE=1 
        -sEXPORT_ES6=1                # Added: Ensure standard ES import
        -sWASM=1 
        -sALLOW_MEMORY_GROWTH=1 
        -sEXPORT_NAME=createNmiejsModule 
        -sENVIRONMENT=web,node        # Added: node support for Vitest
        -O3
        -msimd128
    )

    add_executable(nmiejs nmie-js-wrapper.cc)
    target_link_libraries(nmiejs PRIVATE wasm_options nmie_obj_dp)
    target_compile_options(nmiejs PRIVATE "$<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wno-gnu-zero-variadic-macro-arguments>")
    if(WITH_HWY)
        target_compile_definitions(nmiejs PRIVATE WITH_HWY)
    endif()
    set_target_properties(nmiejs PROPERTIES SUFFIX ".js")

    # Update copy command to put files in public/wasm for reliable asset fetching
    add_custom_command(TARGET nmiejs POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_SOURCE_DIR}/guiapp/public/wasm
        COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE:nmiejs> ${CMAKE_SOURCE_DIR}/guiapp/public/wasm/nmiejs.js
        COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE_DIR:nmiejs>/nmiejs.wasm ${CMAKE_SOURCE_DIR}/guiapp/public/wasm/nmiejs.wasm
    )
endif()

# Install targets
install(TARGETS scattnlay-dp fieldnlay-dp 
    EXPORT scattnlayTargets
    RUNTIME DESTINATION bin
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
)

if(EMSCRIPTEN)
    install(TARGETS nmiejs 
        EXPORT scattnlayTargets
        RUNTIME DESTINATION bin
    )
endif()

# Install header files for C++ library usage
install(FILES
    nmie.hpp
    nmie-precision.hpp
    special-functions-impl.hpp
    nmie-basic.hpp
    nmie-nearfield.hpp
    DESTINATION include/scattnlay
)

if(BUILD_PYTHON_EXT)
    # scattnlay_dp
    nanobind_add_module(scattnlay_dp LTO nb-wrapper.cc)
    target_link_libraries(scattnlay_dp PRIVATE nmie_obj_dp)
    target_compile_options(scattnlay_dp PRIVATE "$<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wno-nested-anon-types;-Wno-zero-length-array>")
    if(WITH_HWY)
        target_link_libraries(scattnlay_dp PRIVATE hwy::hwy)
        target_compile_definitions(scattnlay_dp PRIVATE WITH_HWY "HWY_DISABLED_TARGETS=0x4000000")
    endif()
    if(OpenMP_FOUND)
        target_link_libraries(scattnlay_dp PRIVATE OpenMP::OpenMP_CXX)
    endif()
    
    if(WITH_HWY)
        # scattnlay_simd
        nanobind_add_module(scattnlay_simd LTO nb-wrapper.cc)
        target_compile_definitions(scattnlay_simd PRIVATE BUILD_SIMD_MODULE WITH_HWY "HWY_DISABLED_TARGETS=0x4000000")
        target_link_libraries(scattnlay_simd PRIVATE nmie_obj_dp hwy::hwy)
        target_compile_options(scattnlay_simd PRIVATE "$<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wno-nested-anon-types;-Wno-zero-length-array>")
        if(OpenMP_FOUND)
            target_link_libraries(scattnlay_simd PRIVATE OpenMP::OpenMP_CXX)
        endif()
    endif()
    
    install(TARGETS scattnlay_dp DESTINATION scattnlay)
    if(WITH_HWY)
        install(TARGETS scattnlay_simd DESTINATION scattnlay)
    endif()
endif()
