cmake_minimum_required(VERSION 3.24)
project(scattnlay_tests C CXX)

# -- C API test (pure C, no GoogleTest)
if(BUILD_C_API)
    add_executable(test_capi test_capi.c)
    target_link_libraries(test_capi PRIVATE scattnlay_capi)
    if(NOT MSVC)
        target_link_libraries(test_capi PRIVATE m)
    endif()
    add_custom_command(TARGET test_capi POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different $<TARGET_FILE:scattnlay_capi> $<TARGET_FILE_DIR:test_capi>)
    add_test(NAME test_capi COMMAND test_capi)
endif()

# -- Dependency (Google Test)
find_package(GTest)

if(GTest_FOUND)
    include_directories(${CMAKE_SOURCE_DIR})

    # -- Output tests in directory
    add_executable("test_near_field"
        test_near_field.cc)
    target_link_libraries("test_near_field" PRIVATE 
        GTest::gtest GTest::gtest_main 
        project_warnings
    )
    if(OpenMP_FOUND)
        target_link_libraries("test_near_field" PRIVATE OpenMP::OpenMP_CXX)
    endif()
    add_test(NAME "test_near_field"
        COMMAND "test_near_field")

    # In included file test_spec_functions_data.hpp there are results of multiple
    # precision computation that may overflow double precision at compile time.
    # Its reference data overflow double literals, which MSVC rejects
    if(NOT MSVC)
        add_executable("test_Riccati_Bessel_logarithmic_derivative"
            test_Riccati_Bessel_logarithmic_derivative.cc)
        target_compile_options("test_Riccati_Bessel_logarithmic_derivative" 
            PRIVATE "$<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wno-overflow;-Wno-literal-range>")
        target_link_libraries("test_Riccati_Bessel_logarithmic_derivative" PRIVATE 
            GTest::gtest GTest::gtest_main
            project_optimization
        )
        add_test(NAME "test_Riccati_Bessel_logarithmic_derivative"
            COMMAND "test_Riccati_Bessel_logarithmic_derivative")
    endif()

    add_executable("test_special_functions_accuracy"
        test_special_functions_accuracy.cc)
    target_link_libraries("test_special_functions_accuracy" PRIVATE
        GTest::gtest GTest::gtest_main
        project_optimization
    )
    add_test(NAME "test_special_functions_accuracy"
        COMMAND "test_special_functions_accuracy")

    if(WITH_HWY)
        add_executable("test_SIMD_Riccati_Bessel"
            test_SIMD_Riccati_Bessel.cc)
        target_compile_options("test_SIMD_Riccati_Bessel"
            PRIVATE "$<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wno-overflow;-Wno-literal-range>")
        target_link_libraries("test_SIMD_Riccati_Bessel" PRIVATE 
            GTest::gtest GTest::gtest_main
            hwy::hwy
            nmie_obj_dp
            project_optimization
        )
        target_compile_definitions("test_SIMD_Riccati_Bessel" PRIVATE 
            WITH_HWY
            "HWY_DISABLED_TARGETS=0x4000000"
        )
        add_test(NAME "test_SIMD_Riccati_Bessel"
            COMMAND "test_SIMD_Riccati_Bessel")

        add_executable("test_bulk_sphere_simd"
            test_bulk_sphere_simd.cc)
        target_link_libraries("test_bulk_sphere_simd" PRIVATE 
            GTest::gtest GTest::gtest_main
            hwy::hwy
            nmie_obj_dp
            project_optimization
        )
        target_compile_definitions("test_bulk_sphere_simd" PRIVATE 
            WITH_HWY
        )
        add_test(NAME "test_bulk_sphere_simd"
            COMMAND "test_bulk_sphere_simd")

    add_executable(test_farfield_simd_benchmark test_farfield_simd_benchmark.cc)
    target_link_libraries(test_farfield_simd_benchmark PRIVATE 
        GTest::gtest GTest::gtest_main hwy::hwy nmie_obj_dp project_optimization)
    target_compile_definitions(test_farfield_simd_benchmark PRIVATE 
        WITH_HWY "HWY_DISABLED_TARGETS=0x4000000")
    add_test(NAME test_farfield_simd_benchmark COMMAND test_farfield_simd_benchmark)

    add_executable(test_nearfield_simd_benchmark test_nearfield_simd_benchmark.cc)
    target_link_libraries(test_nearfield_simd_benchmark PRIVATE 
        GTest::gtest GTest::gtest_main hwy::hwy nmie_obj_dp project_optimization)
    target_compile_definitions(test_nearfield_simd_benchmark PRIVATE 
        WITH_HWY "HWY_DISABLED_TARGETS=0x4000000")
    add_test(NAME test_nearfield_simd_benchmark COMMAND test_nearfield_simd_benchmark)
    endif()

    add_executable("test_bulk_sphere" test_bulk_sphere.cc)
    target_compile_options("test_bulk_sphere" 
        PRIVATE "$<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-Wno-overflow;-Wno-unused-parameter>")
    target_link_libraries("test_bulk_sphere" PRIVATE 
        GTest::gtest GTest::gtest_main
        project_optimization
    )
    add_test(NAME "test_bulk_sphere"
        COMMAND "test_bulk_sphere")

    add_executable("test_stateless_coeffs" test_stateless_coeffs.cc)
    target_link_libraries("test_stateless_coeffs" PRIVATE 
        GTest::gtest GTest::gtest_main
        project_optimization
    )
    add_test(NAME "test_stateless_coeffs"
        COMMAND "test_stateless_coeffs")

    find_package(OpenMP)
    add_executable("test_openmp_field" test_openmp_field.cc)
    target_link_libraries("test_openmp_field" PRIVATE 
        GTest::gtest GTest::gtest_main
        project_optimization
    )
    if(OpenMP_CXX_FOUND)
        target_link_libraries("test_openmp_field" PRIVATE OpenMP::OpenMP_CXX)
    endif()
    add_test(NAME "test_openmp_field" COMMAND "test_openmp_field")

endif()

# Benchmark
add_executable(bench_special_functions benchmarks/bench_special_functions.cc)
target_link_libraries(bench_special_functions PRIVATE 
    nmie_obj_dp
    project_optimization
)
if(WITH_HWY)
    target_compile_definitions(bench_special_functions PRIVATE WITH_HWY)
endif()

if(WITH_HWY)
    add_executable(smoke_simd smoke_simd.cc)
    target_link_libraries(smoke_simd PRIVATE 
        hwy::hwy
        project_warnings
        project_optimization
    )
    target_compile_definitions(smoke_simd PRIVATE WITH_HWY)
    add_test(NAME smoke_simd COMMAND smoke_simd)
endif()
