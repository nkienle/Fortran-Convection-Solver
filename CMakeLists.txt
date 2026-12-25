cmake_minimum_required(VERSION 3.16)
project(convection_multigrid_2d LANGUAGES Fortran)

option(ENABLE_OPENMP "Enable OpenMP parallelization" ON)
option(ENABLE_NATIVE_ARCH "Enable -march=native in Release builds (GNU Fortran)" ON)
option(BUILD_TESTING "Build MMS verification test suite" ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

add_library(convection_core OBJECT
    src/convection_solver.f90
)
target_include_directories(convection_core PUBLIC ${CMAKE_CURRENT_BINARY_DIR})

if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    target_compile_options(convection_core PRIVATE
        $<$<CONFIG:Release>:-O3 -funroll-loops>
        $<$<CONFIG:Debug>:-O0 -g -Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace>
    )
    if(ENABLE_NATIVE_ARCH)
        target_compile_options(convection_core PRIVATE $<$<CONFIG:Release>:-march=native>)
    endif()
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    target_compile_options(convection_core PRIVATE
        $<$<CONFIG:Release>:-O3>
        $<$<CONFIG:Debug>:-O0 -g -warn all -check all -traceback>
    )
endif()

if(ENABLE_OPENMP)
    find_package(OpenMP)
    if(OpenMP_Fortran_FOUND)
        target_link_libraries(convection_core PUBLIC OpenMP::OpenMP_Fortran)
    else()
        message(WARNING "OpenMP Fortran support not found; building single-threaded.")
    endif()
endif()

add_executable(convection_solver src/main.f90)
target_link_libraries(convection_solver PRIVATE convection_core)

add_executable(potential_flow src/potential_flow_main.f90)
target_link_libraries(potential_flow PRIVATE convection_core)

add_executable(stokes_convection src/stokes_convection_main.f90)
target_link_libraries(stokes_convection PRIVATE convection_core)

if(BUILD_TESTING)
    enable_testing()
    add_executable(test_poisson_mms tests/test_poisson_mms.f90)
    target_link_libraries(test_poisson_mms PRIVATE convection_core)
    add_test(NAME poisson_mms COMMAND test_poisson_mms)
    add_test(NAME potential_flow_smoke COMMAND potential_flow 65 65)
endif()
