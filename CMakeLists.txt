cmake_minimum_required(VERSION 3.20)

project(ConstantJerkTrajectory
    VERSION 0.1.0
    DESCRIPTION "Basic C++23 project using CMake"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Header-only library
add_library(ConstantJerkTrajectory INTERFACE
    inc/ConstantJerkTrajectory.hpp
    inc/detail/CJTCoefficients.hpp
    inc/detail/CJTMath.hpp)

target_include_directories(ConstantJerkTrajectory INTERFACE ${CMAKE_SOURCE_DIR}/inc)
target_compile_features(ConstantJerkTrajectory INTERFACE cxx_std_23)

include(CTest)

if(BUILD_TESTING)
    include(FetchContent)
    FetchContent_Declare(googletest
        URL https://github.com/google/googletest/archive/refs/tags/v1.17.0.tar.gz
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)

    add_executable(ConstantJerkTrajectoryTests
        test/CJTCoefficientsTest.cpp
        test/ConstantJerkTrajectoryTest.cpp)

    target_link_libraries(ConstantJerkTrajectoryTests PRIVATE ConstantJerkTrajectory GTest::gtest_main)

    if(MSVC)
        target_compile_options(ConstantJerkTrajectoryTests PRIVATE /W4)
    else()
        target_compile_options(ConstantJerkTrajectoryTests PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    include(GoogleTest)
    gtest_discover_tests(ConstantJerkTrajectoryTests)

    # Timing measurements; not registered with CTest because the results depend on the machine and build flags.
    add_executable(ConstantJerkTrajectoryPerformanceTests
        test/CJTPerformanceTest.cpp)

    target_link_libraries(ConstantJerkTrajectoryPerformanceTests PRIVATE ConstantJerkTrajectory GTest::gtest_main)

    if(MSVC)
        target_compile_options(ConstantJerkTrajectoryPerformanceTests PRIVATE /W4)
    else()
        target_compile_options(ConstantJerkTrajectoryPerformanceTests PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endif()
