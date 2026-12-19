cmake_minimum_required(VERSION 3.18)
project(QForge VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(QFORGE_WITH_CUDA "Enable optional NVIDIA CUDA acceleration" ON)

find_package(Threads REQUIRED)

set(QFORGE_CORE_SRCS
    src/kronecker_engine.cpp
    src/stride_engine.cpp
    src/algorithms.cpp
    src/visualizer.cpp
    src/live_server.cpp
)

add_library(qforge_core STATIC ${QFORGE_CORE_SRCS})
target_include_directories(qforge_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(qforge_core PUBLIC Threads::Threads)
if(WIN32)
    target_link_libraries(qforge_core PUBLIC ws2_32)
endif()

if(QFORGE_WITH_CUDA)
    include(CheckLanguage)
    check_language(CUDA)
    if(CMAKE_CUDA_COMPILER)
        enable_language(CUDA)
        set(CMAKE_CUDA_STANDARD 17)
        target_sources(qforge_core PRIVATE src/cuda_backend.cu)
        target_compile_definitions(qforge_core PUBLIC QFORGE_ENABLE_CUDA)
        message(STATUS "QForge: NVIDIA CUDA backend ENABLED")
    else()
        message(STATUS "QForge: CUDA not found — building pure C++20 CPU engine")
    endif()
endif()

if(MSVC)
    target_compile_options(qforge_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/O2 /W4>)
else()
    target_compile_options(qforge_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-O3 -Wall -Wextra>)
endif()

add_executable(qforge src/main.cpp)
target_link_libraries(qforge PRIVATE qforge_core)

enable_testing()
add_executable(qforge_tests tests/test_suite.cpp)
target_link_libraries(qforge_tests PRIVATE qforge_core)
add_test(NAME QForgeUnitAndFidelityTests COMMAND qforge_tests)
