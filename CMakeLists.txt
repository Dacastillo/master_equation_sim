cmake_minimum_required(VERSION 3.15)
project(LindbladMasterEquation VERSION 1.0.0 LANGUAGES CXX)

# C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find Eigen3
find_package(Eigen3 REQUIRED)
if(Eigen3_FOUND)
    message(STATUS "Found Eigen3: ${EIGEN3_INCLUDE_DIR}")
endif()

# Optional: Find OpenBLAS for faster linear algebra
find_package(BLAS QUIET)

# Option to enable Python bindings
option(BUILD_PYTHON "Build Python bindings (requires pybind11)" OFF)

# Main executable
add_executable(lindblad_demo src/main.cpp)
target_include_directories(lindblad_demo PRIVATE ${EIGEN3_INCLUDE_DIR})
target_compile_options(lindblad_demo PRIVATE -O3 -march=native)

if(BLAS_FOUND)
    target_link_libraries(lindblad_demo ${BLAS_LIBRARIES})
    message(STATUS "Linked with BLAS: ${BLAS_LIBRARIES}")
endif()

# Installation
install(TARGETS lindblad_demo DESTINATION bin)

# Python bindings (optional)
if(BUILD_PYTHON)
    find_package(pybind11 REQUIRED)
    
    add_subdirectory(src/pybind)
    message(STATUS "Python bindings enabled")
endif()

# Testing
enable_testing()
add_test(NAME LindbladDemo COMMAND lindblad_demo)
