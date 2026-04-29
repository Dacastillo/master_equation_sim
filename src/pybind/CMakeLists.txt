# Python bindings subdirectory
if(BUILD_PYTHON)
    pybind11_add_module(lindblad_python ../lindblad.hpp)
    target_compile_options(lindblad_python PRIVATE -O3 -march=native)
endif()