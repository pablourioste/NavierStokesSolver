cmake_minimum_required(VERSION 3.15)
project(NavierStokesSolver CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/build)

add_library(nscore STATIC
    src/core/CaseSetup.cpp
    src/core/Simulation.cpp
    src/core/MomentumSolver.cpp
    src/core/PressurePoissonSystem.cpp
    src/core/EnergySolver.cpp
    src/core/mesh/Grid.cpp
    src/core/operators/LaplaceOperator.cpp
    src/core/operators/GradientOperator.cpp
    src/core/operators/DivergenceOperator.cpp
    src/core/operators/DiffusionOperator.cpp
    src/core/linear/Solvers.cpp
    src/core/linear/MicPcg.cpp
    src/monitors/Monitor.cpp
    src/monitors/ObstacleForces.cpp
)
target_include_directories(nscore PUBLIC src src/core)
target_include_directories(nscore SYSTEM PUBLIC third_party)
target_compile_options(nscore PRIVATE -Wall -Wextra)
# OpenMP is optional: only the "cg" and "pcg" pressure solvers use it.
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(nscore PUBLIC OpenMP::OpenMP_CXX)
endif()

# The solver behind "ns": reads mesh.json and run.json from a folder.
add_executable(nssolve src/app/main.cpp)
target_link_libraries(nssolve PRIVATE nscore)

# Convergence of the discrete operators (method of manufactured solutions).
add_executable(operator_verify src/verification/verify_operators.cpp)
target_link_libraries(operator_verify PRIVATE nscore)

# ctest --test-dir build_cmake
enable_testing()
find_program(NS_PYTHON python3 PATHS ${CMAKE_SOURCE_DIR}/.venv/bin NO_DEFAULT_PATH)
if(NOT NS_PYTHON)
    find_program(NS_PYTHON python3)
endif()
add_test(NAME python_tests
    COMMAND ${NS_PYTHON} -m pytest -q -n 6 tests
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
