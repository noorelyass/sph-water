cmake_minimum_required(VERSION 3.20)
project(sph_water LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Physics is performance-sensitive: default to an optimised build.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# ---- raylib (fetched at configure time, no system install needed) ----------
include(FetchContent)
# raylib 5.5 / its bundled GLFW declare an old cmake_minimum_required that
# CMake 4 rejects; this tells CMake to treat them as at least 3.5.
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(BUILD_GAMES OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
    raylib
    URL https://github.com/raysan5/raylib/archive/refs/tags/5.5.tar.gz
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(raylib)

# ---- Physics core ------------------------------------------------------------
# A separate library with no raylib dependency, so unit tests can link the
# physics without opening a window.
add_library(sph_core STATIC
    src/Simulation.cpp
)
target_include_directories(sph_core PUBLIC src)
target_compile_options(sph_core PRIVATE -Wall -Wextra -Wpedantic)

# ---- App ---------------------------------------------------------------------
add_executable(sph_water
    src/main.cpp
    src/Renderer.cpp
)
target_link_libraries(sph_water PRIVATE sph_core raylib)
target_compile_options(sph_water PRIVATE -Wall -Wextra -Wpedantic)

# ---- Tests -------------------------------------------------------------------
enable_testing()
add_executable(sph_tests tests/test_main.cpp)
target_link_libraries(sph_tests PRIVATE sph_core)
target_compile_options(sph_tests PRIVATE -Wall -Wextra -Wpedantic)
add_test(NAME sph_tests COMMAND sph_tests)
