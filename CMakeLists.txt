cmake_minimum_required(VERSION 3.27)

include(${CMAKE_SOURCE_DIR}/cmake/RepoInfo.cmake)
include(FetchContent)
repo_info(${CMAKE_SOURCE_DIR})

project(sqsgenerator-wasm
        VERSION "${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_PATCH}"
        LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_compile_definitions(
        SQSGEN_BUILD_COMMIT=${GIT_COMMIT_HASH}
        SQSGEN_BUILD_BRANCH=${GIT_BRANCH}
        SQSGEN_BUILD_NUMBER=${VERSION_PATCH}
        SQSGEN_MINOR_VERSION=${VERSION_MINOR}
        SQSGEN_MAJOR_VERSION=${VERSION_MAJOR}
)

option(BUILD_CLI "Build the native debug/run CLI" OFF)
option(BUILD_MPI "Build the CLI with distributed (MPI) support (C API only)" OFF)

if (BUILD_WASM AND BUILD_MPI)
  message(FATAL_ERROR
          "BUILD_WASM and BUILD_MPI are mutually exclusive: MPI is not supported for WASM/Emscripten builds")
endif ()

if (BUILD_MPI AND NOT BUILD_CLI)
  message(FATAL_ERROR "BUILD_MPI requires BUILD_CLI: the CLI is the only MPI-capable target")
endif ()

find_package(glaze CONFIG REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)
find_package(unordered_dense CONFIG REQUIRED)
find_package(boost_multiprecision REQUIRED CONFIG)
include_directories("${CMAKE_SOURCE_DIR}/include")

if (BUILD_WASM)
  message("Building WASM module")
  add_executable(wasm
    wasm/parser.cpp
    src/configuration.cpp
    src/configuration/misc.cpp
    src/configuration/arrays.cpp
    src/configuration/structure.cpp
    src/configuration/composition.cpp
    src/configuration/shell_radii.cpp
    src/configuration/shell_weights.cpp
  )
  set_target_properties(wasm PROPERTIES
          SUFFIX ".mjs"
  )
  target_link_libraries(wasm PRIVATE
          Eigen3::Eigen
          Boost::multiprecision
          embind
          glaze::glaze
          unordered_dense::unordered_dense
  )
else ()
  message("Building native modules")
  add_executable(parse
    cli/parse.cpp
  )
  target_link_libraries(parse PRIVATE
          Eigen3::Eigen
          Boost::multiprecision
          glaze::glaze
          unordered_dense::unordered_dense
  )
  target_compile_options(parse PRIVATE -Wall -Wextra)
endif ()

if (BUILD_CLI)
  message("Building CLI")
  find_package(argparse CONFIG REQUIRED)
  add_executable(sqsgen
    src/main.cpp
  )
  target_link_libraries(sqsgen PRIVATE
          argparse::argparse
          Eigen3::Eigen
          Boost::multiprecision
          glaze::glaze
          unordered_dense::unordered_dense
  )
  target_compile_options(sqsgen PRIVATE -Wall -Wextra)

  if (BUILD_MPI)
    message("  with MPI support")
    set(MPI_CXX_SKIP_MPICXX ON)
    find_package(MPI REQUIRED)
    target_link_libraries(sqsgen PRIVATE MPI::MPI_CXX)
    target_compile_definitions(sqsgen PRIVATE SQSGEN_MPI)
  endif ()
endif ()

option(BUILD_TESTS "Build the unit test suite" OFF)
if (BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif ()
