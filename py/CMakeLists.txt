cmake_minimum_required(VERSION 3.27)

include(${CMAKE_SOURCE_DIR}/../cmake/RepoInfo.cmake)
repo_info("${CMAKE_SOURCE_DIR}/..")

project(sqsgenerator
        VERSION "${VERSION_MAJOR}.${VERSION_MINOR}.${VERSION_PATCH}"
        LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(glaze CONFIG REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)
find_package(unordered_dense CONFIG REQUIRED)
find_package(boost_multiprecision CONFIG REQUIRED)

find_package(Python 3.12 REQUIRED
        COMPONENTS Interpreter Development.Module)

# The limited API (stable ABI) exists only on the regular CPython (GIL) build.
# Free-threaded  CPython has no stable ABI yet.
# PyPy has no limited API at all
# emit version-specific module (nanobind drops STABLE_ABI to match) and must not request the SABI
# component -- find_package(Development.SABIModule) fails on those interpreters.
execute_process(
        COMMAND "${Python_EXECUTABLE}" -c
                "import sys, sysconfig; print(1 if (sysconfig.get_config_var('Py_GIL_DISABLED') or sys.implementation.name == 'pypy') else 0)"
        OUTPUT_VARIABLE SQSGEN_NO_STABLE_ABI OUTPUT_STRIP_TRAILING_WHITESPACE
        COMMAND_ERROR_IS_FATAL ANY)
set(SQSGEN_STABLE_ABI "")
if (NOT SQSGEN_NO_STABLE_ABI STREQUAL "1")
  find_package(Python 3.12 REQUIRED COMPONENTS Development.SABIModule)
  set(SQSGEN_STABLE_ABI STABLE_ABI)
endif ()

execute_process(
        COMMAND "${Python_EXECUTABLE}" -c "import nanobind; print(nanobind.cmake_dir())"
        OUTPUT_VARIABLE nanobind_ROOT OUTPUT_STRIP_TRAILING_WHITESPACE
        COMMAND_ERROR_IS_FATAL ANY)
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_core ${SQSGEN_STABLE_ABI} NB_STATIC "${CMAKE_SOURCE_DIR}/../src/python.cpp")
target_include_directories(_core PRIVATE "${CMAKE_SOURCE_DIR}/../include")
target_link_libraries(_core PRIVATE
        Eigen3::Eigen
        Boost::multiprecision
        glaze::glaze
        unordered_dense::unordered_dense)
target_compile_features(_core PRIVATE cxx_std_23)
target_compile_definitions(_core PRIVATE
        SQSGEN_BUILD_COMMIT=${GIT_COMMIT_HASH}
        SQSGEN_BUILD_BRANCH=${GIT_BRANCH}
        SQSGEN_BUILD_NUMBER=${VERSION_PATCH}
        SQSGEN_MINOR_VERSION=${VERSION_MINOR}
        SQSGEN_MAJOR_VERSION=${VERSION_MAJOR})

install(TARGETS _core LIBRARY DESTINATION sqsgenerator/core)

nanobind_add_stub(
        _core_stub
        MODULE _core
        OUTPUT "${CMAKE_SOURCE_DIR}/sqsgenerator/core/_core.pyi"
        MARKER_FILE "${CMAKE_SOURCE_DIR}/sqsgenerator/py.typed"
        PYTHON_PATH $<TARGET_FILE_DIR:_core>
        DEPENDS _core)

if (DEFINED VCPKG_INSTALLED_DIR)
  set(SQSGEN_SBOM_FILE "${CMAKE_BINARY_DIR}/sbom.spdx.json")
  add_custom_command(
          OUTPUT "${SQSGEN_SBOM_FILE}"
          COMMAND "${Python_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/scripts/generate_sbom.py"
                  --name "${PROJECT_NAME}"
                  --version "${PROJECT_VERSION}"
                  --license "MIT"
                  --supplier "Dominik Gehringer"
                  --vcpkg-installed "${VCPKG_INSTALLED_DIR}"
                  --python-package "numpy"
                  --output "${SQSGEN_SBOM_FILE}"
          DEPENDS "${CMAKE_SOURCE_DIR}/scripts/generate_sbom.py"
          VERBATIM)
  add_custom_target(sbom ALL DEPENDS "${SQSGEN_SBOM_FILE}")
  install(FILES "${SQSGEN_SBOM_FILE}" DESTINATION sqsgenerator/_sbom)
endif ()
