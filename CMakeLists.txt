cmake_minimum_required(VERSION 3.21)
project(
  arachne
  VERSION 1.0
  LANGUAGES CXX
  DESCRIPTION "Weaver of SPOTLIGHT data: RFI mitigation, band flips and burst injection."
)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE
      Release
      CACHE STRING "Choose the type of build." FORCE
  )
endif()

option(ARACHNE_MPI "Run as one MPI rank per beam host, as Ares does." ON)
option(ARACHNE_TESTS "Build the tests." OFF)
set(ARACHNE_SHAZAM_DIR
    "${PROJECT_SOURCE_DIR}/../shazam"
    CACHE PATH "Path to a shazam source tree, used if no installed shazam is found."
)
set(ARACHNE_SHAZAM_TAG
    "dev"
    CACHE STRING "Git ref of shazam to fetch if neither of the above is available."
)

include(FetchContent)

FetchContent_Declare(
  spdlog
  GIT_REPOSITORY https://github.com/gabime/spdlog
  GIT_TAG v1.17.0
)
FetchContent_Declare(
  tomlplusplus
  GIT_REPOSITORY https://github.com/marzer/tomlplusplus
  GIT_TAG v3.4.0
)
FetchContent_MakeAvailable(spdlog tomlplusplus)

# shazam: an installed package, else a source tree next to this one, else fetch it.
find_package(shazam CONFIG QUIET)
if(NOT shazam_FOUND)
  set(SHAZAM_PYTHON
      OFF
      CACHE BOOL "" FORCE
  )
  if(EXISTS "${ARACHNE_SHAZAM_DIR}/CMakeLists.txt")
    message(STATUS "arachne: using shazam from ${ARACHNE_SHAZAM_DIR}")
    add_subdirectory("${ARACHNE_SHAZAM_DIR}" "${CMAKE_BINARY_DIR}/_deps/shazam-build")
  else()
    message(STATUS "arachne: fetching shazam (${ARACHNE_SHAZAM_TAG})")
    FetchContent_Declare(
      shazam
      GIT_REPOSITORY https://github.com/astrogewgaw/shazam
      GIT_TAG ${ARACHNE_SHAZAM_TAG}
    )
    FetchContent_MakeAvailable(shazam)
  endif()
endif()

find_package(OpenMP REQUIRED)
if(ARACHNE_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
endif()

# Everything but the entry points, so that the tests can link to it.
add_library(
  arachne_core STATIC
  ${PROJECT_SOURCE_DIR}/src/rfi.cpp
  ${PROJECT_SOURCE_DIR}/src/inject.cpp
  ${PROJECT_SOURCE_DIR}/src/burst.cpp
  ${PROJECT_SOURCE_DIR}/src/beam.cpp
  ${PROJECT_SOURCE_DIR}/src/config.cpp
  ${PROJECT_SOURCE_DIR}/src/log.cpp
  ${PROJECT_SOURCE_DIR}/src/pipeline.cpp
)
set_target_properties(
  arachne_core
  PROPERTIES CXX_STANDARD 17
             CXX_STANDARD_REQUIRED YES
             CXX_EXTENSIONS NO
)
target_include_directories(arachne_core PUBLIC ${PROJECT_SOURCE_DIR}/hdr)
target_link_libraries(
  arachne_core PUBLIC spdlog::spdlog tomlplusplus::tomlplusplus shazam::shazam OpenMP::OpenMP_CXX
)
target_compile_options(arachne_core PRIVATE -Wall -Wextra)
if(ARACHNE_MPI)
  target_compile_definitions(arachne_core PUBLIC ARACHNE_USE_MPI)
  target_link_libraries(arachne_core PUBLIC MPI::MPI_CXX)
endif()

add_executable(${PROJECT_NAME} ${PROJECT_SOURCE_DIR}/src/main.cpp)
set_target_properties(${PROJECT_NAME} PROPERTIES CXX_STANDARD 17)
target_link_libraries(${PROJECT_NAME} PRIVATE arachne_core)

# A simulator that writes a fake TEL ring buffer, for testing arachne off site.
add_executable(arachne-sim ${PROJECT_SOURCE_DIR}/src/sim.cpp)
set_target_properties(arachne-sim PROPERTIES CXX_STANDARD 17)
target_link_libraries(arachne-sim PRIVATE arachne_core)

install(TARGETS ${PROJECT_NAME} arachne-sim RUNTIME DESTINATION bin)

if(ARACHNE_TESTS)
  enable_testing()
  FetchContent_Declare(
    doctest
    GIT_REPOSITORY https://github.com/doctest/doctest
    GIT_TAG v2.5.3
  )
  FetchContent_MakeAvailable(doctest)
  add_executable(
    arachne_tests
    ${PROJECT_SOURCE_DIR}/tests/main.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_rfi.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_inject.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_burst.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_beam.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_config.cpp
  )
  set_target_properties(arachne_tests PROPERTIES CXX_STANDARD 17)
  target_link_libraries(arachne_tests PRIVATE arachne_core doctest::doctest)
  target_compile_definitions(
    arachne_tests PRIVATE ARACHNE_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data"
                          ARACHNE_ASSETS="${PROJECT_SOURCE_DIR}/assets"
  )
  add_test(NAME arachne_tests COMMAND arachne_tests)
endif()
