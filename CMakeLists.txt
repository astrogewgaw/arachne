cmake_minimum_required(VERSION 3.16)
project(
  arachne
  VERSION 1.0
  LANGUAGES CXX
)

include(FetchContent)
FetchContent_Declare(
  fmt
  GIT_REPOSITORY https://github.com/fmtlib/fmt
  GIT_TAG 407c905e45ad75fc29bf0f9bb7c5c2fd3475976f
)
FetchContent_MakeAvailable(fmt)

find_package(shazam)

add_executable(
  ${PROJECT_NAME} "${CMAKE_CURRENT_SOURCE_DIR}/hdr/CLI11.hpp"
                  "${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp"
)
set_target_properties(${PROJECT_NAME} PROPERTIES CXX_STANDARD 17)
target_include_directories(
  ${PROJECT_NAME} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/hdr>
                         $<INSTALL_INTERFACE:hdr/${PROJECT_NAME}-${PROJECT_VERSION}>
)
target_link_libraries(${PROJECT_NAME} fmt::fmt shazam::shazam)
