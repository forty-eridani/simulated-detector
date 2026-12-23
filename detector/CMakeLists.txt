cmake_minimum_required(VERSION 3.20)
project(detectorgen LANGUAGES CXX)

set(CMAKE_BUILD_TYPE Debug)
set(INCLUDE_DIR src/include/)
file(GLOB SRC_FILES src/cc/*.cc)
set(OUT_NAME detectorgen)
set(UNITS_LIB_DIR units)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 23)

find_package(ROOT COMPONENTS RIO Core GenVector Physics Imt)

add_executable(${OUT_NAME})
target_sources(${OUT_NAME} PRIVATE ${SRC_FILES})
target_include_directories(${OUT_NAME} PUBLIC ${INCLUDE_DIR})
target_include_directories(${OUT_NAME} PUBLIC ${UNITS_LIB_DIR}/include)
target_link_libraries(${OUT_NAME} PUBLIC ROOT::RIO ROOT::Core ROOT::GenVector ROOT::Physics ROOT::Imt)
