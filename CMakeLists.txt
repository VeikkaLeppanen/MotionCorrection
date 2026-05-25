cmake_minimum_required(VERSION 3.16)
project(motion_correction VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(OpenMP REQUIRED)

message(STATUS "NIBRARY_ROOT: $ENV{NIBRARY_ROOT}")
message(STATUS "NIBRARY_VERSION: ${NIBRARY_VERSION}")

include_directories("$ENV{NIBRARY_ROOT}/install/include/${NIBRARY_VERSION}")
link_directories("$ENV{NIBRARY_ROOT}/install/lib/${NIBRARY_VERSION}")

set(SOURCES
    main.cpp
    motion_extraction.cpp
    motion_correction.cpp
)

set(HEADERS
    motion_extraction.h
    motion_correction.h
)

add_executable(motion_correction ${SOURCES} ${HEADERS})

target_link_libraries(motion_correction PRIVATE
    -Wl,--start-group
    "$ENV{NIBRARY_ROOT}/libNibrary.a"
    "$ENV{NIBRARY_ROOT}/external/dcm2niix/src/build_dcm2niix-build/lib/libdcm2niix++.a"
    "$ENV{NIBRARY_ROOT}/external/geogram/src/build_geogram-build/lib/libgeogram.a"
    "$ENV{NIBRARY_ROOT}/external/zlib/src/build_zlib-build/libz.a"
    -Wl,--end-group
    OpenMP::OpenMP_CXX
    dl
    z
)
