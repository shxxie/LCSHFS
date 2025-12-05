cmake_minimum_required(VERSION 3.1)
project(LD_Graph LANGUAGES CXX C)

set( CMAKE_CXX_STANDARD 14 )
# set( CMAKE_BUILD_TYPE "Release" )
set( CMAKE_BUILD_TYPE DEBUG)
set( CMAKE_CXX_FLAGS "-std=c++11 -O3" )

add_executable(${PROJECT_NAME}
    main.cc
    include/algo.h
    include/io.h
    include/nodes.h
    include/points.h
    include/sh.h
    include/SHFS.h
    include/type.h
    include/threshold.h
    
    include/algo.cc
    include/io.cc
    include/nodes.cc
    include/points.cc
    include/sh.cc
    include/SHFS.cc
    include/threshold.cc
)

find_package(Eigen3 REQUIRED)
target_link_libraries(${PROJECT_NAME}  Eigen3::Eigen)
include_directories(
	include
	${EIGEN3_INCLUDE_DIR}
)