cmake_minimum_required(VERSION 3.5)
project(imrt CXX)

set(CMAKE_CXX_STANDARD 11)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -g")

include_directories(src src/tools src/base src/solution src/ils)

add_library(imrt
  src/base/Collimator.cpp
  src/base/Volume.cpp
  src/solution/Station.cpp
  src/solution/Plan.cpp
  src/solution/FluenceMap.cpp
  src/solution/EvaluatorF.cpp
  src/ils/ILS.cpp)

add_executable(AS src/main/light_solver.cpp)
target_link_libraries(AS imrt)
