cmake_minimum_required(VERSION 3.20)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

project(
  BjorkenFortran
  VERSION 0.0.1
  LANGUAGES "Fortran"
)

file(GLOB_RECURSE SOURCE_FILES src/*.f90)
message(STATUS ${SOURCE_FILES})
add_library(bjorkenRTA
  src/simulation_parameters_mod.f90
  src/simulation_parameters_mod@impl.f90
  src/gaus_quad_mod.f90
  src/gaus_quad_mod@impl.f90
)

set(CMAKE_Fortran_FLAGS 
  "${CMAKE_Fortran_FLAGS} -std=f2008 -fimplicit-none"
)

add_executable(bjorken-fortran app/main.f90)
target_link_libraries(bjorken-fortran PRIVATE bjorkenRTA)


