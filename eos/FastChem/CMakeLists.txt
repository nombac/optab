
# to build with cmake
# create a build directory and move into it
# $ mkdir build
# $ cd build
# generate the makefile (to do only ones, if we don't add files or change makefiles)
# don't forget the two points at the end of the command '..'.
# It runs cmake in the 'build' directory
# but with the data from the '..' directory.

cmake_minimum_required (VERSION 3.12 FATAL_ERROR)

OPTION(USE_PYTHON "Compile FastChem's Python Wrapper" OFF)


project(fastchem CXX C)


#some C++/C flags
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_CXX_FLAGS "-Wall -pedantic -MMD")


set(CMAKE_BUILD_TYPE Release)

  
#output directories
set(CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR})
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_DEBUG ${CMAKE_BINARY_DIR})
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_RELEASE ${CMAKE_BINARY_DIR})



#define the source files   
set(SRC_FASTCHEM
  fastchem_src/calc_densities.cpp
  fastchem_src/calc_electron_densities.cpp
  fastchem_src/calc_mean_mol_weight.cpp
  fastchem_src/calc_species_densities.cpp
  fastchem_src/check.cpp
  fastchem_src/fastchem.cpp
  fastchem_src/get.cpp
  fastchem_src/init_add_species.cpp
  fastchem_src/init_read_files.cpp
  fastchem_src/init_solver.cpp
  fastchem_src/init.cpp
  fastchem_src/mass_action_constant.cpp
  fastchem_src/options_read_files.cpp
  fastchem_src/set.cpp
  fastchem_src/solve_fastchem.cpp
  fastchem_src/solver_bisection.cpp
  fastchem_src/solver_coeff.cpp
  fastchem_src/solver_linsol_quadsol.cpp
  fastchem_src/solver_nelder_mead_electron.cpp
  fastchem_src/solver_newtsol.cpp
  fastchem_src/solver.cpp
  fastchem_src/species_struct.cpp)
  

set(SRC_MAIN
  model_src/model_main.cpp)

  
set(SRC_PYTHON_WRAPPER
  python/fastchem_python_wrapper.cpp)

#check for OpenMP
find_package(OpenMP)  


include(FetchContent)


# Optab standalone build on Apple Silicon
if(APPLE AND CMAKE_SYSTEM_PROCESSOR STREQUAL "arm64")
  cmake_minimum_required(VERSION 3.18...3.31)
  if(USE_PYTHON)
    message(FATAL_ERROR "The Optab Apple Silicon build supports only the standalone executable.")
  endif()
  set(FETCHCONTENT_BASE_DIR "${CMAKE_CURRENT_BINARY_DIR}/_deps")
  FetchContent_Declare(boost
    URL https://archives.boost.io/release/1.81.0/source/boost_1_81_0.tar.bz2
    URL_HASH SHA256=71feeed900fbccca04a3b4f2f84a7c217186f28a940ed8b7ed4725986baf99fa
    SOURCE_SUBDIR boost)
  FetchContent_MakeAvailable(boost)

  # Build the two Autotools libraries in a private prefix.
  include(ExternalProject)
  find_program(FASTCHEM_MAKE make REQUIRED)
  set(mp_prefix "${CMAKE_CURRENT_BINARY_DIR}/_deps/mp")
  function(build_static name url sha256)
    # CMake 3.18 has BUILD_BYPRODUCTS but no INSTALL_BYPRODUCTS.
    ExternalProject_Add(${name}
      URL "${url}" URL_HASH "SHA256=${sha256}"
      TLS_VERIFY ON
      CONFIGURE_COMMAND "${CMAKE_COMMAND}" -E env "CC=/usr/bin/cc"
        <SOURCE_DIR>/configure "--prefix=${mp_prefix}" --disable-shared --enable-static ${ARGN}
      BUILD_COMMAND "${FASTCHEM_MAKE}"
        COMMAND "${FASTCHEM_MAKE}" install
      BUILD_BYPRODUCTS "${mp_prefix}/lib/lib${name}.a"
      INSTALL_COMMAND "")
  endfunction()
  build_static(gmp https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz
    a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898)
  build_static(mpfr https://www.mpfr.org/mpfr-4.2.2/mpfr-4.2.2.tar.xz
    b67ba0383ef7e8a8563734e2e889ef5ec3c3b898a01d00fa0a6869ad81c6ce01
    # Use the release scripts even when extraction reorders file timestamps.
    --disable-maintainer-mode "--with-gmp=${mp_prefix}" DEPENDS gmp)

  # Instantiate the solver once, together with main. Only edit build copies.
  set(quad_sources)
  foreach(src IN LISTS SRC_FASTCHEM)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/${src}")
    file(STRINGS "${src}" lines)
    set(code "")
    foreach(line IN LISTS lines)
      if(line MATCHES "^template (class|struct) [A-Za-z]+<(long )?double>;")
        set(line "")
      elseif(NOT line MATCHES "^[ {]*//")
        string(REGEX REPLACE "std::(exp|fabs|isnan|log|pow|sqrt)[(]" "\\1(" line "${line}")
      endif()
      string(APPEND code "${line}\n")
    endforeach()
    set(out "${CMAKE_CURRENT_BINARY_DIR}/quad/${src}")
    file(WRITE "${out}" "${code}")
    list(APPEND quad_sources "${out}")
  endforeach()
  add_executable(fastchem ${quad_sources} ${SRC_MAIN})
  set_target_properties(fastchem PROPERTIES CXX_STANDARD 17 UNITY_BUILD ON UNITY_BUILD_BATCH_SIZE 0)
  target_compile_definitions(fastchem PRIVATE OPTAB_MPFR)
  target_compile_options(fastchem PRIVATE -O2)
  target_include_directories(fastchem PRIVATE fastchem_src)
  add_dependencies(fastchem mpfr)
  target_include_directories(fastchem SYSTEM PRIVATE "${boost_SOURCE_DIR}" "${mp_prefix}/include")
  target_link_libraries(fastchem PRIVATE "${mp_prefix}/lib/libmpfr.a" "${mp_prefix}/lib/libgmp.a")
  file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/output")
  return()
endif()

#download the Boost Math library if necessary
FetchContent_Declare(
  boost_math
  GIT_REPOSITORY https://github.com/boostorg/math
  GIT_TAG        ed01dae24893bb69c02c6d599acc74bdb8f46bda
)

FetchContent_GetProperties(boost_math)

if (NOT boost_math_POPULATED)
  FetchContent_MakeAvailable(boost_math)
endif()




if (USE_PYTHON MATCHES ON)
  
  #download PyBind11 if necessary
  FetchContent_Declare(
    pybind11
    GIT_REPOSITORY https://github.com/pybind/pybind11
    GIT_TAG        914c06fb252b6cc3727d0eedab6736e88a3fcb01
  )

  FetchContent_GetProperties(pybind11)
  
  if (NOT pybind11_POPULATED)
    FetchContent_Populate(pybind11)
    add_subdirectory(${pybind11_SOURCE_DIR} ${pybind11_BINARY_DIR})
  endif()


  #compilation target for FastChem's Python library
  add_library(fastchem_for_py ${SRC_FASTCHEM})
  
  if (OpenMP_FOUND)
    target_compile_options(fastchem_for_py PRIVATE "${OpenMP_CXX_FLAGS}" PRIVATE "-O3" PRIVATE "-fPIC")
  else()
    target_compile_options(fastchem_for_py PRIVATE "-O3" PRIVATE "-fPIC")
  endif()
  
  target_include_directories(fastchem_for_py PUBLIC ${boost_math_SOURCE_DIR}/include/)

  
  #find the Python version
  #set the detection strategy (only for CMake version > 3.20)
  if(${CMAKE_VERSION} VERSION_GREATER "3.20.0") 
    set(Python3_FIND_UNVERSIONED_NAMES "FIRST")
  endif()
  
  find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
  
  
  #compilation target for FastChem's Python wrapper
  pybind11_add_module(pyfastchem ${SRC_PYTHON_WRAPPER})
  
  
  set_target_properties(pyfastchem PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/python")
  
  if (OpenMP_FOUND)
    target_link_libraries(pyfastchem PRIVATE OpenMP::OpenMP_CXX)
  endif()
  
  #target_link_libraries(pyfastchem PRIVATE fastchem_for_py OpenMP::OpenMP_CXX pybind11::module)
  target_link_libraries(pyfastchem PRIVATE fastchem_for_py pybind11::module)
endif()



#compilation target for FastChem
add_library(fastchem_lib ${SRC_FASTCHEM})

target_include_directories(fastchem_lib PUBLIC ${boost_math_SOURCE_DIR}/include/)

if (OpenMP_FOUND)
  target_compile_options(fastchem_lib PRIVATE "${OpenMP_CXX_FLAGS}" PRIVATE "-O3")
else()
  target_compile_options(fastchem_lib PRIVATE "-O3")
endif()



#compilation target for FastChem's standalone main
add_executable(fastchem ${SRC_MAIN})
file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/output")


#link files for the final FastChem executable code
if (OpenMP_FOUND)
  target_link_libraries(fastchem PRIVATE fastchem_lib OpenMP::OpenMP_CXX)
endif()

target_link_libraries(fastchem PRIVATE fastchem_lib)

