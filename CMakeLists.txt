cmake_minimum_required(VERSION 3.10)

# read the version from version.hpp
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/include/himalaya/version.hpp"
  _himalaya_version_defines REGEX "define[ \t]+Himalaya_VERSION_")
foreach(_part MAJOR MINOR RELEASE)
  string(REGEX REPLACE ".*define[ \t]+Himalaya_VERSION_${_part}[ \t]+([0-9]+).*" "\\1"
    _himalaya_version_${_part} "${_himalaya_version_defines}")
endforeach()

project(Himalaya
  VERSION ${_himalaya_version_MAJOR}.${_himalaya_version_MINOR}.${_himalaya_version_RELEASE}
  LANGUAGES CXX Fortran)

option(BUILD_EXAMPLES "Build Himalaya examples" ON)
option(ENABLE_MATHEMATICA "Enable Mathematica interface" ON)

include(GNUInstallDirs)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake)

# require an Eigen installation (>= 3.3, the first version which
# installs Eigen3Config.cmake).  The version is checked separately,
# because the version file of Eigen >= 5 accepts only the requested
# major.minor version, and version ranges need CMake >= 3.19.
find_package(Eigen3 REQUIRED NO_MODULE)
if(Eigen3_VERSION VERSION_LESS 3.3)
  message(FATAL_ERROR "Eigen >= 3.3 required, but found version ${Eigen3_VERSION}")
endif()

# search for Mathematica
if(ENABLE_MATHEMATICA)
  find_package(Mathematica 8.0 COMPONENTS MathLink WolframLibrary)
endif()

# set the build type to release. If one needs debugging symbols, compile
# with "CMAKE_BUILD_TYPE Debug"
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# set the C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# enable all warnings in Debug mode
if(CMAKE_BUILD_TYPE STREQUAL Debug)
  if(CMAKE_COMPILER_IS_GNUCXX OR (CMAKE_CXX_COMPILER_ID MATCHES "Clang"))
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -pedantic")
  endif()
endif()

# set paths
set(EXAMPLE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/examples)
set(SOURCE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/source/himalaya)
set(PUBLIC_HEADERS ${CMAKE_CURRENT_SOURCE_DIR}/include)
set(PRIVATE_HEADERS ${CMAKE_CURRENT_SOURCE_DIR}/source)

# Himalaya library sources
set(HIM_LIBSOURCES
  # interface
  ${SOURCE_PATH}/HierarchyCalculator.cpp
  ${SOURCE_PATH}/HierarchyObject.cpp
  ${SOURCE_PATH}/Himalaya_interface.cpp
  # hierarchies
  ${SOURCE_PATH}/hierarchies/H32q2g.cpp
  ${SOURCE_PATH}/hierarchies/H3.cpp
  ${SOURCE_PATH}/hierarchies/H3q22g.cpp
  ${SOURCE_PATH}/hierarchies/H4.cpp
  ${SOURCE_PATH}/hierarchies/H5.cpp
  ${SOURCE_PATH}/hierarchies/H5g1.cpp
  ${SOURCE_PATH}/hierarchies/H6b2qg2.cpp
  ${SOURCE_PATH}/hierarchies/H6b.cpp
  ${SOURCE_PATH}/hierarchies/H6bq22g.cpp
  ${SOURCE_PATH}/hierarchies/H6bq2g2.cpp
  ${SOURCE_PATH}/hierarchies/H6.cpp
  ${SOURCE_PATH}/hierarchies/H6g2.cpp
  ${SOURCE_PATH}/hierarchies/H9.cpp
  ${SOURCE_PATH}/hierarchies/H9q2.cpp
  # EFT calculation
  ${SOURCE_PATH}/mh2_eft/Mh2EFTCalculator.cpp
  ${SOURCE_PATH}/mh2_eft/ThresholdCalculator.cpp
  ${SOURCE_PATH}/mh2_eft/ThresholdLoopFunctions.cpp
  # fixed-order calculation
  ${SOURCE_PATH}/mh2_fo/Linalg.cpp
  ${SOURCE_PATH}/mh2_fo/MSSM_mass_eigenstates.cpp
  ${SOURCE_PATH}/mh2_fo/MSSM_spectrum.cpp
  ${SOURCE_PATH}/mh2_fo/PV.cpp
  # helpers
  ${SOURCE_PATH}/misc/Li2.cpp)

# DSZ library sources
set(DSZ_LIBSOURCES
  ${SOURCE_PATH}/mh2l/DSZHiggs.cpp
  ${SOURCE_PATH}/mh2l/DSZHiggs.f
  ${SOURCE_PATH}/mh2l/Li2.f90
  ${SOURCE_PATH}/mh2l/Li2f.cpp)

# DSZ static library
add_library(DSZ_static STATIC ${DSZ_LIBSOURCES})
set_target_properties(DSZ_static PROPERTIES
  OUTPUT_NAME DSZ
  POSITION_INDEPENDENT_CODE ON)
target_include_directories(DSZ_static
  PRIVATE
    ${PRIVATE_HEADERS}
)
target_link_libraries(DSZ_static
  PUBLIC
    Eigen3::Eigen
)
add_library(Himalaya::DSZ::static ALIAS DSZ_static)

# DSZ shared library
add_library(DSZ_shared SHARED ${DSZ_LIBSOURCES})
set_target_properties(DSZ_shared PROPERTIES OUTPUT_NAME DSZ)
target_include_directories(DSZ_shared
  PRIVATE
    ${PRIVATE_HEADERS}
)
target_link_libraries(DSZ_shared
  PUBLIC
    Eigen3::Eigen
)
add_library(Himalaya::DSZ::shared ALIAS DSZ_shared)

# Himalaya static library
add_library(Himalaya_static STATIC ${HIM_LIBSOURCES})
set_target_properties(Himalaya_static PROPERTIES
  OUTPUT_NAME Himalaya
  POSITION_INDEPENDENT_CODE ON)
target_include_directories(Himalaya_static
  PUBLIC
    ${PUBLIC_HEADERS}
  PRIVATE
    ${PRIVATE_HEADERS}
)
target_link_libraries(Himalaya_static
  PUBLIC
    Eigen3::Eigen
)
add_library(Himalaya::Himalaya::static ALIAS Himalaya_static)

# Himalaya shared library
add_library(Himalaya_shared SHARED ${HIM_LIBSOURCES})
set_target_properties(Himalaya_shared PROPERTIES OUTPUT_NAME Himalaya)
target_link_libraries(Himalaya_shared PUBLIC DSZ_shared)
# let the installed libHimalaya find libDSZ in its own directory:
# executables linked with --as-needed (default on Debian and Ubuntu)
# don't list libDSZ themselves, and their RUNPATH isn't used for the
# dependencies of libHimalaya
if(APPLE)
  set_property(TARGET Himalaya_shared APPEND PROPERTY INSTALL_RPATH "@loader_path")
else()
  set_property(TARGET Himalaya_shared APPEND PROPERTY INSTALL_RPATH "$ORIGIN")
endif()
target_include_directories(Himalaya_shared
  PUBLIC
    ${PUBLIC_HEADERS}
  PRIVATE
    ${PRIVATE_HEADERS}
)
target_link_libraries(Himalaya_shared
  PUBLIC
    Eigen3::Eigen
)
add_library(Himalaya::Himalaya::shared ALIAS Himalaya_shared)

# generic targets
add_library(Himalaya::Himalaya ALIAS Himalaya_static)
add_library(Himalaya::DSZ ALIAS DSZ_static)

# example executable
if(BUILD_EXAMPLES)
  add_executable(example ${EXAMPLE_PATH}/example.cpp)
  target_link_libraries(example Himalaya::Himalaya Himalaya::DSZ)
endif()

# create LibrayLink
if(Mathematica_WolframLibrary_FOUND)
  set(LL_SRC ${SOURCE_PATH}/LibraryLink/Himalaya_LibraryLink.cpp)
  set(LL_LIB Himalaya_LibraryLink)
  Mathematica_ADD_LIBRARY(${LL_LIB} ${LL_SRC})
  target_link_libraries(${LL_LIB} PRIVATE Himalaya_shared ${Mathematica_MathLink_LIBRARIES})
  target_include_directories(${LL_LIB}
    PRIVATE
      ${Mathematica_INCLUDE_DIR}
      ${Mathematica_MathLink_INCLUDE_DIR}
      $<TARGET_PROPERTY:Himalaya::Himalaya::static,INCLUDE_DIRECTORIES>
    )
  set_target_properties(${LL_LIB} PROPERTIES LINK_FLAGS "${Mathematica_MathLink_LINKER_FLAGS}")

  Mathematica_ABSOLUTIZE_LIBRARY_DEPENDENCIES(${LL_LIB})
endif()

# Fortran runtime libraries which are needed to link the static
# libraries with the C++ compiler (Libs.private in himalaya.pc)
set(HIMALAYA_PC_LIBS_PRIVATE "")
foreach(_dir IN LISTS CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES)
  if(NOT _dir IN_LIST CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES)
    string(APPEND HIMALAYA_PC_LIBS_PRIVATE " -L${_dir}")
  endif()
endforeach()
set(_fortran_libs ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
list(REMOVE_DUPLICATES _fortran_libs)
foreach(_lib IN LISTS _fortran_libs)
  if(NOT _lib IN_LIST CMAKE_CXX_IMPLICIT_LINK_LIBRARIES)
    if(IS_ABSOLUTE "${_lib}" OR _lib MATCHES "^-")
      string(APPEND HIMALAYA_PC_LIBS_PRIVATE " ${_lib}")
    else()
      string(APPEND HIMALAYA_PC_LIBS_PRIVATE " -l${_lib}")
    endif()
  endif()
endforeach()
string(STRIP "${HIMALAYA_PC_LIBS_PRIVATE}" HIMALAYA_PC_LIBS_PRIVATE)

# generate himalaya.pc file for pkg-config
configure_file (
  "${PROJECT_SOURCE_DIR}/cmake/himalaya.pc.in"
  "${PROJECT_BINARY_DIR}/himalaya.pc"
  @ONLY)

# install libraries
install(
  TARGETS Himalaya_static Himalaya_shared DSZ_static DSZ_shared
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

# install public headers
install(
  DIRECTORY "${PUBLIC_HEADERS}/himalaya"
  DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
)

# install himalaya.pc file
install(
  FILES "${PROJECT_BINARY_DIR}/himalaya.pc"
  DESTINATION "${CMAKE_INSTALL_DATAROOTDIR}/pkgconfig")

# adding documentation
add_subdirectory(doc)

# test
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/test)
  enable_testing()
  add_subdirectory(test)
endif()
