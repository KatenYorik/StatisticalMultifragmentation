cmake_minimum_required(VERSION 3.16)
project(StatisticalMultifragmentation VERSION 1.0.0 LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(SMM_TOP_LEVEL ON)
else()
  set(SMM_TOP_LEVEL OFF)
endif()

option(SMM_BUILD_EXAMPLES "Build the examples" ${SMM_TOP_LEVEL})
option(SMM_BUILD_TESTS "Build the tests" ${SMM_TOP_LEVEL})
option(SMM_WERROR "Treat compiler warnings as errors" OFF)

if(SMM_TOP_LEVEL AND NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(SMM_GEANT4_MINIMUM_VERSION 11.3)
find_package(Geant4 ${SMM_GEANT4_MINIMUM_VERSION} QUIET)
if(NOT Geant4_FOUND)
  set(SMM_GEANT4_CONSIDERED "")
  if(Geant4_CONSIDERED_VERSIONS)
    set(SMM_GEANT4_CONSIDERED " (unsuitable versions found: ${Geant4_CONSIDERED_VERSIONS})")
  endif()
  message(FATAL_ERROR
    "Geant4 ${SMM_GEANT4_MINIMUM_VERSION} or newer is required and was not found${SMM_GEANT4_CONSIDERED}.\n"
    "Set up the Geant4 installation first: source <geant4>/bin/geant4.sh, or pass"
    " -DGeant4_DIR=<geant4>/lib/cmake/Geant4, or add <geant4> to CMAKE_PREFIX_PATH.")
endif()

set(SMM_GEANT4_HAS_FERMI_AN OFF)
foreach(dir IN LISTS Geant4_INCLUDE_DIRS)
  if(EXISTS "${dir}/G4FermiBreakUpAN.hh")
    set(SMM_GEANT4_HAS_FERMI_AN ON)
  endif()
endforeach()
option(SMM_GEANT4_DECAY "Build smm::Geant4Decay (needs G4FermiBreakUpAN, Geant4 11.4 or newer)" ${SMM_GEANT4_HAS_FERMI_AN})
if(SMM_GEANT4_DECAY AND NOT SMM_GEANT4_HAS_FERMI_AN)
  message(FATAL_ERROR "SMM_GEANT4_DECAY needs G4FermiBreakUpAN, which Geant4 ${Geant4_VERSION} does not provide"
    " (it appeared in Geant4 11.4). Configure with -DSMM_GEANT4_DECAY=OFF or use a newer Geant4.")
endif()
message(STATUS "StatisticalMultifragmentation: Geant4 ${Geant4_VERSION} from ${Geant4_DIR}; smm::Geant4Decay: ${SMM_GEANT4_DECAY}")

include(GNUInstallDirs)

set(SMM_UTIL
  StatisticalMultifragmentation/util/DataTypes.cpp
  StatisticalMultifragmentation/util/Particle.cpp
)

set(SMM_MODEL
  StatisticalMultifragmentation/model/Parameters.cpp
  StatisticalMultifragmentation/model/Temperature.cpp
  StatisticalMultifragmentation/model/Fragment.cpp
)

set(SMM_CHANNEL
  StatisticalMultifragmentation/channel/Channel.cpp
  StatisticalMultifragmentation/channel/ChannelTemperatureSolver.cpp
)

set(SMM_SAMPLER
  StatisticalMultifragmentation/sampler/PartitionWeight.cpp
  StatisticalMultifragmentation/sampler/PartitionChain.cpp
  StatisticalMultifragmentation/sampler/MicrocanonicalRJMCMC.cpp
)

set(SMM_DECAY)
if(SMM_GEANT4_DECAY)
  set(SMM_DECAY
    StatisticalMultifragmentation/decay/Geant4Decay.cpp
  )
endif()

add_library(StatisticalMultifragmentation
  StatisticalMultifragmentation/StatisticalMultifragmentation.cpp
  ${SMM_UTIL}
  ${SMM_MODEL}
  ${SMM_CHANNEL}
  ${SMM_SAMPLER}
  ${SMM_DECAY}
)
add_library(smm::StatisticalMultifragmentation ALIAS StatisticalMultifragmentation)
if(SMM_GEANT4_DECAY)
  target_compile_definitions(StatisticalMultifragmentation PUBLIC SMM_WITH_GEANT4_DECAY)
endif()

target_compile_features(StatisticalMultifragmentation PUBLIC cxx_std_17)
set_target_properties(StatisticalMultifragmentation PROPERTIES CXX_EXTENSIONS OFF)
target_include_directories(StatisticalMultifragmentation PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_include_directories(StatisticalMultifragmentation SYSTEM PRIVATE ${Geant4_INCLUDE_DIRS})
target_link_libraries(StatisticalMultifragmentation PUBLIC ${Geant4_LIBRARIES})

function(smm_set_warnings target)
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic $<$<BOOL:${SMM_WERROR}>:-Werror>)
  endif()
endfunction()

smm_set_warnings(StatisticalMultifragmentation)

if(SMM_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

if(SMM_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

install(TARGETS StatisticalMultifragmentation
  EXPORT StatisticalMultifragmentationTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

set(SMM_HEADER_EXCLUDE)
if(NOT SMM_GEANT4_DECAY)
  set(SMM_HEADER_EXCLUDE PATTERN "decay" EXCLUDE)
endif()
install(DIRECTORY StatisticalMultifragmentation
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
  FILES_MATCHING PATTERN "*.h" ${SMM_HEADER_EXCLUDE}
)

set(SMM_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/StatisticalMultifragmentation)

install(EXPORT StatisticalMultifragmentationTargets
  NAMESPACE smm::
  DESTINATION ${SMM_CMAKE_DIR}
)

include(CMakePackageConfigHelpers)
configure_package_config_file(
  ${PROJECT_SOURCE_DIR}/cmake/StatisticalMultifragmentationConfig.cmake.in
  ${PROJECT_BINARY_DIR}/StatisticalMultifragmentationConfig.cmake
  INSTALL_DESTINATION ${SMM_CMAKE_DIR}
)
write_basic_package_version_file(
  ${PROJECT_BINARY_DIR}/StatisticalMultifragmentationConfigVersion.cmake
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
)
install(FILES
  ${PROJECT_BINARY_DIR}/StatisticalMultifragmentationConfig.cmake
  ${PROJECT_BINARY_DIR}/StatisticalMultifragmentationConfigVersion.cmake
  DESTINATION ${SMM_CMAKE_DIR}
)
