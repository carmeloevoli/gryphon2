cmake_minimum_required(VERSION 3.11)
project(gryphon CXX)
set(VERSION 2.0)

set(CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH})

set(GRYPHON_EXTRA_SOURCES)
set(GRYPHON_EXTRA_INCLUDES)
set(GRYPHON_EXTRA_LIBRARIES)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
#cmake_policy(SET CMP0048 NEW)

set(CMAKE_VERBOSE_MAKEFILE OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_CXX_FLAGS "-Wall -pedantic -ftree-vectorize -O3")
set(GRYPHON_INCLUDES)
set(GRYPHON_LIBRARIES)

# Set default build-type to release to enable performance improvements
if (NOT CMAKE_BUILD_TYPE)
    #set(CMAKE_BUILD_TYPE Release)
    set(CMAKE_BUILD_TYPE Debug)
endif(NOT CMAKE_BUILD_TYPE)

if (CMAKE_BUILD_TYPE STREQUAL "Debug")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDEBUG")
endif (CMAKE_BUILD_TYPE STREQUAL "Debug")

message(STATUS "Build Type: ${CMAKE_BUILD_TYPE}")

set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -ffast-math")

# ----------------------------------------------------------------------------
# Dependencies
# ----------------------------------------------------------------------------

# PLOG (provided)
include_directories(external/plog/include)

# NamedType (provided)
# include_directories(external/NamedType/include)

# C++ Threads required
#find_package(Threads REQUIRED)
#list(APPEND GRYPHON_LIBRARIES ${CMAKE_THREAD_LIBS_INIT})

# GSL (required)
find_package(GSL REQUIRED)
list(APPEND GRYPHON_EXTRA_INCLUDES ${GSL_INCLUDE_DIR})
list(APPEND GRYPHON_EXTRA_LIBRARIES ${GSL_LIBRARIES})

# googletest (provided, see https://code.google.com/p/googletest/wiki/FAQ
#     Why is it not recommended use a pre-compiled copy of Google Test?)
option(ENABLE_TESTING "Build tests and enable test target" ON)
if(ENABLE_TESTING)
    set(GOOGLETEST_VERSION 1.10.0)
    include_directories(external/gtest/googletest/include)
    add_subdirectory(external/gtest/googletest)
    if(APPLE)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DGTEST_USE_OWN_TR1_TUPLE=1")
    endif(APPLE)
endif(ENABLE_TESTING)

# Version info from Git
option(ENABLE_GIT "Embedding information about GRYPHON version from git" ON)
if(ENABLE_GIT)
    include(GetGitRevisionDescription)
    get_git_head_revision(GIT_REFSPEC GIT_SHA1)
    git_local_changes(GIT_HAS_LOCAL_CHANGES)
    set(git_revision_cpp "${CMAKE_CURRENT_BINARY_DIR}/git_revision.cpp")
    configure_file("src/utils/git_revision.cpp.in" "${git_revision_cpp}" @ONLY)
endif(ENABLE_GIT)
IF(NOT ENABLE_GIT OR (${GIT_SHA1} STREQUAL "GITDIR-NOTFOUND"))
    set(GIT_REFSPEC "")
    set(GIT_SHA1 "")
    set(GIT_DESC "${GRYPHON_RELEASE_VERSION}-no-git")
endif()
message(STATUS "GRYPHON version: ${GIT_DESC} ${GIT_SHA1} ${GIT_REFSPEC}")


# ----------------------------------------------------------------------------
# Install
# ----------------------------------------------------------------------------
include_directories(include ${GRYPHON_EXTRA_INCLUDES})

# Input/association validation must retain IEEE NaN/Inf checks even when the
# numerical kernels are compiled with the Release -ffast-math optimization.
set_source_files_properties(src/core/input.cpp src/galaxy/associations.cpp
    PROPERTIES COMPILE_OPTIONS "-fno-fast-math")
set_source_files_properties(src/injection/MSP.cpp src/kernel/ContinuousLosses.cpp
    apps/runMSP.cpp tests/testMSP.cpp PROPERTIES COMPILE_OPTIONS "-fno-fast-math")

add_library(gryphon SHARED
    src/core/cosmicrays.cpp
    src/core/input.cpp
    src/core/lis.cpp
    src/core/observables.cpp
    src/core/output.cpp
    src/core/run.cpp
    src/core/sourceprofile.cpp
    src/core/xsecs.cpp
    src/galaxy/galaxy.cpp
    src/galaxy/associations.cpp
    src/galaxy/Xie2024.cpp
    src/galaxy/XieReidLocal.cpp
    src/galaxy/jelly.cpp
    src/galaxy/Steiman2010.cpp
    src/galaxy/uniform.cpp
    src/galaxy/factory.cpp
    src/kernel/DiffusionLossesKernel.cpp
    src/kernel/ContinuousLosses.cpp
    src/kernel/PureDiffusionKernel.cpp
    src/kernel/factory.cpp
    src/injection/SinglePowerLaw.cpp
    src/injection/SmoothBrokenPowerLaw.cpp
    src/injection/GalacticRandom.cpp
    src/injection/RandomEmax.cpp
    src/injection/PWN.cpp
    src/injection/YoungPulsars.cpp
    src/injection/MSP.cpp
    src/injection/factory.cpp
    src/utils/cli.cpp
 	src/utils/io.cpp
	src/utils/logging.cpp
    src/utils/numeric.cpp
    src/utils/progressbar.cpp
    src/utils/timer.cpp
    "${git_revision_cpp}"
    )
    target_link_libraries(gryphon ${GRYPHON_EXTRA_LIBRARIES})

# Embed the five maser tracks so sampling is independent of the working
# directory and the library hash identifies the geometry too.
set(ARM_TABLE "${CMAKE_CURRENT_SOURCE_DIR}/data/reid2019_local.csv")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${ARM_TABLE}")
file(STRINGS "${ARM_TABLE}" ARM_ROWS)
list(REMOVE_AT ARM_ROWS 0)  # CSV header
string(REPLACE ";" "},\n{" ARM_POINTS "${ARM_ROWS}")
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/reid2019_local.inc" CONTENT "{${ARM_POINTS}}\n")
target_include_directories(gryphon PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")

# make library
#include_directories(include ${GRYPHON_INCLUDES})
#add_library(GRYPHON_LIB ${GRYPHON_SRCS} ${GRYPHON_INCLUDES})

# create the output dir
file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/output)

# copy data files in build
file(GLOB GRYPHON_DATA "data/*.txt")
file(COPY ${GRYPHON_DATA} DESTINATION ${PROJECT_BINARY_DIR}/data)

function(add_gryphon_executable target source_file)
    add_executable(${target} ${source_file})
    target_link_libraries(${target} PRIVATE gryphon ${GRYPHON_EXTRA_LIBRARIES})
endfunction()

option(BUILD_DIAGNOSTICS "Build diagnostic tools for plotting and quick inspection" ON)
option(BUILD_EXPERIMENTS "Build scratch and exploratory executables" ON)

# Main project executables
add_gryphon_executable(run apps/run.cpp)
add_gryphon_executable(runModels apps/runModels.cpp)
add_gryphon_executable(runRandomEmax apps/runRandomEmax.cpp)
add_gryphon_executable(runYoungPulsars apps/runYoungPulsars.cpp)
add_gryphon_executable(runMSP apps/runMSP.cpp)
add_gryphon_executable(runAnisotropy apps/runAnisotropy.cpp)
add_gryphon_executable(runAssociations apps/runAssociations.cpp)

# Diagnostic tools for quick plots and internal checks
if(BUILD_DIAGNOSTICS)
    add_gryphon_executable(inspectPropagation tools/diagnostics/inspectPropagation.cpp)
    add_gryphon_executable(inspectInjectionSpectrum tools/diagnostics/inspectInjectionSpectrum.cpp)
    add_gryphon_executable(inspectHaloFunction tools/diagnostics/inspectHaloFunction.cpp)
    add_gryphon_executable(inspectEvents tools/diagnostics/inspectEvents.cpp)
    add_gryphon_executable(inspectSingleSource tools/diagnostics/inspectSingleSource.cpp)
    add_gryphon_executable(inspectRandomEmax tools/diagnostics/inspectRandomEmax.cpp)
    add_gryphon_executable(inspectRandomInjection tools/diagnostics/inspectRandomInjection.cpp)
    add_gryphon_executable(inspectRandomPulsars tools/diagnostics/inspectRandomPulsars.cpp)
    add_gryphon_executable(inspectEffectiveSources tools/diagnostics/inspectEffectiveSources.cpp)
    add_gryphon_executable(inspectHistoryConvergence tools/diagnostics/inspectHistoryConvergence.cpp)
    target_compile_options(inspectEffectiveSources PRIVATE -fno-fast-math)
endif()

# Experimental / scratch programs
if(BUILD_EXPERIMENTS)
    add_gryphon_executable(sandbox tools/experiments/sandbox.cpp)
endif()

# add_executable(msp apps/testMsp.cpp)
# target_link_libraries (msp gryphon ${GRYPHON_EXTRA_LIBRARIES})

# add_executable(hadronicPulsars apps/testHadronicPulsars.cpp)
# target_link_libraries (hadronicPulsars gryphon ${GRYPHON_EXTRA_LIBRARIES})

# add_executable(secondary apps/testSecondary.cpp)
# target_link_libraries (secondary gryphon ${GRYPHON_EXTRA_LIBRARIES})

# testing
if(ENABLE_TESTING)
    include(CTest)
    enable_testing()
    add_executable(gryphon_tests
        tests/testRng.cpp
        tests/testInput.cpp
        tests/testIo.cpp
        tests/testNumeric.cpp
        tests/testAnisotropy.cpp
        tests/testInjection.cpp
        tests/testGalaxy.cpp)
    target_sources(gryphon_tests PRIVATE tests/testAssociations.cpp)
    target_sources(gryphon_tests PRIVATE tests/testParticipation.cpp)
    target_sources(gryphon_tests PRIVATE tests/testMSP.cpp)
    set_source_files_properties(tests/testParticipation.cpp PROPERTIES COMPILE_OPTIONS "-fno-fast-math")
    target_link_libraries(gryphon_tests PRIVATE gryphon gtest_main ${GRYPHON_EXTRA_LIBRARIES})
    add_test(NAME gryphon_tests COMMAND gryphon_tests)
endif(ENABLE_TESTING)

# Show summary.
message (STATUS "CMAKE_SYSTEM .......... = ${CMAKE_SYSTEM}")
message (STATUS "BUILD_SHARED_LIBS ..... = ${BUILD_SHARED_LIBS}")
message (STATUS "CMAKE_CXX_COMPILER .... = ${CMAKE_CXX_COMPILER}")
message (STATUS "CMAKE_CXX_FLAGS ....... = ${CMAKE_CXX_FLAGS}")
message (STATUS "CMAKE_INCLUDE_PATH .... = ${CMAKE_INCLUDE_PATH}")
message (STATUS "GRYPHON_INCLUDES ...... = ${GRYPHON_EXTRA_INCLUDES}")
message (STATUS "GRYPHON_LIBRARIES ..... = ${GRYPHON_EXTRA_LIBRARIES}")
