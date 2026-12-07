#----------------------------------------------------------------------------
# Setup the project
cmake_minimum_required(VERSION 3.16...3.21)
project(Paralux VERSION 1.3.0  DESCRIPTION "Paralux for HPC NT simulation")

set(APP_VER_NUM ${PROJECT_NAME}-${PROJECT_VERSION})
#----------------------------------------------------------------------------
set(CMAKE_POSITION_INDEPENDENT_CODE TRUE)
set(
    G4DMT_SOURCE_DIR
    "${CMAKE_CURRENT_SOURCE_DIR}/G4DMT"
    CACHE PATH
    "Path to the G4DMT source directory"
)

add_subdirectory(
    "${G4DMT_SOURCE_DIR}"
    "${CMAKE_CURRENT_BINARY_DIR}/G4DMT-build"
)
add_subdirectory(G4ART)

include(CheckIncludeFiles)
check_include_files(config.h     HAVE_CONFIG_H)

check_include_files(pwd.h        HAVE_PWD_H)
check_include_files(sys/time.h   HAVE_SYS_TIME_H)
check_include_files(sys/sysctl.h HAVE_SYS_CTL_H)
check_include_files(sched.h      HAVE_SCHED_H)
check_include_files(pthread.h    HAVE_PTHREAD_H)

check_include_files(mm_malloc.h  HAVE_MM_MALLOC_H)
check_include_files(malloc.h     HAVE_MALLOC_H)
check_include_files(xmmintrin.h  HAVE_XMMINTRIN_H)
check_include_files(stdint.h     HAVE_STDINT_H)
check_include_files(inttypes.h   HAVE_INTTYPES_H)

include(CheckSymbolExists)
check_symbol_exists(popen "stdio.h" HAVE_POPEN)
check_symbol_exists(mkstemp "stdlib.h" HAVE_MKSTEMP)
check_symbol_exists(sysconf "unistd.h" HAVE_SYSCONF)
check_symbol_exists(ctime_s "time.h" HAVE_CTIME_S)
check_symbol_exists(strncasecmp "string.h" HAVE_STRNCASECMP)

#----------------------------------------------------------------------------
# Locate sources and headers for this project
# NB: headers are included so they will show up in IDEs
#

file(GLOB PARALUX_SRC ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB PARALUX_HDR ${PROJECT_SOURCE_DIR}/include/*.hh)
list(REMOVE_ITEM PARALUX_SRC ${PROJECT_SOURCE_DIR}/src/main.cc) 

if( USE_CUDA )
  cuda_add_executable(paralux src/main.cc ${PARALUX_SRC} ${PARALUX_HDR}) # use host c++ inside to link
elseif ( USE_HIP )
  hip_add_executable(paralux src/main.cc ${PARALUX_SRC} ${PARALUX_HDR}) # use hipcc to link
else()
  add_executable(paralux src/main.cc ${PARALUX_SRC} ${PARALUX_HDR})
endif()

target_link_libraries(paralux PUBLIC G4DMT G4ART)
target_include_directories(paralux PUBLIC ${PROJECT_SOURCE_DIR}/include)

#----------------------------------------------------------------------------
# Install the executable to 'bin' directory under CMAKE_INSTALL_PREFIX
#
install(TARGETS paralux RUNTIME DESTINATION bin)
install(DIRECTORY examples DESTINATION ${CMAKE_INSTALL_PREFIX} USE_SOURCE_PERMISSIONS)

string(TOUPPER "${CMAKE_BUILD_TYPE}" CMAKE_BUILD_TYPE_UPPER)
string(TIMESTAMP BUILD_TIMESTAMP "%Y-%m-%d %H:%M:%S")

configure_file(${PROJECT_SOURCE_DIR}/src/ParaluxConfig.hh.in ${PROJECT_SOURCE_DIR}/include/ParaluxConfig.hh ESCAPE_QUOTES)
