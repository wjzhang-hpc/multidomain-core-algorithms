cmake_minimum_required(VERSION 3.16)
set(G4DMT_VERSION "1.3")
#----------------------------------------------------------------------------
# Find Geant4 package, activating all available UI and Vis drivers by default
# You can set WITH_GEANT4_UIVIS to OFF via the command line or ccmake/cmake-gui
# to build a batch mode only executable
#
option(WITH_GEANT4_UIVIS "Build example with Geant4 UI and Vis drivers" ON)
if(WITH_GEANT4_UIVIS)
  find_package(Geant4 REQUIRED ui_all vis_all)
else()
  find_package(Geant4 REQUIRED)
endif()
include(${Geant4_USE_FILE})

#----------------------------------------------------------------------------
# Find ROOT package
option(USE_ROOT "To build with ROOT" OFF)
if(USE_ROOT)
  if($ENV{ROOTSYS})
    list(APPEND CMAKE_PREFIX_PATH $ENV{ROOTSYS})
  endif()
  find_package(ROOT)
  if(ROOT_USE_FILE)
    include(${ROOT_USE_FILE})
    message("ROOT_USE_FILE: ${ROOT_USE_FILE}, ${USE_ROOT}")
  else()
    set(USE_ROOT OFF)
  endif()
endif()

#----------------------------------------------------------------------------
# Find MPI package
option(USE_MPI "To build with MPI" ON)
if(USE_MPI)
  find_package(MPI REQUIRED)
  message("MPI_CXX_INCLUDE_PATH: ${MPI_CXX_INCLUDE_PATH}")
  message("MPI_CXX_LIBRARIES: ${MPI_CXX_LIBRARIES}")
endif()

cmake_host_system_information(RESULT HOST_SYS_INFO QUERY NUMBER_OF_LOGICAL_CORES )
# NUMBER_OF_PHYSICAL_CORES, IS_64BIT HAS_SSE2)
#if(CMAKE_SYSTEM_PROCESSOR MATCHES "i686.*|i386.*|x86.*|amd64.*|AMD64.*")
#    set(X86 TRUE)
#endif()
#message(STATUS "NUMBER_OF_LOGICAL_CORES : " ${HOST_SYS_INFO})

include(CheckIncludeFiles)
check_include_files(unistd.h     HAVE_UNISTD_H)
check_include_files(execinfo.h   HAVE_EXECINFO_H)

include(CheckIncludeFileCXX)
CHECK_INCLUDE_FILE_CXX(regex HAVE_CXX11_REGEX)

#----------------------------------------------------------------------------
# Locate sources and headers for this project
# NB: headers are included so they will show up in IDEs
#
# Optionally glob, but only for CMake 3.12 or later:
file(GLOB G4DMT_SRC src/*.cc) 
file(GLOB G4DMT_HDR include/*.hh)

if(NOT USE_MPI)
#exclude source in MPI
list(REMOVE_ITEM G4DMT_SRC ${CMAKE_CURRENT_SOURCE_DIR}/src/DMTParticleComm.cc) 
list(REMOVE_ITEM G4DMT_HDR ${CMAKE_CURRENT_SOURCE_DIR}/include/DMTParticleComm.hh)
endif()

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

set(G4DMT_LIB Threads::Threads)

# Make an automatic library - will be static or dynamic based on user setting
add_library(G4DMT ${G4DMT_SRC}) # ${HEADER_LIST}

# Setup Geant4 include directories and compile definitions
target_link_libraries(G4DMT PUBLIC ${Geant4_LIBRARIES})
target_include_directories(G4DMT PUBLIC include)

# Setup include directory for this project
if(USE_MPI AND MPI_FOUND)
	target_include_directories(G4DMT PUBLIC ${MPI_CXX_HEADER_DIR} ${MPI_INCLUDE_PATH} )
	target_link_libraries(G4DMT PUBLIC ${MPI_CXX_LIBRARIES})
	if(MPI_COMPILE_FLAGS)
	  set_target_properties(G4DMT PROPERTIES COMPILE_FLAGS "${MPI_COMPILE_FLAGS}")
	endif()
	if(MPI_LINK_FLAGS)
	  set_target_properties(G4DMT PROPERTIES LINK_FLAGS "${MPI_LINK_FLAGS}")
	endif()
endif()

if(USE_ROOT AND ROOT_FOUND)
  target_link_libraries(G4DMT PUBLIC ${ROOT_LIBRARIES})
endif()

install(TARGETS G4DMT RUNTIME DESTINATION bin LIBRARY DESTINATION lib ARCHIVE DESTINATION lib)
install(DIRECTORY include DESTINATION ${CMAKE_INSTALL_PREFIX} USE_SOURCE_PERMISSIONS)
install(FILES cmake/FindG4DMT.cmake  DESTINATION ${CMAKE_INSTALL_PREFIX}/lib/cmake)

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/src/DMTConfig.hh.in ${CMAKE_CURRENT_SOURCE_DIR}/include/DMTConfig.hh ESCAPE_QUOTES)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/cmake/FindG4DMT.cmake.in ${CMAKE_CURRENT_SOURCE_DIR}/cmake/FindG4DMT.cmake ESCAPE_QUOTES @ONLY)