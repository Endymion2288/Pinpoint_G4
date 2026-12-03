#----------------------------------------------------------------------------
# Top-level CMake entry point for Pinpoint_G4
# Delegates cleanly to Pinpoint/CMakeLists.txt for out-of-source builds.
# Note: configuring from the repository root places the binary and copied macros
# under <build>/Pinpoint/, whereas configuring from Pinpoint/ places them in <build>/.
#----------------------------------------------------------------------------
cmake_minimum_required(VERSION 3.8...3.18)
if(${CMAKE_VERSION} VERSION_LESS 3.12)
  cmake_policy(VERSION ${CMAKE_MAJOR_VERSION}.${CMAKE_MINOR_VERSION})
endif()
project(Pinpoint_G4)

add_subdirectory(Pinpoint)
