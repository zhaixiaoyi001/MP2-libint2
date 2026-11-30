cmake_minimum_required(VERSION 3.18)
project(MP2 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

find_package(Libint2 CONFIG REQUIRED)
if(TARGET Libint2::int-cxx-static)
    set(LIBINT2_CXX_TARGET Libint2::int-cxx-static)
elseif(TARGET Libint2::cxx)
    set(LIBINT2_CXX_TARGET Libint2::cxx)
else()
    message(FATAL_ERROR "Libint2 must provide a C++ API target (Libint2::int-cxx-static or Libint2::cxx).")
endif()
find_package(ecpint 1.1 CONFIG REQUIRED)
set(MP2_BASIS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/basis"
    CACHE PATH "Directory containing Gaussian94 orbital basis and ECP data")
find_package(Eigen3 CONFIG REQUIRED)
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

add_executable(MP2
    main.cpp
    utils.cpp
    integrals.cpp
    linalg.cpp
    globals.cpp
    ao2mo.cpp
    basis_data.cpp
    ecp.cpp
    sad.cpp
)
target_compile_features(MP2 PRIVATE cxx_std_17)
target_compile_definitions(MP2 PRIVATE MP2_BASIS_DIR="${MP2_BASIS_DIR}")
target_link_libraries(MP2 PRIVATE ${LIBINT2_CXX_TARGET} ECPINT::ecpint
    Eigen3::Eigen Threads::Threads)

find_package(OpenMP COMPONENTS CXX)
if(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(MP2 PRIVATE OpenMP::OpenMP_CXX)
endif()
