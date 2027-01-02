cmake_minimum_required(VERSION 3.20)
project(s1_decode LANGUAGES CXX)

# Preserve optimized builds by default while respecting explicit configurations.
if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# A generator expression keeps multi-config generators from appending Debug/Release.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "$<1:${PROJECT_SOURCE_DIR}/bin>")

if(APPLE AND CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang" AND NOT OpenMP_ROOT)
    # Homebrew installs libomp outside its default search prefix.
    find_program(BREW_EXECUTABLE brew)
    if(BREW_EXECUTABLE)
        execute_process(COMMAND "${BREW_EXECUTABLE}" --prefix libomp
            OUTPUT_VARIABLE OpenMP_ROOT OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    endif()
endif()

find_package(OpenMP REQUIRED COMPONENTS CXX)
find_package(TIFF REQUIRED)
find_package(nlohmann_json CONFIG REQUIRED)

# Some FFTW installations ship incomplete CMake package files.
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
    pkg_check_modules(PC_FFTW3 QUIET fftw3)
endif()
find_path(FFTW3_INCLUDE_DIR NAMES fftw3.h HINTS ${PC_FFTW3_INCLUDE_DIRS} REQUIRED)
find_library(FFTW3_LIBRARY NAMES fftw3 fftw3-3 libfftw3-3
    HINTS ${PC_FFTW3_LIBRARY_DIRS} REQUIRED)
add_library(FFTW3::fftw3 UNKNOWN IMPORTED)
set_target_properties(FFTW3::fftw3 PROPERTIES
    IMPORTED_LOCATION "${FFTW3_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIR}")

add_library(s1_common STATIC
    src/cli.cpp
    src/packet.cpp
    src/decoding_utils.cpp
    src/signal_processing.cpp
    src/aux_decoding.cpp
    src/state_vectors.cpp
    src/image_formation.cpp
    src/s1_decoder.cpp
    src/metadata.cpp
    src/doppler.cpp
    src/calibration.cpp
)

target_compile_features(s1_common PUBLIC cxx_std_23)
target_link_libraries(s1_common PUBLIC FFTW3::fftw3 OpenMP::OpenMP_CXX PRIVATE nlohmann_json::nlohmann_json)
if(UNIX)
    target_link_libraries(s1_common PUBLIC m)
endif()

add_executable(s1_print src/print_main.cpp)
target_link_libraries(s1_print PRIVATE s1_common)

add_executable(s1_write src/image_write_main.cpp src/image_write.cpp)
target_link_libraries(s1_write PRIVATE s1_common TIFF::TIFF nlohmann_json::nlohmann_json)

foreach(target IN ITEMS s1_common s1_print s1_write)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(${target} PRIVATE -Wall)
    endif()
endforeach()

install(TARGETS s1_print s1_write RUNTIME DESTINATION bin)

include(CTest)
if(BUILD_TESTING)
    foreach(test_name IN ITEMS tops_window range_migration)
        add_executable(test_${test_name} tests/test_${test_name}.cpp)
        target_link_libraries(test_${test_name} PRIVATE s1_common)
        target_include_directories(test_${test_name} PRIVATE src)
        set_target_properties(test_${test_name} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/tests")
        add_test(NAME ${test_name} COMMAND test_${test_name})
    endforeach()
endif()
