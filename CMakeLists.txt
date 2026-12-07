cmake_minimum_required(VERSION 3.24)
project(BlackSaturnGR VERSION 2.0.0 LANGUAGES CXX)

option(SATURN_FETCH_SDL "Download SDL3 when no installed SDK is found" ON)

find_package(SDL3 3.2 CONFIG QUIET)

if(NOT TARGET SDL3::SDL3)
    if(NOT SATURN_FETCH_SDL)
        message(FATAL_ERROR "SDL3 >= 3.2 was not found. Set SDL3_DIR or CMAKE_PREFIX_PATH, or enable SATURN_FETCH_SDL.")
    endif()
    include(FetchContent)
    set(SDL_STATIC ON CACHE BOOL "" FORCE)
    set(SDL_SHARED OFF CACHE BOOL "" FORCE)
    set(SDL_TEST_LIBRARY OFF CACHE BOOL "" FORCE)
    set(SDL_TESTS OFF CACHE BOOL "" FORCE)
    set(SDL_EXAMPLES OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(SDL3
        URL https://github.com/libsdl-org/SDL/releases/download/release-3.4.22/SDL3-3.4.22.tar.gz
        URL_HASH SHA256=60311d7eb782ba4db8dcf29c01c25e04071973a464a31dd96016dcdbe3ec9427
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    )
    FetchContent_MakeAvailable(SDL3)
endif()

find_package(Threads REQUIRED)

add_executable(black_saturn main.cpp)
target_compile_features(black_saturn PRIVATE cxx_std_17)
set_target_properties(black_saturn PROPERTIES CXX_EXTENSIONS OFF)
target_link_libraries(black_saturn PRIVATE SDL3::SDL3 Threads::Threads)

if(MSVC)
    target_compile_options(black_saturn PRIVATE /W4 /utf-8)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(black_saturn PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(WIN32 AND TARGET SDL3::SDL3-shared)
    add_custom_command(TARGET black_saturn POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_FILE:SDL3::SDL3-shared>
            $<TARGET_FILE_DIR:black_saturn>
        VERBATIM
    )
endif()

include(CTest)
if(BUILD_TESTING)
    add_test(NAME numerical COMMAND black_saturn --self-test)
endif()
