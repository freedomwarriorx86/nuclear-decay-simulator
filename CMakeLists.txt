cmake_minimum_required(VERSION 3.20)

project(NuclearSimulator LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_executable(nuclear main.cpp)

target_compile_options(nuclear PRIVATE
    -Wall
    -Wextra
    -Wpedantic
)

add_executable(chain chain.cpp)

target_compile_options(chain PRIVATE
    -Wall
    -Wextra
    -Wpedantic
)
