cmake_minimum_required(VERSION 3.15)
project(objcryst_python_intrusive_fixture CXX)

find_package(Python 3.8 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(nanobind CONFIG REQUIRED)
find_package(Threads REQUIRED)

# Keep the counter build pure C++14, with no Python or nanobind include path.
add_library(counter STATIC ../../ObjCryst/RefinableObj/IntrusiveRef.cpp)
set_target_properties(counter PROPERTIES CXX_STANDARD 14 CXX_STANDARD_REQUIRED ON POSITION_INDEPENDENT_CODE ON)
target_include_directories(counter PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/../..)

nanobind_add_module(intrusive_fixture NB_STATIC bindings.cpp)
target_link_libraries(intrusive_fixture PRIVATE counter Threads::Threads)
