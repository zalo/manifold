# Copyright 2026 The Manifold Authors.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# https://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# Shapes that are made with the public functions of Manifold only. This is a
# part of Manifold's build with MANIFOLD_FEATURES, and also a project of its own
# for a Manifold that is installed.
cmake_minimum_required(VERSION 3.18)

if(NOT TARGET manifold)
  project(manifold_features LANGUAGES CXX)
  include(GNUInstallDirs)
  option(CMAKE_BUILD_TYPE "Build type" Release)
  option(MANIFOLD_TEST "Enable testing suite" ON)
  find_package(manifold REQUIRED)
  set(MANIFOLD_LIBRARY manifold::manifold)
else()
  set(MANIFOLD_LIBRARY manifold)
endif()

add_library(manifold_features src/fillet.cpp)
add_library(manifold::features ALIAS manifold_features)
target_link_libraries(manifold_features PUBLIC ${MANIFOLD_LIBRARY})
target_compile_features(manifold_features PUBLIC cxx_std_17)
target_compile_options(manifold_features PRIVATE ${MANIFOLD_FLAGS})
target_include_directories(
  manifold_features
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
set_target_properties(
  manifold_features
  PROPERTIES EXPORT_NAME features WINDOWS_EXPORT_ALL_SYMBOLS ON
)

# find_package(manifold_features) also finds Manifold.
set(CONFIG_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/manifold_features)
install(TARGETS manifold_features EXPORT manifold_featuresTargets)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(
  EXPORT manifold_featuresTargets
  NAMESPACE manifold::
  DESTINATION ${CONFIG_DIR}
)
install(FILES manifold_featuresConfig.cmake DESTINATION ${CONFIG_DIR})

if(MANIFOLD_TEST)
  if(NOT TARGET GTest::gtest_main)
    find_package(GTest REQUIRED)
  endif()
  enable_testing()
  add_executable(manifold_features_test test/fillet_test.cpp)
  target_link_libraries(
    manifold_features_test
    PRIVATE manifold_features GTest::gtest_main
  )
  target_compile_options(manifold_features_test PRIVATE ${MANIFOLD_FLAGS})
  add_test(NAME manifold_features_test COMMAND manifold_features_test)
endif()

# The JS binding: fillet() next to the functions of Manifold's own module.
if(TARGET manifoldjs)
  set(JS ${CMAKE_CURRENT_SOURCE_DIR}/wasm/fillet.js)
  target_sources(
    manifoldjs
    PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/wasm/fillet.cpp
  )
  target_link_libraries(manifoldjs PRIVATE manifold_features)
  target_link_options(manifoldjs PRIVATE "SHELL:--pre-js ${JS}")
  set_property(TARGET manifoldjs APPEND PROPERTY LINK_DEPENDS ${JS})
  if(MANIFOLD_TEST)
    add_test(
      NAME manifold_features_js_test
      COMMAND
        node ${CMAKE_CURRENT_SOURCE_DIR}/test/fillet_test.mjs
        $<TARGET_FILE_DIR:manifoldjs>/manifold.js
    )
  endif()
endif()
