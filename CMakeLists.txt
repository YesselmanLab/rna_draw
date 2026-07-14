cmake_minimum_required(VERSION 3.15...3.27)
# A fixed project name (not `${SKBUILD_PROJECT_NAME}`) so this also
# configures cleanly for a standalone `cmake -B build && cmake --build
# build && ctest --test-dir build` invocation, not only through
# scikit-build-core's `pip install -e .`.
project(rna_draw LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)

# FP REPRODUCIBILITY (cpp-reviewer refinement #1): pin a matched
# floating-point flag on the native library/module so its geometry is
# deterministic (no FMA contraction or expression-reassociation drift
# across builds). Applied to every native target below via
# `RNA_DRAW_FP_FLAGS`.
set(RNA_DRAW_FP_FLAGS -ffp-contract=off)

# pybind11 is a build-system requirement (pyproject.toml [build-system]);
# locate its CMake config via the interpreter that is actually building us,
# rather than relying on scikit-build-core to pre-populate CMAKE_PREFIX_PATH.
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
  OUTPUT_VARIABLE pybind11_DIR
  OUTPUT_STRIP_TRAILING_WHITESPACE
)
find_package(pybind11 CONFIG REQUIRED)

enable_testing()

# ---------------------------------------------------------------------------
# rna_layout: the owned modern-C++ port (Milestone A, cpp-layout-core).
# A self-contained tree (include/rna_layout, src/layout_core) -- no
# ViennaRNA header/symbol dependency. It is the shipped production engine
# (`rna_draw.layout.production`). This slice adds the config-tree/
# bounding-box/wedge construction (Milestone A step 4) on top of the
# foundation value types + geometry/config helpers + the turtle-base engine
# (`rna_layout::layout_turtle`).
# ---------------------------------------------------------------------------
set(RNA_LAYOUT_CORE_SOURCES
  src/layout_core/geometry.cpp
  src/layout_core/config.cpp
  src/layout_core/pair_table.cpp
  src/layout_core/turtle.cpp
  src/layout_core/bounding_boxes.cpp
  src/layout_core/config_tree.cpp
  src/layout_core/bounding_wedge.cpp
  src/layout_core/intersections.cpp
  src/layout_core/intersect_boxes.cpp
  src/layout_core/intersect_tree.cpp
  src/layout_core/broad_phase.cpp
  src/layout_core/nucleotide_coords.cpp
  src/layout_core/resolve_exterior.cpp
  src/layout_core/deltas.cpp
  src/layout_core/config_changes.cpp
  src/layout_core/resolve_siblings.cpp
  src/layout_core/rotation_angle.cpp
  src/layout_core/rotation_angle2.cpp
  src/layout_core/exterior_boxes.cpp
  src/layout_core/resolve_ancestors.cpp
  src/layout_core/optimize.cpp
  src/layout_core/optimize2.cpp
  src/layout_core/resolve.cpp
  src/layout_core/puzzler.cpp
  src/layout_core/debug_dump.cpp
  src/layout_core/batch.cpp
  src/layout_core/overlap_geometry.cpp
  src/layout_core/spatial_hash.cpp
  src/layout_core/overlap_check.cpp
  src/layout_core/overlap_batch.cpp
)

add_library(rna_layout_core STATIC ${RNA_LAYOUT_CORE_SOURCES})
target_include_directories(rna_layout_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_compile_options(rna_layout_core PRIVATE ${RNA_DRAW_FP_FLAGS})

# SPEED lever B1 (`.claude/plans/current-plan-speed.md`): `batch.cpp` uses
# `std::thread`, which needs an explicit pthreads link on some platforms/
# toolchains (a no-op where the standard library already provides it).
find_package(Threads REQUIRED)
target_link_libraries(rna_layout_core PUBLIC Threads::Threads)

pybind11_add_module(_layout_core src/layout_core/bindings.cpp)
target_link_libraries(_layout_core PRIVATE rna_layout_core)
target_compile_options(_layout_core PRIVATE ${RNA_DRAW_FP_FLAGS})

install(TARGETS _layout_core DESTINATION rna_draw)

# ctest unit tests: pure C++, no Python/pybind11 in the loop.
foreach(rna_layout_test_name geometry_test config_test turtle_test tree_test
                             bounding_boxes_test config_tree_test bounding_wedge_test
                             intersections_test intersect_tree_test puzzler_test
                             deltas_test resolve_siblings_test resolve_ancestors_test
                             optimize_test broad_phase_test overlap_geometry_test
                             spatial_hash_test overlap_check_test overlap_batch_test)
  add_executable(${rna_layout_test_name} src/layout_core/tests/${rna_layout_test_name}.cpp)
  target_link_libraries(${rna_layout_test_name} PRIVATE rna_layout_core)
  target_compile_options(${rna_layout_test_name} PRIVATE ${RNA_DRAW_FP_FLAGS})
  add_test(NAME ${rna_layout_test_name} COMMAND ${rna_layout_test_name})
endforeach()
