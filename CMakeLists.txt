cmake_minimum_required(VERSION 3.15...3.27)
# A fixed project name (not `${SKBUILD_PROJECT_NAME}`) so this also
# configures cleanly for a standalone `cmake -B build && cmake --build
# build && ctest --test-dir build` invocation, not only through
# scikit-build-core's `pip install -e .`.
project(rna_draw LANGUAGES CXX C)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Two consumers of ONE engine: the pybind11 module for Python (default) and
# a WebAssembly module for the web editor (`emcmake cmake -B build-wasm`,
# detected via the Emscripten toolchain's EMSCRIPTEN variable). The WASM
# build has no Python in the loop and skips the std::thread batch files.
if(NOT EMSCRIPTEN)
  find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
endif()

# FP REPRODUCIBILITY (cpp-reviewer refinement #1): pin a matched
# floating-point flag on the native library/module so its geometry is
# deterministic (no FMA contraction or expression-reassociation drift
# across builds). Applied to every native target below via
# `RNA_DRAW_FP_FLAGS`.
if(MSVC)
  set(RNA_DRAW_FP_FLAGS /fp:precise)
else()
  set(RNA_DRAW_FP_FLAGS -ffp-contract=off)
endif()

# pybind11 is a build-system requirement (pyproject.toml [build-system]);
# locate its CMake config via the interpreter that is actually building us,
# rather than relying on scikit-build-core to pre-populate CMAKE_PREFIX_PATH.
if(NOT EMSCRIPTEN)
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
    OUTPUT_VARIABLE pybind11_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
  )
  find_package(pybind11 CONFIG REQUIRED)
endif()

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
  src/layout_core/overlap_geometry.cpp
  src/layout_core/spatial_hash.cpp
  src/layout_core/overlap_check.cpp
  src/layout_core/structure_tree.cpp
  src/layout_core/postpass.cpp
  src/layout_core/tighten_loops.cpp
  src/layout_core/edit.cpp
  src/layout_core/structure_io.cpp
  src/layout_core/reactivity_io.cpp
  src/layout_core/render_svg.cpp
  src/layout_core/fallback.cpp
  src/layout_core/pipeline.cpp
  src/layout_core/exterior_shape.cpp
  src/layout_core/diagrams.cpp
  src/layout_core/orient.cpp
  src/layout_core/constructive_geometry.cpp
  src/layout_core/constructive_envelope.cpp
  src/layout_core/constructive_compaction.cpp
  src/layout_core/constructive_area_min.cpp
  src/layout_core/constructive_engine.cpp
  src/layout_core/pseudoknot_parsing.cpp
  src/layout_core/pseudoknot_extraction.cpp
  src/layout_core/pseudoknot_placement.cpp
  src/layout_core/pseudoknot_proximity.cpp
  src/layout_core/pseudoknot_docking.cpp
  src/layout_core/pseudoknot_routing.cpp
  src/layout_core/pseudoknot_validate.cpp
  src/layout_core/pseudoknot_engine.cpp
)
# The std::thread batch entry points (SPEED lever B1) stay native-only: the
# WASM build is single-threaded and reaches the engine one call at a time.
if(NOT EMSCRIPTEN)
  list(APPEND RNA_LAYOUT_CORE_SOURCES
    src/layout_core/batch.cpp
    src/layout_core/overlap_batch.cpp
  )
endif()

add_library(rna_layout_core STATIC ${RNA_LAYOUT_CORE_SOURCES})
# The Python extension is a shared module: on Linux its static inputs must be position independent.
set_target_properties(rna_layout_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(rna_layout_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_compile_options(rna_layout_core PRIVATE ${RNA_DRAW_FP_FLAGS})

if(EMSCRIPTEN)
  # WebAssembly module for the web editor: a flat C ABI (bindings_wasm.cpp)
  # over the same static library. ES6 module, caller-owned buffers on the
  # module heap, growable memory for 5,000-nt structures.
  add_executable(rna_layout_wasm src/layout_core/bindings_wasm.cpp)
  target_link_libraries(rna_layout_wasm PRIVATE rna_layout_core)
  target_compile_options(rna_layout_wasm PRIVATE ${RNA_DRAW_FP_FLAGS} -fwasm-exceptions)
  target_compile_options(rna_layout_core PRIVATE -fwasm-exceptions)
  set_target_properties(rna_layout_wasm PROPERTIES OUTPUT_NAME rna_layout SUFFIX .mjs)
  target_link_options(rna_layout_wasm PRIVATE
    -fwasm-exceptions
    -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=createRnaLayout
    -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=web,worker,node
    "-sEXPORTED_FUNCTIONS=['_rl_last_error','_rl_structure_length','_rl_layout_puzzler','_rl_check_overlaps_count','_rl_check_overlaps_report','_rl_check_routed_lines','_rl_layout_guaranteed','_rl_last_pair_map','_rl_last_crossing_pairs','_rl_last_crossing_lines','_rl_parent_opener','_rl_loop_ring','_rl_loop_center','_rl_swing_limits','_rl_rotate_helix','_rl_flip_helix','_rl_move_branch','_rl_translate','_rl_flip_drawing','_rl_scale_drawing','_rl_principal_angle','_rl_orient_drawing','_rl_parse_structure','_rl_parsed_field','_rl_strict_pair_map','_rl_parse_reactivity','_rl_reactivity_table','_rl_reactivity_text','_rl_align_reactivity','_malloc','_free']"
    "-sEXPORTED_RUNTIME_METHODS=['cwrap','HEAPF64','HEAP32','UTF8ToString']"
  )
else()
  # SPEED lever B1 (`.claude/plans/current-plan-speed.md`): `batch.cpp` uses
  # `std::thread`, which needs an explicit pthreads link on some platforms/
  # toolchains (a no-op where the standard library already provides it).
  find_package(Threads REQUIRED)
  target_link_libraries(rna_layout_core PUBLIC Threads::Threads)

  pybind11_add_module(_layout_core src/layout_core/bindings.cpp)
  target_link_libraries(_layout_core PRIVATE rna_layout_core)
  target_compile_options(_layout_core PRIVATE ${RNA_DRAW_FP_FLAGS})

  install(TARGETS _layout_core DESTINATION rna_draw)

  # ctest unit tests: pure C++, no Python/pybind11 in the loop. A pip install
  # (scikit-build-core sets SKBUILD) builds the module only: the 42 test
  # programs took most of the time of an install from source.
  if(SKBUILD)
    return()
  endif()
  foreach(rna_layout_test_name geometry_test config_test turtle_test tree_test
                               bounding_boxes_test config_tree_test bounding_wedge_test
                               intersections_test intersect_tree_test puzzler_test
                               deltas_test resolve_siblings_test resolve_ancestors_test
                               optimize_test broad_phase_test overlap_geometry_test
                               spatial_hash_test overlap_check_test overlap_batch_test
                               structure_tree_test postpass_test edit_test structure_io_test
                               reactivity_io_test render_svg_test
                               fallback_test pipeline_test exterior_shape_test
                               diagrams_test orient_test constructive_geometry_test
                               constructive_envelope_test constructive_compaction_test
                               constructive_area_min_test constructive_engine_test
                               pseudoknot_parsing_test pseudoknot_extraction_test
                               pseudoknot_placement_test pseudoknot_proximity_test
                               pseudoknot_routing_test pseudoknot_validate_test
                               pseudoknot_engine_test)
    add_executable(${rna_layout_test_name} src/layout_core/tests/${rna_layout_test_name}.cpp)
    target_link_libraries(${rna_layout_test_name} PRIVATE rna_layout_core)
    target_compile_options(${rna_layout_test_name} PRIVATE ${RNA_DRAW_FP_FLAGS})
    # Tests that read repo fixtures (e.g. the mockup scene JSON) find them here.
    target_compile_definitions(${rna_layout_test_name}
                               PRIVATE RNA_DRAW_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
    add_test(NAME ${rna_layout_test_name} COMMAND ${rna_layout_test_name})
  endforeach()
endif()
