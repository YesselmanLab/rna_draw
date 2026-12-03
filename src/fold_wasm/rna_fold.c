/**
 * @file rna_fold.c
 * @brief The folding module of the web editor: ViennaRNA's minimum free energy fold, and nothing else.
 *
 * Built apart from the layout engine (build.sh beside this file), which holds no ViennaRNA code.
 * ViennaRNA is under its own licence (web/src/engine/fold/VIENNARNA_LICENSE.txt).
 */
#include <emscripten/emscripten.h>

#include <ViennaRNA/fold.h>

/**
 * Fold @p sequence (A, C, G, U or T; one strand) and write its dot-bracket structure, as long as
 * the sequence, and a terminating NUL into @p structure.
 *
 * @return The minimum free energy in kcal/mol.
 */
EMSCRIPTEN_KEEPALIVE
float rf_fold(const char* sequence, char* structure) { return vrna_fold(sequence, structure); }
