#!/bin/sh
# Build the web editor's folding module (web/src/engine/fold/) from ViennaRNA's source.
# Run from the repository root with Emscripten on the PATH: `npm run wasm:fold` in web/.
# The built module is committed, so this runs only to change the ViennaRNA version or the wrapper.
set -eu
version=2.8.0
source=build-fold/src/ViennaRNA-$version
out=web/src/engine/fold

if [ ! -d "$source" ]; then
  mkdir -p build-fold/src
  curl -L "https://github.com/ViennaRNA/ViennaRNA/releases/download/v$version/ViennaRNA-$version.tar.gz" | tar -xz -C build-fold/src
fi
if [ ! -f "$source/src/ViennaRNA/.libs/libRNA.a" ]; then
  (cd "$source" && emconfigure ./configure --disable-shared --enable-static --disable-openmp --disable-pthreads \
    --disable-lto --disable-simd --disable-mpfr --disable-naview --disable-unittests --disable-check-executables \
    --without-svm --without-gsl --without-swig --without-perl --without-python --without-doc --without-cla \
    --without-check --without-kinfold --without-forester --without-rnalocmin --without-rnaxplorer --without-json \
    --without-tutorial CFLAGS="-O2")
  (cd "$source/src/ViennaRNA" && emmake make -j6)
fi
emcc -O2 src/fold_wasm/rna_fold.c -I"$source/src" "$source/src/ViennaRNA/.libs/libRNA.a" -o "$out/rna_fold.mjs" \
  -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=createRnaFold -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=web,worker,node \
  "-sEXPORTED_FUNCTIONS=['_rf_fold','_malloc','_free']" \
  "-sEXPORTED_RUNTIME_METHODS=['UTF8ToString','stringToUTF8','lengthBytesUTF8']"
cp "$source/license.txt" "$out/VIENNARNA_LICENSE.txt"
