#!/usr/bin/env bash
# Build WebAssembly modules for RNAnvil (web/wasm/rnanvil.{js,wasm} and web/wasm/rnanvil_v2.{js,wasm}).
#
# Usage:
#   bash web/build_wasm.sh [--permissive-only | --v2-only] [--jobs N]
#
# --permissive-only builds ONLY rnanvil.{js,wasm} with EternaFold + EternaFoldThreshknot + LinearFoldE
# (omitting ViennaRNA 1.8.5 and ViennaRNA 2.4.9).
#   NOTE: this omits ViennaRNA but STILL SHIPS LinearFoldE, which carries its own
#   non-fee license terms -- it is not a "no third-party terms" build. It also leaves
#   any existing rnanvil_v2.{js,wasm} and rnanvil_standalone.html untouched, so do not
#   publish a stale output directory as if it were a cleared subset.
# --v2-only        builds ONLY rnanvil_v2.{js,wasm}, leaving rnanvil.{js,wasm} untouched.
#
# Locates upstream C/C++ sources from $RNANVIL_WASM_SRC_DIR, ~/src/{autokit_switch/third_party,eterna_engines},
# or downloads & patches them into a temporary build dir automatically.

set -euo pipefail

WEB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$WEB_DIR/.." && pwd)"
OUT_DIR="$WEB_DIR/wasm"
BUILD_TMP="$WEB_DIR/build_tmp"
PERMISSIVE_ONLY=0
V2_ONLY=0
JOBS=4

while [ $# -gt 0 ]; do
  case "$1" in
    --permissive-only) PERMISSIVE_ONLY=1; shift ;;
    --v2-only)         V2_ONLY=1; shift ;;
    --jobs)            JOBS="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

# Locate emcc / em++
if ! command -v emcc >/dev/null 2>&1; then
  for cand in "${EMSDK:-}" "$REPO_ROOT/work/emsdk" "$REPO_ROOT/../../rnanvil/work/emsdk" "$HOME/emsdk"; do
    if [ -n "$cand" ] && [ -f "$cand/emsdk_env.sh" ]; then
      # shellcheck disable=SC1090
      EMSDK_QUIET=1 source "$cand/emsdk_env.sh"
      break
    fi
  done
fi
command -v emcc >/dev/null 2>&1 || { echo "ERROR: emcc not found. Install emsdk or set EMSDK=/path/to/emsdk." >&2; exit 1; }
command -v em++ >/dev/null 2>&1 || { echo "ERROR: em++ not found." >&2; exit 1; }

mkdir -p "$OUT_DIR" "$BUILD_TMP"
echo "=== RNAnvil WebAssembly Build ==="
echo "emcc: $(emcc --version | head -n 1)"
echo "out : $OUT_DIR"
echo "tmp : $BUILD_TMP"
echo "mode: $([ "$PERMISSIVE_ONLY" -eq 1 ] && echo permissive-only || { [ "$V2_ONLY" -eq 1 ] && echo v2-only || echo full; })"

# Everything down to the rnanvil.js link builds Module 1 only; --v2-only skips it
# so that iterating on the Vienna2 module leaves rnanvil.{js,wasm} untouched.
if [ "$V2_ONLY" -eq 0 ]; then
# --- Helper: locate or fetch LinearFold source (commit 05c9803ae7) ---
LFE_SRC="$BUILD_TMP/LinearFold"
if [ ! -f "$LFE_SRC/src/LinearFold.cpp" ]; then
  if [ -f "${RNANVIL_WASM_SRC_DIR:-}/LinearFold/src/LinearFold.cpp" ]; then
    cp -a "$RNANVIL_WASM_SRC_DIR/LinearFold" "$LFE_SRC"
  elif [ -f "$HOME/src/eterna_engines/LinearFold/src/LinearFold.cpp" ]; then
    cp -a "$HOME/src/eterna_engines/LinearFold" "$LFE_SRC"
  else
    echo "[fetch] Cloning LinearFold (05c9803ae7)..."
    git clone https://github.com/LinearFold/LinearFold "$LFE_SRC"
    (cd "$LFE_SRC" && git reset --hard 05c9803ae700fc528c82e63cec12ec7c9d3b498a)
  fi
fi
cp -f "$REPO_ROOT/engine_src/feature_weight_e.h" "$LFE_SRC/src/Utils/feature_weight.h"

# --- Compile LinearFoldE in-process object ---
echo "[build] Compiling LinearFoldE (in-process)..."
em++ -O3 -std=c++17 -Dis_cube_pruning -Dis_candidate_list -Wno-deprecated-declarations -Wno-unused-result \
  -I"$LFE_SRC/src" -c "$REPO_ROOT/src/lfe_inproc.cpp" -o "$BUILD_TMP/lfe_inproc.o"

# --- Build Module 1: rnanvil.{js,wasm} (EternaFold + EFTK + LinearFoldE [+ Vienna 1.8.5 patched]) ---
V1_OBJS=()
V1_FLAGS="-DRNANVIL_WASM_LFE"
if [ "$PERMISSIVE_ONLY" -eq 0 ]; then
  V1_SRC="$BUILD_TMP/ViennaRNA-1.8.5"
  if [ ! -f "$V1_SRC/lib/fold.c" ]; then
    if [ -f "${RNANVIL_WASM_SRC_DIR:-}/ViennaRNA-1.8.5/lib/fold.c" ]; then
      cp -a "$RNANVIL_WASM_SRC_DIR/ViennaRNA-1.8.5" "$V1_SRC"
    elif [ -f "$HOME/src/autokit_switch/third_party/ViennaRNA-1.8.5/lib/fold.c" ]; then
      cp -a "$HOME/src/autokit_switch/third_party/ViennaRNA-1.8.5" "$V1_SRC"
    elif [ -f "$HOME/src/eterna_switch_engine/ViennaRNA-1.8.5/lib/fold.c" ]; then
      cp -a "$HOME/src/eterna_switch_engine/ViennaRNA-1.8.5" "$V1_SRC"
    else
      echo "[fetch] Downloading ViennaRNA-1.8.5..."
      curl -fSL -o "$BUILD_TMP/v185.tar.gz" \
        https://www.tbi.univie.ac.at/RNA/download/sourcecode/1_8_x/ViennaRNA-1.8.5.tar.gz
      tar xzf "$BUILD_TMP/v185.tar.gz" -C "$BUILD_TMP"
      (cd "$V1_SRC" && patch -p1 < "$REPO_ROOT/engine_src/vienna1-eterna.patch" || true)
    fi
  fi
  # Minimal wasm32 config.h for ViennaRNA 1.8.5
  if [ ! -f "$V1_SRC/config.h" ]; then
    cat > "$V1_SRC/config.h" <<'EOF'
#define HAVE_ERAND48 1
#define HAVE_STRDUP 1
#define HAVE_STRSTR 1
#define HAVE_STDLIB_H 1
#define HAVE_STRING_H 1
#define HAVE_UNISTD_H 1
#define HAVE_MALLOC_H 1
#define HAVE_MATH_H 1
#define HAVE_LIMITS_H 1
#define HAVE_FLOAT_H 1
#define PACKAGE_VERSION "1.8.5"
EOF
  fi
  echo "[build] Compiling patched ViennaRNA 1.8.5 core..."
  # Fix NULL -> 0 in EternaJS patch for strict Clang 20+ int-conversion checks
  sed -i 's/binding_site_bonus = NULL;/binding_site_bonus = 0;/g' "$V1_SRC/lib/fold.c"
  for cfile in fold.c inverse.c part_func.c params.c energy_par.c utils.c fold_vars.c read_epars.c; do
    obj="$BUILD_TMP/v1_${cfile%.c}.o"
    emcc -O3 -w -fcommon -fgnu89-inline -std=gnu89 -Wno-int-conversion -DHAVE_CONFIG_H \
      -I"$V1_SRC" -I"$V1_SRC/H" -I"$V1_SRC/lib" \
      -c "$V1_SRC/lib/$cfile" -o "$obj"
    V1_OBJS+=("$obj")
  done
  V1_FLAGS="-DRNANVIL_WASM_V1 -DRNANVIL_WASM_LFE"
fi

echo "[build] Compiling & linking web/wasm/rnanvil.{js,wasm}..."
em++ -O3 -std=c++17 -Wno-unused-function -Wno-sign-compare -Wno-missing-field-initializers \
  $V1_FLAGS -I"$REPO_ROOT/src" -I"$REPO_ROOT/src/efadj" \
  -c "$REPO_ROOT/src/wasm_api.cpp" -o "$BUILD_TMP/wasm_api_v1.o"

em++ -O3 \
  "$BUILD_TMP/wasm_api_v1.o" "$BUILD_TMP/lfe_inproc.o" "${V1_OBJS[@]}" \
  --embed-file "$REPO_ROOT/engine_src/EternaFoldParams.v1@/EternaFoldParams.v1" \
  -sMODULARIZE=1 \
  -sEXPORT_NAME=createRNAnvilModule \
  -sALLOW_MEMORY_GROWTH=1 \
  -sINITIAL_MEMORY=67108864 \
  -sSTACK_SIZE=4194304 \
  -sENVIRONMENT=web,worker,node \
  -sEXPORTED_FUNCTIONS='["_rnanvil_info_json","_rnanvil_eval_json","_rnanvil_solve_json","_rnanvil_solve_v2_json"]' \
  -sEXPORTED_RUNTIME_METHODS='["ccall","cwrap","UTF8ToString"]' \
  -o "$OUT_DIR/rnanvil.js"
fi   # end Module 1 (--v2-only)

# --- Build Module 2: rnanvil_v2.{js,wasm} (ViennaRNA 2.4.9) ---
#
# Built from 2.4.9 rather than 2.1.9 so that ligand (aptamer) states work in the
# browser. The bonus is a soft constraint, which needs ViennaRNA >= 2.4; natively
# RNAnvil gets it by piping to the separate vienna2_site driver, but Emscripten
# has no subprocesses, so engine_v2.hpp previously returned false for every
# Vienna2 aptamer state and multi-state Vienna2 switches were unsolvable here.
# Linking 2.4.9 in gives both paths from one module, with no patched ViennaRNA.
#
# 2.4.9 specifically: eterna-validator/engines/README.md records that 2.4.18
# "returns a different structure from the game on at least one sequence where
# 2.1.9, 2.4.3 and 2.4.9 agree with it". Verified identical to stock 2.1.9 on
# 4000 random folds (plain and ligand) and on every state of the published
# Vienna2 switches 16666585, 16667398 and 16663785.
V2_VER="${RNANVIL_V2_VERSION:-2.4.9}"
if [ "$PERMISSIVE_ONLY" -eq 0 ]; then
  V2_SRC="$BUILD_TMP/ViennaRNA-$V2_VER"
  if [ ! -f "$V2_SRC/src/ViennaRNA/fold.c" ]; then
    if [ -f "${RNANVIL_WASM_SRC_DIR:-}/ViennaRNA-$V2_VER/src/ViennaRNA/fold.c" ]; then
      cp -a "$RNANVIL_WASM_SRC_DIR/ViennaRNA-$V2_VER" "$V2_SRC"
    else
      echo "[fetch] Downloading ViennaRNA-$V2_VER..."
      curl -fSL -o "$BUILD_TMP/v2.tar.gz" \
        "https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_4_x/ViennaRNA-$V2_VER.tar.gz"
      tar xzf "$BUILD_TMP/v2.tar.gz" -C "$BUILD_TMP"
    fi
  fi
  if [ ! -f "$V2_SRC/src/ViennaRNA/libRNA.a" ]; then
    echo "[build] Configuring & compiling ViennaRNA $V2_VER for wasm..."
    # 2.4.x ships a config.sub predating wasm32, so --host=wasm32-unknown-emscripten
    # is rejected. Claiming a 32-bit host puts configure in cross-compile mode
    # (no run-tests) with the right pointer width, which is all that matters here.
    ( cd "$V2_SRC" && emconfigure ./configure \
        --host=i686-linux \
        --without-perl --without-python --without-python3 --without-swig \
        --without-kinfold --without-forester --without-rnalocmin --without-doc \
        --disable-lto --disable-openmp --disable-pthreads --disable-shared \
        CFLAGS='-O3 -w -fcommon' CXXFLAGS='-O3 -w' > "$BUILD_TMP/v2_configure.log" 2>&1 \
      && emmake make -j"${JOBS:-4}" -C src/ViennaRNA > "$BUILD_TMP/v2_make.log" 2>&1 )
  fi
  echo "[build] Compiling the ligand soft-constraint shim..."
  emcc -O3 -w -DVIENNA_SITE_SC_LIB -I"$V2_SRC/src" \
    -c "$REPO_ROOT/engine_src/vienna_site_sc.c" -o "$BUILD_TMP/v2_site_sc.o"

  echo "[build] Compiling & linking web/wasm/rnanvil_v2.{js,wasm}..."
  em++ -O3 -std=c++17 -Wno-unused-function -Wno-sign-compare -Wno-missing-field-initializers \
    -DRNANVIL_WASM_V2 -I"$REPO_ROOT/src" \
    -c "$REPO_ROOT/src/wasm_api.cpp" -o "$BUILD_TMP/wasm_api_v2.o"

  em++ -O3 \
    "$BUILD_TMP/wasm_api_v2.o" "$BUILD_TMP/v2_site_sc.o" "$V2_SRC/src/ViennaRNA/libRNA.a" \
    -sMODULARIZE=1 \
    -sEXPORT_NAME=createRNAnvilV2Module \
    -sALLOW_MEMORY_GROWTH=1 \
    -sINITIAL_MEMORY=67108864 \
    -sSTACK_SIZE=4194304 \
    -sENVIRONMENT=web,worker,node \
    -sEXPORTED_FUNCTIONS='["_rnanvil_info_json","_rnanvil_eval_json","_rnanvil_solve_json","_rnanvil_solve_v2_json"]' \
    -sEXPORTED_RUNTIME_METHODS='["ccall","cwrap","UTF8ToString"]' \
    -o "$OUT_DIR/rnanvil_v2.js"
fi

echo ""
echo "=== Built WASM Artifacts ==="
ls -lh "$OUT_DIR"
if [ "$PERMISSIVE_ONLY" -eq 0 ] && command -v python3 >/dev/null 2>&1 \
   && [ -f "$WEB_DIR/bundle_single_html.py" ] \
   && [ -f "$OUT_DIR/rnanvil.wasm" ] && [ -f "$OUT_DIR/rnanvil_v2.wasm" ]; then
  echo "[bundle] Updating web/rnanvil_standalone.html..."
  python3 "$WEB_DIR/bundle_single_html.py"
fi
echo "WASM_BUILD_OK"
