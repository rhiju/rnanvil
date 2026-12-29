#!/usr/bin/env bash
# Idempotent builder for RNAnvil's open/research folding engine backends.
#
# Usage:
#   bash scripts/install_engines.sh [--prefix DIR] [--engines LIST] [--jobs N] [--build-dir DIR]
#
# Supported --engines items (comma-separated, default: v1,v2,v2site,efold,lfe):
#   v1      Patched ViennaRNA 1.8.5  -> libRNA_eterna.so (single-state + aptamer switches)
#   v2      ViennaRNA 2.1.9          -> libRNA_v2_eterna.so, RNAfold_v2, RNAeval_v2
#   v2site  ViennaRNA 2.4.9          -> vienna2_site (soft-constraint aptamer driver)
#           Override with RNANVIL_V2SITE_VERSION=2.4.18 to reproduce an older build.
#   efold   EternaFold (BSD-3)       -> contrafold, EternaFoldParams.v1
#   lfe     LinearFoldE              -> linearfold_e
#
# Optional licensed engine (not downloaded automatically):
#   NUPACK 3.0.6 — obtain an academic license from https://www.nupack.org/,
#   build libnupack_eterna.so, and set RNANVIL_LIBNP and NUPACKHOME.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PREFIX="$REPO_ROOT/engines"
ENGINES="v1,v2,v2site,efold,lfe"
JOBS=4
BUILD_DIR=""

while [ $# -gt 0 ]; do
  case "$1" in
    --prefix)    PREFIX="$2"; shift 2 ;;
    --engines)   ENGINES="$2"; shift 2 ;;
    --jobs)      JOBS="$2"; shift 2 ;;
    --build-dir) BUILD_DIR="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,18p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 2
      ;;
  esac
done

mkdir -p "$PREFIX"
PREFIX="$(cd "$PREFIX" && pwd)"

CLEANUP_BUILD=0
if [ -z "$BUILD_DIR" ]; then
  BUILD_DIR="$(mktemp -d -t rnanvil-engines-XXXXXX)"
  CLEANUP_BUILD=1
else
  mkdir -p "$BUILD_DIR"
  BUILD_DIR="$(cd "$BUILD_DIR" && pwd)"
fi
cleanup() {
  if [ "$CLEANUP_BUILD" -eq 1 ] && [ -d "$BUILD_DIR" ]; then
    rm -rf "$BUILD_DIR"
  fi
}
trap cleanup EXIT

# --- Platform shims -----------------------------------------------------------
# The recipes below were written for GNU/Linux. macOS differs in five places:
# BSD sed's -i needs an explicit backup suffix; Apple ld has no --no-undefined;
# Apple clang ships no OpenMP; the C++ runtime is libc++, not libstdc++; and
# ViennaRNA 2.4.18 must therefore be configured --disable-openmp.
# Shared libraries keep their .so names on macOS: dlopen() does not care about
# the extension, and every consumer (engine_*.hpp, omni_plugins/*.py) looks for
# libRNA_eterna.so / libRNA_v2_eterna.so by name.
# EternaFold's Makefile hardcodes x86 SIMD flags, which clang rejects on Apple
# silicon / aarch64; strip them there and nowhere else.
case "$(uname -m)" in
  arm64|aarch64) ARM64=1 ;;
  *)             ARM64=0 ;;
esac

case "$(uname -s)" in
  Darwin)
    sed_i()   { sed -i '' "$@"; }
    NOUNDEF="-Wl,-undefined,error"
    OPENMP_CONFIGURE="--disable-openmp"
    OPENMP_LD=""
    CXXLIB="-lc++"
    ;;
  *)
    sed_i()   { sed -i "$@"; }
    NOUNDEF="-Wl,--no-undefined"
    OPENMP_CONFIGURE=""
    OPENMP_LD="-fopenmp"
    CXXLIB="-lstdc++"
    ;;
esac

has_engine() {
  case ",$ENGINES," in
    *,"$1",*) return 0 ;;
    *) return 1 ;;
  esac
}

echo "=== RNAnvil Engine Installer ==="
echo "Prefix   : $PREFIX"
echo "Engines  : $ENGINES"
echo "Build dir: $BUILD_DIR"
echo "Jobs     : $JOBS"

has_pf_inverse() {
  [ -f "$1" ] && nm -g "$1" | awk '
    / T _?pf_fold$/ {pf=1}
    / T _?inverse_fold$/ {inv=1}
    END {exit !(pf && inv)}'
}

# 1. Patched ViennaRNA 1.8.5 (libRNA_eterna.so)
if has_engine v1; then
  if has_pf_inverse "$PREFIX/libRNA_eterna.so"; then
    echo "[v1] Already installed: $PREFIX/libRNA_eterna.so"
  else
    echo "[v1] Building patched ViennaRNA 1.8.5 -> $PREFIX/libRNA_eterna.so"
    cd "$BUILD_DIR"
    curl -fSL -o ViennaRNA-1.8.5.tar.gz \
      https://www.tbi.univie.ac.at/RNA/download/sourcecode/1_8_x/ViennaRNA-1.8.5.tar.gz
    rm -rf ViennaRNA-1.8.5 && tar xzf ViennaRNA-1.8.5.tar.gz
    cd ViennaRNA-1.8.5
    patch -p1 < "$REPO_ROOT/engine_src/vienna1-eterna.patch" || true
    sed_i 's/binding_site_bonus = NULL;/binding_site_bonus = 0;/g' lib/fold.c
    ./configure --without-perl --without-forester --without-kinfold --without-doc \
      CFLAGS='-O3 -fPIC -w -fcommon -fgnu89-inline -std=gnu89'
    gcc -O3 -fPIC -w -fcommon -fgnu89-inline -std=gnu89 -shared "$NOUNDEF" \
      -DHAVE_CONFIG_H -I. -IH -Ilib \
      lib/fold.c lib/inverse.c lib/part_func.c lib/params.c lib/energy_par.c lib/utils.c lib/fold_vars.c lib/read_epars.c \
      -lm -o "$PREFIX/libRNA_eterna.so"
  fi
fi

# 2. ViennaRNA 2.1.9 (libRNA_v2_eterna.so, RNAfold_v2, RNAeval_v2)
if has_engine v2; then
  if [ -f "$PREFIX/libRNA_v2_eterna.so" ] && [ -x "$PREFIX/RNAfold_v2" ] && [ -x "$PREFIX/RNAeval_v2" ]; then
    echo "[v2] Already installed in $PREFIX"
  else
    echo "[v2] Building ViennaRNA 2.1.9 -> libRNA_v2_eterna.so, RNAfold_v2, RNAeval_v2"
    cd "$BUILD_DIR"
    curl -fSL -o ViennaRNA-2.1.9.tar.gz \
      https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_1_x/ViennaRNA-2.1.9.tar.gz
    rm -rf ViennaRNA-2.1.9 && tar xzf ViennaRNA-2.1.9.tar.gz
    cd ViennaRNA-2.1.9
    ./configure --without-perl --without-python --without-kinfold --without-forester --without-doc \
      CFLAGS='-O3 -fPIC -w -fcommon -std=gnu89'
    SRCS="$(ls lib/*.c | grep -v -E 'findpath\.c|move_set\.c|Lfold\.c|svm_utils\.c|aliLfold\.c')"
    # shellcheck disable=SC2086
    gcc -O3 -fPIC -w -fcommon -std=gnu89 -shared -DHAVE_CONFIG_H -I. -IH -Ilib $SRCS -lm \
      -o "$PREFIX/libRNA_v2_eterna.so"
    make -j"$JOBS" -C lib
    make -j"$JOBS" -C Progs RNAfold RNAeval
    cp -f Progs/RNAfold "$PREFIX/RNAfold_v2"
    cp -f Progs/RNAeval "$PREFIX/RNAeval_v2"
    chmod +x "$PREFIX/RNAfold_v2" "$PREFIX/RNAeval_v2"
  fi
fi

# 3. ViennaRNA 2.4.18 soft-constraint aptamer driver (vienna2_site)
if has_engine v2site; then
  if [ -x "$PREFIX/vienna2_site" ] && has_pf_inverse "$PREFIX/libRNA_pf249.so"; then
    echo "[v2site] Already installed: $PREFIX/vienna2_site"
  else
    # 2.4.9, not 2.4.18: eterna-validator/engines/README.md records that 2.4.18
    # "returns a different structure from the game on at least one sequence where
    # 2.1.9, 2.4.3 and 2.4.9 agree with it". The two agree on everything we have
    # measured (4000 random folds, plain and ligand), but prefer the version the
    # validator blesses. The browser module (web/build_wasm.sh) uses 2.4.9 too.
    V2SITE_VER="${RNANVIL_V2SITE_VERSION:-2.4.9}"
    echo "[v2site] Building vienna2_site (ViennaRNA $V2SITE_VER)"
    cd "$BUILD_DIR"
    curl -fSL -o "ViennaRNA-$V2SITE_VER.tar.gz" \
      "https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_4_x/ViennaRNA-$V2SITE_VER.tar.gz"
    rm -rf "ViennaRNA-$V2SITE_VER" && tar xzf "ViennaRNA-$V2SITE_VER.tar.gz"
    cd "ViennaRNA-$V2SITE_VER"
    # shellcheck disable=SC2086
    ./configure --without-perl --without-python --without-python3 --without-kinfold \
      --without-forester --without-rnalocmin --without-doc --with-pic --disable-lto $OPENMP_CONFIGURE \
      CFLAGS='-O2 -w -fcommon' CXXFLAGS='-O2 -w'
    make -j"$JOBS"
    # shellcheck disable=SC2086
    gcc -O2 -w -Isrc "$REPO_ROOT/engine_src/vienna_site_sc.c" src/ViennaRNA/.libs/libRNA.a \
      -lm "$CXXLIB" -lpthread $OPENMP_LD -o "$PREFIX/vienna2_site"
    chmod +x "$PREFIX/vienna2_site"
    # Pull the legacy PF entry points from the same PIC archive as the
    # aptamer helper. The MFE library stays at 2.1.9.
    symbol_prefix=""
    if [ "$(uname -s)" = Darwin ]; then symbol_prefix=_; fi
    # shellcheck disable=SC2086
    gcc -shared "$NOUNDEF" "-Wl,-u,${symbol_prefix}pf_fold" "-Wl,-u,${symbol_prefix}inverse_fold" src/ViennaRNA/.libs/libRNA.a \
      -lm "$CXXLIB" -lpthread $OPENMP_LD -o "$PREFIX/libRNA_pf249.so"
  fi
fi

# 4. EternaFold (BSD-3)
if has_engine efold; then
  cp -f "$REPO_ROOT/engine_src/EternaFoldParams.v1" "$PREFIX/EternaFoldParams.v1"
  if [ -x "$PREFIX/contrafold" ]; then
    echo "[efold] Already installed: $PREFIX/contrafold + EternaFoldParams.v1"
  else
    echo "[efold] Building EternaFold contrafold"
    cd "$BUILD_DIR"
    rm -rf EternaFold
    git clone --depth 1 https://github.com/eternagame/EternaFold EternaFold
    if [ "$ARM64" -eq 1 ]; then
      # Order matters: -msse3/-msse2 before -msse, or the shorter pattern
      # truncates the longer flags into stray "2"/"3" arguments.
      sed_i -e 's/-mfpmath=sse//g' -e 's/-msse3//g' -e 's/-msse2//g' -e 's/-msse//g' \
        EternaFold/src/Makefile
    fi
    make -C EternaFold/src -j"$JOBS"
    cp -f EternaFold/src/contrafold "$PREFIX/contrafold"
    chmod +x "$PREFIX/contrafold"
  fi
fi

# 5. LinearFoldE (pinned commit + EternaFold weights)
if has_engine lfe; then
  if [ -x "$PREFIX/linearfold_e" ]; then
    echo "[lfe] Already installed: $PREFIX/linearfold_e"
  else
    echo "[lfe] Building LinearFoldE (commit 05c9803ae7)"
    cd "$BUILD_DIR"
    rm -rf LinearFold
    git clone https://github.com/LinearFold/LinearFold LinearFold
    cd LinearFold
    git reset --hard 05c9803ae700fc528c82e63cec12ec7c9d3b498a
    cp -f "$REPO_ROOT/engine_src/feature_weight_e.h" src/Utils/feature_weight.h
    g++ src/LinearFold.cpp -std=c++11 -O3 -Dis_cube_pruning -Dis_candidate_list \
      -o "$PREFIX/linearfold_e"
    chmod +x "$PREFIX/linearfold_e"
  fi
fi

echo ""
echo "=== Installed artifacts in $PREFIX ==="
ls -lh "$PREFIX"
echo ""
echo "Note: Optional NUPACK 3.0.6 support requires a separate academic license (https://www.nupack.org/)."
echo "      Once built, set RNANVIL_LIBNP=/path/to/libnupack_eterna.so and NUPACKHOME=/path/to/nupack3.0.6."
echo "INSTALL_ENGINES_OK"
