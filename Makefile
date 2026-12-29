CXX ?= g++
OPENMP ?= auto
ifeq ($(OPENMP),auto)
  use_omp := $(shell printf '\#include <omp.h>\nint main(){return omp_get_thread_num();}\n' | $(CXX) -x c++ -fopenmp -o /dev/null - >/dev/null 2>&1 && echo 1)
else
  use_omp := $(OPENMP)
endif
ifneq (,$(filter x86_64% amd64%,$(shell $(CXX) -dumpmachine)))
  PORTABLE_FLAGS := -mavx2 -mfma
endif
ifeq ($(use_omp),1)
  OMP_FLAGS := -fopenmp
  INPUT = $(SRC)
else
  # main.cpp includes omp.h unconditionally. The headers provide serial
  # fallbacks when _OPENMP is absent, so omit that include for this build.
  SOURCE_FILTER = sed '/^\#include <omp.h>/d' $(SRC) |
  INPUT := -x c++ -
  OMP_FLAGS := -Wno-unknown-pragmas
endif

CXXFLAGS_BASE := -O3 -std=c++17 $(OMP_FLAGS) -Wall -Wno-unused-function -Wno-sign-compare -Wno-missing-field-initializers
LDFLAGS := -ldl -lpthread -lm $(OMP_FLAGS)

SRC := src/main.cpp
HEADERS := $(wildcard src/*.hpp) $(wildcard src/efadj/*.hpp)

.PHONY: all native portable efold_fast wasm test clean

all: native

native: $(SRC) $(HEADERS)
	$(SOURCE_FILTER) $(CXX) $(CXXFLAGS_BASE) -Isrc -Isrc/efadj -march=native -o rnanvil $(INPUT) $(LDFLAGS)

portable: $(SRC) $(HEADERS)
	$(SOURCE_FILTER) $(CXX) $(CXXFLAGS_BASE) -Isrc -Isrc/efadj $(PORTABLE_FLAGS) -o rnanvil $(INPUT) $(LDFLAGS)

efold_fast: omni_plugins/efold_fast.cpp $(HEADERS)
	mkdir -p engines
	$(CXX) -O3 -std=c++17 $(PORTABLE_FLAGS) -fPIC -shared -Isrc omni_plugins/efold_fast.cpp -o engines/libefold_fast.so
	cp -f engines/libefold_fast.so omni_plugins/libefold_fast.so

wasm:
	bash web/build_wasm.sh

test: rnanvil
	python3 tests/test_smoke.py

clean:
	rm -f rnanvil *.o
