CXX ?= g++
CXXFLAGS_BASE := -O3 -std=c++17 -fopenmp -Wall -Wno-unused-function -Wno-sign-compare -Wno-missing-field-initializers
LDFLAGS := -ldl -lpthread -lm -fopenmp

SRC := src/main.cpp
HEADERS := $(wildcard src/*.hpp) $(wildcard src/efadj/*.hpp)

.PHONY: all native portable efold_fast wasm test clean

all: native

native: $(SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS_BASE) -Isrc -Isrc/efadj -march=native -o rnanvil $(SRC) $(LDFLAGS)

portable: $(SRC) $(HEADERS)
	$(CXX) $(CXXFLAGS_BASE) -Isrc -Isrc/efadj -mavx2 -mfma -o rnanvil $(SRC) $(LDFLAGS)

efold_fast: omni_plugins/efold_fast.cpp $(HEADERS)
	mkdir -p engines
	$(CXX) -O3 -std=c++17 -mavx2 -mfma -fPIC -shared -Isrc omni_plugins/efold_fast.cpp -o engines/libefold_fast.so
	cp -f engines/libefold_fast.so omni_plugins/libefold_fast.so

wasm:
	bash web/build_wasm.sh

test: rnanvil
	python3 tests/test_smoke.py

clean:
	rm -f rnanvil *.o
