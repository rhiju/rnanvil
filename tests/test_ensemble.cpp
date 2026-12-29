// Expected values from BoltzmannVienna1.safe_partition and
// vienna2_backend.partition. Alternate lengths to catch stale DP arrays.
#include "engine_v1.hpp"
#include "engine_v2.hpp"
#include <cassert>
#include <iostream>
using namespace rnanvil;

template<class Engine>
void check(Engine& engine, bool v1) {
    Ensemble first;
    for (int i : {0,1,0}) {
        const char* seq = i ? "GCGCUUUUGCGC" : "GGGAAACCC";
        double energy, after;
        std::string st, second;
        assert(engine.fold(seq,st,energy));
        Ensemble b;
        assert(engine.partition(seq,energy,b));
        double expected = v1 ? (i ? -5.61520624 : -3.91254854) : (i ? -5.71674347 : -1.61919641);
        double prob = v1 ? (i ? .98618148 : .01274561) : (i ? .97438324 : .52362305);
        assert(std::abs(b.energy - expected)<1e-5);
        assert(std::abs(b.probability(0,st.size()-1) - prob)<1e-5);
        for (int j=0;j<st.size();++j) {
            double sum=b.probability(j,-1);
            for (int k=0;k<st.size();++k) {
                assert(b.probability(j,k)==b.probability(k,j));
                sum+=b.probability(j,k);
            }
            assert(std::abs(sum-1)<1e-5);
        }
        assert(engine.fold(seq,second,after) && second==st && after==energy);
        if (first.pairs.empty()) first=b;
        else if (!i) assert(b.pairs==first.pairs);
    }
}

int main(int argc,char** argv) {
#if !defined(__EMSCRIPTEN__) || defined(RNANVIL_WASM_V1)
    Vienna1Engine one;
    assert(one.init(argc>1 ? argv[1] : "engines/libRNA_eterna.so"));
    check(one,true);
#endif
#if !defined(__EMSCRIPTEN__) || defined(RNANVIL_WASM_V2)
    Vienna2Engine two;
    assert(two.init(argc>2 ? argv[2] : "engines/libRNA_v2_eterna.so",""));
#ifndef __EMSCRIPTEN__
    if (argc>3) two.load_partition_library(argv[3]);
#endif
    check(two,false);
#endif
    std::cout<<"Ensemble checks passed\n";
}
