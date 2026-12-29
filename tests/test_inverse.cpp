#include "engine_v1.hpp"
#include "engine_v2.hpp"
#include <cassert>
#include <cstdlib>
#include <iostream>

using namespace rnanvil;

// Probe the globals on the library expected to service this call.
// Non-default sentinels expose leaks hidden by tests using default settings.
template<class Engine>
void check_globals(Engine& engine, const char* path) {
    inverse_detail::Api api{};
#ifdef __EMSCRIPTEN__
    (void)path;
    api.link();
#else
    void* lib = dlopen(path,RTLD_NOW | RTLD_LOCAL);
    assert(lib);
    api.load(lib);
#endif
    assert(api.call);
    {
        using inverse_detail::Scoped;
        char alphabet[21] = "AC";
        Scoped<char*> a(api.alphabet,alphabet);
        Scoped<char> type(api.type,'M');
        Scoped<int> gu(api.gu,1), lp(api.lonely,1), b(api.bt,0),
                    q(api.quit,0), v(api.verbose,1);
        Scoped<float> cost(api.cost,3.25f);
        unsigned short saved[3];
        std::copy_n(api.random_state,3,saved);
        std::string answer;
        double distance;
        assert(engine.inverse_fold("aaaaGAAAaaaa","((((....))))",answer,distance));
        assert(*api.alphabet==alphabet && *api.type=='M');
        assert(*api.gu==1 && *api.lonely==1 && *api.bt==0);
        assert(*api.quit==0 && *api.verbose==1 && *api.cost==3.25f);
        assert(std::equal(saved,saved+3,api.random_state));
    }
#ifndef __EMSCRIPTEN__
    dlclose(lib);
#endif
}

template<class Engine>
void check_inverse(Engine& engine, const char* path) {
    assert(engine.has_inverse() && engine.has_partition());
    std::string answer;
    double distance = -1;
    for (int n : {12,20,30,12}) {
        int h = (n-4)/2;
        std::string target = std::string(h,'(') + "...." + std::string(h,')');
        std::string probe = std::string(h,'G') + "GAAA" + std::string(h,'C');
        std::string before, after;
        double e, e2;
        Ensemble a,b;
        assert(engine.fold(probe,before,e) && engine.partition(probe,e,a));

        // Incompatible guesses opposite both left and right locks force
        // real substitutions. Also leave one entire pair free to change.
        std::string start = probe;
        start[0] = start[n-2] = start[2] = start[n-3] = 'a';
        assert(engine.inverse_fold(start,target,answer,distance,2));
        assert(answer.size() == start.size() && answer.find_first_not_of("ACGU") == std::string::npos);
        assert(answer[0] == 'G' && answer[n-2] == 'C');
        for (int i = 0; i < n; ++i)
            if (std::isupper(start[i])) assert(answer[i] == start[i]);
        assert(distance == 0 && engine.fold(answer,after,e2) && after == target);
        assert(engine.inverse_fold(std::string(n,'a'),target,answer,distance));
        assert(distance >= 0 && std::isfinite(distance));
        assert(answer != std::string(n,'A'));
        assert(engine.fold(probe,after,e2) && before == after);
        assert(std::memcmp(&e,&e2,sizeof(double)) == 0);
        assert(engine.partition(probe,e2,b));
        assert(std::memcmp(&a.energy,&b.energy,sizeof(double)) == 0);
        assert(a.pairs.size() == b.pairs.size() && a.unpaired.size() == b.unpaired.size());
        assert(std::memcmp(a.pairs.data(),b.pairs.data(),a.pairs.size()*sizeof(double)) == 0);
        assert(std::memcmp(a.unpaired.data(),b.unpaired.data(),a.unpaired.size()*sizeof(double)) == 0);
    }
    check_globals(engine,path);
    assert(engine.inverse_fold("GUCGAAAGAC","(((....)))",answer,distance));
    assert(answer=="GUCGAAAGAC");
    assert(!engine.inverse_fold("AAAAA","(...)",answer,distance));
    assert(!engine.inverse_fold("aanna","(...)",answer,distance));
    assert(!engine.inverse_fold("aaaaa","....(",answer,distance));
    assert(!engine.inverse_fold("aaaaa",")...(",answer,distance));
    assert(!engine.inverse_fold("aaaaa",".....",answer,distance,0));
    assert(!engine.inverse_fold("aaaa",".....",answer,distance));
    assert(!engine.inverse_fold(std::string(121,'a'),std::string(121,'.'),answer,distance));
}

int main(int argc, char** argv) {
#if !defined(__EMSCRIPTEN__) || defined(RNANVIL_WASM_V1)
    Vienna1Engine one;
    const char* v1 = argc>1 ? argv[1] : "engines/libRNA_eterna.so";
    assert(one.init(v1));
    check_inverse(one,v1);
#endif
#if !defined(__EMSCRIPTEN__) || defined(RNANVIL_WASM_V2)
    Vienna2Engine two;
    const char* v2 = argc>2 ? argv[2] : std::getenv("RNANVIL_LIBV2");
    if (!v2) v2="engines/libRNA_v2_eterna.so";
    assert(two.init(v2,""));
#ifndef __EMSCRIPTEN__
    if (argc>3) {
        two.load_partition_library(argv[3]);
        assert(two.pf_handle);
        v2=argv[3];
    }
#endif
    check_inverse(two,v2);
#endif
    std::cout << "Inverse checks passed\n";
}
