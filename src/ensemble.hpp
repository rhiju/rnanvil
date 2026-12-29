#pragma once
#include <cmath>
#include <string>
#include <vector>
#ifndef __EMSCRIPTEN__
#include <dlfcn.h>
#else
extern "C" {
float pf_fold(const char*, char*);
void init_pf_fold(int);
void free_pf_arrays();
extern double pf_scale;
extern double* pr;
double* export_bppm();
}
#endif

namespace rnanvil {
// Owned, symmetric, zero-based probabilities. No pointer into Vienna survives
// the call. Like fold(), callers must serialize access to each library.
struct Ensemble {
    static constexpr double kT = 310.15 * 0.00198717;
    double energy = 0;
    std::vector<double> pairs, unpaired;
    double probability(int i, int j) const {
        return j < 0 ? unpaired[i] : pairs[i * unpaired.size() + j];
    }
};

struct PartitionFunctions {
    float (*compute)(const char*, char*) = nullptr;
    void (*init)(int) = nullptr;
    void (*release)() = nullptr;
    double* scale = nullptr;
    double** matrix = nullptr;
    double* (*export_matrix)() = nullptr;

#ifndef __EMSCRIPTEN__
    void load(void* library) {
        compute = reinterpret_cast<decltype(compute)>(dlsym(library, "pf_fold"));
        init = reinterpret_cast<decltype(init)>(dlsym(library, "init_pf_fold"));
        release = reinterpret_cast<decltype(release)>(dlsym(library, "free_pf_arrays"));
        scale = static_cast<double*>(dlsym(library, "pf_scale"));
        matrix = static_cast<double**>(dlsym(library, "pr"));
        export_matrix = reinterpret_cast<decltype(export_matrix)>(dlsym(library, "export_bppm"));
    }
#endif

    bool run(const std::string& s, double mfe, Ensemble& out) const {
        const int n = s.size();
        if (!compute || !release || !scale || (!matrix && !export_matrix) ||
            n < 1 || n > 4000 || !std::isfinite(mfe)) return false;
        Ensemble e;
        e.pairs.resize(n * n);
        e.unpaired.assign(n, 1.);
        std::vector<char> buf(n + 1);
        double saved = *scale;
        *scale = std::exp(-1.07 * mfe / (Ensemble::kT * n));
        if (init) init(n);
        e.energy = compute(s.c_str(), buf.data());
        auto data = export_matrix ? export_matrix() : *matrix;
        bool ok = data && std::isfinite(e.energy);
        for (int i = 0; ok && i < n; ++i) {
            // Vienna's packed one-based iindx[i+1] - (j+1).
            int row = (n-i)*(n-i-1)/2 + n;
            for (int j = i+1; j < n; ++j) {
                double p = data[row-j];
                if (!(p >= 0 && p <= 1.000001)) { ok = false; break; }
                e.pairs[i*n+j] = e.pairs[j*n+i] = p;
                e.unpaired[i] -= p;
                e.unpaired[j] -= p;
            }
            if (e.unpaired[i] < -1e-5) ok = false;
            if (e.unpaired[i] < 0) e.unpaired[i] = 0;
        }
        release();
        *scale = saved;
        if (ok) out = std::move(e);
        return ok;
    }
};
}
