#pragma once
#include "puzzle.hpp"
#include <cmath>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>
#ifndef __EMSCRIPTEN__
#include <dlfcn.h>
#endif

namespace rnanvil {

// Optional dlopen(RTLD_LOCAL) wrapper for patched NUPACK 3.0.6 (libnupack_eterna.so)
class NuPackEngine {
    void* handle = nullptr;
    using fn_set_home = void (*)(const char*);
    using fn_fold = int (*)(const char*, int, double, char*, double*);
    using fn_fold_site = int (*)(const char*, int, int, int, int, int, double, char*, double*);
    using fn_energy = int (*)(const char*, const char*, double, double*);
    fn_set_home p_set_home = nullptr;
    fn_fold p_fold = nullptr;
    fn_fold_site p_fold_site = nullptr;
    fn_energy p_energy = nullptr;

public:
    bool available = false;
    std::string home_dir;
    std::mutex mu;  // NUPACK globals are NOT thread-safe

    bool init(const std::string& so_path, const std::string& nupack_home) {
#ifdef __EMSCRIPTEN__
        (void)so_path; (void)nupack_home;
        available = false;
        return false;
#else
        if (so_path.empty() || nupack_home.empty()) return false;
        setenv("NUPACKHOME", nupack_home.c_str(), 1);
        handle = dlopen(so_path.c_str(), RTLD_LOCAL | RTLD_NOW);
        if (!handle) return false;
        p_set_home = reinterpret_cast<fn_set_home>(dlsym(handle, "np_set_home"));
        p_fold = reinterpret_cast<fn_fold>(dlsym(handle, "np_fold"));
        p_fold_site = reinterpret_cast<fn_fold_site>(dlsym(handle, "np_fold_site"));
        p_energy = reinterpret_cast<fn_energy>(dlsym(handle, "np_energy"));
        if (!p_set_home || !p_fold || !p_fold_site || !p_energy) {
            dlclose(handle);
            handle = nullptr;
            return false;
        }
        home_dir = nupack_home;
        p_set_home(home_dir.c_str());
        available = true;
        return true;
#endif
    }

    bool fold(const std::string& seq, bool pseudoknot, std::string& out_struct, double& out_e) {
        if (!available) return false;
        std::lock_guard<std::mutex> lk(mu);
        std::vector<char> buf(seq.size() + 16, 0);
        double e = 0.0;
        int rc = p_fold(seq.c_str(), pseudoknot ? 1 : 0, 37.0, buf.data(), &e);
        if (rc != 0) return false;
        out_struct.assign(buf.data());
        out_e = e;
        return true;
    }

    bool fold_site(const std::string& seq, int i, int p, int j, int q, int bonus_pos,
                   std::string& out_struct, double& out_e) {
        if (!available) return false;
        std::lock_guard<std::mutex> lk(mu);
        std::vector<char> buf(seq.size() + 16, 0);
        double e = 0.0;
        int rc = p_fold_site(seq.c_str(), i, p, j, q, bonus_pos, 37.0, buf.data(), &e);
        if (rc != 0) return false;
        out_struct.assign(buf.data());
        out_e = e;
        return true;
    }

    double energy(const std::string& seq, const std::string& st) {
        if (!available) return 0.0;
        std::lock_guard<std::mutex> lk(mu);
        double e = 0.0;
        if (p_energy(seq.c_str(), st.c_str(), 37.0, &e) != 0) return 1e6;
        return e;
    }

    std::string old_site_fold(const std::string& seq, const StateSpec& st, const std::string& native_s) {
        int n = static_cast<int>(seq.size());
        auto npt = pair_table(native_s);
        std::vector<int> sat(n, -1);
        for (int i = 0; i < n; ++i) {
            int p = st.target_pt[i];
            if (p >= 0 && is_canonical(seq[i], seq[p])) sat[i] = p;
        }
        std::string sat_s(n, '.');
        for (int i = 0; i < n; ++i) if (sat[i] >= 0) sat_s[i] = (sat[i] > i) ? '(' : ')';
        long long e_nat = std::llround(energy(seq, native_s) * 100.0);
        long long e_sat = std::llround(energy(seq, sat_s) * 100.0);
        double bonus_raw = old_site_bonus_kcal(st) * 100.0;
        bool nat_ok = has_old_site(npt, st);
        bool sat_ok = has_old_site(sat, st);
        double en = e_nat + (nat_ok ? bonus_raw : 0.0);
        double es = e_sat + (sat_ok ? bonus_raw : 0.0);
        return (es < en) ? sat_s : native_s;
    }
};

}  // namespace rnanvil
