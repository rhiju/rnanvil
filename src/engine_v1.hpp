#pragma once
#include "ensemble.hpp"
#include "puzzle.hpp"
#include "validator.hpp"
#include <cmath>
#include <cctype>
#include <type_traits>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>
#if !defined(__EMSCRIPTEN__)
#include <dlfcn.h>
#include <fcntl.h>
#include <unistd.h>
#elif defined(RNANVIL_WASM_V1)
extern "C" {
float fold(const char* string, char* structure);
float fold_with_binding_site(const char* string, char* structure, int i, int p, int j, int q, int bonus);
float energy_of_struct(const char* string, const char* structure);
int energy_of_struct_pt(const char* string, short* ptable, short* s, short* s1);
void initialize_fold(int length);
void update_fold_params(void);
extern int dangles;
extern double temperature;
extern int fold_constrained;
}
#endif

namespace rnanvil {

// The V2 PF library owns a different copy of every global from the MFE
// library. Bind the entire inverse API from a single handle in both engines.
namespace inverse_detail {
#if defined(RNANVIL_WASM_V1) || defined(RNANVIL_WASM_V2)
extern "C" {
float inverse_fold(char*, char*);
extern int give_up, inv_verbose, dangles, fold_constrained, noLonelyPairs;
extern int noGU, no_closingGU, do_backtrack, energy_set, cut_point, eos_debug;
extern char backtrack_type, *symbolset, *nonstandards;
extern float final_cost;
extern double temperature;
extern unsigned short xsubi[3];
}
#endif

template<class T> struct Scoped {
    T* ptr;
    T saved;
    Scoped(T* p, T value) : ptr(p), saved(*p) { *p = value; }
    ~Scoped() { *ptr = saved; }
};

struct Api {
    float (*call)(char*,char*) = nullptr;
    int *quit, *verbose, *dang, *constrained, *lonely, *gu, *closing, *bt, *set, *cut, *debug;
    char *type, **alphabet, **extra;
    float* cost;
    double* temp;
    unsigned short* random_state;

#if defined(RNANVIL_WASM_V1) || defined(RNANVIL_WASM_V2)
    void link() {
        *this = {inverse_fold, &give_up, &inv_verbose, &dangles, &fold_constrained,
                 &noLonelyPairs, &noGU, &no_closingGU, &do_backtrack, &energy_set,
                 &cut_point, &eos_debug, &backtrack_type, &symbolset, &nonstandards,
                 &final_cost, &temperature, xsubi};
    }
#elif !defined(__EMSCRIPTEN__)
    void load(void* lib) {
        Api a{};
        auto bind = [lib](auto& ptr, const char* name) {
            ptr = reinterpret_cast<std::remove_reference_t<decltype(ptr)>>(dlsym(lib,name));
            return ptr != nullptr;
        };
        if (bind(a.call,"inverse_fold") && bind(a.quit,"give_up") && bind(a.verbose,"inv_verbose") &&
            bind(a.dang,"dangles") && bind(a.constrained,"fold_constrained") &&
            (bind(a.lonely,"noLonelyPairs") || bind(a.lonely,"noLP")) && bind(a.gu,"noGU") &&
            bind(a.closing,"no_closingGU") && bind(a.bt,"do_backtrack") && bind(a.set,"energy_set") &&
            bind(a.cut,"cut_point") && bind(a.debug,"eos_debug") && bind(a.type,"backtrack_type") &&
            bind(a.alphabet,"symbolset") && bind(a.extra,"nonstandards") && bind(a.cost,"final_cost") &&
            bind(a.temp,"temperature") && bind(a.random_state,"xsubi")) *this = a;
    }
#endif

    // Both legacy implementations use isupper() to select MUTABLE bases.
    // Their paired move tests only the right endpoint and writes both.
    // Canonicalize half-locked pairs and pin both ends for the walk.
    static bool prepare(std::string& s, const std::string& target) {
        if (s.empty() || s.size() > 120 || s.size() != target.size() ||
            s.find_first_not_of("ACGUacgu") != std::string::npos) return false;
        int stack[120], depth = 0;
        for (int i = 0; i < int(s.size()); ++i) {
            s[i] = std::islower(s[i]) ? std::toupper(s[i]) : std::tolower(s[i]);
            if (target[i] == '.') continue;
            if (target[i] == '(') { stack[depth++] = i; continue; }
            if (target[i] != ')' || !depth) return false;
            int j = stack[--depth];
            if (i-j < 4) return false;
            if (std::isupper(s[i]) && std::isupper(s[j])) continue;
            if (!is_canonical(std::toupper(s[i]),std::toupper(s[j]))) {
                if (std::islower(s[i]) && std::islower(s[j])) return false;
                int k = std::isupper(s[i]) ? i : j;
                char base = s[k == i ? j : i];
                s[k] = base == 'a' ? 'u' : base == 'u' ? 'a' : base == 'g' ? 'c' : 'g';
            }
            s[i] = std::tolower(s[i]);
            s[j] = std::tolower(s[j]);
        }
        return depth == 0;
    }

    bool run(int mode, const std::string& start, std::string target,
             std::string& out, double& dist, int tries) const {
        std::string input = start;
        if (!call || tries < 1 || !prepare(input,target)) return false;
        char bases[21] = "AUGC";
        Scoped<int> q(quit,1), v(verbose,0), d(dang,mode), c(constrained,0), lp(lonely,0),
                    g(gu,0), cg(closing,0), b(bt,1), e(set,0), cp(cut,-1), dbg(debug,-1);
        Scoped<char> t(type,'F');
        Scoped<char*> a(alphabet,bases), ns(extra,nullptr);
        Scoped<double> temp_guard(temp,37.);
        Scoped<float> f(cost,0);
        Scoped<unsigned short> r0(random_state,random_state[0]), r1(random_state+1,random_state[1]),
                               r2(random_state+2,random_state[2]);
        std::string best;
        double score = 1e30;
        for (int k = 0; k < std::min(tries,8) && score > 0; ++k) {
            auto trial = input;
            double value = call(trial.data(),target.data());
            if (!std::isfinite(value) || value < 0 || value >= score ||
                trial.find_first_not_of("ACGUacgu") != std::string::npos) continue;
            bool ok = true;
            for (size_t i = 0; i < start.size(); ++i) {
                trial[i] = std::toupper(trial[i]);
                if (std::isupper(start[i]) && trial[i] != start[i]) ok = false;
            }
            if (ok) { best = std::move(trial); score = value; }
        }
        if (best.empty()) return false;
        out = std::move(best);
        dist = score;
        return true;
    }
};
} // namespace inverse_detail


// In-process dlopen(RTLD_LOCAL) binding to patched ViennaRNA 1.8.5 (libRNA_eterna.so)
// Matches EternaJS / validator: dangles = 1, temperature = 37.0 C.
class Vienna1Engine {
    PartitionFunctions pf;
    inverse_detail::Api inv{};
    void* handle = nullptr;
    using fn_fold = float (*)(const char*, char*);
    using fn_fold_site = float (*)(const char*, char*, int, int, int, int, int);
    using fn_energy = float (*)(const char*, const char*);
    using fn_energy_pt = int (*)(const char*, short*, short*, short*);
    using fn_init = void (*)(int);
    using fn_update = void (*)(void);
    fn_fold p_fold = nullptr;
    fn_fold_site p_fold_site = nullptr;
    fn_energy p_energy = nullptr;
    fn_energy_pt p_energy_pt = nullptr;
    fn_init p_init = nullptr;
    fn_update p_update = nullptr;
    int* p_dangles = nullptr;
    double* p_temperature = nullptr;
    int* p_fold_constrained = nullptr;

    void reset_globals() const {
        if (p_dangles) *p_dangles = 1;
        if (p_temperature) *p_temperature = 37.0;
        if (p_fold_constrained) *p_fold_constrained = 0;
    }

public:
    bool available = false;
    std::mutex mu;
    // Exact stacking energy table queried directly from libRNA_eterna.so (pair_type 0..5: GC,CG,AU,UA,GU,UG)
    int stack_table[6][6] = {};
    int term_au = 50;

    bool init(const std::string& so_path) {
#if defined(RNANVIL_WASM_V1)
        (void)so_path;
        inv.link();
        pf = {::pf_fold, ::init_pf_fold, ::free_pf_arrays, &::pf_scale, &::pr, nullptr};
        p_fold = &::fold;
        p_fold_site = &::fold_with_binding_site;
        p_energy = &::energy_of_struct;
        p_energy_pt = &::energy_of_struct_pt;
        p_init = &::initialize_fold;
        p_update = &::update_fold_params;
        p_dangles = &::dangles;
        p_temperature = &::temperature;
        p_fold_constrained = &::fold_constrained;
        reset_globals();
        if (p_update) p_update();
        if (p_init) p_init(512);
        available = true;
        build_stack_table();
        return true;
#elif defined(__EMSCRIPTEN__)
        (void)so_path;
        available = false;
        return false;
#else
        if (so_path.empty()) return false;
        handle = dlopen(so_path.c_str(), RTLD_LOCAL | RTLD_NOW);
        if (!handle) return false;
        pf.load(handle);
        inv.load(handle);
        p_fold = reinterpret_cast<fn_fold>(dlsym(handle, "fold"));
        p_fold_site = reinterpret_cast<fn_fold_site>(dlsym(handle, "fold_with_binding_site"));
        p_energy = reinterpret_cast<fn_energy>(dlsym(handle, "energy_of_struct"));
        p_energy_pt = reinterpret_cast<fn_energy_pt>(dlsym(handle, "energy_of_struct_pt"));
        p_init = reinterpret_cast<fn_init>(dlsym(handle, "initialize_fold"));
        p_update = reinterpret_cast<fn_update>(dlsym(handle, "update_fold_params"));
        p_dangles = reinterpret_cast<int*>(dlsym(handle, "dangles"));
        p_temperature = reinterpret_cast<double*>(dlsym(handle, "temperature"));
        p_fold_constrained = reinterpret_cast<int*>(dlsym(handle, "fold_constrained"));
        if (!p_fold || !p_fold_site || !p_energy) {
            dlclose(handle);
            handle = nullptr;
            return false;
        }
        reset_globals();
        if (p_update) p_update();
        if (p_init) p_init(512);
        available = true;
        build_stack_table();
        return true;
#endif
    }

    void build_stack_table() {
        static const char* P[6] = {"GC", "CG", "AU", "UA", "GU", "UG"};
        for (int a = 0; a < 6; ++a) {
            std::string hp_seq = std::string(1, P[a][0]) + "AAAA" + P[a][1];
            double e_hp = energy(hp_seq, "(....)");
            for (int b = 0; b < 6; ++b) {
                std::string s2 = std::string(1, P[b][0]) + hp_seq + P[b][1];
                double e2 = energy(s2, "((....))");
                stack_table[b][a] = static_cast<int>(std::llround((e2 - e_hp) * 100.0));
            }
        }
    }

    // Call under mutex OR from single-threaded forked worker
    // Vienna 1.x ensemble weights count both dangling ends. Only the
    // energies for scaling and target likelihood use this convention.
    double ensemble_energy(const std::string& seq, const std::string& st) {
        if (!available || !p_dangles) return 0;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
        *p_dangles = 2;
        double energy = p_energy(seq.c_str(), st.c_str());
        *p_dangles = 1;
        return energy;
    }

    bool has_inverse() const { return available && inv.call; }

    // Public convention: uppercase locks, lowercase mutable. A successful
    // call yields a proposal. Only full evaluation can certify a solution.
    bool inverse_fold(const std::string& start_seq, const std::string& target,
                      std::string& out_seq, double& out_dist, int max_tries = 1) {
        std::lock_guard<std::mutex> lk(mu);
        if (!has_inverse()) return false;
        bool ok = inv.run(1,start_seq,target,out_seq,out_dist,max_tries);
        reset_globals();
        return ok;
    }

    bool has_partition() const {
        return available && pf.compute && pf.release && pf.scale && (pf.matrix || pf.export_matrix);
    }

    bool partition(const std::string& seq, double mfe, Ensemble& result) {
        if (!available) return false;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
        return pf.run(seq, mfe, result);
    }

    bool fold(const std::string& seq, std::string& out_struct, double& out_e) {
        if (!available) return false;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
        std::vector<char> buf(seq.size() + 4, 0);
        float e = p_fold(seq.c_str(), buf.data());
        out_struct.assign(buf.data(), seq.size());
        out_e = std::round(static_cast<double>(e) * 100.0) / 100.0;
        return true;
    }

    bool fold_site(const std::string& seq, int i, int p, int j, int q, int bonus_pos,
                   std::string& out_struct, double& out_e) {
        if (!available) return false;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
        std::vector<char> buf(seq.size() + 4, 0);
        float e = p_fold_site(seq.c_str(), buf.data(), i, p, j, q, bonus_pos);
        out_struct.assign(buf.data(), seq.size());
        out_e = std::round(static_cast<double>(e) * 100.0) / 100.0;
        return true;
    }

    // Zero-allocation fast energy in centicalories using energy_of_struct_pt (caller must ensure canonical pairs!)
    static inline short enc_v(char c) {
        switch (c) {
            case 'A': case 'a': return 1;
            case 'C': case 'c': return 2;
            case 'G': case 'g': return 3;
            case 'U': case 'u': case 'T': case 't': return 4;
            default: return 0;
        }
    }
    static inline void encode_seq(const std::string& seq, std::vector<short>& S, std::vector<short>& S1) {
        int n = static_cast<int>(seq.size());
        S.resize(n + 2);
        S1.resize(n + 2);
        S[0] = static_cast<short>(n);
        for (int i = 1; i <= n; ++i) {
            short v = enc_v(seq[i - 1]);
            S[i] = v;
            S1[i] = v;
        }
        S[n + 1] = S[1];
        S1[n + 1] = S1[1];
        S1[0] = S1[n];
    }
    static inline void pt0_to_pt1(const std::vector<int>& pt0, std::vector<short>& pt1) {
        int n = static_cast<int>(pt0.size());
        pt1.resize(n + 2);
        pt1[0] = static_cast<short>(n);
        for (int i = 0; i < n; ++i) pt1[i + 1] = (pt0[i] >= 0) ? static_cast<short>(pt0[i] + 1) : 0;
        pt1[n + 1] = 0;
    }
    bool has_energy_pt() const { return p_energy_pt != nullptr; }
    int energy_pt_cc(const std::string& seq, short* pt1, short* S, short* S1) {
        if (!available || !p_energy_pt) return 0;
        reset_globals();
        return p_energy_pt(const_cast<char*>(seq.c_str()), pt1, S, S1);
    }

    double energy(const std::string& seq, const std::string& st) {
        if (!available) return 0.0;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
        float e = p_energy(seq.c_str(), st.c_str());
        return std::round(static_cast<double>(e) * 100.0) / 100.0;
    }

    // Quiet energy call: avoids stderr spam on non-canonical archived rival pairs
    double energy_quiet(const std::string& seq, const std::string& st) {
        if (!available) return 0.0;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
#ifdef __EMSCRIPTEN__
        float e = p_energy(seq.c_str(), st.c_str());
#else
        int saved_err = dup(STDERR_FILENO);
        int dn = open("/dev/null", O_WRONLY);
        if (dn >= 0) { dup2(dn, STDERR_FILENO); close(dn); }
        float e = p_energy(seq.c_str(), st.c_str());
        if (saved_err >= 0) { dup2(saved_err, STDERR_FILENO); close(saved_err); }
#endif
        return std::round(static_cast<double>(e) * 100.0) / 100.0;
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
        long e_nat = std::llround(energy(seq, native_s) * 100.0);
        long e_sat = std::llround(energy(seq, sat_s) * 100.0);
        double bonus_raw = -0.6 * std::log(st.concentration / 3.0) * 100.0;
        bool nat_ok = true, sat_ok = true;
        for (int b : st.site_raw) {
            if (b < 0 || b >= n) continue;
            if (st.target_pt[b] != npt[b]) nat_ok = false;
            if (st.target_pt[b] != sat[b]) sat_ok = false;
        }
        double en = e_nat + (nat_ok ? bonus_raw : 0.0);
        double es = e_sat + (sat_ok ? bonus_raw : 0.0);
        return (es < en) ? sat_s : native_s;
    }
};

}  // namespace rnanvil
