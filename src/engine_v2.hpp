#pragma once
#include "engine_v1.hpp"  // shared inverse_detail::Api
#include "puzzle.hpp"
#include "validator.hpp"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>
#if !defined(__EMSCRIPTEN__)
#include <dlfcn.h>
#include <fcntl.h>
#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>
#elif defined(RNANVIL_WASM_V2)
extern "C" {
float fold(const char* string, char* structure);
float energy_of_structure(const char* string, const char* structure, int verbosity_level);
int energy_of_struct_pt(const char* string, short* ptable, short* s, short* s1);
int loop_energy(short* ptable, short* s, short* s1, int i);
extern int eos_debug;
void initialize_fold(int length);
void update_fold_params(void);
extern int dangles;
extern double temperature;
extern int fold_constrained;
// engine_src/vienna_site_sc.c compiled with -DVIENNA_SITE_SC_LIB. Emscripten has
// no subprocesses, so the ligand bonus is linked in rather than piped to the
// vienna2_site driver. Needs a ViennaRNA >= 2.4 for the soft-constraint API.
float vienna_site_fold(const char* seq, char* structure, int i, int p, int j, int q, int bonus);
}
#endif

namespace rnanvil {

// Native: in-process dlopen(RTLD_LOCAL) binding to stock ViennaRNA 2.1.9
// (libRNA_v2_eterna.so), plus a persistent pipe worker to vienna2_site for ligand
// states, because 2.1.9 and the 2.4.x soft-constraint API cannot be linked into
// one address space.
// WebAssembly: a single ViennaRNA 2.4.9 module serves both, with the ligand bonus
// linked in via vienna_site_fold(). 2.4.9 is the version eterna-validator blesses
// as agreeing with the game (2.4.18 is documented to differ on at least one
// sequence); verified identical to 2.1.9 on 4000 random folds.
// Matches EternaJS / validator: dangles = 2, temperature = 37.0 C.
class Vienna2Engine {
    PartitionFunctions pf;
    inverse_detail::Api inv{};
    void* handle = nullptr;
    using fn_fold = float (*)(const char*, char*);
    using fn_energy = float (*)(const char*, const char*, int);
    using fn_energy_pt = int (*)(const char*, short*, short*, short*);
    using fn_loop_energy = int (*)(short*, short*, short*, int);
    using fn_init = void (*)(int);
    using fn_update = void (*)(void);
    fn_fold p_fold = nullptr;
    fn_energy p_energy = nullptr;
    fn_energy_pt p_energy_pt = nullptr;
    fn_loop_energy p_loop_energy = nullptr;
    int* p_eos_debug = nullptr;
    fn_init p_init = nullptr;
    fn_update p_update = nullptr;
    int* p_dangles = nullptr;
    double* p_temperature = nullptr;
    int* p_fold_constrained = nullptr;

    std::string site_bin;
    pid_t site_pid = -1;
    int site_in = -1;
    int site_out = -1;

    void reset_globals() const {
        if (p_dangles) *p_dangles = 2;
        if (p_temperature) *p_temperature = 37.0;
        if (p_fold_constrained) *p_fold_constrained = 0;
        if (p_eos_debug) *p_eos_debug = -1;
    }

    bool start_site_worker() {
#ifdef __EMSCRIPTEN__
        return false;
#else
        stop_site_worker();
        if (site_bin.empty() || access(site_bin.c_str(), X_OK) != 0) return false;
        int in_fd[2], out_fd[2];
        if (pipe(in_fd) != 0 || pipe(out_fd) != 0) return false;
        pid_t pid = fork();
        if (pid < 0) {
            close(in_fd[0]); close(in_fd[1]);
            close(out_fd[0]); close(out_fd[1]);
            return false;
        }
        if (pid == 0) {
            dup2(in_fd[0], STDIN_FILENO);
            dup2(out_fd[1], STDOUT_FILENO);
            int dn = open("/dev/null", O_WRONLY);
            if (dn >= 0) { dup2(dn, STDERR_FILENO); close(dn); }
            close(in_fd[0]); close(in_fd[1]);
            close(out_fd[0]); close(out_fd[1]);
            execlp("stdbuf", "stdbuf", "-oL", site_bin.c_str(), nullptr);
            execl(site_bin.c_str(), site_bin.c_str(), nullptr);
            _exit(127);
        }
        close(in_fd[0]);
        close(out_fd[1]);
        site_pid = pid;
        site_in = in_fd[1];
        site_out = out_fd[0];
        return true;
#endif
    }

    void stop_site_worker() {
#ifndef __EMSCRIPTEN__
        if (site_in >= 0) { close(site_in); site_in = -1; }
        if (site_out >= 0) { close(site_out); site_out = -1; }
        if (site_pid > 0) {
            int st = 0;
            waitpid(site_pid, &st, WNOHANG);
            kill(site_pid, SIGTERM);
            waitpid(site_pid, &st, 0);
            site_pid = -1;
        }
#endif
    }

public:
    bool available = false;
    bool site_available = false;
    std::mutex mu;
    std::mutex site_mu;
    int stack_table[6][6] = {};

#ifndef __EMSCRIPTEN__
    // Keep the native MFE verdict on the existing 2.1.9 backend. The
    // optional 2.4.9 PF library has separate globals (37 C, dangles=2).
    void* pf_handle = nullptr;
    void load_partition_library(const std::string& path) {
        if (!available || path.empty() || pf_handle) return;
        void* lib = dlopen(path.c_str(), RTLD_LOCAL | RTLD_NOW);
        if (!lib) return;
        PartitionFunctions api;
        api.load(lib);
        if (!api.compute || !api.export_matrix || !api.scale || !api.release) {
            dlclose(lib);
            return;
        }
        pf_handle = lib;
        inv.load(lib);
        pf = api;
    }
#endif

    ~Vienna2Engine() {
        stop_site_worker();
#ifndef __EMSCRIPTEN__
        if (pf_handle) dlclose(pf_handle);
#endif
    }

    bool init(const std::string& so_path, const std::string& v2_site_path) {
#if defined(RNANVIL_WASM_V2)
        (void)so_path; (void)v2_site_path;
        site_available = true;   // linked in, no subprocess needed
        inv.link();
        pf = {::pf_fold, nullptr, ::free_pf_arrays, &::pf_scale, nullptr, ::export_bppm};
        p_fold = &::fold;
        p_energy = &::energy_of_structure;
        p_energy_pt = &::energy_of_struct_pt;
        p_loop_energy = &::loop_energy;
        p_eos_debug = &::eos_debug;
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
        (void)so_path; (void)v2_site_path;
        site_available = false;
        available = false;
        return false;
#else
        site_bin = v2_site_path;
        site_available = (!v2_site_path.empty() && access(v2_site_path.c_str(), X_OK) == 0);
        if (so_path.empty()) return false;
        handle = dlopen(so_path.c_str(), RTLD_LOCAL | RTLD_NOW);
        if (!handle) return false;
        pf.load(handle);
        inv.load(handle);
        p_fold = reinterpret_cast<fn_fold>(dlsym(handle, "fold"));
        p_energy = reinterpret_cast<fn_energy>(dlsym(handle, "energy_of_structure"));
        p_energy_pt = reinterpret_cast<fn_energy_pt>(dlsym(handle, "energy_of_struct_pt"));
        p_loop_energy = reinterpret_cast<fn_loop_energy>(dlsym(handle, "loop_energy"));
        p_eos_debug = reinterpret_cast<int*>(dlsym(handle, "eos_debug"));
        p_init = reinterpret_cast<fn_init>(dlsym(handle, "initialize_fold"));
        p_update = reinterpret_cast<fn_update>(dlsym(handle, "update_fold_params"));
        p_dangles = reinterpret_cast<int*>(dlsym(handle, "dangles"));
        p_temperature = reinterpret_cast<double*>(dlsym(handle, "temperature"));
        p_fold_constrained = reinterpret_cast<int*>(dlsym(handle, "fold_constrained"));
        if (!p_fold || !p_energy) {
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

    void reset_after_fork() {
#ifndef __EMSCRIPTEN__
        // Parent might not have started worker, or child must own its own pipe
        if (site_in >= 0) { close(site_in); site_in = -1; }
        if (site_out >= 0) { close(site_out); site_out = -1; }
        site_pid = -1;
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

    bool has_inverse() const { return available && inv.call; }

    // Public convention: uppercase locks, lowercase mutable. A successful
    // call yields a proposal. Only full evaluation can certify a solution.
    bool inverse_fold(const std::string& start_seq, const std::string& target,
                      std::string& out_seq, double& out_dist, int max_tries = 1) {
        std::lock_guard<std::mutex> lk(mu);
        if (!has_inverse()) return false;
        bool ok = inv.run(2,start_seq,target,out_seq,out_dist,max_tries);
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

    bool has_energy_pt() const { return p_loop_energy != nullptr || p_energy_pt != nullptr; }
    int energy_pt_cc(const std::string& seq, short* pt1, short* S, short* S1) {
        if (!available) return 0;
        if (p_loop_energy) {
            if (p_eos_debug) *p_eos_debug = -1;
            int n = pt1[0];
            int e = p_loop_energy(pt1, S, S1, 0);
            for (int i = 1; i <= n; ++i) {
                if (pt1[i] > i) e += p_loop_energy(pt1, S, S1, i);
            }
            return e;
        }
        if (!p_energy_pt) return 0;
        reset_globals();
        return p_energy_pt(const_cast<char*>(seq.c_str()), pt1, S, S1);
    }

    double energy(const std::string& seq, const std::string& st) {
        if (!available) return 0.0;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
        float e = p_energy(seq.c_str(), st.c_str(), 0);
        return std::round(static_cast<double>(e) * 100.0) / 100.0;
    }

    double energy_quiet(const std::string& seq, const std::string& st) {
        if (!available) return 0.0;
        std::lock_guard<std::mutex> lk(mu);
        reset_globals();
#ifdef __EMSCRIPTEN__
        float e = p_energy(seq.c_str(), st.c_str(), 0);
#else
        int saved_err = dup(STDERR_FILENO);
        int dn = open("/dev/null", O_WRONLY);
        if (dn >= 0) { dup2(dn, STDERR_FILENO); close(dn); }
        float e = p_energy(seq.c_str(), st.c_str(), 0);
        if (saved_err >= 0) { dup2(saved_err, STDERR_FILENO); close(saved_err); }
#endif
        return std::round(static_cast<double>(e) * 100.0) / 100.0;
    }

    bool fold_site(const std::string& seq, int i, int p, int j, int q, int bonus_pos,
                   std::string& out_struct, double& out_e) {
#if defined(RNANVIL_WASM_V2)
        std::string buf(seq.size() + 1, '\0');
        reset_globals();
        float e = vienna_site_fold(seq.c_str(), &buf[0], i, p, j, q, bonus_pos);
        buf.resize(seq.size());
        out_struct = buf;
        out_e = std::round(static_cast<double>(e) * 100.0) / 100.0;
        return true;
#elif defined(__EMSCRIPTEN__)
        (void)seq; (void)i; (void)p; (void)j; (void)q; (void)bonus_pos; (void)out_struct; (void)out_e;
        return false;
#else
        if (!site_available) return false;
        std::lock_guard<std::mutex> lk(site_mu);
        for (int attempt = 0; attempt < 2; ++attempt) {
            if (site_pid <= 0 && !start_site_worker()) return false;
            std::string req = seq + " " + std::to_string(i) + " " + std::to_string(p) + " " +
                              std::to_string(j) + " " + std::to_string(q) + " " + std::to_string(bonus_pos) + "\n";
            ssize_t w = write(site_in, req.data(), req.size());
            if (w != static_cast<ssize_t>(req.size())) {
                stop_site_worker();
                continue;
            }
            std::string line;
            char ch;
            while (read(site_out, &ch, 1) == 1) {
                if (ch == '\n') break;
                line.push_back(ch);
            }
            if (line.empty()) {
                stop_site_worker();
                continue;
            }
            std::istringstream iss(line);
            std::string st;
            double e = 0.0;
            if ((iss >> st >> e) && st.size() == seq.size()) {
                out_struct = st;
                out_e = std::round(e * 100.0) / 100.0;
                return true;
            }
            stop_site_worker();
        }
        return false;
#endif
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
