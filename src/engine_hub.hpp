#pragma once
#include "engine_efold.hpp"
#include "engine_lfe.hpp"
#include "engine_nupack.hpp"
#include "engine_v1.hpp"
#include "engine_v2.hpp"
#include "puzzle.hpp"
#include "validator.hpp"
#include <cstdlib>
#include <string>
#include <vector>

namespace rnanvil {

struct EvalResult {
    bool solved = false;
    int bp = 0;
    double gap = 0.0;
    std::vector<std::string> reasons;
    std::vector<std::string> preds;
    std::vector<int> state_bps;
    std::vector<double> state_gaps;
    std::vector<double> e_targets;
    std::vector<double> e_preds;
};

struct EngineHub {
    Vienna1Engine v1;
    Vienna2Engine v2;
    EternaFoldParams ef;
    LinearFoldEEngine lfe;
    NuPackEngine np;

    static std::string env_or(const char* name, const std::string& def) {
        const char* v = std::getenv(name);
        return (v && v[0]) ? std::string(v) : def;
    }

    static bool file_exists(const std::string& p) {
        FILE* f = std::fopen(p.c_str(), "r");
        if (f) { std::fclose(f); return true; }
        return false;
    }

    static std::string first_existing(const std::vector<std::string>& cands) {
        for (const auto& c : cands) {
            if (!c.empty() && file_exists(c)) return c;
        }
        return cands.empty() ? std::string() : cands[0];
    }

#ifdef __EMSCRIPTEN__
    void init_wasm() {
        v1.init("");
        v2.init("", "");
        ef.load("/EternaFoldParams.v1", "");
        lfe.init("");
    }
#endif

    void init_default() {
        std::string home = env_or("HOME", "/home/rhiju");
        std::string eng_dir = env_or("RNANVIL_ENGINES_DIR", "");
        std::vector<std::string> prefixes;
        if (!eng_dir.empty()) prefixes.push_back(eng_dir);
        prefixes.push_back("./engines");

        auto find_in = [&](const std::string& rel, const std::string& fallback) {
            std::vector<std::string> cands;
            for (const auto& p : prefixes) cands.push_back(p + "/" + rel);
            cands.push_back(fallback);
            return first_existing(cands);
        };

        std::string libv1 = env_or("RNANVIL_LIBV1", find_in("libRNA_eterna.so", home + "/src/autokit_switch/third_party/ViennaRNA-1.8.5/libRNA_eterna.so"));
        std::string libv2 = env_or("RNANVIL_LIBV2", find_in("libRNA_v2_eterna.so", home + "/src/eterna_engines/libRNA_v2_eterna.so"));
        std::string v2site = env_or("RNANVIL_V2SITE", find_in("vienna2_site", home + "/src/eterna_engines/vienna2_site"));
        std::string efpar = env_or("RNANVIL_EFPARAMS", find_in("EternaFoldParams.v1", first_existing({
            "./engine_src/EternaFoldParams.v1",
            home + "/src/eterna_engines/EternaFold/parameters/EternaFoldParams.v1"
        })));
        std::string cfbin = env_or("RNANVIL_CFBIN", find_in("contrafold", home + "/src/eterna_engines/EternaFold/src/contrafold"));
        std::string lfebin = env_or("RNANVIL_LFE", find_in("linearfold_e", home + "/src/eterna_engines/LinearFold/linearfold_e"));
        std::string libnp = env_or("RNANVIL_LIBNP", find_in("libnupack_eterna.so", home + "/src/eterna_engines/nupack_eterna/libnupack_eterna.so"));
        std::string nphome = env_or("NUPACKHOME", find_in("nupack3.0.6", home + "/src/eterna_engines/nupack_eterna/nupack3.0.6"));

        v1.init(libv1);
        v2.init(libv2, v2site);
#ifndef __EMSCRIPTEN__
        v2.load_partition_library(env_or("RNANVIL_LIBPF2", find_in("libRNA_pf249.so", "")));
#endif
        ef.load(efpar, cfbin);
        lfe.init(lfebin);
        np.init(libnp, nphome);
    }

    void reset_after_fork() {
        v2.reset_after_fork();
    }

    bool supports(const Puzzle& pz) const {
        if (pz.folder == "Vienna") return v1.available;
        if (pz.folder == "Vienna2") return v2.available;
        if (pz.folder == "EternaFold" || pz.folder == "EternaFoldThreshknot") return ef.loaded;
        if (pz.folder == "LinearFoldE") return lfe.available;
        if (pz.folder == "NuPACK") return np.available;
        return false;
    }

    // Fast energy of arbitrary structure in state k (uses native engine; proxy 0 for PK states)
    double state_energy(const Puzzle& pz, const std::string& seq, int k, const std::string& st) {
        const auto& spec = pz.states[k];
        if (pz.folder == "Vienna") {
            double e = v1.energy_quiet(seq, st);
            if (spec.type == "aptamer") e -= state_bonus_mag(pair_table(st), spec);
            return std::round(e * 100.0) / 100.0;
        }
        if (pz.folder == "Vienna2") {
            double e = v2.energy_quiet(seq, st);
            if (spec.type == "aptamer") e -= state_bonus_mag(pair_table(st), spec);
            return std::round(e * 100.0) / 100.0;
        }
        if (pz.folder == "NuPACK") {
            if (spec.type == "pseudoknot" || spec.has_pk) return 0.0;
            double e = np.energy(seq, st);
            if (spec.type == "aptamer") e -= state_bonus_mag(pair_table(st), spec);
            return std::round(e * 100.0) / 100.0;
        }
        if (pz.folder == "EternaFold" || pz.folder == "LinearFoldE") {
            // Note: EternaFold score is higher=better; negate to match energy convention (lower=better)
            return -ef.target_score(seq, pair_table(st));
        }
        return 0.0;
    }

    // Exact evaluation matching eterna-validator (use_external_cf=true forces stock contrafold binary on EF/EFTK)
    EvalResult evaluate(const Puzzle& pz, const std::string& seq, bool use_external_cf = true,
                        EternaFoldParams::ViterbiWS* vws = nullptr,
                        EternaFoldParams::PFWS<float>* pf32 = nullptr,
                        EternaFoldParams::PFWS<double>* pf64 = nullptr) {
#ifdef __EMSCRIPTEN__
        use_external_cf = false;
#endif
        EvalResult res;
        size_t ns = pz.states.size();
        res.preds.resize(ns);
        res.state_bps.assign(ns, 0);
        res.state_gaps.assign(ns, 0.0);
        res.e_targets.assign(ns, 0.0);
        res.e_preds.assign(ns, 0.0);

        std::string cached_mfe;
        double cached_mfe_e = 0.0;
        bool has_mfe = false;

        for (size_t k = 0; k < ns; ++k) {
            const auto& st = pz.states[k];
            if (pz.folder == "Vienna") {
                if (st.type == "single") {
                    if (!has_mfe) { v1.fold(seq, cached_mfe, cached_mfe_e); has_mfe = true; }
                    res.preds[k] = cached_mfe;
                    res.e_preds[k] = cached_mfe_e;
                } else if (st.type == "aptamer") {
                    if (st.uses_loop_site()) {
                        double ep = 0.0;
                        v1.fold_site(seq, st.loop.i, st.loop.p, st.loop.j, st.loop.q, st.bonus_pos, res.preds[k], ep);
                        res.e_preds[k] = ep;
                    } else {
                        if (!has_mfe) { v1.fold(seq, cached_mfe, cached_mfe_e); has_mfe = true; }
                        res.preds[k] = v1.old_site_fold(seq, st, cached_mfe);
                        res.e_preds[k] = state_energy(pz, seq, static_cast<int>(k), res.preds[k]);
                    }
                }
                res.e_targets[k] = state_energy(pz, seq, static_cast<int>(k), st.target);
            } else if (pz.folder == "Vienna2") {
                if (st.type == "single") {
                    if (!has_mfe) { v2.fold(seq, cached_mfe, cached_mfe_e); has_mfe = true; }
                    res.preds[k] = cached_mfe;
                    res.e_preds[k] = cached_mfe_e;
                } else if (st.type == "aptamer") {
                    if (st.uses_loop_site()) {
                        double ep = 0.0;
                        if (!v2.fold_site(seq, st.loop.i, st.loop.p, st.loop.j, st.loop.q, st.bonus_pos, res.preds[k], ep)) {
                            res.reasons.push_back("vienna2_site failed");
                            res.preds[k] = std::string(pz.n, '.');
                        }
                        res.e_preds[k] = ep;
                    } else {
                        if (!has_mfe) { v2.fold(seq, cached_mfe, cached_mfe_e); has_mfe = true; }
                        res.preds[k] = v2.old_site_fold(seq, st, cached_mfe);
                        res.e_preds[k] = state_energy(pz, seq, static_cast<int>(k), res.preds[k]);
                    }
                }
                res.e_targets[k] = state_energy(pz, seq, static_cast<int>(k), st.target);
            } else if (pz.folder == "EternaFold") {
                if (use_external_cf && ef.contrafold_viterbi(seq, res.preds[k])) {
                    res.e_preds[k] = -ef.target_score(seq, pair_table(res.preds[k]));
                } else {
                    EternaFoldParams::ViterbiWS local_ws;
                    auto& w = vws ? *vws : local_ws;
                    std::vector<int> ppt;
                    double best_sc = ef.viterbi_fold(seq, ppt, w);
                    res.preds[k] = brackets_from_pt(ppt);
                    res.e_preds[k] = -best_sc;
                }
                res.e_targets[k] = -ef.target_score(seq, st.target_pt);
            } else if (pz.folder == "EternaFoldThreshknot") {
                if (st.type == "single") {
                    if (use_external_cf && ef.contrafold_viterbi(seq, res.preds[k])) {
                        res.e_preds[k] = -ef.target_score(seq, pair_table(res.preds[k]));
                    } else {
                        EternaFoldParams::ViterbiWS local_ws;
                        auto& w = vws ? *vws : local_ws;
                        std::vector<int> ppt;
                        double best_sc = ef.viterbi_fold(seq, ppt, w);
                        res.preds[k] = brackets_from_pt(ppt);
                        res.e_preds[k] = -best_sc;
                    }
                    res.e_targets[k] = -ef.target_score(seq, st.target_pt);
                } else {
                    if (use_external_cf && ef.contrafold_threshknot(seq, res.preds[k])) {
                        // ok
                    } else {
                        std::vector<std::tuple<int, int, double>> bpps;
                        double lz = -1.0;
                        if (pz.n <= 1480) {
                            EternaFoldParams::PFWS<float> lpf;
                            lz = ef.posteriors_impl<float>(seq, bpps, pf32 ? *pf32 : lpf);
                        }
                        if (lz < 0.0) {
                            EternaFoldParams::PFWS<double> lpf;
                            ef.posteriors_impl<double>(seq, bpps, pf64 ? *pf64 : lpf);
                        }
                        res.preds[k] = brackets_from_pt(threshknot_pt(bpps, pz.n, 0.15, 3, 2));
                    }
                    res.e_preds[k] = 0.0;
                    res.e_targets[k] = 0.0;
                }
            } else if (pz.folder == "LinearFoldE") {
                double sc = 0.0;
                if (!has_mfe) {
                    if (!lfe.fold(seq, cached_mfe, sc)) {
                        res.reasons.push_back("linearfold_e failed");
                        cached_mfe = std::string(pz.n, '.');
                    }
                    cached_mfe_e = -sc;
                    has_mfe = true;
                }
                res.preds[k] = cached_mfe;
                res.e_preds[k] = cached_mfe_e;
                res.e_targets[k] = -ef.target_score(seq, st.target_pt);
            } else if (pz.folder == "NuPACK") {
                double ep = 0.0;
                if (st.uses_loop_site()) {
                    // libnupack_eterna.so np_fold_site takes 0-based (i-1, p-1, j-1, q-1)!
                    np.fold_site(seq, st.loop.i - 1, st.loop.p - 1, st.loop.j - 1, st.loop.q - 1, st.bonus_pos, res.preds[k], ep);
                    res.e_preds[k] = ep;
                } else if (st.uses_old_site()) {
                    if (!has_mfe) { np.fold(seq, false, cached_mfe, cached_mfe_e); has_mfe = true; }
                    res.preds[k] = np.old_site_fold(seq, st, cached_mfe);
                    res.e_preds[k] = state_energy(pz, seq, static_cast<int>(k), res.preds[k]);
                } else if (st.type == "pseudoknot" || st.has_pk) {
                    np.fold(seq, true, res.preds[k], ep);
                    res.e_preds[k] = 0.0;
                } else {
                    if (!has_mfe) { np.fold(seq, false, cached_mfe, cached_mfe_e); has_mfe = true; }
                    res.preds[k] = cached_mfe;
                    res.e_preds[k] = cached_mfe_e;
                }
                res.e_targets[k] = (st.type == "pseudoknot" || st.has_pk) ? 0.0 : state_energy(pz, seq, static_cast<int>(k), st.target);
            } else {
                res.reasons.push_back("unsupported folder " + pz.folder);
                return res;
            }
        }

        auto fail = check_failures(pz, seq, res.preds);
        for (auto& s : fail) res.reasons.push_back(std::move(s));

        int total_bp = 0;
        double total_gap = 0.0;
        for (size_t k = 0; k < ns; ++k) {
            if (!pz.is_state_required(static_cast<int>(k))) continue;
            int d = 0;
            try {
                d = bp_distance(pz.states[k].target_pt, pair_table(res.preds[k]));
            } catch (...) { d = pz.n; }
            res.state_bps[k] = d;
            res.state_gaps[k] = res.e_targets[k] - res.e_preds[k];
            total_bp += d;
            if (res.state_gaps[k] > 0.0) total_gap += res.state_gaps[k];
        }
        res.bp = total_bp;
        res.gap = std::round(total_gap * 100.0) / 100.0;
        res.solved = res.reasons.empty();
        return res;
    }
};

}  // namespace rnanvil
