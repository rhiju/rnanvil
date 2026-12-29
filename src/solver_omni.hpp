#pragma once
#include "engine_hub.hpp"
#include "puzzle.hpp"
#include "solver_lfe.hpp"
#include "solver_mfe.hpp"
#include "solver_nupack.hpp"
#include "solver_single_omni.hpp"
#include "solver_switch_omni.hpp"
#ifndef RNANVIL_WASM_V2
#include "solver_ef_adjoint.hpp"
#include "solver_ef_construct.hpp"
#include "solver_ef_polish.hpp"
#include "solver_boltz_v1.hpp"
#include "solver_lfe_repair.hpp"
#endif
#ifndef RNANVIL_WASM_V1
#include "solver_boltz_v2.hpp"
#endif
#include "solver_p97.hpp"
#include "solver_p100b.hpp"
#include "solver_f.hpp"
#include "solver_hairpin_grow.hpp"
#include "solver_inv_ab.hpp"
#include "solver_inv_c.hpp"
#include "solver_inv_de.hpp"
#include "solver_long_splice.hpp"
#include "solver_motif_clamp.hpp"
#include "solver_p94_p100a.hpp"
#include "solver_switch_polish.hpp"
#include "solver_switch_r6.hpp"
#include "solver_cegar_lns.hpp"
#include "solver_coupled_cp.hpp"
#include "solver_donor_relay.hpp"
#include "solver_tk.hpp"
#include <algorithm>
#include <atomic>
#include <string>
#include <vector>

namespace rnanvil {

// Dynamic dense-DP memory gate for EternaFold adjoint in WebAssembly (~220 * n^2 bytes).
// Allows lengths up to ~1070 nt within a 240 MiB per-worker cap instead of a hardcoded 800 cutoff.
inline bool ef_adjoint_fits_wasm(int n) {
#ifdef __EMSCRIPTEN__
    if (n <= 0) return false;
    const size_t est_bytes = 220ULL * static_cast<size_t>(n) * static_cast<size_t>(n);
    return est_bytes <= 240ULL * 1024ULL * 1024ULL;
#else
    return n > 0;
#endif
}

inline void solve_lfe_repair_beam_adapter(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                          double deadline, std::atomic<bool>& stop_flag,
                                          int worker_id, int seed, SolveOutcome& out,
                                          const std::vector<std::string>& init_seqs = {},
                                          bool /*polish_only*/ = false) {
#ifndef RNANVIL_WASM_V2
    lfe_repair::solve_lfe_repair_beam(pz, g, hub, deadline, stop_flag, seed + worker_id * 31, out, init_seqs);
#else
    (void)pz; (void)g; (void)hub; (void)deadline; (void)stop_flag; (void)worker_id; (void)seed; (void)out; (void)init_seqs;
#endif
}

inline void solve_lfe_surr_off_adapter(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                       double deadline, std::atomic<bool>& stop_flag,
                                       int worker_id, int seed, SolveOutcome& out,
                                       const std::vector<std::string>& init_seqs = {},
                                       bool /*polish_only*/ = false) {
#ifndef RNANVIL_WASM_V2
    lfe_repair::solve_lfe_surr_off(pz, g, hub, deadline, stop_flag, seed + worker_id * 31, out, init_seqs);
#else
    (void)pz; (void)g; (void)hub; (void)deadline; (void)stop_flag; (void)worker_id; (void)seed; (void)out; (void)init_seqs;
#endif
}

inline void solve_donor_relay_adapter(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                      double deadline, std::atomic<bool>& stop_flag,
                                      int worker_id, int seed, SolveOutcome& out,
                                      const std::vector<std::string>& init_seqs = {},
                                      bool /*polish_only*/ = false) {
    donor_relay::solve_donor_relay(pz, g, hub, deadline, stop_flag, seed + worker_id * 37, out, init_seqs);
}

// Unified multi-phase omni dispatcher shared by both native CLI (main.cpp) and WebAssembly (wasm_api.cpp).
// Preserves single-threaded safety on Vienna/Vienna2/NuPACK when called with threads=1.
inline void solve_primary_worker(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                              double deadline, std::atomic<bool>& stop_flag,
                              int worker_id, int seed, SolveOutcome& out,
                              const std::vector<std::string>& init_seqs = {}, bool polish_only = false) {
    if (pz.folder == "NuPACK") {
        solve_nupack(pz, g, hub, deadline, stop_flag, seed + worker_id, out,
                     init_seqs.empty() ? std::string() : init_seqs[0], polish_only);
        return;
    }
    if (pz.folder == "EternaFoldThreshknot" && !pz.states.empty() &&
        (pz.states[0].type == "pseudoknot" || pz.states[0].has_pk)) {
#ifndef RNANVIL_WASM_V2
        bool allow_adj = ef_adjoint_fits_wasm(pz.n);
        if (allow_adj) {
            double now = now_sec();
            double rem = deadline - now;
            if (rem <= 0.1 || stop_flag.load()) return;
            if (seed == 0 && worker_id == 0) {
                double p1_budget = std::min(0.8, rem * 0.10);
                std::atomic<bool> p1_stop(false);
                SolveOutcome p1_out;
                solve_tk_worker(pz, g, hub, now + p1_budget, p1_stop, worker_id, seed, p1_out);
                out.evals += p1_out.evals;
                if (p1_out.solved) {
                    int ev = out.evals;
                    out = p1_out;
                    out.evals = ev;
                    stop_flag.store(true);
                    return;
                }
                if (!p1_out.seq.empty()) {
                    out.seq = p1_out.seq; out.bp = p1_out.bp; out.gap = p1_out.gap;
                    out.stage = p1_out.stage; out.reasons = p1_out.reasons;
                }
                if (now_sec() < deadline - 0.1 && !stop_flag.load()) {
                    emit_wasm_progress(out.evals, out.bp, out.gap, now, "ef_adjoint:init", out.seq, true);
                    ef_adjoint_omni::solve_ef_adjoint_worker(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, 1, out.evals);
                }
                return;
            }
            if ((seed + worker_id) % 4 != 3) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now, "ef_adjoint:init", out.seq, true);
                ef_adjoint_omni::solve_ef_adjoint_worker(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, 1, out.evals);
                return;
            }
            // Worker lane 3: crossing-helix pre-orientation (pk_13191723) -> ThreshKnot posterior search
            double pko_budget = std::min(6.0, rem * 0.45);
            emit_wasm_progress(out.evals, out.bp, out.gap, now, "pko_init", out.seq, true);
            long_splice::solve_pk_orient(pz, g, hub, now + pko_budget, stop_flag, worker_id, seed, out, init_seqs, polish_only);
            if (out.solved || stop_flag.load() || now_sec() >= deadline - 0.1) return;
        } else {
            // L > 800 in WASM (where ef_adjoint is disabled): lead with crossing-helix orientation
            double pko_budget = std::min(6.0, (deadline - now_sec()) * 0.45);
            emit_wasm_progress(out.evals, out.bp, out.gap, now_sec(), "pko_init", out.seq, true);
            long_splice::solve_pk_orient(pz, g, hub, now_sec() + pko_budget, stop_flag, worker_id, seed, out, init_seqs, polish_only);
            if (out.solved || stop_flag.load() || now_sec() >= deadline - 0.1) return;
        }
#endif
        solve_tk_worker(pz, g, hub, deadline, stop_flag, worker_id, seed, out);
        return;
    }
    if (pz.folder == "LinearFoldE") {
#ifndef RNANVIL_WASM_V2
        unsigned lk = static_cast<unsigned>(seed + worker_id);
        if (!polish_only && !(seed == 0 && worker_id == 0)) {
            if ((lk & 3u) == 1u) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now_sec(), "efc_init", out.seq, true);
                ef_construct::solve_ef_construct(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, false);
                return;
            }
            if ((lk & 3u) == 2u) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now_sec(), "lfe_beam_init", out.seq, true);
                solve_lfe_repair_beam_adapter(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, false);
                return;
            }
            if ((lk & 3u) == 3u) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now_sec(), "lfe_soff_init", out.seq, true);
                solve_lfe_surr_off_adapter(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, false);
                return;
            }
        }
#endif
        lfe_omni::solve_lfe_omni(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, polish_only);
        return;
    }

    double now = now_sec();
    double rem = deadline - now;
    if (rem <= 0.1 || stop_flag.load()) return;

    bool is_switch = (pz.states.size() > 1);
    if (is_switch && (pz.folder == "Vienna" || pz.folder == "Vienna2") && !polish_only) {
        // Phase 1: catch easy 2-state switches via fast ms20 opening/SA; skip long Phase 1 on 3+ state L>=80 switches
        double p1_budget = (pz.states.size() >= 3 && pz.n >= 80) ? std::min(0.6, rem * 0.05) : std::min(3.0, rem * 0.15);
        std::atomic<bool> p1_stop(false);
        SolveOutcome p1_out;
        solve_mfe_worker(pz, g, hub, now + p1_budget, p1_stop, worker_id, seed, p1_out, init_seqs, false);
        out.evals += p1_out.evals;
        if (p1_out.solved) {
            int ev = out.evals;
            out = p1_out;
            out.evals = ev;
            stop_flag.store(true);
            return;
        }
        if (!p1_out.seq.empty()) {
            out.seq = p1_out.seq; out.bp = p1_out.bp; out.gap = p1_out.gap; out.reasons = p1_out.reasons;
        }
        // Phase 2 (remaining ~85% budget): alternate between v2_8710065 decoy-guided helix/ILS
        // (sw_omni, preserved on seed=0/w=0 and lanes 1/3 incl. 16666893 s=1/s=3), r6_7285611
        // conserved-stack joint loop/BFS/crossover (sw_r6 on lane 2), and r2_lowlyworm
        // FragmentDesigner (solve_fragment_switch on non-zero lane 0 / Wave 2).
        if (now_sec() < deadline - 0.1 && !stop_flag.load()) {
            unsigned lk = static_cast<unsigned>(seed + worker_id);
            bool use_r6 = ((lk & 3u) == 2u);
            bool use_frag = ((lk & 3u) == 0u && !(seed == 0 && worker_id == 0) && rem >= 8.0);
            std::vector<std::string> sw_seeds = init_seqs;
            if (!out.seq.empty() && (sw_seeds.empty() || sw_seeds[0] != out.seq)) sw_seeds.insert(sw_seeds.begin(), out.seq);
            SolveOutcome sw_out = out;
            if (use_frag) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now, "fsw_init", out.seq, true);
                long_splice::solve_fragment_switch(pz, g, hub, deadline, stop_flag, worker_id, seed + worker_id * 17, sw_out, sw_seeds, false);
            } else if (use_r6) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now, "sw_r6_init", out.seq, true);
                sw_r6::solve_switch_r6(pz, g, hub, deadline, stop_flag, worker_id, seed + worker_id * 17, sw_out, sw_seeds, false);
            } else {
                emit_wasm_progress(out.evals, out.bp, out.gap, now, "sw_omni_init", out.seq, true);
                sw_omni::solve_switch_omni(pz, g, hub, deadline, stop_flag, seed + worker_id * 17, sw_out, init_seqs);
            }
            if (sw_out.solved) {
                out = sw_out;
                stop_flag.store(true);
                return;
            }
            if (out.seq.empty() || (!sw_out.seq.empty() && (sw_out.bp < out.bp || (sw_out.bp == out.bp && sw_out.gap < out.gap)))) {
                out = sw_out;
            } else {
                out.evals = std::max(out.evals, sw_out.evals);
            }
        }
        return;
    }

    // Single-state Vienna / Vienna2 / EternaFold / non-PK EternaFoldThreshknot:
#ifndef RNANVIL_WASM_V2
    if (!is_switch && pz.folder == "EternaFold" && !polish_only) {
        bool allow_adj = ef_adjoint_fits_wasm(pz.n);
        unsigned lk = static_cast<unsigned>(seed + worker_id);
        if (rem >= 4.0 && !(seed == 0 && worker_id == 0)) {
            if ((lk & 3u) == 1u || (!allow_adj && (lk & 1u) == 1u)) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now, "efc_init", out.seq, true);
                ef_construct::solve_ef_construct(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, false);
                return;
            }
            if ((lk & 3u) == 3u) {
                double p1_budget = std::min(1.5, rem * 0.12);
                std::atomic<bool> p1_stop(false);
                SolveOutcome p1_out;
                solve_mfe_worker(pz, g, hub, now + p1_budget, p1_stop, worker_id, seed, p1_out, init_seqs, false);
                out.evals += p1_out.evals;
                if (p1_out.solved) { int ev = out.evals; out = p1_out; out.evals = ev; stop_flag.store(true); return; }
                if (!p1_out.seq.empty()) {
                    out.seq = p1_out.seq; out.bp = p1_out.bp; out.gap = p1_out.gap;
                    out.stage = p1_out.stage; out.reasons = p1_out.reasons;
                }
                if (now_sec() < deadline - 0.2 && !stop_flag.load()) {
                    emit_wasm_progress(out.evals, out.bp, out.gap, now, "inve_init", out.seq, true);
                    std::vector<std::string> warm = init_seqs;
                    if (!out.seq.empty()) warm.insert(warm.begin(), out.seq);
                    inv_de::solve_solver_e_linkage(pz, g, hub, deadline, stop_flag, worker_id, seed, out, warm, false);
                }
                return;
            }
            if (allow_adj && (lk & 3u) == 2u) {
                double p1_budget = std::min(1.5, rem * 0.10);
                std::atomic<bool> p1_stop(false);
                SolveOutcome p1_out;
                solve_mfe_worker(pz, g, hub, now + p1_budget, p1_stop, worker_id, seed, p1_out, init_seqs, false);
                out.evals += p1_out.evals;
                if (p1_out.solved) {
                    int ev = out.evals;
                    out = p1_out;
                    out.evals = ev;
                    stop_flag.store(true);
                    return;
                }
                if (!p1_out.seq.empty()) {
                    out.seq = p1_out.seq; out.bp = p1_out.bp; out.gap = p1_out.gap;
                    out.stage = p1_out.stage; out.reasons = p1_out.reasons;
                }
                if (now_sec() < deadline - 0.2 && !stop_flag.load()) {
                    emit_wasm_progress(out.evals, out.bp, out.gap, now, "ef_adjoint:init", out.seq, true);
                    std::vector<std::string> warm = init_seqs;
                    if (!out.seq.empty()) warm.insert(warm.begin(), out.seq);
                    ef_adjoint_omni::solve_ef_adjoint_worker(pz, g, hub, deadline, stop_flag, worker_id, seed, out, warm, 1, out.evals);
                }
                return;
            }
        }
    }
#endif
    // Cold/warm bottom-up hairpin-growth (L < 220) or long-strand cut-and-splice (L >= 220) primary lane on Vienna / Vienna2 (lane 4 of 8)
    if (!is_switch && (pz.folder == "Vienna" || pz.folder == "Vienna2") && !polish_only &&
        rem >= 4.0 && !(seed == 0 && worker_id == 0)) {
        unsigned lk = static_cast<unsigned>(seed + worker_id);
        if ((lk & 7u) == 4u) {
            if (pz.n >= 220) {
                emit_wasm_progress(out.evals, out.bp, out.gap, now, "cs_init", out.seq, true);
                long_splice::solve_cut_splice(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, false);
            } else {
                emit_wasm_progress(out.evals, out.bp, out.gap, now, "hg_init", out.seq, true);
                hairpin_grow::solve_hairpin_grow(pz, g, hub, deadline, stop_flag, worker_id, seed, out, init_seqs, false);
            }
            return;
        }
        // Low-GC (max_gc <= 40 and < L/6) budgeted AU/GC opening boost on lane 6
        if ((lk & 7u) == 6u && p94_100a::lowgc_eligible(pz) && rem >= 6.0) {
            double au_budget = std::min(4.0, rem * 0.28);
            emit_wasm_progress(out.evals, out.bp, out.gap, now, "aulow_init", out.seq, true);
            p94_100a::solve_au_lowgc(pz, g, hub, now + au_budget, stop_flag, worker_id, seed, out, init_seqs, false);
            if (out.solved || stop_flag.load() || now_sec() >= deadline - 0.1) return;
        }
    }
    // Phase 1: fast core RNAnvil v2.1 + u1 polisher (50% budget, or 100% if polish_only / short budget)
    double p1_budget = (polish_only || rem < 4.0) ? rem : std::min(rem * 0.40, 12.0);
    std::atomic<bool> p1_stop(false);
    SolveOutcome p1_out;
    solve_mfe_worker(pz, g, hub, now + p1_budget, p1_stop, worker_id, seed, p1_out, init_seqs, polish_only);
    out.evals += p1_out.evals;
    if (p1_out.solved) {
        int ev = out.evals;
        out = p1_out;
        out.evals = ev;
        stop_flag.store(true);
        return;
    }
    if (!p1_out.seq.empty()) {
        out.seq = p1_out.seq; out.bp = p1_out.bp; out.gap = p1_out.gap;
        out.stage = p1_out.stage; out.reasons = p1_out.reasons;
    }

    // Phase 2: solver_c/d/p99 elite crossover + topology-first quota restitution + rival-cut screening
    if (!polish_only && now_sec() < deadline - 0.2 && !stop_flag.load()) {
        emit_wasm_progress(out.evals, out.bp, out.gap, now, "so_init", out.seq, true);
        SolveOutcome so_out;
        so_out.evals = out.evals;
        single_omni::solve_single_omni(pz, g, hub, deadline, stop_flag, worker_id, seed, so_out, out.seq);
        if (so_out.solved) {
            out = so_out;
            stop_flag.store(true);
            return;
        }
        if (out.seq.empty() || (!so_out.seq.empty() && (so_out.bp < out.bp || (so_out.bp == out.bp && so_out.gap < out.gap)))) {
            out = so_out;
        } else {
            out.evals = so_out.evals;
        }
    }
}

// Leave short runs (< 4 s) and pseudoknot/NuPACK runs 100% on the primary pipeline.
// On longer runs, reserve a focused endgame window (15%-28%) and specialize by
// (seed + worker_id) across the faithful v1.1 C++17 portfolio so each worker gives
// real budget to complementary heavy-hitters (P97, P100b, Solver F, Boltzmann V1/V2,
// EF/LFE surgical & SA polish, exact-rival switch polish, and dependency-free CEGAR/LNS/P99).
inline void solve_omni_worker(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                              double deadline, std::atomic<bool>& stop_flag,
                              int worker_id, int seed, SolveOutcome& out,
                              const std::vector<std::string>& init_seqs = {}, bool polish_only = false) {
    double now0 = now_sec();
    double budget = deadline - now0;
    bool eligible = (budget >= 4.0 && pz.folder != "NuPACK" && !pz.states.empty() &&
                     !pz.states[0].has_pk && pz.states[0].type != "pseudoknot");
    bool is_switch = (pz.states.size() > 1);
    bool is_v1 = (pz.folder == "Vienna");
    bool is_v2 = (pz.folder == "Vienna2");
    bool is_ef = (pz.folder == "EternaFold");
    bool is_lfe = (pz.folder == "LinearFoldE");

    double esc_frac = 0.0;
    if (eligible) {
        if (is_switch && (is_v1 || is_v2)) {
            esc_frac = (budget >= 6.0) ? 0.15 : 0.0;
        } else if (is_v1 || is_v2) {
            esc_frac = (budget >= 8.0) ? 0.25 : 0.18;
        } else if (is_ef) {
            esc_frac = 0.15;
        } else if (is_lfe) {
            esc_frac = 0.20;
        }
    }

    solve_primary_worker(pz, g, hub, deadline - esc_frac * budget, stop_flag,
                         worker_id, seed, out, init_seqs, polish_only);
    if (esc_frac <= 0.0 || out.solved || stop_flag.load() || now_sec() >= deadline - 0.1) return;

    auto make_warm = [&]() {
        std::vector<std::string> warm;
        if (!out.seq.empty()) warm.push_back(out.seq);
        for (const auto& s : init_seqs) {
            if (!s.empty() && (warm.empty() || s != warm[0])) warm.push_back(s);
        }
        return warm;
    };

    auto run_esc = [&](auto&& fn, const char* entry_stage, double sub_deadline) {
        if (out.solved || stop_flag.load() || now_sec() >= std::min(deadline, sub_deadline) - 0.05) return;
        emit_wasm_progress(out.evals, out.bp, out.gap, now0, entry_stage, out.seq, true);
        SolveOutcome prev = out;
        auto warm = make_warm();
        fn(pz, g, hub, std::min(deadline, sub_deadline), stop_flag, worker_id, seed, out, warm, polish_only);
        if (!out.solved && !prev.seq.empty()) {
            bool regressed = out.seq.empty() ||
                             std::tie(prev.bp, prev.gap) < std::tie(out.bp, out.gap);
            if (regressed) {
                int ev = std::max(out.evals, prev.evals);
                out = prev;
                out.evals = ev;
            }
        }
    };

    auto run_pair = [&](auto&& fn1, const char* st1, auto&& fn2, const char* st2) {
        double rem = deadline - now_sec();
        if (rem < 5.0) {
            run_esc(fn1, st1, deadline);
        } else {
            run_esc(fn1, st1, now_sec() + rem * 0.55);
            run_esc(fn2, st2, deadline);
        }
    };

    unsigned lane_key = static_cast<unsigned>(seed + worker_id);

    if (is_switch && (is_v1 || is_v2)) {
        run_esc(sw_polish::solve_switch_polish, "sw_pol_init", deadline);
        return;
    }

    if (is_v1) {
#ifndef RNANVIL_WASM_V2
        bool can_boltz = (pz.n <= 800 && hub.v1.has_partition() &&
                          (pz.states[0].type == "single" || pz.states[0].fold_version >= 2));
        // Match rnanvil_omni.py:666,695: gate motif_clamp on isolated base pairs (has_lone), not length alone.
        bool clamp_ok = (pz.has_lone && pz.n <= 400);
        bool low_gc = p94_100a::lowgc_eligible(pz);
        // Lanes 0-7 preserve Wave-1 assignments (lane 4 keeps inv_c+inv_d at all lengths;
        // lane 6 gives L < 400 to solver_b; lane 2 gives p94 a dedicated Wave-1 slot when !has_lone);
        // lanes 8-15 add coupled rival-cut LNS, donor-probe relay, and p94 for wider pools/waves.
        switch (lane_key & 15u) {
            case 0: run_pair(p100b::solve_p100b, "p100b_init", cegar_lns::solve_p99_cegar, "p99_init"); break;
            case 1: run_pair(hairpin_grow::solve_hairpin_grow, "hg_init", p97::solve_p97, "p97_init"); break;
            case 2:
                if (clamp_ok) run_pair(motif_clamp::solve_motif_clamp, "mclamp_init", solver_f::solve_solver_f, "sf_init");
                else run_pair(p94_100a::solve_p94, "p94_init", solver_f::solve_solver_f, "sf_init");
                break;
            case 3:
                if (can_boltz) run_pair(inv_de::solve_solver_e_linkage, "inve_init", boltz_v1::solve_boltz_v1, "boltz_v1_init");
                else run_pair(inv_de::solve_solver_e_linkage, "inve_init", inv_ab::solve_solver_a_factors, "inva_init");
                break;
            case 4: run_pair(inv_c::solve_solver_c_full, "invc_init", inv_de::solve_solver_d_full, "invd_init"); break;
            case 5: run_pair(p97::solve_p97, "p97_init", inv_ab::solve_solver_a_factors, "inva_init"); break;
            case 6:
                // rnanvil_omni.py _tier1_plan (line 465) runs solver_b on ordinary Vienna singles
                // with L < 400; at L >= 400 it drops to solver_c/e/a. p94 keeps L >= 400 here and
                // also has dedicated L < 400 coverage via lane 2 (!has_lone) and lane 14 (all).
                if (pz.n < 400) run_pair(p94_100a::solve_p100a, "p100a_init", inv_ab::solve_solver_b_pyramid, "invb_init");
                else run_pair(p94_100a::solve_p100a, "p100a_init", p94_100a::solve_p94, "p94_init");
                break;
            case 7:
                if (low_gc) {
                    if (pz.n >= 200) run_pair(p94_100a::solve_au_lowgc, "aulow_init", long_splice::solve_cut_splice, "cs_init");
                    else run_pair(p94_100a::solve_au_lowgc, "aulow_init", hairpin_grow::solve_hairpin_grow, "hg_init");
                } else if (can_boltz) {
                    if (pz.n >= 200) run_pair(boltz_v1::solve_boltz_v1, "boltz_v1_init", long_splice::solve_cut_splice, "cs_init");
                    else run_pair(boltz_v1::solve_boltz_v1, "boltz_v1_init", hairpin_grow::solve_hairpin_grow, "hg_init");
                } else {
                    run_pair(cegar_lns::solve_motif_cegar, "cegar_init", hairpin_grow::solve_hairpin_grow, "hg_init");
                }
                break;
            case 8: run_pair(coupled_cp::solve_lns_rival_cuts, "lns_cp_init", solve_donor_relay_adapter, "donor_init"); break;
            case 9: run_pair(solve_donor_relay_adapter, "donor_init", cegar_lns::solve_p99_cegar, "p99_init"); break;
            case 10: run_pair(coupled_cp::solve_lns_rival_cuts, "lns_cp_init", p100b::solve_p100b, "p100b_init"); break;
            case 11: run_pair(p97::solve_p97, "p97_init", solve_donor_relay_adapter, "donor_init"); break;
            case 12: run_pair(inv_c::solve_solver_c_full, "invc_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init"); break;
            case 13:
                if (clamp_ok) run_pair(motif_clamp::solve_motif_clamp, "mclamp_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init");
                else run_pair(solver_f::solve_solver_f, "sf_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init");
                break;
            case 14: run_pair(p94_100a::solve_p94, "p94_init", solve_donor_relay_adapter, "donor_init"); break;
            default:
                if (can_boltz) run_pair(boltz_v1::solve_boltz_v1, "boltz_v1_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init");
                else run_pair(cegar_lns::solve_motif_cegar, "cegar_init", solve_donor_relay_adapter, "donor_init");
                break;
        }
#endif
        return;
    }

    if (is_v2) {
#ifndef RNANVIL_WASM_V1
        bool can_boltz = (pz.n <= 800);
        bool clamp_ok = (pz.has_lone && pz.n <= 400);
        bool low_gc = p94_100a::lowgc_eligible(pz);
        switch (lane_key & 15u) {
            case 0: run_pair(p100b::solve_p100b, "p100b_init", cegar_lns::solve_motif_cegar, "cegar_init"); break;
            case 1:
                if (can_boltz) run_pair(hairpin_grow::solve_hairpin_grow, "hg_init", boltz_v2::solve_boltz_v2, "boltz_v2_init");
                else run_pair(hairpin_grow::solve_hairpin_grow, "hg_init", solver_f::solve_solver_f, "sf_init");
                break;
            case 2: run_pair(inv_de::solve_solver_d_full, "invd_init", cegar_lns::solve_p99_cegar, "p99_init"); break;
            case 3: run_pair(inv_de::solve_solver_e_linkage, "inve_init", inv_ab::solve_solver_a_factors, "inva_init"); break;
            case 4: run_pair(inv_c::solve_solver_c_full, "invc_init", p94_100a::solve_p100a, "p100a_init"); break;
            case 5:
                if (can_boltz) {
                    if (clamp_ok) run_pair(boltz_v2::solve_boltz_v2, "boltz_v2_init", motif_clamp::solve_motif_clamp, "mclamp_init");
                    else run_pair(boltz_v2::solve_boltz_v2, "boltz_v2_init", p94_100a::solve_p94, "p94_init");
                } else {
                    run_pair(solver_f::solve_solver_f, "sf_init", cegar_lns::solve_motif_cegar, "cegar_init");
                }
                break;
            // p97 supports Vienna2 (solver_p97.hpp supported()) but had no V2 lane.
            // p100b keeps lanes 0 and 7, so this slot can carry p97 instead.
            case 6: run_pair(inv_ab::solve_solver_b_pyramid, "invb_init", p97::solve_p97, "p97_init"); break;
            case 7:
                if (low_gc) {
                    if (pz.n >= 200) run_pair(p94_100a::solve_au_lowgc, "aulow_init", long_splice::solve_cut_splice, "cs_init");
                    else run_pair(p94_100a::solve_au_lowgc, "aulow_init", hairpin_grow::solve_hairpin_grow, "hg_init");
                } else if (pz.n >= 200) {
                    run_pair(solver_f::solve_solver_f, "sf_init", long_splice::solve_cut_splice, "cs_init");
                } else {
                    run_pair(solver_f::solve_solver_f, "sf_init", p100b::solve_p100b, "p100b_init");
                }
                break;
            case 8: run_pair(coupled_cp::solve_lns_rival_cuts, "lns_cp_init", solve_donor_relay_adapter, "donor_init"); break;
            case 9: run_pair(solve_donor_relay_adapter, "donor_init", cegar_lns::solve_p99_cegar, "p99_init"); break;
            case 10: run_pair(coupled_cp::solve_lns_rival_cuts, "lns_cp_init", p97::solve_p97, "p97_init"); break;
            case 11: run_pair(boltz_v2::solve_boltz_v2, "boltz_v2_init", solve_donor_relay_adapter, "donor_init"); break;
            case 12: run_pair(inv_c::solve_solver_c_full, "invc_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init"); break;
            case 13:
                if (clamp_ok) run_pair(motif_clamp::solve_motif_clamp, "mclamp_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init");
                else run_pair(solver_f::solve_solver_f, "sf_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init");
                break;
            case 14: run_pair(p94_100a::solve_p100a, "p100a_init", solve_donor_relay_adapter, "donor_init"); break;
            default: run_pair(cegar_lns::solve_motif_cegar, "cegar_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init"); break;
        }
#endif
        return;
    }

    if (is_ef) {
#ifndef RNANVIL_WASM_V2
        bool low_gc = p94_100a::lowgc_eligible(pz);
        // Lanes 0-6 unchanged; lane 7 uses dedicated ef_cegar_sat (p99_cegar stays on lane 5).
        switch (lane_key & 7u) {
            case 0: run_pair(ef_polish::solve_ef_fast_polish, "ef_fast_init", ef_construct::solve_ef_construct, "efc_init"); break;
            case 1: run_pair(ef_polish::solve_ef_fast_polish, "ef_fast_init", cegar_lns::solve_motif_cegar, "cegar_init"); break;
            case 2:
                if (low_gc) run_pair(p94_100a::solve_au_lowgc, "aulow_init", inv_de::solve_solver_e_linkage, "inve_init");
                else run_pair(ef_polish::solve_ef_sa_bp1, "ef_sa_init", inv_ab::solve_solver_a_factors, "inva_init");
                break;
            case 3: run_pair(inv_c::solve_solver_c_full, "invc_init", p100b::solve_p100b, "p100b_init"); break;
            case 4: run_pair(inv_de::solve_solver_d_full, "invd_init", ef_polish::solve_ef_fast_polish, "ef_fast_init"); break;
            case 5: run_pair(cegar_lns::solve_p99_cegar, "p99_init", ef_construct::solve_ef_construct, "efc_init"); break;
            case 6: run_pair(ef_polish::solve_ef_sa_bp1, "ef_sa_init", inv_de::solve_solver_d_full, "invd_init"); break;
            default: run_pair(ef_construct::solve_ef_construct, "efc_init", cegar_lns::solve_ef_cegar_sat, "ef_sat_init"); break;
        }
#endif
        return;
    }

    if (is_lfe) {
#ifndef RNANVIL_WASM_V2
        // Lanes 0-3 unchanged; lanes 4-7 wire v1.4 LFE repair beam, surrogate-off repair,
        // and coupled EF/LF CEGAR SAT / rival-cut LNS.
        switch (lane_key & 7u) {
            case 0: run_pair(ef_construct::solve_ef_construct, "efc_init", ef_polish::solve_ef_fast_polish, "ef_fast_init"); break;
            case 1: run_pair(ef_polish::solve_ef_fast_polish, "ef_fast_init", cegar_lns::solve_motif_cegar, "cegar_init"); break;
            case 2: run_pair(inv_c::solve_solver_c_full, "invc_init", p100b::solve_p100b, "p100b_init"); break;
            case 3: run_pair(inv_de::solve_solver_d_full, "invd_init", inv_ab::solve_solver_a_factors, "inva_init"); break;
            case 4: run_pair(solve_lfe_repair_beam_adapter, "lfe_beam_init", cegar_lns::solve_ef_cegar_sat, "ef_sat_init"); break;
            case 5: run_pair(solve_lfe_surr_off_adapter, "lfe_soff_init", coupled_cp::solve_lns_rival_cuts, "lns_cp_init"); break;
            case 6: run_pair(solve_lfe_repair_beam_adapter, "lfe_beam_init", p100b::solve_p100b, "p100b_init"); break;
            default: run_pair(cegar_lns::solve_ef_cegar_sat, "ef_sat_init", solve_lfe_surr_off_adapter, "lfe_soff_init"); break;
        }
#endif
        return;
    }
}

}  // namespace rnanvil
