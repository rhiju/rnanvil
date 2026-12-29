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
#include "solver_ef_polish.hpp"
#include "solver_boltz_v1.hpp"
#endif
#ifndef RNANVIL_WASM_V1
#include "solver_boltz_v2.hpp"
#endif
#include "solver_p97.hpp"
#include "solver_p100b.hpp"
#include "solver_f.hpp"
#include "solver_switch_polish.hpp"
#include "solver_cegar_lns.hpp"
#include "solver_tk.hpp"
#include <algorithm>
#include <atomic>
#include <string>
#include <vector>

namespace rnanvil {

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
        bool allow_adj = true;
#ifdef __EMSCRIPTEN__
        allow_adj = (pz.n <= 800);
#endif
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
        }
#endif
        solve_tk_worker(pz, g, hub, deadline, stop_flag, worker_id, seed, out);
        return;
    }
    if (pz.folder == "LinearFoldE") {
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
        // Phase 2 (remaining ~85% budget): full v2_8710065 decoy-guided helix/ILS switch solver!
        if (now_sec() < deadline - 0.1 && !stop_flag.load()) {
            emit_wasm_progress(out.evals, out.bp, out.gap, now, "sw_omni_init", out.seq, true);
            std::vector<std::string> sw_seeds = init_seqs;
            SolveOutcome sw_out;
            sw_out.evals = out.evals;
            sw_omni::solve_switch_omni(pz, g, hub, deadline, stop_flag, seed + worker_id * 17, sw_out, sw_seeds);
            if (sw_out.solved) {
                out = sw_out;
                stop_flag.store(true);
                return;
            }
            if (out.seq.empty() || (!sw_out.seq.empty() && (sw_out.bp < out.bp || (sw_out.bp == out.bp && sw_out.gap < out.gap)))) {
                out = sw_out;
            } else {
                out.evals = sw_out.evals;
            }
        }
        return;
    }

    // Single-state Vienna / Vienna2 / EternaFold / non-PK EternaFoldThreshknot:
#ifndef RNANVIL_WASM_V2
    if (!is_switch && pz.folder == "EternaFold" && !polish_only) {
        bool allow_adj = true;
#ifdef __EMSCRIPTEN__
        allow_adj = (pz.n <= 800);
#endif
        if (allow_adj && rem >= 4.0 && !(seed == 0 && worker_id == 0) && ((seed + worker_id) % 3 == 2)) {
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
#endif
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
        switch (lane_key & 3u) {
            case 0: run_pair(p100b::solve_p100b, "p100b_init", cegar_lns::solve_p99_cegar, "p99_init"); break;
            case 1: run_pair(p97::solve_p97, "p97_init", cegar_lns::solve_motif_cegar, "cegar_init"); break;
            case 2: run_pair(cegar_lns::solve_p99_cegar, "p99_init", solver_f::solve_solver_f, "sf_init"); break;
            default:
                if (can_boltz) run_pair(boltz_v1::solve_boltz_v1, "boltz_v1_init", p100b::solve_p100b, "p100b_init");
                else run_pair(solver_f::solve_solver_f, "sf_init", p100b::solve_p100b, "p100b_init");
                break;
        }
#endif
        return;
    }

    if (is_v2) {
#ifndef RNANVIL_WASM_V1
        bool can_boltz = (pz.n <= 800 && pz.states[0].type == "single" && hub.v2.has_partition());
        switch (lane_key & 3u) {
            case 0: run_pair(p100b::solve_p100b, "p100b_init", cegar_lns::solve_motif_cegar, "cegar_init"); break;
            case 1:
                if (can_boltz) run_pair(boltz_v2::solve_boltz_v2, "boltz_v2_init", solver_f::solve_solver_f, "sf_init");
                else run_pair(solver_f::solve_solver_f, "sf_init", cegar_lns::solve_p99_cegar, "p99_init");
                break;
            case 2: run_pair(cegar_lns::solve_p99_cegar, "p99_init", p100b::solve_p100b, "p100b_init"); break;
            default:
                if (can_boltz) run_pair(solver_f::solve_solver_f, "sf_init", boltz_v2::solve_boltz_v2, "boltz_v2_init");
                else run_pair(solver_f::solve_solver_f, "sf_init", cegar_lns::solve_motif_cegar, "cegar_init");
                break;
        }
#endif
        return;
    }

    if (is_ef) {
#ifndef RNANVIL_WASM_V2
        switch (lane_key % 3u) {
            case 0: run_pair(ef_polish::solve_ef_fast_polish, "ef_fast_init", ef_polish::solve_ef_sa_bp1, "ef_sa_init"); break;
            case 1: run_pair(ef_polish::solve_ef_fast_polish, "ef_fast_init", cegar_lns::solve_motif_cegar, "cegar_init"); break;
            default: run_pair(ef_polish::solve_ef_sa_bp1, "ef_sa_init", p100b::solve_p100b, "p100b_init"); break;
        }
#endif
        return;
    }

    if (is_lfe) {
#ifndef RNANVIL_WASM_V2
        if ((lane_key & 1u) == 0) {
            run_esc(ef_polish::solve_ef_fast_polish, "ef_fast_init", deadline);
        } else {
            run_pair(ef_polish::solve_ef_fast_polish, "ef_fast_init", cegar_lns::solve_motif_cegar, "cegar_init");
        }
#endif
        return;
    }
}

}  // namespace rnanvil
