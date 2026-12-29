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
#endif
#include "solver_tk.hpp"
#include <algorithm>
#include <atomic>
#include <string>
#include <vector>

namespace rnanvil {

// Unified multi-phase omni dispatcher shared by both native CLI (main.cpp) and WebAssembly (wasm_api.cpp).
// Preserves single-threaded safety on Vienna/Vienna2/NuPACK when called with threads=1.
inline void solve_omni_worker(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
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
        out.seq = p1_out.seq; out.bp = p1_out.bp; out.gap = p1_out.gap; out.reasons = p1_out.reasons;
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

}  // namespace rnanvil
