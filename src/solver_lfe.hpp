#pragma once
#if defined(RNANVIL_WASM_LFE) && !defined(__EMSCRIPTEN__)
// engine_lfe.hpp declares the in-process wrapper only under Emscripten.
extern "C" int rnanvil_lfe_fold_inproc(const char*, char*, double*);
#endif
#include "engine_hub.hpp"
#include "polisher_u1.hpp"
#include "puzzle.hpp"
#include "solver_mfe.hpp"
#include "solver_openings.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace rnanvil {

// Native C++17 LinearFoldE solver mirroring rnanvil-omni's ef_surr + lfe_polish pipeline:
//   Stage 1 (ef_surr, ~35% budget): solve using fast in-process EternaFold + u1 polisher,
//     then certify candidate(s) on exact LinearFoldE.
//   Stage 2 (lfe_polish, remaining budget): beam-aware LinearFoldE repair with exact
//     GC/GU/AU/lock/consecutive invariants (extra-pair smashing, missing-stem strengthening,
//     quota-preserving paired donor swaps, flanking loop mismatch tuning, multi-edit LNS escape).
namespace lfe_omni {

inline int pair_kind(char a, char b) {
    if ((a == 'G' && b == 'C') || (a == 'C' && b == 'G')) return 0;
    if ((a == 'A' && b == 'U') || (a == 'U' && b == 'A')) return 1;
    if ((a == 'G' && b == 'U') || (a == 'U' && b == 'G')) return 2;
    return -1;
}

inline void solve_lfe_omni(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                           double deadline, std::atomic<bool>& stop_flag,
                           int worker_id, int seed, SolveOutcome& out,
                           const std::vector<std::string>& init_seqs = {}, bool polish_only = false) {
    double t_start = now_sec();
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL +
                        static_cast<uint64_t>(worker_id) * 0xbf58476d1ce4e5b9ULL + 31);
    int n = pz.n;
    const auto& tpt = pz.states[0].target_pt;
    u1::ExactQuota eq = u1::ExactQuota::build(pz, g);
    static const char* P6[6] = {"GC", "CG", "AU", "UA", "GU", "UG"};
    static const char* PKIND[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};

    std::vector<int> free_pl, free_u;
    for (const auto& pr : g.pairs_0) {
        if (!pz.locked[pr.first] && !pz.locked[pr.second]) free_pl.push_back(pr.first);
    }
    for (int u : g.unpaired_0) if (!pz.locked[u]) free_u.push_back(u);

    auto tviol_of = [&](const std::string& s) -> int { return eq.total_viol(pz, g, s); };

    bool has_best = false;
    int best_tv = 999999, best_bp = 999999;
    double best_gap = 1e9;
    std::string best_seq;
    EvalResult best_er;

    auto eval_lfe = [&](const std::string& seq, const char* stage) -> EvalResult {
        EvalResult er = hub.evaluate(pz, seq, false);
        ++out.evals;
        int tv = tviol_of(seq);
        if (er.solved) {
            stop_flag.store(true);
            out.solved = true; out.seq = seq; out.bp = 0; out.gap = 0.0; out.stage = stage; out.reasons.clear();
            emit_wasm_progress(out.evals, 0, 0.0, t_start, stage, seq, true);
            return er;
        }
        bool imp = !has_best || tv < best_tv || (tv == best_tv && (er.bp < best_bp || (er.bp == best_bp && er.gap < best_gap - 1e-6)));
        if (imp) {
            has_best = true; best_tv = tv; best_bp = er.bp; best_gap = er.gap; best_seq = seq; best_er = er;
            out.seq = seq; out.bp = er.bp; out.gap = er.gap; out.reasons = er.reasons; out.stage = stage;
            emit_wasm_progress(out.evals, best_bp, best_gap, t_start, stage, best_seq, false);
        } else {
            emit_wasm_progress(out.evals, best_bp, best_gap, t_start, stage, best_seq, false);
        }
        return er;
    };

    // Test any warm-start seeds directly on real LinearFoldE
    for (const auto& iseq : init_seqs) {
        if (static_cast<int>(iseq.size()) != n) continue;
        eval_lfe(iseq, "lfe_init");
        if (stop_flag.load()) return;
    }

    // --- Stage 1: ef_surr (solve on exact EternaFold, certify on real LinearFoldE) ---
    if (!polish_only && hub.ef.loaded && pz.states[0].type == "single" && !pz.states[0].has_pk && now_sec() < deadline - 0.5) {
        Puzzle pz_ef = pz;
        pz_ef.folder = "EternaFold";
        double rem = deadline - now_sec();
        double ef_budget = std::min(rem * 0.45, std::max(1.5, rem - 2.0));
        double ef_dl = now_sec() + ef_budget;
        std::atomic<bool> ef_stop(false);
        SolveOutcome ef_out;
        solve_mfe_worker(pz_ef, g, hub, ef_dl, ef_stop, worker_id, seed, ef_out, init_seqs, false);
        out.evals += ef_out.evals;
        if (!ef_out.seq.empty() && static_cast<int>(ef_out.seq.size()) == n) {
            eval_lfe(ef_out.seq, "lfe_ef_surr");
            if (stop_flag.load()) return;
        }
        if (now_sec() < deadline - 0.4 && ef_budget > 2.5 && !stop_flag.load()) {
            // Try a second distinct EternaFold seed quickly
            std::atomic<bool> ef_stop2(false);
            SolveOutcome ef_out2;
            double ef_dl2 = std::min(deadline - 0.5, now_sec() + std::min(6.0, (deadline - now_sec()) * 0.3));
            solve_mfe_worker(pz_ef, g, hub, ef_dl2, ef_stop2, worker_id + 1, seed + 101, ef_out2, {}, false);
            out.evals += ef_out2.evals;
            if (!ef_out2.seq.empty() && static_cast<int>(ef_out2.seq.size()) == n) {
                eval_lfe(ef_out2.seq, "lfe_ef_surr2");
                if (stop_flag.load()) return;
            }
        }
    }

    // --- Stage 2: Native LinearFoldE beam-aware quota-preserving local search / LNS ---
    std::string cur = has_best ? best_seq : make_quota_opening(pz, g, rng, worker_id, hub.ef.loaded ? hub.ef.stack_table : nullptr);
    EvalResult cur_er = has_best ? best_er : eval_lfe(cur, "lfe_open");
    if (stop_flag.load()) return;
    int cur_tv = tviol_of(cur);

    auto collect_defects = [&](const EvalResult& er, std::vector<int>& miss_pl, std::vector<int>& extra_pos,
                               std::vector<int>& good_pl, std::vector<int>& bad_u) {
        miss_pl.clear(); extra_pos.clear(); good_pl.clear(); bad_u.clear();
        std::vector<int> ppt;
        try { ppt = pair_table(er.preds.empty() ? pz.states[0].target : er.preds[0]); }
        catch (...) { ppt.assign(n, -1); }
        std::vector<char> bad_flag(n, 0);
        for (int i = 0; i < n; ++i) {
            if (ppt[i] != tpt[i]) {
                bad_flag[i] = 1;
                if (tpt[i] >= 0) bad_flag[tpt[i]] = 1;
                if (ppt[i] >= 0) { bad_flag[ppt[i]] = 1; if (!pz.locked[i]) extra_pos.push_back(i); }
            }
        }
        std::set<int> mp_s, bu_s;
        for (int i : free_pl) {
            int j = tpt[i];
            if (ppt[i] != j) {
                mp_s.insert(i);
                if (i > 0 && tpt[i - 1] == j + 1 && !pz.locked[i - 1] && !pz.locked[j + 1]) mp_s.insert(i - 1);
                if (j - i > 2 && tpt[i + 1] == j - 1 && !pz.locked[i + 1] && !pz.locked[j - 1]) mp_s.insert(i + 1);
            } else {
                good_pl.push_back(i);
            }
        }
        for (int u : free_u) {
            bool near = bad_flag[u];
            if (!near && u > 0 && bad_flag[u - 1]) near = true;
            if (!near && u + 1 < n && bad_flag[u + 1]) near = true;
            if (near) bu_s.insert(u);
        }
        miss_pl.assign(mp_s.begin(), mp_s.end());
        bad_u.assign(bu_s.begin(), bu_s.end());
    };

    auto apply_quota_swap = [&](std::string& s, const std::vector<int>& miss_pl, const std::vector<int>& good_pl,
                                int cur_kind_want = -1) -> bool {
        if (miss_pl.empty() || good_pl.empty()) return false;
        int m_i = miss_pl[rng() % miss_pl.size()];
        int m_j = tpt[m_i];
        int mk = pair_kind(s[m_i], s[m_j]);
        int target_k = (cur_kind_want >= 0) ? cur_kind_want : ((mk == 0) ? (1 + (rng() & 1)) : 0);
        if (target_k == mk) return false;
        // Find a healthy donor pair of kind target_k
        std::vector<int> donors;
        for (int d_i : good_pl) {
            if (d_i == m_i) continue;
            if (pair_kind(s[d_i], s[tpt[d_i]]) == target_k) donors.push_back(d_i);
        }
        if (donors.empty()) return false;
        int d_i = donors[rng() % donors.size()];
        int d_j = tpt[d_i];
        const char* p_new_m = PKIND[target_k][rng() & 1];
        const char* p_new_d = PKIND[mk][rng() & 1];
        s[m_i] = p_new_m[0]; s[m_j] = p_new_m[1];
        s[d_i] = p_new_d[0]; s[d_j] = p_new_d[1];
        return true;
    };

    auto apply_one_move = [&](std::string& cand, const std::vector<int>& miss_pl,
                              const std::vector<int>& extra_pos, const std::vector<int>& good_pl,
                              const std::vector<int>& bad_u) -> bool {
        int pick = static_cast<int>(rng() % 100);
        if (pick < 28 && !miss_pl.empty() && !good_pl.empty()) {
            // Quota-preserving donor swap (upgrade missing pair to GC, donate healthy GC -> AU/GU)
            if (apply_quota_swap(cand, miss_pl, good_pl, 0)) return true;
        }
        if (pick < 52 && !miss_pl.empty()) {
            // Orientation flip on missing pair or stem neighbor
            int i = miss_pl[rng() % miss_pl.size()], j = tpt[i];
            std::swap(cand[i], cand[j]);
            return true;
        }
        if (pick < 74 && (!bad_u.empty() || !extra_pos.empty())) {
            // Smash extra pair / tune flanking unpaired loop base (A/C bias)
            int u = -1;
            if (!bad_u.empty() && (rng() % 100 < 70)) u = bad_u[rng() % bad_u.size()];
            else if (!extra_pos.empty()) {
                for (int t = 0; t < 6; ++t) {
                    int p = extra_pos[rng() % extra_pos.size()];
                    if (tpt[p] < 0 && !pz.locked[p]) { u = p; break; }
                }
            }
            if (u >= 0) {
                static const char* AC_BIAS = "AAACCU";
                char nb = AC_BIAS[rng() % 6];
                if (nb == cand[u]) nb = (cand[u] == 'A') ? 'C' : 'A';
                cand[u] = nb;
                return true;
            }
        }
        if (pick < 88 && !free_pl.empty()) {
            // Legal pair-kind mutation within quota slack (or orientation flip if zero slack)
            int i = free_pl[rng() % free_pl.size()], j = tpt[i];
            const char* np = P6[rng() % 6];
            std::string trial = cand;
            trial[i] = np[0]; trial[j] = np[1];
            if (tviol_of(trial) <= cur_tv) { cand = std::move(trial); return true; }
            std::swap(cand[i], cand[j]);
            return true;
        }
        if (!free_u.empty()) {
            int u = free_u[rng() % free_u.size()];
            static const char* B = "ACGU";
            char nb = B[rng() % 4];
            if (nb == cand[u]) nb = (nb == 'A') ? 'C' : 'A';
            cand[u] = nb;
            return true;
        }
        return false;
    };

    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::vector<int> miss_pl, extra_pos, good_pl, bad_u;
    collect_defects(cur_er, miss_pl, extra_pos, good_pl, bad_u);
    int stale = 0;
    int step = 0;
    while (now_sec() < deadline - 0.15 && !stop_flag.load()) {
        ++step;
        double frac = std::min(1.0, (now_sec() - t_start) / std::max(0.5, deadline - t_start));
        double temp = std::max(0.08, 1.2 * std::pow(0.06, frac));
        std::string cand = cur;
        int n_edits = (stale >= 24) ? (2 + static_cast<int>(rng() % 3)) : 1;
        bool changed = false;
        for (int e = 0; e < n_edits; ++e) {
            if (apply_one_move(cand, miss_pl, extra_pos, good_pl, bad_u)) changed = true;
        }
        if (!changed || cand == cur) continue;
        int c_tv = tviol_of(cand);
        // Hard-enforce no worsening of constraint violations when already feasible
        if (cur_tv == 0 && c_tv > 0) continue;
        if (c_tv > cur_tv + 1) continue;

        EvalResult er = eval_lfe(cand, (n_edits > 1) ? "lfe_lns" : "lfe_polish");
        if (stop_flag.load()) return;

        bool accept = false;
        if (c_tv < cur_tv) accept = true;
        else if (c_tv == cur_tv) {
            if (er.bp < cur_er.bp) accept = true;
            else if (er.bp == cur_er.bp && er.gap <= cur_er.gap) accept = true;
            else {
                double dcost = (er.bp - cur_er.bp) * 0.65 + std::max(0.0, er.gap - cur_er.gap) * 0.25;
                if (uni(rng) < std::exp(-dcost / temp)) accept = true;
            }
        }
        if (accept) {
            bool strictly = (c_tv < cur_tv) || (c_tv == cur_tv && (er.bp < cur_er.bp || (er.bp == cur_er.bp && er.gap < cur_er.gap - 1e-6)));
            cur = std::move(cand); cur_er = std::move(er); cur_tv = c_tv;
            collect_defects(cur_er, miss_pl, extra_pos, good_pl, bad_u);
            stale = strictly ? 0 : (stale + 1);
        } else {
            ++stale;
        }
        if (stale >= 80 && now_sec() < deadline - 0.5) {
            stale = 0;
            if (has_best && (rng() % 100 < 65)) {
                cur = best_seq; cur_er = best_er; cur_tv = best_tv;
            } else {
                cur = make_quota_opening(pz, g, rng, worker_id + step, hub.ef.loaded ? hub.ef.stack_table : nullptr);
                cur_er = eval_lfe(cur, "lfe_restart");
                if (stop_flag.load()) return;
                cur_tv = tviol_of(cur);
            }
            collect_defects(cur_er, miss_pl, extra_pos, good_pl, bad_u);
        }
    }
    if (has_best && !out.solved) {
        out.seq = best_seq; out.bp = best_bp; out.gap = best_gap; out.reasons = best_er.reasons;
    }
}

}  // namespace lfe_omni
}  // namespace rnanvil
