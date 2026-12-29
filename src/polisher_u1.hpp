#pragma once
#include "engine_hub.hpp"
#include "puzzle.hpp"
#include "solver_openings.hpp"
#include "solver_single_v2.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <deque>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

namespace rnanvil {
namespace u1 {

inline double now_sec_u1() {
    using clk = std::chrono::steady_clock;
    static const auto t0 = clk::now();
    return std::chrono::duration<double>(clk::now() - t0).count();
}

// Compute effective [lo, hi] pair-count bounds taking into account BOTH locked pairs
// and half-locked pairs whose locked base forces a single pair kind (C:* -> GC, A:* -> AU).
struct ExactQuota {
    QuotaBounds qb;
    std::vector<int> free_pl;      // both endpoints unlocked
    std::vector<int> half_pl;      // exactly one endpoint unlocked, locked base in {G, U}
    int fixed_cnt[3] = {0, 0, 0};  // GC, AU, GU forced by locks
    int wob_g_cnt = 0;             // half-locked G:* (can be GC or GU)
    int wob_u_cnt = 0;             // half-locked U:* (can be AU or GU)
    bool constrained = false;

    static ExactQuota build(const Puzzle& pz, const TargetGraph& g) {
        ExactQuota eq;
        eq.qb = QuotaBounds::build(pz, g);
        eq.constrained = (eq.qb.has_pair_bounds || eq.qb.has_consec || pz.con.min_pairs > 0);
        for (const auto& pr : g.pairs_0) {
            int i = pr.first, j = pr.second;
            bool li = pz.locked[i], lj = pz.locked[j];
            if (!li && !lj) {
                eq.free_pl.push_back(i);
            } else if (li && lj) {
                int k = pair_kind(pz.begin_seq[i], pz.begin_seq[j]);
                if (k >= 0 && k < 3) ++eq.fixed_cnt[k];
            } else {
                char lb = li ? pz.begin_seq[i] : pz.begin_seq[j];
                if (lb == 'C') ++eq.fixed_cnt[0];
                else if (lb == 'A') ++eq.fixed_cnt[1];
                else if (lb == 'G') { eq.half_pl.push_back(i); ++eq.wob_g_cnt; }
                else if (lb == 'U') { eq.half_pl.push_back(i); ++eq.wob_u_cnt; }
            }
        }
        // Tighten qb bounds using lock-forced counts
        int nf = static_cast<int>(eq.free_pl.size());
        int min_k[3] = {eq.fixed_cnt[0], eq.fixed_cnt[1], eq.fixed_cnt[2]};
        int max_k[3] = {
            eq.fixed_cnt[0] + nf + eq.wob_g_cnt,
            eq.fixed_cnt[1] + nf + eq.wob_u_cnt,
            eq.fixed_cnt[2] + nf + eq.wob_g_cnt + eq.wob_u_cnt
        };
        for (int k = 0; k < 3; ++k) {
            eq.qb.lo[k] = std::max(eq.qb.lo[k], min_k[k]);
            eq.qb.hi[k] = std::min(eq.qb.hi[k], max_k[k]);
        }
        for (int pass = 0; pass < 3; ++pass) {
            for (int k = 0; k < 3; ++k) {
                int j1 = (k + 1) % 3, j2 = (k + 2) % 3;
                eq.qb.lo[k] = std::max(eq.qb.lo[k], eq.qb.n_pairs - eq.qb.hi[j1] - eq.qb.hi[j2]);
                eq.qb.hi[k] = std::min(eq.qb.hi[k], eq.qb.n_pairs - eq.qb.lo[j1] - eq.qb.lo[j2]);
            }
        }
        return eq;
    }

    inline bool pair_can_be_kind(const Puzzle& pz, const TargetGraph& g, int i, int nk) const {
        int j = g.pt0[i];
        bool li = pz.locked[i], lj = pz.locked[j];
        if (li && lj) return pair_kind(pz.begin_seq[i], pz.begin_seq[j]) == nk;
        if (!li && !lj) return nk >= 0 && nk < 3;
        char lb = li ? pz.begin_seq[i] : pz.begin_seq[j];
        if (lb == 'C') return nk == 0;
        if (lb == 'A') return nk == 1;
        if (lb == 'G') return (nk == 0 || nk == 2);
        if (lb == 'U') return (nk == 1 || nk == 2);
        return false;
    }

    // Fill (out_a, out_b) for pair (i, j) with pair kind nk and orientation o in {0, 1}
    inline bool assign_pair_chars(const Puzzle& pz, int i, int j, int nk, int o, char& out_a, char& out_b) const {
        static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
        bool li = pz.locked[i], lj = pz.locked[j];
        if (li && lj) return false;
        if (!li && !lj) {
            out_a = KP[nk][o][0];
            out_b = KP[nk][o][1];
            return true;
        }
        if (o != 0) return false; // half-locked pair has unique orientation for a given kind
        if (li) {
            char lb = pz.begin_seq[i];
            if (lb == 'G') {
                if (nk == 0) { out_a = 'G'; out_b = 'C'; return true; }
                if (nk == 2) { out_a = 'G'; out_b = 'U'; return true; }
            } else if (lb == 'U') {
                if (nk == 1) { out_a = 'U'; out_b = 'A'; return true; }
                if (nk == 2) { out_a = 'U'; out_b = 'G'; return true; }
            }
            return false;
        } else {
            char lb = pz.begin_seq[j];
            if (lb == 'G') {
                if (nk == 0) { out_a = 'C'; out_b = 'G'; return true; }
                if (nk == 2) { out_a = 'U'; out_b = 'G'; return true; }
            } else if (lb == 'U') {
                if (nk == 1) { out_a = 'A'; out_b = 'U'; return true; }
                if (nk == 2) { out_a = 'G'; out_b = 'U'; return true; }
            }
            return false;
        }
    }

    inline bool is_half_locked(const Puzzle& pz, int i, int j) const {
        return pz.locked[i] != pz.locked[j];
    }

    inline int pair_viol_cnt(const int cnt[3]) const {
        return qb.pair_viol(cnt);
    }

    inline int total_viol(const Puzzle& pz, const TargetGraph& g, const std::string& seq) const {
        int cnt[3] = {0, 0, 0};
        count_pairs(seq, g.pt0, cnt[0], cnt[1], cnt[2]);
        int v = qb.pair_viol(cnt);
        int cv = 0;
        check_consec_ok(seq, pz.con.max_consec, &cv);
        v += cv;
        // Also penalize non-canonical target pairs
        for (const auto& pr : g.pairs_0) {
            if (!is_canonical(seq[pr.first], seq[pr.second])) v += 10;
        }
        return v;
    }

    inline bool consec_ok(const Puzzle& pz, const std::string& seq) const {
        if (!qb.has_consec) return true;
        return check_consec_ok(seq, pz.con.max_consec);
    }

    // Legal pair-kind options for position i
    inline int pair_kind_choices(const Puzzle& pz, const TargetGraph& g, int i, int out_nk[3]) const {
        int n = 0;
        for (int nk = 0; nk < 3; ++nk) {
            if (qb.hi[nk] > 0 && pair_can_be_kind(pz, g, i, nk)) out_nk[n++] = nk;
        }
        return n;
    }
};

struct RivalItem {
    std::string st;
    std::vector<int> pt0;
    std::vector<short> pt1;
    std::vector<std::pair<int, int>> pairs;
    bool has_apt = false;
};

struct PolisherState {
    bool solved = false;
    std::string seq;
    std::string pred;
    std::vector<int> pred_pt;
    int bp = 999999;
    int tviol = 999999;
    double gap = 1e9;
    double et = 1e9;
    std::string stage;
    std::vector<std::string> reasons;
};

enum EngineMode {
    ENG_V1 = 0,
    ENG_V2 = 1,
    ENG_EF = 2,
};

// Lightweight exact single-state Vienna1 / Vienna2 / EternaFold context for zero-alloc screening and folding
struct SingleVContext {
    const Puzzle& pz;
    const TargetGraph& g;
    const ExactQuota& eq;
    const std::vector<LoopMotif>& motifs;
    const std::vector<std::vector<int>>& pos_to_motifs;
    const std::vector<double>& need_w;
    const std::vector<double>& donor_w;
    EngineHub& hub;
    EngineMode eng_mode;
    bool is_v1;
    bool is_ef = false;
    bool is_apt = false;
    bool is_old_apt = false;
    bool target_has_apt = false;
    double apt_bonus = 0.0;
    std::vector<short> target_pt1;
    std::vector<std::pair<int, int>> target_pairs;
    std::vector<short> S, S1;
    EternaFoldParams::ViterbiWS vws;
    EternaFoldParams::ViterbiWS64 vws64;
    std::vector<int> ef_x, ef_tid;
    std::vector<char> is_triloop_left;
    std::vector<int> triloop_locked;
    std::deque<RivalItem> rivals;
    size_t max_rivals = 128;
    std::unordered_set<std::string> folded_seen;
    int* evals_ptr = nullptr;
    std::atomic<bool>& stop_flag;

    SingleVContext(const Puzzle& pz_, const TargetGraph& g_, const ExactQuota& eq_,
                   const std::vector<LoopMotif>& motifs_,
                   const std::vector<std::vector<int>>& p2m_,
                   const std::vector<double>& nw_, const std::vector<double>& dw_,
                   EngineHub& hub_, bool is_v1_,
                   std::atomic<bool>& stop_, int* evals_p = nullptr,
                   EngineMode em_override = ENG_V1, bool use_override = false)
        : pz(pz_), g(g_), eq(eq_), motifs(motifs_), pos_to_motifs(p2m_),
          need_w(nw_), donor_w(dw_), hub(hub_),
          eng_mode(use_override ? em_override : (is_v1_ ? ENG_V1 : ENG_V2)),
          is_v1(eng_mode == ENG_V1), is_ef(eng_mode == ENG_EF),
          evals_ptr(evals_p), stop_flag(stop_) {
        Vienna1Engine::pt0_to_pt1(g.pt0, target_pt1);
        target_pairs = g.pairs_0;
        is_triloop_left.assign(pz.n, 0);
        if (is_ef) {
            max_rivals = (pz.n <= 600) ? 64 : 32;
            std::vector<int> free_tl;
            for (const auto& pr : g.pairs_0) {
                int i = pr.first, j = pr.second;
                if (j - i - 1 == 3 && !pz.states[0].has_pk && g.children[i + 1].empty() &&
                    eq.pair_can_be_kind(pz, g, i, 0)) {
                    is_triloop_left[i] = 1;
                    if (!pz.locked[i] || !pz.locked[j]) free_tl.push_back(i);
                }
            }
            int need_tl_gc = eq.fixed_cnt[0] + static_cast<int>(free_tl.size());
            if (!free_tl.empty() && need_tl_gc <= eq.qb.hi[0] &&
                (eq.qb.n_pairs - std::max(eq.qb.lo[0], need_tl_gc) - eq.qb.lo[2]) >= eq.qb.lo[1]) {
                triloop_locked = std::move(free_tl);
            }
        }
        const auto& st0 = pz.states[0];
        if (!is_ef && st0.type == "aptamer") {
            if (st0.uses_loop_site()) {
                is_apt = true;
                apt_bonus = st0.bonus_pos * 0.01;
                target_has_apt = st0.loop.valid && has_site(g.pt0, st0.loop);
            } else {
                is_old_apt = true;
            }
        }
    }

    inline int energy_cc(const std::string& seq, short* pt1) {
        return is_v1 ? hub.v1.energy_pt_cc(seq, pt1, S.data(), S1.data())
                     : hub.v2.energy_pt_cc(seq, pt1, S.data(), S1.data());
    }

    inline bool is_triloop_locked_pair(int i) const {
        if (triloop_locked.empty() || i < 0 || i >= pz.n || !is_triloop_left[i]) return false;
        return std::find(triloop_locked.begin(), triloop_locked.end(), i) != triloop_locked.end();
    }

    inline void add_rival(const std::string& st, const std::vector<int>& pt0) {
        if (st == pz.states[0].target) return;
        for (auto it = rivals.begin(); it != rivals.end(); ++it) {
            if (it->st == st) {
                if (it + 1 != rivals.end()) {
                    RivalItem tmp = std::move(*it);
                    rivals.erase(it);
                    rivals.push_back(std::move(tmp));
                }
                return;
            }
        }
        RivalItem rv;
        rv.st = st;
        rv.pt0 = pt0;
        if (!is_ef) Vienna1Engine::pt0_to_pt1(pt0, rv.pt1);
        for (int i = 0; i < pz.n; ++i) if (pt0[i] > i) rv.pairs.push_back({i, pt0[i]});
        rv.has_apt = is_apt && has_site(pt0, pz.states[0].loop);
        if (rivals.size() >= max_rivals) rivals.pop_front();
        rivals.push_back(std::move(rv));
    }

    inline double target_energy(const std::string& seq) {
        for (const auto& bp : target_pairs) {
            if (!is_canonical(seq[bp.first], seq[bp.second])) return 1e9;
        }
        if (is_ef) {
            return -hub.ef.target_score_ws(seq, g.pt0, ef_x, ef_tid);
        }
        Vienna1Engine::encode_seq(seq, S, S1);
        double e = energy_cc(seq, target_pt1.data()) * 0.01;
        if (target_has_apt) e -= apt_bonus;
        return e;
    }

    // Fast lower bound on (E_target - min_R E_R) across ALL cached rivals (exact aptamer bonus included!).
    // Returns false early if any rival proves (E_target - E_R) > cutoff_gp!
    inline bool screen(const std::string& seq, double cutoff_gp, double& out_gp, double& out_et) {
        for (const auto& bp : target_pairs) {
            if (!is_canonical(seq[bp.first], seq[bp.second])) { out_gp = 1e9; out_et = 1e9; return false; }
        }
        double et = 0.0;
        if (is_ef) {
            et = -hub.ef.target_score_ws(seq, g.pt0, ef_x, ef_tid);
        } else {
            Vienna1Engine::encode_seq(seq, S, S1);
            et = energy_cc(seq, target_pt1.data()) * 0.01;
            if (target_has_apt) et -= apt_bonus;
        }
        out_et = et;
        double worst_gp = -1e9;
        const double tol = is_ef ? 1e-4 : 1e-5;
        for (auto it = rivals.rbegin(); it != rivals.rend(); ++it) {
            bool can = true;
            for (const auto& bp : it->pairs) {
                if (!is_canonical(seq[bp.first], seq[bp.second])) { can = false; break; }
            }
            if (!can) continue;
            double er = 0.0;
            if (is_ef) {
                er = -hub.ef.target_score_ws(seq, it->pt0, ef_x, ef_tid);
            } else {
                er = energy_cc(seq, const_cast<short*>(it->pt1.data())) * 0.01;
                if (it->has_apt) er -= apt_bonus;
            }
            double gp = et - er;
            if (gp > worst_gp) {
                worst_gp = gp;
                if (worst_gp > cutoff_gp + tol) {
                    out_gp = worst_gp;
                    return false;
                }
            }
        }
        out_gp = worst_gp;
        return true;
    }

    inline bool fold_eval(const std::string& seq, PolisherState& st, const char* tag = "") {
        st = PolisherState{};
        st.seq = seq;
        st.stage = tag;
        double ep = 0.0;
        bool ok = false;
        if (is_ef) {
            double best_sc = hub.ef.viterbi_fold(seq, st.pred_pt, vws);
            st.pred = brackets_from_pt(st.pred_pt);
            ep = -best_sc;
            ok = true;
        } else if (is_apt) {
            const auto& lp = pz.states[0].loop;
            ok = is_v1 ? hub.v1.fold_site(seq, lp.i, lp.p, lp.j, lp.q, pz.states[0].bonus_pos, st.pred, ep)
                       : hub.v2.fold_site(seq, lp.i, lp.p, lp.j, lp.q, pz.states[0].bonus_pos, st.pred, ep);
        } else {
            ok = is_v1 ? hub.v1.fold(seq, st.pred, ep) : hub.v2.fold(seq, st.pred, ep);
            if (ok && is_old_apt) {
                st.pred = is_v1 ? hub.v1.old_site_fold(seq, pz.states[0], st.pred)
                                : hub.v2.old_site_fold(seq, pz.states[0], st.pred);
                ep = hub.state_energy(pz, seq, 0, st.pred);
            }
        }
        if (evals_ptr) ++(*evals_ptr);
        if (!ok || static_cast<int>(st.pred.size()) != pz.n) return false;
        if (!is_ef) {
            try { st.pred_pt = pair_table(st.pred); } catch (...) { return false; }
        }
        add_rival(st.pred, st.pred_pt);
        st.bp = bp_distance(g.pt0, st.pred_pt);
        st.tviol = eq.total_viol(pz, g, seq);
        st.et = target_energy(seq);
        if (is_ef) {
            st.gap = (st.et < 1e8) ? std::round(std::max(0.0, st.et - ep) * 10000.0) / 10000.0 : 1e9;
        } else {
            st.gap = (st.et < 1e8) ? std::round(std::max(0.0, st.et - ep) * 100.0) / 100.0 : 1e9;
        }
        if (st.bp == 0 && st.tviol == 0) {
            auto fails = check_failures(pz, seq, {st.pred});
            if (fails.empty()) {
                if (is_ef) {
                    // 1) Exact float64 Viterbi pre-check (avoids subprocess overhead on float32 ties)
                    std::vector<int> ppt64;
                    double sc64 = hub.ef.viterbi_fold_exact(seq, ppt64, vws64);
                    int d64 = bp_distance(g.pt0, ppt64);
                    if (d64 > 0) {
                        st.pred_pt = std::move(ppt64);
                        st.pred = brackets_from_pt(st.pred_pt);
                        add_rival(st.pred, st.pred_pt);
                        st.bp = d64;
                        st.gap = (st.et < 1e8) ? std::round(std::max(0.0, st.et + sc64) * 10000.0) / 10000.0 : 1e9;
                        st.reasons.push_back("SHAPE,0: pred != target");
                        return true;
                    }
                    // 2) Mandatory external contrafold certification (FP == 0!)
                    EvalResult exact = hub.evaluate(pz, seq, /*use_external_cf=*/true, &vws);
                    if (exact.solved) {
                        st.solved = true;
                        st.bp = 0;
                        st.gap = 0.0;
                        return true;
                    }
                    st.bp = exact.bp;
                    st.gap = exact.gap;
                    st.reasons = exact.reasons;
                    if (!exact.preds.empty()) {
                        st.pred = exact.preds[0];
                        try {
                            st.pred_pt = pair_table(st.pred);
                            add_rival(st.pred, st.pred_pt);
                        } catch (...) {}
                    }
                    return true;
                }
                st.solved = true;
                return true;
            }
            st.reasons = std::move(fails);
        } else {
            if (st.bp > 0) st.reasons.push_back("SHAPE,0: pred != target");
            if (st.tviol > 0) {
                auto fails = check_failures(pz, seq, {st.pred});
                for (auto& f : fails) if (f.rfind("SHAPE", 0) != 0) st.reasons.push_back(std::move(f));
            }
        }
        return true;
    }

    inline bool remember_folded(const std::string& s) {
        if (folded_seen.size() > 16384) folded_seen.clear();
        return folded_seen.insert(s).second;
    }

    inline bool better(const PolisherState& a, const PolisherState& b) const {
        if (a.solved != b.solved) return a.solved;
        if (a.solved) return false;
        if (a.tviol != b.tviol) return a.tviol < b.tviol;
        if (a.bp != b.bp) return a.bp < b.bp;
        if (std::fabs(a.gap - b.gap) > 1e-6) return a.gap < b.gap;
        return a.et < b.et - 1e-6;
    }
};

// Repair an arbitrary candidate sequence (e.g. from --init-seq, inv_rna, or autokit_switch)
// so that locks, canonical target pairs, GC/GU/AU pair budgets, and CONSECUTIVE_* caps are strictly satisfied
// while preserving the fold topology / minimizing target energy delta (and rival gap when rivals exist).
inline std::string repair_seed_to_feasible(const std::string& raw_seq, SingleVContext& ctx,
                                           int strategy, std::mt19937_64& rng, bool use_fold_feedback) {
    const Puzzle& pz = ctx.pz;
    const TargetGraph& g = ctx.g;
    const ExactQuota& eq = ctx.eq;
    int n = pz.n;

    std::string seq = raw_seq;
    if (static_cast<int>(seq.size()) != n) seq.assign(n, 'A');
    for (int i = 0; i < n; ++i) {
        char c = static_cast<char>(std::toupper(static_cast<unsigned char>(seq[i])));
        if (c == 'T') c = 'U';
        if (base_code(c) < 0) c = 'A';
        seq[i] = pz.locked[i] ? pz.begin_seq[i] : c;
    }

    // Step 1: Repair any non-canonical target pairs respecting locks and pair-kind bounds
    int cnt[3] = {0, 0, 0};
    count_pairs(seq, g.pt0, cnt[0], cnt[1], cnt[2]);
    for (const auto& pr : g.pairs_0) {
        int i = pr.first, j = pr.second;
        if (is_canonical(seq[i], seq[j])) continue;
        if (pz.locked[i] && pz.locked[j]) continue;
        int nks[3]; int nn = eq.pair_kind_choices(pz, g, i, nks);
        if (nn == 0) continue;
        double best_sc = 1e18;
        char ba = seq[i], bb = seq[j];
        int bk = -1;
        for (int idx = 0; idx < nn; ++idx) {
            int nk = nks[idx];
            int viol_bonus = (cnt[nk] < eq.qb.lo[nk]) ? -1000 : ((cnt[nk] >= eq.qb.hi[nk]) ? 1000 : 0);
            int max_o = eq.is_half_locked(pz, i, j) ? 1 : 2;
            for (int o = 0; o < max_o; ++o) {
                char na, nb;
                if (!eq.assign_pair_chars(pz, i, j, nk, o, na, nb)) continue;
                double sc = viol_bonus + (nk == 0 ? -2.0 : (nk == 1 ? 0.0 : 0.8));
                if (sc < best_sc) { best_sc = sc; ba = na; bb = nb; bk = nk; }
            }
        }
        seq[i] = ba; seq[j] = bb;
        if (bk >= 0) ++cnt[bk];
    }

    // Optionally capture the initial seed's MFE rival so energy-aware repairs preserve stability!
    if (use_fold_feedback && ctx.rivals.empty() && n <= (ctx.is_ef ? 420 : 600)) {
        PolisherState init_ps;
        ctx.fold_eval(seq, init_ps, "init_seed");
    }

    // Collect modifiable pairs (free + half-locked)
    std::vector<int> mod_pl;
    mod_pl.reserve(eq.free_pl.size() + eq.half_pl.size());
    for (int i : eq.free_pl) mod_pl.push_back(i);
    for (int i : eq.half_pl) mod_pl.push_back(i);

    // Step 2: Staged, energy-aware pair-count repair (GC max/min, GU min/max, AU min/max).
    // Lifted fold-feedback to n <= 450, viol <= 25; when viol is huge (e.g. bp=0, GU: 0 < 72),
    // repairs in staged chunks refreshing real fold() rivals after each stage so newly emerging
    // competing helices steer subsequent GU/AU placement, while respecting CONSECUTIVE_*!
    bool can_fast_e = all_target_pairs_canonical(seq, g.pairs_0);
    int init_cnt[3] = {0, 0, 0};
    count_pairs(seq, g.pt0, init_cnt[0], init_cnt[1], init_cnt[2]);
    int init_viol = eq.pair_viol_cnt(init_cnt);
    int stage_rem = (init_viol > 6) ? std::max(3, std::min(8, init_viol / 3)) : 999999;
    ConsecTracker rct;
    rct.init(seq, pz.con.max_consec);
    int max_iters = static_cast<int>(g.pairs_0.size()) * 2 + 24;
    for (int iter = 0; iter < max_iters; ++iter) {
        count_pairs(seq, g.pt0, cnt[0], cnt[1], cnt[2]);
        int viol = eq.pair_viol_cnt(cnt);
        if (viol == 0) break;

        double cur_et = can_fast_e ? ctx.target_energy(seq) : 0.0;
        double cur_gp = 0.0;
        if (can_fast_e && !ctx.rivals.empty()) ctx.screen(seq, 1e9, cur_gp, cur_et);

        struct MoveCand {
            int dviol;       // negative is better (-2 or -1)
            double score;    // lower is better
            int i;
            char a, b;
        };
        std::vector<MoveCand> cands;
        cands.reserve(mod_pl.size() * 4);

        for (int i : mod_pl) {
            int j = g.pt0[i];
            int old_k = pair_kind(seq[i], seq[j]);
            if (old_k < 0) continue;
            bool old_excess = (cnt[old_k] > eq.qb.hi[old_k]);
            int nks[3]; int nn = eq.pair_kind_choices(pz, g, i, nks);
            for (int idx = 0; idx < nn; ++idx) {
                int nk = nks[idx];
                if (nk == old_k) continue;
                int tcnt[3] = {cnt[0], cnt[1], cnt[2]};
                --tcnt[old_k]; ++tcnt[nk];
                int nv = eq.pair_viol_cnt(tcnt);
                int dv = nv - viol;
                if (dv >= 0) continue; // strictly reduce violation
                int max_o = eq.is_half_locked(pz, i, j) ? 1 : 2;
                char oa = seq[i], ob = seq[j];
                std::string bak_s;
                if (rct.active) bak_s = seq;
                int ps[2] = {i, j};
                for (int o = 0; o < max_o; ++o) {
                    char na, nb;
                    if (!eq.assign_pair_chars(pz, i, j, nk, o, na, nb)) continue;
                    seq[i] = na; seq[j] = nb;
                    int dcv = rct.active ? rct.delta_positions(bak_s, seq, ps, 2) : 0;
                    double sc = 0.0;
                    if (can_fast_e) {
                        double nt = ctx.target_energy(seq);
                        double det = nt - cur_et;
                        double dgp = 0.0;
                        if (!ctx.rivals.empty() && strategy != 1) {
                            double ngp = 0.0, dummy = 0.0;
                            ctx.screen(seq, 1e9, ngp, dummy);
                            if (ngp > -1e8 && cur_gp > -1e8) dgp = ngp - cur_gp;
                        }
                        if (strategy == 0) {
                            sc = det + 0.55 * dgp + (old_excess ? 0.0 : 0.15);
                        } else if (strategy == 1) {
                            // Prefer GC->AU on closing/exposed pairs and GU strictly deep inside long interior stems
                            double gu_pen = (nk == 2) ? (1.8 * ctx.need_w[i] - 0.8 * ctx.donor_w[i]) : (1.2 * ctx.need_w[i] - 0.4 * ctx.donor_w[i]);
                            sc = det + gu_pen;
                        } else {
                            sc = det + 0.65 * dgp + std::uniform_real_distribution<double>(0.0, 0.8)(rng);
                        }
                    } else {
                        sc = ctx.need_w[i] - 0.4 * ctx.donor_w[i] + (old_excess ? 0.0 : 0.2);
                    }
                    // Penalize creating new CONSECUTIVE_* violations during staged repair
                    if (dcv > 0) sc += 3.5 * dcv;
                    cands.push_back({dv, sc, i, na, nb});
                }
                seq[i] = oa; seq[j] = ob;
            }
        }
        if (cands.empty()) break;
        std::sort(cands.begin(), cands.end(), [](const MoveCand& x, const MoveCand& y) {
            if (x.dviol != y.dviol) return x.dviol < y.dviol;
            return x.score < y.score;
        });

        // Fold-feedback probe lifted to n <= 450, viol <= 25 (top 6 candidates when viol<=8, top 3 when viol<=25)
        bool picked = false;
        if (use_fold_feedback && n <= (ctx.is_ef ? 360 : 450) && viol <= (ctx.is_ef ? 6 : 25) && cands.size() > 1) {
            int k_try = (ctx.is_ef || viol <= 8) ? 6 : 3;
            k_try = std::min<int>(k_try, static_cast<int>(cands.size()));
            int best_bp = 999999;
            double best_gap = 1e9;
            int best_ci = 0;
            int top_dv = cands[0].dviol;
            for (int ci = 0; ci < k_try && cands[ci].dviol == top_dv; ++ci) {
                int i = cands[ci].i, j = g.pt0[i];
                char oa = seq[i], ob = seq[j];
                seq[i] = cands[ci].a; seq[j] = cands[ci].b;
                PolisherState ps;
                if (ctx.fold_eval(seq, ps, "repair_probe")) {
                    if (ps.bp < best_bp || (ps.bp == best_bp && ps.gap < best_gap - 1e-5)) {
                        best_bp = ps.bp; best_gap = ps.gap; best_ci = ci;
                    }
                }
                seq[i] = oa; seq[j] = ob;
            }
            const auto& mc = cands[best_ci];
            std::string bak_s;
            if (rct.active) bak_s = seq;
            seq[mc.i] = mc.a; seq[g.pt0[mc.i]] = mc.b;
            if (rct.active) {
                int p2[2] = {mc.i, g.pt0[mc.i]};
                rct.viol += rct.delta_positions(bak_s, seq, p2, 2);
            }
            picked = true;
        }
        if (!picked) {
            const auto& mc = cands[0];
            std::string bak_s;
            if (rct.active) bak_s = seq;
            seq[mc.i] = mc.a; seq[g.pt0[mc.i]] = mc.b;
            if (rct.active) {
                int p2[2] = {mc.i, g.pt0[mc.i]};
                rct.viol += rct.delta_positions(bak_s, seq, p2, 2);
            }
        }
        // Staged fold refresh for huge shortfalls (e.g. GU: 0 < 72, GC: 263 > 1)
        if (--stage_rem <= 0) {
            if (use_fold_feedback && n <= 450) {
                PolisherState st_ps;
                ctx.fold_eval(seq, st_ps, "repair_stage");
            }
            int rem_v = viol + cands[0].dviol;
            stage_rem = (rem_v > 6) ? std::max(3, std::min(8, rem_v / 3)) : 999999;
        }
    }

    // Step 3: Repair any CONSECUTIVE_* violations without breaking pair counts or locks (O(1) local checks!)
    // Considers unpaired edits, pair orientation flips, AND quota-preserving pair<->donor swaps jointly
    // (critical for breaking tandem GGGGGGs with AU/UA spacers instead of creating destabilizing GU/UG seams!),
    // with fold-feedback on top candidates when n <= 450.
    if (eq.qb.has_consec) {
        rct.init(seq, pz.con.max_consec);
        for (int iter = 0; iter < n * 2 && rct.viol > 0; ++iter) {
            int cv = rct.viol;
            int run_c = -1, run_len = 0;
            int bad_pos = -1;
            for (int i = 0; i < n; ++i) {
                int c = base_code(seq[i]);
                if (c == run_c) ++run_len;
                else { run_c = c; run_len = 1; }
                if (c >= 0 && pz.con.max_consec[c] > 0 && run_len >= pz.con.max_consec[c]) {
                    bad_pos = i;
                    break;
                }
            }
            if (bad_pos < 0) break;
            // Extend to the full maximal run so we can break dead-center (e.g. pos 2 or 3 of GGGGGG!)
            int run_end = bad_pos;
            while (run_end + 1 < n && seq[run_end + 1] == seq[bad_pos]) ++run_end;
            int run_start = bad_pos;
            while (run_start > 0 && seq[run_start - 1] == seq[bad_pos]) --run_start;

            struct CCand { int ncv; double sc; std::string s; };
            std::vector<CCand> ccands;
            ccands.reserve(64);
            std::unordered_set<std::string> seen_c;
            auto push_cc = [&](int ncv, double et, const std::string& cand) {
                if (ncv >= cv) return;
                if (!seen_c.insert(cand).second) return;
                double sc = et;
                if (!ctx.rivals.empty() && strategy != 1) {
                    double ngp = 0.0, dummy = 0.0;
                    ctx.screen(cand, 1e9, ngp, dummy);
                    if (ngp > -1e8) sc += 0.65 * ngp;
                }
                if (strategy == 2) sc += std::uniform_real_distribution<double>(0.0, 0.4)(rng);
                ccands.push_back({ncv, sc, cand});
            };

            std::string bak_s = seq;
            for (int p = run_start; p <= run_end; ++p) {
                if (pz.locked[p]) continue;
                if (g.pt0[p] < 0) {
                    char old = seq[p];
                    for (char nb : {'A', 'C', 'G', 'U'}) {
                        if (nb == old) continue;
                        int ncv = cv + rct.delta_after_1(seq, p, nb);
                        if (ncv >= cv) continue;
                        seq[p] = nb;
                        push_cc(ncv, ctx.target_energy(seq), seq);
                        seq[p] = old;
                    }
                } else {
                    int i1 = std::min(p, g.pt0[p]), j1 = std::max(p, g.pt0[p]);
                    if (pz.locked[i1] || pz.locked[j1]) continue;
                    // Orientation flip (can create GU/UG seam, scored by target energy!)
                    if (seq[i1] != seq[j1]) {
                        std::swap(seq[i1], seq[j1]);
                        int p2[2] = {i1, j1};
                        int ncv = cv + rct.delta_positions(bak_s, seq, p2, 2);
                        if (ncv < cv) push_cc(ncv, ctx.target_energy(seq), seq);
                        std::swap(seq[i1], seq[j1]);
                    }
                    // Quota-preserving pair<->donor swaps (e.g. insert AU/UA spacer into GGGGGG without GU/UG seams!)
                    int k1 = pair_kind(seq[i1], seq[j1]);
                    char a1 = seq[i1], b1 = seq[j1];
                    int donor_checked = 0;
                    int donor_lim = (eq.free_pl.size() <= 220) ? 220 : 120;
                    for (int i2 : eq.free_pl) {
                        if (i2 == i1 || donor_checked >= donor_lim) continue;
                        int j2 = g.pt0[i2];
                        if (pair_kind(seq[i2], seq[j2]) == k1) continue;
                        ++donor_checked;
                        char a2 = seq[i2], b2 = seq[j2];
                        int p4[4] = {i1, j1, i2, j2};
                        for (int fl = 0; fl < 4; ++fl) {
                            seq[i1] = (fl & 1) ? b2 : a2; seq[j1] = (fl & 1) ? a2 : b2;
                            seq[i2] = (fl & 2) ? b1 : a1; seq[j2] = (fl & 2) ? a1 : b1;
                            int ncv = cv + rct.delta_positions(bak_s, seq, p4, 4);
                            if (ncv < cv) push_cc(ncv, ctx.target_energy(seq), seq);
                        }
                        seq[i1] = a1; seq[j1] = b1; seq[i2] = a2; seq[j2] = b2;
                    }
                }
            }
            if (ccands.empty()) break;
            std::sort(ccands.begin(), ccands.end(), [](const CCand& x, const CCand& y) {
                if (x.ncv != y.ncv) return x.ncv < y.ncv;
                return x.sc < y.sc;
            });
            // Prefer exact energy-preserving break: probe top 6 distinct candidates with real fold() when feasible!
            int pick_idx = 0;
            if (use_fold_feedback && n <= 450 && ccands.size() > 1) {
                int k_try = std::min<int>(6, static_cast<int>(ccands.size()));
                int best_bp = 999999;
                double best_gap = 1e9;
                int best_ncv = 999999;
                for (int ci = 0; ci < k_try; ++ci) {
                    PolisherState ps;
                    if (!ctx.fold_eval(ccands[ci].s, ps, "consec_probe")) continue;
                    if (ps.solved) {
                        seq = ccands[ci].s;
                        return seq;
                    }
                    if (ps.bp < best_bp || (ps.bp == best_bp && ps.gap < best_gap - 1e-5) ||
                        (ps.bp == best_bp && std::fabs(ps.gap - best_gap) <= 1e-5 && ccands[ci].ncv < best_ncv)) {
                        best_bp = ps.bp; best_gap = ps.gap; best_ncv = ccands[ci].ncv; pick_idx = ci;
                    }
                }
            }
            seq = std::move(ccands[pick_idx].s);
            rct.viol = ccands[pick_idx].ncv;
        }
    }
    return seq;
}

inline bool polish_near_miss_u1(SingleVContext& ctx, PolisherState& cur, PolisherState& best_out,
                                double deadline, int max_rounds, bool allow_plateau_escape);

// Beam search repair for bp <= 1 seeds with small quota violations (e.g. bp=0, GC 1..5 over quota,
// or GU/AU 1..5 short). At each violation-reducing step, explores diverse stems, runs real fold(),
// and triggers a short polish whenever a conversion lands at bp=1..3 (or repairs tviol==1 with a
// simultaneous neighbor flip / dangle tweak!).
inline bool repair_bp0_quota_u1(const std::string& raw_seq, SingleVContext& ctx,
                                PolisherState& best_out, double deadline,
                                std::vector<PolisherState>* out_pool = nullptr) {
    const Puzzle& pz = ctx.pz;
    const TargetGraph& g = ctx.g;
    const ExactQuota& eq = ctx.eq;
    const int n = pz.n;
    if (ctx.is_ef || pz.states.size() != 1 || pz.states[0].has_pk || n > 450) return false;

    const auto& tpt = g.pt0;

    PolisherState start;
    if (!ctx.fold_eval(raw_seq, start, "u1_bp0_start")) return false;
    if (start.solved) { best_out = start; return true; }
    if (ctx.better(start, best_out)) best_out = start;
    if (start.tviol == 0 || start.tviol > 10 || start.bp > 2) return false;

    // Assign a stem id to each pair so beam diversification doesn't spend all probes on one stem
    std::vector<int> stem_id(n, -1);
    int n_stems = 0;
    for (const auto& pr : g.pairs_0) {
        int i = pr.first, j = pr.second;
        if (stem_id[i] >= 0) continue;
        int sid = n_stems++;
        int a = i, b = j;
        while (a >= 0 && b < n && tpt[a] == b && stem_id[a] < 0) {
            stem_id[a] = sid; stem_id[b] = sid;
            ++a; --b;
        }
    }

    auto state_less = [](const PolisherState& a, const PolisherState& b) {
        if (a.solved != b.solved) return a.solved;
        if ((a.tviol == 0) != (b.tviol == 0)) return a.tviol == 0;
        if (a.tviol != b.tviol) return a.tviol < b.tviol;
        if (a.bp != b.bp) return a.bp < b.bp;
        if (std::fabs(a.gap - b.gap) > 1e-5) return a.gap < b.gap;
        return a.et < b.et;
    };

    std::vector<int> mod_pl;
    mod_pl.reserve(eq.free_pl.size() + eq.half_pl.size());
    for (int i : eq.free_pl) mod_pl.push_back(i);
    for (int i : eq.half_pl) mod_pl.push_back(i);

    std::vector<PolisherState> beam = {start};
    std::unordered_set<std::string> visited;
    visited.insert(start.seq);
    const size_t BEAM_W = (n <= 260) ? 8 : 6;
    const int max_steps = start.tviol + 1;

    for (int step = 0; step < max_steps && !beam.empty() && now_sec_u1() < deadline && !ctx.stop_flag.load(); ++step) {
        std::vector<PolisherState> next_beam;
        std::vector<PolisherState> feas_hits;
        for (size_t bi = 0; bi < beam.size() && now_sec_u1() < deadline && !ctx.stop_flag.load(); ++bi) {
            const PolisherState& st = beam[bi];
            int cnt[3] = {0, 0, 0};
            count_pairs(st.seq, tpt, cnt[0], cnt[1], cnt[2]);
            int pviol = eq.pair_viol_cnt(cnt);
            if (pviol == 0) {
                // Only consec violations left — reuse repair_seed_to_feasible Step 3
                std::mt19937_64 rr(static_cast<uint64_t>(step * 997 + bi * 31 + 17));
                std::string rep = repair_seed_to_feasible(st.seq, ctx, 0, rr, true);
                if (rep != st.seq && visited.insert(rep).second) {
                    PolisherState ps;
                    if (ctx.fold_eval(rep, ps, "u1_bp0_consec")) {
                        if (ps.solved) { best_out = ps; return true; }
                        if (ctx.better(ps, best_out)) best_out = ps;
                        if (ps.tviol == 0) feas_hits.push_back(ps);
                        if (out_pool && out_pool->size() < 16) out_pool->push_back(ps);
                    }
                }
                continue;
            }

            double cur_et = ctx.target_energy(st.seq);
            double cur_gp = 0.0;
            if (!ctx.rivals.empty()) ctx.screen(st.seq, 1e9, cur_gp, cur_et);
            ConsecTracker ct;
            ct.init(st.seq, pz.con.max_consec);

            struct QMove { int dv; double sc; int i; char a, b; int sid; int dcv; };
            std::vector<QMove> moves;
            moves.reserve(mod_pl.size() * 4);
            std::string bak = ct.active ? st.seq : std::string();
            std::string tmp = st.seq;
            for (int i : mod_pl) {
                int j = tpt[i];
                int ok = pair_kind(st.seq[i], st.seq[j]);
                if (ok < 0) continue;
                int nks[3]; int nn = eq.pair_kind_choices(pz, g, i, nks);
                bool half = eq.is_half_locked(pz, i, j);
                for (int idx = 0; idx < nn; ++idx) {
                    int nk = nks[idx];
                    if (nk == ok) continue;
                    int tc[3] = {cnt[0], cnt[1], cnt[2]};
                    --tc[ok]; ++tc[nk];
                    int dv = eq.pair_viol_cnt(tc) - pviol;
                    if (dv >= 0) continue;
                    int max_o = half ? 1 : 2;
                    for (int o = 0; o < max_o; ++o) {
                        char na, nb;
                        if (!eq.assign_pair_chars(pz, i, j, nk, o, na, nb)) continue;
                        tmp[i] = na; tmp[j] = nb;
                        int p2[2] = {i, j};
                        int dcv = ct.active ? ct.delta_positions(bak, tmp, p2, 2) : 0;
                        double nt = ctx.target_energy(tmp);
                        double det = nt - cur_et;
                        double dgp = 0.0;
                        if (!ctx.rivals.empty()) {
                            double ngp = 0.0, dummy = 0.0;
                            ctx.screen(tmp, 1e9, ngp, dummy);
                            if (ngp > -1e8 && cur_gp > -1e8) dgp = ngp - cur_gp;
                        }
                        double sc = det + 0.65 * dgp + 3.0 * dcv;
                        moves.push_back({dv, sc, i, na, nb, stem_id[i], dcv});
                    }
                    tmp[i] = st.seq[i]; tmp[j] = st.seq[j];
                }
            }
            if (moves.empty()) continue;
            std::sort(moves.begin(), moves.end(), [](const QMove& x, const QMove& y) {
                if (x.dv != y.dv) return x.dv < y.dv;
                return x.sc < y.sc;
            });

            // Pick diverse candidates across stems (on pviol<=2 from root, probe ALL top 48 moves so single-GC fixes never miss!)
            std::vector<QMove> picked;
            std::map<int, int> per_stem;
            int lim = (bi == 0) ? ((pviol <= 2) ? 48 : (n <= 260 ? 28 : 20)) : (n <= 260 ? 12 : 8);
            for (const auto& mv : moves) {
                if (static_cast<int>(picked.size()) >= lim) break;
                if (pviol > 2 && per_stem[mv.sid] >= 2 && picked.size() >= 6) continue;
                ++per_stem[mv.sid];
                picked.push_back(mv);
            }

            for (const auto& mv : picked) {
                if (now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
                std::string cand = st.seq;
                int j = tpt[mv.i];
                cand[mv.i] = mv.a; cand[j] = mv.b;
                if (!visited.insert(cand).second) continue;
                PolisherState ps;
                if (!ctx.fold_eval(cand, ps, "u1_bp0_step")) continue;
                if (ps.solved) { best_out = ps; return true; }
                if (ctx.better(ps, best_out)) best_out = ps;
                if (out_pool && ps.bp <= 3 && out_pool->size() < 16) out_pool->push_back(ps);

                if (ps.tviol == 0) {
                    feas_hits.push_back(ps);
                    // Immediate mini-polish on newly feasible bp=1..5 conversions!
                    if (ps.bp >= 1 && ps.bp <= 5) {
                        PolisherState work = ps;
                        double p_dl = std::min(deadline, now_sec_u1() + (n <= 260 ? 2.0 : 3.0));
                        if (polish_near_miss_u1(ctx, work, best_out, p_dl, 6, true)) return true;
                        if (ctx.better(work, best_out)) best_out = work;
                        if (out_pool && work.bp <= 5 && out_pool->size() < 16) out_pool->push_back(work);
                    }
                    continue;
                }
                // Try instant 1-pair neighbor stabilization when conversion pops 1-2 pairs
                if (ps.bp >= 1 && ps.bp <= 2 && ps.tviol <= 3 && now_sec_u1() < deadline) {
                    int nbs[2][2] = {{mv.i - 1, j + 1}, {mv.i + 1, j - 1}};
                    for (int ni = 0; ni < 2; ++ni) {
                        int a = nbs[ni][0], b = nbs[ni][1];
                        if (a < 0 || b >= n || tpt[a] != b || pz.locked[a] || pz.locked[b]) continue;
                        if (ps.seq[a] == ps.seq[b]) continue;
                        std::string fc = ps.seq; std::swap(fc[a], fc[b]);
                        if (!visited.insert(fc).second) continue;
                        PolisherState fps;
                        if (ctx.fold_eval(fc, fps, "u1_bp0_stab")) {
                            if (fps.solved) { best_out = fps; return true; }
                            if (ctx.better(fps, best_out)) best_out = fps;
                            if (fps.bp <= 1 && fps.tviol < st.tviol) next_beam.push_back(fps);
                            if (fps.tviol == 0) feas_hits.push_back(fps);
                        }
                    }
                    // Also check flipping the newly converted pair itself if orientation didn't get picked
                    if (!pz.locked[mv.i] && !pz.locked[j] && ps.seq[mv.i] != ps.seq[j]) {
                        std::string fc = ps.seq; std::swap(fc[mv.i], fc[j]);
                        if (visited.insert(fc).second) {
                            PolisherState fps;
                            if (ctx.fold_eval(fc, fps, "u1_bp0_flip")) {
                                if (fps.solved) { best_out = fps; return true; }
                                if (ctx.better(fps, best_out)) best_out = fps;
                                if (fps.bp <= 1 && fps.tviol < st.tviol) next_beam.push_back(fps);
                                if (fps.tviol == 0) feas_hits.push_back(fps);
                            }
                        }
                    }
                }
                if (ps.bp <= (step + 1 <= 2 ? 2 : 3)) {
                    next_beam.push_back(std::move(ps));
                }
            }
        }

        // Also run a quick polish on the best feasible hit found in this step
        if (!feas_hits.empty()) {
            std::sort(feas_hits.begin(), feas_hits.end(), state_less);
            for (size_t hi = 0; hi < std::min<size_t>(3, feas_hits.size()) && now_sec_u1() < deadline; ++hi) {
                PolisherState work = feas_hits[hi];
                if (out_pool && out_pool->size() < 16) out_pool->push_back(work);
                double p_dl = std::min(deadline, now_sec_u1() + (n <= 260 ? 2.5 : 3.5));
                if (polish_near_miss_u1(ctx, work, best_out, p_dl, 10, true)) return true;
                if (ctx.better(work, best_out)) best_out = work;
            }
        }

        std::sort(next_beam.begin(), next_beam.end(), state_less);
        beam.clear();
        std::unordered_set<std::string> ded;
        for (auto& s : next_beam) {
            if (ded.insert(s.seq).second) beam.push_back(std::move(s));
            if (beam.size() >= BEAM_W) break;
        }
    }
    return best_out.solved;
}

// Enforce EternaFold Triloop GC-closing theorem:
// hairpin_length[3] = -3.023 => every free triloop should be closed by GC/CG + GA
// (CG+GA on UA parent, GC+GA on AU/CG/GC parent) whenever the GC budget permits.
inline std::string enforce_triloop_gc_u1(SingleVContext& ctx, const std::string& raw_seq, int* n_swapped_out = nullptr) {
    if (n_swapped_out) *n_swapped_out = 0;
    if (!ctx.is_ef || ctx.triloop_locked.empty()) return raw_seq;
    const Puzzle& pz = ctx.pz;
    const TargetGraph& g = ctx.g;
    const ExactQuota& eq = ctx.eq;
    std::string out = raw_seq;
    int cnt[3] = {0, 0, 0};
    count_pairs(out, g.pt0, cnt[0], cnt[1], cnt[2]);
    int n_sw = 0;

    // Count GC per stem and sort non-triloop GC donors (prefer 2-GC stems, non-exposed, deep interior)
    std::vector<int> stem_gc(g.stems.size(), 0);
    for (const auto& pr : g.pairs_0) {
        if (pair_kind(out[pr.first], out[pr.second]) == 0) {
            int sid = g.pair_to_stem[pr.first];
            if (sid >= 0) ++stem_gc[sid];
        }
    }
    std::vector<int> donors;
    for (int i : eq.free_pl) {
        if (ctx.is_triloop_locked_pair(i)) continue;
        int j = g.pt0[i];
        if (pair_kind(out[i], out[j]) != 0) continue;
        donors.push_back(i);
    }
    auto donor_score = [&](int i) -> double {
        int sid = g.pair_to_stem[i];
        double sc = 0.0;
        if (sid >= 0 && stem_gc[sid] >= 2) sc += 20.0;
        if (sid >= 0 && !g.stems[sid].is_root) sc += 5.0;
        if (sid >= 0) sc += 0.5 * std::min<int>(static_cast<int>(g.stems[sid].pairs.size()), 12);
        sc += ctx.donor_w[i] - 1.5 * ctx.need_w[i];
        return sc;
    };
    std::sort(donors.begin(), donors.end(), [&](int a, int b) { return donor_score(a) > donor_score(b); });

    size_t d_idx = 0;
    for (int i : ctx.triloop_locked) {
        int j = g.pt0[i];
        int ck = pair_kind(out[i], out[j]);
        bool par_ua = (i > 0 && j + 1 < pz.n && g.pt0[i - 1] == j + 1 && out[i - 1] == 'U' && out[j + 1] == 'A');
        char wi = par_ua ? 'C' : 'G', wj = par_ua ? 'G' : 'C';
        char na, nb;
        if (!pz.locked[i] && !pz.locked[j]) { na = wi; nb = wj; }
        else if (!eq.assign_pair_chars(pz, i, j, 0, 0, na, nb)) continue;

        if (ck != 0) {
            if (cnt[0] < eq.qb.hi[0] && (ck < 0 || cnt[ck] > eq.qb.lo[ck])) {
                out[i] = na; out[j] = nb;
                if (ck >= 0) --cnt[ck];
                ++cnt[0];
                ++n_sw;
            } else if ((ck == 1 || ck == 2) && d_idx < donors.size()) {
                int di = donors[d_idx++], dj = g.pt0[di];
                std::string best_d = out;
                double best_et = 1e18;
                char da_b = (ck == 1 ? 'A' : 'G'), db_b = (ck == 1 ? 'U' : 'U');
                for (int o = 0; o < 2; ++o) {
                    char da = (ck == 1) ? (o ? 'U' : 'A') : (o ? 'U' : 'G');
                    char db = (ck == 1) ? (o ? 'A' : 'U') : (o ? 'G' : 'U');
                    std::string tmp = out;
                    tmp[i] = na; tmp[j] = nb; tmp[di] = da; tmp[dj] = db;
                    if (eq.qb.has_consec && !check_consec_ok(tmp, pz.con.max_consec)) continue;
                    double et = ctx.target_energy(tmp);
                    if (et < best_et) { best_et = et; da_b = da; db_b = db; best_d = tmp; }
                }
                if (best_et < 1e8) {
                    out = std::move(best_d);
                    int dsid = g.pair_to_stem[di];
                    if (dsid >= 0) --stem_gc[dsid];
                    ++n_sw;
                }
                (void)da_b; (void)db_b;
            }
        }
        // Optimal orientation & inner mismatch GA on GC/CG triloop
        if (pair_kind(out[i], out[j]) == 0) {
            if (!pz.locked[i] && !pz.locked[j] && (out[i] != wi || out[j] != wj)) {
                char oi = out[i], oj = out[j];
                out[i] = wi; out[j] = wj;
                if (eq.qb.has_consec && !check_consec_ok(out, pz.con.max_consec)) { out[i] = oi; out[j] = oj; }
            }
            if (!pz.locked[i + 1] && out[i + 1] != 'G') {
                char ox = out[i + 1]; out[i + 1] = 'G';
                if (eq.qb.has_consec && !check_consec_ok(out, pz.con.max_consec)) out[i + 1] = ox;
            }
            if (!pz.locked[j - 1] && out[j - 1] != 'A') {
                char ox = out[j - 1]; out[j - 1] = 'A';
                if (eq.qb.has_consec && !check_consec_ok(out, pz.con.max_consec)) out[j - 1] = ox;
            }
        }
    }
    if (n_swapped_out) *n_swapped_out = n_sw;
    return out;
}

// Exact viterbi_fold-screened all-donor triloop-GC enforcer for EternaFold:
// On tight low-GC RNAs (e.g. 13467920, GU>=72, GC<=26, tri=11), heuristic donor choice can
// shift a critical stem. Screen ALL non-triloop GC donors x {AU, UA} via fast viterbi_fold,
// returning up to `keep_top` lowest-(bp, gap) complete triloop-GC candidates (or solving directly!).
inline std::vector<PolisherState> smart_enforce_triloop_gc_u1(SingleVContext& ctx, const std::string& raw_seq,
                                                              double deadline, int keep_top = 3) {
    std::vector<PolisherState> out_beam;
    if (!ctx.is_ef || ctx.triloop_locked.empty() || now_sec_u1() >= deadline) return out_beam;
    const Puzzle& pz = ctx.pz;
    const TargetGraph& g = ctx.g;
    const ExactQuota& eq = ctx.eq;

    std::vector<int> open_tls;
    for (int i : ctx.triloop_locked) {
        if (pair_kind(raw_seq[i], raw_seq[g.pt0[i]]) != 0) open_tls.push_back(i);
    }
    if (open_tls.empty() || open_tls.size() > 6) return out_beam;

    std::vector<std::string> cur_seqs = {raw_seq};
    for (int tl_i : open_tls) {
        if (now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
        int tl_j = g.pt0[tl_i];
        std::vector<PolisherState> scored;
        std::unordered_set<std::string> seen;
        for (const auto& bseq : cur_seqs) {
            int cnt[3] = {0, 0, 0};
            count_pairs(bseq, g.pt0, cnt[0], cnt[1], cnt[2]);
            int ck = pair_kind(bseq[tl_i], bseq[tl_j]);
            bool par_ua = (tl_i > 0 && tl_j + 1 < pz.n && g.pt0[tl_i - 1] == tl_j + 1 &&
                           bseq[tl_i - 1] == 'U' && bseq[tl_j + 1] == 'A');
            char wi = par_ua ? 'C' : 'G', wj = par_ua ? 'G' : 'C';
            char na = wi, nb = wj;
            if (pz.locked[tl_i] || pz.locked[tl_j]) {
                if (!eq.assign_pair_chars(pz, tl_i, tl_j, 0, 0, na, nb)) continue;
            }
            if (cnt[0] < eq.qb.hi[0] && (ck < 0 || cnt[ck] > eq.qb.lo[ck])) {
                std::string c = bseq;
                c[tl_i] = na; c[tl_j] = nb;
                if (!pz.locked[tl_i + 1]) c[tl_i + 1] = 'G';
                if (!pz.locked[tl_j - 1]) c[tl_j - 1] = 'A';
                if ((!eq.qb.has_consec || check_consec_ok(c, pz.con.max_consec)) && seen.insert(c).second) {
                    PolisherState ps;
                    if (ctx.fold_eval(c, ps, "u1_smart_tl")) {
                        scored.push_back(std::move(ps));
                        if (scored.back().solved) return {scored.back()};
                    }
                }
                continue;
            }
            if (ck != 1 && ck != 2) continue;
            std::vector<int> donors;
            for (int di : eq.free_pl) {
                if (ctx.is_triloop_locked_pair(di)) continue;
                if (pair_kind(bseq[di], bseq[g.pt0[di]]) == 0) donors.push_back(di);
            }
            if (donors.size() > 24) {
                std::sort(donors.begin(), donors.end(), [&](int a, int b) {
                    return ctx.donor_w[a] - ctx.need_w[a] > ctx.donor_w[b] - ctx.need_w[b];
                });
                donors.resize(24);
            }
            for (int di : donors) {
                if (now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
                int dj = g.pt0[di];
                for (int o = 0; o < 2; ++o) {
                    char da = (ck == 1) ? (o ? 'U' : 'A') : (o ? 'U' : 'G');
                    char db = (ck == 1) ? (o ? 'A' : 'U') : (o ? 'G' : 'U');
                    std::string c = bseq;
                    c[tl_i] = na; c[tl_j] = nb;
                    c[di] = da; c[dj] = db;
                    if (!pz.locked[tl_i + 1]) c[tl_i + 1] = 'G';
                    if (!pz.locked[tl_j - 1]) c[tl_j - 1] = 'A';
                    if (eq.qb.has_consec && !check_consec_ok(c, pz.con.max_consec)) continue;
                    if (!seen.insert(c).second) continue;
                    PolisherState ps;
                    if (ctx.fold_eval(c, ps, "u1_smart_tl")) {
                        if (ps.solved) return {ps};
                        scored.push_back(std::move(ps));
                    }
                }
            }
        }
        if (scored.empty()) break;
        std::sort(scored.begin(), scored.end(), [&](const PolisherState& a, const PolisherState& b) {
            return ctx.better(a, b);
        });
        out_beam.clear();
        cur_seqs.clear();
        for (auto& ps : scored) {
            if (static_cast<int>(out_beam.size()) >= keep_top) break;
            cur_seqs.push_back(ps.seq);
            out_beam.push_back(std::move(ps));
        }
    }
    return out_beam;
}

// Gather defect-focused neighborhood: missing pairs, extra MFE pairs, flanking stems & touching LoopMotifs
struct DefectNeighborhood {
    std::vector<int> defect_pos;
    std::vector<char> is_defect;
    std::vector<int> nb_u;         // unlocked unpaired bases (radius 2-3 + touching motif flanks/loops)
    std::vector<int> nb_pl;        // unlocked free pairs (radius 2-3 + touching motif closing/inner/child)
    std::vector<int> nb_half;      // half-locked wobble pairs (radius 2-3 + touching motif)
    std::vector<int> bad_loops;    // LoopMotif indices touching defects
    std::vector<int> all_donors[3];// all free pairs grouped by current kind in seq
};

inline DefectNeighborhood build_defect_nb(const SingleVContext& ctx, const std::string& seq,
                                          const PolisherState& cur, int radius = 3) {
    DefectNeighborhood nb;
    int n = ctx.pz.n;
    const auto& tpt = ctx.g.pt0;
    const auto& ppt = cur.pred_pt;
    nb.is_defect.assign(n, 0);

    for (int i = 0; i < n; ++i) {
        if (i >= static_cast<int>(ppt.size()) || ppt[i] != tpt[i]) {
            nb.is_defect[i] = 1;
            if (tpt[i] >= 0) nb.is_defect[tpt[i]] = 1;
            if (i < static_cast<int>(ppt.size()) && ppt[i] >= 0) nb.is_defect[ppt[i]] = 1;
        }
    }
    for (int i = 0; i < n; ++i) if (nb.is_defect[i]) nb.defect_pos.push_back(i);

    // If bp == 0 with constraint violation, seed around all constrained-pair / consec-viol positions
    if (nb.defect_pos.empty()) {
        for (int i = 0; i < n; ++i) {
            if (!ctx.pz.locked[i]) { nb.defect_pos.push_back(i); nb.is_defect[i] = 1; }
        }
    }

    std::set<int> u_set, pl_set, h_set, loop_set;
    for (int p : nb.defect_pos) {
        int lo = std::max(0, p - radius), hi = std::min(n - 1, p + radius);
        for (int q = lo; q <= hi; ++q) {
            if (tpt[q] < 0) {
                if (!ctx.pz.locked[q]) u_set.insert(q);
            } else {
                int l = std::min(q, tpt[q]), r = std::max(q, tpt[q]);
                if (!ctx.pz.locked[l] && !ctx.pz.locked[r]) pl_set.insert(l);
                else if (ctx.eq.is_half_locked(ctx.pz, l, r)) {
                    char lb = ctx.pz.locked[l] ? ctx.pz.begin_seq[l] : ctx.pz.begin_seq[r];
                    if (lb == 'G' || lb == 'U') h_set.insert(l);
                }
            }
        }
        for (int lid : ctx.pos_to_motifs[p]) loop_set.insert(lid);
    }

    nb.bad_loops.assign(loop_set.begin(), loop_set.end());
    for (int lid : nb.bad_loops) {
        const auto& lm = ctx.motifs[lid];
        auto add_pair = [&](int i) {
            if (i < 0) return;
            int j = tpt[i];
            if (j <= i) return;
            if (!ctx.pz.locked[i] && !ctx.pz.locked[j]) pl_set.insert(i);
            else if (ctx.eq.is_half_locked(ctx.pz, i, j)) {
                char lb = ctx.pz.locked[i] ? ctx.pz.begin_seq[i] : ctx.pz.begin_seq[j];
                if (lb == 'G' || lb == 'U') h_set.insert(i);
            }
        };
        add_pair(lm.i);
        add_pair(lm.p);
        for (int x : lm.flank_pos) if (!ctx.pz.locked[x] && tpt[x] < 0) u_set.insert(x);
        if (lm.hlen <= 6) {
            for (int x : lm.loop_pos) if (!ctx.pz.locked[x] && tpt[x] < 0) u_set.insert(x);
        }
        if (lm.kind == LoopMotif::MULTILOOP) {
            for (int cl : lm.child_lefts) add_pair(cl);
        }
    }

    auto min_dist = [&](int pos) -> int {
        int bd = 1000000;
        for (int p : nb.defect_pos) {
            int d = std::abs(pos - p);
            if (d < bd) bd = d;
        }
        return bd;
    };

    nb.nb_u.assign(u_set.begin(), u_set.end());
    std::sort(nb.nb_u.begin(), nb.nb_u.end(), [&](int a, int b) {
        int da = (a < static_cast<int>(ppt.size()) && ppt[a] != tpt[a]) ? 0 : 1;
        int db = (b < static_cast<int>(ppt.size()) && ppt[b] != tpt[b]) ? 0 : 1;
        if (da != db) return da < db;
        int ma = min_dist(a), mb = min_dist(b);
        if (ma != mb) return ma < mb;
        return a < b;
    });

    nb.nb_pl.assign(pl_set.begin(), pl_set.end());
    std::sort(nb.nb_pl.begin(), nb.nb_pl.end(), [&](int a, int b) {
        int ja = tpt[a], jb = tpt[b];
        int da = (a < static_cast<int>(ppt.size()) && ppt[a] != ja) ? 0 : 1;
        int db = (b < static_cast<int>(ppt.size()) && ppt[b] != jb) ? 0 : 1;
        if (da != db) return da < db;
        int ma = std::min(min_dist(a), min_dist(ja));
        int mb = std::min(min_dist(b), min_dist(jb));
        if (ma != mb) return ma < mb;
        return ctx.need_w[a] > ctx.need_w[b];
    });

    nb.nb_half.assign(h_set.begin(), h_set.end());
    std::sort(nb.nb_half.begin(), nb.nb_half.end(), [&](int a, int b) {
        int da = (a < static_cast<int>(ppt.size()) && ppt[a] != tpt[a]) ? 0 : 1;
        int db = (b < static_cast<int>(ppt.size()) && ppt[b] != tpt[b]) ? 0 : 1;
        if (da != db) return da < db;
        return ctx.need_w[a] > ctx.need_w[b];
    });

    for (int k = 0; k < 3; ++k) nb.all_donors[k].clear();
    std::vector<std::pair<double, int>> dc[3];
    for (int d : ctx.eq.free_pl) {
        int dj = tpt[d];
        int dk = pair_kind(seq[d], seq[dj]);
        if (dk < 0 || dk >= 3) continue;
        double sc = ctx.donor_w[d] / (0.6 + (nb.is_defect[d] ? 2.5 : 0.0) + (nb.is_defect[dj] ? 2.5 : 0.0));
        dc[dk].push_back({-sc, d});
    }
    for (int k = 0; k < 3; ++k) {
        std::sort(dc[k].begin(), dc[k].end());
        for (const auto& p : dc[k]) nb.all_donors[k].push_back(p.second);
    }
    return nb;
}

// Fast exact-solve-first batch evaluator:
// 1. Evaluates screen_gap across ALL cached rivals (zero fold calls!).
// 2. Separates zero-gap candidates (screen_gap <= 0.015: mathematically eligible for bp==0 solve!)
//    and folds those FIRST up to max_zero_folds.
// 3. Then folds top descent candidates (screen_gap <= cur.gap + gap_slack) up to max_desc_folds.
// 4. Dynamically re-screens remaining candidates whenever a new rival is discovered!
// Returns true ONLY if solved (best_out.solved == true).
inline bool eval_batch_u1(SingleVContext& ctx, std::vector<std::string>& raw_cands,
                          PolisherState& cur, PolisherState& best_out,
                          double deadline, int max_zero_folds, int max_desc_folds,
                          double gap_slack, const char* tag,
                          bool& improved_out, std::vector<PolisherState>* plateau_out = nullptr) {
    improved_out = false;
    if (raw_cands.empty() || now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

    struct Sc { double gp; double et; std::string s; };
    std::vector<Sc> zero_q, desc_q;
    double desc_cut = std::min(1e6, cur.gap + gap_slack);
    bool exact_solve_mode = (cur.bp <= 4 && cur.tviol == 0);
    double hard_cut = exact_solve_mode ? std::max(0.02, desc_cut) : desc_cut;

    for (auto& s : raw_cands) {
        if (s == cur.seq || ctx.folded_seen.count(s)) continue;
        if (!ctx.eq.consec_ok(ctx.pz, s)) continue;
        int cnt[3] = {0, 0, 0};
        count_pairs(s, ctx.g.pt0, cnt[0], cnt[1], cnt[2]);
        if (ctx.eq.pair_viol_cnt(cnt) > cur.tviol) continue;
        double gp = 1e9, et = 1e9;
        if (!ctx.screen(s, hard_cut, gp, et)) continue;
        if (gp <= 0.015) zero_q.push_back({gp, et, std::move(s)});
        else desc_q.push_back({gp, et, std::move(s)});
    }
    if (zero_q.empty() && desc_q.empty()) return false;

    auto cmp = [](const Sc& a, const Sc& b) {
        if (std::fabs(a.gp - b.gp) > 1e-4) return a.gp < b.gp;
        return a.et < b.et;
    };
    std::sort(zero_q.begin(), zero_q.end(), cmp);
    std::sort(desc_q.begin(), desc_q.end(), cmp);

    size_t start_rivals = ctx.rivals.size();
    auto run_queue = [&](const std::vector<Sc>& q, int budget, bool is_zero) -> bool {
        int done = 0;
        for (const auto& sc : q) {
            if (done >= budget || now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
            if (ctx.folded_seen.count(sc.s)) continue;
            if (ctx.rivals.size() > start_rivals) {
                double ngp = 1e9, net = 1e9;
                double rcut = is_zero ? 0.015 : hard_cut;
                if (!ctx.screen(sc.s, rcut, ngp, net)) continue;
            }
            ctx.remember_folded(sc.s);
            PolisherState ps;
            if (!ctx.fold_eval(sc.s, ps, tag)) continue;
            ++done;
            if (ps.solved) {
                best_out = ps;
                cur = ps;
                improved_out = true;
                return true;
            }
            if (ctx.better(ps, best_out)) best_out = ps;
            if (ctx.better(ps, cur)) {
                cur = ps;
                improved_out = true;
                // Keep scanning remaining zero-gap ties briefly on bp <= 4 in case an instant solve sits right next door
                if (!is_zero || cur.bp > 4) return false;
            } else if (plateau_out && ps.tviol == cur.tviol && ps.bp <= cur.bp + 1 && ps.gap <= cur.gap + 0.50) {
                if (plateau_out->size() < 32) plateau_out->push_back(ps);
            }
        }
        return false;
    };

    if (run_queue(zero_q, max_zero_folds, true)) return true;
    if (improved_out) return false;
    if (run_queue(desc_q, max_desc_folds, false)) return true;
    return false;
}

inline int old_k_safe(int k) { return (k >= 0 && k < 3) ? k : -1; }

// Exhaustive bp = 1-8 motif-neighborhood & loop-boost polisher for single-state Vienna / Vienna2.
// Works seamlessly from SA plateaus, restarts, solve_au_lowgc, and --init-seq/--init-tsv!
inline bool polish_near_miss_u1(SingleVContext& ctx, PolisherState& cur, PolisherState& best_out,
                                double deadline, int max_rounds = 12, bool allow_plateau_escape = true) {
    const Puzzle& pz = ctx.pz;
    const TargetGraph& g = ctx.g;
    const ExactQuota& eq = ctx.eq;
    int n = pz.n;
    if (pz.states.size() != 1 || pz.states[0].has_pk) return false;
    if (cur.tviol > 0 && cur.bp == 0) return false; // repair_seed_to_feasible should handle bp==0 violations first
    if (!ctx.is_ef && cur.bp > 10 && n <= 450) return false;
    if (!ctx.is_ef && cur.bp > 14) return false;
    if (cur.bp > 22) return false;

    static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
    const std::string unp_alpha = (eq.qb.hi[0] == 0 && eq.qb.hi[2] == 0) ? "ACU" : "AGUC";
    const int ef_scale_div = ctx.is_ef ? (n > 900 ? 3 : (n > 350 ? 2 : 1)) : 1;

    // Helper: append candidate safely (dedup within stage + O(1) consecutive check)
    auto make_adder = [&](std::vector<std::string>& out, std::unordered_set<std::string>& seen,
                          const std::string& base, int cap) {
        return [&out, &seen, &base, cap, &eq, &pz](const std::string& c) {
            if (static_cast<int>(out.size()) >= cap || c == base) return;
            if (eq.qb.has_consec && !check_consec_ok(c, pz.con.max_consec)) return;
            if (seen.insert(c).second) out.push_back(c);
        };
    };

    // Helper: fast O(1) adder for candidates where caller passes mutated positions pos[0..k)
    auto make_adder_pos = [&](std::vector<std::string>& out, std::unordered_set<std::string>& seen,
                              const std::string& base, int cap, bool base_consec_ok) {
        return [&out, &seen, &base, cap, base_consec_ok, &eq, &pz](const std::string& c, const int* pos, int k) {
            if (static_cast<int>(out.size()) >= cap || c == base) return;
            if (eq.qb.has_consec) {
                if (base_consec_ok) {
                    if (!consec_ok_positions(c, pos, k, pz.con.max_consec)) return;
                } else {
                    if (!check_consec_ok(c, pz.con.max_consec)) return;
                }
            }
            if (seen.insert(c).second) out.push_back(c);
        };
    };

    // Collect every extra pair (a, b) in pred \ target, grouped into rival helices (stacked runs)
    auto collect_extra_pairs = [&](const std::vector<int>& ppt, std::vector<std::pair<int, int>>& extras,
                                   std::vector<std::vector<std::pair<int, int>>>& rival_helices) {
        extras.clear();
        rival_helices.clear();
        const auto& tpt = g.pt0;
        for (int a = 0; a < n && a < static_cast<int>(ppt.size()); ++a) {
            int b = ppt[a];
            if (b > a && tpt[a] != b) extras.push_back({a, b});
        }
        std::vector<char> used(extras.size(), 0);
        for (size_t i = 0; i < extras.size(); ++i) {
            if (used[i]) continue;
            std::vector<std::pair<int, int>> hel;
            int a = extras[i].first, b = extras[i].second;
            used[i] = 1;
            hel.push_back({a, b});
            // Extend inward (a+1, b-1)
            bool found = true;
            while (found) {
                found = false;
                for (size_t j = 0; j < extras.size(); ++j) {
                    if (!used[j] && extras[j].first == a + 1 && extras[j].second == b - 1) {
                        used[j] = 1;
                        a = extras[j].first; b = extras[j].second;
                        hel.push_back({a, b});
                        found = true;
                        break;
                    }
                }
            }
            rival_helices.push_back(std::move(hel));
        }
    };

    // Incompatible base choices for breaking pair (x, partner_base)
    auto break_bases_for = [&](char partner_base) -> const char* {
        if (eq.qb.hi[0] == 0 && eq.qb.hi[2] == 0) {
            if (partner_base == 'A') return "AC";
            if (partner_base == 'U') return "CU";
            return "ACU";
        }
        if (eq.qb.hi[0] <= 5 && eq.qb.lo[2] >= 6) {
            if (partner_base == 'G') return "AG";
            if (partner_base == 'U') return "CU";
            if (partner_base == 'C') return "ACU";
            return "ACG";
        }
        if (partner_base == 'G') return "AG";
        if (partner_base == 'C') return "ACU";
        if (partner_base == 'A') return "ACG";
        if (partner_base == 'U') return "CU";
        return "ACGU";
    };

    // Sideways beam collector for P6 (depth-3 beam over bp <= orig_bp + 1, gap <= orig_gap + 0.5)
    struct BeamCollector {
        int max_bp = 0;
        double max_gap = 0.0;
        int req_tviol = 0;
        std::vector<PolisherState>* dest = nullptr;
        size_t cap = 32;
        void maybe_push(const PolisherState& ps) {
            if (!dest || ps.solved || ps.tviol > req_tviol) return;
            if (ps.bp <= max_bp && ps.gap <= max_gap + 1e-5 && dest->size() < cap) dest->push_back(ps);
        }
    };

    // Helper: run prioritized sweeps P1 -> P2 -> P2b (rival smasher) -> P2c (3-cycle) -> P3 -> P4
    // (When lean_beam == true, runs fast P1 + P2b + top P2 + top P2c for P6 beam expansion!)
    auto run_sweeps = [&](PolisherState& st, bool deep, std::vector<PolisherState>* plat_out,
                          bool& imp_any, bool lean_beam = false,
                          const std::vector<PolisherState>* extra_beam_sink_dummy = nullptr) -> bool {
        (void)extra_beam_sink_dummy;
        imp_any = false;
        const auto& tpt = g.pt0;
        const int radius = (st.bp <= 4) ? 3 : 2;
        DefectNeighborhood nb = build_defect_nb(ctx, st.seq, st, radius);
        int cur_cnt[3] = {0, 0, 0};
        count_pairs(st.seq, tpt, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
        const bool constr = eq.constrained;
        const bool base_consec_ok = !eq.qb.has_consec || check_consec_ok(st.seq, pz.con.max_consec);
        const int z_cap_scale = (n <= 180) ? 2 : 1;

        // ---- P1: Exhaustive 1-position sweep (NEVER starved!) ----
        {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            cands.reserve(512); seen.reserve(512);
            auto addp = make_adder_pos(cands, seen, st.seq, 2048, base_consec_ok);

            for (int pos : nb.nb_u) {
                char old = st.seq[pos];
                for (char ch : unp_alpha) {
                    if (ch == old) continue;
                    std::string c = st.seq; c[pos] = ch; addp(c, &pos, 1);
                }
            }
            for (int i : nb.nb_pl) {
                int j = tpt[i];
                int p2[2] = {i, j};
                if (st.seq[i] != st.seq[j]) {
                    std::string c = st.seq; std::swap(c[i], c[j]); addp(c, p2, 2);
                }
                int old_k = pair_kind(st.seq[i], st.seq[j]);
                for (int nk = 0; nk < 3; ++nk) {
                    if (nk == old_k || eq.qb.hi[nk] <= 0) continue;
                    if (ctx.is_ef && old_k == 0 && ctx.is_triloop_locked_pair(i)) continue;
                    if (!constr || eq.qb.kind_allowed_single(old_k, nk, cur_cnt)) {
                        for (int o = 0; o < 2; ++o) {
                            std::string c = st.seq; c[i] = KP[nk][o][0]; c[j] = KP[nk][o][1]; addp(c, p2, 2);
                        }
                    }
                }
            }
            for (int i : nb.nb_half) {
                int j = tpt[i];
                int p2[2] = {i, j};
                int old_k = pair_kind(st.seq[i], st.seq[j]);
                int nks[3]; int nn = eq.pair_kind_choices(pz, g, i, nks);
                for (int idx = 0; idx < nn; ++idx) {
                    int nk = nks[idx];
                    if (nk == old_k) continue;
                    if (ctx.is_ef && old_k == 0 && ctx.is_triloop_locked_pair(i)) continue;
                    if (!constr || eq.qb.kind_allowed_single(old_k, nk, cur_cnt)) {
                        char na, nbch;
                        if (eq.assign_pair_chars(pz, i, j, nk, 0, na, nbch)) {
                            std::string c = st.seq; c[i] = na; c[j] = nbch; addp(c, p2, 2);
                        }
                    }
                }
            }
            // 1d. Extra-pair & competing-helix smasher: every (u,v) in pred \ target!
            if (static_cast<int>(st.pred_pt.size()) == n) {
                auto add = make_adder(cands, seen, st.seq, 2048);
                std::vector<std::pair<int, int>> extras;
                for (int u = 0; u < n; ++u) {
                    int v = st.pred_pt[u];
                    if (v > u && tpt[u] != v) extras.push_back({u, v});
                }
                for (const auto& ep : extras) {
                    int u = ep.first, v = ep.second;
                    // Smash unpaired endpoints with all non-complementary bases
                    if (tpt[u] < 0 && !pz.locked[u]) {
                        for (char ch : unp_alpha) {
                            if (ch != st.seq[u] && !is_canonical(ch, st.seq[v])) {
                                std::string c = st.seq; c[u] = ch; add(c);
                            }
                        }
                    }
                    if (tpt[v] < 0 && !pz.locked[v]) {
                        for (char ch : unp_alpha) {
                            if (ch != st.seq[v] && !is_canonical(ch, st.seq[u])) {
                                std::string c = st.seq; c[v] = ch; add(c);
                            }
                        }
                    }
                    // Flip paired endpoints toward orientations that break (u,v)
                    for (int x : {u, v}) {
                        int y = (x == u) ? v : u;
                        if (tpt[x] >= 0) {
                            int l = std::min(x, tpt[x]), r = std::max(x, tpt[x]);
                            if (!pz.locked[l] && !pz.locked[r] && st.seq[l] != st.seq[r]) {
                                char nx = (x == l) ? st.seq[r] : st.seq[l];
                                if (!is_canonical(nx, st.seq[y])) {
                                    std::string c = st.seq; std::swap(c[l], c[r]); add(c);
                                }
                            }
                        }
                    }
                }
                // Group contiguous competing helices (len >= 2) and emit smash_s0 / smash_s1 / smash_both
                std::set<std::pair<int, int>> eset(extras.begin(), extras.end());
                for (const auto& ep : extras) {
                    if (eset.count({ep.first - 1, ep.second + 1})) continue;
                    std::vector<std::pair<int, int>> hx = {ep};
                    int ci = ep.first, cj = ep.second;
                    while (eset.count({ci + 1, cj - 1})) { ++ci; --cj; hx.push_back({ci, cj}); }
                    if (hx.size() < 2) continue;
                    for (int mode = 0; mode < 3; ++mode) {
                        std::string c = st.seq;
                        bool chg = false;
                        for (size_t k = 0; k < std::min<size_t>(6, hx.size()); ++k) {
                            int u = hx[k].first, v = hx[k].second;
                            int sides[2] = {0, 1};
                            int ns = (mode == 2) ? 2 : 1;
                            for (int si = 0; si < ns; ++si) {
                                int sd = (mode == 2) ? sides[si] : mode;
                                int x = (sd == 0) ? u : v, y = (sd == 0) ? v : u;
                                if (tpt[x] < 0 && !pz.locked[x]) {
                                    for (char ch : unp_alpha) {
                                        if (ch != c[x] && !is_canonical(ch, c[y])) { c[x] = ch; chg = true; break; }
                                    }
                                    if (mode == 2) break;
                                } else if (tpt[x] >= 0) {
                                    int l = std::min(x, tpt[x]), r = std::max(x, tpt[x]);
                                    if (!pz.locked[l] && !pz.locked[r] && c[l] != c[r]) {
                                        char nx = (x == l) ? c[r] : c[l];
                                        if (!is_canonical(nx, c[y])) { std::swap(c[l], c[r]); chg = true; if (mode == 2) break; }
                                    }
                                }
                            }
                        }
                        if (chg) add(c);
                    }
                }
            }
            bool imp = false;
            int zf = std::max(6, ((lean_beam ? 16 : (deep ? 48 : 24)) * z_cap_scale) / ef_scale_div);
            int df = std::max(4, (lean_beam ? 10 : (deep ? 32 : 18)) / ef_scale_div);
            if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, lean_beam ? 0.55 : 1.50, "u1_p1_1pos", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

        // ---- P2b: Extra-pair / rival-helix smasher targeting EVERY (a, b) in pred \ target ----
        {
            std::vector<std::pair<int, int>> extras;
            std::vector<std::vector<std::pair<int, int>>> rhels;
            collect_extra_pairs(st.pred_pt, extras, rhels);
            if (!extras.empty()) {
                std::vector<std::string> cands;
                std::unordered_set<std::string> seen;
                int cap = lean_beam ? 2000 : (deep ? 6000 : 3500);
                cands.reserve(std::min(cap, 2048)); seen.reserve(std::min(cap, 2048));
                auto addp = make_adder_pos(cands, seen, st.seq, cap, base_consec_ok);

                // Collect single-site breakers for each extra pair (a, b)
                struct Breaker { std::string seq; int pos[4]; int k; };
                std::vector<std::vector<Breaker>> pair_breakers(extras.size());
                for (size_t ei = 0; ei < extras.size() && static_cast<int>(cands.size()) < cap; ++ei) {
                    int a = extras[ei].first, b = extras[ei].second;
                    char ba = st.seq[a], bb = st.seq[b];
                    auto push_unp_break = [&](int u, char partner_b) {
                        if (pz.locked[u]) return;
                        const char* brk = break_bases_for(partner_b);
                        for (const char* p = brk; *p; ++p) {
                            if (*p == st.seq[u]) continue;
                            std::string c = st.seq; c[u] = *p;
                            addp(c, &u, 1);
                            if (pair_breakers[ei].size() < 4) pair_breakers[ei].push_back({c, {u, 0, 0, 0}, 1});
                        }
                    };
                    auto push_pair_break = [&](int u, int other_b) {
                        int v = tpt[u];
                        if (v < 0) return;
                        int l = std::min(u, v), r = std::max(u, v);
                        int p2[2] = {l, r};
                        if (!pz.locked[l] && !pz.locked[r]) {
                            // Orientation flip breaks (a,b) whenever flipped base is not complementary to other_b
                            if (!is_canonical(st.seq[u == l ? r : l], static_cast<char>(other_b))) {
                                std::string c = st.seq; std::swap(c[l], c[r]);
                                addp(c, p2, 2);
                                if (pair_breakers[ei].size() < 4) pair_breakers[ei].push_back({c, {l, r, 0, 0}, 2});
                            }
                            // Quota-safe donor swap (top 4 donors of another kind) breaking the rival pair
                            int k1 = pair_kind(st.seq[l], st.seq[r]);
                            for (int nk = 0; nk < 3; ++nk) {
                                if (nk == k1 || eq.qb.hi[nk] <= 0) continue;
                                if (!constr || eq.qb.kind_allowed_single(k1, nk, cur_cnt)) {
                                    for (int o = 0; o < 2; ++o) {
                                        char na = KP[nk][o][0], nbch = KP[nk][o][1];
                                        char new_u = (u == l) ? na : nbch;
                                        if (is_canonical(new_u, static_cast<char>(other_b))) continue;
                                        std::string c = st.seq; c[l] = na; c[r] = nbch; addp(c, p2, 2);
                                    }
                                } else if (!lean_beam) {
                                    int dl = std::min<int>(4, static_cast<int>(nb.all_donors[nk].size()));
                                    for (int di = 0; di < dl; ++di) {
                                        int d = nb.all_donors[nk][di], dj = tpt[d];
                                        if (d == l) continue;
                                        char a1 = st.seq[l], b1 = st.seq[r], a2 = st.seq[d], b2 = st.seq[dj];
                                        int p4[4] = {l, r, d, dj};
                                        for (int fl = 0; fl < 4; ++fl) {
                                            char na = (fl & 1) ? b2 : a2, nbch = (fl & 1) ? a2 : b2;
                                            char new_u = (u == l) ? na : nbch;
                                            if (is_canonical(new_u, static_cast<char>(other_b))) continue;
                                            std::string c = st.seq;
                                            c[l] = na; c[r] = nbch;
                                            c[d] = (fl & 2) ? b1 : a1; c[dj] = (fl & 2) ? a1 : b1;
                                            addp(c, p4, 4);
                                        }
                                    }
                                }
                            }
                        } else if (eq.is_half_locked(pz, l, r) && !pz.locked[u]) {
                            int k1 = pair_kind(st.seq[l], st.seq[r]);
                            int nks[3]; int nn = eq.pair_kind_choices(pz, g, l, nks);
                            for (int idx = 0; idx < nn; ++idx) {
                                int nk = nks[idx];
                                if (nk == k1) continue;
                                char na, nbch;
                                if (!eq.assign_pair_chars(pz, l, r, nk, 0, na, nbch)) continue;
                                char new_u = (u == l) ? na : nbch;
                                if (is_canonical(new_u, static_cast<char>(other_b))) continue;
                                if (!constr || eq.qb.kind_allowed_single(k1, nk, cur_cnt)) {
                                    std::string c = st.seq; c[l] = na; c[r] = nbch; addp(c, p2, 2);
                                }
                            }
                        }
                    };
                    if (tpt[a] < 0) push_unp_break(a, bb); else push_pair_break(a, bb);
                    if (tpt[b] < 0) push_unp_break(b, ba); else push_pair_break(b, ba);
                    // If both unpaired in target, try ALL 10 non-canonical (x, y) pairs
                    // (crucial: GA/AG/UU/GG stabilize the target 6-nt hairpin/internal loop while smashing extra pairs!)
                    if (tpt[a] < 0 && tpt[b] < 0 && !pz.locked[a] && !pz.locked[b]) {
                        static const char* NC[10] = {"GA", "AG", "UU", "GG", "AA", "AC", "CA", "CU", "UC", "CC"};
                        int p2[2] = {a, b};
                        for (int ni = 0; ni < 10; ++ni) {
                            if (eq.qb.hi[0] == 0 && eq.qb.hi[2] == 0 && (NC[ni][0] == 'G' || NC[ni][1] == 'G')) continue;
                            std::string c = st.seq; c[a] = NC[ni][0]; c[b] = NC[ni][1]; addp(c, p2, 2);
                        }
                    }
                }
                // Joint rival-helix smash: break 2 consecutive pairs in each stacked rival helix (length >= 2)!
                if (!lean_beam) {
                    std::map<std::pair<int, int>, size_t> ep_idx;
                    for (size_t ei = 0; ei < extras.size(); ++ei) ep_idx[extras[ei]] = ei;
                    for (const auto& hel : rhels) {
                        if (hel.size() < 2 || static_cast<int>(cands.size()) >= cap) continue;
                        // Smash outer + inner (and adjacent pairs) of the rival helix
                        for (size_t h = 0; h + 1 < hel.size() && h < 3; ++h) {
                            size_t e1 = ep_idx[hel[h]], e2 = ep_idx[hel[h + 1]];
                            for (const auto& b1 : pair_breakers[e1]) {
                                for (const auto& b2 : pair_breakers[e2]) {
                                    // Merge b1 and b2 onto st.seq
                                    bool conflict = false;
                                    std::string c = st.seq;
                                    int pos8[8]; int np = 0;
                                    for (int t = 0; t < b1.k; ++t) {
                                        int p = b1.pos[t]; c[p] = b1.seq[p];
                                        if (np < 8) pos8[np++] = p;
                                    }
                                    for (int t = 0; t < b2.k; ++t) {
                                        int p = b2.pos[t];
                                        if (c[p] != st.seq[p] && c[p] != b2.seq[p]) { conflict = true; break; }
                                        c[p] = b2.seq[p];
                                        if (np < 8) pos8[np++] = p;
                                    }
                                    if (!conflict) {
                                        if (np <= 5) addp(c, pos8, np);
                                        else if (!eq.qb.has_consec || check_consec_ok(c, pz.con.max_consec)) {
                                            if (static_cast<int>(cands.size()) < cap && c != st.seq && seen.insert(c).second) cands.push_back(c);
                                        }
                                    }
                                    if (static_cast<int>(cands.size()) >= cap) break;
                                }
                                if (static_cast<int>(cands.size()) >= cap) break;
                            }
                        }
                    }
                }
                bool imp = false;
                int zf = std::max(6, ((lean_beam ? 16 : (deep ? 40 : 22)) * z_cap_scale) / ef_scale_div);
                int df = std::max(4, (lean_beam ? 10 : (deep ? 28 : 16)) / ef_scale_div);
                if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, lean_beam ? 0.55 : 1.05, "u1_p2b_smash", imp, plat_out)) return true;
                if (imp) { imp_any = true; return false; }
            }
        }
        if (now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

        // ---- P2: Exhaustive budget-preserving donor-pair swaps (defect pair <-> ALL feasible donor stems!) ----
        {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = lean_beam ? 2500 : ((deep && n <= 260) ? 10000 : (n <= 450 ? 6000 : 2500));
            cands.reserve(std::min(cap, 4096)); seen.reserve(std::min(cap, 4096));
            auto addp = make_adder_pos(cands, seen, st.seq, cap, base_consec_ok);

            int max_p1 = lean_beam ? 6 : (deep ? ((n <= 260) ? 18 : 10) : 8);
            int p1_lim = std::min<int>(max_p1, static_cast<int>(nb.nb_pl.size()));
            int max_don = lean_beam ? 18 : ((deep && n <= 260 && eq.free_pl.size() <= 180) ? 180
                        : (n <= 450 ? 40 : 20));

            for (int pi = 0; pi < p1_lim && static_cast<int>(cands.size()) < cap; ++pi) {
                int i1 = nb.nb_pl[pi], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                char a1 = st.seq[i1], b1 = st.seq[j1];
                for (int k2 = 0; k2 < 3; ++k2) {
                    if (k2 == k1 || eq.qb.hi[k2] <= 0) continue;
                    int dlim = std::min<int>(max_don, static_cast<int>(nb.all_donors[k2].size()));
                    for (int di = 0; di < dlim; ++di) {
                        int i2 = nb.all_donors[k2][di];
                        if (i2 == i1) continue;
                        if (ctx.is_ef && k2 == 0 && ctx.is_triloop_locked_pair(i2)) continue;
                        int j2 = tpt[i2];
                        char a2 = st.seq[i2], b2 = st.seq[j2];
                        int p4[4] = {i1, j1, i2, j2};
                        for (int fl = 0; fl < 4; ++fl) {
                            std::string c = st.seq;
                            c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                            c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                            addp(c, p4, 4);
                        }
                        if (static_cast<int>(cands.size()) >= cap) break;
                    }
                    if (static_cast<int>(cands.size()) >= cap) break;
                }
            }
            // Half-locked donor swaps: wobble defect half-locked pair with complementary free/half-locked donor!
            for (size_t hi = 0; hi < std::min<size_t>(8, nb.nb_half.size()) && static_cast<int>(cands.size()) < cap; ++hi) {
                int i1 = nb.nb_half[hi], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                int nks[3]; int nn = eq.pair_kind_choices(pz, g, i1, nks);
                for (int idx = 0; idx < nn; ++idx) {
                    int nk = nks[idx];
                    if (nk == k1) continue;
                    if (ctx.is_ef && k1 == 0 && ctx.is_triloop_locked_pair(i1)) continue;
                    char na1, nb1;
                    if (!eq.assign_pair_chars(pz, i1, j1, nk, 0, na1, nb1)) continue;
                    int dlim = std::min<int>(30, static_cast<int>(nb.all_donors[nk].size()));
                    for (int di = 0; di < dlim; ++di) {
                        int i2 = nb.all_donors[nk][di], j2 = tpt[i2];
                        if (ctx.is_ef && nk == 0 && ctx.is_triloop_locked_pair(i2)) continue;
                        int p4[4] = {i1, j1, i2, j2};
                        for (int o2 = 0; o2 < 2; ++o2) {
                            std::string c = st.seq;
                            c[i1] = na1; c[j1] = nb1;
                            c[i2] = KP[k1][o2][0]; c[j2] = KP[k1][o2][1];
                            addp(c, p4, 4);
                        }
                    }
                    for (int i2 : eq.half_pl) {
                        if (i2 == i1) continue;
                        int j2 = tpt[i2];
                        if (pair_kind(st.seq[i2], st.seq[j2]) != nk) continue;
                        char na2, nb2;
                        if (eq.assign_pair_chars(pz, i2, j2, k1, 0, na2, nb2)) {
                            int p4[4] = {i1, j1, i2, j2};
                            std::string c = st.seq;
                            c[i1] = na1; c[j1] = nb1;
                            c[i2] = na2; c[j2] = nb2;
                            addp(c, p4, 4);
                        }
                    }
                }
            }
            bool imp = false;
            int zf = std::max(6, ((lean_beam ? 16 : (deep ? 48 : 24)) * z_cap_scale) / ef_scale_div);
            int df = std::max(4, (lean_beam ? 10 : (deep ? 32 : 16)) / ef_scale_div);
            if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, lean_beam ? 0.55 : 0.90, "u1_p2_donor", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

        // ---- P2d (u1-v3): 2-hop stem-neighbor donor swaps & coupled neighbor flips ----
        // Targets missing/weak pairs (e.g. 910609, 898262, 537207, 466157, 372206) where upgrading
        // a GU/AU defect pair with a GC/CG/AU pair 1-2 stacking hops away (and jointly flipping its
        // adjacent stem neighbor to maximize stacking / avoid GU/UG seams) breaks the defect!
        if (!lean_beam && !nb.nb_pl.empty() && st.bp <= 5) {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = deep ? 6000 : 3000;
            cands.reserve(std::min(cap, 2048)); seen.reserve(std::min(cap, 2048));
            auto addp = make_adder_pos(cands, seen, st.seq, cap, base_consec_ok);

            int p_lim = std::min<int>(deep ? 10 : 6, static_cast<int>(nb.nb_pl.size()));
            for (int pi = 0; pi < p_lim && static_cast<int>(cands.size()) < cap; ++pi) {
                int i1 = nb.nb_pl[pi], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                if (k1 < 0) continue;
                char a1 = st.seq[i1], b1 = st.seq[j1];

                // Collect 1-2 hop stem neighbors AND same-loop sibling/parent/child pairs
                std::set<int> nh_set;
                for (int rad = 1; rad <= 3; ++rad) {
                    if (i1 - rad >= 0 && tpt[i1 - rad] > i1 - rad) nh_set.insert(i1 - rad);
                    if (i1 + rad < n && tpt[i1 + rad] > i1 + rad) nh_set.insert(i1 + rad);
                    if (j1 - rad >= 0 && tpt[j1 - rad] >= 0 && tpt[j1 - rad] < j1 - rad) nh_set.insert(tpt[j1 - rad]);
                    if (j1 + rad < n && tpt[j1 + rad] >= 0 && tpt[j1 + rad] < j1 + rad) nh_set.insert(tpt[j1 + rad]);
                }
                for (int lid : ctx.pos_to_motifs[i1]) {
                    const auto& lm = ctx.motifs[lid];
                    if (lm.i >= 0) nh_set.insert(lm.i);
                    if (lm.p >= 0) nh_set.insert(lm.p);
                    for (int cl : lm.child_lefts) nh_set.insert(cl);
                }
                for (int lid : ctx.pos_to_motifs[j1]) {
                    const auto& lm = ctx.motifs[lid];
                    if (lm.i >= 0) nh_set.insert(lm.i);
                    if (lm.p >= 0) nh_set.insert(lm.p);
                    for (int cl : lm.child_lefts) nh_set.insert(cl);
                }
                nh_set.erase(i1);

                // Collect immediate stacking neighbors of (i1, j1) for coupled orientation flips
                std::vector<int> adj1;
                if (i1 - 1 >= 0 && tpt[i1 - 1] == j1 + 1 && !pz.locked[i1 - 1] && !pz.locked[j1 + 1]) adj1.push_back(i1 - 1);
                if (i1 + 1 < j1 - 1 && tpt[i1 + 1] == j1 - 1 && !pz.locked[i1 + 1] && !pz.locked[j1 - 1]) adj1.push_back(i1 + 1);

                // Direct 2-hop stem-neighbor donor swaps (free + half-locked!)
                for (int i2 : nh_set) {
                    if (static_cast<int>(cands.size()) >= cap) break;
                    int j2 = tpt[i2];
                    if (j2 <= i2 || pz.locked[i2] || pz.locked[j2]) continue;
                    int k2 = pair_kind(st.seq[i2], st.seq[j2]);
                    if (k2 < 0 || k2 == k1) continue;
                    if (ctx.is_ef && k2 == 0 && ctx.is_triloop_locked_pair(i2)) continue;
                    char a2 = st.seq[i2], b2 = st.seq[j2];
                    int p4[4] = {i1, j1, i2, j2};
                    for (int fl = 0; fl < 4; ++fl) {
                        std::string c = st.seq;
                        c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                        c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                        addp(c, p4, 4);
                        // Also flip an immediate stacking neighbor of (i1, j1) simultaneously!
                        for (int ad : adj1) {
                            if (ad == i2) continue;
                            int adj = tpt[ad];
                            if (c[ad] == c[adj]) continue;
                            std::string c2 = c; std::swap(c2[ad], c2[adj]);
                            int p6[6] = {i1, j1, i2, j2, ad, adj};
                            if (!eq.qb.has_consec || consec_ok_positions(c2, p6, 6, pz.con.max_consec)) {
                                if (static_cast<int>(cands.size()) < cap && c2 != st.seq && seen.insert(c2).second) cands.push_back(std::move(c2));
                            }
                        }
                    }
                    // Also check 3-pair neighbor chain swap: i1 <- i2 <- i3 (within nh_set, preserving exact quotas!)
                    if (deep && k1 != k2 && st.bp <= 3) {
                        int k3 = 3 - k1 - k2;
                        if (k3 >= 0 && k3 < 3 && eq.qb.hi[k3] > 0) {
                            int lim3 = std::min<int>(6, static_cast<int>(nb.all_donors[k3].size()));
                            for (int d3 = 0; d3 < lim3 && static_cast<int>(cands.size()) < cap; ++d3) {
                                int i3 = nb.all_donors[k3][d3];
                                if (i3 == i1 || i3 == i2) continue;
                                int j3 = tpt[i3];
                                char a3 = st.seq[i3], b3 = st.seq[j3];
                                for (int m = 0; m < 8; ++m) {
                                    std::string c = st.seq;
                                    c[i1] = (m & 1) ? b2 : a2; c[j1] = (m & 1) ? a2 : b2;
                                    c[i2] = (m & 2) ? b3 : a3; c[j2] = (m & 2) ? a3 : b3;
                                    c[i3] = (m & 4) ? b1 : a1; c[j3] = (m & 4) ? a1 : b1;
                                    if (!eq.qb.has_consec || check_consec_ok(c, pz.con.max_consec)) {
                                        if (static_cast<int>(cands.size()) < cap && c != st.seq && seen.insert(c).second) cands.push_back(std::move(c));
                                    }
                                }
                            }
                        }
                    }
                }
            }
            bool imp = false;
            int zf = std::max(8, ((deep ? 48 : 24) * z_cap_scale) / ef_scale_div);
            int df = std::max(4, (deep ? 28 : 16) / ef_scale_div);
            if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, (deep && st.bp <= 2) ? 0.75 : 0.90, "u1_p2_2hop", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

        // ---- P2c: 3-cycle donor swap (defect <- GC from stem1 <- AU from stem2 <- GU from defect, and all 3-kind permutations!) ----
        // Critical for tight GC+GU+AU = n_bp puzzles (e.g. 445715, 3675908) and tight GU/GC bounds where a direct 2-swap
        // would dump GU onto stem1 and break stem1!
        if (!nb.nb_pl.empty() && !nb.all_donors[0].empty() && !nb.all_donors[1].empty() && !nb.all_donors[2].empty()) {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = lean_beam ? 1800 : (deep ? 6500 : 3500);
            cands.reserve(std::min(cap, 2048)); seen.reserve(std::min(cap, 2048));
            auto add = make_adder(cands, seen, st.seq, cap);

            int p_lim = std::min<int>(lean_beam ? 4 : (deep ? 8 : 5), static_cast<int>(nb.nb_pl.size()));
            int d1_lim = lean_beam ? 5 : (deep ? 8 : 6);
            int d2_lim = lean_beam ? 5 : (deep ? 8 : 5);
            for (int pi = 0; pi < p_lim && static_cast<int>(cands.size()) < cap; ++pi) {
                int i0 = nb.nb_pl[pi], j0 = tpt[i0];
                int k0 = pair_kind(st.seq[i0], st.seq[j0]);
                if (k0 < 0) continue;
                int others[2] = {(k0 + 1) % 3, (k0 + 2) % 3};
                for (int ord = 0; ord < 2 && static_cast<int>(cands.size()) < cap; ++ord) {
                    // Cycle: i0 gets k1 (from i1), i1 gets k2 (from i2), i2 gets k0 (from i0)
                    // Prefer GC->defect, AU->stem1, GU->stem2 first (k0=2, k1=0, k2=1)
                    int k1 = (k0 == 2 && ord == 0) ? 0 : (k0 == 2 ? 1 : others[ord]);
                    int k2 = others[0] ^ others[1] ^ k1;
                    int lim1 = std::min<int>(d1_lim, static_cast<int>(nb.all_donors[k1].size()));
                    int lim2 = std::min<int>(d2_lim, static_cast<int>(nb.all_donors[k2].size()));
                    char a0 = st.seq[i0], b0 = st.seq[j0];
                    for (int x = 0; x < lim1 && static_cast<int>(cands.size()) < cap; ++x) {
                        int i1 = nb.all_donors[k1][x];
                        if (i1 == i0) continue;
                        if (ctx.is_ef && k1 == 0 && ctx.is_triloop_locked_pair(i1)) continue;
                        int j1 = tpt[i1];
                        char a1 = st.seq[i1], b1 = st.seq[j1];
                        for (int y = 0; y < lim2 && static_cast<int>(cands.size()) < cap; ++y) {
                            int i2 = nb.all_donors[k2][y];
                            if (i2 == i0 || i2 == i1) continue;
                            if (ctx.is_ef && k2 == 0 && ctx.is_triloop_locked_pair(i2)) continue;
                            int j2 = tpt[i2];
                            char a2 = st.seq[i2], b2 = st.seq[j2];
                            // Test all 8 orientation combinations on deep/moderate budgets, 4 smart orientations in lean_beam
                            int masks = lean_beam ? 2 : 8;
                            for (int m = 0; m < masks; ++m) {
                                int o0 = (m & 1), o1 = (m >> 1) & 1, o2 = (m >> 2) & 1;
                                std::string c = st.seq;
                                c[i0] = o0 ? b1 : a1; c[j0] = o0 ? a1 : b1;
                                c[i1] = o1 ? b2 : a2; c[j1] = o1 ? a2 : b2;
                                c[i2] = o2 ? b0 : a0; c[j2] = o2 ? a0 : b0;
                                add(c);
                            }
                        }
                    }
                }
            }
            bool imp = false;
            int zf = std::max(6, ((lean_beam ? 14 : (deep ? 36 : 20)) * z_cap_scale) / ef_scale_div);
            int df = std::max(4, (lean_beam ? 8 : (deep ? 24 : 14)) / ef_scale_div);
            if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, lean_beam ? 0.55 : 0.90, "u1_p2c_3cycle", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (lean_beam || now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

        // ---- P3: Exhaustive Motif-Loop Boosts (1x1, 1x2/2x1, 2x2, triloop, tetraloop, bulge+dangle, multiloop) ----
        {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = (deep && n <= 260) ? 8192 : 4096;
            cands.reserve(2048); seen.reserve(2048);
            auto add = make_adder(cands, seen, st.seq, cap);

            auto push_closing_combos = [&](const std::string& ls, const LoopMotif& lm, bool allow_donor) {
                add(ls);
                // Orientations of outer (i,j) and inner (p,q)
                int pairs_c[2][2] = {{lm.i, lm.j}, {lm.p, lm.q}};
                bool can_f[2] = {
                    (lm.i >= 0 && !pz.locked[lm.i] && !pz.locked[lm.j] && ls[lm.i] != ls[lm.j]),
                    (lm.p >= 0 && !pz.locked[lm.p] && !pz.locked[lm.q] && ls[lm.p] != ls[lm.q])
                };
                for (int mask = 1; mask < 4; ++mask) {
                    if ((mask & 1) && !can_f[0]) continue;
                    if ((mask & 2) && !can_f[1]) continue;
                    std::string f = ls;
                    if (mask & 1) std::swap(f[pairs_c[0][0]], f[pairs_c[0][1]]);
                    if (mask & 2) std::swap(f[pairs_c[1][0]], f[pairs_c[1][1]]);
                    add(f);
                }
                if (!allow_donor) return;
                // Pair kind upgrade (slack or top 6 donors) on closing pair(s)
                for (int cidx = 0; cidx < 2; ++cidx) {
                    int a = pairs_c[cidx][0], b = pairs_c[cidx][1];
                    if (a < 0 || b < 0 || pz.locked[a] || pz.locked[b]) continue;
                    int ok = pair_kind(ls[a], ls[b]);
                    for (int nk = 0; nk < 3; ++nk) {
                        if (nk == ok || eq.qb.hi[nk] <= 0) continue;
                        if (!constr || eq.qb.kind_allowed_single(ok, nk, cur_cnt)) {
                            for (int o = 0; o < 2; ++o) {
                                std::string c = ls; c[a] = KP[nk][o][0]; c[b] = KP[nk][o][1]; add(c);
                            }
                        } else if (ok >= 0) {
                            int dl = std::min<int>(deep ? 8 : 4, static_cast<int>(nb.all_donors[nk].size()));
                            for (int di = 0; di < dl; ++di) {
                                int d = nb.all_donors[nk][di];
                                if (d == lm.i || d == lm.p) continue;
                                int dj = tpt[d];
                                char oa = ls[a], ob = ls[b];
                                for (int o = 0; o < 2; ++o) {
                                    std::string c = ls;
                                    c[a] = KP[nk][o][0]; c[b] = KP[nk][o][1];
                                    c[d] = (o == 0) ? oa : ob; c[dj] = (o == 0) ? ob : oa;
                                    add(c);
                                }
                            }
                        }
                    }
                }
            };

            int max_m = deep ? 10 : 6;
            for (int mi = 0; mi < std::min<int>(max_m, static_cast<int>(nb.bad_loops.size())); ++mi) {
                if (static_cast<int>(cands.size()) >= cap) break;
                const auto& lm = ctx.motifs[nb.bad_loops[mi]];
                auto set_u = [&](std::string& s, int p, char ch) {
                    if (p >= 0 && p < n && !pz.locked[p]) s[p] = ch;
                };

                if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 4 && lm.loop_pos.size() == 4) {
                    static const char* TL[20] = {
                        "GAAA","UUCG","GCAA","CUUG","GAGA","GUAA","GUGA","GGAA",
                        "GCGA","GUAG","UACG","GGAG","GCAU","UCGG","UUCA","CUAG",
                        "UUAU","AUAA","ACAA","CAAA"
                    };
                    for (int ti = 0; ti < 20; ++ti) {
                        std::string s = st.seq;
                        for (int k = 0; k < 4; ++k) set_u(s, lm.loop_pos[k], TL[ti][k]);
                        push_closing_combos(s, lm, ti < 8);
                    }
                } else if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 3 && lm.loop_pos.size() == 3) {
                    // Exhaustive 4^3 = 64 triloops (restricted to unp_alpha if pure AU!)
                    std::string s = st.seq;
                    for (char a : unp_alpha) for (char b : unp_alpha) for (char c : unp_alpha) {
                        set_u(s, lm.loop_pos[0], a); set_u(s, lm.loop_pos[1], b); set_u(s, lm.loop_pos[2], c);
                        bool top_tri = (a == 'G' || a == 'A' || a == 'C') && (b == 'A' || b == 'U') && (c == 'A' || c == 'G');
                        push_closing_combos(s, lm, deep && top_tri);
                    }
                } else if (lm.kind == LoopMotif::INT11 && lm.loop_pos.size() == 2) {
                    // Exhaustive 4x4 = 16 1x1 mismatches x closing flips & donor upgrades
                    for (char a : unp_alpha) for (char b : unp_alpha) {
                        std::string s = st.seq;
                        set_u(s, lm.loop_pos[0], a); set_u(s, lm.loop_pos[1], b);
                        bool strong = (a == 'G' && b == 'A') || (a == 'A' && b == 'G') || (a == 'G' && b == 'G') || (a == 'U' && b == 'U') || (a == 'A' && b == 'A');
                        push_closing_combos(s, lm, strong);
                    }
                } else if (lm.kind == LoopMotif::INT12 && lm.loop_pos.size() == 3) {
                    // Exhaustive 4^3 = 64 1x2 / 2x1 internal loops (critical for Vienna2 2-1 loops & OoOo!)
                    for (char a : unp_alpha) for (char b : unp_alpha) for (char c : unp_alpha) {
                        std::string s = st.seq;
                        set_u(s, lm.loop_pos[0], a); set_u(s, lm.loop_pos[1], b); set_u(s, lm.loop_pos[2], c);
                        bool strong = ((a == 'G' || a == 'A' || a == 'U') && (c == 'A' || c == 'G' || c == 'U')) && (b == 'A' || b == 'G' || b == 'U');
                        push_closing_combos(s, lm, deep && strong);
                    }
                } else if (lm.kind == LoopMotif::INT22 && lm.loop_pos.size() == 4) {
                    static const char* MM[8] = {"GA","AG","UU","GG","AA","UG","GU","CC"};
                    for (int m1 = 0; m1 < 8; ++m1) for (int m2 = 0; m2 < 8; ++m2) {
                        std::string s = st.seq;
                        set_u(s, lm.loop_pos[0], MM[m1][0]); set_u(s, lm.loop_pos[3], MM[m1][1]);
                        set_u(s, lm.loop_pos[1], MM[m2][0]); set_u(s, lm.loop_pos[2], MM[m2][1]);
                        push_closing_combos(s, lm, (m1 < 4 && m2 < 4));
                    }
                } else if (lm.kind == LoopMotif::BULGE && lm.loop_pos.size() <= 2) {
                    // Exhaustive bulge x external dangle flank(s) (both single and simultaneous i-1,j+1!)
                    std::vector<int> ext;
                    if (lm.i - 1 >= 0 && tpt[lm.i - 1] < 0 && !pz.locked[lm.i - 1]) ext.push_back(lm.i - 1);
                    if (lm.j + 1 < n && tpt[lm.j + 1] < 0 && !pz.locked[lm.j + 1]) ext.push_back(lm.j + 1);
                    for (char bi : unp_alpha) {
                        std::string s = st.seq;
                        for (int x : lm.loop_pos) set_u(s, x, bi);
                        push_closing_combos(s, lm, bi == 'C' || bi == 'U' || bi == 'A');
                        for (int ex : ext) {
                            for (char ec : unp_alpha) {
                                std::string s2 = s; set_u(s2, ex, ec);
                                push_closing_combos(s2, lm, false);
                            }
                        }
                        if (ext.size() == 2 && (bi == 'C' || bi == 'U' || bi == 'A')) {
                            for (char e1 : unp_alpha) for (char e2 : unp_alpha) {
                                std::string s2 = s; set_u(s2, ext[0], e1); set_u(s2, ext[1], e2);
                                push_closing_combos(s2, lm, false);
                            }
                        }
                    }
                } else {
                    // General hairpin >=5, internal general, multiloop, large bulge:
                    // Use terminal mismatch sweeps + original generate_motif_candidates!
                    generate_motif_candidates(st.seq, lm, pz, g, eq.qb, eq.free_pl, ctx.donor_w,
                                              constr, cands, seen, deep ? 8 : 4);
                }
            }
            bool imp = false;
            int zf = std::max(6, ((deep ? 48 : 24) * z_cap_scale) / ef_scale_div);
            int df = std::max(4, (deep ? 28 : 16) / ef_scale_div);
            if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, 0.90, "u1_p3_motif", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

        // ---- P3b (u1-v3): dangles=1 dangle-steal sibling-pair + linker coupled flips ----
        // In Vienna 1.8.5 (dangles=1), opening a branch pair in a multiloop/ext/internal loop lets
        // flanking nucleotides dangle onto the sibling/closing pairs for -1.5..-1.7 kcal/mol each.
        // Flipping sibling/closing/defect pairs AND editing their flanking linker bases together
        // breaks the rival's dangle compensation!
        if (ctx.is_v1 && st.bp <= 4 && !lean_beam) {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = deep ? 6500 : 3000;
            cands.reserve(std::min(cap, 2048)); seen.reserve(std::min(cap, 2048));
            auto add = make_adder(cands, seen, st.seq, cap);

            auto push_dangle_group = [&](std::vector<int>& pairs_g, std::vector<int>& linkers_g) {
                if (pairs_g.empty() && linkers_g.empty()) return;
                // Keep unique & unlocked
                std::sort(pairs_g.begin(), pairs_g.end());
                pairs_g.erase(std::unique(pairs_g.begin(), pairs_g.end()), pairs_g.end());
                std::vector<int> fpairs;
                for (int p : pairs_g) {
                    if (p >= 0 && tpt[p] > p && !pz.locked[p] && !pz.locked[tpt[p]]) fpairs.push_back(p);
                }
                if (fpairs.size() > 6) fpairs.resize(6);
                std::sort(linkers_g.begin(), linkers_g.end());
                linkers_g.erase(std::unique(linkers_g.begin(), linkers_g.end()), linkers_g.end());
                std::vector<int> flinks;
                for (int u : linkers_g) {
                    if (u >= 0 && u < n && tpt[u] < 0 && !pz.locked[u]) flinks.push_back(u);
                }
                if (flinks.size() > 10) flinks.resize(10);

                // 1) All 2-pair and 3-pair orientation flips across closing/defect/sibling pairs
                int np = static_cast<int>(fpairs.size());
                for (int a = 0; a < np && static_cast<int>(cands.size()) < cap; ++a) {
                    int ia = fpairs[a], ja = tpt[ia];
                    if (st.seq[ia] == st.seq[ja]) continue;
                    for (int b = a + 1; b < np; ++b) {
                        int ib = fpairs[b], jb = tpt[ib];
                        if (st.seq[ib] == st.seq[jb]) continue;
                        std::string c = st.seq;
                        std::swap(c[ia], c[ja]); std::swap(c[ib], c[jb]); add(c);
                        for (int d = b + 1; d < np && static_cast<int>(cands.size()) < cap; ++d) {
                            int id = fpairs[d], jd = tpt[id];
                            if (st.seq[id] == st.seq[jd]) continue;
                            std::string c3 = c; std::swap(c3[id], c3[jd]); add(c3);
                        }
                    }
                }
                // 2) Every sibling/closing/defect pair flip + every flanking linker base edit (plus 2-pair flip + 1 linker edit!)
                for (int a = 0; a < np && static_cast<int>(cands.size()) < cap; ++a) {
                    int ia = fpairs[a], ja = tpt[ia];
                    if (st.seq[ia] == st.seq[ja]) continue;
                    for (int u : flinks) {
                        char ou = st.seq[u];
                        for (char ch : unp_alpha) {
                            if (ch == ou) continue;
                            std::string c = st.seq; std::swap(c[ia], c[ja]); c[u] = ch; add(c);
                        }
                    }
                }
                // 3) For bp <= 2 & deep: 2-pair flip + 1 linker edit AND 1-pair flip + 2-linker edits (kills double dangle steal!)
                if (deep && st.bp <= 2 && n <= 320) {
                    for (int a = 0; a < std::min(np, 4) && static_cast<int>(cands.size()) < cap; ++a) {
                        int ia = fpairs[a], ja = tpt[ia];
                        if (st.seq[ia] == st.seq[ja]) continue;
                        for (int b = a + 1; b < std::min(np, 4); ++b) {
                            int ib = fpairs[b], jb = tpt[ib];
                            if (st.seq[ib] == st.seq[jb]) continue;
                            for (int u : flinks) {
                                char ou = st.seq[u];
                                for (char ch : {'C', 'U', 'A', 'G'}) {
                                    if (ch == ou || (eq.qb.hi[0] == 0 && eq.qb.hi[2] == 0 && ch == 'G')) continue;
                                    std::string c = st.seq;
                                    std::swap(c[ia], c[ja]); std::swap(c[ib], c[jb]); c[u] = ch; add(c);
                                }
                            }
                        }
                        int nl = std::min<int>(5, static_cast<int>(flinks.size()));
                        for (int ui = 0; ui < nl && static_cast<int>(cands.size()) < cap; ++ui) {
                            int u1 = flinks[ui];
                            for (int uj = ui + 1; uj < nl; ++uj) {
                                int u2 = flinks[uj];
                                for (char c1 : unp_alpha) {
                                    if (c1 == st.seq[u1]) continue;
                                    for (char c2 : unp_alpha) {
                                        if (c2 == st.seq[u2]) continue;
                                        std::string c = st.seq;
                                        std::swap(c[ia], c[ja]); c[u1] = c1; c[u2] = c2; add(c);
                                    }
                                }
                            }
                        }
                    }
                }
            };

            auto push_flanks = [&](std::vector<int>& lg, int a, int b) {
                for (int x : {a - 1, a + 1, b - 1, b + 1}) {
                    if (x >= 0 && x < n && tpt[x] < 0) lg.push_back(x);
                }
            };

            for (int mi = 0; mi < std::min<int>(deep ? 8 : 5, static_cast<int>(nb.bad_loops.size())) && static_cast<int>(cands.size()) < cap; ++mi) {
                const auto& lm = ctx.motifs[nb.bad_loops[mi]];
                std::vector<int> pg, lg;
                if (lm.i >= 0) { pg.push_back(lm.i); push_flanks(lg, lm.i, lm.j); }
                if (lm.p >= 0) { pg.push_back(lm.p); push_flanks(lg, lm.p, lm.q); }
                for (int cl : lm.child_lefts) {
                    pg.push_back(cl);
                    push_flanks(lg, cl, tpt[cl]);
                    // Also include immediate inner pair of each sibling branch (1-hop stacked inside!)
                    if (cl + 1 < tpt[cl] - 1 && tpt[cl + 1] == tpt[cl] - 1) pg.push_back(cl + 1);
                }
                for (int u : lm.flank_pos) lg.push_back(u);
                if (lm.hlen <= 6) for (int u : lm.loop_pos) lg.push_back(u);
                push_dangle_group(pg, lg);
            }
            // Also handle extra/missing pairs touching the external loop (e.g. 912112, 1005809, 749282)
            for (int dp : nb.defect_pos) {
                if (static_cast<int>(cands.size()) >= cap) break;
                std::vector<int> pg, lg;
                if (tpt[dp] < 0) lg.push_back(dp);
                else pg.push_back(std::min(dp, tpt[dp]));
                for (int rad = 1; rad <= 2; ++rad) {
                    for (int q : {dp - rad, dp + rad}) {
                        if (q < 0 || q >= n) continue;
                        if (tpt[q] < 0) lg.push_back(q);
                        else { pg.push_back(std::min(q, tpt[q])); push_flanks(lg, std::min(q, tpt[q]), std::max(q, tpt[q])); }
                    }
                }
                push_dangle_group(pg, lg);
            }

            bool imp = false;
            int zf = std::max(8, ((deep ? 48 : 24) * z_cap_scale) / ef_scale_div);
            int df = std::max(4, (deep ? 28 : 16) / ef_scale_div);
            if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, 0.85, "u1_p3b_dangle", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec_u1() >= deadline || ctx.stop_flag.load()) return false;

        // ---- P4: Coupled 2-Position Moves (pair+pair, pair+adjacent base, 2-base unpaired, donor+1base) ----
        {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = (deep && n <= 260) ? 10000 : 5000;
            cands.reserve(std::min(cap, 4096)); seen.reserve(std::min(cap, 4096));
            auto add = make_adder(cands, seen, st.seq, cap);

            int p_lim = std::min<int>(deep ? 14 : 10, static_cast<int>(nb.nb_pl.size()));
            int u_lim = std::min<int>(deep ? 16 : 12, static_cast<int>(nb.nb_u.size()));

            // P4a: All pair-pair flips + joint pair swaps + joint slack kind changes within nb_pl
            for (int a = 0; a < p_lim && static_cast<int>(cands.size()) < cap; ++a) {
                int i1 = nb.nb_pl[a], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                char a1 = st.seq[i1], b1 = st.seq[j1];
                for (int b = a + 1; b < p_lim; ++b) {
                    int i2 = nb.nb_pl[b], j2 = tpt[i2];
                    int k2 = pair_kind(st.seq[i2], st.seq[j2]);
                    char a2 = st.seq[i2], b2 = st.seq[j2];
                    for (int m = 1; m < 4; ++m) {
                        std::string c = st.seq;
                        if (m & 1) std::swap(c[i1], c[j1]);
                        if (m & 2) std::swap(c[i2], c[j2]);
                        add(c);
                    }
                    if (k1 != k2) {
                        for (int fl = 0; fl < 4; ++fl) {
                            std::string c = st.seq;
                            c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                            c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                            add(c);
                        }
                    } else if (!constr) {
                        for (int nk = 0; nk < 3; ++nk) {
                            if (nk == k1 || eq.qb.hi[nk] <= 0) continue;
                            for (int o = 0; o < 2; ++o) {
                                std::string c = st.seq;
                                c[i1] = KP[nk][o][0]; c[j1] = KP[nk][o][1];
                                c[i2] = KP[nk][o][0]; c[j2] = KP[nk][o][1];
                                add(c);
                            }
                        }
                    }
                }
            }

            // P4b: Pair (flip or slack kind change) + adjacent/flanking unpaired base edit
            for (int a = 0; a < std::min(p_lim, 12) && static_cast<int>(cands.size()) < cap; ++a) {
                int i1 = nb.nb_pl[a], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                for (int ui = 0; ui < u_lim; ++ui) {
                    int up = nb.nb_u[ui];
                    int dist_pu = std::min(std::abs(up - i1), std::abs(up - j1));
                    if (!deep && dist_pu > 5) continue;
                    char ou = st.seq[up];
                    // Orientation flip + base edit
                    if (st.seq[i1] != st.seq[j1]) {
                        for (char ch : unp_alpha) {
                            if (ch == ou) continue;
                            std::string c = st.seq;
                            std::swap(c[i1], c[j1]);
                            c[up] = ch;
                            add(c);
                        }
                    }
                    // Slack kind change + close base edit
                    if (dist_pu <= 2) {
                        for (int nk = 0; nk < 3; ++nk) {
                            if (nk == k1 || eq.qb.hi[nk] <= 0) continue;
                            if (!constr || eq.qb.kind_allowed_single(old_k_safe(k1), nk, cur_cnt)) {
                                for (int o = 0; o < 2; ++o) {
                                    for (char ch : unp_alpha) {
                                        if (ch == ou) continue;
                                        std::string c = st.seq;
                                        c[i1] = KP[nk][o][0]; c[j1] = KP[nk][o][1];
                                        c[up] = ch;
                                        add(c);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // P4c: All 2-base edits (u1, u2) inside top nb_u
            int u2_lim = std::min<int>(deep ? 16 : 12, static_cast<int>(nb.nb_u.size()));
            for (int a = 0; a < u2_lim && static_cast<int>(cands.size()) < cap; ++a) {
                int p1 = nb.nb_u[a]; char o1 = st.seq[p1];
                for (int b = a + 1; b < u2_lim; ++b) {
                    int p2 = nb.nb_u[b]; char o2 = st.seq[p2];
                    for (char c1 : unp_alpha) {
                        if (c1 == o1) continue;
                        for (char c2 : unp_alpha) {
                            if (c2 == o2) continue;
                            std::string c = st.seq; c[p1] = c1; c[p2] = c2; add(c);
                        }
                    }
                }
            }

            // P4d (bp <= 4, moderate L): Coupled donor-pair swap + 1 adjacent unpaired edit!
            if (st.bp <= 4 && n <= 450 && static_cast<int>(cands.size()) < cap) {
                int dp_lim = std::min<int>(deep ? 6 : 4, static_cast<int>(nb.nb_pl.size()));
                for (int a = 0; a < dp_lim && static_cast<int>(cands.size()) < cap; ++a) {
                    int i1 = nb.nb_pl[a], j1 = tpt[i1];
                    int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                    char a1 = st.seq[i1], b1 = st.seq[j1];
                    // Collect closest 4 unpaired bases to (i1, j1)
                    std::vector<int> near_u;
                    for (int up : nb.nb_u) {
                        if (std::min(std::abs(up - i1), std::abs(up - j1)) <= 3) near_u.push_back(up);
                        if (near_u.size() >= 4) break;
                    }
                    if (near_u.empty()) continue;
                    for (int k2 = 0; k2 < 3; ++k2) {
                        if (k2 == k1 || eq.qb.hi[k2] <= 0) continue;
                        int dl = std::min<int>(deep ? 12 : 6, static_cast<int>(nb.all_donors[k2].size()));
                        for (int di = 0; di < dl; ++di) {
                            int i2 = nb.all_donors[k2][di];
                            if (i2 == i1) continue;
                            int j2 = tpt[i2];
                            char a2 = st.seq[i2], b2 = st.seq[j2];
                            for (int fl = 0; fl < 4; ++fl) {
                                std::string base = st.seq;
                                base[i1] = (fl & 1) ? b2 : a2; base[j1] = (fl & 1) ? a2 : b2;
                                base[i2] = (fl & 2) ? b1 : a1; base[j2] = (fl & 2) ? a1 : b1;
                                for (int up : near_u) {
                                    char ou = base[up];
                                    for (char ch : unp_alpha) {
                                        if (ch == ou) continue;
                                        base[up] = ch;
                                        add(base);
                                    }
                                    base[up] = ou;
                                }
                                if (static_cast<int>(cands.size()) >= cap) break;
                            }
                            if (static_cast<int>(cands.size()) >= cap) break;
                        }
                    }
                }
            }

            bool imp = false;
            int zf = std::max(6, ((deep ? 64 : 32) * z_cap_scale) / ef_scale_div);
            int df = std::max(4, (deep ? 32 : 16) / ef_scale_div);
            if (eval_batch_u1(ctx, cands, st, best_out, deadline, zf, df, 0.85, "u1_p4_2pos", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        return false;
    };

    // Capture sideways states with bp <= cur.bp + 1 && gap <= cur.gap + 0.5 for P6 depth-3 beam polish!
    auto collect_beam_neighbors = [&](const PolisherState& src, int max_bp, double max_gap,
                                      std::vector<PolisherState>& out_nb,
                                      std::unordered_set<std::string>& seen_global) {
        std::vector<PolisherState> tmp;
        // Temporarily hook eval_batch_u1 via widened plateau_out? Even cleaner: do fast screened neighborhood directly!
        const auto& tpt = g.pt0;
        DefectNeighborhood nb = build_defect_nb(ctx, src.seq, src, 3);
        int cur_cnt[3] = {0, 0, 0};
        count_pairs(src.seq, tpt, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
        const bool constr = eq.constrained;
        const bool b_ok = !eq.qb.has_consec || check_consec_ok(src.seq, pz.con.max_consec);
        std::vector<std::string> cands;
        std::unordered_set<std::string> seen_l;
        auto addp = make_adder_pos(cands, seen_l, src.seq, 2500, b_ok);

        // 1-base edits, 1-pair flips & slack changes
        for (int pos : nb.nb_u) {
            for (char ch : unp_alpha) {
                if (ch == src.seq[pos]) continue;
                std::string c = src.seq; c[pos] = ch; addp(c, &pos, 1);
            }
        }
        for (int i : nb.nb_pl) {
            int j = tpt[i], p2[2] = {i, j};
            if (src.seq[i] != src.seq[j]) {
                std::string c = src.seq; std::swap(c[i], c[j]); addp(c, p2, 2);
            }
            int ok = pair_kind(src.seq[i], src.seq[j]);
            for (int nk = 0; nk < 3; ++nk) {
                if (nk == ok || eq.qb.hi[nk] <= 0) continue;
                if (!constr || eq.qb.kind_allowed_single(ok, nk, cur_cnt)) {
                    for (int o = 0; o < 2; ++o) {
                        std::string c = src.seq; c[i] = KP[nk][o][0]; c[j] = KP[nk][o][1]; addp(c, p2, 2);
                    }
                }
            }
        }
        // Extra-pair breakers
        std::vector<std::pair<int, int>> extras;
        std::vector<std::vector<std::pair<int, int>>> rhels;
        collect_extra_pairs(src.pred_pt, extras, rhels);
        for (const auto& ep : extras) {
            int a = ep.first, b = ep.second;
            if (tpt[a] < 0 && !pz.locked[a]) {
                for (const char* p = break_bases_for(src.seq[b]); *p; ++p) {
                    if (*p == src.seq[a]) continue;
                    std::string c = src.seq; c[a] = *p; addp(c, &a, 1);
                }
            }
            if (tpt[b] < 0 && !pz.locked[b]) {
                for (const char* p = break_bases_for(src.seq[a]); *p; ++p) {
                    if (*p == src.seq[b]) continue;
                    std::string c = src.seq; c[b] = *p; addp(c, &b, 1);
                }
            }
        }
        // Top donor swaps on top 4 defect pairs
        int p1_lim = std::min<int>(4, static_cast<int>(nb.nb_pl.size()));
        for (int pi = 0; pi < p1_lim && static_cast<int>(cands.size()) < 2500; ++pi) {
            int i1 = nb.nb_pl[pi], j1 = tpt[i1], k1 = pair_kind(src.seq[i1], src.seq[j1]);
            char a1 = src.seq[i1], b1 = src.seq[j1];
            for (int k2 = 0; k2 < 3; ++k2) {
                if (k2 == k1 || eq.qb.hi[k2] <= 0) continue;
                int dl = std::min<int>(12, static_cast<int>(nb.all_donors[k2].size()));
                for (int di = 0; di < dl; ++di) {
                    int i2 = nb.all_donors[k2][di];
                    if (i2 == i1) continue;
                    int j2 = tpt[i2], p4[4] = {i1, j1, i2, j2};
                    char a2 = src.seq[i2], b2 = src.seq[j2];
                    for (int fl = 0; fl < 4; ++fl) {
                        std::string c = src.seq;
                        c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                        c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                        addp(c, p4, 4);
                    }
                }
            }
        }
        // Screen against rivals & fold top candidates matching bp <= max_bp, gap <= max_gap
        struct Sc { double gp; double et; std::string s; };
        std::vector<Sc> q;
        for (auto& s : cands) {
            if (seen_global.count(s) || ctx.folded_seen.count(s)) continue;
            double gp = 1e9, et = 1e9;
            if (!ctx.screen(s, max_gap + 0.05, gp, et)) continue;
            q.push_back({gp, et, std::move(s)});
        }
        std::sort(q.begin(), q.end(), [](const Sc& a, const Sc& b) {
            if (std::fabs(a.gp - b.gp) > 1e-4) return a.gp < b.gp;
            return a.et < b.et;
        });
        int folded = 0;
        int fold_cap = (n <= 260) ? 20 : 12;
        for (const auto& sc : q) {
            if (folded >= fold_cap || now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
            if (ctx.folded_seen.count(sc.s)) continue;
            ctx.remember_folded(sc.s);
            PolisherState ps;
            if (!ctx.fold_eval(sc.s, ps, "u1_p6_beam")) continue;
            ++folded;
            if (ps.solved) {
                best_out = ps;
                out_nb.push_back(ps);
                return;
            }
            if (ctx.better(ps, best_out)) best_out = ps;
            if (ps.tviol <= src.tviol && ps.bp <= max_bp && ps.gap <= max_gap + 1e-5) {
                if (seen_global.insert(ps.seq).second) out_nb.push_back(std::move(ps));
            }
        }
    };

    // Main polish descent loop
    for (int rnd = 0; rnd < max_rounds && now_sec_u1() < deadline && !ctx.stop_flag.load(); ++rnd) {
        bool deep = (cur.bp <= 5 && n <= 450) || (rnd == 0 && allow_plateau_escape && cur.bp <= 8);
        std::vector<PolisherState> plateau;
        bool imp = false;
        if (run_sweeps(cur, deep, allow_plateau_escape ? &plateau : nullptr, imp)) {
            return true;
        }
        if (imp) {
            if (cur.bp > 12) break;
            continue;
        }
        // P5: 2-step plateau escape from top distinct bp<=cur.bp+2 low-gap sideways neighbors
        if (!allow_plateau_escape || cur.bp > 8 || now_sec_u1() >= deadline) break;
        bool escaped = false;
        if (!plateau.empty()) {
            std::sort(plateau.begin(), plateau.end(), [&](const PolisherState& a, const PolisherState& b) {
                if (a.bp != b.bp) return a.bp < b.bp;
                if (std::fabs(a.gap - b.gap) > 1e-5) return a.gap < b.gap;
                return a.et < b.et;
            });
            std::unordered_set<std::string> seen_p;
            int tried_p = 0;
            int max_plat = (cur.bp <= 3 && n <= 450) ? 8 : (ctx.is_ef && n > 600 ? 4 : 6);
            for (auto& ps : plateau) {
                if (tried_p >= max_plat || now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
                if (!seen_p.insert(ps.seq).second) continue;
                ++tried_p;
                PolisherState sub = ps;
                bool sub_imp = false;
                std::vector<PolisherState> plat2;
                if (run_sweeps(sub, false, (cur.bp <= 4 && n <= 450) ? &plat2 : nullptr, sub_imp, /*lean_beam=*/(!ctx.is_ef && cur.bp > 2))) {
                    cur = sub;
                    return true;
                }
                if (ctx.better(sub, cur)) {
                    cur = sub;
                    escaped = true;
                    break;
                }
                if (cur.bp <= 4 && n <= 450 && !plat2.empty() && now_sec_u1() < deadline) {
                    std::sort(plat2.begin(), plat2.end(), [&](const PolisherState& a, const PolisherState& b) {
                        if (a.bp != b.bp) return a.bp < b.bp;
                        if (std::fabs(a.gap - b.gap) > 1e-5) return a.gap < b.gap;
                        return a.et < b.et;
                    });
                    int tried2 = 0;
                    for (auto& ps2 : plat2) {
                        if (tried2 >= 3 || now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
                        if (!seen_p.insert(ps2.seq).second) continue;
                        ++tried2;
                        PolisherState sub2 = ps2;
                        bool sub2_imp = false;
                        if (run_sweeps(sub2, false, nullptr, sub2_imp, /*lean_beam=*/true)) { cur = sub2; return true; }
                        if (ctx.better(sub2, cur)) { cur = sub2; escaped = true; break; }
                    }
                    if (escaped) break;
                }
            }
        }
        if (escaped) continue;

        // P6: Depth-3 sideways beam polish on bp = 1..5 (expand top K=8 states with bp <= cur.bp + 1, gap <= cur.gap + 0.5)
        if (cur.bp >= 1 && cur.bp <= 5 && now_sec_u1() < deadline && !ctx.stop_flag.load()) {
            const int max_bp_beam = cur.bp + 1;
            const double max_gap_beam = cur.gap + 0.5;
            const size_t BEAM_K = 8;
            std::unordered_set<std::string> seen_beam;
            seen_beam.insert(cur.seq);
            std::vector<PolisherState> frontier = {cur};
            for (const auto& ps : plateau) {
                if (ps.tviol <= cur.tviol && ps.bp <= max_bp_beam && ps.gap <= max_gap_beam + 1e-5) {
                    if (seen_beam.insert(ps.seq).second) frontier.push_back(ps);
                }
            }
            for (int depth = 1; depth <= 3 && !frontier.empty() && now_sec_u1() < deadline && !ctx.stop_flag.load(); ++depth) {
                std::sort(frontier.begin(), frontier.end(), [](const PolisherState& a, const PolisherState& b) {
                    if (a.tviol != b.tviol) return a.tviol < b.tviol;
                    if (a.bp != b.bp) return a.bp < b.bp;
                    if (std::fabs(a.gap - b.gap) > 1e-5) return a.gap < b.gap;
                    return a.et < b.et;
                });
                if (frontier.size() > BEAM_K) frontier.resize(BEAM_K);
                std::vector<PolisherState> next_f;
                for (auto& bs : frontier) {
                    if (now_sec_u1() >= deadline || ctx.stop_flag.load()) break;
                    PolisherState bwork = bs;
                    bool b_imp = false;
                    if (depth >= 2 && run_sweeps(bwork, false, nullptr, b_imp, /*lean_beam=*/true)) {
                        cur = bwork;
                        return true;
                    }
                    if (ctx.better(bwork, cur)) {
                        cur = bwork;
                        escaped = true;
                        break;
                    }
                    if (depth < 3) {
                        collect_beam_neighbors(bwork, max_bp_beam, max_gap_beam, next_f, seen_beam);
                        if (best_out.solved) {
                            cur = best_out;
                            return true;
                        }
                        for (const auto& nf : next_f) {
                            if (ctx.better(nf, cur)) {
                                cur = nf;
                                escaped = true;
                                break;
                            }
                        }
                        if (escaped) break;
                    }
                }
                if (escaped) break;
                frontier = std::move(next_f);
            }
        }
        if (!escaped) break;
    }
    return best_out.solved;
}

}  // namespace u1
}  // namespace rnanvil
