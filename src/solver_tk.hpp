#pragma once
#include "engine_hub.hpp"
#include "puzzle.hpp"
#include "solver_mfe.hpp"
#include "solver_openings.hpp"
#include "solver_single_v2.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <unordered_set>
#include <vector>

namespace rnanvil {

// Upgraded Codex-harvested posterior-margin ascent + quota-preserving swaps +
// hard-constraint SA + local mutation polish for EternaFoldThreshknot (crossing-stem / PK).
inline void solve_tk_worker(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                            double deadline, std::atomic<bool>& stop_flag,
                            int worker_id, int seed, SolveOutcome& out) {
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL +
                        static_cast<uint64_t>(worker_id) * 2654435761ULL + 7);
    double t_start_wasm = now_sec();
    const int n = pz.n;
    const auto& tpt = pz.states[0].target_pt;
    const double theta = 0.15;

    EternaFoldParams::PFWS<double> pf64;

    QuotaBounds qb = QuotaBounds::build(pz, g);
    bool constrained = has_single_constraints(pz);
    std::vector<double> pair_need_w, pair_donor_w;
    build_pair_leverage(pz, g, pair_need_w, pair_donor_w);

    static const char* P6[6] = {"GC", "CG", "AU", "UA", "GU", "UG"};
    auto pair_kind_of_idx = [](int pk) { return (pk < 2) ? 0 : (pk < 4 ? 1 : 2); };

    // Legal pair options respecting base locks
    std::vector<std::vector<int>> pair_opts(n);
    std::vector<int> free_pl, half_pl, all_mut_pl, free_u;
    for (const auto& pr : g.pairs_0) {
        int i = pr.first, j = pr.second;
        for (int pk = 0; pk < 6; ++pk) {
            if ((!pz.locked[i] || pz.begin_seq[i] == P6[pk][0]) &&
                (!pz.locked[j] || pz.begin_seq[j] == P6[pk][1])) {
                pair_opts[i].push_back(pk);
            }
        }
        if (!pz.locked[i] && !pz.locked[j]) {
            free_pl.push_back(i);
            all_mut_pl.push_back(i);
        } else if (pz.locked[i] != pz.locked[j] && pair_opts[i].size() > 1) {
            half_pl.push_back(i);
            all_mut_pl.push_back(i);
        }
    }
    for (int u : g.unpaired_0) if (!pz.locked[u]) free_u.push_back(u);

    // Target pair-count helper
    auto pair_idx_of = [&](char a, char b) -> int {
        for (int pk = 0; pk < 6; ++pk) if (P6[pk][0] == a && P6[pk][1] == b) return pk;
        return -1;
    };

    struct TKScore {
        bool solved = false;
        bool exact64 = false;
        int cviol = 999999;
        int tviol = 999999;
        int bp = 999999;
        int missing = 0;
        int extra = 0;
        double minp = 0.0;
        double loss = 1e9;
        double cost = 1e9;
        std::vector<int> ppt;
        std::vector<int> focus;      // vote-weighted problem bases (opt.cpp)
        std::vector<int> issues;     // unique issue positions (polish.cpp)
        std::vector<int> bad_pl;
        std::vector<int> bad_u;
        std::vector<int> bad_s;
        std::vector<std::string> reasons;
    };

    // Fast sorted-row posterior lookup helper (bpps from posteriors_impl are sorted by (i, j))
    std::vector<int> row_start(n + 2, 0), row_end(n + 2, 0);
    std::vector<double> t_prob(n, 0.0);

    auto eval_seq = [&](const std::string& s, bool /*force_double*/ = true, double aim = 0.185) -> TKScore {
        TKScore r;
        std::vector<std::tuple<int, int, double>> bpps;
        // Fast FTZ-guarded double scaled DP is equal-or-faster than float on AVX2/AVX-512
        // (avoids float retries & rounding drift near theta=0.15) with automatic log-space fallback.
        hub.ef.posteriors_impl<double>(s, bpps, pf64, 1e-5, 1e-13);
        r.exact64 = true;
        r.ppt = threshknot_pt(bpps, n, theta, 3, 2);
        r.bp = bp_distance(tpt, r.ppt);
        r.cviol = constraint_violation_count(pz, s, r.ppt);
        r.tviol = target_comp_viol(pz, g, s);

        // Build row offsets for O(log deg) neighbor probability queries (for lone-pair stacking check)
        std::fill(row_start.begin(), row_start.end(), 0);
        std::fill(row_end.begin(), row_end.end(), 0);
        int m = static_cast<int>(bpps.size());
        for (int idx = 0; idx < m; ++idx) {
            int i1 = std::get<0>(bpps[idx]);
            if (row_end[i1] == 0) row_start[i1] = idx;
            row_end[i1] = idx + 1;
        }
        auto lookup_p = [&](int i0, int j0) -> double {
            if (i0 < 0 || j0 >= n || i0 + 4 > j0) return 0.0;
            int i1 = i0 + 1, j1 = j0 + 1;
            int lo = row_start[i1], hi = row_end[i1];
            while (lo < hi) {
                int mid = (lo + hi) >> 1;
                int mj = std::get<1>(bpps[mid]);
                if (mj < j1) lo = mid + 1;
                else if (mj > j1) hi = mid;
                else return std::get<2>(bpps[mid]);
            }
            return 0.0;
        };

        std::fill(t_prob.begin(), t_prob.end(), 0.0);
        for (const auto& t : bpps) {
            int i = std::get<0>(t) - 1, j = std::get<1>(t) - 1;
            if (tpt[i] == j) {
                double p = std::get<2>(t);
                t_prob[i] = t_prob[j] = p;
            }
        }

        auto add_vote = [&](int pos, int w) {
            if (pos < 0 || pos >= n) return;
            for (int q = 0; q < w; ++q) r.focus.push_back(pos);
        };

        double loss = 0.0;
        r.minp = 1.0;
        std::vector<char> is_issue(n, 0);

        // 1. Target pair log-barrier + threshold margin + missing penalty (Codex opt.cpp/ref3.cpp)
        for (const auto& pr : g.pairs_0) {
            int i = pr.first, j = pr.second;
            double p = t_prob[i];
            if (p < r.minp) r.minp = p;
            double lb = std::max(0.0, std::log(aim / std::max(p, 1e-12)));
            loss += lb * (0.35 + std::min(1.0, 0.8 * lb)) + 0.019 * std::max(0.0, 0.65 - p);
            if (p < 0.175) loss += 4.0 * (0.175 - p);
            bool miss = (r.ppt[i] != j);
            if (miss) {
                ++r.missing;
                loss += 0.28;
                add_vote(i, 4);
                add_vote(j, 3);
                is_issue[i] = is_issue[j] = 1;
            } else if (p < aim) {
                add_vote(i, 1);
                add_vote(j, 1);
                if (p < 0.165) is_issue[i] = is_issue[j] = 1;
            }
        }

        // 2. Pair-specific competing/extra rival penalty (Codex opt.cpp/polish.cpp)
        // Only penalizes unpaired-unpaired rivals heavily if they are stacked (min_len_helix = 2)!
        for (const auto& t : bpps) {
            int i = std::get<0>(t) - 1, j = std::get<1>(t) - 1;
            if (tpt[i] == j) continue;
            double p = std::get<2>(t);
            if (p < 0.085) continue;
            bool extra = (r.ppt[i] == j);
            if (extra) {
                ++r.extra;
                loss += 0.42;
                add_vote(i, 4);
                add_vote(j, 4);
                is_issue[i] = is_issue[j] = 1;
            }
            double fmax = std::max(t_prob[i], t_prob[j]);
            if (extra || p > fmax - 0.08) {
                bool ext = (i > 0 && j + 1 < n && tpt[i - 1] == j + 1) ||
                           (i + 1 < n && j > 0 && tpt[i + 1] == j - 1);
                double bad = 1.0;
                if (!ext && tpt[i] < 0 && tpt[j] < 0) {
                    double near = std::max(lookup_p(i - 1, j + 1), lookup_p(i + 1, j - 1));
                    bad = (near > 0.11) ? 0.65 : 0.05;
                }
                double pen = std::max(0.0, p - std::max(0.105, fmax - 0.08));
                if (pen > 0.0) {
                    loss += bad * pen * (extra ? 5.5 : 1.4);
                    if (bad > 0.1 && pen > 0.01) {
                        add_vote(i, 1);
                        add_vote(j, 1);
                        if (extra || pen > 0.03) is_issue[i] = is_issue[j] = 1;
                    }
                }
            }
        }

        // Collect neighborhoods around issue positions
        std::set<int> pl, up, st;
        for (int i = 0; i < n; ++i) {
            if (!is_issue[i]) continue;
            r.issues.push_back(i);
            for (int q = std::max(0, i - 3); q <= std::min(n - 1, i + 3); ++q) {
                if (pz.locked[q]) continue;
                if (tpt[q] < 0) up.insert(q);
                else {
                    int l = std::min(q, tpt[q]), rr = std::max(q, tpt[q]);
                    if (!pz.locked[l] && !pz.locked[rr]) pl.insert(l);
                    else if (pz.locked[l] != pz.locked[rr] && pair_opts[l].size() > 1) pl.insert(l);
                    if (g.pair_to_stem[l] >= 0) st.insert(g.pair_to_stem[l]);
                }
            }
        }
        r.bad_pl.assign(pl.begin(), pl.end());
        r.bad_u.assign(up.begin(), up.end());
        r.bad_s.assign(st.begin(), st.end());

        double seq_pen = 0.0;
        if (!constrained && r.bp > 0) {
            double sc = std::min(1.0, r.bp / 6.0);
            for (int u : free_u) if (s[u] != 'A') seq_pen += 0.008 * sc;
        } else if (qb.hi[0] <= 5 && qb.lo[2] >= 6 && r.bp > 0) {
            for (int u : free_u) if (s[u] == 'G' || s[u] == 'C') seq_pen += 0.015;
        }

        r.loss = loss;
        r.cost = loss + 0.05 * r.bp + 2.5 * r.cviol + 2.5 * r.tviol + seq_pen;
        r.solved = (r.bp == 0 && r.cviol == 0);
        if (!r.solved) {
            if (r.bp > 0) r.reasons.push_back("SHAPE,0: pred != target");
            if (r.cviol > 0) r.reasons.push_back("CONSTRAINT_VIOL");
        }
        return r;
    };

    auto tk_better = [](const TKScore& a, const TKScore& b) {
        if (a.solved != b.solved) return a.solved;
        if (a.cviol != b.cviol) return a.cviol < b.cviol;
        if (a.bp != b.bp) return a.bp < b.bp;
        return a.loss < b.loss - 1e-6;
    };

    // Crossing-aware purine-on-one-arm opening + quota respect
    auto make_crossing_opening = [&](int variant) -> std::string {
        std::string s = make_quota_opening(pz, g, rng, variant);
        if (variant % 3 == 0 && !g.stems.empty()) {
            for (size_t sid = 0; sid < g.stems.size(); ++sid) {
                bool pur_left = ((sid + variant) % 2 == 0);
                for (const auto& pr : g.stems[sid].pairs) {
                    if (pz.locked[pr.first] || pz.locked[pr.second]) continue;
                    char a = s[pr.first];
                    bool is_pur = (a == 'G' || a == 'A');
                    if (is_pur != pur_left) std::swap(s[pr.first], s[pr.second]);
                }
            }
        }
        return s;
    };

    // Verify with exact double first, then stock contrafold subprocess (0% FP guarantee!)
    auto verify_solved = [&](const std::string& s, TKScore& r, const char* stage) -> bool {
        if (!r.exact64) {
            TKScore r64 = eval_seq(s, /*force_double=*/true, 0.185);
            ++out.evals;
            if (!r64.solved) {
                r = std::move(r64);
                return false;
            }
            r = std::move(r64);
        }
        EvalResult cert = hub.evaluate(pz, s, /*use_external_cf=*/true);
        if (cert.solved) {
            stop_flag.store(true);
            out.solved = true; out.seq = s; out.bp = 0; out.gap = 0.0; out.stage = stage;
            out.reasons.clear();
            return true;
        }
        r.solved = false;
        r.bp = cert.bp;
        r.reasons = cert.reasons;
        return false;
    };

    // One atomic mutation targeting position pos (returns true if changed)
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    auto mutate_at = [&](std::string& cand, int pos, const TKScore& cr, int t_cnt[3], int cur_tviol, int force_kind = -1) -> bool {
        if (pos < 0 || pos >= n) return false;
        if (tpt[pos] >= 0) {
            int i = std::min(pos, tpt[pos]), j = tpt[i];
            const auto& opts = pair_opts[i];
            if (opts.size() < 2) return false;
            int cur_pk = pair_idx_of(cand[i], cand[j]);
            int old_k = pair_kind(cand[i], cand[j]);
            if (force_kind == -2) {
                // pure orientation flip
                if (!pz.locked[i] && !pz.locked[j] && cand[i] != cand[j]) {
                    std::swap(cand[i], cand[j]);
                    return true;
                }
                return false;
            }
            std::vector<int> legal;
            for (int pk : opts) {
                if (pk == cur_pk) continue;
                int nk = pair_kind_of_idx(pk);
                if (force_kind >= 0 && nk != force_kind) continue;
                if (!constrained || cur_tviol > 0 || qb.kind_allowed_single(old_k, nk, t_cnt)) {
                    legal.push_back(pk);
                }
            }
            if (legal.empty()) return false;
            // Slightly prefer avoiding GU unless forced/needed
            int pick_pk = legal[std::uniform_int_distribution<int>(0, static_cast<int>(legal.size()) - 1)(rng)];
            if (force_kind < 0 && pair_kind_of_idx(pick_pk) == 2 && legal.size() > 1 && uni(rng) < 0.55) {
                pick_pk = legal[std::uniform_int_distribution<int>(0, static_cast<int>(legal.size()) - 1)(rng)];
            }
            int nk = pair_kind_of_idx(pick_pk);
            if (old_k >= 0) --t_cnt[old_k];
            ++t_cnt[nk];
            cand[i] = P6[pick_pk][0]; cand[j] = P6[pick_pk][1];
            return true;
        }
        if (pz.locked[pos]) return false;
        char old = cand[pos];
        char nb = old;
        if (cr.ppt[pos] >= 0 && uni(rng) < 0.78) {
            nb = mismatch_base_for(cand[cr.ppt[pos]], rng);
            if (qb.hi[0] == 0 && nb == 'C') nb = 'A';
        } else {
            nb = qb.sample_unpaired(rng, !constrained || (qb.hi[0] <= 5 && qb.lo[2] >= 6));
        }
        if (nb == old) {
            static const char B[4] = {'A', 'C', 'G', 'U'};
            nb = B[std::uniform_int_distribution<int>(0, 3)(rng)];
        }
        if (nb == old) return false;
        cand[pos] = nb;
        return true;
    };

    // Deterministic local mutation polish adapted from Codex's polish.cpp
    std::unordered_set<std::string> polish_seen;
    auto local_polish = [&](std::string& cur, TKScore& cur_r, std::string& best_seq, TKScore& best_r,
                            double r_end, int max_rounds, int max_evals_per_call) -> bool {
        int used_ev = 0;
        int rad = (n <= 350) ? 4 : 2;
        for (int rnd = 0; rnd < max_rounds && cur_r.bp > 0 && used_ev < max_evals_per_call; ++rnd) {
            if (now_sec() >= r_end || stop_flag.load()) return false;
            std::set<int> pos_set;
            for (int x : cur_r.issues) {
                for (int d = -rad; d <= rad; ++d) {
                    int p = x + d;
                    if (p >= 0 && p < n && !pz.locked[p]) pos_set.insert(p);
                }
            }
            if (pos_set.empty()) break;
            std::vector<int> pos_list(pos_set.begin(), pos_set.end());
            std::shuffle(pos_list.begin(), pos_list.end(), rng);

            bool improved = false;
            int cur_cnt[3] = {0, 0, 0};
            count_pairs(cur, tpt, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
            int cur_tv = cur_r.tviol;
            if (polish_seen.size() > 4096) polish_seen.clear();
            polish_seen.insert(cur);

            auto try_c = [&](const std::string& c, const char* stg) -> int {
                if (c == cur || used_ev >= max_evals_per_call || now_sec() >= r_end || stop_flag.load()) return 0;
                if (target_comp_viol(pz, g, c) > cur_tv) return 0;
                if (!polish_seen.insert(c).second) return 0;
                TKScore ce = eval_seq(c, /*force_double=*/(cur_r.bp <= 2), 0.175);
                ++out.evals; ++used_ev;
                if (ce.solved && verify_solved(c, ce, stg)) return 2;
                if (tk_better(ce, best_r)) { best_seq = c; best_r = ce; }
                if (tk_better(ce, cur_r)) {
                    cur = c; cur_r = ce;
                    return 1;
                }
                return 0;
            };

            // 1. All single-site legal pair edits & unpaired base edits around issues
            std::set<int> seen_p;
            for (int pos : pos_list) {
                if (used_ev >= max_evals_per_call || now_sec() >= r_end || stop_flag.load()) return false;
                if (tpt[pos] >= 0) {
                    int i = std::min(pos, tpt[pos]), j = tpt[i];
                    if (!seen_p.insert(i).second) continue;
                    int old_k = pair_kind(cur[i], cur[j]);
                    for (int pk : pair_opts[i]) {
                        int nk = pair_kind_of_idx(pk);
                        if (cur[i] == P6[pk][0] && cur[j] == P6[pk][1]) continue;
                        if (constrained && cur_tv == 0 && !qb.kind_allowed_single(old_k, nk, cur_cnt)) continue;
                        std::string c = cur; c[i] = P6[pk][0]; c[j] = P6[pk][1];
                        int rc = try_c(c, "tk_polish_pair");
                        if (rc == 2) return true;
                        if (rc == 1) { improved = true; break; }
                    }
                } else {
                    for (char nb : {'A', 'C', 'G', 'U'}) {
                        if (nb == cur[pos]) continue;
                        std::string c = cur; c[pos] = nb;
                        int rc = try_c(c, "tk_polish_loop");
                        if (rc == 2) return true;
                        if (rc == 1) { improved = true; break; }
                    }
                }
                if (improved) break;
            }
            if (improved) continue;

            // 2. Quota-preserving 2-pair swaps (all 4 orientations) from donor stems to issue pairs!
            if (cur_r.bp <= 8 && free_pl.size() >= 2 && !cur_r.bad_pl.empty()) {
                std::vector<int> donors[3];
                for (int k = 0; k < 3; ++k) {
                    std::vector<std::pair<double, int>> ds;
                    for (int d : free_pl) {
                        if (pair_kind(cur[d], cur[tpt[d]]) != k) continue;
                        double w = pair_donor_w[d] / (0.6 + ((cur_r.ppt[d] != tpt[d]) ? 3.0 : 0.0));
                        ds.push_back({-w, d});
                    }
                    std::sort(ds.begin(), ds.end());
                    int lim = (cur_r.bp <= 3 && free_pl.size() <= 90) ? static_cast<int>(ds.size()) : std::min<int>(12, static_cast<int>(ds.size()));
                    for (int idx = 0; idx < lim; ++idx) donors[k].push_back(ds[idx].second);
                }
                for (int i1 : cur_r.bad_pl) {
                    if (pz.locked[i1] || pz.locked[tpt[i1]]) continue;
                    int j1 = tpt[i1], k1 = pair_kind(cur[i1], cur[j1]);
                    if (k1 < 0) continue;
                    for (int k2 = 0; k2 < 3; ++k2) {
                        if (k2 == k1) continue;
                        for (int i2 : donors[k2]) {
                            if (i2 == i1) continue;
                            int j2 = tpt[i2];
                            char a1 = cur[i1], b1 = cur[j1], a2 = cur[i2], b2 = cur[j2];
                            for (int fl = 0; fl < 4; ++fl) {
                                std::string c = cur;
                                c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                                c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                                int rc = try_c(c, "tk_polish_swap");
                                if (rc == 2) return true;
                                if (rc == 1) { improved = true; break; }
                            }
                            if (improved || used_ev >= max_evals_per_call) break;
                        }
                        if (improved || used_ev >= max_evals_per_call) break;
                    }
                    if (improved || used_ev >= max_evals_per_call) break;
                }
            }
            if (!improved && cur_r.bp <= 4 && !cur_r.issues.empty() && used_ev < max_evals_per_call) {
                // 3. Targeted 2-move simultaneous perturbation near issues (breaks bp=1..4 deadlocks)
                int tries_2 = std::min(48, max_evals_per_call - used_ev);
                for (int q = 0; q < tries_2; ++q) {
                    if (now_sec() >= r_end || stop_flag.load()) return false;
                    std::string c = cur;
                    int t_c[3] = {cur_cnt[0], cur_cnt[1], cur_cnt[2]};
                    int p1 = cur_r.issues[std::uniform_int_distribution<int>(0, static_cast<int>(cur_r.issues.size()) - 1)(rng)];
                    p1 = std::max(0, std::min(n - 1, p1 + std::uniform_int_distribution<int>(-3, 3)(rng)));
                    int p2 = cur_r.issues[std::uniform_int_distribution<int>(0, static_cast<int>(cur_r.issues.size()) - 1)(rng)];
                    p2 = std::max(0, std::min(n - 1, p2 + std::uniform_int_distribution<int>(-5, 5)(rng)));
                    bool ch = mutate_at(c, p1, cur_r, t_c, cur_tv, -1);
                    ch |= mutate_at(c, p2, cur_r, t_c, cur_tv, -1);
                    if (!ch) continue;
                    int rc = try_c(c, "tk_polish_2opt");
                    if (rc == 2) return true;
                    if (rc == 1) { improved = true; break; }
                }
            }
            if (!improved) break;
        }
        return false;
    };

    std::string best_seq;
    TKScore best_r;
    bool has_best = false;

    int restart = 0;
    while (now_sec() < deadline && !stop_flag.load()) {
        double aim = (restart % 3 == 0) ? 0.185 : ((restart % 3 == 1) ? 0.215 : 0.168);
        std::string cur = (restart > 0 && has_best && (restart % 3 == 1))
            ? best_seq
            : make_crossing_opening(worker_id + restart);
        TKScore cur_r = eval_seq(cur, /*force_double=*/(n > 960), aim);
        ++out.evals;

        if (cur_r.solved && verify_solved(cur, cur_r, "tk_opening")) return;
        if (!has_best || tk_better(cur_r, best_r)) {
            has_best = true; best_seq = cur; best_r = cur_r;
            emit_wasm_progress(out.evals, best_r.bp, 0.0, t_start_wasm, "tk_opening", best_seq, true);
        }

        double r_end = std::min(deadline, now_sec() + (n >= 900 ? 120.0 : (n >= 350 ? 55.0 : 35.0)));
        int max_steps = (n >= 900) ? 300 : (n >= 400 ? 900 : 2200);
        int max_stale = (n >= 900) ? 160 : 360;
        int stale = 0;
        int best_r_bp = cur_r.bp;
        double t0 = (cur_r.bp <= 10) ? 0.18 : 0.36;

        int cur_tviol = cur_r.tviol;
        bool tight_quota = (pz.con.max_gc >= 0 && (pz.con.min_gu + pz.con.min_au + pz.con.max_gc) >= static_cast<int>(g.pairs_0.size()));

        for (int step = 0; step < max_steps && now_sec() < r_end && !stop_flag.load() && stale < max_stale; ++step) {
            double frac = static_cast<double>(step) / std::max(1, max_steps);
            double temp = std::max(0.015, t0 * std::pow(0.035, frac) * (1.0 + 0.42 * std::sin(27.0 * frac)));

            std::string cand = cur;
            int t_cnt[3] = {0, 0, 0};
            count_pairs(cur, tpt, t_cnt[0], t_cnt[1], t_cnt[2]);
            double u = uni(rng);
            bool focused = (!cur_r.focus.empty() && u < 0.78);
            bool changed = false;

            if (u < 0.24 && !free_pl.empty()) {
                // Orientation flip on bad or free pair
                const auto& pool = (focused && !cur_r.bad_pl.empty()) ? cur_r.bad_pl : free_pl;
                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                if (!pz.locked[i] && !pz.locked[tpt[i]] && cand[i] != cand[tpt[i]]) {
                    std::swap(cand[i], cand[tpt[i]]);
                    changed = true;
                }
            } else if (u < (tight_quota ? 0.62 : 0.46) && free_pl.size() >= 2) {
                // Leverage-weighted quota-preserving 2-pair swap (with random orientation flips!)
                const auto& pool = (focused && !cur_r.bad_pl.empty()) ? cur_r.bad_pl : free_pl;
                int i1 = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                if (!pz.locked[i1] && !pz.locked[tpt[i1]]) {
                    int k1 = pair_kind(cand[i1], cand[tpt[i1]]);
                    int best_d = -1; double best_dw = -1.0;
                    for (int rep = 0; rep < 8; ++rep) {
                        int d = free_pl[std::uniform_int_distribution<int>(0, static_cast<int>(free_pl.size()) - 1)(rng)];
                        if (d == i1) continue;
                        int kd = pair_kind(cand[d], cand[tpt[d]]);
                        if (kd == k1) continue;
                        double dw = (pair_donor_w[d] + 0.1) / (0.6 + ((cur_r.ppt[d] != tpt[d]) ? 2.0 : 0.0));
                        if (cur_r.ppt[i1] != tpt[i1] && kd == 0 && k1 != 0) dw *= 2.2;
                        dw *= (0.5 + uni(rng));
                        if (dw > best_dw) { best_dw = dw; best_d = d; }
                    }
                    if (best_d >= 0) {
                        int j1 = tpt[i1], j2 = tpt[best_d];
                        char a1 = cand[i1], b1 = cand[j1], a2 = cand[best_d], b2 = cand[j2];
                        bool f1 = (uni(rng) < 0.5), f2 = (uni(rng) < 0.5);
                        cand[i1] = f1 ? b2 : a2; cand[j1] = f1 ? a2 : b2;
                        cand[best_d] = f2 ? b1 : a1; cand[j2] = f2 ? a1 : b1;
                        changed = true;
                    }
                }
            } else if (u < 0.68 && !g.stems.empty()) {
                // Whole-stem orientation flip OR sub-helix cluster mutation (2-3 adjacent pairs)
                int sid = (focused && !cur_r.bad_s.empty())
                    ? cur_r.bad_s[std::uniform_int_distribution<int>(0, static_cast<int>(cur_r.bad_s.size()) - 1)(rng)]
                    : std::uniform_int_distribution<int>(0, static_cast<int>(g.stems.size()) - 1)(rng);
                const auto& st = g.stems[sid];
                if (uni(rng) < 0.55) {
                    for (const auto& pr : st.pairs) {
                        if (!pz.locked[pr.first] && !pz.locked[pr.second] && cand[pr.first] != cand[pr.second]) {
                            std::swap(cand[pr.first], cand[pr.second]);
                            changed = true;
                        }
                    }
                } else {
                    int slen = static_cast<int>(st.pairs.size());
                    int start_k = std::uniform_int_distribution<int>(0, std::max(0, slen - 1))(rng);
                    int cnt = 1 + std::uniform_int_distribution<int>(0, std::min(2, slen - 1))(rng);
                    for (int w = 0; w < cnt; ++w) {
                        int idx = (start_k + w) % slen;
                        changed |= mutate_at(cand, st.pairs[idx].first, cur_r, t_cnt, cur_tviol, -1);
                    }
                }
            } else if (u < 0.80 && !half_pl.empty()) {
                // Half-locked wobble toggle
                int i = half_pl[std::uniform_int_distribution<int>(0, static_cast<int>(half_pl.size()) - 1)(rng)];
                changed = mutate_at(cand, i, cur_r, t_cnt, cur_tviol, -1);
            } else {
                // Focus-weighted vote + multi-scale radius mutation (opt.cpp/global.cpp)
                int n_mut = 1 + (uni(rng) < 0.22 ? 1 : 0) + (uni(rng) < 0.06 ? 1 : 0);
                for (int mm = 0; mm < n_mut; ++mm) {
                    int pos = (!cur_r.focus.empty() && uni(rng) < 0.72)
                        ? cur_r.focus[std::uniform_int_distribution<int>(0, static_cast<int>(cur_r.focus.size()) - 1)(rng)]
                        : std::uniform_int_distribution<int>(0, n - 1)(rng);
                    double ru = uni(rng);
                    if (ru >= 0.45) {
                        int rad = (ru < 0.72) ? 2 : ((ru < 0.90) ? 5 : 12);
                        pos += std::uniform_int_distribution<int>(-rad, rad)(rng);
                    }
                    if (pos >= 0 && pos < n) changed |= mutate_at(cand, pos, cur_r, t_cnt, cur_tviol, -1);
                }
            }

            if (!changed || cand == cur || target_comp_viol(pz, g, cand) > cur_tviol) {
                ++stale; continue;
            }

            TKScore cr = eval_seq(cand, /*force_double=*/(n > 960), aim);
            ++out.evals;

            if (cr.solved && verify_solved(cand, cr, "tk_ascent")) return;

            bool accept = tk_better(cr, cur_r);
            if (!accept) {
                double dc = cr.cost - cur_r.cost;
                if (dc <= 0.0 || uni(rng) < std::exp(-dc / temp)) accept = true;
            }
            if (tk_better(cr, best_r)) {
                best_seq = cand; best_r = cr; stale = 0;
                emit_wasm_progress(out.evals, best_r.bp, 0.0, t_start_wasm, "tk_ascent", best_seq, false);
            } else {
                ++stale;
                emit_wasm_progress(out.evals, best_r.bp, 0.0, t_start_wasm, "tk_ascent", best_seq, false);
            }
            if (accept) {
                cur = cand; cur_r = cr; cur_tviol = cur_r.tviol;
            }

            // Trigger deterministic local polish when close (bp <= 10) or fresh low bp
            bool fresh_low = (cur_r.bp > 0 && cur_r.bp < best_r_bp && cur_r.bp <= 10);
            if (fresh_low) best_r_bp = cur_r.bp;
            if (cur_r.bp > 0 && ((fresh_low && cur_r.bp <= 6) || (cur_r.bp <= 10 && stale > 0 && stale % 36 == 0))) {
                int ev_cap = (n >= 600) ? 45 : (cur_r.bp <= 4 ? 140 : 80);
                if (local_polish(cur, cur_r, best_seq, best_r, r_end, 12, ev_cap)) return;
                cur_tviol = cur_r.tviol;
            }
        }
        // End-of-restart deep polish on best_seq if close
        if (has_best && best_r.bp > 0 && best_r.bp <= 12 && now_sec() < deadline && !stop_flag.load()) {
            std::string pcur = best_seq;
            TKScore pr = best_r;
            int ev_cap = (n >= 600) ? 60 : 180;
            if (local_polish(pcur, pr, best_seq, best_r, deadline, 16, ev_cap)) return;
        }
        ++restart;
    }

    if (has_best) {
        out.seq = best_seq; out.bp = best_r.bp; out.gap = 0.0; out.reasons = best_r.reasons;
    }
}

}  // namespace rnanvil
