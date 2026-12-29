#pragma once
#include "engine_hub.hpp"
#include "polisher_u1.hpp"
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
#include <unordered_set>
#include <vector>

namespace rnanvil {

// Native C++17 port of the core rnanvil-omni single-state escalation breakthroughs:
//   - solver_c: Diverse elite population + phenotype-guided subtree crossover (transplant
//     low-defect subtree A[i..j] into B, repair quota strictly outside [i..j]).
//   - solver_d: Topology-first quota restitution (when stuck at constrained bp=1..8 near-miss,
//     temporarily relax quota by +/-1..2 pairs to fix the defect motif, then run an exhaustive
//     1-step donor scan across all distant healthy target pairs screened via OmniCutBank!).
//   - p99: Rival-cut bank screening before full folds + u1::polish_near_miss_u1 finish.
namespace single_omni {

inline int pair_kind(char a, char b) {
    if ((a == 'G' && b == 'C') || (a == 'C' && b == 'G')) return 0;
    if ((a == 'A' && b == 'U') || (a == 'U' && b == 'A')) return 1;
    if ((a == 'G' && b == 'U') || (a == 'U' && b == 'G')) return 2;
    return -1;
}

inline void solve_single_omni(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                              double deadline, std::atomic<bool>& stop_flag,
                              int worker_id, int seed, SolveOutcome& out,
                              const std::string& warm_seed = "") {
    if (pz.states.size() != 1 || pz.states[0].has_pk) return;
    bool is_v1 = (pz.folder == "Vienna");
    bool is_v2 = (pz.folder == "Vienna2");
    bool is_ef = (pz.folder == "EternaFold" ||
                  (pz.folder == "EternaFoldThreshknot" && pz.states[0].type == "single"));
    if (!is_v1 && !is_v2 && !is_ef) return;
    if (!is_ef && !(is_v1 ? hub.v1.has_energy_pt() : hub.v2.has_energy_pt())) return;
    if (pz.states[0].uses_old_site()) return;

    double t_start = now_sec();
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL +
                        static_cast<uint64_t>(worker_id) * 0x94d049bb133111ebULL + 53);
    int n = pz.n;
    const auto& tpt = pz.states[0].target_pt;
    u1::ExactQuota eq = u1::ExactQuota::build(pz, g);
    std::vector<double> need_w, donor_w;
    build_pair_leverage(pz, g, need_w, donor_w);
    auto motifs = build_loop_motifs(pz, g);
    std::vector<std::vector<int>> p2m(n);
    for (size_t li = 0; li < motifs.size(); ++li) {
        p2m[motifs[li].i].push_back(static_cast<int>(li));
        p2m[motifs[li].j].push_back(static_cast<int>(li));
        for (int u : motifs[li].loop_pos) p2m[u].push_back(static_cast<int>(li));
    }

    u1::EngineMode em = is_ef ? u1::ENG_EF : (is_v1 ? u1::ENG_V1 : u1::ENG_V2);
    u1::SingleVContext uctx(pz, g, eq, motifs, p2m, need_w, donor_w, hub, is_v1, stop_flag, &out.evals, em, true);
    uctx.max_rivals = is_ef ? (n <= 600 ? 64 : 32) : 96;

    std::vector<int> free_pl, free_u;
    for (const auto& pr : g.pairs_0) {
        if (!pz.locked[pr.first] && !pz.locked[pr.second]) free_pl.push_back(pr.first);
    }
    for (int u : g.unpaired_0) if (!pz.locked[u]) free_u.push_back(u);

    // Precompute candidate subtree roots (i, j) with size in [8, n - 4] for phenotype-guided crossover
    std::vector<std::pair<int, int>> subtrees;
    for (const auto& pr : g.pairs_0) {
        int span = pr.second - pr.first + 1;
        if (span >= 8 && span <= std::max(8, n - 4)) subtrees.push_back(pr);
    }

    static const char* PKIND[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};

    std::vector<u1::PolisherState> elites;
    u1::PolisherState gbest;
    bool has_gbest = false;

    auto state_better = [](const u1::PolisherState& a, const u1::PolisherState& b) -> bool {
        if (a.solved != b.solved) return a.solved;
        if (a.tviol != b.tviol) return a.tviol < b.tviol;
        if (a.bp != b.bp) return a.bp < b.bp;
        return a.gap < b.gap - 1e-6;
    };

    auto register_ps = [&](const u1::PolisherState& ps, const char* stage) -> bool {
        if (ps.solved) {
            stop_flag.store(true);
            out.solved = true; out.seq = ps.seq; out.bp = 0; out.gap = 0.0; out.stage = stage; out.reasons.clear();
            emit_wasm_progress(out.evals, 0, 0.0, t_start, stage, ps.seq, true);
            return true;
        }
        if (!has_gbest || state_better(ps, gbest)) {
            has_gbest = true; gbest = ps;
            out.seq = ps.seq; out.bp = ps.bp; out.gap = ps.gap; out.reasons = ps.reasons; out.stage = stage;
            emit_wasm_progress(out.evals, gbest.bp, gbest.gap, t_start, stage, gbest.seq, false);
        } else {
            emit_wasm_progress(out.evals, gbest.bp, gbest.gap, t_start, stage, gbest.seq, false);
        }
        return false;
    };

    auto add_elite = [&](const u1::PolisherState& ps) {
        int min_d = std::max(4, n / 15);
        for (size_t i = 0; i < elites.size(); ++i) {
            int diff = 0;
            for (int p = 0; p < n; ++p) if (ps.seq[p] != elites[i].seq[p]) ++diff;
            if (diff < min_d) {
                if (state_better(ps, elites[i])) elites[i] = ps;
                std::sort(elites.begin(), elites.end(), state_better);
                return;
            }
        }
        elites.push_back(ps);
        std::sort(elites.begin(), elites.end(), state_better);
        if (elites.size() > 14) elites.pop_back();
    };

    auto fold_ps = [&](const std::string& seq, const char* stage) -> u1::PolisherState {
        u1::PolisherState ps;
        uctx.fold_eval(seq, ps, stage);
        if (!ps.pred_pt.empty() && ps.bp > 0) uctx.add_rival(ps.pred, ps.pred_pt);
        register_ps(ps, stage);
        return ps;
    };

    // Fast rival-screened energy margin check (target - best rival)
    auto rival_margin_ok = [&](const std::string& seq, double tol) -> bool {
        if (uctx.rivals.empty()) return true;
        double out_gp = 0.0, out_et = 0.0;
        return uctx.screen(seq, tol, out_gp, out_et);
    };

    // Repair pair-type quota violations strictly outside [lock_lo, lock_hi]
    auto repair_outside = [&](std::string& seq, int lock_lo, int lock_hi) -> bool {
        for (int iter = 0; iter < 64; ++iter) {
            int tv = eq.total_viol(pz, g, seq);
            if (tv == 0) return true;
            int gc = 0, au = 0, gu = 0;
            count_pairs(seq, tpt, gc, au, gu);
            int from_k = -1, to_k = -1;
            if (pz.con.max_gc >= 0 && gc > pz.con.max_gc) {
                from_k = 0;
                to_k = (pz.con.min_gu > 0 && gu < pz.con.min_gu) ? 2 : 1;
            } else if (pz.con.min_gu > 0 && gu < pz.con.min_gu) {
                from_k = (pz.con.min_au > 0 && au <= pz.con.min_au) ? 0 : 1;
                to_k = 2;
            } else if (pz.con.min_au > 0 && au < pz.con.min_au) {
                from_k = (pz.con.min_gu > 0 && gu <= pz.con.min_gu) ? 0 : 2;
                to_k = 1;
            } else {
                break;
            }
            std::vector<int> cands;
            for (int i : free_pl) {
                if (i >= lock_lo && tpt[i] <= lock_hi) continue;
                if (pair_kind(seq[i], seq[tpt[i]]) == from_k) cands.push_back(i);
            }
            if (cands.empty()) break;
            int p = cands[rng() % cands.size()], q = tpt[p];
            const char* np = PKIND[to_k][rng() & 1];
            seq[p] = np[0]; seq[q] = np[1];
        }
        return eq.total_viol(pz, g, seq) == 0;
    };

    // --- Seed elite pool with warm_seed + diverse quota openings ---
    if (!warm_seed.empty() && static_cast<int>(warm_seed.size()) == n) {
        u1::PolisherState ps = fold_ps(warm_seed, "so_warm");
        if (stop_flag.load()) return;
        add_elite(ps);
    }
    // Fast O(N) EternaFold target-energy opening optimizer with quota-preserving 2-pair kind swaps
    std::vector<int> ef_x, ef_tid;
    auto optimize_ef_open = [&](std::string& seq, int rounds) {
        if (!is_ef || !hub.ef.loaded || (free_pl.empty() && free_u.empty())) return;
        if (!all_target_pairs_canonical(seq, g.pairs_0)) return;
        auto eval_t = [&](const std::string& s) -> double { return -hub.ef.target_score_ws(s, g.pt0, ef_x, ef_tid); };
        double cur_e = eval_t(seq);
        int cur_cv = 0;
        if (eq.qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv);
        std::vector<int> u_ord = free_u, p_ord = free_pl;
        for (int rnd = 0; rnd < rounds; ++rnd) {
            bool imp = false;
            std::shuffle(u_ord.begin(), u_ord.end(), rng);
            for (int pos : u_ord) {
                char old = seq[pos], best_b = old; double best_e = cur_e;
                for (char nb : {'A', 'C', 'G', 'U'}) {
                    if (nb == old) continue;
                    seq[pos] = nb;
                    if (eq.qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) { seq[pos] = old; continue; } }
                    double e = eval_t(seq);
                    if (e < best_e - 1e-4) { best_e = e; best_b = nb; }
                    seq[pos] = old;
                }
                if (best_b != old) { seq[pos] = best_b; cur_e = best_e; if (eq.qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv); imp = true; }
            }
            std::shuffle(p_ord.begin(), p_ord.end(), rng);
            for (int i : p_ord) {
                int j = tpt[i]; if (seq[i] == seq[j]) continue;
                std::swap(seq[i], seq[j]);
                bool ok = true;
                if (eq.qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) ok = false; }
                if (ok) {
                    double e = eval_t(seq);
                    if (e < cur_e - 1e-4) { cur_e = e; if (eq.qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv); imp = true; continue; }
                }
                std::swap(seq[i], seq[j]);
            }
            if (p_ord.size() >= 2) {
                auto try_swap = [&](int i1, int i2) {
                    int j1 = tpt[i1], j2 = tpt[i2];
                    if (pair_kind(seq[i1], seq[j1]) == pair_kind(seq[i2], seq[j2])) return;
                    char a1 = seq[i1], b1 = seq[j1], a2 = seq[i2], b2 = seq[j2];
                    int best_cfg = -1; double best_e = cur_e - 1e-4;
                    for (int cfg = 0; cfg < 4; ++cfg) {
                        bool f1 = (cfg & 1) != 0, f2 = (cfg & 2) != 0;
                        seq[i1] = f1 ? b2 : a2; seq[j1] = f1 ? a2 : b2;
                        seq[i2] = f2 ? b1 : a1; seq[j2] = f2 ? a1 : b1;
                        bool ok = true;
                        if (eq.qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) ok = false; }
                        if (ok) { double e = eval_t(seq); if (e < best_e) { best_e = e; best_cfg = cfg; } }
                    }
                    if (best_cfg >= 0) {
                        bool f1 = (best_cfg & 1) != 0, f2 = (best_cfg & 2) != 0;
                        seq[i1] = f1 ? b2 : a2; seq[j1] = f1 ? a2 : b2;
                        seq[i2] = f2 ? b1 : a1; seq[j2] = f2 ? a1 : b1;
                        cur_e = best_e;
                        if (eq.qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv);
                        imp = true;
                    } else {
                        seq[i1] = a1; seq[j1] = b1; seq[i2] = a2; seq[j2] = b2;
                    }
                };
                if (p_ord.size() <= 70) {
                    for (size_t a = 0; a < p_ord.size(); ++a)
                        for (size_t b = a + 1; b < p_ord.size(); ++b) try_swap(p_ord[a], p_ord[b]);
                } else {
                    for (int t = 0; t < 250; ++t) {
                        int i1 = p_ord[rng() % p_ord.size()], i2 = p_ord[rng() % p_ord.size()];
                        if (i1 != i2) try_swap(i1, i2);
                    }
                }
            }
            if (eq.qb.has_pair_bounds && !p_ord.empty()) {
                int cnt[3] = {0, 0, 0};
                count_pairs(seq, tpt, cnt[0], cnt[1], cnt[2]);
                for (int i : p_ord) {
                    int j = tpt[i];
                    int old_k = pair_kind(seq[i], seq[j]);
                    if (old_k < 0) continue;
                    char oi = seq[i], oj = seq[j];
                    int best_nk = -1, best_o = -1; double best_e = cur_e - 1e-4;
                    for (int nk = 0; nk < 3; ++nk) {
                        if (nk == old_k || !eq.qb.kind_allowed_single(old_k, nk, cnt)) continue;
                        for (int ori = 0; ori < 2; ++ori) {
                            seq[i] = PKIND[nk][ori][0]; seq[j] = PKIND[nk][ori][1];
                            bool ok = true;
                            if (eq.qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) ok = false; }
                            if (ok) { double e = eval_t(seq); if (e < best_e) { best_e = e; best_nk = nk; best_o = ori; } }
                        }
                    }
                    if (best_nk >= 0) {
                        --cnt[old_k]; ++cnt[best_nk];
                        seq[i] = PKIND[best_nk][best_o][0]; seq[j] = PKIND[best_nk][best_o][1];
                        cur_e = best_e;
                        if (eq.qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv);
                        imp = true;
                    } else { seq[i] = oi; seq[j] = oj; }
                }
            }
            if (!imp) break;
        }
    };

    const int (*st_tab)[6] = is_ef ? (hub.ef.loaded ? hub.ef.stack_table : nullptr)
                                   : (is_v1 ? hub.v1.stack_table : hub.v2.stack_table);
    int n_init = (n <= 450) ? 5 : 2;
    for (int k = 0; k < n_init && now_sec() < deadline - 0.5 && !stop_flag.load(); ++k) {
        std::string s = make_quota_opening(pz, g, rng, worker_id + k * 7, st_tab);
        if (!is_ef && n <= 650) {
            std::vector<short> S, S1;
            double agp = (eq.qb.hi[0] <= 10 && eq.qb.lo[2] >= 6) ? 0.15 : 0.0;
            optimize_target_opening(s, pz, g, eq.qb, motifs, free_pl, free_u, hub, is_v1,
                                    uctx.target_pt1, S, S1, rng, agp, (n <= 300 ? 3 : 2));
        } else if (is_ef && n <= 450) {
            optimize_ef_open(s, (n <= 250 ? 4 : 2));
        }
        u1::PolisherState ps = fold_ps(s, "so_open");
        if (stop_flag.load()) return;
        add_elite(ps);
    }

    // --- solver_d signature operator: Topology-First Quota Restitution ---
    // Temporarily allow quota slack to fix fragile defect pair(s), then exhaustively scan
    // distant healthy pairs (screened via OmniCutBank) for a 1-step quota-restoring donor swap!
    auto topology_first_restitution = [&](const u1::PolisherState& src) -> bool {
        if (src.bp <= 0 || src.bp > 10 || free_pl.empty() || src.pred_pt.empty()) return false;
        std::vector<int> miss_pl, good_pl;
        for (int i : free_pl) {
            if (src.pred_pt[i] != tpt[i]) miss_pl.push_back(i);
            else good_pl.push_back(i);
        }
        if (miss_pl.empty() || good_pl.empty()) return false;
        std::shuffle(miss_pl.begin(), miss_pl.end(), rng);
        size_t try_m = std::min<size_t>(miss_pl.size(), 6);
        for (size_t mi = 0; mi < try_m && now_sec() < deadline - 0.5 && !stop_flag.load(); ++mi) {
            int i = miss_pl[mi], j = tpt[i];
            int mk = pair_kind(src.seq[i], src.seq[j]);
            // On tight low-GC puzzles (max_gc <= 2), also try legal direct single-pair kind changes
            // (AU <-> GU and GC -> AU/GU) on defect pairs before/alongside GC relaxation + donor swap.
            if (pz.con.max_gc >= 0 && pz.con.max_gc <= 2 && mk >= 0) {
                int cnt[3] = {0, 0, 0};
                count_pairs(src.seq, tpt, cnt[0], cnt[1], cnt[2]);
                for (int nk = 0; nk < 3 && !stop_flag.load() && now_sec() < deadline - 0.5; ++nk) {
                    if (nk == mk || !eq.qb.kind_allowed_single(mk, nk, cnt)) continue;
                    for (int ori = 0; ori < 2 && !stop_flag.load() && now_sec() < deadline - 0.5; ++ori) {
                        std::string cand = src.seq;
                        cand[i] = PKIND[nk][ori][0];
                        cand[j] = PKIND[nk][ori][1];
                        if (eq.total_viol(pz, g, cand) != 0) continue;
                        if (!rival_margin_ok(cand, 2.5)) continue;
                        u1::PolisherState dps = fold_ps(cand, "so_kind_fix");
                        if (stop_flag.load()) return true;
                        add_elite(dps);
                        if (dps.bp < src.bp || (dps.bp == src.bp && dps.gap < src.gap - 0.05)) return true;
                    }
                }
            }
            if (mk == 0) continue;  // already GC
            for (int ori = 0; ori < 2 && !stop_flag.load() && now_sec() < deadline - 0.5; ++ori) {
                std::string relaxed = src.seq;
                relaxed[i] = PKIND[0][ori][0];
                relaxed[j] = PKIND[0][ori][1];
                // Check if relaxing this pair to GC fixes the topology (bp==0 or strictly lowers bp)!
                u1::PolisherState rps;
                uctx.fold_eval(relaxed, rps, "so_relax");
                if (rps.bp > 0 && rps.bp >= src.bp) continue;
                if (rps.bp == 0 && rps.tviol == 0) { register_ps(rps, "so_relax_solve"); return true; }
                // Exhaustive 1-step donor scan across ALL healthy target GC pairs (screened via rival bank!)
                std::vector<std::string> donors;
                for (int d_i : good_pl) {
                    if (d_i == i) continue;
                    int d_j = tpt[d_i];
                    if (pair_kind(relaxed[d_i], relaxed[d_j]) != 0) continue;
                    for (int dk = 1; dk <= 2; ++dk) {
                        for (int dori = 0; dori < 2; ++dori) {
                            std::string cand = relaxed;
                            cand[d_i] = PKIND[dk][dori][0];
                            cand[d_j] = PKIND[dk][dori][1];
                            if (eq.total_viol(pz, g, cand) != 0) continue;
                            if (!rival_margin_ok(cand, (rps.bp == 0) ? 0.5 : 2.5)) continue;
                            donors.push_back(std::move(cand));
                        }
                    }
                }
                if (donors.size() > 64) {
                    std::shuffle(donors.begin(), donors.end(), rng);
                    donors.resize(64);
                }
                for (const auto& cand : donors) {
                    if (now_sec() >= deadline - 0.4 || stop_flag.load()) break;
                    u1::PolisherState dps = fold_ps(cand, "so_restitute");
                    if (stop_flag.load()) return true;
                    add_elite(dps);
                    if (dps.bp < src.bp || (dps.bp == src.bp && dps.gap < src.gap - 0.05)) return true;
                }
            }
        }
        return false;
    };

    // --- Main omni loop: subtree crossover + quota restitution + u1 polish ---
    int iter = 0;
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::unordered_set<std::string> tried_restit;

    while (now_sec() < deadline - 0.4 && !stop_flag.load() && !elites.empty()) {
        ++iter;
        const u1::PolisherState top = elites[0];

        // 1. Topology-first quota restitution on tight constrained near-misses
        if (top.bp > 0 && top.bp <= 10 && top.tviol == 0 && !tried_restit.count(top.seq)) {
            tried_restit.insert(top.seq);
            if (topology_first_restitution(top)) {
                if (stop_flag.load()) return;
                continue;
            }
        }

        // 2. Deep u1::polish_near_miss_u1 on best unpolished elite when close
        if (top.bp > 0 && top.bp <= (is_ef ? 20 : 14) && top.tviol == 0 && (iter % 3 == 1)) {
            u1::PolisherState cur_ps = top;
            u1::PolisherState best_ps = top;
            double cap_s = std::min(deadline - now_sec() - 0.1, (n >= 600) ? 5.0 : 2.5);
            if (cap_s > 0.3) {
                bool ok = u1::polish_near_miss_u1(uctx, cur_ps, best_ps, now_sec() + cap_s, 10, true);
                if (ok && best_ps.solved) { register_ps(best_ps, "so_u1_polish"); return; }
                register_ps(best_ps, "so_u1_polish");
                add_elite(best_ps);
                continue;
            }
        }

        // 3. Phenotype-guided subtree crossover (solver_c)
        if (elites.size() >= 2 && !subtrees.empty() && uni(rng) < 0.65) {
            const auto& A = elites[rng() % std::min<size_t>(4, elites.size())];
            const auto& B = elites[rng() % elites.size()];
            if (A.seq != B.seq && !A.pred_pt.empty() && !B.pred_pt.empty()) {
                int best_i = -1, best_j = -1, best_gain = 0;
                for (int t = 0; t < 16; ++t) {
                    auto pr = subtrees[rng() % subtrees.size()];
                    int da = 0, db = 0;
                    for (int p = pr.first; p <= pr.second; ++p) {
                        if (A.pred_pt[p] != tpt[p]) ++da;
                        if (B.pred_pt[p] != tpt[p]) ++db;
                    }
                    int gain = db - da;
                    if (gain > best_gain) { best_gain = gain; best_i = pr.first; best_j = pr.second; }
                }
                if (best_i >= 0) {
                    std::string child = B.seq;
                    for (int p = best_i; p <= best_j; ++p) {
                        if (!pz.locked[p]) child[p] = A.seq[p];
                    }
                    if (repair_outside(child, best_i, best_j) && rival_margin_ok(child, std::max(3.0, gbest.gap + 2.0))) {
                        u1::PolisherState cps = fold_ps(child, "so_xover");
                        if (stop_flag.load()) return;
                        add_elite(cps);
                        continue;
                    }
                }
            }
        }

        // 4. Fresh diversified restart or kick of an elite
        if (iter % 5 == 0 || elites.size() < 3) {
            std::string s = make_quota_opening(pz, g, rng, worker_id + iter * 13, st_tab);
            if (!is_ef && n <= 650) {
                std::vector<short> S, S1;
                optimize_target_opening(s, pz, g, eq.qb, motifs, free_pl, free_u, hub, is_v1,
                                        uctx.target_pt1, S, S1, rng, 0.0, 2);
            } else if (is_ef && n <= 450) {
                optimize_ef_open(s, (n <= 250 ? 4 : 2));
            }
            u1::PolisherState ps = fold_ps(s, "so_restart");
            if (stop_flag.load()) return;
            add_elite(ps);
            if (is_ef && n <= 300 && ps.bp > 0 && ps.bp <= 6 && ps.tviol == 0 &&
                ps.seq == gbest.seq && now_sec() < deadline - 0.4) {
                u1::PolisherState cur_ps = ps, best_ps = ps;
                double cap_s = std::min(deadline - now_sec() - 0.1, 2.0);
                if (cap_s > 0.25) {
                    bool ok = u1::polish_near_miss_u1(uctx, cur_ps, best_ps, now_sec() + cap_s, 10, true);
                    if (ok && best_ps.solved) { register_ps(best_ps, "so_u1_fast"); return; }
                    register_ps(best_ps, "so_u1_fast");
                    add_elite(best_ps);
                }
            }
        } else {
            const auto& base = elites[rng() % std::min<size_t>(4, elites.size())];
            std::string s = base.seq;
            std::vector<int> bad_pl;
            if (!base.pred_pt.empty()) {
                for (int i : free_pl) if (base.pred_pt[i] != tpt[i]) bad_pl.push_back(i);
            }
            int cnt[3] = {0, 0, 0};
            count_pairs(s, tpt, cnt[0], cnt[1], cnt[2]);
            int n_k = 2 + static_cast<int>(rng() % 4);
            for (int k = 0; k < n_k; ++k) {
                double u = uni(rng);
                if (!free_pl.empty() && u < 0.25) {
                    // 1. Orientation flip
                    const auto& pool = (!bad_pl.empty() && uni(rng) < 0.70) ? bad_pl : free_pl;
                    int i = pool[rng() % pool.size()], j = tpt[i];
                    std::swap(s[i], s[j]);
                } else if (!free_pl.empty() && u < 0.52) {
                    // 2. Legal single-pair kind transition (AU <-> GU, GC -> AU/GU, etc.)
                    const auto& pool = (!bad_pl.empty() && uni(rng) < 0.70) ? bad_pl : free_pl;
                    int i = pool[rng() % pool.size()], j = tpt[i];
                    int old_k = pair_kind(s[i], s[j]);
                    int nks[3], nn = 0;
                    for (int nk = 0; nk < 3; ++nk) {
                        if (nk != old_k && eq.qb.kind_allowed_single(old_k, nk, cnt)) nks[nn++] = nk;
                    }
                    if (nn > 0) {
                        int nk = nks[rng() % nn];
                        const char* np = PKIND[nk][rng() & 1];
                        if (old_k >= 0) --cnt[old_k];
                        ++cnt[nk];
                        s[i] = np[0]; s[j] = np[1];
                    }
                } else if (free_pl.size() >= 2 && u < 0.78) {
                    // 3. Legal 2-pair kind swap preserving counts, random orientations
                    const auto& pool = (!bad_pl.empty() && uni(rng) < 0.70) ? bad_pl : free_pl;
                    int i1 = pool[rng() % pool.size()], j1 = tpt[i1];
                    int k1 = pair_kind(s[i1], s[j1]);
                    int i2 = -1;
                    for (int tries = 0; tries < 8; ++tries) {
                        int cand_d = free_pl[rng() % free_pl.size()];
                        if (cand_d == i1) continue;
                        if (pair_kind(s[cand_d], s[tpt[cand_d]]) != k1) { i2 = cand_d; break; }
                    }
                    if (i2 >= 0) {
                        int j2 = tpt[i2];
                        char a1 = s[i1], b1 = s[j1], a2 = s[i2], b2 = s[j2];
                        bool f1 = (rng() & 1) != 0, f2 = (rng() & 1) != 0;
                        s[i1] = f1 ? b2 : a2; s[j1] = f1 ? a2 : b2;
                        s[i2] = f2 ? b1 : a1; s[j2] = f2 ? a1 : b1;
                    }
                } else if (!free_u.empty()) {
                    // 4. Unpaired base edit
                    int uu = free_u[rng() % free_u.size()];
                    static const char* ACU = "AACCU";
                    static const char* AAUU = "AAUU";
                    s[uu] = (pz.con.max_gc >= 0 && pz.con.max_gc <= 2) ? AAUU[rng() % 4] : ACU[rng() % 5];
                }
            }
            if (eq.total_viol(pz, g, s) == 0 && rival_margin_ok(s, std::max(4.0, base.gap + 3.0))) {
                u1::PolisherState ps = fold_ps(s, "so_kick");
                if (stop_flag.load()) return;
                add_elite(ps);
                if (is_ef && n <= 300 && ps.bp > 0 && ps.bp <= 6 && ps.tviol == 0 &&
                    ps.seq == gbest.seq && now_sec() < deadline - 0.4) {
                    u1::PolisherState cur_ps = ps, best_ps = ps;
                    double cap_s = std::min(deadline - now_sec() - 0.1, 2.0);
                    if (cap_s > 0.25) {
                        bool ok = u1::polish_near_miss_u1(uctx, cur_ps, best_ps, now_sec() + cap_s, 10, true);
                        if (ok && best_ps.solved) { register_ps(best_ps, "so_u1_fast"); return; }
                        register_ps(best_ps, "so_u1_fast");
                        add_elite(best_ps);
                    }
                }
            }
        }
    }

    if (has_gbest && !out.solved) {
        out.seq = gbest.seq; out.bp = gbest.bp; out.gap = gbest.gap; out.reasons = gbest.reasons;
    }
}

}  // namespace single_omni
}  // namespace rnanvil
