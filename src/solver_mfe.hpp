#pragma once
#include "engine_hub.hpp"
#include "polisher_u1.hpp"
#include "puzzle.hpp"
#include "solver_openings.hpp"
#include "solver_single_v2.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <deque>
#include <mutex>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <queue>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

namespace rnanvil {

struct SolveOutcome {
    bool solved = false;
    std::string seq;
    int bp = 0;
    double gap = 0.0;
    int evals = 0;
    double elapsed_s = 0.0;
    std::string stage;
    std::vector<std::string> reasons;
};

inline double now_sec() {
    using clk = std::chrono::steady_clock;
    static const auto t0 = clk::now();
    return std::chrono::duration<double>(clk::now() - t0).count();
}

#ifdef __EMSCRIPTEN__
extern "C" void rnanvil_wasm_progress(int evals, int best_bp, double best_gap, double elapsed_s, const char* stage, const char* best_seq);
struct WasmProgressState {
    double last_t = -1.0;
    int last_bp = 1000000000;
    std::string last_stage;
};
inline WasmProgressState& wasm_prog_state() {
    static WasmProgressState st;
    return st;
}
inline void reset_wasm_progress() {
    auto& st = wasm_prog_state();
    st.last_t = -1.0;
    st.last_bp = 1000000000;
    st.last_stage.clear();
}
inline void emit_wasm_progress(int evals, int bp, double gap, double t_start, const char* stage, const std::string& seq, bool force = false) {
    auto& st = wasm_prog_state();
    double now = now_sec();
    bool stage_changed = stage && st.last_stage != stage && (now - st.last_t >= 0.05);
    if (force || bp < st.last_bp || stage_changed || now - st.last_t >= 0.25) {
        st.last_t = now;
        st.last_bp = bp;
        st.last_stage = stage ? stage : "";
        rnanvil_wasm_progress(evals, bp, gap, now - t_start, stage, seq.c_str());
    }
}
#else
inline void reset_wasm_progress() {}
inline void emit_wasm_progress(int, int, double, double, const char*, const std::string&, bool = false) {}
#endif

// Target composition violation count (0 = completely legal on target)
inline int target_comp_viol(const Puzzle& pz, const TargetGraph& g, const std::string& seq) {
    if (pz.states.size() != 1) return 0;
    int gc = 0, au = 0, gu = 0;
    count_pairs(seq, g.pt0, gc, au, gu);
    const auto& c = pz.con;
    int v = 0;
    if (c.max_gc >= 0 && gc > c.max_gc) v += (gc - c.max_gc);
    if (c.min_gc > 0 && gc < c.min_gc) v += (c.min_gc - gc);
    if (c.min_gu > 0 && gu < c.min_gu) v += (c.min_gu - gu);
    if (c.max_gu >= 0 && gu > c.max_gu) v += (gu - c.max_gu);
    if (c.min_au > 0 && au < c.min_au) v += (c.min_au - au);
    if (c.max_au >= 0 && au > c.max_au) v += (au - c.max_au);
    int cv = 0;
    check_consec_ok(seq, c.max_consec, &cv);
    v += cv;
    return v;
}

inline bool target_comp_ok(const Puzzle& pz, const TargetGraph& g, const std::string& seq) {
    return target_comp_viol(pz, g, seq) == 0;
}

inline bool has_single_constraints(const Puzzle& pz) {
    if (pz.states.size() != 1) return false;
    const auto& c = pz.con;
    return (c.max_gc >= 0 || c.min_gc > 0 || c.min_gu > 0 || c.max_gu >= 0 ||
            c.min_au > 0 || c.max_au >= 0 || c.min_pairs > 0 ||
            c.max_consec[0] > 0 || c.max_consec[1] > 0 || c.max_consec[2] > 0 || c.max_consec[3] > 0);
}

inline int eval_cviol(const EvalResult& a, const Puzzle& pz, const std::string& sa) {
    return constraint_violation_count(pz, sa, pair_table(a.preds.empty() ? pz.states[0].target : a.preds[0]));
}

inline bool eval_better(const EvalResult& a, const Puzzle& pz, const std::string& sa,
                        const EvalResult& b, const std::string& sb) {
    int va = a.solved ? 0 : 1, vb = b.solved ? 0 : 1;
    if (va != vb) return va < vb;
    if (va == 0) return false;
    int ca = eval_cviol(a, pz, sa);
    int cb = eval_cviol(b, pz, sb);
    if (a.bp == 0 || b.bp == 0) {
        if (a.bp != b.bp) return a.bp < b.bp;
        if (ca != cb) return ca < cb;
    }
    if (a.bp != b.bp) return a.bp < b.bp;
    if (ca != cb) return ca < cb;
    return a.gap < b.gap - 1e-9;
}

inline bool eval_gap_better(const EvalResult& a, const EvalResult& b) {
    if (a.solved != b.solved) return a.solved;
    if (a.solved) return false;
    if (std::fabs(a.gap - b.gap) > 1e-6) return a.gap < b.gap;
    return a.bp < b.bp;
}

inline void collect_bad_neighborhood(const Puzzle& pz, const TargetGraph& g, const EvalResult& er,
                                     std::vector<int>& bad_pair_lefts, std::vector<int>& bad_unpaired,
                                     std::vector<int>& bad_stems, int radius = 3) {
    std::vector<char> bad_pos(pz.n, 0);
    for (size_t k = 0; k < pz.states.size(); ++k) {
        if (!pz.is_state_required(static_cast<int>(k)) || k >= er.preds.size()) continue;
        const auto& tpt = pz.states[k].target_pt;
        std::vector<int> ppt;
        try { ppt = pair_table(er.preds[k]); } catch (...) { continue; }
        for (int i = 0; i < pz.n; ++i) {
            if (ppt[i] != tpt[i]) {
                bad_pos[i] = 1;
                if (tpt[i] >= 0) bad_pos[tpt[i]] = 1;
                if (ppt[i] >= 0) bad_pos[ppt[i]] = 1;
            }
        }
    }
    std::set<int> pl, up, st;
    for (int p = 0; p < pz.n; ++p) {
        if (!bad_pos[p]) continue;
        int lo = std::max(0, p - radius), hi = std::min(pz.n - 1, p + radius);
        for (int q = lo; q <= hi; ++q) {
            if (pz.locked[q]) continue;
            if (g.pt0[q] < 0) up.insert(q);
            else {
                int l = std::min(q, g.pt0[q]);
                int r = std::max(q, g.pt0[q]);
                if (!pz.locked[l] && !pz.locked[r]) pl.insert(l);
                if (g.pair_to_stem[l] >= 0) st.insert(g.pair_to_stem[l]);
            }
        }
    }
    bad_pair_lefts.assign(pl.begin(), pl.end());
    bad_unpaired.assign(up.begin(), up.end());
    bad_stems.assign(st.begin(), st.end());
}

inline char mismatch_base_for(char partner, std::mt19937_64& rng) {
    std::uniform_int_distribution<int> bit(0, 1);
    if (partner == 'G') return bit(rng) ? 'A' : 'G';
    if (partner == 'U') return bit(rng) ? 'C' : 'U';
    if (partner == 'C') return bit(rng) ? 'A' : 'C';
    if (partner == 'A') return bit(rng) ? 'A' : 'C';
    return 'A';
}

inline const char* partners_of(char b) {
    switch (b) {
        case 'A': return "U";
        case 'C': return "G";
        case 'G': return "CU";
        case 'U': return "AG";
        default: return "";
    }
}

inline bool str_contains(const char* s, char c) {
    for (const char* p = s; *p; ++p) if (*p == c) return true;
    return false;
}

// AC-3 Union-Graph Component Group (exact port of microswitch20_scratch_g02.py)
// Keeps unlocked bases movable even inside components containing locked bases!
struct AC3Group {
    std::vector<int> indices;          // BFS order over union graph
    std::vector<std::string> options;  // valid base strings aligned to indices
    std::vector<double> cum_weights;   // cumulative sampling weights
    std::vector<int> unlocked_pos;     // subset of indices that are unlocked
    bool movable = false;
};

inline void build_ac3_groups(const Puzzle& pz, const TargetGraph& g, std::mt19937_64& rng,
                             std::vector<AC3Group>& groups, std::vector<int>& movable_ids,
                             std::vector<int>& group_at, std::vector<int>& free_unpaired,
                             std::vector<std::pair<int, int>>& union_edges) {
    int n = pz.n;
    groups.clear();
    movable_ids.clear();
    group_at.assign(n, -1);
    free_unpaired.clear();
    union_edges.clear();

    for (int i = 0; i < n; ++i) {
        if (g.union_adj[i].empty()) free_unpaired.push_back(i);
        for (int j : g.union_adj[i]) if (j > i) union_edges.push_back({i, j});
    }

    // Initialize domains with lock constraints
    std::vector<std::string> domains(n);
    for (int i = 0; i < n; ++i) {
        if (pz.locked[i]) domains[i] = std::string(1, pz.begin_seq[i]);
        else domains[i] = "GCAU";
    }

    // Run AC-3 across entire union graph once
    std::queue<int> aq;
    std::vector<char> in_q(n, 1);
    for (int i = 0; i < n; ++i) aq.push(i);
    while (!aq.empty()) {
        int i = aq.front(); aq.pop(); in_q[i] = 0;
        for (int j : g.union_adj[i]) {
            std::string np;
            for (char b : domains[j]) {
                bool ok = false;
                const char* ps = partners_of(b);
                for (char a : domains[i]) if (str_contains(ps, a)) { ok = true; break; }
                if (ok) np.push_back(b);
            }
            if (np.size() < domains[j].size()) {
                domains[j] = np;
                if (!in_q[j]) { aq.push(j); in_q[j] = 1; }
            }
        }
    }

    bool no_gc = (pz.con.max_gc == 0);
    std::vector<char> vis(n, 0);
    for (int root = 0; root < n; ++root) {
        if (vis[root]) continue;
        AC3Group grp;
        std::queue<int> q;
        q.push(root); vis[root] = 1;
        while (!q.empty()) {
            int u = q.front(); q.pop();
            grp.indices.push_back(u);
            if (!pz.locked[u]) grp.unlocked_pos.push_back(u);
            for (int v : g.union_adj[u]) {
                if (!vis[v]) { vis[v] = 1; q.push(v); }
            }
        }
        size_t sz = grp.indices.size();
        bool empty_dom = false;
        for (int u : grp.indices) if (domains[u].empty()) { empty_dom = true; break; }
        if (empty_dom) {
            groups.push_back(std::move(grp));
            continue;
        }

        std::vector<double> weights;
        if (sz == 1) {
            int u = grp.indices[0];
            for (char b : domains[u]) {
                grp.options.push_back(std::string(1, b));
                double w = 1.0;
                if (no_gc) {
                    w = (b == 'A') ? 1.0 : (b == 'C' ? 0.50 : (b == 'U' ? 0.25 : 0.01));
                } else {
                    w = (b == 'A') ? 1.0 : (b == 'G' ? 0.08 : 0.04);
                }
                weights.push_back(w);
            }
        } else if (sz <= 14) {
            // DFS enumerate up to 512 compatible assignments, keep top 256 by weight
            std::vector<char> assign(n, 0);
            std::vector<char> placed(n, 0);
            struct Cand { std::string s; double w; };
            std::vector<Cand> cands;
            cands.reserve(512);
            const size_t MAX_ENUM = 512;

            auto dfs = [&](auto&& self, size_t k, double w) -> void {
                if (cands.size() >= MAX_ENUM) return;
                if (k == sz) {
                    std::string s; s.reserve(sz);
                    for (int u : grp.indices) s.push_back(assign[u]);
                    cands.push_back({std::move(s), w});
                    return;
                }
                int u = grp.indices[k];
                for (char b : domains[u]) {
                    double nw = w;
                    bool ok = true;
                    for (int v : g.union_adj[u]) {
                        if (!placed[v]) continue;
                        if (!is_canonical(b, assign[v])) { ok = false; break; }
                        char left_b = (u < v) ? b : assign[v];
                        if (left_b == 'U' || left_b == 'C') nw *= 0.42;
                        int pk = pair_kind(b, assign[v]);
                        nw *= (pk == 0) ? 1.0 : (pk == 1 ? 0.32 : 0.16);
                    }
                    if (!ok) continue;
                    assign[u] = b; placed[u] = 1;
                    self(self, k + 1, nw);
                    placed[u] = 0;
                    if (cands.size() >= MAX_ENUM) return;
                }
            };
            dfs(dfs, 0, 1.0);
            if (cands.size() > 256) {
                std::partial_sort(cands.begin(), cands.begin() + 256, cands.end(),
                                  [](const Cand& a, const Cand& b) { return a.w > b.w; });
                cands.resize(256);
            }
            for (auto& c : cands) {
                grp.options.push_back(std::move(c.s));
                weights.push_back(c.w);
            }
        } else {
            // Large bipartite component (>14 nodes): sample up to 128 valid assignments respecting domains
            std::vector<int> col(n, -1);
            col[grp.indices[0]] = 0;
            bool bip = true;
            std::queue<int> cq; cq.push(grp.indices[0]);
            while (!cq.empty() && bip) {
                int u = cq.front(); cq.pop();
                for (int v : g.union_adj[u]) {
                    if (col[v] < 0) { col[v] = col[u] ^ 1; cq.push(v); }
                    else if (col[v] == col[u]) { bip = false; break; }
                }
            }
            if (bip) {
                std::set<std::string> uniq;
                for (int orient = 0; orient < 2; ++orient) {
                    std::vector<std::string> ch(sz);
                    bool ok_o = true;
                    for (size_t k = 0; k < sz; ++k) {
                        int u = grp.indices[k];
                        const char* cls = ((col[u] ^ orient) == 0) ? "GA" : "UC";
                        for (char b : domains[u]) if (b == cls[0] || b == cls[1]) ch[k].push_back(b);
                        if (ch[k].empty()) { ok_o = false; break; }
                    }
                    if (!ok_o) continue;
                    std::vector<int> order(sz);
                    for (size_t k = 0; k < sz; ++k) order[k] = static_cast<int>(k);
                    std::vector<char> a(n, 'A');
                    std::uniform_real_distribution<double> uni(0.0, 1.0);
                    for (int rep = 0; rep < 128 && uniq.size() < 128; ++rep) {
                        for (size_t k = 0; k < sz; ++k) a[grp.indices[k]] = ch[k][0];
                        std::shuffle(order.begin(), order.end(), rng);
                        double p_alt = (rep % 3 == 0) ? 0.30 : ((rep % 3 == 1) ? 0.55 : 0.75);
                        for (int k : order) {
                            if (ch[k].size() < 2 || uni(rng) >= p_alt) continue;
                            int u = grp.indices[k];
                            char nb = ch[k][1];
                            bool compat = true;
                            for (int v : g.union_adj[u]) if (!is_canonical(nb, a[v])) { compat = false; break; }
                            if (compat) a[u] = nb;
                        }
                        std::string s; s.reserve(sz);
                        for (int u : grp.indices) s.push_back(a[u]);
                        uniq.insert(std::move(s));
                    }
                }
                for (auto& s : uniq) {
                    grp.options.push_back(s);
                    weights.push_back(1.0);
                }
            }
        }

        double acc = 0.0;
        for (double w : weights) { acc += w; grp.cum_weights.push_back(acc); }
        grp.movable = (grp.options.size() > 1 && !grp.unlocked_pos.empty());
        int gid = static_cast<int>(groups.size());
        if (grp.movable) {
            movable_ids.push_back(gid);
            for (int u : grp.unlocked_pos) group_at[u] = gid;
        }
        groups.push_back(std::move(grp));
    }
}

inline void apply_group_change(std::string& seq, const AC3Group& grp, const TargetGraph& g,
                               const Puzzle& pz, std::mt19937_64& rng, bool initial) {
    if (grp.options.empty()) return;
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    if (!initial && grp.indices.size() > 1 && uni(rng) < 0.45 && !grp.unlocked_pos.empty()) {
        // Flip one unlocked node (G<->A, C<->U) and minimally repair incompatible neighbors
        int i = grp.unlocked_pos[std::uniform_int_distribution<int>(0, static_cast<int>(grp.unlocked_pos.size()) - 1)(rng)];
        char old = seq[i];
        char nb = (old == 'G') ? 'A' : (old == 'A') ? 'G' : (old == 'C') ? 'U' : 'C';
        const char* ps = partners_of(nb);
        std::vector<int> forced;
        bool ok = true;
        for (int j : g.union_adj[i]) {
            if (!str_contains(ps, seq[j])) {
                if (pz.locked[j]) { ok = false; break; }
                forced.push_back(j);
            }
        }
        if (ok) {
            seq[i] = nb;
            for (int j : forced) seq[j] = ps[0];
            return;
        }
    }
    size_t idx = 0;
    if (grp.options.size() > 1) {
        if (initial || uni(rng) < 0.80) {
            double total = grp.cum_weights.back();
            double r = uni(rng) * total;
            idx = static_cast<size_t>(std::lower_bound(grp.cum_weights.begin(), grp.cum_weights.end(), r) - grp.cum_weights.begin());
            if (idx >= grp.options.size()) idx = grp.options.size() - 1;
        } else {
            idx = std::uniform_int_distribution<size_t>(0, grp.options.size() - 1)(rng);
        }
    }
    const std::string& bases = grp.options[idx];
    for (size_t k = 0; k < grp.indices.size(); ++k) {
        int u = grp.indices[k];
        if (!pz.locked[u]) seq[u] = bases[k];
    }
}

// Precomputed small loops for single-state correlated boosting moves
struct LocalLoop {
    int i = -1, j = -1;   // closing pair
    int p = -1, q = -1;   // inner pair (-1 if hairpin)
    std::vector<int> loop_pos;  // unpaired positions inside loop
    bool is_hairpin = false;
    bool is_1x1 = false;
    bool is_2x2 = false;
};

inline std::vector<LocalLoop> build_local_loops(const Puzzle& pz, const TargetGraph& g) {
    std::vector<LocalLoop> out;
    if (pz.states.size() != 1 || pz.states[0].has_pk) return out;
    int n = pz.n;
    const auto& pt = g.pt0;
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j <= i) continue;
        // Look at immediate children inside (i, j)
        std::vector<int> kids;
        int cur = i + 1;
        while (cur < j) {
            if (pt[cur] > cur) { kids.push_back(cur); cur = pt[cur] + 1; }
            else ++cur;
        }
        if (kids.empty()) {
            int hlen = j - i - 1;
            if (hlen == 4) {
                LocalLoop ll; ll.i = i; ll.j = j; ll.is_hairpin = true;
                for (int x = i + 1; x < j; ++x) ll.loop_pos.push_back(x);
                out.push_back(std::move(ll));
            }
        } else if (kids.size() == 1) {
            int p = kids[0], q = pt[p];
            int l = p - i - 1, r = j - q - 1;
            if (l + r >= 1 && l + r <= 5 && std::max(l, r) <= 3) {
                LocalLoop ll; ll.i = i; ll.j = j; ll.p = p; ll.q = q;
                for (int x = i + 1; x < p; ++x) ll.loop_pos.push_back(x);
                for (int x = q + 1; x < j; ++x) ll.loop_pos.push_back(x);
                ll.is_1x1 = (l == 1 && r == 1);
                ll.is_2x2 = (l == 2 && r == 2);
                out.push_back(std::move(ll));
            }
        }
    }
    return out;
}

inline void solve_au_lowgc(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                           double deadline, std::atomic<bool>& stop_flag,
                           SolveOutcome& out, std::mt19937_64& rng) {
    std::string cache_a, cache_u;
    std::string best_seq;
    EvalResult best_er;
    bool has_best = false;
    double fps[8] = {0.70, 0.70, 0.75, 0.80, 0.65, 0.85, 0.72, 0.78};

    for (int att = 0; att < 8 && now_sec() < deadline && !stop_flag.load(); ++att) {
        std::mt19937_64 rlocal = (att == 0) ? std::mt19937_64(0) : rng;
        std::string cand = make_au_opening(pz, g, hub, rlocal, fps[att], cache_a, cache_u);
        if (!target_comp_ok(pz, g, cand)) continue;
        EvalResult er = hub.evaluate(pz, cand);
        ++out.evals;
        if (!has_best || eval_better(er, pz, cand, best_er, best_seq)) {
            has_best = true; best_seq = cand; best_er = er;
        }
        if (er.solved) {
            stop_flag.store(true);
            out.solved = true; out.seq = cand; out.bp = 0; out.gap = 0.0; out.stage = "au_opening";
            return;
        }
    }
    if (!has_best) return;
    if (best_er.bp > 40) {
        out.seq = best_seq; out.bp = best_er.bp; out.gap = best_er.gap; out.reasons = best_er.reasons;
        return;
    }

    std::string cur = best_seq;
    EvalResult cur_er = best_er;
    for (int rnd = 0; rnd < 24 && now_sec() < deadline && !stop_flag.load(); ++rnd) {
        bool improved = false;
        std::vector<int> bp_l, bad_u, bad_s;
        collect_bad_neighborhood(pz, g, cur_er, bp_l, bad_u, bad_s, 4);
        std::shuffle(bp_l.begin(), bp_l.end(), rng);
        std::shuffle(bad_u.begin(), bad_u.end(), rng);

        for (int i : bp_l) {
            if (now_sec() >= deadline || stop_flag.load()) break;
            int j = g.pt0[i];
            if (pair_kind(cur[i], cur[j]) != 1) continue;
            std::string cand = cur; std::swap(cand[i], cand[j]);
            EvalResult er = hub.evaluate(pz, cand); ++out.evals;
            if (eval_better(er, pz, cand, cur_er, cur)) {
                cur = cand; cur_er = er; improved = true;
                if (er.solved) { stop_flag.store(true); out.solved = true; out.seq = cand; out.bp = 0; out.gap = 0.0; out.stage = "au_repair_flip"; return; }
                break;
            }
        }
        if (improved) continue;

        for (int p : bad_u) {
            if (now_sec() >= deadline || stop_flag.load()) break;
            for (char nb : {'A', 'C', 'U'}) {
                if (nb == cur[p]) continue;
                std::string cand = cur; cand[p] = nb;
                EvalResult er = hub.evaluate(pz, cand); ++out.evals;
                if (eval_better(er, pz, cand, cur_er, cur)) {
                    cur = cand; cur_er = er; improved = true;
                    if (er.solved) { stop_flag.store(true); out.solved = true; out.seq = cand; out.bp = 0; out.gap = 0.0; out.stage = "au_repair_loop"; return; }
                    break;
                }
            }
            if (improved) break;
        }
        if (improved) continue;

        for (int sid : bad_s) {
            if (now_sec() >= deadline || stop_flag.load()) break;
            std::string cand = cur; bool ch = false;
            for (const auto& pr : g.stems[sid].pairs) {
                if (pair_kind(cand[pr.first], cand[pr.second]) == 1) { std::swap(cand[pr.first], cand[pr.second]); ch = true; }
            }
            if (!ch) continue;
            EvalResult er = hub.evaluate(pz, cand); ++out.evals;
            if (eval_better(er, pz, cand, cur_er, cur)) {
                cur = cand; cur_er = er; improved = true;
                if (er.solved) { stop_flag.store(true); out.solved = true; out.seq = cand; out.bp = 0; out.gap = 0.0; out.stage = "au_repair_stem"; return; }
                break;
            }
        }
        if (improved) continue;

        int gc = 0, au = 0, gu = 0;
        count_pairs(cur, g.pt0, gc, au, gu);
        if (pz.con.max_gc < 0 || gc < pz.con.max_gc) {
            std::vector<int> cands;
            auto ppt = pair_table(cur_er.preds[0]);
            for (int i : g.closing_lefts) if (ppt[i] != g.pt0[i]) cands.push_back(i);
            for (int i : bp_l) if (ppt[i] != g.pt0[i] && std::find(cands.begin(), cands.end(), i) == cands.end()) cands.push_back(i);
            for (size_t ci = 0; ci < std::min<size_t>(20, cands.size()) && now_sec() < deadline && !stop_flag.load(); ++ci) {
                int i = cands[ci], j = g.pt0[i];
                if (pair_kind(cur[i], cur[j]) == 0) continue;
                for (int o = 0; o < 2; ++o) {
                    std::string cand = cur;
                    cand[i] = o ? 'C' : 'G'; cand[j] = o ? 'G' : 'C';
                    if (!target_comp_ok(pz, g, cand)) continue;
                    EvalResult er = hub.evaluate(pz, cand); ++out.evals;
                    if (eval_better(er, pz, cand, cur_er, cur)) {
                        cur = cand; cur_er = er; improved = true;
                        if (er.solved) { stop_flag.store(true); out.solved = true; out.seq = cand; out.bp = 0; out.gap = 0.0; out.stage = "au_repair_gc"; return; }
                        break;
                    }
                }
                if (improved) break;
            }
        }
        if (!improved) break;
    }
    if (!has_best || eval_better(cur_er, pz, cur, best_er, best_seq)) { best_seq = cur; best_er = cur_er; }
    out.seq = best_seq; out.bp = best_er.bp; out.gap = best_er.gap; out.reasons = best_er.reasons;
}

// Unified Exact Early-Rejection Metropolis SA Solver (microswitch20 port + loop-boost + u1 exact polisher)
// Covers: Vienna, Vienna2, EternaFold (Viterbi), LinearFoldE — single-state AND multi-state, locked OR unlocked!
inline void solve_mfe_worker(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                             double deadline, std::atomic<bool>& stop_flag,
                             int worker_id, int seed, SolveOutcome& out,
                             const std::vector<std::string>& init_seqs = {}, bool polish_only = false) {
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + static_cast<uint64_t>(worker_id) * 1315423911ULL + 17);
    double r_start_wasm = now_sec();
    int n = pz.n;
    int ns = static_cast<int>(pz.states.size());
    bool is_switch = (ns > 1);
    bool is_v1 = (pz.folder == "Vienna");
    bool is_v2 = (pz.folder == "Vienna2");
    bool is_ef = (pz.folder == "EternaFold" ||
                  (pz.folder == "EternaFoldThreshknot" && !is_switch && !pz.states.empty() &&
                   pz.states[0].type == "single" && !pz.states[0].has_pk));
    bool is_lfe = (pz.folder == "LinearFoldE");
    bool has_v_pt = (is_v1 && hub.v1.has_energy_pt()) || (is_v2 && hub.v2.has_energy_pt());
    bool has_fast_pt = has_v_pt || is_ef;
    bool constrained_single = has_single_constraints(pz);
    bool has_any_init = !init_seqs.empty();

    // Check AU-only opening first on worker 0 for eligible low-GC puzzles (up to GC <= 35)
    if (worker_id == 0 && !has_any_init && eligible_au_lowgc(pz) && pz.con.max_gc <= 35) {
        SolveOutcome au_out;
        double au_lim = std::min(deadline, now_sec() + std::min(45.0, (deadline - now_sec()) * 0.45));
        solve_au_lowgc(pz, g, hub, au_lim, stop_flag, au_out, rng);
        out.evals += au_out.evals;
        if (au_out.solved) { out = au_out; return; }
        if (!au_out.seq.empty()) {
            out.seq = au_out.seq; out.bp = au_out.bp; out.gap = au_out.gap; out.reasons = au_out.reasons;
        }
    }

    // Build AC-3 groups (handles locks cleanly even in large switches!)
    std::vector<AC3Group> groups;
    std::vector<int> movable_ids, group_at, free_unpaired;
    std::vector<std::pair<int, int>> union_edges;
    build_ac3_groups(pz, g, rng, groups, movable_ids, group_at, free_unpaired, union_edges);

    // Single-state unlocked pair/base lists + extended motif descriptors + exact lock-aware quota bounds
    std::vector<int> free_pl, free_u;
    for (const auto& pr : g.pairs_0) if (!pz.locked[pr.first] && !pz.locked[pr.second]) free_pl.push_back(pr.first);
    for (int u : g.unpaired_0) if (!pz.locked[u]) free_u.push_back(u);
    u1::ExactQuota eq = u1::ExactQuota::build(pz, g);
    QuotaBounds qb = eq.qb;
    std::vector<double> pair_need_w, pair_donor_w;
    if (!is_switch) build_pair_leverage(pz, g, pair_need_w, pair_donor_w);
    if (!is_switch && is_ef && !pz.states[0].has_pk) {
        // Triloop GC-closing theorem: heavily prioritize triloop closing pairs for GC and never donate them
        for (const auto& pr : g.pairs_0) {
            int i = pr.first, j = pr.second;
            if (j - i - 1 == 3 && g.children[i + 1].empty()) {
                pair_need_w[i] += 10.0;
                pair_donor_w[i] *= 0.05;
            }
        }
    }
    std::vector<LoopMotif> motifs;
    std::vector<std::vector<int>> pos_to_motifs(n);
    if (!is_switch) {
        motifs = build_loop_motifs(pz, g);
        for (size_t li = 0; li < motifs.size(); ++li) {
            const auto& lm = motifs[li];
            pos_to_motifs[lm.i].push_back(static_cast<int>(li));
            pos_to_motifs[lm.j].push_back(static_cast<int>(li));
            if (lm.p >= 0) {
                pos_to_motifs[lm.p].push_back(static_cast<int>(li));
                pos_to_motifs[lm.q].push_back(static_cast<int>(li));
            }
            for (int x : lm.loop_pos) pos_to_motifs[x].push_back(static_cast<int>(li));
            // Link multiloop direct branch outer pairs for precise targeting
            if (lm.kind == LoopMotif::MULTILOOP) {
                for (int k : lm.child_lefts) {
                    pos_to_motifs[k].push_back(static_cast<int>(li));
                    pos_to_motifs[g.pt0[k]].push_back(static_cast<int>(li));
                }
            }
        }
    }

    // Precompute target pair tables (1-based) and cross-state bonuses
    std::vector<std::vector<short>> target_pt1(ns);
    std::vector<std::vector<std::pair<int, int>>> target_pairs(ns);
    std::vector<std::vector<double>> target_bonuses(ns, std::vector<double>(ns, 0.0));
    std::vector<char> req(ns, 0);
    for (int k = 0; k < ns; ++k) {
        req[k] = pz.is_state_required(k) ? 1 : 0;
        Vienna1Engine::pt0_to_pt1(pz.states[k].target_pt, target_pt1[k]);
        for (int i = 0; i < n; ++i) if (pz.states[k].target_pt[i] > i) target_pairs[k].push_back({i, pz.states[k].target_pt[i]});
    }
    for (int m = 0; m < ns; ++m) {
        for (int k = 0; k < ns; ++k) {
            if (m == k) {
                target_bonuses[k][k] = state_bonus_mag(pz.states[k].target_pt, pz.states[k]);
            } else if (pz.states[k].uses_loop_site() && pz.states[k].loop.valid &&
                       has_site(pz.states[m].target_pt, pz.states[k].loop)) {
                target_bonuses[m][k] = pz.states[k].bonus_pos * 0.01;
            }
        }
    }

    // LRU recent non-target folds (cap 16 for switches = exact microswitch20; 128 for single-state v2/u1 screening)
    struct RivalEntry {
        std::string st;
        std::vector<int> pt0;
        std::vector<short> pt1;
        std::vector<std::pair<int, int>> pairs;
        std::vector<double> bonuses;
    };
    std::deque<RivalEntry> recent;
    const size_t MAX_RECENT = is_switch ? 16 : (has_v_pt ? 128 : (is_ef ? 64 : 24));
    const size_t PROBE_RECENT_CAP = is_switch ? 16 : (has_v_pt ? 48 : 24);

    auto push_recent = [&](const std::string& st, const std::vector<int>& pt0, const std::vector<double>& bonuses) {
        for (int m = 0; m < ns; ++m) if (st == pz.states[m].target) return;
        for (auto it = recent.begin(); it != recent.end(); ++it) {
            if (it->st == st) {
                RivalEntry tmp = std::move(*it);
                recent.erase(it);
                recent.push_back(std::move(tmp));
                return;
            }
        }
        RivalEntry rv;
        rv.st = st;
        rv.pt0 = pt0;
        Vienna1Engine::pt0_to_pt1(pt0, rv.pt1);
        for (int i = 0; i < n; ++i) if (pt0[i] > i) rv.pairs.push_back({i, pt0[i]});
        rv.bonuses = bonuses;
        if (recent.size() >= MAX_RECENT) recent.pop_front();
        recent.push_back(std::move(rv));
    };

    EternaFoldParams::ViterbiWS vws;
    EternaFoldParams::ViterbiWS64 vws64;
    std::vector<int> ef_x, ef_tid;
    std::vector<short> S, S1;

    auto fast_energy_pt = [&](const std::string& seq, short* pt1, const std::vector<int>& pt0) -> double {
        if (is_v1) return hub.v1.energy_pt_cc(seq, pt1, S.data(), S1.data()) * 0.01;
        if (is_v2) return hub.v2.energy_pt_cc(seq, pt1, S.data(), S1.data()) * 0.01;
        return -hub.ef.target_score_ws(seq, pt0, ef_x, ef_tid);
    };

    auto fold_state = [&](const std::string& seq, int k, std::string& out_st, double& out_e) -> bool {
        const auto& st = pz.states[k];
        if (is_v1) {
            if (st.uses_loop_site())
                return hub.v1.fold_site(seq, st.loop.i, st.loop.p, st.loop.j, st.loop.q, st.bonus_pos, out_st, out_e);
            return hub.v1.fold(seq, out_st, out_e);
        }
        if (is_v2) {
            if (st.uses_loop_site())
                return hub.v2.fold_site(seq, st.loop.i, st.loop.p, st.loop.j, st.loop.q, st.bonus_pos, out_st, out_e);
            return hub.v2.fold(seq, out_st, out_e);
        }
        if (is_ef) {
            std::vector<int> ppt;
            double sc = hub.ef.viterbi_fold(seq, ppt, vws);
            out_st = brackets_from_pt(ppt);
            out_e = -sc;
            return true;
        }
        if (is_lfe) {
            double sc = 0.0;
            if (!hub.lfe.fold(seq, out_st, sc)) return false;
            out_e = -sc;
            return true;
        }
        return false;
    };

    struct ProbeOut {
        bool accepted = false;
        bool solved = false;
        double cost = 1e9;
        double gap = 1e9;
        int dist = 999999;
        std::vector<std::string> preds;
        std::vector<std::vector<int>> pred_pts;
        std::vector<std::string> reasons;
    };

    auto finish_solved = [&](const std::string& s, const char* stage) {
        stop_flag.store(true);
        out.solved = true; out.seq = s; out.bp = 0; out.gap = 0.0; out.stage = stage;
        out.reasons.clear();
    };

    // Exact early-rejection Metropolis probe (microswitch20_scratch_g02.py lines 174-213)
    double lfe_slack = is_lfe ? 0.10 : 0.0;
    auto probe = [&](const std::string& seq, double cutoff, ProbeOut& pr, bool allow_verify = true) -> bool {
        pr = ProbeOut{};
        bool full = (cutoff > 1e7);
        if (has_v_pt) Vienna1Engine::encode_seq(seq, S, S1);

        // 1. Target energies & initial lower bound across canonical target states
        std::vector<double> t_e(ns, 0.0);
        std::vector<char> t_can(ns, 1);
        for (int m = 0; m < ns; ++m) {
            for (const auto& bp : target_pairs[m]) {
                if (!is_canonical(seq[bp.first], seq[bp.second])) { t_can[m] = 0; break; }
            }
            if (t_can[m]) t_e[m] = fast_energy_pt(seq, target_pt1[m].data(), pz.states[m].target_pt);
            else t_e[m] = 1e5;
        }
        double target_sum = 0.0;
        std::vector<double> best(ns, 1e9);
        for (int k = 0; k < ns; ++k) {
            if (!req[k]) continue;
            target_sum += (t_e[k] - target_bonuses[k][k]);
            for (int m = 0; m < ns; ++m) {
                if (!t_can[m]) continue;
                double v = t_e[m] - target_bonuses[m][k];
                if (v < best[k]) best[k] = v;
            }
        }
        auto cur_lb = [&]() -> double {
            double bs = 0.0;
            for (int k = 0; k < ns; ++k) if (req[k]) bs += best[k];
            return target_sum - bs;
        };
        if (!full && cur_lb() > cutoff + lfe_slack) return false;

        // 2. Screen against LRU recent folds (zero fold calls!)
        size_t r_checked = 0;
        for (auto it = recent.rbegin(); it != recent.rend() && r_checked < PROBE_RECENT_CAP; ++it, ++r_checked) {
            bool can = true;
            for (const auto& bp : it->pairs) {
                if (!is_canonical(seq[bp.first], seq[bp.second])) { can = false; break; }
            }
            if (!can) continue;
            double e = fast_energy_pt(seq, const_cast<short*>(it->pt1.data()), it->pt0);
            for (int k = 0; k < ns; ++k) {
                if (!req[k]) continue;
                double v = e - it->bonuses[k];
                if (v < best[k]) best[k] = v;
            }
            if (!full && cur_lb() > cutoff + lfe_slack) return false;
        }

        // 3. Exact state-by-state fold with early abort
        pr.preds.resize(ns);
        pr.pred_pts.resize(ns);
        int dist = 0;
        std::string cached_mfe;
        double cached_mfe_e = 0.0;
        bool has_mfe = false;
        std::vector<double> p_bon(ns, 0.0);

        for (int k = 0; k < ns; ++k) {
            if (!req[k]) {
                pr.preds[k] = pz.states[k].target;
                pr.pred_pts[k] = pz.states[k].target_pt;
                continue;
            }
            std::string pst; double pe = 0.0;
            bool needs_plain = !pz.states[k].uses_loop_site();
            if (needs_plain && has_mfe) {
                pst = cached_mfe; pe = cached_mfe_e;
            } else {
                if (!fold_state(seq, k, pst, pe)) return false;
                if (needs_plain) { cached_mfe = pst; cached_mfe_e = pe; has_mfe = true; }
                ++out.evals;
            }
            double pe_plain = pe;
            if (pz.states[k].uses_old_site()) {
                pst = is_v1 ? hub.v1.old_site_fold(seq, pz.states[k], pst) : hub.v2.old_site_fold(seq, pz.states[k], pst);
                pe_plain = is_v1 ? hub.v1.energy_quiet(seq, pst) : hub.v2.energy_quiet(seq, pst);
                pe = hub.state_energy(pz, seq, k, pst);
            }
            pr.preds[k] = pst;
            try { pr.pred_pts[k] = pair_table(pst); } catch (...) { return false; }
            std::fill(p_bon.begin(), p_bon.end(), 0.0);
            for (int o = 0; o < ns; ++o) {
                if (pz.states[o].uses_loop_site() && pz.states[o].loop.valid &&
                    has_site(pr.pred_pts[k], pz.states[o].loop)) {
                    p_bon[o] = pz.states[o].bonus_pos * 0.01;
                }
            }
            push_recent(pst, pr.pred_pts[k], p_bon);
            // Undo bonus of state k before updating lower bounds of other states
            for (int o = 0; o < ns; ++o) {
                if (!req[o]) continue;
                if (o == k && pz.states[k].uses_old_site()) {
                    if (pe < best[k]) best[k] = pe;
                } else {
                    double v = pz.states[k].uses_old_site() ? (pe_plain - p_bon[o]) : (pe + p_bon[k] - p_bon[o]);
                    if (v < best[o]) best[o] = v;
                }
            }
            dist += bp_distance(pz.states[k].target_pt, pr.pred_pts[k]);
            double gap_now = std::max(0.0, cur_lb());
            double cost_now = gap_now + 0.008 * dist;
            if (!full && cost_now > cutoff) return false;
        }

        pr.accepted = true;
        pr.dist = dist;
        pr.gap = std::round(std::max(0.0, cur_lb()) * 100.0) / 100.0;
        pr.cost = pr.gap + 0.008 * dist;

        if (dist == 0 && allow_verify) {
            auto fails = check_failures(pz, seq, pr.preds);
            if (fails.empty()) {
                if (is_ef) {
                    // Fast in-process double Viterbi pre-check avoids subprocess overhead on float tie-breaks
                    std::vector<int> ppt64;
                    hub.ef.viterbi_fold_exact(seq, ppt64, vws64);
                    int d64 = bp_distance(pz.states[0].target_pt, ppt64);
                    if (d64 > 0) {
                        pr.dist = d64;
                        pr.preds[0] = brackets_from_pt(ppt64);
                        pr.pred_pts[0] = ppt64;
                        pr.reasons.push_back("SHAPE,0: pred != target");
                        return true;
                    }
                    EvalResult exact = hub.evaluate(pz, seq, /*use_external_cf=*/true, &vws);
                    if (exact.solved) { pr.solved = true; return true; }
                    pr.dist = exact.bp;
                    pr.gap = exact.gap;
                    pr.cost = pr.gap + 0.008 * pr.dist;
                    pr.reasons = exact.reasons;
                    pr.preds = exact.preds;
                } else {
                    pr.solved = true;
                    return true;
                }
            } else {
                pr.reasons = fails;
            }
        } else if (dist > 0) {
            pr.reasons.push_back("SHAPE,0: pred != target");
        }
        return true;
    };

    // Fading sequence bias (gentle anti-G/U/C loop bias for low-GC/high-GU singles; C is poison when max_gc==0!)
    bool low_gc_high_gu_single = (!is_switch && constrained_single && qb.hi[0] <= 10 && qb.lo[2] >= 6);
    auto seq_bias = [&](const std::string& s) -> double {
        if (constrained_single) {
            if (!low_gc_high_gu_single) return 0.0;
            double b = 0.0;
            double c_pen = (qb.hi[0] == 0) ? 0.22 : (qb.hi[0] <= 5 ? 0.14 : 0.08);
            for (int u : free_u) {
                char c = s[u];
                if (c == 'U') b += 0.10;
                else if (c == 'G') b += 0.12;
                else if (c == 'C') b += c_pen;
            }
            return b;
        }
        double b = 0.0;
        for (const auto& e : union_edges) {
            char c = s[e.first];
            if (c == 'U' || c == 'C') b += 0.075;
        }
        for (char c : s) if (c == 'U') b += 0.15;
        for (int u : free_unpaired) if (s[u] != 'A') b += 0.16;
        return b;
    };

    auto build_focus = [&](const ProbeOut& pr, std::vector<int>& focus_g,
                           std::vector<int>& bad_pl, std::vector<int>& bad_u, std::vector<int>& bad_loops,
                           std::vector<char>& is_bad_pos) {
        std::set<int> fg, bpl, bu, bl;
        is_bad_pos.assign(n, 0);
        for (int k = 0; k < ns; ++k) {
            if (!req[k] || k >= static_cast<int>(pr.pred_pts.size())) continue;
            const auto& ppt = pr.pred_pts[k];
            const auto& tpt = pz.states[k].target_pt;
            for (int i = 0; i < n; ++i) {
                if (ppt[i] != tpt[i]) {
                    is_bad_pos[i] = 1;
                    if (tpt[i] >= 0) is_bad_pos[tpt[i]] = 1;
                    if (ppt[i] >= 0) is_bad_pos[ppt[i]] = 1;
                    for (int p = std::max(0, i - 1); p <= std::min(n - 1, i + 1); ++p) {
                        if (group_at[p] >= 0) fg.insert(group_at[p]);
                    }
                    for (int p = std::max(0, i - 3); p <= std::min(n - 1, i + 3); ++p) {
                        if (pz.locked[p]) continue;
                        if (g.pt0[p] < 0) bu.insert(p);
                        else {
                            int l = std::min(p, g.pt0[p]), r = std::max(p, g.pt0[p]);
                            if (!pz.locked[l] && !pz.locked[r]) bpl.insert(l);
                        }
                    }
                    if (!is_switch) {
                        for (int lid : pos_to_motifs[i]) bl.insert(lid);
                    }
                }
            }
        }
        focus_g.assign(fg.begin(), fg.end());
        bad_pl.assign(bpl.begin(), bpl.end());
        bad_u.assign(bu.begin(), bu.end());
        bad_loops.assign(bl.begin(), bl.end());
    };

    // Bounded dedup sets so endgame/enum don't refold the same sequences or loop endlessly
    std::unordered_set<std::string> tried_endgame;
    std::unordered_set<std::string> enum_done;
    auto remember_tried = [&](const std::string& s) -> bool {
        if (tried_endgame.size() > 8192) tried_endgame.clear();
        return tried_endgame.insert(s).second;
    };

    // Cheap target-minus-worst-rival energy gap across ALL LRU rivals (exact canonicality check!)
    auto screen_gap = [&](const std::string& s, double& out_et) -> double {
        if (!all_target_pairs_canonical(s, target_pairs[0])) { out_et = 1e9; return 1e9; }
        if (has_v_pt) Vienna1Engine::encode_seq(s, S, S1);
        double et = fast_energy_pt(s, target_pt1[0].data(), pz.states[0].target_pt);
        out_et = et;
        double worst_gp = -1e9;
        for (auto it = recent.rbegin(); it != recent.rend(); ++it) {
            bool can = true;
            for (const auto& bp : it->pairs) {
                if (!is_canonical(s[bp.first], s[bp.second])) { can = false; break; }
            }
            if (!can) continue;
            double er = fast_energy_pt(s, const_cast<short*>(it->pt1.data()), it->pt0);
            double gp = et - er;
            if (gp > worst_gp) worst_gp = gp;
        }
        return worst_gp;
    };

    // Screen a candidate list against all LRU rivals, fold top survivors with dynamic rival pruning!
    auto eval_screened_batch = [&](std::vector<std::string>& raw_cands, std::string& cur, ProbeOut& cur_pr,
                                   std::string& best_seq, ProbeOut& best_pr, double r_end,
                                   int max_folds, double gap_slack, const char* stg, bool& improved_out) -> bool {
        improved_out = false;
        if (raw_cands.empty() || is_switch) return false;
        struct ScCand { double gp; double et; std::string s; };
        std::vector<ScCand> scored;
        scored.reserve(raw_cands.size());
        double cutoff_gp = cur_pr.gap + gap_slack;
        for (auto& s : raw_cands) {
            if (s == cur || tried_endgame.count(s)) continue;
            if (!target_comp_ok(pz, g, s)) continue;
            if (has_fast_pt) {
                double et = 0.0;
                double gp = screen_gap(s, et);
                if (gp > cutoff_gp) continue;
                scored.push_back({gp, et, std::move(s)});
            } else {
                scored.push_back({0.0, 0.0, std::move(s)});
            }
        }
        if (scored.empty()) return false;
        if (has_fast_pt) {
            std::sort(scored.begin(), scored.end(), [](const ScCand& a, const ScCand& b) {
                if (std::fabs(a.gp - b.gp) > 1e-4) return a.gp < b.gp;
                return a.et < b.et;
            });
        }
        int folds_done = 0;
        size_t start_recent = recent.size();
        for (size_t idx = 0; idx < scored.size() && folds_done < max_folds; ++idx) {
            if (now_sec() >= r_end || stop_flag.load()) return false;
            const auto& sc = scored[idx];
            if (tried_endgame.count(sc.s)) continue;
            // Dynamic re-screen against newly discovered rivals (cuts wasted folds dramatically!)
            if (has_fast_pt && recent.size() > start_recent) {
                double et = 0.0;
                double gp = screen_gap(sc.s, et);
                if (gp > cutoff_gp) continue;
            }
            remember_tried(sc.s);
            ProbeOut po;
            if (!probe(sc.s, 1e9, po)) continue;
            ++folds_done;
            if (po.solved) { finish_solved(sc.s, stg); return true; }
            if (po.dist < best_pr.dist || (po.dist == best_pr.dist && po.gap < best_pr.gap - 1e-6)) {
                best_seq = sc.s; best_pr = po;
            }
            if (po.dist < cur_pr.dist || (po.dist == cur_pr.dist && po.gap < cur_pr.gap - 1e-6)) {
                cur = sc.s; cur_pr = po;
                improved_out = true;
                return false;
            }
        }
        return false;
    };

    // Helper: pick top well-folded donor pairs per kind (0=GC, 1=AU, 2=GU) outside excluded set
    auto get_top_donors = [&](const std::string& s, const std::vector<char>& is_bad_pos,
                              const std::set<int>& excl, int per_kind, std::vector<int> out_d[3]) {
        for (int k = 0; k < 3; ++k) out_d[k].clear();
        std::vector<std::pair<double, int>> cands[3];
        for (int d : free_pl) {
            if (excl.count(d)) continue;
            int dj = g.pt0[d];
            int dk = pair_kind(s[d], s[dj]);
            if (dk < 0 || dk >= 3) continue;
            double score = pair_donor_w[d] / (0.6 + (is_bad_pos[d] ? 2.5 : 0.0) + (is_bad_pos[dj] ? 2.5 : 0.0));
            cands[dk].push_back({-score, d});
        }
        for (int k = 0; k < 3; ++k) {
            std::sort(cands[k].begin(), cands[k].end());
            int lim = (per_kind <= 0) ? static_cast<int>(cands[k].size())
                                      : std::min<int>(per_kind, static_cast<int>(cands[k].size()));
            for (int i = 0; i < lim; ++i) out_d[k].push_back(cands[k][i].second);
        }
    };

    // Structured loop-boost + closing-pair + quota-swap endgame sweep (single-state bp <= 12)
    auto endgame_sweep = [&](std::string& cur, ProbeOut& cur_pr, std::string& best_seq, ProbeOut& best_pr,
                             double r_end, const std::vector<int>& bad_pl, const std::vector<int>& bad_u,
                             const std::vector<int>& bad_loops, const std::vector<char>& is_bad_pos, bool deep) -> bool {
        if (is_switch || cur_pr.dist <= 0) return false;
        // Non-fast fallback (LinearFoldE): keep lightweight direct 1-opt to stay fast
        if (!has_fast_pt) {
            auto try_cand = [&](const std::string& c, const char* stg) -> int {
                if (tried_endgame.count(c) || !target_comp_ok(pz, g, c)) return 0;
                remember_tried(c);
                ProbeOut po;
                if (!probe(c, 1e9, po)) return 0;
                if (po.solved) { finish_solved(c, stg); return 2; }
                if (po.dist < best_pr.dist || (po.dist == best_pr.dist && po.gap < best_pr.gap - 1e-6)) {
                    best_seq = c; best_pr = po;
                }
                if (po.dist < cur_pr.dist || (po.dist == cur_pr.dist && po.gap < cur_pr.gap - 1e-6)) {
                    cur = c; cur_pr = po; return 1;
                }
                return 0;
            };
            for (int i : bad_pl) {
                if (now_sec() >= r_end || stop_flag.load()) return false;
                int j = g.pt0[i]; if (cur[i] == cur[j]) continue;
                std::string c = cur; std::swap(c[i], c[j]);
                int rc = try_cand(c, "endgame_flip");
                if (rc == 2) return true;
                if (rc == 1) return false;
            }
            for (int pos : bad_u) {
                if (now_sec() >= r_end || stop_flag.load()) return false;
                for (char nb : {'A', 'C', 'G', 'U'}) {
                    if (nb == cur[pos]) continue;
                    std::string c = cur; c[pos] = nb;
                    int rc = try_cand(c, "endgame_loop");
                    if (rc == 2) return true;
                    if (rc == 1) return false;
                }
            }
            return false;
        }

        std::vector<std::string> cands;
        cands.reserve(2048);
        std::unordered_set<std::string> seen_gen;
        seen_gen.reserve(2048);
        auto add_gen = [&](const std::string& c) {
            if (c == cur) return;
            if (qb.has_consec && !check_consec_ok(c, pz.con.max_consec)) return;
            if (seen_gen.insert(c).second) cands.push_back(c);
        };

        // 1. Single closing-pair flips & slack kind changes on bad_pl
        int cur_cnt[3] = {0, 0, 0};
        count_pairs(cur, g.pt0, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
        static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
        for (int i : bad_pl) {
            int j = g.pt0[i];
            if (cur[i] != cur[j]) {
                std::string c = cur; std::swap(c[i], c[j]); add_gen(c);
            }
            int old_k = pair_kind(cur[i], cur[j]);
            for (int nk = 0; nk < 3; ++nk) {
                if (nk == old_k || !qb.is_pair_allowed_kind(nk)) continue;
                if (!constrained_single || qb.kind_allowed_single(old_k, nk, cur_cnt)) {
                    for (int o = 0; o < 2; ++o) {
                        std::string c = cur; c[i] = KP[nk][o][0]; c[j] = KP[nk][o][1]; add_gen(c);
                    }
                }
            }
        }

        // 2. Single-base edits on bad_u
        for (int pos : bad_u) {
            for (char nb : {'A', 'C', 'G', 'U'}) {
                if (nb == cur[pos]) continue;
                std::string c = cur; c[pos] = nb; add_gen(c);
            }
        }

        // 3. Systematic loop-boost & closing-pair proposals on affected motifs (hairpin, 1x1, 1x2, 2x2, bulge, multiloop)
        int max_motifs = deep ? 8 : 5;
        int m_done = 0;
        for (int lid : bad_loops) {
            if (m_done >= max_motifs || cands.size() >= 3500) break;
            generate_motif_candidates(cur, motifs[lid], pz, g, qb, free_pl, pair_donor_w,
                                      constrained_single, cands, seen_gen, deep ? 6 : 3);
            ++m_done;
        }

        // 4. Quota-preserving 2-pair swaps (GC<->AU/GU, GU<->AU, ALL 4 orientations!) from well-folded stems to bad_pl
        if (free_pl.size() >= 2 && !bad_pl.empty()) {
            std::set<int> excl;
            std::vector<int> donors[3];
            int per_k = (deep && free_pl.size() <= 100 && bad_pl.size() <= 12) ? 0 : (deep ? 14 : 8);
            get_top_donors(cur, is_bad_pos, excl, per_k, donors);
            for (int i1 : bad_pl) {
                if (cands.size() >= 4500) break;
                int j1 = g.pt0[i1];
                int k1 = pair_kind(cur[i1], cur[j1]);
                for (int k2 = 0; k2 < 3; ++k2) {
                    if (k2 == k1) continue;
                    for (int i2 : donors[k2]) {
                        if (i2 == i1) continue;
                        int j2 = g.pt0[i2];
                        char a1 = cur[i1], b1 = cur[j1], a2 = cur[i2], b2 = cur[j2];
                        for (int fl = 0; fl < 4; ++fl) {
                            std::string c = cur;
                            c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                            c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                            add_gen(c);
                        }
                        if (cands.size() >= 4500) break;
                    }
                }
            }
        }

        bool imp = false;
        int max_folds = deep ? 40 : 18;
        if (eval_screened_batch(cands, cur, cur_pr, best_seq, best_pr, r_end, max_folds, 0.75, "endgame_v2", imp))
            return true;
        return false;
    };

    // Misfold-targeted exact local block enumeration (single-state Vienna/Vienna2/EternaFold, bp <= 8)
    auto exact_local_enum = [&](std::string& cur, ProbeOut& cur_pr, std::string& best_seq, ProbeOut& best_pr,
                                double r_end, const std::vector<int>& bad_loops,
                                const std::vector<char>& is_bad_pos) -> bool {
        if (is_switch || !has_fast_pt || recent.empty() || cur_pr.dist <= 0 || cur_pr.dist > 8) return false;
        if (enum_done.count(cur)) return false;
        if (enum_done.size() > 512) enum_done.clear();
        enum_done.insert(cur);

        // Identify connected failing clusters (bases with pred_pt[i] != target_pt[i] within distance 2)
        const auto& tpt = pz.states[0].target_pt;
        const auto& ppt = cur_pr.pred_pts[0];
        std::vector<int> defect_pos;
        for (int i = 0; i < n; ++i) if (ppt[i] != tpt[i]) defect_pos.push_back(i);
        if (defect_pos.empty()) return false;

        // Gather exact failing neighborhood: defect closing pairs + 1-2 flanking pairs/loops
        std::set<int> cp_set, up_set, nb_all;
        for (int p : defect_pos) {
            for (int q = std::max(0, p - 2); q <= std::min(n - 1, p + 2); ++q) {
                nb_all.insert(q);
                if (pz.locked[q]) continue;
                if (tpt[q] < 0) {
                    if (std::abs(q - p) <= 1) up_set.insert(q);
                } else {
                    int l = std::min(q, tpt[q]), r = std::max(q, tpt[q]);
                    if (!pz.locked[l] && !pz.locked[r]) cp_set.insert(l);
                }
            }
        }
        for (int lid : bad_loops) {
            const auto& lm = motifs[lid];
            if (!pz.locked[lm.i] && !pz.locked[lm.j]) cp_set.insert(lm.i);
            if (lm.p >= 0 && !pz.locked[lm.p] && !pz.locked[lm.q]) cp_set.insert(lm.p);
            for (int x : lm.flank_pos) if (!pz.locked[x]) up_set.insert(x);
        }

        // Prioritize directly mismatched pairs first, then adjacent closing pairs (keep top 4)
        std::vector<int> cp_list(cp_set.begin(), cp_set.end());
        std::sort(cp_list.begin(), cp_list.end(), [&](int a, int b) {
            int ja = tpt[a], jb = tpt[b];
            int da = (ppt[a] != ja) ? 0 : 1;
            int db = (ppt[b] != jb) ? 0 : 1;
            if (da != db) return da < db;
            return pair_need_w[a] > pair_need_w[b];
        });
        if (cp_list.size() > 4) cp_list.resize(4);

        // Prioritize directly defective unpaired bases and loop corners on BOTH 5' and 3' sides of the defect!
        auto min_def_dist = [&](int pos) -> int {
            int best_d = 1000000;
            for (int p : defect_pos) {
                int d = std::abs(pos - p);
                if (d < best_d) best_d = d;
            }
            return best_d;
        };
        std::vector<int> up_list(up_set.begin(), up_set.end());
        std::sort(up_list.begin(), up_list.end(), [&](int a, int b) {
            int da = (ppt[a] != tpt[a]) ? 0 : 1;
            int db = (ppt[b] != tpt[b]) ? 0 : 1;
            if (da != db) return da < db;
            int ma = min_def_dist(a), mb = min_def_dist(b);
            if (ma != mb) return ma < mb;
            // Tie-break to prefer balanced 5' and 3' corner coverage around defect
            return a < b;
        });
        // If bp <= 2 and defect_pos spans two distant strands (e.g. closing pair (i,j)),
        // ensure both sides of the defect are represented in the top 4 unpaired positions!
        if (up_list.size() > 4) {
            std::vector<int> balanced;
            std::set<int> chosen;
            for (int p : defect_pos) {
                for (int q : {p - 1, p + 1}) {
                    if (balanced.size() >= 4) break;
                    if (up_set.count(q) && !chosen.count(q)) { balanced.push_back(q); chosen.insert(q); }
                }
            }
            for (int u : up_list) {
                if (balanced.size() >= 4) break;
                if (!chosen.count(u)) { balanced.push_back(u); chosen.insert(u); }
            }
            up_list = std::move(balanced);
        }
        if (cp_list.empty() && up_list.empty()) return false;

        int max_cands = (cur_pr.dist <= 2 && n <= 160) ? 8192 : (n <= 260 ? 4096 : 2048);
        std::vector<std::string> cands;
        cands.reserve(max_cands);
        std::unordered_set<std::string> seen_gen;
        seen_gen.reserve(max_cands);
        auto add_gen = [&](const std::string& c) {
            if (static_cast<int>(cands.size()) >= max_cands || c == cur) return;
            if (qb.has_consec && !check_consec_ok(c, pz.con.max_consec)) return;
            if (seen_gen.insert(c).second) cands.push_back(c);
        };

        // Pick unpaired base alphabet respecting hard GC/AU/GU restrictions
        std::string alpha = "AGUC";
        if (qb.hi[0] == 0 && qb.hi[2] == 0) alpha = "ACU";
        int cur_cnt[3] = {0, 0, 0};
        count_pairs(cur, tpt, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
        static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};

        // Enumerate up_list cartesian product (size <= 3 for wide alpha, 4 if tight)
        auto enum_up = [&](const std::string& base, size_t max_u, const std::string& alph) {
            size_t nu = std::min(max_u, up_list.size());
            if (nu == 0) { add_gen(base); return; }
            std::string s = base;
            auto dfs = [&](auto&& self, size_t k) -> void {
                if (static_cast<int>(cands.size()) >= max_cands) return;
                if (k == nu) { add_gen(s); return; }
                int pos = up_list[k];
                char old = s[pos];
                for (char ch : alph) {
                    s[pos] = ch;
                    self(self, k + 1);
                    if (static_cast<int>(cands.size()) >= max_cands) { s[pos] = old; return; }
                }
                s[pos] = old;
            };
            dfs(dfs, 0);
        };

        // Mode A: Exact enumeration over closing-pair orientations (2^|cp|) x flanking unpaired bases
        int n_cp_a = std::min<int>(3, static_cast<int>(cp_list.size()));
        int orient_masks = (1 << n_cp_a);
        size_t max_u_a = (n_cp_a >= 3) ? 3 : ((up_list.size() >= 4 && cur_pr.dist <= 2 && n <= 160) ? 4 : 3);
        for (int mask = 0; mask < orient_masks && static_cast<int>(cands.size()) < max_cands; ++mask) {
            std::string base = cur;
            for (int b = 0; b < n_cp_a; ++b) {
                if (mask & (1 << b)) {
                    int i = cp_list[b], j = tpt[i];
                    std::swap(base[i], base[j]);
                }
            }
            enum_up(base, max_u_a, alpha);
        }

        // Mode B: Upgrade each failing closing pair (via slack OR top well-folded donor swaps) x flanking bases
        std::set<int> excl(cp_list.begin(), cp_list.end());
        std::vector<int> donors[3];
        get_top_donors(cur, is_bad_pos, excl, (cur_pr.dist <= 2 ? 6 : 4), donors);
        size_t max_u_b = (cur_pr.dist <= 2 && n <= 160) ? 3 : 2;
        for (int i1 : cp_list) {
            if (static_cast<int>(cands.size()) >= max_cands) break;
            int j1 = tpt[i1];
            int k1 = pair_kind(cur[i1], cur[j1]);
            for (int nk = 0; nk < 3; ++nk) {
                if (nk == k1 || !qb.is_pair_allowed_kind(nk)) continue;
                if (!constrained_single || qb.kind_allowed_single(k1, nk, cur_cnt)) {
                    for (int o = 0; o < 2; ++o) {
                        std::string base = cur;
                        base[i1] = KP[nk][o][0]; base[j1] = KP[nk][o][1];
                        enum_up(base, max_u_b, alpha);
                    }
                } else if (k1 >= 0) {
                    for (int i2 : donors[nk]) {
                        int j2 = tpt[i2];
                        char a1 = cur[i1], b1 = cur[j1], a2 = cur[i2], b2 = cur[j2];
                        for (int fl = 0; fl < 4; ++fl) {
                            std::string base = cur;
                            base[i1] = (fl & 1) ? b2 : a2; base[j1] = (fl & 1) ? a2 : b2;
                            base[i2] = (fl & 2) ? b1 : a1; base[j2] = (fl & 2) ? a1 : b1;
                            enum_up(base, std::min<size_t>(2, max_u_b), alpha);
                            if (static_cast<int>(cands.size()) >= max_cands) break;
                        }
                        if (static_cast<int>(cands.size()) >= max_cands) break;
                    }
                }
            }
        }

        // Mode C (bp <= 4): joint 2-pair swaps inside cp_list (+ optional 2 flanking bases)
        if (cur_pr.dist <= 4 && cp_list.size() >= 2 && static_cast<int>(cands.size()) < max_cands) {
            for (size_t a = 0; a < cp_list.size(); ++a) {
                for (size_t b = a + 1; b < cp_list.size(); ++b) {
                    int i1 = cp_list[a], j1 = tpt[i1];
                    int i2 = cp_list[b], j2 = tpt[i2];
                    if (pair_kind(cur[i1], cur[j1]) == pair_kind(cur[i2], cur[j2])) continue;
                    char a1 = cur[i1], b1 = cur[j1], a2 = cur[i2], b2 = cur[j2];
                    for (int fl = 0; fl < 4; ++fl) {
                        std::string base = cur;
                        base[i1] = (fl & 1) ? b2 : a2; base[j1] = (fl & 1) ? a2 : b2;
                        base[i2] = (fl & 2) ? b1 : a1; base[j2] = (fl & 2) ? a1 : b1;
                        enum_up(base, 2, alpha);
                    }
                }
            }
        }

        bool imp = false;
        int max_folds = (cur_pr.dist <= 2 && n <= 160) ? 64 : (n <= 260 ? 36 : 16);
        if (eval_screened_batch(cands, cur, cur_pr, best_seq, best_pr, r_end, max_folds, 0.80, "exact_local_enum", imp))
            return true;
        return false;
    };

    // Main restart loop + u1 seed repair & exhaustive bp=1..8 motif polisher
    bool has_best = !out.seq.empty();
    std::string best_seq = out.seq;
    ProbeOut best_pr;
    best_pr.dist = has_best ? out.bp : 999999;
    best_pr.gap = has_best ? out.gap : 1e9;
    best_pr.cost = best_pr.gap + 0.008 * best_pr.dist;
    best_pr.reasons = out.reasons;
    int best_tviol = has_best ? (constrained_single ? eq.total_viol(pz, g, best_seq) : 0) : 999999;

    // Shared u1 SingleVContext wrapper so SA and polisher share the exact rival cache!
    // Supports Vienna1 (ENG_V1), Vienna2 (ENG_V2), AND native EternaFold (ENG_EF)!
    bool is_old_apt0 = (!is_switch && pz.states[0].uses_old_site());
    bool is_v_apt0 = (!is_switch && pz.states[0].uses_loop_site());
    bool u1_supported = (!is_switch && !pz.states[0].has_pk &&
                         ((has_v_pt && (pz.states[0].type == "single" || is_v_apt0 || is_old_apt0)) ||
                          (is_ef && pz.states[0].type == "single")));
    u1::EngineMode u1_emode = is_ef ? u1::ENG_EF : (is_v1 ? u1::ENG_V1 : u1::ENG_V2);
    std::unordered_set<std::string> u1_polish_done;
    auto run_u1_polisher = [&](std::string& cur, ProbeOut& cur_pr, double p_deadline,
                               int max_rounds, bool allow_plat, const char* fallback_stage) -> bool {
        if (!u1_supported || is_old_apt0) return false;
        if (cur_pr.dist <= 0 && !constrained_single) return false;
        if (cur_pr.dist > (is_ef ? 22 : (n >= 600 ? 14 : 10))) return false;
        if (!allow_plat && u1_polish_done.count(cur)) return false;
        if (u1_polish_done.size() > 1024) u1_polish_done.clear();
        u1_polish_done.insert(cur);

        u1::SingleVContext uctx(pz, g, eq, motifs, pos_to_motifs, pair_need_w, pair_donor_w,
                                hub, is_v1, stop_flag, &out.evals, u1_emode, true);
        uctx.max_rivals = is_ef ? (n <= 600 ? 64 : 32) : 128;
        for (const auto& rv : recent) uctx.add_rival(rv.st, rv.pt0);

        u1::PolisherState cur_ps;
        cur_ps.seq = cur;
        cur_ps.pred = cur_pr.preds.empty() ? "" : cur_pr.preds[0];
        cur_ps.pred_pt = cur_pr.pred_pts.empty() ? std::vector<int>() : cur_pr.pred_pts[0];
        cur_ps.bp = cur_pr.dist;
        cur_ps.tviol = eq.total_viol(pz, g, cur);
        cur_ps.gap = cur_pr.gap;
        cur_ps.et = uctx.target_energy(cur);
        cur_ps.reasons = cur_pr.reasons;
        u1::PolisherState best_ps = cur_ps;
        if (cur_ps.pred_pt.empty()) uctx.fold_eval(cur, cur_ps, "u1_init"), best_ps = cur_ps;
        if (cur_ps.solved) {
            finish_solved(cur_ps.seq, fallback_stage);
            return true;
        }

        bool solved = u1::polish_near_miss_u1(uctx, cur_ps, best_ps, p_deadline, max_rounds, allow_plat);
        // Sync discovered rivals back to SA LRU cache
        std::vector<double> zbon(ns, 0.0);
        for (const auto& rv : uctx.rivals) push_recent(rv.st, rv.pt0, zbon);

        if (solved && best_ps.solved) {
            std::string stg = best_ps.stage.empty() ? std::string(fallback_stage) : best_ps.stage;
            finish_solved(best_ps.seq, stg.c_str());
            return true;
        }
        auto sync_ps = [&](const u1::PolisherState& ps, std::string& dst_s, ProbeOut& dst_p) {
            dst_s = ps.seq;
            dst_p = ProbeOut{};
            dst_p.accepted = true;
            dst_p.dist = ps.bp;
            dst_p.gap = ps.gap;
            dst_p.cost = ps.gap + 0.008 * ps.bp;
            dst_p.preds = {ps.pred};
            dst_p.pred_pts = {ps.pred_pt};
            dst_p.reasons = ps.reasons;
        };
        int cur_tv = eq.total_viol(pz, g, cur);
        if (cur_ps.tviol < cur_tv || (cur_ps.tviol == cur_tv &&
            (cur_ps.bp < cur_pr.dist || (cur_ps.bp == cur_pr.dist && cur_ps.gap < cur_pr.gap - 1e-6)))) {
            sync_ps(cur_ps, cur, cur_pr);
        }
        if (best_ps.tviol < best_tviol || (best_ps.tviol == best_tviol &&
            (best_ps.bp < best_pr.dist || (best_ps.bp == best_pr.dist && best_ps.gap < best_pr.gap - 1e-6)))) {
            best_tviol = best_ps.tviol;
            sync_ps(best_ps, best_seq, best_pr);
            has_best = true;
        }
        return false;
    };

    // Optional multi-seed --init-seq / --init-tsv seed repair & direct exhaustive polishing
    // Supports Vienna1, Vienna2, AND native EternaFold (plus comma-separated or multi-row TSV seeds!)
    std::string repaired_seed_for_r0;
    if (has_any_init && !is_switch && (has_v_pt || is_ef) && !pz.states[0].has_pk && worker_id == 0) {
        u1::SingleVContext uctx(pz, g, eq, motifs, pos_to_motifs, pair_need_w, pair_donor_w,
                                hub, is_v1, stop_flag, &out.evals, u1_emode, true);
        uctx.max_rivals = is_ef ? (n <= 600 ? 64 : 32) : 128;
        double seed_dl = polish_only ? deadline : std::min(deadline, now_sec() + std::max(8.0, (deadline - now_sec()) * 0.60));

        // Expand any comma/semicolon-separated seeds defensively & deduplicate
        std::vector<std::string> raw_seeds;
        for (const auto& iseq : init_seqs) {
            std::string tok;
            for (char c : iseq) {
                if (c == ',' || c == ';') {
                    if (static_cast<int>(tok.size()) == n && std::find(raw_seeds.begin(), raw_seeds.end(), tok) == raw_seeds.end())
                        raw_seeds.push_back(tok);
                    tok.clear();
                } else {
                    tok.push_back(c);
                }
            }
            if (!tok.empty() && (static_cast<int>(tok.size()) == n || raw_seeds.empty()) &&
                std::find(raw_seeds.begin(), raw_seeds.end(), tok) == raw_seeds.end())
                raw_seeds.push_back(tok);
        }

        int n_strats = (raw_seeds.size() <= 3) ? 3 : 2;
        u1::PolisherState best_seed_ps;
        std::vector<u1::PolisherState> rep_cands;
        std::unordered_set<std::string> seen_rep_raw;
        auto consider_seed_ps = [&](const u1::PolisherState& ps) {
            if (!has_best || uctx.better(ps, best_seed_ps)) {
                best_seed_ps = ps;
                has_best = true;
                best_tviol = ps.tviol;
                best_seq = ps.seq;
                best_pr = ProbeOut{};
                best_pr.accepted = true; best_pr.dist = ps.bp; best_pr.gap = ps.gap;
                best_pr.cost = ps.gap + 0.008 * ps.bp;
                best_pr.preds = {ps.pred}; best_pr.pred_pts = {ps.pred_pt};
                best_pr.reasons = ps.reasons;
            }
        };
        for (const auto& iseq : raw_seeds) {
            if (now_sec() >= seed_dl || stop_flag.load()) break;
            if (iseq.empty()) continue;
            // Fast path: evaluate raw seed first in case it is already feasible (or solved!)
            u1::PolisherState raw_ps;
            if (uctx.fold_eval(iseq, raw_ps, "u1_init_raw")) {
                if (raw_ps.solved) { finish_solved(raw_ps.seq, "u1_init_raw"); return; }
                consider_seed_ps(raw_ps);
                if (raw_ps.tviol == 0 && !is_ef && seen_rep_raw.insert(raw_ps.seq).second) {
                    rep_cands.push_back(raw_ps);
                    continue; // already feasible on V1/V2: skip redundant repair strategies!
                }
                // u1-v3: dedicated beam search repair for bp=0..2 quota-only misses (e.g. GC 1..5 over quota, GU/AU short)
                if (!is_ef && raw_ps.bp <= 2 && raw_ps.tviol > 0 && raw_ps.tviol <= 10 && n <= 450) {
                    double q_dl = polish_only ? std::min(seed_dl, now_sec() + std::max(6.0, (seed_dl - now_sec()) * 0.60))
                                              : std::min(seed_dl, now_sec() + 6.0);
                    u1::PolisherState q_best = best_seed_ps;
                    std::vector<u1::PolisherState> q_pool;
                    if (u1::repair_bp0_quota_u1(iseq, uctx, q_best, q_dl, &q_pool)) {
                        std::string stg = q_best.stage.empty() ? "u1_bp0_quota" : ("u1_seed_" + q_best.stage);
                        finish_solved(q_best.seq, stg.c_str());
                        return;
                    }
                    consider_seed_ps(q_best);
                    for (auto& qp : q_pool) {
                        consider_seed_ps(qp);
                        if (seen_rep_raw.insert(qp.seq).second) rep_cands.push_back(qp);
                    }
                }
            }
            for (int s_id = 0; s_id < n_strats && now_sec() < seed_dl && !stop_flag.load(); ++s_id) {
                std::string rep = u1::repair_seed_to_feasible(iseq, uctx, s_id, rng, /*use_fold_feedback=*/(s_id != 1));
                std::vector<std::string> variants = {rep};
                if (is_ef && !uctx.triloop_locked.empty()) {
                    auto tl_beam = u1::smart_enforce_triloop_gc_u1(uctx, rep, std::min(seed_dl, now_sec() + 8.0), 3);
                    for (auto& tps : tl_beam) {
                        if (tps.solved) { finish_solved(tps.seq, "u1_smart_triloop_gc"); return; }
                        consider_seed_ps(tps);
                        if (seen_rep_raw.insert(tps.seq).second) rep_cands.push_back(tps);
                    }
                    int nsw = 0;
                    std::string rep_tl = u1::enforce_triloop_gc_u1(uctx, rep, &nsw);
                    if (nsw > 0 && rep_tl != rep) variants.push_back(rep_tl);
                }
                for (const auto& vseq : variants) {
                    if (now_sec() >= seed_dl || stop_flag.load()) break;
                    if (!seen_rep_raw.insert(vseq).second) continue;
                    u1::PolisherState ps;
                    if (!uctx.fold_eval(vseq, ps, "u1_seed_repair")) continue;
                    if (ps.solved) { finish_solved(ps.seq, "u1_seed_repair"); return; }
                    consider_seed_ps(ps);
                    rep_cands.push_back(ps);
                }
            }
        }
        std::sort(rep_cands.begin(), rep_cands.end(), [&](const u1::PolisherState& a, const u1::PolisherState& b) {
            return uctx.better(a, b);
        });
        std::unordered_set<std::string> seen_rep;
        int max_polish_seeds = static_cast<int>(std::min<size_t>(is_ef ? 4 : 6, rep_cands.size()));
        int polished = 0;
        for (auto& ps : rep_cands) {
            if (now_sec() >= seed_dl || stop_flag.load() || polished >= max_polish_seeds) break;
            if (!seen_rep.insert(ps.seq).second) continue;
            if (repaired_seed_for_r0.empty()) repaired_seed_for_r0 = ps.seq;
            if (!is_old_apt0 && ps.tviol == 0 && ps.bp <= (is_ef ? 22 : (n >= 600 ? 14 : 10)) && polished < max_polish_seeds) {
                ++polished;
                int rem_slots = std::max(1, max_polish_seeds - polished + 1);
                double per_seed_cap = std::max(is_ef ? 4.0 : 2.0, (seed_dl - now_sec()) / rem_slots);
                double ps_dl = (polished < max_polish_seeds) ? std::min(seed_dl, now_sec() + per_seed_cap) : seed_dl;
                u1::PolisherState cur_ps = ps;
                if (u1::polish_near_miss_u1(uctx, cur_ps, best_seed_ps, ps_dl, 16, true)) {
                    std::string stg = best_seed_ps.stage.empty() ? "u1_seed_polish" : ("u1_seed_" + best_seed_ps.stage);
                    finish_solved(best_seed_ps.seq, stg.c_str());
                    return;
                }
                if (uctx.better(best_seed_ps, cur_ps) || best_seed_ps.tviol < best_tviol ||
                    (best_seed_ps.tviol == best_tviol && (best_seed_ps.bp < best_pr.dist ||
                     (best_seed_ps.bp == best_pr.dist && best_seed_ps.gap < best_pr.gap - 1e-6)))) {
                    best_tviol = best_seed_ps.tviol;
                    best_seq = best_seed_ps.seq;
                    best_pr = ProbeOut{};
                    best_pr.accepted = true; best_pr.dist = best_seed_ps.bp; best_pr.gap = best_seed_ps.gap;
                    best_pr.cost = best_seed_ps.gap + 0.008 * best_seed_ps.bp;
                    best_pr.preds = {best_seed_ps.pred}; best_pr.pred_pts = {best_seed_ps.pred_pt};
                    best_pr.reasons = best_seed_ps.reasons;
                }
            }
        }
        std::vector<double> zbon(ns, 0.0);
        for (const auto& rv : uctx.rivals) push_recent(rv.st, rv.pt0, zbon);
        if (polish_only) {
            if (has_best) {
                out.seq = best_seq; out.bp = best_pr.dist; out.gap = best_pr.gap; out.reasons = best_pr.reasons;
                out.stage = (best_tviol == 0) ? "u1_polish_only_feasible" : "u1_polish_only_infeasible";
            }
            return;
        }
    } else if (polish_only && has_any_init) {
        // Non-Vienna/non-EF fallback for --polish-only
        out.seq = init_seqs[0];
        EvalResult er = hub.evaluate(pz, init_seqs[0]);
        ++out.evals;
        out.bp = er.bp; out.gap = er.gap; out.reasons = er.reasons; out.solved = er.solved;
        out.stage = er.solved ? "u1_init_solved" : "u1_polish_only_unsupported";
        return;
    }

    // If solve_au_lowgc left a near-miss (e.g. L=1350 GC<=5 at bp=1..14!), polish it immediately!
    if (worker_id == 0 && !is_switch && has_v_pt && has_best && best_tviol == 0 &&
        best_pr.dist > 0 && best_pr.dist <= (n >= 600 ? 14 : 8) && now_sec() < deadline) {
        std::string tmp_s = best_seq;
        ProbeOut tmp_pr;
        if (probe(tmp_s, 1e9, tmp_pr)) {
            if (tmp_pr.solved) { finish_solved(tmp_s, "u1_au_verify"); return; }
            double p_dl = std::min(deadline, now_sec() + std::max(4.0, (deadline - now_sec()) * 0.35));
            if (run_u1_polisher(tmp_s, tmp_pr, p_dl, 12, true, "u1_au_polish")) return;
        }
    }

    int steps_per_restart = is_lfe ? 160 : (n >= 800 ? (is_ef ? 220 : 120) : std::max(is_ef ? 3500 : 3000, 120 * n));
    double focus_prob = (worker_id % 2 == 0) ? 0.22 : 0.42;
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    int restart = 0;

    // Fast O(n) EternaFold target-energy opening optimizer (mirrors optimize_target_opening for Vienna)
    auto optimize_ef_opening = [&](std::string& seq, double anti_g_pen, int max_rounds) {
        if (free_pl.empty() && free_u.empty()) return;
        if (!all_target_pairs_canonical(seq, g.pairs_0)) return;
        auto eval_ef_t = [&](const std::string& s) -> double {
            double e = -hub.ef.target_score_ws(s, g.pt0, ef_x, ef_tid);
            if (anti_g_pen > 0.0) {
                for (int u : free_u) {
                    if (s[u] == 'G') e += anti_g_pen;
                    else if (s[u] == 'C') e += anti_g_pen * (qb.hi[0] <= 5 ? 1.2 : 0.35);
                    else if (s[u] == 'U') e += anti_g_pen * 0.55;
                }
            }
            return e;
        };
        double cur_e = eval_ef_t(seq);
        int cur_cv = 0;
        if (qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv);
        std::vector<int> u_ord = free_u, p_ord = free_pl;
        for (int rnd = 0; rnd < max_rounds; ++rnd) {
            bool imp = false;
            std::shuffle(u_ord.begin(), u_ord.end(), rng);
            for (int pos : u_ord) {
                char old = seq[pos], best_b = old; double best_e = cur_e;
                for (char nb : {'A', 'C', 'G', 'U'}) {
                    if (nb == old) continue;
                    seq[pos] = nb;
                    if (qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) { seq[pos] = old; continue; } }
                    double e = eval_ef_t(seq);
                    if (e < best_e - 1e-4) { best_e = e; best_b = nb; }
                    seq[pos] = old;
                }
                if (best_b != old) { seq[pos] = best_b; cur_e = best_e; if (qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv); imp = true; }
            }
            std::shuffle(p_ord.begin(), p_ord.end(), rng);
            for (int i : p_ord) {
                int j = g.pt0[i]; if (seq[i] == seq[j]) continue;
                std::swap(seq[i], seq[j]);
                bool ok = true;
                if (qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) ok = false; }
                if (ok) {
                    double e = eval_ef_t(seq);
                    if (e < cur_e - 1e-4) { cur_e = e; if (qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv); imp = true; continue; }
                }
                std::swap(seq[i], seq[j]);
            }
            // Quota-preserving 2-pair kind swaps (moves GU/GC to optimal exterior/closing sites!)
            if (p_ord.size() >= 2) {
                auto try_pair_swap = [&](int i1, int i2) -> bool {
                    int j1 = g.pt0[i1], j2 = g.pt0[i2];
                    if (pair_kind(seq[i1], seq[j1]) == pair_kind(seq[i2], seq[j2])) return false;
                    char a1 = seq[i1], b1 = seq[j1], a2 = seq[i2], b2 = seq[j2];
                    int best_cfg = -1; double best_e = cur_e - 1e-4;
                    for (int cfg = 0; cfg < 4; ++cfg) {
                        bool f1 = (cfg & 1) != 0, f2 = (cfg & 2) != 0;
                        seq[i1] = f1 ? b2 : a2; seq[j1] = f1 ? a2 : b2;
                        seq[i2] = f2 ? b1 : a1; seq[j2] = f2 ? a1 : b1;
                        bool ok = true;
                        if (qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) ok = false; }
                        if (ok) {
                            double e = eval_ef_t(seq);
                            if (e < best_e) { best_e = e; best_cfg = cfg; }
                        }
                    }
                    if (best_cfg >= 0) {
                        bool f1 = (best_cfg & 1) != 0, f2 = (best_cfg & 2) != 0;
                        seq[i1] = f1 ? b2 : a2; seq[j1] = f1 ? a2 : b2;
                        seq[i2] = f2 ? b1 : a1; seq[j2] = f2 ? a1 : b1;
                        cur_e = best_e;
                        if (qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv);
                        imp = true;
                        return true;
                    }
                    seq[i1] = a1; seq[j1] = b1; seq[i2] = a2; seq[j2] = b2;
                    return false;
                };
                if (p_ord.size() <= 70) {
                    for (size_t a = 0; a < p_ord.size(); ++a) {
                        for (size_t b = a + 1; b < p_ord.size(); ++b) {
                            try_pair_swap(p_ord[a], p_ord[b]);
                        }
                    }
                } else {
                    for (int t = 0; t < 250; ++t) {
                        int i1 = p_ord[rng() % p_ord.size()], i2 = p_ord[rng() % p_ord.size()];
                        if (i1 != i2) try_pair_swap(i1, i2);
                    }
                }
            }
            // Legal single-pair kind transitions respecting pair bounds
            if (qb.has_pair_bounds && !p_ord.empty()) {
                static const char* PK[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
                int cnt[3] = {0, 0, 0};
                count_pairs(seq, g.pt0, cnt[0], cnt[1], cnt[2]);
                for (int i : p_ord) {
                    int j = g.pt0[i];
                    int old_k = pair_kind(seq[i], seq[j]);
                    if (old_k < 0) continue;
                    char oi = seq[i], oj = seq[j];
                    int best_nk = -1, best_o = -1; double best_e = cur_e - 1e-4;
                    for (int nk = 0; nk < 3; ++nk) {
                        if (nk == old_k || !qb.kind_allowed_single(old_k, nk, cnt)) continue;
                        for (int ori = 0; ori < 2; ++ori) {
                            seq[i] = PK[nk][ori][0]; seq[j] = PK[nk][ori][1];
                            bool ok = true;
                            if (qb.has_consec) { int cv = 0; check_consec_ok(seq, pz.con.max_consec, &cv); if (cv > cur_cv) ok = false; }
                            if (ok) {
                                double e = eval_ef_t(seq);
                                if (e < best_e) { best_e = e; best_nk = nk; best_o = ori; }
                            }
                        }
                    }
                    if (best_nk >= 0) {
                        --cnt[old_k]; ++cnt[best_nk];
                        seq[i] = PK[best_nk][best_o][0]; seq[j] = PK[best_nk][best_o][1];
                        cur_e = best_e;
                        if (qb.has_consec) check_consec_ok(seq, pz.con.max_consec, &cur_cv);
                        imp = true;
                    } else {
                        seq[i] = oi; seq[j] = oj;
                    }
                }
            }
            if (!imp) break;
        }
    };

    double sa_deadline = (u1_supported && !is_old_apt0 && (deadline - now_sec()) > 12.0)
        ? (deadline - std::min(7.0, (deadline - now_sec()) * 0.14))
        : deadline;
    while (now_sec() < sa_deadline && !stop_flag.load()) {
        std::string cur = pz.begin_seq;
        for (int i = 0; i < n; ++i) if (base_code(cur[i]) < 0) cur[i] = 'A';
        if (restart == 0 && !repaired_seed_for_r0.empty()) {
            cur = repaired_seed_for_r0;
        } else if (constrained_single) {
            const int (*st_tab)[6] = has_v_pt ? (is_v1 ? hub.v1.stack_table : hub.v2.stack_table)
                                              : ((is_ef && hub.ef.loaded) ? hub.ef.stack_table : nullptr);
            cur = make_quota_opening(pz, g, rng, worker_id + restart, st_tab);
            // Fast zero-fold target-energy opening optimization on Vienna/Vienna2 (raised to n <= 650!)
            if (has_v_pt && !is_switch && n <= 650) {
                static const double AGP[4] = {0.0, 0.18, 0.35, 0.08};
                double agp = (qb.hi[0] <= 10 && qb.lo[2] >= 6) ? AGP[(worker_id + restart) % 4] : 0.0;
                int rounds = (n <= 260) ? 4 : ((n <= 450) ? 3 : 2);
                optimize_target_opening(cur, pz, g, qb, motifs, free_pl, free_u, hub, is_v1,
                                        target_pt1[0], S, S1, rng, agp, rounds);
            } else if (is_ef && !is_switch && n <= 450 && (worker_id + restart) % 3 != 2) {
                static const double AGP[4] = {0.0, 0.15, 0.30, 0.06};
                double agp = (qb.hi[0] <= 5 && qb.lo[2] >= 6) ? AGP[(worker_id + restart) % 4] : 0.0;
                optimize_ef_opening(cur, agp, (n <= 250 ? 4 : 2));
                if (restart % 2 == 0) {
                    u1::SingleVContext tlctx(pz, g, eq, motifs, pos_to_motifs, pair_need_w, pair_donor_w,
                                             hub, false, stop_flag, nullptr, u1::ENG_EF, true);
                    cur = u1::enforce_triloop_gc_u1(tlctx, cur);
                }
            }
        } else {
            for (const auto& grp : groups) apply_group_change(cur, grp, g, pz, rng, /*initial=*/true);
        }
        if (restart > 0 || repaired_seed_for_r0.empty()) recent.clear();
        enum_done.clear();
        ProbeOut cur_pr;
        if (!probe(cur, 1e9, cur_pr)) { ++restart; continue; }
        if (cur_pr.solved) { finish_solved(cur, is_switch ? "ms20_open_sw" : "ms20_open"); return; }
        int cur_tviol = constrained_single ? eq.total_viol(pz, g, cur) : 0;
        if (!has_best || cur_tviol < best_tviol || (cur_tviol == best_tviol &&
            (cur_pr.dist < best_pr.dist || (cur_pr.dist == best_pr.dist && cur_pr.gap < best_pr.gap - 1e-6)))) {
            has_best = true; best_tviol = cur_tviol; best_seq = cur; best_pr = cur_pr;
            emit_wasm_progress(out.evals, best_pr.dist, best_pr.gap, r_start_wasm, "opening", best_seq, true);
        }
        if (movable_ids.empty() && free_pl.empty() && eq.half_pl.empty() && free_u.empty()) break;

        double cur_bias = seq_bias(cur);
        ConsecTracker sa_ct;
        if (constrained_single) sa_ct.init(cur, pz.con.max_consec);
        std::vector<int> focus_g, bad_pl, bad_u, bad_loops;
        std::vector<char> is_bad_pos;
        build_focus(cur_pr, focus_g, bad_pl, bad_u, bad_loops, is_bad_pos);

        if (n >= 600 && !is_switch && cur_pr.dist <= 16) {
            if (has_v_pt || is_ef) {
                if (cur_tviol == 0 && cur_pr.dist <= (is_ef ? 16 : 14)) {
                    double p_dl = std::min(deadline, now_sec() + std::max(5.0, (deadline - now_sec()) * 0.45));
                    if (run_u1_polisher(cur, cur_pr, p_dl, 10, true, "u1_large_polish")) return;
                    build_focus(cur_pr, focus_g, bad_pl, bad_u, bad_loops, is_bad_pos);
                }
            }
            if (endgame_sweep(cur, cur_pr, best_seq, best_pr, deadline, bad_pl, bad_u, bad_loops, is_bad_pos, false)) return;
            build_focus(cur_pr, focus_g, bad_pl, bad_u, bad_loops, is_bad_pos);
        }

        int stale = 0;
        int best_r_dist = cur_pr.dist;
        double r_start = now_sec();
        double r_dur = is_ef ? std::min(deadline - r_start, (n >= 800 ? 45.0 : (n >= 220 ? 18.0 : 12.0)))
                             : (n >= 800 ? 45.0 : 35.0);
        double r_end = std::min(sa_deadline, r_start + r_dur);

        for (int step = 0; step < steps_per_restart && now_sec() < r_end && !stop_flag.load(); ++step) {
            double frac = is_ef ? std::min(1.0, (now_sec() - r_start) / std::max(0.5, r_dur))
                                : (static_cast<double>(step) / std::max(1, steps_per_restart));
            double t_floor = is_ef ? 0.05 : 0.14;
            double t_span = is_ef ? 0.80 : 0.70;
            double temp = t_floor + t_span * std::pow(1.0 - frac, 1.6);
            if (cur_pr.gap > 20.0) temp += 0.35 * std::pow(1.0 - frac, 1.5);

            std::string trial = cur;
            // Choose move count: {1,1,1,1,2,2,3}
            static const int KTAB[7] = {1, 1, 1, 1, 2, 2, 3};
            int n_moves = KTAB[std::uniform_int_distribution<int>(0, 6)(rng)];

            if (!constrained_single) {
                if (!is_switch && !bad_loops.empty() && uni(rng) < 0.24) {
                    int lid = bad_loops[std::uniform_int_distribution<int>(0, static_cast<int>(bad_loops.size()) - 1)(rng)];
                    apply_loop_motif_boost(trial, motifs[lid], pz, g, qb, free_pl, pair_donor_w, false, rng);
                } else {
                    double fp = is_switch ? focus_prob : 0.45;
                    for (int m = 0; m < n_moves; ++m) {
                        int gid = (!focus_g.empty() && uni(rng) < fp)
                            ? focus_g[std::uniform_int_distribution<int>(0, static_cast<int>(focus_g.size()) - 1)(rng)]
                            : movable_ids[std::uniform_int_distribution<int>(0, static_cast<int>(movable_ids.size()) - 1)(rng)];
                        apply_group_change(trial, groups[gid], g, pz, rng, /*initial=*/false);
                    }
                }
            } else {
                // Quota-preserving single-state moves: leverage-weighted 2-pair swaps (both orientations),
                // GUMAX/AUMAX/GCMIN-aware single-pair transitions, quota-safe loop/multiloop boosts,
                // and constraint-aware unpaired proposals!
                int cur_cnt[3] = {0, 0, 0};
                count_pairs(cur, g.pt0, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
                bool ok_c = false;
                for (int tries = 0; tries < 8; ++tries) {
                    trial = cur;
                    if (!bad_loops.empty() && uni(rng) < 0.24) {
                        int lid = bad_loops[std::uniform_int_distribution<int>(0, static_cast<int>(bad_loops.size()) - 1)(rng)];
                        apply_loop_motif_boost(trial, motifs[lid], pz, g, qb, free_pl, pair_donor_w, true, rng);
                    } else {
                        int t_cnt[3] = {cur_cnt[0], cur_cnt[1], cur_cnt[2]};
                        for (int m = 0; m < n_moves; ++m) {
                            double u = uni(rng);
                            if (u < 0.26 && !free_pl.empty()) {
                                // Orientation flip
                                const auto& pool = (!bad_pl.empty() && uni(rng) < 0.68) ? bad_pl : free_pl;
                                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                                std::swap(trial[i], trial[g.pt0[i]]);
                            } else if (u < 0.64 && free_pl.size() >= 2) {
                                // Weighted quota-preserving 2-pair swap (GC<->AU/GU, GU<->AU) with random orientation flips!
                                // Strongly favors moving strong pairs onto misfolding/short/closing stems & weak pairs onto long stems.
                                const auto& pool = (!bad_pl.empty() && uni(rng) < 0.72) ? bad_pl : free_pl;
                                int i1 = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                                int j1 = g.pt0[i1];
                                int k1 = pair_kind(trial[i1], trial[j1]);
                                // Sample up to 6 donor candidates of a different kind, pick highest leverage weight
                                int best_d = -1;
                                double best_dw = -1.0;
                                for (int s_idx = 0; s_idx < 8; ++s_idx) {
                                    int cand_d = free_pl[std::uniform_int_distribution<int>(0, static_cast<int>(free_pl.size()) - 1)(rng)];
                                    if (cand_d == i1) continue;
                                    int cdj = g.pt0[cand_d];
                                    int kd = pair_kind(trial[cand_d], trial[cdj]);
                                    if (kd == k1) continue;
                                    double dw = (pair_donor_w[cand_d] + 0.1) / (0.6 + (is_bad_pos[cand_d] ? 1.8 : 0.0));
                                    // Prefer pulling GC into misfolding pivot, or pushing GU/AU away from misfolding pivot
                                    if (is_bad_pos[i1] && kd == 0 && k1 != 0) dw *= 2.2;
                                    if (is_bad_pos[i1] && kd == 1 && k1 == 2) dw *= 1.4;
                                    dw *= (0.5 + uni(rng));
                                    if (dw > best_dw) { best_dw = dw; best_d = cand_d; }
                                }
                                if (best_d >= 0) {
                                    int j2 = g.pt0[best_d];
                                    char a1 = trial[i1], b1 = trial[j1], a2 = trial[best_d], b2 = trial[j2];
                                    bool f1 = (uni(rng) < 0.5), f2 = (uni(rng) < 0.5);
                                    trial[i1] = f1 ? b2 : a2; trial[j1] = f1 ? a2 : b2;
                                    trial[best_d] = f2 ? b1 : a1; trial[j2] = f2 ? a1 : b1;
                                }
                            } else if (u < 0.72 && !eq.half_pl.empty()) {
                                // Budget-safe half-locked wobble flip (G:C<->G:U, U:A<->U:G) or paired wobble swap!
                                int i1 = eq.half_pl[std::uniform_int_distribution<int>(0, static_cast<int>(eq.half_pl.size()) - 1)(rng)];
                                int j1 = g.pt0[i1];
                                int old_k = pair_kind(trial[i1], trial[j1]);
                                int nks[3]; int nn = eq.pair_kind_choices(pz, g, i1, nks);
                                for (int idx = 0; idx < nn; ++idx) {
                                    int nk = nks[idx];
                                    if (nk == old_k) continue;
                                    char na1, nb1;
                                    if (!eq.assign_pair_chars(pz, i1, j1, nk, 0, na1, nb1)) continue;
                                    if (cur_tviol > 0 || qb.kind_allowed_single(old_k, nk, t_cnt)) {
                                        if (old_k >= 0) --t_cnt[old_k];
                                        ++t_cnt[nk];
                                        trial[i1] = na1; trial[j1] = nb1;
                                        break;
                                    } else if (!free_pl.empty()) {
                                        // Preserve counts strictly by donating nk -> old_k from a free pair
                                        for (int s_idx = 0; s_idx < 10; ++s_idx) {
                                            int d = free_pl[std::uniform_int_distribution<int>(0, static_cast<int>(free_pl.size()) - 1)(rng)];
                                            int dj = g.pt0[d];
                                            if (pair_kind(trial[d], trial[dj]) != nk) continue;
                                            static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
                                            int o = (uni(rng) < 0.5) ? 0 : 1;
                                            trial[i1] = na1; trial[j1] = nb1;
                                            trial[d] = KP[old_k][o][0]; trial[dj] = KP[old_k][o][1];
                                            break;
                                        }
                                        break;
                                    }
                                }
                            } else if (u < 0.78 && !free_pl.empty()) {
                                // GUMAX/AUMAX/GCMIN-aware single-pair kind transition (only legal target kinds!)
                                const auto& pool = (!bad_pl.empty() && uni(rng) < 0.65) ? bad_pl : free_pl;
                                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                                int j = g.pt0[i];
                                int old_k = pair_kind(trial[i], trial[j]);
                                int legal_nk[3]; int n_leg = 0;
                                for (int nk = 0; nk < 3; ++nk) {
                                    if (nk == old_k || !qb.is_pair_allowed_kind(nk)) continue;
                                    if (cur_tviol > 0 || qb.kind_allowed_single(old_k, nk, t_cnt)) legal_nk[n_leg++] = nk;
                                }
                                if (n_leg > 0) {
                                    static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
                                    int nk = legal_nk[std::uniform_int_distribution<int>(0, n_leg - 1)(rng)];
                                    int o = (uni(rng) < 0.5) ? 0 : 1;
                                    if (old_k >= 0) --t_cnt[old_k];
                                    ++t_cnt[nk];
                                    trial[i] = KP[nk][o][0]; trial[j] = KP[nk][o][1];
                                }
                            } else if (!free_u.empty()) {
                                const auto& pool = (!bad_u.empty() && uni(rng) < 0.65) ? bad_u : free_u;
                                int p = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                                trial[p] = qb.sample_unpaired(rng, low_gc_high_gu_single && uni(rng) < 0.70);
                            }
                        }
                    }
                    if (trial != cur) {
                        int tv_now = 0;
                        if (qb.has_pair_bounds) {
                            int tcnt_c[3] = {0, 0, 0};
                            count_pairs(trial, g.pt0, tcnt_c[0], tcnt_c[1], tcnt_c[2]);
                            tv_now += qb.pair_viol(tcnt_c);
                        }
                        if (sa_ct.active) {
                            // Exact O(1) incremental consecutive delta for up to 5 changed positions
                            int dpos[8]; int nd = 0;
                            for (int k = 0; k < n; ++k) {
                                if (cur[k] != trial[k]) {
                                    if (nd < 6) dpos[nd] = k;
                                    ++nd;
                                }
                            }
                            if (nd <= 5) tv_now += sa_ct.viol + sa_ct.delta_positions(cur, trial, dpos, nd);
                            else { int cv = 0; check_consec_ok(trial, pz.con.max_consec, &cv); tv_now += cv; }
                        }
                        if (tv_now <= cur_tviol) { ok_c = true; break; }
                    }
                }
                if (!ok_c) { ++stale; continue; }
            }
            if (trial == cur) continue;

            double new_bias = seq_bias(trial);
            int trial_tviol = 0;
            int trial_cv = 0;
            if (constrained_single) {
                if (qb.has_pair_bounds) {
                    int tcnt_c[3] = {0, 0, 0};
                    count_pairs(trial, g.pt0, tcnt_c[0], tcnt_c[1], tcnt_c[2]);
                    trial_tviol += qb.pair_viol(tcnt_c);
                }
                if (sa_ct.active) {
                    int dpos[8]; int nd = 0;
                    for (int k = 0; k < n; ++k) {
                        if (cur[k] != trial[k]) {
                            if (nd < 6) dpos[nd] = k;
                            ++nd;
                        }
                    }
                    if (nd <= 5) trial_cv = sa_ct.viol + sa_ct.delta_positions(cur, trial, dpos, nd);
                    else check_consec_ok(trial, pz.con.max_consec, &trial_cv);
                    trial_tviol += trial_cv;
                }
            }
            double bias_scale = low_gc_high_gu_single ? std::min(1.0, cur_pr.cost / 6.0)
                                                      : std::min(1.0, cur_pr.cost / 3.0);
            double exp_draw = -temp * std::log(std::max(1e-12, uni(rng)));
            double limit = cur_pr.cost + exp_draw + (cur_bias - new_bias) * bias_scale
                         + 2.5 * static_cast<double>(cur_tviol - trial_tviol);
            ProbeOut po;
            if (!probe(trial, std::max(0.0, limit) + 1e-6, po)) { ++stale; continue; }
            if (po.solved) { finish_solved(trial, is_switch ? "ms20_switch" : "ms20_single"); return; }

            bool pred_changed = (po.preds != cur_pr.preds);
            cur = trial;
            cur_bias = new_bias;
            cur_pr = po;
            if (constrained_single) { cur_tviol = trial_tviol; sa_ct.viol = trial_cv; }
            if (pred_changed) build_focus(cur_pr, focus_g, bad_pl, bad_u, bad_loops, is_bad_pos);

            if (cur_tviol < best_tviol || (cur_tviol == best_tviol &&
                (cur_pr.dist < best_pr.dist || (cur_pr.dist == best_pr.dist && cur_pr.gap < best_pr.gap - 1e-6)))) {
                best_tviol = cur_tviol; best_seq = cur; best_pr = cur_pr; stale = 0;
                emit_wasm_progress(out.evals, best_pr.dist, best_pr.gap, r_start_wasm, "search", best_seq, false);
            } else {
                ++stale;
                emit_wasm_progress(out.evals, best_pr.dist, best_pr.gap, r_start_wasm, "search", best_seq, false);
            }

            // Lean surgical polisher trigger: don't starve SA by re-polishing dead basins every 24 steps!
            bool new_low_close = (!is_switch && cur_pr.dist > 0 && cur_pr.dist < best_r_dist && cur_pr.dist <= (n >= 600 ? 14 : 10));
            if (new_low_close) best_r_dist = cur_pr.dist;

            if (u1_supported && !is_old_apt0 && cur_tviol == 0 && cur_pr.dist > 0 && cur_pr.dist <= (is_ef ? 16 : (n >= 600 ? 14 : 10)) &&
                ((new_low_close && cur_pr.dist <= 6) || (stale > 0 && stale % (is_ef ? 60 : 120) == 0))) {
                bool deep_p = (new_low_close && cur_pr.dist <= 3);
                double cap_s = (n >= 600) ? 5.0 : (is_ef ? (deep_p ? 3.0 : 1.2) : (deep_p ? 2.0 : 0.65));
                double p_dl = std::min(r_end, now_sec() + cap_s);
                if (run_u1_polisher(cur, cur_pr, p_dl, deep_p ? 10 : 4, deep_p, "u1_sa_polish")) return;
                cur_bias = seq_bias(cur);
                if (constrained_single) sa_ct.init(cur, pz.con.max_consec);
                build_focus(cur_pr, focus_g, bad_pl, bad_u, bad_loops, is_bad_pos);
            }
            if (!is_switch && !is_v_apt0 && !is_old_apt0 && cur_pr.dist > 0 && cur_pr.dist <= 8 &&
                ((new_low_close && cur_pr.dist <= 4) || (stale > 0 && stale % 48 == 0))) {
                if (exact_local_enum(cur, cur_pr, best_seq, best_pr, r_end, bad_loops, is_bad_pos)) return;
                build_focus(cur_pr, focus_g, bad_pl, bad_u, bad_loops, is_bad_pos);
            }
            if (!is_switch && !is_v_apt0 && !is_old_apt0 && cur_pr.dist > 0 && cur_pr.dist <= 12 &&
                (new_low_close || (stale > 0 && stale % (is_ef ? 20 : 32) == 0))) {
                bool deep = (cur_pr.dist <= 6 && n <= (is_ef ? 320 : 260));
                if (endgame_sweep(cur, cur_pr, best_seq, best_pr, r_end, bad_pl, bad_u, bad_loops, is_bad_pos, deep)) return;
                build_focus(cur_pr, focus_g, bad_pl, bad_u, bad_loops, is_bad_pos);
            }
        }
        // End-of-restart full deep plateau polish before discarding the basin!
        if (u1_supported && !is_old_apt0 && cur_tviol == 0 && cur_pr.dist > 0 && cur_pr.dist <= (is_ef ? 16 : (n >= 600 ? 14 : 10)) &&
            now_sec() < deadline && !stop_flag.load()) {
            double cap_s = (n >= 600) ? 6.0 : (is_ef ? 3.5 : (n <= 300 ? 2.5 : 3.5));
            double p_dl = std::min(deadline, now_sec() + cap_s);
            if (run_u1_polisher(cur, cur_pr, p_dl, 12, true, "u1_plateau_polish")) return;
        }
        ++restart;
    }

    // Final guaranteed deep polish on global best_seq (prevents 11595747-style SA-timeout miss!)
    if (u1_supported && !is_old_apt0 && has_best && best_tviol == 0 && best_pr.dist > 0 &&
        best_pr.dist <= (is_ef ? 22 : 14) && now_sec() < deadline && !stop_flag.load()) {
        std::string bs = best_seq;
        ProbeOut bp_out = best_pr;
        if (run_u1_polisher(bs, bp_out, deadline, 16, true, "u1_final_best_polish")) return;
    }

    if (has_best) {
        out.seq = best_seq; out.bp = best_pr.dist; out.gap = best_pr.gap; out.reasons = best_pr.reasons;
    }
}

}  // namespace rnanvil
