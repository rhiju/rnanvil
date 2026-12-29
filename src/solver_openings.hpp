#pragma once
#include "engine_hub.hpp"
#include "puzzle.hpp"
#include "validator.hpp"
#include <algorithm>
#include <cmath>
#include <queue>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace rnanvil {

struct StemInfo {
    std::vector<std::pair<int, int>> pairs;  // outer -> inner (i < j)
    bool is_root = false;
    bool is_leaf = false;
    int depth = 0;
};

struct ComponentInfo {
    std::vector<int> nodes;
    std::vector<int> color;  // 0 = purine (A/G), 1 = pyrimidine (C/U)
    bool is_free = true;
    bool bipartite = true;
    std::vector<std::pair<int, int>> edges;  // (u, v) with u < v
};

struct TargetGraph {
    int n = 0;
    std::vector<int> pt0;
    std::vector<StemInfo> stems;
    std::vector<int> pair_to_stem;
    std::vector<int> closing_lefts;
    std::vector<std::vector<int>> children;  // key = left index + 1 (0 = exterior)
    std::vector<int> unpaired_0;
    std::vector<std::pair<int, int>> pairs_0;
    std::vector<ComponentInfo> comps;
    std::vector<int> node_to_comp;
    std::vector<std::vector<int>> union_adj;
    std::vector<int> au_base;  // recommended base char for AU-only opening

    static TargetGraph build(const Puzzle& pz) {
        TargetGraph g;
        g.n = pz.n;
        g.pt0 = pz.states[0].target_pt;
        g.pair_to_stem.assign(pz.n, -1);
        g.children.assign(pz.n + 1, {});
        g.au_base.assign(pz.n, 'C');

        bool nested0 = !pz.states[0].has_pk;
        if (nested0) {
            std::vector<int> stk = {-1};
            for (int i = 0; i < pz.n; ++i) {
                int j = g.pt0[i];
                if (j > i) {
                    g.children[stk.back() + 1].push_back(i);
                    stk.push_back(i);
                } else if (j >= 0 && stk.size() > 1) {
                    stk.pop_back();
                }
            }
            for (int i = -1; i < pz.n; ++i) {
                const auto& branches = g.children[i + 1];
                int j = (i >= 0) ? g.pt0[i] : pz.n;
                if (i < 0 || branches.size() > 1) {
                    std::vector<int> ends;
                    for (int k : branches) ends.push_back(g.pt0[k]);
                    if (i >= 0) ends.push_back(i);
                    for (int e : ends) {
                        if (e + 1 < pz.n && g.pt0[e + 1] < 0) g.au_base[e + 1] = 'A';
                    }
                } else if (branches.size() == 1) {
                    int k = branches[0], l = g.pt0[k];
                    int left = k - i - 1, right = j - l - 1;
                    if (left > 0 && right > 0 && std::max(left, right) > 1) {
                        g.au_base[i + 1] = g.au_base[k - 1] = g.au_base[l + 1] = g.au_base[j - 1] = 'U';
                    }
                } else if (i >= 0 && j - i - 1 > 4) {
                    g.au_base[i + 1] = 'A';
                }
            }
        }

        for (int i = 0; i < pz.n; ++i) {
            int j = g.pt0[i];
            if (j < 0) {
                g.unpaired_0.push_back(i);
                continue;
            }
            if (j > i) {
                g.pairs_0.push_back({i, j});
                if (i == 0 || g.pt0[i - 1] != j + 1) {
                    StemInfo si;
                    int a = i;
                    while (a < pz.n && g.pt0[a] > a && (a == i || g.pt0[a] == g.pt0[a - 1] - 1)) {
                        si.pairs.push_back({a, g.pt0[a]});
                        ++a;
                    }
                    if (nested0) {
                        int root_set = 0;
                        for (int r : g.children[0]) if (r == i) { root_set = 1; break; }
                        si.is_root = (root_set != 0);
                        int last_i = si.pairs.back().first;
                        si.is_leaf = g.children[last_i + 1].empty();
                    }
                    int sid = static_cast<int>(g.stems.size());
                    for (const auto& pr : si.pairs) {
                        g.pair_to_stem[pr.first] = sid;
                        g.pair_to_stem[pr.second] = sid;
                    }
                    g.closing_lefts.push_back(si.pairs.front().first);
                    if (si.pairs.size() > 1) g.closing_lefts.push_back(si.pairs.back().first);
                    g.stems.push_back(std::move(si));
                }
            }
        }
        std::sort(g.closing_lefts.begin(), g.closing_lefts.end());
        g.closing_lefts.erase(std::unique(g.closing_lefts.begin(), g.closing_lefts.end()), g.closing_lefts.end());

        // Union graph across all required states
        g.union_adj.assign(pz.n, {});
        std::vector<std::set<int>> adj_set(pz.n);
        for (size_t k = 0; k < pz.states.size(); ++k) {
            if (!pz.is_state_required(static_cast<int>(k))) continue;
            const auto& pt = pz.states[k].target_pt;
            for (int i = 0; i < pz.n; ++i) {
                int j = pt[i];
                if (j > i) {
                    adj_set[i].insert(j);
                    adj_set[j].insert(i);
                }
            }
        }
        for (int i = 0; i < pz.n; ++i) g.union_adj[i].assign(adj_set[i].begin(), adj_set[i].end());

        g.node_to_comp.assign(pz.n, -1);
        std::vector<char> vis(pz.n, 0);
        for (int s = 0; s < pz.n; ++s) {
            if (vis[s]) continue;
            ComponentInfo ci;
            std::queue<int> q;
            q.push(s);
            vis[s] = 1;
            std::vector<int> col(pz.n, -1);
            col[s] = 0;
            bool lock_seen = false;
            int lock_offset = 0;
            while (!q.empty()) {
                int u = q.front(); q.pop();
                ci.nodes.push_back(u);
                if (pz.locked[u]) {
                    ci.is_free = false;
                    int lc = (pz.begin_seq[u] == 'A' || pz.begin_seq[u] == 'G') ? 0 : 1;
                    if (!lock_seen) { lock_seen = true; lock_offset = (lc ^ col[u]); }
                    else if ((lc ^ col[u]) != lock_offset) ci.bipartite = false;
                }
                for (int v : g.union_adj[u]) {
                    if (u < v) ci.edges.push_back({u, v});
                    if (!vis[v]) {
                        vis[v] = 1;
                        col[v] = col[u] ^ 1;
                        q.push(v);
                    } else if (col[v] == col[u]) {
                        ci.bipartite = false;
                    }
                }
            }
            int cid = static_cast<int>(g.comps.size());
            for (int u : ci.nodes) {
                g.node_to_comp[u] = cid;
                ci.color.push_back(col[u] ^ (lock_seen ? lock_offset : 0));
            }
            g.comps.push_back(std::move(ci));
        }
        return g;
    }
};

inline bool eligible_au_lowgc(const Puzzle& pz) {
    return (pz.states.size() == 1 && pz.states[0].type == "single" && !pz.states[0].has_pk &&
            !pz.has_any_lock() && pz.con.max_gc >= 0 && pz.con.min_gc == 0 &&
            pz.con.min_gu == 0 && pz.con.max_consec[0] == 0 && pz.con.max_consec[1] == 0 &&
            pz.con.max_consec[2] == 0 && pz.con.max_consec[3] == 0 &&
            (pz.folder == "Vienna" || pz.folder == "Vienna2" || pz.folder == "NuPACK"));
}

inline std::string pick_au_tetraloop(const Puzzle& pz, EngineHub& hub, char closing_x, std::string& cache_a, std::string& cache_u) {
    if (closing_x == 'A' && !cache_a.empty()) return cache_a;
    if (closing_x == 'U' && !cache_u.empty()) return cache_u;
    if (pz.folder == "NuPACK") {
        // Fast fixed ACU tetraloops avoiding G (C spacers can never cross-pair)
        std::string def = (closing_x == 'A') ? "UUUU" : "CUUC";
        if (closing_x == 'A') cache_a = def;
        else cache_u = def;
        return def;
    }
    char y = (closing_x == 'A') ? 'U' : 'A';
    static const char B[3] = {'A', 'C', 'U'};
    std::string best = "UUUU";
    double best_e = 1e9;
    std::string probe(6, 'A');
    probe[0] = closing_x;
    probe[5] = y;
    for (int a = 0; a < 3; ++a)
      for (int b = 0; b < 3; ++b)
        for (int c = 0; c < 3; ++c)
          for (int d = 0; d < 3; ++d) {
              probe[1] = B[a]; probe[2] = B[b]; probe[3] = B[c]; probe[4] = B[d];
              double e = (pz.folder == "Vienna") ? hub.v1.energy(probe, "(....)") : hub.v2.energy(probe, "(....)");
              if (e < best_e) { best_e = e; best = probe.substr(1, 4); }
          }
    if (closing_x == 'A') cache_a = best;
    else cache_u = best;
    return best;
}

inline std::string make_au_opening(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                   std::mt19937_64& rng, double flip_prob,
                                   std::string& cache_a, std::string& cache_u) {
    std::string seq(pz.n, 'C');
    for (int i = 0; i < pz.n; ++i) seq[i] = static_cast<char>(g.au_base[i]);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::uniform_int_distribution<int> bit(0, 1);

    for (const auto& st : g.stems) {
        char x = bit(rng) ? 'A' : 'U';
        for (const auto& pr : st.pairs) {
            if (uni(rng) < flip_prob) x = (x == 'A') ? 'U' : 'A';
            seq[pr.first] = x;
            seq[pr.second] = (x == 'A') ? 'U' : 'A';
        }
        if (st.is_leaf) {
            int ei = st.pairs.back().first;
            int ej = st.pairs.back().second;
            if (ej - ei == 5) {
                std::string tl = pick_au_tetraloop(pz, hub, seq[ei], cache_a, cache_u);
                for (int k = 0; k < 4; ++k) seq[ei + 1 + k] = tl[k];
            }
        }
    }
    return seq;
}

// General thermodynamic, quota-, lock-, and CONSECUTIVE_*-aware opening for single-state puzzles.
// Places scarce GC pairs on lone/short/triloop/hairpin/multiloop/closing pairs;
// places GU pairs deep inside long interior stems away from hairpins/bulges/junctions;
// uses exact stack_table 1D DP (when provided) to orient pairs (e.g. tandem GU/GU + AU/UA breakers
// avoiding +1.00 UG/GU seams AND CONSECUTIVE_G,3 runs); and avoids C in loops for low-GC/high-GU targets.
inline std::string make_quota_opening(const Puzzle& pz, const TargetGraph& g, std::mt19937_64& rng,
                                      int variant = 0, const int (*stack_table)[6] = nullptr) {
    std::string seq = pz.begin_seq;
    for (int i = 0; i < pz.n; ++i) if (base_code(seq[i]) < 0) seq[i] = 'A';

    auto fixed_partner = [&](char b, std::mt19937_64& r) -> char {
        std::uniform_int_distribution<int> c(0, 1);
        if (b == 'C') return 'G';
        if (b == 'A') return 'U';
        if (b == 'G') return c(r) ? 'C' : 'U';
        return c(r) ? 'A' : 'G';
    };

    // First fill half-locked pairs; DO NOT count placeholder A/U of free_pairs!
    int gc = 0, au = 0, gu = 0;
    std::vector<std::pair<int, int>> free_pairs;
    for (const auto& pr : g.pairs_0) {
        int i = pr.first, j = pr.second;
        if (pz.locked[i] && pz.locked[j]) {
            // both locked
        } else if (pz.locked[i]) {
            seq[j] = fixed_partner(seq[i], rng);
        } else if (pz.locked[j]) {
            seq[i] = fixed_partner(seq[j], rng);
        } else {
            free_pairs.push_back(pr);
            seq[i] = 'A';
            seq[j] = 'U';
            continue;
        }
        int k = pair_kind(seq[i], seq[j]);
        if (k == 0) ++gc;
        else if (k == 1) ++au;
        else if (k == 2) ++gu;
    }

    int total_p = static_cast<int>(g.pairs_0.size());
    int max_gc = (pz.con.max_gc >= 0) ? pz.con.max_gc : total_p;
    int max_gu = (pz.con.max_gu >= 0) ? pz.con.max_gu : total_p;
    int max_au = (pz.con.max_au >= 0) ? pz.con.max_au : total_p;
    int min_gc = pz.con.min_gc;
    int min_gu = pz.con.min_gu;
    int min_au = pz.con.min_au;

    int rem_free = static_cast<int>(free_pairs.size());
    int need_gc = std::max(0, min_gc - gc);
    int need_gu = std::max(0, min_gu - gu);
    int need_au = std::max(0, min_au - au);

    int cap_gc = std::max(0, max_gc - gc);
    int cap_gu = std::max(0, max_gu - gu);
    int cap_au = std::max(0, max_au - au);

    int hi_gc = std::min(cap_gc, std::max(need_gc, rem_free - need_gu - need_au));
    int target_gc = hi_gc;
    if (hi_gc > need_gc) {
        int span = hi_gc - need_gc;
        if (variant % 6 == 2) target_gc = std::max(need_gc, hi_gc - std::max(1, span / 5));
        else if (variant % 6 == 4) target_gc = need_gc + (span * 2) / 3;
        else if (variant % 6 == 5 && span >= 3) target_gc = need_gc + span / 2;
    }
    int rem_after_gc = rem_free - target_gc;
    int target_gu = std::min(cap_gu, need_gu);
    if (rem_after_gc - target_gu > cap_au) {
        target_gu = std::min(cap_gu, rem_after_gc - cap_au);
    }
    int target_au = rem_free - target_gc - target_gu;
    if (target_au < 0) { target_gu += target_au; target_au = 0; }

    // Thermodynamic pair-priority scoring:
    // Lower score => stronger GC priority; higher score => deeper interior GU placement.
    std::vector<int> pair_depth(pz.n, 0);
    std::vector<int> pair_stem_len(pz.n, 1);
    std::vector<char> pair_is_triloop(pz.n, 0);
    std::vector<char> pair_is_tetra(pz.n, 0);
    std::vector<char> pair_is_multi_adj(pz.n, 0);
    std::vector<char> pair_is_bulge_adj(pz.n, 0);
    for (const auto& st : g.stems) {
        int slen = static_cast<int>(st.pairs.size());
        for (int idx = 0; idx < slen; ++idx) {
            int i = st.pairs[idx].first, j = st.pairs[idx].second;
            pair_depth[i] = std::min(idx, slen - 1 - idx);
            pair_stem_len[i] = slen;
            if (st.is_leaf && idx == slen - 1) {
                int hlen = j - i - 1;
                if (hlen == 3) pair_is_triloop[i] = 1;
                else if (hlen == 4) pair_is_tetra[i] = 1;
            }
            if (idx == 0 && !st.is_root) pair_is_multi_adj[i] = 1;
            if (idx == slen - 1 && !st.is_leaf) {
                if (g.children[i + 1].size() > 1) pair_is_multi_adj[i] = 1;
                else if (g.children[i + 1].size() == 1) {
                    int ck = g.children[i + 1][0];
                    if (ck - i - 1 == 0 || j - g.pt0[ck] - 1 == 0) pair_is_bulge_adj[i] = 1;
                }
            }
        }
    }
    // Mark immediate child pairs of multiloops too
    for (int i = 0; i < pz.n; ++i) {
        if (g.pt0[i] > i && g.children[i + 1].size() > 1) {
            for (int ck : g.children[i + 1]) pair_is_multi_adj[ck] = 1;
        }
    }

    auto gc_prio_score = [&](const std::pair<int, int>& pr) -> int {
        int i = pr.first;
        int slen = pair_stem_len[i];
        int dep = pair_depth[i];
        int sa = g.pair_to_stem[i];
        bool is_closing = std::binary_search(g.closing_lefts.begin(), g.closing_lefts.end(), i);
        int sc = 0;
        if (slen == 1) sc -= 30;            // lone pair: top GC priority!
        else if (slen == 2) sc -= 18;
        else if (slen == 3) sc -= 10;
        if (pair_is_triloop[i]) sc -= 20;   // triloop closing: top GC priority!
        if (pair_is_multi_adj[i]) sc -= 14; // multiloop junction closing/branch pair
        if (sa >= 0 && g.stems[sa].is_root && is_closing) sc -= 10;
        if (pair_is_bulge_adj[i]) sc -= 8;
        if (pair_is_tetra[i]) sc -= 6;
        if (is_closing) sc -= 12;
        // Deep interior pairs in long stems get highest score => GU goes strictly here!
        sc += std::min(dep, 12) * 8 + std::min(slen, 24);
        return sc;
    };

    bool is_ef_family = (pz.folder == "EternaFold" || pz.folder == "LinearFoldE" || pz.folder == "EternaFoldThreshknot");
    auto is_triloop_pair = [&](int i, int j) -> bool {
        return (j - i - 1 == 3) && !pz.states[0].has_pk && g.children[i + 1].empty();
    };
    std::vector<int> idx(free_pairs.size());
    for (size_t k = 0; k < idx.size(); ++k) idx[k] = static_cast<int>(k);
    std::shuffle(idx.begin(), idx.end(), rng);
    std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) {
        auto pa = free_pairs[a], pb = free_pairs[b];
        int sa = gc_prio_score(pa), sb = gc_prio_score(pb);
        if (is_ef_family) {
            if (is_triloop_pair(pa.first, pa.second)) sa -= 100;
            if (is_triloop_pair(pb.first, pb.second)) sb -= 100;
        }
        return sa < sb;
    });

    std::vector<int> ptype(free_pairs.size(), 1);
    int assigned_gc = 0, assigned_gu = 0;
    for (int k : idx) {
        if (assigned_gc < target_gc) { ptype[k] = 0; ++assigned_gc; }
    }
    // Put GU strictly in deepest interior pairs of long stems first.
    // When CONSECUTIVE_G is tight (<= 3) and we have AU spacers available,
    // interleave AU spacers every 2-3 GU pairs inside long stems (variant % 3 == 0/1)
    // so tandem GU/GU blocks stack at -0.50 with zero GGG violations and favorable GU->UA (-2.10) seams!
    std::vector<int> rev_idx(idx.rbegin(), idx.rend());
    bool tight_cg = (pz.con.max_consec[2] > 0 && pz.con.max_consec[2] <= 3 && target_au >= 4 && target_gu >= 10);
    if (tight_cg && (variant % 3 != 2)) {
        // Group free non-GC interior pairs per stem, assign GU in blocks of (lim - 1) separated by AU
        int blk = std::max(1, pz.con.max_consec[2] - 1);
        std::vector<int> pair_map_tmp(pz.n, -1);
        for (size_t k = 0; k < free_pairs.size(); ++k) pair_map_tmp[free_pairs[k].first] = static_cast<int>(k);
        // Reserve non-closing interior candidates sorted by depth
        std::vector<char> skip_spacer(free_pairs.size(), 0);
        int max_spacers = std::max(0, target_au);
        int used_spacers = 0;
        for (const auto& st : g.stems) {
            if (st.pairs.size() < static_cast<size_t>(blk + 3)) continue;
            int run_gu = 0;
            for (size_t sidx = 1; sidx + 1 < st.pairs.size(); ++sidx) {
                int pk = pair_map_tmp[st.pairs[sidx].first];
                if (pk < 0 || ptype[pk] == 0) { run_gu = 0; continue; }
                if (run_gu >= blk && used_spacers < max_spacers) {
                    skip_spacer[pk] = 1;
                    ++used_spacers;
                    run_gu = 0;
                } else {
                    ++run_gu;
                }
            }
        }
        for (int k : rev_idx) {
            if (ptype[k] == 1 && !skip_spacer[k] && assigned_gu < target_gu) {
                ptype[k] = 2; ++assigned_gu;
            }
        }
        // Top off if any GU still needed
        for (int k : rev_idx) {
            if (ptype[k] == 1 && assigned_gu < target_gu) {
                ptype[k] = 2; ++assigned_gu;
            }
        }
    } else {
        for (int k : rev_idx) {
            if (ptype[k] == 1 && assigned_gu < target_gu) { ptype[k] = 2; ++assigned_gu; }
        }
    }

    // Half-locked pairs can be adjusted to GU/AU if needed to satisfy min_gu/min_au without breaking min_gc/min_au
    if (assigned_gu < target_gu) {
        for (const auto& pr : g.pairs_0) {
            if (assigned_gu >= target_gu) break;
            int i = pr.first, j = pr.second;
            int cur_k = pair_kind(seq[i], seq[j]);
            if (cur_k == 2) continue;
            if (cur_k == 0 && (gc + assigned_gc) <= min_gc) continue;
            if (cur_k == 1 && (au + (rem_free - assigned_gc - assigned_gu)) <= min_au) continue;
            if (pz.locked[i] && !pz.locked[j] && (seq[i] == 'G' || seq[i] == 'U')) {
                seq[j] = (seq[i] == 'G') ? 'U' : 'G';
                if (cur_k == 0) --gc;
                else if (cur_k == 1) --au;
                ++gu;
                ++assigned_gu;
            } else if (!pz.locked[i] && pz.locked[j] && (seq[j] == 'G' || seq[j] == 'U')) {
                seq[i] = (seq[j] == 'G') ? 'U' : 'G';
                if (cur_k == 0) --gc;
                else if (cur_k == 1) --au;
                ++gu;
                ++assigned_gu;
            }
        }
    }

    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::uniform_int_distribution<int> bit(0, 1);
    std::vector<int> pair_map_idx(pz.n, -1);
    for (size_t k = 0; k < free_pairs.size(); ++k) pair_map_idx[free_pairs[k].first] = static_cast<int>(k);

    static const char* PAIR6[6] = {"GC", "CG", "AU", "UA", "GU", "UG"};
    auto pair6_code = [](char a, char b) -> int {
        if (a == 'G' && b == 'C') return 0;
        if (a == 'C' && b == 'G') return 1;
        if (a == 'A' && b == 'U') return 2;
        if (a == 'U' && b == 'A') return 3;
        if (a == 'G' && b == 'U') return 4;
        if (a == 'U' && b == 'G') return 5;
        return -1;
    };
    const int lim_g = pz.con.max_consec[2];
    const int lim_a = pz.con.max_consec[0];
    const int lim_c = pz.con.max_consec[1];
    const int lim_u = pz.con.max_consec[3];
    const bool any_consec = (lim_a > 0 || lim_c > 0 || lim_g > 0 || lim_u > 0);
    auto consec_pen_step = [&](char prev_b, int prev_run, char cur_b, int& out_run) -> int {
        out_run = (cur_b == prev_b) ? (prev_run + 1) : 1;
        int bc = base_code(cur_b);
        if (bc >= 0 && pz.con.max_consec[bc] > 0 && out_run >= pz.con.max_consec[bc]) return 100000;
        return 0;
    };

    // Orient pairs along each stem:
    // If stack_table is provided, run an exact small DP over (pcode, run5_cap, run3_cap) minimizing
    // exact Turner stack_table energies while strictly avoiding CONSECUTIVE_* runs!
    for (const auto& st : g.stems) {
        size_t slen = st.pairs.size();
        if (stack_table && slen >= 2 && (variant % 3 != 2 || any_consec)) {
            // Cap tracked run lengths at 3 (covers CONSECUTIVE_* limits 2..4; fallback handles larger)
            const int R = 4; // 0..3 -> 1..4+
            const int SMAX = 6 * R * R;
            const int INF = 1000000000;
            auto sid_of = [&](int pc, int r5, int r3) { return (pc * R + r5) * R + r3; };
            std::vector<std::vector<int>> dp(slen, std::vector<int>(SMAX, INF));
            std::vector<std::vector<int>> par(slen, std::vector<int>(SMAX, -1));
            auto cands_at = [&](size_t sidx, int out_pc[2]) -> int {
                const auto& pr = st.pairs[sidx];
                int pk = pair_map_idx[pr.first];
                if (pk < 0) {
                    int pc = pair6_code(seq[pr.first], seq[pr.second]);
                    if (pc >= 0) { out_pc[0] = pc; return 1; }
                    out_pc[0] = 2; return 1;
                }
                int kind = ptype[pk];
                out_pc[0] = kind * 2;
                out_pc[1] = kind * 2 + 1;
                return 2;
            };
            int c0[2]; int n0 = cands_at(0, c0);
            int jitter = (variant % 6 == 0) ? 0 : 28;
            for (int t = 0; t < n0; ++t) {
                int pc = c0[t];
                int noise = (jitter > 0) ? std::uniform_int_distribution<int>(0, jitter)(rng) : 0;
                dp[0][sid_of(pc, 0, 0)] = noise;
            }
            for (size_t sidx = 1; sidx < slen; ++sidx) {
                int cc[2]; int nc = cands_at(sidx, cc);
                for (int ps = 0; ps < SMAX; ++ps) {
                    int pv = dp[sidx - 1][ps];
                    if (pv >= INF) continue;
                    int p_pc = ps / (R * R);
                    int p_r5 = (ps / R) % R + 1;
                    int p_r3 = (ps % R) + 1;
                    char p5 = PAIR6[p_pc][0], p3 = PAIR6[p_pc][1];
                    for (int t = 0; t < nc; ++t) {
                        int pc = cc[t];
                        char c5 = PAIR6[pc][0], c3 = PAIR6[pc][1];
                        int nr5 = 1, nr3 = 1;
                        int pen = consec_pen_step(p5, p_r5, c5, nr5) + consec_pen_step(p3, p_r3, c3, nr3);
                        int cr5 = std::min(nr5, R) - 1;
                        int cr3 = std::min(nr3, R) - 1;
                        int noise = (jitter > 0) ? std::uniform_int_distribution<int>(0, jitter)(rng) : 0;
                        int val = pv + stack_table[p_pc][pc] + pen + noise;
                        int ns = sid_of(pc, cr5, cr3);
                        if (val < dp[sidx][ns]) { dp[sidx][ns] = val; par[sidx][ns] = ps; }
                    }
                }
            }
            int best_s = 0, best_v = INF;
            for (int s = 0; s < SMAX; ++s) if (dp[slen - 1][s] < best_v) { best_v = dp[slen - 1][s]; best_s = s; }
            int cur_s = best_s;
            for (int sidx = static_cast<int>(slen) - 1; sidx >= 0; --sidx) {
                int pc = cur_s / (R * R);
                const auto& pr = st.pairs[sidx];
                if (pair_map_idx[pr.first] >= 0) {
                    seq[pr.first] = PAIR6[pc][0];
                    seq[pr.second] = PAIR6[pc][1];
                }
                cur_s = par[sidx][cur_s];
                if (cur_s < 0 && sidx > 0) cur_s = 0;
            }
        } else {
            int orient = bit(rng);
            for (const auto& pr : st.pairs) {
                int pk = pair_map_idx[pr.first];
                if (pk < 0) continue;
                int kind = ptype[pk];
                // Never alternate GU/UG blindly (causes +0.60/+1.00 seams); keep GU blocks tandem when unconstrained!
                if (kind != 2 && uni(rng) < 0.72) orient ^= 1;
                if (kind == 0) { seq[pr.first] = orient ? 'G' : 'C'; seq[pr.second] = orient ? 'C' : 'G'; }
                else if (kind == 1) { seq[pr.first] = orient ? 'A' : 'U'; seq[pr.second] = orient ? 'U' : 'A'; }
                else {
                    char a = orient ? 'G' : 'U', b = orient ? 'U' : 'G';
                    if (any_consec) {
                        seq[pr.first] = a; seq[pr.second] = b;
                        if (!consec_ok_at(seq, pr.first, pz.con.max_consec) || !consec_ok_at(seq, pr.second, pz.con.max_consec)) {
                            orient ^= 1;
                            a = orient ? 'G' : 'U'; b = orient ? 'U' : 'G';
                        }
                    }
                    seq[pr.first] = a; seq[pr.second] = b;
                }
            }
        }
    }

    // Unpaired bases:
    // - Pure AU (max_gc==0 && max_gu==0): C is completely inert (best).
    // - Low-GC + GU-heavy (max_gc <= 5 && min_gu >= 10, OR max_gc == 0 && max_gu > 0):
    //     NEVER flood loops with C (C forms strong illegal G-C rivals against stem Gs)!
    //     A is completely safe vs G/C/A; occasional U for mismatches/hairpins.
    // - General: A / C / U / G respecting CONSECUTIVE_* in O(1)!
    bool pure_au = (max_gc == 0 && max_gu == 0);
    bool gu_heavy_low_gc = (!pure_au && max_gc <= 5 && (min_gu >= 10 || max_gc == 0));
    static const char* FILLERS[4] = {"AAAA", "AAAC", "AUAC", "CCCC"};
    const char* fl = FILLERS[variant % 4];
    std::uniform_int_distribution<int> fdist(0, 3);
    for (int i : g.unpaired_0) {
        if (pz.locked[i]) continue;
        char b = 'A';
        if (pure_au) b = (uni(rng) < 0.70) ? 'C' : 'A';
        else if (gu_heavy_low_gc) b = (uni(rng) < 0.80) ? 'A' : (uni(rng) < 0.85 ? 'U' : 'G');
        else b = fl[fdist(rng)];
        seq[i] = b;
        if (any_consec && !consec_ok_at(seq, i, pz.con.max_consec)) {
            const char* alts = pure_au ? "ACU" : (gu_heavy_low_gc ? "AUGC" : "ACUG");
            for (const char* p = alts; *p; ++p) {
                seq[i] = *p;
                if (consec_ok_at(seq, i, pz.con.max_consec)) break;
            }
        }
    }
    // Enforce Triloop GC-closing theorem orientation + GA mismatch on EternaFold/LFE openings
    if (is_ef_family) {
        for (const auto& pr : g.pairs_0) {
            int i = pr.first, j = pr.second;
            if (!is_triloop_pair(i, j)) continue;
            if (pair_kind(seq[i], seq[j]) == 0) {
                bool par_ua = (i > 0 && j + 1 < pz.n && g.pt0[i - 1] == j + 1 && seq[i - 1] == 'U' && seq[j + 1] == 'A');
                char wi = par_ua ? 'C' : 'G', wj = par_ua ? 'G' : 'C';
                if (!pz.locked[i] && !pz.locked[j]) {
                    seq[i] = wi; seq[j] = wj;
                }
                if (!pz.locked[i + 1]) seq[i + 1] = 'G';
                if (!pz.locked[j - 1]) seq[j - 1] = 'A';
            }
        }
    }
    return seq;
}

// Multi-state union-graph bipartite component coloring opening
inline std::string make_multistate_opening(const Puzzle& pz, const TargetGraph& g, std::mt19937_64& rng, int variant = 0) {
    std::string seq = pz.begin_seq;
    for (int i = 0; i < pz.n; ++i) if (base_code(seq[i]) < 0) seq[i] = 'A';
    std::uniform_int_distribution<int> bit(0, 1);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    double p_gc = (variant % 3 == 0) ? 0.65 : ((variant % 3 == 1) ? 0.45 : 0.80);

    for (const auto& ci : g.comps) {
        if (ci.nodes.size() == 1) {
            int u = ci.nodes[0];
            if (!pz.locked[u]) {
                double r = uni(rng);
                seq[u] = (r < 0.55) ? 'A' : ((r < 0.85) ? 'C' : 'U');
            }
            continue;
        }
        if (!ci.is_free) {
            // Propagate locks with greedy compatibility
            std::vector<char> assigned(pz.n, 0);
            for (int u : ci.nodes) if (pz.locked[u]) assigned[u] = 1;
            for (int pass = 0; pass < 4; ++pass) {
                for (const auto& e : ci.edges) {
                    int u = e.first, v = e.second;
                    if (assigned[u] && !assigned[v]) {
                        char b = seq[u];
                        seq[v] = (b == 'G') ? (uni(rng) < 0.75 ? 'C' : 'U') :
                                 (b == 'C') ? 'G' :
                                 (b == 'A') ? 'U' : (uni(rng) < 0.75 ? 'A' : 'G');
                        assigned[v] = 1;
                    } else if (assigned[v] && !assigned[u]) {
                        char b = seq[v];
                        seq[u] = (b == 'G') ? (uni(rng) < 0.75 ? 'C' : 'U') :
                                 (b == 'C') ? 'G' :
                                 (b == 'A') ? 'U' : (uni(rng) < 0.75 ? 'A' : 'G');
                        assigned[u] = 1;
                    }
                }
            }
            for (size_t k = 0; k < ci.nodes.size(); ++k) {
                int u = ci.nodes[k];
                if (!assigned[u]) {
                    seq[u] = (ci.color[k] == 0) ? (uni(rng) < p_gc ? 'G' : 'A') : (uni(rng) < p_gc ? 'C' : 'U');
                }
            }
            continue;
        }
        // Free component: choose purine/pyrimidine polarity and GC vs AU bias
        int flip = bit(rng);
        char pur = (uni(rng) < p_gc) ? 'G' : 'A';
        char pyr = (pur == 'G') ? 'C' : 'U';
        // Alternate slightly along larger components to avoid homopolymer/register slips
        bool mix = (ci.nodes.size() >= 4 && uni(rng) < 0.75);
        for (size_t k = 0; k < ci.nodes.size(); ++k) {
            int u = ci.nodes[k];
            int c = ci.color[k] ^ flip;
            if (mix) {
                bool use_gc = (uni(rng) < p_gc);
                seq[u] = (c == 0) ? (use_gc ? 'G' : 'A') : (use_gc ? 'C' : 'U');
            } else {
                seq[u] = (c == 0) ? pur : pyr;
            }
        }
    }
    return seq;
}

}  // namespace rnanvil
