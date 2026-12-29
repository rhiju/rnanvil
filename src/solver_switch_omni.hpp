#pragma once
#include "engine_hub.hpp"
#include "puzzle.hpp"
#include "solver_mfe.hpp"
#include "validator.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace rnanvil {

// Faithful C++17 port of autokit_switch/library/v2_8710065_agent_g01.py:
//   - Canonical bipartite union-graph Component decomposition + 1-hop lock propagation
//   - Exact enumeration (<= 64 solutions) + fast polarity-preserving sampler & neighbors
//   - Local competitor tests (maximal stack deletions + 1-nt-bulge helix extensions)
//   - 3-pass zero-fold initialization + lazy branch-and-bound priority-queue helix_search()
//   - Dynamic Move-To-Front decoy pool + exact cross-state target lower bounds
//   - Intermediate state-by-state fold pruning + share_plain reuse
//   - Exact branch-and-bound coordinate descent local_search() (with optional tabu pinning)
//   - misfold_pin_escape() + pair_polish() + warm_start() + diverse elite ILS
namespace sw_omni {

static constexpr int MAX_ENUM = 64;
static constexpr int MAX_DECOYS = 20;
static constexpr double LB_TOL = 0.06;

inline std::vector<std::vector<int>> loop_groups_of(const std::vector<int>& pt) {
    int n = static_cast<int>(pt.size());
    std::vector<std::vector<int>> groups;
    auto walk = [&](auto& self, int left, int right, std::vector<int> enc) -> void {
        std::vector<int> members = std::move(enc);
        int i = left;
        while (i <= right) {
            int j = pt[i];
            if (j > i) {
                members.push_back(i);
                members.push_back(j);
                self(self, i + 1, j - 1, {i, j});
                i = j + 1;
            } else {
                members.push_back(i);
                ++i;
            }
        }
        if (members.size() > 1) groups.push_back(std::move(members));
    };
    walk(walk, 0, n - 1, {});
    return groups;
}

inline int consecutive_penalty(const std::string& seq, const int max_consec[4]) {
    int pen = 0;
    static const char B[4] = {'A', 'C', 'G', 'U'};
    for (int bi = 0; bi < 4; ++bi) {
        int lim = max_consec[bi];
        if (lim <= 0) continue;
        int best_r = 0, cur_r = 0;
        for (char c : seq) {
            if (c == B[bi]) { ++cur_r; if (cur_r > best_r) best_r = cur_r; }
            else cur_r = 0;
        }
        if (best_r >= lim) pen += (best_r - lim + 1);
    }
    return pen;
}

inline int extra_constraint_penalty(const Puzzle& pz, const std::string& seq, const std::string& struct0) {
    int pen = consecutive_penalty(seq, pz.con.max_consec);
    const auto& c = pz.con;
    if (c.max_gc >= 0 || c.min_gc > 0 || c.min_gu > 0 || c.max_gu >= 0 || c.min_au > 0 || c.max_au >= 0 || c.min_pairs > 0) {
        int gc = 0, au = 0, gu = 0;
        std::vector<int> pt;
        try { pt = pair_table(struct0); } catch (...) { return pen; }
        count_pairs(seq, pt, gc, au, gu);
        if (c.max_gc >= 0 && gc > c.max_gc) pen += (gc - c.max_gc);
        if (c.min_gc > 0 && gc < c.min_gc) pen += (c.min_gc - gc);
        if (c.min_gu > 0 && gu < c.min_gu) pen += (c.min_gu - gu);
        if (c.max_gu >= 0 && gu > c.max_gu) pen += (gu - c.max_gu);
        if (c.min_au > 0 && au < c.min_au) pen += (c.min_au - au);
        if (c.max_au >= 0 && au > c.max_au) pen += (au - c.max_au);
        if (c.min_pairs > 0 && (gc + au + gu) < c.min_pairs) pen += (c.min_pairs - (gc + au + gu));
    }
    return pen;
}

struct OmniComponent {
    std::vector<int> nodes;
    std::vector<std::vector<int>> edges;
    std::vector<std::pair<int, int>> uedges;  // u < v local indices
    bool bipartite = true;
    std::vector<int> side;
    std::vector<int> polarities;
    std::vector<std::vector<std::string>> domains;  // per polarity idx in [0..polarities.size())
    std::vector<std::string> sols;
    bool sols_complete = false;
    std::vector<std::string> shortlist;
    bool is_free = false;
    std::vector<bool> locked;
    std::string begin_bases;

    void init(std::vector<int> ns, const std::vector<std::vector<int>>& adj, const Puzzle& pz) {
        std::sort(ns.begin(), ns.end());
        nodes = std::move(ns);
        int m = static_cast<int>(nodes.size());
        locked.resize(m);
        begin_bases.resize(m);
        std::unordered_map<int, int> idx;
        for (int i = 0; i < m; ++i) {
            idx[nodes[i]] = i;
            locked[i] = pz.locked[nodes[i]];
            begin_bases[i] = pz.begin_seq[nodes[i]];
        }
        edges.assign(m, {});
        for (int i = 0; i < m; ++i) {
            for (int v : adj[nodes[i]]) {
                auto it = idx.find(v);
                if (it != idx.end()) {
                    edges[i].push_back(it->second);
                    if (i < it->second) uedges.push_back({i, it->second});
                }
            }
        }
        // Check bipartiteness
        side.assign(m, -1);
        bipartite = true;
        for (int s = 0; s < m && bipartite; ++s) {
            if (side[s] != -1) continue;
            side[s] = 0;
            std::vector<int> q = {s};
            while (!q.empty() && bipartite) {
                int u = q.back(); q.pop_back();
                for (int v : edges[u]) {
                    if (side[v] == -1) { side[v] = 1 - side[u]; q.push_back(v); }
                    else if (side[v] == side[u]) { bipartite = false; break; }
                }
            }
        }
        if (m == 1) {
            if (locked[0]) sols.push_back(std::string(1, begin_bases[0]));
            else { sols = {"A", "C", "G", "U"}; }
            sols_complete = true;
            is_free = sols.size() > 1;
            return;
        }
        if (bipartite) {
            for (int pol = 0; pol < 2; ++pol) {
                std::vector<std::string> dom(m);
                bool ok = true;
                for (int i = 0; i < m; ++i) {
                    std::string allowed = (side[i] == pol) ? "AG" : "CU";
                    if (locked[i]) {
                        if (allowed.find(begin_bases[i]) == std::string::npos) { ok = false; break; }
                        dom[i] = std::string(1, begin_bases[i]);
                    } else {
                        dom[i] = allowed;
                    }
                }
                if (!ok) continue;
                // 1-hop propagation from locked A/C bases
                for (int i = 0; i < m && ok; ++i) {
                    if (!locked[i]) continue;
                    char ch = begin_bases[i];
                    char req = (ch == 'A') ? 'U' : ((ch == 'C') ? 'G' : '\0');
                    if (!req) continue;
                    for (int j : edges[i]) {
                        if (dom[j].find(req) == std::string::npos) { ok = false; break; }
                        dom[j] = std::string(1, req);
                    }
                }
                if (!ok) continue;
                // Reject forced A-C conflict
                for (int i = 0; i < m && ok; ++i) {
                    if (dom[i].size() == 1 && dom[i][0] == 'A') {
                        for (int j : edges[i]) {
                            if (dom[j].size() == 1 && dom[j][0] == 'C') { ok = false; break; }
                        }
                    }
                }
                if (ok) {
                    polarities.push_back(pol);
                    domains.push_back(std::move(dom));
                }
            }
        }
        enumerate_up_to(MAX_ENUM + 1);
        if (static_cast<int>(sols.size()) <= MAX_ENUM) {
            sols_complete = true;
            is_free = sols.size() > 1;
        } else {
            sols.clear();
            sols_complete = false;
            for (int i = 0; i < m; ++i) if (!locked[i]) { is_free = true; break; }
        }
        if (sols_complete && sols.size() > 6) {
            std::vector<int> wcounts(sols.size(), 0);
            int min_w = 1000000;
            for (size_t si = 0; si < sols.size(); ++si) {
                int w = 0;
                for (const auto& e : uedges) {
                    char a = sols[si][e.first], b = sols[si][e.second];
                    if ((a == 'G' && b == 'U') || (a == 'U' && b == 'G')) ++w;
                }
                wcounts[si] = w;
                if (w < min_w) min_w = w;
            }
            for (size_t si = 0; si < sols.size(); ++si) {
                if (wcounts[si] <= min_w + 1) shortlist.push_back(sols[si]);
            }
        }
    }

    void enumerate_up_to(int limit) {
        int m = static_cast<int>(nodes.size());
        std::vector<std::vector<int>> back(m);
        for (int i = 0; i < m; ++i) {
            for (int v : edges[i]) if (v < i) back[i].push_back(v);
        }
        std::string a(m, 'A');
        sols.clear();
        if (!polarities.empty()) {
            for (size_t pi = 0; pi < polarities.size(); ++pi) {
                const auto& dom = domains[pi];
                auto bt = [&](auto& self, int pos) -> void {
                    if (static_cast<int>(sols.size()) >= limit) return;
                    if (pos == m) { sols.push_back(a); return; }
                    for (char c : dom[pos]) {
                        bool ok = true;
                        for (int q : back[pos]) {
                            if (!is_canonical(a[q], c)) { ok = false; break; }
                        }
                        if (ok) { a[pos] = c; self(self, pos + 1); }
                    }
                };
                bt(bt, 0);
            }
        } else {
            auto bt = [&](auto& self, int pos) -> void {
                if (static_cast<int>(sols.size()) >= limit) return;
                if (pos == m) { sols.push_back(a); return; }
                std::string dom = locked[pos] ? std::string(1, begin_bases[pos]) : std::string("ACGU");
                for (char c : dom) {
                    bool ok = true;
                    for (int q : back[pos]) {
                        if (!is_canonical(a[q], c)) { ok = false; break; }
                    }
                    if (ok) { a[pos] = c; self(self, pos + 1); }
                }
            };
            bt(bt, 0);
        }
    }

    std::string sample_pol(size_t pi, std::mt19937_64& rng) const {
        if (sols_complete && !sols.empty()) {
            return sols[std::uniform_int_distribution<size_t>(0, sols.size() - 1)(rng)];
        }
        int m = static_cast<int>(nodes.size());
        if (!polarities.empty()) {
            size_t use_pi = pi % polarities.size();
            const auto& dom = domains[use_pi];
            std::string a(m, '\0');
            std::vector<int> order(m);
            std::iota(order.begin(), order.end(), 0);
            std::shuffle(order.begin(), order.end(), rng);
            for (int i : order) {
                if (dom[i].size() == 1) {
                    a[i] = dom[i][0];
                } else {
                    char forbid = '\0';
                    for (int j : edges[i]) {
                        if (a[j] == 'C') { forbid = 'A'; break; }
                        if (a[j] == 'A') { forbid = 'C'; break; }
                    }
                    if (forbid == '\0') {
                        a[i] = dom[i][std::uniform_int_distribution<size_t>(0, dom[i].size() - 1)(rng)];
                    } else {
                        a[i] = (forbid == 'A') ? 'G' : 'U';
                    }
                }
            }
            return a;
        }
        std::string a(m, 'A');
        static const char* B = "ACGU";
        for (int i = 0; i < m; ++i) a[i] = locked[i] ? begin_bases[i] : B[rng() % 4];
        return a;
    }

    std::string sample(std::mt19937_64& rng) const {
        if (sols_complete && !sols.empty()) {
            return sols[std::uniform_int_distribution<size_t>(0, sols.size() - 1)(rng)];
        }
        if (!polarities.empty()) {
            size_t pi = std::uniform_int_distribution<size_t>(0, polarities.size() - 1)(rng);
            return sample_pol(pi, rng);
        }
        return sample_pol(0, rng);
    }

    std::vector<std::string> neighbors(const std::string& cur, std::mt19937_64& rng) const {
        std::vector<std::string> out;
        if (sols_complete) {
            for (const auto& s : sols) if (s != cur) out.push_back(s);
            return out;
        }
        int m = static_cast<int>(nodes.size());
        std::unordered_set<std::string> seen;
        seen.insert(cur);
        if (!polarities.empty()) {
            int cur_pi = -1;
            for (size_t pi = 0; pi < polarities.size(); ++pi) {
                const auto& dom = domains[pi];
                bool ok = true;
                for (int i = 0; i < m; ++i) if (dom[i].find(cur[i]) == std::string::npos) { ok = false; break; }
                if (ok) { cur_pi = static_cast<int>(pi); break; }
            }
            // 1. Single-node toggle with minimal 1-hop A-C repair (exact v2_8710065 port)
            if (cur_pi >= 0) {
                const auto& dom = domains[cur_pi];
                for (int i = 0; i < m; ++i) {
                    if (dom[i].size() < 2) continue;
                    char other = (cur[i] == dom[i][0]) ? dom[i][1] : dom[i][0];
                    std::string arr = cur;
                    arr[i] = other;
                    bool ok = true;
                    if (other == 'A') {
                        for (int j : edges[i]) {
                            if (arr[j] == 'C') {
                                if (dom[j].find('U') != std::string::npos) arr[j] = 'U';
                                else { ok = false; break; }
                            }
                        }
                    } else if (other == 'C') {
                        for (int j : edges[i]) {
                            if (arr[j] == 'A') {
                                if (dom[j].find('G') != std::string::npos) arr[j] = 'G';
                                else { ok = false; break; }
                            }
                        }
                    }
                    if (ok && seen.insert(arr).second) out.push_back(std::move(arr));
                }
            }
            // 2. Polarity flip moves: involution (A<->C, G<->U) and WC flip (A<->U, G<->C)
            auto inv_b = [](char c) -> char {
                return (c == 'A') ? 'C' : (c == 'C' ? 'A' : (c == 'G' ? 'U' : 'G'));
            };
            auto wc_b = [](char c) -> char {
                return (c == 'A') ? 'U' : (c == 'U' ? 'A' : (c == 'G' ? 'C' : 'G'));
            };
            for (size_t pi = 0; pi < polarities.size(); ++pi) {
                if (static_cast<int>(pi) == cur_pi) continue;
                const auto& dom = domains[pi];
                std::string arr(m, 'A');
                bool ok1 = true;
                for (int i = 0; i < m; ++i) {
                    arr[i] = inv_b(cur[i]);
                    if (dom[i].find(arr[i]) == std::string::npos) ok1 = false;
                }
                if (ok1 && seen.insert(arr).second) out.push_back(std::move(arr));

                std::string arr2(m, 'A');
                for (int i = 0; i < m; ++i) {
                    char w = wc_b(cur[i]);
                    arr2[i] = (dom[i].find(w) != std::string::npos) ? w : dom[i][0];
                }
                for (int i = 0; i < m; ++i) {
                    if (arr2[i] == 'A') {
                        for (int j : edges[i]) {
                            if (arr2[j] == 'C') {
                                if (dom[j].find('U') != std::string::npos) arr2[j] = 'U';
                                else if (dom[i].find('G') != std::string::npos) arr2[i] = 'G';
                            }
                        }
                    }
                }
                bool ok2 = true;
                for (int i = 0; i < m && ok2; ++i) {
                    if (dom[i].find(arr2[i]) == std::string::npos) ok2 = false;
                    for (int j : edges[i]) if (!is_canonical(arr2[i], arr2[j])) { ok2 = false; break; }
                }
                if (ok2 && seen.insert(arr2).second) out.push_back(std::move(arr2));
            }
            // 3. Fresh samples for diversity
            for (int k = 0; k < 8; ++k) {
                std::string s = sample(rng);
                if (seen.insert(s).second) out.push_back(std::move(s));
            }
            return out;
        }
        // Non-bipartite fallback
        static const char* B = "ACGU";
        for (int i = 0; i < m; ++i) {
            if (locked[i]) continue;
            for (int bi = 0; bi < 4; ++bi) {
                if (B[bi] == cur[i]) continue;
                std::string s = cur;
                s[i] = B[bi];
                if (seen.insert(s).second) out.push_back(std::move(s));
            }
        }
        return out;
    }
};

struct Decoy {
    std::string st;
    std::vector<std::pair<int, int>> ps;
    std::vector<short> pt1;
    bool has_site = false;
};

struct EvalRec {
    double obj = 1e9;
    double gap = 1e9;
    int bp = 999999;
    double c_pen = 0.0;
    std::vector<double> gs;
    std::vector<int> bps;
    std::vector<std::string> preds;
};

struct LocalTest {
    int k = 0;
    std::string rival;
    std::vector<short> pt1;
    double bonus = 0.0;
    std::vector<int> region;
    std::vector<std::pair<int, int>> added;
    std::unordered_map<std::string, double> cache;
};

struct ContextRec {
    int k = 0;
    std::vector<int> ctx_pos;
    std::unordered_map<std::string, std::unordered_map<std::string, double>> cache;
};

struct RivalRec {
    std::string st;
    std::vector<std::pair<int, int>> ps;
    std::vector<short> pt1;
    std::vector<double> bonuses;  // per state k
};

struct EliteRec {
    double obj = 1e9;
    int bp = 999999;
    std::string seq;
    EvalRec er;
};

inline void solve_switch_omni(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                              double deadline, std::atomic<bool>& stop_flag,
                              int seed, SolveOutcome& out,
                              const std::vector<std::string>& init_seqs = {}) {
    double t_start = now_sec();
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 0x517cc1b727220a95ULL);
    int n = pz.n;
    int ns = static_cast<int>(pz.states.size());
    bool is_v1 = (pz.folder == "Vienna");
    bool is_v2 = (pz.folder == "Vienna2");
    bool has_v_pt = (is_v1 && hub.v1.has_energy_pt()) || (is_v2 && hub.v2.has_energy_pt());

    std::vector<int> req_states;
    for (int k = 0; k < ns; ++k) if (pz.is_state_required(k)) req_states.push_back(k);
    if (req_states.empty()) return;

    bool has_extra_con = (pz.con.max_consec[0] > 0 || pz.con.max_consec[1] > 0 ||
                          pz.con.max_consec[2] > 0 || pz.con.max_consec[3] > 0 ||
                          pz.con.max_gc >= 0 || pz.con.min_gc > 0 ||
                          pz.con.min_gu > 0 || pz.con.max_gu >= 0 ||
                          pz.con.min_au > 0 || pz.con.max_au >= 0 || pz.con.min_pairs > 0);

    bool use_fast_fold = true;
    for (int k : req_states) {
        const auto& st = pz.states[k];
        if (!(st.type == "single" || st.uses_loop_site())) {
            use_fast_fold = false;
            break;
        }
    }
    if (is_v2 && !hub.v2.site_available) {
        for (int k : req_states) if (pz.states[k].uses_loop_site()) { use_fast_fold = false; break; }
    }

    std::vector<std::string> targets(ns);
    std::vector<std::vector<std::pair<int, int>>> target_pairs(ns);
    std::vector<std::set<std::pair<int, int>>> target_pair_set(ns);
    std::vector<std::vector<short>> target_pt1(ns);
    std::vector<double> bonus_d(ns, 0.0);
    std::vector<bool> target_has_site(ns, false);
    std::vector<std::vector<bool>> cross_has_site(ns, std::vector<bool>(ns, false));

    for (int k = 0; k < ns; ++k) {
        targets[k] = pz.states[k].target;
        bonus_d[k] = pz.states[k].uses_loop_site()
                         ? (pz.states[k].bonus_pos / 100.0)
                         : (pz.states[k].uses_old_site() ? (-old_site_bonus_kcal(pz.states[k])) : 0.0);
        for (int i = 0; i < n; ++i) {
            int j = pz.states[k].target_pt[i];
            if (j > i) { target_pairs[k].push_back({i, j}); target_pair_set[k].insert({i, j}); }
        }
        Vienna1Engine::pt0_to_pt1(pz.states[k].target_pt, target_pt1[k]);
        target_has_site[k] = pz.states[k].uses_loop_site()
                                 ? (pz.states[k].loop.valid && has_site(pz.states[k].target_pt, pz.states[k].loop))
                                 : (pz.states[k].uses_old_site() && has_old_site(pz.states[k].target_pt, pz.states[k]));
    }
    for (int k = 0; k < ns; ++k) {
        for (int m = 0; m < ns; ++m) {
            cross_has_site[k][m] = (pz.states[k].uses_loop_site() && pz.states[k].loop.valid && has_site(pz.states[m].target_pt, pz.states[k].loop));
        }
    }

    // Build fast exact energy helper (pt1-based, zero-alloc on canonical structures!)
    std::vector<short> tmp_S, tmp_S1, tmp_pt1;
    auto fast_energy_pt = [&](const std::string& seq, std::vector<short>& pt1) -> double {
        if (has_v_pt) {
            Vienna1Engine::encode_seq(seq, tmp_S, tmp_S1);
            int cc = is_v1 ? hub.v1.energy_pt_cc(seq, pt1.data(), tmp_S.data(), tmp_S1.data())
                           : hub.v2.energy_pt_cc(seq, pt1.data(), tmp_S.data(), tmp_S1.data());
            return std::round(static_cast<double>(cc)) / 100.0;
        }
        return 0.0;
    };
    auto plain_energy = [&](const std::string& seq, const std::string& st) -> double {
        if (is_v1) return hub.v1.energy_quiet(seq, st);
        if (is_v2) return hub.v2.energy_quiet(seq, st);
        return hub.state_energy(pz, seq, 0, st);
    };
    auto plain_energy_cached_pt = [&](const std::string& seq, const std::string& st, std::vector<short>& pt1) -> double {
        if (has_v_pt) return fast_energy_pt(seq, pt1);
        return plain_energy(seq, st);
    };

    // Build multi-state union-graph components (deduplicate shared pairs across states!)
    std::vector<std::vector<int>> adj(n);
    for (int k : req_states) {
        for (const auto& pr : target_pairs[k]) {
            adj[pr.first].push_back(pr.second);
            adj[pr.second].push_back(pr.first);
        }
    }
    for (int i = 0; i < n; ++i) {
        std::sort(adj[i].begin(), adj[i].end());
        adj[i].erase(std::unique(adj[i].begin(), adj[i].end()), adj[i].end());
    }
    std::vector<bool> vis(n, false);
    std::vector<OmniComponent> all_comps;
    for (int i = 0; i < n; ++i) {
        if (vis[i]) continue;
        std::vector<int> nodes;
        std::vector<int> q = {i};
        vis[i] = true;
        while (!q.empty()) {
            int u = q.back(); q.pop_back();
            nodes.push_back(u);
            for (int v : adj[u]) if (!vis[v]) { vis[v] = true; q.push_back(v); }
        }
        OmniComponent c;
        c.init(std::move(nodes), adj, pz);
        all_comps.push_back(std::move(c));
    }

    std::vector<OmniComponent> free_comps, fixed_comps;
    for (auto& c : all_comps) {
        if (c.is_free) free_comps.push_back(std::move(c));
        else fixed_comps.push_back(std::move(c));
    }

    if (free_comps.empty()) {
        std::string seq = pz.begin_seq;
        for (const auto& c : fixed_comps) {
            std::string sol = c.sample(rng);
            for (size_t i = 0; i < c.nodes.size(); ++i) seq[c.nodes[i]] = sol[i];
        }
        EvalResult er = hub.evaluate(pz, seq, false);
        ++out.evals;
        if (er.solved) { out.solved = true; out.seq = seq; out.bp = 0; out.gap = 0.0; out.stage = "sw_omni_fixed"; }
        return;
    }

    int n_fc = static_cast<int>(free_comps.size());
    std::vector<int> pos_to_fc(n, -1);
    for (int idx = 0; idx < n_fc; ++idx) {
        for (int u : free_comps[idx].nodes) pos_to_fc[u] = idx;
    }
    std::vector<std::set<int>> fc_nb_set(n_fc);
    for (int idx = 0; idx < n_fc; ++idx) {
        for (int u : free_comps[idx].nodes) {
            if (u > 0 && pos_to_fc[u - 1] >= 0 && pos_to_fc[u - 1] != idx) fc_nb_set[idx].insert(pos_to_fc[u - 1]);
            if (u + 1 < n && pos_to_fc[u + 1] >= 0 && pos_to_fc[u + 1] != idx) fc_nb_set[idx].insert(pos_to_fc[u + 1]);
        }
    }
    std::vector<std::vector<std::vector<int>>> state_groups(ns);
    for (int k : req_states) {
        state_groups[k] = loop_groups_of(pz.states[k].target_pt);
        for (const auto& grp : state_groups[k]) {
            if (grp.size() <= 16) {
                std::vector<int> fcs;
                for (int u : grp) if (pos_to_fc[u] >= 0) fcs.push_back(pos_to_fc[u]);
                for (int a : fcs) for (int b : fcs) if (a != b) fc_nb_set[a].insert(b);
            }
        }
    }
    std::vector<std::vector<int>> fc_neighbors(n_fc);
    for (int i = 0; i < n_fc; ++i) fc_neighbors[i].assign(fc_nb_set[i].begin(), fc_nb_set[i].end());

    std::string base_template = pz.begin_seq;
    for (const auto& c : fixed_comps) {
        std::string sol = c.sample(rng);
        for (size_t i = 0; i < c.nodes.size(); ++i) base_template[c.nodes[i]] = sol[i];
    }

    auto make_decoy = [&](const std::string& st, int k) -> Decoy {
        Decoy d;
        d.st = st;
        std::vector<int> pt;
        try { pt = pair_table(st); } catch (...) { pt.assign(n, -1); }
        for (int i = 0; i < n; ++i) if (pt[i] > i) d.ps.push_back({i, pt[i]});
        Vienna1Engine::pt0_to_pt1(pt, d.pt1);
        d.has_site = (pz.states[k].uses_loop_site() && pz.states[k].loop.valid && has_site(pt, pz.states[k].loop));
        return d;
    };

    auto decoy_state_energy = [&](const std::string& seq, Decoy& d, int k) -> double {
        bool bad = false;
        for (const auto& pr : d.ps) {
            if (!is_canonical(seq[pr.first], seq[pr.second])) { bad = true; break; }
        }
        if (!bad) {
            double e = plain_energy_cached_pt(seq, d.st, d.pt1);
            if (d.has_site) e -= bonus_d[k];
            return e;
        }
        std::string sv(n, '.');
        std::vector<int> pt(n, -1);
        for (const auto& pr : d.ps) {
            if (is_canonical(seq[pr.first], seq[pr.second])) {
                sv[pr.first] = '('; sv[pr.second] = ')';
                pt[pr.first] = pr.second; pt[pr.second] = pr.first;
            }
        }
        double e;
        if (has_v_pt) {
            std::vector<short> pt1;
            Vienna1Engine::pt0_to_pt1(pt, pt1);
            e = fast_energy_pt(seq, pt1);
        } else {
            e = plain_energy(seq, sv);
        }
        if (pz.states[k].uses_loop_site() && pz.states[k].loop.valid && has_site(pt, pz.states[k].loop)) e -= bonus_d[k];
        return e;
    };

    std::vector<std::vector<Decoy>> decoys(ns);
    std::string empty_s(n, '.');
    for (int k : req_states) {
        if (targets[k] != empty_s) decoys[k].push_back(make_decoy(empty_s, k));
    }
    auto add_decoy = [&](int k, const std::string& pred_s) {
        if (pred_s == targets[k]) return;
        auto& dl = decoys[k];
        for (size_t i = 0; i < dl.size(); ++i) {
            if (dl[i].st == pred_s) {
                if (i > 0) { Decoy tmp = std::move(dl[i]); dl.erase(dl.begin() + i); dl.insert(dl.begin(), std::move(tmp)); }
                return;
            }
        }
        dl.insert(dl.begin(), make_decoy(pred_s, k));
        if (static_cast<int>(dl.size()) > MAX_DECOYS) dl.pop_back();
    };

    auto target_energies = [&](const std::string& seq, std::vector<double>& et, std::vector<double>& plain_e) {
        et.assign(ns, 0.0);
        plain_e.assign(ns, 0.0);
        for (int k : req_states) {
            bool reused = false;
            for (int m : req_states) {
                if (m >= k) break;
                if (targets[m] == targets[k]) { plain_e[k] = plain_e[m]; reused = true; break; }
            }
            if (!reused) plain_e[k] = plain_energy_cached_pt(seq, targets[k], target_pt1[k]);
            double off = target_has_site[k] ? bonus_d[k] : 0.0;
            et[k] = std::round((plain_e[k] - off) * 100.0) / 100.0;
        }
    };

    double w_max = (req_states.size() > 1) ? 0.35 : 0.0;
    double w_cons = 5.0;
    double min_pos_b = 1e9;
    for (int k : req_states) if (bonus_d[k] > 0.0 && bonus_d[k] < min_pos_b) min_pos_b = bonus_d[k];
    double warm_margin = (min_pos_b < 1e8) ? std::min(0.5, 0.15 * min_pos_b) : 0.5;
    int n_ord_pairs = static_cast<int>(req_states.size()) * std::max(0, static_cast<int>(req_states.size()) - 1);
    double bal_margin = (min_pos_b < 1e8) ? std::min(1.0, 0.25 * min_pos_b) : 0.5;
    double w_bal = (n_ord_pairs > 0) ? (0.02 / n_ord_pairs) : 0.0;

    std::unordered_map<std::string, EvalRec> eval_cache;
    static constexpr size_t CACHE_LIMIT = 15000;
    std::vector<double> state_prunes(ns, 1.0);

    bool has_gbest = false;
    int gbest_bp = 999999;
    double gbest_gap = 1e9;
    std::string gbest_seq;
    int last_gbest_evals = 0;

    auto heartbeat = [&](const char* stage, int fallback_bp, double fallback_gap, const std::string& fallback_seq) {
        emit_wasm_progress(out.evals,
                           has_gbest ? gbest_bp : fallback_bp,
                           has_gbest ? gbest_gap : fallback_gap,
                           t_start,
                           stage,
                           has_gbest ? gbest_seq : fallback_seq,
                           false);
    };

    auto register_if_best = [&](const std::string& seq, const EvalRec& r, const char* stage) -> bool {
        if (r.bp == 0 && r.c_pen == 0.0) {
            EvalResult ev = hub.evaluate(pz, seq, false);
            ++out.evals;
            if (ev.solved) {
                stop_flag.store(true);
                out.solved = true; out.seq = seq; out.bp = 0; out.gap = 0.0; out.stage = stage; out.reasons.clear();
                emit_wasm_progress(out.evals, 0, 0.0, t_start, stage, seq, true);
                return true;
            }
        }
        bool better = !has_gbest || (r.bp < gbest_bp) || (r.bp == gbest_bp && r.gap < gbest_gap - 1e-6);
        if (better) {
            EvalResult ev = hub.evaluate(pz, seq, false);
            ++out.evals;
            if (ev.solved) {
                stop_flag.store(true);
                out.solved = true; out.seq = seq; out.bp = 0; out.gap = 0.0; out.stage = stage; out.reasons.clear();
                emit_wasm_progress(out.evals, 0, 0.0, t_start, stage, seq, true);
                return true;
            }
            has_gbest = true; gbest_bp = ev.bp; gbest_gap = ev.gap; gbest_seq = seq;
            last_gbest_evals = out.evals;
            out.seq = seq; out.bp = ev.bp; out.gap = ev.gap; out.reasons = ev.reasons; out.stage = stage;
            emit_wasm_progress(out.evals, gbest_bp, gbest_gap, t_start, stage, gbest_seq, false);
        } else {
            emit_wasm_progress(out.evals, gbest_bp, gbest_gap, t_start, stage, gbest_seq, false);
        }
        return false;
    };

    struct LBInfo {
        double lb_obj = 0.0;
        std::vector<double> lbs, et, plain_e;
        double c_pen_lb = 0.0, bal_pen = 0.0;
    };

    auto compute_lb = [&](const std::string& seq, double max_obj, LBInfo& info) -> bool {
        target_energies(seq, info.et, info.plain_e);
        info.c_pen_lb = (pz.con.max_consec[0] > 0 || pz.con.max_consec[1] > 0 ||
                         pz.con.max_consec[2] > 0 || pz.con.max_consec[3] > 0)
                            ? w_cons * consecutive_penalty(seq, pz.con.max_consec)
                            : 0.0;
        info.lbs.assign(ns, 0.0);
        info.bal_pen = 0.0;
        if (req_states.size() > 1) {
            for (int k : req_states) {
                double etk = info.et[k], lbk = 0.0;
                for (int m : req_states) {
                    if (m == k) continue;
                    double em_in_k = info.plain_e[m] - (cross_has_site[k][m] ? bonus_d[k] : 0.0);
                    double gap_km = etk - em_in_k;
                    if (gap_km > lbk) lbk = gap_km;
                    if (gap_km + bal_margin > 0.0) info.bal_pen += w_bal * (gap_km + bal_margin);
                }
                info.lbs[k] = lbk;
            }
            double s_lb = 0.0, m_lb = 0.0;
            for (int k : req_states) { s_lb += info.lbs[k]; if (info.lbs[k] > m_lb) m_lb = info.lbs[k]; }
            if (s_lb + w_max * m_lb + info.c_pen_lb + info.bal_pen > max_obj + LB_TOL) return false;
        }
        for (int k : req_states) {
            auto& dl = decoys[k];
            if (dl.empty()) continue;
            double etk = info.et[k], lbk = info.lbs[k];
            for (size_t idx_d = 0; idx_d < dl.size(); ++idx_d) {
                double ed = decoy_state_energy(seq, dl[idx_d], k);
                double gap_d = etk - ed;
                if (gap_d > lbk) {
                    lbk = gap_d;
                    info.lbs[k] = lbk;
                    double s_lb = 0.0, m_lb = 0.0;
                    for (int j : req_states) { s_lb += info.lbs[j]; if (info.lbs[j] > m_lb) m_lb = info.lbs[j]; }
                    if (s_lb + w_max * m_lb + info.c_pen_lb + info.bal_pen > max_obj + LB_TOL) {
                        if (idx_d > 0) {
                            Decoy tmp = std::move(dl[idx_d]);
                            dl.erase(dl.begin() + idx_d);
                            dl.insert(dl.begin(), std::move(tmp));
                        }
                        return false;
                    }
                }
            }
        }
        double s_lb = 0.0, m_lb = 0.0;
        for (int k : req_states) { s_lb += info.lbs[k]; if (info.lbs[k] > m_lb) m_lb = info.lbs[k]; }
        info.lb_obj = s_lb + w_max * m_lb + info.c_pen_lb + info.bal_pen;
        return true;
    };

    auto fold_with_bound = [&](const std::string& seq, const LBInfo& info, double max_obj,
                               const std::vector<int>& state_order, bool share_plain, EvalRec& res) -> bool {
        auto cit = eval_cache.find(seq);
        if (cit != eval_cache.end()) { res = cit->second; return true; }

        if (!use_fast_fold) {
            EvalResult er = hub.evaluate(pz, seq, false);
            ++out.evals;
            res.preds = er.preds;
            res.gs.assign(ns, 0.0);
            res.bps.assign(ns, 0);
            double sum_g = 0.0, max_g = 0.0;
            int sum_bp = 0;
            for (int k : req_states) {
                double gk = std::max(0.0, std::round((er.e_targets[k] - er.e_preds[k]) * 100.0) / 100.0);
                res.gs[k] = gk; sum_g += gk; if (gk > max_g) max_g = gk;
                res.bps[k] = er.state_bps[k]; sum_bp += res.bps[k];
                add_decoy(k, er.preds[k]);
            }
            res.c_pen = has_extra_con ? w_cons * extra_constraint_penalty(pz, seq, res.preds[0]) : 0.0;
            res.gap = std::round(sum_g * 100.0) / 100.0;
            res.bp = sum_bp;
            res.obj = res.gap + w_max * max_g + res.c_pen + info.bal_pen;
            if (eval_cache.size() < CACHE_LIMIT) eval_cache[seq] = res;
            return true;
        }

        res.preds.assign(ns, "");
        res.gs = info.lbs;
        bool has_plain = false;
        std::string plain_s;
        double plain_e = 0.0;
        for (size_t si = 0; si < state_order.size(); ++si) {
            int k = state_order[si];
            const auto& st = pz.states[k];
            std::string pk;
            double epk = 0.0;
            if (st.type == "single") {
                if (!has_plain) {
                    if (is_v1) hub.v1.fold(seq, plain_s, plain_e);
                    else if (is_v2) hub.v2.fold(seq, plain_s, plain_e);
                    has_plain = true;
                    ++out.evals;
                }
                pk = plain_s; epk = plain_e;
            } else {
                if (is_v1) hub.v1.fold_site(seq, st.loop.i, st.loop.p, st.loop.j, st.loop.q, st.bonus_pos, pk, epk);
                else if (is_v2) hub.v2.fold_site(seq, st.loop.i, st.loop.p, st.loop.j, st.loop.q, st.bonus_pos, pk, epk);
                ++out.evals;
                if (share_plain && !has_plain && st.bonus_pos >= 0) {
                    bool hs = false;
                    try { hs = st.loop.valid && has_site(pair_table(pk), st.loop); } catch (...) {}
                    if (!hs) { plain_s = pk; plain_e = epk; has_plain = true; }
                }
            }
            res.preds[k] = pk;
            double gk = std::max(0.0, std::round((info.et[k] - epk) * 100.0) / 100.0);
            res.gs[k] = gk;
            add_decoy(k, pk);
            if (si + 1 < state_order.size()) {
                double s_lb = 0.0, m_lb = 0.0;
                for (int j : req_states) { s_lb += res.gs[j]; if (res.gs[j] > m_lb) m_lb = res.gs[j]; }
                if (s_lb + w_max * m_lb + info.c_pen_lb + info.bal_pen > max_obj + LB_TOL) {
                    state_prunes[k] += 1.0;
                    return false;
                }
            }
        }
        res.bps.assign(ns, 0);
        double sum_g = 0.0, max_g = 0.0;
        int sum_bp = 0;
        for (int k : req_states) {
            if (res.preds[k] != targets[k]) {
                try { res.bps[k] = bp_distance(pz.states[k].target_pt, pair_table(res.preds[k])); }
                catch (...) { res.bps[k] = n; }
            }
            sum_bp += res.bps[k];
            sum_g += res.gs[k];
            if (res.gs[k] > max_g) max_g = res.gs[k];
        }
        std::string s0 = res.preds[0].empty() ? targets[0] : res.preds[0];
        res.c_pen = has_extra_con ? w_cons * extra_constraint_penalty(pz, seq, s0) : 0.0;
        res.gap = std::round(sum_g * 100.0) / 100.0;
        res.bp = sum_bp;
        res.obj = res.gap + w_max * max_g + res.c_pen + info.bal_pen;
        if (eval_cache.size() < CACHE_LIMIT) eval_cache[seq] = res;
        return true;
    };

    auto full_eval = [&](const std::string& seq) -> EvalRec {
        auto cit = eval_cache.find(seq);
        if (cit != eval_cache.end()) return cit->second;
        LBInfo info;
        if (!compute_lb(seq, 1e9, info)) {
            target_energies(seq, info.et, info.plain_e);
            info.lbs.assign(ns, 0.0);
        }
        EvalRec res;
        fold_with_bound(seq, info, 1e9, req_states, false, res);
        return res;
    };

    auto get_state_order = [&](const EvalRec& r) -> std::vector<int> {
        std::vector<int> ord = req_states;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) {
            if (std::fabs(r.gs[a] - r.gs[b]) > 1e-9) return r.gs[a] > r.gs[b];
            return state_prunes[a] > state_prunes[b];
        });
        return ord;
    };

    auto is_better = [&](const EvalRec& a, const EvalRec& b) -> bool {
        bool za = (a.gap == 0.0 && a.c_pen == 0.0);
        bool zb = (b.gap == 0.0 && b.c_pen == 0.0);
        if (za != zb) return za;
        if (za && zb) {
            if (a.bp != b.bp) return a.bp < b.bp;
            return a.obj < b.obj - 1e-6;
        }
        if (a.obj < b.obj - 1e-6) return true;
        if (std::fabs(a.obj - b.obj) <= 1e-6 && a.bp < b.bp) return true;
        return false;
    };

    auto bad_components = [&](const EvalRec& r) -> std::vector<int> {
        std::vector<char> bad_pos(n, 0);
        for (int k : req_states) {
            if (r.bps[k] <= 0) continue;
            std::vector<int> ppt;
            try { ppt = pair_table(r.preds[k]); } catch (...) { continue; }
            const auto& tpt = pz.states[k].target_pt;
            for (int i = 0; i < n; ++i) {
                if (ppt[i] != tpt[i]) {
                    bad_pos[i] = 1;
                    if (tpt[i] >= 0) bad_pos[tpt[i]] = 1;
                    if (ppt[i] >= 0) bad_pos[ppt[i]] = 1;
                }
            }
        }
        std::set<int> s;
        for (int i = 0; i < n; ++i) if (bad_pos[i] && pos_to_fc[i] >= 0) s.insert(pos_to_fc[i]);
        return std::vector<int>(s.begin(), s.end());
    };

    // --- Build local competitor tests (maximal stack deletions + 1-nt bulge helix extensions) ---
    // Keep 1-nt bulge-slip rivals in a separate vector used only by motif_lns_escape so helix_search stays unchanged.
    std::vector<LocalTest> tests;
    std::vector<LocalTest> slip_tests;
    if (n <= 400) {
        auto push_test = [&](std::vector<LocalTest>& dst, int k, const std::string& rival,
                             const std::vector<int>& reg, const std::vector<std::pair<int, int>>& added) {
            LocalTest lt;
            lt.k = k;
            lt.rival = rival;
            std::vector<int> pt = pair_table(rival);
            Vienna1Engine::pt0_to_pt1(pt, lt.pt1);
            lt.bonus = (pz.states[k].uses_loop_site() && pz.states[k].loop.valid && has_site(pt, pz.states[k].loop)) ? bonus_d[k] : 0.0;
            lt.region = reg;
            lt.added = added;
            dst.push_back(std::move(lt));
        };
        auto add_test = [&](int k, const std::string& rival, const std::vector<int>& reg,
                            const std::vector<std::pair<int, int>>& added) {
            push_test(tests, k, rival, reg, added);
        };
        auto add_slip_test = [&](int k, const std::string& rival, const std::vector<int>& reg,
                                 const std::vector<std::pair<int, int>>& added) {
            push_test(slip_tests, k, rival, reg, added);
        };
        for (int k : req_states) {
            const auto& ps_set = target_pair_set[k];
            const auto& groups = state_groups[k];
            for (const auto& pr : target_pairs[k]) {
                int i = pr.first, j = pr.second;
                if (ps_set.count({i - 1, j + 1})) continue;
                std::string ch = targets[k];
                std::unordered_set<int> changed;
                while (ps_set.count({i, j})) {
                    changed.insert(i); changed.insert(j);
                    ch[i] = '.'; ch[j] = '.';
                    ++i; --j;
                }
                std::set<int> reg;
                for (const auto& grp : groups) {
                    bool hit = false;
                    for (int u : grp) if (changed.count(u)) { hit = true; break; }
                    if (hit) for (int u : grp) reg.insert(u);
                }
                add_test(k, ch, std::vector<int>(reg.begin(), reg.end()), {});
            }
            for (const auto& grp : groups) {
                std::vector<int> free_v;
                std::unordered_set<int> free_set;
                for (int u : grp) if (targets[k][u] == '.') { free_v.push_back(u); free_set.insert(u); }
                std::sort(free_v.begin(), free_v.end());
                if (free_v.size() > 24) continue;  // cap combinatorial blowup on huge multiloops
                for (int i : free_v) {
                    for (int j : free_v) {
                        if (j - i < 4) continue;
                        bool adj_ok = ps_set.count({i - 1, j + 1}) || ps_set.count({i + 1, j - 1}) ||
                                      ps_set.count({i - 1, j + 2}) || ps_set.count({i + 1, j - 2}) ||
                                      ps_set.count({i - 2, j + 1}) || ps_set.count({i + 2, j - 1});
                        if (!adj_ok) continue;
                        std::string ch = targets[k];
                        std::vector<std::pair<int, int>> added;
                        int a = i, b = j;
                        while (free_set.count(a) && free_set.count(b) && b - a >= 4) {
                            added.push_back({a, b});
                            ch[a] = '('; ch[b] = ')';
                            std::set<int> reg(grp.begin(), grp.end());
                            add_test(k, ch, std::vector<int>(reg.begin(), reg.end()), added);
                            ++a; --b;
                        }
                    }
                }
            }
            // 1-nt bulge-slip rivals (isolated in slip_tests for motif_lns_escape only)
            for (const auto& pr : target_pairs[k]) {
                int i = pr.first, j = pr.second;
                const int cand_ij[4][2] = {{i - 1, j}, {i + 1, j}, {i, j - 1}, {i, j + 1}};
                for (int d = 0; d < 4; ++d) {
                    int ni = cand_ij[d][0], nj = cand_ij[d][1];
                    if (ni < 0 || nj >= n || nj - ni < 4) continue;
                    if ((ni != i && targets[k][ni] != '.') || (nj != j && targets[k][nj] != '.')) continue;
                    std::string ch = targets[k];
                    ch[i] = '.'; ch[j] = '.';
                    ch[ni] = '('; ch[nj] = ')';
                    std::vector<int> rpt;
                    try { rpt = pair_table(ch); } catch (...) { continue; }
                    if (rpt[ni] != nj) continue;
                    std::unordered_set<int> touched = {i, j, ni, nj};
                    std::set<int> reg;
                    for (const auto& grp : groups) {
                        bool hit = false;
                        for (int u : grp) if (touched.count(u)) { hit = true; break; }
                        if (hit) for (int u : grp) reg.insert(u);
                    }
                    add_slip_test(k, ch, std::vector<int>(reg.begin(), reg.end()), {{ni, nj}});
                }
            }
        }
    }

    auto local_loss = [&](const std::string& seq, const std::vector<double>& et, double cutoff = 1e18) -> double {
        double loss = 0.0;
        std::string key;
        for (auto& lt : tests) {
            key.resize(lt.region.size());
            for (size_t i = 0; i < lt.region.size(); ++i) key[i] = seq[lt.region[i]];
            auto it = lt.cache.find(key);
            double def = 0.0;
            if (it == lt.cache.end()) {
                bool bad = false;
                for (const auto& pr : lt.added) {
                    if (!is_canonical(seq[pr.first], seq[pr.second])) { bad = true; break; }
                }
                if (!bad) {
                    double er = plain_energy_cached_pt(seq, lt.rival, lt.pt1);
                    def = std::max(0.0, et[lt.k] - er + lt.bonus);
                }
                if (lt.cache.size() < 4096) lt.cache[key] = def;
            } else {
                def = it->second;
            }
            loss += def;
            if (loss > cutoff + 1e-6) break;
        }
        return loss;
    };

    auto motif_local_loss = [&](const std::string& seq, const std::vector<double>& et, double cutoff = 1e18) -> double {
        double loss = local_loss(seq, et, cutoff);
        if (loss > cutoff + 1e-6) return loss;
        std::string key;
        for (auto& lt : slip_tests) {
            key.resize(lt.region.size());
            for (size_t i = 0; i < lt.region.size(); ++i) key[i] = seq[lt.region[i]];
            auto it = lt.cache.find(key);
            double def = 0.0;
            if (it == lt.cache.end()) {
                bool bad = false;
                for (const auto& pr : lt.added) {
                    if (!is_canonical(seq[pr.first], seq[pr.second])) { bad = true; break; }
                }
                if (!bad) {
                    double er = plain_energy_cached_pt(seq, lt.rival, lt.pt1);
                    def = std::max(0.0, et[lt.k] - er + lt.bonus);
                }
                if (lt.cache.size() < 4096) lt.cache[key] = def;
            } else {
                def = it->second;
            }
            loss += def;
            if (loss > cutoff + 1e-6) break;
        }
        return loss;
    };

    // Singles & cross offset tables for helix_search()
    std::vector<int> singles;
    for (int i = 0; i < n_fc; ++i) if (free_comps[i].nodes.size() == 1) singles.push_back(free_comps[i].nodes[0]);
    std::vector<double> offset(ns, 0.0);
    for (int k = 0; k < ns; ++k) offset[k] = target_has_site[k] ? bonus_d[k] : 0.0;
    std::vector<std::vector<std::pair<int, double>>> cross(ns);
    for (int k : req_states) {
        for (int j : req_states) {
            if (j == k) continue;
            double d = offset[j] - (cross_has_site[k][j] ? bonus_d[k] : 0.0);
            cross[k].push_back({j, d});
        }
    }

    // Per-component context cache for ultra-fast target energy deltas
    std::vector<std::vector<ContextRec>> contexts(n_fc);
    for (int k : req_states) {
        for (int ci = 0; ci < n_fc; ++ci) {
            std::unordered_set<int> nodes(free_comps[ci].nodes.begin(), free_comps[ci].nodes.end());
            std::set<int> reg;
            for (const auto& grp : state_groups[k]) {
                bool hit = false;
                for (int u : grp) if (nodes.count(u)) { hit = true; break; }
                if (hit) for (int u : grp) if (!nodes.count(u)) reg.insert(u);
            }
            ContextRec cr;
            cr.k = k;
            cr.ctx_pos.assign(reg.begin(), reg.end());
            contexts[ci].push_back(std::move(cr));
        }
    }

    auto alternatives = [&](const std::string& seq, const std::vector<double>& cur_et, int ci)
        -> std::vector<std::pair<std::string, std::vector<double>>> {
        const auto& c = free_comps[ci];
        std::string cur_t(c.nodes.size(), 'A');
        for (size_t i = 0; i < c.nodes.size(); ++i) cur_t[i] = seq[c.nodes[i]];
        std::vector<std::pair<std::unordered_map<std::string, double>*, double>> refs;
        for (auto& cr : contexts[ci]) {
            std::string key(cr.ctx_pos.size(), 'A');
            for (size_t i = 0; i < cr.ctx_pos.size(); ++i) key[i] = seq[cr.ctx_pos[i]];
            auto& tbl = cr.cache[key];
            if (tbl.find(cur_t) == tbl.end()) { tbl.clear(); tbl[cur_t] = 0.0; }
            refs.push_back({&tbl, cur_et[cr.k] - tbl[cur_t]});
        }
        std::vector<std::string> cands = (!c.shortlist.empty()) ? c.shortlist : c.neighbors(cur_t, rng);
        std::vector<std::pair<std::string, std::vector<double>>> out_alts;
        std::string buf = seq;
        for (const auto& sol : cands) {
            if (sol == cur_t) continue;
            for (size_t i = 0; i < c.nodes.size(); ++i) buf[c.nodes[i]] = sol[i];
            std::vector<double> trial(ns, 0.0);
            for (size_t ri = 0; ri < contexts[ci].size(); ++ri) {
                int k = contexts[ci][ri].k;
                auto& tbl = *refs[ri].first;
                double ref = refs[ri].second;
                auto it = tbl.find(sol);
                double rel = 0.0;
                if (it == tbl.end()) {
                    rel = plain_energy_cached_pt(buf, targets[k], target_pt1[k]) - offset[k] - ref;
                    if (tbl.size() < 256) tbl[sol] = rel;
                } else {
                    rel = it->second;
                }
                trial[k] = std::round((ref + rel) * 100.0) / 100.0;
            }
            out_alts.push_back({buf, std::move(trial)});
        }
        return out_alts;
    };

    auto warm_start = [&](double alpha, int steps) -> std::string {
        std::string cur_s = base_template;
        for (const auto& c : free_comps) {
            std::string sol = c.sample(rng);
            for (size_t i = 0; i < c.nodes.size(); ++i) cur_s[c.nodes[i]] = sol[i];
        }
        auto wobj = [&](const std::string& s) -> double {
            std::vector<double> et, pl;
            target_energies(s, et, pl);
            double sum = 0.0;
            for (int k : req_states) sum += et[k];
            double val = alpha * (sum / req_states.size());
            if (req_states.size() > 1) {
                for (int k : req_states) {
                    for (int m : req_states) {
                        if (m == k) continue;
                        double em_in_k = pl[m] - (cross_has_site[k][m] ? bonus_d[k] : 0.0);
                        double diff = et[k] - em_in_k + warm_margin;
                        if (diff > 0.0) val += 8.0 * diff;
                    }
                }
            }
            if (has_extra_con) val += 5.0 * extra_constraint_penalty(pz, s, targets[0]);
            return val;
        };
        double cur_v = wobj(cur_s);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        for (int step = 0; step < steps; ++step) {
            if (step % 200 == 0 && (now_sec() >= deadline - 0.5 || stop_flag.load())) break;
            double T = 1.5 * std::pow(0.04, static_cast<double>(step) / std::max(1, steps));
            int ci = std::uniform_int_distribution<int>(0, n_fc - 1)(rng);
            const auto& c = free_comps[ci];
            std::string sol = c.sample(rng);
            std::string cand = cur_s;
            for (size_t i = 0; i < c.nodes.size(); ++i) cand[c.nodes[i]] = sol[i];
            double cv = wobj(cand);
            if (cv <= cur_v || uni(rng) < std::exp((cur_v - cv) / T)) { cur_s = std::move(cand); cur_v = cv; }
        }
        return cur_s;
    };

    // Elite archive
    std::vector<EliteRec> elites;
    auto add_elite = [&](const std::string& seq, const EvalRec& r) {
        int min_d = std::max(4, n / 12);
        for (size_t i = 0; i < elites.size(); ++i) {
            int diff = 0;
            for (int p = 0; p < n; ++p) if (seq[p] != elites[i].seq[p]) ++diff;
            if (diff < min_d) {
                if (is_better(r, elites[i].er)) {
                    elites[i] = {r.obj, r.bp, seq, r};
                    std::sort(elites.begin(), elites.end(), [](const EliteRec& a, const EliteRec& b) {
                        if (std::fabs(a.obj - b.obj) > 1e-6) return a.obj < b.obj;
                        return a.bp < b.bp;
                    });
                }
                return;
            }
        }
        elites.push_back({r.obj, r.bp, seq, r});
        std::sort(elites.begin(), elites.end(), [](const EliteRec& a, const EliteRec& b) {
            if (std::fabs(a.obj - b.obj) > 1e-6) return a.obj < b.obj;
            return a.bp < b.bp;
        });
        if (elites.size() > 5) elites.pop_back();
    };

    // --- Phase 1: helix_search() ---
    auto helix_search = [&](int trial_idx, double trial_dl, int max_evals = -1) -> std::pair<std::string, EvalRec> {
        double eff_dl = std::min(deadline - 0.8, trial_dl);
        int eval_lim = (max_evals > 0) ? (out.evals + max_evals) : std::numeric_limits<int>::max();
        emit_wasm_progress(out.evals, has_gbest ? gbest_bp : n, has_gbest ? gbest_gap : 999.0,
                           t_start, "sw_omni_helix", has_gbest ? gbest_seq : base_template, true);
        auto start_bound = [&](const std::string& s, const std::vector<double>& et, bool refine) -> double {
            double sum = 0.0;
            for (int k : req_states) sum += et[k];
            double cost = sum / req_states.size();
            if (refine) {
                for (int u : singles) if (s[u] != 'A') cost += 1.0;
                for (int k : req_states) {
                    for (const auto& jd : cross[k]) {
                        double diff = et[k] - et[jd.first] - jd.second;
                        if (diff > 0.0) cost += 1.5 * diff;
                    }
                }
            }
            return cost;
        };

        std::string seq = base_template;
        bool use_init = (trial_idx == 0 && !init_seqs.empty() && static_cast<int>(init_seqs[0].size()) == n);
        if (use_init) {
            seq = init_seqs[0];
        }
        std::vector<int> order(n_fc);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return free_comps[a].nodes.size() > free_comps[b].nodes.size();
        });
        if (!use_init) {
            std::uniform_real_distribution<double> u01(0.0, 1.0);
            for (int ci : order) {
                const auto& c = free_comps[ci];
                if (c.nodes.size() == 1) {
                    if (trial_idx == 0 || (trial_idx % 2 == 0) || u01(rng) < 0.7) seq[c.nodes[0]] = 'A';
                    else { static const char* B4 = "ACGU"; seq[c.nodes[0]] = B4[rng() % 4]; }
                } else if (trial_idx == 0) {
                    std::string best_sol;
                    int best_gc = -1;
                    if (c.sols_complete && !c.sols.empty()) {
                        for (const auto& sol : c.sols) {
                            int gc = 0; for (char ch : sol) if (ch == 'G' || ch == 'C') ++gc;
                            if (gc > best_gc) { best_gc = gc; best_sol = sol; }
                        }
                    } else {
                        for (int t = 0; t < 8; ++t) {
                            std::string sol = c.sample(rng);
                            int gc = 0; for (char ch : sol) if (ch == 'G' || ch == 'C') ++gc;
                            if (gc > best_gc) { best_gc = gc; best_sol = sol; }
                        }
                    }
                    for (size_t i = 0; i < c.nodes.size(); ++i) seq[c.nodes[i]] = best_sol[i];
                } else {
                    std::string best_sol;
                    if (c.sols_complete && !c.sols.empty()) {
                        if (u01(rng) < 0.35) {
                            best_sol = c.sols[rng() % c.sols.size()];
                        } else {
                            int best_gc = -1;
                            std::vector<size_t> ties;
                            for (size_t si = 0; si < c.sols.size(); ++si) {
                                int gc = 0; for (char ch : c.sols[si]) if (ch == 'G' || ch == 'C') ++gc;
                                if (gc > best_gc) { best_gc = gc; ties = {si}; }
                                else if (gc == best_gc) ties.push_back(si);
                            }
                            best_sol = c.sols[ties[rng() % ties.size()]];
                        }
                    } else {
                        if (trial_idx & 1) {
                            best_sol = c.sample(rng);
                        } else {
                            int best_gc = -1;
                            for (int t = 0; t < 3; ++t) {
                                std::string sol = c.sample(rng);
                                int gc = 0; for (char ch : sol) if (ch == 'G' || ch == 'C') ++gc;
                                if (gc > best_gc) { best_gc = gc; best_sol = sol; }
                            }
                        }
                    }
                    for (size_t i = 0; i < c.nodes.size(); ++i) seq[c.nodes[i]] = best_sol[i];
                }
            }
        }
        std::vector<double> cur_et, cur_pl;
        target_energies(seq, cur_et, cur_pl);
        for (int pass = 0; pass < 3; ++pass) {
            bool refine = (pass > 0);
            double value = start_bound(seq, cur_et, refine);
            if (refine) value += 6.0 * local_loss(seq, cur_et);
            for (int ci : order) {
                if (now_sec() >= eff_dl || stop_flag.load()) break;
                if (free_comps[ci].nodes.size() == 1 && !refine) continue;
                auto alts = alternatives(seq, cur_et, ci);
                struct Move { double cost; int rank; std::string s; std::vector<double> et; };
                std::vector<Move> moves;
                moves.reserve(alts.size());
                for (size_t ri = 0; ri < alts.size(); ++ri) {
                    moves.push_back({start_bound(alts[ri].first, alts[ri].second, refine), static_cast<int>(ri), alts[ri].first, alts[ri].second});
                }
                std::sort(moves.begin(), moves.end(), [](const Move& a, const Move& b) {
                    if (std::fabs(a.cost - b.cost) > 1e-9) return a.cost < b.cost;
                    return a.rank < b.rank;
                });
                int best_rank = -1;
                for (const auto& mv : moves) {
                    if (now_sec() >= eff_dl || stop_flag.load()) break;
                    if (mv.cost > value + 1e-6) break;
                    double cval = mv.cost;
                    if (refine) cval += 6.0 * local_loss(mv.s, mv.et, (value - mv.cost) / 6.0);
                    if (cval < value - 1e-6 || (std::fabs(cval - value) <= 1e-6 && mv.rank < best_rank)) {
                        best_rank = mv.rank; value = cval; seq = mv.s; cur_et = mv.et;
                    }
                }
            }
        }

        std::vector<RivalRec> rivals;
        auto corrections = [&](const std::string& st) -> std::vector<double> {
            std::vector<double> bon(ns, 0.0);
            std::vector<int> pt;
            try { pt = pair_table(st); } catch (...) { return bon; }
            for (int k : req_states) {
                if (pz.states[k].uses_loop_site() && pz.states[k].loop.valid && has_site(pt, pz.states[k].loop)) bon[k] = bonus_d[k];
            }
            return bon;
        };

        std::vector<int> fold_order = req_states;
        std::sort(fold_order.begin(), fold_order.end(), [&](int a, int b) {
            return (pz.states[a].type == "single") < (pz.states[b].type == "single");
        });

        bool has_closest = false;
        int closest_bp = 999999;
        double closest_gap = 1e9;
        std::string closest_seq;

        auto probe = [&](const std::string& cand) -> EvalRec {
            LBInfo info;
            target_energies(cand, info.et, info.plain_e);
            info.lbs.assign(ns, 0.0);
            EvalRec r;
            fold_with_bound(cand, info, 1e18, fold_order, true, r);
            if (!has_closest || r.bp < closest_bp || (r.bp == closest_bp && r.gap < closest_gap)) {
                has_closest = true; closest_bp = r.bp; closest_gap = r.gap; closest_seq = cand;
            }
            if (r.gap == 0.0 || r.bp == 0) register_if_best(cand, r, "sw_omni_helix");
            else heartbeat("sw_omni_helix", closest_bp, closest_gap, closest_seq);
            for (int k : req_states) {
                const std::string& st = r.preds[k];
                bool is_tgt = false;
                for (int m : req_states) if (st == targets[m]) { is_tgt = true; break; }
                if (is_tgt || st.empty()) continue;
                rivals.erase(std::remove_if(rivals.begin(), rivals.end(), [&](const RivalRec& rv) { return rv.st == st; }), rivals.end());
                RivalRec rv;
                rv.st = st;
                try {
                    auto pt = pair_table(st);
                    for (int i = 0; i < n; ++i) if (pt[i] > i) rv.ps.push_back({i, pt[i]});
                    Vienna1Engine::pt0_to_pt1(pt, rv.pt1);
                } catch (...) {}
                rv.bonuses = corrections(st);
                rivals.insert(rivals.begin(), std::move(rv));
                if (rivals.size() > 8) rivals.pop_back();
            }
            return r;
        };

        auto update_gaps = [&](const std::string& cand, const std::vector<double>& et,
                               std::vector<double>& gaps, RivalRec& rv) {
            bool broken = false;
            for (const auto& pr : rv.ps) if (!is_canonical(cand[pr.first], cand[pr.second])) { broken = true; break; }
            double en = 0.0;
            std::vector<double> bon;
            if (broken) {
                std::string sv(n, '.');
                std::vector<int> pt(n, -1);
                for (const auto& pr : rv.ps) {
                    if (is_canonical(cand[pr.first], cand[pr.second])) {
                        sv[pr.first] = '('; sv[pr.second] = ')';
                        pt[pr.first] = pr.second; pt[pr.second] = pr.first;
                    }
                }
                if (has_v_pt) { std::vector<short> pt1; Vienna1Engine::pt0_to_pt1(pt, pt1); en = fast_energy_pt(cand, pt1); }
                else en = plain_energy(cand, sv);
                bon.assign(ns, 0.0);
                for (int k : req_states) if (pz.states[k].uses_loop_site() && pz.states[k].loop.valid && has_site(pt, pz.states[k].loop)) bon[k] = bonus_d[k];
            } else {
                en = (!rv.pt1.empty()) ? plain_energy_cached_pt(cand, rv.st, rv.pt1) : plain_energy(cand, rv.st);
                bon = rv.bonuses;
            }
            for (int k : req_states) {
                double gval = et[k] - (en - bon[k]);
                if (gval > gaps[k]) gaps[k] = gval;
            }
        };

        auto prior = [&](const std::string& cand, const std::vector<double>& et, double weight) -> double {
            double sum = 0.0;
            for (int k : req_states) sum += et[k];
            int n_nona = 0;
            for (int u : singles) if (cand[u] != 'A') ++n_nona;
            double stab = 0.1 * (sum / req_states.size()) + 0.28 * n_nona;
            return weight * stab + (has_extra_con ? w_cons * extra_constraint_penalty(pz, cand, targets[0]) : 0.0);
        };
        auto obj_fn = [&](double base, const std::vector<double>& gs) -> double {
            double s = 0.0, mx = 0.0;
            for (int k : req_states) { s += gs[k]; if (gs[k] > mx) mx = gs[k]; }
            return base + s + 0.25 * mx;
        };

        EvalRec res = probe(seq);
        if (stop_flag.load()) return {seq, res};
        std::string best_s = seq;
        EvalRec best_r = res;
        std::unordered_set<std::string> visited;
        std::vector<int> blocked_until(n_fc, 0);

        int max_steps = (trial_idx == 0) ? 60 : 45;
        for (int step = 0; step < max_steps && out.evals < eval_lim && !stop_flag.load() && now_sec() < eff_dl; ++step) {
            visited.insert(seq);
            bool finish = (res.gap < 1.0);
            double weight = finish ? 0.01 : 1.0;
            std::vector<double> cet, cpl;
            target_energies(seq, cet, cpl);
            double score = obj_fn(prior(seq, cet, weight) + 3.0 * local_loss(seq, cet), res.gs);

            struct HItem {
                double bound;
                int rank;
                std::string cand;
                int ci;
                std::vector<double> et;
                double base;
                std::vector<double> gaps;
                std::unordered_set<std::string> seen;
                bool did_local = false;
                bool operator>(const HItem& o) const {
                    if (std::fabs(bound - o.bound) > 1e-9) return bound > o.bound;
                    return rank > o.rank;
                }
            };
            std::priority_queue<HItem, std::vector<HItem>, std::greater<HItem>> pq;
            int rank_ctr = 0;
            for (int ci = 0; ci < n_fc; ++ci) {
                if (now_sec() >= eff_dl || stop_flag.load()) break;
                if (blocked_until[ci] > step) continue;
                if (free_comps[ci].nodes.size() == 1 && !finish) continue;
                for (auto& alt : alternatives(seq, cet, ci)) {
                    if (visited.count(alt.first)) continue;
                    double base = prior(alt.first, alt.second, weight);
                    std::vector<double> gaps(ns, 0.0);
                    for (int k : req_states) {
                        for (const auto& jd : cross[k]) {
                            double gval = alt.second[k] - alt.second[jd.first] - jd.second;
                            if (gval > gaps[k]) gaps[k] = gval;
                        }
                    }
                    HItem it;
                    it.bound = obj_fn(base, gaps);
                    it.rank = rank_ctr++;
                    it.cand = std::move(alt.first);
                    it.ci = ci;
                    it.et = std::move(alt.second);
                    it.base = base;
                    it.gaps = std::move(gaps);
                    pq.push(std::move(it));
                }
            }

            bool has_chosen = false;
            double chosen_val = 1e18;
            std::string chosen_s;
            int chosen_ci = -1;
            EvalRec chosen_r;
            int probes = 0;
            while (!pq.empty() && probes < 10 && out.evals < eval_lim && now_sec() < eff_dl && !stop_flag.load()) {
                HItem it = pq.top(); pq.pop();
                if (has_chosen && it.bound >= chosen_val - 1e-5) break;
                double next_b = pq.empty() ? 1e18 : pq.top().bound;
                bool pushed_back = false;
                for (auto& rv : rivals) {
                    if (it.seen.count(rv.st)) continue;
                    it.seen.insert(rv.st);
                    update_gaps(it.cand, it.et, it.gaps, rv);
                    it.bound = obj_fn(it.base, it.gaps);
                    if (it.bound > next_b + 0.01) {
                        pq.push(std::move(it));
                        pushed_back = true;
                        break;
                    }
                }
                if (pushed_back) continue;
                if (!it.did_local) {
                    it.did_local = true;
                    it.base += 3.0 * local_loss(it.cand, it.et);
                    it.bound = obj_fn(it.base, it.gaps);
                    if (it.bound > next_b + 1e-6) { pq.push(std::move(it)); continue; }
                }
                EvalRec r = probe(it.cand);
                if (stop_flag.load()) return {it.cand, r};
                ++probes;
                double val = obj_fn(it.base, r.gs);
                if (!has_chosen || val < chosen_val) {
                    has_chosen = true; chosen_val = val; chosen_s = it.cand; chosen_ci = it.ci; chosen_r = r;
                }
                if (chosen_val < score - 0.5) break;
            }
            if (!has_chosen) break;
            seq = std::move(chosen_s);
            res = std::move(chosen_r);
            blocked_until[chosen_ci] = step + 3;
            if (is_better(res, best_r)) { best_s = seq; best_r = res; }
        }

        eval_cache.clear();
        EvalRec br = full_eval(best_s);
        if (register_if_best(best_s, br, "sw_omni_helix")) return {best_s, br};
        add_elite(best_s, br);
        if (has_closest && closest_seq != best_s) {
            EvalRec nr = full_eval(closest_seq);
            if (register_if_best(closest_seq, nr, "sw_omni_helix")) return {closest_seq, nr};
            add_elite(closest_seq, nr);
            if (nr.bp <= 24 && nr.bp + 3 <= br.bp) return {closest_seq, nr};
        }
        return {best_s, br};
    };

    // --- Phase 2: Exact branch-and-bound coordinate descent local_search() ---
    auto local_search = [&](std::string cur_s, EvalRec cur_r,
                            const std::unordered_set<int>* pinned = nullptr,
                            double ls_dl = -1.0,
                            int max_evals = -1)
        -> std::pair<std::string, EvalRec> {
        double eff_dl = (ls_dl > 0.0) ? std::min(deadline - 0.4, ls_dl) : (deadline - 0.4);
        int eval_lim = (max_evals > 0) ? (out.evals + max_evals) : std::numeric_limits<int>::max();
        int sweep = 0;
        while (out.evals < eval_lim && now_sec() < eff_dl && !stop_flag.load()) {
            std::vector<int> bad_fcs = bad_components(cur_r);
            std::unordered_set<int> bad_set(bad_fcs.begin(), bad_fcs.end());
            std::vector<int> cold;
            for (int i = 0; i < n_fc; ++i) if (!bad_set.count(i)) cold.push_back(i);
            std::shuffle(bad_fcs.begin(), bad_fcs.end(), rng);
            std::shuffle(cold.begin(), cold.end(), rng);
            std::vector<int> order = bad_fcs;
            order.insert(order.end(), cold.begin(), cold.end());

            const auto* active_pin = (pinned && sweep == 0) ? pinned : nullptr;
            bool improved = false;
            for (int ci : order) {
                if (active_pin && active_pin->count(ci)) continue;
                if (out.evals >= eval_lim || now_sec() >= eff_dl || stop_flag.load()) break;
                const auto& c = free_comps[ci];
                std::string cur_t(c.nodes.size(), 'A');
                for (size_t i = 0; i < c.nodes.size(); ++i) cur_t[i] = cur_s[c.nodes[i]];
                auto cands = c.neighbors(cur_t, rng);
                if (cands.empty()) continue;

                double cur_thresh = cur_r.obj;
                struct Surv { double lb; std::string s; bool cached; LBInfo info; };
                std::vector<Surv> survs;
                std::string buf = cur_s;
                for (const auto& sol : cands) {
                    if (out.evals >= eval_lim || now_sec() >= eff_dl || stop_flag.load()) break;
                    for (size_t i = 0; i < c.nodes.size(); ++i) buf[c.nodes[i]] = sol[i];
                    auto cit = eval_cache.find(buf);
                    if (cit != eval_cache.end()) {
                        if (cit->second.obj <= cur_thresh + LB_TOL) survs.push_back({cit->second.obj, buf, true, {}});
                        continue;
                    }
                    LBInfo info;
                    if (compute_lb(buf, cur_thresh, info)) survs.push_back({info.lb_obj, buf, false, std::move(info)});
                }
                if (survs.empty()) continue;
                std::sort(survs.begin(), survs.end(), [](const Surv& a, const Surv& b) { return a.lb < b.lb; });
                auto st_ord = get_state_order(cur_r);
                bool has_bl = false;
                std::string bl_s;
                EvalRec bl_r;
                for (const auto& sv : survs) {
                    if (sv.lb > cur_thresh + LB_TOL || out.evals >= eval_lim || now_sec() >= eff_dl || stop_flag.load()) break;
                    EvalRec r;
                    if (sv.cached) r = eval_cache[sv.s];
                    else if (!fold_with_bound(sv.s, sv.info, cur_thresh, st_ord, false, r)) continue;
                    if (r.bp == 0 && r.c_pen == 0.0) {
                        if (register_if_best(sv.s, r, "sw_omni_ls")) return {sv.s, r};
                    }
                    if (is_better(r, cur_r)) {
                        if (!has_bl || is_better(r, bl_r)) { has_bl = true; bl_s = sv.s; bl_r = r; cur_thresh = r.obj; }
                    }
                }
                if (has_bl) {
                    cur_s = std::move(bl_s); cur_r = std::move(bl_r); improved = true;
                    if (register_if_best(cur_s, cur_r, "sw_omni_ls")) return {cur_s, cur_r};
                } else {
                    heartbeat("sw_omni_ls", cur_r.bp, cur_r.gap, cur_s);
                }
            }
            ++sweep;
            if (!improved && !active_pin) break;
        }
        return {cur_s, cur_r};
    };

    // --- Phase 3: misfold_pin_escape() ---
    auto misfold_pin_escape = [&](std::string& cur_s, EvalRec& cur_r, int max_probes = 6, int max_evals = 3500) -> bool {
        double eff_dl = deadline - 0.6;
        int eval_lim = (max_evals > 0) ? (out.evals + max_evals) : std::numeric_limits<int>::max();
        std::vector<int> act;
        for (int k : req_states) if (cur_r.bps[k] > 0) act.push_back(k);
        if (act.empty()) return false;
        std::vector<Decoy> cur_d(ns);
        for (int k : act) cur_d[k] = make_decoy(cur_r.preds[k], k);
        std::vector<double> et_c, pl_c;
        target_energies(cur_s, et_c, pl_c);
        double base_m = 0.0;
        for (int k : act) base_m += et_c[k] - decoy_state_energy(cur_s, cur_d[k], k);

        auto bad_fcs = bad_components(cur_r);
        std::set<int> cand_fcs(bad_fcs.begin(), bad_fcs.end());
        for (int ci : bad_fcs) for (int nb : fc_neighbors[ci]) cand_fcs.insert(nb);

        struct PScore { double delta; int ci; std::string s; };
        std::vector<PScore> scored;
        std::string buf = cur_s;
        for (int ci : cand_fcs) {
            if (now_sec() >= eff_dl || stop_flag.load()) break;
            const auto& c = free_comps[ci];
            std::string cur_t(c.nodes.size(), 'A');
            for (size_t i = 0; i < c.nodes.size(); ++i) cur_t[i] = cur_s[c.nodes[i]];
            for (const auto& sol : c.neighbors(cur_t, rng)) {
                for (size_t i = 0; i < c.nodes.size(); ++i) buf[c.nodes[i]] = sol[i];
                std::vector<double> et_n, pl_n;
                target_energies(buf, et_n, pl_n);
                double m_new = 0.0;
                for (int k : act) m_new += et_n[k] - decoy_state_energy(buf, cur_d[k], k);
                double delta = m_new - base_m;
                if (delta < -0.05) scored.push_back({delta, ci, buf});
            }
            for (size_t i = 0; i < c.nodes.size(); ++i) buf[c.nodes[i]] = cur_t[i];
        }
        if (scored.empty()) return false;
        std::sort(scored.begin(), scored.end(), [](const PScore& a, const PScore& b) { return a.delta < b.delta; });
        std::unordered_map<int, int> hits;
        int probed = 0;
        for (const auto& ps : scored) {
            if (probed >= max_probes || out.evals >= eval_lim || now_sec() >= eff_dl || stop_flag.load()) break;
            if (hits[ps.ci] >= 2) continue;
            hits[ps.ci]++;
            ++probed;
            EvalRec cr = full_eval(ps.s);
            if (register_if_best(ps.s, cr, "sw_omni_pin")) { cur_s = ps.s; cur_r = cr; return true; }
            heartbeat("sw_omni_pin", cur_r.bp, cur_r.gap, cur_s);
            std::unordered_set<int> pin = {ps.ci};
            int probe_ev = std::min(1600, std::max(500, eval_lim - out.evals));
            auto p2 = local_search(ps.s, cr, &pin, eff_dl, probe_ev);
            if (stop_flag.load()) { cur_s = p2.first; cur_r = p2.second; return true; }
            add_elite(p2.first, p2.second);
            if (is_better(p2.second, cur_r)) {
                cur_s = p2.first; cur_r = p2.second;
                register_if_best(cur_s, cur_r, "sw_omni_pin");
                return true;
            }
        }
        return false;
    };

    // --- Phase 4: pair_polish() ---
    auto pair_polish = [&](std::string& cur_s, EvalRec& cur_r, int max_pairs = 20, int max_evals = 1500) -> bool {
        double eff_dl = deadline - 0.6;
        int eval_lim = (max_evals > 0) ? (out.evals + max_evals) : std::numeric_limits<int>::max();
        auto bad_fcs = bad_components(cur_r);
        if (bad_fcs.empty()) return false;
        std::set<std::pair<int, int>> pset;
        for (int i : bad_fcs) {
            for (int j : bad_fcs) if (i < j) pset.insert({i, j});
            for (int j : fc_neighbors[i]) pset.insert({std::min(i, j), std::max(i, j)});
        }
        std::vector<std::pair<int, int>> plist(pset.begin(), pset.end());
        std::shuffle(plist.begin(), plist.end(), rng);
        std::sort(plist.begin(), plist.end(), [&](const auto& a, const auto& b) {
            size_t sa = free_comps[a.first].sols_complete ? free_comps[a.first].sols.size() : 20;
            size_t sb = free_comps[a.second].sols_complete ? free_comps[a.second].sols.size() : 20;
            size_t ta = free_comps[b.first].sols_complete ? free_comps[b.first].sols.size() : 20;
            size_t tb = free_comps[b.second].sols_complete ? free_comps[b.second].sols.size() : 20;
            return sa * sb < ta * tb;
        });
        auto st_ord = get_state_order(cur_r);
        int lim = std::min(static_cast<int>(plist.size()), max_pairs);
        for (int pi = 0; pi < lim && out.evals < eval_lim && now_sec() < eff_dl && !stop_flag.load(); ++pi) {
            int a = plist[pi].first, b = plist[pi].second;
            const auto& ca = free_comps[a];
            const auto& cb = free_comps[b];
            std::string ta(ca.nodes.size(), 'A'), tb(cb.nodes.size(), 'A');
            for (size_t i = 0; i < ca.nodes.size(); ++i) ta[i] = cur_s[ca.nodes[i]];
            for (size_t i = 0; i < cb.nodes.size(); ++i) tb[i] = cur_s[cb.nodes[i]];
            auto sal = ca.neighbors(ta, rng), sbl = cb.neighbors(tb, rng);
            if (sal.size() * sbl.size() > 200) {
                std::shuffle(sal.begin(), sal.end(), rng);
                std::shuffle(sbl.begin(), sbl.end(), rng);
                if (sal.size() > 14) sal.resize(14);
                if (sbl.size() > 14) sbl.resize(14);
            }
            double cur_thresh = cur_r.obj;
            struct Surv { double lb; std::string s; bool cached; LBInfo info; };
            std::vector<Surv> survs;
            std::string buf = cur_s;
            for (const auto& sa : sal) {
                if (now_sec() >= eff_dl || stop_flag.load()) break;
                for (size_t i = 0; i < ca.nodes.size(); ++i) buf[ca.nodes[i]] = sa[i];
                for (const auto& sb : sbl) {
                    for (size_t i = 0; i < cb.nodes.size(); ++i) buf[cb.nodes[i]] = sb[i];
                    auto cit = eval_cache.find(buf);
                    if (cit != eval_cache.end()) {
                        if (cit->second.obj <= cur_thresh + LB_TOL) survs.push_back({cit->second.obj, buf, true, {}});
                        continue;
                    }
                    LBInfo info;
                    if (compute_lb(buf, cur_thresh, info)) survs.push_back({info.lb_obj, buf, false, std::move(info)});
                }
            }
            if (survs.empty()) continue;
            std::sort(survs.begin(), survs.end(), [](const Surv& x, const Surv& y) { return x.lb < y.lb; });
            size_t take = std::min<size_t>(25, survs.size());
            for (size_t si = 0; si < take && out.evals < eval_lim && now_sec() < eff_dl && !stop_flag.load(); ++si) {
                const auto& sv = survs[si];
                if (sv.lb > cur_thresh + LB_TOL) break;
                EvalRec r;
                if (sv.cached) r = eval_cache[sv.s];
                else if (!fold_with_bound(sv.s, sv.info, cur_thresh, st_ord, false, r)) continue;
                if (r.bp == 0 && r.c_pen == 0.0) {
                    if (register_if_best(sv.s, r, "sw_omni_pair")) { cur_s = sv.s; cur_r = r; return true; }
                }
                if (is_better(r, cur_r)) {
                    cur_s = sv.s; cur_r = r;
                    register_if_best(cur_s, cur_r, "sw_omni_pair");
                    return true;
                }
                heartbeat("sw_omni_pair", cur_r.bp, cur_r.gap, cur_s);
            }
        }
        return false;
    };

    // --- Phase 5: motif_lns_escape() (3-hop loop neighborhood zero-fold motif redesign + pinned rebalance) ---
    auto motif_lns_escape = [&](std::string& cur_s, EvalRec& cur_r, int max_evals = 3500) -> bool {
        double eff_dl = deadline - 0.8;
        int eval_lim = (max_evals > 0) ? (out.evals + max_evals) : std::numeric_limits<int>::max();
        if (cur_r.bp <= 0 || cur_r.bp > 12 || tests.empty()) return false;
        auto bad_fcs = bad_components(cur_r);
        if (bad_fcs.empty()) return false;
        std::unordered_set<int> bad_set(bad_fcs.begin(), bad_fcs.end());
        std::unordered_set<int> hop1, hop2, hop3;
        for (int ci : bad_fcs) for (int nb : fc_neighbors[ci]) if (!bad_set.count(nb)) hop1.insert(nb);
        for (int nb : hop1) for (int n2 : fc_neighbors[nb]) if (!bad_set.count(n2) && !hop1.count(n2)) hop2.insert(n2);
        for (int n2 : hop2) for (int n3 : fc_neighbors[n2]) if (!bad_set.count(n3) && !hop1.count(n3) && !hop2.count(n3)) hop3.insert(n3);
        std::vector<int> reg_fcs;
        for (int ci : bad_fcs) reg_fcs.push_back(ci);
        for (int ci : hop1) reg_fcs.push_back(ci);
        for (int ci : hop2) reg_fcs.push_back(ci);
        for (int ci : hop3) reg_fcs.push_back(ci);
        auto hop_tier = [&](int a) -> int {
            if (bad_set.count(a)) return 0;
            if (hop1.count(a)) return 1;
            if (hop2.count(a)) return 2;
            return 3;
        };
        std::sort(reg_fcs.begin(), reg_fcs.end(), [&](int a, int b) {
            int ta = hop_tier(a), tb = hop_tier(b);
            if (ta != tb) return ta < tb;
            bool sa = (free_comps[a].nodes.size() <= 4), sb = (free_comps[b].nodes.size() <= 4);
            if (sa != sb) return sa > sb;
            return free_comps[a].nodes.size() < free_comps[b].nodes.size();
        });
        if (reg_fcs.size() > 18) reg_fcs.resize(18);

        std::vector<double> cur_et0, cur_pl0;
        target_energies(cur_s, cur_et0, cur_pl0);
        double cur_ll = motif_local_loss(cur_s, cur_et0);

        auto z_bound = [&](const std::string& s, const std::vector<double>& et) -> double {
            double sum = 0.0;
            for (int k : req_states) sum += et[k];
            double cost = sum / req_states.size();
            for (int u : singles) if (s[u] != 'A') cost += 1.0;
            for (int k : req_states) {
                for (const auto& jd : cross[k]) {
                    double diff = et[k] - et[jd.first] - jd.second;
                    if (diff > 0.0) cost += 1.5 * diff;
                }
            }
            return cost;
        };
        auto refine_region = [&](std::string& s) {
            std::vector<double> cur_et, cur_pl;
            target_energies(s, cur_et, cur_pl);
            double value = z_bound(s, cur_et) + 6.0 * motif_local_loss(s, cur_et);
            for (int pass = 0; pass < 3; ++pass) {
                bool rev = (pass != 1);
                for (size_t idx = 0; idx < reg_fcs.size(); ++idx) {
                    int ci = rev ? reg_fcs[reg_fcs.size() - 1 - idx] : reg_fcs[idx];
                    if (now_sec() >= eff_dl || stop_flag.load()) return;
                    auto alts = alternatives(s, cur_et, ci);
                    struct Move { double cost; int rank; std::string s; std::vector<double> et; };
                    std::vector<Move> moves;
                    moves.reserve(alts.size());
                    for (size_t ri = 0; ri < alts.size(); ++ri) {
                        moves.push_back({z_bound(alts[ri].first, alts[ri].second), static_cast<int>(ri), alts[ri].first, alts[ri].second});
                    }
                    std::sort(moves.begin(), moves.end(), [](const Move& a, const Move& b) {
                        if (std::fabs(a.cost - b.cost) > 1e-9) return a.cost < b.cost;
                        return a.rank < b.rank;
                    });
                    int best_rank = -1;
                    for (const auto& mv : moves) {
                        if (now_sec() >= eff_dl || stop_flag.load()) return;
                        if (mv.cost > value + 1e-6) break;
                        double cval = mv.cost + 6.0 * motif_local_loss(mv.s, mv.et, (value - mv.cost) / 6.0);
                        if (cval < value - 1e-6 || (std::fabs(cval - value) <= 1e-6 && mv.rank < best_rank)) {
                            best_rank = mv.rank; value = cval; s = mv.s; cur_et = mv.et;
                        }
                    }
                }
            }
        };

        std::unordered_set<std::string> seen_cands;
        seen_cands.insert(cur_s);
        for (int t = 0; t < 4 && out.evals < eval_lim && now_sec() < eff_dl && !stop_flag.load(); ++t) {
            std::string cand = cur_s;
            if (t == 0 || t == 1) {
                std::string pref = (t == 0) ? "GC" : "CG";
                for (int ci : reg_fcs) {
                    const auto& c = free_comps[ci];
                    if (c.nodes.size() == 2 && c.sols_complete) {
                        if (std::find(c.sols.begin(), c.sols.end(), pref) != c.sols.end()) {
                            cand[c.nodes[0]] = pref[0];
                            cand[c.nodes[1]] = pref[1];
                        }
                    } else if (c.nodes.size() == 1) {
                        cand[c.nodes[0]] = 'A';
                    }
                }
            } else if (t == 3) {
                std::vector<int> pick = reg_fcs;
                std::shuffle(pick.begin(), pick.end(), rng);
                size_t k = std::min<size_t>(4, pick.size());
                for (size_t i = 0; i < k; ++i) {
                    const auto& c = free_comps[pick[i]];
                    std::string sol = c.sample(rng);
                    for (size_t j = 0; j < c.nodes.size(); ++j) cand[c.nodes[j]] = sol[j];
                }
            }
            refine_region(cand);
            if (!seen_cands.insert(cand).second) continue;
            EvalRec cr = full_eval(cand);
            if (register_if_best(cand, cr, "sw_omni_motif")) { cur_s = cand; cur_r = cr; return true; }
            heartbeat("sw_omni_motif", cur_r.bp, cur_r.gap, cur_s);
            std::vector<double> cand_et, cand_pl;
            target_energies(cand, cand_et, cand_pl);
            double cand_ll = motif_local_loss(cand, cand_et);
            bool state_fixed = false;
            for (int k : req_states) if (cur_r.bps[k] > 0 && cr.bps[k] == 0) { state_fixed = true; break; }
            std::unordered_set<int> reg_pin;
            for (int ci : reg_fcs) {
                for (int u : free_comps[ci].nodes) {
                    if (cand[u] != cur_s[u]) { reg_pin.insert(ci); break; }
                }
            }
            if (cr.obj < cur_r.obj + 6.0 || cr.bp < cur_r.bp || state_fixed || (cur_ll > 0.05 && cand_ll < cur_ll - 0.05)) {
                int ls_ev = std::min(2000, std::max(600, eval_lim - out.evals));
                auto p2 = local_search(cand, cr, reg_pin.empty() ? nullptr : &reg_pin, eff_dl, ls_ev);
                if (stop_flag.load()) { cur_s = p2.first; cur_r = p2.second; return true; }
                add_elite(p2.first, p2.second);
                if (is_better(p2.second, cur_r)) {
                    cur_s = p2.first; cur_r = p2.second;
                    register_if_best(cur_s, cur_r, "sw_omni_motif");
                    return true;
                }
            }
        }
        return false;
    };

    // --- Main execution: multi-basin helix_search -> local_search -> ILS with pin_escape + motif_lns + pair_polish + restarts ---
    int trial_idx = 0;
    bool used_direct_init = false;
    std::pair<std::string, EvalRec> p0;
    if (!init_seqs.empty() && static_cast<int>(init_seqs[0].size()) == n) {
        EvalRec ir = full_eval(init_seqs[0]);
        if (register_if_best(init_seqs[0], ir, "sw_omni_init")) return;
        add_elite(init_seqs[0], ir);
        if (ir.bp <= 18 || ir.gap <= 6.0) {
            p0 = local_search(init_seqs[0], ir, nullptr, deadline - 0.5, 6000);
            used_direct_init = true;
        }
    }
    if (!used_direct_init) {
        p0 = helix_search(0, deadline - 0.8, -1);
        if (stop_flag.load()) return;
        p0 = local_search(p0.first, p0.second, nullptr, deadline - 0.5, 6000);
    }
    if (stop_flag.load()) return;
    std::string cur_s = p0.first, best_s = p0.first;
    EvalRec cur_r = p0.second, best_r = p0.second;
    add_elite(cur_s, cur_r);

    // Fast multi-basin escape right after startup if initial basin landed at high gap
    while (!stop_flag.load() && best_r.gap > 3.5 && trial_idx < 5 && now_sec() < deadline - 8.0) {
        auto pt = helix_search(++trial_idx, deadline - 0.8, 1800);
        if (stop_flag.load()) return;
        pt = local_search(pt.first, pt.second, nullptr, deadline - 0.5, 4000);
        if (stop_flag.load()) return;
        add_elite(pt.first, pt.second);
        if (is_better(pt.second, best_r)) {
            best_s = pt.first; best_r = pt.second;
            cur_s = pt.first; cur_r = pt.second;
        }
    }

    if (has_gbest && gbest_seq != cur_s && gbest_bp <= 18 && gbest_bp < cur_r.bp && now_sec() < deadline - 2.0) {
        auto pg = local_search(gbest_seq, full_eval(gbest_seq), nullptr, deadline - 0.5, 4000);
        if (stop_flag.load()) return;
        add_elite(pg.first, pg.second);
        if (is_better(pg.second, best_r) || (pg.second.bp < best_r.bp && pg.second.gap <= 6.0)) {
            best_s = pg.first; best_r = pg.second;
            cur_s = pg.first; cur_r = pg.second;
        }
    }

    std::unordered_set<std::string> polished_seqs;
    int stagnant = 0;
    int restart_idx = 0;
    int last_restart_evals = out.evals;
    std::uniform_real_distribution<double> uni(0.0, 1.0);

    while (now_sec() < deadline - 0.5 && !stop_flag.load()) {
        if ((cur_r.gap <= 6.0 || cur_r.bp <= 12) && !polished_seqs.count(cur_s) && now_sec() < deadline - 1.2) {
            polished_seqs.insert(cur_s);
            if (cur_r.bp > 0 && cur_r.bp <= 12 && motif_lns_escape(cur_s, cur_r, 3500)) {
                if (stop_flag.load()) return;
                if (is_better(cur_r, best_r)) { best_s = cur_s; best_r = cur_r; stagnant = 0; }
                continue;
            }
            if (misfold_pin_escape(cur_s, cur_r, 6, 4000)) {
                if (stop_flag.load()) return;
                if (is_better(cur_r, best_r)) { best_s = cur_s; best_r = cur_r; stagnant = 0; }
                continue;
            }
            if ((cur_r.gap <= 4.0 || cur_r.bp <= 10) && pair_polish(cur_s, cur_r, 20, 1500)) {
                if (stop_flag.load()) return;
                auto p2 = local_search(cur_s, cur_r, nullptr, deadline - 0.5, 3000);
                cur_s = p2.first; cur_r = p2.second;
                if (stop_flag.load()) return;
                add_elite(cur_s, cur_r);
                if (is_better(cur_r, best_r)) { best_s = cur_s; best_r = cur_r; stagnant = 0; }
                continue;
            }
        }

        // Targeted multi-component perturbation with 3D loop-mate bias
        std::vector<int> bad_fcs = bad_components(cur_r);
        std::unordered_set<int> bad_set(bad_fcs.begin(), bad_fcs.end());
        std::set<int> loop_set;
        for (int ci : bad_fcs) for (int nb : fc_neighbors[ci]) if (!bad_set.count(nb)) loop_set.insert(nb);
        std::vector<int> loop_fcs(loop_set.begin(), loop_set.end());
        std::vector<int> near_fcs = bad_fcs;
        near_fcs.insert(near_fcs.end(), loop_fcs.begin(), loop_fcs.end());

        static const int K_NEAR[5] = {1, 1, 2, 2, 3};
        static const int K_MID[5]  = {2, 2, 3, 3, 4};
        static const int K_FAR[4]  = {3, 4, 5, 6};
        int k_kick = (cur_r.gap <= 2.5 && stagnant < 8 && !loop_fcs.empty())
                         ? K_NEAR[rng() % 5]
                         : ((stagnant < 6) ? K_MID[rng() % 5] : K_FAR[rng() % 4]);
        k_kick = std::min(k_kick, n_fc);

        std::unordered_set<int> chosen;
        int attempts = 0;
        while (static_cast<int>(chosen.size()) < k_kick && attempts < 4 * k_kick) {
            ++attempts;
            double r_pick = uni(rng);
            if (k_kick == 1 && !loop_fcs.empty()) chosen.insert(loop_fcs[rng() % loop_fcs.size()]);
            else if (!loop_fcs.empty() && r_pick < 0.45) chosen.insert(loop_fcs[rng() % loop_fcs.size()]);
            else if (!bad_fcs.empty() && r_pick < 0.75) chosen.insert(bad_fcs[rng() % bad_fcs.size()]);
            else if (!near_fcs.empty() && r_pick < 0.85) chosen.insert(near_fcs[rng() % near_fcs.size()]);
            else chosen.insert(static_cast<int>(rng() % n_fc));
        }
        std::string cand = cur_s;
        for (int ci : chosen) {
            const auto& c = free_comps[ci];
            std::string cur_t(c.nodes.size(), 'A');
            for (size_t i = 0; i < c.nodes.size(); ++i) cur_t[i] = cand[c.nodes[i]];
            std::string sol;
            if (c.sols_complete && c.sols.size() > 1) {
                for (int t = 0; t < 4; ++t) {
                    sol = c.sols[rng() % c.sols.size()];
                    if (sol != cur_t) break;
                }
            } else {
                sol = c.sample(rng);
                if (sol == cur_t) sol = c.sample(rng);
            }
            for (size_t i = 0; i < c.nodes.size(); ++i) cand[c.nodes[i]] = sol[i];
        }
        EvalRec cr = full_eval(cand);
        if (register_if_best(cand, cr, "sw_omni_ils")) return;
        heartbeat("sw_omni_ils", cur_r.bp, cur_r.gap, cur_s);
        const auto* use_pin = (k_kick <= 3 || uni(rng) < 0.65) ? &chosen : nullptr;
        auto p2 = local_search(cand, cr, use_pin, deadline - 0.5, 3000);
        if (stop_flag.load()) return;
        add_elite(p2.first, p2.second);
        if (is_better(p2.second, best_r)) {
            best_s = p2.first; best_r = p2.second;
            cur_s = p2.first; cur_r = p2.second;
            stagnant = 0;
        } else {
            ++stagnant;
            if (p2.second.obj <= cur_r.obj + 0.8 || uni(rng) < std::exp((cur_r.obj - p2.second.obj) / 0.6)) {
                cur_s = p2.first; cur_r = p2.second;
            }
            int stag_lim = (best_r.gap > 4.0) ? 5 : 8;
            int stag_evals = 6000;
            if (stagnant >= stag_lim || (out.evals - std::max(last_gbest_evals, last_restart_evals) >= stag_evals)) {
                stagnant = 0;
                last_restart_evals = out.evals;
                int slot = restart_idx++ % 3;
                if ((slot == 0 || slot == 1) && now_sec() < deadline - 4.0) {
                    auto pt = helix_search(++trial_idx, deadline - 0.8, 1800);
                    if (stop_flag.load()) return;
                    pt = local_search(pt.first, pt.second, nullptr, deadline - 0.5, 3500);
                    cur_s = pt.first; cur_r = pt.second;
                    if (stop_flag.load()) return;
                    add_elite(cur_s, cur_r);
                    if (is_better(cur_r, best_r)) { best_s = cur_s; best_r = cur_r; }
                } else if (!elites.empty() && ((restart_idx / 3) % 2 == 0)) {
                    size_t top_k = std::min<size_t>(3, elites.size());
                    size_t pick = rng() % top_k;
                    if (top_k > 1 && elites[pick].seq == cur_s) pick = (pick + 1) % top_k;
                    cur_s = elites[pick].seq; cur_r = elites[pick].er;
                } else {
                    static const double ALPHAS[4] = {0.0, 0.3, 0.6, 1.0};
                    double alpha = ALPHAS[rng() % 4];
                    cur_s = warm_start(alpha, 600);
                    cur_r = full_eval(cur_s);
                    if (register_if_best(cur_s, cur_r, "sw_omni_restart")) return;
                    auto pr = local_search(cur_s, cur_r, nullptr, deadline - 0.5, 3500);
                    cur_s = pr.first; cur_r = pr.second;
                    if (stop_flag.load()) return;
                    add_elite(cur_s, cur_r);
                    if (is_better(cur_r, best_r)) { best_s = cur_s; best_r = cur_r; }
                }
            }
        }
    }
    if (has_gbest && !out.solved) {
        out.seq = gbest_seq; out.bp = gbest_bp; out.gap = gbest_gap;
    }
}

}  // namespace sw_omni
}  // namespace rnanvil
