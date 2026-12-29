#pragma once
#include "engine_hub.hpp"
#include "puzzle.hpp"
#include "solver_openings.hpp"
#include "validator.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

namespace rnanvil {

// Effective [lo, hi] pair-count bounds for 0=GC, 1=AU, 2=GU on single-state puzzles,
// taking into account locked pairs and complementary totals (lo_k = max(lo_k, N - sum_{j!=k} hi_j)).
struct QuotaBounds {
    int n_pairs = 0;
    int lo[3] = {0, 0, 0};
    int hi[3] = {0, 0, 0};
    bool has_pair_bounds = false;
    bool has_consec = false;

    static QuotaBounds build(const Puzzle& pz, const TargetGraph& g) {
        QuotaBounds qb;
        qb.n_pairs = static_cast<int>(g.pairs_0.size());
        const auto& c = pz.con;
        qb.lo[0] = std::max(0, c.min_gc);
        qb.lo[1] = std::max(0, c.min_au);
        qb.lo[2] = std::max(0, c.min_gu);
        qb.hi[0] = (c.max_gc >= 0) ? std::min(qb.n_pairs, c.max_gc) : qb.n_pairs;
        qb.hi[1] = (c.max_au >= 0) ? std::min(qb.n_pairs, c.max_au) : qb.n_pairs;
        qb.hi[2] = (c.max_gu >= 0) ? std::min(qb.n_pairs, c.max_gu) : qb.n_pairs;
        // Propagate complementary bounds: count[k] = n_pairs - count[j1] - count[j2]
        for (int pass = 0; pass < 3; ++pass) {
            for (int k = 0; k < 3; ++k) {
                int j1 = (k + 1) % 3, j2 = (k + 2) % 3;
                qb.lo[k] = std::max(qb.lo[k], qb.n_pairs - qb.hi[j1] - qb.hi[j2]);
                qb.hi[k] = std::min(qb.hi[k], qb.n_pairs - qb.lo[j1] - qb.lo[j2]);
            }
        }
        // Account for both-locked pairs when deciding whether any slack exists
        qb.has_pair_bounds = (c.max_gc >= 0 || c.min_gc > 0 || c.max_au >= 0 ||
                              c.min_au > 0 || c.max_gu >= 0 || c.min_gu > 0);
        qb.has_consec = (c.max_consec[0] > 0 || c.max_consec[1] > 0 ||
                         c.max_consec[2] > 0 || c.max_consec[3] > 0);
        return qb;
    }

    inline int pair_viol(const int cnt[3]) const {
        int v = 0;
        for (int k = 0; k < 3; ++k) {
            if (cnt[k] < lo[k]) v += (lo[k] - cnt[k]);
            if (cnt[k] > hi[k]) v += (cnt[k] - hi[k]);
        }
        return v;
    }

    inline bool kind_allowed_single(int old_k, int new_k, const int cnt[3]) const {
        if (old_k == new_k) return true;
        if (old_k >= 0 && old_k < 3 && cnt[old_k] <= lo[old_k]) return false;
        if (new_k >= 0 && new_k < 3 && cnt[new_k] >= hi[new_k]) return false;
        return true;
    }

    // Preferred unpaired base distribution reflecting GC/GU/AU constraints
    inline char sample_unpaired(std::mt19937_64& rng, bool conservative) const {
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        double r = uni(rng);
        if (hi[0] == 0 && hi[2] == 0) {
            // Pure AU: C is completely inert, A makes weak dangles/stacks
            return (r < 0.60) ? 'C' : (r < 0.92 ? 'A' : 'U');
        }
        if (hi[0] == 0) {
            // GU+AU without GC: C can form illegal GC with stem Gs; A is safest
            if (conservative) return (r < 0.72) ? 'A' : (r < 0.88 ? 'U' : 'G');
            return (r < 0.56) ? 'A' : (r < 0.78 ? 'U' : (r < 0.92 ? 'G' : 'C'));
        }
        if (hi[0] <= 5 && lo[2] >= 6) {
            // Low-GC, GU-heavy (e.g. jieux_03/04/05, aaronp_enceladean): avoid G/C flood
            if (conservative) return (r < 0.70) ? 'A' : (r < 0.84 ? 'U' : (r < 0.95 ? 'G' : 'C'));
            return (r < 0.52) ? 'A' : (r < 0.72 ? 'U' : (r < 0.88 ? 'G' : 'C'));
        }
        if (hi[1] == 0 && lo[2] > 0) {
            // GC+GU without AU: A is safest against GC, occasional G/U/C for boosts
            if (conservative) return (r < 0.65) ? 'A' : (r < 0.80 ? 'G' : (r < 0.92 ? 'U' : 'C'));
            return (r < 0.48) ? 'A' : (r < 0.68 ? 'G' : (r < 0.84 ? 'U' : 'C'));
        }
        if (conservative) return (r < 0.60) ? 'A' : (r < 0.76 ? 'C' : (r < 0.89 ? 'G' : 'U'));
        return (r < 0.42) ? 'A' : (r < 0.63 ? 'C' : (r < 0.82 ? 'G' : 'U'));
    }

    inline bool is_pair_allowed_kind(int k) const {
        return (k >= 0 && k < 3 && hi[k] > 0);
    }
};

// Precompute per-pair structural leverage for biasing quota-preserving swaps:
// Strong pairs (GC) want to move onto short/lone/closing/junction pairs;
// Weak pairs (AU/GU) want to sit inside long, well-folded stems.
inline void build_pair_leverage(const Puzzle& pz, const TargetGraph& g,
                                std::vector<double>& need_w, std::vector<double>& donor_w) {
    int n = pz.n;
    need_w.assign(n, 0.0);
    donor_w.assign(n, 0.0);
    for (size_t sid = 0; sid < g.stems.size(); ++sid) {
        const auto& st = g.stems[sid];
        int len = static_cast<int>(st.pairs.size());
        for (int idx = 0; idx < len; ++idx) {
            int i = st.pairs[idx].first;
            bool is_end = (idx == 0 || idx == len - 1);
            double nw = 1.0 / std::max(0.6, static_cast<double>(len));
            if (len == 1) nw += 1.6;
            else if (len == 2) nw += 0.9;
            else if (is_end) nw += 0.7;
            if (st.is_root && idx == 0) nw += 0.4;
            if (st.is_leaf && idx == len - 1) nw += 0.25;
            need_w[i] = nw;

            // Long interior pairs are the best donors of strong GC pairs
            double dw = 0.4 + std::sqrt(static_cast<double>(len));
            if (!is_end) dw += 0.9;
            else if (len >= 4) dw += 0.2;
            else dw *= 0.45;
            donor_w[i] = dw;
        }
    }
}

// Extended local structural motif descriptor for single-state nested targets:
// Hairpins (len 3, 4, >=5), internal loops (1x1, 1x2/2x1, 2x2, general), bulges, and multiloops.
struct LoopMotif {
    enum Kind { HAIRPIN = 0, INT11 = 1, INT12 = 2, INT22 = 3, INTGEN = 4, BULGE = 5, MULTILOOP = 6 };
    Kind kind = HAIRPIN;
    int i = -1, j = -1;                  // outer closing pair
    int p = -1, q = -1;                  // inner pair (for internal/bulge)
    std::vector<int> child_lefts;        // direct child branch outer pairs (for multiloop)
    std::vector<int> loop_pos;           // unpaired positions directly inside this loop
    std::vector<int> flank_pos;          // key 5'/3' mismatch/dangle flanking positions
    int hlen = 0, lgap = 0, rgap = 0;
};

inline std::vector<LoopMotif> build_loop_motifs(const Puzzle& pz, const TargetGraph& g) {
    std::vector<LoopMotif> out;
    if (pz.states.size() != 1 || pz.states[0].has_pk) return out;
    int n = pz.n;
    const auto& pt = g.pt0;
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j <= i) continue;
        std::vector<int> kids;
        int cur = i + 1;
        while (cur < j) {
            if (pt[cur] > cur) { kids.push_back(cur); cur = pt[cur] + 1; }
            else ++cur;
        }
        if (kids.empty()) {
            int hlen = j - i - 1;
            if (hlen < 3) continue;
            LoopMotif lm;
            lm.kind = LoopMotif::HAIRPIN;
            lm.i = i; lm.j = j; lm.hlen = hlen;
            for (int x = i + 1; x < j; ++x) lm.loop_pos.push_back(x);
            if (hlen <= 5) lm.flank_pos = lm.loop_pos;
            else {
                lm.flank_pos.push_back(i + 1);
                if (i + 2 < j - 1) lm.flank_pos.push_back(i + 2);
                lm.flank_pos.push_back(j - 1);
            }
            out.push_back(std::move(lm));
        } else if (kids.size() == 1) {
            int p = kids[0], q = pt[p];
            int l = p - i - 1, r = j - q - 1;
            if (l == 0 && r == 0) continue;  // pure stack
            LoopMotif lm;
            lm.i = i; lm.j = j; lm.p = p; lm.q = q;
            lm.lgap = l; lm.rgap = r;
            for (int x = i + 1; x < p; ++x) lm.loop_pos.push_back(x);
            for (int x = q + 1; x < j; ++x) lm.loop_pos.push_back(x);
            if (l == 0 || r == 0) {
                lm.kind = LoopMotif::BULGE;
                if (l > 0) {
                    lm.flank_pos.push_back(i + 1);
                    if (p - 1 != i + 1) lm.flank_pos.push_back(p - 1);
                } else {
                    lm.flank_pos.push_back(q + 1);
                    if (j - 1 != q + 1) lm.flank_pos.push_back(j - 1);
                }
                // Include external 5'/3' dangle flanks adjacent to closing pair (critical under dangles=1)
                if (i - 1 >= 0 && pt[i - 1] < 0) lm.flank_pos.push_back(i - 1);
                if (j + 1 < n && pt[j + 1] < 0) lm.flank_pos.push_back(j + 1);
            } else if (l == 1 && r == 1) {
                lm.kind = LoopMotif::INT11;
                lm.flank_pos = lm.loop_pos;
            } else if ((l == 1 && r == 2) || (l == 2 && r == 1)) {
                lm.kind = LoopMotif::INT12;
                lm.flank_pos = lm.loop_pos;
            } else if (l == 2 && r == 2) {
                lm.kind = LoopMotif::INT22;
                lm.flank_pos = lm.loop_pos;
            } else {
                lm.kind = LoopMotif::INTGEN;
                // Terminal mismatch positions on both closing pairs
                lm.flank_pos.push_back(i + 1);
                lm.flank_pos.push_back(j - 1);
                if (p - 1 != i + 1) lm.flank_pos.push_back(p - 1);
                if (q + 1 != j - 1) lm.flank_pos.push_back(q + 1);
            }
            out.push_back(std::move(lm));
        } else {
            // Multiloop junction (2+ branches)
            LoopMotif lm;
            lm.kind = LoopMotif::MULTILOOP;
            lm.i = i; lm.j = j;
            lm.child_lefts = kids;
            // Collect unpaired bases & immediate flanking bases adjacent to each helix
            int prev = i + 1;
            for (int k : kids) {
                for (int x = prev; x < k; ++x) lm.loop_pos.push_back(x);
                if (k > prev) {
                    lm.flank_pos.push_back(prev);
                    if (k - 1 != prev) lm.flank_pos.push_back(k - 1);
                }
                prev = pt[k] + 1;
            }
            for (int x = prev; x < j; ++x) lm.loop_pos.push_back(x);
            if (j > prev) {
                lm.flank_pos.push_back(prev);
                if (j - 1 != prev) lm.flank_pos.push_back(j - 1);
            }
            std::sort(lm.flank_pos.begin(), lm.flank_pos.end());
            lm.flank_pos.erase(std::unique(lm.flank_pos.begin(), lm.flank_pos.end()), lm.flank_pos.end());
            out.push_back(std::move(lm));
        }
    }
    return out;
}

// Check if all target pairs in s are canonical (safe for energy_of_struct_pt)
inline bool all_target_pairs_canonical(const std::string& s, const std::vector<std::pair<int, int>>& pairs) {
    for (const auto& bp : pairs) {
        if (!is_canonical(s[bp.first], s[bp.second])) return false;
    }
    return true;
}

// Helper: assign a pair (a, b) to target 2-char pair p2; if constrained and kind changes,
// swap old pair kind into a free donor pair outside the protected set to preserve quotas strictly.
inline bool set_pair_quota_safe(std::string& s, const Puzzle& pz, const TargetGraph& g,
                                const QuotaBounds& qb, int cnt[3],
                                const std::vector<int>& free_pl, const std::vector<double>& donor_w,
                                int a, int b, const char* p2, int prot1, int prot2, int prot3, int prot4,
                                bool constrained, std::mt19937_64& rng) {
    if (a < 0 || b < 0 || pz.locked[a] || pz.locked[b]) return false;
    if (s[a] == p2[0] && s[b] == p2[1]) return true;
    int old_k = pair_kind(s[a], s[b]);
    int new_k = pair_kind(p2[0], p2[1]);
    if (old_k < 0 || new_k < 0) return false;
    if (!constrained || old_k == new_k || qb.kind_allowed_single(old_k, new_k, cnt)) {
        if (old_k >= 0) --cnt[old_k];
        ++cnt[new_k];
        s[a] = p2[0]; s[b] = p2[1];
        return true;
    }
    // Need a donor pair currently having kind == new_k (to swap down to old_k)
    std::vector<int> donors;
    std::vector<double> weights;
    for (int d : free_pl) {
        if (d == a || d == prot1 || d == prot2 || d == prot3 || d == prot4) continue;
        int dj = g.pt0[d];
        if (pair_kind(s[d], s[dj]) != new_k) continue;
        donors.push_back(d);
        weights.push_back(donor_w[d] + 0.1);
    }
    if (donors.empty()) return false;
    double tot = 0.0;
    for (double w : weights) tot += w;
    double r = std::uniform_real_distribution<double>(0.0, tot)(rng);
    size_t pick = 0;
    double acc = 0.0;
    for (size_t k = 0; k < weights.size(); ++k) {
        acc += weights[k];
        if (r <= acc) { pick = k; break; }
    }
    int d = donors[pick], dj = g.pt0[d];
    bool flip_d = (std::uniform_int_distribution<int>(0, 1)(rng) != 0);
    char oa = s[a], ob = s[b];
    s[a] = p2[0]; s[b] = p2[1];
    s[d] = flip_d ? ob : oa;
    s[dj] = flip_d ? oa : ob;
    return true;
}

// Quota-aware, motif-aware loop boost (handles hairpins >= 3, 1x1, 1x2/2x1, 2x2, general internal, bulges, multiloops).
// Unlike v1, this ALSO boosts closing pairs safely on constrained puzzles via quota-preserving donor swaps!
inline bool apply_loop_motif_boost(std::string& s, const LoopMotif& lm, const Puzzle& pz,
                                   const TargetGraph& g, const QuotaBounds& qb,
                                   const std::vector<int>& free_pl, const std::vector<double>& donor_w,
                                   bool constrained, std::mt19937_64& rng) {
    std::string bak = s;
    int cnt[3] = {0, 0, 0};
    count_pairs(s, g.pt0, cnt[0], cnt[1], cnt[2]);
    std::uniform_int_distribution<int> bit(0, 1);
    std::uniform_real_distribution<double> uni(0.0, 1.0);

    auto pick_strong_pair = [&](bool prefer_cg) -> const char* {
        if (qb.hi[0] > 0 && uni(rng) < 0.72) return prefer_cg ? "CG" : (bit(rng) ? "GC" : "CG");
        if (qb.hi[2] > 0 && uni(rng) < 0.55) return bit(rng) ? "GU" : "UG";
        if (qb.hi[1] > 0) return bit(rng) ? "AU" : "UA";
        return bit(rng) ? "GU" : "UG";
    };
    auto set_unp = [&](int pos, char ch) {
        if (pos >= 0 && pos < pz.n && !pz.locked[pos]) s[pos] = ch;
    };

    if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 4 && lm.loop_pos.size() == 4) {
        static const char* TL[8] = {"GAAA", "UUCG", "GCAA", "CUUG", "GAGA", "GUAA", "GUGA", "GGAA"};
        int ti = std::uniform_int_distribution<int>(0, 7)(rng);
        for (int k = 0; k < 4; ++k) set_unp(lm.loop_pos[k], TL[ti][k]);
        if (uni(rng) < 0.75) {
            bool cg = (ti == 1 || ti == 3);
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(cg), lm.i, -1, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 3 && lm.loop_pos.size() == 3) {
        static const char* TRI[6] = {"GAA", "AAA", "ACA", "AAC", "CAA", "GUA"};
        int ti = std::uniform_int_distribution<int>(0, 5)(rng);
        for (int k = 0; k < 3; ++k) set_unp(lm.loop_pos[k], TRI[ti][k]);
        if (uni(rng) < 0.75) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, -1, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::HAIRPIN) {
        // Larger hairpin: G-A / A-G / U-G / G-G terminal mismatch boost + closing pair
        static const char* MM[6] = {"GA", "AG", "UG", "GG", "UU", "AA"};
        int mi = std::uniform_int_distribution<int>(0, 5)(rng);
        set_unp(lm.i + 1, MM[mi][0]);
        set_unp(lm.j - 1, MM[mi][1]);
        if (uni(rng) < 0.5 && lm.i + 2 < lm.j - 1) set_unp(lm.i + 2, 'A');
        if (uni(rng) < 0.65) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, -1, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::INT11 && lm.loop_pos.size() == 2) {
        static const char* MM11[6] = {"GA", "AG", "GG", "UU", "AA", "CC"};
        int mi = std::uniform_int_distribution<int>(0, 5)(rng);
        set_unp(lm.loop_pos[0], MM11[mi][0]);
        set_unp(lm.loop_pos[1], MM11[mi][1]);
        if (uni(rng) < 0.70) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.p, lm.q,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::INT12 && lm.loop_pos.size() == 3) {
        static const char* MM12[5] = {"GA", "AG", "GG", "UU", "AA"};
        int mi = std::uniform_int_distribution<int>(0, 4)(rng);
        // Set closing mismatch on either (i+1, j-1) or (p-1, q+1), A on the extra base
        if (bit(rng)) {
            set_unp(lm.i + 1, MM12[mi][0]);
            set_unp(lm.j - 1, MM12[mi][1]);
            for (int x : lm.loop_pos) if (x != lm.i + 1 && x != lm.j - 1) set_unp(x, bit(rng) ? 'A' : 'G');
        } else {
            set_unp(lm.p - 1, MM12[mi][0]);
            set_unp(lm.q + 1, MM12[mi][1]);
            for (int x : lm.loop_pos) if (x != lm.p - 1 && x != lm.q + 1) set_unp(x, bit(rng) ? 'A' : 'G');
        }
        if (uni(rng) < 0.65) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.p, lm.q,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::INT22 && lm.loop_pos.size() == 4) {
        static const char* MM22[5] = {"GA", "AG", "UU", "GG", "AA"};
        int m1 = std::uniform_int_distribution<int>(0, 4)(rng);
        int m2 = std::uniform_int_distribution<int>(0, 4)(rng);
        set_unp(lm.loop_pos[0], MM22[m1][0]);
        set_unp(lm.loop_pos[3], MM22[m1][1]);
        set_unp(lm.loop_pos[1], MM22[m2][0]);
        set_unp(lm.loop_pos[2], MM22[m2][1]);
        if (uni(rng) < 0.60) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.p, lm.q,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::INTGEN) {
        static const char* MMG[4] = {"GA", "AG", "GG", "UU"};
        int m1 = std::uniform_int_distribution<int>(0, 3)(rng);
        if (lm.lgap >= 1 && lm.rgap >= 1) {
            set_unp(lm.i + 1, MMG[m1][0]);
            set_unp(lm.j - 1, MMG[m1][1]);
            if (uni(rng) < 0.65) {
                int m2 = std::uniform_int_distribution<int>(0, 3)(rng);
                set_unp(lm.p - 1, MMG[m2][0]);
                set_unp(lm.q + 1, MMG[m2][1]);
            }
        }
        if (uni(rng) < 0.60) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.p, lm.q,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::BULGE) {
        // Under dangles=1, pyrimidines (C/U) inside 1-nt bulges weaken the open-state dangle,
        // while purines (G/A) on external flanks stabilize the closed closing pair!
        for (int x : lm.loop_pos) {
            char ch = (qb.hi[0] == 0 && qb.hi[2] == 0) ? (bit(rng) ? 'C' : 'U')
                    : (qb.hi[0] <= 3 && qb.lo[2] >= 6) ? (uni(rng) < 0.65 ? 'U' : 'C')
                                                        : (bit(rng) ? 'C' : 'U');
            set_unp(x, ch);
        }
        for (int x : lm.flank_pos) {
            if (x == lm.i - 1 || x == lm.j + 1) {
                char ch = (qb.hi[0] <= 3 && qb.lo[2] >= 6) ? 'A' : (bit(rng) ? 'G' : 'A');
                set_unp(x, ch);
            }
        }
        if (uni(rng) < 0.72) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.p, lm.q,
                                pick_strong_pair(false), lm.i, lm.p, -1, -1, constrained, rng);
        }
    } else if (lm.kind == LoopMotif::MULTILOOP) {
        // Multiloop flanking purine/A-boosts & anti-extension bases + closing pair upgrades
        for (int x : lm.flank_pos) {
            if (uni(rng) < 0.70) {
                char ch = (uni(rng) < 0.65) ? 'A' : ((qb.hi[0] <= 3 && qb.lo[2] >= 6) ? 'U' : 'G');
                set_unp(x, ch);
            }
        }
        if (uni(rng) < 0.65) {
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, lm.i, lm.j,
                                pick_strong_pair(false), lm.i, -1, -1, -1, constrained, rng);
        }
        if (!lm.child_lefts.empty() && uni(rng) < 0.65) {
            int k = lm.child_lefts[std::uniform_int_distribution<int>(0, static_cast<int>(lm.child_lefts.size()) - 1)(rng)];
            set_pair_quota_safe(s, pz, g, qb, cnt, free_pl, donor_w, k, g.pt0[k],
                                pick_strong_pair(false), lm.i, k, -1, -1, constrained, rng);
        }
    }
    if (s == bak) return false;
    if (qb.has_consec) {
        // Fast incremental consecutive check (falls back to full scan only if >5 bases changed)
        int diff_pos[8];
        int nd = 0;
        for (size_t k = 0; k < bak.size(); ++k) {
            if (bak[k] != s[k]) {
                if (nd < 6) diff_pos[nd] = static_cast<int>(k);
                ++nd;
            }
        }
        if (nd <= 5) {
            if (consec_delta_multi(bak, s, diff_pos, nd, pz.con.max_consec) > 0) { s = bak; return false; }
        } else {
            int v0 = 0, v1 = 0;
            check_consec_ok(bak, pz.con.max_consec, &v0);
            check_consec_ok(s, pz.con.max_consec, &v1);
            if (v1 > v0) { s = bak; return false; }
        }
    }
    return true;
}

// Fast target-energy coordinate descent for constrained single-state Vienna/Vienna2 openings.
// Zero fold() calls! Runs in a few milliseconds via energy_of_struct_pt and slashes initial gap
// from e.g. +40..+100 kcal/mol (jieux_03/04/05, aaronp_enceladean) dramatically before SA begins!
inline void optimize_target_opening(std::string& seq, const Puzzle& pz, const TargetGraph& g,
                                    const QuotaBounds& qb, const std::vector<LoopMotif>& motifs,
                                    const std::vector<int>& free_pl, const std::vector<int>& free_u,
                                    EngineHub& hub, bool is_v1, std::vector<short>& target_pt1,
                                    std::vector<short>& S, std::vector<short>& S1,
                                    std::mt19937_64& rng, double anti_g_pen, int max_rounds = 4) {
    if (free_pl.empty() && free_u.empty()) return;
    if (!all_target_pairs_canonical(seq, g.pairs_0)) return;
    Vienna1Engine::encode_seq(seq, S, S1);
    auto eval_et = [&](const std::string& s) -> double {
        Vienna1Engine::encode_seq(s, S, S1);
        int cc = is_v1 ? hub.v1.energy_pt_cc(s, target_pt1.data(), S.data(), S1.data())
                       : hub.v2.energy_pt_cc(s, target_pt1.data(), S.data(), S1.data());
        double e = cc * 0.01;
        if (anti_g_pen > 0.0) {
            double c_mult = (qb.hi[0] == 0 && qb.lo[2] >= 6) ? 1.8 : (qb.hi[0] <= 5 ? 1.2 : 0.35);
            for (int u : free_u) {
                if (s[u] == 'G') e += anti_g_pen;
                else if (s[u] == 'C') e += anti_g_pen * c_mult;
                else if (s[u] == 'U') e += anti_g_pen * 0.55;
            }
        }
        return e;
    };

    double cur_e = eval_et(seq);
    ConsecTracker ct;
    ct.init(seq, pz.con.max_consec);
    std::vector<int> u_order = free_u;
    std::vector<int> p_order = free_pl;

    for (int rnd = 0; rnd < max_rounds; ++rnd) {
        bool improved = false;
        // 1. Optimize unpaired loop/mismatch/dangle bases for exact target energy (O(1) consec!)
        std::shuffle(u_order.begin(), u_order.end(), rng);
        for (int pos : u_order) {
            char old = seq[pos];
            char best_b = old;
            double best_e = cur_e;
            for (char nb : {'A', 'C', 'G', 'U'}) {
                if (nb == old) continue;
                if (ct.active && ct.delta_after_1(seq, pos, nb) > 0) continue;
                seq[pos] = nb;
                double e = eval_et(seq);
                if (e < best_e - 1e-4) { best_e = e; best_b = nb; }
                seq[pos] = old;
            }
            if (best_b != old) {
                ct.apply_1(seq, pos, best_b);
                cur_e = best_e;
                improved = true;
            }
        }

        // 2. Optimize pair orientations (GC<->CG, AU<->UA, GU<->UG) with O(1) consec check!
        std::shuffle(p_order.begin(), p_order.end(), rng);
        for (int i : p_order) {
            int j = g.pt0[i];
            if (seq[i] == seq[j]) continue;
            std::string bak_s;
            int dcv = 0;
            if (ct.active) bak_s = seq;
            std::swap(seq[i], seq[j]);
            if (ct.active) {
                int ps[2] = {i, j};
                dcv = ct.delta_positions(bak_s, seq, ps, 2);
                if (dcv > 0) { std::swap(seq[i], seq[j]); continue; }
            }
            double e = eval_et(seq);
            if (e < cur_e - 1e-4) {
                cur_e = e;
                if (ct.active) ct.viol += dcv;
                improved = true;
                continue;
            }
            std::swap(seq[i], seq[j]);
        }

        // 3. Optimize hairpin tetraloops jointly with closing pair orientation
        for (const auto& lm : motifs) {
            if (lm.kind != LoopMotif::HAIRPIN || lm.hlen != 4 || lm.loop_pos.size() != 4) continue;
            static const char* TL[4] = {"GAAA", "UUCG", "GCAA", "CUUG"};
            std::string bak = seq;
            double best_e = cur_e;
            int best_dcv = 0;
            std::string best_s;
            for (int ti = 0; ti < 4; ++ti) {
                std::string cand = bak;
                for (int k = 0; k < 4; ++k) if (!pz.locked[lm.loop_pos[k]]) cand[lm.loop_pos[k]] = TL[ti][k];
                int dcv = 0;
                if (ct.active) {
                    int ps[4] = {lm.loop_pos[0], lm.loop_pos[1], lm.loop_pos[2], lm.loop_pos[3]};
                    dcv = ct.delta_positions(bak, cand, ps, 4);
                    if (dcv > 0) continue;
                }
                double e = eval_et(cand);
                if (e < best_e - 1e-4) { best_e = e; best_dcv = dcv; best_s = cand; }
            }
            if (!best_s.empty()) { seq = best_s; cur_e = best_e; if (ct.active) ct.viol += best_dcv; improved = true; }
        }

        // 4. Quota-preserving 2-pair swaps (GC<->AU/GU, GU<->AU, both orientations!)
        // Moves scarce GC pairs to closing/lone-pair positions that slash target energy most!
        if (free_pl.size() >= 2 && free_pl.size() <= 220) {
            int max_sw = std::min<int>(static_cast<int>(free_pl.size()), 48);
            for (int a = 0; a < max_sw; ++a) {
                int i1 = p_order[a], j1 = g.pt0[i1];
                int k1 = pair_kind(seq[i1], seq[j1]);
                double best_e = cur_e;
                int bi2 = -1, bflip = 0, best_dcv = 0;
                for (int b = 0; b < 18; ++b) {
                    int i2 = free_pl[std::uniform_int_distribution<int>(0, static_cast<int>(free_pl.size()) - 1)(rng)];
                    if (i2 == i1) continue;
                    int j2 = g.pt0[i2];
                    int k2 = pair_kind(seq[i2], seq[j2]);
                    if (k2 == k1) continue;
                    char a1 = seq[i1], b1 = seq[j1], a2 = seq[i2], b2 = seq[j2];
                    std::string bak_s;
                    if (ct.active) bak_s = seq;
                    int ps[4] = {i1, j1, i2, j2};
                    for (int fl = 0; fl < 4; ++fl) {
                        seq[i1] = (fl & 1) ? b2 : a2; seq[j1] = (fl & 1) ? a2 : b2;
                        seq[i2] = (fl & 2) ? b1 : a1; seq[j2] = (fl & 2) ? a1 : b1;
                        int dcv = 0;
                        if (ct.active) {
                            dcv = ct.delta_positions(bak_s, seq, ps, 4);
                            if (dcv > 0) continue;
                        }
                        double e = eval_et(seq);
                        if (e < best_e - 1e-4) { best_e = e; bi2 = i2; bflip = fl; best_dcv = dcv; }
                    }
                    seq[i1] = a1; seq[j1] = b1; seq[i2] = a2; seq[j2] = b2;
                }
                if (bi2 >= 0) {
                    int j2 = g.pt0[bi2];
                    char a1 = seq[i1], b1 = seq[j1], a2 = seq[bi2], b2 = seq[j2];
                    seq[i1] = (bflip & 1) ? b2 : a2; seq[j1] = (bflip & 1) ? a2 : b2;
                    seq[bi2] = (bflip & 2) ? b1 : a1; seq[j2] = (bflip & 2) ? a1 : b1;
                    cur_e = best_e;
                    if (ct.active) ct.viol += best_dcv;
                    improved = true;
                }
            }
        }
        if (!improved) break;
    }
}

// Generate candidate variants for a LoopMotif (used by structured endgame sweep).
// Strictly preserves pair counts & locks; screens against LRU rival cache before calling fold().
inline void generate_motif_candidates(const std::string& cur, const LoopMotif& lm,
                                      const Puzzle& pz, const TargetGraph& g,
                                      const QuotaBounds& qb,
                                      const std::vector<int>& free_pl,
                                      const std::vector<double>& donor_w,
                                      bool constrained,
                                      std::vector<std::string>& out_cands,
                                      std::unordered_set<std::string>& seen_gen,
                                      int max_donors = 4) {
    int cnt[3] = {0, 0, 0};
    count_pairs(cur, g.pt0, cnt[0], cnt[1], cnt[2]);

    auto push = [&](const std::string& c) {
        if (c == cur) return;
        if (qb.has_consec && !check_consec_ok(c, pz.con.max_consec)) return;
        if (seen_gen.insert(c).second) out_cands.push_back(c);
    };
    auto set_u = [&](std::string& s, int pos, char ch) {
        if (pos >= 0 && pos < pz.n && !pz.locked[pos]) s[pos] = ch;
    };

    // Build top well-folded donor lists per pair kind (0=GC, 1=AU, 2=GU) strictly outside (lm.i, lm.p)
    std::vector<int> donors[3];
    for (int k = 0; k < 3; ++k) {
        std::vector<std::pair<double, int>> ds;
        for (int d : free_pl) {
            if (d == lm.i || d == lm.p) continue;
            if (lm.kind == LoopMotif::MULTILOOP &&
                std::find(lm.child_lefts.begin(), lm.child_lefts.end(), d) != lm.child_lefts.end()) continue;
            int dk = pair_kind(cur[d], cur[g.pt0[d]]);
            if (dk == k) ds.push_back({-donor_w[d], d});
        }
        std::sort(ds.begin(), ds.end());
        for (size_t idx = 0; idx < std::min<size_t>(max_donors, ds.size()); ++idx)
            donors[k].push_back(ds[idx].second);
    }

    // Generate closing-pair variants (original + flip + kind upgrade via slack or donor swap)
    auto closing_variants = [&](const std::string& base, int a, int b, std::vector<std::string>& dest, bool allow_swap) {
        dest.push_back(base);
        if (a < 0 || b < 0 || pz.locked[a] || pz.locked[b]) return;
        if (base[a] != base[b]) {
            std::string f = base; std::swap(f[a], f[b]);
            dest.push_back(std::move(f));
        }
        if (!allow_swap) return;
        int old_k = pair_kind(base[a], base[b]);
        static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
        for (int nk = 0; nk < 3; ++nk) {
            if (nk == old_k || !qb.is_pair_allowed_kind(nk)) continue;
            if (!constrained || qb.kind_allowed_single(old_k, nk, cnt)) {
                for (int o = 0; o < 2; ++o) {
                    std::string c = base; c[a] = KP[nk][o][0]; c[b] = KP[nk][o][1];
                    dest.push_back(std::move(c));
                }
            } else if (old_k >= 0 && !donors[nk].empty()) {
                for (int d : donors[nk]) {
                    int dj = g.pt0[d];
                    if (d == a) continue;
                    if (pair_kind(base[d], base[dj]) != nk) continue;
                    char oa = base[a], ob = base[b];
                    for (int o = 0; o < 2; ++o) {
                        std::string c = base;
                        c[a] = KP[nk][o][0]; c[b] = KP[nk][o][1];
                        c[d] = (o == 0) ? oa : ob; c[dj] = (o == 0) ? ob : oa;
                        dest.push_back(std::move(c));
                    }
                }
            }
        }
    };

    std::vector<std::string> loop_seeds;
    if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 4 && lm.loop_pos.size() == 4) {
        static const char* TL[10] = {"GAAA", "UUCG", "GCAA", "CUUG", "GAGA", "GUAA", "GUGA", "GGAA", "GCGA", "GUAG"};
        for (int ti = 0; ti < 10; ++ti) {
            std::string s = cur;
            for (int k = 0; k < 4; ++k) set_u(s, lm.loop_pos[k], TL[ti][k]);
            loop_seeds.push_back(std::move(s));
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 3 && lm.loop_pos.size() == 3) {
        static const char* TRI[8] = {"GAA", "AAA", "ACA", "AAC", "CAA", "GUA", "CCC", "UUU"};
        for (int ti = 0; ti < 8; ++ti) {
            std::string s = cur;
            for (int k = 0; k < 3; ++k) set_u(s, lm.loop_pos[k], TRI[ti][k]);
            loop_seeds.push_back(std::move(s));
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::HAIRPIN) {
        static const char* MM[8] = {"GA", "AG", "UG", "GU", "GG", "UU", "AA", "CC"};
        for (int mi = 0; mi < 8; ++mi) {
            std::string s = cur;
            set_u(s, lm.i + 1, MM[mi][0]); set_u(s, lm.j - 1, MM[mi][1]);
            loop_seeds.push_back(std::move(s));
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::INT11 && lm.loop_pos.size() == 2) {
        static const char* MM11[8] = {"GA", "AG", "GG", "UU", "AA", "CC", "AC", "CA"};
        for (int mi = 0; mi < 8; ++mi) {
            std::string s = cur;
            set_u(s, lm.loop_pos[0], MM11[mi][0]); set_u(s, lm.loop_pos[1], MM11[mi][1]);
            loop_seeds.push_back(std::move(s));
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::INT12 && lm.loop_pos.size() == 3) {
        static const char* MM12[6] = {"GA", "AG", "GG", "UU", "AA", "CC"};
        for (int mi = 0; mi < 6; ++mi) {
            for (int side = 0; side < 2; ++side) {
                std::string s = cur;
                int x = side ? (lm.p - 1) : (lm.i + 1);
                int y = side ? (lm.q + 1) : (lm.j - 1);
                set_u(s, x, MM12[mi][0]); set_u(s, y, MM12[mi][1]);
                for (int z : lm.loop_pos) if (z != x && z != y) set_u(s, z, 'A');
                loop_seeds.push_back(std::move(s));
            }
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::INT22 && lm.loop_pos.size() == 4) {
        static const char* MM22[6] = {"GA", "AG", "UU", "GG", "AA", "UG"};
        for (int m1 = 0; m1 < 6; ++m1) {
            for (int m2 = 0; m2 < 6; ++m2) {
                std::string s = cur;
                set_u(s, lm.loop_pos[0], MM22[m1][0]); set_u(s, lm.loop_pos[3], MM22[m1][1]);
                set_u(s, lm.loop_pos[1], MM22[m2][0]); set_u(s, lm.loop_pos[2], MM22[m2][1]);
                loop_seeds.push_back(std::move(s));
            }
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::INTGEN) {
        static const char* MMG[5] = {"GA", "AG", "GG", "UU", "AA"};
        for (int m1 = 0; m1 < 5; ++m1) {
            std::string s = cur;
            set_u(s, lm.i + 1, MMG[m1][0]); set_u(s, lm.j - 1, MMG[m1][1]);
            loop_seeds.push_back(std::move(s));
            std::string s2 = cur;
            set_u(s2, lm.p - 1, MMG[m1][0]); set_u(s2, lm.q + 1, MMG[m1][1]);
            loop_seeds.push_back(std::move(s2));
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::BULGE) {
        // Test C/U (and A/G) inside bulge, and purine/A/C/U on external flanks
        for (char ch : {'C', 'U', 'A', 'G'}) {
            std::string s = cur;
            for (int x : lm.loop_pos) set_u(s, x, ch);
            loop_seeds.push_back(std::move(s));
        }
        for (char bi : {'C', 'U'}) {
            for (char ext : {'G', 'A', 'C', 'U'}) {
                std::string s = cur;
                for (int x : lm.loop_pos) set_u(s, x, bi);
                for (int x : lm.flank_pos) if (x == lm.i - 1 || x == lm.j + 1) set_u(s, x, ext);
                loop_seeds.push_back(std::move(s));
            }
        }
        loop_seeds.push_back(cur);
    } else if (lm.kind == LoopMotif::MULTILOOP) {
        // Flanking A-boosts, G-purine boosts, and anti-extension C/U on single unpaired flanks
        for (char ch : {'A', 'G', 'C', 'U'}) {
            std::string s = cur;
            for (int x : lm.flank_pos) set_u(s, x, ch);
            loop_seeds.push_back(std::move(s));
        }
        // Individual flanking base edits
        for (int x : lm.flank_pos) {
            if (pz.locked[x]) continue;
            for (char ch : {'A', 'G', 'C', 'U'}) {
                if (ch == cur[x]) continue;
                std::string s = cur; s[x] = ch;
                loop_seeds.push_back(std::move(s));
            }
        }
        loop_seeds.push_back(cur);
    }

    // Combine loop seeds with closing pair flips/upgrades (keep bounded!)
    for (size_t si = 0; si < loop_seeds.size(); ++si) {
        const auto& ls = loop_seeds[si];
        push(ls);
        bool do_swap = (si < 6 || si == loop_seeds.size() - 1);
        std::vector<std::string> v_outer;
        closing_variants(ls, lm.i, lm.j, v_outer, do_swap);
        for (const auto& s1 : v_outer) {
            push(s1);
            if (lm.p >= 0 && !pz.locked[lm.p] && !pz.locked[lm.q] && s1[lm.p] != s1[lm.q]) {
                std::string f = s1; std::swap(f[lm.p], f[lm.q]);
                push(f);
            }
        }
        if (lm.p >= 0 && do_swap) {
            std::vector<std::string> v_inner;
            closing_variants(ls, lm.p, lm.q, v_inner, true);
            for (const auto& s2 : v_inner) push(s2);
        }
        if (lm.kind == LoopMotif::MULTILOOP && do_swap) {
            for (size_t ci = 0; ci < std::min<size_t>(4, lm.child_lefts.size()); ++ci) {
                int k = lm.child_lefts[ci];
                std::vector<std::string> v_ch;
                closing_variants(ls, k, g.pt0[k], v_ch, (si == loop_seeds.size() - 1));
                for (const auto& s2 : v_ch) push(s2);
            }
        }
        if (out_cands.size() > 600) break;
    }
}

}  // namespace rnanvil
