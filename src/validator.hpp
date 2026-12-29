#pragma once
#include "puzzle.hpp"
#include <algorithm>
#include <string>
#include <vector>

namespace rnanvil {

inline int base_code(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'U': return 3;
        default: return -1;
    }
}

inline char code_base(int c) {
    static const char B[5] = "ACGU";
    return (c >= 0 && c < 4) ? B[c] : 'N';
}

inline int pair_kind(char a, char b) {
    // 0=GC/CG, 1=AU/UA, 2=GU/UG, -1=non-canonical
    if ((a == 'G' && b == 'C') || (a == 'C' && b == 'G')) return 0;
    if ((a == 'A' && b == 'U') || (a == 'U' && b == 'A')) return 1;
    if ((a == 'G' && b == 'U') || (a == 'U' && b == 'G')) return 2;
    return -1;
}

inline void count_pairs(const std::string& seq, const std::vector<int>& pt, int& gc, int& au, int& gu) {
    gc = au = gu = 0;
    int n = static_cast<int>(pt.size());
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j > i) {
            int k = pair_kind(seq[i], seq[j]);
            if (k == 0) ++gc;
            else if (k == 1) ++au;
            else if (k == 2) ++gu;
        }
    }
}

inline bool has_crossing(const std::vector<int>& pt) {
    int n = static_cast<int>(pt.size());
    std::vector<std::pair<int, int>> ps;
    for (int i = 0; i < n; ++i) if (pt[i] > i) ps.push_back({i, pt[i]});
    for (size_t a = 0; a < ps.size(); ++a) {
        for (size_t b = a + 1; b < ps.size(); ++b) {
            if (ps[a].first < ps[b].first && ps[b].first < ps[a].second && ps[a].second < ps[b].second)
                return true;
        }
    }
    return false;
}

inline bool check_consec_ok(const std::string& seq, const int max_consec[4], int* viol_out = nullptr) {
    int viol = 0;
    int cur_c = -1, cur_len = 0;
    for (char ch : seq) {
        int c = base_code(ch);
        if (c == cur_c) ++cur_len;
        else { cur_c = c; cur_len = 1; }
        if (c >= 0 && max_consec[c] > 0 && cur_len >= max_consec[c]) {
            viol += 1;
        }
    }
    if (viol_out) *viol_out = viol;
    return viol == 0;
}

// O(max_consec) = O(1) incremental CONSECUTIVE_* violation check around a single position `pos`.
// Counts violations within maximal homopolymer runs touching `pos` (matches check_consec_ok exactly).
inline int consec_viol_at(const std::string& seq, int pos, const int max_consec[4]) {
    int n = static_cast<int>(seq.size());
    if (pos < 0 || pos >= n) return 0;
    int c = base_code(seq[pos]);
    if (c < 0 || max_consec[c] <= 0) return 0;
    char ch = seq[pos];
    int l = pos, r = pos;
    while (l > 0 && seq[l - 1] == ch) --l;
    while (r + 1 < n && seq[r + 1] == ch) ++r;
    int len = r - l + 1;
    return (len >= max_consec[c]) ? (len - max_consec[c] + 1) : 0;
}

// Exact O(1) check whether placing `ch` at `pos` creates a CONSECUTIVE_* violation (assuming neighbors are checked).
inline bool consec_ok_at(const std::string& seq, int pos, const int max_consec[4]) {
    int n = static_cast<int>(seq.size());
    if (pos < 0 || pos >= n) return true;
    int c = base_code(seq[pos]);
    if (c < 0 || max_consec[c] <= 0) return true;
    int lim = max_consec[c];
    char ch = seq[pos];
    int cnt = 1;
    for (int l = pos - 1; l >= 0 && seq[l] == ch && cnt < lim; --l) ++cnt;
    for (int r = pos + 1; r < n && seq[r] == ch && cnt < lim; ++r) ++cnt;
    return cnt < lim;
}

// Exact O(1) check whether mutating any subset of positions `pos_list[0..k)` creates a CONSECUTIVE_* violation.
// Valid when the base sequence before mutation had 0 consecutive violations.
inline bool consec_ok_positions(const std::string& seq, const int* pos_list, int k, const int max_consec[4]) {
    for (int i = 0; i < k; ++i) {
        if (!consec_ok_at(seq, pos_list[i], max_consec)) return false;
    }
    return true;
}

// Exact O(1) violation count within the maximal runs touched by `pos_list[0..k)` (deduplicating merged runs).
inline int consec_viol_positions(const std::string& seq, const int* pos_list, int k, const int max_consec[4]) {
    int n = static_cast<int>(seq.size());
    int total = 0;
    int seen_l[16];
    int n_seen = 0;
    for (int i = 0; i < k; ++i) {
        int pos = pos_list[i];
        if (pos < 0 || pos >= n) continue;
        int c = base_code(seq[pos]);
        if (c < 0 || max_consec[c] <= 0) continue;
        char ch = seq[pos];
        int l = pos, r = pos;
        while (l > 0 && seq[l - 1] == ch) --l;
        bool dup = false;
        for (int s = 0; s < n_seen; ++s) if (seen_l[s] == l) { dup = true; break; }
        if (dup) continue;
        if (n_seen < 16) seen_l[n_seen++] = l;
        while (r + 1 < n && seq[r + 1] == ch) ++r;
        int len = r - l + 1;
        if (len >= max_consec[c]) total += (len - max_consec[c] + 1);
    }
    return total;
}

// Exact O(1) violation delta for mutating a single base seq[pos] -> new_ch (without permanently mutating seq).
inline int consec_delta_1(std::string& seq, int pos, char new_ch, const int max_consec[4]) {
    char old_ch = seq[pos];
    if (old_ch == new_ch) return 0;
    int ps[3] = {pos - 1, pos, pos + 1};
    int before = consec_viol_positions(seq, ps, 3, max_consec);
    seq[pos] = new_ch;
    int after = consec_viol_positions(seq, ps, 3, max_consec);
    seq[pos] = old_ch;
    return after - before;
}

// Exact O(1) violation delta for mutating up to 4 positions (e.g., 1-pair or 2-pair edit) already applied to `seq`
// relative to `bak` (before mutation), checking each modified index plus its immediate +/-1 neighbors.
inline int consec_delta_multi(const std::string& before_seq, const std::string& after_seq,
                              const int* pos_list, int k, const int max_consec[4]) {
    int n = static_cast<int>(after_seq.size());
    int ext[16];
    int ne = 0;
    for (int i = 0; i < k && ne + 3 <= 16; ++i) {
        int p = pos_list[i];
        if (p - 1 >= 0) ext[ne++] = p - 1;
        ext[ne++] = p;
        if (p + 1 < n) ext[ne++] = p + 1;
    }
    // If more than 5 mutated positions, fall back to full scan
    if (k > 5) {
        int v0 = 0, v1 = 0;
        check_consec_ok(before_seq, max_consec, &v0);
        check_consec_ok(after_seq, max_consec, &v1);
        return v1 - v0;
    }
    return consec_viol_positions(after_seq, ext, ne, max_consec)
         - consec_viol_positions(before_seq, ext, ne, max_consec);
}

// Incremental O(1) CONSECUTIVE_* violation tracker for tight loops (e.g. SA / opening optimization).
struct ConsecTracker {
    int max_consec[4] = {0, 0, 0, 0};
    bool active = false;
    int viol = 0;

    void init(const std::string& seq, const int mc[4]) {
        active = false;
        for (int b = 0; b < 4; ++b) { max_consec[b] = mc[b]; if (mc[b] > 0) active = true; }
        viol = 0;
        if (active) check_consec_ok(seq, max_consec, &viol);
    }

    // Check if mutating seq[pos] -> new_ch stays feasible (viol <= max_viol) in O(1)
    inline bool ok_after_1(std::string& seq, int pos, char new_ch) const {
        if (!active) return true;
        char old_ch = seq[pos];
        if (old_ch == new_ch) return viol == 0;
        if (viol == 0) {
            seq[pos] = new_ch;
            bool ok = consec_ok_at(seq, pos, max_consec);
            seq[pos] = old_ch;
            return ok;
        }
        return (viol + consec_delta_1(seq, pos, new_ch, max_consec)) == 0;
    }

    inline int delta_after_1(std::string& seq, int pos, char new_ch) const {
        if (!active) return 0;
        return consec_delta_1(seq, pos, new_ch, max_consec);
    }

    inline void apply_1(std::string& seq, int pos, char new_ch) {
        if (!active) { seq[pos] = new_ch; return; }
        int d = consec_delta_1(seq, pos, new_ch, max_consec);
        seq[pos] = new_ch;
        viol += d;
    }

    inline int delta_positions(const std::string& before_seq, const std::string& after_seq,
                               const int* pos_list, int k) const {
        if (!active) return 0;
        return consec_delta_multi(before_seq, after_seq, pos_list, k, max_consec);
    }
};

inline int constraint_violation_count(const Puzzle& pz, const std::string& seq, const std::vector<int>& pred0_pt) {
    int v = 0;
    int gc = 0, au = 0, gu = 0;
    count_pairs(seq, pred0_pt, gc, au, gu);
    const auto& c = pz.con;
    if (c.max_gc >= 0 && gc > c.max_gc) v += (gc - c.max_gc);
    if (c.min_gc > 0 && gc < c.min_gc) v += (c.min_gc - gc);
    if (c.min_gu > 0 && gu < c.min_gu) v += (c.min_gu - gu);
    if (c.max_gu >= 0 && gu > c.max_gu) v += (gu - c.max_gu);
    if (c.min_au > 0 && au < c.min_au) v += (c.min_au - au);
    if (c.max_au >= 0 && au > c.max_au) v += (au - c.max_au);
    if (c.min_pairs > 0 && (gc + au + gu) < c.min_pairs) v += (c.min_pairs - (gc + au + gu));
    int cv = 0;
    check_consec_ok(seq, c.max_consec, &cv);
    v += cv;
    if (c.req_pseudoknot && !has_crossing(pred0_pt)) v += 1;
    return v;
}

inline std::vector<std::string> check_failures(const Puzzle& pz, const std::string& seq,
                                               const std::vector<std::string>& preds) {
    std::vector<std::string> reasons;
    if (static_cast<int>(seq.size()) != pz.n) {
        reasons.push_back("length mismatch");
        return reasons;
    }
    for (int i = 0; i < pz.n; ++i) {
        if (base_code(seq[i]) < 0) {
            reasons.push_back("bad base");
            return reasons;
        }
        if (pz.locked[i] && seq[i] != pz.begin_seq[i]) {
            reasons.push_back("lock violation at " + std::to_string(i + 1));
            break;
        }
    }
    if (preds.size() != pz.states.size()) {
        reasons.push_back("state count mismatch");
        return reasons;
    }
    std::vector<int> pt0;
    for (size_t k = 0; k < preds.size(); ++k) {
        std::vector<int> ppt;
        try {
            ppt = pair_table(preds[k]);
        } catch (const std::exception& e) {
            reasons.push_back("invalid pred struct state " + std::to_string(k));
            continue;
        }
        if (k == 0) pt0 = ppt;
        if (pz.is_state_required(static_cast<int>(k))) {
            if (bp_distance(pz.states[k].target_pt, ppt) != 0) {
                reasons.push_back("SHAPE," + std::to_string(k) + ": pred != target");
            }
        }
    }
    if (!pt0.empty()) {
        int gc = 0, au = 0, gu = 0;
        count_pairs(seq, pt0, gc, au, gu);
        const auto& c = pz.con;
        if (c.max_gc >= 0 && gc > c.max_gc) reasons.push_back("GC: " + std::to_string(gc) + " > " + std::to_string(c.max_gc));
        if (c.min_gc > 0 && gc < c.min_gc) reasons.push_back("GCMIN: " + std::to_string(gc) + " < " + std::to_string(c.min_gc));
        if (c.min_gu > 0 && gu < c.min_gu) reasons.push_back("GU: " + std::to_string(gu) + " < " + std::to_string(c.min_gu));
        if (c.max_gu >= 0 && gu > c.max_gu) reasons.push_back("GUMAX: " + std::to_string(gu) + " > " + std::to_string(c.max_gu));
        if (c.min_au > 0 && au < c.min_au) reasons.push_back("AU: " + std::to_string(au) + " < " + std::to_string(c.min_au));
        if (c.max_au >= 0 && au > c.max_au) reasons.push_back("AUMAX: " + std::to_string(au) + " > " + std::to_string(c.max_au));
        if (c.min_pairs > 0 && (gc + au + gu) < c.min_pairs) reasons.push_back("PAIRS");
        for (int b = 0; b < 4; ++b) {
            if (c.max_consec[b] > 0) {
                char bc = code_base(b);
                int run = 0;
                for (char ch : seq) {
                    run = (ch == bc) ? run + 1 : 0;
                    if (run >= c.max_consec[b]) {
                        reasons.push_back(std::string("CONSECUTIVE_") + bc);
                        break;
                    }
                }
            }
        }
        if (c.req_pseudoknot && !has_crossing(pt0)) reasons.push_back("PSEUDOKNOT");
    }
    return reasons;
}

inline std::vector<int> threshknot_pt(const std::vector<std::tuple<int, int, double>>& bpps,
                                      int n, double theta = 0.15, int max_iterations = 3, int min_len_helix = 2) {
    // 1-based bpps -> 0-based partner table, exact port of EternaJS / _eterna_validator.threshknot
    std::vector<std::pair<int, int>> chosen;
    std::vector<char> used(n + 1, 0);
    std::vector<double> pmax(n + 1, 0.0);
    int iteration = 0, added = 1;
    while (added && iteration <= max_iterations) {
        std::fill(pmax.begin(), pmax.end(), 0.0);
        for (const auto& t : bpps) {
            int i = std::get<0>(t), j = std::get<1>(t);
            double p = std::get<2>(t);
            if (!used[i] && !used[j]) {
                if (p > pmax[i]) pmax[i] = p;
                if (p > pmax[j]) pmax[j] = p;
            }
        }
        std::vector<std::pair<int, int>> current;
        for (const auto& t : bpps) {
            int i = std::get<0>(t), j = std::get<1>(t);
            double p = std::get<2>(t);
            if (!used[i] && !used[j] && p == pmax[i] && p == pmax[j] && p > theta) {
                current.push_back({i, j});
            }
        }
        added = static_cast<int>(current.size());
        ++iteration;
        if (!(added && iteration > max_iterations)) {
            for (const auto& bp : current) {
                chosen.push_back(bp);
                used[bp.first] = 1;
                used[bp.second] = 1;
            }
        }
    }
    std::vector<int> pt(n, -1);
    for (const auto& bp : chosen) {
        pt[bp.first - 1] = bp.second - 1;
        pt[bp.second - 1] = bp.first - 1;
    }
    if (min_len_helix < 2) return pt;
    std::vector<int> out(n, -1);
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j <= i) continue;
        bool stacked = (i > 0 && j + 1 < n && pt[i - 1] == j + 1) ||
                       (j - 1 > i + 1 && pt[i + 1] == j - 1);
        if (stacked) {
            out[i] = j;
            out[j] = i;
        }
    }
    return out;
}

}  // namespace rnanvil
