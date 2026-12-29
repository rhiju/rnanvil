#pragma once
#include "json_mini.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace rnanvil {

static const std::string PK_OPEN = "([{<abcdefghijklmnopqrstuvwxyz";
static const std::string PK_CLOSE = ")]}>ABCDEFGHIJKLMNOPQRSTUVWXYZ";

inline bool is_pk_char(char c) {
    return c != '.' && c != '(' && c != ')';
}

inline bool is_canonical(char a, char b) {
    return (a == 'A' && b == 'U') || (a == 'U' && b == 'A') ||
           (a == 'G' && b == 'C') || (a == 'C' && b == 'G') ||
           (a == 'G' && b == 'U') || (a == 'U' && b == 'G');
}

inline std::vector<int> pair_table(const std::string& st) {
    int n = static_cast<int>(st.size());
    std::vector<int> pt(n, -1);
    std::vector<std::vector<int>> stacks(PK_OPEN.size());
    for (int j = 0; j < n; ++j) {
        char c = st[j];
        if (c == '.') continue;
        size_t o = PK_OPEN.find(c);
        if (o != std::string::npos) {
            stacks[o].push_back(j);
            continue;
        }
        size_t cl = PK_CLOSE.find(c);
        if (cl != std::string::npos) {
            if (stacks[cl].empty()) throw std::runtime_error("Unbalanced structure: " + st);
            int i = stacks[cl].back();
            stacks[cl].pop_back();
            pt[i] = j;
            pt[j] = i;
            continue;
        }
        throw std::runtime_error(std::string("Bad structure char: ") + c);
    }
    for (const auto& stk : stacks) {
        if (!stk.empty()) throw std::runtime_error("Unbalanced structure (open): " + st);
    }
    return pt;
}

inline std::string brackets_from_pt(const std::vector<int>& pt) {
    int n = static_cast<int>(pt.size());
    std::string out(n, '.');
    std::vector<std::vector<std::pair<int, int>>> levels;
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j <= i) continue;
        bool placed = false;
        for (size_t k = 0; k < PK_OPEN.size(); ++k) {
            if (k == levels.size()) levels.emplace_back();
            bool cross = false;
            for (const auto& p : levels[k]) {
                int a = p.first, b = p.second;
                if ((a < i && i < b && b < j) || (i < a && a < j && j < b)) {
                    cross = true;
                    break;
                }
            }
            if (!cross) {
                levels[k].push_back({i, j});
                out[i] = PK_OPEN[k];
                out[j] = PK_CLOSE[k];
                placed = true;
                break;
            }
        }
        if (!placed) throw std::runtime_error("Too many crossing levels");
    }
    return out;
}

inline int bp_distance(const std::vector<int>& a, const std::vector<int>& b) {
    int d = 0;
    int n = static_cast<int>(a.size());
    for (int i = 0; i < n; ++i) {
        if (a[i] > i && b[i] != a[i]) ++d;
        if (b[i] > i && a[i] != b[i]) ++d;
    }
    return d;
}

struct LoopSite {
    int i = 0, p = 0, j = 0, q = 0;  // 1-based
    bool two_runs = false;            // true iff site splits into exactly 2 consecutive runs (EternaJS Impl dispatch)
    bool valid = false;               // true iff two_runs && i < p && q < j && p < q (can form an interior loop)
};

inline LoopSite parse_site_loop(const std::vector<int>& site) {
    LoopSite ls;
    // Match EternaJS Vienna.ts / eterna-validator site_loop:
    // Impl dispatch whenever site splits into exactly 2 consecutive runs (even if a run has length 1).
    if (site.size() < 2) return ls;
    std::vector<std::vector<int>> runs;
    runs.push_back({site[0]});
    for (size_t k = 1; k < site.size(); ++k) {
        if (site[k] - runs.back().back() == 1) runs.back().push_back(site[k]);
        else runs.push_back({site[k]});
    }
    if (runs.size() != 2) return ls;
    ls.two_runs = true;
    ls.i = runs[0].front() + 1;
    ls.p = runs[0].back() + 1;
    ls.j = runs[1].back() + 1;
    ls.q = runs[1].front() + 1;
    if (ls.i < ls.p && ls.q < ls.j && ls.p < ls.q) ls.valid = true;
    return ls;
}

inline bool has_site(const std::vector<int>& pt, const LoopSite& ls) {
    if (!ls.valid) return false;
    int i = ls.i - 1, p = ls.p - 1, j = ls.j - 1, q = ls.q - 1;
    if (i < 0 || j >= static_cast<int>(pt.size()) || p <= i || q >= j || p >= q) return false;
    if (pt[i] != j || pt[p] != q) return false;
    for (int k = i + 1; k < p; ++k) if (pt[k] >= 0) return false;
    for (int k = q + 1; k < j; ++k) if (pt[k] >= 0) return false;
    return true;
}

struct StateSpec {
    std::string type;  // single, aptamer, pseudoknot
    std::string target;
    std::vector<int> target_pt;
    std::vector<int> site_raw;
    LoopSite loop;
    int bonus_signed_centikcal = 0;  // negative when stabilizing, e.g. -486
    int bonus_pos = 0;               // positive int truncated toward zero, e.g. 486
    int fold_version = 1;
    double concentration = 10000.0;
    bool has_pk = false;

    // EternaJS Impl path: fold_version >= 2 and binding site splits into exactly 2 consecutive runs.
    bool uses_loop_site() const {
        return type == "aptamer" && fold_version >= 2 && loop.two_runs;
    }
    // EternaJS legacy foldSequenceWithBindingSiteOld path: fold_version < 2 or site is not 2 runs.
    bool uses_old_site() const {
        return type == "aptamer" && !uses_loop_site();
    }
};

inline bool has_old_site(const std::vector<int>& pt, const StateSpec& st) {
    int n = static_cast<int>(pt.size());
    for (int b : st.site_raw) {
        if (b < 0 || b >= n) continue;
        if (st.target_pt[b] != pt[b]) return false;
    }
    return true;
}

inline double old_site_bonus_kcal(const StateSpec& st) {
    if (st.concentration <= 0.0) return 0.0;
    return -0.6 * std::log(st.concentration / 3.0);
}

// Positive bonus magnitude (kcal/mol) subtracted from plain energy for structure pt in state st.
inline double state_bonus_mag(const std::vector<int>& pt, const StateSpec& st) {
    if (st.uses_loop_site()) {
        return (st.loop.valid && has_site(pt, st.loop)) ? (st.bonus_pos * 0.01) : 0.0;
    }
    if (st.uses_old_site()) {
        return has_old_site(pt, st) ? (-old_site_bonus_kcal(st)) : 0.0;
    }
    return 0.0;
}

struct ConstraintSpec {
    std::vector<int> shape_states;
    int max_gc = -1;
    int min_gc = 0;
    int min_gu = 0;
    int max_gu = -1;
    int min_au = 0;
    int max_au = -1;
    int min_pairs = 0;
    int max_pairs = -1;
    int max_consec[4] = {0, 0, 0, 0};  // A,C,G,U; 0=none, else run length MUST be < val
    bool req_pseudoknot = false;
    bool parse_ok = true;
    std::string parse_err;
};

struct Puzzle {
    std::string id;
    std::string title;
    std::string folder;  // Vienna, Vienna2, EternaFold, EternaFoldThreshknot, LinearFoldE, NuPACK
    std::string structure;
    std::string constraints_raw;
    std::string locks;
    std::string begin_seq;
    std::vector<bool> locked;
    std::vector<StateSpec> states;
    ConstraintSpec con;
    int n = 0;
    int n_pairs_0 = 0;
    int n_lone_pairs = 0;
    bool has_lone = false;
    bool valid = true;
    std::string err;

    bool has_any_lock() const {
        for (bool b : locked) if (b) return true;
        return false;
    }
    bool is_state_required(int k) const {
        for (int s : con.shape_states) if (s == k) return true;
        return false;
    }
};

inline ConstraintSpec parse_constraints(const std::string& raw, int n_states) {
    ConstraintSpec c;
    std::vector<std::string> toks;
    std::stringstream ss(raw);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        size_t a = tok.find_first_not_of(" \t\r\n");
        if (a == std::string::npos) continue;
        size_t b = tok.find_last_not_of(" \t\r\n");
        toks.push_back(tok.substr(a, b - a + 1));
    }
    if (toks.size() % 2 != 0) {
        c.parse_ok = false;
        c.parse_err = "Odd constraint token count: " + raw;
        return c;
    }
    bool any_non_shape = false;
    for (size_t i = 0; i < toks.size(); i += 2) {
        const std::string& k = toks[i];
        const std::string& vstr = toks[i + 1];
        if (k == "PSEUDOKNOT") {
            int val = 1;
            try {
                size_t pos = 0;
                val = std::stoi(vstr, &pos);
                if (pos != vstr.size()) throw std::runtime_error("float");
            } catch (...) {
                c.parse_ok = false;
                c.parse_err = "bad value '" + vstr + "' for " + k;
                return c;
            }
            if (val > 0) c.req_pseudoknot = true;
            any_non_shape = true;
            continue;
        }
        int val = 0;
        try {
            size_t pos = 0;
            val = std::stoi(vstr, &pos);
            if (pos != vstr.size()) throw std::runtime_error("non-int");
        } catch (...) {
            c.parse_ok = false;
            c.parse_err = "bad value '" + vstr + "' for " + k;
            return c;
        }
        if (k == "SHAPE") {
            if (val >= 0 && val < n_states) {
                if (std::find(c.shape_states.begin(), c.shape_states.end(), val) == c.shape_states.end())
                    c.shape_states.push_back(val);
            }
        } else {
            any_non_shape = true;
            if (k == "GC") c.max_gc = (c.max_gc < 0) ? val : std::min(c.max_gc, val);
            else if (k == "GCMIN") c.min_gc = std::max(c.min_gc, val);
            else if (k == "GU") c.min_gu = std::max(c.min_gu, val);
            else if (k == "GUMAX") c.max_gu = (c.max_gu < 0) ? val : std::min(c.max_gu, val);
            else if (k == "AU") c.min_au = std::max(c.min_au, val);
            else if (k == "AUMAX") c.max_au = (c.max_au < 0) ? val : std::min(c.max_au, val);
            else if (k == "PAIRS") c.min_pairs = std::max(c.min_pairs, val);
            else if (k == "CONSECUTIVE_A") c.max_consec[0] = (c.max_consec[0] == 0) ? val : std::min(c.max_consec[0], val);
            else if (k == "CONSECUTIVE_C") c.max_consec[1] = (c.max_consec[1] == 0) ? val : std::min(c.max_consec[1], val);
            else if (k == "CONSECUTIVE_G") c.max_consec[2] = (c.max_consec[2] == 0) ? val : std::min(c.max_consec[2], val);
            else if (k == "CONSECUTIVE_U") c.max_consec[3] = (c.max_consec[3] == 0) ? val : std::min(c.max_consec[3], val);
            else {
                c.parse_ok = false;
                c.parse_err = "unknown constraint " + k;
                return c;
            }
        }
    }
    if (c.shape_states.empty() && !any_non_shape) {
        for (int k = 0; k < n_states; ++k) c.shape_states.push_back(k);
    }
    return c;
}

inline Puzzle build_puzzle(const std::string& id, const std::string& title, const std::string& folder,
                           const std::string& structure, const std::string& constraints_raw,
                           const std::string& locks_raw, const std::string& begin_raw,
                           const std::string& states_json) {
    Puzzle pz;
    pz.id = id;
    pz.title = title;
    pz.folder = (folder == "Vienna1") ? "Vienna" : folder;
    pz.structure = structure;
    pz.constraints_raw = constraints_raw;
    pz.n = static_cast<int>(structure.size());
    if (pz.n == 0) {
        pz.valid = false;
        pz.err = "empty structure";
        return pz;
    }
    pz.locks = (static_cast<int>(locks_raw.size()) == pz.n) ? locks_raw : std::string(pz.n, 'o');
    pz.begin_seq = (static_cast<int>(begin_raw.size()) == pz.n) ? begin_raw : std::string(pz.n, 'A');
    for (char& ch : pz.begin_seq) {
        ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        if (ch == 'T') ch = 'U';
    }
    pz.locked.assign(pz.n, false);
    for (int i = 0; i < pz.n; ++i) {
        if (pz.locks[i] == 'x') pz.locked[i] = true;
    }

    try {
        if (!states_json.empty()) {
            Json j = parse_json(states_json);
            if (j.is_arr() && !j.arr.empty()) {
                for (const auto& stj : j.arr) {
                    StateSpec st;
                    st.type = stj.get_str("type", "single");
                    st.target = stj.get_str("secstruct", structure);
                    if (static_cast<int>(st.target.size()) != pz.n) {
                        pz.valid = false;
                        pz.err = "state length mismatch";
                        return pz;
                    }
                    st.target_pt = pair_table(st.target);
                    for (char c : st.target) if (is_pk_char(c)) { st.has_pk = true; break; }
                    if (st.type == "aptamer") {
                        st.fold_version = stj.get_int("fold_version", 1);
                        st.concentration = stj.get_num("concentration", 10000.0);
                        double sb = -0.6 * std::log(st.concentration / 3.0) * 100.0;
                        st.bonus_pos = static_cast<int>(-sb);  // truncates toward zero: 486
                        st.bonus_signed_centikcal = -st.bonus_pos;
                        if (stj.has("site") && stj.get("site").is_arr()) {
                            for (const auto& x : stj.get("site").arr) {
                                st.site_raw.push_back(static_cast<int>(std::llround(x.num)));
                            }
                        }
                        if (st.fold_version >= 2) st.loop = parse_site_loop(st.site_raw);
                    }
                    pz.states.push_back(std::move(st));
                }
            }
        }
        if (pz.states.empty()) {
            StateSpec st;
            st.type = "single";
            st.target = structure;
            st.target_pt = pair_table(structure);
            for (char c : structure) if (is_pk_char(c)) { st.has_pk = true; st.type = "pseudoknot"; break; }
            pz.states.push_back(std::move(st));
        }
    } catch (const std::exception& e) {
        pz.valid = false;
        pz.err = std::string("parse error: ") + e.what();
        return pz;
    }

    pz.con = parse_constraints(constraints_raw, static_cast<int>(pz.states.size()));
    if (!pz.con.parse_ok) {
        pz.valid = false;
        pz.err = pz.con.parse_err;
        return pz;
    }
    const auto& pt0 = pz.states[0].target_pt;
    for (int i = 0; i < pz.n; ++i) {
        int j = pt0[i];
        if (j > i) {
            ++pz.n_pairs_0;
            if (!pz.states[0].has_pk) {
                bool in_ok = (i + 1 < pz.n && j - 1 >= 0 && pt0[i + 1] == j - 1);
                bool out_ok = (i - 1 >= 0 && j + 1 < pz.n && pt0[i - 1] == j + 1);
                if (!in_ok && !out_ok) ++pz.n_lone_pairs;
            }
        }
    }
    pz.has_lone = (pz.n_lone_pairs > 0);
    return pz;
}

inline std::vector<std::vector<std::string>> parse_csv_rfc4180(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open CSV: " + path);
    std::string data((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::vector<std::vector<std::string>> rows;
    std::vector<std::string> row;
    std::string field;
    bool in_q = false;
    for (size_t i = 0; i < data.size(); ++i) {
        char c = data[i];
        if (in_q) {
            if (c == '"') {
                if (i + 1 < data.size() && data[i + 1] == '"') {
                    field.push_back('"');
                    ++i;
                } else {
                    in_q = false;
                }
            } else {
                field.push_back(c);
            }
        } else {
            if (c == '"') {
                in_q = true;
            } else if (c == ',') {
                row.push_back(std::move(field));
                field.clear();
            } else if (c == '\n' || c == '\r') {
                if (c == '\r' && i + 1 < data.size() && data[i + 1] == '\n') ++i;
                row.push_back(std::move(field));
                field.clear();
                if (!(row.size() == 1 && row[0].empty())) rows.push_back(std::move(row));
                row.clear();
            } else {
                field.push_back(c);
            }
        }
    }
    if (!field.empty() || !row.empty()) {
        row.push_back(std::move(field));
        if (!(row.size() == 1 && row[0].empty())) rows.push_back(std::move(row));
    }
    return rows;
}

inline std::vector<Puzzle> load_puzzles_csv(const std::string& path) {
    auto rows = parse_csv_rfc4180(path);
    if (rows.empty()) return {};
    std::map<std::string, int> col;
    for (size_t i = 0; i < rows[0].size(); ++i) col[rows[0][i]] = static_cast<int>(i);
    auto get = [&](const std::vector<std::string>& r, const std::string& name) -> std::string {
        auto it = col.find(name);
        if (it == col.end() || it->second >= static_cast<int>(r.size())) return "";
        return r[it->second];
    };
    std::vector<Puzzle> out;
    for (size_t i = 1; i < rows.size(); ++i) {
        const auto& r = rows[i];
        std::string id = get(r, "puzzle_id");
        if (id.empty()) id = get(r, "id");
        if (id.empty()) continue;
        out.push_back(build_puzzle(
            id, get(r, "title"), get(r, "folder"), get(r, "structure"),
            get(r, "constraints"), get(r, "locks"), get(r, "begin_sequence"), get(r, "states")
        ));
    }
    return out;
}

}  // namespace rnanvil
