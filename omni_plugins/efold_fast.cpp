// Fast, thread-safe, fork-safe C ABI wrapper around live rnanvil/src/engine_efold.hpp
// Compiled as libefold_fast.so with -O3 -std=c++17 -mavx2 -mfma -fPIC -shared (ZMM=0).
//
// Score convention: raw EternaFold log-odds score (HIGHER = more stable).
// Python callers wrapping core._vienna negate to energy = -score (LOWER = more stable).

#include "engine_efold.hpp"
#include "puzzle.hpp"
#include "validator.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>
#include <random>
#include <string>
#include <tuple>
#include <vector>

namespace {

std::mutex g_init_mu;
rnanvil::EternaFoldParams g_ef;

thread_local rnanvil::EternaFoldParams::ViterbiWS t_vws32;
thread_local rnanvil::EternaFoldParams::ViterbiWS64 t_vws64;
thread_local rnanvil::EternaFoldParams::PFWS<float> t_pf32;
thread_local rnanvil::EternaFoldParams::PFWS<double> t_pf64;
thread_local std::vector<int> t_x;
thread_local std::vector<int> t_tid;
thread_local std::vector<int> t_pt;
thread_local std::vector<std::tuple<int, int, double>> t_hits;

inline int encode_seq(const char* seq, int n, std::vector<int>& x) {
    if (static_cast<int>(x.size()) < n + 2) x.resize(n + 2);
    x[0] = 4;
    x[n + 1] = 4;
    for (int i = 0; i < n; ++i) {
        int c = rnanvil::base_code(seq[i]);
        if (c < 0) {
            if (seq[i] == 'a') c = 0;
            else if (seq[i] == 'c') c = 1;
            else if (seq[i] == 'g') c = 2;
            else if (seq[i] == 'u' || seq[i] == 't' || seq[i] == 'T') c = 3;
            else c = 4;
        }
        x[i + 1] = c;
    }
    return n;
}

inline std::string norm_seq(const char* seq) {
    std::string s(seq ? seq : "");
    for (char& ch : s) {
        if (ch >= 'a' && ch <= 'z') ch = static_cast<char>(ch - 'a' + 'A');
        if (ch == 'T') ch = 'U';
    }
    return s;
}

inline bool parse_dotbracket_fast(const char* st, int n, std::vector<int>& pt) {
    pt.assign(n, -1);
    std::vector<int> stk;
    stk.reserve(n / 2 + 1);
    for (int j = 0; j < n; ++j) {
        char c = st[j];
        if (c == '.') continue;
        if (c == '(') {
            stk.push_back(j);
        } else if (c == ')') {
            if (stk.empty()) return false;
            int i = stk.back();
            stk.pop_back();
            pt[i] = j;
            pt[j] = i;
        } else {
            return false;
        }
    }
    return stk.empty();
}

inline void write_brackets(const std::vector<int>& pt, char* out_struct) {
    int n = static_cast<int>(pt.size());
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j < 0) out_struct[i] = '.';
        else if (j > i) out_struct[i] = '(';
        else out_struct[i] = ')';
    }
    out_struct[n] = '\0';
}

inline bool is_canon_code(int a, int b) {
    return (a >= 0 && a < 4 && b >= 0 && b < 4 && g_ef.legal[a][b]);
}

inline double single_extra(const int* x, int i, int j, int a, int b) {
    if (a + b == 1) return g_ef.bul[x[a ? i + 1 : j - 1]];
    if (a == 1 && b == 1) return g_ef.in11[x[i + 1]][x[j - 1]];
    return 0.0;
}

}  // namespace

extern "C" {

int ef_init(const char* params_path, const char* contrafold_bin) {
    std::lock_guard<std::mutex> lk(g_init_mu);
    if (!params_path || !params_path[0]) return -1;
    std::string cf = (contrafold_bin && contrafold_bin[0]) ? std::string(contrafold_bin) : "";
    bool ok = g_ef.load(params_path, cf);
    return ok ? 0 : -1;
}

int ef_is_loaded(void) {
    return g_ef.loaded ? 1 : 0;
}

double ef_viterbi_fold(const char* seq, char* out_struct) {
    if (!g_ef.loaded || !seq) return -1e30;
    std::string s = norm_seq(seq);
    double sc = g_ef.viterbi_fold(s, t_pt, t_vws32);
    if (out_struct) write_brackets(t_pt, out_struct);
    return sc;
}

double ef_viterbi_fold_exact(const char* seq, char* out_struct) {
    if (!g_ef.loaded || !seq) return -1e30;
    std::string s = norm_seq(seq);
    double sc = g_ef.viterbi_fold_exact(s, t_pt, t_vws64);
    if (out_struct) write_brackets(t_pt, out_struct);
    return sc;
}

double ef_target_score(const char* seq, const char* structure) {
    if (!g_ef.loaded || !seq || !structure) return -1e30;
    std::string s = norm_seq(seq);
    int n = static_cast<int>(s.size());
    if (static_cast<int>(std::strlen(structure)) != n) return -1e30;
    if (!parse_dotbracket_fast(structure, n, t_pt)) return -1e30;
    return g_ef.target_score_ws(s, t_pt, t_x, t_tid);
}

// Kinds: 0=external, 1=stack, 2=interior(incl. bulge), 3=hairpin, 4=multi
// Closing/inner pairs are 0-based (ci, cj), (ii, ij), or (-1, -1) when absent.
// Exact decomposition: sum(out_scores[0..n_terms)) == ef_target_score(seq, structure).
// Returns total n_terms (may exceed max_terms if caller needs to resize), or -1 on error.
int ef_loop_scores(const char* seq, const char* structure,
                   int* out_kinds, int* out_ci, int* out_cj,
                   int* out_ii, int* out_ij, double* out_scores, int max_terms) {
    if (!g_ef.loaded || !seq || !structure) return -1;
    std::string s = norm_seq(seq);
    int n = static_cast<int>(s.size());
    if (static_cast<int>(std::strlen(structure)) != n) return -1;
    if (!parse_dotbracket_fast(structure, n, t_pt)) return -1;

    encode_seq(s.c_str(), n, t_x);
    if (static_cast<int>(t_tid.size()) < n + 2) t_tid.resize(n + 2);
    t_tid[0] = 0;
    t_tid[n + 1] = 0;
    for (int i = 0; i < n; ++i) t_tid[i + 1] = (t_pt[i] >= 0) ? (t_pt[i] + 1) : 0;

    const int* x = t_x.data();
    const int* tid = t_tid.data();
    const int hp_cap = static_cast<int>(g_ef.hp.size()) - 1;
    int count = 0;

    auto emit = [&](int kind, int ci, int cj, int ii, int ij, double sc) {
        if (count < max_terms) {
            out_kinds[count] = kind;
            out_ci[count] = ci;
            out_cj[count] = cj;
            out_ii[count] = ii;
            out_ij[count] = ij;
            out_scores[count] = sc;
        }
        ++count;
    };

    auto rec = [&](auto&& self, int i, int j, bool outside) -> void {
        double bp_v = outside ? 0.0 : g_ef.bp[x[i]][x[j]];
        int cnt = 0, k = 0, g = 0;
        for (int h = i + 1; h < j;) {
            if (!tid[h]) { ++h; ++g; continue; }
            ++cnt; k = h; h = tid[h] + 1;
        }
        if (!outside && cnt == 0) {
            double sc = bp_v + g_ef.v64_B[x[i]][x[j]][x[i + 1]][x[j - 1]] + g_ef.hp[std::min(j - i - 1, hp_cap)];
            emit(3, i - 1, j - 1, -1, -1, sc);
            return;
        }
        if (!outside && cnt == 1) {
            int tk = tid[k];
            int a = k - i - 1, b = j - tk - 1;
            if (a == 0 && b == 0) {
                double sc = bp_v + g_ef.stack[x[i]][x[j]][x[i + 1]][x[j - 1]];
                emit(1, i - 1, j - 1, k - 1, tk - 1, sc);
            } else {
                double sc = bp_v + g_ef.v64_B[x[i]][x[j]][x[i + 1]][x[j - 1]]
                                 + g_ef.v64_B[x[tk]][x[k]][x[tk + 1]][x[k - 1]]
                                 + g_ef.sl[a][b] + single_extra(x, i, j, a, b);
                emit(2, i - 1, j - 1, k - 1, tk - 1, sc);
            }
            self(self, k, tk, false);
            return;
        }
        double v = bp_v;
        if (outside) v += g * g_ef.eu;
        else v += g_ef.mb + g_ef.mp + g_ef.v64_A[x[i]][x[j]][x[i + 1]][x[j - 1]] + g * g_ef.mu;
        for (int h = i + 1; h < j;) {
            if (!tid[h]) { ++h; continue; }
            int th = tid[h];
            v += g_ef.v64_A[x[th]][x[h]][x[th + 1]][x[h - 1]] + (outside ? g_ef.ep : g_ef.mp);
            h = th + 1;
        }
        if (outside) emit(0, -1, -1, -1, -1, v);
        else emit(4, i - 1, j - 1, -1, -1, v);

        for (int h = i + 1; h < j;) {
            if (!tid[h]) { ++h; continue; }
            int th = tid[h];
            self(self, h, th, false);
            h = th + 1;
        }
    };

    rec(rec, 0, n + 1, true);
    return count;
}

// Fast native inside-outside partition function (uses scaled float32 when safe, exact double + log fallback).
// out_i / out_j are 1-based inclusive pair indices. Returns total number of hits >= cutoff.
int ef_posteriors(const char* seq, double cutoff,
                  int* out_i, int* out_j, double* out_p, int max_hits, double* out_logZ) {
    if (!g_ef.loaded || !seq) return -1;
    std::string s = norm_seq(seq);
    int n = static_cast<int>(s.size());
    double lz = -1.0;
    if (n <= 1480) {
        lz = g_ef.posteriors_impl<float>(s, t_hits, t_pf32, cutoff);
    }
    if (lz < 0.0 && n >= 5) {
        lz = g_ef.posteriors_impl<double>(s, t_hits, t_pf64, cutoff);
    }
    if (out_logZ) *out_logZ = (n < 5) ? (g_ef.eu * n) : lz;
    int total = static_cast<int>(t_hits.size());
    int copy_n = std::min(total, max_hits);
    for (int idx = 0; idx < copy_n; ++idx) {
        out_i[idx] = std::get<0>(t_hits[idx]);
        out_j[idx] = std::get<1>(t_hits[idx]);
        out_p[idx] = std::get<2>(t_hits[idx]);
    }
    return total;
}

// Exact external contrafold binary verification (0.00% drift vs check_design.py).
int ef_contrafold_viterbi(const char* seq, char* out_struct) {
    if (!g_ef.loaded || !seq || !out_struct) return -1;
    std::string s = norm_seq(seq);
    std::string st;
    if (!g_ef.contrafold_viterbi(s, st)) return -1;
    std::memcpy(out_struct, st.c_str(), st.size() + 1);
    return 0;
}

// Fast native EternaFold adaptive-walk inverse fold (replaces Vienna RNAinverse inside inv_rna).
// Uses float32 Viterbi during walk and float64 Viterbi to confirm distance==0.
// `locked_mask`: optional length-n string where '1'/'x' marks locked positions.
// `max_steps`: cap on trial evaluations; `max_ms`: wall-clock cap in ms.
// Returns bp_distance (>= 0), or -1 on error.
int ef_adaptive_walk(const char* start_seq, const char* target_struct,
                     const char* locked_mask, int max_steps, int max_ms,
                     unsigned int seed, int give_up, char* out_seq) {
    if (!g_ef.loaded || !start_seq || !target_struct || !out_seq) return -1;
    std::string seq = norm_seq(start_seq);
    int n = static_cast<int>(seq.size());
    if (static_cast<int>(std::strlen(target_struct)) != n) return -1;
    std::vector<int> tgt_pt;
    if (!parse_dotbracket_fast(target_struct, n, tgt_pt)) return -1;

    std::vector<bool> locked(n, false);
    if (locked_mask && static_cast<int>(std::strlen(locked_mask)) == n) {
        for (int i = 0; i < n; ++i) {
            if (locked_mask[i] == '1' || locked_mask[i] == 'x' || locked_mask[i] == 'X') locked[i] = true;
        }
    }

    static const char BASES[5] = "ACGU";
    static const char PAIRS[6][2] = {{'G','C'}, {'C','G'}, {'A','U'}, {'U','A'}, {'G','U'}, {'U','G'}};
    std::mt19937 rng(seed ? seed : 1337u);

    // Ensure target pairs are canonical where unlocked
    std::vector<std::pair<int, int>> pairs;
    std::vector<int> unpaired;
    for (int i = 0; i < n; ++i) {
        int j = tgt_pt[i];
        if (j > i) {
            pairs.emplace_back(i, j);
            if (!rnanvil::is_canonical(seq[i], seq[j])) {
                if (!locked[i] && !locked[j]) {
                    int pk = (rng() % 2 == 0) ? 0 : 1;
                    seq[i] = PAIRS[pk][0];
                    seq[j] = PAIRS[pk][1];
                } else if (!locked[i]) {
                    char b = seq[j];
                    seq[i] = (b == 'C') ? 'G' : (b == 'G') ? 'C' : (b == 'U') ? 'A' : 'U';
                } else if (!locked[j]) {
                    char b = seq[i];
                    seq[j] = (b == 'C') ? 'G' : (b == 'G') ? 'C' : (b == 'U') ? 'A' : 'U';
                }
            }
        } else if (j < 0 && !locked[i]) {
            unpaired.push_back(i);
        }
    }

    auto now_ms = []() -> double {
        struct timespec ts;
        clock_gettime(CLOCK_MONOTONIC, &ts);
        return ts.tv_sec * 1000.0 + ts.tv_nsec * 1e-6;
    };
    double t_end = now_ms() + static_cast<double>(std::max(10, max_ms));

    std::vector<int> pred_pt;
    double cur_mfe = g_ef.viterbi_fold_exact(seq, pred_pt, t_vws64);
    double cur_tgt = g_ef.target_score_ws(seq, tgt_pt, t_x, t_tid);
    int cur_bp = rnanvil::bp_distance(tgt_pt, pred_pt);
    double cur_gap = cur_mfe - cur_tgt;

    std::string best_seq = seq;
    int best_bp = cur_bp;
    double best_gap = cur_gap;

    int steps = 0;
    int stale = 0;
    int max_stale = give_up ? std::max(40, n / 2) : std::max(120, 2 * n);

    while (cur_bp > 0 && steps < max_steps && now_ms() < t_end) {
        // Collect defect positions (where pred_pt != tgt_pt)
        std::vector<int> bad_unp;
        std::vector<std::pair<int, int>> bad_pairs;
        for (int i = 0; i < n; ++i) {
            if (pred_pt[i] != tgt_pt[i]) {
                if (tgt_pt[i] < 0) {
                    if (!locked[i]) bad_unp.push_back(i);
                } else if (tgt_pt[i] > i) {
                    int j = tgt_pt[i];
                    if (!locked[i] || !locked[j]) bad_pairs.emplace_back(i, j);
                }
            }
        }
        // Also allow flipping extra-pair endpoints or flanking bases
        std::string cand = seq;
        bool mutated = false;
        int mode = rng() % 10;
        if (!bad_unp.empty() && mode < 5) {
            int p = bad_unp[rng() % bad_unp.size()];
            int k = (rng() % 3 == 0) ? 1 : 0; // strongly favor A/C anti-repeat
            char nb = (mode < 2) ? 'A' : (mode == 2 ? 'C' : BASES[rng() % 4]);
            if (nb == cand[p]) nb = BASES[(rnanvil::base_code(cand[p]) + 1 + (rng() % 3)) & 3];
            cand[p] = nb;
            mutated = true;
            // Smash partner in pred if also unpaired & unlocked
            int q = pred_pt[p];
            if (q >= 0 && tgt_pt[q] < 0 && !locked[q] && (rng() % 2 == 0)) {
                char nb2 = (cand[p] == 'U') ? 'A' : ((cand[p] == 'A') ? 'C' : 'A');
                if (nb2 == cand[q]) nb2 = 'C';
                cand[q] = nb2;
            }
        } else if (!bad_pairs.empty() && mode < 8) {
            auto pr = bad_pairs[rng() % bad_pairs.size()];
            int i = pr.first, j = pr.second;
            if (!locked[i] && !locked[j]) {
                // Favor GC/CG on defects (especially triloops!)
                int pk = (rng() % 5 < 3) ? (rng() % 2) : (rng() % 6);
                if (PAIRS[pk][0] == cand[i] && PAIRS[pk][1] == cand[j]) pk = (pk + 1) % 6;
                cand[i] = PAIRS[pk][0];
                cand[j] = PAIRS[pk][1];
                mutated = true;
            } else if (!locked[i]) {
                char b = cand[j];
                if (b == 'G') cand[i] = (cand[i] == 'C') ? 'U' : 'C';
                else if (b == 'U') cand[i] = (cand[i] == 'A') ? 'G' : 'A';
                mutated = (cand[i] != seq[i]);
            } else if (!locked[j]) {
                char b = cand[i];
                if (b == 'G') cand[j] = (cand[j] == 'C') ? 'U' : 'C';
                else if (b == 'U') cand[j] = (cand[j] == 'A') ? 'G' : 'A';
                mutated = (cand[j] != seq[j]);
            }
        } else if (!pairs.empty() && mode < 9) {
            auto pr = pairs[rng() % pairs.size()];
            int i = pr.first, j = pr.second;
            if (!locked[i] && !locked[j]) {
                int pk = rng() % 6;
                if (PAIRS[pk][0] == cand[i] && PAIRS[pk][1] == cand[j]) pk = (pk + 1) % 6;
                cand[i] = PAIRS[pk][0];
                cand[j] = PAIRS[pk][1];
                mutated = true;
            }
        } else if (!unpaired.empty()) {
            int p = unpaired[rng() % unpaired.size()];
            char nb = BASES[(std::max(0, rnanvil::base_code(cand[p])) + 1 + (rng() % 3)) & 3];
            cand[p] = nb;
            mutated = true;
        }
        if (!mutated) { ++steps; continue; }

        // Fast exact-target vs fast-viterbi screening
        double new_tgt = g_ef.target_score_ws(cand, tgt_pt, t_x, t_tid);
        // Quick rejection against old predicted structure (rival energy screening!)
        double old_pred_score = g_ef.target_score_ws(cand, pred_pt, t_x, t_tid);
        if (old_pred_score - new_tgt > cur_gap + 1e-6 && (rng() % 4 != 0)) {
            ++steps;
            ++stale;
            if (stale > max_stale) break;
            continue;
        }

        std::vector<int> np_pt;
        double new_mfe = g_ef.viterbi_fold(cand, np_pt, t_vws32);
        int new_bp = rnanvil::bp_distance(tgt_pt, np_pt);
        double new_gap = new_mfe - new_tgt;
        ++steps;

        if (new_bp == 0) {
            // Confirm in float64!
            new_mfe = g_ef.viterbi_fold_exact(cand, np_pt, t_vws64);
            new_bp = rnanvil::bp_distance(tgt_pt, np_pt);
            new_gap = new_mfe - new_tgt;
        }

        bool accept = false;
        if (new_bp < cur_bp) accept = true;
        else if (new_bp == cur_bp && new_gap < cur_gap - 1e-6) accept = true;
        else if (new_bp == cur_bp && new_gap <= cur_gap + 1e-6 && (rng() % 3 == 0)) accept = true;

        if (accept) {
            if (new_bp < cur_bp || new_gap < cur_gap - 1e-6) stale = 0;
            else ++stale;
            seq = std::move(cand);
            pred_pt = std::move(np_pt);
            cur_bp = new_bp;
            cur_gap = new_gap;
            cur_tgt = new_tgt;
            if (cur_bp < best_bp || (cur_bp == best_bp && cur_gap < best_gap)) {
                best_seq = seq;
                best_bp = cur_bp;
                best_gap = cur_gap;
            }
        } else {
            ++stale;
        }
        if (stale > max_stale) break;
    }

    std::memcpy(out_seq, best_seq.c_str(), best_seq.size() + 1);
    return best_bp;
}

// Export raw parameter tables needed by Python DP / solver_b / solver_d / p99.
// Writes all 625 stack, 625 mm, 25 bp, 25 hc, 125 dl, 125 dr, 5 bul, 25 in11, 31 hp, 31x31 sl, and 5 scalars.
int ef_export_params(double* bp_25, double* hc_25, double* stack_625, double* mm_625,
                     double* dl_125, double* dr_125, double* bul_5, double* in11_25,
                     double* hp_31, double* sl_961, double* scalars_5) {
    if (!g_ef.loaded) return -1;
    for (int i = 0; i < 5; ++i) {
        bul_5[i] = g_ef.bul[i];
        for (int j = 0; j < 5; ++j) {
            bp_25[i * 5 + j] = g_ef.bp[i][j];
            hc_25[i * 5 + j] = g_ef.hc[i][j];
            in11_25[i * 5 + j] = g_ef.in11[i][j];
            for (int a = 0; a < 5; ++a) {
                dl_125[i * 25 + j * 5 + a] = g_ef.dl[i][j][a];
                dr_125[i * 25 + j * 5 + a] = g_ef.dr[i][j][a];
                for (int b = 0; b < 5; ++b) {
                    int idx = ((i * 5 + j) * 5 + a) * 5 + b;
                    stack_625[idx] = g_ef.stack[i][j][a][b];
                    mm_625[idx] = g_ef.mm[i][j][a][b];
                }
            }
        }
    }
    for (int i = 0; i <= 30; ++i) {
        hp_31[i] = g_ef.hp[std::min(i, static_cast<int>(g_ef.hp.size()) - 1)];
        for (int j = 0; j <= 30; ++j) sl_961[i * 31 + j] = g_ef.sl[i][j];
    }
    scalars_5[0] = g_ef.mb;
    scalars_5[1] = g_ef.mp;
    scalars_5[2] = g_ef.mu;
    scalars_5[3] = g_ef.ep;
    scalars_5[4] = g_ef.eu;
    return 0;
}

}  // extern "C"
