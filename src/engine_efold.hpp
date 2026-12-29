#pragma once
#include "puzzle.hpp"
#include "validator.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#ifndef __EMSCRIPTEN__
#include <unistd.h>
#endif
#include <vector>
#if (defined(__SSE__) || defined(__x86_64__)) && !defined(__EMSCRIPTEN__)
#include <xmmintrin.h>
#include <pmmintrin.h>
#endif

namespace rnanvil {

// Fast, thread-safe, unit-stride FMA scaled inside-outside & Viterbi EternaFold engine.
// Features:
//   - Loads parameters cleanly from EternaFoldParams::params_path (no hardcoded path).
//   - No X...Z synthetic stem hacks (pure ACGU + boundary sentinel 4).
//   - Compact L1-resident 4D/2D/1D tables (~15 KB vs legacy 1.12 MB 6D table).
//   - Pre-reversed single-loop tables for forward unit-stride AVX2/AVX-512 FMA loops.
//   - Sparse canonical pairing partner lists js[i] (skips ~60% of pairs in M/dM/outside).
//   - Adaptive overflow/underflow scaling (sc bisection/Newton update) + exact log-space
//     fallback so extreme GC=0%, GC=100%, heterogeneous, or L=3,000+ RNAs never fail.
//   - Zero mutable globals or mutable state on EternaFoldParams (100% thread-safe).
struct EternaFoldParams {
    bool loaded = false;
    std::string params_path;
    std::string contrafold_bin;
    std::map<std::string, double> raw;

    // Viterbi tables (log-odds weights, ACGU = 0..3, gap/boundary = 4)
    int stack_table[6][6] = {};  // GC,CG,AU,UA,GU,UG in negative centicalories (lower = more stable)
    double bp[5][5] = {};
    bool legal[5][5] = {};
    double hc[5][5] = {};
    double stack[5][5][5][5] = {};
    double mm[5][5][5][5] = {};
    double dl[5][5][5] = {};
    double dr[5][5][5] = {};
    double bul[5] = {};
    double in11[5][5] = {};
    std::vector<double> hp;
    double sl[32][32] = {};
    double sl_r[31][31] = {};  // sl_r[l][30 - r] = sl[l][r] for forward unit-stride SIMD
    double mb = 0, mp = 0, mu = 0, ep = 0, eu = 0;

    // Precomputed float Viterbi tables (avoids per-cell double->float conversions)
    float v32_bp[5][5] = {};
    float v32_hc[5][5] = {};
    float v32_stack[5][5][5][5] = {};
    float v32_mm[5][5][5][5] = {};
    float v32_A[5][5][5][5] = {};  // hc + dl + dr
    float v32_B[5][5][5][5] = {};  // hc + mm
    float v32_bul[5] = {};
    float v32_in11[5][5] = {};
    std::vector<float> v32_hp;
    float v32_sl_r[31][31] = {};
    float v32_sl[32][32] = {};
    float v32_mb = 0, v32_mp = 0, v32_mu = 0, v32_ep = 0, v32_eu = 0;
    double v64_A[5][5][5][5] = {};
    double v64_B[5][5][5][5] = {};

    // sc-independent L1-resident partition-function factor tables (~16 KB total)
    double pf_A[5][5][5][5] = {};   // exp(hc[i][j] + dl[i][j][l] + dr[i][j][r])
    double pf_B[5][5][5][5] = {};   // exp(hc[i][j] + mm[i][j][l][r])
    double pf_st[5][5][5][5] = {};  // exp(stack[i][j][l][r])
    double pf_ex_bul[5] = {};       // expm1(bul[l])
    double pf_ex_in11[5][5] = {};   // expm1(in11[l][r])
    double pf_mp = 0, pf_mb = 0, pf_ep = 0, pf_expair = 0;

    // Default sc=0.32 tables (read-only snapshot; per-worker PFWS builds custom sc as needed)
    double pf_sc = 0.32;
    double pf_u = 0, pf_e = 0;
    double pf_bp_def[5][5] = {};
    double pf_sg_def[32][32] = {};
    double pf_sg_r_def[31][31] = {};
    double pf_bul_i_def[5] = {};
    double pf_in11_def[5][5] = {};
    std::vector<double> pf_hair_def;

    // Per-scale factor bundle (thread-local inside PFWS; < 5 us to rebuild for any sc)
    template <typename D>
    struct PFScaleTables {
        bool valid = false;
        double sc = 0.0;
        int hp_len = 0;
        D u = D(0), e = D(0), mp = D(0), mb = D(0), ep = D(0), expair = D(0);
        D bp[5][5] = {};
        D sg[32][32] = {};
        D sg_r[31][31] = {};  // sg_r[l][30 - r] = sg[l][r] for forward unit-stride FMA
        D bul_i[5] = {};
        D in11_f[5][5] = {};
        D A[5][5][5][5] = {};
        D B[5][5][5][5] = {};
        D st[5][5][5][5] = {};
        std::vector<D> hp;

        void build(const EternaFoldParams& P, double new_sc, int need_len) {
            int want_hp = std::max(need_len + 4, 64);
            if (valid && std::fabs(sc - new_sc) < 1e-12 && hp_len >= want_hp) return;
            if (!valid) {
                mp = static_cast<D>(P.pf_mp);
                mb = static_cast<D>(P.pf_mb);
                ep = static_cast<D>(P.pf_ep);
                expair = static_cast<D>(P.pf_expair);
                for (int i = 0; i < 5; ++i)
                    for (int j = 0; j < 5; ++j)
                        for (int l = 0; l < 5; ++l)
                            for (int r = 0; r < 5; ++r) {
                                A[i][j][l][r] = static_cast<D>(P.pf_A[i][j][l][r]);
                                B[i][j][l][r] = static_cast<D>(P.pf_B[i][j][l][r]);
                                st[i][j][l][r] = static_cast<D>(P.pf_st[i][j][l][r]);
                            }
            }
            if (!valid || std::fabs(sc - new_sc) >= 1e-12) {
                sc = new_sc;
                u = static_cast<D>(std::exp(P.mu - sc));
                e = static_cast<D>(std::exp(P.eu - sc));
                for (int i = 0; i < 5; ++i) {
                    for (int j = 0; j < 5; ++j) {
                        bp[i][j] = P.legal[i][j] ? static_cast<D>(std::exp(P.bp[i][j] - 2.0 * sc)) : D(0);
                    }
                }
                std::memset(sg, 0, sizeof(sg));
                std::memset(sg_r, 0, sizeof(sg_r));
                for (int l = 0; l <= 30; ++l) {
                    for (int r = 0; r <= 30 - l; ++r) {
                        if (l + r == 0) continue;
                        double v = std::exp(P.sl[l][r] - sc * (l + r));
                        sg[l][r] = static_cast<D>(v);
                        sg_r[l][30 - r] = static_cast<D>(v);
                    }
                }
                for (int l = 0; l < 5; ++l) {
                    bul_i[l] = static_cast<D>(static_cast<double>(sg[1][0]) * P.pf_ex_bul[l]);
                    for (int r = 0; r < 5; ++r) {
                        in11_f[l][r] = static_cast<D>(static_cast<double>(sg[1][1]) * P.pf_ex_in11[l][r]);
                    }
                }
                hp_len = 0;
            }
            if (hp_len < want_hp) {
                hp.resize(want_hp);
                for (int i = 0; i < want_hp; ++i) {
                    int idx = std::min(i, static_cast<int>(P.hp.size()) - 1);
                    double hv = (i < static_cast<int>(P.hp.size())) ? P.hp[idx] : P.hp.back();
                    hp[i] = static_cast<D>(std::exp(hv - sc * i));
                }
                hp_len = want_hp;
            }
            valid = true;
        }
    };

    static std::string revstr(const std::string& s) {
        return std::string(s.rbegin(), s.rend());
    }

    double get_raw(const std::string& k) const {
        auto it = raw.find(k);
        return (it == raw.end()) ? 0.0 : it->second;
    }

    double sym(const std::string& prefix, const std::string& s) const {
        std::string r = revstr(s);
        return get_raw(prefix + (s < r ? s : r));
    }

    double acc(const std::string& key, int n) const {
        double t = 0.0;
        for (int i = 0; i <= n; ++i) t += get_raw(key + "_at_least_" + std::to_string(i));
        return t;
    }

    bool load(const std::string& path, const std::string& cf_bin = "") {
        params_path = path;
        contrafold_bin = cf_bin;
        std::ifstream f(path);
        if (!f) return false;
        raw.clear();
        std::string k;
        double v;
        while (f >> k >> v) raw[k] = v;
        if (raw.size() < 200) return false;

        std::memset(bp, 0, sizeof(bp));
        std::memset(legal, 0, sizeof(legal));
        std::memset(hc, 0, sizeof(hc));
        std::memset(stack, 0, sizeof(stack));
        std::memset(mm, 0, sizeof(mm));
        std::memset(dl, 0, sizeof(dl));
        std::memset(dr, 0, sizeof(dr));
        std::memset(bul, 0, sizeof(bul));
        std::memset(in11, 0, sizeof(in11));
        std::memset(v32_bp, 0, sizeof(v32_bp));
        std::memset(v32_hc, 0, sizeof(v32_hc));
        std::memset(v32_stack, 0, sizeof(v32_stack));
        std::memset(v32_mm, 0, sizeof(v32_mm));
        std::memset(v32_A, 0, sizeof(v32_A));
        std::memset(v32_B, 0, sizeof(v32_B));
        std::memset(v32_bul, 0, sizeof(v32_bul));
        std::memset(v32_in11, 0, sizeof(v32_in11));
        std::memset(v64_A, 0, sizeof(v64_A));
        std::memset(v64_B, 0, sizeof(v64_B));
        std::memset(pf_A, 0, sizeof(pf_A));
        std::memset(pf_B, 0, sizeof(pf_B));
        std::memset(pf_st, 0, sizeof(pf_st));
        std::memset(pf_ex_bul, 0, sizeof(pf_ex_bul));
        std::memset(pf_ex_in11, 0, sizeof(pf_ex_in11));

        static const char C[6] = "ACGU-";
        for (int i = 0; i < 4; ++i) {
            bul[i] = get_raw(std::string("bulge_0x1_nucleotides_") + C[i]);
            v32_bul[i] = static_cast<float>(bul[i]);
            pf_ex_bul[i] = std::expm1(bul[i]);
            for (int j = 0; j < 4; ++j) {
                std::string ij;
                ij.push_back(C[i]);
                ij.push_back(C[j]);
                bp[i][j] = sym("base_pair_", ij);
                legal[i][j] = (bp[i][j] != 0.0);
                v32_bp[i][j] = static_cast<float>(bp[i][j]);
                in11[i][j] = sym("internal_1x1_nucleotides_", ij);
                v32_in11[i][j] = static_cast<float>(in11[i][j]);
                pf_ex_in11[i][j] = std::expm1(in11[i][j]);
                hc[i][j] = get_raw("helix_closing_" + ij);
                v32_hc[i][j] = static_cast<float>(hc[i][j]);
                for (int a = 0; a < 5; ++a) {
                    dl[i][j][a] = (a < 4) ? get_raw("dangle_left_" + ij + C[a]) : 0.0;
                    dr[i][j][a] = (a < 4) ? get_raw("dangle_right_" + ij + C[a]) : 0.0;
                }
                for (int a = 0; a < 5; ++a) {
                    for (int b = 0; b < 5; ++b) {
                        if (a < 4 && b < 4) {
                            stack[i][j][a][b] = sym("helix_stacking_", ij + C[a] + C[b]);
                            mm[i][j][a][b] = get_raw("terminal_mismatch_" + ij + C[a] + C[b]);
                        }
                        v64_A[i][j][a][b] = hc[i][j] + dl[i][j][a] + dr[i][j][b];
                        v64_B[i][j][a][b] = hc[i][j] + mm[i][j][a][b];
                        v32_A[i][j][a][b] = static_cast<float>(v64_A[i][j][a][b]);
                        v32_B[i][j][a][b] = static_cast<float>(v64_B[i][j][a][b]);
                        v32_stack[i][j][a][b] = static_cast<float>(stack[i][j][a][b]);
                        v32_mm[i][j][a][b] = static_cast<float>(mm[i][j][a][b]);
                        pf_A[i][j][a][b] = std::exp(v64_A[i][j][a][b]);
                        pf_B[i][j][a][b] = std::exp(v64_B[i][j][a][b]);
                        pf_st[i][j][a][b] = std::exp(stack[i][j][a][b]);
                    }
                }
            }
        }
        // Boundary sentinel rows (code 4) have 0 energies / 1.0 exp factors where unvisited
        static const int P6[6][2] = {{2,1}, {1,2}, {0,3}, {3,0}, {2,3}, {3,2}};
        for (int p = 0; p < 6; ++p) {
            for (int q = 0; q < 6; ++q) {
                stack_table[p][q] = static_cast<int>(std::llround(-100.0 * stack[P6[p][0]][P6[p][1]][P6[q][0]][P6[q][1]]));
            }
        }
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                for (int a = 0; a < 5; ++a) {
                    for (int b = 0; b < 5; ++b) {
                        if (i == 4 || j == 4) {
                            pf_A[i][j][a][b] = 1.0;
                            pf_B[i][j][a][b] = 1.0;
                            pf_st[i][j][a][b] = 1.0;
                        }
                    }
                }
            }
        }

        int max_hp = 8194;
        hp.assign(max_hp, 0.0);
        v32_hp.assign(max_hp, 0.0f);
        for (int i = 0; i < max_hp; ++i) {
            hp[i] = acc("hairpin_length", std::min(i, 30));
            v32_hp[i] = static_cast<float>(hp[i]);
        }

        const double neg = -1e9;
        for (int i = 0; i < 32; ++i) {
            for (int j = 0; j < 32; ++j) {
                int a = std::min(i, j), b = std::max(i, j);
                if (a + b == 0 || a + b > 30) {
                    sl[i][j] = neg;
                } else if (a == 0) {
                    sl[i][j] = acc("bulge_length", b);
                } else {
                    double val = get_raw("internal_explicit_" + std::to_string(a) + "_" + std::to_string(b)) +
                                 acc("internal_length", a + b) +
                                 acc("internal_asymmetry", b - a);
                    if (a == b) val += acc("internal_symmetric_length", a);
                    sl[i][j] = val;
                }
                v32_sl[i][j] = static_cast<float>(sl[i][j]);
            }
        }
        for (int l = 0; l <= 30; ++l) {
            for (int r = 0; r <= 30; ++r) {
                double v = (l + r == 0 || l + r > 30) ? neg : sl[l][r];
                sl_r[l][30 - r] = v;
                v32_sl_r[l][30 - r] = static_cast<float>(v);
            }
        }

        mb = get_raw("multi_base");
        mp = get_raw("multi_paired");
        mu = get_raw("multi_unpaired");
        ep = get_raw("external_paired");
        eu = get_raw("external_unpaired");
        v32_mb = static_cast<float>(mb);
        v32_mp = static_cast<float>(mp);
        v32_mu = static_cast<float>(mu);
        v32_ep = static_cast<float>(ep);
        v32_eu = static_cast<float>(eu);

        pf_mp = std::exp(mp);
        pf_mb = std::exp(mb + mp);
        pf_ep = std::exp(ep);
        pf_expair = std::exp(ep - mp);

        build_pf_tables(0.32);
        loaded = true;
        return true;
    }

    void build_pf_tables(double sc) {
        pf_sc = sc;
        pf_u = std::exp(mu - sc);
        pf_e = std::exp(eu - sc);
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j)
                pf_bp_def[i][j] = legal[i][j] ? std::exp(bp[i][j] - 2.0 * sc) : 0.0;
        std::memset(pf_sg_def, 0, sizeof(pf_sg_def));
        std::memset(pf_sg_r_def, 0, sizeof(pf_sg_r_def));
        for (int l = 0; l <= 30; ++l) {
            for (int r = 0; r <= 30 - l; ++r) {
                if (l + r == 0) continue;
                double v = std::exp(sl[l][r] - sc * (l + r));
                pf_sg_def[l][r] = v;
                pf_sg_r_def[l][30 - r] = v;
            }
        }
        for (int l = 0; l < 5; ++l) {
            pf_bul_i_def[l] = pf_sg_def[1][0] * pf_ex_bul[l];
            for (int r = 0; r < 5; ++r) pf_in11_def[l][r] = pf_sg_def[1][1] * pf_ex_in11[l][r];
        }
        int max_hp = static_cast<int>(hp.size());
        pf_hair_def.assign(max_hp, 0.0);
        for (int i = 0; i < max_hp; ++i) pf_hair_def[i] = std::exp(hp[i] - sc * i);
    }

    // ---- Fast native Viterbi (thread-safe, dynamic L <= 8192) ----
    template <typename D>
    struct ViterbiWSGen {
        int n = 0, w = 0;
        std::vector<D> mem;
        std::vector<int> x;
        std::vector<D> ext;
        std::vector<std::vector<int>> js;
        D *f = nullptr, *rev = nullptr, *m = nullptr, *m2 = nullptr;

        void ensure(int len) {
            if (len <= n && w > 0) return;
            n = len;
            w = ((len + 32) + 7) & ~7;
            size_t plane = static_cast<size_t>(len + 6) * w;
            mem.assign(plane * 4, static_cast<D>(-1e9));
            f = mem.data();
            rev = f + plane;
            m = rev + plane;
            m2 = m + plane;
            x.assign(len + 6, 4);
            ext.assign(len + 6, D(0));
            js.resize(len + 2);
        }
    };

    using ViterbiWS = ViterbiWSGen<float>;
    using ViterbiWS64 = ViterbiWSGen<double>;

    inline double v_A(const std::vector<int>& x, int i, int j) const {
        return v64_A[x[i]][x[j]][x[i + 1]][x[j - 1]];
    }
    inline double v_B(const std::vector<int>& x, int i, int j) const {
        return v64_B[x[i]][x[j]][x[i + 1]][x[j - 1]];
    }
    inline double v_stack(const std::vector<int>& x, int i, int j) const {
        return stack[x[i]][x[j]][x[i + 1]][x[j - 1]];
    }
    inline double v_extra(const std::vector<int>& x, int i, int j, int a, int b) const {
        if (a + b == 1) return bul[x[a ? i + 1 : j - 1]];
        if (a == 1 && b == 1) return in11[x[i + 1]][x[j - 1]];
        return 0.0;
    }
    inline double v_single(const std::vector<int>& x, int i, int j, int k, int h) const {
        int a = k - i - 1, b = j - h - 1;
        if (a == 0 && b == 0) return v_stack(x, i, j);
        return v_B(x, i, j) + v_B(x, h, k) + sl[a][b] + v_extra(x, i, j, a, b);
    }

    double target_score_ws(const std::string& seq, const std::vector<int>& pt_0based,
                           std::vector<int>& x, std::vector<int>& tid) const {
        const int n = static_cast<int>(seq.size());
        if (static_cast<int>(x.size()) < n + 2) x.resize(n + 2);
        if (static_cast<int>(tid.size()) < n + 2) tid.resize(n + 2);
        x[0] = 4; x[n + 1] = 4;
        tid[0] = 0; tid[n + 1] = 0;
        for (int i = 0; i < n; ++i) {
            int c = base_code(seq[i]);
            x[i + 1] = (c >= 0) ? c : 4;
            tid[i + 1] = (pt_0based[i] >= 0) ? (pt_0based[i] + 1) : 0;
        }
        const int hp_cap = static_cast<int>(hp.size()) - 1;
        auto rec = [&](auto&& self, int i, int j, bool outside) -> double {
            double v = outside ? 0.0 : bp[x[i]][x[j]];
            int cnt = 0, k = 0, g = 0;
            for (int h = i + 1; h < j;) {
                if (!tid[h]) { ++h; ++g; continue; }
                ++cnt; k = h; h = tid[h] + 1;
            }
            if (!outside && cnt == 0) return v + v64_B[x[i]][x[j]][x[i + 1]][x[j - 1]] + hp[std::min(j - i - 1, hp_cap)];
            if (!outside && cnt == 1) {
                int tk = tid[k];
                int a = k - i - 1, b = j - tk - 1;
                double sv = (a == 0 && b == 0)
                    ? stack[x[i]][x[j]][x[i + 1]][x[j - 1]]
                    : (v64_B[x[i]][x[j]][x[i + 1]][x[j - 1]] + v64_B[x[tk]][x[k]][x[tk + 1]][x[k - 1]] +
                       sl[a][b] + v_extra_raw(x.data(), i, j, a, b));
                return v + sv + self(self, k, tk, false);
            }
            if (outside) v += g * eu;
            else v += mb + mp + v64_A[x[i]][x[j]][x[i + 1]][x[j - 1]] + g * mu;
            for (int h = i + 1; h < j;) {
                if (!tid[h]) { ++h; continue; }
                int th = tid[h];
                v += self(self, h, th, false) + v64_A[x[th]][x[h]][x[th + 1]][x[h - 1]] + (outside ? ep : mp);
                h = th + 1;
            }
            return v;
        };
        return rec(rec, 0, n + 1, true);
    }

    double target_score(const std::string& seq, const std::vector<int>& pt_0based) const {
        std::vector<int> x, tid;
        return target_score_ws(seq, pt_0based, x, tid);
    }

    template <typename D>
    double viterbi_fold_gen(const std::string& seq, std::vector<int>& out_pt, ViterbiWSGen<D>& ws) const {
        const int n = static_cast<int>(seq.size());
        if (n < 5) {
            out_pt.assign(n, -1);
            return eu * n;
        }
        ws.ensure(n);
        const int w = ws.w;
        D* f = ws.f;
        D* rev = ws.rev;
        D* m = ws.m;
        D* m2 = ws.m2;
        int* x = ws.x.data();
        D* ext = ws.ext.data();
        const D NEG = static_cast<D>(-1e9);
        const D HALF_NEG = static_cast<D>(-5e8);

        x[0] = 4;
        for (int i = 0; i < n; ++i) {
            int c = base_code(seq[i]);
            x[i + 1] = (c >= 0) ? c : 4;
        }
        x[n + 1] = 4;

        // Type-selected parameter tables (no per-cell casts!)
        const D mu_d = static_cast<D>(mu);
        const D mp_d = static_cast<D>(mp);
        const D mb_mp_d = static_cast<D>(mb + mp);
        const D eu_d = static_cast<D>(eu);
        const D ep_d = static_cast<D>(ep);
        const D sl01_d = static_cast<D>(sl[0][1]);
        const D sl10_d = static_cast<D>(sl[1][0]);
        const D sl11_d = static_cast<D>(sl[1][1]);
        const int hp_cap = static_cast<int>(hp.size()) - 1;

        for (int i = n; i >= 1; --i) {
            D* fi = f + i * w;
            D* ri = rev + i * w;
            D* mi = m + i * w;
            D* m2i = m2 + i * w;
            const D* m2ip = m2 + (i + 1) * w;
            const D* mip = m + (i + 1) * w;
            const D* fip = f + (i + 1) * w;
            auto& jlist = ws.js[i];
            jlist.clear();

            std::fill(fi + i, fi + n + 1, NEG);
            std::fill(ri + i, ri + n + 1, NEG);
            std::fill(mi + i, mi + n + 1, NEG);
            std::fill(m2i + i, m2i + n + 1, NEG);

            const int a = x[i];
            const int xi1 = x[i + 1];
            const int xim1 = x[i - 1];
            const D bul_xi1 = static_cast<D>(bul[xi1]);
            const D sl10_bul = sl10_d + bul_xi1;

            for (int j = i + 4; j <= n; ++j) {
                const int b = x[j];
                if (!legal[a][b]) continue;
                jlist.push_back(j);
                const int span = j - i;
                const int xjm1 = x[j - 1];
                D v = static_cast<D>(hp[std::min(span - 1, hp_cap)]);
                if (span >= 7) {
                    D t = std::max(
                        rev[(i + 1) * w + (j - 2)] + sl01_d + static_cast<D>(bul[xjm1]),
                        rev[(i + 2) * w + (j - 1)] + sl10_bul
                    );
                    if (span >= 8) {
                        t = std::max(t, rev[(i + 2) * w + (j - 2)] + sl11_d + static_cast<D>(in11[xi1][xjm1]));
                    }
                    v = std::max(v, t);
                    const int stop = std::min(30, span - 6);
                    if (span >= 36) {
                        // Fast full-window unit-stride forward loop (no min() per row!)
                        // Exclude (0,0), (0,1), (1,0), (1,1) since bul/in11 can be negative in Viterbi.
                        for (int k = 0; k <= 30; ++k) {
                            const int rmin = (k < 2) ? 2 : 0;
                            const int rmax = 30 - k;
                            const int qmax = rmax - rmin;
                            const D* data = rev + (i + 1 + k) * w + (j - 1 - rmax);
                            D best = NEG;
                            if constexpr (sizeof(D) == 4) {
                                const float* wptr = v32_sl_r[k] + k;
                                #pragma omp simd reduction(max:best)
                                for (int q = 0; q <= qmax; ++q) {
                                    D cand = data[q] + static_cast<D>(wptr[q]);
                                    if (cand > best) best = cand;
                                }
                            } else {
                                const double* wptr = sl_r[k] + k;
                                #pragma omp simd reduction(max:best)
                                for (int q = 0; q <= qmax; ++q) {
                                    D cand = data[q] + static_cast<D>(wptr[q]);
                                    if (cand > best) best = cand;
                                }
                            }
                            if (best > v) v = best;
                        }
                    } else {
                        for (int k = 0; k <= stop; ++k) {
                            const int rmin = (k < 2) ? 2 : 0;
                            const int rmax = std::min(30 - k, span - k - 6);
                            const int qmax = rmax - rmin;
                            if (qmax < 0) continue;
                            const int rstart = 30 - rmax;
                            const D* data = rev + (i + 1 + k) * w + (j - 1 - rmax);
                            D best = NEG;
                            if constexpr (sizeof(D) == 4) {
                                const float* wptr = v32_sl_r[k] + rstart;
                                #pragma omp simd reduction(max:best)
                                for (int q = 0; q <= qmax; ++q) {
                                    D cand = data[q] + static_cast<D>(wptr[q]);
                                    if (cand > best) best = cand;
                                }
                            } else {
                                const double* wptr = sl_r[k] + rstart;
                                #pragma omp simd reduction(max:best)
                                for (int q = 0; q <= qmax; ++q) {
                                    D cand = data[q] + static_cast<D>(wptr[q]);
                                    if (cand > best) best = cand;
                                }
                            }
                            if (best > v) v = best;
                        }
                    }
                }
                v += static_cast<D>(v64_B[a][b][xi1][xjm1]);
                if (span >= 6) {
                    D stv = fip[j - 1] + static_cast<D>(stack[a][b][xi1][xjm1]);
                    if (stv > v) v = stv;
                }
                if (span >= 11) {
                    D mv = m2ip[j - 1] + static_cast<D>(v64_A[a][b][xi1][xjm1]) + mb_mp_d;
                    if (mv > v) v = mv;
                }
                const D fval = v + static_cast<D>(bp[a][b]);
                fi[j] = fval;
                ri[j] = fval + ((j < n && i > 1) ? static_cast<D>(v64_B[b][a][x[j + 1]][xim1]) : D(0));
            }
            for (int j = i + 4; j <= n; ++j) m2i[j] = m2ip[j] + mu_d;
            for (int k : jlist) {
                if (k > n - 5) break;
                const D fk = fi[k];
                if (fk <= HALF_NEG) continue;
                const D t = fk + static_cast<D>(v64_A[x[k]][a][x[k + 1]][xim1]) + mp_d;
                const D* mkp = m + (k + 1) * w;
                #pragma omp simd
                for (int j = k + 5; j <= n; ++j) {
                    D cand = t + mkp[j];
                    if (cand > m2i[j]) m2i[j] = cand;
                }
            }
            D mx = NEG;
            for (int j = i + 4; j <= n; ++j) {
                D mxc = mx + mu_d;
                if (fi[j] > HALF_NEG) {
                    D one = fi[j] + static_cast<D>(v64_A[x[j]][a][x[j + 1]][xim1]) + mp_d;
                    if (one > mxc) mxc = one;
                }
                mx = mxc;
                D res = std::max(mx, m2i[j]);
                D prev = mip[j] + mu_d;
                mi[j] = (prev > res) ? prev : res;
            }
        }

        // Exterior forward pass using sparse canonical pairing partners
        ext[0] = D(0);
        for (int j = 1; j <= n; ++j) ext[j] = NEG;
        for (int j = 1; j <= n; ++j) {
            D v = ext[j - 1] + eu_d;
            if (v > ext[j]) ext[j] = v;
        }
        // Row-major sparse forward relaxation: ext[j] = max(ext[j], ext[i-1] + fi[j] + A(j,i) + ep)
        for (int i = 1; i <= n; ++i) {
            const D base = ext[i - 1] + ep_d;
            const int a = x[i];
            const int xim1 = x[i - 1];
            const D* fi = f + i * w;
            for (int j : ws.js[i]) {
                const D fv = fi[j];
                if (fv > HALF_NEG) {
                    D cand = base + fv + static_cast<D>(v64_A[x[j]][a][x[j + 1]][xim1]);
                    if (cand > ext[j]) ext[j] = cand;
                }
            }
            if (i < n) {
                D step = ext[i] + eu_d;
                if (step > ext[i + 1]) ext[i + 1] = step;
            }
        }
        // Re-sweep ext cleanly in case a left-to-right propagation missed an optimal chain
        // (Actually in loop order above, ext[i] is finalized before i+1 starts because all j >= i+4!)
        // Wait: ext[i+1] gets updated from ext[i] + eu_d AND any (h, i+1) with h <= i-3 already processed!
        // Yes, exact topological order!

        out_pt.assign(n, -1);
        auto trace = [&](auto&& self, int i, int j, int mode) -> void {
            if (j - i < 4) return;
            if (mode == 0) {
                D v = ext[j - 1] + eu_d;
                int k = 0;
                const int b = x[j];
                const int xjp1 = x[j + 1];
                for (int h = i; h <= j - 4; ++h) {
                    D fv = f[h * w + j];
                    if (fv > HALF_NEG) {
                        D a_sc = ext[h - 1] + fv + static_cast<D>(v64_A[b][x[h]][xjp1][x[h - 1]]) + ep_d;
                        if (a_sc > v) { v = a_sc; k = h; }
                    }
                }
                if (k) { self(self, i, k - 1, 0); self(self, k, j, 1); }
                else { self(self, i, j - 1, 0); }
            } else if (mode == 1) {
                out_pt[i - 1] = j - 1;
                out_pt[j - 1] = i - 1;
                const int span = j - i;
                D v = static_cast<D>(hp[std::min(span - 1, hp_cap)] + v64_B[x[i]][x[j]][x[i + 1]][x[j - 1]]);
                int p = 0, q = 0;
                int hmax = std::min(i + 31, j - 5);
                for (int h = i + 1; h <= hmax; ++h) {
                    int kmin = std::max(h + 4, j - 32 + h - i);
                    for (int k = j - 1; k >= kmin; --k) {
                        D fv = f[h * w + k];
                        if (fv <= HALF_NEG) continue;
                        int aa = h - i - 1, bb = j - k - 1;
                        D sv;
                        if (aa == 0 && bb == 0) sv = static_cast<D>(stack[x[i]][x[j]][x[i + 1]][x[j - 1]]);
                        else sv = static_cast<D>(v64_B[x[i]][x[j]][x[i + 1]][x[j - 1]] + v64_B[x[k]][x[h]][x[k + 1]][x[h - 1]] + sl[aa][bb] + v_extra_raw(x, i, j, aa, bb));
                        D a_sc = fv + sv;
                        if (a_sc > v) { v = a_sc; p = h; q = k; }
                    }
                }
                if (span >= 11 && m2[(i + 1) * w + (j - 1)] + static_cast<D>(v64_A[x[i]][x[j]][x[i + 1]][x[j - 1]]) + mb_mp_d > v) {
                    self(self, i + 1, j - 1, 3);
                } else if (p) {
                    self(self, p, q, 1);
                }
            } else {
                D v = (mode == 2 ? m[(i + 1) * w + j] : m2[(i + 1) * w + j]) + mu_d;
                int k = 0, hflag = 0;
                const int xi = x[i];
                const int xim1 = x[i - 1];
                for (int a : ws.js[i]) {
                    if (a > j) break;
                    D fv = f[i * w + a];
                    if (fv <= HALF_NEG) continue;
                    D b_sc = fv + static_cast<D>(v64_A[x[a]][xi][x[a + 1]][xim1]) + mp_d;
                    if (mode == 2 && b_sc + static_cast<D>(j - a) * mu_d > v) {
                        v = b_sc + static_cast<D>(j - a) * mu_d; k = a; hflag = 0;
                    }
                    if (a + 5 <= j) {
                        D c_sc = b_sc + m[(a + 1) * w + j];
                        if (c_sc > v) { v = c_sc; k = a; hflag = 1; }
                    }
                }
                if (!k) self(self, i + 1, j, mode);
                else {
                    self(self, i, k, 1);
                    if (hflag) self(self, k + 1, j, 2);
                }
            }
        };
        trace(trace, 1, n, 0);
        return static_cast<double>(ext[n]);
    }

    inline double v_extra_raw(const int* x, int i, int j, int a, int b) const {
        if (a + b == 1) return bul[x[a ? i + 1 : j - 1]];
        if (a == 1 && b == 1) return in11[x[i + 1]][x[j - 1]];
        return 0.0;
    }

    double viterbi_fold(const std::string& seq, std::vector<int>& out_pt, ViterbiWS& ws) const {
        return viterbi_fold_gen<float>(seq, out_pt, ws);
    }

    double viterbi_fold_exact(const std::string& seq, std::vector<int>& out_pt, ViterbiWS64& ws) const {
        return viterbi_fold_gen<double>(seq, out_pt, ws);
    }

    // ---- Fast native Inside-Outside partition function (adaptive scaling + log fallback) ----
    enum PFStatus { PF_OK = 0, PF_OVERFLOW = 1, PF_UNDERFLOW = 2, PF_BAD_OUTSIDE = 3 };

    template <typename D>
    struct PFWS {
        int n = 0, w = 0;
        size_t plane = 0;
        bool adjoint_dirty = false;
        std::vector<D> mem;
        std::vector<int> s;
        std::vector<D> O, T, E, dE, tmp, dt_buf;
        std::vector<std::vector<int>> js;
        PFScaleTables<D> tbl;
        D *B = nullptr, *C = nullptr, *M = nullptr, *dM = nullptr, *dC = nullptr, *dB = nullptr;
        double last_sc = 0.32;
        double last_E1 = 0.0;
        bool used_log_fallback = false;
        int last_attempts = 0;

        void ensure(int len) {
            if (len <= n && w > 0) return;
            n = len;
            w = ((len + 80) + 7) & ~7;
            plane = static_cast<size_t>(w) * (len + 40);
            mem.assign(plane * 6, D(0));
            B = mem.data() + 32;
            C = B + plane;
            M = C + plane;
            dM = M + plane;
            dC = dM + plane;
            dB = dC + plane;
            s.assign(len + 4, 4);
            O.assign(len + 4, D(0));
            T.assign(len + 4, D(0));
            E.assign(len + 4, D(0));
            dE.assign(len + 4, D(0));
            tmp.assign(len + 8, D(0));
            dt_buf.assign(len + 8, D(0));
            js.resize(len + 2);
            adjoint_dirty = false;
        }
    };

    // Log-space fallback workspace (used ONLY if no scalar sc fits in IEEE-754 double range,
    // e.g. adversarial 1,500 nt poly-A + 1,500 nt CGCG).
    struct PFLogWS {
        int n = 0, w = 0;
        size_t plane = 0;
        std::vector<double> mem;
        std::vector<int> s;
        std::vector<double> O, T, E, dE, tmp, dt_buf;
        std::vector<std::vector<int>> js;
        double *B = nullptr, *C = nullptr, *M = nullptr, *dM = nullptr, *dC = nullptr, *dB = nullptr;

        void ensure(int len) {
            if (len <= n && w > 0) return;
            n = len;
            w = ((len + 80) + 7) & ~7;
            plane = static_cast<size_t>(w) * (len + 40);
            mem.assign(plane * 6, -std::numeric_limits<double>::infinity());
            B = mem.data() + 32;
            C = B + plane;
            M = C + plane;
            dM = M + plane;
            dC = dM + plane;
            dB = dC + plane;
            s.assign(len + 4, 4);
            O.assign(len + 4, -std::numeric_limits<double>::infinity());
            T.assign(len + 4, -std::numeric_limits<double>::infinity());
            E.assign(len + 4, -std::numeric_limits<double>::infinity());
            dE.assign(len + 4, -std::numeric_limits<double>::infinity());
            tmp.assign(len + 8, -std::numeric_limits<double>::infinity());
            dt_buf.assign(len + 8, -std::numeric_limits<double>::infinity());
            js.resize(len + 2);
        }
    };

    static inline double logadd(double a, double b) {
        constexpr double NINF = -1e300;
        if (a <= NINF) return b;
        if (b <= NINF) return a;
        if (a < b) std::swap(a, b);
        double d = b - a;
        if (d < -60.0) return a;
        return a + std::log1p(std::exp(d));
    }

    static inline double estimate_initial_sc(const std::string& seq) {
        int n = static_cast<int>(seq.size());
        if (n <= 0) return 0.32;
        int cnt[4] = {0, 0, 0, 0};
        for (char ch : seq) {
            int c = base_code(ch);
            if (c >= 0) ++cnt[c];
        }
        double gc_min2 = 2.0 * std::min(cnt[1], cnt[2]) / static_cast<double>(n);
        double au_min2 = 2.0 * std::min(cnt[0], cnt[3]) / static_cast<double>(n);
        double gu_min2 = 2.0 * std::min(cnt[2], cnt[3]) / static_cast<double>(n);
        // Heuristic log(Z)/n estimate tuned to EternaFoldParams.v1:
        //   poly-A/U(0% GC): ~0.04..0.60, random 50% GC: ~0.35, pure CGCG: ~1.55
        double est = 0.06 + 0.72 * gc_min2 + 0.25 * au_min2 + 0.05 * gu_min2;
        if (gc_min2 > 0.85) est = std::max(est, 1.30);
        else if (gc_min2 > 0.70) est = std::max(est, 0.90);
        if (n <= 400) est = std::max(0.28, std::min(1.50, est));
        else est = std::max(0.08, std::min(1.60, est));
        return est;
    }

    // RAII guard enabling SSE/AVX Flush-To-Zero and Denormals-Are-Zero during scaled DP
    // (eliminates up to 42x microcode trap slowdowns on extreme GC=100%/0% sequences!).
    struct FTZGuard {
#if defined(__SSE__) || defined(__x86_64__)
        unsigned int old_ftz, old_daz;
        FTZGuard() : old_ftz(_MM_GET_FLUSH_ZERO_MODE()), old_daz(_MM_GET_DENORMALS_ZERO_MODE()) {
            _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
            _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
        }
        ~FTZGuard() {
            _MM_SET_FLUSH_ZERO_MODE(old_ftz);
            _MM_SET_DENORMALS_ZERO_MODE(old_daz);
        }
#else
        FTZGuard() {}
#endif
    };

    template <typename D>
    PFStatus posteriors_scaled_try(const std::string& seq, double sc,
                                   std::vector<std::tuple<int, int, double>>& hits,
                                   PFWS<D>& ws, double cutoff, double drop_out_p) const {
        FTZGuard _ftz;
        const int n = static_cast<int>(seq.size());
        ws.ensure(n);
        ws.tbl.build(*this, sc, n);
        ws.last_sc = sc;
        const int w = ws.w;
        const size_t used_plane = static_cast<size_t>(w) * (n + 2);

        // Zero inside matrices per plane (respecting ws.plane stride when n < ws.n!)
        std::memset(ws.B - 32, 0, (used_plane + 32) * sizeof(D));
        std::memset(ws.C - 32, 0, (used_plane + 32) * sizeof(D));
        std::memset(ws.M - 32, 0, (used_plane + 32) * sizeof(D));
        if (ws.adjoint_dirty) {
            std::memset(ws.dM - 32, 0, ws.plane * sizeof(D));
            std::memset(ws.dC - 32, 0, ws.plane * sizeof(D));
            std::memset(ws.dB - 32, 0, ws.plane * sizeof(D));
            ws.adjoint_dirty = false;
        }

        D *B = ws.B, *C = ws.C, *M = ws.M, *dM = ws.dM, *dC = ws.dC, *dB = ws.dB;
        D *O = ws.O.data(), *T = ws.T.data(), *E = ws.E.data(), *dE = ws.dE.data();
        D *tmp = ws.tmp.data(), *dt_buf = ws.dt_buf.data();
        int* s = ws.s.data();
        s[0] = s[n + 1] = 4;
        for (int i = 1; i <= n; ++i) {
            int c = base_code(seq[i - 1]);
            s[i] = (c >= 0) ? c : 4;
        }

        const auto& tb = ws.tbl;
        const D u = tb.u;
        const D e = tb.e;
        const D mp = tb.mp;
        const D mb = tb.mb;
        const D ep_f = tb.expair;
        const D* hp_p = tb.hp.data();
        const D hi_lim = (sizeof(D) == 4) ? static_cast<D>(1e30f) : static_cast<D>(1e235);
        const D hi_chk = (sizeof(D) == 4) ? static_cast<D>(1e25f) : static_cast<D>(1e200);
        const D lo_chk = (sizeof(D) == 4) ? static_cast<D>(1e-25f) : static_cast<D>(1e-200);

        std::fill(O, O + n + 2, D(0));
        std::fill(T, T + n + 2, D(0));
        std::fill(E, E + n + 3, D(0));
        std::fill(dE, dE + n + 3, D(0));
        E[n + 1] = D(1);

        // Inside pass
        for (int i = n; i >= 1; --i) {
            const int k = i * w, h = k + w;
            const int a = s[i], c = s[i + 1], im = s[i - 1];
            const D* bp_row = tb.bp[a];
            D ext = e * E[i + 1];
            auto& jlist = ws.js[i];
            jlist.clear();

            for (int j = i + 4; j <= n; ++j) {
                const int d = s[j];
                const D bpv = bp_row[d];
                if (bpv == D(0)) {
                    tmp[j] = D(0);
                    continue;
                }
                jlist.push_back(j);
                const int span = j - i;
                const int r = k + j;
                const int em = s[j - 1];
                D y = hp_p[span - 1];
                if (span >= 7) {
                    y += tb.bul_i[c] * B[h + w + j - 1]
                       + tb.sg[0][1] * static_cast<D>(pf_ex_bul[em]) * B[h + j - 2];
                    if (span >= 8) {
                        y += tb.in11_f[c][em] * B[h + w + j - 2];
                    }
                    if (span >= 36) {
                        for (int l = 0; l <= 30; ++l) {
                            const int rmax = 30 - l;
                            const D* ptr = B + h + l * w + (j - 1 - rmax);
                            const D* wp = tb.sg_r[l] + l;
                            D dot = D(0);
                            #pragma omp simd reduction(+:dot)
                            for (int q = 0; q <= rmax; ++q) dot += ptr[q] * wp[q];
                            y += dot;
                        }
                    } else {
                        const int lmax = std::min(span - 6, 30);
                        for (int l = 0; l <= lmax; ++l) {
                            const int rmax = std::min(30 - l, span - l - 6);
                            if (rmax < 0) continue;
                            const int rstart = 30 - rmax;
                            const D* ptr = B + h + l * w + (j - 1 - rmax);
                            const D* wp = tb.sg_r[l] + rstart;
                            D dot = D(0);
                            #pragma omp simd reduction(+:dot)
                            for (int q = 0; q <= rmax; ++q) dot += ptr[q] * wp[q];
                            y += dot;
                        }
                    }
                }
                const D mi_f = tb.B[a][d][c][em];
                const D st_f = (span >= 6) ? tb.st[a][d][c][em] * C[h + j - 1] : D(0);
                const D ei_f = (span >= 11) ? mb * tb.A[a][d][c][em] * T[j - 1] : D(0);
                const D cc = bpv * (y * mi_f + st_f + ei_f);
                C[r] = cc;
                B[r] = cc * tb.B[d][a][s[j + 1]][im];
                const D eo_val = cc * mp * tb.A[d][a][s[j + 1]][im];
                tmp[j] = eo_val;
                ext += eo_val * ep_f * E[j + 1];
            }
            E[i] = ext;
            if (!std::isfinite(static_cast<double>(ext)) || ext > hi_lim) return PF_OVERFLOW;

            D cum = D(0);
            for (int j = i + 4; j <= n; ++j) {
                cum = cum * u + tmp[j];
                O[j] = u * O[j] + cum;
                T[j] *= u;
            }
            for (int j : jlist) {
                if (j > n - 5) break;
                const D b = tmp[j];
                if (b == D(0)) continue;
                const D* src = M + (j + 1) * w;
                #pragma omp simd
                for (int r = j + 5; r <= n; ++r) T[r] += src[r] * b;
            }
            D row_max = D(0);
            D* mrow = M + k;
            for (int j = i + 4; j <= n; ++j) {
                D mv = O[j] + T[j];
                mrow[j] = mv;
                if (mv > row_max) row_max = mv;
            }
            if (!std::isfinite(static_cast<double>(row_max)) || row_max > hi_lim) return PF_OVERFLOW;
        }

        ws.last_E1 = static_cast<double>(E[1]);
        if (!std::isfinite(ws.last_E1) || E[1] > hi_chk) return PF_OVERFLOW;
        if (E[1] <= D(0) || E[1] < lo_chk) return PF_UNDERFLOW;

        // Outside pass (mark dirty until cleanly cleared at exit)
        ws.adjoint_dirty = true;
        hits.clear();
        dE[1] = D(1) / E[1];
        std::fill(O, O + n + 2, D(0));
        std::fill(T, T + n + 2, D(0));
        const D drop_d = static_cast<D>(drop_out_p);

        for (int i = 1; i <= n; ++i) {
            const int k = i * w, h = k + w;
            const int a = s[i], c = s[i + 1], im = s[i - 1];
            const D dEi = dE[i];
            dE[i + 1] += dEi * e;
            if (!std::isfinite(static_cast<double>(dE[i + 1]))) return PF_BAD_OUTSIDE;

            D dt = D(0);
            D* dM_row = dM + k;
            for (int j = n; j >= i + 4; --j) {
                D dm = dM_row[j];
                dM_row[j] = D(0);
                O[j] += dm;
                T[j] += dm;
                dt = dt * u + O[j];
                O[j] *= u;
                dt_buf[j] = dt;
            }

            const auto& jlist = ws.js[i];
            const D* bp_row = tb.bp[a];
            for (int j : jlist) {
                tmp[j] = D(0);
                const int r = k + j;
                const D Cij = C[r];
                if (Cij == D(0)) continue;
                const int span = j - i;
                const int d = s[j], em = s[j - 1];
                const D da = tb.A[d][a][s[j + 1]][im];
                const D eo_f = mp * da;
                const D b = Cij * eo_f;
                const D ep_dEi = ep_f * dEi;
                D db = dt_buf[j] + ep_dEi * E[j + 1];
                dE[j + 1] += ep_dEi * b;

                if (j <= n - 5 && b > D(0)) {
                    const D* src = M + (j + 1) * w;
                    D* dst = dM + (j + 1) * w;
                    D dot = D(0);
                    #pragma omp simd reduction(+:dot)
                    for (int rr = j + 5; rr <= n; ++rr) {
                        D tr = T[rr];
                        dot += tr * src[rr];
                        dst[rr] += tr * b;
                    }
                    db += dot;
                }

                const D mo_f = tb.B[d][a][s[j + 1]][im];
                const D dc = dC[r] + dB[r] * mo_f + db * eo_f;
                const D p_d = dc * Cij;
                const double p = static_cast<double>(p_d);
                if (!std::isfinite(p) || p > 1.15) return PF_BAD_OUTSIDE;
                if (p >= cutoff) hits.emplace_back(i, j, p);
                if (p_d < drop_d) continue;

                const D dx = dc * bp_row[d];
                if (span >= 11) tmp[j] = mb * tb.A[a][d][c][em] * dx;
                if (span >= 6) dC[h + j - 1] += dx * tb.st[a][d][c][em];
                if (span >= 7) {
                    const D dy = dx * tb.B[a][d][c][em];
                    dB[h + w + j - 1] += dy * tb.bul_i[c];
                    dB[h + j - 2] += dy * tb.sg[0][1] * static_cast<D>(pf_ex_bul[em]);
                    if (span >= 8) dB[h + w + j - 2] += dy * tb.in11_f[c][em];
                    if (span >= 36) {
                        for (int l = 0; l <= 30; ++l) {
                            const int rmax = 30 - l;
                            D* ptr = dB + h + l * w + (j - 1 - rmax);
                            const D* wp = tb.sg_r[l] + l;
                            #pragma omp simd
                            for (int q = 0; q <= rmax; ++q) ptr[q] += dy * wp[q];
                        }
                    } else {
                        const int lmax = std::min(span - 6, 30);
                        for (int l = 0; l <= lmax; ++l) {
                            const int rmax = std::min(30 - l, span - l - 6);
                            if (rmax < 0) continue;
                            const int rstart = 30 - rmax;
                            D* ptr = dB + h + l * w + (j - 1 - rmax);
                            const D* wp = tb.sg_r[l] + rstart;
                            #pragma omp simd
                            for (int q = 0; q <= rmax; ++q) ptr[q] += dy * wp[q];
                        }
                    }
                }
            }
            for (int j = i + 4; j <= n; ++j) T[j] *= u;
            for (int j : jlist) {
                if (j - i >= 11) T[j - 1] += tmp[j];
                dC[k + j] = D(0);
                dB[k + j] = D(0);
            }
            // Note: dB/dC for non-canonical inner positions are never read (B=C=0 there),
            // and dB/dC for canonical pairs are cleared right above; mark clean.
        }
        ws.adjoint_dirty = false;
        return PF_OK;
    }

    // Exact log-space inside-outside DP fallback (never overflows or underflows for any RNA)
    double posteriors_log_fallback(const std::string& seq,
                                   std::vector<std::tuple<int, int, double>>& hits,
                                   double cutoff = 1e-5) const {
        constexpr double NINF = -std::numeric_limits<double>::infinity();
        const int n = static_cast<int>(seq.size());
        PFLogWS ws;
        ws.ensure(n);
        const int w = ws.w;
        double *B = ws.B, *C = ws.C, *M = ws.M, *dM = ws.dM, *dC = ws.dC, *dB = ws.dB;
        double *O = ws.O.data(), *T = ws.T.data(), *E = ws.E.data(), *dE = ws.dE.data();
        double *tmp = ws.tmp.data(), *dt_buf = ws.dt_buf.data();
        int* s = ws.s.data();
        s[0] = s[n + 1] = 4;
        for (int i = 1; i <= n; ++i) {
            int c = base_code(seq[i - 1]);
            s[i] = (c >= 0) ? c : 4;
        }
        const int hp_cap = static_cast<int>(hp.size()) - 1;
        E[n + 1] = 0.0;

        for (int i = n; i >= 1; --i) {
            const int k = i * w, h = k + w;
            const int a = s[i], c = s[i + 1], im = s[i - 1];
            double ext = eu + E[i + 1];
            auto& jlist = ws.js[i];
            jlist.clear();
            for (int j = i + 4; j <= n; ++j) {
                const int d = s[j];
                if (!legal[a][d]) { tmp[j] = NINF; continue; }
                jlist.push_back(j);
                const int span = j - i, em = s[j - 1], r = k + j;
                double y = hp[std::min(span - 1, hp_cap)];
                if (span >= 7) {
                    const int lmax = std::min(span - 6, 30);
                    for (int l = 0; l <= lmax; ++l) {
                        const int rmax = std::min(30 - l, span - l - 6);
                        for (int q = 0; q <= rmax; ++q) {
                            if (l + q == 0) continue;
                            double wv = sl[l][q];
                            if (l == 1 && q == 0) wv += bul[c];
                            else if (l == 0 && q == 1) wv += bul[em];
                            else if (l == 1 && q == 1) wv += in11[c][em];
                            double bv = B[h + l * w + j - 1 - q];
                            if (std::isfinite(bv)) y = logadd(y, bv + wv);
                        }
                    }
                }
                double term = y + v64_B[a][d][c][em];
                if (span >= 6) {
                    double cv = C[h + j - 1];
                    if (std::isfinite(cv)) term = logadd(term, cv + stack[a][d][c][em]);
                }
                if (span >= 11 && std::isfinite(T[j - 1])) {
                    term = logadd(term, T[j - 1] + mb + mp + v64_A[a][d][c][em]);
                }
                double cc = bp[a][d] + term;
                C[r] = cc;
                B[r] = cc + v64_B[d][a][s[j + 1]][im];
                double eo_val = cc + mp + v64_A[d][a][s[j + 1]][im];
                tmp[j] = eo_val;
                ext = logadd(ext, eo_val + (ep - mp) + E[j + 1]);
            }
            E[i] = ext;
            double cum = NINF;
            for (int j = i + 4; j <= n; ++j) {
                cum = logadd(cum + mu, tmp[j]);
                O[j] = logadd(O[j] + mu, cum);
                T[j] += mu;
            }
            for (int j : jlist) {
                if (j > n - 5) break;
                double bv = tmp[j];
                if (!std::isfinite(bv)) continue;
                const double* src = M + (j + 1) * w;
                for (int rr = j + 5; rr <= n; ++rr) {
                    if (std::isfinite(src[rr])) T[rr] = logadd(T[rr], src[rr] + bv);
                }
            }
            for (int j = i + 4; j <= n; ++j) M[k + j] = logadd(O[j], T[j]);
        }

        const double logZ = E[1];
        hits.clear();
        dE[1] = -logZ;
        std::fill(O, O + n + 2, NINF);
        std::fill(T, T + n + 2, NINF);

        for (int i = 1; i <= n; ++i) {
            const int k = i * w, h = k + w;
            const int a = s[i], c = s[i + 1], im = s[i - 1];
            dE[i + 1] = logadd(dE[i + 1], dE[i] + eu);
            double dt = NINF;
            for (int j = n; j >= i + 4; --j) {
                double dm = dM[k + j];
                dM[k + j] = NINF;
                O[j] = logadd(O[j], dm);
                T[j] = logadd(T[j], dm);
                dt = logadd(dt + mu, O[j]);
                O[j] += mu;
                dt_buf[j] = dt;
            }
            for (int j : ws.js[i]) {
                tmp[j] = NINF;
                const int r = k + j;
                const double Cij = C[r];
                if (!std::isfinite(Cij)) continue;
                const int span = j - i, d = s[j], em = s[j - 1];
                const double eo_f = mp + v64_A[d][a][s[j + 1]][im];
                const double b_val = Cij + eo_f;
                const double ep_dEi = (ep - mp) + dE[i];
                double db = logadd(dt_buf[j], ep_dEi + E[j + 1]);
                dE[j + 1] = logadd(dE[j + 1], ep_dEi + b_val);
                if (j <= n - 5 && std::isfinite(b_val)) {
                    const double* src = M + (j + 1) * w;
                    double* dst = dM + (j + 1) * w;
                    for (int rr = j + 5; rr <= n; ++rr) {
                        if (std::isfinite(T[rr])) {
                            if (std::isfinite(src[rr])) db = logadd(db, T[rr] + src[rr]);
                            dst[rr] = logadd(dst[rr], T[rr] + b_val);
                        }
                    }
                }
                double dc = logadd(dC[r], dB[r] + v64_B[d][a][s[j + 1]][im]);
                dc = logadd(dc, db + eo_f);
                double lp = dc + Cij;
                double p = (lp > -700.0) ? std::exp(lp) : 0.0;
                if (p >= cutoff) hits.emplace_back(i, j, p);
                if (lp < -28.0) continue;
                double dx = dc + bp[a][d];
                if (span >= 11) tmp[j] = dx + mb + mp + v64_A[a][d][c][em];
                if (span >= 6) dC[h + j - 1] = logadd(dC[h + j - 1], dx + stack[a][d][c][em]);
                if (span >= 7) {
                    double dy = dx + v64_B[a][d][c][em];
                    const int lmax = std::min(span - 6, 30);
                    for (int l = 0; l <= lmax; ++l) {
                        const int rmax = std::min(30 - l, span - l - 6);
                        for (int q = 0; q <= rmax; ++q) {
                            if (l + q == 0) continue;
                            double wv = sl[l][q];
                            if (l == 1 && q == 0) wv += bul[c];
                            else if (l == 0 && q == 1) wv += bul[em];
                            else if (l == 1 && q == 1) wv += in11[c][em];
                            double& dbv = dB[h + l * w + j - 1 - q];
                            dbv = logadd(dbv, dy + wv);
                        }
                    }
                }
            }
            for (int j = i + 4; j <= n; ++j) T[j] += mu;
            for (int j : ws.js[i]) {
                if (j - i >= 11 && std::isfinite(tmp[j])) T[j - 1] = logadd(T[j - 1], tmp[j]);
                dC[k + j] = NINF;
                dB[k + j] = NINF;
            }
        }
        return logZ;
    }

    // Main entry point (keeps legacy signature).
    // For D=double: adaptive sc scaling with automatic retry + exact log-space fallback.
    // For D=float: tries fast scaled float (with sc retry); returns -1.0 if unsafe so caller promotes to double.
    template <typename D>
    double posteriors_impl(const std::string& seq, std::vector<std::tuple<int, int, double>>& hits,
                           PFWS<D>& ws, double cutoff = 1e-5, double drop_out_p = 1e-13) const {
        const int n = static_cast<int>(seq.size());
        ws.used_log_fallback = false;
        ws.last_attempts = 0;
        if (n < 5) {
            hits.clear();
            return eu * n;
        }
        double sc = estimate_initial_sc(seq);
        if (sizeof(D) == 4) {
            // Fast path for float: up to 3 adaptive sc attempts, never falls back to slow log here
            for (int att = 0; att < 3; ++att) {
                ws.last_attempts = att + 1;
                PFStatus st = posteriors_scaled_try<D>(seq, sc, hits, ws, cutoff, std::max(drop_out_p, 1e-10));
                if (st == PF_OK) return std::log(ws.last_E1) + sc * n;
                if (st == PF_OVERFLOW) sc += 0.30;
                else if (st == PF_UNDERFLOW) sc -= 0.25;
                else return -1.0;
                if (sc < -0.5 || sc > 2.0) return -1.0;
            }
            return -1.0;
        }

        // Exact double path: adaptive sc with bracketing/Newton step + guaranteed log-space fallback
        bool has_lo = false, has_hi = false;
        double lo_sc = -0.8, hi_sc = 2.0;
        int bad_out_retries = 0;
        for (int att = 0; att < 10; ++att) {
            ws.last_attempts = att + 1;
            PFStatus st = posteriors_scaled_try<D>(seq, sc, hits, ws, cutoff, drop_out_p);
            if (st == PF_OK) return std::log(ws.last_E1) + sc * n;
            if (st == PF_OVERFLOW) {
                has_lo = true;
                if (sc > lo_sc) lo_sc = sc;
                double nxt;
                if (std::isfinite(ws.last_E1) && ws.last_E1 > 1e200) {
                    double step = std::max(0.05, std::min(0.60, std::log(ws.last_E1) / n));
                    nxt = sc + step;
                } else {
                    nxt = has_hi ? 0.5 * (lo_sc + hi_sc) : (sc + 0.35);
                }
                if (has_hi && nxt >= hi_sc) nxt = 0.5 * (lo_sc + hi_sc);
                sc = std::min(2.0, nxt);
            } else if (st == PF_UNDERFLOW) {
                has_hi = true;
                if (sc < hi_sc) hi_sc = sc;
                double nxt;
                if (std::isfinite(ws.last_E1) && ws.last_E1 > 0.0) {
                    double step = std::min(-0.05, std::max(-0.60, std::log(ws.last_E1) / n));
                    nxt = sc + step;
                } else {
                    nxt = has_lo ? 0.5 * (lo_sc + hi_sc) : (sc - 0.35);
                }
                if (has_lo && nxt <= lo_sc) nxt = 0.5 * (lo_sc + hi_sc);
                sc = std::max(-0.8, nxt);
            } else {
                // Outside-pass overflow often happens when internal GC domain exceeds 1e235 while E[1] fits;
                // bumping sc upward centers the dynamic range (e.g. 1,000-nt half-A / half-CGCG).
                if (++bad_out_retries <= 3) {
                    double nxt = has_hi ? 0.5 * (sc + hi_sc) : (sc + 0.25);
                    if (nxt <= sc) nxt = sc + 0.20;
                    sc = std::min(2.0, nxt);
                    continue;
                }
                break;
            }
            if (has_lo && has_hi && (hi_sc - lo_sc) < 1e-3) break;
        }
        ws.used_log_fallback = true;
        return posteriors_log_fallback(seq, hits, cutoff);
    }

    // Exact external contrafold binary call for final certification (guarantees 0.00% drift vs check_design.py)
    bool contrafold_viterbi(const std::string& seq, std::string& out_struct) const {
#ifdef __EMSCRIPTEN__
        (void)seq; (void)out_struct;
        return false;
#else
        if (contrafold_bin.empty() || params_path.empty()) return false;
        char tmpl[] = "/tmp/rnanvil_cf_XXXXXX";
        int fd = mkstemp(tmpl);
        if (fd < 0) return false;
        std::string fasta = ">s\n" + seq + "\n";
        ssize_t wr = write(fd, fasta.data(), fasta.size());
        (void)wr;
        close(fd);
        std::string cmd = contrafold_bin + " predict " + tmpl + " --params " + params_path + " --viterbi 2>/dev/null";
        FILE* fp = popen(cmd.c_str(), "r");
        std::string last;
        char buf[8192];
        if (fp) {
            while (fgets(buf, sizeof(buf), fp)) {
                std::string s(buf);
                while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
                if (!s.empty()) last = s;
            }
            pclose(fp);
        }
        unlink(tmpl);
        if (static_cast<int>(last.size()) != static_cast<int>(seq.size())) return false;
        out_struct = last;
        return true;
#endif
    }

    bool contrafold_threshknot(const std::string& seq, std::string& out_struct,
                               std::vector<std::tuple<int, int, double>>* out_bpps = nullptr) const {
#ifdef __EMSCRIPTEN__
        (void)seq; (void)out_struct; (void)out_bpps;
        return false;
#else
        if (contrafold_bin.empty() || params_path.empty()) return false;
        char fa_tmpl[] = "/tmp/rnanvil_fa_XXXXXX";
        char po_tmpl[] = "/tmp/rnanvil_po_XXXXXX";
        int fd1 = mkstemp(fa_tmpl);
        int fd2 = mkstemp(po_tmpl);
        if (fd1 < 0 || fd2 < 0) {
            if (fd1 >= 0) { close(fd1); unlink(fa_tmpl); }
            if (fd2 >= 0) { close(fd2); unlink(po_tmpl); }
            return false;
        }
        close(fd2);
        std::string fasta = ">s\n" + seq + "\n";
        ssize_t wr = write(fd1, fasta.data(), fasta.size());
        (void)wr;
        close(fd1);
        std::string cmd = contrafold_bin + " predict " + fa_tmpl + " --params " + params_path +
                          " --posteriors 0.00001 " + po_tmpl + " >/dev/null 2>&1";
        int rc = system(cmd.c_str());
        unlink(fa_tmpl);
        if (rc != 0) { unlink(po_tmpl); return false; }
        std::vector<std::tuple<int, int, double>> bpps;
        std::ifstream pf(po_tmpl);
        std::string line;
        while (std::getline(pf, line)) {
            std::istringstream iss(line);
            int i = 0;
            std::string base;
            if (!(iss >> i >> base)) continue;
            std::string tok;
            while (iss >> tok) {
                size_t col = tok.find(':');
                if (col == std::string::npos) continue;
                int j = std::stoi(tok.substr(0, col));
                double p = std::stod(tok.substr(col + 1));
                bpps.emplace_back(i, j, p);
            }
        }
        pf.close();
        unlink(po_tmpl);
        auto pt = threshknot_pt(bpps, static_cast<int>(seq.size()), 0.15, 3, 2);
        out_struct = brackets_from_pt(pt);
        if (out_bpps) *out_bpps = std::move(bpps);
        return true;
#endif
    }
};

}  // namespace rnanvil
