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
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <deque>
#include <fstream>
#include <functional>
#ifdef __EMSCRIPTEN__
namespace rnanvil {
inline void solve_nupack(const Puzzle& pz, const TargetGraph&, EngineHub&, double,
                         std::atomic<bool>&, int, SolveOutcome& out,
                         const std::string& = "", bool = false) {
    out.solved = false;
    out.stage = "unsupported_engine";
    out.reasons.push_back("NuPACK is not available in WebAssembly builds: " + pz.folder);
}
}  // namespace rnanvil
#else
#include <poll.h>
#include <random>
#include <set>
#include <string>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#include <unordered_set>
#include <vector>

namespace rnanvil {

inline long current_rss_mb() {
    std::ifstream fh("/proc/self/status");
    std::string line;
    while (std::getline(fh, line)) {
        if (line.rfind("VmRSS:", 0) == 0) {
            long kb = 0;
            std::sscanf(line.c_str() + 6, "%ld", &kb);
            return kb / 1024;
        }
    }
    return 0;
}

inline double np_round2(double x) {
    return std::round(x * 100.0) / 100.0;
}

// Exact NUPACK 3.0.6 (#define MATCH_PF in ene.c: DangleEnergyWithPairs) rule:
// Every base pair bordering an exterior loop OR a multiloop (root pair, multiloop closing pair,
// or multiloop branch outer pair) receives +100,000 kcal/mol per exposed side (+200,000 total,
// +400,000 if both exterior and multiloop closing) whenever it is GU or UG.
// Hairpin, interior-loop, bulge, and stacked GU/UG pairs (not bordering ext/ML) have 0 penalty.
inline std::vector<char> compute_ext_ml_mask_pt(const std::vector<int>& pt) {
    int n = static_cast<int>(pt.size());
    std::vector<char> mask(n, 0);
    // Guard against crossing pairs (nested loops only)
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j <= i) continue;
        for (int k = i + 1; k < j; ++k) {
            if (pt[k] > j || (pt[k] >= 0 && pt[k] < i)) return mask;
        }
    }
    std::vector<int> parent(n, -1);
    std::vector<int> n_children(n, 0);
    std::vector<int> stk = {-1};
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j > i) {
            int p = stk.back();
            parent[i] = p;
            if (p >= 0) ++n_children[p];
            stk.push_back(i);
        } else if (j >= 0 && stk.size() > 1) {
            stk.pop_back();
        }
    }
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j <= i) continue;
        int p = parent[i];
        bool is_ext = (p < 0);
        bool is_ml_close = (n_children[i] >= 2);
        bool is_ml_branch = (p >= 0 && n_children[p] >= 2);
        if (is_ext || is_ml_close || is_ml_branch) {
            mask[i] = 1;
            mask[j] = 1;
        }
    }
    return mask;
}

inline std::vector<char> compute_union_ext_ml_mask(const Puzzle& pz) {
    std::vector<char> mask(pz.n, 0);
    for (size_t k = 0; k < pz.states.size(); ++k) {
        if (!pz.is_state_required(static_cast<int>(k))) continue;
        if (pz.states[k].has_pk || pz.states[k].type == "pseudoknot") continue;
        auto m = compute_ext_ml_mask_pt(pz.states[k].target_pt);
        for (int i = 0; i < pz.n; ++i) if (m[i]) mask[i] = 1;
    }
    return mask;
}

inline int count_ext_ml_gu_pt(const std::string& seq, const std::vector<int>& pt, const std::vector<char>& ext_ml) {
    int c = 0;
    int n = static_cast<int>(pt.size());
    for (int i = 0; i < n; ++i) {
        int j = pt[i];
        if (j > i && (ext_ml[i] || ext_ml[j])) {
            if (pair_kind(seq[i], seq[j]) == 2) ++c;
        }
    }
    return c;
}

inline int count_ext_ml_gu_states(const Puzzle& pz, const std::string& seq,
                                  const std::vector<std::vector<char>>& state_ext_ml) {
    int total = 0;
    for (size_t k = 0; k < pz.states.size(); ++k) {
        if (!pz.is_state_required(static_cast<int>(k))) continue;
        if (pz.states[k].has_pk || pz.states[k].type == "pseudoknot") continue;
        total += count_ext_ml_gu_pt(seq, pz.states[k].target_pt, state_ext_ml[k]);
    }
    return total;
}

// Persistent SIGSEGV-safe, timeout-safe, RSS-guarded forked worker dedicated exclusively
// to NUPACK 3.0.6 complexity-5 np_fold(seq, pseudoknot=1).
// Never mixes np_energy or complexity-3 calls inside the PK child process.
class NuPackPkForkWorker {
    pid_t child_pid = -1;
    int req_fd = -1;
    int rep_fd = -1;
    int calls_in_child = 0;
    // NUPACK 3.0.6 complexity=5 deterministically SIGSEGVs on the 2nd np_fold_pk call in the same process!
    // Forking 1 fresh child per call is ~6.5 ms/call at L=26 (300x faster than crashing + core-dumping!),
    // avoids all global-state corruption, and immediately returns all pages to the OS.
    const int max_calls_per_child = 1;
    const long max_rss_mb = 2048;
    std::unordered_set<std::string> poison_seqs;

    static bool write_all(int fd, const void* buf, size_t n) {
        const char* p = static_cast<const char*>(buf);
        size_t sent = 0;
        while (sent < n) {
            ssize_t w = ::write(fd, p + sent, n - sent);
            if (w < 0) {
                if (errno == EINTR) continue;
                return false;
            }
            if (w == 0) return false;
            sent += static_cast<size_t>(w);
        }
        return true;
    }

    static bool read_all_timeout(int fd, void* buf, size_t n, double deadline_s) {
        char* p = static_cast<char*>(buf);
        size_t got = 0;
        while (got < n) {
            double rem = deadline_s - now_sec();
            if (rem <= 0.0) return false;
            int ms = static_cast<int>(std::min(rem * 1000.0 + 1.0, 60000.0));
            struct pollfd pfd;
            pfd.fd = fd;
            pfd.events = POLLIN | POLLERR | POLLHUP;
            int pr = ::poll(&pfd, 1, ms);
            if (pr < 0) {
                if (errno == EINTR) continue;
                return false;
            }
            if (pr == 0) return false;
            ssize_t r = ::read(fd, p + got, n - got);
            if (r < 0) {
                if (errno == EINTR) continue;
                return false;
            }
            if (r == 0) return false;
            got += static_cast<size_t>(r);
        }
        return true;
    }

    bool spawn(EngineHub& hub) {
        stop_child(true);
        int to_child[2], from_child[2];
        if (::pipe(to_child) != 0) return false;
        if (::pipe(from_child) != 0) {
            ::close(to_child[0]); ::close(to_child[1]);
            return false;
        }
        pid_t pid = ::fork();
        if (pid < 0) {
            ::close(to_child[0]); ::close(to_child[1]);
            ::close(from_child[0]); ::close(from_child[1]);
            return false;
        }
        if (pid == 0) {
            ::close(to_child[1]);
            ::close(from_child[0]);
            std::signal(SIGPIPE, SIG_DFL);
            struct rlimit rl = {0, 0};
            ::setrlimit(RLIMIT_CORE, &rl);
            int rfd = to_child[0];
            int wfd = from_child[1];
            for (int iter = 0; iter < max_calls_per_child; ++iter) {
                int32_t slen = 0;
                ssize_t rr = 0;
                size_t got = 0;
                char* lp = reinterpret_cast<char*>(&slen);
                while (got < sizeof(slen)) {
                    rr = ::read(rfd, lp + got, sizeof(slen) - got);
                    if (rr <= 0) _exit(0);
                    got += static_cast<size_t>(rr);
                }
                if (slen <= 0 || slen > 1000) _exit(0);
                std::string seq(static_cast<size_t>(slen), '\0');
                got = 0;
                while (got < static_cast<size_t>(slen)) {
                    rr = ::read(rfd, &seq[got], static_cast<size_t>(slen) - got);
                    if (rr <= 0) _exit(0);
                    got += static_cast<size_t>(rr);
                }
                if (iter > 0 && current_rss_mb() > max_rss_mb) _exit(3);
                std::string dbn;
                double e = 0.0;
                int32_t ok = hub.np.fold(seq, true, dbn, e) ? 1 : 0;
                int32_t dlen = ok ? static_cast<int32_t>(dbn.size()) : 0;
                if (!write_all(wfd, &ok, sizeof(ok)) ||
                    !write_all(wfd, &e, sizeof(e)) ||
                    !write_all(wfd, &dlen, sizeof(dlen)) ||
                    (dlen > 0 && !write_all(wfd, dbn.data(), static_cast<size_t>(dlen)))) {
                    _exit(0);
                }
            }
            _exit(0);
        }
        ::close(to_child[0]);
        ::close(from_child[1]);
        child_pid = pid;
        req_fd = to_child[1];
        rep_fd = from_child[0];
        calls_in_child = 0;
        return true;
    }

    bool fold_once(EngineHub& hub, const std::string& seq, double timeout_s,
                   std::string& out_struct, double& out_e, bool& out_crashed) {
        out_crashed = false;
        if (child_pid <= 0 || calls_in_child >= max_calls_per_child) {
            if (!spawn(hub)) return false;
        }
        int32_t slen = static_cast<int32_t>(seq.size());
        double dl = now_sec() + std::max(0.2, timeout_s);
        if (!write_all(req_fd, &slen, sizeof(slen)) ||
            !write_all(req_fd, seq.data(), static_cast<size_t>(slen))) {
            out_crashed = true;
            stop_child(true);
            return false;
        }
        int32_t ok = 0, dlen = 0;
        double e = 0.0;
        if (!read_all_timeout(rep_fd, &ok, sizeof(ok), dl) ||
            !read_all_timeout(rep_fd, &e, sizeof(e), dl) ||
            !read_all_timeout(rep_fd, &dlen, sizeof(dlen), dl)) {
            out_crashed = true;
            stop_child(true);
            return false;
        }
        if (dlen < 0 || dlen > static_cast<int32_t>(seq.size()) + 4) {
            out_crashed = true;
            stop_child(true);
            return false;
        }
        std::string dbn(static_cast<size_t>(dlen), '\0');
        if (dlen > 0 && !read_all_timeout(rep_fd, &dbn[0], static_cast<size_t>(dlen), dl)) {
            out_crashed = true;
            stop_child(true);
            return false;
        }
        ++calls_in_child;
        if (calls_in_child >= max_calls_per_child) {
            stop_child(false);
        }
        if (!ok || dlen != slen) return false;
        out_struct = std::move(dbn);
        out_e = e;
        return true;
    }

public:
    ~NuPackPkForkWorker() { stop_child(true); }

    void stop_child(bool kill_hard) {
        if (req_fd >= 0) { ::close(req_fd); req_fd = -1; }
        if (rep_fd >= 0) { ::close(rep_fd); rep_fd = -1; }
        if (child_pid > 0) {
            if (kill_hard) ::kill(child_pid, SIGKILL);
            int st = 0;
            ::waitpid(child_pid, &st, 0);
            child_pid = -1;
        }
        calls_in_child = 0;
    }

    bool fold(EngineHub& hub, const std::string& seq, double timeout_s,
              std::string& out_struct, double& out_e) {
        if (poison_seqs.count(seq)) return false;
        bool had_prev = (child_pid > 0 && calls_in_child > 0);
        bool crashed = false;
        if (fold_once(hub, seq, timeout_s, out_struct, out_e, crashed)) return true;
        // Retry once on a brand-new child if the previous child had dirty global state
        if (crashed && had_prev && timeout_s >= 0.4) {
            bool crashed2 = false;
            if (fold_once(hub, seq, timeout_s, out_struct, out_e, crashed2)) return true;
            if (crashed2) {
                if (poison_seqs.size() < 4096) poison_seqs.insert(seq);
            }
        } else if (crashed) {
            if (poison_seqs.size() < 4096) poison_seqs.insert(seq);
        }
        return false;
    }
};

// Exact quota + lock + NUPACK exterior/ML no-GU helper for single-state nested targets
struct NuPackQuota {
    u1::ExactQuota eq;
    std::vector<char> ext_ml;
    std::vector<int> free_pl;     // both endpoints unlocked
    std::vector<int> half_pl;     // one locked (G or U) and NOT ext_ml (so actually wobblable!)
    int fixed_cnt[3] = {0, 0, 0}; // GC, AU, GU forced by locks or ext_ml half-locks
    int wob_g_cnt = 0;
    int wob_u_cnt = 0;
    int free_ext_ml_cnt = 0;
    int free_int_cnt = 0;

    static NuPackQuota build(const Puzzle& pz, const TargetGraph& g, const std::vector<char>& ext_ml_mask) {
        NuPackQuota nq;
        nq.eq = u1::ExactQuota::build(pz, g);
        nq.ext_ml = ext_ml_mask;
        for (const auto& pr : g.pairs_0) {
            int i = pr.first, j = pr.second;
            bool li = pz.locked[i], lj = pz.locked[j];
            bool em = (nq.ext_ml[i] != 0 || nq.ext_ml[j] != 0);
            if (!li && !lj) {
                nq.free_pl.push_back(i);
                if (em) ++nq.free_ext_ml_cnt;
                else ++nq.free_int_cnt;
            } else if (li && lj) {
                int k = pair_kind(pz.begin_seq[i], pz.begin_seq[j]);
                if (k >= 0 && k < 3) ++nq.fixed_cnt[k];
            } else {
                char lb = li ? pz.begin_seq[i] : pz.begin_seq[j];
                if (lb == 'C' || (lb == 'G' && em)) ++nq.fixed_cnt[0];
                else if (lb == 'A' || (lb == 'U' && em)) ++nq.fixed_cnt[1];
                else if (lb == 'G') { nq.half_pl.push_back(i); ++nq.wob_g_cnt; }
                else if (lb == 'U') { nq.half_pl.push_back(i); ++nq.wob_u_cnt; }
            }
        }
        int min_k[3] = {nq.fixed_cnt[0], nq.fixed_cnt[1], nq.fixed_cnt[2]};
        int max_k[3] = {
            nq.fixed_cnt[0] + static_cast<int>(nq.free_pl.size()) + nq.wob_g_cnt,
            nq.fixed_cnt[1] + static_cast<int>(nq.free_pl.size()) + nq.wob_u_cnt,
            nq.fixed_cnt[2] + nq.free_int_cnt + nq.wob_g_cnt + nq.wob_u_cnt
        };
        for (int k = 0; k < 3; ++k) {
            nq.eq.qb.lo[k] = std::max(nq.eq.qb.lo[k], min_k[k]);
            nq.eq.qb.hi[k] = std::min(nq.eq.qb.hi[k], max_k[k]);
        }
        for (int pass = 0; pass < 3; ++pass) {
            for (int k = 0; k < 3; ++k) {
                int j1 = (k + 1) % 3, j2 = (k + 2) % 3;
                nq.eq.qb.lo[k] = std::max(nq.eq.qb.lo[k], nq.eq.qb.n_pairs - nq.eq.qb.hi[j1] - nq.eq.qb.hi[j2]);
                nq.eq.qb.hi[k] = std::min(nq.eq.qb.hi[k], nq.eq.qb.n_pairs - nq.eq.qb.lo[j1] - nq.eq.qb.lo[j2]);
            }
        }
        return nq;
    }

    inline bool forbids_gu(int i, int j) const {
        return !ext_ml.empty() && (ext_ml[i] != 0 || ext_ml[j] != 0);
    }

    inline bool pair_can_be_kind(const Puzzle& pz, const TargetGraph& g, int i, int nk) const {
        int j = g.pt0[i];
        if (nk == 2 && forbids_gu(i, j)) return false;
        return eq.pair_can_be_kind(pz, g, i, nk);
    }

    inline int pair_kind_choices(const Puzzle& pz, const TargetGraph& g, int i, int out_nk[3]) const {
        int n = 0;
        for (int nk = 0; nk < 3; ++nk) {
            if (eq.qb.hi[nk] > 0 && pair_can_be_kind(pz, g, i, nk)) out_nk[n++] = nk;
        }
        return n;
    }

    inline bool assign_pair_chars(const Puzzle& pz, int i, int j, int nk, int o, char& oa, char& ob) const {
        if (nk == 2 && forbids_gu(i, j)) return false;
        return eq.assign_pair_chars(pz, i, j, nk, o, oa, ob);
    }

    inline int total_viol(const Puzzle& pz, const TargetGraph& g, const std::string& seq) const {
        int v = eq.total_viol(pz, g, seq);
        if (!ext_ml.empty()) v += 100 * count_ext_ml_gu_pt(seq, g.pt0, ext_ml);
        return v;
    }

    inline bool is_feasible(const Puzzle& pz, const TargetGraph& g, const std::string& seq) const {
        return total_viol(pz, g, seq) == 0;
    }
};

struct NpRivalItem {
    std::string st;
    std::vector<int> pt0;
    std::vector<std::pair<int, int>> pairs;
    bool has_apt = false;
};

struct NpState {
    bool solved = false;
    std::string seq;
    std::string pred;
    std::vector<int> pred_pt;
    int bp = 999999;
    int tviol = 999999;
    double gap = 1e9;
    double et = 1e9;
    std::string stage;
    std::vector<std::string> reasons;
};

struct SingleNpContext {
    const Puzzle& pz;
    const TargetGraph& g;
    const NuPackQuota& nq;
    const std::vector<LoopMotif>& motifs;
    const std::vector<std::vector<int>>& pos_to_motifs;
    const std::vector<double>& need_w;
    const std::vector<double>& donor_w;
    EngineHub& hub;
    bool is_apt = false;
    bool is_old_apt = false;
    bool target_has_apt = false;
    double apt_bonus = 0.0;
    std::deque<NpRivalItem> rivals;
    size_t max_rivals = 96;
    std::unordered_set<std::string> folded_seen;
    int* evals_ptr = nullptr;
    std::atomic<bool>& stop_flag;
    const long max_rss_mb = 2048;

    SingleNpContext(const Puzzle& pz_, const TargetGraph& g_, const NuPackQuota& nq_,
                    const std::vector<LoopMotif>& motifs_,
                    const std::vector<std::vector<int>>& p2m_,
                    const std::vector<double>& nw_, const std::vector<double>& dw_,
                    EngineHub& hub_, std::atomic<bool>& stop_, int* evals_p = nullptr)
        : pz(pz_), g(g_), nq(nq_), motifs(motifs_), pos_to_motifs(p2m_),
          need_w(nw_), donor_w(dw_), hub(hub_), evals_ptr(evals_p), stop_flag(stop_) {
        const auto& st0 = pz.states[0];
        if (st0.uses_loop_site()) {
            is_apt = true;
            apt_bonus = st0.bonus_pos * 0.01;
            target_has_apt = st0.loop.valid && has_site(g.pt0, st0.loop);
        } else if (st0.uses_old_site()) {
            is_old_apt = true;
            apt_bonus = -old_site_bonus_kcal(st0);
            target_has_apt = has_old_site(g.pt0, st0);
        }
    }

    inline bool rss_ok() const { return current_rss_mb() <= max_rss_mb; }

    inline void add_rival(const std::string& st, const std::vector<int>& pt0) {
        if (st == pz.states[0].target) return;
        for (auto it = rivals.begin(); it != rivals.end(); ++it) {
            if (it->st == st) {
                if (it + 1 != rivals.end()) {
                    NpRivalItem tmp = std::move(*it);
                    rivals.erase(it);
                    rivals.push_back(std::move(tmp));
                }
                return;
            }
        }
        NpRivalItem rv;
        rv.st = st;
        rv.pt0 = pt0;
        for (int i = 0; i < pz.n; ++i) if (pt0[i] > i) rv.pairs.push_back({i, pt0[i]});
        rv.has_apt = is_apt && has_site(pt0, pz.states[0].loop);
        if (rivals.size() >= max_rivals) rivals.pop_front();
        rivals.push_back(std::move(rv));
    }

    inline double target_energy(const std::string& seq) {
        for (const auto& bp : g.pairs_0) {
            if (!is_canonical(seq[bp.first], seq[bp.second])) return 1e9;
            if (nq.forbids_gu(bp.first, bp.second) && pair_kind(seq[bp.first], seq[bp.second]) == 2) return 1e9;
        }
        double e = np_round2(hub.np.energy(seq, pz.states[0].target));
        if (target_has_apt) e = np_round2(e - apt_bonus);
        return e;
    }

    inline bool screen(const std::string& seq, double cutoff_gp, double& out_gp, double& out_et) {
        for (const auto& bp : g.pairs_0) {
            if (!is_canonical(seq[bp.first], seq[bp.second])) { out_gp = 1e9; out_et = 1e9; return false; }
            if (nq.forbids_gu(bp.first, bp.second) && pair_kind(seq[bp.first], seq[bp.second]) == 2) {
                out_gp = 1e9; out_et = 1e9; return false;
            }
        }
        double et = np_round2(hub.np.energy(seq, pz.states[0].target));
        if (target_has_apt) et = np_round2(et - apt_bonus);
        if (et > 50000.0) { out_gp = 1e9; out_et = et; return false; }
        out_et = et;
        double worst_gp = -1e9;
        for (auto it = rivals.rbegin(); it != rivals.rend(); ++it) {
            bool can = true;
            for (const auto& bp : it->pairs) {
                if (!is_canonical(seq[bp.first], seq[bp.second])) { can = false; break; }
            }
            if (!can) continue;
            double er = np_round2(hub.np.energy(seq, it->st));
            if (it->has_apt) er = np_round2(er - apt_bonus);
            if (er > 50000.0) continue; // rival disallowed by NUPACK ext/ML GU rule
            double gp = et - er;
            if (gp > worst_gp) {
                worst_gp = gp;
                if (worst_gp > cutoff_gp + 1e-5) {
                    out_gp = worst_gp;
                    return false;
                }
            }
        }
        out_gp = worst_gp;
        return true;
    }

    inline bool fold_eval(const std::string& seq, NpState& st, const char* tag = "") {
        st = NpState{};
        st.seq = seq;
        st.stage = tag;
        double ep = 0.0;
        bool ok = false;
        if (is_apt) {
            const auto& lp = pz.states[0].loop;
            ok = hub.np.fold_site(seq, lp.i - 1, lp.p - 1, lp.j - 1, lp.q - 1,
                                  pz.states[0].bonus_pos, st.pred, ep);
        } else {
            ok = hub.np.fold(seq, false, st.pred, ep);
            if (ok && is_old_apt) {
                st.pred = hub.np.old_site_fold(seq, pz.states[0], st.pred);
                ep = hub.state_energy(pz, seq, 0, st.pred);
            }
        }
        ep = np_round2(ep);
        if (evals_ptr) ++(*evals_ptr);
        if (!ok || static_cast<int>(st.pred.size()) != pz.n) return false;
        try { st.pred_pt = pair_table(st.pred); } catch (...) { return false; }
        add_rival(st.pred, st.pred_pt);
        st.bp = bp_distance(g.pt0, st.pred_pt);
        st.tviol = nq.total_viol(pz, g, seq);
        st.et = target_energy(seq);
        st.gap = (st.et < 50000.0) ? np_round2(std::max(0.0, st.et - ep)) : 1e9;
        if (st.bp == 0 && st.tviol == 0) {
            auto fails = check_failures(pz, seq, {st.pred});
            if (fails.empty()) {
                st.solved = true;
                return true;
            }
            st.reasons = std::move(fails);
        } else {
            if (st.bp > 0) st.reasons.push_back("SHAPE,0: pred != target");
            if (st.tviol > 0) {
                auto fails = check_failures(pz, seq, {st.pred});
                for (auto& f : fails) if (f.rfind("SHAPE", 0) != 0) st.reasons.push_back(std::move(f));
            }
        }
        return true;
    }

    inline bool remember_folded(const std::string& s) {
        if (folded_seen.size() > 16384) folded_seen.clear();
        return folded_seen.insert(s).second;
    }

    inline bool better(const NpState& a, const NpState& b) const {
        if (a.solved != b.solved) return a.solved;
        if (a.solved) return false;
        if (a.tviol != b.tviol) return a.tviol < b.tviol;
        if (a.bp != b.bp) return a.bp < b.bp;
        if (std::fabs(a.gap - b.gap) > 1e-6) return a.gap < b.gap;
        return a.et < b.et - 1e-6;
    }
};

// Build a NuPACK-feasible opening respecting locks, half-locks, ext/ML no-GU, quotas, and CONSECUTIVE_*
inline std::string make_nupack_opening(const Puzzle& pz, const TargetGraph& g, const NuPackQuota& nq,
                                       std::mt19937_64& rng, int variant = 0) {
    static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
    std::string seq = pz.begin_seq;
    for (int i = 0; i < pz.n; ++i) if (base_code(seq[i]) < 0) seq[i] = 'A';

    int cnt[3] = {0, 0, 0};
    for (const auto& pr : g.pairs_0) {
        int i = pr.first, j = pr.second;
        bool li = pz.locked[i], lj = pz.locked[j];
        bool em = nq.forbids_gu(i, j);
        if (li && lj) {
            int k = pair_kind(seq[i], seq[j]);
            if (k >= 0 && k < 3) ++cnt[k];
        } else if (li || lj) {
            char lb = li ? seq[i] : seq[j];
            int free_pos = li ? j : i;
            if (lb == 'C') { seq[free_pos] = 'G'; ++cnt[0]; }
            else if (lb == 'A') { seq[free_pos] = 'U'; ++cnt[1]; }
            else if (lb == 'G') {
                if (em) { seq[free_pos] = 'C'; ++cnt[0]; }
                else { seq[free_pos] = 'C'; ++cnt[0]; }
            } else if (lb == 'U') {
                if (em) { seq[free_pos] = 'A'; ++cnt[1]; }
                else { seq[free_pos] = 'A'; ++cnt[1]; }
            }
        } else {
            seq[i] = 'A'; seq[j] = 'U';
        }
    }

    // Target pair counts for free pairs (prioritize GC up to hi[0], then AU, then GU strictly on interior!)
    int rem_free = static_cast<int>(nq.free_pl.size());
    int cap_gc = std::max(0, nq.eq.qb.hi[0] - cnt[0]);
    int cap_au = std::max(0, nq.eq.qb.hi[1] - cnt[1]);
    int cap_gu = std::max(0, nq.eq.qb.hi[2] - cnt[2]);
    int need_gc = std::max(0, nq.eq.qb.lo[0] - cnt[0]);
    int need_au = std::max(0, nq.eq.qb.lo[1] - cnt[1]);
    int need_gu = std::max(0, nq.eq.qb.lo[2] - cnt[2]);

    // Half-locked wobble pairs can absorb GU demand (leaving more GC/AU for free closing/ext_ml pairs!)
    int wob_g_rem = nq.wob_g_cnt;
    int wob_u_rem = nq.wob_u_cnt;
    int free_int_rem = nq.free_int_cnt;

    // First choose how many free pairs are GC / AU / GU vs half-locked wobbles
    int free_gu_max = std::min(cap_gu, free_int_rem);
    int wob_gu_max = std::min(cap_gu, wob_g_rem + wob_u_rem);
    int target_gc_total = std::min(nq.eq.qb.hi[0], std::max(nq.eq.qb.lo[0],
        nq.eq.qb.n_pairs - nq.eq.qb.lo[1] - nq.eq.qb.lo[2]));
    // Diversify GC slightly downward on variants
    if (target_gc_total > nq.eq.qb.lo[0] && (variant % 5 == 2)) {
        target_gc_total = nq.eq.qb.lo[0] + ((target_gc_total - nq.eq.qb.lo[0]) * 3) / 4;
    } else if (target_gc_total > nq.eq.qb.lo[0] && (variant % 5 == 4)) {
        target_gc_total = nq.eq.qb.lo[0] + (target_gc_total - nq.eq.qb.lo[0]) / 2;
    }
    int want_gc_free = std::max(0, std::min({cap_gc, rem_free, target_gc_total - cnt[0]}));
    // If GC exceeds cap using half-locked G's as GC, wobble excess half-locked G's to GU first!
    int excess_gc = std::max(0, cnt[0] - nq.eq.qb.hi[0]);
    // Order half-locked wobble G's & U's: interior of long stems first
    std::vector<int> hl_g, hl_u;
    for (int i : nq.half_pl) {
        int j = g.pt0[i];
        char lb = pz.locked[i] ? seq[i] : seq[j];
        if (lb == 'G') hl_g.push_back(i);
        else if (lb == 'U') hl_u.push_back(i);
    }
    auto stem_rank = [&](int i) -> int {
        int sid = g.pair_to_stem[i];
        if (sid < 0) return 0;
        const auto& st = g.stems[sid];
        int len = static_cast<int>(st.pairs.size());
        bool is_end = (st.pairs.front().first == i || st.pairs.back().first == i);
        return len * 10 + (is_end ? 0 : 25);
    };
    std::shuffle(hl_g.begin(), hl_g.end(), rng);
    std::stable_sort(hl_g.begin(), hl_g.end(), [&](int a, int b) { return stem_rank(a) > stem_rank(b); });
    std::shuffle(hl_u.begin(), hl_u.end(), rng);
    std::stable_sort(hl_u.begin(), hl_u.end(), [&](int a, int b) { return stem_rank(a) > stem_rank(b); });

    int wob_g_used = 0, wob_u_used = 0;
    for (int i : hl_g) {
        bool want = (excess_gc > 0) || (need_gu > 0 && wob_g_used < cap_gu &&
                    (variant % 2 == 0 || free_int_rem < need_gu));
        if (!want) continue;
        if (cnt[2] >= nq.eq.qb.hi[2]) break;
        if (cnt[0] <= nq.eq.qb.lo[0]) break;
        int j = g.pt0[i];
        int fp = pz.locked[i] ? j : i;
        seq[fp] = 'U';
        --cnt[0]; ++cnt[2]; ++wob_g_used;
        if (excess_gc > 0) --excess_gc;
        if (need_gu > 0) --need_gu;
    }
    for (int i : hl_u) {
        bool want = (cnt[1] > nq.eq.qb.hi[1]) || (need_gu > free_int_rem && cnt[2] < nq.eq.qb.hi[2]);
        if (!want) continue;
        if (cnt[1] <= nq.eq.qb.lo[1]) break;
        int j = g.pt0[i];
        int fp = pz.locked[i] ? j : i;
        seq[fp] = 'G';
        --cnt[1]; ++cnt[2]; ++wob_u_used;
        if (need_gu > 0) --need_gu;
    }
    (void)wob_gu_max; (void)free_gu_max; (void)cap_au; (void)need_gc; (void)need_au;

    // Assign free pairs: sort ext_ml + closing/short-stem first (GC priority); interior long stems last (GU priority)
    std::vector<int> idx = nq.free_pl;
    std::shuffle(idx.begin(), idx.end(), rng);
    std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) {
        int ja = g.pt0[a], jb = g.pt0[b];
        int em_a = nq.forbids_gu(a, ja) ? -100 : 0;
        int em_b = nq.forbids_gu(b, jb) ? -100 : 0;
        int sa = g.pair_to_stem[a], sb = g.pair_to_stem[b];
        bool ca = std::binary_search(g.closing_lefts.begin(), g.closing_lefts.end(), a);
        bool cb = std::binary_search(g.closing_lefts.begin(), g.closing_lefts.end(), b);
        int lena = (sa >= 0) ? static_cast<int>(g.stems[sa].pairs.size()) : 99;
        int lenb = (sb >= 0) ? static_cast<int>(g.stems[sb].pairs.size()) : 99;
        int score_a = em_a + (ca ? 0 : 12) + std::min(lena, 6);
        int score_b = em_b + (cb ? 0 : 12) + std::min(lenb, 6);
        return score_a < score_b;
    });

    int rem_cap_gc = std::max(0, nq.eq.qb.hi[0] - cnt[0]);
    int rem_need_gu = std::max(0, nq.eq.qb.lo[2] - cnt[2]);
    int rem_need_au = std::max(0, nq.eq.qb.lo[1] - cnt[1]);
    int rem_cap_au = std::max(0, nq.eq.qb.hi[1] - cnt[1]);
    int rem_cap_gu = std::max(0, nq.eq.qb.hi[2] - cnt[2]);

    int free_gc = std::min({rem_cap_gc, rem_free - rem_need_gu - rem_need_au, want_gc_free});
    free_gc = std::max(free_gc, std::max(0, nq.eq.qb.lo[0] - cnt[0]));
    free_gc = std::min(free_gc, std::min(rem_cap_gc, rem_free));
    int left_after_gc = rem_free - free_gc;
    int free_gu = std::min({rem_cap_gu, free_int_rem, std::max(rem_need_gu, left_after_gc - rem_cap_au)});
    free_gu = std::max(0, free_gu);
    int free_au = rem_free - free_gc - free_gu;
    if (free_au > rem_cap_au) {
        int shift = free_au - rem_cap_au;
        int add_gu = std::min({shift, rem_cap_gu - free_gu, free_int_rem - free_gu});
        free_gu += add_gu; free_au -= add_gu; shift -= add_gu;
        int add_gc = std::min(shift, rem_cap_gc - free_gc);
        free_gc += add_gc; free_au -= add_gc;
    }

    std::vector<int> ptype(pz.n, 1);
    int agc = 0, agu = 0;
    for (int i : idx) {
        if (agc < free_gc) { ptype[i] = 0; ++agc; }
    }
    for (auto it = idx.rbegin(); it != idx.rend(); ++it) {
        int i = *it;
        if (ptype[i] == 1 && agu < free_gu && !nq.forbids_gu(i, g.pt0[i])) {
            ptype[i] = 2; ++agu;
        }
    }
    // If still short on GU, wobble additional half-locked G/U pairs
    for (int i : hl_g) {
        if (agu >= free_gu) break;
        int j = g.pt0[i]; int fp = pz.locked[i] ? j : i;
        if (seq[fp] == 'C' && cnt[0] + agc > nq.eq.qb.lo[0] && cnt[2] + agu < nq.eq.qb.hi[2]) {
            seq[fp] = 'U'; --cnt[0]; ++cnt[2]; ++agu;
        }
    }

    std::uniform_real_distribution<double> uni(0.0, 1.0);
    std::uniform_int_distribution<int> bit(0, 1);
    std::unordered_set<int> free_set(nq.free_pl.begin(), nq.free_pl.end());
    for (const auto& st : g.stems) {
        int orient = bit(rng);
        for (const auto& pr : st.pairs) {
            if (!free_set.count(pr.first)) continue;
            if (uni(rng) < 0.72) orient ^= 1;
            int k = ptype[pr.first];
            seq[pr.first] = KP[k][orient][0];
            seq[pr.second] = KP[k][orient][1];
        }
    }

    // Unpaired bases: C is inert under pure AU, A is safest with GC/GU
    for (int u : g.unpaired_0) {
        if (pz.locked[u]) continue;
        char b = nq.eq.qb.sample_unpaired(rng, (variant % 3 != 1));
        if (nq.eq.qb.has_consec && u > 0 && seq[u - 1] == b) {
            int bc = base_code(b);
            if (bc >= 0 && pz.con.max_consec[bc] > 0 && pz.con.max_consec[bc] <= 2) {
                b = (b == 'A') ? 'C' : 'A';
            }
        }
        seq[u] = b;
    }
    return seq;
}

// Repair an arbitrary sequence (e.g. from Vienna2 surrogate or --init-seq) into a NuPACK-feasible
// sequence respecting locks, ext/ML no-GU, GC/GU/AU quotas (including half-locked wobbles!),
// and CONSECUTIVE_* caps while minimizing exact np_energy ΔE (and rival gap Δ when rivals exist).
inline std::string repair_np_seed(const std::string& raw_seq, SingleNpContext& ctx,
                                  int strategy, std::mt19937_64& rng) {
    const Puzzle& pz = ctx.pz;
    const TargetGraph& g = ctx.g;
    const NuPackQuota& nq = ctx.nq;
    int n = pz.n;

    std::string seq = raw_seq;
    if (static_cast<int>(seq.size()) != n) seq.assign(n, 'A');
    for (int i = 0; i < n; ++i) {
        char c = static_cast<char>(std::toupper(static_cast<unsigned char>(seq[i])));
        if (c == 'T') c = 'U';
        if (base_code(c) < 0) c = 'A';
        seq[i] = pz.locked[i] ? pz.begin_seq[i] : c;
    }

    static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};

    // Step 1: Fix non-canonical target pairs
    int cnt[3] = {0, 0, 0};
    count_pairs(seq, g.pt0, cnt[0], cnt[1], cnt[2]);
    for (const auto& pr : g.pairs_0) {
        int i = pr.first, j = pr.second;
        if (is_canonical(seq[i], seq[j])) continue;
        if (pz.locked[i] && pz.locked[j]) continue;
        int nks[3]; int nn = nq.pair_kind_choices(pz, g, i, nks);
        if (nn == 0) continue;
        char na = seq[i], nb = seq[j];
        int bk = nks[0];
        for (int idx = 0; idx < nn; ++idx) {
            int nk = nks[idx];
            if (cnt[nk] < nq.eq.qb.hi[nk]) { bk = nk; break; }
        }
        if (nq.assign_pair_chars(pz, i, j, bk, 0, na, nb)) {
            seq[i] = na; seq[j] = nb; ++cnt[bk];
        }
    }

    // Step 2: Eliminate ANY ext/ML GU/UG pairs (NuPACK +200,000 bug!)
    // Prefer swapping with interior GC/AU donor to preserve pair quotas; fallback to direct GC/AU change.
    for (const auto& pr : g.pairs_0) {
        int i = pr.first, j = pr.second;
        if (!nq.forbids_gu(i, j)) continue;
        if (pair_kind(seq[i], seq[j]) != 2) continue;
        if (pz.locked[i] && pz.locked[j]) continue;
        if (pz.locked[i] || pz.locked[j]) {
            int fp = pz.locked[i] ? j : i;
            char lb = pz.locked[i] ? seq[i] : seq[j];
            if (lb == 'G') seq[fp] = 'C';
            else if (lb == 'U') seq[fp] = 'A';
            continue;
        }
        // Try swapping with an interior non-ext_ml GC/AU donor first
        bool swapped = false;
        double best_e = 1e18;
        std::string best_s;
        for (int d : nq.free_pl) {
            if (d == i) continue;
            int dj = g.pt0[d];
            if (nq.forbids_gu(d, dj)) continue;
            int dk = pair_kind(seq[d], seq[dj]);
            if (dk != 0 && dk != 1) continue;
            char da = seq[d], db = seq[dj];
            for (int fl = 0; fl < 4; ++fl) {
                std::string c = seq;
                c[i] = (fl & 1) ? db : da; c[j] = (fl & 1) ? da : db;
                c[d] = (fl & 2) ? 'U' : 'G'; c[dj] = (fl & 2) ? 'G' : 'U';
                double e = ctx.target_energy(c);
                if (e < best_e) { best_e = e; best_s = std::move(c); swapped = true; }
            }
        }
        if (swapped) {
            seq = std::move(best_s);
            continue;
        }
        // Fallback: change directly to GC or AU (whichever fits quota / lowest energy)
        count_pairs(seq, g.pt0, cnt[0], cnt[1], cnt[2]);
        int pick_k = (cnt[1] < nq.eq.qb.hi[1]) ? 1 : 0;
        if (cnt[0] < nq.eq.qb.lo[0]) pick_k = 0;
        double be = 1e18;
        std::string bs = seq;
        for (int nk : {0, 1}) {
            if (nk != pick_k && cnt[nk] >= nq.eq.qb.hi[nk]) continue;
            for (int o = 0; o < 2; ++o) {
                std::string c = seq;
                c[i] = KP[nk][o][0]; c[j] = KP[nk][o][1];
                double e = ctx.target_energy(c);
                if (e < be) { be = e; bs = std::move(c); }
            }
        }
        seq = std::move(bs);
    }

    // Step 3: Repair pair-count quota violations using BOTH free pairs AND half-locked wobbles!
    std::vector<int> mod_pl;
    mod_pl.reserve(nq.free_pl.size() + nq.half_pl.size());
    for (int i : nq.free_pl) mod_pl.push_back(i);
    for (int i : nq.half_pl) mod_pl.push_back(i);

    int max_iters = static_cast<int>(g.pairs_0.size()) * 2 + 16;
    for (int iter = 0; iter < max_iters; ++iter) {
        count_pairs(seq, g.pt0, cnt[0], cnt[1], cnt[2]);
        int viol = nq.eq.pair_viol_cnt(cnt);
        if (viol == 0) break;

        double cur_et = ctx.target_energy(seq);
        double cur_gp = -1e9;
        if (cur_et < 50000.0 && !ctx.rivals.empty()) ctx.screen(seq, 1e9, cur_gp, cur_et);

        struct Mc { int dv; double sc; int i; char a, b; };
        std::vector<Mc> cands;
        cands.reserve(mod_pl.size() * 4);
        for (int i : mod_pl) {
            int j = g.pt0[i];
            int ok = pair_kind(seq[i], seq[j]);
            if (ok < 0) continue;
            bool old_excess = (cnt[ok] > nq.eq.qb.hi[ok]);
            int nks[3]; int nn = nq.pair_kind_choices(pz, g, i, nks);
            for (int idx = 0; idx < nn; ++idx) {
                int nk = nks[idx];
                if (nk == ok) continue;
                int tcnt[3] = {cnt[0], cnt[1], cnt[2]};
                --tcnt[ok]; ++tcnt[nk];
                int dv = nq.eq.pair_viol_cnt(tcnt) - viol;
                if (dv >= 0) continue;
                bool is_half = (pz.locked[i] != pz.locked[j]);
                int max_o = is_half ? 1 : 2;
                char oa = seq[i], ob = seq[j];
                for (int o = 0; o < max_o; ++o) {
                    char na, nb;
                    if (!nq.assign_pair_chars(pz, i, j, nk, o, na, nb)) continue;
                    seq[i] = na; seq[j] = nb;
                    double nt = ctx.target_energy(seq);
                    double det = (cur_et < 50000.0 && nt < 50000.0) ? (nt - cur_et) : 0.0;
                    double dgp = 0.0;
                    if (!ctx.rivals.empty() && strategy != 1 && nt < 50000.0) {
                        double ngp = -1e9, dummy = 0.0;
                        ctx.screen(seq, 1e9, ngp, dummy);
                        if (ngp > -1e8 && cur_gp > -1e8) dgp = ngp - cur_gp;
                    }
                    double sc = det + (old_excess ? 0.0 : 0.15);
                    if (strategy == 0) sc += 0.55 * dgp;
                    else if (strategy == 1) sc += 1.4 * ctx.need_w[i] - 0.5 * ctx.donor_w[i];
                    else sc += 0.55 * dgp + std::uniform_real_distribution<double>(0.0, 0.8)(rng);
                    cands.push_back({dv, sc, i, na, nb});
                }
                seq[i] = oa; seq[j] = ob;
            }
        }
        if (cands.empty()) break;
        std::sort(cands.begin(), cands.end(), [](const Mc& x, const Mc& y) {
            if (x.dv != y.dv) return x.dv < y.dv;
            return x.sc < y.sc;
        });
        seq[cands[0].i] = cands[0].a;
        seq[g.pt0[cands[0].i]] = cands[0].b;
    }

    // Step 4: Repair CONSECUTIVE_* violations without breaking locks, ext/ML, or pair counts
    if (nq.eq.qb.has_consec) {
        for (int iter = 0; iter < n * 2; ++iter) {
            int cv = 0;
            if (check_consec_ok(seq, pz.con.max_consec, &cv)) break;
            int run_c = -1, run_len = 0, bad_pos = -1;
            for (int i = 0; i < n; ++i) {
                int c = base_code(seq[i]);
                if (c == run_c) ++run_len;
                else { run_c = c; run_len = 1; }
                if (c >= 0 && pz.con.max_consec[c] > 0 && run_len >= pz.con.max_consec[c]) {
                    bad_pos = i; break;
                }
            }
            if (bad_pos < 0) break;
            int run_start = std::max(0, bad_pos - run_len + 1);
            int best_cv = cv;
            double best_et = 1e18;
            std::string best_s;
            for (int p = run_start; p <= bad_pos; ++p) {
                if (pz.locked[p]) continue;
                if (g.pt0[p] < 0) {
                    char old = seq[p];
                    for (char nb : {'A', 'C', 'G', 'U'}) {
                        if (nb == old) continue;
                        seq[p] = nb;
                        int ncv = 0; check_consec_ok(seq, pz.con.max_consec, &ncv);
                        if (ncv < best_cv || (ncv == best_cv && ctx.target_energy(seq) < best_et - 1e-6)) {
                            best_cv = ncv; best_et = ctx.target_energy(seq); best_s = seq;
                        }
                    }
                    seq[p] = old;
                } else {
                    int l = std::min(p, g.pt0[p]), r = std::max(p, g.pt0[p]);
                    if (!pz.locked[l] && !pz.locked[r] && seq[l] != seq[r]) {
                        std::swap(seq[l], seq[r]);
                        int ncv = 0; check_consec_ok(seq, pz.con.max_consec, &ncv);
                        if (ncv < best_cv) { best_cv = ncv; best_et = ctx.target_energy(seq); best_s = seq; }
                        std::swap(seq[l], seq[r]);
                    }
                }
            }
            if (!best_s.empty()) { seq = std::move(best_s); continue; }
            bool changed = false;
            for (int p = run_start; p <= bad_pos && !changed; ++p) {
                if (g.pt0[p] < 0) continue;
                int i1 = std::min(p, g.pt0[p]), j1 = std::max(p, g.pt0[p]);
                if (pz.locked[i1] || pz.locked[j1]) continue;
                int k1 = pair_kind(seq[i1], seq[j1]);
                for (int i2 : nq.free_pl) {
                    if (i2 == i1) continue;
                    int j2 = g.pt0[i2];
                    int k2 = pair_kind(seq[i2], seq[j2]);
                    if (k2 == k1) continue;
                    if (k2 == 2 && nq.forbids_gu(i1, j1)) continue;
                    if (k1 == 2 && nq.forbids_gu(i2, j2)) continue;
                    char a1 = seq[i1], b1 = seq[j1], a2 = seq[i2], b2 = seq[j2];
                    for (int fl = 0; fl < 4; ++fl) {
                        seq[i1] = (fl & 1) ? b2 : a2; seq[j1] = (fl & 1) ? a2 : b2;
                        seq[i2] = (fl & 2) ? b1 : a1; seq[j2] = (fl & 2) ? a1 : b1;
                        int ncv = 0; check_consec_ok(seq, pz.con.max_consec, &ncv);
                        if (ncv < cv) { changed = true; break; }
                        seq[i1] = a1; seq[j1] = b1; seq[i2] = a2; seq[j2] = b2;
                    }
                    if (changed) break;
                }
            }
            if (!changed) break;
        }
    }
    return seq;
}

struct NpDefectNb {
    std::vector<int> defect_pos;
    std::vector<char> is_defect;
    std::vector<int> nb_u;
    std::vector<int> nb_pl;
    std::vector<int> nb_half;
    std::vector<int> extra_u;      // unpaired target positions forming extra pairs in pred
    std::vector<int> bad_loops;
    std::vector<int> all_donors[3];
};

inline NpDefectNb build_np_defect_nb(const SingleNpContext& ctx, const std::string& seq,
                                     const NpState& cur, int radius = 3) {
    NpDefectNb nb;
    int n = ctx.pz.n;
    const auto& tpt = ctx.g.pt0;
    const auto& ppt = cur.pred_pt;
    nb.is_defect.assign(n, 0);

    for (int i = 0; i < n; ++i) {
        if (i >= static_cast<int>(ppt.size()) || ppt[i] != tpt[i]) {
            nb.is_defect[i] = 1;
            if (tpt[i] >= 0) nb.is_defect[tpt[i]] = 1;
            if (i < static_cast<int>(ppt.size()) && ppt[i] >= 0) {
                nb.is_defect[ppt[i]] = 1;
                if (tpt[i] < 0 && !ctx.pz.locked[i]) nb.extra_u.push_back(i);
            }
        }
    }
    for (int i = 0; i < n; ++i) if (nb.is_defect[i]) nb.defect_pos.push_back(i);
    if (nb.defect_pos.empty()) {
        for (int i = 0; i < n; ++i) if (!ctx.pz.locked[i]) { nb.defect_pos.push_back(i); nb.is_defect[i] = 1; }
    }

    std::set<int> u_set, pl_set, h_set, loop_set;
    std::unordered_set<int> wob_set(ctx.nq.half_pl.begin(), ctx.nq.half_pl.end());
    for (int p : nb.defect_pos) {
        int lo = std::max(0, p - radius), hi = std::min(n - 1, p + radius);
        for (int q = lo; q <= hi; ++q) {
            if (tpt[q] < 0) {
                if (!ctx.pz.locked[q]) u_set.insert(q);
            } else {
                int l = std::min(q, tpt[q]), r = std::max(q, tpt[q]);
                if (!ctx.pz.locked[l] && !ctx.pz.locked[r]) pl_set.insert(l);
                else if (wob_set.count(l)) h_set.insert(l);
            }
        }
        for (int lid : ctx.pos_to_motifs[p]) loop_set.insert(lid);
    }
    nb.bad_loops.assign(loop_set.begin(), loop_set.end());
    for (int lid : nb.bad_loops) {
        const auto& lm = ctx.motifs[lid];
        auto add_pair = [&](int i) {
            if (i < 0) return;
            int j = tpt[i]; if (j <= i) return;
            if (!ctx.pz.locked[i] && !ctx.pz.locked[j]) pl_set.insert(i);
            else if (wob_set.count(i)) h_set.insert(i);
        };
        add_pair(lm.i); add_pair(lm.p);
        for (int x : lm.flank_pos) if (!ctx.pz.locked[x] && tpt[x] < 0) u_set.insert(x);
        if (lm.hlen <= 6) {
            for (int x : lm.loop_pos) if (!ctx.pz.locked[x] && tpt[x] < 0) u_set.insert(x);
        }
        if (lm.kind == LoopMotif::MULTILOOP) for (int cl : lm.child_lefts) add_pair(cl);
    }
    auto min_dist = [&](int pos) -> int {
        int bd = 1000000;
        for (int p : nb.defect_pos) bd = std::min(bd, std::abs(pos - p));
        return bd;
    };
    nb.nb_u.assign(u_set.begin(), u_set.end());
    std::sort(nb.nb_u.begin(), nb.nb_u.end(), [&](int a, int b) {
        int da = (a < static_cast<int>(ppt.size()) && ppt[a] != tpt[a]) ? 0 : 1;
        int db = (b < static_cast<int>(ppt.size()) && ppt[b] != tpt[b]) ? 0 : 1;
        if (da != db) return da < db;
        int ma = min_dist(a), mb = min_dist(b);
        if (ma != mb) return ma < mb;
        return a < b;
    });
    nb.nb_pl.assign(pl_set.begin(), pl_set.end());
    std::sort(nb.nb_pl.begin(), nb.nb_pl.end(), [&](int a, int b) {
        int ja = tpt[a], jb = tpt[b];
        int da = (a < static_cast<int>(ppt.size()) && ppt[a] != ja) ? 0 : 1;
        int db = (b < static_cast<int>(ppt.size()) && ppt[b] != jb) ? 0 : 1;
        if (da != db) return da < db;
        int ma = std::min(min_dist(a), min_dist(ja)), mb = std::min(min_dist(b), min_dist(jb));
        if (ma != mb) return ma < mb;
        return ctx.need_w[a] > ctx.need_w[b];
    });
    nb.nb_half.assign(h_set.begin(), h_set.end());
    std::sort(nb.nb_half.begin(), nb.nb_half.end(), [&](int a, int b) {
        int da = (a < static_cast<int>(ppt.size()) && ppt[a] != tpt[a]) ? 0 : 1;
        int db = (b < static_cast<int>(ppt.size()) && ppt[b] != tpt[b]) ? 0 : 1;
        if (da != db) return da < db;
        return ctx.need_w[a] > ctx.need_w[b];
    });
    for (int k = 0; k < 3; ++k) nb.all_donors[k].clear();
    std::vector<std::pair<double, int>> dc[3];
    for (int d : ctx.nq.free_pl) {
        int dj = tpt[d];
        int dk = pair_kind(seq[d], seq[dj]);
        if (dk < 0 || dk >= 3) continue;
        double sc = ctx.donor_w[d] / (0.6 + (nb.is_defect[d] ? 2.5 : 0.0) + (nb.is_defect[dj] ? 2.5 : 0.0));
        dc[dk].push_back({-sc, d});
    }
    for (int k = 0; k < 3; ++k) {
        std::sort(dc[k].begin(), dc[k].end());
        for (const auto& p : dc[k]) nb.all_donors[k].push_back(p.second);
    }
    return nb;
}

inline bool eval_batch_np(SingleNpContext& ctx, std::vector<std::string>& raw_cands,
                          NpState& cur, NpState& best_out,
                          double deadline, int max_zero_folds, int max_desc_folds,
                          double gap_slack, const char* tag,
                          bool& improved_out, std::vector<NpState>* plateau_out = nullptr) {
    improved_out = false;
    if (raw_cands.empty() || now_sec() >= deadline || ctx.stop_flag.load() || !ctx.rss_ok()) return false;

    struct Sc { double gp; double et; std::string s; };
    std::vector<Sc> zero_q, desc_q;
    double desc_cut = std::min(1e6, cur.gap + gap_slack);
    bool exact_mode = (cur.bp <= 4 && cur.tviol == 0);
    double hard_cut = exact_mode ? std::max(0.02, desc_cut) : desc_cut;

    // Limit np_energy screen count on L=900 so screening stays <= ~1.5s per sweep
    size_t max_screen = (ctx.pz.n >= 600) ? 1800 : (ctx.pz.n >= 300 ? 4000 : 10000);
    size_t screened = 0;
    for (auto& s : raw_cands) {
        if (screened >= max_screen || now_sec() >= deadline) break;
        if (s == cur.seq || ctx.folded_seen.count(s)) continue;
        if (ctx.nq.eq.qb.has_consec && !check_consec_ok(s, ctx.pz.con.max_consec)) continue;
        if (ctx.nq.total_viol(ctx.pz, ctx.g, s) > cur.tviol) continue;
        ++screened;
        double gp = 1e9, et = 1e9;
        if (!ctx.screen(s, hard_cut, gp, et)) continue;
        if (gp <= 0.015) zero_q.push_back({gp, et, std::move(s)});
        else desc_q.push_back({gp, et, std::move(s)});
    }
    if (zero_q.empty() && desc_q.empty()) return false;

    auto cmp = [](const Sc& a, const Sc& b) {
        if (std::fabs(a.gp - b.gp) > 1e-4) return a.gp < b.gp;
        return a.et < b.et;
    };
    std::sort(zero_q.begin(), zero_q.end(), cmp);
    std::sort(desc_q.begin(), desc_q.end(), cmp);

    size_t start_rivals = ctx.rivals.size();
    auto run_q = [&](const std::vector<Sc>& q, int budget, bool is_zero) -> bool {
        int done = 0;
        for (const auto& sc : q) {
            if (done >= budget || now_sec() >= deadline || ctx.stop_flag.load() || !ctx.rss_ok()) break;
            if (ctx.folded_seen.count(sc.s)) continue;
            if (ctx.rivals.size() > start_rivals) {
                double ngp = 1e9, net = 1e9;
                if (!ctx.screen(sc.s, is_zero ? 0.015 : hard_cut, ngp, net)) continue;
            }
            ctx.remember_folded(sc.s);
            NpState ps;
            if (!ctx.fold_eval(sc.s, ps, tag)) continue;
            ++done;
            if (ps.solved) {
                best_out = ps; cur = ps; improved_out = true; return true;
            }
            if (ctx.better(ps, best_out)) best_out = ps;
            if (ctx.better(ps, cur)) {
                cur = ps; improved_out = true;
                if (!is_zero || cur.bp > 4) return false;
            } else if (plateau_out && ps.tviol == cur.tviol && ps.bp <= cur.bp && ps.gap <= cur.gap + 0.20) {
                if (plateau_out->size() < 16) plateau_out->push_back(ps);
            }
        }
        return false;
    };

    if (run_q(zero_q, max_zero_folds, true)) return true;
    if (improved_out) return false;
    if (run_q(desc_q, max_desc_folds, false)) return true;
    return false;
}

// Exhaustive bp=1..14 near-miss polisher natively using NUPACK 3.0.6 + np_energy rival screening
inline bool polish_near_miss_np(SingleNpContext& ctx, NpState& cur, NpState& best_out,
                                double deadline, int max_rounds = 10, bool allow_plateau = true) {
    const Puzzle& pz = ctx.pz;
    const TargetGraph& g = ctx.g;
    const NuPackQuota& nq = ctx.nq;
    int n = pz.n;
    if (cur.tviol > 0 && cur.bp == 0) return false;
    if (cur.bp > 16) return false;

    static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};
    const std::string unp_alpha = (nq.eq.qb.hi[0] == 0 && nq.eq.qb.hi[2] == 0) ? "ACU" : "AGUC";

    auto make_adder = [&](std::vector<std::string>& out, std::unordered_set<std::string>& seen,
                          const std::string& base, int cap) {
        return [&out, &seen, &base, cap, &nq, &pz](const std::string& c) {
            if (static_cast<int>(out.size()) >= cap || c == base) return;
            if (nq.eq.qb.has_consec && !check_consec_ok(c, pz.con.max_consec)) return;
            if (seen.insert(c).second) out.push_back(c);
        };
    };

    int zf_base = (n >= 600) ? 5 : (n >= 250 ? 10 : 24);
    int df_base = (n >= 600) ? 3 : (n >= 250 ? 6 : 12);

    auto run_sweeps = [&](NpState& st, bool deep, std::vector<NpState>* plat_out, bool& imp_any) -> bool {
        imp_any = false;
        const auto& tpt = g.pt0;
        NpDefectNb nb = build_np_defect_nb(ctx, st.seq, st, st.bp <= 4 ? 3 : 2);
        int cur_cnt[3] = {0, 0, 0};
        count_pairs(st.seq, tpt, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
        const bool constr = nq.eq.constrained;

        // P1: Exhaustive 1-position sweep (defect unpaired + extra_u smash + 1-pair flips/kind + half-locked wobbles!)
        {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            cands.reserve(512); seen.reserve(512);
            auto add = make_adder(cands, seen, st.seq, 2048);

            for (int pos : nb.extra_u) {
                char old = st.seq[pos];
                for (char ch : unp_alpha) { if (ch == old) continue; std::string c = st.seq; c[pos] = ch; add(c); }
            }
            for (int pos : nb.nb_u) {
                char old = st.seq[pos];
                for (char ch : unp_alpha) { if (ch == old) continue; std::string c = st.seq; c[pos] = ch; add(c); }
            }
            for (int i : nb.nb_pl) {
                int j = tpt[i];
                if (st.seq[i] != st.seq[j]) { std::string c = st.seq; std::swap(c[i], c[j]); add(c); }
                int ok = pair_kind(st.seq[i], st.seq[j]);
                for (int nk = 0; nk < 3; ++nk) {
                    if (nk == ok || nq.eq.qb.hi[nk] <= 0) continue;
                    if (nk == 2 && nq.forbids_gu(i, j)) continue;
                    if (!constr || nq.eq.qb.kind_allowed_single(ok, nk, cur_cnt)) {
                        for (int o = 0; o < 2; ++o) {
                            std::string c = st.seq; c[i] = KP[nk][o][0]; c[j] = KP[nk][o][1]; add(c);
                        }
                    }
                }
            }
            for (int i : nb.nb_half) {
                int j = tpt[i];
                int ok = pair_kind(st.seq[i], st.seq[j]);
                int nks[3]; int nn = nq.pair_kind_choices(pz, g, i, nks);
                for (int idx = 0; idx < nn; ++idx) {
                    int nk = nks[idx];
                    if (nk == ok) continue;
                    if (!constr || nq.eq.qb.kind_allowed_single(ok, nk, cur_cnt)) {
                        char na, nbch;
                        if (nq.assign_pair_chars(pz, i, j, nk, 0, na, nbch)) {
                            std::string c = st.seq; c[i] = na; c[j] = nbch; add(c);
                        }
                    }
                }
            }
            bool imp = false;
            if (eval_batch_np(ctx, cands, st, best_out, deadline, zf_base * (deep ? 2 : 1), df_base, 1.20, "np_p1", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec() >= deadline || ctx.stop_flag.load() || !ctx.rss_ok()) return false;

        // P2: Budget-preserving donor swaps (including ext/ML safety + half-locked wobble swaps!)
        {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = (n >= 600) ? 1500 : (deep ? 4500 : 2500);
            cands.reserve(std::min(cap, 2048)); seen.reserve(std::min(cap, 2048));
            auto add = make_adder(cands, seen, st.seq, cap);

            int p1_lim = std::min<int>(deep ? 12 : 6, static_cast<int>(nb.nb_pl.size()));
            int max_don = (n >= 600) ? 20 : (deep ? 80 : 30);
            for (int pi = 0; pi < p1_lim && static_cast<int>(cands.size()) < cap; ++pi) {
                int i1 = nb.nb_pl[pi], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                char a1 = st.seq[i1], b1 = st.seq[j1];
                for (int k2 = 0; k2 < 3; ++k2) {
                    if (k2 == k1 || nq.eq.qb.hi[k2] <= 0) continue;
                    if (k2 == 2 && nq.forbids_gu(i1, j1)) continue;
                    int dlim = std::min<int>(max_don, static_cast<int>(nb.all_donors[k2].size()));
                    for (int di = 0; di < dlim; ++di) {
                        int i2 = nb.all_donors[k2][di];
                        if (i2 == i1) continue;
                        int j2 = tpt[i2];
                        if (k1 == 2 && nq.forbids_gu(i2, j2)) continue;
                        char a2 = st.seq[i2], b2 = st.seq[j2];
                        for (int fl = 0; fl < 4; ++fl) {
                            std::string c = st.seq;
                            c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                            c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                            add(c);
                        }
                        if (static_cast<int>(cands.size()) >= cap) break;
                    }
                }
            }
            for (size_t hi = 0; hi < std::min<size_t>(8, nb.nb_half.size()) && static_cast<int>(cands.size()) < cap; ++hi) {
                int i1 = nb.nb_half[hi], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                int nks[3]; int nn = nq.pair_kind_choices(pz, g, i1, nks);
                for (int idx = 0; idx < nn; ++idx) {
                    int nk = nks[idx]; if (nk == k1) continue;
                    char na1, nb1;
                    if (!nq.assign_pair_chars(pz, i1, j1, nk, 0, na1, nb1)) continue;
                    int dlim = std::min<int>(25, static_cast<int>(nb.all_donors[nk].size()));
                    for (int di = 0; di < dlim; ++di) {
                        int i2 = nb.all_donors[nk][di], j2 = tpt[i2];
                        if (k1 == 2 && nq.forbids_gu(i2, j2)) continue;
                        for (int o2 = 0; o2 < 2; ++o2) {
                            std::string c = st.seq;
                            c[i1] = na1; c[j1] = nb1;
                            c[i2] = KP[k1][o2][0]; c[j2] = KP[k1][o2][1];
                            add(c);
                        }
                    }
                    for (int i2 : nq.half_pl) {
                        if (i2 == i1) continue;
                        int j2 = tpt[i2];
                        if (pair_kind(st.seq[i2], st.seq[j2]) != nk) continue;
                        char na2, nb2;
                        if (nq.assign_pair_chars(pz, i2, j2, k1, 0, na2, nb2)) {
                            std::string c = st.seq;
                            c[i1] = na1; c[j1] = nb1; c[i2] = na2; c[j2] = nb2;
                            add(c);
                        }
                    }
                }
            }
            bool imp = false;
            if (eval_batch_np(ctx, cands, st, best_out, deadline, zf_base * (deep ? 2 : 1), df_base, 0.90, "np_p2_donor", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec() >= deadline || ctx.stop_flag.load() || !ctx.rss_ok()) return false;

        // P3: Motif-loop boosts (filtered strictly for ext/ML no-GU!)
        {
            std::vector<std::string> raw;
            std::unordered_set<std::string> seen;
            int cap = (n >= 600) ? 1200 : 3000;
            raw.reserve(1024); seen.reserve(1024);
            auto add = make_adder(raw, seen, st.seq, cap);
            auto set_u = [&](std::string& s, int p, char ch) {
                if (p >= 0 && p < n && !pz.locked[p]) s[p] = ch;
            };
            auto push_flips = [&](const std::string& ls, const LoopMotif& lm) {
                add(ls);
                bool cf0 = (lm.i >= 0 && !pz.locked[lm.i] && !pz.locked[lm.j] && ls[lm.i] != ls[lm.j]);
                bool cf1 = (lm.p >= 0 && !pz.locked[lm.p] && !pz.locked[lm.q] && ls[lm.p] != ls[lm.q]);
                if (cf0) { std::string f = ls; std::swap(f[lm.i], f[lm.j]); add(f); }
                if (cf1) { std::string f = ls; std::swap(f[lm.p], f[lm.q]); add(f); }
                if (cf0 && cf1) { std::string f = ls; std::swap(f[lm.i], f[lm.j]); std::swap(f[lm.p], f[lm.q]); add(f); }
            };
            int max_m = deep ? 8 : 5;
            for (int mi = 0; mi < std::min<int>(max_m, static_cast<int>(nb.bad_loops.size())); ++mi) {
                if (static_cast<int>(raw.size()) >= cap) break;
                const auto& lm = ctx.motifs[nb.bad_loops[mi]];
                if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 4 && lm.loop_pos.size() == 4) {
                    static const char* TL[16] = {"GAAA","UUCG","GCAA","CUUG","GAGA","GUAA","GUGA","GGAA",
                                                 "GCGA","UACG","GGAG","UUCA","CUAG","UUAU","AUAA","ACAA"};
                    for (int ti = 0; ti < 16; ++ti) {
                        std::string s = st.seq;
                        for (int k = 0; k < 4; ++k) set_u(s, lm.loop_pos[k], TL[ti][k]);
                        push_flips(s, lm);
                    }
                } else if (lm.kind == LoopMotif::HAIRPIN && lm.hlen == 3 && lm.loop_pos.size() == 3) {
                    for (char a : unp_alpha) for (char b : unp_alpha) for (char c : unp_alpha) {
                        std::string s = st.seq;
                        set_u(s, lm.loop_pos[0], a); set_u(s, lm.loop_pos[1], b); set_u(s, lm.loop_pos[2], c);
                        push_flips(s, lm);
                    }
                } else if (lm.kind == LoopMotif::INT11 && lm.loop_pos.size() == 2) {
                    for (char a : unp_alpha) for (char b : unp_alpha) {
                        std::string s = st.seq;
                        set_u(s, lm.loop_pos[0], a); set_u(s, lm.loop_pos[1], b);
                        push_flips(s, lm);
                    }
                } else if (lm.kind == LoopMotif::INT22 && lm.loop_pos.size() == 4) {
                    static const char* MM[6] = {"GA","AG","UU","GG","AA","CC"};
                    for (int m1 = 0; m1 < 6; ++m1) for (int m2 = 0; m2 < 6; ++m2) {
                        std::string s = st.seq;
                        set_u(s, lm.loop_pos[0], MM[m1][0]); set_u(s, lm.loop_pos[3], MM[m1][1]);
                        set_u(s, lm.loop_pos[1], MM[m2][0]); set_u(s, lm.loop_pos[2], MM[m2][1]);
                        push_flips(s, lm);
                    }
                } else if (lm.kind == LoopMotif::BULGE && lm.loop_pos.size() <= 2) {
                    std::vector<int> ext;
                    if (lm.i - 1 >= 0 && tpt[lm.i - 1] < 0 && !pz.locked[lm.i - 1]) ext.push_back(lm.i - 1);
                    if (lm.j + 1 < n && tpt[lm.j + 1] < 0 && !pz.locked[lm.j + 1]) ext.push_back(lm.j + 1);
                    for (char bi : unp_alpha) {
                        std::string s = st.seq;
                        for (int x : lm.loop_pos) set_u(s, x, bi);
                        push_flips(s, lm);
                        for (int ex : ext) for (char ec : unp_alpha) {
                            std::string s2 = s; set_u(s2, ex, ec); push_flips(s2, lm);
                        }
                    }
                } else {
                    std::vector<std::string> gen;
                    generate_motif_candidates(st.seq, lm, pz, g, nq.eq.qb, nq.free_pl, ctx.donor_w,
                                              constr, gen, seen, 4);
                    for (auto& gc : gen) {
                        if (static_cast<int>(raw.size()) >= cap) break;
                        if (count_ext_ml_gu_pt(gc, tpt, nq.ext_ml) == 0) raw.push_back(std::move(gc));
                    }
                }
            }
            bool imp = false;
            if (eval_batch_np(ctx, raw, st, best_out, deadline, zf_base * (deep ? 2 : 1), df_base, 0.90, "np_p3_motif", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        if (now_sec() >= deadline || ctx.stop_flag.load() || !ctx.rss_ok()) return false;

        // P4: Coupled 2-position moves (pair+pair flips/swaps, pair+flank, 2-base unpaired)
        {
            std::vector<std::string> cands;
            std::unordered_set<std::string> seen;
            int cap = (n >= 600) ? 1500 : 3500;
            cands.reserve(std::min(cap, 2048)); seen.reserve(std::min(cap, 2048));
            auto add = make_adder(cands, seen, st.seq, cap);
            int p_lim = std::min<int>(deep ? 10 : 6, static_cast<int>(nb.nb_pl.size()));
            int u_lim = std::min<int>(deep ? 12 : 8, static_cast<int>(nb.nb_u.size()));
            for (int a = 0; a < p_lim && static_cast<int>(cands.size()) < cap; ++a) {
                int i1 = nb.nb_pl[a], j1 = tpt[i1];
                int k1 = pair_kind(st.seq[i1], st.seq[j1]);
                char a1 = st.seq[i1], b1 = st.seq[j1];
                for (int b = a + 1; b < p_lim; ++b) {
                    int i2 = nb.nb_pl[b], j2 = tpt[i2];
                    int k2 = pair_kind(st.seq[i2], st.seq[j2]);
                    char a2 = st.seq[i2], b2 = st.seq[j2];
                    for (int m = 1; m < 4; ++m) {
                        std::string c = st.seq;
                        if (m & 1) std::swap(c[i1], c[j1]);
                        if (m & 2) std::swap(c[i2], c[j2]);
                        add(c);
                    }
                    if (k1 != k2 && !(k2 == 2 && nq.forbids_gu(i1, j1)) && !(k1 == 2 && nq.forbids_gu(i2, j2))) {
                        for (int fl = 0; fl < 4; ++fl) {
                            std::string c = st.seq;
                            c[i1] = (fl & 1) ? b2 : a2; c[j1] = (fl & 1) ? a2 : b2;
                            c[i2] = (fl & 2) ? b1 : a1; c[j2] = (fl & 2) ? a1 : b1;
                            add(c);
                        }
                    }
                }
                if (st.seq[i1] != st.seq[j1]) {
                    for (int ui = 0; ui < u_lim; ++ui) {
                        int up = nb.nb_u[ui];
                        if (std::min(std::abs(up - i1), std::abs(up - j1)) > 5) continue;
                        char ou = st.seq[up];
                        for (char ch : unp_alpha) {
                            if (ch == ou) continue;
                            std::string c = st.seq; std::swap(c[i1], c[j1]); c[up] = ch; add(c);
                        }
                    }
                }
            }
            for (int a = 0; a < u_lim && static_cast<int>(cands.size()) < cap; ++a) {
                int p1 = nb.nb_u[a]; char o1 = st.seq[p1];
                for (int b = a + 1; b < u_lim; ++b) {
                    int p2 = nb.nb_u[b]; char o2 = st.seq[p2];
                    for (char c1 : unp_alpha) {
                        if (c1 == o1) continue;
                        for (char c2 : unp_alpha) {
                            if (c2 == o2) continue;
                            std::string c = st.seq; c[p1] = c1; c[p2] = c2; add(c);
                        }
                    }
                }
            }
            bool imp = false;
            if (eval_batch_np(ctx, cands, st, best_out, deadline, zf_base * (deep ? 2 : 1), df_base, 0.85, "np_p4_2pos", imp, plat_out)) return true;
            if (imp) { imp_any = true; return false; }
        }
        return false;
    };

    // For low-GC targets with unused GC slack, simultaneously upgrade ALL missing pairs (up to slack)
    // to GC/CG choosing the orientation that avoids colliding with pred extra pairs and minimizes np_energy!
    // (Solves L=900 16646481 from bp=4 -> bp=0 in 1 fold call!)
    auto try_multi_gc_upgrade = [&](NpState& st) -> bool {
        if (st.bp <= 0 || st.bp > 10 || st.tviol != 0) return false;
        int cur_cnt[3] = {0, 0, 0};
        count_pairs(st.seq, g.pt0, cur_cnt[0], cur_cnt[1], cur_cnt[2]);
        int gc_slack = nq.eq.qb.hi[0] - cur_cnt[0];
        if (gc_slack <= 0 || nq.eq.qb.lo[1] > cur_cnt[1] - 1) return false;
        std::vector<std::pair<int, int>> miss_ps;
        std::unordered_set<int> extra_bases;
        for (int i = 0; i < n; ++i) {
            if (g.pt0[i] > i && i < static_cast<int>(st.pred_pt.size()) && st.pred_pt[i] != g.pt0[i]) {
                if (!pz.locked[i] && !pz.locked[g.pt0[i]] && pair_kind(st.seq[i], st.seq[g.pt0[i]]) != 0) {
                    miss_ps.push_back({i, g.pt0[i]});
                }
            }
            if (i < static_cast<int>(st.pred_pt.size()) && st.pred_pt[i] >= 0 && st.pred_pt[i] != g.pt0[i]) {
                extra_bases.insert(i);
            }
        }
        if (miss_ps.size() < 2 || static_cast<int>(miss_ps.size()) > gc_slack) return false;
        std::string cand = st.seq;
        // Also remember any base forming an extra pair with a missing pair end
        for (const auto& mp : miss_ps) {
            int a = mp.first, b = mp.second;
            if (pair_kind(cand[a], cand[b]) == 1 && cur_cnt[1] <= nq.eq.qb.lo[1]) continue;
            if (pair_kind(cand[a], cand[b]) == 2 && cur_cnt[2] <= nq.eq.qb.lo[2]) continue;
            char col_a = (a < static_cast<int>(st.pred_pt.size()) && st.pred_pt[a] >= 0) ? st.seq[st.pred_pt[a]] : '\0';
            char col_b = (b < static_cast<int>(st.pred_pt.size()) && st.pred_pt[b] >= 0) ? st.seq[st.pred_pt[b]] : '\0';
            int best_o = 0;
            double best_sc = 1e18;
            for (int o = 0; o < 2; ++o) {
                char ca = o ? 'C' : 'G', cb = o ? 'G' : 'C';
                double pen = 0.0;
                if (col_a && is_canonical(ca, col_a)) pen += 5.0;
                if (col_b && is_canonical(cb, col_b)) pen += 5.0;
                cand[a] = ca; cand[b] = cb;
                double e = ctx.target_energy(cand);
                if (e + pen < best_sc) { best_sc = e + pen; best_o = o; }
            }
            int ok = pair_kind(st.seq[a], st.seq[b]);
            cand[a] = best_o ? 'C' : 'G'; cand[b] = best_o ? 'G' : 'C';
            if (ok >= 0) --cur_cnt[ok];
            ++cur_cnt[0];
        }
        if (cand == st.seq || ctx.folded_seen.count(cand) || nq.total_viol(pz, g, cand) > 0) return false;
        ctx.remember_folded(cand);
        NpState ps;
        if (!ctx.fold_eval(cand, ps, "np_gc_multi")) return false;
        if (ps.solved) { best_out = ps; st = ps; return true; }
        if (ctx.better(ps, best_out)) best_out = ps;
        if (ctx.better(ps, st)) st = ps;
        return false;
    };

    for (int rnd = 0; rnd < max_rounds && now_sec() < deadline && !ctx.stop_flag.load() && ctx.rss_ok(); ++rnd) {
        if (rnd == 0 && try_multi_gc_upgrade(cur)) return true;
        bool deep = (cur.bp <= 4 && n <= 400);
        std::vector<NpState> plateau;
        bool imp = false;
        if (run_sweeps(cur, deep, allow_plateau ? &plateau : nullptr, imp)) return true;
        if (imp) continue;
        if (!allow_plateau || plateau.empty() || cur.bp > 6 || now_sec() >= deadline || !ctx.rss_ok()) break;
        std::sort(plateau.begin(), plateau.end(), [](const NpState& a, const NpState& b) {
            if (a.bp != b.bp) return a.bp < b.bp;
            if (std::fabs(a.gap - b.gap) > 1e-5) return a.gap < b.gap;
            return a.et < b.et;
        });
        std::unordered_set<std::string> seen_p;
        int max_plat = (n >= 600) ? 2 : ((cur.bp <= 2 && n <= 250) ? 6 : 3);
        int tried = 0;
        bool escaped = false;
        for (auto& ps : plateau) {
            if (tried >= max_plat || now_sec() >= deadline || ctx.stop_flag.load() || !ctx.rss_ok()) break;
            if (!seen_p.insert(ps.seq).second) continue;
            ++tried;
            NpState sub = ps;
            bool sub_imp = false;
            if (run_sweeps(sub, false, nullptr, sub_imp)) { cur = sub; return true; }
            if (ctx.better(sub, cur)) { cur = sub; escaped = true; break; }
        }
        if (!escaped) break;
    }
    return best_out.solved;
}

// ---------- Fork-safe NuPACK 3.0.6 Pseudoknot Solver (1-state PK) ----------
inline void solve_nupack_pk(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                            double deadline, std::atomic<bool>& stop_flag,
                            int seed, SolveOutcome& out, const std::string& init_seq = "") {
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 77777ULL);
    NuPackPkForkWorker pkw;
    static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};

    u1::ExactQuota eq = u1::ExactQuota::build(pz, g);
    // Mark stem-end pairs (in NUPACK PK, terminal GU/UG often disrupts/disallows stems)
    std::vector<char> is_stem_end(pz.n, 0);
    for (const auto& st : g.stems) {
        if (!st.pairs.empty()) {
            is_stem_end[st.pairs.front().first] = 1;
            is_stem_end[st.pairs.front().second] = 1;
            is_stem_end[st.pairs.back().first] = 1;
            is_stem_end[st.pairs.back().second] = 1;
        }
    }

    // Helper: evaluate a PK sequence via fork-safe worker + exact validator
    auto eval_pk = [&](const std::string& s, std::string& pred_out, int& bp_out, int& viol_out, bool& solved_out) -> bool {
        solved_out = false; bp_out = pz.n; viol_out = eq.total_viol(pz, g, s);
        double rem = deadline - now_sec();
        if (rem <= 0.15) return false;
        double call_to = std::min(rem, pz.n <= 35 ? 2.5 : (pz.n <= 65 ? 5.0 : 12.0));
        double e = 0.0;
        bool ok = pkw.fold(hub, s, call_to, pred_out, e);
        ++out.evals;
        if (!ok) return false;
        try {
            auto ppt = pair_table(pred_out);
            bp_out = bp_distance(g.pt0, ppt);
            if (bp_out == 0 && viol_out == 0) {
                auto fails = check_failures(pz, s, {pred_out});
                if (fails.empty()) { solved_out = true; return true; }
            }
        } catch (...) { bp_out = pz.n; }
        return true;
    };

    // Crossing-stem-aware, quota-respecting, lock-respecting opening
    auto make_pk_opening = [&](int variant) -> std::string {
        std::string seq = pz.begin_seq;
        for (int i = 0; i < pz.n; ++i) if (base_code(seq[i]) < 0) seq[i] = 'A';
        int cnt[3] = {0, 0, 0};
        std::vector<int> free_p, half_p;
        for (const auto& pr : g.pairs_0) {
            int i = pr.first, j = pr.second;
            bool li = pz.locked[i], lj = pz.locked[j];
            if (li && lj) {
                int k = pair_kind(seq[i], seq[j]);
                if (k >= 0 && k < 3) ++cnt[k];
            } else if (li || lj) {
                char lb = li ? seq[i] : seq[j];
                int fp = li ? j : i;
                if (lb == 'C') { seq[fp] = 'G'; ++cnt[0]; }
                else if (lb == 'A') { seq[fp] = 'U'; ++cnt[1]; }
                else if (lb == 'G') { seq[fp] = 'C'; ++cnt[0]; half_p.push_back(i); }
                else if (lb == 'U') { seq[fp] = 'A'; ++cnt[1]; half_p.push_back(i); }
            } else {
                seq[i] = 'A'; seq[j] = 'U'; free_p.push_back(i);
            }
        }
        // Choose GC/GU/AU targets favoring GC on stem ends and GU in interior
        int rem_f = static_cast<int>(free_p.size());
        int cap_gc = std::max(0, eq.qb.hi[0] - cnt[0]);
        int cap_gu = std::max(0, eq.qb.hi[2] - cnt[2]);
        int cap_au = std::max(0, eq.qb.hi[1] - cnt[1]);
        int need_gu = std::max(0, eq.qb.lo[2] - cnt[2]);
        int need_au = std::max(0, eq.qb.lo[1] - cnt[1]);
        int need_gc = std::max(0, eq.qb.lo[0] - cnt[0]);

        int f_gc = std::min({cap_gc, std::max(need_gc, rem_f - need_gu - need_au)});
        if (f_gc > need_gc && (variant % 4 == 2)) f_gc = std::max(need_gc, f_gc - 1);
        int f_gu = std::min(cap_gu, std::max(need_gu, (rem_f - f_gc) - cap_au));
        int f_au = rem_f - f_gc - f_gu;
        if (f_au < 0) { f_gu += f_au; f_au = 0; }

        std::vector<int> idx = free_p;
        std::shuffle(idx.begin(), idx.end(), rng);
        std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) {
            return (is_stem_end[a] ? 0 : 1) < (is_stem_end[b] ? 0 : 1);
        });
        std::vector<int> ptype(pz.n, 1);
        int agc = 0, agu = 0;
        for (int i : idx) { if (agc < f_gc) { ptype[i] = 0; ++agc; } }
        for (auto it = idx.rbegin(); it != idx.rend(); ++it) {
            if (ptype[*it] == 1 && agu < f_gu) { ptype[*it] = 2; ++agu; }
        }
        // Satisfy excess GU via interior half-locked pairs if needed
        for (int i : half_p) {
            if (agu >= f_gu) break;
            int j = g.pt0[i]; int fp = pz.locked[i] ? j : i;
            if (seq[fp] == 'C' && cnt[0] + agc > eq.qb.lo[0] && cnt[2] + agu < eq.qb.hi[2]) {
                seq[fp] = 'U'; --cnt[0]; ++cnt[2]; ++agu;
            }
        }
        std::uniform_int_distribution<int> bit(0, 1);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        std::unordered_set<int> fset(free_p.begin(), free_p.end());
        for (size_t sid = 0; sid < g.stems.size(); ++sid) {
            int orient = (variant + static_cast<int>(sid)) & 1;
            bool alt = (variant % 3 == 1);
            for (const auto& pr : g.stems[sid].pairs) {
                if (!fset.count(pr.first)) continue;
                int o = alt ? (orient ^ 1) : (uni(rng) < 0.35 ? (orient ^ 1) : orient);
                if (alt) orient ^= 1;
                if (variant % 5 == 4) o = bit(rng);
                int k = ptype[pr.first];
                seq[pr.first] = KP[k][o][0];
                seq[pr.second] = KP[k][o][1];
            }
        }
        // Unpaired PK loops: strongly A-biased (avoids accidental GC/hairpin formation inside loops!)
        const char* alpha_sets[4] = {"AAAA", "AAAC", "AAAU", "ACUA"};
        const char* al = alpha_sets[variant % 4];
        std::uniform_int_distribution<int> ad(0, 3);
        for (int u : g.unpaired_0) {
            if (pz.locked[u]) continue;
            char ch = (eq.qb.hi[0] == 0) ? (uni(rng) < 0.75 ? 'A' : 'C') : al[ad(rng)];
            if (variant % 6 == 3) ch = "ACUG"[ad(rng)];
            seq[u] = ch;
        }
        // Break any simple CONSECUTIVE_* violation in unpaired bases
        if (eq.qb.has_consec) {
            for (int iter = 0; iter < pz.n * 2; ++iter) {
                int cv = 0;
                if (check_consec_ok(seq, pz.con.max_consec, &cv)) break;
                int rc = -1, rl = 0, bp = -1;
                for (int i = 0; i < pz.n; ++i) {
                    int c = base_code(seq[i]);
                    if (c == rc) ++rl; else { rc = c; rl = 1; }
                    if (c >= 0 && pz.con.max_consec[c] > 0 && rl >= pz.con.max_consec[c]) { bp = i; break; }
                }
                if (bp < 0) break;
                bool fixed = false;
                for (int p = std::max(0, bp - rl + 1); p <= bp; ++p) {
                    if (!pz.locked[p] && g.pt0[p] < 0) {
                        for (char nb : {'C', 'U', 'A', 'G'}) {
                            if (nb == seq[p]) continue;
                            char old = seq[p]; seq[p] = nb;
                            int ncv = 0; check_consec_ok(seq, pz.con.max_consec, &ncv);
                            if (ncv < cv) { fixed = true; break; }
                            seq[p] = old;
                        }
                        if (fixed) break;
                    }
                }
                if (!fixed) break;
            }
        }
        return seq;
    };

    // Cap calls safely only for L > 80 (for L <= 80, fork-safe worker runs freely until deadline!)
    int max_pk_evals = (pz.n <= 40) ? 100000 : (pz.n <= 80 ? 20000 : (pz.n <= 120 ? 30 : 4));
    int best_bp = pz.n + 1, best_viol = 999999;
    std::string best_seq;
    bool has_best = false;
    std::unordered_set<std::string> seen_seqs;

    auto update_best = [&](const std::string& s, int bp, int viol) {
        if (!has_best || viol < best_viol || (viol == best_viol && bp < best_bp)) {
            has_best = true; best_seq = s; best_bp = bp; best_viol = viol;
        }
    };

    // Optional exact enumeration when locked PK leaves tiny free space!
    std::vector<int> free_pos;
    for (int i = 0; i < pz.n; ++i) if (!pz.locked[i]) free_pos.push_back(i);
    if (init_seq.empty() && !free_pos.empty() && free_pos.size() <= 7 && pz.n <= 60) {
        // Count valid pair-compatible assignments (capped at 512)
        std::vector<std::string> enum_seqs;
        std::string cur = pz.begin_seq;
        for (int i = 0; i < pz.n; ++i) if (base_code(cur[i]) < 0) cur[i] = 'A';
        std::function<void(size_t)> dfs = [&](size_t idx) {
            if (enum_seqs.size() >= 512) return;
            if (idx == free_pos.size()) {
                if (eq.total_viol(pz, g, cur) == 0) enum_seqs.push_back(cur);
                return;
            }
            int p = free_pos[idx];
            int q = g.pt0[p];
            for (char b : {'A', 'C', 'G', 'U'}) {
                if (q >= 0 && (pz.locked[q] || q < p)) {
                    if (!is_canonical(b, cur[q])) continue;
                }
                cur[p] = b;
                dfs(idx + 1);
            }
        };
        dfs(0);
        if (!enum_seqs.empty() && enum_seqs.size() <= 512) {
            for (const auto& s : enum_seqs) {
                if (now_sec() >= deadline || stop_flag.load() || out.evals >= max_pk_evals) break;
                seen_seqs.insert(s);
                std::string pred; int bp = 0, viol = 0; bool solved = false;
                if (!eval_pk(s, pred, bp, viol, solved)) continue;
                update_best(s, bp, viol);
                if (solved) {
                    stop_flag.store(true);
                    out.solved = true; out.seq = s; out.bp = 0; out.gap = 0.0; out.stage = "np_pk_exact";
                    return;
                }
            }
        }
    }

    // Defect-targeted SA with crossing-stem polarity flips, loop-busting, donor swaps, and half-locked wobbles
    std::vector<int> free_u;
    for (int u : g.unpaired_0) if (!pz.locked[u]) free_u.push_back(u);
    std::vector<int> free_pl = eq.free_pl;
    std::vector<int> half_pl = eq.half_pl;
    std::vector<int> mod_stems;
    for (size_t sid = 0; sid < g.stems.size(); ++sid) {
        int fc = 0;
        for (const auto& pr : g.stems[sid].pairs) if (!pz.locked[pr.first] && !pz.locked[pr.second]) ++fc;
        if (fc >= 2) mod_stems.push_back(static_cast<int>(sid));
    }

    auto collect_pk_defects = [&](const std::string& pred, std::vector<int>& miss_pl,
                                  std::vector<int>& extra_u, std::vector<int>& bad_stems) {
        miss_pl.clear(); extra_u.clear(); bad_stems.clear();
        std::vector<int> ppt;
        try { ppt = pair_table(pred); } catch (...) { return; }
        std::set<int> ms, bs, eu;
        for (int i = 0; i < pz.n; ++i) {
            if (g.pt0[i] > i && ppt[i] != g.pt0[i]) {
                if (!pz.locked[i] && !pz.locked[g.pt0[i]]) ms.insert(i);
                int sid = g.pair_to_stem[i];
                if (sid >= 0) bs.insert(sid);
            }
            if (g.pt0[i] < 0 && ppt[i] >= 0 && !pz.locked[i]) eu.insert(i);
            if (ppt[i] > i && g.pt0[ppt[i]] < 0 && !pz.locked[ppt[i]]) eu.insert(ppt[i]);
        }
        miss_pl.assign(ms.begin(), ms.end());
        extra_u.assign(eu.begin(), eu.end());
        bad_stems.assign(bs.begin(), bs.end());
    };

    int restart = 0;
    while (now_sec() < deadline && !stop_flag.load() && out.evals < max_pk_evals) {
        std::string cur;
        if (restart == 0 && !init_seq.empty() && static_cast<int>(init_seq.size()) == pz.n) {
            cur = init_seq;
            for (int i = 0; i < pz.n; ++i) if (pz.locked[i]) cur[i] = pz.begin_seq[i];
        } else {
            cur = make_pk_opening(restart);
        }
        std::string cur_pred; int cur_bp = pz.n, cur_viol = eq.total_viol(pz, g, cur); bool solved = false;
        if (!seen_seqs.count(cur)) {
            seen_seqs.insert(cur);
            if (!eval_pk(cur, cur_pred, cur_bp, cur_viol, solved)) { ++restart; continue; }
            update_best(cur, cur_bp, cur_viol);
            if (solved) {
                stop_flag.store(true);
                out.solved = true; out.seq = cur; out.bp = 0; out.gap = 0.0; out.stage = "np_pk_opening";
                return;
            }
        }
        std::vector<int> miss_pl, extra_u, bad_stems;
        collect_pk_defects(cur_pred, miss_pl, extra_u, bad_stems);

        int max_stale = (pz.n <= 35) ? 60 : (pz.n <= 65 ? 40 : 25);
        int stale = 0;
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        int local_best_bp = cur_bp;
        int cur_step = 0;
        std::unordered_set<std::string> polished_pk;

        // Fast targeted endgame 1-move sweep whenever cur hits bp=1..4 (nails 11385859, 11359572!)
        auto pk_endgame_polish = [&]() -> bool {
            if (cur_viol != 0 || cur_bp <= 0 || cur_bp > 4 || pz.n > 65) return false;
            if (!polished_pk.insert(cur).second) return false;
            std::vector<std::string> pcands;
            std::unordered_set<std::string> pseen;
            auto push_p = [&](const std::string& c) {
                if (c == cur || seen_seqs.count(c) || pcands.size() >= 64) return;
                if (eq.qb.has_consec && !check_consec_ok(c, pz.con.max_consec)) return;
                if (eq.total_viol(pz, g, c) > 0) return;
                if (pseen.insert(c).second) pcands.push_back(c);
            };
            std::vector<int> ppt;
            try { ppt = pair_table(cur_pred); } catch (...) {}
            int cnt[3] = {0, 0, 0};
            count_pairs(cur, g.pt0, cnt[0], cnt[1], cnt[2]);
            // 1. Loop-busting every extra competing unpaired base
            for (int p : extra_u) {
                char partner = (p < static_cast<int>(ppt.size()) && ppt[p] >= 0) ? cur[ppt[p]] : '\0';
                for (char ch : {'A', 'C', 'U', 'G'}) {
                    if (ch == cur[p] || (ch == 'G' && eq.qb.hi[0] == 0)) continue;
                    if (partner && is_canonical(ch, partner)) continue;
                    std::string c = cur; c[p] = ch; push_p(c);
                }
            }
            // 2. Orientation flips & slack upgrades on every missing pair
            for (int i : miss_pl) {
                int j = g.pt0[i];
                if (cur[i] != cur[j]) { std::string c = cur; std::swap(c[i], c[j]); push_p(c); }
                int ok = pair_kind(cur[i], cur[j]);
                for (int nk : {0, 1, 2}) {
                    if (nk == ok || !eq.qb.kind_allowed_single(ok, nk, cnt)) continue;
                    for (int o = 0; o < 2; ++o) {
                        std::string c = cur; c[i] = KP[nk][o][0]; c[j] = KP[nk][o][1]; push_p(c);
                    }
                }
            }
            // 3. Whole-stem flips on bad stems
            for (int sid : bad_stems) {
                std::string c = cur; bool ch = false;
                for (const auto& pr : g.stems[sid].pairs) {
                    if (!pz.locked[pr.first] && !pz.locked[pr.second] && c[pr.first] != c[pr.second]) {
                        std::swap(c[pr.first], c[pr.second]); ch = true;
                    }
                }
                if (ch) push_p(c);
            }
            // 4. Donor swaps (missing pair <- GC from formed pairs)
            for (int i1 : miss_pl) {
                int j1 = g.pt0[i1]; int k1 = pair_kind(cur[i1], cur[j1]);
                if (k1 == 0) continue;
                int tried = 0;
                for (int i2 : free_pl) {
                    if (i2 == i1 || tried >= 6) break;
                    int j2 = g.pt0[i2];
                    if (pair_kind(cur[i2], cur[j2]) != 0) continue;
                    if (std::find(miss_pl.begin(), miss_pl.end(), i2) != miss_pl.end()) continue;
                    ++tried;
                    for (int fl = 0; fl < 4; ++fl) {
                        std::string c = cur;
                        c[i1] = (fl & 1) ? cur[j2] : cur[i2]; c[j1] = (fl & 1) ? cur[i2] : cur[j2];
                        c[i2] = (fl & 2) ? cur[j1] : cur[i1]; c[j2] = (fl & 2) ? cur[i1] : cur[j1];
                        push_p(c);
                    }
                }
            }
            // 5. Defect-adjacent unpaired bases & coupled closing-pair GC + non-canonical mismatch (for hairpin zips like 11385859!)
            for (int i : miss_pl) {
                int j = g.pt0[i];
                for (int p : {i - 1, i + 1, j - 1, j + 1}) {
                    if (p < 0 || p >= pz.n || g.pt0[p] >= 0 || pz.locked[p]) continue;
                    for (char ch : {'A', 'C', 'U', 'G'}) {
                        if (ch == cur[p] || (ch == 'G' && eq.qb.hi[0] == 0)) continue;
                        std::string c = cur; c[p] = ch; push_p(c);
                    }
                }
            }
            // 6. Coupled extra-pair mismatch (AA/GA/AG/CC) + adjacent closing pair GC/CG upgrade
            for (int i = 0; i < pz.n; ++i) {
                int j = (i < static_cast<int>(ppt.size())) ? ppt[i] : -1;
                if (j <= i || g.pt0[i] >= 0 || g.pt0[j] >= 0 || pz.locked[i] || pz.locked[j]) continue;
                int ci = i - 1, cj = j + 1;
                bool has_close = (ci >= 0 && cj < pz.n && g.pt0[ci] == cj && !pz.locked[ci] && !pz.locked[cj]);
                for (const char* mm : {"AA", "GA", "AG", "CC"}) {
                    std::string c = cur; c[i] = mm[0]; c[j] = mm[1]; push_p(c);
                    if (has_close && (pair_kind(cur[ci], cur[cj]) == 0 || eq.qb.kind_allowed_single(pair_kind(cur[ci], cur[cj]), 0, cnt))) {
                        for (int o = 0; o < 2; ++o) {
                            std::string c2 = c; c2[ci] = o ? 'C' : 'G'; c2[cj] = o ? 'G' : 'C'; push_p(c2);
                        }
                    }
                }
            }
            for (const auto& c : pcands) {
                if (now_sec() >= deadline || stop_flag.load() || out.evals >= max_pk_evals) break;
                seen_seqs.insert(c);
                std::string pred; int bp = 0, viol = 0; bool s_ok = false;
                if (!eval_pk(c, pred, bp, viol, s_ok)) continue;
                update_best(c, bp, viol);
                if (s_ok) {
                    stop_flag.store(true);
                    out.solved = true; out.seq = c; out.bp = 0; out.gap = 0.0; out.stage = "np_pk_polish";
                    return true;
                }
                if (viol == 0 && bp < cur_bp) {
                    cur = c; cur_pred = pred; cur_bp = bp; local_best_bp = bp; stale = 0;
                    collect_pk_defects(cur_pred, miss_pl, extra_u, bad_stems);
                }
            }
            return false;
        };

        if (pk_endgame_polish()) return;

        while (now_sec() < deadline && !stop_flag.load() && out.evals < max_pk_evals && stale < max_stale) {
            ++cur_step;
            std::string cand = cur;
            int cnt[3] = {0, 0, 0};
            count_pairs(cand, g.pt0, cnt[0], cnt[1], cnt[2]);
            double u = uni(rng);
            bool did_move = false;

            if (u < 0.30 && !extra_u.empty()) {
                // Loop-busting mutation: break an extra competing pair `(p, q)` in pred \ target!
                int p = extra_u[std::uniform_int_distribution<int>(0, static_cast<int>(extra_u.size()) - 1)(rng)];
                std::vector<int> ppt;
                try { ppt = pair_table(cur_pred); } catch (...) {}
                char partner = (p < static_cast<int>(ppt.size()) && ppt[p] >= 0) ? cand[ppt[p]] : '\0';
                std::vector<char> choices;
                for (char ch : {'A', 'C', 'U', 'G'}) {
                    if (ch == cand[p]) continue;
                    if (ch == 'G' && eq.qb.hi[0] == 0) continue;
                    if (partner && is_canonical(ch, partner)) continue;
                    choices.push_back(ch);
                }
                if (!choices.empty()) {
                    cand[p] = choices[std::uniform_int_distribution<int>(0, static_cast<int>(choices.size()) - 1)(rng)];
                    did_move = true;
                }
            }
            if (!did_move && u < 0.52 && !free_pl.empty()) {
                // Flip missing (or random free) pair orientation
                const auto& pool = !miss_pl.empty() ? miss_pl : free_pl;
                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                int j = g.pt0[i];
                if (cand[i] != cand[j]) { std::swap(cand[i], cand[j]); did_move = true; }
            }
            if (!did_move && u < 0.68 && !mod_stems.empty()) {
                // Whole-stem polarity flip (breaks competing crossing-stem duplexes!)
                const auto& pool = !bad_stems.empty() ? bad_stems : mod_stems;
                int sid = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                for (const auto& pr : g.stems[sid].pairs) {
                    if (!pz.locked[pr.first] && !pz.locked[pr.second] && cand[pr.first] != cand[pr.second]) {
                        std::swap(cand[pr.first], cand[pr.second]);
                        did_move = true;
                    }
                }
            }
            if (!did_move && u < 0.84 && free_pl.size() >= 2) {
                // Donor pair swap (prefer putting GC on missing/end pair!)
                const auto& pool = !miss_pl.empty() ? miss_pl : free_pl;
                int i1 = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                int i2 = free_pl[std::uniform_int_distribution<int>(0, static_cast<int>(free_pl.size()) - 1)(rng)];
                if (i1 != i2) {
                    int j1 = g.pt0[i1], j2 = g.pt0[i2];
                    int fl = std::uniform_int_distribution<int>(0, 3)(rng);
                    char a1 = cand[i1], b1 = cand[j1], a2 = cand[i2], b2 = cand[j2];
                    cand[i1] = (fl & 1) ? b2 : a2; cand[j1] = (fl & 1) ? a2 : b2;
                    cand[i2] = (fl & 2) ? b1 : a1; cand[j2] = (fl & 2) ? a1 : b1;
                    did_move = true;
                }
            }
            if (!did_move && u < 0.90 && !half_pl.empty()) {
                // Half-locked wobble move (G:C <-> G:U, U:A <-> U:G)
                int i = half_pl[std::uniform_int_distribution<int>(0, static_cast<int>(half_pl.size()) - 1)(rng)];
                int j = g.pt0[i];
                int ok = pair_kind(cand[i], cand[j]);
                int nks[3]; int nn = eq.pair_kind_choices(pz, g, i, nks);
                if (nn >= 2) {
                    int nk = (nks[0] == ok) ? nks[1] : nks[0];
                    if (eq.qb.kind_allowed_single(ok, nk, cnt)) {
                        char na, nb;
                        if (eq.assign_pair_chars(pz, i, j, nk, 0, na, nb)) { cand[i] = na; cand[j] = nb; did_move = true; }
                    }
                }
            }
            if (!did_move && !free_pl.empty() && uni(rng) < 0.45) {
                // Slack single-pair type change
                const auto& pool = !miss_pl.empty() ? miss_pl : free_pl;
                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                int j = g.pt0[i]; int ok = pair_kind(cand[i], cand[j]);
                int nk = std::uniform_int_distribution<int>(0, 2)(rng);
                int o = std::uniform_int_distribution<int>(0, 1)(rng);
                if (nk != ok && eq.qb.kind_allowed_single(ok, nk, cnt)) {
                    cand[i] = KP[nk][o][0]; cand[j] = KP[nk][o][1]; did_move = true;
                }
            }
            if (!did_move && !free_u.empty()) {
                const char* B = (eq.qb.hi[0] == 0) ? "ACU" : "AACUG";
                int bl = (eq.qb.hi[0] == 0) ? 3 : 5;
                int p = free_u[std::uniform_int_distribution<int>(0, static_cast<int>(free_u.size()) - 1)(rng)];
                cand[p] = B[std::uniform_int_distribution<int>(0, bl - 1)(rng)];
                did_move = true;
            }
            if (!did_move || cand == cur) continue;
            if (eq.qb.has_consec && !check_consec_ok(cand, pz.con.max_consec)) continue;
            if (eq.total_viol(pz, g, cand) > cur_viol) continue;
            if (seen_seqs.count(cand)) continue;
            if (seen_seqs.size() > 32768) seen_seqs.clear();
            seen_seqs.insert(cand);

            std::string pred; int bp = 0, viol = 0; bool s_ok = false;
            if (!eval_pk(cand, pred, bp, viol, s_ok)) continue;
            update_best(cand, bp, viol);
            if (s_ok) {
                stop_flag.store(true);
                out.solved = true; out.seq = cand; out.bp = 0; out.gap = 0.0; out.stage = "np_pk_sa";
                return;
            }
            double temp = 0.4 + 1.4 * std::max(0.0, 1.0 - cur_step / 250.0);
            bool accept = (viol < cur_viol) || (viol == cur_viol && bp <= cur_bp) ||
                          (viol == cur_viol && uni(rng) < std::exp(-(bp - cur_bp) / temp));
            if (viol == cur_viol && bp < local_best_bp) { local_best_bp = bp; stale = 0; }
            else ++stale;
            if (accept) {
                cur = cand; cur_pred = pred; cur_bp = bp; cur_viol = viol;
                collect_pk_defects(cur_pred, miss_pl, extra_u, bad_stems);
                if (cur_bp <= 4 && cur_viol == 0 && pk_endgame_polish()) return;
            }
        }
        ++restart;
    }
    if (has_best) {
        out.seq = best_seq; out.bp = best_bp; out.gap = 0.0;
        if (best_bp > 0) out.reasons.push_back("SHAPE,0: pred != target");
    }
}

// ---------- NuPACK Multi-State Switch Solver (nested + mixed PK/aptamer, fork-safe!) ----------
inline void solve_nupack_switch(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                double deadline, std::atomic<bool>& stop_flag,
                                int seed, SolveOutcome& out, const std::string& init_seq = "") {
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 54321ULL);
    int n = pz.n;
    int ns = static_cast<int>(pz.states.size());
    std::vector<int> nested_ks, pk_ks;
    std::vector<std::vector<char>> state_ext_ml(ns);
    std::vector<char> union_ext_ml(n, 0);
    for (int k = 0; k < ns; ++k) {
        if (!pz.is_state_required(k)) continue;
        if (pz.states[k].has_pk || pz.states[k].type == "pseudoknot") pk_ks.push_back(k);
        else {
            nested_ks.push_back(k);
            state_ext_ml[k] = compute_ext_ml_mask_pt(pz.states[k].target_pt);
            for (int i = 0; i < n; ++i) if (state_ext_ml[k][i]) union_ext_ml[i] = 1;
        }
    }
    bool has_pk = !pk_ks.empty();
    NuPackPkForkWorker pkw;

    // Build AC-3 groups across ALL required states (handles locked components cleanly!)
    std::vector<AC3Group> groups;
    std::vector<int> movable_ids, group_at, free_unpaired;
    std::vector<std::pair<int, int>> union_edges;
    build_ac3_groups(pz, g, rng, groups, movable_ids, group_at, free_unpaired, union_edges);

    // Optional Vienna2 surrogate pre-solve on nested states
    std::string best_seq = init_seq;
    int best_bp = 999999, best_viol = 999999;
    double best_gap = 1e9;
    bool has_best = false;

    if (best_seq.empty() && !nested_ks.empty() && hub.v2.available && (deadline - now_sec()) >= 4.0) {
        Puzzle vpz = pz;
        vpz.folder = "Vienna2";
        if (has_pk) {
            vpz.states.clear();
            vpz.con.shape_states.clear();
            for (size_t idx = 0; idx < nested_ks.size(); ++idx) {
                vpz.states.push_back(pz.states[nested_ks[idx]]);
                vpz.con.shape_states.push_back(static_cast<int>(idx));
            }
        }
        TargetGraph vg = TargetGraph::build(vpz);
        SolveOutcome vout;
        double v_lim = std::min(deadline - 2.0, now_sec() + std::min(6.0, (deadline - now_sec()) * 0.25));
        solve_mfe_worker(vpz, vg, hub, v_lim, stop_flag, 0, seed + 77, vout);
        stop_flag.store(false);
        if (!vout.seq.empty()) best_seq = vout.seq;
    }

    // Track nested rivals for ultra-fast np_energy screening across all nested states!
    std::deque<NpRivalItem> nested_rivals;
    auto add_nested_rival = [&](const std::string& st, const std::vector<int>& pt0) {
        for (const auto& r : nested_rivals) if (r.st == st) return;
        NpRivalItem rv;
        rv.st = st; rv.pt0 = pt0;
        for (int i = 0; i < n; ++i) if (pt0[i] > i) rv.pairs.push_back({i, pt0[i]});
        if (nested_rivals.size() >= 64) nested_rivals.pop_front();
        nested_rivals.push_back(std::move(rv));
    };

    auto eval_nested_screen = [&](const std::string& s, double& worst_gap_out) -> bool {
        if (count_ext_ml_gu_states(pz, s, state_ext_ml) > 0) return false;
        worst_gap_out = 0.0;
        for (int k : nested_ks) {
            const auto& st = pz.states[k];
            double et = np_round2(hub.np.energy(s, st.target));
            et -= state_bonus_mag(st.target_pt, st);
            if (et > 50000.0) return false;
            double state_worst = 0.0;
            for (const auto& rv : nested_rivals) {
                bool can = true;
                for (const auto& bp : rv.pairs) if (!is_canonical(s[bp.first], s[bp.second])) { can = false; break; }
                if (!can) continue;
                double er = np_round2(hub.np.energy(s, rv.st));
                if (st.uses_loop_site() && st.loop.valid && has_site(rv.pt0, st.loop)) er -= st.bonus_pos * 0.01;
                if (er > 50000.0) continue;
                if (et - er > state_worst) state_worst = et - er;
            }
            worst_gap_out += state_worst;
        }
        return true;
    };

    auto eval_switch = [&](const std::string& s, bool force_pk, int& bp_tot, int& nested_bp,
                           double& gap_tot, int& viol, bool& solved, std::vector<std::string>& preds_out) -> bool {
        solved = false; bp_tot = 0; nested_bp = 0; gap_tot = 0.0;
        viol = count_ext_ml_gu_states(pz, s, state_ext_ml);
        preds_out.assign(ns, "");
        if (current_rss_mb() > 2048) return false;
        std::string cached_mfe; double cached_mfe_e = 0.0; bool has_mfe = false;
        for (int k : nested_ks) {
            const auto& st = pz.states[k];
            double ep = 0.0;
            bool ok = false;
            if (st.uses_loop_site()) {
                ok = hub.np.fold_site(s, st.loop.i - 1, st.loop.p - 1, st.loop.j - 1, st.loop.q - 1,
                                      st.bonus_pos, preds_out[k], ep);
            } else if (st.uses_old_site()) {
                if (!has_mfe) { ok = hub.np.fold(s, false, cached_mfe, cached_mfe_e); has_mfe = true; }
                else ok = true;
                if (ok) {
                    preds_out[k] = hub.np.old_site_fold(s, st, cached_mfe);
                    ep = hub.state_energy(pz, s, k, preds_out[k]);
                }
            } else {
                if (!has_mfe) { ok = hub.np.fold(s, false, cached_mfe, cached_mfe_e); has_mfe = true; }
                else ok = true;
                preds_out[k] = cached_mfe; ep = cached_mfe_e;
            }
            ++out.evals;
            if (!ok) return false;
            auto ppt = pair_table(preds_out[k]);
            add_nested_rival(preds_out[k], ppt);
            int d = bp_distance(st.target_pt, ppt);
            nested_bp += d; bp_tot += d;
            double et = np_round2(hub.np.energy(s, st.target));
            et -= state_bonus_mag(st.target_pt, st);
            if (et < 50000.0 && et - ep > 0.0) gap_tot += (et - ep);
        }
        bool run_pk = has_pk && (force_pk || nested_bp == 0);
        if (run_pk) {
            for (int k : pk_ks) {
                double rem = deadline - now_sec();
                if (rem <= 0.2) return false;
                double e = 0.0;
                bool ok = pkw.fold(hub, s, std::min(rem, n <= 70 ? 5.0 : 10.0), preds_out[k], e);
                ++out.evals;
                if (!ok) { bp_tot += n; continue; }
                auto ppt = pair_table(preds_out[k]);
                bp_tot += bp_distance(pz.states[k].target_pt, ppt);
            }
        } else if (has_pk) {
            bp_tot += static_cast<int>(pk_ks.size()) * (n / 4); // deferred PK penalty until nested states match
        }
        if (nested_bp == 0 && (!has_pk || run_pk) && bp_tot == 0) {
            auto fails = check_failures(pz, s, preds_out);
            if (fails.empty()) { solved = true; return true; }
            viol += static_cast<int>(fails.size());
        }
        return true;
    };

    auto sample_switch_open = [&](int variant) -> std::string {
        std::string s = pz.begin_seq;
        for (int i = 0; i < n; ++i) if (base_code(s[i]) < 0) s[i] = 'A';
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        double p_gc = (variant % 3 == 0) ? 0.65 : ((variant % 3 == 1) ? 0.45 : 0.80);
        for (const auto& ag : groups) {
            if (ag.indices.size() == 1) {
                int u = ag.indices[0];
                if (!pz.locked[u]) s[u] = (uni(rng) < 0.70) ? 'A' : (uni(rng) < 0.90 ? 'C' : 'U');
                continue;
            }
            if (!ag.options.empty()) {
                // Pick first option with zero ext/ML GU violations
                std::string pick = ag.options[0];
                for (int t = 0; t < 8; ++t) {
                    const std::string& cand = ag.options[std::uniform_int_distribution<int>(0, static_cast<int>(ag.options.size()) - 1)(rng)];
                    bool ok = true;
                    for (size_t k = 0; k < ag.indices.size() && ok; ++k) {
                        int u = ag.indices[k];
                        if (!union_ext_ml[u]) continue;
                        for (int v : g.union_adj[u]) {
                            if (!union_ext_ml[v]) continue;
                            auto it = std::find(ag.indices.begin(), ag.indices.end(), v);
                            if (it != ag.indices.end()) {
                                char bv = cand[static_cast<size_t>(it - ag.indices.begin())];
                                if (pair_kind(cand[k], bv) == 2) { ok = false; break; }
                            }
                        }
                    }
                    if (ok) { pick = cand; break; }
                }
                for (size_t k = 0; k < ag.indices.size(); ++k) if (!pz.locked[ag.indices[k]]) s[ag.indices[k]] = pick[k];
            } else {
                // Large component fallback: use union-graph bipartite colors avoiding ext/ML GU
                int cid = g.node_to_comp[ag.indices[0]];
                if (cid >= 0) {
                    const auto& ci = g.comps[cid];
                    int flip = std::uniform_int_distribution<int>(0, 1)(rng);
                    for (size_t k = 0; k < ci.nodes.size(); ++k) {
                        int u = ci.nodes[k];
                        if (pz.locked[u]) continue;
                        int c = ci.color[k] ^ flip;
                        bool gc = union_ext_ml[u] ? (uni(rng) < std::max(0.6, p_gc)) : (uni(rng) < p_gc);
                        s[u] = (c == 0) ? (gc ? 'G' : 'A') : (gc ? 'C' : 'U');
                    }
                }
            }
        }
        // Repair any remaining ext/ML GU pairs in `s`
        for (int k : nested_ks) {
            const auto& pt = pz.states[k].target_pt;
            for (int i = 0; i < n; ++i) {
                int j = pt[i];
                if (j > i && (state_ext_ml[k][i] || state_ext_ml[k][j]) && pair_kind(s[i], s[j]) == 2) {
                    if (!pz.locked[j]) s[j] = (s[i] == 'G') ? 'C' : 'A';
                    else if (!pz.locked[i]) s[i] = (s[j] == 'G') ? 'C' : 'A';
                }
            }
        }
        return s;
    };

    int restart = 0;
    while (now_sec() < deadline && !stop_flag.load() && current_rss_mb() <= 2048) {
        std::string cur = (restart == 0 && !best_seq.empty()) ? best_seq : sample_switch_open(restart);
        if (count_ext_ml_gu_states(pz, cur, state_ext_ml) > 0) {
            // Quick GC/AU cleanup
            for (int k : nested_ks) {
                const auto& pt = pz.states[k].target_pt;
                for (int i = 0; i < n; ++i) {
                    int j = pt[i];
                    if (j > i && (state_ext_ml[k][i] || state_ext_ml[k][j]) && pair_kind(cur[i], cur[j]) == 2) {
                        if (!pz.locked[j]) cur[j] = (cur[i] == 'G') ? 'C' : 'A';
                        else if (!pz.locked[i]) cur[i] = (cur[j] == 'G') ? 'C' : 'A';
                    }
                }
            }
        }
        int cur_bp = 0, cur_nbp = 0, cur_viol = 0; double cur_gap = 0.0; bool solved = false;
        std::vector<std::string> cur_preds;
        if (!eval_switch(cur, !has_pk, cur_bp, cur_nbp, cur_gap, cur_viol, solved, cur_preds)) { ++restart; continue; }
        if (!has_best || cur_viol < best_viol || (cur_viol == best_viol && cur_bp < best_bp) ||
            (cur_viol == best_viol && cur_bp == best_bp && cur_gap < best_gap)) {
            has_best = true; best_seq = cur; best_bp = cur_bp; best_viol = cur_viol; best_gap = cur_gap;
        }
        if (solved) {
            stop_flag.store(true);
            out.solved = true; out.seq = cur; out.bp = 0; out.gap = 0.0;
            out.stage = (restart == 0 && !init_seq.empty()) ? "np_sw_init" : (has_pk ? "np_pk_sw" : "np_sw");
            return;
        }

        int stale = 0;
        int spins = 0;
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        int max_stale = has_pk ? 80 : 120;
        int max_spins = 1500;
        while (now_sec() < deadline && !stop_flag.load() && stale < max_stale && spins < max_spins && current_rss_mb() <= 2048) {
            ++spins;
            std::string cand = cur;
            // On mixed PK+nested switches when nested states already match, prioritize PK-only pairs (e.g. 11365895)!
            std::vector<int> pk_only_pairs;
            if (has_pk && cur_nbp == 0) {
                for (int k : pk_ks) {
                    const auto& ppt_t = pz.states[k].target_pt;
                    for (int i = 0; i < n; ++i) {
                        int j = ppt_t[i];
                        if (j > i && !pz.locked[i] && !pz.locked[j]) {
                            bool in_nested = false;
                            for (int nk : nested_ks) if (pz.states[nk].target_pt[i] >= 0 || pz.states[nk].target_pt[j] >= 0) in_nested = true;
                            if (!in_nested) pk_only_pairs.push_back(i);
                        }
                    }
                }
            }
            if (!pk_only_pairs.empty() && uni(rng) < 0.70) {
                int i = pk_only_pairs[std::uniform_int_distribution<int>(0, static_cast<int>(pk_only_pairs.size()) - 1)(rng)];
                int j = pz.states[pk_ks[0]].target_pt[i];
                if (j > i) {
                    // Toggle orientation or GC/AU strength (avoid GU on PK stem ends!)
                    static const char* PKP[4] = {"GC", "CG", "AU", "UA"};
                    const char* p = PKP[std::uniform_int_distribution<int>(0, 3)(rng)];
                    cand[i] = p[0]; cand[j] = p[1];
                }
            } else if (!movable_ids.empty() && uni(rng) < 0.72) {
                int gid = movable_ids[std::uniform_int_distribution<int>(0, static_cast<int>(movable_ids.size()) - 1)(rng)];
                const auto& ag = groups[gid];
                if (!ag.options.empty()) {
                    const std::string& opt = ag.options[std::uniform_int_distribution<int>(0, static_cast<int>(ag.options.size()) - 1)(rng)];
                    for (size_t k = 0; k < ag.indices.size(); ++k) if (!pz.locked[ag.indices[k]]) cand[ag.indices[k]] = opt[k];
                }
            } else if (!free_unpaired.empty()) {
                int p = free_unpaired[std::uniform_int_distribution<int>(0, static_cast<int>(free_unpaired.size()) - 1)(rng)];
                cand[p] = "AAACG"[std::uniform_int_distribution<int>(0, 4)(rng)];
            }
            if (cand == cur) continue;
            // Enforce union-graph canonicality & ext/ML no-GU
            bool ok = true;
            for (const auto& e : union_edges) {
                if (!is_canonical(cand[e.first], cand[e.second])) { ok = false; break; }
            }
            if (!ok) continue;
            double sc_gap = 0.0;
            if (!eval_nested_screen(cand, sc_gap)) continue;
            if (cur_nbp > 0 && sc_gap > cur_gap + 2.0 && uni(rng) > 0.25) continue;

            int bp = 0, nbp = 0, viol = 0; double gap = 0.0; bool s_ok = false;
            std::vector<std::string> preds;
            if (!eval_switch(cand, false, bp, nbp, gap, viol, s_ok, preds)) continue;
            spins = 0;
            if (s_ok) {
                stop_flag.store(true);
                out.solved = true; out.seq = cand; out.bp = 0; out.gap = 0.0;
                out.stage = has_pk ? "np_pk_sw_sa" : "np_sw_sa";
                return;
            }
            bool imp = (viol < best_viol || (viol == best_viol && bp < best_bp) ||
                        (viol == best_viol && bp == best_bp && gap < best_gap - 1e-6));
            if (imp) { best_seq = cand; best_bp = bp; best_viol = viol; best_gap = gap; stale = 0; }
            else ++stale;
            bool acc = (viol < cur_viol) || (viol == cur_viol && bp < cur_bp) ||
                       (viol == cur_viol && bp == cur_bp && gap <= cur_gap) ||
                       (viol == cur_viol && gap <= cur_gap + 1.2 && uni(rng) < 0.30) ||
                       (has_pk && nbp == 0 && viol == 0 && uni(rng) < 0.50);
            if (acc) { cur = cand; cur_bp = bp; cur_nbp = nbp; cur_gap = gap; cur_viol = viol; cur_preds = preds; }
        }
        ++restart;
    }
    if (has_best) {
        out.seq = best_seq; out.bp = best_bp; out.gap = np_round2(best_gap);
        if (best_bp > 0) out.reasons.push_back("SHAPE: switch != target");
    }
}

// Single-threaded-per-process NuPACK 3.0.6 solver (respects NUPACK global state, ext/ML GU rule, & PK crash safety)
inline void solve_nupack(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                         double deadline, std::atomic<bool>& stop_flag,
                         int seed, SolveOutcome& out,
                         const std::string& init_seq = "", bool polish_only = false) {
    bool is_switch = (pz.states.size() > 1);
    bool has_pk = false;
    for (const auto& st : pz.states) if (st.has_pk || st.type == "pseudoknot") has_pk = true;

    if (is_switch) {
        solve_nupack_switch(pz, g, hub, deadline, stop_flag, seed, out, init_seq);
        return;
    }
    if (has_pk) {
        solve_nupack_pk(pz, g, hub, deadline, stop_flag, seed, out, init_seq);
        return;
    }

    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 12345ULL);
    std::vector<char> ext_ml = compute_ext_ml_mask_pt(g.pt0);
    NuPackQuota nq = NuPackQuota::build(pz, g, ext_ml);
    std::vector<double> need_w, donor_w;
    build_pair_leverage(pz, g, need_w, donor_w);
    std::vector<LoopMotif> motifs = build_loop_motifs(pz, g);
    std::vector<std::vector<int>> pos_to_motifs(pz.n);
    for (size_t li = 0; li < motifs.size(); ++li) {
        const auto& lm = motifs[li];
        pos_to_motifs[lm.i].push_back(static_cast<int>(li));
        pos_to_motifs[lm.j].push_back(static_cast<int>(li));
        if (lm.p >= 0) {
            pos_to_motifs[lm.p].push_back(static_cast<int>(li));
            pos_to_motifs[lm.q].push_back(static_cast<int>(li));
        }
        for (int x : lm.loop_pos) pos_to_motifs[x].push_back(static_cast<int>(li));
        for (int x : lm.flank_pos) pos_to_motifs[x].push_back(static_cast<int>(li));
        for (int cl : lm.child_lefts) {
            pos_to_motifs[cl].push_back(static_cast<int>(li));
            pos_to_motifs[g.pt0[cl]].push_back(static_cast<int>(li));
        }
    }

    SingleNpContext ctx(pz, g, nq, motifs, pos_to_motifs, need_w, donor_w, hub, stop_flag, &out.evals);
    NpState best;

    auto commit_best = [&]() {
        if (!best.seq.empty()) {
            out.seq = best.seq;
            out.bp = best.bp;
            out.gap = best.gap;
            out.reasons = best.reasons;
            out.stage = best.stage;
            if (best.solved) out.solved = true;
        }
    };

    // 0. Handle explicit --init-seq seed first (repair -> evaluate -> P1-P5 polish)
    if (!init_seq.empty()) {
        std::string rep = repair_np_seed(init_seq, ctx, 0, rng);
        NpState cur;
        if (ctx.fold_eval(rep, cur, "np_init")) {
            if (ctx.better(cur, best)) best = cur;
            if (cur.solved) { stop_flag.store(true); commit_best(); return; }
            if (cur.bp <= 16 && now_sec() < deadline) {
                double p_lim = polish_only ? deadline : std::min(deadline, now_sec() + std::max(8.0, (deadline - now_sec()) * 0.65));
                if (polish_near_miss_np(ctx, cur, best, p_lim, 12, true)) {
                    stop_flag.store(true); commit_best(); return;
                }
            }
        }
        if (polish_only || now_sec() >= deadline) { commit_best(); return; }
    }

    // 1. Fast Vienna2 surrogate warm-start for ALL nested single-state NuPACK puzzles!
    // Locks the unlocked partner of any half-locked ext/ML G/U pair to C/A so Vienna2 never violates NuPACK's +200k rule!
    if (hub.v2.available && (deadline - now_sec()) >= 3.0) {
        int max_v2_rounds = (pz.n >= 600) ? 2 : 3;
        for (int vr = 0; vr < max_v2_rounds && now_sec() < deadline - 1.5 && !stop_flag.load() && ctx.rss_ok(); ++vr) {
            if (vr > 0 && best.bp <= 4 && best.tviol == 0) break;
            Puzzle vpz = pz;
            vpz.folder = "Vienna2";
            for (const auto& pr : g.pairs_0) {
                int i = pr.first, j = pr.second;
                if (!nq.forbids_gu(i, j)) continue;
                if (vpz.locked[i] != vpz.locked[j]) {
                    char lb = vpz.locked[i] ? vpz.begin_seq[i] : vpz.begin_seq[j];
                    int fp = vpz.locked[i] ? j : i;
                    if (lb == 'G') { vpz.locked[fp] = true; vpz.begin_seq[fp] = 'C'; }
                    else if (lb == 'U') { vpz.locked[fp] = true; vpz.begin_seq[fp] = 'A'; }
                }
            }
            double rem = deadline - now_sec();
            double v_cap = (pz.n >= 600) ? 18.0 : (pz.n >= 200 ? 15.0 : 8.0);
            double v_lim = std::min(deadline - 1.5, now_sec() + std::min(v_cap, rem * (vr == 0 ? 0.35 : 0.22)));
            SolveOutcome vout;
            if (vr == 0 && eligible_au_lowgc(vpz) && vpz.con.max_gc <= 25) {
                solve_au_lowgc(vpz, g, hub, v_lim, stop_flag, vout, rng);
            } else {
                solve_mfe_worker(vpz, g, hub, v_lim, stop_flag, 0, seed + 99 + vr * 101, vout);
            }
            stop_flag.store(false);
            if (vout.seq.empty()) continue;

            std::string rep = repair_np_seed(vout.seq, ctx, vr % 3, rng);
            if (ctx.folded_seen.count(rep)) continue;
            ctx.remember_folded(rep);
            NpState cur;
            if (!ctx.fold_eval(rep, cur, "np_v2_surrogate")) continue;
            if (ctx.better(cur, best)) best = cur;
            if (cur.solved) { stop_flag.store(true); commit_best(); return; }
            if (cur.bp <= 16 && now_sec() < deadline && ctx.rss_ok()) {
                double p_cap = (pz.n >= 600) ? std::max(45.0, (deadline - now_sec()) * 0.85) : 18.0;
                double p_lim = std::min(deadline, now_sec() + std::min(p_cap, (deadline - now_sec()) * (pz.n >= 600 ? 0.90 : 0.55)));
                if (polish_near_miss_np(ctx, cur, best, p_lim, pz.n >= 600 ? 20 : 10, true)) {
                    stop_flag.store(true); commit_best(); return;
                }
            }
        }
    }

    // 2. Direct AU-only / omit-G opening + NuPACK P1-P5 polish for unlocked low-GC nested targets
    if (eligible_au_lowgc(pz) && pz.con.max_gc <= 25 && now_sec() < deadline && !stop_flag.load() && ctx.rss_ok()) {
        SolveOutcome au_out;
        double au_lim = std::min(deadline, now_sec() + std::min(25.0, (deadline - now_sec()) * 0.45));
        solve_au_lowgc(pz, g, hub, au_lim, stop_flag, au_out, rng);
        out.evals += au_out.evals;
        if (au_out.solved) {
            stop_flag.store(true);
            out.solved = true; out.seq = au_out.seq; out.bp = 0; out.gap = 0.0; out.stage = "np_au_lowgc";
            return;
        }
        if (!au_out.seq.empty()) {
            std::string rep = repair_np_seed(au_out.seq, ctx, 0, rng);
            if (!ctx.folded_seen.count(rep)) {
                ctx.remember_folded(rep);
                NpState cur;
                if (ctx.fold_eval(rep, cur, "np_au_repair")) {
                    if (ctx.better(cur, best)) best = cur;
                    if (cur.solved) { stop_flag.store(true); commit_best(); return; }
                    if (cur.bp <= 16 && now_sec() < deadline) {
                        if (polish_near_miss_np(ctx, cur, best, deadline, 10, true)) {
                            stop_flag.store(true); commit_best(); return;
                        }
                    }
                }
            }
        }
    }

    // 3. Direct NuPACK quota-aware SA + half-locked wobble moves + ext/ML no-GU + P1-P5 polish
    int restart = 0;
    const std::string unp_alpha = (nq.eq.qb.hi[0] == 0 && nq.eq.qb.hi[2] == 0) ? "ACU" : "AGUC";
    static const char* KP[3][2] = {{"GC", "CG"}, {"AU", "UA"}, {"GU", "UG"}};

    while (now_sec() < deadline && !stop_flag.load() && ctx.rss_ok()) {
        std::string cur_s = (restart == 0 && !best.seq.empty()) ? best.seq : make_nupack_opening(pz, g, nq, rng, restart);
        if (!nq.is_feasible(pz, g, cur_s)) cur_s = repair_np_seed(cur_s, ctx, restart % 3, rng);
        NpState cur;
        if (!ctx.fold_eval(cur_s, cur, "np_opening")) { ++restart; continue; }
        if (ctx.better(cur, best)) best = cur;
        if (cur.solved) { stop_flag.store(true); commit_best(); return; }

        if (cur.bp <= 10 && now_sec() < deadline && ctx.rss_ok()) {
            double p_lim = std::min(deadline, now_sec() + std::min(15.0, (deadline - now_sec()) * 0.50));
            if (polish_near_miss_np(ctx, cur, best, p_lim, 8, true)) {
                stop_flag.store(true); commit_best(); return;
            }
        }

        double r_end = std::min(deadline, now_sec() + (pz.n >= 600 ? 45.0 : 20.0));
        int stale = 0;
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        NpDefectNb nb = build_np_defect_nb(ctx, cur.seq, cur, 3);

        while (now_sec() < r_end && !stop_flag.load() && stale < 100 && ctx.rss_ok()) {
            std::string cand = cur.seq;
            int cnt[3] = {0, 0, 0};
            count_pairs(cand, g.pt0, cnt[0], cnt[1], cnt[2]);
            double u = uni(rng);
            bool moved = false;

            if (u < 0.25 && !nb.extra_u.empty()) {
                int p = nb.extra_u[std::uniform_int_distribution<int>(0, static_cast<int>(nb.extra_u.size()) - 1)(rng)];
                cand[p] = unp_alpha[std::uniform_int_distribution<int>(0, static_cast<int>(unp_alpha.size()) - 1)(rng)];
                moved = true;
            } else if (u < 0.48 && !nq.free_pl.empty()) {
                const auto& pool = !nb.nb_pl.empty() ? nb.nb_pl : nq.free_pl;
                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                int j = g.pt0[i];
                if (cand[i] != cand[j]) { std::swap(cand[i], cand[j]); moved = true; }
            } else if (u < 0.65 && !nq.half_pl.empty()) {
                // Half-locked wobble move (strictly outside ext_ml!)
                const auto& pool = !nb.nb_half.empty() ? nb.nb_half : nq.half_pl;
                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                int j = g.pt0[i]; int ok = pair_kind(cand[i], cand[j]);
                int nks[3]; int nn = nq.pair_kind_choices(pz, g, i, nks);
                if (nn >= 2) {
                    int nk = (nks[0] == ok) ? nks[1] : nks[0];
                    if (nq.eq.qb.kind_allowed_single(ok, nk, cnt)) {
                        char na, nbch;
                        if (nq.assign_pair_chars(pz, i, j, nk, 0, na, nbch)) { cand[i] = na; cand[j] = nbch; moved = true; }
                    }
                }
            } else if (u < 0.82 && nq.free_pl.size() >= 2) {
                const auto& pool = !nb.nb_pl.empty() ? nb.nb_pl : nq.free_pl;
                int i1 = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                int i2 = nq.free_pl[std::uniform_int_distribution<int>(0, static_cast<int>(nq.free_pl.size()) - 1)(rng)];
                if (i1 != i2) {
                    int j1 = g.pt0[i1], j2 = g.pt0[i2];
                    int k1 = pair_kind(cand[i1], cand[j1]), k2 = pair_kind(cand[i2], cand[j2]);
                    if (!(k2 == 2 && nq.forbids_gu(i1, j1)) && !(k1 == 2 && nq.forbids_gu(i2, j2))) {
                        int fl = std::uniform_int_distribution<int>(0, 3)(rng);
                        char a1 = cand[i1], b1 = cand[j1], a2 = cand[i2], b2 = cand[j2];
                        cand[i1] = (fl & 1) ? b2 : a2; cand[j1] = (fl & 1) ? a2 : b2;
                        cand[i2] = (fl & 2) ? b1 : a1; cand[j2] = (fl & 2) ? a1 : b1;
                        moved = true;
                    }
                }
            } else if (u < 0.90 && !nq.free_pl.empty()) {
                const auto& pool = !nb.nb_pl.empty() ? nb.nb_pl : nq.free_pl;
                int i = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                int j = g.pt0[i]; int ok = pair_kind(cand[i], cand[j]);
                int nks[3]; int nn = nq.pair_kind_choices(pz, g, i, nks);
                if (nn >= 2) {
                    int nk = nks[std::uniform_int_distribution<int>(0, nn - 1)(rng)];
                    if (nk != ok && nq.eq.qb.kind_allowed_single(ok, nk, cnt)) {
                        int o = std::uniform_int_distribution<int>(0, 1)(rng);
                        cand[i] = KP[nk][o][0]; cand[j] = KP[nk][o][1]; moved = true;
                    }
                }
            } else if (!g.unpaired_0.empty()) {
                const auto& pool = !nb.nb_u.empty() ? nb.nb_u : g.unpaired_0;
                int p = pool[std::uniform_int_distribution<int>(0, static_cast<int>(pool.size()) - 1)(rng)];
                if (!pz.locked[p]) {
                    cand[p] = unp_alpha[std::uniform_int_distribution<int>(0, static_cast<int>(unp_alpha.size()) - 1)(rng)];
                    moved = true;
                }
            }
            if (!moved || cand == cur.seq) continue;
            if (nq.eq.qb.has_consec && !check_consec_ok(cand, pz.con.max_consec)) continue;
            if (nq.total_viol(pz, g, cand) > cur.tviol) continue;
            double gp = 1e9, et = 1e9;
            if (!ctx.screen(cand, cur.gap + 2.5, gp, et) && uni(rng) > 0.15) continue;

            NpState ns;
            if (!ctx.fold_eval(cand, ns, "np_sa")) continue;
            if (ns.solved) { best = ns; stop_flag.store(true); commit_best(); return; }
            bool acc = ctx.better(ns, cur) || (ns.tviol == cur.tviol && ns.gap <= cur.gap + 1.0 && uni(rng) < 0.25);
            if (ctx.better(ns, best)) { best = ns; stale = 0; }
            else ++stale;
            if (acc) {
                cur = ns;
                nb = build_np_defect_nb(ctx, cur.seq, cur, 3);
                if (cur.bp <= 6 && cur.tviol == 0 && now_sec() < r_end) {
                    double p_lim = std::min(r_end, now_sec() + 8.0);
                    if (polish_near_miss_np(ctx, cur, best, p_lim, 6, true)) {
                        stop_flag.store(true); commit_best(); return;
                    }
                }
            }
        }
        ++restart;
    }
    commit_best();
}

}  // namespace rnanvil
#endif
