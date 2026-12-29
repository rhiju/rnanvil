#pragma once
#include "solver_mfe.hpp"
#include <array>
#include <cctype>
#include <tuple>

// Common representation for the two single-state solvers. Only retain O(n)
// summaries of a PF call in the archive and beam, never Vienna's DP arrays.
namespace rnanvil::boltz_detail {
using std::string;
using std::vector;
using Ranked = vector<std::pair<double, string>>;
inline constexpr const char* bases[] = {"GC", "CG", "AU", "UA", "GU", "UG"};

struct State {
    string seq, pred;
    vector<int> pt, comp;
    vector<double> defect, p_comp;
    int bp = 0, violations = 0;
    double gap = 0, mfe = 0, target = 0;
    double ned = 1, lfd = 1, nll = 0;

    auto rank() const { return std::make_tuple(violations, bp, gap, ned); }

    void summarize(const TargetGraph& g, const Ensemble& ens, double target_energy) {
        nll = std::max(0., (target_energy - ens.energy) / Ensemble::kT);
        defect.resize(g.n);
        comp.assign(g.n, -1);
        p_comp.assign(g.n, 0.);
        ned = lfd = 0;
        int local = 0;
        auto wrong = [&](int i) { return pt[i] != g.pt0[i]; };
        for (int i = 0; i < g.n; ++i) {
            defect[i] = std::max(0., 1 - ens.probability(i, g.pt0[i]));
            ned += defect[i];
            if (wrong(i) || (i && wrong(i-1)) || (i+1 < g.n && wrong(i+1))) {
                lfd += defect[i];
                ++local;
            }
            for (int j = 0; j < g.n; ++j) {
                double p = ens.probability(i, j);
                if (j != g.pt0[i] && p > p_comp[i]) {
                    comp[i] = j;
                    p_comp[i] = p;
                }
            }
        }
        ned /= g.n;
        lfd /= std::max(1, local);
    }
};

struct Context {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    const double start, deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    const u1::ExactQuota quota;
    const vector<LoopMotif> motifs;
    vector<int> pairs, loops;
    vector<double> leverage;
    string alpha;
    std::unordered_set<string> seen;

    Context(const Puzzle& p, const TargetGraph& g, EngineHub& hub, double end,
            std::atomic<bool>& stop, SolveOutcome& out, uint64_t seed)
        : p(p), g(g), hub(hub), start(now_sec()), deadline(end), stop(stop), out(out),
          rng(seed), quota(u1::ExactQuota::build(p,g)), motifs(build_loop_motifs(p,g)),
          pairs(quota.free_pl), leverage(p.n),
          alpha(!quota.qb.hi[0] && !quota.qb.hi[2] ? "ACU" : "ACGU") {
        pairs.insert(pairs.end(), quota.half_pl.begin(), quota.half_pl.end());
        for (int u : g.unpaired_0) if (!p.locked[u]) loops.push_back(u);
        for (const auto& stem : g.stems) {
            int len = stem.pairs.size();
            for (int k = 0; k < len; ++k) {
                auto [i,j] = stem.pairs[k];
                int depth = std::min(k, len-1-k);
                leverage[i] = len == 1 ? -40 : len == 2 ? -18 :
                    2*len + 5*depth - (depth == 0 ? 12 : 0) - (j-i == 4 ? 30 : 0);
            }
        }
    }

    bool done() const { return stop.load() || now_sec() >= deadline; }
    double random() { return std::generate_canonical<double, 53>(rng); }
    template<class T> auto pick(const T& a) { return a[rng() % a.size()]; }

    void progress(const char* stage, bool force = false) const {
        emit_wasm_progress(out.evals, out.seq.empty() ? p.n : out.bp, out.gap,
                           start, stage, out.seq, force);
    }

    int kind(const string& s, int i) const { return pair_kind(s[i], s[g.pt0[i]]); }

    // i is always the left endpoint. Check orientation as well as kind for
    // half-locked pairs, including the forced Watson-Crick complements.
    bool set_pair(string& s, int i, int code) const {
        int j = g.pt0[i];
        const char* b = bases[code];
        if ((p.locked[i] && p.begin_seq[i] != b[0]) ||
            (p.locked[j] && p.begin_seq[j] != b[1])) return false;
        s[i] = b[0];
        s[j] = b[1];
        return true;
    }

    bool assign(string& s, int i, int k) {
        int code = 2*k + rng()%2;
        return set_pair(s,i,code) || set_pair(s,i,code^1);
    }

    bool flip(string& s, int i) const {
        int j = g.pt0[i];
        if (p.locked[i] || p.locked[j]) return false;
        std::swap(s[i], s[j]);
        return true;
    }

    bool normalize(string& s) const {
        if (int(s.size()) != p.n) return false;
        for (int i = 0; i < p.n; ++i) {
            s[i] = p.locked[i] ? p.begin_seq[i] : std::toupper((unsigned char)s[i]);
            if (s[i] == 'T') s[i] = 'U';
            if (base_code(s[i]) < 0) return false;
        }
        for (auto [i,j] : g.pairs_0) {
            if (is_canonical(s[i],s[j])) continue;
            int c = 0;
            while (c < 6 && !set_pair(s,i,c)) ++c;
            if (c == 6) return false;
        }
        return true;
    }

    int violations(const string& s) const {
        for (int i = 0; i < p.n; ++i)
            if (p.locked[i] && s[i] != p.begin_seq[i]) return 100000;
        return quota.total_viol(p,g,s);
    }

    // Keep relaxed sequences private. A candidate can win even if its PF
    // later fails, but only the exact engine and validator can certify it.
    bool fold(const string& s, State& x, const char* stage) {
        if (done()) return false;
        auto ev = hub.evaluate(p, s, true);
        ++out.evals;
        if (int(ev.preds[0].size()) != p.n) return false;
        x = State{};
        x.seq = s;
        x.pred = std::move(ev.preds[0]);
        x.pt = pair_table(x.pred);
        x.bp = ev.bp;
        x.mfe = ev.e_preds[0];
        x.target = ev.e_targets[0];
        x.gap = ev.gap;
        x.violations = violations(s);
        bool solved = ev.solved && ev.bp == 0;
        if (!x.violations && (solved || out.seq.empty() ||
            std::tie(x.bp,x.gap) < std::tie(out.bp,out.gap))) {
            out.seq = s;
            out.bp = x.bp;
            out.gap = x.gap;
            out.solved = solved;
            out.stage = stage;
            out.reasons = std::move(ev.reasons);
            if (solved) stop.store(true);
            progress(stage,true);
        } else progress(stage);
        return true;
    }

    // Match the two opening distributions. Leave enough free pairs for
    // every outstanding minimum, even after assigning half-locked pairs.
    string opening(bool diverse) {
        string s = p.begin_seq;
        const auto& q = quota.qb;
        if (!normalize(s)) return {};
        int count[3];
        std::copy_n(quota.fixed_cnt, 3, count);
        for (int i : quota.half_pl) {
            int wc = (p.locked[i] ? s[i] : s[g.pt0[i]]) == 'G' ? 0 : 1;
            int k = random() < (diverse ? .70 : .50) ? wc : 2;
            if (count[k] >= q.hi[k]) k = k == 2 ? wc : 2;
            if (!assign(s,i,k)) return {};
            ++count[k];
        }
        auto order = quota.free_pl;
        std::shuffle(order.begin(),order.end(),rng);
        std::stable_sort(order.begin(),order.end(),[&](int i,int j) {
            return leverage[i] < leverage[j];
        });
        int left = order.size();
        for (int i : order) {
            --left;
            double weight[3] = {};
            for (int k = 0; k < 3; ++k) {
                if (count[k] >= q.hi[k]) continue;
                int need = 0;
                for (int a = 0; a < 3; ++a)
                    need += std::max(0, q.lo[a]-count[a]-(a == k));
                if (need <= left)
                    weight[k] = k == 0 ? (leverage[i]<0 ? .55 : .40) :
                                k == 1 ? .35 : (leverage[i]>0 ? .15 : .05);
            }
            int k = weight[0] ? 0 : weight[1] ? 1 : 2;
            if (!weight[k]) return {};
            if (diverse) {
                if (leverage[i]<0 && weight[0] && count[0]<q.lo[0]) k = 0;
                else if (leverage[i]>0 && weight[1] && count[1]<q.lo[1]) k = 1;
                else if (leverage[i]>0 && weight[2] && count[2]<q.lo[2]) k = 2;
                else k = std::discrete_distribution<int>(weight,weight+3)(rng);
            }
            assign(s,i,k);
            ++count[k];
        }
        string letters = alpha.size() == 3 ? (diverse ? "ACU" : "AAAUC") :
                                             (diverse ? "AAACCCUG" : "AAAUGC");
        for (int u : loops) s[u] = pick(letters);
        if (!diverse) {
            static const char* tetra[] = {"GAAA","UUCG","GCAA","CUUG"};
            for (auto [i,j] : g.pairs_0) if (j-i == 5) {
                bool free = true;
                for (int u=i+1; u<j; ++u) if (p.locked[u] || g.pt0[u]>=0) free=false;
                if (free) s.replace(i+1,4,q.hi[0] ? tetra[rng()%4] : "AAAA");
            }
        }
        return s;
    }

    // Both sides of an internal loop, including tandem mismatches.
    void boost(string& s, const LoopMotif& m) {
        static const char* mismatch[] = {"GA","AG","UU","AA","AC","CU"};
        auto tune = [&](int a,int b) {
            if (a >= b || g.pt0[a]>=0 || g.pt0[b]>=0) return;
            auto letters = mismatch[rng()%6];
            if (!p.locked[a]) s[a] = letters[0];
            if (!p.locked[b]) s[b] = letters[1];
        };
        tune(m.i+1,m.j-1);
        if (m.p>=0 && m.lgap>1 && m.rgap>1) tune(m.p-1,m.q+1);
        if (random()<.5) flip(s,m.i);
    }

    // Positions of a run that must be split, including its leading bases.
    template<class Offer>
    void run_repairs(const string& s, Offer offer) const {
        if (!quota.qb.has_consec) return;
        for (int u=0; u<p.n; ++u) {
            if (p.locked[u] || !consec_viol_at(s,u,p.con.max_consec)) continue;
            int j = g.pt0[u];
            if (j<0) {
                for (char b : alpha) {
                    auto t = s;
                    t[u] = b;
                    offer(t);
                }
            } else {
                auto t = s;
                if (flip(t,std::min(u,j))) offer(t);
            }
        }
    }
};

inline bool eligible(const Puzzle& p, const TargetGraph& g) {
    return p.valid && p.n > 0 && p.n <= 800 && p.states.size() == 1 &&
           p.is_state_required(0) && !p.states[0].has_pk && !p.con.req_pseudoknot &&
           int(g.pairs_0.size()) >= p.con.min_pairs;
}
} // namespace rnanvil::boltz_detail

namespace rnanvil::boltz_v1 {
using namespace boltz_detail;
inline constexpr char smooth_stage[] = "boltz_v1_smooth";
inline constexpr char mixed_stage[] = "boltz_v1_mix";
inline constexpr char escape_stage[] = "boltz_v1_esc";

inline double objective(const State& x, bool smooth) {
    return x.ned + .10*x.lfd + (smooth ? .14 : .12)*x.nll/x.seq.size()
        + .50*x.violations + (smooth ? 0 : .004*(x.gap+x.bp));
}

// PartitionFunctions::run multiplies the hint by 1.07. Rescale that
// argument to retry with a fresh init_pf_fold and the desired pf_scale.
// The library interface restores dangles=1 after each d2 energy call.
template<class Engine, class Cancel>
inline bool safe_partition(Engine& engine, State& x, const TargetGraph& g,
                           const string& target, Cancel cancel) {
    double et = engine.ensemble_energy(x.seq,target);
    double ep = engine.ensemble_energy(x.seq,x.pred);
    if (!std::isfinite(et) || !std::isfinite(ep)) return false;
    double ref = std::min({-.5,et,ep});
    Ensemble e;
    for (double factor : {1.07,1.15,1.25,1.40}) {
        if (cancel()) return false;
        double hint = std::max(factor*ref,-400.*g.n*Ensemble::kT)/1.07;
        // run also rejects null matrices, NaN probabilities and row overflow.
        if (engine.partition(x.seq,hint,e) && std::isfinite(e.energy)) {
            x.summarize(g,e,et);
            return true;
        }
    }
    return false;
}

struct Search : Context {
    using Context::Context;
    State best;
    vector<State> pool;

    // Use U1's packed pair-table energy cache for the d1 prescreen only.
    // Neither its quota repair nor its hill-climber controls this search.
    vector<vector<int>> mapping;
    vector<double> need, donor;
    u1::SingleVContext screen{p,g,quota,motifs,mapping,need,donor,hub,true,stop};

    bool evaluate(const string& s, State& x, const char* stage) {
        if (!seen.insert(s).second || !fold(s,x,stage) || done()) return false;
        screen.add_rival(x.pred,x.pt);
        if (!safe_partition(hub.v1,x,g,p.states[0].target,[&]{return done();})) return false;
        if (best.seq.empty() || x.rank() < best.rank()) best = x;
        if (!x.violations && x.bp <= 3) {
            pool.push_back(x);
            std::sort(pool.begin(),pool.end(),[](const State& a,const State& b) {
                return a.rank() < b.rank();
            });
            if (pool.size()>10) pool.pop_back();
        }
        return true;
    }

    // Greedily repair near-feasible starts, partitioning just the six
    // most promising conversions at each step.
    void repair(State& x) {
        while (x.violations && !done()) {
            Ranked moves;
            auto offer = [&](const string& s, double support) {
                int v = violations(s);
                if (v >= x.violations || seen.count(s)) return;
                double loss = screen.target_energy(s)-x.target;
                moves.emplace_back(loss + 3*v - .35*support,s);
            };
            run_repairs(x.seq,[&](const string& s){ offer(s,0); });
            for (int i : pairs) {
                double support = 0;
                for (int a : {i-1,i+1})
                    if (a>=0 && a<p.n && g.pair_to_stem[a]==g.pair_to_stem[i] && g.pt0[a]>a)
                        support += 1-x.defect[a];
                for (int c=0; c<6; ++c) {
                    auto s = x.seq;
                    if (set_pair(s,i,c)) offer(s,support);
                }
            }
            std::sort(moves.begin(),moves.end());
            State next;
            for (int k=0; k<std::min<int>(6,moves.size()) && !done(); ++k) {
                State y;
                if (evaluate(moves[k].second,y,smooth_stage) &&
                    (next.seq.empty() || y.rank()<next.rank())) next = std::move(y);
            }
            if (next.seq.empty()) break;
            x = std::move(next);
        }
    }

    string kick(const State& x, bool large) {
        auto s = x.seq;
        vector<int> hot;
        for (int i : quota.free_pl)
            if (x.pt[i]!=g.pt0[i] || x.defect[i]>.30) hot.push_back(i);
        for (int n=large ? 3+rng()%4 : 1; n>0 && !quota.free_pl.empty(); --n) {
            int i = pick(!hot.empty() && random()<.6 ? hot : quota.free_pl);
            if (random()<.5) flip(s,i);
            else {
                int a = pick(quota.free_pl);
                std::swap(s[i],s[a]);
                std::swap(s[g.pt0[i]],s[g.pt0[a]]);
                if (random()<.5) { flip(s,i); flip(s,a); }
            }
        }
        if (!loops.empty() && (!large || random()<.7)) {
            for (int n=large ? 1+rng()%3 : 1; n>0; --n) s[pick(loops)] = pick(alpha);
        }
        return s;
    }

    // Generate separate families before sampling the screen batch. This
    // avoids filling every slot with donor orientations of the first pair.
    vector<string> propose(const State& x, int stale) {
        std::array<vector<string>,5> family;
        std::unordered_set<string> unique;
        auto offer = [&](int f,const string& s) {
            if (s!=x.seq && !seen.count(s) && !violations(s) && unique.insert(s).second)
                family[f].push_back(s);
        };
        auto pressure = [&](int i) {
            return x.defect[i] + (x.pt[i]!=g.pt0[i] ? (g.pt0[i]<0 ? 1.2 : 1.5) : 0.);
        };
        auto hottest = [&](vector<int> a, size_t n) {
            std::shuffle(a.begin(),a.end(),rng);
            std::stable_sort(a.begin(),a.end(),[&](int i,int j){return pressure(i)>pressure(j);});
            if (a.size()>n) {
                auto end = std::find_if(a.begin()+n,a.end(),[&](int i){return pressure(i)<=.05;});
                std::shuffle(a.begin()+n,end,rng);
                a.resize(std::min<size_t>(n+2,end-a.begin()));
            }
            return a;
        };
        auto hot = hottest(pairs,6);
        auto unpaired = hottest(loops,8);
        std::array<vector<int>,3> donors;
        for (int i : quota.free_pl) donors[kind(x.seq,i)].push_back(i);
        for (auto& a : donors)
            std::sort(a.begin(),a.end(),[&](int i,int j){return pressure(i)<pressure(j);});

        // Include both units of strong off-target pairs even if the second
        // unit would fall below the independent defect cutoff.
        auto rivals = loops;
        for (int i : pairs) { rivals.push_back(i); rivals.push_back(g.pt0[i]); }
        std::sort(rivals.begin(),rivals.end(),[&](int i,int j){return x.p_comp[i]>x.p_comp[j];});
        auto unit = [&](int i){return g.pt0[i]<0 ? i : std::min(i,g.pt0[i]);};
        for (int a=0; a<std::min<int>(10,rivals.size()); ++a) {
            int i=rivals[a], j=x.comp[i];
            if (j<0 || x.p_comp[i]<.05) break;
            for (int b : {i,j}) {
                int l=unit(b);
                auto& list = g.pt0[b]<0 ? unpaired : hot;
                if (std::find(list.begin(),list.end(),l)==list.end()) list.push_back(l);
            }
            for (const char* ab : {"GA","AG","UU","CU","AC"}) {
                auto s=x.seq;
                if (g.pt0[i]<0) s[i]=ab[0]; else flip(s,unit(i));
                if (g.pt0[j]<0) s[j]=ab[1]; else flip(s,unit(j));
                if (!is_canonical(s[i],s[j])) offer(0,s);
            }
        }
        for (int i : hot) {
            int j = g.pt0[i], old = kind(x.seq,i);
            auto breaks = [&](const string& s) {
                for (int a : {i,j})
                    if (x.p_comp[a]>.05 && !is_canonical(s[a],s[x.comp[a]])) return true;
                return false;
            };
            for (int c=0; c<6; ++c) {
                auto s = x.seq;
                int k=c/2;
                if (!quota.qb.hi[k] || !set_pair(s,i,c) || s==x.seq) continue;
                offer(breaks(s) ? 0 : 1,s);
                if (k == old) {
                    for (int u : {i-1,i+1,j-1,j+1})
                        if (u>=0 && u<p.n && g.pt0[u]<0 && !p.locked[u])
                            for (char b : alpha) { auto t=s; t[u]=b; offer(3,t); }
                    continue;
                }
                int external = 0;
                for (int a : donors[k]) {
                    bool near = std::abs(a-i)<=3 || std::abs(g.pt0[a]-j)<=3;
                    if (!near && external++>=6) continue;
                    for (int o=0; o<2; ++o) {
                        auto t=s;
                        set_pair(t,a,2*old+o);
                        offer(breaks(t) ? 0 : 2,t);
                    }
                }
            }
            // Three-kind cycle leaves all counts unchanged.
            int k1=(old+1)%3, k2=(old+2)%3;
            if (!donors[k1].empty() && !donors[k2].empty()) {
                for (int a=0; a<4; ++a) {
                    auto s=x.seq;
                    if (!assign(s,i,k1)) continue;
                    assign(s,pick(donors[k1]),k2);
                    assign(s,pick(donors[k2]),old);
                    offer(4,s);
                }
            }
        }
        for (int u : unpaired) for (char b : alpha) {
            auto s=x.seq;
            s[u]=b;
            offer(x.p_comp[u]>.05 && !is_canonical(b,s[x.comp[u]]) ? 0 : 3,s);
        }
        for (const auto& m : motifs) {
            if (pressure(m.i)<.1 && std::none_of(m.loop_pos.begin(),m.loop_pos.end(),
                [&](int u){return pressure(u)>.1;})) continue;
            for (int k=0; k<5; ++k) {
                auto s=x.seq;
                boost(s,m);
                offer(3,s);
            }
        }
        for (int k=0; k<6; ++k) offer(4,kick(x,stale>=4));
        vector<string> batch;
        for (auto& a : family) std::shuffle(a.begin(),a.end(),rng);
        size_t limit = p.n<=220 ? 48 : 36;
        for (size_t k=0; batch.size()<limit; ++k) {
            auto n=batch.size();
            for (auto& a : family) if (k<a.size()) batch.push_back(std::move(a[k]));
            if (batch.size()==n) break;
        }
        return batch;
    }

    void run(vector<string> seeds, bool polish) {
        screen.max_rivals = 24;
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        if (!polish && seeds.empty()) seeds.push_back(make_quota_opening(p,g,rng));
        State cur;
        for (auto s : seeds) {
            if (done()) return;
            State x;
            if (!normalize(s) || !evaluate(s,x,smooth_stage)) continue;
            if (x.violations) repair(x);
            if (!x.violations && (cur.seq.empty() || objective(x,true)<objective(cur,true))) cur=x;
        }
        if (cur.seq.empty()) return;
        const int batch = p.n<=120 ? 5 : p.n<=240 ? 4 : 3;
        int stale=0, restarts=0, empty=0;
        double temp=.015;
        for (int step=0; !done(); ++step) {
            bool smooth = (step/6)%2==0;
            auto stage = smooth ? smooth_stage : mixed_stage;
            progress(stage);
            Ranked ranked;
            for (auto& s : propose(cur,stale)) {
                if (done()) return;
                double gp, et;
                screen.screen(s,1e9,gp,et);
                // Once all cached rivals are disrupted, discriminate by
                // target stability and allow a small amount of diversity.
                double score = std::max(-1.,gp)+.02*(et-cur.target)+.005*random();
                ranked.emplace_back(score,std::move(s));
            }
            std::sort(ranked.begin(),ranked.end());
            if (int(ranked.size())>batch+2)
                std::swap(ranked[batch],ranked[batch+rng()%(std::min<int>(18,ranked.size())-batch)]);
            State next;
            for (int k=0; k<std::min<int>(batch+1,ranked.size()) && !done(); ++k) {
                State y;
                if (!evaluate(ranked[k].second,y,stage)) continue;
                if (next.seq.empty() || objective(y,smooth)<objective(next,smooth)) next=std::move(y);
            }
            // A zero-gap hit can be hidden by the target-energy tie break.
            // Probe additional contenders with MFE only. Recheck the bound
            // against rivals added by the PF batch before each exact fold.
            int probes=0;
            for (size_t k=batch+1; k<ranked.size() && probes<batch && !done(); ++k) {
                const auto& s=ranked[k].second;
                double gp,et;
                if (!screen.screen(s,.02,gp,et)) continue;
                State y;
                ++probes;
                if (!fold(s,y,stage)) break;
                screen.add_rival(y.pred,y.pt);
                if (y.bp>cur.bp && y.gap>cur.gap) seen.insert(s);
            }
            ++stale;
            if (!next.seq.empty()) {
                empty=0;
                double delta=objective(next,smooth)-objective(cur,smooth);
                if (delta < -1e-6 || (!smooth && next.rank()<cur.rank())) {
                    cur=std::move(next);
                    stale=0;
                } else if (delta<.08 && random()<std::exp(-delta/temp)) cur=std::move(next);
            } else if (++empty>32) break;
            double frac=(now_sec()-start)/(deadline-start);
            temp=.035*std::pow(.08,std::fmod(frac*2.5,1.))+.003;
            if (stale >= (p.n<=200 ? 8 : 6) && !done()) {
                stale=0;
                ++restarts;
                progress(escape_stage);
                cur = !pool.empty() && restarts%2 ? pick(pool) : best;
                string s = !polish && restarts%3==0 && p.n<=240 ? opening(false) : kick(cur,true);
                State y;
                if (!s.empty() && !violations(s) && evaluate(s,y,escape_stage)) cur=std::move(y);
            }
        }
    }
};

inline void solve_boltz_v1(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                           double deadline, std::atomic<bool>& stop_flag,
                           int worker_id, int seed, SolveOutcome& out,
                           const std::vector<std::string>& init_seqs = {},
                           bool polish_only = false) {
    if (stop_flag.load() || now_sec()>=deadline || !eligible(pz,g) || pz.folder!="Vienna" ||
        pz.states[0].uses_old_site() || !hub.v1.has_partition()) return;
    Search search(pz,g,hub,deadline,stop_flag,out,uint64_t(seed)+17ULL*worker_id);
    search.run(init_seqs,polish_only);
}
} // namespace rnanvil::boltz_v1
