#pragma once
#include "solver_mfe.hpp"
#include <array>
#include <cctype>
#include <tuple>

namespace rnanvil::ef_polish {

using Seq = std::string;
using Table = std::vector<int>;
inline constexpr const char* pairs[] = {"GC","CG","AU","UA","GU","UG"};

struct Point {
    Seq s;
    Table pt;
    int bp = 0;
    double gap = 0;
    auto key() const { return std::make_pair(bp, gap); }
    double cost() const { return gap + .08 * bp; }
};

// A unit is either an unpaired base or the left endpoint of a target pair.
// Options include the half-locked G:C/U and U:A/G wobbles.
struct Search {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    double deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    double start = now_sec();
    u1::ExactQuota quota;
    double cgua;
    std::vector<Table> options;
    Table paired, unpaired, x, tid;
    std::vector<double> need, donor;
    EternaFoldParams::ViterbiWS ws;
    EternaFoldParams::ViterbiWS64 exact_ws;
    std::deque<Table> bank;
    std::unordered_set<Seq> seen;
    Point best_by_bp, best_by_gap;

    Search(const Puzzle& p, const TargetGraph& g, EngineHub& hub, double deadline,
           std::atomic<bool>& stop, int worker, int seed, SolveOutcome& out)
        : p(p), g(g), hub(hub), deadline(deadline), stop(stop), out(out),
          rng(uint64_t(seed) + 0x9e3779b97f4a7c15ULL * worker),
          quota(u1::ExactQuota::build(p,g)),
          cgua(p.folder == "LinearFoldE" ? 0.4696145329 - hub.ef.stack[1][2][3][0] : 0.),
          options(p.n) {
        build_pair_leverage(p,g,need,donor);
        for (int i : g.unpaired_0) if (!p.locked[i]) {
            options[i] = {0,1,2,3};
            unpaired.push_back(i);
        }
        for (auto [i,j] : g.pairs_0) {
            for (int a = 0; a < 6; ++a)
                if ((!p.locked[i] || pairs[a][0] == p.begin_seq[i]) &&
                    (!p.locked[j] || pairs[a][1] == p.begin_seq[j]))
                    options[i].push_back(a);
            if (options[i].size() > 1) paired.push_back(i);
        }
    }
    bool done() const { return stop.load() || now_sec() >= deadline; }
    double uniform() { return std::generate_canonical<double,53>(rng); }
    int pick(const Table& v) { return v[rng() % v.size()]; }
    int unit(int i) const { return g.pt0[i] < 0 ? i : std::min(i,g.pt0[i]); }
    int kind(const Seq& s, int i) const { return pair_kind(s[i],s[g.pt0[i]]); }
    void set(Seq& s, int i, int a) const {
        int j = g.pt0[i];
        if (j < 0) s[i] = code_base(a);
        else { s[i] = pairs[a][0]; s[j] = pairs[a][1]; }
    }
    bool legal(const Seq& s) const {
        // All edits after seed repair come from lock-filtered canonical options.
        if (!quota.consec_ok(p,s)) return false;
        if (!quota.qb.has_pair_bounds) return true;
        int count[3];
        count_pairs(s,g.pt0,count[0],count[1],count[2]);
        return quota.pair_viol_cnt(count) == 0;
    }

    // EngineHub exposes EternaFold log scores (higher is better). Use the
    // workspace overload and negate *after* the LinearFoldE stack correction.
    double energy(const Seq& s, const Table& pt) {
        double score = hub.ef.target_score_ws(s,pt,x,tid);
        if (cgua != 0.) for (int i = 0; i+1 < p.n; ++i) {
            int j = pt[i];
            if (j > i+2 && pt[i+1] == j-1 && s[i]=='C' && s[j]=='G' &&
                s[i+1]=='U' && s[j-1]=='A') score += cgua;
        }
        return -score;
    }
    void remember(const Table& pt) {
        if (pt == g.pt0) return;
        auto it = std::find(bank.begin(),bank.end(),pt);
        if (it != bank.end()) bank.erase(it);
        bank.push_front(pt);
        if (bank.size() > 64) bank.pop_back();
    }
    using Rank = std::tuple<double,double,double>;
    Rank rank(const Seq& s, const Table& current, double cut = 1e100) {
        double target = energy(s,g.pt0);
        auto margin = [&](const Table& pt) {
            for (int i=0; i<p.n; ++i)
                if (pt[i]>i && !is_canonical(s[i],s[pt[i]])) return -1e9;
            return target - energy(s,pt);
        };
        double cur = margin(current), worst = cur;
        for (const auto& pt : bank) {
            if (worst > cut) break;
            if (pt != current) worst = std::max(worst,margin(pt));
        }
        return {worst,cur,target};
    }

    Point fold(const Seq& s, const char* stage) {
        auto ev = hub.evaluate(p,s,false,&ws);
        ++out.evals;
        bool hit = false;
        if (ev.bp == 0) {
            ev = hub.evaluate(p,s,true);
            hit = ev.solved && ev.bp == 0;
            if (hit && p.folder == "EternaFold") {
#ifdef __EMSCRIPTEN__
                // evaluate(true) uses the float workspace in the browser.
                Table exact;
                hub.ef.viterbi_fold_exact(s,exact,exact_ws);
                if (exact != g.pt0) {
                    hit = false;
                    ev.preds[0] = brackets_from_pt(exact);
                    ev.bp = bp_distance(g.pt0,exact);
                    ev.reasons = {"float64 Viterbi mismatch"};
                }
#else
                // EngineHub falls back to float on a failed subprocess. Fail
                // closed if we cannot obtain a stock CONTRAfold prediction.
                Seq pred;
                if (!hub.ef.contrafold_viterbi(s,pred) || pred != p.states[0].target) {
                    hit = false;
                    ev.reasons = {"CONTRAfold certification failed"};
                    if (!pred.empty()) {
                        ev.preds[0] = pred;
                        ev.bp = bp_distance(g.pt0,pair_table(pred));
                    }
                }
#endif
            }
        }
        Point a{s,pair_table(ev.preds[0]),ev.bp};
        remember(a.pt);
        if (!hit) a.gap = std::max(0.,energy(s,g.pt0)-energy(s,a.pt));
        if (best_by_gap.s.empty() || std::tie(a.gap,a.bp) < std::tie(best_by_gap.gap,best_by_gap.bp))
            best_by_gap = a;
        if (hit || best_by_bp.s.empty() || a.key() < best_by_bp.key()) {
            best_by_bp = a;
            out.seq = s; out.bp = a.bp; out.gap = a.gap; out.solved = hit;
            out.stage = stage; out.reasons = ev.reasons;
            emit_wasm_progress(out.evals,out.bp,out.gap,start,stage,s,hit);
            if (hit) stop.store(true);
        }
        return a;
    }

    std::vector<Point> initialize(std::vector<Seq> seeds, bool only, const char* stage) {
        std::vector<Point> pool;
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        if (!only) seeds.push_back(make_quota_opening(p,g,rng,0,hub.ef.stack_table));
        for (auto s : seeds) {
            if (done()) break;
            if ((int)s.size()!=p.n) continue;
            for (int i=0; i<p.n; ++i) {
                s[i] = std::toupper(static_cast<unsigned char>(s[i]));
                if (s[i]=='T') s[i]='U';
                if (p.locked[i]) s[i]=p.begin_seq[i];
            }
            if (s.find_first_not_of("ACGU") != Seq::npos) continue;
            for (auto [i,j] : g.pairs_0)
                if (!is_canonical(s[i],s[j]) && !options[i].empty()) set(s,i,options[i].front());
            if (quota.total_viol(p,g,s)) {
                auto motifs = build_loop_motifs(p,g);
                std::vector<Table> mapping(p.n);
                u1::SingleVContext ctx(p,g,quota,motifs,mapping,need,donor,hub,false,
                                       stop,&out.evals,u1::ENG_EF,true);
                s = u1::repair_seed_to_feasible(s,ctx,0,rng,false);
            }
            if (done() || quota.total_viol(p,g,s) || !seen.insert(s).second) continue;
            pool.push_back(fold(s,stage));
        }
        std::stable_sort(pool.begin(),pool.end(),[](const Point& a,const Point& b){return a.key()<b.key();});
        if (pool.size()>5) pool.resize(5);
        return pool;
    }

    struct Focus {
        Table units, bases, stems, extra, missing;
    };
    Focus focus(const Point& a, int radius) const {
        Focus f;
        Table dist(p.n,radius+1);
        for (int i=0; i<p.n; ++i) if (a.pt[i]!=g.pt0[i]) {
            if (g.pt0[i]>i) f.missing.push_back(i);
            if (a.pt[i]>=0 && !p.locked[i]) f.extra.push_back(i);
            for (int j=std::max(0,i-radius); j<=std::min(p.n-1,i+radius); ++j) {
                int u = unit(j);
                dist[u] = std::min(dist[u],std::abs(i-j));
            }
        }
        auto priority = [&](int i) {
            return std::make_tuple(dist[i],g.pt0[i]-i!=4,a.pt[i]<0,-need[i]);
        };
        for (int i=0; i<p.n; ++i)
            if (dist[i]<=radius && options[i].size()>1) f.units.push_back(i);
        std::stable_sort(f.units.begin(),f.units.end(),[&](int i,int j){return priority(i)<priority(j);});
        for (int i : f.units) (g.pt0[i]<0 ? f.bases : f.stems).push_back(i);
        return f;
    }

    struct Move {
        Seq s;
        Rank score;
        bool coupled, swap;
    };
    using Batch = std::vector<Move>;
    Batch surgical(const Point& a, bool shake, std::unordered_set<Seq>& unique) {
        auto f = focus(a,2);
        Batch moves;
        const auto& s = a.s;
        auto add = [&](const Seq& t, bool coupled=false, bool swap=false) {
            if (t==s || seen.count(t) || !legal(t) || !unique.insert(t).second) return;
            moves.push_back({t,rank(t,a.pt),coupled,swap});
        };
        // An extra pair may have two paired endpoints. Editing the unit
        // containing either endpoint preserves its required partner.
        for (int u : f.extra) {
            int i=unit(u);
            for (int b : options[i]) {
                Seq t=s; set(t,i,b);
                if (!is_canonical(t[u],t[a.pt[u]])) add(t);
            }
        }
        for (int i : f.units) {
            if (done() || moves.size()>=300) break;
            for (int b : options[i]) { Seq t=s; set(t,i,b); add(t); }
        }
        for (int i : f.missing) {
            if (done() || moves.size()>=380) break;
            int j=g.pt0[i];
            // Inner/outer 16-way mismatch tables. A single exposed flank
            // (including a 1x0 bulge) was covered by the unit sweep.
            for (int d : {-1,1}) {
                int u=i+d,v=j-d;
                if (u<0 || v>=p.n || u>=v || g.pt0[u]>=0 || g.pt0[v]>=0) continue;
                for (int b : options[u]) for (int c : options[v]) {
                    Seq t=s; set(t,u,b); set(t,v,c); add(t,true);
                }
            }
            if (a.bp<=4) for (auto [u,v] : g.stems[g.pair_to_stem[i]].pairs) {
                if (p.locked[u] || p.locked[v]) continue;
                Seq t=s; std::swap(t[u],t[v]); add(t);
            }
        }

        // Protect triloop closures and prefer deep, well-supported donor pairs.
        std::array<Table,3> donors;
        Table gc(g.stems.size());
        for (auto [i,j] : g.pairs_0) if (kind(s,i)==0) ++gc[g.pair_to_stem[i]];
        for (int i : paired) if (a.pt[i]==g.pt0[i] && !(g.pt0[i]==i+4 && kind(s,i)==0))
            donors[kind(s,i)].push_back(i);
        auto safety = [&](int i) {
            return std::make_tuple(gc[g.pair_to_stem[i]]>=2, donor[i], -need[i]);
        };
        for (auto& ds : donors) std::stable_sort(ds.begin(),ds.end(),
            [&](int i,int j){return safety(i)>safety(j);});
        size_t limit = moves.size() + (a.bp<=3 ? 420 : 130);
        for (int i : f.stems) {
            if (done() || moves.size()>=limit) break;
            int old=kind(s,i),j=g.pt0[i];
            bool tri=j==i+4;
            auto upgrade = [&](Seq t, bool swap) {
                add(t,swap,swap);
                if (tri && kind(t,i)==0) {
                    if (!p.locked[i+1]) t[i+1]='G';
                    if (!p.locked[j-1]) t[j-1]='A';
                    add(t,true,swap);
                }
            };
            for (int b : options[i]) {
                int k=b/2;
                if (k==old) continue;
                Seq t=s; set(t,i,b);
                upgrade(t,false);
                if (!quota.qb.has_pair_bounds && k!=0) continue;
                int left = (tri || a.bp<=2) && a.pt[i]!=j ? p.n : 24;
                for (int d : donors[k]) {
                    if (done() || moves.size()>=limit || left--<=0) break;
                    for (int c : options[d]) if (c/2==old) {
                        Seq q=t; set(q,d,c); upgrade(q,true);
                    }
                }
                // Rotate GU -> GC -> AU -> GU when direct donors are blocked.
                if (old!=2 || k!=0 || a.pt[i]==j) continue;
                for (size_t h=0; h<std::min<size_t>(8,donors[0].size()); ++h)
                    for (size_t l=0; l<std::min<size_t>(4,donors[1].size()); ++l) {
                        int u=donors[0][h],v=donors[1][l];
                        for (int c : options[u]) if (c/2==1)
                            for (int e : options[v]) if (e/2==2) {
                                Seq q=t; set(q,u,c); set(q,v,e); add(q,true,true);
                            }
                    }
            }
        }
        // Cross two independent units before checking quotas. This includes
        // otherwise-illegal pair changes, pair + loop, and adjacent helix flips.
        limit = moves.size() + (a.bp<=4 ? 400 : 160);
        int n = std::min<int>(f.units.size(),24);
        for (int d=1; d<n && moves.size()<limit && !done(); ++d)
            for (int h=0; h+d<n && moves.size()<limit && !done(); ++h) {
                int i=f.units[h],j=f.units[h+d];
                for (int b : options[i]) for (int c : options[j]) {
                    Seq t=s; set(t,i,b);
                    if (t==s) continue;
                    Seq q=t; set(q,j,c);
                    if (q!=t) add(q,true);
                }
            }
        if (shake) for (int h=0; h<24 && !paired.empty(); ++h) {
            int i=pick(paired),j=g.pt0[i];
            if (p.locked[i] || p.locked[j]) continue;
            Seq t=s; std::swap(t[i],t[j]); add(t);
        }
        std::stable_sort(moves.begin(),moves.end(),[](const Move& l,const Move& r){return l.score<r.score;});
        return moves;
    }

    // When a local beam exhausts its alternatives, follow a longer sideways
    // trajectory. Vary one endpoint neighborhood and the remote units each
    // round so that a recurrent fold cannot exhaust the same move list.
    void sideways() {
        Point a=best_by_bp;
        // A low-gap fold can have many displaced pairs. Keep it as a
        // second foothold even if the public bp incumbent is much closer.
        auto loss=[](const Point& x) { return x.gap+.01*x.bp; };
        Point anchor=a;
        int stale=0;
        while (!done()) {
            Table hot;
            for (int i=0; i<p.n; ++i) if (a.pt[i]!=g.pt0[i]) hot.push_back(i);
            if (hot.empty()) return;
            std::shuffle(hot.begin(),hot.end(),rng);
            int u=hot.front();
            for (int d : {-1,1,-2,2}) if (u+d>=0 && u+d<p.n) hot.push_back(u+d);
            for (int j=0; j<4; ++j) hot.push_back(rng()%p.n);
            for (int& i : hot) i=unit(i);
            Batch batch;
            std::unordered_set<Seq> unique;
            auto add=[&](const Seq& t,bool coupled) {
                if (t==a.s || !legal(t) || seen.count(t) || !unique.insert(t).second) return;
                batch.push_back({t,rank(t,a.pt),coupled,false});
            };
            for (int i : hot) {
                if (done() || batch.size()>125) break;
                for (int b : options[i]) {
                    Seq t=a.s; set(t,i,b);
                    add(t,false);
                    int j=pick(hot);
                    if (j!=i && !options[j].empty()) {
                        Seq q=t; set(q,j,pick(options[j])); add(q,true);
                    }
                    if (paired.empty() || g.pt0[i]<0 || !quota.qb.has_pair_bounds || kind(a.s,i)==b/2) continue;
                    for (int h=0; h<6; ++h) {
                        int d=pick(paired);
                        if (kind(a.s,d)!=b/2) continue;
                        for (int c : options[d]) if (c/2==kind(a.s,i)) {
                            Seq q=t; set(q,d,c); add(q,true);
                        }
                        break;
                    }
                }
            }
            // Randomize ties between candidates that destroy all rivals.
            std::shuffle(batch.begin(),batch.end(),rng);
            std::stable_sort(batch.begin(),batch.end(),[](const Move& x,const Move& y){
                return std::get<0>(x.score)<std::get<0>(y.score);
            });
            auto before=best_by_bp.key();
            Point next;
            for (int i=0; i<std::min<int>(48,batch.size()) && !done(); ++i) {
                const auto& m=batch[i];
                // A new rival can rule out an improvement over the batch
                // leader without another cubic fold. LFE's beam is heuristic,
                // so this bound is only used on EternaFold.
                if (!next.s.empty() && p.folder=="EternaFold" &&
                    std::get<0>(rank(m.s,a.pt,loss(next)))>loss(next)+1e-5) continue;
                seen.insert(m.s);
                auto b=fold(m.s,m.coupled?"ef_fast_2opt":"ef_fast_cegar");
                if (next.s.empty() || loss(b)<loss(next)) next=std::move(b);
                if (best_by_bp.key()<before) break;
            }
            if (!next.s.empty() && loss(next)<loss(anchor)) { anchor=next; stale=0; }
            if (best_by_bp.key()<before) { a=best_by_bp; stale=0; }
            else if (++stale%24==0) a=(stale%48==0 ? best_by_bp : anchor);
            else if (!next.s.empty() && (loss(next)<=loss(a) ||
                     uniform()<std::exp((loss(a)-loss(next))/.4))) a=std::move(next);
            if (seen.size()>12000 || batch.empty()) seen.clear();
            if (batch.empty() && stale>64) break;
        }
    }

    void fast(const std::vector<Seq>& seeds, bool only) {
        auto beam=initialize(seeds,only,"ef_fast_cegar");
        int width = p.folder=="LinearFoldE" ? (p.n<=600 ? 48 : 32)
                                            : (p.n<=450 ? 80 : p.n<=1100 ? 36 : 16);
        int stagnant=0;
        for (int round=1; !beam.empty() && !done(); ++round) {
            Batch batch;
            std::unordered_set<Seq> unique;
            int take=std::max(12,width/(int)beam.size());
            for (const Point& a : beam) {
                if (done()) return;
                auto moves=surgical(a,round>=3,unique);
                int reserve=take/2;
                for (int i=0; i<(int)moves.size(); ++i) {
                    if (i>=take && (!moves[i].swap || reserve--<=0)) continue;
                    batch.push_back(std::move(moves[i]));
                }
            }
            std::stable_sort(batch.begin(),batch.end(),[](const Move& l,const Move& r){return l.score<r.score;});
            std::vector<Point> next;
            auto before = best_by_bp.key();
            for (auto& m : batch) {
                if (done()) return;
                seen.insert(m.s);
                auto a=fold(m.s,m.coupled ? "ef_fast_2opt" : "ef_fast_cegar");
                if (a.bp<=best_by_bp.bp+4) next.push_back(std::move(a));
                // An improvement invalidates the focus. Rebuild immediately.
                if (best_by_bp.key()<before) break;
            }
            if (done()) return;
            if (best_by_bp.key()<before) stagnant=0;
            else if (++stagnant>=12) break;
            if (seen.size()>16000) { seen.clear(); seen.insert(best_by_bp.s); }
            if (next.empty()) {
                Seq t=best_by_bp.s;
                for (int k=0; k<3; ++k) mutate(t,best_by_bp);
                if (t!=best_by_bp.s && legal(t) && seen.insert(t).second)
                    next.push_back(fold(t,"ef_fast_2opt"));
                else if (batch.empty()) break;
            }
            std::stable_sort(next.begin(),next.end(),[](const Point& a,const Point& b){return a.key()<b.key();});
            beam.clear();
            if (round>=15) round=0;
            if (round<5 || next.empty() || best_by_bp.key()<before) beam.push_back(best_by_bp);
            if (!round) continue;
            for (auto& a : next) {
                bool diverse=true;
                for (const auto& b : beam) {
                    int d=0;
                    for (int i=0; i<p.n && d<2; ++i) d+=a.s[i]!=b.s[i];
                    if (d<2) { diverse=false; break; }
                }
                if (diverse) beam.push_back(std::move(a));
                if (beam.size()==5) break;
            }
        }
        if (!done() && !best_by_bp.s.empty() && (!paired.empty() || !unpaired.empty())) sideways();
    }

    void mutate(Seq& t, const Point& a) {
        static constexpr int radii[]={2,3,5};
        auto f=focus(a,radii[rng()%3]);
        auto smash = [&]() {
            int u=pick(f.extra),i=unit(u);
            Table alt;
            for (int b : options[i]) {
                char c=g.pt0[i]<0 ? code_base(b) : pairs[b][i!=u];
                if (c!=t[u] && !is_canonical(c,t[a.pt[u]])) alt.push_back(b);
            }
            if (!alt.empty()) set(t,i,pick(alt));
            else if (!options[i].empty()) set(t,i,pick(options[i]));
        };
        auto change_pair = [&](int i) {
            double op=uniform();
            if (op<.45 && !p.locked[i] && !p.locked[g.pt0[i]]) {
                std::swap(t[i],t[g.pt0[i]]);
                return;
            }
            Table alt;
            for (int b : options[i]) if ((b>=4)==(op>=.85)) alt.push_back(b);
            set(t,i,pick(alt.empty()?options[i]:alt));
        };
        double mode=uniform();
        if (mode<.30 && !f.bases.empty()) {
            if (!f.extra.empty() && uniform()<.5) return smash();
            int count=uniform()<.65 ? 1 : 2;
            while (count--) set(t,pick(f.bases),rng()%4);
        } else if (mode<.65 && !f.stems.empty()) {
            change_pair(pick(f.stems));
            if (uniform()<.30) change_pair(pick(f.stems));
        } else if (mode<.82 && !f.stems.empty()) {
            int i=pick(f.stems),old=kind(t,i);
            if (!old) return change_pair(i);
            Table ds;
            for (int d : paired) if (kind(t,d)==0 && quota.pair_can_be_kind(p,g,d,old)) ds.push_back(d);
            if (ds.empty() || !quota.pair_can_be_kind(p,g,i,0)) return change_pair(i);
            int d=pick(ds);
            char l,r;
            if (quota.assign_pair_chars(p,i,g.pt0[i],0,options[i].size()==6 ? rng()%2 : 0,l,r)) {
                t[i]=l; t[g.pt0[i]]=r;
            }
            if (quota.assign_pair_chars(p,d,g.pt0[d],old,options[d].size()==6 ? rng()%2 : 0,l,r)) {
                t[d]=l; t[g.pt0[d]]=r;
            }
        } else if (mode<.92 && !f.extra.empty()) smash();
        else if (!paired.empty() && (unpaired.empty() || uniform()<.6)) change_pair(pick(paired));
        else if (!unpaired.empty()) set(t,pick(unpaired),rng()%4);
    }

    void anneal(const std::vector<Seq>& seeds, bool only) {
        auto pool=initialize(seeds,only,"ef_sa_sweep");
        if (pool.empty() || done()) return;
        // Keep each sweep anchored even if an intermediate trial improves bp.
        for (const Point& a : pool) {
            auto hot=focus(a,5);
            for (int i : hot.units) for (int b : options[i]) {
                if (done()) return;
                Seq t=a.s; set(t,i,b);
                if (legal(t) && seen.insert(t).second) fold(t,"ef_sa_sweep");
            }
        }
        if (paired.empty() && unpaired.empty()) return;
        Point cur=best_by_bp;
        int step=0, cycle=0, skips=0;
        while (!done()) {
            if (step==4096) {
                step=0;
                cur=(++cycle%2) ? best_by_bp : best_by_gap;
                Seq t=cur.s;
                for (int k=2+rng()%3; k>0; --k) {
                    Seq q=t; mutate(q,cur);
                    if (legal(q)) t=std::move(q);
                }
                if (t!=cur.s && !done()) { cur=fold(t,"ef_sa_cool"); ++step; }
                continue;
            }
            Seq t=cur.s;
            mutate(t,cur);
            if (uniform()<.10) mutate(t,cur);
            if (++skips>4096) break;
            if (t==cur.s || !legal(t)) continue;
            double temp=.65*std::pow(.04/.65,step/4095.);
            // Retain an unconditional exploration channel even on a cold cycle.
            double cut=cur.gap+std::max(.6,4.*temp);
            if (cur.bp<=4 && uniform()<.88 && std::get<0>(rank(t,cur.pt,cut))>cut) continue;
            skips=0;
            auto trial=fold(t,"ef_sa_cool");
            ++step;
            double delta=trial.cost()-cur.cost();
            if (delta<=0 || uniform()<std::exp(-delta/temp)) cur=std::move(trial);
        }
    }
};

inline bool supported(const Puzzle& p, const EngineHub& hub) {
    return p.valid && p.n>0 && p.states.size()==1 && !p.states[0].has_pk &&
           hub.ef.loaded && hub.supports(p) &&
           (p.folder=="EternaFold" || p.folder=="LinearFoldE");
}

inline void solve_ef_fast_polish(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                 double deadline, std::atomic<bool>& stop_flag,
                                 int worker_id, int seed, SolveOutcome& out,
                                 const std::vector<std::string>& init_seqs = {},
                                 bool polish_only = false) {
    if (!supported(pz,hub) || stop_flag.load() || now_sec()>=deadline) return;
    Search(pz,g,hub,deadline,stop_flag,worker_id,seed,out).fast(init_seqs,polish_only);
}

inline void solve_ef_sa_bp1(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                            double deadline, std::atomic<bool>& stop_flag,
                            int worker_id, int seed, SolveOutcome& out,
                            const std::vector<std::string>& init_seqs = {},
                            bool polish_only = false) {
    if (pz.folder!="EternaFold" || !supported(pz,hub) || stop_flag.load() || now_sec()>=deadline) return;
    Search(pz,g,hub,deadline,stop_flag,worker_id,seed,out).anneal(init_seqs,polish_only);
}
} // namespace rnanvil::ef_polish
