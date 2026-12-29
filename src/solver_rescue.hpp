#pragma once
#include "solver_mfe.hpp"
#include "polisher_u1.hpp"
#include <unordered_set>

namespace rnanvil::rescue {
enum Method { Fast, Anneal, P97, P100b, Subtree, Switch, Boltz, V2 };
inline constexpr const char* stages[] = {"ef_fast_polish", "ef_sa_bp1", "p97_quota",
    "p100b_quota", "solver_f_quota", "switch_polish", "boltz_bpp", "v2_boltz"};
inline constexpr const char* pairs[] = {"GC","CG","AU","UA","GU","UG"};

struct Point {
    std::string seq;
    EvalResult ev;
    double cost = 0;
    std::vector<double> defect;
    std::vector<int> competitor;
};

struct Search {
    Method method;
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    double start, deadline;
    std::atomic<bool>& stop;
    std::mt19937_64 rng;
    SolveOutcome& out;
    u1::ExactQuota quota;
    struct Rival {
        std::string structure;
        std::vector<int> pt;
    };
    std::vector<Rival> rivals;
    std::unordered_set<std::string> seen;
    EternaFoldParams::ViterbiWS ws;
    double min_energy = 1e9;
    bool done() const { return stop.load() || now_sec() >= deadline; }
    double random() { return std::generate_canonical<double, 53>(rng); }
    bool legal(const std::string& s) const {
        if (s.size() != p.n) return false;
        for (int i=0; i<p.n; ++i)
            if (base_code(s[i]) < 0 || (p.locked[i] && s[i]!=p.begin_seq[i])) return false;
        if (p.is_state_required(0)) {
            if (quota.total_viol(p,g,s)) return false;
        } else if (!check_consec_ok(s,p.con.max_consec)) return false;
        if (p.con.min_pairs>0 && g.pairs_0.size()<p.con.min_pairs) return false;
        for (int k=1; k<p.states.size(); ++k) if (p.is_state_required(k))
            for (int i=0; i<p.n; ++i) {
                int j=p.states[k].target_pt[i];
                if (j>i && !is_canonical(s[i],s[j])) return false;
            }
        return true;
    }

    void remember(const std::string& st) {
        if (st.size()!=p.n || std::any_of(rivals.begin(),rivals.end(),
            [&](const Rival& r){return r.structure==st;})) return;
        rivals.push_back({st,pair_table(st)});
        if (rivals.size() > (method==Switch ? 64 : 8)) rivals.erase(rivals.begin());
    }

    // Only an exact fold can update the public incumbent. In particular a
    // favorable cached rival score or ensemble probability never certifies it.
    Point evaluate(const std::string& s) {
        Point x{s,hub.evaluate(p,s,false,&ws)};
        ++out.evals;
        auto& e=x.ev;
        if (e.solved && p.folder=="EternaFold") e=hub.evaluate(p,s,true);
        for (auto& st:e.preds) if (st.size()!=p.n) {
            x.cost=1e9;
            x.seq.clear();
            return x;
        }
        if (e.solved || out.seq.empty() || std::tie(e.bp,e.gap)<std::tie(out.bp,out.gap)) {
            out.seq=s; out.bp=e.bp; out.gap=e.gap; out.solved=e.solved;
            out.stage=stages[method]; out.reasons=e.reasons;
            emit_wasm_progress(out.evals,out.bp,out.gap,start,stages[method],s,true);
            if (e.solved) stop.store(true);
        }
        for (auto& st:e.preds) remember(st);
        x.cost=e.gap + (method==Anneal ? .08 : method==P97 ? .025 : .01)*e.bp;
        if (!done() && (method==Boltz || method==V2)) ensemble(x);
        return x;
    }

    void ensemble(Point& x) {
        Ensemble b;
        auto& e=x.ev;
        double target=e.e_targets[0], scale=e.e_preds[0];
        if (method==Boltz) {
            target=hub.v1.ensemble_energy(x.seq,p.states[0].target);
            scale=std::min({-.5,target,hub.v1.ensemble_energy(x.seq,e.preds[0])});
        }
        if (!(method==Boltz ? hub.v1.partition(x.seq,scale,b)
                            : hub.v2.partition(x.seq,e.e_preds[0],b))) return;
        auto pred=pair_table(e.preds[0]);
        double ned=0, local=0;
        int wrong=0;
        x.competitor.assign(p.n,-1);
        for (int i=0; i<p.n; ++i) {
            double d=1-b.probability(i,g.pt0[i]);
            x.defect.push_back(d);
            ned+=d;
            if (pred[i]!=g.pt0[i]) { local+=d; ++wrong; }
            double best=0;
            for (int j=0; j<p.n; ++j) if (j!=g.pt0[i] && b.probability(i,j)>best) {
                best=b.probability(i,j);
                x.competitor[i]=j;
            }
        }
        double nll=std::max(0.,(target-b.energy)/Ensemble::kT);
        x.cost=ned/p.n + (method==V2 ? .008*(target-b.energy) :
            .12*nll/p.n + .1*local/std::max(1,wrong) + .004*(e.gap+e.bp));
    }

    double energy(const std::string& s,int k,const std::string& st) {
        double e=hub.state_energy(p,s,k,st);
        if (p.folder=="LinearFoldE") {
            // LinearFoldE uses a different weight for outer CG / inner UA.
            auto pt=pair_table(st);
            for (int i=0;i<p.n;++i) {
                int j=pt[i];
                if (j>i+2 && pt[i+1]==j-1 && s[i]=='C' && s[j]=='G' &&
                    s[i+1]=='U' && s[j-1]=='A')
                    e-=.4696145329-hub.ef.stack[1][2][3][0];
            }
        }
        return e;
    }

    double rank(const std::string& s,bool finish) {
        double sum=0;
        for (int k:p.con.shape_states) {
            const auto& target=p.states[k].target;
            double et=energy(s,k,target);
            min_energy=std::min(min_energy,et);
            double bound=(method==Fast || method==P100b) ? -1. : 0.;
            std::vector<double> diffs;
            for (auto& r:rivals) if (r.structure!=target) {
                const auto& pt=r.pt;
                int i=0;
                for (; i<p.n; ++i) if (pt[i]>i && !is_canonical(s[i],s[pt[i]])) break;
                if (i!=p.n) continue;
                double d=et-energy(s,k,r.structure);
                bound=std::max(bound,d);
                diffs.push_back(d);
            }
            if (method==P97 && finish) {
                double pressure=0;
                for (double d:diffs) pressure+=std::clamp(d,-1.,1.);
                bound=6*bound+.012*pressure+.001*(et-min_energy);
            } else if (method==P97) {
                double soft=0;
                for (double d:diffs) soft+=std::exp((d-bound)/.30);
                bound+=.08*std::log1p(soft)+.00003*et;
            } else if (method==P100b)
                bound=std::max(-.6,bound)+.008*(et-min_energy)+.07*random();
            sum+=bound;
        }
        return sum;
    }

    void mutate(std::string& s,int i,int choice) {
        int j=g.pt0[i];
        if (j<0) s[i]="ACGU"[choice%4];
        else {
            if (i>j) std::swap(i,j);
            s[i]=pairs[choice][0]; s[j]=pairs[choice][1];
        }
    }

    // Enumerate compatible component assignments, pruning each edge as
    // soon as its second endpoint is assigned.
    template<class Offer>
    void component(std::string& s,const std::vector<int>& nodes,int depth,int& left,Offer& offer) {
        if (!left || done()) return;
        if (depth==nodes.size()) { --left; offer(s); return; }
        int i=nodes[depth];
        char old=s[i];
        for (char c:std::string("GCAU")) {
            if (p.locked[i] && c!=old) continue;
            bool ok=true;
            for (int j:g.union_adj[i])
                if (std::find(nodes.begin(),nodes.begin()+depth,j)!=nodes.begin()+depth &&
                    !is_canonical(c,s[j])) ok=false;
            if (ok) { s[i]=c; component(s,nodes,depth+1,left,offer); }
        }
        s[i]=old;
    }

    // Replace correct child subtrees by immutable GAAA hairpins. Keep
    // coordinates in the full sequence so quota donors can lie outside.
    double capped(const std::string& s,const std::vector<int>& pred,int pos) {
        int lo=-1, hi=-1, levels=0;
        for (auto it=g.pairs_0.rbegin();it!=g.pairs_0.rend();++it) {
            auto [i,j]=*it;
            if (i>pos || j<pos || j-i>=160) continue;
            if (++levels>4) break;
            lo=i; hi=j;
        }
        if (lo<0 || !p.states[0].site_raw.empty()) return 0;
        std::string seq, target;
        for (int i=lo; i<=hi; ++i) {
            int j=g.pt0[i];
            if (i>lo && j-i>=13 && std::equal(pred.begin()+i,pred.begin()+j+1,g.pt0.begin()+i)) {
                seq+="GUCGAAAGAC"; target+="(((....)))"; i=j;
            } else { seq+=s[i]; target+=p.states[0].target[i]; }
        }
        if (seq.size()>65) return 0;
        std::string st;
        double energy;
        bool ok=p.folder=="Vienna" ? hub.v1.fold(seq,st,energy) : hub.v2.fold(seq,st,energy);
        return ok ? .1*bp_distance(pair_table(st),pair_table(target)) : 0;
    }

    std::vector<std::string> proposals(const Point& x,int stale) {
        std::vector<int> hot;
        auto pred=pair_table(x.ev.preds[0]);
        for (int k:p.con.shape_states) {
            auto pt=pair_table(x.ev.preds[k]);
            for (int i=0; i<p.n; ++i) if (pt[i]!=p.states[k].target_pt[i]) hot.push_back(i);
        }
        std::shuffle(hot.begin(),hot.end(),rng);
        if (!x.defect.empty()) hot.insert(hot.begin(),
            std::discrete_distribution<int>(x.defect.begin(),x.defect.end())(rng));
        if (hot.empty()) hot.push_back(rng()%p.n);
        int focus=hot.front();
        int radius=2;
        for (int d=1; d<=radius; ++d)
            for (int i:{focus-d,focus+d}) if (i>=0 && i<p.n) hot.push_back(i);
        for (int n=0;n<4;++n) hot.push_back(rng()%p.n);
        std::vector<std::pair<double,std::string>> ranked;
        std::unordered_set<std::string> proposed;
        auto offer=[&](const std::string& s) {
            if (done() || s==x.seq || !legal(s) || seen.count(s) || !proposed.insert(s).second) return;
            double score=rank(s,x.ev.bp<=2);
            if (method==Subtree && stale%5==0) score+=capped(s,pred,focus);
            ranked.emplace_back(score,s);
        };
        // Join two defect components when neither edit works alone.
        if (method==Switch && stale%3==2 && hot.size()>1) {
            int first=g.node_to_comp[focus], second=g.node_to_comp[hot[1]];
            if (first>=0 && second>=0 && first!=second) {
                auto nodes=g.comps[first].nodes;
                const auto& more=g.comps[second].nodes;
                nodes.insert(nodes.end(),more.begin(),more.end());
                int left=64;
                auto s=x.seq;
                if (nodes.size()<=24) component(s,nodes,0,left,offer);
            }
        }
        for (int i:hot) {
            if (done() || ranked.size()>=120) break;
            std::string s=x.seq;
            if (method==Switch && g.node_to_comp[i]>=0) {
                int left=48;
                auto& nodes=g.comps[g.node_to_comp[i]].nodes;
                if (nodes.size()<=64) component(s,nodes,0,left,offer);
                else for (char c:std::string("ACGU")) { s[i]=c; offer(s); }
                continue;
            }
            for (int c=0;c<(g.pt0[i]<0 ? 4 : 6);++c) {
                s=x.seq;
                mutate(s,i,c);
                offer(s);
                if (g.pt0[i]>=0 && quota.constrained && !g.pairs_0.empty()) {
                    int old=pair_kind(x.seq[i],x.seq[g.pt0[i]]);
                    for (int d=0;d<5;++d) {
                        auto [a,b]=g.pairs_0[rng()%g.pairs_0.size()];
                        if (pair_kind(s[a],s[b])!=c/2 || old<0 || old>2) continue;
                        auto swap=s;
                        mutate(swap,a,2*old+rng()%2);
                        offer(swap);
                    }
                }
                if (method==P100b && g.pt0[i]>=0) {
                    int a=std::min(i,g.pt0[i]), b=g.pt0[a];
                    for (int t=1;t<=3 && a+t<b-t && g.pt0[a+t]==b-t;++t) {
                        mutate(s,a+t,c^(t%2)); offer(s);
                    }
                    if (a+1<b-1 && g.pt0[a+1]<0 && g.pt0[b-1]<0) {
                        s[a+1]='G'; s[b-1]='A'; offer(s);
                    }
                }
                int j=hot[rng()%hot.size()];
                if (!x.competitor.empty() && x.competitor[i]>=0 && random()<.3) j=x.competitor[i];
                mutate(s,j,rng()%6);
                offer(s);
                // Tunnel through intermediate edits privately. Only completed
                // legal moves enter the folding and acceptance queues.
                if (method==Subtree && stale>=45)
                    for (int t=0;t<18;++t) { mutate(s,hot[rng()%hot.size()],rng()%6); offer(s); }
            }
        }
        std::stable_sort(ranked.begin(),ranked.end(),[](auto& a,auto& b){return a.first<b.first;});
        std::vector<std::string> result;
        for (auto& r:ranked) result.push_back(std::move(r.second));
        return result;
    }

    // Annealing samples a single proposal per step, including revisits.
    // Track the two restart criteria independently, as in ef_sa_bp1.
    void anneal(Point cur) {
        Point by_gap=cur, by_bp=cur;
        // Cool by evaluated moves so CPU contention and WASM startup
        // do not change the random walk at a fixed seed.
        int cycle_start=out.evals;
        while (!done()) {
            double age=(out.evals-cycle_start)/4096.;
            if (age>=1) {
                cur=random()<.5 ? by_gap : by_bp;
                cycle_start=out.evals;
                age=0;
            }
            double temp=.65*std::pow(.04/.65,age);
            auto pt=pair_table(cur.ev.preds[0]);
            std::vector<int> unpaired, paired, extra, donors;
            const int radii[]={2,3,5};
            int r=radii[rng()%3];
            std::vector<bool> hot(p.n);
            for (int i=0;i<p.n;++i) if (pt[i]!=g.pt0[i]) {
                if (pt[i]>=0) extra.push_back(i);
                for (int j=std::max(0,i-r);j<=std::min(p.n-1,i+r);++j) hot[j]=true;
            }
            std::string s=cur.seq;
            for (int i=0;i<p.n;++i) if (!p.locked[i]) {
                int j=g.pt0[i];
                if (j<0 && hot[i]) unpaired.push_back(i);
                if (j>i && !p.locked[j]) {
                    if (hot[i]) paired.push_back(i);
                    if (pair_kind(s[i],s[j])==0) donors.push_back(i);
                }
            }
            auto pick=[&](const auto& positions){return positions[rng()%positions.size()];};
            auto flip=[&](int i){std::swap(s[i],s[g.pt0[i]]);};
            double mode=random();
            if (mode<.3 && !unpaired.empty()) {
                int i=pick(unpaired);
                if (!extra.empty() && random()<.5) {
                    int j=pick(extra);
                    if (g.pt0[j]<0) i=j;
                }
                mutate(s,i,rng()%4);
                if (random()<.35) mutate(s,pick(unpaired),rng()%4);
            } else if (mode<.65 && !paired.empty()) {
                for (int k=random()<.7 ? 1 : 2;k>0;--k) {
                    int i=pick(paired);
                    double op=random();
                    if (op<.45) flip(i);
                    else mutate(s,i,op<.85 ? rng()%4 : 4+rng()%2);
                }
            } else if (mode<.82 && !paired.empty() && !donors.empty()) {
                int i=pick(paired);
                if (pair_kind(s[i],s[g.pt0[i]])==0) flip(i);
                else { mutate(s,i,rng()%2); mutate(s,pick(donors),2+rng()%2); }
            } else if (mode<.92 && !extra.empty()) {
                int i=pick(extra);
                if (g.pt0[i]<0) mutate(s,i,rng()%4);
                else flip(i);
            } else mutate(s,rng()%p.n,rng()%6);
            if (s==cur.seq || !legal(s)) continue;
            Point x=evaluate(s);
            if (x.seq.empty() || done()) return;
            if (std::tie(x.ev.bp,x.ev.gap)<std::tie(by_bp.ev.bp,by_bp.ev.gap)) by_bp=x;
            if (std::tie(x.ev.gap,x.ev.bp)<std::tie(by_gap.ev.gap,by_gap.ev.bp)) by_gap=x;
            if (x.cost<=cur.cost || random()<std::exp((cur.cost-x.cost)/temp)) cur=std::move(x);
        }
    }

    void run(std::vector<std::string> seeds,bool polish_only) {
        emit_wasm_progress(out.evals,out.bp,out.gap,start,stages[method],out.seq,true);
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        if (!polish_only) seeds.push_back(method==Switch ? make_multistate_opening(p,g,rng)
                                                        : make_quota_opening(p,g,rng));
        auto motifs=build_loop_motifs(p,g);
        std::vector<std::vector<int>> mapping(p.n);
        for (int m=0;m<motifs.size();++m) {
            mapping[motifs[m].i].push_back(m);
            mapping[motifs[m].j].push_back(m);
            for (int i:motifs[m].loop_pos) mapping[i].push_back(m);
        }
        std::vector<double> need,donor;
        build_pair_leverage(p,g,need,donor);
        auto mode=p.folder=="Vienna" ? u1::ENG_V1 : p.folder=="Vienna2" ? u1::ENG_V2 : u1::ENG_EF;
        u1::SingleVContext ctx(p,g,quota,motifs,mapping,need,donor,hub,mode==u1::ENG_V1,
                               stop,&out.evals,mode,true);
        if (method==P97) for (auto& stem:g.stems) {
            auto target=p.states[0].target;
            for (auto [i,j]:stem.pairs) target[i]=target[j]='.';
            remember(target);
        }
        Point best;
        for (auto s:seeds) {
            if (done()) return;
            if (s.size()!=p.n || s.find_first_not_of("ACGU")!=std::string::npos) continue;
            if (!legal(s) && method!=Switch) {
                // V2 topology-perfect over-budget seeds need coordinated
                // downgrades before entering the legal ensemble search.
                if (method==V2 && hub.evaluate(p,s,false).bp==0) {
                    u1::PolisherState fixed;
                    repair_bp0_quota_u1(s,ctx,fixed,deadline);
                    if (legal(fixed.seq)) s=fixed.seq;
                }
                if (!legal(s)) s=repair_seed_to_feasible(s,ctx,0,rng,false);
            }
            if (!legal(s) || !seen.insert(s).second) continue;
            Point x=evaluate(s);
            if (x.seq.empty()) return;
            if (best.seq.empty() || x.cost<best.cost) best=std::move(x);
        }
        if (best.seq.empty()) return;
        // Test the complete legal single-unit neighborhood before
        // crossing a barrier, so an isolated quota-safe fix is never lost.
        if (method==Anneal || method==Subtree) {
            auto anchor=best.seq;
            for (int i=0;i<p.n && !done();++i) {
                if (g.pt0[i]>=0 && g.pt0[i]<i) continue;
                for (int c=0;c<(g.pt0[i]<0 ? 4 : 6) && !done();++c) {
                    auto s=anchor;
                    mutate(s,i,c);
                    if (!legal(s) || !seen.insert(s).second) continue;
                    Point x=evaluate(s);
                    if (x.seq.empty() || done()) return;
                    if (x.cost<best.cost) best=std::move(x);
                }
            }
        }
        if (method==Anneal) return anneal(best);
        Point cur=best;
        int stale=0;
        while (!done()) {
            auto batch=proposals(cur,stale);
            if (batch.empty()) {
                if (stale>100 || seen.size()<2) break;
                seen.clear();
                cur=best;
                ++stale;
                continue;
            }
            int width=method==Fast ? 48 : method==Switch ? 16 : 8;
            double t=(now_sec()-start)/(deadline-start);
            double temp=(method==Boltz || method==V2) ? .001+.02*(1-t) : .08+.72*(1-t);
            Point next;
            for (int i=0;i<batch.size() && !done();++i) {
                if (i>=width && (method!=P97 || i>=64)) break;
                seen.insert(batch[i]);
                auto x=evaluate(batch[i]);
                if (x.seq.empty()) return;
                if (next.seq.empty() || x.cost<next.cost) next=std::move(x);
            }
            if (done()) return;
            if (next.seq.empty()) {
                if (++stale%12==0) cur=best;
                continue;
            }
            if (next.cost<best.cost) { best=next; stale=0; }
            else ++stale;
            if ((method==V2 && std::tie(next.ev.bp,next.ev.gap)<std::tie(cur.ev.bp,cur.ev.gap)) ||
                next.cost<=cur.cost || random()<std::exp((cur.cost-next.cost)/temp)) cur=next;
            if (stale && stale%24==0) cur=best;
            if (seen.size()>12000) seen.clear();
        }
    }
};

inline void solve_rescue(const Puzzle& p,const TargetGraph& g,EngineHub& hub,double deadline,
                         std::atomic<bool>& stop,int worker,int seed,SolveOutcome& out,
                         const std::vector<std::string>& seeds,bool polish_only,Method method) {
    if (stop.load() || now_sec()>=deadline || p.n<=0 || !p.valid || !hub.supports(p)) return;
    Search search{method,p,g,hub,now_sec(),deadline,stop,
        std::mt19937_64(uint64_t(seed)+17ULL*worker),out,u1::ExactQuota::build(p,g)};
    search.run(seeds,polish_only);
}
} // namespace rnanvil::rescue
