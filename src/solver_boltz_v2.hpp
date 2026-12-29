#pragma once
#include "solver_boltz_v1.hpp"  // boltz_detail::Context, State

namespace rnanvil::boltz_v2 {
using namespace boltz_detail;
inline constexpr char down_stage[] = "boltz_v2_down";
inline constexpr char ned_stage[] = "boltz_v2_ned";
inline constexpr char escape_stage[] = "boltz_v2_esc";

inline double objective(const State& x) {
    return x.ned + .008*Ensemble::kT*x.nll;
}

struct Search : Context {
    using Context::Context;
    vector<State> starts;
    std::unordered_set<string> downgraded;

    bool use_pf = p.n<=420 && p.states[0].type=="single" &&
                  p.states[0].site_raw.empty() && hub.v2.has_partition();

    bool diagnose(State& x) {
        if (!x.defect.empty()) return true;
        Ensemble ens;
        if (done()) return false;
        if (use_pf && hub.v2.partition(x.seq,x.mfe,ens)) {
            x.summarize(g,ens,x.target);
            return true;
        }
        // Use the site-aware hub prediction as a point distribution.
        use_pf=false;
        x.comp.assign(p.n,-1);
        x.defect.assign(p.n,0);
        x.ned=0;
        for (int i=0;i<p.n;++i) if (x.pt[i]!=g.pt0[i]) {
            x.comp[i]=x.pt[i];
            x.defect[i]=1;
            x.ned+=1.;
        }
        x.ned/=p.n;
        x.p_comp=x.defect;
        return true;
    }

    void remember(const State& x) {
        if (x.violations || std::any_of(starts.begin(),starts.end(),
            [&](const State& y){return x.seq==y.seq;})) return;
        starts.push_back(x);
        std::stable_sort(starts.begin(),starts.end(),[](const State& a,const State& b) {
            return a.rank()<b.rank();
        });
        if (starts.size()>12) starts.pop_back();
    }

    // Estimate the cost of a conversion before folding. Reward confident
    // deep pairs with intact flanks, and GU next to GU in the same orientation.
    Ranked conversions(const State& x, const std::unordered_set<string>& visited) {
        Ranked ranked;
        const int remaining=distance_to_quota(x.seq);
        auto offer = [&](const string& s,double safety) {
            if (s==x.seq || visited.count(s)) return;
            int v = violations(s);
            if (v>=x.violations) return;
            double loss = hub.state_energy(p,s,0,p.states[0].target)-x.target;
            // Tightened counts can double-count a missing pair. Prefer
            // paying down the deficit directly over moving excess from
            // one kind to another. Keep indirect routes for half-locks.
            double detour=remaining && distance_to_quota(s)>=remaining ? 5. : 0.;
            ranked.emplace_back(detour + loss - .04*safety + .65*(v-x.violations) + .08*random(),s);
        };
        run_repairs(x.seq,[&](const string& s){offer(s,0);});
        for (int i : pairs) {
            if (done()) break;
            int j = g.pt0[i];
            double safety = leverage[i] - 40*x.defect[i];
            vector<int> neighbors;
            for (int a : {i-1,i+1}) {
                if (a<0 || a>=p.n || g.pt0[a]<=a || g.pair_to_stem[a]!=g.pair_to_stem[i]) continue;
                neighbors.push_back(a);
                safety += 8*(1-x.defect[a]);
            }
            for (int c=0; c<6; ++c) {
                auto s = x.seq;
                if (!set_pair(s,i,c) || s==x.seq) continue;
                double bonus = 0;
                if (c>=4) {
                    for (int a : neighbors) {
                        if (kind(s,a)==2 && s[a]==s[i]) bonus += 10;
                        if (a>i && kind(s,a)!=2 && kind(x.seq,i)!=2) {
                            auto t=s;
                            if (set_pair(t,a,c)) offer(t,safety+10);
                        }
                    }
                }
                offer(s,safety+bonus);
                // A donor can move a spacer into a forbidden run while
                // keeping all three counts fixed.
                if (quota.qb.has_consec && (consec_viol_at(x.seq,i,p.con.max_consec) ||
                                            consec_viol_at(x.seq,j,p.con.max_consec))) {
                    for (int a : quota.free_pl) if (a!=i && kind(s,a)==c/2) {
                        auto t=s;
                        assign(t,a,kind(x.seq,i));
                        offer(t,safety-10*x.defect[a]);
                    }
                }
            }
        }
        std::sort(ranked.begin(),ranked.end());
        return ranked;
    }

    // Try to restore a lost closing pair immediately. Only edits that
    // preserve or improve legality enter this local repair.
    void local_repair(State& x, double until, std::unordered_set<string>& visited) {
        Ranked ranked;
        vector<std::pair<int,int>> predicted_pairs;
        for (int i=0; i<p.n; ++i) if (x.pt[i]>i) predicted_pairs.emplace_back(i,x.pt[i]);
        auto offer = [&](const string& s) {
            if (s==x.seq || visited.count(s) || violations(s)>x.violations) return;
            double et = hub.state_energy(p,s,0,p.states[0].target);
            double gp = all_target_pairs_canonical(s, predicted_pairs) ?
                et-hub.state_energy(p,s,0,x.pred) : -1.;
            ranked.emplace_back(gp+.05*(et-x.target),s);
        };
        for (int i=0; i<p.n; ++i) {
            if (done() || now_sec()>=until) return;
            if (x.pt[i]==g.pt0[i]) continue;
            for (int a=std::max(i-1,0); a<=std::min(i+1,p.n-1); ++a) {
                if (g.pt0[a]<0 && !p.locked[a]) {
                    for (char b : alpha) {
                        auto t=x.seq;
                        t[a]=b;
                        offer(t);
                    }
                } else if (g.pt0[a]>=0) {
                    auto t=x.seq;
                    if (flip(t,std::min(a,g.pt0[a]))) offer(t);
                }
            }
        }
        std::sort(ranked.begin(),ranked.end());
        int trials=0;
        for (auto& item : ranked) {
            if (done() || now_sec()>=until || trials>=6 || !x.bp) break;
            if (!visited.insert(item.second).second) continue;
            ++trials;
            State y;
            if (!fold(item.second,y,down_stage)) break;
            remember(y);
            if (std::tie(y.bp,y.gap,y.violations)<std::tie(x.bp,x.gap,x.violations)) x=std::move(y);
        }
    }

    // Phase A. Each beam edge reduces a count or run violation. Pay for
    // PF only on parents, not every candidate, and keep six distinct paths.
    void downgrade(State seed, double until) {
        if (!downgraded.insert(seed.seq).second) return;
        progress(down_stage);
        vector<State> beam{seed};
        std::unordered_set<string> visited{seed.seq};
        auto order = [](const State& a,const State& b) {
            return std::tie(a.bp,a.gap,a.violations)<std::tie(b.bp,b.gap,b.violations);
        };
        while (!beam.empty() && !done() && now_sec()<until) {
            vector<State> next;
            // Reserve time for later depths. On long structures even a
            // single layer of 6 x 24 folds can consume the entire budget.
            int limit = p.n <= 150 ? 24 : p.n <= 220 ? 12 : p.n <= 300 ? 6 : 4;
            if (beam.size()==1 && p.n<=300) limit=24;
            for (auto& x : beam) {
                if (done() || now_sec()>=until) return;
                if (!diagnose(x)) continue;
                auto ranked = conversions(x,visited);
                int tried=0;
                for (auto& item : ranked) {
                    if (done() || now_sec()>=until || tried>=limit) break;
                    if (!visited.insert(item.second).second) continue;
                    ++tried;
                    State y;
                    if (!fold(item.second,y,down_stage)) return;
                    remember(y);
                    next.push_back(std::move(y));
                }
            }
            std::stable_sort(next.begin(),next.end(),order);
            int repair_count = p.n<=220 ? 3 : 1;
            for (int i=0; i<std::min<int>(repair_count,next.size()) && !done() && now_sec()<until; ++i)
                if (next[i].bp) local_repair(next[i],until,visited);
            std::stable_sort(next.begin(),next.end(),order);
            beam.clear();
            for (auto& y : next) {
                if (!y.violations) continue;
                beam.push_back(std::move(y));
                if (beam.size()==6) break;
            }
        }
    }

    // One conversion can simultaneously exceed one cap and miss another
    // minimum. Count edits by the larger of total excess and total deficit.
    int distance_to_quota(const string& s) const {
        int count[3];
        count_pairs(s,g.pt0,count[0],count[1],count[2]);
        int excess=0, deficit=0;
        for (int k=0; k<3; ++k) {
            excess += std::max(0,count[k]-quota.qb.hi[k]);
            deficit += std::max(0,quota.qb.lo[k]-count[k]);
        }
        return std::max(excess,deficit);
    }

    // Change kind directly with slack, otherwise transfer the old kind to
    // a stable donor. Include both external donors and nearby stem pairs.
    bool change(string& s, int i, const State& x, bool relax) {
        int old=kind(s,i), k=(old+1+rng()%2)%3;
        if (!assign(s,i,k)) return false;
        if (!distance_to_quota(s) || relax) return true;
        vector<int> donors;
        for (int a : pairs)
            if (i!=a && kind(s,a)==k && quota.pair_can_be_kind(p,g,a,old)) donors.push_back(a);
        if (donors.empty()) return false;
        int a=pick(donors);
        for (int t=0; t<5; ++t) {
            int b=pick(donors);
            if (x.defect[b]<x.defect[a] || (std::abs(i-b)<=2 && random()<.5)) a=b;
        }
        return assign(s,a,old);
    }

    int weighted(const State& x, const vector<int>& choices) {
        double total=0;
        for (int i : choices) total+=x.defect[i]+.02;
        double r=random()*total;
        for (int i : choices) if ((r-=x.defect[i]+.02)<=0) return i;
        return choices.back();
    }

    // Phase B includes coupled edits at both ends of a competing pair,
    // even when one or both endpoints are paired in the target.
    string mutate(const State& x, bool relax) {
        auto s=x.seq;
        vector<double> w=x.defect;
        for (double& d : w) d+=.02;
        int pos=std::discrete_distribution<int>(w.begin(),w.end())(rng);
        int partner=x.comp[pos];
        double u=random();
        if (partner>=0 && x.p_comp[pos]>.05 && u<.18) {
            for (int b : {pos,partner}) {
                if (g.pt0[b]<0) {
                    if (!p.locked[b]) s[b]=pick(alpha);
                } else {
                    int i=std::min(b,g.pt0[b]);
                    if (random()<.6) flip(s,i);
                    else if (!change(s,i,x,relax)) return {};
                }
                if (!is_canonical(s[pos],s[partner]) && random()<.65) break;
            }
            if (is_canonical(s[pos],s[partner])) return {};
        } else if (g.pt0[pos]<0 && !p.locked[pos] && u<.45) {
            do { s[pos]=pick(alpha); } while (s[pos]==x.seq[pos]);
            if (partner>=0 && x.p_comp[pos]>.05 && g.pt0[partner]<0 &&
                !p.locked[partner] && random()<.35) s[partner]=pick(alpha);
        } else if (!pairs.empty() && u<.85) {
            int i=g.pt0[pos]<0 ? weighted(x,pairs) : std::min(pos,g.pt0[pos]);
            if (p.locked[i] && p.locked[g.pt0[i]]) i=weighted(x,pairs);
            if (u<.60 && flip(s,i)) {
                if (random()<.35) {
                    int dir=random()<.5 ? -1 : 1;
                    for (int a : {i+dir,i-dir})
                        if (a>=0 && a<p.n && g.pt0[a]>a &&
                            g.pair_to_stem[a]==g.pair_to_stem[i] && flip(s,a)) break;
                }
            } else if (!change(s,i,x,relax)) return {};
        } else if (!quota.half_pl.empty() && random()<.5) {
            if (!change(s,pick(quota.half_pl),x,relax)) return {};
        } else if (!motifs.empty() && random()<.65) {
            const LoopMotif* best=&pick_motif();
            auto score = [&](const LoopMotif& m) {
                double d=x.defect[m.i];
                for (int a : m.loop_pos) d=std::max(d,x.defect[a]);
                return d;
            };
            for (int k=0; k<4; ++k) {
                const auto& m=pick_motif();
                if (score(m)>score(*best)) best=&m;
            }
            boost(s,*best);
        } else if (!loops.empty()) s[weighted(x,loops)]=pick(alpha);
        return s;
    }

    const LoopMotif& pick_motif() { return motifs[rng()%motifs.size()]; }

    string kick(const State& x) {
        auto s=x.seq;
        for (int k=2+rng()%3; k>0; --k) {
            if (!loops.empty() && random()<.5) s[pick(loops)]=pick(alpha);
            else if (!pairs.empty()) {
                int i=pick(pairs);
                if (random()<.6 && flip(s,i)) continue;
                auto t=s;
                if (change(t,i,x,false)) s=std::move(t);
            }
        }
        return s;
    }

    // For distant starts, a single random proposal often leaves the same
    // helix misfolded for an entire walk. Sample a handful of BPP moves
    // and favor those that make the current MFE rival less competitive.
    string propose(const State& x, bool relax) {
        int samples = x.bp > 2 && random()<.75 ? 10 : 1;
        double best = 1e20;
        string choice;
        for (int k=0; k<samples && !done(); ++k) {
            auto s=mutate(x,relax);
            if (s.empty() || s==x.seq || !quota.consec_ok(p,s) ||
                distance_to_quota(s)>(relax ? 2 : 0) || seen.count(s)) continue;
            if (samples==1) return s;
            bool compatible=true;
            for (int i=0; i<p.n; ++i) {
                if (x.pt[i]>i && !is_canonical(s[i],s[x.pt[i]])) {
                    compatible=false;
                    break;
                }
            }
            double et=hub.state_energy(p,s,0,p.states[0].target);
            double bound=compatible ? et-hub.state_energy(p,s,0,x.pred) : -1.;
            double score=std::max(-1.,bound)+.25*(et-x.target)+.15*random();
            if (score<best) { best=score; choice=std::move(s); }
        }
        return choice;
    }

    void walk(State cur) {
        if (!diagnose(cur)) return;
        double temp=use_pf?.04:.9;
        int stale=0;
        const int steps=p.n<=150 ? 120 : p.n<=300 ? 50 : 25;
        for (int step=0; step<steps && stale<35 && !done(); ++step) {
            // Short excursions allow one or two excess pairs. A relaxed
            // solution goes straight back through Phase A before publication.
            bool relax = quota.qb.has_pair_bounds && (cur.violations || random()<.12);
            auto s=propose(cur,relax);
            if (s.empty()) continue;
            seen.insert(s);
            State y;
            if (!fold(s,y,ned_stage) || done()) return;
            if (y.bp==0 && y.violations) {
                downgrade(y,std::min(deadline,now_sec()+std::max(.25,(deadline-now_sec())*.20)));
                return;
            }
            remember(y);
            if (!diagnose(y)) continue;
            double delta=use_pf ? objective(y)-objective(cur)+
                .012*(distance_to_quota(s)-distance_to_quota(cur.seq))
                : 1.5*(y.bp-cur.bp)+y.gap-cur.gap;
            if (delta<0 || std::tie(y.bp,y.gap)<std::tie(cur.bp,cur.gap)) {
                cur=std::move(y);
                stale=0;
            } else {
                if (random()<std::exp(-delta/std::max(use_pf?.002:.1,temp))) cur=std::move(y);
                ++stale;
            }
            temp*=use_pf?.985:.99;
        }
    }

    void run(vector<string> seeds, bool polish) {
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        double until=std::min(deadline,start+std::max(6.,.25*(deadline-start)));
        for (auto s : seeds) {
            if (done()) return;
            if (!normalize(s) || !seen.insert(s).second) continue;
            State x;
            if (!fold(s,x,ned_stage)) continue;
            if (x.violations) downgrade(x,until);
            else remember(x);
        }
        if (!polish) {
            bool cold=starts.empty();
            for (int k=0; k<8 && !done(); ++k) {
                auto s = k<2 ? opening(true) : make_quota_opening(p,g,rng,k-2);
                if (s.empty() || violations(s) || !seen.insert(s).second) continue;
                State x;
                if (fold(s,x,ned_stage)) remember(x);
                if (k>=(cold ? 3 : 1)) break;
            }
        }
        if (starts.empty()) return;
        auto initial=starts;
        int empty=0;
        for (int restart=0; !done() && empty<16; ++restart) {
            int before=out.evals;
            if (restart<std::min<int>(3,initial.size())) walk(initial[restart]);
            else {
                progress(escape_stage);
                auto x=starts.front();
                if (!diagnose(x)) return;
                auto s=!polish && restart%3==2 ? opening(true) : kick(x);
                if (!s.empty() && !violations(s) && seen.insert(s).second) {
                    if (!fold(s,x,escape_stage) || done()) return;
                    remember(x);
                }
                walk(std::move(x));
            }
            empty=out.evals==before ? empty+1 : 0;
        }
    }
};

inline void solve_boltz_v2(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                           double deadline, std::atomic<bool>& stop_flag,
                           int worker_id, int seed, SolveOutcome& out,
                           const std::vector<std::string>& init_seqs = {},
                           bool polish_only = false) {
    if (stop_flag.load() || now_sec()>=deadline || !eligible(pz,g) || pz.folder!="Vienna2" ||
        out.solved || !hub.supports(pz) ||
        (pz.states[0].type!="single" && pz.states[0].type!="aptamer") ||
        (pz.states[0].uses_loop_site() && !hub.v2.site_available)) return;
    Search search(pz,g,hub,deadline,stop_flag,out,uint64_t(seed)+17ULL*worker_id);
    search.run(init_seqs,polish_only);
}
} // namespace rnanvil::boltz_v2
