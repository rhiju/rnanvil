#pragma once

#include "solver_switch_omni.hpp"
#include <deque>
#include <numeric>

namespace rnanvil::sw_r6 {

using Ids = std::vector<int>;
using Component = sw_omni::OmniComponent;
using Vec = std::vector<double>;

struct Fold {
    std::string shape;
    std::vector<short> pt;
    std::vector<std::pair<int,int>> extra;
    Vec bonus;
    Fold(const Puzzle& p,const TargetGraph& g,const Ids& t) : shape(brackets_from_pt(t)) {
        Vienna1Engine::pt0_to_pt1(t,pt);
        for (auto& st:p.states) bonus.push_back(state_bonus_mag(t,st));
        for (int i=0;i<p.n;++i) if (t[i]>i) {
            auto& adj=g.union_adj[i];
            if (std::find(adj.begin(),adj.end(),t[i])==adj.end()) extra.emplace_back(i,t[i]);
        }
    }
    bool possible(const std::string& s) const {
        for (auto [i,j]:extra) if (!is_canonical(s[i],s[j])) return false;
        return true;
    }
};

struct Record {
    std::string seq;
    EvalResult ev;
    double cost;
    Ids defects;
    bool operator<(const Record& b) const { return cost>b.cost; }
};

struct Estimate {
    double cost=0;
    Vec gap;
    bool clear=true;
};

struct Loop {
    Ids sites;
    std::vector<std::string> words;
};

struct Designer {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    double start,deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    bool v1,fast,constrained;
    double bp_weight;
    Ids req,free,conserved;
    std::vector<Component> comps;
    std::vector<Loop> loops;
    std::vector<Fold> targets,structural;
    std::vector<std::pair<int,Fold>> stem_tests;
    std::deque<Fold> rivals;
    std::vector<short> S,S1;
    std::vector<Record> elite;
    std::priority_queue<Record> frontier;
    std::unordered_set<std::string> seen;
    std::vector<std::vector<Ids>> groups;
    const char* phase="sw_r6_init";

    Designer(const Puzzle& puzzle,const TargetGraph& graph,EngineHub& h,double end,
             std::atomic<bool>& flag,SolveOutcome& o,uint64_t seed)
        : p(puzzle),g(graph),hub(h),start(now_sec()),deadline(end),stop(flag),out(o),rng(seed),
          v1(p.folder=="Vienna"),fast(v1?h.v1.has_energy_pt():h.v2.has_energy_pt()),
          constrained(false),comps(g.comps.size()),groups(p.states.size()) {
        const auto& c=p.con;
        constrained=c.min_pairs>0 || c.min_gc>0 || c.max_gc>=0 || c.min_gu>0 || c.max_gu>=0 ||
            c.min_au>0 || c.max_au>=0;
        for (int m:c.max_consec) if (m>0) constrained=true;
    }
    bool done() const { return stop.load() || now_sec()>=deadline; }
    double random() { return std::generate_canonical<double,32>(rng); }
    void progress(const char* name) {
        phase=name;
        emit_wasm_progress(out.evals,out.seq.empty()?p.n*int(req.size()):out.bp,out.gap,
                           start,phase,out.seq,out.solved);
    }
    std::string word(const std::string& s,int id) const {
        std::string w;
        for (int i:comps[id].nodes) w+=s[i];
        return w;
    }
    void put(std::string& s,int id,const std::string& w) const {
        const auto& nodes=comps[id].nodes;
        for (int i=0;i<int(nodes.size());++i) s[nodes[i]]=w[i];
    }

    // Gather actual unpaired positions on each loop face. Paired-in-another-
    // state positions are edited through their whole union component.
    void analyze(int k) {
        const auto& t=p.states[k].target_pt;
        groups[k]=sw_omni::loop_groups_of(t);
        auto rival=[&](const Ids& r) {
            structural.emplace_back(p,g,r);
        };
        for (int i=0;i<p.n;++i) if (t[i]>i) {
            int j=t[i], child=-1,nchild=0;
            Loop l;
            for (int u=i+1;u<j;++u) {
                if (t[u]>u) {child=u; ++nchild; u=t[u];}
                else l.sites.push_back(u);
            }
            if (!nchild && j-i==5)
                l.words={"GAAA","UUCG","GCAA","GAGA","CUUG","UACG","GAAG","GUAA","GUGA","GGAA","AAAA"};
            if (!nchild && j-i==4) l.words={"AAA","GAA","UUU","CAA","UAA"};
            if (nchild==1 && child-i==2 && j-t[child]==2)
                l.words={"GG","UU","GA","AG","AC","CA","UC","CU","CC","AA"};
            if (nchild==1 && child-i==3 && j-t[child]==3)
                l.words={"GUGU","UGUG","GAGA","GGAA","AAGG","AGAG","UUUU","GACA","CAGA","ACAC","AAAA"};
            if (!l.sites.empty()) loops.push_back(std::move(l));
            if (p.n>=150 && (!i || t[i-1]!=j+1)) {
                auto r=t;
                for (int a=i,b=j;a<b && t[a]==b;++a,--b) r[a]=r[b]=-1;
                stem_tests.emplace_back(k,Fold(p,g,r));
            }
            bool isolated=(!i || t[i-1]!=j+1) && t[i+1]!=j-1;
            auto& st=p.states[k];
            if (isolated || (st.uses_loop_site() && (i+1==st.loop.i || i+1==st.loop.p))) {
                auto r=t; r[i]=r[j]=-1; rival(r);
            }
            for (int d:{-1,1}) {
                int a=i+d,b=j-d;
                if (a>=0 && b<p.n && b-a>=4 && t[a]<0 && t[b]<0) {
                    auto r=t; r[a]=b;r[b]=a; rival(r);
                }
            }
            if (nchild==1 && j-i-(t[child]-child)==3) {
                int u=child-i==2?i+1:j-1;
                for (int a:{i,child}) {
                    auto r=t;
                    int mate=u==i+1?t[a]:a;
                    r[a]=r[t[a]]=-1;
                    r[u]=mate; r[mate]=u;
                    rival(r);
                }
            }
        }
    }

    bool setup() {
        int pairs=0;
        for (int k=0;k<int(p.states.size());++k) {
            auto& st=p.states[k];
            if (st.has_pk || (st.type!="single" && st.type!="aptamer") ||
                (!v1 && st.uses_loop_site() && !hub.v2.site_available)) return false;
            targets.emplace_back(p,g,st.target_pt);
            if (!p.is_state_required(k)) continue;
            req.push_back(k);
            for (int i=0;i<p.n;++i) if (st.target_pt[i]>i) ++pairs;
            analyze(k);
        }
        if (req.empty()) return false;
        bp_weight=pairs<=40?.25:std::clamp(1.8/pairs,.012,.22);
        for (int id=0;id<int(comps.size());++id) {
            if (!g.comps[id].bipartite || done()) return false;
            auto& c=comps[id];
            c.init(g.comps[id].nodes,g.union_adj,p);
            if (c.sols_complete && c.sols.empty()) return false;
            if (c.is_free) free.push_back(id);
            int strength=0;
            for (auto [i,j]:g.comps[id].edges) {
                int freq=0,stack=0;
                for (int k:req) {
                    auto& t=p.states[k].target_pt;
                    if (t[i]!=j) continue;
                    ++freq;
                    if ((i && t[i-1]==j+1) || t[i+1]==j-1) ++stack;
                }
                if (freq>=2) strength=std::max(strength,stack>=2?2:1);
            }
            conserved.push_back(strength);
        }
        return true;
    }

    bool valid(const std::string& s) const {
        if (int(s.size())!=p.n) return false;
        for (int i=0;i<p.n;++i) {
            if (base_code(s[i])<0 || (p.locked[i] && s[i]!=p.begin_seq[i])) return false;
            for (int j:g.union_adj[i]) if (i<j && !is_canonical(s[i],s[j])) return false;
        }
        return !constrained || !constraint_violation_count(p,s,g.pt0);
    }

    // Alternate GC-rich conserved stacks with less rigid switching paths.
    std::string opening() {
        std::string s=p.begin_seq;
        for (int id=0;id<int(comps.size());++id) {
            auto& c=comps[id];
            if (c.nodes.size()==1) {
                int i=c.nodes[0];
                if (!p.locked[i]) s[i]='A';
                continue;
            }
            double bias=conserved[id]==2?.98:conserved[id]?.89:.64;
            auto w=c.sample(rng);
            if (random()<bias) {
                auto& dom=c.domains[rng()%c.domains.size()];
                for (int j=0;j<int(w.size());++j) {
                    auto pos=dom[j].find_first_of("GC");
                    w[j]=dom[j][pos==std::string::npos?0:pos];
                }
            }
            put(s,id,w);
        }
        return s;
    }

    // Use whole component words throughout. During crossover the first
    // parent supplies a feasible fallback if downhill repairs stall.
    bool repair(std::string& s,const std::string* fallback=nullptr) {
        if (valid(s)) return true;
        if (int(s.size())!=p.n) return false;
        for (int id=0;id<int(comps.size());++id) {
            bool ok=true;
            for (int i:comps[id].nodes) {
                if (base_code(s[i])<0 || (p.locked[i] && s[i]!=p.begin_seq[i])) ok=false;
                for (int j:g.union_adj[i]) if (!is_canonical(s[i],s[j])) ok=false;
            }
            if (!ok) put(s,id,comps[id].sample(rng));
        }
        if (valid(s)) return true;
        int pen=constraint_violation_count(p,s,g.pt0);
        auto order=free;
        for (int pass=0;pass<4 && pen && !done();++pass) {
            std::shuffle(order.begin(),order.end(),rng);
            for (int id:order) {
                auto w=word(s,id);
                auto moves=comps[id].neighbors(w,rng);
                if (fallback) moves.insert(moves.begin(),word(*fallback,id));
                for (auto& m:moves) {
                    put(s,id,m);
                    int v=constraint_violation_count(p,s,g.pt0);
                    if (v<pen) { pen=v; w=m; break; }
                }
                put(s,id,w);
                if (!pen || done()) break;
            }
        }
        if (pen && fallback) for (int id:order) {
            put(s,id,word(*fallback,id));
            if (valid(s)) return true;
        }
        return valid(s);
    }

    double plain(const std::string& s,Fold& f) {
        if (!fast) return v1?hub.v1.energy(s,f.shape):hub.v2.energy(s,f.shape);
        return .01*(v1?hub.v1.energy_pt_cc(s,f.pt.data(),S.data(),S1.data())
                      :hub.v2.energy_pt_cc(s,f.pt.data(),S.data(),S1.data()));
    }

    // Evaluate each plain structure once and apply its distinct bonus in
    // every state, including legacy sites. The soft margin ranks ties.
    Estimate estimate(const std::string& s,double stab,double prior) {
        if (fast) Vienna1Engine::encode_seq(s,S,S1);
        Vec et(targets.size()),e(targets.size());
        Estimate r;
        r.gap.assign(targets.size(),-1e6);
        for (int k:req) {
            e[k]=plain(s,targets[k]);
            et[k]=e[k]-targets[k].bonus[k];
            r.cost+=stab*et[k];
        }
        auto compare=[&](const Fold& f,double energy,double w) {
            for (int k:req) if (f.shape!=targets[k].shape) {
                double d=et[k]-energy+f.bonus[k];
                r.gap[k]=std::max(r.gap[k],d);
                r.cost+=w*std::max(0.,d+.16);
            }
        };
        for (int k:req) compare(targets[k],e[k],.7);
        for (auto& f:structural) if (f.possible(s)) compare(f,plain(s,f),.36);
        for (auto& f:rivals) if (f.possible(s)) compare(f,plain(s,f),.25);
        double worst=0;
        for (int k:req) {
            double d=r.gap[k];
            r.cost+=1.7*std::max(0.,d)+.44*std::max(-.55,d);
            if (d>1e-5) r.clear=false;
            worst=std::max(worst,d);
        }
        r.cost+=.35*worst;
        for (int i=0;i<p.n;++i) if (g.union_adj[i].empty()) {
            if (s[i]!='A') r.cost+=prior*(s[i]=='G'?.38:1.);
        }
        return r;
    }

    // G02's three coordinate passes use no MFE folds. The first pass
    // maximizes joint stacking stability. Subsequent passes charge for
    // losing to another target or to the deletion of a maximal stack.
    std::string helix_start(std::string s) {
        auto order=free;
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){
            return comps[a].nodes.size()>comps[b].nodes.size();
        });
        auto cost=[&](const std::string& t,bool refine,double cutoff) {
            if (fast) Vienna1Engine::encode_seq(t,S,S1);
            Vec e(targets.size());
            double v=0;
            for (int k:req) {
                e[k]=plain(t,targets[k]);
                v+=(e[k]-targets[k].bonus[k])/req.size();
            }
            if (!refine) return v;
            for (int i=0;i<p.n;++i) if (g.union_adj[i].empty() && t[i]!='A') v+=1;
            for (int k:req) for (int j:req) if (k!=j)
                v+=1.5*std::max(0.,e[k]-targets[k].bonus[k]-e[j]+targets[j].bonus[k]);
            for (auto& test:stem_tests) {
                if (v>cutoff) break;
                int k=test.first;
                auto& f=test.second;
                v+=6*std::max(0.,e[k]-targets[k].bonus[k]-plain(t,f)+f.bonus[k]);
            }
            return v;
        };
        for (bool refine:{false,true,true}) {
            double value=cost(s,refine,1e20);
            for (int id:order) {
                auto& c=comps[id];
                if (!refine && c.nodes.size()==1) continue;
                auto moves=c.shortlist.empty()?c.neighbors(word(s,id),rng):c.shortlist;
                auto t=s;
                for (auto& w:moves) {
                    if (done()) return s;
                    put(t,id,w);
                    if (constrained && !valid(t)) continue;
                    double v=cost(t,refine,value);
                    if (v<value-1e-6) {value=v; s=t;}
                }
            }
        }
        return s;
    }

    void remember(const Ids& pt) {
        auto shape=brackets_from_pt(pt);
        for (int k:req) if (shape==targets[k].shape) return;
        auto it=std::find_if(rivals.begin(),rivals.end(),[&](auto& r){return r.shape==shape;});
        if (it!=rivals.end()) rivals.erase(it);
        rivals.emplace_front(p,g,pt);
        if (rivals.size()>48) rivals.pop_back();
    }

    // Split independent defects at common enclosing pairs. These competitors
    // remain usable when a change elsewhere breaks the original traceback.
    void learn(int k,const Ids& pt) {
        const auto& t=p.states[k].target_pt;
        Ids stack{p.n},end(p.n+1,-1),idx(p.n+1);
        std::vector<Ids> blocks;
        for (int i=0;i<p.n;++i) {
            if (pt[i]==t[i]) {
                if (pt[i]>i) stack.push_back(i);
                else if (pt[i]>=0) stack.pop_back();
                continue;
            }
            int u=stack.back();
            if (i>end[u]) {idx[u]=int(blocks.size());blocks.emplace_back();}
            end[u]=std::max({end[u],pt[i],t[i]});
            blocks[idx[u]].push_back(i);
        }
        if (blocks.size()>1) for (auto& block:blocks) {
            auto r=t;
            for (int i:block) r[i]=pt[i];
            remember(r);
        }
        remember(pt);
    }

    // Defect counts are per component, so a crossover can retain the
    // parent with fewer wrong partners on a whole alternating path.
    void archive(Record rec) {
        frontier.push(rec);
        if (frontier.size()>192) {
            std::priority_queue<Record> smaller;
            for (int i=0;i<64;++i) {smaller.push(frontier.top());frontier.pop();}
            frontier.swap(smaller);
        }
        for (auto it=elite.begin();it!=elite.end();++it) {
            int d=0;
            for (int i=0;i<p.n;++i) d+=rec.seq[i]!=it->seq[i];
            if (d<std::max(4,p.n/16)) {
                if (rec.cost>=it->cost) return;
                elite.erase(it);
                break;
            }
        }
        auto pos=elite.begin();
        while (pos!=elite.end() && pos->cost<rec.cost) ++pos;
        elite.insert(pos,std::move(rec));
        if (elite.size()>10) elite.pop_back();
    }

    void probe(const std::string& s,const Record* parent=nullptr) {
        if (done() || !valid(s) || !seen.insert(s).second) return;
        if (seen.size()>30000) seen.clear();
        auto bounds=estimate(s,0,0);
        auto order=req;
        auto debt=[&](int k) {
            return parent->ev.state_gaps[k]+bp_weight*parent->ev.state_bps[k];
        };
        if (parent) std::stable_sort(order.begin(),order.end(),[&](int a,int b){return debt(a)>debt(b);});
        std::string apo;
        double apo_e=0;
        EvalResult ev;
        ev.preds.resize(targets.size());
        ev.state_bps.resize(targets.size());
        ev.state_gaps.resize(targets.size());
        Ids defects(comps.size());
        double peak=0;
        for (int k:order) {
            if (done()) return;
            const auto& st=p.states[k];
            auto& pred=ev.preds[k];
            double ep=0;
            if (st.uses_loop_site()) {
                auto& a=st.loop;
                bool ok=v1?hub.v1.fold_site(s,a.i,a.p,a.j,a.q,st.bonus_pos,pred,ep)
                          :hub.v2.fold_site(s,a.i,a.p,a.j,a.q,st.bonus_pos,pred,ep);
                if (!ok) return;
            } else {
                if (apo.empty() && !(v1?hub.v1.fold(s,apo,apo_e):hub.v2.fold(s,apo,apo_e))) return;
                pred=apo; ep=apo_e;
                if (st.uses_old_site()) {
                    pred=v1?hub.v1.old_site_fold(s,st,apo):hub.v2.old_site_fold(s,st,apo);
                    ep=hub.state_energy(p,s,k,pred);
                }
            }
            ++out.evals;
            auto pt=pair_table(pred);
            int bp=bp_distance(pt,st.target_pt);
            double gap=std::max(0.,hub.state_energy(p,s,k,st.target)-ep);
            ev.state_bps[k]=bp; ev.state_gaps[k]=gap;
            ev.bp+=bp; ev.gap+=gap; peak=std::max(peak,gap);
            if (bp) {
                learn(k,pt);
                for (int i=0;i<p.n;++i)
                    if (pt[i]!=st.target_pt[i]) ++defects[g.node_to_comp[i]];
            }
            if (parent && k!=order.back() && !bounds.clear) {
                if (bp && gap+bp_weight*bp>=debt(k)-1e-6) return;
                double remaining=0;
                for (int m:req) if (ev.preds[m].empty()) remaining+=std::max(0.,bounds.gap[m]);
                if (ev.gap+remaining+bp_weight*ev.bp>parent->cost+.06) return;
            }
        }
        if (ev.bp==0 || out.seq.empty() || ev.bp<out.bp || (ev.bp==out.bp && ev.gap<out.gap)) {
            ev=hub.evaluate(p,s,true);
            ++out.evals;
            out.solved=ev.solved && ev.bp==0;
            out.seq=s; out.bp=ev.bp; out.gap=ev.gap; out.stage=phase; out.reasons=ev.reasons;
            progress(phase);
            if (out.solved) {stop.store(true);return;}
        }
        double cost=ev.gap+.35*peak+bp_weight*ev.bp;
        archive({s,std::move(ev),cost,std::move(defects)});
    }

    // Set several mismatch bases simultaneously. For a base paired in
    // another state choose the nearest compatible assignment to its path.
    void motif(std::string& s,const Loop& loop) {
        if (loop.words.empty()) return;
        auto& pattern=loop.words[rng()%loop.words.size()];
        Ids touched;
        for (int i:loop.sites) {
            int id=g.node_to_comp[i];
            if (std::find(touched.begin(),touched.end(),id)!=touched.end()) continue;
            touched.push_back(id);
            auto& c=comps[id];
            if (!c.is_free) continue;
            auto w=word(s,id);
            int low=p.n+1;
            std::string best=w;
            for (auto& m:c.neighbors(w,rng)) {
                int cost=0;
                for (int j=0;j<int(m.size());++j) {
                    cost+=m[j]!=w[j];
                    auto it=std::find(loop.sites.begin(),loop.sites.end(),c.nodes[j]);
                    if (it!=loop.sites.end() && pattern[it-loop.sites.begin()]!=m[j]) cost+=p.n+1;
                }
                if (cost<low) {best=m;low=cost;}
            }
            put(s,id,best);
        }
    }

    std::string optimize(std::string s,int steps,bool warm) {
        progress("sw_r6_loop");
        if (free.empty()) return s;
        double stab=warm?.20:.035, prior=warm?.28:.08;
        auto score=[&](const std::string& t){return estimate(t,stab,prior).cost;};
        double val=score(s),low=val,temp=warm?1.1:.42,cool=std::pow(.023/temp,1./steps);
        auto best=s;
        for (int it=0;it<steps && !done();++it) {
            temp*=cool;
            std::string t=s;
            int id=free[rng()%free.size()];
            if (!loops.empty() && rng()%3==0) {
                auto& l=loops[rng()%loops.size()];
                if (!l.words.empty() && rng()%2) {
                    motif(t,l);
                    id=-1;
                } else id=g.node_to_comp[l.sites[rng()%l.sites.size()]];
            }
            if (id>=0) {
                auto& c=comps[id];
                if (!c.is_free) continue;
                if (c.sols_complete) put(t,id,c.sample(rng));
                else {
                    auto moves=c.neighbors(word(t,id),rng);
                    if (moves.empty()) continue;
                    put(t,id,moves[rng()%moves.size()]);
                }
            }
            if (s==t || (constrained && !repair(t,&s))) continue;
            double v=score(t);
            if (v<low) {low=v;best=t;}
            if (v<val || random()<std::exp((val-v)/temp)) {s.swap(t);val=v;}
        }
        return best;
    }

    std::string crossover(const Record& a,const Record& b) {
        auto s=a.seq;
        for (int id:free) {
            double chance=a.defects[id]>b.defects[id]?.87:a.defects[id]<b.defects[id]?.08:.32;
            if (random()<chance) put(s,id,word(b.seq,id));
        }
        if (!repair(s,&a.seq)) return a.seq;
        return s;
    }

    Ids conflict(const Record& a,int k) {
        const auto& t=p.states[k].target_pt;
        auto pt=pair_table(a.ev.preds[k]);
        Ids ids;
        std::vector<bool> used(comps.size());
        auto add=[&](int i) {
            int id=g.node_to_comp[i];
            if (comps[id].is_free && !used[id]) {used[id]=true;ids.push_back(id);}
        };
        for (int i=0;i<p.n;++i) if (pt[i]!=t[i]) add(i);
        std::shuffle(ids.begin(),ids.end(),rng);
        int core=int(ids.size());
        // Include only loop faces incident to a changed edge. A dangling
        // end can compensate a pair even when both its ends are locked.
        auto expand=[&](const auto& faces) {
            for (auto& face:faces) {
                bool hit=false;
                for (int i:face) if (t[i]!=pt[i]) {hit=true;break;}
                if (hit) for (int i:face) add(i);
            }
        };
        expand(groups[k]);
        expand(sw_omni::loop_groups_of(pt));
        std::shuffle(ids.begin()+core,ids.end(),rng);
        if (ids.size()>48) ids.resize(48);
        return ids;
    }

    // Keep both exact frontier records and a lazy queue of prospective
    // edits. On a new traceback rescore the head against the new bank.
    void expand(const Record& a) {
        progress("sw_r6_bfs");
        int k=-1;
        double worst=-1;
        for (int m:req) if (a.ev.state_bps[m]) {
            double d=a.ev.state_gaps[m]+bp_weight*a.ev.state_bps[m];
            if (d>worst) {worst=d;k=m;}
            learn(m,pair_table(a.ev.preds[m]));
        }
        if (k<0) return;
        auto ids=conflict(a,k);
        if (ids.empty()) return;
        struct Trial {
            double cost;
            std::string seq;
            int id,version;
            bool operator<(const Trial& b) const {return cost>b.cost;}
        };
        std::priority_queue<Trial> todo;
        std::unordered_set<std::string> local;
        auto rank=[&](const std::string& s) {
            return estimate(s,.018,.045).cost+.001*(rng()%65);
        };
        auto offer=[&](std::string s,int id) {
            if (done() || seen.count(s) || !local.insert(s).second) return;
            if (constrained && !repair(s,&a.seq)) return;
            if (seen.count(s)) return;
            todo.push({rank(s),std::move(s),id,0});
        };
        for (int id:ids) {
            auto moves=comps[id].neighbors(word(a.seq,id),rng);
            std::shuffle(moves.begin(),moves.end(),rng);
            if (moves.size()>24) moves.resize(24);
            for (auto& m:moves) {
                if (done()) return;
                auto s=a.seq; put(s,id,m); offer(std::move(s),id);
            }
        }
        auto singles=todo;
        for (int i=0;i<8 && !singles.empty() && !done();++i) {
            auto first=singles.top(); singles.pop();
            std::shuffle(ids.begin(),ids.end(),rng);
            int count=0;
            for (int id:ids) if (id!=first.id && count++<6) {
                auto moves=comps[id].neighbors(word(first.seq,id),rng);
                std::shuffle(moves.begin(),moves.end(),rng);
                for (int j=0;j<std::min(4,int(moves.size()));++j) {
                    auto t=first.seq; put(t,id,moves[j]); offer(std::move(t),id);
                }
            }
        }
        int version=0;
        while (!todo.empty() && version<6 && !done()) {
            auto t=todo.top();todo.pop();
            if (t.version!=version) {
                t.version=version;t.cost=rank(t.seq);
                if (!todo.empty() && t.cost>todo.top().cost) {todo.push(std::move(t));continue;}
            }
            probe(t.seq,&a);
            ++version;
        }
    }

    void run(const std::vector<std::string>& init,bool only) {
        if (!setup()) return;
        progress("sw_r6_init");
        for (auto s:init) if (!done() && repair(s)) probe(s);
        if (only && elite.empty()) return;
        if (!only) for (int attempt=0;attempt<3 && !done();++attempt) {
            auto s=opening();
            if (!repair(s)) continue;
            if (!attempt && !stem_tests.empty()) {
                s=helix_start(s);
                probe(s);
            } else if (!attempt) probe(s);
            if (free.empty() || done()) return;
            s=optimize(s,std::clamp(p.n*12,650,5000),true);
            probe(s);
        }
        if (elite.empty() || free.empty()) return;
        for (int round=0;!done();++round) {
            if (round%5==4 && elite.size()>1) {
                progress("sw_r6_xover");
                auto s=crossover(elite[0],elite[1+rng()%(elite.size()-1)]);
                probe(s);
                if (!done()) probe(optimize(s,300,false));
            }
            if (done()) break;
            if (frontier.empty() || round%9==8) {
                auto s=elite[rng()%elite.size()].seq;
                bool cold=!only && round%27==26;
                if (cold) s=opening();
                if (repair(s)) probe(optimize(s,cold?1400:550,cold));
            }
            if (done()) break;
            if (frontier.empty()) frontier.push(elite[0]);
            Record a=frontier.top(); frontier.pop();
            expand(a);
        }
    }
};

inline void solve_switch_r6(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,
                            double deadline,std::atomic<bool>& stop_flag,
                            int worker_id,int seed,SolveOutcome& out,
                            const std::vector<std::string>& init_seqs={},bool polish_only=false) {
    if (out.solved || stop_flag.load() || now_sec()>=deadline || !pz.valid ||
        pz.states.size()<2 || pz.con.req_pseudoknot ||
        (pz.folder!="Vienna" && pz.folder!="Vienna2") || !hub.supports(pz)) return;
    Designer d(pz,g,hub,deadline,stop_flag,out,uint64_t(seed)+1000003ULL*worker_id);
    d.run(init_seqs,polish_only);
}

} // namespace rnanvil::sw_r6
