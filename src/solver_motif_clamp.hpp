#pragma once

#include "solver_cegar_lns.hpp"
#include <array>
#include <map>

namespace rnanvil::motif_clamp {

using Ids = std::vector<int>;
using cegar_lns::Unit;
using cegar_lns::State;
using Delta = std::array<int,3>; // GC, AU, GU

// A local or full-strand inequality. Only pairs absent from the target
// need a compatibility test. The artificial caps never receive a ligand.
struct Rival {
    std::vector<short> pt;
    std::string shape;
    std::vector<std::pair<int,int>> extra;
    double bonus = 0;
    Rival(const Ids& t, const Ids& r, const StateSpec* state) : shape(brackets_from_pt(r)) {
        Vienna1Engine::pt0_to_pt1(r,pt);
        if (state) bonus = state_bonus_mag(r,*state);
        for (int i=0; i<int(r.size()); ++i)
            if (r[i]>i && r[i]!=t[i]) extra.emplace_back(i,r[i]);
    }
    bool possible(const std::string& s) const {
        for (auto [i,j] : extra) if (!is_canonical(s[i],s[j])) return false;
        return true;
    }
};

struct Bank {
    EngineHub& h;
    bool v1, fast;
    const StateSpec* state;
    Ids target;
    Rival ref;
    std::vector<Rival> cuts;
    std::unordered_set<std::string> known;
    std::vector<short> a,b;

    Bank(EngineHub& hub, bool first, const Ids& pt, const StateSpec* st=nullptr)
        : h(hub), v1(first), fast(v1?h.v1.has_energy_pt():h.v2.has_energy_pt()),
          state(st), target(pt), ref(pt,pt,st) { known.insert(ref.shape); }

    void add(const Ids& r) {
        if (known.insert(brackets_from_pt(r)).second) cuts.emplace_back(target,r,state);
    }
    void prime() {
        int n = int(target.size());
        for (int i=0; i<n; ++i) if (target[i]>i) {
            int j=target[i];
            auto r=target;
            r[i]=r[j]=-1;
            add(r);
            for (int d : {-1,1}) {
                // One-arm slides, hairpin shifts, and opportunistic extensions.
                int x=i+d,y=j-d;
                auto insert = [&](int u,int v,Ids q) {
                    if (u<0 || v>=n || v-u<4 || q[u]>=0 || q[v]>=0) return;
                    q[u]=v; q[v]=u;
                    add(q);
                };
                insert(x,j,r);
                insert(i,y,r);
                insert(x,y,target);
            }
        }
    }
    double energy(const std::string& s, Rival& r) {
        if (!fast) return (v1?h.v1.energy(s,r.shape):h.v2.energy(s,r.shape))-r.bonus;
        int cc=v1?h.v1.energy_pt_cc(s,r.pt.data(),a.data(),b.data())
                 :h.v2.energy_pt_cc(s,r.pt.data(),a.data(),b.data());
        return .01*cc-r.bonus;
    }
    double begin(const std::string& s) {
        if (fast) Vienna1Engine::encode_seq(s,a,b);
        return energy(s,ref);
    }
    // The most recent counterexamples tend to separate the next siblings.
    bool passes(const std::string& s,double margin,double& et) {
        et=begin(s);
        for (auto it=cuts.rbegin(); it!=cuts.rend(); ++it)
            if (it->possible(s) && energy(s,*it)<et+margin-1e-5) return false;
        return true;
    }
};

// Full enumeration of canonical, nested competitors for shortlisted clamps.
// Walk left to right. The first reserved right endpoint bounds the next pair.
// An interrupted proof (large multiloop, clock limit) never earns the margin.
struct Separation {
    Bank& bank;
    const std::string& s;
    cegar_lns::Search& x;
    double limit;
    Ids pt;
    std::vector<short> one;
    int nodes=0;

    bool visit(int i) {
        if (++nodes>180000 || (!(nodes%256) && x.done())) return false;
        int n=int(s.size());
        while (i<n && pt[i]>=0) ++i;
        if (i==n) {
            if (pt==bank.target) return true;
            double e;
            if (bank.fast) {
                Vienna1Engine::pt0_to_pt1(pt,one);
                e=.01*(bank.v1?bank.h.v1.energy_pt_cc(s,one.data(),bank.a.data(),bank.b.data())
                              :bank.h.v2.energy_pt_cc(s,one.data(),bank.a.data(),bank.b.data()));
            } else {
                Rival r(bank.target,pt,nullptr);
                e=bank.energy(s,r);
            }
            if (e>=limit-1e-5) return true;
            bank.add(pt);
            return false;
        }
        if (!visit(i+1)) return false;
        for (int j=i+1; j<n && pt[j]<0; ++j) {
            if (j-i<4 || !is_canonical(s[i],s[j])) continue;
            pt[i]=j; pt[j]=i;
            if (!visit(i+1)) return false;
            pt[i]=pt[j]=-1;
        }
        return true;
    }
};

// Project a loop with its closing pairs into a fixed sequence scaffold.
// Keep small terminal hairpins intact. Cap distant branches just inside
// their closing pair, leaving the junction and both dangles explicit.
struct Fragment {
    std::string bases, shape;
    Ids pos, active;
    Fragment(cegar_lns::Search& x,int focus,int root) {
        const auto& g=x.g;
        int right=g.pt0[root];
        auto cap=[&](const char* s,const char* t) {
            bases+=s; shape+=t;
            pos.resize(bases.size(),-1);
        };
        auto real=[&](int i) {
            pos.push_back(i);
            bases+='A';
            shape+=x.p.states[0].target[i];
            int id=x.index[i];
            if (x.units[id].i==i && x.units[id].size>1) active.push_back(id);
        };
        cap("GC","((");
        if (root && g.pt0[root-1]<0) real(root-1);
        for (int i=root; i<=right; ++i) {
            real(i);
            int j=g.pt0[i];
            if (j<=i || (i<=focus && j>=focus)) continue;
            if (j-i<=7 && g.children[i+1].empty()) continue;
            cap("GCGAAAGC","((....))");
            real(j);
            i=j;
        }
        if (right+1<g.n && g.pt0[right+1]<0) real(right+1);
        cap("GC","))");
    }
    void load(const std::string& s) {
        for (int i=0; i<int(pos.size()); ++i) if (pos[i]>=0) bases[i]=s[pos[i]];
    }
};

struct Designer {
    cegar_lns::Search x;
    Bank full;
    double start;
    Ids parent, movable;
    bool stalled=false;
    std::map<std::string,Bank> fragments;
    Bank& bank(const std::string& shape) {
        auto [it,fresh]=fragments.try_emplace(shape,x.hub,full.v1,pair_table(shape));
        if (fresh) it->second.prime();
        return it->second;
    }
    Designer(const Puzzle& p,const TargetGraph& g,EngineHub& hub,double deadline,
             std::atomic<bool>& stop,SolveOutcome& out,uint64_t seed)
        : x(p,g,hub,deadline,stop,out,seed),full(hub,p.folder=="Vienna",g.pt0,&p.states[0]),
          start(now_sec()),parent(p.n,-1) {
        for (int i=0;i<p.n;++i) for (int c:g.children[i+1]) parent[c]=i;
        for (int i=0;i<int(x.units.size());++i) if (x.units[i].size>1) movable.push_back(i);
    }
    void progress(const char* name) {
        auto& o=x.out;
        emit_wasm_progress(o.evals,o.seq.empty()?x.p.n:o.bp,o.gap,start,name,o.seq,o.solved);
    }
    void judge(const std::string& s,const char* name) {
        if (x.done() || !x.legal(s) || !x.seen.insert(s).second) return;
        if (x.seen.size()>50000) x.seen.clear();
        record(s,name,x.hub.evaluate(x.p,s,true));
    }
    void record(const std::string& s,const char* name,const EvalResult& ev) {
        auto& o=x.out;
        ++o.evals;
        bool win=ev.solved && ev.bp==0;
        if (win || o.seq.empty() || ev.bp<o.bp || (ev.bp==o.bp && ev.gap<o.gap)) {
            o.solved=win; o.seq=s; o.bp=ev.bp; o.gap=ev.gap; o.stage=name; o.reasons=ev.reasons;
            progress(name);
        }
        if (win) { x.stop.store(true); return; }
        if (!ev.bp || int(ev.preds[0].size())!=x.p.n) return;
        State st;
        st.seq=s; st.pred=ev.preds[0]; st.pred_pt=pair_table(st.pred);
        st.bp=ev.bp; st.gap=ev.gap; st.et=ev.e_targets[0]; st.tviol=0;
        full.add(st.pred_pt);

        auto cost=[](const State& a){return a.gap+.20*a.bp;};
        auto it=x.elite.begin();
        while (it!=x.elite.end() && cost(*it)<cost(st)) ++it;
        x.elite.insert(it,std::move(st));
        if (x.elite.size()>24) x.elite.pop_back();
    }

    // With three classes and sum(delta)==0, a nonzero bounded delta
    // has exactly one positive and one negative entry. Enumerate every
    // compensating outside word, including the legal half-locked ones.
    template<class F>
    void balance(const std::string& s,Delta delta,const Ids& inside,F accept) {
        int inc=-1,dec=-1;
        for (int c=0;c<3;++c) {
            if (std::abs(delta[c])>1) return;
            if (delta[c]>0) inc=c;
            if (delta[c]<0) dec=c;
        }
        if (inc>=0 && x.quota.qb.has_pair_bounds) {
            std::string t=s;
            for (auto [i,j]:x.g.pairs_0) {
                if (x.done()) return;
                if (pair_kind(s[i],s[j])!=inc || std::find(inside.begin(),inside.end(),i)!=inside.end()) continue;
                const auto& u=x.units[x.index[i]];
                for (int k=0;k<u.size;++k) if (u.words[k].kind==dec) {
                    u.put(t,u.words[k]);
                    if (x.legal(t)) accept(t,true);
                }
                u.put(t,u.read(s));
            }
        }
        if (x.legal(s)) accept(s,false);
    }

    // Exact local folds separate the finite-domain search. Shortlist by
    // target energy and explicit deletion/slide tests before the expensive
    // all-structures test. Full-strand cuts are evaluated AFTER compensation.
    std::string clamp(const State& seed,int focus,int radius,bool bottom) {
        int root=focus;
        while (radius-- && parent[root]>=0) root=parent[root];
        Fragment f(x,focus,root);
        if (f.active.empty() || f.bases.size()>40) return seed.seq;
        // The inexpensive seed inequalities determine the initial
        // ordering. Repeated stalled passes push the full learned bank
        // into the enumeration itself to broaden the shortlist.
        Bank initial(x.hub,full.v1,pair_table(f.shape));
        initial.prime();
        auto& local=bank(f.shape);
        progress("mclamp_sub");
        std::shuffle(f.active.begin(),f.active.end(),x.rng);
        auto& ids=f.active;
        auto fi=std::find(ids.begin(),ids.end(),x.index[focus]);
        if (fi!=ids.end()) std::iter_swap(fi,ids.begin());
        if (ids.size()>9) ids.resize(9);
        std::reverse(ids.begin(),ids.end());
        std::string s=seed.seq, runs=s;
        std::vector<Unit> vars;
        for (int id:ids) {
            vars.push_back(x.units[id]);
            auto& u=vars.back();
            std::shuffle(u.words,u.words+u.size,x.rng);
            u.put(runs,{0,0,-1});
        }
        std::vector<Delta> lo(ids.size()+1),hi(ids.size()+1);
        for (int i=int(vars.size())-1;i>=0;--i) {
            lo[i]=lo[i+1]; hi[i]=hi[i+1];
            auto& u=vars[i];
            if (u.j<0) continue;
            int old=u.read(s).kind;
            for (int c=0;c<3;++c) {
                int can=0,must=1;
                for (int k=0;k<u.size;++k) {
                    can|=u.words[k].kind==c; must&=u.words[k].kind==c;
                }
                lo[i][c]+=must-(old==c); hi[i][c]+=can-(old==c);
            }
        }
        struct Pick { double cost; std::string seq; Delta delta; };
        std::vector<Pick> top;
        int budget=bottom?1600:4500;
        auto visit=[&](auto& self,int depth,Delta d)->void {
            if (--budget<0 || x.done()) return;
            for (int c=0;c<3;++c) if (d[c]+lo[depth][c]>1 || d[c]+hi[depth][c]<-1) return;
            if (depth==int(vars.size())) {
                if (s==seed.seq) return;
                f.load(s);
                double et;
                if (!(stalled?local:initial).passes(f.bases,.5,et)) return;
                double rank=et+.001*(x.rng()%380);
                if (top.size()==32 && rank>=top.back().cost) return;
                auto it=top.begin();
                while (it!=top.end() && it->cost<rank) ++it;
                top.insert(it,{rank,s,d});
                if (top.size()>32) top.pop_back();
                return;
            }
            auto& u=vars[depth];
            auto old=u.read(s);
            for (int k=0;k<u.size && budget>0;++k) {
                auto w=u.words[k];
                auto next=d;
                if (w.kind>=0) { --next[old.kind]; ++next[w.kind]; }
                u.put(s,w); u.put(runs,w);
                if (!x.quota.qb.has_consec || (consec_ok_at(runs,u.i,x.p.con.max_consec) &&
                      consec_ok_at(runs,u.j,x.p.con.max_consec))) self(self,depth+1,next);
            }
            u.put(s,old); u.put(runs,{0,0,-1});
        };
        visit(visit,0,{});
        std::string result=seed.seq;
        double best=1e30;
        int kept=0;
        for (auto& pick:top) {
            if (x.done() || kept>=5) break;
            f.load(pick.seq);
            double et,mfe;
            if (!local.passes(f.bases,.5,et)) continue;
            std::string pred;
            bool ok=full.v1?x.hub.v1.fold(f.bases,pred,mfe):x.hub.v2.fold(f.bases,pred,mfe);
            ++x.out.evals;
            if (!ok) continue;
            if (pred!=f.shape) { local.add(pair_table(pred)); continue; }
            Separation proof{local,f.bases,x,et+.5,Ids(f.bases.size(),-1),{}};
            if (!proof.visit(0)) continue;
            ++kept;
            balance(pick.seq,pick.delta,f.pos,[&](const std::string& candidate,bool donor) {
                if (x.done()) return;
                if (donor) progress("mclamp_donor");
                double te;
                bool survives=full.passes(candidate,0,te);
                if (survives) judge(candidate,donor?"mclamp_donor":"mclamp_sub");
                // Preserve an isolated clamp while the next parent or
                // the full-strand repair resolves outstanding conflicts.
                if (te<best) { best=te; result=candidate; }
            });
        }
        return result;
    }

    // Full-strand repair also explores ties: Vienna's chosen traceback is
    // decisive there. Score only the active working set during annealing,
    // then separate against the entire archive before an exact fold.
    struct Score { double value, worst; };
    Score score(const std::string& s,double weight) {
        double et=full.begin(s), worst=0, loss=0;
        int count=0;
        for (auto it=full.cuts.rbegin();it!=full.cuts.rend() && count<42;++it) {
            if (!it->possible(s)) continue;
            double d=et-full.energy(s,*it);
            worst=std::max(worst,d);
            loss+=std::max(0.,d+.08);
            ++count;
        }
        double exposed=0;
        for (int i:x.g.unpaired_0) exposed+=s[i]=='A'?0:s[i]=='G'?.30:.85;
        return {worst+.38*loss+weight*(et+.45*exposed),worst};
    }

    void redesign(std::string s,const Ids& fixed,int steps,double heat) {
        progress("mclamp_cegar");
        Ids choices;
        for (int id:movable)
            if (std::find(fixed.begin(),fixed.end(),id)==fixed.end()) choices.push_back(id);
        if (choices.empty()) return;
        double w=.025+.001*(x.rng()%120);
        Score cur=score(s,w);
        double temp=heat, cool=std::pow(.018/heat,1./steps);
        for (int z=0;z<steps && !x.done();++z) {
            temp*=cool;
            int id=choices[x.rng()%choices.size()];
            const auto& u=x.units[id];
            auto old=u.read(s),nw=u.words[x.rng()%u.size];
            if (old.a==nw.a && old.b==nw.b) continue;
            std::string t=s;
            u.put(t,nw);
            if (x.quota.qb.has_pair_bounds && old.kind!=nw.kind &&
                (x.rng()%2 || !x.legal(t))) {
                int k=x.rng()%choices.size();
                for (int a=0;a<int(choices.size());++a) {
                    const auto& v=x.units[choices[(a+k)%choices.size()]];
                    if (v.read(s).kind!=nw.kind) continue;
                    int shift=x.rng()%v.size;
                    bool found=false;
                    for (int b=0;b<v.size;++b) {
                        auto m=v.words[(shift+b)%v.size];
                        if (m.kind==old.kind) {v.put(t,m);found=true;break;}
                    }
                    if (found) break;
                }
            }
            if (!x.legal(t)) continue;
            auto trial=score(t,w);
            if (trial.value>cur.value && std::generate_canonical<double,32>(x.rng)>
                    std::exp((cur.value-trial.value)/temp)) continue;
            s.swap(t); cur=trial;
            if (cur.worst<1e-5 || z%113==0) {
                double et;
                if (full.passes(s,0,et) || z%113==0) {
                    judge(s,"mclamp_cegar");
                    cur=score(s,w);
                }
            }
        }
        judge(s,"mclamp_cegar");
    }

    // Direct fold-guided refinement on the complement of a clamp. This
    // avoids estimating the cost of a tie from the energy difference
    // when the traceback repeatedly selects a different structure.
    void refine(std::string s,const Ids& fixed,int steps) {
        if (x.done()) return;
        Ids free;
        for (int id:movable) if (std::find(fixed.begin(),fixed.end(),id)==fixed.end()) free.push_back(id);
        if (free.empty()) return;
        double cur=1e20;
        int focus=-1;
        for (int i=0;i<steps && !x.done();++i) {
            std::string t=s;
            int id=free[x.rng()%free.size()];
            if (focus>=0 && x.rng()%2) {
                int j=focus+int(x.rng()%5)-2;
                if (j>=0 && j<x.p.n && std::find(free.begin(),free.end(),x.index[j])!=free.end())
                    id=x.index[j];
            }
            const auto& u=x.units[id];
            u.put(t,u.words[x.rng()%u.size]);
            if (t==s || !x.legal(t)) continue;
            double temp=.37*(1.-double(i)/steps)+.025;
            double ceiling=cur-temp*std::log((1+x.rng()%100000)*1e-5);
            double et;
            if (!full.passes(t,-ceiling,et)) continue;
            auto ev=x.hub.evaluate(x.p,t,true);
            record(t,"mclamp_cegar",ev);
            if (x.done()) return;
            auto pt=pair_table(ev.preds[0]);
            double cost=ev.gap+.19*ev.bp;
            if (cost<=ceiling) {
                s.swap(t);cur=cost;
                int n=0;
                for (int j=0;j<x.p.n;++j) if (pt[j]!=x.g.pt0[j]) {
                    ++n;
                    if (x.rng()%n==0) focus=j;
                }
            }
        }
    }

    // For exposed lone pairs, also try the Python solver's open exterior
    // with a capped child. This is a separate, tie-permitting proposal
    // generator: only the full-strand judge can accept its tracebacks.
    void exposed(const State& st,int focus,int round) {
        const auto& pt=x.g.pt0;
        int j=pt[focus];
        const auto& kids=x.g.children[focus+1];
        if (kids.size()!=1) return;
        int a=kids[0],b=pt[a];
        if (j-focus-(b-a)>9) return;
        int l=focus-(focus>0 && pt[focus-1]<0);
        int r=j+(j+1<x.p.n && pt[j+1]<0);
        bool hp=b-a==5 && x.g.children[a+1].empty();
        std::string cap=stalled && (round/2)%2?"GACGAAAGUC":"CGAGAAAUCG";
        std::string middle=hp?"....":"(((....)))";
        std::string shape=std::string(focus-l,'.')+"("+std::string(a-focus-1,'.')+
            "("+middle+")"+std::string(j-b-1,'.')+")"+std::string(r-j,'.');
        auto& test=bank(shape);
        Ids ids,inside;
        for (int i=l;i<=r;++i) {
            if (i>a && i<b && !hp) continue;
            inside.push_back(i);
            if (pt[i]<0 || pt[i]>i) ids.push_back(x.index[i]);
        }
        Ids vars;
        for (int id:ids) {
            int i=x.units[id].i;
            if ((i<=a || i>=b) && x.units[id].size>1) vars.push_back(id);
        }
        std::shuffle(vars.begin(),vars.end(),x.rng);
        std::string s=st.seq;
        struct Patch { double key;std::string s;Delta delta; };
        std::vector<Patch> patches;
        int budget=12000;
        auto visit=[&](auto& self,int k,Delta d)->void {
            if (budget<=0 || x.done()) return;
            if (k==int(vars.size())) {
                --budget;
                for (int c:d) if (std::abs(c)>1) return;
                auto sub=s.substr(l,a-l+1)+(hp?s.substr(a+1,4):cap)+s.substr(b,r-b+1);
                double et,mfe;
                if (!test.passes(sub,round%3?.05:0.,et)) return;
                std::string pred;
                if (full.v1) x.hub.v1.fold(sub,pred,mfe);
                else x.hub.v2.fold(sub,pred,mfe);
                ++x.out.evals;
                if (pred!=shape) { test.add(pair_table(pred)); return; }
                double key=et+.001*(x.rng()%1600);
                patches.push_back({key,s,d});
                return;
            }
            auto u=x.units[vars[k]];
            auto old=u.read(s);
            std::shuffle(u.words,u.words+u.size,x.rng);
            for (int i=0;i<u.size && budget>0 && !x.done();++i) {
                auto w=u.words[i];
                auto next=d;
                if (w.kind>=0) {--next[old.kind]; ++next[w.kind];}
                u.put(s,w);
                self(self,k+1,next);
            }
            u.put(s,old);
        };
        for (auto loop:{"GAAA","UUCG","GCAA","GAGA","CUUG","GUAA","GGAA","GUGA","GAAG","UACG"}) {
            if (hp) {
                bool ok=true;
                for (int i=1;i<=4;++i) if (x.p.locked[a+i] && loop[i-1]!=s[a+i]) ok=false;
                if (!ok) continue;
                s.replace(a+1,4,loop);
            }
            visit(visit,0,{});
            if (!hp) break;
        }
        std::sort(patches.begin(),patches.end(),[](auto& u,auto& v){return u.key<v.key;});
        int kept=0;
        // In a multiloop the neighboring stem competes for the same
        // single dangle. Evaluate both branches together before pinning
        // one, and spend the redesign budget on distinct closing words.
        std::unordered_set<std::string> signatures;
        for (auto& patch:patches) {
            if (x.done() || kept>=3) break;
            std::string sig;
            for (int i:{focus,j,a,b,l,r}) sig+=patch.s[i];
            if (stalled && !signatures.insert(sig).second) continue;
            std::string next;
            double best=1e30;
            balance(patch.s,patch.delta,inside,[&](const std::string& t,bool donor) {
                if (x.done()) return;
                double e;
                if (full.passes(t,0,e)) judge(t,donor?"mclamp_donor":"mclamp_cegar");
                if (e<best) {best=e; next=t;}
            });
            if (next.empty() || x.done()) continue;
            ++kept;
            judge(next,"mclamp_cegar");
            if (stalled && parent[focus]>=0 && x.g.children[parent[focus]+1].size()>1) {
                for (int sibling:x.g.children[parent[focus]+1]) {
                    if (sibling==focus) continue;
                    auto& unit=x.units[x.index[sibling]];
                    for (int z=0;z<unit.size && !x.done();++z) {
                        auto v=next;
                        unit.put(v,unit.words[z]);
                        if (!x.legal(v)) continue;
                        double et;
                        if (full.passes(v,0,et)) judge(v,"mclamp_cegar");
                    }
                }
            }
            redesign(next,ids,1200,.68);
            if (stalled && round%4==2 && x.p.n<=140) refine(next,ids,480);
        }
    }

    // Re-evaluate the changed loop in its true exterior. Keep a diverse
    // set of successful repairs, fixing only the central words while
    // reoptimizing neighboring branches.
    void repair(const State& st,int focus,int round) {
        Ids ids;
        auto add=[&](int i) {
            if (i<0 || i>=x.p.n) return;
            int id=x.index[i];
            if (x.units[id].size>1 && std::find(ids.begin(),ids.end(),id)==ids.end()) ids.push_back(id);
        };
        int j=x.g.pt0[focus];
        for (int d:{0,-1,1}) { add(focus+d); add(j+d); }
        if (ids.empty()) return;
        Ids fixed=ids;
        if (round%2) for (int d:{-2,2}) { add(focus+d); add(j+d); }
        if (ids.size()>7) ids.resize(7);
        std::shuffle(ids.begin(),ids.end(),x.rng);
        Rival culprit(x.g.pt0,st.pred_pt,&x.p.states[0]);
        std::string s=st.seq, best;
        double low=1e30;
        Ids inside;
        for (int id:ids) inside.push_back(x.units[id].i);
        int budget=7000;
        auto visit=[&](auto& self,int k,Delta d)->void {
            if (x.done() || budget<=0) return;
            if (k==int(ids.size())) {
                --budget;
                if (s==st.seq) return;
                balance(s,d,inside,[&](const std::string& t,bool donor) {
                    double et=full.begin(t);
                    double gap=culprit.possible(t)?et-full.energy(t,culprit):-3.;
                    if (gap>1e-5 || (round%3 && gap>-1e-5)) return;
                    if (full.passes(t,0,et)) judge(t,donor?"mclamp_donor":"mclamp_cegar");
                    double rank=score(t,.18).value+.001*(x.rng()%850);
                    if (rank<low) { low=rank; best=t; }
                });
                return;
            }
            auto u=x.units[ids[k]];
            auto old=u.read(s);
            std::shuffle(u.words,u.words+u.size,x.rng);
            for (int i=0;i<u.size && budget>0 && !x.done();++i) {
                auto w=u.words[i];
                auto next=d;
                if (w.kind>=0) {--next[old.kind]; ++next[w.kind];}
                u.put(s,w);
                self(self,k+1,next);
            }
            u.put(s,old);
        };
        visit(visit,0,{});
        if (!best.empty() && !x.done()) redesign(best,fixed,1300,.5);
    }

    // Keep global folding and quota accounting, but restrict mutations to
    // the two arms, competing arcs and junction around the selected defect.
    void window(const State& st,int focus,int round) {
        Puzzle sub=x.p;
        sub.begin_seq=st.seq;
        sub.locked.assign(sub.n,true);
        int radius=4+4*(round%3);
        auto expose=[&](int pos) {
            for (int i=std::max(0,pos-radius);i<=std::min(sub.n-1,pos+radius);++i) {
                sub.locked[i]=x.p.locked[i];
                int j=x.g.pt0[i];
                if (j>=0) sub.locked[j]=x.p.locked[j];
            }
        };
        for (int i:{focus,x.g.pt0[focus]}) {
            expose(i);
            if (st.pred_pt[i]>=0) expose(st.pred_pt[i]);
        }
        int root=parent[focus];
        if (root>=0) {
            expose(root);
            for (int child:x.g.children[root+1]) expose(child);
        }
        for (const auto& stem:x.g.stems) {
            bool intact=true;
            for (auto [i,j]:stem.pairs) if (st.pred_pt[i]!=j) intact=false;
            if (intact) for (auto [i,j]:stem.pairs) sub.locked[i]=sub.locked[j]=true;
        }
        if (std::find(sub.locked.begin(),sub.locked.end(),false)==sub.locked.end()) return;
        sub.locks.resize(sub.n);
        for (int i=0;i<sub.n;++i) sub.locks[i]=sub.locked[i]?'x':'o';
        auto graph=TargetGraph::build(sub);
        SolveOutcome local;
        double now=now_sec();
        double end=std::min(x.deadline,now+std::min(.35,(x.deadline-now)*.25));
        cegar_lns::solve_motif_cegar(sub,graph,x.hub,end,x.stop,0,int(x.rng()&0x7fffffff),
                                     local,{st.seq},true);
        x.out.evals+=local.evals;
        if (!local.seq.empty() && local.seq!=st.seq && x.legal(local.seq))
            record(local.seq,"mclamp_locked",x.hub.evaluate(x.p,local.seq));
    }

    void run(const std::vector<std::string>& init,bool only) {
        for (auto& u:x.units) if (!u.size) return;
        if (x.p.con.min_pairs>int(x.g.pairs_0.size())) return;
        auto seed=[&](std::string s) {
            if (x.done() || int(s.size())!=x.p.n) return;
            if (!x.legal(s)) s=u1::repair_seed_to_feasible(s,x.ctx,0,x.rng,false);
            judge(s,"mclamp_sub");
        };
        for (auto& s:init) seed(s);
        if (x.done() || (only && x.elite.empty())) return;
        auto opening=[&](){
            seed(make_quota_opening(x.p,x.g,x.rng,x.rng()%8,
                 full.v1?x.hub.v1.stack_table:x.hub.v2.stack_table));
        };
        if (x.elite.empty()) {
            seed(x.p.begin_seq);
            for (int i=0;i<4 && !x.done();++i) opening();
        }
        if (x.done() || x.elite.empty() || movable.empty()) return;
        full.prime();
        if (init.empty() && x.p.n<=120) {
            State work=x.elite[0];
            for (auto it=x.g.pairs_0.rbegin();it!=x.g.pairs_0.rend() && !x.done();++it) {
                int i=it->first;
                if (x.g.pt0[i+1]==it->second-1 && work.pred_pt[i]==it->second) continue;
                work.seq=clamp(work,i,0,true);
            }
            if (!x.done()) redesign(work.seq,{},1800,.85);
        }
        for (int round=0;!x.done();++round) {
            stalled=now_sec()-start>.48*(x.deadline-start);
            if (!only && round%7==6) opening();
            if (x.done()) break;
            State st=x.elite[round%3?0:x.rng()%x.elite.size()];
            Ids missing;
            for (auto [i,j]:x.g.pairs_0) if (st.pred_pt[i]!=j) missing.push_back(i);
            if (missing.empty()) {
                for (auto [i,j]:x.g.pairs_0) for (int k:{i-1,i+1,j-1,j+1})
                    if (k>=0 && k<x.p.n && st.pred_pt[k]!=x.g.pt0[k]) missing.push_back(i);
            }
            if (missing.empty()) for (auto [i,j]:x.g.pairs_0) missing.push_back(i);
            if (missing.empty()) return;
            int i=missing[x.rng()%missing.size()];
            if (x.p.n>120 || round%4==3) window(st,i,round);
            if (x.done()) break;
            auto patched=clamp(st,i,round%4,false);
            if (x.done()) break;
            if (x.p.n>120) {
                judge(patched,"mclamp_window");
                continue;
            }
            if (round%2==0) exposed(st,i,round);
            if (stalled && round%5==3 && x.p.n<=140) refine(st.seq,{},900);
            if (st.bp<=6) repair(st,i,round);
            if (!x.done()) redesign(patched,{},1100,round%3?.38:1.1);
        }
    }
};

inline void solve_motif_clamp(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,
                              double deadline,std::atomic<bool>& stop_flag,
                              int worker_id,int seed,SolveOutcome& out,
                              const std::vector<std::string>& init_seqs={},bool polish_only=false) {
    if (out.solved || stop_flag.load() || now_sec()>=deadline || !pz.valid || pz.n<=0 || pz.n>400 ||
        pz.states.size()!=1 || pz.states[0].has_pk || pz.con.req_pseudoknot ||
        (pz.folder!="Vienna" && pz.folder!="Vienna2") || !hub.supports(pz) ||
        (pz.folder=="Vienna2" && pz.states[0].uses_loop_site() && !hub.v2.site_available)) return;
    Designer d(pz,g,hub,deadline,stop_flag,out,uint64_t(seed)+1000003ULL*worker_id);
    d.run(init_seqs,polish_only);
}

} // namespace rnanvil::motif_clamp
