#pragma once

#include "solver_hairpin_grow.hpp"
#include "solver_switch_r6.hpp"

namespace rnanvil::long_splice {
using std::string;
using std::vector;
using Ids = vector<int>;
using hairpin_grow::Counts;
using hairpin_grow::pairs;
using Seeds = vector<string>;

// Negative slots index a synthetic hairpin. Only real positions can be
// written back to the parent, charged against quotas, or reported as defects.
struct Fragment {
    Ids pos;
    string target;
    static void cap(Ids& v) {
        for (int j=1;j<=10;++j) v.push_back(-j);
    }
    static string extract(const Ids& v,const string& s,const char* insert) {
        string a;
        a.reserve(v.size());
        for (int x:v) a+=x<0?insert[-1-x]:s[x];
        return a;
    }
    Fragment(Ids v,const string& t):pos(std::move(v)),target(extract(pos,t,"(((....)))")) {}
    string sequence(const string& s) const {return extract(pos,s,"GCGGAAACGC");}

    // Translate the four 1-based site indices only if the whole loop survives.
    LoopSite site(const StateSpec& st) const {
        if (!st.uses_loop_site() || !has_site(st.target_pt,st.loop)) return {};
        Ids loc;
        for (int i:st.site_raw) {
            auto it=std::find(pos.begin(),pos.end(),i);
            if (it==pos.end()) return {};
            loc.push_back(int(it-pos.begin()));
        }
        return parse_site_loop(loc);
    }
};

struct Vienna {
    EngineHub& h;
    bool v1;
    double energy(const string& s,const string& t) {
        return v1?h.v1.energy(s,t):h.v2.energy(s,t);
    }
    bool fold(const string& s,string& pred,double& e,LoopSite a={},int bonus=0) {
        if (a.valid)
            return v1?h.v1.fold_site(s,a.i,a.p,a.j,a.q,bonus,pred,e)
                     :h.v2.fold_site(s,a.i,a.p,a.j,a.q,bonus,pred,e);
        return v1?h.v1.fold(s,pred,e):h.v2.fold(s,pred,e);
    }
};

// Shared single-state assignment. A unit is a pair's left index or a dot.
// Reserving against all remaining lock domains also handles half-locked GU.
struct Single {
    const Puzzle& p;
    const TargetGraph& g;
    const Ids& pt;
    EngineHub& hub;
    double start,deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    QuotaBounds q;
    vector<Ids> domain;
    Ids mask,units,paired;
    vector<double> need,donor;

    Single(const Puzzle& puzzle,const TargetGraph& graph,EngineHub& engines,
           double end,std::atomic<bool>& flag,SolveOutcome& result,uint64_t stream)
        :p(puzzle),g(graph),pt(g.pt0),hub(engines),start(now_sec()),deadline(end),
         stop(flag),out(result),rng(stream),q(u1::ExactQuota::build(p,g).qb),
         domain(p.n),mask(p.n) {
        build_pair_leverage(p,g,need,donor);
        for (auto [i,j]:g.pairs_0) {
            for (int w=0;w<6;++w) if ((!p.locked[i] || p.begin_seq[i]==pairs[w][0]) &&
                                      (!p.locked[j] || p.begin_seq[j]==pairs[w][1])) {
                domain[i].push_back(w);
                mask[i]|=1<<(w/2);
            }
            if (domain[i].size()>1) {units.push_back(i);paired.push_back(i);}
        }
        for (int i:g.unpaired_0) if (!p.locked[i]) {
            units.push_back(i);
            domain[i]={0,1,2,3};
        }
    }
    bool done() const {return stop.load() || now_sec()>=deadline;}
    double random() {return std::generate_canonical<double,53>(rng);}
    int pick(const Ids& v) {return v[rng()%v.size()];}
    int unit(int x) const {return pt[x]>=0?std::min(x,pt[x]):x;}
    int kind(const string& s,int i) const {return pair_kind(s[i],s[pt[i]]);}
    void set(string& s,int i,int w) const {
        if (pt[i]<0) s[i]=code_base(w);
        else {s[i]=pairs[w][0];s[pt[i]]=pairs[w][1];}
    }
    bool legal(const string& s) const {
        if (int(s.size())!=p.n) return false;
        for (int i=0;i<p.n;++i) {
            if (base_code(s[i])<0 || (p.locked[i] && p.begin_seq[i]!=s[i])) return false;
            if (pt[i]>i && kind(s,i)<0) return false;
        }
        return !constraint_violation_count(p,s,pt);
    }
    void progress(const char* phase) {
        emit_wasm_progress(out.evals,out.seq.empty()?p.n:out.bp,out.gap,start,phase,out.seq,out.solved);
    }
    EvalResult evaluate(const string& s,const char* phase) {
        auto ev=hub.evaluate(p,s,true);
        ++out.evals;
        bool solved=ev.solved && ev.bp==0;
        if (solved || out.seq.empty() || std::tie(ev.bp,ev.gap)<std::tie(out.bp,out.gap)) {
            out.solved=solved; out.seq=s; out.bp=ev.bp; out.gap=ev.gap;
            out.stage=phase;out.reasons=ev.reasons;
            if (solved) stop.store(true);
            progress(phase);
        }
        return ev;
    }
    string allocate(bool knot) {
        hairpin_grow::Capacity left;
        vector<std::pair<double,int>> order;
        for (auto [i,j]:g.pairs_0) {
            if (!mask[i]) return {};
            left.add(mask[i]);
            auto& stem=g.stems[g.pair_to_stem[i]].pairs;
            double priority=need[i]-.19*donor[i]+.8*random();
            if (knot && stem[(stem.size()-1)/2].first==i) priority+=3;
            if (!knot && j-i==4) priority+=2;
            order.emplace_back(-priority,i);
        }
        if (!left.fits({},q)) return {};
        std::sort(order.begin(),order.end());
        for (int trial=0;trial<32 && !done();++trial) {
            auto room=left;
            Counts used{};
            string s=p.begin_seq;
            for (int i:g.unpaired_0) if (!p.locked[i]) s[i]=q.has_consec?code_base(rng()%4):'A';
            for (auto [priority,i]:order) {
                room.add(mask[i],-1);
                // Alternate GC-rich clamps and softer arms on unconstrained knots.
                Ids pref={0,1,2};
                if (priority>-.95 && random()<(knot?.75:.36)) std::swap(pref[0],pref[1]);
                for (int k:pref) if (mask[i]&(1<<k)) {
                    ++used[k];
                    if (room.fits(used,q)) {
                        int w=2*k;
                        if (domain[i].size()==6) w+=rng()%2;
                        else for (int a:domain[i]) if (a/2==k) w=a;
                        set(s,i,w);
                        break;
                    }
                    --used[k];
                }
            }
            if (q.has_consec) for (int pass=0;pass<5;++pass) {
                for (int i:units) {
                    if (consec_ok_at(s,i,p.con.max_consec) &&
                        (pt[i]<0 || consec_ok_at(s,pt[i],p.con.max_consec))) continue;
                    int w=pick(domain[i]);
                    if (pt[i]<0 || w/2==kind(s,i)) set(s,i,w);
                }
            }
            if (legal(s)) return s;
            if (!q.has_consec) break;
        }
        return {};
    }
    // Transfer the displaced class to a compatible donor. When the budget
    // has slack, a single edit can suffice. Donors are local during assembly.
    bool edit(string& s,int i,const Ids& donors,bool exchange=false) {
        if (domain[i].size()<2) return false;
        int w=pick(domain[i]);
        if (pt[i]<0) {set(s,i,w);return true;}
        int a=kind(s,i),b=w/2;
        if (a!=b && (exchange || q.has_pair_bounds)) {
            int n=int(donors.size());
            int offset=n?rng()%n:0;
            for (int d=0;d<n;++d) {
                int j=donors[(offset+d)%n];
                if (j==i || pt[j]<0 || !(mask[j]&(1<<a)) || kind(s,j)!=b) continue;
                int v=2*a+rng()%2;
                if (domain[j].size()<6) for (int u:domain[j]) if (u/2==a) v=u;
                set(s,j,v);
                break;
            }
        }
        set(s,i,w);
        return true;
    }
};

struct CutSplice : Single {
    using Single::Single;
    Vienna engine{hub,p.folder=="Vienna"};
    struct Cut : Fragment {
        Ids active,local_pt;
        LoopSite loop;
        Cut(Ids v,const CutSplice& d):Fragment(std::move(v),d.p.states[0].target) {
            for (int x:pos) if (x>=0 && d.domain[x].size()>1) active.push_back(x);
            loop=site(d.p.states[0]);
            local_pt=pair_table(target);
        }
    };
    vector<Cut> cuts;
    Ids owner=Ids(p.n,-1);
    // Tabulate exact nearest-neighbor increments by subtracting the
    // inner hairpin. A stack can straddle a cut. In that case rejoin its
    // two arms with both distal closing pairs held fixed.
    double link[6][6]={};
    void stack_costs() {
        for (int b=0;b<6;++b) {
            string inner=string(1,pairs[b][0])+"AAAA"+pairs[b][1];
            double base=engine.energy(inner,"(....)");
            for (int a=0;a<6;++a) {
                string outer=pairs[a][0]+inner+pairs[a][1];
                link[a][b]=engine.energy(outer,"((....))")-base;
            }
        }
    }
    void orient_stacks(string& s,bool splice) {
        for (auto& stem:g.stems) {
            auto& arm=stem.pairs;
            int n=int(arm.size());
            if (n<2 || (splice && owner[arm.front().first]==owner[arm.back().first])) continue;
            vector<std::array<int,6>> back(n);
            std::array<double,6> prev{};
            for (int j=0;j<n;++j) {
                int i=arm[j].first;
                std::array<double,6> next;
                next.fill(1e20);
                for (int w:domain[i]) {
                    if (kind(s,i)!=w/2) continue;
                    if (splice && (!j || j==n-1) && s[i]!=pairs[w][0]) continue;
                    if (!j) {next[w]=random()*.24;continue;}
                    for (int a=0;a<6;++a) if (prev[a]<1e20) {
                        double v=prev[a]+link[a][w]+random()*.52;
                        if (v<next[w]) {next[w]=v;back[j][w]=a;}
                    }
                }
                prev=next;
            }
            int w=int(std::min_element(prev.begin(),prev.end())-prev.begin());
            string t=s;
            for (int j=n-1;j>=0;--j) {
                set(t,arm[j].first,w);
                if (j) w=back[j][w];
            }
            if (!q.has_consec || check_consec_ok(t,p.con.max_consec)) s.swap(t);
        }
    }
    void emit(Ids v) {
        bool real=false;
        for (int x:v) if (x>=0) {owner[x]=int(cuts.size());real=true;}
        if (real) cuts.emplace_back(std::move(v),*this);
    }

    // Postorder tree contraction. Each pending child is a balanced string
    // of at most 80 slots. Replace the largest child first, preserving the
    // actual junction and its dangles. Split very wide faces between arms.
    void split() {
        vector<Ids> pending(p.n);
        for (int i=p.n-1;i>=-1;--i) {
            if (i>=0 && pt[i]<=i) continue;
            int end=i<0?p.n:pt[i], size=i<0?0:2;
            auto& kids=g.children[i+1];
            int last=i+1;
            for (int a:kids) {size+=a-last+int(pending[a].size());last=pt[a]+1;}
            size+=end-last;
            while (size>80 && !kids.empty()) {
                int a=*std::max_element(kids.begin(),kids.end(),[&](int x,int y){
                    return pending[x].size()<pending[y].size();
                });
                if (pending[a].size()<=10) break;
                size-=int(pending[a].size())-10;
                emit(std::move(pending[a]));
                pending[a].clear();
                Fragment::cap(pending[a]);
            }
            Ids face;
            int limit=i<0?80:78;
            for (int x=i+1;x<end;) {
                int n=pt[x]>x?int(pending[x].size()):1;
                if (int(face.size())+n>limit) {emit(std::move(face));face.clear();}
                if (pt[x]>x) {
                    face.insert(face.end(),pending[x].begin(),pending[x].end());
                    pending[x].clear();
                    x=pt[x]+1;
                } else face.push_back(x++);
            }
            if (i<0) emit(std::move(face));
            else {
                // Keep a legal turn even when an enormous loop was split.
                if (face.size()<3) Fragment::cap(face);
                face.insert(face.begin(),i);face.push_back(end);
                pending[i]=std::move(face);
            }
        }
    }
    struct Trace {
        double cost=1e30;
        Ids hot;
        int bp=0;
    };
    // Charge for repeated arm words across domains, where coalescence
    // creates a longer alternative duplex. Ignore the intended partner.
    double repeats(const Cut& c,const string& s) const {
        double cost=0;
        for (int i:c.active) if (pt[i]>i && i+4<p.n && pt[i+4]==pt[i]-4) {
            auto at=s.find(s.data()+i,0,5);
            if (at!=size_t(i) || s.find(s.data()+i,i+1,5)!=string::npos) cost+=.13;
        }
        return cost;
    }
    Trace local(const Cut& c,const string& s) {
        string a=c.sequence(s),pred;
        double e=0;
        int bonus=c.loop.valid?p.states[0].bonus_pos:0;
        if (!engine.fold(a,pred,e,c.loop,bonus)) return {};
        ++out.evals;
        auto obs=pair_table(pred);
        auto& t=c.local_pt;
        Trace r;
        r.bp=bp_distance(t,obs);
        double et=engine.energy(a,c.target)-.01*bonus;
        r.cost=std::max(0.,et-e)+.10*r.bp+.09*et+repeats(c,s);
        for (int x=0;x<int(t.size());++x) if (obs[x]!=t[x]) {
            for (int u=std::max(0,x-1);u<=std::min(x+1,int(t.size())-1);++u) {
                int a=c.pos[u];
                if (a>=0 && domain[unit(a)].size()>1) r.hot.push_back(unit(a));
            }
        }
        return r;
    }
    string design(const Cut& c,string s,double until,bool revisit) {
        if (c.active.empty() || done()) return s;
        Trace cur=local(c,s),best=cur;
        string saved=s;
        for (int it=0;it<1200 && !done() && now_sec()<until;++it) {
            if (!best.bp && it>(revisit?75:40)) break;
            string t=s;
            for (int n=random()<.24?2:1;n>0;--n) {
                int i=pick(!cur.hot.empty() && random()<.78?cur.hot:c.active);
                edit(t,i,c.active);
            }
            if (t==s || !legal(t)) continue;
            auto r=local(c,t);
            double temp=.05+.53*std::exp(-(it%250)*.018);
            if (r.cost<cur.cost || random()<std::exp((cur.cost-r.cost)/temp)) {
                cur=std::move(r);s.swap(t);
                if ((!cur.bp && best.bp) || (bool(cur.bp)==bool(best.bp) && cur.cost<best.cost)) {
                    best=cur;saved=s;
                }
            }
            if (it%250==249) {cur=best;s=saved;}
        }
        return saved;
    }

    // Keep the best variant for each local GC/AU/GU budget. To open a
    // higher-GC budget borrow a clamp from another cut, subject to another
    // traceback on the donor. The donor and recipient are committed together.
    void assemble(int id,string& s,double until) {
        auto& c=cuts[id];
        if (c.active.empty() || done()) return;
        auto base=design(c,s,now_sec()+.65*(until-now_sec()),false);
        for (int x:c.pos) if (x>=0) s[x]=base[x];
        auto initial=local(c,s);
        if (!initial.bp || initial.hot.empty()) return;
        std::map<Counts,std::pair<double,string>> pool;
        for (int trial=0;trial<36 && !done() && now_sec()<until;++trial) {
            int i=pick(initial.hot);
            if (pt[i]<0 || !(mask[i]&1) || !kind(s,i)) continue;
            int a=kind(s,i);
            Ids supply;
            for (int j:paired) if (owner[j]!=id && !kind(s,j) && (mask[j]&(1<<a)))
                supply.push_back(j);
            if (supply.empty()) break;
            int j=pick(supply);
            auto& other=cuts[owner[j]];
            auto t=s;
            for (int x:{i,j}) {
                Ids words;
                for (int w:domain[x]) if (w/2==(x==i?0:a)) words.push_back(w);
                set(t,x,pick(words));
            }
            if (!legal(t)) continue;
            auto before=local(other,s),after=local(other,t);
            if (!before.bp && after.bp) continue;
            t=design(c,t,std::min(until,now_sec()+.025),true);
            auto rec=local(c,t);
            double cost=rec.cost+std::max(0.,after.cost-before.cost);
            Counts budget{};
            for (int x:c.pos) if (x>=0 && pt[x]>x) ++budget[kind(t,x)];
            auto& slot=pool[budget];
            if (slot.second.empty() || cost<slot.first) slot={cost,t};
            if (!rec.bp && cost<initial.cost) break;
        }
        for (auto& entry:pool) if (entry.second.first<initial.cost) {
            initial.cost=entry.second.first;
            s=std::move(entry.second.second);
        }
    }

    // The seeds may miss a quota even if every target pair is canonical.
    // Spend the least target stability per unit of quota debt removed.
    string normalize(string s) {
        if (int(s.size())!=p.n) return {};
        for (int i=0;i<p.n;++i) {
            if (p.locked[i]) s[i]=p.begin_seq[i];
            if (base_code(s[i])<0) return {};
        }
        for (auto [i,j]:g.pairs_0) if (kind(s,i)<0) {
            if (!mask[i]) return {};
            set(s,i,pick(domain[i]));
        }
        Counts counts{};
        count_pairs(s,pt,counts[0],counts[1],counts[2]);
        while (q.pair_viol(counts.data()) && !done()) {
            string best;
            double low=1e30;
            for (int i:paired) for (int w:domain[i]) {
                int a=kind(s,i),b=w/2;
                if (a==b || counts[a]<=q.lo[a] || counts[b]>=q.hi[b] ||
                    (counts[a]<=q.hi[a] && counts[b]>=q.lo[b])) continue;
                string t=s;set(t,i,w);
                double cost=engine.energy(t,p.states[0].target)+.42*random();
                if (cost<low) {best=t;low=cost;}
            }
            if (best.empty()) return {};
            s=best;count_pairs(s,pt,counts[0],counts[1],counts[2]);
        }
        return legal(s)?s:string();
    }
    struct Record {
        string s;
        Ids pred;
        double cost=1e30;
    };
    std::deque<sw_r6::Fold> rivals;
    void remember(const Ids& f) {
        auto shape=brackets_from_pt(f);
        if (std::any_of(rivals.begin(),rivals.end(),[&](auto& r){return r.shape==shape;})) return;
        rivals.emplace_front(p,g,f);
        if (rivals.size()>48) rivals.pop_back();
    }
    std::unordered_set<string> seen;
    Record probe(const string& s,const char* phase) {
        auto ev=evaluate(s,phase);
        auto pred=pair_table(ev.preds[0]);
        seen.insert(s);
        if (ev.bp) {
            // A small local deletion remains a threat even after mutations
            // break an unrelated extra pair in the same traceback.
            Ids stack{p.n};
            std::map<int,Ids> faces;
            for (int i=0;i<p.n;++i) {
                if (pt[i]!=pred[i]) faces[stack.back()].push_back(i);
                else if (pt[i]>i) stack.push_back(i);
                else if (pt[i]>=0) stack.pop_back();
            }
            if (faces.size()>1) for (auto& face:faces) {
                auto t=pt;
                for (int i:face.second) t[i]=pred[i];
                remember(t);
            }
            remember(pred);
        }
        return {s,std::move(pred),ev.gap+.055*std::sqrt(ev.bp)+.009*ev.bp};
    }
    sw_r6::Fold target{p,g,pt};
    vector<short> enc,enc1;
    double screen(const string& s) {
        bool fast=engine.v1?hub.v1.has_energy_pt():hub.v2.has_energy_pt();
        if (fast) Vienna1Engine::encode_seq(s,enc,enc1);
        auto energy=[&](sw_r6::Fold& f) {
            if (!fast) return engine.energy(s,f.shape)-f.bonus[0];
            int e=engine.v1?hub.v1.energy_pt_cc(s,f.pt.data(),enc.data(),enc1.data()):
                            hub.v2.energy_pt_cc(s,f.pt.data(),enc.data(),enc1.data());
            return .01*e-f.bonus[0];
        };
        double et=energy(target),gap=-.6,total=0;
        for (auto& f:rivals) if (f.possible(s)) {
            double d=et-energy(f);
            gap=std::max(gap,d); total+=std::max(0.,d+.2);
        }
        return gap+.08*total+.08*et;
    }
    void repair(Record cur,double until) {
        progress("cs_repair");
        Record best=cur;
        vector<Record> archive{cur};
        for (int step=0;!done() && now_sec()<until;++step) {
            if (step && random()<.62) cur=archive[int(std::pow(random(),2.5)*archive.size())];
            Ids hot,affected;
            vector<bool> marked(p.n);
            for (int x=0;x<p.n;++x) if (pt[x]!=cur.pred[x]) {
                affected.push_back(owner[x]);
                for (int a=std::max(0,x-2);a<=std::min(x+2,p.n-1);++a) {
                    int i=unit(a);
                    if (!marked[i] && domain[i].size()>1) {hot.push_back(i);marked[i]=true;}
                }
            }
            if (affected.empty() || units.empty()) return;
            if (hot.empty()) hot=units;
            std::shuffle(hot.begin(),hot.end(),rng);
            if (hot.size()>36) hot.resize(36);
            vector<std::pair<double,string>> pool;
            std::unordered_set<string> tried;
            auto offer=[&](string s) {
                if (done() || now_sec()>=until || seen.count(s) || !tried.insert(s).second || !legal(s)) return;
                int hd=0;
                for (int i=0;i<p.n;++i) hd+=s[i]!=cur.s[i];
                double rank=screen(s)+random()*.24+.065*hd;
                pool.emplace_back(rank,std::move(s));
            };
            // Reopen the misfolded domain, retaining all unrelated branches.
            if (step%5==2) {
                int id=pick(affected);
                auto& c=cuts[id];
                string t=cur.s;
                for (int i:hot) if (owner[i]==id && rng()%2)
                    edit(t,i,c.active);
                if (!legal(t)) t=cur.s;
                offer(design(c,t,std::min(until,now_sec()+.045),true));
            }
            for (int i:hot) for (int w:domain[i]) {
                if (done() || now_sec()>=until) return;
                string t=cur.s;set(t,i,w);
                if (t==cur.s) continue;
                offer(t);
                if (pt[i]<0 || w/2==kind(cur.s,i)) continue;
                // Explicit external donors, including both orientations of
                // the displaced pair. Prefer deep, correctly folded stacks.
                vector<std::pair<double,int>> donors;
                for (int j:paired) if (kind(cur.s,j)==w/2 && (mask[j]&(1<<kind(cur.s,i)))) {
                    double merit=donor[j]+(owner[i]!=owner[j])+(cur.pred[j]==pt[j])+random()*5;
                    donors.emplace_back(-merit,j);
                }
                int limit=std::min(int(donors.size()),hot.size()>12?3:10);
                std::partial_sort(donors.begin(),donors.begin()+limit,donors.end());
                for (int k=0;k<limit;++k) {
                    int j=donors[k].second;
                    for (int v:domain[j]) if (v/2==kind(cur.s,i)) {
                        auto z=t;set(z,j,v);offer(std::move(z));
                    }
                }
            }
            // Compensating changes at a mismatch and its adjacent stack.
            for (int n=0;n<100 && !done();++n) {
                string t=cur.s;
                for (int k=0;k<2+n%3;++k) edit(t,pick(hot),paired);
                offer(std::move(t));
            }
            if (pool.empty()) return;
            std::sort(pool.begin(),pool.end());
            Record next;
            for (int a=0;a<std::min(3,int(pool.size())) && !done() && now_sec()<until;++a) {
                auto r=probe(pool[a].second,"cs_repair");
                auto pos=std::lower_bound(archive.begin(),archive.end(),r,
                    [](auto& a,auto& b){return a.cost<b.cost;});
                archive.insert(pos,r);
                if (archive.size()>12) archive.pop_back();
                if (r.cost<next.cost) next=std::move(r);
                if (next.cost<cur.cost) break;
            }
            if (next.cost<best.cost) best=next;
            if (next.cost<cur.cost || random()<std::exp((cur.cost-next.cost)/.35)) cur=next;
            if (step%11==10) cur=best;
        }
    }
    void run(const Seeds& seeds,bool only) {
        split();
        Record best;
        for (auto& seed:seeds) {
            if (done()) return;
            auto s=normalize(seed);
            if (s.empty() || done()) continue;
            auto r=probe(s,"cs_repair");
            if (r.cost<best.cost) best=std::move(r);
        }
        if (!best.s.empty() && !done())
            repair(best,only?deadline:start+.60*(deadline-start));
        if (only || done()) return;
        stack_costs();
        while (!done()) {
            progress("cs_cut");
            string s=allocate(false);
            if (s.empty()) return;
            orient_stacks(s,false);
            double until=now_sec()+.32*(deadline-now_sec());
            for (int k=0;k<int(cuts.size()) && !done();++k) {
                double end=now_sec()+(until-now_sec())/(cuts.size()-k);
                assemble(k,s,end);
            }
            if (done() || !legal(s)) return;
            progress("cs_splice");
            auto r=probe(s,"cs_splice");
            orient_stacks(s,true);
            if (!done() && !seen.count(s)) {
                auto joined=probe(s,"cs_splice");
                if (joined.cost<r.cost) r=std::move(joined);
            }
            if (done() || units.empty()) return;
            if (r.cost<best.cost) best=r;
            repair(r,now_sec()+.75*(deadline-now_sec()));
            if (deadline-now_sec()<1 && !done()) {repair(best,deadline);return;}
        }
    }
};

inline void solve_cut_splice(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,
                             double deadline,std::atomic<bool>& stop_flag,int worker_id,int seed,
                             SolveOutcome& out,const Seeds& init_seqs={},bool polish_only=false) {
    if (stop_flag.load() || out.solved || now_sec()>=deadline || !pz.valid || pz.n<120 ||
        pz.states.size()!=1 || pz.states[0].has_pk ||
        (pz.states[0].type!="single" && pz.states[0].type!="aptamer") ||
        (pz.folder!="Vienna" && pz.folder!="Vienna2") || !hub.supports(pz) ||
        (pz.folder=="Vienna2" && pz.states[0].uses_loop_site() && !hub.v2.site_available)) return;
    CutSplice(pz,g,hub,deadline,stop_flag,out,uint64_t(seed)+1000003ULL*worker_id).run(init_seqs,polish_only);
}

// FragmentDesigner shares the switch component enumerator, bonus vectors,
// face-patch rival bank and certified whole-strand probe with R6.
struct FragmentDesigner : sw_r6::Designer {
    using Designer::Designer;
    Vienna engine{hub,v1};
    struct Term {
        int state;
        Ids pos;
        string shape;
        bool enclosed;
        std::unordered_map<string,int> cache;
    };
    struct Defect {
        double cost=0;
        Ids hot;
    };
    struct Window : Fragment {
        int state;
        double weight;
        LoopSite site_loop;
        bool enclosed;
        Ids ids;
        std::unordered_map<string,Defect> cache;
        Window(Ids v,const StateSpec& st,int k,double w,bool pin)
            :Fragment(std::move(v),st.target),state(k),weight(w),site_loop(site(st)),enclosed(pin) {}
    };
    vector<Term> terms;
    vector<Window> windows;
    vector<Ids> by_term=vector<Ids>(p.n),by_window=vector<Ids>(p.n);
    int cap_cost[4][4]={};
    size_t cached=0;

    // A child contributes its actual closing pair around AAAA. Its own
    // term removes that hairpin, so the sum includes each loop exactly once.
    int value(Term& t,const string& s) {
        string key=Fragment::extract(t.pos,s,"A");
        auto it=t.cache.find(key);
        if (it!=t.cache.end()) return it->second;
        int e=int(std::lround(100*engine.energy(key,t.shape)));
        if (t.enclosed) e-=cap_cost[base_code(key.front())][base_code(key.back())];
        if (cached<65000) {t.cache.emplace(std::move(key),e);++cached;}
        return e;
    }
    void add(Ids v,int k,double weight,bool pin) {
        if (v.size()>100) return;
        Window w(std::move(v),p.states[k],k,weight,pin);
        for (int i:w.pos) if (i>=0 && comps[g.node_to_comp[i]].is_free) w.ids.push_back(g.node_to_comp[i]);
        if (w.ids.empty()) return;
        for (int x:w.pos) if (x>=0) by_window[x].push_back(int(windows.size()));
        windows.push_back(std::move(w));
    }
    void duplex(int k,int i,int a,double weight) {
        auto& t=p.states[k].target_pt;
        if (a<=i || a-i+t[i]-t[a]>84) return;
        Ids v;
        for (int x=i;x<=a;++x) v.push_back(x);
        Fragment::cap(v);
        for (int x=t[a];x<=t[i];++x) v.push_back(x);
        add(std::move(v),k,weight,true);
    }
    void build() {
        for (auto w:pairs) {
            string s=string(1,w[0])+"AAAA"+w[1];
            cap_cost[base_code(w[0])][base_code(w[1])]=int(std::lround(100*engine.energy(s,"(....)")));
        }
        for (int k:req) {
            auto& t=p.states[k].target_pt;
            Ids child(p.n,-1),parent(p.n,-1);
            for (int i=-1;i<p.n && !done();++i) {
                if (i>=0 && t[i]<=i) continue;
                int j=i<0?p.n:t[i];
                Ids v,kids;
                if (i>=0) v.push_back(i);
                for (int x=i+1;x<j;++x) {
                    v.push_back(x);
                    if (t[x]>x) {
                        kids.push_back(x);
                        v.insert(v.end(),4,-1);
                        x=t[x];v.push_back(x);
                    }
                }
                if (i>=0) v.push_back(j);
                for (int x:v) if (x>=0) by_term[x].push_back(int(terms.size()));
                terms.push_back({k,v,Fragment::extract(v,p.states[k].target,"."),i>=0,{}});
                if (i>=0 && kids.size()==1) {
                    child[i]=kids[0];parent[kids[0]]=i;
                } else if (kids.size()>=2) {
                    Ids pos;
                    int start=std::max(i,0);
                    for (int a:kids) {
                        int b=a;
                        while (b-a<3 && t[b+1]==t[b]-1) ++b;
                        for (int x=start;x<=b;++x) pos.push_back(x);
                        Fragment::cap(pos);
                        start=t[b];
                    }
                    for (int x=start;x<=std::min(j,p.n-1);++x) pos.push_back(x);
                    add(std::move(pos),k,1,i>=0);
                } else if (i>=0 && kids.empty() && j-i<28) add(v,k,.6,true);
            }
            // Runs of isolated pairs stop at an uninterrupted stack. Include
            // short overlapping probes and the real flanks of one-base bulges.
            for (int i=0;i<p.n;++i) if (parent[i]<0 && t[i]>i) {
                int first=i;
                for (int x=i;x>=0;x=child[x]) {
                    int a=child[x];
                    if (a<0 || (a==x+1 && t[a]==t[x]-1)) {
                        if (x!=first) duplex(k,first,x,1);
                        first=a;
                        continue;
                    }
                    if (x!=first || child[a]>=0) duplex(k,x,a,.75);
                    if (child[a]>=0 && t[child[a]]<t[a]-1) duplex(k,x,child[a],.4);
                    if (a-x+t[x]-t[a]==3) {
                        int u=x,b=a;
                        while (x-u<2 && parent[u]==u-1 && u>0 && t[u-1]==t[u]+1) --u;
                        while (b-a<5 && child[b]==b+1 && t[b+1]==t[b]-1) ++b;
                        if (u!=x || b!=a) duplex(k,u,b,.85);
                    }
                }
            }
        }
    }

    Defect fragment(Window& w,const string& s) {
        auto key=w.sequence(s);
        auto it=w.cache.find(key);
        if (it!=w.cache.end()) return it->second;
        string strand=key,target=w.target,pred;
        int off=0,bonus=0;
        auto a=w.site_loop;
        if (a.valid) {
            off=3;strand="GCG"+key+"CGC";target="((("+target+")))";
            a.i+=off;a.p+=off;a.j+=off;a.q+=off;
            bonus=p.states[w.state].bonus_pos;
        } else if (w.enclosed && (v1 || hub.v2.site_available)) {
            // Synthetic exterior bulge pins the actual boundary. Its bonus
            // cancels when measuring the gap against this window's target.
            off=2;strand="GA"+key+"C";target="(."+target+")";
            int n=int(strand.size());
            a={1,3,n,n-1,true,true};bonus=10000;
        }
        double e=0;
        if (!engine.fold(strand,pred,e,a,bonus)) return {1000,{}};
        ++out.evals;
        Defect d;
        if (pred.compare(off,key.size(),w.target)!=0) {
            auto obs=pair_table(pred),t=pair_table(target);
            int bp=bp_distance(t,obs);
            d.cost=w.weight*(std::max(0.,engine.energy(strand,target)-.01*bonus-e)+.23*bp+.45);
            for (int x=0;x<int(key.size());++x) if (t[x+off]!=obs[x+off] && w.pos[x]>=0) {
                int id=g.node_to_comp[w.pos[x]];
                if (comps[id].is_free) d.hot.push_back(id);
            }
        }
        if (cached<65000) {w.cache.emplace(std::move(key),d);++cached;}
        return d;
    }
    double balance(const Ids& e) const {
        double cost=0;
        for (int k:req) for (int l:req) if (l!=k)
            cost+=std::max(0.,.01*(e[k]-e[l])-targets[k].bonus[k]+targets[l].bonus[k]+.7);
        return cost;
    }
    int pick(const Ids& v) {return v[rng()%v.size()];}
    void change(string& t,int id) {
        if (!loops.empty() && rng()%10==0) {
            auto& l=loops[rng()%loops.size()];
            if (!l.words.empty()) {motif(t,l);return;}
        }
        auto moves=comps[id].neighbors(word(t,id),rng);
        if (!moves.empty()) put(t,id,moves[rng()%moves.size()]);
    }

    // Extend the most constrained overlapping duplexes first. Each beam
    // member is a legal whole assignment so two states cannot silently
    // disagree on a shared position. Only newly exposed components vary.
    string beam(string s,double until) {
        vector<std::pair<int,int>> order;
        for (int i=0;i<int(windows.size());++i) {
            auto& w=windows[i];
            if (w.weight!=1 || !w.enclosed) continue;
            int locks=0,shared=0;
            for (int x:w.pos) if (x>=0) {
                locks+=p.locked[x];
                shared+=g.union_adj[x].size()>1;
            }
            if (locks>=5 && shared>=2) order.emplace_back(int(w.ids.size())-locks,i);
        }
        std::sort(order.begin(),order.end());
        using Entry=std::pair<double,string>;
        vector<Entry> frontier{{0,s}};
        vector<bool> used(comps.size());
        for (auto [priority,i]:order) {
            auto& w=windows[i];
            vector<Entry> next;
            std::unordered_set<string> tried;
            for (auto& a:frontier) for (int trial=0;trial<24;++trial) {
                if (done() || now_sec()>=until) return frontier.front().second;
                auto t=a.second;
                if (trial) for (int id:w.ids) if (!used[id] && rng()%2) put(t,id,comps[id].sample(rng));
                if (!tried.insert(t).second || !valid(t)) continue;
                next.emplace_back(a.first+fragment(w,t).cost,t);
            }
            if (next.empty()) break;
            std::sort(next.begin(),next.end());
            if (next.size()>32) next.resize(32);
            frontier.swap(next);
            for (int id:w.ids) used[id]=true;
        }
        return frontier.front().second;
    }

    // Count complementary five-mers outside the union. For an edit only
    // count registers incident to changed bases, once per register.
    double spurious(const string& s,const Ids& changed) const {
        constexpr double weights[]={1.,.72,.48};
        double value=0;
        for (int x:changed) for (int a=std::max(0,x-4);a<=x && a+4<p.n;++a)
            for (int b=0;b+4<p.n;++b) {
                if (std::abs(a-b)<8) continue;
                double w=1;
                for (int k=0;k<5;++k) {
                    int i=a+k,j=b+4-k;
                    int kind=pair_kind(s[i],s[j]);
                    auto& adj=g.union_adj[i];
                    if (kind<0 || std::find(adj.begin(),adj.end(),j)!=adj.end() ||
                        (i<x && std::binary_search(changed.begin(),changed.end(),i)) ||
                        (j<x && std::binary_search(changed.begin(),changed.end(),j))) {
                        w=0;break;
                    }
                    w*=weights[kind];
                }
                value+=w;
            }
        return value;
    }

    // Stitch by editing shared union components. Refund the old affected
    // penalties, then charge new nonnegative terms up to one Metropolis draw.
    string stitch(string s,double until,int steps,bool suppress=false) {
        Ids es(p.states.size());
        vector<Defect> defects;
        for (auto& t:terms) es[t.state]+=value(t,s);
        double cost=0;
        for (auto& w:windows) {
            if (done() || now_sec()>=until) return s;
            defects.push_back(fragment(w,s));cost+=defects.back().cost;
        }
        auto sum=[](const Ids& e){return .01*std::accumulate(e.begin(),e.end(),0);};
        int excess=0;
        for (int i=0;i<p.n;++i) if (g.union_adj[i].empty() && s[i]!='A') ++excess;
        double penalty=0;
        auto score=[&](){
            if (suppress) return penalty+2.5*sum(es)+2*balance(es);
            return cost+.03*sum(es)+.4*balance(es)+.04*excess;
        };
        double low=score();
        string best=s;
        for (int it=0;it<steps && !done() && now_sec()<until;++it) {
            double f=double(it)/steps;
            int id=pick(free);
            if (cost>.001 && random()<.68) {
                Ids bad;
                for (int i=0;i<int(defects.size());++i) if (defects[i].cost>0) bad.push_back(i);
                if (!bad.empty()) {
                    int i=pick(bad);
                    id=pick(!defects[i].hot.empty() && rng()%2?defects[i].hot:windows[i].ids);
                }
            }
            auto t=s;
            change(t,id);
            if (random()<.12) change(t,pick(free));
            if (t==s || !valid(t)) continue;
            std::set<int> ts,ws;
            Ids changed;
            int nx=excess;
            for (int i=0;i<p.n;++i) if (s[i]!=t[i]) {
                changed.push_back(i);
                ts.insert(by_term[i].begin(),by_term[i].end());
                ws.insert(by_window[i].begin(),by_window[i].end());
                if (g.union_adj[i].empty()) nx+=(s[i]=='A')-(t[i]=='A');
            }
            Ids ne=es;
            for (int k:ts) {
                auto& term=terms[k];
                ne[term.state]+=value(term,t)-value(term,s);
            }
            double budget=-.57*std::pow(.06,f)*std::log(1-random())
                -.11*std::pow(.3,f)*(sum(ne)-sum(es))-.05*(nx-excess)
                -(.01+.5*std::pow(f,6))*(balance(ne)-balance(es));
            double diff=0;
            if (suppress) {
                diff=spurious(t,changed)-spurious(s,changed);
                double change=diff+2.5*(sum(ne)-sum(es))+2*(balance(ne)-balance(es));
                if (change>-.35*std::pow(.08,f)*std::log(1-random())) continue;
                budget=1e-8;
            }
            double delta=0;
            for (int i:ws) delta-=defects[i].cost;
            vector<std::pair<int,Defect>> fresh;
            for (int i:ws) {
                if (delta>budget || done()) break;
                fresh.emplace_back(i,fragment(windows[i],t));
                if (suppress && fresh.back().second.cost>defects[i].cost) {delta=1;break;}
                delta+=fresh.back().second.cost;
            }
            if (delta>budget || done()) continue;
            for (auto& a:fresh) defects[a.first]=std::move(a.second);
            es.swap(ne);s.swap(t);cost+=delta;excess=nx;
            penalty+=diff;
            if (score()<low) {best=s;low=score();}
        }
        return best;
    }
    void walk(sw_r6::Record cur,int steps) {
        progress("fsw_repair");
        for (int step=0;step<steps && !done();++step) {
            int k=req.front();
            for (int a:req) if (cur.ev.state_bps[a]>cur.ev.state_bps[k]) k=a;
            Ids ids=conflict(cur,k);
            if (ids.empty()) ids=free;
            vector<std::pair<double,string>> pool;
            std::unordered_set<string> tried;
            for (int n=0;n<160 && !done();++n) {
                string s=cur.seq;
                int id=pick(random()<.72?ids:free);
                change(s,id);
                if (random()<.32) change(s,pick(ids));
                if (s==cur.seq || seen.count(s) || !tried.insert(s).second || !valid(s)) continue;
                pool.emplace_back(estimate(s,.035,.055).cost+random()*.3,std::move(s));
            }
            if (pool.empty()) break;
            std::sort(pool.begin(),pool.end());
            pool.resize(std::min<size_t>(pool.size(),7));
            for (auto& trial:pool) for (auto& w:windows) if (w.weight>=.8 && !done())
                trial.first+=1.4*fragment(w,trial.second).cost;
            std::sort(pool.begin(),pool.end());
            for (int i=0;i<std::min(2,int(pool.size())) && !done();++i) probe(pool[i].second,&cur);
            if (!frontier.empty()) {cur=frontier.top();frontier.pop();}
            else cur=elite.front();
        }
    }
    void solve(const Seeds& seeds,bool only) {
        if (!setup()) return;
        progress("fsw_frag");
        for (auto s:seeds) if (!done() && repair(s)) probe(s);
        if (done() || (only && elite.empty())) return;
        build();
        for (int round=0;!done();++round) {
            progress("fsw_frag");
            auto s=elite.empty() || (!only && round%3==2)?opening():elite[rng()%elite.size()].seq;
            if (!repair(s)) {
                if (round>8 && elite.empty()) return;
                continue;
            }
            probe(s);
            if (done() || free.empty()) return;
            if (!round && !only) s=beam(s,now_sec()+.12*(deadline-now_sec()));
            s=stitch(s,now_sec()+.36*(deadline-now_sec()),round?2000:8000);
            progress("fsw_stitch");
            probe(s);
            if (!done()) {
                s=stitch(s,now_sec()+.12*(deadline-now_sec()),round?500:2400,true);
                probe(s);
            }
            if (done() || elite.empty()) return;
            if (elite.size()>1) probe(crossover(elite.front(),elite.back()));
            walk(elite.front(),round?70:140);
        }
    }
};

inline void solve_fragment_switch(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,
                                  double deadline,std::atomic<bool>& stop_flag,int worker_id,int seed,
                                  SolveOutcome& out,const Seeds& init_seqs={},bool polish_only=false) {
    if (stop_flag.load() || out.solved || now_sec()>=deadline || !pz.valid || pz.states.size()<2 ||
        pz.con.req_pseudoknot || (pz.folder!="Vienna" && pz.folder!="Vienna2") || !hub.supports(pz)) return;
    FragmentDesigner(pz,g,hub,deadline,stop_flag,out,uint64_t(seed)+1000003ULL*worker_id).solve(init_seqs,polish_only);
}

#ifndef RNANVIL_WASM_V2
struct Knot : Single {
    using Single::Single;
    vector<Ids> neighbors=vector<Ids>(g.stems.size()),regions;
    EternaFoldParams::PFWS<double> pf;
    vector<std::tuple<int,int,double>> post;
    std::unordered_set<string> seen;
    static constexpr double theta=.15;

    bool decompose() {
        // TargetGraph has already parsed every bracket alphabet into pt.
        int n=int(g.stems.size());
        for (int h=0;h<n;++h) {
            auto [i,j]=g.stems[h].pairs.front();
            for (int b=h+1;b<n;++b) {
                auto [a,z]=g.stems[b].pairs.front();
                if (i<a && a<j && j<z) {
                    neighbors[b].push_back(h);
                    neighbors[h].push_back(b);
                }
            }
        }
        vector<bool> used(n);
        for (int h=0;h<n;++h) if (!used[h] && !neighbors[h].empty()) {
            Ids group{h};
            used[h]=true;
            int lo=p.n,hi=0;
            for (size_t x=0;x<group.size();++x) {
                auto [i,j]=g.stems[group[x]].pairs.front();
                lo=std::min(lo,i);hi=std::max(hi,j);
                for (int b:neighbors[group[x]]) if (!used[b]) {used[b]=true;group.push_back(b);}
            }
            for (int b=h-1;b>=0;--b) if (!used[b] && neighbors[b].empty()) {
                auto [i,j]=g.stems[b].pairs.front();
                if (i<lo && j>hi) {group.push_back(b);used[b]=true;break;}
            }
            regions.push_back(std::move(group));
        }
        return !regions.empty();
    }
    // Compare the stack support of opposing helices. The closing mismatch
    // depends on the real crossing loop. Penalize alternative stacked
    // registers between arms more strongly than single compatible bases.
    double margin(const string& s,const Ids& group) const {
        auto& ef=hub.ef;
        auto code=[&](int i){return base_code(s[i]);};
        auto stack=[&](int i,int j){return ef.stack[code(i)][code(j)][code(i+1)][code(j-1)];};
        double total=0,weakest=1e30,competition=0;
        for (int h:group) {
            auto& helix=g.stems[h].pairs;
            double score=0;
            for (auto [i,j]:helix) {
                score+=ef.bp[code(i)][code(j)];
                if (pt[i+1]==j-1) score+=stack(i,j);
                else score+=ef.hc[code(i)][code(j)]+ef.mm[code(i)][code(j)][code(i+1)][code(j-1)];
                for (int b:neighbors[h]) if (h<b) for (auto [a,z]:g.stems[b].pairs)
                    for (int x:{i,j}) for (int y:{a,z}) {
                        int u=std::min(x,y),v=std::max(x,y);
                        if (v-u<4 || !is_canonical(s[u],s[v])) continue;
                        competition+=.05;
                        if (v-u>=6 && is_canonical(s[u+1],s[v-1]))
                            competition+=.37+.28*std::max(0.,stack(u,v));
                    }
            }
            total+=score;
            if (!neighbors[h].empty()) weakest=std::min(weakest,score);
        }
        return total+.78*weakest-competition;
    }
    string orient() {
        string s=allocate(true);
        if (s.empty()) return {};
        for (auto& group:regions) {
            for (int pass=0;pass<2;++pass) {
                std::shuffle(group.begin(),group.end(),rng);
                for (int h:group) {
                    auto& helix=g.stems[h].pairs;
                    string best=s;
                    double high=margin(s,group);
                    int trials=1<<std::min(6,int(helix.size()));
                    for (int m=0;m<trials && !done();++m) {
                        string t=s;
                        int d=0;
                        for (auto [i,j]:helix) {
                            bool flip=helix.size()>6?(rng()%2):((m>>d)&1);
                            ++d;
                            if (flip && !p.locked[i] && !p.locked[j]) std::swap(t[i],t[j]);
                        }
                        if (t==s || !legal(t)) continue;
                        double v=margin(t,group)+.16*random();
                        if (v>high) {high=v;best=t;}
                    }
                    s=best;
                    if (done()) return {};
                }
            }
        }
        return s;
    }
    struct Point {
        string s;
        double loss=1e30;
        Ids focus;
    };
    Point best;
    // RNAnvil v1.2's BPP entry is posteriors_impl. The workspace is
    // reused, and all one-based hits are mapped back before targeting edits.
    Point measure(const string& s,const char* phase) {
        if (done() || !legal(s) || !seen.insert(s).second) return {};
        if (seen.size()>40000) seen.clear();
        hub.ef.posteriors_impl<double>(s,post,pf);
        ++out.evals;
        auto pred=threshknot_pt(post,p.n,theta,3,2);
        int bp=bp_distance(pt,pred);
        vector<double> prob(p.n);
        for (auto [i,j,v]:post) if (pt[i-1]==j-1) prob[i-1]=prob[j-1]=v;
        Point r{s,.085*bp,{}};
        auto mark=[&](int x) {
            if (x>=0 && x<p.n && domain[unit(x)].size()>1) r.focus.push_back(unit(x));
        };
        for (int h=0;h<int(g.stems.size());++h) {
            double sum=0,peak=0;
            for (auto [i,j]:g.stems[h].pairs) {
                double d=std::max(0.,.18-prob[i])+.035*std::max(0.,std::log(theta/(.0001+prob[i])));
                sum+=d;peak=std::max(peak,d);
                if (pred[i]!=j || prob[i]<.17) {
                    mark(i);mark(i);mark(i-1);mark(i+1);mark(j-1);mark(j+1);
                }
            }
            r.loss+=neighbors[h].empty()?sum:1.5*(peak+sum/g.stems[h].pairs.size());
        }
        for (auto [x,y,v]:post) {
            int i=x-1,j=y-1;
            if (pt[i]==j || v<.13) continue;
            r.loss+=.35*std::max(0.,v-.145)+.74*std::max(0.,v-std::max({theta,prob[i],prob[j]})+.018);
            if (pred[i]==j || v>=theta) {mark(i);mark(j);}
        }
        if (bp==0 || out.seq.empty() || bp<out.bp) evaluate(s,phase);
        if (r.loss<best.loss) best=r;
        return r;
    }
    void polish(Point cur) {
        progress("pko_polish");
        auto ids=cur.focus.empty()?units:cur.focus;
        std::sort(ids.begin(),ids.end());
        ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        std::shuffle(ids.begin(),ids.end(),rng);
        auto test=[&](const string& s) {
            auto r=measure(s,"pko_polish");
            if (r.loss<cur.loss) cur=std::move(r);
        };
        for (int i:ids) for (int w:domain[i]) {
            if (done()) return;
            auto s=cur.s;set(s,i,w);test(s);
        }
        for (int i:ids) if (pt[i]>=0) for (int j:paired) {
            if (done()) return;
            int a=kind(cur.s,i),b=kind(cur.s,j);
            if (a==b) continue;
            for (int v:domain[i]) if (v/2==b) for (int w:domain[j]) if (w/2==a) {
                auto s=cur.s;set(s,i,v);set(s,j,w);test(s);
            }
        }
        for (int n=0;n<96 && !done();++n) {
            auto s=cur.s;
            int i=pick(ids),j=pick(units);
            set(s,i,pick(domain[i]));set(s,j,pick(domain[j]));
            test(s);
        }
    }
    void run(const Seeds& init,bool only) {
        if (!decompose()) return;
        for (auto& s:init) if (!done()) measure(s,"pko_orient");
        if (only && best.s.empty()) return;
        for (int restart=0;!done();++restart) {
            Point cur;
            if (!best.s.empty() && (only || restart%3==0)) cur=best;
            else {
                progress("pko_orient");
                auto s=orient();
                if (s.empty()) return;
                cur=measure(s,"pko_orient");
                if (cur.s.empty()) cur=best;
            }
            if (units.empty() || cur.s.empty() || done()) return;
            progress("pko_bpp");
            Point leader=cur;
            for (int it=0;it<440 && !done();++it) {
                string t=cur.s;
                int edits=random()<.28?2:1;
                while (edits--) {
                    int i=pick(!cur.focus.empty() && random()<.67?cur.focus:units);
                    edit(t,i,paired,random()<.18);
                }
                if (t==cur.s) continue;
                auto r=measure(t,"pko_bpp");
                if (r.s.empty()) continue;
                if (r.loss<leader.loss) leader=r;
                double temp=.23*std::exp(-.009*it);
                if (r.loss<cur.loss || random()<std::exp((cur.loss-r.loss)/temp)) cur=std::move(r);
            }
            if (!done()) polish(restart%2?best:leader);
        }
    }
};
#endif

inline void solve_pk_orient(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,
                            double deadline,std::atomic<bool>& stop_flag,int worker_id,int seed,
                            SolveOutcome& out,const Seeds& init_seqs={},bool polish_only=false) {
#ifndef RNANVIL_WASM_V2
    if (stop_flag.load() || out.solved || now_sec()>=deadline || !pz.valid || pz.states.size()!=1 ||
        pz.folder!="EternaFoldThreshknot" || pz.states[0].type=="single" || !hub.supports(pz)) return;
    Knot(pz,g,hub,deadline,stop_flag,out,uint64_t(seed)+1000003ULL*worker_id).run(init_seqs,polish_only);
#else
    (void)pz;(void)g;(void)hub;(void)deadline;(void)stop_flag;(void)worker_id;
    (void)seed;(void)out;(void)init_seqs;(void)polish_only;
#endif
}

} // namespace rnanvil::long_splice
