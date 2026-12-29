#pragma once
#include "solver_mfe.hpp"
#include <array>
#include <list>
#include <map>
#include <numeric>
#include <unordered_map>

// Shared single-state primitives for the three quota searches. Units are
// indexed by their left endpoint (or the base itself for unpaired sites).
namespace rnanvil::vquota {
using std::string;
using std::vector;
using Mask = vector<unsigned char>;
using Counts = std::array<int,3>;
inline constexpr const char* letters[] = {"GC","CG","AU","UA","GU","UG"};
inline int distance(const string& a, const string& b) {
    int d=0;
    for (size_t i=0;i<a.size();++i) d+=a[i]!=b[i];
    return d;
}
inline bool supported(const Puzzle& p, EngineHub& h, bool ef=false) {
    return p.valid && p.n>0 && p.states.size()==1 && !p.states[0].has_pk &&
        p.is_state_required(0) && h.supports(p) &&
        (p.folder=="Vienna" || p.folder=="Vienna2" ||
         (ef && (p.folder=="EternaFold" || p.folder=="LinearFoldE")));
}
struct Point {
    string s, pred;
    vector<int> pt;
    int bp=1000000;
    double gap=1e9;
    double cost(double w=.025) const { return gap+w*bp; }
};
struct Structure {
    string st;
    vector<int> pt;
    vector<short> table;
    vector<std::pair<int,int>> extras;
    vector<int> deps;
    std::unordered_map<string,double> cache;
    double bonus;
    bool fixed;
    Structure(const Puzzle& p,const TargetGraph& g,const string& shape,bool permanent):
        st(shape),pt(pair_table(st)),bonus(state_bonus_mag(pt,p.states[0])),fixed(permanent) {
        Vienna1Engine::pt0_to_pt1(pt,table);
        for (int i=0;i<p.n;++i)
            if (pt[i]>i && pt[i]!=g.pt0[i]) extras.emplace_back(i,pt[i]);
    }
};

// For each loop retain all directly exposed bases and both endpoints of
// each incident helix. Treat a whole junction as one factor (dangles=1).
using Loops = std::map<int,vector<int>>;
inline Loops loops(const vector<int>& pt) {
    Loops result;
    int n=pt.size();
    for (int i=-1;i<n;++i) {
        if (i>=0 && pt[i]<=i) continue;
        auto& a=result[i];
        if (i>=0) a={i,pt[i]};
        for (int k=i+1;k<(i<0?n:pt[i]);++k) {
            a.push_back(k);
            if (pt[k]>k) { a.push_back(pt[k]); k=pt[k]; }
        }
    }
    return result;
}
struct Context {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    double start=now_sec(), end;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    u1::ExactQuota quota;
    QuotaBounds qb;
    vector<vector<int>> domain;
    vector<int> units, pairs, singles;
    vector<double> need, donor, sensitivity;
    vector<LoopMotif> motifs;
    Structure target;
    Loops factors;
    std::list<Structure> bank;
    size_t capacity=96;
    bool cacheMargins=false;
    std::unordered_set<string> seen;
    vector<short> S,S1;
    vector<int> efX,efT;
    EternaFoldParams::ViterbiWS ws;

    Context(const Puzzle& p,const TargetGraph& g,EngineHub& h,double deadline,
            std::atomic<bool>& stop,int worker,int seed,SolveOutcome& out):
        p(p),g(g),hub(h),end(deadline),stop(stop),out(out),
        rng(uint64_t(seed)+17ULL*worker),quota(u1::ExactQuota::build(p,g)),qb(quota.qb),
        domain(p.n),sensitivity(p.n),motifs(build_loop_motifs(p,g)),
        target(p,g,p.states[0].target,true),factors(loops(g.pt0)) {
        build_pair_leverage(p,g,need,donor);
        for (int i=0;i<p.n;++i) {
            int j=g.pt0[i];
            if (j>=0 && j<i) continue;
            for (int c=0;c<(j<0?4:6);++c) {
                char a=j<0?"ACGU"[c]:letters[c][0];
                if (p.locked[i] && p.begin_seq[i]!=a) continue;
                if (j>=0 && p.locked[j] && p.begin_seq[j]!=letters[c][1]) continue;
                domain[i].push_back(c);
            }
            if (domain[i].size()>1) {
                units.push_back(i);
                (j<0?singles:pairs).push_back(i);
            }
        }
    }
    bool done() const { return stop.load() || now_sec()>=end; }
    double rand01() { return std::generate_canonical<double,53>(rng); }
    template<class T> const T& pick(const vector<T>& v) { return v[rng()%v.size()]; }
    int left(int i) const { return g.pt0[i]<0?i:std::min(i,g.pt0[i]); }
    int code(const string& s,int i) const {
        int j=g.pt0[i];
        if (j<0) return base_code(s[i]);
        int k=pair_kind(s[i],s[j]);
        return k<0?-1:2*k+(s[i]!=letters[2*k][0]);
    }
    bool put(string& s,int i,int c) const {
        if (std::find(domain[i].begin(),domain[i].end(),c)==domain[i].end()) return false;
        int j=g.pt0[i];
        if (j<0) s[i]="ACGU"[c];
        else { s[i]=letters[c][0]; s[j]=letters[c][1]; }
        return true;
    }
    Counts counts(const string& s) const {
        Counts c{};
        count_pairs(s,g.pt0,c[0],c[1],c[2]);
        return c;
    }
    bool canonical(const string& s) const {
        if (s.size()!=size_t(p.n) || s.find_first_not_of("ACGU")!=string::npos) return false;
        for (int i=0;i<p.n;++i) if (p.locked[i] && p.begin_seq[i]!=s[i]) return false;
        return all_target_pairs_canonical(s,g.pairs_0);
    }
    bool legal(const string& s) const {
        return canonical(s) && !qb.pair_viol(counts(s).data()) && quota.consec_ok(p,s);
    }
    Mask neighborhood(const Point& x,int radius=2) const {
        Mask m(p.n);
        for (int i=0;i<p.n;++i) if (x.pt[i]!=g.pt0[i])
            for (int j=std::max(0,i-radius);j<=std::min(p.n-1,i+radius);++j)
                m[left(j)]=1;
        return m;
    }
    void protect_edits(Mask& m,const string& base,const string& s) const {
        for (int i=0;i<p.n;++i) if (s[i]!=base[i]) m[left(i)]=1;
    }

    // Greedy surplus -> deficit transfers. With a requested histogram, even
    // moves inside slack must be balanced. A failed projection is discarded.
    bool balance(string& s,const Mask& protect,const Counts* exact=nullptr) {
        Counts c=counts(s);
        auto violation=[&](Counts a) {
            if (!exact) return qb.pair_viol(a.data());
            int v=0;
            for (int k=0;k<3;++k) v+=std::abs(a[k]-(*exact)[k]);
            return v;
        };
        int v=violation(c);
        while (v && !done()) {
            double best=1e9;
            int pos=-1, choice=-1;
            for (int i:pairs) if (!protect[i]) {
                int old=code(s,i)/2;
                for (int b:domain[i]) {
                    int k=b/2;
                    if (old==k) continue;
                    Counts nc=c;
                    --nc[old]; ++nc[k];
                    int nv=violation(nc);
                    if (nv>=v) continue;
                    double score=100*nv+2*sensitivity[i]+need[i]+rand01()*1.35;
                    // Prefer interior GU and preserve strong stacks.
                    if (k==2 || old==0) score-=.22*donor[i];
                    int j=g.pt0[i];
                    auto table=p.folder=="Vienna"?hub.v1.stack_table:hub.v2.stack_table;
                    if (i>0 && g.pt0[i-1]==j+1)
                        score+=.003*(table[code(s,i-1)][b]-table[code(s,i-1)][code(s,i)]);
                    if (i+1<j-1 && g.pt0[i+1]==j-1)
                        score+=.003*(table[b][code(s,i+1)]-table[code(s,i)][code(s,i+1)]);
                    if (score<best) { best=score; pos=i; choice=b; }
                }
            }
            if (pos<0) return false;
            --c[code(s,pos)/2]; ++c[choice/2];
            put(s,pos,choice);
            v=violation(c);
        }
        return !v;
    }
    bool project(string& s,Mask protect,const Counts* exact=nullptr) {
        if (!canonical(s) || !balance(s,protect,exact)) return false;
        if (!qb.has_consec) return true;
        // Break a run by a free base, pair flip or donor-backed spacer.
        for (int pass=0;pass<p.n && !done();++pass) {
            int v;
            if (check_consec_ok(s,p.con.max_consec,&v)) return true;
            int a=0,b=0;
            for (;a<p.n;a=b) {
                b=a+1;
                while (b<p.n && s[b]==s[a]) ++b;
                int lim=p.con.max_consec[base_code(s[a])];
                if (lim && b-a>=lim) break;
            }
            string best;
            double score=1e9;
            for (int t=a;t<b;++t) {
                int i=left(t);
                if (protect[i]) continue;
                for (int c:domain[i]) {
                    string y=s;
                    put(y,i,c);
                    if (y[t]==s[t]) continue;
                    bool change=g.pt0[i]>=0 && c/2!=code(s,i)/2;
                    if (change) {
                        auto m=protect; m[i]=1;
                        if (!balance(y,m,exact)) continue;
                    }
                    int nv;
                    check_consec_ok(y,p.con.max_consec,&nv);
                    double z=100*nv+(g.pt0[i]<0?0:change && c/2!=1?3:1)+rand01();
                    if (nv<v && z<score) { score=z; best=y; }
                }
            }
            if (best.empty()) return false;
            s=best;
        }
        return quota.consec_ok(p,s);
    }
    bool prepare(string& s) {
        if (s.size()!=size_t(p.n) || s.find_first_not_of("ACGU")!=string::npos) return false;
        for (int i=0;i<p.n;++i) if (p.locked[i]) s[i]=p.begin_seq[i];
        for (auto [i,j]:g.pairs_0) if (!is_canonical(s[i],s[j])) {
            if (domain[i].empty()) return false;
            put(s,i,pick(domain[i]));
        }
        return project(s,Mask(p.n));
    }
    string opening(int v) {
        return make_quota_opening(p,g,rng,v,p.folder=="Vienna"?hub.v1.stack_table:
                                           p.folder=="Vienna2"?hub.v2.stack_table:nullptr);
    }
    void remember(const string& st,bool fixed=false) {
        if (st==target.st || st.size()!=size_t(p.n)) return;
        for (auto it=bank.begin();it!=bank.end();++it) if (it->st==st) {
            bank.splice(bank.end(),bank,it);
            return;
        }
        bank.emplace_back(p,g,st,fixed);
        auto& r=bank.back();
        if (cacheMargins) {
            // Shared loop terms cancel in E_target - E_rival. The union of
            // the remaining scopes is a sufficient key for the difference.
            Mask used(p.n);
            auto other=loops(r.pt);
            auto mark=[&](const Loops& a,const Loops& b) {
                for (auto& [i,scope]:a) {
                    auto it=b.find(i);
                    if (it!=b.end() && it->second==scope &&
                        std::all_of(scope.begin(),scope.end(),[&](int k){return g.pt0[k]==r.pt[k];})) continue;
                    for (int k:scope) used[k]=1;
                }
            };
            mark(factors,other); mark(other,factors);
            for (int i=0;i<p.n;++i) if (used[i]) r.deps.push_back(i);
        }
        if (bank.size()>capacity) {
            auto it=std::find_if(bank.begin(),bank.end(),[](auto& a){return !a.fixed;});
            if (it!=bank.end()) bank.erase(it);
        }
    }
    double energy(const string& s,Structure& r) {
        if (p.folder=="EternaFold" || p.folder=="LinearFoldE")
            return hub.ef.loaded ? -hub.ef.target_score_ws(s,r.pt,efX,efT) : hub.state_energy(p,s,0,r.st);
        bool v1=p.folder=="Vienna";
        if (!(v1?hub.v1.has_energy_pt():hub.v2.has_energy_pt())) return hub.state_energy(p,s,0,r.st);
        Vienna1Engine::encode_seq(s,S,S1);
        int cc=v1?hub.v1.energy_pt_cc(s,r.table.data(),S.data(),S1.data()):
                  hub.v2.energy_pt_cc(s,r.table.data(),S.data(),S1.data());
        return .01*cc-r.bonus;
    }
    double diff(const string& s,double et,Structure& r) {
        for (auto [i,j]:r.extras) if (!is_canonical(s[i],s[j])) return -1e6;
        if (r.deps.empty() || r.deps.size()>100) return et-energy(s,r);
        string key;
        for (int i:r.deps) key+=s[i];
        auto it=r.cache.find(key);
        if (it!=r.cache.end()) return it->second;
        if (r.cache.size()>=1024) r.cache.clear();
        return r.cache[key]=et-energy(s,r);
    }
    vector<Structure*> active(const Point& x,int fixed,int dynamic) {
        double et=energy(x.s,target);
        vector<std::pair<double,Structure*>> rank;
        for (auto& r:bank) rank.emplace_back(diff(x.s,et,r),&r);
        std::stable_sort(rank.begin(),rank.end(),[](auto a,auto b){return a.first>b.first;});
        vector<Structure*> a;
        for (auto [d,r]:rank)
            if ((r->fixed?fixed--:dynamic--)>0 || r->st==x.pred) a.push_back(r);
        return a;
    }
    Point fold(const string& s,const char* stage,bool slack=false) {
        if (done() || (!slack && !legal(s)) || !seen.insert(s).second) return {};
        if (seen.size()>30000) seen.clear();
        auto ev=hub.evaluate(p,s,false,&ws);
        ++out.evals;
        if (!slack && (ev.solved || ev.bp==0)) {
            ev=hub.evaluate(p,s,true);
            ++out.evals;
        }
        if (ev.preds.empty() || ev.preds[0].size()!=size_t(p.n)) return {};
        remember(ev.preds[0]);
        bool solved=ev.solved && ev.bp==0;
        if (!slack && (solved || out.seq.empty() || std::tie(ev.bp,ev.gap)<std::tie(out.bp,out.gap))) {
            out.seq=s; out.bp=ev.bp; out.gap=ev.gap; out.stage=stage;
            out.solved=solved; out.reasons=ev.reasons;
            emit_wasm_progress(out.evals,out.bp,out.gap,start,stage,s,true);
            if (solved) stop.store(true);
        }
        return {s,ev.preds[0],pair_table(ev.preds[0]),ev.bp,ev.gap};
    }
};
} // namespace rnanvil::vquota

namespace rnanvil::p97 {
using namespace vquota;
struct Designer : Context {
    using Context::Context;
    struct Candidate {
        string s;
        double rank;
        bool repaired;
    };
    struct Landscape {
        double et;
        vector<double> margins;
    };
    vector<Point> elite, near;
    std::map<int,vector<string>> motifsSeen;
    vector<Candidate> queue;
    std::unordered_set<string> queued;
    vector<Structure*> rivals;
    bool finish=false;
    int iteration=0;

    void deletions() {
        cacheMargins=true;
        capacity=48;
        for (auto& stem:g.stems) {
            string whole=target.st;
            for (auto [i,j]:stem.pairs) whole[i]=whole[j]='.';
            remember(whole,true);
            if (stem.pairs.size()==1) continue;
            for (auto pr:{stem.pairs.front(),stem.pairs.back()}) {
                auto broken=target.st;
                broken[pr.first]=broken[pr.second]='.';
                remember(broken,true);
            }
            // Merge the loops on both sides of an internal helix break.
            if (stem.pairs.size()>3) {
                auto broken=target.st;
                for (size_t k=1;k<=2;++k) {
                    auto [i,j]=stem.pairs[k];
                    broken[i]=broken[j]='.';
                }
                remember(broken,true);
            }
        }
        capacity+=bank.size();
    }

    void record(const Point& x) {
        if (x.s.empty()) return;
        auto save=[&](vector<Point>& pool,int limit,int sep) {
            for (auto& y:pool) if (distance(x.s,y.s)<sep && y.cost()<=x.cost()) return;
            pool.erase(std::remove_if(pool.begin(),pool.end(),[&](auto& y){
                return distance(x.s,y.s)<sep;
            }),pool.end());
            pool.push_back(x);
            std::sort(pool.begin(),pool.end(),[](auto& a,auto& b){return a.cost()<b.cost();});
            if (int(pool.size())>limit) pool.pop_back();
        };
        save(elite,16,4);
        if (x.bp<=6 || x.gap<=.5 || (x.bp<=20 && x.gap<=1.8)) save(near,32,2);
        for (size_t k=0;k<g.stems.size();++k) {
            auto& h=g.stems[k];
            if (h.pairs.size()>3) continue;
            string pattern;
            for (auto [i,j]:h.pairs) if (x.pt[i]==j) pattern+=char(code(x.s,i));
            if (pattern.size()!=h.pairs.size()) continue;
            auto& mem=motifsSeen[k];
            if (std::find(mem.begin(),mem.end(),pattern)==mem.end()) mem.push_back(pattern);
        }
    }
    Landscape measure(const string& s) {
        Landscape v{energy(s,target),{}};
        for (auto r:rivals) v.margins.push_back(diff(s,v.et,*r));
        return v;
    }
    double score(const Landscape& v) const {
        double bound=0,pressure=0,soft=0;
        int ties=0;
        for (double d:v.margins) {
            bound=std::max(bound,d);
            pressure+=std::clamp(d,-1.,1.);
            ties+=std::abs(d)<.005;
        }
        for (double d:v.margins) soft+=std::exp(std::max(-40.,(d-bound)/.30));
        // Keep equal-energy candidates eligible for Vienna's traceback.
        if (finish) return 6*bound+.012*pressure+.003*ties+.00015*v.et;
        return bound+.080*std::log1p(soft)+.00003*v.et;
    }
    void offer(const Point& x,string s,const Mask& neighborhood,const Landscape* known=nullptr) {
        if (s==x.s || seen.count(s) || queued.count(s)) return;
        bool repaired=!legal(s);
        if (repaired) {
            auto m=neighborhood;
            protect_edits(m,x.s,s);
            if (!project(s,m) || seen.count(s)) return;
        }
        if (!queued.insert(s).second) return;
        double rank=known && !repaired?score(*known):score(measure(s));
        queue.push_back({std::move(s),rank+rand01()*(finish?.002:.036),repaired});
    }

    // Tabulate all unary changes. Disjoint loop factors have exactly additive
    // deltas. For a shared factor, or an extra pair made/broken by a swap,
    // query the joint assignment instead. Vienna energies are in cents.
    vector<int> landscape(const Point& x,const Mask& m,bool swaps) {
        auto base=measure(x.s);
        vector<std::array<Landscape,6>> table(p.n);
        vector<double> weight(p.n);
        for (int i:units) {
            if (done()) return {};
            double lo=score(base),hi=lo;
            for (int c:domain[i]) {
                string y=x.s;
                put(y,i,c);
                auto& e=table[i][c];
                e=y==x.s?base:measure(y);
                lo=std::min(lo,score(e)); hi=std::max(hi,score(e));
            }
            sensitivity[i]=std::min(4.,hi-lo);
            weight[i]=12*m[i]+18*(g.pt0[i]!=x.pt[i])+sensitivity[i]+
                      5*(score(base)-lo)+rand01();
        }
        for (int i:units) for (int c:domain[i]) {
            if (done()) return {};
            string y=x.s;
            put(y,i,c);
            offer(x,y,m,&table[i][c]);
        }
        if (swaps) {
            // Map unit pairs to the loop terms that couple them.
            vector<Mask> coupled(p.n,Mask(p.n));
            auto link=[&](const Loops& l) {
                for (auto& term:l) for (int i:term.second) for (int j:term.second)
                    coupled[left(i)][left(j)]=1;
            };
            link(factors);
            for (auto r:rivals) link(loops(r->pt));
            for (int i:pairs) for (int j:pairs) if (i<j) {
                if (done()) return {};
                int a=code(x.s,i),b=code(x.s,j);
                if (a==b) continue;
                string y=x.s;
                if (!put(y,i,b) || !put(y,j,a)) continue;
                auto& u=table[i][b]; auto& v=table[j][a];
                Landscape joint=base;
                bool full=coupled[i][j];
                if (!full) {
                    joint.et=u.et+v.et-base.et;
                    for (size_t k=0;k<rivals.size();++k) {
                        if (std::min({u.margins[k],v.margins[k],base.margins[k]})<-1e5) {
                            full=true; break;
                        }
                        joint.margins[k]=u.margins[k]+v.margins[k]-base.margins[k];
                    }
                }
                if (full) joint=measure(y);
                double gain=std::max(0.,score(base)-score(joint));
                weight[i]=std::max(weight[i],10*gain);
                weight[j]=std::max(weight[j],10*gain);
                offer(x,y,m,&joint);
            }
        }
        vector<int> order=units;
        std::sort(order.begin(),order.end(),[&](int i,int j){return weight[i]>weight[j];});
        return order;
    }

    // Mixed-radix exact inverse design on the residual motif. Rotate the
    // boundary units to cover shifted competitors as well as missing pairs.
    void inverse(const Point& x,const Mask& m,vector<int> order) {
        if (order.empty()) return;
        int pivot=order.front();
        if (iteration%3 && order.size()>1) pivot=order[rng()%std::min<size_t>(4,order.size())];
        vector<int> group;
        int product=1;
        auto include=[&](int i) {
            i=left(i);
            if (domain[i].size()<2 || std::find(group.begin(),group.end(),i)!=group.end()) return;
            if (product*domain[i].size()>(finish?6144:1536)) return;
            group.push_back(i);
            product*=domain[i].size();
        };
        include(pivot);
        if (iteration%2) {
            for (auto& lm:motifs) if (lm.i==pivot || lm.p==pivot ||
                std::find(lm.flank_pos.begin(),lm.flank_pos.end(),pivot)!=lm.flank_pos.end()) {
                include(lm.i);
                if (lm.p>=0) include(lm.p);
                for (int i:lm.flank_pos) include(i);
                break;
            }
        }
        for (int i:order) include(i);
        for (int k=0;k<product && !done();++k) {
            string s=x.s;
            int index=k;
            for (int i:group) {
                put(s,i,domain[i][index%domain[i].size()]);
                index/=domain[i].size();
            }
            offer(x,s,m);
        }
        // Doubles across the local scope plus more distant quota donors.
        int n=std::min<int>(order.size(),finish?18:8);
        for (int a=0;a<n;++a) for (int b=0;b<a && !done();++b)
            for (int ca:domain[order[a]]) for (int cb:domain[order[b]]) {
                string s=x.s;
                put(s,order[a],ca); put(s,order[b],cb);
                offer(x,s,m);
            }
    }
    void cooperate(const Point& x,const Mask& m,const vector<int>& order) {
        int n=std::min<int>(order.size(),16);
        for (int rep=0;rep<400 && !done();++rep) {
            string s=x.s;
            int count=2+rng()%4;
            for (int k=0;k<count;++k) {
                int i=rand01()<.8?order[rng()%n]:pick(order);
                int h=g.pair_to_stem[i];
                if (h>=0 && !motifsSeen[h].empty() && rand01()<.18) {
                    auto& pat=pick(motifsSeen[h]);
                    for (size_t t=0;t<pat.size();++t) put(s,g.stems[h].pairs[t].first,pat[t]);
                } else put(s,i,pick(domain[i]));
            }
            offer(x,s,m);
        }
    }
    void run(vector<string> seeds,bool polish) {
        deletions();
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        int openings=seeds.empty()?6:2;
        if (!polish) for (int v=0;v<openings;++v) seeds.push_back(opening(v));
        for (auto s:seeds) if (!done() && prepare(s)) record(fold(s,"p97_adv"));
        if (elite.empty() || units.empty()) return;
        Point cur=elite.front();
        int stale=0;
        while (!done()) {
            if (!near.empty() && iteration%4==2) cur=near[rng()%std::min<size_t>(6,near.size())];
            finish=cur.bp<=2 || cur.gap<=.5;
            rivals=active(cur,10,10);
            auto m=neighborhood(cur);
            queue.clear(); queued.clear();
            auto order=landscape(cur,m,iteration%6==0);
            if (done() || order.empty()) break;
            if (finish || iteration%3==1) inverse(cur,m,order);
            cooperate(cur,m,order);
            std::sort(queue.begin(),queue.end(),[](auto& a,auto& b){return a.rank<b.rank;});
            Point next;
            int tested=0;
            for (auto& c:queue) {
                if (done() || tested>=(finish?18:7)) break;
                // New counterexamples may invalidate an entire tie plateau.
                double et=energy(c.s,target),bound=0;
                for (auto it=bank.rbegin();it!=bank.rend();++it) {
                    bound=std::max(bound,diff(c.s,et,*it));
                    if (bound>cur.gap+(finish?.005:.45)) break;
                }
                if (bound>cur.gap+(finish?.005:.45) && tested>=2) continue;
                auto y=fold(c.s,finish?"p97_tie":c.repaired?"p97_proj":"p97_adv");
                ++tested; record(y);
                if (y.cost()<next.cost()) next=std::move(y);
            }
            ++iteration;
            stale=next.cost()<cur.cost()?0:stale+1;
            if (next.cost()<=cur.cost() || rand01()<std::exp((cur.cost()-next.cost())/
                    (finish?.09:.14+.02*std::min(20,stale)))) cur=next;
            if (stale>=12 || !tested) {
                cur=pick(elite);
                stale=0;
                if (!tested && queue.empty() && units.size()<3) break;
            }
        }
    }
};
inline void solve_p97(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,double deadline,
                      std::atomic<bool>& stop_flag,int worker_id,int seed,SolveOutcome& out,
                      const vector<string>& init_seqs={},bool polish_only=false) {
    if (!supported(pz,hub) || stop_flag.load() || now_sec()>=deadline) return;
    Designer(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only);
}
} // namespace rnanvil::p97
