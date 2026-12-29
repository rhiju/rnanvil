#pragma once
#include "solver_p97.hpp"

namespace rnanvil::solver_f {
using namespace vquota;
struct Solver : Context {
    using Context::Context;
    vector<int> parent, branch;
    vector<Point> pop;
    bool pure=false, wobble=false;

    void topology() {
        parent.assign(p.n,-1);
        branch.assign(p.n,0);
        pure=qb.hi[0]==0 && qb.hi[2]==0;
        wobble=!pure && qb.hi[0]<=5 && (qb.lo[2]>=6 || !qb.hi[0]);
        for (int i=-1;i<p.n;++i) {
            auto& kids=g.children[i+1];
            for (size_t k=0;k<kids.size();++k) {
                parent[kids[k]]=i;
                branch[kids[k]]=kids.size()>1?int(k):i<0?0:branch[i];
            }
        }
        for (auto& h:g.stems) {
            int n=h.pairs.size();
            for (int k=0;k<n;++k) {
                auto [i,j]=h.pairs[k];
                bool multi=g.children[i+1].size()>1 ||
                           (parent[i]>=0 && g.children[parent[i]+1].size()>1);
                bool endPair=!k || k==n-1;
                need[i]=(j-i==4?6:n==1?5:n==2?4:multi?3:endPair?2:0)+1./n;
                donor[i]=(.4+std::sqrt(n)+!endPair)*(n<=2 || j-i==4?.35:1.);
            }
        }
    }
    char unpaired() {
        double r=rand01();
        if (pure) return r<.68?'C':'A';
        if (wobble) return r<.82?'A':r<.94?'U':'G';
        return r<.68?'A':r<.82?'C':r<.92?'G':'U';
    }
    // Viterbi over pair orientation and the two arm run lengths. A change
    // of wobble polarity costs more than any stack gain. The final full
    // sequence run check also covers joins between stems and loops.
    void orient(string& s,const StemInfo& h,int variant) {
        constexpr int R=4,N=6*R*R,inf=1000000000;
        auto table=p.folder=="Vienna"?hub.v1.stack_table:hub.v2.stack_table;
        int side=(branch[h.pairs.front().first]+variant)%2;
        vector<std::array<int,N>> back(h.pairs.size());
        std::array<int,N> prev{},next{};
        for (int t=0;t<int(h.pairs.size());++t) {
            int i=h.pairs[t].first;
            next.fill(inf);
            for (int b:domain[i]) if (b/2==code(s,i)/2) {
                int bias=(b%2!=side && (!t || b/2==1))?(qb.hi[0]==0?55:12):0;
                if (variant) bias+=rng()%(25+15*(variant%3));
                if (!t) { next[b*R*R]=bias; continue; }
                for (int u=0;u<N;++u) if (prev[u]!=inf) {
                    int a=u/(R*R),cost=prev[u]+table[a][b]+bias;
                    if (a>=4 && b>=4 && a!=b) cost+=10000;
                    int v=b;
                    for (int k=0;k<2;++k) {
                        char ch=letters[b][k];
                        int run=ch==letters[a][k]?(k?u%R:(u/R)%R)+2:1;
                        int lim=p.con.max_consec[base_code(ch)];
                        if (lim && run>=lim) cost+=100000;
                        v=v*R+std::min(R,run)-1;
                    }
                    if (cost<next[v]) { next[v]=cost; back[t][v]=u; }
                }
            }
            prev=next;
        }
        int u=std::min_element(prev.begin(),prev.end())-prev.begin();
        for (int t=int(h.pairs.size())-1;t>=0;--t) {
            put(s,h.pairs[t].first,u/(R*R));
            if (t) u=back[t][u];
        }
    }
    string smart(int variant) {
        // Use the lock-aware allocator for the inventory, then redistribute
        // the free pairs by structural priority before orienting either arm.
        string s=opening(variant);
        if (!prepare(s)) return {};
        auto order=quota.free_pl;
        Counts free{};
        for (int i:order) ++free[code(s,i)/2];
        std::shuffle(order.begin(),order.end(),rng);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return need[a]>need[b];});
        Mask weak(p.n),spacer(p.n);
        for (int k=0;k<int(order.size());++k) {
            int i=order[k];
            weak[i]=k>=free[0];
            put(s,i,weak[i]?2:0);
        }
        int limit=2;
        for (int k:{2,3}) if (p.con.max_consec[k])
            limit=std::min(limit,std::max(1,p.con.max_consec[k]-1));
        int budget=free[1];
        for (auto& h:g.stems) {
            int run=0;
            for (auto [i,j]:h.pairs) {
                if (!weak[i]) run=0;
                else if (run>=limit && budget>0) {
                    spacer[i]=1; --budget; run=0;
                } else ++run;
            }
        }
        int gu=free[2];
        std::reverse(order.begin(),order.end());
        for (int i:order) if (gu && weak[i] && !spacer[i]) { put(s,i,4); --gu; }
        for (auto& h:g.stems) orient(s,h,variant);
        for (int i:singles) s[i]=unpaired();
        for (auto& l:motifs) if (l.kind==LoopMotif::HAIRPIN && (l.hlen==3 || l.hlen==4)) {
            string pattern;
            if (l.hlen==3) pattern=wobble || pure?"AAA":"GAA";
            else if (pure) pattern="UUUU";
            else if (wobble) pattern=(branch[l.i]+variant)%2?"UAAU":"AAAA";
            else pattern=code(s,l.i)==1?"UUCG":"GAAA";
            for (int k=0;k<l.hlen;++k) if (!p.locked[l.i+1+k]) s[l.i+1+k]=pattern[k];
        }
        return project(s,Mask(p.n))?s:string{};
    }

    struct Cap {
        string seq,st;
        vector<int> map,pt,pl,un;
        int lo=-1,hi=-1;
    };
    Cap extract(const Point& x,int defect) {
        int node=g.pt0[defect]>=0?left(defect):-1;
        if (node<0) for (auto [i,j]:g.pairs_0) if (i<defect && defect<j) node=i;
        Cap best;
        for (int level=0;node>=0 && level<8;++level,node=parent[node]) {
            Cap c;
            c.lo=node; c.hi=g.pt0[node];
            // Never truncate a ligand site or optimize it without its bonus.
            auto& site=p.states.front().site_raw;
            if (std::any_of(site.begin(),site.end(),[&](int i){return i>=c.lo && i<=c.hi;})) break;
            for (int i=node;i<=c.hi && c.seq.size()<=65;) {
                int j=g.pt0[i];
                if (i!=node && j-i>=13 &&
                    std::equal(g.pt0.begin()+i,g.pt0.begin()+j+1,x.pt.begin()+i)) {
                    c.seq+="GUCGAAAGAC"; c.st+="(((....)))";
                    c.map.insert(c.map.end(),10,-1);
                    i=j+1;
                    continue;
                }
                if (domain[i].size()>1) {
                    if (j<0) c.un.push_back(c.seq.size());
                    else if (!p.locked[i] && !p.locked[j]) c.pl.push_back(c.seq.size());
                }
                c.seq+=x.s[i]; c.st+=target.st[i]; c.map.push_back(i++);
            }
            if (c.seq.size()>65) break;
            if (c.seq.size()<12 || (c.pl.empty() && c.un.empty())) continue;
            c.pt=pair_table(c.st);
            best=std::move(c);
            if (best.seq.size()>=24 && (level>=1 || best.seq.size()>=48)) break;
        }
        return best;
    }

    // No full-strand fold in the inner annealer. After the initial directed
    // transfer, flips and exchanges preserve all three local counts exactly.
    string redesign(const Cap& c,int from,int to,double until) {
        string cur=c.seq;
        auto kind=[&](const string& s,int i){return pair_kind(s[i],s[c.pt[i]]);};
        auto set=[&](string& s,int i,int k) {
            auto ab=letters[2*k+rng()%2]; s[i]=ab[0]; s[c.pt[i]]=ab[1];
        };
        if (from!=to) {
            vector<int> possible;
            for (int i:c.pl) if (kind(cur,i)==from) possible.push_back(i);
            if (possible.empty() || qb.hi[to]==0) return {};
            set(cur,pick(possible),to);
        }
        auto cost=[&](const string& s) {
            string pred;
            double ep;
            bool v1=p.folder=="Vienna";
            if (!(v1?hub.v1.fold(s,pred,ep):hub.v2.fold(s,pred,ep))) return 1e9;
            ++out.evals;
            int bp=bp_distance(c.pt,pair_table(pred));
            if (!bp) return 0.;
            double et=v1?hub.v1.energy(s,c.st):hub.v2.energy(s,c.st);
            return std::max(0.,et-ep)+.08*bp;
        };
        double e=cost(cur),low=1e9;
        string best;
        if (cur!=c.seq) { best=cur; low=e; }
        for (int t=0;t<180 && low>0 && !done() && now_sec()<until;++t) {
            string y=cur;
            double r=rand01();
            if (c.pl.empty() || (!c.un.empty() && r<.35)) y[pick(c.un)]=unpaired();
            else {
                int i=pick(c.pl),j=pick(c.pl);
                if (r<.65 || kind(y,i)==kind(y,j)) std::swap(y[i],y[c.pt[i]]);
                else { int a=kind(y,i); set(y,i,kind(y,j)); set(y,j,a); }
            }
            if (y==cur || y==c.seq) continue;
            double z=cost(y),temp=.10+.55*(1.-t/180.);
            if (z<low) { low=z; best=y; }
            if (z<=e || rand01()<std::exp((e-z)/temp)) { cur=y; e=z; }
        }
        return best;
    }

    double screen(const string& s,double cutoff,bool transplant=false) {
        // Use the public state-energy path on transplants (including any
        // ligand bonus), and the equivalent precomputed tables in hot SA.
        double et=transplant?hub.state_energy(p,s,0,target.st):energy(s,target);
        double worst=-1e6;
        for (auto r=bank.rbegin();r!=bank.rend();++r) {
            if (transplant) {
                if (!all_target_pairs_canonical(s,r->extras)) continue;
                worst=std::max(worst,et-hub.state_energy(p,s,0,r->st));
            } else worst=std::max(worst,diff(s,et,*r));
            if (worst>cutoff+.0001) break;
        }
        return worst;
    }
    string capped(const Point& x) {
        vector<int> defects;
        for (int i=0;i<p.n;++i) if (x.pt[i]!=g.pt0[i]) defects.push_back(i);
        std::shuffle(defects.begin(),defects.end(),rng);
        Cap c;
        for (int i:defects) {
            c=extract(x,i);
            if (!c.seq.empty() || done()) break;
        }
        if (c.seq.empty()) return {};
        Mask protect(p.n);
        for (int i=c.lo;i<=c.hi;++i) protect[left(i)]=1;
        for (int i:pairs) if (x.pt[i]!=g.pt0[i]) protect[i]=1;
        auto requested=counts(x.s);
        vector<std::pair<int,int>> trials={{0,0},{1,0},{2,0},{0,1},{0,2},{1,2},{2,1}};
        std::shuffle(trials.begin()+1,trials.end(),rng);
        double until=std::min(end,now_sec()+.28),bound=x.gap+.5;
        string best;
        for (auto [from,to]:trials) {
            if (done() || now_sec()>=until) break;
            auto sub=redesign(c,from,to,until);
            if (sub.empty()) continue;
            string y=x.s;
            for (size_t k=0;k<c.map.size();++k) if (c.map[k]>=0) y[c.map[k]]=sub[k];
            for (int rep=0;rep<(from==to?1:6);++rep) {
                string z=y;
                // Prefer an exact compensating external transfer. Permit
                // unused legal slack only if the histogram needn't change
                // elsewhere to keep all three bounds satisfied.
                if (!project(z,protect,rep==5?nullptr:&requested) || seen.count(z)) continue;
                double worst=screen(z,bound,true);
                if (worst<=bound) { bound=worst; best=z; }
            }
        }
        return best;
    }

    static bool better(const Point& a,const Point& b) {
        return std::tie(a.bp,a.gap)<std::tie(b.bp,b.gap);
    }
    void save(const Point& x) {
        if (x.s.empty()) return;
        for (auto& y:pop) if (distance(x.s,y.s)<3 && !better(x,y)) return;
        pop.erase(std::remove_if(pop.begin(),pop.end(),[&](auto& y){
            return distance(x.s,y.s)<3;
        }),pop.end());
        pop.push_back(x);
        std::sort(pop.begin(),pop.end(),better);
        if (pop.size()>6) pop.pop_back();
    }
    string crossover() {
        if (pop.size()<2 || g.stems.empty()) return {};
        int a=rng()%pop.size(),b=(a+1+rng()%(pop.size()-1))%pop.size();
        auto& base=pop[a];
        double bound=base.gap+1;
        string best;
        for (int t=0;t<12 && !done();++t) {
            auto [i,j]=pick(g.stems).pairs.front();
            string child=base.s;
            child.replace(i,j-i+1,pop[b].s,i,j-i+1);
            if (child==base.s || seen.count(child)) continue;
            Mask m(p.n);
            std::fill(m.begin()+i,m.begin()+j+1,1);
            if (!project(child,m) || seen.count(child)) continue;
            double d=screen(child,bound);
            if (d<=bound) { bound=d; best=child; }
        }
        return best;
    }

    string mutate(const Point& x,bool relax) {
        Mask m=neighborhood(x,3);
        vector<int> hp,hu;
        for (int i:pairs) if (m[i]) hp.push_back(i);
        for (int i:singles) if (m[i]) hu.push_back(i);
        string s=x.s;
        int moves=rand01()<.65?1:2;
        for (int step=0;step<moves;++step) {
            double r=rand01();
            if (!singles.empty() && (pairs.empty() || r>=.78)) {
                int i=pick(!hu.empty() && rand01()<.7?hu:singles);
                s[i]=unpaired();
                continue;
            }
            int i=pick(!hp.empty() && rand01()<.75?hp:pairs);
            int a=code(s,i);
            if (r<.30) put(s,i,a^1);
            else if (r<.66 && !(relax && r>.46)) {
                int best=-1;
                double high=-1;
                for (int t=0;t<8;++t) {
                    int j=pick(pairs),b=code(s,j);
                    if (a/2==b/2) continue;
                    double w=donor[j]*(.5+rand01())*(m[i] && b<2?2:1);
                    if (w>high) { high=w; best=j; }
                }
                if (best<0) continue;
                int b=code(s,best);
                string y=s;
                if (put(y,i,b^(rng()%2)) && put(y,best,a^(rng()%2))) s=y;
            } else put(s,i,pick(domain[i]));
        }
        return s;
    }
    int slack(const string& s) const {
        Counts c=counts(s);
        int shortfall=0,excess=0;
        for (int k=0;k<3;++k) {
            shortfall+=std::max(0,qb.lo[k]-c[k]);
            excess+=std::max(0,c[k]-qb.hi[k]);
        }
        return std::max(shortfall,excess);
    }
    // Keep the tunnel private. Repeatedly try distinct external donors to
    // restore the legal inventory without undoing the local improvement.
    Point tunnel(Point x,double temp) {
        Point source=x;
        int limit=1+rng()%2;
        string best;
        double bound=x.gap+.6;
        for (int t=0;t<18 && !done();++t) {
            string y=mutate(x,true);
            if (y==x.s || seen.count(y) || !quota.consec_ok(p,y)) continue;
            int v=slack(y);
            if (v>limit) continue;
            double cutoff=x.cost(.01)+.3*(slack(x.s)-v)-
                std::max(temp,.35)*std::log(std::max(1e-9,rand01()));
            if (screen(y,std::max(.05,cutoff))>std::max(.05,cutoff)) continue;
            Point z=fold(y,"sf_tunnel",v!=0);
            if (z.s.empty()) continue;
            if (!v) save(z);
            if (z.cost(.01)<=cutoff) x=z;
            if (!v || (z.cost(.01)>source.cost(.01)+.4 && t<12)) continue;
            auto mask=neighborhood(source,1);
            protect_edits(mask,source.s,z.s);
            for (int k=0;k<6 && !done();++k) {
                string snapped=z.s;
                if (!project(snapped,mask) || seen.count(snapped)) continue;
                double d=screen(snapped,bound);
                if (d<=bound) { bound=d; best=snapped; }
            }
        }
        if (!best.empty() && !done()) {
            auto y=fold(best,"sf_tunnel");
            if (!y.s.empty()) { save(y); return y; }
        }
        return slack(x.s)?source:x;
    }
    // A local optimum of the isolated subtree can still have a competing
    // external partner. Anneal the full-strand boundary of such defects,
    // shortlisting coordinated pair and mismatch edits against the LRU.
    string boundary(const Point& x,double cutoff) {
        auto m=neighborhood(x,2);
        vector<int> hot;
        for (int i:units) if (m[i]) hot.push_back(i);
        if (hot.empty()) return {};
        string best;
        double low=1e9;
        for (int rep=0;rep<96 && !done();++rep) {
            string s=x.s;
            int i=pick(hot);
            put(s,i,pick(domain[i]));
            if (rep%3) {
                int j=pick(hot);
                if (g.pt0[i]>=0 && g.pt0[j]>=0 && rep%2) {
                    put(s,i,code(x.s,j)^(rng()%2));
                    put(s,j,code(x.s,i)^(rng()%2));
                } else put(s,j,pick(domain[j]));
            }
            if (rep%5==0) {
                int j=pick(hot);
                put(s,j,pick(domain[j]));
            }
            if (s==x.s || seen.count(s)) continue;
            Mask protect(p.n);
            protect_edits(protect,x.s,s);
            if (!project(s,protect) || seen.count(s)) continue;
            double d=screen(s,cutoff);
            if (d>cutoff) continue;
            double rank=std::max(-.4,d)+.003*energy(s,target)+.05*rand01();
            if (rank<low) { low=rank; best=s; }
        }
        return best;
    }

    void run(vector<string> seeds,bool polish) {
        topology();
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        for (auto s:seeds) if (!done() && prepare(s)) save(fold(s,"sf_sa"));
        if (!polish) for (int t=0;t<6 && !done();++t) {
            auto s=smart(t);
            if (!s.empty()) save(fold(s,"sf_sa"));
        }
        if (pop.empty() || units.empty()) return;
        Point cur=pop.front();
        int stale=0;
        for (int step=1;!done();++step) {
            double frac=std::clamp((end-now_sec())/(end-start),0.,1.);
            double temp=.08+.72*std::pow(frac,1.3);
            ++stale;
            if (stale%45==0) {
                Point before=pop.front();
                cur=tunnel(pop[rng()%std::min<size_t>(3,pop.size())],temp);
                if (better(pop.front(),before)) stale=0;
            }
            if (stale>120) {
                cur=pick(pop);
                if (!polish && rand01()<.4) {
                    auto s=smart(step%17);
                    if (!s.empty()) {
                        auto z=fold(s,"sf_sa");
                        if (!z.s.empty()) { save(z); cur=z; }
                    }
                }
                stale=0;
            }
            if (done()) break;
            bool cross=step%28==0 && pop.size()>1;
            if (cross || step%(p.n>=140?7:12)==0) {
                auto y=cross?crossover():capped(cur);
                if (!y.empty() && !done()) {
                    auto z=fold(y,cross?"sf_xover":"sf_cap");
                    if (better(z,pop.front())) stale=0;
                    save(z);
                    if (better(z,cur)) { cur=z; continue; }
                }
            }
            string y;
            if (step%3==0 && cur.bp<=12) y=boundary(cur,cur.gap+temp);
            if (y.empty()) y=mutate(cur,false);
            if (y==cur.s || seen.count(y)) continue;
            if (!legal(y)) {
                Mask protect(p.n);
                protect_edits(protect,cur.s,y);
                if (!project(y,protect) || seen.count(y)) continue;
            }
            double cutoff=cur.cost(.01)-temp*std::log(std::max(1e-9,rand01()));
            if (screen(y,cutoff+.05)>cutoff+.05) continue;
            auto z=fold(y,"sf_sa");
            if (better(z,pop.front())) stale=0;
            save(z);
            if (z.cost(.01)<=cutoff) cur=z;
        }
    }
};
inline void solve_solver_f(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,double deadline,
                           std::atomic<bool>& stop_flag,int worker_id,int seed,SolveOutcome& out,
                           const vector<string>& init_seqs={},bool polish_only=false) {
    if (!supported(pz,hub) || stop_flag.load() || now_sec()>=deadline) return;
    Solver(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only);
}
} // namespace rnanvil::solver_f
