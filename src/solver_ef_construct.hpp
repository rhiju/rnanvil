#pragma once
#include "solver_mfe.hpp"
#include <array>
#include <map>
#include <numeric>
#include <unordered_map>

namespace rnanvil::ef_construct {

#if !defined(RNANVIL_WASM_V2)
using Counts = std::array<int,3>; // GC, AU, GU
using Table = std::vector<int>;
using Seq = std::string;
inline constexpr char left[] = "GCAUGU", right[] = "CGUAUG";
inline constexpr double impossible = -1e30;

struct Point {
    Seq s;
    Table pred;
    int bp = 0;
    double gap = 0;
    bool better(const Point& other) const {
        return !s.empty() && (other.s.empty() || std::tie(bp,gap) < std::tie(other.bp,other.gap));
    }
};

struct Builder {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    const EternaFoldParams& ef;
    const Table& pt;
    double start = now_sec(), deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    u1::ExactQuota quota;
    bool lfe;
    double correction;
    Table parent, x, tid, stripped;
    std::vector<Table> options;
    std::vector<double> cost;
    std::vector<std::map<Counts,double>> values;
    std::deque<Table> rivals;
    std::unordered_set<size_t> seen;
    Point best;

    Builder(const Puzzle& p, const TargetGraph& g, EngineHub& hub, double end,
            std::atomic<bool>& stop, int worker, int seed, SolveOutcome& out)
        : p(p), g(g), hub(hub), ef(hub.ef), pt(g.pt0), deadline(end), stop(stop), out(out),
          rng(uint64_t(seed) + 0x9e3779b97f4a7c15ULL * worker),
          quota(u1::ExactQuota::build(p,g)), lfe(p.folder=="LinearFoldE"),
          correction(lfe ? .4696145329 - ef.stack[1][2][3][0] : 0),
          parent(p.n,-1), options(p.n), cost(g.stems.size()), values(g.stems.size()) {}

    bool done() const { return stop.load() || now_sec() >= deadline; }
    double uniform() { return std::generate_canonical<double,53>(rng); }
    int kind(const Seq& s, int i) const { return pair_kind(s[i],s[pt[i]]); }
    void put(Seq& s, int i, int o) const { s[i]=left[o]; s[pt[i]]=right[o]; }
    bool allowed(int i, char b) const { return !p.locked[i] || p.begin_seq[i]==b; }
    bool legal(const Seq& s) const {
        if (int(s.size()) != p.n) return false;
        for (int i=0;i<p.n;++i) if (base_code(s[i])<0 || !allowed(i,s[i])) return false;
        return quota.total_viol(p,g,s)==0;
    }

    bool prepare() {
        for (int i=0;i<p.n;++i) if (p.locked[i] && base_code(p.begin_seq[i])<0) return false;
        for (auto [i,j] : g.pairs_0) {
            for (int o=0;o<6;++o)
                if (allowed(i,left[o]) && allowed(j,right[o])) options[i].push_back(o);
            if (options[i].empty()) return false;
            const auto& kids=g.children[i+1];
            if (kids.empty() && j-i<4) return false;
            for (int k:kids) parent[k]=i;
            // Viterbi disallows larger single loops. target_score_ws indexes
            // the fixed sl array directly, so never pass one to it.
            if (kids.size()==1 && kids[0]-i+j-pt[kids[0]]-2>30) return false;
        }
        for (int h=0;h<int(g.stems.size());++h) {
            int a=g.stems[h].pairs.front().first, b=g.stems[h].pairs.back().first;
            auto charge=[&](int i) {
                const auto& kids=g.children[i+1];
                int k=kids.front();
                return -.5*ef.sl[k-i-1][pt[i]-pt[k]-1];
            };
            int r=parent[a];
            cost[h]=r<0 ? -ef.ep : g.children[r+1].size()>1 ? -ef.mp : charge(r);
            const auto& kids=g.children[b+1];
            cost[h]+=kids.empty() ? -ef.hp[std::min(30,pt[b]-b-1)] :
                     kids.size()>1 ? -.5*(ef.mb+ef.mp) : charge(b);
        }
        return true;
    }

    // Enumerate the two immediate neighbors in the oriented junction.
    // Boundary code 4 has zero dangle weight. On repair, paired neighbors
    // are fixed to their actual bases, including the other side of a bulge.
    double end_score(int i, int j, int o, bool junction, const Seq* s,
                     int rl=1, int rr=1) const {
        int a=base_code(left[o]), b=base_code(right[o]);
        auto ok=[&](int pos,int c,int closing,int run) {
            if (pos<0 || pos>=p.n) return c==4;
            if (c==4) return false;
            int limit=p.con.max_consec[c];
            if (limit && 1+(c==closing ? run : 0)>=limit) return false;
            return allowed(pos,code_base(c)) &&
                   (!s || pt[pos]<0 || (*s)[pos]==code_base(c));
        };
        double v=impossible;
        for (int u=0;u<=4;++u) if (ok(i+1,u,a,rl))
            for (int w=0;w<=4;++w) if (ok(j-1,w,b,rr))
                v=std::max(v,junction ? ef.v64_A[a][b][u][w] : ef.v64_B[a][b][u][w]);
        return v;
    }

    struct Key {
        int gc,gu,last,rl,rr;
        bool operator==(const Key& k) const {
            return gc==k.gc && gu==k.gu && last==k.last && rl==k.rl && rr==k.rr;
        }
    };
    struct Hash {
        size_t operator()(Key k) const {
            return (((size_t(k.gc)*4099+k.gu)*7+k.last)*131+k.rl)*131+k.rr;
        }
    };
    struct Result { double score=impossible; int choice=-1; };
    struct Frame { Key key; Result best; int next=0; };

    // Suffix Viterbi, with exact remaining quotas. Bound the memo at each
    // position independently. Evicted states are recomputed, never pruned.
    // The explicit frame stack also keeps long stems off the WASM stack.
    double stem(int h, Counts want, Seq* s=nullptr, double noise=0, double hom=0,
                const Table* pred=nullptr, const Table* avoid=nullptr) {
        const auto& pairs=g.stems[h].pairs;
        int n=int(pairs.size());
        if (*std::min_element(want.begin(),want.end())<0) return impossible;
        std::vector<Counts> lo(n+1),hi(n+1);
        std::vector<std::array<double,6>> bonus(n);
        std::normal_distribution<double> normal;
        for (int t=n-1;t>=0;--t) {
            auto [i,j]=pairs[t];
            lo[t]=lo[t+1]; hi[t]=hi[t+1];
            int mask=0;
            for (int o:options[i]) {
                mask|=1<<(o/2);
                int a=base_code(left[o]), b=base_code(right[o]);
                double v=ef.bp[a][b];
                if (!t) v+=end_score(j,i,o^1,parent[i]<0 || g.children[parent[i]+1].size()>1,pred?s:nullptr);
                if (t==n-1 && !quota.qb.has_consec)
                    v+=end_score(i,j,o,g.children[i+1].size()>1,pred?s:nullptr);
                // In diversified openings protect a triloop against losing
                // its closing pair to the much cheaper length-five hairpin.
                if (hom && j-i==4 && o<2) v+=1.6*(ef.hp[5]-ef.hp[3]);
                if (noise) v+=noise*normal(rng);
                if (pred) for (int u:{i,j}) {
                    int m=(*pred)[u];
                    if (m>=0 && pt[u]!=m && is_canonical(u==i?left[o]:right[o],(*s)[m])) v-=2.5;
                }
                if (avoid && (*avoid)[t] && (*s)[i]==left[o] && (*s)[j]==right[o])
                    v-=1.2*(*avoid)[t];
                bonus[t][o]=v;
            }
            for (int k=0;k<3;++k) {
                lo[t][k]+=mask==(1<<k);
                hi[t][k]+=(mask>>k)&1;
            }
        }
        auto feasible=[&](int t,Key k) {
            Counts r{k.gc,n-t-k.gc-k.gu,k.gu};
            for (int a=0;a<3;++a) if (r[a]<lo[t][a] || r[a]>hi[t][a]) return false;
            return true;
        };
        Key key{want[0],want[2],6,0,0};
        if (!feasible(0,key)) return impossible;
        auto step=[&](Key k,int o) {
            int l=k.last;
            int rl=l!=6 && left[l]==left[o] ? k.rl+1 : 1;
            int rr=l!=6 && right[l]==right[o] ? k.rr+1 : 1;
            auto run=[&](char c,int r) {
                int cap=p.con.max_consec[base_code(c)];
                return cap ? (r>=cap ? 0 : r) : std::min(r,hom ? 4 : 1);
            };
            return Key{k.gc-(o<2),k.gu-(o>=4),o,run(left[o],rl),run(right[o],rr)};
        };
        std::vector<std::unordered_map<Key,Result,Hash>> memo(n);
        std::vector<Frame> frames(n);
        auto solve=[&](int root,Key initial) {
            int t=root;
            frames[t]={initial,{}};
            size_t work=0;
            while (true) {
                if ((++work&4095)==0 && done()) return Result{};
                Frame& f=frames[t];
                const auto& opts=options[pairs[t].first];
                if (f.next==int(opts.size())) {
                    if (memo[t].size()>=1024) memo[t].clear();
                    memo[t].emplace(f.key,f.best);
                    if (t==root) return f.best;
                    --t;
                    continue;
                }
                int o=opts[f.next];
                Key k=step(f.key,o);
                if (!k.rl || !k.rr || !feasible(t+1,k)) { ++f.next; continue; }
                double v=bonus[t][o];
                if (t==n-1 && quota.qb.has_consec) {
                    auto [i,j]=pairs[t];
                    v+=end_score(i,j,o,g.children[i+1].size()>1,pred?s:nullptr,k.rl,k.rr);
                }
                if (t+1<n) {
                    auto it=memo[t+1].find(k);
                    if (it==memo[t+1].end()) { frames[++t]={k,{}}; continue; }
                    v+=it->second.score;
                }
                if (t) {
                    int l=f.key.last;
                    v+=ef.stack[base_code(left[l])][base_code(right[l])][base_code(left[o])][base_code(right[o])];
                    if (l==1 && o==3) v+=correction;
                    int r=std::max(k.rl,k.rr);
                    if (r>=2) v-=hom*(r==2 ? .15 : .75*(r-1));
                }
                if (v>f.best.score) f.best={v,o};
                ++f.next;
            }
        };
        Result r=solve(0,key);
        if (r.choice<0 || !s) return r.score;
        for (int t=0;t<n;++t) {
            auto it=memo[t].find(key);
            int o=it==memo[t].end() ? solve(t,key).choice : it->second.choice;
            if (o<0) return impossible;
            put(*s,pairs[t].first,o);
            key=step(key,o);
        }
        return r.score;
    }

    // With canonical pairs the only flexible half-locks are G (GC/GU)
    // and U (AU/GU). Saturate these before filling the unrestricted pairs.
    bool allocate(std::vector<Counts>& q,int attempt) {
        const auto& b=quota.qb;
        Counts rem{b.hi[0],0,0};
        if (attempt%3==1)
            rem[0]=std::max(b.lo[0],int(std::min(double(b.hi[0]),b.n_pairs*(.62+.3*uniform()))));
        rem[1]=std::min(b.hi[1],b.n_pairs-rem[0]-b.lo[2]);
        rem[2]=b.n_pairs-rem[0]-rem[1];
        if (b.pair_viol(rem.data())) return false;
        Table flexible,free;
        auto assign=[&](int i,int k) { ++q[g.pair_to_stem[i]][k]; --rem[k]; };
        for (auto [i,j]:g.pairs_0) {
            if (options[i].size()==6) free.push_back(i);
            else if (options[i].size()>1) flexible.push_back(i);
            else assign(i,options[i][0]/2);
        }
        std::shuffle(flexible.begin(),flexible.end(),rng);
        for (int i:flexible) {
            int k=options[i][0]/2;
            assign(i,rem[k]>0 ? k : 2);
        }
        if (*std::min_element(rem.begin(),rem.end())<0) return false;
        std::shuffle(free.begin(),free.end(),rng);
        for (int i:free) assign(i,rem[0]?0:rem[1]?1:2);

        // Lazily tabulate reachable neighbors of the current quotas. Exchange
        // one pair of classes at a time to protect low-margin stems.
        int m=int(q.size());
        if (m<2) return true;
        double alpha=attempt ? .35+.45*uniform() : .55;
        std::vector<double> jitter(m),cur(m);
        auto utility=[&](int h,Counts w) {
            auto& cache=values[h];
            auto it=cache.find(w);
            if (it==cache.end()) {
                if (cache.size()>=64) cache.clear();
                it=cache.emplace(w,stem(h,w)).first;
            }
            double v=it->second-cost[h]+jitter[h];
            auto [i,j]=g.stems[h].pairs.back();
            if (j-i==4 && !w[0] && attempt%3!=1) v-=3*(ef.hp[5]-ef.hp[3]);
            return -std::exp(-alpha*std::clamp(v,-18.,18.))+.025*v;
        };
        for (int h=0;h<m;++h) {
            jitter[h]=(uniform()-.5)*(attempt ? .7 : .1);
            cur[h]=utility(h,q[h]);
        }
        for (int iter=0;iter<2*b.n_pairs && !done();++iter) {
            double gain=1e-7;
            int from=-1,to=-1,a=0,z=0;
            for (int k=0;k<3;++k) for (int l=k+1;l<3;++l) {
                int d=-1,r=-1;
                double dv=impossible,rv=impossible;
                for (int h=0;h<m;++h) {
                    auto move=[&](int u,int v,int& src,double& delta,int dst,double other) {
                        if (!q[h][u] || done()) return;
                        Counts w=q[h]; --w[u]; ++w[v];
                        double val=utility(h,w)-cur[h];
                        if (dst>=0 && val+other>gain) {
                            gain=val+other; from=h; to=dst; a=u; z=v;
                        }
                        if (val>delta) { src=h; delta=val; }
                    };
                    int old=d; double prev=dv;
                    move(k,l,d,dv,r,rv);
                    move(l,k,r,rv,old,prev);
                }
            }
            if (from<0) break;
            --q[from][a]; ++q[from][z]; ++q[to][a]; --q[to][z];
            for (int h:{from,to}) cur[h]=utility(h,q[h]);
        }
        return !done();
    }

    // For a hairpin or single-child loop only the distinct terminal
    // positions carry sequence terms. Enumerate them jointly (at most 4^4).
    // For a junction all dangles are additive, including a shared base.
    void loop(Seq& s,int i,bool guard) const {
        int j=i<0 ? p.n : pt[i];
        const auto& kids=g.children[i+1];
        auto code=[&](int u) { return base_code(s[u]); };
        auto free=[&](int u) { return u>=0 && u<p.n && pt[u]<0 && !p.locked[u]; };
        auto ok=[&](int u) { return !quota.qb.has_consec || consec_ok_at(s,u,p.con.max_consec); };
        if (i<0 || kids.size()>1) {
            auto dangle=[&](int u) {
                if (!free(u)) return;
                char choice=s[u];
                double top=impossible;
                for (int b=0;b<4;++b) {
                    s[u]=code_base(b);
                    if (!ok(u)) continue;
                    double v=0;
                    if (u>0 && pt[u-1]>=0)
                        v+=ef.dl[code(u-1)][code(pt[u-1])][b];
                    if (u+1<p.n && pt[u+1]>=0)
                        v+=ef.dr[code(u+1)][code(pt[u+1])][b];
                    if (guard) {
                        v-=b==3 ? .25 : b==1 ? .1 : 0.;
                        for (int d:{-1,1}) {
                            int a=u+d;
                            if (a<0 || a>=p.n || pt[a]<0) continue;
                            int z=pt[a]+d;
                            if (z>=0 && z<p.n && is_canonical(s[u],s[z])) v-=2.5;
                        }
                    }
                    if (v>top) { top=v; choice=s[u]; }
                }
                s[u]=choice;
            };
            if (i>=0) { dangle(i+1); dangle(j-1); }
            for (int k:kids) { dangle(k-1); dangle(pt[k]+1); }
            return;
        }
        int a=code(i), b=code(j), k=kids.empty() ? -1 : kids.front(), z=k<0 ? -1 : pt[k];
        if (k==i+1 && z==j-1) return;
        int pos[4],n=0;
        char choice[4];
        for (int u:{i+1,j-1,k<0?-1:k-1,z<0?-1:z+1}) {
            if (!free(u) || std::find(pos,pos+n,u)!=pos+n) continue;
            choice[n]=s[u]; pos[n++]=u;
        }
        if (!n) return;
        double top=impossible;
        for (int mask=0;mask<(1<<(2*n));++mask) {
            for (int t=0;t<n;++t) s[pos[t]]=code_base((mask>>(2*t))&3);
            if (quota.qb.has_consec && !consec_ok_positions(s,pos,n,p.con.max_consec)) continue;
            int u=code(i+1),v=code(j-1);
            double sc=ef.v64_B[a][b][u][v];
            if (k>=0) {
                int l=k-i-1,r=j-z-1;
                sc+=ef.v64_B[code(z)][code(k)][code(z+1)][code(k-1)]+ef.sl[l][r];
                if (l+r==1) sc+=ef.bul[l?u:v];
                if (l==1 && r==1) sc+=ef.in11[u][v];
                if (guard) {
                    if (l && r) {
                        sc-=.6*(ef.legal[u][v]+ef.legal[code(k-1)][code(z+1)]);
                        if (l+r>2) sc-=.4*(ef.legal[u][code(z+1)]+ef.legal[code(k-1)][v]);
                    } else if (l) sc-=ef.legal[u][b]+ef.legal[code(k-1)][code(z)];
                    else sc-=ef.legal[a][v]+ef.legal[code(k)][code(z+1)];
                }
            } else if (guard) {
                if (j-i>=6 && ef.legal[u][v]) sc-=3;
                sc-=.25*(ef.legal[u][b]+ef.legal[a][v]);
                if (j-i>=8) sc-=.45*(u==3 || v==3)+.15*(u==1 || v==1);
            }
            if (sc>top) {
                top=sc;
                for (int t=0;t<n;++t) choice[t]=s[pos[t]];
            }
        }
        for (int t=0;t<n;++t) s[pos[t]]=choice[t];
    }

    void flanks(Seq& s,int h,bool guard) const {
        const auto& pairs=g.stems[h].pairs;
        loop(s,parent[pairs.front().first],guard);
        loop(s,pairs.back().first,guard);
    }

    // Fix runs spanning a stem boundary or neutral filler without moving
    // quota. Reject the opening if the locked context cannot be repaired.
    bool fix_runs(Seq& s) {
        if (!quota.qb.has_consec) return true;
        for (int i=0;i<p.n;++i) {
            if (consec_ok_at(s,i,p.con.max_consec)) continue;
            int end=i;
            while (end+1<p.n && s[end+1]==s[i]) ++end;
            bool changed=false;
            for (int u=i;u<=end && !changed;++u) {
                if (p.locked[u]) continue;
                int v=pt[u];
                if (v<0) {
                    char old=s[u];
                    for (char b:std::string("CAGU")) if (b!=old) {
                        s[u]=b;
                        if (consec_ok_at(s,u,p.con.max_consec)) { changed=true; break; }
                        s[u]=old;
                    }
                } else if (!p.locked[v]) {
                    std::swap(s[u],s[v]);
                    changed=consec_ok_at(s,u,p.con.max_consec) && consec_ok_at(s,v,p.con.max_consec);
                    if (!changed) std::swap(s[u],s[v]);
                }
            }
            if (!changed) return false;
        }
        return quota.consec_ok(p,s);
    }

    Seq build(int attempt) {
        std::vector<Counts> q(g.stems.size());
        if (!allocate(q,attempt)) return {};
        Seq s(p.n,attempt%4==2 ? 'C' : 'A');
        for (int i=0;i<p.n;++i) if (p.locked[i]) s[i]=p.begin_seq[i];
        Table order(q.size());
        std::iota(order.begin(),order.end(),0);
        std::shuffle(order.begin(),order.end(),rng);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b) {
            return g.stems[a].pairs.size()<g.stems[b].pairs.size();
        });
        std::array<bool,1024> used{};
        double noise=attempt ? .2+.28*uniform() : .25;
        for (int h:order) {
            if (done() || stem(h,q[h],&s,noise,1.)==impossible) return {};
            const auto& pairs=g.stems[h].pairs;
            int len=int(pairs.size());
            // Penalize a shared or reverse-complementary five-mer on either
            // strand. Freeze penalties before rerunning the exact recurrence.
            auto scan=[&](bool save) {
                Table avoid(len);
                for (int start:{pairs.front().first,pairs.back().second}) {
                    for (int t=0;t+5<=len;++t) {
                        int word=0,rc=0;
                        for (int d=0;d<5;++d) {
                            int c=base_code(s[start+t+d]);
                            word=4*word+c; rc|=(3-c)<<(2*d);
                        }
                        if (save) used[word]=used[rc]=true;
                        else if (used[word]) ++avoid[start==pairs.front().first?t+2:len-3-t];
                    }
                }
                return avoid;
            };
            if (len>=5) {
                auto avoid=scan(false);
                if (*std::max_element(avoid.begin(),avoid.end()) &&
                    stem(h,q[h],&s,noise,.85,nullptr,&avoid)==impossible) return {};
                scan(true);
            }
        }
        if (!fix_runs(s)) return {};
        bool guard=attempt%4!=1;
        loop(s,-1,guard);
        for (const auto& h:g.stems) loop(s,h.pairs.back().first,guard);
        return legal(s) ? s : Seq{};
    }

    double score(const Seq& s,const Table& pairs) {
        double v=ef.target_score_ws(s,pairs,x,tid);
        if (lfe) for (int i=0;i<p.n;++i) {
            int j=pairs[i];
            if (j>i+2 && pairs[i+1]==j-1 && s[i]=='C' && s[j]=='G' &&
                s[i+1]=='U' && s[j-1]=='A') v+=correction;
        }
        return v;
    }

    double rival_score(const Seq& s,const Table& r) {
        stripped=r;
        bool changed=false;
        for (int i=0;i<p.n;++i) if (r[i]>i && !is_canonical(s[i],s[r[i]])) {
            stripped[i]=stripped[r[i]]=-1;
            changed=true;
        }
        // Stripping can merge two loops into an unsupported single loop.
        if (changed || lfe) {
            for (int i=0;i<p.n;++i) if (stripped[i]>i) {
                int child=-1;
                for (int j=i+1;j<stripped[i];++j) if (stripped[j]>j) {
                    if (child>=0) { child=-1; break; }
                    child=j; j=stripped[j];
                }
                if (child>=0 && child-i+stripped[i]-stripped[child]-2>30) return impossible;
            }
        }
        return score(s,stripped);
    }

    void remember(const Table& r) {
        if (r==pt) return;
        auto it=std::find(rivals.begin(),rivals.end(),r);
        if (it!=rivals.end()) rivals.erase(it);
        rivals.push_front(r);
        if (rivals.size()>16) rivals.pop_back();
    }

    Point fold(const Seq& s,const char* stage,bool surrogate=false) {
        if (done() || !legal(s)) return {};
        if (!surrogate) {
            if (seen.size()>=8192) seen.clear();
            if (!seen.insert(std::hash<Seq>{}(s)).second) return {};
        }
        ++out.evals;
        if (surrogate) {
            EternaFoldParams::ViterbiWS ws;
            Table pred;
            ef.viterbi_fold(s,pred,ws);
            remember(pred);
            emit_wasm_progress(out.evals,out.bp,out.gap,start,"efc_surr",out.seq);
            return {s,pred,bp_distance(pt,pred),score(s,pred)-score(s,pt)};
        }
        auto ev=hub.evaluate(p,s,lfe);
        if (ev.preds.empty() || int(ev.preds[0].size())!=p.n) return {};
        bool hit=false;
        if (ev.bp==0) {
            if (!lfe) ev=hub.evaluate(p,s,true);
            hit=ev.solved && ev.bp==0;
            if (hit && !lfe) {
                // The hub may silently fall back to float. Require independent
                // evidence that the exact engine also returned this target.
#ifdef __EMSCRIPTEN__
                EternaFoldParams::ViterbiWS64 ws;
                Table exact;
                ef.viterbi_fold_exact(s,exact,ws);
                hit=exact==pt;
                if (!hit) ev.preds[0]=brackets_from_pt(exact);
#else
                Seq verified;
                hit=ef.contrafold_viterbi(s,verified) && verified==p.states[0].target;
                if (!hit && !verified.empty()) ev.preds[0]=verified;
#endif
                if (!hit) ev.reasons={"EternaFold certification failed"};
            }
        }
        Table pred=pair_table(ev.preds[0]);
        remember(pred);
        Point a{s,pred,bp_distance(pt,pred),score(s,pred)-score(s,pt)};
        if (hit || a.better(best)) {
            best=a;
            out.solved=hit; out.seq=s; out.bp=a.bp; out.gap=std::max(0.,a.gap);
            out.reasons=ev.reasons; out.stage=stage;
            if (hit) stop.store(true);
        }
        emit_wasm_progress(out.evals,out.bp,out.gap,start,stage,out.seq,hit);
        return a;
    }

    // Build a bounded, diverse queue. Score against the current fold and
    // the closest cached competitors, dropping contacts broken by an edit.
    std::vector<Seq> proposals(const Point& cur,int stale) {
        const auto& s=cur.s;
        const auto& pred=cur.pred;
        Table broken,near,units,extras,flags(p.n),touched(g.stems.size());
        for (int i=0;i<p.n;++i) if (pred[i]!=pt[i]) {
            if (pred[i]>i) extras.push_back(i);
            for (int u=std::max(0,i-2);u<=std::min(p.n-1,i+2);++u) flags[u]=1;
            if (pt[i]>=0) touched[g.pair_to_stem[i]]=1;
        }
        std::vector<Counts> counts(g.stems.size());
        std::array<std::vector<std::pair<double,int>>,3> donors;
        for (int h=0;h<int(g.stems.size());++h) {
            const auto& pairs=g.stems[h].pairs;
            for (auto [i,j]:pairs) ++counts[h][kind(s,i)];
            if (touched[h]) {
                broken.push_back(h);
                for (auto [i,j]:pairs) {
                    flags[i]=1;
                    for (int u:{i-1,i+1,j-1,j+1}) if (u>=0 && u<p.n && pt[u]<0) flags[u]=1;
                }
            } else {
                double margin=1.6*counts[h][0]+.5*pairs.size()-cost[h];
                for (auto [i,j]:pairs) if (options[i].size()>1)
                    donors[kind(s,i)].push_back({margin+uniform()-(j-i==4 ? 100. : 0.),i});
            }
        }
        for (auto& pool:donors) std::sort(pool.rbegin(),pool.rend());
        for (int i=0;i<p.n;++i) if (flags[i] || (stale>3 && uniform()<.04)) {
            if (pt[i]<0 && !p.locked[i]) near.push_back(i);
            if (pt[i]>i && options[i].size()>1) units.push_back(i);
        }
        for (auto v:{&units,&broken,&near,&extras}) std::shuffle(v->begin(),v->end(),rng);

        double target=score(s,pt);
        std::vector<std::pair<double,int>> active;
        for (int i=0;i<int(rivals.size());++i) if (rivals[i]!=pred) {
            double v=rival_score(s,rivals[i]);
            if (v>=target-3) active.push_back({v,i});
        }
        std::sort(active.rbegin(),active.rend());
        if (active.size()>5) active.resize(5);
        std::vector<std::pair<double,Seq>> queue;
        std::unordered_set<size_t> batch;
        auto submit=[&](const Seq& cand) {
            if (done() || cand==s) return;
            auto hash=std::hash<Seq>{}(cand);
            if (seen.count(hash) || !batch.insert(hash).second || !legal(cand)) return;
            double v=score(cand,pt), rival=rival_score(cand,pred);
            for (auto [sc,i]:active) rival=std::max(rival,rival_score(cand,rivals[i]));
            int broken_pairs=0;
            for (int i:extras) broken_pairs+=!is_canonical(cand[i],cand[pred[i]]);
            double margin=std::min(6.,v-rival);
            double value=margin+.15*(v-target)+.08*broken_pairs+std::min(1.,.08*stale)*uniform();
            if (margin>0) value+=1;
            if (queue.size()==16 && queue.back().first>=value) return;
            auto where=std::lower_bound(queue.begin(),queue.end(),value,
                [](const auto& a,double b){return a.first>b;});
            queue.insert(where,{value,cand});
            if (queue.size()>16) queue.pop_back();
        };

        // Transfer one pair class from a satisfied, high-margin stem.
        auto donate=[&](Seq& cand,int old,int want) {
            auto& pool=donors[want];
            int n=std::min(10,int(pool.size()));
            if (!n) return false;
            int start=rng()%n;
            for (int k=0;k<n;++k) {
                int d=pool[(start+k)%n].second;
                int o=2*old+(rng()&1);
                for (int a:{o,o^1}) if (allowed(d,left[a]) && allowed(pt[d],right[a])) {
                    put(cand,d,a); return true;
                }
            }
            return false;
        };
        Seq merged=s;
        for (int t=0;t<std::min(12,int(broken.size())) && !done();++t) {
            int h=broken[t];
            for (int trial=0;trial<4;++trial) {
                Seq c=s;
                Counts w=counts[h];
                if (trial>=2) {
                    int old=w[2] && (trial==3 || !w[1]) ? 2 : 1;
                    if (!w[old] || !donate(c,old,0)) continue;
                    ++w[0]; --w[old];
                }
                if (stem(h,w,&c,trial%2 ? .55 : .15,.8,&pred)==impossible) continue;
                submit(c);
                flanks(c,h,trial%2==0);
                submit(c);
                if (!trial) for (auto [i,j]:g.stems[h].pairs) {
                    merged[i]=c[i]; merged[j]=c[j];
                }
            }
        }
        submit(merged);
        // Break off-target contacts in a batch, leaving the intended mate
        // canonical and retaining its pair class, even at a half-lock.
        Seq smash=s;
        for (int i:extras) {
            int j=pred[i];
            for (int u:{i,j}) {
                if (!is_canonical(smash[i],smash[j])) break;
                if (p.locked[u]) continue;
                if (pt[u]<0) {
                    for (char b:Seq("ACGU")) if (!is_canonical(b,smash[pred[u]])) {
                        smash[u]=b; break;
                    }
                } else if (!p.locked[pt[u]] && !is_canonical(smash[pt[u]],smash[pred[u]]))
                    std::swap(smash[u],smash[pt[u]]);
            }
        }
        submit(smash);
        for (int t=0;t<std::min(40,int(near.size()));++t) {
            int u=near[t];
            for (char b:Seq("ACGU")) {
                Seq c=s; c[u]=b; submit(c);
                int j=pred[u];
                if (j>u && pt[j]<0 && !p.locked[j]) for (char z:Seq("ACGU")) {
                    if (!is_canonical(b,z)) { c[j]=z; submit(c); }
                }
            }
        }
        for (int t=0;t<std::min(52,int(units.size())) && !done();++t) {
            int i=units[t], j=pt[i], old=kind(s,i);
            for (int o:options[i]) {
                if (s[i]==left[o] && s[j]==right[o]) continue;
                Seq c=s;
                put(c,i,o);
                if (o/2!=old) {
                    submit(c); // exploit genuine slack
                    if (donate(c,old,o/2)) {
                        submit(c);
                        if (pred[i]!=j) {
                            flanks(c,g.pair_to_stem[i],false);
                            submit(c);
                        }
                    }
                } else {
                    submit(c);
                    if (pt[i+1]==j-1 && !p.locked[i+1] && !p.locked[j-1]) {
                        std::swap(c[i+1],c[j-1]); submit(c);
                    }
                    c=s; put(c,i,o);
                    flanks(c,g.pair_to_stem[i],false);
                    submit(c);
                }
                // A frayed contact can depend on both neighboring mismatch
                // terms. Trial each orientation with both flanks refitted.
                if (pred[i]!=j && pt[i+1]!=j-1) {
                    loop(c,i,false);
                    if (parent[i]>=0) loop(c,parent[i],false);
                    submit(c);
                }
            }
        }
        // Escape neutral plateaus with a few coordinated edits, including
        // within-stem quota exchanges when no external donor exists.
        for (int trial=0;trial<48 && !done();++trial) {
            Seq c=s;
            for (int t=0;t<2+std::min(stale,3);++t) {
                if (!near.empty() && (units.empty() || rng()%3==0))
                    c[near[rng()%near.size()]]=code_base(rng()%4);
                else if (!units.empty()) {
                    int i=units[rng()%units.size()], k=units[rng()%units.size()];
                    int a=kind(c,i), b=kind(c,k);
                    if (rng()%2 && a!=b) {
                        put(c,i,2*b+(rng()&1)); put(c,k,2*a+(rng()&1));
                    } else std::swap(c[i],c[pt[i]]);
                }
            }
            submit(c);
        }
        std::vector<Seq> result;
        for (auto& v:queue) result.push_back(std::move(v.second));
        return result;
    }

    Point repair(Point cur,bool surrogate,int limit) {
        Point local=cur;
        for (int stale=0;!done() && !cur.s.empty() && cur.bp && stale<limit;) {
            auto queue=proposals(cur,stale);
            if (queue.empty()) break;
            Point next;
            for (int i=0;i<std::min(3,int(queue.size())) && !done();++i) {
                Point a=fold(queue[i],"efc_repair",surrogate);
                if (a.better(next)) next=std::move(a);
                if (next.better(cur)) break;
            }
            if (next.s.empty()) break;
            if (next.better(local)) { local=next; stale=0; }
            else ++stale;
            if (next.better(cur) || (stale%3==0 && next.bp<=cur.bp+1)) cur=std::move(next);
        }
        return local;
    }

    void run(const std::vector<Seq>& init,bool polish_only) {
        if (!prepare()) return;
        for (const auto& s:init) {
            if (done()) return;
            fold(s,"efc_build");
        }
        if (polish_only && best.s.empty()) return;
        if (!best.s.empty()) repair(best,false,12);
        int attempt=0,failures=0;
        while (!done()) {
            if (polish_only) {
                int before=out.evals;
                repair(best,false,24);
                if (before==out.evals) break;
                continue;
            }
            Seq s=build(attempt++);
            if (s.empty()) {
                if (++failures>=8) break;
                continue;
            }
            int before=out.evals;
            Point a=fold(s,"efc_build");
            if (attempt==1 && a.bp>20) {
                for (int i=0;i<2 && !done();++i) fold(build(attempt++),"efc_build");
                a=best;
            }
            if (done()) break;
            if (lfe && !a.s.empty() && a.bp>0 && attempt<=3 && p.n<=1200 && deadline-now_sec()>1.) {
                // Use a short, bounded surrogate search. Only the real
                // LinearFoldE path may update the public incumbent.
                double end=deadline;
                deadline=now_sec()+std::min(2.,.16*(end-now_sec()));
                auto alt=repair(fold(a.s,"efc_surr",true),true,4);
                deadline=end;
                if (!alt.s.empty()) {
                    auto exact=fold(alt.s,"efc_surr");
                    if (exact.better(a)) a=std::move(exact);
                }
            }
            if (a.s.empty() || (attempt%2==0 && best.better(a))) a=best;
            repair(a,false,10);
            if (out.evals==before) {
                if (++failures>=8) break;
            } else failures=0;
        }
    }
};
#endif

inline void solve_ef_construct(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                               double deadline, std::atomic<bool>& stop_flag,
                               int worker_id, int seed, SolveOutcome& out,
                               const std::vector<std::string>& init_seqs = {},
                               bool polish_only = false) {
#if !defined(RNANVIL_WASM_V2)
    if (!pz.valid || pz.states.size()!=1 || pz.states[0].has_pk || pz.states[0].type!="single" ||
        (pz.folder!="EternaFold" && pz.folder!="LinearFoldE") || !hub.ef.loaded ||
        !hub.supports(pz) || stop_flag.load() || now_sec()>=deadline) return;
    Builder(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only);
#endif
}

} // namespace rnanvil::ef_construct
