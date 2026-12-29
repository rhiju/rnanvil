#pragma once
#include "solver_mfe.hpp"
#include <array>
#include <climits>
#include <map>

namespace rnanvil::coupled_cp {

using IDs = std::vector<int>;
using Row = std::array<int,6>;
using Counts = std::array<int,7>; // GC, AU, GU, A, C, G, U

class CoupledBlockCP {
public:
    struct Unit {
        int i, j, size = 0;
        char a[6]{}, b[6]{};
        Counts count[6]{};
        Row edits{};
        void put(std::string& s, int v) const {
            s[i] = a[v];
            if (j >= 0) s[j] = b[v];
        }
    };
    struct Factor {
        IDs vars, values; // mixed radix, last unit varies fastest
        int upper(const IDs& d, const std::vector<Unit>& units, int k=0, int idx=0) const {
            if (k == int(vars.size())) return values[idx];
            int u = vars[k], best = INT_MIN;
            for (int m=d[u]; m; m &= m-1)
                best = std::max(best,upper(d,units,k+1,idx*units[u].size+__builtin_ctz(m)));
            return best;
        }
    };
    struct Cut {
        int offset = 0, rhs = 1;
        bool hard = true;
        std::vector<Row> coef;
        std::vector<Factor> factors;
        std::vector<std::pair<int,int>> conditional;
    };
    struct Result { std::string seq; long long score, slack; };
    std::vector<Unit> units;
    std::vector<Cut> cuts;
    Counts lo{}, hi{};
    int cap = 500, edit_penalty = 120, slack_penalty = 24;
    int nodes = 0, node_limit = 12000, keep = 6;
    bool truncated = false;
    std::vector<Result> best;
    std::string base;
    IDs owner;

    CoupledBlockCP(const Puzzle& p, const TargetGraph& g, const std::string& s,
                   const IDs& positions) : base(s), owner(p.n,-1) {
        const auto& c = p.con;
        lo = {c.min_gc,c.min_au,c.min_gu};
        hi = {c.max_gc,c.max_au,c.max_gu,p.n,p.n,p.n,p.n};
        for (auto& h : hi) if (h < 0) h=p.n;
        int pairs = int(g.pairs_0.size());
        if (int(s.size())!=p.n || pairs<c.min_pairs || (c.max_pairs>=0 && pairs>c.max_pairs)) {
            valid=false;
            return;
        }
        IDs active(p.n);
        for (int i : positions) if (i>=0 && i<p.n) active[i]=1;
        for (int i=0;i<p.n;++i) {
            int j=g.pt0[i];
            if (j>=0 && j<i) continue;
            Unit u{};
            u.i=i; u.j=j;
            bool free=active[i] || (j>=0 && active[j]);
            for (int k=0;k<(j<0?4:6);++k) {
                char a=j<0?code_base(k):"GCAUGU"[k], b=j<0?0:"CGUAUG"[k];
                if ((p.locked[i] && a!=p.begin_seq[i]) ||
                    (j>=0 && p.locked[j] && b!=p.begin_seq[j])) continue;
                int edits=(a!=s[i])+(j>=0 && b!=s[j]);
                if (!free && edits) continue;
                int v=u.size++;
                u.a[v]=a; u.b[v]=b; u.edits[v]=edits;
                ++u.count[v][3+base_code(a)];
                if (j>=0) { ++u.count[v][k/2]; ++u.count[v][3+base_code(b)]; }
            }
            if (!u.size) { valid=false; return; }
            if (u.size==1 && !u.edits[0]) {
                for (int k=0;k<7;++k) fixed[k]+=u.count[0][k];
            } else {
                owner[i]=int(units.size());
                if (j>=0) owner[j]=owner[i];
                units.push_back(u);
            }
        }
        // A forbidden window is a clause of "unit differs from this base".
        for (int b=0;b<4;++b) {
            int len=c.max_consec[b];
            if (len<=0) continue;
            for (int i=0;i<=p.n-len;++i) {
                std::vector<std::pair<int,int>> clause;
                bool safe=false;
                for (int q=i;q<i+len && !safe;++q) {
                    int id=owner[q];
                    if (id<0) { safe=base_code(s[q])!=b; continue; }
                    auto& u=units[id];
                    int mask=0;
                    for (int v=0;v<u.size;++v)
                        if (base_code(q==u.i?u.a[v]:u.b[v])!=b) mask|=1<<v;
                    if (mask==(1<<u.size)-1) safe=true;
                    else if (mask) clause.emplace_back(id,mask);
                }
                if (!safe) runs.push_back(std::move(clause));
            }
        }
    }

    Cut& add_cut(int offset=0, int rhs=1, bool hard=true) {
        cuts.push_back({offset,rhs,hard,std::vector<Row>(units.size()),{},{}});
        return cuts.back();
    }

    void solve(double deadline, const std::atomic<bool>& stop) {
        best.clear(); nodes=0; truncated=false;
        end=deadline; flag=&stop;
        if (!valid || keep<=0 || expired()) return;
        IDs d, hint;
        degree.assign(units.size(),0);
        for (int i=0;i<int(units.size());++i) {
            auto& u=units[i];
            d.push_back((1<<u.size)-1);
            int h=0;
            for (int v=0;v<u.size;++v) if (!u.edits[v]) h=1<<v;
            hint.push_back(h);
            for (auto& r:cuts)
                for (int v=1;v<u.size;++v)
                    if (r.coef[i][v]!=r.coef[i][0]) { ++degree[i]; break; }
        }
        for (auto& r:cuts) for (auto& f:r.factors) for (int i:f.vars) ++degree[i];
        if (std::find(hint.begin(),hint.end(),0)==hint.end()) visit(hint);
        visit(d);
    }

private:
    Counts fixed{};
    bool valid=true;
    double end=0;
    const std::atomic<bool>* flag=nullptr;
    IDs degree;
    std::vector<std::vector<std::pair<int,int>>> runs;

    bool expired() {
        return truncated = (truncated || flag->load() || now_sec()>=end);
    }

    bool propagate(IDs& d) {
        bool changed;
        do {
            if (expired()) return false;
            changed=false;
            for (int k=0;k<7;++k) {
                if (!lo[k] && hi[k]>=int(base.size())) continue;
                int low=fixed[k], high=low;
                IDs mn(d.size(),2), mx(d.size());
                for (int i=0;i<int(d.size());++i) {
                    for (int m=d[i];m;m&=m-1) {
                        int c=units[i].count[__builtin_ctz(m)][k];
                        mn[i]=std::min(mn[i],c); mx[i]=std::max(mx[i],c);
                    }
                    low+=mn[i]; high+=mx[i];
                }
                if (low>hi[k] || high<lo[k]) return false;
                for (int i=0;i<int(d.size());++i) if (mn[i]!=mx[i]) {
                    for (int m=d[i];m;m&=m-1) {
                        int v=__builtin_ctz(m), c=units[i].count[v][k];
                        if (low-mn[i]+c>hi[k] || high-mx[i]+c<lo[k]) {
                            d[i]&=~(1<<v); changed=true;
                        }
                    }
                    if (!d[i]) return false;
                }
            }
            for (const auto& clause:runs) {
                int last=-1, mask=0;
                for (auto [i,bits]:clause) if (d[i]&bits) {
                    if (last>=0) { last=-2; break; }
                    last=i; mask=bits;
                }
                if (last==-1) return false;
                if (last>=0 && (d[last]&~mask)) { d[last]&=mask; changed=true; }
            }
        } while (changed);
        return true;
    }

    // A Vienna energy inequality applies only while all rival pairs exist.
    bool can_break(const Cut& r,const IDs& d) const {
        auto letter=[&](int i,int v) {
            int u=owner[i];
            return u<0 ? base[i] : units[u].i==i ? units[u].a[v] : units[u].b[v];
        };
        for (auto [i,j]:r.conditional) {
            int a=owner[i], b=owner[j];
            for (int m=a<0?1:d[a];m;m&=m-1)
                for (int n=b<0?1:d[b];n;n&=n-1)
                    if (!is_canonical(letter(i,__builtin_ctz(m)),letter(j,__builtin_ctz(n)))) return true;
        }
        return false;
    }

    void visit(IDs d) {
        if (nodes>=node_limit) { truncated=true; return; }
        ++nodes;
        if (!propagate(d)) return;
        int pick=-1, edits=0;
        for (int i=0;i<int(d.size());++i) {
            int e=2;
            for (int m=d[i];m;m&=m-1) e=std::min(e,units[i].edits[__builtin_ctz(m)]);
            edits+=e;
            int n=__builtin_popcount(d[i]);
            if (n>1 && (pick<0 || n<__builtin_popcount(d[pick]) ||
                (n==__builtin_popcount(d[pick]) && degree[i]>degree[pick]))) pick=i;
        }
        long long worst=cap, slack=0;
        std::array<long long,6> rank{};
        for (const auto& r:cuts) {
            if (can_break(r,d)) continue;
            long long ub=r.offset;
            for (int i=0;i<int(d.size());++i) {
                int top=INT_MIN;
                for (int m=d[i];m;m&=m-1) top=std::max(top,r.coef[i][__builtin_ctz(m)]);
                ub+=top;
            }
            for (auto& f:r.factors) {
                if (expired()) return;
                if (pick<0 || std::find(f.vars.begin(),f.vars.end(),pick)==f.vars.end()) {
                    ub+=f.upper(d,units);
                    continue;
                }
                // Rank words by the best completion of incident score tables.
                int top=INT_MIN, saved=d[pick];
                for (int m=saved;m;m&=m-1) {
                    int v=__builtin_ctz(m);
                    d[pick]=1<<v;
                    int value=f.upper(d,units);
                    rank[v]+=value;
                    top=std::max(top,value);
                }
                d[pick]=saved;
                ub+=top;
            }
            if (expired() || (r.hard && ub<r.rhs)) return;
            worst=std::min(worst,ub);
            slack+=std::max(0LL,r.rhs-ub);
            if (pick>=0) for (int v=0;v<units[pick].size;++v) rank[v]+=r.coef[pick][v];
        }
        long long score=worst-1LL*edit_penalty*edits-slack_penalty*slack;
        if (int(best.size())==keep && score<=best.back().score) return;
        if (pick<0) {
            auto s=base;
            for (int i=0;i<int(d.size());++i) units[i].put(s,__builtin_ctz(d[i]));
            for (auto& b:best) if (s==b.seq) return;
            auto it=best.begin();
            while (it!=best.end() && it->score>=score) ++it;
            best.insert(it,{std::move(s),score,slack});
            if (int(best.size())>keep) best.pop_back();
            return;
        }
        IDs order;
        for (int m=d[pick];m;m&=m-1) {
            int v=__builtin_ctz(m);
            rank[v]-=edit_penalty*units[pick].edits[v];
            order.push_back(v);
        }
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return rank[a]>rank[b];});
        for (int v:order) {
            if (truncated) return;
            d[pick]=1<<v;
            visit(d);
        }
    }
};

// Positions use -1 and n as the exterior sentinel. Cancel shared terms
// before enumerating tables so distant unchanged loops cost no DFS work.
struct EFGap {
    enum Kind { Constant, Pair, A, B, Stack, Bulge, Interior };
    using Key = std::tuple<Kind,IDs,double>;
    std::map<Key,int> terms;
    void add(const EternaFoldParams& e, const IDs& pt, int sign) {
        int n=int(pt.size());
        auto term=[&](Kind k,IDs pos,double c=0) { terms[{k,pos,c}]+=sign; };
        for (int i=-1;i<n;++i) {
            if (i>=0 && pt[i]<=i) continue;
            int j=i<0?n:pt[i], gap=0;
            IDs branches;
            for (int h=i+1;h<j;++h) {
                if (pt[h]<0) ++gap;
                else { branches.push_back(h); h=pt[h]; }
            }
            if (i>=0) term(Pair,{i,j});
            if (i>=0 && branches.empty())
                term(B,{i,j,i+1,j-1},e.hp[std::min(gap,int(e.hp.size())-1)]);
            else if (i>=0 && branches.size()==1) {
                int k=branches[0], h=pt[k], a=k-i-1, b=j-h-1;
                if (!gap) term(Stack,{i,j,k,h});
                else {
                    term(B,{i,j,i+1,j-1},e.sl[a][b]);
                    term(B,{h,k,h+1,k-1});
                    if (gap==1) term(Bulge,{a?i+1:j-1});
                    if (a==1 && b==1) term(Interior,{i+1,j-1});
                }
            } else {
                if (i<0) term(Constant,{},gap*e.eu);
                else term(A,{i,j,i+1,j-1},e.mb+e.mp+gap*e.mu);
                for (int k:branches) term(A,{pt[k],k,pt[k]+1,k-1},i<0?e.ep:e.mp);
            }
        }
    }

    bool compile(CoupledBlockCP& cp, CoupledBlockCP::Cut& cut, const EternaFoldParams& e,
                 bool lf, double end, const std::atomic<bool>& stop) const {
        std::string seq=cp.base;
        for (const auto& entry:terms) if (entry.second) {
            int mult=entry.second;
            const auto& key=entry.first;
            if (stop.load() || now_sec()>=end) return false;
            auto kind=std::get<0>(key);
            const auto& pos=std::get<1>(key);
            double c=std::get<2>(key);
            CoupledBlockCP::Factor f;
            for (int i:pos) if (i>=0 && i<int(seq.size())) {
                int id=cp.owner[i];
                if (id>=0 && std::find(f.vars.begin(),f.vars.end(),id)==f.vars.end())
                    f.vars.push_back(id);
            }
            auto enumerate=[&](auto&& self,int k)->void {
                if (k<int(f.vars.size())) {
                    auto& u=cp.units[f.vars[k]];
                    for (int v=0;v<u.size;++v) { u.put(seq,v); self(self,k+1); }
                    return;
                }
                int x[4]={4,4,4,4};
                for (int t=0;t<int(pos.size());++t)
                    if (pos[t]>=0 && pos[t]<int(seq.size())) x[t]=base_code(seq[pos[t]]);
                int a=x[0], b=x[1], l=x[2], r=x[3];
                double val=c;
                switch (kind) {
                    case Constant: break;
                    case Pair: val+=e.bp[a][b]; break;
                    case Bulge: val+=e.bul[a]; break;
                    case Interior: val+=e.in11[a][b]; break;
                    case A: val+=e.v64_A[a][b][l][r]; break;
                    case B: val+=e.v64_B[a][b][l][r]; break;
                    case Stack: val+=(lf && a==1 && b==2 && l==3 && r==0) ?
                                    .4696145329 : e.stack[a][b][l][r]; break;
                }
                f.values.push_back(mult*int(std::round(1000*val)));
            };
            enumerate(enumerate,0);
            if (f.vars.empty()) cut.offset+=f.values[0];
            else if (f.vars.size()==1) {
                for (int v=0;v<int(f.values.size());++v) cut.coef[f.vars[0]][v]+=f.values[v];
            } else cut.factors.push_back(std::move(f));
        }
        return true;
    }
};

} // namespace rnanvil::coupled_cp

namespace rnanvil::cegar_lns {

using Indices = std::vector<int>;
using State = u1::PolisherState;

// The left endpoint names a unit. A half lock restricts the *word*, so
// G:* and U:* can still change their partner and hence their quota class.
struct Word {
    char a, b;
    int kind;
};

struct Unit {
    int i, j, size = 0;
    Word words[6]{};

    Unit(const Puzzle& p, int left, int right) : i(left), j(right) {
        for (int k = 0; k < (j < 0 ? 4 : 6); ++k) {
            char a = j < 0 ? code_base(k) : "GCAUGU"[k];
            char b = j < 0 ? 0 : "CGUAUG"[k];
            if (p.locked[i] && a != p.begin_seq[i]) continue;
            if (j >= 0 && p.locked[j] && b != p.begin_seq[j]) continue;
            words[size++] = {a, b, j < 0 ? -1 : k / 2};
        }
    }
    void put(std::string& s, const Word& w) const {
        s[i] = w.a;
        if (j >= 0) s[j] = w.b;
    }
    Word read(const std::string& s) const {
        return {s[i], j < 0 ? char(0) : s[j], j < 0 ? -1 : pair_kind(s[i], s[j])};
    }
};

struct Cut {
    Indices pt;
    std::vector<short> pt1;
    std::vector<std::pair<int,int>> extra;
    std::vector<char> support;
    double bonus = 0;

    // A changed branch affects its own loop and the loop containing it.
    // Include the entire boundary of each such loop (including dangles).
    // Other loops cancel in the energy difference.
    void mark(const Indices& a, const Indices& b) {
        int n = int(a.size());
        Indices owner(n), stack{n};
        std::vector<char> changed(n + 1);
        for (int i = 0; i < n; ++i) {
            if (a[i] >= 0 && a[i] < i) stack.pop_back();
            owner[i] = stack.back();
            if (a[i] > i) {
                if (a[i] != b[i]) changed[i] = changed[owner[i]] = 1;
                stack.push_back(i);
            }
        }
        for (int i = 0; i < n; ++i)
            if (changed[owner[i]] || (a[i] >= 0 && changed[std::min(i,a[i])]))
                support[i] = 1;
    }
};

struct RivalSearch {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    double deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    u1::ExactQuota quota;
    std::vector<LoopMotif> motifs;
    std::vector<Indices> touching;
    std::vector<double> need, donor;
    u1::SingleVContext ctx;
    std::vector<Unit> units;
    Indices index;
    std::deque<Cut> cuts;
    std::vector<State> elite;
    std::unordered_set<std::string> seen;
    double target_bonus;
    double fold_seconds = 0;

    RivalSearch(const Puzzle& puzzle, const TargetGraph& graph, EngineHub& engine, double end,
           std::atomic<bool>& flag, SolveOutcome& result, uint64_t seed)
        : p(puzzle), g(graph), hub(engine), deadline(end), stop(flag), out(result), rng(seed),
          quota(u1::ExactQuota::build(p,g)), motifs(build_loop_motifs(p,g)), touching(p.n),
          ctx(p,g,quota,motifs,touching,need,donor,hub,p.folder=="Vienna",stop,&out.evals,
              p.folder=="Vienna" ? u1::ENG_V1 : p.folder=="Vienna2" ? u1::ENG_V2 : u1::ENG_EF,true),
          index(p.n), target_bonus(ctx.is_ef ? 0 : state_bonus_mag(g.pt0,p.states[0])) {
        build_pair_leverage(p,g,need,donor);
        for (int i = 0; i < p.n; ++i) {
            int j = g.pt0[i];
            if (j >= 0 && j < i) continue;
            index[i] = int(units.size());
            if (j >= 0) index[j] = index[i];
            units.emplace_back(p,i,j);
        }
        for (int k = 0; k < int(motifs.size()); ++k) {
            const auto& m = motifs[k];
            for (int i : {m.i,m.j,m.p,m.q}) if (i >= 0) touching[i].push_back(k);
            for (int i : m.loop_pos) touching[i].push_back(k);
            for (int i : m.child_lefts) {
                touching[i].push_back(k);
                touching[g.pt0[i]].push_back(k);
            }
        }
    }

    bool done() const { return stop.load() || now_sec() >= deadline; }

    // EF target_score uses a bounded internal-loop table. A splice
    // can expose a long single-child loop absent from either input.
    static bool ef_loops_fit(const Indices& pt) {
        for (int i = 0; i < int(pt.size()); ++i) if (pt[i] > i) {
            int children = 0, gap = 0;
            for (int k = i+1; k < pt[i]; ++k) {
                if (pt[k] < 0) ++gap;
                else { ++children; k = pt[k]; }
            }
            if (children == 1 && gap > 30) return false;
        }
        return true;
    }

    void add_cut(const Indices& pt) {
        if (pt == g.pt0 || (ctx.is_ef && !ef_loops_fit(pt))) return;
        for (const auto& r : cuts) if (pt == r.pt) return;
        if (cuts.size() == 64) cuts.pop_back();
        cuts.emplace_front();
        auto& r = cuts.front();
        r.pt = pt;
        r.support.resize(p.n);
        r.mark(pt,g.pt0);
        r.mark(g.pt0,pt);
        if (!ctx.is_ef) {
            Vienna1Engine::pt0_to_pt1(pt,r.pt1);
            r.bonus = state_bonus_mag(pt,p.states[0]);
        }
        for (int i = 0; i < p.n; ++i)
            if (pt[i] > i && pt[i] != g.pt0[i]) r.extra.emplace_back(i,pt[i]);
    }

    // Split disjoint changes at common enclosing pairs and at gaps between
    // non-overlapping intervals. Each splice is itself a nested structure.
    void learn(const Indices& pt) {
        Indices owners{p.n}, last(p.n + 1,-1), group(p.n + 1);
        std::vector<Indices> clusters;
        for (int i = 0; i < p.n; ++i) {
            int a = g.pt0[i], b = pt[i];
            if (a == b) {
                if (a > i) owners.push_back(i);
                else if (a >= 0) owners.pop_back();
                continue;
            }
            int u = owners.back();
            if (i > last[u]) {
                group[u] = int(clusters.size());
                clusters.emplace_back();
            }
            last[u] = std::max({last[u],a,b});
            clusters[group[u]].push_back(i);
        }
        if (clusters.size() > 1) for (const auto& c : clusters) {
            auto local = g.pt0;
            for (int i : c) local[i] = pt[i];
            add_cut(local);
        }
        add_cut(pt);
    }

    double energy(const std::string& s, Cut* r = nullptr) {
        const auto& pt = r ? r->pt : g.pt0;
        if (ctx.is_ef) return -hub.ef.target_score_ws(s,pt,ctx.ef_x,ctx.ef_tid);
        if (!(ctx.is_v1 ? hub.v1.has_energy_pt() : hub.v2.has_energy_pt()))
            return hub.state_energy(p,s,0,r ? brackets_from_pt(pt) : p.states[0].target);
        if (!r) Vienna1Engine::encode_seq(s,ctx.S,ctx.S1);
        return ctx.energy_cc(s,r ? r->pt1.data() : ctx.target_pt1.data()) * .01
               - (r ? r->bonus : target_bonus);
    }

    // Target pairs are canonical by construction. A single broken extra
    // pair discharges the cut without an energy call. Encode once per batch.
    bool passes(const std::string& s, const std::vector<Cut*>& bank, double limit,
                double& worst) {
        double et = 0;
        bool encoded = false;
        for (Cut* r : bank) {
            bool broken = false;
            for (auto [a,b] : r->extra)
                if (!is_canonical(s[a],s[b])) { broken = true; break; }
            if (broken) continue;
            if (!encoded) { et = energy(s); encoded = true; }
            double gap = et - energy(s,r);
            if (gap >= limit) return false;
            worst = std::max(worst,gap);
        }
        return true;
    }

    bool legal(const std::string& s) const {
        if (int(s.size()) != p.n) return false;
        for (int i = 0; i < p.n; ++i)
            if (base_code(s[i]) < 0 || (p.locked[i] && s[i] != p.begin_seq[i])) return false;
        return quota.total_viol(p,g,s) == 0;
    }

    void evaluate(const std::string& s, const char* stage) {
        if (done() || now_sec()+fold_seconds>=deadline || !legal(s) || !seen.insert(s).second) return;
        if (seen.size() > 32768) seen.clear();
        double started=now_sec();
        auto ev = hub.evaluate(p,s,false,&ctx.vws);
        fold_seconds=std::max(fold_seconds,1.1*(now_sec()-started));
        ++out.evals;
        if (ev.bp == 0) {
            if (done()) return;
            ev = hub.evaluate(p,s);
            ++out.evals;
        }
        bool solved = ev.solved && ev.bp == 0;
        if (solved || out.seq.empty() || ev.bp < out.bp || (ev.bp == out.bp && ev.gap < out.gap)) {
            out.seq = s;
            out.bp = ev.bp;
            out.gap = ev.gap;
            out.reasons = ev.reasons;
            out.stage = stage;
            out.solved = solved;
        }
        if (solved) { stop.store(true); return; }
        if (ev.preds.empty() || int(ev.preds[0].size()) != p.n || !ev.bp) return;
        State st;
        st.seq = s;
        st.pred = ev.preds[0];
        st.pred_pt = pair_table(st.pred);
        st.bp = ev.bp;
        st.gap = ev.gap;
        st.tviol = 0;
        st.et = ev.e_targets[0];
        learn(st.pred_pt);
        auto it = elite.begin();
        while (it != elite.end() && ctx.better(*it,st)) ++it;
        elite.insert(it,std::move(st));
        if (elite.size() > 20) elite.pop_back();
    }

    // A preceding member of the same batch may have added a new cut.
    void rescreen(const std::string& s, const Indices& active, double limit, const char* stage) {
        std::vector<Cut*> bank;
        for (auto& r : cuts) {
            for (int id : active) {
                const auto& u = units[id];
                if (r.support[u.i] || (u.j >= 0 && r.support[u.j])) {
                    bank.push_back(&r);
                    break;
                }
            }
        }
        double gap = -.5;
        if (passes(s,bank,limit,gap)) evaluate(s,stage);
    }
};
} // namespace rnanvil::cegar_lns

namespace rnanvil::coupled_cp {
enum class Mode { LNS, P99, Motif, EF };
using cegar_lns::RivalSearch;
using cegar_lns::State;

// Capture nearby suboptimal structures by removing a pair from the actual
// MFE and scoring the resulting nested fold on the same sequence.
inline void alternatives(RivalSearch& x, const State& st, double end) {
    double mfe=x.hub.state_energy(x.p,st.seq,0,st.pred);
    int kept=0;
    for (int i=0;i<x.p.n && kept<5;++i) {
        if (x.done() || now_sec()>=end) return;
        int j=st.pred_pt[i];
        if (j<=i) continue;
        auto pt=st.pred_pt;
        pt[i]=pt[j]=-1;
        if (pt==x.g.pt0 || (x.ctx.is_ef && !RivalSearch::ef_loops_fit(pt))) continue;
        double delta=x.hub.state_energy(x.p,st.seq,0,brackets_from_pt(pt))-mfe;
        if (delta<=1.00001) { x.add_cut(pt); ++kept; }
    }
}

inline IDs neighborhood(RivalSearch& x,const State& st,int limit) {
    IDs active, defects, rest;
    std::vector<bool> used(x.units.size());
    auto take=[&](int i) {
        if (i<0 || i>=x.p.n) return;
        int id=x.index[i];
        auto& u=x.units[id];
        if (used[id] || u.size<2) return;
        int cost=(!x.p.locked[u.i])+(u.j>=0 && !x.p.locked[u.j]);
        if (cost>limit) return;
        used[id]=true;
        limit-=cost;
        active.push_back(u.i);
    };
    for (int i=0;i<x.p.n;++i) {
        if (x.g.pt0[i]!=st.pred_pt[i]) defects.push_back(i);
        rest.push_back(i);
    }
    std::shuffle(defects.begin(),defects.end(),x.rng);
    for (int i:defects) { take(i); take(st.pred_pt[i]); }
    for (int k=1;k<=3;++k) for (int i:defects) {
        take(i-k); take(i+k);
        if (i>=k) take(st.pred_pt[i-k]);
        if (i+k<x.p.n) take(st.pred_pt[i+k]);
    }
    std::shuffle(rest.begin(),rest.end(),x.rng);
    if (x.quota.qb.has_pair_bounds) for (int i:rest) if (x.g.pt0[i]>=0) take(i);
    for (int i:rest) take(i);
    return active;
}

inline bool build_tables(RivalSearch& x, CoupledBlockCP& cp, const State& st,
                         double end, bool strict, bool clamp, Mode mode) {
    auto timed_out=[&]{return x.stop.load() || now_sec()>=end;};
    auto& s=st.seq;
    // Always include the parent MFE, even if it is old in the FIFO.
    std::vector<cegar_lns::Cut*> bank;
    for (auto& r:x.cuts) if (r.pt==st.pred_pt) bank.push_back(&r);
    for (auto& r:x.cuts) if (r.pt!=st.pred_pt && bank.size()<12) bank.push_back(&r);
    if (bank.empty()) return false;
    if (clamp) { bank.resize(1); cp.cap=1000000; cp.edit_penalty=0; }
    else if (mode==Mode::P99) cp.edit_penalty=10+int(x.rng()%50);
    else if (!x.ctx.is_ef) cp.edit_penalty=30;
    for (auto* r:bank) {
        // On stalled rounds let EF improve a negative margin while retaining
        // its exact capped-margin objective. Reimpose strict cuts next round.
        int rhs=strict?1:0;
        if (!strict && x.ctx.is_ef && st.bp>2 && mode!=Mode::P99) rhs=-1000000000;
        auto& cut=cp.add_cut(0,rhs,mode!=Mode::P99 && (strict || x.ctx.is_ef || clamp));
        if (x.ctx.is_ef) {
            EFGap gap;
            gap.add(x.hub.ef,x.g.pt0,1);
            gap.add(x.hub.ef,r->pt,-1);
            if (!gap.compile(cp,cut,x.hub.ef,x.p.folder=="LinearFoldE",end,x.stop)) return false;
        } else {
            cut.conditional=r->extra;
            // Incompatible old rivals remain conditional canonicality breakers.
            auto margin=[&](const std::string& seq) {
                for (auto [i,j]:r->extra) if (!is_canonical(seq[i],seq[j])) return 0;
                double et=x.energy(seq);
                return int(std::round(1000*(x.energy(seq,r)-et)));
            };
            cut.offset=margin(s);
            auto seq=s;
            for (int i=0;i<int(cp.units.size());++i) {
                auto& u=cp.units[i];
                if (!r->support[u.i] && (u.j<0 || !r->support[u.j])) continue;
                for (int v=0;v<u.size;++v) {
                    if (timed_out()) return false;
                    if (!u.edits[v]) continue;
                    u.put(seq,v);
                    cut.coef[i][v]=margin(seq)-cut.offset;
                }
                seq[u.i]=s[u.i];
                if (u.j>=0) seq[u.j]=s[u.j];
            }
        }
    }
    return !timed_out();
}

inline void rounds(RivalSearch& x,Mode mode,double until) {
    constexpr int sizes[]={12,24,40,56};
    int stall=0;
    for (int round=0;!x.elite.empty() && !x.done() && now_sec()<until;++round) {
        auto parent=x.elite[round%3==2?x.rng()%x.elite.size():0];
        int old=x.elite.front().bp;
        int size=sizes[std::min(3,stall)];
        if (mode==Mode::P99) size=std::min(112,2*size);
        if (mode==Mode::Motif && x.p.n<=55) size=x.p.n;
        double end=std::min(until,now_sec()+.010+.001*size);
        auto active=neighborhood(x,parent,size);
        if (active.empty()) return;
        if (round%4==0 && !x.done() && now_sec()<end) alternatives(x,parent,end);
        x.learn(parent.pred_pt);
        CoupledBlockCP cp(x.p,x.g,parent.seq,active);
        bool clamp=mode==Mode::Motif && round%4==1 && !x.ctx.is_ef;
        if (build_tables(x,cp,parent,end,clamp || round%3!=2,clamp,mode)) {
            cp.solve(end,x.stop);
            if (clamp) {
                // Re-rank the linearized proposals by the actual joint ΔΔG.
                for (auto& r:x.cuts) if (r.pt==parent.pred_pt) {
                    for (auto& b:cp.best) {
                        if (x.done() || now_sec()>=until) return;
                        double gap=-1e6;
                        x.passes(b.seq,{&r},1e6,gap);
                        b.score=std::llround(-1000*gap);
                    }
                    std::stable_sort(cp.best.begin(),cp.best.end(),
                        [](const auto& a,const auto& b){return a.score>b.score;});
                    break;
                }
            }
            for (auto& b:cp.best) {
                if (x.done() || now_sec()>=until) return;
                x.evaluate(b.seq,clamp?"cegar_ddg":mode==Mode::P99?"p99_cp":
                           x.ctx.is_ef?"ef_cegar_sat":"lns_rival_cuts");
            }
        }
        stall=x.elite.front().bp<old?0:stall+1;
    }
}

inline void solve_lns_rival_cuts(const Puzzle& p,const TargetGraph& g,EngineHub& hub,
                                double deadline,std::atomic<bool>& stop,int worker,int seed,
                                SolveOutcome& out,const std::vector<std::string>& init={},
                                bool polish_only=false) {
    if (out.solved || stop.load() || now_sec()>=deadline || !p.valid ||
        p.states.size()!=1 || p.states[0].has_pk || p.con.req_pseudoknot ||
        (p.folder!="Vienna" && p.folder!="Vienna2" && p.folder!="EternaFold" &&
         p.folder!="LinearFoldE") || !hub.supports(p)) return;
    RivalSearch x(p,g,hub,deadline,stop,out,uint64_t(seed)+uint64_t(worker)*1000003);
    if (x.ctx.is_ef && (!hub.ef.loaded || !x.ef_loops_fit(g.pt0))) return;
    for (auto& u:x.units) if (!u.size) return;
    auto start=[&](std::string s) {
        if (x.done() || int(s.size())!=p.n) return;
        if (!x.legal(s)) s=u1::repair_seed_to_feasible(s,x.ctx,0,x.rng,false);
        x.evaluate(s,"lns_init");
    };
    for (auto& s:init) start(s);
    if (init.empty() || !polish_only) {
        if (x.elite.empty() && (p.n<=250 || x.legal(p.begin_seq))) start(p.begin_seq);
        for (int k=0;k<5 && (x.elite.empty() || (init.empty() && p.n<=250)) && !x.done();++k)
            start(make_quota_opening(p,g,x.rng,k));
    }
    rounds(x,x.ctx.is_ef?Mode::EF:Mode::LNS,deadline);
}
} // namespace rnanvil::coupled_cp
