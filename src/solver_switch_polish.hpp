#pragma once
#include "solver_mfe.hpp"
#include <cctype>
#include <tuple>

namespace rnanvil::sw_polish {

using Seq = std::string;
using Options = std::vector<Seq>;
using IDs = std::vector<int>;

struct State {
    Seq seq;
    EvalResult ev;
    auto key() const { return std::make_pair(ev.bp,ev.gap); }
};

struct Rival {
    Seq structure;
    std::vector<std::pair<int,int>> pairs;
};

struct Search {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    double deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    std::mt19937_64 rng;
    double start = now_sec();
    IDs required, index, donors;
    std::vector<Options> assignments;
    std::vector<std::deque<Rival>> banks;
    std::unordered_set<Seq> folded;
    State best;
    QuotaBounds bounds;

    Search(const Puzzle& p, const TargetGraph& g, EngineHub& hub, double deadline,
           std::atomic<bool>& stop, int worker, int seed, SolveOutcome& out)
        : p(p),g(g),hub(hub),deadline(deadline),stop(stop),out(out),
          rng(uint64_t(seed)+0x9e3779b97f4a7c15ULL*worker),index(p.n),
          assignments(g.comps.size()),banks(p.states.size()),bounds(QuotaBounds::build(p,g)) {
        for (int k=0; k<(int)p.states.size(); ++k) if (p.is_state_required(k)) required.push_back(k);
        for (const auto& c : g.comps)
            for (int i=0; i<(int)c.nodes.size(); ++i) index[c.nodes[i]]=i;
    }

    bool done() const { return stop.load() || now_sec()>=deadline; }
    int violations(const Seq& s) const {
        // Judge counts pairs in prediction zero. Its target is a valid
        // pre-fold proxy only if SHAPE requires that state.
        if (p.is_state_required(0)) return constraint_violation_count(p,s,g.pt0);
        int runs=0;
        check_consec_ok(s,p.con.max_consec,&runs);
        return runs;
    }
    Seq read(const Seq& s, int id) const {
        Seq local;
        for (int u : g.comps[id].nodes) local.push_back(s[u]);
        return local;
    }
    void write(Seq& s, int id, const Seq& local) const {
        const auto& nodes=g.comps[id].nodes;
        for (size_t j=0; j<nodes.size(); ++j) s[nodes[j]]=local[j];
    }
    bool compatible(const Seq& local, int u, char b) const {
        for (int v : g.union_adj[u]) if (local[index[v]] && !is_canonical(b,local[index[v]])) return false;
        return true;
    }

    // With a fixed polarity the only forbidden cross-edge is A-C. Locked
    // A/C bases force all their neighbors to U/G. G and U always have
    // support, so after propagation each partial assignment can be extended.
    bool prepare() {
        for (int id=0; id<(int)g.comps.size(); ++id) {
            const auto& c=g.comps[id];
            if (!c.bipartite || done()) return false;
            int n=c.nodes.size();
            auto& opts=assignments[id];
            for (int flip=0; flip<=(int)c.is_free; ++flip) {
                Seq local(n,0);
                for (int j=0; j<n; ++j) {
                    int u=c.nodes[j];
                    if (p.locked[u]) local[j]=p.begin_seq[u];
                }
                for (int u : c.nodes)
                    if (p.locked[u] && !compatible(local,u,p.begin_seq[u])) return false;
                if (n>24) {
                    // A guaranteed compatible backbone for seed repair and
                    // polarity changes. Never descend a giant component.
                    for (int j=0; j<n; ++j) if (!local[j]) local[j]=(c.color[j]^flip)?'U':'G';
                    opts.push_back(local);
                    continue;
                }
                size_t limit=c.is_free && flip==0 ? 128 : 256;
                auto dfs = [&](auto& self, int j) -> void {
                    if (opts.size()>=limit) return;
                    if (j==n) { opts.push_back(local); return; }
                    int u=c.nodes[j];
                    if (p.locked[u]) { self(self,j+1); return; }
                    const char* domain=(c.color[j]^flip)?"CU":"GA";
                    for (; *domain; ++domain) if (compatible(local,u,*domain)) {
                        local[j]=*domain;
                        self(self,j+1);
                        local[j]=0;
                    }
                };
                dfs(dfs,0);
            }
            if (opts.empty()) return false;
            if (bounds.has_pair_bounds && p.is_state_required(0) && movable(id))
                for (int u : c.nodes) if (g.pt0[u]>u) { donors.push_back(id); break; }
        }
        std::stable_sort(donors.begin(),donors.end(),[&](int i,int j){
            return g.comps[i].nodes.size()<g.comps[j].nodes.size();
        });
        return true;
    }

    bool movable(int id) const {
        const auto& nodes=g.comps[id].nodes;
        if (nodes.size()<=24) return assignments[id].size()>1;
        return std::any_of(nodes.begin(),nodes.end(),[&](int u){return !p.locked[u];});
    }
    Options alternatives(const Seq& s, int id, size_t cap) {
        const auto& c=g.comps[id];
        Seq cur=read(s,id);
        Options opts=assignments[id];
        if (cur.size()>24) {
            // Walk two edges, relax the block to G/U, then resample in
            // reverse order. Boundary edges and locks remain satisfied.
            for (int trial=0; trial<32 && !done(); ++trial) {
                Seq t=cur;
                int u=c.nodes[rng()%cur.size()];
                IDs block{u};
                for (int hop=0; hop<2; ++hop) {
                    const auto& adj=g.union_adj[u];
                    u=adj[rng()%adj.size()];
                    block.push_back(u);
                }
                for (int v : block) if (!p.locked[v]) {
                    char& b=t[index[v]];
                    b=(b=='A'||b=='G')?'G':'U';
                }
                for (auto it=block.rbegin(); it!=block.rend(); ++it) {
                    int v=*it;
                    if (p.locked[v]) continue;
                    char& b=t[index[v]];
                    char alt=(b=='G'||b=='A')?'A':'C';
                    if ((rng()&1) && compatible(t,v,alt)) b=alt;
                }
                if (t!=cur && std::find(opts.begin(),opts.end(),t)==opts.end()) opts.push_back(std::move(t));
            }
        }
        opts.erase(std::remove(opts.begin(),opts.end(),cur),opts.end());
        auto key=[&](const Seq& a) {
            int d=0,gc=0;
            for (size_t j=0; j<a.size(); ++j) {
                d+=a[j]!=cur[j];
                gc+=a[j]=='C'||a[j]=='G';
            }
            return std::make_pair(d,-gc);
        };
        std::stable_sort(opts.begin(),opts.end(),[&](const Seq& a,const Seq& b){return key(a)<key(b);});
        if (opts.size()>cap) opts.resize(cap);
        return opts;
    }

    bool repair(Seq& s) {
        if ((int)s.size()!=p.n) return false;
        for (int i=0; i<p.n; ++i) {
            s[i]=std::toupper(static_cast<unsigned char>(s[i]));
            if (s[i]=='T') s[i]='U';
            if (p.locked[i]) s[i]=p.begin_seq[i];
            if (base_code(s[i])<0) return false;
        }
        for (int id=0; id<(int)g.comps.size(); ++id) {
            for (auto [i,j] : g.comps[id].edges) if (!is_canonical(s[i],s[j])) {
                // A random walk assumes its starting assignment is legal.
                // For a broken giant component start from its G/U backbone.
                if (g.comps[id].nodes.size()>24) write(s,id,assignments[id].front());
                else write(s,id,alternatives(s,id,1).front());
                break;
            }
        }
        int v=violations(s);
        while (v && !done()) {
            Seq next;
            int low=v;
            for (int id=0; id<(int)g.comps.size() && low && !done(); ++id) if (movable(id)) {
                for (const auto& o : alternatives(s,id,256)) {
                    Seq t=s; write(t,id,o);
                    int w=violations(t);
                    if (w<low) { next=std::move(t); low=w; }
                }
            }
            if (low>=v) break;
            s=std::move(next); v=low;
        }
        return !v;
    }

    void remember(int k, const Seq& structure) {
        if (structure==p.states[k].target || (int)structure.size()!=p.n) return;
        auto& bank=banks[k];
        auto it=std::find_if(bank.begin(),bank.end(),[&](const Rival& r){return r.structure==structure;});
        if (it!=bank.end()) {
            std::rotate(bank.begin(),it,it+1);
            return;
        }
        Rival r{structure,{}};
        auto pt=pair_table(structure);
        for (int i=0; i<p.n; ++i) if (pt[i]>i) r.pairs.emplace_back(i,pt[i]);
        bank.push_front(std::move(r));
        if (bank.size()>64) bank.pop_back();
    }
    State fold(const Seq& s, const char* stage) {
        folded.insert(s);
        auto ev=hub.evaluate(p,s,false);
        ++out.evals;
        if (!ev.bp) ev=hub.evaluate(p,s,true);
        for (int k : required) remember(k,ev.preds[k]);
        bool hit=ev.bp==0 && ev.solved;
        State a{s,std::move(ev)};
        if (hit || best.seq.empty() || a.key()<best.key()) {
            best=a;
            out.solved=hit; out.seq=s; out.stage=stage;
            out.bp=a.ev.bp; out.gap=a.ev.gap; out.reasons=a.ev.reasons;
            emit_wasm_progress(out.evals,out.bp,out.gap,start,stage,s,hit);
            if (hit) stop.store(true);
        }
        return a;
    }

    using Score=std::pair<double,double>;
    Score screen(const Seq& s, double cut) {
        double total=0, tie=0;
        for (int k : required) {
            double et=hub.state_energy(p,s,k,p.states[k].target);
            double worst=-1e9;
            for (const auto& rival : banks[k]) {
                if (!all_target_pairs_canonical(s,rival.pairs)) continue;
                // Both terms use this state's ligand site and bonus, including
                // the legacy and fold_version >= 2 aptamer paths.
                worst=std::max(worst,et-hub.state_energy(p,s,k,rival.structure));
                if (total+worst>cut) return {total+worst,0};
            }
            total+=std::max(0.,worst);
            tie+=std::max(0.,worst+.10);
        }
        return {total,tie};
    }

    IDs defects(const State& a) const {
        IDs dist(g.comps.size(),5), ids;
        for (int k : required) {
            // EvalResult owns one energy, gap and distance per state.
            if (!a.ev.state_bps[k] || int(a.ev.preds[k].size())!=p.n) continue;
            auto pt=pair_table(a.ev.preds[k]);
            for (int i=0; i<p.n; ++i) if (pt[i]!=p.states[k].target_pt[i])
                for (int j=std::max(0,i-4); j<=std::min(p.n-1,i+4); ++j) {
                    int id=g.node_to_comp[j];
                    dist[id]=std::min(dist[id],std::abs(i-j));
                }
        }
        for (int id=0; id<(int)dist.size(); ++id) if (dist[id]<5 && movable(id)) ids.push_back(id);
        std::stable_sort(ids.begin(),ids.end(),[&](int i,int j){
            return std::make_pair(dist[i],g.comps[i].nodes.size()) <
                   std::make_pair(dist[j],g.comps[j].nodes.size());
        });
        return ids;
    }

    // Stream the Cartesian products through a bounded shortlist. A candidate
    // is marked visited only after folding, so later sweeps can reconsider it.
    struct Trial {
        Score score;
        Seq s;
        const char* stage;
    };
    struct Batch {
        Search& search;
        double cut;
        int budget;
        std::vector<Trial> list;
        Batch(Search& s, const State& a, double slack, int budget)
            : search(s),cut(a.ev.gap+slack+1e-6),budget(budget) {}
        void prune() {
            std::stable_sort(list.begin(),list.end(),[](const Trial& a,const Trial& b){
                return a.score<b.score;
            });
            if ((int)list.size()>3*budget) list.resize(3*budget);
        }
        void offer(const Seq& s, const char* stage) {
            if (search.done() || search.folded.count(s) || search.violations(s)) return;
            Score score=search.screen(s,cut);
            if (score.first>cut) return;
            list.push_back({score,s,stage});
            if ((int)list.size()>=6*budget) prune();
        }
        bool run(State& a, std::vector<State>& plateau) {
            prune();
            int count=0;
            for (const auto& t : list) {
                if (search.done() || count>=budget) break;
                if (search.folded.count(t.s)) continue;
                // New exact counterexamples may have invalidated this move.
                if (count && search.screen(t.s,cut).first>cut) continue;
                auto b=search.fold(t.s,t.stage);
                ++count;
                if (b.key()<a.key()) { a=std::move(b); return true; }
                if (b.ev.bp<=a.ev.bp+1 && b.ev.gap<=a.ev.gap+1. && plateau.size()<48)
                    plateau.push_back(std::move(b));
            }
            return false;
        }
    };

    bool singles(State& a, const IDs& ids, std::vector<State>& plateau, bool escape) {
        Batch batch(*this,a,escape?.8:4.,escape?24:64);
        int singles=0, paired=0, swaps=0;
        for (int id : ids) {
            if (done()) return false;
            if (g.comps[id].nodes.size()==1) {
                if (++singles>(escape?24:60)) continue;
            } else if (++paired>(escape?16:40)) continue;
            for (const auto& o : alternatives(a.seq,id,escape?12:256)) {
                if (done()) return false;
                Seq t=a.seq; write(t,id,o);
                if (!violations(t)) {
                    batch.offer(t,escape?"sw_pol_lns":"sw_pol_comp");
                    continue;
                }
                // A distant donor can be a whole switch component. Apply
                // both assignments atomically before checking counts/runs.
                if (donors.empty() || swaps>=1800) continue;
                int tried=0;
                for (int d : donors) {
                    if (d==id) continue;
                    if (done() || tried>=32 || swaps>=1800) break;
                    for (const auto& alt : alternatives(a.seq,d,16)) {
                        Seq q=t; write(q,d,alt);
                        if (!violations(q)) {
                            batch.offer(q,"sw_pol_pair");
                            ++tried; ++swaps;
                        }
                    }
                }
            }
        }
        return batch.run(a,plateau);
    }

    bool merges(State& a, const IDs& ids, std::vector<State>& plateau) {
        // Prioritize rival edges and backbone contacts, then other paired
        // components, paired + loop edits, and loop + loop edits.
        std::set<std::pair<int,int>> contacts;
        auto link=[&](int i,int j) {
            int u=g.node_to_comp[i],v=g.node_to_comp[j];
            if (u!=v) contacts.emplace(std::min(u,v),std::max(u,v));
        };
        for (int i=1; i<p.n; ++i) link(i-1,i);
        for (int k : required) {
            if (int(a.ev.preds[k].size())!=p.n) continue;
            auto pt=pair_table(a.ev.preds[k]);
            for (int i=0; i<p.n; ++i) if (pt[i]>i) link(i,pt[i]);
        }
        IDs use;
        std::vector<Options> opts;
        int loops=0,paired=0;
        for (int id : ids) {
            bool loop=g.comps[id].nodes.size()==1;
            if ((loop && ++loops>20) || (!loop && ++paired>16)) continue;
            use.push_back(id);
            opts.push_back(alternatives(a.seq,id,8));
        }
        std::vector<std::pair<int,int>> jobs;
        for (int i=0; i<(int)use.size(); ++i) for (int j=i+1; j<(int)use.size(); ++j) {
            jobs.emplace_back(i,j);
        }
        auto priority=[&](const std::pair<int,int>& job) {
            auto [i,j]=job;
            bool linked=contacts.count(std::minmax(use[i],use[j]));
            int loops=(g.comps[use[i]].nodes.size()==1)+(g.comps[use[j]].nodes.size()==1);
            return std::make_tuple(!linked,i+j,loops);
        };
        std::stable_sort(jobs.begin(),jobs.end(),[&](const auto& x,const auto& y){
            return priority(x)<priority(y);
        });
        Batch batch(*this,a,3.,80);
        int count=0;
        for (auto [i,j] : jobs) {
            for (const auto& left : opts[i]) {
                Seq t=a.seq; write(t,use[i],left);
                for (const auto& right : opts[j]) {
                    if (done()) return false;
                    write(t,use[j],right);
                    batch.offer(t,"sw_pol_pair");
                    ++count;
                }
            }
            if (count>=5000) break;
        }
        return batch.run(a,plateau);
    }

    void run(std::vector<Seq> seeds, bool only) {
        if (!prepare()) return;
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        if (!only) seeds.push_back(make_multistate_opening(p,g,rng));
        for (auto& s : seeds) {
            if (done()) return;
            if (repair(s) && !done() && !folded.count(s)) fold(s,"sw_pol_comp");
        }
        if (best.seq.empty()) return;
        State a=best;
        for (int round=0; round<16 && !done(); ++round) {
            auto ids=defects(a);
            if (ids.empty()) break;
            std::vector<State> plateau;
            if (singles(a,ids,plateau,false)) continue;
            if (done()) return;
            if (merges(a,ids,plateau)) continue;
            std::stable_sort(plateau.begin(),plateau.end(),[](const State& x,const State& y){
                return x.key()<y.key();
            });
            // A two-step escape can improve on its intermediate point
            // without beating the global incumbent. Keep those separate.
            bool escaped=false;
            for (int i=0; i<std::min<int>(12,plateau.size()) && !done(); ++i) {
                State b=std::move(plateau[i]);
                std::vector<State> unused;
                if (singles(b,defects(b),unused,true)) {
                    a=std::move(b); escaped=true; break;
                }
            }
            if (!escaped) break;
        }
    }
};

inline void solve_switch_polish(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                double deadline, std::atomic<bool>& stop_flag,
                                int worker_id, int seed, SolveOutcome& out,
                                const std::vector<std::string>& init_seqs = {},
                                bool polish_only = false) {
    if (!pz.valid || pz.n<=0 || pz.states.size()<2 || out.solved ||
        (pz.folder!="Vienna" && pz.folder!="Vienna2") || !hub.supports(pz) ||
        stop_flag.load() || now_sec()>=deadline) return;
    if (pz.folder=="Vienna2" && !hub.v2.site_available)
        for (const auto& st:pz.states) if (st.uses_loop_site()) return;
    Search(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only);
}
inline void solve_switch_polish_p4(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                   double deadline, std::atomic<bool>& stop_flag,
                                   int worker_id, int seed, SolveOutcome& out,
                                   const std::vector<std::string>& init_seqs = {},
                                   bool polish_only = false) {
    solve_switch_polish(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only);
}
} // namespace rnanvil::sw_polish
