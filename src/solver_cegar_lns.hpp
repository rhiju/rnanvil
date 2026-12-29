#pragma once

#include "solver_coupled_cp.hpp"

namespace rnanvil::cegar_lns {

struct Search : RivalSearch {
    using RivalSearch::RivalSearch;

    Indices window(const State& parent, int focus, int mode);
    void clamp_hairpin(const State& parent, const LoopMotif& m, const char* stage);
    void run(bool p99, const std::vector<std::string>& init, bool polish_only);
};

// Exact extrema for each term in the local ordering objective. A unary
// value is a full target-energy change with the other units held fixed.
// For adjacent stem units include the mixed difference as well, so that
// changing both ends of a stack never counts the stack twice.
struct Range {
    double lo = 1e30, hi = -1e30;
    void include(double x) { lo = std::min(lo,x); hi = std::max(hi,x); }
};

struct Interaction {
    int first;
    double delta[6][6]{};
    Range all, row[6];
};

struct Variable {
    Unit u;
    Word old;
    int degree = 0, choice = 0;
    int order[6]{};
    double cost[6]{}, change[6]{};
    Range range;
    std::vector<Cut*> ready;
    bool projected = false;
    std::vector<int> edges;

    Variable(Unit unit, Word w) : u(unit), old(w) {}
};

// Remaining mandatory and possible counts for each pair class.
struct Counts {
    int must[3] = {}, can[3] = {};
};

struct Candidate {
    double cost;
    std::string seq;
};

struct LocalBNB {
    Search& x;
    const std::string& base;
    std::string seq;
    std::vector<Variable> vars;
    std::vector<Interaction> stacks;
    std::vector<Counts> suffix;
    std::vector<Candidate> best;
    QuotaBounds bounds;
    int cnt[3], nodes = 0, budget, max_edits, keep;
    double margin_cut;
    bool aborted = false;
    Cut* primary = nullptr;
    std::vector<Range> tree;

    LocalBNB(Search& search, const State& parent, const Indices& window, bool clamp,
             int edit_cap, double margin, int k = 6, int limit = 40000)
        : x(search), base(parent.seq), seq(base), bounds(x.quota.qb),
          budget(limit), max_edits(edit_cap), keep(k), margin_cut(margin) {
        count_pairs(base,x.g.pt0,cnt[0],cnt[1],cnt[2]);
        if (clamp) for (int t = 0; t < 3; ++t) bounds.lo[t] = bounds.hi[t] = cnt[t];
        for (int id : window) {
            Unit u = x.units[id];
            Word old = u.read(base);
            if (u.j >= 0) {
                int n = 0;
                for (int v = 0; v < u.size; ++v)
                    if (bounds.hi[u.words[v].kind]) u.words[n++] = u.words[v];
                u.size = n;
            }
            if (u.size <= 1) continue;
            if (old.kind >= 0) --cnt[old.kind];
            Variable v(u,old);
            v.degree = parent.pred_pt[u.i] != x.g.pt0[u.i] ? 1000 : 0;
            for (const auto& cut : x.cuts) if (touches(cut,u)) ++v.degree;
            vars.push_back(std::move(v));
        }
        // Static MRV, then defect and incident cut degree. Randomize ties.
        std::shuffle(vars.begin(),vars.end(),x.rng);
        std::sort(vars.begin(),vars.end(),[](const Variable& a, const Variable& b) {
            return a.u.size != b.u.size ? a.u.size < b.u.size : a.degree > b.degree;
        });
        // Alternate with the reverse order so a capped depth-first pass
        // also enumerates the high-degree core under fixed flanks.
        if (x.rng()%2) std::reverse(vars.begin(),vars.end());
        suffix.resize(vars.size()+1);
        for (int t = int(vars.size())-1; t >= 0; --t) {
            auto& v = vars[t];
            auto& sc = suffix[t];
            sc = suffix[t+1];
            if (v.u.j >= 0) {
                int mask = 0;
                for (int z = 0; z < v.u.size; ++z) mask |= 1 << v.u.words[z].kind;
                for (int c = 0; c < 3; ++c) {
                    sc.can[c] += (mask >> c) & 1;
                    sc.must[c] += mask == (1 << c);
                }
            }
        }
        for (auto& r : x.cuts) {
            // Compile a small primary cut into a prefix tree. Each node
            // stores the exact margin range over all suffix assignments.
            if (r.pt == parent.pred_pt) {
                int product = 1;
                for (auto& v : vars) if (touches(r,v.u)) {
                    product *= v.u.size;
                    if (product > 1024) break;
                }
                if (product > 1 && product <= 1024) {
                    primary = &r;
                    for (auto& v : vars) v.projected = touches(r,v.u);
                    tree.resize(1);
                    project(0,0);
                    continue;
                }
            }
            for (auto it = vars.rbegin(); it != vars.rend(); ++it)
                if (touches(r,it->u)) {
                    if (r.pt == parent.pred_pt) it->ready.insert(it->ready.begin(),&r);
                    else it->ready.push_back(&r);
                    break;
                }
        }
    }

    static bool touches(const Cut& r, const Unit& u) {
        return r.support[u.i] || (u.j >= 0 && r.support[u.j]);
    }

    // Child indices are stored separately since arities vary by unit.
    Indices child{0};
    void project(int t, int node) {
        while (t < int(vars.size()) && !vars[t].projected) ++t;
        if (t == int(vars.size())) {
            for (auto [a,b] : primary->extra) if (!is_canonical(seq[a],seq[b])) {
                tree[node].include(-1e20);
                return;
            }
            double et = x.energy(seq);
            tree[node].include(et-x.energy(seq,primary));
            return;
        }
        auto& v = vars[t];
        int first = int(tree.size());
        child[node] = first;
        tree.resize(first+v.u.size);
        child.resize(tree.size());
        for (int k = 0; k < v.u.size; ++k) {
            v.u.put(seq,v.u.words[k]);
            project(t+1,first+k);
            tree[node].include(tree[first+k].lo);
            tree[node].include(tree[first+k].hi);
        }
        v.u.put(seq,v.old);
    }

    // Only assigned positions participate in runs. Keep a separate complete
    // sequence for projected energy calls (unassigned units use seed words).
    std::string runs;

    void solve(double edit_cost, double jitter) {
        if (vars.empty() || x.done() || (primary && tree[0].lo >= margin_cut)) return;
        double et = x.energy(base);
        double lo = 0, hi = 0;
        runs = base;
        for (auto& v : vars) {
            auto& u = v.u;
            u.put(runs,{0,0,-1});
            for (int z = 0; z < u.size; ++z) {
                auto w = u.words[z];
                u.put(seq,w);
                bool edit = w.a != v.old.a || w.b != v.old.b;
                v.change[z] = edit ? x.energy(seq)-et : 0;
                v.cost[z] = v.change[z] + edit_cost * edit + jitter * (x.rng()%1000) * .001;
                v.range.include(v.cost[z]);
                int at = z;
                while (at && v.cost[v.order[at-1]] > v.cost[z]) {
                    v.order[at] = v.order[at-1];
                    --at;
                }
                v.order[at] = z;
            }
            u.put(seq,v.old);
            lo += v.range.lo;
            hi += v.range.hi;
        }
        for (int i = 0; i < int(vars.size()); ++i) {
            auto& a = vars[i];
            if (a.u.j < 0) continue;
            for (int j = i+1; j < int(vars.size()); ++j) {
                auto& b = vars[j];
                if (b.u.j < 0 || std::abs(a.u.i-b.u.i) != 1 || a.u.i+a.u.j != b.u.i+b.u.j) continue;
                int idx = int(stacks.size());
                stacks.emplace_back();
                auto& e = stacks.back();
                e.first = i;
                a.edges.push_back(idx);
                b.edges.push_back(idx);
                for (int k = 0; k < a.u.size; ++k) {
                    a.u.put(seq,a.u.words[k]);
                    for (int l = 0; l < b.u.size; ++l) {
                        b.u.put(seq,b.u.words[l]);
                        double d = x.energy(seq)-et-a.change[k]-b.change[l];
                        e.delta[k][l] = d;
                        e.row[k].include(d);
                        e.all.include(d);
                    }
                }
                a.u.put(seq,a.old);
                b.u.put(seq,b.old);
                lo += e.all.lo;
                hi += e.all.hi;
            }
        }
        visit(0,0,lo,hi,-.5,0);
    }

    bool feasible(int t) const {
        for (int c = 0; c < 3; ++c)
            if (cnt[c]+suffix[t].must[c] > bounds.hi[c] ||
                cnt[c]+suffix[t].can[c] < bounds.lo[c]) return false;
        return true;
    }

    void visit(int t, int edits, double lo, double hi, double worst, int node) {
        if (t == int(vars.size())) {
            if (!edits || x.seen.count(seq)) return;
            double cost = hi + 2 * (worst + .5);
            auto it = best.begin();
            while (it != best.end() && it->cost <= cost) ++it;
            if (it == best.end() && int(best.size()) == keep) return;
            best.insert(it,{cost,seq});
            if (int(best.size()) > keep) best.pop_back();
            return;
        }
        auto& v = vars[t];
        auto& u = v.u;
        for (int z = 0; z < u.size; ++z) {
            int k = v.order[z];
            const auto& w = u.words[k];
            int changes = edits + (w.a != v.old.a || w.b != v.old.b);
            if (changes > max_edits) continue;
            if (++nodes > budget || ((nodes & 127) == 0 && x.done())) { aborted = true; break; }
            int next = v.projected ? child[node]+k : node;
            double lower_gap = worst;
            if (primary) {
                if (tree[next].lo >= margin_cut) continue;
                lower_gap = std::max(worst,tree[next].lo);
            }
            double l = lo + v.cost[k] - v.range.lo, h = hi + v.cost[k] - v.range.hi;
            for (int id : v.edges) {
                auto& e = stacks[id];
                if (e.first == t) {
                    l += e.row[k].lo - e.all.lo;
                    h += e.row[k].hi - e.all.hi;
                } else {
                    int a = vars[e.first].choice;
                    l += e.delta[a][k] - e.row[a].lo;
                    h += e.delta[a][k] - e.row[a].hi;
                }
            }
            if (int(best.size()) == keep && l + 2*(lower_gap+.5) >= best.back().cost + 1e-8) continue;
            if (w.kind >= 0) ++cnt[w.kind];
            if (feasible(t+1)) {
                u.put(seq,w);
                v.choice = k;
                bool ok = true;
                if (bounds.has_consec) {
                    u.put(runs,w);
                    ok = consec_ok_at(runs,u.i,x.p.con.max_consec) &&
                         consec_ok_at(runs,u.j,x.p.con.max_consec);
                }
                double gap = lower_gap;
                if (ok && x.passes(seq,v.ready,margin_cut,gap)) visit(t+1,changes,l,h,gap,next);
            }
            if (w.kind >= 0) --cnt[w.kind];
            if (aborted) break;
        }
        u.put(seq,v.old);
        if (bounds.has_consec) u.put(runs,{0,0,-1});
    }
};

inline Indices Search::window(const State& parent, int focus, int mode) {
    Indices queue;
    std::vector<char> used(units.size());
    auto add = [&](int pos) {
        if (pos < 0 || pos >= p.n) return;
        int id = index[pos];
        if (!used[id]) { used[id] = 1; queue.push_back(id); }
    };
    add(focus);
    add(parent.pred_pt[focus]);
    add(g.pt0[focus]);
    if (g.pt0[focus] >= 0) add(parent.pred_pt[g.pt0[focus]]);
    const int cap = mode == 0 ? 9 : mode == 1 ? 15 : 21;
    if (mode == 2) {
        int sid = g.pair_to_stem[focus];
        if (sid >= 0) {
            const auto& stem = g.stems[sid].pairs;
            add(stem.front().first);
            add(stem.back().first);
            for (auto [i,j] : stem) if (std::min(std::abs(i-focus),std::abs(j-focus)) <= 3) add(i);
        }
    }
    int core = int(queue.size());
    int start = 0;
    for (int hop = 0; hop < (mode == 0 ? 1 : 2); ++hop) {
        int end = int(queue.size());
        for (int t = start; t < end; ++t) {
            const auto& u = units[queue[t]];
            for (int i : {u.i,u.j}) if (i >= 0) {
                add(i-1);
                add(i+1);
                for (int k : touching[i]) {
                    const auto& m = motifs[k];
                    add(m.i);
                    add(m.p);
                    for (int f : m.flank_pos) add(f);
                    if (m.loop_pos.size() <= 6) for (int f : m.loop_pos) add(f);
                    for (int b : m.child_lefts) add(b);
                }
            }
        }
        std::shuffle(queue.begin()+end,queue.end(),rng);
        start = end;
        if (int(queue.size()) >= cap) break;
    }
    // A compact stem/loop sub-block lets the search reach combinations
    // which would be deep in a much larger Cartesian product.
    if (mode == 2) std::shuffle(queue.begin()+core,queue.end(),rng);
    int limit = mode == 2 ? 6 + int(rng()%4) : cap;
    Indices active;
    for (int id : queue) if (units[id].size > 1 && int(active.size()) < limit) active.push_back(id);
    return active;
}

// A one-base bulge next to a tetraloop can require changing all four
// loop bases together. Freeze a cap and enumerate its two closing pairs,
// bulge, and exterior dangles jointly. The cap changes no pair counts.
inline void Search::clamp_hairpin(const State& parent, const LoopMotif& m, const char* stage) {
    State anchor = parent;
    Indices active{index[m.i],index[m.p]};
    for (int i : m.loop_pos) active.push_back(index[i]);
    for (int i : {m.i-1,m.j+1})
        if (i >= 0 && i < p.n && g.pt0[i] < 0) active.push_back(index[i]);
    // Preload the deletion and slip competitors. A slip moves the
    // closing or child pair onto the bulged base to make a perfect stack.
    int b = m.loop_pos.front();
    for (int left : {m.i,m.p}) {
        auto r = g.pt0;
        int right = r[left];
        r[left] = r[right] = -1;
        add_cut(r);
        int mate = b == m.i+1 ? right : left;
        r[b] = mate;
        r[mate] = b;
        add_cut(r);
    }
    if (m.i && m.j+1 < p.n && g.pt0[m.i-1] < 0 && g.pt0[m.j+1] < 0) {
        auto r = g.pt0;
        r[m.i-1] = m.j+1;
        r[m.j+1] = m.i-1;
        add_cut(r);
    }
    auto include = [&](int i) {
        if (i < 0 || i >= p.n || (i >= m.i && i <= m.j)) return;
        if (std::find(active.begin(),active.end(),index[i]) == active.end()) active.push_back(index[i]);
    };
    // Leave the neighbouring junction free to adapt to the clamp.
    for (int k : touching[m.i]) {
        const auto& outer = motifs[k];
        if (outer.i == m.i) continue;
        include(outer.i);
        for (int i : outer.child_lefts) include(i);
        for (int f : outer.flank_pos) include(f);
    }
    if (active.size() > 12) active.resize(12);
    auto full = active;
    for (int pos = m.p+1; pos < m.q; ++pos) full.push_back(index[pos]);
    for (const char* cap : {"GAAA","UUCG","GCAA","CUUG","GAGA","GUAA","GGAA","GUGA"}) {
        if (done()) return;
        anchor.seq.replace(m.p+1,4,cap);
        if (!legal(anchor.seq)) continue;
        LocalBNB bnb(*this,anchor,active,false,6,1e-5,8);
        bnb.solve(.05,.15);
        for (auto& candidate : bnb.best) {
            if (done()) return;
            rescreen(candidate.seq,full,1e-5,stage);
        }
    }
}

inline void Search::run(bool p99, const std::vector<std::string>& init, bool polish_only) {
    if (ctx.is_ef && (!hub.ef.loaded || !ef_loops_fit(g.pt0))) return;
    for (const auto& u : units) if (!u.size) return;
    for (int c = 0; c < 3; ++c) if (quota.qb.lo[c] > quota.qb.hi[c]) return;
    if (p.con.min_pairs > quota.qb.n_pairs) return;
    const char* first = p99 ? "p99_cuts" : "cegar_bnb";
    auto start = [&](const std::string& s) {
        if (done() || int(s.size()) != p.n) return;
        if (legal(s)) evaluate(s,first);
        else evaluate(u1::repair_seed_to_feasible(s,ctx,0,rng,false),first);
    };
    for (const auto& s : init) start(s);
    if (elite.empty() && (!polish_only || init.empty()) && (p.n<=250 || legal(p.begin_seq)))
        start(p.begin_seq);
    auto opening = [&]() {
        const auto* table = ctx.is_ef ? nullptr : ctx.is_v1 ? hub.v1.stack_table : hub.v2.stack_table;
        start(make_quota_opening(p,g,rng,int(rng()%8),table));
    };
    if (init.empty() || (elite.empty() && !polish_only))
        for (int i = 0; i < 5 && !done(); ++i) opening();
    if (elite.empty()) return;
    bool mutable_unit = false;
    for (const auto& u : units) if (u.size > 1) mutable_unit = true;
    if (!mutable_unit) return;

    coupled_cp::rounds(*this,p99 ? coupled_cp::Mode::P99 : coupled_cp::Mode::Motif,
                       now_sec()+.45*(deadline-now_sec()));

    // P99 shares U1's quota-exact near-miss sweeps. U1 has its own clock
    // origin. Only pass a short time slice and recertify through the hub.
    if (p99 && !done() && elite[0].bp <= 6 && p.folder != "LinearFoldE" && !ctx.is_old_apt) {
        State cur = elite[0], best = cur;
        ctx.add_rival(cur.pred,cur.pred_pt);
        double slice = std::min(.45,(deadline-now_sec())*.08);
        u1::polish_near_miss_u1(ctx,cur,best,u1::now_sec_u1()+slice,1,false);
        for (const auto& r : ctx.rivals) learn(r.pt0);
        if (best.seq != elite[0].seq) evaluate(best.seq,first);
    }

    for (int round = 0; !done(); ++round) {
        if (!polish_only && round && round % 24 == 0) opening();
        if (done()) break;
        int pool = std::min(int(elite.size()),round%5 ? 5 : 20);
        State parent = elite[round%3 ? rng()%pool : 0];
        learn(parent.pred_pt);
        Indices defects;
        for (int i = 0; i < p.n; ++i) if (parent.pred_pt[i] != g.pt0[i]) defects.push_back(i);
        if (defects.empty()) return;
        int focus = defects[rng()%defects.size()];
        if (round%4 == 0 && parent.bp <= 6 && !ctx.is_ef) {
            for (const auto& m : motifs) {
                if (m.kind != LoopMotif::BULGE || m.loop_pos.size() != 1 ||
                    m.q-m.p != 5 || !g.children[m.p+1].empty()) continue;
                if (parent.pred_pt[m.i] == m.j && parent.pred_pt[m.p] == m.q) continue;
                clamp_hairpin(parent,m,p99 ? "p99_bnb" : "cegar_clamp");
            }
        }
        for (int mode = 0; mode < 3 && !done(); ++mode) {
            auto active = window(parent,focus,mode);
            if (active.empty()) continue;
            bool jump = p99 && mode == 0;
            bool clamp = quota.qb.has_pair_bounds && (round+mode)%2 == 1;
            // In clamped passes the single additional unit must offset
            // the entire local class delta, including either wobble class.
            if (clamp) {
                int pick = -1;
                double rank = -1;
                int kind = int(rng()%3);
                for (auto [i,j] : g.pairs_0) {
                    int id = index[i];
                    if (units[id].size < 2 || std::find(active.begin(),active.end(),id) != active.end()) continue;
                    int c = pair_kind(parent.seq[i],parent.seq[j]);
                    double score = donor[i]*(1+rng()%1000)*(c == kind ? 4 : 1);
                    if (score > rank) { rank = score; pick = id; }
                }
                if (pick >= 0) active.push_back(pick);
            }
            const char* stage = p99 ? (jump ? "p99_cuts" : "p99_bnb") :
                                mode == 0 ? "cegar_bnb" : mode == 1 ? "cegar_lns" : "cegar_clamp";
            for (int pass = 0; pass < 3 && !done(); ++pass) {
                // Tied MFEs can be valid. On large multi-defect seeds allow
                // intermediate descent before demanding a global zero gap.
                double limit = (round+pass)%3 == 1 ? -1e-6 : 1e-5;
                if (parent.bp > 2 && (round+pass)%3 != 0)
                    limit += parent.gap * .98;
                else if (round%5 == 4 && pass == 0)
                    limit += .15;
                int edits = jump ? 2 + (pass != 0 || round%2) :
                            mode == 2 ? 10 : 3 + (pass+round)%3;
                LocalBNB bnb(*this,parent,active,clamp,edits,limit);
                double penalty = !round && !pass ? 1.1 : .30 + (rng()%220)*.01;
                bnb.solve(penalty,round || pass ? .15 + (rng()%150)*.01 : .03);
                if (bnb.best.empty() && limit < 0) continue;
                if (bnb.best.empty()) break;
                for (auto& cand : bnb.best) {
                    if (done()) return;
                    rescreen(cand.seq,active,limit,stage);
                }
            }
        }
    }
}

inline void solve(const Puzzle& p, const TargetGraph& g, EngineHub& hub, double deadline,
                  std::atomic<bool>& stop, int worker, int seed, SolveOutcome& out,
                  const std::vector<std::string>& init, bool polish_only, bool p99) {
    if (out.solved || stop.load() || now_sec() >= deadline || !p.valid || p.states.size() != 1 ||
        p.states[0].has_pk || p.con.req_pseudoknot || !hub.supports(p) ||
        (p.folder != "Vienna" && p.folder != "Vienna2" && p.folder != "EternaFold" &&
         p.folder != "LinearFoldE")) return;
    Search search(p,g,hub,deadline,stop,out,uint64_t(seed)+uint64_t(worker)*1000003);
    search.run(p99,init,polish_only);
}

inline void solve_motif_cegar(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                              double deadline, std::atomic<bool>& stop_flag,
                              int worker_id, int seed, SolveOutcome& out,
                              const std::vector<std::string>& init_seqs = {},
                              bool polish_only = false) {
    solve(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only,false);
}

inline void solve_p99_cegar(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                            double deadline, std::atomic<bool>& stop_flag,
                            int worker_id, int seed, SolveOutcome& out,
                            const std::vector<std::string>& init_seqs = {},
                            bool polish_only = false) {
    solve(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only,true);
}

inline void solve_ef_cegar_sat(const Puzzle& p, const TargetGraph& g, EngineHub& hub,
                               double deadline, std::atomic<bool>& stop, int worker, int seed,
                               SolveOutcome& out, const std::vector<std::string>& init = {},
                               bool polish_only = false) {
    if (p.folder=="EternaFold" || p.folder=="LinearFoldE")
        coupled_cp::solve_lns_rival_cuts(p,g,hub,deadline,stop,worker,seed,out,init,polish_only);
}

} // namespace rnanvil::cegar_lns
