// Derivative work of Autokit inv_rna solver_a / solver_b (solver_a.py,
// solver_b.py), MIT License, Copyright (c) 2026 Amit Kohli.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
// of the Software, and to permit persons to whom the Software is furnished to do
// so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
#pragma once
#include "solver_inv_de.hpp"
#include <memory>
#include <unordered_map>
#include <queue>
#include <set>

namespace rnanvil::inv_ab {
namespace detail {
using namespace inv_de::detail;
using GroupList = std::vector<Ids>;

inline void unique_ids(Ids& v) {
    std::sort(v.begin(),v.end());
    v.erase(std::unique(v.begin(),v.end()),v.end());
}

// One boundary per closed loop, including stacks, plus the exterior.
// Both bases of every incident pair belong to the boundary. In a rival
// they can belong to different target units.
inline GroupList boundaries(const Ids& pt, const Ids& at) {
    GroupList result(1);
    Ids stack{0};
    for (int i = 0; i < int(pt.size()); ++i) {
        if (pt[i] < 0) result[stack.back()].push_back(at[i]);
        else if (pt[i] > i) {
            auto& parent = result[stack.back()];
            parent.push_back(at[i]);
            parent.push_back(at[pt[i]]);
            stack.push_back(int(result.size()));
            result.push_back({at[i],at[pt[i]]});
        } else stack.pop_back();
    }
    for (auto& group : result) unique_ids(group);
    return result;
}

struct Common : Search {
    GroupList faces = boundaries(g.pt0,at);
    EternaFoldParams::ViterbiWS64 exact_ws;
    Pool elite;
    using Search::Search;

    bool legal(const Seq& s) const { return !debt(counts(s)) && !runs(s); }

    // All callers construct words from the lock-filtered domains. Only
    // complete legal designs get folded. Keep EF's float64 tie check even
    // when hub.evaluate(true) has no external evaluator (browser).
    bool fold(const Seq& s, const char* phase, State& a) {
        if (done() || !legal(s) || !seen.insert(s).second) return false;
        ++out.evals;
        auto ev = hub.evaluate(p,s,false,&ws);
        if (ev.bp == 0 && ev.solved) {
            if (p.folder == "EternaFold") {
                Ids pt;
                double score = hub.ef.viterbi_fold_exact(s,pt,exact_ws);
                if (pt != g.pt0) {
                    ev.solved = false;
                    ev.bp = bp_distance(pt,g.pt0);
                    ev.gap = std::max(0.,ev.e_targets[0]+score);
                    ev.preds[0] = brackets_from_pt(pt);
                    ev.reasons.push_back("EternaFold float64 mismatch");
                }
            }
            if (ev.solved) ev = hub.evaluate(p,s,true);
        }
        if (ev.preds.empty() || ev.preds[0].size() != s.size()) return false;
        a.seq = s;
        a.pred = ev.preds[0];
        a.et = ev.e_targets[0];
        a.bp = ev.bp;
        a.gap = ev.gap;
        auto pt = pair_table(a.pred);
        remember(pt);
        for (int i = 0; i < p.n; ++i) if (pt[i] != g.pt0[i]) a.defects.push_back(i);
        bool hit = ev.solved && ev.bp == 0;
        if (hit || out.seq.empty() || std::tie(a.bp,a.gap) < std::tie(out.bp,out.gap)) {
            out.seq = s;
            out.bp = a.bp;
            out.gap = a.gap;
            out.solved = hit;
            out.stage = phase;
            out.reasons = std::move(ev.reasons);
            if (hit) stop.store(true);
        }
        progress(phase,hit);
        elite.push_back(a);
        if (elite.size() > 64) {
            Pool keep;
            std::unordered_set<Seq> taken;
            for (double w : {0.,.03,.16,.4,.85,4.}) {
                rank(elite,w);
                for (int k = 0; k < 10; ++k)
                    if (taken.insert(elite[k].seq).second) keep.push_back(elite[k]);
            }
            elite.swap(keep);
        }
        return true;
    }

    static void rank(Pool& pool, double w) {
        std::stable_sort(pool.begin(),pool.end(),[w](const State& a, const State& b) {
            return std::make_tuple(a.merit(w),a.gap,a.bp) < std::make_tuple(b.merit(w),b.gap,b.bp);
        });
    }

    void initialize(const std::vector<Seq>& seeds, const char* stage) {
        for (auto s : seeds) if (!done() && int(s.size()) == p.n) {
            normalize(s);
            State a;
            if (repair(s)) fold(s,stage,a);
        }
    }

    Ids focus(const State& a, bool randomize = false) {
        Weights weight(units.size());
        Mask direct(units.size());
        for (int i : a.defects) {
            direct[at[i]] = 1;
            for (int j = std::max(0,i-2); j <= std::min(p.n-1,i+2); ++j)
                weight[at[j]] += i == j ? 6 : 3-std::abs(i-j);
        }
        for (const auto& f : faces)
            if (std::any_of(f.begin(),f.end(),[&](int u){ return direct[u]; }))
                for (int u : f) weight[u] += 1.5;
        if (randomize) for (int u : movable)
            weight[u] = (weight[u]+.15) / (.35-std::log(1.-rng.uniform()));
        Ids ids = movable;
        std::stable_sort(ids.begin(),ids.end(),[&](int i, int j){ return weight[i] > weight[j]; });
        return ids;
    }

    // Rank candidates against parent and recent counterexamples. For the
    // annealer, trim broken contacts. For pruning, require an intact rival.
    double margin(const Seq& s, double et, bool trim) {
        double worst = et;
        for (auto& r : refs) {
            if (!trim && std::any_of(r.extras.begin(),r.extras.end(),[&](int i) {
                    return !is_canonical(s[i],s[r.pt[i]]);
                })) continue;
            double er = trim ? projected(s,r) : energy(s,r);
            worst = std::max(worst,et-er);
        }
        return worst;
    }
};

// Exact anchored loop factors. For any scope S, P_S evaluates the full
// energy with all variables outside S reset to their parent assignments.
// P_S P_T = P_(S intersect T). Since each loop is covered by a scope,
// (1 - product_S (1-P_S)) E = E. Collect equal intersections before
// building tables, including the empty (constant) intersection.
struct Block {
    Common& x;
    const State& base;
    using Values = std::array<double,5>; // target and up to four target-rival gaps
    struct Factor {
        Ids vars;
        std::vector<std::vector<Values>> low;
        int prefix = 0;
    };
    std::vector<Factor> tables;
    GroupList incident;
    std::vector<Unit> vars;
    std::vector<cegar_lns::Counts> suffix;
    Counts counts;
    Seq seq;
    std::vector<std::pair<double,Seq>> best;
    int cuts, nodes = 0;
    double threshold;
    Values root{};

    Block(Common& search, const State& parent)
        : x(search), base(parent), counts(x.counts(base.seq)), seq(base.seq),
          cuts(int(x.refs.size())), threshold(std::max(.0,base.gap-.001)) {}

    void select() {
        Ids order = x.focus(base,true);
        Mask direct(x.units.size());
        for (int i : base.defects) direct[x.at[i]] = 1;
        std::stable_partition(order.begin(),order.end(),[&](int u){ return direct[u]; });
        Ids selected;
        auto add = [&](int u) {
            if (std::find(selected.begin(),selected.end(),u) == selected.end()) selected.push_back(u);
        };
        Mask local = direct, donor(x.units.size());
        for (auto& face : x.faces)
            if (std::any_of(face.begin(),face.end(),[&](int u){ return direct[u]; }))
                for (int u : face) local[u] = 1;
        for (int u : order) if (direct[u] && selected.size() < 2) add(u);
        for (bool pair : {false,true}) for (int u : order)
            if (local[u] && !direct[u] && (u < x.m) == pair) { add(u); break; }
        // Reserve external donors from different quota classes, including
        // half-locked pairs with two possible partners.
        if (x.bounds.has_pair_bounds) {
            Ids donors = x.movable;
            std::shuffle(donors.begin(),donors.end(),x.rng.gen);
            std::stable_partition(donors.begin(),donors.end(),[&](int u){ return !local[u]; });
            for (int c : {0,2,1}) for (int u : donors)
                if (u < x.m && !direct[u] && x.units[u].read(seq).kind == c &&
                    std::find(selected.begin(),selected.end(),u) == selected.end()) {
                    donor[u] = 1;
                    add(u);
                    break;
                }
        }
        for (int u : order) { add(u); if (selected.size() >= 14) break; }

        GroupList scopes = x.faces;
        for (auto& r : x.refs) {
            auto extra = boundaries(r.pt,x.at);
            scopes.insert(scopes.end(),extra.begin(),extra.end());
        }
        Ids products(scopes.size(),1), index(x.units.size(),-1);
        int space = 1;
        for (int u : selected) {
            Unit t = x.units[u];
            Word old = t.read(seq);
            int d = 1;
            t.words[0] = old;
            for (int k = 0; k < t.size; ++k) {
                Word w = x.units[u].words[k];
                if (!Common::same(w,old) && (w.kind < 0 || x.bounds.hi[w.kind]))
                    t.words[d++] = w;
            }
            std::shuffle(t.words+1,t.words+d,x.rng.gen);
            if (donor[u]) {
                // A narrow donor domain should still support class exchange.
                int mask = 1 << old.kind, end = 1;
                for (int k = 1; k < d; ++k) {
                    int bit = 1 << t.words[k].kind;
                    if (!(mask & bit)) std::swap(t.words[end++],t.words[k]);
                    mask |= bit;
                }
                d = end;
            }
            int cap = std::min(d,180000/space);
            Ids touching;
            for (int k = 0; k < int(scopes.size()); ++k)
                if (std::binary_search(scopes[k].begin(),scopes[k].end(),u)) {
                    touching.push_back(k);
                    cap = std::min(cap,4096/products[k]);
                }
            if (cap < 2) continue;
            t.size = cap;
            for (int k : touching) products[k] *= cap;
            index[u] = int(vars.size());
            vars.push_back(t);
            space *= cap;
            if (old.kind >= 0) --counts[old.kind];
            if (vars.size() == 10) break;
        }
        incident.resize(vars.size());
        std::map<Ids,int> coefficients;
        for (auto& f : scopes) {
            Ids scope;
            for (int u : f) if (index[u] >= 0) scope.push_back(index[u]);
            if (scope.empty()) continue;
            std::sort(scope.begin(),scope.end());
            std::map<Ids,int> delta;
            ++delta[scope];
            for (auto& [key,c] : coefficients) {
                Ids cross;
                std::set_intersection(key.begin(),key.end(),scope.begin(),scope.end(),
                                      std::back_inserter(cross));
                delta[cross] -= c;
            }
            for (auto& [key,c] : delta) if (!(coefficients[key] += c)) coefficients.erase(key);
        }
        for (auto& [scope,c] : coefficients) {
            if (x.done()) return;
            compile(scope,c);
        }
    }

    Values values() {
        Values v{};
        v[0] = x.energy(seq,x.target);
        for (int k = 0; k < cuts; ++k) {
            auto& r = x.refs[k];
            // Extend each rival pair locally to a canonical word for the
            // energy oracle. A broken contact discharges its cut. The
            // additive penalty and canonicalization have the same scope
            // as the pair, so inclusion-exclusion remains exact.
            Seq tmp;
            int broken = 0;
            for (int i : r.extras) if (!is_canonical(seq[i],seq[r.pt[i]])) {
                if (!broken++) tmp = seq;
                tmp[i] = 'G';
                tmp[r.pt[i]] = 'C';
            }
            v[k+1] = v[0]-x.energy(broken ? tmp : seq,r)-1e4*broken;
        }
        return v;
    }

    void compile(const Ids& scope, int coefficient) {
        for (int u : scope) incident[u].push_back(int(tables.size()));
        tables.emplace_back();
        auto& f = tables.back();
        f.vars = scope;
        int size = 1;
        for (int u : scope) {
            f.low.emplace_back(size);
            size *= vars[u].size;
        }
        f.low.emplace_back(size);
        for (int i = 0; i < size; ++i) {
            if (!(i%64) && x.done()) return;
            int code = i;
            for (auto it = scope.rbegin(); it != scope.rend(); ++it) {
                auto& t = vars[*it];
                t.put(seq,t.words[code%t.size]);
                code /= t.size;
            }
            auto v = values();
            for (int j = 0; j <= cuts; ++j) f.low.back()[i][j] = coefficient*v[j];
        }
        for (int k = int(scope.size())-1; k >= 0; --k) {
            auto& t = vars[scope[k]];
            t.put(seq,t.words[0]);
            for (int i = 0; i < int(f.low[k].size()); ++i) {
                auto& row = f.low[k][i];
                row = f.low[k+1][i*t.size];
                for (int a = 1; a < t.size; ++a) for (int j = 0; j <= cuts; ++j)
                    row[j] = std::min(row[j],f.low[k+1][i*t.size+a][j]);
            }
        }
        for (int j = 0; j <= cuts; ++j) root[j] += f.low[0][0][j];
    }

    void visit(int depth, int edits, Values lower) {
        if (!(nodes++%128) && x.done()) return;
        for (int k = 0; k < 3; ++k)
            if (counts[k]+suffix[depth].must[k] > x.bounds.hi[k] ||
                counts[k]+suffix[depth].can[k] < x.bounds.lo[k]) return;
        double worst = -.25;
        for (int k = 1; k <= cuts; ++k) worst = std::max(worst,lower[k]);
        double cost = 10000*worst+.30*edits+lower[0];
        if (worst > threshold+1e-7 || (best.size() == 3 && cost > best.back().first+1e-6)) return;
        if (depth == int(vars.size())) {
            if (!edits || x.seen.count(seq)) return;
            best.emplace_back(cost,seq);
            std::sort(best.begin(),best.end());
            if (best.size() > 3) best.pop_back();
            return;
        }
        auto& t = vars[depth];
        for (int a = 0; a < t.size && !x.done(); ++a) {
            if (edits >= 8 && a) break;
            auto w = t.words[a];
            t.put(seq,w);
            if (x.bounds.has_consec && (!consec_ok_at(seq,t.i,x.p.con.max_consec) ||
                                        !consec_ok_at(seq,t.j,x.p.con.max_consec))) continue;
            Values next = lower;
            for (int i : incident[depth]) {
                auto& f = tables[i];
                int k = int(std::lower_bound(f.vars.begin(),f.vars.end(),depth)-f.vars.begin());
                int child = f.prefix*t.size+a;
                for (int j = 0; j <= cuts; ++j)
                    next[j] += f.low[k+1][child][j]-f.low[k][f.prefix][j];
                f.prefix = child;
            }
            if (w.kind >= 0) ++counts[w.kind];
            visit(depth+1,edits+(a!=0),next);
            if (w.kind >= 0) --counts[w.kind];
            for (int i : incident[depth]) tables[i].prefix /= t.size;
        }
        t.put(seq,{0,0,-1});
    }

    void solve() {
        select();
        if (vars.empty() || x.done()) return;
        suffix.resize(vars.size()+1);
        for (int k = int(vars.size())-1; k >= 0; --k) {
            auto& t = vars[k];
            t.put(seq,{0,0,-1});
            suffix[k] = suffix[k+1];
            if (t.j < 0) continue;
            int mask = 0;
            for (int a = 0; a < t.size; ++a) mask |= 1 << t.words[a].kind;
            for (int c = 0; c < 3; ++c) {
                suffix[k].can[c] += (mask>>c)&1;
                suffix[k].must[c] += mask == (1<<c);
            }
        }
        visit(0,0,root);
    }
};

struct Anneal : Common {
    using Common::Common;
    struct Lane {
        State cur;
        double weight, best;
        int stall = 0;
    };

    Seq founder(int variant) {
        if (variant%2 == 0) return opening(variant/2);
        Seq s(p.n,'A');
        double bias = variant%3 == 0 ? .85 : variant%3 == 1 ? .65 : .5;
        for (auto& t : units) {
            Weights w;
            for (int i = 0; i < t.size; ++i) {
                Word v = t.words[i];
                w.push_back(t.j < 0 ? (v.a == 'A' ? 12. : v.a == 'C' ? .5 : 1.) :
                            v.kind == 0 ? bias : (1-bias)*(v.kind == 1 ? .8 : .2));
            }
            t.put(s,t.words[rng.draw(w)]);
        }
        for (auto& l : loops) if (l.deps.size() == 1 && !l.units.empty() &&
                                  units[l.deps[0]].i < units[l.units[0]].i &&
                                  units[l.deps[0]].j > units[l.units.back()].i) {
            Seq motif(l.units.size(),'A');
            if (motif.size() == 4) motif = rng.pick(std::vector<Seq>{"GAAA","GAAA","GAGA","UUCG","GCAA"});
            else if (motif.size() > 4) motif[0] = 'G';
            for (size_t j = 0; j < motif.size(); ++j) {
                int i = units[l.units[j]].i;
                if (!p.locked[i]) s[i] = motif[j];
            }
        }
        return s;
    }

    Pool neighborhood(const State& parent, bool broad) {
        prepare(parent);
        Ids order = focus(parent,true);
        order.resize(std::min<size_t>(order.size(),broad ? 56 : 36));
        std::vector<std::pair<double,Seq>> batch;
        auto submit = [&](Seq s) {
            if (done() || !repair(s) || seen.count(s) || !pending.insert(s).second) return;
            double et = energy(s,target);
            double score = std::max(-1.,margin(s,et,true))+.012*et;
            batch.emplace_back(score,std::move(s));
        };
        for (int u : order) {
            auto& t = units[u];
            for (int k = 0; k < t.size; ++k) {
                Seq s = parent.seq;
                t.put(s,t.words[k]);
                submit(std::move(s));
            }
        }
        for (int i = 0; i < 24 && !done(); ++i) {
            Seq s = parent.seq;
            for (int k = 0, n = 2+rng.index(i%4 ? 2 : 6); k < n; ++k)
                change(s,rng.pick(order));
            submit(std::move(s));
        }
        for (int i = 0; i < 6 && !done(); ++i) {
            if (m) {
                auto& h = stems[rng.index(nh)];
                Seq s = parent.seq;
                for (int u : h) change(s,u,i%2);
                submit(std::move(s));
                int u = rng.index(m);
                auto& t = units[u];
                s = parent.seq;
                s.replace(t.i,t.j-t.i+1,rng.pick(elite).seq,t.i,t.j-t.i+1);
                submit(std::move(s));
            }
            if (!loops.empty()) {
                Seq s = parent.seq;
                set_loop(s,rng.pick(loops),.1+.15*(i%3));
                submit(std::move(s));
            }
        }
        if (batch.empty() || done()) return {};
        auto cur = *std::min_element(batch.begin(),batch.end());
        for (int i = 0; i < 30 && !done(); ++i) {
            Seq s = cur.second;
            change(s,rng.pick(order));
            if (rng.uniform() < .18) change(s,rng.pick(order));
            auto before = batch.size();
            submit(std::move(s));
            if (batch.size() != before && (batch.back().first <= cur.first ||
                rng.uniform() < std::exp((cur.first-batch.back().first)/.12))) cur = batch.back();
        }
        std::sort(batch.begin(),batch.end());
        Pool result;
        // Diversify the head by edited unit and retain one exploratory draw.
        std::set<int> origins;
        auto test = [&](const Seq& s) {
            State a;
            if (fold(s,"inva_sa",a)) result.push_back(std::move(a));
        };
        for (auto& [score,s] : batch) {
            if (done() || result.size() >= 7) break;
            int u = at[std::mismatch(s.begin(),s.end(),parent.seq.begin()).first-s.begin()];
            if (origins.insert(u).second) test(s);
        }
        test(batch[rng.index(std::min<int>(65,batch.size()))].second);
        return result;
    }

    void run(const std::vector<Seq>& seeds) {
        if (!valid) return;
        initialize(seeds,"inva_sa");
        if (!polish) for (int i = 0; i < 12 && !done(); ++i) {
            Seq s = founder(i);
            if (i == 2 || i == 5) complete(s,movable);
            State a;
            if (repair(s)) fold(s,"inva_sa",a);
        }
        if (done() || elite.empty() || movable.empty()) return;
        std::vector<Lane> lanes;
        for (double w : {.16,.4,.85}) {
            rank(elite,w);
            lanes.push_back({elite.front(),w,elite.front().merit(w)});
        }
        int empty = 0;
        for (int step = 0; !done() && empty < 40; ++step) {
            auto& lane = lanes[step%3];
            int prev = out.evals;
            if (step%9 == 0 || lane.stall == 12) {
                rank(elite,.55);
                State parent = elite[rng.uniform() < .25 ? rng.index(std::min<int>(4,elite.size())) : 0];
                if (parent.bp <= 10 || lane.stall >= 8 || polish) {
                    progress("inva_factor");
                    prepare(parent);
                    Block block(*this,parent);
                    block.solve();
                    for (auto& [score,s] : block.best) {
                        State a;
                        if (!fold(s,"inva_cegar",a)) continue;
                        for (auto& l : lanes) if (a.merit(l.weight) < l.cur.merit(l.weight)) {
                            l.cur = a;
                            l.best = std::min(l.best,a.merit(l.weight));
                            l.stall = 0;
                        }
                    }
                }
            }
            if (done()) break;
            if (lane.stall >= 18) {
                rank(elite,lane.weight);
                State a = elite[rng.index(std::min<int>(9,elite.size()))];
                Seq s = a.seq;
                if (!polish && rng.uniform() < .16) s = founder(rng.index(24));
                else {
                    auto order = focus(a,true);
                    for (int k = 0, n = 2+rng.index(8); k < std::min<int>(order.size(),n); ++k)
                        change(s,order[k]);
                }
                State restart;
                if (repair(s) && fold(s,"inva_sa",restart)) a = restart;
                lane = {a,lane.weight,a.merit(lane.weight)};
            } else {
                auto trials = neighborhood(lane.cur,lane.stall > 7 || step%11 == 0);
                ++lane.stall;
                if (!trials.empty()) {
                    rank(trials,lane.weight);
                    auto& a = trials.front();
                    double value = a.merit(lane.weight);
                    double temp = .12+std::min(1.8,(lane.stall-1)*.11)+(lane.weight > .5 ? .15 : 0.);
                    double diff = lane.cur.merit(lane.weight)-value;
                    if (diff >= 0 || rng.uniform() < std::exp(diff/temp)) lane.cur = a;
                    if (value < lane.best-1e-7) { lane.best = value; lane.stall = 0; }
                }
            }
            empty = out.evals == prev ? empty+1 : 0;
        }
    }
};

// Vienna 1 reduced alphabet grammar. A is inert without U. Only C/G
// positions need DP rows. Query isolated loops through the loaded engine
// so browser and native builds use the same dangles and parameter set.
struct SparseFold {
    Vienna1Engine& engine;
    static constexpr int inf = 100000000;
    int d3[2][3]{}, d5[2][3]{}, hp3[2]{}, multi, branch, unpaired;
    Ids hairpins, interiors;
    static int code(char b) { return b == 'A' ? 0 : b == 'C' ? 1 : 2; }
    static int type(char b) { return b == 'G' ? 0 : 1; }

    int eval(const Seq& s, const Seq& structure) {
        return int(std::lround(100*engine.energy(s,structure)));
    }
    explicit SparseFold(Vienna1Engine& v, int n)
        : engine(v), hairpins((n+1)*162,inf), interiors(31*31*4*81,inf) {
        for (int t = 0; t < 2; ++t) {
            Seq h = t ? "CAAAG" : "GAAAC";
            hp3[t] = eval(h,"(...)");
            for (int b = 0; b < 3; ++b) {
                d3[t][b] = eval(h+"ACG"[b],"(...).")-hp3[t];
                d5[t][b] = eval("ACG"[b]+h,".(...)")-hp3[t];
            }
        }
        auto junction = [&](int kids, int gap) {
            Seq s = "G", st = "(";
            for (int i = 0; i < kids; ++i) { s += "GAAAC"; st += "(...)"; }
            return eval(s+Seq(gap,'A')+"C",st+Seq(gap,'.')+")")-kids*hp3[0];
        };
        int three = junction(2,0);
        branch = junction(3,0)-three;
        multi = three-2*branch; // includes closing branch
        unpaired = junction(2,3)-junction(2,2);
    }

    int hairpin(const Seq& s, int i, int j) {
        int n = j-i-1, id = type(s[i]);
        for (int k : {i+1,j-1,n == 4 ? i+2 : i+1,n == 4 ? i+3 : j-1})
            id = id*3+code(s[k]);
        int& e = hairpins[162*n+id];
        if (e == inf) e = eval(s.substr(i,n+2),"("+Seq(n,'.')+")");
        return e;
    }

    int inside(const Seq& s, int i, int j, int k, int h) {
        int a = k-i-1, b = j-h-1;
        int outer = type(s[i]), inner = type(s[k]);
        if (!a && !b) return engine.stack_table[outer][inner];
        int id = (31*a+b)*4+2*outer+inner;
        for (int u : {i+1,k-1,h+1,j-1}) id = id*3+code(s[u]);
        int& e = interiors[id];
        if (e == inf) {
            Seq probe = s.substr(i,a+2)+"AAA"+s.substr(h,b+2);
            e = eval(probe,"("+Seq(a,'.')+"(...)"+Seq(b,'.')+")")-hp3[inner];
        }
        return e;
    }

    struct Cell {
        int score = inf, start = -1, prev = -1, kind = 0;
        void offer(int value, int a, int b, int mode) {
            if (value < score) *this = {value,a,b,mode};
        }
    };
    // one/many are chains with exactly one / at least two branches.
    // Joining across one unpaired base takes the better single dangle.
    int predict(const Seq& s, Ids& pt) {
        Ids pos;
        int n = int(s.size());
        for (int i = 0; i < n; ++i) if (s[i] != 'A') pos.push_back(i);
        int d = int(pos.size());
        GroupList partners(d);
        Ids left(d), right(d);
        for (int a = 0; a < d; ++a) {
            int i = pos[a];
            if (i+1 < n) left[a] = d3[1-type(s[i])][code(s[i+1])];
            if (i) right[a] = d5[type(s[i])][code(s[i-1])];
            for (int b = a+1; b < d; ++b)
                if (pos[b]-i >= 4 && s[i] != s[pos[b]]) partners[a].push_back(b);
        }
        auto gap = [&](int a, int b, int cost) {
            int len = pos[b]-pos[a]-1;
            return len*cost+(len == 0 ? 0 : len == 1 ? std::min(left[a],right[b]) : left[a]+right[b]);
        };
        std::vector<Cell> dp(d*d), one(d*d), many(d*d), ext(d);
        for (int a = d-1; a >= 0; --a) {
            int row = a*d;
            for (int k = a+1; k < d; ++k) {
                Cell prev;
                for (int h = a+1; h < k; ++h) {
                    int cost = gap(h,k,unpaired);
                    prev.offer(one[row+h].score+cost,h,-1,1);
                    prev.offer(many[row+h].score+cost,h,-1,2);
                }
                for (int h : partners[k]) {
                    int cost = dp[k*d+h].score+branch;
                    one[row+h].offer(gap(a,k,unpaired)+cost,k,-1,0);
                    if (prev.start >= 0) many[row+h].offer(prev.score+cost,k,prev.start,prev.kind);
                }
            }
            for (int b : partners[a]) {
                Cell& v = dp[row+b];
                int i = pos[a], j = pos[b];
                v.offer(hairpin(s,i,j),-1,-1,0);
                for (int k = a+1; k < b && pos[k]-i <= 31; ++k) {
                    auto& list = partners[k];
                    auto it = std::lower_bound(list.begin(),list.end(),b);
                    while (it != list.begin()) {
                        int h = *--it;
                        if (pos[k]-i+j-pos[h]-2 > 30) break;
                        v.offer(dp[k*d+h].score+inside(s,i,j,pos[k],pos[h]),k,h,1);
                    }
                }
                for (int e = a+1; e < b; ++e)
                    v.offer(many[row+e].score+multi+gap(e,b,unpaired),e,-1,2);
            }
        }
        Cell best{0};
        for (int a = 0; a < d; ++a) {
            Cell prev{right[a]};
            for (int h = 0; h < a; ++h) prev.offer(ext[h].score+gap(h,a,0),h,-1,0);
            for (int b : partners[a]) ext[b].offer(prev.score+dp[a*d+b].score,a,prev.start,0);
            best.offer(ext[a].score+left[a],a,-1,0);
        }
        pt.assign(n,-1);
        std::vector<std::pair<int,int>> stack;
        for (int b = best.start; b >= 0; b = ext[b].prev) stack.emplace_back(ext[b].start,b);
        while (!stack.empty()) {
            auto [a,b] = stack.back();
            stack.pop_back();
            pt[pos[a]] = pos[b];
            pt[pos[b]] = pos[a];
            auto& v = dp[a*d+b];
            if (v.kind == 1) stack.emplace_back(v.start,v.prev);
            if (v.kind == 2) {
                int mode = 2;
                for (int e = v.start; e >= 0; ) {
                    auto& c = (mode == 2 ? many : one)[a*d+e];
                    stack.emplace_back(c.start,e);
                    e = c.prev;
                    mode = c.kind;
                }
            }
        }
        return best.score;
    }
};

struct Pyramid : Common {
    using Common::Common;
    struct Level {
        std::vector<Seq> members;
        GroupList groups;
        int inserted = 0;
    };
    Level levels[2][18];
    Ids genes;
    GroupList physical, blocks;
    std::unique_ptr<SparseFold> sparse;
    std::unordered_map<Seq,State> cache;

    void groups() {
        // Leave inert interiors at A during the reduced-alphabet phase.
        // Full domains remain available to both exact neighborhood scans.
        Mask read(units.size());
        std::set<Ids> phys, small;
        auto add = [&](Ids group, bool large) {
            unique_ids(group);
            group.erase(std::remove_if(group.begin(),group.end(),[&](int u){
                return units[u].size < 2;
            }),group.end());
            if (group.size() < 2) return;
            if (group.size() <= 8) small.insert(group);
            if (large) phys.insert(group);
        };
        for (auto& h : stems) add(h,true);
        for (auto& face : faces) {
            Ids local, wide;
            for (int u : face) {
                auto& t = units[u];
                if (u >= m && face.size() > 7 &&
                    (t.i == 0 || g.pt0[t.i-1] < 0) && (t.i+1 == p.n || g.pt0[t.i+1] < 0)) continue;
                read[u] = 1;
                local.push_back(u);
                if (u < m) {
                    auto& h = stems[owner[u]];
                    wide.insert(wide.end(),h.begin(),h.end());
                } else wide.push_back(u);
            }
            add(local,false);
            add(wide,true);
        }
        for (int u : movable) if (read[u]) genes.push_back(u);
        physical.assign(phys.begin(),phys.end());
        blocks.assign(small.begin(),small.end());
    }

    // Average-link agglomeration on normalized mutual information with
    // a physical prior. Limit the quadratic matrix to a local sample on
    // long puzzles, retaining the complete physical family at every level.
    void linkage(Level& level) {
        level.groups = physical;
        for (int u : genes) level.groups.push_back({u});
        int n = int(level.members.size());
        if (n < 8) return;
        Ids ids = genes;
        if (ids.size() > 128) {
            std::shuffle(ids.begin(),ids.end(),rng.gen);
            ids.resize(128);
        }
        int d = int(ids.size());
        GroupList clusters, values(d);
        Ids index(units.size(),-1);
        Weights entropy(d);
        std::vector<std::array<int,6>> freq(d);
        std::vector<Weights> sim(d,Weights(d));
        for (int i = 0; i < d; ++i) {
            int u = ids[i];
            index[u] = i;
            clusters.push_back({u});
            auto& t = units[u];
            for (auto& s : level.members) {
                int k = 0;
                while (k+1 < t.size && !same(t.read(s),t.words[k])) ++k;
                ++freq[i][k];
                values[i].push_back(k);
            }
            for (int f : freq[i]) if (f) entropy[i] -= double(f)/n*std::log(double(f)/n);
        }
        for (auto& group : physical) for (int u : group) if (index[u] >= 0)
            for (int v : group) if (index[v] >= 0) {
                auto& w = sim[index[u]][index[v]];
                w = std::max(w,.12/std::sqrt(double(group.size())));
            }
        for (int i = 0; i < d; ++i) for (int j = 0; j < i; ++j) {
            double mi = 0;
            if (entropy[i]*entropy[j] > 1e-12) {
                int joint[6][6]{};
                for (int k = 0; k < n; ++k) ++joint[values[i][k]][values[j][k]];
                for (int a = 0; a < 6; ++a) for (int b = 0; b < 6; ++b)
                    if (int c = joint[a][b])
                        mi += double(c)/n*std::log(double(c*n)/(freq[i][a]*freq[j][b]));
                mi /= std::sqrt(entropy[i]*entropy[j]);
            }
            sim[i][j] = sim[j][i] = sim[i][j]+mi+.0001*rng.uniform();
        }
        for (int z = 1; z < d && !done(); ++z) {
            int a = 0, b = 0;
            double best = -1;
            for (int i = 0; i < d; ++i) if (!clusters[i].empty())
                for (int j = 0; j < i; ++j) if (!clusters[j].empty() && sim[i][j] > best) {
                    a = i; b = j; best = sim[i][j];
                }
            double na = clusters[a].size(), nb = clusters[b].size();
            for (int k = 0; k < d; ++k) if (k != a && k != b)
                sim[k][a] = sim[a][k] = (na*sim[a][k]+nb*sim[b][k])/(na+nb);
            clusters[a].insert(clusters[a].end(),clusters[b].begin(),clusters[b].end());
            clusters[b].clear();
            if (int(na+nb) <= std::clamp(d/2,12,48)) level.groups.push_back(clusters[a]);
        }
    }

    struct Work {
        State base;
        Ids ids;
        int cursor = 0, last = 0, serial = 0;
        double priority = 0;
        bool operator<(const Work& b) const {
            return std::tie(priority,serial) > std::tie(b.priority,b.serial);
        }
    };
    std::priority_queue<Work> scans, redesign;
    std::unordered_set<Seq> scheduled, screened;
    int serial = 0;
    double champion = 1e30;

    void schedule(const State& a) {
        if (a.bp > 6 || !a.bp || done() || scans.size() >= 48 || !scheduled.insert(a.seq).second) return;
        Ids order = focus(a);
        double score = a.merit(.08);
        champion = std::min(champion,score);
        int d = int(order.size());
        // cursor enumerates singles then all distinct pairs in defect order.
        scans.push({a,order,0,d+d*(d-1)/2,serial++,score});
        Mask direct(units.size());
        for (int i : a.defects) direct[at[i]] = 1;
        Ids rank_of(units.size(),d);
        for (int i = 0; i < d; ++i) rank_of[order[i]] = i;
        std::vector<std::pair<double,Ids>> ranked;
        for (auto& group : blocks) {
            bool hit = false;
            double w = 0;
            for (int u : group) { hit |= direct[u]; w += 1./(1+rank_of[u]); }
            if (hit && group.size() >= 3) ranked.emplace_back(-w/std::sqrt(group.size()),group);
        }
        if (d >= 3) ranked.emplace_back(-.5,Ids(order.begin(),order.begin()+std::min(d,5)));
        std::sort(ranked.begin(),ranked.end());
        for (int i = 0; i < std::min<int>(4,ranked.size()); ++i) {
            auto& group = ranked[i].second;
            int size = 1;
            for (int u : group) size *= units[u].size;
            redesign.push({a,group,0,size,serial++,score+.01*i});
        }
    }

    // A work item survives a burst with its exact mixed-radix cursor.
    // Overlapping blocks share the screened set. No quota repair or
    // randomness is permitted between the two edits of a double mutant.
    void burst(bool small) {
        auto& queue = small ? redesign : scans;
        if (queue.empty() || done()) return;
        auto job = queue.top();
        queue.pop();
        auto& a = job.base;
        prepare(a);
        const char* stage = small ? "invb_bfs" : "invb_dbl";
        progress(stage);
        std::vector<std::pair<double,Seq>> batch;
        double limit = std::max(.60,a.gap+.35);
        auto screen_one = [&](Seq s) {
            if (seen.count(s) || !legal(s) || !screened.insert(s).second) return;
            double et = energy(s,target), gap = margin(s,et,false);
            if (gap <= limit+1e-7) batch.emplace_back(gap+.012*et,std::move(s));
        };
        int attempts = 0;
        while (!done() && job.cursor < job.last && attempts < 384 && batch.size() < 48) {
            int code = job.cursor++;
            Seq s = a.seq;
            if (small) {
                ++attempts;
                int edits = 0;
                for (int u : job.ids) {
                    auto& t = units[u];
                    auto w = t.words[code%t.size];
                    code /= t.size;
                    edits += !same(w,t.read(s));
                    t.put(s,w);
                }
                if (edits >= 3) screen_one(std::move(s));
            } else {
                int d = int(job.ids.size()), i = code, j = -1;
                if (code >= d) {
                    code -= d;
                    // Finish doubles among the first k units before
                    // introducing the next, more distant suppressor.
                    j = 1;
                    while (code >= j) { code -= j; ++j; }
                    i = code;
                }
                auto& u = units[job.ids[i]];
                for (int k = 0; k < u.size; ++k) {
                    if (same(u.words[k],u.read(a.seq))) continue;
                    u.put(s,u.words[k]);
                    if (j < 0) { ++attempts; screen_one(s); continue; }
                    auto& v = units[job.ids[j]];
                    for (int l = 0; l < v.size; ++l) {
                        if (same(v.words[l],v.read(a.seq))) continue;
                        v.put(s,v.words[l]);
                        ++attempts;
                        screen_one(s);
                    }
                }
            }
        }
        std::sort(batch.begin(),batch.end());
        for (auto& [score,s] : batch) {
            if (done()) break;
            State b;
            if (fold(s,stage,b)) {
                if (b.merit(.08) < champion-1e-6) schedule(b);
            }
        }
        if (job.cursor < job.last) {
            job.priority += .002;
            queue.push(std::move(job));
        }
    }

    // Each common closing pair permits the rival's interior to replace
    // the target interior without changing any outside loop. Sum the
    // best disjoint gains by weighted interval scheduling.
    double mosaic(const Seq& s, double et, double limit) {
        double bound = margin(s,et,false);
        if (bound > limit || !sparse) return bound;
        std::vector<std::tuple<int,int,double>> intervals;
        for (auto& r : refs) {
            int last = -1;
            for (int j = 0; j < p.n; ++j) {
                int i = g.pt0[j];
                if (i < 0 || i >= j || i != r.pt[j] || i <= last) continue;
                bool valid = true, changed = false;
                for (int k = i+1; k < j; ++k) {
                    changed |= g.pt0[k] != r.pt[k];
                    if (r.pt[k] > k && !is_canonical(s[k],s[r.pt[k]])) { valid = false; break; }
                }
                if (!changed || !valid) continue;
                auto pt = g.pt0;
                std::copy(r.pt.begin()+i+1,r.pt.begin()+j,pt.begin()+i+1);
                auto local = reference(pt);
                double gain = et-energy(s,local);
                if (gain > limit) return gain;
                if (gain > 0) intervals.emplace_back(j,i,gain);
                last = j;
            }
        }
        std::sort(intervals.begin(),intervals.end());
        Weights dp(p.n+1);
        int end = 0;
        for (auto [j,i,gain] : intervals) {
            while (end <= j) { dp[end+1] = dp[end]; ++end; }
            dp[j+1] = std::max(dp[j+1],dp[i]+gain);
        }
        return std::max(bound,dp[end]);
    }

    static auto fitness(const State& a, int family) {
        return std::make_tuple(a.merit(.03*family),a.gap,a.bp);
    }
    bool trial(Seq s, State& a, const State* parent = nullptr, int family = 0) {
        if (done() || !repair(s)) return false;
        auto found = cache.find(s);
        if (found != cache.end()) { a = found->second; return true; }
        if (seen.count(s)) return false;
        bool raw = sparse && s.find('U') == Seq::npos;
        if (parent && p.folder != "LinearFoldE") {
            double limit = parent->merit(.03*family);
            if (mosaic(s,energy(s,target),limit) > limit+1e-6) return false;
        }
        if (raw) {
            Ids pt;
            int cost = sparse->predict(s,pt);
            a.seq = s;
            a.et = energy(s,target);
            a.pred = brackets_from_pt(pt);
            a.bp = bp_distance(pt,g.pt0);
            a.gap = std::max(0.,std::round(a.et*100-cost)*.01);
            remember(pt);
            for (int i = 0; i < p.n; ++i) if (pt[i] != g.pt0[i]) a.defects.push_back(i);
            // Warm-up and promising designs are also folded by the judge.
            if (cache.size() < 8 || a.gap < .005 || a.bp <= 6 || a.bp < out.bp) {
                State verified;
                if (!fold(s,"invb_pyr",verified)) return false;
                if (std::abs(a.gap-verified.gap) > .005) sparse.reset();
                a = std::move(verified);
            }
        } else if (!fold(s,"invb_pyr",a)) return false;
        if (cache.size() >= 24000) cache.clear();
        cache.emplace(s,a);
        if (a.bp <= 6 && (a.merit(.08) <= champion+.1 || scheduled.size() < 3)) schedule(a);
        return true;
    }

    void point(Seq& s, int u) {
        auto& t = units[u];
        if (sparse && t.j < 0) {
            char next = s[t.i] == 'A' ? 'G' : 'A';
            if (rng.uniform() >= .94 && s[t.i] != 'C') next = 'C';
            s[t.i] = next;
        } else change(s,u,sparse || rng.uniform() < .45);
    }
    Seq founder(int turn) {
        if (!elite.empty() && (polish || turn%5 == 4)) {
            rank(elite,turn%2 ? 0 : .03);
            Seq s = elite[rng.index(std::min<int>(elite.size(),12))].seq;
            if (!physical.empty()) copy(s,rng.pick(elite).seq,rng.pick(physical));
            for (int i = 0; i < 3+int(genes.size())/10; ++i) point(s,rng.pick(genes));
            return s;
        }
        if (!sparse && turn%3 == 2) return opening(turn/3);
        Seq s(p.n,'A');
        for (int h = 0; h < nh; ++h) {
            int dir = turn < 8 ? (turn+h)%2 : rng.index(2);
            for (int k = 0; k < int(stems[h].size()); ++k) {
                auto& t = units[stems[h][k]];
                int v = turn == 0 ? 0 : turn%3 == 0 ? dir : turn%3 == 1 ? dir^(k%2) : rng.index(2);
                s[t.i] = "GC"[v]; s[t.j] = "CG"[v];
                if (!sparse && turn > 3 && rng.uniform() < .1) t.put(s,t.words[rng.index(t.size)]);
            }
        }
        if (turn) for (auto& l : loops) if (l.deps.size() == 1 && l.units.size() > 3)
            s[units[l.units.front()].i] = 'G';
        if (turn >= 8) for (int u : genes) if (u >= m && rng.uniform() < .5)
            s[units[u].i] = rng.uniform() < .94 ? 'G' : 'C';
        normalize(s);
        return s;
    }

    int proposals = 0;
    void mix(State a, int family) {
        prepare(a);
        auto attempt = [&](Seq s, bool& gain) {
            State b;
            if (trial(std::move(s),b,&a,family) && fitness(b,family) <= fitness(a,family)) {
                gain |= fitness(b,family) < fitness(a,family);
                a = std::move(b);
                prepare(a);
            }
            if (++proposals%96 == 0 && !done()) {
                burst(false);
                burst(true);
                prepare(a);
            }
        };
        Ids order = genes;
        for (int pass = 0; pass < 5 && !done(); ++pass) {
            bool gain = false;
            std::shuffle(order.begin(),order.end(),rng.gen);
            for (int u : order) {
                if (done()) return;
                Seq s = a.seq;
                point(s,u);
                attempt(std::move(s),gain);
            }
            if (!gain) break;
        }
        for (auto& level : levels[family]) {
            if (done()) return;
            auto& members = level.members;
            if (std::find(members.begin(),members.end(),a.seq) == members.end()) {
                ++level.inserted;
                if (members.size() < 224) members.push_back(a.seq);
                else if (rng.index(level.inserted) < 224) members[rng.index(224)] = a.seq;
                if (level.inserted == 1 || level.inserted == 8 || level.inserted%16 == 0) linkage(level);
            }
            bool gain = false;
            std::shuffle(level.groups.begin(),level.groups.end(),rng.gen);
            for (auto& group : level.groups) {
                if (done()) return;
                Seq s = a.seq;
                for (int k = 0; k < 7 && s == a.seq; ++k) copy(s,rng.pick(members),group);
                if (s == a.seq && group.size() == 1 && rng.uniform() < .08) point(s,group[0]);
                if (s != a.seq) attempt(std::move(s),gain);
            }
            if (!gain) break;
        }
    }

    void run(const std::vector<Seq>& seeds) {
        if (!valid) return;
        initialize(seeds,"invb_pyr");
        if (done() || (polish && elite.empty())) return;
        groups();
        for (auto& a : elite) { cache.emplace(a.seq,a); schedule(a); }
        if (genes.empty()) {
            if (elite.empty()) {
                Seq s = opening(0);
                State a;
                trial(s,a);
            }
            return;
        }
        if (p.folder == "Vienna" && p.states[0].type == "single" && !polish &&
            !bounds.has_pair_bounds && !bounds.has_consec && 2*m < .78*p.n && p.n <= 300 &&
            cegar_lns::Search::ef_loops_fit(g.pt0) &&
            std::none_of(p.locked.begin(),p.locked.end(),[](bool b){ return b; }))
            sparse = std::make_unique<SparseFold>(hub.v1,p.n);
        double expand = start+(deadline-start)*(1510./1800.);
        int idle = 0;
        for (int turn = 0; !done() && idle < 64; ++turn) {
            if (sparse && now_sec() >= expand) {
                sparse.reset();
                cache.clear();
                for (auto& a : elite) cache.emplace(a.seq,a);
                for (auto& family : levels) for (auto& level : family) level = Level{};
                rank(elite,.03);
                Pool starts = elite;
                for (int i = 0; i < std::min<int>(8,starts.size()) && !done(); ++i)
                    mix(starts[i],i%4 == 0);
            }
            int prev = out.evals;
            State a;
            if (turn < int(seeds.size()) && turn < int(elite.size())) mix(elite[turn],turn%4 == 0);
            else if (trial(founder(turn),a)) mix(a,turn%4 == 0);
            burst(false);
            burst(true);
            idle = out.evals == prev && !sparse && scans.empty() && redesign.empty() ? idle+1 : 0;
        }
    }
};
} // namespace detail

inline void solve_solver_a_factors(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                   double deadline, std::atomic<bool>& stop_flag,
                                   int worker_id, int seed, SolveOutcome& out,
                                   const std::vector<std::string>& init_seqs = {},
                                   bool polish_only = false) {
    inv_de::detail::solve<detail::Anneal>(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only);
}

inline void solve_solver_b_pyramid(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                   double deadline, std::atomic<bool>& stop_flag,
                                   int worker_id, int seed, SolveOutcome& out,
                                   const std::vector<std::string>& init_seqs = {},
                                   bool polish_only = false) {
    inv_de::detail::solve<detail::Pyramid>(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only);
}
} // namespace rnanvil::inv_ab
