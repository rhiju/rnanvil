// Derivative work of Autokit inv_rna solver_d / solver_e (solver_d_warm.py,
// solver_e.py), MIT License, Copyright (c) 2026 Amit Kohli.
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
#include "solver_cegar_lns.hpp"  // lock-filtered Unit and EF loop bounds
#include <array>
#include <map>
#include <numeric>
#include <tuple>

namespace rnanvil::inv_de {
namespace detail {

using Seq = std::string;
using Ids = std::vector<int>;
using Mask = std::vector<char>;
using Weights = std::vector<double>;
using Counts = std::array<int, 3>; // GC, AU, GU
using cegar_lns::Unit;
using cegar_lns::Word;

struct Random {
    std::mt19937_64 gen;
    explicit Random(uint64_t seed) : gen(seed) {}
    int index(int n) { return int(gen() % n); }
    double uniform() { return (gen() >> 11) * 0x1.0p-53; }
    template<class T> const T& pick(const std::vector<T>& v) { return v[index(v.size())]; }
    int draw(const Weights& w) {
        double r = uniform() * std::accumulate(w.begin(), w.end(), 0.);
        for (int k = 0; k < int(w.size()); ++k) if ((r -= w[k]) < 0) return k;
        return index(w.size());
    }
};

struct State {
    Seq seq, pred;
    int bp = 0, debt = 0;
    double gap = 0, et = 0;
    Ids defects; // positions with a wrong partner
    Weights tests;
    std::vector<std::pair<int,int>> contacts;
    Seq mask;
    double merit(double weight = .13) const { return gap + weight * bp + 2 * debt; }
};
using Pool = std::vector<State>;

struct Loop {
    Ids units, deps; // unpaired units, incident pairs
    int owner;
};

struct Reference {
    Ids pt;
    std::vector<short> pt1;
    Ids extras;
    double bonus = 0;
};

struct Proposal {
    Seq seq;
    double score;
    int origin;
};
using Batch = std::vector<Proposal>;

struct Search {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    const double deadline, start = now_sec();
    std::atomic<bool>& stop;
    SolveOutcome& out;
    Random rng;
    const bool ef, polish;
    const int m, nh;
    std::vector<Unit> units;
    Ids at, movable, owner;
    std::vector<Ids> stems, modules, neighbors;
    std::vector<Loop> loops;
    std::map<Seq,std::vector<std::pair<double,Seq>>> library;
    QuotaBounds bounds;
    Reference target;
    std::deque<Reference> bank;
    std::vector<Reference> refs;
    std::unordered_set<Seq> seen, pending;
    EternaFoldParams::ViterbiWS ws;
    Ids x, tid;
    std::vector<short> S, S1;
    bool valid = true;

    Search(const Puzzle& pz, const TargetGraph& graph, EngineHub& engine, double end,
           std::atomic<bool>& flag, SolveOutcome& result, uint64_t seed, bool only)
        : p(pz), g(graph), hub(engine), deadline(end), stop(flag), out(result), rng(seed),
          ef(p.folder == "EternaFold" || p.folder == "LinearFoldE"), polish(only),
          m(g.pairs_0.size()), nh(std::max(1, int(g.stems.size()))), at(p.n),
          stems(nh), modules(nh), bounds(QuotaBounds::build(p,g)) {
        // Use original quota distances. Propagated complementary bounds would
        // double-count a single borrowed pair during restitution.
        bounds.lo[0] = std::max(0,p.con.min_gc);
        bounds.lo[1] = std::max(0,p.con.min_au);
        bounds.lo[2] = std::max(0,p.con.min_gu);
        bounds.hi[0] = p.con.max_gc < 0 ? m : p.con.max_gc;
        bounds.hi[1] = p.con.max_au < 0 ? m : p.con.max_au;
        bounds.hi[2] = p.con.max_gu < 0 ? m : p.con.max_gu;
        if (p.con.min_pairs > m || (ef && (!hub.ef.loaded || !fits(g.pt0)))) valid = false;
        auto add = [&](int i, int j, int h) {
            int u = units.size();
            at[i] = u;
            if (j >= 0) at[j] = u;
            units.emplace_back(p,i,j);
            if (!units.back().size) valid = false;
            if (units.back().size > 1) movable.push_back(u);
            owner.push_back(h);
            modules[h].push_back(u);
            if (j >= 0) stems[h].push_back(u);
        };
        for (auto [i,j] : g.pairs_0) add(i,j,g.pair_to_stem[i]);
        // Assign the inside loop to its closing stem, exterior bases to
        // the closest paired position. Every unit has exactly one donor.
        Ids stack;
        int left = -1, right = 0;
        for (int i = 0; i < p.n; ++i) {
            if (g.pt0[i] >= 0) {
                left = i;
                if (g.pt0[i] > i) stack.push_back(i);
                else stack.pop_back();
                continue;
            }
            if (right <= i) {
                right = i + 1;
                while (right < p.n && g.pt0[right] < 0) ++right;
            }
            int near = left < 0 || (right < p.n && right-i < i-left) ? right : left;
            add(i,-1, !stack.empty() ? g.pair_to_stem[stack.back()] :
                       near == p.n ? 0 : g.pair_to_stem[near]);
        }
        neighbors.resize(units.size());
        auto connect = [&](int u, int v) {
            if (u != v && units[v].size > 1) neighbors[u].push_back(v);
        };
        for (int i = 1; i < p.n; ++i) {
            connect(at[i],at[i-1]);
            connect(at[i-1],at[i]);
        }
        for (int u = -1; u < m; ++u) {
            int i = u < 0 ? -1 : units[u].i, j = u < 0 ? p.n : units[u].j;
            Loop loop{{},{},u < 0 ? 0 : owner[u]};
            if (u >= 0) loop.deps.push_back(u);
            for (int k = i+1; k < j; ++k) {
                if (g.pt0[k] < 0) loop.units.push_back(at[k]);
                else {
                    loop.deps.push_back(at[k]);
                    k = g.pt0[k];
                }
            }
            if (loop.units.empty() && loop.deps.size() <= 2) continue;
            Ids group = loop.deps;
            group.insert(group.end(),loop.units.begin(),loop.units.end());
            if (group.size() <= 18) for (int a : group) for (int b : group) connect(a,b);
            if (u < 0 && !loop.units.empty()) loop.owner = owner[loop.units[0]];
            loops.push_back(std::move(loop));
        }
        target = reference(g.pt0);
    }

    bool done() const { return out.solved || stop.load(std::memory_order_relaxed) || now_sec() >= deadline; }
    bool fits(const Ids& pt) const { return !ef || cegar_lns::Search::ef_loops_fit(pt); }
    Reference reference(const Ids& pt) const {
        Reference r;
        r.pt = pt;
        if (!ef) {
            Vienna1Engine::pt0_to_pt1(pt,r.pt1);
            r.bonus = state_bonus_mag(pt,p.states[0]);
        }
        for (int i = 0; i < p.n; ++i)
            if (pt[i] > i && pt[i] != g.pt0[i]) r.extras.push_back(i);
        return r;
    }
    void remember(const Ids& pt) {
        if (pt == g.pt0 || !fits(pt)) return;
        auto it = std::find_if(bank.begin(),bank.end(),[&](auto& r){ return r.pt == pt; });
        if (it != bank.end()) bank.erase(it);
        bank.push_front(reference(pt));
        if (bank.size() > 32) bank.pop_back();
    }
    double energy(const Seq& s, Reference& r) {
        if (ef) return -hub.ef.target_score_ws(s,r.pt,x,tid);
        const bool v1 = p.folder == "Vienna";
        if (!(v1 ? hub.v1.has_energy_pt() : hub.v2.has_energy_pt()))
            return hub.state_energy(p,s,0,brackets_from_pt(r.pt));
        Vienna1Engine::encode_seq(s,S,S1);
        return .01 * (v1 ? hub.v1.energy_pt_cc(s,r.pt1.data(),S.data(),S1.data())
                         : hub.v2.energy_pt_cc(s,r.pt1.data(),S.data(),S1.data())) - r.bonus;
    }
    double projected(const Seq& s, Reference& r) {
        Ids pt;
        for (int i : r.extras) if (!is_canonical(s[i],s[r.pt[i]])) {
            if (pt.empty()) pt = r.pt;
            pt[i] = pt[r.pt[i]] = -1;
        }
        if (pt.empty()) return energy(s,r);
        if (!fits(pt)) return 1e9;
        auto tmp = reference(pt);
        return energy(s,tmp);
    }
    void prepare(const State& a) {
        pending.clear();
        refs.clear();
        auto pt = pair_table(a.pred);
        if (pt != g.pt0 && fits(pt)) refs.push_back(reference(pt));
        std::vector<std::pair<double,int>> order;
        for (int k = 0; k < int(bank.size()); ++k)
            if (bank[k].pt != pt) order.emplace_back(projected(a.seq,bank[k]),k);
        std::sort(order.begin(),order.end());
        for (auto [e,k] : order) {
            if (refs.size() >= 4) break;
            refs.push_back(bank[k]);
        }
    }

    Counts counts(const Seq& s) const {
        Counts c{};
        for (int u = 0; u < m; ++u) ++c[units[u].read(s).kind];
        return c;
    }
    int debt(const Counts& c) const { return bounds.pair_viol(c.data()); }
    int runs(const Seq& s) const {
        int v = 0;
        if (bounds.has_consec) check_consec_ok(s,p.con.max_consec,&v);
        return v;
    }
    static bool same(Word a, Word b) { return a.a == b.a && a.b == b.b; }
    static bool allowed(const Unit& t, Word w) {
        for (int k = 0; k < t.size; ++k) if (same(w,t.words[k])) return true;
        return false;
    }
    void normalize(Seq& s) {
        for (auto& t : units) if (!allowed(t,t.read(s))) {
            int best = -1;
            Word choice{};
            for (int k = 0; k < t.size; ++k) {
                auto w = t.words[k];
                int score = 4 * ((w.a == s[t.i]) + (t.j >= 0 && w.b == s[t.j])) + (w.kind <= 0);
                if (score > best) { best = score; choice = w; }
            }
            t.put(s,choice);
        }
    }
    void change(Seq& s, int u, bool flip = false) {
        auto& t = units[u];
        Word old = t.read(s), rev{old.b,old.a,old.kind};
        if (t.size < 2) return;
        if (flip && t.j >= 0 && allowed(t,rev)) { t.put(s,rev); return; }
        Word w;
        do { w = t.words[rng.index(t.size)]; } while (same(w,old));
        t.put(s,w);
    }
    void copy(Seq& s, const Seq& donor, const Ids& group) const {
        for (int u : group) units[u].put(s,units[u].read(donor));
    }
    // Restore by external exchanges first. Each accepted pass strictly
    // decreases the resource deficit or the exact number of run violations.
    bool repair(Seq& s, const Mask& keep = {}, int allowance = 0) {
        Counts c = counts(s);
        int bad = debt(c);
        while (bad > allowance && !done()) {
            double best = 1e30;
            int pick = -1;
            Word chosen{};
            int begin = rng.index(m);
            for (int q = 0; q < m; ++q) {
                int u = (begin+q)%m;
                auto& t = units[u];
                if (t.size < 2 || (!keep.empty() && keep[u])) continue;
                Word old = t.read(s);
                for (int k = 0; k < t.size; ++k) {
                    Word w = t.words[k];
                    auto next = c;
                    --next[old.kind]; ++next[w.kind];
                    int d = debt(next);
                    if (d >= bad) continue;
                    double cost = 4*d + rng.uniform()*2 + (w.kind == 2 ? .65 : 0);
                    // Price both adjacent stacks, including the orientation
                    // of half-locked donors. The table is in centikcal/mol.
                    if (!ef) {
                        auto& stack = p.folder == "Vienna" ? hub.v1.stack_table : hub.v2.stack_table;
                        auto code = [](Word z) { return 2*z.kind + (z.a == 'C' || z.a == 'U'); };
                        int i = t.i, j = t.j;
                        if (i && g.pt0[i-1] == j+1) {
                            int v = code(units[at[i-1]].read(s));
                            cost += .01*(stack[v][code(w)]-stack[v][code(old)]);
                        }
                        if (i+1 < j-1 && g.pt0[i+1] == j-1) {
                            int v = code(units[at[i+1]].read(s));
                            cost += .01*(stack[code(w)][v]-stack[code(old)][v]);
                        }
                    }
                    if (old.kind == 0) cost += 3./stems[owner[u]].size();
                    if (cost < best) { pick = u; chosen = w; best = cost; }
                }
                if (q >= 24 && pick >= 0) break;
            }
            if (pick < 0) return false;
            auto& t = units[pick];
            --c[t.read(s).kind]; ++c[chosen.kind];
            t.put(s,chosen);
            bad = debt(c);
        }
        if (bad > allowance) return false;
        for (int v = runs(s); v > 0 && !done(); ) {
            bool improved = false;
            for (int u : movable) {
                if (!keep.empty() && keep[u]) continue;
                auto& t = units[u];
                if (!consec_viol_at(s,t.i,p.con.max_consec) &&
                    (t.j < 0 || !consec_viol_at(s,t.j,p.con.max_consec))) continue;
                Word old = t.read(s);
                for (int k = 0; k < t.size; ++k) {
                    Word w = t.words[k];
                    auto next = c;
                    if (u < m) { --next[old.kind]; ++next[w.kind]; }
                    if (debt(next) > allowance) continue;
                    t.put(s,w);
                    int r = runs(s);
                    if (r < v) { c = next; v = r; improved = true; break; }
                    t.put(s,old);
                }
                if (improved) break;
            }
            if (!improved) return false;
        }
        return !runs(s);
    }

    // Keep the engine's scratch space across folds. Even bp=0 with outstanding
    // debt is only a walk state. Only an independent exact verdict sets stop.
    bool judge(const Seq& s, const char* phase, State& a, bool isolated = false) {
        if (done() || !seen.insert(s).second) return false;
        ++out.evals;
        auto ev = hub.evaluate(p,s,false,&ws);
        if (ev.bp == 0 && ev.solved) ev = hub.evaluate(p,s,true);
        if (ev.preds[0].size() != s.size()) return false;
        a.seq = s;
        a.pred = ev.preds[0];
        a.et = ev.e_targets[0];
        a.bp = ev.bp;
        a.gap = std::max(0.,ev.state_gaps[0]);
        a.debt = debt(counts(s));
        auto pt = pair_table(a.pred);
        if (!isolated) remember(pt);
        a.tests.assign(nh,0.);
        a.mask.assign(nh,'1');
        for (int i = 0; i < p.n; ++i) if (pt[i] != g.pt0[i]) {
            int h = owner[at[i]];
            a.defects.push_back(i);
            if (g.pt0[i] > i) { a.tests[h] += 2; a.mask[h] = '0'; }
            if (pt[i] > i) {
                int k = owner[at[pt[i]]];
                a.tests[h] += .35;
                if (k != h) { a.tests[k] += .35; a.contacts.emplace_back(h,k); }
            }
        }
        bool hit = ev.solved && ev.bp == 0;
        if (hit || (!a.debt && (out.seq.empty() || a.bp < out.bp ||
                               (a.bp == out.bp && ev.gap < out.gap)))) {
            out.seq = s;
            out.bp = ev.bp;
            out.gap = ev.gap;
            out.solved = hit;
            out.stage = phase;
            out.reasons = std::move(ev.reasons);
            if (hit) stop.store(true);
        }
        progress(phase,hit);
        return true;
    }
    void progress(const char* phase, bool force = false) {
        emit_wasm_progress(out.evals,out.seq.empty() ? p.n : out.bp,out.gap,start,phase,out.seq,force);
    }

    // Ranking only. Project away noncanonical extra pairs instead of
    // discarding the whole rival when a single contact changes.
    void screen(Batch& b, Seq s, int origin, const State& a, int allowance = 0,
                double penalty = 0) {
        if (done() || seen.count(s) || !pending.insert(s).second || runs(s)) return;
        int d = debt(counts(s));
        if (d > allowance) return;
        double et = energy(s,target), er = et + 4, positive = 0;
        for (auto& r : refs) {
            double e = projected(s,r);
            positive += std::max(0.,et-e);
            er = std::min(er,e);
        }
        int edits = 0;
        for (int i = 0; i < p.n; ++i) edits += s[i] != a.seq[i];
        double score = std::max(-4.,et-er) + .018*(et-a.et) + .008*edits
                     + .065*positive + penalty;
        b.push_back({std::move(s),score,origin});
    }
    Pool fold_batch(Batch& b, int limit, const char* phase, bool isolated = false) {
        std::stable_sort(b.begin(),b.end(),[](auto& a, auto& c){ return a.score < c.score; });
        Pool result;
        std::map<int,int> per_origin;
        Ids tail;
        auto fold = [&](int k) {
            State a;
            if (judge(b[k].seq,phase,a,isolated)) result.push_back(std::move(a));
        };
        for (int k = 0; k < int(b.size()) && !done(); ++k) {
            if (limit >= int(b.size()) ||
                (int(result.size()) < limit-1 && ++per_origin[b[k].origin] <= 3)) fold(k);
            else tail.push_back(k);
        }
        if (!tail.empty() && limit > 1)
            std::swap(tail[0],tail[rng.index(std::min(int(tail.size()),4*limit))]);
        for (int k : tail) {
            if (done() || int(result.size()) >= limit) break;
            fold(k);
        }
        return result;
    }
    Seq opening(int variant) {
        const int (*stack)[6] = ef ? nullptr : p.folder == "Vienna" ? hub.v1.stack_table : hub.v2.stack_table;
        Seq s = make_quota_opening(p,g,rng.gen,variant,stack);
        normalize(s);
        if (variant % 3 == 0) for (auto& l : loops) {
            if (l.deps.size() != 1 || l.units.size() < 4) continue;
            int i = units[l.units.front()].i;
            if (!p.locked[i]) s[i] = 'G';
        }
        return s;
    }
    Weights hotspots(const State& a) const {
        Weights w(units.size());
        for (int i : a.defects) for (int j = std::max(i-1,0); j <= std::min(p.n-1,i+1); ++j)
            if (units[at[j]].size > 1)
                w[at[j]] += (i == j ? 7 : 2) + (g.pt0[i] >= 0);
        return w;
    }
    Mask patch(const State& a, int width) const {
        Mask core(units.size());
        for (int i : a.defects)
            for (int j = std::max(i-1,0); j <= std::min(p.n-1,i+1); ++j) core[at[j]] = 1;
        Mask active = core;
        for (int u = 0; u < m; ++u) if (core[u])
            for (int v : stems[owner[u]]) active[v] = 1;
        if (width) for (auto& l : loops) {
            auto hot = [&](int u){ return core[u]; };
            if (std::any_of(l.deps.begin(),l.deps.end(),hot) ||
                std::any_of(l.units.begin(),l.units.end(),hot)) {
                for (int u : l.deps) active[u] = 1;
                for (int u : l.units) active[u] = 1;
            }
        }
        if (width >= 2) {
            auto old = active;
            for (int u : movable) if (old[u]) for (int v : neighbors[u]) active[v] = 1;
        }
        return active;
    }
    // Exact conditional target optimization with a fixed boundary. The
    // caller can pin a particular mutation or keep the rest of a stem fixed.
    void complete(Seq& s, Ids free, int sweeps = 2) {
        double e = energy(s,target);
        for (int pass = 0; pass < sweeps && !done(); ++pass) {
            std::shuffle(free.begin(),free.end(),rng.gen);
            bool changed = false;
            for (int u : free) {
                if (done()) break;
                auto& t = units[u];
                Word best = t.read(s);
                for (int k = 0; k < t.size; ++k) {
                    t.put(s,t.words[k]);
                    double v = energy(s,target);
                    if (v < e-1e-6) { best = t.words[k]; changed = true; e = v; }
                }
                t.put(s,best);
            }
            if (!changed) break;
        }
    }
    // Compile the exact small-loop library once per closing-pair context.
    // For multibranch and exterior loops, jointly coupled dangles are
    // optimized in the full sequence instead of caching a partial context.
    void set_loop(Seq& s, const Loop& l, double temperature) {
        Ids free;
        for (int u : l.units) if (units[u].size > 1) free.push_back(u);
        if (free.empty()) return;
        if (free.size() > 5 || l.deps.empty() || l.deps.size() > 2 ||
            units[l.deps[0]].i > units[l.units.front()].i ||
            units[l.deps[0]].j < units[l.units.back()].i) {
            complete(s,free,1);
            return;
        }
        Seq key = std::to_string(l.units[0]) + "/";
        for (int u : l.deps) { key += s[units[u].i]; key += s[units[u].j]; }
        if (library.size() >= 256) library.clear();
        auto& words = library[key];
        if (words.empty()) {
            Seq trial = s, word(free.size(),'A');
            for (int code = 0; code < (1 << (2*free.size())) && !done(); ++code) {
                int v = code;
                for (int k = 0; k < int(free.size()); ++k) {
                    trial[units[free[k]].i] = word[k] = "AGCU"[v%4];
                    v /= 4;
                }
                words.emplace_back(energy(trial,target),word);
            }
            std::sort(words.begin(),words.end());
        }
        if (words.empty()) return;
        int pick = 0;
        if (temperature > 0) {
            Weights weights;
            for (auto& item : words)
                weights.push_back(std::exp((words.front().first-item.first)/temperature));
            pick = rng.draw(weights);
        }
        for (int k = 0; k < int(free.size()); ++k) s[units[free[k]].i] = words[pick].second[k];
    }
    template<class Submit>
    void local(const State& a, const Mask& active, Submit submit, int count) {
        auto w = hotspots(a);
        Ids hot;
        for (int u : movable) if (active[u]) {
            hot.push_back(u);
            w[u] += rng.uniform()*2;
        }
        if (hot.empty()) return;
        std::sort(hot.begin(),hot.end(),[&](int u,int v){ return w[u] > w[v]; });
        for (int k = 0; k < std::min(24,int(hot.size())) && !done(); ++k) {
            int u = hot[k];
            auto& t = units[u];
            for (int j = 0; j < t.size; ++j) {
                Seq s = a.seq;
                t.put(s,t.words[j]);
                if (s != a.seq) submit(s,u);
            }
        }
        for (auto& l : loops) {
            if (l.units.empty() || !active[l.units.front()]) continue;
            for (int mode = 0; mode < 4; ++mode) {
                Seq s = a.seq;
                for (int u : l.units) if (active[u] && units[u].size > 1)
                    s[units[u].i] = u == l.units.front() && mode ? 'G' :
                        u == l.units.back() && mode >= 2 ? (mode == 2 ? 'C' : 'G') : 'A';
                submit(s,l.units.front());
            }
        }
        for (int k = 0; k < count && !done(); ++k) {
            int u = hot[rng.index(k%5 ? std::min(6,int(hot.size())) : int(hot.size()))];
            Seq s = a.seq;
            if (k%8 == 0 && u < m) {
                for (int v : stems[owner[u]]) if (active[v]) change(s,v,true);
            } else {
                change(s,u);
                int n = k%3 == 0 ? 2+rng.index(5) : 1;
                while (n--) {
                    int v = !neighbors[u].empty() && rng.uniform() < .6 ?
                            rng.pick(neighbors[u]) : rng.pick(hot);
                    if (active[v] && v != u) change(s,v);
                }
            }
            submit(s,u);
        }
    }
};

struct SolverD : Search {
    using Search::Search;
    struct Pattern { Seq values; double delta; };
    struct Domain {
        int pair;
        Ids core;
        Reference deletion;
        // The entire frozen exterior is the key, including remote dangles.
        Seq boundary;
        int cursor = 0, size = 1;
        std::vector<Pattern> stable;
    };
    std::deque<Domain> guards;
    std::unordered_set<Seq> restored;
    Pool elite;

    void compile_domain(const State& a) {
        for (int i : a.defects) {
            if (g.pt0[i] <= i || stems[g.pair_to_stem[i]].size() != 1) continue;
            int u = at[i];
            if (g.children[i+1].size() > 1) continue;
            Ids core{u};
            int size = units[u].size, unpaired = 0;
            for (int k = i+1; k < g.pt0[i]; ++k) {
                core.push_back(at[k]);
                size *= units[at[k]].size;
                if (g.pt0[k] > k) k = g.pt0[k];
                else ++unpaired;
                if (size > 60000 || unpaired > 5) break;
            }
            if (size > 60000 || unpaired > 5) continue;
            for (int j : {i-1,g.pt0[i]+1}) if (j >= 0 && j < p.n && g.pt0[j] < 0 &&
                                               size*units[at[j]].size <= 60000) {
                core.push_back(at[j]);
                size *= units[at[j]].size;
            }
            Seq boundary = a.seq;
            for (int v : core) {
                boundary[units[v].i] = '-';
                if (v < m) boundary[units[v].j] = '-';
            }
            auto it = std::find_if(guards.begin(),guards.end(),[&](auto& d){
                return d.pair == u && d.boundary == boundary;
            });
            if (it == guards.end()) {
                auto pt = g.pt0;
                pt[i] = pt[g.pt0[i]] = -1;
                if (!fits(pt)) continue;
                remember(pt);
                if (guards.size() >= 5) guards.pop_front();
                guards.push_back({u,core,reference(pt),boundary,0,size,{}});
                it = std::prev(guards.end());
            }
            auto& d = *it;
            if (d.cursor == size) continue;
            // Resume the Cartesian product across batches on expensive engines.
            int end = std::min(size,d.cursor+4096);
            Seq s = a.seq, values(core.size(),0);
            for (; d.cursor < end && !done(); ++d.cursor) {
                int code = d.cursor;
                for (int k = 0; k < int(core.size()); ++k) {
                    auto& t = units[core[k]];
                    values[k] = char(code%t.size);
                    t.put(s,t.words[int(values[k])]);
                    code /= t.size;
                }
                double delta = energy(s,target)-energy(s,d.deletion);
                if (delta <= 1e-5) d.stable.push_back({values,delta});
            }
            std::sort(d.stable.begin(),d.stable.end(),[](auto& x,auto& y){ return x.delta < y.delta; });
            return;
        }
    }
    double stability(const Seq& s) {
        double cost = 0;
        Ids checked;
        for (auto& d : guards) {
            if (std::find(checked.begin(),checked.end(),d.pair) != checked.end()) continue;
            checked.push_back(d.pair);
            double delta = energy(s,target)-energy(s,d.deletion);
            if (delta > 1e-5) cost += .65 + 8*delta;
        }
        return cost;
    }
    void propagate(const State& a, Batch& b) {
        for (auto& d : guards) {
            Mask keep(units.size());
            for (int u : d.core) keep[u] = 1;
            int n = d.stable.size();
            for (int k = 0; k < std::min(n,64) && !done(); ++k) {
                const auto& pat = d.stable[k < 12 ? k : rng.index(n)];
                Seq s = a.seq;
                for (int j = 0; j < int(d.core.size()); ++j) {
                    auto& t = units[d.core[j]];
                    t.put(s,t.words[int(pat.values[j])]);
                }
                // Patterns are reversible. A changed context or donor can
                // invalidate a cached inequality, so always re-evaluate it.
                if (repair(s,keep) && energy(s,target) <= energy(s,d.deletion)+1e-5)
                    screen(b,s,d.pair,a,0,stability(s));
            }
        }
    }

    void absorb(Pool additions) {
        for (auto& a : additions) if (!a.debt) elite.push_back(std::move(a));
        if (elite.empty()) return;
        auto sort_lane = [&](double w) {
            std::stable_sort(elite.begin(),elite.end(),[&](auto& x, auto& y){
                return x.merit(w) < y.merit(w);
            });
        };
        sort_lane(.12);
        Pool keep;
        for (auto& a : elite) {
            bool distant = true;
            for (auto& q : keep) {
                int d = 0;
                for (int i = 0; i < p.n; ++i) d += q.seq[i] != a.seq[i];
                if (d < std::max(2,p.n/70)) distant = false;
            }
            if (distant || keep.size() < 3) keep.push_back(a);
            if (keep.size() == 10) break;
        }
        sort_lane(.65);
        for (auto& a : elite) {
            if (keep.size() >= 16) break;
            if (std::none_of(keep.begin(),keep.end(),[&](auto& q){ return q.seq == a.seq; }))
                keep.push_back(a);
        }
        elite.swap(keep);
    }

    // Monotone beam back to the final bounds. The last layer has no
    // surrogate cutoff. All orientations on every healthy external pair
    // get their turn, subject only to cancellation, success or deadline.
    void restitute(const State& source, const Mask& frozen) {
        if (!source.debt || done() || !restored.insert(source.seq).second) return;
        Pool front{source};
        for (int depth = 0; depth < source.debt && !front.empty() && !done(); ++depth) {
            Pool layer;
            for (auto& a : front) {
                prepare(a);
                Batch b;
                auto pt = pair_table(a.pred);
                auto c = counts(a.seq);
                for (int u = 0; u < m && !done(); ++u) {
                    auto& t = units[u];
                    if (frozen[u] || pt[t.i] != t.j || t.size < 2) continue;
                    Word old = t.read(a.seq);
                    for (int k = 0; k < t.size; ++k) {
                        Word w = t.words[k];
                        auto next = c;
                        --next[old.kind]; ++next[w.kind];
                        int d = debt(next);
                        if (d >= a.debt) continue;
                        Seq s = a.seq;
                        t.put(s,w);
                        screen(b,s,u,a,d,.8*d);
                    }
                }
                int limit = a.debt == 1 ? int(b.size()) : 24;
                Pool batch = fold_batch(b,limit,"invd_restit");
                for (auto& q : batch) if (q.debt) layer.push_back(q);
                absorb(std::move(batch));
                if (done()) return;
            }
            std::sort(layer.begin(),layer.end(),[](auto& x, auto& y){
                return x.gap+.45*x.bp+.8*x.debt < y.gap+.45*y.bp+.8*y.debt;
            });
            front.clear();
            for (auto& a : layer) {
                if (front.size() < 2 || a.pred != front[0].pred) front.push_back(a);
                if (front.size() == 3) break;
            }
        }
    }
    void walk(State anchor, int visit) {
        auto frozen = patch(anchor,visit%3); // ones designate the repair motif
        State cur = anchor, best = anchor;
        // Relax both sides of the quota interval, including AU and GU
        // shortfalls. Runs and the complement of this patch stay immutable.
        int radius = 2 + visit%4;
        for (int step = 0; step < 6 && !done(); ++step) {
            prepare(cur);
            Batch b;
            local(cur,frozen,[&](const Seq& s,int u){
                screen(b,s,u,cur,radius,stability(s)+.04*debt(counts(s)));
            },110);
            Pool next = fold_batch(b,8,"invd_walk");
            if (next.empty() || done()) break;
            auto value = [](const State& a){ return a.bp + .32*a.gap + .035*a.debt; };
            std::sort(next.begin(),next.end(),[&](auto& x,auto& y){ return value(x)<value(y); });
            if (value(next[0]) < value(best)) best = next[0];
            cur = next[0];
            if (step%3 == 2 && next.size()>1) cur = next[1];
            absorb(std::move(next));
            if (best.bp == 0) break;
        }
        if (!best.debt && cur.debt && cur.bp <= anchor.bp) best = cur;
        if (best.debt) restitute(best,frozen);
    }

    // Move a GC-rich scaffold toward feasibility while retaining alternative
    // placements of the borrowed resources at each intermediate level.
    void continuation(State a) {
        while (a.debt && !done()) {
            if (a.debt <= 5 && a.bp <= 10) {
                restitute(a,patch(a,0));
                return;
            }
            int level = a.debt-std::max(1,a.debt/4);
            prepare(a);
            Batch b;
            for (int k = 0; k < 32 && !done(); ++k) {
                Seq s = a.seq;
                if (repair(s,{},level)) screen(b,s,k,a,level);
            }
            Pool next = fold_batch(b,6,"invd_evo");
            if (next.empty()) return;
            a = *std::min_element(next.begin(),next.end(),[](auto& x,auto& y){
                return x.merit(.45) < y.merit(.45);
            });
            absorb(std::move(next));
        }
    }
    void evolve(const State& a, bool escape) {
        prepare(a);
        Batch b;
        propagate(a,b);
        Mask active(units.size(),1);
        auto propose = [&](Seq s, int u) {
            if (s == a.seq || done()) return;
            Mask keep(units.size());
            keep[u] = 1;
            if (repair(s,keep)) screen(b,s,u,a,0,stability(s));
        };
        local(a,active,propose,escape ? 200 : 110);
        for (auto& l : loops) {
            if (l.units.empty() || l.deps.empty() || done()) continue;
            int u = l.deps.front();
            if (!a.tests[owner[u]] && rng.uniform() > .05) continue;
            for (int k = 0; k < 3; ++k) {
                Seq s = a.seq;
                if (k) change(s,u,k == 1);
                set_loop(s,l,k == 2 ? .32 : 0.);
                propose(s,u);
            }
        }
        for (int k = 0; k < 24 && m && !done(); ++k) {
            int u = rng.index(m), v = rng.index(m);
            if (u == v) continue;
            Seq s = a.seq;
            Word x = units[u].read(s), y = units[v].read(s);
            if (x.kind == y.kind || !allowed(units[u],y) || !allowed(units[v],x)) continue;
            units[u].put(s,y);
            units[v].put(s,x);
            propose(s,u);
        }
        if (elite.size() > 1) for (int k = 0; k < 12; ++k) {
            int h = rng.index(nh);
            Seq s = a.seq;
            copy(s,rng.pick(elite).seq,modules[h]);
            propose(s,modules[h].front());
        }
        absorb(fold_batch(b,8,"invd_evo"));
    }
    void run(const std::vector<Seq>& seeds) {
        if (!valid || done()) return;
        auto seed = [&](Seq s) {
            if (int(s.size()) != p.n || done()) return;
            normalize(s);
            State a;
            if (!runs(s) && judge(s,"invd_evo",a)) {
                if (a.debt) continuation(a);
                else absorb({a});
            }
            State q;
            if (repair(s) && judge(s,"invd_evo",q)) absorb({q});
        };
        for (auto& s : seeds) seed(s);
        if (polish && elite.empty()) return;
        if (!polish && elite.empty() && !done()) {
            seed(opening(0));
            if (!done()) {
                Seq s = opening(1);
                complete(s,movable);
                seed(s);
            }
        }
        int stale = 0, visits = 0, empty = 0;
        for (int gen = 0; !done() && !movable.empty() && empty < 20; ++gen) {
            if (!polish && (elite.empty() || gen%32 == 31)) seed(opening(2+gen%7));
            if (elite.empty()) { ++empty; continue; }
            State a = elite.front();
            if (gen%3 == 2) a = rng.pick(elite);
            if (gen%3 == 1) a = *std::min_element(elite.begin(),elite.end(),[](auto& x,auto& y){
                return x.merit(.65) < y.merit(.65);
            });
            int before = out.evals;
            double merit = elite.front().merit(.12);
            if (gen%4 == 0) compile_domain(a);
            if (a.bp >= 1 && a.bp <= 10 && bounds.has_pair_bounds &&
                (gen == 0 || (stale >= 2 && gen%4 == 0))) walk(a,visits++);
            if (!done()) evolve(a,stale > 6);
            stale = elite.front().merit(.12) < merit-1e-6 ? 0 : stale+1;
            empty = before == out.evals ? empty+1 : 0;
        }
    }
};

// Weighted categorical Chow-Liu model. States with the same stem word
// share a category even if their loop contexts differ.
struct Tree {
    std::vector<Ids> sig;
    std::vector<Weights> marginal, local;
    Weights weight;
    Ids order, parent;
    bool fit(Search& ctx, const Pool& pool, Random& r, double beta, double temperature) {
        int n = pool.size(), hcount = ctx.nh;
        double total = 0;
        for (auto& a : pool) {
            double w = std::exp(-std::min(30.,(a.merit(beta)-pool.front().merit(beta))/temperature));
            total += w;
            weight.push_back(w);
        }
        for (auto& w : weight) w /= total;
        sig.resize(hcount);
        marginal.resize(hcount);
        local.resize(hcount);
        for (int h = 0; h < hcount; ++h) {
            std::map<Seq,int> codes;
            for (int q = 0; q < n; ++q) {
                Seq word;
                for (int u : ctx.stems[h]) {
                    auto w = ctx.units[u].read(pool[q].seq);
                    word += w.a;
                    word += w.b;
                }
                auto entry = codes.emplace(word,int(codes.size()));
                int code = entry.first->second;
                if (entry.second) marginal[h].push_back(0);
                marginal[h][code] += weight[q];
                sig[h].push_back(code);
                local[h].push_back(weight[q]*std::exp(-.35*pool[q].tests[h]));
            }
        }
        // Sparse edge priors and on-demand MI keep Prim's working storage
        // linear in module count even for large targets.
        std::map<std::pair<int,int>,double> prior;
        for (int q = 0; q < n; ++q)
            for (auto [h,k] : pool[q].contacts) prior[std::minmax(h,k)] += .08*weight[q];
        for (auto& loop : ctx.loops) {
            std::set<int> hs;
            for (int u : loop.deps) hs.insert(ctx.owner[u]);
            for (int h : hs) for (int k : hs) if (k < h) prior[{k,h}] += .012;
        }
        Weights joint(n*n);
        Ids touched;
        auto edge = [&](int h,int k) {
            touched.clear();
            for (int q = 0; q < n; ++q) {
                int key = sig[h][q]*n+sig[k][q];
                if (!joint[key]) touched.push_back(key);
                joint[key] += weight[q];
            }
            double mi = 0;
            for (int key : touched) {
                double mass = joint[key];
                mi += mass*std::log(mass/(marginal[h][key/n]*marginal[k][key%n]));
                joint[key] = 0;
            }
            double bias = (marginal[h].size()-1)*(marginal[k].size()-1)/std::max(20.,2.*n);
            auto it = prior.find(std::minmax(h,k));
            return std::max(0.,mi-.25*bias) + (it == prior.end() ? 0. : it->second);
        };
        parent.assign(hcount,-1);
        Weights best(hcount,-1);
        Mask used(hcount);
        int h = r.index(hcount);
        while (h >= 0) {
            if (ctx.done()) return false;
            order.push_back(h);
            used[h] = 1;
            int next = -1;
            for (int k = 0; k < hcount; ++k) if (!used[k]) {
                double w = edge(h,k);
                if (w > best[k]) { best[k] = w; parent[k] = h; }
                if (next < 0 || best[k] > best[next]) next = k;
            }
            h = next;
        }
        return true;
    }
    Ids sample(int anchor, const Mask& released, Random& r) const {
        Ids donors(order.size(),anchor);
        for (int h : order) if (released[h]) {
            Weights w = local[h];
            auto condition = [&](int k, double floor) {
                int required = sig[k][donors[k]];
                double boost = (1-floor)/std::max(1e-8,marginal[k][required]);
                for (int q = 0; q < int(w.size()); ++q)
                    w[q] *= floor + (sig[k][q] == required ? boost : 0.);
                // Normalize after each message to avoid overflow at junctions.
                double scale = *std::max_element(w.begin(),w.end());
                if (scale > 0) for (auto& v : w) v /= scale;
            };
            if (parent[h] >= 0) condition(parent[h],.10);
            for (int k : order) if (!released[k] && parent[k] == h) condition(k,.25);
            donors[h] = r.draw(w);
        }
        return donors;
    }
};

struct SolverE : Search {
    using Search::Search;
    Random link_rng{830177};
    std::unordered_set<Seq> link_seen;
    int spent = 0;
    Pool population;
    std::map<Seq,Pool> archive;
    State champion, lex;
    std::vector<Ids> families;
    std::vector<std::pair<int,int>> repeats;

    double distance(const State& a, const State& b) const {
        double d = 0;
        for (int u = 0; u < m; ++u)
            d += !same(units[u].read(a.seq),units[u].read(b.seq));
        for (auto& l : loops) for (int u : l.units)
            if (a.seq[units[u].i] != b.seq[units[u].i]) { d += .35; break; }
        for (int i = 0; i < p.n; ++i) if (a.seq[i] != b.seq[i]) d += .025;
        return d;
    }
    static double objective_weight(int k) {
        constexpr double weights[]{.035,.13,.35,.8};
        return weights[k%4];
    }
    void install(const State& a, bool restart = false) {
        if (champion.seq.empty() || a.merit() < champion.merit()) champion = a;
        if (lex.seq.empty() || std::tie(a.gap,a.bp) < std::tie(lex.gap,lex.bp)) lex = a;
        auto& bucket = archive[a.mask];
        bucket.push_back(a);
        std::sort(bucket.begin(),bucket.end(),[](auto& x,auto& y){ return x.merit() < y.merit(); });
        if (bucket.size() > 3) {
            Pool keep{bucket[0]};
            while (keep.size() < 3) {
                double best = -1e30;
                int next = -1;
                for (int k = 1; k < int(bucket.size()); ++k) {
                    auto& q = bucket[k];
                    double cost = q.merit()-keep[0].merit();
                    if (cost > 1.8) continue;
                    double dist = distance(q,keep[0]);
                    if (keep.size() == 2) dist = std::min(dist,distance(q,keep[1]));
                    if (dist > 0 && dist-.7*cost > best) { next = k; best = dist-.7*cost; }
                }
                if (next < 0) break;
                keep.push_back(bucket[next]);
            }
            bucket.swap(keep);
        }
        if (archive.size() > 192)
            archive.erase(std::max_element(archive.begin(),archive.end(),[](auto& x,auto& y){
                return x.second[0].merit() < y.second[0].merit();
            }));
        if (population.size() < 48) { population.push_back(a); return; }
        int nearest = 0, worst = 0;
        double best = 1e30;
        for (int k = 0; k < 14; ++k) {
            int q = rng.index(population.size());
            double d = distance(a,population[q]);
            if (d < best) { nearest = q; best = d; }
            if (population[q].merit() > population[worst].merit()) worst = q;
        }
        double w = objective_weight(nearest);
        double diff = a.merit(w)-population[nearest].merit(w);
        if (restart && a.merit() < champion.merit()+12) population[worst] = a;
        else if (diff < 0 || (diff == 0 && rng.uniform() < .58)) population[nearest] = a;
    }
    const State& parent() {
        if (rng.uniform() < .19) return rng.index(2) ? champion : lex;
        if (rng.uniform() < .35) {
            double w = objective_weight(rng.index(4));
            auto* best = &rng.pick(population);
            for (int k = 1; k < 4; ++k) {
                auto& q = rng.pick(population);
                if (q.merit(w) < best->merit(w)) best = &q;
            }
            return *best;
        }
        Ids choices, cases(nh);
        for (int k = 0; k < 28; ++k) choices.push_back(rng.index(population.size()));
        std::iota(cases.begin(),cases.end(),0);
        std::shuffle(cases.begin(),cases.end(),rng.gen);
        for (int k = 0; k < std::min(nh,9) && choices.size()>1; ++k) {
            int h = cases[k];
            double best = 1e30;
            for (int q : choices) best = std::min(best,population[q].tests[h]);
            choices.erase(std::remove_if(choices.begin(),choices.end(),[&](int q){
                return population[q].tests[h] > best+1e-8;
            }),choices.end());
        }
        return population[rng.pick(choices)];
    }
    void hierarchy() {
        std::map<Seq,Ids> shapes;
        for (int h = 0; h < nh; ++h) {
            families.push_back({h});
            if (stems[h].empty()) continue;
            auto& t = units[stems[h][0]];
            Ids sub;
            for (int k = h; k < nh && units[stems[k][0]].i < t.j; ++k) sub.push_back(k);
            if (sub.size() > 1) families.push_back(std::move(sub));
            Seq shape = p.states[0].target.substr(t.i,t.j-t.i+1);
            auto& other = shapes[shape];
            if (!other.empty()) repeats.emplace_back(other.front(),h);
            other.push_back(h);
        }
        for (auto& l : loops) if (l.deps.size() > 1) {
            Ids group;
            for (int u : l.deps) group.push_back(owner[u]);
            families.push_back(std::move(group));
        }
    }

    // Optimize the loop word in the actual closing-pair context. Include
    // inherited words and all lock-compatible short mismatch combinations.
    void tune(Seq& s, const Loop& l, const Pool& pool) {
        Ids free;
        for (int u : l.units) if (units[u].size > 1) free.push_back(u);
        if (free.empty()) return;
        Seq best = s;
        double low = energy(s,target);
        auto test = [&] {
            double e = energy(s,target);
            if (e < low-1e-6) { low = e; best = s; }
        };
        int n = std::min(10,int(pool.size()));
        for (int k = 0; k < n; ++k) {
            copy(s,rng.pick(pool).seq,free);
            test();
        }
        s = best;
        if (free.size() <= 2) {
            for (int code = 0; code < (1 << (2*free.size())); ++code) {
                int v = code;
                for (int u : free) {
                    units[u].put(s,units[u].words[v%4]);
                    v /= 4;
                }
                test();
            }
            s = best;
        } else set_loop(s,l,rng.uniform() < .65 ? 0. : .35);
    }

    // A separate random stream, seen set and read-only backbone population.
    void linkage() {
        if (nh < 2 || population.size() < 8 || spent >= 512 || done()) return;
        std::swap(rng,link_rng);
        std::swap(seen,link_seen);
        progress("inve_tree");
        Pool pool = population;
        pool.push_back(champion);
        pool.push_back(lex);
        for (auto& kv : archive) pool.insert(pool.end(),kv.second.begin(),kv.second.end());
        double beta = std::array<double,3>{.045,.13,.30}[rng.index(3)];
        std::sort(pool.begin(),pool.end(),[&](auto& x,auto& y) {
            if (x.merit(beta) != y.merit(beta)) return x.merit(beta) < y.merit(beta);
            return x.seq < y.seq;
        });
        pool.erase(std::unique(pool.begin(),pool.end(),[](auto& a,auto& b){
            return a.seq == b.seq;
        }),pool.end());
        if (pool.size() > 128) pool.resize(128);
        Tree tree;
        double temp = std::array<double,3>{.55,1.1,1.8}[rng.index(3)];
        if (tree.fit(*this,pool,rng,beta,temp)) {
            prepare(pool.front());
            Batch proposals;
            for (int attempt = 0; attempt < 96 && proposals.size() < 32 && !done(); ++attempt) {
                int anchor = rng.draw(tree.weight);
                Mask released(nh,attempt%3 == 0);
                if (attempt%3) {
                    released[rng.index(nh)] = 1;
                    int want = 2+rng.index(nh/2);
                    for (int q = 1; q < want; ++q) {
                        Ids edges;
                        for (int k : tree.order) {
                            int h = tree.parent[k];
                            if (h >= 0 && released[h] != released[k]) edges.push_back(released[h] ? k : h);
                        }
                        if (edges.empty()) break;
                        released[rng.pick(edges)] = 1;
                    }
                }
                auto donors = tree.sample(anchor,released,rng);
                Seq s = pool[anchor].seq;
                Mask keep(units.size());
                for (int h : tree.order) {
                    copy(s,pool[donors[h]].seq,modules[h]);
                    for (int u : stems[h]) keep[u] = !same(units[u].read(s),units[u].read(pool[anchor].seq));
                }
                if (s == pool[anchor].seq) continue;
                progress("inve_reconcile");
                // Prefer untouched donor pairs. On a whole-design draw
                // release non-interface pairs if the outside supply runs out.
                Seq raw = s;
                if (!repair(s,keep)) {
                    s = raw;
                    Mask boundary(units.size());
                    for (auto& l : loops) for (int u : l.deps) boundary[u] = 1;
                    if (!repair(s,boundary)) continue;
                }
                for (auto& l : loops) {
                    if (done()) break;
                    const Seq& old = pool[donors[l.owner]].seq;
                    bool broken = false;
                    for (int u : l.deps) if (!same(units[u].read(s),units[u].read(old))) broken = true;
                    if (broken) tune(s,l,pool);
                }
                if (repair(s,keep) && !link_seen.count(s)) screen(proposals,s,anchor,pool[anchor]);
            }
            int before = out.evals;
            fold_batch(proposals,std::min(16,512-spent),"inve_reconcile",true);
            spent += out.evals-before;
        }
        std::swap(seen,link_seen);
        std::swap(rng,link_rng);
    }

    Seq offspring(const State& a, const State& donor, bool immigrant) {
        Seq s = a.seq;
        if (rng.uniform() < .47) {
            Ids hs;
            if (!a.contacts.empty() && rng.uniform() < .2) {
                auto [h,k] = rng.pick(a.contacts);
                hs = {h,k};
            } else if (rng.index(2)) hs = rng.pick(families);
            else for (int h = 0; h < nh; ++h)
                if (donor.tests[h] <= a.tests[h] && rng.uniform() < .55) hs.push_back(h);
            for (int h : hs) copy(s,donor.seq,modules[h]);
        }
        // Transplant only structurally matched subtrees. Normalize after
        // translation because the destination can carry different locks.
        if (!repeats.empty() && rng.uniform() < .1) {
            auto [h,k] = rng.pick(repeats);
            if (rng.index(2)) std::swap(h,k);
            auto& t = units[stems[h].front()];
            s.replace(t.i,t.j-t.i+1,donor.seq,units[stems[k].front()].i,t.j-t.i+1);
            normalize(s);
        }
        Weights w = a.tests;
        for (auto& v : w) v += .18;
        int edits = immigrant ? 3+rng.index(4) : rng.uniform() < .73 ? 1 : 2;
        while (edits-- && !done()) {
            int h = rng.draw(w);
            if (!a.defects.empty() && rng.uniform() < .26) {
                change(s,at[rng.pick(a.defects)]);
            } else if (!stems[h].empty() && rng.uniform() < .48) {
                bool flip = rng.uniform() < .55;
                if (immigrant || rng.uniform() < .62)
                    for (int u : stems[h]) change(s,u,flip);
                else change(s,rng.pick(stems[h]),flip);
                if (rng.uniform() < .5) for (auto& l : loops) {
                    if (std::any_of(l.deps.begin(),l.deps.end(),[&](int u){ return owner[u] == h; }))
                        set_loop(s,l,rng.uniform() < .64 ? 0. : .32);
                }
            } else change(s,rng.pick(modules[h]));
        }
        return s;
    }
    void backbone(int step, int stall) {
        State a = step%3 == 0 ? lex : step%3 == 1 ? champion : parent();
        prepare(a);
        Batch b;
        if (step%3 == 0 || step%12 == 11) {
            auto active = patch(a,step%2);
            local(a,active,[&](Seq s,int u){
                if (s == a.seq) return;
                Mask keep(units.size());
                keep[u] = 1;
                if (repair(s,keep)) screen(b,s,u,a);
            },48);
            // Conditional resynthesis with one forced allele, then
            // release the other bases incident on its energy factors.
            for (int k = 0; k < 12 && !a.defects.empty() && !done(); ++k) {
                int pivot = at[rng.pick(a.defects)];
                Seq s = a.seq;
                change(s,pivot);
                Ids free;
                for (int u : neighbors[pivot]) if (active[u]) free.push_back(u);
                complete(s,free);
                if (repair(s,active)) screen(b,s,pivot,a);
            }
        }
        for (int k = 0; k < 64 && !done(); ++k) {
            bool immigrant = rng.uniform() < (stall > 12 ? .17 : .055);
            const State& mother = k%3 ? parent() : a;
            const State& father = parent();
            Seq s = offspring(mother,father,immigrant);
            if (repair(s)) screen(b,s,-1-k,a);
        }
        for (auto& q : fold_batch(b,16,"inve_back")) install(q,stall > 12);
    }
    void run(const std::vector<Seq>& seeds) {
        if (!valid || done()) return;
        hierarchy();
        auto seed = [&](Seq s, bool restart) {
            if (int(s.size()) != p.n || done()) return;
            normalize(s);
            State a;
            if (repair(s) && judge(s,"inve_back",a)) install(a,restart);
        };
        for (auto& s : seeds) seed(s,false);
        if (polish && population.empty()) return;
        if (!polish && population.empty()) {
            for (int i = 0; i < 12 && !done(); ++i) {
                Seq s = opening(i);
                if (i%3 == 1) complete(s,movable,1);
                seed(s,false);
            }
        }
        int empty = 0, stall = 0, next = 8;
        for (int step = 0; !done() && !movable.empty() && !population.empty() && empty < 24; ++step) {
            int before = out.evals;
            double best = champion.merit();
            if (out.evals >= next && spent < 512) {
                linkage();
                next = out.evals + std::min(512,16+step*3);
            }
            if (!done()) backbone(step,stall);
            if (!polish && step%16 == 15)
                for (int k = 0; k < 4 && !done(); ++k) seed(opening(rng.index(10)),true);
            empty = before == out.evals ? empty+1 : 0;
            stall = best > champion.merit()+1e-6 ? 0 : stall+1;
        }
    }
};

template<class Solver>
inline void solve(const Puzzle& p, const TargetGraph& g, EngineHub& hub, double deadline,
                  std::atomic<bool>& flag, int worker, int seed, SolveOutcome& out,
                  const std::vector<Seq>& init, bool polish) {
    if (flag.load() || out.solved || now_sec() >= deadline || !p.valid || p.n < 1 ||
        p.states.size() != 1 || p.states[0].has_pk || !p.is_state_required(0) ||
        (p.states[0].type != "single" && p.states[0].type != "aptamer") ||
        (p.folder != "Vienna" && p.folder != "Vienna2" &&
         p.folder != "EternaFold" && p.folder != "LinearFoldE") || !hub.supports(p)) return;
    Solver solver(p,g,hub,deadline,flag,out,uint64_t(uint32_t(seed))+(uint64_t(uint32_t(worker))<<32),polish);
    solver.run(init);
}
} // namespace detail

inline void solve_solver_d_full(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                double deadline, std::atomic<bool>& stop_flag,
                                int worker_id, int seed, SolveOutcome& out,
                                const std::vector<std::string>& init_seqs = {},
                                bool polish_only = false) {
    detail::solve<detail::SolverD>(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only);
}

inline void solve_solver_e_linkage(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                                   double deadline, std::atomic<bool>& stop_flag,
                                   int worker_id, int seed, SolveOutcome& out,
                                   const std::vector<std::string>& init_seqs = {},
                                   bool polish_only = false) {
    detail::solve<detail::SolverE>(pz,g,hub,deadline,stop_flag,worker_id,seed,out,init_seqs,polish_only);
}
} // namespace rnanvil::inv_de
