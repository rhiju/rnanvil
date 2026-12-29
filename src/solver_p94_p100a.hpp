#pragma once
#include "solver_p97.hpp"

namespace rnanvil::p94_100a {
inline bool lowgc_eligible(const Puzzle& pz) {
    return pz.con.max_gc >= 0 && pz.con.max_gc <= 40 && pz.con.max_gc < pz.n/6;
}

namespace detail {
using namespace vquota;
using Ids = vector<int>;
using Cuts = vector<Structure*>;

struct Common : Context {
    using Context::Context;

    bool closing(int i) const {
        const auto& stem = g.stems[g.pair_to_stem[i]].pairs;
        return stem.front().first == i || stem.back().first == i;
    }

    bool feasible() const {
        if (p.con.min_pairs > qb.n_pairs) return false;
        for (int k = 0; k < 3; ++k) if (qb.lo[k] > qb.hi[k]) return false;
        for (auto [i,j] : g.pairs_0) if (domain[i].empty()) return false;
        return true;
    }

    bool exchange(string& s, int i, int k) const {
        int a = code(s,i), b = code(s,k);
        return put(s,i,b) && put(s,k,a);
    }
};

struct LowGC : Common {
    using Common::Common;
    Point best;
    const bool broad = p.con.max_gc >= 2 && p.con.max_gc <= 40;
    std::map<string,string> caps;

    bool test(const string& s, const char* stage = "aulow_repair") {
        Point x = fold(s,stage);
        if (x.s.empty() || std::tie(x.bp,x.gap) >= std::tie(best.bp,best.gap)) return false;
        best = std::move(x);
        return true;
    }

    // Enumerate in ACU lexical order, including the closing pair and any
    // locked loop letters in the cache key. EF uses its own scoring model.
    void tetraloop(string& s, int i) {
        string key = s.substr(i,6);
        for (int k = 1; k <= 4; ++k) if (!p.locked[i+k]) key[k] = '?';
        auto& cap = caps[key];
        if (cap.empty()) {
            double low = 1e30;
            for (int z = 0; z < 81 && !done(); ++z) {
                string probe = key;
                int q = z;
                for (int k = 4; k >= 1; --k) {
                    if (probe[k] == '?') probe[k] = "ACU"[q%3];
                    q /= 3;
                }
                double e = p.folder == "Vienna" ? hub.v1.energy(probe,"(....)") :
                           p.folder == "Vienna2" ? hub.v2.energy(probe,"(....)") :
                           hub.state_energy(p,probe,0,"(....)");
                if (e < low) { low = e; cap = probe; }
            }
        }
        if (!cap.empty()) s.replace(i,6,cap);
    }

    // Break forbidden runs without introducing G into spacers or changing
    // the pair histogram. A failed opening can be retried in a new orientation.
    bool runs(string& s) {
        if (!qb.has_consec) return true;
        for (int k = 0; k < p.n && !done(); ++k) {
            int n;
            if (check_consec_ok(s,p.con.max_consec,&n)) return true;
            bool fixed = false;
            for (int a = 0, b; a < p.n && !fixed; a = b) {
                b = a+1;
                while (b < p.n && s[b] == s[a]) ++b;
                int lim = p.con.max_consec[base_code(s[a])];
                if (!lim || b-a < lim) continue;
                for (int pos = a; pos < b && !fixed; ++pos) {
                    int i = left(pos);
                    for (int c : domain[i]) {
                        if (g.pt0[i] < 0 ? c == 2 : c != (code(s,i)^1)) continue;
                        string y = s;
                        put(y,i,c);
                        int v;
                        check_consec_ok(y,p.con.max_consec,&v);
                        if (v < n) { s.swap(y); fixed = true; break; }
                    }
                }
            }
            if (!fixed) return false;
        }
        return quota.consec_ok(p,s);
    }

    void open(int attempt) {
        static constexpr double flip[] = {.70,.70,.75,.80,.65,.85,.72,.78,.68,.82};
        string s(g.au_base.begin(),g.au_base.end());
        for (int i = 0; i < p.n; ++i) if (p.locked[i]) s[i] = p.begin_seq[i];
        for (const auto& h : g.stems) {
            int side = rng()%2;
            for (auto [i,j] : h.pairs) {
                if (rand01() < flip[attempt]) side ^= 1;
                if (!put(s,i,2+side) && !put(s,i,3-side)) {
                    // A lock forces a non-AU pair.
                    if (!put(s,i,4+side) && !put(s,i,5-side)) put(s,i,domain[i].front());
                }
            }
        }
        Counts c = counts(s);
        vector<std::pair<double,int>> interior, clamps;
        for (int i : pairs) {
            if (!closing(i)) interior.emplace_back(-donor[i]+rand01(),i);
            else clamps.emplace_back(-need[i] - 3*(g.pt0[i]-i == 4) + .4*rand01(),i);
        }
        if (broad) {
            Mask junction(p.n);
            for (auto [i,j] : g.pairs_0) if (g.children[i+1].size() > 1) {
                junction[i] = 1;
                for (int child : g.children[i+1]) junction[child] = 1;
            }
            for (auto& [risk,i] : clamps)
                risk -= 6*junction[i] + 8.0/g.stems[g.pair_to_stem[i]].pairs.size();
        }
        std::sort(interior.begin(),interior.end());
        std::sort(clamps.begin(),clamps.end());
        auto place = [&](int i, int kind) {
            int a = code(s,i), old = a/2;
            if (old == kind || c[old] <= qb.lo[old] || c[kind] >= qb.hi[kind]) return;
            if (put(s,i,2*kind+(a&1)) || put(s,i,2*kind+1-(a&1))) {
                --c[old]; ++c[kind];
            }
        };
        for (auto [w,i] : interior) if (c[2] < qb.lo[2]) place(i,2);
        if (broad) for (auto it=clamps.rbegin(); it!=clamps.rend() && c[2]<qb.lo[2]; ++it)
            place(it->second,2);
        // Preserve the pure AU attempts before trying scarce end clamps.
        int want = qb.lo[0];
        if (broad && attempt!=1)
            want = std::max(want,qb.hi[0]*(4-attempt%3)/4);
        else if (attempt >= 6 && p.con.max_gc >= 0)
            want = std::max(want,(attempt-5)*std::max(1,qb.hi[0]-2)/4);
        for (auto [w,i] : clamps) if (c[0] < want) place(i,0);
        if (broad) for (auto [w,i] : interior) if (c[0] < want) place(i,0);
        if (qb.pair_viol(c.data())) return;
        for (const auto& h : g.stems) {
            auto [i,j] = h.pairs.back();
            if (h.is_leaf && j-i == 5) tetraloop(s,i);
        }
        if (runs(s)) test(s,"aulow_open");
    }

    bool repair(const Point& x) {
        auto m = neighborhood(x,4);
        Ids hot, loop, stems, clamps;
        Mask used(g.stems.size());
        for (int i : pairs) if (m[i]) {
            hot.push_back(i);
            int h = g.pair_to_stem[i];
            if (!used[h]) { used[h] = 1; stems.push_back(h); }
            if (closing(i) || x.pt[i] != g.pt0[i]) clamps.push_back(i);
        }
        for (int i : singles) if (m[i]) loop.push_back(i);
        std::shuffle(hot.begin(),hot.end(),rng);
        std::shuffle(loop.begin(),loop.end(),rng);

        // For a missing stem end, rank both orientations against the actual
        // fold. If GC is exhausted, try moving an existing clamp instead.
        if (qb.hi[0]) {
            Structure rival(p,g,x.pred,false);
            vector<std::pair<double,string>> ranked;
            int gc = counts(x.s)[0];
            for (int i : clamps) {
                if (done()) return false;
                if (x.pt[i] == g.pt0[i] || code(x.s,i)/2 == 0) continue;
                auto rank = [&](string y) {
                    if (!legal(y)) return;
                    double d = diff(y,energy(y,target),rival);
                    if (d <= x.gap+.005) ranked.emplace_back(d,std::move(y));
                };
                for (int c : {0,1}) {
                    string y = x.s;
                    if (!put(y,i,c)) continue;
                    if (gc < qb.hi[0]) rank(y);
                    else for (int j : pairs) if (!done() && code(x.s,j)/2 == 0) {
                        string z = y;
                        if (put(z,j,code(x.s,i))) rank(z);
                    }
                }
            }
            std::sort(ranked.begin(),ranked.end());
            for (size_t k = 0; k < ranked.size() && k < 16; ++k)
                if (test(ranked[k].second)) return true;
        }

        // Break actual extra arcs before working outward from the defect.
        for (int a = 0; a < p.n && !done(); ++a) {
            int b = x.pt[a];
            if (b <= a || b == g.pt0[a]) continue;
            for (int i : {left(a),left(b)}) for (int c : domain[i]) {
                if (g.pt0[i] < 0 ? c == 2 : c != (code(x.s,i)^1)) continue;
                string y = x.s;
                put(y,i,c);
                if (!is_canonical(y[a],y[b]) && test(y)) return true;
            }
        }
        for (int i : hot) {
            if (done()) return false;
            string y = x.s;
            int a = code(y,i);
            if (broad) {
                for (int c : domain[i]) {
                    y = x.s;
                    if (c != a && put(y,i,c) && test(y)) return true;
                }
                continue;
            }
            if (a/2 == 1 && put(y,i,a^1) && test(y)) return true;
        }
        for (int i : loop) {
            if (done()) return false;
            Ids choices{0,1,3};
            std::shuffle(choices.begin(),choices.end(),rng);
            for (int c : choices) {
                string y = x.s;
                if (put(y,i,c) && test(y)) return true;
            }
        }
        for (int h : stems) {
            string y = x.s;
            for (auto [i,j] : g.stems[h].pairs)
                if (code(y,i)/2 == 1) put(y,i,code(y,i)^1);
            if (test(y)) return true;
        }
        std::stable_sort(clamps.begin(),clamps.end(),[&](int i,int j) {
            auto rank = [&](int k) { return 2*closing(k) + (x.pt[k] != g.pt0[k]); };
            return rank(i) > rank(j);
        });
        if (counts(x.s)[0] < qb.hi[0]) {
            if (clamps.size() > 16) clamps.resize(16);
            for (int i : clamps) for (int c : {0,1}) {
                string y = x.s;
                if (put(y,i,c) && test(y)) return true;
            }
        }
        for (size_t a = 0; a < hot.size() && !done(); ++a)
            for (size_t b = 0; b < a && !done(); ++b) {
                int i = hot[a], j = hot[b];
                string y = x.s;
                if (exchange(y,i,j) && test(y)) return true;
                y = x.s;
                if (put(y,i,code(y,i)^1) && put(y,j,code(y,j)^1) && test(y)) return true;
            }
        return false;
    }

    void run(const vector<string>& init, bool polish) {
        if (!feasible()) return;
        auto seed = [&](string s) { if (!done() && prepare(s)) test(s); };
        if (!out.seq.empty()) seed(out.seq);
        for (const auto& s : init) seed(s);
        if (!polish) {
            auto saved = rng;
            rng.seed(0);
            for (int t = 0; t < 10 && !done(); ++t) {
                if (t == 1) rng = saved;
                open(t);
            }
        }
        for (int r = 0; r < 12 && !done() && !best.s.empty() && (broad || best.bp <= 30); ++r)
            if (!repair(best)) break;
    }
};

// Order by a guaranteed lower bound, then use the target energy (P100a)
// or edit count (P94) to break ties between complete assignments.
struct Trial {
    double rank, tie;
    string s;
    bool operator<(const Trial& b) const {
        return std::tie(rank,tie) < std::tie(b.rank,b.tie);
    }
};
using Batch = vector<Trial>;

struct Block {
    Common& x;
    const Point& parent;
    bool a100;
    string s, partial;
    Ids vars;
    Counts count;
    vector<Counts> must, can;
    vector<Cuts> ready;
    Batch best;
    int nodes = 0;

    Block(Common& ctx, const Point& base, bool a, const Ids& order, const Cuts& cuts)
        : x(ctx), parent(base), a100(a), s(base.s), partial(s), vars(order),
          count(x.counts(s)), must(vars.size()+1), can(vars.size()+1), ready(vars.size()+1) {
        // Counts outside the block are fixed. Suffix bounds account for
        // partially locked pairs whose orientations share the same kind.
        Ids depth(x.p.n);
        for (int t = int(vars.size())-1; t >= 0; --t) {
            int i = vars[t], j = x.g.pt0[i];
            depth[i] = t+1;
            must[t] = must[t+1];
            can[t] = can[t+1];
            partial[i] = '?';
            if (j < 0) continue;
            partial[j] = '?';
            --count[x.code(s,i)/2];
            int kinds = 0;
            for (int c : x.domain[i]) if (x.qb.hi[c/2]) kinds |= 1 << (c/2);
            for (int k = 0; k < 3; ++k) {
                must[t][k] += kinds == (1<<k);
                can[t][k] += (kinds>>k)&1;
            }
        }
        // Once every changed loop of a rival is assigned, untouched
        // terms cancel exactly. Unassigned bases still hold parent values.
        for (auto r : cuts) {
            int last = r->deps.empty() ? int(vars.size()) : 0;
            for (int i : r->deps) last = std::max(last,depth[x.left(i)]);
            ready[last].push_back(r);
        }
    }

    bool feasible(int t) const {
        for (int k = 0; k < 3; ++k)
            if (count[k]+must[t][k] > x.qb.hi[k] || count[k]+can[t][k] < x.qb.lo[k])
                return false;
        return true;
    }

    void visit(int t, int changes, double bound) {
        if (++nodes > 12000 || x.done() || !feasible(t)) return;
        // A compatible rival below the target violates a P100a cut.
        // Unsatisfied margin rewards are nonnegative, so the partial sum
        // bounds every extension. P94 minimizes the worst signed gap.
        if (!ready[t].empty()) {
            double et = x.energy(s,x.target);
            for (auto r : ready[t]) {
                double d = x.diff(s,et,*r);
                if (a100) {
                    if (d > .005) return;
                    bound += (r->fixed ? 3 : 10)*std::max(0.,d+.25);
                } else bound = std::max(bound,d);
            }
        }
        if (best.size() == 8 && bound > best.back().rank) return;
        if (t == int(vars.size())) {
            if (!changes || x.seen.count(s)) return;
            Trial y{bound,(a100 ? x.energy(s,x.target) : double(changes)) + .001*x.rand01(),s};
            best.insert(std::upper_bound(best.begin(),best.end(),y),std::move(y));
            if (best.size() > 8) best.pop_back();
            return;
        }
        int i = vars[t], j = x.g.pt0[i], old = x.code(parent.s,i);
        Ids options = x.domain[i];
        std::shuffle(options.begin(),options.end(),x.rng);
        std::iter_swap(options.begin(),std::find(options.begin(),options.end(),old));
        for (int c : options) {
            if (nodes >= 12000 || x.done()) break;
            if (j >= 0) ++count[c/2];
            x.put(s,i,c);
            partial[i] = s[i];
            if (j >= 0) partial[j] = s[j];
            if (!x.qb.has_consec || (consec_ok_at(partial,i,x.p.con.max_consec) &&
                                      consec_ok_at(partial,j,x.p.con.max_consec)))
                visit(t+1,changes+(c!=old),bound);
            if (j >= 0) --count[c/2];
        }
        x.put(s,i,old);
        partial[i] = '?';
        if (j >= 0) partial[j] = '?';
    }
};

struct Search : Common {
    using Common::Common;
    bool a100 = false;
    vector<Point> elite;
    vector<Ids> groups, touching;
    vector<std::pair<int,string>> macros;
    std::map<int,int> visits;
    bool regional = false;
    Ids nearest, active_loop;
    int stale = 0;
    double low = 1e30;

    double metric(const Point& x) const { return x.cost(a100 ? .065 : .035); }
    const char* adv() const { return a100 ? "p100a_adv" : "p94_adv"; }
    const char* polish() const { return a100 ? "p100a_polish" : "p94_polish"; }

    Point evaluate(const string& s, const char* stage) {
        Point x;
        if (regional) {
            // Local folds guide splices only. Never publish a fragment as
            // a full solve, emit progress for it, or stop the parent worker.
            if (done() || !legal(s) || !seen.insert(s).second) return {};
            auto ev = hub.evaluate(p,s,true);
            ++out.evals;
            if (ev.preds.empty() || ev.preds[0].size() != s.size()) return {};
            remember(ev.preds[0]);
            x = {s,ev.preds[0],pair_table(ev.preds[0]),ev.bp,ev.gap};
        } else x = fold(s,stage);
        if (x.s.empty()) return x;
        if (metric(x) < low-1e-7) { low = metric(x); stale = 0; }
        auto better = [&](const Point& a,const Point& b) { return metric(a) < metric(b); };
        if (!a100 && elite.size() >= 3) {
            for (auto it = elite.begin(); it != elite.end(); ++it)
                if (distance(it->s,x.s) < 2) {
                    if (!better(x,*it)) return x;
                    elite.erase(it);
                    break;
                }
        }
        elite.insert(std::upper_bound(elite.begin(),elite.end(),x,better),x);
        if (elite.size() > (a100 ? 44u : 11u)) elite.pop_back();
        return x;
    }

    void layout() {
        cacheMargins = true;
        capacity = (a100 ? 500 : 115) + g.stems.size();
        touching.resize(p.n);
        Mask active(p.n);
        // Stack endpoints, mismatches, tetraloops and competing dangles.
        // A long unpaired spacer contributes only at its exposed ends.
        for (const auto& [i,scope] : factors) {
            Ids group;
            for (int pos : scope) {
                int k = left(pos);
                if (domain[k].size() < 2) continue;
                if (g.pt0[k] < 0) {
                    bool tetra = i >= 0 && g.pt0[i]-i == 5 && g.children[i+1].empty();
                    if (!tetra && !(k && g.pt0[k-1] >= 0) &&
                        !(k+1 < p.n && g.pt0[k+1] >= 0)) continue;
                    active[k] = 1;
                }
                if (k == pos) group.push_back(k);
            }
            if (group.size() < 2) continue;
            for (int k : group) touching[k].push_back(groups.size());
            groups.push_back(std::move(group));
        }
        for (int i : singles) if (active[i]) active_loop.push_back(i);
        nearest = g.pair_to_stem;
        int before = -1, after = p.n;
        Ids prev(p.n);
        for (int i = 0; i < p.n; ++i) {
            if (g.pt0[i] >= 0) before = i;
            prev[i] = before;
        }
        for (int i = p.n-1; i >= 0; --i) {
            if (g.pt0[i] >= 0) after = i;
            int k = after == p.n || (prev[i] >= 0 && i-prev[i] <= after-i) ? prev[i] : after;
            if (k >= 0) nearest[i] = g.pair_to_stem[k];
        }
    }

    void deletions() {
        if (a100) remember(string(p.n,'.'),true);
        int n = 0;
        for (const auto& h : g.stems) {
            if (done() || (!a100 && n >= 70)) return;
            if (h.pairs.size() > (a100 ? 5u : 3u)) continue;
            string st = target.st;
            for (auto [i,j] : h.pairs) {
                st[i] = st[j] = '.';
                if (!a100 && h.pairs.size() == 2) {
                    string single = target.st;
                    single[i] = single[j] = '.';
                    remember(single,true);
                    ++n;
                }
            }
            remember(st,true);
            ++n;
            if (a100) continue;
            int inner = h.pairs.back().first;
            for (int k = 1; k < 20 && n < 70 && g.children[inner+1].size() == 1; ++k) {
                int next = g.children[inner+1][0];
                const auto& child = g.stems[g.pair_to_stem[next]].pairs;
                if (child.size() > 3) break;
                for (auto [i,j] : child) st[i] = st[j] = '.';
                inner = child.back().first;
                if (k <= 6 || g.children[inner+1].size() != 1) { remember(st,true); ++n; }
            }
        }
    }

    // Cut pointers are local to a generation. Folding can evict old rivals,
    // so finish ranking the entire batch before evaluating any sequence.
    Cuts select(const Point& x) {
        Cuts cuts;
        if (a100) {
            int recent = 0;
            for (auto it = bank.rbegin(); it != bank.rend(); ++it)
                if (it->fixed || recent++ < 24 || it->st == x.pred) cuts.push_back(&*it);
        } else {
            cuts = active(x,11,11);
            if (cuts.size() > 11) cuts.resize(11);
            for (auto it = bank.rbegin(); it != bank.rend() && cuts.size() < 14; ++it)
                if (std::find(cuts.begin(),cuts.end(),&*it) == cuts.end()) cuts.push_back(&*it);
        }
        return cuts;
    }

    double prediction(const string& s, const Cuts& cuts, double bias, bool local = false,
                      double cutoff = 1e30) {
        double et = energy(s,target);
        double worst = a100 ? et : 0, soft = a100 ? std::pow(std::max(0.,et),2) : 0;
        for (auto r : cuts) {
            double d = diff(s,et,*r);
            if (a100) {
                worst = std::max(worst,d);
                if (d > -.15) soft += (d+.15)*(d+.15);
            } else {
                worst = std::max(worst,d+(local ? 0 : .06));
                if (worst > cutoff) return 1e30;
                soft += std::max(0.,d+(local ? .08 : .06));
            }
        }
        if (a100) return worst + .012*std::sqrt(soft) + .001*et;
        return worst + (local ? .025 : .08)*soft + bias*et;
    }

    bool balance_move(const string& base, string& s) {
        if (s == base) return false;
        if (legal(s)) return true;
        Mask protect(p.n);
        protect_edits(protect,base,s);
        return project(s,protect);
    }

    template<class Offer>
    void swaps(const Point& x, Offer offer) {
        if (!qb.has_pair_bounds || pairs.empty()) return;
        Ids hot, donors = pairs;
        vector<double> weight(p.n);
        for (int i : pairs) {
            int bad = x.pt[i] != g.pt0[i];
            if (bad) hot.push_back(i);
            weight[i] = donor[i] - 10*bad - 3*closing(i) + rand01();
        }
        if (hot.empty()) hot = pairs;
        std::shuffle(hot.begin(),hot.end(),rng);
        std::sort(donors.begin(),donors.end(),[&](int i,int j) { return weight[i] > weight[j]; });
        for (int t = 0; t < 36 && !done(); ++t) {
            int i = hot[t%hot.size()], j = donors[(t/2)%donors.size()];
            int k = pick(pairs);
            string y = x.s;
            if (t < 10 && t < int(hot.size())) {
                if (put(y,i,code(y,i)^1)) offer(y);
            } else if (i != j && exchange(y,i,j)) {
                if (t%3 == 2 && k != i && k != j && !exchange(y,j,k)) continue;
                offer(y);
            }
        }
    }

    // Draw exposed unpaired bases conditional on the changed stems,
    // using the engine's full target energy for coupled loop terms.
    void tune(string& s, const Ids& changed, double temp) {
        Mask included(p.n);
        Ids positions;
        for (int i : changed) for (int id : touching[i]) for (int j : groups[id])
            if (g.pt0[j] < 0 && !included[j]) { included[j] = 1; positions.push_back(j); }
        std::shuffle(positions.begin(),positions.end(),rng);
        if (positions.size() > 12) positions.resize(12);
        for (int i : positions) {
            if (done()) break;
            double e[4];
            for (int c = 0; c < 4; ++c) {
                put(s,i,c);
                e[c] = energy(s,target);
            }
            int m = std::min_element(e,e+4)-e;
            if (temp > .001) {
                double w[4];
                for (int c = 0; c < 4; ++c)
                    w[c] = std::exp((e[m]-e[c])/temp)*(c == 0 ? 1.08 : 1.);
                m = std::discrete_distribution<int>(w,w+4)(rng);
            }
            put(s,i,m);
        }
    }

    // Coordinate descent supplies low-energy starts without a native
    // inverse-fold process. Freeze a fraction of each long helix, as in
    // the Python fixed-mask starts, and optimize exposed loop positions.
    void minimize(string& s, double frozen) {
        Ids order = units;
        std::shuffle(order.begin(),order.end(),rng);
        for (int i : order) {
            if (done()) break;
            int h = g.pair_to_stem[i];
            if (h < 0 && touching[i].empty()) continue;
            if (h >= 0 && g.stems[h].pairs.size() >= 3 && rand01() < frozen) continue;
            double best = energy(s,target);
            string next = s;
            for (int c : domain[i]) {
                if (c == code(s,i) || (h >= 0 && !qb.hi[c/2])) continue;
                string y = s;
                put(y,i,c);
                if (!balance_move(s,y)) continue;
                double e = energy(y,target);
                if (e < best) { best = e; next.swap(y); }
            }
            s.swap(next);
        }
    }

    void change(string& s, int i, bool flip, double prefer_gc) {
        int old = code(s,i);
        if (domain[i].size() < 2) return;
        if (g.pt0[i] >= 0) {
            if (flip && put(s,i,old^1)) return;
            if (qb.hi[0] && rand01() < prefer_gc) {
                int c = old < 2 ? old^1 : rng()%2;
                if (put(s,i,c)) return;
            }
        }
        Ids choices;
        for (int c : domain[i])
            if (c != old && (g.pt0[i] < 0 || qb.hi[c/2])) choices.push_back(c);
        if (!choices.empty()) put(s,i,pick(choices));
    }

    string stem_move(const Point& x, bool heavy) {
        string s = x.s;
        Ids wrong, extras, unpaired;
        for (int i = 0; i < p.n; ++i) if (x.pt[i] != g.pt0[i]) {
            wrong.push_back(i);
            if (x.pt[i] > i) extras.push_back(i);
            if (g.pt0[i] < 0 && !p.locked[i]) unpaired.push_back(i);
        }
        double r = rand01();
        if (!g.stems.empty() && (r < .62 || heavy)) {
            int h = !wrong.empty() && rand01() < .82 ? nearest[pick(wrong)] : rng()%g.stems.size();
            std::set<int> ids{h};
            if (heavy || r < .14) {
                if (!extras.empty() && rand01() < .8) {
                    int i = pick(extras);
                    ids.insert(nearest[i]);
                    ids.insert(nearest[x.pt[i]]);
                } else ids.insert(rng()%g.stems.size());
            }
            Ids changed;
            for (int id : ids) {
                const auto& stem = g.stems[id].pairs;
                bool flip = rand01() < .25;
                int only = !heavy && r > .43 ? pick(stem).first : -1;
                for (auto [i,j] : stem) if (only < 0 || i == only) {
                    change(s,i,flip,.87);
                    if (s[i] != x.s[i] || s[j] != x.s[j]) changed.push_back(i);
                }
            }
            if (!changed.empty() && rand01() < .76) {
                static constexpr double temp[] = {0,.08,.18,.35,.65};
                tune(s,changed,temp[rng()%5]);
            }
        } else if (!singles.empty()) {
            int i = !unpaired.empty() && rand01() < .78 ? pick(unpaired) :
                    !active_loop.empty() && rand01() < .94 ? pick(active_loop) : pick(singles);
            if (s[i] != 'A' && rand01() < .35) put(s,i,0);
            else change(s,i,false,0);
            if (nearest[i] >= 0 && rand01() < .22) {
                Ids nearby;
                for (auto [k,j] : g.stems[nearest[i]].pairs)
                    for (int id : touching[k]) for (int v : groups[id])
                        if (g.pt0[v] < 0 && v != i) nearby.push_back(v);
                if (!nearby.empty()) put(s,pick(nearby),rng()%4);
            }
        }
        return s;
    }

    Ids focus(const Point& x, const Cuts& cuts, bool weighted) {
        Ids result;
        vector<int> weight(p.n);
        for (int i = 0; i < p.n; ++i) if (x.pt[i] != g.pt0[i]) {
            weight[left(i)] += weighted ? 6 : 12;
            for (int j = std::max(0,i-2); j <= std::min(p.n-1,i+2); ++j)
                weight[left(j)] += weighted ? 1 : 2;
        }
        int n = 0;
        for (auto r : cuts) {
            bool current = r->st == x.pred;
            if (++n > 4 && !current) continue;
            for (int i : r->deps) weight[left(i)] += current ? 3 : 1;
        }
        for (int i : units) if (weight[i])
            result.insert(result.end(),weighted ? std::min(14,weight[i]) : 1,i);
        if (result.empty()) result = units;
        std::shuffle(result.begin(),result.end(),rng);
        if (!weighted) std::stable_sort(result.begin(),result.end(),[&](int i,int j) {
            return weight[i] > weight[j];
        });
        return result;
    }

    string mutate(const string& base, const Ids& bag, bool hot) {
        int i = rand01() < .92 ? pick(bag) : pick(units);
        Ids selected{i};
        double prob = rand01();
        if (!macros.empty() && prob < .045) {
            const auto& [lo,chunk] = pick(macros);
            string y = base;
            y.replace(lo,chunk.size(),chunk);
            return y;
        }
        if (prob >= .64 && prob < .81) {
            Ids near;
            for (int j : {i,g.pt0[i]}) if (j >= 0)
                for (int k : {j-1,j+1}) if (k >= 0 && k < p.n && domain[left(k)].size() > 1)
                    near.push_back(left(k));
            if (!near.empty()) selected.push_back(pick(near));
        } else if (prob >= .81 && prob < .95 && !groups.empty()) {
            Ids group = touching[i].empty() ? pick(groups) : groups[pick(touching[i])];
            std::shuffle(group.begin(),group.end(),rng);
            group.resize(std::min<size_t>(group.size(),2+rng()%(hot ? 5 : 3)));
            selected.insert(selected.end(),group.begin(),group.end());
        } else if (prob >= .95) {
            int len = 2+rng()%5;
            if (!g.stems.empty() && rand01() < .6) {
                const auto& h = pick(g.stems).pairs;
                int start = rng()%h.size();
                for (int j = start; j < std::min<int>(h.size(),start+len); ++j)
                    selected.push_back(h[j].first);
            } else while (len--) selected.push_back(pick(bag));
        }
        string y = base;
        for (int k : selected) change(y,k,rand01() < .25,.30);
        return y;
    }

    Point shortlist(Batch& batch, const char* stage, int limit, double temp = 0) {
        std::sort(batch.begin(),batch.end());
        if (temp > 0 && batch.size() > 2 && rand01() < .30) {
            vector<double> weights;
            for (size_t i = 1; i < batch.size() && i < 12; ++i)
                weights.push_back(std::exp((batch[1].rank-batch[i].rank)/temp));
            int k = std::discrete_distribution<int>(weights.begin(),weights.end())(rng);
            std::swap(batch[1],batch[1+k]);
        }
        Point best;
        for (auto& trial : batch) {
            if (done() || !limit--) break;
            auto y = evaluate(trial.s,stage);
            if (metric(y) < metric(best)) best = std::move(y);
        }
        return best;
    }

    Point walk100(const Point& x, double temp) {
        Cuts cuts = select(x);
        Batch batch;
        std::unordered_set<string> queued;
        auto offer = [&](string s) {
            if (batch.size() >= 36 || !balance_move(x.s,s) || seen.count(s) ||
                !queued.insert(s).second) return;
            batch.push_back({prediction(s,cuts,0),rand01(),std::move(s)});
        };
        swaps(x,[&](const string& s) { if (batch.size() < 24) offer(s); });
        for (int t = 0; t < 48 && batch.size() < 36 && !done(); ++t)
            offer(stem_move(x,t%11 == 10));
        return shortlist(batch,adv(),2,temp);
    }

    Point walk94(const Point& x, int round) {
        Cuts cuts = select(x);
        Ids bag = focus(x,cuts,true);
        double bias = x.gap <= .15 && x.bp <= 18 ? .0008*(rand01()-.5) : .0008;
        Batch batch;
        std::unordered_map<string,double> memo;
        auto score = [&](const string& s) {
            auto [it,added] = memo.emplace(s,0);
            if (added) {
                it->second = prediction(s,cuts,bias);
                if (!seen.count(s)) batch.push_back({it->second,rand01(),s});
            }
            return it->second;
        };
        swaps(x,[&](const string& s) { if (legal(s)) score(s); });
        bool sweep = round%6 == 1;
        if (sweep) {
            Ids order = focus(x,cuts,false);
            if (order.size() > 85) order.resize(85);
            for (int i : order) for (int c : domain[i]) {
                if (done()) return {};
                string y = x.s;
                if (put(y,i,c) && balance_move(x.s,y)) score(y);
            }
        }
        for (int replica = 0; replica < (sweep ? 1 : 2); ++replica) {
            string s = replica && rand01() < .35 ? pick(elite).s : x.s;
            double value = score(s);
            double temp = (replica ? .36 : .09)*(stale > 18 ? 2 : 1)*(stale > 65 ? 1.6 : 1);
            for (int t = 0; t < 125 && !done(); ++t) {
                string y = mutate(s,bag,temp > .5);
                if (!balance_move(s,y)) continue;
                double v = score(y);
                double heat = .009 + temp*std::pow(1.-t/124.,1.5);
                if (v <= value || rand01() < std::exp((value-v)/heat)) {
                    s.swap(y);
                    value = v;
                }
            }
        }
        return shortlist(batch,adv(),2);
    }

    Point repair(const Point& x, int round) {
        Cuts cuts = select(x);
        Ids order = focus(x,cuts,false);
        Ids block;
        auto include = [&](int i) {
            if (block.size() < 7 && domain[i].size() > 1 &&
                std::find(block.begin(),block.end(),i) == block.end()) block.push_back(i);
        };
        int pivot = order[rng()%std::min<size_t>(order.size(),1+round%6)];
        include(pivot);
        if (x.pt[pivot] >= 0) include(left(x.pt[pivot]));
        if (!touching[pivot].empty()) {
            int id = pick(touching[pivot]);
            // On deletion-only near misses include the competing dangles
            // of the entire junction, even across distant branches.
            if (round%3 == 1) for (int k : touching[pivot])
                if (groups[k].size() > groups[id].size()) id = k;
            auto group = groups[id];
            std::shuffle(group.begin(),group.end(),rng);
            for (int i : group) include(i);
        }
        if (qb.has_pair_bounds && !pairs.empty()) {
            Ids scarce;
            for (int i : pairs) if (code(x.s,i)/2 != 1) scarce.push_back(i);
            include(scarce.empty() || round%2 ? pick(pairs) : pick(scarce));
        }
        for (int i : order) include(i);
        Block local(*this,x,a100,block,cuts);
        local.visit(0,0,a100 ? 0 : -1e6);
        return shortlist(local.best,a100 ? "p100a_bnb" : "p94_bnb",8);
    }

    Point region(const Point& x) {
        int lo = -1, len = 0;
        double priority = 0;
        for (const auto& stem : g.stems) {
            auto [i,j] = stem.pairs.front();
            int size = j-i+1;
            if (size < 16 || size > 165 || size == p.n) continue;
            int bad = 0;
            for (int k = i; k <= j; ++k) bad += x.pt[k] != g.pt0[k];
            double score = bad/std::pow(size,.55)/(1+.22*visits[i]);
            if (score > priority) { priority = score; lo = i; len = size; }
        }
        if (lo < 0 || done()) return {};
        ++visits[lo];
        auto sub = build_puzzle(p.id,p.title,p.folder,target.st.substr(lo,len),"SHAPE,0",
                                p.locks.substr(lo,len),p.begin_seq.substr(lo,len),"");
        auto graph = TargetGraph::build(sub);
        // Subtract the frozen exterior from each global pair bound.
        Counts outside = counts(x.s);
        for (auto [i,j] : graph.pairs_0) --outside[code(x.s,lo+i)/2];
        sub.con.max_gc = qb.hi[0]-outside[0];
        sub.con.max_au = qb.hi[1]-outside[1];
        sub.con.max_gu = qb.hi[2]-outside[2];
        sub.con.min_gc = std::max(0,qb.lo[0]-outside[0]);
        sub.con.min_au = std::max(0,qb.lo[1]-outside[1]);
        sub.con.min_gu = std::max(0,qb.lo[2]-outside[2]);
        std::copy_n(p.con.max_consec,4,sub.con.max_consec);
        SolveOutcome stats;
        Search local(sub,graph,hub,std::min(end,now_sec()+.12),stop,0,int(rng()&0x7fffffff),stats);
        local.regional = true;
        local.layout();
        local.deletions();
        Point cur = local.evaluate(x.s.substr(lo,len),adv());
        for (int t = 1; t <= 16 && !local.done() && !local.units.empty() &&
             !cur.s.empty() && cur.bp; ++t) {
            Point next = local.walk94(cur,t);
            if (next.s.empty()) break;
            if (metric(next) <= metric(cur) || rand01() < .12) cur = next;
        }
        out.evals += stats.evals;
        if (local.elite.empty() || done()) return {};
        const Point& best = local.elite.front();
        if (!best.bp) {
            if (macros.size() == 35) macros.erase(macros.begin());
            macros.emplace_back(lo,best.s);
        }
        string y = x.s;
        y.replace(lo,len,best.s);
        return balance_move(x.s,y) ? evaluate(y,polish()) : Point{};
    }

    Point polish_moves(const Point& x, bool doubles) {
        Cuts cuts = select(x);
        Ids order = focus(x,cuts,false);
        order.resize(std::min<size_t>(order.size(),doubles ? 22 : 70));
        Batch batch;
        std::unordered_set<string> queued;
        auto offer = [&](string s) {
            if (!balance_move(x.s,s) || seen.count(s) || !queued.insert(s).second) return;
            double rank = prediction(s,cuts,0,true,x.gap+.015);
            if (rank < 1e30)
                batch.push_back({rank,rand01(),std::move(s)});
        };
        for (size_t a = 0; a < order.size() && !done(); ++a) {
            int i = order[a];
            for (int c : domain[i]) if (c != code(x.s,i)) {
                string y = x.s;
                put(y,i,c);
                if (!doubles) offer(y);
                else for (size_t b = 0; b < a && !done(); ++b) {
                    int j = order[b];
                    for (int d : domain[j]) if (d != code(x.s,j)) {
                        string z = y;
                        put(z,j,d);
                        offer(z);
                    }
                }
            }
        }
        return shortlist(batch,polish(),24);
    }

    void run(const vector<string>& init, bool polish_only, bool use100) {
        if (!feasible()) return;
        a100 = use100;
        layout();
        auto seed = [&](string s) {
            if (!done() && prepare(s)) evaluate(s,polish_only ? polish() : adv());
        };
        if (!out.seq.empty()) seed(out.seq);
        for (const auto& s : init) seed(s);
        if (!polish_only) {
            if (canonical(p.begin_seq)) seed(p.begin_seq);
            for (int t = 0; t < (a100 ? 8 : 4) && !done(); ++t) {
                string s = opening(t);
                if (!prepare(s)) continue;
                if (t && t < 3) minimize(s,t == 1 ? .46 : .73);
                else if (t) tune(s,pairs,a100 ? .12 : 0);
                seed(s);
            }
        }
        if (elite.empty() || units.empty() || done()) return;
        deletions();
        vector<Point> chains;
        for (int i = 0; i < (a100 ? 4 : 1); ++i) chains.push_back(elite[i%elite.size()]);
        auto better = [&](const Point& x, const Point& y) { return metric(x) < metric(y); };
        for (int round = 1; !done(); ++round) {
            ++stale;
            int ci = round%chains.size();
            if (a100 && rand01() < .4)
                ci = std::min_element(chains.begin(),chains.end(),better)-chains.begin();
            auto& cur = chains[ci];
            if (!a100 && (round%13 == 0 || rand01() < .08 || stale%35 == 0))
                cur = elite[rng()%std::min<size_t>(elite.size(),stale < 35 ? 4 : 9)];
            Point anchor = round%3 == 1 ? elite.front() : cur;
            if (round%4 == 1 || (a100 && round%3 == 0)) {
                Point y = repair(anchor,round);
                if (better(y,cur) || (!y.s.empty() && (stale > 12 || a100))) cur = y;
                if (better(y,anchor)) anchor = y;
            }
            if (done()) return;
            if ((anchor.bp <= 6 || polish_only) && (round == 1 || round%12 == 0)) {
                Point y = polish_moves(anchor,round != 1);
                if (better(y,cur)) cur = y;
            }
            if (done()) return;
            if (!a100 && round%18 == 3 && anchor.bp <= 24 && anchor.gap <= 3.5) {
                Point y = region(anchor);
                if (better(y,cur)) cur = std::move(y);
            }
            if (done()) return;
            double temp = a100 ? .10+.65*std::pow(1.-(round%80)/80.,2) :
                                 .18+std::min(stale,100)*.006;
            Point y = a100 ? walk100(cur,temp) : walk94(cur,round);
            if (y.s.empty()) {
                if (units.size() <= 2) break;
                cur = pick(elite);
            } else {
                double delta = metric(y)-metric(cur);
                if (delta <= 0 || rand01() < (a100 ? 1. : .16)*std::exp(-delta/temp)) cur = y;
            }
            if (a100 && round%28 == 0)
                *std::max_element(chains.begin(),chains.end(),better) =
                    elite[rng()%std::min<size_t>(24,elite.size())];
            if (!polish_only && stale && stale%70 == 0 && !done()) {
                string s = opening(rng()%8);
                if (prepare(s)) {
                    minimize(s,rand01());
                    auto restart = evaluate(s,adv());
                    if (!restart.s.empty()) cur = std::move(restart);
                }
            }
        }
    }
};

inline bool eligible(const Puzzle& p, EngineHub& hub, double deadline,
                     const std::atomic<bool>& stop, const SolveOutcome& out, bool ef) {
    return !stop.load() && !out.solved && now_sec() < deadline &&
           supported(p,hub,ef) && p.folder != "LinearFoldE" &&
           (p.states[0].type == "single" || p.states[0].type == "aptamer") &&
           !p.con.req_pseudoknot &&
           p.states[0].target.find_first_not_of("().") == string::npos;
}
} // namespace detail

inline void solve_p94(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                      double deadline, std::atomic<bool>& stop_flag,
                      int worker_id, int seed, SolveOutcome& out,
                      const std::vector<std::string>& init_seqs = {},
                      bool polish_only = false) {
    if (!detail::eligible(pz,hub,deadline,stop_flag,out,false)) return;
    detail::Search(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only,false);
}

inline void solve_p100a(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                        double deadline, std::atomic<bool>& stop_flag,
                        int worker_id, int seed, SolveOutcome& out,
                        const std::vector<std::string>& init_seqs = {},
                        bool polish_only = false) {
    if (!detail::eligible(pz,hub,deadline,stop_flag,out,false)) return;
    detail::Search(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only,true);
}

inline void solve_au_lowgc(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                           double deadline, std::atomic<bool>& stop_flag,
                           int worker_id, int seed, SolveOutcome& out,
                           const std::vector<std::string>& init_seqs = {},
                           bool polish_only = false) {
    if (!detail::eligible(pz,hub,deadline,stop_flag,out,true)) return;
    detail::LowGC(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only);
}
} // namespace rnanvil::p94_100a
